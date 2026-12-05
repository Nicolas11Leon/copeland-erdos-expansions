"""End-to-end phase breakdown profiler for ``verify_certificate()``.

Measures the five phases of verifying serialized ``schema_version=2``
Copeland-Erdos certificates (``engel``, ``pierce``, ``luroth``,
``continued_fraction``) at 100,000 and 200,000 digits:

  1. ``from_json`` (JSON parse + schema/field validation)
  2. ``_compute_interval_sha256`` (canonical interval metadata digest)
  3. ``_compute_terms_sha256`` (chunked streaming terms digest)
  4. Re-certification (``certified_interval`` / ``_certify_builtin_rational_interval``)
  5. Zero-copy sequence comparison (``len`` + ``zip``)

alongside full ``verify_certificate()`` wall time, end-to-end JSON-to-verified
wall time, and percentage share of each phase.

Run with stdlib only:
    PYTHONPATH=src python3 benchmarks/profile_verify_breakdown.py

Run with gmpy2:
    PYTHONPATH=src uv run --no-project --with gmpy2 python3 benchmarks/profile_verify_breakdown.py

Run 100,000 digits only:
    PYTHONPATH=src python3 benchmarks/profile_verify_breakdown.py --digits 100000
"""
from __future__ import annotations

import argparse
import gc
import json
import statistics
import time
from collections.abc import Callable
from pathlib import Path
from typing import Any

import ceexp
import ceexp.expansions as _exp
from ceexp.certificate import (
    _BUILTIN_ALGORITHMS,
    ExpansionCertificate,
    _certify_builtin_rational_interval,
    _compute_interval_sha256,
    _compute_terms_sha256,
    certify_expansion,
    verify_certificate,
)
from ceexp.expansions import _digits_to_mpz_or_int, certified_base_interval, certified_interval

DEFAULT_DIGITS = (100_000, 200_000)
DEFAULT_ALGORITHMS = ("engel", "pierce", "luroth", "continued_fraction")


def _active_engine() -> str:
    return "gmpy2" if _exp.gmpy2 is not None else "stdlib"


def _time_median(fn: Callable[[], Any], repeats: int) -> tuple[Any, float]:
    """Run one warmup pass then take the median wall-clock time across ``repeats``."""
    fn()
    samples: list[float] = []
    result: Any = None
    for _ in range(repeats):
        gc.collect()
        t0 = time.perf_counter()
        result = fn()
        samples.append(time.perf_counter() - t0)
    return result, statistics.median(samples)


def _recertify_phase(cert: ExpansionCertificate) -> list[int]:
    """Mirror verify_certificate()'s built-in re-certification dispatch."""
    fn = _BUILTIN_ALGORITHMS[cert.algorithm]
    kw: dict[str, Any] = {}
    if cert.max_terms is not None:
        kw["max_terms"] = cert.max_terms
    if cert.guard is not None:
        kw["guard"] = cert.guard
    if cert.digits is not None:
        return certified_interval(fn, cert.digits, **kw)
    if cert.base_digits is not None:
        return certified_base_interval(fn, cert.base_digits, base=cert.base, **kw)
    lo_v = _digits_to_mpz_or_int(cert.lo_num)
    hi_v = _digits_to_mpz_or_int(cert.hi_num)
    den_v = _digits_to_mpz_or_int(cert.den)
    return _certify_builtin_rational_interval(
        cert.algorithm, fn, lo_v, hi_v, den_v, cert.max_terms, cert.guard
    )


def profile_certificate_phases(
    algo: str,
    digits: str,
    *,
    repeats: int = 3,
    rational_interval: bool = False,
) -> dict[str, Any]:
    """Measure all 5 verification phases and full wall times for one certificate."""
    t_emit0 = time.perf_counter()
    if rational_interval:
        # Build canonical rational bounds directly without Fraction GCD overhead on 100k+ digits.
        base_cert = certify_expansion(algo, digits)
        cert = ExpansionCertificate(
            algorithm=base_cert.algorithm,
            base=base_cert.base,
            digits=None,
            base_digits=None,
            lo_num=base_cert.lo_num,
            hi_num=base_cert.hi_num,
            den=base_cert.den,
            max_terms=base_cert.max_terms,
            terms=base_cert.terms,
            terms_sha256=base_cert.terms_sha256,
            interval_sha256=_compute_interval_sha256(
                base_cert.algorithm,
                base_cert.base,
                base_cert.lo_num,
                base_cert.hi_num,
                base_cert.den,
                base_cert.max_terms,
                base_cert.guarantee_level,
                base_cert.guard,
            ),
            ceexp_version=base_cert.ceexp_version,
            engine=base_cert.engine,
            guarantee_level=base_cert.guarantee_level,
            guard=base_cert.guard,
            schema_version=base_cert.schema_version,
        )
    else:
        cert = certify_expansion(algo, digits)
    t_emit = time.perf_counter() - t_emit0
    payload = cert.to_json()
    payload_bytes = len(payload.encode("utf-8"))

    # Phase 1: from_json (JSON parse + schema validation)
    parsed_cert, t_from_json = _time_median(
        lambda: ExpansionCertificate.from_json(payload), repeats
    )

    # Phase 2: _compute_interval_sha256
    interval_sha, t_interval_sha = _time_median(
        lambda: _compute_interval_sha256(
            parsed_cert.algorithm,
            parsed_cert.base,
            parsed_cert.lo_num,
            parsed_cert.hi_num,
            parsed_cert.den,
            parsed_cert.max_terms,
            parsed_cert.guarantee_level,
            parsed_cert.guard,
        ),
        repeats,
    )
    assert interval_sha == parsed_cert.interval_sha256

    # Phase 3: _compute_terms_sha256
    terms_sha, t_terms_sha = _time_median(
        lambda: _compute_terms_sha256(parsed_cert.terms), repeats
    )
    assert terms_sha == parsed_cert.terms_sha256

    # Phase 4: Re-certification (certified_interval / _certify_builtin_rational_interval)
    recomputed, t_recert = _time_median(lambda: _recertify_phase(parsed_cert), repeats)

    # Phase 5: Zero-copy sequence comparison (len + zip)
    cert_terms = parsed_cert.terms

    def _compare() -> bool:
        n_cert = len(cert_terms)
        n_exp = len(recomputed)
        return n_cert == n_exp and all(a == b for a, b in zip(cert_terms, recomputed))

    matched, t_compare = _time_median(_compare, repeats)
    assert matched

    # Full verify_certificate() wall time (phases 2-5 + structural check)
    res_verify, t_verify = _time_median(lambda: verify_certificate(parsed_cert), repeats)
    assert res_verify.ok and res_verify.status == "OK"

    # Full end-to-end JSON-to-verified wall time (from_json + verify_certificate)
    res_e2e, t_e2e = _time_median(
        lambda: verify_certificate(ExpansionCertificate.from_json(payload)), repeats
    )
    assert res_e2e.ok and res_e2e.status == "OK"

    phase_times = {
        "from_json": t_from_json,
        "interval_sha256": t_interval_sha,
        "terms_sha256": t_terms_sha,
        "recertify": t_recert,
        "zero_copy_compare": t_compare,
    }
    phases_total = sum(phase_times.values())
    phase_shares = {
        name: (100.0 * val / phases_total if phases_total > 0 else 0.0)
        for name, val in phase_times.items()
    }

    recert_kind = (
        "_certify_builtin_rational_interval"
        if parsed_cert.digits is None and parsed_cert.base_digits is None
        else "certified_interval"
    )

    return {
        "algorithm": algo,
        "n_digits": len(digits),
        "n_terms": len(parsed_cert.terms),
        "engine": _active_engine(),
        "recert_path": recert_kind,
        "payload_kib": payload_bytes / 1024.0,
        "emit_s": t_emit,
        "phases_s": phase_times,
        "phase_shares_pct": phase_shares,
        "phases_sum_s": phases_total,
        "verify_certificate_s": t_verify,
        "end_to_end_s": t_e2e,
    }


def _print_report(results: list[dict[str, Any]], *, repeats: int) -> None:
    if not results:
        return
    engine = results[0]["engine"]
    print(f"=== verify_certificate() Phase Breakdown Profiler (engine={engine}, repeats={repeats}, median) ===")

    by_digits: dict[int, list[dict[str, Any]]] = {}
    for row in results:
        by_digits.setdefault(row["n_digits"], []).append(row)

    for n_digits, rows in by_digits.items():
        print(f"\n--- Copeland-Erdos {n_digits:,} digits (recert={rows[0]['recert_path']}) ---")
        header = (
            f"{'Algorithm':<18} {'Terms':>8} {'JSON KiB':>9} | "
            f"{'1.from_json':>15} {'2.int_sha':>13} {'3.terms_sha':>15} "
            f"{'4.recertify':>17} {'5.zip_cmp':>13} | "
            f"{'verify()':>10} {'e2e':>10}"
        )
        print(header)
        print("-" * len(header))
        for r in rows:
            p = r["phases_s"]
            s = r["phase_shares_pct"]
            c1 = f"{p['from_json'] * 1e3:6.2f}ms({s['from_json']:4.1f}%)"
            c2 = f"{p['interval_sha256'] * 1e3:5.2f}ms({s['interval_sha256']:3.1f}%)"
            c3 = f"{p['terms_sha256'] * 1e3:6.2f}ms({s['terms_sha256']:4.1f}%)"
            c4 = f"{p['recertify'] * 1e3:7.2f}ms({s['recertify']:5.1f}%)"
            c5 = f"{p['zero_copy_compare'] * 1e3:5.2f}ms({s['zero_copy_compare']:3.1f}%)"
            print(
                f"{r['algorithm']:<18} {r['n_terms']:>8,} {r['payload_kib']:>9.1f} | "
                f"{c1:>15} {c2:>13} {c3:>15} {c4:>17} {c5:>13} | "
                f"{r['verify_certificate_s'] * 1e3:>8.2f}ms {r['end_to_end_s'] * 1e3:>8.2f}ms"
            )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Profile the 5 phases of verify_certificate() on Copeland-Erdos certificates."
    )
    parser.add_argument(
        "--digits",
        type=int,
        nargs="+",
        default=list(DEFAULT_DIGITS),
        help="Copeland-Erdos digit counts to benchmark (default: 100000 200000).",
    )
    parser.add_argument(
        "--algorithms",
        nargs="+",
        default=list(DEFAULT_ALGORITHMS),
        choices=list(DEFAULT_ALGORITHMS),
        help="Algorithms to benchmark (default: engel pierce luroth continued_fraction).",
    )
    parser.add_argument(
        "--repeats",
        type=int,
        default=3,
        help="Measured repeats per phase after 1 warmup pass (default: 3).",
    )
    parser.add_argument(
        "--rational-interval",
        action="store_true",
        help="Profile rational-interval certificates (digits=None, _certify_builtin_rational_interval).",
    )
    parser.add_argument(
        "--json",
        type=Path,
        default=None,
        help="Optional path to write structured JSON breakdown results.",
    )
    args = parser.parse_args(argv)

    if args.repeats < 1:
        parser.error("--repeats must be >= 1")
    for n_dig in args.digits:
        if n_dig < 1:
            parser.error("--digits entries must be >= 1")

    all_results: list[dict[str, Any]] = []
    for n_dig in args.digits:
        digits = ceexp.copeland_erdos_digits(n_dig)
        for algo in args.algorithms:
            all_results.append(
                profile_certificate_phases(
                    algo,
                    digits,
                    repeats=args.repeats,
                    rational_interval=args.rational_interval,
                )
            )

    _print_report(all_results, repeats=args.repeats)

    if args.json is not None:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(all_results, indent=2) + "\n", encoding="utf-8")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
