"""Reproducible comparison benchmark vs. python-flint/Arb, mpmath, and OEIS verification.

Measures real, live timings and prefix certification / silent-divergence points on the
Copeland-Erdos constant C across:
  - ``ceexp`` (pure ``stdlib`` and optional ``gmpy2``)
  - ``python-flint`` (``flint.arb`` ball arithmetic, when installed)
  - ``mpmath.iv`` (arbitrary-precision interval arithmetic, when installed)
  - ``mpmath.mpf``, ``decimal.Decimal``, and IEEE-754 ``float64`` (point arithmetic)

Also demonstrates a concrete external OEIS b-file verification use-case using
``ceexp.verify.verify_bfile`` and ``ceexp.certify_rational_interval`` (including
immediate detection of simulated silent floating-point corruption).

Usage:
    PYTHONPATH=src python3 paper/benchmark_comparison.py
    PYTHONPATH=src uvx --with python-flint --with gmpy2 --with mpmath python paper/benchmark_comparison.py
"""

from __future__ import annotations

import argparse
import decimal
import json
import math
import platform
import tempfile
import time
from collections.abc import Callable, Sequence
from fractions import Fraction
from pathlib import Path
from typing import Any

import ceexp
from ceexp import _backend, certify_rational_interval, verify_certificate
from ceexp.benchmark import (
    first_divergence_index,
    run_decimal,
    run_float64,
    run_mpmath,
)
from ceexp.benchmark import (
    mpmath as _mpmath,
)
from ceexp.constant import copeland_erdos_digits, int_from_digits
from ceexp.expansions import (
    certified_interval,
    continued_fraction,
    engel,
    greedy_egyptian,
    luroth,
    pierce,
)
from ceexp.verify import verify_bfile

try:
    import flint as _flint
except ImportError:  # pragma: no cover - optional comparison dependency
    _flint = None

ROOT = Path(__file__).resolve().parent.parent
FIXTURES = ROOT / "tests" / "fixtures"

EXPANSIONS: tuple[tuple[str, Callable[..., list[int]]], ...] = (
    ("pierce", pierce),
    ("engel", engel),
    ("continued_fraction", continued_fraction),
    ("luroth", luroth),
)


def _run_flint_arb(digits: str, mode: str) -> tuple[list[int], float]:
    """Run naive step-by-step Arb ball iteration enclosing [m/10^N, (m+1)/10^N]."""
    assert _flint is not None
    n_digits = len(digits)
    _flint.ctx.dps = n_digits + 50
    m = _flint.fmpz(digits)
    ten_n = _flint.fmpz(10) ** n_digits
    x = (_flint.arb(m) + _flint.arb(0.5, 0.5)) / _flint.arb(ten_n)

    terms: list[int] = []
    t0 = time.perf_counter()
    while True:
        if mode == "continued_fraction":
            u = x.floor().unique_fmpz()
            if u is None:
                break
            q = int(u)
            terms.append(q)
            r = x - q
            if not (r > 0):
                break
            x = 1 / r
            continue

        if not (x > 0):
            break
        inv = 1 / x
        bnd = inv.floor() if mode == "pierce" else inv.ceil()
        u = bnd.unique_fmpz()
        if u is None:
            break
        a = int(u)
        if a <= 0:
            break
        terms.append(a)
        if mode == "pierce":
            x = 1 - a * x
        elif mode == "engel":
            x = a * x - 1
        elif mode == "luroth":
            x = (a - 1) * (a * x - 1)
        else:
            raise ValueError(f"Unsupported mode: {mode!r}")
    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    return terms, elapsed_ms


def _run_mpmath_iv(digits: str, mode: str) -> tuple[list[int], float]:
    """Run naive step-by-step mpmath.iv interval iteration enclosing [m/10^N, (m+1)/10^N]."""
    assert _mpmath is not None
    n_digits = len(digits)
    prev_mp_dps = _mpmath.mp.dps
    prev_iv_dps = _mpmath.iv.dps
    try:
        _mpmath.mp.dps = n_digits + 50
        _mpmath.iv.dps = n_digits + 50
        m = _mpmath.iv.mpf(int_from_digits(digits))
        ten_n = _mpmath.iv.mpf(10) ** n_digits
        x = _mpmath.iv.mpf([m.a, m.b + 1]) / ten_n

        terms: list[int] = []
        t0 = time.perf_counter()
        while True:
            if mode == "continued_fraction":
                lo_q = int(_mpmath.floor(x.a))
                hi_q = int(_mpmath.floor(x.b))
                if lo_q != hi_q:
                    break
                terms.append(lo_q)
                r = x - lo_q
                if r.a <= 0:
                    break
                x = 1 / r
                continue

            if x.a <= 0:
                break
            inv = 1 / x
            fn = _mpmath.floor if mode == "pierce" else _mpmath.ceil
            lo_a = int(fn(inv.a))
            hi_a = int(fn(inv.b))
            if lo_a != hi_a or lo_a <= 0:
                break
            terms.append(lo_a)
            if mode == "pierce":
                x = 1 - lo_a * x
            elif mode == "engel":
                x = lo_a * x - 1
            elif mode == "luroth":
                x = (lo_a - 1) * (lo_a * x - 1)
            else:
                raise ValueError(f"Unsupported mode: {mode!r}")
        elapsed_ms = (time.perf_counter() - t0) * 1000.0
        return terms, elapsed_ms
    finally:
        _mpmath.mp.dps = prev_mp_dps
        _mpmath.iv.dps = prev_iv_dps


def _measure_ceexp_stdlib(fn: Callable[..., list[int]], digits: str) -> tuple[list[int], float]:
    with _backend.force_stdlib():
        t0 = time.perf_counter()
        terms = certified_interval(fn, digits)
        dt_ms = (time.perf_counter() - t0) * 1000.0
    return terms, dt_ms


def _measure_ceexp_gmpy2(fn: Callable[..., list[int]], digits: str) -> tuple[list[int], float] | None:
    if _backend.gmpy2 is None:
        return None
    t0 = time.perf_counter()
    terms = certified_interval(fn, digits)
    dt_ms = (time.perf_counter() - t0) * 1000.0
    return terms, dt_ms


def run_precision_comparison(n_digits_list: tuple[int, ...] = (1_000, 10_000, 100_000)) -> dict[str, Any]:
    """Compare ceexp against python-flint/Arb, mpmath.iv, and uncertified floats on C."""
    results: dict[str, Any] = {}
    digits_50k = copeland_erdos_digits(50_000)

    for n_digits in n_digits_list:
        digits = copeland_erdos_digits(n_digits)
        per_map: dict[str, Any] = {}
        for name, fn in EXPANSIONS:
            std_terms, std_ms = _measure_ceexp_stdlib(fn, digits)
            entry: dict[str, Any] = {
                "certified_terms": len(std_terms),
                "ceexp_stdlib_ms": round(std_ms, 2),
            }

            gmpy_res = _measure_ceexp_gmpy2(fn, digits)
            if gmpy_res is not None:
                gmpy_terms, gmpy_ms = gmpy_res
                if gmpy_terms != std_terms:
                    raise RuntimeError(f"stdlib/gmpy2 mismatch at N={n_digits} for {name}")
                entry["ceexp_gmpy2_ms"] = round(gmpy_ms, 2)

            # Compare python-flint/Arb at N<=10k for all maps and N=100k for Pierce/Engel
            # (naive O(N^2) CF/Luroth loops in Arb at N=100k take ~100s).
            if _flint is not None and (n_digits <= 10_000 or name in ("pierce", "engel")):
                arb_terms, arb_ms = _run_flint_arb(digits, name)
                if arb_terms != std_terms[: len(arb_terms)]:
                    raise RuntimeError(f"flint.arb divergence at N={n_digits} for {name}")
                entry["flint_arb_terms"] = len(arb_terms)
                entry["flint_arb_ms"] = round(arb_ms, 2)
                entry["speedup_stdlib_vs_arb"] = round(arb_ms / std_ms, 2) if std_ms > 0 else None
                if gmpy_res is not None and gmpy_ms > 0:
                    entry["speedup_gmpy2_vs_arb"] = round(arb_ms / gmpy_ms, 2)

            if _mpmath is not None and n_digits == 1_000:
                iv_terms, iv_ms = _run_mpmath_iv(digits, name)
                if iv_terms != std_terms[: len(iv_terms)]:
                    raise RuntimeError(f"mpmath.iv divergence at N={n_digits} for {name}")
                entry["mpmath_iv_terms"] = len(iv_terms)
                entry["mpmath_iv_ms"] = round(iv_ms, 2)

                truth_50k = certified_interval(fn, digits_50k)
                lim = len(truth_50k)
                entry["float64_silent_div_k"] = first_divergence_index(truth_50k, run_float64(digits_50k, name, lim))
                entry["decimal_1000_silent_div_k"] = first_divergence_index(
                    truth_50k, run_decimal(digits_50k, name, 1000, lim)
                )
                entry["mpmath_1000_silent_div_k"] = first_divergence_index(
                    truth_50k, run_mpmath(digits_50k, name, 1000, lim)
                )

            per_map[name] = entry
        results[str(n_digits)] = per_map
    return results


def _write_bfile(path: Path, terms: Sequence[int], offset: int) -> None:
    lines = [f"{offset + idx} {term}" for idx, term in enumerate(terms)]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_oeis_verification_showcase() -> dict[str, Any]:
    """Verify real OEIS sequences and demonstrate simulated float64 corruption detection."""
    ref = json.loads((FIXTURES / "oeis_reference.json").read_text(encoding="utf-8"))
    catalan_digits = (FIXTURES / "catalan_2000.txt").read_text(encoding="utf-8").strip()

    with decimal.localcontext() as ctx:
        ctx.prec = 300
        e_frac = str(decimal.Decimal(1).exp() - 2)[2:252]
        sqrt2_frac = str(decimal.Decimal(2).sqrt() - 1)[2:252]

    c_digits_3k = copeland_erdos_digits(3_000)

    showcase: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)

        # 1. Genuine OEIS b-file verifications via verify_bfile
        cases = (
            ("A030168", "CF of Copeland-Erdos C", continued_fraction, c_digits_3k, 0),
            ("A006275", "Pierce of sqrt(2) - 1", pierce, sqrt2_frac, 0),
            ("A118323", "Greedy Egyptian of Catalan G", greedy_egyptian, catalan_digits, 1),
            ("A262597", "Luroth of e - 2", luroth, e_frac, 1),
        )
        for seq_id, desc, exp_fn, digits, offset in cases:
            terms = ref[seq_id]["data"]
            bpath = tmp / f"b{seq_id[1:]}.txt"
            _write_bfile(bpath, terms, offset)
            ver = verify_bfile(bpath, exp_fn, digits, expected_offset=offset)
            if not ver.ok or ver.status != "OK":
                raise RuntimeError(f"OEIS verification failed for {seq_id}: {ver}")
            showcase.append(
                {
                    "sequence": seq_id,
                    "description": desc,
                    "status": ver.status,
                    "checked": ver.checked,
                    "total": ver.total,
                    "detail": ver.detail,
                }
            )

        # 2. Exact rational interval verification of A028254 (Engel of sqrt(2))
        k_prec = 1500
        scale = 10**k_prec
        s_lo = math.isqrt(2 * 10 ** (2 * k_prec))
        cert_sqrt2 = certify_rational_interval("engel", Fraction(s_lo, scale), Fraction(s_lo + 1, scale))
        ver_cert = verify_certificate(cert_sqrt2, strict_maximal=True)
        a028254 = ref["A028254"]["data"]
        if not ver_cert.ok or list(cert_sqrt2.terms[: len(a028254)]) != a028254:
            raise RuntimeError("Failed A028254 rational interval verification")
        showcase.append(
            {
                "sequence": "A028254",
                "description": "Engel of sqrt(2) (rational interval)",
                "status": ver_cert.status,
                "checked": len(a028254),
                "total": len(cert_sqrt2.terms),
                "detail": f"certificate SHA-256={cert_sqrt2.terms_sha256[:16]} verified",
            }
        )

        # 3. Simulated silent float64 corruption in A030168 (CF of C)
        a030168_truth = ref["A030168"]["data"]
        f64_cf = run_float64(c_digits_3k, "continued_fraction", len(a030168_truth))
        corrupt_path = tmp / "b030168_float64_corrupt.txt"
        _write_bfile(corrupt_path, f64_cf, offset=0)
        ver_corrupt = verify_bfile(corrupt_path, continued_fraction, c_digits_3k, expected_offset=0)
        if ver_corrupt.ok or ver_corrupt.status != "MISMATCH":
            raise RuntimeError(f"Expected MISMATCH on corrupted A030168, got {ver_corrupt}")

        # 4. Insufficient precision prefix check (PARTIAL status)
        valid_path = tmp / "b030168.txt"
        _write_bfile(valid_path, a030168_truth, offset=0)
        ver_partial = verify_bfile(valid_path, continued_fraction, c_digits_3k[:20], expected_offset=0)
        if ver_partial.ok or ver_partial.status != "PARTIAL":
            raise RuntimeError(f"Expected PARTIAL on 20-digit A030168 check, got {ver_partial}")

    return {
        "verified_sequences": showcase,
        "simulated_float64_corruption": {
            "sequence": "A030168",
            "status": ver_corrupt.status,
            "ok": ver_corrupt.ok,
            "mismatch_index": ver_corrupt.mismatch_index,
            "detail": ver_corrupt.detail,
        },
        "insufficient_digits_partial": {
            "sequence": "A030168",
            "digits_supplied": 20,
            "status": ver_partial.status,
            "ok": ver_partial.ok,
            "checked": ver_partial.checked,
            "total": ver_partial.total,
            "detail": ver_partial.detail,
        },
    }


def print_report(report: dict[str, Any]) -> None:
    """Print clean Markdown summary tables for the JOSS comparison and OEIS showcase."""
    meta = report["metadata"]
    print(
        f"Environment: ceexp {meta['ceexp_version']} | Python {meta['python_version']} | "
        f"gmpy2={meta['gmpy2_version']} | mpmath={meta['mpmath_version']} | "
        f"python-flint={meta['python_flint_version']} | platform={meta['platform']}"
    )

    comp = report["comparison"]
    print("\n### Table A: N = 1,000 digits of Copeland-Erdos C")
    print(
        "| Expansion | Cert. terms | `ceexp` stdlib (ms) | `ceexp` gmpy2 (ms) | "
        "`flint.arb` (ms) | `mpmath.iv` (ms) | `float64` / `Dec(1000)` / `mpf(1000)` silent div $k$ |"
    )
    print("| :--- | ---: | ---: | ---: | ---: | ---: | :--- |")
    for name, _ in EXPANSIONS:
        r = comp["1000"][name]
        gmpy_s = f"{r['ceexp_gmpy2_ms']:.2f}" if "ceexp_gmpy2_ms" in r else "n/a"
        arb_s = f"{r['flint_arb_ms']:.2f}" if "flint_arb_ms" in r else "n/a"
        iv_s = f"{r['mpmath_iv_ms']:.2f}" if "mpmath_iv_ms" in r else "n/a"
        div_s = (
            f"{r.get('float64_silent_div_k')} / "
            f"{r.get('decimal_1000_silent_div_k')} / "
            f"{r.get('mpmath_1000_silent_div_k')}"
        )
        print(
            f"| `{name}` | {r['certified_terms']:,} | {r['ceexp_stdlib_ms']:.2f} | "
            f"{gmpy_s} | {arb_s} | {iv_s} | {div_s} |"
        )

    print("\n### Table B: N = 10,000 and N = 100,000 digits scaling on C")
    print("| $N$ | Expansion | Cert. terms | `ceexp` stdlib (ms) | `ceexp` gmpy2 (ms) | `flint.arb` (ms) | Stdlib vs Arb |")
    print("| ---: | :--- | ---: | ---: | ---: | ---: | ---: |")
    for n_key in ("10000", "100000"):
        for name, _ in EXPANSIONS:
            r = comp[n_key][name]
            gmpy_s = f"{r['ceexp_gmpy2_ms']:.2f}" if "ceexp_gmpy2_ms" in r else "n/a"
            arb_s = f"{r['flint_arb_ms']:.2f}" if "flint_arb_ms" in r else "not run (O(N^2))"
            spd_s = f"{r['speedup_stdlib_vs_arb']:.2f}x" if r.get("speedup_stdlib_vs_arb") else "n/a"
            print(
                f"| {int(n_key):,} | `{name}` | {r['certified_terms']:,} | "
                f"{r['ceexp_stdlib_ms']:.2f} | {gmpy_s} | {arb_s} | {spd_s} |"
            )

    oeis = report["oeis_verification"]
    print("\n### Table C: OEIS b-file verification and simulated float64 corruption detection")
    for row in oeis["verified_sequences"]:
        count_str = (
            f"{row['checked']}/{row['checked']} published; {row['total']} certified"
            if row["checked"] != row["total"]
            else f"{row['checked']}/{row['total']}"
        )
        print(f"  - {row['sequence']} ({row['description']}): status={row['status']} ({count_str}) — {row['detail']}")
    corrupt = oeis["simulated_float64_corruption"]
    print(f"  - Simulated float64 corruption ({corrupt['sequence']}): status={corrupt['status']}, ok={corrupt['ok']}, {corrupt['detail']}")
    partial = oeis["insufficient_digits_partial"]
    print(f"  - Insufficient digits check ({partial['sequence']}, {partial['digits_supplied']} digits): status={partial['status']}, ok={partial['ok']}, {partial['detail']}")


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run ceexp comparison benchmark and OEIS verification showcase.")
    parser.add_argument("--json", type=Path, default=None, help="Optional path to write full JSON output.")
    args = parser.parse_args(argv)

    gmpy_mod = _backend.gmpy2
    gmpy_ver = str(gmpy_mod.version()) if gmpy_mod is not None and callable(getattr(gmpy_mod, "version", None)) else None

    report: dict[str, Any] = {
        "metadata": {
            "ceexp_version": ceexp.__version__,
            "python_version": platform.python_version(),
            "platform": platform.platform(),
            "gmpy2_version": gmpy_ver,
            "mpmath_version": str(getattr(_mpmath, "__version__", None)) if _mpmath is not None else None,
            "python_flint_version": str(getattr(_flint, "__version__", None)) if _flint is not None else None,
        },
        "comparison": run_precision_comparison(),
        "oeis_verification": run_oeis_verification_showcase(),
    }
    print_report(report)
    if args.json is not None:
        args.json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print(f"\nSaved JSON report to {args.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
