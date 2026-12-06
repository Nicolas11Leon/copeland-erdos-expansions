"""Reproduce the JOSS paper benchmark, silent-divergence table, and SHA-256 certificates.

Note on verification vs. timing:
    Running with ``--verify`` *measures* local wall-clock timings on the current
    host for reporting and *verifies* only hardware-independent deterministic
    outputs (input/term SHA-256 digests, certified term counts, and
    ``float64``/``Decimal``/``mpmath`` first-divergence indices) against
    ``expected_joss_results.json``. Timings are never asserted across hardware.

Usage:
    PYTHONPATH=src python3 paper/reproduce_joss_table.py
    PYTHONPATH=src python3 paper/reproduce_joss_table.py --write-expected
    PYTHONPATH=src python3 paper/reproduce_joss_table.py --verify
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import sys
import time
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Any

import ceexp
from ceexp.benchmark import (
    first_divergence_index,
    run_decimal,
    run_float64,
    run_mpmath,
)
from ceexp.benchmark import mpmath as _mpmath
from ceexp.constant import copeland_erdos_digits, int_to_digits
from ceexp.expansions import (
    certified_interval,
    continued_fraction,
    engel,
    luroth,
    pierce,
)
from ceexp.expansions import gmpy2 as _gmpy2

EXPANSION_ORDER: tuple[tuple[str, Callable[..., list[int]]], ...] = (
    ("pierce", pierce),
    ("engel", engel),
    ("continued_fraction", continued_fraction),
    ("luroth", luroth),
)

DIVERGENCE_DIGITS = 50_000
PERF_DIGITS = 1_000_000
TOP_K = 20
DECIMAL_PREC = 1000
DEFAULT_EXPECTED = Path(__file__).with_name("expected_joss_results.json")


def _detect_cpu_model() -> str:
    """Return a human-readable CPU model string across Linux/macOS/Windows."""
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.exists():
        for line in cpuinfo.read_text(encoding="utf-8", errors="ignore").splitlines():
            if line.lower().startswith("model name"):
                _, value = line.split(":", 1)
                return value.strip()
    return platform.processor() or platform.machine() or "unknown"


def collect_metadata() -> dict[str, Any]:
    """Collect software, engine, and hardware metadata for every benchmark run."""
    gmpy2_version: str | None = None
    if _gmpy2 is not None:
        ver_fn = getattr(_gmpy2, "version", None)
        gmpy2_version = str(ver_fn()) if callable(ver_fn) else str(getattr(_gmpy2, "__version__", "unknown"))
    mpmath_version = str(getattr(_mpmath, "__version__", "")) if _mpmath is not None else None
    return {
        "ceexp_version": ceexp.__version__,
        "python_version": platform.python_version(),
        "platform": platform.platform(),
        "cpu_model": _detect_cpu_model(),
        "cpu_count": os.cpu_count(),
        "bigint_engine": "gmpy2" if _gmpy2 is not None else "stdlib",
        "gmpy2_version": gmpy2_version,
        "mpmath_version": mpmath_version,
    }


def sha256_text(text: str) -> str:
    """Return lowercase hex SHA-256 of UTF-8 text."""
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def sha256_terms(terms: Sequence[int]) -> str:
    """Return deterministic SHA-256 of a sequence of integers (safe for >4300-digit ints)."""
    h = hashlib.sha256()
    for term in terms:
        h.update(int_to_digits(term).encode("ascii"))
        h.update(b"\n")
    return h.hexdigest()


def run_divergence_table(n_digits: int = DIVERGENCE_DIGITS) -> dict[str, Any]:
    """Reproduce the silent-divergence table on Copeland-Erdos C."""
    digits = copeland_erdos_digits(n_digits)
    expansions_out: dict[str, Any] = {}
    for name, fn in EXPANSION_ORDER:
        truth = certified_interval(fn, digits)
        limit = len(truth)
        f64_terms = run_float64(digits, name, limit)
        dec_terms = run_decimal(digits, name, DECIMAL_PREC, limit)
        f64_div = first_divergence_index(truth, f64_terms)
        dec_div = first_divergence_index(truth, dec_terms)
        mp_div: int | None = None
        if _mpmath is not None:
            mp_terms = run_mpmath(digits, name, DECIMAL_PREC, limit)
            mp_div = first_divergence_index(truth, mp_terms)
        expansions_out[name] = {
            "certified_terms_50k": len(truth),
            "certified_50k_sha256": sha256_terms(truth),
            "float64_first_divergence_k": f64_div,
            "decimal_1000_first_divergence_k": dec_div,
            "mpmath_1000_first_divergence_k": mp_div,
        }
    return {
        "constant": "copeland_erdos_10",
        "n_digits": n_digits,
        "digits_sha256": sha256_text(digits),
        "expansions": expansions_out,
    }


def run_performance_table(n_digits: int = PERF_DIGITS) -> dict[str, Any]:
    """Reproduce the three differentiated 1M-digit performance measurements on C:

    (a) First 20 certified terms on 1M pre-loaded digits (`max_terms=20`).
    (b) Full certified prefix on 1M pre-loaded digits (`max_terms=None`).
    (c) End-to-end digit generation + certification (both top-20 measured directly
        and full certification = digit generation + pre-loaded full certification).
    """
    t0 = time.perf_counter()
    digits = copeland_erdos_digits(n_digits)
    digit_gen_s = time.perf_counter() - t0
    digits_hash = sha256_text(digits)

    expansions_out: dict[str, Any] = {}
    for name, fn in EXPANSION_ORDER:
        # (a) First 20 terms on pre-loaded 1M digits
        t0 = time.perf_counter()
        top20 = certified_interval(fn, digits, max_terms=TOP_K)
        top20_ms = (time.perf_counter() - t0) * 1000.0

        # (b) Full certified prefix on pre-loaded 1M digits
        t0 = time.perf_counter()
        full = certified_interval(fn, digits)
        full_s = time.perf_counter() - t0

        # (c) End-to-end digit generation + top-20 certification (direct measurement)
        t0 = time.perf_counter()
        fresh_digits = copeland_erdos_digits(n_digits)
        top20_e2e = certified_interval(fn, fresh_digits, max_terms=TOP_K)
        e2e_top20_ms = (time.perf_counter() - t0) * 1000.0
        if top20_e2e != top20:
            raise RuntimeError(f"Non-deterministic top-20 output for {name}")

        expansions_out[name] = {
            "top20_count": len(top20),
            "top20_sha256": sha256_terms(top20),
            "top20_preloaded_ms": round(top20_ms, 2),
            "full_certified_count": len(full),
            "full_certified_sha256": sha256_terms(full),
            "full_preloaded_s": round(full_s, 3),
            "end_to_end_top20_ms": round(e2e_top20_ms, 2),
            "end_to_end_full_s": round(digit_gen_s + full_s, 3),
        }

    return {
        "constant": "copeland_erdos_10",
        "n_digits": n_digits,
        "top_k": TOP_K,
        "digits_sha256": digits_hash,
        "digit_generation_s": round(digit_gen_s, 3),
        "expansions": expansions_out,
    }


def build_report() -> dict[str, Any]:
    """Run all JOSS tables and return the complete structured report."""
    return {
        "schema_version": 1,
        "metadata": collect_metadata(),
        "divergence_benchmark": run_divergence_table(),
        "performance_1m": run_performance_table(),
    }


def verify_against_expected(actual: dict[str, Any], expected: dict[str, Any]) -> list[str]:
    """Verify deterministic counts, divergence indices, and SHA-256 hashes.

    Wall-clock timings and host metadata depend on local hardware and are
    measured for reporting rather than checked against the reference JSON.
    """
    errors: list[str] = []

    act_div = actual["divergence_benchmark"]
    exp_div = expected["divergence_benchmark"]
    if act_div["digits_sha256"] != exp_div["digits_sha256"]:
        errors.append(
            f"50k digits_sha256 mismatch: {act_div['digits_sha256']} != {exp_div['digits_sha256']}"
        )
    for name, _ in EXPANSION_ORDER:
        a = act_div["expansions"][name]
        e = exp_div["expansions"][name]
        for key in (
            "certified_terms_50k",
            "certified_50k_sha256",
            "float64_first_divergence_k",
            "decimal_1000_first_divergence_k",
        ):
            if a[key] != e[key]:
                errors.append(f"divergence[{name}].{key}: {a[key]} != {e[key]}")
        if (
            a["mpmath_1000_first_divergence_k"] is not None
            and e["mpmath_1000_first_divergence_k"] is not None
            and a["mpmath_1000_first_divergence_k"] != e["mpmath_1000_first_divergence_k"]
        ):
            errors.append(
                f"divergence[{name}].mpmath_1000_first_divergence_k: "
                f"{a['mpmath_1000_first_divergence_k']} != {e['mpmath_1000_first_divergence_k']}"
            )

    act_perf = actual["performance_1m"]
    exp_perf = expected["performance_1m"]
    if act_perf["digits_sha256"] != exp_perf["digits_sha256"]:
        errors.append(
            f"1M digits_sha256 mismatch: {act_perf['digits_sha256']} != {exp_perf['digits_sha256']}"
        )
    for name, _ in EXPANSION_ORDER:
        a = act_perf["expansions"][name]
        e = exp_perf["expansions"][name]
        for key in (
            "top20_count",
            "top20_sha256",
            "full_certified_count",
            "full_certified_sha256",
        ):
            if a[key] != e[key]:
                errors.append(f"performance_1m[{name}].{key}: {a[key]} != {e[key]}")

    return errors


def print_summary(report: dict[str, Any]) -> None:
    """Print human-readable Markdown tables and metadata."""
    meta = report["metadata"]
    div = report["divergence_benchmark"]
    perf = report["performance_1m"]

    print(
        f"Environment: ceexp {meta['ceexp_version']} | Python {meta['python_version']} | "
        f"engine={meta['bigint_engine']} (gmpy2={meta['gmpy2_version']}) | "
        f"mpmath={meta['mpmath_version']} | CPU={meta['cpu_model']} ({meta['cpu_count']} threads)"
    )
    print(f"1M-digit C SHA-256: {perf['digits_sha256']}")
    print(f"1M-digit generation time: {perf['digit_generation_s']:.3f} s\n")

    print("### Table 1: Silent divergence on Copeland-Erdos C (50,000-digit ground truth)")
    print("| Expansion | `float64` fails at $k$ | `Decimal(1000)` fails at $k$ | `mpmath(1000)` fails at $k$ | Certified (50k) | Certified (1M) |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: |")
    for name, _ in EXPANSION_ORDER:
        d = div["expansions"][name]
        p = perf["expansions"][name]
        mp_val = d["mpmath_1000_first_divergence_k"]
        mp_str = str(mp_val) if mp_val is not None else "n/a"
        print(
            f"| `{name}` | {d['float64_first_divergence_k']} | "
            f"{d['decimal_1000_first_divergence_k']} | {mp_str} | "
            f"{d['certified_terms_50k']:,} | {p['full_certified_count']:,} |"
        )

    print("\n### Table 2: Differentiated 1,000,000-digit performance on C")
    print(
        "| Expansion | (a) Top-20 pre-loaded (ms) | (b) Full pre-loaded (s) | "
        "(c) End-to-end top-20 (ms) | (c) End-to-end full [sum: gen + (b)] (s) | Certified terms | Full SHA-256 (prefix) |"
    )
    print("| :--- | ---: | ---: | ---: | ---: | ---: | :--- |")
    for name, _ in EXPANSION_ORDER:
        p = perf["expansions"][name]
        print(
            f"| `{name}` | {p['top20_preloaded_ms']:.2f} | {p['full_preloaded_s']:.3f} | "
            f"{p['end_to_end_top20_ms']:.2f} | {p['end_to_end_full_s']:.3f} | "
            f"{p['full_certified_count']:,} | `{p['full_certified_sha256'][:16]}` |"
        )
    print(
        "\nNote: Column (c) end-to-end full is reported as the sum digit_gen_s + (b); wall-clock timings above are measured on the local host; "
        "--verify checks deterministic counts, divergence indices, and SHA-256 hashes only."
    )


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Reproduce and verify JOSS paper tables for ceexp.")
    parser.add_argument(
        "--write-expected",
        action="store_true",
        help="Write the generated results to the expected JSON file.",
    )
    parser.add_argument(
        "--verify",
        action="store_true",
        help=(
            "Verify deterministic counts, divergence indices, and SHA-256 hashes "
            "against expected JSON (local timings are measured, not checked)."
        ),
    )
    parser.add_argument(
        "--expected",
        type=Path,
        default=DEFAULT_EXPECTED,
        help=f"Path to expected JSON file (default: {DEFAULT_EXPECTED}).",
    )
    args = parser.parse_args(argv)

    report = build_report()
    print_summary(report)

    if args.write_expected:
        args.expected.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print(f"\nWrote expected results to {args.expected}")

    if args.verify:
        if not args.expected.exists():
            print(f"\nERROR: Expected results file not found: {args.expected}", file=sys.stderr)
            return 1
        expected = json.loads(args.expected.read_text(encoding="utf-8"))
        errors = verify_against_expected(report, expected)
        if errors:
            print("\nVERIFICATION FAILED:", file=sys.stderr)
            for err in errors:
                print(f"  - {err}", file=sys.stderr)
            return 1
        print(
            f"\nVERIFICATION PASSED: 100% deterministic match on counts, divergence "
            f"indices, and SHA-256 hashes against {args.expected.name} "
            f"(local timings measured, not checked)"
        )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
