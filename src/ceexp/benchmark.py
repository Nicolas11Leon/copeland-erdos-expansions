"""Precision-failure benchmark for Engel, Pierce, Luroth, and continued fractions.

Compares uncertified arithmetic engines (IEEE-754 float64, fixed-precision
Decimal, mpmath.mpf when installed, and uncertified integer truncation) against
interval-certified ground truth from ``ceexp.certified_interval``, reporting
the exact 1-based term index where silent numerical divergence occurs, along
with wall-clock time and peak memory.
"""

from __future__ import annotations

import argparse
import decimal
import json
import math
import time
import tracemalloc
from functools import partial
from pathlib import Path
from collections.abc import Callable, Sequence
from typing import Any

try:
    import mpmath
except ImportError:  # pragma: no cover - optional dependency
    mpmath = None

from .constant import (
    champernowne_digits as _champernowne_digits,
    copeland_erdos_digits,
    int_from_digits,
    int_to_digits,
)
from . import _backend
from .expansions import (
    certified_interval,
    continued_fraction,
    engel,
    luroth,
    pierce,
)

BASE_GUARD_DIGITS = 64
EXPANSIONS: dict[str, Callable[..., list[int]]] = {
    "engel": engel,
    "pierce": pierce,
    "luroth": luroth,
    "continued_fraction": continued_fraction,
}


def _base_digits_to_decimal_str(digits: list[int], base: int, n_digits: int) -> str:
    def to_int(seq: list[int], cache: dict[int, int]) -> int:
        n = len(seq)
        if n <= 64:
            acc = 0
            for d in seq:
                acc = acc * base + d
            return acc
        mid = n // 2
        rlen = n - mid
        if rlen not in cache:
            cache[rlen] = base**rlen
        return to_int(seq[:mid], cache) * cache[rlen] + to_int(seq[mid:], cache)

    num = to_int(digits, {})
    scaled = (num * (10**n_digits)) // (base ** len(digits))
    return int_to_digits(scaled).zfill(n_digits)


def run_float64(digits: str, mode: str, max_terms: int) -> list[int]:
    """Uncertified IEEE-754 float64 expansion."""
    x = float(f"0.{digits[:25]}")
    terms: list[int] = []
    for _ in range(max_terms):
        if mode == "continued_fraction":
            if not math.isfinite(x):
                break
            q = math.floor(x)
            terms.append(q)
            r = x - q
            if r <= 0.0:
                break
            x = 1.0 / r
            continue
        if x <= 0.0 or not math.isfinite(x):
            break
        a = math.floor(1.0 / x) if mode == "pierce" else math.ceil(1.0 / x)
        if a <= 0:
            break
        terms.append(a)
        if mode == "engel":
            x = a * x - 1.0
        elif mode == "pierce":
            x = 1.0 - a * x
        else:  # luroth
            x = (a - 1) * (a * x - 1.0)
    return terms


def run_decimal(digits: str, mode: str, prec: int, max_terms: int) -> list[int]:
    """Uncertified fixed-precision Decimal expansion."""
    ctx = decimal.Context(prec=prec)
    x = ctx.create_decimal(f"0.{digits[:prec + 10]}")
    one = decimal.Decimal(1)
    terms: list[int] = []
    for _ in range(max_terms):
        if mode == "continued_fraction":
            q = int(x.to_integral_value(rounding=decimal.ROUND_FLOOR))
            terms.append(q)
            r = ctx.subtract(x, decimal.Decimal(q))
            if r <= 0:
                break
            x = ctx.divide(one, r)
            continue
        if x <= 0:
            break
        inv = ctx.divide(one, x)
        rounding = decimal.ROUND_FLOOR if mode == "pierce" else decimal.ROUND_CEILING
        a = int(inv.to_integral_value(rounding=rounding))
        if a <= 0:
            break
        terms.append(a)
        prod = ctx.multiply(decimal.Decimal(a), x)
        if mode == "engel":
            x = ctx.subtract(prod, one)
        elif mode == "pierce":
            x = ctx.subtract(one, prod)
        else:  # luroth
            x = ctx.multiply(decimal.Decimal(a - 1), ctx.subtract(prod, one))
    return terms


def run_mpmath(digits: str, mode: str, dps: int, max_terms: int) -> list[int]:
    """Uncertified fixed-precision mpmath.mpf expansion."""
    if mpmath is None:
        return []
    with mpmath.workdps(dps):
        x = mpmath.mpf(f"0.{digits[:dps + 10]}")
        terms: list[int] = []
        for _ in range(max_terms):
            if mode == "continued_fraction":
                q = int(mpmath.floor(x))
                terms.append(q)
                r = x - q
                if r <= 0:
                    break
                x = 1 / r
                continue
            if x <= 0:
                break
            inv = 1 / x
            a = int(mpmath.floor(inv) if mode == "pierce" else mpmath.ceil(inv))
            if a <= 0:
                break
            terms.append(a)
            if mode == "engel":
                x = a * x - 1
            elif mode == "pierce":
                x = 1 - a * x
            else:  # luroth
                x = (a - 1) * (a * x - 1)
        return terms


def run_uncertified_truncation(
    digits: str, exp_fn: Callable[..., list[int]], trunc_digits: int, max_terms: int
) -> list[int]:
    """Uncertified rational expansion on a truncated decimal prefix."""
    prefix = digits[:trunc_digits]
    return exp_fn(int_from_digits(prefix), 10 ** len(prefix), max_terms=max_terms, guard=0)


def first_divergence_index(truth: list[int], candidate: list[int]) -> int | None:
    """Return the 1-based index of the first mismatch, or None if prefix matches."""
    limit = min(len(truth), len(candidate))
    for i in range(limit):
        if truth[i] != candidate[i]:
            return i + 1
    return None


def _measure(
    fn: Callable[[], list[int]], measure_memory: bool = False
) -> tuple[list[int], float, float | None]:
    """Run `fn` cleanly for timing; optionally measure peak KB in a separate pass."""
    ts = time.monotonic()
    res = fn()
    ms = round((time.monotonic() - ts) * 1000, 2)
    peak_kb: float | None = None
    if measure_memory:
        tracemalloc.start()
        fn()
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        peak_kb = round(peak / 1024, 1)
    return res, ms, peak_kb


def build_benchmark_constants(n_digits: int) -> dict[str, str]:
    """Build standard stress-test constants at `n_digits` decimal precision."""
    c_digits = "".join(str(d) for d in copeland_erdos_digits(n_digits))
    ch10_digits = "".join(str(d) for d in _champernowne_digits(n_digits, 10))
    n_hex = math.ceil(n_digits * math.log(10) / math.log(16)) + BASE_GUARD_DIGITS
    ch16_digits = _base_digits_to_decimal_str(
        _champernowne_digits(n_hex, 16), 16, n_digits
    )
    return {
        "copeland_erdos_10": c_digits,
        "champernowne_10": ch10_digits,
        "champernowne_16": ch16_digits,
    }


def run_benchmark(
    n_digits: int = 50_000,
    decimal_precs: tuple[int, ...] = (50, 200, 1000),
    trunc_digits: tuple[int, ...] = (500, 2000),
    modes: tuple[str, ...] = ("engel", "pierce", "luroth", "continued_fraction"),
    measure_memory: bool = False,
) -> dict[str, Any]:
    """Benchmark uncertified engines against interval-certified ground truth."""
    if n_digits <= 0:
        raise ValueError("n_digits must be a positive integer")
    constants = build_benchmark_constants(n_digits)
    cases: dict[str, Any] = {}
    report: dict[str, Any] = {
        "n_digits": n_digits,
        "backend": "gmpy2" if _backend.gmpy2 is not None else "python-int",
        "mpmath_version": getattr(mpmath, "__version__", None),
        "cases": cases,
    }

    for name, digits in constants.items():
        case_entry: dict[str, object] = {}
        for mode in modes:
            exp_fn = EXPANSIONS[mode]
            truth, cert_ms, cert_kb = _measure(
                partial(certified_interval, exp_fn, digits), measure_memory=measure_memory
            )
            max_terms = len(truth)
            engines: dict[str, object] = {}

            def record(
                label: str,
                fn: Callable[[], list[int]],
                _truth: list[int] = truth,
                _engines: dict[str, object] = engines,
            ) -> None:
                cand, ms, kb = _measure(fn, measure_memory=measure_memory)
                div_k = first_divergence_index(_truth, cand)
                entry: dict[str, object] = {
                    "terms_produced": len(cand),
                    "first_divergence_k": div_k,
                    "elapsed_ms": ms,
                }
                if kb is not None:
                    entry["peak_kb"] = kb
                if div_k is not None:
                    t_val = _truth[div_k - 1]
                    e_val = cand[div_k - 1]
                    entry["truth_term"] = (
                        f"-{int_to_digits(-t_val)}" if t_val < 0 else int_to_digits(t_val)
                    )[:24]
                    entry["engine_term"] = (
                        f"-{int_to_digits(-e_val)}" if e_val < 0 else int_to_digits(e_val)
                    )[:24]
                _engines[label] = entry

            record("float64", partial(run_float64, digits, mode, max_terms))
            for prec in decimal_precs:
                record(
                    f"decimal_{prec}",
                    partial(run_decimal, digits, mode, prec, max_terms),
                )
                if mpmath is not None:
                    record(
                        f"mpmath_{prec}",
                        partial(run_mpmath, digits, mode, prec, max_terms),
                    )
            for td in trunc_digits:
                if td < n_digits:
                    record(
                        f"trunc_{td}",
                        partial(run_uncertified_truncation, digits, exp_fn, td, max_terms),
                    )

            entry_mode: dict[str, Any] = {
                "certified_terms": max_terms,
                "certified_elapsed_ms": cert_ms,
                "engines": engines,
            }
            if cert_kb is not None:
                entry_mode["certified_peak_kb"] = cert_kb
            case_entry[mode] = entry_mode
        cases[name] = case_entry
    return report


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="ceexp-bench",
        description="Run the precision-failure benchmark for ceexp.",
    )
    parser.add_argument(
        "n_digits",
        nargs="?",
        type=int,
        default=50_000,
        help="Number of decimal digits to benchmark (must be > 0, default: 50000).",
    )
    parser.add_argument(
        "--memory",
        action="store_true",
        help="Measure peak KB separately via tracemalloc.",
    )
    parser.add_argument(
        "--output",
        help="Optional output JSON path (default: ./precision_benchmark.json in CWD).",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> None:
    parser = _build_parser()
    args = parser.parse_args(list(argv) if argv is not None else None)
    n_digits: int = args.n_digits
    if n_digits <= 0:
        parser.error("n_digits must be a positive integer")
    report = run_benchmark(n_digits=n_digits, measure_memory=args.memory)

    out_path = Path(args.output) if args.output is not None else Path.cwd() / "precision_benchmark.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    print(
        f"Precision-failure benchmark (N={n_digits:,} digits, "
        f"backend={report['backend']}, mpmath={report['mpmath_version']})"
    )
    for name, modes in report["cases"].items():
        for mode, data in modes.items():
            summary = ", ".join(
                f"{eng}=k@{info['first_divergence_k']}"
                if info["first_divergence_k"] is not None
                else f"{eng}=ok({info['terms_produced']})"
                for eng, info in data["engines"].items()
            )
            mem_str = (
                f", {data['certified_peak_kb']:.0f}KB"
                if "certified_peak_kb" in data
                else ""
            )
            print(
                f"  {name:18s} [{mode:18s}] cert={data['certified_terms']:5d} "
                f"({data['certified_elapsed_ms']:.0f}ms{mem_str}) -> {summary}"
            )
    print(f"Saved report to {out_path}")
    if _backend.gmpy2 is None:
        print('Tip: install optional GMP acceleration (`pip install "ceexp[fast]"`) for up to 8x faster certification.')


if __name__ == "__main__":
    main()
