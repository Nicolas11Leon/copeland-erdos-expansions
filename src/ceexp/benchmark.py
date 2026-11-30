"""Precision-failure benchmark for Engel and Pierce expansions.

Compares uncertified arithmetic engines (IEEE-754 float64, fixed-precision
Decimal, and uncertified integer truncation) against interval-certified
ground truth from ``ceexp.certified_interval``, reporting the exact 1-based
term index where silent numerical divergence occurs.
"""

from __future__ import annotations

import decimal
import json
import math
import sys
import time
from pathlib import Path
from typing import Callable

from .constant import concatenation_digits, copeland_erdos_digits, digits_in_base
from .expansions import certified_interval, engel, pierce

BASE_GUARD_DIGITS = 64


def _champernowne_digits(n_digits: int, base: int) -> list[int]:
    out: list[int] = []
    k = 1
    while len(out) < n_digits:
        out.extend(digits_in_base(k, base))
        k += 1
    return out[:n_digits]


def _base_digits_to_decimal_str(digits: list[int], base: int, n_digits: int) -> str:
    sys.set_int_max_str_digits(max(10000, n_digits + 100))
    # Divide-and-conquer conversion to avoid O(n^2) Horner on large inputs.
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
    return str(scaled).zfill(n_digits)


def run_float64(digits: str, mode: str, max_terms: int) -> list[int]:
    """Uncertified IEEE-754 float64 Engel/Pierce expansion."""
    x = float(f"0.{digits[:25]}")
    terms: list[int] = []
    for _ in range(max_terms):
        if x <= 0.0 or not math.isfinite(x):
            break
        a = math.ceil(1.0 / x) if mode == "engel" else math.floor(1.0 / x)
        if a <= 0:
            break
        terms.append(a)
        x = (a * x - 1.0) if mode == "engel" else (1.0 - a * x)
    return terms


def run_decimal(digits: str, mode: str, prec: int, max_terms: int) -> list[int]:
    """Uncertified fixed-precision Decimal Engel/Pierce expansion."""
    ctx = decimal.Context(prec=prec)
    x = ctx.create_decimal(f"0.{digits[:prec + 10]}")
    one = decimal.Decimal(1)
    rounding = decimal.ROUND_CEILING if mode == "engel" else decimal.ROUND_FLOOR
    terms: list[int] = []
    for _ in range(max_terms):
        if x <= 0:
            break
        inv = ctx.divide(one, x)
        a = int(inv.to_integral_value(rounding=rounding))
        if a <= 0:
            break
        terms.append(a)
        prod = ctx.multiply(decimal.Decimal(a), x)
        x = ctx.subtract(prod, one) if mode == "engel" else ctx.subtract(one, prod)
    return terms


def run_uncertified_truncation(
    digits: str, exp_fn: Callable[..., list[int]], trunc_digits: int, max_terms: int
) -> list[int]:
    """Uncertified rational expansion on a truncated decimal prefix."""
    prefix = digits[:trunc_digits]
    return exp_fn(int(prefix), 10 ** len(prefix), max_terms=max_terms, guard=0)


def first_divergence_index(truth: list[int], candidate: list[int]) -> int | None:
    """Return the 1-based index of the first mismatch, or None if prefix matches."""
    limit = min(len(truth), len(candidate))
    for i in range(limit):
        if truth[i] != candidate[i]:
            return i + 1
    return None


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
) -> dict[str, object]:
    """Benchmark uncertified engines against interval-certified ground truth."""
    constants = build_benchmark_constants(n_digits)
    report: dict[str, object] = {"n_digits": n_digits, "cases": {}}

    for name, digits in constants.items():
        case_entry: dict[str, object] = {}
        for mode, exp_fn in (("engel", engel), ("pierce", pierce)):
            t0 = time.monotonic()
            truth = certified_interval(exp_fn, digits)
            cert_ms = round((time.monotonic() - t0) * 1000, 2)
            max_terms = len(truth)

            engines: dict[str, object] = {}

            def record(label: str, fn: Callable[[], list[int]]) -> None:
                ts = time.monotonic()
                cand = fn()
                ms = round((time.monotonic() - ts) * 1000, 2)
                div_k = first_divergence_index(truth, cand)
                entry: dict[str, object] = {
                    "terms_produced": len(cand),
                    "first_divergence_k": div_k,
                    "elapsed_ms": ms,
                }
                if div_k is not None:
                    entry["truth_term"] = str(truth[div_k - 1])[:24]
                    entry["engine_term"] = str(cand[div_k - 1])[:24]
                engines[label] = entry

            record("float64", lambda: run_float64(digits, mode, max_terms))
            for prec in decimal_precs:
                record(
                    f"decimal_{prec}",
                    lambda p=prec: run_decimal(digits, mode, p, max_terms),
                )
            for td in trunc_digits:
                if td < n_digits:
                    record(
                        f"trunc_{td}",
                        lambda d=td: run_uncertified_truncation(
                            digits, exp_fn, d, max_terms
                        ),
                    )

            case_entry[mode] = {
                "certified_terms": max_terms,
                "certified_elapsed_ms": cert_ms,
                "engines": engines,
            }
        report["cases"][name] = case_entry
    return report


def main() -> None:
    n_digits = int(sys.argv[1]) if len(sys.argv) > 1 else 50_000
    report = run_benchmark(n_digits=n_digits)

    out_path = (
        Path(__file__).resolve().parent.parent.parent
        / "experiments"
        / "results"
        / "precision_benchmark.json"
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    print(f"Precision-failure benchmark (N={n_digits:,} certified digits)")
    for name, modes in report["cases"].items():
        for mode, data in modes.items():
            summary = ", ".join(
                f"{eng}=k@{info['first_divergence_k']}"
                if info["first_divergence_k"] is not None
                else f"{eng}=ok({info['terms_produced']})"
                for eng, info in data["engines"].items()
            )
            print(
                f"  {name:18s} [{mode:6s}] cert={data['certified_terms']:3d} "
                f"({data['certified_elapsed_ms']:.0f}ms) -> {summary}"
            )
    print(f"Saved report to {out_path}")


if __name__ == "__main__":
    main()
