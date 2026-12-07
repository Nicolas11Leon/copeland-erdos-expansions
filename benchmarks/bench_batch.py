"""Benchmark serial vs. parallel ``ceexp.certify_batch()`` execution.

Compares in-process serial execution (``max_workers=1``) against multi-process
parallel execution (``max_workers=min(4, os.cpu_count() or 1)``) across 8
constants of 100,000 decimal digits (Copeland-Erdos, Champernowne, and periodic
digit expansions across ``continued_fraction``, ``luroth``, ``engel``, and
``pierce``), plus a 1,000-digit small-input control showing process-spawn
overhead on short inputs.

Run with stdlib only:
    PYTHONPATH=src python3 benchmarks/bench_batch.py

Run with gmpy2:
    PYTHONPATH=src uv run --no-project --with gmpy2 python3 benchmarks/bench_batch.py
"""
from __future__ import annotations

import argparse
import gc
import os
import statistics
import sys
import time
from typing import Any

import ceexp
from ceexp import _backend


def _champernowne_str(n_digits: int) -> str:
    return "".join(map(str, ceexp.champernowne_digits(n_digits, base=10)))


def _periodic_str(pattern: str, n_digits: int) -> str:
    reps, rem = divmod(n_digits, len(pattern))
    return pattern * reps + pattern[:rem]


def build_tasks(n_digits: int) -> list[tuple[str, str]]:
    """Construct 8 deterministic ``(expansion, digits)`` tasks of length ``n_digits``."""
    ce_digits = ceexp.copeland_erdos_digits(n_digits)
    champ_digits = _champernowne_str(n_digits)
    per_a = _periodic_str("142857", n_digits)
    per_b = _periodic_str("31415926", n_digits)
    return [
        ("continued_fraction", ce_digits),
        ("luroth", ce_digits),
        ("continued_fraction", champ_digits),
        ("luroth", champ_digits),
        ("continued_fraction", per_a),
        ("luroth", per_b),
        ("engel", ce_digits),
        ("pierce", champ_digits),
    ]


def _measure_batch(
    tasks: list[tuple[str, str]],
    *,
    max_workers: int,
    repeats: int,
) -> tuple[list[ceexp.ExpansionCertificate], list[float]]:
    samples: list[float] = []
    certs: list[ceexp.ExpansionCertificate] = []
    for _ in range(repeats):
        gc.collect()
        t0 = time.perf_counter()
        certs = ceexp.certify_batch(tasks, max_workers=max_workers)
        samples.append(time.perf_counter() - t0)
    return certs, samples


def run_benchmark(
    *,
    n_digits: int = 100_000,
    small_digits: int = 1_000,
    workers: int | None = None,
    repeats: int = 3,
) -> dict[str, Any]:
    """Run serial vs. parallel ``certify_batch`` benchmarks and verify parity."""
    cpu_count = os.cpu_count() or 1
    par_workers = workers if workers is not None else min(4, cpu_count)
    engine = "gmpy2" if _backend.gmpy2 is not None else "stdlib"

    results: dict[str, Any] = {
        "engine": engine,
        "python_version": sys.version.split()[0],
        "cpu_count": cpu_count,
        "parallel_workers": par_workers,
        "repeats": repeats,
        "cases": [],
    }

    for label, digits_len in (("small_control", small_digits), ("large_batch", n_digits)):
        tasks = build_tasks(digits_len)
        seq_certs, seq_samples = _measure_batch(tasks, max_workers=1, repeats=repeats)
        par_certs, par_samples = _measure_batch(
            tasks, max_workers=par_workers, repeats=repeats
        )

        seq_sig = [(c.algorithm, c.terms_sha256, c.interval_sha256) for c in seq_certs]
        par_sig = [(c.algorithm, c.terms_sha256, c.interval_sha256) for c in par_certs]
        if seq_sig != par_sig:
            raise AssertionError(f"Serial vs. parallel digest mismatch on {label} ({digits_len} digits)")

        seq_med = statistics.median(seq_samples)
        par_med = statistics.median(par_samples)
        speedup = seq_med / par_med if par_med > 0 else float("inf")
        total_terms = sum(len(c.terms) for c in seq_certs)

        results["cases"].append(
            {
                "label": label,
                "n_tasks": len(tasks),
                "digits_per_task": digits_len,
                "total_terms": total_terms,
                "serial_median_s": seq_med,
                "parallel_median_s": par_med,
                "speedup": speedup,
                "serial_samples_s": seq_samples,
                "parallel_samples_s": par_samples,
            }
        )
    return results


def main() -> None:
    parser = argparse.ArgumentParser(description="Benchmark ceexp.certify_batch() serial vs. parallel.")
    parser.add_argument("--digits", type=int, default=100_000, help="Digits per task (default: 100000).")
    parser.add_argument(
        "--small-digits",
        type=int,
        default=1_000,
        help="Small control digits per task (default: 1000).",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=None,
        help="Parallel workers (default: min(4, os.cpu_count())).",
    )
    parser.add_argument("--repeats", type=int, default=3, help="Timing repeats per mode (default: 3).")
    args = parser.parse_args()

    res = run_benchmark(
        n_digits=args.digits,
        small_digits=args.small_digits,
        workers=args.workers,
        repeats=args.repeats,
    )
    print(
        f"ceexp.certify_batch benchmark | engine={res['engine']} | "
        f"python={res['python_version']} | cpus={res['cpu_count']} | "
        f"workers=1 vs {res['parallel_workers']} | repeats={res['repeats']}"
    )
    print(
        f"{'Case':<15} {'Tasks':>5} {'Digits':>8} {'Terms':>10} "
        f"{'Serial (s)':>11} {'Parallel (s)':>13} {'Speedup':>9}"
    )
    for case in res["cases"]:
        print(
            f"{case['label']:<15} {case['n_tasks']:>5d} {case['digits_per_task']:>8d} "
            f"{case['total_terms']:>10d} {case['serial_median_s']:>11.4f} "
            f"{case['parallel_median_s']:>13.4f} {case['speedup']:>8.2f}x"
        )


if __name__ == "__main__":
    main()
