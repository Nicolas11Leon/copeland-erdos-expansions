"""Reproducible random-access block latency benchmark for `.ceexp` v3 checkpoints (B3.2, #357).

Measures container size, `CeexpReader.verify_block` (open reader) and `verify_ceexp_block`
(one-shot reopen) latencies (p50 / p95 / max across deterministic random block indices, plus
alternated A/A best-of-rounds on the middle block) at any scale up to 10^7+ terms.

Example (10^7 CF terms from 10.5M Copeland-Erdos digits):
    PYTHONPATH=src python benchmarks/bench_ceexp_block_latency.py --digits 10500000 --max-terms 10000000
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence
import platform
import random
import statistics
import sys
import time

import ceexp
from ceexp import _backend


def _percentile(sorted_vals: Sequence[float], p: float) -> float:
    if not sorted_vals:
        raise ValueError("sorted_vals must be non-empty")
    idx = min(len(sorted_vals) - 1, int(round((p / 100.0) * (len(sorted_vals) - 1))))
    return sorted_vals[idx]


def _alternated_aa_ms(fn: object, rounds: int = 15) -> tuple[float, float]:
    """Return ``(best_ms, aa_ratio)`` over ``rounds`` alternated A/A pairs."""
    if not callable(fn):
        raise TypeError("fn must be callable")
    best_a = float("inf")
    best_b = float("inf")
    for r in range(rounds):
        t0 = time.perf_counter()
        fn()
        dt0 = (time.perf_counter() - t0) * 1e3
        t1 = time.perf_counter()
        fn()
        dt1 = (time.perf_counter() - t1) * 1e3
        if r % 2 == 0:
            best_a = min(best_a, dt0)
            best_b = min(best_b, dt1)
        else:
            best_b = min(best_b, dt0)
            best_a = min(best_a, dt1)
    return min(best_a, best_b), (best_a / best_b if best_b > 0.0 else float("inf"))


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="Benchmark `.ceexp` v3 Merkle block latency (B3.2, #357)")
    parser.add_argument("--algorithm", default="continued_fraction", choices=("continued_fraction", "luroth"))
    parser.add_argument("--digits", type=int, default=10_500_000, help="Copeland-Erdos prefix digits")
    parser.add_argument("--max-terms", type=int, default=10_000_000, help="Maximum certified terms")
    parser.add_argument(
        "--block-sizes",
        type=int,
        nargs="+",
        default=[50_000, 100_000],
        help="Checkpoint block sizes to benchmark",
    )
    parser.add_argument("--samples", type=int, default=64, help="Deterministic random block queries per size")
    parser.add_argument("--rounds", type=int, default=15, help="Alternated A/A rounds on middle block")
    parser.add_argument("--seed", type=int, default=20261219, help="PRNG seed for block sampling")
    args = parser.parse_args(argv)

    print(f"Python: {sys.version.split()[0]} ({platform.machine()}, {platform.system()})")
    print(f"ceexp: {ceexp.__version__} | backend: {_backend.current_backend()}")

    t0 = time.perf_counter()
    digits = ceexp.copeland_erdos_digits(args.digits)
    cert = ceexp.certify_expansion(args.algorithm, digits, max_terms=args.max_terms)
    gen_s = time.perf_counter() - t0
    print(f"Certified {len(cert.terms):,} {args.algorithm} terms from {args.digits:,} digits in {gen_s:.2f} s\n")

    print(
        "| Block size | Blocks | Size (MB) | Reader p50 (ms) | Reader p95 (ms) | "
        "One-shot p50 (ms) | One-shot p95 (ms) | Mid best / A/A (reader) | Mid best / A/A (one-shot) |"
    )
    print("| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    rng = random.Random(args.seed)
    for bs in args.block_sizes:
        blob = ceexp.to_ceexp(cert, block_size=bs)
        reader = ceexp.CeexpReader(blob)
        root = reader.merkle_root_sha256
        n_blocks = reader.block_count
        indices = [rng.randrange(n_blocks) for _ in range(args.samples)]

        r_times: list[float] = []
        o_times: list[float] = []
        for idx in indices:
            ts = time.perf_counter()
            res_r = reader.verify_block(idx)
            r_times.append((time.perf_counter() - ts) * 1e3)
            if not res_r.ok:
                raise RuntimeError(f"Reader verify_block({idx}) failed: {res_r.detail}")

            ts = time.perf_counter()
            res_o = ceexp.verify_ceexp_block(blob, idx, expected_merkle_root=root)
            o_times.append((time.perf_counter() - ts) * 1e3)
            if not res_o.ok or res_o.terms != res_r.terms:
                raise RuntimeError(f"One-shot verify_ceexp_block({idx}) failed: {res_o.detail}")

        r_times.sort()
        o_times.sort()
        mid = n_blocks // 2
        best_r, aa_r = _alternated_aa_ms(lambda: reader.verify_block(mid), rounds=args.rounds)
        best_o, aa_o = _alternated_aa_ms(
            lambda: ceexp.verify_ceexp_block(blob, mid, expected_merkle_root=root),
            rounds=args.rounds,
        )
        print(
            f"| {bs:,} | {n_blocks:,} | {len(blob) / 1e6:.2f} | "
            f"{statistics.median(r_times):.2f} | {_percentile(r_times, 95):.2f} | "
            f"{statistics.median(o_times):.2f} | {_percentile(o_times, 95):.2f} | "
            f"{best_r:.2f} ms ({aa_r:.4f}) | {best_o:.2f} ms ({aa_o:.4f}) |"
        )


if __name__ == "__main__":
    main()
