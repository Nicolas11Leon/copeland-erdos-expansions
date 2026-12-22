"""First window of the Python prime sieve (#430): 64, 256, 1,024 and 65,536 odd numbers.

Each first window doubles up to the default segment of 65,536 odd numbers. The calls take
the first 1, 10, 100, 10,000 and 1,000,000 primes of an unbounded stream, and every prime
below 10^7 of a bounded one, from the Python sieve of ``iter_primes``
(``ceexp.generators.primes._python_primes``). With ``--base-src`` the first column times the
Python sieve of another source tree instead of a first window of 65,536. The sieve of
4.1.0 has no first window: it starts with the 32,768 odd numbers below 65,536, then full
segments.

Each column runs in a fresh process per round, in an order that rotates and reverses from
one round to the next. A process keeps, for each call, the best time of a batch of at least
50 ms and three calls; the table gives the best over the rounds and the ratio to the first
column, which runs twice, the second time as an A/A control. Every column must give the
same sum of primes.

    PYTHONPATH=src python3 benchmarks/bench_prime_window.py --base-src /path/to/v4.1.0/src
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

CALLS = (("first", 1), ("first", 10), ("first", 100), ("first", 10_000), ("first", 1_000_000), ("below", 10**7))
FIRSTS = (64, 256, 1_024, 65_536)

CHILD = r"""
import json, sys, time
from itertools import islice
sys.path.insert(0, sys.argv[1])
from ceexp.generators import primes
if int(sys.argv[2]):
    primes._FIRST_SEGMENT_SIZE = int(sys.argv[2])
out = {}
for kind, n in json.loads(sys.argv[3]):
    best, spent, reps = float("inf"), 0.0, 0
    while spent < 0.05 or reps < 3:
        start = time.perf_counter()
        if kind == "first":
            total = sum(islice(primes._python_primes(None, 1 << 16), n))
        else:
            total = sum(primes._python_primes(n, 1 << 16))
        elapsed = time.perf_counter() - start
        best, spent, reps = min(best, elapsed), spent + elapsed, reps + 1
    out[f"{kind} {n}"] = [best, total]
print(json.dumps(out))
"""


def run(src: str, first: int) -> dict[str, list[float]]:
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "CEEXP_BACKEND")}
    done = subprocess.run(
        [sys.executable, "-I", "-c", CHILD, src, str(first), json.dumps(CALLS)],
        check=True,
        capture_output=True,
        text=True,
        env=env,
    )
    result: dict[str, list[float]] = json.loads(done.stdout)
    return result


def cell(seconds: float) -> str:
    return f"{seconds * 1e6:,.1f} µs" if seconds < 1e-3 else f"{seconds * 1e3:,.2f} ms"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--rounds", type=int, default=7)
    parser.add_argument("--base-src", help="source tree whose Python sieve is the first column")
    args = parser.parse_args()
    src = str(Path(__file__).resolve().parents[1] / "src")
    base = (args.base_src, 0) if args.base_src else (src, FIRSTS[-1])
    columns = [base, base] + [(src, first) for first in FIRSTS]
    best: list[dict[str, float]] = [{} for _ in columns]
    sums: dict[str, float] = {}
    for rnd in range(args.rounds):
        order = list(range(len(columns)))
        order = order[rnd % len(order) :] + order[: rnd % len(order)]
        if rnd % 2:
            order.reverse()
        for i in order:
            for call, (seconds, total) in run(*columns[i]).items():
                if sums.setdefault(call, total) != total:
                    raise SystemExit(f"{call}: column {i} gives another sum of primes")
                best[i][call] = min(best[i].get(call, float("inf")), seconds)
        print(f"round {rnd + 1} of {args.rounds}", file=sys.stderr, flush=True)
    head = "4.1.0" if args.base_src else "65,536"
    print(f"| call | {head} | A/A | " + " | ".join(f"{first:,}" for first in FIRSTS) + " |")
    print("| :--- | ---: | ---: |" + " ---: |" * len(FIRSTS))
    for kind, n in CALLS:
        call = f"{kind} {n}"
        ratios = " | ".join(f"{best[i][call] / best[0][call]:.3f}" for i in range(1, len(columns)))
        label = f"first {n:,} primes" if kind == "first" else f"primes below 10^{len(str(n)) - 1}"
        print(f"| {label} | {cell(best[0][call])} | {ratios} |")


if __name__ == "__main__":
    main()
