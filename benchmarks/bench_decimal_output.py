"""Decimal output of a real (#433): ``sqrt(2).digits(d)`` cold and warm, against another tree.

``NLPReal.digits`` refines the interval of a real until its endpoints agree at ``d`` places,
then writes the text. Since 4.2.0, ``iv_to_decimal_rounded`` scales the endpoints by ``5**d``
and shifts them by ``bits - d`` instead of multiplying them by ``10**d`` and shifting by
``bits``, and writes one text when they agree. A cold call builds ``sqrt(2)`` and asks for its
digits, so it pays the interval and the text; a warm call asks the same object again, which
keeps its interval, and pays the text alone.

Each column runs in a fresh process per round, in an order that rotates and reverses from
one round to the next: the base tree (``--base-src``, ``--base-native``) twice, the second
time as an A/A control, then this tree. ``--config`` hides ``gmpy2`` and ``ceexp-core`` from
the processes as ``bench_release.py`` does. A process keeps, for each number of places, the
best time of a batch of at least 50 ms and three calls, cold then warm. The table gives the
best over the rounds and the ratio to the base. Every column must give the digits of
``isqrt(2 * 10**(2 * d))``.

    python3 benchmarks/bench_decimal_output.py --base-src /path/to/v4.1.0/src \\
        --base-native /path/to/core-4.1.0 --native /path/to/core --config rust --rounds 21
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
from pathlib import Path

PLACES = (1_000, 10_000, 30_000)
KINDS = ("cold", "warm")
HIDDEN = {"stdlib": "gmpy2,ceexp_core", "gmpy2": "ceexp_core", "rust": "gmpy2", "rust+gmpy2": ""}

CHILD = r"""
import hashlib, json, sys, time
for name in filter(None, sys.argv[1].split(",")):
    sys.modules[name] = None
from ceexp import _backend
from ceexp.compute import sqrt
out = {"backends": [bool(getattr(_backend, "HAS_RUST", False)), bool(_backend.HAS_GMPY2)]}
for places in json.loads(sys.argv[2]):
    row = {}
    warm = sqrt(2)
    text = warm.digits(places, rounding="truncate")
    for kind in ("cold", "warm"):
        best, spent, reps = float("inf"), 0.0, 0
        while spent < 0.05 or reps < 3:
            x = sqrt(2) if kind == "cold" else warm
            start = time.perf_counter()
            text = x.digits(places, rounding="truncate")
            elapsed = time.perf_counter() - start
            best, spent, reps = min(best, elapsed), spent + elapsed, reps + 1
        row[kind] = best
    row["sha256"] = hashlib.sha256(text.encode()).hexdigest()
    out[str(places)] = row
print(json.dumps(out))
"""


def run(src: str, native: str | None, hidden: str) -> dict[str, object]:
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "CEEXP_BACKEND")}
    env["PYTHONPATH"] = os.pathsep.join(path for path in (src, native) if path)
    done = subprocess.run(
        [sys.executable, "-c", CHILD, hidden, json.dumps(PLACES)],
        check=True,
        capture_output=True,
        text=True,
        env=env,
    )
    result: dict[str, object] = json.loads(done.stdout)
    return result


def expected_digest(places: int) -> str:
    """SHA-256 of the truncated digits of sqrt(2), from ``isqrt`` alone."""
    digits = str(math.isqrt(2 * 10 ** (2 * places)))
    return hashlib.sha256(f"{digits[0]}.{digits[1:]}".encode()).hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--rounds", type=int, default=7)
    parser.add_argument("--base-src", required=True, help="source tree of the base, such as v4.1.0/src")
    parser.add_argument("--base-native", help="folder of the ceexp_core package of the base")
    parser.add_argument("--src", default=str(Path(__file__).resolve().parents[1] / "src"))
    parser.add_argument("--native", help="folder of the ceexp_core package of this tree")
    parser.add_argument("--config", choices=sorted(HIDDEN), default="stdlib")
    parser.add_argument("--json", type=Path, help="also write every time to this file")
    args = parser.parse_args()
    sys.set_int_max_str_digits(0)
    want = {str(places): expected_digest(places) for places in PLACES}
    hidden = HIDDEN[args.config]
    columns = [(args.base_src, args.base_native)] * 2 + [(args.src, args.native)]
    times: list[dict[str, list[float]]] = [{} for _ in columns]
    for rnd in range(args.rounds):
        order = list(range(len(columns)))
        order = order[rnd % len(order) :] + order[: rnd % len(order)]
        if rnd % 2:
            order.reverse()
        for i in order:
            out = run(*columns[i], hidden)
            if out["backends"] != [args.config.startswith("rust"), args.config.endswith("gmpy2")]:
                raise SystemExit(f"column {i} ran on the backends {out['backends']}, not {args.config}")
            for places in PLACES:
                row = out[str(places)]
                assert isinstance(row, dict)
                if row["sha256"] != want[str(places)]:
                    raise SystemExit(f"column {i} gives other digits of sqrt(2) at {places:,} places")
                for kind in KINDS:
                    times[i].setdefault(f"{kind} {places}", []).append(row[kind])
        print(f"round {rnd + 1} of {args.rounds}", file=sys.stderr, flush=True)
    if args.json:
        args.json.write_text(json.dumps({"config": args.config, "rounds": args.rounds, "times": times}))
    print(f"| call ({args.config}) | base | A/A | this tree | this tree / base | speed-up |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: |")
    for places in PLACES:
        for kind in KINDS:
            key = f"{kind} {places}"
            base, control, this = (min(t[key]) for t in times)
            print(
                f"| {kind}, {places:,} places | {base * 1e3:,.2f} ms | {control / base:.3f} "
                f"| {this * 1e3:,.2f} ms | {this / base:.3f} | {base / this:.2f}× |"
            )


if __name__ == "__main__":
    main()
