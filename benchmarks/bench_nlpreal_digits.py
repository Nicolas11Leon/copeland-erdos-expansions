"""``NLPReal.digits`` on balls against earlier releases (#443).

Each call of ``CALLS`` builds a new expression, so that its caches start empty, and asks for its
digits, in a fresh process, once: from 10,000 places a call takes long enough to time alone. The
calls run on each column of ``--column NAME=SRC:NATIVE`` (the sources and the folder of the
``ceexp_core`` package of a tree), and on the first column again as an A/A control, in an order
that rotates and turns around from one round to the next. A process returns the time of the call,
the growth of its resident memory during it (``VmHWM`` after ``clear_refs``, Linux) and the
SHA-256 of the text, which must be the same in every column. It prints the best, the median and
the slowest round of each column, and the peak memory, as protocol A5.2 asks, and writes each
result to stderr as it comes. ``--places`` and ``--only`` choose the sizes and the expressions:
at 100,000 places a call of the intervals of 4.1.0 takes minutes on the elementary functions.

    python3 benchmarks/bench_nlpreal_digits.py --rounds 5 \\
        --column 4.0.0=/path/400/src:/path/core400 --column 4.1.0=/path/410/src:/path/core410 \\
        --column 4.2.0=src:/path/core
"""

from __future__ import annotations

import argparse
import json
import os
import statistics
import subprocess
import sys
from pathlib import Path

EXPRESSIONS = {
    "sqrt(2) + 3^(1/3) / 7": "sqrt(2) + nth_root(3, 3) / 7",
    "(sqrt(2) sqrt(3) - 1/3)^3 / 5^(1/5)": "(sqrt(2) * sqrt(3) - Fraction(1, 3)) ** 3 / nth_root(5, 5)",
    "pi e - ln2": "pi * e - ln2",
    "exp(sin(1/3)) atan(7/5)": "exp(sin(Fraction(1, 3))) * atan(Fraction(7, 5))",
}
PLACES = (10_000, 30_000, 100_000)
CALLS = {f"{label}, {d:,} places": (code, d) for label, code in EXPRESSIONS.items() for d in PLACES}

CHILD = r"""
import hashlib, json, sys, time
from fractions import Fraction
from ceexp import _backend
from ceexp.compute import atan, e, exp, ln2, nth_root, pi, sin, sqrt

def status(field):
    with open("/proc/self/status") as f:
        for line in f:
            if line.startswith(field):
                return int(line.split()[1])
    raise KeyError(field)

sys.set_int_max_str_digits(0)
code, places = json.loads(sys.argv[1])
names = {"Fraction": Fraction, "atan": atan, "e": e, "exp": exp, "ln2": ln2, "nth_root": nth_root, "pi": pi, "sin": sin, "sqrt": sqrt}
x = eval(code, names)
before = status("VmRSS:")
with open("/proc/self/clear_refs", "w") as f:
    f.write("5")
start = time.perf_counter()
text = x.digits(places)
elapsed = time.perf_counter() - start
peak = status("VmHWM:")
print(json.dumps({
    "native": _backend.native() is not None,
    "time": elapsed,
    "peak_kib": peak - before,
    "sha256": hashlib.sha256(text.encode()).hexdigest(),
}))
"""


def child(src: str, native: str, call: tuple[str, int]) -> dict[str, object]:
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "CEEXP_BACKEND")}
    env["PYTHONPATH"] = os.pathsep.join(path for path in (src, native) if path)
    done = subprocess.run(
        [sys.executable, "-c", CHILD, json.dumps(call)], check=True, capture_output=True, text=True, env=env
    )
    result: dict[str, object] = json.loads(done.stdout)
    return result


def fmt(seconds: float) -> str:
    return f"{seconds * 1e3:,.1f} ms" if seconds < 1 else f"{seconds:,.3f} s"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--rounds", type=int, default=5)
    parser.add_argument("--column", action="append", required=True, help="NAME=SRC:NATIVE, the first is the base")
    parser.add_argument("--only", nargs="*", help="labels of EXPRESSIONS to run (default: all)")
    parser.add_argument("--places", nargs="*", type=int, help="sizes of PLACES to run (default: all)")
    parser.add_argument("--json", type=Path, help="also write every time to this file")
    args = parser.parse_args()
    columns: list[tuple[str, str, str]] = []
    for spec in args.column:
        name, paths = spec.split("=", 1)
        src, native = paths.split(":", 1)
        columns.append((name, src, native))
    # The A/A control: the base again.
    columns.insert(1, (columns[0][0] + "'", columns[0][1], columns[0][2]))
    calls = {
        key: call
        for key, call in CALLS.items()
        if (not args.only or key.split(",")[0] in args.only) and (not args.places or call[1] in args.places)
    }
    times: dict[str, list[list[float]]] = {key: [[] for _ in columns] for key in calls}
    peaks: dict[str, list[list[int]]] = {key: [[] for _ in columns] for key in calls}
    outputs: dict[str, str] = {}
    for rnd in range(args.rounds):
        order = list(range(len(columns)))
        order = order[rnd % len(order) :] + order[: rnd % len(order)]
        if rnd % 2:
            order.reverse()
        for key, call in calls.items():
            for i in order:
                out = child(columns[i][1], columns[i][2], call)
                if not out["native"]:
                    raise SystemExit(f"column {columns[i][0]} ran without ceexp-core")
                if outputs.setdefault(key, str(out["sha256"])) != out["sha256"]:
                    raise SystemExit(f"column {columns[i][0]} gives other digits for {key}")
                times[key][i].append(float(out["time"]))  # type: ignore[arg-type]
                peaks[key][i].append(int(out["peak_kib"]))  # type: ignore[call-overload]
                print(json.dumps({"round": rnd + 1, "call": key, "column": columns[i][0], **out}), file=sys.stderr, flush=True)
        print(f"round {rnd + 1} of {args.rounds}", file=sys.stderr, flush=True)
    if args.json:
        args.json.write_text(json.dumps({"columns": [c[0] for c in columns], "rounds": args.rounds, "outputs": outputs, "times": times, "peaks_kib": peaks}))
    names = [c[0] for c in columns]
    print("| Call | " + " | ".join(f"{n} best / median / p95" for n in names) + " | A/A | " + " | ".join(f"{names[0]} / {n}" for n in names[2:]) + " |")
    print("| :--- |" + " ---: |" * (len(names) + 1 + len(names) - 2))
    for key in calls:
        cells = []
        for t in times[key]:
            s = sorted(t)
            cells.append(f"{fmt(s[0])} / {fmt(statistics.median(s))} / {fmt(s[-1])}")
        base = min(times[key][0])
        control = min(times[key][1]) / base
        ratios = [f"{base / min(t):.2f}×" for t in times[key][2:]]
        print(f"| {key} | " + " | ".join(cells) + f" | {control:.3f} | " + " | ".join(ratios) + " |")
    print()
    print("| Call | " + " | ".join(f"{n} peak (MiB, median)" for n in names) + " |")
    print("| :--- |" + " ---: |" * len(names))
    for key in calls:
        print(f"| {key} | " + " | ".join(f"{statistics.median(p) / 1024:.1f}" for p in peaks[key]) + " |")


if __name__ == "__main__":
    main()
