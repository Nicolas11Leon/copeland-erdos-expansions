"""``NLPReal.digits`` against earlier releases (#443, #556).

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

``--short`` measures calls of 20 to 1,000 places instead, which take microseconds: each process
repeats every call of ``SHORT`` on a new object for ``--seconds`` and keeps the best time, and the
processes of the columns take turns. ``--backend`` sets the one that runs; a column needs no native
module under ``stdlib``. It prints how many times faster than the first column each one is, and
its time in microseconds.

    python3 benchmarks/bench_nlpreal_digits.py --short --rounds 5 --backend stdlib \\
        --column 4.2.1=/path/421/src: --column 4.3.0=src:
"""

from __future__ import annotations

import argparse
import json
import math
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

SHORT = {
    "exp(3/2)": "exp(Fraction(3, 2))",
    "ln(7/5)": "ln(Fraction(7, 5))",
    "sin(3/2)": "sin(Fraction(3, 2))",
    "tan(3/2)": "tan(Fraction(3, 2))",
    "atan(3/2)": "atan(Fraction(3, 2))",
    "(3/2)^sqrt(2)": "NLPReal(Fraction(3, 2)) ** sqrt(2)",
    "ln(1 + sqrt(2))": "ln(1 + sqrt(2))",
    "exp(3/2) / ln(7/5)": "exp(Fraction(3, 2)) / ln(Fraction(7, 5))",
    "sin(3/2) cos(3/2)": "sin(Fraction(3, 2)) * cos(Fraction(3, 2))",
    "sqrt(2)": "sqrt(2)",
    "3^(1/3)": "nth_root(3, 3)",
    "sqrt(2) + sqrt(3)": "sqrt(2) + sqrt(3)",
    "sqrt(2) sqrt(3)": "sqrt(2) * sqrt(3)",
    "pi e": "pi * e",
    "chain of 16 sums and products": "reduce(lambda y, k: (y + Fraction(1, k + 3)) * sqrt(k + 2), range(16), sqrt(2))",
}
SHORT_PLACES = (20, 50, 100, 1_000)

SHORT_CHILD = r"""
import json, sys, time
from fractions import Fraction
from functools import reduce
from ceexp import _backend
from ceexp.compute import NLPReal, atan, cos, e, exp, ln, nth_root, pi, sin, sqrt, tan

calls, places, seconds = json.loads(sys.argv[1])
clock = time.perf_counter_ns
times, texts = {}, {}
for label, code in calls.items():
    make = eval("lambda: " + code)
    for d in places:
        best, end = None, time.perf_counter() + seconds
        while best is None or time.perf_counter() < end:
            x = make()
            start = clock()
            text = x.digits(d)
            elapsed = clock() - start
            best = elapsed if best is None else min(best, elapsed)
        times[f"{label}|{d}"], texts[f"{label}|{d}"] = best, text
print(json.dumps({"backends": _backend.available_backends(), "times": times, "texts": texts}))
"""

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


def short(columns: list[tuple[str, str, str]], args: argparse.Namespace) -> None:
    """The calls of ``SHORT``: each round runs every column once, in an order that turns around."""
    calls = {label: code for label, code in SHORT.items() if not args.only or label in args.only}
    places = args.places or SHORT_PLACES
    job = json.dumps((calls, places, args.seconds))
    times: list[dict[str, list[int]]] = [{} for _ in columns]
    texts: dict[str, str] = {}
    for rnd in range(args.rounds):
        for i in range(len(columns)) if rnd % 2 == 0 else reversed(range(len(columns))):
            name, src, native = columns[i]
            env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"} | {"CEEXP_BACKEND": args.backend}
            env["PYTHONPATH"] = os.pathsep.join(path for path in (src, native) if path)
            done = subprocess.run([sys.executable, "-c", SHORT_CHILD, job], check=True, capture_output=True, text=True, env=env)
            out = json.loads(done.stdout)
            for key, text in out["texts"].items():
                if texts.setdefault(key, text) != text:
                    raise SystemExit(f"column {name} gives other digits for {key}")
                times[i].setdefault(key, []).append(out["times"][key])
        print(f"round {rnd + 1} of {args.rounds}", file=sys.stderr, flush=True)
    best = [{key: min(values) for key, values in column.items()} for column in times]
    for i, (name, _, _) in enumerate(columns[1:], start=1):
        print(f"\n{columns[0][0]} / {name}, backend {args.backend}:\n")
        print("| Call | " + " | ".join(f"{d:,} places" for d in places) + " |")
        print("| :--- |" + " ---: |" * len(places))
        ratios: dict[int, list[float]] = {d: [] for d in places}
        for label in calls:
            cells = []
            for d in places:
                base, mine = best[0][f"{label}|{d}"], best[i][f"{label}|{d}"]
                ratios[d].append(base / mine)
                cells.append(f"{base / mine:.1f}× ({mine / 1e3:.1f})")
            print(f"| `{label}` | " + " | ".join(cells) + " |")
        print("| Geometric mean | " + " | ".join(f"{math.exp(statistics.fmean(map(math.log, ratios[d]))):.1f}×" for d in places) + " |")


def fmt(seconds: float) -> str:
    return f"{seconds * 1e3:,.1f} ms" if seconds < 1 else f"{seconds:,.3f} s"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--rounds", type=int, default=5)
    parser.add_argument("--column", action="append", required=True, help="NAME=SRC:NATIVE, the first is the base")
    parser.add_argument("--only", nargs="*", help="labels of EXPRESSIONS to run (default: all)")
    parser.add_argument("--places", nargs="*", type=int, help="sizes of PLACES to run (default: all)")
    parser.add_argument("--json", type=Path, help="also write every time to this file")
    parser.add_argument("--short", action="store_true", help="the calls of SHORT, which take microseconds")
    parser.add_argument("--seconds", type=float, default=0.05, help="of each short call in a process")
    parser.add_argument("--backend", default="auto", help="of the short calls: auto, rust, gmpy2 or stdlib")
    args = parser.parse_args()
    columns: list[tuple[str, str, str]] = []
    for spec in args.column:
        name, paths = spec.split("=", 1)
        src, native = paths.split(":", 1)
        columns.append((name, src, native))
    # The A/A control: the base again.
    columns.insert(1, (columns[0][0] + "'", columns[0][1], columns[0][2]))
    if args.short:
        short(columns, args)
        return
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
