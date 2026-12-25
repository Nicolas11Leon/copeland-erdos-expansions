"""``NLPReal`` through an explicit stack against another tree (#440).

Each call of ``CALLS`` builds a new expression, so that its caches start empty, and asks for its
digits or its interval. The calls run in fresh processes on two trees, the base and this one
(``--src``), and on the base again as an A/A control, in an order that rotates and turns around
from one round to the next. A process times every call as the best of a batch of at least 50 ms
and three calls, and returns the SHA-256 of the results, which must be the same in every column.
The calls are short expressions, where the cost of a generator per operation weighs most, and
the deep chains of ``tests/test_frozen_v4_1_0.py`` at depths that 4.1.0 reaches. ``--config``
hides ``gmpy2`` and ``ceexp-core`` as ``bench_release.py`` does.

    python3 benchmarks/bench_nlpreal_depth.py --base-src /path/to/base/src --config stdlib --rounds 7
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

HIDDEN = {"stdlib": "gmpy2,ceexp_core", "gmpy2": "ceexp_core", "rust": "gmpy2", "rust+gmpy2": ""}

CALLS = {
    "sqrt(2) + sqrt(3) * sqrt(5), 1,000 digits": "(sqrt(2) + sqrt(3) * sqrt(5)).digits(1000)",
    "(a + b) / (a - b) of roots, 300 digits": "(lambda a, b: (a + b) / (a - b))(sqrt(7), sqrt(3)).digits(300)",
    "ln(1 + sqrt(2)), 300 digits": "ln(1 + sqrt(2)).digits(300)",
    "exp(sin(1/3)) * atan(2), 200 digits": "(exp(sin(NLPReal(1) / 3)) * atan(NLPReal(2))).digits(200)",
    "(1 + sqrt(2)) ** 7 - root, 300 digits": "((1 + sqrt(2)) ** 7 - nth_root(NLPReal(5), 3)).digits(300)",
    "sqrt(2) < sqrt(3), comparison": "sqrt(2) < sqrt(3)",
    "sum of 256 roots, intervals at 128 and 512 bits": "deep('sum', 256)",
    "shared leaf, 256 nodes": "deep('shared', 256)",
    "products and quotients, 128 nodes": "deep('muldiv', 128)",
}

CHILD = r"""
import hashlib, json, sys, time
for name in filter(None, sys.argv[1].split(",")):
    sys.modules[name] = None
from ceexp import _backend
from ceexp.compute import NLPReal, atan, exp, ln, nth_root, sin, sqrt

def chain(shape, n):
    if shape == "sum":
        x = sqrt(2)
        for i in range(1, n):
            x = x + sqrt(i % 11 + 2)
        return x
    leaf = sqrt(3)
    y = leaf
    for i in range(1, n):
        if i % 2:
            y = y + leaf
        elif shape == "shared":
            y = y - leaf
        else:
            y = y * leaf / (leaf + 1)
    return y

def deep(shape, n):
    x = chain(shape, n)
    return [(iv.lo, iv.hi, iv.bits) for iv in (x.interval(128), x.interval(512))]

names = {"NLPReal": NLPReal, "atan": atan, "exp": exp, "ln": ln, "nth_root": nth_root, "sin": sin, "sqrt": sqrt, "deep": deep}
calls = json.loads(sys.argv[2])
out = {"native": _backend.native() is not None, "gmpy2": bool(_backend.HAS_GMPY2)}
for key, code in calls.items():
    fn = eval("lambda: " + code, names)
    best, spent, reps = float("inf"), 0.0, 0
    while spent < 0.05 or reps < 3:
        start = time.perf_counter()
        result = fn()
        elapsed = time.perf_counter() - start
        best, spent, reps = min(best, elapsed), spent + elapsed, reps + 1
    out[key] = {"time": best, "sha256": hashlib.sha256(repr(result).encode()).hexdigest()}
print(json.dumps(out))
"""


def child(src: str, native: str | None, hidden: str) -> dict[str, object]:
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "CEEXP_BACKEND")}
    env["PYTHONPATH"] = os.pathsep.join(path for path in (src, native) if path)
    done = subprocess.run(
        [sys.executable, "-c", CHILD, hidden, json.dumps(CALLS)], check=True, capture_output=True, text=True, env=env
    )
    result: dict[str, object] = json.loads(done.stdout)
    return result


def fmt(seconds: float) -> str:
    if seconds < 1e-3:
        return f"{seconds * 1e6:,.1f} µs"
    return f"{seconds * 1e3:,.2f} ms" if seconds < 1 else f"{seconds:,.3f} s"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--rounds", type=int, default=7)
    parser.add_argument("--base-src", required=True, help="source tree of the base")
    parser.add_argument("--base-native", help="folder of the ceexp_core package of the base")
    parser.add_argument("--src", default=str(Path(__file__).resolve().parents[1] / "src"))
    parser.add_argument("--native", help="folder of the ceexp_core package of this tree")
    parser.add_argument("--config", choices=sorted(HIDDEN), default="stdlib")
    parser.add_argument("--json", type=Path, help="also write every time to this file")
    args = parser.parse_args()
    hidden = HIDDEN[args.config]
    columns = [(args.base_src, args.base_native)] * 2 + [(args.src, args.native)]
    times: list[dict[str, list[float]]] = [{} for _ in columns]
    outputs: dict[str, str] = {}
    for rnd in range(args.rounds):
        order = list(range(len(columns)))
        order = order[rnd % len(order) :] + order[: rnd % len(order)]
        if rnd % 2:
            order.reverse()
        for i in order:
            out = child(*columns[i], hidden)
            if [out.pop("native"), out.pop("gmpy2")] != [args.config.startswith("rust"), args.config.endswith("gmpy2")]:
                raise SystemExit(f"column {i} ran on other backends than {args.config}")
            for key, row in out.items():
                assert isinstance(row, dict)
                if outputs.setdefault(key, row["sha256"]) != row["sha256"]:
                    raise SystemExit(f"column {i} gives another result for {key}")
                times[i].setdefault(key, []).append(row["time"])
        print(f"round {rnd + 1} of {args.rounds}", file=sys.stderr, flush=True)
    if args.json:
        args.json.write_text(json.dumps({"config": args.config, "rounds": args.rounds, "outputs": outputs, "times": times}))
    print(f"| NLPReal ({args.config}) | base | A/A | this tree | this tree / base | speed-up |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: |")
    for key in CALLS:
        old, control, this = (min(t[key]) for t in times)
        print(f"| {key} | {fmt(old)} | {control / old:.3f} | {fmt(this)} | {this / old:.3f} | {old / this:.2f}× |")


if __name__ == "__main__":
    main()
