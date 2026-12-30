"""Lists, tuples, ranges, arrays and views at the bridge to ``ceexp-core`` (#515, S20 of the
audit of 4.2.0).

``bridge`` times the sides of a native call apart, on one tree: reading the input (integers
below 1, which ``pattern_radicals`` reads and skips), the window of radicals, the public
``rad_sequence_buffer``, and copies between lists and buffers. Each line is the median over the
rounds of the best batch of a fresh process of one thread; the first line runs again at the end
as the control (``A'``).

``calls`` compares two trees on the operators and analyzers that take integers, over the same
primes in a list, an ``array`` and a view, in fresh processes whose order changes at random in
each round, the old tree twice (``A/A``): the best over the rounds, and one digest of all the
results, or the script stops. Without ``--native`` it times the Python loops.

    PYTHONPATH=src python3 benchmarks/bench_arrays.py bridge
    python3 benchmarks/bench_arrays.py calls --base-src OLD/src --src src --native NATIVE

``NATIVE`` is the folder that holds the package ``ceexp_core``. Compile the bytecode of both
trees first (``python3 -m compileall``), and give them paths of the same length.
"""

from __future__ import annotations

import argparse
import json
import os
import random
import statistics
import subprocess
import sys

BRIDGE = r"""
import json, sys, time
from array import array
sys.modules["gmpy2"] = None
from ceexp import primes_up_to, primes_up_to_buffer
from ceexp.operators import rad_sequence_buffer
from ceexp_core import _native as native
n, turn = int(sys.argv[1]), int(sys.argv[2])
low, span = range(-n - 9, -9), range(1_000_003, 1_000_003 + n)
buffer = array("Q", span)
view = memoryview(buffer)
limit = 4_000_000 if n >= 100_000 else 40_000 if n >= 4_096 else 320
count = len(primes_up_to(limit))
calls = {
    "read: range": lambda x=low: native.pattern_radicals(x, 0, n),
    "read: list": lambda x=list(low): native.pattern_radicals(x, 0, n),
    "read: tuple": lambda x=tuple(low): native.pattern_radicals(x, 0, n),
    "rad_window: range": lambda: native.rad_window(span, 0, n),
    "rad_window: list": lambda x=list(span): native.rad_window(x, 0, n),
    "rad_sequence_buffer: range": lambda: rad_sequence_buffer(span),
    "rad_sequence_buffer: list": lambda x=list(span): rad_sequence_buffer(x),
    "rad_sequence_buffer: tuple": lambda x=tuple(span): rad_sequence_buffer(x),
    "rad_sequence_buffer: array": lambda: rad_sequence_buffer(buffer),
    "rad_sequence_buffer: view": lambda: rad_sequence_buffer(view),
    "copy: array.tolist()": lambda: buffer.tolist(),
    "copy: array(list)": lambda x=list(span): array("Q", x),
    "copy: bytes(view)": lambda: bytes(view),
    "primes_up_to, each prime": lambda: primes_up_to(limit),
    "primes_up_to_buffer, each prime": lambda: primes_up_to_buffer(limit),
}
def best(f):
    start = time.perf_counter(); f(); once = time.perf_counter() - start
    k, out, end = max(1, int(0.004 / once)), 1e9, time.perf_counter() + 0.02
    while True:
        start = time.perf_counter()
        for _ in range(k): f()
        now = time.perf_counter(); out = min(out, (now - start) / k)
        if now > end: return out
names = list(calls); turn %= len(names)
order = names[turn:] + names[:turn]
out = {name: best(calls[name]) for name in (order[::-1] if turn % 2 else order)}
out["read: range (A')"] = best(calls["read: range"])
want = list(calls["rad_sequence_buffer: list"]())
assert all(list(f()) == want for name, f in calls.items() if name.startswith("rad_sequence_buffer"))
assert native.pattern_radicals(low, 0, n) == ([], n)
assert list(primes_up_to_buffer(limit)) == primes_up_to(limit)
print(json.dumps({"primes": count, "times": out}))
"""

CALLS = r"""
import hashlib, json, sys, time
from array import array
from collections import deque
import ceexp
from ceexp import operators as o
from ceexp.analyzers import analyze_modular_thermometer, detect_patterns
sys.set_int_max_str_digits(0)  # the text of the sums of the thermometer
drain = lambda it: deque(it, 0)
calls = {
    "rad_sequence": lambda s: drain(o.rad_sequence(s)),
    "iter_modular_residue": lambda s: drain(o.iter_modular_residue(s, base=10)),
    "diag_rad": lambda s: drain(o.diag_rad(s, s)),
    "rad_sequence_buffer": o.rad_sequence_buffer,
    "detect_patterns": detect_patterns,
    "analyze_modular_thermometer": lambda s: analyze_modular_thermometer(s, base=10),
    "concat_digits": o.concat_digits,
    "pad_const": lambda s: o.pad_const(s, 2),
    "pad_linear": lambda s: o.pad_linear(s, start_zeros=0, step=0),
    "cross_pad": lambda s: o.cross_pad(s, s, cap_zeros=2),
    "hex_combine": lambda s: o.hex_combine(s, s, s, cap_zeros=2),
}
text = {  # the result of a call as text, where its repr is not enough
    "rad_sequence": lambda s: list(o.rad_sequence(s)),
    "iter_modular_residue": lambda s: list(o.iter_modular_residue(s, base=10)),
    "diag_rad": lambda s: list(o.diag_rad(s, s)),
    "rad_sequence_buffer": lambda s: list(o.rad_sequence_buffer(s)),
}
out, digest, primes = {}, hashlib.sha256(), ceexp.primes_up_to_buffer(700_000)
for n in map(int, sys.argv[1].split(",")):
    view = primes[:n]
    for name, f in calls.items():
        for kind, seq in (("list", view.tolist()), ("array", array("Q", view)), ("view", view)):
            best, spent = 1e9, 0.0
            while spent < 0.012:
                start = time.perf_counter(); r = f(seq); taken = time.perf_counter() - start
                best = min(best, taken); spent += taken
            out[f"{name}|{n}|{kind}"] = best
        digest.update(repr(text[name](seq) if name in text else r).encode())
print(json.dumps([out, digest.hexdigest()]))
"""


def _child(code: str, args: list[str], path: str | None) -> str:
    env = {k: v for k, v in os.environ.items() if k != "CEEXP_BACKEND"}
    env.setdefault("RAYON_NUM_THREADS", "1")
    if path is not None:
        env["PYTHONPATH"] = path
    done = subprocess.run([sys.executable, "-c", code, *args], env=env, capture_output=True, text=True)
    if done.returncode:
        raise SystemExit(done.stderr[-2000:])
    return done.stdout


def bridge(rounds: int, sizes: list[int]) -> None:
    runs: dict[int, list[dict[str, float]]] = {n: [] for n in sizes}
    primes: dict[int, int] = {}
    for turn in range(rounds):
        for n in sizes:
            got = json.loads(_child(BRIDGE, [str(n), str(turn)], None))
            runs[n].append(got["times"])
            primes[n] = got["primes"]
    print("| Step | " + " | ".join(f"{n:,} values" for n in sizes) + " |\n| :--- |" + " ---: |" * len(sizes))
    for name in sorted(runs[sizes[0]][0]):
        per = (statistics.median(r[name] for r in runs[n]) / (primes[n] if "prime" in name else n) for n in sizes)
        print(f"| {name} | " + " | ".join(f"{t * 1e9:.1f} ns" for t in per) + " |")


def calls(base: str, src: str, native: str, rounds: int, sizes: list[int], seed: int) -> None:
    sides = {"old": base, "old'": base, "new": src}
    rng, best, digests = random.Random(seed), {}, set()  # type: ignore[var-annotated]
    for _ in range(rounds):
        for side in rng.sample(list(sides), 3):
            path = os.pathsep.join(filter(None, (sides[side], native)))
            times, digest = json.loads(_child(CALLS, [",".join(map(str, sizes))], path))
            digests.add(digest)
            for key, t in times.items():
                best[key, side] = min(t, best.get((key, side), t))
    if len(digests) != 1:
        raise SystemExit(f"the trees disagree: {sorted(digests)}")
    print("| Call | Terms | Input | Old (ns/term) | New | New / old | A/A |\n| :--- | ---: | :--- |" + " ---: |" * 4)
    for key in dict.fromkeys(key for key, _ in best):
        name, n, kind = key.split("|")
        old, control, new = (best[key, side] / int(n) * 1e9 for side in ("old", "old'", "new"))
        print(f"| `{name}` | {int(n):,} | {kind} | {old:,.1f} | {new:,.1f} | {new / old:.3f} | {control / old:.3f} |")
    print(f"\n{rounds} rounds, one digest: {digests.pop()[:16]}")


def main() -> None:
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument("group", choices=("bridge", "calls"))
    parser.add_argument("--base-src", help="calls: the src folder of the old tree")
    parser.add_argument("--src", default="src", help="calls: the src folder of the new tree")
    parser.add_argument("--native", default="", help="calls: the folder of the package ceexp_core, for both trees")
    parser.add_argument("--rounds", type=int, default=11)
    parser.add_argument("--sizes", type=int, nargs="+")
    parser.add_argument("--seed", type=int, default=515)
    args = parser.parse_args()
    if args.group == "bridge":
        bridge(args.rounds, args.sizes or [64, 4_096, 100_000])
    elif args.base_src is None:
        parser.error("calls needs --base-src")
    else:
        calls(args.base_src, args.src, args.native, args.rounds, args.sizes or [4_096, 50_000], args.seed)


if __name__ == "__main__":
    main()
