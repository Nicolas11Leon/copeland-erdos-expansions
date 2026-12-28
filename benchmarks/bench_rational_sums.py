"""Sums of rationals reduced once, at the end, against once per term (#515, S17 of the audit
of 4.2.0).

Two trees run the cylinders of ``ceexp.compute``, ``reconstruct_oppenheim``,
``oppenheim_expansion`` and ``analyze_borwein_staircase`` on prefixes of 1 to 1,183 terms, in
pure Python, with ``gmpy2`` and with ``ceexp-core``. Each round starts a fresh process of one
thread per side, in a random order, the old tree twice (``A/A``); a process reports the best of
five batches of 2 ms at least, and the table gives the median over the rounds. Every side must
give the same digest of all the results, or the script stops.

    python3 benchmarks/bench_rational_sums.py --base-src OLD/src --src src --native NATIVE

``NATIVE`` is the folder that holds the package ``ceexp_core``; without it the third table is
left out. ``--only`` keeps the calls whose name contains a text.
"""

from __future__ import annotations

import argparse
import json
import os
import random
import statistics
import subprocess
import sys

CHILD = r"""
import hashlib, json, sys, time
for name in filter(None, sys.argv[1].split(",")): sys.modules[name] = None
from fractions import Fraction
import ceexp
from ceexp import compute
from ceexp.analyzers import analyze_borwein_staircase
from ceexp.oppenheim import ENGEL, LUROTH, SYLVESTER, oppenheim_expansion, reconstruct_oppenheim
digits, calls = ceexp.copeland_erdos_digits(1_000), {}
terms = {name: ceexp.certify_expansion(name, digits).terms for name in ("engel", "pierce", "luroth")}
for k in (1, 3, 10, 40, None):
    for name in terms:
        t = terms[name][:k]
        calls[f"cylinder_from_{name}, {k or len(t)} terms"] = lambda f=getattr(compute, "cylinder_from_" + name), t=t: f(t)
    for name, scheme in (("engel", ENGEL), ("luroth", LUROTH)):
        t = list(terms[name][:k or 200])
        calls[f"reconstruct_oppenheim {name}, {len(t)} terms"] = lambda t=t, s=scheme: reconstruct_oppenheim(t, s)
for d in (12, 300, 1_000):
    x = Fraction(int(digits[:d]), 10**d)
    for scheme, k in ((ENGEL, 10), (ENGEL, 200), (LUROTH, 200), (SYLVESTER, 6)):
        calls[f"oppenheim_expansion {scheme.name}, {d:,} digits, {k} terms"] = lambda x=x, s=scheme, k=k: oppenheim_expansion(x, s, k)
for n in (2, 40, 400):
    calls[f"analyze_borwein_staircase, {n} terms"] = lambda n=n: analyze_borwein_staircase(range(1, n + 1), terms=n)
calls = {name: f for name, f in calls.items() if sys.argv[2] in name}
out = {}
for name, f in calls.items():
    start = time.perf_counter(); f(); once = time.perf_counter() - start
    k, best = max(1, int(0.002 / once)), 1e9
    for _ in range(5):
        start = time.perf_counter()
        for _ in range(k): f()
        best = min(best, (time.perf_counter() - start) / k)
    out[name] = best
print(json.dumps([out, hashlib.sha256(repr([f() for f in calls.values()]).encode()).hexdigest()]))
"""
CONFIGS = (("pure Python", "gmpy2,ceexp_core"), ("gmpy2", "ceexp_core"), ("ceexp-core", "gmpy2"))


def main() -> None:
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument("--base-src", required=True, help="the src folder of the old tree")
    parser.add_argument("--src", default="src", help="the src folder of the new tree")
    parser.add_argument("--native", default="", help="the folder of the package ceexp_core, for both trees")
    parser.add_argument("--rounds", type=int, default=11)
    parser.add_argument("--only", default="", help="keep the calls whose name contains this text")
    parser.add_argument("--seed", type=int, default=515)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    sides = {"old": args.base_src, "old'": args.base_src, "new": args.src}
    for config, hidden in CONFIGS if args.native else CONFIGS[:2]:
        runs: dict[str, list[dict[str, float]]] = {side: [] for side in sides}
        digests = set()
        for _ in range(args.rounds):
            for side in rng.sample(list(sides), 3):
                env = {k: v for k, v in os.environ.items() if k != "CEEXP_BACKEND"}
                env["PYTHONPATH"] = os.pathsep.join(filter(None, (sides[side], args.native)))
                env["RAYON_NUM_THREADS"] = "1"
                done = subprocess.run([sys.executable, "-c", CHILD, hidden, args.only], env=env, capture_output=True, text=True)
                if done.returncode:
                    raise SystemExit(done.stderr[-2000:])
                times, digest = json.loads(done.stdout)
                runs[side].append(times)
                digests.add(digest)
        if len(digests) != 1:
            raise SystemExit(f"{config}: the trees disagree")
        print(f"\n| {config} | Old (µs) | New (µs) | New / old | A/A |\n| :--- |" + " ---: |" * 4)
        for name in runs["old"][0]:
            old, control, new = (statistics.median(r[name] for r in runs[side]) for side in sides)
            print(f"| {name} | {old * 1e6:,.2f} | {new * 1e6:,.2f} | {new / old:.3f} | {control / old:.3f} |")
        print(f"\n{args.rounds} rounds, one digest: {digests.pop()[:16]}", flush=True)


if __name__ == "__main__":
    main()
