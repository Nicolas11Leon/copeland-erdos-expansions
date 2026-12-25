"""Rational interval certificates (#435): certify and verify 24 terms of a continued fraction, against another tree.

``certify_rational_interval`` puts dyadic endpoints over the larger power of two by a shift,
writes ``hi_num`` from the text of ``lo_num`` when the endpoints are equal or less than
``10**18`` apart, and certifies at most 128 terms of a continued fraction on an outer interval
of ``6 n + 64`` bits first. The workload is that of the backlog: 16 intervals of each class,
with numerators of 32,768 bits that are consecutive, equal or 20 apart over ``2**32768``, and
consecutive over ``2**32768 + 123`` (seed 424242), and 24 terms.

Each column runs in a fresh process per round, in an order that rotates and reverses from
one round to the next: the base tree (``--base-src``, ``--base-native``) twice, the second
time as an A/A control, then this tree. ``--config`` hides ``gmpy2`` and ``ceexp-core`` from
the processes as ``bench_release.py`` does. A process keeps, for each class and call, the best
time of a batch of at least 50 ms and three passes over the 16 intervals, and the peak that
``tracemalloc`` traces while it certifies the first interval of the class. The table gives the
best over the rounds, per interval, and the ratio to the base. Every column must give the same
certificates.

    python3 benchmarks/bench_rational_interval.py --base-src /path/to/v4.1.0/src \\
        --base-native /path/to/core-4.1.0 --native /path/to/core --config stdlib --rounds 21
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

CLASSES = ("adjacent", "equal", "width20", "nondyadic")
CALLS = ("certify", "verify")
HIDDEN = {"stdlib": "gmpy2,ceexp_core", "gmpy2": "ceexp_core", "rust": "gmpy2", "rust+gmpy2": ""}

CHILD = r"""
import hashlib, json, random, sys, time, tracemalloc
for name in filter(None, sys.argv[1].split(",")):
    sys.modules[name] = None
from fractions import Fraction
from ceexp import _backend
from ceexp.certificate import certify_rational_interval, verify_certificate
out = {"backends": [bool(getattr(_backend, "HAS_RUST", False)), bool(_backend.HAS_GMPY2)]}
rng = random.Random(424242)
big = 1 << 32768
seeds = {}
for kind in json.loads(sys.argv[2]):
    den = big + 123 if kind == "nondyadic" else big
    step = {"adjacent": 1, "equal": 0, "width20": 20, "nondyadic": 1}[kind]
    seeds[kind] = []
    for _ in range(16):
        num = rng.randrange(den // 8, den)
        seeds[kind].append((Fraction(num, den), Fraction(num + step, den)))

def best_of(call):
    best, spent, reps = float("inf"), 0.0, 0
    while spent < 0.05 or reps < 3:
        start = time.perf_counter()
        result = call()
        elapsed = time.perf_counter() - start
        best, spent, reps = min(best, elapsed), spent + elapsed, reps + 1
    return best, result

for kind, pairs in seeds.items():
    certify = lambda: [certify_rational_interval("continued_fraction", lo, hi, max_terms=24) for lo, hi in pairs]
    row = {}
    row["certify"], certs = best_of(certify)
    row["verify"], verdicts = best_of(lambda: [verify_certificate(c).status for c in certs])
    if set(verdicts) != {"OK"}:
        raise SystemExit(f"{kind}: verdicts {sorted(set(verdicts))}")
    tracemalloc.start()
    certify_rational_interval("continued_fraction", *pairs[0], max_terms=24)
    row["peak"] = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    digest = hashlib.sha256()
    for c in certs:
        digest.update("|".join((c.lo_num, c.hi_num, c.den, c.terms_sha256, c.interval_sha256)).encode())
    row["sha256"] = digest.hexdigest()
    out[kind] = row
print(json.dumps(out))
"""


def run(src: str, native: str | None, hidden: str) -> dict[str, object]:
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "CEEXP_BACKEND")}
    env["PYTHONPATH"] = os.pathsep.join(path for path in (src, native) if path)
    done = subprocess.run(
        [sys.executable, "-c", CHILD, hidden, json.dumps(CLASSES)],
        check=True,
        capture_output=True,
        text=True,
        env=env,
    )
    result: dict[str, object] = json.loads(done.stdout)
    return result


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
    hidden = HIDDEN[args.config]
    columns = [(args.base_src, args.base_native)] * 2 + [(args.src, args.native)]
    times: list[dict[str, list[float]]] = [{} for _ in columns]
    digests: dict[str, str] = {}
    for rnd in range(args.rounds):
        order = list(range(len(columns)))
        order = order[rnd % len(order) :] + order[: rnd % len(order)]
        if rnd % 2:
            order.reverse()
        for i in order:
            out = run(*columns[i], hidden)
            if out["backends"] != [args.config.startswith("rust"), args.config.endswith("gmpy2")]:
                raise SystemExit(f"column {i} ran on the backends {out['backends']}, not {args.config}")
            for kind in CLASSES:
                row = out[kind]
                assert isinstance(row, dict)
                if digests.setdefault(kind, row["sha256"]) != row["sha256"]:
                    raise SystemExit(f"column {i} gives other certificates for the class {kind}")
                for key in (*CALLS, "peak"):
                    times[i].setdefault(f"{key} {kind}", []).append(row[key])
        print(f"round {rnd + 1} of {args.rounds}", file=sys.stderr, flush=True)
    if args.json:
        meta = {"config": args.config, "rounds": args.rounds, "digests": digests}
        args.json.write_text(json.dumps({**meta, "times": times}))
    print(f"| call ({args.config}), per interval | base | A/A | this tree | this tree / base | speed-up |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: |")
    for kind in CLASSES:
        for call in CALLS:
            old, control, this = (min(t[f"{call} {kind}"]) / 16 for t in times)
            print(
                f"| {call}, {kind} | {old * 1e3:,.3f} ms | {control / old:.3f} "
                f"| {this * 1e3:,.3f} ms | {this / old:.3f} | {old / this:.2f}× |"
            )
    print()
    print(f"| peak of certify ({args.config}) | base | this tree | this tree / base |")
    print("| :--- | ---: | ---: | ---: |")
    for kind in CLASSES:
        old, _, this = (min(t[f"peak {kind}"]) for t in times)
        print(f"| {kind} | {old:,.0f} B | {this:,.0f} B | {this / old:.3f} |")


if __name__ == "__main__":
    main()
