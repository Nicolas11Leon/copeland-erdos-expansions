"""Certificates of digit sequences (#434): certify, verify and a ``.ceexp`` round trip, against another tree.

``certify_expansion`` on a sequence of digits checks the digits once and derives
``(lo_num, hi_num, den)`` with ``_canonical_base_endpoints``: from the text of the digits in
base 10, by linear conversions in the bases 2, 4, 8, 16, 32 and 256, and with ``hi_num`` as
the decimal successor of ``lo_num``. ``verify_certificate`` and the interval section of
``.ceexp`` v3 share that derivation. The backlog measures the first call on a tuple of 32,768
decimal digits and 24 terms of the continued fraction; the other rows hold values of about
65,536 bits in other bases.

Each column runs in a fresh process per round, in an order that rotates and reverses from
one round to the next: the base tree (``--base-src``, ``--base-native``) twice, the second
time as an A/A control, then this tree. ``--config`` hides ``gmpy2`` and ``ceexp-core`` from
the processes as ``bench_release.py`` does. A process keeps, for each case, the best time of a
batch of at least 50 ms and three calls, and the peak that ``tracemalloc`` traces during one
call of ``certify_expansion``. The table gives the best over the rounds and the ratio to the
base. Every column must give the same endpoints and digests.

    python3 benchmarks/bench_certificate_endpoints.py --base-src /path/to/v4.1.0/src \\
        --base-native /path/to/core-4.1.0 --native /path/to/core --config stdlib --rounds 21
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

# (base, number of digits): 32,768 decimal digits as in the backlog, then about 65,536 bits.
CASES = ((10, 32_768), (2, 65_536), (16, 16_384), (256, 8_192), (3, 41_349), (1000, 6_576))
CALLS = ("certify", "verify", "ceexp")
HIDDEN = {"stdlib": "gmpy2,ceexp_core", "gmpy2": "ceexp_core", "rust": "gmpy2", "rust+gmpy2": ""}

CHILD = r"""
import hashlib, json, random, sys, time, tracemalloc
for name in filter(None, sys.argv[1].split(",")):
    sys.modules[name] = None
from ceexp import _backend
from ceexp.certificate import ExpansionCertificate, certify_expansion, verify_certificate
out = {"backends": [bool(getattr(_backend, "HAS_RUST", False)), bool(_backend.HAS_GMPY2)]}

def best_of(call):
    best, spent, reps = float("inf"), 0.0, 0
    while spent < 0.05 or reps < 3:
        start = time.perf_counter()
        result = call()
        elapsed = time.perf_counter() - start
        best, spent, reps = min(best, elapsed), spent + elapsed, reps + 1
    return best, result

for base, n in json.loads(sys.argv[2]):
    rng = random.Random(base * 1_000_003 + n)
    digits = tuple(rng.randrange(base) for _ in range(n))
    certify = lambda: certify_expansion("continued_fraction", digits, base=base, max_terms=24)
    row = {}
    row["certify"], cert = best_of(certify)
    row["verify"], verdict = best_of(lambda: verify_certificate(cert))
    row["ceexp"], back = best_of(lambda: ExpansionCertificate.from_ceexp(cert.to_ceexp()))
    if verdict.status != "OK" or back != cert:
        raise SystemExit(f"base {base}: verification {verdict.status}, round trip equal {back == cert}")
    tracemalloc.start()
    certify()
    row["peak"] = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    fields = (cert.lo_num, cert.hi_num, cert.den, cert.terms_sha256, cert.interval_sha256)
    row["sha256"] = hashlib.sha256("|".join(fields).encode()).hexdigest()
    out[f"{base} {n}"] = row
print(json.dumps(out))
"""


def run(src: str, native: str | None, hidden: str) -> dict[str, object]:
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "CEEXP_BACKEND")}
    env["PYTHONPATH"] = os.pathsep.join(path for path in (src, native) if path)
    done = subprocess.run(
        [sys.executable, "-c", CHILD, hidden, json.dumps(CASES)],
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
            for base, n in CASES:
                row = out[f"{base} {n}"]
                assert isinstance(row, dict)
                if digests.setdefault(f"{base} {n}", row["sha256"]) != row["sha256"]:
                    raise SystemExit(f"column {i} gives another certificate in base {base}")
                for key in (*CALLS, "peak"):
                    times[i].setdefault(f"{key} {base} {n}", []).append(row[key])
        print(f"round {rnd + 1} of {args.rounds}", file=sys.stderr, flush=True)
    if args.json:
        meta = {"config": args.config, "rounds": args.rounds, "digests": digests}
        args.json.write_text(json.dumps({**meta, "times": times}))
    print(f"| call ({args.config}) | base | A/A | this tree | this tree / base | speed-up |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: |")
    for base, n in CASES:
        for call in CALLS:
            key = f"{call} {base} {n}"
            old, control, this = (min(t[key]) for t in times)
            print(
                f"| {call}, base {base}, {n:,} digits | {old * 1e3:,.3f} ms | {control / old:.3f} "
                f"| {this * 1e3:,.3f} ms | {this / old:.3f} | {old / this:.2f}× |"
            )
    print()
    print(f"| peak of certify ({args.config}) | base | this tree | this tree / base |")
    print("| :--- | ---: | ---: | ---: |")
    for base, n in CASES:
        old, _, this = (min(t[f"peak {base} {n}"]) for t in times)
        print(f"| base {base}, {n:,} digits | {old:,.0f} B | {this:,.0f} B | {this / old:.3f} |")


if __name__ == "__main__":
    main()
