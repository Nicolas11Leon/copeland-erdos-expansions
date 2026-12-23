"""Reading ``.ceexp`` v3 containers (#436): ``from_ceexp`` on 10^5, 10^6 and 10^7 terms, against another tree.

``from_ceexp`` checks the envelope, the interval section, the body and both digests, then
builds the certificate. Since 4.2.0 it passes the terms that its codecs decoded, exact ints,
and the checked digits of the interval section to an internal constructor, which takes them as
they are and checks every other field as ``from_dict`` does, instead of reading every term
again with ``_parse_int_term``.

The containers hold the terms of a continued fraction drawn from the Gauss–Kuzmin law (seed
436), flat and in checkpointed blocks of 8,192 terms, as the backlog measured them. The base
tree writes them once, before the rounds, into ``--work``. Each column runs in a fresh process
per round, in an order that rotates and reverses from one round to the next: the base tree
(``--base-src``, ``--base-native``) twice, the second time as an A/A control, then this tree.
``--config`` hides ``gmpy2`` and ``ceexp-core`` from the processes as ``bench_release.py``
does. A process keeps, for each container, the best time of a batch of at least 50 ms and
three calls, or of one call when it passes one second. The table gives the best over the
rounds and the ratio to the base. Every column must give the same certificates.

    python3 benchmarks/bench_ceexp_read.py --base-src /path/to/v4.1.0/src \\
        --base-native /path/to/core-4.1.0 --native /path/to/core --config rust --rounds 11
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

LAYOUTS = {"flat": None, "blocks": 8192}
HIDDEN = {"stdlib": "gmpy2,ceexp_core", "gmpy2": "ceexp_core", "rust": "gmpy2", "rust+gmpy2": ""}

WRITE = r"""
import json, random, sys
from pathlib import Path
import ceexp
from ceexp.certificate import ExpansionCertificate, _compute_interval_sha256, _compute_terms_sha256, to_ceexp
work, sizes, layouts = Path(sys.argv[1]), json.loads(sys.argv[2]), json.loads(sys.argv[3])
rng = random.Random(436)
def term():
    x = 2.0 ** rng.random() - 1.0  # P(a >= k) = log2(1 + 1/k), the Gauss-Kuzmin law
    return min(int(1.0 / x), 10**9) if x > 0.0 else 10**9
for n in sizes:
    terms = (0,) + tuple(term() for _ in range(n - 1))
    cert = ExpansionCertificate(
        algorithm="continued_fraction", base=10, digits=None, base_digits=None,
        lo_num="0", hi_num="1", den="1", max_terms=None, terms=terms,
        terms_sha256=_compute_terms_sha256(terms),
        interval_sha256=_compute_interval_sha256("continued_fraction", 10, "0", "1", "1", None),
        ceexp_version=ceexp.__version__, engine="stdlib",
    )
    for name, block_size in layouts.items():
        (work / f"{n}-{name}.ceexp").write_bytes(to_ceexp(cert, block_size=block_size))
"""

READ = r"""
import json, sys, time
for name in filter(None, sys.argv[1].split(",")):
    sys.modules[name] = None
from pathlib import Path
from ceexp import _backend
from ceexp.certificate import from_ceexp
out = {"backends": [bool(getattr(_backend, "HAS_RUST", False)), bool(_backend.HAS_GMPY2)]}
for path in json.loads(sys.argv[2]):
    blob = Path(path).read_bytes()
    best, spent, reps = float("inf"), 0.0, 0
    while (spent < 0.05 or reps < 3) and not (reps and spent > 1.0):
        start = time.perf_counter()
        cert = from_ceexp(blob)
        elapsed = time.perf_counter() - start
        best, spent, reps = min(best, elapsed), spent + elapsed, reps + 1
    out[path] = {"time": best, "digest": [cert.terms_sha256, cert.interval_sha256, len(cert.terms)]}
    del cert
print(json.dumps(out))
"""


def child(script: str, src: str, native: str | None, *args: str) -> str:
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "CEEXP_BACKEND")}
    env["PYTHONPATH"] = os.pathsep.join(path for path in (src, native) if path)
    done = subprocess.run([sys.executable, "-c", script, *args], check=True, capture_output=True, text=True, env=env)
    return done.stdout


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--rounds", type=int, default=7)
    parser.add_argument("--base-src", required=True, help="source tree of the base, such as v4.1.0/src")
    parser.add_argument("--base-native", help="folder of the ceexp_core package of the base")
    parser.add_argument("--src", default=str(Path(__file__).resolve().parents[1] / "src"))
    parser.add_argument("--native", help="folder of the ceexp_core package of this tree")
    parser.add_argument("--config", choices=sorted(HIDDEN), default="rust")
    parser.add_argument("--sizes", default="100000,1000000,10000000", help="numbers of terms, comma-separated")
    parser.add_argument("--work", type=Path, help="folder for the containers (a temporary one by default)")
    parser.add_argument("--json", type=Path, help="also write every time to this file")
    args = parser.parse_args()
    sizes = [int(s) for s in args.sizes.split(",")]
    work = args.work or Path(tempfile.mkdtemp(prefix="bench_ceexp_read_"))
    work.mkdir(parents=True, exist_ok=True)
    paths = [str(work / f"{n}-{name}.ceexp") for n in sizes for name in LAYOUTS]
    if not all(Path(p).exists() for p in paths):
        child(WRITE, args.base_src, args.base_native, str(work), json.dumps(sizes), json.dumps(LAYOUTS))
    hidden = HIDDEN[args.config]
    columns = [(args.base_src, args.base_native)] * 2 + [(args.src, args.native)]
    times: list[dict[str, list[float]]] = [{} for _ in columns]
    digests: dict[str, list[object]] = {}
    for rnd in range(args.rounds):
        order = list(range(len(columns)))
        order = order[rnd % len(order) :] + order[: rnd % len(order)]
        if rnd % 2:
            order.reverse()
        for i in order:
            out = json.loads(child(READ, *columns[i], hidden, json.dumps(paths)))
            if out["backends"] != [args.config.startswith("rust"), args.config.endswith("gmpy2")]:
                raise SystemExit(f"column {i} ran on the backends {out['backends']}, not {args.config}")
            for path in paths:
                row = out[path]
                if digests.setdefault(path, row["digest"]) != row["digest"]:
                    raise SystemExit(f"column {i} reads another certificate from {path}")
                times[i].setdefault(path, []).append(row["time"])
        print(f"round {rnd + 1} of {args.rounds}", file=sys.stderr, flush=True)
    if args.json:
        meta = {"config": args.config, "rounds": args.rounds, "digests": digests}
        args.json.write_text(json.dumps({**meta, "times": times}))
    print(f"| from_ceexp ({args.config}) | bytes | base | A/A | this tree | this tree / base | speed-up |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for path in paths:
        old, control, this = (min(t[path]) for t in times)
        n, name = Path(path).stem.split("-")
        print(
            f"| {int(n):,} terms, {name} | {Path(path).stat().st_size:,} | {old * 1e3:,.2f} ms "
            f"| {control / old:.3f} | {this * 1e3:,.2f} ms | {this / old:.3f} | {old / this:.2f}× |"
        )


if __name__ == "__main__":
    main()
