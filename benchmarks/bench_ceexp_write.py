"""Writing ``.ceexp`` v3 containers (#437): ``to_ceexp`` without a codec, against another tree.

Without a codec, ``to_ceexp`` used to scan every term of a Lüroth or continued-fraction
expansion in Python to choose between its Elias-gamma codec and ``varlen_zigzag``, then encode
them. Since 4.2.0 it encodes them in the Elias-gamma codec at once, and chooses as before only
when a term is refused.

The terms are drawn with seed 437: a continued fraction from the Gauss–Kuzmin law at each of
``--sizes``, and at ``--extra-size`` terms a Lüroth expansion from its own law
(``P(a = k) = 1/(k(k-1))``), the continued fraction written as the terms of a custom
algorithm, which ``varlen_zigzag`` takes without any choice (a control), and the continued
fraction with its last term set to 0, which the Elias-gamma codec refuses at the end (the worst
case). Each is written flat and in checkpointed blocks of 8,192 terms. The terms are drawn
once into a pickle in ``--work``. Each column runs in a fresh process per round, in an order
that rotates and reverses from one round to the next: the base tree (``--base-src``,
``--base-native``) twice, the second time as an A/A control, then this tree. ``--config``
hides ``gmpy2`` and ``ceexp-core`` from the processes as ``bench_release.py`` does. A process
keeps, for each container, the best time of a batch of at least 50 ms and three calls, or of
one call when it passes one second. The table gives the best over the rounds and the ratio to
the base. Every column must write the same bytes.

    python3 benchmarks/bench_ceexp_write.py --base-src /path/to/base/src \\
        --base-native /path/to/core-base --native /path/to/core --config rust --rounds 11
"""

from __future__ import annotations

import argparse
import json
import os
import pickle
import random
import subprocess
import sys
import tempfile
from pathlib import Path

LAYOUTS = {"flat": None, "blocks": 8192}
HIDDEN = {"stdlib": "gmpy2,ceexp_core", "gmpy2": "ceexp_core", "rust": "gmpy2", "rust+gmpy2": ""}

WRITE = r"""
import hashlib, json, pickle, sys, time
for name in filter(None, sys.argv[1].split(",")):
    sys.modules[name] = None
from ceexp import _backend
from ceexp.certificate import ExpansionCertificate, _compute_interval_sha256, to_ceexp
with open(sys.argv[2], "rb") as fh:
    families = pickle.load(fh)
layouts = json.loads(sys.argv[3])
out = {"backends": [bool(getattr(_backend, "HAS_RUST", False)), bool(_backend.HAS_GMPY2)]}
for key, (algorithm, terms, terms_sha256) in families.items():
    cert = ExpansionCertificate(
        algorithm=algorithm, base=10, digits=None, base_digits=None,
        lo_num="0", hi_num="1", den="1", max_terms=None, terms=terms, terms_sha256=terms_sha256,
        interval_sha256=_compute_interval_sha256(algorithm, 10, "0", "1", "1", None),
        ceexp_version="4.1.0", engine="stdlib",
    )
    for name, block_size in layouts.items():
        best, spent, reps = float("inf"), 0.0, 0
        while (spent < 0.05 or reps < 3) and not (reps and spent > 1.0):
            start = time.perf_counter()
            blob = to_ceexp(cert, block_size=block_size)
            elapsed = time.perf_counter() - start
            best, spent, reps = min(best, elapsed), spent + elapsed, reps + 1
        out[f"{key} {name}"] = {"time": best, "bytes": len(blob), "sha256": hashlib.sha256(blob).hexdigest()}
        del blob
    del cert, terms
print(json.dumps(out))
"""


def draw(sizes: list[int], extra: int) -> dict[str, tuple[str, tuple[int, ...], str]]:
    """The families of terms, with the SHA-256 that ``to_ceexp`` copies into each header."""
    rng = random.Random(437)

    def cf_term() -> int:
        x = 2.0 ** rng.random() - 1.0  # P(a >= k) = log2(1 + 1/k), the Gauss-Kuzmin law
        return min(int(1.0 / x), 10**9) if x > 0.0 else 10**9

    def luroth_term() -> int:
        u = 1.0 - rng.random()  # in (0, 1]: P(int(1/u) + 1 = k) = 1/(k(k-1))
        return min(int(1.0 / u), 10**9) + 1

    families: dict[str, tuple[str, tuple[int, ...]]] = {}
    for n in sorted(set(sizes) | {extra}):
        terms = (0,) + tuple(cf_term() for _ in range(n - 1))
        if n in sizes:
            families[f"continued_fraction {n}"] = ("continued_fraction", terms)
        if n == extra:
            families[f"luroth {n}"] = ("luroth", tuple(luroth_term() for _ in range(n)))
            families[f"custom {n}"] = ("custom_terms", terms)
            families[f"continued_fraction {n}, last term 0"] = ("continued_fraction", terms[:-1] + (0,))
    # Any digest: to_ceexp copies it into the header without checking it.
    return {key: (algorithm, terms, "0" * 64) for key, (algorithm, terms) in families.items()}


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
    parser.add_argument("--sizes", default="100000,1000000,10000000", help="numbers of continued-fraction terms")
    parser.add_argument("--extra-size", type=int, default=1000000, help="number of terms of the other families")
    parser.add_argument("--work", type=Path, help="folder for the pickle of the terms (a temporary one by default)")
    parser.add_argument("--json", type=Path, help="also write every time to this file")
    args = parser.parse_args()
    sizes = [int(s) for s in args.sizes.split(",")]
    work = args.work or Path(tempfile.mkdtemp(prefix="bench_ceexp_write_"))
    work.mkdir(parents=True, exist_ok=True)
    cache = work / f"terms-{'-'.join(map(str, sizes))}-{args.extra_size}.pickle"
    if not cache.exists():
        with cache.open("wb") as fh:
            pickle.dump(draw(sizes, args.extra_size), fh, protocol=pickle.HIGHEST_PROTOCOL)
    hidden = HIDDEN[args.config]
    columns = [(args.base_src, args.base_native)] * 2 + [(args.src, args.native)]
    times: list[dict[str, list[float]]] = [{} for _ in columns]
    written: dict[str, list[object]] = {}
    for rnd in range(args.rounds):
        order = list(range(len(columns)))
        order = order[rnd % len(order) :] + order[: rnd % len(order)]
        if rnd % 2:
            order.reverse()
        for i in order:
            out = json.loads(child(WRITE, *columns[i], hidden, str(cache), json.dumps(LAYOUTS)))
            if out.pop("backends") != [args.config.startswith("rust"), args.config.endswith("gmpy2")]:
                raise SystemExit(f"column {i} ran on other backends than {args.config}")
            for key, row in out.items():
                if written.setdefault(key, [row["bytes"], row["sha256"]]) != [row["bytes"], row["sha256"]]:
                    raise SystemExit(f"column {i} writes other bytes for {key}")
                times[i].setdefault(key, []).append(row["time"])
        print(f"round {rnd + 1} of {args.rounds}", file=sys.stderr, flush=True)
    if args.json:
        meta = {"config": args.config, "rounds": args.rounds, "written": written}
        args.json.write_text(json.dumps({**meta, "times": times}))
    print(f"| to_ceexp ({args.config}) | bytes | base | A/A | this tree | this tree / base | speed-up |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for key in times[0]:
        old, control, this = (min(t[key]) for t in times)
        print(
            f"| {key} | {written[key][0]:,} | {old * 1e3:,.2f} ms | {control / old:.3f} "
            f"| {this * 1e3:,.2f} ms | {this / old:.3f} | {old / this:.2f}× |"
        )


if __name__ == "__main__":
    main()
