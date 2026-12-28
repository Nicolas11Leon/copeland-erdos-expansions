"""The figures behind the advice of the usage guides (#516, S07, S21 and the radicals of the audit
of 4.2.0): ``docs/tutorial.md``, ``docs/api.md`` and ``docs/readers_and_buffers.md``.

``blocks`` writes 20,000 continued-fraction terms of the Copeland–Erdős constant (``--terms``) in
``.ceexp`` containers of several block sizes. For each one: its length, the time to open a
``CeexpReader``, 1,000 reads of three terms at random positions of the open reader (the median and
the 95th percentile), a pass over every block, and ``from_ceexp``, also of a container without
blocks. ``--config`` hides ``gmpy2`` and ``ceexp-core`` as ``bench_release.py`` does.

``batch`` times ``certify_batch`` on eight certificates, two of each map, over blocks of the same
constant, by ``max_workers`` and by the start method of ``multiprocessing``. The time includes
starting and stopping the pool, and the import of ``ceexp`` in the workers that need it.

``radicals`` compares ``list(rad_sequence(range(1, 300_001)))`` with ``rad_sequence_buffer`` of the
same range: the time of one call in a fresh process and the resident peak of that process.

Every row comes from fresh processes in a random order in each round, one configuration twice (the
control, ``A'``), and every configuration must give the same digest, or the script stops. Compile
the bytecode of the tree first (``python3 -m compileall``): the workers import it.

    PYTHONPATH=src python3 benchmarks/bench_usage_guides.py blocks --config stdlib
    PYTHONPATH=src python3 benchmarks/bench_usage_guides.py batch --method spawn
    PYTHONPATH=src python3 benchmarks/bench_usage_guides.py radicals
"""

from __future__ import annotations

import argparse
import json
import os
import random
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path

import bench_release

HIDDEN = {"stdlib": "gmpy2,ceexp_core", "gmpy2": "ceexp_core", "rust": "gmpy2", "rust+gmpy2": ""}

HIDE = r"""
import sys
for name in filter(None, sys.argv[1].split(",")): sys.modules[name] = None
"""

BLOCKS = HIDE + r"""
import hashlib, json, random, statistics, time
import ceexp
order, terms = json.loads(sys.argv[2]), int(sys.argv[3])
cert = ceexp.certify_expansion("continued_fraction", ceexp.copeland_erdos_digits(37 * terms // 20), max_terms=terms)
assert len(cert.terms) == terms
def best(f, spent=0.03):
    out, total, n = 1e9, 0.0, 0
    while total < spent or n < 3:
        start = time.perf_counter(); f(); taken = time.perf_counter() - start
        out = min(out, taken); total += taken; n += 1
    return out
flat = ceexp.to_ceexp(cert)
assert ceexp.from_ceexp(flat) == cert
out = {"none": {"bytes": len(flat), "whole": best(lambda: ceexp.from_ceexp(flat))}}
for key in order:
    data = ceexp.to_ceexp(cert, block_size=int(key.rstrip("'")))
    reader, starts, times = ceexp.CeexpReader(data), random.Random(516), []
    for _ in range(1_000):
        k = starts.randrange(terms - 2)
        start = time.perf_counter(); got = reader.read_terms(k, k + 3); times.append(time.perf_counter() - start)
        assert got == cert.terms[k : k + 3]
    times.sort()
    out[key] = {"bytes": len(data), "blocks": reader.block_count, "open": best(lambda: ceexp.CeexpReader(data)),
                "p50": times[500], "p95": times[950], "pass": best(lambda: sum(len(b.terms) for b in reader.iter_blocks())),
                "whole": best(lambda: ceexp.from_ceexp(data))}
    assert ceexp.from_ceexp(data) == cert
print(json.dumps([out, cert.terms_sha256]))
"""

BATCH = HIDE + r"""
import hashlib, json, multiprocessing, time
if __name__ == "__main__":
    import ceexp
    workers, method = json.loads(sys.argv[2]), sys.argv[3]
    multiprocessing.set_start_method(method)
    digits = sys.stdin.read(); n = len(digits) // 8
    maps = ("engel", "pierce", "continued_fraction", "luroth")
    tasks = [(maps[i % 4], digits[i * n : (i + 1) * n]) for i in range(8)]
    start = time.perf_counter()
    certs = ceexp.certify_batch(tasks, max_workers=workers)
    wall = time.perf_counter() - start
    print(json.dumps([wall, hashlib.sha256("".join(c.terms_sha256 + c.interval_sha256 for c in certs).encode()).hexdigest()]))
"""

RADICALS = {
    "list(rad_sequence(...))": "list(operators.rad_sequence(range(1, 300_001)))",
    "list(rad_sequence(...)) (A')": "list(operators.rad_sequence(range(1, 300_001)))",
    "rad_sequence_buffer(...)": "operators.rad_sequence_buffer(range(1, 300_001))",
}


def _run(code: list[str], args: list[str], text: str = "") -> str:
    env = {k: v for k, v in os.environ.items() if k != "CEEXP_BACKEND"}
    done = subprocess.run([sys.executable, *code, *args], env=env, input=text, capture_output=True, text=True)
    if done.returncode:
        raise SystemExit(done.stderr[-2000:])
    return done.stdout


def blocks(config: str, rounds: int, sizes: list[int], terms: int, rng: random.Random) -> None:
    keys = [str(size) for size in sizes]
    control = keys[len(keys) // 2] + "'"
    runs: dict[str, list[dict[str, float]]] = {key: [] for key in [*keys, control, "none"]}
    digests = set()
    for _ in range(rounds):
        got, digest = json.loads(_run(["-c", BLOCKS], [HIDDEN[config], json.dumps(rng.sample([*keys, control], len(keys) + 1)), str(terms)]))
        digests.add(digest)
        for key, row in got.items():
            runs[key].append(row)
    if len(digests) != 1:
        raise SystemExit("the rounds disagree")
    print(f"| Terms per block (`{config}`) | Blocks | Bytes | Open | Read 3 terms, p50 | p95 | Every block | `from_ceexp` |\n| ---: |" + " ---: |" * 7)
    for key, rows in runs.items():
        got = {k: statistics.median(row[k] for row in rows) for k in rows[0]}
        cells = [f"{got['bytes']:,.0f}", "", "", "", ""]
        if key != "none":
            cells[1:] = [f"{got['open'] * 1e3:.2f} ms", f"{got['p50'] * 1e6:.0f} µs", f"{got['p95'] * 1e6:.0f} µs", f"{got['pass'] * 1e3:.2f} ms"]
        name = key if key == "none" else f"{int(key.rstrip(chr(39))):,}" + chr(39) * key.count(chr(39))
        print(f"| {name} | {got.get('blocks', 0):,.0f} | " + " | ".join(cells) + f" | {got['whole'] * 1e3:.2f} ms |")


def batch(config: str, method: str, rounds: int, sizes: list[int], rng: random.Random) -> None:
    import ceexp

    rows = {"1": 1, "1 (A')": 1, "2": 2, "4": 4, "None": None}
    print(f"| Digits of each (`{config}`, {method}) | " + " | ".join(f"`max_workers={name}`" for name in rows) + " |\n| ---: |" + " ---: |" * len(rows))
    with tempfile.TemporaryDirectory() as folder:
        # A file, not `-c`: `spawn` and `forkserver` run it again in each worker, which hides there
        # the accelerators that `config` leaves out.
        child = Path(folder, "batch.py")
        child.write_text(BATCH, encoding="utf-8")
        for size in sizes:
            digits = ceexp.copeland_erdos_digits(8 * size)
            runs: dict[str, list[float]] = {name: [] for name in rows}
            digests = set()
            for _ in range(rounds):
                for name in rng.sample(list(rows), len(rows)):
                    wall, digest = json.loads(_run([str(child)], [HIDDEN[config], json.dumps(rows[name]), method], digits))
                    runs[name].append(wall)
                    digests.add(digest)
            if len(digests) != 1:
                raise SystemExit("the configurations disagree")
            medians = {name: statistics.median(walls) for name, walls in runs.items()}
            print(f"| {size:,} | " + " | ".join(f"{t * 1e3:,.1f} ms ({t / medians['1']:.2f})" for t in medians.values()) + " |", flush=True)


def radicals(config: str, rounds: int, rng: random.Random) -> None:
    runs: dict[str, list[list[str]]] = {name: [] for name in RADICALS}
    for _ in range(rounds):
        for name in rng.sample(list(RADICALS), len(RADICALS)):
            runs[name].append(_run(["-c", bench_release.CHILD], [RADICALS[name], '",".join(map(str, r))', HIDDEN[config]]).split())
    if len({r[3] for rs in runs.values() for r in rs}) != 1:
        raise SystemExit("the list and the buffer disagree")
    print(f"| 300,000 radicals (`{config}`) | Best | Median | Resident peak |\n| :--- | ---: | ---: | ---: |")
    for name, rs in runs.items():
        times = [float(r[0]) for r in rs]
        print(f"| `{name}` | {min(times) * 1e3:.2f} ms | {statistics.median(times) * 1e3:.2f} ms | {statistics.median(int(r[2]) for r in rs) / 1024:.1f} MiB |")


def main() -> None:
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument("group", choices=("blocks", "batch", "radicals"))
    parser.add_argument("--config", choices=sorted(HIDDEN), default="rust")
    parser.add_argument("--rounds", type=int, default=7)
    parser.add_argument("--sizes", type=int, nargs="+", help="blocks: terms per block; batch: digits of each certificate")
    parser.add_argument("--terms", type=int, default=20_000, help="blocks: terms of the container")
    parser.add_argument("--method", choices=("fork", "forkserver", "spawn"), default="fork", help="batch: how the workers start")
    parser.add_argument("--seed", type=int, default=516)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    if args.group == "blocks":
        blocks(args.config, args.rounds, args.sizes or [32, 256, 1_024, 2_048, 8_192], args.terms, rng)
    elif args.group == "batch":
        batch(args.config, args.method, args.rounds, args.sizes or [500, 4_000, 12_000, 30_000, 100_000], rng)
    else:
        radicals(args.config, args.rounds, rng)


if __name__ == "__main__":
    main()
