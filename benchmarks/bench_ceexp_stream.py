"""Writing and reading ``.ceexp`` v3 containers block by block (#438): time and peak memory.

``CeexpBlockWriter`` writes a checkpointed container from terms that arrive in pieces, and
``CeexpReader.iter_blocks`` verifies it one block at a time. For each of ``--sizes``, the
terms of a continued fraction are drawn from the Gauss–Kuzmin law (seed 438) by a generator,
and each step runs in a fresh process, which reports its time and the peak of its resident
set (``VmHWM`` in ``/proc/self/status``, Linux only), the interpreter and ``ceexp`` included:
- ``draw``: the generator alone, the floor of the next two;
- ``stream``: the generator into ``CeexpBlockWriter.write``, then ``finish_into`` a file;
- ``to_ceexp``: the terms into a tuple, then ``to_ceexp(cert, block_size=...)`` into a file,
  up to ``--compare-up-to`` terms, which must give the same bytes as ``stream``;
- ``iter_blocks``: the file into ``CeexpReader`` and every block verified in order;
- ``verify_ceexp.py``: the independent verifier on the file, run in the process with ``runpy``
  and without ``ceexp`` on the path, up to ``--verify-up-to`` terms (it holds every term in a
  list).

``--config`` hides ``gmpy2`` and ``ceexp-core`` from the processes as ``bench_release.py``
does. The files go to ``--work`` and are deleted at the end.

    python3 benchmarks/bench_ceexp_stream.py --sizes 10000000,100000000 --config rust --work /dev/shm/stream
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HIDDEN = {"stdlib": "gmpy2,ceexp_core", "gmpy2": "ceexp_core", "rust": "gmpy2", "rust+gmpy2": ""}
ROOT = Path(__file__).resolve().parents[1]

COMMON = r"""
import hashlib, json, random, sys, time
for name in filter(None, sys.argv[1].split(",")):
    sys.modules[name] = None
step, n, path, block_size = sys.argv[2], int(sys.argv[3]), sys.argv[4], int(sys.argv[5])

def status(field):
    with open("/proc/self/status") as fh:
        for line in fh:
            if line.startswith(field + ":"):
                return int(line.split()[1]) * 1024
    raise SystemExit(f"no {field} in /proc/self/status")

def terms():
    rng = random.Random(438)
    yield 0
    for _ in range(n - 1):
        x = 2.0 ** rng.random() - 1.0  # P(a >= k) = log2(1 + 1/k), the Gauss-Kuzmin law
        yield min(int(1.0 / x), 10**9) if x > 0.0 else 10**9

def file_sha256(name):
    h = hashlib.sha256()
    with open(name, "rb") as fh:
        for piece in iter(lambda: fh.read(1 << 20), b""):
            h.update(piece)
    return h.hexdigest()

import ceexp
from ceexp import _backend
from ceexp.certificate import CeexpBlockWriter, CeexpReader, ExpansionCertificate, _compute_interval_sha256, _compute_terms_sha256, to_ceexp
fields = dict(algorithm="continued_fraction", lo_num="0", hi_num="1", den="1", ceexp_version="4.2.0", engine="stdlib")
out = {"backends": [bool(getattr(_backend, "HAS_RUST", False)), bool(_backend.HAS_GMPY2)], "rss_before": status("VmRSS")}
start = time.perf_counter()
if step == "draw":
    count = sum(1 for _ in terms())
    out["terms"] = count
elif step == "stream":
    writer = CeexpBlockWriter(**fields, block_size=block_size)
    writer.write(terms())
    with open(path, "wb") as fh:
        out["bytes"] = writer.finish_into(fh)
    out["codec"] = writer.codec
elif step == "to_ceexp":
    values = tuple(terms())
    cert = ExpansionCertificate(
        **{k: v for k, v in fields.items() if k != "algorithm"}, algorithm="continued_fraction", base=10,
        digits=None, base_digits=None, max_terms=None, terms=values, terms_sha256=_compute_terms_sha256(values),
        interval_sha256=_compute_interval_sha256("continued_fraction", 10, "0", "1", "1", None),
    )
    blob = to_ceexp(cert, block_size=block_size)
    with open(path, "wb") as fh:
        fh.write(blob)
    out["bytes"] = len(blob)
elif step == "iter_blocks":
    with open(path, "rb") as fh:
        reader = CeexpReader(fh.read())
    count = 0
    for block in reader.iter_blocks():
        if not block:
            raise SystemExit(f"block {block.block_index} fails: {block.detail}")
        count += block.term_count
    out["terms"] = count
out["time"] = time.perf_counter() - start
out["peak_rss"] = status("VmHWM")
if step in ("stream", "to_ceexp"):
    out["sha256"] = file_sha256(path)
print(json.dumps(out))
"""

VERIFY = r"""
import contextlib, io, json, runpy, sys, time
def status(field):
    with open("/proc/self/status") as fh:
        for line in fh:
            if line.startswith(field + ":"):
                return int(line.split()[1]) * 1024
    raise SystemExit(f"no {field} in /proc/self/status")
script, path = sys.argv[1], sys.argv[2]
sys.argv = [script, path]
out, code = io.StringIO(), 0
start = time.perf_counter()
with contextlib.redirect_stdout(out):
    try:
        runpy.run_path(script, run_name="__main__")
    except SystemExit as exc:
        code = exc.code or 0
elapsed = time.perf_counter() - start
if code:
    raise SystemExit(f"verify_ceexp.py exited with {code}: {out.getvalue()}")
print(json.dumps({"time": elapsed, "peak_rss": status("VmHWM"), "line": out.getvalue().strip()[:200]}))
"""


def child(script: str, *args: str, src: str, native: str | None) -> dict[str, object]:
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "CEEXP_BACKEND")}
    env["PYTHONPATH"] = os.pathsep.join(path for path in (src, native) if path)
    done = subprocess.run([sys.executable, "-c", script, *args], check=True, capture_output=True, text=True, env=env)
    result: dict[str, object] = json.loads(done.stdout)
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--sizes", default="10000000,100000000", help="numbers of terms, comma-separated")
    parser.add_argument("--block-size", type=int, default=8192)
    parser.add_argument("--config", choices=sorted(HIDDEN), default="rust")
    parser.add_argument("--src", default=str(ROOT / "src"))
    parser.add_argument("--native", help="folder of the ceexp_core package")
    parser.add_argument("--compare-up-to", type=int, default=10_000_000)
    parser.add_argument("--verify-up-to", type=int, default=10_000_000)
    parser.add_argument("--work", type=Path, help="folder for the containers (a temporary one by default)")
    parser.add_argument("--json", type=Path, help="also write every result to this file")
    args = parser.parse_args()
    work = args.work or Path(tempfile.mkdtemp(prefix="bench_ceexp_stream_"))
    work.mkdir(parents=True, exist_ok=True)
    hidden = HIDDEN[args.config]
    results: dict[str, dict[str, object]] = {}
    rows = []
    for n in (int(s) for s in args.sizes.split(",")):
        streamed, tupled = work / f"stream-{n}.ceexp", work / f"tuple-{n}.ceexp"
        steps = ["draw", "stream"] + (["to_ceexp"] if n <= args.compare_up_to else []) + ["iter_blocks"]
        for step in steps:
            path = tupled if step == "to_ceexp" else streamed
            row = child(COMMON, hidden, step, str(n), str(path), str(args.block_size), src=args.src, native=args.native)
            if row.pop("backends") != [args.config.startswith("rust"), args.config.endswith("gmpy2")]:
                raise SystemExit(f"{step} ran on other backends than {args.config}")
            results[f"{n} {step}"] = row
            rows.append((n, step, row))
            print(f"{n:,} {step}: {row}", file=sys.stderr, flush=True)
        if n <= args.compare_up_to and results[f"{n} stream"]["sha256"] != results[f"{n} to_ceexp"]["sha256"]:
            raise SystemExit(f"CeexpBlockWriter and to_ceexp wrote other bytes at {n} terms")
        if n <= args.verify_up_to:
            row = child(VERIFY, str(ROOT / "scripts" / "verify_ceexp.py"), str(streamed), src="", native=None)
            results[f"{n} verify_ceexp.py"] = row
            rows.append((n, "verify_ceexp.py", row))
            print(f"{n:,} verify_ceexp.py: {row}", file=sys.stderr, flush=True)
        for path in (streamed, tupled):
            path.unlink(missing_ok=True)
    if args.json:
        args.json.write_text(json.dumps({"config": args.config, "block_size": args.block_size, "results": results}))
    print(f"| {args.config}, blocks of {args.block_size:,} | step | time | peak resident set | bytes |")
    print("| :--- | :--- | ---: | ---: | ---: |")
    for n, step, row in rows:
        size = f"{row['bytes']:,}" if "bytes" in row else ""
        print(f"| {n:,} terms | {step} | {float(row['time']):,.2f} s | {int(row['peak_rss']) / 2**20:,.0f} MiB | {size} |")


if __name__ == "__main__":
    main()
