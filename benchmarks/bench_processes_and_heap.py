"""Certificates by processes and threads, and the public calls by what glibc keeps of the heap
(#515, S21 of the audit of 4.2.0). Linux only.

``processes`` makes eight certificates, two of each map, over blocks of the Copeland–Erdős
constant, in a pool of ``multiprocessing``. Each configuration runs in a fresh process, in
rounds of a random order, one process of one thread twice (``A'``). The wall time includes
starting and stopping the pool. The memory is the sum of the proportional set sizes (PSS) of all
the processes after the work, while they are alive; the wait is the time that their threads were
ready and had no CPU (``/proc/self/task/*/schedstat``).

``heap`` runs the 16 calls of ``bench_release.py`` under three states of the allocator:
``fixed`` maps each block of 128 KiB or more apart, as the official comparisons do
(``MALLOC_MMAP_THRESHOLD_=131072``); ``default`` is glibc's own; ``held`` never gives memory
back to the kernel.

    PYTHONPATH=src python3 benchmarks/bench_processes_and_heap.py processes [--method spawn]
    python3 benchmarks/bench_processes_and_heap.py heap --src src --native NATIVE
"""

from __future__ import annotations

import argparse
import glob
import hashlib
import json
import os
import random
import statistics
import subprocess
import sys
import time

import bench_release

MAPS = ("engel", "pierce", "continued_fraction", "luroth")
# (name, processes, threads of each)
CONFIGS = (("1 x 1", 1, 1), ("1 x 1 (A')", 1, 1), ("1 x 4", 1, 4), ("2 x 1", 2, 1), ("4 x 1", 4, 1), ("4 x 4", 4, 4))
HEAPS = {
    "fixed": {"MALLOC_MMAP_THRESHOLD_": "131072"},
    "default": {},
    "held": {"MALLOC_MMAP_THRESHOLD_": str(1 << 25), "MALLOC_TRIM_THRESHOLD_": str(1 << 30)},
}
_barrier = None


def _start(barrier: object) -> None:
    global _barrier
    _barrier = barrier
    import ceexp  # noqa: F401  (every worker loads the package before the first task)


def _certify(job: tuple[str, str]) -> str:
    import ceexp

    return ceexp.certify_expansion(*job).terms_sha256


def _usage(_: object = None) -> tuple[int, float, float]:
    """PSS in KiB, CPU time and time waiting for a CPU, in seconds, of this process."""
    if _barrier is not None:
        _barrier.wait()  # one task per worker
    with open("/proc/self/smaps_rollup", encoding="ascii") as f:
        pss = next(int(line.split()[1]) for line in f if line.startswith("Pss:"))
    wait = 0
    for path in glob.glob("/proc/self/task/*/schedstat"):
        with open(path, encoding="ascii") as f:
            wait += int(f.read().split()[1])
    return pss, time.process_time(), wait / 1e9


def _child(processes: int, method: str) -> None:
    import multiprocessing

    import ceexp  # noqa: F401  (loaded before the clock starts)

    digits = sys.stdin.read()
    n = len(digits) // 8
    jobs = [(MAPS[i % 4], digits[i * n : (i + 1) * n]) for i in range(8)]
    _, cpu, wait = _usage()
    start = time.perf_counter()
    if processes == 1:
        out = [_certify(job) for job in jobs]
        wall = time.perf_counter() - start
        usage = [_usage()]
    else:
        context = multiprocessing.get_context(method)
        with context.Pool(processes, _start, (context.Barrier(processes),)) as pool:
            out = pool.map(_certify, jobs, chunksize=1)
            wall = time.perf_counter() - start
            usage = [*pool.map(_usage, range(processes), chunksize=1), _usage()]
    print(json.dumps({
        "wall": wall,
        "cpu": sum(u[1] for u in usage) - cpu,
        "wait": sum(u[2] for u in usage) - wait,
        "pss": sum(u[0] for u in usage) / 1024,
        "digest": hashlib.sha256("".join(out).encode()).hexdigest(),
    }))


def _run(argv: list[str], env: dict[str, str], text: str = "") -> str:
    done = subprocess.run([sys.executable, *argv], env=env, input=text, capture_output=True, text=True)
    if done.returncode:
        raise SystemExit(done.stderr[-2000:])
    return done.stdout


def processes(rounds: int, sizes: list[int], method: str, seed: int) -> None:
    import ceexp
    from ceexp import _backend

    on = {True: "on", False: "off"}  # without gmpy2, Python reads the digits of each certificate
    print(f"ceexp-core {on[_backend.native() is not None]}, gmpy2 {on[_backend.gmpy2 is not None]}")
    rng = random.Random(seed)
    for size in sizes:
        digits = ceexp.copeland_erdos_digits(8 * size)
        runs: dict[str, list[dict[str, float]]] = {name: [] for name, _, _ in CONFIGS}
        for _ in range(rounds):
            for name, count, threads in rng.sample(CONFIGS, len(CONFIGS)):
                env = {k: v for k, v in os.environ.items() if k != "CEEXP_BACKEND"} | {"RAYON_NUM_THREADS": str(threads)}
                runs[name].append(json.loads(_run([__file__, "child", "--processes", str(count), "--method", method], env, digits)))
        if len({r["digest"] for rs in runs.values() for r in rs}) != 1:
            raise SystemExit("the configurations disagree")
        print(f"\n| {size:,} digits, {method}: processes x threads | Wall | Against 1 x 1 | CPU | Wait | Memory |\n| :--- |" + " ---: |" * 5)
        base = statistics.median(r["wall"] for r in runs["1 x 1"])
        for name, rs in runs.items():
            wall, cpu, wait, pss = (statistics.median(r[key] for r in rs) for key in ("wall", "cpu", "wait", "pss"))
            print(f"| {name} | {wall * 1e3:.2f} ms | {wall / base:.3f} | {cpu * 1e3:.1f} ms | {wait * 1e3:.1f} ms | {pss:.1f} MiB |", flush=True)


def heap(src: str, native: str, rounds: int, seed: int) -> None:
    code = bench_release.CHILD
    for old, new in (
        ("start = time.perf_counter()", "import resource; faults = resource.getrusage(resource.RUSAGE_SELF).ru_minflt; start = time.perf_counter()"),
        ("peak = peak_rss_kib()\n", "peak = peak_rss_kib(); faults = resource.getrusage(resource.RUSAGE_SELF).ru_minflt - faults\n"),
        ("int(bool(_backend.HAS_GMPY2)))", "int(bool(_backend.HAS_GMPY2)), faults)"),
    ):
        if code.count(old) != 1:
            raise SystemExit(f"bench_release.CHILD has changed: {old!r}")
        code = code.replace(old, new)
    clean = {k: v for k, v in os.environ.items() if not k.startswith("MALLOC_") and k not in ("CEEXP_BACKEND", "PYTHONPATH")}
    clean["PYTHONPATH"] = os.pathsep.join(filter(None, (src, native)))
    rng = random.Random(seed)
    print("| Call | default | held / default | fixed / default | Page faults: fixed | default | held | Peak: fixed | default | held (MiB) |\n| :--- |" + " ---: |" * 9)
    for name, (call, canonical) in bench_release.WORKLOADS.items():
        runs: dict[str, list[list[str]]] = {state: [] for state in HEAPS}
        for _ in range(rounds):
            for state in rng.sample(list(HEAPS), len(HEAPS)):
                runs[state].append(_run(["-c", code, call, canonical, "gmpy2"], clean | HEAPS[state]).split())
        if len({r[3] for rs in runs.values() for r in rs}) != 1:
            raise SystemExit(f"{name}: the states disagree")
        best = {state: min(float(r[0]) for r in rs) for state, rs in runs.items()}
        faults, peak = ({s: statistics.median(int(r[i]) for r in rs) for s, rs in runs.items()} for i in (6, 2))
        print(
            f"| `{name}` | {best['default'] * 1e3:.1f} ms | {best['held'] / best['default']:.3f} | {best['fixed'] / best['default']:.3f} | "
            + " | ".join(f"{faults[s]:,.0f}" for s in HEAPS) + " | " + " | ".join(f"{peak[s] / 1024:.1f}" for s in HEAPS) + " |",
            flush=True,
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument("group", choices=("processes", "heap", "child"))
    parser.add_argument("--rounds", type=int, default=7)
    parser.add_argument("--sizes", type=int, nargs="+", default=[500, 12_000, 100_000], help="processes: digits of each certificate")
    parser.add_argument("--method", choices=("fork", "spawn", "forkserver"), default="fork")
    parser.add_argument("--processes", type=int, default=1, help=argparse.SUPPRESS)
    parser.add_argument("--src", default="src")
    parser.add_argument("--native", default="", help="heap: the folder of the package ceexp_core")
    parser.add_argument("--seed", type=int, default=515)
    args = parser.parse_args()
    if args.group == "child":
        _child(args.processes, args.method)
    elif args.group == "heap":
        heap(args.src, args.native, args.rounds, args.seed)
    else:
        processes(args.rounds, args.sizes, args.method, args.seed)


if __name__ == "__main__":
    main()
