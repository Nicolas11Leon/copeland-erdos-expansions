"""The threads of the pool of ``ceexp-core``: time, CPU time and peak memory of the threaded
kernels with 1, 2 and 4 threads (#444, C06 of the audit of 4.1.0).

Each workload runs in a fresh process whose pool has ``RAYON_NUM_THREADS`` threads (the
variable is set for the child only; the library reads it and changes no global), optionally
pinned to ``--cpus`` with ``taskset`` to stand for a modest machine. The configurations
alternate in rounds whose order rotates and turns around, with one thread twice (``1`` and
``1'``) as a control of the noise. A process builds its input, makes one warm call, then times
``--repeats`` calls; it reports the best and the median time, the CPU time of the process over
its wall time (the threads it kept busy), and the peak of resident memory of its first call, cold
(``VmHWM`` after ``clear_refs``, above the resident memory before it), as later calls reuse the
memory that it left resident. Every configuration must
give the same digest of its results, or the script stops.

Dense and sparse inputs: the radicals of consecutive integers (the windows of the radical
sieve) and of random 40-bit integers (one factorization each, a batch); the residues
``2^n mod n`` of the first 500,000 integers (``iter_modular_residue``, batches of 256 per task;
``ceexp.residues`` runs on one thread); and one product of the engine past 8,192 points of transform, where the
three primes run on threads when the pool has three or more (the digits of pi at 300,000
places, product trees of binary splitting).

    PYTHONPATH=src python3 benchmarks/bench_threads.py --rounds 5
    PYTHONPATH=src python3 benchmarks/bench_threads.py --rounds 5 --cpus 0,1
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import statistics
import subprocess
import sys
import time
WORKLOADS = ("rad_dense", "rad_sparse", "residues", "pi_digits")
CONFIGS = (("1", 1), ("1'", 1), ("2", 2), ("4", 4))


def _child(workload: str, repeats: int) -> None:
    import random
    import resource

    from ceexp import _backend
    from ceexp.operators import rad_sequence_buffer

    if not _backend.HAS_RUST:
        raise SystemExit("the threads belong to ceexp-core, which is not installed")
    if workload == "rad_dense":
        data = range(1, 2_000_001)

        def run() -> bytes:
            return bytes(rad_sequence_buffer(data))
    elif workload == "rad_sparse":
        rng = random.Random(444)
        sparse = [rng.randrange(1 << 39, 1 << 40) for _ in range(20_000)]

        def run() -> bytes:
            return bytes(rad_sequence_buffer(sparse))
    elif workload == "residues":
        from ceexp.operators import iter_modular_residue

        def run() -> bytes:
            return repr(list(iter_modular_residue(range(1, 500_001), base=2))).encode()
    else:
        from ceexp.compute.constants import pi_interval
        from ceexp.compute.real import NLPReal

        def run() -> bytes:
            # A new real each time: a real keeps the intervals it computed.
            return NLPReal(pi_interval, label="pi").digits(300_000).encode()

    def status(key: str) -> int:
        with open("/proc/self/status") as f:
            return next(int(line.split()[1]) for line in f if line.startswith(key))

    # The first call, cold, gives the peak: later calls reuse memory that it left resident.
    with open("/proc/self/clear_refs", "w") as f:
        f.write("5")
    before = status("VmRSS:")
    digest = hashlib.sha256(run()).hexdigest()
    peak = status("VmHWM:") - before
    times, cpus = [], []
    for _ in range(repeats):
        usage = resource.getrusage(resource.RUSAGE_SELF)
        started = time.perf_counter()
        out = run()
        elapsed = time.perf_counter() - started
        after = resource.getrusage(resource.RUSAGE_SELF)
        if hashlib.sha256(out).hexdigest() != digest:
            raise SystemExit(f"{workload}: a call gave another result")
        times.append(elapsed)
        cpus.append((after.ru_utime - usage.ru_utime) + (after.ru_stime - usage.ru_stime))
    print(json.dumps({"digest": digest, "times": times, "cpus": cpus, "peak_kib": peak}))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--rounds", type=int, default=5)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--cpus", help="pin every process to these CPUs (taskset -c), as a modest machine")
    parser.add_argument("--only", nargs="+", choices=WORKLOADS, default=list(WORKLOADS))
    parser.add_argument("--child", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.child:
        _child(args.child, args.repeats)
        return
    pin = ["taskset", "-c", args.cpus] if args.cpus else []
    where = f"pinned to CPUs {args.cpus}" if args.cpus else f"on all {os.cpu_count()} logical CPUs"
    print(f"{args.rounds} rounds in alternation, {args.repeats} timed calls per process, {where}\n")
    print("| Workload | Threads | Best | Median | CPU / wall | Speed-up (best) | Peak of a call |")
    print("| :--- | :--- | ---: | ---: | ---: | ---: | ---: |")
    for workload in args.only:
        results: dict[str, list[dict[str, object]]] = {name: [] for name, _ in CONFIGS}
        names = [name for name, _ in CONFIGS]
        for round_ in range(args.rounds):
            order = names[round_ % len(names) :] + names[: round_ % len(names)]
            for name in order if round_ % 2 == 0 else order[::-1]:
                threads = dict(CONFIGS)[name]
                env = {**os.environ, "RAYON_NUM_THREADS": str(threads)}
                argv = [*pin, sys.executable, __file__, "--child", workload, "--repeats", str(args.repeats)]
                out = subprocess.run(argv, env=env, check=True, capture_output=True, text=True).stdout
                results[name].append(json.loads(out.strip().splitlines()[-1]))
        digests = {r["digest"] for rs in results.values() for r in rs}
        if len(digests) != 1:
            raise SystemExit(f"{workload}: the configurations disagree")
        base = min(t for r in results["1"] for t in r["times"])  # type: ignore[union-attr]
        for name in names:
            times = [t for r in results[name] for t in r["times"]]  # type: ignore[union-attr]
            cpus = [c for r in results[name] for c in r["cpus"]]  # type: ignore[union-attr]
            peak = statistics.median(r["peak_kib"] for r in results[name])  # type: ignore[misc]
            best, median = min(times), statistics.median(times)
            print(
                f"| {workload} | {name} | {best * 1e3:.1f} ms | {median * 1e3:.1f} ms | "
                f"{sum(cpus) / sum(times):.2f} | {base / best:.2f}× | {peak / 1024:.1f} MiB |",
                flush=True,
            )


if __name__ == "__main__":
    main()
