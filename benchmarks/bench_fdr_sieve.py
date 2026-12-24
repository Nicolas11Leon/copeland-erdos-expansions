"""Time and memory of the FDR sieve and its verifier against a base copy of the script (#447).

``scripts/fdr_sieve.py`` of this tree and a base copy of it, such as that of 4.1.0
(``git show v4.1.0:scripts/fdr_sieve.py > /tmp/base/fdr_sieve.py``), run
``run_two_phase_sieve`` and ``verify_serialized_verdicts`` on seeded batches of records whose
p-values hold ties, 0 and 1, subnormals and non-dyadic fractions. Three columns alternate in one
process for ``--rounds`` rounds, each round in one order and the next in the other, and keep their
best and median times (protocol A5.2): the base, the base loaded a second time (a control of the
noise) and this tree. All three must give the same digest and verdict.

With ``--memory``, every module also makes one call per size in fresh processes, with the glibc
thresholds fixed (``MALLOC_MMAP_THRESHOLD_`` and ``MALLOC_TRIM_THRESHOLD_`` at 128 KiB): the
tracemalloc peak of a second call, the first one warm, and the lifetime VmHWM of a process that
draws the records, or reads the serialized verdicts, and makes the one call (Linux), the median
of ``--memory-runs`` processes per column in alternation.

    python3 benchmarks/bench_fdr_sieve.py --base /tmp/base/fdr_sieve.py --memory
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
import random
import statistics
import subprocess
import sys
import tempfile
import time
import tracemalloc
from collections.abc import Callable
from dataclasses import asdict
from fractions import Fraction
from pathlib import Path
from types import ModuleType
from typing import Any

TREE = Path(__file__).resolve().parents[1] / "scripts" / "fdr_sieve.py"
FDR_ALPHA, HOLDOUT_ALPHA = Fraction(1, 20), Fraction(1, 100)
ALPHAS_EXACT = {"fdr_alpha_exact": "1/20", "holdout_alpha_exact": "1/100"}
POOL: tuple[float | Fraction | int, ...] = (
    0.0,
    1.0,
    5e-324,
    0.05,
    float.fromhex("0x1.fffffffffffffp-1"),
    Fraction(1, 3),
    Fraction(1, 3) + Fraction(1, 10**30),
    Fraction(7, 1000),
    Fraction(1, 10**400),
    0,
    1,
)
GLIBC = {"MALLOC_MMAP_THRESHOLD_": "131072", "MALLOC_TRIM_THRESHOLD_": "131072"}


def load(name: str, path: str | Path) -> ModuleType:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise SystemExit(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module  # dataclasses looks the module of a class up
    spec.loader.exec_module(module)
    return module


def records(module: ModuleType, n: int, seed: int = 11) -> list[Any]:
    """n records of ``module.HypothesisRecord``, drawn by Random.random() alone, so that the batch
    is the same on every Python: a tenth from POOL, a tenth ties, a tenth fractions of a million,
    and the rest x, x^3 or x^8 of a uniform x; holdouts missing for 30 %, theorems for 3 %."""
    rng = random.Random(seed)
    out: list[Any] = []
    for i in range(n):
        r = rng.random()
        p: float | Fraction | int
        if r < 0.1:
            p = POOL[int(rng.random() * len(POOL))]
        elif r < 0.2 and out:
            p = out[int(rng.random() * len(out))].discovery_p
        elif r < 0.3:
            p = Fraction(int(rng.random() * 10**6), 10**6 + int(rng.random() * 9 * 10**6))
        else:
            x = rng.random()
            k = int(rng.random() * 3)
            p = x if k == 0 else x * x * x if k == 1 else ((x * x) * (x * x)) * ((x * x) * (x * x))
        hold = None if rng.random() < 0.3 else rng.random() * rng.random()
        theorem = rng.random() < 0.03
        out.append(
            module.HypothesisRecord(
                f"h{i}", f"hypothesis {i}", p, hold, theorem, "ref" if theorem else None
            )
        )
    return out


def call_of(module: ModuleType, n: int, op: str, rows: Path | None) -> Callable[[], object]:
    if op == "run":
        batch = records(module, n)

        def run() -> object:
            return module.run_two_phase_sieve(
                batch, fdr_alpha=FDR_ALPHA, holdout_alpha=HOLDOUT_ALPHA
            )[1]

        return run
    assert rows is not None
    blob = json.loads(rows.read_text())

    def verify() -> object:
        assert module.verify_serialized_verdicts(
            blob["rows"], expected_digest=blob["digest"], **ALPHAS_EXACT
        )
        return None

    return verify


def child(path: str, n: int, op: str, rows: str, mode: str) -> None:
    call = call_of(load("fdr_child", path), n, op, Path(rows) if rows else None)
    if mode == "tracemalloc":
        call()
        tracemalloc.start()
        start = tracemalloc.get_traced_memory()[0]
        call()
        print(tracemalloc.get_traced_memory()[1] - start)
        return
    call()
    with open("/proc/self/status") as status:
        print(next(int(line.split()[1]) for line in status if line.startswith("VmHWM:")))


def write_rows(base: ModuleType, n: int, folder: Path) -> Path:
    verdicts, digest = base.run_two_phase_sieve(
        records(base, n), fdr_alpha=FDR_ALPHA, holdout_alpha=HOLDOUT_ALPHA
    )
    path = folder / f"rows_{n}.json"
    path.write_text(json.dumps({"rows": [asdict(v) for v in verdicts], "digest": digest}))
    return path


def timings(columns: dict[str, ModuleType], sizes: list[int], rounds: int, folder: Path) -> None:
    names = list(columns)
    print(f"Best (median) of {rounds} rounds in alternation, per call\n")
    print("| records | call | base | control / base | this tree | speed-up |")
    print("| ---: | :--- | ---: | ---: | ---: | ---: |")
    for n in sizes:
        rows = write_rows(columns[names[0]], n, folder)
        reps = max(1, 2000 // n)
        for op in ("run", "verify"):
            calls = {name: call_of(module, n, op, rows) for name, module in columns.items()}
            answers = {call() for call in calls.values()}  # the digest, or None once verified
            if len(answers) != 1:
                raise SystemExit(f"the columns disagree on {op} at {n} records: {answers}")
            times: dict[str, list[float]] = {name: [] for name in names}
            for round_ in range(rounds):
                for name in names if round_ % 2 == 0 else names[::-1]:
                    started = time.perf_counter()
                    for _ in range(reps):
                        calls[name]()
                    times[name].append((time.perf_counter() - started) / reps)
            best = {name: min(t) for name, t in times.items()}
            median = {name: statistics.median(t) for name, t in times.items()}
            base, control, tree = names
            scale, unit = (1e6, "µs") if best[base] < 1e-3 else (1e3, "ms")
            print(
                f"| {n:,} | {op} | {best[base] * scale:.1f} ({median[base] * scale:.1f}) {unit} "
                f"| {best[control] / best[base]:.3f} ({median[control] / median[base]:.3f}) "
                f"| {best[tree] * scale:.1f} ({median[tree] * scale:.1f}) {unit} "
                f"| {best[base] / best[tree]:.2f}× ({median[base] / median[tree]:.2f}×) |",
                flush=True,
            )


def memory(paths: dict[str, str], sizes: list[int], runs: int, folder: Path) -> None:
    env = {**os.environ, **GLIBC}
    names = list(paths)

    def measure(path: str, n: int, op: str, mode: str) -> int:
        rows = str(folder / f"rows_{n}.json") if op == "verify" else ""
        argv = [sys.executable, __file__, "--child", path, str(n), op, rows, mode]
        return int(subprocess.run(argv, env=env, check=True, capture_output=True, text=True).stdout)

    print(f"\nMemory per call: tracemalloc peak, and median lifetime VmHWM of {runs} processes\n")
    print("| records | call | tracemalloc, base | tracemalloc, this tree | VmHWM, base | VmHWM, control | VmHWM, this tree |")
    print("| ---: | :--- | ---: | ---: | ---: | ---: | ---: |")
    base, _, tree = names
    for n in sizes:
        for op in ("run", "verify"):
            traced = {name: measure(paths[name], n, op, "tracemalloc") for name in (base, tree)}
            hwm: dict[str, list[int]] = {name: [] for name in names}
            for run_ in range(runs):
                for name in names if run_ % 2 == 0 else names[::-1]:
                    hwm[name].append(measure(paths[name], n, op, "vmhwm"))
            cells = " | ".join(f"{statistics.median(hwm[name]):,.0f} KiB" for name in names)
            print(f"| {n:,} | {op} | {traced[base]:,} B | {traced[tree]:,} B | {cells} |", flush=True)


def main() -> None:
    if len(sys.argv) > 1 and sys.argv[1] == "--child":
        child(sys.argv[2], int(sys.argv[3]), sys.argv[4], sys.argv[5], sys.argv[6])
        return
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--base", required=True, help="a base copy of scripts/fdr_sieve.py")
    parser.add_argument("--sizes", type=int, nargs="+", default=[1, 10, 100, 1000, 4000, 40000])
    parser.add_argument("--rounds", type=int, default=15)
    parser.add_argument("--memory", action="store_true")
    parser.add_argument("--memory-runs", type=int, default=3)
    args = parser.parse_args()
    paths = {"base": args.base, "control": args.base, "this tree": str(TREE)}
    columns = {name: load(f"fdr_{i}", path) for i, (name, path) in enumerate(paths.items())}
    with tempfile.TemporaryDirectory() as folder:
        timings(columns, args.sizes, args.rounds, Path(folder))
        if args.memory:
            memory(paths, args.sizes, args.memory_runs, Path(folder))


if __name__ == "__main__":
    main()
