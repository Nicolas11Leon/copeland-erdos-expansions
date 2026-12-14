"""Speed of the analyzer kernels of ``ceexp-core`` (contract version 10).

The measurements back the dispatch policy of ``ceexp.analyzers`` and the figures in
``docs/native/contract.md``. Each row times one call of a public function:

* ``thermometer``: ``analyze_modular_thermometer`` over ranges, primes and integers
  near 2**40 and 2**63: the residues, the two counts and the exact sum of fractions;
* ``patterns``: ``detect_patterns`` over ranges and over integers near 2**34 and
  10**12, whose radicals the kernels compute a window at a time;
* ``engine``: the seismograph and a small ``ExperimentMatrix``, whose certified
  expansions forward to the kernels of contract version 5 (no kernel of version 10);
* ``small``: the shortest calls that ``ceexp`` forwards, and the calls under the
  thresholds, which ``ceexp`` keeps in Python: there the Rust path lowers the
  thresholds to zero, so that the analyzer calls the kernel as it would if ``ceexp``
  forwarded it.

Each call runs on two paths: the Rust kernels (explicit ``rust`` backend, conversions
included) and the pure-Python analyzers. The analyzers do not use ``gmpy2``, so the
``gmpy2`` backend runs the same Python code and has no column. Both paths must return
the same value. The paths run in alternation, one call each per round (or a batch of
about 50 ms for calls under 10 ms), so that a change of clock speed affects them alike;
each point is the best of three rounds (``--runs`` changes this). Long batches and sums
run on the rayon thread pool, which uses every core; ``RAYON_NUM_THREADS=1`` keeps them
on one. Requires ``ceexp-core`` (``maturin develop --release --locked`` in
``rust/ceexp_py``):

    PYTHONPATH=src python3 benchmarks/bench_native_analyzers.py
    PYTHONPATH=src RAYON_NUM_THREADS=1 python3 benchmarks/bench_native_analyzers.py --part thermometer
    PYTHONPATH=src python3 benchmarks/bench_native_analyzers.py --part small --runs 7

The second command, and the same with ``--part patterns``, give the rows of the contract
on one thread. The third gives the rows for the shortest calls, which take
microseconds; seven rounds steady them.
"""

from __future__ import annotations

import argparse
import os
import platform
import sys
import time
import timeit
from collections.abc import Callable, Iterator
from contextlib import contextmanager, nullcontext
from typing import Any

from ceexp import _backend
from ceexp.analyzers import (
    analyze_digits_seismograph,
    analyze_modular_thermometer,
    detect_patterns,
    modular_stats,
    pattern_finder,
)
from ceexp.constant import first_primes
from ceexp.engine import ExperimentMatrix
from ceexp.operators import concat_digits, pad_const

NATIVE: Any = None
PATHS = ("rust", "stdlib")


def _cpu() -> str:
    try:
        with open("/proc/cpuinfo", encoding="utf-8") as cpuinfo:
            for line in cpuinfo:
                if line.startswith("model name"):
                    return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or platform.machine()


def _timer(fn: Callable[[], Any]) -> tuple[Any, float, Callable[[], float]]:
    """The value of ``fn()``, the time of that first call, and a function that times
    ``fn`` again: one call, or a batch of about 50 ms for calls under 10 ms."""
    start = time.perf_counter()
    value = fn()
    once = time.perf_counter() - start
    if once < 0.01:
        number = max(1, int(0.05 / max(once, 1e-7)))
        return value, float("inf"), lambda: timeit.timeit(fn, number=number) / number

    def single() -> float:
        start = time.perf_counter()
        fn()
        return time.perf_counter() - start

    return value, once, single


def _cell(seconds: float) -> str:
    if seconds < 1e-3:
        return f"{seconds * 1e6:.3g} µs"
    return f"{seconds * 1e3:.3g} ms" if seconds < 1 else f"{seconds:.3g} s"


@contextmanager
def _without_thresholds() -> Iterator[None]:
    """Lower the thresholds of the analyzers to zero: every list, tuple or range then
    reaches the kernels."""
    lowered = [
        (modular_stats, "THERMOMETER_NATIVE_MIN", 0),
        (pattern_finder, "RADICALS_NATIVE_MIN", 0),
    ]
    saved = [(module, name, getattr(module, name)) for module, name, _ in lowered]
    try:
        for module, name, value in lowered:
            setattr(module, name, value)
        yield
    finally:
        for module, name, value in saved:
            setattr(module, name, value)


@contextmanager
def _path(name: str, unthresholded: bool = False) -> Iterator[None]:
    """The backend context of a path: ``rust`` or ``stdlib``. With ``unthresholded`` the
    Rust path calls the kernels under their thresholds too."""
    if name == "stdlib":
        with _backend.force_stdlib():
            yield
        return
    with _backend.force_backend(name), (_without_thresholds() if unthresholded else nullcontext()):
        yield


def _paths(call: Callable[[], Any], runs: int, label: str, unthresholded: bool = False) -> dict[str, float]:
    """Times of ``call()`` on both paths, in alternation; both must agree."""
    best: dict[str, float] = {}
    timers: dict[str, Callable[[], float]] = {}
    reference: Any = None
    for name in PATHS:
        with _path(name, unthresholded):
            value, best[name], timers[name] = _timer(call)
        if name == "rust":
            reference = value
        elif value != reference:
            raise AssertionError(f"{label}: the kernels and the {name} path disagree")
    for round_ in range(runs):
        for name in PATHS:
            if round_ == runs - 1 and best[name] != float("inf"):
                continue  # the first call already counted as a round
            with _path(name, unthresholded):
                best[name] = min(best[name], timers[name]())
    return best


def _row(label: str, size: str, call: Callable[[], Any], runs: int, unthresholded: bool = False) -> None:
    best = _paths(call, runs, f"{label} ({size})", unthresholded)
    rust_time, python_time = best["rust"], best["stdlib"]
    print(
        f"| {label} | {size} | {_cell(rust_time)} | {_cell(python_time)} "
        f"| {python_time / rust_time:.2f}× |",
        flush=True,
    )


def _terms(count: int) -> str:
    return f"{count} term" if count == 1 else f"{count} terms"


def _header(title: str) -> None:
    print(f"\n### {title}\n")
    print("| Call | Size | Rust | Pure Python | Python / Rust |")
    print("| :--- | :--- | ---: | ---: | ---: |")


def bench_thermometer(runs: int) -> None:
    _header("Modular thermometer")
    for count in (1_000, 10_000, 100_000):
        seq = range(1, count + 1)
        _row("analyze_modular_thermometer(range(1, N + 1))", f"N = {count:,}", lambda s=seq: analyze_modular_thermometer(s), runs)
    with _backend.force_stdlib():
        primes = first_primes(20_000)
    _row("analyze_modular_thermometer(primes)", "20,000 primes", lambda: analyze_modular_thermometer(primes), runs)
    near_40 = list(range(2**40, 2**40 + 10_000))
    _row("analyze_modular_thermometer(xs, base=10)", "10,000 terms near 2**40", lambda: analyze_modular_thermometer(near_40, base=10), runs)
    near_63 = list(range(2**63, 2**63 + 2_000))
    _row("analyze_modular_thermometer(xs, base=10)", "2,000 terms near 2**63", lambda: analyze_modular_thermometer(near_63, base=10), runs)


def bench_patterns(runs: int) -> None:
    _header("Radical plateaus")
    for count in (1_000, 10_000, 100_000):
        seq = range(1, count + 1)
        _row("detect_patterns(range(1, N + 1))", f"N = {count:,}", lambda s=seq: detect_patterns(s), runs)
    near_34 = list(range(2**34, 2**34 + 1_000))
    _row("detect_patterns(xs)", "1,000 terms near 2**34", lambda: detect_patterns(near_34), runs)
    near_12 = list(range(10**12, 10**12 + 200))
    _row("detect_patterns(xs)", "200 terms near 10**12", lambda: detect_patterns(near_12), runs)


def bench_engine(runs: int) -> None:
    _header("Seismograph and experiment matrix (contract version 5)")
    for count in (1_000, 10_000):
        digits = concat_digits(range(1, 10**7), max_digits=count)
        _row("analyze_digits_seismograph(digits)", f"{count:,} digits", lambda d=digits: analyze_digits_seismograph(d), runs)
    with _backend.force_stdlib():
        primes = first_primes(2_000)
    families = {"primes": primes, "naturals": list(range(1, 2_001))}
    operators = {
        "concat": lambda s: concat_digits(s, max_digits=3_000),
        "pad3": lambda s: pad_const(s, 3, max_digits=3_000),
    }

    def matrix() -> tuple[str, str]:
        report = ExperimentMatrix(families, operators).run(workers=1)
        return report.sha256, report.to_json()

    _row("ExperimentMatrix(...).run(workers=1)", "2 × 2 cells, 3,000 digits", matrix, runs)


def bench_small(runs: int) -> None:
    # The thresholds, read once: the rows under them lower the module constants.
    thermo, rads = modular_stats.THERMOMETER_NATIVE_MIN, pattern_finder.RADICALS_NATIVE_MIN
    _header("Shortest calls")
    seq = list(range(1, thermo + 1))
    _row("analyze_modular_thermometer(xs)", f"{thermo} terms", lambda: analyze_modular_thermometer(seq), runs)
    seq_40 = list(range(2**40, 2**40 + thermo))
    _row("analyze_modular_thermometer(xs)", f"{thermo} terms near 2**40", lambda: analyze_modular_thermometer(seq_40), runs)
    short = list(range(1, rads + 1))
    _row("detect_patterns(xs)", f"{rads} terms", lambda: detect_patterns(short), runs)
    zeros = [0] * rads
    _row("detect_patterns(xs)", f"{rads} zeros", lambda: detect_patterns(zeros), runs)

    _header("Under the thresholds, not forwarded")
    for count in (1, thermo - 1):
        few = list(range(1, count + 1))
        _row("analyze_modular_thermometer(xs)", _terms(count), lambda s=few: analyze_modular_thermometer(s), runs, True)
    for count in (1, rads - 1):
        few = list(range(1, count + 1))
        _row("detect_patterns(xs)", _terms(count), lambda s=few: detect_patterns(s), runs, True)
    few_zeros = [0] * (rads - 1)
    _row("detect_patterns(xs)", f"{rads - 1} zeros", lambda: detect_patterns(few_zeros), runs, True)


def main() -> int:
    global NATIVE
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--part", choices=("all", "thermometer", "patterns", "engine", "small"), default="all")
    parser.add_argument("--runs", type=int, default=3)
    args = parser.parse_args()
    with _backend.force_backend("rust"):
        NATIVE = _backend.native()
    if NATIVE is None:
        print(f"ceexp-core is not available: {_backend.RUST_UNAVAILABLE_REASON}", file=sys.stderr)
        return 1
    threads = os.environ.get("RAYON_NUM_THREADS") or f"{os.cpu_count()} (every core)"
    print(
        f"CPU: {_cpu()}; {platform.system()}; CPython {platform.python_version()}; "
        f"ceexp-core {NATIVE.__version__}; rayon threads: {threads}"
    )
    if args.part in ("all", "thermometer"):
        bench_thermometer(args.runs)
    if args.part in ("all", "patterns"):
        bench_patterns(args.runs)
    if args.part in ("all", "engine"):
        bench_engine(args.runs)
    if args.part in ("all", "small"):
        bench_small(args.runs)
    return 0


if __name__ == "__main__":
    sys.exit(main())
