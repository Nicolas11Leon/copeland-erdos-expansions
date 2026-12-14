"""Speed of the operator kernels of ``ceexp-core`` (contract version 9).

The measurements back the dispatch policy of ``ceexp.operators`` and the figures in
``docs/native/contract.md``. Each row times one call of a public operator, the lazy ones
consumed with ``list`` as a program would consume them:

* ``scalars``: ``rad`` on 8 to 32 bits, ``modular_power_residue`` on 13 to 64 bits, and
  ``format_in_base`` on 64 bits and past them;
* ``lazy``: ``rad_sequence``, ``diag_rad``, ``iter_modular_residue`` and
  ``extinction_mask`` over ranges and lists, read in native windows, and over
  iterators, read one term at a time;
* ``builders``: the zero-padded concatenations, ``hex_combine``, the staircase and the
  radical embedding;
* ``small``: the shortest calls, where the fixed cost of a call weighs most, and the
  calls under the thresholds, which ``ceexp`` keeps in Python: there the Rust path
  lowers the thresholds to zero, so that the operator calls the kernel as it would if
  ``ceexp`` forwarded it.

Each call runs on two paths: the Rust kernels (explicit ``rust`` backend, conversions
included) and the pure-Python operators. The operators do not use ``gmpy2``, so the
``gmpy2`` backend runs the same Python code and has no column. Both paths must return
the same value. The paths run in alternation, one call each per round (or a batch of
about 50 ms for calls under 10 ms), so that a change of clock speed affects them alike;
each point is the best of three rounds (``--runs`` changes this). Long windows run on
the rayon thread pool, which uses every core; ``RAYON_NUM_THREADS=1`` keeps them on one.
Requires ``ceexp-core`` (``maturin develop --release --locked`` in ``rust/ceexp_py``):

    PYTHONPATH=src python3 benchmarks/bench_native_operators.py
    PYTHONPATH=src RAYON_NUM_THREADS=1 python3 benchmarks/bench_native_operators.py --part lazy
    PYTHONPATH=src python3 benchmarks/bench_native_operators.py --part small --runs 7

The third command gives the rows of the contract for the shortest calls, which take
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
from ceexp.operators import (
    _batches,
    arithmetic,
    combinators,
    concat_digits,
    cross_pad,
    diag_rad,
    extinction_mask,
    format_in_base,
    hex_combine,
    iter_modular_residue,
    modular,
    modular_power_residue,
    pad_const,
    pad_linear,
    positional,
    rad,
    rad_sequence,
    radical_embed_digits,
    staircase_digits,
)

NATIVE: Any = None
PATHS = ("rust", "stdlib")
PRIMORIAL_47 = 614_889_782_588_491_410  # 2 * 3 * 5 * ... * 47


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
    """Lower the thresholds of the operators to zero: every int up to 2**64 - 1 then
    reaches the scalar kernels, and every list, tuple or range a window."""
    lowered = [
        (arithmetic, "RAD_NATIVE_MIN", 0),
        (modular, "POW_NATIVE_MIN", 0),
        (positional, "_FORMAT_NATIVE_MIN", (0,) * 37),
        (arithmetic, "WINDOW_MIN_LENGTH", 0),
        (combinators, "WINDOW_MIN_LENGTH", 0),
        (modular, "WINDOW_MIN_LENGTH", 0),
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


def _header(title: str) -> None:
    print(f"\n### {title}\n")
    print("| Call | Size | Rust | Pure Python | Python / Rust |")
    print("| :--- | :--- | ---: | ---: | ---: |")


def _sample(bits: int, count: int = 200) -> list[int]:
    """``count`` deterministic odd integers of exactly ``bits`` bits, spread over their range.

    There are only ``2**(bits - 2)`` of them, so for small ``bits`` they repeat.
    """
    half = 1 << (bits - 1)
    step = max(1, (half - 1) // count) | 1
    return [(half + i * step % half) | 1 for i in range(count)]


def bench_scalars(runs: int) -> None:
    _header("Scalars, 200 calls per row")
    for bits in (8, 16, 24, 32):
        xs = _sample(bits)
        _row("[rad(n) for n in xs]", f"{bits}-bit n", lambda xs=xs: [rad(n) for n in xs], runs)
    for bits in (13, 16, 32, 48, 64):
        xs = _sample(bits)
        _row(
            "[modular_power_residue(n, base=10) for n in xs]",
            f"{bits}-bit n",
            lambda xs=xs: [modular_power_residue(n, base=10) for n in xs],
            runs,
        )
    for base in (2, 16, 36):
        xs = _sample(64)
        _row(
            f"[format_in_base(n, {base}) for n in xs]",
            "64-bit n",
            lambda xs=xs, b=base: [format_in_base(n, b) for n in xs],
            runs,
        )
    _header("Digits past 64 bits")
    for bits in (1_000, 100_000):
        n = _sample(bits, 1)[0]
        for base in (2, 7, 36):
            _row(f"format_in_base(n, {base})", f"{bits:,}-bit n", lambda n=n, b=base: format_in_base(n, b), runs)


def bench_lazy(runs: int) -> None:
    _header("Lazy operators over ranges and lists, read in windows")
    for stop in (1_000, 100_000):
        _row("list(rad_sequence(range(1, N)))", f"N = {stop:,}", lambda N=stop: list(rad_sequence(range(1, N))), runs)
    big = range(2**32, 2**32 + 1_000)
    _row("list(rad_sequence(range(2**32, 2**32 + N)))", "N = 1,000", lambda: list(rad_sequence(big)), runs)
    xs, ys = list(range(1, 5_001)), list(range(5_001, 10_001))
    _row("list(diag_rad(xs, ys))", "5,000 pairs", lambda: list(diag_rad(xs, ys)), runs)
    for stop in (1_000, 100_000):
        _row(
            "list(iter_modular_residue(range(1, N), base=10))",
            f"N = {stop:,}",
            lambda N=stop: list(iter_modular_residue(range(1, N), base=10)),
            runs,
        )
    big = range(2**50, 2**50 + 20_000)
    _row("list(iter_modular_residue(range(2**50, 2**50 + N), base=3))", "N = 20,000", lambda: list(iter_modular_residue(big, base=3)), runs)
    _row("list(extinction_mask(range(1, N)))", "N = 100,000", lambda: list(extinction_mask(range(1, 100_000))), runs)

    _header("Lazy operators over iterators, read one term at a time")
    _row("list(rad_sequence(iter(range(1, N))))", "N = 100,000", lambda: list(rad_sequence(iter(range(1, 100_000)))), runs)
    _row(
        "list(iter_modular_residue(iter(range(1, N)), base=10))",
        "N = 100,000",
        lambda: list(iter_modular_residue(iter(range(1, 100_000)), base=10)),
        runs,
    )


def bench_builders(runs: int) -> None:
    _header("Digit builders")
    for digits in (1_000, 1_000_000):
        _row("concat_digits(range(1, 10**7), max_digits=D)", f"D = {digits:,}", lambda D=digits: concat_digits(range(1, 10**7), max_digits=D), runs)
    _row("concat_digits(range(1, N), base=2)", "N = 100,000", lambda: concat_digits(range(1, 100_000), base=2), runs)
    _row("pad_const(range(1, N), 3)", "N = 100,000", lambda: pad_const(range(1, 100_000), 3), runs)
    _row("pad_linear(range(1, N))", "N = 1,000", lambda: pad_linear(range(1, 1_000)), runs)
    zeros = [j % 7 for j in range(100_000)]
    _row("cross_pad(range(1, N), zeros)", "N = 100,000", lambda: cross_pad(range(1, 100_000), zeros), runs)
    mods = list(range(100_000))
    _row("hex_combine(range(1, N), zeros, mods)", "N = 100,000", lambda: hex_combine(range(1, 100_000), zeros, mods), runs)
    _row("staircase_digits(range(1, N), terms=N)", "N = 100,000", lambda: staircase_digits(range(1, 100_000), terms=100_000), runs)
    for n in (9_973, 999_983, PRIMORIAL_47):
        _row("radical_embed_digits(n)", f"n = {n:,}", lambda n=n: radical_embed_digits(n), runs)


def bench_small(runs: int) -> None:
    # The thresholds, read once: the rows under them lower the module constants.
    rad_min, pow_min, length = arithmetic.RAD_NATIVE_MIN, modular.POW_NATIVE_MIN, _batches.WINDOW_MIN_LENGTH
    _header("Shortest calls")
    _row("rad(n)", f"n = {rad_min}", lambda: rad(rad_min), runs)
    _row("modular_power_residue(n)", f"n = {pow_min + 1}", lambda: modular_power_residue(pow_min + 1), runs)
    _row("format_in_base(n, 16)", "n = 16**4", lambda: format_in_base(16**4, 16), runs)
    seq = list(range(1, length + 1))
    _row("list(rad_sequence(xs))", f"{length} terms", lambda: list(rad_sequence(seq)), runs)
    _row("list(iter_modular_residue(xs))", f"{length} terms", lambda: list(iter_modular_residue(seq)), runs)
    _row("list(diag_rad(xs, xs))", f"{length} pairs", lambda: list(diag_rad(seq, seq)), runs)
    for terms in (1, 3, 10):
        _row("concat_digits(range(1, N + 1))", f"N = {terms}", lambda N=terms: concat_digits(range(1, N + 1)), runs)
    _row("staircase_digits([1, 10, 100])", "3 terms", lambda: staircase_digits([1, 10, 100]), runs)
    for n in (1, 10, 210):
        _row("radical_embed_digits(n)", f"n = {n}", lambda n=n: radical_embed_digits(n), runs)

    _header("Under the thresholds, not forwarded")
    for n in (rad_min - 1, 12):
        _row("rad(n)", f"n = {n}", lambda n=n: rad(n), runs, True)
    for n in (pow_min - 1, 100):
        _row("modular_power_residue(n)", f"n = {n}", lambda n=n: modular_power_residue(n), runs, True)
    _row("format_in_base(n, 16)", "n = 16**4 - 1", lambda: format_in_base(16**4 - 1, 16), runs, True)
    _row("format_in_base(n, 36)", "n = 35", lambda: format_in_base(35, 36), runs, True)
    for count in (3, length - 1):
        short = list(range(1, count + 1))
        _row("list(rad_sequence(xs))", f"{count} terms", lambda s=short: list(rad_sequence(s)), runs, True)
        _row("list(iter_modular_residue(xs))", f"{count} terms", lambda s=short: list(iter_modular_residue(s)), runs, True)
        _row("list(diag_rad(xs, xs))", f"{count} pairs", lambda s=short: list(diag_rad(s, s)), runs, True)

def main() -> int:
    global NATIVE
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--part", choices=("all", "scalars", "lazy", "builders", "small"), default="all")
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
    if args.part in ("all", "scalars"):
        bench_scalars(args.runs)
    if args.part in ("all", "lazy"):
        bench_lazy(args.runs)
    if args.part in ("all", "builders"):
        bench_builders(args.runs)
    if args.part in ("all", "small"):
        bench_small(args.runs)
    return 0


if __name__ == "__main__":
    sys.exit(main())
