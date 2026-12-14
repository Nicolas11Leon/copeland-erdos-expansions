"""Speed of the Riemann zeta kernels of ``ceexp-core`` (contract version 7).

Two measurements back the dispatch policy of ``ceexp.zeta`` and the figures in
``docs/native/contract.md``:

* ``zeta``: ``decimal_zeta_interval(s, digits)`` for integer, half-integer and other
  rational ``s``, on both sides of the pole and near it. Warm calls keep what earlier
  calls cached (the Bernoulli numbers, and the decimal ``B_{2k} / (2k)!`` of the Python
  path); cold calls empty both caches first, as the first call of a process does.
* ``bernoulli``: ``B_{2k}`` from an empty table (``_bernoulli_even``, which the exact
  values ``zeta(-n)`` use), then the exact values ``zeta(-n)`` once the tables hold them.

Each call runs on three paths: the Rust kernels (explicit ``rust`` backend, conversions
included), the ``gmpy2`` path and the pure-Python path; every path must return the same
endpoints, exponents included. The paths run in alternation, one call each per round (or
a batch of about 50 ms for calls under 10 ms), so that a change of clock speed affects
them alike; each point is the best of three rounds (``--runs`` changes this). The
``gmpy2`` column needs ``gmpy2``. Requires ``ceexp-core`` (``maturin develop --release
--locked`` in ``rust/ceexp_py``):

    PYTHONPATH=src python3 benchmarks/bench_native_zeta.py
    PYTHONPATH=src python3 benchmarks/bench_native_zeta.py --part bernoulli --runs 7

The second command gives the Bernoulli rows of the contract: the lookups of ``zeta(-n)``
take microseconds, and seven rounds steady them.
"""

from __future__ import annotations

import argparse
import platform
import sys
import time
import timeit
from collections.abc import Callable
from fractions import Fraction
from typing import Any

from ceexp import _backend
from ceexp import zeta as zt

NATIVE: Any = None

# (label, s): both sides of the pole, near it, and the exponents whose powers take the
# exact, integer-root and exp/ln paths of _int_pow_rational_endpoints.
ZETA_ARGUMENTS: list[tuple[str, Fraction]] = [
    ("2", Fraction(2)),
    ("3/2", Fraction(3, 2)),
    ("9/4", Fraction(9, 4)),
    ("1 + 10^-6", 1 + Fraction(1, 10**6)),
    ("1/2", Fraction(1, 2)),
    ("2/3", Fraction(2, 3)),
    ("-7/2", Fraction(-7, 2)),
    ("2/31", Fraction(2, 31)),
]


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


def _cell(seconds: float | None) -> str:
    if seconds is None:
        return "—"
    if seconds < 1e-3:
        return f"{seconds * 1e6:.3g} µs"
    return f"{seconds * 1e3:.3g} ms" if seconds < 1 else f"{seconds:.3g} s"


def _ratio(slow: float | None, fast: float) -> str:
    return "—" if slow is None else f"{slow / fast:.2f}×"


def _path(name: str) -> Any:
    """The backend context of a path: ``rust``, ``gmpy2`` or ``stdlib``."""
    return _backend.force_stdlib() if name == "stdlib" else _backend.force_backend(name)


def _paths(call: Callable[[], Any], runs: int, label: str, names: list[str]) -> dict[str, float]:
    """Times of ``call()`` on each path of ``names``, in alternation; all must agree."""
    best: dict[str, float] = {}
    timers: dict[str, Callable[[], float]] = {}
    reference: Any = None
    for name in names:
        with _path(name):
            value, best[name], timers[name] = _timer(call)
        if name == "rust":
            reference = value
        elif value != reference:
            raise AssertionError(f"{label}: the kernel and the {name} path disagree")
    for round_ in range(runs):
        for name in names:
            if round_ == runs - 1 and best[name] != float("inf"):
                continue  # the first call already counted as a round
            with _path(name):
                best[name] = min(best[name], timers[name]())
    return best


def _row(label: str, size: str, call: Callable[[], Any], runs: int) -> None:
    names = ["rust"] + (["gmpy2"] if _backend.HAS_GMPY2 else []) + ["stdlib"]
    best = _paths(call, runs, f"{label} ({size})", names)
    rust_time, gmpy2_time, python_time = best["rust"], best.get("gmpy2"), best["stdlib"]
    print(
        f"| {label} | {size} | {_cell(rust_time)} | {_cell(gmpy2_time)} | {_cell(python_time)} "
        f"| {_ratio(gmpy2_time, rust_time)} | {_ratio(python_time, rust_time)} |",
        flush=True,
    )


def _header(title: str) -> None:
    print(f"\n### {title}\n")
    print("| Call | Size | Rust | gmpy2 | Pure Python | gmpy2 / Rust | Python / Rust |")
    print("| :--- | :--- | ---: | ---: | ---: | ---: | ---: |")


def _empty_caches() -> None:
    """Empty the Bernoulli tables of both paths (with the Python copies of the kernel's
    values) and the decimal cache of the Python path."""
    zt._bernoulli_over_fact_decimal.cache_clear()
    zt._NATIVE_BERNOULLI.clear()
    with zt._BERNOULLI_LOCK:
        del zt._BERNOULLI_EVEN[1:]
        zt._TANGENT_COLUMN.clear()
    NATIVE.zeta_clear_cache()


def _endpoints(s: Fraction, digits: int, cold: bool) -> Callable[[], Any]:
    """``decimal_zeta_interval(s, digits)`` as ``(lo, hi, prec)``, ``lo`` and ``hi`` as
    ``Decimal.as_tuple()``, so that the paths must agree exponent for exponent."""

    def call() -> Any:
        if cold:
            _empty_caches()
        iv = zt.decimal_zeta_interval(s, digits)
        return iv.lo.as_tuple(), iv.hi.as_tuple(), iv.prec

    return call


def bench_zeta(digit_counts: list[int], runs: int) -> None:
    for cold in (False, True):
        _header(f"decimal_zeta_interval(s, digits), {'cold' if cold else 'warm'} caches (ceexp.zeta)")
        for digits in digit_counts:
            for label, s in ZETA_ARGUMENTS:
                _row("decimal_zeta_interval", f"s = {label}, {digits:,} digits", _endpoints(s, digits, cold), runs)


def bench_bernoulli(indices: list[int], runs: int) -> None:
    _header("Bernoulli numbers B_2k from an empty table (ceexp.zeta._bernoulli_even)")
    for k in indices:

        def call(k: int = k) -> Fraction:
            _empty_caches()
            return zt._bernoulli_even(k)

        _row("_bernoulli_even(k)", f"k = {k:,}", call, runs)
    _header("Exact values zeta(-n), n = 2k - 1, warm caches (ceexp.zeta.zeta_interval)")
    for k in indices:

        def lookup(n: int = 2 * k - 1) -> Any:
            iv = zt.zeta_interval(-n, 30)
            return iv.lo, iv.hi

        _row("zeta_interval(-n, 30)", f"n = {2 * k - 1:,}", lookup, runs)


def main() -> int:
    global NATIVE
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--part", choices=("all", "zeta", "bernoulli"), default="all")
    parser.add_argument("--digits", type=int, nargs="+", default=[50, 200, 1_000])
    parser.add_argument("--indices", type=int, nargs="+", default=[100, 500, 2_000])
    parser.add_argument("--runs", type=int, default=3)
    args = parser.parse_args()
    with _backend.force_backend("rust"):
        NATIVE = _backend.native()
    if NATIVE is None:
        print(f"ceexp-core is not available: {_backend.RUST_UNAVAILABLE_REASON}", file=sys.stderr)
        return 1
    gmpy2_version = _backend.gmpy2.version() if _backend.gmpy2 is not None else "not installed"
    print(
        f"CPU: {_cpu()}; {platform.system()}; CPython {platform.python_version()}; "
        f"ceexp-core {NATIVE.__version__}; gmpy2 {gmpy2_version}"
    )
    if args.part in ("all", "zeta"):
        bench_zeta(args.digits, args.runs)
    if args.part in ("all", "bernoulli"):
        bench_bernoulli(args.indices, args.runs)
    return 0


if __name__ == "__main__":
    sys.exit(main())
