"""Speed of the streaming generators of ``ceexp-core`` (contract version 8).

The measurements back the dispatch policy of ``ceexp.generators`` and the figures in
``docs/native/contract.md``. Each row times one call of a public generator, consumed
with ``take`` or ``list`` as a program would consume it:

* ``sieves``: the primes, the k-almost primes, the semiprimes, and the primes and
  semiprimes of Z[1/10], unbounded (the first N terms) and bounded (every term up to a
  limit);
* ``records``: the highly composite numbers, those coprime to 10, and the records of
  tau_2 and tau_3;
* ``levels``: the decimal levels D_k of ``ceexp.generators.rings``;
* ``small``: the shortest calls that reach a stream (the smallest limits of the
  streams, one term or record), where the fixed cost of building a stream weighs most,
  and the calls below those limits, which ``ceexp`` keeps in Python: there the Rust
  path lowers the smallest limits to the first terms (2 and 4), so that the public
  generator takes its terms from the stream as it would if ``ceexp`` forwarded them;
* ``recurrences``: k-bonacci and two general linear recurrences. ``ceexp`` keeps them in
  Python, so their Rust column drains the native stream the way ``ceexp`` would if it
  forwarded them.

Each call runs on two paths: the Rust streams (explicit ``rust`` backend, conversions
included) and the pure-Python generators. The generators do not use ``gmpy2``, so the
``gmpy2`` backend runs the same Python code and has no column. Both paths must return
the same terms. The paths run in alternation, one call each per round (or a batch of
about 50 ms for calls under 10 ms), so that a change of clock speed affects them alike;
each point is the best of three rounds (``--runs`` changes this). Requires
``ceexp-core`` (``maturin develop --release --locked`` in ``rust/ceexp_py``):

    PYTHONPATH=src python3 benchmarks/bench_native_generators.py
    PYTHONPATH=src python3 benchmarks/bench_native_generators.py --part small --runs 7

The second command gives the rows of the contract for the shortest calls, which take
microseconds; seven rounds steady them.
"""

from __future__ import annotations

import argparse
import platform
import sys
import time
import timeit
from collections.abc import Callable, Iterator, Sequence
from contextlib import contextmanager, nullcontext
from itertools import islice
from typing import Any

import ceexp.generators.primes as gen_primes
import ceexp.generators.rings as gen_rings
from ceexp import _backend
from ceexp.generators import (
    decimal_cross_level_uncovered,
    decimal_level_irreducibles,
    iter_coprime_hcns,
    iter_hcns,
    iter_k_almost_primes,
    iter_linear_recurrence,
    iter_primes,
    iter_semiprimes,
    iter_tau_r_records,
    iter_z_inv_b_primes,
    iter_z_inv_b_semiprimes,
    take,
)
from ceexp.generators._streams import native_terms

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
def _from_first_terms() -> Iterator[None]:
    """Lower the smallest limits of the prime and semiprime streams to their first terms,
    2 and 4, in the modules that read them: the public generators then take a stream
    there."""
    lowered = {"PRIME_STREAM_MIN_LIMIT": 2, "SEMIPRIME_STREAM_MIN_LIMIT": 4}
    saved = [(module, name, getattr(module, name)) for module in (gen_primes, gen_rings) for name in lowered]
    try:
        for module, name, _ in saved:
            setattr(module, name, lowered[name])
        yield
    finally:
        for module, name, value in saved:
            setattr(module, name, value)


@contextmanager
def _path(name: str, first_terms: bool = False) -> Iterator[None]:
    """The backend context of a path: ``rust`` or ``stdlib``. With ``first_terms`` the
    Rust path takes the prime and semiprime streams from their first terms on."""
    if name == "stdlib":
        with _backend.force_stdlib():
            yield
        return
    with _backend.force_backend(name), (_from_first_terms() if first_terms else nullcontext()):
        yield


def _paths(call: Callable[[], Any], runs: int, label: str, first_terms: bool = False) -> dict[str, float]:
    """Times of ``call()`` on both paths, in alternation; both must agree."""
    best: dict[str, float] = {}
    timers: dict[str, Callable[[], float]] = {}
    reference: Any = None
    for name in PATHS:
        with _path(name, first_terms):
            value, best[name], timers[name] = _timer(call)
        if name == "rust":
            reference = value
        elif value != reference:
            raise AssertionError(f"{label}: the stream and the {name} path disagree")
    for round_ in range(runs):
        for name in PATHS:
            if round_ == runs - 1 and best[name] != float("inf"):
                continue  # the first call already counted as a round
            with _path(name, first_terms):
                best[name] = min(best[name], timers[name]())
    return best


def _row(label: str, size: str, call: Callable[[], Any], runs: int, first_terms: bool = False) -> None:
    best = _paths(call, runs, f"{label} ({size})", first_terms)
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


def bench_sieves(runs: int) -> None:
    _header("Primes and k-almost primes (ceexp.generators.primes, ceexp.generators.rings)")
    for n in (1_000, 100_000, 1_000_000):
        _row("take(iter_primes(), n)", f"n = {n:,}", lambda n=n: take(iter_primes(), n), runs)
    for limit in (1_000, 100_000, 10_000_000):
        _row("list(iter_primes(limit=L))", f"L = {limit:,}", lambda L=limit: list(iter_primes(limit=L)), runs)
    for n in (1_000, 100_000):
        _row("take(iter_semiprimes(), n)", f"n = {n:,}", lambda n=n: take(iter_semiprimes(), n), runs)
    for limit in (1_000, 2_000_000, 10_000_000):
        _row(
            "list(iter_semiprimes(limit=L))",
            f"L = {limit:,}",
            lambda L=limit: list(iter_semiprimes(limit=L)),
            runs,
        )
    for n in (1_000, 100_000):
        _row("take(iter_k_almost_primes(3), n)", f"n = {n:,}", lambda n=n: take(iter_k_almost_primes(3), n), runs)
    for limit in (10_000, 1_000_000):
        _row(
            "list(iter_k_almost_primes(3, limit=L))",
            f"L = {limit:,}",
            lambda L=limit: list(iter_k_almost_primes(3, limit=L)),
            runs,
        )
    for n in (1_000, 100_000):
        _row("take(iter_z_inv_b_primes(10), n)", f"n = {n:,}", lambda n=n: take(iter_z_inv_b_primes(10), n), runs)
        _row(
            "take(iter_z_inv_b_semiprimes(10), n)",
            f"n = {n:,}",
            lambda n=n: take(iter_z_inv_b_semiprimes(10), n),
            runs,
        )


def bench_records(runs: int) -> None:
    _header("Records of tau and tau_r (ceexp.generators.composite)")
    for n in (10, 100, 200):
        _row("take(iter_hcns(), n)", f"n = {n:,}", lambda n=n: take(iter_hcns(), n), runs)
    for exponent in (6, 18):
        _row(
            "list(iter_hcns(limit=L))",
            f"L = 10^{exponent}",
            lambda e=exponent: list(iter_hcns(limit=10**e)),
            runs,
        )
    for n in (10, 100):
        _row("take(iter_coprime_hcns(10), n)", f"n = {n:,}", lambda n=n: take(iter_coprime_hcns(10), n), runs)
    for r, n in ((2, 10), (2, 40), (3, 40)):
        _row(
            f"take(iter_tau_r_records({r}), n)",
            f"n = {n:,}",
            lambda r=r, n=n: take(iter_tau_r_records(r), n),
            runs,
        )


def bench_levels(runs: int) -> None:
    _header("Decimal levels D_k, base 10 (ceexp.generators.rings)")
    for k in (1, 2, 3, 4, 5):
        _row("decimal_level_irreducibles(k)", f"k = {k}", lambda k=k: decimal_level_irreducibles(k), runs)
    for k in (2, 3, 4, 5, 6):
        _row("decimal_cross_level_uncovered(k)", f"k = {k}", lambda k=k: decimal_cross_level_uncovered(k), runs)


def bench_small(runs: int) -> None:
    _header("Shortest calls that reach a stream")
    for limit in (3, 10, 100):
        _row("list(iter_primes(limit=L))", f"L = {limit}", lambda L=limit: list(iter_primes(limit=L)), runs)
    for limit in (6, 10, 100):
        _row("list(iter_semiprimes(limit=L))", f"L = {limit}", lambda L=limit: list(iter_semiprimes(limit=L)), runs)
    for limit in (8, 100):
        _row(
            "list(iter_k_almost_primes(3, limit=L))",
            f"L = {limit}",
            lambda L=limit: list(iter_k_almost_primes(3, limit=L)),
            runs,
        )
    for limit in (3, 100):
        _row(
            "list(iter_z_inv_b_primes(10, limit=L))",
            f"L = {limit}",
            lambda L=limit: list(iter_z_inv_b_primes(10, limit=L)),
            runs,
        )
    for limit in (6, 300):
        _row(
            "list(iter_z_inv_b_semiprimes(10, limit=L))",
            f"L = {limit}",
            lambda L=limit: list(iter_z_inv_b_semiprimes(10, limit=L)),
            runs,
        )
    for limit in (1, 2, 10):
        _row("list(iter_hcns(limit=L))", f"L = {limit}", lambda L=limit: list(iter_hcns(limit=L)), runs)
    _row("take(iter_primes(), 1)", "1 term", lambda: take(iter_primes(), 1), runs)
    _row("take(iter_semiprimes(), 1)", "1 term", lambda: take(iter_semiprimes(), 1), runs)
    _row("take(iter_hcns(), 1)", "1 record", lambda: take(iter_hcns(), 1), runs)
    _row("take(iter_hcns(include_one=False), 1)", "1 record", lambda: take(iter_hcns(include_one=False), 1), runs)
    _row("take(iter_tau_r_records(2), 1)", "1 record", lambda: take(iter_tau_r_records(2), 1), runs)

    _header("Below the smallest limits of the streams, not forwarded")
    _row("list(iter_primes(limit=L))", "L = 2", lambda: list(iter_primes(limit=2)), runs, True)
    _row("list(iter_z_inv_b_primes(10, limit=L))", "L = 2", lambda: list(iter_z_inv_b_primes(10, limit=2)), runs, True)
    for limit in (4, 5):
        _row("list(iter_semiprimes(limit=L))", f"L = {limit}", lambda L=limit: list(iter_semiprimes(limit=L)), runs, True)
        _row(
            "list(iter_z_inv_b_semiprimes(10, limit=L))",
            f"L = {limit}",
            lambda L=limit: list(iter_z_inv_b_semiprimes(10, limit=L)),
            runs,
            True,
        )


def _recurrence(coeffs: Sequence[int], init: Sequence[int], n: int) -> Callable[[], list[int]]:
    """The first ``n`` terms of a linear recurrence: from the native stream (drained as
    ``ceexp`` would drain it) on the Rust path, from the Python generator otherwise."""

    def python() -> Iterator[int]:
        return iter_linear_recurrence(coeffs, init)

    def call() -> list[int]:
        if _backend.native() is None:
            return take(python(), n)
        stream = NATIVE.recurrence_stream(list(coeffs), list(init))
        terms = native_terms(stream, lambda: islice(python(), len(init), None))
        return list(init) + take(terms, n - len(init))

    return call


def bench_recurrences(runs: int) -> None:
    _header("Linear recurrences, not forwarded (ceexp.generators.patterns)")
    for n in (100, 10_000):
        _row("take(iter_kbonacci(2), n)", f"n = {n:,}", _recurrence((1, 1), (1, 1), n), runs)
    _row("take(iter_kbonacci(5), n)", "n = 10,000", _recurrence((1,) * 5, (1,) * 5, 10_000), runs)
    for n in (1_000, 10_000):
        _row("Pell, a_n = 2 a_(n-1) + a_(n-2)", f"n = {n:,}", _recurrence((2, 1), (0, 1), n), runs)
    _row("a_n = 3 a_(n-1) - 2 a_(n-2) + 5 a_(n-3)", "n = 1,000", _recurrence((3, -2, 5), (1, 2, 3), 1_000), runs)


def main() -> int:
    global NATIVE
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--part", choices=("all", "sieves", "records", "levels", "small", "recurrences"), default="all"
    )
    parser.add_argument("--runs", type=int, default=3)
    args = parser.parse_args()
    with _backend.force_backend("rust"):
        NATIVE = _backend.native()
    if NATIVE is None:
        print(f"ceexp-core is not available: {_backend.RUST_UNAVAILABLE_REASON}", file=sys.stderr)
        return 1
    print(
        f"CPU: {_cpu()}; {platform.system()}; CPython {platform.python_version()}; "
        f"ceexp-core {NATIVE.__version__}"
    )
    if args.part in ("all", "sieves"):
        bench_sieves(args.runs)
    if args.part in ("all", "records"):
        bench_records(args.runs)
    if args.part in ("all", "levels"):
        bench_levels(args.runs)
    if args.part in ("all", "small"):
        bench_small(args.runs)
    if args.part in ("all", "recurrences"):
        bench_recurrences(args.runs)
    return 0


if __name__ == "__main__":
    sys.exit(main())
