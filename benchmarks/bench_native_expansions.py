"""Speed of the certified-expansion kernels of ``ceexp-core`` (contract version 5).

Two measurements back the dispatch policy of ``ceexp.expansions`` and
``ceexp.oppenheim`` and the figures in ``docs/native/contract.md``:

* ``kernels``: the certified Engel, Pierce, Lüroth, continued-fraction and greedy
  Egyptian prefixes of the Copeland–Erdős interval ``[L_n, L_n + 10^-n]`` (``n``
  decimal digits), timed through the private functions that the public API calls
  (``_certify_rec``, ``_certify_rec_cf``, ``_certify_greedy_interval``) with the
  argument types it passes them, on three paths: the Rust kernel (explicit ``rust``
  backend, conversions included), the ``gmpy2`` path and the pure-Python path.
* ``oppenheim``: ``oppenheim_interval_certifier`` on the same interval for the Engel,
  Lüroth, Sylvester and Cantor-product schemes, and ``oppenheim_expansion`` on its
  lower end with a term cap (400 terms when ``g`` is 1, 12 otherwise: when ``g`` is not
  1 the denominator grows at every step), on the same three paths.

Every path must return the same terms. The paths run in alternation, one call each
per round (or a batch of about 50 ms for calls under 10 ms), so that a change of clock
speed affects them alike; each point is the best of three rounds (one round above
20,000 digits; ``--runs`` changes this). The ``gmpy2`` column needs ``gmpy2``; pure
Python is skipped above ``--python-max-digits`` (default 200,000; at a million digits
it takes 5 to 11 s per expansion). Requires ``ceexp-core`` (``maturin develop
--release --locked`` in ``rust/ceexp_py``). The second and third commands measure
the ``gmpy2`` thresholds of the expansions and of the Oppenheim loops around their
crossings:

    PYTHONPATH=src python3 benchmarks/bench_native_expansions.py
    PYTHONPATH=src python3 benchmarks/bench_native_expansions.py --part kernels \\
        --digits 19 20 40 14000 20000 28000 60000 80000 160000 450000 800000 1000000 \\
        --python-max-digits 0 --runs 7
    PYTHONPATH=src python3 benchmarks/bench_native_expansions.py --part oppenheim \\
        --oppenheim-digits 308 500 616 2466 4932 9864 13000 --python-max-digits 0 --runs 7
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

import ceexp
from ceexp import _backend
from ceexp import expansions as ex
from ceexp import oppenheim as op
from ceexp.constant import int_from_digits

EXPANSIONS = ("engel", "pierce", "luroth", "continued_fraction", "greedy_egyptian")
SCHEMES = (op.ENGEL, op.LUROTH, op.SYLVESTER, op.CANTOR_PRODUCT)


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


def _bits(digits: int) -> int:
    """Bits of ``10**digits``: ``floor(digits * log2(10)) + 1``."""
    return (10**digits).bit_length() if digits < 100_000 else (digits * 33_219_281) // 10_000_000 + 1


def _kernel_call(expansion: str, lo: Any, d: Any) -> Callable[[], list[int]]:
    """The private function that ``certify_expansion`` calls on ``[lo/d, (lo + 1)/d]``."""
    hi = lo + 1
    if expansion == "continued_fraction":
        return lambda: ex._certify_rec_cf(lo, d, hi, d, None)
    if expansion == "greedy_egyptian":
        return lambda: ex._certify_greedy_interval(lo, hi, d, None)
    return lambda: ex._certify_rec(expansion, lo, hi, d, None, 4096)


def _cell(seconds: float | None) -> str:
    if seconds is None:
        return "—"
    return f"{seconds * 1e3:.3g} ms" if seconds < 1 else f"{seconds:.3g} s"


def _ratio(slow: float | None, fast: float) -> str:
    return "—" if slow is None else f"{slow / fast:.2f}×"


def _path(name: str) -> Any:
    """The backend context of a path: ``rust``, ``gmpy2`` or ``stdlib``."""
    return _backend.force_stdlib() if name == "stdlib" else _backend.force_backend(name)


def _three_paths(
    make: Callable[[str], Callable[[], list[int]]], runs: int, with_python: bool, label: str
) -> tuple[float, float | None, float | None, list[int]]:
    """Rust, gmpy2 and pure-Python times of ``make(path)()``, in alternation; all must agree."""
    names = ["rust"] + (["gmpy2"] if _backend.HAS_GMPY2 else []) + (["stdlib"] if with_python else [])
    best: dict[str, float] = {}
    timers: dict[str, Callable[[], float]] = {}
    terms: list[int] = []
    for name in names:
        with _path(name):
            value, best[name], timers[name] = _timer(make(name))
        if name == "rust":
            terms = value
        elif value != terms:
            raise AssertionError(f"{label}: the kernel and the {name} path disagree")
    if not all(type(t) is int for t in terms):
        raise AssertionError(f"{label}: the kernel returned a term that is not an int")
    for round_ in range(runs):
        for name in names:
            if round_ == runs - 1 and best[name] != float("inf"):
                continue  # the first call already counted as a round
            with _path(name):
                best[name] = min(best[name], timers[name]())
    return best["rust"], best.get("gmpy2"), best.get("stdlib"), terms


def _runs(digits: int, runs: int | None) -> int:
    return runs if runs is not None else (3 if digits <= 20_000 else 1)


def bench_kernels(sizes: list[int], python_max_digits: int, runs_arg: int | None) -> None:
    print("\n### Certified expansions of [L_n, L_n + 10^-n]\n")
    print("| Expansion | Digits | Bits | Terms | Rust | gmpy2 | Pure Python | gmpy2 / Rust | Python / Rust |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for digits in sizes:
        lo_int = int_from_digits(ceexp.copeland_erdos_digits(digits))
        d_int = 10**digits
        runs = _runs(digits, runs_arg)
        for expansion in EXPANSIONS:

            def make(backend: str) -> Callable[[], list[int]]:
                # The public API passes gmpy2 integers whenever gmpy2 is loaded.
                if backend != "stdlib" and _backend.gmpy2 is not None:
                    mpz = _backend.gmpy2.mpz
                    return _kernel_call(expansion, mpz(lo_int), mpz(d_int))
                return _kernel_call(expansion, lo_int, d_int)

            rust_time, gmpy2_time, python_time, terms = _three_paths(
                make, runs, digits <= python_max_digits, f"{expansion} at {digits} digits"
            )
            print(
                f"| {expansion} | {digits:,} | {_bits(digits):,} | {len(terms):,} | {_cell(rust_time)} "
                f"| {_cell(gmpy2_time)} | {_cell(python_time)} | {_ratio(gmpy2_time, rust_time)} "
                f"| {_ratio(python_time, rust_time)} |",
                flush=True,
            )


def bench_oppenheim(sizes: list[int], python_max_digits: int, runs_arg: int | None) -> None:
    print("\n### Oppenheim loops on [L_n, L_n + 10^-n] (interval) and at L_n (point)\n")
    print("| Scheme | Kind | Digits | Terms | Rust | gmpy2 | Pure Python | gmpy2 / Rust | Python / Rust |")
    print("| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for digits in sizes:
        lo = Fraction(int_from_digits(ceexp.copeland_erdos_digits(digits)), 10**digits)
        hi = lo + Fraction(1, 10**digits)
        runs = _runs(digits, runs_arg)
        for scheme in SCHEMES:
            cap = 400 if scheme.g is op._const_one else 12
            cases: list[tuple[str, Callable[[], list[int]]]] = [
                ("interval", lambda scheme=scheme: op.oppenheim_interval_certifier(lo, hi, scheme=scheme)),
                (f"point, {cap} terms", lambda scheme=scheme, cap=cap: op.oppenheim_expansion(lo, scheme, cap)),
            ]
            for kind, call in cases:
                rust_time, gmpy2_time, python_time, terms = _three_paths(
                    lambda _backend_name, call=call: call,
                    runs,
                    digits <= python_max_digits,
                    f"{scheme.name} {kind} at {digits} digits",
                )
                print(
                    f"| {scheme.name} | {kind} | {digits:,} | {len(terms):,} | {_cell(rust_time)} "
                    f"| {_cell(gmpy2_time)} | {_cell(python_time)} | {_ratio(gmpy2_time, rust_time)} "
                    f"| {_ratio(python_time, rust_time)} |",
                    flush=True,
                )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--part", choices=("all", "kernels", "oppenheim"), default="all")
    parser.add_argument("--digits", type=int, nargs="+", default=[20, 200, 2_000, 20_000, 200_000, 1_000_000])
    parser.add_argument(
        "--oppenheim-digits", type=int, nargs="+", default=[20, 200, 1_000, 2_000, 6_000, 20_000]
    )
    parser.add_argument("--python-max-digits", type=int, default=200_000)
    parser.add_argument("--runs", type=int, help="runs per point (default: 3 up to 20,000 digits, then 1)")
    args = parser.parse_args()
    with _backend.force_backend("rust"):
        native = _backend.native()
    if native is None:
        print(f"ceexp-core is not available: {_backend.RUST_UNAVAILABLE_REASON}", file=sys.stderr)
        return 1
    gmpy2_version = _backend.gmpy2.version() if _backend.gmpy2 is not None else "not installed"
    print(
        f"CPU: {_cpu()}; {platform.system()}; CPython {platform.python_version()}; "
        f"ceexp-core {native.__version__}; gmpy2 {gmpy2_version}"
    )
    if args.part in ("all", "kernels"):
        bench_kernels(args.digits, args.python_max_digits, args.runs)
    if args.part in ("all", "oppenheim"):
        bench_oppenheim(args.oppenheim_digits, args.python_max_digits, args.runs)
    return 0


if __name__ == "__main__":
    sys.exit(main())
