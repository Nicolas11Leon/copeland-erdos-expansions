"""Speed of the Rust kernels that ``ceexp`` forwards to (contract version 3).

Three measurements back the dispatch thresholds of ``ceexp.compute.interval_ops``
and the figures in ``docs/native/contract.md`` and ADR-0006:

* ``kernels``: for each interval kernel, the time of the pure-Python function divided
  by the time of the Rust kernel, conversions to and from tuples included, at operand
  sizes from 256 to 65,536 bits. Above 1, Rust is faster. Each column is the size that
  the dispatch test compares: ``bits`` for intervals, the divisor for ``div_floor``,
  ``n`` for ``iroot_floor``, and about ``0.3 * bits`` digits for decimal output.
* ``overhead``: the public functions on small operands, which stay in Python, with
  and without ``ceexp-core`` loaded: the cost of the dispatch test alone.
* ``predict``: the cylinders and decimal predictions of
  ``ceexp.compute.decimal_predict`` on prefixes of 3 to 1,000 terms and on intervals
  of width ``1e-3`` to ``1e-300``, with and without ``ceexp-core`` loaded.
* ``lazy``: ``NLPReal.digits(n)`` for two expressions in pure Python and with the
  Rust kernels. The SHA-256 digests of both outputs must agree.
* ``share``: the part of each run with the Rust kernels spent inside the kernel calls,
  conversions included; the rest is the Python code of ``NLPReal`` and of the
  operations that stay in Python.

Each point is the best of three batches (one batch above 30,000 digits). Requires
``ceexp-core`` (``maturin develop --release --locked`` in ``rust/ceexp_py``):

    PYTHONPATH=src python3 benchmarks/bench_native_dispatch.py
    PYTHONPATH=src python3 benchmarks/bench_native_dispatch.py --part lazy --digits 3000 300000
"""

from __future__ import annotations

import argparse
import hashlib
import platform
import random
import sys
import time
import timeit
from collections.abc import Callable
from fractions import Fraction
from typing import Any

from ceexp import _backend
from ceexp.compute import decimal_predict as dp
from ceexp.compute import interval_ops as io
from ceexp.compute import nth_root, sqrt

SIZES = (256, 512, 1024, 2048, 4096, 16384, 65536)
Case = tuple[str, Callable[[], Any], Callable[[], Any]]


def _cpu() -> str:
    try:
        with open("/proc/cpuinfo", encoding="utf-8") as cpuinfo:
            for line in cpuinfo:
                if line.startswith("model name"):
                    return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or platform.machine()


def _per_call(fn: Callable[[], Any], target: float = 0.05) -> float:
    """Seconds per call: the best of three batches of about ``target`` seconds each."""
    start = time.perf_counter()
    fn()
    once = max(time.perf_counter() - start, 1e-7)
    number = max(1, int(target / once))
    return min(timeit.repeat(fn, number=number, repeat=3)) / number


def _tuple(iv: io.BinInterval) -> tuple[int, int, int]:
    return (iv.lo, iv.hi, iv.bits)


def _kernel_cases(native: Any, bits: int, rng: random.Random) -> list[Case]:
    """(name, pure-Python call, native call with conversions) at ``bits`` bits."""

    def interval() -> io.BinInterval:
        lo = rng.getrandbits(bits) | (1 << (bits - 1))
        return io.BinInterval(lo, lo + 3, bits)

    a, b = interval(), interval()
    ta, tb = _tuple(a), _tuple(b)
    num = rng.getrandbits(2 * bits) | 1
    den = rng.getrandbits(bits) | (1 << (bits - 1))
    radicand = rng.getrandbits(bits) | (1 << (bits - 1))
    small = rng.getrandbits(40) | 1
    digits = bits * 3 // 10  # the decimal kernels print about 0.3 digits per bit
    iv = io.BinInterval

    def native_bounds() -> tuple[str, str, bool]:
        return tuple(native.iv_to_decimal_bounds(ta, digits))  # type: ignore[return-value]

    def native_nearest() -> tuple[str, str, bool]:
        return tuple(native.iv_to_decimal_rounded(ta, digits, "nearest"))  # type: ignore[return-value]

    return [
        ("iv_add", lambda: io.iv_add(a, b, bits), lambda: iv(*native.iv_add(ta, tb, bits))),
        ("iv_rescale", lambda: io.iv_rescale(a, bits // 2), lambda: iv(*native.iv_rescale(ta, bits // 2))),
        ("iv_mul", lambda: io.iv_mul(a, b, bits), lambda: iv(*native.iv_mul(ta, tb, bits))),
        ("iv_div", lambda: io.iv_div(a, b, bits), lambda: iv(*native.iv_div(ta, tb, bits))),
        ("iv_sqrt", lambda: io.iv_sqrt(a, bits), lambda: iv(*native.iv_sqrt(ta, bits))),
        ("iv_nth_root, n = 3", lambda: io.iv_nth_root(a, 3, bits), lambda: iv(*native.iv_nth_root(ta, 3, bits))),
        ("iv_pow_int, exp = 7", lambda: io.iv_pow_int(a, 7, bits), lambda: iv(*native.iv_pow_int(ta, 7, bits))),
        (
            "iv_from_rational, 40-bit terms",
            lambda: io.iv_from_rational(small, small + 2, bits),
            lambda: iv(*native.iv_from_rational(small, small + 2, bits)),
        ),
        (
            "iv_from_rational, 2n by n bits",
            lambda: io.iv_from_rational(num, den, bits),
            lambda: iv(*native.iv_from_rational(num, den, bits)),
        ),
        ("div_floor (2n by n bits)", lambda: io.div_floor(num, den), lambda: native.div_floor(num, den)),
        ("iroot_floor, k = 2", lambda: io.iroot_floor(radicand, 2), lambda: native.iroot_floor(radicand, 2)),
        ("iroot_floor, k = 3", lambda: io.iroot_floor(radicand, 3), lambda: native.iroot_floor(radicand, 3)),
        ("iroot_floor, k = 7", lambda: io.iroot_floor(radicand, 7), lambda: native.iroot_floor(radicand, 7)),
        ("iv_to_decimal_bounds", lambda: io.iv_to_decimal_bounds(a, digits), native_bounds),
        ("iv_to_decimal_rounded", lambda: io.iv_to_decimal_rounded(a, digits, "nearest"), native_nearest),
    ]


def bench_kernels(native: Any) -> None:
    rng = random.Random(20261212)
    ratios: dict[str, list[float]] = {}
    for bits in SIZES:
        for name, python_call, native_call in _kernel_cases(native, bits, rng):
            with _backend.force_stdlib():
                expected = python_call()
                python_time = _per_call(python_call)
            if native_call() != expected:
                raise AssertionError(f"{name} at {bits} bits: the kernel and Python disagree")
            ratios.setdefault(name, []).append(python_time / _per_call(native_call))
    print("\n### Pure-Python time / Rust time, by operand size in bits\n")
    print("| Kernel | " + " | ".join(f"{bits:,}" for bits in SIZES) + " |")
    print("| :--- |" + " ---: |" * len(SIZES))
    for name, row in ratios.items():
        print(f"| `{name}` | " + " | ".join(f"{r:.2f}" for r in row) + " |")


def bench_overhead() -> None:
    a = io.BinInterval(3 << 126, (3 << 126) + 5, 128)
    b = io.BinInterval(5 << 126, (5 << 126) + 7, 128)
    cases: list[tuple[str, Callable[[], Any]]] = [
        ("iv_mul, 128 bits", lambda: io.iv_mul(a, b, 128)),
        ("iv_div, 128 bits", lambda: io.iv_div(a, b, 128)),
        ("iv_sqrt, 128 bits", lambda: io.iv_sqrt(a, 128)),
        ("iv_pow_int, exp = 3, 128 bits", lambda: io.iv_pow_int(a, 3, 128)),
        ("iv_to_decimal_rounded, 30 digits", lambda: io.iv_to_decimal_rounded(a, 30, "nearest")),
        ("div_floor, 128 by 64 bits", lambda: io.div_floor(a.lo, b.lo >> 64)),
    ]
    print("\n### Below the thresholds: time with `ceexp-core` loaded / time without\n")
    print("| Call | Without | With | Ratio |")
    print("| :--- | ---: | ---: | ---: |")
    for name, call in cases:
        with _backend.force_stdlib():
            without = _per_call(call, 0.1)
        with _backend.force_backend("rust"):
            with_native = _per_call(call, 0.1)
        print(f"| `{name}` | {without * 1e6:.2f} µs | {with_native * 1e6:.2f} µs | {with_native / without:.3f} |")


def bench_predict() -> None:
    cases: list[tuple[str, Callable[[], Any]]] = []
    for k in (3, 10, 100, 1_000):
        engel = [j * j + 1 for j in range(1, k + 1)]
        pierce = [j * j for j in range(1, k + 1)]
        luroth = [2 + j % 11 for j in range(k)]
        cf = [3] + [1 + j % 7 for j in range(k)]
        cases += [
            (f"cylinder_from_engel, {k:,} terms", lambda t=engel: dp.cylinder_from_engel(t)),
            (f"cylinder_from_pierce, {k:,} terms", lambda t=pierce: dp.cylinder_from_pierce(t)),
            (f"cylinder_from_luroth, {k:,} terms", lambda t=luroth: dp.cylinder_from_luroth(t)),
            (f"cylinder_from_cf, {k:,} terms", lambda t=cf: dp.cylinder_from_cf(t)),
            (f"predict_decimal_from_engel, {k:,} terms", lambda t=engel: dp.predict_decimal_from_engel(t)),
            (f"predict_decimal_from_cf, {k:,} terms", lambda t=cf: dp.predict_decimal_from_cf(t)),
        ]
    lo = Fraction(1, 7)
    for exponent in (3, 30, 300):
        hi = lo + Fraction(1, 10**exponent)
        cases.append(
            (
                f"predict_decimal_from_rational_interval, width 1e-{exponent}",
                lambda h=hi: dp.predict_decimal_from_rational_interval(lo, h),
            )
        )
    print("\n### Decimal prediction: time without `ceexp-core` / time with it\n")
    print("| Call | Pure Python | With the Rust kernels | Speed-up |")
    print("| :--- | ---: | ---: | ---: |")
    for name, call in cases:
        with _backend.force_stdlib():
            expected = call()
            python_time = _per_call(call)
        with _backend.force_backend("rust"):
            if call() != expected:
                raise AssertionError(f"{name}: the kernels and Python disagree")
            rust_time = _per_call(call)
        print(f"| `{name}` | {python_time * 1e6:.1f} µs | {rust_time * 1e6:.1f} µs | {python_time / rust_time:.2f}× |")


EXPRESSIONS: dict[str, Callable[[], Any]] = {
    "sqrt(2) + 3^(1/3) / 7": lambda: sqrt(2) + nth_root(3, 3) / 7,
    "(sqrt(2) sqrt(3) - 1/3)^3 / 5^(1/5)": lambda: (sqrt(2) * sqrt(3) - Fraction(1, 3)) ** 3 / nth_root(5, 5),
}


def _lazy_once(make: Callable[[], Any], digits: int) -> tuple[float, str]:
    value = make()  # fresh nodes: no interval is cached from an earlier run
    start = time.perf_counter()
    text = value.digits(digits)
    return time.perf_counter() - start, hashlib.sha256(text.encode()).hexdigest()


def bench_lazy(sizes: list[int]) -> None:
    print("\n### `NLPReal.digits(n)`: pure Python and with the Rust kernels\n")
    print("| Expression | Digits | Pure Python | Rust kernels | Speed-up |")
    print("| :--- | ---: | ---: | ---: | ---: |")
    for label, make in EXPRESSIONS.items():
        for digits in sizes:
            best = {"stdlib": float("inf"), "rust": float("inf")}
            digests = set()
            for _ in range(3 if digits <= 30_000 else 1):
                for backend in ("stdlib", "rust"):
                    with _backend.force_backend(backend):
                        seconds, digest = _lazy_once(make, digits)
                    best[backend] = min(best[backend], seconds)
                    digests.add(digest)
            if len(digests) != 1:
                raise AssertionError(f"{label} at {digits} digits: the outputs differ")
            python_time, rust_time = best["stdlib"], best["rust"]
            print(
                f"| `{label}` | {digits:,} | {python_time:.4g} s | {rust_time:.4g} s "
                f"| {python_time / rust_time:.1f}× |"
            )


def bench_share(sizes: list[int]) -> None:
    real_call_native = _backend.call_native
    inside = [0.0]

    def timed_call_native(name: str, *args: object) -> Any:
        start = time.perf_counter()
        try:
            return real_call_native(name, *args)
        finally:
            inside[0] += time.perf_counter() - start

    print("\n### Share of each `NLPReal.digits(n)` run spent inside the Rust kernels\n")
    print("| Expression | Digits | Total | Inside the kernels | Share |")
    print("| :--- | ---: | ---: | ---: | ---: |")
    _backend.call_native = timed_call_native
    try:
        for label, make in EXPRESSIONS.items():
            for digits in sizes:
                inside[0] = 0.0
                with _backend.force_backend("rust"):
                    seconds, _ = _lazy_once(make, digits)
                print(
                    f"| `{label}` | {digits:,} | {seconds:.4g} s | {inside[0]:.4g} s "
                    f"| {100 * inside[0] / seconds:.0f} % |"
                )
    finally:
        _backend.call_native = real_call_native


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--part", choices=("all", "kernels", "overhead", "predict", "lazy", "share"), default="all"
    )
    parser.add_argument("--digits", type=int, nargs="+", default=[30, 300, 3_000, 30_000])
    args = parser.parse_args()
    with _backend.force_backend("rust"):
        native = _backend.native()
    if native is None:
        print(f"ceexp-core is not available: {_backend.RUST_UNAVAILABLE_REASON}", file=sys.stderr)
        return 1
    print(f"CPU: {_cpu()}; {platform.system()}; CPython {platform.python_version()}; ceexp-core {native.__version__}")
    if args.part in ("all", "kernels"):
        bench_kernels(native)
    if args.part in ("all", "overhead"):
        bench_overhead()
    if args.part in ("all", "predict"):
        bench_predict()
    if args.part in ("all", "lazy"):
        bench_lazy(args.digits)
    if args.part in ("all", "share"):
        bench_share(args.digits)
    return 0


if __name__ == "__main__":
    sys.exit(main())
