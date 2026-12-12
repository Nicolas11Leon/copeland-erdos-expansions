"""Speed of the constants and transcendental functions of ``ceexp-core`` (contract version 4).

Three measurements back the dispatch policy of ``ceexp.compute.constants`` and
``ceexp.compute.transcendentals`` (forward at every precision) and the figures in
``docs/native/contract.md``:

* ``small``: each public function at 0 to 4,096 bits, in pure Python and with
  ``ceexp-core`` loaded (forwarded, conversions included). Each point is the best of
  three batches.
* ``constants``: pi, e and ln 2 from 10,000 to 1,000,000 decimal digits, natively
  and in pure Python, one run each.
* ``functions``: exp, ln, atan, sin and cos together, and a real power, from 1,000 to
  10,000 decimal digits, natively and in pure Python, one run each.

Wherever both sides run, their enclosures must be identical. Pure Python is skipped
above ``--python-max-digits`` (default 100,000): at 1,000,000 digits it takes about
25 s for pi and for e, and four minutes for ln 2. Requires ``ceexp-core``
(``maturin develop --release --locked`` in ``rust/ceexp_py``):

    PYTHONPATH=src python3 benchmarks/bench_native_transcendentals.py
    PYTHONPATH=src python3 benchmarks/bench_native_transcendentals.py --part constants \\
        --python-max-digits 1000000
"""

from __future__ import annotations

import argparse
import platform
import sys
import time
import timeit
from collections.abc import Callable
from typing import Any

from ceexp import _backend
from ceexp.compute import constants as const
from ceexp.compute import transcendentals as trans
from ceexp.compute.interval_ops import BinInterval

SMALL_SIZES = (0, 64, 256, 1024, 4096)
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


def _once(fn: Callable[[], Any]) -> tuple[float, Any]:
    start = time.perf_counter()
    value = fn()
    return time.perf_counter() - start, value


def _bits(digits: int) -> int:
    """Bits that hold ``digits`` decimal digits: ``ceil(digits * log2(10))``."""
    return (digits * 33_219_281) // 10_000_000 + 1


def _ratio(numerator: int, denominator: int, bits: int) -> BinInterval:
    """A width-one interval at ``numerator / denominator`` with ``bits`` fractional bits."""
    lo = (numerator << bits) // denominator
    return BinInterval(lo, lo + 1, bits)


def _tuple(iv: BinInterval) -> tuple[int, int, int]:
    return (iv.lo, iv.hi, iv.bits)


def _function_cases(native: Any, bits: int) -> list[Case]:
    """(name, pure-Python call, native call with conversions) at precision ``bits``."""
    third = _ratio(1, 3, bits + 64)
    three = _ratio(3, 1, bits + 64)
    t_third, t_three = _tuple(third), _tuple(three)

    def native_sin_cos() -> tuple[BinInterval, BinInterval]:
        s, c = native.sin_cos_interval(t_third, bits)
        return BinInterval(*s), BinInterval(*c)

    return [
        ("exp(1/3)", lambda: const.exp_interval(third, bits), lambda: BinInterval(*native.exp_interval(t_third, bits))),
        ("ln(3)", lambda: trans.ln_interval(three, bits), lambda: BinInterval(*native.ln_interval(t_three, bits))),
        ("atan(1/3)", lambda: trans.atan_interval(third, bits), lambda: BinInterval(*native.atan_interval(t_third, bits))),
        ("sin and cos of 1/3", lambda: trans.sin_cos_interval(third, bits), native_sin_cos),
        (
            "3^(1/3)",
            lambda: trans.pow_real_interval(three, third, bits),
            lambda: BinInterval(*native.pow_real_interval(t_three, t_third, bits)),
        ),
    ]


def _constant_cases(native: Any, bits: int) -> list[Case]:
    return [
        ("pi", lambda: const.pi_interval(bits), lambda: BinInterval(*native.pi_interval(bits))),
        ("e", lambda: const.e_interval(bits), lambda: BinInterval(*native.e_interval(bits))),
        ("ln 2", lambda: const.ln2_interval(bits), lambda: BinInterval(*native.ln2_interval(bits))),
    ]


def bench_small(native: Any) -> None:
    rows: dict[str, list[str]] = {}
    for bits in SMALL_SIZES:
        cases = _constant_cases(native, bits) + _function_cases(native, bits)
        for name, python_call, _ in cases:
            with _backend.force_stdlib():
                expected = python_call()
                python_time = _per_call(python_call)
            with _backend.force_backend("rust"):
                if python_call() != expected:
                    raise AssertionError(f"{name} at {bits} bits: the kernel and Python disagree")
                rust_time = _per_call(python_call)
            rows.setdefault(name, []).append(
                f"{python_time * 1e6:,.1f} / {rust_time * 1e6:,.1f} µs ({python_time / rust_time:.1f}×)"
            )
    print("\n### Public functions: pure Python / with `ceexp-core`, by precision in bits\n")
    print("| Function | " + " | ".join(f"{bits:,}" for bits in SMALL_SIZES) + " |")
    print("| :--- |" + " ---: |" * len(SMALL_SIZES))
    for name, row in rows.items():
        print(f"| `{name}` | " + " | ".join(row) + " |")


def _bench_large(
    title: str,
    native: Any,
    sizes: list[int],
    python_max_digits: int,
    cases_at: Callable[[Any, int], list[Case]],
) -> None:
    print(f"\n### {title}: one run each\n")
    print("| Value | Digits | Bits | Rust | Pure Python | Speed-up |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: |")
    for digits in sizes:
        bits = _bits(digits)
        for name, python_call, native_call in cases_at(native, bits):
            rust_time, fast = _once(native_call)
            if digits > python_max_digits:
                print(f"| {name} | {digits:,} | {bits:,} | {rust_time:.3g} s | — | — |", flush=True)
                continue
            with _backend.force_stdlib():
                python_time, reference = _once(python_call)
            if fast != reference:
                raise AssertionError(f"{name} at {digits} digits: the kernel and Python disagree")
            print(
                f"| {name} | {digits:,} | {bits:,} | {rust_time:.3g} s | {python_time:.3g} s "
                f"| {python_time / rust_time:.1f}× |",
                flush=True,
            )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--part", choices=("all", "small", "constants", "functions"), default="all")
    parser.add_argument("--constant-digits", type=int, nargs="+", default=[10_000, 100_000, 1_000_000])
    parser.add_argument("--function-digits", type=int, nargs="+", default=[1_000, 3_000, 10_000])
    parser.add_argument("--python-max-digits", type=int, default=100_000)
    args = parser.parse_args()
    with _backend.force_backend("rust"):
        native = _backend.native()
    if native is None:
        print(f"ceexp-core is not available: {_backend.RUST_UNAVAILABLE_REASON}", file=sys.stderr)
        return 1
    print(f"CPU: {_cpu()}; {platform.system()}; CPython {platform.python_version()}; ceexp-core {native.__version__}")
    if args.part in ("all", "small"):
        bench_small(native)
    if args.part in ("all", "constants"):
        _bench_large("Constants", native, args.constant_digits, args.python_max_digits, _constant_cases)
    if args.part in ("all", "functions"):
        _bench_large("Functions", native, args.function_digits, args.python_max_digits, _function_cases)
    return 0


if __name__ == "__main__":
    sys.exit(main())
