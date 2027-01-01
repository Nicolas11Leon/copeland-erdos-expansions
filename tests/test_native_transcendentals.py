"""Differential tests: the transcendental kernels of ``ceexp-core`` against the Python reference.

Contract version 4 adds Rust twins of ``ceexp.compute.constants`` (``pi_interval``, ``e_interval``,
``ln2_interval``, ``exp_interval``) and of ``ceexp.compute.transcendentals`` (``ln_interval``, ``atan_interval``,
``sin_cos_interval``, ``pow_real_interval``), with intervals passed as ``(lo, hi, bits)`` tuples. Contract version 15
returns the optimal enclosure of each function (ADR-0017), as Python does since ceexp 4.3.0, and adds ``tan_interval``;
version 17 adds ``atan2_interval``.
These tests call the native functions directly and compare each with its Python twin run under ``force_stdlib()``: the
same enclosures, bit for bit, and the same exception type for every rejected argument, on fixed arguments and on random
ones, whose number ``CEEXP_FUZZ_EXAMPLES`` sets. The two evaluate the functions
in different ways and share the definition of the result, so each one checks the other. How ``ceexp`` forwards to the
kernels is tested in ``tests/test_native_dispatch.py``. The module is skipped when ``ceexp-core`` is not installed.
"""

from __future__ import annotations

import os
import random
import sys
import unittest
from collections.abc import Callable
from pathlib import Path
from typing import Any

from ceexp import _backend
from ceexp.compute import constants as const
from ceexp.compute import transcendentals as trans
from ceexp.compute.interval_ops import BinInterval

try:
    from hypothesis import given, settings, strategies as st

    HAS_HYPOTHESIS = True
except ImportError:  # pragma: no cover - optional dev dependency
    HAS_HYPOTHESIS = False

TESTS = Path(__file__).resolve().parent
if str(TESTS) not in sys.path:
    sys.path.insert(0, str(TESTS))
import elementary_oracle as oracle  # noqa: E402

EXAMPLES = int(os.environ.get("CEEXP_FUZZ_EXAMPLES", "40"))
CONSTANTS = ("pi_interval", "e_interval", "ln2_interval")
FUNCTIONS = ("exp", "ln", "atan", "sin_cos", "tan", "pow")
TWINS: dict[str, Callable[..., Any]] = {
    "pi_interval": const.pi_interval,
    "e_interval": const.e_interval,
    "ln2_interval": const.ln2_interval,
    "exp_interval": const.exp_interval,
    "ln_interval": trans.ln_interval,
    "atan_interval": trans.atan_interval,
    "atan2_interval": trans.atan2_interval,
    "sin_cos_interval": trans.sin_cos_interval,
    "tan_interval": trans.tan_interval,
    "pow_real_interval": trans.pow_real_interval,
}

PRECISIONS = (0, 1, 2, 31, 32, 53, 63, 64, 65, 127, 200, 1000)


def _to_native(value: Any) -> Any:
    if isinstance(value, BinInterval):
        return (value.lo, value.hi, value.bits)
    if isinstance(value, tuple):
        return tuple(_to_native(v) for v in value)
    return value


def _outcome(fn: Callable[..., Any], *args: Any) -> tuple[str, Any]:
    """``("ok", value in tuple form)`` or ``("error", exception type)``."""
    try:
        return ("ok", _to_native(fn(*args)))
    except Exception as exc:  # the exception type is what is compared
        return ("error", type(exc))


def _brief(value: Any) -> str:
    if isinstance(value, int) and not isinstance(value, bool) and value.bit_length() > 256:
        return f"<int of {value.bit_length()} bits>"
    if isinstance(value, BinInterval):
        return f"BinInterval{_brief(_to_native(value))}"
    if isinstance(value, tuple):
        return "(" + ", ".join(_brief(v) for v in value) + ")"
    return repr(value)


def _point(num: int, den_bits: int) -> BinInterval:
    """The exact point ``num / 2**den_bits``."""
    return BinInterval(num, num, den_bits)


def _near(numerator: int, denominator: int, bits: int, width: int = 1) -> BinInterval:
    """A narrow interval at ``numerator / denominator`` with ``bits`` fractional bits."""
    lo = (numerator << bits) // denominator
    return BinInterval(lo, lo + width, bits)


def _arguments() -> list[BinInterval]:
    """Points, narrow and wide intervals of both signs and very different scales."""
    return [
        _point(0, 0),
        _point(1, 0),
        _point(-1, 0),
        _point(1, 1),
        _point(-3, 2),
        _point(7, 0),
        _point(-40, 0),
        _point(1, 64),
        _point(-(2**70 + 1), 72),
        _point(2**40 + 3, 0),
        _near(1, 3, 100),
        _near(-22, 7, 64, width=5),
        _near(355, 113, 30),
        _near(-355, 226, 300),
        _near(10**6, 1, 10, width=1 << 20),
        BinInterval(-3, 5, 4),
        BinInterval(-(5 << 10), 7 << 10, 10),
        BinInterval(1, 9, 1),
        BinInterval(-7, -2, 0),
        BinInterval(3, 2**30, 10),
        BinInterval(1, 2**200, 0),
        BinInterval(-(2**80), 2**80, 0),
    ]


def _moderate(x: BinInterval) -> bool:
    """Whether ``exp(x)`` has few enough bits to compute it."""
    return x.hi < 1 << (x.bits + 16)


@unittest.skipUnless(_backend.HAS_RUST, "ceexp-core is not installed")
class TestNativeTranscendentals(unittest.TestCase):
    native: Any

    @classmethod
    def setUpClass(cls) -> None:
        with _backend.force_backend("rust"):
            cls.native = _backend.native()

    def assert_same(self, name: str, *args: Any) -> None:
        """Native ``name`` on the tuple form of ``args`` against its Python twin."""
        with _backend.force_stdlib():
            expected = _outcome(TWINS[name], *args)
        got = _outcome(getattr(self.native, name), *map(_to_native, args))
        if got != expected:
            self.fail(f"{name}{_brief(args)}: native {_brief(got)}, reference {_brief(expected)}")

    def check_function(self, x: BinInterval, bits: int) -> None:
        if _moderate(x):
            self.assert_same("exp_interval", x, bits)
        for name in ("ln_interval", "atan_interval", "sin_cos_interval", "tan_interval"):
            self.assert_same(name, x, bits)
        for y in (_near(3, 2, x.bits + 1), _near(-1, 3, 40), BinInterval(-1, 5, 3)):
            self.assert_same("pow_real_interval", x, y, bits)

    # -- contract ------------------------------------------------------------------

    def test_contract_lists_every_function(self) -> None:
        self.assertEqual(self.native.CONTRACT_VERSION, _backend.NATIVE_CONTRACT)
        self.assertGreaterEqual(_backend.NATIVE_CONTRACT, 4)
        for name in TWINS:
            self.assertTrue(callable(getattr(self.native, name)), name)

    # -- constants -----------------------------------------------------------------

    def test_constants_at_every_small_precision(self) -> None:
        for bits in [*range(0, 260), 511, 512, 1023, 1024, 2047, 4096, 10_000]:
            for name in CONSTANTS:
                self.assert_same(name, bits)

    def test_constants_at_large_precisions(self) -> None:
        # About 100,000 decimal digits for pi and e, 30,000 for ln 2. The benchmark
        # benchmarks/bench_native_transcendentals.py compares all three up to a million.
        self.assert_same("pi_interval", 332_200)
        self.assert_same("e_interval", 332_200)
        self.assert_same("ln2_interval", 99_700)

    def test_million_digit_pi(self) -> None:
        # The pure-Python reference takes about 25 s here.
        self.assert_same("pi_interval", 1_000_000 * 3_322 // 1_000 + 64)

    # -- functions -----------------------------------------------------------------

    def test_functions_on_fixed_arguments(self) -> None:
        for x in _arguments():
            for bits in PRECISIONS:
                self.check_function(x, bits)

    def test_functions_at_large_precisions(self) -> None:
        for bits in (3000, 6700):
            for x in (_near(1, 3, bits + 64), _near(-17, 5, bits + 64, width=3)):
                self.check_function(x, bits)
        self.assert_same("ln_interval", _near(10, 1, 6800), 6700)
        self.assert_same("atan_interval", _near(9, 4, 6800), 6700)

    def test_random_boxes(self) -> None:
        """Up to 150 times ``CEEXP_FUZZ_EXAMPLES`` cases, over a third of them below 80 bits and a few up to 40,000. With 8,000
        examples they are more than a million."""
        for name in FUNCTIONS:
            rng = random.Random(f"parity {name}")
            for _ in range(25 * EXAMPLES):
                p = rng.randrange(rng.choice((80, 700, 3_000)) if rng.randrange(300) else 40_000)
                if name == "pow":
                    for x, y in oracle.powers(rng, p, 1):
                        self.assert_same("pow_real_interval", BinInterval(*x), BinInterval(*y), p)
                else:
                    for x in oracle.boxes(name, rng, p, 1):
                        self.assert_same(f"{name}_interval", BinInterval(*x), p)

    def test_angles_of_boxes(self) -> None:
        """Two sides of any size, at two scales, the boxes that reach the cut and those that hold 0 among them."""
        rng = random.Random(560)
        refused = 0
        for _ in range(25 * EXAMPLES):
            sides = []
            for _ in range(2):
                bits = rng.randrange(rng.choice((4, 70, 400)))
                size = rng.randrange(1, bits + 9)
                low = rng.getrandbits(size) * rng.choice((0, 1, 1, 1, -1, -1, -1))
                width = rng.choice((0, 0, 1, rng.getrandbits(size), rng.getrandbits(1 + size // 2)))
                sides.append(BinInterval(low, low + width, bits))
            p = rng.choice(PRECISIONS)
            self.assert_same("atan2_interval", *sides, p)
            with _backend.force_backend("rust"):
                refused += _outcome(trans.atan2_interval, *sides, p) == ("error", ValueError)
        self.assertTrue(EXAMPLES < refused < 20 * EXAMPLES, refused)

    def test_arguments_about_a_whole_number_of_limbs(self) -> None:
        """Their first limb has few bits, and a series must not take them for smaller ones."""
        rng = random.Random(555)
        for bits in (*range(1_400, 9_000, 400), 21_366, 33_900):
            for size in (-190, -127, -63, -62, 1, 63, 64, 129):
                n = rng.getrandbits(bits + 90) | 1 << bits + 89
                x = _point(rng.choice((n, -n)), bits + 90 - size)
                for name in ("atan_interval", "sin_cos_interval", "tan_interval"):
                    self.assert_same(name, x, bits)
                self.assert_same("atan2_interval", x, _point(n, x.bits - rng.randrange(-70, 70)), bits)
                self.assert_same("ln_interval", _point(n, x.bits), bits)
                if size < 2:
                    self.assert_same("exp_interval", x, bits)

    def test_rejected_arguments_raise_the_same_exception_type(self) -> None:
        one = _point(1, 0)
        for bits in (-1, -2**40):
            for name in CONSTANTS:
                self.assert_same(name, bits)
            for name in ("exp_interval", "ln_interval", "atan_interval", "sin_cos_interval", "tan_interval"):
                self.assert_same(name, one, bits)
            self.assert_same("atan2_interval", one, one, bits)
            self.assert_same("atan2_interval", _point(0, 0), _point(0, 3), bits)
        for x in (BinInterval(0, 1, 0), BinInterval(-5, -1, 3), BinInterval(-1, 1, 10)):
            self.assert_same("ln_interval", x, 64)
            self.assert_same("pow_real_interval", x, one, 64)
        # Intervals that hold a pole of the tangent.
        for x in (BinInterval(1, 2, 0), BinInterval(-2, 2, 0), BinInterval(0, 2**200, 0), BinInterval(-12, -10, 1)):
            for bits in (0, 64):
                self.assert_same("tan_interval", x, bits)
        # pow_real checks x before the precision.
        for bits in (-1, -32, -33, -100):
            self.assert_same("pow_real_interval", one, one, bits)
            self.assert_same("pow_real_interval", BinInterval(0, 1, 0), one, bits)

    def test_wide_intervals_take_the_value_at_each_end(self) -> None:
        """Intervals on which the reductions of 4.2.0 could not progress (#504)."""
        n = self.native
        for x, bits in (
            (BinInterval(-1, 1, 0), 32),
            (BinInterval(-2, 2, 0), 64),
            (BinInterval(-3, 1, 1), 64),
            (BinInterval(-(2**80), 2**80, 0), 64),
        ):
            self.assert_same("atan_interval", x, bits)
            low, high = n.atan_interval((x.lo, x.lo, x.bits), bits), n.atan_interval((x.hi, x.hi, x.bits), bits)
            self.assertEqual(n.atan_interval((x.lo, x.hi, x.bits), bits), (low[0], high[1], bits))
        for bits in (32, 200):
            self.assert_same("ln_interval", BinInterval(1, 2**200, 0), bits)

    def test_native_size_limit(self) -> None:
        """Precisions above the native limit are refused at once, before any series."""
        n = self.native
        for call in (
            lambda: n.pi_interval(2**40),
            lambda: n.e_interval(2**40),
            lambda: n.ln2_interval(2**40),
            lambda: n.exp_interval((1, 1, 0), 2**40),
            lambda: n.ln_interval((3, 3, 0), 2**40),
            lambda: n.atan_interval((1, 1, 0), 2**40),
            lambda: n.atan2_interval((1, 1, 0), (1, 1, 0), 2**40),
            lambda: n.sin_cos_interval((1, 1, 0), 2**40),
            lambda: n.tan_interval((1, 1, 0), 2**40),
            lambda: n.pow_real_interval((2, 2, 0), (1, 1, 1), 2**40),
        ):
            with self.assertRaises(MemoryError):
                call()
        with self.assertRaises(OverflowError):
            n.pi_interval(2**64)

    # -- properties ----------------------------------------------------------------

    if HAS_HYPOTHESIS:

        @staticmethod
        def _interval(draw: Any) -> BinInterval:
            bits = draw(st.sampled_from([0, 1, 5, 30, 64, 65, 120, 300]))
            mag = draw(st.sampled_from([0, 2, 8, 30, 100]))
            lo = draw(st.integers(-(1 << (bits + mag)), 1 << (bits + mag)))
            wide = draw(st.integers(0, mag))
            width = draw(st.one_of(st.integers(0, 3), st.integers(0, 1 << (bits + wide))))
            return BinInterval(lo, lo + width, bits)

        @settings(max_examples=150, deadline=None)
        @given(data=st.data())
        def test_functions_property(self, data: Any) -> None:
            x = self._interval(data.draw)
            bits = data.draw(st.one_of(st.integers(0, 140), st.sampled_from([255, 256, 600])))
            self.check_function(x, bits)

        @settings(max_examples=60, deadline=None)
        @given(st.integers(0, 3000))
        def test_constants_property(self, bits: int) -> None:
            for name in CONSTANTS:
                self.assert_same(name, bits)

        @settings(max_examples=80, deadline=None)
        @given(data=st.data())
        def test_real_powers_property(self, data: Any) -> None:
            bits = data.draw(st.integers(0, 300))
            x_bits = data.draw(st.integers(0, 80))
            x_lo = data.draw(st.integers(1, 1 << (x_bits + 20)))
            x = BinInterval(x_lo, x_lo + data.draw(st.integers(0, 4)), x_bits)
            y_bits = data.draw(st.integers(0, 40))
            y_lo = data.draw(st.integers(-(5 << y_bits), 5 << y_bits))
            y = BinInterval(y_lo, y_lo + data.draw(st.integers(0, 2)), y_bits)
            self.assert_same("pow_real_interval", x, y, bits)


if __name__ == "__main__":
    unittest.main()
