"""Differential tests: the transcendental kernels of ``ceexp-core`` against the Python reference.

Contract version 4 adds Rust twins of ``ceexp.compute.constants`` (``pi_interval``,
``e_interval``, ``ln2_interval``, ``exp_interval``) and of
``ceexp.compute.transcendentals`` (``ln_interval``, ``atan_interval``,
``sin_cos_interval``, ``pow_real_interval``), with intervals passed as
``(lo, hi, bits)`` tuples. These tests call the native functions directly and compare
each with its Python twin run under ``force_stdlib()``: the same enclosures, bit for
bit, and the same exception type for every rejected argument. How ``ceexp`` forwards to
them is tested in ``tests/test_native_dispatch.py``. The module is skipped when
``ceexp-core`` is not installed.

Some wide intervals keep the Python code busy for ever. Its range reductions loop
without end on two kinds: ``ln`` when the reduced argument's lower end rounds to 0,
and ``atan`` when ``1 + u^2`` reaches down to 0; the kernels refuse both (see
``test_reductions_that_python_never_finishes_are_refused``). And ``exp`` and
``sin_cos`` halve a wide argument and then square or double it back once per halving,
so their numbers grow doubly exponentially with the width (for ``exp`` also with
``|x|``, whose reduction by ``k ln 2`` leaves a wide remainder); the kernels refuse
them once a number passes the size limit. The inputs here avoid all of these.
"""

from __future__ import annotations

import unittest
from collections.abc import Callable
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

TWINS: dict[str, Callable[..., Any]] = {
    "pi_interval": const.pi_interval,
    "e_interval": const.e_interval,
    "ln2_interval": const.ln2_interval,
    "exp_interval": const.exp_interval,
    "ln_interval": trans.ln_interval,
    "atan_interval": trans.atan_interval,
    "sin_cos_interval": trans.sin_cos_interval,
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
    ]


def _ln_safe(x: BinInterval, bits: int) -> bool:
    """Whether Python's ln reduction ends: the reduced lower end stays above 0."""
    return x.lo <= 0 or x.hi < x.lo << (bits + 30)


def _atan_safe(x: BinInterval) -> bool:
    """Whether Python's atan reduction ends: no straddling interval reaching 1/2."""
    return x.lo >= 0 or x.hi <= 0 or max(-x.lo, x.hi) < 1 << max(0, x.bits - 1)


def _narrow(x: BinInterval) -> bool:
    """Whether the width of ``x`` is below 2**12, which keeps the halvings few."""
    return x.hi - x.lo < 1 << (x.bits + 12)


def _exp_safe(x: BinInterval) -> bool:
    """Whether exp(x) stays moderate: x narrow and |x| below 2**12.

    Python reduces x by k ln 2 with ln 2 at a precision that ignores |x|, so a huge |x|
    leaves a wide remainder, which exp then squares back once per halving.
    """
    return _narrow(x) and max(-x.lo, x.hi) < 1 << (x.bits + 12)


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
        if _exp_safe(x):
            self.assert_same("exp_interval", x, bits)
        if _ln_safe(x, bits):
            self.assert_same("ln_interval", x, bits)
            y = _near(3, 2, x.bits + 1)
            if x.lo > 0 and x.hi < 1 << (x.bits + 200):
                self.assert_same("pow_real_interval", x, y, bits)
        if _atan_safe(x):
            self.assert_same("atan_interval", x, bits)
        if _narrow(x):
            self.assert_same("sin_cos_interval", x, bits)

    # -- contract ------------------------------------------------------------------

    def test_contract_lists_every_function(self) -> None:
        self.assertEqual(self.native.CONTRACT_VERSION, _backend.NATIVE_CONTRACT)
        self.assertGreaterEqual(_backend.NATIVE_CONTRACT, 4)
        for name in TWINS:
            self.assertTrue(callable(getattr(self.native, name)), name)

    # -- constants -----------------------------------------------------------------

    def test_constants_at_every_small_precision(self) -> None:
        for bits in [*range(0, 260), 511, 512, 1023, 1024, 2047, 4096, 10_000]:
            for name in ("pi_interval", "e_interval", "ln2_interval"):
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

    def test_wrappers_compose_the_native_kernels(self) -> None:
        # sin, cos and tan are thin wrappers over sin_cos_interval, in Python.
        x = _near(5, 7, 300)
        with _backend.force_stdlib():
            expected = (trans.sin_interval(x, 250), trans.cos_interval(x, 250), trans.tan_interval(x, 250))
        with _backend.force_backend("rust"):
            got = (trans.sin_interval(x, 250), trans.cos_interval(x, 250), trans.tan_interval(x, 250))
        self.assertEqual(got, expected)

    def test_rejected_arguments_raise_the_same_exception_type(self) -> None:
        one = _point(1, 0)
        for bits in (-1, -2**40):
            for name in ("pi_interval", "e_interval", "ln2_interval"):
                self.assert_same(name, bits)
            for name in ("exp_interval", "ln_interval", "atan_interval", "sin_cos_interval"):
                self.assert_same(name, one, bits)
        for x in (BinInterval(0, 1, 0), BinInterval(-5, -1, 3), BinInterval(-1, 1, 10)):
            self.assert_same("ln_interval", x, 64)
            self.assert_same("pow_real_interval", x, one, 64)
        # pow_real checks x before the precision; ln and exp then check the precision.
        for bits in (-1, -32, -33, -100):
            self.assert_same("pow_real_interval", one, one, bits)
            self.assert_same("pow_real_interval", BinInterval(0, 1, 0), one, bits)

    def test_reductions_that_cannot_progress_take_the_value_at_each_end(self) -> None:
        """Where the reductions cannot progress, both take the value at each end (#504).

        4.2.0's Python looped for ever on these, or raised, and the kernels refused them."""
        n = self.native
        for x, bits in (
            (BinInterval(-1, 1, 0), 32),  # 1 + u^2 reaches down to 0 and u stays [-1, 1]
            (BinInterval(-2, 2, 0), 64),  # past -1, 1 + u^2 has a negative lower end
            (BinInterval(-(2**80), 2**80, 0), 64),
        ):
            self.assert_same("atan_interval", x, bits)
            low, high = n.atan_interval((x.lo, x.lo, x.bits), bits), n.atan_interval((x.hi, x.hi, x.bits), bits)
            self.assertEqual(n.atan_interval((x.lo, x.hi, x.bits), bits), (low[0], high[1], bits))
        # [-3/2, 1/2]: 1 + u^2 stays positive and the reduction ends, as in 4.2.0, wider than the hull.
        self.assert_same("atan_interval", BinInterval(-3, 1, 1), 64)
        # m.lo rounds to 0 at 32 bits and its square roots stay 0.
        self.assert_same("ln_interval", BinInterval(1, 2**200, 0), 32)
        # The same ln converges once the precision keeps the lower end.
        self.assert_same("ln_interval", BinInterval(1, 2**200, 0), 200)

    def test_native_size_limit(self) -> None:
        """Precisions above the native limit are refused at once, before any series."""
        n = self.native
        for call in (
            lambda: n.pi_interval(2**40),
            lambda: n.e_interval(2**40),
            lambda: n.ln2_interval(2**40),
            lambda: n.exp_interval((1, 1, 0), 2**40),
            lambda: n.ln_interval((1, 1, 0), 2**40),
            lambda: n.atan_interval((1, 1, 0), 2**40),
            lambda: n.sin_cos_interval((1, 1, 0), 2**40),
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
            for name in ("pi_interval", "e_interval", "ln2_interval"):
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
