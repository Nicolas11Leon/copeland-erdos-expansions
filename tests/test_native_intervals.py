"""Differential tests: the interval kernels of ``ceexp-core`` against the Python reference.

Contract version 2 adds Rust twins of ``ceexp.compute.interval_ops`` (dyadic intervals,
passed as ``(lo, hi, bits)`` tuples) and of ``ceexp.intervals.ExactInterval`` (exact
rational intervals, passed as ``(lo_num, lo_den, hi_num, hi_den)``; rationals as
``(num, den)``). These tests call the native functions directly, on any argument, and
compare each with its Python twin run under ``force_stdlib()``: the same values, and
the same exception type for every rejected argument. How ``ceexp`` forwards to them is
tested in ``tests/test_native_dispatch.py``. The module is skipped when ``ceexp-core``
is not installed.
"""

from __future__ import annotations

import hashlib
import operator
import unittest
from collections.abc import Callable
from fractions import Fraction
from typing import Any

from ceexp import _backend
from ceexp.compute import interval_ops as io
from ceexp.intervals import ExactInterval

try:
    from hypothesis import given, settings, strategies as st

    HAS_HYPOTHESIS = True
except ImportError:  # pragma: no cover - optional dev dependency
    HAS_HYPOTHESIS = False

# Integers around the word boundaries of both implementations, both signs.
EDGE_INTS = sorted(
    {s * v for s in (-1, 1) for v in (0, 1, 2, 3, 255, 256, 257, 2**31, 2**32 - 1, 2**62)}
    | {s * (2**k + d) for s in (-1, 1) for k in (63, 64, 65, 127, 128, 300) for d in (-1, 0, 1)}
)
EDGE_BITS = (0, 1, 2, 7, 31, 32, 63, 64, 65, 200)


def _to_native(value: Any) -> Any:
    """The tuple form of a reference argument (other values pass unchanged)."""
    if isinstance(value, io.BinInterval):
        return (value.lo, value.hi, value.bits)
    if isinstance(value, ExactInterval):
        return (value.lo.numerator, value.lo.denominator, value.hi.numerator, value.hi.denominator)
    if isinstance(value, Fraction):
        return (value.numerator, value.denominator)
    return value


def _outcome(fn: Callable[..., Any], *args: Any) -> tuple[str, Any]:
    """``("ok", value in tuple form)`` or ``("error", exception type)``."""
    try:
        return ("ok", _to_native(fn(*args)))
    except Exception as exc:  # the exception type is what is compared
        return ("error", type(exc))


def _brief(value: Any) -> str:
    """A short description for failure messages (huge ints cannot even be printed)."""
    if isinstance(value, int) and not isinstance(value, bool) and value.bit_length() > 256:
        return f"<int of {value.bit_length()} bits>"
    if isinstance(value, (io.BinInterval, ExactInterval, Fraction)):
        return f"{type(value).__name__}{_brief(_to_native(value))}"
    if isinstance(value, tuple):
        return "(" + ", ".join(_brief(v) for v in value) + ")"
    if isinstance(value, str) and len(value) > 60:
        return f"{value[:30]!r}...<{len(value)} chars>"
    return repr(value)


def _same_types(a: Any, b: Any) -> bool:
    if type(a) is not type(b):
        return False
    if isinstance(a, tuple):
        return len(a) == len(b) and all(_same_types(x, y) for x, y in zip(a, b))
    return True


# Reference twins of the native functions: (native name, reference callable).
EXACT_TWINS: dict[str, Callable[..., Any]] = {
    "exact_width": lambda a: a.width,
    "exact_midpoint": lambda a: a.midpoint,
    "exact_contains": lambda a, x: a.contains(x),
    "exact_contains_interval": lambda a, b: a.contains(b),
    "exact_overlaps": lambda a, b: a.overlaps(b),
    "exact_intersect": lambda a, b: a.intersect(b),
    "exact_hull": lambda a, b: a.hull(b),
    "exact_shift": lambda a, d: a.shift(d),
    "exact_reciprocal": lambda a: a.reciprocal(),
    "exact_neg": operator.neg,
    "exact_abs": operator.abs,
    "exact_add": operator.add,
    "exact_sub": operator.sub,
    "exact_mul": operator.mul,
    "exact_div": operator.truediv,
    "exact_pow": operator.pow,
    "exact_from_decimal_digits": ExactInterval.from_decimal_digits,
}


@unittest.skipUnless(_backend.HAS_RUST, "ceexp-core is not installed")
class TestNativeIntervals(unittest.TestCase):
    native: Any

    @classmethod
    def setUpClass(cls) -> None:
        with _backend.force_backend("rust"):
            cls.native = _backend.native()

    def assert_same(self, name: str, *args: Any, reference: Callable[..., Any] | None = None) -> None:
        """Native ``name`` on the tuple form of ``args`` against its Python twin."""
        twin = reference if reference is not None else getattr(io, name)
        with _backend.force_stdlib():
            expected = _outcome(twin, *args)
        got = _outcome(getattr(self.native, name), *map(_to_native, args))
        if got != expected or not _same_types(got, expected):
            self.fail(f"{name}{_brief(args)}: native {_brief(got)}, reference {_brief(expected)}")

    def assert_exact_same(self, name: str, *args: Any) -> None:
        self.assert_same(name, *args, reference=EXACT_TWINS[name])

    # -- contract ------------------------------------------------------------------

    def test_contract_lists_every_interval_function(self) -> None:
        self.assertEqual(self.native.CONTRACT_VERSION, _backend.NATIVE_CONTRACT)
        self.assertEqual(self.native.MAX_BITS, 2**32)
        # iv_to_decimal_enclosure (4.2.0, #425) has a Rust kernel in ceexp_core that contract 13
        # does not bridge: it stays in Python.
        python_only = {"BinInterval", "iv_to_decimal_enclosure"}
        for name in io.__all__:
            if name not in python_only:
                self.assertTrue(callable(getattr(self.native, name)), name)
        self.assertFalse(hasattr(self.native, "iv_to_decimal_enclosure"))
        for name in EXACT_TWINS:
            self.assertTrue(callable(getattr(self.native, name)), name)

    # -- integer helpers -----------------------------------------------------------

    def test_shifts_and_divisions_on_edge_values(self) -> None:
        for n in EDGE_INTS:
            for shift in (0, 1, 7, 8, 31, 32, 63, 64, 65, 200, 10**6):
                self.assert_same("rshift_floor", n, shift)
                self.assert_same("rshift_ceil", n, shift)
            for d in EDGE_INTS:
                self.assert_same("div_floor", n, d)
                self.assert_same("div_ceil", n, d)

    def test_integer_roots(self) -> None:
        for n in range(0, 1_200):
            for k in range(1, 7):
                self.assert_same("iroot_floor", n, k)
                self.assert_same("iroot_ceil", n, k)
        # Composite degrees exercise the native reduction by small prime factors.
        degrees = (2, 3, 4, 5, 6, 7, 9, 12, 25, 33, 35, 49, 64, 210, 211, 1_000, 5_000)
        for n in (10**300, 10**300 + 1, 2**1_000 - 1, 2**1_000, 3**600 + 7, 7**401):
            for k in degrees:
                self.assert_same("iroot_floor", n, k)
                self.assert_same("iroot_ceil", n, k)
        for k in (2, 3, 4):
            for r in (2**64 - 1, 2**64, 3**100):
                for n in (r**k - 1, r**k, r**k + 1):
                    self.assert_same("iroot_floor", n, k)
                    self.assert_same("iroot_ceil", n, k)

    # -- dyadic intervals ----------------------------------------------------------

    def _edge_intervals(self) -> list[io.BinInterval]:
        pairs = [(0, 0), (0, 1), (-1, 0), (-1, 1), (3, 3), (-5, -2), (2, 9), (-7, 4)]
        pairs += [(-(2**70) - 3, 2**65), (2**64 - 1, 2**64 + 1), (-(2**130), -(2**129) + 1)]
        return [io.BinInterval(lo, hi, bits) for lo, hi in pairs for bits in (0, 1, 7, 64, 65)]

    def test_construction_and_unary_operations(self) -> None:
        for n in EDGE_INTS:
            for bits in EDGE_BITS:
                self.assert_same("iv_from_int", n, bits)
        for num in (-7, -1, 0, 1, 2, 22, 355, 2**70 + 1, -(3**50)):
            for den in (-113, -3, -1, 1, 3, 7, 113, 2**65 - 1):
                for bits in (0, 1, 10, 64, 100):
                    self.assert_same("iv_from_rational", num, den, bits)
        for iv in self._edge_intervals():
            self.assert_same("iv_neg", iv)
            self.assert_same("iv_abs", iv)
            for bits in (0, 1, 7, 64, 65, 130):
                self.assert_same("iv_rescale", iv, bits)

    def test_binary_operations(self) -> None:
        intervals = self._edge_intervals()[::3]
        for a in intervals:
            for b in intervals:
                for bits in (0, 7, 65, 130):
                    self.assert_same("iv_add", a, b, bits)
                    self.assert_same("iv_sub", a, b, bits)
                    self.assert_same("iv_mul", a, b, bits)
                    self.assert_same("iv_div", a, b, bits)
            for d in (1, 2, 3, 10, 2**64 + 13):
                self.assert_same("iv_div_pos_int", a, d)

    def test_roots_and_powers(self) -> None:
        for iv in self._edge_intervals():
            for bits in (0, 3, 64, 130):
                self.assert_same("iv_sqrt", iv, bits)
                for n in (1, 2, 3, 4, 5, 7):
                    self.assert_same("iv_nth_root", iv, n, bits)
                for exp in (-3, -2, -1, 0, 1, 2, 3, 4, 7, 16):
                    self.assert_same("iv_pow_int", iv, exp, bits)

    def test_decimal_conversions(self) -> None:
        for iv in self._edge_intervals():
            for digits in (0, 1, 3, 20, 45):
                self.assert_same("iv_to_decimal_bounds", iv, digits)
                for rounding in ("truncate", "floor", "ceil", "nearest"):
                    self.assert_same("iv_to_decimal_rounded", iv, digits, rounding)
        # Half-way ties of "nearest", on both sides of zero.
        for lo in (-7, -5, -3, -1, 1, 3, 5, 7):
            self.assert_same("iv_to_decimal_rounded", io.BinInterval(lo, lo, 1), 0, "nearest")

    def test_million_digit_enclosure_has_identical_digest(self) -> None:
        digits = 1_000_000
        bits = digits * 3_322 // 1_000 + 64

        def chain(sqrt: Any, div: Any, mul: Any, from_int: Any, to_decimal: Any) -> Any:
            root = sqrt(from_int(2, 0), bits)
            third = div(from_int(1, 0), from_int(3, 0), bits)
            return to_decimal(mul(root, third, bits), digits)

        n = self.native
        fast = chain(n.iv_sqrt, n.iv_div, n.iv_mul, n.iv_from_int, n.iv_to_decimal_bounds)
        with _backend.force_stdlib():
            reference = chain(io.iv_sqrt, io.iv_div, io.iv_mul, io.iv_from_int, io.iv_to_decimal_bounds)
        self.assertTrue(reference[2])
        self.assertEqual(fast[2], reference[2])
        self.assertEqual(
            [hashlib.sha256(s.encode("ascii")).hexdigest() for s in fast[:2]],
            [hashlib.sha256(s.encode("ascii")).hexdigest() for s in reference[:2]],
        )

    # -- exact rational intervals --------------------------------------------------

    def _exact_intervals(self) -> list[ExactInterval]:
        f = Fraction
        bounds = [
            (f(0), f(0)),
            (f(0), f(1)),
            (f(-1, 2), f(3, 4)),
            (f(1, 3), f(2)),
            (f(-5, 7), f(-1, 9)),
            (f(-3), f(-3)),
            (f(2**70 + 1, 3**40), f(2**71, 3**40 - 2)),
            (f(-(10**30), 7), f(1, 10**25)),
        ]
        return [ExactInterval(lo, hi) for lo, hi in bounds]

    def test_exact_interval_operations(self) -> None:
        intervals = self._exact_intervals()
        points = [Fraction(0), Fraction(1, 3), Fraction(-5, 7), Fraction(2**70 + 1, 3**40), Fraction(-1, 2)]
        for a in intervals:
            for name in ("exact_width", "exact_midpoint", "exact_reciprocal", "exact_neg", "exact_abs"):
                self.assert_exact_same(name, a)
            for x in points:
                self.assert_exact_same("exact_contains", a, x)
                self.assert_exact_same("exact_shift", a, x)
            for exponent in (-4, -3, -1, 0, 1, 2, 3, 6):
                self.assert_exact_same("exact_pow", a, exponent)
            for b in intervals:
                for name in (
                    "exact_contains_interval",
                    "exact_overlaps",
                    "exact_intersect",
                    "exact_hull",
                    "exact_add",
                    "exact_sub",
                    "exact_mul",
                    "exact_div",
                ):
                    self.assert_exact_same(name, a, b)

    def test_exact_from_decimal_digits(self) -> None:
        for digits in ("", "0", "5", "125", "000", "1" * 50, "9" * 4_096, "31" * 2_500, "12a", "-1", "+1", " 1", "١٢"):
            self.assert_exact_same("exact_from_decimal_digits", digits)

    # -- rejected arguments --------------------------------------------------------

    def test_rejected_arguments_raise_the_same_exception_type(self) -> None:
        pos = io.BinInterval(3, 5, 2)
        neg = io.BinInterval(-5, -3, 2)
        mixed = io.BinInterval(-1, 1, 0)
        cases: list[tuple[str, tuple[Any, ...]]] = [
            ("rshift_floor", (5, -1)),
            ("rshift_ceil", (-5, -1)),
            ("div_floor", (5, 0)),
            ("div_ceil", (-5, 0)),
            ("iroot_floor", (-1, 2)),
            ("iroot_floor", (4, 0)),
            ("iroot_floor", (-1, 0)),
            ("iroot_ceil", (-1, 2)),
            ("iroot_ceil", (4, -3)),
            ("iv_from_int", (3, -1)),
            ("iv_from_int", (0, -1)),
            ("iv_from_rational", (1, 0, 4)),
            ("iv_from_rational", (1, 0, -4)),
            ("iv_from_rational", (1, 3, -4)),
            ("iv_rescale", (pos, -1)),
            ("iv_add", (pos, neg, -1)),
            ("iv_sub", (pos, neg, -1)),
            ("iv_mul", (pos, neg, -3)),
            ("iv_div", (pos, mixed, 5)),
            ("iv_div", (pos, mixed, -5)),
            ("iv_div", (pos, neg, -5)),
            ("iv_div_pos_int", (pos, 0)),
            ("iv_div_pos_int", (pos, -3)),
            ("iv_sqrt", (neg, 5)),
            ("iv_sqrt", (pos, -5)),
            ("iv_nth_root", (pos, 0, 5)),
            ("iv_nth_root", (neg, 4, 5)),
            ("iv_nth_root", (pos, 3, -5)),
            ("iv_nth_root", (pos, 1, -5)),
            ("iv_pow_int", (mixed, -2, 10)),
            ("iv_pow_int", (pos, 0, -1)),
            ("iv_pow_int", (pos, 3, -1)),
            ("iv_pow_int", (pos, -2, -20)),
            ("iv_to_decimal_bounds", (pos, -1)),
            ("iv_to_decimal_rounded", (pos, -1, "floor")),
            ("iv_to_decimal_rounded", (pos, 3, "up")),
            ("iv_to_decimal_rounded", (pos, 3, 5)),
            ("iv_to_decimal_rounded", (pos, -1, "up")),
        ]
        for name, args in cases:
            with self.subTest(name=name, args=args):
                with _backend.force_stdlib():
                    expected = _outcome(getattr(io, name), *args)
                self.assertEqual(expected[0], "error", f"the reference accepts {name}{args}")
                self.assert_same(name, *args)

    def test_invalid_tuples_are_rejected_like_invalid_objects(self) -> None:
        n = self.native
        with self.assertRaises(ValueError):
            io.BinInterval(2, 1, 0)
        with self.assertRaises(ValueError):
            n.iv_neg((2, 1, 0))
        with self.assertRaises(ValueError):
            io.BinInterval(1, 2, -1)
        with self.assertRaises(ValueError):
            n.iv_neg((1, 2, -1))
        with self.assertRaises(ZeroDivisionError):
            Fraction(1, 0)
        with self.assertRaises(ZeroDivisionError):
            n.exact_neg((1, 0, 1, 1))
        with self.assertRaises(ValueError):
            ExactInterval(Fraction(1), Fraction(0))
        with self.assertRaises(ValueError):
            n.exact_neg((1, 1, 0, 1))
        with self.assertRaises(TypeError):
            ExactInterval.from_decimal_digits(5)  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            n.exact_from_decimal_digits(5)
        with self.assertRaises(TypeError):
            n.iv_neg((1.5, 2, 0))
        # Unnormalized input fractions come back normalized, as Fraction does.
        self.assertEqual(n.exact_neg((2, 4, -6, -4)), (-3, 2, -1, 2))

    def test_native_size_limit(self) -> None:
        """Documented domain limits of the native side, which Python does not share."""
        n = self.native
        with self.assertRaises(MemoryError):
            n.iv_from_int(1, 2**32)
        with self.assertRaises(MemoryError):
            n.iv_to_decimal_bounds((1, 1, 0), 2**31)
        with self.assertRaises(OverflowError):
            n.iv_from_int(1, 2**64)
        self.assertEqual(n.iv_from_int(0, 2**62), (0, 0, 2**62))
        self.assertEqual(n.rshift_floor(-(2**100), 2**62), -1)

    # -- properties ----------------------------------------------------------------

    if HAS_HYPOTHESIS:
        _ints = st.one_of(st.integers(-1_000, 1_000), st.integers(-(2**400), 2**400))
        _bits = st.integers(0, 260)

        @staticmethod
        def _interval(draw: Any) -> io.BinInterval:
            a = draw(TestNativeIntervals._ints)
            b = draw(TestNativeIntervals._ints)
            return io.BinInterval(min(a, b), max(a, b), draw(TestNativeIntervals._bits))

        @settings(max_examples=250, deadline=None)
        @given(data=st.data())
        def test_binary_operations_property(self, data: Any) -> None:
            a = self._interval(data.draw)
            b = self._interval(data.draw)
            bits = data.draw(self._bits)
            for name in ("iv_add", "iv_sub", "iv_mul", "iv_div"):
                self.assert_same(name, a, b, bits)
            self.assert_same("iv_div_pos_int", a, data.draw(st.integers(1, 2**80)))

        @settings(max_examples=250, deadline=None)
        @given(data=st.data())
        def test_roots_powers_and_decimals_property(self, data: Any) -> None:
            a = self._interval(data.draw)
            bits = data.draw(self._bits)
            self.assert_same("iv_rescale", a, bits)
            self.assert_same("iv_sqrt", a, bits)
            self.assert_same("iv_nth_root", a, data.draw(st.integers(1, 12)), bits)
            self.assert_same("iv_pow_int", a, data.draw(st.integers(-6, 12)), bits)
            digits = data.draw(st.integers(0, 60))
            self.assert_same("iv_to_decimal_bounds", a, digits)
            rounding = data.draw(st.sampled_from(["truncate", "floor", "ceil", "nearest"]))
            self.assert_same("iv_to_decimal_rounded", a, digits, rounding)

        @settings(max_examples=250, deadline=None)
        @given(n=_ints, m=_ints, shift=st.integers(-2, 600), k=st.integers(0, 40))
        def test_integer_helpers_property(self, n: int, m: int, shift: int, k: int) -> None:
            self.assert_same("rshift_floor", n, shift)
            self.assert_same("rshift_ceil", n, shift)
            self.assert_same("div_floor", n, m)
            self.assert_same("div_ceil", n, m)
            self.assert_same("iroot_floor", abs(n), k)
            self.assert_same("iroot_ceil", abs(n), k)
            self.assert_same("iv_from_rational", n, m, shift)

        @settings(max_examples=150, deadline=None)
        @given(data=st.data())
        def test_operation_chains_property(self, data: Any) -> None:
            """Random chains of operations, run in lockstep on both sides."""
            ops = data.draw(
                st.lists(
                    st.sampled_from(["add", "sub", "mul", "div", "sqrt", "cbrt", "pow", "rescale", "abs", "neg"]),
                    max_size=10,
                )
            )
            ref = self._interval(data.draw)
            fast = _to_native(ref)
            n = self.native
            for op in ops:
                other = self._interval(data.draw)
                bits = data.draw(st.integers(0, 200))
                calls: dict[str, tuple[Callable[..., Any], Callable[..., Any], tuple[Any, ...]]] = {
                    "add": (io.iv_add, n.iv_add, (other, bits)),
                    "sub": (io.iv_sub, n.iv_sub, (other, bits)),
                    "mul": (io.iv_mul, n.iv_mul, (other, bits)),
                    "div": (io.iv_div, n.iv_div, (other, bits)),
                    "sqrt": (io.iv_sqrt, n.iv_sqrt, (bits,)),
                    "cbrt": (lambda a, b: io.iv_nth_root(a, 3, b), lambda a, b: n.iv_nth_root(a, 3, b), (bits,)),
                    "pow": (lambda a, b: io.iv_pow_int(a, 3, b), lambda a, b: n.iv_pow_int(a, 3, b), (bits,)),
                    "rescale": (io.iv_rescale, n.iv_rescale, (bits,)),
                    "abs": (io.iv_abs, n.iv_abs, ()),
                    "neg": (io.iv_neg, n.iv_neg, ()),
                }
                py_fn, rs_fn, extra = calls[op]
                with _backend.force_stdlib():
                    expected = _outcome(py_fn, ref, *extra)
                got = _outcome(rs_fn, fast, *map(_to_native, extra))
                if got != expected:
                    self.fail(f"{op} on {_brief(ref)}: native {_brief(got)}, reference {_brief(expected)}")
                if expected[0] == "error":
                    return
                ref = io.BinInterval(*expected[1])
                fast = got[1]
                # Keep sizes bounded: Python is the slow side of the comparison.
                if max(abs(ref.lo), abs(ref.hi)).bit_length() > 4_000:
                    return

        @settings(max_examples=250, deadline=None)
        @given(data=st.data())
        def test_exact_intervals_property(self, data: Any) -> None:
            fractions_ = st.fractions(min_value=-(2**90), max_value=2**90, max_denominator=2**90)

            def interval() -> ExactInterval:
                p = data.draw(fractions_)
                q = data.draw(fractions_)
                return ExactInterval(min(p, q), max(p, q))

            a, b = interval(), interval()
            for name in ("exact_width", "exact_midpoint", "exact_reciprocal", "exact_neg", "exact_abs"):
                self.assert_exact_same(name, a)
            for name in (
                "exact_contains_interval",
                "exact_overlaps",
                "exact_intersect",
                "exact_hull",
                "exact_add",
                "exact_sub",
                "exact_mul",
                "exact_div",
            ):
                self.assert_exact_same(name, a, b)
            x = data.draw(fractions_)
            self.assert_exact_same("exact_contains", a, x)
            self.assert_exact_same("exact_shift", a, x)
            self.assert_exact_same("exact_pow", a, data.draw(st.integers(-5, 8)))

        @settings(max_examples=100, deadline=None)
        @given(digits=st.text(alphabet="0123456789", max_size=300) | st.text(max_size=8))
        def test_exact_from_decimal_digits_property(self, digits: str) -> None:
            self.assert_exact_same("exact_from_decimal_digits", digits)


if __name__ == "__main__":
    unittest.main()
