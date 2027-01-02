"""How ``ceexp`` forwards to the Rust kernels of contract version 10, and parity.

``ceexp.compute.interval_ops`` forwards its multiplicative operations to ``ceexp-core``
above measured operand sizes; ``ceexp.compute.decimal_predict`` forwards every
cylinder and prediction, and ``ceexp.compute.constants`` and
``ceexp.compute.transcendentals`` forward every constant and transcendental function
at every precision. ``ceexp.expansions`` forwards its certified Engel, Pierce, Lüroth,
continued-fraction and greedy Egyptian kernels, and ``ceexp.oppenheim`` its two loops
for the schemes built from 1, a, a - 1 and a + 1; with ``gmpy2`` installed, the
``auto`` backend keeps ``gmpy2`` above measured sizes. Contract version 6 adds the
residues of ``ceexp.residue``, the root chains of ``ceexp.experimental.rootchains``, the
Laurent-series loops of ``ceexp.laurent`` and the polynomial kernels of
``ceexp.algebraic``; contract version 7 adds the Euler--Maclaurin attempts, the direct
path and the Bernoulli numbers of ``ceexp.zeta``, contract version 8 the streams of
``ceexp.generators`` (primes, k-almost primes, records of tau and tau_r) and its decimal
levels, contract version 9 the operators of ``ceexp.operators``, contract version 10
the modular thermometer and the radicals of ``ceexp.analyzers``, and contract version 13
the codecs of the body of a ``.ceexp`` v3 container. These tests check which
calls are forwarded, that every forwarded call returns what the pure-Python reference
returns and raises what it raises (type and message), and that ``NLPReal`` gives the
same digits with and without the Rust kernels. The reference always runs under
``force_stdlib()``.
"""

from __future__ import annotations

import functools
import hashlib
import inspect
import unittest
from collections.abc import Callable, Collection
from fractions import Fraction
from itertools import islice
from typing import Any
from unittest import mock

import ceexp
from ceexp import _backend
from ceexp import algebraic as al
from ceexp import certificate as ce
from ceexp import expansions as ex
from ceexp import laurent as la
from ceexp import operators as op
from ceexp import oppenheim as opp
from ceexp import residue as rs
from ceexp import zeta as zt
from ceexp.analyzers import modular_stats as ms
from ceexp.analyzers import pattern_finder as pf
from ceexp.compute import NLPReal, atan, cos, e, exp, ln, ln2, nth_root, pi, sin, sqrt, tan
from ceexp.compute import constants as const
from ceexp.compute import decimal_predict as dp
from ceexp.compute import interval_ops as io
from ceexp.compute import transcendentals as trans
from ceexp.constant import first_primes
from ceexp.engine import ExperimentMatrix
from ceexp.experimental import rootchains as rc
from ceexp.generators import _streams as gst
from ceexp.generators import composite as gc
from ceexp.generators import patterns as gpat
from ceexp.generators import primes as gpr
from ceexp.generators import rings as gr
from ceexp.operators import _batches as op_batches
from ceexp.operators import arithmetic as op_arith
from ceexp.operators import modular as op_mod
from ceexp.operators import positional as op_pos

try:
    from hypothesis import given, settings, strategies as st

    HAS_HYPOTHESIS = True
except ImportError:  # pragma: no cover - optional dev dependency
    HAS_HYPOTHESIS = False

RUST_ONLY = unittest.skipUnless(_backend.HAS_RUST, "ceexp-core is not installed")


def _outcome(fn: Callable[..., Any], *args: Any, **kwargs: Any) -> tuple[Any, ...]:
    """``("ok", value)`` or ``("error", exception type, message)``."""
    try:
        return ("ok", fn(*args, **kwargs))
    except Exception as exc:  # type and message are what is compared
        return ("error", type(exc), str(exc))


def _brief(value: Any) -> str:
    """A short description for failure messages (huge ints cannot even be printed)."""
    if isinstance(value, int) and not isinstance(value, bool) and value.bit_length() > 256:
        return f"<int of {value.bit_length()} bits>"
    if isinstance(value, io.BinInterval):
        return f"BinInterval({_brief(value.lo)}, {_brief(value.hi)}, {value.bits})"
    if isinstance(value, Fraction):
        return f"Fraction({_brief(value.numerator)}, {_brief(value.denominator)})"
    if isinstance(value, dp.DecimalPrediction):
        return (
            f"DecimalPrediction({_brief(value.guaranteed_decimal)}, "
            f"{value.certified_fractional_digits}, {value.next_digit_range})"
        )
    if isinstance(value, (tuple, list)):
        return "(" + ", ".join(_brief(v) for v in value) + ")"
    if isinstance(value, str) and len(value) > 60:
        return f"{value[:30]!r}...<{len(value)} chars>"
    if isinstance(value, type):
        return value.__name__
    return repr(value)


class _Recorder:
    """Wraps the native module and records every kernel call: ``name``, or ``name!``
    when the kernel raised."""

    def __init__(self, module: Any) -> None:
        self._module = module
        self.calls: list[str] = []

    def __getattr__(self, name: str) -> Any:
        target = getattr(self._module, name)
        if not callable(target):
            return target

        def call(*args: Any) -> Any:
            try:
                result = target(*args)
            except Exception:
                self.calls.append(f"{name}!")
                raise
            self.calls.append(name)
            return result

        return call


class _Refusing:
    """A native module whose every kernel raises ``MemoryError``. With ``module`` and
    ``names``, only the kernels in ``names`` raise; the others are those of ``module``."""

    def __init__(self, module: Any = None, names: Collection[str] | None = None) -> None:
        self._module = module
        self._names = names

    def __getattr__(self, name: str) -> Any:
        if self._names is not None and name not in self._names:
            return getattr(self._module, name)

        def refuse(*args: Any) -> Any:
            raise MemoryError("refused")

        return refuse


def _big(bits: int) -> int:
    """A deterministic odd integer of exactly ``bits`` bits."""
    return (1 << (bits - 1)) | ((1 << (bits - 1)) // 3) | 1


def _iv(bits: int, seed: int = 1) -> io.BinInterval:
    """A narrow positive interval around ``3/7 + seed`` with ``bits`` fractional bits."""
    lo = ((3 + 7 * seed) << bits) // 7
    return io.BinInterval(lo, lo + 5, bits)


# Forwarded functions: (kernel, builder of (function, *args) at a given size, threshold).
THRESHOLD_CASES: list[tuple[str, Callable[[int], tuple[Any, ...]], int]] = [
    ("iv_mul", lambda t: (io.iv_mul, _iv(t), _iv(t, 2), t), io._NATIVE_MIN_BITS_MUL),
    ("iv_div", lambda t: (io.iv_div, _iv(t), _iv(t, 2), t), io._NATIVE_MIN_BITS_DIV),
    ("iv_pow_int", lambda t: (io.iv_pow_int, _iv(t), -1, t), io._NATIVE_MIN_BITS_DIV),
    ("iv_sqrt", lambda t: (io.iv_sqrt, _iv(t), t), io._NATIVE_MIN_BITS_SQRT),
    ("iv_from_rational", lambda t: (io.iv_from_rational, 22, -7, t), io._NATIVE_MIN_BITS_RATIONAL),
    (
        "iv_to_decimal_bounds",
        lambda d: (io.iv_to_decimal_bounds, _iv(4000), d),
        io._NATIVE_MIN_DIGITS,
    ),
    (
        "iv_to_decimal_rounded",
        lambda d: (io.iv_to_decimal_rounded, _iv(4000), d, "nearest"),
        io._NATIVE_MIN_DIGITS,
    ),
    ("iroot_floor", lambda t: (io.iroot_floor, _big(t), 2), io._NATIVE_MIN_BITS_ISQRT),
    ("iroot_ceil", lambda t: (io.iroot_ceil, _big(t), 2), io._NATIVE_MIN_BITS_ISQRT),
]

# Constants, transcendental functions, integer powers but those of exponents -1, 0 and 1, and roots of
# degree 3 or more forward at every size: (kernel called, builder of (function, *args) at a given precision).
UNCONDITIONAL_CASES: list[tuple[str, Callable[[int], tuple[Any, ...]]]] = [
    ("iv_nth_root", lambda t: (io.iv_nth_root, _iv(t), 3, t)),
    ("iv_pow_int", lambda t: (io.iv_pow_int, _iv(t), 5, t)),
    ("iv_pow_int", lambda t: (io.iv_pow_int, _iv(t), -3, t)),
    ("iroot_floor", lambda t: (io.iroot_floor, _big(t + 1), 3)),
    ("iroot_ceil", lambda t: (io.iroot_ceil, _big(t + 1), 5)),
    ("pi_interval", lambda t: (const.pi_interval, t)),
    ("e_interval", lambda t: (const.e_interval, t)),
    ("ln2_interval", lambda t: (const.ln2_interval, t)),
    ("exp_interval", lambda t: (const.exp_interval, _iv(t + 8), t)),
    ("ln_interval", lambda t: (trans.ln_interval, _iv(t + 8), t)),
    ("atan_interval", lambda t: (trans.atan_interval, _iv(t + 8), t)),
    ("atan2_interval", lambda t: (trans.atan2_interval, _iv(t + 8), _iv(t + 8, 2), t)),
    ("sin_cos_interval", lambda t: (trans.sin_cos_interval, _iv(t + 8), t)),
    ("sin_cos_interval", lambda t: (trans.sin_interval, _iv(t + 8), t)),
    ("sin_cos_interval", lambda t: (trans.cos_interval, _iv(t + 8), t)),
    ("tan_interval", lambda t: (trans.tan_interval, _iv(t + 8), t)),
    ("pow_real_interval", lambda t: (trans.pow_real_interval, _iv(t + 8), _iv(t + 8, 2), t)),
]


class TestCallNative(unittest.TestCase):
    """``_backend.call_native`` and the fallback to Python, without ``ceexp-core``."""

    def test_returns_none_without_native_kernels(self) -> None:
        with _backend.force_stdlib():
            self.assertIsNone(_backend.call_native("iv_mul", (1, 1, 0), (1, 1, 0), 0))

    def test_swallows_only_argument_and_resource_errors(self) -> None:
        class Fake:
            def ok(self) -> int:
                return 7

            def bad(self, exc: BaseException) -> None:
                raise exc

        with mock.patch.object(_backend, "native", return_value=Fake()):
            self.assertEqual(_backend.call_native("ok"), 7)
            self.assertIsNone(_backend.call_native("missing"))
            for exc in (
                ValueError("v"),
                ZeroDivisionError("z"),
                OverflowError("o"),
                MemoryError("m"),
                TypeError("t"),
            ):
                self.assertIsNone(_backend.call_native("bad", exc))
            with self.assertRaises(RuntimeError):
                _backend.call_native("bad", RuntimeError("a bug must not be hidden"))

    def test_refused_kernels_fall_back_to_python(self) -> None:
        # Every forwarded call on a module that refuses everything returns the Python value.
        cases = [build(threshold + 1) for _, build, threshold in THRESHOLD_CASES]
        cases += [
            (dp.cylinder_from_engel, [2, 3, 3, 9]),
            (dp.cylinder_from_cf, [1, 2, 3]),
            (dp.predict_decimal_from_rational_interval, Fraction(1, 3), Fraction(1, 3)),
            (trans.tan_interval, _iv(300), 300),
            (trans.ln_interval, io.BinInterval(0, 1, 0), 64),
        ]
        cases += [build(200) for _, build in UNCONDITIONAL_CASES]
        for fn, *args in cases:
            with _backend.force_stdlib():
                expected = _outcome(fn, *args)
            with mock.patch.object(_backend, "native", return_value=_Refusing()):
                got = _outcome(fn, *args)
            self.assertEqual(got, expected, fn.__name__)

    def test_coprime_fraction_constructor(self) -> None:
        for num, den in [(0, 1), (-3, 7), (2**200 + 1, 2**61 - 1), (-(3**90), 2**150)]:
            q = dp._fraction(num, den)
            self.assertEqual((q.numerator, q.denominator), (num, den))
            self.assertEqual(q, Fraction(num, den))
            self.assertEqual(hash(q), hash(Fraction(num, den)))


class TestReferenceRoots(unittest.TestCase):
    """The Python reference returns the integer root for any degree."""

    def test_degree_at_least_the_bit_length(self) -> None:
        with _backend.force_stdlib():
            for n in (2, 3, 1000, 2**64 - 1, _big(300)):
                for k in (n.bit_length(), n.bit_length() + 1, 10**18, 2**80):
                    self.assertEqual(io.iroot_floor(n, k), 1)
                    self.assertEqual(io.iroot_ceil(n, k), 2)
            self.assertEqual(io.iroot_floor(1, 10**18), 1)
            self.assertEqual(io.iroot_floor(0, 2**80), 0)
            # Just below the bit length the Newton iteration still runs.
            self.assertEqual(io.iroot_floor(2**64, 64), 2)
            self.assertEqual(io.iroot_floor(2**64 - 1, 63), 2)


@RUST_ONLY
class DispatchCase(unittest.TestCase):
    def compare(self, fn: Callable[..., Any], *args: Any, **kwargs: Any) -> tuple[list[str], tuple[Any, ...]]:
        """Same outcome with and without the Rust kernels; the kernels called and the outcome."""
        with _backend.force_stdlib():
            expected = _outcome(fn, *args, **kwargs)
        with _backend.force_backend("rust"):
            recorder = _Recorder(_backend.native())
            with mock.patch.object(_backend, "native", return_value=recorder):
                got = _outcome(fn, *args, **kwargs)
        if got != expected:
            name = getattr(fn, "__name__", repr(fn))
            self.fail(f"{name}{_brief(args)}: rust {_brief(got)}, reference {_brief(expected)}")
        return recorder.calls, expected

    def check(self, fn: Callable[..., Any], *args: Any, **kwargs: Any) -> list[str]:
        """As ``compare``, and no kernel raises where Python succeeds; returns the kernels called."""
        calls, expected = self.compare(fn, *args, **kwargs)
        if expected[0] == "ok" and any(call.endswith("!") for call in calls):
            name = getattr(fn, "__name__", repr(fn))
            self.fail(f"{name}{_brief(args)}: a kernel raised where Python succeeds: {calls}")
        return calls


class TestDispatchPolicy(DispatchCase):
    def test_forwarding_starts_at_each_threshold(self) -> None:
        for kernel, build, threshold in THRESHOLD_CASES:
            fn, *args = build(threshold - 1)
            self.assertEqual(self.check(fn, *args), [], f"{kernel} below {threshold}")
            for size in (threshold, threshold + 1):
                fn, *args = build(size)
                self.assertEqual(self.check(fn, *args), [kernel], f"{kernel} at {size}")

    def test_linear_operations_stay_in_python(self) -> None:
        big = _iv(20_000)
        n = _big(20_000)
        cases: list[tuple[Any, ...]] = [
            (io.iv_add, big, big, 20_000),
            (io.iv_sub, big, _iv(20_000, 3), 20_000),
            (io.iv_neg, big),
            (io.iv_abs, io.iv_neg(big)),
            (io.iv_rescale, big, 10_000),
            (io.iv_rescale, big, 30_000),
            (io.iv_from_int, n, 20_000),
            (io.iv_div_pos_int, big, 7),
            (io.rshift_floor, -n, 100),
            (io.rshift_ceil, -n, 100),
            (io.iv_nth_root, big, 1, 20_000),
            (io.iv_pow_int, big, 0, 20_000),
            (io.iv_pow_int, big, 1, 20_000),
            (io.iv_pow_int, big, 1, 30_000),
            # Products with an exact integer factor are linear too.
            (io.iv_mul, io.iv_from_int(3, 0), big, 20_000),
            (io.iv_div, big, io.iv_from_int(3, 0), 20_000),
            # Quotients with a small divisor.
            (io.div_floor, n, 12345),
        ]
        for fn, *args in cases:
            self.assertEqual(self.check(fn, *args), [], fn.__name__)

    def test_what_forwards_at_every_size(self) -> None:
        for kernel, build in UNCONDITIONAL_CASES:
            for bits in (0, 1, 64, 1000):
                fn, *args = build(bits)
                self.assertEqual(self.check(fn, *args), [kernel], f"{fn.__name__} at {bits}")

    def test_wide_enclosures_stay_on_the_kernels(self) -> None:
        for x in (io.BinInterval(-2, 2, 0), io.BinInterval(-(2**80), 2**80, 0), io.BinInterval(-1, 1, 0)):
            self.assertEqual(self.check(trans.atan_interval, x, 64), ["atan_interval"], _brief(x))
            self.assertEqual(self.check(trans.sin_cos_interval, x, 64), ["sin_cos_interval"], _brief(x))
        x = io.BinInterval(1, 2**200, 0)
        self.assertEqual(self.check(trans.ln_interval, x, 64), ["ln_interval"])
        self.assertEqual(self.check(trans.pow_real_interval, x, io.BinInterval(-1, 1, 0), 64), ["pow_real_interval"])

    def test_transcendental_arguments_outside_the_native_domain_stay_in_python(self) -> None:
        # The function itself is not forwarded; the Python code may still forward the
        # constants and operations it uses.
        class SubInt(int):
            pass

        x = _iv(70)
        odd = io.BinInterval(SubInt(5), SubInt(9), 10)
        cases: list[tuple[str, tuple[Any, ...]]] = [
            ("pi_interval", (const.pi_interval, True)),
            ("pi_interval", (const.pi_interval, SubInt(100))),
            ("e_interval", (const.e_interval, -1)),
            ("ln2_interval", (const.ln2_interval, False)),
            ("exp_interval", (const.exp_interval, odd, 64)),
            ("exp_interval", (const.exp_interval, x, True)),
            ("ln_interval", (trans.ln_interval, io.BinInterval(5, 9, SubInt(10)), 64)),
            ("ln_interval", (trans.ln_interval, x, -5)),
            ("atan_interval", (trans.atan_interval, x, False)),
            ("atan2_interval", (trans.atan2_interval, odd, x, 64)),
            ("atan2_interval", (trans.atan2_interval, x, odd, 64)),
            ("atan2_interval", (trans.atan2_interval, x, x, SubInt(64))),
            ("sin_cos_interval", (trans.sin_cos_interval, odd, 64)),
            ("sin_cos_interval", (trans.sin_cos_interval, x, -3)),
            ("tan_interval", (trans.tan_interval, odd, 64)),
            ("tan_interval", (trans.tan_interval, x, -1)),
            ("pow_real_interval", (trans.pow_real_interval, x, odd, 64)),
            ("pow_real_interval", (trans.pow_real_interval, x, x, SubInt(64))),
        ]
        for kernel, (fn, *args) in cases:
            calls = self.check(fn, *args)
            self.assertNotIn(kernel, calls, f"{fn.__name__}{_brief(args)}")
            self.assertNotIn(f"{kernel}!", calls, f"{fn.__name__}{_brief(args)}")

    def test_quotients_forward_by_their_work(self) -> None:
        # A step for each bit of the quotient, as long as the divisor and 512 bits more.
        half = io._NATIVE_MIN_BITS_DIVIDEND // 2
        least = (half + 512) * half
        for size in (31, 64, 512, 1024, 4096, 30_000):
            enough = -(-least // (size + 512))
            for sign in (1, -1):
                for length, forwarded in ((enough, True), (enough - 1, False)):
                    num, den = _big(size + length), sign * _big(size)
                    for kernel in ("div_floor", "div_ceil"):
                        calls = self.check(getattr(io, kernel), num, den)
                        self.assertEqual(calls, [kernel] if forwarded else [], f"{size + length} by {size} bits")
        # A divisor of one digit of Python, 30 bits, never does.
        for num, den in ((_big(100_000), _big(30)), (_big(20_000), _big(20_000) - 1), (_big(9), _big(20_000)), (0, _big(20_000))):
            for fn in (io.div_floor, io.div_ceil):
                self.assertEqual(self.check(fn, num, den), [], fn.__name__)

    def test_square_roots_of_degree_two_forward_as_sqrt(self) -> None:
        self.assertEqual(self.check(io.iv_nth_root, _iv(1024), 2, 1024), ["iv_sqrt"])

    def test_arguments_outside_the_native_domain_stay_in_python(self) -> None:
        class SubInt(int):
            pass

        big = _iv(4096)
        cases: list[tuple[Any, ...]] = [
            (io.iv_from_rational, True, 3, 4096),
            (io.iv_from_rational, SubInt(5), 3, 4096),
            (io.iv_mul, io.BinInterval(SubInt(5), SubInt(9), 4096), big, 4096),
            (io.iv_sqrt, big, SubInt(4096)),
            (io.iv_to_decimal_rounded, big, 700, None),
            (io.div_floor, SubInt(_big(5000)), _big(2000)),
            (io.div_floor, _big(5000), SubInt(_big(2000))),
            (io.div_ceil, SubInt(_big(5000)), _big(2000)),
            (io.div_ceil, _big(5000), SubInt(_big(2000))),
            (io.iroot_floor, _big(300), 2**63),
            (io.iroot_floor, _big(300), True),
            (io.iroot_ceil, SubInt(_big(5000)), 3),
            (dp.cylinder_from_engel, [2, True]),
            (dp.cylinder_from_engel, range(2, 9)),
            (dp.cylinder_from_luroth, [2.0, 3]),
            (dp.predict_decimal_from_rational_interval, 1, 2),
        ]
        for fn, *args in cases:
            self.assertEqual(self.check(fn, *args), [], f"{fn.__name__}{_brief(args)}")

    def test_cylinders_and_predictions_always_forward(self) -> None:
        self.assertEqual(self.check(dp.cylinder_from_engel, [2, 3, 3, 7]), ["cylinder_engel"])
        self.assertEqual(self.check(dp.cylinder_from_engel, (2, 3, 3, 7)), ["cylinder_engel"])
        self.assertEqual(self.check(dp.cylinder_from_pierce, [1, 3, 8]), ["cylinder_pierce"])
        self.assertEqual(self.check(dp.cylinder_from_cf, [-2, 1, 4]), ["cylinder_cf"])
        self.assertEqual(self.check(dp.cylinder_from_luroth, [2, 5, 3]), ["cylinder_luroth"])
        self.assertEqual(
            self.check(dp.predict_decimal_from_rational_interval, Fraction(1, 7), Fraction(1, 7)),
            ["predict_decimal"],
        )
        self.assertEqual(
            self.check(dp.predict_decimal_from_engel, [2, 3, 4, 5, 6, 7, 8, 9]),
            ["cylinder_engel", "predict_decimal"],
        )

    def test_rejected_arguments_keep_the_python_exception(self) -> None:
        # Each call is forwarded, the kernel refuses it, and Python raises its own error
        # (the Python code may forward its own inner operations meanwhile).
        cases: list[tuple[str, tuple[Any, ...]]] = [
            ("iv_div", (io.iv_div, _iv(4096), io.BinInterval(-1, 1, 4096), 4096)),
            ("iv_sqrt", (io.iv_sqrt, io.BinInterval(-(1 << 3000), 1 << 3000, 2048), 2048)),
            ("iv_nth_root", (io.iv_nth_root, io.BinInterval(-(1 << 600), 1, 300), 4, 300)),
            ("iv_pow_int", (io.iv_pow_int, io.BinInterval(-1, 1, 300), -2, 300)),
            ("iroot_floor", (io.iroot_floor, -_big(3000), 3)),
            ("iroot_ceil", (io.iroot_ceil, -_big(3000), 2)),
            ("iv_from_rational", (io.iv_from_rational, _big(3000), 0, 3000)),
            ("iv_to_decimal_rounded", (io.iv_to_decimal_rounded, _iv(4000), 700, "bogus")),
            ("ln_interval", (trans.ln_interval, io.BinInterval(0, 1, 0), 64)),
            ("ln_interval", (trans.ln_interval, io.BinInterval(-5, -1, 3), 64)),
            ("tan_interval", (trans.tan_interval, io.BinInterval(1, 2, 0), 64)),
            ("pow_real_interval", (trans.pow_real_interval, io.BinInterval(-1, 1, 0), _iv(10), 64)),
            ("cylinder_engel", (dp.cylinder_from_engel, [3, 2])),
            ("cylinder_engel", (dp.cylinder_from_engel, [1])),
            ("cylinder_pierce", (dp.cylinder_from_pierce, [2, 2])),
            ("cylinder_cf", (dp.cylinder_from_cf, [])),
            ("cylinder_cf", (dp.cylinder_from_cf, [1, 0])),
            ("cylinder_luroth", (dp.cylinder_from_luroth, [5, 1])),
            (
                "predict_decimal",
                (dp.predict_decimal_from_rational_interval, Fraction(1, 2), Fraction(1, 3)),
            ),
        ]
        for kernel, (fn, *args) in cases:
            calls = self.check(fn, *args)
            self.assertEqual(calls[:1], [f"{kernel}!"], f"{kernel}{_brief(args)}")


class TestDispatchParity(DispatchCase):
    def test_decimal_output_in_every_rounding_mode(self) -> None:
        for iv in (_iv(3000), io.iv_neg(_iv(3000)), io.BinInterval(-5, 7, 3000)):
            for digits in (io._NATIVE_MIN_DIGITS - 1, io._NATIVE_MIN_DIGITS, 600, 905):
                self.check(io.iv_to_decimal_bounds, iv, digits)
                for rounding in ("truncate", "floor", "ceil", "nearest"):
                    self.check(io.iv_to_decimal_rounded, iv, digits, rounding)
        # Exact ties for nearest, on both sides of zero.
        half = io.BinInterval(1 << 2999, 1 << 2999, 3000)
        for iv in (half, io.iv_neg(half)):
            self.check(io.iv_to_decimal_rounded, iv, 700, "nearest")

    def test_large_cylinders_and_predictions(self) -> None:
        engel = [k * k + 1 for k in range(1, 1200)]
        pierce = [k * k for k in range(1, 1200)]
        luroth = [2 + k % 11 for k in range(3000)]
        cf = [3] + [1 + k % 7 for k in range(3000)]
        for fn, terms in (
            (dp.predict_decimal_from_engel, engel),
            (dp.predict_decimal_from_pierce, pierce),
            (dp.predict_decimal_from_luroth, luroth),
            (dp.predict_decimal_from_cf, cf),
        ):
            self.check(fn, terms)
            self.check(fn, terms, max_digits=137)

    def test_lazy_real_digest(self) -> None:
        def digest(make: Callable[[], NLPReal], n: int) -> str:
            return hashlib.sha256(make().digits(n).encode()).hexdigest()

        def first() -> NLPReal:
            return sqrt(2) + nth_root(3, 3) / 7

        def second() -> NLPReal:
            return (sqrt(2) * sqrt(3) - Fraction(1, 3)) ** 3 / nth_root(5, 5)

        self.check(digest, first, 30_000)
        self.check(digest, second, 8_000)

    def test_lazy_real_transcendental_digest(self) -> None:
        def digest(make: Callable[[], NLPReal], n: int) -> str:
            return hashlib.sha256(make().digits(n).encode()).hexdigest()

        def first() -> NLPReal:
            return exp(pi) - pi**e

        def second() -> NLPReal:
            return sin(1) * cos(Fraction(1, 3)) + atan(sqrt(2)) / ln(10)

        def third() -> NLPReal:
            return tan(Fraction(7, 5)) + ln2 * exp(Fraction(-5, 2)) - NLPReal(2) ** sqrt(3)

        self.check(digest, first, 3000)
        self.check(digest, second, 2000)
        self.check(digest, third, 1500)

    def test_lazy_real_from_expansion_prefixes(self) -> None:
        def from_prefix(kind: str, terms: list[int], n: int) -> tuple[Any, ...]:
            real, prediction = getattr(NLPReal, f"from_{kind}")(terms)
            return prediction, real.digits(n)

        self.check(from_prefix, "engel", [2, 3, 4, 5, 6, 7, 8, 9, 10] * 1, 4)
        self.check(from_prefix, "cf", [3, 7, 15, 1, 292, 1, 1, 1, 2, 1, 3, 1] * 30, 120)
        self.check(from_prefix, "luroth", [2 + k % 5 for k in range(800)], 300)

    def test_lazy_real_cache_sequence(self) -> None:
        # Interleaved precisions reuse each node's cache in the same way on both sides.
        def sequence() -> list[io.BinInterval]:
            x = sqrt(2) * nth_root(7, 3)
            y = x / (x + 1)
            return [y.interval(b) for b in (64, 3000, 100, 3000, 5000, 2047, 2048)]

        self.check(sequence)


# Contract version 5: certified expansions (ceexp.expansions) and Oppenheim loops.

EXPANSION_KERNELS = {
    "engel": "certify_rec",
    "pierce": "certify_rec",
    "luroth": "certify_rec",
    "continued_fraction": "certify_rec_cf",
    "greedy_egyptian": "certify_greedy_interval",
}
# Contract version 12: the decimal text of the terms of a certificate, for its digest. A
# certificate with no terms does not call it.
DIGEST_KERNEL = "terms_ascii"


def _certified(expansion: str, digits: Any, **kwargs: Any) -> tuple[Any, ...]:
    """The engine-independent fields of ``certify_expansion``.

    ``engine`` names the Python integer backend (``gmpy2`` or ``stdlib``), so it is the
    one field that differs between the two sides.
    """
    cert = ceexp.certify_expansion(expansion, digits, **kwargs)
    return cert.terms, cert.terms_sha256, cert.interval_sha256


def _certified_rational(expansion: str, lo: Fraction, hi: Fraction, **kwargs: Any) -> tuple[Any, ...]:
    cert = ceexp.certify_rational_interval(expansion, lo, hi, **kwargs)
    return cert.terms, cert.terms_sha256, cert.interval_sha256


def _calls_under(backend: str, fn: Callable[..., Any], *args: Any, **kwargs: Any) -> list[str]:
    """The kernels that ``fn`` calls on ``backend``."""
    with _backend.force_backend(backend):
        module = _backend.native()
        if module is None:
            fn(*args, **kwargs)
            return []
        recorder = _Recorder(module)
        with mock.patch.object(_backend, "native", return_value=recorder):
            fn(*args, **kwargs)
    return recorder.calls


def _interval_of_bits(bits: int) -> tuple[int, int, int]:
    """``(lo, hi, d)``: a narrow interval near 1/3 over a ``bits``-bit denominator."""
    d = (1 << (bits - 1)) + 12345
    return d // 3, d // 3 + 1, d


class TestExpansionDispatch(DispatchCase):
    def test_certified_expansions_forward(self) -> None:
        digits = ceexp.copeland_erdos_digits(300)
        base3 = [int(c) % 3 for c in ceexp.copeland_erdos_digits(200)]
        for algo, kernel in EXPANSION_KERNELS.items():
            for args, kwargs in [
                ((algo, digits), {}),
                ((algo, digits), {"max_terms": 9}),
                ((algo, base3), {"base": 3}),
            ]:
                calls = self.check(_certified, *args, **kwargs)
                self.assertTrue(calls, f"{algo} {kwargs}")
                self.assertEqual(set(calls), {kernel, DIGEST_KERNEL}, f"{algo} {kwargs}")

    def test_rational_intervals_forward(self) -> None:
        third, half = Fraction(1, 3), Fraction(1, 2)
        for algo, kernel in EXPANSION_KERNELS.items():
            digest = [DIGEST_KERNEL] if ceexp.certify_rational_interval(algo, third, half).terms else []
            self.assertEqual(self.check(_certified_rational, algo, third, half), [kernel, *digest], algo)
        # Points of Engel, Pierce and Lüroth keep their Python loops; only the digest of their
        # terms is native.
        for algo in ("engel", "pierce"):
            calls = self.check(_certified_rational, algo, Fraction(3, 7), Fraction(3, 7))
            self.assertEqual(calls, [DIGEST_KERNEL], algo)
        self.assertEqual(
            self.check(_certified_rational, "luroth", Fraction(3, 7), Fraction(3, 7), max_terms=12), [DIGEST_KERNEL]
        )

    def test_arguments_outside_the_native_domain_run_python(self) -> None:
        # Arguments the kernels refuse; the Python code is the reference.
        cases: list[tuple[str, tuple[Any, ...]]] = [
            ("certify_rec_cf", (ex._certify_rec_cf, -7, 3, -2, 1, None, None)),
            ("certify_rec_cf", (ex._certify_rec_cf, 5, 7, 2, 7, None, None)),  # lo > hi
            ("certify_rec", (ex._certify_rec, "luroth", 3, 11, 10, None, 4096)),  # beyond 1
            ("certify_rec", (ex._certify_rec, "pierce", 3, 10, 10, None, 4096)),  # reaches 1
            ("certify_rec", (ex._certify_rec, "engel", 3, 4, 10, None, 32)),  # small cutoff
            ("oppenheim_expansion", (opp.oppenheim_expansion, Fraction(2, 5), opp.LUROTH)),  # periodic
            (
                "oppenheim_interval_certifier",
                (opp.oppenheim_interval_certifier, Fraction(21, 100), Fraction(22, 100), None),
            ),
        ]
        # The public API rejects a negative interval before any kernel runs.
        self.assertEqual(
            self.check(_certified_rational, "continued_fraction", Fraction(-7, 3), Fraction(-2, 1)), []
        )
        bad = opp.OppenheimScheme(name="bad", h=opp._plus_one, g=opp._const_one)
        for kernel, (fn, *args) in cases:
            kwargs = {"scheme": bad} if kernel == "oppenheim_interval_certifier" else {}
            # The kernel refuses (``name!``) and the Python code gives the outcome.
            calls, _ = self.compare(fn, *args, **kwargs)
            self.assertEqual(calls[:1], [f"{kernel}!"], f"{kernel}{_brief(args)}")

    def test_custom_schemes_and_types_stay_in_python(self) -> None:
        custom = opp.OppenheimScheme(name="custom", h=lambda a: 1, g=opp._const_one)
        self.assertEqual(self.check(opp.oppenheim_expansion, Fraction(3, 7), custom), [])
        self.assertEqual(
            self.check(opp.oppenheim_interval_certifier, Fraction(1, 3), Fraction(2, 5), scheme=custom), []
        )
        for scheme in (opp.ENGEL, opp.LUROTH, opp.SYLVESTER, opp.CANTOR_PRODUCT):
            self.assertEqual(
                self.check(opp.oppenheim_expansion, Fraction(3, 7), scheme, 20), ["oppenheim_expansion"]
            )
            self.assertEqual(
                self.check(opp.oppenheim_interval_certifier, Fraction(1, 3), Fraction(2, 5), scheme=scheme),
                ["oppenheim_interval_certifier"],
            )

        class Int(int):
            pass

        self.assertEqual(self.check(ex._certify_rec, "engel", Int(3), 4, 10, None, 4096), [])
        self.assertEqual(self.check(ex._certify_rec, "engel", 3, 4, 10, None, 4096), ["certify_rec"])
        if _backend.gmpy2 is not None:
            mpz = _backend.gmpy2.mpz
            calls = self.check(ex._certify_rec_cf, mpz(3), mpz(10), mpz(4), mpz(10), None, None)
            self.assertEqual(calls, ["certify_rec_cf"])

    def test_refused_kernels_fall_back_to_python(self) -> None:
        cases: list[tuple[Any, ...]] = [
            (_certified, algo, ceexp.copeland_erdos_digits(80)) for algo in EXPANSION_KERNELS
        ]
        cases += [
            (opp.oppenheim_expansion, Fraction(3, 7), opp.SYLVESTER),
            (opp.oppenheim_interval_certifier, Fraction(1, 3), Fraction(2, 5)),
        ]
        for fn, *args in cases:
            with _backend.force_stdlib():
                expected = _outcome(fn, *args)
            with _backend.force_backend("rust"):
                with mock.patch.object(_backend, "native", return_value=_Refusing()):
                    got = _outcome(fn, *args)
            self.assertEqual(got, expected, f"{getattr(fn, '__name__', fn)}{_brief(args)}")

    @unittest.skipUnless(_backend.HAS_GMPY2, "gmpy2 is not installed")
    def test_auto_keeps_gmpy2_above_each_threshold(self) -> None:
        cases: list[tuple[str, int | None, Callable[[int], tuple[Any, ...]]]] = []
        for algo, limit in ex._NATIVE_GMPY2_MAX_BITS.items():
            kernel = EXPANSION_KERNELS[algo]
            if algo == "continued_fraction":
                def build(t: int) -> tuple[Any, ...]:
                    lo, hi, d = _interval_of_bits(t)
                    return (ex._certify_rec_cf, lo, d, hi, d, 40, None)
            elif algo == "greedy_egyptian":
                def build(t: int) -> tuple[Any, ...]:
                    return (ex._certify_greedy_interval, *_interval_of_bits(t), 40)
            else:
                def build(t: int, algo: str = algo) -> tuple[Any, ...]:
                    return (ex._certify_rec, algo, *_interval_of_bits(t), 40, 4096)
            cases.append((kernel, limit, build))

        def interval(t: int) -> tuple[Any, ...]:
            lo, hi, d = _interval_of_bits(t)
            return (opp.oppenheim_interval_certifier, Fraction(lo, d), Fraction(hi, d), 30)

        def sylvester_point(t: int) -> tuple[Any, ...]:
            d = _interval_of_bits(t)[2]  # odd, so 2/d is in lowest terms
            return (opp.oppenheim_expansion, Fraction(2, d), opp.SYLVESTER, 6)

        cases.append(("oppenheim_interval_certifier", opp._NATIVE_GMPY2_MAX_BITS_INTERVAL, interval))
        cases.append(("oppenheim_expansion", opp._NATIVE_GMPY2_MAX_BITS_POINT, sylvester_point))
        for kernel, limit, build in cases:
            if limit is None:
                # No threshold (#426): auto forwards at every size, here 2**22 bits.
                fn, *args = build(1 << 22)
                self.assertEqual(_calls_under("auto", fn, *args), [kernel], f"{kernel} without a threshold")
                self.assertEqual(_calls_under("gmpy2", fn, *args), [], f"{kernel} on gmpy2")
                continue
            fn, *args = build(limit)
            self.assertEqual(_calls_under("auto", fn, *args), [kernel], f"{kernel} at {limit}")
            fn, *args = build(limit + 1)
            self.assertEqual(_calls_under("auto", fn, *args), [], f"{kernel} above {limit}")
            self.assertEqual(_calls_under("rust", fn, *args), [kernel], f"{kernel} on rust")
            self.assertEqual(_calls_under("gmpy2", fn, *args), [], f"{kernel} on gmpy2")
        # With g = 1 the point loop has no threshold.
        lo, _, d = _interval_of_bits(1 << 16)
        for scheme in (opp.ENGEL, opp.LUROTH):
            calls = _calls_under("auto", opp.oppenheim_expansion, Fraction(lo, d), scheme, 50)
            self.assertEqual(calls, ["oppenheim_expansion"], scheme.name)

    @unittest.skipIf(_backend.HAS_GMPY2, "gmpy2 is installed")
    def test_auto_forwards_every_size_without_gmpy2(self) -> None:
        # Past every threshold of the expansions.
        lo, hi, d = _interval_of_bits(max(t for t in ex._NATIVE_GMPY2_MAX_BITS.values() if t is not None) + 1)
        self.assertEqual(_calls_under("auto", ex._certify_rec, "engel", lo, hi, d, 40, 4096), ["certify_rec"])
        self.assertEqual(_calls_under("auto", ex._certify_greedy_interval, lo, hi, d, 40), ["certify_greedy_interval"])


class TestExpansionParity(DispatchCase):
    def test_large_certificates(self) -> None:
        digits = ceexp.copeland_erdos_digits(20_000)
        for algo in EXPANSION_KERNELS:
            self.check(_certified, algo, digits)
            self.check(_certified, algo, digits, max_terms=500)
        decimal_digits = [int(c) for c in ceexp.copeland_erdos_digits(3000)]
        for algo in EXPANSION_KERNELS:
            self.check(_certified, algo, decimal_digits, base=10)

    def test_oppenheim_certificates(self) -> None:
        lo = Fraction(ex.int_from_digits(ceexp.copeland_erdos_digits(2000)), 10**2000)
        hi = lo + Fraction(1, 10**2000)
        for scheme in (opp.ENGEL, opp.LUROTH, opp.SYLVESTER, opp.CANTOR_PRODUCT):
            self.check(opp.oppenheim_interval_certifier, lo, hi, scheme=scheme)
            # When g is not 1 the point's denominators square at every step.
            self.check(opp.oppenheim_expansion, lo, scheme, 40 if scheme.g is opp._const_one else 10)


# -- contract version 6: residues, root chains, Laurent series and polynomials ---------


def _algebraic(poly: Any, *args: Any, **kwargs: Any) -> tuple[Any, ...]:
    """The engine-independent fields of ``certify_algebraic`` (see ``_certified``)."""
    cert = al.certify_algebraic(poly, *args, **kwargs)
    return (
        cert.lo,
        cert.hi,
        cert.exact_rational,
        cert.bisection_steps,
        cert.certificate.terms,
        cert.certificate.terms_sha256,
    )


CONTRACT6_KERNELS = frozenset(
    {
        "is_probable_prime",
        "prime_factors",
        "multiplicative_order",
        "legendre_symbol",
        "concatenation_residues",
        "root_chain",
        "quad_unit_map",
        "series_inverse",
        "series_product",
        "rational_series",
        "poly_pseudo_rem",
        "poly_exact_div",
        "poly_gcd",
        "poly_square_free_part",
        "sturm_sequence",
        "sturm_variations",
        "isolate_roots",
        "simplest_rational_between",
        "root_bisect",
    }
)


def _evaluations_of_size(bits: int) -> list[tuple[str, Callable[..., Any], tuple[Any, ...], dict[str, Any]]]:
    """``(kernel, fn, args, kwargs)`` for each polynomial evaluation loop of ``ceexp.algebraic``,
    with arguments whose size estimate is exactly ``bits`` bits; each call is cheap."""
    k = _big(bits - 11)
    bisection = (al.IntPolynomial([-2 * k, 0, k]), Fraction(1), Fraction(2))  # 2 * (1 + 4) + (2k) bits
    isolation = (al.IntPolynomial([-_big(bits - 128), 0, 1]),)  # 2 * 64 + K bits: integer bounds
    return [
        ("root_bisect", al._bisect_loop, bisection, {"max_steps": 4, "check_simplest": False}),
        ("isolate_roots", al.isolate_roots, isolation, {}),
    ]


class TestContract6Dispatch(DispatchCase):
    def test_residue_functions_forward(self) -> None:
        cases: list[tuple[str, tuple[Any, ...]]] = [
            ("legendre_symbol", (rs.legendre, 10, 1009)),
            ("legendre_symbol", (rs.legendre, -3, 2**61 - 1)),
            ("multiplicative_order", (rs.multiplicative_order, 10, 1009)),
            ("multiplicative_order", (rs.multiplicative_order, 3, 2**89 - 1)),
            ("is_probable_prime", (rs._is_prime_mr, 2**89 - 1)),
            ("is_probable_prime", (rs._is_prime_mr, 3_825_123_056_546_413_051)),
            ("prime_factors", (rs._prime_factors, (2**31 - 1) * (2**61 - 1))),
        ]
        for kernel, (fn, *args) in cases:
            self.assertEqual(self.check(fn, *args), [kernel], f"{fn.__name__}{_brief(args)}")
        for base in (2, 10, 97):
            self.assertIn("concatenation_residues", self.check(rs.residues, 400, base))

    def test_rejected_residue_arguments_keep_the_python_exception(self) -> None:
        cases: list[tuple[str, tuple[Any, ...]]] = [
            ("legendre_symbol", (rs.legendre, 3, 9)),
            ("legendre_symbol", (rs.legendre, 3, 2)),
            ("multiplicative_order", (rs.multiplicative_order, 14, 7)),
            ("multiplicative_order", (rs.multiplicative_order, 3, 561)),
            ("concatenation_residues", (rs.residues, 5, 1)),
        ]
        for kernel, (fn, *args) in cases:
            calls, outcome = self.compare(fn, *args)
            self.assertEqual(outcome[0], "error", f"{fn.__name__}{_brief(args)}")
            self.assertIn(f"{kernel}!", calls, f"{fn.__name__}{_brief(args)}")

    def test_other_argument_types_stay_in_python(self) -> None:
        class Int(int):
            pass

        self.assertNotIn("legendre_symbol", self.check(rs.legendre, Int(10), 1009))
        self.assertNotIn("is_probable_prime", self.check(rs._is_prime_mr, Int(1009)))
        self.assertNotIn("multiplicative_order", self.check(rs.multiplicative_order, True, 7))
        series = [Fraction(1), Fraction(2)]
        self.assertEqual(self.check(la._ls_inv, 0, series, 6), ["series_inverse"])
        self.assertEqual(self.check(la._ls_inv, 0, [Fraction(1), 2.0], 6), [])
        self.assertEqual(self.check(la._ls_mul, 0, series, 0, series, True), [])

    def test_root_chains_forward(self) -> None:
        primes = first_primes(300)
        for kwargs in ({"model": "B"}, {"model": "B", "root_order": 3, "max_lag": 5}):
            self.assertEqual(self.check(rc.certified_root_chain, primes, 10, **kwargs), ["root_chain"])
        self.assertEqual(self.check(rc.certified_root_chain, primes, 1, model="A"), ["root_chain"])
        self.assertEqual(self.check(rc.nth_root_chain, primes, 5, 3), ["root_chain"])
        self.assertEqual(self.check(rc.quadratic_unit_expansions, 7, 9), ["quad_unit_map"] * 5)
        # Arguments that Python rejects raise before any kernel runs.
        for args, kwargs in [
            (([], 2), {}),
            (([2, 3], 2), {"model": "A"}),
            (([2, -3], 2), {}),
            (([2, 3], 2), {"guard_bits": 8}),
            (([2, 3], 2), {"model": "C"}),
        ]:
            calls, outcome = self.compare(rc.certified_root_chain, *args, **kwargs)
            self.assertEqual((calls, outcome[0]), ([], "error"), f"{args} {kwargs}")

    def test_laurent_trees_forward(self) -> None:
        primes = first_primes(40)
        for kind, steps in (("pierce", 3), ("engel", 3), ("luroth", 5)):
            calls = self.check(getattr(la, f"formal_{kind}_tree"), primes, steps=steps)
            self.assertTrue({"series_inverse", "series_product"} <= set(calls), kind)
        calls = self.check(la.formal_rational_tree, [0, 1], [1, -2, 1], "luroth", steps=3)
        self.assertIn("rational_series", calls)
        self.check(la.trace_formal_branch, primes, "pierce", steps=5, residue=3)
        # The Python checks keep their exceptions.
        calls, outcome = self.compare(la.formal_rational_tree, [1, 1], [1, -2], "luroth", steps=2)
        self.assertEqual(outcome[0], "error")
        self.assertNotIn("rational_series", calls)

    def test_algebraic_functions_forward(self) -> None:
        poly = al.IntPolynomial([-2, 0, 1])
        self.assertIn("root_bisect", self.check(al.refine_root, poly, 1, 2, precision_bits=300))
        self.assertEqual(self.check(al.sturm_sequence, [1, -3, 0, 1]), ["sturm_sequence"])
        self.assertIn("isolate_roots", self.check(al.isolate_roots, [6, -5, -2, 1]))
        self.assertIn("root_bisect", self.check(_algebraic, [-2, 0, 0, 1], expansion="engel", max_terms=20))
        self.assertIn("sturm_sequence", self.check(al.count_real_roots, [6, -5, -2, 1], -1, 5))
        a = al.IntPolynomial([5, -4, 3, -2, 1])
        b = al.IntPolynomial([1, 1, -6])
        self.assertEqual(self.check(a.gcd, b), ["poly_gcd"])
        self.assertEqual(self.check((a * a * b).square_free_part), ["poly_square_free_part"])
        # A single pseudo-remainder, exact division or sign-variation count stays in Python,
        # and so do the trivial cases of the forwarded functions.
        self.assertEqual(self.check(a.pseudo_rem, b), [])
        self.assertEqual(self.check(a.pseudo_rem, b, preserve_sign=False), [])
        self.assertEqual(self.check((a * b).exact_div, b), [])
        seq = al.sturm_sequence([1, -3, 0, 1])
        self.assertEqual(self.check(al.sturm_variations_at, seq, Fraction(1, 3)), [])
        self.assertEqual(self.check(al.IntPolynomial([]).gcd, b), [])
        self.assertEqual(self.check(al.isolate_roots, [3, 7]), ["poly_square_free_part"])

    def test_rejected_algebraic_arguments_keep_the_python_exception(self) -> None:
        a = al.IntPolynomial([5, -4, 3, -2, 1])
        b = al.IntPolynomial([1, 1, -6])
        for fn, *args in [
            (a.exact_div, b),
            (a.pseudo_rem, al.IntPolynomial([])),
            (al.sturm_sequence, []),
            (al.isolate_roots, [-2, 0, 1], 2, 1),
            (al.refine_root, [-2, 0, 1], 2, 3),
            (_algebraic, [1, 0, 1]),
        ]:
            _, outcome = self.compare(fn, *args)
            self.assertEqual(outcome[0], "error", getattr(fn, "__name__", fn))

    def test_refused_kernels_fall_back_to_python(self) -> None:
        primes = first_primes(50)
        cases: list[tuple[Any, ...]] = [
            (rs.residues, 50, 10),
            (rs.legendre, 10, 1009),
            (rs.legendre, 3, 9),
            (rs.multiplicative_order, 10, 1009),
            (rs._prime_factors, 2**64 - 1),
            (rc.certified_root_chain, primes, 2),
            (rc.quadratic_unit_expansions, 3, 6),
            (la.formal_pierce_tree, primes, 2),
            (la.formal_rational_tree, [0, 1], [1, -2, 1], "luroth", 3),
            (al.refine_root, [-2, 0, 1], 1, 2),
            (al.isolate_roots, [6, -5, -2, 1]),
            (al.sturm_sequence, [1, -3, 0, 1]),
            (_algebraic, [-2, 0, 0, 1]),
        ]
        for fn, *args in cases:
            with _backend.force_stdlib():
                expected = _outcome(fn, *args)
            with _backend.force_backend("rust"):
                # The earlier kernels (the prime sieve of ``first_primes``) never refuse.
                refusing = _Refusing(_backend.native(), CONTRACT6_KERNELS)
                with mock.patch.object(_backend, "native", return_value=refusing):
                    got = _outcome(fn, *args)
            self.assertEqual(got, expected, f"{getattr(fn, '__name__', fn)}{_brief(args)}")

    @unittest.skipUnless(_backend.HAS_GMPY2, "gmpy2 is not installed")
    def test_auto_keeps_gmpy2_above_the_evaluation_threshold(self) -> None:
        limit = al._NATIVE_GMPY2_MAX_EVAL_BITS
        for (kernel, fn, args, kwargs), (_, _, above, _) in zip(
            _evaluations_of_size(limit), _evaluations_of_size(limit + 1)
        ):
            self.assertIn(kernel, _calls_under("auto", fn, *args, **kwargs), f"{kernel} at {limit}")
            self.assertNotIn(kernel, _calls_under("auto", fn, *above, **kwargs), f"{kernel} above {limit}")
            self.assertIn(kernel, _calls_under("rust", fn, *above, **kwargs), f"{kernel} on rust")
            self.assertEqual(_calls_under("gmpy2", fn, *above, **kwargs), [], f"{kernel} on gmpy2")
            # Both sides return the Python value.
            self.check(fn, *above, **kwargs)
        # The gcd does not use gmpy2, so it has no threshold.
        big = al.IntPolynomial([3**4000, -(5**3000), 7**2000, 1])
        divisor = al.IntPolynomial([2**9000 + 1, 3])
        self.assertEqual(_calls_under("auto", big.gcd, divisor), ["poly_gcd"])

    @unittest.skipUnless(_backend.HAS_GMPY2, "gmpy2 is not installed")
    def test_auto_keeps_gmpy2_for_large_root_chains(self) -> None:
        sqrt_limit, root_limit = rc._NATIVE_GMPY2_MAX_SQRT_BITS, rc._NATIVE_GMPY2_MAX_ROOT_BITS
        chain = rc.certified_root_chain
        values = first_primes(5)
        # Square roots (m a power of two) and Newton's iteration (other m) have thresholds of
        # their own (#426). Model A works at P = max(128, guard_bits) throughout: m * P is
        # compared.
        for m, limit in ((2, sqrt_limit), (4, sqrt_limit), (8, sqrt_limit), (3, root_limit), (5, root_limit)):
            kwargs: dict[str, Any] = {"model": "A", "root_order": m}
            at, above = limit // m, limit // m + 1
            self.assertGreaterEqual(at, 128)
            self.assertEqual(_calls_under("auto", chain, values, 1, guard_bits=at, **kwargs), ["root_chain"], m)
            self.assertEqual(_calls_under("auto", chain, values, 1, guard_bits=above, **kwargs), [], m)
            self.assertEqual(_calls_under("rust", chain, values, 1, guard_bits=above, **kwargs), ["root_chain"], m)
            self.assertEqual(_calls_under("gmpy2", chain, values, 1, guard_bits=above, **kwargs), [], m)
            self.check(chain, values, 1, guard_bits=above, **kwargs)
        # Model B falls linearly from P_0 = ceil((N - 1) log2 b) + guard_bits to guard_bits:
        # m * (P_0 + guard_bits) / 2 is compared. Bases of 64 bits keep the chains of square
        # roots short; 2**64 and 10**19 take the two branches of _model_b_precisions.
        cases = [(2, sqrt_limit, 2**64), (4, sqrt_limit, 10**19)]
        cases += [(3, root_limit, 2), (5, root_limit, 10), (6, root_limit, 2), (7, root_limit, 10)]
        for m, limit, base in cases:
            lo, hi = 2, 1 << 17  # the longest chain that forwards
            while lo < hi:
                mid = (lo + hi + 1) // 2
                if m * (rc._model_b_precisions(mid, base, 96)[0] + 96) <= 2 * limit:
                    lo = mid
                else:
                    hi = mid - 1
            n = lo
            self.assertEqual(_calls_under("auto", chain, first_primes(n), base, root_order=m), ["root_chain"], (m, base))
            self.assertEqual(_calls_under("auto", chain, first_primes(n + 1), base, root_order=m), [], (m, base))
            self.assertEqual(_calls_under("rust", chain, first_primes(n + 1), base, root_order=m), ["root_chain"], (m, base))
        self.assertEqual(_calls_under("auto", rc.quadratic_unit_expansions, 3, 4), ["quad_unit_map"] * 5)

    @unittest.skipIf(_backend.HAS_GMPY2, "gmpy2 is installed")
    def test_auto_forwards_every_evaluation_without_gmpy2(self) -> None:
        for kernel, fn, args, kwargs in _evaluations_of_size(al._NATIVE_GMPY2_MAX_EVAL_BITS + 1):
            self.assertIn(kernel, _calls_under("auto", fn, *args, **kwargs), kernel)
        guard = rc._NATIVE_GMPY2_MAX_SQRT_BITS
        for m in (2, 3):
            calls = _calls_under(
                "auto", rc.certified_root_chain, first_primes(5), 1, model="A", guard_bits=guard, root_order=m
            )
            self.assertEqual(calls, ["root_chain"], m)


class TestContract6Parity(DispatchCase):
    def test_large_inputs(self) -> None:
        self.check(rs.residues, 20_000, 10)
        self.check(rc.certified_root_chain, first_primes(600), 10, model="B", root_order=3)
        self.check(rc.certified_root_chain, first_primes(1_000), 1, model="A", guard_bits=200)
        self.check(rc.quadratic_unit_expansions, 1_000, 14)
        self.check(la.formal_engel_tree, first_primes(60), steps=4)
        self.check(al.refine_root, [-2, 0, 0, 0, 0, 1], 1, 2, precision_bits=6_000)
        self.check(_algebraic, [-3, 0, 0, 1], expansion="continued_fraction", target_terms=200)
        wilkinson = al.IntPolynomial([1])
        for k in range(1, 15):
            wilkinson = wilkinson * al.IntPolynomial([-k, 7])
        self.check(al.isolate_roots, wilkinson)
        self.check(al.sturm_sequence, wilkinson + 1)



# -- contract version 7: Riemann zeta enclosures ------------------------------------


CONTRACT7_KERNELS = frozenset(
    {"zeta_bernoulli_even", "zeta_power_endpoints", "zeta_direct_path", "zeta_euler_maclaurin"}
)


def _zeta_endpoints(s: Any, digits: int, **kwargs: Any) -> tuple[Any, ...]:
    """``decimal_zeta_interval`` with its endpoints as ``Decimal.as_tuple()``: the paths
    must agree exponent for exponent, not only in value."""
    iv = zt.decimal_zeta_interval(s, digits, **kwargs)
    return iv.lo.as_tuple(), iv.hi.as_tuple(), iv.prec


@RUST_ONLY
class TestContract7Dispatch(DispatchCase):
    def setUp(self) -> None:
        # A Bernoulli number that an earlier test fetched would not reach the kernel again.
        zt._NATIVE_BERNOULLI.clear()

    def test_zeta_paths_forward(self) -> None:
        # One Euler--Maclaurin attempt on each side of the pole, the direct path for
        # moderately large s, and the Bernoulli numbers of the exact values zeta(-n).
        self.assertEqual(self.check(_zeta_endpoints, 2, 30), ["zeta_euler_maclaurin"])
        self.assertEqual(self.check(_zeta_endpoints, Fraction(-7, 2), 30), ["zeta_euler_maclaurin"])
        self.assertEqual(self.check(_zeta_endpoints, 40, 30), ["zeta_direct_path"])
        self.assertEqual(self.check(zt.zeta_interval, -7, 30), ["zeta_bernoulli_even"])
        # Once returned, B_8 is looked up in Python.
        self.assertEqual(self.check(zt.zeta_interval, -7, 30), [])
        self.assertEqual(self.check(zt.decimal_zeta_interval, -7, 30), [])
        # Very large s needs no kernel: [1, 1 + 10^-digits] encloses zeta(s).
        self.assertEqual(self.check(_zeta_endpoints, 200, 30), [])

    def test_failed_attempts_keep_the_python_error(self) -> None:
        for s, digits, n_cut, m_terms in ((2, 30, 3, 2), (Fraction(-7, 2), 30, 2, 1), (2, 10, 50, 1), (2, 60, 3, 64)):
            calls, outcome = self.compare(_zeta_endpoints, s, digits, n_cut=n_cut, m_terms=m_terms)
            self.assertEqual(outcome[0], "error", (s, digits, n_cut, m_terms))
            self.assertEqual(calls, ["zeta_euler_maclaurin"], (s, digits, n_cut, m_terms))

    def test_refusing_kernels_leave_the_python_result(self) -> None:
        cases: list[tuple[Any, ...]] = [
            (_zeta_endpoints, 2, 30),
            (_zeta_endpoints, Fraction(2, 3), 40),
            (_zeta_endpoints, 40, 30),
            (zt.zeta_interval, -9, 20),
            (functools.partial(_zeta_endpoints, n_cut=3, m_terms=2), 2, 30),
        ]
        for fn, *args in cases:
            with _backend.force_stdlib():
                expected = _outcome(fn, *args)
            with _backend.force_backend("rust"):
                refusing = _Refusing(_backend.native(), CONTRACT7_KERNELS)
                with mock.patch.object(_backend, "native", return_value=refusing):
                    got = _outcome(fn, *args)
            self.assertEqual(got, expected, f"{getattr(fn, '__name__', fn)}{_brief(args)}")

    def test_auto_forwards_at_every_size(self) -> None:
        # No threshold: the kernels were faster than gmpy2 on every call measured.
        cases: list[tuple[Callable[..., Any], tuple[Any, ...], str]] = [
            (_zeta_endpoints, (2, 1_000), "zeta_euler_maclaurin"),
            (_zeta_endpoints, (Fraction(2, 31), 200), "zeta_euler_maclaurin"),
            (_zeta_endpoints, (Fraction(161, 2), 100), "zeta_direct_path"),
            (zt.zeta_interval, (-199, 30), "zeta_bernoulli_even"),
        ]
        for fn, args, kernel in cases:
            self.assertEqual(_calls_under("auto", fn, *args), [kernel], f"{kernel}{_brief(args)}")
            if _backend.HAS_GMPY2:
                self.assertEqual(_calls_under("gmpy2", fn, *args), [], f"{kernel}{_brief(args)} on gmpy2")

    def test_parity_on_larger_inputs(self) -> None:
        for s, digits in (
            (Fraction(3, 2), 300),
            (Fraction(2, 31), 80),
            (1 + Fraction(1, 10**6), 60),
            (Fraction(-21, 2), 50),
            (Fraction(9, 4), 400),
            (Fraction(81, 2), 60),
        ):
            self.check(_zeta_endpoints, s, digits)


# -- contract version 8: streaming generators ---------------------------------------


CONTRACT8_KERNELS = frozenset(
    {
        "prime_stream",
        "almost_prime_stream",
        "record_stream",
        "decimal_level_irreducibles",
        "decimal_cross_level_uncovered",
    }
)


def _take(make: Callable[[], Any], count: int) -> list[Any]:
    """The first ``count`` items of the generator ``make()``."""
    return gpat.take(make(), count)


class _FailingStream:
    """A native stream whose ``fail_at``-th method call raises ``MemoryError``."""

    def __init__(self, stream: Any, fail_at: int) -> None:
        self._stream = stream
        self._fail_at = fail_at
        self._calls = 0

    def _count(self) -> None:
        self._calls += 1
        if self._calls == self._fail_at:
            raise MemoryError("refused midway")

    def next_batch(self, count: int) -> list[int]:
        self._count()
        result: list[int] = self._stream.next_batch(count)
        return result

    def next_record(self) -> Any:
        self._count()
        return self._stream.next_record()


class _FailingStreams:
    """The native module, with streams that fail at their ``fail_at``-th call."""

    def __init__(self, module: Any, fail_at: int) -> None:
        self._module = module
        self._fail_at = fail_at

    def __getattr__(self, name: str) -> Any:
        target = getattr(self._module, name)
        if not name.endswith("_stream"):
            return target

        def make(*args: Any) -> _FailingStream:
            return _FailingStream(target(*args), self._fail_at)

        return make


# Calls of the public generators and the kernels they forward to under the rust backend.
GENERATOR_CASES: list[tuple[str, Callable[[], Any], list[str]]] = [
    ("primes", lambda: _take(gpr.iter_primes, 1_000), ["prime_stream"]),
    ("primes <= 10^4", lambda: list(gpr.iter_primes(limit=10_000)), ["prime_stream"]),
    ("primes, segment 64", lambda: list(gpr.iter_primes(limit=5_000, segment_size=64)), ["prime_stream"]),
    ("3-almost primes", lambda: _take(lambda: gpr.iter_k_almost_primes(3), 500), ["almost_prime_stream"]),
    ("4-almost primes <= 10^4", lambda: list(gpr.iter_k_almost_primes(4, limit=10_000)), ["almost_prime_stream"]),
    ("semiprimes <= 10^4", lambda: list(gpr.iter_semiprimes(limit=10_000)), ["almost_prime_stream"]),
    ("Z[1/10] primes", lambda: _take(gr.iter_z_inv_b_primes, 500), ["prime_stream"]),
    ("Z[1/6] semiprimes", lambda: _take(lambda: gr.iter_z_inv_b_semiprimes(6), 500), ["almost_prime_stream"]),
    ("hcns", lambda: _take(gc.iter_hcns, 60), ["record_stream"]),
    ("hcns <= 10^12", lambda: list(gc.iter_hcns(limit=10**12, include_one=False)), ["record_stream"]),
    ("Z[1/10] hcns", lambda: _take(gc.iter_coprime_hcns, 40), ["record_stream"]),
    ("tau_3 records", lambda: _take(lambda: gc.iter_tau_r_records(3), 30), ["record_stream"]),
    # The records of tau_1 and tau_2 are enumerated directly in Python, on a Python sieve.
    ("tau_2 records, Z[1/10]", lambda: _take(lambda: gc.iter_tau_r_records(2, coprime_to=10), 30), []),
    ("tau_1 records", lambda: _take(lambda: gc.iter_tau_r_records(1), 30), []),
    ("D_3 irreducibles", lambda: gr.decimal_level_irreducibles(3), ["decimal_level_irreducibles"]),
    ("D_4 uncovered", lambda: gr.decimal_cross_level_uncovered(4), ["decimal_cross_level_uncovered"]),
    # k = 1 is the prime stream; primorials take their primes from iter_primes.
    ("1-almost primes", lambda: _take(lambda: gpr.iter_k_almost_primes(1), 100), ["prime_stream"]),
    ("primorials", lambda: _take(gpr.iter_primorials, 20), ["prime_stream"]),
    # A custom score runs in Python, on the prime stream.
    (
        "records of a custom score",
        lambda: _take(lambda: gc.iter_multiplicative_records(lambda e: len(e) + sum(e)), 20),
        ["prime_stream"],
    ),
    # Linear recurrences stay in Python: converting each term costs more than the sum.
    ("k-bonacci", lambda: _take(lambda: gpat.iter_kbonacci(3), 300), []),
    ("Pell", lambda: _take(lambda: gpat.iter_linear_recurrence((2, 1), (0, 1)), 300), []),
    # Below the smallest limits of the streams Python returns sooner than a stream.
    ("primes <= 1", lambda: list(gpr.iter_primes(limit=1)), []),
    ("primes <= 2", lambda: list(gpr.iter_primes(limit=2)), []),
    ("Z[1/3] primes <= 2", lambda: list(gr.iter_z_inv_b_primes(3, limit=2)), []),
    ("semiprimes <= 3", lambda: list(gpr.iter_semiprimes(limit=3)), []),
    ("semiprimes <= 5", lambda: list(gpr.iter_semiprimes(limit=5)), []),
    ("Z[1/7] semiprimes <= 5", lambda: list(gr.iter_z_inv_b_semiprimes(7, limit=5)), []),
    ("5-almost primes <= 31", lambda: list(gpr.iter_k_almost_primes(5, limit=31)), []),
]

def _protocol(make: Callable[[], Any]) -> list[Any]:
    """What ``send``, ``close`` and ``throw`` do to the generator ``make()``."""
    gen = make()
    out: list[Any] = [inspect.isgenerator(gen), next(gen), gen.send(None), gen.send(5), next(gen)]
    gen.close()
    out.append(next(gen, "closed"))
    gen = make()
    next(gen)
    try:
        gen.throw(KeyError("thrown"))
    except KeyError as exc:
        out.append(repr(exc))
    out.append(next(gen, "ended"))
    return out


# The smallest limits at which a public generator takes its terms from a stream:
# (kernel, call of the generator up to a limit, smallest limit).
STREAM_LIMIT_CASES: list[tuple[str, Callable[[int], list[int]], int]] = [
    ("prime_stream", lambda n: list(gpr.iter_primes(limit=n)), gst.PRIME_STREAM_MIN_LIMIT),
    ("prime_stream", lambda n: list(gr.iter_z_inv_b_primes(3, limit=n)), gst.PRIME_STREAM_MIN_LIMIT),
    ("almost_prime_stream", lambda n: list(gpr.iter_semiprimes(limit=n)), gst.SEMIPRIME_STREAM_MIN_LIMIT),
    (
        "almost_prime_stream",
        lambda n: list(gr.iter_z_inv_b_semiprimes(7, limit=n)),
        gst.SEMIPRIME_STREAM_MIN_LIMIT,
    ),
    # The other k-almost primes start at their first term, 2**k.
    ("almost_prime_stream", lambda n: list(gpr.iter_k_almost_primes(2, limit=n)), 4),
    ("almost_prime_stream", lambda n: list(gpr.iter_k_almost_primes(5, limit=n)), 32),
]


@RUST_ONLY
class TestContract8Dispatch(DispatchCase):
    def test_generators_forward(self) -> None:
        for name, fn, kernels in GENERATOR_CASES:
            self.assertEqual(self.check(fn), kernels, name)

    def test_generators_keep_the_generator_protocol(self) -> None:
        # A value sent into a forwarded generator is ignored, as by the Python generators.
        # (With a limit up to 2 * segment_size, the Python iter_primes delegates to a list,
        # which rejects sent values; the stream path then ignores them.)
        makers: list[Callable[[], Any]] = [
            gpr.iter_primes,
            lambda: gpr.iter_primes(limit=10**6),
            lambda: gpr.iter_k_almost_primes(3),
            gpr.iter_semiprimes,
            lambda: gpr.iter_semiprimes(limit=10**4),
            gpr.iter_primorials,
            lambda: gr.iter_z_inv_b_primes(10, limit=100),
            lambda: gr.iter_z_inv_b_semiprimes(10),
            gc.iter_hcns,
            lambda: gc.iter_tau_r_records(2),
        ]
        for make in makers:
            with _backend.force_stdlib():
                expected = _protocol(make)
            with _backend.force_backend("rust"):
                self.assertEqual(_protocol(make), expected)
                # A stream refused at its first call hands over to the Python generator.
                failing = _FailingStreams(_backend.native(), 1)
                with mock.patch.object(_backend, "native", return_value=failing):
                    self.assertEqual(_protocol(make), expected)

    def test_streams_start_at_their_smallest_limits(self) -> None:
        for kernel, run, smallest in STREAM_LIMIT_CASES:
            self.assertEqual(self.check(run, smallest - 1), [], f"{kernel} below {smallest}")
            for limit in (smallest, smallest + 1):
                self.assertEqual(self.check(run, limit), [kernel], f"{kernel} at {limit}")

    def test_auto_forwards_at_every_size(self) -> None:
        # No gmpy2 threshold: the generators do not use gmpy2, so auto takes a stream
        # wherever the rust backend does.
        for name, fn, kernels in GENERATOR_CASES:
            self.assertEqual(_calls_under("auto", fn), kernels, name)
            if _backend.HAS_GMPY2:
                self.assertEqual(_calls_under("gmpy2", fn), [], f"{name} on gmpy2")

    def test_arguments_outside_the_streams_run_in_python(self) -> None:
        cases: list[tuple[str, Callable[[], Any], list[str]]] = [
            # Limits and bases past 2**64 - 1, other types and invalid segment sizes. (The
            # Python sieve of iter_primes first lists the primes up to the square root of
            # its limit, so a limit past 2**64 is out of reach for the reference.)
            ("semiprimes, limit 2**64", lambda: _take(lambda: gpr.iter_semiprimes(limit=2**64), 50), []),
            (
                "3-almost primes, limit 2**70",
                lambda: _take(lambda: gpr.iter_k_almost_primes(3, limit=2**70), 50),
                [],
            ),
            ("primes, float limit", lambda: list(gpr.iter_primes(limit=10.5)), []),
            ("primes, segment 63", lambda: _take(lambda: gpr.iter_primes(segment_size=63), 5), []),
            ("primes <= 1, segment 1", lambda: list(gpr.iter_primes(limit=1, segment_size=1)), []),
            ("semiprimes, negative limit", lambda: list(gpr.iter_semiprimes(limit=-5)), []),
            ("2-almost primes, segment 0", lambda: _take(lambda: gpr.iter_k_almost_primes(2, segment_size=0), 5), []),
            ("64-almost primes <= 100", lambda: list(gpr.iter_k_almost_primes(64, limit=100)), []),
            ("0-almost primes", lambda: _take(lambda: gpr.iter_k_almost_primes(0), 5), []),
            ("Z[1/1] primes", lambda: _take(lambda: gr.iter_z_inv_b_primes(1), 3), []),
            ("Z[1/2**64] primes", lambda: _take(lambda: gr.iter_z_inv_b_primes(2**64), 20), ["prime_stream"]),
            ("Z[1/2**64] semiprimes", lambda: _take(lambda: gr.iter_z_inv_b_semiprimes(2**64), 20), ["almost_prime_stream"]),
            ("tau_0 records", lambda: _take(lambda: gc.iter_tau_r_records(0), 3), []),
            ("D_0 irreducibles", lambda: gr.decimal_level_irreducibles(0), ["decimal_level_irreducibles!"]),
            ("D_2 in base 1", lambda: gr.decimal_level_irreducibles(2, base=1), ["decimal_level_irreducibles!"]),
            ("D_1 uncovered", lambda: gr.decimal_cross_level_uncovered(1), ["decimal_cross_level_uncovered!"]),
            # Refused by the record stream, then run in Python on the prime stream.
            ("Z[1/0] hcns", lambda: _take(lambda: gc.iter_coprime_hcns(0), 3), ["record_stream!"]),
            (
                "Z[1/(2**64 + 1)] hcns",
                lambda: _take(lambda: gc.iter_coprime_hcns(2**64 + 1), 10),
                ["record_stream!", "prime_stream"],
            ),
            ("hcns, float limit", lambda: list(gc.iter_hcns(limit=1e6)), ["record_stream!", "prime_stream"]),
            ("hcns, include_one=1", lambda: _take(lambda: gc.iter_hcns(include_one=1), 10), ["record_stream!", "prime_stream"]),
        ]
        for name, fn, kernels in cases:
            calls, _ = self.compare(fn)
            self.assertEqual(calls, kernels, name)

    def test_refusing_kernels_leave_the_python_result(self) -> None:
        for name, fn, _ in GENERATOR_CASES:
            with _backend.force_stdlib():
                expected = _outcome(fn)
            with _backend.force_backend("rust"):
                refusing = _Refusing(_backend.native(), CONTRACT8_KERNELS)
                with mock.patch.object(_backend, "native", return_value=refusing):
                    got = _outcome(fn)
            self.assertEqual(got, expected, name)

    def test_streams_that_fail_midway_hand_over_to_python(self) -> None:
        # The Python generator yields the terms after those the stream already gave.
        for fail_at in (1, 2, 3, 7):
            for name, fn, _ in GENERATOR_CASES:
                with _backend.force_stdlib():
                    expected = _outcome(fn)
                with _backend.force_backend("rust"):
                    failing = _FailingStreams(_backend.native(), fail_at)
                    with mock.patch.object(_backend, "native", return_value=failing):
                        got = _outcome(fn)
                self.assertEqual(got, expected, f"{name}, failing at call {fail_at}")

    def test_generators_stay_lazy(self) -> None:
        # Nothing runs, and nothing is checked, before the first item is asked for.
        with _backend.force_backend("rust"):
            recorder = _Recorder(_backend.native())
            with mock.patch.object(_backend, "native", return_value=recorder):
                pending = [
                    gpr.iter_primes(segment_size=1),
                    gpr.iter_k_almost_primes(0),
                    gr.iter_z_inv_b_primes(1),
                    gc.iter_tau_r_records(0),
                    gpr.iter_semiprimes(),
                    gc.iter_hcns(),
                ]
                self.assertEqual(recorder.calls, [])
                for gen in pending[:4]:
                    with self.assertRaises(ValueError):
                        next(gen)
                self.assertEqual((next(pending[4]), next(pending[5])), (4, 1))
            self.assertEqual(recorder.calls, ["almost_prime_stream", "record_stream"])


CONTRACT9_KERNELS = frozenset(
    {
        "rad",
        "rad_lcm",
        "power_residue",
        "format_in_base",
        "rad_window",
        "rad_lcm_window",
        "power_residue_window",
        "pad_const_digits",
        "pad_linear_digits",
        "cross_pad_digits",
        "hex_combine_digits",
        "staircase_digits",
        "radical_embed_digits",
    }
)
_LONG = op_batches.WINDOW_MIN_LENGTH


def _drain(make: Callable[[], Any]) -> list[Any]:
    """The items of the iterator ``make()`` and, if it raises, the exception type and message."""
    items: list[Any] = []
    try:
        for item in make():
            items.append(item)
    except Exception as exc:  # type and message are what is compared
        items.append(("error", type(exc), str(exc)))
    return items


class _MyList(list):  # type: ignore[type-arg]
    """A list subclass, whose items could come from Python code: read term by term."""


# Calls of the operators and the kernels they forward to under the rust backend.
OPERATOR_CASES: list[tuple[str, Callable[[], Any], list[str]]] = [
    ("rad", lambda: op.rad(2**20 * 3**10 * 1_000_003), ["rad"]),
    ("rad_sequence, range", lambda: list(op.rad_sequence(range(1, 200))), ["rad_window"] * 3),
    ("rad_sequence, list", lambda: list(op.rad_sequence([12, 18, 2**65, *range(30, 50)])), ["rad_window"] * 2),
    ("rad_sequence, short list", lambda: list(op.rad_sequence([12, 300, 2**40])), ["rad", "rad"]),
    ("rad_sequence, iterator", lambda: list(op.rad_sequence(iter(range(120, 140)))), ["rad"] * 12),
    ("diag_rad, lists", lambda: list(op.diag_rad(list(range(1, 40)), tuple(range(10**6, 10**6 + 40)))), ["rad_lcm_window"]),
    ("diag_rad, iterators", lambda: list(op.diag_rad(iter([2**40, 3]), iter([2**40 + 1, 5]))), ["rad_lcm"]),
    ("iter_modular_residue, range", lambda: list(op.iter_modular_residue(range(1, 100), base=10)), ["power_residue_window"] * 2),
    (
        "iter_modular_residue, iterator",
        lambda: list(op.iter_modular_residue(iter([5_000, 7, 10**12]), base=3)),
        ["power_residue", "power_residue"],
    ),
    ("extinction_mask, tuple", lambda: list(op.extinction_mask(tuple(range(1, 50)), base=10)), ["power_residue_window"]),
    ("modular_power_residue", lambda: op.modular_power_residue(10**9 + 7, base=3), ["power_residue"]),
    ("normalized_residue_fraction", lambda: op.normalized_residue_fraction(2**40 + 15), ["power_residue"]),
    ("mobius_teichmuller_antiseq", lambda: op.mobius_teichmuller_antiseq(10**6, base=10), ["power_residue"]),
    ("format_in_base", lambda: op.format_in_base(2**100, 16), ["format_in_base"]),
    ("format_in_base, base 10", lambda: op.format_in_base(2**100, 10), []),
    ("concat_digits", lambda: op.concat_digits(range(1, 1_000), max_digits=500), ["pad_const_digits"]),
    ("concat_digits, iterator", lambda: op.concat_digits(iter(range(1, 50))), []),
    ("pad_const", lambda: op.pad_const([3, 1, 4, 1, 5], 2, base=7), ["pad_const_digits"]),
    ("pad_linear", lambda: op.pad_linear(range(1, 30), max_digits=200), ["pad_linear_digits"]),
    ("pad_linear, huge gaps", lambda: op.pad_linear(range(1, 5), start_zeros=2**63, step=2**63, max_digits=10), ["pad_linear_digits"]),
    ("cross_pad", lambda: op.cross_pad(range(1, 40), [j % 5 for j in range(40)], cap_zeros=3), ["cross_pad_digits"]),
    ("hex_combine", lambda: op.hex_combine(range(10, 60), [1] * 50, range(1, 51)), ["hex_combine_digits"]),
    ("staircase_digits", lambda: op.staircase_digits(range(1, 1_000), terms=100), ["staircase_digits"]),
    ("radical_embed_digits", lambda: op.radical_embed_digits(2 * 3 * 5 * 7 * 101), ["radical_embed_digits"]),
    ("radical_embed_digits, min_primes", lambda: op.radical_embed_digits(1, min_primes=20, base=16), ["radical_embed_digits"]),
    # Arbitrary gap functions run in Python, and so do the operators whose every step
    # costs less than a call.
    ("pad_func", lambda: op.pad_func(range(1, 30), lambda j: j % 3), []),
    ("interleave", lambda: list(op.interleave(range(40), range(40))), []),
    ("diag_add", lambda: list(op.diag_add(range(40), range(40))), []),
    ("diag_mul", lambda: list(op.diag_mul(range(40), range(40))), []),
    ("engel_dual_digits", lambda: op.engel_dual_digits(range(2, 30)), []),
]

# Arguments that no kernel takes, or elements that a kernel stops at.
OUTSIDE_CASES: list[tuple[str, Callable[[], Any], list[str]]] = [
    ("rad of 2**64", lambda: op.rad(2**64), []),
    ("rad of True", lambda: op.rad(True), []),
    ("rad of 10.0", lambda: op.rad(10.0), []),
    ("power residue of 2**64 + 1", lambda: op.modular_power_residue(2**64 + 1), []),
    ("power residue, base 2**64", lambda: op.modular_power_residue(10**6, base=2**64), []),
    ("format_in_base of True", lambda: op.format_in_base(True, 2), []),
    ("format_in_base, base 16.0", lambda: op.format_in_base(10**6, 16.0), []),  # type: ignore[arg-type]
    ("rad_sequence, list subclass", lambda: list(op.rad_sequence(_MyList(range(1, 40)))), []),
    # A range of more than sys.maxsize elements has no len(): one term at a time.
    ("rad_sequence, range past sys.maxsize", lambda: list(islice(op.rad_sequence(range(1, 2**70)), 40)), []),
    ("concat_digits, range past sys.maxsize", lambda: op.concat_digits(range(1, 2**70), max_digits=60), []),
    ("staircase_digits, range past sys.maxsize", lambda: op.staircase_digits(range(1, 2**70), terms=20), []),
    ("rad_sequence, element past 64 bits", lambda: list(op.rad_sequence([*range(1, 20), 2**64 + 2])), ["rad_window"]),
    ("iter_modular_residue, base 2**70", lambda: list(op.iter_modular_residue(range(1, 40), base=2**70)), []),
    ("iter_modular_residue, base 2.0", lambda: _drain(lambda: op.iter_modular_residue(range(1, 40), base=2.0)), []),  # type: ignore[arg-type]
    # One term at a time: the products from 12 * 12 on reach the scalar kernel.
    ("diag_rad, one iterator", lambda: list(op.diag_rad(list(range(1, 40)), iter(range(1, 40)))), ["rad"] * 28),
    ("concat_digits, list subclass", lambda: op.concat_digits(_MyList(range(1, 40))), []),
    ("concat_digits, max_terms True", lambda: op.concat_digits([1, 2], max_terms=True), []),
    ("concat_digits, base 10.0", lambda: op.concat_digits(range(5), base=10.0), []),  # type: ignore[arg-type]
    ("concat_digits, element past 64 bits", lambda: op.concat_digits([1, 2**64, 3]), ["pad_const_digits!"]),
    ("concat_digits, element 2.5", lambda: op.concat_digits([1, 2.5, 3]), ["pad_const_digits!"]),  # type: ignore[list-item]
    ("concat_digits, element True", lambda: op.concat_digits([1, True, 3]), ["pad_const_digits!"]),
    ("pad_const, 2**64 zeros", lambda: op.pad_const(range(5), 2**64, max_digits=40), []),
    ("pad_const, negative max_digits", lambda: op.pad_const(range(5), 1, max_digits=-1), []),
    ("cross_pad, negative zeros", lambda: op.cross_pad([1, 2, 3], [1, -1]), ["cross_pad_digits!"]),
    ("cross_pad, zeros past 64 bits", lambda: op.cross_pad([1, 2, 3], [1, 2**64], cap_zeros=4), ["cross_pad_digits!"]),
    ("hex_combine, string term", lambda: op.hex_combine([1, "x", 3], [0, 0], [5, 5, 5]), ["hex_combine_digits!"]),  # type: ignore[list-item]
    ("hex_combine, string term read", lambda: op.hex_combine([1, "x"], [0], [5, 5], max_terms=1), ["hex_combine_digits!"]),  # type: ignore[list-item]
    ("hex_combine, negative term", lambda: op.hex_combine([7, -7], [0], [5, 5]), ["hex_combine_digits!"]),
    ("staircase_digits, zero", lambda: op.staircase_digits([1, 0, 5]), ["staircase_digits!"]),
    ("staircase_digits, zero past the terms", lambda: op.staircase_digits([1, 0, 5], terms=1), ["staircase_digits"]),
    ("radical_embed_digits of 2**64", lambda: op.radical_embed_digits(2**64), []),
    ("radical_embed_digits, min_primes -3", lambda: op.radical_embed_digits(10, min_primes=-3), []),
]

# Lazy operators whose terms raise partway: the terms before, then the Python exception.
RAISING_CASES: list[tuple[str, Callable[[], Any]]] = [
    ("rad_sequence, zero", lambda: op.rad_sequence([*range(5, 30), 0, 7])),
    ("rad_sequence, negative range", lambda: op.rad_sequence(range(-3, 30))),
    ("rad_sequence, string", lambda: op.rad_sequence([*range(4, 30), "x"])),
    ("rad_sequence, float", lambda: op.rad_sequence([*range(4, 30), 2.5, 9])),
    ("iter_modular_residue, zero", lambda: op.iter_modular_residue([*range(3, 30), 0, 5], base=2)),
    ("iter_modular_residue, base 0", lambda: op.iter_modular_residue(range(1, 40), base=0)),
    ("iter_modular_residue, 2**70", lambda: op.iter_modular_residue([*range(1, 30), 2**70, 5], base=3)),
    ("iter_modular_residue, bool", lambda: op.iter_modular_residue([*range(1, 30), True, 5], base=3)),
    ("diag_rad, negative pair", lambda: op.diag_rad([*range(1, 30), -3], [*range(1, 30), -5])),
    ("diag_rad, negative product", lambda: op.diag_rad([*range(1, 30), -3], [*range(1, 30), 5])),
    ("extinction_mask, -1", lambda: op.extinction_mask([*range(4, 30), -1], base=2)),
]


class _Windows:
    """Wraps the native module and records ``(start, count)`` of every window call."""

    def __init__(self, module: Any) -> None:
        self._module = module
        self.windows: list[tuple[int, int]] = []

    def __getattr__(self, name: str) -> Any:
        target = getattr(self._module, name)
        if not name.endswith("_window"):
            return target

        def call(*args: Any) -> Any:
            arity = 2 if name == "rad_lcm_window" else 1
            self.windows.append((args[arity], args[arity + 1]))
            return target(*args)

        return call


@RUST_ONLY
class TestContract9Dispatch(DispatchCase):
    def test_operators_forward(self) -> None:
        for name, fn, kernels in OPERATOR_CASES:
            self.assertEqual(self.check(fn), kernels, name)

    def test_scalars_start_at_their_thresholds(self) -> None:
        cases: list[tuple[str, Callable[[int], Any], int]] = [
            ("rad", op.rad, op_arith.RAD_NATIVE_MIN),
            ("power_residue", op.modular_power_residue, op_mod.POW_NATIVE_MIN),
        ]
        for base in (2, 3, 16, 36):
            smallest = base ** (op_pos.FORMAT_NATIVE_MIN_DIGITS - 1)
            cases.append(("format_in_base", functools.partial(op.format_in_base, base=base), smallest))
        for kernel, fn, smallest in cases:
            self.assertEqual(self.check(fn, smallest - 1), [], f"{kernel} below {smallest}")
            for n in (smallest, smallest + 1):
                self.assertEqual(self.check(fn, n), [kernel], f"{kernel} at {n}")

    def test_windows_start_at_their_smallest_length(self) -> None:
        cases: list[tuple[str, Callable[[int], Any]]] = [
            ("rad_window", lambda n: list(op.rad_sequence(range(1, n + 1)))),
            ("rad_lcm_window", lambda n: list(op.diag_rad(range(1, n + 1), [3] * n))),
            ("power_residue_window", lambda n: list(op.iter_modular_residue(list(range(1, n + 1))))),
        ]
        for kernel, fn in cases:
            self.assertEqual(self.check(fn, _LONG - 1), [], f"{kernel} below {_LONG}")
            self.assertEqual(self.check(fn, _LONG), [kernel], f"{kernel} at {_LONG}")

    def test_arguments_outside_the_kernels_run_in_python(self) -> None:
        for name, fn, kernels in OUTSIDE_CASES:
            calls, _ = self.compare(fn)
            self.assertEqual(calls, kernels, name)

    def test_terms_that_raise_keep_the_python_exception(self) -> None:
        for name, make in RAISING_CASES:
            with _backend.force_stdlib():
                expected = _drain(make)
            with _backend.force_backend("rust"):
                self.assertEqual(_drain(make), expected, name)

    def test_refusing_kernels_leave_the_python_result(self) -> None:
        cases = [(name, fn) for name, fn, _ in OPERATOR_CASES + OUTSIDE_CASES]
        cases += [(name, functools.partial(_drain, make)) for name, make in RAISING_CASES]
        for name, fn in cases:
            with _backend.force_stdlib():
                expected = _outcome(fn)
            with _backend.force_backend("rust"):
                refusing = _Refusing(_backend.native(), CONTRACT9_KERNELS)
                with mock.patch.object(_backend, "native", return_value=refusing):
                    got = _outcome(fn)
            self.assertEqual(got, expected, name)

    def test_lazy_operators_keep_the_generator_protocol(self) -> None:
        makers: list[Callable[[], Any]] = [
            lambda: op.rad_sequence(list(range(4, 40))),
            lambda: op.rad_sequence(range(1, 10**6)),
            lambda: op.rad_sequence([4, 6, 8, 9, 10]),
            lambda: op.diag_rad(list(range(2, 40)), tuple(range(5, 43))),
            lambda: op.iter_modular_residue(range(1, 100), base=10),
            lambda: op.extinction_mask(tuple(range(4, 40))),
        ]
        for make in makers:
            with _backend.force_stdlib():
                expected = _protocol(make)
            with _backend.force_backend("rust"):
                self.assertEqual(_protocol(make), expected)
                refusing = _Refusing(_backend.native(), CONTRACT9_KERNELS)
                with mock.patch.object(_backend, "native", return_value=refusing):
                    self.assertEqual(_protocol(make), expected)

    def test_iterators_are_read_one_term_at_a_time(self) -> None:
        def counted(log: list[int]) -> Any:
            for n in range(1_000, 10**6):
                log.append(n)
                yield n

        makers: list[Callable[[list[int], list[int]], Any]] = [
            lambda a, b: op.rad_sequence(counted(a)),
            lambda a, b: op.iter_modular_residue(counted(a), base=10),
            lambda a, b: op.extinction_mask(counted(a)),
            lambda a, b: op.diag_rad(counted(a), counted(b)),
        ]
        with _backend.force_backend("rust"):
            for make in makers:
                a: list[int] = []
                b: list[int] = []
                gen = make(a, b)
                self.assertEqual((a, b), ([], []))
                next(gen)
                next(gen)
                self.assertEqual(a, [1_000, 1_001])
                self.assertIn(b, ([], [1_000, 1_001]))

    def test_containers_are_read_in_growing_windows(self) -> None:
        with _backend.force_backend("rust"):
            recorder = _Windows(_backend.native())
            with mock.patch.object(_backend, "native", return_value=recorder):
                gen = op.rad_sequence(range(1, 10**9))
                self.assertEqual([next(gen) for _ in range(3)], [1, 2, 3])
                self.assertEqual(recorder.windows, [(0, 64)])
                recorder.windows.clear()
                list(op.rad_sequence(range(1, 1_001)))
                self.assertEqual(recorder.windows, [(0, 64), (64, 128), (192, 256), (448, 512), (960, 40)])
                recorder.windows.clear()
                # After an element the kernel refuses, the next window starts past it.
                list(op.iter_modular_residue([*range(1, 30), 2**70, *range(1, 200)]))
                self.assertEqual(recorder.windows, [(0, 64), (30, 128), (158, 71)])

    def test_lists_extended_while_iterating(self) -> None:
        # Items appended while a lazy operator runs are read, as by the Python loop: each
        # window reads the items present when it starts. The items pass 2**64 - 1 after
        # about 60 doublings, and Python computes those terms.
        def run() -> list[int]:
            items = list(range(2, 2 + _LONG))
            out: list[int] = []
            for value in op.rad_sequence(items):
                out.append(value)
                if len(items) < 200:
                    items.append(items[-1] * 2)
            return out

        calls = self.check(run)
        self.assertIn("rad_window", calls)
        self.assertEqual(set(calls), {"rad_window"})

    def test_operators_stay_lazy(self) -> None:
        # Nothing runs, and nothing is checked, before the first item is asked for.
        with _backend.force_backend("rust"):
            recorder = _Recorder(_backend.native())
            with mock.patch.object(_backend, "native", return_value=recorder):
                pending = [
                    op.rad_sequence([0] * _LONG),
                    op.iter_modular_residue(range(1, 40), base=0),
                    op.diag_rad([0] * _LONG, [1] * _LONG),
                    op.extinction_mask(range(1, 40), base=0),
                ]
                self.assertEqual(recorder.calls, [])
                for gen in pending:
                    with self.assertRaises(ValueError):
                        next(gen)
            self.assertEqual(recorder.calls, ["rad_window", "rad_lcm_window"])

    def test_auto_forwards_at_every_size(self) -> None:
        # The operators do not use gmpy2, so auto forwards wherever the rust backend does.
        for name, fn, kernels in OPERATOR_CASES:
            self.assertEqual(_calls_under("auto", fn), kernels, name)
            if _backend.HAS_GMPY2:
                self.assertEqual(_calls_under("gmpy2", fn), [], f"{name} on gmpy2")

    def test_parity_on_larger_inputs(self) -> None:
        primorial = 2 * 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29 * 31 * 37 * 41 * 43
        cases: list[tuple[str, Callable[[], Any]]] = [
            ("rad_sequence", lambda: list(op.rad_sequence(range(1, 20_000)))),
            ("rad_sequence, large terms", lambda: list(op.rad_sequence(range(2**34 + 1, 2**34 + 200)))),
            ("diag_rad", lambda: list(op.diag_rad(range(1, 5_000), list(range(5_000, 10_000))))),
            ("iter_modular_residue", lambda: list(op.iter_modular_residue(range(1, 20_000), base=10))),
            ("iter_modular_residue, large n", lambda: list(op.iter_modular_residue(range(2**50, 2**50 + 500), base=7))),
            ("concat_digits", lambda: op.concat_digits(range(1, 10**5), max_digits=10**5, base=7)),
            ("pad_linear", lambda: op.pad_linear(range(1, 2_000), max_terms=1_500)),
            ("cross_pad", lambda: op.cross_pad(range(1, 3_000), [j % 7 for j in range(3_000)], base=16)),
            ("hex_combine", lambda: op.hex_combine(range(1, 3_000), [j % 4 for j in range(3_000)], range(3_000))),
            ("staircase_digits", lambda: op.staircase_digits(range(1, 5_000), terms=4_000, base=3)),
            ("radical_embed_digits", lambda: op.radical_embed_digits(primorial * 997, min_primes=300)),
            ("format_in_base", lambda: op.format_in_base(7**5_000, 36)),
        ]
        for name, fn in cases:
            self.assertNotEqual(self.check(fn), [], name)


CONTRACT10_KERNELS = frozenset({"modular_thermometer", "pattern_radicals"})


class _Appending:
    """An element that appends ``extra`` to its list when compared with 1, and is skipped."""

    def __init__(self, items: list[Any], extra: Collection[int]) -> None:
        self.items = items
        self.extra = extra

    def __ge__(self, other: object) -> bool:
        self.items.extend(self.extra)
        return False


# Calls of the analyzers and the kernels they forward to under the rust backend.
ANALYZER_CASES: list[tuple[str, Callable[[], Any], list[str]]] = [
    ("thermometer, range", lambda: ms.analyze_modular_thermometer(range(1, 200)), ["modular_thermometer"]),
    (
        "thermometer, list near 2**40",
        lambda: ms.analyze_modular_thermometer(list(range(2**40, 2**40 + 30)), base=10),
        ["modular_thermometer"],
    ),
    (
        "thermometer, tuple, base 2**64 - 1",
        lambda: ms.analyze_modular_thermometer(tuple(range(3, 300, 7)), base=2**64 - 1),
        ["modular_thermometer"],
    ),
    ("thermometer, long sample", lambda: ms.analyze_modular_thermometer(range(1, 5_000), base=3), ["modular_thermometer"]),
    ("thermometer, short list", lambda: ms.analyze_modular_thermometer([5, 7, 9], base=2), []),
    ("detect_patterns, range", lambda: pf.detect_patterns(range(1, 200)), ["pattern_radicals"]),
    (
        "detect_patterns, list",
        lambda: pf.detect_patterns([4, 8, 16, *range(2**20, 2**20 + 40), 9, 27, 81], min_plateau_len=2),
        ["pattern_radicals"],
    ),
    (
        "detect_patterns, zeros and negatives",
        lambda: pf.detect_patterns([0, -4, *range(1, 30), -(2**70), 6, 12, 18]),
        ["pattern_radicals"],
    ),
    (
        "detect_patterns, element past 64 bits",
        lambda: pf.detect_patterns([*range(1, 30), 2**70, *range(30, 60)]),
        ["pattern_radicals"] * 2,
    ),
    ("detect_patterns, short list", lambda: pf.detect_patterns([12, 300, 2**40]), ["rad", "rad"]),
    ("detect_patterns, iterator", lambda: pf.detect_patterns(iter(range(120, 140))), ["rad"] * 12),  # type: ignore[arg-type]
    ("detect_patterns, terms only", lambda: pf.detect_patterns(cf_terms=[1, 2, 300, 1], engel_terms=[2, 2, 2, 5]), []),
]

# Arguments that no kernel takes, or elements that a kernel stops at.
ANALYZER_OUTSIDE_CASES: list[tuple[str, Callable[[], Any], list[str]]] = [
    ("thermometer, list subclass", lambda: ms.analyze_modular_thermometer(_MyList(range(1, 40))), []),
    ("thermometer, iterator", lambda: ms.analyze_modular_thermometer(iter(range(1, 40))), []),  # type: ignore[arg-type]
    ("thermometer, base 2**64", lambda: ms.analyze_modular_thermometer(range(1, 40), base=2**64), []),
    ("thermometer, base True", lambda: ms.analyze_modular_thermometer(range(1, 40), base=True), []),
    ("thermometer, base 2.0", lambda: ms.analyze_modular_thermometer(range(1, 40), base=2.0), []),  # type: ignore[arg-type]
    ("thermometer, base 0", lambda: ms.analyze_modular_thermometer(range(1, 40), base=0), []),
    ("thermometer, empty", lambda: ms.analyze_modular_thermometer([]), []),
    ("thermometer, zero", lambda: ms.analyze_modular_thermometer([*range(1, 30), 0, 5]), ["modular_thermometer!"]),
    ("thermometer, negative range", lambda: ms.analyze_modular_thermometer(range(-3, 30)), ["modular_thermometer!"]),
    (
        "thermometer, element past 64 bits",
        lambda: ms.analyze_modular_thermometer([*range(1, 30), 2**70 + 1]),
        ["modular_thermometer!"],
    ),
    ("thermometer, bool", lambda: ms.analyze_modular_thermometer([*range(1, 30), True]), ["modular_thermometer!"]),
    (
        "thermometer, string",
        lambda: ms.analyze_modular_thermometer([*range(1, 30), "x"]),  # type: ignore[list-item]
        ["modular_thermometer!"],
    ),
    ("detect_patterns, list subclass", lambda: pf.detect_patterns(_MyList(range(1, 40))), []),
    (
        "detect_patterns, string",
        lambda: pf.detect_patterns([*range(1, 30), "x", 5]),  # type: ignore[list-item]
        ["pattern_radicals"],
    ),
    (
        "detect_patterns, floats",
        lambda: pf.detect_patterns([*range(1, 30), 2.0, 12.5, *range(30, 50)]),  # type: ignore[list-item]
        ["pattern_radicals"] * 3,
    ),
    ("detect_patterns, bools", lambda: pf.detect_patterns([*range(1, 30), True, False, 7]), ["pattern_radicals"] * 3),
]


def _matrix_exports() -> tuple[str, str, str, str]:
    """The digest and the three exports of a small ``ExperimentMatrix``."""
    families = {
        "Primes": [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47],
        "PowersOf2": [2**k for k in range(1, 16)],
    }
    operators = {"M0": lambda seq: "".join(str(x) for x in seq)[:100]}
    report = ExperimentMatrix(families, operators).run(workers=1)
    return report.sha256, report.to_json(), report.to_markdown(), report.to_latex()


@RUST_ONLY
class TestContract10Dispatch(DispatchCase):
    def test_analyzers_forward(self) -> None:
        for name, fn, kernels in ANALYZER_CASES:
            self.assertEqual(self.check(fn), kernels, name)

    def test_analyzers_start_at_their_smallest_length(self) -> None:
        cases: list[tuple[str, Callable[[int], Any], int]] = [
            (
                "modular_thermometer",
                lambda n: ms.analyze_modular_thermometer(list(range(1, n + 1))),
                ms.THERMOMETER_NATIVE_MIN,
            ),
            ("pattern_radicals", lambda n: pf.detect_patterns(list(range(1, n + 1))), pf.RADICALS_NATIVE_MIN),
        ]
        for kernel, fn, smallest in cases:
            self.assertEqual(self.check(fn, smallest - 1), [], f"{kernel} below {smallest}")
            self.assertEqual(self.check(fn, smallest), [kernel], f"{kernel} at {smallest}")

    def test_arguments_outside_the_kernels_run_in_python(self) -> None:
        for name, fn, kernels in ANALYZER_OUTSIDE_CASES:
            calls, _ = self.compare(fn)
            self.assertEqual(calls, kernels, name)

    def test_refusing_kernels_leave_the_python_result(self) -> None:
        for name, fn, _ in ANALYZER_CASES + ANALYZER_OUTSIDE_CASES:
            with _backend.force_stdlib():
                expected = _outcome(fn)
            with _backend.force_backend("rust"):
                refusing = _Refusing(_backend.native(), CONTRACT10_KERNELS)
                with mock.patch.object(_backend, "native", return_value=refusing):
                    got = _outcome(fn)
            self.assertEqual(got, expected, name)

    def test_lists_changed_by_the_python_code_of_an_element(self) -> None:
        # An element that no window takes runs its Python code between two windows (here
        # a comparison that appends to the list): the next window reads the list as the
        # Python loop reads it.
        def run() -> Any:
            items: list[Any] = list(range(1, 40))
            items.append(_Appending(items, range(2**20, 2**20 + 30)))
            items.extend(range(40, 60))
            return pf.detect_patterns(items, min_plateau_len=2)

        self.assertEqual(self.check(run), ["pattern_radicals"] * 2)

    def test_auto_forwards_at_every_size(self) -> None:
        # The analyzers do not use gmpy2, so auto forwards wherever the rust backend does.
        for name, fn, kernels in ANALYZER_CASES:
            self.assertEqual(_calls_under("auto", fn), kernels, name)
            if _backend.HAS_GMPY2:
                self.assertEqual(_calls_under("gmpy2", fn), [], f"{name} on gmpy2")

    def test_parity_on_larger_inputs(self) -> None:
        cases: list[tuple[str, Callable[[], Any]]] = [
            ("thermometer", lambda: ms.analyze_modular_thermometer(range(1, 30_000), base=2)),
            ("thermometer, large n", lambda: ms.analyze_modular_thermometer(range(2**63, 2**63 + 3_000), base=10)),
            ("detect_patterns", lambda: pf.detect_patterns(range(1, 50_000), min_plateau_len=2)),
            (
                "detect_patterns, large terms",
                lambda: pf.detect_patterns(list(range(2**34 + 1, 2**34 + 100)), min_plateau_len=1),
            ),
        ]
        for name, fn in cases:
            self.assertNotEqual(self.check(fn), [], name)

    def test_experiment_matrix_is_the_same_on_every_backend(self) -> None:
        # The seismograph of each cell forwards its certified expansions to the kernels of
        # contract version 5: the cells, the SHA-256 digest and the JSON, Markdown and
        # LaTeX exports are those of the Python code.
        calls, expected = self.compare(_matrix_exports)
        self.assertEqual(expected[0], "ok")
        self.assertNotEqual(calls, [])
        self.assertEqual(_calls_under("auto", _matrix_exports), calls)


if HAS_HYPOTHESIS:

    def _intervals(bits: Any) -> Any:
        """Intervals of ``bits`` fractional bits, both signs, sometimes straddling zero."""

        def build(args: tuple[int, int, int, int]) -> io.BinInterval:
            k, sign, extra, width = args
            magnitude = (1 << (k + extra)) // 3 + extra
            lo = sign * magnitude
            return io.BinInterval(lo, lo + width, k)

        return st.tuples(
            bits,
            st.sampled_from([-1, 1]),
            st.integers(0, 64),
            st.one_of(st.integers(0, 8), st.integers(0, 2**40)),
        ).map(build)

    SIZES = st.one_of(
        st.sampled_from([0, 1, 255, 256, 257, 1023, 1024, 1025, 2047, 2048, 2049]),
        st.integers(0, 4200),
    )
    DIGITS = st.one_of(st.sampled_from([0, 1, 599, 600, 601]), st.integers(0, 900))

    def _tree_leaves() -> Any:
        return st.one_of(
            st.integers(-30, 30).map(lambda v: ("leaf", v)),
            st.fractions(min_value=-20, max_value=20, max_denominator=50).map(
                lambda q: ("leaf", q)
            ),
            st.sampled_from(["0.5", "-1.25", "3.14159", "2e-3", "-.75"]).map(
                lambda s: ("leaf", s)
            ),
        )

    def _tree_nodes(children: Any) -> Any:
        return st.one_of(
            st.tuples(st.sampled_from(["neg", "abs", "sqrt", "square"]), children),
            st.tuples(st.just("root"), children, st.integers(2, 5)),
            st.tuples(st.just("pow"), children, st.integers(-3, 4)),
            st.tuples(st.sampled_from(["add", "sub", "mul", "div"]), children, children),
        )

    TREES = st.recursive(_tree_leaves(), _tree_nodes, max_leaves=6)

    def _build(tree: Any) -> NLPReal:
        """A fresh ``NLPReal`` for ``tree`` (fresh caches on every call)."""
        op = tree[0]
        if op == "leaf":
            return NLPReal(tree[1])
        if op == "neg":
            return -_build(tree[1])
        if op == "abs":
            return abs(_build(tree[1]))
        if op == "sqrt":
            return sqrt(_build(tree[1]))
        if op == "square":
            x = _build(tree[1])
            return x * x
        if op == "root":
            return nth_root(_build(tree[1]), tree[2])
        if op == "pow":
            return _build(tree[1]) ** tree[2]
        a, b = _build(tree[1]), _build(tree[2])
        if op == "add":
            return a + b
        if op == "sub":
            return a - b
        if op == "mul":
            return a * b
        return a / b

    def _digits(tree: Any, n: int, rounding: str) -> str:
        return _build(tree).digits(n, rounding=rounding, max_digits=n + 100)  # type: ignore[arg-type]

    # A transcendental function of a leaf, combined with a second leaf. Deeper trees
    # could ask the Python reference for exp of a huge number, which never ends.
    TRANSCENDENTAL_TREES = st.tuples(
        st.sampled_from(["exp", "ln", "sin", "cos", "tan", "atan", "pow"]),
        _tree_leaves(),
        _tree_leaves(),
    )

    def _build_transcendental(tree: Any) -> NLPReal:
        op, a, b = tree
        x, y = _build(a), _build(b)
        if op == "exp":
            return exp(x) + y
        if op == "ln":
            return ln(abs(x) + Fraction(1, 9)) * y
        if op == "sin":
            return sin(x) - y
        if op == "cos":
            return cos(x * y)
        if op == "tan":
            return tan(x) + y
        if op == "atan":
            return atan(x / (abs(y) + 1))
        return (abs(x) + Fraction(1, 7)) ** y

    def _transcendental_digits(tree: Any, n: int, rounding: str) -> str:
        real = _build_transcendental(tree)
        return real.digits(n, rounding=rounding, max_digits=n + 100)  # type: ignore[arg-type]

    @RUST_ONLY
    class TestDispatchProperties(DispatchCase):
        @settings(max_examples=150, deadline=None)
        @given(_intervals(SIZES), _intervals(SIZES), SIZES)
        def test_binary_kernels(self, a: io.BinInterval, b: io.BinInterval, bits: int) -> None:
            self.check(io.iv_mul, a, b, bits)
            self.check(io.iv_div, a, b, bits)

        @settings(max_examples=150, deadline=None)
        @given(_intervals(SIZES), SIZES, st.integers(-6, 9), st.integers(1, 7))
        def test_unary_kernels(self, a: io.BinInterval, bits: int, exp: int, n: int) -> None:
            self.check(io.iv_sqrt, a, bits)
            self.check(io.iv_nth_root, a, n, bits)
            self.check(io.iv_pow_int, a, exp, min(bits, 1500))

        @settings(max_examples=100, deadline=None)
        @given(_intervals(st.integers(0, 3000)), DIGITS, st.sampled_from(["truncate", "floor", "ceil", "nearest"]))
        def test_decimal_kernels(self, a: io.BinInterval, digits: int, rounding: str) -> None:
            self.check(io.iv_to_decimal_bounds, a, digits)
            self.check(io.iv_to_decimal_rounded, a, digits, rounding)

        @settings(max_examples=150, deadline=None)
        @given(
            st.integers(-(2**3000), 2**3000),
            st.one_of(st.integers(-(2**2100), 2**2100), st.integers(-5, 5)),
            SIZES,
            st.integers(1, 9),
        )
        def test_integer_kernels(self, num: int, den: int, bits: int, k: int) -> None:
            self.check(io.div_floor, num, den)
            self.check(io.div_ceil, num, den)
            self.check(io.iroot_floor, abs(num), k)
            self.check(io.iroot_ceil, abs(num), k)
            self.check(io.iv_from_rational, num, den, bits)

        @settings(max_examples=200, deadline=None)
        @given(
            st.sampled_from(["engel", "pierce", "cf", "luroth"]),
            st.lists(st.one_of(st.integers(-2, 40), st.integers(2**60, 2**70)), max_size=30),
            st.booleans(),
        )
        def test_cylinders(self, kind: str, raw: list[int], repair: bool) -> None:
            terms = raw
            if repair:  # mostly valid prefixes; the raw lists are mostly invalid
                if kind == "engel":
                    terms = sorted(max(2, t) for t in raw)
                elif kind == "pierce":
                    terms = sorted({max(1, t) for t in raw})
                elif kind == "luroth":
                    terms = [max(2, t) for t in raw]
                else:
                    terms = raw[:1] + [max(1, t) for t in raw[1:]]
            self.check(getattr(dp, f"cylinder_from_{kind}"), terms)
            self.check(getattr(dp, f"predict_decimal_from_{kind}"), terms, max_digits=400)

        @settings(max_examples=200, deadline=None)
        @given(
            st.fractions(max_denominator=2**80),
            st.fractions(max_denominator=2**80),
            st.integers(0, 300),
        )
        def test_predictions(self, lo: Fraction, hi: Fraction, max_digits: int) -> None:
            self.check(dp.predict_decimal_from_rational_interval, lo, hi, max_digits=max_digits)
            self.check(dp.predict_decimal_from_rational_interval, lo, lo, max_digits=max_digits)
            near = lo + Fraction(1, 10**40 + 7)
            self.check(dp.predict_decimal_from_rational_interval, lo, near, max_digits=max_digits)

        @settings(max_examples=80, deadline=None)
        @given(TREES, st.sampled_from([3, 30, 300, 700, 1500]), st.sampled_from(["truncate", "floor", "ceil", "nearest"]))
        def test_lazy_real_digits(self, tree: Any, n: int, rounding: str) -> None:
            self.check(_digits, tree, n, rounding)

        @settings(max_examples=60, deadline=None)
        @given(
            TRANSCENDENTAL_TREES,
            st.sampled_from([3, 30, 300, 700]),
            st.sampled_from(["truncate", "floor", "ceil", "nearest"]),
        )
        def test_lazy_real_transcendentals(self, tree: Any, n: int, rounding: str) -> None:
            self.check(_transcendental_digits, tree, n, rounding)

        @settings(max_examples=120, deadline=None)
        @given(
            st.sampled_from(sorted(EXPANSION_KERNELS)),
            st.text(alphabet="0123456789", min_size=1, max_size=400),
            st.one_of(st.none(), st.integers(0, 80)),
        )
        def test_certified_expansions(self, algo: str, digits: str, max_terms: int | None) -> None:
            self.check(_certified, algo, digits, max_terms=max_terms)

        @settings(max_examples=120, deadline=None)
        @given(
            st.sampled_from(sorted(EXPANSION_KERNELS)),
            st.fractions(min_value=-3, max_value=3, max_denominator=2**70),
            st.fractions(min_value=0, max_value=1, max_denominator=2**70),
            st.one_of(st.none(), st.integers(1, 60)),
        )
        def test_certified_rational_intervals(
            self, algo: str, lo: Fraction, width: Fraction, max_terms: int | None
        ) -> None:
            hi = lo + width
            if lo == hi and algo in ("luroth", "greedy_egyptian"):
                # A rational Lüroth point may be periodic, and a greedy point's
                # denominators square at every step.
                max_terms = min(max_terms or 8, 8)
            self.check(_certified_rational, algo, lo, hi, max_terms=max_terms)



# Contract version 13: the codecs of the body of a .ceexp v3 container. to_ceexp encodes
# each block (the whole body when it has none), from_ceexp and CeexpReader decode them.
ENCODE_KERNEL = "encode_ceexp_terms"
DECODE_KERNEL = "decode_ceexp_terms"
CONTAINER_EXPANSIONS = {
    "luroth": "elias_gamma_luroth",
    "continued_fraction": "elias_gamma_cf",
    "engel": "varlen_zigzag",
}


def _container_certificate(expansion: str) -> Any:
    with _backend.force_stdlib():
        return ceexp.certify_expansion(expansion, ceexp.copeland_erdos_digits(400))


def _verified_blocks(payload: bytes) -> list[Any]:
    reader = ceexp.CeexpReader(payload)
    return [reader.verify_block(i) for i in range(reader.block_count)]


def _codec_calls(calls: list[str]) -> list[str]:
    return [call for call in calls if call.rstrip("!") in (ENCODE_KERNEL, DECODE_KERNEL)]


class TestContract13Dispatch(DispatchCase):
    def test_containers_forward_every_body_and_block(self) -> None:
        for expansion, codec in CONTAINER_EXPANSIONS.items():
            cert = _container_certificate(expansion)
            for block_size in (None, 7, len(cert.terms)):
                blocks = 1 if block_size is None else -(-len(cert.terms) // block_size)
                kwargs = {} if block_size is None else {"block_size": block_size}
                with self.subTest(expansion=expansion, block_size=block_size):
                    calls = self.check(ceexp.to_ceexp, cert, **kwargs)
                    self.assertEqual(_codec_calls(calls), [ENCODE_KERNEL] * blocks)
                    with _backend.force_stdlib():
                        payload = ceexp.to_ceexp(cert, **kwargs)
                    self.assertEqual(ceexp.from_ceexp(payload).terms, cert.terms)
                    calls = self.check(ceexp.from_ceexp, payload)
                    self.assertEqual(_codec_calls(calls), [DECODE_KERNEL] * blocks)
                    if block_size is not None:
                        calls = self.check(_verified_blocks, payload)
                        self.assertEqual(_codec_calls(calls), [DECODE_KERNEL] * blocks)
            self.assertEqual(ceexp.to_ceexp(cert, codec=codec), ceexp.to_ceexp(cert))

    def test_refused_codecs_fall_back_to_python(self) -> None:
        for expansion in CONTAINER_EXPANSIONS:
            cert = _container_certificate(expansion)
            with _backend.force_stdlib():
                payload = ceexp.to_ceexp(cert, block_size=9)
                expected = [_outcome(ceexp.to_ceexp, cert), _outcome(ceexp.from_ceexp, payload)]
            with _backend.force_backend("rust"):
                refusing = _Refusing(_backend.native(), (ENCODE_KERNEL, DECODE_KERNEL))
                with mock.patch.object(_backend, "native", return_value=refusing):
                    got = [_outcome(ceexp.to_ceexp, cert), _outcome(ceexp.from_ceexp, payload)]
            self.assertEqual(got, expected, expansion)

    def test_terms_that_are_not_ints_are_encoded_in_python(self) -> None:
        for terms in ((1, True, 2), [3, _SubInt(4)], (True, False)):
            calls = self.check(ce._encode_ceexp_terms, terms, "varlen_zigzag")
            self.assertEqual(calls, [ENCODE_KERNEL], terms)  # it returned None
        # The terms of a range or another sequence are not read by the bridge.
        self.assertEqual(self.check(ce._encode_ceexp_terms, range(2, 9), "elias_gamma_luroth"), [])

    def test_bodies_the_bridge_refuses_raise_the_python_errors(self) -> None:
        with _backend.force_stdlib():
            body = ce._encode_ceexp_terms((-3, 1, 2, 1, 1, 4, 257), "elias_gamma_cf")
        cases: list[tuple[Any, int, str]] = [
            (body, 8, "elias_gamma_cf"),
            (body + b"\x00", 7, "elias_gamma_cf"),
            (memoryview(body)[:-1], 7, "elias_gamma_cf"),
            (b"\xf0\x0a", 1, "varlen_zigzag"),
            (body, 7, "lzma"),
        ]
        for payload, count, codec in cases:
            calls, outcome = self.compare(ce._decode_ceexp_terms, payload, count, codec)
            self.assertEqual(outcome[0], "error", _brief((payload, count, codec)))
            self.assertEqual(calls, [f"{DECODE_KERNEL}!"])
        calls, outcome = self.compare(ce._encode_ceexp_terms, (2, 1), "elias_gamma_luroth")
        self.assertEqual((calls, outcome[:2]), ([f"{ENCODE_KERNEL}!"], ("error", ValueError)))


class _SubInt(int):
    pass


if __name__ == "__main__":
    unittest.main()
