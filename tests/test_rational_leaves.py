"""The leaves of ``NLPReal`` that are exact rationals (#513).

A real built from an ``int``, a ``Fraction`` or a decimal ``str`` keeps the two integers of its
value in an object with slots, where 4.2.0 kept a closure, its cells and their tuple. Its
intervals, and every expression built on it, are those of the closures of 4.2.0, which are the
oracle here, and an independent check with ``Fraction``. What pickle, copy, repr, subclasses and
weak references did, they still do: pickle refuses such a real, copy and deepcopy share its leaf.
"""

from __future__ import annotations

import copy
import enum
import gc
import pickle
import sys
import tracemalloc
import unittest
import weakref
from collections.abc import Callable
from fractions import Fraction
from typing import Any

from ceexp import _backend
from ceexp.compute import NLPReal, atan, cos, e, exp, ln, ln2, nth_root, pi, sin, sqrt, zeta
from ceexp.compute.interval_ops import BinInterval, iv_from_int, iv_from_rational

BITS = (0, 1, 2, 15, 16, 63, 64, 200, 1023, 4096, 4097, 20_000)


class _Int(int):
    pass


class _Enum(enum.IntEnum):
    FIVE = 5


class _Fraction(Fraction):
    pass


VALUES: dict[str, Any] = {
    "0": 0,
    "1": 1,
    "-1": -1,
    "5": 5,
    "-7": -7,
    "2**64 - 1": 2**64 - 1,
    "-2**200": -(2**200),
    "10**300 + 7": 10**300 + 7,
    "int subclass": _Int(12),
    "IntEnum": _Enum.FIVE,
    "0/1": Fraction(0),
    "5/1": Fraction(5),
    "1/3": Fraction(1, 3),
    "-22/7": Fraction(-22, 7),
    "2**-300": Fraction(1, 2**300),
    "big": Fraction(3**400 + 1, 7**350),
    "Fraction subclass": _Fraction(-3, 8),
    "'0.125'": "0.125",
    "'-3.5e-10'": "-3.5e-10",
    "'1e50'": "1e50",
    "'0'": "0",
    "'0.' and 60 digits": "0." + "20040008000016" * 4 + "7",
}


def old_leaf(value: Any) -> NLPReal:
    """The real of ``value`` with the leaf of 4.2.0: a closure over its integers."""
    x = NLPReal(value)
    if isinstance(value, int):
        n_val = value

        def _int_bound(bits: int) -> BinInterval:
            return iv_from_int(n_val, bits)

        x._bound = _int_bound
    else:
        q = value if isinstance(value, Fraction) else x.exact_rational
        assert q is not None
        num, den = q.numerator, q.denominator

        def _frac_bound(bits: int) -> BinInterval:
            return iv_from_rational(num, den, bits)

        x._bound = _frac_bound
    return x


# Expressions of two rational leaves: each operation of the DAG, with irrational operands beside.
EXPRESSIONS: dict[str, Callable[[NLPReal, NLPReal], NLPReal]] = {
    "a + pi": lambda a, b: a + pi,
    "e - a": lambda a, b: e - a,
    "a * pi + b * ln2": lambda a, b: a * pi + b * ln2,
    "-(a + pi)": lambda a, b: -(a + pi),
    "abs(a - pi)": lambda a, b: abs(a - pi),
    "pi / (a + 10**9)": lambda a, b: pi / (a + 10**9),
    "(b + pi) ** 3": lambda a, b: (b + pi) ** 3,
    "(pi + a * a) ** b": lambda a, b: (pi + a * a) ** b,
    "sqrt(a * a + pi)": lambda a, b: sqrt(a * a + pi),
    "nth_root(e + b * b, 5)": lambda a, b: nth_root(e + b * b, 5),
    "exp(a / 10**400)": lambda a, b: exp(a / 10**400),
    "ln(a * a + 1)": lambda a, b: ln(a * a + 1),
    "sin(b) + cos(b)": lambda a, b: sin(b) + cos(b),
    "atan(a)": lambda a, b: atan(a),
}


def old_expression(name: str, a: Any, b: Any) -> NLPReal:
    return EXPRESSIONS[name](old_leaf(a), old_leaf(b))


class IntervalTests(unittest.TestCase):
    def test_every_interval_is_that_of_the_closures(self) -> None:
        for backend in _backend.available_backends():
            with _backend.force_backend(backend):
                for name, value in VALUES.items():
                    old, exact = old_leaf(value), NLPReal(value).exact_rational
                    assert exact is not None
                    for bits in BITS:
                        with self.subTest(backend=backend, value=name, bits=bits):
                            new = NLPReal(value)
                            iv = new.interval(bits)
                            expected = old._bound(bits)
                            self.assertEqual((iv.lo, iv.hi, iv.bits), (expected.lo, expected.hi, expected.bits))
                            self.assertIs(type(iv), BinInterval)
                            self.assertEqual(new._bound(bits), expected)
                            # Independently: the tightest dyadic interval of the value.
                            self.assertLessEqual(Fraction(iv.lo, 1 << bits), exact)
                            self.assertLessEqual(exact, Fraction(iv.hi, 1 << bits))
                            self.assertLessEqual(iv.hi - iv.lo, 0 if exact.denominator & (exact.denominator - 1) == 0 and exact.denominator.bit_length() <= bits + 1 else 1)

    def test_the_cache_grows_and_answers_as_before(self) -> None:
        for name, value in VALUES.items():
            with self.subTest(value=name):
                new, old = NLPReal(value), old_leaf(value)
                for bits in (64, 10, 300, 299, 5000, 0, 5001):
                    self.assertEqual(new.interval(bits), old.interval(bits))
                    self.assertEqual(new._cache_iv, old._cache_iv)
                with self.assertRaisesRegex(ValueError, "bits must be non-negative"):
                    new.interval(-1)

    def test_expressions_of_rational_leaves(self) -> None:
        for name in EXPRESSIONS:
            for a, b in ((3, Fraction(1, 3)), (Fraction(-22, 7), 2), ("0.125", 5), (10**30 + 1, "2.5")):
                with self.subTest(expression=name, a=str(a)[:20], b=str(b)):
                    new, old = EXPRESSIONS[name](NLPReal(a), NLPReal(b)), old_expression(name, a, b)
                    for bits in (16, 200, 1000):
                        self.assertEqual(new.interval(bits), old.interval(bits))
                    self.assertEqual(new.digits(60), old.digits(60))

    def test_deep_graphs(self) -> None:
        # Past 64 operations the stack of _evaluate reads the leaves; before it, NLPReal.interval.
        for depth in (1, 63, 64, 65, 200, 1500):
            with self.subTest(depth=depth):
                new, old = sqrt(2), sqrt(2)
                for i in range(depth):
                    q = Fraction(1, i + 2) if i % 3 else i
                    new, old = new + q, old + old_leaf(q)
                for bits in (80, 200):
                    self.assertEqual(new.interval(bits), old.interval(bits))


class ProtocolTests(unittest.TestCase):
    def reals(self) -> dict[str, NLPReal]:
        out = {name: NLPReal(value) for name, value in VALUES.items()}
        out |= {"a copy": NLPReal(NLPReal(3)), "labelled": NLPReal(Fraction(1, 3), label="third"), "pi + 1": pi + 1, "sqrt(2)": sqrt(2)}
        return out

    def test_pickle_refuses_a_real_built_from_a_rational(self) -> None:
        # From protocol 2 the error is that of a local object, as for the closures of 4.2.0:
        # AttributeError up to Python 3.13, PicklingError from 3.14. Protocols 0 and 1 refuse the
        # slots of every NLPReal. Reals without a rational leaf still have a pickle.
        local = (AttributeError, pickle.PicklingError)
        for name, x in self.reals().items():
            for protocol in range(pickle.HIGHEST_PROTOCOL + 1):
                with self.subTest(real=name, protocol=protocol):
                    if protocol < 2:
                        self.assertRaisesRegex(TypeError, "__slots__", pickle.dumps, x, protocol)
                    else:
                        self.assertRaisesRegex(local, "local object", pickle.dumps, x, protocol)
        for name, x in {"pi": pi, "pi + e": pi + e}.items():
            with self.subTest(real=name):
                self.assertEqual(pickle.loads(pickle.dumps(x)).digits(40), x.digits(40))
        self.assertRaisesRegex(local, "local object", pickle.dumps, zeta(3))

    def test_copies_share_the_leaf(self) -> None:
        for name, x in self.reals().items():
            for how, y in (("copy", copy.copy(x)), ("deepcopy", copy.deepcopy(x)), ("constructor", NLPReal(x))):
                with self.subTest(real=name, how=how):
                    self.assertIs(type(y), NLPReal)
                    self.assertEqual(repr(y), repr(x))
                    self.assertEqual(y.interval(150), x.interval(150))
                    self.assertEqual(y.exact_rational, x.exact_rational)
                    if x._op is None:
                        self.assertIs(y._bound, x._bound)

    def test_repr_and_slots(self) -> None:
        self.assertEqual(repr(NLPReal(3)), "NLPReal(Fraction(3, 1))")
        self.assertEqual(repr(NLPReal("0.125")), "NLPReal(Fraction(1, 8))")
        self.assertEqual(repr(NLPReal(_Fraction(-3, 8))), "NLPReal(_Fraction(-3, 8))")
        # _ball and _wave, since #556: the value of the native module, and what a sine and a cosine share.
        self.assertEqual(
            NLPReal.__slots__, ("_ball", "_bound", "_cache_iv", "_exact_rational", "_label", "_op", "_wave")
        )
        self.assertIs(NLPReal(_Fraction(-3, 8)).exact_rational.__class__, _Fraction)

    def test_subclasses_and_weak_references(self) -> None:
        class Sub(NLPReal):
            pass

        self.assertRaises(TypeError, weakref.ref, NLPReal(3))
        x = Sub(Fraction(1, 3))
        self.assertIs(type(copy.copy(x)), Sub)
        self.assertIs(type(copy.deepcopy(x)), Sub)
        self.assertEqual(x.interval(64), NLPReal(Fraction(1, 3)).interval(64))
        ref = weakref.ref(x)
        self.assertIs(ref(), x)
        del x
        gc.collect()
        self.assertIsNone(ref())

    def test_wrong_values_are_refused_as_before(self) -> None:
        self.assertRaisesRegex(TypeError, "bool is not accepted", NLPReal, True)
        self.assertRaisesRegex(TypeError, "does not accept 'float'", NLPReal, 0.5)
        self.assertRaisesRegex(ValueError, "invalid decimal literal", NLPReal, "1/3")


class MemoryTests(unittest.TestCase):
    def peak(self, build: Callable[[], object]) -> int:
        gc.collect()
        tracemalloc.start()
        try:
            held = build()
            return tracemalloc.get_traced_memory()[1]
        finally:
            tracemalloc.stop()
            del held

    def test_ten_thousand_scalars(self) -> None:
        # 4.2.0 peaked at 4.3 MB (int), 3.8 MB (Fraction) and 4.2 MB (str).
        fractions = [Fraction(i, 7) for i in range(10_000)]
        self.assertLess(self.peak(lambda: [NLPReal(i) for i in range(10_000)]), 2.3e6)
        self.assertLess(self.peak(lambda: [NLPReal(q) for q in fractions]), 1.6e6)
        self.assertLess(self.peak(lambda: [NLPReal("0.125") for _ in range(10_000)]), 2.3e6)

    def test_a_graph_of_ten_thousand_sums(self) -> None:
        def build() -> NLPReal:
            x = sqrt(2)
            for i in range(10_000):
                x = x + Fraction(1, i + 2)
            return x

        # 4.2.0 peaked at 5.6 MB.
        self.assertLess(self.peak(build), 4.2e6)


if __name__ == "__main__":
    sys.exit(unittest.main())
