"""``NLPReal.digits`` on balls (#443).

From 4,096 bits on, ``digits`` evaluates the DAG of an expression once as a straight-line program
of balls in ``ceexp-core`` (contract 14) and certifies its digits from the interval of the result,
widened by its own width and one unit. When the balls do not certify them, the intervals of 4.1.0
run from the same precision, and decide and raise as before.

Every test compares ``digits`` with the intervals alone (``_BALL_MIN_BITS`` raised past any
precision), each path on fresh nodes: the texts, and the type and message of every exception, on
expressions of every operation, on 360 reals near decimal boundaries in the four rounding modes,
on expressions that the balls cannot take, and at depths past the recursion limit. ``interval``
and its caches never see the balls.
"""

from __future__ import annotations

import math
import unittest
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from fractions import Fraction
from typing import Any
from unittest import mock

from ceexp import _backend
from ceexp.compute import (
    NLPReal,
    atan,
    cos,
    e,
    exp,
    ln,
    ln2,
    nth_root,
    pi,
    sin,
    sqrt,
    tan,
    zeta,
)
from ceexp.compute import real
from ceexp.compute.interval_ops import BinInterval, iv_from_rational

RUST_ONLY = unittest.skipUnless(_backend.HAS_RUST, "ceexp-core is not installed")
MODES = ("truncate", "floor", "ceil", "nearest")


@contextmanager
def intervals_only() -> Iterator[None]:
    """``digits`` as in 4.1.0: no precision reaches the balls."""
    with mock.patch.object(real, "_BALL_MIN_BITS", 1 << 62):
        yield


@contextmanager
def ball_calls() -> Iterator[list[int]]:
    """The working precision of every evaluation of a program of balls."""
    calls: list[int] = []
    original = _backend.call_native

    def counting(name: str, *args: Any) -> Any:
        if name == "ball_program_interval":
            calls.append(args[2])
        return original(name, *args)

    with mock.patch.object(_backend, "call_native", counting):
        yield calls


def outcome(make: Callable[[], NLPReal], d: int, rounding: str, *, balls: bool) -> str:
    """The text of ``make().digits(d)`` on fresh nodes, or the type and message of its exception."""
    try:
        x = make()
        if balls:
            return x.digits(d, rounding=rounding)  # type: ignore[arg-type]
        with intervals_only():
            return x.digits(d, rounding=rounding)  # type: ignore[arg-type]
    except (ArithmeticError, ValueError, real.PrecisionLimitError) as exc:
        return f"{type(exc).__name__}: {exc}"


def through_balls(make: Callable[[], NLPReal], d: int, rounding: str) -> tuple[str, bool]:
    """``outcome(..., balls=True)``, and whether the balls certified it (their interval stays on
    the root)."""
    try:
        x = make()
        text = x.digits(d, rounding=rounding)  # type: ignore[arg-type]
    except (ArithmeticError, ValueError, real.PrecisionLimitError) as exc:
        return f"{type(exc).__name__}: {exc}", False
    return text, type(x._cache_iv) is real._BallEnclosure


def offset(k: int) -> NLPReal:
    """About ``2^-k``: ``exp`` of an integer, which the intervals of 4.1.0 resolve as the balls do."""
    return exp(-((k * 693_147_180_559_945) // 10**15))


def first_bits(d: int) -> int:
    """The first precision of ``digits(d)``."""
    return (d * 3322) // 1000 + 16 + 32


EXPRESSIONS: dict[str, Callable[[], NLPReal]] = {
    # The two expressions of benchmarks/bench_native_dispatch.py.
    "sqrt(2) + 3^(1/3) / 7": lambda: sqrt(2) + nth_root(3, 3) / 7,
    "(sqrt(2) sqrt(3) - 1/3)^3 / 5^(1/5)": lambda: (sqrt(2) * sqrt(3) - Fraction(1, 3)) ** 3
    / nth_root(5, 5),
    "pi e - ln2": lambda: pi * e - ln2,
    "exp(sin(1/3)) atan(7/5)": lambda: exp(sin(Fraction(1, 3))) * atan(Fraction(7, 5)),
    "ln(10) / cos(1) + tan(1/2)": lambda: ln(10) / cos(1) + tan(Fraction(1, 2)),
    "|1 - pi|^-3": lambda: abs(1 - pi) ** -3,
    "-(sqrt(5)^sqrt(2))": lambda: -(sqrt(5) ** sqrt(2)),
    "-sqrt(2) (negative)": lambda: -sqrt(2) * nth_root(Fraction(1, 3), 4),
    "exp(-10) sqrt(2) (small)": lambda: exp(-10) * sqrt(2),
    # A magnitude of 2^145 and a cancellation of 2^72: the balls take a second evaluation.
    "exp(100) sqrt(3) (large)": lambda: exp(100) * sqrt(3),
    "(exp(150) + sqrt(2)) - exp(150) (cancellation)": lambda: (exp(150) + sqrt(2)) - exp(150),
}


@RUST_ONLY
class TestDigitsOnBalls(unittest.TestCase):
    def setUp(self) -> None:
        self._backend = _backend.force_backend("rust")
        self._backend.__enter__()

    def tearDown(self) -> None:
        self._backend.__exit__(None, None, None)

    def test_every_operation_gives_the_digits_of_the_intervals(self) -> None:
        for label, make in EXPRESSIONS.items():
            for d in (1_300, 3_000):
                for mode in MODES:
                    with self.subTest(label, d=d, mode=mode):
                        with ball_calls() as calls:
                            got = outcome(make, d, mode, balls=True)
                        self.assertTrue(calls, "the balls did not run")
                        self.assertEqual(got, outcome(make, d, mode, balls=False))
                        self.assertFalse(got.startswith(("Precision", "Value", "Zero")), got)

    def test_lost_bits_take_one_more_evaluation(self) -> None:
        for label in ("exp(100) sqrt(3) (large)", "(exp(150) + sqrt(2)) - exp(150) (cancellation)"):
            with ball_calls() as calls:
                EXPRESSIONS[label]().digits(1_300)
            bits = first_bits(1_300) + real._BALL_GUARD
            self.assertEqual(len(calls), 2, label)
            self.assertEqual(calls[0], bits, label)
            self.assertGreater(calls[1], bits + 64, label)

    def test_360_reals_near_decimal_boundaries(self) -> None:
        # The matrix of the audit of 4.1.0 (section 5.1) for digits: x = (1 + i 2^-k) * 1, with
        # k = b + g + h past the first precision b of digits(d), across the units of the balls
        # (b + 64) and of each precision of the intervals; 1 is a boundary of every mode. The
        # offset 2^-k is exp of an integer, which no operation folds and both paths resolve.
        cases = 0
        certified = 0
        for d in (1_240, 1_500, 2_000, 2_600, 4_000, 6_000):
            for g in (0, 32, 60, 96):
                for h in (1, 5, 16):
                    for i in (-3, -1, 0, 1, 3):
                        k = first_bits(d) + g + h

                        def make(i: int = i, k: int = k) -> NLPReal:
                            return (1 + i * offset(k)) * NLPReal(1)

                        cases += 1
                        for mode in MODES:
                            with self.subTest(d=d, g=g, h=h, i=i, mode=mode):
                                got, by_balls = through_balls(make, d, mode)
                                self.assertEqual(got, outcome(make, d, mode, balls=False))
                                certified += by_balls
        self.assertEqual(cases, 360)
        # The balls certify the offsets they resolve (g = 0 and 32); past their units the
        # intervals decide, and raise as in 4.1.0.
        self.assertGreater(certified, 360)
        self.assertLess(certified, 4 * 360)

    def test_reals_near_decimal_boundaries_that_are_not_dyadic(self) -> None:
        # 1/10 and 7/10^d, which no interval holds exactly, at distances across the units, by
        # exp of an integer (which the balls certify when they resolve it) and by the square root
        # of an inexact tiny value (which the intervals of 4.1.0 resolve worse, so they decide).
        for d in (1_240, 2_600):
            for boundary in (Fraction(1, 10), Fraction(7, 10**d)):
                for g in (-8, 0, 31, 33, 63, 65, 97, 200):
                    for sign in (-1, 0, 1):
                        k = first_bits(d) + g

                        def by_exp(b: Fraction = boundary, s: int = sign, k: int = k) -> NLPReal:
                            return b + s * offset(k)

                        def by_root(b: Fraction = boundary, s: int = sign, k: int = k) -> NLPReal:
                            return b + s * sqrt(Fraction(1, 3 * 4**k)) * 3

                        for mode in MODES:
                            for make in (by_exp, by_root):
                                with self.subTest(d=d, boundary=boundary, g=g, sign=sign, mode=mode, make=make.__name__):
                                    self.assertEqual(
                                        outcome(make, d, mode, balls=True),
                                        outcome(make, d, mode, balls=False),
                                    )

    def test_unconditioned_expressions_take_the_intervals(self) -> None:
        # The intervals of 4.1.0 lose bits here that the balls keep: a root or a logarithm of an
        # inexact tiny value, a quotient by one, a large exponential of an inexact value. The
        # balls run, but digits() takes the intervals, which return or raise what they did.
        tiny = Fraction(1, 3 * 4**5000)
        cases: dict[str, Callable[[], NLPReal]] = {
            "1 + 3 sqrt(4^-5000 / 3)": lambda: 1 + 3 * sqrt(tiny),
            "ln(4^-5000 / 3) / 10^4": lambda: ln(sqrt(2) * tiny) / 10_000,
            "1 / (sqrt(2) 4^-50)": lambda: 1 / (sqrt(2) * Fraction(1, 4**50)),
            "exp(30 sqrt(2))": lambda: exp(30 * sqrt(2)),
        }
        for label, make in cases.items():
            for mode in MODES:
                with self.subTest(label, mode=mode):
                    with ball_calls() as calls:
                        got, by_balls = through_balls(make, 1_300, mode)
                    self.assertTrue(calls, "the balls did not run")
                    self.assertFalse(by_balls)
                    self.assertEqual(got, outcome(make, 1_300, mode, balls=False))

    def test_errors_are_those_of_the_intervals(self) -> None:
        cases: dict[str, Callable[[], NLPReal]] = {
            "ln(-1)": lambda: ln(-1) + sqrt(2),
            "sqrt(-2)": lambda: sqrt(-2) * 3,
            "1 / (sqrt(2) - sqrt(2))": lambda: 1 / (sqrt(2) - sqrt(2)),
            "(sqrt(2) - 2)^sqrt(2)": lambda: (sqrt(2) - 2) ** sqrt(2),
            "nth_root(-8, 4)": lambda: nth_root(-8, 4) + 1,
            "sqrt(2) - sqrt(2) (zero, a boundary)": lambda: sqrt(2) - sqrt(2),
        }
        for label, make in cases.items():
            for mode in MODES:
                with self.subTest(label, mode=mode):
                    got = outcome(make, 1_300, mode, balls=True)
                    self.assertEqual(got, outcome(make, 1_300, mode, balls=False))
                    if label.startswith("sqrt(2) - sqrt(2)") and mode == "nearest":
                        # Zero is no tie: both paths round it to 0.000...
                        self.assertEqual(got, "0." + "0" * 1_300)
                    else:
                        self.assertTrue(got.startswith(("Precision", "Value", "Zero")), got)

    def test_a_chain_past_the_recursion_limit(self) -> None:
        # 600 sums and products on a shared root: 4.1.0 stopped at about 500 nodes (#440).
        def make() -> NLPReal:
            root = sqrt(3)
            x = root
            for j in range(600):
                x = x * Fraction(5, 7) + root if j % 2 else x + Fraction(1, 3)
            return x

        with ball_calls() as calls:
            got = outcome(make, 1_300, "truncate", balls=True)
        self.assertEqual(len(calls), 1)
        self.assertEqual(got, outcome(make, 1_300, "truncate", balls=False))

    def test_a_second_call_reads_the_interval_of_the_balls(self) -> None:
        x = EXPRESSIONS["pi e - ln2"]()
        first = x.digits(2_000)
        with ball_calls() as calls:
            self.assertEqual(x.digits(2_000), first)
            self.assertEqual(x.digits(1_500), first[: len(first) - 500])
            ceil = outcome(EXPRESSIONS["pi e - ln2"], 1_500, "ceil", balls=False)
            self.assertEqual(x.digits(1_500, rounding="ceil"), ceil)
        self.assertEqual(calls, [])
        # More places than the balls hold: they run again.
        with ball_calls() as calls:
            x.digits(3_000)
        self.assertEqual(len(calls), 1)

    def test_intervals_and_their_caches_never_see_the_balls(self) -> None:
        x = EXPRESSIONS["sqrt(2) + 3^(1/3) / 7"]()
        x.digits(2_000)
        self.assertIsInstance(x._cache_iv, real._BallEnclosure)
        fresh = EXPRESSIONS["sqrt(2) + 3^(1/3) / 7"]()
        for bits in (100, 6_000, 7_000):
            self.assertEqual(x.interval(bits), fresh.interval(bits))
        self.assertIs(type(x._cache_iv), BinInterval)
        # With an interval of its own at the precision of the digits, digits() reads it.
        with ball_calls() as calls:
            self.assertEqual(x.digits(2_000), fresh.digits(2_000))
        self.assertEqual(calls, [])

    def test_what_the_balls_do_not_take(self) -> None:
        def oracle(bits: int) -> BinInterval:
            return iv_from_rational(1, 3, bits)

        cases: dict[str, Callable[[], NLPReal]] = {
            "a leaf of zeta": lambda: zeta(3) + sqrt(2),
            "an oracle": lambda: NLPReal(oracle) * sqrt(2),
            "a leaf (pi)": lambda: pi,
            "an exact rational": lambda: NLPReal(Fraction(1, 7)) + 1,
        }
        for label, make in cases.items():
            with self.subTest(label):
                with ball_calls() as calls:
                    got = outcome(make, 1_300, "truncate", balls=True)
                self.assertEqual(calls, [])
                self.assertEqual(got, outcome(make, 1_300, "truncate", balls=False))

    def test_below_4096_bits_and_near_max_digits_the_intervals_run(self) -> None:
        x = EXPRESSIONS["pi e - ln2"]
        with ball_calls() as calls:
            x().digits(1_000)  # 3,386 bits
            x().digits(1_300, max_digits=1_300)  # the intervals stop 16 bits past the first
            x().digits(1_300, max_digits=1_315)
        self.assertEqual(calls, [])
        with ball_calls() as calls:
            x().digits(1_300, max_digits=1_330)
        self.assertEqual(len(calls), 1)

    def test_the_kernel_declines_what_balls_cannot_evaluate(self) -> None:
        native = _backend.native()
        assert native is not None
        # sqrt(2) at 100 bits: the least interval of the balls, conditioned.
        (lo, hi, bits), conditioned = native.ball_program_interval([(0, 0, 0), (11, 0, 0)], [(2, 1)], 164, 100)
        self.assertEqual(bits, 100)
        self.assertTrue(conditioned)
        self.assertTrue(lo <= math.isqrt(2 << 200) < hi <= lo + 2)
        # sqrt(-2), 0/0 and ln(0): None, and digits() takes the intervals.
        for ops, leaves in (
            ([(0, 0, 0), (11, 0, 0)], [(-2, 1)]),
            ([(0, 0, 0), (9, 0, 0)], [(0, 1)]),
            ([(0, 0, 0), (14, 0, 0)], [(0, 1)]),
        ):
            self.assertIsNone(native.ball_program_interval(ops, leaves, 64, 32))
        # A malformed program: an unknown code, a leaf or an operand out of range, a root of
        # degree 1, no operation.
        for ops in ([(20, 0, 0)], [(0, 1, 0)], [(0, 0, 0), (6, 0, 1)], [(0, 0, 0), (12, 0, 1)], []):
            with self.subTest(ops=ops), self.assertRaises(ValueError):
                native.ball_program_interval(ops, [(1, 1)], 64, 32)

    def test_the_stdlib_backend_never_builds_a_program(self) -> None:
        with _backend.force_stdlib(), mock.patch.object(real, "_ball_program") as build:
            EXPRESSIONS["pi e - ln2"]().digits(1_300)
        build.assert_not_called()


class TestPrograms(unittest.TestCase):
    """``_ball_program`` on every backend: it only reads the DAG."""

    def test_codes_operands_and_shared_nodes(self) -> None:
        r = sqrt(2)
        x = (r + r) * NLPReal(r) - abs(-r) ** 3 / nth_root(5, 4) ** sqrt(Fraction(1, 2))
        program = real._ball_program(x)
        assert program is not None
        ops, leaves = program
        self.assertEqual(sorted(leaves), [(1, 2), (2, 1), (5, 1)])
        # sqrt(2), read five times and through its copy NLPReal(r), is one operation.
        self.assertEqual(sum(code == 11 for code, _, _ in ops), 2)
        (root,) = [op for op in ops if op[0] == 12]
        self.assertEqual(root[2], 4)
        self.assertEqual(ops[root[1]], (0, leaves.index((5, 1)), 0))
        for i, (code, a, b) in enumerate(ops):
            if code >= 4:
                self.assertLess(a, i)
            if code in (6, 7, 8, 9, 19):
                self.assertLess(b, i)
        self.assertEqual(ops[-1][0], 7)

    def test_constants_and_every_function(self) -> None:
        x = sin(pi) + cos(e) + tan(ln2) + atan(1) + exp(ln(2)) - (-sqrt(3))
        program = real._ball_program(x)
        assert program is not None
        codes = sorted({code for code, _, _ in program[0]})
        self.assertEqual(codes, [0, 1, 2, 3, 4, 6, 7, 11, 13, 14, 15, 16, 17, 18])

    def test_any_depth(self) -> None:
        x = sqrt(2)
        for _ in range(20_000):
            x = x + Fraction(1, 3)
        program = real._ball_program(x)
        assert program is not None
        # Each 1/3 is a leaf of its own: 20,001 leaves, the root and 20,000 sums.
        self.assertEqual((len(program[0]), len(program[1])), (40_002, 20_001))

    def test_no_program_for_oracles_and_zeta(self) -> None:
        self.assertIsNone(real._ball_program(zeta(3) * 2))
        self.assertIsNone(real._ball_program(NLPReal(lambda bits: iv_from_rational(1, 3, bits)) + 1))


if __name__ == "__main__":
    unittest.main()
