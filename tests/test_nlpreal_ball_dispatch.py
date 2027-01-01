"""``NLPReal.digits`` on balls, in one native call (#443, V43-2.4).

With ``ceexp-core`` (contract 16), ``digits`` gives the whole expression to ``lazy_digits``, which
evaluates it once as a straight-line program of balls, certifies the digits and keeps the value on the
real. Where the intervals of ``NLPReal.interval`` would not certify the same digits, and for what the
program cannot hold, the call answers ``None`` and the intervals decide, and raise, as on every other
backend.

Every test compares ``digits`` with the intervals alone, each way on fresh nodes: the texts, and the
type and message of every exception, on expressions of every operation, on reals near decimal
boundaries in the four rounding modes, next to the points where an operation is not defined, at the
limit of ``max_digits``, on random expressions and at any depth. ``interval`` and its caches never see
the balls.
"""

from __future__ import annotations

import copy
import pickle
import random
import threading
import unittest
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from fractions import Fraction
from typing import Any
from unittest import mock

from ceexp import _backend
from ceexp.compute import (
    NLPReal,
    PrecisionLimitError,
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
from ceexp.compute.interval_ops import BinInterval, iv_from_rational

RUST_ONLY = unittest.skipUnless(_backend.HAS_RUST, "ceexp-core is not installed")
MODES = ("truncate", "floor", "ceil", "nearest")
ERRORS = (ArithmeticError, ValueError, PrecisionLimitError)


@contextmanager
def native_calls() -> Iterator[list[str | None]]:
    """What ``lazy_digits`` answers to every call."""
    answers: list[str | None] = []
    original = _backend.call_native

    def recording(name: str, *args: Any) -> Any:
        answer = original(name, *args)
        if name == "lazy_digits":
            answers.append(answer)
        return answer

    with mock.patch.object(_backend, "call_native", recording):
        yield answers


@contextmanager
def intervals_only() -> Iterator[None]:
    """``digits`` without its native call: the intervals decide, on the same kernels."""
    original = _backend.call_native

    def declining(name: str, *args: Any) -> Any:
        return None if name == "lazy_digits" else original(name, *args)

    with mock.patch.object(_backend, "call_native", declining):
        yield


def outcome(make: Callable[[], NLPReal], d: int, rounding: str, max_digits: int | None = None) -> str:
    """The text of ``make().digits(d)`` on fresh nodes, or the type and message of its exception."""
    try:
        return make().digits(d, rounding=rounding, max_digits=max_digits)  # type: ignore[arg-type]
    except ERRORS as exc:
        return f"{type(exc).__name__}: {exc}"


def scale_of(d: int) -> int:
    """The scale at which ``digits(d)`` certifies a ball."""
    return -(-((d * 3322) // 1000 + 16 + 40) // 64) * 64


def offset(k: int) -> NLPReal:
    """About ``2^-k``, as the exponential of an integer, which no operation folds."""
    return exp(-((k * 693_147_180_559_945) // 10**15))


EXPRESSIONS: dict[str, Callable[[], NLPReal]] = {
    # The two expressions of benchmarks/bench_native_dispatch.py.
    "sqrt(2) + 3^(1/3) / 7": lambda: sqrt(2) + nth_root(3, 3) / 7,
    "(sqrt(2) sqrt(3) - 1/3)^3 / 5^(1/5)": lambda: (sqrt(2) * sqrt(3) - Fraction(1, 3)) ** 3 / nth_root(5, 5),
    "pi e - ln2": lambda: pi * e - ln2,
    "exp(sin(1/3)) atan(7/5)": lambda: exp(sin(Fraction(1, 3))) * atan(Fraction(7, 5)),
    "ln(10) / cos(1) + tan(1/2)": lambda: ln(10) / cos(1) + tan(Fraction(1, 2)),
    "|1 - pi|^-3": lambda: abs(1 - pi) ** -3,
    "-(sqrt(5)^sqrt(2))": lambda: -(sqrt(5) ** sqrt(2)),
    "-sqrt(2) (1/3)^(1/4) (negative)": lambda: -sqrt(2) * nth_root(Fraction(1, 3), 4),
    "exp(-10) sqrt(2) (small)": lambda: exp(-10) * sqrt(2),
    "sin(5/7) cos(5/7) (one evaluation)": lambda: sin(Fraction(5, 7)) * cos(Fraction(5, 7)),
    # Magnitudes of 2^145 and 2^461, and a cancellation of 2^216: the balls take another evaluation.
    "exp(100) sqrt(3) (large)": lambda: exp(100) * sqrt(3),
    "10^100 sqrt(2)^255 (large)": lambda: 10**100 * sqrt(2) ** 255,
    "(exp(150) + sqrt(2)) - exp(150) (cancellation)": lambda: (exp(150) + sqrt(2)) - exp(150),
}


def random_real(rng: random.Random, depth: int) -> NLPReal:
    """A random expression, small enough for the intervals of pure Python."""
    if depth == 0 or rng.random() < 0.12:
        leaves: list[Callable[[], NLPReal]] = [
            lambda: pi,
            lambda: e,
            lambda: ln2,
            lambda: NLPReal(rng.randint(-30, 30)),
            lambda: NLPReal(Fraction(rng.randint(-99, 99), rng.choice([1, 2, 3, 7, 10, 1000, 10**20]))),
            lambda: sqrt(rng.randint(2, 99)),
        ]
        return rng.choice(leaves)()
    x = random_real(rng, depth - 1)
    kind = rng.randrange(16)
    if kind < 5:
        y = random_real(rng, depth - 1)
        return [x + y, x - y, x * y, x * y, x / y][kind] if kind < 4 or not y.exact_rational == 0 else x
    unary: list[Callable[[], NLPReal]] = [
        lambda: -x,
        lambda: sin(x),
        lambda: cos(x),
        lambda: sin(x) * cos(x),
        lambda: tan(x),
        lambda: atan(x),
        lambda: exp(atan(x) * rng.choice([1, 20, 90])),
        lambda: ln(abs(x) + rng.choice([0, 1])),
        lambda: sqrt(abs(x)),
        lambda: nth_root(abs(x), rng.choice([3, 5])),
        lambda: atan(x) ** rng.choice([2, 3, 7]),
    ]
    return unary[kind - 5]()


@RUST_ONLY
class TestDigitsOnBalls(unittest.TestCase):
    def setUp(self) -> None:
        backend = _backend.force_backend("rust")
        backend.__enter__()
        self.addCleanup(backend.__exit__, None, None, None)

    def same(self, make: Callable[[], NLPReal], d: int, mode: str, max_digits: int | None = None) -> bool:
        """Checks that ``digits`` answers, or raises, as the intervals; whether the balls answered."""
        with native_calls() as answers:
            got = outcome(make, d, mode, max_digits)
        self.assertEqual(len(answers), 1)
        with intervals_only():
            self.assertEqual(got, outcome(make, d, mode, max_digits))
        self.assertIn(answers, ([got], [None]))
        return answers != [None]

    def test_every_operation_gives_the_digits_of_the_intervals(self) -> None:
        for label, make in EXPRESSIONS.items():
            for d in (0, 1, 20, 60, 300, 1_300):
                for mode in MODES:
                    with self.subTest(label, d=d, mode=mode):
                        self.assertTrue(self.same(make, d, mode))

    def test_reals_near_decimal_boundaries(self) -> None:
        # x = (1 + i 2^-k) 1, with k across the units of the ball at the scale of digits(d) and past
        # those of every precision of the intervals; 1 is a boundary of every mode but the last.
        cases = answered = 0
        for d in (0, 10, 50, 400, 1_240):
            for g in (-40, -3, -2, -1, 0, 1, 2, 3, 20, 200, 5_000):
                for i in (-3, -1, 0, 1, 3):
                    k = scale_of(d) + g

                    def make(i: int = i, k: int = k) -> NLPReal:
                        return (1 + i * offset(k)) * NLPReal(1)

                    cases += 1
                    for mode in MODES:
                        with self.subTest(d=d, g=g, i=i, mode=mode):
                            answered += self.same(make, d, mode)
        self.assertEqual(cases, 275)
        # Always in the last mode, and in the others while the ball tells the offset from zero.
        self.assertGreater(answered, 275 + 3 * 40)
        self.assertLess(answered, 4 * 275 - 3 * 55)

    def test_reals_near_decimal_boundaries_that_are_not_dyadic(self) -> None:
        # 1/10 and 7/10^d, which no interval holds exactly, at distances across the units: by an
        # exponential, and by the square root of an inexact tiny number.
        for d in (15, 400):
            for boundary in (Fraction(1, 10), Fraction(7, 10**d)):
                for g in (-40, -4, -2, -1, 0, 1, 2, 33, 200):
                    for sign in (-1, 0, 1):
                        k = scale_of(d) + g

                        def by_exp(b: Fraction = boundary, s: int = sign, k: int = k) -> NLPReal:
                            return b + s * offset(k) + (pi - pi)

                        def by_root(b: Fraction = boundary, s: int = sign, k: int = k) -> NLPReal:
                            return b + s * sqrt(Fraction(1, 3 * 4**k)) * sqrt(3)

                        for mode in MODES:
                            for make in (by_exp, by_root):
                                if make().exact_rational is None:
                                    with self.subTest(d=d, b=boundary, g=g, s=sign, mode=mode, by=make.__name__):
                                        self.same(make, d, mode)

    def test_next_to_the_points_where_an_operation_is_not_defined(self) -> None:
        # The intervals ask for up to 4,096 bits more until they leave such a point. The balls answer
        # 4,000 bits from it or farther: x = sqrt(2) exp(-n) is 2^-3998.7 for 2,772 and 2^-4000.1 for
        # 2,773. The factor exp(-2700) keeps the quotients under the limit of the digits.
        operations: dict[str, Callable[[NLPReal], NLPReal]] = {
            "ln(x)": ln,
            "sqrt(x)": sqrt,
            "x^(1/3)": lambda x: nth_root(x, 3),
            "x^sqrt(2)": lambda x: x ** sqrt(2),
            "exp(-2700) / x": lambda x: exp(-2_700) / x,
            "exp(-2700) x^-1": lambda x: exp(-2_700) * x**-1,
        }
        for label, operation in operations.items():
            for n, answers in ((100, True), (2_772, True), (2_773, False), (2_900, False)):
                with self.subTest(label, n=n):

                    def make(n: int = n, operation: Callable[[NLPReal], NLPReal] = operation) -> NLPReal:
                        return operation(exp(-n) * sqrt(2))

                    self.assertEqual(self.same(make, 20, "nearest"), answers)
        # A rational has no limit, and the tangent has poles.
        for k in (100, 9_000):
            self.assertTrue(self.same(lambda k=k: ln(Fraction(3, 2**k)), 20, "nearest"))  # type: ignore[misc]
            self.assertTrue(self.same(lambda k=k: sqrt(Fraction(3, 2**k)), 20, "nearest"))  # type: ignore[misc]
        for k, answers in ((60, True), (100, True), (900, False), (4_050, False)):
            with self.subTest("tan(pi / 2 - 2^-k)", k=k):
                self.assertEqual(self.same(lambda k=k: tan(pi / 2 - Fraction(1, 2**k)), 10, "nearest"), answers)  # type: ignore[misc]

    def test_errors_are_those_of_the_intervals(self) -> None:
        cases: dict[str, tuple[Callable[[], NLPReal], str]] = {
            "ln(-1)": (lambda: ln(-1) + sqrt(2), "ValueError"),
            "sqrt(-2)": (lambda: sqrt(-2) * 3, "ValueError"),
            "1 / (sqrt(2) - sqrt(2))": (lambda: 1 / (sqrt(2) - sqrt(2)), "ZeroDivisionError"),
            "(sqrt(2) - 2)^sqrt(2)": (lambda: (sqrt(2) - 2) ** sqrt(2), "ValueError"),
            "nth_root(-8, 4)": (lambda: nth_root(-8, 4) + 1, "ValueError"),
            "sqrt(2)^2 (a boundary)": (lambda: sqrt(2) * sqrt(2), "PrecisionLimitError"),
        }
        for label, (make, error) in cases.items():
            for d in (20, 1_300):
                for mode in MODES:
                    with self.subTest(label, d=d, mode=mode):
                        answered = self.same(make, d, mode)
                        if error == "PrecisionLimitError" and mode == "nearest":
                            self.assertTrue(answered)
                            self.assertEqual(outcome(make, d, mode), "2." + "0" * d)
                        else:
                            self.assertFalse(answered)
                            self.assertRegex(outcome(make, d, mode), f"^{error}: ")

    def test_at_the_limit_of_max_digits(self) -> None:
        # The intervals stop at the first precision past max_digits. What they would not certify
        # there raises on balls too, which would certify it.
        near = [lambda k=k: 1 - offset(k) for k in range(70, 200, 9)]  # type: ignore[misc]
        large = [lambda n=n: exp(n) + sqrt(3) for n in (80, 100, 150, 300)]  # type: ignore[misc]
        answers = set()
        for make in near + large:
            for d in (0, 10, 20):
                for more in (0, 1, 5, 20, 60, 400):
                    for mode in ("floor", "nearest"):
                        with self.subTest(d=d, more=more, mode=mode):
                            answers.add((self.same(make, d, mode, d + more), outcome(make, d, mode, d + more)[:9]))
        self.assertLess({(False, "Precision"), (True, "1.0000000"), (True, "0.9999999")}, answers)
        self.assertNotIn((True, "Precision"), answers)

    def test_random_expressions(self) -> None:
        rng = random.Random(20)
        answered = 0
        for i in range(400):
            d, mode, more = rng.choice([0, 3, 10, 20, 50, 100]), rng.choice(MODES), rng.choice([0, 5, 300])
            depth = rng.randrange(1, 6)

            def make(seed: int = i, depth: int = depth) -> NLPReal:
                return random_real(random.Random(seed), depth)

            try:
                x = make()
            except ERRORS:
                continue
            if x._op is None:
                continue
            with self.subTest(i=i, d=d, mode=mode, more=more):
                answered += self.same(make, d, mode, d + more)
                with _backend.force_stdlib():
                    python = outcome(make, d, mode, d + more)
                self.assertEqual(outcome(make, d, mode, d + more), python)
        self.assertGreater(answered, 250)

    def test_any_depth(self) -> None:
        def chain() -> NLPReal:
            root = sqrt(3)
            x = root
            for j in range(4_000):
                x = x * Fraction(5, 7) + root if j % 2 else x + Fraction(1, 3)
            return x

        self.assertTrue(self.same(chain, 50, "truncate"))

        # Every node is read once: this one has 2^300 paths to its leaf.
        def paths() -> NLPReal:
            x = sqrt(3)
            for _ in range(300):
                x = (x + x) * Fraction(1, 2)
            return x

        self.assertTrue(self.same(paths, 30, "floor"))
        self.assertEqual(paths().digits(30), sqrt(3).digits(30))

    def test_what_a_program_cannot_hold(self) -> None:
        def oracle(bits: int) -> BinInterval:
            return iv_from_rational(1, 3, bits)

        for make in (
            lambda: zeta(3) + sqrt(2),
            lambda: NLPReal(oracle) * sqrt(2),
            lambda: sqrt(2) * NLPReal(oracle),
            lambda: sin(Fraction(1, 3)) ** 2**70,
        ):
            self.assertFalse(self.same(make, 30, "truncate"))
        # A leaf needs no call, and an exact rational no evaluation.
        for real in (pi, zeta(3), NLPReal(oracle), NLPReal(Fraction(1, 7)) + 1):
            with native_calls() as answers:
                real.digits(30)
            self.assertEqual(answers, [])

    def test_a_second_call_reads_the_value_of_the_first(self) -> None:
        make = EXPRESSIONS["pi e - ln2"]
        x = make()
        first = x.digits(2_000)
        kept = x._ball
        self.assertIsNotNone(kept)
        self.assertEqual(x.digits(2_000), first)
        for d, mode in ((1_500, "truncate"), (1_500, "ceil"), (7, "nearest"), (0, "floor")):
            self.assertEqual(x.digits(d, rounding=mode), outcome(make, d, mode))  # type: ignore[arg-type]
        self.assertIs(x._ball, kept)
        # More digits than the value holds: another evaluation, and its value stays.
        self.assertEqual(x.digits(3_000)[: len(first)], first)
        self.assertIsNot(x._ball, kept)
        # A large value, asked for fewer and for more digits than before.
        large = EXPRESSIONS["exp(100) sqrt(3) (large)"]
        x = large()
        for d in (100, 20, 60, 90, 130, 400, 100):
            self.assertEqual(x.digits(d), outcome(large, d, "truncate"), d)

    def test_functions_keep_their_values_from_1024_bits_on(self) -> None:
        x = exp(sqrt(2))
        y, z = x + 1, ln(x) * x
        y.digits(50)
        self.assertIsNone(x._ball)
        y.digits(400)
        kept = x._ball
        self.assertIsNotNone(kept)
        self.assertEqual(z.digits(400), (ln(exp(sqrt(2))) * exp(sqrt(2))).digits(400))
        self.assertIs(x._ball, kept)
        self.assertEqual(x.digits(400), exp(sqrt(2)).digits(400))
        # At more bits than the kept value has, the function runs again.
        self.assertEqual(z.digits(900), (ln(exp(sqrt(2))) * exp(sqrt(2))).digits(900))
        self.assertIsNot(x._ball, kept)

    def test_copies_share_the_value_and_pickles_drop_it(self) -> None:
        x = sin(e) + atan(pi)  # a real built from a rational has no pickle
        text = x.digits(100)
        for twin in (copy.copy(x), copy.deepcopy(x), NLPReal(x)):
            self.assertEqual(twin.digits(100), text)
        self.assertIs(copy.copy(x)._ball, x._ball)
        self.assertIs(copy.deepcopy(x)._ball, x._ball)
        loaded = pickle.loads(pickle.dumps(x))
        self.assertIsNone(loaded._ball)
        self.assertEqual(loaded.digits(100), text)

    def test_intervals_and_their_caches_never_see_the_balls(self) -> None:
        make = EXPRESSIONS["sqrt(2) + 3^(1/3) / 7"]
        x, fresh = make(), make()
        x.digits(500)
        self.assertIsNone(x._cache_iv)
        for bits in (100, 2_000, 1_500, 3_000):
            self.assertEqual(x.interval(bits), fresh.interval(bits))
        # With an interval of its own at the precision of the digits, digits() reads it.
        with native_calls() as answers:
            self.assertEqual(x.digits(600), fresh.digits(600))
        self.assertEqual(answers, [])

    def test_threads_share_the_nodes(self) -> None:
        x = exp(sqrt(2)) * sin(Fraction(1, 3))
        reals = [x, x + 1, x * x, ln(x), x - sqrt(5)]
        expected = [(exp(sqrt(2)) * sin(Fraction(1, 3))).digits(700)]
        results: list[str] = []
        errors: list[BaseException] = []

        def work(real: NLPReal) -> None:
            try:
                for d in (30, 700, 400, 1_500):
                    real.digits(d)
                results.append(x.digits(700))
            except BaseException as exc:  # pragma: no cover - reported below
                errors.append(exc)

        threads = [threading.Thread(target=work, args=(real,)) for real in reals]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join()
        self.assertEqual((errors, results), ([], expected * len(reals)))

    def test_an_unknown_rounding_raises_as_without_the_module(self) -> None:
        for backend in ("rust", "stdlib"):
            with _backend.force_backend(backend), self.assertRaisesRegex(ValueError, "rounding"):
                sqrt(2).digits(10, rounding="up")  # type: ignore[arg-type]


class TestOtherBackends(unittest.TestCase):
    def test_an_earlier_call_changes_no_digit(self) -> None:
        # On every backend, a value that an earlier call left gives the digits of a new real.
        for name in _backend.available_backends():
            with _backend.force_backend(name):
                for make in (EXPRESSIONS["pi e - ln2"], EXPRESSIONS["exp(100) sqrt(3) (large)"]):
                    x = make()
                    x.digits(80, max_digits=2_000)
                    for mode in MODES:
                        for d in (0, 20, 80):
                            self.assertEqual(
                                x.digits(d, rounding=mode, max_digits=d + 5),  # type: ignore[arg-type]
                                make().digits(d, rounding=mode, max_digits=2_000),  # type: ignore[arg-type]
                            )

    def test_the_stdlib_backend_never_calls_the_module(self) -> None:
        with _backend.force_stdlib(), native_calls() as answers:
            x = EXPRESSIONS["pi e - ln2"]()
            x.digits(300)
        self.assertEqual(answers, [])
        self.assertIsNone(x._ball)


if __name__ == "__main__":
    unittest.main()
