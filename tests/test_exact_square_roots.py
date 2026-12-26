"""Square roots of exact rationals that are squares (V421-2.4, #505).

``sqrt`` of a real known to be an exact rational built the computable square root by intervals,
whose digits never decide on a decimal boundary: ``sqrt(Fraction(1, 100)).digits(4,
rounding="floor")`` raised ``PrecisionLimitError``, as did 288 of the 400 roundings of
``sqrt((i/100)**2)`` (audit S04). A rational in lowest terms whose numerator and denominator are
squares now has the exact rational root; every other value keeps the interval path.
"""

from __future__ import annotations

import math
import random
import unittest
from fractions import Fraction

from ceexp.compute.real import NLPReal, _exact_isqrt, sqrt

MODES = ("truncate", "floor", "ceil", "nearest")


def _places(v: Fraction, d: int, mode: str) -> str:
    t = v * 10**d
    k = {"floor": math.floor(t), "ceil": math.ceil(t), "nearest": math.floor(t + Fraction(1, 2))}.get(mode, int(t))
    raw = str(abs(k)).rjust(d + 1, "0")
    return f"{raw[:-d]}.{raw[-d:]}" if d else raw


class ExactSquareRootTests(unittest.TestCase):
    def test_the_roundings_of_the_audit(self) -> None:
        for i in range(1, 101):
            for mode in MODES:
                with self.subTest(i=i, mode=mode):
                    root = sqrt(NLPReal(Fraction(i, 100) ** 2))
                    self.assertEqual(root.exact_rational, Fraction(i, 100))
                    self.assertEqual(root.digits(4, rounding=mode), _places(Fraction(i, 100), 4, mode))

    def test_which_values_are_exact(self) -> None:
        self.assertEqual(sqrt(Fraction(9, 16)).exact_rational, Fraction(3, 4))
        self.assertEqual(sqrt(NLPReal("0.25")).exact_rational, Fraction(1, 2))
        self.assertEqual(sqrt(0).exact_rational, Fraction(0))
        self.assertEqual(sqrt(NLPReal(1) / NLPReal(4)).exact_rational, Fraction(1, 2))
        for value in (2, Fraction(2, 9), Fraction(9, 2), Fraction(1, 3)):
            self.assertIsNone(sqrt(value).exact_rational, value)
        # A negative value keeps its error, raised where the interval path raises it.
        negative = sqrt(NLPReal(-4))
        self.assertIsNone(negative.exact_rational)
        with self.assertRaises(ValueError):
            negative.digits(3)

    def test_other_values_keep_the_interval_path(self) -> None:
        digits = sqrt(NLPReal(2)).digits(60, rounding="floor")
        self.assertEqual(digits, _places(Fraction(math.isqrt(2 * 10**120), 10**60), 60, "floor"))
        big = Fraction(3**20000, 7**10000)
        self.assertEqual(sqrt(big).exact_rational, Fraction(3**10000, 7**5000))
        self.assertIsNone(sqrt(big * 3).exact_rational)

    def test_the_square_test(self) -> None:
        for n in range(20_000):
            root = math.isqrt(n)
            self.assertEqual(_exact_isqrt(n), root if root * root == n else None, n)
        rng = random.Random(505)
        for bits in (64, 1000, 100_000):
            r = rng.getrandbits(bits) | 1
            self.assertEqual(_exact_isqrt(r * r), r)
            self.assertIsNone(_exact_isqrt(r * r + 1))
            self.assertIsNone(_exact_isqrt(r * r - 1))


if __name__ == "__main__":
    unittest.main()
