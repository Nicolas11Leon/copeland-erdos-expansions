"""Interval quotients and enclosures of rationals with fewer divisions (V421-3.1, #506).

``iv_div`` took the least floor and the greatest ceiling of the four corner quotients, eight
integer divisions; ``iv_from_rational`` divided twice, for the floor and for the ceiling. The
quotient is monotone in each operand, so after moving a negative divisor's sign to the dividend
only two corners can be extreme, and one ``divmod`` gives both ends of a rational (audit S02).
Every result must keep the endpoints of 4.2.0, which the four-corner oracle written here computes
with exact ``Fraction`` arithmetic, on every backend.
"""

from __future__ import annotations

import math
import random
import unittest
from fractions import Fraction

from ceexp.compute.interval_ops import BinInterval, div_ceil, div_floor, iv_div, iv_div_pos_int, iv_from_rational

SCALES = (0, 1, 2, 7, 31, 53, 64, 65, 128, 200, 512, 1024, 2048)


def _interval(rng: random.Random, bits: int, kind: str) -> BinInterval:
    size = rng.choice((1, 3, 16, 64, bits + 8, bits + 64))
    lo = rng.randrange(1, 1 << size)
    width = rng.choice((0, 1, rng.randrange(1 << max(1, size // 2))))
    if kind == "positive":
        return BinInterval(lo, lo + width, bits)
    if kind == "negative":
        return BinInterval(-lo - width, -lo, bits)
    if kind == "across":
        return BinInterval(-lo, rng.randrange(0, 1 << size), bits)
    if kind == "zero":
        return BinInterval(0, 0, bits)
    return BinInterval(0, lo, bits) if rng.random() < 0.5 else BinInterval(-lo, 0, bits)  # touching zero


def _quotient_oracle(a: BinInterval, b: BinInterval, bits: int) -> tuple[int, int] | None:
    """The least floor and the greatest ceiling of the four corner quotients, or None when the
    divisor holds zero."""
    if b.lo <= 0 <= b.hi:
        return None
    corners = [Fraction(n, 1 << a.bits) / Fraction(m, 1 << b.bits) * (1 << bits) for n in (a.lo, a.hi) for m in (b.lo, b.hi)]
    return min(math.floor(c) for c in corners), max(math.ceil(c) for c in corners)


class IntervalDivisionTests(unittest.TestCase):
    def test_quotients_against_the_four_corners(self) -> None:
        rng = random.Random(506)
        kinds = ("positive", "negative", "across", "zero", "touching")
        for i in range(12_000):
            bits = rng.choice(SCALES)
            a = _interval(rng, rng.choice(SCALES), kinds[i % 5])
            b = _interval(rng, rng.choice(SCALES), kinds[(i // 5) % 5])
            expected = _quotient_oracle(a, b, bits)
            if expected is None:
                with self.assertRaises(ZeroDivisionError, msg=(a, b, bits)):
                    iv_div(a, b, bits)
                continue
            out = iv_div(a, b, bits)
            self.assertEqual((out.lo, out.hi, out.bits), (*expected, bits), (a, b, bits))

    def test_enclosures_of_rationals(self) -> None:
        rng = random.Random(5060)
        for _ in range(12_000):
            bits = rng.choice(SCALES)
            num = rng.choice((0, rng.randrange(-(1 << 200), 1 << 200), rng.randrange(-100, 100)))
            den = rng.choice((1, -1, 3, -7, rng.randrange(1, 1 << rng.choice((2, 40, 300)))))
            if rng.random() < 0.5:
                den = -den
            out = iv_from_rational(num, den, bits)
            q = Fraction(num, den) * (1 << bits)
            self.assertEqual((out.lo, out.hi, out.bits), (math.floor(q), math.ceil(q), bits), (num, den, bits))
        with self.assertRaises(ZeroDivisionError):
            iv_from_rational(1, 0, 10)

    def test_quotients_by_an_integer(self) -> None:
        rng = random.Random(557)
        for _ in range(4_000):
            num = rng.choice((1, -1)) * rng.randrange(1 << rng.choice((3, 64, 2_000, 5_000)))
            den = rng.randrange(1, 1 << rng.choice((2, 30, 31, 300, 1_500)))
            hi = num + rng.choice((0, 1, den, 7 * den))
            floor, ceil = math.floor(Fraction(num, den)), math.ceil(Fraction(hi, den))
            self.assertEqual((div_floor(num, den), div_ceil(hi, den)), (floor, ceil), (num, hi, den))
            self.assertEqual((div_floor(-num, -den), div_ceil(-hi, -den)), (floor, ceil), (num, hi, den))
            self.assertEqual(iv_div_pos_int(BinInterval(num, hi, 40), den), BinInterval(floor, ceil, 40), (num, hi, den))
        for num in (0, 5, 1 << 5_000):
            for fn in (div_floor, div_ceil):
                with self.assertRaisesRegex(ZeroDivisionError, "^division by zero in interval arithmetic$"):
                    fn(num, 0)
        for d in (0, -3):
            with self.assertRaisesRegex(ValueError, "^d must be positive$"):
                iv_div_pos_int(BinInterval(1, 2, 3), d)

    def test_exact_quotients_stay_points(self) -> None:
        third = iv_from_rational(1, 3, 64)
        self.assertEqual(third.hi - third.lo, 1)
        self.assertEqual(iv_from_rational(3, 4, 2), BinInterval(3, 3, 2))
        self.assertEqual(iv_div(BinInterval(6, 6, 0), BinInterval(-3, -3, 0), 4), BinInterval(-32, -32, 4))
        self.assertEqual(iv_div(BinInterval(-6, 6, 0), BinInterval(2, 3, 0), 0), BinInterval(-3, 3, 0))


if __name__ == "__main__":
    unittest.main()
