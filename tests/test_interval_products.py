"""Interval products from two integer products, and integer powers without the product by one (V43-2.4, #556).

``iv_mul`` took the least and the greatest of the four products of endpoints, and ``iv_pow_int`` began
at one. The signs of the factors tell which two products are extreme, unless a factor has both signs,
and the first factor of a power is a power of the base. Every result must keep the endpoints of 4.2.1,
which the oracles written here compute with the four corners in exact ``Fraction`` arithmetic, on every
backend.
"""

from __future__ import annotations

import math
import random
import unittest
from fractions import Fraction

from ceexp.compute.interval_ops import BinInterval, iv_mul, iv_pow_int

SCALES = (0, 1, 2, 7, 31, 53, 64, 65, 128, 200, 512, 1024)
KINDS = ("positive", "negative", "across", "zero", "from zero", "to zero", "point")


def _interval(rng: random.Random, bits: int, kind: str) -> BinInterval:
    size = rng.choice((1, 3, 16, 64, bits + 8, bits + 64))
    lo = rng.randrange(1, 1 << size)
    width = rng.choice((1, 2, rng.randrange(1, 1 + (1 << (size // 2)))))
    ends = {
        "positive": (lo, lo + width),
        "negative": (-lo - width, -lo),
        "across": (-lo, width),
        "zero": (0, 0),
        "from zero": (0, lo),
        "to zero": (-lo, 0),
        "point": (lo if width % 2 else -lo,) * 2,
    }
    return BinInterval(*ends[kind], bits)


def _rounded(values: list[Fraction], bits: int) -> BinInterval:
    return BinInterval(math.floor(min(values) * 2**bits), math.ceil(max(values) * 2**bits), bits)


def _product(a: BinInterval, b: BinInterval, bits: int) -> BinInterval:
    return _rounded([Fraction(x * y, 1 << (a.bits + b.bits)) for x in (a.lo, a.hi) for y in (b.lo, b.hi)], bits)


def _power(a: BinInterval, exp: int, bits: int) -> BinInterval:
    """``a**exp`` for ``exp > 0`` as 4.2.1 computed it: by squaring from one, 16 bits and those of
    ``exp`` beyond ``bits``."""
    work = bits + exp.bit_length() + 16
    if exp % 2 == 0 and a.lo <= 0 <= a.hi:
        a = BinInterval(0, max(-a.lo, a.hi), a.bits)
    square = _rounded([Fraction(a.lo, 1 << a.bits), Fraction(a.hi, 1 << a.bits)], work)
    out = BinInterval(1 << work, 1 << work, work)
    for k in range(exp.bit_length()):
        if exp >> k & 1:
            out = _product(out, square, work)
        square = _product(square, square, work)
    return _rounded([Fraction(out.lo, 1 << work), Fraction(out.hi, 1 << work)], bits)


class IntervalProductTests(unittest.TestCase):
    def test_products_against_the_four_corners(self) -> None:
        rng = random.Random(556)
        for i in range(10_000):
            a = _interval(rng, rng.choice(SCALES), KINDS[i % 7])
            b = _interval(rng, rng.choice(SCALES), KINDS[i // 7 % 7])
            bits = rng.choice(SCALES)
            with self.subTest(a=a, b=b, bits=bits):
                self.assertEqual(iv_mul(a, b, bits), _product(a, b, bits))

    def test_powers_against_the_squarings_from_one(self) -> None:
        rng = random.Random(557)
        for i in range(1_500):
            a = _interval(rng, rng.choice(SCALES[:10]), KINDS[i % 7])
            exp, bits = rng.choice((1, 2, 3, 4, 5, 7, 8, 12, 31, 32, 33)), rng.choice(SCALES[:10])
            with self.subTest(a=a, exp=exp, bits=bits):
                out = iv_pow_int(a, exp, bits)
                self.assertEqual(out, _power(a, exp, bits))
                for end in {a.lo, a.hi}:
                    value = Fraction(end, 1 << a.bits) ** exp * (1 << bits)
                    self.assertTrue(out.lo <= value <= out.hi)


if __name__ == "__main__":
    unittest.main()
