"""``iv_to_decimal_enclosure`` (#425): the smallest interval of decimals that holds a dyadic interval.

Checked by exact ``Fraction`` arithmetic on intervals of both signs, across zero, degenerate and
wide, from 0 to 601 places, and against the ``"floor"`` and ``"ceil"`` texts of
``iv_to_decimal_rounded``, which run natively from 600 places on with ``ceexp-core``. The texts
of ``iv_to_decimal_bounds``, truncated toward zero, are digits, not bounds.
"""

from __future__ import annotations

import re
import unittest
from fractions import Fraction

from ceexp.compute import interval_ops as io

BITS = (0, 1, 3, 7, 53, 128, 4096)
PLACES = (0, 1, 2, 7, 64, 599, 600, 601)


class TestDecimalEnclosure(unittest.TestCase):
    def test_examples(self) -> None:
        enclosure = io.iv_to_decimal_enclosure
        # 1/8 truncated at two places has the digits 0.12; [0.12, 0.13] holds it.
        self.assertEqual(enclosure(io.BinInterval(1, 1, 3), 2), ("0.12", "0.13"))
        self.assertEqual(io.iv_to_decimal_bounds(io.BinInterval(1, 1, 3), 2), ("0.12", "0.12", True))
        self.assertEqual(enclosure(io.BinInterval(-1, -1, 3), 2), ("-0.13", "-0.12"))
        self.assertEqual(io.iv_to_decimal_bounds(io.BinInterval(-1, -1, 3), 2), ("-0.12", "-0.12", True))
        self.assertEqual(enclosure(io.BinInterval(-1, 1, 4), 2), ("-0.07", "0.07"))
        self.assertEqual(enclosure(io.BinInterval(1, 1, 1), 1), ("0.5", "0.5"))
        self.assertEqual(enclosure(io.BinInterval(0, 0, 9), 3), ("0.000", "0.000"))
        self.assertEqual(enclosure(io.BinInterval(-5, -5, 1), 0), ("-3", "-2"))
        with self.assertRaisesRegex(ValueError, "digits must be non-negative"):
            enclosure(io.BinInterval(1, 2, 3), -1)

    def test_smallest_enclosure_by_exact_arithmetic(self) -> None:
        checked = 0
        for p in BITS:
            for d in PLACES:
                text = re.compile(r"-?\d+" if d == 0 else rf"-?\d+\.\d{{{d}}}")
                ulp = Fraction(1, 10**d)
                for i in (-21, -2, -1, 0, 1, 2, 17, 1 << p, -(1 << p) - 5):
                    for j in (i, i + 1, i + 3, abs(i) + 2):
                        iv = io.BinInterval(i, j, p)
                        lo_text, hi_text = io.iv_to_decimal_enclosure(iv, d)
                        with self.subTest(p=p, d=d, i=i, j=j):
                            self.assertRegex(lo_text, text)
                            self.assertRegex(hi_text, text)
                            lo, hi = Fraction(lo_text), Fraction(hi_text)
                            x, y = Fraction(i, 1 << p), Fraction(j, 1 << p)
                            self.assertTrue(lo <= x and y <= hi)
                            # Neither decimal can move one unit inward: the pair is the smallest.
                            self.assertTrue(lo + ulp > x and hi - ulp < y)
                            self.assertEqual(lo_text == hi_text, x == y == lo)
                            floor = io.iv_to_decimal_rounded(iv, d, "floor")
                            ceil = io.iv_to_decimal_rounded(iv, d, "ceil")
                            self.assertEqual((lo_text, hi_text), (floor[0], ceil[1]))
                        checked += 1
        self.assertEqual(checked, len(BITS) * len(PLACES) * 9 * 4)


if __name__ == "__main__":
    unittest.main()
