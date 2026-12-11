"""Unit tests for ceexp.generators.rings and ceexp.generators.irrationals."""

from __future__ import annotations

from math import isqrt
import unittest

from ceexp.generators import (
    decimal_cross_level_uncovered,
    decimal_level_irreducibles,
    iter_cf_e,
    iter_cf_phi,
    iter_cf_quadratic,
    iter_sqrt_digits,
    iter_z_inv_b_primes,
    iter_z_inv_b_semiprimes,
    take,
)


class TestDecimalRings(unittest.TestCase):
    def test_z_inv_10_primes_and_semiprimes(self) -> None:
        self.assertEqual(
            take(iter_z_inv_b_primes(10), 10),
            [3, 7, 11, 13, 17, 19, 23, 29, 31, 37],
        )
        self.assertEqual(
            take(iter_z_inv_b_semiprimes(10), 10),
            [9, 21, 33, 39, 49, 51, 57, 69, 77, 87],
        )
        # Base 6 excludes 2 and 3.
        self.assertEqual(take(iter_z_inv_b_primes(6), 6), [5, 7, 11, 13, 17, 19])

    def test_decimal_level_irreducibles_and_cross_level(self) -> None:
        # In D_1 x D_1 (base 10): 10*m = a*c with 1 <= a,c <= 9.
        # 10=2*5, 20=4*5, 30=5*6, 40=5*8; while 50,60,70,80,90 have no factor pair <= 9.
        self.assertEqual(decimal_level_irreducibles(1, base=10), [5, 6, 7, 8, 9])
        # In D_2 not covered by D_1 x D_1 (products of 1..9 x 1..9):
        uncov2 = decimal_cross_level_uncovered(2, base=10)
        self.assertIn(11, uncov2)
        self.assertIn(13, uncov2)
        self.assertNotIn(4, uncov2)   # 0.2 * 0.2 = 0.04
        self.assertNotIn(81, uncov2)  # 0.9 * 0.9 = 0.81
        self.assertIn(82, uncov2)


class TestIrrationalGenerators(unittest.TestCase):
    def test_sqrt_digits_matches_isqrt_50_places(self) -> None:
        for d in (2, 3, 5, 7, 13):
            digits = take(iter_sqrt_digits(d, base=10), 50)
            got = "".join(str(x) for x in digits)
            expected = str(isqrt(d * 10**100))[-50:]
            self.assertEqual(got, expected)

        # Base 2 digits of sqrt(2) = 1.0110101000001001...
        b2 = take(iter_sqrt_digits(2, base=2, include_integer_part=True), 17)
        self.assertEqual(b2[:9], [1, 0, 1, 1, 0, 1, 0, 1, 0])

    def test_cf_quadratic_e_and_phi(self) -> None:
        self.assertEqual(take(iter_cf_quadratic(2), 8), [1, 2, 2, 2, 2, 2, 2, 2])
        self.assertEqual(take(iter_cf_quadratic(7), 9), [2, 1, 1, 1, 4, 1, 1, 1, 4])
        self.assertEqual(list(iter_cf_quadratic(9)), [3])
        self.assertEqual(take(iter_cf_e(), 11), [2, 1, 2, 1, 1, 4, 1, 1, 6, 1, 1])
        self.assertEqual(take(iter_cf_phi(), 6), [1, 1, 1, 1, 1, 1])


if __name__ == "__main__":
    unittest.main()
