"""Unit tests for ceexp.operators.positional and ceexp.operators.arithmetic."""

from __future__ import annotations

from fractions import Fraction
from math import gcd, lcm
import unittest

from ceexp import certify_decimal_maps
from ceexp.operators import (
    concat_digits,
    engel_dual_digits,
    engel_dual_fraction,
    format_in_base,
    pad_const,
    pad_func,
    pad_linear,
    rad,
    rad_sequence,
    radical_embed_digits,
    staircase_digits,
)


class TestPositionalOperators(unittest.TestCase):
    def test_m0_m1_m2_and_custom_pad(self) -> None:
        primes = [2, 3, 5, 7, 11]
        self.assertEqual(concat_digits(primes), "235711")
        self.assertEqual(pad_const(primes, zeros=1), "2030507011")
        self.assertEqual(pad_linear(primes), "20030005000070000011")
        # Custom quadratic padding: j^2 zeros before term j >= 2.
        self.assertEqual(pad_func([2, 3, 5], lambda j: j * j), "2000030000000005")
        self.assertEqual(format_in_base(255, 16), "FF")
        self.assertEqual(format_in_base(0, 2), "0")

    def test_powers_of_2_m2_exact_engel_cascade(self) -> None:
        pow2 = [2**k for k in range(1, 18)]
        dig = pad_linear(pow2, max_digits=120)
        cert = certify_decimal_maps(dig, maps=("engel",))
        self.assertEqual(list(cert["engel"].terms[:5]), [5, 500, 5000, 500000, 5000000])


class TestArithmeticOperators(unittest.TestCase):
    def test_rad_and_radical_embed_lattice_valuation(self) -> None:
        self.assertEqual(list(rad_sequence([1, 2, 4, 6, 12, 24, 36, 48, 60])), [1, 2, 2, 6, 6, 6, 6, 6, 30])
        self.assertEqual(radical_embed_digits(6), "23")
        self.assertEqual(radical_embed_digits(12), "23")  # rad(12) == rad(6)
        self.assertEqual(radical_embed_digits(10), "205")
        self.assertEqual(radical_embed_digits(1), "0")

        # Paper 15 Theorem 1(3): Phi_10(lcm(a,c)) + Phi_10(gcd(a,c)) == Phi_10(a) + Phi_10(c)
        def _phi(n: int) -> Fraction:
            d = radical_embed_digits(n)
            return Fraction(int(d), 10 ** len(d)) if d != "0" else Fraction(0)

        for a, c in [(6, 10), (12, 35), (30, 42), (77, 143)]:
            self.assertEqual(_phi(lcm(a, c)) + _phi(gcd(a, c)), _phi(a) + _phi(c))
            self.assertEqual(rad(a), rad(a * a))

    def test_universal_theorem_6_staircase_closed_laws(self) -> None:
        # Primes (k1=4), Semiprimes (k1=3), HCN>=2 (k1=3), HCN_Z10>=3 (k1=2)
        cases = [
            (
                [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101],
                [10, 10, 10, 10, 100, 100],
                [9, 10999, 11000],
            ),
            (
                [4, 6, 9, 10, 14, 15, 21, 22, 25, 26, 33, 34, 35, 38, 39, 46, 49, 51, 55, 57, 58, 62, 65, 69, 74, 77, 82, 85, 86, 87, 91, 93, 94, 95, 106],
                [10, 10, 10, 100, 100, 100],
                [9, 1099, 1100],
            ),
            (
                [3, 9, 21, 63, 189, 441, 567, 693, 2079, 4851, 6237, 9009, 27027, 63063, 81081, 153153],
                [10, 10, 100, 100, 1000, 1000],
                [9, 109, 110],
            ),
        ]
        for seq, exp_engel, exp_pierce in cases:
            dig = staircase_digits(seq, terms=len(seq))
            res = certify_decimal_maps(dig, maps=("engel", "pierce"))
            self.assertEqual(list(res["engel"].terms[:6]), exp_engel)
            self.assertEqual(list(res["pierce"].terms[:3]), exp_pierce)

    def test_engel_dual_recovers_original_sequence(self) -> None:
        primes = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
        f = engel_dual_fraction(primes, terms=12)
        self.assertGreater(f, Fraction(7, 10))
        dig = engel_dual_digits(primes, terms=12, digits=60)
        res = certify_decimal_maps(dig, maps=("engel",))
        self.assertEqual(list(res["engel"].terms[:6]), [2, 3, 5, 7, 11, 13])


if __name__ == "__main__":
    unittest.main()
