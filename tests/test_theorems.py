"""Numerical checks of the propositions proved in the paper."""
import unittest

from ceexp import (cumulative_digit_counts, first_primes, legendre, multiplicative_order, residues,
                   rounding_identity_holds, ten_is_square_mod)

N = 20000
PS, DS, RS = residues(N)


class TestResidueStructure(unittest.TestCase):
    def test_prop1_zeros_only_for_2_and_5(self):
        for p, r in zip(PS, RS):
            self.assertEqual(r == 0, p in (2, 5), p)

    def test_prop3_ten_square_classes_mod_40(self):
        for p in PS:
            if p not in (2, 5):
                self.assertEqual(legendre(10, p) == 1, ten_is_square_mod(p), p)

    def test_prop3_quadratic_character(self):
        for p, d, r in zip(PS, DS, RS):
            if p not in (2, 5):
                self.assertEqual(legendre(r, p), legendre(10, p) ** d, p)

    def test_corollary_square_bases_give_only_squares(self):
        ps, ds, rs = residues(3000, base=9)
        for p, r in zip(ps, rs):
            if p not in (2, 3):   # Legendre symbol needs an odd prime not dividing the base
                self.assertEqual(legendre(r, p), 1, p)

    def test_prop4_parity_locked_in_even_length_blocks(self):
        for length in (2, 4):
            parities = {d % 2 for p, d in zip(PS, DS) if len(str(p)) == length}
            self.assertEqual(len(parities), 1, length)

    def test_prop5_value_one_iff_order_divides_d(self):
        for p, d, r in list(zip(PS, DS, RS))[:3000]:
            if p not in (2, 5):
                self.assertEqual(r == 1, d % multiplicative_order(10, p) == 0, p)

    def test_prop6_rounding_identity(self):
        for p, d in list(zip(PS, DS))[:1500]:
            self.assertTrue(rounding_identity_holds(p, d), p)

    def test_digit_counts_consistent(self):
        self.assertEqual(cumulative_digit_counts(first_primes(10)), DS[:10])


if __name__ == "__main__":
    unittest.main()
