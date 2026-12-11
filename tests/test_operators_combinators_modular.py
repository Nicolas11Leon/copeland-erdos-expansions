"""Unit tests for ceexp.operators.combinators and ceexp.operators.modular."""

from __future__ import annotations

from fractions import Fraction
import unittest

from ceexp.operators import (
    cross_pad,
    diag_add,
    diag_mul,
    diag_rad,
    extinction_mask,
    hex_combine,
    interleave,
    iter_modular_residue,
    mobius_teichmuller_antiseq,
    modular_power_residue,
    normalized_residue_fraction,
)


class TestCombinators(unittest.TestCase):
    def test_interleave_and_diagonals(self) -> None:
        evens = [2, 4, 6]
        odds = [1, 3, 5]
        self.assertEqual(list(interleave(evens, odds)), [2, 1, 4, 3, 6, 5])
        self.assertEqual(list(diag_mul(evens, odds)), [2, 12, 30])
        self.assertEqual(list(diag_add(evens, odds)), [3, 7, 11])
        self.assertEqual(list(diag_rad([2, 4, 6], [6, 9, 12])), [6, 6, 6])

    def test_cross_pad_and_hex_combine(self) -> None:
        self.assertEqual(cross_pad([2, 3, 5, 7], [1, 2, 3]), "2030050007")
        self.assertEqual(
            cross_pad([2, 3, 5, 7], [1, 20, 3], cap_zeros=4),
            "203000050007",
        )
        # Ternary hex_combine: values mod mod_seq, spaced by zeros_seq.
        self.assertEqual(
            hex_combine([10, 15, 22], [1, 2], [7, 11, 10]),
            "304002",
        )


class TestModularOperators(unittest.TestCase):
    def test_fermat_extinction_and_antisequence(self) -> None:
        # Powers of 2 extinguish completely in even bases (b = 2, 6, 10).
        pow2 = [2**k for k in range(1, 12)]
        self.assertTrue(all(extinction_mask(pow2, base=2)))
        self.assertTrue(all(extinction_mask(pow2, base=10)))
        # In base 3, 3^(2^k) == 1 (mod 2^k) for k >= 1 by LTE.
        self.assertEqual(list(iter_modular_residue(pow2, base=3)), [1] * len(pow2))

        # Primes p > 2 satisfy f_2(p) = 2 => g_2(p) = 0.
        for p in (3, 5, 7, 11, 13, 17, 19, 23):
            self.assertEqual(modular_power_residue(p, base=2), 2)
            self.assertEqual(mobius_teichmuller_antiseq(p, base=2), 0)
            self.assertEqual(normalized_residue_fraction(p, base=2), Fraction(2, p))

        # Fermat pseudoprime 341 = 11 * 31 also has f_2(341) = 2.
        self.assertEqual(modular_power_residue(341, base=2), 2)


if __name__ == "__main__":
    unittest.main()
