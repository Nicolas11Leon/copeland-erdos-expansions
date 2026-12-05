"""Unit and mathematical-invariant tests for ceexp.nicolian (Paper 7)."""
from __future__ import annotations

from fractions import Fraction
import unittest

import ceexp
from ceexp import (
    DiscriminantBridgeResult,
    certify_legendre_constant,
    discriminant_bridge,
    fractional_nicolian,
    half_nicolian,
    hypercube_corner_rank,
    inverse_nicolian,
    is_full_product_lattice,
    kth_power_nicolian,
    legendre_bitstream,
    nicolian,
    partial_nicolian,
    verify_certificate,
)


class TestNicolianOperators(unittest.TestCase):
    def test_five_members_basic_identities(self) -> None:
        # At n = 1 all five members equal 0
        self.assertEqual(nicolian(2, 1), Fraction(0))
        self.assertEqual(inverse_nicolian(2, 1), Fraction(0))
        self.assertEqual(kth_power_nicolian(2, 3, 1), Fraction(0))
        self.assertEqual(half_nicolian(2, 1), Fraction(0))
        self.assertEqual(fractional_nicolian(2, 3, 1), Fraction(0))

        # Fermat's Little Theorem: N_b(p) = (b mod p) / p and N_b^{(-1)}(p) = (b^{-1} mod p) / p
        for p in (5, 7, 11, 13, 29):
            for b in (2, 3, 10):
                if b % p != 0:
                    self.assertEqual(nicolian(b, p), Fraction(b % p, p))
                    self.assertEqual(inverse_nicolian(b, p), Fraction(pow(b, -1, p), p))
                    self.assertEqual(kth_power_nicolian(b, 2, p), Fraction(b % p, p))

        # Half-Nicolian detects Legendre symbol on odd primes
        for p in (3, 5, 7, 11, 13, 17, 19, 23):
            for b in (2, 3, 5):
                if b % p == 0:
                    continue
                val = half_nicolian(b, p)
                leg = ceexp.legendre(b, p)
                if leg == 1:
                    self.assertEqual(val, Fraction(1, p))
                else:
                    self.assertEqual(val, Fraction(p - 1, p))

        # Cubic reflection: for p == 1 (mod 3) and b not a cube mod p,
        # N_b^{(1/3)}(p) + N_{b^2}^{(1/3)}(p) = 1 - 1/p
        for p in (7, 13, 19, 31, 37):
            r = pow(2, (p - 1) // 3, p)
            if r != 1:
                self.assertEqual(
                    fractional_nicolian(2, 3, p) + fractional_nicolian(4, 3, p),
                    Fraction(p - 1, p),
                )

    def test_partial_and_vectorial_nicolian(self) -> None:
        bases = (2, 3, 5)
        # Full vectorial
        vec = partial_nicolian(bases, 7, mode="standard")
        self.assertEqual(vec, (Fraction(2, 7), Fraction(3, 7), Fraction(5, 7)))

        # Single-axis partial Nicolian (axis 1 only)
        p1 = partial_nicolian(bases, 7, active_axes=(1,), mode="standard")
        self.assertEqual(p1, (Fraction(0), Fraction(3, 7), Fraction(0)))

        # Multi-axis partial Nicolian (axes 0 and 2) across all modes
        p_inv = partial_nicolian(bases, 7, active_axes=(0, 2), mode="inverse")
        self.assertEqual(p_inv, (inverse_nicolian(2, 7), Fraction(0), inverse_nicolian(5, 7)))

        p_k = partial_nicolian(bases, 15, active_axes=(0,), mode="kth_power", k=2)
        self.assertEqual(p_k, (kth_power_nicolian(2, 2, 15), Fraction(0), Fraction(0)))

        p_half = partial_nicolian(bases, 11, active_axes=(0, 1), mode="half")
        self.assertEqual(p_half, (half_nicolian(2, 11), half_nicolian(3, 11), Fraction(0)))

        p_frac = partial_nicolian(bases, 13, active_axes=(2,), mode="fractional", x=3)
        self.assertEqual(p_frac, (Fraction(0), Fraction(0), fractional_nicolian(5, 3, 13)))

    def test_full_product_lattice_iff_criterion(self) -> None:
        # Theorem 5(c): full product iff gcd(b_i, b_j) in {1, 2} for all i < j
        self.assertTrue(is_full_product_lattice((2, 3)))
        self.assertTrue(is_full_product_lattice((4, 6)))  # gcd(4, 6) = 2 -> FULL!
        self.assertTrue(is_full_product_lattice((2, 6, 10)))  # pairwise gcd = 2 -> FULL!
        self.assertFalse(is_full_product_lattice((6, 9)))  # gcd(6, 9) = 3 -> proper sublattice
        self.assertFalse(is_full_product_lattice((4, 8)))  # gcd(4, 8) = 4 -> proper sublattice
        self.assertFalse(is_full_product_lattice((2, 6, 9)))

    def test_hypercube_corner_rank_law(self) -> None:
        # Independent primes -> full rank d, 2^d corners
        rank, corners = hypercube_corner_rank((2, 3, 5))
        self.assertEqual(rank, 3)
        self.assertEqual(len(corners), 8)

        # (2, 3, 6): 6 = 2*3 -> rank 2, 4 corners with e_0 ^ e_1 == e_2
        rank2, corners2 = hypercube_corner_rank((2, 3, 6))
        self.assertEqual(rank2, 2)
        self.assertEqual(len(corners2), 4)
        for e0, e1, e2 in corners2:
            self.assertEqual(e0 ^ e1, e2)

        # Perfect square base 4 -> rank 0, 1 corner (0,)
        rank0, corners0 = hypercube_corner_rank((4,))
        self.assertEqual(rank0, 0)
        self.assertEqual(corners0, frozenset({(0,)}))

    def test_discriminant_bridge_papers_6_and_7(self) -> None:
        # Verify split and inert regimes across multiple traces C and primes p
        for C in (3, 4, 5, 7, 10):
            delta = C * C - 4
            for p in (5, 7, 11, 13, 17, 19, 23, 29):
                if delta % p == 0:
                    continue
                res = discriminant_bridge(C, p)
                self.assertIsInstance(res, DiscriminantBridgeResult)
                self.assertEqual(res.discriminant, delta)
                self.assertEqual(res.order_modulus, p - res.legendre_symbol)
                self.assertEqual(res.dickson_trace_mod_p, 2 % p)
                self.assertTrue(res.unit_power_is_one)
                if res.legendre_symbol == 1:
                    self.assertEqual(res.regime, "split")
                    self.assertEqual(res.half_nicolian_value, Fraction(1, p))
                else:
                    self.assertEqual(res.regime, "inert")
                    self.assertEqual(res.half_nicolian_value, Fraction(p - 1, p))

        # Ramified prime p | Delta raises ValueError (C=3 -> Delta=5, p=5)
        with self.assertRaises(ValueError):
            discriminant_bridge(3, 5)

    def test_legendre_bitstream_and_certification(self) -> None:
        # Byte-packed residue-table and general Euler paths match bit-by-bit
        # across edge lengths (non-multiples and multiples of 8)
        for n_len in (1, 7, 8, 9, 100, 257):
            odd_primes = ceexp.first_primes(n_len + 1)[1:]
            for b in (2, 3, 5, 10, 7):
                num, n_bits = legendre_bitstream(b, n_len)
                self.assertEqual(n_bits, n_len)
                expected = 0
                for p in odd_primes:
                    expected = (expected << 1) | (1 if (pow(b, p >> 1, p) << 1) > p else 0)
                self.assertEqual(num, expected, f"Mismatch for b={b}, n_len={n_len}")

        # Direct certification bridge via ceexp.certify_rational_interval
        cert = certify_legendre_constant(2, 120, algorithm="continued_fraction")
        ver = verify_certificate(cert, strict_maximal=True)
        self.assertTrue(ver.ok)
        self.assertEqual(ver.status, "OK")
        self.assertGreater(len(cert.terms), 10)

    def test_validation_errors(self) -> None:
        with self.assertRaises(TypeError):
            nicolian(True, 5)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            nicolian(1, 5)
        with self.assertRaises(ValueError):
            inverse_nicolian(2, 4)
        with self.assertRaises(ValueError):
            partial_nicolian((), 5)
        with self.assertRaises(ValueError):
            partial_nicolian((2, 3), 5, active_axes=(2,))
        with self.assertRaises(ValueError):
            partial_nicolian((2, 3), 5, mode="unknown")
        with self.assertRaises(ValueError):
            is_full_product_lattice(())
        with self.assertRaises(ValueError):
            hypercube_corner_rank(())


if __name__ == "__main__":
    unittest.main()
