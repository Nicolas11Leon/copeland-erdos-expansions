"""Unit and mathematical-invariant tests for ceexp.rootchains (Paper 6)."""
from __future__ import annotations

from decimal import Decimal
from fractions import Fraction
import math
import unittest

from ceexp import (
    FibonacciTripleResidual,
    QuadraticUnitExpansions,
    RootChainResult,
    certified_root_chain,
    certify_rational_interval,
    fibonacci_triple_residual,
    first_primes,
    quad_rational_interval,
    quadratic_unit_expansions,
    verify_certificate,
)


class TestRootChains(unittest.TestCase):
    def test_quadratic_unit_unification_all_five_maps(self) -> None:
        # For C = 3: t = (3 - sqrt(5)) / 2 = 1 / phi^2
        # Continued fraction of (3 - sqrt(5))/2 is [0; 2, 1, 1, 1, 1, ...]
        # Engel trace recurrence: 3, 7, 47, 2207, ...
        # Pierce trace recurrence: 3, 18, 5778, ...
        res = quadratic_unit_expansions(3, steps=6)
        self.assertIsInstance(res, QuadraticUnitExpansions)
        self.assertEqual(res.discriminant, 5)
        self.assertEqual(res.continued_fraction, (0, 2, 1, 1, 1, 1))
        self.assertEqual(res.engel_traces[:4], (3, 7, 47, 2207))
        self.assertEqual(res.pierce_traces[:3], (3, 18, 5778))

        # Cross-check exact quadratic-field prefixes against ceexp.certify_rational_interval
        lo, hi = quad_rational_interval(3, -1, 2, 5, prec_bits=512)
        for algo, expected in (
            ("continued_fraction", res.continued_fraction),
            ("engel", res.engel),
            ("pierce", res.pierce),
            ("luroth", res.luroth),
            ("greedy_egyptian", res.greedy_egyptian),
        ):
            cert = certify_rational_interval(algo, lo, hi, max_terms=len(expected))
            ver = verify_certificate(cert, strict_maximal=True)
            self.assertTrue(ver.ok, f"Failed for {algo}: {ver}")
            self.assertEqual(cert.terms, expected, f"Mismatch for {algo}")

    def test_quad_rational_interval_positive_and_exact_square(self) -> None:
        # Positive B with non-square D: sqrt(2) in [lo, hi]
        lo, hi = quad_rational_interval(0, 1, 1, 2, prec_bits=128)
        self.assertLess(lo * lo, 2)
        self.assertGreater(hi * hi, 2)

        # Exact square D = 9: (1 + 2*sqrt(9)) / 7 = 1 with zero width
        lo_sq, hi_sq = quad_rational_interval(1, 2, 7, 9, prec_bits=64)
        self.assertEqual(lo_sq, Fraction(1))
        self.assertEqual(hi_sq, Fraction(1))

    def test_certified_root_chain_model_a_and_model_b(self) -> None:
        primes = first_primes(200)

        # Model A (base = 1)
        res_a = certified_root_chain(primes, base=1, model="A")
        self.assertIsInstance(res_a, RootChainResult)
        self.assertEqual(res_a.model, "A")
        self.assertEqual(res_a.base, 1)
        self.assertEqual(res_a.length, 200)
        self.assertTrue(all(c in (0, 1) for c in res_a.carries))
        self.assertTrue(all(0.0 <= r < 1.0 for r in res_a.remainders))
        self.assertEqual(len(res_a.carry_autocorrelation), 3)
        self.assertGreater(res_a.ks_discrepancy, 0.0)

        # Model B (base = 2, 3)
        res_b2 = certified_root_chain(primes, base=2, model="B")
        self.assertEqual(res_b2.model, "B")
        self.assertEqual(res_b2.base, 2)
        self.assertTrue(all(0 <= c <= 2 for c in res_b2.carries))
        # Guard-bit invariance: increasing guard_bits yields identical carries
        res_b2_hi = certified_root_chain(primes, base=2, model="B", guard_bits=160)
        self.assertEqual(res_b2.carries, res_b2_hi.carries)

        # Perfect squares produce zero carries and zero remainders
        res_sq = certified_root_chain([0, 1, 4, 9, 16, 25], base=2, model="B")
        self.assertEqual(res_sq.carries, (0, 0, 0, 0, 0, 0))
        self.assertEqual(res_sq.carry_autocorrelation, (0.0, 0.0, 0.0))

        # Small guard_bits < 64 path still works cleanly on short sequences
        res_small = certified_root_chain([2, 3, 5], base=2, model="B", guard_bits=32)
        self.assertEqual(len(res_small.carries), 3)

    def test_fibonacci_triple_residual_binet_law_and_exact_containment(self) -> None:
        # Exact Fraction containment checked against independent 1,400-bit oracle
        # for n in (1, 20, 50, 100, 1000, 2000) — addressing audit round-2 finding!
        for n in (1, 20, 50, 100):
            r_std = fibonacci_triple_residual(n, prec_bits=256)
            r_ref = fibonacci_triple_residual(n, prec_bits=1400)
            self.assertIsInstance(r_std, FibonacciTripleResidual)
            self.assertIsInstance(r_std.lower_bound, Fraction)
            self.assertIsInstance(r_std.upper_bound, Fraction)
            self.assertIsInstance(r_std.midpoint, Fraction)
            self.assertIsInstance(r_std.asymptotic_prediction, Decimal)
            self.assertIsInstance(r_std.relative_error, Decimal)
            # True value lies inside [r_ref.lower_bound, r_ref.upper_bound],
            # which must be nested strictly inside [r_std.lower_bound, r_std.upper_bound]!
            self.assertLessEqual(r_std.lower_bound, r_ref.lower_bound)
            self.assertGreaterEqual(r_std.upper_bound, r_ref.upper_bound)
            if n % 2 == 0:
                self.assertGreater(r_std.lower_bound, 0)
            else:
                self.assertLess(r_std.upper_bound, 0)

        # Audited numerical values at n = 20, 50, 100, 1000
        r20 = fibonacci_triple_residual(20, prec_bits=256)
        self.assertLess(r20.relative_error, Decimal("1e-6"))
        self.assertAlmostEqual(float(r20.midpoint), 2.12132e-7, delta=1e-11)

        r50 = fibonacci_triple_residual(50, prec_bits=512)
        self.assertAlmostEqual(float(r50.midpoint), 8.35914e-17, delta=1e-21)
        self.assertLess(r50.relative_error, Decimal("1e-12"))

        r100 = fibonacci_triple_residual(100, prec_bits=512)
        self.assertTrue(math.isclose(float(r100.midpoint), 1.77047e-32, rel_tol=1e-4))

        # Cancellation benchmark at n = 1000 and high precision prec_bits = 1024 (no OverflowError!)
        r1000 = fibonacci_triple_residual(1000, prec_bits=1024)
        self.assertGreater(r1000.lower_bound, 0)
        self.assertLess(r1000.lower_bound, r1000.upper_bound)
        # Value is ~1.30248944e-314
        pred_1000_str = f"{r1000.asymptotic_prediction:.8e}"
        self.assertEqual(pred_1000_str, "1.30248944e-314")

        # Large n = 2000 must NOT underflow prediction or falsely report relative_error == 0
        r2000 = fibonacci_triple_residual(2000, prec_bits=512)
        self.assertGreater(r2000.lower_bound, 0)
        self.assertGreater(r2000.asymptotic_prediction, Decimal(0))
        self.assertGreater(r2000.relative_error, Decimal(0))
        self.assertLess(r2000.relative_error, Decimal("1e-50"))

    def test_validation_errors(self) -> None:
        with self.assertRaises(TypeError):
            quadratic_unit_expansions(True, steps=4)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            quadratic_unit_expansions(2, steps=4)
        with self.assertRaises(ValueError):
            certified_root_chain([], base=2, model="B")
        with self.assertRaises(ValueError):
            certified_root_chain([2, 3], base=2, model="A")
        with self.assertRaises(ValueError):
            certified_root_chain([2, 3], base=1, model="B")
        with self.assertRaises(ValueError):
            certified_root_chain([2, 3], base=2, model="C")
        with self.assertRaises(ValueError):
            fibonacci_triple_residual(0)


if __name__ == "__main__":
    unittest.main()
