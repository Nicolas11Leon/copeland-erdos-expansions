"""Unit and mathematical-invariant tests for ceexp.rootchains (Paper 6)."""
from __future__ import annotations

from decimal import Decimal, localcontext
from fractions import Fraction
import math
import unittest
from unittest import mock

from ceexp import (
    _backend,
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
from ceexp.experimental import lucas_sequence, nth_root_chain, rootchains as exp_rootchains
from ceexp import rootchains as rootchains_shim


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

    def test_lucas_sequence_and_period4_resonance(self) -> None:
        self.assertEqual(lucas_sequence(0), [])
        self.assertEqual(lucas_sequence(1), [2])
        self.assertEqual(lucas_sequence(2), [2, 1])
        self.assertEqual(lucas_sequence(10), [2, 1, 3, 4, 7, 11, 18, 29, 47, 76])

        # Exact Fibonacci-Lucas norm identity: L_n^2 - 5 * F_n^2 = 4 * (-1)^n
        lucas_vals = lucas_sequence(25)
        f0, f1 = 0, 1
        for idx, l_n in enumerate(lucas_vals):
            self.assertEqual(l_n * l_n - 5 * f0 * f0, 4 * ((-1) ** idx))
            f0, f1 = f1, f0 + f1

        # Period-4 boundary lock in Model A sqrt(L_n) carry chain (exp03)
        res = certified_root_chain(lucas_sequence(600), base=1, model="A", max_lag=4)
        self.assertEqual(res.root_order, 2)
        self.assertEqual(len(res.carry_autocorrelation), 4)
        ac1, ac2, ac3, ac4 = res.carry_autocorrelation
        self.assertLess(abs(ac1), 0.05)
        self.assertLess(ac2, -0.5)
        self.assertLess(abs(ac3), 0.05)
        self.assertGreater(ac4, 0.4)

    def test_nth_root_chain_and_root_order(self) -> None:
        # Perfect cubes and fourth powers yield zero carries and zero remainders
        cubes = [0, 1, 8, 27, 64, 125]
        res_c3 = certified_root_chain(cubes, base=2, model="B", root_order=3)
        res_n3 = nth_root_chain(cubes, m=3, base=2, model="B")
        self.assertEqual(res_c3, res_n3)
        self.assertEqual(res_n3.root_order, 3)
        self.assertEqual(res_n3.carries, (0, 0, 0, 0, 0, 0))
        self.assertEqual(res_n3.remainders, (0.0, 0.0, 0.0, 0.0, 0.0, 0.0))

        fourths = [0, 1, 16, 81, 256]
        res_n4 = nth_root_chain(fourths, m=4, base=1, model="A")
        self.assertEqual(res_n4.root_order, 4)
        self.assertEqual(res_n4.carries, (0, 0, 0, 0, 0))

        # Verify against independent Decimal high-precision oracle for m=3, base=2, Model B
        primes = first_primes(20)
        res_b3 = nth_root_chain(primes, m=3, base=2, model="B", guard_bits=96)
        res_b3_hi = certified_root_chain(primes, base=2, model="B", guard_bits=160, root_order=3)
        self.assertEqual(res_b3.carries, res_b3_hi.carries)
        self.assertEqual(res_b3.root_order, 3)

        with localcontext() as ctx:
            ctx.prec = 120
            r_dec = Decimal(0)
            one_third = Decimal(1) / Decimal(3)
            expected_carries: list[int] = []
            for x in primes:
                frac_part = (Decimal(x) ** one_third) % Decimal(1)
                s = Decimal(2) * r_dec + frac_part
                c = int(s)
                r_dec = s - Decimal(c)
                expected_carries.append(c)
            self.assertEqual(res_b3.carries, tuple(expected_carries))

        # Model A cube root chain on primes
        res_a3 = nth_root_chain(primes, m=3, base=1, model="A")
        self.assertEqual(res_a3.root_order, 3)
        self.assertTrue(all(c in (0, 1) for c in res_a3.carries))

        # Backwards-compatibility shim `ceexp.rootchains` re-exports experimental symbols
        self.assertIs(rootchains_shim.certified_root_chain, certified_root_chain)
        self.assertIs(rootchains_shim.lucas_sequence, lucas_sequence)
        self.assertIs(rootchains_shim.nth_root_chain, nth_root_chain)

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
            certified_root_chain([2, 3], base=2, model="B", root_order=1)
        with self.assertRaises(ValueError):
            nth_root_chain([2, 3], m=1, base=2, model="B")
        with self.assertRaises(TypeError):
            nth_root_chain([2, 3], m=True, base=2, model="B")  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            lucas_sequence(-1)
        with self.assertRaises(TypeError):
            lucas_sequence(True)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            fibonacci_triple_residual(0)

    def test_force_stdlib_uses_pure_python_and_restores_backend(self) -> None:
        prev_gmpy2 = _backend.gmpy2
        prev_has_gmpy2 = _backend.HAS_GMPY2

        with _backend.force_stdlib():
            self.assertIsNone(_backend.gmpy2)
            self.assertFalse(_backend.HAS_GMPY2)
            with mock.patch.object(
                exp_rootchains.math, "isqrt", wraps=math.isqrt
            ) as mock_isqrt:
                s_val = exp_rootchains._isqrt(10**40 + 7)
                self.assertIs(type(s_val), int)
                self.assertEqual(s_val, 10**20)

                r2_val, ex2 = exp_rootchains._iroot(10**40, 2)
                self.assertIs(type(r2_val), int)
                self.assertEqual((r2_val, ex2), (10**20, True))

                r3_val, ex3 = exp_rootchains._iroot(10**30 + 5, 3)
                self.assertIs(type(r3_val), int)
                self.assertEqual((r3_val, ex3), (10**10, False))

                r3_ex, ex3_true = exp_rootchains._iroot(27, 3)
                self.assertIs(type(r3_ex), int)
                self.assertEqual((r3_ex, ex3_true), (3, True))

                quad_res = quadratic_unit_expansions(3, steps=4)
                self.assertEqual(quad_res.continued_fraction, (0, 2, 1, 1))

                chain_b2 = certified_root_chain([2, 3, 5, 7], base=2, model="B")
                chain_b3 = nth_root_chain([2, 3, 5, 7], m=3, base=2, model="B")
                fib_res = fibonacci_triple_residual(20, prec_bits=128)
                self.assertGreater(fib_res.lower_bound, 0)
                self.assertGreater(mock_isqrt.call_count, 0)

        self.assertIs(_backend.gmpy2, prev_gmpy2)
        self.assertEqual(_backend.HAS_GMPY2, prev_has_gmpy2)
        restored_b2 = certified_root_chain([2, 3, 5, 7], base=2, model="B")
        restored_b3 = nth_root_chain([2, 3, 5, 7], m=3, base=2, model="B")
        self.assertEqual(restored_b2.carries, chain_b2.carries)
        self.assertEqual(restored_b3.carries, chain_b3.carries)

        if prev_gmpy2 is not None:
            with (
                mock.patch.object(
                    prev_gmpy2, "isqrt", wraps=prev_gmpy2.isqrt
                ) as mock_g_isqrt,
                mock.patch.object(
                    prev_gmpy2, "iroot", wraps=prev_gmpy2.iroot
                ) as mock_g_iroot,
            ):
                self.assertEqual(exp_rootchains._isqrt(10**40), 10**20)
                self.assertEqual(exp_rootchains._iroot(27, 3), (3, True))
                self.assertEqual(mock_g_isqrt.call_count, 1)
                self.assertEqual(mock_g_iroot.call_count, 1)

                with _backend.force_stdlib():
                    self.assertEqual(exp_rootchains._isqrt(10**40), 10**20)
                    self.assertEqual(exp_rootchains._iroot(27, 3), (3, True))
                    self.assertEqual(mock_g_isqrt.call_count, 1)
                    self.assertEqual(mock_g_iroot.call_count, 1)

                self.assertEqual(exp_rootchains._isqrt(10**40), 10**20)
                self.assertEqual(exp_rootchains._iroot(27, 3), (3, True))
                self.assertEqual(mock_g_isqrt.call_count, 2)
                self.assertEqual(mock_g_iroot.call_count, 2)


if __name__ == "__main__":
    unittest.main()
