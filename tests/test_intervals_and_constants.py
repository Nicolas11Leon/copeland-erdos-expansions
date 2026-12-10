"""Unit, mathematical-invariant, and dual-backend tests for ceexp.intervals."""
from __future__ import annotations

import ast
from fractions import Fraction
import math
from pathlib import Path
import random
import sys
import unittest

import ceexp
from ceexp import ExactInterval, _backend, certify_constant, verify_certificate
from ceexp.intervals import (
    BUILTIN_CONSTANTS,
    e_interval,
    is_wieferich_prime,
    leonian_primes_interval,
    ln2_interval,
    mobius,
    mobius_residue_antisequence,
    pi_interval,
    teichmuller_digits,
    teichmuller_lift,
    teichmuller_real_interval,
)


class TestExactInterval(unittest.TestCase):
    def test_construction_properties_and_predicates(self) -> None:
        iv = ExactInterval(Fraction(1, 4), Fraction(3, 4))
        self.assertEqual(iv.lo, Fraction(1, 4))
        self.assertEqual(iv.hi, Fraction(3, 4))
        self.assertEqual(iv.width, Fraction(1, 2))
        self.assertEqual(iv.midpoint, Fraction(1, 2))
        self.assertFalse(iv.is_point)
        self.assertTrue(iv.contains(Fraction(1, 4)))
        self.assertTrue(iv.contains(Fraction(1, 2)))
        self.assertTrue(iv.contains(Fraction(3, 4)))
        self.assertFalse(iv.contains(0))
        self.assertFalse(iv.contains(1))
        self.assertIn(Fraction(1, 2), iv)
        self.assertNotIn("bad", iv)
        self.assertNotIn(True, iv)

        sub = ExactInterval(Fraction(1, 3), Fraction(2, 3))
        self.assertTrue(iv.contains(sub))
        self.assertIn(sub, iv)
        self.assertFalse(sub.contains(iv))

        pt = ExactInterval.point(3)
        self.assertTrue(pt.is_point)
        self.assertEqual(pt.width, Fraction(0))
        self.assertEqual(pt.midpoint, Fraction(3))
        self.assertEqual(ExactInterval.from_bounds(1, 2), ExactInterval(Fraction(1), Fraction(2)))

        dec = ExactInterval.from_decimal_digits("25")
        self.assertEqual(dec, ExactInterval(Fraction(25, 100), Fraction(26, 100)))
        self.assertEqual(ExactInterval.from_decimal_digits(""), ExactInterval(Fraction(0), Fraction(1)))

        other = ExactInterval(Fraction(1, 2), Fraction(5, 4))
        self.assertTrue(iv.overlaps(other))
        self.assertEqual(iv.intersect(other), ExactInterval(Fraction(1, 2), Fraction(3, 4)))
        self.assertEqual(iv.hull(other), ExactInterval(Fraction(1, 4), Fraction(5, 4)))

        disjoint = ExactInterval(Fraction(2), Fraction(3))
        self.assertFalse(iv.overlaps(disjoint))
        with self.assertRaises(ValueError):
            iv.intersect(disjoint)

    def test_exact_arithmetic_and_powers(self) -> None:
        a = ExactInterval(Fraction(1, 2), Fraction(3, 2))
        b = ExactInterval(Fraction(2), Fraction(4))

        self.assertEqual(+a, a)
        self.assertEqual(-a, ExactInterval(Fraction(-3, 2), Fraction(-1, 2)))
        self.assertEqual(abs(a), a)
        self.assertEqual(abs(-a), a)
        straddle = ExactInterval(Fraction(-3), Fraction(2))
        self.assertEqual(abs(straddle), ExactInterval(Fraction(0), Fraction(3)))

        self.assertEqual(a + b, ExactInterval(Fraction(5, 2), Fraction(11, 2)))
        self.assertEqual(a + 1, ExactInterval(Fraction(3, 2), Fraction(5, 2)))
        self.assertEqual(1 + a, ExactInterval(Fraction(3, 2), Fraction(5, 2)))
        self.assertEqual(a.shift(Fraction(1, 2)), ExactInterval(Fraction(1), Fraction(2)))

        self.assertEqual(b - a, ExactInterval(Fraction(1, 2), Fraction(7, 2)))
        self.assertEqual(2 - a, ExactInterval(Fraction(1, 2), Fraction(3, 2)))
        self.assertEqual(a - Fraction(1, 2), ExactInterval(Fraction(0), Fraction(1)))

        self.assertEqual(a * b, ExactInterval(Fraction(1), Fraction(6)))
        self.assertEqual(2 * a, ExactInterval(Fraction(1), Fraction(3)))
        self.assertEqual((-2) * a, ExactInterval(Fraction(-3), Fraction(-1)))

        self.assertEqual(b.reciprocal(), ExactInterval(Fraction(1, 4), Fraction(1, 2)))
        self.assertEqual((-b).reciprocal(), ExactInterval(Fraction(-1, 2), Fraction(-1, 4)))
        self.assertEqual(a / b, ExactInterval(Fraction(1, 8), Fraction(3, 4)))
        self.assertEqual(1 / b, ExactInterval(Fraction(1, 4), Fraction(1, 2)))
        self.assertEqual(b / 2, ExactInterval(Fraction(1), Fraction(2)))

        # Tight integer powers (no dependency blowup on even powers straddling 0)
        self.assertEqual(straddle**0, ExactInterval(Fraction(1), Fraction(1)))
        self.assertEqual(straddle**2, ExactInterval(Fraction(0), Fraction(9)))
        self.assertEqual(straddle**3, ExactInterval(Fraction(-27), Fraction(8)))
        self.assertEqual(ExactInterval(Fraction(-4), Fraction(-2)) ** 2, ExactInterval(Fraction(4), Fraction(16)))
        self.assertEqual(b**2, ExactInterval(Fraction(4), Fraction(16)))
        self.assertEqual(b ** (-1), b.reciprocal())
        self.assertEqual(b ** (-2), ExactInterval(Fraction(1, 16), Fraction(1, 4)))

    def test_randomized_outward_containment_invariants(self) -> None:
        rng = random.Random(20261207)
        for _ in range(100):
            a1, a2 = sorted([Fraction(rng.randint(-10, 10), rng.randint(1, 7)) for _ in range(2)])
            b1, b2 = sorted([Fraction(rng.randint(-10, 10), rng.randint(1, 7)) for _ in range(2)])
            ia = ExactInterval(a1, a2)
            ib = ExactInterval(b1, b2)
            # Sample endpoints and midpoint
            xs = (a1, ia.midpoint, a2)
            ys = (b1, ib.midpoint, b2)
            for x in xs:
                self.assertIn(abs(x), abs(ia))
                self.assertIn(x**2, ia**2)
                self.assertIn(x**3, ia**3)
                for y in ys:
                    self.assertIn(x + y, ia + ib)
                    self.assertIn(x - y, ia - ib)
                    self.assertIn(x * y, ia * ib)
                    if not ib.contains(0):
                        self.assertIn(x / y, ia / ib)

    def test_certify_method_delegates_to_certify_rational_interval(self) -> None:
        iv = ExactInterval(Fraction(2, 5), Fraction(41, 100))
        c1 = iv.certify("continued_fraction")
        c2 = ceexp.certify_rational_interval("continued_fraction", iv.lo, iv.hi)
        self.assertEqual(c1, c2)
        ver = verify_certificate(c1, strict_maximal=True)
        self.assertTrue(ver.ok)
        self.assertEqual(ver.status, "OK")

    def test_error_handling(self) -> None:
        with self.assertRaises(ValueError):
            ExactInterval(Fraction(2), Fraction(1))
        with self.assertRaises(TypeError):
            ExactInterval(True, Fraction(1))  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            ExactInterval(0.5, 1.0)  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            ExactInterval.from_decimal_digits(123)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            ExactInterval.from_decimal_digits("12.3")

        for zero_iv in (
            ExactInterval(Fraction(0), Fraction(1)),
            ExactInterval(Fraction(-1), Fraction(0)),
            ExactInterval(Fraction(-1), Fraction(1)),
            ExactInterval(Fraction(0), Fraction(0)),
        ):
            with self.assertRaises(ZeroDivisionError):
                zero_iv.reciprocal()
            with self.assertRaises(ZeroDivisionError):
                _ = Fraction(1) / zero_iv
            with self.assertRaises(ZeroDivisionError):
                _ = zero_iv ** (-1)

        iv = ExactInterval(Fraction(1), Fraction(2))
        with self.assertRaises(TypeError):
            _ = iv + 0.5  # type: ignore[operator]
        with self.assertRaises(TypeError):
            _ = iv * True  # type: ignore[operator]
        with self.assertRaises(TypeError):
            _ = iv**True  # type: ignore[operator]
        with self.assertRaises(TypeError):
            _ = iv**1.5  # type: ignore[operator]
        with self.assertRaises(TypeError):
            iv.contains(True)
        with self.assertRaises(TypeError):
            iv.overlaps((1, 2))  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            iv.intersect((1, 2))  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            iv.hull((1, 2))  # type: ignore[arg-type]


class TestCertifyConstantAndDualBackend(unittest.TestCase):
    def test_builtin_e_pi_ln2_oeis_continued_fractions(self) -> None:
        # e: OEIS A003417 = [2, 1, 2, 1, 1, 4, 1, 1, 6, 1, 1, 8, 1, 1, 10, 1, 1, 12, ...]
        expected_e = (2, 1, 2, 1, 1, 4, 1, 1, 6, 1, 1, 8, 1, 1, 10, 1, 1, 12)
        cert_e = certify_constant("continued_fraction", "e", max_terms=len(expected_e))
        self.assertEqual(cert_e.terms, expected_e)
        ver_e = verify_certificate(cert_e, strict_maximal=True)
        self.assertTrue(ver_e.ok)
        self.assertEqual(ver_e.status, "OK")

        # pi: OEIS A001203 = [3, 7, 15, 1, 292, 1, 1, 1, 2, 1, 3, 1, 14, 2, 1, 1, 2, 2, 2, 2, ...]
        expected_pi = (3, 7, 15, 1, 292, 1, 1, 1, 2, 1, 3, 1, 14, 2, 1, 1, 2, 2, 2, 2)
        cert_pi = certify_constant("continued_fraction", "pi", max_terms=len(expected_pi))
        self.assertEqual(cert_pi.terms, expected_pi)
        ver_pi = verify_certificate(cert_pi, strict_maximal=True)
        self.assertTrue(ver_pi.ok)
        self.assertEqual(ver_pi.status, "OK")

        # ln(2): OEIS A016730 = [0, 1, 2, 3, 1, 6, 3, 1, 1, 2, 1, 1, 1, 1, 3, 10, ...]
        expected_ln2 = (0, 1, 2, 3, 1, 6, 3, 1, 1, 2, 1, 1, 1, 1, 3, 10)
        cert_ln2 = certify_constant("continued_fraction", "ln2", max_terms=len(expected_ln2))
        self.assertEqual(cert_ln2.terms, expected_ln2)
        ver_ln2 = verify_certificate(cert_ln2, strict_maximal=True)
        self.assertTrue(ver_ln2.ok)
        self.assertEqual(ver_ln2.status, "OK")

        # ln(2) in (0, 1) also certifies cleanly across all five classical maps
        for algo in ("continued_fraction", "engel", "pierce", "luroth", "greedy_egyptian"):
            c = certify_constant(algo, "ln2", max_terms=5)
            self.assertEqual(len(c.terms), 5)
            self.assertTrue(verify_certificate(c, strict_maximal=True).ok)

    def test_leonian_primes_base2_and_retrospective_sigmadelta_duality(self) -> None:
        # Certify Lambda_2(P) via certified_root_chain
        cert = certify_constant("continued_fraction", "leonian_primes_base2", max_terms=15)
        self.assertEqual(len(cert.terms), 15)
        ver = verify_certificate(cert, strict_maximal=True)
        self.assertTrue(ver.ok)
        self.assertEqual(ver.status, "OK")

        # Formal synonym produces identical certificate
        cert_syn = certify_constant("continued_fraction", "prime_root_carry_base2", max_terms=15)
        self.assertEqual(cert.terms, cert_syn.terms)
        self.assertEqual(cert.terms_sha256, cert_syn.terms_sha256)

        # Independent direct series oracle: sum_{j=1}^N {sqrt(p_j)} 2^{-j} via math.isqrt only
        n_primes = 96
        primes = ceexp.first_primes(n_primes)
        prec = 140
        lo_direct = Fraction(0)
        hi_direct = Fraction(0)
        for j, p in enumerate(primes, 1):
            fl = math.isqrt(p)
            s = math.isqrt(p << (2 * prec))
            f_lo = Fraction(s - (fl << prec), 1 << prec)
            f_hi = Fraction(s + 1 - (fl << prec), 1 << prec)
            lo_direct += f_lo / (1 << j)
            hi_direct += f_hi / (1 << j)
        hi_direct += Fraction(1, 1 << n_primes)
        iv_direct = ExactInterval(lo_direct, hi_direct)
        iv_carry = leonian_primes_interval(n_primes, base=2)
        self.assertTrue(iv_carry.overlaps(iv_direct))

        for algo in ("continued_fraction", "engel", "pierce", "luroth", "greedy_egyptian"):
            c_carry = iv_carry.certify(algo, max_terms=6)
            c_direct = iv_direct.certify(algo, max_terms=6)
            self.assertEqual(c_carry.terms, c_direct.terms)
            self.assertTrue(verify_certificate(c_carry, strict_maximal=True).ok)

    def test_teichmuller_real_default_and_custom_parameters(self) -> None:
        # Default Theta_{2,5} = (0.212134230...)_5
        digits_2_5 = teichmuller_digits(2, 5, 9)
        self.assertEqual(digits_2_5, (2, 1, 2, 1, 3, 4, 2, 3, 0))

        expected_cf_2_5 = (0, 2, 5, 1, 1, 2, 1, 4, 1, 1, 2, 2)
        cert = certify_constant("continued_fraction", "teichmuller_real", max_terms=len(expected_cf_2_5))
        self.assertEqual(cert.terms, expected_cf_2_5)
        ver = verify_certificate(cert, strict_maximal=True)
        self.assertTrue(ver.ok)
        self.assertEqual(ver.status, "OK")

        # Custom base=3, prime=7 -> Theta_{3,7}
        cert_3_7 = certify_constant(
            "continued_fraction", "teichmuller_real", base=3, prime=7, max_terms=10
        )
        self.assertEqual(len(cert_3_7.terms), 10)
        self.assertTrue(verify_certificate(cert_3_7, strict_maximal=True).ok)

    def test_dual_backend_parity_all_builtin_constants(self) -> None:
        for name in BUILTIN_CONSTANTS:
            cert_default = certify_constant("continued_fraction", name, max_terms=12)
            ver_default = verify_certificate(cert_default, strict_maximal=True)
            self.assertTrue(ver_default.ok, f"default verify failed for {name}: {ver_default}")

            with _backend.force_stdlib():
                cert_stdlib = certify_constant("continued_fraction", name, max_terms=12)
                ver_stdlib = verify_certificate(cert_stdlib, strict_maximal=True)
                self.assertTrue(ver_stdlib.ok, f"stdlib verify failed for {name}: {ver_stdlib}")
                # Cross-verify default certificate under stdlib too
                ver_cross = verify_certificate(cert_default, strict_maximal=True)
                self.assertTrue(ver_cross.ok)

            self.assertEqual(cert_default.terms, cert_stdlib.terms)
            self.assertEqual(cert_default.terms_sha256, cert_stdlib.terms_sha256)
            self.assertEqual(cert_default.interval_sha256, cert_stdlib.interval_sha256)
            self.assertEqual(cert_stdlib.engine, "stdlib")

    def test_custom_partial_sum_callable_doubling_and_tail_bounds(self) -> None:
        # 1. Callable returning (lo, hi) with automatic precision doubling
        seen_steps: list[int] = []

        def e_bracket(n: int) -> tuple[Fraction, Fraction]:
            seen_steps.append(n)
            iv = e_interval(n)
            return (iv.lo, iv.hi)

        cert = certify_constant(
            "continued_fraction",
            e_bracket,
            precision_steps=(4, 8, 16, 32),
            max_terms=12,
        )
        self.assertEqual(cert.terms, (2, 1, 2, 1, 1, 4, 1, 1, 6, 1, 1, 8))
        # Must stop early before reaching n=32 since n=16 already certifies >12 CF terms
        self.assertEqual(seen_steps, [4, 8, 16])
        self.assertTrue(verify_certificate(cert, strict_maximal=True).ok)

        # 2. Scalar partial_sum_fn + directed tail_bound (0, 1/(n*n!))
        def e_partial_sum(n: int) -> Fraction:
            return sum((Fraction(1, math.factorial(k)) for k in range(n + 1)), Fraction(0))

        cert_dir = certify_constant(
            "continued_fraction",
            e_partial_sum,
            tail_bound=lambda n: (Fraction(0), Fraction(1, n * math.factorial(n))),
            precision_steps=20,
            max_terms=12,
        )
        self.assertEqual(cert_dir.terms, cert.terms)
        self.assertTrue(verify_certificate(cert_dir, strict_maximal=True).ok)

        # 3. Scalar partial_sum_fn + symmetric tail_bound (including coarse zero-straddling step)
        # Alternating series for ln(3/2) = sum_{k=1}^infty (-1)^{k-1} / (k * 2^k), CF = [0, 2, 2, 6, 1, ...]
        def ln_3_2_sum(n: int) -> Fraction:
            return sum(
                (Fraction(1 if k % 2 == 1 else -1, k * (1 << k)) for k in range(1, n + 1)),
                Fraction(0),
            )

        cert_sym = certify_constant(
            "continued_fraction",
            ln_3_2_sum,
            tail_bound=lambda n: Fraction(1) if n == 1 else Fraction(1, (n + 1) * (1 << (n + 1))),
            precision_steps=(1, 8, 24),
            max_terms=5,
        )
        self.assertEqual(cert_sym.terms, (0, 2, 2, 6, 1))
        self.assertTrue(verify_certificate(cert_sym, strict_maximal=True).ok)

        # 4. Static ExactInterval and (lo, hi) tuple inputs
        iv_ln2 = ln2_interval(24)
        c_iv = certify_constant("continued_fraction", iv_ln2, max_terms=10)
        c_tup = certify_constant("continued_fraction", (iv_ln2.lo, iv_ln2.hi), max_terms=10)
        self.assertEqual(c_iv.terms, c_tup.terms)
        self.assertEqual(c_iv.terms, (0, 1, 2, 3, 1, 6, 3, 1, 1, 2))

        # 5. Uncapped precision_steps with max_terms=None returns maximal certified prefix
        c_uncapped = certify_constant("continued_fraction", "pi", precision_steps=16)
        self.assertGreaterEqual(len(c_uncapped.terms), 15)
        self.assertEqual(c_uncapped.terms[:5], (3, 7, 15, 1, 292))
        self.assertTrue(verify_certificate(c_uncapped, strict_maximal=True).ok)

        # 6. Respecting max_N when budget cannot reach max_terms
        c_capped = certify_constant("continued_fraction", "e", precision_steps=4, max_terms=50)
        self.assertLess(len(c_capped.terms), 50)
        self.assertGreaterEqual(len(c_capped.terms), 2)
        self.assertTrue(verify_certificate(c_capped, strict_maximal=True).ok)

        # 7. ExactInterval tail_bound variant
        c_iv_tb = certify_constant(
            "continued_fraction",
            e_partial_sum,
            tail_bound=lambda n: ExactInterval(Fraction(0), Fraction(1, n * math.factorial(n))),
            precision_steps=16,
            max_terms=10,
        )
        self.assertEqual(c_iv_tb.terms, (2, 1, 2, 1, 1, 4, 1, 1, 6, 1))

    def test_certify_constant_validation_errors(self) -> None:
        with self.assertRaises(ValueError):
            certify_constant("continued_fraction", "unknown_constant")
        with self.assertRaises(ValueError):
            certify_constant("continued_fraction", "e", tail_bound=lambda n: Fraction(1, n))
        with self.assertRaises(ValueError):
            certify_constant(
                "continued_fraction",
                ExactInterval(Fraction(1, 3), Fraction(1, 2)),
                tail_bound=lambda n: Fraction(1, n),
            )
        with self.assertRaises(ValueError):
            certify_constant("continued_fraction", lambda n: Fraction(1, 2))
        with self.assertRaises(ValueError):
            certify_constant(
                "continued_fraction",
                lambda n: (Fraction(1, 3), Fraction(1, 2)),
                tail_bound=lambda n: Fraction(1, n),
            )
        with self.assertRaises(ValueError):
            certify_constant(
                "continued_fraction",
                lambda n: Fraction(1, 2),
                tail_bound=lambda n: Fraction(-1, 10),
            )
        with self.assertRaises(ValueError):
            certify_constant(
                "continued_fraction",
                lambda n: Fraction(1, 2),
                tail_bound=lambda n: (Fraction(1, 5), Fraction(1, 10)),
            )
        with self.assertRaises(ValueError):
            certify_constant("continued_fraction", "e", precision_steps=())
        with self.assertRaises(TypeError):
            certify_constant("continued_fraction", "e", precision_steps=True)  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            certify_constant("continued_fraction", 42)  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            certify_constant("continued_fraction", lambda n: Fraction(1, 2), tail_bound=1)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            certify_constant("continued_fraction", lambda n: ExactInterval(Fraction(-3), Fraction(-1)))


class TestMobiusTeichmullerHelpers(unittest.TestCase):
    def test_mobius_identities(self) -> None:
        expected = [1, -1, -1, 0, -1, 1, -1, 0, 0, 1, -1, 0, -1, 1, 1, 0, -1, 0, -1, 0]
        self.assertEqual([mobius(n) for n in range(1, 21)], expected)
        # Fundamental identity: sum_{d | n} mu(d) == (1 if n == 1 else 0)
        for n in range(1, 61):
            s = sum(mobius(d) for d in range(1, n + 1) if n % d == 0)
            self.assertEqual(s, 1 if n == 1 else 0)

    def test_teichmuller_lift_and_mobius_digit_extraction(self) -> None:
        # Verify exact lift properties & brute-force equivalence b^{p^{k-1}} mod p^k
        for p in (2, 3, 5, 7, 11):
            for b in (0, 1, 2, 3, 5, 6):
                for k in range(1, 5):
                    w = teichmuller_lift(b, p, k)
                    mod = p**k
                    self.assertGreaterEqual(w, 0)
                    self.assertLess(w, mod)
                    self.assertEqual(w % p, b % p)
                    self.assertEqual(pow(w, p, mod), w)
                    if b >= 1:
                        self.assertEqual(w, pow(b, p ** (k - 1), mod))
                        # Paper 8 Möbius-Teichmüller digit extraction: g_b(p^k) = d_{k-1}(b, p) * p^{k-1}
                        digs = teichmuller_digits(b, p, k)
                        self.assertEqual(
                            mobius_residue_antisequence(b, p**k),
                            digs[k - 1] * (p ** (k - 1)),
                            f"Extraction failed for b={b}, p={p}, k={k}",
                        )

        # Verify Monna series identity: sum_{r=1}^K g_2(5^r) / 5^{2r-1} == teichmuller_real_interval(2, 5, K).lo
        k_max = 6
        monna_sum = sum(
            Fraction(mobius_residue_antisequence(2, 5**r), 5 ** (2 * r - 1))
            for r in range(1, k_max + 1)
        )
        iv = teichmuller_real_interval(2, 5, k_max)
        self.assertEqual(monna_sum, iv.lo)
        self.assertEqual(iv.width, Fraction(1, 5**k_max))

        # High-precision quadratic Hensel lift check (100 digits)
        w100 = teichmuller_lift(2, 5, 100)
        self.assertEqual(pow(w100, 4, 5**100), 1)
        self.assertEqual(w100 % 5, 2)
        digs100 = teichmuller_digits(2, 5, 100)
        reconstructed = sum(d * (5**idx) for idx, d in enumerate(digs100))
        self.assertEqual(reconstructed, w100)

    def test_wieferich_prime_criterion(self) -> None:
        # Base 2 Wieferich primes: 1093 and 3511
        self.assertTrue(is_wieferich_prime(1093, 2))
        self.assertTrue(is_wieferich_prime(3511, 2))
        self.assertFalse(is_wieferich_prime(2, 2))
        self.assertFalse(is_wieferich_prime(5, 2))
        self.assertFalse(is_wieferich_prime(1091, 2))

        # Base 3 Wieferich prime p = 11: g_3(11^2) == 0 and d_1(3, 11) == 0
        self.assertTrue(is_wieferich_prime(11, 3))
        self.assertEqual(mobius_residue_antisequence(3, 121), 0)
        self.assertEqual(teichmuller_digits(3, 11, 2), (3, 0))
        self.assertFalse(is_wieferich_prime(13, 3))

        # Non-prime rejection
        with self.assertRaises(ValueError):
            is_wieferich_prime(15, 2)
        with self.assertRaises(ValueError):
            teichmuller_lift(2, 9, 4)
        with self.assertRaises(ValueError):
            teichmuller_digits(2, 1, 4)
        with self.assertRaises(ValueError):
            mobius(0)
        with self.assertRaises(TypeError):
            mobius(True)  # type: ignore[arg-type]

    def test_interval_generators_enclose_pi_and_e_to_high_precision(self) -> None:
        iv_pi = pi_interval(40)
        self.assertLess(iv_pi.width, Fraction(1, 10**50))
        iv_e = e_interval(40)
        self.assertLess(iv_e.width, Fraction(1, 10**45))
        iv_ln2 = ln2_interval(40)
        self.assertLess(iv_ln2.width, Fraction(1, 10**35))


class TestGlobalStateContract(unittest.TestCase):
    """The library never changes process-global numeric limits on its own."""

    def test_unlimited_int_digits_restores_previous_limit_and_warns(self) -> None:
        from ceexp.constant import unlimited_int_digits

        original = sys.get_int_max_str_digits()
        try:
            sys.set_int_max_str_digits(5000)
            with self.assertWarns(DeprecationWarning):
                with unlimited_int_digits():
                    self.assertEqual(sys.get_int_max_str_digits(), 0)
            self.assertEqual(sys.get_int_max_str_digits(), 5000)
            with self.assertWarns(DeprecationWarning):
                with self.assertRaises(RuntimeError):
                    with unlimited_int_digits():
                        raise RuntimeError("raised inside the block")
            self.assertEqual(sys.get_int_max_str_digits(), 5000)
        finally:
            sys.set_int_max_str_digits(original)

    def test_no_library_code_path_changes_global_limits(self) -> None:
        package_dir = Path(ceexp.__file__).resolve().parent
        global_setters = {"set_int_max_str_digits", "unlimited_int_digits", "getcontext", "setcontext"}
        offenders: list[str] = []

        def visit(node: ast.AST, owner: str | None, rel: str) -> None:
            for child in ast.iter_child_nodes(node):
                if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef)):
                    visit(child, child.name, rel)
                    continue
                if isinstance(child, ast.Call):
                    func = child.func
                    name = func.attr if isinstance(func, ast.Attribute) else getattr(func, "id", None)
                    allowed = (
                        rel == "constant.py"
                        and owner == "unlimited_int_digits"
                        and name == "set_int_max_str_digits"
                    )
                    if name in global_setters and not allowed:
                        offenders.append(f"{rel}:{child.lineno} {name} in {owner}")
                visit(child, owner, rel)

        for path in sorted(package_dir.rglob("*.py")):
            rel = path.relative_to(package_dir).as_posix()
            visit(ast.parse(path.read_text(encoding="utf-8")), None, rel)
        self.assertEqual(offenders, [])


if __name__ == "__main__":
    unittest.main()
