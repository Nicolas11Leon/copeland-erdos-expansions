"""Unit, mathematical-invariant, and dual-backend tests for ceexp.zeta."""
from __future__ import annotations

import math
import os
import platform
import random
import sys
import time
import unittest
from collections.abc import Callable
from decimal import Decimal, Inexact, Rounded, localcontext
from fractions import Fraction
from unittest import mock

try:
    import mpmath
except ImportError:  # pragma: no cover - optional dependency
    mpmath = None

import ceexp
from ceexp import (
    DecimalInterval,
    ExactInterval,
    _backend,
    certify_constant,
    decimal_zeta_interval,
    verify_certificate,
    zeta_interval,
)
from ceexp.intervals import pi_interval
import ceexp.zeta as zeta_module
from ceexp.zeta import _bernoulli_even, _contexts, _int_pow_rational_endpoints


class TestDecimalInterval(unittest.TestCase):
    def test_constructors_arithmetic_and_conversions(self) -> None:
        a = DecimalInterval.from_fraction(Fraction(1, 3), prec=40)
        b = DecimalInterval.from_int(3, prec=40)
        self.assertIn(Fraction(1, 3), a)
        self.assertIn(3, b)
        self.assertIn(Decimal("3"), b)
        self.assertNotIn("bad", a)
        self.assertNotIn(True, a)
        self.assertNotIn(Decimal("NaN"), a)
        self.assertIn(DecimalInterval.point(3, prec=40), b)
        self.assertTrue(a.overlaps(DecimalInterval.from_fraction(Fraction(1, 3), prec=40)))

        prod = a * b
        self.assertIn(1, prod)
        self.assertLess(prod.width(), Decimal("1e-38"))
        self.assertEqual(prod.half_width(), prod.width() / 2)

        # Arithmetic combinations covering all sign combinations and operators
        pos = DecimalInterval(Decimal("1.5"), Decimal("2.5"), 30)
        neg = DecimalInterval(Decimal("-4.0"), Decimal("-2.0"), 30)
        straddle = DecimalInterval(Decimal("-1.25"), Decimal("0.75"), 30)

        self.assertEqual(+pos, pos)
        self.assertEqual(-pos, DecimalInterval(Decimal("-2.5"), Decimal("-1.5"), 30))
        self.assertEqual(abs(pos), pos)
        self.assertEqual(abs(neg), DecimalInterval(Decimal("2.0"), Decimal("4.0"), 30))
        self.assertEqual(abs(straddle), DecimalInterval(Decimal("0"), Decimal("1.25"), 30))

        self.assertEqual(pos + 2, DecimalInterval(Decimal("3.5"), Decimal("4.5"), 30))
        self.assertEqual(2 + pos, DecimalInterval(Decimal("3.5"), Decimal("4.5"), 30))
        self.assertEqual(pos - Fraction(1, 2), DecimalInterval(Decimal("1.0"), Decimal("2.0"), 30))
        self.assertEqual(5 - pos, DecimalInterval(Decimal("2.5"), Decimal("3.5"), 30))

        for x in (pos, neg, straddle):
            for y in (pos, neg, straddle):
                p = x * y
                self.assertIn(x.midpoint() * y.midpoint(), p)
                if not y.contains(0):
                    q = x / y
                    self.assertIn(x.midpoint() / y.midpoint(), q)

        self.assertIn(Fraction(2, 3), Fraction(1, 1) / pos)
        self.assertEqual(
            DecimalInterval.from_exact_interval(ExactInterval(Fraction(1, 4), Fraction(3, 4)), 30),
            DecimalInterval(Decimal("0.25"), Decimal("0.75"), 30),
        )
        self.assertEqual(
            DecimalInterval.from_exact_interval(ExactInterval.point(Fraction(1, 2)), 30),
            DecimalInterval(Decimal("0.5"), Decimal("0.5"), 30),
        )
        self.assertEqual(pos.to_exact_interval(), ExactInterval(Fraction(3, 2), Fraction(5, 2)))

    def test_randomized_outward_containment_and_pow_int(self) -> None:
        rng = random.Random(20261209)
        for _ in range(400):
            r1 = Fraction(rng.randint(-12, 12), rng.randint(1, 7))
            r2 = Fraction(rng.randint(-12, 12), rng.randint(1, 7))
            lo_f, hi_f = (r1, r2) if r1 <= r2 else (r2, r1)
            ex_a = ExactInterval(lo_f, hi_f)
            da = DecimalInterval.from_exact_interval(ex_a, 24)
            sample_pts = (lo_f, ex_a.midpoint, hi_f)
            for exp in (0, 1, 2, 3, 4, 5, -1, -2, -3):
                if exp < 0 and ex_a.contains(0):
                    with self.assertRaises(ZeroDivisionError):
                        da.pow_int(exp)
                    continue
                dp = da ** exp
                ep = ex_a ** exp
                self.assertTrue(dp.to_exact_interval().contains(ep))
                for x in sample_pts:
                    self.assertIn(x**exp if exp >= 0 else Fraction(1, 1) / (x ** (-exp)), dp)

        # Giant integer power uses fixed-precision binary multiplication (not from_fraction)
        with mock.patch.object(
            DecimalInterval,
            "from_fraction",
            side_effect=AssertionError("from_fraction should not be called for giant powers"),
        ):
            base = DecimalInterval.from_int(199, 180)
            p_neg = base.pow_int(-600)
            p_pos = base.pow_int(600)
        self.assertTrue(DecimalInterval.from_int(1, 180).overlaps(p_neg * p_pos))
        self.assertEqual(DecimalInterval.from_int(0, 20).pow_int(5), DecimalInterval.from_int(0, 20))
        self.assertEqual(DecimalInterval.from_int(1, 20).pow_int(-999), DecimalInterval.from_int(1, 20))
        self.assertEqual(DecimalInterval.from_int(-1, 20).pow_int(3), DecimalInterval.from_int(-1, 20))
        self.assertEqual(DecimalInterval.from_int(-1, 20).pow_int(-4), DecimalInterval.from_int(1, 20))
        self.assertEqual(DecimalInterval.from_int(2, 30).pow_int(-6), DecimalInterval.from_fraction(Fraction(1, 64), 30))

    def test_sqrt_and_root_int_outward_containment(self) -> None:
        for val_str in ("0", "1", "2", "3", "0.000123456789012345678901234567890123456789", "98765432109876543210"):
            d = Decimal(val_str)
            iv = DecimalInterval.point(d, prec=40)
            sq = iv.sqrt()
            self.assertEqual(iv.root_int(1), iv)
            self.assertEqual(iv.root_int(2), sq)
            self.assertIn(Fraction(d), (sq**2).to_exact_interval())
            for q in (3, 4, 5):
                rq = iv.root_int(q)
                self.assertIn(Fraction(d), (rq**q).to_exact_interval())

        # Test high-precision input rounded to smaller prec (exercising shift < 0 root branch)
        hi_prec_d = Decimal("1.123456789012345678901234567890")
        low_prec_iv = DecimalInterval.point(hi_prec_d, prec=6)
        self.assertIn(Fraction(hi_prec_d), (low_prec_iv.sqrt() ** 2).to_exact_interval())
        self.assertIn(Fraction(hi_prec_d), (low_prec_iv.root_int(3) ** 3).to_exact_interval())

        # Verify decimal_zeta_interval also matches ExactInterval wrapper
        self.assertEqual(decimal_zeta_interval(2, digits=30).to_exact_interval(), zeta_interval(2, digits=30))

    def test_isolated_from_caller_decimal_context(self) -> None:
        with localcontext() as ctx:
            ctx.prec = 5
            ctx.traps[Inexact] = True
            ctx.traps[Rounded] = True
            iv = decimal_zeta_interval(3, digits=60)
            self.assertLessEqual(iv.width(), Decimal("1e-60"))
            z3_lo = Fraction(1202056903159594285399738161511449990764986292340498881792271, 10**60)
            z3_hi = Fraction(1202056903159594285399738161511449990764986292340498881792272, 10**60)
            self.assertTrue(z3_lo <= Fraction(iv.lo) <= Fraction(iv.hi) <= z3_hi)

    def test_validation_and_error_cases(self) -> None:
        with self.assertRaises(TypeError):
            DecimalInterval(Decimal("1"), Decimal("2"), prec=True)  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            DecimalInterval("1", "2", prec=10)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            DecimalInterval(Decimal("Infinity"), Decimal("2"), prec=10)
        with self.assertRaises(ValueError):
            DecimalInterval(Decimal("2"), Decimal("1"), prec=10)
        with self.assertRaises(ValueError):
            DecimalInterval.point(Decimal("NaN"), prec=10)
        with self.assertRaises(TypeError):
            DecimalInterval.point("1.5", prec=10)  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            DecimalInterval.from_exact_interval((1, 2), prec=10)  # type: ignore[arg-type]

        iv = DecimalInterval.from_int(2, 20)
        with self.assertRaises(TypeError):
            _ = iv + 1.5  # type: ignore[operator]
        with self.assertRaises(TypeError):
            _ = iv - 1.5  # type: ignore[operator]
        with self.assertRaises(TypeError):
            _ = 1.5 - iv  # type: ignore[operator]
        with self.assertRaises(TypeError):
            _ = iv * 1.5  # type: ignore[operator]
        with self.assertRaises(TypeError):
            _ = iv / 1.5  # type: ignore[operator]
        with self.assertRaises(TypeError):
            _ = 1.5 / iv  # type: ignore[operator]
        with self.assertRaises(TypeError):
            _ = iv ** 1.5  # type: ignore[operator]
        with self.assertRaises(TypeError):
            iv.overlaps((1, 2))  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            iv.contains(True)

        zero_straddle = DecimalInterval(Decimal("-1"), Decimal("1"), 20)
        with self.assertRaises(ZeroDivisionError):
            zero_straddle.reciprocal()
        with self.assertRaises(ZeroDivisionError):
            _ = iv / zero_straddle
        with self.assertRaises(ZeroDivisionError):
            DecimalInterval.from_int(0, 20).pow_int(-1)
        with self.assertRaises(ValueError):
            zero_straddle.sqrt()
        with self.assertRaises(ValueError):
            zero_straddle.root_int(3)


class TestZetaInterval(unittest.TestCase):
    def test_even_zeta_values_against_pi_and_bernoulli_identities(self) -> None:
        # zeta(2) = pi^2 / 6, zeta(4) = pi^4 / 90, zeta(6) = pi^6 / 945,
        # and general zeta(2k) = (-1)^(k+1) * B_{2k} * (2*pi)^(2k) / (2 * (2k)!)
        pi_iv = pi_interval(140)
        closed_forms = {
            2: (pi_iv**2) / 6,
            4: (pi_iv**4) / 90,
            6: (pi_iv**6) / 945,
        }
        for s_even, expected_iv in closed_forms.items():
            z_iv = zeta_interval(s_even, digits=160)
            self.assertIsInstance(z_iv, ExactInterval)
            self.assertLessEqual(z_iv.width, Fraction(1, 10**160))
            self.assertTrue(
                z_iv.overlaps(expected_iv),
                f"zeta({s_even}) does not overlap pi^{s_even} identity",
            )
            mid_err = abs(z_iv.midpoint - expected_iv.midpoint)
            self.assertLess(mid_err, Fraction(1, 10**160))

        # Check general Bernoulli identity for k = 1..5 (zeta(2)..zeta(10)) at 120 digits
        two_pi_iv = pi_iv * 2
        for k in range(1, 6):
            s = 2 * k
            b2k = _bernoulli_even(k)
            sign = 1 if k % 2 == 1 else -1
            bern_expr = ((two_pi_iv**s) * (sign * b2k)) / (2 * math.factorial(s))
            z_k = zeta_interval(s, digits=120)
            self.assertTrue(z_k.overlaps(bern_expr), f"zeta({s}) Bernoulli identity mismatch")
            self.assertLessEqual(z_k.width, Fraction(1, 10**120))

    def test_apery_zeta3_and_zeta3_halves_anchors(self) -> None:
        # Published 60-digit anchors: OEIS A002117 (zeta(3)) and OEIS A078434 (zeta(3/2))
        z3_ref_lo = Fraction(
            1_2020569031_5959428539_9738161511_4499907649_8629234049_8881792271,
            10**60,
        )
        z3_ref_hi = Fraction(
            1_2020569031_5959428539_9738161511_4499907649_8629234049_8881792272,
            10**60,
        )
        z3_iv = zeta_interval(3, digits=100)
        self.assertLessEqual(z3_iv.width, Fraction(1, 10**100))
        self.assertTrue(z3_ref_lo <= z3_iv.lo <= z3_iv.hi <= z3_ref_hi)

        z32_ref_lo = Fraction(
            2_6123753486_8548834334_8567567924_0716305708_0065240006_3407573328,
            10**60,
        )
        z32_ref_hi = Fraction(
            2_6123753486_8548834334_8567567924_0716305708_0065240006_3407573329,
            10**60,
        )
        z32_iv = zeta_interval(Fraction(3, 2), digits=100)
        self.assertLessEqual(z32_iv.width, Fraction(1, 10**100))
        self.assertTrue(z32_ref_lo <= z32_iv.lo <= z32_iv.hi <= z32_ref_hi)

        # Also check high-order rational exponent p/q with abs(p) > 4 (exercising general root+pow path)
        z11_2_hi = zeta_interval(Fraction(11, 2), digits=80)
        z11_2_lo = zeta_interval(Fraction(11, 2), digits=40)
        self.assertTrue(z11_2_hi.overlaps(z11_2_lo))
        self.assertLessEqual(z11_2_hi.width, Fraction(1, 10**80))

        # Verify zeta(2/3) and zeta(-1/2) self-consistency across two precision levels (and mpmath if installed)
        for s in (Fraction(2, 3), Fraction(-1, 2)):
            iv_40 = zeta_interval(s, digits=40)
            iv_90 = zeta_interval(s, digits=90)
            self.assertLessEqual(iv_90.width, Fraction(1, 10**90))
            self.assertTrue(iv_40.overlaps(iv_90))
            if mpmath is not None:
                with mpmath.workdps(120):
                    true_val = mpmath.zeta(mpmath.mpf(s.numerator) / s.denominator)
                    lo_m = mpmath.mpf(iv_90.lo.numerator) / iv_90.lo.denominator
                    hi_m = mpmath.mpf(iv_90.hi.numerator) / iv_90.hi.denominator
                    self.assertLessEqual(lo_m, true_val)
                    self.assertLessEqual(true_val, hi_m)

    def test_exact_nonpositive_integers_and_large_s_fast_paths(self) -> None:
        self.assertEqual(zeta_interval(0, digits=20), ExactInterval.point(Fraction(-1, 2)))
        self.assertEqual(zeta_interval(-1, digits=20), ExactInterval.point(Fraction(-1, 12)))
        self.assertEqual(zeta_interval(-2, digits=20), ExactInterval.point(Fraction(0)))
        self.assertEqual(zeta_interval(-3, digits=20), ExactInterval.point(Fraction(1, 120)))
        self.assertEqual(zeta_interval(-4, digits=20), ExactInterval.point(Fraction(0)))
        self.assertEqual(zeta_interval(-5, digits=20), ExactInterval.point(Fraction(-1, 252)))

        # Direct-sum fast path (e.g. s = 120 at 120 digits) & tail-only fast path (s = 600 at 120 digits)
        for s in (120, 600):
            iv = zeta_interval(s, digits=120)
            self.assertLessEqual(iv.width, Fraction(1, 10**120))
            self.assertGreaterEqual(iv.lo, Fraction(1))
            self.assertGreater(iv.hi, Fraction(1))
            if mpmath is not None:
                with mpmath.workdps(150):
                    true_val = mpmath.zeta(s)
                    lo_m = mpmath.mpf(iv.lo.numerator) / iv.lo.denominator
                    hi_m = mpmath.mpf(iv.hi.numerator) / iv.hi.denominator
                    self.assertLessEqual(lo_m, true_val)
                    self.assertLessEqual(true_val, hi_m)

    def test_certification_integration_and_dual_backend_parity(self) -> None:
        # OEIS A013631 CF of zeta(3): [1, 4, 1, 18, 1, 1, 1, 4, 1, 9, 9, 2, 1, 1, 1, ...]
        expected_cf_z3 = (1, 4, 1, 18, 1, 1, 1, 4, 1, 9, 9, 2, 1, 1, 1)
        cert_def = ceexp.zeta_interval(3, digits=80).certify(
            "continued_fraction", max_terms=len(expected_cf_z3)
        )
        self.assertEqual(cert_def.terms, expected_cf_z3)
        self.assertTrue(verify_certificate(cert_def, strict_maximal=True).ok)

        # DecimalInterval.certify + certify_constant interoperability
        d_iv = decimal_zeta_interval(3, digits=80)
        self.assertEqual(
            d_iv.certify("continued_fraction", max_terms=len(expected_cf_z3)).terms,
            expected_cf_z3,
        )
        c_const = certify_constant(
            "continued_fraction",
            lambda n: zeta_interval(3, digits=n),
            precision_steps=(16, 32, 64),
            max_terms=len(expected_cf_z3),
        )
        self.assertEqual(c_const.terms, expected_cf_z3)

        # Dual-backend bit-for-bit parity (gmpy2 vs force_stdlib)
        z32_def = zeta_interval(Fraction(3, 2), digits=80)
        cert32_def = z32_def.certify("continued_fraction", max_terms=20)
        with _backend.force_stdlib():
            z32_std = zeta_interval(Fraction(3, 2), digits=80)
            cert32_std = z32_std.certify("continued_fraction", max_terms=20)
        self.assertEqual(z32_def, z32_std)
        self.assertEqual(cert32_def.terms, cert32_std.terms)
        self.assertEqual(cert32_def.terms_sha256, cert32_std.terms_sha256)
        self.assertEqual(cert32_def.interval_sha256, cert32_std.interval_sha256)

    def test_zeta_error_handling_and_parameter_guards(self) -> None:
        with self.assertRaises(ValueError):
            zeta_interval(1, digits=20)
        with self.assertRaises(ValueError):
            decimal_zeta_interval(1, digits=20)
        with self.assertRaises(TypeError):
            zeta_interval(2.0, digits=20)  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            zeta_interval(2, digits=True)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            zeta_interval(2, digits=0)
        with self.assertRaises(ValueError):
            zeta_interval(2, digits=160, n_cut=10, m_terms=5)
        with self.assertRaises(ValueError):
            zeta_interval(2, digits=160, n_cut=4)
        with self.assertRaises(ValueError):
            zeta_interval(Fraction(-7, 2), digits=20, n_cut=10, m_terms=1)
        with self.assertRaises(ValueError):
            zeta_interval(2, digits=20, max_digits=0)
        with self.assertRaises(TypeError):
            zeta_interval(2, digits=20, max_digits=True)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            zeta_interval(2, digits=100, max_digits=50)
        with self.assertRaises(ValueError):
            zeta_interval(Fraction(-10**6, 3), digits=20)
        with self.assertRaises(ValueError):
            zeta_interval(Fraction(-(10**5000), 3), digits=20)
        with self.assertRaises(ValueError):
            zeta_interval(-999999, digits=20)
        with self.assertRaises(ValueError):
            zeta_interval(Fraction(1) + Fraction(1, 10**100_000), digits=20)

    def test_v7_robustness_pole_large_s_large_q_and_negative_tails(self) -> None:
        # 1. Near-pole behavior without float(s) ValueError / precision loss:
        #    zeta(1 + delta) = 1/delta + gamma + O(delta), gamma = 0.5772156649...
        gamma_lo = Fraction(5772156649, 10**10)
        gamma_hi = Fraction(5772156650, 10**10)
        for exp_pow in (20, 400):
            for sign in (1, -1):
                delta = Fraction(sign, 10**exp_pow)
                s = Fraction(1) + delta
                iv = zeta_interval(s, digits=30)
                self.assertLessEqual(iv.width, Fraction(1, 10**30))
                rem = ExactInterval(iv.lo - Fraction(1) / delta, iv.hi - Fraction(1) / delta)
                self.assertGreater(rem.lo, gamma_lo - Fraction(1, 10**12))
                self.assertLess(rem.hi, gamma_hi + Fraction(1, 10**12))
                if mpmath is not None:
                    with mpmath.workdps(480 + exp_pow):
                        ms = mpmath.mpf(s.numerator) / mpmath.mpf(s.denominator)
                        ref = mpmath.zeta(ms)
                        lo_m = mpmath.mpf(iv.lo.numerator) / mpmath.mpf(iv.lo.denominator)
                        hi_m = mpmath.mpf(iv.hi.numerator) / mpmath.mpf(iv.hi.denominator)
                        self.assertLessEqual(lo_m, ref)
                        self.assertLessEqual(ref, hi_m)

        # 2. Large positive s (no OverflowError, fast tail short-circuit [1, 1 + 10^-d])
        for s_big in (Fraction(10) ** 400, Fraction(10**400, 3), Fraction(10) ** 5000):
            iv_big = zeta_interval(s_big, digits=50)
            self.assertEqual(iv_big, ExactInterval(Fraction(1), Fraction(1) + Fraction(1, 10**50)))
        self.assertEqual(zeta_interval(-(10**400), digits=20), ExactInterval.point(Fraction(0)))
        self.assertLessEqual(zeta_interval(500, digits=30, n_cut=10).width, Fraction(1, 10**30))

        # 3. Large denominator q via exp/ln path: width and dual-backend parity
        #    (wall-clock budgets live in TestZetaTimingBudgets)
        s_q5 = Fraction(2) + Fraction(1, 10**5)
        iv_q5 = zeta_interval(s_q5, digits=30)
        self.assertLessEqual(iv_q5.width, Fraction(1, 10**30))

        s_q6 = Fraction(2) + Fraction(1, 10**6)
        iv_q6 = zeta_interval(s_q6, digits=50)
        self.assertLessEqual(iv_q6.width, Fraction(1, 10**50))
        with _backend.force_stdlib():
            iv_q6_std = zeta_interval(s_q6, digits=50)
        self.assertEqual(iv_q6, iv_q6_std)

        s_direct_q = Fraction(120) + Fraction(1, 10**500)
        iv_direct_q = zeta_interval(s_direct_q, digits=120)
        self.assertLessEqual(iv_direct_q.width, Fraction(1, 10**120))
        self.assertTrue(iv_direct_q.overlaps(zeta_interval(120, digits=120)))

        # Direct _int_pow_rational_endpoints containment check on large q
        cl, ch = _contexts(50)
        p_lo, p_hi = _int_pow_rational_endpoints(3, Fraction(5, 10**6 + 1), 50, cl, ch)
        self.assertLess(p_lo, p_hi)
        if mpmath is not None:
            with mpmath.workdps(120):
                for s_chk, iv_chk in ((s_q6, iv_q6), (s_direct_q, iv_direct_q)):
                    ref = mpmath.zeta(mpmath.mpf(s_chk.numerator) / mpmath.mpf(s_chk.denominator))
                    self.assertLessEqual(
                        mpmath.mpf(iv_chk.lo.numerator) / iv_chk.lo.denominator, ref
                    )
                    self.assertLessEqual(
                        ref, mpmath.mpf(iv_chk.hi.numerator) / iv_chk.hi.denominator
                    )

        # 4. Large negative s = -1001/2 at digits=100 (|zeta| ~ 10^736) & max_digits guard
        s_neg_big = Fraction(-1001, 2)
        with self.assertRaises(ValueError):
            zeta_interval(s_neg_big, digits=100, max_digits=1000)
        iv_neg = zeta_interval(s_neg_big, digits=100)
        self.assertLessEqual(iv_neg.width, Fraction(1, 10**100))
        self.assertTrue(iv_neg.overlaps(zeta_interval(s_neg_big, digits=120)))
        if mpmath is not None:
            with mpmath.workdps(950):
                ref_neg = mpmath.zeta(mpmath.mpf(-1001) / 2)
                self.assertLessEqual(
                    mpmath.mpf(iv_neg.lo.numerator) / iv_neg.lo.denominator, ref_neg
                )
                self.assertLessEqual(
                    ref_neg, mpmath.mpf(iv_neg.hi.numerator) / iv_neg.hi.denominator
                )

        # 5. Huge negative s is rejected up front (its latency budget is in TestZetaTimingBudgets)
        with self.assertRaises(ValueError):
            zeta_interval(Fraction(-10**6, 3), digits=10)


_TIMING_ENV = "CEEXP_TIMING_TESTS"


def _machine_reference() -> str:
    """CPU model (from /proc/cpuinfo when available), logical CPUs, Python and backend."""
    model = ""
    try:
        with open("/proc/cpuinfo", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("model name"):
                    model = line.split(":", 1)[1].strip()
                    break
    except OSError:
        pass
    model = model or platform.processor() or platform.machine()
    return (
        f"machine: {model}, {os.cpu_count()} logical CPUs, "
        f"Python {platform.python_version()}, gmpy2={_backend.HAS_GMPY2}"
    )


def _reject_huge_negative_s() -> None:
    try:
        zeta_interval(Fraction(-(10**6), 3), digits=10)
    except ValueError:
        return
    raise AssertionError("zeta_interval(-10^6/3) must raise ValueError")


@unittest.skipUnless(os.environ.get(_TIMING_ENV) == "1", f"set {_TIMING_ENV}=1 to run wall-clock budgets")
class TestZetaTimingBudgets(unittest.TestCase):
    """Wall-clock budgets for zeta_interval, kept apart from the exactness tests.

    Width, containment and backend parity are checked unconditionally in TestZetaInterval.
    Here each case clears the Bernoulli cache and runs three times; the fastest run is
    compared with the budget, so one slow run on a loaded machine does not fail the case.
    CI runs this class in its own non-blocking job, which also records the machine.
    """

    repeats = 3

    def _best_cold_run(self, fn: Callable[[], object]) -> float:
        best = math.inf
        for _ in range(self.repeats):
            zeta_module._bernoulli_over_fact_decimal.cache_clear()
            t0 = time.perf_counter()
            fn()
            best = min(best, time.perf_counter() - t0)
        return best

    def test_zeta_interval_budgets(self) -> None:
        cases: list[tuple[str, Callable[[], object], float]] = [
            ("zeta(10^400), 50 digits", lambda: zeta_interval(Fraction(10) ** 400, digits=50), 0.5),
            ("zeta(10^400/3), 50 digits", lambda: zeta_interval(Fraction(10**400, 3), digits=50), 0.5),
            ("zeta(10^5000), 50 digits", lambda: zeta_interval(Fraction(10) ** 5000, digits=50), 0.5),
            ("zeta(2 + 10^-5), 30 digits", lambda: zeta_interval(Fraction(2) + Fraction(1, 10**5), digits=30), 1.0),
            ("zeta(2 + 10^-6), 50 digits", lambda: zeta_interval(Fraction(2) + Fraction(1, 10**6), digits=50), 0.5),
            ("zeta(-1001/2), 100 digits", lambda: zeta_interval(Fraction(-1001, 2), digits=100), 5.0),
            ("reject s = -10^6/3", _reject_huge_negative_s, 0.5),
        ]
        lines = [_machine_reference()]
        for label, fn, budget in cases:
            best = self._best_cold_run(fn)
            lines.append(f"{label}: best of {self.repeats} = {best:.3f} s (budget {budget} s)")
            with self.subTest(case=label):
                self.assertLess(best, budget)
        print("\n".join(lines), file=sys.stderr)


if __name__ == "__main__":
    unittest.main()
