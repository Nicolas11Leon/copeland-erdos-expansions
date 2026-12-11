"""Unit and certification tests for ceexp.compute (NLPReal & inverse prediction)."""

from __future__ import annotations

from fractions import Fraction
import unittest

from ceexp.compute import (
    NLPReal,
    PrecisionLimitError,
    e,
    exp,
    ln2,
    nth_root,
    pi,
    predict_decimal_from_cf,
    predict_decimal_from_engel,
    predict_decimal_from_luroth,
    predict_decimal_from_pierce,
    sqrt,
    zeta,
)

# Known 60-digit references (truncated, never rounded).
_PI_60 = "3.141592653589793238462643383279502884197169399375105820974944"
_E_60 = "2.718281828459045235360287471352662497757247093699959574966967"
_LN2_50 = "0.69314718055994530941723212145817656807550013436025"
_SQRT2_50 = "1.41421356237309504880168872420969807856967187537694"


class TestNLPRealConstants(unittest.TestCase):
    def test_pi_e_ln2_sqrt2_high_precision(self) -> None:
        self.assertEqual(pi.digits(60), _PI_60)
        self.assertEqual(e.digits(60), _E_60)
        self.assertEqual(ln2.digits(50), _LN2_50)
        self.assertEqual(sqrt(2).digits(50), _SQRT2_50)

    def test_pi_200_digits_matches_prefix(self) -> None:
        p200 = pi.digits(200)
        self.assertEqual(len(p200), 202)
        self.assertTrue(p200.startswith(_PI_60))

    def test_exp_identities(self) -> None:
        # exp(1) == e to 60 digits.
        self.assertEqual(exp(1).digits(60), _E_60)
        # exp(ln2) == 2 within 10^-60.
        diff = abs(exp(ln2) - 2)
        self.assertTrue(diff < NLPReal("1e-60"))
        # exp(-ln2) == 0.5 within 10^-50.
        diff_neg = abs(exp(-ln2) - Fraction(1, 2))
        self.assertTrue(diff_neg < NLPReal("1e-50"))

    def test_zeta_basel_identity(self) -> None:
        # zeta(2) == pi^2 / 6 within 10^-50.
        diff = abs(zeta(2) - (pi**2) / 6)
        self.assertTrue(diff < NLPReal("1e-50"))
        # zeta(4) == pi^4 / 90 within 10^-40.
        diff4 = abs(zeta(4) - (pi**4) / 90)
        self.assertTrue(diff4 < NLPReal("1e-40"))

    def test_nth_root_positive_and_negative(self) -> None:
        r3 = nth_root(2, 3)
        self.assertTrue(abs(r3**3 - 2) < NLPReal("1e-50"))
        # Odd root of negative number.
        neg_cube = nth_root(-27, 3)
        self.assertTrue(abs(neg_cube + 3) < NLPReal("1e-40"))
        with self.assertRaises(ValueError):
            nth_root(-4, 2).digits(10)


class TestNLPRealArithmeticAndSafety(unittest.TestCase):
    def test_rejects_float_and_bool(self) -> None:
        with self.assertRaises(TypeError):
            NLPReal(0.1)  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            NLPReal(True)

    def test_exact_decimal_parsing_and_arithmetic(self) -> None:
        x = NLPReal("0.20040008000016")
        y = NLPReal("-1.5e-2")
        self.assertEqual((x + y).digits(14), "0.18540008000016")
        self.assertEqual((NLPReal(3) / NLPReal(4)).digits(4), "0.7500")

    def test_ordering_and_equality_guard(self) -> None:
        self.assertTrue(pi > NLPReal("3.1415926535"))
        self.assertTrue(pi < NLPReal("3.1415926536"))
        self.assertTrue(e < pi)
        # Comparing two equal non-rational expressions triggers PrecisionLimitError cleanly.
        with self.assertRaises(PrecisionLimitError):
            _ = (sqrt(2) * sqrt(2)) < NLPReal(2)

    def test_zero_division_raises(self) -> None:
        with self.assertRaises(ZeroDivisionError):
            (NLPReal(1) / (sqrt(2) - sqrt(2))).digits(10)


class TestNLPRealExpansionsAndInversePrediction(unittest.TestCase):
    def test_adaptive_expansion_extraction(self) -> None:
        self.assertEqual(sqrt(2).cf(10), [1, 2, 2, 2, 2, 2, 2, 2, 2, 2])
        self.assertEqual(pi.cf(8), [3, 7, 15, 1, 292, 1, 1, 1])
        # (e - 2) has Engel expansion [2, 3, 4, 5, 6, 7, 8] because e - 2 = sum_{k>=2} 1/k!
        self.assertEqual((e - 2).engel(7), [2, 3, 4, 5, 6, 7, 8])
        # Pierce and Luroth on (pi - 3) and (sqrt(2) - 1)
        self.assertEqual((pi - 3).pierce(4), [7, 112, 115, 157])
        self.assertEqual((sqrt(2) - 1).luroth(4), [3, 3, 2, 2])

    def test_inverse_decimal_prediction_cf_pi(self) -> None:
        terms = pi.cf(18)
        pred = predict_decimal_from_cf(terms)
        self.assertGreaterEqual(pred.certified_fractional_digits, 15)
        self.assertTrue(_PI_60.startswith(pred.guaranteed_decimal))
        # Also via NLPReal.from_cf
        cyl, pred2 = NLPReal.from_cf(terms)
        self.assertEqual(pred2.guaranteed_decimal, pred.guaranteed_decimal)
        self.assertEqual(cyl.digits(pred.certified_fractional_digits), pred.guaranteed_decimal)

    def test_inverse_decimal_prediction_engel_e(self) -> None:
        # e - 2 = sum_{k>=2} 1/k! => Engel = [2, 3, 4, ..., 16]
        terms = list(range(2, 17))
        pred = predict_decimal_from_engel(terms)
        self.assertGreaterEqual(pred.certified_fractional_digits, 12)
        e_minus_2 = "0." + _E_60.split(".")[1]
        self.assertTrue(e_minus_2.startswith(pred.guaranteed_decimal))

    def test_inverse_decimal_prediction_pierce_and_luroth(self) -> None:
        p_terms = (pi - 3).pierce(5)
        pred_p = predict_decimal_from_pierce(p_terms)
        self.assertGreaterEqual(pred_p.certified_fractional_digits, 10)
        pi_frac = "0." + _PI_60.split(".")[1]
        self.assertTrue(pi_frac.startswith(pred_p.guaranteed_decimal))

        l_terms = (sqrt(2) - 1).luroth(12)
        pred_l = predict_decimal_from_luroth(l_terms)
        self.assertGreaterEqual(pred_l.certified_fractional_digits, 8)
        sq2_frac = "0." + _SQRT2_50.split(".")[1]
        self.assertTrue(sq2_frac.startswith(pred_l.guaranteed_decimal))


if __name__ == "__main__":
    unittest.main()
