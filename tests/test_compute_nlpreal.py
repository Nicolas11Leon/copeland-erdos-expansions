"""Unit and certification tests for ceexp.compute (NLPReal & inverse prediction)."""

from __future__ import annotations

from fractions import Fraction
import unittest
from unittest import mock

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
from ceexp.compute import real as real_module
from ceexp.compute.interval_ops import BinInterval, iv_from_rational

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


    def test_digits_next_to_zero(self) -> None:
        # No precision tells the sign of a hidden zero, and every number that close to 0 truncates to it. 0 is a boundary of the other two.
        zero = sqrt(2) * sqrt(2) - 2
        for rounding in ("truncate", "nearest"):
            self.assertEqual(zero.digits(10, rounding=rounding), "0.0000000000")
        for rounding in ("floor", "ceil"):
            self.assertRaises(PrecisionLimitError, zero.digits, 10, rounding=rounding)

        def wide(bits: int) -> BinInterval:
            """2.5 / 10**5, between -1 / 10**5 and 3 / 10**5 with few bits."""
            unit = (1 << bits) // 10**5
            return BinInterval(-unit, 3 * unit, bits) if bits < 80 else iv_from_rational(5, 2 * 10**5, bits)

        self.assertEqual(NLPReal(wide).digits(5), "0.00002")


class TestNLPRealExactRationalDigits(unittest.TestCase):
    """#424: a known exact rational is rounded with integer arithmetic in every mode."""

    def test_decimal_boundaries_and_ties_without_refinement(self) -> None:
        refuse = mock.Mock(side_effect=AssertionError("exact rationals never refine"))
        cases = {
            # value, places: truncate, floor, ceil, nearest (ties toward +infinity)
            (Fraction(1, 10), 1): ("0.1", "0.1", "0.1", "0.1"),
            (Fraction(-1, 10), 1): ("-0.1", "-0.1", "-0.1", "-0.1"),
            (Fraction(3, 20), 1): ("0.1", "0.1", "0.2", "0.2"),
            (Fraction(-3, 20), 1): ("-0.1", "-0.2", "-0.1", "-0.1"),
            (Fraction(-1, 1000), 2): ("0.00", "-0.01", "0.00", "0.00"),
            (Fraction(1, 1000), 2): ("0.00", "0.00", "0.01", "0.00"),
            (Fraction(-5, 2), 0): ("-2", "-3", "-2", "-2"),
            (Fraction(5, 2), 0): ("2", "2", "3", "3"),
            (Fraction(0), 3): ("0.000", "0.000", "0.000", "0.000"),
            (Fraction(7), 2): ("7.00", "7.00", "7.00", "7.00"),
        }
        with mock.patch.object(real_module, "iv_to_decimal_rounded", refuse), mock.patch.object(NLPReal, "interval", refuse):
            for (q, places), expected in cases.items():
                for rounding, digits in zip(("truncate", "floor", "ceil", "nearest"), expected):
                    for value in (q, str(q) if q.denominator == 1 else None, NLPReal(q) + 0):
                        if value is None:
                            continue
                        with self.subTest(q=q, places=places, rounding=rounding, value=type(value).__name__):
                            # max_digits=places is the tightest budget, and it no longer matters.
                            self.assertEqual(NLPReal(value).digits(places, rounding=rounding, max_digits=places), digits)
        refuse.assert_not_called()

    def test_inputs_and_context_keep_their_behaviour(self) -> None:
        from ceexp.compute import precision

        third = NLPReal(Fraction(1, 3))
        with self.assertRaisesRegex(ValueError, "n must be non-negative"):
            third.digits(-1, rounding="ceil")
        for places in (2, 700):
            with self.assertRaisesRegex(ValueError, "unsupported rounding mode: 'bogus'"):
                third.digits(places, rounding="bogus")  # type: ignore[arg-type]
        with precision(digits=3, rounding="ceil", max_digits=3):
            self.assertEqual(NLPReal(Fraction(1, 10)).digits(), "0.100")
            self.assertEqual(third.digits(), "0.334")
        # A negative zero written as text is zero, with no "-0" in any mode, as in 4.1.0, and
        # a float is still refused.
        for text in ("-0", "-0.0", "-0.000"):
            for rounding in ("truncate", "floor", "ceil", "nearest"):
                with self.subTest(text=text, rounding=rounding):
                    self.assertEqual(NLPReal(text).digits(3, rounding=rounding), "0.000")
        with self.assertRaises(TypeError):
            NLPReal(-0.0)  # type: ignore[arg-type]

    def test_other_reals_still_refine(self) -> None:
        # Oracles enclosing 1/10 and 3/20 are not known to be rational: a decimal boundary
        # (for nearest, a tie) stays undecidable for them, and the bounded refinement says so.
        tenth = NLPReal(lambda bits: iv_from_rational(1, 10, bits))
        tie = NLPReal(lambda bits: iv_from_rational(3, 20, bits))
        self.assertIsNone(tenth.exact_rational)
        for rounding in ("truncate", "floor", "ceil"):
            with self.subTest(rounding=rounding), self.assertRaises(PrecisionLimitError):
                tenth.digits(3, rounding=rounding, max_digits=40)
        with self.assertRaises(PrecisionLimitError):
            tie.digits(1, rounding="nearest", max_digits=40)
        self.assertEqual(tenth.digits(3, rounding="nearest", max_digits=40), "0.100")
        self.assertEqual([tie.digits(1, rounding=m) for m in ("truncate", "floor", "ceil")], ["0.1", "0.1", "0.2"])
        self.assertEqual(sqrt(2).digits(5, rounding="ceil"), "1.41422")
        self.assertEqual((-sqrt(2)).digits(5, rounding="nearest"), "-1.41421")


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
