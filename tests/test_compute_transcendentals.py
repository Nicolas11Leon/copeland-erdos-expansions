"""Unit tests for NLPReal transcendentals, rounding modes, precision context, and equality."""

from __future__ import annotations

from fractions import Fraction
import unittest

from ceexp.compute import (
    NLPReal,
    PrecisionLimitError,
    atan,
    cos,
    e,
    exp,
    ln,
    ln2,
    log,
    pi,
    precision,
    sin,
    sqrt,
    tan,
    zeta,
)


class TestNLPRealTranscendentals(unittest.TestCase):
    def test_ln_and_log_identities(self) -> None:
        self.assertTrue(ln(2).agrees_to(ln2, digits=60))
        self.assertTrue(ln(e).agrees_to(1, digits=60))
        self.assertTrue(exp(ln(10)).agrees_to(10, digits=60))
        self.assertTrue(log(1000, 10).agrees_to(3, digits=50))
        self.assertTrue(ln(Fraction(1, 8)).agrees_to(-3 * ln2, digits=50))
        with self.assertRaises(ValueError):
            ln(0).digits(10)

    def test_trig_and_machin_identities(self) -> None:
        # Machin's formula: 4 * atan(1) == pi, 16 * atan(1/5) - 4 * atan(1/239) == pi.
        self.assertTrue((4 * atan(1)).agrees_to(pi, digits=50))
        machin = 16 * atan(Fraction(1, 5)) - 4 * atan(Fraction(1, 239))
        self.assertTrue(machin.agrees_to(pi, digits=60))

        # Pythagorean identity sin^2(x) + cos^2(x) == 1 across quadrants.
        for x in (NLPReal(1), NLPReal("2.5"), NLPReal("-10"), pi / 7):
            pyth = sin(x) ** 2 + cos(x) ** 2
            self.assertTrue(pyth.agrees_to(1, digits=50))

        # Exact special values: sin(pi/6)=1/2, cos(pi/3)=1/2, tan(pi/4)=1.
        self.assertTrue(sin(pi / 6).agrees_to(Fraction(1, 2), digits=50))
        self.assertTrue(cos(pi / 3).agrees_to(Fraction(1, 2), digits=50))
        self.assertTrue(tan(pi / 4).agrees_to(1, digits=50))

    def test_real_power(self) -> None:
        # (2**(1/2))**2 == 2, and Gelfond-Schneider 2**sqrt(2) = 2.66514414269022518865...
        self.assertTrue((NLPReal(2) ** Fraction(1, 2)).agrees_to(sqrt(2), digits=50))
        gelfond = NLPReal(2) ** sqrt(2)
        self.assertTrue(gelfond.digits(20).startswith("2.66514414269022518865"))
        # pi**e vs e**pi (e**pi > pi**e)
        self.assertTrue((e**pi) > (pi**e))

    def test_precision_context_and_rounding_modes(self) -> None:
        # pi = 3.14159265358979...
        self.assertEqual(pi.digits(4, rounding="truncate"), "3.1415")
        self.assertEqual(pi.digits(4, rounding="nearest"), "3.1416")
        self.assertEqual(pi.digits(4, rounding="floor"), "3.1415")
        self.assertEqual(pi.digits(4, rounding="ceil"), "3.1416")

        # Negative rounding semantics: -pi = -3.14159265...
        self.assertEqual((-pi).digits(4, rounding="truncate"), "-3.1415")
        self.assertEqual((-pi).digits(4, rounding="floor"), "-3.1416")
        self.assertEqual((-pi).digits(4, rounding="ceil"), "-3.1415")
        self.assertEqual((-pi).digits(4, rounding="nearest"), "-3.1416")

        with precision(digits=12, rounding="nearest"):
            self.assertEqual(str(pi), "3.141592653590")
            self.assertTrue(zeta(2).agrees_to((pi**2) / 6))

    def test_trichotomic_equality_and_distant_divergence(self) -> None:
        # Exact rational equality works instantaneously.
        self.assertTrue(NLPReal("0.5") == NLPReal(1) / 2)
        self.assertTrue(NLPReal("0.5").is_exact_equal(Fraction(1, 2)))
        self.assertFalse(pi == e)

        # Two numbers agreeing for 120 digits, diverging at digit 121:
        a = pi
        b = pi + NLPReal("1e-121")
        self.assertTrue(a.agrees_to(b, digits=120))
        self.assertFalse(a.agrees_to(b, digits=122))
        # With low max_digits=50, == refuses to lie and raises PrecisionLimitError.
        with precision(max_digits=50):
            with self.assertRaises(PrecisionLimitError):
                _ = a == b
        # With max_digits=200, == reaches digit 121 and proves False!
        with precision(max_digits=200):
            self.assertFalse(a == b)

    def test_1000_digits_pi_and_e_speed_and_accuracy(self) -> None:
        p1000 = pi.digits(1000)
        e1000 = e.digits(1000)
        self.assertEqual(len(p1000), 1002)
        self.assertEqual(len(e1000), 1002)
        self.assertTrue(p1000.startswith("3.141592653589793238462643383279"))
        self.assertTrue(e1000.startswith("2.718281828459045235360287471352"))
        # Beyond Python's 4300-digit str(int) limit via int_to_digits/int_from_digits.
        p5000 = pi.digits(5000)
        self.assertEqual(len(p5000), 5002)
        self.assertTrue(p5000.startswith(p1000))
        with precision(max_digits=1200):
            self.assertFalse(pi == (pi + NLPReal("1e-1000")))


if __name__ == "__main__":
    unittest.main()
