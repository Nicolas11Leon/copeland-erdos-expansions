"""Verification tests for Paper 2 theorems: General Luroth Perturbation, m-bonacci, and deep CE_b."""

from fractions import Fraction
import math
import random
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import ceexp  # noqa: E402


def _luroth_exact(x: Fraction, max_terms: int = 200) -> list[int]:
    out: list[int] = []
    for _ in range(max_terms):
        if x <= 0:
            break
        a = -(-x.denominator // x.numerator)
        out.append(a)
        x = (a - 1) * (a * x - 1)
    return out


def _luroth_from_terms(terms: list[int]) -> Fraction:
    s = Fraction(0)
    prod = 1
    for a in terms:
        s += Fraction(1, prod * a)
        prod *= a * (a - 1)
    return s


def _D_prod(terms: list[int]) -> int:
    p = 1
    for a in terms:
        p *= a * (a - 1)
    return p


def _pierce_exact(x: Fraction) -> list[int]:
    out: list[int] = []
    while x > 0:
        b = x.denominator // x.numerator
        out.append(b)
        x = 1 - b * x
    return out


class TestPaper2Theorems(unittest.TestCase):
    def test_general_luroth_finite_left_and_right_perturbation(self) -> None:
        rng = random.Random(20261202)
        for _ in range(80):
            length = rng.randint(1, 5)
            terms = [rng.randint(2, 10) for _ in range(length)]
            r = _luroth_from_terms(terms)
            d_lm1 = _D_prod(terms[:-1])
            d_l = _D_prod(terms)
            a_last = terms[-1]
            scale_left = a_last * (a_last + 1) * d_lm1

            # Left perturbation: exact boundary (2^M * delta = 1) and interior (5/8 * 2^-M)
            for run_m in (1, 2, 4):
                for delta in (Fraction(1, 2**run_m), Fraction(5, 2 ** (run_m + 3))):
                    x = r - delta / scale_left
                    if x <= 0:
                        continue
                    got = _luroth_exact(x, max_terms=length + run_m + 3)
                    self.assertEqual(got[: length - 1], terms[:-1])
                    self.assertEqual(got[length - 1], a_last + 1)
                    self.assertEqual(got[length : length + run_m], [2] * run_m)
                    if len(got) > length + run_m:
                        self.assertGreaterEqual(got[length + run_m], 3)

            # Right perturbation: D_L * Delta < 1 preserves full prefix + single giant term
            for mult in (Fraction(1, 50), Fraction(9, 10), Fraction(1, 1)):
                x = r + mult / d_l
                if x >= 1:
                    continue
                got = _luroth_exact(x, max_terms=length + 2)
                if mult < 1:
                    self.assertEqual(got[:length], terms)
                    self.assertEqual(got[length], math.ceil(1 / mult))
                else:
                    self.assertNotEqual(got[:length], terms)

    def test_general_luroth_fixed_point_asymmetry_and_boundaries(self) -> None:
        for a_star in range(3, 12):
            lam = a_star * (a_star - 1)
            y_star = Fraction(a_star - 1, a_star * a_star - a_star - 1)
            d_left = y_star - Fraction(1, a_star)
            d_right = Fraction(1, a_star - 1) - y_star
            for run_m in (1, 3):
                # Left exact boundary terminates after run_m copies of a_star
                got_l_eq = _luroth_exact(y_star - d_left / (lam ** (run_m - 1)), max_terms=run_m + 3)
                self.assertEqual(got_l_eq, [a_star] * run_m)
                # Left interior exits >= a_star + 1
                got_l_in = _luroth_exact(y_star - d_left * Fraction(3, 4) / (lam ** (run_m - 1)), max_terms=run_m + 3)
                self.assertEqual(got_l_in[:run_m], [a_star] * run_m)
                self.assertGreaterEqual(got_l_in[run_m], a_star + 1)
                # Right exact boundary emits only run_m - 1 copies
                got_r_eq = _luroth_exact(y_star + d_right / (lam ** (run_m - 1)), max_terms=run_m + 3)
                self.assertEqual(got_r_eq[: run_m - 1], [a_star] * (run_m - 1))
                self.assertLess(got_r_eq[run_m - 1], a_star)
                # Right interior exits <= a_star - 1
                got_r_in = _luroth_exact(y_star + d_right * Fraction(3, 4) / (lam ** (run_m - 1)), max_terms=run_m + 3)
                self.assertEqual(got_r_in[:run_m], [a_star] * run_m)
                self.assertLess(got_r_in[run_m], a_star)

    def test_champernowne_luroth_certified_anomalies(self) -> None:
        # C_4: 223 twos at pos 37; C_6: 115 twos at pos 20; C_8: 321 twos at pos 14;
        # C_10: 85 eights at pos 55; C_12: periodic echo [2, 9] >= 12 times.
        expected_runs = [
            (4, 300, (37, 223, 2)),
            (6, 300, (20, 115, 2)),
            (8, 300, (14, 321, 2)),
            (10, 400, (55, 85, 8)),
        ]
        for base, n_dig, target_run in expected_runs:
            digs = ceexp.champernowne_digits(n_dig, base)
            terms = ceexp.certified_base_interval(ceexp.luroth, digs, base=base)
            runs = ceexp.detect_constant_runs(terms, min_length=20)
            self.assertIn(target_run, runs, f"base {base} missing {target_run} in {runs}")

        c12 = ceexp.champernowne_digits(400, 12)
        terms12 = ceexp.certified_base_interval(ceexp.luroth, c12, base=12)
        echoes12 = ceexp.detect_periodic_echoes(terms12, min_repeats=10, max_period=4)
        self.assertTrue(any(cyc == (2, 9) and reps >= 12 for _, reps, cyc in echoes12))

    def test_m_bonacci_universal_4term_prefix_and_bottleneck(self) -> None:
        expected_dm = {3: 14, 4: 171, 5: 2344, 6: 37325}
        for m, dm_val in expected_dm.items():
            self.assertEqual(((m - 2) * (m**m) + 1) // (m - 1), dm_val)
            for b in range(m, 55):
                d_m = b**m - sum(b**j for j in range(m))
                p = _pierce_exact(Fraction(b ** (m - 1), d_m))
                p4 = (d_m - (b - m)) // (b - 1)
                self.assertEqual(p[:4], [b - 2, b - 1, b, p4])
                if b == m:
                    self.assertEqual(len(p), 4)
                else:
                    r5 = dm_val % (b - m)
                    if r5 == 0:
                        self.assertEqual(len(p), 5)
                        self.assertEqual(p[4], d_m // (b - m))
                    else:
                        self.assertGreaterEqual(len(p), 6)
                        self.assertEqual(p[4], d_m // (b - m))

    def test_ce_b_deep_pierce_formulas_and_sharp_thresholds(self) -> None:
        # Even 6 | b: b_5 = floor((9b^2 - 12b - 41)/27) for b >= 30; fails at b = 18, 24.
        for b in (18, 24, 30, 36, 42, 48, 54, 60, 72):
            digs = ceexp.concatenation_digits(25, b)
            p = ceexp.certified_base_interval(ceexp.pierce, digs, base=b)
            formula = (9 * b * b - 12 * b - 41) // 27
            if b >= 30:
                self.assertEqual(p[4], formula, f"6|b mismatch at b={b}")
            else:
                self.assertNotEqual(p[4], formula, f"expected sharp failure at b={b}")

        # Odd b ≡ 3 (mod 6): b_4 = floor((4b^2 + 2b - 7)/48) for b >= 81; fails at b = 75.
        for b in (75, 81, 87, 93, 99, 105):
            digs = ceexp.concatenation_digits(25, b)
            p = ceexp.certified_base_interval(ceexp.pierce, digs, base=b)
            formula = (4 * b * b + 2 * b - 7) // 48
            if b >= 81:
                self.assertEqual(p[3], formula, f"b≡3 mod 6 mismatch at b={b}")
            else:
                self.assertNotEqual(p[3], formula, f"expected sharp failure at b={b}")


if __name__ == "__main__":
    unittest.main()
