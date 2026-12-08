"""Independent pure-Fraction/integer-sqrt verification of Paper 6 U_C dichotomy and a_8, a_9 laws."""
from __future__ import annotations

import ast
import inspect
import math
import sys
import unittest
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from ceexp.experimental.rootchains import quadratic_unit_expansions  # noqa: E402


def _oracle_uc_luroth(c_val: int, max_terms: int = 12, prec_digits: int = 240) -> tuple[int, ...]:
    """Independent pure-Fraction + math.isqrt Luroth certifier for u_C = (C - sqrt(C^2 - 4))/2."""
    scale = 10**prec_digits
    disc = c_val * c_val - 4
    s_lo = math.isqrt(disc * scale * scale)
    s_hi = s_lo + 1
    xl = Fraction(c_val * scale - s_hi, 2 * scale)
    xh = Fraction(c_val * scale - s_lo, 2 * scale)
    out: list[int] = []
    for _ in range(max_terms):
        al = (xl.denominator + xl.numerator - 1) // xl.numerator
        ah = (xh.denominator + xh.numerator - 1) // xh.numerator
        if al != ah:
            break
        out.append(al)
        xl = al * (al - 1) * xl - (al - 1)
        xh = al * (al - 1) * xh - (al - 1)
    return tuple(out)


class TestP6UnitsDichotomy(unittest.TestCase):
    """Exact verification of Theorem thm:uc-dichotomy and Corollary cor:uc-a8-a9."""

    def test_oracle_is_independent_of_ceexp(self) -> None:
        tree = ast.parse(inspect.getsource(_oracle_uc_luroth))
        names = {node.id for node in ast.walk(tree) if isinstance(node, ast.Name)}
        forbidden = {"ceexp", "quadratic_unit_expansions", "certified_interval", "luroth"}
        self.assertEqual(names & forbidden, set())

    def test_c_equiv_1_mod_3_period_24_a7_a8_a9(self) -> None:
        expected_mod24 = {
            1: (2, 15, 2),
            4: (2, 2, 2),
            7: (2, 2, 8),
            10: (7, 2, 3),
            13: (29, 6, 2),
            16: (3, 3, 2),
            19: (4, 3, 2),
            22: (2, 4, 2),
        }
        exceptions = {
            7: (2, 2, 12),
            10: (7, 2, 255),
            13: (30, 2, 2),
            25: (2, 16, 2),
            37: (29, 6, 4),
            49: (2, 15, 3),
        }
        for c_val in range(4, 1000, 3):
            terms = _oracle_uc_luroth(c_val, max_terms=10)
            got = terms[6:9]
            if c_val in exceptions:
                self.assertEqual(got, exceptions[c_val], f"C={c_val}")
            elif c_val % 24 == 19 and 19 <= c_val <= 643:
                self.assertEqual(got, (4, 3, 3), f"C={c_val}")
            else:
                self.assertEqual(got, expected_mod24[c_val % 24], f"C={c_val}")

        # Sharp boundary at C = 643 -> 667 for C === 19 (mod 24), plus large C = 10003, 10027.
        self.assertEqual(_oracle_uc_luroth(643, max_terms=10)[6:9], (4, 3, 3))
        self.assertEqual(_oracle_uc_luroth(667, max_terms=10)[6:9], (4, 3, 2))
        for big_c in (10_003, 10_009, 10_012, 10_015, 10_018, 10_021, 10_024, 10_027):
            self.assertEqual(_oracle_uc_luroth(big_c, max_terms=10)[6:9], expected_mod24[big_c % 24])

        # Cross-check against ceexp.experimental.rootchains for small/medium C.
        for c_val in (4, 7, 10, 13, 16, 19, 22, 25, 37, 49, 643, 667):
            ce_terms = tuple(quadratic_unit_expansions(c_val, steps=10).luroth)
            self.assertEqual(ce_terms[:10], _oracle_uc_luroth(c_val, max_terms=10))

    def test_c_equiv_2_and_5_mod_6_two_runs(self) -> None:
        # C === 2 (mod 6): (a7, a8, a9) = (2, 2, 2) for all C >= 26
        self.assertEqual(_oracle_uc_luroth(8, max_terms=10)[6:9], (2, 8, 6))
        self.assertEqual(_oracle_uc_luroth(14, max_terms=10)[6:9], (2, 2, 8))
        self.assertEqual(_oracle_uc_luroth(20, max_terms=10)[6:9], (2, 2, 3))
        for c_val in range(26, 800, 6):
            self.assertEqual(_oracle_uc_luroth(c_val, max_terms=10)[6:9], (2, 2, 2), f"C={c_val}")

        # C === 5 (mod 6): (a7, a8, a9) = (2, 2, 2) for all C >= 71 (last exception C = 65)
        self.assertEqual(_oracle_uc_luroth(65, max_terms=10)[6:9], (2, 2, 3))
        for c_val in range(71, 800, 6):
            self.assertEqual(_oracle_uc_luroth(c_val, max_terms=10)[6:9], (2, 2, 2), f"C={c_val}")

    def test_c_equiv_0_mod_3_quadratic_a7_and_crossing(self) -> None:
        # Verify C === 0 (mod 3), C >= 6 has a6 = 3 and quadratic a7 ~ C^2 / 24,
        # plus the exact O(1/C) crossing between C = 321 (a8=3) and C = 327 (a8=2).
        for c_val in range(6, 400, 3):
            terms = _oracle_uc_luroth(c_val, max_terms=10)
            self.assertEqual(terms[5], 3, f"a6 != 3 at C={c_val}")
            approx = Fraction(c_val * c_val, 24) - Fraction(c_val, 432) - Fraction(1007, 7776)
            self.assertLessEqual(abs(terms[6] - float(approx)), 2.0, f"a7 mismatch at C={c_val}")

        self.assertEqual(_oracle_uc_luroth(321, max_terms=10)[6:9], (4293, 3, 2))
        self.assertEqual(_oracle_uc_luroth(327, max_terms=10)[6:9], (4455, 2, 44))


if __name__ == "__main__":
    unittest.main()
