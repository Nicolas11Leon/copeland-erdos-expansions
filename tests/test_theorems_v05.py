"""Certified verification tests for v0.5.0 theorems and block-wise series invariants."""

import sys
import unittest
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import ceexp  # noqa: E402
from ceexp.expansions import common_prefix  # noqa: E402


def _certified_pierce_base(b: int, digits_count: int = 80) -> list[int]:
    digs = ceexp.concatenation_digits(digits_count, base=b)
    n = 0
    for d in digs:
        n = n * b + d
    den = b ** len(digs)
    return common_prefix(
        ceexp.pierce(n, den, max_terms=12),
        ceexp.pierce(n + 1, den, max_terms=12),
    )


class TestTheoremsV05(unittest.TestCase):
    def test_theorem_pierce_ce_even_bases(self) -> None:
        # b = 6 starts [2, 8, 19, 97]; even bases b = 8..14 satisfy [b/2 - 1, 2b - 3].
        self.assertEqual(_certified_pierce_base(6)[:4], [2, 8, 19, 97])
        for b in range(8, 15, 2):
            p = _certified_pierce_base(b)
            self.assertEqual(p[:2], [b // 2 - 1, 2 * b - 3], f"failed at b={b}")

        # b = 16 satisfies [7, 29, 38, 41].
        self.assertEqual(_certified_pierce_base(16)[:4], [7, 29, 38, 41])

        # Even bases b = 18..100 satisfy [b/2 - 1, 2b - 3, 2b + 6, ceil(b^2/6) - 1],
        # and for b >= 44 with 6 not dividing b, b_5 = (b - 1)(b - 3).
        for b in range(18, 101, 2):
            p = _certified_pierce_base(b)
            b4_pred = (b * b + 5) // 6 - 1
            self.assertEqual(
                p[:4], [b // 2 - 1, 2 * b - 3, 2 * b + 6, b4_pred], f"failed at b={b}"
            )
            if b >= 44 and b % 6 != 0:
                self.assertEqual(p[4], (b - 1) * (b - 3), f"failed b5 at b={b}")

    def test_theorem_pierce_ce_step3_exact_rational_check(self) -> None:
        # Exact rational arithmetic check cited in Theorem 3 Step 3 for even 16 <= b <= 58
        # using the exact lower bound theta_b > 11/b^5 + 13/b^6 (valid for all b >= 14).
        for b in range(16, 59, 2):
            m = b // 2
            theta_lo = Fraction(11, b**5) + Fraction(13, b**6)
            lhs = (
                1
                + Fraction(4 * m**3 - 118 * m**2 - 49 * m + 147, 16 * m**4)
                + (4 * m + 7) * (4 * m - 3) * (m - 1) * theta_lo
            )
            self.assertGreater(lhs, 1, f"Step 3 lower bound failed at b={b}")

    def test_theorem_pierce_ce_odd_bases(self) -> None:
        for b in range(7, 122, 2):
            p = _certified_pierce_base(b)
            self.assertEqual(p[:2], [(b - 3) // 2, (2 * b) // 3 - 1], f"failed at b={b}")
            if b % 6 == 5 and b >= 11:
                self.assertEqual(p[2], (3 * b - 1) // 2, f"failed b3 (mod 6 == 5) at b={b}")
            if b % 6 == 1:
                self.assertEqual(p[2], (6 * b - 4) // 7, f"failed b3 (mod 6 == 1) at b={b}")
            if b % 6 == 3 and b >= 81:
                self.assertEqual(p[2], 6 * b + 24, f"failed b3 (mod 6 == 3) at b={b}")

    def test_signed_carry_converges_with_exact_residue_bound(self) -> None:
        primes = ceexp.first_primes(60)
        blks = ceexp.blocks(primes, "prime", base=10)
        signed = ceexp.blockwise_series(blks, base=10, carry="signed")
        none_terms = ceexp.blockwise_series(blks, base=10, carry="none")

        # Exact target T_60
        target = Fraction(0)
        pos = 0
        for val, nd in blks:
            pos += nd
            target += Fraction(val, 10**pos)

        s_signed = sum(Fraction(1, t.denominator) for t in signed)
        s_none = sum(Fraction(1, t.denominator) for t in none_terms)
        self.assertLess(abs(target - s_signed), Fraction(1, 10**200))
        self.assertGreater(abs(target - s_none), Fraction(1, 10**4))

        # Exact bound u_k <= a_k / (2*a_k - 1) for all signed terms (base 10 and base 7).
        self.assertTrue(all(t.denominator > 0 for t in signed))
        for t in signed:
            a = abs(t.denominator)
            self.assertLessEqual(t.u_exact, Fraction(a, 2 * a - 1))

        # Base 7 attains u_0 = 4/7 > 1/2 at x_1 = 2/7, a_1 = 4 (up to fixed-point rounding 7^-W).
        blks_b7 = ceexp.blocks(primes[:20], "prime", base=7)
        signed_b7 = ceexp.blockwise_series(blks_b7, base=7, carry="signed")
        self.assertEqual(signed_b7[0].denominator, 4)
        self.assertGreater(signed_b7[0].u_exact, Fraction(1, 2))
        self.assertLess(abs(signed_b7[0].u_exact - Fraction(4, 7)), Fraction(1, 10**50))
        for t in signed_b7:
            a = abs(t.denominator)
            self.assertLessEqual(t.u_exact, Fraction(a, 2 * a - 1) + Fraction(1, 10**50))

    def test_none_carry_matches_modular_formula_and_early_zero_return(self) -> None:
        primes = ceexp.first_primes(60)
        blks = ceexp.blocks(primes, "prime", base=10)
        d_cum = ceexp.cumulative_digit_counts(primes, base=10)
        none_terms = ceexp.blockwise_series(blks, base=10, carry="none")
        for k in range(10, 60):
            p_k = primes[k]
            r_k = pow(10, d_cum[k], p_k)
            pred = Fraction(min(r_k, p_k - r_k), p_k)
            self.assertLess(abs(none_terms[k].u_exact - pred), Fraction(1, 10**15))

        # Counterexample: 2^k + 1 returns to exact zero at k=2 after positive E_1 > 0.
        seq_2p1 = [2**k + 1 for k in range(1, 10)]
        blks_2p1 = [(v, len(str(v))) for v in seq_2p1]
        terms_2p1 = ceexp.blockwise_series(blks_2p1, base=10, carry="ceil")
        self.assertGreater(terms_2p1[0]._u_num, 0)
        self.assertEqual(terms_2p1[1]._u_num, 0)


if __name__ == "__main__":
    unittest.main()
