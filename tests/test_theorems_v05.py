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
        # b = 6 has b1 = 2, b2 = 8; even bases b = 8..14 satisfy [b/2 - 1, 2b - 3].
        self.assertEqual(_certified_pierce_base(6)[:2], [2, 8])
        for b in range(8, 15, 2):
            p = _certified_pierce_base(b)
            self.assertEqual(p[:2], [b // 2 - 1, 2 * b - 3], f"failed at b={b}")

        # Even bases b = 16..60 satisfy [b/2 - 1, 2b - 3, 2b + 6].
        for b in range(16, 61, 2):
            p = _certified_pierce_base(b)
            self.assertEqual(p[:3], [b // 2 - 1, 2 * b - 3, 2 * b + 6], f"failed at b={b}")

    def test_theorem_pierce_ce_odd_bases(self) -> None:
        for b in range(7, 62, 2):
            p = _certified_pierce_base(b)
            self.assertEqual(p[:2], [(b - 3) // 2, (2 * b) // 3 - 1], f"failed at b={b}")
            if b % 6 == 5 and b >= 11:
                self.assertEqual(p[2], (3 * b - 1) // 2, f"failed b3 at b={b}")

    def test_signed_carry_converges_with_half_residue_band(self) -> None:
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

        # signed keeps all denominators positive and u_k <= 0.5
        self.assertTrue(all(t.denominator > 0 for t in signed))
        self.assertTrue(all(0 <= t.u <= 0.5 for t in signed[10:]))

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
