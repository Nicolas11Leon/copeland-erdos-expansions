"""Certified verification tests for v0.6.0 General Pierce Perturbation Theorem and Fibonacci corollary."""

import sys
import unittest
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import ceexp  # noqa: E402
from ceexp.expansions import common_prefix  # noqa: E402


def _exact_pierce_fraction(r: Fraction) -> list[int]:
    out: list[int] = []
    x = r
    while x > 0:
        bk = x.denominator // x.numerator
        out.append(bk)
        x = 1 - bk * x
    return out


def _fibonacci_concat_digits(base: int, count: int = 100) -> list[int]:
    digs: list[int] = []
    u, v = 1, 1
    while len(digs) < count:
        digs.extend(ceexp.digits_in_base(u, base))
        u, v = v, u + v
    return digs[:count]


class TestTheoremsV06(unittest.TestCase):
    def test_general_pierce_perturbation_theorem_both_signs(self) -> None:
        # Test Part A (compatible sign) and Part B (opposite sign) on several rationals r = [b1, ..., bk].
        rationals = [
            Fraction(10, 81),       # [8, 80, 81], k=3
            Fraction(10, 89),       # [8, 9, 11, 89], k=4
            Fraction(3, 19),        # [6, 18, 19], k=3
            Fraction(7, 43),        # [6, 42, 43], k=3
            Fraction(12, 131),      # [10, 11, 13, 131], k=4
        ]
        for r in rationals:
            terms = _exact_pierce_fraction(r)
            k = len(terms)
            bk = terms[-1]
            q_k = 1
            for t in terms:
                q_k *= t

            # Part A: compatible sign (-1)^k * eps > 0, with Q_k * (b_k + 1) * delta < 1.
            delta_a = Fraction(1, q_k * (bk + 10))
            eps_a = delta_a if k % 2 == 0 else -delta_a
            x_a = r + eps_a
            got_a = _exact_pierce_fraction(x_a)
            self.assertEqual(got_a[:k], terms)
            self.assertEqual(got_a[k], int(1 / (q_k * delta_a)))

            # Part B: opposite sign (-1)^k * eps < 0 (when b_k >= b_{k-1} + 2).
            if k >= 2 and bk >= terms[-2] + 2:
                delta_b = Fraction(1, q_k * (bk - 1) * (bk + 10))
                eps_b = -delta_b if k % 2 == 0 else delta_b
                x_b = r + eps_b
                got_b = _exact_pierce_fraction(x_b)
                self.assertEqual(got_b[: k - 1], terms[:-1])
                self.assertEqual(got_b[k - 1], bk - 1)
                self.assertEqual(got_b[k], bk)
                self.assertEqual(got_b[k + 1], int(1 / (q_k * (bk - 1) * delta_b)))

    def test_corollary_fibonacci_rational_identity_from_b4(self) -> None:
        # Sharp range b >= 4 for b/(b^2 - b - 1) = [b-2, b-1, b+1, b^2-b-1];
        # at b = 3 it collapses to [1, 2, 5].
        self.assertEqual(_exact_pierce_fraction(Fraction(3, 5)), [1, 2, 5])
        for b in range(4, 101):
            self.assertEqual(
                _exact_pierce_fraction(Fraction(b, b * b - b - 1)),
                [b - 2, b - 1, b + 1, b * b - b - 1],
                f"identity mismatch at b={b}",
            )

    def test_corollary_fibonacci_exact_rational_check_51_to_55(self) -> None:
        # Exact rational arithmetic verification cited in the Fibonacci Corollary for 51 <= b <= 55.
        for b in range(51, 56):
            bk = b * b - b - 1
            q4 = (b - 2) * (b - 1) * (b + 1) * bk
            delta_hi = Fraction(55 * b + 34, bk * b**9) - Fraction(1, b**10)
            self.assertLess(q4 * (bk * bk - 1) * delta_hi, 1, f"failed at b={b}")

    def test_corollary_fibonacci_concatenation_threshold_and_jump(self) -> None:
        # Sharp threshold: b = 50 fails (b_5 = 2450 != 2449).
        digs_50 = _fibonacci_concat_digits(50, 80)
        n50 = 0
        for d in digs_50:
            n50 = n50 * 50 + d
        p50 = common_prefix(
            ceexp.pierce(n50, 50**80, max_terms=8),
            ceexp.pierce(n50 + 1, 50**80, max_terms=8),
        )
        self.assertEqual(p50[:5], [48, 49, 51, 2448, 2450])

        # For every b >= 51 tested, F_b starts [b-2, b-1, b+1, b^2-b-2, b^2-b-1]
        # and b_6 matches floor(1 / (Q_4 * (b_4 - 1) * delta)).
        test_bases = list(range(51, 66)) + [80, 100, 150]
        for b in test_bases:
            digs = _fibonacci_concat_digits(b, 80)
            n = 0
            for d in digs:
                n = n * b + d
            den = b**80
            p = common_prefix(
                ceexp.pierce(n, den, max_terms=8),
                ceexp.pierce(n + 1, den, max_terms=8),
            )
            bk = b * b - b - 1
            self.assertEqual(p[:5], [b - 2, b - 1, b + 1, bk - 1, bk], f"failed at b={b}")
            q4 = (b - 2) * (b - 1) * (b + 1) * bk
            delta_lo = Fraction(b, bk) - Fraction(n + 1, den)
            delta_hi = Fraction(b, bk) - Fraction(n, den)
            b6_lo = int(1 / (q4 * (bk - 1) * delta_hi))
            b6_hi = int(1 / (q4 * (bk - 1) * delta_lo))
            self.assertEqual(b6_lo, b6_hi, f"insufficient digits for b_6 at b={b}")
            self.assertEqual(p[5], b6_lo, f"b_6 formula mismatch at b={b}")


if __name__ == "__main__":
    unittest.main()
