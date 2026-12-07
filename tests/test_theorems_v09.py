"""Certified verification tests for v0.9.0 General Engel Left-Perturbation Theorem and corollaries."""

import sys
import unittest
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import ceexp  # noqa: E402
from ceexp.expansions import common_prefix  # noqa: E402


def _exact_engel_fraction(r: Fraction, max_terms: int = 40) -> list[int]:
    out: list[int] = []
    x = r
    for _ in range(max_terms):
        if x <= 0:
            break
        ak = (x.denominator + x.numerator - 1) // x.numerator
        out.append(ak)
        x = ak * x - 1
    return out


def _certified_concat_engel(terms_gen: list[int], base: int, n_digits: int = 80, max_terms: int = 20) -> list[int]:
    digs: list[int] = []
    for val in terms_gen:
        digs.extend(ceexp.digits_in_base(val, base))
        if len(digs) >= n_digits:
            break
    digs = digs[:n_digits]
    n = 0
    for d in digs:
        n = n * base + d
    den = base**n_digits
    return common_prefix(
        ceexp.engel(n, den, max_terms=max_terms),
        ceexp.engel(n + 1, den, max_terms=max_terms),
    )


def _linear_rec(u1: int, u2: int, a: int, b_coef: int, count: int = 60) -> list[int]:
    seq = [u1, u2]
    while len(seq) < count:
        seq.append(a * seq[-1] + b_coef * seq[-2])
    return seq


class TestTheoremsV09(unittest.TestCase):
    def test_general_engel_left_perturbation_run_length_theorem(self) -> None:
        # Exact if-and-only-if run length R at a_m + 1 for left perturbations x = r - delta.
        rationals = [
            Fraction(10, 81),   # Champernowne b=10 rational <9, 9>
            Fraction(10, 89),   # Fibonacci b=10 rational <9, 89>
            Fraction(10, 79),   # Pell b=10 rational <8, 79>
            Fraction(1, 8),     # Powers of 2 b=10 rational <8>
            Fraction(12, 130),  # Jacobsthal b=12 rational <11, 65>
        ]
        for r in rationals:
            eng = _exact_engel_fraction(r)
            m = len(eng)
            am = eng[-1]
            qm = 1
            for t in eng:
                qm *= t
            for run_len in (1, 2, 3, 5):
                # Strict interior case: (am+1)^R * Qm * delta < 1 < (am+1)^(R+1) * Qm * delta.
                delta = Fraction(2, qm * (am + 1) ** run_len * (2 * (am + 1) - 1))
                got = _exact_engel_fraction(r - delta, max_terms=m + run_len + 3)
                self.assertEqual(got[: m - 1], eng[:-1])
                self.assertEqual(got[m - 1 : m - 1 + run_len], [am + 1] * run_len)
                self.assertGreaterEqual(got[m - 1 + run_len], am + 2)

                # Exact rational boundary case: (am+1)^R * Qm * delta == 1 -> terminates with run length R.
                delta_eq = Fraction(1, qm * (am + 1) ** run_len)
                got_eq = _exact_engel_fraction(r - delta_eq, max_terms=m + run_len + 3)
                self.assertEqual(got_eq, eng[:-1] + [am + 1] * run_len)

    def test_engel_geometric_powers_logarithmic_run(self) -> None:
        # G_b^(c) starts with a constant run at b - c + 1 of length >= 1 for b >= c^2 + 1.
        for c, cases in [(2, [(10, 2), (20, 3), (50, 4), (100, 5)]), (3, [(10, 1), (50, 2), (100, 3)])]:
            seq = [c**j for j in range(80)]
            for b, expected_run in cases:
                pref = _certified_concat_engel(seq, b, n_digits=80, max_terms=15)
                run_val = b - c + 1
                self.assertEqual(pref[:expected_run], [run_val] * expected_run, f"c={c}, b={b}")
                self.assertGreaterEqual(pref[expected_run], run_val + 1, f"c={c}, b={b}")

    def test_engel_k_fibonacci_and_jacobsthal_runs(self) -> None:
        # Exact 2-term Engel identity b/(b^2 - k*b - 1) = <b-k, b^2-k*b-1> for all k >= 1, b >= k + 2.
        for k in range(1, 7):
            for b in range(k + 2, 40):
                self.assertEqual(
                    _exact_engel_fraction(Fraction(b, b * b - k * b - 1)),
                    [b - k, b * b - k * b - 1],
                )
        # k-Fibonacci Engel run R >= 1 for b > u_6^(k) and growing run for k=1.
        for k, b, min_run in [(1, 9, 1), (1, 100, 3), (1, 200, 4), (2, 71, 1), (3, 361, 1), (4, 1293, 1)]:
            seq = _linear_rec(1, k, k, 1, 50)
            pref = _certified_concat_engel(seq, b, n_digits=60, max_terms=12)
            self.assertEqual(pref[0], b - k, f"k={k}, b={b}")
            self.assertEqual(pref[1 : 1 + min_run], [b * b - k * b] * min_run, f"k={k}, b={b}")

        # Jacobsthal Engel sharp threshold b >= 12 (fails at b = 11).
        jac = _linear_rec(1, 1, 1, 2, 60)
        p11 = _certified_concat_engel(jac, 11, n_digits=60, max_terms=8)
        self.assertGreaterEqual(len(p11), 2)
        self.assertNotEqual(p11[:2], [10, 55])
        for b, min_run in [(12, 1), (20, 1), (50, 2), (100, 2)]:
            pref = _certified_concat_engel(jac, b, n_digits=60, max_terms=10)
            self.assertEqual(pref[0], b - 1, f"Jacobsthal Engel failed at b={b}")
            self.assertEqual(pref[1 : 1 + min_run], [(b * b - b) // 2] * min_run, f"Jacobsthal run at b={b}")

    def test_engel_copeland_erdos_no_initial_run(self) -> None:
        # Sharp threshold b >= 7 for a_1 < a_2 < a_3:
        # at b = 6, CE_6 = <3, 4, 4, 7, ...> has a_2 = a_3 = 4.
        primes = ceexp.first_primes(60)
        p6 = _certified_concat_engel(primes, 6, n_digits=80, max_terms=6)
        self.assertEqual(p6[:4], [3, 4, 4, 7])
        for b in range(7, 45):
            pref = _certified_concat_engel(primes, b, n_digits=80, max_terms=6)
            self.assertGreaterEqual(len(pref), 3, f"insufficient precision at b={b}")
            self.assertEqual(pref[0], b // 2, f"a_1 mismatch at b={b}")
            if b >= 11 and b % 2 == 1:
                self.assertEqual(pref[1], 2 * b - 3, f"odd a_2 mismatch at b={b}")
            elif b >= 10 and b % 2 == 0:
                self.assertEqual(pref[1], (2 * b + 2) // 3 - 1, f"even a_2 mismatch at b={b}")
            self.assertLess(pref[0], pref[1], f"run at a_1 for b={b}")
            self.assertLess(pref[1], pref[2], f"run at a_2 for b={b}")

    def test_chebyshev_sharp_threshold_k3_to_k6(self) -> None:
        # Optimal Chebyshev Pierce threshold (prop:pierce-cheb-sharp):
        # T_b^(k) begins with [b - k, b^2 - kb, b^2 - kb + 1] iff b >= u_8^(k) - 3k - 1.
        for k in (3, 4, 5, 6):
            u = _linear_rec(1, k, k, -1, 16)
            u8 = u[7]
            for b, should_match in (
                (u8 - 3 * k - 2, False),
                (u8 - 3 * k - 1, True),
                (u8, True),
            ):
                digs: list[int] = []
                for val in u:
                    digs.extend(ceexp.digits_in_base(val, b))
                    if len(digs) >= 16:
                        break
                digs = digs[:16]
                num = 0
                for d in digs:
                    num = num * b + d
                den = b**16
                cert = ceexp.certify_rational_interval(
                    "pierce",
                    Fraction(num, den),
                    Fraction(num + 1, den),
                    max_terms=6,
                )
                self.assertTrue(ceexp.verify_certificate(cert).ok)
                self.assertGreaterEqual(len(cert.terms), 3, f"insufficient terms at k={k}, b={b}")
                expected_prefix = (b - k, b * b - k * b, b * b - k * b + 1)
                if should_match:
                    self.assertEqual(cert.terms[:3], expected_prefix, f"failed at k={k}, b={b}")
                else:
                    self.assertNotEqual(cert.terms[:3], expected_prefix, f"unexpected match at k={k}, b={b}")


if __name__ == "__main__":
    unittest.main()
