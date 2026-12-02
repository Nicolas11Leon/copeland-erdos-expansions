"""Certified verification tests for v0.7.0 infinite linear-recurrence Pierce theorems."""

import math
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


def _certified_concat_pierce(terms_gen: list[int], base: int, n_digits: int = 45, max_terms: int = 8) -> list[int]:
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
        ceexp.pierce(n, den, max_terms=max_terms),
        ceexp.pierce(n + 1, den, max_terms=max_terms),
    )


def _linear_rec(u1: int, u2: int, a: int, b_coef: int, count: int = 60) -> list[int]:
    seq = [u1, u2]
    while len(seq) < count:
        seq.append(a * seq[-1] + b_coef * seq[-2])
    return seq


class TestTheoremsV07(unittest.TestCase):
    def test_k_fibonacci_universal_rational_identity(self) -> None:
        # For every k >= 1 and b with k | (b^2 - 1) and (b^2 - k*b - 1)//k >= b + 3,
        # b/(b^2 - k*b - 1) has exact 4-term Pierce expansion [b-k-1, b-k, b+1, (b^2-k*b-1)//k].
        for k in range(1, 7):
            checked = 0
            for b in range(k + 2, 80):
                d = b * b - k * b - 1
                if (b * b - 1) % k == 0 and d // k >= b + 3:
                    self.assertEqual(
                        _exact_pierce_fraction(Fraction(b, d)),
                        [b - k - 1, b - k, b + 1, d // k],
                        f"failed for k={k}, b={b}",
                    )
                    checked += 1
            self.assertGreaterEqual(checked, 10)

    def test_pell_parity_switch_thresholds_and_exact_checks(self) -> None:
        # Pell generating rational parity switch:
        # odd b >= 7 -> length 4 [b-3, b-2, b+1, (D)//2]
        # even b >= 6 -> length 5 [b-3, b-2, b+1, (D-1)//2, D]
        for b in range(6, 40):
            d = b * b - 2 * b - 1
            got = _exact_pierce_fraction(Fraction(b, d))
            if b % 2 == 1:
                self.assertEqual(got, [b - 3, b - 2, b + 1, d // 2])
            else:
                self.assertEqual(got, [b - 3, b - 2, b + 1, (d - 1) // 2, d])

        # Exact rational verification for even Pell bases b in {1182, 1184, 1186, 1188} (L=10, P_10=2378, P_9=985).
        for b in (1182, 1184, 1186, 1188):
            d = b * b - 2 * b - 1
            q5 = (b - 3) * (b - 2) * (b + 1) * ((d - 1) // 2) * d
            delta_hi = Fraction(2378 * b + 985, d * b**9) - Fraction(1, b**10)
            self.assertLess(q5 * (d + 1) * delta_hi, 1, f"failed at b={b}")

        # Certified interval checks around the sharp odd (985 vs 987) and even (1180 vs 1182) thresholds.
        pell = _linear_rec(1, 2, 2, 1, 50)
        p985 = _certified_concat_pierce(pell, 985, 35, 7)
        self.assertNotEqual(p985[:5], [982, 983, 986, (985 * 985 - 2 * 985 - 1) // 2 - 1, (985 * 985 - 2 * 985 - 1) // 2])
        p987 = _certified_concat_pierce(pell, 987, 35, 7)
        d987 = 987 * 987 - 2 * 987 - 1
        self.assertEqual(p987[:5], [984, 985, 988, d987 // 2 - 1, d987 // 2])

        p1180 = _certified_concat_pierce(pell, 1180, 35, 7)
        d1180 = 1180 * 1180 - 2 * 1180 - 1
        self.assertNotEqual(p1180[:5], [1177, 1178, 1181, (d1180 - 1) // 2, d1180])
        p1182 = _certified_concat_pierce(pell, 1182, 35, 7)
        d1182 = 1182 * 1182 - 2 * 1182 - 1
        self.assertEqual(p1182[:5], [1179, 1180, 1183, (d1182 - 1) // 2, d1182])

    def test_geometric_powers_corollary(self) -> None:
        # G_b^(c) = 0.1 c c^2 c^3 ..._b:
        # c = 2 holds for every valid base b >= 3; c = 3 fails at b = 4 and holds for b >= 5.
        seq3 = [3**j for j in range(60)]
        self.assertNotEqual(_certified_concat_pierce(seq3, 4, 100, 4)[0], 1)
        for c, bases in [(2, [3, 4, 5, 10, 20, 50]), (3, [5, 10, 20, 40]), (5, [19, 26, 40])]:
            seq = [c**j for j in range(60)]
            for b in bases:
                pref = _certified_concat_pierce(seq, b, 100, 4)
                self.assertEqual(pref[0], b - c, f"failed for c={c}, b={b}")
                self.assertGreater(pref[1], b - c)

    def test_m_bonacci_numerical_observation(self) -> None:
        # Numerical observation cited in paper: m-bonacci generating rationals for m in {3, 4, 5}
        # begin [b-2, b-1, b] for 6 <= b <= 100 and exhibit non-constant Pierce length in b.
        for m in (3, 4, 5):
            lengths = set()
            for b in range(6, 101):
                den = b**m - sum(b**j for j in range(m))
                p = _exact_pierce_fraction(Fraction(b**(m - 1), den))
                self.assertEqual(p[:3], [b - 2, b - 1, b], f"m={m}, b={b}")
                lengths.add(len(p))
            self.assertGreater(len(lengths), 2, f"expected varying lengths for m={m}")

        # Tightened k-Fibonacci bound b > u_9^(k): verify k = 3 at b = 12971 = u_9^(3) + 1 (3 nmid 12971).
        k3 = _linear_rec(1, 3, 3, 1, 40)
        self.assertEqual(k3[8], 12970)
        b = 12971
        d = b * b - 3 * b - 1
        pref = _certified_concat_pierce(k3, b, 30, 7)
        self.assertEqual(pref[:5], [b - 4, b - 3, b + 1, d // 3 - 1, d // 3])

    def test_k_fibonacci_u9_sharpness(self) -> None:
        # Verify b > u_9^(k) is sharp for k in {3, 4, 5, 6}:
        # b = u_9^(k) satisfies k | (b^2 - 1) and fails the 5-term prefix (with >= 5 certified terms),
        # while the smallest covered base b > u_9^(k) succeeds.
        for k in (3, 4, 5, 6):
            seq = _linear_rec(1, k, k, 1, 40)
            u9 = seq[8]
            self.assertEqual((u9 * u9 - 1) % k, 0)
            d_fail = u9 * u9 - k * u9 - 1
            expected_fail = [u9 - k - 1, u9 - k, u9 + 1, d_fail // k - 1, d_fail // k]
            pref_fail = _certified_concat_pierce(seq, u9, 25, 7)
            self.assertGreaterEqual(len(pref_fail), 5, f"insufficient precision at k={k}, b={u9}")
            self.assertNotEqual(pref_fail[:5], expected_fail, f"unexpectedly passed at k={k}, b={u9}")

            b_ok = u9 + 1
            while (b_ok * b_ok - 1) % k != 0:
                b_ok += 1
            d_ok = b_ok * b_ok - k * b_ok - 1
            expected_ok = [b_ok - k - 1, b_ok - k, b_ok + 1, d_ok // k - 1, d_ok // k]
            pref_ok = _certified_concat_pierce(seq, b_ok, 25, 7)
            self.assertEqual(pref_ok[:5], expected_ok, f"failed at k={k}, b={b_ok}")

    def test_k_fibonacci_universal_remainder_chain_all_classes(self) -> None:
        # Complete classification (v0.8.0): for ALL k in 1..12 and ALL b in [2k+2, 160],
        # b/(b^2 - k*b - 1) equals [b-k-1, b-k, b+1, floor(D'/r_0), ..., floor(D'/r_{m-1})]
        # where g = gcd(k, b^2 - 1), k' = k/g, D' = D/g, r_0 = k', r_{j+1} = D' mod r_j.
        for k in range(1, 13):
            for b in range(2 * k + 2, 161):
                d = b * b - k * b - 1
                g = math.gcd(k, b * b - 1)
                kp = k // g
                dp = d // g
                expected = [b - k - 1, b - k, b + 1]
                r = kp
                while r > 0:
                    q, rem = divmod(dp, r)
                    expected.append(q)
                    r = rem
                got = _exact_pierce_fraction(Fraction(b, d))
                self.assertEqual(got, expected, f"mismatch at k={k}, b={b}")

    def test_k_fibonacci_non_divisible_concatenation_parity_switch(self) -> None:
        # Verify certified prefixes for non-divisible classes k nmid (b^2 - 1):
        # 1) k = 3, b = 42843 (3 | b, odd -> g=1, k'=3, D' even -> m=2, Part 1, 5-term prefix).
        seq3 = _linear_rec(1, 3, 3, 1, 40)
        b3 = 42843
        d3 = b3 * b3 - 3 * b3 - 1
        pref3 = _certified_concat_pierce(seq3, b3, 25, 8)
        self.assertEqual(pref3[:5], [b3 - 4, b3 - 3, b3 + 1, (d3 - 2) // 3, d3 // 2])

        # 2) k = 6, b = 12484832 (b ≡ 2 mod 6 -> g=3, k'=2, m=2, Part 1, 5-term prefix).
        seq6 = _linear_rec(1, 6, 6, 1, 40)
        b6 = 12484832
        d6 = b6 * b6 - 6 * b6 - 1
        dp6 = d6 // 3
        pref6 = _certified_concat_pierce(seq6, b6, 25, 8)
        self.assertEqual(pref6[:5], [b6 - 7, b6 - 6, b6 + 1, (dp6 - 1) // 2, dp6])

    def test_k_fibonacci_2k_plus_2_sharpness(self) -> None:
        # Sharpness of b >= 2k + 2 for every k >= 1:
        # at b = 2k + 1, b/(b^2 - kb - 1) = (2k+1)/(k(2k+3)) collapses to [k, k+1, 2k+3],
        # while at b = 2k + 2 it matches the full (3 + m)-term remainder-chain expansion.
        for k in range(1, 51):
            b_fail = 2 * k + 1
            d_fail = b_fail * b_fail - k * b_fail - 1
            self.assertEqual(d_fail, k * (2 * k + 3))
            self.assertEqual(_exact_pierce_fraction(Fraction(b_fail, d_fail)), [k, k + 1, 2 * k + 3])

            b_ok = 2 * k + 2
            d_ok = b_ok * b_ok - k * b_ok - 1
            g = math.gcd(k, b_ok * b_ok - 1)
            kp = k // g
            dp = d_ok // g
            expected = [b_ok - k - 1, b_ok - k, b_ok + 1]
            r = kp
            while r > 0:
                q, rem = divmod(dp, r)
                expected.append(q)
                r = rem
            self.assertEqual(_exact_pierce_fraction(Fraction(b_ok, d_ok)), expected)

    def test_jacobsthal_and_chebyshev_corollaries(self) -> None:
        # Jacobsthal J_b: sharp threshold b >= 12 (fails at b = 11).
        jac = _linear_rec(1, 1, 1, 2, 60)
        p11 = _certified_concat_pierce(jac, 11, 45, 6)
        self.assertNotEqual(p11[:3], [9, 11, 12])
        for b in [12, 13, 15, 20, 25, 40]:
            pref = _certified_concat_pierce(jac, b, 45, 6)
            self.assertEqual(pref[:3], [b - 2, b, b + 1], f"Jacobsthal failed at b={b}")

        # Chebyshev T_b^(k) (u_n = k*u_{n-1} - u_{n-2}, k >= 3):
        # exact 2-term rational [b-k, b^2-k*b+1] for all b >= k + 2.
        for k in (3, 4, 5):
            for b in range(k + 2, 30):
                self.assertEqual(
                    _exact_pierce_fraction(Fraction(b, b * b - k * b + 1)),
                    [b - k, b * b - k * b + 1],
                )
        # Certified interval check for k=3 (even-indexed Fibonacci F_{2n}) at b=988, 1000.
        cheb3 = _linear_rec(1, 3, 3, -1, 50)
        for b in (988, 1000):
            d = b * b - 3 * b + 1
            pref = _certified_concat_pierce(cheb3, b, 35, 6)
            self.assertEqual(pref[:3], [b - 3, d - 1, d], f"Chebyshev k=3 failed at b={b}")


if __name__ == "__main__":
    unittest.main()
