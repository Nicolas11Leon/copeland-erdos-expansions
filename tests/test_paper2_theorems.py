"""Verification tests for Paper 2 theorems: General Luroth Perturbation, Table 1, m-bonacci, and universal CE_b."""

from fractions import Fraction
import math
import random
import statistics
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


def _cycle_params(cyc: list[int]) -> tuple[Fraction, Fraction, int, Fraction, Fraction, Fraction]:
    u_lo, u_hi = Fraction(0), Fraction(1)
    lam = 1
    for c in reversed(cyc):
        u_lo = (u_lo + c - 1) / (c * (c - 1))
        u_hi = (u_hi + c - 1) / (c * (c - 1))
        lam *= c * (c - 1)
    y_star = u_lo * lam / (lam - 1)
    return u_lo, u_hi, lam, y_star, y_star - u_lo, u_hi - y_star


def _champernowne_approximant_R(b: int, k: int) -> Fraction:
    """Closed-form Eq. (1) rational approximant R_{b,k} of base-b Champernowne C_b."""
    prefix_digits: list[int] = []
    for n in range(1, b ** (k - 1)):
        digs: list[int] = []
        v = n
        while v > 0:
            digs.append(v % b)
            v //= b
        prefix_digits.extend(reversed(digs))
    l_pref = len(prefix_digits)
    pref_val = 0
    for d in prefix_digits:
        pref_val = pref_val * b + d
    bk = b**k
    return Fraction(pref_val, b**l_pref) + Fraction(
        b ** (k - 1) * (bk - 1) + 1, ((bk - 1) ** 2) * (b**l_pref)
    )


def _floor_log_base_exact(num: int, den: int, base: int) -> int:
    """Exact floor(log_base(num / den)) for num >= den > 0 without floating point."""
    est = max(0, int((num.bit_length() - den.bit_length()) / max(1, base.bit_length())) - 2)
    p = den * (base**est)
    while p * base <= num:
        p *= base
        est += 1
    while p > num:
        p //= base
        est -= 1
    return est


def _p_trim(a: list[Fraction]) -> list[Fraction]:
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def _p_add(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    n = max(len(a), len(b))
    return _p_trim(
        [(a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0)) for i in range(n)]
    )


def _p_sub(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    n = max(len(a), len(b))
    return _p_trim(
        [(a[i] if i < len(a) else Fraction(0)) - (b[i] if i < len(b) else Fraction(0)) for i in range(n)]
    )


def _p_mul(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            res[i + j] += ai * bj
    return _p_trim(res)


def _p_pow(a: list[Fraction], k: int) -> list[Fraction]:
    res = [Fraction(1)]
    for _ in range(k):
        res = _p_mul(res, a)
    return res


def _p_eval(a: list[Fraction], m: int) -> Fraction:
    s = Fraction(0)
    for c in reversed(a):
        s = s * m + c
    return s


def _p_shift(a: list[Fraction], m0: int) -> list[Fraction]:
    res = [Fraction(0)]
    t_plus_m0 = [Fraction(m0), Fraction(1)]
    pw = [Fraction(1)]
    for c in a:
        res = _p_add(res, _p_mul([c], pw))
        pw = _p_mul(pw, t_plus_m0)
    return res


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

    def test_general_luroth_q_cycle_asymmetry_and_boundaries(self) -> None:
        rng = random.Random(20261202)
        for q in (1, 2, 3):
            for _ in range(12):
                cyc = [rng.randint(2, 9) for _ in range(q)]
                if all(c == 2 for c in cyc):
                    cyc[0] = 3
                _, _, lam, y_star, d_left, d_right = _cycle_params(cyc)
                for run_m in (1, 3):
                    got_l_eq = _luroth_exact(y_star - d_left / (lam ** (run_m - 1)), max_terms=run_m * q + q + 2)
                    self.assertEqual(got_l_eq, cyc * run_m)

                    got_l_in = _luroth_exact(
                        y_star - d_left * Fraction(3, 4) / (lam ** (run_m - 1)), max_terms=run_m * q + q + 2
                    )
                    self.assertEqual(got_l_in[: run_m * q], cyc * run_m)
                    self.assertGreater(got_l_in[run_m * q : (run_m + 1) * q], cyc)

                    got_r_eq = _luroth_exact(y_star + d_right / (lam ** (run_m - 1)), max_terms=run_m * q + q + 2)
                    self.assertEqual(got_r_eq[: (run_m - 1) * q], cyc * (run_m - 1))
                    self.assertLess(got_r_eq[(run_m - 1) * q : run_m * q], cyc)

                    got_r_in = _luroth_exact(
                        y_star + d_right * Fraction(3, 4) / (lam ** (run_m - 1)), max_terms=run_m * q + q + 2
                    )
                    self.assertEqual(got_r_in[: run_m * q], cyc * run_m)
                    self.assertLess(got_r_in[run_m * q : (run_m + 1) * q], cyc)

    def test_table1_all_nine_predictions_and_certified_anomalies(self) -> None:
        # Every row of Table 1: (base, k, kind, expected_pos, expected_M, expected_cycle)
        table1_rows = [
            (2, 4, "finite", 13, 21, [2]),
            (4, 3, "finite", 37, 223, [2]),
            (6, 2, "finite", 20, 115, [2]),
            (8, 2, "finite", 14, 321, [2]),
            (9, 3, "finite", 573, 5046, [2]),
            (10, 2, "periodic", 55, 85, [8]),
            (12, 1, "periodic", 4, 7, [4]),
            (12, 2, "periodic", 20, 127, [2, 9]),
            (16, 2, "finite", 64, 1866, [2]),
        ]
        for b, k, kind, exp_pos, exp_m, exp_cyc in table1_rows:
            r = _champernowne_approximant_R(b, k)
            l_div = sum(j * (b**j - b ** (j - 1)) for j in range(1, k + 1))
            digs = ceexp.champernowne_digits(l_div + 25, b)
            c_b = Fraction(ceexp.int_from_base_digits(digs, b), b ** len(digs))
            self.assertLess(c_b, r)
            delta = r - c_b

            seen: dict[Fraction, int] = {}
            y = r
            seq: list[int] = []
            p = q = -1
            for idx in range(700):
                if y == 0:
                    break
                if y in seen:
                    p = seen[y]
                    q = idx - p
                    break
                seen[y] = idx
                a = -(-y.denominator // y.numerator)
                seq.append(a)
                y = (a - 1) * (a * y - 1)

            if kind == "finite":
                self.assertEqual(y, 0, f"R_{{{b},{k}}} should be finite")
                self.assertEqual(len(seq), exp_pos)
                d_lm1 = _D_prod(seq[:-1])
                a_last = seq[-1]
                scaled = a_last * (a_last + 1) * d_lm1 * delta
                m_pred = _floor_log_base_exact(scaled.denominator, scaled.numerator, 2)
                self.assertEqual(m_pred, exp_m, f"Table 1 mismatch for C_{b} vs R_{{{b},{k}}}")
            else:
                self.assertGreater(q, 0, f"R_{{{b},{k}}} should be periodic")
                self.assertEqual(p, exp_pos)
                cyc = seq[p : p + q]
                self.assertEqual(cyc, exp_cyc)
                _, _, lam, y_star, d_left, _ = _cycle_params(cyc)
                self.assertEqual(y_star, y)
                ratio = d_left / (_D_prod(seq[:p]) * delta)
                m_pred = _floor_log_base_exact(ratio.numerator, ratio.denominator, lam) + 1
                self.assertEqual(m_pred, exp_m, f"Table 1 mismatch for C_{b} vs R_{{{b},{k}}}")

        # Direct native base-b certification checks on fast rows (including C_12's 127x [2,9] echo)
        for base, n_dig, target_run in [
            (2, 120, (13, 21, 2)),
            (4, 300, (37, 223, 2)),
            (6, 300, (20, 115, 2)),
            (8, 300, (14, 321, 2)),
            (10, 400, (55, 85, 8)),
            (12, 40, (4, 7, 4)),
        ]:
            digs = ceexp.champernowne_digits(n_dig, base)
            terms = ceexp.certified_base_interval(ceexp.luroth, digs, base=base)
            runs = ceexp.detect_constant_runs(terms, min_length=6)
            self.assertIn(target_run, runs, f"base {base} missing {target_run} in {runs}")

        c12 = ceexp.champernowne_digits(400, 12)
        terms12 = ceexp.certified_base_interval(ceexp.luroth, c12, base=12)
        echoes12 = ceexp.detect_periodic_echoes(terms12, min_repeats=100, max_period=2)
        self.assertIn((20, 127, (2, 9)), echoes12)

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

    def test_ce_b_proposition3_universal_polynomial_proof_and_thresholds(self) -> None:
        primes = [2, 3, 5, 7, 11, 13, 17, 19, 23]

        def certify_all_k_ge(b_poly: list[Fraction], k0: int, q_polys: list[list[Fraction]]) -> None:
            self.assertGreater(_p_eval(b_poly, k0), primes[-1])
            bk = _p_pow(b_poly, len(primes))
            lo_n: list[Fraction] = [Fraction(0)]
            for i, pr in enumerate(primes):
                lo_n = _p_add(lo_n, _p_mul([Fraction(pr)], _p_pow(b_poly, len(primes) - 1 - i)))
            hi_n = _p_add(lo_n, [Fraction(1)])
            for q in q_polys:
                for poly in (
                    _p_sub(bk, _p_mul(q, hi_n)),
                    _p_sub(_p_mul(_p_add(q, [Fraction(1)]), lo_n), bk),
                ):
                    shifted = _p_shift(poly, k0)
                    self.assertTrue(
                        all(c >= 0 for c in shifted) and shifted[0] > 0,
                        f"polynomial certificate failed at k0={k0}: {shifted}",
                    )
                lo_n, hi_n = _p_sub(bk, _p_mul(q, hi_n)), _p_sub(bk, _p_mul(q, lo_n))

        # (1) 6 | b, b >= 30: b = 18k + 6r (r = 0, 1, 2)
        for r, m_start in ((0, 6), (1, 7), (2, 5)):
            k0 = (m_start - r) // 3
            b_poly = [Fraction(6 * r), Fraction(18)]
            q1 = [Fraction(3 * r - 1), Fraction(9)]
            q2 = [Fraction(12 * r - 3), Fraction(36)]
            q3 = [Fraction(12 * r + 6), Fraction(36)]
            q4 = [Fraction(6 * r * r - 1), Fraction(36 * r), Fraction(54)]
            const5 = 12 * r * r + (-(72 * r + 41)) // 27
            q5 = [Fraction(const5), Fraction(72 * r - 8), Fraction(108)]
            certify_all_k_ge(b_poly, k0, [q1, q2, q3, q4, q5])

        # (2) b ≡ 3 (mod 6), b >= 81: b = 24k + 6r + 3 (r = 0, 1, 2, 3)
        for r in range(4):
            k0 = (13 - r + 3) // 4
            b_poly = [Fraction(6 * r + 3), Fraction(24)]
            q1 = [Fraction(3 * r), Fraction(12)]
            q2 = [Fraction(4 * r + 1), Fraction(16)]
            q3 = [Fraction(36 * r + 42), Fraction(144)]
            const4 = 3 * r * r + 3 * r + (12 * r + 35) // 48
            q4 = [Fraction(const4), Fraction(24 * r + 13), Fraction(48)]
            certify_all_k_ge(b_poly, k0, [q1, q2, q3, q4])

        # (3) b ≡ 5 (mod 6), b >= 245: b = 6k + 5 (k >= 40)
        certify_all_k_ge(
            [Fraction(5), Fraction(6)],
            40,
            [
                [Fraction(1), Fraction(3)],
                [Fraction(2), Fraction(4)],
                [Fraction(7), Fraction(9)],
                [Fraction(42), Fraction(18)],
            ],
        )

        # Sharp threshold checks just below b_0
        for b, idx, wrong_val in [
            (18, 4, (9 * 18 * 18 - 12 * 18 - 41) // 27),
            (24, 4, (9 * 24 * 24 - 12 * 24 - 41) // 27),
            (75, 3, (4 * 75 * 75 + 2 * 75 - 7) // 48),
            (239, 3, 3 * 239 + 27),
        ]:
            digs = ceexp.concatenation_digits(25, b)
            p = ceexp.certified_base_interval(ceexp.pierce, digs, base=b)
            self.assertNotEqual(p[idx], wrong_val, f"expected sharp failure at b={b}")

    def test_ce_b_luroth_59_base_run_and_echo_distribution(self) -> None:
        max_runs_of_2: list[int] = []
        max_2cycle_echoes: list[int] = []
        for b in range(2, 61):
            n_digs = math.ceil(15000 * math.log(10) / math.log(b))
            digs = ceexp.concatenation_digits(n_digs, b)
            terms = ceexp.certified_base_interval(ceexp.luroth, digs, base=b)
            runs2 = [length for _, length, val in ceexp.detect_constant_runs(terms, min_length=2) if val == 2]
            echoes2 = [
                reps for _, reps, cyc in ceexp.detect_periodic_echoes(terms, min_repeats=2, max_period=2) if len(cyc) == 2
            ]
            max_runs_of_2.append(max(runs2) if runs2 else 0)
            max_2cycle_echoes.append(max(echoes2) if echoes2 else 0)
        self.assertEqual(min(max_runs_of_2), 10)
        self.assertEqual(statistics.median(max_runs_of_2), 13)
        self.assertEqual(max(max_runs_of_2), 19)
        self.assertEqual(max(max_2cycle_echoes), 5)


if __name__ == "__main__":
    unittest.main()
