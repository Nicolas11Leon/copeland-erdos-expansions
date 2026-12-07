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

        # Partial-block early termination on cycle exit:
        # r = 8/11 (C = [2, 3]): x = 17/24 -> [2, 3, 2] (proper prefix of C),
        # x = 25/36 -> [2, 3, 3] (differs at i=0 with 3 > 2 and terminates early).
        self.assertEqual(_luroth_exact(Fraction(8, 11), max_terms=6), [2, 3, 2, 3, 2, 3])
        self.assertEqual(_luroth_exact(Fraction(17, 24), max_terms=6), [2, 3, 2])
        self.assertEqual(_luroth_exact(Fraction(25, 36), max_terms=6), [2, 3, 3])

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

    def test_ce_b_proposition6_universal_polynomial_proof_and_thresholds(self) -> None:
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

    def test_dichotomy_formal_laurent_tree_ce_b_and_champernowne(self) -> None:
        def ls_trim(d: int, c: list[Fraction]) -> tuple[int, list[Fraction]] | None:
            i = 0
            while i < len(c) and c[i] == 0:
                i += 1
            return None if i == len(c) else (d + i, c[i:])

        def ls_inv(d: int, c: list[Fraction], max_len: int) -> tuple[int, list[Fraction]]:
            c0 = c[0]
            inv = [Fraction(1) / c0]
            for k in range(1, max_len):
                s = sum((c[j] * inv[k - j] for j in range(1, min(k + 1, len(c)))), Fraction(0))
                inv.append(-s / c0)
            return (-d, inv)

        def ls_mul(
            d1: int, c1: list[Fraction], d2: int, c2: list[Fraction], max_len: int
        ) -> tuple[int, list[Fraction]] | None:
            n = min(max_len, len(c1) + len(c2) - 1)
            out = [Fraction(0)] * n
            for i, a in enumerate(c1[:n]):
                if a != 0:
                    for j in range(min(len(c2), n - i)):
                        out[i + j] += a * c2[j]
            return ls_trim(d1 + d2, out)

        def poly_eval(poly_coeffs: list[Fraction], b_val: int) -> Fraction:
            val = Fraction(0)
            pw = 1
            for a in poly_coeffs:
                val += a * pw
                pw *= b_val
            return val

        def poly_eval_mod1(poly_coeffs: list[Fraction], b_val: int) -> Fraction:
            val = poly_eval(poly_coeffs, b_val)
            return val - math.floor(val)

        def lcm(a: int, b: int) -> int:
            return a * b // math.gcd(a, b)

        # (1) Champernowne Regime (b): F(t) = t/(1-t)^2 terminates in j=2 steps
        d_c, c_c = 1, [Fraction(n) for n in range(1, 20)]
        _, inv_c1 = ls_inv(d_c, c_c, len(c_c))
        p1 = [inv_c1[d_c - m] for m in range(d_c + 1)]
        r1 = ls_trim(1, inv_c1[d_c + 1 :])
        self.assertEqual(p1, [Fraction(-2), Fraction(1)])
        assert r1 is not None
        self.assertEqual(r1[0], 1)
        self.assertEqual(r1[1][0], Fraction(1))
        next_c = ls_mul(r1[0], r1[1], d_c, c_c, len(c_c) - d_c)
        assert next_c is not None
        d_c2, c_c2 = next_c
        _, inv_c2 = ls_inv(d_c2, c_c2, len(c_c2))
        p2 = [inv_c2[d_c2 - m] for m in range(d_c2 + 1)]
        r2 = ls_trim(1, inv_c2[d_c2 + 1 :])
        self.assertEqual(p2, [Fraction(1), Fraction(-2), Fraction(1)])
        self.assertIsNone(r2)

        # (2) CE_b Regime (a): full branching tree k=1..4 matches Table 2
        primes: list[int] = []
        cand = 2
        while len(primes) < 40:
            if all(cand % p != 0 for p in primes if p * p <= cand):
                primes.append(cand)
            cand += 1
        init_ce = (1, [Fraction(p) for p in primes])

        nodes: list[tuple[int, int, tuple[int, list[Fraction]], list[list[Fraction]]]] = [(1, 0, init_ce, [])]
        expected_branch_counts = {1: 2, 2: 4, 3: 10, 4: 90}
        for k in range(1, 5):
            next_nodes: list[tuple[int, int, tuple[int, list[Fraction]], list[list[Fraction]]]] = []
            for mod, res, (d, c), hist in nodes:
                _, inv_c = ls_inv(d, c, len(c))
                p_coeffs = [inv_c[d - m] for m in range(d + 1)]
                r_tail = ls_trim(1, inv_c[d + 1 :])
                assert r_tail is not None
                alpha_s = r_tail[1][0]
                bound = 1
                for a in p_coeffs[1:]:
                    bound = lcm(bound, a.denominator)
                vals = [poly_eval_mod1(p_coeffs, mod * j + res) for j in range(bound)]
                m_sub = next(
                    m for m in range(1, bound + 1) if bound % m == 0 and all(vals[j] == vals[j % m] for j in range(bound))
                )
                new_mod = mod * m_sub
                for j in range(m_sub):
                    r_sub = res + j * mod
                    frac = poly_eval_mod1(p_coeffs, r_sub)
                    gamma = frac if frac != 0 else (Fraction(0) if alpha_s > 0 else Fraction(1))
                    g_plus_r = (0, [gamma] + inv_c[d + 1 :]) if gamma != 0 else r_tail
                    x_next = ls_mul(g_plus_r[0], g_plus_r[1], d, c, len(c) - d)
                    assert x_next is not None
                    q_coeffs = list(p_coeffs)
                    q_coeffs[0] -= gamma
                    next_nodes.append((new_mod, r_sub, x_next, hist + [q_coeffs]))
            nodes = next_nodes
            self.assertEqual(len(nodes), expected_branch_counts[k])

        # Verify k=1..4 formulas against certified_base_interval on b = 1500..1540 (excluding b≡31 mod 42)
        for b in range(1500, 1541):
            if b % 42 == 31:
                continue
            matches = [n for n in nodes if b % n[0] == n[1]]
            self.assertEqual(len(matches), 1)
            pred = [int(poly_eval(q, b)) for q in matches[0][3]]
            digs = ceexp.concatenation_digits(18, b)
            got = ceexp.certified_base_interval(ceexp.pierce, digs, base=b)[:4]
            self.assertEqual(got, pred, f"k=1..4 tree mismatch at b={b}")

        # (3) Exact b_6 leading coefficients for b ≡ 0, 6, 12 (mod 18) and k=1..8 trajectory on 0 mod M_k
        expected_b6_leads = {0: Fraction(9, 13), 6: Fraction(9, 22), 12: Fraction(9, 4)}
        for res18, exp_lead in expected_b6_leads.items():
            steps = ceexp.trace_formal_branch(primes, "pierce", steps=6, residue=res18)
            self.assertEqual(steps[5].degree, 2)
            self.assertEqual(steps[5].leading_coeff, exp_lead)

        # (4) Engel branching tree on CE_b (2, 4, 10, 109 branches) and Champernowne [b-1, b-1] termination
        for k, exp_cnt in ((1, 2), (2, 4), (3, 10), (4, 109)):
            self.assertEqual(len(ceexp.formal_engel_tree(primes, steps=k)), exp_cnt)
        champ_e = ceexp.formal_rational_tree([0, 1], [1, -2, 1], "engel", steps=3)
        self.assertEqual(len(champ_e), 1)
        self.assertTrue(champ_e[0].terminated)
        self.assertEqual(champ_e[0].termination_step, 2)
        self.assertEqual(champ_e[0].evaluate(10), [9, 9])

    def test_ce_b_universal_luroth_initial_run_theorem(self) -> None:
        # Algebraic identities behind the universal proof for all b >= 12:
        for b in range(12, 30):
            # Even: 3b^4 - (b-3)*(3b^3 + 9b^2 + 9b + 66) = 18b^2 - 39b + 198 > 0
            self.assertEqual(3 * b**4 - (b - 3) * (3 * b**3 + 9 * b**2 + 9 * b + 66), 18 * b**2 - 39 * b + 198)
            self.assertGreater(18 * b**2 - 39 * b + 198, 0)
            # Odd: 5b^5 - (b-4)*(5b^4 + 20b^3 + 10b^2 + 115b - 165) = 70b^3 - 75b^2 + 625b - 660 > 0
            self.assertEqual(
                5 * b**5 - (b - 4) * (5 * b**4 + 20 * b**3 + 10 * b**2 + 115 * b - 165),
                70 * b**3 - 75 * b**2 + 625 * b - 660,
            )
            self.assertGreater(70 * b**3 - 75 * b**2 + 625 * b - 660, 0)

        # Sharp failures at b = 6 (even) and b = 7 (odd)
        seq6 = ceexp.certified_base_interval(ceexp.luroth, ceexp.concatenation_digits(25, 6), base=6)
        self.assertNotEqual(seq6[:3], [3, 2, 3])
        seq7 = ceexp.certified_base_interval(ceexp.luroth, ceexp.concatenation_digits(25, 7), base=7)
        self.assertNotEqual(seq7[:2], [3, 5])

        # Exact verification across all bases b = 8..160
        for b in range(8, 161):
            seq = ceexp.certified_base_interval(ceexp.luroth, ceexp.concatenation_digits(25, b), base=b)
            if b % 2 == 0:
                self.assertEqual(seq[:3], [b // 2, 2, 3])
                run2 = 0
                for v in seq[3:]:
                    if v == 2:
                        run2 += 1
                    else:
                        break
                self.assertEqual(run2, math.floor(math.log2((b - 3) / 3)), f"even b={b}")
            else:
                self.assertEqual(seq[:2], [(b - 1) // 2, 5])
                run2 = 0
                for v in seq[2:]:
                    if v == 2:
                        run2 += 1
                    else:
                        break
                self.assertEqual(run2, math.floor(math.log2((b - 4) / 5)), f"odd b={b}")

        # Exact boundary pairs 3*2^m + {2, 4} (even) and 5*2^m + {3, 5} (odd) up to b ~ 12,292
        primes12 = ceexp.first_primes(12)
        for m in (4, 6, 8, 10, 12):
            for delta_b, exp_run in ((2, m - 1), (4, m)):
                b = 3 * (2**m) + delta_b
                lo = sum((Fraction(p, b ** (i + 1)) for i, p in enumerate(primes12)), Fraction(0))
                seq = _luroth_exact(lo, max_terms=m + 6)
                self.assertEqual(seq[:3], [b // 2, 2, 3])
                self.assertEqual(seq[3 : 3 + exp_run], [2] * exp_run)
                self.assertGreaterEqual(seq[3 + exp_run], 3)
        for m in (3, 5, 7, 9, 11):
            for delta_b, exp_run in ((3, m - 1), (5, m)):
                b = 5 * (2**m) + delta_b
                lo = sum((Fraction(p, b ** (i + 1)) for i, p in enumerate(primes12)), Fraction(0))
                seq = _luroth_exact(lo, max_terms=m + 5)
                self.assertEqual(seq[:2], [(b - 1) // 2, 5])
                self.assertEqual(seq[2 : 2 + exp_run], [2] * exp_run)
                self.assertGreaterEqual(seq[2 + exp_run], 3)

    def test_ce_b_engel_universal_repetition_b222(self) -> None:
        # 7-prime polynomial certificate for b = 222 + 6t (t >= 0):
        # (a_1, a_2, a_3, a_4) = (b/2, 2b/3 - 1, 6b + 7, 6b + 7) and a_5 > 6b + 7.
        primes7 = [2, 3, 5, 7, 11, 13, 17]
        b_poly = [Fraction(222), Fraction(6)]
        bk = _p_pow(b_poly, len(primes7))
        lo_n: list[Fraction] = [Fraction(0)]
        for i, pr in enumerate(primes7):
            lo_n = _p_add(lo_n, _p_mul([Fraction(pr)], _p_pow(b_poly, len(primes7) - 1 - i)))
        hi_n = _p_add(lo_n, [Fraction(1)])

        a_polys = [
            [Fraction(111), Fraction(3)],
            [Fraction(147), Fraction(4)],
            [Fraction(1339), Fraction(36)],
            [Fraction(1339), Fraction(36)],
        ]
        for a in a_polys:
            for poly in (_p_sub(_p_mul(a, lo_n), bk), _p_sub(bk, _p_mul(_p_sub(a, [Fraction(1)]), hi_n))):
                self.assertTrue(all(c >= 0 for c in poly) and poly[0] > 0)
            lo_n = _p_sub(_p_mul(a, lo_n), bk)
            hi_n = _p_sub(_p_mul(a, hi_n), bk)
        # 9th inequality: a_5 > 6b + 7
        diff_a5 = _p_sub(bk, _p_mul(a_polys[3], hi_n))
        self.assertTrue(all(c >= 0 for c in diff_a5) and diff_a5[0] > 0)

        # Sharp failure at b = 216 and certified checks at b = 222, 228, 600
        eng216 = ceexp.certified_base_interval(ceexp.engel, ceexp.concatenation_digits(25, 216), base=216)
        self.assertEqual(eng216[:4], [108, 143, 1303, 1304])
        for b in (222, 228, 600):
            eng = ceexp.certified_base_interval(ceexp.engel, ceexp.concatenation_digits(25, b), base=b)
            self.assertEqual(eng[:4], [b // 2, (2 * b) // 3 - 1, 6 * b + 7, 6 * b + 7])
            self.assertGreater(eng[4], 6 * b + 7)

        # Complete iff classification (Proposition 5):
        # 1) Exhaustive certification for all 2 <= b <= 221: only b = 10 and b = 20 satisfy a_3 = a_4.
        small_hits: list[tuple[int, list[int]]] = []
        for b in range(2, 222):
            eng = ceexp.certified_base_interval(
                ceexp.engel, ceexp.concatenation_digits(40, b), base=b, max_terms=5
            )
            self.assertGreaterEqual(len(eng), 5)
            if eng[2] == eng[3]:
                small_hits.append((b, eng[:5]))
        self.assertEqual(
            small_hits,
            [(10, [5, 6, 15, 15, 20]), (20, [10, 13, 17, 17, 27])],
        )

        # 2) All 35 residue classes r (mod 42) with 6 \nmid r for b >= 222:
        #    7-prime polynomial certificate proves a_4 > a_3 unconditionally.
        for r in range(42):
            if r % 6 == 0:
                continue
            b0 = 222 + ((r - 222) % 42)
            steps = ceexp.trace_formal_branch(primes7, "engel", 3, residue=b0)
            bt = [Fraction(b0), Fraction(42)]
            b7 = _p_pow(bt, len(primes7))
            c_lo: list[Fraction] = [Fraction(0)]
            for i, pr in enumerate(primes7):
                c_lo = _p_add(c_lo, _p_mul([Fraction(pr)], _p_pow(bt, len(primes7) - 1 - i)))
            c_hi = _p_add(c_lo, [Fraction(1)])
            a3_t: list[Fraction] = [Fraction(0)]
            for j in range(3):
                aj_t: list[Fraction] = [Fraction(0)]
                for deg, coeff in enumerate(steps[j].polynomial):
                    if coeff != 0:
                        aj_t = _p_add(aj_t, _p_mul([coeff], _p_pow(bt, deg)))
                self.assertTrue(all(c.denominator == 1 for c in aj_t))
                for poly in (
                    _p_sub(_p_mul(aj_t, c_lo), b7),
                    _p_sub(b7, _p_mul(_p_sub(aj_t, [Fraction(1)]), c_hi)),
                ):
                    self.assertTrue(all(c >= 0 for c in poly) and poly[0] > 0)
                c_lo = _p_sub(_p_mul(aj_t, c_lo), b7)
                c_hi = _p_sub(_p_mul(aj_t, c_hi), b7)
                if j == 2:
                    a3_t = aj_t
            strict = _p_sub(b7, _p_mul(a3_t, c_hi))
            self.assertTrue(all(c >= 0 for c in strict) and strict[0] > 0)

    def test_m_bonacci_exact_global_max_length_corollary(self) -> None:
        import math

        # Tribonacci (m = 3): D_3(3) = 14, L_max(3) = 19, first attained at b = 58968
        # and at every multiple of lcm(1..14) = 360360.
        def pierce_len(m: int, b: int) -> int:
            dm = b**m - sum(b**j for j in range(m))
            n, d = b ** (m - 1), dm
            cnt = 0
            while n:
                _, n = divmod(d, n)
                cnt += 1
            return cnt

        self.assertEqual(math.lcm(*range(1, 15)), 360360)
        # Complete CRT classification: exactly 6 residue classes mod 360360 attain length 19
        extremal_classes = [b for b in range(360360) if (b * (b * b - b - 1)) % 360360 == 0]
        self.assertEqual(extremal_classes, [0, 58968, 65520, 131040, 288288, 353808])
        for b_cls in extremal_classes:
            b_val = 360360 if b_cls == 0 else b_cls
            self.assertEqual(pierce_len(3, b_val), 19)
        # Tetranacci (m = 4): verify 66-digit minimal extremal base attains exact length 176
        b4_min = 171221271467055349330702677746630599895373865819465048602473232000
        self.assertEqual(pierce_len(4, b4_min), 176)
        # Verify the universal congruence D_m(b) ≡ -1 (mod r) for all 2 <= r <= D_m(m)
        for m, m_const in ((3, 14), (4, 171), (5, 2344)):
            self.assertEqual(((m - 2) * (m**m) + 1) // (m - 1), m_const)
            if m <= 4:
                b_mult = math.lcm(*range(1, m_const + 1))
                for r in range(2, m_const + 1):
                    dm_mod = (pow(b_mult, m, r) - sum(pow(b_mult, j, r) for j in range(m))) % r
                    self.assertEqual(dm_mod, r - 1)

    def test_tetranacci_minimality_certificate(self) -> None:
        """Reproducible CRT meet-in-the-middle certificate proving b4_min is minimal."""
        import bisect

        m_const = 171
        mod_l = math.lcm(*range(1, m_const + 1))

        # Extract all prime powers p^e || L (every p^e <= 171).
        pps: list[int] = []
        for p in range(2, m_const + 1):
            if all(p % q for q in range(2, int(p**0.5) + 1)):
                pe = p
                while pe * p <= m_const:
                    pe *= p
                pps.append(pe)
        self.assertEqual(math.prod(pps), mod_l)

        # Solve local congruences F(b) = b*(b^3 - b^2 - b - 1) == 0 (mod p^e).
        local_roots: list[tuple[int, list[int]]] = []
        for pe in pps:
            roots = [r for r in range(pe) if (r * (r**3 - r**2 - r - 1)) % pe == 0]
            local_roots.append((pe, roots))

        total_classes = math.prod(len(r) for _, r in local_roots)
        self.assertEqual(total_classes, 536_870_912)

        # Partition prime powers into two balanced halves (32,768 and 16,384 combinations).
        group_a: list[tuple[int, list[int]]] = []
        group_b: list[tuple[int, list[int]]] = []
        prod_a = prod_b = 1
        for pe, roots in sorted(local_roots, key=lambda x: -len(x[1])):
            if prod_a <= prod_b:
                group_a.append((pe, roots))
                prod_a *= len(roots)
            else:
                group_b.append((pe, roots))
                prod_b *= len(roots)
        self.assertEqual((prod_a, prod_b), (32_768, 16_384))

        def crt_expand(group: list[tuple[int, list[int]]]) -> tuple[int, list[int]]:
            mod = 1
            residues = [0]
            for pe, roots in group:
                inv = pow(mod, -1, pe)
                new_res: list[int] = []
                for a in residues:
                    for r in roots:
                        k = ((r - a) * inv) % pe
                        new_res.append(a + mod * k)
                mod *= pe
                residues = new_res
            return mod, residues

        ma, ra = crt_expand(group_a)
        mb, rb = crt_expand(group_b)
        self.assertEqual(ma * mb, mod_l)

        ca = mb * pow(mb, -1, ma)
        cb = ma * pow(ma, -1, mb)
        u_vals = sorted((a * ca) % mod_l for a in ra)
        v_vals = sorted((b * cb) % mod_l for b in rb)

        best = mod_l
        for u in u_vals:
            for v in v_vals[:2]:
                val = (u + v) % mod_l
                if 0 < val < best:
                    best = val
            idx = bisect.bisect_left(v_vals, mod_l - u)
            for j in (idx, idx + 1):
                if j < len(v_vals):
                    val = (u + v_vals[j]) - mod_l
                    if 0 < val < best:
                        best = val

        b4_min = 171221271467055349330702677746630599895373865819465048602473232000
        self.assertEqual(best, b4_min)
        self.assertGreater(best, 4 + m_const)

    def test_minimal_eventual_period_m3_4_5(self) -> None:
        """Verify local non-invariance of extremal root sets for every p^e || L (m = 3, 4, 5)."""
        for m in (3, 4, 5):
            m_const = ((m - 2) * (m**m) + 1) // (m - 1)
            for p in range(2, m_const + 1):
                if not all(p % q for q in range(2, int(p**0.5) + 1)):
                    continue
                pe = p
                e = 1
                while pe * p <= m_const:
                    pe *= p
                    e += 1

                def f_val(b: int, deg: int = m, mod: int = pe) -> int:
                    # F(b) = D_m(b) + 1 = b * D_{m-1}(b) mod p^e
                    d_prev = (pow(b, deg - 1, mod) - sum(pow(b, j, mod) for j in range(deg - 1))) % mod
                    return (b * d_prev) % mod

                self.assertEqual(f_val(0), 0)
                if e >= 2:
                    # p^{e-1} is never a root since D_{m-1}(0) = -1
                    self.assertNotEqual(f_val(p ** (e - 1)), 0)
                else:
                    # p > sqrt(M) > m = deg(F), so F cannot vanish identically on F_p
                    self.assertGreater(p * p, m_const)
                    self.assertGreater(p, m)
                    roots = [r for r in range(p) if f_val(r) == 0]
                    self.assertLessEqual(len(roots), m)
                    self.assertLess(len(roots), p)

    def test_exact_periodicity_onset_m3_4_5(self) -> None:
        """Verify periodicity starts strictly at b = m + D_m(m) + 1 (18, 176, 2350)."""
        def pierce_len(m: int, b: int) -> int:
            dm = b**m - sum(b**j for j in range(m))
            n, d = b ** (m - 1), dm
            cnt = 0
            while n:
                _, n = divmod(d, n)
                cnt += 1
            return cnt

        for m, m_const, onset in ((3, 14, 18), (4, 171, 176), (5, 2344, 2350)):
            self.assertEqual(m + m_const + 1, onset)
            # At b = m + M, r_5 = M mod M = 0, so length is exactly 5.
            self.assertEqual(pierce_len(m, onset - 1), 5)
            # For b >= onset, r_5 = M > 0, so length is strictly > 5 forever.
            for b in range(onset, onset + 40):
                self.assertGreater(pierce_len(m, b), 5)

    def test_luroth_post_run_frequency_law(self) -> None:
        """Verify the 1/((a-1)(a-2)) post-run frequency law on the m = 8 block (even & odd)."""
        from collections import Counter

        m = 8
        # Even bases: 3*2^m + 4 <= b <= 3*2^{m+1} + 2 (3*256+4=772 .. 1538, 384 bases)
        # Odd bases:  5*2^m + 5 <= b <= 5*2^{m+1} + 3 (5*256+5=1285 .. 2563, 640 bases)
        for start, stop, prefix_len in (
            (3 * (1 << m) + 4, 3 * (1 << (m + 1)) + 2, 3),
            (5 * (1 << m) + 5, 5 * (1 << (m + 1)) + 3, 2),
        ):
            counts: Counter[int] = Counter()
            total = 0
            for b in range(start, stop + 1, 2):
                terms = ceexp.certified_base_interval(
                    ceexp.luroth,
                    [2, 3, 5, 7, 11, 13, 17, 19],
                    base=b,
                    max_terms=prefix_len + m + 1,
                )
                self.assertGreaterEqual(len(terms), prefix_len + m + 1)
                self.assertEqual(terms[prefix_len : prefix_len + m], [2] * m)
                nxt = terms[prefix_len + m]
                self.assertGreaterEqual(nxt, 3)
                counts[nxt] += 1
                total += 1
            for a, expected_freq in ((3, 1 / 2), (4, 1 / 6), (5, 1 / 12)):
                self.assertAlmostEqual(counts[a] / total, expected_freq, delta=0.02)

    def test_luroth_post_run_cumulative_and_log_density(self) -> None:
        """Verify exact oscillation intervals [11/(10a(a-2)), 11/(6(a-1)^2)] and log2 density."""
        # Cutpoints up to m = 9:
        # a=3: B_min = 5*2^8*(3/2) = 1920 (11/30), B_max = 3*2^9*2 = 3072 (11/24), interior 9*2^8 = 2304 (7/18)
        # a=4: B_min = 5*2^8*(4/3) ~ 1707 (11/80), B_max = 3*2^9*(3/2) = 2304 (11/54)
        b_max = 3072
        count3 = count4 = 0
        log3 = log_total = 0.0
        p3_min = p3_mid = p3_max = 0.0
        p4_min = p4_max = 0.0
        for b in range(20, b_max + 1):
            if b % 2 == 0:
                m_run = int(math.floor(math.log2((b - 3) / 3)))
                pref_len = 3
            else:
                m_run = int(math.floor(math.log2((b - 4) / 5)))
                pref_len = 2
            terms = ceexp.certified_base_interval(
                ceexp.luroth,
                [2, 3, 5, 7, 11, 13, 17, 19],
                base=b,
                max_terms=pref_len + m_run + 1,
            )
            nxt = terms[pref_len + m_run]
            w = 1.0 / b
            log_total += w
            if nxt == 3:
                count3 += 1
                log3 += w
            elif nxt == 4:
                count4 += 1
            if b == 1707:
                p4_min = count4 / b
            elif b == 1920:
                p3_min = count3 / b
            elif b == 2304:
                p3_mid = count3 / b
                p4_max = count4 / b
            elif b == 3072:
                p3_max = count3 / b
        self.assertAlmostEqual(p3_min, 11 / 30, delta=0.01)
        self.assertAlmostEqual(p3_mid, 7 / 18, delta=0.01)
        self.assertAlmostEqual(p3_max, 11 / 24, delta=0.01)
        self.assertAlmostEqual(p4_min, 11 / 80, delta=0.01)
        self.assertAlmostEqual(p4_max, 11 / 54, delta=0.01)
        self.assertAlmostEqual(log3 / log_total, math.log2(4 / 3), delta=0.03)

    def test_luroth_post_run_moments(self) -> None:
        """Verify block mean ln(t) + 1 + ln(2) + 2*gamma and second moment (pi^2/4)*t on m = 9."""
        m = 9
        gamma = 0.5772156649015329
        const_pred = 1.0 + math.log(2.0) + 2.0 * gamma
        for c, start, stop, pref_len in (
            (3, 3 * (1 << m) + 4, 3 * (1 << (m + 1)) + 2, 3),
            (5, 5 * (1 << m) + 5, 5 * (1 << (m + 1)) + 3, 2),
        ):
            t = c * (1 << m)
            s1 = 0
            s2 = 0
            n = 0
            for b in range(start, stop + 1, 2):
                terms = ceexp.certified_base_interval(
                    ceexp.luroth,
                    [2, 3, 5, 7, 11, 13, 17, 19],
                    base=b,
                    max_terms=pref_len + m + 1,
                )
                a_val = terms[pref_len + m]
                s1 += a_val
                s2 += a_val * a_val
                n += 1
            mean_excess = (s1 / n) - math.log(t)
            m2_ratio = (s2 / n) / t
            self.assertAlmostEqual(mean_excess, const_pred, delta=0.08)
            self.assertAlmostEqual(m2_ratio, (math.pi**2) / 4.0, delta=0.08)

    def test_luroth_post_run_unique_block_maximum(self) -> None:
        """Verify sharp unique block maxima t-4 (even m>=5) and t-12 (odd m>=6)."""
        # Sharpness failures: m=4 even (52 -> 45 != 44), m=5 odd (165 -> 149 != 148).
        t4_even = ceexp.certified_base_interval(
            ceexp.luroth, ceexp.concatenation_digits(12, 52), base=52, max_terms=8
        )
        self.assertEqual(t4_even[7], 45)
        t5_odd = ceexp.certified_base_interval(
            ceexp.luroth, ceexp.concatenation_digits(12, 165), base=165, max_terms=8
        )
        self.assertEqual(t5_odd[7], 149)

        # Exact unique maximum over full blocks m=5, 6 (even) and m=6, 7 (odd).
        for c, offset, shift, pref_len, ms in (
            (3, 4, 4, 3, (5, 6)),
            (5, 5, 12, 2, (6, 7)),
        ):
            for m in ms:
                t = c * (1 << m)
                start = t + offset
                stop = 2 * t + (offset - 2)
                best_val = -1
                best_bases: list[int] = []
                for b in range(start, stop + 1, 2):
                    terms = ceexp.certified_base_interval(
                        ceexp.luroth,
                        [2, 3, 5, 7, 11, 13, 17, 19],
                        base=b,
                        max_terms=pref_len + m + 1,
                    )
                    val = terms[pref_len + m]
                    if val > best_val:
                        best_val = val
                        best_bases = [b]
                    elif val == best_val:
                        best_bases.append(b)
                self.assertEqual(best_val, t - shift)
                self.assertEqual(best_bases, [start])

    def test_luroth_post_run_exact_closed_formula(self) -> None:
        """Verify Theorem (A(b_k) = 2 + floor(t/h - kappa_c/h^2)) across full blocks m=5..8."""
        for c, kappa, offset, pref_len, ms in (
            (3, 6, 3, 3, (5, 6, 7, 8)),
            (5, 14, 4, 2, (6, 7, 8)),
        ):
            for m in ms:
                t = c * (1 << m)
                for k in range(1, t // 2 + 1):
                    h = 2 * k - 1
                    b = t + h + offset
                    terms = ceexp.certified_base_interval(
                        ceexp.luroth,
                        [2, 3, 5, 7, 11, 13, 17, 19],
                        base=b,
                        max_terms=pref_len + m + 1,
                    )
                    got = terms[pref_len + m]
                    expected = 2 + ((t * h - kappa) // (h * h))
                    self.assertEqual(got, expected, msg=f"c={c}, m={m}, k={k}, h={h}, b={b}")

    def test_luroth_post_run_exact_block_sum(self) -> None:
        """Verify Corollary (exact O(sqrt(t)) block sum t + D(t) - D(t/2) - E_c(m))."""
        def div_sum(n: int) -> int:
            s = math.isqrt(n)
            return 2 * sum(n // j for j in range(1, s + 1)) - s * s

        for m in range(5, 11):
            t = 3 * (1 << m)
            direct = sum(2 + ((t * (2 * k - 1) - 6) // ((2 * k - 1) ** 2)) for k in range(1, t // 2 + 1))
            e3 = 7 + (1 if m % 4 == 1 else 0)
            self.assertEqual(direct, t + div_sum(t) - div_sum(t // 2) - e3)

        for m in range(6, 11):
            t = 5 * (1 << m)
            direct = sum(2 + ((t * (2 * k - 1) - 14) // ((2 * k - 1) ** 2)) for k in range(1, t // 2 + 1))
            e5 = 16 + (m % 2) + sum(1 for h in (7, 9, 11, 13) if t % h == 1)
            self.assertEqual(direct, t + div_sum(t) - div_sum(t // 2) - e5)

        # Spot-check m = 40 even block (1,649,267,441,664 bases) in O(sqrt(t))
        t40 = 3 * (1 << 40)
        self.assertEqual(t40 + div_sum(t40) - div_sum(t40 // 2) - 7, 52_235_727_089_961)

    def test_dichotomy_effective_thresholds_b0(self) -> None:
        """Verify Theorem (effective b_0(j)) and Corollary (explicit CE_b B_0(k) thresholds)."""
        primes = ceexp.first_primes(30)

        def laurent_mul(a_poly: dict[int, Fraction], b_poly: dict[int, Fraction]) -> dict[int, Fraction]:
            out: dict[int, Fraction] = {}
            for ea, ca in a_poly.items():
                for eb, cb in b_poly.items():
                    val = out.get(ea + eb, Fraction(0)) + ca * cb
                    if val:
                        out[ea + eb] = val
                    elif ea + eb in out:
                        del out[ea + eb]
            return out

        def laurent_sub(a_poly: dict[int, Fraction], b_poly: dict[int, Fraction]) -> dict[int, Fraction]:
            out = dict(a_poly)
            for eb, cb in b_poly.items():
                val = out.get(eb, Fraction(0)) - cb
                if val:
                    out[eb] = val
                elif eb in out:
                    del out[eb]
            return out

        def effective_b0(kind: str, steps: int, residue: int, n_extra: int = 0) -> tuple[int, int, list]:
            trace = ceexp.trace_formal_branch(primes, kind, steps=steps, residue=residue)
            d_cum = 0
            n_trunc = 0
            for st in trace:
                s_j = st.tail_order if st.boundary_hit else 0
                assert s_j is not None
                n_trunc = max(n_trunc, d_cum + 2 * st.degree + s_j + 1)
                d_cum += st.degree
            n_trunc += n_extra

            w_tilde: dict[int, Fraction] = {n: Fraction(primes[n - 1]) for n in range(1, n_trunc + 1)}
            q_prod = Fraction(1)
            d_cum = 0
            b0 = 1 + primes[n_trunc - 1]
            for st in trace:
                d_prev = st.degree
                q_t = {-m: c for m, c in enumerate(st.polynomial) if c != 0}
                q_norm = sum(abs(c) for c in st.polynomial)
                prod = laurent_mul(q_t, w_tilde)
                w_next = (
                    laurent_sub({0: Fraction(1)}, prod)
                    if kind == "pierce"
                    else laurent_sub(prod, {0: Fraction(1)})
                )
                u_tilde = laurent_sub(w_tilde, w_next)
                q_next = q_prod * q_norm
                q_u = q_prod * (1 + q_norm)
                d_next = d_cum + d_prev
                for poly_dict, q_err in ((w_next, q_next), (u_tilde, q_u)):
                    e_min = min(poly_dict)
                    lam = poly_dict[e_min]
                    self.assertGreater(lam, 0)
                    gap = (n_trunc - d_next) - e_min
                    self.assertGreaterEqual(gap, 1)
                    tail = sum(
                        abs(c) / (Fraction(2) ** (e - e_min - 1))
                        for e, c in poly_dict.items()
                        if e > e_min
                    )
                    c_bound = tail + q_err / (Fraction(2) ** (gap - 1))
                    b0 = max(b0, math.floor(c_bound / lam) + 1)
                w_tilde = w_next
                q_prod = q_next
                d_cum = d_next
            return b0, n_trunc, trace

        expected_pierce = {1: (11, 12), 2: (49, 24), 3: (710, 352), 4: (130_383, 63_705)}
        expected_engel = {1: (10, 12), 2: (21, 18), 3: (120, 90), 4: (33_314, 18_708)}
        for kind, expected_map in (("pierce", expected_pierce), ("engel", expected_engel)):
            tree_fn = ceexp.formal_pierce_tree if kind == "pierce" else ceexp.formal_engel_tree
            exp_fn = ceexp.pierce if kind == "pierce" else ceexp.engel
            for k in range(1, 5):
                branches = tree_fn(primes, k)
                b0_min = max(effective_b0(kind, k, br.residue, n_extra=0)[0] for br in branches)
                b0_plus2 = max(effective_b0(kind, k, br.residue, n_extra=2)[0] for br in branches)
                self.assertEqual((b0_min, b0_plus2), expected_map[k])
                if k == 4:
                    for br in branches:
                        b0_br, n_br, _ = effective_b0(kind, k, br.residue, n_extra=0)
                        b_test = b0_br + ((br.residue - b0_br) % br.modulus)
                        digs = ceexp.concatenation_digits(n_br + 6, b_test)
                        got = ceexp.certified_base_interval(exp_fn, digs, base=b_test, max_terms=k)
                        self.assertEqual(got[:k], br.evaluate(b_test))

        # Featured branches in Corollary (effective CE_b) and Section 5 / Remark
        featured = [
            ("pierce", 5, 0, 18, 75),
            ("pierce", 5, 6, 18, 209),
            ("pierce", 5, 12, 18, 212),
            ("pierce", 4, 3, 24, 276),
            ("pierce", 4, 9, 24, 284),
            ("pierce", 4, 15, 24, 276),
            ("pierce", 4, 21, 24, 276),
            ("pierce", 4, 5, 6, 753),
            ("pierce", 4, 31, 42, 45_842),
            ("pierce", 6, 0, 3042, 41_525),
            ("engel", 4, 0, 6, 1_711),
        ]
        for kind, k, res, mod, exp_b0 in featured:
            b0_br, n_br, trace = effective_b0(kind, k, res, n_extra=2)
            self.assertEqual(b0_br, exp_b0)
            b_test = b0_br + ((res - b0_br) % mod)
            exp_fn = ceexp.pierce if kind == "pierce" else ceexp.engel
            digs = ceexp.concatenation_digits(n_br + 8, b_test)
            got = ceexp.certified_base_interval(exp_fn, digs, base=b_test, max_terms=k)
            pred = [int(ceexp.eval_poly(st.polynomial, b_test)) for st in trace]
            self.assertEqual(got[:k], pred)

    def test_tribonacci_minimal_period_360360(self) -> None:
        """Verify L = 360,360 is an exact period on b >= 18 and no L/p is a period."""
        period_l = math.lcm(*range(1, 15))
        self.assertEqual(period_l, 360_360)
        self.assertEqual(period_l, (2**3) * (3**2) * 5 * 7 * 11 * 13)

        def pierce_len3(b: int) -> int:
            dm = b * (b * (b - 1) - 1) - 1
            n, d = b * b, dm
            cnt = 0
            while n:
                _, n = divmod(d, n)
                cnt += 1
            return cnt

        # Exact period across all 360,360 consecutive bases b in [18, 18 + L)
        for b in range(18, 18 + period_l):
            self.assertEqual(pierce_len3(b), pierce_len3(b + period_l))

        # Onset sharpness: b = 17 fails periodicity (length 5 != length at 17 + L)
        self.assertEqual(pierce_len3(17), 5)
        self.assertNotEqual(pierce_len3(17), pierce_len3(17 + period_l))

        # No proper divisor L/p (p in {2, 3, 5, 7, 11, 13}) is a period: explicit minimal witnesses
        witnesses = [
            (2, 378, 12, 14),
            (3, 560, 10, 12),
            (5, 20, 10, 8),
            (7, 18, 7, 9),
            (11, 168, 11, 14),
            (13, 28, 8, 10),
        ]
        for p, b_wit, len_b, len_shifted in witnesses:
            self.assertGreaterEqual(b_wit, 18)
            self.assertEqual(pierce_len3(b_wit), len_b)
            self.assertEqual(pierce_len3(b_wit + period_l // p), len_shifted)
            self.assertNotEqual(len_b, len_shifted)


if __name__ == "__main__":
    unittest.main()
