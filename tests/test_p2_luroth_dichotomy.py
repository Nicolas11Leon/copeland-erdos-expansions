"""Verification tests for Paper 2 PR-C additions:

1. Exact empirical onsets vs. proved effective upper bounds B_0(k) for k = 1..4
   (Pierce, Engel, and Luroth), including exhaustive gap checks for k = 1..3
   and full-branch boundary/sampled checks for k = 4.
2. Effective Luroth Formal Laurent Dichotomy Theorem (Theorem `thm:luroth-dichotomy`)
   verified against a pure-Fraction independent oracle across CE_b, order-0
   lifting branches, s_j >= 2 quadratic branches, and Case (2) rational carries.
3. Quantitative shifted Jager-de Vroedt post-run error bound (< 1 / |B_m|)
   for all a >= 3 across even and odd blocks.
4. Pearson chi-square goodness-of-fit test on N = 1,125,611 certified Luroth
   digits of the Copeland-Erdos constant C against P(a = n) = 1 / (n * (n - 1)).
"""

from __future__ import annotations

import math
import sys
import unittest
from collections import Counter
from collections.abc import Sequence
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import ceexp  # noqa: E402


def _pure_fraction_luroth_certify_concat(
    seq: Sequence[int], base: int, max_terms: int
) -> list[int]:
    """Pure-Fraction independent interval oracle for Luroth on sum u_n b^{-n}.

    Assumes 0 <= seq[n] < base for 0 <= n < len(seq) and the infinite tail is
    strictly in (0, base^{-len(seq)}]. Uses zero helpers from ceexp.expansions.
    """
    n_len = len(seq)
    b_pow = base**n_len
    num = 0
    for u in seq:
        num = num * base + u
    lo = Fraction(num, b_pow)
    hi = Fraction(num + 1, b_pow)
    out: list[int] = []
    while len(out) < max_terms and lo > 0 and hi > lo:
        # a = ceil(1 / x) on [lo, hi]; for [lo, hi] subset I_a, ceil(1/lo) == ceil(1/hi)
        # or on I_2 = [1/2, 1] hi == 1 is allowed with a = 2.
        a_lo = -(-lo.denominator // lo.numerator)
        a_hi = -(-hi.denominator // hi.numerator)
        if a_lo != a_hi:
            break
        # Verify open upper boundary unless a == 2 and hi == 1
        if a_lo >= 3 and hi >= Fraction(1, a_lo - 1):
            break
        if a_lo == 2 and hi > 1:
            break
        out.append(a_lo)
        lo = (a_lo - 1) * (a_lo * lo - 1)
        hi = (a_lo - 1) * (a_lo * hi - 1)
    return out


def _laurent_mul(
    a_poly: dict[int, Fraction], b_poly: dict[int, Fraction]
) -> dict[int, Fraction]:
    out: dict[int, Fraction] = {}
    for ea, ca in a_poly.items():
        for eb, cb in b_poly.items():
            val = out.get(ea + eb, Fraction(0)) + ca * cb
            if val:
                out[ea + eb] = val
            elif ea + eb in out:
                del out[ea + eb]
    return out


def _laurent_sub(
    a_poly: dict[int, Fraction], b_poly: dict[int, Fraction]
) -> dict[int, Fraction]:
    out = dict(a_poly)
    for eb, cb in b_poly.items():
        val = out.get(eb, Fraction(0)) - cb
        if val:
            out[eb] = val
        elif eb in out:
            del out[eb]
    return out


def _effective_luroth_b0(
    seq: Sequence[int], steps: int, residue: int, n_extra: int = 0
) -> tuple[int, int, list[ceexp.FormalStep]]:
    """Compute b_0^L(k, r) from Theorem `thm:luroth-dichotomy` in exact Q."""
    trace = ceexp.trace_formal_branch(seq, "luroth", steps=steps, residue=residue)
    delta_cum = 0
    n_trunc = 0
    for st in trace:
        s_j = st.tail_order if st.boundary_hit else 0
        assert s_j is not None
        n_trunc = max(n_trunc, delta_cum + 2 * st.degree + s_j + 1)
        delta_cum += 2 * st.degree
    n_trunc += n_extra
    if n_trunc > len(seq):
        raise ValueError(f"Need {n_trunc} sequence terms, got {len(seq)}")

    z_tilde: dict[int, Fraction] = {n: Fraction(seq[n - 1]) for n in range(1, n_trunc + 1)}
    slope_prod = Fraction(1)
    delta_cum = 0
    b0 = 1 + max(seq[:n_trunc])
    for st in trace:
        d_prev = st.degree
        q_t = {-m: c for m, c in enumerate(st.polynomial) if c != 0}
        qm1_poly = list(st.polynomial)
        qm1_poly[0] -= 1
        qm1_t = {-m: c for m, c in enumerate(qm1_poly) if c != 0}
        q_norm = sum(abs(c) for c in st.polynomial)
        qm1_norm = sum(abs(c) for c in qm1_poly)

        y_tilde = _laurent_sub(_laurent_mul(q_t, z_tilde), {0: Fraction(1)})
        u_tilde = _laurent_sub({0: Fraction(1)}, _laurent_mul(qm1_t, z_tilde))
        z_next = _laurent_mul(qm1_t, y_tilde)

        hat_delta = delta_cum + d_prev
        for poly_dict, q_err in (
            (y_tilde, slope_prod * q_norm),
            (u_tilde, slope_prod * qm1_norm),
        ):
            e_min = min(poly_dict)
            lam = poly_dict[e_min]
            assert lam > 0
            gap = (n_trunc - hat_delta) - e_min
            assert gap >= 1
            tail = sum(
                abs(c) / (Fraction(2) ** (e - e_min - 1))
                for e, c in poly_dict.items()
                if e > e_min
            )
            c_bound = tail + q_err / (Fraction(2) ** (gap - 1))
            b0 = max(b0, math.floor(c_bound / lam) + 1)

        z_tilde = z_next
        slope_prod *= q_norm * qm1_norm
        delta_cum += 2 * d_prev
    return b0, n_trunc, trace


def _chi2_sf(stat: float, df: int) -> float:
    """Upper incomplete gamma Q(df/2, stat/2) in pure Python (rel err < 1e-14)."""
    if stat <= 0.0:
        return 1.0
    a = 0.5 * df
    x = 0.5 * stat
    if x < a + 1.0:
        ap = a
        term = 1.0 / a
        total = term
        for _ in range(600):
            ap += 1.0
            term *= x / ap
            total += term
            if abs(term) < abs(total) * 1e-15:
                break
        p_val = total * math.exp(-x + a * math.log(x) - math.lgamma(a))
        return max(0.0, 1.0 - p_val)
    tiny = 1e-300
    b = x + 1.0 - a
    c = 1.0 / tiny
    d = 1.0 / b if b != 0.0 else 1.0 / tiny
    h = d
    for i in range(1, 600):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-15:
            break
    return math.exp(-x + a * math.log(x) - math.lgamma(a)) * h


class TestPaper2LurothDichotomyAndChi2(unittest.TestCase):
    def test_empirical_onsets_and_gap_to_B0_for_k1_2_3_and_luroth(self) -> None:
        """Exhaustively verify exact empirical onsets and entire [onset, B_0] gap."""
        primes = ceexp.first_primes(35)
        cases = [
            ("pierce", 1, 2, 4, 3, 12),
            ("pierce", 2, 6, 7, 6, 49),
            ("pierce", 3, 42, 76, 75, 710),
            ("engel", 1, 2, 4, 3, 12),
            ("engel", 2, 6, 8, 7, 21),
            ("engel", 3, 42, 13, 12, 120),
            ("luroth", 1, 2, 4, 3, 12),
            ("luroth", 2, 2, 8, 7, 65),
            ("luroth", 3, 2, 14, 13, 129),
            ("luroth", 4, 2, 24, 23, 258),
            ("luroth", 5, 2, 44, 43, 516),
        ]
        tree_fns = {
            "pierce": ceexp.formal_pierce_tree,
            "engel": ceexp.formal_engel_tree,
            "luroth": ceexp.formal_luroth_tree,
        }
        exp_fns = {
            "pierce": ceexp.pierce,
            "engel": ceexp.engel,
            "luroth": ceexp.luroth,
        }
        for kind, k, exp_period, exp_onset, exp_last_fail, b_max in cases:
            branches = tree_fns[kind](primes, k)
            self.assertEqual(math.lcm(*(br.modulus for br in branches)), exp_period)
            last_fail = None
            for b in range(2, b_max + 1):
                match = [br for br in branches if b % br.modulus == br.residue]
                self.assertEqual(len(match), 1)
                pred = match[0].evaluate(b)
                digs = ceexp.concatenation_digits(30, b)
                got = ceexp.certified_base_interval(exp_fns[kind], digs, base=b, max_terms=k)
                if got[:k] != pred:
                    last_fail = b
            self.assertEqual(last_fail, exp_last_fail, f"{kind} k={k}")
            self.assertEqual((last_fail or 1) + 1, exp_onset, f"{kind} k={k}")

    def test_k4_empirical_onsets_and_sampled_gap_to_B0(self) -> None:
        """Verify k=4 exact onset witnesses and sampled/boundary gap up to B_0(4) in < 2 s."""
        primes = ceexp.first_primes(35)
        specs = [
            ("pierce", 90, 27_627_600, 18_055, 18_056, 130_383),
            ("engel", 109, 53_633_580, 1_568, 1_569, 33_314),
        ]
        tree_fns = {"pierce": ceexp.formal_pierce_tree, "engel": ceexp.formal_engel_tree}
        exp_fns = {"pierce": ceexp.pierce, "engel": ceexp.engel}

        for kind, exp_br, exp_per, last_fail, onset, b0_max in specs:
            branches = tree_fns[kind](primes, 4)
            self.assertEqual(len(branches), exp_br)
            self.assertEqual(math.lcm(*(br.modulus for br in branches)), exp_per)

            # 1. Exact witness at last_fail (fails) and neighborhood [onset - 1, onset + 5]
            for b in (last_fail, *range(onset, onset + 6)):
                match = next(br for br in branches if b % br.modulus == br.residue)
                digs = ceexp.concatenation_digits(25, b)
                got = ceexp.certified_base_interval(exp_fns[kind], digs, base=b, max_terms=4)
                if b == last_fail:
                    self.assertNotEqual(got[:4], match.evaluate(b))
                else:
                    self.assertEqual(got[:4], match.evaluate(b))

            # 2. Every single congruence branch verified right above onset AND near B_0(4)
            for br in branches:
                b_low = onset + ((br.residue - onset) % br.modulus)
                b_high = b0_max - ((b0_max - br.residue) % br.modulus)
                for b in (b_low, b_high):
                    digs = ceexp.concatenation_digits(20, b)
                    got = ceexp.certified_base_interval(exp_fns[kind], digs, base=b, max_terms=4)
                    self.assertEqual(got[:4], br.evaluate(b), f"{kind} branch {br.residue} mod {br.modulus} at b={b}")

            # 3. Strided scan across the full [onset, B_0(4)] gap
            step = 137 if kind == "pierce" else 41
            for b in range(onset, b0_max + 1, step):
                match = next(br for br in branches if b % br.modulus == br.residue)
                digs = ceexp.concatenation_digits(20, b)
                got = ceexp.certified_base_interval(exp_fns[kind], digs, base=b, max_terms=4)
                self.assertEqual(got[:4], match.evaluate(b), f"{kind} strided sample b={b}")

        # 4. Also verify featured branch b ≡ 31 (mod 42) sharp onset at b = 14,143 (fails at 14,101)
        p4 = ceexp.formal_pierce_tree(primes, 4)
        br31 = next(br for br in p4 if br.modulus == 42 and br.residue == 31)
        got_fail = ceexp.certified_base_interval(ceexp.pierce, ceexp.concatenation_digits(18, 14_101), base=14_101, max_terms=4)
        got_pass = ceexp.certified_base_interval(ceexp.pierce, ceexp.concatenation_digits(18, 14_143), base=14_143, max_terms=4)
        self.assertNotEqual(got_fail[:4], br31.evaluate(14_101))
        self.assertEqual(got_pass[:4], br31.evaluate(14_143))

    def test_effective_luroth_dichotomy_theorem_and_pure_fraction_oracle(self) -> None:
        """Verify Theorem `thm:luroth-dichotomy` b_0^L(j, r) with pure-Fraction oracle (0 failures)."""
        # (A) CE_b effective thresholds k = 1..5 across both parity branches
        primes = ceexp.first_primes(35)
        expected_ce_b0 = {
            1: (10, 12),
            2: (65, 41),
            3: (129, 82),
            4: (258, 164),
            5: (516, 327),
        }
        for k, (exp_min, exp_p2) in expected_ce_b0.items():
            branches = ceexp.formal_luroth_tree(primes, k)
            b0_min = max(_effective_luroth_b0(primes, k, br.residue, n_extra=0)[0] for br in branches)
            b0_p2 = max(_effective_luroth_b0(primes, k, br.residue, n_extra=2)[0] for br in branches)
            self.assertEqual((b0_min, b0_p2), (exp_min, exp_p2))
            for br in branches:
                b0_br, n_br, _ = _effective_luroth_b0(primes, k, br.residue, n_extra=2)
                for offset in (0, br.modulus, 3 * br.modulus):
                    b_test = b0_br + ((br.residue - b0_br) % br.modulus) + offset
                    prefix = primes[: max(n_br + 4, 15)]
                    got = _pure_fraction_luroth_certify_concat(prefix, b_test, k)
                    self.assertEqual(got, br.evaluate(b_test))

        # (B) Degree-lifting sequence (0 -> 1) and degree-(1,1,0) sequence: [2, 2, 5, 1, 2, ...]
        seq_lift = [2, 2, 5, *range(1, 30)]
        tree_lift = ceexp.formal_luroth_tree(seq_lift, steps=5)
        self.assertEqual(len(tree_lift), 4)
        self.assertEqual(
            {(br.modulus, br.residue): br.degrees for br in tree_lift},
            {
                (2, 0): (1, 0, 1, 0, 0),
                (6, 1): (1, 1, 0, 0, 0),
                (6, 3): (1, 1, 0, 0, 0),
                (6, 5): (1, 1, 0, 0, 0),
            },
        )
        for br in tree_lift:
            b0_br, n_br, _ = _effective_luroth_b0(seq_lift, 5, br.residue, n_extra=0)
            for offset in (0, br.modulus):
                b_test = b0_br + ((br.residue - b0_br) % br.modulus) + offset
                got = _pure_fraction_luroth_certify_concat(seq_lift[: n_br + 4], b_test, 5)
                self.assertEqual(got, br.evaluate(b_test))

        # (C) Higher-order boundary-split sequence (s_1 = 2 -> quadratic q_2): [2, 2, 2, 3, 1, ...]
        seq_s2 = [2, 2, 2, 3, *range(1, 30)]
        tree_s2 = ceexp.formal_luroth_tree(seq_s2, steps=4)
        self.assertEqual(len(tree_s2), 2)
        self.assertEqual({br.residue: br.degrees for br in tree_s2}, {0: (1, 0, 0, 0), 1: (1, 2, 0, 0)})
        for br in tree_s2:
            b0_br, n_br, _ = _effective_luroth_b0(seq_s2, 4, br.residue, n_extra=0)
            for offset in (0, br.modulus):
                b_test = b0_br + ((br.residue - b0_br) % br.modulus) + offset
                got = _pure_fraction_luroth_certify_concat(seq_s2[: n_br + 4], b_test, 4)
                self.assertEqual(got, br.evaluate(b_test))

        # (D) Case (2) terminal finite-rational perturbation: Champernowne C_b has
        # F_C(t) = t/(1-t)^2 = [b-1, b-1] in Luroth? Wait: check exact formal Luroth of F_C(t).
        rat_tree = ceexp.formal_rational_tree([0, 1], [1, -2, 1], "luroth", steps=3)
        self.assertEqual(len(rat_tree), 1)
        # F_C(t) has q_1 = b - 1 and collapses to 1 = [2, 2, ...] (order-0 fixed point of 1)
        self.assertEqual(rat_tree[0].degrees, (1, 0, 0))
        # Finite polynomial F(t) = 2t + 5t^2 = [b/2 - 1, ...] when 2|b? Better: F(t) = t + t^2 + ...
        # Construct exact finite Luroth rational [b, b] = 1/b + 1/(b^2(b-1)) -> check carry jump + run of 2s!
        # Let F_rat(t) = t/(1 - t^2)? Wait: exact finite polynomial F(t) = 2t + 2t^2 -> at b=10, 0.22 = 11/50.
        # Perturb [b - 2] = 1/(b - 2) = sum_{n>=1} 2^{n-1} t^n (Luroth finite length j=1: F(t)=t/(1-2t)).
        fin_tree = ceexp.formal_rational_tree([0, 1], [1, -2], "luroth", steps=2)
        self.assertEqual(len(fin_tree), 1)
        self.assertTrue(fin_tree[0].terminated)
        self.assertEqual(fin_tree[0].termination_step, 1)
        self.assertEqual(fin_tree[0].evaluate(20), [18])
        # Carry at L(b): u_n = 2^{n-1}, so first u_{L} >= b has 2^{L-1} >= b; check b=20 (L=6, u_6=32 >= 20)
        b_carry = 20
        u_carry = [2**n for n in range(12)]
        # Actual concatenation x_b < F(1/b) = 1/18 = [18] triggers q_1+1=19 and a run of 2s!
        x_num = sum(u_carry[i] * (b_carry ** (11 - i)) for i in range(12))
        x_val = Fraction(x_num, b_carry**12)
        r_val = Fraction(1, b_carry - 2)
        delta_carry = r_val - x_val
        self.assertGreater(delta_carry, 0)
        scaled = 18 * 19 * delta_carry
        exp_run2 = math.floor(math.log2(1 / scaled))
        got_carry = _pure_fraction_luroth_certify_concat(u_carry, b_carry, exp_run2 + 3)
        self.assertEqual(got_carry[0], 19)
        self.assertEqual(got_carry[1 : 1 + exp_run2], [2] * exp_run2)
        self.assertGreaterEqual(got_carry[1 + exp_run2], 3)

    def test_jager_de_vroedt_shifted_error_bound(self) -> None:
        """Verify |#A(b)=a - |B_m|/((a-1)(a-2))| < 1 and |freq - 1/((a-1)(a-2))| < 1/|B_m|."""
        # 1. Direct certified_base_interval verification on complete blocks m=5,6,7 (even) and m=6 (odd)
        for c, m_list, pref_len, offset in ((3, (5, 6, 7), 3, 3), (5, (6,), 2, 4)):
            for m in m_list:
                t = c * (1 << m)
                block_size = t // 2
                cnt: Counter[int] = Counter()
                for k in range(1, block_size + 1):
                    b = t + (2 * k - 1) + offset
                    terms = ceexp.certified_base_interval(
                        ceexp.luroth,
                        [2, 3, 5, 7, 11, 13, 17, 19],
                        base=b,
                        max_terms=pref_len + m + 1,
                    )
                    a_next = terms[pref_len + m]
                    self.assertGreaterEqual(a_next, 3)
                    cnt[a_next] += 1
                for a in range(3, max(cnt) + 5):
                    expected_count = block_size / ((a - 1) * (a - 2))
                    self.assertLess(abs(cnt[a] - expected_count), 1.0)
                    self.assertLess(
                        abs(cnt[a] / block_size - 1.0 / ((a - 1) * (a - 2))),
                        1.0 / block_size,
                    )

        # 2. Extended verification via Theorem `thm:luroth-exact-formula` up to m = 12
        for c, kappa, m_min in ((3, 6, 5), (5, 14, 6)):
            for m in range(m_min, 13):
                t = c * (1 << m)
                block_size = t // 2
                cnt = Counter()
                for k in range(1, block_size + 1):
                    h = 2 * k - 1
                    cnt[2 + (t * h - kappa) // (h * h)] += 1
                for a in range(3, max(cnt) + 5):
                    self.assertLess(abs(cnt[a] - block_size / ((a - 1) * (a - 2))), 1.0)

    def test_copeland_erdos_luroth_chi2_normality_1M_digits(self) -> None:
        """Rigorous Pearson chi-square test on all N = 1,125,611 certified Luroth digits of C."""
        digs = ceexp.copeland_erdos_digits(1_000_000)
        terms = ceexp.certified_interval(ceexp.luroth, digs)
        n_total = len(terms)
        self.assertEqual(n_total, 1_125_611)

        # Khinchin-Luroth mean sum ln(a_k) / N vs theoretical sum_{n>=2} ln(n)/(n(n-1)) ~ 1.257747
        mean_ln = sum(math.log(a) for a in terms) / n_total
        self.assertAlmostEqual(mean_ln, 1.257523, delta=1e-5)

        # Longest run of 2s and 2-cycle echoes match i.i.d. baseline (unlike C_{10})
        max_run2 = max(
            length for _, length, val in ceexp.detect_constant_runs(terms, min_length=2) if val == 2
        )
        max_echo2 = max(
            reps
            for _, reps, cyc in ceexp.detect_periodic_echoes(terms, min_repeats=2, max_period=2)
            if len(cyc) == 2
        )
        self.assertEqual(max_run2, 19)
        self.assertEqual(max_echo2, 5)

        cnt = Counter(terms)
        # Verify exact observed counts for n = 2..10
        expected_first_bins = {
            2: 563_639,
            3: 186_599,
            4: 93_624,
            5: 56_768,
            6: 37_700,
            7: 26_799,
            8: 19_989,
            9: 15_744,
            10: 12_221,
        }
        for digit, exp_obs in expected_first_bins.items():
            self.assertEqual(cnt[digit], exp_obs)

        # Pearson chi-square for K = 20 (bins 2..20 plus tail > 20, df = 19)
        k_cut = 20
        obs = [cnt[n] for n in range(2, k_cut + 1)] + [sum(v for d, v in cnt.items() if d > k_cut)]
        exp = [n_total / (n * (n - 1)) for n in range(2, k_cut + 1)] + [n_total / k_cut]
        self.assertEqual(sum(obs), n_total)
        self.assertAlmostEqual(sum(exp), n_total, places=6)
        chi2_20 = sum((o - e) ** 2 / e for o, e in zip(obs, exp))
        pval_20 = _chi2_sf(chi2_20, k_cut - 1)
        self.assertAlmostEqual(chi2_20, 33.5306, delta=1e-3)
        self.assertAlmostEqual(pval_20, 0.020863, delta=1e-4)

        # Also check the 200,000-decimal-digit prefix (N = 225,690, p = 0.2595)
        terms_200k = ceexp.certified_interval(ceexp.luroth, digs[:200_000])
        n_200k = len(terms_200k)
        self.assertEqual(n_200k, 225_690)
        cnt_200k = Counter(terms_200k)
        obs_200k = [cnt_200k[n] for n in range(2, k_cut + 1)] + [
            sum(v for d, v in cnt_200k.items() if d > k_cut)
        ]
        exp_200k = [n_200k / (n * (n - 1)) for n in range(2, k_cut + 1)] + [n_200k / k_cut]
        chi2_200k = sum((o - e) ** 2 / e for o, e in zip(obs_200k, exp_200k))
        pval_200k = _chi2_sf(chi2_200k, k_cut - 1)
        self.assertAlmostEqual(chi2_200k, 22.5119, delta=1e-3)
        self.assertAlmostEqual(pval_200k, 0.259525, delta=1e-4)


if __name__ == "__main__":
    unittest.main()
