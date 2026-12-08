"""Tests for ERS58 / Shallit (1986) empirical comparison and unified order-2 recurrence theorems."""

from __future__ import annotations

import ast
import inspect
import math
import statistics
import sys
import unittest
from collections.abc import Iterable
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from ceexp import certified_interval, continued_fraction, engel, pierce  # noqa: E402


# --- Pure-Python independent oracle (Fraction/int only; zero ceexp calls) ---
def _oracle_step(mode: str, x: Fraction) -> tuple[int, Fraction]:
    if mode == "pierce":
        d = x.denominator // x.numerator
        return d, 1 - d * x
    if mode == "engel":
        d = (x.denominator + x.numerator - 1) // x.numerator
        return d, d * x - 1
    if mode == "luroth":
        d = 2 if x == 1 else (x.denominator + x.numerator - 1) // x.numerator
        return d, (d - 1) * (d * x - 1)
    raise ValueError(f"unsupported mode: {mode!r}")


def _oracle_certify_interval(
    mode: str,
    lo: Fraction,
    hi: Fraction,
    max_terms: int | None = None,
) -> tuple[int, ...]:
    """Certify common prefix of Pierce, Engel, or Luroth terms on [lo, hi] using Fraction."""
    if max_terms == 0 or lo <= 0 or hi < lo:
        return ()
    if mode == "pierce" and hi >= 1:
        return ()
    if mode == "luroth" and hi > 1:
        return ()
    out: list[int] = []
    x_lo, x_hi = lo, hi
    while x_lo > 0 and x_hi > 0 and (max_terms is None or len(out) < max_terms):
        d_lo, nx_lo = _oracle_step(mode, x_lo)
        d_hi, nx_hi = _oracle_step(mode, x_hi)
        if d_lo != d_hi:
            break
        out.append(d_lo)
        x_lo, x_hi = nx_lo, nx_hi
    return tuple(out)


def _oracle_exact_rational(mode: str, r: Fraction, max_terms: int = 40) -> tuple[int, ...]:
    """Compute exact rational expansion terms via pure Fraction arithmetic."""
    return _oracle_certify_interval(mode, r, r, max_terms=max_terms)


def _digits_base(n: int, base: int) -> list[int]:
    if n == 0:
        return [0]
    digs: list[int] = []
    while n > 0:
        n, rem = divmod(n, base)
        digs.append(rem)
    digs.reverse()
    return digs


def _concat_interval(seq: Iterable[int], base: int, num_digits: int) -> tuple[Fraction, Fraction]:
    digs: list[int] = []
    for val in seq:
        digs.extend(_digits_base(val, base))
        if len(digs) >= num_digits:
            break
    digs = digs[:num_digits]
    num = 0
    for d in digs:
        num = num * base + d
    den = base**num_digits
    return Fraction(num, den), Fraction(num + 1, den)


def _order2_seq(k: int, sigma: int, count: int = 40) -> list[int]:
    u = [1, k]
    while len(u) < count:
        u.append(k * u[-1] + sigma * u[-2])
    return u


def _load_bfile(path: Path) -> list[int]:
    terms: list[int] = []
    for idx, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        stripped = line.strip()
        if not stripped:
            continue
        i_str, v_str = stripped.split()
        if int(i_str) != idx:
            raise AssertionError(f"Expected 1-based index {idx}, got {i_str} in {path}")
        terms.append(int(v_str))
    return terms


def _champ10_digits(n_digits: int) -> str:
    parts: list[str] = []
    tot = 0
    k = 1
    while tot < n_digits:
        s = str(k)
        parts.append(s)
        tot += len(s)
        k += 1
    return "".join(parts)[:n_digits]


def _ks_exp1(increments: list[float]) -> float:
    sorted_x = sorted(increments)
    m = len(sorted_x)
    best = 0.0
    for i, x in enumerate(sorted_x):
        cdf = 1.0 - math.exp(-x)
        best = max(best, (i + 1) / m - cdf, cdf - i / m)
    return best


class TestERSAndShallitExperiment(unittest.TestCase):
    @unittest.skipUnless(
        (ROOT / "data" / "b_engel_copeland_erdos.txt").exists()
        and (ROOT / "paper" / "numbers.tex").exists(),
        "repository data/paper files are not packaged in sdist",
    )
    def test_c_bfiles_exact_format_and_ers58_shallit86(self) -> None:
        c_eng = _load_bfile(ROOT / "data" / "b_engel_copeland_erdos.txt")
        c_prc = _load_bfile(ROOT / "data" / "b_pierce_copeland_erdos.txt")
        self.assertEqual(len(c_eng), 2136)
        self.assertEqual(len(c_prc), 2155)
        self.assertEqual(c_eng[:7], [5, 6, 15, 15, 20, 360, 644])
        self.assertEqual(c_prc[:6], [4, 17, 35, 133, 611, 725])
        for i in range(len(c_eng) - 1):
            self.assertLessEqual(c_eng[i], c_eng[i + 1])
        for i in range(len(c_prc) - 1):
            self.assertLess(c_prc[i], c_prc[i + 1])

        eng_logs = [math.log(v) for v in c_eng]
        eng_inc = [eng_logs[i + 1] - eng_logs[i] for i in range(len(c_eng) - 1)]
        z_eng = (eng_logs[-1] - len(c_eng)) / math.sqrt(len(c_eng))
        self.assertAlmostEqual(eng_logs[-1] / len(c_eng), 1.009205, places=5)
        self.assertAlmostEqual(z_eng, 0.4254, places=3)
        self.assertAlmostEqual(statistics.mean(eng_inc), 1.0089, places=3)
        self.assertAlmostEqual(statistics.stdev(eng_inc), 1.0047, places=3)
        self.assertLess(_ks_exp1(eng_inc), 0.02)

        prc_logs = [math.log(v) for v in c_prc]
        prc_inc = [prc_logs[i + 1] - prc_logs[i] for i in range(len(c_prc) - 1)]
        z_prc = (prc_logs[-1] - len(c_prc)) / math.sqrt(len(c_prc))
        self.assertAlmostEqual(prc_logs[-1] / len(c_prc), 1.004940, places=5)
        self.assertAlmostEqual(z_prc, 0.2293, places=3)
        self.assertAlmostEqual(statistics.mean(prc_inc), 1.0048, places=3)
        self.assertAlmostEqual(statistics.stdev(prc_inc), 0.9864, places=3)
        self.assertLess(_ks_exp1(prc_inc), 0.02)

        # Fixed-k z-scores for k in {250, 500, 1000, 1500, 2000} (unconditioned on precision cutoff).
        ks_check = (250, 500, 1000, 1500, 2000)
        eng_z_expected = (-0.31, 0.17, 0.52, -0.08, 0.47)
        prc_z_expected = (-0.47, -0.19, -0.44, -0.57, -0.01)
        for k, ze, zp in zip(ks_check, eng_z_expected, prc_z_expected):
            self.assertAlmostEqual((eng_logs[k - 1] - k) / math.sqrt(k), ze, places=2)
            self.assertAlmostEqual((prc_logs[k - 1] - k) / math.sqrt(k), zp, places=2)

        # Verify paper/numbers.tex is synchronized with certified data and CF typicality JSON.
        numbers_tex = (ROOT / "paper" / "numbers.tex").read_text(encoding="utf-8")
        self.assertIn(f"\\newcommand{{\\EngelLnFinal}}{{{eng_logs[-1] / len(c_eng):.6f}}}", numbers_tex)
        self.assertIn(f"\\newcommand{{\\EngelZFinal}}{{{z_eng:+.4f}}}", numbers_tex)
        self.assertIn(f"\\newcommand{{\\EngelIncKS}}{{{_ks_exp1(eng_inc):.4f}}}", numbers_tex)
        self.assertIn(f"\\newcommand{{\\PierceLnFinal}}{{{prc_logs[-1] / len(c_prc):.6f}}}", numbers_tex)
        self.assertIn(f"\\newcommand{{\\PierceZFinal}}{{{z_prc:+.4f}}}", numbers_tex)
        self.assertIn(f"\\newcommand{{\\PierceIncKS}}{{{_ks_exp1(prc_inc):.4f}}}", numbers_tex)
        self.assertIn("\\newcommand{\\CFTerms}{969{,}344}", numbers_tex)

    def test_c10_certified_ers58_shallit86_contrast(self) -> None:
        digits = _champ10_digits(200_000)
        c10_eng = certified_interval(engel, digits)
        c10_prc = certified_interval(pierce, digits)
        self.assertEqual(len(c10_eng), 1007)
        self.assertEqual(len(c10_prc), 701)

        # Cross-check leading terms against pure-Fraction independent oracle.
        lo = Fraction(int(digits[:500]), 10**500)
        hi = lo + Fraction(1, 10**500)
        self.assertEqual(
            tuple(c10_eng[:12]),
            _oracle_certify_interval("engel", lo, hi, max_terms=12),
        )
        self.assertEqual(
            tuple(c10_prc[:11]),
            _oracle_certify_interval("pierce", lo, hi, max_terms=11),
        )
        self.assertEqual(c10_eng[:9], [9, 10, 10, 10, 10, 10, 10, 10, 53])
        self.assertEqual(c10_prc[:4], [8, 80, 81, 18868])

        eng_logs = [math.log(v) for v in c10_eng]
        z_eng_tail = [(eng_logs[k - 1] - k) / math.sqrt(k) for k in range(100, len(c10_eng) + 1)]
        self.assertAlmostEqual((eng_logs[99] - 100) / math.sqrt(100), -6.96, places=2)
        self.assertAlmostEqual((eng_logs[499] - 500) / math.sqrt(500), -2.15, places=2)
        self.assertAlmostEqual((eng_logs[999] - 1000) / math.sqrt(1000), -1.03, places=2)
        self.assertAlmostEqual(max(z_eng_tail), -0.90, places=2)
        self.assertTrue(all(z < 0.0 for z in z_eng_tail))

        prc_logs = [math.log(v) for v in c10_prc]
        prc_inc = [prc_logs[i + 1] - prc_logs[i] for i in range(len(c10_prc) - 1)]
        z_prc_tail = [(prc_logs[k - 1] - k) / math.sqrt(k) for k in range(100, len(c10_prc) + 1)]
        self.assertGreater(prc_inc[10], 310.0)
        self.assertGreater(statistics.stdev(prc_inc), 10.0)
        self.assertGreater(z_prc_tail[0], 30.0)
        self.assertGreater(z_prc_tail[-1], 10.0)

        # Extend C_10 Engel trajectory and Lochs CF contrast to N = 1,000,000 digits.
        digits_1m = _champ10_digits(1_000_000)
        c10_eng_1m = certified_interval(engel, digits_1m)
        self.assertEqual(len(c10_eng_1m), 2190)
        eng_logs_1m = [math.log(v) for v in c10_eng_1m]
        for k, z_exp in ((100, -6.96), (500, -2.15), (1000, -1.03), (1500, -0.97), (2000, -1.43)):
            self.assertAlmostEqual((eng_logs_1m[k - 1] - k) / math.sqrt(k), z_exp, places=2)
        self.assertTrue(
            all((eng_logs_1m[k - 1] - k) / math.sqrt(k) < 0.0 for k in range(100, len(c10_eng_1m) + 1))
        )

        c10_cf_1m = certified_interval(continued_fraction, digits_1m)
        self.assertEqual(len(c10_cf_1m), 1707)
        self.assertAlmostEqual(len(c10_cf_1m) / 1_000_000, 0.001707, places=6)
        old_limit = sys.get_int_max_str_digits()
        sys.set_int_max_str_digits(0)
        try:
            top3_digits = sorted((len(str(a)) for a in c10_cf_1m[1:]), reverse=True)[:3]
        finally:
            sys.set_int_max_str_digits(old_limit)
        self.assertEqual(top3_digits, [411_100, 33_102, 33_056])


class TestUnifiedOrder2Oracle(unittest.TestCase):
    def test_pure_oracle_has_zero_ceexp_dependencies(self) -> None:
        source = "\n".join(
            [
                inspect.getsource(_oracle_step),
                inspect.getsource(_oracle_certify_interval),
                inspect.getsource(_oracle_exact_rational),
            ]
        )
        tree = ast.parse(source)
        names = {node.id for node in ast.walk(tree) if isinstance(node, ast.Name)}
        forbidden = {"ceexp", "certified_interval", "engel", "pierce", "luroth"}
        self.assertEqual(names & forbidden, set())

    def test_unified_generating_rational_identities(self) -> None:
        for sigma in (1, -1):
            k_start = 1 if sigma == 1 else 2
            for k in range(k_start, 6):
                u = _order2_seq(k, sigma, count=20)
                for b in range(2 * k + 2 if sigma == 1 else k + 2, 2 * k + 12):
                    den = b * b - k * b - sigma
                    r = Fraction(b, den)
                    # Verify signed tail identity: r - sum_{n=1}^{M} u_n b^{-n} = b^{-M}(u_{M+1} b + sigma u_M)/D.
                    for m_cut in (3, 6):
                        prefix_sum = sum(Fraction(u[n - 1], b**n) for n in range(1, m_cut + 1))
                        expected_tail = Fraction(u[m_cut] * b + sigma * u[m_cut - 1], den * b**m_cut)
                        self.assertEqual(r - prefix_sum, expected_tail)

                    if sigma == 1:
                        # Engel 2-term <b-k, D> and Luroth (b-k, b+2, ...).
                        self.assertEqual(_oracle_exact_rational("engel", r), (b - k, den))
                        lu = _oracle_exact_rational("luroth", r, max_terms=4)
                        self.assertEqual(lu[:2], (b - k, b + 2))
                        y1 = Fraction(b - k - 1, den)
                        y2 = (b + 1) * ((b + 2) * y1 - 1)
                        self.assertEqual(1 - y2, Fraction(k * (b + 2), den))
                    else:
                        # Pierce 2-term [b-k, D] and Luroth (b-k+1, 2, ...).
                        self.assertEqual(_oracle_exact_rational("pierce", r), (b - k, den))
                        lu = _oracle_exact_rational("luroth", r, max_terms=4)
                        self.assertEqual(lu[:2], (b - k + 1, 2))
                        y1 = (b - k) * ((b - k + 1) * r - 1)
                        self.assertEqual(1 - y1, Fraction(b - k + 1, den))
                        if k == 2:
                            self.assertEqual(_oracle_exact_rational("engel", r), (b - 1, b - 1))
                        elif k == 3:
                            self.assertEqual(_oracle_exact_rational("engel", r), (b - 2, b - 2, den))
                        elif (b - 1) * (b - 1) % (k - 2) == 0:
                            self.assertEqual(
                                _oracle_exact_rational("engel", r),
                                (b - k + 1, b - k + 1, den // (k - 2)),
                            )

    def test_pierce_and_engel_sharp_thresholds_both_sides(self) -> None:
        # 1. Chebyshev (sigma = -1) Pierce sharp threshold: b >= u_8^(k) - 3k - 1.
        for k in (3, 4, 5, 6):
            u = _order2_seq(k, -1, count=18)
            u8 = u[7]
            b_sharp = u8 - 3 * k - 1
            for b, should_pass in ((b_sharp - 1, False), (b_sharp, True)):
                lo, hi = _concat_interval(u, b, num_digits=16)
                terms = _oracle_certify_interval("pierce", lo, hi, max_terms=6)
                self.assertGreaterEqual(len(terms), 3)
                expected = (b - k, b * b - k * b, b * b - k * b + 1)
                if should_pass:
                    self.assertEqual(terms[:3], expected, f"Chebyshev Pierce failed at k={k}, b={b}")
                else:
                    self.assertNotEqual(terms[:3], expected, f"Chebyshev Pierce passed early at k={k}, b={b}")

        # 2. Chebyshev (sigma = -1, k = 3) Engel sharp threshold: b >= u_7^(3) - 8 = 369.
        u_cheb3 = _order2_seq(3, -1, count=16)
        for b, should_pass in ((368, False), (369, True), (2584, True)):
            lo, hi = _concat_interval(u_cheb3, b, num_digits=18)
            terms = _oracle_certify_interval("engel", lo, hi, max_terms=6)
            self.assertGreaterEqual(len(terms), 3)
            expected = (b - 2, b - 2, b * b - 3 * b + 2)
            if should_pass:
                self.assertEqual(terms[:3], expected, f"Chebyshev k=3 Engel failed at b={b}")
            else:
                self.assertNotEqual(terms[:3], expected, f"Chebyshev k=3 Engel passed early at b={b}")

        # 3. k-Fibonacci (sigma = +1, m = 1) Pierce sharp threshold: b > u_9^(k) for k in {2, 3, 4}.
        for k in (2, 3, 4):
            u = _order2_seq(k, 1, count=20)
            u9 = u[8]
            self.assertEqual((u9 * u9 - 1) % k, 0)
            b_ok = u9 + 1
            while (b_ok * b_ok - 1) % k != 0:
                b_ok += 1
            for b, should_pass in ((u9, False), (b_ok, True)):
                lo, hi = _concat_interval(u, b, num_digits=25)
                terms = _oracle_certify_interval("pierce", lo, hi, max_terms=7)
                self.assertGreaterEqual(len(terms), 5)
                den = b * b - k * b - 1
                expected = (b - k - 1, b - k, b + 1, den // k - 1, den // k)
                if should_pass:
                    self.assertEqual(terms[:5], expected, f"k-Fib m=1 failed at k={k}, b={b}")
                else:
                    self.assertNotEqual(terms[:5], expected, f"k-Fib m=1 passed early at k={k}, b={b}")

        # 4. Pell (k = 2, sigma = +1) even sharp threshold: 1180 fails, 1182 passes;
        #    odd sharp threshold: 241, 243, 501, 983, 985 fail, 987, 989 pass.
        pell = _order2_seq(2, 1, count=20)
        for b, should_pass in ((1180, False), (1182, True)):
            lo, hi = _concat_interval(pell, b, num_digits=25)
            terms = _oracle_certify_interval("pierce", lo, hi, max_terms=7)
            den = b * b - 2 * b - 1
            expected = (b - 3, b - 2, b + 1, (den - 1) // 2, den)
            if should_pass:
                self.assertEqual(terms[:5], expected)
            else:
                self.assertNotEqual(terms[:5], expected)
        for b, should_pass in ((241, False), (243, False), (501, False), (983, False), (985, False), (987, True), (989, True)):
            lo, hi = _concat_interval(pell, b, num_digits=25)
            terms = _oracle_certify_interval("pierce", lo, hi, max_terms=7)
            den = b * b - 2 * b - 1
            expected = (b - 3, b - 2, b + 1, (den - 1) // 2, (den + 1) // 2)
            if should_pass:
                self.assertEqual(terms[:5], expected)
            else:
                self.assertNotEqual(terms[:5], expected)

        # 5. Champernowne C_b Pierce prefix [b-2, b(b-2), (b-1)^2] for b >= 8 (fails b=3,5,7)
        #    and Engel [b-1, b,...,b, a_{b-1} >= b+1] for b >= 3.
        integers = list(range(1, 60))
        for b in (3, 5, 7, 8, 9, 10):
            lo, hi = _concat_interval(integers, b, num_digits=60)
            p_terms = _oracle_certify_interval("pierce", lo, hi, max_terms=5)
            p_exp = (b - 2, b * (b - 2), (b - 1) ** 2)
            if b >= 8:
                self.assertEqual(p_terms[:3], p_exp)
            else:
                self.assertNotEqual(p_terms[:3], p_exp)
            e_terms = _oracle_certify_interval("engel", lo, hi, max_terms=b + 1)
            self.assertEqual(e_terms[0], b - 1)
            for j in range(1, b - 2):
                self.assertEqual(e_terms[j], b)
            self.assertGreaterEqual(e_terms[b - 2], b + 1)

    def test_luroth_sharp_thresholds_sigma_plus_one(self) -> None:
        # 1. First-digit threshold a_0(F_b^(k)) = b - k iff b >= k^3 + k - 1 (k >= 2).
        for k in (2, 3, 4, 5, 6):
            u = _order2_seq(k, 1, count=16)
            b_sharp = k**3 + k - 1
            for b, should_pass in ((b_sharp - 1, False), (b_sharp, True)):
                lo, hi = _concat_interval(u, b, num_digits=16)
                terms = _oracle_certify_interval("luroth", lo, hi, max_terms=4)
                self.assertGreaterEqual(len(terms), 1)
                if should_pass:
                    self.assertEqual(terms[0], b - k, f"sigma=+1 a0 failed at k={k}, b={b}")
                else:
                    self.assertEqual(terms[0], b - k + 1, f"sigma=+1 a0 unexpected at k={k}, b={b}")

        # 2. Two-digit threshold (a_0, a_1)(F_b^(k)) = (b - k, b + 2) iff b >= u_5^(k) + 1 (k >= 1).
        for k in (1, 2, 3, 4, 5):
            u = _order2_seq(k, 1, count=16)
            u5 = u[4]
            b_sharp = u5 + 1
            for b, should_pass in ((u5, False), (b_sharp, True)):
                lo, hi = _concat_interval(u, b, num_digits=18)
                terms = _oracle_certify_interval("luroth", lo, hi, max_terms=8)
                self.assertGreaterEqual(len(terms), 3)
                if should_pass:
                    self.assertEqual(terms[:2], (b - k, b + 2), f"sigma=+1 a0,a1 failed at k={k}, b={b}")
                    if k >= 2:
                        self.assertEqual(terms[2], 2, f"sigma=+1 2-run failed at k={k}, b={b}")
                else:
                    self.assertEqual(terms[:2], (b - k, b + 3), f"sigma=+1 pre-threshold unexpected at k={k}, b={b}")

        # For k = 1, 2-run starts sharply at b = 7 (b = 6 gives [5, 8, 3]).
        fib = _order2_seq(1, 1, count=16)
        lo6, hi6 = _concat_interval(fib, 6, num_digits=18)
        self.assertEqual(_oracle_certify_interval("luroth", lo6, hi6, max_terms=4)[:3], (5, 8, 3))
        lo7, hi7 = _concat_interval(fib, 7, num_digits=18)
        self.assertEqual(_oracle_certify_interval("luroth", lo7, hi7, max_terms=4)[:3], (6, 9, 2))

        # 3. Exact Luroth 2-run length formula M = floor(log2(1 / (k(b+2)/D + D2*delta))).
        for k, b in ((1, 16), (2, 71), (3, 361), (4, 1293)):
            u = _order2_seq(k, 1, count=20)
            lo, hi = _concat_interval(u, b, num_digits=24)
            terms = _oracle_certify_interval("luroth", lo, hi, max_terms=20)
            den = b * b - k * b - 1
            r = Fraction(b, den)
            d2 = (b - k) * (b - k - 1) * (b + 2) * (b + 1)
            eps_lo = Fraction(k * (b + 2), den) + d2 * (r - hi)
            eps_hi = Fraction(k * (b + 2), den) + d2 * (r - lo)
            m_lo = math.floor(-math.log2(float(eps_hi)))
            m_hi = math.floor(-math.log2(float(eps_lo)))
            self.assertEqual(m_lo, m_hi)
            obs_m = 0
            for val in terms[2:]:
                if val == 2:
                    obs_m += 1
                else:
                    break
            self.assertEqual(obs_m, m_lo)
            self.assertGreaterEqual(obs_m, 3)

    def test_luroth_sharp_thresholds_sigma_minus_one(self) -> None:
        # 1. First-digit threshold a_0(T_b^(k)) = b - k + 1 iff b >= k^2 - k - 1 (k >= 3).
        for k in (4, 5, 6, 7, 8):
            u = _order2_seq(k, -1, count=16)
            b_sharp = k * k - k - 1
            for b, should_pass in ((b_sharp - 1, False), (b_sharp, True)):
                lo, hi = _concat_interval(u, b, num_digits=16)
                terms = _oracle_certify_interval("luroth", lo, hi, max_terms=4)
                if should_pass:
                    self.assertEqual(terms[0], b - k + 1, f"sigma=-1 a0 failed at k={k}, b={b}")
                else:
                    self.assertEqual(terms[0], b - k + 2, f"sigma=-1 a0 unexpected at k={k}, b={b}")

        # 2. Two-digit threshold (a_0, a_1)(T_b^(k)) = (b - k + 1, 2) iff b >= k^2 (k >= 3).
        for k in (3, 4, 5, 6, 7):
            u = _order2_seq(k, -1, count=16)
            b_sharp = k * k
            for b, should_pass in ((b_sharp - 1, False), (b_sharp, True)):
                lo, hi = _concat_interval(u, b, num_digits=18)
                terms = _oracle_certify_interval("luroth", lo, hi, max_terms=8)
                if should_pass:
                    self.assertEqual(terms[:2], (b - k + 1, 2), f"sigma=-1 a0,a1 failed at k={k}, b={b}")
                    if k >= 4:
                        self.assertEqual(terms[:3], (b - k + 1, 2, 2), f"sigma=-1 M>=2 failed at k={k}, b={b}")
                else:
                    self.assertEqual(terms[:2], (b - k + 1, k + 2), f"sigma=-1 pre-threshold unexpected at k={k}, b={b}")

        # For k = 3, M >= 2 starts sharply at b = 11 (b = 10 gives [8, 2, 3]).
        cheb3 = _order2_seq(3, -1, count=16)
        lo10, hi10 = _concat_interval(cheb3, 10, num_digits=18)
        self.assertEqual(_oracle_certify_interval("luroth", lo10, hi10, max_terms=4)[:3], (8, 2, 3))
        lo11, hi11 = _concat_interval(cheb3, 11, num_digits=18)
        self.assertEqual(_oracle_certify_interval("luroth", lo11, hi11, max_terms=4)[:3], (9, 2, 2))

        # 3. Exact Luroth 2-run length formula M = floor(log2(1 / ((b-k+1)/D + D1*delta))).
        for k, b in ((2, 16), (3, 42), (4, 112), (5, 230)):
            u = _order2_seq(k, -1, count=20)
            lo, hi = _concat_interval(u, b, num_digits=24)
            terms = _oracle_certify_interval("luroth", lo, hi, max_terms=20)
            den = b * b - k * b + 1
            r = Fraction(b, den)
            d1 = (b - k + 1) * (b - k)
            eps_lo = Fraction(b - k + 1, den) + d1 * (r - hi)
            eps_hi = Fraction(b - k + 1, den) + d1 * (r - lo)
            m_lo = math.floor(-math.log2(float(eps_hi)))
            m_hi = math.floor(-math.log2(float(eps_lo)))
            self.assertEqual(m_lo, m_hi)
            obs_m = 0
            for val in terms[1:]:
                if val == 2:
                    obs_m += 1
                else:
                    break
            self.assertEqual(obs_m, m_lo)
            self.assertGreaterEqual(obs_m, 3)

    def test_order2_proof_algebraic_bounds(self) -> None:
        # 1. Part 1 (sigma=+1) L=4 and L=5 explicit bounding polynomials.
        for k in range(1, 7):
            u4 = k**3 + 2 * k
            u5 = k**4 + 3 * k**2 + 1
            if k >= 2:
                for b in range(k**3 + k - 1, u4 + 1):
                    lhs = (b - k) * (b - k - 1) * (b + 2) * (b - 1)
                    self.assertGreater(lhs, b**2 * (b - 2 * k - 1))
            for b in range(u4 + 1, u5 + 1):
                cubic = (
                    b**3
                    + (k**2 - k - 3) * b**2
                    + (k**2 + 5 * k + 2) * b
                    - 2 * k * (k + 1)
                )
                self.assertEqual(
                    cubic,
                    (b - k) * (b - k - 1) * (b + 2) * (b - 1) - b**3 * (b - 2 * k - 1),
                )
                self.assertGreater(cubic, 0)

        # 2. Part 2 (sigma=-1) L=4 at b=k^2 exact factorization and shifted k=3+t expansion.
        for t in range(0, 10):
            k = 3 + t
            b = k * k
            u3 = k**2 - 1
            u4 = k**3 - 2 * k
            diff = (b**2 - (k + 2) * b + 2 * k - 1) * b**3 - 2 * (b - k + 1) * (b - k) * (u4 * b - u3)
            f1 = k**4 - k**3 + 1
            f2 = k**5 - 2 * k**4 + 2 * k**2 - 4 * k + 2
            self.assertEqual(diff, k * f1 * f2)
            self.assertEqual(f1, t**4 + 11 * t**3 + 45 * t**2 + 81 * t + 55)
            self.assertEqual(f2, t**5 + 13 * t**4 + 66 * t**3 + 164 * t**2 + 197 * t + 89)
            self.assertGreater(diff, 0)


if __name__ == "__main__":
    unittest.main()
