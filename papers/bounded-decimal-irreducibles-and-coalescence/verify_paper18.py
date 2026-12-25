#!/usr/bin/env python3
"""Exact verifier for Paper 18:
Bounded-Precision Decimal Irreducibles D_k^(b), Exact Semiprime Survival
Dichotomies, and Algebraic Coalescence of Copeland-Erdos Expansions.
Runs cleanly on stdlib, gmpy2, and rust backends.
"""
from __future__ import annotations

import math
import time
from fractions import Fraction

import ceexp
from ceexp import (
    _backend,
    certified_base_interval,
    certified_interval,
    continued_fraction,
    engel,
    luroth,
    pierce,
    primes_up_to,
)
from ceexp.constant import digits_in_base
from ceexp.generators.rings import decimal_level_irreducibles

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")


def smallest_prime_factor(n: int) -> int:
    if n % 2 == 0:
        return 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return d
        d += 2
    return n


def min_divisor_gt_r(r: int, b: int, k: int) -> int:
    primes: dict[int, int] = {}
    for base_val, mult in ((r, 1), (b, k)):
        x = base_val
        d = 2
        while d * d <= x:
            while x % d == 0:
                primes[d] = primes.get(d, 0) + mult
                x //= d
            d += 1
        if x > 1:
            primes[x] = primes.get(x, 0) + mult
    upper = r * smallest_prime_factor(b)
    divs = [1]
    for p, e in primes.items():
        new_divs = []
        pe = 1
        for _ in range(e + 1):
            for dv in divs:
                val = dv * pe
                if val <= upper:
                    new_divs.append(val)
            pe *= p
        divs = new_divs
    return min(u for u in divs if u > r)


def main() -> None:
    t0 = time.perf_counter()
    print(f"Paper 18 verifier | ceexp {ceexp.__version__} | backend={_backend.current_backend()}")

    # 1. Table 1: D_k^(10) for k = 1..5
    expected_10 = {1: 5, 2: 36, 3: 268, 4: 2105, 5: 17411}
    all_p = primes_up_to(200_000)
    for k, exp_cnt in expected_10.items():
        irred = decimal_level_irreducibles(k, base=10)
        assert len(irred) == exp_cnt, f"D_{k}^(10): {len(irred)} != {exp_cnt}"
        N = 10**k
        assert min(irred) >= N // 2
        irred_set = set(irred)
        for p in all_p:
            if N // 2 < p < N:
                assert p in irred_set
            if N / 4 < p < N / 2 and p > 10:
                assert (2 * p) in irred_set
    print("  [OK] D_1..D_5^(10) counts, barrier 1/2, 100% prime & 2q survival verified")

    # 2. Theorem 2.2: Exact pointwise p_1*q survival across drop & non-drop bases
    test_bases = [(6, 5), (10, 4), (12, 4), (15, 3), (18, 3), (21, 3), (30, 3), (35, 3)]
    for b, k in test_bases:
        N = b**k
        p1 = smallest_prime_factor(b)
        u_star = min_divisor_gt_r(p1, b, k)
        irred_set = set(decimal_level_irreducibles(k, base=b))
        for q in all_p:
            if q > b and (N / (p1 * p1)) < q < (N / p1):
                assert ((p1 * q) in irred_set) == (q > N / u_star), f"Mismatch b={b}, k={k}, q={q}"
    # General r*q for r = 2..15 in D_4^(10)
    irred_10_4 = set(decimal_level_irreducibles(4, base=10))
    for r in range(2, 16):
        u_star = min_divisor_gt_r(r, 10, 4)
        for q in all_p:
            if q > max(r, 10) and (10_000 / (2 * r)) < q < (10_000 / r):
                assert ((r * q) in irred_10_4) == (q > 10_000 / u_star)
    print("  [OK] Theorem 2.2 pointwise p_1*q and r*q survival dichotomy verified (0 exceptions)")

    # 3. Table 2: D_k^(2) counts up to k = 16
    expected_2 = {1: 1, 2: 2, 3: 4, 4: 7, 5: 14, 6: 25, 8: 90, 10: 327, 12: 1206, 14: 4502, 16: 16937}
    for k, exp_cnt in expected_2.items():
        irred = decimal_level_irreducibles(k, base=2)
        assert len(irred) == exp_cnt, f"D_{k}^(2): {len(irred)} != {exp_cnt}"
    print("  [OK] D_k^(2) counts verified through k = 16")

    # 4. Theorem 4.1: Barrier-1/2 Quadruple Resonance on D_2..D_5^(10)
    expected_res = {2: (94, 46), 3: (200, 99), 4: (1429, 713), 5: (2326, 1162)}
    for k, (exp_e2, exp_a3) in expected_res.items():
        irred = decimal_level_irreducibles(k, base=10)
        digs = "".join(str(x) for x in irred[:60])
        cf = list(certified_interval(continued_fraction, digs, max_terms=10))
        eng = list(certified_interval(engel, digs, max_terms=6))
        lur = list(certified_interval(luroth, digs, max_terms=6))
        prc = list(certified_interval(pierce, digs, max_terms=6))
        assert eng[1] == lur[1] == prc[2] + 1 == exp_e2
        assert cf[3] == exp_a3 == (exp_e2 - 2) // 2
    print("  [OK] Theorem 4.1 Barrier-1/2 quadruple resonance verified (k=2..5)")

    # 5. Theorem 5.1: Exact algebraic remainder identities over Q
    small_p = primes_up_to(5000)

    def track(A: Fraction, B: Fraction, terms: list[int], kind: str) -> tuple[Fraction, Fraction]:
        for t in terms:
            if kind == "engel":
                A, B = t * A - 1, t * B
            elif kind == "pierce":
                A, B = 1 - t * A, -t * B
            elif kind == "luroth":
                A, B = t * (t - 1) * (A - Fraction(1, t)), t * (t - 1) * B
        return A, B

    cases = [
        ("engel", 10, engel, 5, 3, Fraction(232, 1000), Fraction(1, 100), Fraction(-501), Fraction(1350)),
        ("engel", 16, engel, 2, 1, Fraction(2, 16), Fraction(1, 16), Fraction(-1), Fraction(5)),
        ("engel", 64, engel, 2, 1, Fraction(2, 64), Fraction(1, 64), Fraction(-1), Fraction(21)),
        ("pierce", 4, pierce, 5, 3, Fraction(1, 2), Fraction(1, 4), Fraction(351), Fraction(-420)),
        ("luroth", 6, luroth, 3, 2, Fraction(5, 12), Fraction(1, 36), Fraction(-3), Fraction(4)),
    ]
    for kind, b, fn, off_c, off_z, alpha, beta, exp_A, exp_B in cases:
        dc = [d for p in small_p[:120] for d in digits_in_base(p, b)]
        dz = [d for p in small_p[:120] if b % p != 0 for d in digits_in_base(p, b)]
        tc = list(certified_base_interval(fn, dc, base=b, max_terms=off_c + 12))
        tz = list(certified_base_interval(fn, dz, base=b, max_terms=off_z + 12))
        assert tc[off_c : off_c + 10] == tz[off_z : off_z + 10]
        Ac, Bc = track(alpha, beta, tc[:off_c], kind)
        Az, Bz = track(Fraction(0), Fraction(1), tz[:off_z], kind)
        assert (Ac, Bc) == (Az, Bz) == (exp_A, exp_B), f"Failed {kind} b={b}: {(Ac, Bc)} vs {(Az, Bz)}"
    print("  [OK] Theorem 5.1 exact infinite algebraic coalescence identities verified")

    # 6. Proposition 5.2: Pseudo-coalescence (b=2818), zero-match (10*4^j), gcd(b,35) & Delta deficit law
    dc = [d for p in small_p[:350] for d in digits_in_base(p, 2818)]
    dz = [d for p in small_p[:350] if 2818 % p != 0 for d in digits_in_base(p, 2818)]
    tc = list(certified_base_interval(engel, dc, base=2818, max_terms=70))
    tz = list(certified_base_interval(engel, dz, base=2818, max_terms=70))
    assert tc[2:60] == tz[1:59]
    assert tc[60] == 21192366276388572416284 and tz[59] == 21192366076587959144814
    for j in range(1, 5):
        bj = 10 * (4**j)
        dc_j = [d for p in small_p[:12] for d in digits_in_base(p, bj)]
        dz_j = [d for p in small_p[:12] if bj % p != 0 for d in digits_in_base(p, bj)]
        ec_j = list(certified_base_interval(engel, dc_j, base=bj, max_terms=4))
        ez_j = list(certified_base_interval(engel, dz_j, base=bj, max_terms=3))
        assert ec_j[2] == (3 * bj) // 2 - 1 and ez_j[1] == (3 * bj) // 4
    # Regressions for e_1(Z_b) = m - floor((s-3)/9) (385 | b failures) and gcd(b, 35) = 1 criterion
    for b_reg, exp_delta in ((70, 0), (1540, 1), (3850, 1), (3_233_230, 2), (2_156_564_410, 3)):
        m_reg = (b_reg - 1) // 3
        cop_p = [p for p in small_p if b_reg % p != 0][:4]
        s_reg = cop_p[1]
        assert (s_reg - 3) // 9 == exp_delta
        ez_reg = list(certified_base_interval(engel, cop_p, base=b_reg, max_terms=3))
        assert ez_reg[0] == m_reg - exp_delta
        if exp_delta == 0:
            ec_reg = list(certified_base_interval(engel, small_p[:5], base=b_reg, max_terms=4))
            assert ec_reg[2] == (3 * b_reg) // 2 - 1
            assert (ec_reg[2] == ez_reg[1]) == (math.gcd(b_reg, 35) == 1)
    # Check gcd(b, 35) = 1 match on b = 22 (q = 11) vs 7 | b mismatch on b = 28 (q = 7)
    for b_chk, expect_eq in ((22, True), (28, False), (70, False), (2818, True)):
        ec_c = list(certified_base_interval(engel, small_p[:6], base=b_chk, max_terms=4))
        ez_c = list(certified_base_interval(engel, [p for p in small_p if b_chk % p != 0][:6], base=b_chk, max_terms=3))
        assert (ec_c[2] == ez_c[1]) is expect_eq
    print("  [OK] Proposition 5.2 b=2818, b=10*4^j, Delta=floor((s-3)/9) (1540/3233230/2156564410) & gcd(b,35) verified")

    # 7. Lemma 2.4 & Theorem 2.5: Sharp [1/2, 5/8) Ultra-Cold Barrier of D_k^(10)
    p_set = set(all_p)
    for k, exp_first, exp_cold in ((4, 6250, 221), (5, 62515, 1748)):
        N = 10**k
        irred = decimal_level_irreducibles(k, base=10)
        band = [m for m in irred if N // 2 < m < (5 * N) // 8]
        assert len(band) == exp_cold, f"D_{k}^(10) band count {len(band)} != {exp_cold}"
        for m in band:
            is_p = m in p_set
            is_2p = (m % 2 == 0) and ((m // 2) in p_set)
            assert is_p or is_2p, f"Non-(p or 2p) in [1/2,5/8) band: {m}"
            f2 = pow(2, m, m)
            assert f2 == (2 if is_p else 4)
            assert f2 / m < 8.0 / N
        first_non = next(m for m in irred if m not in p_set and not (m % 2 == 0 and (m // 2) in p_set))
        assert first_non == exp_first
    print("  [OK] Theorem 2.5 [1/2, 5/8) Ultra-Cold Barrier & pointwise N_2 < 8/10^k verified (k=4,5)")

    print(f"ALL PAPER 18 CHECKS PASSED in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
