#!/usr/bin/env python3
"""Exact verifier for Paper 22:
Prime-Purity Windows in Bounded-Precision Base-b Irreducibles: Fermat-Prime
Frontiers, Macroscopic Phase Transitions, Prime-Base Collapse, and r-Ary Shattering.
Runs cleanly with identical output on stdlib, gmpy2, and rust backends.
"""
from __future__ import annotations

import bisect
import math
import time
from fractions import Fraction
from functools import lru_cache
from heapq import heappop, heappush

import ceexp
from ceexp import _backend, primes_up_to
from ceexp.generators.rings import (
    decimal_cross_level_uncovered,
    decimal_level_irreducibles,
)

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")


def distinct_prime_factors(n: int) -> list[int]:
    res: list[int] = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            res.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        res.append(n)
    return res


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def proper_divisors(n: int) -> list[int]:
    divs = [1]
    x = n
    d = 2
    while d * d <= x:
        if x % d == 0:
            e = 0
            while x % d == 0:
                e += 1
                x //= d
            nxt: list[int] = []
            pe = 1
            for _ in range(e + 1):
                for v in divs:
                    nxt.append(v * pe)
                pe *= d
            divs = nxt
        d += 1
    if x > 1:
        divs = divs + [v * x for v in divs]
    return [v for v in divs if 1 < v < n]


def divisors_of_bk(b: int, k: int) -> list[int]:
    pf: dict[int, int] = {}
    x = b
    d = 2
    while d * d <= x:
        while x % d == 0:
            pf[d] = pf.get(d, 0) + k
            x //= d
        d += 1
    if x > 1:
        pf[x] = pf.get(x, 0) + k
    divs = [1]
    for p, e in pf.items():
        nxt: list[int] = []
        pe = 1
        for _ in range(e + 1):
            for v in divs:
                nxt.append(v * pe)
            pe *= p
        divs = nxt
    divs.sort()
    return divs


def in_dk_coprime_via_thm21(m: int, b_pow_k: int, s_k: list[int]) -> bool:
    for t in proper_divisors(m):
        u = s_k[bisect.bisect_right(s_k, t)]
        if u * (m // t) < b_pow_k:
            return False
    return True


def next_prime_coprime(x: int, ps: list[int]) -> int:
    n = x + 1
    while True:
        if is_prime(n) and all(n % p != 0 for p in ps):
            return n
        n += 1


def next_prime_gt(x: int) -> int:
    n = x + 1
    if n <= 2:
        return 2
    if n % 2 == 0:
        n += 1
    while not is_prime(n):
        n += 2
    return n


def certify_theta_star(b: int) -> tuple[Fraction, tuple[int, int], int]:
    """Unconditional finite-box certificate of theta*(b) (Proposition 4.3)."""
    ps = distinct_prime_factors(b)
    assert len(ps) >= 2
    heap = [1]
    seen = {1}
    smooth: list[int] = []
    while len(smooth) < 20_000:
        u = heappop(heap)
        smooth.append(u)
        for p in ps:
            v = u * p
            if v not in seen:
                seen.add(v)
                heappush(heap, v)

    best = Fraction(1, 1)
    best_pair = (0, 0)
    for i in range(len(smooth) - 1):
        u0, u1 = smooth[i], smooth[i + 1]
        if Fraction(u0, u1) >= best:
            continue
        p = next_prime_coprime(u0, ps)
        if p < u1:
            ratio = Fraction(p, u1)
            if ratio < best:
                best = ratio
                best_pair = (p, u1)

    inv_best = Fraction(1, 1) / best
    max_exp: dict[int, int] = {}
    for pi in ps:
        found_c: int | None = None
        for c in range(1, 400):
            lo = pi**c
            idx = bisect.bisect_right(smooth, lo)
            if idx < len(smooth) and smooth[idx] * inv_best.denominator < lo * inv_best.numerator:
                found_c = c
                break
        assert found_c is not None, f"Failed to bound exponent for b={b}, p={pi}"
        max_exp[pi] = found_c - 1

    box_vals = [1]
    for p in ps:
        nxt: list[int] = []
        pe = 1
        for _ in range(max_exp[p] + 1):
            for v in box_vals:
                nxt.append(v * pe)
            pe *= p
        box_vals = nxt

    for u in box_vals:
        if u < smooth[-1]:
            u1 = smooth[bisect.bisect_right(smooth, u)]
            if Fraction(u, u1) < best:
                p = next_prime_coprime(u, ps)
                if p < u1:
                    assert Fraction(p, u1) >= best, f"Found smaller ratio at b={b}, u={u}"
        else:
            killed = False
            for idx in range(len(smooth) - 1):
                d_val = smooth[idx]
                if d_val > u:
                    break
                if u % d_val == 0 and smooth[idx + 1] * inv_best.denominator < d_val * inv_best.numerator:
                    killed = True
                    break
            assert killed, f"Uncertified box element u={u} for b={b}"

    return best, best_pair, len(box_vals)


def compute_dk_r(b: int, k: int, r: int) -> set[int]:
    bound = b**k
    if r == 2:
        return set(decimal_level_irreducibles(k, base=b))
    if r == 3:
        b2 = bound * bound
        red = bytearray(bound)
        for a1 in range(1, bound):
            for a2 in range(a1, bound):
                p12 = a1 * a2
                step = b2 // math.gcd(p12, b2)
                if step >= bound:
                    continue
                for a3 in range(step, bound, step):
                    m = (p12 * a3) // b2
                    if 1 <= m < bound:
                        red[m] = 1
        return {m for m in range(1, bound) if not red[m]}
    if r == 4:
        b3 = bound**3
        red = bytearray(bound)
        for a1 in range(1, bound):
            for a2 in range(a1, bound):
                p12 = a1 * a2
                for a3 in range(a2, bound):
                    p123 = p12 * a3
                    step = b3 // math.gcd(p123, b3)
                    if step >= bound:
                        continue
                    for a4 in range(step, bound, step):
                        m = (p123 * a4) // b3
                        if 1 <= m < bound:
                            red[m] = 1
        return {m for m in range(1, bound) if not red[m]}
    raise ValueError(f"Unsupported arity r={r}")


def is_r_reducible(B: int, m: int, r: int) -> bool:
    """Return True iff m not in D_1^(B, r), i.e. prod_{j=1}^r a_j = m * B^(r-1) with 1 <= a_j < B."""
    assert 1 <= m < B and r >= 2
    divs = [1, *proper_divisors(m * (B ** (r - 1))), m * (B ** (r - 1))]

    @lru_cache(None)
    def go(x: int, rem: int, lo: int) -> bool:
        if rem == 1:
            return lo <= x < B
        return any(go(x // d, rem - 1, d) for d in divs if x % d == 0 and lo <= d < B and d**rem <= x)

    return go(m * (B ** (r - 1)), r, m + 1)


def main() -> None:
    t0 = time.perf_counter()
    print(f"Paper 22 verifier | ceexp {ceexp.__version__} | backend={_backend.current_backend()}")

    # 0. Remark 1.2: Semantic separation of D_k^(b,x) from ring irreducibility in Z[1/b]
    assert math.gcd(25, 32) == 1 and 25 == 5 * 5
    assert not any((25 * 32) % a == 0 for a in range(26, 32))
    assert 25 in decimal_level_irreducibles(5, base=2)
    f1, f2 = Fraction(5, 4), Fraction(5, 8)
    assert f1 * f2 == Fraction(25, 32) and f1 > 1
    assert f1.numerator == 5 and f2.numerator == 5
    assert (f1.denominator & (f1.denominator - 1)) == 0
    assert (f2.denominator & (f2.denominator - 1)) == 0
    assert math.gcd(1, 2) == 1 and not any((1 * 2) % a == 0 for a in range(2, 2))
    assert 1 in decimal_level_irreducibles(1, base=2)
    assert Fraction(1, 2).numerator == 1 and Fraction(1, 2).denominator == 2
    print("  [OK] Remark 1.2 semantic separation (25/32 = (5/4)(5/8), unit 1/2 in Z[1/2]) verified")

    # 1. Theorem 2.1: Exact b-smooth divisor characterization across 9 bases
    thm21_cases = [
        (2, 10), (3, 6), (4, 5), (5, 4), (6, 4),
        (10, 3), (12, 3), (15, 2), (30, 2),
    ]
    for b, k in thm21_cases:
        bound = b**k
        p1 = distinct_prime_factors(b)[0]
        s_k = divisors_of_bk(b, k)
        irred_cop = {m for m in decimal_level_irreducibles(k, base=b) if math.gcd(m, b) == 1}
        pred_cop = {
            m for m in range(bound // p1 + 1, bound)
            if math.gcd(m, b) == 1 and in_dk_coprime_via_thm21(m, bound, s_k)
        }
        assert irred_cop == pred_cop, f"Theorem 2.1 mismatch for b={b}, k={k}"
    print("  [OK] Theorem 2.1 b-smooth divisor characterization verified across 9 bases (0 mismatches)")

    # 2. Theorem 3.1 & Table 1: Prime-power windows, Fermat-prime frontiers (k=3..20), and odd prime sharpness
    expected_mimp2 = {
        3: 8, 4: 15, 5: 25, 6: 51, 7: 85, 8: 185, 9: 289, 10: 629, 11: 1139,
        12: 2227, 13: 4369, 14: 8777, 15: 17161, 16: 33667, 17: 66049,
        18: 133897, 19: 264967, 20: 527621,
    }
    for k, exp_m in expected_mimp2.items():
        bound = 2**k
        s_k = [1 << j for j in range(k + 1)]
        lb = (2 ** ((k - 1) // 2) + 1) * (2 ** (k // 2) + 1)
        scan_hi = bound if k == 3 else exp_m + 1
        composites = [
            m for m in range(2 ** (k - 1) + 1, scan_hi, 2)
            if (not is_prime(m)) and in_dk_coprime_via_thm21(m, bound, s_k)
        ]
        # Universal lower bound on every composite survivor (vacuously true when empty at k=3;
        # for k>=4, no composite survives below exp_m so min composite survivor is exp_m >= lb)
        assert all(m >= lb for m in composites)
        m_imp = min(composites) if composites else bound
        assert m_imp == exp_m >= min(bound, lb), f"k={k}: got {m_imp}, expected {exp_m}"
        if k == 3:
            assert composites == [] and m_imp == 8 < 9 == lb
        else:
            assert composites == [exp_m] and lb < bound
        # Check Fermat-prime characterization for 2^(k-1)+1 and 2^(k-1)+3
        for delta in (1, 3):
            cand = 2 ** (k - 1) + delta
            assert in_dk_coprime_via_thm21(cand, bound, s_k) == is_prime(cand)
        if k % 2 == 1 and k >= 5:
            r = (k - 1) // 2
            assert (m_imp == (2**r + 1) ** 2) == is_prime(2**r + 1)
    # Cross-check directly against decimal_level_irreducibles for k=3..12 and equivalent prime power (8, 1)
    for k in range(3, 13):
        irred = decimal_level_irreducibles(k, base=2)
        comps = [m for m in irred if m % 2 == 1 and not is_prime(m)]
        m_imp_ce = min(comps) if comps else 2**k
        assert m_imp_ce == expected_mimp2[k]
    d1_8_cop = {m for m in decimal_level_irreducibles(1, base=8) if math.gcd(m, 8) == 1}
    d3_2_cop = {m for m in decimal_level_irreducibles(3, base=2) if math.gcd(m, 2) == 1}
    assert d1_8_cop == d3_2_cop == {5, 7}
    # Odd prime-power sharpened lower bound, coprimality exclusions & exact equality hits (Remark 3.2)
    assert 2 * (3**3) == 54 and 54 % 3 == 0 and min(54, 55) == 54 and min(56, 55) == 55
    assert 2 * (3**2) == 18 and 18 % 3 == 0 and min(18, 25) == 18 and min(20, 25) == 20
    odd_checks = [
        (3, 3, 20), (3, 4, 55), (3, 5, 121), (3, 6, 319), (3, 7, 841),
        (5, 3, 49), (5, 4, 203), (7, 3, 106),
    ]
    for p, K, exp_m in odd_checks:
        bound = p**K
        s_k = [p**j for j in range(K + 1)]
        lb = (p ** ((K - 1) // 2) + 1) * (p ** (K // 2) + 1)
        lb_odd_raw = (p ** ((K - 1) // 2) + 2) * (p ** (K // 2) + 2)
        lb_odd = min(2 * p ** (K - 1) + 2, lb_odd_raw)
        assert lb < bound and 2 * p ** (K - 1) + 2 < bound
        composites = [
            m for m in range(p ** (K - 1) + 1, exp_m + 1)
            if m % p != 0 and (not is_prime(m)) and in_dk_coprime_via_thm21(m, bound, s_k)
        ]
        assert composites == [exp_m] and all(m >= lb and m >= lb_odd for m in composites)
        m_imp = min(composites) if composites else bound
        assert m_imp == exp_m >= min(bound, lb) and m_imp >= lb_odd, f"p={p}, K={K}: got {m_imp}, expected {exp_m}"
    # Equivalent prime powers (27, 1) == (3, 3) and (9, 2) == (3, 4)
    for b_eq, k_eq, p_eq, exp_eq in ((27, 1, 3, 20), (9, 2, 3, 55)):
        comps_eq = [
            m for m in decimal_level_irreducibles(k_eq, base=b_eq)
            if m % p_eq != 0 and not is_prime(m)
        ]
        assert min(comps_eq) == exp_eq
    # Direct brute-force interior-divisor checks on the 7 boundary-control bases (k = 1)
    boundary_bases = (8, 27, 81, 125, 243, 729, 2187)
    boundary_expected = [8, 20, 55, 49, 121, 319, 841]
    boundary_recovered = []
    for B in boundary_bases:
        p1 = distinct_prime_factors(B)[0]
        found_m = B
        for m in range(B // p1 + 1, B):
            if math.gcd(m, B) == 1 and not is_prime(m):
                mB = m * B
                if not any(mB % a == 0 for a in range(m + 1, B)):
                    found_m = m
                    break
        boundary_recovered.append(found_m)
    assert boundary_recovered == boundary_expected, (
        f"Boundary control mismatch: {boundary_recovered} != {boundary_expected}"
    )
    print("  [OK] Theorem 3.1 & Table 1 (base-2 k=3..20 incl. (2,3)/(8,1), odd (3,4) 54 vs 55, 7 brute-force B) verified")

    # 3. Theorem 4.2, Proposition 4.3, Corollary 4.4 & Table 2: 15 certified bases through P_7# = 510510
    expected_theta = [
        (6, Fraction(37, 48), (37, 48), 9),
        (10, Fraction(11, 16), (11, 16), 4),
        (14, Fraction(17, 28), (17, 28), 5),
        (15, Fraction(137, 225), (137, 225), 8),
        (21, Fraction(11, 21), (11, 21), 3),
        (30, Fraction(13, 15), (13, 15), 12),
        (35, Fraction(2, 5), (2, 5), 3),
        (42, Fraction(5, 6), (5, 6), 9),
        (70, Fraction(3, 4), (3, 4), 4),
        (105, Fraction(2, 3), (2, 3), 3),
        (210, Fraction(11, 12), (11, 12), 84),
        (254, Fraction(4099, 8128), (4099, 8128), 13),
        (2310, Fraction(37, 40), (37, 40), 120),
        (30030, Fraction(17, 18), (17, 18), 240),
        (510510, Fraction(37, 39), (37, 39), 480),
    ]
    for b, exp_th, exp_pair, exp_box in expected_theta:
        th, pair, bsz = certify_theta_star(b)
        p1 = distinct_prime_factors(b)[0]
        assert th == exp_th and pair == exp_pair and bsz == exp_box, (
            f"b={b}: got {(th, pair, bsz)} vs {(exp_th, exp_pair, exp_box)}"
        )
        assert Fraction(1, p1) < th < 1
    # Verify radical invariance on non-squarefree multiples
    for b1, b2 in ((6, 12), (6, 18), (10, 20), (30, 60), (254, 508)):
        assert certify_theta_star(b1)[0] == certify_theta_star(b2)[0]
    # Verify Corollary 4.5 strict bound theta*(P_m#) > p_m / (p_m + 2)
    primorials = [
        (6, 3, Fraction(37, 48)),
        (30, 5, Fraction(13, 15)),
        (210, 7, Fraction(11, 12)),
        (2310, 11, Fraction(37, 40)),
        (30030, 13, Fraction(17, 18)),
        (510510, 17, Fraction(37, 39)),
    ]
    for _pm, last_p, th in primorials:
        assert th > Fraction(last_p, last_p + 2)
    # Corollary 4.4: Exact base-10 onset k_0(10) = 6 (failures at k=3,4,5 and exact hit 687511 at k=6)
    for k, exp_imp in ((3, 583), (4, 6731), (5, 63001)):
        irred = decimal_level_irreducibles(k, base=10)
        m_imp = next(m for m in irred if math.gcd(m, 10) == 1 and not is_prime(m))
        assert m_imp == exp_imp and Fraction(m_imp, 10**k) < Fraction(11, 16)
    # At k = 6, verify 687511 = 11 * 62501 via Theorem 2.1 and zero bad gaps in S_6(10)
    s6_10 = divisors_of_bk(10, 6)
    assert in_dk_coprime_via_thm21(687511, 10**6, s6_10)
    assert 687511 == 11 * 62501 and is_prime(62501)
    # Verify every coprime composite in (500000, 687500) fails Theorem 2.1 via smallest prime factor
    lim_p = math.isqrt(687500)
    for p in primes_up_to(lim_p):
        if math.gcd(p, 10) != 1:
            continue
        u = s6_10[bisect.bisect_right(s6_10, p)]
        assert Fraction(p, u) >= Fraction(11, 16)
    print("  [OK] Theorem 4.2, Prop. 4.3, Cor. 4.4-4.5 & Table 2 (15 bases through P_7# = 510510) verified")

    # 3b. Theorem 4.6 & Table 3: Base-10 lower strip (k=6 exhaustive, k=5 sharpness, k=6..15 formula)
    # and J_- = 2 quadratic-branch necessity witness B = 120393 = 3^3 * 7^3 * 13
    B10_6 = 10**6
    lo_6 = (11 * B10_6) // 16 + 1
    hi_6 = (3 * B10_6 + 3) // 4 - 1
    assert lo_6 == 687501 and hi_6 == 749999
    lim_6 = math.isqrt(hi_6)
    assert lo_6 > lim_6
    is_p_small = bytearray(b"\x01") * (lim_6 + 1)
    is_p_small[0] = 0
    is_p_small[1] = 0
    for d in range(2, math.isqrt(lim_6) + 1):
        if is_p_small[d]:
            is_p_small[d * d : lim_6 + 1 : d] = b"\x00" * len(range(d * d, lim_6 + 1, d))
    width_6 = hi_6 - lo_6 + 1
    is_p_seg = bytearray(b"\x01") * width_6
    for p in range(2, lim_6 + 1):
        if is_p_small[p]:
            start = max(p * p, ((lo_6 + p - 1) // p) * p)
            if start <= hi_6:
                is_p_seg[start - lo_6 : hi_6 - lo_6 + 1 : p] = b"\x00" * len(range(start, hi_6 + 1, p))
    killed_6 = bytearray(width_6)
    for t in range(2, lim_6 + 1):
        if t % 2 == 0 or t % 5 == 0:
            continue
        u = s6_10[bisect.bisect_right(s6_10, t)]
        upper = (B10_6 * t - 1) // u
        if upper >= lo_6:
            end = min(hi_6, upper)
            start = ((lo_6 + t - 1) // t) * t
            if start <= end:
                killed_6[start - lo_6 : end - lo_6 + 1 : t] = b"\x01" * len(range(start, end + 1, t))
    strip_survivors = [
        lo_6 + idx
        for idx in range(width_6)
        if (not is_p_seg[idx])
        and (not killed_6[idx])
        and (lo_6 + idx) % 2 != 0
        and (lo_6 + idx) % 5 != 0
        and in_dk_coprime_via_thm21(lo_6 + idx, B10_6, s6_10)
    ]
    expected_strip_6 = [
        11 * q
        for q in range(lo_6 // 11, hi_6 // 11 + 2)
        if lo_6 <= 11 * q <= hi_6 and is_prime(q)
    ]
    assert strip_survivors == expected_strip_6
    assert len(strip_survivors) == 512 and strip_survivors[0] == 687511 == 11 * 62501
    assert not any((687511 * B10_6) % a == 0 for a in range(687512, B10_6))
    # Sharpness at k = 5 and Dusart Proposition 6.8 threshold for k >= 7
    assert (10**5) % 16 == 0 and next_prime_gt(10**5 // 16) == 6257
    assert 63001 != 11 * 6257 and 11 * 6257 == 68827
    assert (10**7) // 16 == 625000 >= 396738
    assert math.exp(13) < 625000 and 1.0 + 1.0 / (25.0 * math.log(625000) ** 2) < 12.0 / 11.0
    # Formula values 11 * P_>(10^k / 16) for k = 6..15
    expected_b10_formula = [
        687511,
        6875077,
        68750099,
        687500011,
        6875000297,
        68750000231,
        687500000209,
        6875000000429,
        68750000000363,
        687500000000011,
    ]
    for k_idx, exp_val in enumerate(expected_b10_formula, start=6):
        Bk = 10**k_idx
        assert Bk % 16 == 0
        q_val = next_prime_gt(Bk // 16)
        assert is_prime(q_val) and 11 * q_val == exp_val
        assert 16 * q_val > Bk and 44 * q_val < 3 * Bk and math.gcd(11 * q_val, 10) == 1

    # Necessity of quadratic branch (J_- = 2): B = 120393 = 3^3 * 7^3 * 13 (k = 1)
    B_quad = 120393
    assert B_quad == (3**3) * (7**3) * 13
    th_q, pair_q, bsz_q = certify_theta_star(B_quad)
    assert th_q == Fraction(2, 3) and pair_q == (2, 3) and bsz_q == 4
    s1_quad = divisors_of_bk(B_quad, 1)
    assert s1_quad[bisect.bisect_right(s1_quad, 2)] == 3
    assert s1_quad[bisect.bisect_right(s1_quad, 4)] == 7 and Fraction(4, 7) < Fraction(2, 3)
    assert s1_quad[bisect.bisect_right(s1_quad, 8)] == 9 and Fraction(8, 9) > Fraction(2, 3)
    is_p_q = bytearray(b"\x01") * B_quad
    is_p_q[0] = 0
    is_p_q[1] = 0
    for d in range(2, math.isqrt(B_quad) + 1):
        if is_p_q[d]:
            is_p_q[d * d : B_quad : d] = b"\x00" * len(range(d * d, B_quad, d))
    killed_q = bytearray(B_quad)
    for m in range(2, B_quad // 3 + 1):
        killed_q[m] = 1
    for t in range(2, B_quad // 2 + 1):
        if math.gcd(t, B_quad) != 1:
            continue
        u = s1_quad[bisect.bisect_right(s1_quad, t)]
        r_max = min((B_quad - 1) // u, (B_quad - 1) // t)
        if r_max >= 2:
            end = r_max * t
            killed_q[2 * t : end + 1 : t] = b"\x01" * len(range(2 * t, end + 1, t))
    quad_survivors = [
        m for m in range(2, B_quad) if (not is_p_q[m]) and (not killed_q[m]) and math.gcd(m, B_quad) == 1
    ]
    assert quad_survivors[0] == 80284 == 4 * 20071
    assert is_prime(20071) and is_prime(40151)
    assert 80284 < 80302 == 2 * 40151
    assert math.gcd(80284, B_quad) == 1 and math.gcd(80302, B_quad) == 1
    assert next_prime_gt(B_quad // 6) == 20071 and next_prime_gt(B_quad // 3) == 40151
    assert is_prime(191) and s1_quad[bisect.bisect_right(s1_quad, 191)] == 273
    assert Fraction(191, 273) > Fraction(80284, B_quad)
    assert not any((80284 * B_quad) % a == 0 for a in range(80285, B_quad))
    assert not any((80302 * B_quad) % a == 0 for a in range(80303, B_quad))
    print("  [OK] Theorem 4.6 & Table 3 (base-10 k=6 strip 512/512, k=6..15 formula, B=120393 J_-=2) verified")

    # 4. Theorem 5.1: Prime-Base Collapse D_k^(b) = U_k^(b) iff b is prime
    for b in range(2, 14):
        k = 4 if b <= 4 else (3 if b <= 10 else 2)
        d_set = set(decimal_level_irreducibles(k, base=b))
        u_set = set(decimal_cross_level_uncovered(k, base=b))
        assert d_set <= u_set, f"D not subset of U for b={b}, k={k}"
        if is_prime(b):
            assert d_set == u_set, f"Prime collapse failed for b={b}, k={k}"
        else:
            p1 = distinct_prime_factors(b)[0]
            witness_primes = {
                q for q in primes_up_to(b**k // p1)
                if b ** (k - 1) < q < b**k // p1
            }
            assert witness_primes and witness_primes <= (u_set - d_set)
    # Minimal composite witness b = 4, k = 2
    assert set(decimal_cross_level_uncovered(2, base=4)) - set(decimal_level_irreducibles(2, base=4)) == {5, 7}
    print("  [OK] Theorem 5.1 Prime-Base Collapse D_k^(b) = U_k^(b) iff b prime verified (b=2..13)")

    # 5. Theorem 6.1 & Table 4: r-ary lower barrier dichotomy, nesting, and omega(b)=3 shattering
    # (a) Prime-power attainment & full nesting r=2,3,4
    for b, k in ((2, 5), (3, 3), (5, 2)):
        p = distinct_prime_factors(b)[0]
        d2 = compute_dk_r(b, k, 2)
        d3 = compute_dk_r(b, k, 3)
        assert d2 <= d3
        assert min(d3) == (b**k) // (p * p)
    d2_26 = compute_dk_r(2, 6, 2)
    d3_26 = compute_dk_r(2, 6, 3)
    d4_26 = compute_dk_r(2, 6, 4)
    assert d2_26 <= d3_26 <= d4_26 and min(d4_26) == 8
    d3_34 = compute_dk_r(3, 4, 3)
    d4_34 = compute_dk_r(3, 4, 4)
    assert d3_34 <= d4_34 and min(d4_34) == 3

    # (b) Composite pinning & omega(b) <= 2 all-arity nesting (r = 2, 3, 4, 5 across 2 <= B <= 12)
    omega2_expected = [
        (6, 1, 3, 4, 2),
        (6, 2, 12, 15, 19),
        (10, 2, 36, 59, 25),
        (12, 1, 5, 6, 6),
        (15, 2, 79, 135, 75),
    ]
    for b, k, exp_d2, exp_d3, exp_min3 in omega2_expected:
        d2 = compute_dk_r(b, k, 2)
        d3 = compute_dk_r(b, k, 3)
        assert len(d2) == exp_d2 and len(d3) == exp_d3 and min(d3) == exp_min3
        assert d2 <= d3
    pair_count = 0
    for B in range(2, 13):
        assert len(distinct_prime_factors(B)) <= 2
        sets_by_r = {r: compute_dk_r(B, 1, r) for r in (2, 3, 4)}
        for m in range(1, B):
            flags = [is_r_reducible(B, m, r) for r in (2, 3, 4, 5)]
            # D_1^(B, r) <= D_1^(B, r+1) iff reducibility flags are non-increasing
            assert flags == sorted(flags, reverse=True), f"Nesting failed for B={B}, m={m}: {flags}"
            for r_idx, r_val in enumerate((2, 3, 4)):
                assert (not flags[r_idx]) == (m in sets_by_r[r_val])
            pair_count += 1
    assert pair_count == 66
    print("  [OK] Theorem 6.1(2) all-arity nesting (2<=B<=12, r=2..5, 66 pairs / 198 implications) verified")

    # (c) Sharp omega(b) = 3 shattering witnesses
    d2_30_1 = compute_dk_r(30, 1, 2)
    d3_30_1 = compute_dk_r(30, 1, 3)
    assert len(d2_30_1) == 11 and len(d3_30_1) == 11
    assert sorted(d2_30_1 - d3_30_1) == [21]
    assert 25 * 27 * 28 == 21 * 30 * 30

    d2_30_2 = compute_dk_r(30, 2, 2)
    d3_30_2 = compute_dk_r(30, 2, 3)
    assert len(d2_30_2) == 187 and len(d3_30_2) == 237
    shatter_30_2 = [707, 721, 749, 763, 777, 847]
    assert sorted(d2_30_2 - d3_30_2) == shatter_30_2
    witnesses_30_2 = [
        (707, 808, 810, 875),
        (721, 810, 824, 875),
        (749, 810, 856, 875),
        (763, 810, 872, 875),
        (777, 810, 875, 888),
        (847, 875, 880, 891),
    ]
    for m, a1, a2, a3 in witnesses_30_2:
        assert 1 <= a1 <= a2 <= a3 < 900 and a1 * a2 * a3 == m * 900 * 900

    d2_105_1 = compute_dk_r(105, 1, 2)
    d3_105_1 = compute_dk_r(105, 1, 3)
    assert len(d2_105_1) == 40 and len(d3_105_1) == 48
    assert sorted(d2_105_1 - d3_105_1) == [88]
    assert 98 * 99 * 100 == 88 * 105 * 105
    print("  [OK] Theorem 6.1 & Table 4 (r-ary barrier dichotomy, nesting, b=30 & b=105 shattering) verified")

    # 6. Table 5 [emp] exact count & top-decile cross-checks via decimal_level_irreducibles
    table5_checks = [
        (2, 16, 16937, "35.0"),
        (3, 10, 18609, "29.4"),
        (6, 6, 7200, "48.4"),
        (10, 5, 17411, "45.2"),
        (30, 3, 3803, "49.2"),
    ]
    for b, k, exp_cnt, exp_top in table5_checks:
        bound = b**k
        irred = decimal_level_irreducibles(k, base=b)
        assert len(irred) == exp_cnt, f"Table 5 mismatch b={b}, k={k}: {len(irred)} != {exp_cnt}"
        top_pct = f"{100.0 * sum(1 for m in irred if 10 * m >= 9 * bound) / len(irred):.1f}"
        assert top_pct == exp_top, f"Table 5 top decile b={b}, k={k}: {top_pct} != {exp_top}"
    print("  [OK] Table 5 [emp] representative exact counts and top-decile shares verified via ceexp")

    print(f"ALL PAPER 22 CHECKS PASSED in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
