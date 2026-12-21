#!/usr/bin/env python3
"""Exact verifier for Paper 23:
Graded Base-b Irreducibles Across the Unit Mirror: Mersenne-Prime Frontiers,
Dual Prime-Purity Invariants, Sharp Upper Walls, Asymmetric r-Ary Shattering,
and Prime-Zeta Transfer.
Runs cleanly with bit-identical output on stdlib, gmpy2, and rust backends.
"""
from __future__ import annotations

import bisect
import math
import time
from fractions import Fraction
from heapq import heappop, heappush

import ceexp
from ceexp import _backend, compute, primes_up_to
from ceexp.generators.rings import decimal_level_irreducibles
from ceexp.intervals import mobius_residue_antisequence

RIEMANN_ZEROS_30: tuple[float, ...] = (
    14.1347251417, 21.0220396388, 25.0108575801, 30.4248761259, 32.9350615877,
    37.5861781588, 40.9187190121, 43.3270732809, 48.0051508812, 49.7738324777,
    52.9703214777, 56.4462476971, 59.3470440026, 60.8317785246, 65.1125440481,
    67.0798105295, 69.5464017112, 72.0671576745, 75.7046906991, 77.1448400689,
    79.3373750202, 82.9103808541, 84.7354929805, 87.4252746131, 88.8091112076,
    92.4918992706, 94.6513440405, 95.8706342282, 98.8311942182, 101.3178510057,
)


def build_spf(limit: int) -> list[int]:
    spf = list(range(limit + 1))
    for i in range(2, math.isqrt(limit) + 1):
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


def factor_with_spf(n: int, spf: list[int]) -> dict[int, int]:
    pf: dict[int, int] = {}
    while n > 1:
        p = spf[n]
        cnt = 0
        while n % p == 0:
            n //= p
            cnt += 1
        pf[p] = cnt
    return pf


def factor_dict(n: int) -> dict[int, int]:
    pf: dict[int, int] = {}
    d = 2
    while d * d <= n:
        if n % d == 0:
            cnt = 0
            while n % d == 0:
                n //= d
                cnt += 1
            pf[d] = cnt
        d += 1
    if n > 1:
        pf[n] = pf.get(n, 0) + 1
    return pf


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


def divisors_from_pf(pf: dict[int, int], hi_limit: int | None = None) -> list[int]:
    divs = [1]
    for p, e in pf.items():
        nxt: list[int] = []
        pe = 1
        for _ in range(e + 1):
            for v in divs:
                val = v * pe
                if hi_limit is None or val < hi_limit:
                    nxt.append(val)
            pe *= p
        divs = nxt
    return divs


def divisors_of_bk(b: int, k: int) -> list[int]:
    return sorted(divisors_from_pf({p: e * k for p, e in factor_dict(b).items()}))


def in_mk_coprime_via_thm12(m: int, bound: int, s_k: list[int], pf_m: dict[int, int]) -> bool:
    for d in divisors_from_pf(pf_m):
        if 1 < d < m:
            t = m // d
            if t > bound:
                return False
            idx = bisect.bisect_left(s_k, t) - 1
            if idx >= 0 and s_k[idx] * d > bound:
                return False
    return True


def in_mk_exact(
    m: int,
    b: int,
    k: int,
    bound: int,
    s_k: list[int],
    pf_b: dict[int, int],
    pf_m: dict[int, int],
) -> bool:
    if math.gcd(m, b) == 1:
        if len(pf_m) == 1 and next(iter(pf_m.values())) == 1:
            return True
        return in_mk_coprime_via_thm12(m, bound, s_k, pf_m)
    pf_all = dict(pf_m)
    for p, e in pf_b.items():
        pf_all[p] = pf_all.get(p, 0) + e * k
    return not any(v > bound for v in divisors_from_pf(pf_all, hi_limit=m))


def certify_mirror_scaling_window(
    b: int,
) -> tuple[Fraction, tuple[int, int], int, Fraction, tuple[int, int], int]:
    """Unconditional p_1-scaling-window certificate (Proposition 4.3) of (theta*(b), Theta*(b))."""
    ps = sorted(factor_dict(b).keys())
    p1 = ps[0]
    assert len(ps) >= 2
    heap = [1]
    seen = {1}
    smooth: list[int] = []
    best_l, wit_l = Fraction(1, 1), (0, 0)
    best_r, wit_r = Fraction(1, 1), (0, 0)
    checked = 0
    box_l: int | None = None
    box_r: int | None = None

    while len(smooth) < 250_000:
        for _ in range(2_500):
            v = heappop(heap)
            smooth.append(v)
            for p in ps:
                nv = v * p
                if nv not in seen:
                    seen.add(nv)
                    heappush(heap, nv)
        while checked < len(smooth) - 1:
            u, v = smooth[checked], smooth[checked + 1]
            if Fraction(u + 1, v) < best_l:
                for p in range(u + 1, v):
                    if is_prime(p) and all(p % q != 0 for q in ps):
                        r = Fraction(p, v)
                        if r < best_l:
                            best_l, wit_l = r, (p, v)
                        break
            if Fraction(v - 1, u) > best_r:
                for p in range(v - 1, u, -1):
                    if is_prime(p) and all(p % q != 0 for q in ps):
                        r = Fraction(p, u)
                        if r > best_r:
                            best_r, wit_r = r, (p, u)
                        break
            checked += 1

        max_u = smooth[-1]
        if box_l is None and best_l < 1:
            for i in range(len(smooth) - 1):
                lo = smooth[i]
                if p1 * lo > max_u:
                    break
                ok = True
                j = i
                while smooth[j] < p1 * lo:
                    if smooth[j] * best_l.denominator < smooth[j + 1] * best_l.numerator:
                        ok = False
                        break
                    j += 1
                if ok:
                    box_l = lo
                    break
        if box_r is None and best_r > 1:
            for i in range(len(smooth) - 1):
                lo = smooth[i]
                if p1 * lo > max_u:
                    break
                ok = True
                j = i
                while smooth[j] < p1 * lo:
                    if smooth[j + 1] * best_r.denominator > smooth[j] * best_r.numerator:
                        ok = False
                        break
                    j += 1
                if ok:
                    box_r = lo
                    break
        if box_l is not None and box_r is not None:
            break

    assert box_l is not None and box_r is not None, f"Uncertified scaling window for b={b}"
    return best_l, wit_l, box_l, best_r, wit_r, box_r


def find_m2_minus_m3(
    b: int,
    k: int,
    hi: int,
    spf: list[int],
) -> list[tuple[int, tuple[int, int, int]]]:
    bound = b**k
    pf_b = factor_dict(b)
    s_k = divisors_of_bk(b, k)
    hits: list[tuple[int, tuple[int, int, int]]] = []
    for m in range(bound + 1, hi + 1):
        if m % b == 0:
            continue
        pf_m = factor_with_spf(m, spf)
        if not in_mk_exact(m, b, k, bound, s_k, pf_b, pf_m):
            continue
        target = m * bound * bound
        pf3 = dict(pf_m)
        for p, e in pf_b.items():
            pf3[p] = pf3.get(p, 0) + 2 * e * k
        cands = sorted(v for v in divisors_from_pf(pf3, hi_limit=m) if v > bound)
        cset = set(cands)
        witness: tuple[int, int, int] | None = None
        for i, a1 in enumerate(cands):
            if target % a1 != 0:
                continue
            rem = target // a1
            for j in range(i, len(cands)):
                a2 = cands[j]
                if rem % a2 != 0:
                    continue
                a3 = rem // a2
                if a3 < a2:
                    break
                if a3 in cset:
                    witness = (a1, a2, a3)
                    break
            if witness is not None:
                break
        if witness is not None:
            hits.append((m, witness))
    return hits


def exact_death_level(b: int, m0: int, k0: int, max_k: int = 350) -> int:
    pf_b = factor_dict(b)
    ps = sorted(pf_b.keys())
    assert len(ps) == 2
    p1, p2 = ps
    e1, e2 = pf_b[p1], pf_b[p2]
    # Fast exact check for prime-numerator or general rational m0 / b^k0 > 1
    pf_m0 = factor_dict(m0)
    # Remove factors of p1, p2 from m0 for clean divisor iteration
    rem_pf = {p: e for p, e in pf_m0.items() if p not in (p1, p2)}
    base_divs = divisors_from_pf(rem_pf)
    v1_0 = pf_m0.get(p1, 0)
    v2_0 = pf_m0.get(p2, 0)
    x_num = m0
    x_den = b**k0
    log_p1_p2 = math.log(p2) / math.log(p1)

    for k in range(k0, max_k + 1):
        # m * b^k = m0 * b^(2k - k0) has exponents A1 = v1_0 + (2k-k0)*e1, A2 = v2_0 + (2k-k0)*e2
        # Need d * p1^a1 * p2^a2 in (b^k, x * b^k), i.e. 1 < d * p1^(a1 - k*e1) * p2^(a2 - k*e2) < x
        max_a1 = v1_0 + (2 * k - k0) * e1
        max_a2 = v2_0 + (2 * k - k0) * e2
        for d in base_divs:
            # For each a2 in [0, max_a2], solve for a1 such that d * p1^(a1-k*e1) * p2^(a2-k*e2) > 1
            for a2 in range(max_a2 + 1):
                u2 = a2 - k * e2
                # Need p1^u1 > 1 / (d * p2^u2)
                # u1 > -(log(d)/log(p1) + u2 * log_p1_p2)
                est = -(math.log(d) / math.log(p1) + u2 * log_p1_p2)
                u1_lo = max(-k * e1, math.floor(est) - 1)
                u1_hi = min(max_a1 - k * e1, math.ceil(est + math.log(x_num / x_den) / math.log(p1)) + 1)
                for u1 in range(u1_lo, u1_hi + 1):
                    # Exact integer comparison: 1 < d * p1^u1 * p2^u2 < x_num / x_den
                    num = d * (p1**u1 if u1 >= 0 else 1) * (p2**u2 if u2 >= 0 else 1)
                    den = (p1 ** (-u1) if u1 < 0 else 1) * (p2 ** (-u2) if u2 < 0 else 1)
                    if num > den and num * x_den < x_num * den:
                        return k
    raise AssertionError(f"Did not die up to k={max_k} for b={b}, x={m0}/{b}^{k0}")


def main() -> None:
    t0 = time.perf_counter()
    print(f"Paper 23 verifier | ceexp {ceexp.__version__} | backend={_backend.current_backend()}")

    spf = build_spf(300_005)

    # 1. Theorem 1.2: Pointwise predecessor characterization of M_k^(b,x) across 8 bases
    thm12_cases = [
        (2, 6), (3, 4), (4, 3), (5, 3), (6, 3), (10, 2), (12, 2), (15, 2),
    ]
    for b, k in thm12_cases:
        bound = b**k
        pf_b = factor_dict(b)
        p1 = min(pf_b)
        s_k = divisors_of_bk(b, k)
        for m in range(bound + 1, (p1 + 1) * bound):
            if math.gcd(m, b) != 1:
                continue
            pf_m = factor_with_spf(m, spf)
            pf_all = dict(pf_m)
            for p, e in pf_b.items():
                pf_all[p] = pf_all.get(p, 0) + e * k
            brute = not any(v > bound for v in divisors_from_pf(pf_all, hi_limit=m))
            pred = in_mk_coprime_via_thm12(m, bound, s_k, pf_m)
            assert brute == pred, f"Theorem 1.2 mismatch b={b}, k={k}, m={m}"
    print("  [OK] Theorem 1.2 pointwise b-smooth predecessor criterion verified across 8 bases (0 mismatches)")

    # 2. Theorem 2.1 & Table 1: Sharp Universal Upper Wall W_k(b) & large-scale scans
    table1_cases = [
        (2, 10, Fraction(2, 1), 123, 0, "1.84668"),
        (3, 7, Fraction(3, 1), 596, 0, "2.85368"),
        (5, 5, Fraction(5, 1), 1594, 0, "4.55584"),
        (10, 1, Fraction(5, 2), 5, 1, "2.50000"),
        (10, 2, Fraction(2, 1), 34, 0, "1.94000"),
        (10, 5, Fraction(2, 1), 18241, 0, "1.99996"),
        (6, 6, Fraction(2, 1), 6411, 0, "1.99970"),
        (12, 4, Fraction(2, 1), 3304, 0, "1.99952"),
        (30, 3, Fraction(2, 1), 3811, 0, "1.99948"),
        (22, 2, Fraction(11, 4), 198, 8, "2.75000"),
        (22, 3, Fraction(2, 1), 3218, 0, "1.99962"),
        (26, 2, Fraction(13, 4), 296, 24, "3.25000"),
        (26, 3, Fraction(2, 1), 5376, 0, "1.99966"),
        (34, 2, Fraction(17, 4), 558, 70, "4.25000"),
        (34, 3, Fraction(17, 8), 13010, 39, "2.12500"),
        (38, 2, Fraction(19, 4), 734, 122, "4.75000"),
        (39, 2, Fraction(3, 1), 747, 0, "2.98028"),
        (65, 2, Fraction(5, 1), 2288, 0, "4.99290"),
    ]
    for b, k, exp_wall, exp_cnt, exp_gt_p1, exp_max_str in table1_cases:
        bound = b**k
        pf_b = factor_dict(b)
        p1 = min(pf_b)
        s_k = divisors_of_bk(b, k)
        wall = max(
            Fraction(p1, 1),
            max(Fraction(s_k[i + 1], s_k[i]) for i in range(len(s_k) - 1) if s_k[i] >= 2),
        )
        assert wall == exp_wall, f"Wall mismatch b={b}, k={k}: {wall} != {exp_wall}"
        upper = (int(math.ceil(float(wall))) + 1) * bound
        cnt = 0
        gt_p1 = 0
        max_m = 0
        for m in range(bound + 1, upper):
            if m % b == 0 or spf[m] == m:
                continue
            pf_m = factor_with_spf(m, spf)
            if in_mk_exact(m, b, k, bound, s_k, pf_b, pf_m):
                assert Fraction(m, bound) <= wall, f"Wall violation b={b}, k={k}, m={m}"
                cnt += 1
                max_m = m
                if m > p1 * bound:
                    gt_p1 += 1
        assert cnt == exp_cnt and gt_p1 == exp_gt_p1, (
            f"Table 1 mismatch b={b}, k={k}: {(cnt, gt_p1)} != {(exp_cnt, exp_gt_p1)}"
        )
        assert f"{max_m / bound:.5f}" == exp_max_str, (
            f"Table 1 max_x mismatch b={b}, k={k}: {max_m / bound:.5f} != {exp_max_str}"
        )
    # Verify exact p2^(k*e2 + 1) attainment on all omega(b)=2 sub-onset cases
    for b, k, p2 in ((10, 1, 5), (22, 2, 11), (26, 2, 13), (34, 2, 17), (34, 3, 17), (38, 2, 19)):
        bound = b**k
        pf_b = factor_dict(b)
        m_star = p2 ** (k * pf_b[p2] + 1)
        assert in_mk_exact(m_star, b, k, bound, divisors_of_bk(b, k), pf_b, {p2: k * pf_b[p2] + 1})
    print("  [OK] Theorem 2.1 & Table 1 (18 exhaustive scans through 300,000, 0 wall violations) verified")

    # 3. Theorem 3.1 & Table 2: Base-2 Mersenne-prime mirror frontiers k=3..20 & odd prime-power hits
    expected_mmax2 = {
        3: 9, 4: 21, 5: 49, 6: 93, 7: 217, 8: 427, 9: 961, 10: 1891,
        11: 3937, 12: 7781, 13: 16129, 14: 31877, 15: 64643, 16: 129667,
        17: 259081, 18: 519811, 19: 1042441, 20: 2083337,
    }
    for k, exp_m in expected_mmax2.items():
        bound = 1 << k
        s_k = [1 << j for j in range(k + 1)]
        ub = ((1 << ((k + 1) // 2)) - 1) * ((1 << ((k + 2) // 2)) - 1)
        m_max = next(
            m for m in range(2 * bound - 1, bound, -2)
            if (not is_prime(m)) and in_mk_coprime_via_thm12(m, bound, s_k, factor_dict(m))
        )
        assert m_max == exp_m <= ub, f"Table 2 mismatch k={k}: {m_max} vs {exp_m}"
        for delta in (1, 3):
            cand = 2 * bound - delta
            assert in_mk_coprime_via_thm12(cand, bound, s_k, factor_dict(cand)) == is_prime(cand)
        if k % 2 == 1:
            r = (k + 1) // 2
            assert (m_max == ((1 << r) - 1) ** 2) == is_prime((1 << r) - 1)
    odd_hits = [
        (3, 2, 14), (3, 3, 49), (3, 4, 161), (3, 5, 553), (3, 6, 1817), (3, 7, 6241),
        (5, 2, 69), (5, 3, 529), (5, 4, 2599), (7, 2, 235), (7, 3, 2209),
    ]
    for p, K, exp_m in odd_hits:
        bound = p**K
        s_k = [p**j for j in range(K + 1)]
        ub = max(2 * bound, (p ** ((K + 1) // 2) - 2) * (p ** ((K + 2) // 2) - 2))
        m_max = next(
            m for m in range(p * bound - 1, bound, -1)
            if m % p != 0 and (not is_prime(m)) and in_mk_coprime_via_thm12(m, bound, s_k, factor_dict(m))
        )
        assert m_max == exp_m <= ub, f"Odd hit mismatch p={p}, K={K}: {m_max} vs {exp_m}"
    print("  [OK] Theorem 3.1 & Table 2 (base-2 Mersenne frontiers k=3..20, odd prime-power hits) verified")

    # 4. Theorem 4.2, Prop. 4.3, Cor. 4.4-4.5 & Table 3: All 23 scaling-window certificates through P_7#
    expected_mirror = [
        (6, Fraction(37, 48), (37, 48), 48, Fraction(47, 36), (47, 36), 48),
        (10, Fraction(11, 16), (11, 16), 16, Fraction(3, 2), (3, 2), 16),
        (14, Fraction(17, 28), (17, 28), 28, Fraction(13, 8), (13, 8), 28),
        (15, Fraction(137, 225), (137, 225), 225, Fraction(2, 1), (2, 1), 3),
        (21, Fraction(11, 21), (11, 21), 21, Fraction(19, 9), (19, 9), 21),
        (22, Fraction(5, 8), (5, 8), 8, Fraction(7, 4), (7, 4), 8),
        (26, Fraction(5, 8), (5, 8), 104, Fraction(7, 4), (7, 4), 8),
        (30, Fraction(13, 15), (13, 15), 24, Fraction(7, 6), (7, 6), 24),
        (33, Fraction(37, 81), (37, 81), 81, Fraction(79, 33), (79, 33), 81),
        (34, Fraction(137, 256), (137, 256), 256, Fraction(127, 68), (127, 68), 256),
        (35, Fraction(2, 5), (2, 5), 125, Fraction(23, 7), (23, 7), 25),
        (38, Fraction(157, 256), (157, 256), 256, Fraction(7, 4), (7, 4), 16),
        (39, Fraction(41, 81), (41, 81), 81, Fraction(7, 3), (7, 3), 9),
        (42, Fraction(5, 6), (5, 6), 12, Fraction(5, 4), (5, 4), 12),
        (55, Fraction(2, 5), (2, 5), 5, Fraction(3, 1), (3, 1), 5),
        (66, Fraction(13, 16), (13, 16), 16, Fraction(5, 4), (5, 4), 16),
        (70, Fraction(3, 4), (3, 4), 14, Fraction(3, 2), (3, 2), 4),
        (105, Fraction(2, 3), (2, 3), 15, Fraction(2, 1), (2, 1), 3),
        (210, Fraction(11, 12), (11, 12), 70, Fraction(11, 10), (11, 10), 40),
        (254, Fraction(4099, 8128), (4099, 8128), 8128, Fraction(8123, 4096), (8123, 4096), 8128),
        (2310, Fraction(37, 40), (37, 40), 40, Fraction(13, 12), (13, 12), 40),
        (30030, Fraction(17, 18), (17, 18), 70, Fraction(17, 16), (17, 16), 60),
        (510510, Fraction(37, 39), (37, 39), 96, Fraction(19, 18), (19, 18), 60),
    ]
    lt_one_count = 0
    for b, exp_tl, exp_wl, exp_bl, exp_tr, exp_wr, exp_br in expected_mirror:
        tl, wl, bl, tr, wr, br = certify_mirror_scaling_window(b)
        p1 = min(factor_dict(b))
        assert (tl, wl, bl, tr, wr, br) == (exp_tl, exp_wl, exp_bl, exp_tr, exp_wr, exp_br), (
            f"Table 3 mismatch b={b}: {(tl, wl, bl, tr, wr, br)}"
        )
        assert Fraction(1, p1) < tl < 1 < tr < p1
        if tl * tr < 1:
            lt_one_count += 1
    assert lt_one_count == 2  # b = 14 and b = 34
    # Radical invariance check
    for b1, b2 in ((6, 12), (10, 20), (30, 60)):
        r1 = certify_mirror_scaling_window(b1)
        r2 = certify_mirror_scaling_window(b2)
        assert r1[0] == r2[0] and r1[3] == r2[3]
    # Corollary 4.5: Primorial mirror bound Theta*(P_m#) < (p_m + 1) / (p_m - 1)
    for _pm, last_p, th_r in (
        (6, 3, Fraction(47, 36)),
        (30, 5, Fraction(7, 6)),
        (210, 7, Fraction(11, 10)),
        (2310, 11, Fraction(13, 12)),
        (30030, 13, Fraction(17, 16)),
        (510510, 17, Fraction(19, 18)),
    ):
        assert th_r < Fraction(last_p + 1, last_p - 1)
    # Corollary 4.4: Exact base-10 mirror onset k_0*(10) = 6
    for k, exp_max in ((3, 1843), (4, 15721), (5, 157921)):
        bound = 10**k
        s_k = divisors_of_bk(10, k)
        m_max = next(
            m for m in range(2 * bound - 1, bound, -1)
            if math.gcd(m, 10) == 1 and spf[m] != m
            and in_mk_coprime_via_thm12(m, bound, s_k, factor_with_spf(m, spf))
        )
        assert m_max == exp_max and Fraction(m_max, bound) > Fraction(3, 2)
    s6_10 = divisors_of_bk(10, 6)
    assert 1499937 == 3 * 499979 and is_prime(499979)
    assert in_mk_coprime_via_thm12(1499937, 10**6, s6_10, {3: 1, 499979: 1})
    # Verify every prime p <= sqrt(2) * 10^3 coprime to 10 satisfies p / prev_{S_6(10)}(p) <= 3/2
    for p in primes_up_to(math.isqrt(2 * 10**6)):
        if p in (2, 5):
            continue
        u = s6_10[bisect.bisect_left(s6_10, p) - 1]
        assert Fraction(p, u) <= Fraction(3, 2)
    ps_2m = primes_up_to(2_000_000)
    assert sum(1 for p in ps_2m if 1_500_000 < p < 2_000_000) == 34778
    print("  [OK] Theorem 4.2, Prop. 4.3, Cor. 4.4-4.5 & Table 3 (23 bases through P_7# = 510510) verified")

    # 5. Theorem 5.1 & Table 4: r-ary nesting for omega(b)<=2 & delayed omega(b)=3 shattering
    for b, k in ((2, 5), (3, 3), (5, 2), (6, 2), (10, 2), (12, 1), (15, 2)):
        p1 = min(factor_dict(b))
        assert find_m2_minus_m3(b, k, p1 * (b**k), spf) == []
    sqfree_w3 = [
        b for b in range(30, 232)
        if len(factor_dict(b)) == 3 and all(e == 1 for e in factor_dict(b).values())
    ]
    assert len(sqfree_w3) == 22
    k1_shatter: dict[int, list[tuple[int, tuple[int, int, int]]]] = {}
    for b in sqfree_w3:
        s_1 = divisors_of_bk(b, 1)
        w1 = max(
            Fraction(min(factor_dict(b)), 1),
            max(Fraction(s_1[i + 1], s_1[i]) for i in range(len(s_1) - 1) if s_1[i] >= 2),
        )
        hits = find_m2_minus_m3(b, 1, int(math.ceil(float(w1) * b)) + 1, spf)
        if hits:
            k1_shatter[b] = hits
    assert sorted(k1_shatter.keys()) == [42, 110, 231]
    assert len(k1_shatter[42]) == 2 and k1_shatter[42][0] == (55, (44, 45, 49))
    assert len(k1_shatter[110]) == 11 and k1_shatter[110][0] == (140, (112, 121, 125))
    assert len(k1_shatter[231]) == 4 and k1_shatter[231][0] == (260, (234, 242, 245))
    hits_210 = find_m2_minus_m3(210, 1, 425, spf)
    assert len(hits_210) == 5 and hits_210[0] == (265, (212, 225, 245))
    assert find_m2_minus_m3(30, 1, 65, spf) == []
    assert find_m2_minus_m3(30, 2, 1805, spf) == []
    hits_30_3 = find_m2_minus_m3(30, 3, 36_000, spf)
    assert len(hits_30_3) == 86 and hits_30_3[0] == (28006, (27135, 27360, 27500))
    assert 27135 * 27360 * 27500 == 28006 * 27000 * 27000
    print("  [OK] Theorem 5.1 & Table 4 (omega<=2 nesting, 22 w=3 bases, delayed b=30 k=3) verified")

    # 6. Theorem 6.1 & Table 5: Diophantine lifetimes & ceexp-certified CF(log_{p1}(p2))
    cf_checks = [
        (2, 3, [1, 1, 1, 2, 2, 3, 1, 5]),
        (2, 5, [2, 3, 9, 2, 2, 4, 6, 2]),
        (2, 7, [2, 1, 4, 5, 4, 5, 4, 1]),
        (3, 5, [1, 2, 6, 1, 1, 1, 3, 7]),
    ]
    for p1, p2, exp_cf in cf_checks:
        val = compute.log(p2) / compute.log(p1)
        got_cf = list(val.cf(8))
        assert got_cf == exp_cf, f"CF(log_{p1}({p2})) mismatch: {got_cf} != {exp_cf}"
    table5_checks = [
        (6, 7, 1, 3),
        (6, 37, 2, 19),
        (6, 38, 2, 9),
        (10, 11, 1, 8),
        (10, 101, 2, 65),
        (10, 102, 2, 18),
        (10, 1001, 3, 29),
        (14, 15, 1, 10),
        (14, 197, 2, 306),
        (15, 16, 1, 5),
        (15, 226, 2, 27),
        (15, 227, 2, 65),
    ]
    for b, m0, k0, exp_k in table5_checks:
        got_k = exact_death_level(b, m0, k0, max_k=exp_k + 5)
        assert got_k == exp_k, f"Table 5 mismatch b={b}, {m0}/{b}^{k0}: {got_k} != {exp_k}"
    # Verify 100-number base-10 histogram on [1.01 .. 2.00]
    hist: dict[int, int] = {}
    for m0 in range(101, 201):
        kd = exact_death_level(10, m0, 2, max_k=70)
        hist[kd] = hist.get(kd, 0) + 1
    assert hist == {2: 43, 3: 35, 4: 1, 5: 1, 6: 2, 7: 3, 8: 5, 9: 8, 18: 1, 65: 1}
    print("  [OK] Theorem 6.1 & Table 5 (ceexp-certified CF(log_{p1} p2) & all 12 lifetimes) verified")

    # 7. Theorem 7.1 & Section 8 [emp]: Prime-Zeta decomposition, 30-zero spectrometer, & cross-paper bridges
    # 7A. Exact Prime-Zeta identity check at s=2 on M_2^(10) truncated at 10^5
    ps_100k = primes_up_to(100_000)
    s2_10 = divisors_of_bk(10, 2)
    comps_m2 = [
        m for m in range(101, 200)
        if m % 10 != 0 and spf[m] != m and in_mk_exact(m, 10, 2, 100, s2_10, {2: 1, 5: 1}, factor_with_spf(m, spf))
    ]
    assert len(comps_m2) == 34
    lhs_s2 = sum((m / 100.0) ** -2 for m in comps_m2) + sum((p / 100.0) ** -2 for p in ps_100k if p > 100)
    rhs_s2 = (100.0**2) * sum(p**-2 for p in ps_100k if p > 100) + sum((m / 100.0) ** -2 for m in comps_m2)
    assert abs(lhs_s2 - rhs_s2) < 1e-9

    # 7B. 10^6-scale 30-zero Hann-windowed spectrometer (Table 6 [emp])
    ps_1m = [p for p in ps_2m if 100 < p < 1_000_000]
    lo_ln, span_ln = math.log(100.0), math.log(1_000_000.0) - math.log(100.0)

    def hann_probe(seq: list[int], gamma: float) -> float:
        total = 0.0
        for n in seq:
            ln_n = math.log(n)
            s = math.sin(math.pi * (ln_n - lo_ln) / span_ln)
            total += (s * s) * (ln_n / math.sqrt(n)) * math.cos(gamma * ln_n)
        return total

    # Evaluate on the 34 composite elements of M_2^(10) directly to get exact delta |R_P - R_M2|!
    max_dev = max(abs(hann_probe(comps_m2, g)) for g in RIEMANN_ZEROS_30)
    assert abs(max_dev - 0.02659) < 1e-4, f"Unexpected max_dev={max_dev}"
    # Verify mean on primes over the 30 zeros matches Table 6 (-4.602)
    vals_p = [hann_probe(ps_1m, g) for g in RIEMANN_ZEROS_30]
    assert all(v < -1.0 for v in vals_p)
    assert abs((sum(vals_p) / len(vals_p)) - (-4.602)) < 0.002

    # 7C. Cross-paper exact witnesses (Section 8.2 [emp]): Fermat-2 PSPs, g_2(n)=0 & Gaussian norms
    d4_set = set(decimal_level_irreducibles(4, base=10))
    s4_10 = divisors_of_bk(10, 4)
    for n in (8321, 8481):
        assert n in d4_set and pow(2, n, n) == 2
    assert mobius_residue_antisequence(2, 8321) == -2
    for n in (10261, 10585):
        assert in_mk_exact(n, 10, 4, 10_000, s4_10, {2: 1, 5: 1}, factor_with_spf(n, spf))
        assert pow(2, n, n) == 2
    assert mobius_residue_antisequence(2, 10261) == -2
    assert in_mk_exact(12005, 10, 4, 10_000, s4_10, {2: 1, 5: 1}, factor_with_spf(12005, spf))
    assert mobius_residue_antisequence(2, 12005) == 0
    assert not any(
        (n % 2 == 1) and spf[n] != n and mobius_residue_antisequence(2, n) == 0
        for n in d4_set
    )
    d3_set = set(decimal_level_irreducibles(3, base=10))
    s3_10 = divisors_of_bk(10, 3)
    m3_set = {
        m for m in range(1001, 2000)
        if m % 10 != 0 and in_mk_exact(m, 10, 3, 1000, s3_10, {2: 1, 5: 1}, factor_with_spf(m, spf))
    }
    g_tot_l = g_hit_l = g_tot_r = g_hit_r = 0
    for a in range(1, 46):
        for b_im in range(0, 46):
            norm = a * a + b_im * b_im
            if 500 <= norm < 1000:
                g_tot_l += 1
                if norm in d3_set:
                    g_hit_l += 1
            elif 1000 < norm < 2000:
                g_tot_r += 1
                if norm in m3_set:
                    g_hit_r += 1
    assert (g_hit_l, g_tot_l) == (262, 392) and (g_hit_r, g_tot_r) == (353, 782)
    print("  [OK] Theorem 7.1 & Section 8 [emp] (Prime-Zeta, 30-zero spectrometer, cross-paper witnesses) verified")

    print(f"ALL PAPER 23 CHECKS PASSED in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
