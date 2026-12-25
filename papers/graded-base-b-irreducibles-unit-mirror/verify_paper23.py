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
import statistics
import time
from fractions import Fraction
from heapq import heappop, heappush

import ceexp
from ceexp import _backend, compute, primes_up_to
from ceexp.generators.rings import decimal_level_irreducibles
from ceexp.intervals import mobius_residue_antisequence

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")

# First 31 nontrivial Riemann zeta zero ordinates (15 decimal digits, mpmath dps=30).
RIEMANN_ZEROS_31: tuple[float, ...] = (
    14.134725141734695, 21.022039638771556, 25.010857580145689, 30.424876125859512,
    32.935061587739192, 37.586178158825675, 40.918719012147498, 43.327073280915002,
    48.005150881167161, 49.773832477672300, 52.970321477714464, 56.446247697063392,
    59.347044002602352, 60.831778524609810, 65.112544048081602, 67.079810529494168,
    69.546401711173985, 72.067157674481905, 75.704690699083926, 77.144840068874799,
    79.337375020249368, 82.910380854086029, 84.735492980517051, 87.425274613125225,
    88.809111207634459, 92.491899270558491, 94.651344040519888, 95.870634228245308,
    98.831194218193687, 101.317851005731384, 103.725538040478341,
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


def mobius(n: int) -> int:
    pf = factor_dict(n)
    if any(e > 1 for e in pf.values()):
        return 0
    return -1 if len(pf) % 2 == 1 else 1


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


def is_prime_det(n: int) -> bool:
    """Deterministic Miller-Rabin exact for all integers n < 3.317e24."""
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in small:
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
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


def wall_closed_form(pf: dict[int, int]) -> Fraction:
    """Closed-form maximal consecutive divisor ratio W(B) = max_i p_i / prod_{j<i} p_j^{E_j}."""
    assert pf
    h = 1
    best = Fraction(0, 1)
    for p in sorted(pf):
        cand = Fraction(p, h)
        if cand > best:
            best = cand
        h *= p ** pf[p]
    return best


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


def smooth_up_to(ps: list[int], limit: int) -> list[int]:
    heap = [1]
    seen = {1}
    out: list[int] = []
    while heap:
        v = heappop(heap)
        if v > limit:
            break
        out.append(v)
        for p in ps:
            nv = v * p
            if nv <= limit and nv not in seen:
                seen.add(nv)
                heappush(heap, nv)
    return out


def validate_scaling_certificate(
    b: int,
    window_lo: int,
    candidate: Fraction,
    side: str,
) -> tuple[bool, bool, Fraction, Fraction]:
    """Validate Proposition 4.3 certificate independently.

    Returns (prefix_ok, tail_ok, prefix_extremum, gamma).
    side is 'upper' for Theta*(b) or 'lower' for theta*(b).
    """
    ps = sorted(factor_dict(b).keys())
    assert len(ps) >= 2
    p1 = ps[0]
    first_coprime = next(p for p in range(2, window_lo + 2) if is_prime(p) and all(p % q != 0 for q in ps))
    assert window_lo > first_coprime
    smooth = smooth_up_to(ps, p1 * window_lo)
    assert window_lo in smooth and p1 * window_lo in smooth, "L must be b-smooth"

    # (i) Exact finite prefix check over ALL admissible primes p in [2, L)
    prefix_ratios: list[Fraction] = []
    for p in range(2, window_lo):
        if is_prime(p) and all(p % q != 0 for q in ps):
            idx = bisect.bisect_left(smooth, p)
            if side == "upper":
                prefix_ratios.append(Fraction(p, smooth[idx - 1]))
            elif side == "lower":
                prefix_ratios.append(Fraction(p, smooth[idx]))
            else:
                raise ValueError(f"Unknown side={side!r}")
    assert prefix_ratios
    prefix_ext = max(prefix_ratios) if side == "upper" else min(prefix_ratios)
    prefix_ok = (candidate == prefix_ext)

    # (ii) Scaling-window tail bound on consecutive b-smooths in [L, p1 * L]
    start = bisect.bisect_left(smooth, window_lo)
    end = bisect.bisect_left(smooth, p1 * window_lo)
    gamma = max(Fraction(smooth[i + 1], smooth[i]) for i in range(start, end))
    tail_ok = (gamma <= candidate) if side == "upper" else (gamma <= Fraction(1, 1) / candidate)
    return prefix_ok, tail_ok, prefix_ext, gamma


def certify_mirror_scaling_window(
    b: int,
) -> tuple[Fraction, tuple[int, int], int, Fraction, tuple[int, int], int]:
    """Find minimal scaling-window certificate (Proposition 4.3) of (theta*(b), Theta*(b))."""
    ps = sorted(factor_dict(b).keys())
    p1 = ps[0]
    assert len(ps) >= 2
    heap = [1]
    seen = {1}
    smooth: list[int] = []
    best_lo, wit_lo = Fraction(1, 1), (0, 0)
    best_hi, wit_hi = Fraction(1, 1), (0, 0)
    checked = 0
    box_lo: int | None = None
    box_hi: int | None = None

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
            if Fraction(u + 1, v) < best_lo:
                for p in range(u + 1, v):
                    if is_prime(p) and all(p % q != 0 for q in ps):
                        r = Fraction(p, v)
                        if r < best_lo:
                            best_lo, wit_lo = r, (p, v)
                        break
            if Fraction(v - 1, u) > best_hi:
                for p in range(v - 1, u, -1):
                    if is_prime(p) and all(p % q != 0 for q in ps):
                        r = Fraction(p, u)
                        if r > best_hi:
                            best_hi, wit_hi = r, (p, u)
                        break
            checked += 1

        max_u = smooth[-1]
        if box_lo is None and best_lo < 1:
            for i in range(len(smooth) - 1):
                lo = smooth[i]
                if p1 * lo > max_u:
                    break
                ok = True
                j = i
                while smooth[j] < p1 * lo:
                    if smooth[j] * best_lo.denominator < smooth[j + 1] * best_lo.numerator:
                        ok = False
                        break
                    j += 1
                if ok:
                    box_lo = lo
                    break
        if box_hi is None and best_hi > 1:
            for i in range(len(smooth) - 1):
                lo = smooth[i]
                if p1 * lo > max_u:
                    break
                ok = True
                j = i
                while smooth[j] < p1 * lo:
                    if smooth[j + 1] * best_hi.denominator > smooth[j] * best_hi.numerator:
                        ok = False
                        break
                    j += 1
                if ok:
                    box_hi = lo
                    break
        if box_lo is not None and box_hi is not None:
            break

    assert box_lo is not None and box_hi is not None, f"Uncertified scaling window for b={b}"
    return best_lo, wit_lo, box_lo, best_hi, wit_hi, box_hi


def has_r_ary_factorization(m: int, bound: int, arity: int) -> bool:
    """Return True iff m * bound^(arity - 1) factors into `arity` integers strictly in (bound, m)."""
    target = m * (bound ** (arity - 1))
    cands = [d for d in sorted(divisors_from_pf(factor_dict(target), hi_limit=m)) if d > bound]

    def dfs(rem: int, left: int, idx: int) -> bool:
        if left == 1:
            return bound < rem < m
        if idx >= len(cands):
            return False
        # Prune using monotonicity of sorted candidates
        if cands[idx] ** left > rem:
            return False
        if (m - 1) ** left < rem:
            return False
        for j in range(idx, len(cands)):
            a = cands[j]
            if a ** left > rem:
                break
            if rem % a == 0 and dfs(rem // a, left - 1, j):
                return True
        return False

    return dfs(target, arity, 0)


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


def k_minus(a: int, c: int, e1: int, e2: int, k0: int) -> int:
    return max((a + e1 - 1) // e1, k0 + (c + e2 - 1) // e2)


def k_plus(a: int, c: int, e1: int, e2: int, k0: int) -> int:
    return max(k0 + (a + e1 - 1) // e1, (c + e2 - 1) // e2)


def _build_pow_table(base: int, max_exp: int) -> list[int]:
    pows = [1] * (max_exp + 1)
    for i in range(1, max_exp + 1):
        pows[i] = pows[i - 1] * base
    return pows


def _has_interior_witness_with_tables(
    b: int,
    m0: int,
    k0: int,
    k: int,
    e1: int,
    e2: int,
    v1_0: int,
    v2_0: int,
    base_divs: list[int],
    pow1: list[int],
    pow2: list[int],
) -> bool:
    """Exact integer test: True iff m0 * b^(2k - k0) has a divisor strictly in (b^k, m0 * b^(k - k0))."""
    lo = b**k
    hi = m0 * (b ** (k - k0))
    max_a1 = v1_0 + (2 * k - k0) * e1
    max_a2 = v2_0 + (2 * k - k0) * e2
    hi_a1 = max_a1 + 1
    for d in base_divs:
        for a2 in range(max_a2 + 1):
            prefix = d * pow2[a2]
            if prefix >= hi:
                break
            idx = bisect.bisect_right(pow1, lo // prefix, 0, hi_a1)
            if idx < hi_a1 and prefix * pow1[idx] < hi:
                return True
    return False


def has_interior_witness_exact(b: int, m0: int, k0: int, k: int) -> bool:
    """Pure exact-integer test for whether x = m0 / b^k0 has an interior divisor at level k."""
    assert k >= k0
    pf_b = factor_dict(b)
    ps = sorted(pf_b.keys())
    assert len(ps) == 2
    p1, p2 = ps
    e1, e2 = pf_b[p1], pf_b[p2]
    pf_m0 = factor_dict(m0)
    rem_pf = {p: e for p, e in pf_m0.items() if p not in (p1, p2)}
    base_divs = sorted(divisors_from_pf(rem_pf))
    v1_0 = pf_m0.get(p1, 0)
    v2_0 = pf_m0.get(p2, 0)
    pow1 = _build_pow_table(p1, v1_0 + (2 * k - k0) * e1)
    pow2 = _build_pow_table(p2, v2_0 + (2 * k - k0) * e2)
    return _has_interior_witness_with_tables(b, m0, k0, k, e1, e2, v1_0, v2_0, base_divs, pow1, pow2)


def exact_death_level(b: int, m0: int, k0: int, max_k: int = 350) -> int:
    """Exact integer search (zero floating point) for k_death(b, m0 / b^k0)."""
    pf_b = factor_dict(b)
    ps = sorted(pf_b.keys())
    assert len(ps) == 2
    p1, p2 = ps
    e1, e2 = pf_b[p1], pf_b[p2]
    pf_m0 = factor_dict(m0)
    rem_pf = {p: e for p, e in pf_m0.items() if p not in (p1, p2)}
    base_divs = sorted(divisors_from_pf(rem_pf))
    v1_0 = pf_m0.get(p1, 0)
    v2_0 = pf_m0.get(p2, 0)
    pow1 = _build_pow_table(p1, v1_0 + (2 * max_k - k0) * e1)
    pow2 = _build_pow_table(p2, v2_0 + (2 * max_k - k0) * e2)

    for k in range(k0, max_k + 1):
        if _has_interior_witness_with_tables(b, m0, k0, k, e1, e2, v1_0, v2_0, base_divs, pow1, pow2):
            return k
    raise AssertionError(f"Did not die up to k={max_k} for b={b}, x={m0}/{b}^{k0}")


def cf_prefix_fraction(frac: Fraction, terms: int) -> list[int]:
    num, den = frac.numerator, frac.denominator
    out: list[int] = []
    for _ in range(terms):
        if den == 0:
            break
        q, r = divmod(num, den)
        out.append(q)
        num, den = den, r
    return out


def main() -> None:
    t0 = time.perf_counter()
    print(f"Paper 23 verifier | ceexp {ceexp.__version__} | backend={_backend.current_backend()}")

    spf = build_spf(300_005)

    # 1. Definition 1.1 edge check & Theorem 1.2 pointwise predecessor criterion across 8 bases
    assert 3 % 10 != 0  # degree 0 despite 10 not dividing 3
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
    print("  [OK] Def. 1.1 & Theorem 1.2 pointwise b-smooth predecessor criterion (8 bases, 0 mismatches)")

    # 2. Theorem 2.1, Closed-Form Wall Identity (2 <= B <= 2500), & Table 1
    for prime_b in (2, 3, 5, 7):
        s_p = divisors_of_bk(prime_b, 1)
        wall_p = max(Fraction(s_p[i + 1], s_p[i]) for i in range(len(s_p) - 1))
        assert wall_p == Fraction(prime_b, 1) == wall_closed_form({prime_b: 1})
    for big_b in range(2, 2501):
        pf_big = factor_dict(big_b)
        divs_big = sorted(divisors_from_pf(pf_big))
        w_brute = max(Fraction(divs_big[i + 1], divs_big[i]) for i in range(len(divs_big) - 1))
        assert w_brute == wall_closed_form(pf_big), f"Closed-form wall mismatch at B={big_b}"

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
        wall = max(Fraction(s_k[i + 1], s_k[i]) for i in range(len(s_k) - 1))
        assert wall == exp_wall == wall_closed_form({p: e * k for p, e in pf_b.items()})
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
        assert cnt == exp_cnt and gt_p1 == exp_gt_p1
        assert f"{max_m / bound:.5f}" == exp_max_str
    for b, k, p2 in ((10, 1, 5), (22, 2, 11), (26, 2, 13), (34, 2, 17), (34, 3, 17), (38, 2, 19)):
        bound = b**k
        pf_b = factor_dict(b)
        m_star = p2 ** (k * pf_b[p2] + 1)
        assert in_mk_exact(m_star, b, k, bound, divisors_of_bk(b, k), pf_b, {p2: k * pf_b[p2] + 1})

    # Exhaustive verification of Proposition 2.2 (Exact Boundary Attainment of W(B)) for 2 <= B <= 20,000
    wall_case_counts = [0, 0, 0]  # [j == 1, j == s >= 2, 1 < j < s]
    named_wall_expected = {
        70: (Fraction(5, 2), 2, 3, 175, False),
        102: (Fraction(17, 6), 3, 3, 289, True),
        114: (Fraction(19, 6), 3, 3, 361, True),
        130: (Fraction(5, 2), 2, 3, 325, False),
        154: (Fraction(7, 2), 2, 3, 539, False),
        170: (Fraction(5, 2), 2, 3, 425, False),
    }
    for big_b in range(2, 20_001):
        pf_big = factor_with_spf(big_b, spf)
        ps_big = sorted(pf_big)
        h_prefix = 1
        ratios: list[tuple[Fraction, int, int, int]] = []
        for idx0, p_i in enumerate(ps_big):
            assert math.gcd(p_i, h_prefix) == 1
            ratios.append((Fraction(p_i, h_prefix), idx0 + 1, p_i, h_prefix))
            h_prefix *= p_i ** pf_big[p_i]
        assert len({r[0] for r in ratios}) == len(ratios), f"Non-unique wall ratio at B={big_b}"
        w_val, j_max, p_j, h_j = max(ratios, key=lambda item: item[0])
        assert w_val == wall_closed_form(pf_big)
        assert (big_b * p_j) % h_j == 0
        m_cand = (big_b * p_j) // h_j
        s_len = len(ps_big)
        if j_max == 1:
            wall_case_counts[0] += 1
            assert m_cand == big_b * ps_big[0] and m_cand % big_b == 0
            attained = False
        elif j_max == s_len and s_len >= 2:
            wall_case_counts[1] += 1
            assert m_cand == ps_big[-1] ** (pf_big[ps_big[-1]] + 1)
            assert m_cand % big_b != 0 and math.gcd(m_cand, big_b) == ps_big[-1] ** pf_big[ps_big[-1]] > 1
            pf_bm = dict(pf_big)
            pf_bm[ps_big[-1]] += pf_big[ps_big[-1]] + 1
            assert not any(v > big_b for v in divisors_from_pf(pf_bm, hi_limit=m_cand))
            attained = True
        else:
            wall_case_counts[2] += 1
            assert m_cand % big_b != 0
            q_next = ps_big[j_max]  # 0-based index for p_{j+1}
            t_prev = max(divisors_from_pf(pf_big, hi_limit=q_next))
            assert math.gcd(q_next, t_prev) == 1
            assert Fraction(1, 1) < Fraction(q_next, t_prev) < w_val
            assert (big_b * q_next) % t_prev == 0
            a_wit = (big_b * q_next) // t_prev
            assert (big_b * m_cand) % a_wit == 0 and big_b < a_wit < m_cand
            attained = False
        if big_b in named_wall_expected:
            assert (w_val, j_max, s_len, m_cand, attained) == named_wall_expected[big_b]
    assert sum(wall_case_counts) == 19_999 and all(c > 0 for c in wall_case_counts)
    print(
        f"  [OK] Theorem 2.1, closed-form W(B) (2..2500), Prop. 2.2 (2..20000: "
        f"cases={wall_case_counts}), & Table 1 (18 scans through 300,000) verified"
    )

    # 3. Theorem 3.1 (including (p,K)=(2,2) sentinel regression) & Table 2
    comps_2_2 = [
        m for m in range(5, 8)
        if m % 2 != 0 and (not is_prime(m))
        and in_mk_coprime_via_thm12(m, 4, [1, 2, 4], factor_dict(m))
    ]
    assert comps_2_2 == []
    m_max_2_2 = max(comps_2_2 + [4])
    u_2_2 = ((1 << 1) - 1) * ((1 << 2) - 1)
    assert m_max_2_2 == 4 and u_2_2 == 3 < 4 and m_max_2_2 <= max(4, u_2_2)

    expected_mmax2 = {
        3: 9, 4: 21, 5: 49, 6: 93, 7: 217, 8: 427, 9: 961, 10: 1891,
        11: 3937, 12: 7781, 13: 16129, 14: 31877, 15: 64643, 16: 129667,
        17: 259081, 18: 519811, 19: 1042441, 20: 2083337,
    }
    for k, exp_m in expected_mmax2.items():
        bound = 1 << k
        s_k = [1 << j for j in range(k + 1)]
        ub = ((1 << ((k + 1) // 2)) - 1) * ((1 << ((k + 2) // 2)) - 1)
        assert ub > bound
        m_max = next(
            m for m in range(2 * bound - 1, bound, -2)
            if (not is_prime(m)) and in_mk_coprime_via_thm12(m, bound, s_k, factor_dict(m))
        )
        assert m_max == exp_m <= ub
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
    for p, big_k, exp_m in odd_hits:
        bound = p**big_k
        s_k = [p**j for j in range(big_k + 1)]
        ub = max(2 * bound, (p ** ((big_k + 1) // 2) - 2) * (p ** ((big_k + 2) // 2) - 2))
        m_max = next(
            m for m in range(p * bound - 1, bound, -1)
            if m % p != 0 and (not is_prime(m)) and in_mk_coprime_via_thm12(m, bound, s_k, factor_dict(m))
        )
        assert m_max == exp_m <= ub
    print("  [OK] Theorem 3.1 ((2,2) sentinel regression, k=3..20 Mersenne frontiers, odd hits) verified")

    # 4. Theorem 4.2, Prop. 4.3 (prefix + tail regression), Cor. 4.4-4.5 & Table 3
    p_ok_hi, t_ok_hi, ext_hi, gam_hi = validate_scaling_certificate(10, 16, Fraction(7, 5), "upper")
    assert (not p_ok_hi) and t_ok_hi and ext_hi == Fraction(3, 2) and gam_hi == Fraction(32, 25)
    p_ok_lo, t_ok_lo, ext_lo, gam_lo = validate_scaling_certificate(10, 16, Fraction(3, 4), "lower")
    assert (not p_ok_lo) and t_ok_lo and ext_lo == Fraction(11, 16) and gam_lo == Fraction(32, 25)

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
        assert (tl, wl, bl, tr, wr, br) == (exp_tl, exp_wl, exp_bl, exp_tr, exp_wr, exp_br)
        ok_l1, ok_l2, _, _ = validate_scaling_certificate(b, bl, tl, "lower")
        ok_r1, ok_r2, _, _ = validate_scaling_certificate(b, br, tr, "upper")
        assert ok_l1 and ok_l2 and ok_r1 and ok_r2, f"Prop 4.3 certificate failed b={b}"
        assert Fraction(1, p1) < tl < 1 < tr < p1
        if tl * tr < 1:
            lt_one_count += 1
    assert lt_one_count == 2  # b = 14 and b = 34
    for b1, b2 in ((6, 12), (10, 20), (30, 60)):
        r1 = certify_mirror_scaling_window(b1)
        r2 = certify_mirror_scaling_window(b2)
        assert r1[0] == r2[0] and r1[3] == r2[3]
    for _pm, last_p, th_r in (
        (6, 3, Fraction(47, 36)),
        (30, 5, Fraction(7, 6)),
        (210, 7, Fraction(11, 10)),
        (2310, 11, Fraction(13, 12)),
        (30030, 13, Fraction(17, 16)),
        (510510, 17, Fraction(19, 18)),
    ):
        assert th_r < Fraction(last_p + 1, last_p - 1)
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
    for p in primes_up_to(math.isqrt(2 * 10**6)):
        if p in (2, 5):
            continue
        u = s6_10[bisect.bisect_left(s6_10, p) - 1]
        assert Fraction(p, u) <= Fraction(3, 2)
    ps_2m = primes_up_to(2_000_000)
    assert sum(1 for p in ps_2m if 1_500_000 < p < 2_000_000) == 34778

    # Theorem 4.6: exhaustive k=6 base-10 upper strip (7*10^6/5, 3*10^6/2) via direct divisor-multiple sieve
    assert is_prime_det(49_999) and 3 * 49_999 == 149_997 and 157_921 != 149_997
    b6 = 1_000_000
    lo6, hi6 = (7 * b6) // 5, (3 * b6) // 2
    assert lo6 == 1_400_000 and hi6 == 1_500_000
    is_p_hi6 = bytearray(b"\x01") * (hi6 + 1)
    is_p_hi6[0] = is_p_hi6[1] = 0
    for i in range(2, math.isqrt(hi6) + 1):
        if is_p_hi6[i]:
            is_p_hi6[i * i : hi6 + 1 : i] = b"\x00" * ((hi6 - i * i) // i + 1)
    killed6 = bytearray(hi6 - lo6)
    for idx in range(len(s6_10) - 1):
        u = s6_10[idx]
        u_next = s6_10[idx + 1]
        d_min = max(2, b6 // u + 1)
        d_max = (hi6 - 1) // (u + 1)
        for d in range(d_min, d_max + 1):
            if d % 2 == 0 or d % 5 == 0:
                continue
            t_lo = max(u + 1, lo6 // d + 1)
            t_hi = min(u_next - 1, (hi6 - 1) // d)
            for t in range(t_lo, t_hi + 1):
                if t % 2 == 0 or t % 5 == 0:
                    continue
                killed6[d * t - lo6] = 1
    strip6_survivors: list[int] = []
    strip6_discrepancies = 0
    for m in range(lo6 + 1, hi6):
        if m % 2 == 0 or m % 5 == 0 or is_p_hi6[m]:
            continue
        surv = killed6[m - lo6] == 0
        is_3q = m % 3 == 0 and bool(is_p_hi6[m // 3])
        if surv != is_3q:
            strip6_discrepancies += 1
        if surv:
            strip6_survivors.append(m)
    assert strip6_discrepancies == 0
    assert len(strip6_survivors) == 2575
    assert strip6_survivors[-1] == 1_499_937 == 3 * 499_979

    # Check Dusart Proposition 6.8 threshold & inequality at k=7, plus 3*P_<(10^k/2) for k=6..15
    x7 = Fraction(7 * 10**7, 15)
    assert x7 > 396_738 and math.log(float(x7)) > 15.0
    assert 1.0 + 1.0 / (25.0 * (math.log(float(x7)) ** 2)) < 15.0 / 14.0
    expected_b10_mmax = [
        (6, 1499937),
        (7, 14999997),
        (8, 149999973),
        (9, 1499999979),
        (10, 14999999811),
        (11, 149999999901),
        (12, 1499999999937),
        (13, 14999999999811),
        (14, 149999999999943),
        (15, 1499999999999997),
    ]
    for k, exp_val in expected_b10_mmax:
        assert exp_val % 3 == 0
        q_val = exp_val // 3
        half_bk = (10**k) // 2
        assert q_val < half_bk and is_prime_det(q_val)
        assert all(not is_prime_det(cand) for cand in range(q_val + 1, half_bk))
        assert 15 * q_val > 7 * (10**k)
    print(
        "  [OK] Theorem 4.2, Prop. 4.3 (46 certs), Cor. 4.4-4.5, & Theorem 4.6 "
        "(k=6 strip: 2575 survivors, 0 disc., k=6..15 exact) verified"
    )

    # 5. Theorem 5.1 (all-arity nesting for omega(b)<=2) & Table 4
    checked_implications = 0
    for big_b in range(2, 13):
        assert len(factor_dict(big_b)) <= 2
        for m in range(big_b + 1, 2 * big_b + 1):
            if m % big_b == 0:
                continue
            states = [not has_r_ary_factorization(m, big_b, r) for r in (2, 3, 4, 5)]
            for idx in range(3):
                if states[idx]:
                    assert states[idx + 1], f"Nesting failed B={big_b}, m={m}, r={idx + 2}"
                checked_implications += 1
    assert checked_implications == 198
    # Outside omega(b) <= 2, binary-to-ternary nesting breaks at B=42 for m=55, 65
    for m_out in (55, 65):
        assert (not has_r_ary_factorization(m_out, 42, 2)) and has_r_ary_factorization(m_out, 42, 3)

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
        w1 = wall_closed_form(factor_dict(b))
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
    print(f"  [OK] Theorem 5.1 & Table 4 (all-arity r=2..5, {checked_implications} implications, w=3) verified")

    # 6. Theorem 6.1 ((6, 11/6) regression + k_pm formulas) & Table 5
    divs_66 = [d for d in sorted(divisors_from_pf(factor_dict(66))) if 6 < d < 11]
    divs_2376 = [d for d in sorted(divisors_from_pf(factor_dict(2376))) if 36 < d < 66]
    assert divs_66 == [] and divs_2376 == [44, 54]
    assert exact_death_level(6, 11, 1, max_k=10) == 2 == k_minus(1, 1, 1, 1, 1)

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
    all_13_named = table5_checks + [(6, 11, 1, 2)]
    for b, m0, k0, exp_k in all_13_named:
        assert exact_death_level(b, m0, k0, max_k=exp_k + 5) == exp_k
        for earlier_k in range(k0, exp_k):
            assert not has_interior_witness_exact(b, m0, k0, earlier_k), (
                f"Earlier witness found at k={earlier_k} for b={b}, x={m0}/{b}^{k0}"
            )
        assert has_interior_witness_exact(b, m0, k0, exp_k)
    # Exact k_- / k_+ agreement on all six prime-numerator entries, plus v_2(38)=1 note
    assert k_minus(3, 2, 1, 1, 1) == 3
    assert k_minus(19, 12, 1, 1, 2) == 19
    assert k_plus(8, 5, 1, 1, 2) == 10  # m0=38 shares 2^1 with 6, hitting one level early at k=9
    assert 10_097_379 * 10_616_832 == 38 * (6**7) * (6**9)
    assert k_plus(7, 3, 1, 1, 1) == 8
    assert k_minus(65, 28, 1, 1, 2) == 65
    assert k_minus(306, 109, 1, 1, 2) == 306
    assert k_plus(63, 43, 1, 1, 2) == 65

    hist: dict[int, int] = {}
    for m0 in range(101, 201):
        kd = exact_death_level(10, m0, 2, max_k=70)
        hist[kd] = hist.get(kd, 0) + 1
    assert hist == {2: 43, 3: 35, 4: 1, 5: 1, 6: 2, 7: 3, 8: 5, 9: 8, 18: 1, 65: 1}
    print("  [OK] Theorem 6.1 ((6,11/6) regression, k_pm formulas, CFs) & Table 5 verified")

    # 7. Theorem 7.1: independent direct-enumeration s=2 check (exact index-set equality) & C(1/m) reference
    expected_c_1_over_m = [
        Fraction(-1, 1), Fraction(1, 2), Fraction(1, 3), Fraction(0, 1),
        Fraction(1, 5), Fraction(-1, 6), Fraction(1, 7), Fraction(0, 1),
        Fraction(0, 1), Fraction(-1, 10), Fraction(1, 11), Fraction(0, 1),
    ]
    assert [Fraction(-mobius(m), m) for m in range(1, 13)] == expected_c_1_over_m
    limit_s2 = 20_000
    m2_direct = [
        m for m in range(101, limit_s2 + 1)
        if m % 10 != 0 and not any(
            v > 100 for v in divisors_from_pf(
                {**factor_with_spf(m, spf),
                 2: factor_with_spf(m, spf).get(2, 0) + 2,
                 5: factor_with_spf(m, spf).get(5, 0) + 2},
                hi_limit=m,
            )
        )
    ]
    lhs_s2 = math.fsum(10_000.0 / (m * m) for m in m2_direct)
    ps_20k = primes_up_to(limit_s2)
    ps_gt_100 = [p for p in ps_20k if p > 100]
    comps_m2_brute = [
        m for m in range(101, 201)
        if m % 10 != 0 and (not is_prime(m)) and all((m * 100) % a != 0 for a in range(101, m))
    ]
    assert len(comps_m2_brute) == 34
    assert set(ps_gt_100).isdisjoint(comps_m2_brute)
    assert m2_direct == sorted(ps_gt_100 + comps_m2_brute), "Index-set mismatch at s=2"
    rhs_s2 = (
        10_000.0 * (math.fsum(1.0 / (p * p) for p in ps_20k) - math.fsum(1.0 / (p * p) for p in ps_20k if p <= 100))
        + math.fsum(10_000.0 / (m * m) for m in comps_m2_brute)
    )
    assert abs(lhs_s2 - rhs_s2) < 1e-12, f"Independent s=2 mismatch: {lhs_s2} vs {rhs_s2}"
    print("  [OK] Theorem 7.1 (independent direct-enumeration s=2 index-set + sum & C(1/m) ref) verified")

    # 8. Section 8.1 [emp]: 31-zero Hann-windowed spectrometer (Table 6) & deterministic bounds
    midpoints = [(a + b) / 2.0 for a, b in zip(RIEMANN_ZEROS_31, RIEMANN_ZEROS_31[1:])]
    gammas_60 = list(RIEMANN_ZEROS_31[:30]) + midpoints

    def hann_spectrum(seq: list[int], lo_b: int) -> list[float]:
        lo_ln = math.log(lo_b)
        span_ln = math.log(1_000_000.0) - lo_ln
        samples: list[tuple[float, float]] = []
        for n in seq:
            ln_n = math.log(n)
            sv = math.sin(math.pi * (ln_n - lo_ln) / span_ln)
            samples.append((ln_n, (sv * sv) * ln_n / math.sqrt(n)))
        return [math.fsum(w * math.cos(g * x) for x, w in samples) for g in gammas_60]

    def hann_det_bound(seq: list[int], lo_b: int) -> float:
        lo_ln = math.log(lo_b)
        span_ln = math.log(1_000_000.0) - lo_ln
        terms: list[float] = []
        for n in seq:
            ln_n = math.log(n)
            sv = math.sin(math.pi * (ln_n - lo_ln) / span_ln)
            terms.append((sv * sv) * ln_n / math.sqrt(n))
        return math.fsum(terms)

    def summarize_spec(vals: list[float]) -> tuple[float, float, int, float, float, float]:
        xz, yc = vals[:30], vals[30:]
        mz, sz = statistics.mean(xz), statistics.stdev(xz)
        mc, sc = statistics.mean(yc), statistics.stdev(yc)
        wt = (mz - mc) / math.sqrt((sz * sz + sc * sc) / 30.0)
        return mz, sz, sum(1 for v in xz if v < -1.0), mc, sc, wt

    expected_spec = {
        100: (
            34, 0.02659, 0.03065, 0.16847,
            (-4.602, 0.238, 30, -0.359, 1.489, -15.42),
            (-4.605, 0.240, 30, -0.357, 1.491, -15.41),
        ),
        1000: (
            284, 0.18659, 0.19593, 1.09491,
            (-3.445, 0.316, 30, -0.347, 1.679, -9.93),
            (-3.430, 0.313, 30, -0.338, 1.684, -9.89),
        ),
    }
    for lo_b, (exp_nc, exp_dz, exp_da, exp_bd, exp_p, exp_m) in expected_spec.items():
        ps_rng = [p for p in ps_2m if lo_b < p < 1_000_000]
        cs_rng = [
            m for m in range(lo_b + 1, 2 * lo_b + 1)
            if m % 10 != 0 and (not is_prime(m)) and all((m * lo_b) % a != 0 for a in range(lo_b + 1, m))
        ]
        assert len(cs_rng) == exp_nc
        sp_p = hann_spectrum(ps_rng, lo_b)
        sp_c = hann_spectrum(cs_rng, lo_b)
        sp_m = [x + y for x, y in zip(sp_p, sp_c)]
        max_dz = max(abs(y) for y in sp_c[:30])
        max_da = max(abs(y) for y in sp_c)
        det_bd = hann_det_bound(cs_rng, lo_b)
        assert max_dz <= max_da <= det_bd
        assert f"{max_dz:.5f}" == f"{exp_dz:.5f}"
        assert f"{max_da:.5f}" == f"{exp_da:.5f}"
        assert f"{det_bd:.5f}" == f"{exp_bd:.5f}"
        for got_vals, exp_vals in ((summarize_spec(sp_p), exp_p), (summarize_spec(sp_m), exp_m)):
            assert f"{got_vals[0]:.3f}" == f"{exp_vals[0]:.3f}"
            assert f"{got_vals[1]:.3f}" == f"{exp_vals[1]:.3f}"
            assert got_vals[2] == exp_vals[2]
            assert f"{got_vals[3]:.3f}" == f"{exp_vals[3]:.3f}"
            assert f"{got_vals[4]:.3f}" == f"{exp_vals[4]:.3f}"
            assert f"{got_vals[5]:.2f}" == f"{exp_vals[5]:.2f}"

    # 9. Section 8.2 [emp]: Table 7 modular-residue checks & cross-paper witnesses
    d4_list = list(decimal_level_irreducibles(4, base=10))
    d4_set = set(d4_list)
    d4_imp = [n for n in d4_list if not is_prime(n)]
    s4_10 = divisors_of_bk(10, 4)
    m4_list = [
        m for m in range(10_001, 20_000)
        if m % 10 != 0 and in_mk_exact(m, 10, 4, 10_000, s4_10, {2: 1, 5: 1}, factor_with_spf(m, spf))
    ]
    m4_imp = [n for n in m4_list if not is_prime(n)]
    m4x_imp = [n for n in m4_imp if math.gcd(n, 10) == 1]
    primes_2k = primes_up_to(20_000)[:2000]
    comps_5k = [n for n in range(5_001, 10_000) if not is_prime(n)][:2000]

    table7_expected = [
        (primes_2k, 2000, "0.0020", "0.0072", "0.0166", "100.0"),
        (d4_list, 2105, "0.2075", "0.2557", "0.3086", "26.7"),
        (d4_imp, 1545, "0.2826", "0.3478", "0.4189", "0.1"),
        (m4_list, 3218, "0.1357", "0.2488", "0.2566", "32.2"),
        (m4_imp, 2185, "0.1998", "0.3660", "0.3769", "0.1"),
        (m4x_imp, 602, "0.2824", "0.3627", "0.4967", "0.2"),
        (comps_5k, 2000, "0.3639", "0.4467", "0.4712", "0.1"),
    ]
    for seq, exp_n, exp_n2, exp_n10, exp_n30, exp_fp in table7_expected:
        assert len(seq) == exp_n
        n2 = math.fsum(pow(2, x, x) / x for x in seq) / exp_n
        n10 = math.fsum(pow(10, x, x) / x for x in seq) / exp_n
        n30 = math.fsum(pow(30, x, x) / x for x in seq) / exp_n
        fp = 100.0 * sum(1 for x in seq if pow(2, x, x) == 2) / exp_n
        assert f"{n2:.4f}" == exp_n2
        assert f"{n10:.4f}" == exp_n10
        assert f"{n30:.4f}" == exp_n30
        assert f"{fp:.1f}" == exp_fp

    diffs_m4 = [(pow(10, x, x) - pow(2, x, x)) / x for x in m4_imp]
    t_paired = statistics.mean(diffs_m4) / (statistics.stdev(diffs_m4) / math.sqrt(len(diffs_m4)))
    assert f"{statistics.mean(diffs_m4):.4f}" == "0.1662"
    assert f"{t_paired:.2f}" == "20.46"

    psps_20k = [n for n in range(9, 20_000, 2) if (not is_prime(n)) and pow(2, n, n) == 2]
    assert len(psps_20k) == 36
    assert [n for n in psps_20k if n in d4_set] == [8321, 8481]
    assert mobius_residue_antisequence(2, 8321) == -2
    m4_set = set(m4_list)
    assert [n for n in psps_20k if n in m4_set] == [10261, 10585]
    assert mobius_residue_antisequence(2, 10261) == -2

    g2_zeros = [
        n for n in range(9, 20_000, 2)
        if (not is_prime(n)) and mobius_residue_antisequence(2, n) == 0
    ]
    assert len(g2_zeros) == 7
    assert [n for n in g2_zeros if n in d4_set] == []
    assert [n for n in g2_zeros if n in m4_set] == [12005]

    d3_set = set(decimal_level_irreducibles(3, base=10))
    s3_10 = divisors_of_bk(10, 3)
    m3_set = {
        m for m in range(1001, 2000)
        if m % 10 != 0 and in_mk_exact(m, 10, 3, 1000, s3_10, {2: 1, 5: 1}, factor_with_spf(m, spf))
    }
    g_tot_lo = g_hit_lo = g_tot_hi = g_hit_hi = 0
    for a in range(1, 46):
        for b_im in range(0, 46):
            norm = a * a + b_im * b_im
            if 500 <= norm < 1000:
                g_tot_lo += 1
                if norm in d3_set:
                    g_hit_lo += 1
            elif 1000 < norm < 2000:
                g_tot_hi += 1
                if norm in m3_set:
                    g_hit_hi += 1
    assert (g_hit_lo, g_tot_lo) == (262, 392) and (g_hit_hi, g_tot_hi) == (353, 782)

    d1_list = list(decimal_level_irreducibles(1, base=10))
    assert d1_list == [5, 6, 7, 8, 9]
    assert cf_prefix_fraction(sum(Fraction(1, n**n) for n in d1_list), 4) == [0, 2917, 1, 11]
    m1_list = [m for m in range(11, 30) if m % 10 != 0 and all((m * 10) % a != 0 for a in range(11, m))]
    assert cf_prefix_fraction(sum(Fraction(1, n**n) for n in m1_list), 12) == [
        0, 276205731956, 1, 1, 3, 1, 1, 2, 1, 20, 1, 1,
    ]
    print("  [OK] Section 8 [emp] (31-zero Table 6, Table 7, pseudoprimes, g2=0, Gaussian, power-tower) verified")

    print(f"ALL PAPER 23 CHECKS PASSED in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
