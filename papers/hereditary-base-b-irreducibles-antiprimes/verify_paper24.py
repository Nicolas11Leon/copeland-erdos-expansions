#!/usr/bin/env python3
"""Exact deterministic verifier for Paper 24:
Bilateral Near-Unit Barriers, Hereditary Truncatable Trees, Cantor Primorial
Exhaustion, and Bounded-Factorization Antiprimes in Base-b Irreducibles.

Compatible with ceexp backends (stdlib, gmpy2, rust) with bit-identical output.
"""
from __future__ import annotations

import bisect
import math
import time
from collections import Counter, defaultdict
from fractions import Fraction
from heapq import heappop, heappush

import ceexp
from ceexp import _backend, primes_up_to_buffer
from ceexp.generators.composite import iter_coprime_hcns, iter_tau_r_records

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")

PRIMES_8: tuple[int, ...] = (2, 3, 5, 7, 11, 13, 17, 19)


# ---------------------------------------------------------------------------
# Basic arithmetic helpers (deterministic, backend-independent)
# ---------------------------------------------------------------------------
def build_spf(limit: int) -> list[int]:
    spf = list(range(limit + 1))
    for i in range(2, math.isqrt(limit) + 1):
        if spf[i] == i:
            step = i
            start = i * i
            # Preserve smallest prime factor only where unassigned.
            for j in range(start, limit + 1, step):
                if spf[j] == j:
                    spf[j] = i
    return spf


def factor_trial(n: int) -> dict[int, int]:
    pf: dict[int, int] = {}
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            pf[d] = e
        d += 1 if d == 2 else 2
    if n > 1:
        pf[n] = pf.get(n, 0) + 1
    return pf


def factor_spf(n: int, spf: list[int]) -> dict[int, int]:
    pf: dict[int, int] = {}
    while n > 1:
        p = spf[n]
        e = 1
        n //= p
        while n % p == 0:
            n //= p
            e += 1
        pf[p] = e
    return pf


def is_prime_det(n: int) -> bool:
    """Deterministic Miller-Rabin for n < 3.317e24."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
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


def brent_rho(n: int) -> int:
    if (n & 1) == 0:
        return 2
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return p
    for c in range(1, 500):
        y, r, q, m, g = 2, 1, 1, 128, 1
        x = 2
        ys = 2
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = min(m, r - k)
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = (q * abs(x - y)) % n
                g = math.gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
        if 1 < g < n:
            return g
    raise RuntimeError(f"Factorization failed for {n}")


def factor_full(n: int) -> dict[int, int]:
    pf: dict[int, int] = {}
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97):
        if p * p > n:
            break
        while n % p == 0:
            pf[p] = pf.get(p, 0) + 1
            n //= p
    stack = [n] if n > 1 else []
    while stack:
        v = stack.pop()
        if v == 1:
            continue
        if v < 10_000:
            d = 101
            found = False
            while d * d <= v:
                if v % d == 0:
                    stack.append(d)
                    stack.append(v // d)
                    found = True
                    break
                d += 2
            if not found:
                pf[v] = pf.get(v, 0) + 1
        elif is_prime_det(v):
            pf[v] = pf.get(v, 0) + 1
        else:
            d = brent_rho(v)
            stack.append(d)
            stack.append(v // d)
    return pf


def divisors_from_pf(pf: dict[int, int]) -> list[int]:
    divs = [1]
    for p, e in pf.items():
        base = list(divs)
        pk = 1
        for _ in range(e):
            pk *= p
            divs.extend(d * pk for d in base)
    return divs


def tau_from_pf(pf: dict[int, int]) -> int:
    t = 1
    for e in pf.values():
        t *= e + 1
    return t


def omega_big(pf: dict[int, int]) -> int:
    return sum(pf.values())


def balanced_uv(n: int) -> tuple[int, int] | None:
    r = math.isqrt(n)
    for u in range(r, 1, -1):
        if n % u == 0:
            return u, n // u
    return None


def smooth_up_to(ps: list[int] | tuple[int, ...], limit: int) -> list[int]:
    sm = [1]
    for p in ps:
        nxt = list(sm)
        for v in sm:
            pv = v * p
            while pv <= limit:
                nxt.append(pv)
                pv *= p
        sm = nxt
    sm.sort()
    return sm


def primorial(m: int) -> int:
    q = 1
    for p in PRIMES_8[:m]:
        q *= p
    return q


def build_coprime_mask(limit: int, ps: tuple[int, ...]) -> bytearray:
    mask = bytearray(b"\x01") * (limit + 1)
    mask[0] = 0
    for p in ps:
        n_hits = (limit - p) // p + 1
        if n_hits > 0:
            mask[p : limit + 1 : p] = b"\x00" * n_hits
    return mask


def slice_mark_zero(arr: bytearray, offset: int, lo: int, hi: int, step: int) -> None:
    if lo > hi:
        return
    start = ((lo + step - 1) // step) * step
    if start <= hi:
        count = (hi - start) // step + 1
        arr[start - offset : hi + 1 - offset : step] = b"\x00" * count


# ---------------------------------------------------------------------------
# Fast exact membership / bounded-divisor evaluator
# ---------------------------------------------------------------------------
class BaseLevelHelper:
    def __init__(self, b: int, k: int, spf: list[int] | None = None) -> None:
        self.b = b
        self.k = k
        self.B = b**k
        self.spf = spf
        raw = factor_trial(b)
        self.b_primes = tuple(sorted(raw))
        self.B_pf = {p: e * k for p, e in raw.items()}
        self.s_divs_cache: dict[int, list[int]] = {}
        base = sorted(divisors_from_pf(self.B_pf))
        self.s_divs_cache[1] = base

    def get_s_divs(self, s: int) -> list[int]:
        divs = self.s_divs_cache.get(s)
        if divs is not None:
            return divs
        pf = dict(self.B_pf)
        rem = s
        for p in self.b_primes:
            e = 0
            while rem % p == 0:
                rem //= p
                e += 1
            if e:
                pf[p] += e
        divs = sorted(divisors_from_pf(pf))
        self.s_divs_cache[s] = divs
        return divs

    def _split_and_u_pf(self, m: int) -> tuple[int, list[tuple[int, int]]]:
        s = 1
        u = m
        for p in self.b_primes:
            while u % p == 0:
                u //= p
                s *= p
        u_pf: list[tuple[int, int]] = []
        if self.spf is not None and u < len(self.spf):
            spf = self.spf
            rem = u
            while rem > 1:
                p = spf[rem]
                e = 1
                rem //= p
                while rem % p == 0:
                    rem //= p
                    e += 1
                u_pf.append((p, e))
        else:
            u_pf = sorted(factor_full(u).items())
        return s, u_pf

    def in_dk(self, m: int) -> bool:
        B = self.B
        if m <= 0 or m >= B:
            return False
        c = B - m
        if (c * c) // 4 < m:
            return True
        if m * self.b_primes[0] > B and all(m % p != 0 for p in self.b_primes) and is_prime_det(m):
            return True
        s, u_pf = self._split_and_u_pf(m)
        s_divs = self.get_s_divs(s)
        u_divs = [1]
        for p, e in u_pf:
            base = list(u_divs)
            pk = 1
            for _ in range(e):
                pk *= p
                u_divs.extend(d * pk for d in base)
        br = bisect.bisect_right
        hi_m1 = B - 1
        for du in u_divs:
            if (hi_m1 // du) > (m // du):
                if br(s_divs, hi_m1 // du) > br(s_divs, m // du):
                    return False
        return True

    def in_mk(self, m: int) -> bool:
        B = self.B
        if m <= B:
            return False
        c = m - B
        if ((c - 1) * (c - 1)) // 4 < B:
            return True
        s, u_pf = self._split_and_u_pf(m)
        s_divs = self.get_s_divs(s)
        u_divs = [1]
        for p, e in u_pf:
            base = list(u_divs)
            pk = 1
            for _ in range(e):
                pk *= p
                u_divs.extend(d * pk for d in base)
        br = bisect.bisect_right
        hi_m1 = m - 1
        for du in u_divs:
            if (hi_m1 // du) > (B // du):
                if br(s_divs, hi_m1 // du) > br(s_divs, B // du):
                    return False
        return True

    def tau_k(self, m: int, min_needed: int = 0) -> int:
        B = self.B
        lo = m if m < B else B
        hi = B if m < B else m
        if hi - lo <= 1:
            return 0 if min_needed <= 0 else -1
        if min_needed > 0 and (hi - lo - 1) < min_needed:
            return -1
        s, u_pf = self._split_and_u_pf(m)
        s_divs = self.get_s_divs(s)
        u_tau = 1
        for _, e in u_pf:
            u_tau *= e + 1
        excl = 2 if lo == 1 else 4
        if min_needed > 0 and len(s_divs) * u_tau - excl < min_needed:
            return -1
        if not u_pf:
            return bisect.bisect_left(s_divs, hi) - bisect.bisect_right(s_divs, lo)
        u_divs = [1]
        for p, e in u_pf:
            base = list(u_divs)
            pk = 1
            for _ in range(e):
                pk *= p
                u_divs.extend(d * pk for d in base)
        br = bisect.bisect_right
        hi_m1 = hi - 1
        cnt = 0
        for du in u_divs:
            a_lo = lo // du
            a_hi = hi_m1 // du
            if a_hi > a_lo:
                cnt += br(s_divs, a_hi) - br(s_divs, a_lo)
        return cnt

    def tau_k_and_total(self, m: int) -> tuple[int, int, dict[int, int]]:
        pf_m = factor_full(m)
        pf_tot = dict(self.B_pf)
        for p, e in pf_m.items():
            pf_tot[p] = pf_tot.get(p, 0) + e
        return self.tau_k(m, 0), tau_from_pf(pf_tot), pf_m


def in_dk10_big(m: int, k: int) -> bool:
    """Exact membership test m in D_k^(10) for arbitrary k."""
    B = 10**k
    if m <= 0 or m >= B:
        return False
    c = B - m
    if (c * c) // 4 < m:
        return True
    if (m % 2 != 0 and m % 5 != 0) and 2 * m > B and is_prime_det(m):
        return True
    fm = factor_full(m)
    a = fm.pop(2, 0) + k
    b = fm.pop(5, 0) + k
    pow5: list[int] = []
    p5 = 1
    for _ in range(b + 1):
        if p5 >= B:
            break
        pow5.append(p5)
        p5 *= 5
    for d in divisors_from_pf(fm):
        if d >= B:
            continue
        for p5v in pow5:
            bv = d * p5v
            if bv >= B:
                break
            i = (m // bv).bit_length()
            if i <= a and (bv << i) < B:
                return False
    return True


def exact_max_tau_k_dfs(
    b: int,
    k: int,
    lo_m: int,
    hi_m: int,
    seed_tau: int,
    seed_ms: list[int],
    primes_buf: list[int],
) -> tuple[int, list[int], int]:
    """Exact proven global maximum of tau_k^(b)(m) for lo_m <= m <= hi_m, b !| m."""
    assert lo_m >= 2
    B = b**k
    raw_bpf = factor_trial(b)
    b_primes = sorted(raw_bpf)
    b_set = set(b_primes)
    B_pf = {p: e * k for p, e in raw_bpf.items()}

    smooth_list: list[tuple[int, dict[int, int]]] = []

    def gen_smooth(idx: int, cur_s: int, cur_pf: dict[int, int]) -> None:
        if idx == len(b_primes):
            smooth_list.append((cur_s, dict(cur_pf)))
            return
        p = b_primes[idx]
        val = cur_s
        e = 0
        while val <= hi_m:
            if e:
                cur_pf[p] = e
            gen_smooth(idx + 1, val, cur_pf)
            val *= p
            e += 1
        cur_pf.pop(p, None)

    gen_smooth(0, 1, {})
    cop_primes = [p for p in primes_buf if p not in b_set]
    log_cop = [math.log(p) for p in cop_primes]
    n_primes = len(cop_primes)
    s_divs_cache: dict[int, list[int]] = {}

    def s_tau_of(s_pf: dict[int, int]) -> int:
        t = 1
        for p, e in B_pf.items():
            t *= e + s_pf.get(p, 0) + 1
        return t

    def eval_tk(m: int, s: int, s_pf: dict[int, int], u_pf: list[tuple[int, int]]) -> int:
        s_divs = s_divs_cache.get(s)
        if s_divs is None:
            tot_pf = dict(B_pf)
            for p, e in s_pf.items():
                tot_pf[p] = tot_pf.get(p, 0) + e
            s_divs = sorted(divisors_from_pf(tot_pf))
            s_divs_cache[s] = s_divs
        lo = m if m < B else B
        hi = B if m < B else m
        if hi - lo <= 1:
            return 0
        if not u_pf:
            return bisect.bisect_left(s_divs, hi) - bisect.bisect_right(s_divs, lo)
        u_divs = [1]
        for p, e in u_pf:
            base = list(u_divs)
            pk = 1
            for _ in range(e):
                pk *= p
                u_divs.extend(d * pk for d in base)
        br = bisect.bisect_right
        hi_m1 = hi - 1
        cnt = 0
        for du in u_divs:
            a_lo = lo // du
            a_hi = hi_m1 // du
            if a_hi > a_lo:
                cnt += br(s_divs, a_hi) - br(s_divs, a_lo)
        return cnt

    smooth_list.sort(key=lambda x: (-s_tau_of(x[1]), x[0]))
    best_tau = seed_tau
    best_ms = list(seed_ms)
    checked = 0

    for s, s_pf in smooth_list:
        s_tau = s_tau_of(s_pf)
        u_max = hi_m // s
        u_min = (lo_m + s - 1) // s
        if u_max < u_min:
            continue
        cur_u_pf: list[tuple[int, int]] = []

        def dfs(idx: int, u: int, tau_u: int) -> None:
            nonlocal best_tau, best_ms, checked
            req_tot = best_tau + 4
            if u >= u_min and s_tau * tau_u >= req_tot:
                m = s * u
                if m % b != 0:
                    checked += 1
                    tk = eval_tk(m, s, s_pf, cur_u_pf)
                    if tk > best_tau:
                        best_tau = tk
                        best_ms = [m]
                    elif tk == best_tau and m not in best_ms:
                        best_ms.append(m)
            rem = u_max // u
            if idx >= n_primes or cop_primes[idx] > rem:
                return
            need = (best_tau + 4 + s_tau * tau_u - 1) // (s_tau * tau_u)
            if need > 1:
                p0 = cop_primes[idx]
                max_e = int(math.log(rem) / log_cop[idx])
                if p0 ** (max_e + 1) <= rem:
                    max_e += 1
                if (1 << max_e) < need:
                    return
                e_min = (need - 1).bit_length()
                if p0**e_min > rem:
                    return
            for j in range(idx, n_primes):
                pj = cop_primes[j]
                if pj > rem:
                    break
                if need > 1:
                    max_e = int(math.log(rem) / log_cop[j])
                    if pj ** (max_e + 1) <= rem:
                        max_e += 1
                    if (1 << max_e) < need:
                        break
                pe = pj
                e = 1
                while pe <= rem:
                    cur_u_pf.append((pj, e))
                    dfs(j + 1, u * pe, tau_u * (e + 1))
                    cur_u_pf.pop()
                    if pe > rem // pj:
                        break
                    pe *= pj
                    e += 1

        dfs(0, 1, 1)

    best_ms.sort()
    return best_tau, best_ms, checked


# ---------------------------------------------------------------------------
# Section 2: Bilateral Near-Unit Barriers
# ---------------------------------------------------------------------------
def verify_section_2(spf: list[int]) -> None:
    n_comp = 0
    n_prime = 0
    for b in range(2, 31):
        for k in range(1, 8):
            N = b**k
            if N > 120_000:
                continue
            hlp = BaseLevelHelper(b, k, spf)
            uv = balanced_uv(N)
            # Below 1: exact largest failure
            fail_lo = None
            for m in range(N - 1, 0, -1):
                if not hlp.in_dk(m):
                    fail_lo = m
                    break
            # Above 1: exact smallest failure
            lim_hi = N + (uv[0] + uv[1] + 5 if uv else N + 5)
            fail_hi = None
            for m in range(N + 1, lim_hi):
                if not hlp.in_mk(m):
                    fail_hi = m
                    break
            if uv is None:
                n_prime += 1
                assert k == 1 and is_prime_det(b)
                assert fail_lo is None
                assert fail_hi == 2 * (b + 1), f"prime fail b={b}: {fail_hi}"
            else:
                n_comp += 1
                u, v = uv
                assert fail_lo == (u - 1) * (v - 1), f"below mismatch b={b}, k={k}: {fail_lo}"
                assert fail_hi == (u + 1) * (v + 1), f"above mismatch b={b}, k={k}: {fail_hi}"
    assert (n_comp, n_prime) == (113, 10)

    # Square-level sharpness check at b=10, k=4 (N=10000, r=100)
    hlp10_4 = BaseLevelHelper(10, 4, spf)
    assert not hlp10_4.in_dk(9801)
    assert all(hlp10_4.in_dk(m) for m in range(9802, 10_000))
    assert all(hlp10_4.in_mk(m) for m in range(10_001, 10_201))
    assert not hlp10_4.in_mk(10_201)

    # Remark: b=6, k=1 ungraded m_+^* = 12 divisible by 6
    hlp6_1 = BaseLevelHelper(6, 1, spf)
    assert all(hlp6_1.in_mk(m) for m in range(7, 12))
    assert not hlp6_1.in_mk(12)

    print("  [OK] Sec 2: Bilateral barriers (113 composite + 10 prime, 0 mismatches), square b=10,k=4 (9801/10201), b=6,k=1 m+*=12")


# ---------------------------------------------------------------------------
# Section 3: Hereditary Truncatable Trees & omega(b) Dichotomy
# ---------------------------------------------------------------------------
def verify_section_3(spf: list[int]) -> None:
    # 3A. Exponential finite-level growth |T_k^(b)| >= b^{floor(k/2)} (spot check incl. b=2,k=2)
    for b in (2, 3, 4, 5, 6, 10):
        for k in range(1, 8):
            if b**k > 50_000:
                continue
            hlps = {j: BaseLevelHelper(b, j, spf) for j in range(1, k + 1)}
            pref_len = (k + 1) // 2
            rem_len = k - pref_len
            start = (b**pref_len - 1) * (b**rem_len)
            end = b**k
            assert end - start == b ** (k // 2)
            for m in range(start, end):
                for j in range(1, k + 1):
                    assert hlps[j].in_dk(m // (b ** (k - j)))

    # 3B. omega(b) = 1 prime-power zero-extension bijection (Thm 3.4(a)) & coprime identity (Prop 5.2)
    def ilog_int(n: int, p: int) -> int:
        acc = 0
        while n >= p:
            n //= p
            acc += 1
        return acc

    pp_checks = 0
    for p in (2, 3, 5, 7):
        for K in range(1, 14):
            B = p**K
            if B > 2500:
                break
            hlp_r = BaseLevelHelper(p, K)
            hlp_k = BaseLevelHelper(p, K + 1)
            for m in range(1, B):
                tk_m = hlp_r.tau_k(m, 0)
                assert tk_m == hlp_k.tau_k(p * m, 0)
                if m % p != 0:
                    ds = divisors_from_pf(factor_trial(m))
                    assert tk_m == (K - 1) * len(ds) - 2 * sum(ilog_int(d, p) for d in ds)
                pp_checks += 1
    assert pp_checks == 10_927

    # Unconditional infinite family m = b^r - 1 and prime nodes in T_inf^(p^e)
    for b, p in ((2, 2), (3, 3), (4, 2), (5, 5), (9, 3)):
        for r in range(1, 4):
            m0 = b**r - 1
            for k in range(r, 7):
                assert BaseLevelHelper(b, k).in_dk(m0 * (b ** (k - r)))
        q = next(x for x in range((b * b) // p + 1, b * b) if is_prime_det(x))
        assert q != p
        for k in range(2, 9):
            hlp = BaseLevelHelper(b, k)
            assert hlp.in_dk(q * (b ** (k - 2)))

    # 3C. omega(b) >= 2 terminating rational killers (explicit u, v witnesses)
    # x = 9/10 in b=10: 2^4=16, 5^2=25 -> 25/2^5? Need 0.9 < p2^v/p1^u < 1: 5^4/2^10 = 625/1024 = 0.61;
    # Use 3-smooth/10-smooth: 5^1/2^2=1.25, 2^4/5^2=16/25=0.64, 5^3/2^7 = 125/128 = 0.9765625 > 0.9!
    assert Fraction(9, 10) < Fraction(5**3, 2**7) < Fraction(1, 1)
    assert not BaseLevelHelper(10, 8).in_dk(9 * 10**7)  # r + max(3,7) = 1 + 7 = 8
    # x = 5/6 in b=6: 3^2/2^4=9/16=0.5625, 2^5/3^3=32/27>1, 2^3/3^2=8/9 = 0.888... > 5/6!
    assert Fraction(5, 6) < Fraction(2**3, 3**2) < Fraction(1, 1)
    assert not BaseLevelHelper(6, 4).in_dk(5 * 6**3)  # r + max(3,2) = 1 + 3 = 4
    # x = 14/15 in b=15: 3^5/5^3=243/125>1, 5^4/3^6=625/729, 3^13/5^9=1594323/1953125,
    # simpler: 3^2 * 5^-1? 5^2/3^3 = 25/27 = 0.9259, 3^7/5^5 = 2187/3125, 5^1/3^2, 3^12/5^8,
    # find exact minimal (u, v) for 14/15:
    found_15 = None
    for s_uv in range(1, 40):
        for p1, p2 in ((3, 5), (5, 3)):
            for u in range(1, s_uv):
                v = s_uv - u
                if Fraction(14, 15) < Fraction(p2**v, p1**u) < Fraction(1, 1):
                    found_15 = (p1, u, p2, v)
                    break
            if found_15:
                break
        if found_15:
            break
    assert found_15 == (5, 13, 3, 19), f"got {found_15}"
    # Verify exact killer d = (15^k / 5^13) * 3^19 at k = 1 + 19 = 20 divides 14 * 15^39
    d15 = (15**20 // 5**13) * 3**19
    assert 14 * 15**19 < d15 < 15**20 and (14 * 15**39) % d15 == 0

    # 3D. Exact T_k^(10) full and >=0.7 subtree counts
    d1_10 = [m for m in range(1, 10) if BaseLevelHelper(10, 1, spf).in_dk(m)]
    assert d1_10 == [5, 6, 7, 8, 9]

    def tree_layers(roots: list[int], d_lo: int, max_k: int) -> tuple[list[int], list[int]]:
        cur = list(roots)
        out_full = [len(cur)]
        out_ge7 = [sum(1 for x in cur if x >= 7)]
        for k in range(2, max_k + 1):
            hlp = BaseLevelHelper(10, k, spf) if k <= 5 else None
            nxt: list[int] = []
            for x in cur:
                for d in range(d_lo, 10):
                    cand = x * 10 + d
                    ok = hlp.in_dk(cand) if hlp is not None else in_dk10_big(cand, k)
                    if ok:
                        nxt.append(cand)
            cur = nxt
            out_full.append(len(cur))
            thr = 7 * (10 ** (k - 1))
            out_ge7.append(sum(1 for x in cur if x >= thr))
        return out_full, out_ge7

    full_19, ge7_19 = tree_layers([5, 6, 7, 8, 9], 1, 6)
    assert full_19 == [5, 32, 180, 1022, 6034, 37155]
    assert ge7_19 == [3, 24, 158, 978, 5962, 37082]
    full_09, ge7_09 = tree_layers([5, 6, 7, 8, 9], 0, 5)
    assert full_09 == [5, 36, 226, 1398, 9044]
    assert ge7_09 == [3, 27, 199, 1337, 8939]

    # 3E. Exact subtree evolution for d1=5, 6, 7 {1..9} and d1=7 {0..9}
    def subtree(root: int, d_lo: int, max_k: int) -> tuple[list[int], list[int]]:
        cur = [root]
        cnts = [1]
        last_nonempty = [root]
        for k in range(2, max_k + 1):
            nxt = [x * 10 + d for x in cur for d in range(d_lo, 10) if in_dk10_big(x * 10 + d, k)]
            cnts.append(len(nxt))
            if nxt:
                last_nonempty = nxt
            cur = nxt
            if not cur:
                break
        return cnts, last_nonempty

    c5, l5 = subtree(5, 1, 14)
    assert c5 == [1, 4, 8, 15, 22, 23, 21, 15, 10, 9, 3, 1, 1, 0]
    assert l5 == [5869399183397]
    c6, l6 = subtree(6, 1, 16)
    assert c6 == [1, 4, 14, 29, 50, 50, 56, 36, 32, 23, 9, 5, 3, 1, 1, 0]
    assert l6 == [655399466398913]
    c7, _ = subtree(7, 1, 14)
    assert c7 == [1, 7, 29, 85, 176, 297, 422, 536, 585, 607, 503, 457, 357, 250]

    # Greedy minimal extinction checks
    for start, d_lo, exp_len, exp_die, exp_str in (
        (7, 0, 7, 8, "7010230"),
        (7, 1, 6, 7, "715151"),
        (8, 1, 13, 14, "8212171714444"),
    ):
        m = start
        digs = [start]
        died = None
        for k in range(2, 20):
            kids = [g for g in range(d_lo, 10) if in_dk10_big(m * 10 + g, k)]
            if not kids:
                died = k
                break
            m = m * 10 + kids[0]
            digs.append(kids[0])
        assert len(digs) == exp_len and died == exp_die and "".join(map(str, digs)) == exp_str

    # 3F. Base-2 full tree T_k^(2) for k=2..15
    exp_t2 = [
        (2, 2, 1, 1), (3, 4, 2, 2), (4, 7, 3, 2), (5, 13, 6, 4),
        (6, 22, 9, 5), (7, 39, 17, 9), (8, 69, 30, 12), (9, 121, 52, 23),
        (10, 211, 90, 35), (11, 376, 165, 57), (12, 666, 290, 86),
        (13, 1190, 524, 140), (14, 2139, 949, 240), (15, 3838, 1699, 396),
    ]
    layer = [1]
    for k, e_tot, e_odd, e_op in exp_t2:
        hlp = BaseLevelHelper(2, k, spf)
        layer = [2 * x + d for x in layer for d in (0, 1) if hlp.in_dk(2 * x + d)]
        odds = sum(1 for x in layer if x & 1)
        op = sum(1 for x in layer if (x & 1) and is_prime_det(x))
        assert (len(layer), odds, op) == (e_tot, e_odd, e_op)

    # 3G. Angell-Godwin base-10 right-truncatable primes, theta*(10) = 11/16,
    # finite-level theta_j(b) converse (Prop 3.5(b)), and Remark 3.6 counterexamples
    sm10 = smooth_up_to((2, 5), 10_000)
    best_th10 = Fraction(1, 1)
    for u, v in zip(sm10, sm10[1:]):
        p = u + 1
        while p < v and not is_prime_det(p):
            p += 1
        if p < v and Fraction(p, v) < best_th10:
            best_th10 = Fraction(p, v)
    assert best_th10 == Fraction(11, 16)

    def finite_theta_j(b: int, j: int) -> Fraction:
        B = b**j
        b_pf = factor_trial(b)
        b_ps = tuple(sorted(b_pf))
        s_divs = sorted(divisors_from_pf({p: e * j for p, e in b_pf.items()}))
        best = Fraction(1, 1)
        for cand in range(2, math.isqrt(B - 1) + 1):
            if any(cand % p == 0 for p in b_ps) or not is_prime_det(cand):
                continue
            nxt_s = s_divs[bisect.bisect_right(s_divs, cand)]
            ratio = Fraction(cand, nxt_s)
            if ratio < best:
                best = ratio
        return best

    for b in (6, 10, 18, 26):
        p1 = min(factor_trial(b))
        for j in range(1, 5):
            B = b**j
            if B > 5_000:
                break
            th_j = finite_theta_j(b, j)
            hlp = BaseLevelHelper(b, j, spf)
            lo_m = B // p1 + 1
            hi_m = (th_j.numerator * B - 1) // th_j.denominator
            for m in range(lo_m, hi_m + 1):
                if math.gcd(m, b) == 1 and hlp.in_dk(m):
                    assert is_prime_det(m), f"theta_j failed at b={b}, j={j}, m={m}"

    # Counterexample 1: b=26, k=1, m=15 (theta*(26) = 5/8, theta_1(26) = 3/13)
    th26, _, _, _, _, _ = certify_mirror_box((2, 13))
    assert th26 == Fraction(5, 8)
    assert finite_theta_j(26, 1) == Fraction(3, 13) < th26
    assert math.gcd(15, 26) == 1 and not is_prime_det(15)
    assert 13 < 15 and 15 * 8 < 5 * 26
    assert BaseLevelHelper(26, 1).in_dk(15)
    assert all((15 * 26) % a != 0 for a in range(16, 26))

    # Counterexample 2: two-prefix witness b=18, k=2 (13 and 247 = 13*19, theta*(18) = 37/48)
    th18, _, _, _, _, _ = certify_mirror_box((2, 3))
    assert th18 == Fraction(37, 48)
    assert 247 == 13 * 18 + 13 and 247 == 13 * 19
    assert math.gcd(13, 18) == 1 and math.gcd(247, 18) == 1 and not is_prime_det(247)
    assert 9 < 13 and 13 * 48 < 37 * 18
    assert 162 < 247 and 247 * 48 < 37 * 324
    assert BaseLevelHelper(18, 1).in_dk(13) and BaseLevelHelper(18, 2).in_dk(247)
    assert all((13 * 18) % a != 0 for a in range(14, 18))
    assert all((247 * 324) % a != 0 for a in range(248, 324))

    rtp_layer = [2, 3, 5, 7]
    all_rtp = list(rtp_layer)
    for _ in range(2, 10):
        rtp_layer = [p * 10 + d for p in rtp_layer for d in (1, 3, 7, 9) if is_prime_det(p * 10 + d)]
        all_rtp.extend(rtp_layer)
        if not rtp_layer:
            break
    assert len(all_rtp) == 83 and max(all_rtp) == 73939133
    rtp_in_t = [p for p in all_rtp if all(in_dk10_big(int(str(p)[:j]), j) for j in range(1, len(str(p)) + 1))]
    rtp_d5 = [p for p in rtp_in_t if str(p)[0] == "5"]
    rtp_d7 = [p for p in rtp_in_t if str(p)[0] == "7"]
    assert len(rtp_in_t) == 36 and len(rtp_d5) == 12 and len(rtp_d7) == 24
    assert max(rtp_d5) == 59393339 and max(rtp_d7) == 73939133
    assert all(
        10**j <= 2 * int(str(p)[:j]) and 16 * int(str(p)[:j]) < 11 * (10**j)
        for p in rtp_d5
        for j in range(1, len(str(p)) + 1)
    )
    print("  [OK] Sec 3: Exp growth, omega(b) + pp bijection (10927 checks), T_k^(10), T_k^(2), 36/83 AG77, theta_j + 2 counterex")


# ---------------------------------------------------------------------------
# Section 4: Cantor Primorial Exhaustion P_2# .. P_8#
# ---------------------------------------------------------------------------
def certify_mirror_box(ps: tuple[int, ...]) -> tuple[Fraction, tuple[int, int], int, Fraction, tuple[int, int], int]:
    p1 = ps[0]
    heap = [1]
    seen = {1}
    smooth: list[int] = []
    best_l = Fraction(1, 1)
    wit_l = (0, 0)
    best_r = Fraction(1, 1)
    wit_r = (0, 0)
    checked = 0
    box_l: int | None = None
    box_r: int | None = None
    while len(smooth) < 500_000:
        for _ in range(10):
            v = heappop(heap)
            smooth.append(v)
            for p in ps:
                nv = v * p
                if nv not in seen:
                    seen.add(nv)
                    heappush(heap, nv)
        while checked + 1 < len(smooth):
            u, v = smooth[checked], smooth[checked + 1]
            checked += 1
            if v - u == 1:
                continue
            c_lo = u + 1
            while c_lo < v and any(c_lo % p == 0 for p in ps):
                c_lo += 1
            c_hi = v - 1
            while c_hi > u and any(c_hi % p == 0 for p in ps):
                c_hi -= 1
            if c_lo < v:
                cand_l = Fraction(c_lo, v)
                if cand_l < best_l:
                    best_l, wit_l = cand_l, (c_lo, v)
            if c_hi > u:
                cand_r = Fraction(c_hi, u)
                if cand_r > best_r:
                    best_r, wit_r = cand_r, (c_hi, u)
        if box_l is None or box_r is None:
            max_v = smooth[-1]
            if box_l is None:
                j = len(smooth) - 2
                while j >= 0 and smooth[j] >= max_v // p1:
                    if Fraction(smooth[j], smooth[j + 1]) < best_l:
                        break
                    j -= 1
                safe_from = smooth[j + 1] if j + 1 < len(smooth) else max_v
                if safe_from * p1 <= max_v:
                    box_l = safe_from
            if box_r is None:
                j = len(smooth) - 2
                while j >= 0 and smooth[j] >= max_v // p1:
                    if Fraction(smooth[j + 1], smooth[j]) > best_r:
                        break
                    j -= 1
                safe_from = smooth[j + 1] if j + 1 < len(smooth) else max_v
                if safe_from * p1 <= max_v:
                    box_r = safe_from
        if box_l is not None and box_r is not None:
            return best_l, wit_l, box_l, best_r, wit_r, box_r
    raise RuntimeError(f"Mirror box failed for {ps}")


def verify_section_4() -> None:
    expected_mirrors = {
        2: (Fraction(37, 48), 48, Fraction(47, 36), 48),
        3: (Fraction(13, 15), 40, Fraction(7, 6), 40),
        4: (Fraction(11, 12), 81, Fraction(11, 10), 40),
        5: (Fraction(37, 40), 44, Fraction(13, 12), 44),
        6: (Fraction(17, 18), 88, Fraction(17, 16), 60),
        7: (Fraction(37, 39), 102, Fraction(19, 18), 64),
        8: (Fraction(23, 24), 102, Fraction(23, 22), 78),
    }
    # Non-invariance example cited in proof of Thm 4.1 (S_inf(6))
    sm6_small = smooth_up_to((2, 3), 30)
    assert max(s for s in sm6_small if s < 5) == 4
    assert max(s for s in sm6_small if s < 10) == 9
    assert min(s for s in sm6_small if s > 13) == 16
    assert min(s for s in sm6_small if s > 26) == 27

    # Domain separation witness (Remark rem:domain-separation): b = 273 = 3 * 7 * 13
    assert 273 == 3 * 7 * 13
    sm273 = smooth_up_to((3, 7, 13), 63)
    assert sm273 == [1, 3, 7, 9, 13, 21, 27, 39, 49, 63]
    tail_ratios_273 = [Fraction(u, v) for u, v in zip(sm273, sm273[1:]) if 21 <= u < 63]
    assert min(tail_ratios_273) == Fraction(9, 13) > Fraction(2, 3)
    prime_ratios_273 = [
        (m, Fraction(m, sm273[bisect.bisect_right(sm273, m)]))
        for m in range(2, 21)
        if math.gcd(m, 273) == 1 and is_prime_det(m)
    ]
    min_prime_273 = min(r for _, r in prime_ratios_273)
    assert min_prime_273 == Fraction(2, 3)
    assert [m for m, r in prime_ratios_273 if r == min_prime_273] == [2]
    cop_ratios_273 = [
        (m, Fraction(m, sm273[bisect.bisect_right(sm273, m)]))
        for m in range(2, 21)
        if math.gcd(m, 273) == 1
    ]
    min_cop_273 = min(r for _, r in cop_ratios_273)
    assert min_cop_273 == Fraction(4, 7) < min_prime_273
    assert [m for m, r in cop_ratios_273 if r == min_cop_273] == [4]

    mirrors: dict[int, tuple[Fraction, Fraction]] = {}
    left_wits: list[int] = []
    right_wits: list[int] = []
    for k in range(2, 9):
        ps = PRIMES_8[:k]
        Q_k = primorial(k)
        tl, wl, bl, tr, wr, br = certify_mirror_box(ps)
        assert (tl, bl, tr, br) == expected_mirrors[k], f"P_{k}# mirror mismatch: {(tl, bl, tr, br)}"
        # Explicitly confirm witnesses lie strictly in [2, L) and are coprime to Q,
        # and confirm every consecutive smooth gap in [L, 2L] encloses tl / tr.
        assert 2 <= wl[0] < bl and math.gcd(wl[0], Q_k) == 1 and Fraction(wl[0], wl[1]) == tl
        assert 2 <= wr[0] < br and math.gcd(wr[0], Q_k) == 1 and Fraction(wr[0], wr[1]) == tr
        left_wits.append(wl[0])
        right_wits.append(wr[0])
        sm_box = smooth_up_to(ps, 2 * max(bl, br))
        assert bl in sm_box and (2 * bl) in sm_box and br in sm_box and (2 * br) in sm_box
        for u, v in zip(sm_box, sm_box[1:]):
            if bl <= u < 2 * bl:
                assert Fraction(u, v) >= tl
            if br <= u < 2 * br:
                assert Fraction(v, u) <= tr
        mirrors[k] = (tl, tr)
        print(f"  [mirror] P_{k}#: theta*={tl} (wit {wl[0]}/{wl[1]}, box_L={bl}), Theta*={tr} (wit {wr[0]}/{wr[1]}, box_R={br})")
    assert left_wits == [37, 13, 11, 37, 17, 37, 23]
    assert all(is_prime_det(w) for w in left_wits)
    assert right_wits == [47, 7, 11, 13, 17, 19, 23]
    assert all(is_prime_det(w) for w in right_wits)

    # Prime sieve up to 2 * P_8# via ceexp
    max_q = primorial(8)
    primes_buf = primes_up_to_buffer(2 * max_q)
    assert len(primes_buf) == 1_234_841
    prime_flag = bytearray(2 * max_q + 1)
    for p in primes_buf:
        prime_flag[p] = 1

    # Expected Model A & Model B left/right tables
    exp_left = {
        2: (1, 1, 0, 0, Fraction(1, 1), 1, 0, 0, None, None),
        3: (4, 4, 0, 0, Fraction(1, 1), 4, 0, 0, None, None),
        4: (19, 21, 2, 1, Fraction(11, 14), 20, 1, 0, 187, 209),
        5: (152, 172, 20, 6, Fraction(23, 30), 156, 4, 0, 1817, 2257),
        6: (1493, 1729, 236, 109, Fraction(43, 55), 1510, 17, 0, 23521, 29839),
        7: (19865, 22344, 2479, 610, Fraction(43, 51), 19981, 116, 0, 431591, 506777),
        8: (307341, 340395, 33054, 8337, Fraction(43, 51), 308031, 690, 0, 8178901, 9653249),
    }
    exp_right = {
        2: (2, 2, 0, 0, 2, 0, 0, None, None),
        3: (7, 7, 0, 0, 7, 0, 0, None, None),
        4: (35, 37, 2, 1, 36, 1, 0, 247, 221),
        5: (280, 307, 27, 14, 285, 5, 0, 2987, 2369),
        6: (2814, 3054, 240, 105, 2831, 17, 0, 37981, 30337),
        7: (37720, 40194, 2474, 568, 37829, 109, 0, 571003, 514601),
        8: (588812, 620359, 31547, 5510, 589500, 688, 0, 10854227, 9765709),
    }
    exp_omega_l = {4: (2, 0), 5: (19, 1), 6: (223, 13), 7: (2276, 203)}
    exp_nogap = {4: (3, 1), 5: (83, 8), 6: (1276, 65), 7: (22181, 690), 8: (405403, 8040)}

    def run_sieve(Q: int, ps: tuple[int, ...], divs: list[int], mask: bytearray, tl: Fraction, tr: Fraction, cnt_om: bool, full: bool = False) -> dict[str, int | None]:
        # Cofactors e = m / t with t >= 2. Model A only needs e <= isqrt; Model B (full=True) needs every
        # coprime cofactor, since a reduction m < t s < Q with s smooth may pair a small t with a large s.
        pk = ps[-1]
        half_q = Q // 2
        two_q = 2 * Q
        off_l = half_q + 1
        off_r = Q + 1
        surv_l = bytearray(mask[off_l:Q])
        for t in range(pk + 1, ((Q - 1) // 2 if full else math.isqrt(Q)) + 1):
            if not mask[t]:
                continue
            idx = bisect.bisect_right(divs, t)
            if idx < len(divs):
                u = divs[idx]
                slice_mark_zero(surv_l, off_l, max(off_l, 2 * t), min(Q - 1, (Q * t - 1) // u), t)
        surv_r = bytearray(mask[off_r:two_q])
        for t in range(pk + 1, (Q - 1 if full else math.isqrt(two_q)) + 1):
            if not mask[t]:
                continue
            idx = bisect.bisect_left(divs, t) - 1
            if idx >= 0:
                u = divs[idx]
                slice_mark_zero(surv_r, off_r, max(off_r, 2 * t, (Q * t) // u + 1), two_q - 1, t)
        i_lo = bisect.bisect_right(primes_buf, half_q)
        i_mid = bisect.bisect_left(primes_buf, Q)
        i_hi = bisect.bisect_left(primes_buf, two_q)
        pi_l = i_mid - i_lo
        pi_r = i_hi - i_mid
        split_l = (tl.numerator * Q - 1) // tl.denominator
        idx_sl = max(0, min(len(surv_l), split_l + 1 - off_l))
        pi_l_bel = bisect.bisect_right(primes_buf, split_l) - i_lo
        tot_l = surv_l.count(1)
        imp_l_bel = surv_l[:idx_sl].count(1) - pi_l_bel
        split_r = (tr.numerator * Q) // tr.denominator
        idx_sr = max(0, min(len(surv_r), split_r + 1 - off_r))
        pi_r_in = bisect.bisect_right(primes_buf, split_r) - i_mid
        tot_r = surv_r.count(1)
        imp_r_abv = surv_r[idx_sr:].count(1) - (pi_r - pi_r_in)
        first_l = None
        semi_l = 0
        high_l = 0
        pos = surv_l.find(1, 0)
        while pos != -1:
            m = off_l + pos
            if not prime_flag[m]:
                if first_l is None:
                    first_l = m
                    if not cnt_om:
                        break
                if cnt_om:
                    mm = m
                    cnt = 0
                    for p in primes_buf:
                        if p * p > mm:
                            break
                        if p <= pk:
                            continue
                        while mm % p == 0:
                            cnt += 1
                            mm //= p
                            if cnt > 2:
                                break
                        if cnt > 2:
                            break
                    if mm > 1:
                        cnt += 1
                    if cnt == 2:
                        semi_l += 1
                    else:
                        high_l += 1
            pos = surv_l.find(1, pos + 1)
        last_r = None
        pos = surv_r.rfind(1)
        while pos != -1:
            m = off_r + pos
            if not prime_flag[m]:
                last_r = m
                break
            pos = surv_r.rfind(1, 0, pos)
        return {
            "pi_l": pi_l, "tot_l": tot_l, "imp_l": tot_l - pi_l, "imp_l_bel": imp_l_bel,
            "first_l": first_l, "semi_l": semi_l, "high_l": high_l,
            "pi_r": pi_r, "tot_r": tot_r, "imp_r": tot_r - pi_r, "imp_r_abv": imp_r_abv,
            "last_r": last_r,
        }

    for k in range(2, 9):
        ps = PRIMES_8[:k]
        Q = primorial(k)
        tl, tr = mirrors[k]
        mask = build_coprime_mask(2 * Q, ps)
        q_divs = sorted(divisors_from_pf({p: 1 for p in ps}))
        th_sf = Fraction(1, 1)
        for t in range(ps[-1] + 1, math.isqrt(Q) + 1):
            if not mask[t]:
                continue
            idx = bisect.bisect_right(q_divs, t)
            if idx < len(q_divs):
                cand = Fraction(t, q_divs[idx])
                if cand < th_sf:
                    th_sf = cand
        ra = run_sieve(Q, ps, q_divs, mask, tl, tr, cnt_om=(4 <= k <= 7))
        sm = smooth_up_to(ps, 2 * Q)
        rb = run_sieve(Q, ps, sm, mask, tl, tr, cnt_om=False, full=True)
        assert (
            ra["pi_l"], ra["tot_l"], ra["imp_l"], ra["imp_l_bel"], th_sf,
            rb["tot_l"], rb["imp_l"], rb["imp_l_bel"], ra["first_l"], rb["first_l"],
        ) == exp_left[k], f"Left mismatch at P_{k}#"
        assert (
            ra["pi_r"], ra["tot_r"], ra["imp_r"], ra["imp_r_abv"],
            rb["tot_r"], rb["imp_r"], rb["imp_r_abv"], ra["last_r"], rb["last_r"],
        ) == exp_right[k], f"Right mismatch at P_{k}#"
        if 4 <= k <= 7:
            assert (ra["semi_l"], ra["high_l"]) == exp_omega_l[k]
        if k >= 4:
            lo_p = bisect.bisect_right(primes_buf, ps[-1])
            hi_p = bisect.bisect_right(primes_buf, math.isqrt(Q))
            tot_pq = 0
            nogap = 0
            for idx in range(lo_p, hi_p):
                p = primes_buf[idx]
                q_hi = (Q - 1) // p
                q_lo1 = max(p, Q // (2 * p))
                if q_hi > q_lo1:
                    tot_pq += bisect.bisect_right(primes_buf, q_hi) - bisect.bisect_right(primes_buf, q_lo1)
                q_lo2 = max(p, Q // (p + 1))
                if q_hi > q_lo2:
                    nogap += bisect.bisect_right(primes_buf, q_hi) - bisect.bisect_right(primes_buf, q_lo2)
            assert (tot_pq, nogap) == exp_nogap[k]

    # Model A non-coprime counts for P_2#..P_6# (exact)
    exp_noncop = {
        2: (1, 1, 3, 3),
        3: (7, 10, 12, 21),
        4: (35, 80, 56, 161),
        5: (283, 914, 454, 1829),
        6: (2619, 12134, 4397, 24269),
    }
    # And Cantor primorial bounded-divisor counts (unordered tau_un) for P_2#..P_6#
    exp_prim_tau = {
        2: (1, [1, 2], (3, 2, 0), 0, [4, 5], (2, 0, 0), 0, [5], (1, 0, 0)),
        3: (4, [2, 4], (11, 6, 6), 1, [16, 18, 20], (11, 3, 0), 0, [17, 19, 23, 29], (4, 0, 0)),
        4: (13, [12], (56, 34, 23), 4, [108, 120], (56, 26, 11), 2, [143], (21, 2, 1)),
        5: (41, [48, 72], (455, 251, 229), 14, [1224, 1248], (455, 196, 155), 5, [1159, 1189], (172, 19, 24)),
        6: (131, [720], (4348, 2496, 2214), 45, [15504], (4348, 1972, 1517), 18, [15181], (1729, 216, 230)),
    }

    def count_divs_open(pf: dict[int, int], lo: int, hi: int) -> int:
        items = sorted(pf.items(), reverse=True)
        n_items = len(items)
        suf = [1] * (n_items + 1)
        for i in range(n_items - 1, -1, -1):
            p, e = items[i]
            suf[i] = suf[i + 1] * (p**e)

        def dfs(i: int, cur: int) -> int:
            if cur >= hi or cur * suf[i] <= lo:
                return 0
            if i == n_items:
                return 1 if cur > lo else 0
            p, e = items[i]
            tot = 0
            val = cur
            for _ in range(e + 1):
                if val >= hi:
                    break
                tot += dfs(i + 1, val)
                val *= p
            return tot

        return dfs(0, 1)

    spf_q = build_spf(2 * primorial(6))
    for k in range(2, 7):
        ps = PRIMES_8[:k]
        Q = primorial(k)
        # Non-coprime Model A L and R
        nc_sl = nc_tl = nc_sr = nc_tr = 0
        max_all = max_half = max_cop = -1
        arg_all: list[int] = []
        arg_half: list[int] = []
        arg_cop: list[int] = []
        c_all: Counter[int] = Counter()
        c_half: Counter[int] = Counter()
        c_cop: Counter[int] = Counter()
        for m in range(1, Q):
            pf = {p: 1 for p in ps}
            x = m
            while x > 1:
                p = spf_q[x]
                pf[p] = pf.get(p, 0) + 1
                x //= p
            t = count_divs_open(pf, m, math.isqrt(m * Q) + 1)
            c_all[t] += 1
            if t > max_all:
                max_all, arg_all = t, [m]
            elif t == max_all and len(arg_all) < 5:
                arg_all.append(m)
            if m > Q // 2:
                is_cop = math.gcd(m, Q) == 1
                if not is_cop:
                    nc_tl += 1
                    if t == 0:
                        nc_sl += 1
                c_half[t] += 1
                if t > max_half:
                    max_half, arg_half = t, [m]
                elif t == max_half and len(arg_half) < 5:
                    arg_half.append(m)
                if is_cop:
                    c_cop[t] += 1
                    if t > max_cop:
                        max_cop, arg_cop = t, [m]
                    elif t == max_cop and len(arg_cop) < 5:
                        arg_cop.append(m)
        for m in range(Q + 1, 2 * Q):
            if math.gcd(m, Q) == 1:
                continue
            nc_tr += 1
            pf = {p: 1 for p in ps}
            x = m
            while x > 1:
                p = spf_q[x]
                pf[p] = pf.get(p, 0) + 1
                x //= p
            if count_divs_open(pf, Q, math.isqrt(m * Q) + 1) == 0:
                nc_sr += 1
        assert (nc_sl, nc_tl, nc_sr, nc_tr) == exp_noncop[k]
        assert (
            max_all, arg_all, (c_all[0], c_all[1], c_all[2]),
            max_half, arg_half, (c_half[0], c_half[1], c_half[2]),
            max_cop, arg_cop, (c_cop[0], c_cop[1], c_cop[2]),
        ) == exp_prim_tau[k], f"Primorial tau mismatch at P_{k}#"

    # Check P_7# non-coprime counts only? P_7#=510510 is fast with Model A check using divisor-sieve (skipping ~1s if needed)
    print("  [OK] Sec 4: b=273 separation, P_2#..P_8# mirror boxes (14 prime wits), Model A/B left+right, anatomy, no-gap pq, P_2#..P_6# noncop & tau_un")


# ---------------------------------------------------------------------------
# Section 5: Bounded-Factorization Antiprimes (55 exhaustive + 8 DFS)
# ---------------------------------------------------------------------------
def verify_section_5(spf: list[int], primes_buf: list[int]) -> None:
    specs: list[tuple[int, range]] = [
        (2, range(2, 16)),
        (3, range(2, 10)),
        (5, range(2, 7)),
        (6, range(2, 7)),
        (10, range(1, 6)),
        (12, range(1, 5)),
        (14, range(1, 5)),
        (15, range(1, 5)),
        (21, range(1, 4)),
        (30, range(1, 4)),
    ]
    REF_LIM = 200_000
    zhcn_by_b: dict[int, set[int]] = {}
    ztau2_by_b: dict[int, set[int]] = {}
    ztau3_by_b: dict[int, set[int]] = {}
    for b, _ in specs:
        zhcn_by_b[b] = set(iter_coprime_hcns(base=b, limit=REF_LIM))
        ztau2_by_b[b] = {rec.value for rec in iter_tau_r_records(2, limit=REF_LIM, coprime_to=b)}
        ztau3_by_b[b] = {rec.value for rec in iter_tau_r_records(3, limit=REF_LIM, coprime_to=b)}

    noncop_bel: list[tuple[int, int, int, int, int, int, int]] = []
    any_nc_bel = all_nc_bel = ties_bel = mixed_bel = 0
    non_zhcn_least_bel = 0
    non_ztau2_bel = 0
    strictly_cop_bel = strictly_cop_nontau2_bel = 0
    cop_bel = 0
    noncop_abv: list[tuple[int, int, int, int]] = []
    any_nc_abv = all_nc_abv = ties_abv = mixed_abv = 0
    non_ztau2_abv = 0
    strictly_cop_abv = strictly_cop_nontau2_abv = 0
    cop_abv = 0
    n_cases = 0
    core_all_ok = core_first_ok = core_ties = core_tot_w = core_tot_rec = 0
    gcd_fn = math.gcd

    for b, ks in specs:
        b_pf = factor_trial(b)
        p1 = min(b_pf)
        for k in ks:
            n_cases += 1
            B = b**k
            hlp = BaseLevelHelper(b, k, spf)

            # BELOW 1 via independent divisor-multiple sieve: a | m*B <=> (a/gcd(a,B)) | m
            f_lo = [0] * B
            for a in range(2, B):
                step = a // gcd_fn(a, B)
                if step < a:
                    for m in range(step, a, step):
                        f_lo[m] += 1
            bt = bct = -1
            bms: list[int] = []
            bcms: list[int] = []
            for m in range(1, B):
                if m % b == 0:
                    continue
                tk = f_lo[m]
                if tk > bt:
                    bt, bms = tk, [m]
                elif tk == bt:
                    bms.append(m)
                if gcd_fn(m, b) == 1:
                    if tk > bct:
                        bct, bcms = tk, [m]
                    elif tk == bct:
                        bcms.append(m)

            # Cross-check winners against BaseLevelHelper.tau_k and exact_max_tau_k_dfs
            for m in bms:
                assert hlp.tau_k(m, 0) == bt
            for m in bcms:
                assert hlp.tau_k(m, 0) == bct
            if B >= 3:
                seed_t = f_lo[1] if 1 % b != 0 else -1
                seed_m = [1] if seed_t >= 0 else []
                s_lo = max(bt, seed_t)
                dfs_t, dfs_ms, _ = exact_max_tau_k_dfs(b, k, 2, B - 1, s_lo, [m for m in bms if m >= 2], primes_buf)
                if seed_t > dfs_t:
                    dfs_t, dfs_ms = seed_t, seed_m
                elif seed_t == dfs_t and 1 not in dfs_ms:
                    dfs_ms = [1] + dfs_ms
                assert (dfs_t, dfs_ms) == (bt, bms), f"DFS vs sieve mismatch below ({b},{k})"

            # Coprime winner stats (Prop 5.1)
            core_first_ok += bcms[0] in zhcn_by_b[b]
            core_all_ok += all(m in zhcn_by_b[b] for m in bcms)
            core_ties += len(bcms) > 1
            core_tot_w += len(bcms)
            core_tot_rec += sum(m in zhcn_by_b[b] for m in bcms)

            # Concrete counterexample (b=14, k=1): coprime {1,3,5}, global {1..6}, tau(3)=tau(5)=2
            if (b, k) == (14, 1):
                assert bcms == [1, 3, 5] and bms == [1, 2, 3, 4, 5, 6] and bct == 2
                assert [a for a in range(2, 14) if (14 * 1) % a == 0] == [2, 7]
                assert [a for a in range(4, 14) if (14 * 3) % a == 0] == [6, 7]
                assert [a for a in range(6, 14) if (14 * 5) % a == 0] == [7, 10]
                assert tau_from_pf(factor_trial(1)) == 1
                assert tau_from_pf(factor_trial(3)) == 2 and tau_from_pf(factor_trial(5)) == 2
                assert 1 in zhcn_by_b[14] and 3 in zhcn_by_b[14] and 5 not in zhcn_by_b[14]

            # Tie-aware global below-1 stats (Thm 5.3(1)-(2))
            nc_cnt = sum(gcd_fn(m, b) > 1 for m in bms)
            any_nc_bel += nc_cnt > 0
            all_nc_bel += nc_cnt == len(bms)
            ties_bel += len(bms) > 1
            mixed_bel += 0 < nc_cnt < len(bms)
            if nc_cnt == 0:
                strictly_cop_bel += 1
                if all(m not in ztau2_by_b[b] for m in bms):
                    strictly_cop_nontau2_bel += 1

            m0 = bms[0]
            g = gcd_fn(m0, b)
            if g > 1:
                noncop_bel.append((b, k, m0, g, bt, bcms[0], bct))
                assert bcms[0] in zhcn_by_b[b]
            else:
                cop_bel += 1
                if m0 not in zhcn_by_b[b]:
                    non_zhcn_least_bel += 1
                if m0 not in ztau2_by_b[b]:
                    non_ztau2_bel += 1
            if (b, k) == (10, 5):
                assert m0 == 2079 and bt == 218 and m0 in ztau3_by_b[10] and m0 not in ztau2_by_b[10]

            # ABOVE 1 via independent divisor-multiple sieve: B < a < m and a | m*B <=> step | m, m > a
            hi_abv = p1 * B
            f_hi = [0] * hi_abv
            for a in range(B + 1, hi_abv):
                step = a // gcd_fn(a, B)
                first_m = (a // step + 1) * step
                for m in range(first_m, hi_abv, step):
                    f_hi[m] += 1
            at = act = -1
            ams: list[int] = []
            acms: list[int] = []
            for m in range(B + 1, hi_abv):
                if m % b == 0:
                    continue
                tk = f_hi[m]
                if tk > at:
                    at, ams = tk, [m]
                elif tk == at:
                    ams.append(m)
                if gcd_fn(m, b) == 1:
                    if tk > act:
                        act, acms = tk, [m]
                    elif tk == act:
                        acms.append(m)

            # Cross-check winners + unconditional uniform above-1 decay bound (Thm 5.3(3))
            for m in set(ams) | set(acms):
                tk_chk, tau_tot, pf_m = hlp.tau_k_and_total(m)
                expected_tk = at if m in ams else act
                assert tk_chk == expected_tk
                for p, vp_b in b_pf.items():
                    vp_m = pf_m.get(p, 0)
                    assert tk_chk * (1 + k * vp_b + vp_m) <= tau_tot

            nc_a = sum(gcd_fn(m, b) > 1 for m in ams)
            any_nc_abv += nc_a > 0
            all_nc_abv += nc_a == len(ams)
            ties_abv += len(ams) > 1
            mixed_abv += 0 < nc_a < len(ams)
            if nc_a == 0:
                strictly_cop_abv += 1
                if all(m not in ztau2_by_b[b] for m in ams):
                    strictly_cop_nontau2_abv += 1

            a0 = ams[0]
            ga = gcd_fn(a0, b)
            if ga > 1:
                noncop_abv.append((b, k, a0, ga))
            else:
                cop_abv += 1
                if a0 not in ztau2_by_b[b]:
                    non_ztau2_abv += 1

    assert n_cases == 55
    assert (len(noncop_bel), any_nc_bel, all_nc_bel, ties_bel, mixed_bel) == (7, 12, 5, 23, 7)
    assert all(row[3] == 2 for row in noncop_bel)
    assert [(r[0], r[1], r[2]) for r in noncop_bel] == [
        (6, 2, 2), (14, 2, 6), (14, 3, 90), (14, 4, 990), (30, 1, 2), (30, 2, 28), (30, 3, 308),
    ]
    assert [r[5] for r in noncop_bel] == [5, 15, 45, 495, 1, 7, 1001]
    assert non_zhcn_least_bel == 0
    assert (cop_bel, non_ztau2_bel, strictly_cop_bel, strictly_cop_nontau2_bel) == (48, 35, 43, 26)
    assert (len(noncop_abv), any_nc_abv, all_nc_abv, ties_abv, mixed_abv) == (15, 17, 12, 16, 5)
    assert (cop_abv, non_ztau2_abv, strictly_cop_abv, strictly_cop_nontau2_abv) == (40, 35, 38, 32)

    # Exact DFS extensions (8 below-1 cases + b=10, k=6 above-1 tie)
    def seed_from_zhcn(b: int, k: int, lo_m: int, hi_m: int) -> tuple[int, list[int]]:
        hlp = BaseLevelHelper(b, k)
        bps = sorted(factor_trial(b))
        hs = list(iter_coprime_hcns(base=b, limit=hi_m + 1))
        st = -1
        sms: list[int] = []

        def mult_smooth(idx: int, val: int) -> None:
            nonlocal st, sms
            if idx == len(bps):
                if lo_m <= val <= hi_m and val % b != 0:
                    tk = hlp.tau_k(val, 0)
                    if tk > st:
                        st, sms = tk, [val]
                    elif tk == st and val not in sms:
                        sms.append(val)
                return
            p = bps[idx]
            cur = val
            while cur <= hi_m:
                mult_smooth(idx + 1, cur)
                cur *= p

        for h in hs:
            if h <= hi_m:
                mult_smooth(0, h)
        return st, sms

    # b=10, k=6 below and above
    st, sms = seed_from_zhcn(10, 6, 2, 10**6 - 1)
    bt6, bms6, _ = exact_max_tau_k_dfs(10, 6, 2, 10**6 - 1, st, sms, primes_buf)
    assert bt6 == 478 and bms6 == [27027] and 27027 in zhcn_by_b[10]
    assert 27027 in ztau3_by_b[10] and 27027 not in ztau2_by_b[10]
    hlp10_6 = BaseLevelHelper(10, 6)
    assert hlp10_6.tau_k_and_total(27027)[:2] == (478, 1568)
    assert hlp10_6.tau_k_and_total(18018)[:2] == (452, 1344)
    assert hlp10_6.tau_k_and_total(45045)[:2] == (318, 1344)

    sta, smsa = seed_from_zhcn(10, 6, 10**6 + 1, 2 * 10**6 - 1)
    at6, ams6, _ = exact_max_tau_k_dfs(10, 6, 10**6 + 1, 2 * 10**6 - 1, sta, smsa, primes_buf)
    assert at6 == 200 and ams6 == [1864863, 1999998]
    for m_abv, exp_tot in ((1864863, 3920), (1999998, 3584)):
        tk_a, tot_a, pf_a = hlp10_6.tau_k_and_total(m_abv)
        assert (tk_a, tot_a) == (200, exp_tot)
        for p in (2, 5):
            assert tk_a * (1 + 6 + pf_a.get(p, 0)) <= tot_a

    # b=2, k=16..20 below 1
    exp_b2_hi = [
        (16, 3465, 102, 408), (17, 3465, 126, 432), (18, 3465, 150, 456),
        (19, 10395, 180, 640), (20, 45045, 218, 1008),
    ]
    for k, em, etk, etot in exp_b2_hi:
        st2, sm2 = seed_from_zhcn(2, k, 2, (1 << k) - 1)
        t_out, ms_out, _ = exact_max_tau_k_dfs(2, k, 2, (1 << k) - 1, st2, sm2, primes_buf)
        assert t_out == etk and ms_out == [em] and em in zhcn_by_b[2]
        assert BaseLevelHelper(2, k).tau_k_and_total(em)[:2] == (etk, etot)
        core_first_ok += 1
        core_all_ok += 1
        core_tot_w += 1
        core_tot_rec += 1

    # b=6, k=7, 8 below 1
    for k, em, etk, etot in ((7, 5005, 404, 1024), (8, 25025, 720, 1944)):
        st6, sm6 = seed_from_zhcn(6, k, 2, 6**k - 1)
        t_out, ms_out, _ = exact_max_tau_k_dfs(6, k, 2, 6**k - 1, st6, sm6, primes_buf)
        assert t_out == etk and ms_out == [em] and em in zhcn_by_b[6]
        assert BaseLevelHelper(6, k).tau_k_and_total(em)[:2] == (etk, etot)
        core_first_ok += 1
        core_all_ok += 1
        core_tot_w += 1
        core_tot_rec += 1

    # Count (10, 6) below-1 unique winner 27027
    core_first_ok += 1
    core_all_ok += 1
    core_tot_w += 1
    core_tot_rec += 1
    assert (core_first_ok, core_all_ok, core_ties, core_tot_w, core_tot_rec) == (63, 62, 22, 92, 91)

    # Independent multiple-sieve sweep: 2 <= b <= 200, b^k <= 20,000 (397 pairs)
    SWEEP_N = 20_000
    d_cnt = [0] * (SWEEP_N + 1)
    for a in range(1, SWEEP_N + 1):
        for j in range(a, SWEEP_N + 1, a):
            d_cnt[j] += 1
    sw_cases = sw_all = sw_first = sw_ties = sw_w = sw_rec = 0
    sw_pos = sw_gt1 = sw_only1 = sw_all3 = sw_all3_ok = 0
    for b in range(2, 201):
        N = b
        while N <= SWEEP_N:
            f_arr = [0] * N
            for a in range(2, N):
                step = a // gcd_fn(a, N)
                if step < a:
                    for j in range(step, a, step):
                        f_arr[j] += 1
            max_tau = 0
            best = -1
            w_list: list[int] = []
            is_rec = bytearray(N)
            for m in range(1, N):
                if gcd_fn(m, b) == 1:
                    dm = d_cnt[m]
                    if dm > max_tau:
                        max_tau = dm
                        is_rec[m] = 1
                    fm = f_arr[m]
                    if fm > best:
                        best = fm
                        w_list = [m]
                    elif fm == best:
                        w_list.append(m)
            sw_cases += 1
            sw_first += is_rec[w_list[0]]
            sw_all += all(is_rec[m] for m in w_list)
            sw_ties += len(w_list) > 1
            sw_w += len(w_list)
            sw_rec += sum(is_rec[m] for m in w_list)
            p_pos = best > 0
            p_gt1 = w_list[0] > 1
            p_o1 = len(w_list) == 1
            sw_pos += p_pos
            sw_gt1 += p_gt1
            sw_only1 += p_o1
            if p_pos and p_gt1 and p_o1:
                sw_all3 += 1
                sw_all3_ok += is_rec[w_list[0]]
            N *= b
    assert (sw_cases, sw_all, sw_first, sw_ties, sw_w, sw_rec) == (397, 287, 397, 214, 5443, 1065)
    assert (sw_pos, sw_gt1, sw_only1, sw_all3, sw_all3_ok) == (351, 318, 183, 177, 177)

    # Confirm iter_coprime_hcns agrees with strict divisor records on (2, 6, 10, 14)
    for b_chk in (2, 6, 10, 14):
        mx = 0
        direct_recs = set()
        for m in range(1, SWEEP_N):
            if gcd_fn(m, b_chk) == 1 and d_cnt[m] > mx:
                mx = d_cnt[m]
                direct_recs.add(m)
        assert direct_recs == {h for h in zhcn_by_b[b_chk] if h < SWEEP_N}

    # General Coprime Interior-Divisor Identity (all coprime 1 <= m < B, 2 <= B <= 250)
    gen_id_checks = 0
    divs_cache: dict[int, list[int]] = {n: sorted(divisors_from_pf(factor_spf(n, spf))) for n in range(1, 251)}
    for B_id in range(2, 251):
        b_divs = divs_cache[B_id]
        tau_B = len(b_divs)
        pf_B = factor_spf(B_id, spf)
        for m in range(1, B_id):
            if gcd_fn(m, B_id) != 1:
                continue
            m_divs = divs_cache[m]
            sum_db = sum(bisect.bisect_right(b_divs, d) for d in m_divs)
            rhs1 = len(m_divs) * tau_B - 2 * sum_db
            rhs2 = sum(tau_B - 2 * bisect.bisect_right(b_divs, d) for d in m_divs)
            pf_tot = dict(pf_B)
            for p, e in factor_spf(m, spf).items():
                pf_tot[p] = pf_tot.get(p, 0) + e
            direct_cnt = sum(1 for a in divisors_from_pf(pf_tot) if m < a < B_id)
            assert direct_cnt == rhs1 == rhs2, f"General identity mismatch at B={B_id}, m={m}"
            gen_id_checks += 1
    assert gen_id_checks == 19_023

    # Empty-interval edge case for direct exponent-interval proof: (p=2, K=2, m=3)
    def ilog_int(n: int, p: int) -> int:
        acc = 0
        while n >= p:
            n //= p
            acc += 1
        return acc

    p_e, K_e, m_e = 2, 2, 3
    intervals_e = [(ilog_int(m_e // d, p_e) + 1, K_e - 1 - ilog_int(d, p_e)) for d in (1, 3)]
    assert intervals_e == [(2, 1), (1, 0)]
    assert all(lo_e > hi_e and hi_e - lo_e + 1 == 0 for lo_e, hi_e in intervals_e)
    assert (K_e - 1) * 2 - 2 * sum(ilog_int(d, p_e) for d in (1, 3)) == 0
    assert sum(1 for a in divisors_from_pf(factor_trial(m_e * (p_e**K_e))) if m_e < a < p_e**K_e) == 0

    # Refutation 1 (composite, level 1, unique coprime maximizer): B = 146,587 = 7 * 43 * 487
    B_comp = 146_587
    assert B_comp == 7 * 43 * 487 and all(is_prime_det(p) for p in (7, 43, 487))
    f_comp = [0] * B_comp
    for a in range(2, B_comp):
        step = a // gcd_fn(a, B_comp)
        if step < a:
            for m in range(step, a, step):
                f_comp[m] += 1
    best_comp = -1
    win_comp: list[int] = []
    n_cop_comp = 0
    for m in range(1, B_comp):
        if gcd_fn(m, B_comp) == 1:
            n_cop_comp += 1
            sc = f_comp[m]
            if sc > best_comp:
                best_comp = sc
                win_comp = [m]
            elif sc == best_comp:
                win_comp.append(m)
    assert n_cop_comp == 122_472 and best_comp == 112 and win_comp == [4320]
    pf_B_comp = {7: 1, 43: 1, 487: 1}
    divs_B_comp = sorted(divisors_from_pf(pf_B_comp))
    assert len(divs_B_comp) == 8
    for m_w, exp_tau, exp_sum_db, exp_sc in ((4320, 48, 136, 112), (3960, 48, 137, 110)):
        assert gcd_fn(m_w, B_comp) == 1
        pf_m = factor_spf(m_w, spf)
        dm = divisors_from_pf(pf_m)
        sum_db = sum(bisect.bisect_right(divs_B_comp, d) for d in dm)
        pf_tot = dict(pf_B_comp)
        for p, e in pf_m.items():
            pf_tot[p] = pf_tot.get(p, 0) + e
        direct_sc = sum(1 for a in divisors_from_pf(pf_tot) if m_w < a < B_comp)
        assert (len(dm), sum_db, len(dm) * 8 - 2 * sum_db, direct_sc, f_comp[m_w]) == (
            exp_tau, exp_sum_db, exp_sc, exp_sc, exp_sc,
        )
    assert max(tau_from_pf(factor_spf(n, spf)) for n in range(1, 4320) if gcd_fn(n, B_comp) == 1) == 48

    # Refutation 2 (prime-power): b = 1123, k = 2, B = 1,261,129 via monotone-exponent reduction
    p_ref = 1123
    assert is_prime_det(p_ref)
    B_pp = p_ref * p_ref
    cop_primes_pp = [p for p in primes_buf[:40] if p != p_ref]
    mono_cands: list[tuple[int, dict[int, int]]] = []

    def gen_mono(idx: int, max_e: int, val: int, cur_pf: dict[int, int]) -> None:
        mono_cands.append((val, dict(cur_pf)))
        if idx >= len(cop_primes_pp):
            return
        q = cop_primes_pp[idx]
        pv = q
        for e in range(1, max_e + 1):
            if val * pv >= B_pp:
                break
            cur_pf[q] = e
            gen_mono(idx + 1, e, val * pv, cur_pf)
            pv *= q
        cur_pf.pop(q, None)

    gen_mono(0, B_pp.bit_length(), 1, {})
    assert len(mono_cands) == 304
    best_pp = -1
    win_pp: list[int] = []
    for m_c, pf_c in mono_cands:
        dm_c = divisors_from_pf(pf_c)
        sc_c = len(dm_c) - 2 * sum(1 for d in dm_c if d >= p_ref)
        if sc_c > best_pp:
            best_pp = sc_c
            win_pp = [m_c]
        elif sc_c == best_pp:
            win_pp.append(m_c)
    win_pp.sort()
    assert best_pp == 60 and win_pp == [30_240, 55_440]
    for m_w, exp_tau, exp_ge, exp_sc in ((30_240, 96, 18, 60), (27_720, 96, 19, 58)):
        assert gcd_fn(m_w, B_pp) == 1
        pf_m = factor_spf(m_w, spf)
        dm = divisors_from_pf(pf_m)
        ge_cnt = sum(1 for d in dm if d >= p_ref)
        pf_tot = dict(pf_m)
        pf_tot[p_ref] = 2
        direct_sc = sum(1 for a in divisors_from_pf(pf_tot) if m_w < a < B_pp)
        assert (len(dm), ge_cnt, len(dm) - 2 * ge_cnt, direct_sc) == (
            exp_tau, exp_ge, exp_sc, exp_sc,
        )
    assert max(tau_from_pf(factor_spf(n, spf)) for n in range(1, 30_240) if gcd_fn(n, p_ref) == 1) == 96

    print(
        f"  [OK] Sec 5: 55/55 DFS+sieve + 8/8 DFS (63/63 least, 62/63 all, (14,1,5) refut.), "
        f"397/397 sweep (177/177 strict), gen_id={gen_id_checks}, refut B=146587/1123^2, tie-aware & decay bound"
    )


# ---------------------------------------------------------------------------
# Section 6: Square-Locked Parity Dichotomy & Non-Unique Factorization
# ---------------------------------------------------------------------------
def def_b_pairs(
    irr_set: set[int],
    b: int,
    k: int,
    below: bool,
    p1: int,
) -> tuple[dict[int, list[tuple[int, int]]], int]:
    B = b**k
    by_g: dict[int, list[int]] = defaultdict(list)
    for a in sorted(irr_set):
        by_g[math.gcd(a, B)].append(a)
    gs = sorted(by_g)
    pairs_by_m: dict[int, list[tuple[int, int]]] = defaultdict(list)
    div_b = 0
    lo_lim = 0 if below else B
    hi_lim = B if below else p1 * B
    for i, g1 in enumerate(gs):
        l1 = by_g[g1]
        for g2 in gs[i:]:
            if (g1 * g2) % B != 0:
                continue
            l2 = by_g[g2]
            if g1 == g2:
                for idx_a, a in enumerate(l1):
                    max_c = (hi_lim * B - 1) // a
                    for c in l1[idx_a:]:
                        if c > max_c:
                            break
                        m = (a * c) // B
                        if m <= lo_lim or m >= hi_lim:
                            continue
                        if m % b == 0:
                            div_b += 1
                            continue
                        pairs_by_m[m].append((a, c))
            else:
                for a in l1:
                    max_c = (hi_lim * B - 1) // a
                    for c in l2:
                        if c > max_c:
                            break
                        m = (a * c) // B
                        if m <= lo_lim or m >= hi_lim:
                            continue
                        if m % b == 0:
                            div_b += 1
                            continue
                        pairs_by_m[m].append((a, c) if a <= c else (c, a))
    return pairs_by_m, div_b


def verify_section_6(spf: list[int]) -> None:
    # 6A. Full Def A vs Def B table assertions (selected key rows + square-locked parity dichotomy)
    exp_below = {
        (2, 4): (3, 1, 2, 3, 0, 0, 0, 3),
        (2, 10): (154, 3, 113, 116, 0, 0, 0, 116),
        (2, 12): (577, 6, 419, 425, 0, 0, 0, 425),
        (6, 1): (3, 0, 2, 2, 1, 1, 0, 1),
        (6, 2): (11, 1, 5, 6, 1, 1, 0, 5),
        (6, 3): (50, 0, 36, 36, 2, 1, 1, 35),
        (6, 4): (245, 7, 161, 168, 9, 4, 5, 164),
        (6, 5): (1228, 0, 897, 897, 32, 28, 4, 869),
        (10, 1): (5, 0, 4, 4, 2, 2, 0, 2),
        (10, 2): (32, 3, 14, 17, 4, 2, 2, 15),
        (10, 3): (244, 0, 158, 158, 23, 18, 5, 140),
        (10, 4): (1934, 10, 1400, 1410, 152, 74, 78, 1336),
        (12, 1): (5, 0, 3, 3, 1, 1, 0, 2),
        (12, 2): (37, 3, 22, 25, 3, 3, 0, 22),
        (12, 3): (336, 1, 235, 236, 19, 14, 5, 222),
        (12, 4): (3185, 10, 2384, 2394, 122, 77, 45, 2317),
        (30, 1): (11, 0, 6, 6, 1, 1, 0, 5),
        (30, 2): (183, 3, 117, 120, 24, 20, 4, 100),
        (30, 3): (3731, 0, 2580, 2580, 283, 224, 59, 2356),
    }
    exp_above = {
        (6, 2): (18, 2, 8, 10, 2, 2, 0, 8),
        (6, 4): (413, 5, 234, 239, 12, 12, 0, 227),
        (6, 5): (2080, 0, 1243, 1243, 35, 12, 23, 1231),
        (10, 2): (55, 3, 20, 23, 4, 4, 0, 19),
        (10, 3): (419, 0, 207, 207, 33, 9, 24, 198),
        (10, 4): (3218, 14, 1897, 1911, 224, 169, 55, 1742),
        (12, 3): (565, 2, 338, 340, 26, 16, 10, 324),
        (12, 4): (5307, 9, 3433, 3442, 192, 123, 69, 3319),
        (30, 1): (19, 0, 8, 8, 8, 7, 1, 1),
        (30, 2): (317, 4, 155, 159, 68, 49, 19, 110),
        (30, 3): (6350, 0, 3388, 3388, 227, 183, 44, 3205),
    }
    for (b, k), exp in sorted(exp_below.items()):
        B = b**k
        p1 = min(factor_trial(b))
        hlp = BaseLevelHelper(b, k, spf)
        irr: set[int] = set()
        a1: set[int] = set()
        a2: set[int] = set()
        for m in range(1, B):
            if m % b == 0:
                continue
            tk = hlp.tau_k(m, 0)
            if tk == 0:
                irr.add(m)
            elif tk == 1:
                a1.add(m)
            elif tk == 2:
                a2.add(m)
        def_a = a1 | a2
        pb, _ = def_b_pairs(irr, b, k, True, p1)
        def_b = set(pb)
        assert (
            len(irr), len(a1), len(a2), len(def_a),
            len(def_b), len(def_b & def_a), len(def_b - def_a), len(def_a - def_b),
        ) == exp, f"Below Def A/B mismatch b={b}, k={k}"
        # Lower barrier m > B / p1^2 for all m in Def B
        assert all(m * p1 * p1 > B for m in def_b)
        # Square-locked parity check: squarefree b & odd k => |A1| == 0
        sqf = 1
        for p, e in factor_trial(b).items():
            if e & 1:
                sqf *= p
        if sqf == b and (k & 1):
            assert len(a1) == 0
        # Non-unique check on below pairs
        max_un = max((len(v) for v in pb.values()), default=0)
        if (b, k) == (30, 2):
            multi = sorted((m, hlp.tau_k(m, 0), sorted(v)) for m, v in pb.items() if len(v) >= 2)
            assert [(m, tk) for m, tk, _ in multi] == [(744, 4), (792, 6)]
            assert multi[0][2] == [(775, 864), (800, 837)] and multi[1][2] == [(800, 891), (825, 864)]
        elif (b, k) == (30, 3):
            multi = sorted(m for m, v in pb.items() if len(v) >= 2)
            assert len(multi) == 18 and multi[0] == 23556
        elif (b, k) == (12, 4):
            multi = sorted((m, hlp.tau_k(m, 0), sorted(v)) for m, v in pb.items() if len(v) >= 2)
            assert len(multi) == 1 and multi[0] == (19481, 6, [(19602, 20608), (19712, 20493)])
        elif (b, k) in ((6, 1), (6, 2), (6, 3), (6, 4), (6, 5), (10, 1), (10, 2), (10, 3), (10, 4), (12, 1), (12, 2), (12, 3), (30, 1)):
            assert max_un <= 1

    # Check Def B \ Def A explicit witness 5522 at b=10, k=4
    hlp10_4 = BaseLevelHelper(10, 4, spf)
    assert 5522 * 10**4 == 6875 * 8032
    assert hlp10_4.in_dk(6875) and hlp10_4.in_dk(8032) and hlp10_4.tau_k(5522, 0) == 4

    # Square-locked b=12, k=3 witnesses
    hlp12_3 = BaseLevelHelper(12, 3, spf)
    assert hlp12_3.tau_k(1587, 0) == 1 and hlp12_3.tau_k(1875, 0) == 1 and hlp12_3.tau_k(2187, 0) == 1
    assert math.isqrt(1587 * 12**3) == 1656
    assert math.isqrt(1875 * 12**3) == 1800
    assert math.isqrt(2187 * 12**3) == 1944

    for (b, k), exp in sorted(exp_above.items()):
        B = b**k
        p1 = min(factor_trial(b))
        hlp = BaseLevelHelper(b, k, spf)
        irr = set()
        a1 = set()
        a2 = set()
        for m in range(B + 1, p1 * B):
            if m % b == 0:
                continue
            tk = hlp.tau_k(m, 0)
            if tk == 0:
                irr.add(m)
            elif tk == 1:
                a1.add(m)
            elif tk == 2:
                a2.add(m)
        def_a = a1 | a2
        pb, _ = def_b_pairs(irr, b, k, False, p1)
        def_b = set(pb)
        assert (
            len(irr), len(a1), len(a2), len(def_a),
            len(def_b), len(def_b & def_a), len(def_b - def_a), len(def_a - def_b),
        ) == exp, f"Above Def A/B mismatch b={b}, k={k}"
        sqf = 1
        for p, e in factor_trial(b).items():
            if e & 1:
                sqf *= p
        if sqf == b and (k & 1):
            assert len(a1) == 0

    # Exact onset of non-unique factorization at b=10 (k=5 unique, k=6 13 witnesses) & b=6 (k=6 unique, k=7 unique 234023)
    def exact_max_pairs_coprime_split(p_hi: int, p_lo: int, k: int) -> tuple[int, list[int]]:
        """For b = p_lo * p_hi (e.g. 10 = 2*5, 6 = 2*3), find all m < b^k, b !| m with >=2 unordered pairs a*c=m*b^k, a,c in D_k^(b,gr)."""
        b = p_lo * p_hi
        B = b**k
        hlp = BaseLevelHelper(b, k)
        # Graded a, c with b^k | a*c and b !| a, c forces {v_{p_hi}(a), v_{p_lo}(a)} = {k, 0} and {v_{p_hi}(c), v_{p_lo}(c)} = {0, k}.
        # WLOG a = p_hi^k * u (p_lo^(k-1) < u < p_lo^k, p_lo !| u) and c = p_lo^k * v (p_hi^(k-1) < v < p_hi^k, p_hi !| v).
        # Wait: a, c in D_k^(b) only requires a > B / p_lo = p_hi^k * p_lo^(k-1) and c > B / p_lo!
        a_lo = B // p_lo + 1
        U = [u for u in range(a_lo // (p_hi**k), p_lo**k) if u % p_lo != 0 and u * (p_hi**k) > B // p_lo and hlp.in_dk(u * (p_hi**k))]
        c_lo = B // p_lo + 1
        v_start = (c_lo + (p_lo**k) - 1) // (p_lo**k)
        V = [v for v in range(v_start, p_hi**k) if v % p_hi != 0 and hlp.in_dk(v * (p_lo**k))]
        # Also include any pairs where one factor is coprime to b? No: if b !| a and b !| c, v_p(a)+v_p(c) >= k for both p in {p_lo, p_hi};
        # since a, c < b^k and NOT divisible by b, wait: could a be divisible by p_hi^1..p_hi^(k-1)?
        # YES! Only if v_{p_hi}(c) >= 1, forcing v_{p_lo}(c) = 0, so v_{p_lo}(a) >= k, which implies p_lo^k | a AND p_hi | a => b | a, contradiction!
        # Therefore {a = p_hi^k u, c = p_lo^k v} is 100% EXHAUSTIVE for b = p_lo * p_hi!
        pairs_m: dict[int, list[tuple[int, int]]] = defaultdict(list)
        for u in U:
            a = u * (p_hi**k)
            for v in V:
                m = u * v
                if m < B and m % b != 0:
                    c = v * (p_lo**k)
                    pairs_m[m].append((a, c) if a <= c else (c, a))
        multi = sorted(m for m, ps in pairs_m.items() if len(ps) >= 2)
        return len(U), multi

    _, m10_5 = exact_max_pairs_coprime_split(5, 2, 5)
    assert m10_5 == []
    _, m10_6 = exact_max_pairs_coprime_split(5, 2, 6)
    assert len(m10_6) == 13 and m10_6[0] == 784877
    assert BaseLevelHelper(10, 6).tau_k(784877, 0) == 4
    assert 828125 * 947776 == 784877 * 10**6 == 851392 * 921875

    _, m6_6 = exact_max_pairs_coprime_split(3, 2, 6)
    assert m6_6 == []
    _, m6_7 = exact_max_pairs_coprime_split(3, 2, 7)
    assert m6_7 == [234023]
    assert BaseLevelHelper(6, 7).tau_k(234023, 0) == 4
    assert 238383 * 274816 == 234023 * 6**7 == 247131 * 265088

    # Prime-power collapse spot check: b=4, k=1 has m=1 (2*2=4), while b=4, k=2,3 and b=9, k=2 are empty
    for b, k in ((4, 2), (4, 3), (9, 2), (8, 2)):
        hlp = BaseLevelHelper(b, k, spf)
        B = b**k
        irr_l = {m for m in range(1, B) if m % b != 0 and hlp.in_dk(m)}
        irr_r = {m for m in range(B + 1, min(factor_trial(b)) * B) if m % b != 0 and hlp.in_mk(m)}
        pb_l, _ = def_b_pairs(irr_l, b, k, True, min(factor_trial(b)))
        pb_r, _ = def_b_pairs(irr_r, b, k, False, min(factor_trial(b)))
        assert not pb_l and not pb_r

    # Sharpness of m >= b^k / p1^2 at k=1, v_{p1}(b)>=2: b=404=4*101, a=c=202 in D_1^(404,gr), m=101=404/2^2
    hlp404_1 = BaseLevelHelper(404, 1)
    assert 202 % 404 != 0 and 101 % 404 != 0 and 202 * 202 == 101 * 404 and hlp404_1.in_dk(202)

    print("  [OK] Sec 6: Square-locked parity, Def A/B tables, b=10,k=4 witness 5522, b=404,k=1 barrier, non-unique onset")


def main() -> None:
    t0 = time.perf_counter()
    print(f"Paper 24 verifier | ceexp {ceexp.__version__} | backend={_backend.current_backend()}")
    spf = build_spf(210_005)
    primes_buf = list(primes_up_to_buffer(2_000_000))

    verify_section_2(spf)
    verify_section_3(spf)
    verify_section_4()
    verify_section_5(spf, primes_buf)
    verify_section_6(spf)

    print(f"ALL PAPER 24 CHECKS PASSED in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
