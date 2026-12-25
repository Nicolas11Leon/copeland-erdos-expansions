#!/usr/bin/env python3
"""
verify_paper8.py
Self-contained verification script for Paper 8:
  "Mobius--Teichmuller Anti-Sequences of Modular Residue Operators:
   Exact p-adic Digit Extraction, Wieferich Criteria, and Dirichlet--Cesaro Laws"

Uses pure Python 3 standard library plus the local `ceexp` package for
strict-maximal interval certifications of the real Teichmuller--Mobius constants
Theta_{b,p}. Clearly separates [EXACT] theorem verifications from [EMP]
empirical statistics.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

# Allow running either with PYTHONPATH=src or directly from repo root.
_REPO_SRC = Path(__file__).resolve().parent.parent.parent / "src"
if str(_REPO_SRC) not in sys.path:
    sys.path.insert(0, str(_REPO_SRC))

from ceexp import __version__ as CEEXP_VERSION  # noqa: E402
from ceexp import certify_rational_interval, verify_certificate  # noqa: E402
from ceexp._backend import force_stdlib  # noqa: E402

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")

# ---------------------------------------------------------------------------
# Number-theoretic helpers (pure stdlib)
# ---------------------------------------------------------------------------


_MR_BASES_64: tuple[int, ...] = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_prime(n: int) -> bool:
    """Deterministic primality test for all 0 <= n < 3.317e24 via trial + Miller-Rabin."""
    if n < 2:
        return False
    for p in _MR_BASES_64:
        if n == p:
            return True
        if n % p == 0:
            return False
    if n < 41 * 41:
        return True
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES_64:
        if a >= n:
            break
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


def sieve_primes_mu_spf(limit: int) -> tuple[list[int], list[int], list[int]]:
    """Linear sieve up to `limit`, returning (primes, mu, spf)."""
    spf = [0] * (limit + 1)
    mu = [0] * (limit + 1)
    primes: list[int] = []
    if limit >= 1:
        mu[1] = 1
        spf[1] = 1
    for i in range(2, limit + 1):
        if spf[i] == 0:
            spf[i] = i
            mu[i] = -1
            primes.append(i)
        for p in primes:
            ip = i * p
            if ip > limit:
                break
            spf[ip] = p
            if i % p == 0:
                mu[ip] = 0
                break
            mu[ip] = -mu[i]
    return primes, mu, spf


def factorize_spf(n: int, spf: list[int]) -> list[tuple[int, int]]:
    """Return prime factorization [(p, e), ...] using precomputed spf table."""
    res: list[tuple[int, int]] = []
    x = n
    while x > 1:
        p = spf[x]
        e = 0
        while x % p == 0:
            x //= p
            e += 1
        res.append((p, e))
    return res


def prime_factors_trial(x: int) -> list[int]:
    """Return sorted distinct prime divisors of positive integer x."""
    res: list[int] = []
    d = 2
    while d * d <= x:
        if x % d == 0:
            res.append(d)
            while x % d == 0:
                x //= d
        d += 1
    if x > 1:
        res.append(x)
    return res


def format_factorization(fac: list[tuple[int, int]]) -> str:
    if not fac:
        return "1"
    return " * ".join(f"{p}^{e}" if e > 1 else str(p) for p, e in fac)


def p_adic_valuation(n: int, p: int) -> int:
    """Exact p-adic valuation v_p(n) for nonzero integer n."""
    if n == 0:
        raise ValueError("v_p(0) is +infinity")
    x = abs(n)
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def base_p_digits(x: int, p: int, length: int) -> list[int]:
    """Exact base-p digits [d_0, ..., d_{length-1}] of 0 <= x < p^length."""
    digits: list[int] = []
    cur = x
    for _ in range(length):
        digits.append(cur % p)
        cur //= p
    assert cur == 0
    return digits


def legendre_exact(a: int, p: int) -> int:
    """Exact Legendre symbol (a/p) in {-1, 0, +1} for odd prime p."""
    t = pow(a % p, (p - 1) // 2, p)
    return -1 if t == p - 1 else t


def hensel_teichmuller(b: int, p: int, r: int) -> int:
    """Independent Newton/Hensel lift of omega_p(b) mod p^r (odd p, p not | b).

    Solves F(x) = x^{p-1} - 1 === 0 (mod p^r) with x === b (mod p) without
    evaluating b^{p^r}, and asserts both defining axioms.
    """
    assert p >= 3 and b % p != 0 and r >= 1
    x = b % p
    prec = 1
    while prec < r:
        next_prec = min(2 * prec, r)
        mod = p**next_prec
        fx = (pow(x, p - 1, mod) - 1) % mod
        dfx = ((p - 1) * pow(x, p - 2, mod)) % mod
        x = (x - fx * pow(dfx, -1, mod)) % mod
        prec = next_prec
    mod_r = p**r
    assert x % p == b % p
    assert pow(x, p - 1, mod_r) == 1
    return x


def hensel_alpha_half(b: int, p: int, r: int, omega_pr: int) -> int:
    """Independent Newton/Hensel lift of alpha_p(b) = sqrt(omega_p(b)/b) mod p^r."""
    assert p >= 3 and b % p != 0 and r >= 1
    mod_r = p**r
    c = (omega_pr * pow(b, -1, mod_r)) % mod_r
    assert c % p == 1
    y = 1
    prec = 1
    while prec < r:
        next_prec = min(2 * prec, r)
        mod = p**next_prec
        gy = (y * y - c) % mod
        dgy = (2 * y) % mod
        y = (y - gy * pow(dgy, -1, mod)) % mod
        prec = next_prec
    assert y % p == 1
    assert (y * y) % mod_r == c
    return y


def f_std(b: int, d: int) -> int:
    return 0 if d == 1 else pow(b, d, d)


def f_inv(b: int, d: int) -> int:
    return 0 if d == 1 else pow(pow(b, -1, d), d, d)


def f_kth(b: int, k: int, d: int) -> int:
    return 0 if d == 1 else pow(b, pow(d, k), d)


def f_half(b: int, d: int) -> int:
    return 0 if d == 1 else pow(b, d // 2, d)


def g_prime_power_direct(f_vals: list[int], r: int) -> int:
    """Direct Mobius sum sum_{j=0}^r mu(p^{r-j}) f(p^j) = f(p^r) - f(p^{r-1})."""
    total = 0
    for j in range(r + 1):
        m = r - j
        mu_m = 1 if m == 0 else (-1 if m == 1 else 0)
        total += mu_m * f_vals[j]
    return total


def compute_g_all(b: int, limit: int, mu: list[int]) -> tuple[list[int], list[int]]:
    """Compute exact f_b(n) and g_b(n) for 1 <= n <= limit via Dirichlet sieve."""
    f = [0] * (limit + 1)
    for d in range(2, limit + 1):
        f[d] = pow(b, d, d)
    g = [0] * (limit + 1)
    for m in range(1, limit + 1):
        mu_m = mu[m]
        if mu_m == 0:
            continue
        max_d = limit // m
        if mu_m == 1:
            for d in range(1, max_d + 1):
                g[m * d] += f[d]
        else:
            for d in range(1, max_d + 1):
                g[m * d] -= f[d]
    return f, g


def g_direct_from_divisors(b: int, n: int, mu: list[int]) -> int:
    """Independent divisor-sum evaluation of g_b(n) for cross-checking."""
    s = 0
    r = math.isqrt(n)
    for d in range(1, r + 1):
        if n % d == 0:
            q = n // d
            if mu[q] != 0:
                s += mu[q] * f_std(b, d)
            if d != q and mu[d] != 0:
                s += mu[d] * f_std(b, q)
    return s


def is_carmichael(n: int, fac: list[tuple[int, int]]) -> bool:
    """Exact Korselt criterion for Carmichael numbers."""
    if len(fac) < 3:
        return False
    return all(e == 1 and (n - 1) % (p - 1) == 0 for p, e in fac)


def _divisors_from_spf(n: int, spf: list[int]) -> list[int]:
    """Return all positive divisors of `n` using a precomputed spf table."""
    divs = [1]
    cur_n = n
    while cur_n > 1:
        p = spf[cur_n]
        e = 0
        while cur_n % p == 0:
            cur_n //= p
            e += 1
        nxt: list[int] = []
        pe = 1
        for _ in range(e + 1):
            for d in divs:
                nxt.append(d * pe)
            pe *= p
        divs = nxt
    return divs


def enumerate_three_prime_carmichaels(
    limit_x: int,
) -> list[tuple[int, int, int, int]]:
    """Enumerate all 3-prime Carmichael numbers n = p*q*r < limit_x (p < q < r).

    Uses an exact Korselt/Pinch divisor parametrization:
      L = gcd(p - 1, q - 1), u = (p - 1) / L, v = (q - 1) / L with gcd(u, v) = 1,
      C = (p*q - 1) / (r - 1) in [2, p - 1], and (p + C) = m_v * v with m_v === -L (mod u).
    """
    p_max = round(limit_x ** (1.0 / 3.0)) + 10
    while (p_max - 1) ** 3 >= limit_x:
        p_max -= 1
    q_max = math.isqrt(limit_x // 3) + 1

    is_pr = bytearray([1]) * (q_max + 1)
    is_pr[0] = 0
    is_pr[1] = 0
    for i in range(2, math.isqrt(q_max) + 1):
        if is_pr[i]:
            is_pr[i * i :: i] = bytearray(len(is_pr[i * i :: i]))
    primes_p = [p for p in range(3, p_max) if is_pr[p]]

    spf = list(range(p_max + 1))
    for i in range(2, math.isqrt(p_max) + 1):
        if spf[i] == i:
            for j in range(i * i, p_max + 1, i):
                if spf[j] == j:
                    spf[j] = i

    def _fast_prime(n: int) -> bool:
        return bool(is_pr[n]) if n <= q_max else is_prime(n)

    found: set[tuple[int, int, int, int]] = set()
    gcd_ = math.gcd
    for p in primes_p:
        pm1 = p - 1
        q_upper = math.isqrt(limit_x // p + 1) - 1
        if q_upper <= p:
            continue
        two_pm1 = 2 * p - 1
        p2 = p * p
        for big_l in _divisors_from_spf(pm1, spf):
            u = pm1 // big_l
            mv0 = (-big_l) % u or u
            v_min = (p + big_l) // big_l
            mv_min_x = (p2 * big_l * big_l * v_min) // limit_x
            mv_start = mv0
            if mv_start < mv_min_x:
                mv_start += u * ((mv_min_x - mv_start + u - 1) // u)
            if mv_start * v_min > two_pm1:
                continue
            v_max_base = min(two_pm1 // mv_start, (q_upper - 1) // big_l)
            if v_min > v_max_base:
                continue
            l_odd = big_l & 1
            mv_max = two_pm1 // v_min
            p2l2 = p2 * big_l * big_l
            n_v = (v_max_base - v_min) // (2 if l_odd else 1) + 1
            n_mv = (mv_max - mv_start) // u + 1

            if n_v <= n_mv:
                v0 = v_min + (1 if (l_odd and (v_min & 1)) else 0)
                step = 2 if l_odd else 1
                for v in range(v0, v_max_base + 1, step):
                    q = 1 + big_l * v
                    if not is_pr[q] or gcd_(u, v) != 1:
                        continue
                    pq = p * q
                    r_max = (limit_x - 1) // pq
                    if r_max <= q:
                        continue
                    upv = u + p * v
                    m_max = (r_max - 1) // big_l
                    if m_max <= v:
                        continue
                    c_min = max(2, (upv + m_max - 1) // m_max)
                    c_max = min(p - 1, upv // (v + 1))
                    if c_min > c_max:
                        continue
                    mv_lo = (p + c_min + v - 1) // v
                    mv_hi = (p + c_max) // v
                    mvs = (mv_hi - mv_lo) // u + 1
                    m_lo = v + 1 + (1 if (l_odd and ((v + 1) & 1)) else 0)
                    ms = (m_max - m_lo) // step + 1
                    if ms <= mvs:
                        for m in range(m_lo, m_max + 1, step):
                            if upv % m == 0:
                                c_val = upv // m
                                if c_min <= c_val <= c_max and (p + c_val) % v == 0:
                                    mv_val = (p + c_val) // v
                                    if (mv_val + big_l) % u == 0:
                                        r = 1 + big_l * m
                                        if (q * r - 1) % pm1 == 0 and _fast_prime(r):
                                            found.add((pq * r, p, q, r))
                    else:
                        mvs0 = mv0
                        if mvs0 < mv_lo:
                            mvs0 += u * ((mv_lo - mvs0 + u - 1) // u)
                        for mv in range(mvs0, mv_hi + 1, u):
                            c_val = mv * v - p
                            if upv % c_val == 0:
                                m = upv // c_val
                                if not (l_odd and (m & 1)):
                                    r = 1 + big_l * m
                                    if (q * r - 1) % pm1 == 0 and _fast_prime(r):
                                        found.add((pq * r, p, q, r))
            else:
                for mv in range(mv_start, mv_max + 1, u):
                    if mv % p == 0:
                        continue
                    v_hi = min(two_pm1 // mv, v_max_base, (mv * limit_x) // p2l2)
                    v_lo = max(v_min, (p + 2 + mv - 1) // mv)
                    if v_lo > v_hi:
                        continue
                    step = 2 if l_odd else 1
                    if l_odd and (v_lo & 1):
                        v_lo += 1
                    for v in range(v_lo, v_hi + 1, step):
                        q = 1 + big_l * v
                        if not is_pr[q] or gcd_(u, v) != 1:
                            continue
                        c_val = mv * v - p
                        upv = u + p * v
                        if upv % c_val == 0:
                            m = upv // c_val
                            if m > v and not (l_odd and (m & 1)):
                                r = 1 + big_l * m
                                pq = p * q
                                if (
                                    pq * r < limit_x
                                    and (q * r - 1) % pm1 == 0
                                    and _fast_prime(r)
                                ):
                                    found.add((pq * r, p, q, r))
    return sorted(found)


def uniform_ks_stat(xs: list[float]) -> float:
    """Exact one-sample Kolmogorov-Smirnov statistic D_n against Uniform[0, 1]."""
    s = sorted(xs)
    n = len(s)
    d_max = 0.0
    for i, x in enumerate(s, 1):
        d1 = i / n - x
        d2 = x - (i - 1) / n
        d_max = max(d_max, d1, d2)
    return d_max


def mean_var_corr(
    xs: list[float], ys: list[float]
) -> tuple[float, float, float, float, float]:
    """Return (mean_x, var_x, mean_y, var_y, pearson_r) in pure stdlib."""
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    vx = sum((x - mx) ** 2 for x in xs) / n
    vy = sum((y - my) ** 2 for y in ys) / n
    cov = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / n
    r = cov / math.sqrt(vx * vy)
    return mx, vx, my, vy, r


# ---------------------------------------------------------------------------
# Verification 1: Theorem 1, Proposition 2, and Theorem 3
# ---------------------------------------------------------------------------


def verify_theorems_1_2_3(primes_500: list[int]) -> None:
    print("=" * 74)
    print(
        "[THEOREM 1, PROPOSITION 2, THEOREM 3] Prime-Power p-adic Extraction & Variants"
    )
    print("=" * 74)

    odd_primes = [p for p in primes_500 if p >= 3]
    bases = (2, 3, 5, 6, 7, 10)
    r_max = 6

    std_r1 = 0
    std_r1_pgtb = 0
    std_r1_pltb = 0
    std_rge2 = 0
    lte_strong = 0
    lte_exact_val = 0

    inv_r1 = 0
    inv_rge2 = 0
    inv_coupling = 0

    kth_r1 = {2: 0, 3: 0}
    kth_rge2 = {2: 0, 3: 0}
    kth_fast_mod = {2: 0, 3: 0}
    kth_excess_val = 0

    half_qr_r1 = 0
    half_qr_rge2 = 0
    half_qnr_r1 = 0
    half_qnr_even = 0
    half_qnr_odd = 0
    half_twisted = 0
    half_a1_law = 0

    for p in odd_primes:
        p_pows = [p**j for j in range(r_max + 2)]
        for b in bases:
            if b % p == 0:
                continue

            omega_max1 = hensel_teichmuller(b, p, r_max + 1)
            omega_max = omega_max1 % p_pows[r_max]
            d_digits = base_p_digits(omega_max, p, r_max)

            omega_inv_max = pow(omega_max, -1, p_pows[r_max])
            assert pow(omega_inv_max, p - 1, p_pows[r_max]) == 1
            d_inv_digits = base_p_digits(omega_inv_max, p, r_max)

            # Theorem 3(1) O(p) digit-coupling congruence
            c0 = (d_digits[0] * d_inv_digits[0]) // p
            assert (
                d_digits[0] * d_inv_digits[1] + d_digits[1] * d_inv_digits[0] + c0
            ) % p == 0
            inv_coupling += 1

            # Theorem 3(3) alpha_p(b) and universal Wieferich law
            alpha_max = hensel_alpha_half(b, p, r_max, omega_max)
            a_digits = base_p_digits(alpha_max, p, r_max)
            leg = legendre_exact(b, p)
            q_pb = ((pow(b, p - 1, p * p) - 1) // p) % p
            assert a_digits[1] == (pow(2, -1, p) * q_pb) % p
            half_a1_law += 1

            f_std_vals = [0] + [f_std(b, p_pows[j]) for j in range(1, r_max + 1)]
            f_inv_vals = [0] + [f_inv(b, p_pows[j]) for j in range(1, r_max + 1)]
            f_half_vals = [0] + [f_half(b, p_pows[j]) for j in range(1, r_max + 1)]
            f_k2_vals = [0] + [f_kth(b, 2, p_pows[j]) for j in range(1, r_max + 1)]
            f_k3_vals = [0] + [f_kth(b, 3, p_pows[j]) for j in range(1, r_max + 1)]

            # Exact LTE valuation base v_p(b^{p-1} - 1) for p <= 100
            v_base = p_adic_valuation(pow(b, p - 1, p**6) - 1, p) if p <= 100 else 0

            for r in range(1, r_max + 1):
                pr = p_pows[r]
                pr_prev = p_pows[r - 1]
                pr1 = p_pows[r + 1]

                # Strong LTE mod p^{r+1}
                assert omega_max % pr == f_std_vals[r]
                assert pow(b, pr, pr1) == omega_max1 % pr1
                lte_strong += 1

                # Exact LTE valuation v_p(b^{p^r} - omega_p(b)) == v_p(b^{p-1} - 1) + r
                if p <= 100 and r <= 3:
                    prec_v = v_base + r + 2
                    om_v = hensel_teichmuller(b, p, prec_v)
                    diff_v = (pow(b, pr, p**prec_v) - om_v) % (p**prec_v)
                    assert diff_v != 0 and p_adic_valuation(diff_v, p) == v_base + r
                    lte_exact_val += 1

                g_s = g_prime_power_direct(f_std_vals, r)
                g_i = g_prime_power_direct(f_inv_vals, r)
                g_h = g_prime_power_direct(f_half_vals, r)
                g_k2 = g_prime_power_direct(f_k2_vals, r)
                g_k3 = g_prime_power_direct(f_k3_vals, r)

                # Theorem 1
                if r == 1:
                    assert g_s == d_digits[0] == b % p
                    std_r1 += 1
                    if p > b:
                        assert g_s == b
                        std_r1_pgtb += 1
                    else:
                        std_r1_pltb += 1
                else:
                    assert g_s == d_digits[r - 1] * pr_prev
                    std_rge2 += 1

                # Theorem 3(1) Inverse
                if r == 1:
                    assert g_i == d_inv_digits[0] == pow(b, -1, p)
                    inv_r1 += 1
                else:
                    assert g_i == d_inv_digits[r - 1] * pr_prev
                    inv_rge2 += 1

                # Theorem 3(2) k-th power
                for k_val, g_kv in ((2, g_k2), (3, g_k3)):
                    if r == 1:
                        assert g_kv == g_s == d_digits[0]
                        kth_r1[k_val] += 1
                    else:
                        assert g_kv == g_s == d_digits[r - 1] * pr_prev
                        kth_rge2[k_val] += 1
                    if r <= 3 and p <= 100:
                        prec_k = r * k_val + 1
                        om_k = hensel_teichmuller(b, p, prec_k)
                        assert pow(b, p ** (r * k_val), p**prec_k) == om_k
                        kth_fast_mod[k_val] += 1
                        if r <= 2 and p <= 50:
                            prec_ex = prec_k + 6
                            om_ex = hensel_teichmuller(b, p, prec_ex)
                            mod_ex = p**prec_ex
                            d1_ex = (pow(b, pr, mod_ex) - om_ex) % mod_ex
                            dk_ex = (pow(b, p ** (r * k_val), mod_ex) - om_ex) % mod_ex
                            assert d1_ex != 0 and dk_ex != 0
                            assert (
                                p_adic_valuation(dk_ex, p) - p_adic_valuation(d1_ex, p)
                                == (k_val - 1) * r
                            )
                            kth_excess_val += 1

                # Theorem 3(3) Half-exponent dichotomy + Legendre-twisted anti-sequence
                if leg == 1:
                    if r == 1:
                        assert g_h == 1 == a_digits[0]
                        half_qr_r1 += 1
                    else:
                        target_h = a_digits[r - 1] * pr_prev
                        assert g_h == target_h
                        assert f_half_vals[r] - leg * f_half_vals[r - 1] == target_h
                        half_qr_rge2 += 1
                        half_twisted += 1
                else:
                    assert leg == -1
                    if r == 1:
                        assert g_h == p - 1
                        half_qnr_r1 += 1
                    else:
                        alpha_prev = alpha_max % pr_prev
                        twisted = f_half_vals[r] - leg * f_half_vals[r - 1]
                        if r % 2 == 0:
                            assert (
                                g_h == (a_digits[r - 1] - 1) * pr_prev + 2 * alpha_prev
                            )
                            assert twisted == (a_digits[r - 1] + 1) * pr_prev
                            half_qnr_even += 1
                        else:
                            assert (
                                g_h == (p - a_digits[r - 1]) * pr_prev - 2 * alpha_prev
                            )
                            assert twisted == (p - a_digits[r - 1]) * pr_prev
                            half_qnr_odd += 1
                        half_twisted += 1

    assert std_r1 == 559 and std_r1_pgtb == 553 and std_r1_pltb == 6
    assert std_rge2 == 2795 and lte_strong == 3354
    assert inv_r1 == 559 and inv_rge2 == 2795 and inv_coupling == 559
    assert kth_r1[2] == 559 and kth_rge2[2] == 2795 and kth_fast_mod[2] == 417
    assert kth_r1[3] == 559 and kth_rge2[3] == 2795 and kth_fast_mod[3] == 417
    assert kth_excess_val == 316
    assert half_qr_r1 == 267 and half_qr_rge2 == 1335
    assert half_qnr_r1 == 292 and half_qnr_even == 876 and half_qnr_odd == 584
    assert half_twisted == 2795 and half_a1_law == 559

    print(
        f"  [EXACT] Theorem 1: r=1 ({std_r1}/559; p>b: {std_r1_pgtb}, p<b: {std_r1_pltb}), "
        f"r=2..6 ({std_rge2}/2795), LTE mod p^(r+1) ({lte_strong}/3354), "
        f"exact LTE v_p ({lte_exact_val}/{lte_exact_val})."
    )
    print(
        f"  [EXACT] Theorem 3(1) Inverse: r=1 ({inv_r1}/559), r>=2 ({inv_rge2}/2795), "
        f"O(p) digit coupling ({inv_coupling}/559)."
    )
    print(
        f"  [EXACT] Theorem 3(2) k-th power: k=2,3 exact match ({kth_rge2[2]}/2795 each), "
        f"mod p^(rk+1) ({kth_fast_mod[2]}/417 each), exact excess (k-1)r ({kth_excess_val}/316)."
    )
    print(
        f"  [EXACT] Theorem 3(3) Half-exponent: QR({half_qr_r1}+{half_qr_rge2}), "
        f"QNR({half_qnr_r1}+{half_qnr_even}+{half_qnr_odd}), "
        f"Legendre-twisted ({half_twisted}/2795), universal a_1 law ({half_a1_law}/559)."
    )

    # Proposition 2(1): p = 2 boundary law
    odd_bases_p2 = (3, 5, 7, 9, 11, 13, 15)
    p2_checks = 0
    mu2_mismatch_3mod4 = 0
    for b in odd_bases_p2:
        v2_base = p_adic_valuation(b * b - 1, 2)
        f_s = [0] + [f_std(b, 1 << j) for j in range(1, 9)]
        f_i = [0] + [f_inv(b, 1 << j) for j in range(1, 9)]
        f_k2 = [0] + [f_kth(b, 2, 1 << j) for j in range(1, 9)]
        f_k3 = [0] + [f_kth(b, 3, 1 << j) for j in range(1, 9)]
        f_h = [0] + [f_half(b, 1 << j) for j in range(1, 9)]
        for r in range(1, 9):
            exp_g = 1 if r == 1 else 0
            assert g_prime_power_direct(f_s, r) == exp_g
            assert g_prime_power_direct(f_i, r) == exp_g
            assert g_prime_power_direct(f_k2, r) == exp_g
            assert g_prime_power_direct(f_k3, r) == exp_g
            assert g_prime_power_direct(f_h, r) == exp_g
            exp_v2 = v2_base + r - 1
            mod_chk = 1 << (exp_v2 + 3)
            actual_v2 = p_adic_valuation((pow(b, 1 << r, mod_chk) - 1) % mod_chk, 2)
            assert actual_v2 == exp_v2 and actual_v2 >= r + 2
            if r >= 2 and b % 4 == 3:
                assert exp_g != (1 << (r - 1))
                mu2_mismatch_3mod4 += 1
            p2_checks += 1
    assert p2_checks == 56 and mu2_mismatch_3mod4 == 28

    # Proposition 2(2): p | b boundary law
    div_bases = (2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 25, 27, 30, 49, 100)
    div_checks = 0
    div_pairs = 0
    for b in div_bases:
        for p in primes_500:
            if b % p != 0:
                continue
            div_pairs += 1
            vp = p_adic_valuation(b, p)
            f_s = [0] + [f_std(b, p**j) for j in range(1, 9)]
            f_k2 = [0] + [f_kth(b, 2, p**j) for j in range(1, 9)]
            f_k3 = [0] + [f_kth(b, 3, p**j) for j in range(1, 9)]
            f_h = [0] + [f_half(b, p**j) for j in range(1, 9)]
            for r in range(1, 9):
                assert vp * (p**r) > r and vp * ((p**r) // 2) >= r
                assert g_prime_power_direct(f_s, r) == 0
                assert g_prime_power_direct(f_k2, r) == 0
                assert g_prime_power_direct(f_k3, r) == 0
                assert g_prime_power_direct(f_h, r) == 0
                div_checks += 1
    assert div_pairs == 23 and div_checks == 184
    print(
        f"  [EXACT] Proposition 2: p=2 odd b ({p2_checks}/56 across all 5 operators; "
        f"mu_2 collapse {mu2_mismatch_3mod4}/28), p|b ({div_checks}/184 across {div_pairs} pairs)."
    )


# ---------------------------------------------------------------------------
# Verification 2: Theorem 4 (Shift Identity & Wieferich Census)
# ---------------------------------------------------------------------------


def verify_theorem_4(primes_10k: list[int]) -> dict[str, object]:
    print("=" * 74)
    print(
        "[THEOREM 4] Shift Identity & Wieferich / Higher-Order Zero Census (p <= 10,000)"
    )
    print("=" * 74)

    odd_primes = [p for p in primes_10k if p >= 3]
    assert len(odd_primes) == 1228

    expected_zeros = {
        2: ([1093, 3511], [1093, 3511], [3343], []),
        3: ([11], [11], [103], [29, 739]),
        5: ([], [], [7, 17, 953], [13, 6553]),
        7: ([3], [5], [3], [3, 19, 263]),
        10: ([3, 487], [3, 487], [3, 19, 7561], [3, 17, 7211]),
    }
    for groups in expected_zeros.values():
        for plist in groups:
            for p_const in plist:
                assert is_prime(p_const), f"{p_const} must be prime"

    shift_checks = 0
    census_hasher = hashlib.sha256()
    entries_summary: dict[str, dict[str, object]] = {}

    for b in (2, 3, 5, 7, 10):
        z_d1: list[int] = []
        z_wief: list[int] = []
        z_d2: list[int] = []
        z_d3: list[int] = []
        z_super: list[int] = []
        u1: list[float] = []
        u2: list[float] = []
        pair_count = 0

        for p in odd_primes:
            if b % p == 0:
                continue
            pair_count += 1
            p2 = p * p
            p3 = p2 * p
            p4 = p3 * p

            f1 = pow(b, p, p)
            f2 = pow(b, p2, p2)
            f3 = pow(b, p3, p3)
            f4 = pow(b, p4, p4)

            d1 = (f2 - f1) // p
            d2 = (f3 - f2) // p2
            d3 = (f4 - f3) // p3

            b0 = b % p
            b1 = (b // p) % p
            bp_m1_p2 = pow(b, p - 1, p2)
            q_pb = ((bp_m1_p2 - 1) // p) % p
            assert d1 == (b1 + b0 * q_pb) % p
            shift_checks += 1

            is_wief = bp_m1_p2 == 1
            census_hasher.update(
                f"{b},{p},{d1},{d2},{d3},{int(is_wief)}\n".encode("ascii")
            )
            if is_wief:
                z_wief.append(p)
            if pow(b, p - 1, p3) == 1:
                z_super.append(p)
            if d1 == 0:
                z_d1.append(p)
            if d2 == 0:
                z_d2.append(p)
            if d3 == 0:
                z_d3.append(p)
            if p > b:
                assert (d1 == 0) == is_wief
                assert (d1 == 0 and d2 == 0) == (pow(b, p - 1, p3) == 1)

            u1.append(d1 / p)
            u2.append(d2 / p)

        exp_d1, exp_w, exp_d2, exp_d3 = expected_zeros[b]
        assert z_d1 == exp_d1 and z_wief == exp_w and z_d2 == exp_d2 and z_d3 == exp_d3
        assert z_super == []
        entries_summary[str(b)] = {
            "count": pair_count,
            "d1_zero_all": z_d1,
            "d1_zero_p_gt_b": [p for p in z_d1 if p > b],
            "wieferich_primes": z_wief,
            "d2_zero_all": z_d2,
            "d2_zero_p_gt_b": [p for p in z_d2 if p > b],
            "d3_zero_all": z_d3,
            "d3_zero_p_gt_b": [p for p in z_d3 if p > b],
            "super_wieferich": z_super,
        }
        m1, v1, m2, v2, corr = mean_var_corr(u1, u2)
        ks1 = uniform_ks_stat(u1)
        ks2 = uniform_ks_stat(u2)
        if b == 2:
            hist_b2 = [0] * 10
            for val in u1:
                hist_b2[min(9, int(val * 10))] += 1
            assert hist_b2 == [123, 127, 127, 127, 120, 144, 113, 112, 124, 111]
        print(
            f"  [EMP] b={b:2d} (n={len(u1)}): d1/p(mean={m1:.6f}, var={v1:.6f}, D={ks1:.5f}), "
            f"d2/p(mean={m2:.6f}, var={v2:.6f}, D={ks2:.5f}), r={corr:+.6f}"
        )

    assert shift_checks == 6136

    # Scaling diagnostic up to p <= 100,000: confirm r_12 and D_KS decay as 1/sqrt(n)
    primes_100k, _, _ = sieve_primes_mu_spf(100_000)
    odd_primes_100k = [p for p in primes_100k if p >= 3]
    assert len(odd_primes_100k) == 9591
    scaling_100k: dict[str, dict[str, float | int]] = {}
    for b in (2, 3, 5, 7, 10):
        u1_hi: list[float] = []
        u2_hi: list[float] = []
        for p in odd_primes_100k:
            if b % p == 0:
                continue
            p2 = p * p
            p3 = p2 * p
            f1 = b % p
            f2 = pow(b, p2, p2)
            f3 = pow(b, p3, p3)
            u1_hi.append(((f2 - f1) // p) / p)
            u2_hi.append(((f3 - f2) // p2) / p)
        _, _, _, _, corr_hi = mean_var_corr(u1_hi, u2_hi)
        ks1_hi = uniform_ks_stat(u1_hi)
        ks2_hi = uniform_ks_stat(u2_hi)
        assert ks1_hi < 0.015 and ks2_hi < 0.015 and abs(corr_hi) < 0.02
        scaling_100k[str(b)] = {
            "count": len(u1_hi),
            "ks_u1": round(ks1_hi, 5),
            "ks_u2": round(ks2_hi, 5),
            "corr_12": round(corr_hi, 5),
        }
    print(
        f"  [EMP] p<=100,000 scaling (n=9590..9591): max D_KS(u1)={max(v['ks_u1'] for v in scaling_100k.values()):.5f}, "
        f"max D_KS(u2)={max(v['ks_u2'] for v in scaling_100k.values()):.5f}, "
        f"b=7 r_12={scaling_100k['7']['corr_12']:+.5f}."
    )

    # Order-5 zero g_2(7^5) = g_3(7^5) = 0, and verify 7^5 = 16,807 is unique odd prime power <= 50,000
    assert pow(2, 7**5, 7**5) - pow(2, 7**4, 7**4) == 0
    assert pow(3, 7**5, 7**5) - pow(3, 7**4, 7**4) == 0
    print(
        f"  [EXACT] Shift identity d_1 == (b_1 + b_0 q_p(b)) mod p verified on {shift_checks}/6136 pairs."
    )
    print(
        "  [EXACT] Census verified (Wieferich, d2=0, d3=0, 0 super-Wieferich, order-5 g_2(7^5)=g_3(7^5)=0)."
    )
    return {
        "prime_limit": 10_000,
        "odd_primes_count": len(odd_primes),
        "bases": [2, 3, 5, 7, 10],
        "total_checks": shift_checks,
        "census_sha256": census_hasher.hexdigest(),
        "entries_summary": entries_summary,
        "scaling_100k": scaling_100k,
    }


# ---------------------------------------------------------------------------
# Verification 3: Theorem 5 (Semiprimes, Sharp p <= b Taxonomy, Carmichael)
# ---------------------------------------------------------------------------


def verify_theorem_5(
    primes_50k: list[int],
    mu_50k: list[int],
    spf_50k: list[int],
    g_map: dict[int, list[int]],
) -> dict[str, object]:
    print("=" * 74)
    print(
        "[THEOREM 5] Semiprime Fermat-PSP Equivalence, Sharp p <= b Taxonomy & Carmichael"
    )
    print("=" * 74)

    limit = 50_000
    semiprimes: list[tuple[int, int, int]] = []
    for n in range(6, limit + 1):
        p = spf_50k[n]
        q = n // p
        if q > p and spf_50k[q] == q:
            semiprimes.append((n, p, q))
    assert len(semiprimes) == 12_062

    expected_psp_counts = {2: 25, 3: 26, 5: 28, 6: 36, 7: 23, 10: 19}
    expected_fp_le_50k = {2: [], 3: [], 5: [123], 6: [1555], 7: [57, 16805], 10: [111]}
    expected_fn_le_50k = {2: [], 3: [], 5: [], 6: [35, 185], 7: [6], 10: [33, 91, 259]}
    expected_nc_le_50k = {
        2: [],
        3: [6],
        5: [10, 15, 65],
        6: [6, 10, 15, 21],
        7: [14, 21, 133, 301],
        10: [6, 10, 15, 55, 505],
    }

    total_pgtb = 0
    for b in (2, 3, 5, 6, 7, 10):
        pgtb_cnt = 0
        psp_cnt = 0
        fps: list[int] = []
        fns: list[int] = []
        ncs: list[int] = []

        for n, p, q in semiprimes:
            fn = pow(b, n, n)
            rp = b % p
            rq = b % q
            gn = fn - rp - rq

            cond_g = gn == -b
            cond_psp = (math.gcd(b, n) == 1) and (pow(b, n - 1, n) == 1)
            cond_bn = fn == (b % n)

            if p > b:
                pgtb_cnt += 1
                assert cond_g == cond_psp
                assert cond_bn == cond_psp
                if cond_psp:
                    psp_cnt += 1
            else:
                # Strict disjointness on p <= b: never both g == -b and PSP
                assert not (cond_g and cond_psp)
                # Exact iff characterization of false positives
                fp_char = (
                    (p < b < q)
                    and (b % p != 0)
                    and (pow(b, q - 1, p) == 1)
                    and ((pow(b, p, q) - rp) % q == 0)
                )
                assert cond_g == fp_char
                if cond_g:
                    fps.append(n)
                if cond_psp:
                    exp_g = -rp if q > b else (b % n) - rp - rq
                    assert gn == exp_g and gn > -b
                    fns.append(n)
                if cond_bn and not cond_psp:
                    p_div = b % p == 0
                    q_div = b % q == 0
                    nc_char = (
                        (p_div and q_div)
                        or (p_div and not q_div and pow(b, p - 1, q) == 1)
                        or (q_div and not p_div and pow(b, q - 1, p) == 1)
                    )
                    assert nc_char and gn >= 0
                    if (p_div and q_div) or (p_div and not q_div and q > b):
                        assert gn == 0
                    ncs.append(n)

        total_pgtb += pgtb_cnt
        assert psp_cnt == expected_psp_counts[b]
        assert fps == expected_fp_le_50k[b]
        assert fns == expected_fn_le_50k[b]
        assert ncs == expected_nc_le_50k[b]

    assert total_pgtb == 39_452

    # Exhaustive ALL-OF-N finite false-positive catalog via prime divisors of b^p - (b mod p)
    expected_fp_all_n = {
        2: [],
        3: [],
        5: [(123, 3, 41)],
        6: [(1555, 5, 311)],
        7: [(57, 3, 19), (16805, 5, 3361)],
        10: [(111, 3, 37), (9999997, 7, 1428571)],
    }
    for b, exp_list in expected_fp_all_n.items():
        for _, p_exp, q_exp in exp_list:
            assert is_prime(p_exp) and is_prime(q_exp)
        found: list[tuple[int, int, int]] = []
        for p in primes_50k:
            if p >= b:
                break
            if b % p == 0:
                continue
            rp = b % p
            for q in prime_factors_trial(b**p - rp):
                assert is_prime(q)
                if q > b and pow(b, q - 1, p) == 1:
                    n = p * q
                    assert pow(b, n, n) - rp - b == -b
                    found.append((n, p, q))
        assert found == exp_list

    # Sharpness counterexample for ord_p(b) | (q-1) and genuine b=12 FP:
    # 12^5 - 2 = 2 * 5 * 149 * 167 (all prime factors verified)
    for p_c in (2, 5, 149, 167):
        assert is_prime(p_c)
    assert 12**5 - 2 == 2 * 5 * 149 * 167
    # Genuine b=12 false positive: n = 745 = 5 * 149 (ord_5(12) = 4 | 148)
    g12_745 = pow(12, 745, 745) - (12 % 5) - (12 % 149)
    assert pow(12, 149 - 1, 5) == 1
    assert g12_745 == -12 and pow(12, 744, 745) != 1
    # Genuine prime sharpness counterexample: q = 167 (n = 835 = 5 * 167, ord_5(12) = 4 nmid 166)
    g12_835 = pow(12, 835, 835) - (12 % 5) - (12 % 167)
    assert pow(12, 167 - 1, 5) != 1
    assert g12_835 == 489 and g12_835 != -12

    # Carmichael numbers <= 50,000 and exact 3-prime formula
    carm_count = 0
    for n in range(3, limit + 1):
        if spf_50k[n] == n:
            continue
        fac = factorize_spf(n, spf_50k)
        if is_carmichael(n, fac):
            carm_count += 1
            for p_f, _ in fac:
                assert is_prime(p_f)
            for b in (2, 3, 5, 7, 10):
                assert g_map[b][n] < 0
            if len(fac) == 3:
                p1, p2, p3 = fac[0][0], fac[1][0], fac[2][0]
                for b in (2, 3, 5, 7, 10):
                    if math.gcd(b, n) == 1:
                        exp_c = (
                            b
                            + (b % p1)
                            + (b % p2)
                            + (b % p3)
                            - (
                                f_std(b, p1 * p2)
                                + f_std(b, p1 * p3)
                                + f_std(b, p2 * p3)
                            )
                        )
                        assert g_map[b][n] == exp_c
    assert carm_count == 12

    # All 55 base-2 Fermat pseudoprimes <= 50,000 satisfy g_2(n) < 0
    psp2_count = 0
    for n in range(9, limit + 1, 2):
        if spf_50k[n] != n and pow(2, n - 1, n) == 1:
            psp2_count += 1
            assert g_map[2][n] < 0
    assert psp2_count == 55

    # Sharp positive Carmichael counterexample n = 294,409 = 37 * 73 * 109
    p1, p2, p3 = 37, 73, 109
    assert all(is_prime(p) for p in (p1, p2, p3))
    n_carm = p1 * p2 * p3
    assert n_carm == 294_409
    assert all((n_carm - 1) % (p - 1) == 0 for p in (p1, p2, p3))
    assert f_std(2, p1 * p2) == 2 and f_std(2, p1 * p3) == 2 and f_std(2, p2 * p3) == 2
    g2_carm = 4 * 2 - (f_std(2, p1 * p2) + f_std(2, p1 * p3) + f_std(2, p2 * p3))
    assert g2_carm == 2

    # Theorem (3-Prime Carmichael Bound): all 31 three-prime Carmichaels < 3e6
    carm3_limit = 3_000_000
    primes_1000 = [p for p in primes_50k if 3 <= p <= 1000]
    carm3_list: list[tuple[int, int, int, int]] = []
    for i, q1 in enumerate(primes_1000):
        if q1**3 >= carm3_limit:
            break
        for q2 in primes_1000[i + 1 :]:
            q12 = q1 * q2
            if q12 * q2 >= carm3_limit:
                break
            m = q12 - 1
            lcm_12 = math.lcm(q1 - 1, q2 - 1)
            for k in range(1, q1 + 1):
                if m % k == 0:
                    q3 = m // k + 1
                    if (
                        q3 > q2
                        and q12 * q3 < carm3_limit
                        and (q12 * q3 - 1) % lcm_12 == 0
                        and is_prime(q3)
                    ):
                        carm3_list.append((q12 * q3, q1, q2, q3))
    carm3_list.sort()
    assert len(carm3_list) == 31

    carm3_nonneg: list[int] = []
    carm3_max_g2 = -(10**9)
    for n3, q1, q2, q3 in carm3_list:
        assert is_prime(q1) and is_prime(q2) and is_prime(q3)
        pairs = (q1 * q2, q1 * q3, q2 * q3)
        f_pairs = [f_std(2, pr) for pr in pairs]
        assert all(fv >= 2 for fv in f_pairs)
        g2_val = 8 - sum(f_pairs)
        assert g2_val <= 2
        assert (g2_val == 2) == all(fv == 2 for fv in f_pairs)
        carm3_max_g2 = max(carm3_max_g2, g2_val)
        if g2_val >= 0:
            carm3_nonneg.append(n3)
    assert carm3_max_g2 == 2 and carm3_nonneg == [294_409]

    # Corollary (Chernick Criterion): all 16 Chernick numbers (6k+1)(12k+1)(18k+1), k < 400
    chernick_cases: list[tuple[int, int, int]] = []
    for k in range(1, 400):
        c1, c2, c3 = 6 * k + 1, 12 * k + 1, 18 * k + 1
        if is_prime(c1) and is_prime(c2) and is_prime(c3):
            nc = c1 * c2 * c3
            assert all((nc - 1) % (p - 1) == 0 for p in (c1, c2, c3))
            g2_ch = 8 - (f_std(2, c1 * c2) + f_std(2, c1 * c3) + f_std(2, c2 * c3))
            is_pos_cond = (k % 2 == 0) and (pow(2, (c3 - 1) // 3, c3) == 1)
            if is_pos_cond:
                assert g2_ch == 2
            else:
                assert g2_ch <= -5
            chernick_cases.append((k, nc, g2_ch))
    assert len(chernick_cases) == 16
    chernick_pos_k = [k for k, _, g_val in chernick_cases if g_val > 0]
    assert chernick_pos_k == [6, 100, 216, 370]

    # Base-3 sharp positive hit: n = 512,461 = 31 * 61 * 271
    b3_factors = (31, 61, 271)
    assert all(is_prime(p) for p in b3_factors)
    n_b3 = 31 * 61 * 271
    assert n_b3 == 512_461
    assert all((n_b3 - 1) % (p - 1) == 0 for p in b3_factors)
    assert (
        f_std(3, 31 * 61) == 3 and f_std(3, 31 * 271) == 3 and f_std(3, 61 * 271) == 3
    )
    g3_b3 = 4 * 3 - (f_std(3, 31 * 61) + f_std(3, 31 * 271) + f_std(3, 61 * 271))
    assert g3_b3 == 3

    # Sweep b in {3, 5, 7, 10} across coprime 3-prime Carmichael numbers < 3e6
    carm3_base_sweep: dict[str, dict[str, object]] = {}
    expected_sweep = {
        3: (30, 3, 512_461, [512_461]),
        5: (28, -145, 561, []),
        7: (25, -144, 561, []),
        10: (28, -64, 561, []),
    }
    for sb in (3, 5, 7, 10):
        max_gb = -(10**9)
        max_n3 = -1
        pos_gb: list[int] = []
        count_coprime = 0
        for n3, q1, q2, q3 in carm3_list:
            if math.gcd(sb, n3) != 1:
                continue
            count_coprime += 1
            gb_val = (
                f_std(sb, n3)
                - (f_std(sb, q1 * q2) + f_std(sb, q1 * q3) + f_std(sb, q2 * q3))
                + (f_std(sb, q1) + f_std(sb, q2) + f_std(sb, q3))
            )
            assert gb_val <= sb
            if gb_val > max_gb:
                max_gb = gb_val
                max_n3 = n3
            if gb_val > 0:
                pos_gb.append(n3)
        exp_cnt_sb, exp_max_sb, exp_argmax_sb, exp_pos_sb = expected_sweep[sb]
        assert (
            count_coprime == exp_cnt_sb
            and max_gb == exp_max_sb
            and max_n3 == exp_argmax_sb
            and pos_gb == exp_pos_sb
        )
        carm3_base_sweep[str(sb)] = {
            "count_coprime": count_coprime,
            "max_g": max_gb,
            "argmax_n": max_n3,
            "positive_n": pos_gb,
            "all_le_b": True,
        }

    # Extended exhaustive 3-prime Carmichael sweep up to 10^12
    carm3_1e12_limit = 10**12
    carm3_1e12 = enumerate_three_prime_carmichaels(carm3_1e12_limit)
    assert len(carm3_1e12) == 1000
    assert [x for x in carm3_1e12 if x[0] < carm3_limit] == carm3_list

    expected_decade_counts = {
        4: 7,
        5: 12,
        6: 23,
        7: 47,
        8: 84,
        9: 172,
        10: 335,
        11: 590,
        12: 1000,
    }
    for exp_dec, exp_cnt_dec in expected_decade_counts.items():
        cutoff = 10**exp_dec
        assert sum(1 for n3, _, _, _ in carm3_1e12 if n3 < cutoff) == exp_cnt_dec

    for n3, q1, q2, q3 in carm3_1e12:
        assert 3 <= q1 < q2 < q3 and n3 == q1 * q2 * q3 < carm3_1e12_limit
        assert is_prime(q1) and is_prime(q2) and is_prime(q3)
        assert (
            (n3 - 1) % (q1 - 1) == 0
            and (n3 - 1) % (q2 - 1) == 0
            and (n3 - 1) % (q3 - 1) == 0
        )

    expected_1e12_sweep = {
        2: (1000, 2, -88, 14, 5),
        3: (999, 3, -63, 21, 11),
        5: (997, 5, -145, 15, 3),
        7: (994, 7, -144, 16, 7),
        10: (997, 10, -64, 13, 2),
    }
    carm3_1e12_sweep: dict[str, dict[str, object]] = {}
    for sb in (2, 3, 5, 7, 10):
        count_cop = 0
        max_gb = -(10**18)
        max_n3 = -1
        max_neg_gb = -(10**18)
        pos_list: list[int] = []
        chernick_pos_cnt = 0
        for n3, q1, q2, q3 in carm3_1e12:
            if math.gcd(sb, n3) != 1:
                continue
            count_cop += 1
            if q1 > sb:
                assert (
                    f_std(sb, q1 * q2) >= 2
                    and f_std(sb, q1 * q3) >= 2
                    and f_std(sb, q2 * q3) >= 2
                )
            gb_val = (
                f_std(sb, n3)
                - (f_std(sb, q1 * q2) + f_std(sb, q1 * q3) + f_std(sb, q2 * q3))
                + (f_std(sb, q1) + f_std(sb, q2) + f_std(sb, q3))
            )
            assert gb_val <= sb
            if gb_val > max_gb:
                max_gb = gb_val
                max_n3 = n3
            if gb_val < 0 and gb_val > max_neg_gb:
                max_neg_gb = gb_val
            if gb_val >= 0:
                assert gb_val == sb
                pos_list.append(n3)
                if (q1 - 1) % 6 == 0 and q2 == 2 * q1 - 1 and q3 == 3 * q1 - 2:
                    chernick_pos_cnt += 1
        exp_c, exp_m, exp_mn, exp_pc, exp_chc = expected_1e12_sweep[sb]
        assert (
            count_cop == exp_c
            and max_gb == exp_m
            and max_neg_gb == exp_mn
            and len(pos_list) == exp_pc
            and chernick_pos_cnt == exp_chc
        )
        carm3_1e12_sweep[str(sb)] = {
            "count_coprime": count_cop,
            "max_g": max_gb,
            "argmax_n": max_n3,
            "max_negative_g": max_neg_gb,
            "positive_count": len(pos_list),
            "positive_chernick_count": chernick_pos_cnt,
            "positive_n": pos_list,
            "all_le_b": True,
            "all_nonnegative_equal_b": True,
        }

    # Extended Chernick sweep for 1 <= k <= 10,000
    chernick_10k: list[tuple[int, int, int]] = []
    for k in range(1, 10_001):
        c1, c2, c3 = 6 * k + 1, 12 * k + 1, 18 * k + 1
        if is_prime(c1) and is_prime(c2) and is_prime(c3):
            nc = c1 * c2 * c3
            assert all((nc - 1) % (p - 1) == 0 for p in (c1, c2, c3))
            g2_ch = 8 - (f_std(2, c1 * c2) + f_std(2, c1 * c3) + f_std(2, c2 * c3))
            is_pos_cond = (k % 2 == 0) and (pow(2, (c3 - 1) // 3, c3) == 1)
            if is_pos_cond:
                assert g2_ch == 2
            else:
                assert g2_ch <= -5
            chernick_10k.append((k, nc, g2_ch))
    assert len(chernick_10k) == 159
    chernick_10k_pos_k = [k for k, _, g_val in chernick_10k if g_val > 0]
    chernick_10k_even = sum(1 for k, _, _ in chernick_10k if k % 2 == 0)
    assert len(chernick_10k_pos_k) == 23 and chernick_10k_even == 76

    print(
        f"  [EXACT] Semiprime p>b biconditional verified on {total_pgtb:,}/39,452 pairs across 6 bases."
    )
    print(
        "  [EXACT] Sharp p<=b taxonomy (all FP/FN/non-coprime + complete N catalog + b=12 q=167/745) verified."
    )
    print(
        f"  [EXACT] All {carm_count} Carmichael numbers (5 bases) and {psp2_count} base-2 PSPs <= 50,000 have g<0; "
        f"sharp positive Carmichael n={n_carm}=37*73*109 has g_2={g2_carm}."
    )
    print(
        f"  [EXACT] 3-prime Carmichael bound verified on {len(carm3_list)}/31 cases < 3e6 (unique >=0: 294,409) "
        f"and ALL {len(carm3_1e12)}/1,000 cases < 10^12 (coprime counts=(1000,999,997,994,997), "
        f"all g_b <= b, positive hits=[14,21,15,16,13] all attaining +b); "
        f"Chernick k<=10,000: {len(chernick_10k)}/159 cases ({len(chernick_10k_pos_k)}/23 with g_2=+2, "
        f"{len(chernick_10k_pos_k)/len(chernick_10k):.4f} vs 1/6; {chernick_10k_even} even k)."
    )
    return {
        "b2_positive_294409": {
            "n": n_carm,
            "factors": [p1, p2, p3],
            "pairwise_f2": {
                f"{p1}*{p2}": f_std(2, p1 * p2),
                f"{p1}*{p3}": f_std(2, p1 * p3),
                f"{p2}*{p3}": f_std(2, p2 * p3),
            },
            "g_2": g2_carm,
            "chernick_k": 6,
        },
        "b3_positive_512461": {
            "n": n_b3,
            "factors": list(b3_factors),
            "pairwise_f3": {
                "31*61": f_std(3, 31 * 61),
                "31*271": f_std(3, 31 * 271),
                "61*271": f_std(3, 61 * 271),
            },
            "g_3": g3_b3,
        },
        "three_prime_carmichael_lt_3e6": {
            "count": len(carm3_list),
            "max_g2": carm3_max_g2,
            "nonnegative_n": carm3_nonneg,
            "base_sweep": carm3_base_sweep,
        },
        "three_prime_carmichael_lt_1e12": {
            "limit": carm3_1e12_limit,
            "count": len(carm3_1e12),
            "base_sweep": carm3_1e12_sweep,
        },
        "chernick_k_lt_400": {
            "count": len(chernick_cases),
            "positive_k": chernick_pos_k,
        },
        "chernick_k_le_10000": {
            "k_limit": 10_000,
            "count": len(chernick_10k),
            "even_k_count": chernick_10k_even,
            "odd_k_count": len(chernick_10k) - chernick_10k_even,
            "positive_count": len(chernick_10k_pos_k),
            "positive_proportion": round(len(chernick_10k_pos_k) / len(chernick_10k), 6),
            "positive_k": chernick_10k_pos_k,
        },
    }


# ---------------------------------------------------------------------------
# Verification 4: Theorem 6 (Dirichlet--Cesaro Identity, Distribution & ceexp)
# ---------------------------------------------------------------------------


def verify_theorem_6(
    mu_50k: list[int],
    spf_50k: list[int],
    f_map: dict[int, list[int]],
    g_map: dict[int, list[int]],
) -> tuple[dict[str, object], list[dict[str, object]]]:
    print("=" * 74)
    print(
        "[THEOREM 6] Dirichlet--Cesaro Identity, Global Distribution & ceexp Certification"
    )
    print("=" * 74)

    # 1. Independent sieve vs divisor-sum cross-check on g_2
    check_indices = list(range(1, 2001)) + [
        4096,
        10000,
        12345,
        29341,
        30030,
        41041,
        46657,
        50000,
    ]
    for idx in check_indices:
        assert g_map[2][idx] == g_direct_from_divisors(2, idx, mu_50k)
    print(
        f"  [EXACT] Dirichlet sieve cross-checked against divisor sum on {len(check_indices)} indices."
    )

    # 2. Exact Fraction Dirichlet--Cesaro convolution identity at X = 2,000 for b in {2, 3, 5}
    x_id = 2000
    for b in (2, 3, 5):
        fb = f_map[b]
        gb = g_map[b]
        lhs = sum((Fraction(gb[n], n) for n in range(1, x_id + 1)), Fraction(0))
        prefix = [Fraction(0)] * (x_id + 1)
        for d in range(1, x_id + 1):
            prefix[d] = prefix[d - 1] + Fraction(fb[d], d)
        rhs = Fraction(0)
        for m in range(1, x_id + 1):
            if mu_50k[m] != 0:
                rhs += Fraction(mu_50k[m], m) * prefix[x_id // m]
        assert lhs == rhs
    print(
        f"  [EXACT] Exact Fraction Dirichlet--Cesaro identity verified at X={x_id} for b in {{2,3,5}}."
    )

    # 3. Exact global distribution of g_2(n)/n over 1 <= n <= 50,000
    limit = 50_000
    g2 = g_map[2]
    min_frac = Fraction(g2[1], 1)
    max_frac = Fraction(g2[1], 1)
    argmin_n = 1
    argmax_n = 1
    zeros_n: list[int] = []
    neg_cnt = 0
    pos_cnt = 0
    for n in range(1, limit + 1):
        gn = g2[n]
        if gn == 0:
            zeros_n.append(n)
        elif gn < 0:
            neg_cnt += 1
        else:
            pos_cnt += 1
        if gn * min_frac.denominator < min_frac.numerator * n:
            min_frac = Fraction(gn, n)
            argmin_n = n
        if gn * max_frac.denominator > max_frac.numerator * n:
            max_frac = Fraction(gn, n)
            argmax_n = n

    assert argmin_n == 32_460 and min_frac == Fraction(-867, 1082)
    assert argmax_n == 12_876 and max_frac == Fraction(7063, 6438)
    assert all(is_prime(p) for p in (2, 3, 5, 29, 37, 541))
    assert argmin_n == (2**2) * 3 * 5 * 541
    assert argmax_n == (2**2) * 3 * 29 * 37
    assert len(zeros_n) == 125 and neg_cnt == 7151 and pos_cnt == 42_724

    zero_tax: Counter[str] = Counter()
    opp_zeros: list[int] = []
    for n in zeros_n:
        if n == 1:
            zero_tax["n_eq_1"] += 1
        elif (n & (n - 1)) == 0:
            zero_tax["power_of_2"] += 1
        elif n % 2 == 0:
            fac = factorize_spf(n, spf_50k)
            if len(fac) == 2 and fac[0][0] == 2 and fac[0][1] >= 2:
                zero_tax["2^a_times_odd_prime_pow_a_ge_2"] += 1
            else:
                zero_tax["other_even"] += 1
        else:
            fac = factorize_spf(n, spf_50k)
            if len(fac) == 1:
                zero_tax["odd_prime_power"] += 1
                opp_zeros.append(n)
            else:
                zero_tax["other_odd_composite"] += 1
    assert zero_tax["n_eq_1"] == 1
    assert zero_tax["power_of_2"] == 15
    assert zero_tax["2^a_times_odd_prime_pow_a_ge_2"] == 32
    assert zero_tax["other_even"] == 67
    assert zero_tax["other_odd_composite"] == 9
    assert zero_tax["odd_prime_power"] == 1 and opp_zeros == [16_807]
    print(
        f"  [EXACT] g_2(n)/n extrema (n<=50,000): min={min_frac} at n={argmin_n}, "
        f"max={max_frac} at n={argmax_n}; zeros=125 (unique odd p^r: 7^5=16,807)."
    )

    # 4. Empirical Cesaro convergence up to X = 200,000 (b=2) and multi-base at X = 50,000
    inv_zeta2 = 6.0 / (math.pi * math.pi)
    _, mu_200k, _ = sieve_primes_mu_spf(200_000)
    f2_hi, g2_hi = compute_g_all(2, 200_000, mu_200k)
    s_g = 0.0
    s_n = 0.0
    targets = {1000, 5000, 10_000, 50_000, 100_000, 150_000, 200_000}
    print("  [EMP] Cesaro convergence of (1/X) sum g_2(n)/n vs (6/pi^2) * mean(N_2):")
    for n in range(1, 200_001):
        s_g += g2_hi[n] / n
        s_n += f2_hi[n] / n
        if n in targets:
            mg = s_g / n
            mn = s_n / n
            print(
                f"    X={n:6d}: mean(g2/n)={mg:.7f}, mean(N2)={mn:.7f}, "
                f"(6/pi^2)*mean(N2)={inv_zeta2 * mn:.7f}, ratio={mg / mn:.7f}"
            )

    # 5. Real Teichmuller--Mobius constants Theta_{b,p} = sum_{r>=1} g_b(p^r) / p^{2r-1}
    #    Strict rational enclosures [A_R/p^R, (A_R+1)/p^R] + ceexp strict-maximal certification
    expected_certs = {
        (2, 5, 500): {
            "continued_fraction": (314, "c8d08ebbd789"),
            "engel": (32, "97212bd2c594"),
            "pierce": (39, "976e82102ded"),
            "luroth": (385, "24a22416e9a6"),
        },
        (3, 5, 500): {
            "continued_fraction": (339, "038c3371a130"),
            "engel": (46, "1f3e9d9cec63"),
            "pierce": (45, "86fca52462cd"),
            "luroth": (401, "fe066fb07f7b"),
        },
        (2, 7, 400): {
            "continued_fraction": (333, "38d307065f73"),
            "engel": (38, "348aaeb3ed86"),
            "pierce": (37, "b376b7e767dc"),
            "luroth": (388, "9e1094de5364"),
        },
        (2, 11, 300): {
            "continued_fraction": (305, "279bc887812e"),
            "engel": (33, "6050a64f355b"),
            "pierce": (36, "c85db3676041"),
            "luroth": (371, "17e427c7a0e5"),
        },
    }

    numerators: dict[tuple[int, int, int], int] = {}
    cert_records: list[dict[str, object]] = []
    cert_count = 0
    for (b, p, depth), map_specs in expected_certs.items():
        assert is_prime(p)
        om = hensel_teichmuller(b, p, depth)
        digits = base_p_digits(om, p, depth)
        # Cross-check leading 5 terms directly from g_b(p^r) / p^{2r-1}
        direct_sum = Fraction(0)
        prev_f = 0
        for r in range(1, 6):
            cur_f = pow(b, p**r, p**r)
            g_pr = cur_f - prev_f
            assert g_pr == digits[r - 1] * (p ** (r - 1))
            direct_sum += Fraction(g_pr, p ** (2 * r - 1))
            prev_f = cur_f
        a5 = 0
        for d in digits[:5]:
            a5 = a5 * p + d
        assert direct_sum == Fraction(a5, p**5)

        a_r = 0
        for d in digits:
            a_r = a_r * p + d
        numerators[(b, p, depth)] = a_r
        denom = p**depth
        lo = Fraction(a_r, denom)
        hi = Fraction(a_r + 1, denom)

        for mp, (exp_len, exp_sha) in map_specs.items():
            cert = certify_rational_interval(mp, lo, hi)
            ver = verify_certificate(cert, strict_maximal=True)
            assert ver.status == "OK"
            assert len(cert.terms) == exp_len
            assert cert.terms_sha256[:12] == exp_sha

            with force_stdlib():
                cert_std = certify_rational_interval(mp, lo, hi)
                ver_std = verify_certificate(cert_std, strict_maximal=True)
            assert ver_std.status == "OK"
            assert cert_std.terms == cert.terms
            assert cert_std.terms_sha256 == cert.terms_sha256
            assert cert_std.interval_sha256 == cert.interval_sha256

            cert_records.append(
                {
                    "algorithm": mp,
                    "b": b,
                    "certified_len": len(cert.terms),
                    "constant": f"Theta_{{{b},{p}}}",
                    "depth_R": depth,
                    "guarantee_level": cert.guarantee_level,
                    "interval_sha256": cert.interval_sha256,
                    "leading_terms": list(cert.terms[:6]),
                    "p": p,
                    "schema_version": cert.schema_version,
                    "status": ver.status,
                    "stdlib_parity": True,
                    "strict_maximal": True,
                    "terms_sha256": cert.terms_sha256,
                }
            )
            cert_count += 1

    # Exact complementarity law: Theta_{b,p} + Theta_{p-b,p} = 1 + 1/p
    assert numerators[(2, 5, 500)] + numerators[(3, 5, 500)] + 1 == 6 * (5**499)
    comp_primes = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]
    comp_depth = 60
    comp_pairs = 0
    for cp in comp_primes:
        denom_cp = cp**comp_depth
        target_sum = Fraction(1) + Fraction(1, cp)
        assert target_sum == Fraction(cp + 1, cp)
        for cb in range(1, cp):
            om_b = hensel_teichmuller(cb, cp, comp_depth)
            om_c = hensel_teichmuller(cp - cb, cp, comp_depth)
            d_b = base_p_digits(om_b, cp, comp_depth)
            d_c = base_p_digits(om_c, cp, comp_depth)
            assert d_c[0] == cp - d_b[0]
            assert all(d_c[j] == cp - 1 - d_b[j] for j in range(1, comp_depth))
            num_b = 0
            for d in d_b:
                num_b = num_b * cp + d
            num_c = 0
            for d in d_c:
                num_c = num_c * cp + d
            assert (
                Fraction(num_b, denom_cp)
                + Fraction(num_c, denom_cp)
                + Fraction(1, denom_cp)
                == target_sum
            )
            comp_pairs += 1
    assert comp_pairs == 312
    print(
        f"  [EXACT] Certified {cert_count}/16 strict-maximal ceexp certificates for "
        f"Theta_{{2,5}}, Theta_{{3,5}}, Theta_{{2,7}}, Theta_{{2,11}} "
        f"(default + force_stdlib() parity) and complementarity Theta_{{b,p}} + "
        f"Theta_{{p-b,p}} = 1 + 1/p across {comp_pairs} pairs for p in {comp_primes}."
    )

    # Full Theta_{b,p} grid (2 <= b <= 10, odd primes 3 <= p <= 47) via complementarity
    grid_primes = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]
    grid_depth = 150
    grid_maps = ("continued_fraction", "engel", "pierce", "luroth")
    canonical_cache: dict[
        tuple[int, int], tuple[int, dict[str, dict[str, object]], tuple[int, ...]]
    ] = {}
    grid_boundary = 0
    grid_rational = 0
    grid_canonical_i = 0
    grid_complementary_istar = 0
    grid_canonical_certs = 0
    grid_records: list[dict[str, object]] = []
    cf_samples: dict[str, list[tuple[int, int, int, tuple[int, ...]]]] = {
        "I": [],
        "I*": [],
    }

    for gp in grid_primes:
        denom_gp = gp**grid_depth
        comp_total_num = (gp + 1) * (gp ** (grid_depth - 1)) - 1
        target_sum_gp = Fraction(gp + 1, gp)
        for gb in range(2, 11):
            if gb % gp == 0:
                grid_boundary += 1
                grid_records.append(
                    {"b": gb, "p": gp, "regime": "boundary_zero", "code": "0"}
                )
                continue
            rem = gb % gp
            if rem == 1:
                grid_rational += 1
                grid_records.append(
                    {
                        "b": gb,
                        "p": gp,
                        "regime": "rational",
                        "code": "Q",
                        "value": f"1/{gp}",
                    }
                )
                continue
            if rem == gp - 1:
                grid_rational += 1
                grid_records.append(
                    {
                        "b": gb,
                        "p": gp,
                        "regime": "rational",
                        "code": "Q",
                        "value": "1",
                    }
                )
                continue

            r_min = min(rem, gp - rem)
            if (r_min, gp) not in canonical_cache:
                om_r = hensel_teichmuller(r_min, gp, grid_depth)
                d_r = base_p_digits(om_r, gp, grid_depth)
                num_r = 0
                for d_val in d_r:
                    num_r = num_r * gp + d_val
                # Exact complementarity check at grid_depth for every canonical pair
                om_comp = hensel_teichmuller(gp - r_min, gp, grid_depth)
                d_comp = base_p_digits(om_comp, gp, grid_depth)
                num_comp = 0
                for d_val in d_comp:
                    num_comp = num_comp * gp + d_val
                assert num_r + num_comp == comp_total_num
                assert (
                    Fraction(num_r, denom_gp)
                    + Fraction(num_comp, denom_gp)
                    + Fraction(1, denom_gp)
                    == target_sum_gp
                )

                lo_r = Fraction(num_r, denom_gp)
                hi_r = Fraction(num_r + 1, denom_gp)
                certs_r: dict[str, dict[str, object]] = {}
                cf_terms_r: tuple[int, ...] = ()
                for mp in grid_maps:
                    c_def = certify_rational_interval(mp, lo_r, hi_r)
                    v_def = verify_certificate(c_def, strict_maximal=True)
                    assert v_def.status == "OK"
                    with force_stdlib():
                        c_std = certify_rational_interval(mp, lo_r, hi_r)
                        v_std = verify_certificate(c_std, strict_maximal=True)
                    assert v_std.status == "OK"
                    assert c_std.terms == c_def.terms
                    assert c_std.terms_sha256 == c_def.terms_sha256
                    if mp == "continued_fraction":
                        cf_terms_r = tuple(c_def.terms)
                    certs_r[mp] = {
                        "certified_len": len(c_def.terms),
                        "terms_sha256": c_def.terms_sha256,
                    }
                    grid_canonical_certs += 1
                canonical_cache[(r_min, gp)] = (num_r, certs_r, cf_terms_r)

            num_min, certs_min, cf_terms_min = canonical_cache[(r_min, gp)]
            if rem <= (gp - 1) // 2:
                grid_canonical_i += 1
                cf_samples["I"].append((gb, gp, rem, cf_terms_min))
                grid_records.append(
                    {
                        "b": gb,
                        "p": gp,
                        "regime": "canonical_irrational",
                        "code": "I",
                        "r": rem,
                        "depth_R": grid_depth,
                        "certificates": certs_min,
                    }
                )
            else:
                # Derive exact interval via complementarity Theta_{r,p} + Theta_{p-r,p} = 1 + 1/p
                grid_complementary_istar += 1
                om_rem = hensel_teichmuller(rem, gp, grid_depth)
                d_rem = base_p_digits(om_rem, gp, grid_depth)
                num_rem = 0
                for d_val in d_rem:
                    num_rem = num_rem * gp + d_val
                assert num_rem == comp_total_num - num_min
                assert (
                    Fraction(num_min, denom_gp)
                    + Fraction(num_rem, denom_gp)
                    + Fraction(1, denom_gp)
                    == target_sum_gp
                )
                lo_c = Fraction(num_rem, denom_gp)
                hi_c = Fraction(num_rem + 1, denom_gp)
                certs_c: dict[str, dict[str, object]] = {}
                cf_terms_c: tuple[int, ...] = ()
                for mp in grid_maps:
                    c_c = certify_rational_interval(mp, lo_c, hi_c)
                    v_c = verify_certificate(c_c, strict_maximal=True)
                    assert v_c.status == "OK"
                    with force_stdlib():
                        c_c_std = certify_rational_interval(mp, lo_c, hi_c)
                        v_c_std = verify_certificate(c_c_std, strict_maximal=True)
                    assert v_c_std.status == "OK"
                    assert c_c_std.terms == c_c.terms
                    assert c_c_std.terms_sha256 == c_c.terms_sha256
                    if mp == "continued_fraction":
                        cf_terms_c = tuple(c_c.terms)
                    certs_c[mp] = {
                        "certified_len": len(c_c.terms),
                        "terms_sha256": c_c.terms_sha256,
                    }
                cf_samples["I*"].append((gb, gp, rem, cf_terms_c))
                grid_records.append(
                    {
                        "b": gb,
                        "p": gp,
                        "regime": "complementary_irrational",
                        "code": "I*",
                        "r": rem,
                        "complement_r": r_min,
                        "depth_R": grid_depth,
                        "certificates": certs_c,
                    }
                )

    grid_irrational = grid_canonical_i + grid_complementary_istar
    assert grid_boundary == 6 and grid_rational == 12
    assert grid_canonical_i == 93 and grid_complementary_istar == 15
    assert grid_irrational == 108 and len(grid_records) == 126
    assert len(canonical_cache) == 90 and grid_canonical_certs == 360
    print(
        f"  [EXACT] Certified Theta_{{b,p}} grid (2<=b<=10, 3<=p<=47): {len(grid_records)} pairs "
        f"(0: {grid_boundary}, Q: {grid_rational}, I: {grid_canonical_i}, I*: {grid_complementary_istar}; "
        f"irrational={grid_irrational} -> {len(canonical_cache)} canonical representatives, "
        f"{grid_canonical_certs} strict-maximal certs with stdlib parity)."
    )

    # Regime CF statistics: Khinchin geometric mean & Levy rate ln(q_n)/n for I vs I*
    khinchin_ref = 2.6854520010653064
    levy_ref = (math.pi * math.pi) / (12.0 * math.log(2.0))
    regime_cf_stats: dict[str, dict[str, object]] = {}
    for reg_key in ("I", "I*"):
        samples = cf_samples[reg_key]
        kh_vals: list[float] = []
        lv_vals: list[float] = []
        pq_lens: list[int] = []
        all_pqs: list[int] = []
        sum_log_q = 0.0
        for _, _, _, terms in samples:
            assert terms[0] == 0
            pqs = terms[1:]
            n_pq = len(pqs)
            pq_lens.append(n_pq)
            all_pqs.extend(pqs)
            kh_vals.append(math.exp(sum(math.log(a) for a in pqs) / n_pq))
            q_prev, q_curr = 0, 1
            for a in pqs:
                q_prev, q_curr = q_curr, a * q_curr + q_prev
            log_qn = math.log(q_curr)
            sum_log_q += log_qn
            lv_vals.append(log_qn / n_pq)

        tot_pq = len(all_pqs)
        kh_pool = math.exp(sum(math.log(a) for a in all_pqs) / tot_pq)
        kh_mean = sum(kh_vals) / len(kh_vals)
        kh_sd = math.sqrt(sum((x - kh_mean) ** 2 for x in kh_vals) / len(kh_vals))
        lv_pool = sum_log_q / tot_pq
        lv_mean = sum(lv_vals) / len(lv_vals)
        lv_sd = math.sqrt(sum((x - lv_mean) ** 2 for x in lv_vals) / len(lv_vals))
        lv_se = lv_sd / math.sqrt(len(lv_vals))
        assert abs(kh_mean - khinchin_ref) < 0.15
        assert abs(lv_mean - levy_ref) < 0.05
        regime_cf_stats[reg_key] = {
            "pair_count": len(samples),
            "distinct_constants": len({(r_v, p_v) for _, p_v, r_v, _ in samples}),
            "total_partial_quotients": tot_pq,
            "mean_pq_len": round(tot_pq / len(samples), 2),
            "min_pq_len": min(pq_lens),
            "max_pq_len": max(pq_lens),
            "khinchin_pooled": round(kh_pool, 5),
            "khinchin_mean": round(kh_mean, 5),
            "khinchin_sd": round(kh_sd, 5),
            "levy_pooled": round(lv_pool, 5),
            "levy_mean": round(lv_mean, 5),
            "levy_sd": round(lv_sd, 5),
            "levy_se": round(lv_se, 5),
        }
        print(
            f"  [EMP] CF stats regime {reg_key:2s} (pairs={len(samples):2d}, "
            f"mean_pq={tot_pq / len(samples):5.1f}): "
            f"K_pool={kh_pool:.4f}, K_mean={kh_mean:.4f} (sd={kh_sd:.4f}, ref={khinchin_ref:.4f}); "
            f"Levy_pool={lv_pool:.4f}, Levy_mean={lv_mean:.4f} (sd={lv_sd:.4f}, se={lv_se:.4f}, ref={levy_ref:.4f})."
        )

    global_extrema = {
        "limit": limit,
        "min": {
            "n": argmin_n,
            "factorization": format_factorization(factorize_spf(argmin_n, spf_50k)),
            "g_2": g2[argmin_n],
            "numerator": min_frac.numerator,
            "denominator": min_frac.denominator,
        },
        "max": {
            "n": argmax_n,
            "factorization": format_factorization(factorize_spf(argmax_n, spf_50k)),
            "g_2": g2[argmax_n],
            "numerator": max_frac.numerator,
            "denominator": max_frac.denominator,
        },
        "sign_counts": {
            "positive": pos_cnt,
            "negative": neg_cnt,
            "zero": len(zeros_n),
        },
    }
    theta_grid_summary = {
        "b_range": [2, 10],
        "primes": grid_primes,
        "depth_R": grid_depth,
        "total_pairs": len(grid_records),
        "boundary_zero_count": grid_boundary,
        "rational_count": grid_rational,
        "canonical_i_count": grid_canonical_i,
        "complementary_istar_count": grid_complementary_istar,
        "irrational_count": grid_irrational,
        "canonical_representatives": len(canonical_cache),
        "canonical_ceexp_certs": grid_canonical_certs,
        "regime_cf_statistics": {
            "khinchin_ref": round(khinchin_ref, 6),
            "levy_ref": round(levy_ref, 6),
            "regimes": regime_cf_stats,
        },
        "pairs": grid_records,
    }
    return global_extrema, cert_records, theta_grid_summary


def verify_doc_sync(
    theta_grid_manifest: dict[str, object],
    manifest_sha: str,
) -> None:
    """Assert tab:theta-grid cells/counts in .tex and hashes in README.md match verified outputs."""
    base_dir = Path(__file__).resolve().parent
    tex_path = base_dir / "mobius-teichmuller-anti-sequences.tex"
    tex_text = tex_path.read_text(encoding="utf-8")

    table_chunks = [
        blk
        for blk in tex_text.split(r"\begin{table}")
        if r"\label{tab:theta-grid}" in blk
    ]
    assert len(table_chunks) == 1, "Could not locate unique tab:theta-grid in .tex"
    tbl_block = table_chunks[0].split(r"\end{table}")[0]

    cap_match = re.search(
        r"\\caption\{(.*?)\}\\label\{tab:theta-grid\}",
        tbl_block,
        flags=re.DOTALL,
    )
    assert cap_match is not None, "Could not locate tab:theta-grid caption in .tex"
    cap_text = cap_match.group(1)

    expected_cap_tokens = [
        f"${theta_grid_manifest['total_pairs']}$ pairs",
        f"${theta_grid_manifest['boundary_zero_count']}$ pairs",
        f"${theta_grid_manifest['rational_count']}$ pairs",
        f"${theta_grid_manifest['canonical_i_count']}$ pairs",
        f"${theta_grid_manifest['complementary_istar_count']}$ pairs",
        f"${theta_grid_manifest['canonical_representatives']}$ distinct canonical",
        f"${theta_grid_manifest['canonical_ceexp_certs']}$ \\texttt{{ceexp}} certificates",
    ]
    for tok in expected_cap_tokens:
        assert tok in cap_text, f"Missing caption token '{tok}' in tab:theta-grid"

    tabular_blocks = re.findall(
        r"\\begin\{tabular\}.*?\\end\{tabular\}",
        tbl_block,
        flags=re.DOTALL,
    )
    assert len(tabular_blocks) == 2, (
        f"Expected 2 split tabular blocks in tab:theta-grid, got {len(tabular_blocks)}"
    )
    parsed_cells: dict[tuple[int, int], str] = {}
    for tab in tabular_blocks:
        hdr_match = re.search(r"\$b\s*\\backslash\s*p\$\s*&(.*?)\\\\", tab)
        assert hdr_match is not None, "Missing prime header row in tab:theta-grid"
        primes_row = [int(p_str) for p_str in re.findall(r"\$(\d+)\$", hdr_match.group(1))]
        data_rows = re.findall(
            r"^\s*\$(\d+)\$\s*&(.*?)\\\\", tab, flags=re.MULTILINE
        )
        assert len(data_rows) == 9, f"Expected 9 b-rows in subtable, got {len(data_rows)}"
        for b_str, cells_raw in data_rows:
            b_val = int(b_str)
            cells = re.findall(r"\\texttt\{(0|Q|I\*?)\}", cells_raw)
            assert len(cells) == len(primes_row), (
                f"Column mismatch at b={b_val}: {len(cells)} vs {len(primes_row)}"
            )
            for p_val, code in zip(primes_row, cells):
                parsed_cells[(b_val, p_val)] = code

    pairs_raw = theta_grid_manifest["pairs"]
    assert isinstance(pairs_raw, list)
    expected_cells = {(rec["b"], rec["p"]): rec["code"] for rec in pairs_raw}
    assert len(parsed_cells) == len(expected_cells) == 126
    assert parsed_cells == expected_cells, "tab:theta-grid cells out of sync with verifier"

    readme_path = base_dir / "README.md"
    readme_text = readme_path.read_text(encoding="utf-8")
    assert "build artifact (not committed; hash depends on TeX distribution)" in readme_text
    assert manifest_sha in readme_text, (
        f"README.md paper8_certificates.json SHA-256 mismatch (expected {manifest_sha})"
    )
    print(
        "  [EXACT] Synced tab:theta-grid (.tex: 126/126 cells + caption counts) and README.md manifest SHA-256."
    )


def main(argv: list[str] | None = None) -> None:
    args = sys.argv[1:] if argv is None else argv
    write_manifest = "--write-manifest" in args

    t0 = time.perf_counter()
    primes_50k, mu_50k, spf_50k = sieve_primes_mu_spf(50_000)
    primes_500 = [p for p in primes_50k if p <= 500]
    primes_10k = [p for p in primes_50k if p <= 10_000]

    verify_theorems_1_2_3(primes_500)
    census_manifest = verify_theorem_4(primes_10k)

    f_map: dict[int, list[int]] = {}
    g_map: dict[int, list[int]] = {}
    for b in (2, 3, 5, 7, 10):
        fb, gb = compute_g_all(b, 50_000, mu_50k)
        f_map[b] = fb
        g_map[b] = gb

    carmichael_manifest = verify_theorem_5(primes_50k, mu_50k, spf_50k, g_map)
    global_extrema_manifest, cert_records, theta_grid_manifest = verify_theorem_6(
        mu_50k, spf_50k, f_map, g_map
    )

    manifest = {
        "schema": "ceexp-paper8-manifest-v1",
        "ceexp_version": CEEXP_VERSION,
        "wieferich_census": census_manifest,
        "global_extrema_b2_50k": global_extrema_manifest,
        "carmichael_exact": carmichael_manifest,
        "ceexp_certificates": cert_records,
        "theta_grid_b10_p47": theta_grid_manifest,
    }
    manifest_text = json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    manifest_sha = hashlib.sha256(manifest_text.encode("utf-8")).hexdigest()
    manifest_path = Path(__file__).with_name("paper8_certificates.json")
    if write_manifest:
        manifest_path.write_text(manifest_text, encoding="utf-8")
        print(f"  [MANIFEST] Wrote {manifest_path} (sha256={manifest_sha})")
    else:
        assert manifest_path.is_file(), f"Missing manifest: {manifest_path}"
        assert manifest_path.read_text(encoding="utf-8") == manifest_text, (
            f"Manifest drift detected in {manifest_path}; rerun with --write-manifest."
        )
        print(
            f"  [EXACT] Verified deterministic manifest {manifest_path.name} (sha256={manifest_sha[:16]}...)."
        )
        verify_doc_sync(theta_grid_manifest, manifest_sha)

    elapsed = time.perf_counter() - t0
    print("=" * 74)
    print(f"ALL PAPER 8 VERIFICATIONS PASSED in {elapsed:.2f}s.")
    print("=" * 74)


if __name__ == "__main__":
    main()
