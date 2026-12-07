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

from collections import Counter
from fractions import Fraction
import math
from pathlib import Path
import sys
import time

# Allow running either with PYTHONPATH=src or directly from repo root.
_REPO_SRC = Path(__file__).resolve().parent.parent / "src"
if str(_REPO_SRC) not in sys.path:
    sys.path.insert(0, str(_REPO_SRC))

from ceexp import certify_rational_interval, verify_certificate  # noqa: E402


# ---------------------------------------------------------------------------
# Number-theoretic helpers (pure stdlib)
# ---------------------------------------------------------------------------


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


def uniform_ks_stat(xs: list[float]) -> float:
    """Exact one-sample Kolmogorov-Smirnov statistic D_n against Uniform[0, 1]."""
    s = sorted(xs)
    n = len(s)
    d_max = 0.0
    for i, x in enumerate(s, 1):
        d1 = i / n - x
        d2 = x - (i - 1) / n
        if d1 > d_max:
            d_max = d1
        if d2 > d_max:
            d_max = d2
    return d_max


def mean_var_corr(xs: list[float], ys: list[float]) -> tuple[float, float, float, float, float]:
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
    print("[THEOREM 1, PROPOSITION 2, THEOREM 3] Prime-Power p-adic Extraction & Variants")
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
            assert (d_digits[0] * d_inv_digits[1] + d_digits[1] * d_inv_digits[0] + c0) % p == 0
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
                            assert g_h == (a_digits[r - 1] - 1) * pr_prev + 2 * alpha_prev
                            assert twisted == (a_digits[r - 1] + 1) * pr_prev
                            half_qnr_even += 1
                        else:
                            assert g_h == (p - a_digits[r - 1]) * pr_prev - 2 * alpha_prev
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


def verify_theorem_4(primes_10k: list[int]) -> None:
    print("=" * 74)
    print("[THEOREM 4] Shift Identity & Wieferich / Higher-Order Zero Census (p <= 10,000)")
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

    shift_checks = 0
    for b in (2, 3, 5, 7, 10):
        z_d1: list[int] = []
        z_wief: list[int] = []
        z_d2: list[int] = []
        z_d3: list[int] = []
        z_super: list[int] = []
        u1: list[float] = []
        u2: list[float] = []

        for p in odd_primes:
            if b % p == 0:
                continue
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
        m1, v1, m2, v2, corr = mean_var_corr(u1, u2)
        ks1 = uniform_ks_stat(u1)
        ks2 = uniform_ks_stat(u2)
        print(
            f"  [EMP] b={b:2d} (n={len(u1)}): d1/p(mean={m1:.6f}, var={v1:.6f}, D={ks1:.5f}), "
            f"d2/p(mean={m2:.6f}, var={v2:.6f}, D={ks2:.5f}), r={corr:+.6f}"
        )

    assert shift_checks == 6136

    # Order-5 zero g_2(7^5) = g_3(7^5) = 0, and verify 7^5 = 16,807 is unique odd prime power <= 50,000
    assert pow(2, 7**5, 7**5) - pow(2, 7**4, 7**4) == 0
    assert pow(3, 7**5, 7**5) - pow(3, 7**4, 7**4) == 0
    print(
        f"  [EXACT] Shift identity d_1 == (b_1 + b_0 q_p(b)) mod p verified on {shift_checks}/6136 pairs."
    )
    print(
        "  [EXACT] Census verified (Wieferich, d2=0, d3=0, 0 super-Wieferich, order-5 g_2(7^5)=g_3(7^5)=0)."
    )


# ---------------------------------------------------------------------------
# Verification 3: Theorem 5 (Semiprimes, Sharp p <= b Taxonomy, Carmichael)
# ---------------------------------------------------------------------------


def verify_theorem_5(
    primes_50k: list[int],
    mu_50k: list[int],
    spf_50k: list[int],
    g_map: dict[int, list[int]],
) -> None:
    print("=" * 74)
    print("[THEOREM 5] Semiprime Fermat-PSP Equivalence, Sharp p <= b Taxonomy & Carmichael")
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
        found: list[tuple[int, int, int]] = []
        for p in primes_50k:
            if p >= b:
                break
            if b % p == 0:
                continue
            rp = b % p
            for q in prime_factors_trial(b**p - rp):
                if q > b and pow(b, q - 1, p) == 1:
                    n = p * q
                    assert pow(b, n, n) - rp - b == -b
                    found.append((n, p, q))
        assert found == exp_list

    # Sharpness counterexample for ord_p(b) | (q-1): b=12, p=5, q=24883 divides 12^5 - 2
    assert (12**5 - 2) % 24883 == 0
    assert pow(12, 24883 - 1, 5) != 1
    assert pow(12, 5 * 24883, 5 * 24883) - (12 % 5) - 12 != -12

    # Carmichael numbers <= 50,000 and exact 3-prime formula
    carm_count = 0
    for n in range(3, limit + 1):
        if spf_50k[n] == n:
            continue
        fac = factorize_spf(n, spf_50k)
        if is_carmichael(n, fac):
            carm_count += 1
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
                            - (f_std(b, p1 * p2) + f_std(b, p1 * p3) + f_std(b, p2 * p3))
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
    n_carm = p1 * p2 * p3
    assert n_carm == 294_409
    assert all((n_carm - 1) % (p - 1) == 0 for p in (p1, p2, p3))
    assert f_std(2, p1 * p2) == 2 and f_std(2, p1 * p3) == 2 and f_std(2, p2 * p3) == 2
    g2_carm = 4 * 2 - (f_std(2, p1 * p2) + f_std(2, p1 * p3) + f_std(2, p2 * p3))
    assert g2_carm == 2

    print(
        f"  [EXACT] Semiprime p>b biconditional verified on {total_pgtb:,}/39,452 pairs across 6 bases."
    )
    print(
        "  [EXACT] Sharp p<=b taxonomy (all FP/FN/non-coprime + complete N catalog + b=12 counterexample) verified."
    )
    print(
        f"  [EXACT] All {carm_count} Carmichael numbers (5 bases) and {psp2_count} base-2 PSPs <= 50,000 have g<0; "
        f"sharp positive Carmichael n={n_carm}=37*73*109 has g_2={g2_carm}."
    )


# ---------------------------------------------------------------------------
# Verification 4: Theorem 6 (Dirichlet--Cesaro Identity, Distribution & ceexp)
# ---------------------------------------------------------------------------


def verify_theorem_6(
    mu_50k: list[int],
    spf_50k: list[int],
    f_map: dict[int, list[int]],
    g_map: dict[int, list[int]],
) -> None:
    print("=" * 74)
    print("[THEOREM 6] Dirichlet--Cesaro Identity, Global Distribution & ceexp Certification")
    print("=" * 74)

    # 1. Independent sieve vs divisor-sum cross-check on g_2
    check_indices = list(range(1, 2001)) + [4096, 10000, 12345, 29341, 30030, 41041, 46657, 50000]
    for idx in check_indices:
        assert g_map[2][idx] == g_direct_from_divisors(2, idx, mu_50k)
    print(f"  [EXACT] Dirichlet sieve cross-checked against divisor sum on {len(check_indices)} indices.")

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
    print(f"  [EXACT] Exact Fraction Dirichlet--Cesaro identity verified at X={x_id} for b in {{2,3,5}}.")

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
    cert_count = 0
    for (b, p, depth), map_specs in expected_certs.items():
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
            cert_count += 1

    # Exact complementarity law: Theta_{2,5} + Theta_{3,5} = 6/5
    assert numerators[(2, 5, 500)] + numerators[(3, 5, 500)] + 1 == 6 * (5**499)
    print(
        f"  [EXACT] Certified {cert_count}/16 strict-maximal ceexp certificates for "
        f"Theta_{{2,5}}, Theta_{{3,5}}, Theta_{{2,7}}, Theta_{{2,11}} "
        f"(and verified Theta_{{2,5}} + Theta_{{3,5}} = 6/5)."
    )


def main() -> None:
    t0 = time.perf_counter()
    primes_50k, mu_50k, spf_50k = sieve_primes_mu_spf(50_000)
    primes_500 = [p for p in primes_50k if p <= 500]
    primes_10k = [p for p in primes_50k if p <= 10_000]

    verify_theorems_1_2_3(primes_500)
    verify_theorem_4(primes_10k)

    f_map: dict[int, list[int]] = {}
    g_map: dict[int, list[int]] = {}
    for b in (2, 3, 5, 7, 10):
        fb, gb = compute_g_all(b, 50_000, mu_50k)
        f_map[b] = fb
        g_map[b] = gb

    verify_theorem_5(primes_50k, mu_50k, spf_50k, g_map)
    verify_theorem_6(mu_50k, spf_50k, f_map, g_map)

    elapsed = time.perf_counter() - t0
    print("=" * 74)
    print(f"ALL PAPER 8 VERIFICATIONS PASSED in {elapsed:.2f}s.")
    print("=" * 74)


if __name__ == "__main__":
    main()
