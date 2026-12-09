#!/usr/bin/env python3
"""Independent verification oracle for:
  "Carry Phase-Locking in Consecutive Prime-Product Root Chains and
   Square-Freezing Dichotomies on Powerful and Achilles Numbers"

Uses pure Python standard-library exact integer / Fraction arithmetic (zero
external scientific packages such as numpy, scipy, sympy, or mpmath) for all
exact inequalities, Lagrange continued fractions, Euler-Maclaurin zeta
enclosures, and 0-ambiguous-carry trajectories, together with `ceexp`
(`ceexp.algebraic`, `ceexp.certify_rational_interval`, `verify_certificate`)
for machine-checkable dual-backend JSON certificates.
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path
from typing import Any

# Allow running directly without PYTHONPATH=src.
_REPO_SRC = Path(__file__).resolve().parents[2] / "src"
if str(_REPO_SRC) not in sys.path:
    sys.path.insert(0, str(_REPO_SRC))

import ceexp  # noqa: E402
from ceexp import (  # noqa: E402
    ExactInterval,
    IntPolynomial,
    _backend,
    certify_algebraic,
    certify_rational_interval,
    verify_certificate,
)

# ---------------------------------------------------------------------------
# Exact integer utilities and pure-stdlib zeta evaluation (Euler-Maclaurin)
# ---------------------------------------------------------------------------


def sieve_primes(limit: int) -> list[int]:
    """Return all primes <= limit via bytearray Sieve of Eratosthenes."""
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, math.isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i : limit + 1 : i] = bytearray(len(range(i * i, limit + 1, i)))
    return [i for i, flag in enumerate(sieve) if flag]


def sieve_squarefree(limit: int) -> bytearray:
    """Return bytearray where entry b is 1 iff b >= 1 is squarefree."""
    is_sqf = bytearray(b"\x01") * (limit + 1)
    is_sqf[0] = 0
    for p in range(2, math.isqrt(limit) + 1):
        p2 = p * p
        for m in range(p2, limit + 1, p2):
            is_sqf[m] = 0
    return is_sqf


def zeta_real(s: float, n_terms: int = 200) -> float:
    """Evaluate Riemann zeta(s) for real s > 0, s != 1 via Euler-Maclaurin.

    Uses the Bernoulli numbers B_2, B_4, B_6, B_8, B_10, B_12 to achieve
    full IEEE-754 double precision (~1e-15) for s in {2/3, 3/2, 2, 3}.
    """
    total = sum(k ** (-s) for k in range(1, n_terms))
    n = float(n_terms)
    total += (n ** (1.0 - s)) / (s - 1.0) + 0.5 * (n ** (-s))
    # Bernoulli numbers B_{2k} / (2k)! for k = 1..6
    bern_over_fact = (
        1.0 / 12.0,
        -1.0 / 720.0,
        1.0 / 30240.0,
        -1.0 / 1209600.0,
        1.0 / 47900160.0,
        -691.0 / 1307674368000.0,
    )
    falling = 1.0
    for k, coeff in enumerate(bern_over_fact, start=1):
        if k == 1:
            falling = s
        else:
            falling *= (s + 2 * k - 3) * (s + 2 * k - 2)
        total += coeff * falling * (n ** (-(s + 2 * k - 1)))
    return total


def sqrt_cf_period(d: int) -> tuple[int, tuple[int, ...]]:
    """Exact integer Lagrange CF expansion sqrt(d) = [a0; overline(period)]."""
    a0 = math.isqrt(d)
    assert a0 * a0 < d, f"d={d} is a perfect square"
    m = 0
    den = 1
    a = a0
    period: list[int] = []
    while True:
        m = den * a - m
        den = (d - m * m) // den
        a = (a0 + m) // den
        period.append(a)
        if a == 2 * a0:
            return a0, tuple(period)


def sqrt_cf_first_two(d: int) -> tuple[int, int, int]:
    """Exact integer (a0, a1, a2) of sqrt(d) for non-square d."""
    a0 = math.isqrt(d)
    assert a0 * a0 < d
    m1 = a0
    d1 = d - m1 * m1
    a1 = (a0 + m1) // d1
    m2 = d1 * a1 - m1
    d2 = (d - m2 * m2) // d1
    a2 = (a0 + m2) // d2
    return a0, a1, a2


def is_perfect_power(n: int) -> bool:
    """Exact integer test for whether n >= 1 is a perfect power m^k (k >= 2)."""
    if n <= 1:
        return True
    r2 = math.isqrt(n)
    if r2 * r2 == n:
        return True
    max_k = n.bit_length()
    for k in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        if k > max_k:
            break
        # Binary search for exact integer k-th root
        lo, hi = 2, 1 << ((max_k + k - 1) // k)
        while lo <= hi:
            mid = (lo + hi) >> 1
            p = mid**k
            if p == n:
                return True
            if p < n:
                lo = mid + 1
            else:
                hi = mid - 1
    return False


def gen_powerful_up_to(limit_x: int) -> list[int]:
    """Generate all powerful numbers <= limit_x via unique a^2 * b^3."""
    b_lim = round(limit_x ** (1.0 / 3.0)) + 3
    is_sqf = sieve_squarefree(b_lim)
    vals: list[int] = []
    for b in range(1, b_lim + 1):
        if not is_sqf[b]:
            continue
        b3 = b * b * b
        if b3 > limit_x:
            break
        a_max = math.isqrt(limit_x // b3)
        for a in range(1, a_max + 1):
            vals.append(a * a * b3)
    vals.sort()
    return vals


def sample_autocorr(xs: list[float], max_lag: int = 5) -> list[float]:
    """Centered sample autocorrelation for lags 1..max_lag."""
    n = len(xs)
    mu = sum(xs) / n
    z = [v - mu for v in xs]
    var = sum(v * v for v in z) / n
    if var <= 1e-30:
        return [0.0] * max_lag
    out: list[float] = []
    for h in range(1, max_lag + 1):
        cov = sum(z[i] * z[i + h] for i in range(n - h)) / (n - h)
        out.append(cov / var)
    return out


def ks_uniform(xs: list[float]) -> float:
    """Two-sided Kolmogorov-Smirnov statistic D_N against Uniform[0, 1)."""
    v = sorted(xs)
    n = len(v)
    d_max = 0.0
    for i, val in enumerate(v):
        d_plus = (i + 1) / n - val
        d_minus = val - i / n
        d_max = max(d_max, d_plus, d_minus)
    return d_max


def run_model_a_exact(
    seq: list[int], prec_bits: int = 128
) -> tuple[list[int], list[float], list[float], int]:
    """Exact interval-tracked Model A root chain (r_k = {r_{k-1} + sqrt(a_k)})."""
    shift53 = prec_bits - 53
    inv53 = 1.0 / float(1 << 53)
    r_lo = 0
    r_hi = 0
    ambig = 0
    carries: list[int] = []
    rems: list[float] = []
    fracs: list[float] = []
    for d in seq:
        fl = math.isqrt(d)
        if fl * fl == d:
            x_lo = 0
            x_hi = 0
        else:
            s = math.isqrt(d << (2 * prec_bits))
            x_lo = s - (fl << prec_bits)
            x_hi = x_lo + 1
        s_lo = r_lo + x_lo
        s_hi = r_hi + x_hi
        c_lo = s_lo >> prec_bits
        c_hi = s_hi >> prec_bits
        if c_lo != c_hi:
            ambig += 1
        c = c_lo
        r_lo = s_lo - (c << prec_bits)
        r_hi = s_hi - (c << prec_bits)
        carries.append(c)
        rems.append((r_lo >> shift53) * inv53)
        fracs.append((x_lo >> shift53) * inv53)
    return carries, rems, fracs, ambig


def run_model_b_exact(
    seq: list[int], base: int, extra_bits: int = 160
) -> tuple[list[int], list[float], int]:
    """Exact interval-tracked Model B root chain in base b >= 2."""
    n = len(seq)
    prec = math.ceil(n * math.log2(base)) + extra_bits
    shift53 = prec - 53
    inv53 = 1.0 / float(1 << 53)
    r_lo = 0
    r_hi = 0
    ambig = 0
    carries: list[int] = []
    rems: list[float] = []
    sum_x_lo = 0
    sum_x_hi = 0
    sum_r_lo = 0
    sum_r_hi = 0
    for idx, d in enumerate(seq):
        fl = math.isqrt(d)
        if fl * fl == d:
            x_lo = 0
            x_hi = 0
        else:
            s = math.isqrt(d << (2 * prec))
            x_lo = s - (fl << prec)
            x_hi = x_lo + 1
        sum_x_lo += x_lo
        sum_x_hi += x_hi
        s_lo = base * r_lo + x_lo
        s_hi = base * r_hi + x_hi
        c_lo = s_lo >> prec
        c_hi = s_hi >> prec
        if c_lo != c_hi:
            ambig += 1
        c = c_lo
        r_lo = s_lo - (c << prec)
        r_hi = s_hi - (c << prec)
        if idx < n - 1:
            sum_r_lo += r_lo
            sum_r_hi += r_hi
        carries.append(c)
        rems.append((r_lo >> shift53) * inv53)

    # Verify exact Model B telescoping identity (Theorem 3.3):
    # sum c_k = sum x_k + (b - 1) * sum_{k=1}^{N-1} r_k - r_N
    tot_c = sum(carries) << prec
    rhs_lo = sum_x_lo + (base - 1) * sum_r_lo - r_hi
    rhs_hi = sum_x_hi + (base - 1) * sum_r_hi - r_lo
    assert rhs_lo <= tot_c <= rhs_hi, "Model B telescoping identity violated"
    return carries, rems, ambig


# ---------------------------------------------------------------------------
# Verification modules
# ---------------------------------------------------------------------------


def verify_pillar_1_cf_and_bounds(primes: list[int]) -> None:
    print("=== [1] Exact Remainder Bounds, Thresholds, and CF Laws ===")
    n_check = 100_000
    prec = 192
    scale = 1 << prec

    # 1a. Check exact remainder bounds & sharp a1=1, a2 formula across 2 <= n <= 100,000
    # Note n=1 (p_1=2, p_2=3, D=6): sqrt(6) = [2; 2, 4] -> a1 = 2
    assert sqrt_cf_period(6) == (2, (2, 4))

    for k in range(2, n_check + 1):
        p = primes[k - 1]
        q = primes[k]
        g = q - p
        h = g // 2
        m = p + h
        d = p * q
        assert d == m * m - h * h

        # Sharp floor and a1=1 thresholds (Theorem 2.2)
        assert h * h <= 2 * m - 2, f"Floor threshold failed at k={k}"
        assert h * h - h <= p - 1, f"a1=1 threshold failed at k={k}"

        # Exact integer CF (a0, a1, a2) verification
        a0, a1, a2 = sqrt_cf_first_two(d)
        expected_a2 = (2 * m + h * h - 1) // (h * h) - 2
        assert a0 == m - 1, f"a0 mismatch at k={k}"
        assert a1 == 1, f"a1 mismatch at k={k}"
        assert a2 == expected_a2, f"a2 mismatch at k={k}: got {a2}, exp {expected_a2}"

        # Exact 192-bit verification of Theorem 2.1 two-sided remainder bounds:
        # h^4 / (8 m^3) < R(m,h) < m h^4 / (2 (2m^2 - h^2)^2) < h^4 / (2m (2m-h)^2) < h^4 / (8 p^3)
        # where R(m,h) = m - h^2 / (2m) - sqrt(d).
        s_lo = math.isqrt(d << (2 * prec))
        s_hi = s_lo + 1
        # Multiply everything by 2*m to avoid fractions in delta - h^2/(2m)
        # 2*m*R in ((2*m^2 - h^2)*scale - 2*m*s_hi, (2*m^2 - h^2)*scale - 2*m*s_lo)
        two_m_r_lo = (2 * m * m - h * h) * scale - 2 * m * s_hi
        two_m_r_hi = (2 * m * m - h * h) * scale - 2 * m * s_lo
        h4 = h**4
        # Lower bound: 2*m*R > h^4 / (4 m^2)  <=>  4 m^2 * (2*m*R) > h^4 * scale
        assert 4 * m * m * two_m_r_lo > h4 * scale, f"Lower R bound failed at k={k}"
        # Tightest upper bound: 2*m*R < m^2 h^4 / (2m^2 - h^2)^2
        denom_tight = (2 * m * m - h * h) ** 2
        assert denom_tight * two_m_r_hi < m * m * h4 * scale, (
            f"Tight upper R bound failed at k={k}"
        )
        # Intermediate upper bound: m^2 / (2m^2 - h^2)^2 < 1 / (2m - h)^2
        assert m * m * ((2 * m - h) ** 2) < denom_tight
        # Outer upper bound: 1 / (2m (2m - h)^2) < 1 / (8 p^3)
        assert 8 * (p**3) < 2 * m * ((2 * m - h) ** 2)

    print(
        f"  Verified Theorem 2.1 bounds & Theorem 2.2 (a0, a1=1, closed-form a2) for all 2 <= n <= {n_check:,}: 0 failures."
    )

    # 1b. Exact Twin-Prime CF [p; 1, 2p] and Cousin-Prime CF [p+1; 1, (p-1)/2, 2, (p-1)/2, 1, 2(p+1)]
    # across all primes p <= 10,000 (Theorem 2.3)
    twin_count = 0
    cousin_count = 0
    for idx, p in enumerate(primes):
        if p > 10_000:
            break
        if p < 3:
            continue
        q = primes[idx + 1]
        if q - p == 2:
            twin_count += 1
            a0, per = sqrt_cf_period(p * q)
            assert (a0, per) == (p, (1, 2 * p)), f"Twin CF failed at p={p}"
        elif q - p == 4:
            cousin_count += 1
            a0, per = sqrt_cf_period(p * q)
            exp_per = (1, (p - 1) // 2, 2, (p - 1) // 2, 1, 2 * (p + 1))
            assert (a0, per) == (p + 1, exp_per), f"Cousin CF failed at p={p}"
    print(
        f"  Verified exact Twin-Prime period-2 CF ({twin_count} pairs) and Cousin-Prime period-6 CF ({cousin_count} consecutive pairs) for p <= 10,000."
    )

    # 1c. General Richaud-Degert period-4 CF for h^2 | 2m, h >= 2, h^2 < m (Theorem 2.3(1))
    rd4_checked = 0
    for h in range(2, 15):
        h2 = h * h
        for q in range(3, 25):
            if (q * h2) % 2 != 0:
                continue
            m = (q * h2) // 2
            a0, per = sqrt_cf_period(m * m - h2)
            assert (a0, per) == (m - 1, (1, q - 2, 1, 2 * (m - 1)))
            rd4_checked += 1
    # Twin-prime exclusivity of h^2 | 2(p + h) for odd primes p <= 10,000, 1 <= h <= 200
    for p in primes:
        if p > 10_000:
            break
        if p == 2:
            continue
        for h in range(1, 201):
            divides = (2 * (p + h)) % (h * h) == 0
            assert divides == (h == 1), f"Exclusivity failed at p={p}, h={h}"
    print(
        f"  Verified general period-4 RD CF ({rd4_checked} instances) and twin-prime exclusivity for all odd p <= 10,000, 1 <= h <= 200."
    )

    # 1d. Sharpness counterexamples for floor equality ab = (m-1)^2 when h^2 = 2m - 1
    for h in (3, 5, 7, 9):
        a = ((h - 1) ** 2) // 2
        m = a + h
        assert a * (a + 2 * h) == (m - 1) ** 2
    print(
        "  Verified exact floor-equality square locus a = (h-1)^2/2 for odd h in {3, 5, 7, 9}."
    )


def verify_pillar_2_carry_locking(primes: list[int]) -> list[dict[str, Any]]:
    print(
        "\n=== [2] Carry Phase-Locking (Model A, Model B) and Triple-Product Contrast ==="
    )
    n_max = 100_000
    prec = 128
    scale = 1 << prec
    shift53 = prec - 53
    inv53 = 1.0 / float(1 << 53)

    r_lo = 0
    r_hi = 0
    ambig = 0
    z_count = 0
    eps_sum_lo = 0
    eps_sum_hi = 0
    w2_sum = 0.0
    s_log2 = 0.0
    z_steps: list[tuple[int, int, int, int]] = []
    max_run_1 = 0
    cur_run_1 = 0
    rems_a: list[float] = []
    checkpoints = {10, 50, 100, 500, 1000, 2000, 5000, 10000, 20000, 50000, 100000}
    table_phase_slip_rows: list[dict[str, Any]] = []

    print(
        f"  {'N':>7s} {'p_N':>8s} {'Z(N)':>5s} {'c_bar':>8s} {'sum_eps':>8s} "
        f"{'W2(N)':>8s} {'(lnp)^2/16':>10s} {'(lnp)^2/8':>9s} {'Z/Cramer':>8s}"
    )

    for k in range(1, n_max + 1):
        p = primes[k - 1]
        q = primes[k]
        g = q - p
        d = p * q
        fl = math.isqrt(d)
        s = math.isqrt(d << (2 * prec))
        x_lo = s - (fl << prec)
        x_hi = x_lo + 1

        eps_lo = scale - x_hi
        eps_hi = scale - x_lo
        eps_sum_lo += eps_lo
        eps_sum_hi += eps_hi

        if k >= 2:
            # Verify unconditional pointwise upper bound eps_k < g_k^2 / (8 p_k)
            assert 8 * p * eps_hi < g * g * scale, (
                f"Pointwise eps bound failed at k={k}"
            )
            w2_sum += (g * g) / (8.0 * p)
            lp = math.log(p)
            s_log2 += (lp * lp) / (8.0 * p)

        s_lo = r_lo + x_lo
        s_hi = r_hi + x_hi
        c_lo = s_lo >> prec
        c_hi = s_hi >> prec
        if c_lo != c_hi:
            ambig += 1
        c = c_lo
        r_lo = s_lo - (c << prec)
        r_hi = s_hi - (c << prec)
        rems_a.append((r_lo >> shift53) * inv53)

        if c == 0:
            z_count += 1
            z_steps.append((k, p, q, g))
            cur_run_1 = 0
        else:
            cur_run_1 += 1
            max_run_1 = max(max_run_1, cur_run_1)

        # Exact Theorem 3.1 identity: Z(k) == ceil(sum_{j=1}^k eps_j)
        ceil_lo = (eps_sum_lo + scale - 1) // scale
        ceil_hi = (eps_sum_hi + scale - 1) // scale
        assert ceil_lo == ceil_hi == z_count, f"Z(k) identity failed at k={k}"

        if k in checkpoints:
            lp = math.log(p)
            lb = (lp * lp) / 16.0
            cr = (lp * lp) / 8.0
            eps_f = eps_sum_lo / float(scale)
            c_bar = 1.0 - z_count / k
            table_phase_slip_rows.append(
                {
                    "N": k,
                    "p_N": p,
                    "Z_N": z_count,
                    "c_bar": round(c_bar, 5),
                    "sum_eps": round(eps_f, 4),
                    "W2_N": round(w2_sum, 4),
                    "lb_16": round(lb, 4),
                    "cramer_8": round(cr, 4),
                    "Z_over_cramer": round(z_count / cr, 4),
                }
            )
            print(
                f"  {k:7d} {p:8d} {z_count:5d} {c_bar:8.5f} {eps_f:8.4f} "
                f"{w2_sum:8.4f} {lb:10.4f} {cr:9.4f} {z_count / cr:8.4f}"
            )

    assert ambig == 0, f"Model A ambiguous carries: {ambig}"
    c_slip = (eps_sum_lo / float(scale)) - w2_sum
    rem_ac_a = sample_autocorr(rems_a, max_lag=3)
    mean_r_a = sum(rems_a) / len(rems_a)
    ks_r_a = ks_uniform(rems_a)
    print(
        f"  Model A (N={n_max:,}): ambig=0, Z={z_count}, max_run_1={max_run_1}, "
        f"mean_r={mean_r_a:.5f}, KS(r)={ks_r_a:.5f}, C_slip_est={c_slip:+.6f}"
    )
    print(f"  Model A all {len(z_steps)} phase-slip steps: {[s[0] for s in z_steps]}")
    print(f"  Model A remainder autocorr lags 1..3: {[round(v, 5) for v in rem_ac_a]}")
    print(
        f"  Ratio W2(100k) / sum(ln^2(p)/(8p)) = {w2_sum / s_log2:.5f} (floor 1.0, Cramer limit 2.0)"
    )

    # Model B (b=2 up to N=5,000; b=3 up to N=3,000) on consec_p2
    p2_5k = [primes[i] * primes[i + 1] for i in range(5_000)]
    c_b2, r_b2, amb_b2 = run_model_b_exact(p2_5k, base=2)
    assert amb_b2 == 0
    mean_c_b2 = sum(c_b2) / len(c_b2)
    var_c_b2 = sum((v - mean_c_b2) ** 2 for v in c_b2) / len(c_b2)
    mean_r_b2 = sum(r_b2) / len(r_b2)
    ac_r_b2 = sample_autocorr(r_b2, max_lag=3)
    ac_c_b2 = sample_autocorr([float(v) for v in c_b2], max_lag=3)
    print(
        f"  Model B (b=2, N=5,000): ambig=0, counts={dict(sorted(Counter(c_b2).items()))}, "
        f"mean_c={mean_c_b2:.5f} (th 1.5), var_c={var_c_b2:.5f} (th 0.25), "
        f"mean_r={mean_r_b2:.5f}, KS(r)={ks_uniform(r_b2):.5f}"
    )
    print(
        f"    rem_ac(1..3)={[round(v, 5) for v in ac_r_b2]} (th 0.5, 0.25, 0.125), "
        f"carry_ac(1..3)={[round(v, 5) for v in ac_c_b2]} (th 0, 0, 0)"
    )

    c_b3, r_b3, amb_b3 = run_model_b_exact(p2_5k[:3_000], base=3)
    assert amb_b3 == 0
    mean_c_b3 = sum(c_b3) / len(c_b3)
    var_c_b3 = sum((v - mean_c_b3) ** 2 for v in c_b3) / len(c_b3)
    ac_r_b3 = sample_autocorr(r_b3, max_lag=3)
    ac_c_b3 = sample_autocorr([float(v) for v in c_b3], max_lag=3)
    print(
        f"  Model B (b=3, N=3,000): ambig=0, counts={dict(sorted(Counter(c_b3).items()))}, "
        f"mean_c={mean_c_b3:.5f} (th 2.0), var_c={var_c_b3:.5f} (th 0.66667)"
    )
    print(
        f"    rem_ac(1..3)={[round(v, 5) for v in ac_r_b3]} (th 0.33333, 0.11111, 0.03704), "
        f"carry_ac(1..3)={[round(v, 5) for v in ac_c_b3]}"
    )

    # Contrast: triple consecutive prime products p_n * p_{n+1} * p_{n+2} up to N=20,000
    p3_20k = [primes[i] * primes[i + 1] * primes[i + 2] for i in range(20_000)]
    c_p3, r_p3, x_p3, amb_p3 = run_model_a_exact(p3_20k, prec_bits=128)
    assert amb_p3 == 0
    mean_c_p3 = sum(c_p3) / len(c_p3)
    mean_x_p3 = sum(x_p3) / len(x_p3)
    ks_x_p3 = ks_uniform(x_p3)
    ks_r_p3 = ks_uniform(r_p3)
    ac_c_p3 = sample_autocorr([float(v) for v in c_p3], max_lag=3)
    ac_r_p3 = sample_autocorr(r_p3, max_lag=3)
    c_p3_b2, r_p3_b2, amb_p3_b2 = run_model_b_exact(p3_20k[:5_000], base=2)
    assert amb_p3_b2 == 0
    mean_c_p3_b2 = sum(c_p3_b2) / len(c_p3_b2)
    print(
        f"  Triple products p_n*p_{{n+1}}*p_{{n+2}} Model A (N=20,000): ambig=0, "
        f"mean_c={mean_c_p3:.5f}, mean_x={mean_x_p3:.5f}, KS(x)={ks_x_p3:.5f}, KS(r)={ks_r_p3:.5f}"
    )
    print(
        f"    carry_ac(1..3)={[round(v, 5) for v in ac_c_p3]}, rem_ac(1..3)={[round(v, 5) for v in ac_r_p3]}"
    )
    print(
        f"  Triple products Model B (b=2, N=5,000): ambig=0, mean_c={mean_c_p3_b2:.5f} (th 1.0), "
        f"carry_ac(1..3)={[round(v, 5) for v in sample_autocorr([float(v) for v in c_p3_b2], 3)]}, "
        f"rem_ac(1..3)={[round(v, 5) for v in sample_autocorr(r_p3_b2, 3)]}"
    )
    return table_phase_slip_rows


def verify_pillar_3_powerful_vs_achilles() -> dict[str, Any]:
    print(
        "\n=== [3] Powerful Numbers Square-Freezing vs. Achilles Equidistribution ==="
    )
    z3 = zeta_real(3.0)
    z32 = zeta_real(1.5)
    z23 = zeta_real(2.0 / 3.0)
    z2 = zeta_real(2.0)
    # Sanity check against known values
    assert abs(z2 - math.pi * math.pi / 6.0) < 1e-13
    assert abs(z3 - 1.2020569031595942) < 1e-13
    alpha = z32 / z3
    beta = z23 / z2
    delta_inf = 1.0 / alpha
    c1 = -beta / (alpha ** (5.0 / 3.0))
    carry_a_inf = 0.5 * (1.0 - delta_inf)
    carry_b2_inf = 1.0 - 0.5 * delta_inf
    print(
        f"  Constants: zeta(3/2)/zeta(3)={alpha:.8f}, delta_sq=zeta(3)/zeta(3/2)={delta_inf:.8f}, "
        f"c1={c1:.8f}"
    )
    print(
        f"  Limits: Model A carry_1={carry_a_inf:.8f}, Model B (b=2) mean_c={carry_b2_inf:.8f}"
    )

    # Infinite products prod_{b>=2, sqf} (1 - h / b^{3/2}) for h = 1, 2
    b_cut = 500_000
    sqf_big = sieve_squarefree(b_cut)
    prod_inf: dict[int, float] = {}
    for h in (1, 2):
        prod = 1.0
        for b in range(2, b_cut + 1):
            if sqf_big[b]:
                prod *= 1.0 - h / (b**1.5)
        tail = math.exp(-h * (6.0 / (math.pi * math.pi)) * 2.0 / math.sqrt(b_cut))
        prod_inf[h] = prod * tail
    p11_inf = delta_inf * prod_inf[1]
    p111_inf = delta_inf * prod_inf[2]
    q1_inf = 1.0 - 2.0 * delta_inf + p11_inf
    q2_inf = delta_inf - 2.0 * p11_inf + p111_inf
    q3_inf = p11_inf - 2.0 * p111_inf
    q4_inf = p111_inf
    assert abs((q1_inf + q2_inf + q3_inf + q4_inf) - (1.0 - delta_inf)) < 1e-12
    print(
        f"  Infinite products: Prod(h=1)={prod_inf[1]:.6f} -> p11_inf={p11_inf:.6f}; "
        f"Prod(h=2)={prod_inf[2]:.6f} -> p111_inf={p111_inf:.6f}; h>=3 -> 0"
    )
    print(
        f"  Bridge densities q1..q4: {q1_inf:.6f}, {q2_inf:.6f}, {q3_inf:.6f}, {q4_inf:.6f}"
    )

    # Generate all powerful numbers 1 <= n <= 2e9 and verify uniqueness + max square run = 3
    pows_all = gen_powerful_up_to(2_000_000_000)
    assert len(pows_all) == 95_313 and pows_all[0] == 1, (
        f"Expected 95,313 powerful numbers starting at 1, got {len(pows_all)} starting at {pows_all[0]}"
    )
    assert len(pows_all) == len(set(pows_all)), "Duplicate in a^2 * b^3!"
    max_sq_run = 0
    cur_sq_run = 0
    first_run3: tuple[int, int, int] | None = None
    for idx, v in enumerate(pows_all):
        r = math.isqrt(v)
        if r * r == v:
            cur_sq_run += 1
            max_sq_run = max(max_sq_run, cur_sq_run)
            if cur_sq_run == 3 and first_run3 is None:
                first_run3 = (pows_all[idx - 2], pows_all[idx - 1], v)
        else:
            cur_sq_run = 0
    assert max_sq_run == 3, f"Expected max_sq_run == 3, got {max_sq_run}"
    assert first_run3 == (9, 16, 25), f"Unexpected first run of 3 squares: {first_run3}"
    print(
        f"  Verified uniqueness of a^2 b^3 ({len(pows_all):,} powerful numbers 1 <= n <= 2e9, "
        f"including n=1, i.e., {len(pows_all) - 1:,} terms >= 4), "
        f"max consecutive square run = 3 (first at {first_run3}), 0 runs >= 4."
    )

    # Powerful numbers >= 4 up to N = 50,000
    pow50 = [x for x in pows_all if x >= 4][:50_000]
    assert pow50[:9] == [4, 8, 9, 16, 25, 27, 32, 36, 49]
    c_pow, r_pow, x_pow, amb_pow = run_model_a_exact(pow50, prec_bits=128)
    assert amb_pow == 0
    f_pow = [1 if math.isqrt(v) ** 2 == v else 0 for v in pow50]

    table_powerful_conv_rows: list[dict[str, Any]] = []
    print(
        f"  {'N':>7s} {'a_N':>10s} {'sq_rate':>8s} {'BG_2nd':>8s} "
        f"{'c1_rate':>8s} {'pred_c1':>8s} {'rem_ac1':>8s}"
    )
    for cp in (2_000, 5_000, 10_000, 20_000, 50_000):
        sq_r = sum(f_pow[:cp]) / cp
        bg_2 = delta_inf + c1 * (cp ** (-1.0 / 3.0))
        c1_r = sum(c_pow[:cp]) / cp
        pr_c1 = 0.5 * (1.0 - bg_2)
        rac1 = sample_autocorr(r_pow[:cp], max_lag=1)[0]
        table_powerful_conv_rows.append(
            {
                "N": cp,
                "a_N": pow50[cp - 1],
                "sq_rate": round(sq_r, 5),
                "bg_2nd": round(bg_2, 5),
                "c1_rate": round(c1_r, 5),
                "pred_c1": round(pr_c1, 5),
                "rem_ac1": round(rac1, 5),
            }
        )
        print(
            f"  {cp:7d} {pow50[cp - 1]:10d} {sq_r:8.5f} {bg_2:8.5f} "
            f"{c1_r:8.5f} {pr_c1:8.5f} {rac1:8.5f}"
        )

    # Detailed freeze-bridge & KS checks at N=50,000
    nsq_x = [x_pow[i] for i in range(50_000) if f_pow[i] == 0]
    ks_nsq = ks_uniform(nsq_x)
    mean_nsq = sum(nsq_x) / len(nsq_x)
    rem_ac_5 = sample_autocorr(r_pow, max_lag=5)
    car_ac_5 = sample_autocorr([float(v) for v in c_pow], max_lag=5)
    d50 = sum(f_pow) / 50_000
    p11_50 = sum(1 for i in range(49_999) if f_pow[i] and f_pow[i + 1]) / 49_999
    p111_50 = (
        sum(1 for i in range(49_998) if f_pow[i] and f_pow[i + 1] and f_pow[i + 2])
        / 49_998
    )
    p1111_50 = sum(
        1
        for i in range(49_997)
        if f_pow[i] and f_pow[i + 1] and f_pow[i + 2] and f_pow[i + 3]
    )
    assert p1111_50 == 0
    # Compute freeze-bridge carry autocorrelation predictions using empirical F_k
    pred_car_ac_5: list[float] = []
    for h in range(1, 6):
        m = 50_000 - h
        p0h0 = sum(1 for i in range(m) if f_pow[i] == 0 and f_pow[i + h] == 0) / m
        qh = (
            sum(
                1
                for i in range(m)
                if f_pow[i] == 0
                and f_pow[i + h] == 0
                and all(f_pow[i + j] == 1 for j in range(1, h))
            )
            / m
        )
        pred_cov = 0.25 * (p0h0 - (1.0 - d50) ** 2) - (1.0 / 12.0) * qh
        pred_car_ac_5.append(pred_cov / (0.25 * (1.0 - d50 * d50)))

    print(
        f"  pow50 non-square ({len(nsq_x):,} terms): mean_x={mean_nsq:.5f}, KS(x)={ks_nsq:.5f}, "
        f"KS(r_all)={ks_uniform(r_pow):.5f}"
    )
    print(
        f"  pow50 rem_ac(1..5)  = {[round(v, 5) for v in rem_ac_5]} "
        f"(vs freeze probs {[round(d50, 5), round(p11_50, 5), round(p111_50, 5), 0.0, 0.0]})"
    )
    print(
        f"  pow50 carry_ac(1..5)= {[round(v, 5) for v in car_ac_5]} "
        f"(vs bridge pred {[round(v, 5) for v in pred_car_ac_5]})"
    )

    # Model B (b=2, N=5,000) on powerful numbers
    c_pow_b2, r_pow_b2, amb_pow_b2 = run_model_b_exact(pow50[:5_000], base=2)
    assert amb_pow_b2 == 0
    d5 = sum(f_pow[:5_000]) / 5_000
    pow_b2_c_ac = [
        round(v, 5) for v in sample_autocorr([float(v) for v in c_pow_b2], 3)
    ]
    pow_b2_r_ac = [round(v, 5) for v in sample_autocorr(r_pow_b2, 3)]
    print(
        f"  pow5 Model B (b=2): ambig=0, mean_c={sum(c_pow_b2) / 5000:.5f} "
        f"(pred 1-d5/2={1 - 0.5 * d5:.5f}, inf={carry_b2_inf:.5f}), "
        f"carry_ac(1..3)={pow_b2_c_ac}, "
        f"rem_ac(1..3)={pow_b2_r_ac}"
    )

    # Achilles numbers up to N = 20,000
    ach20 = [x for x in pows_all if x >= 4 and not is_perfect_power(x)][:20_000]
    assert len(ach20) == 20_000
    assert ach20[:7] == [72, 108, 200, 288, 392, 432, 500]
    assert all(math.isqrt(v) ** 2 != v for v in ach20)
    x_ach = ach20[-1]
    a_pred = (alpha - 1.0) * math.sqrt(x_ach) + (beta - 1.0) * (x_ach ** (1.0 / 3.0))
    c_ach, r_ach, x_ach_f, amb_ach = run_model_a_exact(ach20, prec_bits=128)
    assert amb_ach == 0
    c_ach_b2, r_ach_b2, amb_ach_b2 = run_model_b_exact(ach20[:5_000], base=2)
    assert amb_ach_b2 == 0
    ach_a_c_ac = [round(v, 5) for v in sample_autocorr([float(v) for v in c_ach], 3)]
    ach_a_r_ac = [round(v, 5) for v in sample_autocorr(r_ach, 3)]
    ach_b2_c_ac = [
        round(v, 5) for v in sample_autocorr([float(v) for v in c_ach_b2], 3)
    ]
    ach_b2_r_ac = [round(v, 5) for v in sample_autocorr(r_ach_b2, 3)]
    print(
        f"  Achilles (N=20,000, a_N={x_ach:,}, A_pred={a_pred:.1f}): 0 squares, ambig=0"
    )
    print(
        f"    Model A: mean_c={sum(c_ach) / 20000:.5f} (th 0.5), mean_x={sum(x_ach_f) / 20000:.5f}, "
        f"KS(x)={ks_uniform(x_ach_f):.5f}, KS(r)={ks_uniform(r_ach):.5f}"
    )
    print(f"    Model A: carry_ac(1..3)={ach_a_c_ac}, rem_ac(1..3)={ach_a_r_ac}")
    print(
        f"    Model B (b=2, N=5,000): ambig=0, mean_c={sum(c_ach_b2) / 5000:.5f} (th 1.0), "
        f"carry_ac(1..3)={ach_b2_c_ac}, "
        f"rem_ac(1..3)={ach_b2_r_ac}"
    )
    return {
        "powerful_conv": table_powerful_conv_rows,
        "pow_vs_ach": {
            "powerful_a_50k": {
                "c_bar": round(sum(c_pow) / 50_000, 5),
                "ks_r": round(ks_uniform(r_pow), 5),
                "rem_ac": [round(v, 5) for v in rem_ac_5],
                "carry_ac": [round(v, 5) for v in car_ac_5],
                "bridge_pred": [round(v, 5) for v in pred_car_ac_5],
            },
            "powerful_b2_5k": {
                "c_bar": round(sum(c_pow_b2) / 5_000, 5),
                "rem_ac": pow_b2_r_ac,
                "carry_ac": pow_b2_c_ac,
            },
            "achilles_a_20k": {
                "c_bar": round(sum(c_ach) / 20_000, 5),
                "ks_r": round(ks_uniform(r_ach), 5),
                "rem_ac": ach_a_r_ac,
                "carry_ac": ach_a_c_ac,
            },
            "achilles_b2_5k": {
                "c_bar": round(sum(c_ach_b2) / 5_000, 5),
                "rem_ac": ach_b2_r_ac,
                "carry_ac": ach_b2_c_ac,
            },
        },
    }


def _bernoulli_numbers(max_index: int) -> list[Fraction]:
    """Compute exact Bernoulli numbers B_0..B_{max_index} in Fraction arithmetic."""
    b_vals = [Fraction(0)] * (max_index + 1)
    b_vals[0] = Fraction(1)
    for m in range(1, max_index + 1):
        b_vals[m] = -sum(math.comb(m + 1, k) * b_vals[k] for k in range(m)) / (m + 1)
    return b_vals


def _zeta3_euler_maclaurin_interval(
    cutoff_n: int, em_terms: int, bernoulli: list[Fraction]
) -> ExactInterval:
    """Pure-stdlib exact rational Euler-Maclaurin enclosure for zeta(3)."""
    partial = sum(Fraction(1, k**3) for k in range(1, cutoff_n))
    tail = Fraction(1, 2 * cutoff_n * cutoff_n) + Fraction(1, 2 * cutoff_n**3)
    em_sum = sum(
        bernoulli[2 * j] * Fraction(2 * j + 1, 2) * Fraction(1, cutoff_n ** (2 * j + 2))
        for j in range(1, em_terms + 1)
    )
    rem = (
        bernoulli[2 * (em_terms + 1)]
        * Fraction(2 * (em_terms + 1) + 1, 2)
        * Fraction(1, cutoff_n ** (2 * (em_terms + 1) + 2))
    )
    base = partial + tail + em_sum
    return ExactInterval(base + min(rem, Fraction(0)), base + max(rem, Fraction(0)))


def _zeta32_euler_maclaurin_interval(
    sqrt_n: int, em_terms: int, bernoulli: list[Fraction], bits: int = 512
) -> ExactInterval:
    """Pure-stdlib outward-rounded Euler-Maclaurin enclosure for zeta(3/2)."""
    cutoff_n = sqrt_n * sqrt_n
    scale = 1 << bits
    exact_sq = Fraction(0)
    s_lo = 0
    s_hi = 0
    for k in range(1, cutoff_n):
        rk = math.isqrt(k)
        if rk * rk == k:
            exact_sq += Fraction(1, rk**3)
        else:
            r = math.isqrt(k * scale * scale)
            q = r // (k * k)
            s_lo += q
            s_hi += q + 1
    sum_iv = ExactInterval(
        exact_sq + Fraction(s_lo, scale), exact_sq + Fraction(s_hi, scale)
    )

    def _falling_32(count: int) -> Fraction:
        res = Fraction(1)
        for idx in range(count):
            res *= Fraction(3 + 2 * idx, 2)
        return res

    tail = Fraction(2, sqrt_n) + Fraction(1, 2 * cutoff_n * sqrt_n)
    em_sum = sum(
        (bernoulli[2 * j] / math.factorial(2 * j))
        * _falling_32(2 * j - 1)
        * Fraction(1, (cutoff_n ** (2 * j)) * sqrt_n)
        for j in range(1, em_terms + 1)
    )
    rem = (
        (bernoulli[2 * (em_terms + 1)] / math.factorial(2 * (em_terms + 1)))
        * _falling_32(2 * (em_terms + 1) - 1)
        * Fraction(1, (cutoff_n ** (2 * (em_terms + 1))) * sqrt_n)
    )
    tail_base = tail + em_sum
    tail_iv = ExactInterval(
        tail_base + min(rem, Fraction(0)), tail_base + max(rem, Fraction(0))
    )
    return sum_iv + tail_iv


def _sha256_canonical(payload: Any) -> str:
    raw = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def _assert_cert_dual_backend(
    cert_default: ceexp.ExpansionCertificate,
    cert_stdlib: ceexp.ExpansionCertificate,
) -> dict[str, Any]:
    """Verify strict_maximal=True on both backends and enforce bit-for-bit parity."""
    ver_def = verify_certificate(cert_default, strict_maximal=True)
    assert ver_def.ok and ver_def.status == "OK", (
        f"Default backend verification failed: {ver_def}"
    )
    with _backend.force_stdlib():
        ver_std = verify_certificate(cert_stdlib, strict_maximal=True)
    assert ver_std.ok and ver_std.status == "OK", (
        f"Stdlib backend verification failed: {ver_std}"
    )
    assert cert_default.terms == cert_stdlib.terms
    assert cert_default.terms_sha256 == cert_stdlib.terms_sha256
    assert cert_default.interval_sha256 == cert_stdlib.interval_sha256
    assert (cert_default.lo_num, cert_default.hi_num, cert_default.den) == (
        cert_stdlib.lo_num,
        cert_stdlib.hi_num,
        cert_stdlib.den,
    )
    out = cert_stdlib.to_dict()
    out["strict_maximal_status"] = ver_std.status
    return out


def verify_pillar_4_ceexp_certificates(
    table_phase_slip: list[dict[str, Any]],
    pillar3_tables: dict[str, Any],
) -> Path:
    print("\n=== [4] ceexp Algebraic & Rational-Interval Certificates ===")
    twin_primes = (3, 5, 11, 29)
    cousin_primes = (3, 7, 13, 19)
    alg_certs: dict[str, Any] = {}

    for p in twin_primes:
        rad = p * (p + 2)
        poly = IntPolynomial((-rad, 0, 1))
        lo = math.isqrt(rad)
        hi = lo + 1
        res_def = certify_algebraic(
            poly, lo, hi, expansion="continued_fraction", max_terms=15, target_terms=15
        )
        with _backend.force_stdlib():
            res_std = certify_algebraic(
                poly,
                lo,
                hi,
                expansion="continued_fraction",
                max_terms=15,
                target_terms=15,
            )
        expected = tuple([p] + [1, 2 * p] * 7)
        assert res_std.terms == expected, f"Twin CF mismatch for p={p}: {res_std.terms}"
        entry = _assert_cert_dual_backend(res_def.certificate, res_std.certificate)
        entry["family"] = "twin_prime"
        entry["p"] = p
        entry["radicand"] = rad
        alg_certs[f"sqrt({p}*{p + 2})"] = entry

    for p in cousin_primes:
        rad = p * (p + 4)
        poly = IntPolynomial((-rad, 0, 1))
        lo = math.isqrt(rad)
        hi = lo + 1
        res_def = certify_algebraic(
            poly, lo, hi, expansion="continued_fraction", max_terms=19, target_terms=19
        )
        with _backend.force_stdlib():
            res_std = certify_algebraic(
                poly,
                lo,
                hi,
                expansion="continued_fraction",
                max_terms=19,
                target_terms=19,
            )
        half_pm1 = (p - 1) // 2
        expected = tuple([p + 1] + [1, half_pm1, 2, half_pm1, 1, 2 * (p + 1)] * 3)
        assert res_std.terms == expected, (
            f"Cousin CF mismatch for p={p}: {res_std.terms}"
        )
        entry = _assert_cert_dual_backend(res_def.certificate, res_std.certificate)
        entry["family"] = "cousin_prime"
        entry["p"] = p
        entry["radicand"] = rad
        alg_certs[f"sqrt({p}*{p + 4})"] = entry

    # Pure-stdlib Euler-Maclaurin rational enclosure for delta_sq = zeta(3) / zeta(3/2)
    bernoulli = _bernoulli_numbers(52)
    z3_iv = _zeta3_euler_maclaurin_interval(1024, 24, bernoulli)
    z3_cross = _zeta3_euler_maclaurin_interval(2048, 24, bernoulli)
    assert max(z3_iv.lo, z3_cross.lo) <= min(z3_iv.hi, z3_cross.hi)

    # Anchor rigorous enclosures against published 60-digit reference values:
    # Apery's constant zeta(3) (OEIS A002117) and zeta(3/2) (OEIS A078434).
    z3_ref_lo = Fraction(
        1_2020569031_5959428539_9738161511_4499907649_8629234049_8881792271,
        10**60,
    )
    z3_ref_hi = Fraction(
        1_2020569031_5959428539_9738161511_4499907649_8629234049_8881792272,
        10**60,
    )
    assert z3_ref_lo <= z3_iv.lo <= z3_iv.hi <= z3_ref_hi, (
        "zeta(3) Euler-Maclaurin enclosure disagrees with 60-digit reference"
    )

    z32_iv = _zeta32_euler_maclaurin_interval(32, 24, bernoulli, bits=512)
    z32_cross = _zeta32_euler_maclaurin_interval(45, 24, bernoulli, bits=512)
    assert max(z32_iv.lo, z32_cross.lo) <= min(z32_iv.hi, z32_cross.hi)

    z32_ref_lo = Fraction(
        2_6123753486_8548834334_8567567924_0716305708_0065240006_3407573328,
        10**60,
    )
    z32_ref_hi = Fraction(
        2_6123753486_8548834334_8567567924_0716305708_0065240006_3407573329,
        10**60,
    )
    assert z32_ref_lo <= z32_iv.lo <= z32_iv.hi <= z32_ref_hi, (
        "zeta(3/2) Euler-Maclaurin enclosure disagrees with 60-digit reference"
    )

    delta_iv = z3_iv / z32_iv
    carry_iv = (ExactInterval.point(1) - delta_iv) / 2

    zeta_certs: dict[str, Any] = {}
    for key, label, iv in (
        ("delta_square", "zeta(3)/zeta(3/2)", delta_iv),
        ("model_a_carry_rate", "(1 - zeta(3)/zeta(3/2))/2", carry_iv),
    ):
        cert_def = certify_rational_interval("continued_fraction", iv.lo, iv.hi)
        with _backend.force_stdlib():
            cert_std = certify_rational_interval("continued_fraction", iv.lo, iv.hi)
        entry = _assert_cert_dual_backend(cert_def, cert_std)
        entry["expression"] = label
        zeta_certs[key] = entry

    table_hashes = {
        "tab_phase_slip_sha256": _sha256_canonical(table_phase_slip),
        "tab_powerful_conv_sha256": _sha256_canonical(pillar3_tables["powerful_conv"]),
        "tab_pow_vs_ach_sha256": _sha256_canonical(pillar3_tables["pow_vs_ach"]),
    }

    manifest = {
        "schema_version": 1,
        "paper": "prime-gap-root-carry-locking",
        "ceexp_version": ceexp.__version__,
        "dual_backend_parity": True,
        "table_hashes": table_hashes,
        "algebraic_certificates": alg_certs,
        "zeta_interval_certificates": zeta_certs,
    }
    out_path = Path(__file__).resolve().parent / "paper13_certificates.json"
    out_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(
        f"  Certified {len(alg_certs)} algebraic CFs (twin + cousin primes) and "
        f"2 Euler-Maclaurin zeta CFs ({len(zeta_certs['delta_square']['terms'])} and "
        f"{len(zeta_certs['model_a_carry_rate']['terms'])} terms) in dual-backend strict_maximal=True."
    )
    print(
        f"  Wrote deterministic manifest {out_path.name} (table hashes: {len(table_hashes)})."
    )
    return out_path


def main() -> None:
    t0 = time.perf_counter()
    primes = sieve_primes(1_310_000)
    assert len(primes) > 100_002 and primes[99_999] == 1_299_709
    verify_pillar_1_cf_and_bounds(primes)
    table_phase_slip = verify_pillar_2_carry_locking(primes)
    pillar3_tables = verify_pillar_3_powerful_vs_achilles()
    verify_pillar_4_ceexp_certificates(table_phase_slip, pillar3_tables)
    dt = time.perf_counter() - t0
    print(
        f"\nALL VERIFICATIONS PASSED in {dt:.2f}s (0 discrepancies, 0 ambiguous carries)."
    )


if __name__ == "__main__":
    main()
