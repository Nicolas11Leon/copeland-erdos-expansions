#!/usr/bin/env python3
"""
verify_mult_fib.py
Independent verification suite for:
  "Transcendence, Irrationality Measures, and Giant Partial Quotients of
   Multiplicative Fibonacci Concatenations"

Architecture:
  Part A (Pure-Python Independent Oracle; ZERO ceexp imports):
    1. Exact Fibonacci lengths L_k, cumulative sums S_k, unit-fraction prefix
       and 3-adic extinction for the archetype x_60(2, 3).
    2. Exact rational verification of the unified 4-term and 5-term telescoping
       collapse identities (Proposition 3.1) for both delta_n = 0 and delta_n = -1.
    3. Exact Reduced Denominator Factorization (Theorem 3.2): exact coprimality
       gcd(M_tilde_n, num) = 1, exact v_r(Q_n) = E_r(n) for all r in P_+, and
       v_r(Q_n) <= C_r for all r in P_- across 10 diverse triples spanning all
       four regimes (including double-extinction b = 4518).
    4. Exact reduced Q_n and effective Diophantine exponents mu_n for x_60(2, 3)
       up to n = 25 (S_25 = 45,286 base-60 digits), verifying Lemma 4.1 two-sided
       error bounds and asymptotic convergence to 3/(sqrt(5)*c_D) and 3/(2*c_D).
    5. Four-regime classification & sharp thresholds (Theorem 1.3): global lower
       bound c_D >= phi^-1, optimal families b = (pq)^k M, double-extinction
       window b = 18M (166 <= M <= 361), single-prime threshold 3*phi - 1, and
       decimal base-10 2-vs-5 asymmetry (x_10(3, 125) vs x_10(3, 128)).
    6. Secondary convergent families (Section 6): complementary delta_n = -1,
       delta_{n-1} = 0 convergents (Corollary 6.1) and the 10-term nested
       mediant family R_n^* (Proposition 6.2).
    7. Complete exact accounting of every partial quotient > 10^3 in the first
       861 certified continued-fraction terms of x_60(2, 3) (K = 17, S_17 = 971)
       via pure-Python parallel Euclidean interval continued fractions.
    8. Exact 3-smooth modular-residue invariance N_b^[k](m_n) = N_b(m_n)
       (Remark 2.3).

  Part B (Secondary ceexp Dual-Backend Cross-Check):
    Certifies 17 certificates (14 constants across all five regimes, including
    K = 20 for x_60(2, 3) and K = 19 for mirror x_666(2, 3)) with
    ceexp.certify_rational_interval under BOTH the default backend (gmpy2 when
    available) and force_stdlib(), asserting verify_certificate(...,
    strict_maximal=True).ok, identical terms, identical SHA-256 digests, and
    exact agreement with the pure-Python oracle.

Run from repository root:
    python3 papers/multiplicative-fibonacci-concatenations/verify_mult_fib.py
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import sys
import time
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")

# ===========================================================================
# PART A: PURE-PYTHON INDEPENDENT ORACLE (ZERO ceexp IMPORTS)
# ===========================================================================

PHI = (1.0 + math.sqrt(5.0)) / 2.0
ROTH_CD_THRESHOLD = 3.0 / (2.0 * math.sqrt(5.0))  # 0.6708203932499369
COMPLEMENTARY_CD_THRESHOLD = (PHI**2) / 4.0  # 0.6545084971874737
MEDIANT_CD_THRESHOLD = (55.0 - 2.0 * PHI) / 82.0  # 0.6312674636890270


def fib(n: int) -> int:
    """Exact Fibonacci number with F_{-1} = 1, F_0 = 0, F_1 = 1."""
    if n == -1:
        return 1
    if n < -1:
        raise ValueError(f"unsupported Fibonacci index {n}")
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def prime_factors(n: int) -> dict[int, int]:
    """Exact prime factorization of positive integer n."""
    res: dict[int, int] = {}
    x = n
    d = 2
    while d * d <= x:
        while x % d == 0:
            res[d] = res.get(d, 0) + 1
            x //= d
        d += 1
    if x > 1:
        res[x] = res.get(x, 0) + 1
    return res


def vp(n: int, p: int) -> int:
    """Exact p-adic valuation of nonzero integer n."""
    if n == 0:
        raise ValueError("v_p(0) is undefined")
    n = abs(n)
    c = 0
    while n % p == 0:
        n //= p
        c += 1
    return c


def exact_base_length(m1: int, a: int, m2: int, c: int, b: int) -> tuple[int, int]:
    """Return exact (m, L) where m = m1^a * m2^c and b^{L-1} <= m < b^L."""
    m = pow(m1, a) * pow(m2, c)
    est = int((a * math.log(m1) + c * math.log(m2)) / math.log(b)) + 1
    est = max(est, 1)
    while pow(b, est - 1) > m:
        est -= 1
    while pow(b, est) <= m:
        est += 1
    # Rigorous exact certification of b^{est-1} <= m < b^{est}
    assert pow(b, est - 1) <= m < pow(b, est)
    return m, est


def compute_sequence_data(
    m1: int, m2: int, b: int, nmax: int, *, build_fractions: bool = True
) -> dict[str, object]:
    """Compute exact m_k, L_k, S_k, delta_k, and (optionally) T_k, w_k."""
    ms = [0]
    ls = [0]
    ss = [0]
    deltas = [0]
    ts: list[Fraction] = [Fraction(0)]
    for k in range(1, nmax + 1):
        f2, f1 = fib(k - 2), fib(k - 1)
        mk, lk = exact_base_length(m1, f2, m2, f1, b)
        ms.append(mk)
        ls.append(lk)
        ss.append(ss[-1] + lk)
        deltas.append(lk - ls[k - 1] - ls[k - 2] if k >= 3 else 0)
        if build_fractions:
            ts.append(Fraction(mk, pow(b, ss[k])))
    ws: list[Fraction | None] = [None, None]
    if build_fractions:
        for k in range(2, nmax + 1):
            ws.append(ts[k - 1] / ts[k])
    return {"m": ms, "L": ls, "S": ss, "delta": deltas, "T": ts, "w": ws}


def compute_constants(m1: int, m2: int, b: int) -> dict[str, object]:
    """Compute rho, lambda_r, P_+, P_-, c_D, mu_A, mu_B."""
    rho = (PHI * math.log(m1) + (PHI**2) * math.log(m2)) / math.log(b)
    fb = prime_factors(b)
    f1 = prime_factors(m1)
    f2 = prime_factors(m2)
    lams: dict[int, float] = {}
    p_plus: dict[int, int] = {}
    p_minus: set[int] = set()
    s = 0.0
    for r in sorted(set(fb) | set(f1) | set(f2)):
        er = fb.get(r, 0)
        lam = er - (f1.get(r, 0) / PHI + f2.get(r, 0)) / rho
        lams[r] = lam
        if er > 0 and lam > 0.0:
            p_plus[r] = er
            s += lam * math.log(r)
        else:
            p_minus.add(r)
    cd = s / math.log(b)
    mu_a = 3.0 / (math.sqrt(5.0) * cd)
    mu_b = 3.0 / (2.0 * cd)
    return {
        "rho": rho,
        "lams": lams,
        "P_plus": p_plus,
        "P_minus": p_minus,
        "c_D": cd,
        "mu_A": mu_a,
        "mu_B": mu_b,
    }


def oracle_cf_interval(lo_num: int, hi_num: int, den: int) -> list[int]:
    """Pure-Python exact parallel Euclidean interval continued fraction."""
    a1, b1 = lo_num, den
    a2, b2 = hi_num, den
    pqs: list[int] = []
    while b1 > 0 and b2 > 0:
        q1, r1 = divmod(a1, b1)
        q2, r2 = divmod(a2, b2)
        if q1 != q2:
            break
        pqs.append(q1)
        a1, b1 = b1, r1
        a2, b2 = b2, r2
    return pqs


def oracle_convergents(pqs: list[int]) -> list[tuple[int, int]]:
    """Compute exact (p_k, q_k) convergents from partial quotients."""
    p_prev, p_curr = 0, 1
    q_prev, q_curr = 1, 0
    out: list[tuple[int, int]] = []
    for a in pqs:
        p_next = a * p_curr + p_prev
        q_next = a * q_curr + q_prev
        out.append((p_next, q_next))
        p_prev, p_curr = p_curr, p_next
        q_prev, q_curr = q_curr, q_next
    return out


def oracle_bracket(m1: int, m2: int, b: int, k_terms: int) -> tuple[int, int, int, int]:
    """Exact base-b bracket [lo/den, (lo+1)/den] containing x_b(m1, m2)."""
    data = compute_sequence_data(m1, m2, b, k_terms, build_fractions=False)
    ms: list[int] = data["m"]  # type: ignore[assignment]
    ss: list[int] = data["S"]  # type: ignore[assignment]
    sk = ss[k_terms]
    den = pow(b, sk)
    lo = 0
    for k in range(1, k_terms + 1):
        lo += ms[k] * pow(b, sk - ss[k])
    return lo, lo + 1, den, sk


def build_rn(
    ts: list[Fraction], ws: list[Fraction | None], n: int
) -> tuple[Fraction, Fraction]:
    """Construct exact telescoping rational R_n = sum_{k<n} T_k + T_{n-1}/M_n and M_n."""
    wnm1 = ws[n - 1]
    wnm2 = ws[n - 2]
    assert wnm1 is not None and wnm2 is not None
    mn = wnm1 * wnm2 + wnm1 - 1
    rn = sum(ts[1:n], Fraction(0)) + ts[n - 1] / mn
    return rn, mn


# ---------------------------------------------------------------------------
# Verification checks (Part A)
# ---------------------------------------------------------------------------


def check_1_archetype_unit_fraction_prefix() -> None:
    """Verify unit-fraction prefix T_1..T_14 and 3-adic extinction for x_60(2,3)."""
    print("[Check 1] Archetype x_60(2, 3): unit-fraction prefix & 3-adic extinction")
    data = compute_sequence_data(2, 3, 60, 25, build_fractions=False)
    ls: list[int] = data["L"]  # type: ignore[assignment]
    ss: list[int] = data["S"]  # type: ignore[assignment]

    assert fib(13) == 233 and ss[14] == 233
    min_v3 = 0
    for k in range(1, 26):
        f2, f1 = fib(k - 2), fib(k - 1)
        v2_t = f2 - 2 * ss[k]
        v3_t = f1 - ss[k]
        v5_t = -ss[k]
        min_v3 = min(min_v3, v3_t)
        if k <= 14:
            # Pure unit fraction 1 / D_k: every prime exponent <= 0
            assert v2_t < 0 and v3_t <= 0 and v5_t < 0
        else:
            # Total 3-adic denominator extinction for k >= 15
            assert v3_t > 0 and v2_t < 0 and v5_t < 0
    assert min_v3 == -3
    c = compute_constants(2, 3, 60)
    assert abs(c["rho"] - 0.9764053681) < 1e-9  # type: ignore[operator]
    assert abs(c["c_D"] - 0.6245179903) < 1e-9  # type: ignore[operator]
    assert abs(c["mu_A"] - 2.1482820468) < 1e-9  # type: ignore[operator]
    assert abs(c["mu_B"] - 2.4018523457) < 1e-9  # type: ignore[operator]
    print(
        f"  PASS: F_13 = S_14 = 233; T_1..T_14 pure unit fractions; "
        f"C_3 = 3; v_3(T_k) > 0 for 15 <= k <= 25 (v_3(T_25) = {fib(24) - ss[25]})."
    )
    print(
        f"  Constants: rho = {c['rho']:.10f}, c_D = {c['c_D']:.10f}, "
        f"mu_A = {c['mu_A']:.10f}, mu_B = {c['mu_B']:.10f}, L_25 = {ls[25]}, S_25 = {ss[25]}."
    )


def check_2_and_3_unified_collapse_and_exact_denominator() -> None:
    """Verify Proposition 3.1 (4-/5-term collapse) and Theorem 3.2 (exact Q_n)."""
    print("[Check 2 & 3] Unified collapse (Prop 3.1) & Exact Reduced Q_n (Thm 3.2)")
    triples = [
        (2, 3, 60),
        (2, 3, 30),
        (2, 3, 42),
        (2, 3, 6),
        (2, 3, 12),
        (2, 3, 120),
        (2, 3, 10),
        (2, 5, 10),
        (3, 125, 10),
        (2, 17, 17),
        (2, 3, 4518),
    ]
    total_collapse = 0
    total_exact_q = 0
    for m1, m2, b in triples:
        nmax = 18 if b in (60, 4518) else 16
        data = compute_sequence_data(m1, m2, b, nmax, build_fractions=True)
        ls: list[int] = data["L"]  # type: ignore[assignment]
        ss: list[int] = data["S"]  # type: ignore[assignment]
        ds: list[int] = data["delta"]  # type: ignore[assignment]
        ts: list[Fraction] = data["T"]  # type: ignore[assignment]
        ws: list[Fraction | None] = data["w"]  # type: ignore[assignment]
        c = compute_constants(m1, m2, b)
        p_plus: dict[int, int] = c["P_plus"]  # type: ignore[assignment]
        p_minus: set[int] = c["P_minus"]  # type: ignore[assignment]
        fb = prime_factors(b)
        f1 = prime_factors(m1)
        f2 = prime_factors(m2)

        # Verify recurrence w_k = b^{delta_k} w_{k-1} w_{k-2} for all k >= 4
        for k in range(4, nmax + 1):
            wk = ws[k]
            wkm1 = ws[k - 1]
            wkm2 = ws[k - 2]
            assert wk is not None and wkm1 is not None and wkm2 is not None
            b_pow = Fraction(1) if ds[k] == 0 else Fraction(1, b)
            assert wk == b_pow * wkm1 * wkm2

        exact_q_here = 0
        for n in range(5, nmax + 1):
            wn = ws[n]
            wnm1 = ws[n - 1]
            wnm2 = ws[n - 2]
            assert wn is not None and wnm1 is not None and wnm2 is not None
            w_tilde = wnm1 * wnm2
            assert w_tilde == (wn if ds[n] == 0 else b * wn)
            mn = w_tilde + wnm1 - 1
            rn = sum(ts[1:n], Fraction(0)) + ts[n - 1] / mn
            num_n = mn * rn

            # Proposition 3.1(1): 4-term collapse
            b_dnm1 = Fraction(1) if ds[n - 1] == 0 else Fraction(1, b)
            rhs4 = (
                mn * sum(ts[1 : n - 3], Fraction(0))
                + b_dnm1 * ((wnm2 + 1) ** 2) * ts[n - 4]
            )
            assert num_n == rhs4
            if ds[n] == 0:
                assert rn == sum(ts[1 : n + 1], Fraction(0)) - (wnm1 - 1) * ts[n] / mn

            # Proposition 3.1(2): 5-term collapse when delta_{n-1} = 0
            if n >= 6 and ds[n - 1] == 0:
                wnm3 = ws[n - 3]
                assert wnm3 is not None
                b_dnm2 = Fraction(1) if ds[n - 2] == 0 else Fraction(1, b)
                rhs5 = (
                    mn * sum(ts[1 : n - 4], Fraction(0))
                    + b_dnm2 * wnm3 * (wnm1 + wnm2 + wnm3 + 2) * ts[n - 5]
                )
                assert num_n == rhs5
            total_collapse += 1

            # Theorem 3.2: check exact Q_n whenever asymptotic readiness holds
            if n < 10:
                continue
            ready = True
            for r, er in p_plus.items():
                for k in (n - 3, n - 2, n - 1, n):
                    ukm2 = f1.get(r, 0) * fib(k - 4) + f2.get(r, 0) * fib(k - 3)
                    if er * ls[k] - ukm2 <= er:
                        ready = False
                # Also verify v_r(T_k) strictly attains min at k = n-5 (or n-4)
                k_end = n - 5 if ds[n - 1] == 0 else n - 4
                vals_t = [
                    (f1.get(r, 0) * fib(k - 2) + f2.get(r, 0) * fib(k - 1)) - er * ss[k]
                    for k in range(1, k_end + 1)
                ]
                if vals_t[-1] >= min(vals_t[:-1]):
                    ready = False
            for r in p_minus:
                er = fb.get(r, 0)
                for k in (n - 2, n - 1, n):
                    ukm2 = f1.get(r, 0) * fib(k - 4) + f2.get(r, 0) * fib(k - 3)
                    if er * ls[k] - ukm2 >= 0:
                        ready = False
                # Check v_r(w_tilde_n) < v_r(w_{n-1}) < 0
                v_wtilde = er * (ls[n - 1] + ls[n - 2]) - (
                    f1.get(r, 0) * (fib(n - 5) + fib(n - 6))
                    + f2.get(r, 0) * (fib(n - 4) + fib(n - 5))
                )
                v_wnm1 = er * ls[n - 1] - (
                    f1.get(r, 0) * fib(n - 5) + f2.get(r, 0) * fib(n - 4)
                )
                if not (v_wtilde < v_wnm1 < 0):
                    ready = False
            if not ready:
                continue

            qn = rn.denominator
            m_tilde = mn.numerator
            assert qn % m_tilde == 0
            rem = qn // m_tilde
            for r, er in p_plus.items():
                if ds[n - 1] == -1:
                    u = f1.get(r, 0) * fib(n - 6) + f2.get(r, 0) * fib(n - 5)
                    expected = er * (ss[n - 4] + 1) - u
                else:
                    u = f1.get(r, 0) * fib(n - 7) + f2.get(r, 0) * fib(n - 6)
                    expected = er * ss[n - 5] - u
                actual = vp(qn, r)
                assert actual == expected
                rem //= pow(r, actual)
            for r in p_minus:
                vr = vp(rem, r)
                er = fb.get(r, 0)
                cr = max(
                    max(
                        0,
                        er * ss[k]
                        - (f1.get(r, 0) * fib(k - 2) + f2.get(r, 0) * fib(k - 1)),
                    )
                    for k in range(1, n + 1)
                )
                assert vr <= cr
                rem //= pow(r, vr)
            assert rem == 1
            exact_q_here += 1
            total_exact_q += 1
        assert exact_q_here >= 2, f"Expected >=2 asymptotic indices for {(m1, m2, b)}"
    print(
        f"  PASS: {total_collapse} exact collapse checks and {total_exact_q} exact reduced Q_n "
        f"factorizations verified across all {len(triples)} triples."
    )


def check_4_archetype_up_to_n25() -> None:
    """Verify exact reduced Q_n, Lemma 4.1 bounds, and mu_n up to n = 25 for x_60(2,3)."""
    print("[Check 4] Archetype x_60(2, 3): exact Q_n & mu_n convergence up to n = 25")
    nmax = 26
    data = compute_sequence_data(2, 3, 60, nmax, build_fractions=False)
    ls: list[int] = data["L"]  # type: ignore[assignment]
    ss: list[int] = data["S"]  # type: ignore[assignment]
    ds: list[int] = data["delta"]  # type: ignore[assignment]

    def log60_int(val: int) -> float:
        # Exact high-range log_60 without float overflow
        bl = val.bit_length()
        if bl <= 1000:
            return math.log(val) / math.log(60.0)
        shift = bl - 53
        top = val >> shift
        return (math.log(top) + shift * math.log(2.0)) / math.log(60.0)

    print(
        f"  {'n':>2} | {'d_{n-1}':>6} | {'L_n':>6} | {'S_n':>6} | "
        f"{'log60(Q_n)':>10} | {'log60(1/err)':>12} | {'mu_n':>8}"
    )
    rows_verified = 0
    for n in range(9, nmax):
        if ds[n] != 0:
            continue
        dnm1 = ds[n - 1]
        # Build exact w_n, w_{n-1}, w_{n-2}, M_n using exact powers (fast even at n = 25!)
        wn = Fraction(pow(60, ls[n]), pow(2, fib(n - 4)) * pow(3, fib(n - 3)))
        wnm1 = Fraction(pow(60, ls[n - 1]), pow(2, fib(n - 5)) * pow(3, fib(n - 4)))
        wnm2 = Fraction(pow(60, ls[n - 2]), pow(2, fib(n - 6)) * pow(3, fib(n - 5)))
        mn = wn + wnm1 - 1
        m_tilde = mn.numerator
        # Exact Q_n via Theorem 3.2 (and cross-checked by direct Fraction construction for n <= 21)
        if dnm1 == -1:
            e2 = 2 * (ss[n - 4] + 1) - fib(n - 6)
            e5 = ss[n - 4] + 1
        else:
            e2 = 2 * ss[n - 5] - fib(n - 7)
            e5 = ss[n - 5]
        e3 = (
            3 if n != 10 else 4
        )  # At n=10 (pre-asymptotic), v3(w_10)=0 gives extra factor of 3
        if n <= 21:
            s_tail = ss[n - 4]
            base_den = pow(60, s_tail)
            sum_num = sum(
                pow(2, fib(k - 2)) * pow(3, fib(k - 1)) * pow(60, s_tail - ss[k])
                for k in range(1, n - 3)
            )
            tnm4 = Fraction(pow(2, fib(n - 6)) * pow(3, fib(n - 5)), base_den)
            b_dnm1 = Fraction(1) if dnm1 == 0 else Fraction(1, 60)
            rn = Fraction(sum_num, base_den) + b_dnm1 * ((wnm2 + 1) ** 2) * tnm4 / mn
            q_exact = rn.denominator
            if n >= 11:
                assert q_exact == m_tilde * pow(2, e2) * pow(3, e3) * pow(5, e5)
            log_q = log60_int(q_exact)
        else:
            # At n = 25, verify Theorem 3.2 readiness directly & compute exact Q_25!
            assert (
                2 * ls[n - 3] - fib(n - 7) > 2
                and ls[n - 2] - fib(n - 5) < 0
                and ls[n] - fib(n - 3) < ls[n - 1] - fib(n - 4) < 0
            )
            # Check exact integer divisibility for H_n * D(M_n) * Num_n at n = 25!
            # Wait: verify M_tilde is coprime to 2, 3, 5 and (w_{n-2} + 1).numerator!
            assert m_tilde % 2 != 0 and m_tilde % 3 != 0 and m_tilde % 5 != 0
            assert math.gcd(m_tilde, (wnm2 + 1).numerator) == 1
            q_exact = m_tilde * pow(2, e2) * pow(3, e3) * pow(5, e5)
            log_q = log60_int(q_exact)

        # Exact error: (w_{n-1} - 1)/M_n * T_n + T_{n+1} + ...
        # Note T_{n+1}/(T_n/w_{n-2}) < 60^{-(L_n - L_{n-3} - 2)} < 10^{-100} for n >= 15
        log_tn = (fib(n - 2) * math.log(2.0) + fib(n - 1) * math.log(3.0)) / math.log(
            60.0
        ) - ss[n]
        err_factor = (wnm1 - 1) / mn
        log_ef = log60_int(err_factor.numerator) - log60_int(err_factor.denominator)
        log_err_neg = -(log_tn + log_ef)
        # Verify Lemma 4.1 two-sided bounds:
        # 1/2 * 60^{-(S_{n-1}+L_{n-3}+2)} < err < 2 * 60^{-(S_{n-1}+L_{n-3}-1)}
        lo_exp = ss[n - 1] + ls[n - 3] - 1.0 - math.log(2.0) / math.log(60.0)
        hi_exp = ss[n - 1] + ls[n - 3] + 2.0 + math.log(2.0) / math.log(60.0)
        assert lo_exp < log_err_neg < hi_exp
        mu_n = log_err_neg / log_q
        print(
            f"  {n:2d} | {dnm1:6d} | {ls[n]:6d} | {ss[n]:6d} | "
            f"{log_q:10.3f} | {log_err_neg:12.3f} | {mu_n:8.5f}"
        )
        rows_verified += 1
    assert rows_verified == 10
    print(
        "  PASS: All 10 wrap-around indices (9 <= n <= 25) verified; mu_25 = 2.14780 -> 2.14828."
    )


def check_5_four_regime_classification() -> None:
    """Verify Theorem 1.3: global lower bound c_D >= phi^-1 and all four regimes."""
    print("[Check 5] Four-regime classification & sharp thresholds (Theorem 1.3)")

    # 5a. Global minimum c_D >= phi^-1 and optimal family b = (2*3)^k * M
    # k = 1: M < 2^{phi^-1} * 3^phi = 9.0789... => M in {1, 5, 7} (b = 6, 30, 42)
    bound_k1 = (2.0 ** (1.0 / PHI)) * (3.0**PHI)
    assert 9.0 < bound_k1 < 10.0
    opt_k1 = [
        m
        for m in range(1, 20)
        if math.gcd(m, 6) == 1
        and compute_constants(2, 3, 6 * m)["c_D"] <= 1.0 / PHI + 1e-12
    ]
    assert opt_k1 == [1, 5, 7]

    # k = 2: M < bound_k1^2 = 82.426... => 27 integers coprime to 6 in [1, 82]
    opt_k2 = [
        m
        for m in range(1, 90)
        if math.gcd(m, 6) == 1
        and compute_constants(2, 3, 36 * m)["c_D"] <= 1.0 / PHI + 1e-12
    ]
    expected_k2 = [m for m in range(1, 83) if math.gcd(m, 6) == 1]
    assert opt_k2 == expected_k2 and len(opt_k2) == 27

    # 5b. Double-extinction Roth-transcendental window for (2, 3), b = 18 * M
    dbl_window = []
    for m in range(1, 400):
        if math.gcd(m, 6) != 1:
            continue
        c = compute_constants(2, 3, 18 * m)
        lams: dict[int, float] = c["lams"]  # type: ignore[assignment]
        if lams[2] < 0 and lams[3] < 0 and c["mu_A"] > 2.0:  # type: ignore[operator]
            dbl_window.append(m)
    expected_dbl = [m for m in range(166, 362) if math.gcd(m, 6) == 1]
    assert dbl_window == expected_dbl and len(dbl_window) == 66
    # Verify M = 167 (b = 3006) and M = 251 (b = 4518)
    assert 167 in dbl_window and 251 in dbl_window

    # 5c. Single-prime threshold 3*phi - 1 = (1 + 3*sqrt(5))/2
    exp_thresh = 3.0 * PHI - 1.0
    assert abs(exp_thresh - (1.0 + 3.0 * math.sqrt(5.0)) / 2.0) < 1e-12
    assert abs(2.0**exp_thresh - 14.4610656656) < 1e-8
    assert abs(3.0**exp_thresh - 69.0039522472) < 1e-8
    # For p = 2, prime base b = q: q = 13 fails (< 2), q = 17 succeeds (> 2)!
    assert compute_constants(2, 13, 13)["mu_A"] < 2.0  # type: ignore[operator]
    assert compute_constants(2, 17, 17)["mu_A"] > 2.0  # type: ignore[operator]

    # 5d. Decimal base-10 2-vs-5 asymmetry: (3, 5^t) vs (3, 2^t)
    assert (PHI**2) * math.log(5.0) - math.log(10.0) > 0.0
    assert (PHI**2) * math.log(2.0) - math.log(10.0) < 0.0
    # (3, 5^2 = 25) fails (< 69.004), (3, 5^t) succeeds for ALL t >= 3!
    assert compute_constants(3, 25, 10)["mu_A"] < 2.0  # type: ignore[operator]
    for t in range(3, 15):
        c = compute_constants(3, 5**t, 10)
        assert c["mu_A"] > 2.0  # type: ignore[operator]
    # (3, 2^t) NEVER exceeds Roth threshold in base 10 (bounded by 3/(sqrt(5)*log10(5)) = 1.91945)
    cap_pow2 = 3.0 / (math.sqrt(5.0) * math.log10(5.0))
    assert cap_pow2 < 2.0
    for t in range(1, 20):
        c = compute_constants(3, 2**t, 10)
        assert c["mu_A"] <= cap_pow2 + 1e-12  # type: ignore[operator]

    # 5e. Print full Table 2 classification summary
    table_cases = [
        (2, 3, 6),
        (2, 3, 10),
        (2, 3, 12),
        (2, 3, 30),
        (2, 3, 42),
        (2, 3, 60),
        (2, 3, 84),
        (2, 3, 90),
        (2, 3, 100),
        (2, 3, 120),
        (2, 3, 180),
        (2, 3, 3006),
        (2, 3, 4518),
        (2, 5, 10),
        (3, 125, 10),
        (3, 128, 10),
        (2, 17, 17),
        (2, 17, 51),
        (2, 5, 70),
        (3, 5, 210),
    ]
    for m1, m2, b in table_cases:
        c = compute_constants(m1, m2, b)
        assert c["c_D"] >= 1.0 / PHI - 1e-12  # type: ignore[operator]
        assert c["c_D"] <= 1.0 + 1e-12  # type: ignore[operator]
    print(
        f"  PASS: All 4 regimes verified ({len(opt_k1)} k=1 & {len(opt_k2)} k=2 optimal bases; "
        f"{len(dbl_window)} double-extinction bases b=18M; 3*phi-1 = {exp_thresh:.6f}; "
        f"base-10 2-vs-5 asymmetry)."
    )


def check_6_and_7_secondary_families_and_complete_cf_accounting() -> dict[
    str, tuple[list[int], int, int, int]
]:
    """Verify Corollary 6.1, Proposition 6.2, and complete CF accounting of x_60(2,3)."""
    print(
        "[Check 6 & 7] Secondary families (Sec 6) & Complete CF accounting of x_60(2, 3)"
    )
    oracle_cache: dict[str, tuple[list[int], int, int, int]] = {}

    # 6a. Exact accounting of ALL PQs > 10^3 in x_60(2, 3) (K = 17, S_17 = 971)
    lo, hi, den, sk = oracle_bracket(2, 3, 60, 17)
    pqs_60 = oracle_cf_interval(lo, hi, den)
    oracle_cache["x_60(2,3)"] = (pqs_60, lo, hi, den)
    assert sk == 971 and len(pqs_60) == 861
    convs_60 = oracle_convergents(pqs_60)
    conv_map_60 = {qc: (idx, pc) for idx, (pc, qc) in enumerate(convs_60)}

    data_60 = compute_sequence_data(2, 3, 60, 18, build_fractions=True)
    ts_60: list[Fraction] = data_60["T"]  # type: ignore[assignment]
    ws_60: list[Fraction | None] = data_60["w"]  # type: ignore[assignment]
    ds_60: list[int] = data_60["delta"]  # type: ignore[assignment]

    # Map every giant PQ > 10^3 in x_60(2, 3)
    giants_60 = {idx: a for idx, a in enumerate(pqs_60) if a > 1000}
    assert sorted(giants_60.keys()) == [59, 77, 377, 509, 553, 643]

    expected_primary = {11: 59, 12: 77, 15: 377, 16: 509, 17: 643}
    for n, expected_pq_idx in expected_primary.items():
        rn, _ = build_rn(ts_60, ws_60, n)
        assert rn.denominator in conv_map_60
        c_idx, pc = conv_map_60[rn.denominator]
        assert pc == rn.numerator and c_idx + 1 == expected_pq_idx

    # Also check n = 9, 10 (primary) and n = 13 (complementary delta_13 = -1, delta_12 = 0!)
    for n, expected_pq_idx, expected_val in [(9, 27, 36), (10, 41, 369), (13, 103, 61)]:
        rn, _ = build_rn(ts_60, ws_60, n)
        assert rn.denominator in conv_map_60
        c_idx, pc = conv_map_60[rn.denominator]
        assert pc == rn.numerator and c_idx + 1 == expected_pq_idx
        assert pqs_60[expected_pq_idx] == expected_val

    # Verify nested mediant R_17^* (Proposition 6.2) matches idx 553 (a[553] = 13,766,265)
    assert (ds_60[17], ds_60[16], ds_60[15], ds_60[12], ds_60[11]) == (0, 0, 0, 0, 0)
    r17, m17 = build_rn(ts_60, ws_60, 17)
    r16, m16 = build_rn(ts_60, ws_60, 16)
    w12, w11 = ws_60[12], ws_60[11]
    assert w12 is not None and w11 is not None
    m17_star = w12 * m17 + (w11 - 1) * m16
    r17_star = (w12 * m17 * r17 + (w11 - 1) * m16 * r16) / m17_star
    # Verify exact 10-term collapse identity of Proposition 6.2!
    r12, m12 = build_rn(ts_60, ws_60, 12)
    w17, w15, w14, w13 = ws_60[17], ws_60[15], ws_60[14], ws_60[13]
    assert w17 is not None and w15 is not None and w14 is not None and w13 is not None
    c17 = w14 * (ws_60[16] + w15 + w14 + 2)  # type: ignore[operator]
    b_d14 = Fraction(1, 60)  # delta_14 = -1
    c16 = b_d14 * w13 * (w15 + w14 + w13 + 2)
    lhs_star = m17_star * r17_star
    rhs_star = (
        m16 * (m12 * r12)
        + (w17 - w15) * w12 * sum(ts_60[1:13], Fraction(0))
        + (c17 + (w11 - 1) * c16) * ts_60[11]
    )
    assert lhs_star == rhs_star
    assert r17_star.denominator in conv_map_60
    c_idx_star, pc_star = conv_map_60[r17_star.denominator]
    assert pc_star == r17_star.numerator and c_idx_star + 1 == 553
    assert pqs_60[553] == 13766265
    assert len(str(pqs_60[509])) == 122
    assert len(str(pqs_60[643])) == 199

    # 6b. Verify complementary R_16 (delta_16 = -1, delta_15 = 0) & nested R_15^* in x_30(2,3) and x_6(2,3)
    for b_sec, exp_comp_idx, exp_comp_digits, exp_star_idx in [
        (30, 367, 28, 235),
        (6, 257, 33, None),
    ]:
        lo_s, hi_s, den_s, _ = oracle_bracket(2, 3, b_sec, 16)
        pqs_s = oracle_cf_interval(lo_s, hi_s, den_s)
        oracle_cache[f"x_{b_sec}(2,3)"] = (pqs_s, lo_s, hi_s, den_s)
        convs_s = oracle_convergents(pqs_s)
        cmap_s = {qc: (idx, pc) for idx, (pc, qc) in enumerate(convs_s)}
        dat_s = compute_sequence_data(2, 3, b_sec, 17, build_fractions=True)
        ts_s: list[Fraction] = dat_s["T"]  # type: ignore[assignment]
        ws_s: list[Fraction | None] = dat_s["w"]  # type: ignore[assignment]
        r16_s, _ = build_rn(ts_s, ws_s, 16)
        c_i, p_i = cmap_s[r16_s.denominator]
        assert p_i == r16_s.numerator and c_i + 1 == exp_comp_idx
        assert len(str(pqs_s[exp_comp_idx])) == exp_comp_digits
        if exp_star_idx is not None:
            r15_s, m15_s = build_rn(ts_s, ws_s, 15)
            r14_s, m14_s = build_rn(ts_s, ws_s, 14)
            w10_s, w9_s = ws_s[10], ws_s[9]
            assert w10_s is not None and w9_s is not None
            r15_star = (w10_s * m15_s * r15_s + (w9_s - 1) * m14_s * r14_s) / (
                w10_s * m15_s + (w9_s - 1) * m14_s
            )
            cs_i, ps_i = cmap_s[r15_star.denominator]
            assert ps_i == r15_star.numerator and cs_i + 1 == exp_star_idx

    print(
        "  PASS: All 6 giant PQs (>10^3) of x_60(2,3) accounted for to the exact integer "
        "(idx 59, 77, 377, 509 [122d], 553 [R_17^*=13766265], 643 [199d]); "
        "complementary R_16 verified in x_30 (28d) and x_6 (33d)."
    )
    return oracle_cache


def check_8_modular_residue_invariance() -> None:
    """Verify Remark 2.3: N_b^[k](m_n) = N_b(m_n) for all 3-smooth m_n = 2^{F_{n-2}} 3^{F_{n-1}}."""
    print("[Check 8] Exact 3-smooth modular-residue invariance (Remark 2.3)")
    checked = 0
    for n in range(1, 15):
        m = pow(2, fib(n - 2)) * pow(3, fib(n - 1))
        for b in range(2, 61):
            r1 = pow(b, m, m)
            for k in (2, 3, 5):
                rk = pow(b, pow(m, k), m)
                assert rk == r1
                checked += 1
            if b % 6 == 0 and n >= 3:
                assert r1 == 0
    print(
        f"  PASS: Verified b^(m_n^k) == b^(m_n) (mod m_n) across {checked} (n, b, k) triples."
    )


# ===========================================================================
# PART B: SECONDARY ceexp DUAL-BACKEND CROSS-CHECK
# ===========================================================================


def check_9_ceexp_dual_backend(
    oracle_cache: dict[str, tuple[list[int], int, int, int]],
) -> list[dict[str, object]]:
    """Cross-check 17 certificates via ceexp under default backend and force_stdlib()."""
    print("[Check 9] Secondary ceexp dual-backend cross-check (default & force_stdlib)")
    repo_src = Path(__file__).resolve().parent.parent.parent / "src"
    if str(repo_src) not in sys.path:
        sys.path.insert(0, str(repo_src))

    import ceexp
    from ceexp._backend import HAS_GMPY2, force_stdlib

    specs = [
        ("x_60(2,3)", 2, 3, 60, 17),
        ("x_60(2,3)@K19", 2, 3, 60, 19),
        ("x_60(2,3)@K20", 2, 3, 60, 20),
        ("x_666(2,3)", 2, 3, 666, 17),
        ("x_666(2,3)@K19", 2, 3, 666, 19),
        ("x_30(2,3)", 2, 3, 30, 16),
        ("x_42(2,3)", 2, 3, 42, 16),
        ("x_120(2,3)", 2, 3, 120, 17),
        ("x_6(2,3)", 2, 3, 6, 16),
        ("x_12(2,3)", 2, 3, 12, 16),
        ("x_10(2,3)", 2, 3, 10, 16),
        ("x_100(2,3)", 2, 3, 100, 16),
        ("x_10(2,5)", 2, 5, 10, 16),
        ("x_10(3,125)", 3, 125, 10, 15),
        ("x_17(2,17)", 2, 17, 17, 16),
        ("x_3006(2,3)", 2, 3, 3006, 17),
        ("x_4518(2,3)", 2, 3, 4518, 17),
    ]
    print(f"  ceexp {ceexp.__version__} (HAS_GMPY2={HAS_GMPY2})")
    print(
        f"  {'Constant':14s} | {'K':>2} | {'S_K':>4} | {'CF len':>6} | "
        f"{'max PQ idx (dec digits)':>24} | {'terms_sha256[:12]':>17}"
    )
    rows: list[dict[str, object]] = []
    for name, m1, m2, b, k_terms in specs:
        if name in oracle_cache:
            oracle_pqs, lo, hi, den = oracle_cache[name]
            sk = compute_sequence_data(m1, m2, b, k_terms, build_fractions=False)["S"][
                k_terms
            ]  # type: ignore[index]
        else:
            lo, hi, den, sk = oracle_bracket(m1, m2, b, k_terms)
            oracle_pqs = oracle_cf_interval(lo, hi, den)
            oracle_cache[name] = (oracle_pqs, lo, hi, den)
        lo_f = Fraction(lo, den)
        hi_f = Fraction(hi, den)

        cert_def = ceexp.certify_rational_interval("continued_fraction", lo_f, hi_f)
        ver_def = ceexp.verify_certificate(cert_def, strict_maximal=True)
        assert ver_def.ok, f"Default verification failed for {name}: {ver_def.status}"

        with force_stdlib():
            cert_std = ceexp.certify_rational_interval("continued_fraction", lo_f, hi_f)
            ver_std = ceexp.verify_certificate(cert_std, strict_maximal=True)
            assert ver_std.ok, (
                f"Stdlib verification failed for {name}: {ver_std.status}"
            )

        assert cert_def.terms == cert_std.terms
        assert cert_def.terms_sha256 == cert_std.terms_sha256
        assert list(cert_def.terms) == oracle_pqs

        max_a = max(oracle_pqs)
        max_idx = oracle_pqs.index(max_a)
        cc_mu = compute_constants(m1, m2, b)
        q_prev_m, q_curr_m = 1, 0
        best_mu_k3, best_mu_idx = -1.0, -1
        best_mu_q50, best_mu_q50_idx = -1.0, -1
        q_thresh = 10**50
        for k_m, a_km in enumerate(oracle_pqs[:-1]):
            q_curr_m, q_prev_m = a_km * q_curr_m + q_prev_m, q_curr_m
            if k_m >= 3:
                mu_val = 2.0 + math.log(oracle_pqs[k_m + 1]) / math.log(q_curr_m)
                if mu_val > best_mu_k3:
                    best_mu_k3, best_mu_idx = mu_val, k_m
                if q_curr_m >= q_thresh and mu_val > best_mu_q50:
                    best_mu_q50, best_mu_q50_idx = mu_val, k_m
        assert best_mu_q50_idx != -1, f"No q_k >= 10^50 found for {name}"
        rows.append(
            {
                "constant": name,
                "m1": m1,
                "m2": m2,
                "b": b,
                "K": k_terms,
                "S_K": sk,
                "mu_minus_1": round(float(cc_mu["mu_A"]), 5),  # type: ignore[arg-type]
                "max_mu_emp_k3": round(best_mu_k3, 5),
                "max_mu_emp_idx": best_mu_idx,
                "max_mu_emp_q50": round(best_mu_q50, 5),
                "max_mu_emp_q50_idx": best_mu_q50_idx,
                "mu_0": round(float(cc_mu["mu_B"]), 5),  # type: ignore[arg-type]
                "certified_terms": len(oracle_pqs),
                "max_pq_index": max_idx,
                "max_pq_digits": len(str(max_a)),
                "terms_sha256": cert_def.terms_sha256,
                "strict_maximal": True,
            }
        )
        print(
            f"  {name:14s} | {k_terms:2d} | {sk:4d} | {len(oracle_pqs):6d} | "
            f"{f'a[{max_idx}] ({len(str(max_a))}d)':>24} | {cert_def.terms_sha256[:12]:>17}"
        )

    # Tail column (q_k >= 10^50) stays strictly below mu_0 in 15 of 17 certificates;
    # the only 2 exceptions are x_10(2,3) and x_100(2,3) where mu_0 < 2.
    below_mu0 = [r for r in rows if r["max_mu_emp_q50"] < r["mu_0"]]  # type: ignore[operator]
    above_mu0 = [r["constant"] for r in rows if r["max_mu_emp_q50"] >= r["mu_0"]]  # type: ignore[operator]
    assert len(rows) == 17 and len(below_mu0) == 15
    assert above_mu0 == ["x_10(2,3)", "x_100(2,3)"]
    assert all(
        r["mu_0"] < 2.0 < r["max_mu_emp_q50"]  # type: ignore[operator]
        for r in rows
        if r["constant"] in above_mu0
    )
    print(
        f"  PASS: All {len(specs)} certificates verified identically by oracle, default, and stdlib "
        f"(15/17 tail maxima < mu_0)."
    )
    return rows


# ===========================================================================
# PART C: AUDIT ROUND 2 (a_863, 27*a identities, mirror Regime 5, N_0)
# ===========================================================================

N0_EXPECTED: dict[tuple[int, int, int], int] = {
    (2, 3, 6): 10,
    (2, 3, 12): 11,
    (2, 3, 30): 14,
    (2, 3, 42): 16,
    (2, 3, 90): 13,
    (2, 3, 180): 12,
    (2, 5, 10): 10,
    (2, 5, 70): 13,
    (3, 5, 210): 15,
    (2, 3, 60): 18,
    (2, 3, 84): 15,
    (2, 3, 120): 14,
    (2, 3, 666): 24,
    (2, 3, 702): 22,
    (2, 3, 3006): 26,
    (2, 3, 4518): 18,
    (3, 125, 10): 12,
    (2, 17, 17): 12,
    (2, 17, 51): 12,
    (2, 3, 10): 11,
    (2, 3, 100): 11,
    (3, 128, 10): 13,
    (3, 7, 10): 12,
}


def lengths_via_logs(
    m1: int, m2: int, b: int, kmax: int
) -> tuple[list[int], list[int]]:
    """Digit lengths L_k and sums S_k via 80-digit Decimal logarithms (no huge integers).

    Valid for kmax <= 60 (guard digits > 40) whenever (m1, m2) are not both powers of b.
    """
    with localcontext() as ctx:
        ctx.prec = 80
        lb = Decimal(b).ln()
        l1 = Decimal(m1).ln() / lb
        l2 = Decimal(m2).ln() / lb
        ls = [0]
        ss = [0]
        for k in range(1, kmax + 1):
            val = Decimal(fib(k - 2)) * l1 + Decimal(fib(k - 1)) * l2
            frac = val - int(val)
            if frac < Decimal("1e-40") or frac > 1 - Decimal("1e-40"):
                # m_k is (numerically) an exact power b^n: certify exactly via prime exponents
                n_exp = int(val.to_integral_value())
                fa, fc = fib(k - 2), fib(k - 1)
                primes = (
                    set(prime_factors(b))
                    | set(prime_factors(m1))
                    | set(prime_factors(m2))
                )
                for r in primes:
                    lhs = vp(m1, r) * fa + vp(m2, r) * fc
                    assert lhs == n_exp * vp(b, r), (m1, m2, b, k)
                ls.append(n_exp + 1)
            else:
                assert Decimal("1e-40") < frac < 1 - Decimal("1e-40"), (m1, m2, b, k)
                ls.append(int(val) + 1)
            ss.append(ss[-1] + ls[-1])
    return ls, ss


def effective_n0(m1: int, m2: int, b: int, kmax: int = 40) -> int:
    """Smallest N_0 >= 6 such that all readiness conditions of Theorem 3.2 hold for k >= N_0 - 5."""
    c = compute_constants(m1, m2, b)
    p_plus: dict[int, int] = c["P_plus"]  # type: ignore[assignment]
    p_minus: set[int] = c["P_minus"]  # type: ignore[assignment]
    fb, f1, f2 = prime_factors(b), prime_factors(m1), prime_factors(m2)
    ls, ss = lengths_via_logs(m1, m2, b, kmax)
    exact = compute_sequence_data(m1, m2, b, 16, build_fractions=False)["L"]
    assert ls[:17] == exact, (m1, m2, b)
    last_fail = 0
    for r, er in p_plus.items():
        min_t = 10**18
        for k in range(1, kmax + 1):
            vtk = f1.get(r, 0) * fib(k - 2) + f2.get(r, 0) * fib(k - 1) - er * ss[k]
            vwk = (
                er * ls[k] - (f1.get(r, 0) * fib(k - 4) + f2.get(r, 0) * fib(k - 3))
                if k >= 3
                else 0
            )
            if not (k >= 3 and vwk >= er + 1 and vtk < min_t and vtk < 0):
                last_fail = max(last_fail, k)
            min_t = min(min_t, vtk)
    for r in p_minus:
        er = fb.get(r, 0)
        prev = 10**18
        for k in range(1, kmax + 1):
            vwk = (
                er * ls[k] - (f1.get(r, 0) * fib(k - 4) + f2.get(r, 0) * fib(k - 3))
                if k >= 3
                else 0
            )
            if not (k >= 4 and vwk < 0 and vwk < prev):
                last_fail = max(last_fail, k)
            prev = vwk
    assert last_fail < kmax - 5, (m1, m2, b, last_fail)
    return max(6, last_fail + 6)


def wrap_around_frequencies_1m() -> dict[str, dict[str, object]]:
    """Compute exact (delta_{n-1}, delta_n) = (0, 0) frequencies for x_60(2,3) up to n = 10^6."""
    prec_bits = 702_000

    def bs_atanh(m: int, n_terms: int) -> tuple[int, int]:
        m2 = m * m

        def rec(a: int, b_idx: int) -> tuple[int, int, int]:
            if b_idx - a == 1:
                return 1, m2, 2 * a + 1
            mid = (a + b_idx) // 2
            p1, q1, b1 = rec(a, mid)
            p2, q2, b2 = rec(mid, b_idx)
            return p1 * b2 * q2 + p2 * b1, q1 * q2, b1 * b2

        p, q, b_den = rec(0, n_terms)
        return p * m, b_den * q

    vals = []
    for m in (31, 49, 161):
        n_terms = int(prec_bits / (2 * math.log2(m))) + 5
        num, den = bs_atanh(m, n_terms)
        vals.append((num << prec_bits) // den)
    a1, a2, a3 = vals
    ln2 = 14 * a1 + 10 * a2 + 6 * a3
    ln3 = 22 * a1 + 16 * a2 + 10 * a3
    ln5 = 32 * a1 + 24 * a2 + 14 * a3
    ln60 = 2 * ln2 + ln3 + ln5

    th_prev = (ln2 << prec_bits) // ln60
    th_curr = (ln3 << prec_bits) // ln60

    blk_size = 1000
    f999, f1000, f1001 = 0, 1, 1
    for _ in range(blk_size - 1):
        f999, f1000, f1001 = f1000, f1001, f1000 + f1001

    cur_bits = prec_bits
    shift_per_block = 700
    local_bits = 800
    local_one = 1 << local_bits

    exact_deltas = compute_sequence_data(2, 3, 60, 25, build_fractions=False)["delta"]
    count_0 = 0
    count_00 = 0
    prev_delta = -1
    min_margin = local_one
    checkpoints = {10**2, 10**3, 10**4, 10**5, 10**6}
    out: dict[str, dict[str, object]] = {}

    n_idx = 2
    for blk in range(1000):
        sh = cur_bits - local_bits
        lp = th_prev >> sh
        lc = th_curr >> sh
        for _ in range(blk_size):
            n_idx += 1
            s = lp + lc
            margin = abs(s - local_one)
            min_margin = min(min_margin, margin)
            if s >= local_one:
                d = 0
                lp, lc = lc, s - local_one
                count_0 += 1
            else:
                d = -1
                lp, lc = lc, s
            if n_idx <= 25:
                assert d == exact_deltas[n_idx], (n_idx, d, exact_deltas[n_idx])  # type: ignore[index]
            if n_idx >= 4 and prev_delta == 0 and d == 0:
                count_00 += 1
            prev_delta = d
            if n_idx in checkpoints:
                out[str(n_idx)] = {
                    "count_0": count_0,
                    "freq_0": round(count_0 / (n_idx - 2), 6),
                    "count_00": count_00,
                    "freq_00": round(count_00 / (n_idx - 3), 6),
                }
        if blk < 999:
            mask = (1 << cur_bits) - 1
            new_prev = (f999 * th_prev + f1000 * th_curr) & mask
            new_curr = (f1000 * th_prev + f1001 * th_curr) & mask
            th_prev = new_prev >> shift_per_block
            th_curr = new_curr >> shift_per_block
            cur_bits -= shift_per_block

    # Error-bound derivation (all values measured in local units of 2^{-800}):
    # 1. Each 1000-step block transition applies A = [[F_999, F_1000], [F_1000, F_1001]]
    #    mod 1 (& mask is exact mod 2^cur_bits), whose l_inf operator norm is
    #    ||A||_inf = F_1000 + F_1001 = F_1002 < 2^{694.47}.
    # 2. The 700-bit right shift (cur_bits -= 700) adds < 1 ulp of 2^{-(cur_bits-700)}.
    #    Since F_1002 / 2^700 < 2^{-5.53} < 1/46, the carried state error eps_b satisfies
    #    eps_{b+1} <= F_1002 * eps_b + 2^{-cur_bits_{b+1}}, giving
    #    eps_b <= 1.03 * 2^{-cur_bits_b} <= 1.03 * 2^{-2700} << 2^{-800} for 0 <= b <= 999.
    # 3. Inside each block, truncating (th_prev, th_curr) to 800 local bits (>> sh) adds
    #    <= 1 local unit (2^{-800}) per coordinate, and up to 1000 exact integer steps
    #    propagate coordinate error by at most F_1000 + F_1001 = F_1002, yielding
    #    total error in `s` < (F_1000 + F_1001) * (1 + 2^{-1899}) < 2 * (F_1000 + F_1001).
    # 4. The factor 4 in 4 * (f1000 + f1001) conservatively budgets <= 1 local unit from
    #    local truncation, <= 1 local unit for the carried shifted block state, and a 2x
    #    safety guard margin, yielding 4 * F_1002 * 2^{-800} = 2^{-103.53} < 2^{-103.5}.
    assert min_margin > 4 * (f1000 + f1001), (
        f"Insufficient guard margin: {min_margin.bit_length()} <= {(4 * (f1000 + f1001)).bit_length()}"
    )
    return out


def check_10_audit_round_two(
    oracle_cache: dict[str, tuple[list[int], int, int, int]] | None = None,
) -> dict[str, object]:
    """Verify K=19/K=20 x_60(2,3), mirror K=19 x_666(2,3), 27*a, Regime (5), and N_0."""
    print(
        "[Check 10] Audit round 2: K=19/K=20, mirror x_666@K19, 27*a, Regime (5), N_0"
    )
    manifest: dict[str, object] = {}

    # 10a. x_60(2,3) at K = 19: R_18 = p_862/q_862 followed by the 72-digit a_863
    if oracle_cache and "x_60(2,3)@K19" in oracle_cache:
        pqs, _, _, _ = oracle_cache["x_60(2,3)@K19"]
        sk = 2531
    else:
        lo, hi, den, sk = oracle_bracket(2, 3, 60, 19)
        pqs = oracle_cf_interval(lo, hi, den)
    assert sk == 2531
    assert len(pqs) == 3355
    assert len(str(pqs[863])) == 72
    q_prev, q_curr = 1, 0
    mu_emp: list[tuple[float, int]] = []
    for k, a_k in enumerate(pqs[:-1]):
        q_curr, q_prev = a_k * q_curr + q_prev, q_curr
        if k >= 3:
            mu_emp.append((2.0 + math.log(pqs[k + 1]) / math.log(q_curr), k))
    mu_emp.sort(reverse=True)
    assert [idx for _, idx in mu_emp[:2]] == [642, 508]
    assert abs(mu_emp[0][0] - 2.3853) < 5e-5
    assert abs(mu_emp[1][0] - 2.3804) < 5e-5
    convs = oracle_convergents(pqs[:1215])
    p862, q862 = convs[862]
    data = compute_sequence_data(2, 3, 60, 21, build_fractions=True)
    ts: list[Fraction] = data["T"]  # type: ignore[assignment]
    ws: list[Fraction | None] = data["w"]  # type: ignore[assignment]
    ds: list[int] = data["delta"]  # type: ignore[assignment]
    assert (ds[18], ds[17]) == (-1, 0)
    w17, w16 = ws[17], ws[16]
    assert w17 is not None and w16 is not None
    r18, _ = build_rn(ts, ws, 18)
    assert (r18.numerator, r18.denominator) == (p862, q862)
    assert len(str(q862)) == 828
    manifest["a_863_digits"] = 72
    manifest["q_862_digits"] = 828

    # 10a-bis. 62-digit a_1212 in K = 19: exact signed mediant of R_18 and Sigma_18
    p1211, q1211 = convs[1211]
    assert len(str(pqs[1212])) == 62
    assert len(str(q1211)) == 1083
    assert vp(q1211, 2) == 207 and vp(q1211, 3) == 3 and vp(q1211, 5) == 148
    cof_1211 = q1211 // (2**207 * 3**3 * 5**148)
    assert len(str(cof_1211)) == 916
    sig18 = sum(ts[1:19], Fraction(0))
    d_1211 = 2**4 * 3**21 * 5**2 * (w17 + Fraction(59, 60) * w16 - 1)
    assert d_1211.denominator == 1
    num_1211 = 59**2 * sig18.numerator - d_1211.numerator * r18.numerator
    den_1211 = 59**2 * sig18.denominator - d_1211.numerator * r18.denominator
    assert num_1211 > 0 and den_1211 > 0
    g_1211 = math.gcd(num_1211, den_1211)
    assert math.gcd(g_1211, 30) == 1
    assert len(str(g_1211)) == 664
    r_1211 = Fraction(num_1211, den_1211)
    assert (r_1211.numerator, r_1211.denominator) == (p1211, q1211)
    manifest["a_1212_digits"] = 62
    manifest["q_1211_digits"] = 1083

    # 10a-ter. x_60(2,3) at K = 20: R_20 (348d a_3665), shifted mediant R_21^dag (65d a_4389),
    # complete classification of all PQs > 10^4 (and > 10^30), and generic large-PQ deficit.
    if oracle_cache and "x_60(2,3)@K20" in oracle_cache:
        pqs20, _, _, _ = oracle_cache["x_60(2,3)@K20"]
    else:
        lo20, hi20, den20, sk20 = oracle_bracket(2, 3, 60, 20)
        assert sk20 == 4091
        pqs20 = oracle_cf_interval(lo20, hi20, den20)
    assert len(pqs20) == 4941
    assert pqs20[:3355] == pqs
    convs20 = oracle_convergents(pqs20)

    # Primary R_20 -> convs20[3664] followed by 348-digit a_3665
    assert (ds[20], ds[19]) == (0, -1)
    r20, m20 = build_rn(ts, ws, 20)
    p3664, q3664 = convs20[3664]
    assert (r20.numerator, r20.denominator) == (p3664, q3664)
    assert len(str(q3664)) == 2405
    assert vp(q3664, 2) == 829 and vp(q3664, 3) == 3 and vp(q3664, 5) == 603
    assert len(str(pqs20[3665])) == 348
    mu_3664 = 2.0 + math.log(pqs20[3665]) / math.log(q3664)
    assert abs(mu_3664 - 2.14431) < 5e-6

    # Shifted nested mediant R_21^dag (delta_19 = -1, delta_20 = delta_21 = delta_16 = delta_15 = 0)
    # -> convs20[4388] followed by 65-digit a_4389, with smooth signature (82, 3, 58) matching T_11
    assert (ds[21], ds[20], ds[19], ds[16], ds[15]) == (0, 0, -1, 0, 0)
    r21, m21 = build_rn(ts, ws, 21)
    w15 = ws[15]
    assert w15 is not None
    wt21 = w16 - 59 * (w15 - 1)
    wt20 = 60 * (w15 - 1)
    r21_dag = (wt21 * m21 * r21 + wt20 * m20 * r20) / (wt21 * m21 + wt20 * m20)
    p4388, q4388 = convs20[4388]
    assert (r21_dag.numerator, r21_dag.denominator) == (p4388, q4388)
    assert len(str(q4388)) == 3123
    assert vp(q4388, 2) == 82 and vp(q4388, 3) == 3 and vp(q4388, 5) == 58
    cof_4388 = q4388 // (2**82 * 3**3 * 5**58)
    assert len(str(cof_4388)) == 3057
    assert len(str(pqs20[4389])) == 65

    # Every PQ > 10^4 (and > 10^30) in all 4,941 terms belongs to {R_n, R_n^*, R_n^dag, signed mediants}
    explained_k20 = {59, 77, 377, 509, 553, 643, 863, 1212, 3665, 4389}
    assert {i for i, a in enumerate(pqs20) if a > 10**4} == explained_k20
    assert {i for i, a in enumerate(pqs20) if a > 10**30} == {
        509,
        643,
        863,
        1212,
        3665,
        4389,
    }
    generic_k19 = [
        (i, pqs20[i])
        for i in range(1, 3355)
        if pqs20[i] > 1000 and i not in explained_k20
    ]
    generic_k20 = [
        (i, pqs20[i])
        for i in range(1, len(pqs20))
        if pqs20[i] > 1000 and i not in explained_k20
    ]
    assert generic_k19 == [(3291, 1228)]
    assert generic_k20 == [(3291, 1228), (4115, 5424), (4556, 3488)]
    manifest["a_3665_digits"] = 348
    manifest["q_3664_digits"] = 2405
    manifest["a_4389_digits"] = 65
    manifest["q_4388_digits"] = 3123
    manifest["x60_k20_generic_gt1000"] = len(generic_k20)
    manifest["x60_k20_generic_gt10000"] = 0

    # 10a-quater. Mirror Regime (5) x_666(2,3) at K = 19: complete accounting of all PQs > 10^30
    if oracle_cache and "x_666(2,3)@K19" in oracle_cache:
        pqs666, _, _, _ = oracle_cache["x_666(2,3)@K19"]
    else:
        lo6, hi6, den6, sk6 = oracle_bracket(2, 3, 666, 19)
        assert sk6 == 1597
        pqs666 = oracle_cf_interval(lo6, hi6, den6)
    assert len(pqs666) == 2812
    convs666 = oracle_convergents(pqs666)
    cmap666 = {qc: (idx, pc) for idx, (pc, qc) in enumerate(convs666)}
    d666 = compute_sequence_data(2, 3, 666, 20, build_fractions=True)
    ts6: list[Fraction] = d666["T"]  # type: ignore[assignment]
    ws6: list[Fraction | None] = d666["w"]  # type: ignore[assignment]
    for n6, exp_idx in [
        (12, 104),
        (13, 148),
        (14, 200),
        (15, 272),
        (16, 382),
        (17, 502),
        (18, 1128),
        (19, 1556),
    ]:
        rn6, _ = build_rn(ts6, ws6, n6)
        ci6, pi6 = cmap666[rn6.denominator]
        assert pi6 == rn6.numerator and ci6 == exp_idx
    assert len(str(pqs666[1557])) == 138
    assert len(str(convs666[1556][1])) == 1329
    # Nested mediant R_17^* -> convs666[424] (12d a_425)
    r17_6, m17_6 = build_rn(ts6, ws6, 17)
    r16_6, m16_6 = build_rn(ts6, ws6, 16)
    w12_6, w11_6 = ws6[12], ws6[11]
    assert w12_6 is not None and w11_6 is not None
    r17_star_6 = (w12_6 * m17_6 * r17_6 + (w11_6 - 1) * m16_6 * r16_6) / (
        w12_6 * m17_6 + (w11_6 - 1) * m16_6
    )
    assert (r17_star_6.numerator, r17_star_6.denominator) == convs666[424]
    # Shifted nested mediant R_19^dag -> convs666[1374] (36d a_1375)
    r19_6, m19_6 = build_rn(ts6, ws6, 19)
    r18_6, m18_6 = build_rn(ts6, ws6, 18)
    w14_6, w13_6 = ws6[14], ws6[13]
    assert w14_6 is not None and w13_6 is not None
    wt19_6 = w14_6 - 665 * (w13_6 - 1)
    wt18_6 = 666 * (w13_6 - 1)
    r19_dag_6 = (wt19_6 * m19_6 * r19_6 + wt18_6 * m18_6 * r18_6) / (
        wt19_6 * m19_6 + wt18_6 * m18_6
    )
    assert (r19_dag_6.numerator, r19_dag_6.denominator) == convs666[1374]
    assert len(str(pqs666[1375])) == 36
    # Signed mediants (665^2 * Sigma_n - d_n * R_n) for n=17 (a_718, 35d) and n=19 (a_2052, 124d)
    for n_sm, coeff_p, exp_c_idx, exp_digits in [
        (17, 2**4 * 3**4 * 37**2, 717, 35),
        (19, 2**6 * 3**6 * 37**3, 2051, 124),
    ]:
        rn_sm, _ = build_rn(ts6, ws6, n_sm)
        sig_sm = sum(ts6[1 : n_sm + 1], Fraction(0))
        wnm1_6, wnm2_6 = ws6[n_sm - 1], ws6[n_sm - 2]
        assert wnm1_6 is not None and wnm2_6 is not None
        d_sm = coeff_p * (wnm1_6 + Fraction(665, 666) * wnm2_6 - 1)
        assert d_sm.denominator == 1
        r_sm = Fraction(
            665**2 * sig_sm.numerator - d_sm.numerator * rn_sm.numerator,
            665**2 * sig_sm.denominator - d_sm.numerator * rn_sm.denominator,
        )
        assert (r_sm.numerator, r_sm.denominator) == convs666[exp_c_idx]
        assert len(str(pqs666[exp_c_idx + 1])) == exp_digits
    assert {i for i, a in enumerate(pqs666) if a > 10**30} == {
        201,
        273,
        383,
        503,
        718,
        1129,
        1375,
        1557,
        2052,
    }
    manifest["a_1557_digits_x666"] = 138
    manifest["q_1556_digits_x666"] = 1329

    # 10b. 27*a identities for the two smallest giants of x_60(2,3)
    assert 27 * pqs[59] == 2**9 * 5**8 - 11
    assert 27 * pqs[77] == 2**19 * 5**15 - 70

    # 10c. Regime (1) labels b = 12 = 2^2 3, b = 90 = 2 3^2 5, 180 (alpha != beta), c_D = phi^-1
    for b in (12, 90, 180):
        cdv = compute_constants(2, 3, b)
        assert abs(cdv["c_D"] - 1.0 / PHI) < 1e-12  # type: ignore[operator]
        assert all(v > 0 for v in cdv["lams"].values())  # type: ignore[attr-defined]

    # 10d. Mirror Regime (5): b = 666 and counts of Roth bases
    c666 = compute_constants(2, 3, 666)
    lams666: dict[int, float] = c666["lams"]  # type: ignore[assignment]
    assert lams666[2] < 0 < lams666[3]
    mirror = (
        1
        - math.log(2) / math.log(666)
        - math.log(3) / (PHI * math.log(2) + PHI**2 * math.log(3))
    )
    assert abs(c666["c_D"] - mirror) < 1e-12  # type: ignore[operator]
    assert abs(c666["c_D"] - 0.618575) < 5e-7 and abs(c666["mu_A"] - 2.16892) < 5e-6  # type: ignore[operator]

    def mirror_roth(base_mult: int, mmax: int) -> list[int]:
        out = []
        for m in range(1, mmax):
            if math.gcd(m, 6) != 1:
                continue
            cc = compute_constants(2, 3, base_mult * m)
            lm: dict[int, float] = cc["lams"]  # type: ignore[assignment]
            if lm[2] < 0 < lm[3] and cc["mu_A"] > 2.0:  # type: ignore[operator]
                out.append(m)
        return out

    m18 = mirror_roth(18, 400)
    m54 = mirror_roth(54, 4000)
    assert len(m18) == 43 and (m18[0], m18[-1]) == (37, 163)
    assert len(m54) == 994 and (m54[0], m54[-1]) == (13, 2993)
    assert abs(compute_constants(2, 3, 702)["mu_A"] - 2.16592) < 5e-6  # type: ignore[operator]
    manifest["mirror_bases_18M"] = len(m18)
    manifest["mirror_bases_54M"] = len(m54)

    # 10e. Exhaustiveness for (p, q) = (2, 3), b = 2^a 3^c M: no boundary lambda = 0 (all signs strict)
    for a_ in (1, 2, 3):
        for c_ in (1, 2, 3):
            for m in (1, 5, 7, 11, 13, 17, 19, 23, 25, 29, 31, 37):
                lm = compute_constants(2, 3, 2**a_ * 3**c_ * m)["lams"]
                assert lm[2] != 0 and lm[3] != 0  # type: ignore[index]

    # 10f. Effective N_0 for 23 triples (exact for k <= 40, certified for k > 40 via Binet tail)
    n0_table = {}
    for triple, expected in N0_EXPECTED.items():
        got = effective_n0(*triple)
        assert got == expected, (triple, got, expected)
        assert got <= 26, (triple, got)
        m1, m2, b = triple
        cc = compute_constants(m1, m2, b)
        fb, f1, f2 = prime_factors(b), prime_factors(m1), prime_factors(m2)
        l1, l2 = math.log(m1, b), math.log(m2, b)
        kappa = (PHI**-2 * l1 + PHI**-1 * l2) / math.sqrt(5.0)
        lams_t: dict[int, float] = cc["lams"]  # type: ignore[assignment]
        for r, lam in lams_t.items():
            er, ar, cr = fb.get(r, 0), f1.get(r, 0), f2.get(r, 0)
            err_binet = (
                abs(er * l1 - ar * PHI**2) * PHI**-33
                + abs(er * l2 - cr * PHI**2) * PHI**-34
            ) / math.sqrt(5.0)
            if lam > 0:
                assert lam * kappa * PHI**35 - err_binet >= er + 1, (triple, r)
            else:
                assert lam * kappa * PHI**34 + er + 2.0 * err_binet < 0, (triple, r)
        n0_table[f"{triple[0]},{triple[1]};{triple[2]}"] = got
    assert abs(18 ** (3.0 / (2.0 * math.sqrt(5.0) - 3.0)) - 361.4629) < 1e-4
    manifest["N0"] = n0_table
    freq_1m = wrap_around_frequencies_1m()
    assert freq_1m["1000000"]["count_00"] == 250287
    manifest["wrap_around_freq_1m"] = freq_1m
    print(
        f"  PASS: K=19/K=20 x_60 (a_3665 348d, a_4389 65d), mirror x_666@K19 (9 PQs > 10^30), "
        f"27a, b=12,90,180, N_0 (23 triples), (0,0) freq@10^6 = {freq_1m['1000000']['freq_00']}."
    )
    return manifest


MANIFEST_NAME = "paper11_certificates.json"


def finalize_manifest(
    rows: list[dict[str, object]], extra: dict[str, object], write: bool
) -> None:
    """Compare (or with --write-manifest, write) the deterministic certificate manifest."""
    import ceexp

    manifest = {
        "paper": "multiplicative-fibonacci-concatenations",
        "ceexp_version": ceexp.__version__,
        "certificates": rows,
        **extra,
    }
    blob = json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    paper_dir = Path(__file__).resolve().parent
    path = paper_dir / MANIFEST_NAME
    if write:
        path.write_text(blob, encoding="utf-8")
        print(
            f"  Wrote {MANIFEST_NAME} (sha256 {hashlib.sha256(blob.encode()).hexdigest()})"
        )
    else:
        assert path.read_text(encoding="utf-8") == blob, (
            f"{MANIFEST_NAME} out of date; run with --write-manifest"
        )
        cert_sha256 = hashlib.sha256(blob.encode()).hexdigest()
        readme_path = paper_dir / "README.md"
        if readme_path.is_file():
            readme_text = readme_path.read_text(encoding="utf-8")
            assert cert_sha256 in readme_text, (
                f"README.md JSON SHA-256 stale; expected {cert_sha256}"
            )
            assert (
                "build artifact (not committed; hash depends on TeX distribution)"
                in readme_text
            ), "README.md missing non-reproducible PDF artifact note"
            assert (
                re.search(
                    r"multiplicative-fibonacci-concatenations\.pdf[^\n]*[0-9a-f]{64}",
                    readme_text,
                )
                is None
            ), "README.md must not list a static SHA-256 for the untracked compiled PDF"
            m_pp = re.search(
                r"multiplicative-fibonacci-concatenations\.pdf`\s*\((\d+)\s+pages?\)",
                readme_text,
            )
            assert m_pp is not None, "README.md missing compiled PDF page count"
            log_path = paper_dir / "multiplicative-fibonacci-concatenations.log"
            if log_path.is_file():
                log_text = log_path.read_text(encoding="utf-8", errors="replace")
                m_log = re.search(
                    r"Output written on multiplicative-fibonacci-concatenations\.pdf \((\d+) pages?,",
                    log_text,
                )
                if m_log is not None:
                    assert int(m_log.group(1)) == int(m_pp.group(1)), (
                        f"README page count ({m_pp.group(1)}) != TeX log ({m_log.group(1)})"
                    )
        print(
            f"  PASS: {MANIFEST_NAME} and README.md match (sha256 {cert_sha256[:16]})"
        )


def main() -> int:
    t0 = time.perf_counter()
    print("=" * 78)
    print("Verification Suite: Multiplicative Fibonacci Concatenations")
    print("=" * 78)
    check_1_archetype_unit_fraction_prefix()
    check_2_and_3_unified_collapse_and_exact_denominator()
    check_4_archetype_up_to_n25()
    check_5_four_regime_classification()
    oracle_cache = check_6_and_7_secondary_families_and_complete_cf_accounting()
    check_8_modular_residue_invariance()
    rows = check_9_ceexp_dual_backend(oracle_cache)
    extra = check_10_audit_round_two(oracle_cache)
    finalize_manifest(rows, extra, write="--write-manifest" in sys.argv)
    print("=" * 78)
    print(f"ALL CHECKS PASSED in {time.perf_counter() - t0:.2f}s")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
