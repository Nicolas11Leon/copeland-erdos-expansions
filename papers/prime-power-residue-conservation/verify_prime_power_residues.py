#!/usr/bin/env python3
"""Independent pure-Python verification oracle for:
"Prime-Power Residue Invariance, Vandermonde Conservation Laws, and
One-Dimensional Matrix Fermat Quotients"

Zero external or repository dependencies (Python 3 standard library only).
Verifies every theorem, corollary, exact valuation formula, conservation law,
Wieferich 1-to-1 characterization, radical CRT criterion on powerful and
Achilles moduli, universal invariance sequence {n : lambda(n) | n(n-1)},
p^2 q vs p^2 q^2 CRT laws, GL_2(Z/p^2 Z) matrix Fermat-Lucas quotient
decomposition, and canonical table SHA-256 manifest in the manuscript.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import statistics
import time
from fractions import Fraction
from pathlib import Path
from typing import Any

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")

PAPER_DIR = Path(__file__).resolve().parent
MANIFEST_PATH = PAPER_DIR / "paper12_tables_manifest.json"
SEARCH_MANIFEST_PATH = PAPER_DIR / "paper12_search_manifest.json"
README_PATH = PAPER_DIR / "README.md"
TEX_PATH = PAPER_DIR / "prime-power-residue-conservation.tex"
STEPHENS_METHOD_DESC = (
    "Stephens (1970) finite-sample Kolmogorov modification: "
    "z = (sqrt(n) + 0.12 + 0.11 / sqrt(n)) * D_KS evaluated on the "
    "asymptotic series 2 * sum_{k=1}^{99} (-1)^{k-1} * exp(-2 * k^2 * z^2), "
    "clamped to [0, 1]."
)


# ---------------------------------------------------------------------------
# Elementary arithmetic utilities (pure stdlib)
# ---------------------------------------------------------------------------


def primes_up_to(limit: int) -> list[int]:
    """Return all primes <= limit via an exact sieve of Eratosthenes."""
    if limit < 2:
        return []
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, math.isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i : limit + 1 : i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i, flag in enumerate(sieve) if flag]


def v_p(x: int, p: int) -> int:
    """Exact p-adic valuation of a nonzero integer x."""
    assert x != 0
    x = abs(x)
    c = 0
    while x % p == 0:
        x //= p
        c += 1
    return c


def legendre(a: int, p: int) -> int:
    """Exact Legendre symbol (a/p) in {-1, 0, +1} for odd prime p."""
    a_mod = a % p
    if a_mod == 0:
        return 0
    t = pow(a_mod, (p - 1) // 2, p)
    return -1 if t == p - 1 else t


def factorize(n: int) -> dict[int, int]:
    """Trial-division prime factorization for positive integers."""
    factors: dict[int, int] = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            factors[d] = factors.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        factors[n] = factors.get(n, 0) + 1
    return factors


def carmichael_lambda(n: int) -> int:
    """Exact Carmichael function lambda(n) = exp((Z/nZ)^x) for n >= 1."""
    assert n >= 1
    lam = 1
    for p, e in factorize(n).items():
        lam_pe = 2 ** (e - 2) if (p == 2 and e >= 3) else (p - 1) * (p ** (e - 1))
        lam = math.lcm(lam, lam_pe)
    return lam


def ord_mod_p(b: int, p: int) -> int:
    """Exact multiplicative order of b modulo prime p (p nmid b)."""
    b_mod = b % p
    assert b_mod != 0
    if b_mod == 1:
        return 1
    d = p - 1
    for q in factorize(p - 1):
        while d % q == 0 and pow(b_mod, d // q, p) == 1:
            d //= q
    return d


def ord_mod_pe(b: int, p: int, e: int) -> int:
    """Exact multiplicative order of b modulo p^e (p nmid b)."""
    mod = p**e
    d = (p - 1) * (p ** (e - 1))
    b_mod = b % mod
    for q in factorize(d):
        while d % q == 0 and pow(b_mod, d // q, mod) == 1:
            d //= q
    return d


def ks_uniform_stats(vals: list[float]) -> tuple[int, float, float, float, float]:
    """Return (n, mean, variance, D_KS vs Uniform[0,1], Stephens 1970 p-value)."""
    n = len(vals)
    s = sorted(vals)
    mean = sum(s) / n
    var = sum((x - mean) ** 2 for x in s) / n
    d_ks = 0.0
    for i, x in enumerate(s, start=1):
        d1 = abs(i / n - x)
        d2 = abs(x - (i - 1) / n)
        d_ks = max(d_ks, d1, d2)
    z = (math.sqrt(n) + 0.12 + 0.11 / math.sqrt(n)) * d_ks
    series = sum(
        ((-1) ** (k - 1)) * math.exp(-2.0 * k * k * z * z) for k in range(1, 100)
    )
    pval = max(0.0, min(1.0, 2.0 * series))
    return n, mean, var, d_ks, pval


def mat2_mul(
    mat_a: tuple[int, int, int, int],
    mat_b: tuple[int, int, int, int],
    mod: int,
) -> tuple[int, int, int, int]:
    """Multiply two 2x2 matrices modulo mod."""
    return (
        (mat_a[0] * mat_b[0] + mat_a[1] * mat_b[2]) % mod,
        (mat_a[0] * mat_b[1] + mat_a[1] * mat_b[3]) % mod,
        (mat_a[2] * mat_b[0] + mat_a[3] * mat_b[2]) % mod,
        (mat_a[2] * mat_b[1] + mat_a[3] * mat_b[3]) % mod,
    )


def mat2_pow(
    mat: tuple[int, int, int, int],
    exp: int,
    mod: int,
) -> tuple[int, int, int, int]:
    """Binary exponentiation of a 2x2 matrix modulo mod."""
    res = (1 % mod, 0, 0, 1 % mod)
    base = (mat[0] % mod, mat[1] % mod, mat[2] % mod, mat[3] % mod)
    e = exp
    while e > 0:
        if e & 1:
            res = mat2_mul(res, base, mod)
        base = mat2_mul(base, base, mod)
        e >>= 1
    return res


def lucas_u_recurrence(p_param: int, q_param: int, n: int, mod: int) -> int:
    """Direct recurrence oracle for Lucas U_n(P, Q) mod mod."""
    if n == 0:
        return 0
    if n == 1:
        return 1 % mod
    u_prev, u_curr = 0, 1 % mod
    for _ in range(2, n + 1):
        u_prev, u_curr = u_curr, (p_param * u_curr - q_param * u_prev) % mod
    return u_curr


def lucas_uv_binary(p_param: int, q_param: int, n: int, mod: int) -> tuple[int, int]:
    """Fast O(log n) scalar Lucas doubling ladder for (U_n, V_n) mod mod."""
    if n == 0:
        return 0, 2 % mod
    inv2 = (mod + 1) // 2 if (mod & 1) else pow(2, -1, mod)
    disc = p_param * p_param - 4 * q_param
    u_k, v_k, q_k = 0, 2 % mod, 1 % mod
    for bit in bin(n)[2:]:
        # Doubling step: k -> 2k
        u_2k = (u_k * v_k) % mod
        v_2k = (v_k * v_k - 2 * q_k) % mod
        q_2k = (q_k * q_k) % mod
        u_k, v_k, q_k = u_2k, v_2k, q_2k
        if bit == "1":
            # Addition step: k -> k + 1 using U_1 = 1, V_1 = P
            u_next = ((p_param * u_k + v_k) * inv2) % mod
            v_next = ((disc * u_k + p_param * v_k) * inv2) % mod
            u_k, v_k = u_next, v_next
            q_k = (q_k * q_param) % mod
    return u_k, v_k


def canonical_sha256(obj: Any) -> str:
    """Return canonical compact JSON SHA-256 hex digest."""
    payload = json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


# ---------------------------------------------------------------------------
# Modular residue operators (exact Fraction definitions)
# ---------------------------------------------------------------------------


def n_std(b: int, n: int) -> Fraction:
    return Fraction(pow(b, n, n), n)


def n_inv(b: int, n: int) -> Fraction:
    return Fraction(pow(pow(b, -1, n), n, n), n)


def n_kth(b: int, k: int, n: int) -> Fraction:
    return Fraction(pow(b, n**k, n), n)


def n_half(b: int, n: int) -> Fraction:
    return Fraction(pow(b, n // 2, n), n)


# ---------------------------------------------------------------------------
# Section 2: Strengthened Prime-Power Invariance & Exact p-adic Valuation
# ---------------------------------------------------------------------------


def verify_section_2() -> None:
    print("=== Section 2: Strengthened Prime-Power Invariance & Exact Valuation ===")
    primes_500 = primes_up_to(500)
    bases = (2, 3, 5, 7, 10)
    total_coprime = 0
    total_divisible = 0

    # 2A. Exact congruence mod p^{r+1} and N_b^{[k]}(p^r) == N_b(p^r)
    for p in primes_500:
        for r in (1, 2, 3, 4, 5):
            pr = p**r
            pr1 = pr * p
            for b in bases:
                lhs_pr = pow(b, pr, pr)
                lhs_pr1 = pow(b, pr, pr1)
                for k in (1, 2, 3, 4, 5):
                    ek = pr**k
                    assert pow(b, ek, pr) == lhs_pr
                    assert pow(b, ek, pr1) == lhs_pr1
                    assert n_kth(b, k, pr) == n_std(b, pr)
                    if b % p == 0:
                        assert lhs_pr == 0 and lhs_pr1 == 0
                        total_divisible += 1
                    else:
                        total_coprime += 1

    # 2B. Sharp exact p-adic valuation v_p(b^{p^{kr}} - b^{p^r}) for primes <= 200
    primes_200 = primes_up_to(200)
    val_checks = 0
    test_bases = (2, 3, 5, 6, 7, 9, 10, 14, 15, 17)
    for p in primes_200:
        for b in test_bases:
            for r in (1, 2, 3):
                for k in (2, 3):
                    if b % p == 0:
                        expected_v = v_p(b, p) * (p**r)
                        if expected_v * math.log2(p) > 4000:
                            continue
                    elif p == 2:
                        expected_v = r + v_p(b * b - 1, 2) - 1
                    else:
                        probe_mod = p**6
                        diff_f = (pow(b, p - 1, probe_mod) - 1) % probe_mod
                        assert diff_f != 0
                        omega = v_p(diff_f, p)
                        expected_v = r + omega
                    mod_ok = p**expected_v
                    mod_fail = mod_ok * p
                    exp_kr = p ** (k * r)
                    exp_r = p**r
                    assert (
                        pow(b, exp_kr, mod_ok) - pow(b, exp_r, mod_ok)
                    ) % mod_ok == 0
                    assert (
                        pow(b, exp_kr, mod_fail) - pow(b, exp_r, mod_fail)
                    ) % mod_fail != 0
                    val_checks += 1

    # 2C. Exact valuation on Wieferich primes
    for b, wp in ((2, 1093), (2, 3511), (3, 11), (7, 5), (10, 3), (10, 487)):
        omega = v_p((pow(b, wp - 1, wp**5) - 1) % (wp**5), wp)
        assert omega == 2
        for r in (1, 2, 3):
            for k in (2, 3):
                v_exp = r + omega
                m_ok = wp**v_exp
                m_fail = m_ok * wp
                assert (pow(b, wp ** (k * r), m_ok) - pow(b, wp**r, m_ok)) % m_ok == 0
                assert (
                    pow(b, wp ** (k * r), m_fail) - pow(b, wp**r, m_fail)
                ) % m_fail != 0
                assert (pow(b, wp**r, wp**omega) - b) % (wp**omega) == 0
                assert (pow(b, wp**r, wp ** (omega + 1)) - b) % (wp ** (omega + 1)) != 0
                val_checks += 1

    # 2D. Proposition 2.4: Generalized Fermat quotients Q_j === q_p(b) (mod p)
    q_checks = 0
    for p in [q for q in primes_200 if q >= 3]:
        p2 = p * p
        for b in bases:
            if b % p == 0:
                continue
            qp = ((pow(b, p - 1, p2) - 1) // p) % p
            for r in (2, 3, 4):
                pr = p**r
                prod = b % pr
                for j in range(1, r):
                    pj = p**j
                    exp_j = (p ** (j - 1)) * (p - 1)
                    val_pj1 = pow(b, exp_j, pj * p)
                    assert (val_pj1 - 1) % pj == 0
                    qj = ((val_pj1 - 1) // pj) % p
                    assert qj == qp
                    prod = (prod * pow(b, exp_j, pr)) % pr
                assert prod == pow(b, pr, pr)
                q_checks += 1

    print(
        f"  PASS: {total_coprime} coprime + {total_divisible} divisible mod-p^(r+1) "
        f"checks, {val_checks} sharp p-adic valuation checks, "
        f"{q_checks} generalized Fermat/Euler-product checks."
    )


# ---------------------------------------------------------------------------
# Section 3: Half-Exponent Parity Dichotomy & Higher Digit Equidistribution
# ---------------------------------------------------------------------------


def verify_section_3() -> list[dict[str, Any]]:
    print("=== Section 3: Half-Exponent Parity Dichotomy & Distribution ===")
    odd_primes_2k = [p for p in primes_up_to(2_000) if p >= 3]
    bases = (2, 3, 5, 7, 10)
    assert len(odd_primes_2k) == 302
    expected_rows = {
        1: (
            302,
            "0.5147",
            "0.24452",
            "0.4712",
            "0.0000",
            1506,
            "0.5124",
            "0.24501",
            "0.4692",
            "0.0000",
        ),
        2: (
            302,
            "0.4840",
            "0.08246",
            "0.0386",
            "0.7514",
            1506,
            "0.4924",
            "0.08179",
            "0.0227",
            "0.4149",
        ),
        3: (
            302,
            "0.4814",
            "0.08424",
            "0.0587",
            "0.2421",
            1506,
            "0.4925",
            "0.08233",
            "0.0290",
            "0.1574",
        ),
        4: (
            302,
            "0.4982",
            "0.08049",
            "0.0397",
            "0.7193",
            1506,
            "0.4953",
            "0.08076",
            "0.0221",
            "0.4489",
        ),
    }
    table_rows: list[dict[str, Any]] = []

    for r in (1, 2, 3, 4):
        pooled: list[float] = []
        checks = 0
        n2 = 0
        m2 = v2 = d2 = pv2 = 0.0
        for b in bases:
            vals_b: list[float] = []
            for p in odd_primes_2k:
                if b % p == 0:
                    continue
                checks += 1
                pr = p**r
                p2 = p * p
                p3 = p2 * p
                leg = legendre(b, p)
                eps = 1 if (r % 2 == 0 or leg == 1) else -1
                res = pow(b, (pr - 1) // 2, pr)

                assert res % p == (1 if eps == 1 else p - 1)

                qp_p2 = (pow(b, p - 1, p3) - 1) // p
                if r >= 2:
                    inv2_2 = pow(2, -1, p2)
                    expected_p2 = (1 + inv2_2 * p * qp_p2) % p2
                    assert (eps * res) % p2 == expected_p2
                if r == 2:
                    d1 = (pow(2, -1, p) * (qp_p2 % p)) % p
                    assert res == 1 + d1 * p
                    assert n_half(b, p2) == Fraction(d1, p) + Fraction(1, p2)
                if r >= 3:
                    inv2_3 = pow(2, -1, p3)
                    inv8_3 = pow(8, -1, p3)
                    expected_p3 = (
                        1 + inv2_3 * (p + p2) * qp_p2 - inv8_3 * p2 * qp_p2 * qp_p2
                    ) % p3
                    assert (eps * res) % p3 == expected_p3

                val = res / pr
                vals_b.append(val)
                pooled.append(val)

            if b == 2:
                n2, m2, v2, d2, pv2 = ks_uniform_stats(vals_b)
        npool, mpool, vpool, dpool, pvpool = ks_uniform_stats(pooled)

        row_tuple = (
            n2,
            f"{m2:.4f}",
            f"{v2:.5f}",
            f"{d2:.4f}",
            f"{pv2:.4f}",
            npool,
            f"{mpool:.4f}",
            f"{vpool:.5f}",
            f"{dpool:.4f}",
            f"{pvpool:.4f}",
        )
        assert row_tuple == expected_rows[r], f"Mismatch at r={r}: {row_tuple}"
        table_rows.append(
            {
                "r": r,
                "b2": {
                    "n": n2,
                    "mean": f"{m2:.4f}",
                    "variance": f"{v2:.5f}",
                    "d_ks": f"{d2:.4f}",
                    "p_ks": f"{pv2:.4f}",
                },
                "pooled": {
                    "n": npool,
                    "mean": f"{mpool:.4f}",
                    "variance": f"{vpool:.5f}",
                    "d_ks": f"{dpool:.4f}",
                    "p_ks": f"{pvpool:.4f}",
                },
            }
        )
        print(
            f"  r={r}: {checks} exact mod-p/p^2/p^3 checks PASS | "
            f"b=2 (n={n2}): mean={m2:.4f}, var={v2:.5f}, D_KS={d2:.4f}, p={pv2:.4f} | "
            f"pooled (n={npool}): mean={mpool:.4f}, var={vpool:.5f}, "
            f"D_KS={dpool:.4f}, p={pvpool:.4f}"
        )
    return table_rows


# ---------------------------------------------------------------------------
# Section 4: Universal Vandermonde Conservation Theorem & Wieferich Primes
# ---------------------------------------------------------------------------


def verify_section_4() -> list[dict[str, Any]]:
    print("=== Section 4: Vandermonde Conservation Theorem & Wieferich ===")
    odd_primes_2k = [p for p in primes_up_to(2_000) if p >= 3]
    bases = (2, 3, 5, 7, 10)
    law_checks = 0
    b2_branch_lower = 0
    b2_branch_upper = 0

    for p in odd_primes_2k:
        p2 = p * p
        p3 = p2 * p
        p4 = p3 * p
        p5 = p4 * p
        inv2_4 = pow(2, -1, p4)
        inv4_3 = pow(4, -1, p3)
        inv8_5 = pow(8, -1, p5)
        inv16_5 = pow(16, -1, p5)

        for b in bases:
            if b % p == 0:
                continue
            qp = (pow(b, p - 1, p5) - 1) // p
            leg = legendre(b, p)

            if b == 2:
                r_inv = pow(pow(2, -1, p2), p2, p2)
                r_half = pow(2, (p2 - 1) // 2, p2)
                u = (pow(2, -1, p) * (qp % p)) % p
                s_val = Fraction(r_inv + r_half, p2)
                if u <= (p - 1) // 2:
                    assert s_val == Fraction(p2 + 3, 2 * p2)
                    b2_branch_lower += 1
                else:
                    assert s_val == Fraction(3 * p2 + 3, 2 * p2)
                    b2_branch_upper += 1

            for r in (1, 2, 3, 4):
                sr = (p**r - 1) // (p - 1)
                eps = 1 if (r % 2 == 0 or leg == 1) else -1
                x1 = pow(b, p**r - 1, p5)
                xm1 = pow(x1, -1, p5)
                xh = (eps * pow(b, (p**r - 1) // 2, p5)) % p5
                xmh = pow(xh, -1, p5)
                x2 = (x1 * x1) % p5

                # m=2 (alpha = -1, 1/2): c = (1, 2), C = 3, err = +(3/4) Sr^2 p^2 q^2
                assert (xm1 + 2 * xh) % p2 == 3 % p2
                assert (xm1 + 2 * xh) % p3 == (
                    3 + 3 * inv4_3 * sr * sr * p2 * qp * qp
                ) % p3

                # m=2 symmetric trace (alpha = -1, 1): c = (1, 1), C = 2
                assert (x1 + xm1) % p3 == (2 + sr * sr * p2 * qp * qp) % p3

                # m=3 (alpha = -1, 1, 1/2): c = (1, -3, 8), C = 6
                assert (xm1 - 3 * x1 + 8 * xh) % p3 == 6 % p3
                assert (xm1 - 3 * x1 + 8 * xh) % p4 == (
                    6 - inv2_4 * (sr**3) * p3 * (qp**3)
                ) % p4

                # m=4 symmetric (alpha = -1, 1, 1/2, -1/2): c = (-1, -1, 4, 4), C = 6
                assert (4 * (xh + xmh) - (x1 + xm1)) % p4 == 6 % p4
                assert (4 * (xh + xmh) - (x1 + xm1)) % p5 == (
                    6 - inv16_5 * (sr**4) * p4 * (qp**4)
                ) % p5

                # m=4 positive-power (alpha = -1, 1, 1/2, 2): c = (1, -9, 16, 1), C = 9
                assert (xm1 - 9 * x1 + 16 * xh + x2) % p4 == 9 % p4
                assert (xm1 - 9 * x1 + 16 * xh + x2) % p5 == (
                    9 + 3 * inv8_5 * (sr**4) * p4 * (qp**4)
                ) % p5

                if r >= 2:
                    pr = p**r
                    r_std = pow(b, pr, pr)
                    r_inv = pow(pow(b, -1, pr), pr, pr)
                    r_half = pow(b, (pr - 1) // 2, pr)
                    assert (b * r_inv + 2 * eps * r_half) % p2 == 3 % p2
                    if r >= 3:
                        b_inv_pr = pow(b, -1, pr)
                        assert (
                            b * r_inv - 3 * b_inv_pr * r_std + 8 * eps * r_half
                        ) % p3 == 6 % p3
                law_checks += 1

    assert b2_branch_lower == 155 and b2_branch_upper == 147

    primes_25k = primes_up_to(25_000)
    expected_wieferich = {
        2: [1093, 3511],
        3: [11],
        5: [2, 20771],
        7: [5],
        10: [3, 487],
    }
    expected_scanned = {2: 2761, 3: 2761, 5: 2761, 7: 2761, 10: 2760}
    wieferich_rows: list[dict[str, Any]] = []

    for b in bases:
        hits_q0: list[int] = []
        hits_std: list[int] = []
        hits_inv: list[int] = []
        hits_k2: list[int] = []
        hits_half_odd: list[int] = []
        hits_super_r3: list[int] = []
        coprime_cnt = 0

        for p in primes_25k:
            if b % p == 0:
                continue
            coprime_cnt += 1
            p2 = p * p
            p3 = p2 * p
            if pow(b, p - 1, p2) == 1:
                hits_q0.append(p)
            if n_std(b, p2) == Fraction(b % p2, p2):
                hits_std.append(p)
            if n_inv(b, p2) == Fraction(pow(b, -1, p2), p2):
                hits_inv.append(p)
            if n_kth(b, 2, p2) == Fraction(b % p2, p2):
                hits_k2.append(p)
            if p >= 3 and n_half(b, p2) == Fraction(1, p2):
                hits_half_odd.append(p)
            if pow(b, p3, p3) == b % p3:
                hits_super_r3.append(p)

        exp = expected_wieferich[b]
        assert coprime_cnt == expected_scanned[b]
        assert hits_q0 == exp
        assert hits_std == exp
        assert hits_inv == exp
        assert hits_k2 == exp
        assert hits_half_odd == [p for p in exp if p >= 3]
        assert hits_super_r3 == []

        amp_info: list[tuple[int, int, int, int, int]] = []
        omegas: list[int] = []
        for wp in exp:
            if wp == 2:
                omegas.append(2)
                continue
            p9 = wp**9
            om = v_p((pow(b, wp - 1, p9) - 1) % p9, wp)
            assert om == 2
            omegas.append(om)
            r = 2
            x1 = pow(b, wp**r - 1, p9)
            xm1 = pow(x1, -1, p9)
            xh = pow(b, (wp**r - 1) // 2, p9)
            xmh = pow(xh, -1, p9)
            v2 = v_p((xm1 + 2 * xh - 3) % p9, wp)
            v3 = v_p((xm1 - 3 * x1 + 8 * xh - 6) % p9, wp)
            v4 = v_p((4 * (xh + xmh) - (x1 + xm1) - 6) % p9, wp)
            if wp >= 5:
                assert v2 == 2 * om
            else:
                assert v2 == 2 * om + 1
            assert v3 == 3 * om
            assert v4 == 4 * om
            amp_info.append((wp, om, v2, v3, v4))

        wieferich_rows.append(
            {
                "base": b,
                "primes_scanned": coprime_cnt,
                "wieferich_r2": exp,
                "order3_r3": [],
                "omegas": omegas,
                "residual_valuations": [
                    {"prime": wp, "v_m2": v2, "v_m3": v3, "v_m4": v4}
                    for wp, _om, v2, v3, v4 in amp_info
                ],
            }
        )
        print(
            f"  b={b:2d}: scanned {coprime_cnt} primes <= 25,000, Wieferich={exp}, "
            f"super(r=3)=[], amplifications={amp_info}"
        )

    print(
        f"  PASS: {law_checks} Vandermonde m=2,3,4 conservation/error checks; "
        f"b=2 real two-branch split lower={b2_branch_lower}, upper={b2_branch_upper} "
        f"(total={b2_branch_lower + b2_branch_upper})."
    )
    return wieferich_rows


# ---------------------------------------------------------------------------
# Section 5: Radical CRT Criterion (Powerful & Achilles) & p^2 q vs p^2 q^2
# ---------------------------------------------------------------------------


def gen_powerful(count: int, initial_limit: int = 1_200_000) -> list[int]:
    limit = initial_limit
    while True:
        b_lim = round(limit ** (1.0 / 3.0)) + 3
        is_sqf = [True] * (b_lim + 1)
        is_sqf[0] = False
        for p in range(2, math.isqrt(b_lim) + 1):
            p2 = p * p
            for m in range(p2, b_lim + 1, p2):
                is_sqf[m] = False
        vals: set[int] = set()
        for b in range(1, b_lim + 1):
            if not is_sqf[b]:
                continue
            b3 = b * b * b
            if b3 > limit:
                break
            a_max = math.isqrt(limit // b3)
            for a in range(1, a_max + 1):
                v = a * a * b3
                if v >= 4:
                    vals.add(v)
        ordered = sorted(vals)
        if len(ordered) >= count:
            return ordered[:count]
        limit *= 2


def is_perfect_power(n: int) -> bool:
    fac = factorize(n)
    g = 0
    for e in fac.values():
        g = math.gcd(g, e)
    return g > 1


def is_prime_trial(x: int) -> bool:
    if x < 2:
        return False
    if x % 2 == 0:
        return x == 2
    d = 3
    while d * d <= x:
        if x % d == 0:
            return False
        d += 2
    return True


def verify_universal_lambda_sequence() -> list[int]:
    """Verify {n >= 2 : lambda(n) | n(n-1)} and separate its disjoint classes."""
    bases = (2, 3, 5, 7, 10)
    prime_powers: list[int] = []
    carmichael: list[int] = []
    composite_non_pp_non_carmichael: list[int] = []
    for n in range(2, 501):
        lam = carmichael_lambda(n)
        univ_cond = (n * (n - 1)) % lam == 0
        for b in bases:
            if univ_cond:
                assert pow(b, n * n, n) == pow(b, n, n)
        if n <= 120:
            all_units_hold = all(
                pow(a, n * n, n) == pow(a, n, n)
                for a in range(1, n)
                if math.gcd(a, n) == 1
            )
            assert univ_cond == all_units_hold

        fac = factorize(n)
        is_prime_power = len(fac) == 1
        is_prime = is_prime_power and next(iter(fac.values())) == 1
        is_squarefree = all(e == 1 for e in fac.values())
        is_carmichael = (not is_prime) and is_squarefree and ((n - 1) % lam == 0)
        if is_prime_power:
            assert univ_cond
            prime_powers.append(n)
        elif is_carmichael:
            assert univ_cond
            carmichael.append(n)
        elif univ_cond:
            composite_non_pp_non_carmichael.append(n)

    assert carmichael == []
    expected_le_100 = [
        6,
        12,
        18,
        20,
        21,
        24,
        28,
        36,
        40,
        42,
        45,
        48,
        52,
        54,
        60,
        63,
        66,
        72,
        80,
        84,
        96,
        100,
    ]
    assert [x for x in composite_non_pp_non_carmichael if x <= 100] == expected_le_100
    for a in range(1, 8):
        assert 3 * (2**a) in composite_non_pp_non_carmichael

    readme_path = Path(__file__).resolve().with_name("README.md")
    readme_lines = readme_path.read_text(encoding="utf-8").splitlines()
    readme_line = readme_lines[11]
    m_readme = re.search(r"infinite class \(`([^`]+),\s*\.\.\.`\)", readme_line)
    assert m_readme is not None, (
        f"Could not parse class (iv) from README.md:12: {readme_line}"
    )
    readme_terms = [int(x.strip()) for x in m_readme.group(1).split(",")]
    assert composite_non_pp_non_carmichael[: len(readme_terms)] == readme_terms, (
        f"README.md:12 class (iv) mismatch: {readme_terms} vs "
        f"{composite_non_pp_non_carmichael[: len(readme_terms)]}"
    )

    tex_path = (
        Path(__file__).resolve().with_name("prime-power-residue-conservation.tex")
    )
    tex_text = tex_path.read_text(encoding="utf-8")
    m_tex = re.search(
        r"whose terms up to \$100\$ are\s*\\\[\s*([0-9,\\ \n]+)\s*\\\]",
        tex_text,
    )
    assert m_tex is not None, "Could not parse class (iv) terms <= 100 from .tex"
    tex_terms = [int(x) for x in re.findall(r"\d+", m_tex.group(1))]
    assert expected_le_100 == tex_terms, (
        f".tex class (iv) <= 100 mismatch: {tex_terms} vs {expected_le_100}"
    )

    print(
        f"  PASS: Universal sequence {{n : lambda(n) | n(n-1)}} verified up to n=500 "
        f"(prime_powers={len(prime_powers)}, carmichael={len(carmichael)}, "
        f"composite_other={len(composite_non_pp_non_carmichael)}); "
        f"first 15 non-pp non-Carmichael terms = {composite_non_pp_non_carmichael[:15]} "
        f"(synced with README.md:12 and .tex)"
    )
    return composite_non_pp_non_carmichael[:15]


def _count_class_iv(
    limit: int, ordered_checkpoints: list[int]
) -> dict[int, tuple[int, int, int]]:
    """Count class (iv) moduli, A124240 overlap, and mixed terms up to limit."""
    spf = list(range(limit + 1))
    for i in range(2, math.isqrt(limit) + 1):
        if spf[i] == i:
            spf[i * i :: i] = [i] * ((limit - i * i) // i + 1)

    cnt_iv = 0
    cnt_a124240_iv = 0
    cnt_mixed_iv = 0
    checkpoints = set(ordered_checkpoints)
    recorded: dict[int, tuple[int, int, int]] = {}

    for n in range(2, limit + 1):
        x = n
        p1 = spf[x]
        while x % p1 == 0:
            x //= p1
        if x > 1:
            nn1 = n * (n - 1)
            if nn1 % (p1 - 1) == 0:
                ok = True
                sqfree = n % (p1 * p1) != 0
                carm = sqfree and ((n - 1) % (p1 - 1) == 0)
                div_n = n % (p1 - 1) == 0
                while x > 1:
                    p = spf[x]
                    x //= p
                    if x % p == 0:
                        sqfree = False
                        carm = False
                        while x % p == 0:
                            x //= p
                    if nn1 % (p - 1) != 0:
                        ok = False
                        break
                    if carm and (n - 1) % (p - 1) != 0:
                        carm = False
                    if div_n and n % (p - 1) != 0:
                        div_n = False
                if ok and not carm:
                    cnt_iv += 1
                    if div_n:
                        cnt_a124240_iv += 1
                    else:
                        cnt_mixed_iv += 1
        if n in checkpoints:
            recorded[n] = (cnt_iv, cnt_a124240_iv, cnt_mixed_iv)

    return recorded


def verify_class_iv_counting_1e6() -> dict[str, Any]:
    """Count class (iv) moduli, A124240 overlap, and mixed terms up to 10^6."""
    limit = 1_000_000
    ordered_checkpoints = [
        100,
        200,
        500,
        1_000,
        2_000,
        5_000,
        10_000,
        20_000,
        50_000,
        100_000,
        150_000,
        200_000,
        250_000,
        300_000,
        400_000,
        500_000,
        600_000,
        750_000,
        800_000,
        1_000_000,
    ]
    recorded = _count_class_iv(limit, ordered_checkpoints)

    assert recorded[100] == (22, 16, 6)
    assert recorded[1_000] == (139, 78, 61)
    assert recorded[10_000] == (663, 316, 347)
    assert recorded[50_000] == (1789, 795, 994)
    assert recorded[100_000] == (2730, 1173, 1557)
    assert recorded[250_000] == (4699, 1971, 2728)
    assert recorded[500_000] == (7081, 2902, 4179)
    assert recorded[750_000] == (9002, 3637, 5365)
    assert recorded[1_000_000] == (10652, 4272, 6380)

    points = [
        {
            "x": cp,
            "c_iv": recorded[cp][0],
            "c_a124240": recorded[cp][1],
            "c_mix": recorded[cp][2],
        }
        for cp in ordered_checkpoints
    ]
    decade_slopes = {
        "1e2_to_1e3": round(math.log10(recorded[1_000][0] / recorded[100][0]), 6),
        "1e3_to_1e4": round(math.log10(recorded[10_000][0] / recorded[1_000][0]), 6),
        "1e4_to_1e5": round(math.log10(recorded[100_000][0] / recorded[10_000][0]), 6),
        "1e5_to_1e6": round(
            math.log10(recorded[1_000_000][0] / recorded[100_000][0]), 6
        ),
    }

    tex_text = TEX_PATH.read_text(encoding="utf-8")
    fig_match = re.search(
        r"\\begin\{loglogaxis\}(.*?)\\label\{fig:class-iv-count\}",
        tex_text,
        flags=re.DOTALL,
    )
    assert fig_match is not None, "Could not locate fig:class-iv-count loglogaxis block"
    fig_block = fig_match.group(1)
    coord_blocks = re.findall(
        r"coordinates\s*\{\s*(.*?)\s*\};", fig_block, flags=re.DOTALL
    )
    assert len(coord_blocks) == 3, (
        f"Expected 3 coordinate series in fig:class-iv-count, got {len(coord_blocks)}"
    )
    tex_civ = [
        (int(x), int(y)) for x, y in re.findall(r"\((\d+),\s*(\d+)\)", coord_blocks[0])
    ]
    tex_cmix = [
        (int(x), int(y)) for x, y in re.findall(r"\((\d+),\s*(\d+)\)", coord_blocks[1])
    ]
    tex_ca124 = [
        (int(x), int(y)) for x, y in re.findall(r"\((\d+),\s*(\d+)\)", coord_blocks[2])
    ]
    assert tex_civ == [(p["x"], p["c_iv"]) for p in points], (
        "fig:class-iv-count C_iv coordinates out of sync with verifier!"
    )
    assert tex_cmix == [(p["x"], p["c_mix"]) for p in points], (
        "fig:class-iv-count C_mix coordinates out of sync with verifier!"
    )
    assert tex_ca124 == [(p["x"], p["c_a124240"]) for p in points], (
        "fig:class-iv-count C_A124240 coordinates out of sync with verifier!"
    )

    cnt_iv, cnt_a124240_iv, cnt_mixed_iv = recorded[limit]
    print(
        "  PASS: Class (iv) counting up to 10^6 verified: "
        f"C_iv(10^6)={cnt_iv} (A124240={cnt_a124240_iv}, mixed={cnt_mixed_iv}); "
        "synced with fig:class-iv-count"
    )
    return {
        "limit": limit,
        "points": points,
        "decade_log_slopes": decade_slopes,
    }


def verify_class_iv_counting_1e7() -> None:
    """Optional extended count of class (iv) moduli up to 10^7."""
    limit = 10_000_000
    checkpoints = [1_000_000, 2_500_000, 5_000_000, 7_500_000, 10_000_000]
    recorded = _count_class_iv(limit, checkpoints)
    assert recorded[1_000_000] == (10652, 4272, 6380)
    assert recorded[10_000_000] == (40572, 15273, 25299)
    slope_1e6_1e7 = math.log10(recorded[10_000_000][0] / recorded[1_000_000][0])
    cnt_iv, cnt_a124240, cnt_mix = recorded[10_000_000]
    print(
        f"  EXTENDED: C_iv(10^7)={cnt_iv} (A124240={cnt_a124240}, mixed={cnt_mix}), "
        f"decade slope [10^6, 10^7]={slope_1e6_1e7:.6f}"
    )


def verify_section_5(
    run_extended: bool = False,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[int], dict[str, Any]]:
    print("=== Section 5: Radical CRT Criterion & p^2 q vs p^2 q^2 Collapse ===")
    bases = (2, 3, 5, 7, 10)

    crt_checks = 0
    for n in range(2, 2_001):
        fac = factorize(n)
        for b in bases:
            for k in (2, 3):
                lhs = pow(b, n**k, n) == pow(b, n, n)
                rhs_pe = all(
                    (n * (n ** (k - 1) - 1)) % ord_mod_pe(b, p, e) == 0
                    for p, e in fac.items()
                    if b % p != 0
                )
                rhs_rad = all(
                    (n * (n ** (k - 1) - 1)) % ord_mod_p(b, p) == 0
                    for p in fac
                    if b % p != 0
                )
                assert lhs == rhs_pe == rhs_rad
                crt_checks += 1

    univ_seq_15 = verify_universal_lambda_sequence()
    class_iv_summary = verify_class_iv_counting_1e6()
    if run_extended:
        verify_class_iv_counting_1e7()
    else:
        print(
            "  NOTE: Class (iv) 10^7 extended count skipped "
            "(pass --extended to run)."
        )

    powerful = gen_powerful(2_000, 1_200_000)
    powerful_big = gen_powerful(5_000, 6_000_000)
    achilles = [x for x in powerful_big if not is_perfect_power(x)][:2_000]
    assert powerful[:9] == [4, 8, 9, 16, 25, 27, 32, 36, 49]
    assert powerful[-1] == 974_700
    assert achilles[:7] == [72, 108, 200, 288, 392, 432, 500]
    assert achilles[-1] == 4_255_443

    prime_powers_in_powerful = [n for n in powerful if len(factorize(n)) == 1]
    composite_powerful = [n for n in powerful if len(factorize(n)) >= 2]
    assert len(prime_powers_in_powerful) == 234
    assert len(composite_powerful) == 1_766

    for a in range(1, 5):
        for c in range(1, 4):
            if math.gcd(2 * a + 1, 2 * c) == 1:
                n = (2 ** (2 * a + 1)) * (7 ** (2 * c))
                assert not is_perfect_power(n)
                for b in (2, 3, 5, 10):
                    assert pow(b, n * n, n) != pow(b, n, n)

    expected_powerful = {
        2: (1024, "51.20%", 790, "44.73%", 755, "37.75%", 392, 392),
        3: (1014, "50.70%", 780, "44.17%", 755, "37.75%", 392, 392),
        5: (1066, "53.30%", 832, "47.11%", 842, "42.10%", 392, 392),
        7: (1071, "53.55%", 837, "47.40%", 819, "40.95%", 484, 675),
        10: (1148, "57.40%", 914, "51.76%", 924, "46.20%", 392, 392),
    }
    powerful_rows: list[dict[str, Any]] = []

    for b in bases:
        assert all(pow(b, n * n, n) == pow(b, n, n) for n in prime_powers_in_powerful)
        pow_hits = sum(1 for n in powerful if pow(b, n * n, n) == pow(b, n, n))
        comp_hits = sum(
            1 for n in composite_powerful if pow(b, n * n, n) == pow(b, n, n)
        )
        ach_hits = sum(1 for n in achilles if pow(b, n * n, n) == pow(b, n, n))
        for n in achilles[:400]:
            fac = factorize(n)
            lhs = pow(b, n * n, n) == pow(b, n, n)
            rhs = all((n * (n - 1)) % ord_mod_p(b, p) == 0 for p in fac if b % p != 0)
            assert lhs == rhs
        min_pow_fail = next(n for n in powerful if pow(b, n * n, n) != pow(b, n, n))
        min_ach_fail = next(n for n in achilles if pow(b, n * n, n) != pow(b, n, n))

        pow_pct = f"{100 * pow_hits / 2000:.2f}%"
        comp_pct = f"{100 * comp_hits / 1766:.2f}%"
        ach_pct = f"{100 * ach_hits / 2000:.2f}%"
        row_tuple = (
            pow_hits,
            pow_pct,
            comp_hits,
            comp_pct,
            ach_hits,
            ach_pct,
            min_pow_fail,
            min_ach_fail,
        )
        assert row_tuple == expected_powerful[b], f"Mismatch b={b}: {row_tuple}"
        powerful_rows.append(
            {
                "base": b,
                "powerful_hits": pow_hits,
                "powerful_pct": pow_pct,
                "comp_powerful_hits": comp_hits,
                "comp_powerful_pct": comp_pct,
                "achilles_hits": ach_hits,
                "achilles_pct": ach_pct,
                "min_powerful_fail": min_pow_fail,
                "min_achilles_fail": min_ach_fail,
            }
        )
        print(
            f"  b={b:2d}: powerful={pow_hits}/2000 ({pow_pct}), "
            f"comp_pow={comp_hits}/1766 ({comp_pct}), "
            f"achilles={ach_hits}/2000 ({ach_pct}), "
            f"min_pow_fail={min_pow_fail}, min_ach_fail={min_ach_fail}"
        )

    primes_3k = primes_up_to(3_000)
    large_qs_p5: list[int] = []
    cand = (2**25) + 1
    while len(large_qs_p5) < 100:
        if is_prime_trial(cand):
            large_qs_p5.append(cand)
        cand += 2

    p2q_collapse_checks = 0
    p2q_band_checks = 0
    p2q2_exact_checks = 0
    expected_p2q = {
        (2, 3): (405, "0.02706", "0.8549", "0.4933", "0.08280", "0.0270", "0.9252"),
        (2, 5): (384, "0.16073", "0.5777", "0.4928", "0.08043", "0.0433", "0.4594"),
        (3, 2): (405, "0.07602", "0.7299", "0.4944", "0.08639", "0.0352", "0.6899"),
        (5, 2): (100, "0.29720", "0.4700", "0.5288", "0.08711", "0.0830", "0.4789"),
    }
    p2q_rows: list[dict[str, Any]] = []

    for p, b, q_list, min_q_stat in (
        (2, 3, primes_3k, 100),
        (2, 5, primes_3k, 200),
        (3, 2, primes_3k, 100),
        (5, 2, large_qs_p5, 2**25),
    ):
        p2 = p * p
        dp = ord_mod_p(b, p)
        bp2 = b**p2
        vals_p2q: list[float] = []
        vals_p2q2: list[float] = []
        for q in q_list:
            if q == p or b % q == 0:
                continue
            m1 = p2 * q
            r1 = pow(b, m1, m1)
            if (q - 1) % dp == 0:
                assert r1 == bp2 % m1
                if m1 > bp2:
                    assert r1 == bp2
                    p2q_collapse_checks += 1
            elif q > bp2:
                rp = pow(b, m1, p2)
                c = ((rp - bp2) * pow(q, -1, p2)) % p2
                assert c % p != 0
                assert r1 == bp2 + c * q
                p2q_band_checks += 1

            if p2 * q > bp2 and (q * q - 1) % dp == 0:
                m2 = p2 * q * q
                r2 = pow(b, m2, m2)
                qq = ((pow(b, q - 1, q * q) - 1) // q) % q
                yq = (bp2 * qq) % q
                assert r2 == bp2 + p2 * q * yq
                p2q2_exact_checks += 1
                assert (r2 == bp2) == (qq == 0)
                if q > min_q_stat:
                    vals_p2q.append(r1 / m1)
                    vals_p2q2.append(r2 / m2)

        n1, mu1, _v1, d1, _pv1 = ks_uniform_stats(vals_p2q)
        n2, mu2, v2, d2, pv2 = ks_uniform_stats(vals_p2q2)
        assert n1 == n2
        row_tuple = (
            n1,
            f"{mu1:.5f}",
            f"{d1:.4f}",
            f"{mu2:.4f}",
            f"{v2:.5f}",
            f"{d2:.4f}",
            f"{pv2:.4f}",
        )
        assert row_tuple == expected_p2q[(p, b)], f"Mismatch ({p},{b}): {row_tuple}"
        p2q_rows.append(
            {
                "p": p,
                "b": b,
                "n": n1,
                "p2q": {"mean": f"{mu1:.5f}", "d_ks": f"{d1:.4f}"},
                "p2q2": {
                    "mean": f"{mu2:.4f}",
                    "variance": f"{v2:.5f}",
                    "d_ks": f"{d2:.4f}",
                    "p_ks": f"{pv2:.4f}",
                },
            }
        )
        print(
            f"  (p={p}, b={b}, n={n1}): "
            f"p^2 q mean={mu1:.5f}, D_KS={d1:.4f} | "
            f"p^2 q^2 mean={mu2:.4f}, var={v2:.5f}, D_KS={d2:.4f}, p={pv2:.4f}"
        )

    print(
        f"  PASS: {crt_checks} radical-CRT checks, {p2q_collapse_checks} exact p^2 q "
        f"collapse checks, {p2q_band_checks} rational-band checks, "
        f"{p2q2_exact_checks} exact p^2 q^2 Fermat-quotient checks."
    )
    return powerful_rows, p2q_rows, univ_seq_15, class_iv_summary


# ---------------------------------------------------------------------------
# Section 6: Matrix Fermat-Lucas Quotients in GL_2(Z/p^2 Z) & Wall-Sun-Sun
# ---------------------------------------------------------------------------


def verify_m32_p83_index() -> None:
    """Verify M_{3,-2} at p=83: split regime (17/83)=+1, 83^2 | U_82, 83 nmid U_84."""
    assert legendre(17, 83) == 1
    m32 = (3, 2, 1, 0)
    mod_83_sq = 83 * 83
    assert lucas_u_recurrence(3, -2, 82, mod_83_sq) == 0
    assert mat2_pow(m32, 82, mod_83_sq)[2] == 0
    assert lucas_u_recurrence(3, -2, 84, 83) != 0
    assert mat2_pow(m32, 84, 83)[2] != 0
    print(
        "  PASS: M_{3,-2} at p=83 verified: (17/83)=+1 (split), "
        "83^2 | U_82(3,-2), 83 nmid U_84(3,-2)."
    )


def benchmark_lucas_vs_mat2(run_timing: bool = False) -> None:
    """Verify Lucas-vs-mat2 parity on [10^6, 10^7] primes and optionally benchmark timing."""
    bench_primes = [
        1_000_003,
        1_000_033,
        1_000_037,
        1_000_039,
        1_000_081,
        1_000_099,
        1_000_117,
        1_000_121,
        1_000_133,
        1_000_151,
        9_999_889,
        9_999_901,
        9_999_907,
        9_999_929,
        9_999_931,
        9_999_937,
        9_999_943,
        9_999_971,
        9_999_973,
        9_999_991,
    ]
    fib_mat = (1, 1, 1, 0)
    cases = [(p, p - legendre(5, p), p * p) for p in bench_primes]
    for _, exp, p2 in cases:
        m_pow = mat2_pow(fib_mat, exp, p2)
        u_bin, _ = lucas_uv_binary(1, -1, exp, p2)
        assert u_bin == m_pow[2]

    print(
        f"  PASS: Binary Lucas ladder parity verified on {len(cases)} primes "
        "in [10^6, 10^7]."
    )
    if not run_timing:
        print(
            "  NOTE: Lucas-vs-mat2 wall-clock timing benchmark skipped "
            "(pass --bench to run)."
        )
        return

    reps = 100
    while True:
        t0 = time.perf_counter()
        for _ in range(reps):
            for _, exp, p2 in cases:
                lucas_uv_binary(1, -1, exp, p2)
        if time.perf_counter() - t0 >= 0.2:
            break
        reps *= 2

    num_repeats = 5
    mat_times: list[float] = []
    luc_times: list[float] = []
    speedups: list[float] = []
    for _ in range(num_repeats):
        t0 = time.perf_counter()
        for _ in range(reps):
            for _, exp, p2 in cases:
                mat2_pow(fib_mat, exp, p2)
        t_mat = time.perf_counter() - t0

        t0 = time.perf_counter()
        for _ in range(reps):
            for _, exp, p2 in cases:
                lucas_uv_binary(1, -1, exp, p2)
        t_luc = time.perf_counter() - t0

        mat_times.append(t_mat)
        luc_times.append(t_luc)
        speedups.append(t_mat / t_luc)

    med_mat = statistics.median(mat_times)
    med_luc = statistics.median(luc_times)
    med_speedup = statistics.median(speedups)
    min_speedup = min(speedups)
    max_speedup = max(speedups)
    print(
        f"  BENCHMARK: p in [10^6, 10^7] M^(p-eps) mod p^2 "
        f"({len(cases)} primes x {reps} reps, {num_repeats} trials): "
        f"mat2_med={med_mat:.4f}s, lucas_med={med_luc:.4f}s, "
        f"median={med_speedup:.2f}x (range {min_speedup:.2f}x--{max_speedup:.2f}x)"
    )


def verify_section_6(run_bench: bool = False) -> tuple[
    list[dict[str, Any]],
    list[dict[str, Any]],
    dict[str, dict[str, Any]],
]:
    print("=== Section 6: GL_2(Z/p^2 Z) Matrix Fermat-Lucas Quotients ===")
    verify_m32_p83_index()
    benchmark_lucas_vs_mat2(run_timing=run_bench)
    odd_primes_10k = [p for p in primes_up_to(10_000) if p >= 3]

    families = [
        ("Fibonacci", 1, -1),
        ("Pell", 2, -1),
        ("Chebyshev(P=4)", 4, 1),
        ("Non-unimod(P=3,Q=-2)", 3, -2),
    ]
    expected_families = {
        "Fibonacci": (5, 1227, 609, 618, [], [], [], [], "0.4887", "0.0233", "0.5151"),
        "Pell": (
            8,
            1228,
            603,
            625,
            [13, 31],
            [13, 31],
            [13, 31],
            [],
            "0.5013",
            "0.0256",
            "0.3932",
        ),
        "Chebyshev(P=4)": (
            12,
            1227,
            607,
            620,
            [103],
            [103],
            [103],
            [],
            "0.5067",
            "0.0305",
            "0.2011",
        ),
        "Non-unimod(P=3,Q=-2)": (
            17,
            1227,
            605,
            622,
            [83],
            [],
            [],
            [1093, 3511],
            "0.4941",
            "0.0204",
            "0.6829",
        ),
    }
    expected_near_wss = [
        (1063, "inert", 1062, 1, "9.4073e-04"),
        (1621, "split", 2, 2, "1.2338e-03"),
        (733, "inert", 1, 1, "1.3643e-03"),
        (1483, "inert", 3, 3, "2.0229e-03"),
        (5521, "split", 5506, 15, "2.7169e-03"),
        (8623, "inert", 8598, 25, "2.8992e-03"),
    ]

    gl2_rows: list[dict[str, Any]] = []
    near_wss_rows: list[dict[str, Any]] = []
    search_records: dict[str, dict[str, Any]] = {}

    for name, p_param, q_param in families:
        delta = p_param * p_param - 4 * q_param
        mat = (p_param, -q_param, 1, 0)
        tested = 0
        split_cnt = 0
        inert_cnt = 0
        cp_zero: list[int] = []
        full_zero: list[int] = []
        p4_hits: list[int] = []
        q_q_zero: list[int] = []
        cp_norm: list[float] = []
        fib_near: list[tuple[float, int, int, str, int]] = []
        family_prime_log: list[list[int]] = []

        for p in odd_primes_10k:
            if q_param % p == 0 or delta % p == 0:
                continue
            tested += 1
            p2 = p * p
            p3 = p2 * p
            p4 = p3 * p
            eps = legendre(delta, p)
            if eps == 1:
                split_cnt += 1
                lam = 1
            else:
                inert_cnt += 1
                lam = q_param

            m_pow = mat2_pow(mat, p - eps, p2)
            if p <= 500 or p in (13, 31, 83, 103):
                u_bin, v_bin = lucas_uv_binary(p_param, q_param, p - eps, p2)
                assert u_bin == m_pow[2]
                assert v_bin == (m_pow[0] + m_pow[3]) % p2

            lam_p2 = lam % p2
            assert (m_pow[0] - lam_p2) % p == 0
            assert m_pow[1] % p == 0
            assert m_pow[2] % p == 0
            assert (m_pow[3] - lam_p2) % p == 0

            q00 = ((m_pow[0] - lam_p2) % p2) // p
            q01 = (m_pow[1] % p2) // p
            q10 = (m_pow[2] % p2) // p
            q11 = ((m_pow[3] - lam_p2) % p2) // p

            inv2 = (p + 1) // 2
            q_q = ((pow(q_param % p2, p - 1, p2) - 1) // p) % p
            s = (lam * q_q * inv2) % p
            cp = q10
            j00 = (p_param * inv2) % p
            j01 = (-q_param) % p
            j10 = 1
            j11 = (-p_param * inv2) % p

            assert q00 == (s + cp * j00) % p
            assert q01 == (cp * j01) % p
            assert q10 == (cp * j10) % p
            assert q11 == (s + cp * j11) % p

            if q_param in (1, -1):
                assert q_q == 0 and s == 0
                det_q = (q00 * q11 - q01 * q10) % p
                expected_det = ((-delta) * pow(4, -1, p) * cp * cp) % p
                assert det_q == expected_det
                if cp != 0:
                    assert det_q != 0
                else:
                    assert (q00, q01, q10, q11) == (0, 0, 0, 0)
            elif q_q == 0:
                q_q_zero.append(p)

            if cp == 0:
                cp_zero.append(p)
            if (q00, q01, q10, q11) == (0, 0, 0, 0):
                full_zero.append(p)

            m_p2m1 = mat2_pow(mat, p2 - 1, p2)
            if eps == 1:
                exp_m = (
                    (1 + p * q00) % p2,
                    (p * q01) % p2,
                    (p * q10) % p2,
                    (1 + p * q11) % p2,
                )
            else:
                q_inv = pow(q_param, -1, p)
                r00 = (q_q - q_inv * q00) % p
                r01 = (-q_inv * q01) % p
                r10 = (-q_inv * q10) % p
                r11 = (q_q - q_inv * q11) % p
                exp_m = (
                    (1 + p * r00) % p2,
                    (p * r01) % p2,
                    (p * r10) % p2,
                    (1 + p * r11) % p2,
                )
            assert m_p2m1 == exp_m

            if p <= 2_000 or cp == 0:
                assert mat2_pow(mat, p2 * p2, p3) == mat2_pow(mat, p2, p3)
                if q_param in (1, -1):
                    lift_p4 = mat2_pow(mat, p2 * p2, p4) == mat2_pow(mat, p2, p4)
                    assert lift_p4 == (cp == 0)
                    if lift_p4:
                        p4_hits.append(p)
                if p <= 200:
                    assert mat2_pow(mat, p2**3, p3) == mat2_pow(mat, p2, p3)

            cp_norm.append(cp / p)
            family_prime_log.append([p, eps, cp, q_q])
            if name == "Fibonacci":
                csym = min(cp, p - cp)
                fib_near.append(
                    (csym / p, csym, p, "split" if eps == 1 else "inert", cp)
                )

        _n_c, mu_c, var_c, d_c, pv_c = ks_uniform_stats(cp_norm)
        row_tuple = (
            delta,
            tested,
            split_cnt,
            inert_cnt,
            cp_zero,
            full_zero,
            p4_hits,
            q_q_zero,
            f"{mu_c:.4f}",
            f"{d_c:.4f}",
            f"{pv_c:.4f}",
        )
        assert row_tuple == expected_families[name], f"Mismatch {name}: {row_tuple}"
        gl2_rows.append(
            {
                "companion": name,
                "P": p_param,
                "Q": q_param,
                "delta": delta,
                "n": tested,
                "split": split_cnt,
                "inert": inert_cnt,
                "cp_zero": cp_zero,
                "qp_zero": full_zero,
                "mod_p4_hits": p4_hits,
                "qp_Q_zero": q_q_zero,
                "mean_cp_over_p": f"{mu_c:.4f}",
                "var_cp_over_p": f"{var_c:.5f}",
                "d_ks": f"{d_c:.4f}",
                "p_ks": f"{pv_c:.4f}",
            }
        )
        print(
            f"  {name:20s} (Delta={delta:2d}): n={tested} "
            f"(split={split_cnt}, inert={inert_cnt}), "
            f"c_p=0:{cp_zero}, Q_p=0:{full_zero}, mod-p^4:{p4_hits}"
            + (f", q_p(Q)=0:{q_q_zero}" if q_param not in (1, -1) else "")
            + f" | c_p/p mean={mu_c:.4f}, var={var_c:.5f}, "
            f"D_KS={d_c:.4f}, p={pv_c:.4f}"
        )

        if name == "Fibonacci":
            fib_near.sort()
            print("  Fibonacci top-6 nearest Wall-Sun-Sun misses (by |c_sym|/p):")
            for idx, (norm, csym, p, reg, cp) in enumerate(fib_near[:6]):
                obs = (p, reg, cp, csym, f"{norm:.4e}")
                assert obs == expected_near_wss[idx], f"Mismatch near-WSS: {obs}"
                near_wss_rows.append(
                    {
                        "prime": p,
                        "regime": reg,
                        "cp": cp,
                        "c_sym": csym,
                        "c_sym_over_p": f"{norm:.4e}",
                    }
                )
                print(
                    f"    p={p:4d} ({reg:5s}): c_p={cp:4d}, "
                    f"c_sym={csym:2d}, c_sym/p={norm:.6e}"
                )

        search_records[name] = {
            "P": p_param,
            "Q": q_param,
            "delta": delta,
            "prime_bound": 10_000,
            "tested": tested,
            "split": split_cnt,
            "inert": inert_cnt,
            "cp_zero": cp_zero,
            "qp_zero": full_zero,
            "mod_p4_hits": p4_hits,
            "qp_Q_zero": q_q_zero,
            "records_sha256": canonical_sha256(family_prime_log),
        }

    print(
        "  PASS: All GL_2(Z/p^2 Z) decomposition, rank, and matrix-invariance "
        "checks passed."
    )
    return gl2_rows, near_wss_rows, search_records


def build_search_manifest(
    search_records: dict[str, dict[str, Any]],
    class_iv_counts: dict[str, Any],
) -> dict[str, Any]:
    """Build canonical manifest of Wall-Sun-Sun, Lucas-Wieferich, and class (iv) hashes."""
    searches_with_hashes: dict[str, dict[str, Any]] = {}
    for key, payload in search_records.items():
        searches_with_hashes[key] = {
            **payload,
            "sha256": canonical_sha256(payload),
        }
    class_iv_with_hash = {
        **class_iv_counts,
        "sha256": canonical_sha256(class_iv_counts),
    }
    return {
        "paper": "P12",
        "ceexp_version": "1.7.0",
        "scope": "Odd primes p <= 10000 coprime to Q * Delta",
        "searches": searches_with_hashes,
        "manifest_searches_sha256": canonical_sha256(searches_with_hashes),
        "class_iv_counts": class_iv_with_hash,
    }


def build_manifest(
    half_rows: list[dict[str, Any]],
    wieferich_rows: list[dict[str, Any]],
    powerful_rows: list[dict[str, Any]],
    p2q_rows: list[dict[str, Any]],
    gl2_rows: list[dict[str, Any]],
    near_wss_rows: list[dict[str, Any]],
    univ_seq_15: list[int],
) -> dict[str, Any]:
    """Build canonical Paper 12 table manifest with per-table SHA-256 digests."""
    raw_tables: dict[str, dict[str, Any]] = {
        "tab:half-ks": {
            "epistemic_status": "empirical [emp]",
            "ks_method": "Stephens (1970)",
            "rows": half_rows,
        },
        "tab:wieferich": {
            "epistemic_status": "proved exact scan",
            "rows": wieferich_rows,
        },
        "tab:powerful": {
            "epistemic_status": "proved exact count",
            "rows": powerful_rows,
        },
        "tab:p2q-p2q2": {
            "epistemic_status": "mixed exact algebra + empirical KS [emp]",
            "ks_method": "Stephens (1970)",
            "rows": p2q_rows,
        },
        "tab:gl2-families": {
            "epistemic_status": "mixed exact algebra + empirical KS [emp]",
            "ks_method": "Stephens (1970)",
            "rows": gl2_rows,
        },
        "tab:near-wss": {
            "epistemic_status": "proved exact scan",
            "rows": near_wss_rows,
        },
    }
    tables_with_hashes: dict[str, dict[str, Any]] = {}
    for key, payload in raw_tables.items():
        tables_with_hashes[key] = {
            **payload,
            "sha256": canonical_sha256(payload),
        }

    return {
        "paper": "P12",
        "title": (
            "Prime-Power Residue Invariance, Vandermonde Conservation Laws, "
            "and One-Dimensional Matrix Fermat Quotients"
        ),
        "ceexp_version": "1.7.0",
        "ks_method": STEPHENS_METHOD_DESC,
        "universal_invariance_nonprime_noncarmichael_first15": univ_seq_15,
        "tables": tables_with_hashes,
        "manifest_tables_sha256": canonical_sha256(tables_with_hashes),
    }


def verify_readme_digests(
    manifest: dict[str, Any],
    search_manifest: dict[str, Any],
) -> None:
    """Assert every committed manifest SHA-256 digest in README.md matches disk."""
    assert README_PATH.is_file(), f"Missing README: {README_PATH}"
    readme_text = README_PATH.read_text(encoding="utf-8")

    assert "build artifact (not committed; hash depends on TeX distribution)" in readme_text, (
        "README.md must document PDF build artifact as non-reproducible across TeX distributions"
    )
    assert not re.search(
        r"prime-power-residue-conservation\.pdf[^\n]*\n[^\n]*[0-9a-f]{64}",
        readme_text,
    ), "README.md must not list a static SHA-256 for the untracked compiled PDF"

    expected_files = {
        MANIFEST_PATH.name: (
            hashlib.sha256(MANIFEST_PATH.read_bytes()).hexdigest(),
            "tables canonical sha256",
            manifest["manifest_tables_sha256"],
        ),
        SEARCH_MANIFEST_PATH.name: (
            hashlib.sha256(SEARCH_MANIFEST_PATH.read_bytes()).hexdigest(),
            "searches canonical sha256",
            search_manifest["manifest_searches_sha256"],
        ),
    }
    for fname, (expected_fsha, canon_label, expected_csha) in expected_files.items():
        m_fsha = re.search(
            rf"\(`{re.escape(fname)}`\)[^\n]*:\**\s*\n\s*`file sha256:\s*([0-9a-f]{{64}})`",
            readme_text,
        )
        assert m_fsha is not None and m_fsha.group(1) == expected_fsha, (
            f"README.md file sha256 mismatch for {fname}: "
            f"{m_fsha.group(1) if m_fsha else None} != {expected_fsha}"
        )
        m_csha = re.search(
            rf"`{re.escape(canon_label)}:\s*([0-9a-f]{{64}})`",
            readme_text,
        )
        assert m_csha is not None and m_csha.group(1) == expected_csha, (
            f"README.md {canon_label} mismatch for {fname}: "
            f"{m_csha.group(1) if m_csha else None} != {expected_csha}"
        )

    for bullet_match in re.finditer(
        r"\(`([^`]+)`\)[^\n]*:\**\s*\n\s*`file sha256:\s*([0-9a-f]{64})`",
        readme_text,
    ):
        row_file, row_sha = bullet_match.group(1), bullet_match.group(2)
        target = PAPER_DIR / row_file
        assert target.is_file(), (
            f"README.md lists SHA-256 for uncommitted artifact {row_file}"
        )
        actual_sha = hashlib.sha256(target.read_bytes()).hexdigest()
        assert row_sha == actual_sha, (
            f"README.md sha256 mismatch for {row_file}: {row_sha} != {actual_sha}"
        )

    print(
        f"  PASS: README.md SHA-256 digests verified against disk "
        f"({MANIFEST_PATH.name}, {SEARCH_MANIFEST_PATH.name})."
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Verify Paper 12 theorems, tables, and JSON manifest."
    )
    parser.add_argument(
        "--write-manifest",
        action="store_true",
        help="Write paper12_tables_manifest.json instead of asserting against it.",
    )
    parser.add_argument(
        "--bench",
        action="store_true",
        help="Run the optional Lucas-vs-mat2 wall-clock timing benchmark.",
    )
    parser.add_argument(
        "--extended",
        action="store_true",
        help="Run the optional class (iv) count up to 10^7.",
    )
    args = parser.parse_args()

    t0 = time.perf_counter()
    verify_section_2()
    half_rows = verify_section_3()
    wieferich_rows = verify_section_4()
    powerful_rows, p2q_rows, univ_seq_15, class_iv_summary = verify_section_5(
        run_extended=args.extended
    )
    gl2_rows, near_wss_rows, search_records = verify_section_6(run_bench=args.bench)

    manifest = build_manifest(
        half_rows=half_rows,
        wieferich_rows=wieferich_rows,
        powerful_rows=powerful_rows,
        p2q_rows=p2q_rows,
        gl2_rows=gl2_rows,
        near_wss_rows=near_wss_rows,
        univ_seq_15=univ_seq_15,
    )
    search_manifest = build_search_manifest(search_records, class_iv_summary)
    if args.write_manifest:
        MANIFEST_PATH.write_text(
            json.dumps(manifest, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        SEARCH_MANIFEST_PATH.write_text(
            json.dumps(search_manifest, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        print(
            f"  WROTE {MANIFEST_PATH.name} "
            f"(tables_sha256={manifest['manifest_tables_sha256']})"
        )
        print(
            f"  WROTE {SEARCH_MANIFEST_PATH.name} "
            f"(searches_sha256={search_manifest['manifest_searches_sha256']})"
        )
    else:
        assert MANIFEST_PATH.is_file(), f"Missing manifest: {MANIFEST_PATH}"
        committed = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
        assert committed == manifest, "Manifest mismatch against recomputed tables!"
        print(
            f"  PASS: {MANIFEST_PATH.name} verified "
            f"(tables_sha256={manifest['manifest_tables_sha256']})"
        )
        assert SEARCH_MANIFEST_PATH.is_file(), (
            f"Missing search manifest: {SEARCH_MANIFEST_PATH}"
        )
        committed_search = json.loads(SEARCH_MANIFEST_PATH.read_text(encoding="utf-8"))
        assert committed_search == search_manifest, (
            "Search manifest mismatch against recomputed Wall-Sun-Sun/Lucas-Wieferich searches!"
        )
        print(
            f"  PASS: {SEARCH_MANIFEST_PATH.name} verified "
            f"(searches_sha256={search_manifest['manifest_searches_sha256']})"
        )
        verify_readme_digests(manifest, search_manifest)

    elapsed = time.perf_counter() - t0
    print(f"\nALL VERIFICATION CHECKS PASSED (exit 0) in {elapsed:.2f}s.")


if __name__ == "__main__":
    main()
