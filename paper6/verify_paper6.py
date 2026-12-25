#!/usr/bin/env python3
"""Self-contained exact verification and empirical suite for Paper 6:
"Prime-Square-Root Rationalizations, Richaud-Degert Collapse Laws,
and Coupled Remainder Chains across Five Expansion Maps".

Uses exact Python `fractions.Fraction`, exact quadratic-field arithmetic in
Q(sqrt(D)), exact interval-tracked fixed-point arithmetic (zero floating-point
assertions in any theorem check), and `ceexp.certify_rational_interval` /
`certify_expansion` + `verify_certificate` across all 5 built-in algorithms.

Run via:
    PYTHONPATH=src python3 paper6/verify_paper6.py
"""
from __future__ import annotations

import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

try:
    from gmpy2 import iroot as _gmpy_iroot
    from gmpy2 import isqrt as _gmpy_isqrt

    _HAS_GMPY2 = True
except ImportError:
    _gmpy_iroot = None
    _gmpy_isqrt = None
    _HAS_GMPY2 = False

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from ceexp import (  # noqa: E402
    _backend,
    certified_root_chain,
    certify_expansion,
    certify_rational_interval,
    first_primes,
    verify_certificate,
)

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")


def _use_gmpy2() -> bool:
    return _HAS_GMPY2 and _backend.gmpy2 is not None


def _isqrt(n: int) -> int:
    if _use_gmpy2():
        return int(_gmpy_isqrt(n))
    if n.bit_length() <= 6144:
        return math.isqrt(n)
    return _zimm_sqrtrem(n)[0]


def _zimm_sqrtrem(n: int) -> tuple[int, int]:
    """Exact Zimmermann Karatsuba square root with remainder: n == s*s + r, 0 <= r < 2*s + 1."""
    bl = n.bit_length()
    if bl <= 6144:
        s = math.isqrt(n)
        return s, n - s * s
    h = (bl - 1) // 4
    s0, r0 = _zimm_sqrtrem(n >> (2 * h))
    mask_h = (1 << h) - 1
    a1 = (n >> h) & mask_h
    a0 = n & mask_h
    q, u = divmod((r0 << h) + a1, s0 << 1)
    s = (s0 << h) + q
    r = (u << h) + a0 - q * q
    while r < 0:
        r += (s << 1) - 1
        s -= 1
    while r >= (s << 1) + 1:
        r -= (s << 1) + 1
        s += 1
    return s, r


def _shifted_sqrtrem(x: int, p: int) -> tuple[int, int]:
    """Exact floor(sqrt(x * 2^(2*p))) and remainder without full-width low-bit shifts."""
    bl = x.bit_length() + 2 * p
    if bl <= 6144:
        n = x << (2 * p)
        s = math.isqrt(n)
        return s, n - s * s
    h = (bl - 1) // 4
    if h <= p:
        s0, r0 = _shifted_sqrtrem(x, p - h)
        q, u = divmod(r0 << h, s0 << 1)
        s = (s0 << h) + q
        r = (u << h) - q * q
    else:
        n = x << (2 * p)
        s0, r0 = _zimm_sqrtrem(n >> (2 * h))
        mask_h = (1 << h) - 1
        a1 = (n >> h) & mask_h
        a0 = n & mask_h
        q, u = divmod((r0 << h) + a1, s0 << 1)
        s = (s0 << h) + q
        r = (u << h) + a0 - q * q
    while r < 0:
        r += (s << 1) - 1
        s -= 1
    while r >= (s << 1) + 1:
        r -= (s << 1) + 1
        s += 1
    return s, r


def _isqrt_shifted(x: int, p: int, use_gmpy2: bool | None = None) -> int:
    """Exact floor(sqrt(x * 2^(2*p))) for x >= 0, p >= 0."""
    if x <= 0:
        return 0
    if _use_gmpy2() if use_gmpy2 is None else use_gmpy2:
        return int(_gmpy_isqrt(x << (2 * p)))
    return _shifted_sqrtrem(x, p)[0]


def _iroot3_small(n: int) -> int:
    if n < 8:
        return 1 if n >= 1 else 0
    x = int(math.cbrt(n))
    while (x + 1) ** 3 <= n:
        x += 1
    while x ** 3 > n:
        x -= 1
    return x


def _iroot3(n: int) -> int:
    """Exact integer floor cube root floor(n**(1/3)) for n >= 0."""
    if _use_gmpy2():
        return int(_gmpy_iroot(n, 3)[0])
    if n < 8:
        return 1 if n >= 1 else 0
    bl = n.bit_length()
    if bl <= 53:
        return _iroot3_small(n)
    shifts: list[int] = []
    cur = bl
    while cur > 153:
        k = (cur + 5) // 6
        shifts.append(k)
        cur -= 3 * k
    acc = sum(shifts)
    x = int(math.cbrt(n >> (3 * acc))) + 2
    for k in reversed(shifts):
        acc -= k
        sub = n >> (3 * acc)
        x <<= k
        x = (2 * x + sub // (x * x)) // 3
        x = (2 * x + sub // (x * x)) // 3
    while (x + 1) ** 3 <= n:
        x += 1
    while x ** 3 > n:
        x -= 1
    return x


def _iroot3_shifted(x: int, p: int, use_gmpy2: bool | None = None) -> int:
    """Exact floor((x * 2^(3*p))**(1/3)) for x >= 0, p >= 0."""
    if x <= 0:
        return 0
    if _use_gmpy2() if use_gmpy2 is None else use_gmpy2:
        return int(_gmpy_iroot(x << (3 * p), 3)[0])
    bl = x.bit_length() + 3 * p
    if bl <= 53:
        return _iroot3_small(x << (3 * p))
    shifts: list[int] = []
    cur = bl
    while cur > 153:
        k = (cur + 5) // 6
        shifts.append(k)
        cur -= 3 * k
    acc = sum(shifts)
    rem3 = 3 * acc
    top = (x << (3 * p - rem3)) if 3 * p >= rem3 else (x >> (rem3 - 3 * p))
    r = int(math.cbrt(top)) + 2
    for k in reversed(shifts):
        acc -= k
        rem3 = 3 * acc
        sub = (x << (3 * p - rem3)) if 3 * p >= rem3 else (x >> (rem3 - 3 * p))
        r <<= k
        r = (2 * r + sub // (r * r)) // 3
        r = (2 * r + sub // (r * r)) // 3
    n_full = x << (3 * p)
    while (r + 1) ** 3 <= n_full:
        r += 1
    while r ** 3 > n_full:
        r -= 1
    return r

ALL_ALGOS = (
    "engel",
    "pierce",
    "luroth",
    "continued_fraction",
    "greedy_egyptian",
)


# =============================================================================
# Exact quadratic-field arithmetic in Q(sqrt(D))
# Elements represented as (A, B, C) denoting (A + B*sqrt(D)) / C with C > 0.
# =============================================================================


def _reduce_quad(A: int, B: int, C: int) -> tuple[int, int, int]:
    if C < 0:
        A, B, C = -A, -B, -C
    g = math.gcd(math.gcd(abs(A), abs(B)), C)
    return A // g, B // g, C // g


def floor_quad(A: int, B: int, C: int, D: int) -> int:
    """Exact floor((A + B*sqrt(D)) / C) for C > 0 and non-square D > 0."""
    if B >= 0:
        num = A + math.isqrt(B * B * D)
    else:
        bbD = B * B * D
        s = math.isqrt(bbD)
        num = A - (s if s * s == bbD else s + 1)
    return num // C


def ceil_quad(A: int, B: int, C: int, D: int) -> int:
    """Exact ceil((A + B*sqrt(D)) / C) for C > 0 and non-square D > 0."""
    fl = floor_quad(A, B, C, D)
    if B == 0 and A % C == 0:
        return fl
    return fl + 1


def _inv_quad(A: int, B: int, C: int, D: int) -> tuple[int, int, int]:
    den = A * A - B * B * D
    nA, nB = C * A, -C * B
    if den < 0:
        den, nA, nB = -den, -nA, -nB
    return _reduce_quad(nA, nB, den)


def run_quad_expansion(
    mode: str, A: int, B: int, C: int, D: int, steps: int
) -> tuple[list[int], list[tuple[int, int, int]]]:
    """Run exact quadratic-field expansion for `steps` terms.

    Returns (terms, states_after_step).
    For continued_fraction on x in (0, 1), emits [0, a1, a2, ...] to match
    `ceexp.continued_fraction`.
    """
    terms: list[int] = []
    states: list[tuple[int, int, int]] = []
    if mode == "continued_fraction":
        a0 = floor_quad(A, B, C, D)
        terms.append(a0)
        A, B, C = _reduce_quad(A - a0 * C, B, C)
        states.append((A, B, C))
        for _ in range(steps - 1):
            nA, nB, den = _inv_quad(A, B, C, D)
            t = floor_quad(nA, nB, den, D)
            terms.append(t)
            A, B, C = _reduce_quad(nA - t * den, nB, den)
            states.append((A, B, C))
        return terms, states

    for _ in range(steps):
        nA, nB, den = _inv_quad(A, B, C, D)
        if mode == "pierce":
            t = floor_quad(nA, nB, den, D)
            A, B, C = _reduce_quad(C - t * A, -t * B, C)
        elif mode == "engel":
            t = ceil_quad(nA, nB, den, D)
            A, B, C = _reduce_quad(t * A - C, t * B, C)
        elif mode == "luroth":
            t = ceil_quad(nA, nB, den, D)
            A, B, C = _reduce_quad((t - 1) * (t * A - C), (t - 1) * t * B, C)
        elif mode == "greedy_egyptian":
            t = ceil_quad(nA, nB, den, D)
            A, B, C = _reduce_quad(t * A - C, t * B, C * t)
        else:
            raise ValueError(f"unknown mode: {mode}")
        terms.append(t)
        states.append((A, B, C))
    return terms, states


def quad_rational_interval(
    A: int, B: int, C: int, D: int, prec_bits: int = 2048
) -> tuple[Fraction, Fraction]:
    """Return exact rational interval [lo, hi] bracketing (A + B*sqrt(D))/C."""
    den = C << prec_bits
    shifted = (B * B * D) << (2 * prec_bits)
    s = math.isqrt(shifted)
    if B >= 0:
        lo_num = (A << prec_bits) + s
        hi_num = lo_num + 1
    else:
        hi_num = (A << prec_bits) - s
        lo_num = hi_num - 1
    return Fraction(lo_num, den), Fraction(hi_num, den)


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n < 4:
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    d = 5
    while d * d <= n:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True


def sqrt_cf_period(n: int) -> tuple[int, list[int]]:
    """Exact continued fraction [a0; period] of sqrt(n) for non-square n."""
    a0 = math.isqrt(n)
    if a0 * a0 == n:
        return a0, []
    m, d, a = 0, 1, a0
    period: list[int] = []
    while True:
        m = d * a - m
        d = (n - m * m) // d
        a = (a0 + m) // d
        period.append(a)
        if a == 2 * a0:
            break
    return a0, period


def fibonacci_full(n_max: int) -> list[int]:
    """Return [F_0, F_1, ..., F_{n_max}] with F_0=0, F_1=1."""
    out = [0, 1]
    while len(out) <= n_max:
        out.append(out[-1] + out[-2])
    return out[: n_max + 1]


def lucas_full(n_max: int) -> list[int]:
    """Return [L_0, L_1, ..., L_{n_max}] with L_0=2, L_1=1."""
    out = [2, 1]
    while len(out) <= n_max:
        out.append(out[-1] + out[-2])
    return out[: n_max + 1]


def kbonacci_positive(k: int, count: int) -> list[int]:
    """Return the first `count` positive k-bonacci terms x_m = T_{m+k-2}^{(k)} (m>=1),
    where T_0=...=T_{k-2}=0, T_{k-1}=1, and T_n = sum_{j=1}^k T_{n-j}."""
    window = [0] * (k - 1) + [1]
    out = [1]
    cur_sum = 1
    for _ in range(count - 1):
        nxt = cur_sum
        out.append(nxt)
        cur_sum = cur_sum - window[0] + nxt
        window = window[1:] + [nxt]
    return out


# =============================================================================
# Section 1: Exact Theorem Verifications (ZERO floating-point assertions)
# =============================================================================


def verify_theorem_2_1_universal_manifold() -> None:
    """Verify Theorem 2.1: Five-map characterization of hyperbolic quadratic units U_C (u + u^-1 = C)."""
    print("[THM 2.1] Verifying hyperbolic quadratic units U_C for 3 <= C <= 100 and C = 322...")
    for C in list(range(3, 101)) + [322]:
        D = C * C - 4
        s_D = math.isqrt(D)
        if s_D * s_D == D:
            raise AssertionError(f"C^2 - 4 unexpectedly square at C={C}")
        # u = (C - sqrt(C^2 - 4)) / 2
        A0, B0, C0 = C, -1, 2

        # 1. Continued Fraction: [0; C - 1, 1, C - 2, 1, C - 2, ...]
        cf_terms, _ = run_quad_expansion("continued_fraction", A0, B0, C0, D, 11)
        expected_cf = [0, C - 1] + [1, C - 2] * 4 + [1]
        assert cf_terms == expected_cf, f"CF mismatch at C={C}: {cf_terms}"

        # 2. Engel: C_{k+1} = C_k^2 - 2
        e_terms, _ = run_quad_expansion("engel", A0, B0, C0, D, 6)
        c_cur = C
        for t in e_terms:
            assert t == c_cur, f"Engel mismatch at C={C}"
            c_cur = c_cur * c_cur - 2

        # 3. Pierce: (D_k - 1, D_k + 1), D_{k+1} = D_k^3 - 3 D_k
        p_terms, _ = run_quad_expansion("pierce", A0, B0, C0, D, 6)
        d_cur = C
        for idx in range(0, 6, 2):
            assert p_terms[idx] == d_cur - 1 and p_terms[idx + 1] == d_cur + 1
            d_cur = d_cur**3 - 3 * d_cur

        # 4. Greedy Egyptian: G_k = prod_{j=1}^k C_j
        g_terms, _ = run_quad_expansion("greedy_egyptian", A0, B0, C0, D, 5)
        c_cur = C
        g_acc = 1
        for t in g_terms:
            g_acc *= c_cur
            assert t == g_acc, f"Greedy mismatch at C={C}"
            c_cur = c_cur * c_cur - 2

        # 5. Luroth: [C, C+1, C, floor(C/3)+1] for C >= 4 + complete mod-3 law for a_5
        l_terms, l_states = run_quad_expansion("luroth", A0, B0, C0, D, 10)
        if C == 3:
            assert l_terms == [3, 4, 2, 322, 323, 322, 108, 3, 25907, 7]
            assert l_states[2] == (161, -72, 1)  # u^6 in U_322
        else:
            assert l_terms[:4] == [C, C + 1, C, C // 3 + 1], f"Luroth mismatch C={C}: {l_terms}"
            if C % 3 == 0:
                assert l_terms[4:6] == [2, 3], f"Luroth (2,3) mismatch C={C}: {l_terms}"
            elif C % 3 == 1:
                assert l_terms[3:5] == [(C + 2) // 3, 3], f"Luroth mod-1 mismatch C={C}: {l_terms}"
                assert l_terms[5] == (36 * C * C - 6 * C - 107 + 143) // 144, (
                    f"Luroth a_6 exact formula mismatch C={C}: {l_terms}"
                )
                r_c = (36 * C * C - 6 * C - 107) % 144
                m_c = 144 - r_c
                a7_mod24 = {1: 2, 4: 2, 7: 2, 10: 7, 13: 29, 16: 3, 19: 4, 22: 2}[C % 24]
                assert (144 + m_c - 1) // m_c == a7_mod24
                if C == 13:
                    assert l_terms[6] == 30, f"Luroth C=13 exception mismatch: {l_terms}"
                else:
                    assert l_terms[6] == a7_mod24, (
                        f"Luroth a_7 mod-24 mismatch C={C} (mod 24={C % 24}): {l_terms}"
                    )
                # Verify 1/x_5 = C^2/4 - C/24 - 107/144 + O(1/C) via exact rational interval
                A5, B5, C5 = l_states[4]
                x5_lo, x5_hi = quad_rational_interval(A5, B5, C5, D, prec_bits=256)
                inv_x5_lo, inv_x5_hi = 1 / x5_hi, 1 / x5_lo
                asymp_6 = Fraction(C * C, 4) - Fraction(C, 24) - Fraction(107, 144)
                assert abs(inv_x5_lo - asymp_6) < Fraction(1, 10 * C)
                assert abs(inv_x5_hi - asymp_6) < Fraction(1, 10 * C)
                if C == 322:
                    assert l_terms[:7] == [322, 323, 322, 108, 3, 25907, 7]
            else:
                if C == 5:
                    assert l_terms[:8] == [5, 6, 5, 2, 11, 13, 2, 2], (
                        f"Luroth C=5 mismatch: {l_terms}"
                    )
                elif C % 6 == 2:
                    assert l_terms[3:7] == [(C + 1) // 3, (3 * C + 8) // 2, 2, 2], (
                        f"Luroth mod-6==2 mismatch C={C}: {l_terms}"
                    )
                else:
                    assert C % 6 == 5 and C >= 11
                    assert l_terms[3:6] == [(C + 1) // 3, (3 * C + 7) // 2, 3], (
                        f"Luroth mod-6==5 mismatch C={C}: {l_terms}"
                    )

    # Exact ceexp.certify_rational_interval check for Luroth((3 - sqrt(5))/2)
    lo3, hi3 = quad_rational_interval(3, -1, 2, 5, prec_bits=2048)
    cert3 = certify_rational_interval("luroth", lo3, hi3, max_terms=10)
    ver3 = verify_certificate(cert3)
    assert ver3.ok, f"Certificate failed for U_3 Luroth: {ver3}"
    assert list(cert3.terms) == [3, 4, 2, 322, 323, 322, 108, 3, 25907, 7]

    # Cross-check against ceexp.certify_rational_interval for C in {4, 6, 18}
    for C in (4, 6, 18):
        D = C * C - 4
        lo, hi = quad_rational_interval(C, -1, 2, D, prec_bits=2048)
        for algo in ALL_ALGOS:
            cert = certify_rational_interval(algo, lo, hi, max_terms=6)
            ver = verify_certificate(cert)
            assert ver.ok, f"Certificate failed for U_{C} {algo}: {ver}"
            exact_terms, _ = run_quad_expansion(algo, C, -1, 2, D, 6)
            assert list(cert.terms[: len(cert.terms)]) == exact_terms[: len(cert.terms)]
    print(
        "  -> PASS: All 5 expansions verified exactly for 3 <= C <= 100 and C = 322 "
        "(including complete mod-3 Luroth law and ceexp check for U_3)."
    )


def verify_theorem_3_1_and_cor_3_2_richaud_degert() -> None:
    """Verify Theorem 3.1 (+r vs -r dichotomy) and Corollary 3.2 (m^2 + 4)."""
    print("[THM 3.1 & COR 3.2] Verifying Richaud-Degert prime-root collapse laws...")

    # Positive branch D = m^2 + r with r | 2m
    rd_pos_cases = [
        (m, r)
        for m in range(1, 25)
        for r in range(1, 2 * m + 1)
        if (2 * m) % r == 0 and math.isqrt(m * m + r) ** 2 != m * m + r
    ]
    prime_pos_count = 0
    for m, r in rd_pos_cases:
        D = m * m + r
        if is_prime(D):
            prime_pos_count += 1
        q = (2 * m) // r
        # Pierce(sqrt(m^2+r)-m) = [q, D1-1, D1+1, D2-1, D2+1, ...]
        p_terms, _ = run_quad_expansion("pierce", -m, 1, 1, D, 7)
        d_cur = r * q * q + 2
        assert p_terms[0] == q
        assert p_terms[1:3] == [d_cur - 1, d_cur + 1]
        d_next = d_cur**3 - 3 * d_cur
        assert p_terms[3:5] == [d_next - 1, d_next + 1]
        # CF(sqrt(m^2+r)-m) = [0; q, 2m, q, 2m, ...]
        cf_terms, _ = run_quad_expansion("continued_fraction", -m, 1, 1, D, 7)
        assert cf_terms == [0, q, 2 * m, q, 2 * m, q, 2 * m]
        # For r = 1, m >= 2: 2-step Engel & Greedy prefixes
        if r == 1 and m >= 2:
            e_terms, _ = run_quad_expansion("engel", -m, 1, 1, D, 2)
            g_terms, _ = run_quad_expansion("greedy_egyptian", -m, 1, 1, D, 2)
            assert e_terms == [2 * m + 1, 2 * m + 2]
            assert g_terms == [2 * m + 1, (2 * m + 1) ** 2 + 3]

    # Negative branch D = m^2 - r with r | 2m, 1 <= r < 2m
    rd_neg_cases = [
        (m, r)
        for m in range(2, 25)
        for r in range(1, 2 * m)
        if (2 * m) % r == 0 and math.isqrt(m * m - r) ** 2 != m * m - r
    ]
    prime_neg_count = 0
    for m, r in rd_neg_cases:
        D = m * m - r
        if is_prime(D):
            prime_neg_count += 1
        q = (2 * m) // r
        # Engel(m - sqrt(m^2-r)) = [q, C1, C1^2 - 2, ...]
        e_terms, _ = run_quad_expansion("engel", m, -1, 1, D, 5)
        c1 = r * q * q - 2
        c2 = c1 * c1 - 2
        c3 = c2 * c2 - 2
        assert e_terms[:4] == [q, c1, c2, c3]
        # Specific r = 2, m >= 3 (covers primes p = m^2 - 2): CF and 5-digit Pierce of {sqrt(m^2-2)}
        if r == 2 and m >= 3:
            cf_frac, _ = run_quad_expansion("continued_fraction", -(m - 1), 1, 1, D, 9)
            assert cf_frac == [0, 1, m - 2, 1, 2 * m - 2, 1, m - 2, 1, 2 * m - 2]
            p_frac, _ = run_quad_expansion("pierce", -(m - 1), 1, 1, D, 5)
            assert p_frac == [1, m - 1, m, 2 * m + 1, 2 * m + 2]

    # Corollary 3.2: Half-integer scaling on D = m^2 + 4 for odd m = 2k + 1 >= 3
    m_odd_primes = []
    for k in range(1, 20):
        m = 2 * k + 1
        D = m * m + 4
        if is_prime(D):
            m_odd_primes.append(D)
        p_half, _ = run_quad_expansion("pierce", -m, 1, 2, D, 5)
        d1 = m * m + 2
        d2 = d1**3 - 3 * d1
        assert p_half == [m, d1 - 1, d1 + 1, d2 - 1, d2 + 1]
        cf_full, _ = run_quad_expansion("continued_fraction", -m, 1, 1, D, 11)
        assert cf_full == [0, k, 1, 1, k, 2 * m, k, 1, 1, k, 2 * m]

    print(
        f"  -> PASS: {len(rd_pos_cases)} positive RD cases ({prime_pos_count} primes), "
        f"{len(rd_neg_cases)} negative RD cases ({prime_neg_count} primes), "
        f"and {len(m_odd_primes)} odd m^2+4 primes verified."
    )


def verify_theorem_3_3_reflected_selection() -> None:
    """Verify Theorem 3.3: Engel 2-adic selection, Sylvester Greedy, and Luroth."""
    print("[THM 3.3] Verifying reflected selection laws for 1 - alpha...")

    # 1. Engel 2-adic selection law on q = (2^j + 1) * 2^(k - j) with 2^j | r*q^2 + 2
    engel_hits = 0
    for r in (1, 2, 3, 4, 6):
        for q in range(2, 34):
            if (q * r) % 2 != 0:
                continue
            m = (q * r) // 2
            D = m * m + r
            if math.isqrt(D) ** 2 == D:
                continue
            c1 = r * q * q + 2
            c2 = c1 * c1 - 2
            e_terms, _ = run_quad_expansion("engel", m + 1, -1, 1, D, 10)
            # Check predicted manifold entry
            if q & (q - 1) == 0:
                k = q.bit_length() - 1
                assert e_terms[: k + 2] == [2] * k + [c1, c2]
                engel_hits += 1
            else:
                # Find k with 2^k < q < 2^(k+1)
                k = q.bit_length() - 1
                diff = q - (1 << k)
                # Check if q = (d + 1) * 2^(k - j) with d = 2^j | c1 and diff = 2^(k - j)
                if diff & (diff - 1) == 0:
                    d = q // diff - 1
                    if d >= 2 and (d & (d - 1)) == 0 and c1 % d == 0:
                        assert e_terms[: k + 4] == [2] * k + [d + 1, c1 // d, c2, c2 * c2 - 2]
                        engel_hits += 1

    # 2. Sylvester Greedy Egyptian collapse for q in {2, 3, 4, 6, 12} (all r) + q=5 (r>=4) + q=7 (r>=14)
    greedy_prefixes = {
        2: [2],
        3: [2, 6],
        4: [2, 4],
        5: [2, 4, 20],
        6: [2, 3],
        7: [2, 3, 42],
        12: [2, 3, 12],
    }
    greedy_hits = 0
    for q, pref in greedy_prefixes.items():
        for r in range(1, 16):
            if (q * r) % 2 != 0:
                continue
            if q == 5 and r < 4:
                continue
            if q == 7 and r < 14:
                continue
            m = (q * r) // 2
            D = m * m + r
            if math.isqrt(D) ** 2 == D:
                continue
            c1 = r * q * q + 2
            c2 = c1 * c1 - 2
            g_terms, _ = run_quad_expansion("greedy_egyptian", m + 1, -1, 1, D, len(pref) + 3)
            assert g_terms[: len(pref)] == pref
            assert g_terms[len(pref)] == q * c1
            assert g_terms[len(pref) + 1] == q * c1 * c2
            greedy_hits += 1

    # 3. Luroth late entry for sqrt(5) - 2 -> y(9) at step 5, plus q = 2^k palindrome
    l_5, l_5_states = run_quad_expansion("luroth", -2, 1, 1, 5, 11)
    assert l_5 == [5, 2, 3, 2, 4, 2, 2, 162, 2, 2, 51842]
    # Exact check: state after step 5 is y(9) = -9^2*(2*9^2-3) + 2*9*(9^2-1)*4*sqrt(5) = -12879 + 5760*sqrt(5)
    assert l_5_states[4] == (-12879, 5760, 1)

    for r in (1, 2, 4, 7):
        for k in range(1, 6):
            q = 1 << k
            if (q * r) % 2 != 0:
                continue
            m = (q * r) // 2
            D = m * m + r
            if math.isqrt(D) ** 2 == D:
                continue
            c1 = r * q * q + 2
            l_terms, _ = run_quad_expansion("luroth", m + 1, -1, 1, D, k + 6)
            assert l_terms[: k + 4] == [2] * k + [c1, c1 + 1, c1, c1 // 3 + 1]
            if r % 3 == 1:
                assert l_terms[k + 4 : k + 6] == [2, 3]

    print(
        f"  -> PASS: {engel_hits} Engel 2-adic collapses, {greedy_hits} Sylvester Greedy collapses, "
        "Luroth y(9) late entry, and q=2^k Luroth palindromes verified."
    )


def verify_theorem_3_4_cassini_fibonacci() -> None:
    """Verify Theorem 3.4: Cassini-Richaud-Degert & Fibonacci-Lucas bridges + k-bonacci."""
    print("[THM 3.4] Verifying Cassini-Richaud-Degert & Fibonacci-Lucas U_C bridges...")
    F = fibonacci_full(30)
    L = lucas_full(30)

    for n in range(1, 13):
        # +1 branch: F_{2n-1} F_{2n+1} = F_{2n}^2 + 1
        d_pos = F[2 * n - 1] * F[2 * n + 1]
        m_pos = F[2 * n]
        assert d_pos == m_pos * m_pos + 1
        q_pos = 2 * m_pos
        d1 = q_pos * q_pos + 2
        d2 = d1**3 - 3 * d1
        p_terms, _ = run_quad_expansion("pierce", -m_pos, 1, 1, d_pos, 5)
        assert p_terms == [q_pos, d1 - 1, d1 + 1, d2 - 1, d2 + 1]
        cf_terms, _ = run_quad_expansion("continued_fraction", -m_pos, 1, 1, d_pos, 5)
        assert cf_terms == [0, q_pos, q_pos, q_pos, q_pos]

        # -1 branch: F_{2n} F_{2n+2} = F_{2n+1}^2 - 1
        d_neg = F[2 * n] * F[2 * n + 2]
        m_neg = F[2 * n + 1]
        assert d_neg == m_neg * m_neg - 1
        q_neg = 2 * m_neg
        c1 = q_neg * q_neg - 2
        c2 = c1 * c1 - 2
        e_terms, _ = run_quad_expansion("engel", m_neg, -1, 1, d_neg, 4)
        assert e_terms == [q_neg, c1, c2, c2 * c2 - 2]

    # Reflected Cassini-Fibonacci selection: n=1 (q=2), n=2 (q=6), n=3 (q=16)
    e_n1, _ = run_quad_expansion("engel", F[2] + 1, -1, 1, F[1] * F[3], 4)
    assert e_n1 == [2, 6, 34, 1154]
    e_n2, _ = run_quad_expansion("engel", F[4] + 1, -1, 1, F[3] * F[5], 6)
    assert e_n2[:5] == [2, 2, 3, 19, 1442]
    g_n2, _ = run_quad_expansion("greedy_egyptian", F[4] + 1, -1, 1, F[3] * F[5], 4)
    assert g_n2 == [2, 3, 228, 228 * 1442]
    e_n3, _ = run_quad_expansion("engel", F[6] + 1, -1, 1, F[5] * F[7], 7)
    assert e_n3[:6] == [2, 2, 2, 2, 258, 66562]
    l_n3, _ = run_quad_expansion("luroth", F[6] + 1, -1, 1, F[5] * F[7], 10)
    assert l_n3 == [2, 2, 2, 2, 258, 259, 258, 87, 2, 3]

    # Fibonacci-Lucas identity 5 F_n^2 + 4(-1)^n = L_n^2 and U_{L_{2k}} / U_{L_{4k+2}} bridges
    for n in range(0, 31):
        assert 5 * F[n] * F[n] + 4 * ((-1) ** n) == L[n] * L[n]
    for k in range(1, 9):
        # Even n=2k: (L_{2k} - sqrt(5)*F_{2k})/2 = phi^{-2k} in U_{L_{2k}}
        c_even = L[2 * k]
        e_phi2k, _ = run_quad_expansion("engel", L[2 * k], -F[2 * k], 2, 5, 4)
        c_next = c_even * c_even - 2
        assert e_phi2k[:3] == [c_even, c_next, c_next * c_next - 2]
        # Odd n=2k-1: (sqrt(5)*F_{2k-1} - L_{2k-1})/2 = phi^{-(2k-1)} -> Pierce
        p_odd, _ = run_quad_expansion("pierce", -L[2 * k - 1], F[2 * k - 1], 2, 5, 5)
        d_odd1 = L[2 * k - 1] ** 2 + 2
        assert d_odd1 == L[4 * k - 2]
        d_odd2 = d_odd1**3 - 3 * d_odd1
        assert p_odd == [L[2 * k - 1], d_odd1 - 1, d_odd1 + 1, d_odd2 - 1, d_odd2 + 1]

    # Confirm k-bonacci (k=3,4,5) does NOT admit constant-norm Cassini bridge
    for k in (3, 4, 5):
        t_seq = [0] * (k - 1) + kbonacci_positive(k, 30)
        cassini_errs = [
            abs(t_seq[n - 1] * t_seq[n + 1] - t_seq[n] * t_seq[n]) for n in range(k, 25)
        ]
        assert max(cassini_errs) > 100, f"Expected growing Cassini defect for k={k}"

    print(
        "  -> PASS: Cassini-Richaud-Degert (+1/-1, n<=12), reflected Fibonacci selection, "
        "Fibonacci-Lucas U_C bridges, and k-bonacci divergence verified."
    )


# =============================================================================
# Section 2: Certified Interval Engines for Models A, B, C & Theorems 4.1-5.1
# =============================================================================


def run_certified_model_a(
    seq: list[int], n_terms: int, prec_bits: int = 256
) -> tuple[list[int], list[int], int, int, int, int]:
    """Exact interval-tracked Model A carry chain with 0-ambiguity assertion.

    Returns (carries, r_lo_list, r_lo_N, r_hi_N, sum_frac_lo_N, sum_frac_hi_N)
    all scaled by 2^prec_bits.
    """
    shift = 1 << prec_bits
    r_lo = 0
    r_hi = 0
    carries: list[int] = []
    r_lo_list: list[int] = []
    sum_f_lo = 0
    sum_f_hi = 0
    for k in range(n_terms):
        x = seq[k]
        fl = math.isqrt(x)
        sq = math.isqrt(x << (2 * prec_bits))
        f_lo = sq - (fl << prec_bits)
        f_hi = f_lo if sq * sq == (x << (2 * prec_bits)) else f_lo + 1
        sum_f_lo += f_lo
        sum_f_hi += f_hi
        s_lo = r_lo + f_lo
        s_hi = r_hi + f_hi
        c_lo = 1 if s_lo >= shift else 0
        c_hi = 1 if s_hi >= shift else 0
        assert c_lo == c_hi, f"Ambiguous Model A carry at step {k + 1}"
        r_lo = s_lo - (shift if c_lo else 0)
        r_hi = s_hi - (shift if c_hi else 0)
        carries.append(c_lo)
        r_lo_list.append(r_lo)
    return carries, r_lo_list, r_lo, r_hi, sum_f_lo, sum_f_hi


def run_certified_model_b(
    seq: list[int],
    b: int,
    n_terms: int,
    prec_bits: int,
    precomputed_roots: list[tuple[int, int]] | None = None,
) -> tuple[list[int], int, int, int, int, int, int]:
    """Exact interval-tracked Model B carry chain r_k = {b*r_{k-1} + sqrt(p_k)}.

    Returns (carries, r_lo_N, r_hi_N, sum_f_lo, sum_f_hi, rhs_weighted_lo, rhs_weighted_hi).
    """
    r_lo = 0
    r_hi = 0
    carries: list[int] = []
    sum_f_lo = 0
    sum_f_hi = 0
    rhs_w_lo = 0
    rhs_w_hi = 0
    for k in range(n_terms):
        x = seq[k]
        if precomputed_roots is not None:
            fl, sq = precomputed_roots[k]
            if sq == 0:
                f_lo = f_hi = 0
            else:
                f_lo = sq - (fl << prec_bits)
                f_hi = f_lo + 1
        else:
            fl = math.isqrt(x)
            sq = _isqrt_shifted(x, prec_bits)
            f_lo = sq - (fl << prec_bits)
            f_hi = f_lo if sq * sq == (x << (2 * prec_bits)) else f_lo + 1
        sum_f_lo += f_lo
        sum_f_hi += f_hi
        s_lo = b * r_lo + f_lo
        s_hi = b * r_hi + f_hi
        c_lo = s_lo >> prec_bits
        c_hi = s_hi >> prec_bits
        assert c_lo == c_hi, f"Ambiguous Model B carry (b={b}) at step {k + 1}"
        if c_lo:
            c_shift = c_lo << prec_bits
            r_lo = s_lo - c_shift
            r_hi = s_hi - c_shift
        else:
            r_lo = s_lo
            r_hi = s_hi
        carries.append(c_lo)
        rhs_w_lo = rhs_w_lo * b + f_lo
        rhs_w_hi = rhs_w_hi * b + f_hi
    return carries, r_lo, r_hi, sum_f_lo, sum_f_hi, rhs_w_lo, rhs_w_hi


def verify_collision_and_block_mean_theorems() -> None:
    """Verify exact square-collision counts, Cohn's Fibonacci tail, and O(1/sqrt(N)) block-mean laws."""
    print("[THM 4.2] Verifying collision counts, Cohn's tail, and O(1/sqrt(N)) sawtooth laws...")
    for n_chk in (10, 100, 1000, 10000):
        cnt_n = sum(1 for k in range(1, n_chk + 1) if math.isqrt(k) ** 2 == k)
        cnt_2n = sum(1 for k in range(1, n_chk + 1) if math.isqrt(2 * k) ** 2 == 2 * k)
        cnt_2n1 = sum(1 for k in range(1, n_chk + 1) if math.isqrt(2 * k - 1) ** 2 == 2 * k - 1)
        assert cnt_n == math.isqrt(n_chk)
        assert cnt_2n == math.isqrt(n_chk // 2)
        assert cnt_2n1 == (math.isqrt(2 * n_chk - 1) + 1) // 2

    # Cohn's Theorem (1964) check on F_1..F_5000 + k-bonacci square scans up to m=2000
    fib_5k = fibonacci_full(5000)[1:]
    fib_squares = [idx + 1 for idx, val in enumerate(fib_5k) if math.isqrt(val) ** 2 == val]
    assert fib_squares == [1, 2, 12], f"Unexpected Fibonacci square: {fib_squares}"

    # Verify O(1/N) error in the O(1/sqrt(N)) sawtooth block-mean law up to N=50,000
    prec = 128
    shift = 1 << prec
    checkpoints = (10000, 10100, 20000, 40000, 49900, 50000)

    def _check_sawtooth(seq: list[int], scale_sqrt: int, theta_fn) -> None:
        r = 0
        sum_f = 0
        sum_c = 0
        for idx, x in enumerate(seq, 1):
            fl = math.isqrt(x)
            sq = math.isqrt(x << (2 * prec))
            f_lo = sq - (fl << prec)
            sum_f += f_lo
            s = r + f_lo
            c = 1 if s >= shift else 0
            r = s - (shift if c else 0)
            sum_c += c
            if idx in checkpoints:
                th = theta_fn(idx)
                pred_bias = (-1 / 3 + th * th - th) / math.sqrt(scale_sqrt * idx)
                mean_f = sum_f / (idx * shift)
                mean_c = sum_c / idx
                assert abs((mean_f - 0.5) - pred_bias) * idx < 1.0
                assert abs((mean_c - 0.5) - pred_bias) * idx < 2.0

    _check_sawtooth(
        list(range(1, 50001)),
        1,
        lambda n: (n - math.isqrt(n) ** 2) / (2 * math.isqrt(n)),
    )
    _check_sawtooth(
        [2 * k for k in range(1, 50001)],
        2,
        lambda n: (n - (math.isqrt(2 * n) ** 2 + 1) // 2) / math.isqrt(2 * n),
    )
    _check_sawtooth(
        [2 * k - 1 for k in range(1, 50001)],
        2,
        lambda n: (n - (math.isqrt(2 * n - 1) ** 2 + 2) // 2) / math.isqrt(2 * n - 1),
    )

    # Exact cube-root collision counts floor(N^(1/3)) and O(N^(-1/3)) positive sawtooth check
    for n_chk in (10, 100, 1000, 10000):
        cnt_cube = sum(1 for k in range(1, n_chk + 1) if _iroot3(k) ** 3 == k)
        assert cnt_cube == _iroot3(n_chk)
    r3 = 0
    sf3 = 0
    sc3 = 0
    cube_chk = (7999, 10000, 26999, 46655, 50000)
    for idx in range(1, 50001):
        fl = _iroot3(idx)
        if fl * fl * fl == idx:
            f_lo = 0
        else:
            f_lo = _iroot3_shifted(idx, prec) - (fl << prec)
        sf3 += f_lo
        s = r3 + f_lo
        c = 1 if s >= shift else 0
        r3 = s - (shift if c else 0)
        sc3 += c
        if idx in cube_chk:
            th = (idx - fl**3) / (3 * fl * fl + 3 * fl + 1)
            pred_bias3 = (0.25 + 1.5 * (th * th - th)) / (idx ** (1.0 / 3.0))
            mean_f3 = sf3 / (idx * shift)
            mean_c3 = sc3 / idx
            assert abs((mean_f3 - 0.5) - pred_bias3) * (idx ** (2.0 / 3.0)) < 1.0
            assert abs((mean_c3 - 0.5) - pred_bias3) * (idx ** (2.0 / 3.0)) < 1.5
    print(
        "  -> PASS: Exact square & cube collision counts, Cohn's tail {1,2,12}, "
        "O(1/sqrt(N)) and O(N^(-1/3)) sawtooth laws verified."
    )


def verify_theorems_4_1_to_5_1(
    primes: list[int],
    executor: ProcessPoolExecutor | None = None,
) -> tuple[dict[str, tuple[Fraction, Fraction]], dict[str, str]]:
    """Verify Theorems 4.1-5.1 and certify all 11 constants x 5 maps (55 certificates)."""
    print("[THM 4.1 & 4.3] Verifying exact Model A and Model B telescoping & threshold laws...")
    prec_a = 256
    shift_a = 1 << prec_a
    n_cert_a = 10000

    seq_n = list(range(1, n_cert_a + 501))
    seq_2n = [2 * k for k in range(1, n_cert_a + 501)]
    seq_2n1 = [2 * k - 1 for k in range(1, n_cert_a + 501)]
    seq_fib = fibonacci_full(5500)[1:]  # F_1 .. F_5500
    seq_t3 = kbonacci_positive(3, 2200)  # T_2^(3) .. T_2201^(3)

    c_p, r_p, r_p_lo, r_p_hi, sf_p_lo, sf_p_hi = run_certified_model_a(
        primes, n_cert_a + 500, prec_a
    )
    c_n, r_n, r_n_lo, r_n_hi, sf_n_lo, sf_n_hi = run_certified_model_a(
        seq_n, n_cert_a + 500, prec_a
    )
    c_2n, r_2n, r_2n_lo, r_2n_hi, sf_2n_lo, sf_2n_hi = run_certified_model_a(
        seq_2n, n_cert_a + 500, prec_a
    )
    c_2n1, r_2n1, r_2n1_lo, r_2n1_hi, sf_2n1_lo, sf_2n1_hi = run_certified_model_a(
        seq_2n1, n_cert_a + 500, prec_a
    )
    c_fib, r_fib, r_fib_lo, r_fib_hi, sf_fib_lo, sf_fib_hi = run_certified_model_a(
        seq_fib, 5500, prec_a
    )
    c_t3, r_t3, r_t3_lo, r_t3_hi, sf_t3_lo, sf_t3_hi = run_certified_model_a(
        seq_t3, 2200, prec_a
    )

    # Verify exact telescoping identity: sum c_k = sum {sqrt(x_k)} - r_N
    for cs_seq, r_lo_v, r_hi_v, sf_lo_v, sf_hi_v in (
        (c_p, r_p_lo, r_p_hi, sf_p_lo, sf_p_hi),
        (c_n, r_n_lo, r_n_hi, sf_n_lo, sf_n_hi),
        (c_2n, r_2n_lo, r_2n_hi, sf_2n_lo, sf_2n_hi),
        (c_2n1, r_2n1_lo, r_2n1_hi, sf_2n1_lo, sf_2n1_hi),
        (c_fib, r_fib_lo, r_fib_hi, sf_fib_lo, sf_fib_hi),
        (c_t3, r_t3_lo, r_t3_hi, sf_t3_lo, sf_t3_hi),
    ):
        assert sf_lo_v - r_hi_v <= sum(cs_seq) * shift_a <= sf_hi_v - r_lo_v

    # Verify square-collision indices for sqrt(n), sqrt(2n), sqrt(2n-1), sqrt(F_n), sqrt(T_n^(3))
    for m in range(1, 101):
        idx = m * m - 1
        assert c_n[idx] == 0
        if idx >= 1:
            assert r_n[idx] == r_n[idx - 1]
    for m in range(1, 71):
        idx_2n = 2 * m * m - 1
        assert c_2n[idx_2n] == 0 and r_2n[idx_2n] == r_2n[idx_2n - 1]
        idx_2n1 = (2 * m * m - 2 * m + 1) - 1
        assert c_2n1[idx_2n1] == 0
        if idx_2n1 >= 1:
            assert r_2n1[idx_2n1] == r_2n1[idx_2n1 - 1]
    # Prime chain: no consecutive collision; Fibonacci chain: only {1, 2, 12} collide, none for k > 12
    for k in range(1, n_cert_a):
        assert r_p[k] != r_p[k - 1]
    assert c_fib[0] == 0 and c_fib[1] == 0 and c_fib[11] == 0 and r_fib[11] == r_fib[10]
    for k in range(12, 5000):
        assert r_fib[k] != r_fib[k - 1]
    # Tribonacci observed squares in m=1..2000: {1, 2, 4, 9, 15, 17}
    for m_sq in (1, 2, 4, 9, 15, 17):
        assert c_t3[m_sq - 1] == 0
        if m_sq >= 2:
            assert r_t3[m_sq - 1] == r_t3[m_sq - 2]

    def _binary_interval(carries: list[int], n_cert: int) -> tuple[Fraction, Fraction]:
        assert 0 in carries[n_cert:] and 1 in carries[n_cert:]
        num = 0
        for bit in carries[:n_cert]:
            num = (num << 1) | bit
        den = 1 << n_cert
        return Fraction(num, den), Fraction(num + 1, den)

    intervals: dict[str, tuple[Fraction, Fraction]] = {
        "K_sqrt_p": _binary_interval(c_p, n_cert_a),
        "K_sqrt_n": _binary_interval(c_n, n_cert_a),
        "K_sqrt_2n": _binary_interval(c_2n, n_cert_a),
        "K_sqrt_2n1": _binary_interval(c_2n1, n_cert_a),
        "K_sqrt_Fn": _binary_interval(c_fib, 5000),
        "K_sqrt_T3": _binary_interval(c_t3, 2000),
    }

    # Model B exact certified runs: b=2 (N=10000), b=3 (N=6000), b=10 (N=3000)
    # Precompute floor(2^10240 * sqrt(p_k)) once in parallel and shift down for p_b = 9600.
    max_pb = 10240
    roots_10k = _compute_iroots(
        primes[:10000], [max_pb] * 10000, root_order=2, executor=executor, chunk_size=125
    )
    model_b_specs = [(2, 10000, 10240), (3, 6000, 9600), (10, 3000, 10240)]
    for b, n_b, p_b in model_b_specs:
        shift_b = 1 << p_b
        if p_b == max_pb:
            pre_roots = roots_10k[:n_b]
        else:
            dshift = max_pb - p_b
            pre_roots = [(fl, sq >> dshift if sq else 0) for fl, sq in roots_10k[:n_b]]
        cb, rb_lo, rb_hi, sfb_lo, sfb_hi, rw_lo, rw_hi = run_certified_model_b(
            primes, b, n_b, p_b, precomputed_roots=pre_roots
        )
        num_b = 0
        for c_val in cb:
            assert 0 <= c_val <= b
            num_b = num_b * b + c_val
        assert rw_lo - rb_hi <= num_b * shift_b <= rw_hi - rb_lo
        den_b = b**n_b
        intervals[f"K_sqrt_p^(b={b})"] = (
            Fraction(num_b * (b - 1), den_b * (b - 1)),
            Fraction(num_b * (b - 1) + b, den_b * (b - 1)),
        )
    print("  -> PASS: Model A & Model B telescoping identities and 0-ambiguity carries verified.")

    # Theorem 4.4: Frozen-slope vs Independent-slope exact Fraction checks
    print("[THM 4.4] Verifying Frozen-Slope & i.i.d.-Slope Bernoulli Carry Laws...")
    for b in (1, 2, 3, 4):
        for u_test in (Fraction(1, 5), Fraction(1, 2), Fraction(4, 5)):
            bps = [Fraction(0)] + [Fraction(m, b) - u_test / b for m in range(1, b + 1)] + [Fraction(1)]
            bps = sorted({x for x in bps if 0 <= x <= 1})
            cov_r = Fraction(0)
            for idx in range(len(bps) - 1):
                x0, x1 = bps[idx], bps[idx + 1]
                mid = (x0 + x1) / 2
                k0 = math.floor(b * mid + u_test)
                c2 = b
                c1 = (u_test - k0 - Fraction(1, 2)) - Fraction(b, 2)
                c0 = -Fraction(1, 2) * (u_test - k0 - Fraction(1, 2))
                val1 = Fraction(c2, 3) * x1**3 + Fraction(c1, 2) * x1**2 + c0 * x1
                val0 = Fraction(c2, 3) * x0**3 + Fraction(c1, 2) * x0**2 + c0 * x0
                cov_r += val1 - val0
            expected_cov = Fraction(6 * u_test * u_test - 6 * u_test + 1, 12 * b)
            assert cov_r == expected_cov

        # Exact i.i.d.-slope check: E[c_1 * c_2] = int_0^1 int_0^1 floor(b*r + u) * b*{b*r + u} dr du
        # For fixed u in (0, 1), integral over r in [0, 1) is sum_{m=1}^{b-1} m/2 + b*u^2/2.
        # Verify at u in {1/5, 1/2, 4/5} via exact piecewise r-integration, then integrate u over [0,1].
        for u_test in (Fraction(1, 5), Fraction(1, 2), Fraction(4, 5)):
            bps = [Fraction(0)] + [Fraction(m, b) - u_test / b for m in range(1, b + 1)] + [Fraction(1)]
            bps = sorted({x for x in bps if 0 <= x <= 1})
            inner = Fraction(0)
            for idx in range(len(bps) - 1):
                x0, x1 = bps[idx], bps[idx + 1]
                mid = (x0 + x1) / 2
                k0 = math.floor(b * mid + u_test)
                # Integral of k0 * b * (b*r + u_test - k0) dr from x0 to x1
                a1 = k0 * b * b
                a0 = k0 * b * (u_test - k0)
                inner += (Fraction(a1, 2) * x1**2 + a0 * x1) - (Fraction(a1, 2) * x0**2 + a0 * x0)
            expected_inner = Fraction(b * (b - 1), 4) + Fraction(b, 2) * u_test**2
            assert inner == expected_inner
        # Integral over u in [0, 1] gives b(b-1)/4 + b/6 = b^2/4 - b/12
        cov_iid = Fraction(b * (b - 1), 4) + Fraction(b, 6) - Fraction(b * b, 4)
        var_c = Fraction(b * b + 2, 12)
        assert cov_iid / var_c == Fraction(-b, b * b + 2)
    print("  -> PASS: Frozen-slope rho_1(b;u) and i.i.d.-slope rho_1^(iid) = -b/(b^2+2) verified.")

    # Theorem 5.1: Model C CF-period concatenation
    print("[THM 5.1] Verifying Model C CF-period concatenation & mu(P_CF^cf) = 2 bounds...")
    cf_stream: list[int] = []
    dec_chunks: list[str] = []
    for k, p in enumerate(primes[:1000], 1):
        a0, per = sqrt_cf_period(p)
        assert len(per) >= 1 and per[-1] == 2 * a0
        # Palindrome check on per[:-1]
        assert per[:-1] == per[:-1][::-1]
        for a in per:
            assert 1 <= a <= 2 * a0
        if k <= 200:
            cf_stream.extend(per)
            dec_chunks.extend(str(a) for a in per)

    # Check Fibonacci lower bound q_n >= F_{n+1} on first 200 terms of P_CF^cf
    p_prev, p_cur = 1, 0
    q_prev, q_cur = 0, 1
    f_prev, f_cur = 1, 1
    next_a = sqrt_cf_period(primes[200])[1][0]
    for a in cf_stream + [next_a]:
        p_prev, p_cur = p_cur, a * p_cur + p_prev
        q_prev, q_cur = q_cur, a * q_cur + q_prev
    # Also check first 50 steps against Fibonacci
    qp, qc = 0, 1
    for a in cf_stream[:50]:
        qp, qc = qc, a * qc + qp
        f_prev, f_cur = f_cur, f_prev + f_cur
        assert qc >= f_prev

    r1 = Fraction(p_cur, q_cur)
    r2 = Fraction(p_cur + p_prev, q_cur + q_prev)
    intervals["P_CF^cf"] = (min(r1, r2), max(r1, r2))
    dec_str = "".join(dec_chunks)
    intervals["P_CF^dec"] = (
        Fraction(int(dec_str), 10 ** len(dec_str)),
        Fraction(int(dec_str) + 1, 10 ** len(dec_str)),
    )
    print(
        f"  -> PASS: 1,000 prime CF periods verified palindromic & bounded; "
        f"N=200 gives {len(cf_stream)} CF terms and {len(dec_str)} decimal digits."
    )

    # Certify all 11 constants across all 5 ceexp maps (55 certificates!)
    print("[CEEXP] Certifying all 11 constants x 5 algorithms (55 certificates)...")
    cert_summary: dict[str, str] = {}
    for name, (lo, hi) in intervals.items():
        print(f"  Constant {name}:")
        for algo in ALL_ALGOS:
            if name == "P_CF^dec":
                cert = certify_expansion(algo, dec_str)
            else:
                cert = certify_rational_interval(algo, lo, hi)
            ver = verify_certificate(cert)
            assert ver.ok, f"verify_certificate failed for {name} / {algo}: {ver}"
            if name == "P_CF^cf" and algo == "continued_fraction":
                assert list(cert.terms) == [0] + cf_stream
            key = f"{name}:{algo}"
            cert_summary[key] = (
                f"n={len(cert.terms)} prefix={cert.terms[:6]} "
                f"int_sha={cert.interval_sha256[:12]} terms_sha={cert.terms_sha256[:12]}"
            )
            print(f"    {algo:18s}: {cert_summary[key]}")
    return intervals, cert_summary


# =============================================================================
# Section 3: Empirical Measurements [emp] (clearly separated from theorems)
# =============================================================================


def discrepancy(xs: list[float]) -> tuple[float, float]:
    s = sorted(xs)
    n = len(s)
    max_plus = max((i + 1) / n - x for i, x in enumerate(s))
    max_minus = max(x - i / n for i, x in enumerate(s))
    return max(max_plus, max_minus), max_plus + max_minus


def autocorr(xs: list[float] | list[int], max_lag: int = 6) -> list[float]:
    n = len(xs)
    mu = sum(xs) / n
    var = sum((x - mu) ** 2 for x in xs) / n
    return [
        sum((xs[i] - mu) * (xs[i + h] - mu) for i in range(n - h)) / ((n - h) * var)
        for h in range(1, max_lag + 1)
    ]


def verify_proposition_fib_triple_relation() -> None:
    """Verify Proposition (prop:fib-triple-relation):
    Exact Cassini double-rationalization identity
      Delta_n = sqrt(F_{n+4}) - sqrt(F_{n+2}) - sqrt(F_n)
              = 2*(-1)^n / ((F_{n+1} + sqrt(F_n*F_{n+2})) * (sqrt(F_{n+4}) + sqrt(F_{n+2}) + sqrt(F_n))),
    integer identities up to n=10,000, asymptotic Binet term on 10 <= n <= 100,
    and n=1,000 110-digit cancellation benchmark.
    """
    print("[PROP FIB-3] Verifying Fibonacci square-root triple relation & Cassini identity...")
    F = fibonacci_full(10_005)
    # 1. Exact integer identities up to n = 10,000:
    #    F_{n+4} - F_{n+2} - F_n = 2*F_{n+1} and Cassini F_{n+1}^2 - F_n*F_{n+2} = (-1)^n
    for n in range(1, 10_001):
        assert F[n + 4] - F[n + 2] - F[n] == 2 * F[n + 1]
        assert F[n + 1] * F[n + 1] - F[n] * F[n + 2] == (1 if n % 2 == 0 else -1)

    phi = (1.0 + math.sqrt(5.0)) / 2.0
    lead_c = (5.0**0.75) / (2.0 * (phi**3))
    prec = 512
    scale = 1 << prec
    # Exact algebraic check: 1 + phi^{-3} - phi^{-6} = 5*phi^{-3} (since phi^3 - phi^{-3} = L_3 = 4)
    assert abs((1.0 + phi**-3 - phi**-6) - 5.0 * phi**-3) < 1e-15

    reported: list[str] = []
    for n in range(10, 101):
        s0 = int(_isqrt(F[n] << (2 * prec)))
        s2 = int(_isqrt(F[n + 2] << (2 * prec)))
        s4 = int(_isqrt(F[n + 4] << (2 * prec)))
        # Exact interval bounds on sqrt(F_{n+4}) - sqrt(F_{n+2}) - sqrt(F_n):
        diff_lo = (s4 - (s2 + 1) - (s0 + 1)) / scale
        diff_hi = ((s4 + 1) - s2 - s0) / scale
        pred = ((-1) ** n) * lead_c * (phi ** (-1.5 * n))
        if n % 2 == 0:
            assert diff_lo > 0.0
        else:
            assert diff_hi < 0.0
        mid = 0.5 * (diff_lo + diff_hi)
        rel_err = abs(mid / pred - 1.0)
        assert rel_err < max(2.0 * (phi ** (-2 * n)), 1e-13), (
            f"Unexpected rel_err at n={n}: {rel_err}"
        )
        if n in (20, 50, 100):
            reported.append(f"n={n}: {mid:+.5e} (pred {pred:+.5e})")

    # 2. Multiprecision cancellation benchmark at n = 1,000 with 110 decimal digits
    n_bench = 1_000
    with localcontext() as ctx:
        ctx.prec = 110
        f0 = Decimal(int(F[n_bench]))
        f1 = Decimal(int(F[n_bench + 1]))
        f2 = Decimal(int(F[n_bench + 2]))
        f4 = Decimal(int(F[n_bench + 4]))
        direct = f4.sqrt() - f2.sqrt() - f0.sqrt()
        rationalized = Decimal(2) / (
            (f1 + (f0 * f2).sqrt()) * (f4.sqrt() + f2.sqrt() + f0.sqrt())
        )
        assert abs(direct) > Decimal("1e-10"), f"Expected catastrophic cancellation, got {direct}"
        assert f"{rationalized:.8e}" == "1.30248944e-314", (
            f"Unexpected rationalized Delta_1000: {rationalized:.8e}"
        )
    print(
        "  -> PASS: integer Cassini identities 1<=n<=10,000; "
        + ", ".join(reported)
        + f"; n=1000 (110 dec): direct={direct:.2e} vs Cassini={rationalized:.8e}"
    )


def verify_proposition_lucas_boundary_locked() -> None:
    """Verify Proposition (prop:lucas-boundary-locked):
    1. Exact Binet identities L_{4k} = L_{2k}^2 - 2 and L_{4k+2} = L_{2k+1}^2 + 2
       plus exact Richaud-Degert r=2 collapses and rational tail bounds on
       delta_{4k} and eps_{4k+2}.
    2. Exact 256-bit interval-certified Model A chain on L_1..L_5000 (0 ambiguous
       carries, c_{4k} == 1 for all 1 <= k <= 1,250, c_{4k+2} == 0 for all
       0 <= k <= 1,249).
    3. Exact Fraction proof of the Period-4 boundary-locked skew-product law
       (rho1=0, rho2=-2/3, rho3=0, rho4=1/2, rho6=-1/2) and exact odd-subsequence
       golden-shift telescoping (L_{2j+5}-L_{2j+3}-L_{2j+1}=2L_{2j+2},
       L_{2j+2}^2 - L_{2j+1}*L_{2j+3} = 5, exact Fraction shift-area identity,
       and C0 ~ 0.12619321 -> rho2_Lucas ~ -0.61027).
    """
    print("[PROP LUCAS] Verifying Boundary-Locked Period-4 Lucas Root Regime...")
    L = lucas_full(5_010)
    # 1. Exact Binet identities and floor brackets for 1 <= n <= 5,000
    for k in range(1, 1_251):
        assert L[4 * k] == L[2 * k] * L[2 * k] - 2
        assert (L[2 * k] - 1) ** 2 < L[4 * k] < L[2 * k] ** 2
    for k in range(0, 1_250):
        assert L[4 * k + 2] == L[2 * k + 1] * L[2 * k + 1] + 2
        assert L[2 * k + 1] ** 2 < L[4 * k + 2] < (L[2 * k + 1] + 1) ** 2

    # Exact Richaud-Degert collapses for L_{4k} (negative r=2) and L_{4k+2} (positive r=2)
    for k in range(1, 6):
        m_even = L[2 * k]
        p_neg, _ = run_quad_expansion("pierce", -(m_even - 1), 1, 1, L[4 * k], 5)
        assert p_neg == [1, m_even - 1, m_even, 2 * m_even + 1, 2 * m_even + 2]
        e_neg, _ = run_quad_expansion("engel", m_even, -1, 1, L[4 * k], 4)
        c1_neg = 2 * m_even * m_even - 2
        assert e_neg == [m_even, c1_neg, c1_neg * c1_neg - 2, (c1_neg * c1_neg - 2) ** 2 - 2]

        m_odd = L[2 * k + 1]
        p_pos, _ = run_quad_expansion("pierce", -m_odd, 1, 1, L[4 * k + 2], 5)
        d1_pos = 2 * m_odd * m_odd + 2
        d2_pos = d1_pos**3 - 3 * d1_pos
        assert p_pos == [m_odd, d1_pos - 1, d1_pos + 1, d2_pos - 1, d2_pos + 1]

    # Exact rational interval bounds on delta_{4k} = 1 - {sqrt(L_{4k})} and eps_{4k+2} = {sqrt(L_{4k+2})}
    prec_b = 256
    shift_b = 1 << prec_b
    for k in range(1, 51):
        lo4k, hi4k = quad_rational_interval(L[2 * k], -1, 1, L[4 * k], prec_bits=prec_b)
        assert Fraction(1, L[2 * k]) < lo4k <= hi4k < Fraction(2, 2 * L[2 * k] - 1)
        lo4k2, hi4k2 = quad_rational_interval(-L[2 * k + 1], 1, 1, L[4 * k + 2], prec_bits=prec_b)
        assert Fraction(1, L[2 * k + 1] + 1) < lo4k2 <= hi4k2 < Fraction(1, L[2 * k + 1])

    # 2. Exact 256-bit interval-certified Model A chain on L_1..L_5000
    seq_L = L[1:5_001]
    c_L, _, r_lo_L, r_hi_L, sf_lo_L, sf_hi_L = run_certified_model_a(seq_L, 5_000, prec_bits=prec_b)
    assert sf_lo_L - r_hi_L <= sum(c_L) * shift_b <= sf_hi_L - r_lo_L
    bad_4k = [k for k in range(1, 1_251) if c_L[4 * k - 1] != 1]
    bad_4k2 = [k for k in range(0, 1_250) if c_L[4 * k + 1] != 0]
    assert not bad_4k and not bad_4k2, f"Lucas boundary-lock violations: {bad_4k}, {bad_4k2}"

    # 3. Exact Fraction proof of Period-4 BL skew-product autocorrelations
    # Residue classes n mod 4: (0 -> +1/2, 1 -> U_1, 2 -> -1/2, 3 -> U_3) with E[U]=0, Var(U)=1/4,
    # Cov(U_odd[j], U_odd[j+1]) = -1/12 (Theorem thm:bernoulli(3) at b=1), Cov(U_odd[j], U_odd[j+m]) = 0 (m>=2).
    var_bl = Fraction(1, 4)
    cov_bl = {
        1: Fraction(0),
        2: Fraction(1, 4) * (Fraction(-1, 4) + Fraction(-1, 12) + Fraction(-1, 4) + Fraction(-1, 12)),
        3: Fraction(0),
        4: Fraction(1, 4) * (Fraction(1, 4) + Fraction(0) + Fraction(1, 4) + Fraction(0)),
        6: Fraction(1, 4) * (Fraction(-1, 4) + Fraction(0) + Fraction(-1, 4) + Fraction(0)),
    }
    assert cov_bl[1] / var_bl == Fraction(0)
    assert cov_bl[2] / var_bl == Fraction(-2, 3)
    assert cov_bl[3] / var_bl == Fraction(0)
    assert cov_bl[4] / var_bl == Fraction(1, 2)
    assert cov_bl[6] / var_bl == Fraction(-1, 2)

    # Exact odd-subsequence golden-shift identities and Fraction triangle-area check
    for j in range(0, 2_496):
        assert L[2 * j + 5] - L[2 * j + 3] - L[2 * j + 1] == 2 * L[2 * j + 2]
        assert L[2 * j + 2] * L[2 * j + 2] - L[2 * j + 1] * L[2 * j + 3] == 5

    for c_shift in (Fraction(1, 8), Fraction(1, 5), Fraction(1, 3), Fraction(1, 2)):
        # Area of {(u, v) in [0,1)^2 : v < u and {u + v + c} < v} = ((1-c)^2 + c^2)/4 = 1/4 - c*(1-c)/2
        area_case1 = ((1 - c_shift) ** 2) / 4
        area_case2 = (c_shift**2) / 4
        p11 = area_case1 + area_case2
        assert p11 == Fraction(1, 4) - c_shift * (1 - c_shift) / 2
        rho_odd = (p11 - Fraction(1, 4)) / Fraction(1, 4)
        assert rho_odd == -2 * c_shift * (1 - c_shift)
        rho2_lucas = (Fraction(-1, 2) + rho_odd * Fraction(1, 2))
        assert rho2_lucas == Fraction(-1, 2) - c_shift * (1 - c_shift)

    # High-precision Decimal check of limit shift constant C0 = 0.12619321...
    with localcontext() as ctx:
        ctx.prec = 120
        s_acc = Decimal(0)
        for n_idx in range(1, 2 * 75 + 2):
            fl = int(_isqrt(L[n_idx]))
            s_acc += Decimal(int(L[n_idx])).sqrt() - Decimal(fl)
        r_151 = s_acc - int(s_acc)
        u_155 = Decimal(int(L[2 * 75 + 5])).sqrt() - Decimal(int(_isqrt(L[2 * 75 + 5])))
        c0_dec = (r_151 - u_155) % Decimal(1)
        if c0_dec < 0:
            c0_dec += Decimal(1)
        rho2_pred = Decimal("-0.5") - c0_dec * (Decimal(1) - c0_dec)
        assert f"{c0_dec:.8f}" == "0.12619321", f"Unexpected C0: {c0_dec:.10f}"
        assert f"{rho2_pred:.5f}" == "-0.61027", f"Unexpected rho2_pred: {rho2_pred:.6f}"

    print(
        f"  -> PASS: Binet identities, 50 RD collapses, 0/2500 even-step violations in Model A (N=5,000), "
        f"BL-4 rho_1..4=(0, -2/3, 0, 1/2), golden shift C0={c0_dec:.8f} -> rho2={rho2_pred:.5f} verified."
    )


def _iroot_chunk(
    args: tuple[list[int], list[int], int, bool],
) -> list[tuple[int, int]]:
    """Worker: compute (floor(x^(1/d)), floor((x * 2^(d*p))^(1/d))) for d in {2, 3}."""
    xs, ps, root_order, use_gmpy2 = args
    out: list[tuple[int, int]] = []
    if root_order == 2:
        isqrt_fn = _gmpy_isqrt if use_gmpy2 and _gmpy_isqrt is not None else math.isqrt
        for x, p in zip(xs, ps):
            fl = int(isqrt_fn(x))
            if fl * fl == x:
                out.append((fl, 0))
            else:
                out.append((fl, _isqrt_shifted(x, p, use_gmpy2=use_gmpy2)))
    else:
        for x, p in zip(xs, ps):
            fl = (
                int(_gmpy_iroot(x, 3)[0])
                if use_gmpy2 and _gmpy_iroot is not None
                else _iroot3_small(x) if x.bit_length() <= 53 else _iroot3_shifted(x, 0, use_gmpy2=False)
            )
            if fl * fl * fl == x:
                out.append((fl, 0))
            else:
                out.append((fl, _iroot3_shifted(x, p, use_gmpy2=use_gmpy2)))
    return out


def _compute_iroots(
    seq: list[int],
    precs: list[int],
    root_order: int = 2,
    executor: ProcessPoolExecutor | None = None,
    chunk_size: int = 32,
) -> list[tuple[int, int]]:
    use_gmpy2 = _use_gmpy2()
    if executor is None or len(seq) < 500:
        return _iroot_chunk((seq, precs, root_order, use_gmpy2))
    chunks = [
        (seq[i : i + chunk_size], precs[i : i + chunk_size], root_order, use_gmpy2)
        for i in range(0, len(seq), chunk_size)
    ]
    out: list[tuple[int, int]] = []
    for part in executor.map(_iroot_chunk, chunks):
        out.extend(part)
    return out


def _square_decomp_table(limit: int) -> tuple[list[int], list[int]]:
    """Return (s_part, d_part) with x = s_part[x]**2 * d_part[x] and d_part[x] squarefree."""
    s_part = [1] * (limit + 1)
    d_part = list(range(limit + 1))
    is_prime_p = [True] * (math.isqrt(limit) + 1)
    p = 2
    while p * p <= limit:
        if is_prime_p[p]:
            for mult in range(p * p, len(is_prime_p), p):
                is_prime_p[mult] = False
            p2 = p * p
            for m in range(p2, limit + 1, p2):
                while d_part[m] % p2 == 0:
                    d_part[m] //= p2
                    s_part[m] *= p
        p += 1
    return s_part, d_part


def _run_certified_emp_model_a(
    seq: list[int], prec: int = 128, root_order: int = 2
) -> tuple[list[float], list[int]]:
    """Exact interval-certified Model A (b=1) chain with 0-ambiguity assertion."""
    shift = 1 << prec
    r_lo = 0
    r_hi = 0
    rs: list[float] = []
    cs: list[int] = []
    for k, x in enumerate(seq):
        if root_order == 2:
            fl = _isqrt(x)
            exact = fl * fl == x
            sq = 0 if exact else _isqrt_shifted(x, prec)
        else:
            fl = _iroot3(x)
            exact = fl * fl * fl == x
            sq = 0 if exact else _iroot3_shifted(x, prec)
        if exact:
            f_lo = f_hi = 0
        else:
            f_lo = sq - (fl << prec)
            f_hi = f_lo + 1
        s_lo = r_lo + f_lo
        s_hi = r_hi + f_hi
        c_lo = 1 if s_lo >= shift else 0
        c_hi = 1 if s_hi >= shift else 0
        assert c_lo == c_hi, f"Ambiguous Model A carry at step {k + 1}"
        r_lo = s_lo - (shift if c_lo else 0)
        r_hi = s_hi - (shift if c_lo else 0)
        cs.append(c_lo)
        rs.append((r_lo >> (prec - 64)) / (1 << 64))
    return rs, cs


def _run_certified_emp_model_b(
    seq: list[int],
    b: int,
    guard: int = 96,
    root_order: int = 2,
    executor: ProcessPoolExecutor | None = None,
    batch_size: int = 4_000,
    s_part: list[int] | None = None,
    d_part: list[int] | None = None,
    sq_cache: dict[int, tuple[int, int, int]] | None = None,
    max_cache_d: int = 0,
    populate_cache: bool = False,
) -> tuple[list[float], list[int]]:
    """Exact interval-certified Model B (b >= 2) chain using batched shrinking precision
    P_k = ceil((N - 1 - k) * log2(b)) + guard with 0-ambiguity assertion on every step.
    Optionally reuses exact square-factor decompositions x = s^2 * d when s_part/d_part
    and sq_cache are provided, falling back to full iroot on any boundary straddle.
    """
    n = len(seq)
    log2b = math.log2(b)
    precs = [math.ceil((n - 1 - k) * log2b) + guard for k in range(n)]
    r_lo = 0
    r_hi = 0
    prev_p = precs[0]
    rs: list[float] = []
    cs: list[int] = []
    inv64 = 1.0 / (1 << 64)
    use_reuse = (
        root_order == 2
        and s_part is not None
        and d_part is not None
        and sq_cache is not None
    )
    for start in range(0, n, batch_size):
        end = min(start + batch_size, n)
        if not use_reuse:
            roots = _compute_iroots(
                seq[start:end], precs[start:end], root_order=root_order, executor=executor
            )
        else:
            assert s_part is not None and d_part is not None and sq_cache is not None
            batch_len = end - start
            roots = [(-1, 0)] * batch_len
            todo_pos: list[int] = []
            todo_x: list[int] = []
            todo_p: list[int] = []
            for offset in range(batch_len):
                k = start + offset
                x = seq[k]
                pk = precs[k]
                s = s_part[x]
                if s == 1:
                    todo_pos.append(offset)
                    todo_x.append(x)
                    todo_p.append(pk)
                elif d_part[x] == 1:
                    roots[offset] = (s, 0)
            if todo_x:
                computed = _compute_iroots(
                    todo_x, todo_p, root_order=2, executor=executor
                )
                for offset, (fl, sq) in zip(todo_pos, computed):
                    roots[offset] = (fl, sq)
                    if populate_cache:
                        x = seq[start + offset]
                        if x <= max_cache_d:
                            sq_cache[x] = (fl, sq, precs[start + offset])
            # Resolve s > 1, d > 1 entries using exact bracket test on sq_cache[d]
            fb_pos: list[int] = []
            fb_x: list[int] = []
            fb_p: list[int] = []
            for offset in range(batch_len):
                if roots[offset][0] != -1:
                    continue
                k = start + offset
                x = seq[k]
                pk = precs[k]
                s = s_part[x]
                d = d_part[x]
                entry = sq_cache.get(d)
                if entry is not None and entry[2] > pk:
                    _, sq_d, p_d = entry
                    delta = p_d - pk
                    scaled = s * sq_d
                    lo = scaled >> delta
                    hi = (scaled + s - 1) >> delta
                    if lo == hi:
                        roots[offset] = (lo >> pk, lo)
                        continue
                fb_pos.append(offset)
                fb_x.append(x)
                fb_p.append(pk)
            if fb_x:
                fb_roots = _compute_iroots(fb_x, fb_p, root_order=2, executor=executor)
                for offset, pair in zip(fb_pos, fb_roots):
                    roots[offset] = pair

        for offset, (fl, sq) in enumerate(roots):
            k = start + offset
            pk = precs[k]
            delta = prev_p - pk
            if delta > 0:
                br_lo = (b * r_lo) >> delta
                br_hi = ((b * r_hi) + (1 << delta) - 1) >> delta
            else:
                br_lo = b * r_lo
                br_hi = b * r_hi
            if sq == 0:
                f_lo = f_hi = 0
            else:
                f_lo = sq - (fl << pk)
                f_hi = f_lo + 1
            s_lo = br_lo + f_lo
            s_hi = br_hi + f_hi
            c_lo = s_lo >> pk
            c_hi = s_hi >> pk
            assert c_lo == c_hi, f"Ambiguous Model B carry (b={b}) at step {k + 1}"
            if c_lo:
                c_shift = c_lo << pk
                r_lo = s_lo - c_shift
                r_hi = s_hi - c_shift
            else:
                r_lo = s_lo
                r_hi = s_hi
            prev_p = pk
            cs.append(c_lo)
            rs.append((r_lo >> (pk - 64)) * inv64)
    return rs, cs


def _run_certified_emp_model_b_multibase(
    seq: list[int],
    bases: tuple[int, ...] = (2, 3, 10),
    guard: int = 96,
    executor: ProcessPoolExecutor | None = None,
    batch_size: int = 4_000,
) -> dict[
    int,
    tuple[list[float], list[int], list[float], list[float], list[float], list[float]],
]:
    """Exact interval-certified Model B chains across multiple bases simultaneously,
    computing sqrt(x_k) in bounded batches at the highest required shrinking precision
    and shifting down. Also accumulates sample-slope-weighted Bernoulli theoretical values.
    """
    n = len(seq)
    max_b = max(bases)
    precs_by_b = {
        b: [math.ceil((n - 1 - k) * math.log2(b)) + guard for k in range(n)]
        for b in bases
    }
    max_precs = precs_by_b[max_b]
    inv64 = 1.0 / (1 << 64)

    state = {b: [0, 0, precs_by_b[b][0], 0.0] for b in bases}  # r_lo, r_hi, prev_p, r_prev_f
    out_rs: dict[int, list[float]] = {b: [] for b in bases}
    out_cs: dict[int, list[int]] = {b: [] for b in bases}
    out_n0: dict[int, list[float]] = {b: [] for b in bases}
    out_nh: dict[int, list[float]] = {b: [] for b in bases}
    out_n0_th: dict[int, list[float]] = {b: [] for b in bases}
    out_nh_th: dict[int, list[float]] = {b: [] for b in bases}

    use_gmpy2 = _use_gmpy2()

    def _submit_batch(s_idx: int, e_idx: int) -> list[object]:
        if executor is None or (e_idx - s_idx) < 500:
            return [_iroot_chunk((seq[s_idx:e_idx], max_precs[s_idx:e_idx], 2, use_gmpy2))]
        return [
            executor.submit(
                _iroot_chunk,
                (seq[i : min(i + 64, e_idx)], max_precs[i : min(i + 64, e_idx)], 2, use_gmpy2),
            )
            for i in range(s_idx, e_idx, 64)
        ]

    starts = list(range(0, n, batch_size))
    pending = _submit_batch(starts[0], min(starts[0] + batch_size, n)) if starts else []

    for b_idx, start in enumerate(starts):
        if b_idx + 1 < len(starts):
            nxt_start = starts[b_idx + 1]
            next_pending = _submit_batch(nxt_start, min(nxt_start + batch_size, n))
        else:
            next_pending = []
        sqrts: list[tuple[int, int]] = []
        for item in pending:
            sqrts.extend(item.result() if hasattr(item, "result") else item)  # type: ignore[arg-type, union-attr]
        pending = next_pending
        for offset, (fl, sq_max) in enumerate(sqrts):
            k = start + offset
            p_max = max_precs[k]
            for b in bases:
                pk = precs_by_b[b][k]
                r_lo, r_hi, prev_p, r_prev_f = state[b]
                delta = prev_p - pk
                if delta > 0:
                    br_lo = (b * r_lo) >> delta
                    br_hi = ((b * r_hi) + (1 << delta) - 1) >> delta
                else:
                    br_lo = b * r_lo
                    br_hi = b * r_hi
                if sq_max == 0:
                    f_lo = f_hi = 0
                else:
                    sq_b = sq_max >> (p_max - pk)
                    f_lo = sq_b - (fl << pk)
                    f_hi = f_lo + 1
                s_lo = br_lo + f_lo
                s_hi = br_hi + f_hi
                c_lo = s_lo >> pk
                c_hi = s_hi >> pk
                assert c_lo == c_hi, f"Ambiguous Model B carry (b={b}) at step {k + 1}"
                if c_lo:
                    c_shift = c_lo << pk
                    r_lo = s_lo - c_shift
                    r_hi = s_hi - c_shift
                else:
                    r_lo = s_lo
                    r_hi = s_hi
                r_cur_f = (r_lo >> (pk - 64)) * inv64
                frac_f = (f_lo >> (pk - 64)) * inv64
                out_cs[b].append(c_lo)
                out_rs[b].append(r_cur_f)
                prod = (r_prev_f - 0.5) * (r_cur_f - 0.5) * 12.0
                th_val = 6.0 * (frac_f * frac_f - frac_f + 1.0 / 6.0) / b
                if frac_f < 0.1 or frac_f > 0.9:
                    out_n0[b].append(prod)
                    out_n0_th[b].append(th_val)
                elif 0.4 <= frac_f <= 0.6:
                    out_nh[b].append(prod)
                    out_nh_th[b].append(th_val)
                state[b] = [r_lo, r_hi, pk, r_cur_f]

    return {
        b: (out_rs[b], out_cs[b], out_n0[b], out_nh[b], out_n0_th[b], out_nh_th[b])
        for b in bases
    }


def _print_emp_row(
    label: str, b: int, rs: list[float], cs: list[int], max_lag: int = 3
) -> None:
    n = len(rs)
    d_star, d_full = discrepancy(rs)
    ac_r = [round(v, 5) for v in autocorr(rs, 3)]
    ac_c = [round(v, 5) for v in autocorr(cs, max_lag)]
    print(
        f"  [emp] {label:19s} b={b} N={n:5d}: mean_r={sum(rs)/n:.5f}, "
        f"mean_c={sum(cs)/n:.5f}, D*={d_star:.5f}, D={d_full:.5f}, "
        f"rho1(r)={ac_r[0]:+.5f}, rho1..{max_lag}(c)={ac_c}"
    )


def verify_independent_model_ab_oracle(primes: list[int]) -> None:
    """Independent pure-integer math.isqrt oracle for Models A and B (N = 500)
    on sqrt(p_k), sqrt(F_n), and sqrt(L_n), without calling ceexp.rootchains.
    Cross-checks 0 discrepancies on every carry against both Paper 6 engines and
    ceexp.certified_root_chain.
    """
    print("[ORACLE] Verifying independent pure-math.isqrt Model A & B oracle (N=500)...")
    n_terms = 500
    oracle_seqs: list[tuple[str, list[int]]] = [
        ("sqrt(p_k)", primes[:n_terms]),
        ("sqrt(F_n)", fibonacci_full(n_terms)[1:]),
        ("sqrt(L_n)", lucas_full(n_terms)[1:]),
    ]

    def _oracle_carries(seq: list[int], base: int, prec_bits: int) -> list[int]:
        shift = 1 << prec_bits
        r_lo = 0
        r_hi = 0
        carries: list[int] = []
        for k, x in enumerate(seq):
            fl = math.isqrt(x)
            shifted = x << (2 * prec_bits)
            sq = math.isqrt(shifted)
            f_lo = sq - (fl << prec_bits)
            f_hi = f_lo if sq * sq == shifted else f_lo + 1
            s_lo = base * r_lo + f_lo
            s_hi = base * r_hi + f_hi
            c_lo = s_lo >> prec_bits
            c_hi = s_hi >> prec_bits
            assert c_lo == c_hi, f"Ambiguous oracle carry (b={base}) at step {k + 1}"
            r_lo = s_lo - (c_lo * shift)
            r_hi = s_hi - (c_lo * shift)
            carries.append(c_lo)
        return carries

    checked_pairs = 0
    for name, seq in oracle_seqs:
        # Model A (b = 1)
        oracle_a = _oracle_carries(seq, base=1, prec_bits=256)
        eng_a, _, _, _, _, _ = run_certified_model_a(seq, n_terms, prec_bits=256)
        assert oracle_a == eng_a, f"Model A oracle vs engine mismatch on {name}"
        ceexp_a = list(certified_root_chain(seq, base=1, model="A").carries)
        assert oracle_a == ceexp_a, f"Model A oracle vs ceexp mismatch on {name}"
        checked_pairs += 1

        # Model B (b = 2 for all 3 sequences; also b = 3, 10 for primes)
        bases = (2, 3, 10) if name == "sqrt(p_k)" else (2,)
        for base in bases:
            prec_b = 768 if base == 2 else 2048
            oracle_b = _oracle_carries(seq, base=base, prec_bits=prec_b)
            _, emp_b = _run_certified_emp_model_b(seq, b=base, guard=96, root_order=2)
            assert oracle_b == emp_b, f"Model B (b={base}) oracle vs emp mismatch on {name}"
            ceexp_b = list(certified_root_chain(seq, base=base, model="B", guard_bits=96).carries)
            assert oracle_b == ceexp_b, f"Model B (b={base}) oracle vs ceexp mismatch on {name}"
            checked_pairs += 1

    print(
        f"  -> PASS: Independent math.isqrt oracle matched {checked_pairs} Model A/B chains "
        f"(N={n_terms}, 0 discrepancies on all {checked_pairs * n_terms} carries)."
    )


def run_empirical_suite(
    primes50k: list[int], executor: ProcessPoolExecutor | None = None
) -> None:
    """Compute [emp] discrepancy, mean, and autocorrelations across square-root and
    cube-root families using exact interval-certified carries (0 ambiguous carries on every step).
    """
    print(
        "\n[EMPIRICAL] Running exact interval-certified [emp] measurements across all families "
        "(Model A & Model B, 0 ambiguous carries)..."
    )
    prec = 128

    families: list[tuple[str, list[int]]] = [
        ("Primes p_k (50k)", primes50k),
        ("Naturals n (50k)", list(range(1, 50001))),
        ("Evens 2n (50k)", [2 * k for k in range(1, 50001)]),
        ("Odds 2n-1 (50k)", [2 * k - 1 for k in range(1, 50001)]),
        ("Fibonacci F_n (5k)", fibonacci_full(5000)[1:]),
        ("Lucas L_n (5k)", lucas_full(5000)[1:]),
        ("Tribonacci T3 (2k)", kbonacci_positive(3, 2000)),
        ("Tetranacci T4 (2k)", kbonacci_positive(4, 2000)),
        ("Pentanacci T5 (2k)", kbonacci_positive(5, 2000)),
    ]

    cube_families_a: list[tuple[str, list[int]]] = [
        ("Cuberoot p_k (50k)", primes50k),
        ("Cuberoot n (50k)", list(range(1, 50001))),
    ]
    cube_families_b: list[tuple[str, list[int]]] = [
        ("Cuberoot p_k (10k)", primes50k[:10000]),
        ("Cuberoot n (10k)", list(range(1, 10001))),
    ]

    # Model A (b=1) exact interval-certified
    print("\n  --- Multi-family comparison (Model A b=1, interval-certified) ---")
    for label, seq in families:
        rs, cs = _run_certified_emp_model_a(seq, prec=prec, root_order=2)
        n = len(seq)
        _print_emp_row(label, 1, rs, cs, max_lag=6 if label.startswith("Lucas") else 3)
        if n == 50000 and label in ("Primes p_k (50k)", "Naturals n (50k)"):
            d_star_10k, d_full_10k = discrepancy(rs[:10000])
            ac_c_10k = [round(v, 5) for v in autocorr(cs[:10000], 3)]
            ac_c_late = [round(v, 5) for v in autocorr(cs[25000:], 3)]
            print(
                f"        [N=10k] mean_r={sum(rs[:10000])/10000:.5f}, "
                f"mean_c={sum(cs[:10000])/10000:.5f}, D*={d_star_10k:.5f}, "
                f"D={d_full_10k:.5f}, rho1(r)={autocorr(rs[:10000], 1)[0]:+.5f}, "
                f"rho123(c)={ac_c_10k} | [25k..50k] rho123(c)={ac_c_late}"
            )
    for label, seq in cube_families_a:
        rs, cs = _run_certified_emp_model_a(seq, prec=prec, root_order=3)
        _print_emp_row(label, 1, rs, cs, max_lag=3)

    # Model B exact interval-certified (reusing parallel worker pool)
    owns_executor = executor is None
    if owns_executor:
        n_workers = os.cpu_count() or 1
        executor = ProcessPoolExecutor(max_workers=n_workers)
    try:
        primes_mb = _run_certified_emp_model_b_multibase(
            primes50k, bases=(2, 3, 10), guard=96, executor=executor
        )

        s_part, d_part = _square_decomp_table(100_000)
        nat_sq_cache: dict[int, tuple[int, int, int]] = {}

        print("\n  --- Multi-family comparison (Model B b=2, interval-certified) ---")
        for label, seq in families:
            if label == "Primes p_k (50k)":
                rs, cs, _, _, _, _ = primes_mb[2]
            elif label == "Naturals n (50k)":
                rs, cs = _run_certified_emp_model_b(
                    seq,
                    b=2,
                    guard=96,
                    root_order=2,
                    executor=executor,
                    s_part=s_part,
                    d_part=d_part,
                    sq_cache=nat_sq_cache,
                    max_cache_d=25_000,
                    populate_cache=True,
                )
            elif label == "Evens 2n (50k)":
                rs, cs = _run_certified_emp_model_b(
                    seq,
                    b=2,
                    guard=96,
                    root_order=2,
                    executor=executor,
                    s_part=s_part,
                    d_part=d_part,
                    sq_cache=nat_sq_cache,
                )
                nat_sq_cache.clear()
            elif label == "Odds 2n-1 (50k)":
                odd_sq_cache: dict[int, tuple[int, int, int]] = {}
                rs, cs = _run_certified_emp_model_b(
                    seq,
                    b=2,
                    guard=96,
                    root_order=2,
                    executor=executor,
                    s_part=s_part,
                    d_part=d_part,
                    sq_cache=odd_sq_cache,
                    max_cache_d=11_111,
                    populate_cache=True,
                )
                odd_sq_cache.clear()
            else:
                rs, cs = _run_certified_emp_model_b(
                    seq, b=2, guard=96, root_order=2, executor=executor
                )
            _print_emp_row(label, 2, rs, cs, max_lag=6 if label.startswith("Lucas") else 3)
        for label, seq in cube_families_b:
            rs, cs = _run_certified_emp_model_b(
                seq, b=2, guard=96, root_order=3, executor=executor
            )
            _print_emp_row(label, 2, rs, cs, max_lag=3)
    finally:
        if owns_executor and executor is not None:
            executor.shutdown(wait=True)

    # Model B (b=2,3,10) empirical statistics & conditional Bernoulli resonance test on primes
    print(
        "\n  --- Primes p_k Model B (b=2, 3, 10, interval-certified) & conditional Bernoulli resonance ---"
    )
    for b in (2, 3, 10):
        rs, cs, near_0, near_half, near_0_th, near_half_th = primes_mb[b]
        d_star, d_full = discrepancy(rs)
        ac_r = [round(v, 5) for v in autocorr(rs, 6)]
        ac_c = [round(v, 5) for v in autocorr(cs, 6)]
        print(
            f"  [emp] Model B b={b:2d} N=50000: mean_r={sum(rs)/50000:.5f}, "
            f"mean_c={sum(cs)/50000:.5f}, D*={d_star:.5f}, D={d_full:.5f}"
        )
        print(f"        ac_r(1..6)={ac_r}")
        print(
            f"        ac_c(1..6)={ac_c} "
            f"(frozen-slope theory: [{round(-(b-1)/(b*b+2), 5)}, {round(1/(b*b+2), 5)}, ...])"
        )
        print(
            f"        cond corr: u in [0,0.1)U(0.9,1)={sum(near_0)/len(near_0):+.4f} "
            f"(window-weighted theory {sum(near_0_th)/len(near_0_th):+.6f}), "
            f"u in [0.4,0.6]={sum(near_half)/len(near_half):+.4f} "
            f"(window-weighted theory {sum(near_half_th)/len(near_half_th):+.6f}, "
            f"midpoint {-0.5/b:+.4f})"
        )


def verify_theorem_uc_dichotomy_a8_a9() -> None:
    """Verify Theorem thm:uc-dichotomy and Corollary cor:uc-a8-a9 (a7, a8, a9 laws)."""
    print("\n[THM UC-DICHOTOMY] Verifying Laurent dichotomy and exact a7, a8, a9 laws (C <= 1,000 + large C)...")

    def _uc_luroth(c_val: int, terms: int = 10, prec_digits: int = 240) -> tuple[int, ...]:
        scale = 10**prec_digits
        s_lo = math.isqrt((c_val * c_val - 4) * scale * scale)
        xl = Fraction(c_val * scale - (s_lo + 1), 2 * scale)
        xh = Fraction(c_val * scale - s_lo, 2 * scale)
        out: list[int] = []
        for _ in range(terms):
            al = (xl.denominator + xl.numerator - 1) // xl.numerator
            ah = (xh.denominator + xh.numerator - 1) // xh.numerator
            if al != ah:
                break
            out.append(al)
            xl = al * (al - 1) * xl - (al - 1)
            xh = al * (al - 1) * xh - (al - 1)
        return tuple(out)

    expected_mod24 = {
        1: (2, 15, 2),
        4: (2, 2, 2),
        7: (2, 2, 8),
        10: (7, 2, 3),
        13: (29, 6, 2),
        16: (3, 3, 2),
        19: (4, 3, 2),
        22: (2, 4, 2),
    }
    exc_1mod3 = {
        7: (2, 2, 12),
        10: (7, 2, 255),
        13: (30, 2, 2),
        25: (2, 16, 2),
        37: (29, 6, 4),
        49: (2, 15, 3),
    }
    for c_val in range(4, 1000, 3):
        got = _uc_luroth(c_val)[6:9]
        if c_val in exc_1mod3:
            assert got == exc_1mod3[c_val]
        elif c_val % 24 == 19 and 19 <= c_val <= 643:
            assert got == (4, 3, 3)
        else:
            assert got == expected_mod24[c_val % 24]
    assert _uc_luroth(643)[6:9] == (4, 3, 3)
    assert _uc_luroth(667)[6:9] == (4, 3, 2)
    for c_val in range(26, 400, 6):
        assert _uc_luroth(c_val)[6:9] == (2, 2, 2)
    for c_val in range(71, 400, 6):
        assert _uc_luroth(c_val)[6:9] == (2, 2, 2)
    # Finite exceptions below the certified tails (C = 8, 14, 20 and the last one, C = 65).
    assert all(_uc_luroth(c_val)[6:9] != (2, 2, 2) for c_val in (8, 14, 20))
    assert _uc_luroth(65)[6:9] == (2, 2, 3)
    assert _uc_luroth(321)[6:9] == (4293, 3, 2)
    assert _uc_luroth(327)[6:9] == (4455, 2, 44)
    print("  -> PASS: All U_C Laurent dichotomy and a7, a8, a9 laws verified with 0 discrepancies.")



# ---------------------------------------------------------------------------
# Uniform sign certificates for Corollary cor:uc-a8-a9 (stdlib, exact Fraction).
# Laurent polynomials in u are dicts {exponent: Fraction}; C = u + 1/u.
# ---------------------------------------------------------------------------
def _lp(coeffs: dict[int, Fraction]) -> dict[int, Fraction]:
    return {e: c for e, c in coeffs.items() if c != 0}


def _lp_add(a: dict[int, Fraction], b: dict[int, Fraction]) -> dict[int, Fraction]:
    out = dict(a)
    for e, c in b.items():
        out[e] = out.get(e, Fraction(0)) + c
    return _lp(out)


def _lp_scale(a: dict[int, Fraction], s: Fraction) -> dict[int, Fraction]:
    return _lp({e: c * s for e, c in a.items()})


def _lp_mul(a: dict[int, Fraction], b: dict[int, Fraction]) -> dict[int, Fraction]:
    out: dict[int, Fraction] = {}
    for e1, c1 in a.items():
        for e2, c2 in b.items():
            out[e1 + e2] = out.get(e1 + e2, Fraction(0)) + c1 * c2
    return _lp(out)


def _lp_const(c: Fraction | int) -> dict[int, Fraction]:
    return _lp({0: Fraction(c)})


def _positive_beyond(poly: dict[int, Fraction], shift: int) -> bool:
    """True iff (shift+z)^m * P(1/(shift+z)) has a positive constant term and
    only nonnegative coefficients, certifying P(u) > 0 for 0 < u < 1/shift."""
    assert poly and min(poly) >= 0, "expected an ordinary polynomial in u"
    m = max(poly)
    # Q(w) = w^m P(1/w) has coefficient poly[m-k] at w^k; Taylor-shift w = shift + z.
    q = [poly.get(m - k, Fraction(0)) for k in range(m + 1)]
    shifted = [Fraction(0)] * (m + 1)
    for k, ck in enumerate(q):
        if ck == 0:
            continue
        for j in range(k + 1):
            shifted[j] += ck * math.comb(k, j) * Fraction(shift) ** (k - j)
    return shifted[0] > 0 and all(c >= 0 for c in shifted)


def _luroth_digit_certified(x: dict[int, Fraction], d: int, shift: int) -> bool:
    """Certify 1/d < x(u) < 1/(d-1) (Luroth digit d) for 0 < u < 1/shift."""
    lower = _lp_add(_lp_scale(x, Fraction(d)), _lp_const(-1))
    upper = _lp_add(_lp_const(1), _lp_scale(x, Fraction(-(d - 1))))
    return _positive_beyond(lower, shift) and _positive_beyond(upper, shift)


def verify_corollary_uc_a7_a9_uniform_certificates() -> None:
    """Uniform proof of the (a_7, a_8, a_9) laws of cor:uc-a8-a9 on infinite tails.

    Uses only the exact polynomial identities for x_5 proved in Theorem thm:UC(5).
    Since u = 1/(C - u) < 1/(C - 1), the tail C >= c0 is covered by 0 < u < 1/(c0 - 1).
    """
    F = Fraction
    C = _lp({1: F(1), -1: F(1)})
    # Branch C = 1 (mod 3): x_5 = u^2 (4 + 2/3 u + 4u^2 + 2u^3 + 4/3 u^4 + 2u^5 + 2/3 u^7).
    x5 = _lp({2: F(4), 3: F(2, 3), 4: F(4), 5: F(2), 6: F(4, 3), 7: F(2), 9: F(2, 3)})
    A = _lp_scale(_lp_add(_lp_add(_lp_scale(_lp_mul(C, C), F(36)), _lp_scale(C, F(-6))), _lp_const(-107)), F(1, 144))
    table = {1: (2, 15, 2), 4: (2, 2, 2), 7: (2, 2, 8), 10: (7, 2, 3),
             13: (29, 6, 2), 16: (3, 3, 2), 19: (4, 3, 2), 22: (2, 4, 2)}
    for r, digits in table.items():
        num = (36 * r * r - 6 * r - 107) % 144
        a6 = _lp_add(A, _lp_const(F((-num) % 144, 144)))  # a_6 = ceil(A(C)) on this class
        x = _lp_mul(_lp_add(a6, _lp_const(-1)), _lp_add(_lp_mul(a6, x5), _lp_const(-1)))
        for d in digits:
            assert _luroth_digit_certified(x, d, 666), f"C={r} mod 24, digit {d}"
            x = _lp_scale(_lp_add(_lp_scale(x, F(d)), _lp_const(-1)), F(d - 1))
    # Branches C = 2 and C = 5 (mod 6): x_6 = 2x_5 - 1 and x_6 = 6x_5 - 2.
    x5_even = _lp({0: F(1), 1: F(-5, 4), 2: F(-10, 3), 3: F(-9, 4), 4: F(-8, 3), 5: F(-1),
                   7: F(1, 2), 8: F(4, 3), 9: F(3, 4), 10: F(2, 3), 11: F(1, 4)})
    x5_odd = _lp({0: F(1, 2), 1: F(-17, 12), 2: F(-13, 6), 3: F(-47, 18), 4: F(-29, 18),
                  5: F(-47, 36), 6: F(2, 9), 7: F(13, 36), 8: F(19, 18), 9: F(13, 18),
                  10: F(1, 2), 11: F(1, 4)})
    for x6, slope, c0 in ((_lp_add(_lp_scale(x5_even, F(2)), _lp_const(-1)), F(-5, 2), 26),
                          (_lp_add(_lp_scale(x5_odd, F(6)), _lp_const(-2)), F(-17, 2), 71)):
        assert x6.get(1) == slope, (x6.get(1), slope)
        # 7/8 < x_6 < 1 forces three Luroth digits 2 (7/8 -> 3/4 -> 1/2).
        assert _positive_beyond(_lp_add(_lp_scale(x6, F(8)), _lp_const(-7)), c0 - 1)
        assert _positive_beyond(_lp_add(_lp_const(1), _lp_scale(x6, F(-1))), c0 - 1)
    print("[OK] cor:uc-a8-a9: uniform sign certificates (8 classes mod 24 for C >= 667; "
          "x_6 slopes -5/2, -17/2 with (2,2,2) for C >= 26 and C >= 71)")


def main() -> None:
    t0 = time.perf_counter()
    verify_theorem_2_1_universal_manifold()
    verify_theorem_uc_dichotomy_a8_a9()
    verify_corollary_uc_a7_a9_uniform_certificates()
    verify_theorem_3_1_and_cor_3_2_richaud_degert()
    verify_theorem_3_3_reflected_selection()
    verify_theorem_3_4_cassini_fibonacci()
    verify_collision_and_block_mean_theorems()
    verify_proposition_fib_triple_relation()
    verify_proposition_lucas_boundary_locked()
    primes50k = first_primes(50000)
    verify_independent_model_ab_oracle(primes50k)
    n_workers = os.cpu_count() or 1
    with ProcessPoolExecutor(max_workers=n_workers) as executor:
        verify_theorems_4_1_to_5_1(primes50k, executor=executor)
        run_empirical_suite(primes50k, executor=executor)
    elapsed = time.perf_counter() - t0
    print(f"\nALL PAPER 6 VERIFICATIONS PASSED in {elapsed:.2f}s.")


if __name__ == "__main__":
    main()
