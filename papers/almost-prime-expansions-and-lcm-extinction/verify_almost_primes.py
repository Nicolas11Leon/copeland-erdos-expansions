#!/usr/bin/env python3
"""Independent pure-Python verification suite for:
  "Universal Modulo-2^k Expansions of k-Almost Prime Concatenation Constants
   and Non-Monotonic LCM Extinction"

Architecture:
  1. Sections 1-7 use an INDEPENDENT pure-Python standard-library oracle
     (zero `ceexp` imports, zero third-party dependencies): exact `Fraction`
     interval certifiers for Pierce, Engel, Luroth, and continued fractions,
     exact integer polynomial Taylor-shift verifiers, and exact big-integer
     sieve/LCM arithmetic.
  2. Section 8 runs a secondary differential cross-check against `ceexp`
     under both the active default backend (`gmpy2` when installed) and
     `ceexp._backend.force_stdlib()`.

Run from repository root:
    PYTHONPATH=src python3 papers/almost-prime-expansions-and-lcm-extinction/verify_almost_primes.py
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import sys
import time
from collections.abc import Callable
from decimal import ROUND_CEILING, ROUND_FLOOR, Context, Decimal
from fractions import Fraction
from pathlib import Path

# =============================================================================
# Independent Pure-Python Oracle (ZERO `ceexp` imports)
# =============================================================================


def _sieve_spf_and_omega(limit: int) -> tuple[list[int], list[int]]:
    """Return smallest prime factor and Omega(n) arrays for 0 <= n <= limit."""
    spf = list(range(limit + 1))
    for i in range(2, math.isqrt(limit) + 1):
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i
    omega = [0] * (limit + 1)
    for n in range(2, limit + 1):
        omega[n] = omega[n // spf[n]] + 1
    return spf, omega


def _first_k_almost_primes(omega: list[int], k: int, count: int) -> list[int]:
    out: list[int] = []
    for n in range(2, len(omega)):
        if omega[n] == k:
            out.append(n)
            if len(out) == count:
                return out
    raise RuntimeError(
        f"Sieve limit {len(omega) - 1} too small for {count} {k}-almost primes"
    )


def _digits_in_base(n: int, b: int) -> list[int]:
    if n == 0:
        return [0]
    digs: list[int] = []
    while n > 0:
        digs.append(n % b)
        n //= b
    digs.reverse()
    return digs


def _concat_interval(
    seq: list[int], b: int, n_digits: int
) -> tuple[Fraction, Fraction]:
    """Return certified rational bracket [lo, hi] for base-b concatenation of `seq`."""
    digs: list[int] = []
    for val in seq:
        digs.extend(_digits_in_base(val, b))
        if len(digs) >= n_digits:
            digs = digs[:n_digits]
            break
    if len(digs) < n_digits:
        raise RuntimeError(f"Sequence too short for {n_digits} base-{b} digits")
    num = 0
    for d in digs:
        num = num * b + d
    den = b**n_digits
    return Fraction(num, den), Fraction(num + 1, den)


def _ceil_frac(q: Fraction) -> int:
    return -(-q.numerator // q.denominator)


def _floor_frac(q: Fraction) -> int:
    return q.numerator // q.denominator


def _ceil_div(a: int, b: int) -> int:
    return (a + b - 1) // b


def oracle_pierce(lo: Fraction, hi: Fraction, max_terms: int) -> list[int]:
    """Exact interval certifier for Pierce expansion on (lo, hi) subset (0, 1)."""
    terms: list[int] = []
    cur_lo, cur_hi = lo, hi
    for _ in range(max_terms):
        if cur_lo <= 0 or cur_hi >= 1:
            break
        d_lo = _floor_frac(Fraction(1, 1) / cur_hi)
        d_hi = _floor_frac(Fraction(1, 1) / cur_lo)
        if d_lo != d_hi:
            break
        d = d_lo
        terms.append(d)
        # x -> 1 - d*x is strictly decreasing on (0, 1)
        new_lo = Fraction(1, 1) - d * cur_hi
        new_hi = Fraction(1, 1) - d * cur_lo
        cur_lo, cur_hi = new_lo, new_hi
    return terms


def oracle_engel(lo: Fraction, hi: Fraction, max_terms: int) -> list[int]:
    """Exact interval certifier for Engel expansion on (lo, hi) subset (0, 1)."""
    terms: list[int] = []
    cur_lo, cur_hi = lo, hi
    for _ in range(max_terms):
        if cur_lo <= 0 or cur_hi >= 1:
            break
        d_lo = _ceil_frac(Fraction(1, 1) / cur_hi)
        d_hi = _ceil_frac(Fraction(1, 1) / cur_lo)
        if d_lo != d_hi:
            break
        d = d_lo
        terms.append(d)
        # x -> d*x - 1 is strictly increasing
        cur_lo = d * cur_lo - Fraction(1, 1)
        cur_hi = d * cur_hi - Fraction(1, 1)
    return terms


def oracle_luroth(lo: Fraction, hi: Fraction, max_terms: int) -> list[int]:
    """Exact interval certifier for Luroth expansion on (lo, hi) subset (0, 1)."""
    terms: list[int] = []
    cur_lo, cur_hi = lo, hi
    for _ in range(max_terms):
        if cur_lo <= 0 or cur_hi >= 1:
            break
        d_lo = _ceil_frac(Fraction(1, 1) / cur_hi)
        d_hi = _ceil_frac(Fraction(1, 1) / cur_lo)
        if d_lo != d_hi:
            break
        d = d_lo
        terms.append(d)
        # x -> (d - 1)*(d*x - 1) is strictly increasing for d >= 2
        cur_lo = (d - 1) * (d * cur_lo - Fraction(1, 1))
        cur_hi = (d - 1) * (d * cur_hi - Fraction(1, 1))
    return terms


def oracle_cf(lo: Fraction, hi: Fraction, max_terms: int) -> list[int]:
    """Exact interval certifier for regular continued fraction on (lo, hi)."""
    terms: list[int] = []
    cur_lo, cur_hi = lo, hi
    for _ in range(max_terms):
        q_lo = _floor_frac(cur_lo)
        q_hi = _floor_frac(cur_hi)
        if q_lo != q_hi:
            break
        q = q_lo
        terms.append(q)
        rem_lo = cur_lo - q
        rem_hi = cur_hi - q
        if rem_lo <= 0:
            break
        cur_lo = Fraction(1, 1) / rem_hi
        cur_hi = Fraction(1, 1) / rem_lo
    return terms


ORACLE_MAPS: dict[str, Callable[[Fraction, Fraction, int], list[int]]] = {
    "pierce": oracle_pierce,
    "engel": oracle_engel,
    "luroth": oracle_luroth,
    "continued_fraction": oracle_cf,
}


def _int_root_floor(n: int, e: int) -> int:
    if e == 1:
        return n
    if n <= 0:
        return 0
    r = int(n ** (1.0 / e)) + 1
    while r**e > n:
        r -= 1
    while (r + 1) ** e <= n:
        r += 1
    return r


# =============================================================================
# Pure-Python Exact Polynomial Arithmetic (for Taylor-shift positivity proofs)
# =============================================================================


def _poly_add(p: list[Fraction], q: list[Fraction]) -> list[Fraction]:
    n = max(len(p), len(q))
    out = [Fraction(0)] * n
    for i in range(len(p)):
        out[i] += p[i]
    for i in range(len(q)):
        out[i] += q[i]
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def _poly_sub(p: list[Fraction], q: list[Fraction]) -> list[Fraction]:
    return _poly_add(p, [-c for c in q])


def _poly_mul(p: list[Fraction], q: list[Fraction]) -> list[Fraction]:
    out = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a == 0:
            continue
        for j, b in enumerate(q):
            out[i + j] += a * b
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def _poly_eval(p: list[Fraction], x: int) -> Fraction:
    acc = Fraction(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def _poly_shift(p: list[Fraction], x0: int) -> list[Fraction]:
    """Return coefficients of p(x0 + u) in powers of u."""
    # Horner composition with (x0 + u)
    res = [Fraction(0)]
    lin = [Fraction(x0), Fraction(1)]
    for c in reversed(p):
        res = _poly_add(_poly_mul(res, lin), [c])
    return res


def _assert_positive_from(p: list[Fraction], b0: int, label: str) -> None:
    """Assert p(b0 + u) has strictly positive coefficients for all u >= 0."""
    shifted = _poly_shift(p, b0)
    assert shifted[0] > 0, f"{label}: p({b0}) = {shifted[0]} <= 0"
    assert all(c >= 0 for c in shifted), (
        f"{label}: negative Taylor coeff at b0={b0}: {shifted}"
    )
    assert shifted[-1] > 0, f"{label}: leading coeff <= 0"


def _assert_bivar_corner_positive(
    eval_fn: Callable[[Fraction, Fraction], Fraction],
    b_shift: Fraction,
    M_min: int,
    deg_b: int,
    deg_M: int,
    label: str,
) -> None:
    """Verify bivariate polynomial P(b, M) has strictly positive coeffs after b = b_shift*M + 1 + u, M = M_min + v."""
    # Interpolate Q(u, v) = P(b_shift*(M_min+v) + 1 + u, M_min + v) on a small exact integer grid
    # and recover exact bivariate coefficients via exact Newton divided differences (pure stdlib!).
    du, dv = deg_b, deg_b + deg_M
    # Evaluate on u = 0..du, v = 0..dv
    grid: list[list[Fraction]] = []
    for i in range(du + 1):
        row: list[Fraction] = []
        for j in range(dv + 1):
            Mv = Fraction(M_min + j)
            bv = b_shift * Mv + Fraction(1 + i)
            row.append(eval_fn(bv, Mv))
        grid.append(row)

    # Convert grid values at x = 0..n to monomial coefficients via exact Lagrange/Newton interpolation
    def interp_1d(vals: list[Fraction]) -> list[Fraction]:
        n = len(vals)
        # Newton divided differences on 0, 1, ..., n-1
        dd = list(vals)
        coeffs = [dd[0]]
        for k in range(1, n):
            for i in range(n - 1, k - 1, -1):
                dd[i] = (dd[i] - dd[i - 1]) / Fraction(k)
            coeffs.append(dd[k])
        # Expand sum_k coeffs[k] * prod_{r=0}^{k-1} (x - r)
        poly = [Fraction(0)]
        basis = [Fraction(1)]
        for k, ck in enumerate(coeffs):
            if ck != 0:
                poly = _poly_add(poly, [ck * c for c in basis])
            basis = _poly_mul(basis, [Fraction(-k), Fraction(1)])
        return poly

    # First interpolate along v for each fixed u = i
    poly_in_v_per_u = [interp_1d(grid[i]) for i in range(du + 1)]
    max_v = max(len(p) for p in poly_in_v_per_u)
    # Then for each v-power j, interpolate its coefficient along u
    all_coeffs: list[Fraction] = []
    for j in range(max_v):
        col = [p[j] if j < len(p) else Fraction(0) for p in poly_in_v_per_u]
        u_poly = interp_1d(col)
        all_coeffs.extend(u_poly)
    assert all(c >= 0 for c in all_coeffs), (
        f"{label}: negative bivariate Taylor coeff: {[c for c in all_coeffs if c < 0]}"
    )
    assert grid[0][0] > 0, f"{label}: corner constant {grid[0][0]} <= 0"


def _verify_universal_bivariate_proofs() -> None:
    """Exact pure-Python verification of ALL corner polynomial positivity claims in Theorems 2.4 & 2.5."""

    # Theorem 2.4: b >= (5/2)*M + 1, M >= 4, m in {0, M-1}, theta in {0, 1}
    def x4_val(b: Fraction, M: Fraction, th: Fraction) -> Fraction:
        return (
            M
            * (
                Fraction(1) / b
                + Fraction(3, 2) / b**2
                + Fraction(9, 4) / b**3
                + Fraction(5, 2) / b**4
            )
            + th / b**4
        )

    for m_is_max in (False, True):
        for th_int in (0, 1):
            th = Fraction(th_int)

            def m_fn(M: Fraction, flag: bool = m_is_max) -> Fraction:
                return M - 1 if flag else Fraction(0)

            lbl = f"m={'M-1' if m_is_max else '0'},th={th_int}"

            def _r1(b: Fraction, M: Fraction, mf=m_fn, tv=th) -> Fraction:
                b1 = (b - 2 - mf(M)) / M
                return Fraction(1) - b1 * x4_val(b, M, tv)

            def _e1(b: Fraction, M: Fraction, mf=m_fn, tv=th) -> Fraction:
                a1 = (b + mf(M) - 1) / M
                return a1 * x4_val(b, M, tv) - Fraction(1)

            _assert_bivar_corner_positive(
                lambda b, M, f=_r1: 4 * M * (b**4) * f(b, M),
                Fraction(5, 2),
                4,
                4,
                2,
                f"r1({lbl})",
            )
            _assert_bivar_corner_positive(
                lambda b, M, mf=m_fn, tv=th: (
                    4 * M * (b**4) * (((b - 2 - mf(M)) / M + 1) * x4_val(b, M, tv) - 1)
                ),
                Fraction(5, 2),
                4,
                4,
                2,
                f"(b1+1)x-1({lbl})",
            )
            _assert_bivar_corner_positive(
                lambda b, M, f=_r1, mf=m_fn: (
                    4 * M * (b**4) * ((2 * mf(M) + 1) - (2 * b - 4) * f(b, M))
                ),
                Fraction(5, 2),
                4,
                4,
                2,
                f"A({lbl})",
            )
            _assert_bivar_corner_positive(
                lambda b, M, f=_r1, mf=m_fn: (
                    4 * M * (b**4) * ((2 * b - 3) * f(b, M) - (2 * mf(M) + 1))
                ),
                Fraction(5, 2),
                4,
                4,
                2,
                f"B({lbl})",
            )
            _assert_bivar_corner_positive(
                lambda b, M, f=_e1: 4 * M * (b**4) * f(b, M),
                Fraction(5, 2),
                4,
                4,
                2,
                f"e1({lbl})",
            )
            _assert_bivar_corner_positive(
                lambda b, M, f=_e1, tv=th: (
                    4 * M * (b**4) * (x4_val(b, M, tv) - f(b, M))
                ),
                Fraction(5, 2),
                4,
                4,
                2,
                f"x-e1({lbl})",
            )
            _assert_bivar_corner_positive(
                lambda b, M, f=_e1, mf=m_fn: (
                    4 * M * (b**4) * ((2 * mf(M) + 1) - (2 * b - 3) * f(b, M))
                ),
                Fraction(5, 2),
                4,
                4,
                2,
                f"C({lbl})",
            )
            _assert_bivar_corner_positive(
                lambda b, M, f=_e1, mf=m_fn: (
                    4 * M * (b**4) * ((2 * b - 2) * f(b, M) - (2 * mf(M) + 1))
                ),
                Fraction(5, 2),
                4,
                4,
                2,
                f"D({lbl})",
            )

    # Theorem 2.5: Pierce b3 = 2b+3 & Engel a3 = 2b+5 for k >= 3 (rho5=27/8, M >= 8) and k = 2 (rho5=7/2, M=4)
    def x5_val(b: Fraction, M: Fraction, r5: Fraction, t5: Fraction) -> Fraction:
        return (
            M
            * (
                Fraction(1) / b
                + Fraction(3, 2) / b**2
                + Fraction(9, 4) / b**3
                + Fraction(5, 2) / b**4
                + r5 / b**5
            )
            + t5 / b**5
        )

    r5_k3 = Fraction(27, 8)
    for t5_int in (0, 1):
        t5 = Fraction(t5_int)
        # k >= 3: b >= (27/8)*M + 1, M >= 8
        _assert_bivar_corner_positive(
            lambda b, M, tv=t5, r5=r5_k3: (
                8
                * M
                * (b**5)
                * (
                    1
                    - (2 * b + 3)
                    * (1 - (2 * b - 4) * (1 - ((b - 2) / M) * x5_val(b, M, r5, tv)))
                )
            ),
            r5_k3,
            8,
            5,
            2,
            f"P1_k>=3(t5={t5_int})",
        )
        _assert_bivar_corner_positive(
            lambda b, M, tv=t5, r5=r5_k3: (
                8
                * M
                * (b**5)
                * (
                    (2 * b + 4)
                    * (1 - (2 * b - 4) * (1 - ((b - 2) / M) * x5_val(b, M, r5, tv)))
                    - 1
                )
            ),
            r5_k3,
            8,
            5,
            2,
            f"P2_k>=3(t5={t5_int})",
        )
        _assert_bivar_corner_positive(
            lambda b, M, tv=t5, r5=r5_k3: (
                8
                * M
                * (b**5)
                * (
                    1
                    - (2 * b + 4)
                    * ((2 * b - 2) * (((b - 1) / M) * x5_val(b, M, r5, tv) - 1) - 1)
                )
            ),
            r5_k3,
            8,
            5,
            2,
            f"E1_k>=3(t5={t5_int})",
        )
        _assert_bivar_corner_positive(
            lambda b, M, tv=t5, r5=r5_k3: (
                8
                * M
                * (b**5)
                * (
                    (2 * b + 5)
                    * ((2 * b - 2) * (((b - 1) / M) * x5_val(b, M, r5, tv) - 1) - 1)
                    - 1
                )
            ),
            r5_k3,
            8,
            5,
            2,
            f"E2_k>=3(t5={t5_int})",
        )

        # Sharp failure of Pierce b3 at b = 3*M + 2 for ALL M >= 4: 1 - (2b+4)*r2 > 0 and (2b+5)*r2 - 1 > 0
        def x_fail(b: Fraction, M: Fraction, dv: Fraction = t5) -> Fraction:
            return (
                M
                * (
                    Fraction(1) / b
                    + Fraction(3, 2) / b**2
                    + Fraction(9, 4) / b**3
                    + Fraction(5, 2) / b**4
                )
                + (1 + dv) / b**5
            )

        def p_fail_1(v_val: Fraction, dv: Fraction = t5) -> Fraction:
            M = Fraction(4) + v_val
            b = 3 * M + 2
            r2 = 1 - (2 * b - 4) * (1 - ((b - 2) / M) * x_fail(b, M, dv))
            return 4 * M * (b**5) * (1 - (2 * b + 4) * r2)

        def p_fail_2(v_val: Fraction, dv: Fraction = t5) -> Fraction:
            M = Fraction(4) + v_val
            b = 3 * M + 2
            r2 = 1 - (2 * b - 4) * (1 - ((b - 2) / M) * x_fail(b, M, dv))
            return 4 * M * (b**5) * ((2 * b + 5) * r2 - 1)

        # Interpolate degree-6 univariate polynomial in v >= 0
        for name_f, fn_f in [("fail_lo", p_fail_1), ("fail_hi", p_fail_2)]:
            vals = [fn_f(Fraction(i)) for i in range(8)]
            # Newton diff to monomial coeffs
            dd = list(vals)
            nc = [dd[0]]
            for kk in range(1, len(vals)):
                for ii in range(len(vals) - 1, kk - 1, -1):
                    dd[ii] = (dd[ii] - dd[ii - 1]) / Fraction(kk)
                nc.append(dd[kk])
            poly = [Fraction(0)]
            basis = [Fraction(1)]
            for kk, ck in enumerate(nc):
                if ck != 0:
                    poly = _poly_add(poly, [ck * c for c in basis])
                basis = _poly_mul(basis, [Fraction(-kk), Fraction(1)])
            assert poly[0] > 0 and all(c >= 0 for c in poly), (name_f, t5_int, poly)


# =============================================================================
# Section 1: Universal Prefix Theorem (Theorem 2.2)
# =============================================================================


def verify_section_1_prefix(omega: list[int]) -> None:
    print("[1/8] Verifying Universal Prefix Theorem (k = 1..8)...")
    p1 = _first_k_almost_primes(omega, 1, 7)
    assert p1 == [2, 3, 5, 7, 11, 13, 17]
    for k in range(2, 9):
        seq = _first_k_almost_primes(omega, k, 7)
        expected_4 = [1 << k, 3 << (k - 1), 9 << (k - 2), 5 << (k - 1)]
        assert seq[:4] == expected_4, (k, seq[:4], expected_4)
        if k == 2:
            assert seq[:7] == [4, 6, 9, 10, 14, 15, 21]
        else:
            expected_567 = [27 << (k - 3), 7 << (k - 1), 15 << (k - 2)]
            assert seq[4:7] == expected_567, (k, seq[4:7], expected_567)
    print("  OK: Universal 4-term prefix (k=2..8) and 7-term prefix (k=3..8) verified.")


# =============================================================================
# Section 2: Universal Modulo-2^k Laws (Theorems 2.4 & 2.5)
# =============================================================================


def _predict_universal(k: int, b: int) -> dict[str, list[int | None]]:
    M = 1 << k
    m = (b - 2) % M
    re = (1 - b) % M
    shift_p = 3 if k == 1 else 4
    shift_e = 3 if k == 1 else 2

    pb1 = (b - 2) // M
    pb2 = (2 * b - shift_p) // (2 * m + 1)
    pb3 = (2 * b + 3) if (k >= 2 and m == 0 and b >= (1 << (k + 2)) + 2) else None

    ea1 = (b + M - 2) // M
    ea2 = _ceil_div(2 * b - shift_e, 2 * re + 1)
    ea3 = (2 * b + 5) if (k >= 2 and re == 0 and b >= (1 << (k + 2)) + 1) else None

    la1 = ea1
    la2 = _ceil_div(2 * b - shift_e, (la1 - 1) * (2 * re + 1))

    if k == 1:
        cfc2 = 4 if m == 0 else 1
        cfc3 = 2 if m == 1 else None
    else:
        if m == 0:
            cfc2, cfc3 = 2 * M - 1, 1
        else:
            den = 2 * m + 1
            cfc2 = (2 * M) // den
            cfc3 = den // ((2 * M) % den)

    return {
        "pierce": [pb1, pb2, pb3],
        "engel": [ea1, ea2, ea3],
        "luroth": [la1, la2],
        "continued_fraction": [0, pb1, cfc2, cfc3],
    }


def verify_section_2_universal_laws(omega: list[int]) -> None:
    print("[2/8] Verifying Universal Modulo-2^k Laws via pure-Python oracle...")
    _verify_universal_bivariate_proofs()
    total_pairs = 0
    low_range_pairs = 0
    for k in range(1, 6):
        M = 1 << k
        seq = _first_k_almost_primes(omega, k, 120)
        # Main verification range: b in [2^(k+2), 2^(k+2) + 120] -> 605 pairs total
        b_main_lo = 1 << (k + 2)
        b_main_hi = b_main_lo + 120
        # Also verify the sharp lower band b in (5*2^(k-1), 2^(k+2)) for k >= 2
        b_sharp_lo = (5 << (k - 1)) + 1 if k >= 2 else b_main_lo

        for b in range(b_sharp_lo, b_main_hi + 1):
            if b >= b_main_lo:
                total_pairs += 1
            else:
                low_range_pairs += 1
            lo, hi = _concat_interval(seq, b, 30)
            pred = _predict_universal(k, b)
            for mode, fn in ORACLE_MAPS.items():
                terms = fn(lo, hi, 4)
                for idx, expected in enumerate(pred[mode]):
                    if expected is not None:
                        assert terms[idx] == expected, (
                            k,
                            b,
                            mode,
                            idx,
                            terms,
                            expected,
                        )

        # Verify sharp Pierce b_3 failure at b = 3*2^k + 2 vs success at 2^(k+2) + 2 for k >= 2
        if k >= 2:
            b_fail = 3 * M + 2
            b_succ = 4 * M + 2
            lo_f, hi_f = _concat_interval(seq, b_fail, 30)
            lo_s, hi_s = _concat_interval(seq, b_succ, 30)
            p_f = oracle_pierce(lo_f, hi_f, 4)
            p_s = oracle_pierce(lo_s, hi_s, 4)
            assert p_f[2] == 2 * b_fail + 4, (k, b_fail, p_f)
            assert p_s[2] == 2 * b_succ + 3, (k, b_succ, p_s)

    assert total_pairs == 605
    print(
        f"  OK: {total_pairs} main pairs (k=1..5) + {low_range_pairs} sharp-band pairs "
        f"(b > 5*2^(k-1)) + sharp Pierce b_3 failure/success verified (0 failures)."
    )


# =============================================================================
# Section 3: Deep SE_b (k=2) & k=3 Sharp Thresholds + Exact Polynomial Proofs
# =============================================================================

_DI_LO = Context(prec=45, rounding=ROUND_FLOOR)
_DI_HI = Context(prec=45, rounding=ROUND_CEILING)


class _DI:
    """Outward-rounded real Decimal interval [lo, hi] (pure stdlib, no global state)."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo: Decimal, hi: Decimal) -> None:
        self.lo = lo
        self.hi = hi

    @classmethod
    def from_int(cls, n: int) -> _DI:
        d = Decimal(n)
        return cls(d, d)

    @classmethod
    def from_frac(cls, q: Fraction) -> _DI:
        num, den = Decimal(q.numerator), Decimal(q.denominator)
        return cls(_DI_LO.divide(num, den), _DI_HI.divide(num, den))

    def __add__(self, other: _DI) -> _DI:
        return _DI(_DI_LO.add(self.lo, other.lo), _DI_HI.add(self.hi, other.hi))

    def __sub__(self, other: _DI) -> _DI:
        return _DI(
            _DI_LO.subtract(self.lo, other.hi), _DI_HI.subtract(self.hi, other.lo)
        )

    def __neg__(self) -> _DI:
        return _DI(-self.hi, -self.lo)

    def __mul__(self, other: _DI) -> _DI:
        a, b, c, d = self.lo, self.hi, other.lo, other.hi
        p_lo = (
            _DI_LO.multiply(a, c),
            _DI_LO.multiply(a, d),
            _DI_LO.multiply(b, c),
            _DI_LO.multiply(b, d),
        )
        p_hi = (
            _DI_HI.multiply(a, c),
            _DI_HI.multiply(a, d),
            _DI_HI.multiply(b, c),
            _DI_HI.multiply(b, d),
        )
        return _DI(min(p_lo), max(p_hi))

    def __truediv__(self, other: _DI) -> _DI:
        if other.lo <= 0 <= other.hi:
            raise ZeroDivisionError("Interval division straddling zero")
        one = Decimal(1)
        inv = _DI(_DI_LO.divide(one, other.hi), _DI_HI.divide(one, other.lo))
        return self * inv

    def sqrt(self) -> _DI:
        if self.lo < 0:
            raise ValueError("Interval sqrt of negative value")
        return _DI(_DI_LO.sqrt(self.lo), _DI_HI.sqrt(self.hi))

    def abs_hi(self) -> Decimal:
        return max(-self.lo, self.hi)


class _CI:
    """Outward-rounded complex Decimal interval (re + i*im)."""

    __slots__ = ("re", "im")

    def __init__(self, re: _DI, im: _DI) -> None:
        self.re = re
        self.im = im

    def __add__(self, other: _CI) -> _CI:
        return _CI(self.re + other.re, self.im + other.im)

    def __sub__(self, other: _CI) -> _CI:
        return _CI(self.re - other.re, self.im - other.im)

    def __mul__(self, other: _CI) -> _CI:
        return _CI(
            self.re * other.re - self.im * other.im,
            self.re * other.im + self.im * other.re,
        )

    def inv(self) -> _CI:
        denom = self.re * self.re + self.im * self.im
        if denom.lo <= 0:
            raise ZeroDivisionError("Complex interval inversion straddling zero")
        return _CI(self.re / denom, (-self.im) / denom)

    def abs_iv(self) -> _DI:
        return (self.re * self.re + self.im * self.im).sqrt()


def _tail_f_hi(r_val: Decimal, n_trunc: int = 149) -> Decimal:
    """Outward-rounded upper bound on 2 * sum_{i >= n_trunc + 1} i^2 r^i."""
    one_m_r = _DI_LO.subtract(Decimal(1), r_val)
    r_pow = _DI_HI.power(r_val, n_trunc + 1)
    n1 = Decimal(n_trunc + 1)
    t1 = _DI_HI.divide(n1 * n1, one_m_r)
    t2 = _DI_HI.divide(
        _DI_HI.multiply(Decimal(2) * n1, r_val),
        _DI_LO.multiply(one_m_r, one_m_r),
    )
    t3 = _DI_HI.divide(
        _DI_HI.multiply(r_val, _DI_HI.add(Decimal(1), r_val)),
        _DI_LO.power(one_m_r, 3),
    )
    total = _DI_HI.add(t1, _DI_HI.add(t2, t3))
    return _DI_HI.multiply(Decimal(2), _DI_HI.multiply(r_pow, total))


def _tail_df_hi(r_val: Decimal, n_trunc: int = 149) -> Decimal:
    """Outward-rounded upper bound on 2 * sum_{i >= n_trunc + 1} i^3 r^{i - 1}."""
    one_m_r = _DI_LO.subtract(Decimal(1), r_val)
    r_pow = _DI_HI.power(r_val, n_trunc)
    n1 = Decimal(n_trunc + 1)
    t1 = _DI_HI.divide(n1**3, one_m_r)
    t2 = _DI_HI.divide(
        _DI_HI.multiply(Decimal(3) * (n1**2), r_val),
        _DI_LO.power(one_m_r, 2),
    )
    t3 = _DI_HI.divide(
        _DI_HI.multiply(
            Decimal(3) * n1, _DI_HI.multiply(r_val, _DI_HI.add(Decimal(1), r_val))
        ),
        _DI_LO.power(one_m_r, 3),
    )
    num4 = _DI_HI.multiply(
        r_val,
        _DI_HI.add(
            Decimal(1),
            _DI_HI.add(_DI_HI.multiply(Decimal(4), r_val), _DI_HI.power(r_val, 2)),
        ),
    )
    t4 = _DI_HI.divide(num4, _DI_LO.power(one_m_r, 4))
    total = _DI_HI.add(_DI_HI.add(t1, t2), _DI_HI.add(t3, t4))
    return _DI_HI.multiply(Decimal(2), _DI_HI.multiply(r_pow, total))


def _verify_cauchy_tail_bounds(n_trunc: int = 149) -> None:
    """Unit check comparing _tail_f_hi and _tail_df_hi against direct sums up to i = 10^4."""
    ctx_lo = Context(prec=60, rounding=ROUND_FLOOR)
    for r_str in ("0.08", "0.15", "0.25"):
        r_val = Decimal(r_str)
        r_pow_prev = ctx_lo.power(r_val, n_trunc)
        sum_f = Decimal(0)
        sum_df = Decimal(0)
        for i in range(n_trunc + 1, 10_001):
            r_pow_curr = ctx_lo.multiply(r_pow_prev, r_val)
            sum_f = ctx_lo.add(sum_f, ctx_lo.multiply(Decimal(2 * i * i), r_pow_curr))
            sum_df = ctx_lo.add(
                sum_df, ctx_lo.multiply(Decimal(2 * i * i * i), r_pow_prev)
            )
            r_pow_prev = r_pow_curr
        f_hi = _tail_f_hi(r_val, n_trunc=n_trunc)
        df_hi = _tail_df_hi(r_val, n_trunc=n_trunc)
        assert f_hi >= sum_f, f"_tail_f_hi underestimated direct sum at r={r_str}"
        assert df_hi >= sum_df, f"_tail_df_hi underestimated direct sum at r={r_str}"
        assert (f_hi - sum_f) / sum_f < Decimal("1e-40"), (
            f"_tail_f_hi inaccurate at r={r_str}"
        )
        assert (df_hi - sum_df) / sum_df < Decimal("1e-40"), (
            f"_tail_df_hi inaccurate at r={r_str}"
        )


def _verify_u4_cauchy_bound(sps150: list[int]) -> dict[str, object]:
    """Prove u_{4,m} > 0 for all m >= 2 (and explicitly m = 144) via outward-rounded Cauchy & argument-principle bounds."""
    n_trunc = 149
    _verify_cauchy_tail_bounds(n_trunc=n_trunc)
    r_rad = Decimal("0.15")
    r_di = _DI(r_rad, r_rad)

    # 1. Exact polynomial P_149(x) of e_4(x) when F(x) is truncated to F_149(x) = sum_{i=1}^{149} S_i x^i
    f_poly = [Fraction(0)] + [Fraction(v) for v in sps150[:n_trunc]]
    e_poly = _poly_mul([Fraction(1, 4), Fraction(-1, 4)], f_poly)[1:]
    e_poly[0] -= Fraction(1)
    for c_coeff in (Fraction(-2), Fraction(5), Fraction(9)):
        e_poly = _poly_mul([Fraction(2), c_coeff], e_poly)[1:]
        e_poly[0] -= Fraction(1)
    assert e_poly[0] == 0 and e_poly[1] == Fraction(1, 2) and e_poly[2] == Fraction(-9)
    assert all((2 * c).denominator == 1 for c in e_poly)

    p_coeffs = [_DI.from_frac(c) for c in e_poly]
    dp_coeffs = [
        _DI.from_frac(c * m) for m, c in enumerate(e_poly) if m >= 1
    ]  # P'(x) = sum_{m>=1} m p_m x^{m-1}

    # |A(x)| on |x| = R: A(x) = (1-x)(2-2x)(2+5x)(2+9x) / (4 x^4)
    r_tail_circle = _tail_f_hi(r_rad, n_trunc=n_trunc)
    a_num_hi = (
        _DI_HI.add(Decimal(1), r_rad)
        * _DI_HI.add(Decimal(2), Decimal(2) * r_rad)
        * _DI_HI.add(Decimal(2), Decimal(5) * r_rad)
        * _DI_HI.add(Decimal(2), Decimal(9) * r_rad)
    )
    a_den_lo = _DI_LO.multiply(Decimal(4), _DI_LO.power(r_rad, 4))
    circle_tail_hi = _DI_HI.multiply(_DI_HI.divide(a_num_hi, a_den_lo), r_tail_circle)
    circle_tail_di = _DI(-circle_tail_hi, circle_tail_hi)
    circle_tail_ci = _CI(circle_tail_di, circle_tail_di)

    # 2. Enclose pi via Machin's formula: pi = 16*arctan(1/5) - 4*arctan(1/239)
    def _arctan_inv(k: int, terms: int) -> _DI:
        acc = _DI.from_int(0)
        k2 = k * k
        k_pow = k
        for n in range(terms):
            term = _DI.from_frac(Fraction(1, (2 * n + 1) * k_pow))
            acc = acc + term if n % 2 == 0 else acc - term
            k_pow *= k2
        rem = _DI_HI.divide(Decimal(1), Decimal((2 * terms + 1) * k_pow))
        return acc + _DI(-rem, rem)

    pi_iv = _DI.from_int(16) * _arctan_inv(5, 34) - _DI.from_int(4) * _arctan_inv(
        239, 14
    )
    pi_half = pi_iv * _DI.from_frac(Fraction(1, 2))

    def _trig_pt(theta: Decimal) -> tuple[_DI, _DI]:
        # Alternating Taylor series for cos/sin on [0, pi_hi] with 32 terms (theta^64/64! < 10^-56)
        t_iv = _DI(theta, theta)
        t2 = t_iv * t_iv
        c_acc = _DI.from_int(1)
        s_acc = t_iv
        c_term = _DI.from_int(1)
        s_term = t_iv
        for n in range(1, 32):
            c_term = (c_term * t2) / _DI.from_int((2 * n - 1) * (2 * n))
            s_term = (s_term * t2) / _DI.from_int((2 * n) * (2 * n + 1))
            if n % 2 == 1:
                c_acc = c_acc - c_term
                s_acc = s_acc - s_term
            else:
                c_acc = c_acc + c_term
                s_acc = s_acc + s_term
        rem_c = _DI_HI.divide(_DI_HI.power(theta, 64), Decimal(math.factorial(64)))
        rem_s = _DI_HI.divide(_DI_HI.power(theta, 65), Decimal(math.factorial(65)))
        return c_acc + _DI(-rem_c, rem_c), s_acc + _DI(-rem_s, rem_s)

    def _cos_sin_box(th_lo: Decimal, th_hi: Decimal) -> tuple[_DI, _DI]:
        assert Decimal(0) <= th_lo <= th_hi <= pi_iv.hi
        c_a, s_a = _trig_pt(th_lo)
        c_b, s_b = _trig_pt(th_hi)
        cos_lo = c_b.lo
        if th_hi >= pi_iv.lo:
            cos_lo = Decimal(-1)
        cos_hi = c_a.hi if th_hi < pi_iv.lo else max(c_a.hi, c_b.hi)
        cos_iv = _DI(cos_lo, cos_hi)  # cos decreases on [0, pi]; -1 guards th_hi > pi
        if th_hi <= pi_half.lo:
            sin_iv = _DI(s_a.lo, s_b.hi)
        elif th_lo >= pi_half.hi:
            sin_iv = _DI(s_b.lo, s_a.hi)
        else:
            sin_iv = _DI(min(s_a.lo, s_b.lo), Decimal(1))
        return cos_iv, sin_iv

    def _eval_p_ci(z: _CI) -> _CI:
        acc = _CI(p_coeffs[-1], _DI.from_int(0))
        for c in reversed(p_coeffs[:-1]):
            acc = acc * z + _CI(c, _DI.from_int(0))
        return acc

    # 3. Cover upper semicircle |x| = 0.15, theta in [0, pi], with K = 256 boxes; verify winding number = 2
    n_boxes = 256
    t_pts = (
        [_DI.from_int(0)]
        + [pi_iv * _DI.from_frac(Fraction(k, n_boxes)) for k in range(1, n_boxes)]
        + [pi_iv]
    )
    boxes: list[_CI] = []
    e4_vals: list[_CI] = []
    for k in range(n_boxes):
        cos_iv, sin_iv = _cos_sin_box(t_pts[k].lo, t_pts[k + 1].hi)
        z_box = _CI(r_di * cos_iv, r_di * sin_iv)
        w_box = _eval_p_ci(z_box) + circle_tail_ci
        assert w_box.abs_iv().lo > 0, f"e_4 box {k} may contain 0"
        boxes.append(z_box)
        e4_vals.append(w_box)

    # Check endpoints on real axis are negative: e_4(0.15) < 0 and e_4(-0.15) < 0
    assert e4_vals[0].re.hi < 0 and e4_vals[-1].re.hi < 0
    # Verify angular radius of every box (including endpoint boxes) is strictly < pi / 2
    for idx_b, w_b in enumerate(e4_vals):
        dx = _DI_HI.subtract(w_b.re.hi, w_b.re.lo)
        dy = _DI_HI.subtract(w_b.im.hi, w_b.im.lo)
        rad_hi = _DI_HI.multiply(
            Decimal("0.5"),
            _DI_HI.sqrt(_DI_HI.add(_DI_HI.multiply(dx, dx), _DI_HI.multiply(dy, dy))),
        )
        abs_lo = w_b.abs_iv().lo
        assert rad_hi < abs_lo, (
            f"Box {idx_b} angular radius not < pi/2: rad_hi={rad_hi}, abs_lo={abs_lo}"
        )
        assert math.asin(float(_DI_HI.divide(rad_hi, abs_lo))) < math.pi / 2
    # Verify argument continuity between consecutive boxes (dot > 0 => |delta_arg| < pi/2) and total winding = +2pi on [0, pi]
    total_arg = 0.0
    for k in range(n_boxes - 1):
        w1, w2 = e4_vals[k], e4_vals[k + 1]
        dot = w1.re * w2.re + w1.im * w2.im
        assert dot.lo > 0, f"Argument step too large at box {k}"
        a1 = math.atan2(
            float((w1.im.lo + w1.im.hi) / 2), float((w1.re.lo + w1.re.hi) / 2)
        )
        a2 = math.atan2(
            float((w2.im.lo + w2.im.hi) / 2), float((w2.re.lo + w2.re.hi) / 2)
        )
        da = a2 - a1
        if da <= -math.pi:
            da += 2 * math.pi
        elif da > math.pi:
            da -= 2 * math.pi
        total_arg += da
    # By conjugation symmetry e_4(bar(x)) = bar(e_4(x)), upper semicircle winding +1 => full circle winding = 2
    assert abs(total_arg - 2 * math.pi) < 0.25, f"Unexpected winding: {total_arg}"

    # 4. Rigorous real enclosure of x_1 and e_4'(x_1) via outward-rounded bisection
    x1_lo = Decimal("0.0814946225")
    x1_hi = Decimal("0.0814946226")

    def _eval_real_p_and_tail(x_iv: _DI) -> _DI:
        acc = p_coeffs[-1]
        for c in reversed(p_coeffs[:-1]):
            acc = acc * x_iv + c
        r_tail = _tail_f_hi(x_iv.hi)
        a_iv = (
            (_DI.from_int(1) - x_iv)
            * (_DI.from_int(2) - _DI.from_int(2) * x_iv)
            * (_DI.from_int(2) + _DI.from_int(5) * x_iv)
            * (_DI.from_int(2) + _DI.from_int(9) * x_iv)
        ) / (_DI.from_int(4) * x_iv * x_iv * x_iv * x_iv)
        t_hi = _DI_HI.multiply(a_iv.abs_hi(), r_tail)
        return acc + _DI(-t_hi, t_hi)

    assert _eval_real_p_and_tail(_DI(x1_lo, x1_lo)).lo > 0
    assert _eval_real_p_and_tail(_DI(x1_hi, x1_hi)).hi < 0
    for _ in range(150):
        mid = _DI_LO.divide(_DI_LO.add(x1_lo, x1_hi), Decimal(2))
        if mid <= x1_lo or mid >= x1_hi:
            break
        val_mid = _eval_real_p_and_tail(_DI(mid, mid))
        if val_mid.lo > 0:
            x1_lo = mid
        elif val_mid.hi < 0:
            x1_hi = mid
        else:
            break
    assert _eval_real_p_and_tail(_DI(x1_lo, x1_lo)).lo > 0
    assert _eval_real_p_and_tail(_DI(x1_hi, x1_hi)).hi < 0
    x1_iv = _DI(x1_lo, x1_hi)

    # Derivative e_4'(x_1) on [x1_lo, x1_hi]
    dp_iv = dp_coeffs[-1]
    for c in reversed(dp_coeffs[:-1]):
        dp_iv = dp_iv * x1_iv + c
    # Tail of (A(x) R_149(x))' = A'(x) R_149(x) + A(x) R_149'(x) on [x1_lo, x1_hi]
    num_a = (
        (_DI.from_int(1) - x1_iv)
        * (_DI.from_int(2) - _DI.from_int(2) * x1_iv)
        * (_DI.from_int(2) + _DI.from_int(5) * x1_iv)
        * (_DI.from_int(2) + _DI.from_int(9) * x1_iv)
    )
    # Numerator N(x) = 2(1-x)^2(2+5x)(2+9x) = 2(1-2x+x^2)(4+28x+45x^2) = 8 + 40x - 14x^2 - 124x^3 + 90x^4
    # A(x) = N(x) / (4x^4) => A'(x) = (x N'(x) - 4 N(x)) / (4 x^5)
    dnum_a = (
        _DI.from_int(40)
        - _DI.from_int(28) * x1_iv
        - _DI.from_int(372) * x1_iv * x1_iv
        + _DI.from_int(360) * x1_iv * x1_iv * x1_iv
    )
    a_iv = num_a / (_DI.from_int(4) * x1_iv * x1_iv * x1_iv * x1_iv)
    da_iv = (x1_iv * dnum_a - _DI.from_int(4) * num_a) / (
        _DI.from_int(4) * x1_iv * x1_iv * x1_iv * x1_iv * x1_iv
    )
    dtail_hi = _DI_HI.add(
        _DI_HI.multiply(da_iv.abs_hi(), _tail_f_hi(x1_hi)),
        _DI_HI.multiply(a_iv.abs_hi(), _tail_df_hi(x1_hi)),
    )
    de4_iv = dp_iv + _DI(-dtail_hi, dtail_hi)
    assert de4_iv.hi < 0, f"e_4'(x_1) not strictly negative: {de4_iv.lo}..{de4_iv.hi}"
    rho_iv = _DI.from_int(1) / de4_iv  # negative interval
    abs_rho_lo = -rho_iv.hi
    assert abs_rho_lo > 0

    # 5. Bound M_g = max_{|x|=0.15} |g(x)| where g(x) = 1/e_4(x) - 2/x - 36 - rho/(x - x_1)
    two_ci = _CI(_DI.from_int(2), _DI.from_int(0))
    c36_ci = _CI(_DI.from_int(36), _DI.from_int(0))
    rho_ci = _CI(rho_iv, _DI.from_int(0))
    x1_ci = _CI(x1_iv, _DI.from_int(0))
    m_g_hi = Decimal(0)
    for z_box, w_box in zip(boxes, e4_vals):
        g_box = (
            w_box.inv() - two_ci * z_box.inv() - c36_ci - rho_ci * (z_box - x1_ci).inv()
        )
        g_abs = g_box.abs_iv().hi
        if g_abs > m_g_hi:
            m_g_hi = g_abs

    # 6. Check Cauchy inequality at minimal order m = 2 (and m = 144): |rho|_lo / x1_hi^{m+1} > M_g_hi / R^m
    assert x1_hi < r_rad
    cauchy_checks: dict[str, dict[str, str]] = {}
    for m_check in (2, 144):
        lhs_m = _DI_LO.divide(abs_rho_lo, _DI_HI.power(x1_hi, m_check + 1))
        rhs_m = _DI_HI.divide(m_g_hi, _DI_LO.power(r_rad, m_check))
        assert lhs_m > rhs_m, f"Cauchy bound failed at m={m_check}: {lhs_m} <= {rhs_m}"
        cauchy_checks[f"m_{m_check}"] = {
            "lhs_lo": str(lhs_m),
            "rhs_hi": str(rhs_m),
        }

    enclosure_core: dict[str, object] = {
        "description": (
            "Outward-rounded Decimal interval enclosure of the dominant simple zero x_1 "
            "of e_4(x) in |x| < 0.15, derivative e_4'(x_1), residue rho = 1/e_4'(x_1), "
            "and contour bound M_g = max_{|x|=0.15} |g(x)|."
        ),
        "arithmetic": "pure-stdlib decimal.Decimal outward rounding (ROUND_FLOOR / ROUND_CEILING)",
        "precision_digits": 45,
        "n_truncation_semiprimes": n_trunc,
        "contour_radius": str(r_rad),
        "x1_interval": {
            "lo": str(x1_lo),
            "hi": str(x1_hi),
            "width": str(_DI_HI.subtract(x1_hi, x1_lo)),
        },
        "e4_prime_x1_interval": {
            "lo": str(de4_iv.lo),
            "hi": str(de4_iv.hi),
            "width": str(_DI_HI.subtract(de4_iv.hi, de4_iv.lo)),
        },
        "rho_interval": {
            "lo": str(rho_iv.lo),
            "hi": str(rho_iv.hi),
            "width": str(_DI_HI.subtract(rho_iv.hi, rho_iv.lo)),
        },
        "M_g_upper_bound": str(m_g_hi),
        "cauchy_inequality_checks": cauchy_checks,
    }
    enclosure_canonical = json.dumps(
        enclosure_core, sort_keys=True, separators=(",", ":")
    ).encode("utf-8")
    return {
        **enclosure_core,
        "sha256": hashlib.sha256(enclosure_canonical).hexdigest(),
    }


def verify_section_3_deep_se_and_k3(omega: list[int]) -> dict[str, object]:
    print("[3/8] Verifying deep SE_b thresholds, bifurcation, Luroth mod-4, and k=3...")
    sps = _first_k_almost_primes(omega, 2, 120)
    seq3 = _first_k_almost_primes(omega, 3, 120)

    def cert(
        seq: list[int], b: int, mode: str, max_terms: int = 6, n_digits: int = 45
    ) -> list[int]:
        lo, hi = _concat_interval(seq, b, n_digits)
        terms = ORACLE_MAPS[mode](lo, hi, max_terms)
        assert len(terms) == max_terms, (b, mode, terms)
        return terms

    # 3A. Pierce b_4 (b == 2 mod 4): exact 6-digit rational formula for all b in [30, 470],
    #     sharp failure at b = 462 vs success at b = 466, and quadratic escape b_5 ~ b^2/224.
    #     1/r_{3,6}(b) = 2*b^6 / (b^5 - 14*b^4 - 28*b^3 + 11*b^2 - 108*b - 180)
    for b in range(30, 474, 4):
        p = cert(sps, b, "pierce", 5, 45)
        num = 2 * (b**6)
        den = b**5 - 14 * (b**4) - 28 * (b**3) + 11 * (b**2) - 108 * b - 180
        assert p[3] == num // den, (b, p[3], num // den)

    p462 = cert(sps, 462, "pierce", 6, 45)
    p466 = cert(sps, 466, "pierce", 6, 45)
    p502 = cert(sps, 502, "pierce", 6, 45)
    p10002 = cert(sps, 10002, "pierce", 6, 25)
    assert p462[:5] == [115, 920, 927, 953, 225099], p462
    assert p466[:5] == [116, 928, 935, 960, 965], p466
    assert p502[:5] == [125, 1000, 1007, 1032, 1120], p502
    assert p10002[:5] == [2500, 20000, 20007, 20032, 446522], p10002

    # Pure-Python exact Taylor-shift positivity proof for Pierce b_4 = 2b + 28 (b >= 466)
    # using 7-digit remainder r3_7(b, theta7) = (b^6 - 14b^5 - 28b^4 - 31b^3 - 3b^2 - 96b - 252
    #   - theta7 * (2b^3 - 5b^2 - 4b + 12) * b? Wait: compute exact polynomial directly!)
    # Compute 4*b^7 * r3_7(b, theta7) directly from exact polynomial recursion!
    for t7 in (0, 1):
        # X7(b) = sum_{j=1}^7 S_j * b^(7-j) + t7  (so x7 = X7 / b^7)
        x7_num = [Fraction(0)] * 7
        for j in range(7):
            x7_num[6 - j] = Fraction(sps[j])
        x7_num[0] += Fraction(t7)
        # 4*b^7 * r1 = 4*b^7 - (b - 2) * X7
        b7 = [Fraction(0)] * 7 + [Fraction(1)]
        r1_4b7 = _poly_sub(
            [Fraction(4) * c for c in b7],
            _poly_mul([Fraction(-2), Fraction(1)], x7_num),
        )
        # 4*b^7 * r2 = 4*b^7 - (2b - 4) * (4*b^7 * r1) / (4*b^7)? No, keep denominator 4*b^7!
        # Wait: r2 = 1 - (2b-4)*r1 => 4*b^7 * r2 = 4*b^7 - (2b - 4) * (4*b^7 * r1)
        r2_4b7 = _poly_sub(
            [Fraction(4) * c for c in b7],
            _poly_mul([Fraction(-4), Fraction(2)], r1_4b7),
        )
        r3_4b7 = _poly_sub(
            [Fraction(4) * c for c in b7], _poly_mul([Fraction(3), Fraction(2)], r2_4b7)
        )
        # Check 4*b^7 * (1 - (2b + 28)*r3) > 0 and 4*b^7 * ((2b + 29)*r3 - 1) > 0 for b >= 466
        p_lo = _poly_sub(
            [Fraction(4) * c for c in b7],
            _poly_mul([Fraction(28), Fraction(2)], r3_4b7),
        )
        p_hi = _poly_sub(
            _poly_mul([Fraction(29), Fraction(2)], r3_4b7),
            [Fraction(4) * c for c in b7],
        )
        _assert_positive_from(p_lo, 466, f"Pierce b4 lo (t7={t7})")
        _assert_positive_from(p_hi, 466, f"Pierce b4 hi (t7={t7})")
        assert _poly_eval(p_hi, 462) < 0, f"Pierce b4 should fail at b=462 (t7={t7})"

    # 3B. Engel a_4 = 2b + 9 (sharp b >= 21) and a_5 (b == 1 mod 4): exact 8-digit rational formula
    #     for all b in [25, 525], sharp failure at b = 517 vs success at b = 521, linear a_6!
    e17 = cert(sps, 17, "engel", 5, 45)
    e21 = cert(sps, 21, "engel", 5, 45)
    assert e17[:4] == [4, 32, 39, 44] and e21[:4] == [5, 40, 47, 51]

    # Exact 8-digit rational formula polynomial for 4*b^8 * e4_8(b, theta8)
    def build_e4_4b8(t8: int) -> list[Fraction]:
        x8_num = [Fraction(0)] * 8
        for j in range(8):
            x8_num[7 - j] = Fraction(sps[j])
        x8_num[0] += Fraction(t8)
        b8 = [Fraction(0)] * 8 + [Fraction(1)]
        four_b8 = [Fraction(4) * c for c in b8]
        e1 = _poly_sub(_poly_mul([Fraction(-1), Fraction(1)], x8_num), four_b8)
        e2 = _poly_sub(_poly_mul([Fraction(-2), Fraction(2)], e1), four_b8)
        e3 = _poly_sub(_poly_mul([Fraction(5), Fraction(2)], e2), four_b8)
        e4 = _poly_sub(_poly_mul([Fraction(9), Fraction(2)], e3), four_b8)
        return e4

    e4_den_poly = build_e4_4b8(0)
    for b in range(25, 529, 4):
        e = cert(sps, b, "engel", 6, 55)
        num = 4 * (b**8)
        den_f = _poly_eval(e4_den_poly, b)
        assert den_f.denominator == 1
        assert e[4] == _ceil_div(num, int(den_f)), (b, e[4], _ceil_div(num, int(den_f)))

    for t8 in (0, 1):
        e4_4b8 = build_e4_4b8(t8)
        four_b8 = [Fraction(0)] * 8 + [Fraction(4)]
        e_lo = _poly_sub(four_b8, _poly_mul([Fraction(36), Fraction(2)], e4_4b8))
        e_hi = _poly_sub(_poly_mul([Fraction(37), Fraction(2)], e4_4b8), four_b8)
        _assert_positive_from(e_lo, 521, f"Engel a5 lo (t8={t8})")
        _assert_positive_from(e_hi, 521, f"Engel a5 hi (t8={t8})")
        assert _poly_eval(e_hi, 517) < 0, f"Engel a5 should fail at b=517 (t8={t8})"

    e517 = cert(sps, 517, "engel", 6, 55)
    e521 = cert(sps, 521, "engel", 6, 55)
    e10001 = cert(sps, 10001, "engel", 6, 25)
    assert e517[:6] == [129, 1032, 1039, 1043, 1072, 1076], e517
    assert e521[:6] == [130, 1040, 1047, 1051, 1079, 273726], e521
    assert e10001[:6] == [2500, 20000, 20007, 20011, 20039, 21108], e10001

    # 3B2. Exact Engel a_6 = 2b + 1049 (b >= B* = 544,477) via 10-digit Taylor-shift & Laurent inversion
    def build_e5_4b10(t10: int) -> list[Fraction]:
        x10_num = [Fraction(0)] * 10
        for j in range(10):
            x10_num[9 - j] = Fraction(sps[j])
        x10_num[0] += Fraction(t10)
        b10 = [Fraction(0)] * 10 + [Fraction(1)]
        four_b10 = [Fraction(4) * c for c in b10]
        e1_ = _poly_sub(_poly_mul([Fraction(-1), Fraction(1)], x10_num), four_b10)
        e2_ = _poly_sub(_poly_mul([Fraction(-2), Fraction(2)], e1_), four_b10)
        e3_ = _poly_sub(_poly_mul([Fraction(5), Fraction(2)], e2_), four_b10)
        e4_ = _poly_sub(_poly_mul([Fraction(9), Fraction(2)], e3_), four_b10)
        return _poly_sub(_poly_mul([Fraction(37), Fraction(2)], e4_), four_b10)

    # Verify exact Laurent expansion 1/e_5 = 2b + 1048 + 543958/b + 282313074/b^2 + O(b^-3)
    e5_top = build_e5_4b10(0)
    # 4*b^10*e5 = 4*b^9 * (c1 + c2/b + c3/b^2 + c4/b^3 + ...)
    c_e5 = [e5_top[9 - i] / 4 for i in range(4)]
    inv_e5: list[Fraction] = [Fraction(0)] * 4
    inv_e5[0] = Fraction(1) / c_e5[0]
    for idx in range(1, 4):
        inv_e5[idx] = (
            -sum(c_e5[m] * inv_e5[idx - m] for m in range(1, idx + 1)) / c_e5[0]
        )
    assert inv_e5 == [
        Fraction(2),
        Fraction(1048),
        Fraction(543958),
        Fraction(282313074),
    ], inv_e5

    for t10 in (0, 1):
        e5_4b10 = build_e5_4b10(t10)
        four_b10 = [Fraction(0)] * 10 + [Fraction(4)]
        f_lo = _poly_sub(four_b10, _poly_mul([Fraction(1048), Fraction(2)], e5_4b10))
        f_hi = _poly_sub(_poly_mul([Fraction(1049), Fraction(2)], e5_4b10), four_b10)
        _assert_positive_from(f_lo, 544477, f"Engel a6 lo (t10={t10})")
        _assert_positive_from(f_hi, 544477, f"Engel a6 hi (t10={t10})")
        assert _poly_eval(f_hi, 544473) < 0, (
            f"Engel a6 should exceed 2b+1049 at b=544473 (t10={t10})"
        )

    # Exact Fraction interval certifications at sharp threshold B* = 544,477 and large bases
    e544473 = cert(sps, 544473, "engel", 6, 20)
    e544477 = cert(sps, 544477, "engel", 6, 20)
    assert e544473[5] == 2 * 544473 + 1050 == 1089996, e544473
    assert e544477[5] == 2 * 544477 + 1049 == 1090003, e544477
    for big_b in (10**6 + 1, 10**7 + 1, 10**8 + 1):
        ebig = cert(sps, big_b, "engel", 6, 15)
        assert ebig[5] == 2 * big_b + 1049, (big_b, ebig)

    # 3B3. Engel linear persistence through a_147 (u_4 positivity to order 143) & sharp a_7 threshold B**
    def _series_mul(
        va: int, ca: list[Fraction], vb: int, cb: list[Fraction], n: int
    ) -> tuple[int, list[Fraction]]:
        out = [Fraction(0)] * n
        for i in range(min(n, len(ca))):
            if ca[i]:
                for j in range(min(n - i, len(cb))):
                    out[i + j] += ca[i] * cb[j]
        return va + vb, out

    def _series_inv(va: int, ca: list[Fraction], n: int) -> tuple[int, list[Fraction]]:
        k = 0
        while ca[k] == 0:
            k += 1
        ca = ca[k:]
        va += k
        m_lim = min(n, len(ca))
        out = [Fraction(0)] * m_lim
        out[0] = Fraction(1) / ca[0]
        for m in range(1, m_lim):
            out[m] = -sum(ca[i] * out[m - i] for i in range(1, m + 1)) / ca[0]
        return -va, out

    sps150 = _first_k_almost_primes(omega, 2, 150)
    ve, ce = 1, [Fraction(v) for v in sps150[:149]]
    va, ca = -1, [Fraction(1, 4), Fraction(-1, 4)]
    vp, cp = _series_mul(va, ca, ve, ce, len(ce))
    assert vp == 0 and cp[0] == 1
    ve, ce = 1, cp[1:]
    for j_step in range(1, 5):
        vr, cr = _series_inv(ve, ce, len(ce))
        assert vr == -1 and cr[0] == 2
        c_val, u_ser = cr[1], cr[2:]
        first_nz = next(v for v in u_ser if v != 0)
        if j_step == 4:
            assert c_val == 36
            assert len(u_ser) == 143
            assert all(v > 0 and v.denominator == 1 and int(v) % 2 == 0 for v in u_ser)
            assert [int(v) for v in u_ser[:6]] == [
                506,
                6582,
                82904,
                1029546,
                12703572,
                156285330,
            ]
            break
        vp, cp = _series_mul(
            -1, [Fraction(2), c_val + (1 if first_nz > 0 else 0)], ve, ce, len(ce)
        )
        assert vp == 0 and cp[0] == 1
        ve, ce = 1, cp[1:]

    # Verify positivity-propagation recursion c_{j+1} = c_j + 2*gamma_j, gamma_{j+1} = 2*gamma_j^2 + (c_j+1)*gamma_j + 2*delta_j
    for j_step in range(4, 8):
        vr, cr = _series_inv(ve, ce, len(ce))
        c_val, u_ser = cr[1], cr[2:]
        assert c_val.denominator == 1 and int(c_val) % 2 == 0
        assert u_ser[0].denominator == 1 and int(u_ser[0]) % 4 == 2
        pred_c = c_val + 2 * u_ser[0]
        pred_g = 2 * (u_ser[0] ** 2) + (c_val + 1) * u_ser[0] + 2 * u_ser[1]
        vp, cp = _series_mul(-1, [Fraction(2), c_val + 1], ve, ce, len(ce))
        assert vp == 0 and cp[0] == 1
        ve, ce = 1, cp[1:]
        vr2, cr2 = _series_inv(ve, ce, len(ce))
        assert vr2 == -1
        assert cr2[1] == pred_c and cr2[2] == pred_g
        if j_step == 4:
            assert (pred_c, pred_g) == (1048, 543958)
        elif j_step == 5:
            assert (pred_c, pred_g) == (1088964, 592915849618)
        elif j_step == 6:
            assert (pred_c, pred_g) == (
                1185832788200,
                703099700779161406119678,
            )

    # Exact 12-digit Taylor-shift positivity proof for a_7 = 2b + 1,088,965 (b >= B** = 592,916,394,097)
    def build_e6_4b12(t12: int) -> list[Fraction]:
        x12_num = [Fraction(0)] * 12
        for j in range(12):
            x12_num[11 - j] = Fraction(sps[j])
        x12_num[0] += Fraction(t12)
        b12 = [Fraction(0)] * 12 + [Fraction(1)]
        four_b12 = [Fraction(4) * c for c in b12]
        e1_ = _poly_sub(_poly_mul([Fraction(-1), Fraction(1)], x12_num), four_b12)
        e2_ = _poly_sub(_poly_mul([Fraction(-2), Fraction(2)], e1_), four_b12)
        e3_ = _poly_sub(_poly_mul([Fraction(5), Fraction(2)], e2_), four_b12)
        e4_ = _poly_sub(_poly_mul([Fraction(9), Fraction(2)], e3_), four_b12)
        e5_ = _poly_sub(_poly_mul([Fraction(37), Fraction(2)], e4_), four_b12)
        return _poly_sub(_poly_mul([Fraction(1049), Fraction(2)], e5_), four_b12)

    for t12 in (0, 1):
        e6_4b12 = build_e6_4b12(t12)
        four_b12 = [Fraction(4) * c for c in ([Fraction(0)] * 12 + [Fraction(1)])]
        g_lo = _poly_sub(four_b12, _poly_mul([Fraction(1088964), Fraction(2)], e6_4b12))
        g_hi = _poly_sub(_poly_mul([Fraction(1088965), Fraction(2)], e6_4b12), four_b12)
        _assert_positive_from(g_lo, 592916394097, f"Engel a7 lo (t12={t12})")
        _assert_positive_from(g_hi, 592916394097, f"Engel a7 hi (t12={t12})")
        assert _poly_eval(g_hi, 592916394093) < 0, (
            f"Engel a7 should exceed 2b+1088965 at b=592916394093 (t12={t12})"
        )

    e_a7_fail = cert(sps, 592_916_394_093, "engel", 7, 20)
    e_a7_pass = cert(sps, 592_916_394_097, "engel", 7, 20)
    assert e_a7_fail[6] == 2 * 592_916_394_093 + 1_088_966, e_a7_fail
    assert e_a7_pass[6] == 2 * 592_916_394_097 + 1_088_965, e_a7_pass
    assert cert(sps, 10**12 + 1, "engel", 7, 20)[6] == 2 * (10**12 + 1) + 1_088_965

    # Exact 14-digit binary search & Taylor-shift proof for a_8 = 2b + 1,185,832,788,201 (b >= B_8)
    def build_e7_4b14(t14: int) -> list[Fraction]:
        x14_num = [Fraction(0)] * 14
        for j in range(14):
            x14_num[13 - j] = Fraction(sps[j])
        x14_num[0] += Fraction(t14)
        b14 = [Fraction(0)] * 14 + [Fraction(1)]
        four_b14 = [Fraction(4) * c for c in b14]
        e1_ = _poly_sub(_poly_mul([Fraction(-1), Fraction(1)], x14_num), four_b14)
        e2_ = _poly_sub(_poly_mul([Fraction(-2), Fraction(2)], e1_), four_b14)
        e3_ = _poly_sub(_poly_mul([Fraction(5), Fraction(2)], e2_), four_b14)
        e4_ = _poly_sub(_poly_mul([Fraction(9), Fraction(2)], e3_), four_b14)
        e5_ = _poly_sub(_poly_mul([Fraction(37), Fraction(2)], e4_), four_b14)
        e6_ = _poly_sub(_poly_mul([Fraction(1049), Fraction(2)], e5_), four_b14)
        return _poly_sub(_poly_mul([Fraction(1088965), Fraction(2)], e6_), four_b14)

    c7_val = 1_185_832_788_200
    gamma7_val = 703_099_700_779_161_406_119_678
    four_b14 = [Fraction(4) * c for c in ([Fraction(0)] * 14 + [Fraction(1)])]
    e7_t0 = build_e7_4b14(0)
    h_hi_t0 = _poly_sub(_poly_mul([Fraction(c7_val + 1), Fraction(2)], e7_t0), four_b14)
    # O(log B_7) binary search over b = 4*m + 1 in [gamma7, gamma7 + 2*B_7]
    m_lo = (gamma7_val - 1) // 4
    m_hi = (gamma7_val + 2 * 592_916_394_097) // 4 + 1
    assert _poly_eval(h_hi_t0, 4 * m_lo + 1) < 0
    assert _poly_eval(h_hi_t0, 4 * m_hi + 1) > 0
    while m_hi - m_lo > 1:
        m_mid = (m_lo + m_hi) // 2
        if _poly_eval(h_hi_t0, 4 * m_mid + 1) > 0:
            m_hi = m_mid
        else:
            m_lo = m_mid
    b8_fail = 4 * m_lo + 1
    b8_pass = 4 * m_hi + 1
    assert b8_pass == 703_099_700_779_754_322_513_773
    assert b8_fail == b8_pass - 4 == 703_099_700_779_754_322_513_769
    assert b8_pass == gamma7_val + 592_916_394_097 - 2

    for t14 in (0, 1):
        e7_4b14 = build_e7_4b14(t14)
        h_lo = _poly_sub(four_b14, _poly_mul([Fraction(c7_val), Fraction(2)], e7_4b14))
        h_hi = _poly_sub(
            _poly_mul([Fraction(c7_val + 1), Fraction(2)], e7_4b14), four_b14
        )
        _assert_positive_from(h_lo, b8_pass, f"Engel a8 lo (t14={t14})")
        _assert_positive_from(h_hi, b8_pass, f"Engel a8 hi (t14={t14})")
        assert _poly_eval(h_hi, b8_fail) < 0, (
            f"Engel a8 should exceed 2b+{c7_val + 1} at b={b8_fail} (t14={t14})"
        )

    e_a8_fail = cert(sps, b8_fail, "engel", 8, 20)
    e_a8_pass = cert(sps, b8_pass, "engel", 8, 20)
    assert e_a8_fail[7] == 2 * b8_fail + c7_val + 2, e_a8_fail
    assert e_a8_pass[7] == 2 * b8_pass + c7_val + 1, e_a8_pass
    assert cert(sps, 10**24 + 1, "engel", 8, 20)[7] == 2 * (10**24 + 1) + c7_val + 1
    assert cert(sps, 10**12 + 1, "engel", 8, 20)[7] == 4_912_995_686_876

    # Check Pierce k=2 1/r_3 positivity (448, 7118, 113158, ...) and k=3 Engel u_3 dyadic term 1229/2
    vp_p, cp_p = _series_mul(
        -1,
        [Fraction(1, 4), Fraction(-1, 2)],
        1,
        [Fraction(v) for v in sps150[:149]],
        149,
    )
    assert vp_p == 0
    r_ser = [Fraction(1) - cp_p[0]] + [-c for c in cp_p[1:]]
    vr_p, cr_p = 1, r_ser[1:]
    for d_const in (-4, 3):
        vp_p, cp_p = _series_mul(
            -1, [Fraction(2), Fraction(d_const)], vr_p, cr_p, len(cr_p)
        )
        assert vp_p == 0
        r_ser = [Fraction(1) - cp_p[0]] + [-c for c in cp_p[1:]]
        vr_p, cr_p = 1, r_ser[1:]
    vi_p, ci_p = _series_inv(vr_p, cr_p, len(cr_p))
    assert vi_p == -1 and ci_p[0] == 2 and ci_p[1] == 28
    u3_pierce = ci_p[2:]
    assert all(v > 0 and v.denominator == 1 for v in u3_pierce)
    assert [int(v) for v in u3_pierce[:4]] == [448, 7118, 113158, 1798792]

    seq3_ser = _first_k_almost_primes(omega, 3, 20)
    ve3, ce3 = 1, [Fraction(v) for v in seq3_ser[:18]]
    vp3, cp3 = _series_mul(-1, [Fraction(1, 8), Fraction(-1, 8)], ve3, ce3, len(ce3))
    assert vp3 == 0 and cp3[0] == 1
    ve3, ce3 = 1, cp3[1:]
    for d_e3 in (-2, 5):
        vp3, cp3 = _series_mul(-1, [Fraction(2), Fraction(d_e3)], ve3, ce3, len(ce3))
        assert vp3 == 0 and cp3[0] == 1
        ve3, ce3 = 1, cp3[1:]
    vi3, ci3 = _series_inv(ve3, ce3, len(ce3))
    assert vi3 == -1 and ci3[0] == 2 and ci3[1] == 10
    assert ci3[2:5] == [Fraction(37), Fraction(148), Fraction(1229, 2)]

    # 3B4. Rigorous Cauchy-bound proof of u_{4,m} > 0 for all m >= 2 (checked at m=2 and m=144; pure stdlib Decimal intervals)
    cauchy_enclosure = _verify_u4_cauchy_bound(sps150)

    # 3C. Modulo-12 Engel & Pierce sharp thresholds (with exact Taylor-shift proofs)
    for t6 in (0, 1):
        x6_num = [Fraction(0)] * 6
        for j in range(6):
            x6_num[5 - j] = Fraction(sps[j])
        x6_num[0] += Fraction(t6)
        b6 = [Fraction(0)] * 6 + [Fraction(1)]
        four_b6 = [Fraction(4) * c for c in b6]
        # Engel a4 = 2b + 9 for b == 1 (mod 4), b >= 21
        e1_1 = _poly_sub(_poly_mul([Fraction(-1), Fraction(1)], x6_num), four_b6)
        e2_1 = _poly_sub(_poly_mul([Fraction(-2), Fraction(2)], e1_1), four_b6)
        e3_1 = _poly_sub(_poly_mul([Fraction(5), Fraction(2)], e2_1), four_b6)
        _assert_positive_from(
            _poly_sub(four_b6, _poly_mul([Fraction(8), Fraction(2)], e3_1)),
            21,
            f"Engel a4 lo (t6={t6})",
        )
        _assert_positive_from(
            _poly_sub(_poly_mul([Fraction(9), Fraction(2)], e3_1), four_b6),
            21,
            f"Engel a4 hi (t6={t6})",
        )
        # Engel a4 = 3b - 11 for b == 4 (mod 12), b >= 52 (a1 = b/4, a2 = (2b-2)/3, a3 = 2b)
        twelve_b6 = [Fraction(12) * c for c in b6]
        e1_4 = _poly_sub(_poly_mul([Fraction(0), Fraction(3)], x6_num), twelve_b6)
        # 12*b^6 * e2 = (2b-2)/3 * (12*b^6*e1) - 12*b^6 => multiply by 3: 36*b^6 * e2 = (2b-2)*(12*b^6*e1) - 36*b^6
        ts_b6 = [Fraction(36) * c for c in b6]
        e2_4 = _poly_sub(_poly_mul([Fraction(-2), Fraction(2)], e1_4), ts_b6)
        e3_4 = _poly_sub(_poly_mul([Fraction(0), Fraction(2)], e2_4), ts_b6)
        _assert_positive_from(
            _poly_sub(ts_b6, _poly_mul([Fraction(-12), Fraction(3)], e3_4)),
            52,
            f"Engel mod12 a4 lo (t6={t6})",
        )
        _assert_positive_from(
            _poly_sub(_poly_mul([Fraction(-11), Fraction(3)], e3_4), ts_b6),
            52,
            f"Engel mod12 a4 hi (t6={t6})",
        )

    assert cert(sps, 40, "engel", 4, 45) == [10, 26, 80, 110]
    assert cert(sps, 52, "engel", 4, 45) == [13, 34, 104, 145]
    for b in range(52, 260, 12):
        assert cert(sps, b, "engel", 4, 45)[3] == 3 * b - 11
    for b in range(24, 240, 12):
        assert cert(sps, b, "engel", 3, 40)[2] == (2 * b) // 3
    for b in range(20, 240, 12):
        assert cert(sps, b, "engel", 3, 40)[2] == b

    assert cert(sps, 31, "pierce", 4, 45)[:3] == [7, 19, 29]
    assert cert(sps, 43, "pierce", 4, 45)[:3] == [10, 27, 42]
    assert cert(sps, 23, "pierce", 4, 45)[:3] == [5, 14, 44]
    assert cert(sps, 35, "pierce", 4, 45)[:3] == [8, 22, 69]
    for b in range(43, 250, 12):
        assert cert(sps, b, "pierce", 3, 40)[2] == b - 1
    for b in range(35, 250, 12):
        assert cert(sps, b, "pierce", 3, 40)[2] == 2 * b - 1
    for b in range(15, 250, 12):
        assert cert(sps, b, "pierce", 3, 40)[2] == (2 * b - 3) // 3

    # 3D. Luroth sharp mod-4 stabilization thresholds
    luroth_sharp_checks = [
        # (b_fail, b_ok, idx, target_val)
        (24, 28, 1, 3),
        (112, 116, 2, 5),
        (224, 228, 3, 2),  # b == 0 mod 4
        (33, 37, 1, 9),
        (61, 65, 2, 2),
        (125, 129, 3, 2),  # b == 1 mod 4
        (6, 10, 1, 2),
        (6, 10, 2, 2),
        (10, 14, 3, 3),  # b == 2 mod 4
        (7, 11, 1, 2),
        (39, 43, 2, 5),
        (75, 79, 3, 2),  # b == 3 mod 4
    ]
    for b_pre, b_ok, idx, target in luroth_sharp_checks:
        t_pre = cert(sps, b_pre, "luroth", 4, 45)
        t_ok = cert(sps, b_ok, "luroth", 4, 45)
        assert t_pre[idx] != target, (b_pre, idx, t_pre, target)
        assert t_ok[idx] == target, (b_ok, idx, t_ok, target)
    # Check stability up to b = 300
    for b in range(228, 301, 4):
        assert cert(sps, b, "luroth", 4, 45)[1:4] == [3, 5, 2]
    for b in range(129, 301, 4):
        assert cert(sps, b, "luroth", 4, 45)[1:4] == [9, 2, 2]
    for b in range(14, 301, 4):
        assert cert(sps, b, "luroth", 4, 45)[1:4] == [2, 2, 3]
    for b in range(79, 301, 4):
        assert cert(sps, b, "luroth", 4, 45)[1:4] == [2, 5, 2]

    # 3E. Universal k >= 3 depth-4 sharp thresholds on k = 3
    p3_410 = cert(seq3, 410, "pierce", 5, 45)
    p3_418 = cert(seq3, 418, "pierce", 5, 45)
    assert p3_410 == [51, 816, 823, 847, 38496938], p3_410
    assert p3_418 == [52, 832, 839, 862, 880], p3_418
    e3_41 = cert(seq3, 41, "engel", 4, 45)
    e3_49 = cert(seq3, 49, "engel", 4, 45)
    assert e3_41 == [5, 80, 87, 94] and e3_49 == [6, 96, 103, 109]

    print(
        "  OK: Pierce b_4 (462 fail / 466 pass, b_5~b^2/224), Engel a_5..a_8 (517/521, 544473/544477, "
        "592916394093/592916394097, B_8-4/B_8), mod-12, Luroth mod-4, and k=3 depth-4 verified."
    )
    return cauchy_enclosure


# =============================================================================
# Section 4: Exact Valuation & Chebyshev Sum Identity (Theorem 4.1)
# =============================================================================


def verify_section_4_valuation_and_chebyshev(spf: list[int], omega: list[int]) -> None:
    print(
        "[4/8] Verifying exact valuation and Chebyshev sum identity (k=1..4, n<=600)..."
    )
    primes_small = [p for p in range(2, 6000) if spf[p] == p]
    total_checked = 0
    for k in range(1, 5):
        seq = _first_k_almost_primes(omega, k, 600)
        acc_lcm = 1
        for n, an in enumerate(seq, 1):
            acc_lcm = math.lcm(acc_lcm, an)
            # Build exact expected product from Theorem 4.1
            prod_expected = 1
            for e in range(1, k + 1):
                bnd = _int_root_floor(an >> (k - e), e)
                for p in primes_small:
                    if p > bnd:
                        break
                    prod_expected *= p
            assert prod_expected == acc_lcm, (k, n, an)
            # Explicitly check v_2(L_n^(k)) == k
            assert (acc_lcm & ((1 << k) - 1)) == 0 and (acc_lcm & (1 << k)) != 0
            total_checked += 1
    assert total_checked == 2400
    print(
        f"  OK: {total_checked} exact big-integer LCM/Chebyshev identities verified (0 failures)."
    )


# =============================================================================
# Section 5: Unconditional Exact N_last^(1)(b) and N_last^(2)(b) (Theorem 4.3)
# =============================================================================


def verify_section_5_unconditional_n_last(spf: list[int], omega: list[int]) -> None:
    print("[5/8] Verifying unconditional N_last^(1)(b) and N_last^(2)(b)...")
    # 5A. k = 1: exact check up to n = 101; Rosser-Schoenfeld proves n >= 101 has log L/n > 0.84*ln(101) > 3.87 > ln(10)
    ps101 = _first_k_almost_primes(omega, 1, 101)
    expected_k1 = {2: 1, 3: 2, 4: 4, 5: 5, 6: 6, 7: 7, 8: 8, 9: 9, 10: 10}
    for b, exp_n in expected_k1.items():
        L = 1
        last_ge = 0
        for n, p in enumerate(ps101, 1):
            L *= p
            if b**n >= L:
                last_ge = n
        assert last_ge == exp_n, (b, last_ge, exp_n)
    assert 0.84 * math.log(101) > math.log(10)

    # 5B. k = 2: exact scan up to 600,000 + exact big-integer verification at every boundary
    seq2_600k = [n for n in range(2, 600_001) if omega[n] == 2]
    primes_300k = [p for p in range(2, 300_001) if spf[p] == p]
    theta_300k = [0.0] * 300_001
    t_acc = 0.0
    for x in range(2, 300_001):
        if spf[x] == x:
            t_acc += math.log(x)
        theta_300k[x] = t_acc

    def exact_L2(an: int) -> int:
        res = 1
        b1 = an // 2
        b2 = math.isqrt(an)
        for p in primes_300k:
            if p > b1:
                break
            res *= p
            if p <= b2:
                res *= p
        return res

    expected_k2 = {2: 0, 3: 7, 4: 44, 5: 251, 6: 1100, 7: 4351, 10: 103448}
    for b, exp_n in expected_k2.items():
        lb = math.log(b)
        last_ge = 0
        # Also catch any near-boundary index within 1e-6 for exact big-int check
        near_boundary: list[int] = []
        for n, an in enumerate(seq2_600k, 1):
            logL = theta_300k[an // 2] + theta_300k[math.isqrt(an)]
            diff = n * lb - logL
            if abs(diff) < 1e-4:
                near_boundary.append(n)
            if diff >= 0.0:
                last_ge = n
        # Exact big-int check on all near-boundary indices and at exp_n, exp_n+1
        check_set = set(near_boundary) | {exp_n + 1}
        if exp_n > 0:
            check_set.add(exp_n)
        for idx in sorted(check_set):
            L_ex = exact_L2(seq2_600k[idx - 1])
            ge_ex = (b**idx) >= L_ex
            if idx == exp_n:
                assert ge_ex, (b, idx)
            elif idx > exp_n:
                assert not ge_ex, (b, idx)
        assert last_ge == exp_n, (b, last_ge, exp_n)

    # 5C. Certified coarse-block prime sieve on [600,000, 20,000,000] for b = 10
    max_x = 20_000_000
    half_x = max_x // 2
    sieve = bytearray([1]) * (half_x + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, math.isqrt(half_x) + 1):
        if sieve[i]:
            sieve[i * i : half_x + 1 : i] = bytearray((half_x - i * i) // i + 1)

    checkpoints: list[int] = []
    X = 600_000
    while X < 800_000:
        checkpoints.append(X)
        X += 2_000
    while X < 1_500_000:
        checkpoints.append(X)
        X += 8_000
    while X < max_x:
        checkpoints.append(X)
        X = min(max_x, int(X * 1.03) + 1)
    checkpoints.append(max_x)

    small_ps = [p for p in range(2, math.isqrt(max_x) + 1) if sieve[p]]
    pi_queries: set[int] = set()
    th_queries: set[int] = set()
    for Xv in checkpoints:
        th_queries.add(Xv // 2)
        th_queries.add(math.isqrt(Xv))
        sx = math.isqrt(Xv)
        for p in small_ps:
            if p > sx:
                break
            pi_queries.add(Xv // p)

    pi_map: dict[int, int] = {}
    prev = 0
    pc = 0
    for q in sorted(pi_queries):
        pc += sieve.count(1, prev, q + 1)
        pi_map[q] = pc
        prev = q + 1

    # Conservative lower bound on theta(q) using block-left log(cur) rounded downward
    th_lb_map: dict[int, float] = {}
    step = 500
    t_lb = 0.0
    cur = 2
    for q in sorted(th_queries):
        while cur + step <= q:
            cnt = sieve.count(1, cur, cur + step)
            t_lb += cnt * math.nextafter(math.log(cur), 0.0)
            cur += step
        if cur <= q:
            cnt = sieve.count(1, cur, q + 1)
            t_lb += cnt * math.nextafter(math.log(cur), 0.0)
            cur = q + 1
        th_lb_map[q] = t_lb

    ln10_up = math.nextafter(math.log(10.0), math.inf)
    for i in range(len(checkpoints) - 1):
        X0, X1 = checkpoints[i], checkpoints[i + 1]
        sx1 = math.isqrt(X1)
        n2_x1 = 0
        for idx, p in enumerate(small_ps):
            if p > sx1:
                break
            n2_x1 += pi_map[X1 // p] - idx
        lhs = th_lb_map[X0 // 2] + th_lb_map[math.isqrt(X0)]
        assert lhs > n2_x1 * ln10_up, (X0, X1, lhs, n2_x1 * ln10_up)

    # 5D. Strictly monotone Rosser-Schoenfeld Abel-summation lower bound at x = 20,000,000 (P0 = 71)
    B_mertens = 0.26149721284764278
    P0 = 71
    ps_71 = [p for p in range(2, P0 + 1) if spf[p] == p]
    assert len(ps_71) == 20
    lP = math.log(P0)
    sP = sum(1.0 / p for p in ps_71)
    assert math.log(lP) + B_mertens - sP < 0.0
    C0 = sP - math.log(lP)
    u0 = math.log(max_x)
    # Monotonicity criteria at u0 = log(20,000,000)
    assert u0 / (u0 - lP) - (math.log(u0 - lP) + C0) < 0.0
    assert u0 / (u0 - lP) - 2.0 * math.log((u0 - lP) / lP) < 0.0
    num = 0.5 * (1.0 - 0.5 / (u0 - math.log(2.0)))
    den = (
        (math.log(u0 - lP) + C0) / u0
        + 3.0 * math.log((u0 - lP) / lP) / (u0 * u0)
        + sum(
            (math.log(p) / (u0 * (u0 - math.log(p))) + 1.5 / (u0 - math.log(p)) ** 2)
            / p
            for p in ps_71
        )
        + (1.0 + 3.0 / u0) * (8.0 / (u0**3) + 1.0 / (u0 * lP * lP))
    )
    rs_lb = num / den
    assert rs_lb > 2.308 > math.log(10.0), rs_lb
    print(
        f"  OK: N_last^(1)(2..10) & N_last^(2)(2..7,10) unconditionally proved "
        f"(RS62 bound at 2e7: {rs_lb:.5f} > ln 10 = {math.log(10):.5f})."
    )


# =============================================================================
# Section 6: Landau Trough & Three-Phase Non-Monotonic Reappearance (Sec. 5)
# =============================================================================


def verify_section_6_landau_trough(spf: list[int], omega: list[int]) -> None:
    print("[6/8] Verifying Landau trough & Three-Phase Non-Monotonic Reappearance...")
    # 6A. Analytic x_k^* and f_k^min values (to 4+ sig figs) and geometric decay
    f2 = math.e / 2.0
    f3 = (math.e**2) / 8.0
    f4 = (math.e**3) / 36.0
    assert f2 > math.log(3.0)
    assert math.log(2.0) < f3 < math.log(3.0)
    assert f4 < math.log(2.0)

    expected_xk_table = {
        2: 1.52e1,
        3: 1.62e3,
        4: 5.28e8,
        5: 5.15e23,
        6: 2.85e64,
    }
    expected_fk_table = {
        2: 1.359141,
        3: 0.923632,
        4: 0.557932,
        5: 0.319911,
        6: 0.178096,
        7: 0.097277,
        8: 0.052432,
    }
    for k in range(2, 9):
        fk = math.factorial(k - 1) / ((k - 1) ** (k - 1)) * ((math.e / 2.0) ** (k - 1))
        assert abs(fk - expected_fk_table[k]) < 1e-6, (k, fk, expected_fk_table[k])
        if k <= 6:
            xk = math.exp(math.e ** (k - 1))
            assert abs(xk - expected_xk_table[k]) / xk < 5e-3, (
                k,
                xk,
                expected_xk_table[k],
            )
            # Also verify 4-sig-fig precision against high-precision reference values
            ref_4sig = {2: 15.154, 3: 1618.2, 4: 5.2849e8, 5: 5.1484e23, 6: 2.8511e64}[
                k
            ]
            assert abs(xk - ref_4sig) / xk < 1e-4, (k, xk, ref_4sig)

    for k in range(2, 20):
        fk = math.factorial(k - 1) / ((k - 1) ** (k - 1)) * ((math.e / 2.0) ** (k - 1))
        fk1 = math.factorial(k) / (k**k) * ((math.e / 2.0) ** k)
        assert fk1 <= (math.e / 4.0) * fk + 1e-15

    # 6B. Elementary Theorem 5.2 contraction proof for k >= 9
    def R_val(k: int) -> float:
        lly = (k - 1) - math.log(k + 1)
        return math.exp(
            math.lgamma(k) - (k - 1) * math.log(2.0) + (k - 1) - (k - 1) * math.log(lly)
        )

    assert R_val(9) < 0.423
    assert 1.01624 * R_val(9) < 0.431 < math.log(2.0)
    for k in range(9, 40):
        assert (
            R_val(k + 1) / R_val(k)
            < 0.5 * (k / (k - math.log(k + 2))) * ((k + 1) / k) ** 2
            < 0.85
        )

    # 6C. Exact big-integer verification of k = 4, b = 2 reappearance window & all 29 intervals
    limit = len(omega) - 1  # 600,000
    primes_all = [p for p in range(2, limit + 1) if spf[p] == p]
    theta = [0.0] * (limit + 1)
    acc = 0.0
    for x in range(2, limit + 1):
        if spf[x] == x:
            acc += math.log(x)
        theta[x] = acc

    def exact_Lk(an: int, k: int) -> int:
        res = 1
        for e in range(1, k + 1):
            bnd = _int_root_floor(an >> (k - e), e)
            for p in primes_all:
                if p > bnd:
                    break
                res *= p
        return res

    seq4 = [n for n in range(2, limit + 1) if omega[n] == 4]
    ln2 = math.log(2.0)
    ge_intervals: list[tuple[int, int]] = []
    in_ge = False
    start = 0
    for n, an in enumerate(seq4, 1):
        logL = sum(theta[_int_root_floor(an >> (4 - e), e)] for e in range(1, 5))
        cond = (n * ln2) >= logL
        if cond and not in_ge:
            in_ge = True
            start = n
        elif not cond and in_ge:
            in_ge = False
            ge_intervals.append((start, n - 1))
    if in_ge:
        ge_intervals.append((start, len(seq4)))

    assert len(ge_intervals) == 29, len(ge_intervals)
    finite_iv4 = ge_intervals[:-1]
    assert len(finite_iv4) == 28, len(finite_iv4)
    assert ge_intervals[0] == (6100, 6101), ge_intervals[0]
    assert finite_iv4[-1][1] < 7453, finite_iv4[-1]
    assert ge_intervals[-1][0] == 7454, ge_intervals[-1]

    # Exact big-integer check of EVERY endpoint of all 29 intervals!
    endpoints: set[int] = set()
    for s, e in ge_intervals:
        for idx in (s - 1, s, e, e + 1):
            if 1 <= idx <= 10_000:
                endpoints.add(idx)
    for idx in sorted(endpoints):
        L_ex = exact_Lk(seq4[idx - 1], 4)
        ex_ge = (1 << idx) >= L_ex
        logL = sum(
            theta[_int_root_floor(seq4[idx - 1] >> (4 - e), e)] for e in range(1, 5)
        )
        fl_ge = (idx * ln2) >= logL
        assert ex_ge == fl_ge, (idx, ex_ge, fl_ge)

    # Verify specific headline indices for k = 4, b = 2
    assert seq4[6099 - 1] == 33675 and (1 << 6099) < exact_Lk(33675, 4)
    assert seq4[6100 - 1] == 33678 and (1 << 6100) >= exact_Lk(33678, 4)
    assert seq4[6101 - 1] == 33687 and (1 << 6101) >= exact_Lk(33687, 4)
    assert (
        seq4[6102 - 1] == 33688
        and 33688 == 8 * 4211
        and spf[4211] == 4211
        and (1 << 6102) < exact_Lk(33688, 4)
    )
    assert seq4[7453 - 1] == 40977 and (1 << 7453) < exact_Lk(40977, 4)
    assert seq4[7454 - 1] == 40995 and (1 << 7454) >= exact_Lk(40995, 4)

    # 6D. Exact big-integer first b = 2 reappearance for k = 5, 6, 7, 8
    expected_reapp_b2 = {
        5: (535, 5848),
        6: (324, 6992),
        7: (244, 10320),
        8: (247, 20592),
    }
    for k, (exp_n, exp_a) in expected_reapp_b2.items():
        seqk = _first_k_almost_primes(omega, k, exp_n + 2)
        L = 1
        first_hit = None
        for n, an in enumerate(seqk, 1):
            L = math.lcm(L, an)
            if (1 << n) >= L:
                first_hit = (n, an)
                break
        assert first_hit == (exp_n, exp_a), (k, first_hit, (exp_n, exp_a))

    # 6E. Exact k = 3 trough minimum (n = 423, a_n = 1675) and k = 3, b = 3 reappearance (n = 17, 9 finite + 10th continuous)
    seq3 = [n for n in range(2, limit + 1) if omega[n] == 3]
    L3 = 1
    iv3: list[tuple[int, int]] = []
    in_ge3 = False
    start3 = 0
    for n in range(1, 501):
        L3 = math.lcm(L3, seq3[n - 1])
        cond3 = (3**n) >= L3
        if cond3 and not in_ge3:
            in_ge3 = True
            start3 = n
        elif not cond3 and in_ge3:
            in_ge3 = False
            iv3.append((start3, n - 1))
    if in_ge3:
        iv3.append((start3, 500))
    finite_iv3 = iv3[:-1]
    assert len(iv3) == 10, len(iv3)
    assert len(finite_iv3) == 9, len(finite_iv3)
    assert iv3[0] == (17, 17) and seq3[17 - 1] == 75, (iv3[0], seq3[16])
    assert finite_iv3[-1] == (83, 84), finite_iv3[-1]
    assert iv3[-1][0] == 87, iv3[-1]
    min_r3 = min(
        (sum(theta[_int_root_floor(an >> (3 - e), e)] for e in range(1, 4)) / n, n, an)
        for n, an in enumerate(seq3, 1)
    )
    assert min_r3[1] == 423 and min_r3[2] == 1675, min_r3
    print(
        f"  OK: k=4,b=2 (28 finite + 29th continuous, 6100..7454, {len(endpoints)} exact big-int checks), "
        f"k=5..8 first reappearances, k=3 trough (n=423, a=1675; 9 finite + 10th continuous), and k>=9 contraction verified."
    )


# =============================================================================
# Section 7: Exact Growth Trajectory Checkpoints (Table 4)
# =============================================================================


def verify_section_7_table_checkpoints(spf: list[int], omega: list[int]) -> None:
    print(
        "[7/8] Verifying exact growth-trajectory checkpoint table (k=1..4, n<=600)..."
    )
    expected_n600 = {
        1: (4409, 6245, 7.213614),
        2: (2098, 1514, 1.748047),
        3: (2378, 856, 0.988200),
        4: (3666, 674, 0.778417),
    }
    for k, (exp_a, exp_bl, exp_rat) in expected_n600.items():
        seq = _first_k_almost_primes(omega, k, 600)
        L = 1
        for a in seq:
            L = math.lcm(L, a)
        assert seq[-1] == exp_a and L.bit_length() == exp_bl
        bl = L.bit_length()
        shift = max(0, bl - 52)
        logL = shift * math.log(2.0) + math.log(L >> shift)
        assert abs(logL / 600.0 - exp_rat) < 1e-6, (k, logL / 600.0, exp_rat)
    print("  OK: Growth trajectory checkpoints match Table 4 to 6 decimal places.")


# =============================================================================
# Section 8: Secondary Differential Cross-Check Against `ceexp` (Dual Backend)
# =============================================================================


def _concat_base_digits(seq: list[int], b: int, n_digits: int) -> list[int]:
    digs: list[int] = []
    for val in seq:
        digs.extend(_digits_in_base(val, b))
        if len(digs) >= n_digits:
            return digs[:n_digits]
    raise RuntimeError(f"Sequence too short for {n_digits} base-{b} digits")


def verify_section_8_ceexp_crosscheck(
    omega: list[int],
    *,
    write_certs: bool = False,
    cauchy_enclosure: dict[str, object] | None = None,
) -> None:
    print(
        "[8/8] Secondary differential cross-check against `ceexp` (default & force_stdlib)..."
    )
    repo_src = Path(__file__).resolve().parents[2] / "src"
    if repo_src.is_dir() and str(repo_src) not in sys.path:
        sys.path.insert(0, str(repo_src))
    import ceexp
    from ceexp import _backend

    active_backend = "gmpy2" if _backend.HAS_GMPY2 else "stdlib"
    seqs = {k: _first_k_almost_primes(omega, k, 120) for k in range(1, 6)}

    test_cases: list[tuple[int, int, int, int]] = [
        # (k, b, n_digits, max_terms)
        (1, 10, 40, 5),
        (1, 11, 40, 5),
        (2, 18, 45, 5),
        (2, 21, 45, 5),
        (2, 40, 45, 5),
        (2, 52, 45, 5),
        (2, 462, 45, 6),
        (2, 466, 45, 6),
        (2, 517, 55, 6),
        (2, 521, 55, 6),
        (2, 112, 45, 5),
        (2, 116, 45, 5),
        (2, 224, 45, 5),
        (2, 228, 45, 5),
        (2, 61, 45, 5),
        (2, 65, 45, 5),
        (2, 125, 45, 5),
        (2, 129, 45, 5),
        (2, 544473, 20, 6),
        (2, 544477, 20, 6),
        (2, 592916394093, 20, 7),
        (2, 592916394097, 20, 7),
        (2, 703099700779754322513769, 20, 8),
        (2, 703099700779754322513773, 20, 8),
        (2, 10**24 + 1, 20, 8),
        (2, 10**6 + 1, 15, 6),
        (3, 34, 40, 5),
        (3, 41, 45, 5),
        (3, 49, 45, 5),
        (3, 410, 45, 5),
        (3, 418, 45, 5),
        (4, 66, 40, 5),
        (4, 65, 40, 5),
        (5, 130, 40, 5),
        (5, 129, 40, 5),
    ]

    def run_ceexp_checks() -> int:
        count = 0
        for k, b, nd, mt in test_cases:
            lo, hi = _concat_interval(seqs[k], b, nd)
            for mode, oracle_fn in ORACLE_MAPS.items():
                expected = oracle_fn(lo, hi, mt)
                cert = ceexp.certify_rational_interval(mode, lo, hi, max_terms=mt)
                ver = ceexp.verify_certificate(cert, strict_maximal=True)
                assert ver.ok and ver.status == "OK", (k, b, mode, ver)
                assert list(cert.terms) == expected, (k, b, mode, cert.terms, expected)
                count += 1
        return count

    n_default = run_ceexp_checks()
    with _backend.force_stdlib():
        assert _backend.gmpy2 is None
        n_stdlib = run_ceexp_checks()
    assert n_default == n_stdlib == len(test_cases) * 4

    # Deterministic JSON certificates for SE_b sharpness witnesses
    paper_dir = Path(__file__).resolve().parent
    cert_path = paper_dir / "paper10_certificates.json"
    witness_specs: list[tuple[int, str, int]] = [
        (462, "pierce_b4_fail", 15),
        (466, "pierce_b4_pass", 15),
        (517, "engel_a5_fail", 15),
        (521, "engel_a5_pass", 15),
        (544473, "engel_a6_fail", 15),
        (544477, "engel_a6_pass", 15),
        (592916394093, "engel_a7_fail", 20),
        (592916394097, "engel_a7_pass", 20),
        (703099700779754322513769, "engel_a8_fail", 20),
        (703099700779754322513773, "engel_a8_pass", 20),
        (10**6 + 1, "engel_a6_asymptotic", 15),
    ]
    if write_certs:
        assert cauchy_enclosure is not None, "cauchy_enclosure required for write_certs"
        records: list[dict[str, object]] = []
        for b, role, nd in witness_specs:
            digs = _concat_base_digits(seqs[2], b, nd)
            for mode in ORACLE_MAPS:
                c = ceexp.certify_expansion(mode, digs, base=b)
                assert c.max_terms is None, (b, mode, c.max_terms)
                ver = ceexp.verify_certificate(c, strict_maximal=True)
                assert ver.ok and ver.status == "OK", (b, mode, ver)
                records.append(
                    {"constant": f"SE_{b}", "role": role, "certificate": c.to_dict()}
                )
        payload = {
            "paper": "P10",
            "ceexp_version": ceexp.__version__,
            "strict_maximal": True,
            "cauchy_pole_enclosure": cauchy_enclosure,
            "certificates": records,
        }
        cert_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    assert cert_path.is_file(), f"Missing committed certificates file: {cert_path}"
    loaded = json.loads(cert_path.read_text(encoding="utf-8"))
    certs_list = loaded["certificates"]
    assert len(certs_list) == len(witness_specs) * len(ORACLE_MAPS)

    # Verify standalone Cauchy pole enclosure object (interval, precision, sha256)
    saved_enclosure = loaded["cauchy_pole_enclosure"]
    saved_sha = saved_enclosure["sha256"]
    saved_core = {k: v for k, v in saved_enclosure.items() if k != "sha256"}
    recomputed_sha = hashlib.sha256(
        json.dumps(saved_core, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    assert saved_sha == recomputed_sha, (saved_sha, recomputed_sha)
    if cauchy_enclosure is not None:
        assert saved_enclosure == cauchy_enclosure, "JSON Cauchy enclosure mismatch"

    def verify_saved_certs() -> None:
        for rec in certs_list:
            c = ceexp.ExpansionCertificate.from_dict(rec["certificate"])
            assert c.max_terms is None, (
                rec["constant"],
                rec["role"],
                c.algorithm,
                c.max_terms,
            )
            ver = ceexp.verify_certificate(c, strict_maximal=True)
            assert ver.ok and ver.status == "OK", (
                rec["constant"],
                rec["role"],
                c.algorithm,
                ver,
            )

    verify_saved_certs()
    with _backend.force_stdlib():
        assert _backend.gmpy2 is None
        verify_saved_certs()

    cert_sha256 = hashlib.sha256(cert_path.read_bytes()).hexdigest()
    readme_path = paper_dir / "README.md"
    if not write_certs and readme_path.is_file():
        readme_text = readme_path.read_text(encoding="utf-8")
        assert cert_sha256 in readme_text, (
            f"README.md JSON SHA-256 stale; expected {cert_sha256}"
        )
        assert f"{len(certs_list)} `strict_maximal=True` certificates" in readme_text, (
            f"README.md missing certificate count {len(certs_list)}"
        )
        assert (
            "build artifact (not committed; hash depends on TeX distribution)"
            in readme_text
        ), "README.md missing non-reproducible PDF artifact note"
        m_pp = re.search(
            r"almost-prime-expansions-and-lcm-extinction\.pdf`,\s*(\d+)\s+pp\.",
            readme_text,
        )
        assert m_pp is not None, "README.md missing compiled PDF page count"
        readme_pages = int(m_pp.group(1))
        log_path = paper_dir / "almost-prime-expansions-and-lcm-extinction.log"
        if log_path.is_file():
            log_text = log_path.read_text(encoding="utf-8", errors="replace")
            m_log = re.search(
                r"Output written on almost-prime-expansions-and-lcm-extinction\.pdf \((\d+) pages?,",
                log_text,
            )
            if m_log is not None:
                log_pages = int(m_log.group(1))
                assert log_pages == readme_pages, (
                    f"README page count ({readme_pages} pp.) != TeX log ({log_pages} pp.)"
                )

    print(
        f"  OK: {n_default} certifications + {len(certs_list)} strict-maximal JSON certificates "
        f"+ Cauchy enclosure ({saved_sha[:12]}...) matched pure-Python oracle identically under default "
        f"({active_backend}) and force_stdlib() (0 discrepancies; JSON sha256={cert_sha256[:12]}...)."
    )


def main() -> int:
    t0 = time.perf_counter()
    write_certs = "--write-certs" in sys.argv[1:]
    spf, omega = _sieve_spf_and_omega(600_000)

    verify_section_1_prefix(omega)
    verify_section_2_universal_laws(omega)
    cauchy_enclosure = verify_section_3_deep_se_and_k3(omega)
    verify_section_4_valuation_and_chebyshev(spf, omega)
    verify_section_5_unconditional_n_last(spf, omega)
    verify_section_6_landau_trough(spf, omega)
    verify_section_7_table_checkpoints(spf, omega)
    verify_section_8_ceexp_crosscheck(
        omega, write_certs=write_certs, cauchy_enclosure=cauchy_enclosure
    )

    elapsed = time.perf_counter() - t0
    print(f"\nALL 8 VERIFICATION SUITES PASSED in {elapsed:.2f}s (0 failures).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
