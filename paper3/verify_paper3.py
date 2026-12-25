#!/usr/bin/env python3
"""Exact verification suite and LaTeX table generator for Paper 3:
"Doubly-Exponential Luroth Traps, Pierce Reflection, Formal Laurent Duality,
and Divisor-Spectrum Menu Densities".

Uses exact Python `fractions.Fraction`, exact quadratic-field arithmetic
in Q(sqrt(D)), exact rational interval arithmetic, an independent pure-Python
formal Laurent & menu oracle (zero calls to `ceexp.laurent`), and
`ceexp.laurent` imported relative to the repository root.
Zero floating-point approximations are used in any mathematical assertion.

Running this script verifies every theorem in the manuscript, regenerates
the 100% deterministic mathematical tables in `paper3/tables_generated.tex`,
and prints timing/memory benchmarks to stdout (pass `--write-benchmarks` to
also update `paper3/benchmarks_generated.tex`).
"""
from __future__ import annotations

import argparse
import itertools
import math
import sys
import time
import tracemalloc
from fractions import Fraction
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from ceexp.laurent import (  # noqa: E402
    formal_engel_tree,
    formal_pierce_tree,
    trace_formal_branch,
)

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")

# =============================================================================
# Helper utilities: exact expansions for Fractions, quadratic irrationals,
# and certified rational intervals [lo, hi].
# =============================================================================


def pierce_exact_fraction(x: Fraction) -> list[int]:
    """Exact greedy Pierce expansion of a rational x in (0, 1)."""
    if not (0 < x < 1):
        raise ValueError(f"x must be in (0, 1), got {x}")
    out: list[int] = []
    cur = x
    while cur > 0:
        b = cur.denominator // cur.numerator
        out.append(b)
        cur = 1 - b * cur
    return out


def eval_pierce(terms: list[int]) -> Fraction:
    """Evaluate finite Pierce expansion [b_1, ..., b_n] exactly."""
    total = Fraction(0)
    prod = 1
    for i, b in enumerate(terms):
        prod *= b
        if i % 2 == 0:
            total += Fraction(1, prod)
        else:
            total -= Fraction(1, prod)
    return total


def is_canonical_finite_pierce(terms: list[int]) -> bool:
    """Canonicality criterion for finite greedy Pierce expansions."""
    if not terms or terms[0] < 1:
        return False
    for i in range(len(terms) - 1):
        if terms[i] >= terms[i + 1]:
            return False
    return not (len(terms) >= 2 and terms[-1] < terms[-2] + 2)


def pierce_reflect_rule(terms: list[int]) -> list[int]:
    """Exact piecewise involution mapping Pierce(x) -> Pierce(1 - x) on (0, 1)."""
    if terms == [2]:
        return [2]
    if terms[0] == 1:
        return terms[1:]
    return [1] + terms


def engel_exact_fraction(x: Fraction, max_terms: int = 50) -> list[int]:
    """Exact greedy Engel expansion of a rational x in (0, 1)."""
    out: list[int] = []
    cur = x
    while cur > 0 and len(out) < max_terms:
        a = -(-cur.denominator // cur.numerator)
        out.append(a)
        cur = a * cur - 1
    return out


def luroth_exact_fraction(x: Fraction, max_terms: int = 50) -> list[int]:
    """Exact greedy Luroth expansion of a rational x in (0, 1].

    Cylinders: I_2 = [1/2, 1] and I_a = [1/a, 1/(a-1)) for a >= 3.
    """
    out: list[int] = []
    cur = x
    while cur > 0 and len(out) < max_terms:
        if cur == 1:
            a = 2
        else:
            a = -(-cur.denominator // cur.numerator)
        out.append(a)
        cur = (a - 1) * (a * cur - 1)
    return out


def certified_pierce_interval(lo: Fraction, hi: Fraction, max_terms: int) -> list[int]:
    """Certified Pierce prefix for any x in [lo, hi] subset (0, 1)."""
    assert 0 < lo <= hi < 1
    out: list[int] = []
    while len(out) < max_terms and lo > 0:
        b_lo = hi.denominator // hi.numerator
        b_hi = lo.denominator // lo.numerator
        if b_lo != b_hi:
            break
        b = b_lo
        out.append(b)
        lo, hi = 1 - b * hi, 1 - b * lo
        if lo < 0:
            break
    return out


def certified_engel_interval(lo: Fraction, hi: Fraction, max_terms: int) -> list[int]:
    """Certified Engel prefix for any x in [lo, hi] subset (0, 1]."""
    assert 0 < lo <= hi <= 1
    out: list[int] = []
    while len(out) < max_terms and lo > 0:
        a_lo = -(-hi.denominator // hi.numerator)
        a_hi = -(-lo.denominator // lo.numerator)
        if a_lo != a_hi:
            break
        a = a_lo
        out.append(a)
        lo, hi = a * lo - 1, a * hi - 1
        if lo < 0:
            break
    return out


# =============================================================================
# Exact quadratic field Q(sqrt(D)) arithmetic (zero floats)
# =============================================================================


def _quad_inv_params(a: int, b: int, c: int, D: int) -> tuple[int, int, int]:
    """For x = (a + b*sqrt(D))/c > 0, return (P, Q, R) with R > 0 and 1/x = (P + Q*sqrt(D))/R."""
    P, Q, R = -c * a, c * b, b * b * D - a * a
    if R < 0:
        P, Q, R = -P, -Q, -R
    assert R > 0
    return P, Q, R


def quad_ceil_inv(a: int, b: int, c: int, D: int) -> int:
    """Exact ceil(c / (a + b*sqrt(D))) for non-square D and b != 0."""
    P, Q, R = _quad_inv_params(a, b, c, D)
    s = math.isqrt(Q * Q * D)
    if Q > 0:
        return (P + s) // R + 1
    return (P - s - 1) // R + 1


def quad_floor_inv(a: int, b: int, c: int, D: int) -> int:
    """Exact floor(c / (a + b*sqrt(D))) for non-square D and b != 0."""
    P, Q, R = _quad_inv_params(a, b, c, D)
    s = math.isqrt(Q * Q * D)
    if Q > 0:
        return (P + s) // R
    return (P - s - 1) // R


def luroth_quad_exact(
    a: int, b: int, c: int, D: int, steps: int
) -> tuple[list[int], list[tuple[int, int, int]]]:
    """Exact Luroth expansion and normalized states of (a + b*sqrt(D))/c."""
    out: list[int] = []
    states: list[tuple[int, int, int]] = []
    for _ in range(steps):
        g = math.gcd(math.gcd(abs(a), abs(b)), abs(c))
        a //= g
        b //= g
        c //= g
        states.append((a, b, c))
        k = quad_ceil_inv(a, b, c, D)
        out.append(k)
        a, b = (k - 1) * (k * a - c), (k - 1) * k * b
    return out, states


def pierce_quad_exact(a: int, b: int, c: int, D: int, steps: int) -> list[int]:
    """Exact Pierce expansion of (a + b*sqrt(D))/c in (0, 1)."""
    out: list[int] = []
    for _ in range(steps):
        g = math.gcd(math.gcd(abs(a), abs(b)), abs(c))
        a //= g
        b //= g
        c //= g
        k = quad_floor_inv(a, b, c, D)
        out.append(k)
        a, b = c - k * a, -k * b
    return out


def is_trap_state(a: int, b: int, c: int, D: int) -> int | None:
    """If (a + b*sqrt(D))/c == y(u) for some integer u >= 2, return u; else None."""
    if c != 1 or b % (2 * D) != 0 or (a - 1) % D != 0:
        return None
    # 1 - a = (u^2 - 1)(2u^2 - 1) => 2u^4 - 3u^2 + a = 0 => u^2 = (3 + sqrt(9 - 8a)) / 4
    disc = 9 - 8 * a
    if disc < 0:
        return None
    sd = math.isqrt(disc)
    if sd * sd != disc or (3 + sd) % 4 != 0:
        return None
    u2 = (3 + sd) // 4
    u = math.isqrt(u2)
    if u < 2 or u * u != u2 or (u2 - 1) % D != 0:
        return None
    k2 = (u2 - 1) // D
    k = math.isqrt(k2)
    if k * k != k2:
        return None
    if b == 2 * u * (u2 - 1) * k:
        return u
    return None


# =============================================================================
# VERIFICATION 1: Theorem 1 (Luroth Trap Manifold, Direct-Entry Iff, 2-Adic Obstruction)
# =============================================================================


def verify_theorem_1() -> dict[str, object]:
    print("=" * 72)
    print("THEOREM 1: Luroth Invariant Trap Manifold, Direct-Entry Iff & 2-Adic Obstruction")
    print("=" * 72)

    # 1a. Verify Luroth cylinder boundaries I_2 = [1/2, 1], I_a = [1/a, 1/(a-1)) (a >= 3)
    assert luroth_exact_fraction(Fraction(1, 1), max_terms=6) == [2, 2, 2, 2, 2, 2]
    for a in range(2, 21):
        # Left endpoint 1/a belongs to I_a and terminates with [a]
        assert luroth_exact_fraction(Fraction(1, a), max_terms=5) == [a]
        # Interior point strictly between 1/a and 1/(a-1) (for a >= 3) or 1/2 and 1 (a == 2)
        hi_end = Fraction(1, 1) if a == 2 else Fraction(1, a - 1)
        mid = (Fraction(1, a) + hi_end) / 2
        assert luroth_exact_fraction(mid, max_terms=5)[0] == a

    # 1b. Exact Luroth trap verification for m = 2..35
    pow2_plus_1 = {2**r + 1 for r in range(6)}  # {2, 3, 5, 9, 17, 33}
    table_rows: list[dict[str, object]] = []
    generic_max: dict[int, int] = {}

    for m in range(2, 36):
        D = m * m - 1
        r = (m - 1).bit_length() - 1
        expected_run = r + 1

        steps = 25 if m in pow2_plus_1 else 80
        l_terms, l_states = luroth_quad_exact(-(m - 1), 1, 1, D, steps)

        run_len = 0
        while run_len < len(l_terms) and l_terms[run_len] == 2:
            run_len += 1
        assert run_len == expected_run, f"m={m}: run_len={run_len} != {expected_run}"

        ym_state = (-(m * m * (2 * m * m - 3)), 2 * m * (m * m - 1), 1)
        state_after_L_plus_1 = l_states[expected_run + 1]

        p_terms = pierce_quad_exact(-(m - 1), 1, 1, D, 11)
        expected_p = [1]
        c_val = 2 * m
        for _ in range(5):
            expected_p.extend([c_val - 1, c_val + 1])
            c_val = c_val**3 - 3 * c_val
        assert p_terms == expected_p, f"m={m}: Pierce mismatch"

        if m in pow2_plus_1:
            assert state_after_L_plus_1 == ym_state
            expected_l: list[int] = [2] * (r + 1) + [m + 1]
            u = m
            while len(expected_l) < steps:
                expected_l.extend([2, 2, 2 * u * u])
                u = 2 * u * u - 1
            assert l_terms == expected_l[:steps]
            table_rows.append(
                {
                    "m": m,
                    "r": r,
                    "L": expected_run,
                    "is_trap": True,
                    "l_head": l_terms[: expected_run + 7],
                    "p_head": p_terms[:5],
                }
            )
        else:
            assert state_after_L_plus_1 != ym_state
            assert max(l_terms) < 10**7
            generic_max[m] = max(l_terms)
            if m in (4, 6, 7):
                table_rows.append(
                    {
                        "m": m,
                        "r": r,
                        "L": expected_run,
                        "is_trap": False,
                        "l_head": l_terms[:8],
                        "l_max80": max(l_terms),
                        "p_head": p_terms[:5],
                    }
                )

    # 1c. Verify Case D of 2-adic obstruction: m = 2^(r+1) - 1 for r = 2..15
    for r in range(2, 16):
        m = 2 ** (r + 1) - 1
        D = m * m - 1
        l_terms, l_states = luroth_quad_exact(-(m - 1), 1, 1, D, r + 4)
        assert l_terms[: r + 3] == [2] * (r + 1) + [3, 2]
        b_after = l_states[r + 3][1]
        assert b_after == 3 * (2 ** (r + 3)) < 2 * m * D

    # 1d. Deeper search for late entry into ANY higher Pell trap y(u_j) for m = 2..49 (300 steps)
    pow2_all = {2**r + 1 for r in range(10)}
    late_search_count = 0
    for m in range(2, 50):
        if m in pow2_all:
            continue
        late_search_count += 1
        D = m * m - 1
        a, b = -(m - 1), 1
        for _ in range(300):
            assert is_trap_state(a, b, 1, D) is None, f"Unexpected late hit for m={m}"
            k = quad_ceil_inv(a, b, 1, D)
            a, b = (k - 1) * (k * a - 1), k * (k - 1) * b

    # 1e. Genuine late-entry quadratic irrationals: phi - 1 and frac(sqrt(D)) for D in {12, 32, 42}
    late_examples = [
        ("phi - 1", -1, 1, 2, 5, 6, 9, [2, 5, 2, 3, 2, 4]),
        ("frac(sqrt(12))", -3, 1, 1, 12, 4, 7, [3, 2, 2, 8]),
        ("frac(sqrt(32))", -5, 1, 1, 32, 5, 17, [2, 4, 2, 2, 18]),
        ("frac(sqrt(42))", -6, 1, 1, 42, 5, 13, [3, 2, 2, 2, 14]),
    ]
    for label, a0, b0, c0, D, hit_step, u0, prefix in late_examples:
        terms, states = luroth_quad_exact(a0, b0, c0, D, hit_step + 15)
        assert terms[:hit_step] == prefix, f"{label}: prefix {terms[:hit_step]} != {prefix}"
        assert is_trap_state(*states[hit_step], D) == u0, f"{label}: state {states[hit_step]}"
        expected = list(prefix)
        u = u0
        while len(expected) < hit_step + 15:
            expected.extend([2, 2, 2 * u * u])
            u = 2 * u * u - 1
        assert terms == expected[: hit_step + 15], f"{label}: trap continuation mismatch"

    print(
        f"  [PASS] Cylinder boundaries verified; m=2..35 exact trap iff at {sorted(pow2_plus_1)}; "
        f"Case D (m=2^(r+1)-1, r=2..15) verified; {late_search_count} non-(2^r+1) values "
        f"(m<=49) checked 300 exact steps (0 hits, max digit for m<=35 in 80 steps = "
        f"{max(generic_max.values())}); 4 genuine late-entry examples verified. 0 errors."
    )
    return {
        "rows": table_rows,
        "generic_max": max(generic_max.values()),
        "generic_argmax": max(generic_max, key=generic_max.get),
    }


def _chebyshev_tu(n: int, u: int) -> tuple[int, int]:
    """Return exact (T_n(u), U_{n-1}(u)) via Chebyshev recurrence for n >= 1."""
    t_prev, t_cur = 1, u
    u_prev, u_cur = 0, 1
    for _ in range(2, n + 1):
        t_prev, t_cur = t_cur, 2 * u * t_cur - t_prev
        u_prev, u_cur = u_cur, 2 * u * u_cur - u_prev
    return t_cur, u_cur


def _chebyshev_tu_poly(n: int) -> tuple[tuple[int, ...], tuple[int, ...]]:
    """Return exact integer-coefficient polynomials (T_n(u), U_{n-1}(u)) in ascending u."""
    t_prev, t_cur = [1], [0, 1]
    u_prev, u_cur = [0], [1]
    for _ in range(2, n + 1):
        t_next = [0] + [2 * c for c in t_cur]
        for idx, c in enumerate(t_prev):
            t_next[idx] -= c
        t_prev, t_cur = t_cur, t_next
        u_next = [0] + [2 * c for c in u_cur]
        for idx, c in enumerate(u_prev):
            u_next[idx] -= c
        u_prev, u_cur = u_cur, u_next
    return tuple(t_cur), tuple(u_cur)


def _luroth_preimage_p_m(digits: list[int]) -> tuple[int, int]:
    """Return (p, M) such that (tau_{a_1} o ... o tau_{a_N})(y) = (p + y) / M."""
    m_prod = 1
    p_frac = Fraction(0)
    for a in reversed(digits):
        p_frac = Fraction(1, a) + p_frac / (a * (a - 1))
        m_prod *= a * (a - 1)
    p_exact = p_frac * m_prod
    assert p_exact.denominator == 1
    return int(p_exact), m_prod


def verify_chebyshev_and_classification() -> None:
    """Verify Angle-Doubling Conjugacy, Higher Chebyshev Traps T_n, and Classification Prop."""
    print("\n" + "=" * 72)
    print("CHEBYSHEV CONJUGACY, HIGHER T_n TRAPS & QUADRATIC CLASSIFICATION")
    print("=" * 72)

    # 1. Angle-Doubling Conjugacy Proposition: u_k = cosh(2^(k-1) arccosh u) = T_{2^(k-1)}(u)
    conj_checks = 0
    for u in range(2, 21):
        d_u = u * u - 1
        y_a, y_b = -(u * u * (2 * u * u - 3)), 2 * u * (u * u - 1)
        # Verify y(u) = 1 - (1 - alpha(u)^2)^2 / 4 in Q(sqrt(u^2 - 1))
        # alpha(u)^2 = (2u^2 - 1) - 2u*sqrt(d_u)
        a2_a, a2_b = 2 * u * u - 1, -2 * u
        one_minus_a2_a, one_minus_a2_b = 1 - a2_a, -a2_b
        sq_a = one_minus_a2_a * one_minus_a2_a + one_minus_a2_b * one_minus_a2_b * d_u
        sq_b = 2 * one_minus_a2_a * one_minus_a2_b
        assert 4 * y_a == 4 - sq_a and 4 * y_b == -sq_b

        u_cur = u
        # Track T_L^{3(k-1)}(y(u)) exact states across k = 1..5
        terms, states = luroth_quad_exact(y_a, y_b, 1, d_u, 15)
        for k in range(1, 6):
            t_pow, u_pow = _chebyshev_tu(1 << (k - 1), u)
            assert t_pow == u_cur
            st_a, st_b, st_c = states[3 * (k - 1)]
            assert st_c == 1
            exp_a = -(u_cur * u_cur * (2 * u_cur * u_cur - 3))
            # Note sqrt(u_cur^2 - 1) = U_{2^(k-1)-1}(u) * sqrt(u^2 - 1)
            assert (u_cur * u_cur - 1) == d_u * (u_pow * u_pow)
            assert st_a == exp_a and st_b == 2 * u_cur * (u_cur * u_cur - 1) * u_pow
            if k < 5:
                assert terms[3 * (k - 1) : 3 * k] == [2, 2, 2 * u_cur * u_cur]
            u_cur = 2 * u_cur * u_cur - 1
            conj_checks += 1
        # Verify dyadic T_{2^r} return for r = 1..4
        for r in range(1, 5):
            t_2r, _ = _chebyshev_tu(1 << r, u)
            assert is_trap_state(*states[3 * r], d_u) == t_2r

    # 2. Higher Chebyshev Traps T_n: Luroth 2-adic impossibility for odd n vs Pierce T_3/T_{3^r}
    for n_odd in (3, 5, 7, 9):
        t_poly, u_poly = _chebyshev_tu_poly(n_odd)
        # U_{n-1}(u) === 1 (mod 2) identically as a polynomial
        assert u_poly[0] % 2 != 0 and all(c % 2 == 0 for c in u_poly[1:])
        # T_n(u) === +-u (mod 2) identically as a polynomial
        assert t_poly[0] == 0 and abs(t_poly[1]) % 2 == 1
        assert all(c % 2 == 0 for idx, c in enumerate(t_poly) if idx != 1)
        # Bijection on Z / 2^M Z for M = 1..6
        for m_exp in range(1, 7):
            mod = 1 << m_exp
            imgs = {_chebyshev_tu(n_odd, x)[0] % mod for x in range(mod)}
            assert len(imgs) == mod

    # Exact Pierce angle-tripling T_P^2(alpha(u)) = alpha(T_3(u)) and T_{3^r} hierarchy
    pierce_t3_checks = 0
    for c_half in range(3, 31):
        # c_half = 2u; when even (u in Z>=2) we check exact T_3(u) on Z[sqrt(u^2-1)]
        if c_half % 2 == 0:
            u = c_half // 2
            d_u = u * u - 1
            p_terms = pierce_quad_exact(u, -1, 1, d_u, 8)
            u_cur = u
            expected_p: list[int] = []
            for k in range(1, 5):
                t_3k, _ = _chebyshev_tu(3 ** (k - 1), u)
                assert t_3k == u_cur
                expected_p.extend([2 * u_cur - 1, 2 * u_cur + 1])
                u_cur = 4 * u_cur**3 - 3 * u_cur
                pierce_t3_checks += 1
            assert p_terms == expected_p
        else:
            # Half-integer u = c_half / 2 (e.g., c = 3 -> u = 3/2)
            d_c = c_half * c_half - 4
            p_terms = pierce_quad_exact(c_half, -1, 2, d_c, 8)
            c_cur = c_half
            expected_p = []
            for _ in range(4):
                expected_p.extend([c_cur - 1, c_cur + 1])
                c_cur = c_cur**3 - 3 * c_cur
            assert p_terms == expected_p
            pierce_t3_checks += 1

    # Cross-manifold T_n -> T_2 Luroth injection: w_n(u) = 1 - m_odd * alpha(u)^n -> y(T_n(u))
    cross_checks = 0
    for n_cheb in range(2, 17):
        for u in range(2, 15):
            d_u = u * u - 1
            v, u_nm1 = _chebyshev_tu(n_cheb, u)
            e_val = ((v - 1) & -(v - 1)).bit_length() - 1
            m_odd = (v - 1) >> e_val
            w_a, w_b = 1 - m_odd * v, m_odd * u_nm1
            terms, states = luroth_quad_exact(w_a, w_b, 1, d_u, e_val + 8)
            assert terms[: e_val + 2] == [2] * (e_val + 1) + [v + 1]
            assert is_trap_state(*states[e_val + 2], d_u) == v
            assert terms[e_val + 2 : e_val + 5] == [2, 2, 2 * v * v]
            if n_cheb == 3 and u == 2:
                assert terms[:8] == [2, 27, 2, 2, 1352, 2, 2, 3650402]
            cross_checks += 1
    assert cross_checks == 195

    # 3. Quadratic Classification Proposition: backward preimage tree & 2-adic budget
    class_checks = 0
    late_verified = [
        (-1, 1, 2, 5, 9, 4, [2, 5, 2, 3, 2, 4]),
        (-3, 2, 1, 3, 7, 4, [3, 2, 2, 8]),
        (-5, 4, 1, 2, 17, 12, [2, 4, 2, 2, 18]),
        (-6, 1, 1, 42, 13, 2, [3, 2, 2, 2, 14]),
    ]
    for a0, b0, c0, d_sf, u_j, k_j, pref in late_verified:
        assert u_j * u_j - d_sf * k_j * k_j == 1
        p_pre, m_pre = _luroth_preimage_p_m(pref)
        assert 1 <= p_pre < m_pre
        assert m_pre % c0 == 0
        q_mc = m_pre // c0
        assert q_mc * b0 == 2 * u_j * (k_j**3) * d_sf
        assert q_mc * a0 - p_pre == -(u_j * u_j * (2 * u_j * u_j - 3))
        b_target = 2 * u_j * (k_j**3) * d_sf * c0
        v2_budget = ((b_target // b0) & -(b_target // b0)).bit_length() - 1
        assert len(pref) <= v2_budget
        class_checks += 1

    # Constructive backward -> forward round-trip across squarefree D in {2, 3, 5, 7, 11}
    pell_fund = {2: (3, 2), 3: (2, 1), 5: (9, 4), 7: (8, 3), 11: (10, 3)}
    test_prefixes = ([2, 3], [4, 2, 5], [2, 2, 3, 6], [3, 5, 2, 2, 4])
    for d_sf, (u1, k1) in pell_fund.items():
        # Test first two Pell solutions (u_1, K_1) and (u_2, K_2)
        u2 = u1 * u1 + d_sf * k1 * k1
        k2 = 2 * u1 * k1
        for u_j, k_j in ((u1, k1), (u2, k2)):
            assert u_j * u_j - d_sf * k_j * k_j == 1
            for pref in test_prefixes:
                p_pre, m_pre = _luroth_preimage_p_m(pref)
                a_x = p_pre - u_j * u_j * (2 * u_j * u_j - 3)
                b_x = 2 * u_j * (k_j**3) * d_sf
                c_x = m_pre
                g = math.gcd(math.gcd(abs(a_x), abs(b_x)), c_x)
                a_r, b_r, c_r = a_x // g, b_x // g, c_x // g
                terms, states = luroth_quad_exact(a_r, b_r, c_r, d_sf, len(pref) + 6)
                assert terms[: len(pref)] == pref
                assert is_trap_state(*states[len(pref)], d_sf) == u_j
                assert terms[len(pref) : len(pref) + 3] == [2, 2, 2 * u_j * u_j]
                class_checks += 1

    # Negative-B non-entry check: alpha(m) = m - sqrt(m^2 - 1) has B < 0, never hits y(u)
    for m in range(2, 21):
        d_m = m * m - 1
        _, st_neg = luroth_quad_exact(m, -1, 1, d_m, 100)
        assert all(st[1] < 0 and is_trap_state(*st, d_m) is None for st in st_neg)
        class_checks += 1

    print(
        f"  [PASS] Angle-doubling semiconjugacy ({conj_checks} u,k states), odd T_n 2-adic isometry & "
        f"Pierce T_3 ({pierce_t3_checks} checks), cross-manifold T_n->T_2 ({cross_checks} checks), "
        f"and quadratic classification ({class_checks} round-trip/non-entry checks). 0 errors."
    )


# =============================================================================
# BENCHMARK: (a) Trap-Entry Detection vs (b) Digit Generation
# =============================================================================


def run_trap_benchmark() -> dict[str, object]:
    print("\n" + "=" * 72)
    print("BENCHMARK: Trap-Entry Detection & Direct Luroth vs Exact Recurrence")
    print("=" * 72)

    # (a) Trap-entry detection: O(1) bitwise test vs running initial r+2 Luroth steps
    ms = [2**r + 1 for r in range(13)]  # r = 0..12, m = 2..4097
    reps = 200
    t0 = time.perf_counter()
    for _ in range(reps):
        for m in ms:
            _ = (m >= 2) and (((m - 1) & (m - 2)) == 0)
    t_bit_us = ((time.perf_counter() - t0) / (reps * len(ms))) * 1e6

    t0 = time.perf_counter()
    for _ in range(20):
        for r, m in enumerate(ms):
            D = m * m - 1
            _, states = luroth_quad_exact(-(m - 1), 1, 1, D, r + 3)
            assert is_trap_state(*states[r + 2], D) == m
    t_sim_us = ((time.perf_counter() - t0) / (20 * len(ms))) * 1e6

    print(
        f"  (a) Detection (avg over r=0..12): bitwise = {t_bit_us:.2f} us/input, "
        f"direct (r+2)-step simulation = {t_sim_us:.2f} us/input "
        f"({t_sim_us / t_bit_us:.1f}x speedup)"
    )

    # (b) Subsequent digit generation from y(5): direct quadratic iteration vs u_{k+1} = 2u_k^2 - 1
    u0 = 5
    D = u0 * u0 - 1
    a0 = -(u0 * u0 * (2 * u0 * u0 - 3))
    b0 = 2 * u0 * (u0 * u0 - 1)

    bench_rows: list[dict[str, object]] = []
    for cycles in (5, 8, 10, 12, 14):
        steps = 3 * cycles

        # Direct quadratic iteration
        tracemalloc.start()
        t0 = time.perf_counter()
        a, b = a0, b0
        d_dir: list[int] = []
        for _ in range(steps):
            k = quad_ceil_inv(a, b, 1, D)
            d_dir.append(k)
            a, b = (k - 1) * (k * a - 1), k * (k - 1) * b
        t_dir_ms = (time.perf_counter() - t0) * 1000.0
        _, mem_dir_b = tracemalloc.get_traced_memory()
        tracemalloc.stop()

        # Exact recurrence u_{k+1} = 2u_k^2 - 1
        tracemalloc.start()
        t0 = time.perf_counter()
        u = u0
        d_rec: list[int] = []
        for _ in range(cycles):
            d_rec.extend([2, 2, 2 * u * u])
            u = 2 * u * u - 1
        t_rec_ms = (time.perf_counter() - t0) * 1000.0
        _, mem_rec_b = tracemalloc.get_traced_memory()
        tracemalloc.stop()

        assert d_dir == d_rec
        max_bits = d_rec[-1].bit_length()
        speedup = t_dir_ms / t_rec_ms if t_rec_ms > 0 else float("inf")
        bench_rows.append(
            {
                "cycles": cycles,
                "steps": steps,
                "max_bits": max_bits,
                "t_dir_ms": t_dir_ms,
                "mem_dir_kb": mem_dir_b / 1024.0,
                "t_rec_ms": t_rec_ms,
                "mem_rec_kb": mem_rec_b / 1024.0,
                "speedup": speedup,
            }
        )
        print(
            f"  (b) K={cycles:2d} ({steps:2d} digits, max {max_bits:5d} bits): "
            f"direct={t_dir_ms:7.3f} ms ({mem_dir_b/1024:6.1f} KB) | "
            f"rec={t_rec_ms:6.3f} ms ({mem_rec_b/1024:5.1f} KB) | {speedup:5.1f}x"
        )

    return {
        "t_bit_us": t_bit_us,
        "t_sim_us": t_sim_us,
        "rows": bench_rows,
    }


# =============================================================================
# VERIFICATION 2: Theorem 2 (Pierce Reflection Involution & Cubic Recurrence)
# =============================================================================


def verify_theorem_2() -> None:
    print("\n" + "=" * 72)
    print("THEOREM 2: Pierce x <-> 1 - x Reflection Involution & Cubic Recurrence")
    print("=" * 72)

    # 2a. Endpoints x = 1/k and 1 - 1/k for k = 2..100
    for k in range(2, 101):
        x = Fraction(1, k)
        px = pierce_exact_fraction(x)
        p1mx = pierce_exact_fraction(1 - x)
        assert px == [k]
        assert p1mx == pierce_reflect_rule(px)
        assert px == pierce_reflect_rule(p1mx)
        assert is_canonical_finite_pierce(px)
        assert is_canonical_finite_pierce(p1mx)
        assert eval_pierce(px) == x
        assert eval_pierce(p1mx) == 1 - x

    # 2b. ALL 3,043 reduced fractions p/q in (0, 1) with denominator q <= 100
    n_frac = 0
    for q in range(2, 101):
        for p in range(1, q):
            if math.gcd(p, q) == 1:
                n_frac += 1
                x = Fraction(p, q)
                px = pierce_exact_fraction(x)
                p1mx = pierce_exact_fraction(1 - x)
                assert is_canonical_finite_pierce(px)
                assert is_canonical_finite_pierce(p1mx)
                assert eval_pierce(px) == x
                assert eval_pierce(p1mx) == 1 - x
                assert p1mx == pierce_reflect_rule(px)
                assert pierce_reflect_rule(p1mx) == px
                if x < Fraction(1, 2):
                    assert p1mx == [1] + px
                elif x == Fraction(1, 2):
                    assert px == [2] and p1mx == [2]
                else:
                    assert px[0] == 1 and p1mx == px[1:]
    assert n_frac == 3043

    # 2c. Exact quadratic pairs alpha(m) <-> 1 - alpha(m) (m = 2..35)
    #     and direct cubic Pierce recurrence for c = 3 and all c = 2m (m = 2..35)
    p_c3 = pierce_quad_exact(3, -1, 2, 5, 10)
    exp_c3: list[int] = []
    c_val = 3
    for _ in range(5):
        exp_c3.extend([c_val - 1, c_val + 1])
        c_val = c_val**3 - 3 * c_val
    assert p_c3 == exp_c3

    for m in range(2, 36):
        D = m * m - 1
        p_alpha = pierce_quad_exact(m, -1, 1, D, 10)
        p_1malpha = pierce_quad_exact(-(m - 1), 1, 1, D, 11)
        exp_m: list[int] = []
        c_val = 2 * m
        for _ in range(5):
            exp_m.extend([c_val - 1, c_val + 1])
            c_val = c_val**3 - 3 * c_val
        assert p_alpha == exp_m
        assert p_1malpha == [1] + p_alpha

    # 2d. Certified odd roots of negative integers at 10^-200 precision
    scale = 10**200
    odd_root_cases = [(3, 2), (3, 3), (3, 5), (3, 7), (3, 10), (5, 2), (5, 3), (5, 5), (5, 10)]
    min_cert = 10**9
    for r, k in odd_root_cases:
        target = k * (scale**r)
        lo_i, hi_i = 0, (k + 1) * scale
        while lo_i + 1 < hi_i:
            mid = (lo_i + hi_i) // 2
            if mid**r <= target:
                lo_i = mid
            else:
                hi_i = mid
        int_part = lo_i // scale
        frac_lo = Fraction(lo_i - int_part * scale, scale)
        frac_hi = Fraction(lo_i + 1 - int_part * scale, scale)
        px = certified_pierce_interval(frac_lo, frac_hi, 40)
        p1mx = certified_pierce_interval(1 - frac_hi, 1 - frac_lo, 40)
        assert len(px) >= 15 and len(p1mx) >= 15
        if frac_hi < Fraction(1, 2):
            m_len = min(len(px), len(p1mx) - 1)
            assert p1mx[: m_len + 1] == [1] + px[:m_len]
        else:
            m_len = min(len(px) - 1, len(p1mx))
            assert px[: m_len + 1] == [1] + p1mx[:m_len]
        min_cert = min(min_cert, m_len)

    # 2e. Symmetry breaking contrast for Engel and Luroth
    x_test = Fraction(3, 10)
    assert engel_exact_fraction(x_test) == [4, 5]
    assert engel_exact_fraction(1 - x_test) == [2, 3, 5]
    assert luroth_exact_fraction(x_test) != luroth_exact_fraction(1 - x_test)

    print(
        f"  [PASS] Endpoints 1/k (k=2..100), ALL {n_frac} reduced fractions (q<=100), "
        f"cubic recurrence (c=3 and m=2..35), 9 odd-root pairs (min {min_cert} certified terms). 0 errors."
    )


# =============================================================================
# VERIFICATION 3–5: Formal t -> -t Duality, Obstruction Families & Engel Repetition
# =============================================================================


def negate_poly_arg(poly: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    """Return -P(-b) for P(b) = sum_{j=0}^d poly[j] * b^j."""
    return tuple((-1) ** (j + 1) * c for j, c in enumerate(poly))


def _poly_add(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    """Exact sum of polynomials in ascending powers of b."""
    n = max(len(a), len(b))
    out = [
        (a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0))
        for i in range(n)
    ]
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return tuple(out)


def _poly_sub(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    """Exact difference of polynomials in ascending powers of b."""
    return _poly_add(a, tuple(-c for c in b))


def _poly_mul(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    """Exact product of polynomials in ascending powers of b."""
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return tuple(out)


def _poly_shift(poly: tuple[Fraction, ...], b_min: int) -> tuple[Fraction, ...]:
    """Return P(b_min + u) in ascending powers of u."""
    res: tuple[Fraction, ...] = (Fraction(0),)
    pow_u: tuple[Fraction, ...] = (Fraction(1),)
    lin = (Fraction(b_min), Fraction(1))
    for c in poly:
        if c != 0:
            res = _poly_add(res, _poly_mul((c,), pow_u))
        pow_u = _poly_mul(pow_u, lin)
    return res


def _tau(n: int) -> int:
    """Exact divisor count tau(n) for positive integer n."""
    cnt = 0
    for d in range(1, math.isqrt(n) + 1):
        if n % d == 0:
            cnt += 1 if d * d == n else 2
    return cnt


def _tau_pow(n: int, k: int) -> int:
    """Exact divisor count tau(n^k) in O(sqrt(n)) via trial factorization of n."""
    res = 1
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            res *= k * e + 1
        d += 1 if d == 2 else 2
    if n > 1:
        res *= k + 1
    return res


def _divisors(n: int) -> list[int]:
    """Return sorted positive divisors of positive integer n."""
    small: list[int] = []
    large: list[int] = []
    for d in range(1, math.isqrt(n) + 1):
        if n % d == 0:
            small.append(d)
            q = n // d
            if q != d:
                large.append(q)
    return small + large[::-1]


def _prime_factorization(n: int) -> dict[int, int]:
    """Return prime factorization {p: e_p} of positive integer n."""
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


def _r_mod_v(v: int) -> int:
    """Compute R(v) = #{x mod v : x^2 == -1 (mod v)}."""
    fac_v = _prime_factorization(v)
    if fac_v.get(2, 0) >= 2 or any(p % 4 == 3 for p in fac_v):
        return 0
    return 1 << sum(1 for p in fac_v if p != 2)


def _ratio_density_params(u: int, v: int) -> tuple[int, int, set[int]]:
    """Compute (A, R(v), CRT residue classes mod A*v) for coprime u, v >= 1."""
    A = 1
    for p, e in _prime_factorization(u * (u + v)).items():
        A *= p ** ((e + 1) // 2)
    assert math.gcd(A, v) == 1
    r_v = _r_mod_v(v)
    period = A * v
    res_crt = {r for r in range(period) if r % A == 0 and (r * r + 1) % v == 0}
    assert len(res_crt) == r_v
    return A, r_v, res_crt


def _is_ratio_simultaneous(b: int, u: int, v: int) -> bool:
    """Check simultaneous 3-digit termination for ratio u/(u+v) at base b >= 2 directly."""
    B = b * b
    if B % (u + v) != 0:
        return False
    h = (B // (u + v)) * u
    return (1 <= h < B) and ((B * B) % h == 0) and ((B * B + h) % (B - h) == 0)


def simultaneous_param_map(b: int) -> dict[int, tuple[int, int]]:
    """Bijective divisor parametrization (u, v) -> h = B*u/(u+v) for B = b^2."""
    B = b * b
    div_B = _divisors(B)
    div_Bp1 = _divisors(B + 1)
    div_B_set = set(div_B)
    out: dict[int, tuple[int, int]] = {}
    for u in div_B:
        if u >= B:
            break
        for v in div_Bp1:
            w = u + v
            if w > B:
                break
            if w in div_B_set:
                h = (B // w) * u
                out[h] = (u, v)
    return out


def sin_interval(b: int, n_terms: int = 30) -> tuple[Fraction, Fraction]:
    """Certified alternating Taylor interval [lo, hi] for sin(1/b) (b >= 1)."""
    s = Fraction(0)
    s_prev = Fraction(0)
    b2 = b * b
    pow_b = b
    fact = 1
    for k in range(n_terms):
        term = Fraction(1, fact * pow_b)
        s = s + term if k % 2 == 0 else s - term
        if k == n_terms - 2:
            s_prev = s
        pow_b *= b2
        fact *= (2 * k + 2) * (2 * k + 3)
    return (min(s, s_prev), max(s, s_prev))


def sinh_interval(b: int, n_terms: int = 30) -> tuple[Fraction, Fraction]:
    """Certified Taylor interval [lo, hi] for sinh(1/b) (b >= 2)."""
    s = Fraction(0)
    b2 = b * b
    pow_b = b
    fact = 1
    for k in range(n_terms):
        s += Fraction(1, fact * pow_b)
        pow_b *= b2
        fact *= (2 * k + 2) * (2 * k + 3)
    next_term = Fraction(1, fact * pow_b)
    return (s, s + 2 * next_term)


def arctan_interval(b: int, n_terms: int = 44) -> tuple[Fraction, Fraction]:
    """Certified alternating Taylor interval [lo, hi] for arctan(1/b) (b >= 2)."""
    s = Fraction(0)
    s_prev = Fraction(0)
    b2 = b * b
    pow_b = b
    for k in range(n_terms):
        term = Fraction(1, (2 * k + 1) * pow_b)
        s = s + term if k % 2 == 0 else s - term
        if k == n_terms - 2:
            s_prev = s
        pow_b *= b2
    return (min(s, s_prev), max(s, s_prev))


def tanh_interval(b: int, n_terms: int = 30) -> tuple[Fraction, Fraction]:
    """Certified rational interval [lo, hi] for tanh(1/b) = (e^(2/b) - 1)/(e^(2/b) + 1) (b >= 2)."""
    x = Fraction(2, b)
    s = Fraction(0)
    term = Fraction(1)
    for k in range(n_terms):
        s += term
        term = term * x / (k + 1)
    # Since x <= 1 and n_terms >= 2, tail sum < 2 * term
    lo_exp = s
    hi_exp = s + 2 * term
    return (lo_exp - 1) / (lo_exp + 1), (hi_exp - 1) / (hi_exp + 1)


def verify_theorems_3_to_5() -> dict[str, object]:
    print("\n" + "=" * 72)
    print("THEOREMS 3-5: Formal Laurent Duality, Obstruction Families & Engel Repetition")
    print("=" * 72)

    # 3a. exp(t) - 1 (Engel) vs 1 - exp(-t) (Pierce): 12 steps
    N = 45
    exp_pos = [Fraction(1, math.factorial(n)) for n in range(1, N + 1)]
    exp_neg = [Fraction((-1) ** (n - 1), math.factorial(n)) for n in range(1, N + 1)]
    tr_e = trace_formal_branch(exp_pos, "engel", 12, residue=0)
    tr_p = trace_formal_branch(exp_neg, "pierce", 12, residue=0)
    for k, (se, sp) in enumerate(zip(tr_e, tr_p), start=1):
        assert se.degree == 1 and sp.degree == 1
        assert se.polynomial == (Fraction(0), Fraction(k))
        assert sp.polynomial == negate_poly_arg(se.polynomial)
        assert se.gamma == Fraction(k, k + 1) and sp.gamma == Fraction(k, k + 1)
        assert not se.boundary_hit and not sp.boundary_hit

    # 3b. General branching test across all 22 congruence classes at step 2
    f_gen = [Fraction(2, 3), Fraction(1, 5), Fraction(3, 7), Fraction(1, 11), Fraction(2, 13)] + [
        Fraction(1, 2 * n + 3) for n in range(6, 30)
    ]
    g_gen = [(-1) ** i * c for i, c in enumerate(f_gen)]
    tree_e = formal_engel_tree(f_gen, 2)
    tree_p = formal_pierce_tree(g_gen, 2)
    assert len(tree_e) == len(tree_p) == 22
    by_mod_res_e = {(br.modulus, br.residue): br for br in tree_e}
    for br_p in tree_p:
        r_dual = (-br_p.residue) % br_p.modulus
        br_e = by_mod_res_e[(br_p.modulus, r_dual)]
        assert br_p.degrees == br_e.degrees
        assert br_p.gammas == br_e.gammas
        for pe, pp in zip(br_e.polynomials, br_p.polynomials):
            assert pp == negate_poly_arg(pe)

    # 3c. Odd-tail boundary obstruction: -ln(1-t) vs ln(1+t)
    f_ln = [Fraction(1, n) for n in range(1, 35)]
    g_ln = [Fraction((-1) ** (n - 1), n) for n in range(1, 35)]
    tr_ln_e = trace_formal_branch(f_ln, "engel", 4, residue=0)
    tr_ln_p = trace_formal_branch(g_ln, "pierce", 4, residue=0)
    for idx in (0, 1):
        assert tr_ln_p[idx].polynomial == negate_poly_arg(tr_ln_e[idx].polynomial)
        assert tr_ln_p[idx].gamma == tr_ln_e[idx].gamma
    assert tr_ln_e[2].boundary_hit and tr_ln_p[2].boundary_hit
    assert tr_ln_e[2].tail_order == 1 and tr_ln_p[2].tail_order == 1
    assert tr_ln_e[2].tail_leading == Fraction(3, 5)
    assert tr_ln_p[2].tail_leading == Fraction(3, 5)
    assert tr_ln_e[2].polynomial == (Fraction(-5), Fraction(6))
    assert tr_ln_p[2].polynomial == (Fraction(6), Fraction(6))
    assert tr_ln_e[3].degree == 1 and tr_ln_p[3].degree == 2
    assert tr_ln_e[3].polynomial == (Fraction(-2), Fraction(6))
    assert tr_ln_p[3].polynomial == (Fraction(1), Fraction(10), Fraction(10))

    # 3d. Conditional t -> it mod-3 congruence-branch counterexample:
    #     F(u) = 3u / (1 + u + 3u^2), f(t) = t[1 + F(t^2)], tilde_f(t) = t[1 + F(-t^2)]
    from ceexp.laurent import _rational_series_coeffs

    F_w = _rational_series_coeffs([0, 3], [1, 1, 3], 20)
    G_w = [(-1) ** i * c for i, c in enumerate(F_w)]  # -F(-u) = 3u / (1 - u + 3u^2)
    te_w = {br.residue: br for br in formal_engel_tree(F_w, 1)}
    tp_w = {br.residue: br for br in formal_pierce_tree(G_w, 1)}
    assert len(te_w) == 3 and len(tp_w) == 3
    # Branch polynomials in B = b^2:
    #   Q_2^(E,0)(B) = B/3 + 1,   Q_2^(E,1)(B) = B/3 + 2/3,  Q_2^(E,2)(B) = B/3 + 4/3
    #   Q_2^(P,0)(B) = B/3 - 1,   Q_2^(P,1)(B) = B/3 - 1/3,  Q_2^(P,2)(B) = B/3 - 2/3
    assert te_w[0].polynomials[0] == (Fraction(1), Fraction(1, 3))
    assert te_w[1].polynomials[0] == (Fraction(2, 3), Fraction(1, 3))
    assert te_w[2].polynomials[0] == (Fraction(4, 3), Fraction(1, 3))
    assert tp_w[0].polynomials[0] == (Fraction(-1), Fraction(1, 3))
    assert tp_w[1].polynomials[0] == (Fraction(-1, 3), Fraction(1, 3))
    assert tp_w[2].polynomials[0] == (Fraction(-2, 3), Fraction(1, 3))
    assert tp_w[0].polynomials[0] == negate_poly_arg(te_w[0].polynomials[0])
    assert tp_w[1].polynomials[0] != negate_poly_arg(te_w[2].polynomials[0])

    # Specific audit cases b=4 (5 vs 4; Engel=[4,6,22,25]) and b=7 (16 vs 15; Engel=[7,17,54,80,91,614,818,2453]),
    # plus general b in 4..50
    for b in range(4, 51):
        B = b * b
        f_val = Fraction(1, b) * (1 + Fraction(3 * B, B * B + B + 3))
        tf_val = Fraction(1, b) * (1 - Fraction(3 * B, B * B - B + 3))
        e_terms = engel_exact_fraction(f_val, max_terms=10)
        p_terms = pierce_exact_fraction(tf_val)
        assert e_terms[0] == b and p_terms[0] == b
        if b % 3 == 0:
            # b^2 == -b^2 == 0 (mod 3): exact step-2 t -> it duality holds (when b >= 6)
            assert p_terms[1] == B // 3 - 1
            q_refl = -(te_w[0].polynomials[0][0] + te_w[0].polynomials[0][1] * (-B))
            assert q_refl.denominator == 1 and p_terms[1] == q_refl.numerator
        else:
            # b^2 == 1 (mod 3), while -b^2 == 2 (mod 3) hits boundary P_2(2) = 1 in Z!
            assert B % 3 == 1 and (-B) % 3 == 2
            q_refl_minus = -(te_w[2].polynomials[0][0] + te_w[2].polynomials[0][1] * (-B))
            q_refl_plus = -(te_w[1].polynomials[0][0] + te_w[1].polynomials[0][1] * (-B))
            assert q_refl_minus == Fraction(B - 4, 3)
            assert q_refl_plus.denominator == 3  # not even an integer!
            assert p_terms == [b, (B - 1) // 3, (B * B - B + 3) // 3]
            assert p_terms[1] == q_refl_minus.numerator + 1
            if b == 4:
                assert p_terms == [4, 5, 81] and q_refl_minus == 4
                assert e_terms == [4, 6, 22, 25]
                assert e_terms[:3] == [4, 6, 22]
            elif b == 7:
                assert p_terms == [7, 16, 785] and q_refl_minus == 15
                assert e_terms == [7, 17, 54, 80, 91, 614, 818, 2453]
                assert e_terms[:6] == [7, 17, 54, 80, 91, 614]

    # Also verify non-boundary branch shift for F_sym(u) = 3u / (1 + 3u^2)
    F_sym = _rational_series_coeffs([0, 3], [1, 0, 3], 16)
    G_sym = [(-1) ** i * c for i, c in enumerate(F_sym)]
    te_sym = {br.residue: br for br in formal_engel_tree(F_sym, 1)}
    tp_sym = {br.residue: br for br in formal_pierce_tree(G_sym, 1)}
    # On B == 1 (mod 3), Pierce uses -Q_2^(E,2)(-B) (from -B == 2 mod 3), NOT -Q_2^(E,1)(-B)
    assert tp_sym[1].polynomials[0] == negate_poly_arg(te_sym[2].polynomials[0])
    assert tp_sym[1].polynomials[0] != negate_poly_arg(te_sym[1].polynomials[0])

    # 4a. Obstruction Family Theorem: f_h(t) = t + t^3 / (1 + h t^4) vs tilde_f_h(t) = t - t^3 / (1 + h t^4)
    #     Exact Fraction verification for ALL 22,100 pairs (2 <= b <= 40, 1 <= h < b^2)
    pair_count = 0
    for b in range(2, 41):
        b2 = b * b
        b4 = b2 * b2
        for h in range(1, b2):
            pair_count += 1
            fh = Fraction(1, b) + Fraction(b, b4 + h)
            tfh = Fraction(1, b) - Fraction(b, b4 + h)
            a1 = -(-fh.denominator // fh.numerator)
            b1 = tfh.denominator // tfh.numerator
            assert a1 == b and b1 == b
            x2_e = a1 * fh - 1
            x2_p = 1 - b1 * tfh
            assert x2_e == x2_p == Fraction(b2, b4 + h)
            a2 = -(-x2_e.denominator // x2_e.numerator)
            b2_p = x2_p.denominator // x2_p.numerator
            assert a2 == b2 + 1 and b2_p == b2
            x3_e = a2 * x2_e - 1
            x3_p = 1 - b2_p * x2_p
            assert x3_e == Fraction(b2 - h, b4 + h)
            assert x3_p == Fraction(h, b4 + h)
            a3 = -(-x3_e.denominator // x3_e.numerator)
            b3_p = x3_p.denominator // x3_p.numerator
            assert b3_p == b4 // h + 1
            assert a3 == b2 + h + -(-(h * (h + 1)) // (b2 - h))
    assert pair_count == 22100

    # 4a'. Divisor-Termination, Complementary Engel Counting & Simultaneous-Termination Law
    #      across ALL 2,686,500 pairs (2 <= b <= 200, 1 <= h < b^2)
    pair_count_200 = 0
    pierce_term_count = 0
    engel_term_count = 0
    simul_term_count = 0
    equal_3rd_count = 0
    off_mid3_count = 0
    comp_6k_count = 0

    t_scan_0 = time.perf_counter()
    for b in range(2, 201):
        b2 = b * b
        b4 = b2 * b2
        row_pierce = 0
        row_engel = 0
        brute_simul: set[int] = set()
        for h in range(1, b2):
            pair_count_200 += 1
            D = b4 + h
            p_ok = b4 % h == 0
            e_ok = (b4 + h) % (b2 - h) == 0
            # Equivalence (B - h) | (B^2 + h) <=> (B - h) | B(B + 1)
            assert e_ok == ((b2 * (b2 + 1)) % (b2 - h) == 0)

            b3_p = b4 // h + 1
            assert D // h == b3_p
            assert D - b3_p * h == b4 % h

            # General third-digit uniqueness (even without termination): a3^(E) == b3^(P) iff h == B/2
            a3_gen = -(-(b4 + h) // (b2 - h))
            assert (a3_gen == b3_p) == (b % 2 == 0 and h == b2 // 2)

            if p_ok:
                row_pierce += 1
                pierce_term_count += 1
                tfh = Fraction(1, b) - Fraction(b, D)
                assert pierce_exact_fraction(tfh) == [b, b2, b3_p]
            if e_ok:
                row_engel += 1
                engel_term_count += 1
                fh = Fraction(1, b) + Fraction(b, D)
                a3_e = (b4 + h) // (b2 - h)
                assert engel_exact_fraction(fh) == [b, b2 + 1, a3_e]
            if e_ok and p_ok:
                brute_simul.add(h)
                simul_term_count += 1
                a3_e = (b4 + h) // (b2 - h)
                if a3_e == b3_p:
                    equal_3rd_count += 1
                    assert b % 2 == 0 and h == b2 // 2 and a3_e == 2 * b2 + 1

        # Exact set equality: bijective (u, v) parametrization == brute-force simultaneous set
        param_map = simultaneous_param_map(b)
        assert set(param_map.keys()) == brute_simul
        for h_p, (u, v) in param_map.items():
            assert 1 <= h_p < b2
            assert math.gcd(u, v) == 1
            assert b2 % u == 0 and (b2 + 1) % v == 0 and b2 % (u + v) == 0
            assert h_p == (b2 * u) // (u + v)
            g_uv = math.gcd(h_p, b2 - h_p)
            assert (h_p // g_uv, (b2 - h_p) // g_uv) == (u, v)
            assert (b4 + h_p) // (b2 - h_p) == ((b2 + 1) * (u + v)) // v - 1
            assert b4 // h_p + 1 == (b2 * (u + v)) // u + 1

        assert row_pierce == (_tau_pow(b, 4) - 1) // 2
        assert row_engel == (_tau_pow(b, 2) * _tau_pow(b2 + 1, 1)) // 2 - 1
        if b <= 30:
            assert row_pierce == (_tau(b4) - 1) // 2
            assert row_engel == (_tau(b2) * _tau(b2 + 1)) // 2 - 1

        if b == 100:
            assert pair_count_200 == 338250
            assert pierce_term_count == 1886

        # Midpoint Re-convergence (b even, h = b^2 / 2): both terminate at digit 3 with 2b^2 + 1
        if b % 2 == 0:
            h_mid = b2 // 2
            D_mid = b4 + h_mid
            fh_mid = Fraction(1, b) + Fraction(b, D_mid)
            tfh_mid = Fraction(1, b) - Fraction(b, D_mid)
            assert engel_exact_fraction(fh_mid) == [b, b2 + 1, 2 * b2 + 1]
            assert pierce_exact_fraction(tfh_mid) == [b, b2, 2 * b2 + 1]

        # Infinite off-midpoint simultaneous family (b odd multiple of 3, h = B / 3):
        # both terminate with a3^(E) = (3B+1)/2 and b3^(P) = 3B+1; even multiples of 3 fail Engel
        if b % 3 == 0:
            h_3 = b2 // 3
            D_3 = b4 + h_3
            tfh_3 = Fraction(1, b) - Fraction(b, D_3)
            assert pierce_exact_fraction(tfh_3) == [b, b2, 3 * b2 + 1]
            fh_3 = Fraction(1, b) + Fraction(b, D_3)
            if b % 2 == 1:
                off_mid3_count += 1
                e_3 = engel_exact_fraction(fh_3)
                assert e_3 == [b, b2 + 1, (3 * b2 + 1) // 2]
                if b == 9:
                    assert e_3 == [9, 82, 122]
                    assert pierce_exact_fraction(tfh_3) == [9, 81, 244]
            else:
                assert (b4 + h_3) % (b2 - h_3) != 0

        # Complementary 6 | b family: (u, v) = (2, 1), h = 2B/3
        if b % 6 == 0:
            comp_6k_count += 1
            h_6 = (2 * b2) // 3
            assert param_map[h_6] == (2, 1)
            D_6 = b4 + h_6
            fh_6 = Fraction(1, b) + Fraction(b, D_6)
            tfh_6 = Fraction(1, b) - Fraction(b, D_6)
            e_6 = engel_exact_fraction(fh_6)
            p_6 = pierce_exact_fraction(tfh_6)
            assert e_6 == [b, b2 + 1, 3 * b2 + 2]
            assert p_6 == [b, b2, (3 * b2) // 2 + 1]
            if b == 6:
                assert h_6 == 24 and e_6 == [6, 37, 110] and p_6 == [6, 36, 55]

        # Intermediate cubic h = b = o(b^2) => b3^(P) = b^3 + 1 != Theta(b^4)
        D_cub = b4 + b
        tfh_cub = Fraction(1, b) - Fraction(b, D_cub)
        assert pierce_exact_fraction(tfh_cub) == [b, b2, b**3 + 1]

        # Quartic Regime Flip (h = b^2 - 1): Pierce b3 = b^2 + 2 (quadratic), Engel a3 = b^4 + b^2 - 1 (quartic)
        h_flip = b2 - 1
        D_flip = b4 + h_flip
        fh_flip = Fraction(1, b) + Fraction(b, D_flip)
        tfh_flip = Fraction(1, b) - Fraction(b, D_flip)
        assert engel_exact_fraction(fh_flip) == [b, b2 + 1, b4 + b2 - 1]
        assert pierce_exact_fraction(tfh_flip)[:3] == [b, b2, b2 + 2]

    t_scan_ms = (time.perf_counter() - t_scan_0) * 1000.0

    # Benchmark O(sqrt(B)) divisor counting & bijective enumeration vs direct pair scan for 2 <= b <= 200
    t_dir_0 = time.perf_counter()
    dir_e = dir_p = dir_sim = 0
    for b in range(2, 201):
        b2 = b * b
        b4 = b2 * b2
        for h in range(1, b2):
            e_ok = (b4 + h) % (b2 - h) == 0
            p_ok = b4 % h == 0
            if e_ok:
                dir_e += 1
            if p_ok:
                dir_p += 1
            if e_ok and p_ok:
                dir_sim += 1
    t_dir_ms = (time.perf_counter() - t_dir_0) * 1000.0

    reps_div = 20
    t_div_0 = time.perf_counter()
    div_e = div_p = 0
    for _ in range(reps_div):
        div_e = div_p = 0
        for b in range(2, 201):
            b2 = b * b
            div_e += (_tau_pow(b, 2) * _tau_pow(b2 + 1, 1)) // 2 - 1
            div_p += (_tau_pow(b, 4) - 1) // 2
    t_div_ms = ((time.perf_counter() - t_div_0) / reps_div) * 1000.0
    div_speedup = t_dir_ms / t_div_ms if t_div_ms > 0 else float("inf")

    t_enum_0 = time.perf_counter()
    enum_sim = 0
    for _ in range(reps_div):
        enum_sim = sum(len(simultaneous_param_map(b)) for b in range(2, 201))
    t_enum_ms = ((time.perf_counter() - t_enum_0) / reps_div) * 1000.0
    enum_speedup = t_dir_ms / t_enum_ms if t_enum_ms > 0 else float("inf")

    assert pair_count_200 == 2686500
    assert engel_term_count == dir_e == div_e == 7282
    assert pierce_term_count == dir_p == div_p == 5240
    assert simul_term_count == dir_sim == enum_sim == 412
    assert equal_3rd_count == 100
    assert off_mid3_count == 33
    assert comp_6k_count == 33
    print(
        f"  [BENCH] Divisor counting (b=2..200): direct pair scan = {t_dir_ms:.1f} ms, "
        f"O(sqrt(B)) divisor count = {t_div_ms:.3f} ms ({div_speedup:.0f}x speedup); "
        f"bijective (u,v) enum = {t_enum_ms:.3f} ms ({enum_speedup:.0f}x speedup; "
        f"full Fraction scan = {t_scan_ms:.1f} ms)"
    )

    # Corollary cor:ratio-density: full-period Av verification for all coprime 1 <= u, v <= 20
    ratio_pair_count = 0
    ratio_adm_count = 0
    for u in range(1, 21):
        for v in range(1, 21):
            if math.gcd(u, v) != 1:
                continue
            ratio_pair_count += 1
            A, r_v, res_crt = _ratio_density_params(u, v)
            period = A * v
            adm_bases: list[int] = []
            for b in range(2, period + 2):
                B = b * b
                cond_div = (B % u == 0) and (B % (u + v) == 0) and ((B + 1) % v == 0)
                cond_term = B % (u + v) == 0
                if cond_term:
                    h_uv = (B // (u + v)) * u
                    cond_term = (1 <= h_uv < B) and ((B * B) % h_uv == 0) and ((B * B + h_uv) % (B - h_uv) == 0)
                assert cond_div == cond_term
                if cond_div:
                    adm_bases.append(b)
                    h_uv = (B // (u + v)) * u
                    D_uv = B * B + h_uv
                    fh_uv = Fraction(1, b) + Fraction(b, D_uv)
                    tfh_uv = Fraction(1, b) - Fraction(b, D_uv)
                    assert engel_exact_fraction(fh_uv) == [b, B + 1, ((B + 1) * (u + v)) // v - 1]
                    assert pierce_exact_fraction(tfh_uv) == [b, B, (B * (u + v)) // u + 1]
            assert len(adm_bases) == r_v
            assert {b % period for b in adm_bases} == res_crt
            ratio_adm_count += len(adm_bases)
            # Explicit quantitative counting bound |E(N)| <= R(v) (Lemma lem:residue-counting & Cor. cor:ratio-density)
            delta_uv = Fraction(r_v, period)
            for n_chk in (2, 10, 25, period - 1, period, period + 1, 2 * period + 7):
                if n_chk < 2:
                    continue
                cnt_n = sum(1 for b in range(2, n_chk + 1) if b % period in res_crt)
                err_n = cnt_n - delta_uv * n_chk
                rem_frac = Fraction(n_chk % period, period)
                assert -r_v * rem_frac <= err_n <= r_v * (1 - rem_frac)
                assert abs(err_n) <= r_v
                if n_chk % period == 0 or r_v == 0:
                    assert err_n == 0
    assert ratio_pair_count == 255

    # Concrete example h = B/6: (u, v) = (1, 5), A = 6, v = 5, Av = 30, R(5) = 2,
    # b = 12, 18 (mod 30), density = 1/15, exactly 66 bases in 2 <= b <= 1000.
    A_b6, r_b6, res_b6 = _ratio_density_params(1, 5)
    assert A_b6 == 6 and r_b6 == 2 and res_b6 == {12, 18}
    assert Fraction(r_b6, A_b6 * 5) == Fraction(1, 15)
    b6_bases: list[int] = []
    for b in range(2, 1001):
        B = b * b
        ok_b6 = (B % 6 == 0) and ((B * B) % (B // 6) == 0) and ((B * B + B // 6) % (B - B // 6) == 0)
        assert ok_b6 == (b % 30 in (12, 18))
        if ok_b6:
            b6_bases.append(b)
            h_b6 = B // 6
            D_b6 = B * B + h_b6
            assert engel_exact_fraction(Fraction(1, b) + Fraction(b, D_b6)) == [b, B + 1, (6 * (B + 1)) // 5 - 1]
            assert pierce_exact_fraction(Fraction(1, b) - Fraction(b, D_b6)) == [b, B, 6 * B + 1]
    assert len(b6_bases) == 66
    assert b6_bases == [b for b in range(2, 1001) if b % 30 in (12, 18)]

    # Corollary cor:joint-density: all 276 distinct pairs from the first 24 coprime ratios
    # ordered by (u + v, u), verified over a full period lcm(L, V) against original conditions.
    joint_ratios: list[tuple[int, int]] = []
    s_sum = 2
    while len(joint_ratios) < 24:
        for u in range(1, s_sum):
            v = s_sum - u
            if math.gcd(u, v) == 1:
                joint_ratios.append((u, v))
                if len(joint_ratios) == 24:
                    break
        s_sum += 1
    assert len(joint_ratios) == 24
    ratio_params = {uv: _ratio_density_params(*uv) for uv in joint_ratios}

    joint_pair_count = 0
    joint_adm_total = 0
    joint_gcd_excl = 0
    joint_rv0_excl = 0
    joint_pos_count = 0
    for idx1 in range(len(joint_ratios)):
        u1, v1 = joint_ratios[idx1]
        A1 = ratio_params[(u1, v1)][0]
        for idx2 in range(idx1 + 1, len(joint_ratios)):
            u2, v2 = joint_ratios[idx2]
            A2 = ratio_params[(u2, v2)][0]
            joint_pair_count += 1
            L = math.lcm(A1, A2)
            V = math.lcm(v1, v2)
            period_joint = math.lcm(L, V)
            g_lv = math.gcd(L, V)
            if g_lv > 1:
                exp_count = 0
                exp_density = Fraction(0)
                joint_gcd_excl += 1
            else:
                exp_count = _r_mod_v(V)
                exp_density = Fraction(exp_count, L * V)
                if exp_count == 0:
                    joint_rv0_excl += 1
                else:
                    joint_pos_count += 1
            adm_joint = 0
            for b in range(2, period_joint + 2):
                B = b * b
                cond_orig = _is_ratio_simultaneous(b, u1, v1) and _is_ratio_simultaneous(b, u2, v2)
                cond_div = (
                    (B % u1 == 0)
                    and (B % (u1 + v1) == 0)
                    and ((B + 1) % v1 == 0)
                    and (B % u2 == 0)
                    and (B % (u2 + v2) == 0)
                    and ((B + 1) % v2 == 0)
                )
                cond_crt = (b % L == 0) and ((B + 1) % V == 0)
                assert cond_orig == cond_div == cond_crt
                if cond_orig:
                    adm_joint += 1
            assert adm_joint == exp_count
            assert Fraction(adm_joint, period_joint) == exp_density
            joint_adm_total += adm_joint
            # Explicit quantitative counting bound |E(N)| <= R(V) (Cor. cor:joint-density)
            for n_chk in (2, 17, period_joint - 1, period_joint, period_joint + 5):
                if n_chk < 2:
                    continue
                cnt_j = sum(
                    1 for b in range(2, n_chk + 1) if (b % L == 0) and ((b * b + 1) % V == 0)
                )
                err_j = cnt_j - exp_density * n_chk
                if g_lv > 1 or exp_count == 0:
                    assert cnt_j == 0 and err_j == 0
                else:
                    assert abs(err_j) <= exp_count
                    if n_chk % period_joint == 0:
                        assert err_j == 0
    assert joint_pair_count == 276

    # Theorem thm:k-menu-bound (k=2 check across first 24 ratios, plus full k=3 and k=2,3,4 benchmark):
    # Verify that NO two positive-density ratios among the 24 are independent; every compatible
    # pair satisfies delta(r1, r2) / (delta(r1)*delta(r2)) == gcd(A1, A2)*g / R(g) >= 2 (g = gcd(v1, v2)),
    # with equality attained by (1/2, 1/6).
    no_indep_pos_pairs = 0
    for idx1 in range(len(joint_ratios)):
        u1, v1 = joint_ratios[idx1]
        A1, R1, _ = ratio_params[(u1, v1)]
        if R1 == 0:
            continue
        d1 = Fraction(R1, A1 * v1)
        for idx2 in range(idx1 + 1, len(joint_ratios)):
            u2, v2 = joint_ratios[idx2]
            A2, R2, _ = ratio_params[(u2, v2)]
            if R2 == 0:
                continue
            d2 = Fraction(R2, A2 * v2)
            L = math.lcm(A1, A2)
            V = math.lcm(v1, v2)
            if math.gcd(L, V) > 1:
                continue
            no_indep_pos_pairs += 1
            assert (v1 % 2) == (v2 % 2)
            d_joint = Fraction(_r_mod_v(V), L * V)
            g_v = math.gcd(v1, v2)
            factor = Fraction(math.gcd(A1, A2) * g_v, _r_mod_v(g_v))
            assert d_joint == factor * d1 * d2
            assert factor >= 2
            assert d_joint != d1 * d2
    assert no_indep_pos_pairs == joint_pos_count == 50
    # Equality case (1/2, 1/6) -> (u,v) = (1,1) and (1,5)
    assert math.gcd(ratio_params[(1, 1)][0], ratio_params[(1, 5)][0]) == 2
    assert math.gcd(1, 5) == 1
    assert Fraction(2 * 1, _r_mod_v(1)) == 2

    # Theorem thm:k-menu-bound (k=3 exhaustive verification):
    # All 19 positive-density coprime ratios in 1 <= u, v <= 8 yield C(19, 3) = 969 triples.
    # Verify ALL 969 triples against original termination divisibilities over full periods lcm(L, V).
    pos_ratios_19: list[tuple[int, int, int, int, Fraction]] = []
    for u in range(1, 9):
        for v in range(1, 9):
            if math.gcd(u, v) != 1:
                continue
            A_uv, R_uv, _ = _ratio_density_params(u, v)
            if R_uv > 0:
                pos_ratios_19.append((u, v, A_uv, R_uv, Fraction(R_uv, A_uv * v)))
    assert len(pos_ratios_19) == 19

    triple_total = 0
    triple_incompat = 0
    triple_compat = 0
    triple_eq_count = 0
    min_triple_factor: Fraction | None = None
    optimal_triple_uvs: list[tuple[int, int]] | None = None

    for c in itertools.combinations(pos_ratios_19, 3):
        triple_total += 1
        (u1, v1, A1, _, d1), (u2, v2, A2, _, d2), (u3, v3, A3, _, d3) = c
        L = math.lcm(A1, A2, A3)
        V = math.lcm(v1, v2, v3)
        period_t = math.lcm(L, V)
        g_lv = math.gcd(L, V)
        # Pairwise-to-global equivalence: gcd(L,V)==1 <=> all gcd(Ai,vj)==1 <=> all pairs compatible
        all_ai_vj = all(
            math.gcd(c[i][2], c[j][1]) == 1 for i in range(3) for j in range(3)
        )
        all_pairs_compat = all(
            math.gcd(math.lcm(c[i][2], c[j][2]), math.lcm(c[i][1], c[j][1])) == 1
            for i in range(3)
            for j in range(i + 1, 3)
        )
        assert (g_lv == 1) == all_ai_vj == all_pairs_compat

        exp_cnt = 0 if g_lv > 1 else _r_mod_v(V)
        s1, s2, s3 = u1 + v1, u2 + v2, u3 + v3
        adm_cnt = 0
        for b in range(2, period_t + 2):
            B = b * b
            B2 = B * B
            cond_orig = (
                (B % s1 == 0)
                and (B2 % ((B // s1) * u1) == 0)
                and ((B2 + (B // s1) * u1) % (B - (B // s1) * u1) == 0)
                and (B % s2 == 0)
                and (B2 % ((B // s2) * u2) == 0)
                and ((B2 + (B // s2) * u2) % (B - (B // s2) * u2) == 0)
                and (B % s3 == 0)
                and (B2 % ((B // s3) * u3) == 0)
                and ((B2 + (B // s3) * u3) % (B - (B // s3) * u3) == 0)
            )
            cond_div = (
                (B % u1 == 0)
                and (B % s1 == 0)
                and ((B + 1) % v1 == 0)
                and (B % u2 == 0)
                and (B % s2 == 0)
                and ((B + 1) % v2 == 0)
                and (B % u3 == 0)
                and (B % s3 == 0)
                and ((B + 1) % v3 == 0)
            )
            cond_crt = (b % L == 0) and ((B + 1) % V == 0)
            assert cond_orig == cond_div == cond_crt
            if cond_orig:
                adm_cnt += 1
        assert adm_cnt == exp_cnt

        if g_lv > 1:
            triple_incompat += 1
            assert adm_cnt == 0
        else:
            triple_compat += 1
            assert adm_cnt > 0
            d_joint = Fraction(adm_cnt, period_t)
            assert d_joint == Fraction(_r_mod_v(V), L * V)
            factor = d_joint / (d1 * d2 * d3)
            assert factor >= 4
            if min_triple_factor is None or factor < min_triple_factor:
                min_triple_factor = factor
                optimal_triple_uvs = [(u1, v1), (u2, v2), (u3, v3)]

            # Verify exact equality characterization iff across all 326 compatible triples
            all_v_odd = all(x[1] % 2 == 1 for x in c)
            all_v_2odd = all(x[1] % 4 == 2 for x in c)
            assert all_v_odd or all_v_2odd
            if all_v_odd:
                assert all(x[2] % 2 == 0 for x in c)
                eq_cond = all(
                    math.gcd(c[i][2] // 2, c[j][2] // 2) == 1
                    and math.gcd(c[i][1], c[j][1]) == 1
                    for i in range(3)
                    for j in range(i + 1, 3)
                )
            else:
                assert all(x[2] % 2 == 1 for x in c)
                eq_cond = all(
                    math.gcd(c[i][2], c[j][2]) == 1
                    and math.gcd(c[i][1] // 2, c[j][1] // 2) == 1
                    for i in range(3)
                    for j in range(i + 1, 3)
                )
            assert (factor == 4) == eq_cond
            if factor == 4:
                triple_eq_count += 1
        # Quantitative counting error bound |E(N)| <= R(V) for k=3 menus (Theorem thm:k-menu-bound)
        if triple_total <= 40:
            delta_t = Fraction(exp_cnt, period_t)
            for n_chk in (2, 29, period_t, period_t + 11):
                if n_chk < 2:
                    continue
                cnt_t = sum(
                    1 for b in range(2, n_chk + 1) if (b % L == 0) and ((b * b + 1) % V == 0)
                )
                err_t = cnt_t - delta_t * n_chk
                assert abs(err_t) <= exp_cnt
                if g_lv > 1 or n_chk % period_t == 0:
                    assert err_t == 0

    assert triple_total == 969
    assert triple_incompat == 643
    assert triple_compat == 326
    assert min_triple_factor == Fraction(4)
    assert optimal_triple_uvs == [(1, 1), (1, 5), (7, 1)]  # {1/2, 1/6, 7/8}
    assert triple_eq_count == 19
    # Verify {1/2, 1/6, 7/8} explicitly (noting v_2(A_3)=v_2(28)=2, so min(v_2(A_i),v_2(A_j))=1 suffices)
    assert ratio_params[(1, 1)][0] == 2 and ratio_params[(1, 5)][0] == 6
    assert _ratio_density_params(7, 1)[0] == 28
    assert Fraction(_r_mod_v(5), 84 * 5) == Fraction(1, 210)
    assert Fraction(1, 210) == 4 * Fraction(1, 2) * Fraction(1, 15) * Fraction(1, 28)

    # Also verify Case 2 equality example {1/3, 5/7, 11/13} -> (1,2), (5,2), (11,2) over full period 30030
    # plus algebraic equality iff over the first 12 Case-2 positive-density ratios (220 triples)
    case2_trip = [(1, 2), (5, 2), (11, 2)]
    c2_params = [_ratio_density_params(u, v) for u, v in case2_trip]
    assert [p[0] for p in c2_params] == [3, 35, 143]
    c2_L, c2_V = 15015, 2
    assert math.lcm(3, 35, 143) == c2_L and math.lcm(2, 2, 2) == c2_V
    c2_cnt = sum(
        1
        for b in range(2, c2_L * c2_V + 2)
        if all(_is_ratio_simultaneous(b, u, v) for u, v in case2_trip)
    )
    assert c2_cnt == 1
    assert Fraction(c2_cnt, c2_L * c2_V) == Fraction(1, 30030)
    assert Fraction(1, 30030) == 4 * Fraction(1, 6) * Fraction(1, 70) * Fraction(1, 286)
    case2_pool: list[tuple[int, int, int, int, Fraction]] = []
    for u in range(1, 41):
        for v in range(2, 41, 2):
            if math.gcd(u, v) == 1:
                A_uv, R_uv, _ = _ratio_density_params(u, v)
                if R_uv > 0:
                    case2_pool.append((u, v, A_uv, R_uv, Fraction(R_uv, A_uv * v)))
                    if len(case2_pool) == 12:
                        break
        if len(case2_pool) == 12:
            break
    assert len(case2_pool) == 12
    for c in itertools.combinations(case2_pool, 3):
        L = math.lcm(c[0][2], c[1][2], c[2][2])
        V = math.lcm(c[0][1], c[1][1], c[2][1])
        if math.gcd(L, V) == 1:
            d_joint = Fraction(_r_mod_v(V), L * V)
            factor = d_joint / (c[0][4] * c[1][4] * c[2][4])
            assert factor >= 4
            eq_cond = all(
                math.gcd(c[i][2], c[j][2]) == 1 and math.gcd(c[i][1] // 2, c[j][1] // 2) == 1
                for i in range(3)
                for j in range(i + 1, 3)
            )
            assert (factor == 4) == eq_cond

    # Corollary cor:k-menu-all-k: constructive all-k equality family v_i=2, u_i=2*P_{i-1}-1
    p_acc = 1
    allk_items: list[tuple[int, int, int, Fraction]] = []
    for _ in range(4):
        u_i = 2 * p_acc - 1
        assert math.gcd(u_i, 2) == 1 and math.gcd(u_i, u_i + 2) == 1
        a_i = 1
        for part in (u_i, u_i + 2):
            for pr, ex in _prime_factorization(part).items():
                a_i *= pr ** ((ex + 1) // 2)
        assert a_i % 2 == 1 and (u_i * (u_i + 2)) % p_acc != 0 or p_acc == 1
        assert math.gcd(u_i * (u_i + 2), p_acc) == 1
        allk_items.append((u_i, u_i + 2, a_i, Fraction(1, 2 * a_i)))
        p_acc *= u_i * (u_i + 2)
    assert [(x[0], x[1]) for x in allk_items] == [
        (1, 3),
        (5, 7),
        (209, 211),
        (9260789, 9260791),
    ]
    assert [x[2] for x in allk_items] == [3, 35, 44099, 85762231424099]
    for i in range(4):
        for j in range(i + 1, 4):
            assert math.gcd(allk_items[i][2], allk_items[j][2]) == 1
    for k_len in range(1, 5):
        sub_k = allk_items[:k_len]
        l_k = math.lcm(*(x[2] for x in sub_k))
        assert math.gcd(l_k, 2) == 1
        d_joint_k = Fraction(_r_mod_v(2), 2 * l_k)
        prod_k = Fraction(1)
        for x in sub_k:
            prod_k *= x[3]
        assert d_joint_k == (2 ** (k_len - 1)) * prod_k
        if k_len <= 2:
            cnt_k = sum(
                1
                for b in range(2, 2 * l_k + 2)
                if all(_is_ratio_simultaneous(b, x[0], 2) for x in sub_k)
            )
            assert cnt_k == 1 and Fraction(cnt_k, 2 * l_k) == d_joint_k

    # Benchmark: divisibility criterion vs full-period enumeration as k grows (k = 2, 3, 4)
    # over all C(15, k) menus from the first 15 positive-density ratios in 1 <= u, v <= 8.
    bench_pool_15 = pos_ratios_19[:15]
    k_menu_bench: list[dict[str, object]] = []
    for k_sz in (2, 3, 4):
        combos_k = list(itertools.combinations(bench_pool_15, k_sz))
        reps_crt = 20
        t_crt_0 = time.perf_counter()
        crt_compat_k = 0
        for _ in range(reps_crt):
            crt_compat_k = 0
            for c in combos_k:
                L = math.lcm(*(x[2] for x in c))
                V = math.lcm(*(x[1] for x in c))
                if math.gcd(L, V) == 1 and _r_mod_v(V) > 0:
                    crt_compat_k += 1
        t_crt_ms = ((time.perf_counter() - t_crt_0) / reps_crt) * 1000.0

        t_enum_0 = time.perf_counter()
        enum_compat_k = 0
        sum_periods_k = 0
        for c in combos_k:
            L = math.lcm(*(x[2] for x in c))
            V = math.lcm(*(x[1] for x in c))
            P = math.lcm(L, V)
            sum_periods_k += P
            uvs = [(x[0], x[1], x[0] + x[1]) for x in c]
            adm_k = 0
            for b in range(2, P + 2):
                B = b * b
                ok_all = True
                for u_i, _, s_i in uvs:
                    if B % s_i != 0:
                        ok_all = False
                        break
                    h_i = (B // s_i) * u_i
                    if (B * B) % h_i != 0 or (B * B + h_i) % (B - h_i) != 0:
                        ok_all = False
                        break
                if ok_all:
                    adm_k += 1
            if adm_k > 0:
                enum_compat_k += 1
        t_enum_ms = (time.perf_counter() - t_enum_0) * 1000.0
        assert crt_compat_k == enum_compat_k
        speedup_k = t_enum_ms / t_crt_ms if t_crt_ms > 0 else float("inf")
        k_menu_bench.append(
            {
                "k": k_sz,
                "menus": len(combos_k),
                "compat": crt_compat_k,
                "sum_periods": sum_periods_k,
                "t_crt_ms": t_crt_ms,
                "t_enum_ms": t_enum_ms,
                "speedup": speedup_k,
            }
        )
    print(
        "  [BENCH] k-menu criterion vs full-period scan (15-ratio pool): "
        + "; ".join(
            f"k={row['k']} ({row['menus']} menus, sumP={row['sum_periods']}): "
            f"CRT={row['t_crt_ms']:.3f} ms vs Enum={row['t_enum_ms']:.1f} ms ({row['speedup']:.0f}x)"
            for row in k_menu_bench
        )
    )

    # Arithmetic-probability menu {1/3, 2/3, 1/6}: (1,2), (2,1), (1,5)
    menu_uv = [(1, 2), (2, 1), (1, 5)]
    A_13, R_13, _ = ratio_params[(1, 2)]
    A_23, R_23, _ = ratio_params[(2, 1)]
    A_16, R_16, _ = ratio_params[(1, 5)]
    assert (A_13, R_13) == (3, 1) and (A_23, R_23) == (6, 1) and (A_16, R_16) == (6, 2)
    assert math.gcd(math.lcm(A_13, A_23), math.lcm(2, 1)) == 2
    assert math.gcd(math.lcm(A_13, A_16), math.lcm(2, 5)) == 2
    assert math.gcd(math.lcm(A_23, A_16), math.lcm(1, 5)) == 1
    assert Fraction(_r_mod_v(math.lcm(1, 5)), math.lcm(A_23, A_16) * math.lcm(1, 5)) == Fraction(1, 15)

    # Full period-30 histogram (20, 8, 2), mean 2/5, variance 28/75 (verified over b=2..31 and 2..301)
    hist_30 = [0, 0, 0, 0]
    for b in range(2, 32):
        hits = [(_is_ratio_simultaneous(b, u, v)) for u, v in menu_uv]
        # Verify 1/6 implies 2/3 and 1/3 is mutually exclusive with {2/3, 1/6}
        assert not (hits[0] and hits[1])
        assert not (hits[0] and hits[2])
        if hits[2]:
            assert hits[1]
        assert hits[0] == (b % 6 == 3)
        assert hits[1] == (b % 6 == 0)
        assert hits[2] == (b % 30 in (12, 18))
        hist_30[sum(hits)] += 1
    assert tuple(hist_30[:3]) == (20, 8, 2) and hist_30[3] == 0
    mean_menu = sum(k * Fraction(hist_30[k], 30) for k in range(3))
    var_menu = sum((k - mean_menu) ** 2 * Fraction(hist_30[k], 30) for k in range(3))
    assert mean_menu == Fraction(2, 5)
    assert var_menu == Fraction(28, 75)
    hist_300 = [0, 0, 0]
    for b in range(2, 302):
        cnt = sum(_is_ratio_simultaneous(b, u, v) for u, v in menu_uv)
        hist_300[cnt] += 1
    assert tuple(hist_300) == (200, 80, 20)

    # Formal Laurent trace of f_h (h = 1, 2, 5)
    for h in (1, 2, 5):
        f_h = [Fraction(0)] * 45
        tf_h = [Fraction(0)] * 45
        f_h[0] = Fraction(1)
        tf_h[0] = Fraction(1)
        for j in range(10):
            deg = 3 + 4 * j
            if deg <= 45:
                f_h[deg - 1] = Fraction((-h) ** j)
                tf_h[deg - 1] = Fraction(-((-h) ** j))
        te = trace_formal_branch(f_h, "engel", 3, residue=0)
        tp = trace_formal_branch(tf_h, "pierce", 3, residue=0)
        assert te[1].polynomial == (Fraction(1), Fraction(0), Fraction(1))
        assert tp[1].polynomial == (Fraction(0), Fraction(0), Fraction(1))
        assert te[2].degree == 2 and tp[2].degree == 4

    # 4b. Even u-tail survival at step 2, breaking at step 3: f(t) = t + t^3 / (1 + t^6)
    f_s2 = [Fraction(0)] * 45
    tf_s2 = [Fraction(0)] * 45
    f_s2[0] = Fraction(1)
    tf_s2[0] = Fraction(1)
    for j in range(7):
        deg = 3 + 6 * j
        if deg <= 45:
            f_s2[deg - 1] = Fraction((-1) ** j)
            tf_s2[deg - 1] = Fraction(-1)
    te_s2 = trace_formal_branch(f_s2, "engel", 4, residue=0)
    tp_s2 = trace_formal_branch(tf_s2, "pierce", 4, residue=0)
    # Step 2 preserves t -> it duality: E = b^2 + 1, P = b^2 - 1 (both gamma = 1, even t-tail 4 => s_u = 2)
    assert te_s2[1].polynomial == (Fraction(1), Fraction(0), Fraction(1))
    assert tp_s2[1].polynomial == (Fraction(-1), Fraction(0), Fraction(1))
    assert te_s2[1].gamma == Fraction(1) and tp_s2[1].gamma == Fraction(1)
    # Step 3 breaks t -> it duality: E = b^2 + 1 (keeps deg 2), P = b^2 (jumps to deg 4 at step 4)
    assert te_s2[2].polynomial == (Fraction(1), Fraction(0), Fraction(1))
    assert tp_s2[2].polynomial == (Fraction(0), Fraction(0), Fraction(1))
    assert te_s2[3].degree == 2 and tp_s2[3].degree == 4
    # Exact Fraction verification for b = 2..20
    for b in range(2, 21):
        b6 = b**6
        x_e = Fraction(1, b) + Fraction(b**3, b6 + 1)
        x_p = Fraction(1, b) - Fraction(b**3, b6 - 1)
        e_terms = engel_exact_fraction(x_e, max_terms=4)
        p_terms = pierce_exact_fraction(x_p)
        assert e_terms[:3] == [b, b * b + 1, b * b + 1]
        assert p_terms[:4] == [b, b * b - 1, b * b, b**4 + b * b + 1]

    # 4c. t -> it duality for sinh(t) vs sin(t): 12 formal steps + intervals b=1..20 / b=2..20
    sin_c = [
        Fraction((-1) ** ((n - 1) // 2), math.factorial(n)) if n % 2 == 1 else Fraction(0)
        for n in range(1, 60)
    ]
    sinh_c = [
        Fraction(1, math.factorial(n)) if n % 2 == 1 else Fraction(0)
        for n in range(1, 60)
    ]
    tr_sin_p = trace_formal_branch(sin_c, "pierce", 12, residue=0)
    tr_sinh_e = trace_formal_branch(sinh_c, "engel", 12, residue=0)
    assert tr_sin_p[0].polynomial == (Fraction(0), Fraction(1))
    assert tr_sinh_e[0].polynomial == (Fraction(0), Fraction(1))
    for k in range(2, 13):
        expected_poly = (Fraction(0), Fraction(0), Fraction((2 * k - 2) * (2 * k - 1)))
        expected_gamma = Fraction((2 * k - 2) * (2 * k - 1), (2 * k) * (2 * k + 1))
        assert tr_sin_p[k - 1].polynomial == expected_poly
        assert tr_sinh_e[k - 1].polynomial == expected_poly
        assert tr_sin_p[k - 1].gamma == expected_gamma
        assert tr_sinh_e[k - 1].gamma == expected_gamma

    for b in range(1, 21):
        lo, hi = sin_interval(b, n_terms=26)
        cert_p = certified_pierce_interval(lo, hi, 10)
        assert cert_p == [b] + [(2 * k - 2) * (2 * k - 1) * b * b for k in range(2, 11)]
    for b in range(2, 21):
        lo, hi = sinh_interval(b, n_terms=26)
        cert_e = certified_engel_interval(lo, hi, 10)
        assert cert_e == [b] + [(2 * k - 2) * (2 * k - 1) * b * b for k in range(2, 11)]

    # 5. Universal length-2 Engel repetition & exact congruence-class formulas
    atan_c = [
        Fraction((-1) ** ((n - 1) // 2), n) if n % 2 == 1 else Fraction(0)
        for n in range(1, 50)
    ]
    tanh_c = [Fraction(0)] * 15
    tanh_c[0] = Fraction(1)
    tanh_c[2] = Fraction(-1, 3)
    tanh_c[4] = Fraction(2, 15)
    tanh_c[6] = Fraction(-17, 315)
    tanh_c[8] = Fraction(62, 2835)
    tanh_c[10] = Fraction(-1382, 155925)

    sin_tree = formal_engel_tree(sin_c, 3)
    atan_tree = formal_engel_tree(atan_c, 3)
    tanh_tree = formal_engel_tree(tanh_c, 3)

    assert len(sin_tree) == 5
    assert len(atan_tree) == 2
    assert len(tanh_tree) == 2

    for br in sin_tree:
        assert br.polynomials[0] == (Fraction(1), Fraction(1))
        assert br.polynomials[1] == (Fraction(1), Fraction(1))
        b_test = 10 + br.residue
        assert br.evaluate(b_test)[2] == (6 * b_test + 7) // 5

    for br in atan_tree:
        assert br.polynomials[0] == (Fraction(1), Fraction(1))
        assert br.polynomials[1] == (Fraction(1), Fraction(1))
        b_test = 10 + br.residue
        assert br.evaluate(b_test)[2] == (3 * b_test + 5) // 2

    for br in tanh_tree:
        assert br.polynomials[0] == (Fraction(1), Fraction(1))
        assert br.polynomials[1] == (Fraction(1), Fraction(1))
        b_test = 10 + br.residue
        assert br.evaluate(b_test)[2] == (3 * b_test + 5) // 2

    # Verify exact O(1/b) tails in 1/f_3(1/b): sin -> +21/50, arctan -> +9/5, tanh -> +39/20
    def _f3_inv_o1b_coeff(coeffs: list[Fraction]) -> Fraction:
        f = [Fraction(0)] + list(coeffs)
        f2 = [f[k + 1] + f[k] for k in range(len(f) - 1)]
        f2[0] -= 1
        f3 = [f2[k + 1] + f2[k] for k in range(len(f2) - 1)]
        f3[0] -= 1
        g = f3[1:]  # g[0] + g[1]*t + g[2]*t^2 + ...
        inv0 = Fraction(1, g[0])
        inv1 = -(g[1] * inv0) / g[0]
        inv2 = -(g[1] * inv1 + g[2] * inv0) / g[0]
        return inv2

    assert _f3_inv_o1b_coeff(sin_c) == Fraction(21, 50)
    assert _f3_inv_o1b_coeff(atan_c) == Fraction(9, 5)
    assert _f3_inv_o1b_coeff(tanh_c) == Fraction(39, 20)

    # Exact rational interval verification for b = 2..25 (sin, arctan) and b = 2..100 (tanh)
    # Asymptotic q_3 formula holds for all b >= 3 (sin), and b = 3 or b >= 5 (arctan, tanh);
    # finite low-base exceptions: sin(1/2) -> a_3=4; arctan(1/2) -> 6, arctan(1/4) -> 9;
    # tanh(1/2) -> a_3=7, tanh(1/4) -> a_3=9.
    for b in range(2, 26):
        lo_s, hi_s = sin_interval(b, n_terms=26)
        e_sin = certified_engel_interval(lo_s, hi_s, 4)
        assert e_sin[0] == b + 1 and e_sin[1] == b + 1 and e_sin[2] > b + 1
        if b >= 3:
            assert e_sin[2] == (6 * b + 7) // 5, f"sin(1/{b}): {e_sin}"
        else:
            assert e_sin[2] == 4

        lo_a, hi_a = arctan_interval(b, n_terms=44)
        e_atan = certified_engel_interval(lo_a, hi_a, 4)
        assert e_atan[0] == b + 1 and e_atan[1] == b + 1 and e_atan[2] > b + 1
        if b >= 5:
            assert e_atan[2] == (3 * b + 5) // 2, f"arctan(1/{b}): {e_atan}"
        elif b == 2:
            assert e_atan[2] == 6
        elif b == 4:
            assert e_atan[2] == 9
        else:
            assert e_atan[2] == (3 * b + 5) // 2

    for b in range(2, 101):
        lo_t, hi_t = tanh_interval(b, n_terms=30)
        e_tanh = certified_engel_interval(lo_t, hi_t, 4)
        assert len(e_tanh) >= 3, f"tanh(1/{b}) failed to certify 3 terms: {e_tanh}"
        assert e_tanh[0] == b + 1 and e_tanh[1] == b + 1 and e_tanh[2] > b + 1
        if b == 2:
            assert e_tanh[2] == 7, f"tanh(1/2) exception mismatch: {e_tanh}"
        elif b == 4:
            assert e_tanh[2] == 9, f"tanh(1/4) exception mismatch: {e_tanh}"
        else:
            assert e_tanh[2] == (3 * b + 5) // 2, f"tanh(1/{b}): {e_tanh}"

    # 5b. Unconditional symbolic polynomial proof of third-digit thresholds:
    #     S_7(1/b) < f(1/b) < S_5(1/b) => L_3(b) < x_3 < U_3(b) for all b >= 2.
    bp1 = (Fraction(1), Fraction(1))
    bp1_sq = _poly_mul(bp1, bp1)
    bp2 = (Fraction(2), Fraction(1))

    # sin(1/b): S_5(1/b) = (120 b^4 - 20 b^2 + 1) / (120 b^5),
    #           S_7(1/b) = (5040 b^6 - 840 b^4 + 42 b^2 - 1) / (5040 b^7)
    N5_sin = (Fraction(1), Fraction(0), Fraction(-20), Fraction(0), Fraction(120))
    D5_sin = (Fraction(0),) * 5 + (Fraction(120),)
    N7_sin = (Fraction(-1), Fraction(0), Fraction(42), Fraction(0), Fraction(-840), Fraction(0), Fraction(5040))
    D7_sin = (Fraction(0),) * 7 + (Fraction(5040),)

    num_U2_sin = _poly_sub(_poly_mul(bp1, N5_sin), D5_sin)
    num_L3_sin = _poly_sub(_poly_mul(bp1_sq, N7_sin), _poly_mul(bp2, D7_sin))
    num_U3_sin = _poly_sub(_poly_mul(bp1_sq, N5_sin), _poly_mul(bp2, D5_sin))
    # Steps 1 & 2 for all b >= 2: S_5(1/b) < 1/b, U_2(b) <= 1/b, L_3(b) > 0 => a_1 = a_2 = b + 1
    assert all(c <= 0 for c in _poly_shift(_poly_sub(_poly_mul((Fraction(0), Fraction(1)), N5_sin), D5_sin), 1))
    assert all(c <= 0 for c in _poly_shift(_poly_sub(_poly_mul((Fraction(0), Fraction(1)), num_U2_sin), D5_sin), 1))
    sh_l3_sin = _poly_shift(num_L3_sin, 2)
    assert sh_l3_sin[0] > 0 and all(c >= 0 for c in sh_l3_sin)

    # Step 3 for all b >= 3 across all 5 congruence classes mod 5
    sin_c_map = {0: 5, 1: 4, 2: 3, 3: 7, 4: 6}
    for r, cr in sin_c_map.items():
        b_min = r if r >= 3 else r + 5
        lo_poly = _poly_sub(_poly_mul((Fraction(cr), Fraction(6)), num_L3_sin), _poly_mul((Fraction(5),), D7_sin))
        hi_poly = _poly_sub(_poly_mul((Fraction(5),), D5_sin), _poly_mul((Fraction(cr - 5), Fraction(6)), num_U3_sin))
        lo_sh = _poly_shift(lo_poly, b_min)
        hi_sh = _poly_shift(hi_poly, b_min)
        assert lo_sh[0] > 0 and all(c >= 0 for c in lo_sh), f"sin lo_sh failed for r={r}"
        assert hi_sh[0] > 0 and all(c >= 0 for c in hi_sh), f"sin hi_sh failed for r={r}"

    # arctan(1/b): S_5(1/b) = (15 b^4 - 5 b^2 + 3) / (15 b^5),
    #              S_7(1/b) = (105 b^6 - 35 b^4 + 21 b^2 - 15) / (105 b^7)
    N5_at = (Fraction(3), Fraction(0), Fraction(-5), Fraction(0), Fraction(15))
    D5_at = (Fraction(0),) * 5 + (Fraction(15),)
    N7_at = (Fraction(-15), Fraction(0), Fraction(21), Fraction(0), Fraction(-35), Fraction(0), Fraction(105))
    D7_at = (Fraction(0),) * 7 + (Fraction(105),)

    num_U2_at = _poly_sub(_poly_mul(bp1, N5_at), D5_at)
    num_L3_at = _poly_sub(_poly_mul(bp1_sq, N7_at), _poly_mul(bp2, D7_at))
    num_U3_at = _poly_sub(_poly_mul(bp1_sq, N5_at), _poly_mul(bp2, D5_at))
    assert all(c <= 0 for c in _poly_shift(_poly_sub(_poly_mul((Fraction(0), Fraction(1)), N5_at), D5_at), 1))
    assert all(c <= 0 for c in _poly_shift(_poly_sub(_poly_mul((Fraction(0), Fraction(1)), num_U2_at), D5_at), 1))
    sh_l3_at = _poly_shift(num_L3_at, 2)
    assert sh_l3_at[0] > 0 and all(c >= 0 for c in sh_l3_at)

    # Step 3 for all b >= 5 across both congruence classes mod 2 (and even b=3 for odd b)
    for r, cr, b_min in ((0, 4, 6), (1, 5, 5), (1, 5, 3)):
        lo_poly = _poly_sub(_poly_mul((Fraction(cr), Fraction(3)), num_L3_at), _poly_mul((Fraction(2),), D7_at))
        hi_poly = _poly_sub(_poly_mul((Fraction(2),), D5_at), _poly_mul((Fraction(cr - 2), Fraction(3)), num_U3_at))
        lo_sh = _poly_shift(lo_poly, b_min)
        hi_sh = _poly_shift(hi_poly, b_min)
        assert lo_sh[0] > 0 and all(c >= 0 for c in lo_sh), f"atan lo_sh failed for r={r}, b_min={b_min}"
        assert hi_sh[0] > 0 and all(c >= 0 for c in hi_sh), f"atan hi_sh failed for r={r}, b_min={b_min}"

    # tanh(1/b): S_5(1/b) = (15 b^4 - 5 b^2 + 2) / (15 b^5),
    #            S_7(1/b) = (315 b^6 - 105 b^4 + 42 b^2 - 17) / (315 b^7)
    N5_th = (Fraction(2), Fraction(0), Fraction(-5), Fraction(0), Fraction(15))
    D5_th = (Fraction(0),) * 5 + (Fraction(15),)
    N7_th = (Fraction(-17), Fraction(0), Fraction(42), Fraction(0), Fraction(-105), Fraction(0), Fraction(315))
    D7_th = (Fraction(0),) * 7 + (Fraction(315),)

    num_U2_th = _poly_sub(_poly_mul(bp1, N5_th), D5_th)
    num_L3_th = _poly_sub(_poly_mul(bp1_sq, N7_th), _poly_mul(bp2, D7_th))
    num_U3_th = _poly_sub(_poly_mul(bp1_sq, N5_th), _poly_mul(bp2, D5_th))
    assert all(c <= 0 for c in _poly_shift(_poly_sub(_poly_mul((Fraction(0), Fraction(1)), N5_th), D5_th), 1))
    assert all(c <= 0 for c in _poly_shift(_poly_sub(_poly_mul((Fraction(0), Fraction(1)), num_U2_th), D5_th), 1))
    sh_l3_th = _poly_shift(num_L3_th, 2)
    assert sh_l3_th[0] > 0 and all(c >= 0 for c in sh_l3_th)
    sh_s7_th = _poly_shift(_poly_sub(_poly_mul(bp1, N7_th), D7_th), 1)
    assert sh_s7_th[0] > 0 and all(c >= 0 for c in sh_s7_th)

    # Step 3 for tanh(1/b): b >= 5 and b = 3, plus failure at b = 4 (a_3 = 9)
    for r, cr, b_min in ((0, 4, 6), (1, 5, 5), (1, 5, 3)):
        lo_poly = _poly_sub(_poly_mul((Fraction(cr), Fraction(3)), num_L3_th), _poly_mul((Fraction(2),), D7_th))
        hi_poly = _poly_sub(_poly_mul((Fraction(2),), D5_th), _poly_mul((Fraction(cr - 2), Fraction(3)), num_U3_th))
        lo_sh = _poly_shift(lo_poly, b_min)
        hi_sh = _poly_shift(hi_poly, 1)
        assert lo_sh[0] > 0 and all(c >= 0 for c in lo_sh), f"tanh lo_sh failed for r={r}, b_min={b_min}"
        assert hi_sh[0] > 0 and all(c >= 0 for c in hi_sh), f"tanh hi_sh failed for r={r}, b_min={b_min}"
        if r == 0:
            # Verify b=4 failure of Q*L_3 > 1 and 1/9 < L_3(4) < U_3(4) < 1/8
            p_lo_4 = sum(c * (4**i) for i, c in enumerate(lo_poly))
            assert p_lo_4 == -168080
            L3_4 = Fraction(sum(c * (4**i) for i, c in enumerate(num_L3_th)), 315 * (4**7))
            U3_4 = Fraction(sum(c * (4**i) for i, c in enumerate(num_U3_th)), 15 * (4**5))
            assert Fraction(1, 9) < L3_4 < U3_4 < Fraction(1, 8)

    print(
        f"  [PASS] exp duality (12 steps), 22-branch duality, ln obstruction (k=3), "
        f"t -> it mod-3 counterexample (b=4..50, exact b=4/7 Engel+Pierce), "
        f"ALL {pair_count} (b,h) pairs (b<=40) & {pair_count_200} Divisor-Termination pairs "
        f"(b<=200: {engel_term_count} Engel, {pierce_term_count} Pierce, {simul_term_count}/{simul_term_count} bijective simultaneous, "
        f"{equal_3rd_count} equal-3rd midpoints, {off_mid3_count} odd-3k off-midpoints, {comp_6k_count} complementary 6|b), "
        f"fixed-ratio density across {ratio_pair_count} coprime pairs (1<=u,v<=20, {ratio_adm_count} period-Av bases) "
        f"& h=B/6 ({len(b6_bases)} bases in 2..1000), "
        f"joint menu density across {joint_pair_count} pairs of 24 ratios "
        f"({joint_gcd_excl} gcd>1 excl., {joint_rv0_excl} R(V)=0 excl., {joint_pos_count} positive, {joint_adm_total} period bases), "
        f"k-menu theorem across {triple_total} triples of 19 pos-density ratios (1<=u,v<=8: {triple_incompat} incompat, {triple_compat} compat, min factor={min_triple_factor} at {{1/2,1/6,7/8}}, {triple_eq_count} Case-1 equality triples + Case-2 {{1/3,5/7,11/13}} & 220 triples) "
        f"& {{1/3,2/3,1/6}} period-30 (20,8,2), E[X]=2/5, Var(X)=28/75, "
        f"even-tail survival/step-3 break (b=2..20), sin/sinh closed forms (b=1..20 / 2..20), "
        f"and symbolic + interval Engel congruence thresholds for sin(1/b), arctan(1/b), and tanh(1/b) (b=2..100). 0 errors."
    )
    return {
        "sin_tree": sin_tree,
        "atan_tree": atan_tree,
        "pair_count": pair_count,
        "pair_count_200": pair_count_200,
        "engel_term_count": engel_term_count,
        "pierce_term_count": pierce_term_count,
        "simul_term_count": simul_term_count,
        "equal_3rd_count": equal_3rd_count,
        "comp_6k_count": comp_6k_count,
        "div_speedup": div_speedup,
        "enum_speedup": enum_speedup,
        "k_menu_bench": k_menu_bench,
    }


# =============================================================================
# VERIFICATION 6: Independent Pure-Python Formal Laurent & Menu Oracle
# (Uses ONLY fractions.Fraction, tuples/lists, and math -- ZERO calls to ceexp)
# =============================================================================


def _ora_trim(order: int, coeffs: tuple[Fraction, ...]) -> tuple[int, tuple[Fraction, ...]] | None:
    """Strip leading zero terms from a formal Laurent series (order, coeffs)."""
    i = 0
    n = len(coeffs)
    while i < n and coeffs[i] == 0:
        i += 1
    if i == n:
        return None
    return (order + i, tuple(coeffs[i:]))


def _ora_inv(order: int, coeffs: tuple[Fraction, ...], max_len: int) -> tuple[int, tuple[Fraction, ...]]:
    """Pure-Python multiplicative inverse 1 / S(t) truncated to max_len terms."""
    c0 = coeffs[0]
    inv = [Fraction(1) / c0]
    n_c = len(coeffs)
    for k in range(1, max_len):
        s = Fraction(0)
        for j in range(1, min(k + 1, n_c)):
            s += coeffs[j] * inv[k - j]
        inv.append(-s / c0)
    return (-order, tuple(inv))


def _ora_mul(
    s1: tuple[int, tuple[Fraction, ...]],
    s2: tuple[int, tuple[Fraction, ...]],
    max_len: int,
) -> tuple[int, tuple[Fraction, ...]] | None:
    """Pure-Python product of two formal Laurent series truncated to max_len terms."""
    d1, c1 = s1
    d2, c2 = s2
    n = min(max_len, len(c1) + len(c2) - 1)
    out = [Fraction(0)] * n
    for i, a in enumerate(c1):
        if i >= n:
            break
        if a == 0:
            continue
        for j, b in enumerate(c2):
            if i + j >= n:
                break
            out[i + j] += a * b
    return _ora_trim(d1 + d2, tuple(out))


def _ora_rational_series(
    num: tuple[Fraction | int, ...],
    den: tuple[Fraction | int, ...],
    max_len: int,
) -> tuple[int, tuple[Fraction, ...]]:
    """Pure-Python series expansion of N(t) / D(t) around t = 0."""
    d0 = Fraction(den[0])
    if d0 == 0:
        raise ValueError("Denominator constant term must be nonzero")
    out: list[Fraction] = []
    for k in range(max_len):
        acc = Fraction(num[k]) if k < len(num) else Fraction(0)
        for j in range(1, min(k + 1, len(den))):
            acc -= Fraction(den[j]) * out[k - j]
        out.append(acc / d0)
    trimmed = _ora_trim(0, tuple(out))
    assert trimmed is not None
    return trimmed


def _ora_poly_eval(poly: tuple[Fraction, ...], x: int | Fraction) -> Fraction:
    """Evaluate sum_m poly[m] * x^m in pure Fraction arithmetic."""
    val = Fraction(0)
    xp = Fraction(1)
    xf = Fraction(x)
    for coeff in poly:
        val += coeff * xp
        xp *= xf
    return val


def _ora_poly_neg_arg(poly: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    """Return q*(b) = -q(-b) for a polynomial tuple."""
    return tuple((-((-1) ** i)) * c for i, c in enumerate(poly))


def _ora_extract_principal_and_tail(
    inv_order: int, inv_coeffs: tuple[Fraction, ...]
) -> tuple[tuple[Fraction, ...], int | None, Fraction | None]:
    """Split 1/S(t) = P(t^{-1}) + R(t) into principal polynomial tuple and tail."""
    assert inv_order <= 0
    deg = -inv_order
    poly = [Fraction(0)] * (deg + 1)
    for idx in range(min(deg + 1, len(inv_coeffs))):
        power_of_t = inv_order + idx
        poly[-power_of_t] = inv_coeffs[idx]
    tail_idx = deg + 1
    while tail_idx < len(inv_coeffs) and inv_coeffs[tail_idx] == 0:
        tail_idx += 1
    if tail_idx >= len(inv_coeffs):
        return (tuple(poly), None, None)
    tail_order = inv_order + tail_idx
    return (tuple(poly), tail_order, inv_coeffs[tail_idx])


def _ora_expand_tree(
    series: tuple[int, tuple[Fraction, ...]],
    mode: str,
    steps: int,
    max_len: int = 36,
) -> list[dict[str, object]]:
    """Pure-Python congruence-branching formal Engel/Pierce engine (no ceexp.laurent)."""

    def _rec(
        cur_s: tuple[int, tuple[Fraction, ...]] | None,
        step_idx: int,
        mod: int,
        res: int,
        polys: tuple[tuple[Fraction, ...], ...],
        degs: tuple[int, ...],
        gammas: tuple[Fraction, ...],
        bhits: tuple[bool, ...],
        torders: tuple[int | None, ...],
        tleads: tuple[Fraction | None, ...],
    ) -> list[dict[str, object]]:
        if step_idx > steps or cur_s is None:
            return [
                {
                    "modulus": mod,
                    "residue": res,
                    "polynomials": polys,
                    "degrees": degs,
                    "gammas": gammas,
                    "boundary_hits": bhits,
                    "tail_orders": torders,
                    "tail_leadings": tleads,
                }
            ]
        d_k, c_k = cur_s
        assert d_k >= 1 and c_k[0] > 0
        # Preserve enough precision to read positive-order tails after cancellation
        work_len = max(len(c_k), d_k + 12)
        inv_d, inv_c = _ora_inv(d_k, c_k, work_len)
        p_poly, s_tail, alpha_tail = _ora_extract_principal_and_tail(inv_d, inv_c)

        den_lcm = 1
        for coeff in p_poly[1:]:
            den_lcm = math.lcm(den_lcm, coeff.denominator)
        new_mod = math.lcm(mod, den_lcm)
        step_mult = new_mod // mod
        step_variants: list[
            tuple[int, int, tuple[Fraction, ...], Fraction, bool, tuple[int, tuple[Fraction, ...]] | None]
        ] = []

        for k_lift in range(step_mult):
            new_res = res + k_lift * mod
            p_val = _ora_poly_eval(p_poly, new_res)
            is_bh = p_val.denominator == 1
            if not is_bh:
                frac_p = p_val - math.floor(p_val)
                if mode == "engel":
                    delta = Fraction(1) - frac_p
                    q_poly = (p_poly[0] + delta, *p_poly[1:])
                else:
                    delta = frac_p
                    q_poly = (p_poly[0] - delta, *p_poly[1:])
            else:
                if s_tail is None:
                    # Exact rational termination: 1/S(t) = P(t^{-1}) with zero tail
                    delta = Fraction(0)
                    q_poly = p_poly
                elif mode == "engel":
                    assert alpha_tail is not None
                    delta = Fraction(1) if alpha_tail > 0 else Fraction(0)
                    q_poly = (p_poly[0] + delta, *p_poly[1:])
                else:
                    assert alpha_tail is not None
                    delta = Fraction(1) if alpha_tail < 0 else Fraction(0)
                    q_poly = (p_poly[0] - delta, *p_poly[1:])

            # Build q(t^{-1}) as a formal Laurent tuple in t: lowest power -deg
            q_deg = len(q_poly) - 1
            q_laurent_coeffs = tuple(q_poly[q_deg - j] for j in range(q_deg + 1))
            prod = _ora_mul((-q_deg, q_laurent_coeffs), cur_s, len(c_k))
            if prod is None:
                next_s = (0, (Fraction(-1),)) if mode == "engel" else (0, (Fraction(1),))
            else:
                p_ord, p_cfs = prod
                if mode == "engel":
                    assert p_ord == 0
                    updated = (p_cfs[0] - 1, *p_cfs[1:])
                    next_s = _ora_trim(0, updated)
                else:
                    assert p_ord == 0
                    updated = (1 - p_cfs[0], *(-c for c in p_cfs[1:]))
                    next_s = _ora_trim(0, updated)
            step_variants.append((new_mod, new_res, q_poly, delta, is_bh, next_s))

        # Collapse spurious modulus splits when all lifted classes yield identical step data
        first_sig = step_variants[0][2:]
        if all(v[2:] == first_sig for v in step_variants):
            step_variants = [(mod, res, *first_sig)]

        branches: list[dict[str, object]] = []
        for v_mod, v_res, q_poly, delta, is_bh, next_s in step_variants:
            branches.extend(
                _rec(
                    next_s,
                    step_idx + 1,
                    v_mod,
                    v_res,
                    (*polys, q_poly),
                    (*degs, d_k),
                    (*gammas, delta),
                    (*bhits, is_bh),
                    (*torders, s_tail),
                    (*tleads, alpha_tail),
                )
            )
        return branches

    return _rec(series, 1, 1, 0, (), (), (), (), (), ())


def verify_independent_duality_and_menu_oracle() -> None:
    print("\n" + "=" * 72)
    print("ORACLE: Independent Pure-Python Formal Laurent & Menu Verification")
    print("=" * 72)

    # ------------------------------------------------------------------
    # (A) Independent check of thm:laurent-duality (t -> -t)
    # ------------------------------------------------------------------
    # A1. exp(t) - 1 vs 1 - exp(-t): 8 steps, odd order, no boundary hit
    n_terms = 36
    s_exp_e = (1, tuple(Fraction(1, math.factorial(n)) for n in range(1, n_terms + 1)))
    s_exp_p = (1, tuple(Fraction((-1) ** (n - 1), math.factorial(n)) for n in range(1, n_terms + 1)))
    tr_exp_e = _ora_expand_tree(s_exp_e, "engel", 8)
    tr_exp_p = _ora_expand_tree(s_exp_p, "pierce", 8)
    assert len(tr_exp_e) == len(tr_exp_p) == 1
    for pe, pp in zip(tr_exp_e[0]["polynomials"], tr_exp_p[0]["polynomials"]):  # type: ignore[arg-type]
        assert pp == _ora_poly_neg_arg(pe)
    assert tr_exp_e[0]["gammas"] == tr_exp_p[0]["gammas"]

    # A2. Generic branching series across all 22 congruence classes at depth 2
    c_gen = [Fraction(2, 3), Fraction(1, 5), Fraction(3, 7), Fraction(1, 11), Fraction(2, 13)] + [
        Fraction(1, 2 * n + 3) for n in range(6, 30)
    ]
    s_gen_e = (1, tuple(c_gen))
    s_gen_p = (1, tuple((-1) ** i * c for i, c in enumerate(c_gen)))
    tree_gen_e = _ora_expand_tree(s_gen_e, "engel", 2)
    tree_gen_p = _ora_expand_tree(s_gen_p, "pierce", 2)
    assert len(tree_gen_e) == len(tree_gen_p) == 22
    by_mr_e = {(br["modulus"], br["residue"]): br for br in tree_gen_e}
    for br_p in tree_gen_p:
        mod_p = int(br_p["modulus"])  # type: ignore[arg-type]
        res_p = int(br_p["residue"])  # type: ignore[arg-type]
        br_e = by_mr_e[(mod_p, (-res_p) % mod_p)]
        assert br_p["degrees"] == br_e["degrees"]
        assert br_p["gammas"] == br_e["gammas"]
        for pe, pp in zip(br_e["polynomials"], br_p["polynomials"]):  # type: ignore[arg-type]
            assert pp == _ora_poly_neg_arg(pe)

    # A3. Odd-tail boundary hits:
    #   (i) -ln(1-t) vs ln(1+t) (alpha_1 = +3/5 > 0 at k=3 -> Pierce degree jump 1->2)
    s_ln_e = (1, tuple(Fraction(1, n) for n in range(1, 32)))
    s_ln_p = (1, tuple(Fraction((-1) ** (n - 1), n) for n in range(1, 32)))
    tr_ln_e = _ora_expand_tree(s_ln_e, "engel", 4)[0]
    tr_ln_p = _ora_expand_tree(s_ln_p, "pierce", 4)[0]
    assert tr_ln_p["polynomials"][:2] == tuple(  # type: ignore[index]
        _ora_poly_neg_arg(p) for p in tr_ln_e["polynomials"][:2]  # type: ignore[index]
    )
    assert tr_ln_e["boundary_hits"][2] and tr_ln_p["boundary_hits"][2]  # type: ignore[index]
    assert tr_ln_e["tail_orders"][2] == 1 and tr_ln_e["tail_leadings"][2] == Fraction(3, 5)  # type: ignore[index]
    assert tr_ln_e["degrees"][3] == 1 and tr_ln_p["degrees"][3] == 2  # type: ignore[index]

    #   (ii) Negative odd tail alpha_1 < 0 vs positive odd tail alpha_1 > 0 at step 1:
    #   t/(1 - t^2) has 1/f = t^{-1} - t (alpha_1 = -1 < 0 -> Engel jumps degree 1->2)
    #   t/(1 + t^2) has 1/f = t^{-1} + t (alpha_1 = +1 > 0 -> Pierce jumps degree 1->2)
    s_neg_tail = _ora_rational_series((0, 1), (1, 0, -1), 24)
    s_pos_tail = _ora_rational_series((0, 1), (1, 0, 1), 24)
    tr_nt_e = _ora_expand_tree(s_neg_tail, "engel", 2)[0]
    tr_nt_p = _ora_expand_tree(s_neg_tail, "pierce", 2)[0]
    assert tr_nt_e["tail_orders"][0] == 1 and tr_nt_e["tail_leadings"][0] == Fraction(-1)  # type: ignore[index]
    assert tr_nt_e["gammas"][0] == 0 and tr_nt_p["gammas"][0] == 1  # type: ignore[index]
    assert tr_nt_e["degrees"] == (1, 2) and tr_nt_p["degrees"] == (1, 1)

    tr_pt_e = _ora_expand_tree(s_pos_tail, "engel", 2)[0]
    tr_pt_p = _ora_expand_tree(s_pos_tail, "pierce", 2)[0]
    assert tr_pt_e["tail_orders"][0] == 1 and tr_pt_e["tail_leadings"][0] == Fraction(1)  # type: ignore[index]
    assert tr_pt_e["gammas"][0] == 1 and tr_pt_p["gammas"][0] == 0  # type: ignore[index]
    assert tr_pt_e["degrees"] == (1, 1) and tr_pt_p["degrees"] == (1, 2)

    # A4. Even-tail boundary survival in t -> -t: t/(1 + t^3) vs t/(1 - t^3)
    # 1/f = t^{-1} + t^2 (s = 2 even -> survives k=1, then breaks at k=2 with s = 1 odd!)
    s_ev_e = _ora_rational_series((0, 1), (1, 0, 0, 1), 24)
    s_ev_p = _ora_rational_series((0, 1), (1, 0, 0, -1), 24)
    tr_ev_e = _ora_expand_tree(s_ev_e, "engel", 2)[0]
    tr_ev_p = _ora_expand_tree(s_ev_p, "pierce", 2)[0]
    assert tr_ev_e["boundary_hits"][0] and tr_ev_e["tail_orders"][0] == 2  # type: ignore[index]
    assert tr_ev_p["polynomials"][0] == _ora_poly_neg_arg(tr_ev_e["polynomials"][0])  # type: ignore[index]
    assert tr_ev_e["gammas"][0] == tr_ev_p["gammas"][0] == Fraction(1)  # type: ignore[index]
    assert tr_ev_e["boundary_hits"][1] and tr_ev_e["tail_orders"][1] == 1  # type: ignore[index]
    assert tr_ev_p["polynomials"][1] != _ora_poly_neg_arg(tr_ev_e["polynomials"][1])  # type: ignore[index]

    # A5. Non-odd series with even-power terms: f(t) = t + (1/2)t^2 + (1/3)t^3 + ... vs -f(-t)
    s_mix_e = (1, tuple(Fraction(1, n) for n in range(1, 26)))
    s_mix_p = (1, tuple(Fraction((-1) ** (n - 1), n) for n in range(1, 26)))
    tr_mix_e = _ora_expand_tree(s_mix_e, "engel", 2)
    tr_mix_p = _ora_expand_tree(s_mix_p, "pierce", 2)
    assert len(tr_mix_e) == len(tr_mix_p) == 1  # non-boundary at k=1,2 for -ln(1-t) -> ln(1+t)
    for step_idx in (0, 1):
        assert tr_mix_p[0]["polynomials"][step_idx] == _ora_poly_neg_arg(  # type: ignore[index]
            tr_mix_e[0]["polynomials"][step_idx]  # type: ignore[index]
        )

    # Mixed even/odd-power non-boundary series: t + (2/3)t^2 + (1/5)t^3 + ...
    c_even_mix = [Fraction(1), Fraction(2, 3)] + [Fraction(1, 2 * n + 1) for n in range(2, 26)]
    s_em_e = (1, tuple(c_even_mix))
    s_em_p = (1, tuple((-1) ** i * c for i, c in enumerate(c_even_mix)))
    tr_em_e = _ora_expand_tree(s_em_e, "engel", 2)
    tr_em_p = _ora_expand_tree(s_em_p, "pierce", 2)
    assert len(tr_em_e) == len(tr_em_p) == 2
    by_em_e = {(br["modulus"], br["residue"]): br for br in tr_em_e}
    for br_p in tr_em_p:
        mod_p = int(br_p["modulus"])  # type: ignore[arg-type]
        res_p = int(br_p["residue"])  # type: ignore[arg-type]
        br_e = by_em_e[(mod_p, (-res_p) % mod_p)]
        for pe, pp in zip(br_e["polynomials"], br_p["polynomials"]):  # type: ignore[arg-type]
            assert pp == _ora_poly_neg_arg(pe)

    # ------------------------------------------------------------------
    # (B) Independent check of thm:it-conditional (t -> it) on odd & even-tail series
    # ------------------------------------------------------------------
    def _check_it_pair(
        name: str,
        odd_coeffs_c: list[Fraction],
        u_steps: int,
        expected_first_break_by_res: dict[int, int | None] | None = None,
    ) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
        """Verify step-1 reduction f_2(t)=F_2(u), tilde_f_2(t)=-F_2(-u) and u-level duality."""
        c0 = odd_coeffs_c[0]
        assert c0 > 0 and c0.denominator == 1 or c0 == 1
        # Step 1 directly in t
        f_t = (1, tuple(odd_coeffs_c[j // 2] if j % 2 == 0 else Fraction(0) for j in range(2 * len(odd_coeffs_c))))
        tf_t = (
            1,
            tuple(
                ((-1) ** (j // 2)) * odd_coeffs_c[j // 2] if j % 2 == 0 else Fraction(0)
                for j in range(2 * len(odd_coeffs_c))
            ),
        )
        tr_t_e = _ora_expand_tree(f_t, "engel", 1)[0]
        tr_t_p = _ora_expand_tree(tf_t, "pierce", 1)[0]
        q1 = (Fraction(0), Fraction(1) / c0)
        assert tr_t_e["polynomials"][0] == q1 and tr_t_p["polynomials"][0] == q1  # type: ignore[index]

        # Reduced u = t^2 series F_2(u) and -F_2(-u)
        F2 = (1, tuple(c / c0 for c in odd_coeffs_c[1:]))
        tF2 = (1, tuple(((-1) ** idx) * (c / c0) for idx, c in enumerate(odd_coeffs_c[1:])))
        tr_u_e = _ora_expand_tree(F2, "engel", u_steps)
        tr_u_p = _ora_expand_tree(tF2, "pierce", u_steps)
        mod_u = math.lcm(*(int(br["modulus"]) for br in tr_u_e + tr_u_p))  # type: ignore[arg-type]

        def _find_branch(tree: list[dict[str, object]], target_r: int) -> dict[str, object]:
            matches = [br for br in tree if target_r % int(br["modulus"]) == int(br["residue"])]  # type: ignore[arg-type]
            assert len(matches) == 1, f"{name}: expected unique branch for R={target_r}, got {len(matches)}"
            return matches[0]

        for r_plus in range(mod_u):
            br_p = _find_branch(tr_u_p, r_plus)
            r_minus = (-r_plus) % mod_u
            br_e = _find_branch(tr_u_e, r_minus)
            # Find first breaking step per Theorem thm:it-conditional(2a)
            first_break: int | None = None
            for s_idx in range(u_steps):
                if br_e["boundary_hits"][s_idx]:  # type: ignore[index]
                    tail_ord = br_e["tail_orders"][s_idx]  # type: ignore[index]
                    assert tail_ord is not None
                    if tail_ord % 2 == 1:
                        first_break = s_idx + 2  # k = s_idx + 2 in original t-steps
                        break
            if expected_first_break_by_res is not None:
                exp_b = expected_first_break_by_res[r_plus % len(expected_first_break_by_res)]
                assert first_break == exp_b, (
                    f"{name} r+={r_plus}: expected break {exp_b}, got {first_break}"
                )
            limit_idx = u_steps if first_break is None else (first_break - 2)
            for s_idx in range(limit_idx):
                assert br_p["polynomials"][s_idx] == _ora_poly_neg_arg(br_e["polynomials"][s_idx])  # type: ignore[index]
                assert br_p["gammas"][s_idx] == br_e["gammas"][s_idx]  # type: ignore[index]
            if first_break is not None:
                b_idx = first_break - 2
                assert br_p["polynomials"][b_idx] != _ora_poly_neg_arg(br_e["polynomials"][b_idx])  # type: ignore[index]
        return tr_u_e, tr_u_p

    # B1. sinh(t) vs sin(t): 6 u-steps (k=2..7), zero breaks
    sinh_c = [Fraction(1, math.factorial(2 * j + 1)) for j in range(20)]
    _tr_sinh_u, tr_sin_u = _check_it_pair("sinh/sin", sinh_c, u_steps=6, expected_first_break_by_res={0: None})
    for idx in range(6):
        k_orig = idx + 2
        expected_poly = (Fraction(0), Fraction((2 * k_orig - 2) * (2 * k_orig - 1)))
        assert tr_sin_u[0]["polynomials"][idx] == expected_poly  # type: ignore[index]

    # B2. artanh(t) vs arctan(t): 2 u-steps (k=2, 3), zero breaks across mod-M classes
    atanh_c = [Fraction(1, 2 * j + 1) for j in range(18)]
    _tr_atanh_u, tr_atan_u = _check_it_pair("artanh/arctan", atanh_c, u_steps=2)
    # Cross-check against direct Fraction interval evaluation at b = 10, 11
    for b in (10, 11):
        B = b * b
        br_p = next(
            br for br in tr_atan_u if B % int(br["modulus"]) == int(br["residue"])  # type: ignore[arg-type]
        )
        lo_at, hi_at = arctan_interval(b)
        p_terms = certified_pierce_interval(lo_at, hi_at, 3)
        assert p_terms[0] == b
        assert Fraction(p_terms[1]) == _ora_poly_eval(br_p["polynomials"][0], B)  # type: ignore[index]
        assert Fraction(p_terms[2]) == _ora_poly_eval(br_p["polynomials"][1], B)  # type: ignore[index]

    # B3. Mod-3 branch flip: F(u) = 3u/(1 + u + 3u^2)
    # Note: for integer b, R+ = b^2 mod 3 lies in {0, 1}; R+ = 1 breaks at k=2 via R- = 2,
    # while the non-square residue R+ = 2 survives k=2 (R- = 1) and breaks at k=3.
    f_mod3_u = _ora_rational_series((0, 3), (1, 1, 3), 18)
    f_mod3_c = [Fraction(1)] + list(f_mod3_u[1])
    _check_it_pair(
        "mod3-flip",
        f_mod3_c,
        u_steps=2,
        expected_first_break_by_res={0: None, 1: 2, 2: 3},
    )

    # B4. Non-boundary mod-3 dual-branch shift: F_sym(u) = 3u/(1 + 3u^2)
    f_sym_u = _ora_rational_series((0, 3), (1, 0, 3), 16)
    f_sym_c = [Fraction(1)] + list(f_sym_u[1])
    tr_sym_e, tr_sym_p = _check_it_pair(
        "mod3-sym",
        f_sym_c,
        u_steps=1,
        expected_first_break_by_res={0: 2, 1: None, 2: None},
    )
    # Explicit check: same-branch reflection fails on R+ = 1 while dual-branch R- = 2 succeeds
    e_by_r = {int(br["residue"]): br for br in tr_sym_e}  # type: ignore[arg-type]
    p_by_r = {int(br["residue"]): br for br in tr_sym_p}  # type: ignore[arg-type]
    assert p_by_r[1]["polynomials"][0] == _ora_poly_neg_arg(e_by_r[2]["polynomials"][0])  # type: ignore[index]
    assert p_by_r[1]["polynomials"][0] != _ora_poly_neg_arg(e_by_r[1]["polynomials"][0])  # type: ignore[index]

    # B5. Odd-tail family f_h(t) = t + t^3/(1 + h*t^4) for h in {1, 2, 3}: immediate break at k=2 (s_u=1)
    for h_val in (1, 2, 3):
        fh_u = _ora_rational_series((0, 1), (1, 0, h_val), 18)
        fh_c = [Fraction(1)] + list(fh_u[1])
        _check_it_pair(f"fh(h={h_val})", fh_c, u_steps=2, expected_first_break_by_res={0: 2})

    # B6. Even-tail s_u=2 survival: t + t^3/(1 + t^6) -> survives k=2, breaks at k=3
    s2_u = _ora_rational_series((0, 1), (1, 0, 0, 1), 18)
    _check_it_pair("even-su=2", [Fraction(1)] + list(s2_u[1]), u_steps=3, expected_first_break_by_res={0: 3})

    # B7. Higher odd-tail s_u=3 (breaks at k=2) vs higher even-tail s_u=4 (survives k=2, breaks at k=3)
    s3_u = _ora_rational_series((0, 1), (1, 0, 0, 0, 1), 20)
    _check_it_pair("odd-su=3", [Fraction(1)] + list(s3_u[1]), u_steps=2, expected_first_break_by_res={0: 2})
    s4_u = _ora_rational_series((0, 1), (1, 0, 0, 0, 0, 1), 22)
    tr_s4_e, tr_s4_p = _check_it_pair(
        "even-su=4", [Fraction(1)] + list(s4_u[1]), u_steps=3, expected_first_break_by_res={0: 3}
    )
    # Cross-check even-tail s_u=4 against exact Fraction greedy algorithms at b = 3, 4
    for b in (3, 4):
        B = b * b
        f_s4_val = Fraction(1, b) + Fraction(1, b**3) / (1 + Fraction(1, b**10))
        tf_s4_val = Fraction(1, b) - Fraction(1, b**3) / (1 - Fraction(1, b**10))
        e_s4 = engel_exact_fraction(f_s4_val, max_terms=6)
        p_s4 = pierce_exact_fraction(tf_s4_val)
        assert e_s4[1] == _ora_poly_eval(tr_s4_e[0]["polynomials"][0], B)  # type: ignore[index]
        assert p_s4[1] == _ora_poly_eval(tr_s4_p[0]["polynomials"][0], B)  # type: ignore[index]
        assert p_s4[1] == B - 1 and e_s4[1] == B + 1

    # ------------------------------------------------------------------
    # (C) Independent check of thm:k-menu-bound(3) equality characterization
    # ------------------------------------------------------------------
    def _ora_factor(n: int) -> dict[int, int]:
        out: dict[int, int] = {}
        d = 2
        rem = n
        while d * d <= rem:
            while rem % d == 0:
                out[d] = out.get(d, 0) + 1
                rem //= d
            d += 1 if d == 2 else 2
        if rem > 1:
            out[rem] = out.get(rem, 0) + 1
        return out

    def _ora_crt_params(u: int, v: int) -> tuple[int, int, Fraction]:
        assert math.gcd(u, v) == 1
        A = 1
        for p, e in _ora_factor(u * (u + v)).items():
            A *= p ** ((e + 1) // 2)
        rv = sum(1 for x in range(v) if (x * x + 1) % v == 0)
        return A, rv, Fraction(rv, A * v)

    # Representative menus (Case 1 equalities, Case 1 strict >, Case 2 equalities, Case 2 strict >, incompatible)
    menu_cases: list[tuple[str, list[tuple[int, int]], bool, bool]] = [
        ("Case1 k=2 eq {1/2, 1/6}", [(1, 1), (1, 5)], True, True),
        ("Case1 k=2 eq {1/2, 3/4}", [(1, 1), (3, 1)], True, True),
        ("Case1 k=2 eq {1/2, 7/8}", [(1, 1), (7, 1)], True, True),
        ("Case1 k=2 strict {1/6, 3/4} (gcd(A/2)=3)", [(1, 5), (3, 1)], True, False),
        ("Case1 k=2 strict {3/8, 7/8} (both 4|A)", [(3, 5), (7, 1)], True, False),
        ("Case1 k=3 eq {1/2, 1/6, 7/8}", [(1, 1), (1, 5), (7, 1)], True, True),
        ("Case1 k=3 strict {1/2, 1/6, 3/4} (gcd(A/2)=3)", [(1, 1), (1, 5), (3, 1)], True, False),
        ("Case1 k=3 eq {1/2, 1/6, 1/14}", [(1, 1), (1, 5), (1, 13)], True, True),
        ("Case1 k=3 strict {1/6, 1/26, 7/8} (shared v=5)", [(1, 5), (1, 25), (7, 1)], True, False),
        ("Case1 k=4 eq {1/2, 1/6, 7/8, 1/38}", [(1, 1), (1, 5), (7, 1), (1, 37)], True, True),
        ("Case2 k=2 eq {1/3, 5/7}", [(1, 2), (5, 2)], True, True),
        ("Case2 k=3 eq {1/3, 5/7, 11/13}", [(1, 2), (5, 2), (11, 2)], True, True),
        ("Case2 k=3 strict {1/3, 3/5, 5/7} (shared A)", [(1, 2), (3, 2), (5, 2)], True, False),
        ("Case2 k=3 strict {1/3, 1/11, 3/13} (shared v'=5)", [(1, 2), (1, 10), (3, 10)], True, False),
        ("Incompat {1/2, 1/3}", [(1, 1), (1, 2)], False, False),
        ("Incompat {1/3, 2/3, 1/6}", [(1, 2), (2, 1), (1, 5)], False, False),
    ]
    checked_menus = 0
    for label, uvs, exp_compat, exp_eq in menu_cases:
        params = [_ora_crt_params(u, v) for u, v in uvs]
        if any(rv == 0 for _, rv, _ in params):
            continue
        checked_menus += 1
        k_m = len(uvs)
        L = math.lcm(*(p[0] for p in params))
        V = math.lcm(*(v for _, v in uvs))
        is_compat = math.gcd(L, V) == 1
        assert is_compat == exp_compat, f"{label}: compat mismatch"

        # Brute-force full-period check on [2, lcm(L,V)+1] against original 3-digit termination conditions
        period = math.lcm(L, V)
        adm = 0
        for b in range(2, period + 2):
            B = b * b
            B2 = B * B
            ok = True
            for u, v in uvs:
                if B % (u + v) != 0:
                    ok = False
                    break
                h_uv = (B // (u + v)) * u
                if B2 % h_uv != 0 or (B2 + h_uv) % (B - h_uv) != 0:
                    ok = False
                    break
            if ok:
                adm += 1
        d_joint = Fraction(adm, period)
        if not is_compat:
            assert adm == 0 and d_joint == 0
            continue

        prod_d = Fraction(1)
        for _, _, d_i in params:
            prod_d *= d_i
        ratio = d_joint / prod_d
        assert ratio >= 2 ** (k_m - 1)
        # Check exact Case 1 / Case 2 equality iff
        all_v_odd = all(v % 2 == 1 for _, v in uvs)
        all_v_2odd = all(v % 4 == 2 for _, v in uvs)
        assert all_v_odd or all_v_2odd
        if all_v_odd:
            eq_alg = all(
                math.gcd(params[i][0] // 2, params[j][0] // 2) == 1
                and math.gcd(uvs[i][1], uvs[j][1]) == 1
                for i in range(k_m)
                for j in range(i + 1, k_m)
            )
        else:
            eq_alg = all(
                math.gcd(params[i][0], params[j][0]) == 1
                and math.gcd(uvs[i][1] // 2, uvs[j][1] // 2) == 1
                for i in range(k_m)
                for j in range(i + 1, k_m)
            )
        assert (ratio == 2 ** (k_m - 1)) == eq_alg == exp_eq, (
            f"{label}: ratio={ratio}, eq_alg={eq_alg}, exp_eq={exp_eq}"
        )

    print(
        "  [PASS] Independent pure-Python oracle (0 ceexp.laurent calls): "
        "t -> -t duality (exp, 22-branch generic, -ln(1-t)/ln(1+t), +/- odd tails, "
        "even-tail s=2 survival, mixed even-power perturbation), "
        "t -> it duality (sinh/sin, artanh/arctan, mod-3 flip & sym, f_h, "
        "even-tail s_u=2,4 & odd-tail s_u=3), "
        f"and {checked_menus} k-menu Case 1/2 equality & incompatibility tests. 0 errors."
    )


# =============================================================================
# Auto-generate paper3/tables_generated.tex (100% deterministic math tables)
# and optionally paper3/benchmarks_generated.tex (--write-benchmarks)
# =============================================================================


def _fmt_frac(f: Fraction) -> str:
    if f.denominator == 1:
        return str(f.numerator)
    return rf"\tfrac{{{f.numerator}}}{{{f.denominator}}}"


def _fmt_linear_q3(poly: tuple[Fraction, ...]) -> str:
    c0, c1 = poly[0], poly[1]
    slope = _fmt_frac(c1)
    const = _fmt_frac(c0)
    return rf"{slope}\,b + {const}"


def write_tables_tex(
    t1_data: dict[str, object],
    t35_data: dict[str, object],
) -> Path:
    out_path = Path(__file__).resolve().parent / "tables_generated.tex"
    lines: list[str] = [
        "% Auto-generated by paper3/verify_paper3.py -- DO NOT EDIT BY HAND.",
        "",
    ]

    # Table 1: Luroth trap vs generic & Pierce collapse for x_m = sqrt(m^2-1) - (m-1)
    lines.append(r"\newcommand{\TableLurothTraps}{%")
    lines.append(r"\begin{table}[htbp]")
    lines.append(r"\centering")
    lines.append(
        r"\caption{Exact L\"uroth and Pierce prefixes for $x_m = \sqrt{m^2-1}-(m-1)$ "
        r"(auto-generated by \texttt{verify\_paper3.py}).}"
    )
    lines.append(r"\label{tab:luroth-traps}")
    lines.append(r"\small")
    lines.append(r"\begin{tabular}{@{}rrrcll@{}}")
    lines.append(r"\toprule")
    lines.append(
        r"$m$ & $r$ & $L$ & $2^r{+}1$? & Exact L\"uroth prefix / trap & Exact Pierce prefix \\"
    )
    lines.append(r"\midrule")
    for row in t1_data["rows"]:  # type: ignore[union-attr]
        m = row["m"]
        r = row["r"]
        L = row["L"]
        p_str = "[" + ", ".join(str(x) for x in row["p_head"]) + r", \dots]"
        if row["is_trap"]:
            l_str = "[" + ", ".join(str(x) for x in row["l_head"]) + r", \dots]"
            flag = r"\textbf{Yes}"
        else:
            l_str = (
                "["
                + ", ".join(str(x) for x in row["l_head"])
                + rf", \dots]\ (\max\le {row['l_max80']})"
            )
            flag = "No"
        lines.append(f"${m}$ & ${r}$ & ${L}$ & {flag} & ${l_str}$ & ${p_str}$ \\\\")
    lines.append(
        rf"\multicolumn{{6}}{{@{{}}l@{{}}}}{{\footnotesize "
        rf"All other $25$ non-$(2^r{{+}}1)$ values in $2\le m\le 35$ remain generic "
        rf"through $80$ steps (global max digit ${t1_data['generic_max']}$ at "
        rf"$m={t1_data['generic_argmax']}$).}} \\"
    )
    lines.append(r"\bottomrule")
    lines.append(r"\end{tabular}")
    lines.append(r"\end{table}")
    lines.append(r"}")
    lines.append("")

    # Table 3: Formal Laurent duality & obstruction summary
    lines.append(r"\newcommand{\TableLaurentDuality}{%")
    lines.append(r"\begin{table}[htbp]")
    lines.append(r"\centering")
    lines.append(
        r"\caption{Verified formal Laurent duality regimes and obstruction families "
        r"(auto-generated by \texttt{verify\_paper3.py}).}"
    )
    lines.append(r"\label{tab:laurent-duality}")
    lines.append(r"\footnotesize")
    lines.append(r"\setlength{\tabcolsep}{4pt}")
    lines.append(r"\begin{tabular}{@{}l>{\raggedright\arraybackslash}p{5.5cm}>{\raggedright\arraybackslash}p{4.7cm}@{}}")
    lines.append(r"\toprule")
    lines.append(r"Series pair (Engel vs.\ Pierce) & Leading terms $q_1, q_2, q_3, q_4$ & Duality / obstruction status \\")
    lines.append(r"\midrule")
    lines.append(
        r"$e^t - 1$ vs.\ $1 - e^{-t}$ & $b,\; 2b,\; 3b,\; 4b$ & "
        r"Exact $t\mapsto -t$ duality $\forall k\ge 1$ \\"
    )
    lines.append(
        r"Generic ($u_1=\tfrac{2}{3}, u_2=\tfrac{1}{5},\dots$) & $22$ congruence branches ($k=2$) & "
        r"$q_k^{(P)}(b)=-q_k^{(E)}(-b)$ ($r\leftrightarrow -r$) \\"
    )
    lines.append(
        r"$-\ln(1-t)$ vs.\ $\ln(1+t)$ & "
        r"E: $b, 2b{-}1, 6b{-}5, 6b{-}2$; P: $b, 2b{+}1, 6b{+}6, 10b^2{+}\cdots$ & "
        r"Odd-tail ($s=1$) break at $k=3$ \\"
    )
    lines.append(
        r"$\sinh(t)$ vs.\ $\sin(t)$ & $b,\; 6b^2,\; 20b^2,\; 42b^2$ & "
        r"$t\mapsto it$ duality $\forall k\ge 1$ (no boundary hits) \\"
    )
    lines.append(
        r"$t{+}\tfrac{3t^3}{1+t^2+3t^4}$ vs.\ $t{-}\tfrac{3t^3}{1-t^2+3t^4}$ & "
        r"E ($2{\bmod}3$): $\tfrac{b^2+4}{3}$; P ($1{\bmod}3$): $\tfrac{b^2-1}{3}$ & "
        r"Mod-$3$ branch flip ($b^2\not\equiv -b^2$), $k{=}2$ break \\"
    )
    lines.append(
        r"$t + \tfrac{t^3}{1+ht^4}$ vs.\ $t - \tfrac{t^3}{1+ht^4}$ & "
        r"E: $b, b^2{+}1, O(b^4)$; P: $b, b^2, \lfloor b^4/h\rfloor{+}1$ & "
        r"Odd $s_u{=}1$ break $k{=}2$ ($2{,}686{,}500$ pairs; $7{,}282$ E, $5{,}240$ P, $412$ sim.) \\"
    )
    lines.append(
        r"$t + \tfrac{t^3}{1+t^6}$ vs.\ $t - \tfrac{t^3}{1-t^6}$ & "
        r"E: $b, b^2{+}1, b^2{+}1, O(b^2)$; P: $b, b^2{-}1, b^2, b^4{+}b^2{+}1$ & "
        r"Even $s_u=2$ survives $k=2$; breaks $k=3$ \\"
    )
    lines.append(r"\bottomrule")
    lines.append(r"\end{tabular}")
    lines.append(r"\end{table}")
    lines.append(r"}")
    lines.append("")

    # Table 4: Exact congruence-class formulas for Engel(sin(1/b)) and Engel(arctan(1/b))
    lines.append(r"\newcommand{\TableEngelCongruence}{%")
    lines.append(r"\begin{table}[htbp]")
    lines.append(r"\centering")
    lines.append(
        r"\caption{Exact formal third Engel digit $q_3^{(E)}(b)$ across all congruence classes "
        r"after the universal repetition $[b{+}1, b{+}1]$ "
        r"(auto-generated by \texttt{verify\_paper3.py}).}"
    )
    lines.append(r"\label{tab:engel-congruence}")
    lines.append(r"\small")
    lines.append(r"\begin{tabular}{@{}llll@{}}")
    lines.append(r"\toprule")
    lines.append(r"Function ($c_3$) & Congruence class & Exact $q_3^{(E)}(b)$ & Unified floor formula \\")
    lines.append(r"\midrule")
    sin_tree = t35_data["sin_tree"]
    for idx, br in enumerate(sin_tree):  # type: ignore[arg-type]
        fn_col = r"$\sin(1/b)$ ($c_3=\tfrac{1}{6}$)" if idx == 0 else ""
        uni_col = r"$\lfloor (6b+7)/5 \rfloor$" if idx == 0 else ""
        q3_tex = _fmt_linear_q3(br.polynomials[2])
        lines.append(
            f"{fn_col} & $b \\equiv {br.residue} \\pmod{{{br.modulus}}}$ & "
            f"${q3_tex}$ & {uni_col} \\\\"
        )
    lines.append(r"\midrule")
    atan_tree = t35_data["atan_tree"]
    for idx, br in enumerate(atan_tree):  # type: ignore[arg-type]
        fn_col = r"$\arctan(1/b), \tanh(1/b)$ ($c_3=\tfrac{1}{3}$)" if idx == 0 else ""
        uni_col = r"$\lfloor (3b+5)/2 \rfloor$" if idx == 0 else ""
        q3_tex = _fmt_linear_q3(br.polynomials[2])
        lines.append(
            f"{fn_col} & $b \\equiv {br.residue} \\pmod{{{br.modulus}}}$ & "
            f"${q3_tex}$ & {uni_col} \\\\"
        )
    lines.append(r"\bottomrule")
    lines.append(r"\end{tabular}")
    lines.append(r"\end{table}")
    lines.append(r"}")

    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_path


def write_benchmarks_tex(
    bench_data: dict[str, object],
    t35_data: dict[str, object],
) -> Path:
    out_path = Path(__file__).resolve().parent / "benchmarks_generated.tex"
    lines: list[str] = [
        "% Auto-generated by paper3/verify_paper3.py --write-benchmarks -- DO NOT EDIT BY HAND.",
        "",
        r"\newcommand{\TableTrapBenchmark}{%",
        r"\begin{table}[htbp]",
        r"\centering",
        (
            r"\caption{Trap-digit generation benchmark starting from $y(5)$: exact quadratic "
            r"L\"uroth iteration versus the exact recurrence $u_{k+1}=2u_k^2-1$ "
            r"(auto-generated by \texttt{verify\_paper3.py --write-benchmarks}).}"
        ),
        r"\label{tab:trap-benchmark}",
        r"\small",
        r"\begin{tabular}{@{}rrrrrrrr@{}}",
        r"\toprule",
        (
            r"Cycles $K$ & Digits & Max bits & Direct (ms) & Direct (KB) & "
            r"Recurrence (ms) & Recurrence (KB) & Speedup \\"
        ),
        r"\midrule",
    ]
    for row in bench_data["rows"]:  # type: ignore[union-attr]
        bits_tex = f"{row['max_bits']:,}".replace(",", "{,}")
        lines.append(
            f"${row['cycles']}$ & ${row['steps']}$ & ${bits_tex}$ & "
            f"${row['t_dir_ms']:.3f}$ & ${row['mem_dir_kb']:.1f}$ & "
            f"${row['t_rec_ms']:.3f}$ & ${row['mem_rec_kb']:.1f}$ & "
            f"${row['speedup']:.1f}\\times$ \\\\"
        )
    lines.extend(
        [
            r"\bottomrule",
            r"\end{tabular}",
            r"\end{table}",
            r"}",
            "",
            rf"\newcommand{{\BenchBitwiseUs}}{{{bench_data['t_bit_us']:.2f}}}",
            rf"\newcommand{{\BenchDirectSimUs}}{{{bench_data['t_sim_us']:.1f}}}",
            rf"\newcommand{{\BenchDetectSpeedup}}{{{bench_data['t_sim_us'] / bench_data['t_bit_us']:.0f}}}",
        ]
    )
    for row in t35_data["k_menu_bench"]:  # type: ignore[union-attr]
        k_word = {2: "Two", 3: "Three", 4: "Four"}[int(row["k"])]
        lines.append(rf"\newcommand{{\BenchMenuK{k_word}Speedup}}{{{row['speedup']:.0f}}}")
        lines.append(rf"\newcommand{{\BenchMenuK{k_word}CrtMs}}{{{row['t_crt_ms']:.3f}}}")
        lines.append(rf"\newcommand{{\BenchMenuK{k_word}EnumMs}}{{{row['t_enum_ms']:.1f}}}")

    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_path


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="Verify Paper 3 theorems and generate deterministic LaTeX tables.")
    parser.add_argument(
        "--write-benchmarks",
        action="store_true",
        help="Also overwrite paper3/benchmarks_generated.tex with timing/memory benchmark measurements.",
    )
    args = parser.parse_args(argv)

    t1_data = verify_theorem_1()
    verify_chebyshev_and_classification()
    bench_data = run_trap_benchmark()
    verify_theorem_2()
    t35_data = verify_theorems_3_to_5()
    verify_independent_duality_and_menu_oracle()

    tex_path = write_tables_tex(t1_data, t35_data)
    print(f"\nGenerated deterministic LaTeX tables: {tex_path}")
    if args.write_benchmarks:
        bench_path = write_benchmarks_tex(bench_data, t35_data)
        print(f"Updated LaTeX benchmarks: {bench_path}")
    else:
        print("Benchmarks kept on stdout only (pass --write-benchmarks to update benchmarks_generated.tex).")
    print("ALL PAPER 3 VERIFICATIONS PASSED WITH 0 ERRORS.")


if __name__ == "__main__":
    main()
