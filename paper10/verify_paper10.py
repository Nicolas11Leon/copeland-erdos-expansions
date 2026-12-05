#!/usr/bin/env python3
"""
verify_paper10.py
Self-contained verification script for Paper 10:
  "Order-Space Geometry of Fractional and Arithmetic Derivatives:
   Euler Reflection Bounces, Spectral Crossovers, SVD Rank,
   and Lagarias-Nicolian Bridges"

Uses ONLY Python 3 standard library plus `numpy` and `math`
(zero dependencies on `experimentos/`, `scipy`, or `mpmath`).
Separates EXACT THEOREM VERIFICATIONS from EMPIRICAL FINDINGS [emp].
"""
from __future__ import annotations

from fractions import Fraction
import math
import random
import time

import numpy as np


# ---------------------------------------------------------------------------
# Pure stdlib / numpy mathematical primitives
# ---------------------------------------------------------------------------


def sieve_primes(limit: int) -> list[int]:
    """Return sorted list of all primes <= limit."""
    if limit < 2:
        return []
    is_prime = bytearray(b"\x01") * (limit + 1)
    is_prime[0] = is_prime[1] = 0
    for i in range(2, math.isqrt(limit) + 1):
        if is_prime[i]:
            is_prime[i * i : limit + 1 : i] = b"\x00" * (
                (limit - i * i) // i + 1
            )
    return [i for i, flag in enumerate(is_prime) if flag]


def rl_monomial(deg: int, x: float, alpha: float) -> float:
    """Exact Riemann-Liouville derivative D_RL^alpha(x^deg) at x > 0."""
    arg = deg + 1.0 - alpha
    if arg <= 0.0 and abs(arg - round(arg)) < 1e-12:
        return 0.0
    if arg < 0.0:
        # Euler reflection: 1 / Gamma(arg) = sin(pi*arg) * Gamma(1 - arg) / pi
        sin_val = math.sin(math.pi * arg)
        abs_gamma_arg = math.pi / (
            math.exp(math.lgamma(1.0 - arg)) * abs(sin_val)
        )
        sign = 1.0 if sin_val > 0.0 else -1.0
        log_val = (
            math.lgamma(deg + 1.0)
            - math.log(abs_gamma_arg)
            + (deg - alpha) * math.log(x)
        )
        return sign * math.exp(min(log_val, 300.0))
    return math.exp(
        math.lgamma(deg + 1.0)
        - math.lgamma(arg)
        + (deg - alpha) * math.log(x)
    )


def caputo_poly_const(deg: int, c: float, x: float, alpha: float) -> float:
    """Exact Caputo derivative ^C D^alpha(x^deg + c) at x > 0."""
    if alpha == 0.0:
        return (x**deg) + c
    if alpha <= float(deg):
        return rl_monomial(deg, x, alpha)
    return 0.0


def hadamard_poly_const(deg: int, c: float, x: float, alpha: float) -> float:
    """Exact Hadamard derivative (x d/dx)^alpha(x^deg + c) at x > 0."""
    if alpha == 0.0:
        return (x**deg) + c
    return (float(deg) ** alpha) * (x**deg)


def gl_rl_at_point(
    fn_vals: np.ndarray, x: float, alpha: float
) -> float:
    """Grunwald-Letnikov numerical approximation to D_RL^alpha on [0, x]."""
    n_gl = len(fn_vals) - 1
    h = x / n_gl
    w = np.empty(n_gl + 1, dtype=np.float64)
    w[0] = 1.0
    for j in range(1, n_gl + 1):
        w[j] = w[j - 1] * (j - 1.0 - alpha) / j
    return float(np.dot(w, fn_vals[::-1])) / (h**alpha)


def frac_diff_gl_series(
    xs: np.ndarray, alpha: float, trunc: int = 120
) -> np.ndarray:
    """Truncated Grunwald-Letnikov fractional difference Delta^alpha X."""
    w = np.empty(trunc + 1, dtype=np.float64)
    w[0] = 1.0
    for j in range(1, trunc + 1):
        w[j] = w[j - 1] * (j - 1.0 - alpha) / j
    return np.convolve(xs, w, mode="valid")


def white_noise_factor(alpha: float) -> float:
    """Exact Gauss 2F1(-alpha, -alpha; 1; 1) = Gamma(2a+1) / Gamma(a+1)^2."""
    return math.gamma(2.0 * alpha + 1.0) / (math.gamma(alpha + 1.0) ** 2)


def model_a_sqrt_carries(limit_n: int) -> np.ndarray:
    """Exact interval-certified Model A carries for sqrt(1), ..., sqrt(limit_n)."""
    prec = 128
    shift = 1 << prec
    r_lo = 0
    r_hi = 0
    carries = np.empty(limit_n, dtype=np.float64)
    for idx, n in enumerate(range(1, limit_n + 1)):
        fl = math.isqrt(n)
        if fl * fl == n:
            f_lo = f_hi = 0
        else:
            sq = math.isqrt(n << (2 * prec))
            f_lo = sq - (fl << prec)
            f_hi = f_lo + 1
        s_lo = r_lo + f_lo
        s_hi = r_hi + f_hi
        c_lo = 1 if s_lo >= shift else 0
        c_hi = 1 if s_hi >= shift else 0
        if c_lo != c_hi:
            raise RuntimeError(f"Ambiguous Model A carry at n={n}")
        r_lo = s_lo - (shift if c_lo else 0)
        r_hi = s_hi - (shift if c_lo else 0)
        carries[idx] = float(c_lo)
    return carries


def lagarias_sieve(max_n: int) -> tuple[list[int], list[int], list[int]]:
    """Compute smallest prime factor, Omega(n), and Lagarias n' for 0..max_n."""
    spf = list(range(max_n + 1))
    for i in range(2, math.isqrt(max_n) + 1):
        if spf[i] == i:
            for j in range(i * i, max_n + 1, i):
                if spf[j] == j:
                    spf[j] = i
    omega = [0] * (max_n + 1)
    d_lag = [0] * (max_n + 1)
    for n in range(2, max_n + 1):
        p = spf[n]
        if p == n:
            omega[n] = 1
            d_lag[n] = 1
        else:
            m = n // p
            omega[n] = omega[m] + 1
            d_lag[n] = m + p * d_lag[m]
    return spf, omega, d_lag


def avg_ranks(x: np.ndarray) -> np.ndarray:
    """Compute average fractional ranks (1-based) matching Spearman tie handling."""
    n = len(x)
    order = np.argsort(x, kind="mergesort")
    sx = x[order]
    ranks = np.empty(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i + 1
        while j < n and sx[j] == sx[i]:
            j += 1
        avg_r = 0.5 * (i + j - 1) + 1.0
        ranks[order[i:j]] = avg_r
        i = j
    return ranks


def pearson_corr(x: np.ndarray, y: np.ndarray) -> float:
    """Exact Pearson correlation coefficient."""
    xc = x - np.mean(x)
    yc = y - np.mean(y)
    denom = math.sqrt(float(np.dot(xc, xc) * np.dot(yc, yc)))
    return float(np.dot(xc, yc) / denom)


def spearman_corr(x: np.ndarray, y: np.ndarray) -> float:
    """Exact Spearman rank correlation coefficient with average-tie ranks."""
    return pearson_corr(avg_ranks(x), avg_ranks(y))


def mutual_information_bits(
    x: np.ndarray, y: np.ndarray, n_bins: int = 16
) -> tuple[float, float, float]:
    """Quantile-binned mutual information MI(X; Y) in bits plus shuffled baseline."""
    n = len(x)
    if n < 30 or np.std(x) < 1e-15 or np.std(y) < 1e-15:
        return 0.0, 0.0, 0.0

    def _bin(arr: np.ndarray) -> np.ndarray:
        qs = np.linspace(0.0, 1.0, n_bins + 1)
        edges = np.unique(np.quantile(arr, qs))
        if len(edges) <= 2:
            edges = np.linspace(arr.min(), arr.max() + 1e-12, n_bins + 1)
        return np.searchsorted(edges[1:-1], arr, side="right")

    bx = _bin(x)
    by = _bin(y)
    kx = int(bx.max()) + 1
    ky = int(by.max()) + 1

    def _mi_from_bins(ax: np.ndarray, ay: np.ndarray) -> float:
        joint = (
            np.bincount(ax * ky + ay, minlength=kx * ky)
            .reshape(kx, ky)
            .astype(np.float64)
        )
        pxy = joint / n
        px = pxy.sum(axis=1, keepdims=True)
        py = pxy.sum(axis=0, keepdims=True)
        mask = pxy > 0
        return float(
            np.sum(pxy[mask] * np.log2(pxy[mask] / (px @ py)[mask]))
        )

    mi = _mi_from_bins(bx, by)
    rng = np.random.default_rng(123)
    mi_shuf = _mi_from_bins(bx, rng.permutation(by))
    return mi, mi_shuf, max(0.0, mi - mi_shuf)


# ---------------------------------------------------------------------------
# Section 2 verification: Theorem 1, Proposition 2, Proposition 3
# ---------------------------------------------------------------------------


def verify_section2() -> None:
    print("\n" + "=" * 72)
    print("SECTION 2: Order-Space Curves, Euler Reflection, q-Jackson, Phase Orbits")
    print("=" * 72)

    # --- Theorem 1: Exact Euler reflection bounce formula vs rl_monomial ---
    max_rel_err = 0.0
    for d in range(0, 5):
        for x in (1.5, 2.0, 3.0):
            # Integer vanishing for alpha > d
            for n in range(d + 1, d + 9):
                val = rl_monomial(d, x, float(n))
                assert val == 0.0, f"Expected 0 at integer n={n} > d={d}"
                assert caputo_poly_const(d, 2.0, x, float(n)) == 0.0
            # Half-integer bounce formula: (-1)^k * d! * Gamma(k + 1/2) / pi * x^(-k - 1/2)
            for k in range(0, 13):
                alpha = d + k + 0.5
                pred = (
                    ((-1.0) ** k)
                    * math.factorial(d)
                    * math.gamma(k + 0.5)
                    / math.pi
                    * (x ** (-k - 0.5))
                )
                got = rl_monomial(d, x, alpha)
                rel = abs(got - pred) / max(1e-30, abs(pred))
                if rel > max_rel_err:
                    max_rel_err = rel
                assert rel < 1e-12, f"Bounce mismatch d={d}, k={k}: {got} vs {pred}"
                # Check Caputo extinction for alpha > d
                assert caputo_poly_const(d, 2.0, x, alpha) == 0.0
                # Check Hadamard positivity for d >= 1
                if d >= 1:
                    assert hadamard_poly_const(d, 2.0, x, alpha) > 0.0
    print(
        f"[THEOREM 1 PASS] Euler reflection bounce formula verified across d=0..4, k=0..12 "
        f"(max rel err = {max_rel_err:.2e}); Caputo extinction and Hadamard positivity verified."
    )

    # Table for f(x) = x^3 + 2 at x = 2
    n_gl = 2000
    xs_grid = np.linspace(0.0, 2.0, n_gl + 1)
    f_grid = xs_grid**3 + 2.0
    alphas_cmp = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.5]
    print("\n  Table (f(x) = x^3 + 2 at x = 2):")
    print(
        f"  {'alpha':>5s} | {'RL(x^3)':>11s} {'RL(+2)':>10s} {'RL_tot':>11s} | "
        f"{'Caputo':>10s} | {'Hadamard':>11s} | {'GL(N=2000)':>10s}"
    )
    expected_rl_tot = {
        0.0: 10.0,
        0.5: 11.0108069,
        1.0: 12.0,
        1.5: 12.5666818,
        2.0: 12.0,
        2.5: 9.7242181,
        3.0: 6.0,
        3.5: 2.2066495,
        4.5: -0.2711561,
    }
    for a in alphas_cmp:
        rx3 = rl_monomial(3, 2.0, a)
        rc2 = 2.0 * rl_monomial(0, 2.0, a)
        rtot = rx3 + rc2
        cap = caputo_poly_const(3, 2.0, 2.0, a)
        had = hadamard_poly_const(3, 2.0, 2.0, a)
        gl_s = (
            f"{gl_rl_at_point(f_grid, 2.0, a):10.6f}"
            if a in (0.5, 1.5, 2.5)
            else f"{'---':>10s}"
        )
        assert abs(rtot - expected_rl_tot[a]) < 1e-6
        print(
            f"  {a:5.1f} | {rx3:11.6f} {rc2:10.6f} {rtot:11.6f} | "
            f"{cap:10.6f} | {had:11.6f} | {gl_s}"
        )

    # Extended half-integer bounces of x^3 at x = 2 (alpha = 0.5 .. 12.5)
    bounces = [(k + 0.5, rl_monomial(3, 2.0, k + 0.5)) for k in range(13)]
    assert abs(bounces[0][1] - 10.212922) < 1e-5
    assert abs(bounces[4][1] - (-0.598413)) < 1e-5
    assert abs(bounces[12][1] - (-314.651200)) < 1e-3
    b_str = ", ".join(f"{a:.1f}:{v:.4f}" for a, v in bounces)
    print(f"  Extended x^3 bounces (x=2): {b_str}")

    # --- Proposition 2: Exact q-Integer Nicolian Bridge + exact Fraction Jackson D_q ---
    for b in (2, 3, 4, 5, 6, 7, 10):
        for n in range(2, 301):
            q_int_exact = (b**n - 1) // (b - 1)
            assert 1 + (b - 1) * q_int_exact == b**n
            assert (1 + (b - 1) * q_int_exact) % n == pow(b, n, n)
            if math.gcd(b - 1, n) == 1:
                assert (pow(b, n, n) == 1) == (q_int_exact % n == 0)

    def q_int_frac(n: int, q: Fraction) -> Fraction:
        return Fraction(n) if q == 1 else (q**n - 1) / (q - 1)

    def jackson_dq_frac(
        fn, q: Fraction, k: int, x: Fraction
    ) -> Fraction:
        if k == 0:
            return fn(x)
        return (
            jackson_dq_frac(fn, q, k - 1, q * x)
            - jackson_dq_frac(fn, q, k - 1, x)
        ) / ((q - 1) * x)

    x_frac = Fraction(2)
    q_cases = [
        ("0.5", Fraction(1, 2)),
        ("1.0001", Fraction(10001, 10000)),
        ("1.001", Fraction(1001, 1000)),
        ("1.01", Fraction(101, 100)),
        ("1.5", Fraction(3, 2)),
        ("2.0", Fraction(2)),
    ]
    print("\n  Exact Fraction Jackson q-derivatives D_q^k(x^3 + 2) at x = 2:")
    for q_lbl, q_val in q_cases:
        d1 = jackson_dq_frac(lambda t: t**3 + 2, q_val, 1, x_frac)
        d2 = jackson_dq_frac(lambda t: t**3 + 2, q_val, 2, x_frac)
        d3 = jackson_dq_frac(lambda t: t**3 + 2, q_val, 3, x_frac)
        d4 = jackson_dq_frac(lambda t: t**3 + 2, q_val, 4, x_frac)
        assert d1 == q_int_frac(3, q_val) * (x_frac**2)
        assert d2 == q_int_frac(3, q_val) * q_int_frac(2, q_val) * x_frac
        assert d3 == q_int_frac(3, q_val) * q_int_frac(2, q_val)
        assert d4 == 0
        print(
            f"    q={q_lbl:>6s}: D_q^1={float(d1):10.6f}, D_q^2={float(d2):10.6f}, "
            f"D_q^3={float(d3):10.6f}, D_q^4=0 (exact)"
        )
    print(
        "[PROPOSITION 2 PASS] Exact q-integer Nicolian identity 1+(b-1)[n]_b = b^n "
        "verified for b in {2,3,4,5,6,7,10}, n=2..300; exact Fraction Jackson D_q verified."
    )

    # --- Proposition 3: Phase-orbit geometry of sin(x) and e^{e x} fixed point ---
    step = 0.02
    n_pts = round(4.0 / step) + 1
    alphas = [i * step for i in range(n_pts)]
    sin_y = [math.sin(1.0 + 0.5 * math.pi * a) for a in alphas]
    sin_next = [math.cos(1.0 + 0.5 * math.pi * a) for a in alphas]

    area_signed = sum(
        0.5 * (sin_y[i] + sin_y[i + 1]) * step for i in range(n_pts - 1)
    )
    area_abs = sum(
        0.5 * (abs(sin_y[i]) + abs(sin_y[i + 1])) * step
        for i in range(n_pts - 1)
    )
    graph_len = sum(
        math.hypot(step, sin_y[i + 1] - sin_y[i]) for i in range(n_pts - 1)
    )
    vec_circle_len = sum(
        math.hypot(sin_y[i + 1] - sin_y[i], sin_next[i + 1] - sin_next[i])
        for i in range(n_pts - 1)
    )
    area_green = abs(
        0.5
        * sum(
            sin_y[i] * sin_next[i + 1] - sin_next[i] * sin_y[i + 1]
            for i in range(n_pts - 1)
        )
    )
    assert abs(area_signed) < 1e-12
    assert abs(area_abs - 2.546446) < 1e-5
    assert abs(graph_len - 5.854659) < 1e-5
    assert abs(vec_circle_len - 6.282927) < 1e-5
    assert abs(area_green - 3.141076) < 1e-5

    # Exact e^{c x} fixed-point check at c = e
    for m in range(1, 6):
        assert abs((math.log(math.e) ** m) * (math.e**1.0) - math.e) < 1e-12

    # Empirical [emp] x^3 geometry on [0, 4] at x = 2
    x3_y = [rl_monomial(3, 2.0, a) for a in alphas]
    x3_dy = [
        (
            rl_monomial(3, 2.0, min(4.0, a + 1e-4))
            - rl_monomial(3, 2.0, max(0.0, a - 1e-4))
        )
        / 2e-4
        for a in alphas
    ]
    x3_area = sum(
        0.5 * (x3_y[i] + x3_y[i + 1]) * step for i in range(n_pts - 1)
    )
    x3_glen = sum(
        math.hypot(step, x3_y[i + 1] - x3_y[i]) for i in range(n_pts - 1)
    )
    x3_plen = sum(
        math.hypot(x3_y[i + 1] - x3_y[i], x3_dy[i + 1] - x3_dy[i])
        for i in range(n_pts - 1)
    )
    assert abs(x3_area - 34.63004) < 1e-4
    assert abs(x3_glen - 18.21307) < 1e-4
    assert abs(x3_plen - 30.37878) < 1e-4
    print(
        f"[PROPOSITION 3 PASS] sin(1) orbit: L_circle={vec_circle_len:.6f} (2pi={2*math.pi:.6f}), "
        f"Area_Green={area_green:.6f} (pi={math.pi:.6f}), graph_len={graph_len:.6f}, "
        f"abs_area={area_abs:.6f}; x^3 [0,4] area={x3_area:.5f}, graph_len={x3_glen:.5f}, "
        f"phase_len={x3_plen:.5f}."
    )


# ---------------------------------------------------------------------------
# Section 3 verification: Theorem 4, Hessian curvature, Arithmetic 2D & SVD
# ---------------------------------------------------------------------------


def verify_section3() -> None:
    print("\n" + "=" * 72)
    print("SECTION 3: Partial-Order Surfaces M(alpha,beta), SVD Rank & Hessian")
    print("=" * 72)

    grid_ab = [0.25 * k for k in range(21)]
    x0, y0 = 1.5, 1.5
    m_mono = np.zeros((21, 21), dtype=np.float64)
    m_mix = np.zeros((21, 21), dtype=np.float64)
    for i, a in enumerate(grid_ab):
        dx_x2 = rl_monomial(2, x0, a)
        dx_sin = math.sin(x0 + 0.5 * math.pi * a)
        for j, b in enumerate(grid_ab):
            dy_y3 = rl_monomial(3, y0, b)
            dy_cos = math.cos(y0 + 0.5 * math.pi * b)
            m_mono[i, j] = dx_x2 * dy_y3
            m_mix[i, j] = dx_x2 * dy_y3 + 4.0 * dx_sin * dy_cos

    sv_mono = np.linalg.svd(m_mono, compute_uv=False)
    sv_mix = np.linalg.svd(m_mix, compute_uv=False)
    assert abs(sv_mono[0] - 213.514480) < 1e-5
    assert sv_mono[1] < 1e-12
    assert abs(sv_mix[0] - 213.627716) < 1e-5
    assert abs(sv_mix[1] - 41.864693) < 1e-5
    assert sv_mix[2] < 1e-12

    # Additional general separable rank-r test (r = 3)
    m_r3 = np.zeros((21, 21), dtype=np.float64)
    for i, a in enumerate(grid_ab):
        for j, b in enumerate(grid_ab):
            m_r3[i, j] = (
                rl_monomial(2, x0, a) * rl_monomial(3, y0, b)
                + 4.0 * math.sin(x0 + 0.5 * math.pi * a) * math.cos(y0 + 0.5 * math.pi * b)
                + (2.0**a) * (3.0**b) * math.exp(2.0 * x0 + 3.0 * y0)
            )
    sv_r3 = np.linalg.svd(m_r3, compute_uv=False)
    assert sv_r3[2] > 1.0 and sv_r3[3] < 1e-8

    # Hessian curvature of M_mix on 19x19 interior points (361 points)
    h = 0.25
    d_aa = (m_mix[2:, 1:-1] - 2.0 * m_mix[1:-1, 1:-1] + m_mix[:-2, 1:-1]) / (
        h * h
    )
    d_bb = (m_mix[1:-1, 2:] - 2.0 * m_mix[1:-1, 1:-1] + m_mix[1:-1, :-2]) / (
        h * h
    )
    d_ab = (
        m_mix[2:, 2:] - m_mix[2:, :-2] - m_mix[:-2, 2:] + m_mix[:-2, :-2]
    ) / (4.0 * h * h)
    det_h = d_aa * d_bb - d_ab * d_ab
    n_saddle = int(np.sum(det_h < 0))
    n_elliptic = int(np.sum(det_h > 0))
    assert n_saddle == 200 and n_elliptic == 161 and det_h.size == 361
    frac_saddle = n_saddle / det_h.size
    frac_elliptic = n_elliptic / det_h.size

    print(
        f"[THEOREM 4 PASS] M_mono SVD=[{sv_mono[0]:.6f}, {sv_mono[1]:.2e}] (rank 1); "
        f"M_mix SVD=[{sv_mix[0]:.6f}, {sv_mix[1]:.6f}, {sv_mix[2]:.2e}] (rank 2); "
        f"r=3 test sv4={sv_r3[3]:.2e}."
    )
    print(
        f"  [EMP] M_mix Hessian (19x19=361 interior pts): saddle={n_saddle}/361 ({frac_saddle:.5f}), "
        f"elliptic={n_elliptic}/361 ({frac_elliptic:.5f})."
    )

    # 2D Partial Nicolian P_{2,4} vs P_{2,3} on primes 5 <= p <= 3000
    ps_3k = [p for p in sieve_primes(3000) if p >= 5]
    assert len(ps_3k) == 428
    ab_nic = [0.1 * k for k in range(11)]

    def eval_p2d(b1: int, b2: int) -> np.ndarray:
        mat = np.zeros((11, 11), dtype=np.float64)
        for i, a in enumerate(ab_nic):
            for j, b in enumerate(ab_nic):
                c1 = 0
                for p in ps_3k:
                    e1 = int((p - 1) * a + 1e-12)
                    e2 = int((p - 1) * b + 1e-12)
                    if (pow(b1, e1, p) * pow(b2, e2, p)) % p == 1:
                        c1 += 1
                mat[i, j] = c1 / len(ps_3k)
        return mat

    p_24 = eval_p2d(2, 4)
    p_23 = eval_p2d(2, 3)
    # Exact periodicity proof check: P_24[:, j+5] == P_24[:, j] for j=0..5
    for j in range(6):
        assert np.array_equal(p_24[:, j], p_24[:, j + 5])
    sv_p24 = np.linalg.svd(p_24, compute_uv=False)
    sv_p23 = np.linalg.svd(p_23, compute_uv=False)
    assert sv_p24[5] < 1e-14
    assert abs(sv_p24[0] - 2.60328) < 1e-4
    assert abs(sv_p23[5] - 0.01848) < 1e-4

    # Multi-base x Multi-order matrix A[b, alpha] (6 x 30)
    bases = [2, 3, 5, 6, 7, 10]
    alphas_pow = [round(0.1 * k, 1) for k in range(1, 31)]
    ints_1k = list(range(3, 1003))
    a_mat = np.zeros((len(bases), len(alphas_pow)), dtype=np.float64)
    for bi, b in enumerate(bases):
        for aj, a in enumerate(alphas_pow):
            a_mat[bi, aj] = sum(
                pow(b, int(n**a + 1e-12), n) / n for n in ints_1k
            ) / len(ints_1k)
    a_centered = a_mat - a_mat.mean(axis=1, keepdims=True)
    _, sv_a, _ = np.linalg.svd(a_centered, full_matrices=False)
    cum_e = np.cumsum(sv_a**2) / np.sum(sv_a**2)
    assert abs(sv_a[0] - 1.16379) < 1e-4
    assert abs(cum_e[0] - 0.84452) < 1e-4
    assert abs(cum_e[1] - 0.96363) < 1e-4
    assert abs(cum_e[2] - 0.99417) < 1e-4
    print(
        f"  [PROVED+EMP] P_24 rank<=5 exact periodicity verified (sv_6={sv_p24[5]:.2e}, sv[:6]={np.round(sv_p24[:6], 5).tolist()}) vs "
        f"P_23 (sv[:6]={np.round(sv_p23[:6], 5).tolist()}); "
        f"6x30 SVD sv={np.round(sv_a, 5).tolist()}, cum_energy={np.round(cum_e, 5).tolist()}."
    )


# ---------------------------------------------------------------------------
# Section 4 verification: R(alpha) curves vs Weyl-Riesz FFT
# ---------------------------------------------------------------------------


def verify_section4(lag_ratio_8k: np.ndarray) -> None:
    print("\n" + "=" * 72)
    print("SECTION 4: Continuous Spectral Curves R(alpha) vs Weyl-Riesz FFT")
    print("=" * 72)

    # Verify Gauss 2F1 white-noise identity numerically for alpha >= 0.5
    for a in (0.5, 1.0, 1.5, 2.0):
        # For large M, sum_{j=0}^M (w_j^(a))^2 converges to W(a) = Gamma(2a+1)/Gamma(a+1)^2
        m_sum = 2000
        w = 1.0
        s = 1.0
        for j in range(1, m_sum + 1):
            w *= (j - 1.0 - a) / j
            s += w * w
        exact_w = white_noise_factor(a)
        assert abs(s - exact_w) / exact_w < 5e-4, f"Gauss W({a}) check failed"

    # Build the 5 families from exp07 (N = 8,000, primes p_6 = 13 .. p_8005)
    ps_8k = sieve_primes(90_000)[5:8005]
    assert len(ps_8k) == 8000 and ps_8k[0] == 13
    rng = random.Random(42)
    azar = np.array([float(rng.getrandbits(1)) for _ in range(8000)])
    inv_n2 = np.array([pow(pow(2, -1, p), p, p) / p for p in ps_8k])
    inv_n3 = np.array([pow(pow(3, -1, p), p, p) / p for p in ps_8k])
    half_n2 = np.array([pow(2, p // 2, p) / p for p in ps_8k])
    model_a = model_a_sqrt_carries(8000)

    series_gl = {
        "Azar": azar,
        "Inv_N2": inv_n2,
        "Inv_N3": inv_n3,
        "Half_N2": half_n2,
        "ModelA_sqrt(n)": model_a,
        "Lagarias(n'/n)": lag_ratio_8k,
    }

    show_alphas = [-0.3, 0.0, 0.2, 0.5, 0.8, 1.0, 1.5, 2.0]
    print("  [EMP] Continuous R(alpha) curves (N=8,000, GL trunc=120):")
    print(
        f"  {'Series':16s} | " + " ".join(f"{a:+6.1f}" for a in show_alphas)
    )
    r_table: dict[str, dict[float, float]] = {}
    for name, arr in series_gl.items():
        v0 = float(np.var(arr))
        r_table[name] = {}
        for a in show_alphas:
            va = float(np.var(frac_diff_gl_series(arr, a, trunc=120)))
            r_table[name][a] = va / (white_noise_factor(a) * v0)
        vals_str = " ".join(f"{r_table[name][a]:6.4f}" for a in show_alphas)
        print(f"  {name:16s} | {vals_str}")

    # Assert exact benchmarks from exp07
    assert abs(r_table["Azar"][-0.3] - 0.9693) < 1e-4
    assert abs(r_table["Azar"][2.0] - 0.9831) < 1e-4
    assert abs(r_table["Inv_N2"][-0.3] - 0.2431) < 1e-4
    assert r_table["Inv_N2"][0.5] < 2e-5
    assert abs(r_table["Inv_N3"][2.0] - 1.2470) < 1e-4
    assert abs(r_table["Half_N2"][2.0] - 1.1606) < 1e-4

    # Exact Model A minimum & crossover from exp08
    v0_ma = float(np.var(model_a))

    def r_model_a(a: float) -> float:
        va = float(np.var(frac_diff_gl_series(model_a, a, trunc=120)))
        return va / (white_noise_factor(a) * v0_ma)

    r_03982 = r_model_a(0.3982)
    best_a, best_r = min(
        ((0.05 + 0.01 * k, r_model_a(0.05 + 0.01 * k)) for k in range(50)),
        key=lambda t: t[1],
    )
    lo, hi = 0.6, 1.0
    for _ in range(20):
        mid = 0.5 * (lo + hi)
        if r_model_a(mid) < 1.0:
            lo = mid
        else:
            hi = mid
    alpha_star = 0.5 * (lo + hi)
    assert abs(r_03982 - 0.922469) < 1e-6
    assert abs(best_a - 0.260) < 1e-6
    assert abs(best_r - 0.911753) < 1e-6
    assert abs(alpha_star - 0.844240) < 1e-6
    print(
        f"  [EMP] ModelA_sqrt(n) crossover: alpha_min={best_a:.3f} (R_min={best_r:.6f}), "
        f"R(0.3982)={r_03982:.6f}, alpha*={alpha_star:.6f}."
    )

    # Weyl-Riesz FFT analysis across all 6 series (matching exp13 part 4)
    print("\n  [EMP] Weyl-Riesz FFT multiplier vs GL R(alpha) (N=8,000):")
    print(
        f"  {'Series':16s} | {'beta_raw':>8s} {'beta_bin':>8s} {'R2_bin':>6s} "
        f"{'P_nyq':>7s} {'P_hi':>7s} | {'W(0.1)':>7s} {'W(0.5)':>7s} {'W(1.0)':>7s} "
        f"{'W(1.5)':>7s} {'W(2.0)':>7s} | {'W/R(2.0)':>10s}"
    )
    weyl_summary = {}
    for name, arr in series_gl.items():
        n = len(arr)
        xc = arr - np.mean(arr)
        v0 = float(np.var(xc))
        xf = np.fft.rfft(xc)
        omega = 2.0 * np.pi * np.fft.rfftfreq(n, d=1.0)
        om_nz = omega[1:]
        psd_nz = np.abs(xf[1:]) ** 2

        lx = np.log10(om_nz)
        ly = np.log10(np.maximum(psd_nz, 1e-30))
        slope_raw, _ = np.polyfit(lx, ly, 1)

        bin_edges = np.logspace(np.log10(om_nz[0]), np.log10(om_nz[-1]), 41)
        bx, by = [], []
        for i in range(40):
            mask = (
                (om_nz >= bin_edges[i]) & (om_nz < bin_edges[i + 1])
                if i < 39
                else (om_nz >= bin_edges[i]) & (om_nz <= bin_edges[i + 1])
            )
            if np.any(mask):
                bx.append(math.log10(float(np.mean(om_nz[mask]))))
                by.append(
                    math.log10(max(float(np.mean(psd_nz[mask])), 1e-30))
                )
        bx_arr, by_arr = np.array(bx), np.array(by)
        slope_bin, int_bin = np.polyfit(bx_arr, by_arr, 1)
        by_pred = slope_bin * bx_arr + int_bin
        ss_res = float(np.sum((by_arr - by_pred) ** 2))
        ss_tot = float(np.sum((by_arr - np.mean(by_arr)) ** 2))
        r2_bin = 1.0 - ss_res / ss_tot

        weights = np.full(len(omega), 2.0, dtype=np.float64)
        weights[0] = 0.0
        if n % 2 == 0:
            weights[-1] = 1.0
        w_sum = float(np.sum(weights))
        tot_pow = float(np.sum(weights * (np.abs(xf) ** 2)))
        nyq_frac = float((weights[-1] * (np.abs(xf[-1]) ** 2)) / tot_pow)
        hi_frac = float(
            np.sum(weights[omega >= 0.5 * np.pi] * (np.abs(xf[omega >= 0.5 * np.pi]) ** 2))
            / tot_pow
        )

        w_vals = {}
        for a in (0.1, 0.5, 1.0, 1.5, 2.0):
            y_w = np.fft.irfft(xf * (omega**a), n=n)
            wn_w = float(np.sum(weights * (omega ** (2.0 * a)))) / w_sum
            w_vals[a] = float(np.var(y_w)) / (wn_w * v0)

        ratio_2 = w_vals[2.0] / r_table[name][2.0]
        weyl_summary[name] = {
            "beta_raw": -float(slope_raw),
            "beta_bin": -float(slope_bin),
            "r2_bin": r2_bin,
            "nyq": nyq_frac,
            "hi": hi_frac,
            "w": w_vals,
        }
        print(
            f"  {name:16s} | {-slope_raw:8.5f} {-slope_bin:8.5f} {r2_bin:6.4f} "
            f"{nyq_frac:7.5f} {hi_frac:7.5f} | {w_vals[0.1]:7.5f} {w_vals[0.5]:7.5f} "
            f"{w_vals[1.0]:7.5f} {w_vals[1.5]:7.5f} {w_vals[2.0]:7.5f} | {ratio_2:10.4f}"
        )

    assert abs(weyl_summary["Inv_N2"]["beta_raw"] - 1.26521) < 1e-4
    assert abs(weyl_summary["Lagarias(n'/n)"]["nyq"] - 0.41935) < 1e-4
    assert abs(weyl_summary["Lagarias(n'/n)"]["hi"] - 0.85667) < 1e-4
    assert abs(weyl_summary["Lagarias(n'/n)"]["w"][2.0] - 2.51357) < 1e-4
    assert abs(weyl_summary["ModelA_sqrt(n)"]["w"][1.0] - 1.09755) < 1e-4


# ---------------------------------------------------------------------------
# Section 5 verification: Theorem 5 & Lagarias-Nicolian bridge (n = 2..10,000)
# ---------------------------------------------------------------------------


def verify_section5() -> np.ndarray:
    print("\n" + "=" * 72)
    print("SECTION 5: Lagarias Arithmetic Derivative n' & Nicolian Operators")
    print("=" * 72)

    n_max = 10_000
    _, omega, d_lag = lagarias_sieve(n_max)
    ps_10k = [n for n in range(2, n_max + 1) if omega[n] == 1]

    # --- Theorem 5 exact algebraic checks ---
    # 1. Primes p > b: N_b(p) == b * (p'/p) and N_2^{-1}(p) == 1/2 + 1/2 * (p'/p)
    for b in (2, 3, 5, 10):
        for p in ps_10k:
            if p > b:
                assert Fraction(pow(b, p, p), p) == b * Fraction(d_lag[p], p)
    for p in ps_10k:
        if p >= 3:
            inv2 = pow(2, -1, p)
            assert Fraction(pow(inv2, p, p), p) == Fraction(1, 2) + Fraction(
                d_lag[p], 2 * p
            )

    # 2. Even semiprimes 2q (q odd prime): (2q)'/(2q) = 1/2 + 1/q and N_2(2q) = 2/q
    for q in ps_10k:
        n = 2 * q
        if q >= 3 and n <= n_max:
            assert Fraction(d_lag[n], n) == Fraction(1, 2) + Fraction(1, q)
            assert Fraction(pow(2, n, n), n) == Fraction(2, q)
        if q >= 5 and n <= n_max:
            assert Fraction(pow(3, n, n), n) == Fraction(9, n)
        if q >= 53 and n <= n_max:
            assert Fraction(pow(10, n, n), n) == Fraction(50, q)
    print(
        "[THEOREM 5 PASS] Exact prime identity N_b(p) = b*(p'/p), N_2^{-1}(p) = 1/2 + (p'/p)/2, "
        "and even-semiprime identities (2q)'/(2q) = 1/2 + 1/q, N_2(2q) = 2/q verified exhaustively."
    )

    # --- Empirical [emp] correlations & class means for n = 2..10,000 ---
    ns = np.arange(2, n_max + 1)
    om = np.array([omega[int(n)] for n in ns])
    n_prime = np.array([d_lag[int(n)] for n in ns], dtype=np.int64)
    ratio = n_prime / ns
    n2 = np.array([pow(2, int(n), int(n)) / int(n) for n in ns])
    n3 = np.array([pow(3, int(n), int(n)) / int(n) for n in ns])
    n10 = np.array([pow(10, int(n), int(n)) / int(n) for n in ns])
    is_odd = ns % 2 == 1
    n2_inv = np.full(len(ns), np.nan)
    for idx, n in enumerate(ns):
        if n % 2 == 1:
            ni = int(n)
            n2_inv[idx] = pow(pow(2, -1, ni), ni, ni) / ni

    subsets = {
        "todos_2_10000": np.ones(len(ns), dtype=bool),
        "primos": om == 1,
        "primos_ge_7": (om == 1) & (ns >= 7),
        "primos_ge_11": (om == 1) & (ns >= 11),
        "semiprimos": om == 2,
        "compuestos_todos": om >= 2,
        "compuestos_omega_ge3": om >= 3,
        "pares": ns % 2 == 0,
        "impares": is_odd,
    }

    print("\n  [EMP] Class means on n in [2, 10000]:")
    for cname, mask in subsets.items():
        if cname == "primos_ge_11":
            continue
        mu_r = float(np.mean(ratio[mask]))
        mu_n2 = float(np.mean(n2[mask]))
        mu_n3 = float(np.mean(n3[mask]))
        mu_n10 = float(np.mean(n10[mask]))
        print(
            f"    {cname:21s} (n={int(mask.sum()):4d}): <n'/n>={mu_r:.5f}, "
            f"<N2>={mu_n2:.5f}, <N3>={mu_n3:.5f}, <N10>={mu_n10:.5f}"
        )

    assert abs(float(np.mean(ratio[subsets["pares"]])) - 1.27199) < 1e-4
    assert abs(float(np.mean(ratio[subsets["impares"]])) - 0.27323) < 1e-4

    print("\n  [EMP] Correlations (Pearson r, Spearman rho, Excess MI bits) of n'/n vs Nicolians:")
    expected_semi_r = {"N_2": -0.65108, "N_3": -0.66575, "N_10": -0.56457}
    expected_semi_rho = {"N_2": -0.73318, "N_3": -0.72596, "N_10": -0.53293}
    for cname in (
        "todos_2_10000",
        "primos",
        "primos_ge_7",
        "primos_ge_11",
        "semiprimos",
        "compuestos_todos",
        "compuestos_omega_ge3",
        "impares",
    ):
        mask = subsets[cname]
        for op_lbl, arr, odd_only in (
            ("N_2", n2, False),
            ("N_3", n3, False),
            ("N_10", n10, False),
            ("N_2^-1", n2_inv, True),
        ):
            m = (mask & is_odd) if odd_only else mask
            r = pearson_corr(ratio[m], arr[m])
            rho = spearman_corr(ratio[m], arr[m])
            mi, _, ex_mi = mutual_information_bits(ratio[m], arr[m])
            if cname == "semiprimos" and op_lbl in expected_semi_r:
                assert abs(r - expected_semi_r[op_lbl]) < 1e-4
                assert abs(rho - expected_semi_rho[op_lbl]) < 1e-4
            if cname == "semiprimos" and op_lbl == "N_2^-1":
                assert abs(r - 0.01809) < 1e-4
                assert abs(rho - 0.01544) < 1e-4
            if cname == "primos_ge_11":
                assert abs(r - 1.0) < 1e-12 and abs(rho - 1.0) < 1e-12
            print(
                f"    {cname:21s} | {op_lbl:6s} (n={int(m.sum()):4d}): "
                f"r={r:+.5f}, rho={rho:+.5f}, MI={mi:.5f}b (ex={ex_mi:.5f}b)"
            )

    # Composite-to-prime derivative bridge & fixed points
    fixed_pts = [int(n) for n in ns if d_lag[int(n)] == int(n)]
    assert fixed_pts == [4, 27, 3125]
    max_np = int(n_prime.max())
    is_p_arr = np.zeros(max_np + 1, dtype=bool)
    for p in sieve_primes(max_np):
        is_p_arr[p] = True
    comp_prime_mask = (om >= 2) & is_p_arr[n_prime]
    n2_np = np.array(
        [0.0 if v <= 1 else pow(2, int(v), int(v)) / int(v) for v in n_prime]
    )
    assert int(comp_prime_mask.sum()) == 1014
    assert abs(float(np.mean(n2[comp_prime_mask])) - 0.34422) < 1e-4
    assert abs(float(np.mean(n2_np[comp_prime_mask])) - 0.00294) < 1e-4
    print(
        f"  [EMP] Composite n with prime n': count={int(comp_prime_mask.sum())}, "
        f"<N2(n)>={float(np.mean(n2[comp_prime_mask])):.5f} -> "
        f"<N2(n')>={float(np.mean(n2_np[comp_prime_mask])):.5f}; "
        f"fixed points n'=n in [2,10000]: {fixed_pts}."
    )

    return np.array([d_lag[n] / n for n in range(2, 8002)], dtype=np.float64)


def main() -> None:
    t0 = time.perf_counter()
    verify_section2()
    verify_section3()
    lag_8k = verify_section5()
    verify_section4(lag_8k)
    elapsed = time.perf_counter() - t0
    print("\n" + "=" * 72)
    print(f"ALL PAPER 10 VERIFICATIONS PASSED IN {elapsed:.2f} s")
    print("=" * 72)
    assert elapsed < 20.0, f"Exceeded 20s time budget: {elapsed:.2f}s"


if __name__ == "__main__":
    main()
