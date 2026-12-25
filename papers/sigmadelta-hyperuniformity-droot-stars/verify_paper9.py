#!/usr/bin/env python3
"""Self-contained exact verification and empirical suite for Paper 9:
"Retrospective Sigma-Delta Duality, Class-I Hyperuniformity of Root Carry
Chains, and Zeta-Locked d-th Root Polygonal Stars".

Uses ONLY the Python 3 standard library plus the local `ceexp` package
(no numpy, scipy, sympy, or mpmath dependencies), so CI runs cleanly under
both the pure-stdlib and gmpy2 backends.

Run via:
    PYTHONPATH=src python3 papers/sigmadelta-hyperuniformity-droot-stars/verify_paper9.py
"""

from __future__ import annotations

import argparse
import base64
import cmath
import hashlib
import json
import math
import random
import re
import sys
import time
import zlib
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path
from typing import Any

_HERE = Path(__file__).resolve().parent
_REPO_SRC = _HERE.parent.parent / "src"
if str(_REPO_SRC) not in sys.path:
    sys.path.insert(0, str(_REPO_SRC))

from ceexp import (  # noqa: E402
    ExpansionCertificate,
    IntPolynomial,
    _backend,
    certified_root_chain,
    certify_algebraic,
    certify_rational_interval,
    first_primes,
    verify_certificate,
)
from ceexp import __version__ as _CEEXP_VERSION  # noqa: E402

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")

CERT_JSON_PATH = _HERE / "paper9_certificates.json"
MANIFEST_JSON_PATH = _HERE / "paper9_data_manifest.json"
EXACT_CHAINS_JSON_PATH = _HERE / "paper9_exact_chains_100k.json"
README_PATH = _HERE / "README.md"
TEX_PATH = _HERE / "sigmadelta-hyperuniformity-droot-stars.tex"
SEED = 20261207
SIGMADELTA_N = 100_000
SIGMADELTA_FFT_N = 65_536
SIGMADELTA_L = 100
SIGMADELTA_R = SIGMADELTA_N // SIGMADELTA_L


# ---------------------------------------------------------------------------
# Pure-stdlib arithmetic & DSP helpers
# ---------------------------------------------------------------------------


def iroot(n: int, d: int) -> int:
    """Exact integer floor d-th root floor(n**(1/d)) for n >= 0, d >= 1."""
    if d == 1 or n <= 1:
        return n
    if d == 2:
        return math.isqrt(n)
    k = (n.bit_length() + d - 1) // d
    u = 1 << k
    dm1 = d - 1
    while True:
        nxt = (dm1 * u + n // (u**dm1)) // d
        if nxt >= u:
            return u
        u = nxt


def radical(n: int) -> int:
    """Squarefree radical rad(n) = prod_{p | n} p for n >= 1."""
    r = 1
    x = n
    p = 2
    while p * p <= x:
        if x % p == 0:
            r *= p
            while x % p == 0:
                x //= p
        p += 1
    if x > 1:
        r *= x
    return r


def prime_power_factors(n: int) -> list[tuple[int, int]]:
    """Return [(q, e), ...] with n = prod q^e for n >= 1."""
    out: list[tuple[int, int]] = []
    x = n
    p = 2
    while p * p <= x:
        if x % p == 0:
            e = 0
            while x % p == 0:
                x //= p
                e += 1
            out.append((p, e))
        p += 1
    if x > 1:
        out.append((x, 1))
    return out


def is_prime(n: int) -> bool:
    """Deterministic primality test for small integers."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    p = 3
    while p * p <= n:
        if n % p == 0:
            return False
        p += 2
    return True


def frac_mod1(x: Fraction) -> Fraction:
    """Exact fractional part {x} in [0, 1) for a rational Fraction."""
    return Fraction(x.numerator % x.denominator, x.denominator)


def sample_autocorr(xs: list[float], lag: int) -> float:
    """Centered sample autocorrelation at positive lag."""
    n = len(xs)
    mu = sum(xs) / n
    xc = [x - mu for x in xs]
    denom = sum(v * v for v in xc)
    if denom <= 1e-30:
        return 0.0
    num = sum(xc[i] * xc[i + lag] for i in range(n - lag))
    return num / denom


def nonoverlapping_window_var(
    e_seq: list[float], window_len: int
) -> tuple[float, float, int]:
    """Compute non-overlapping window variance and empirical standard error."""
    n_win = len(e_seq) // window_len
    used = n_win * window_len
    mu = sum(e_seq[:used]) / used
    ws = [
        sum(e_seq[r * window_len + k] - mu for k in range(window_len))
        for r in range(n_win)
    ]
    mean_w = sum(ws) / n_win
    devs = [(w - mean_w) ** 2 for w in ws]
    var_est = sum(devs) / (n_win - 1)
    se_est = math.sqrt(sum((d - var_est) ** 2 for d in devs) / (n_win * (n_win - 1)))
    return var_est, se_est, n_win


def radix2_fft(x: list[complex]) -> list[complex]:
    """Iterative Cooley-Tukey radix-2 FFT (len(x) must be a power of 2)."""
    n = len(x)
    a = list(x)
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i < j:
            a[i], a[j] = a[j], a[i]
    length = 2
    while length <= n:
        half = length >> 1
        ang = -2.0 * math.pi / length
        wlen = complex(math.cos(ang), math.sin(ang))
        for start in range(0, n, length):
            w = 1.0 + 0.0j
            for k in range(half):
                u = a[start + k]
                v = a[start + k + half] * w
                a[start + k] = u + v
                a[start + k + half] = u - v
                w *= wlen
        length <<= 1
    return a


def psd_fit_r2(
    e_seq: list[float], b: int, n_bins: int = 20
) -> tuple[float, float, float]:
    """Compute binned periodogram R^2, mean ratio, and b=1 low-freq slope alpha.

    Uses a power-of-two prefix len(e_seq) == 2^m for exact radix-2 FFT.
    """
    n = len(e_seq)
    mu = sum(e_seq) / n
    spec = radix2_fft([complex(v - mu, 0.0) for v in e_seq])
    half = n // 2
    psd = [(spec[m].real ** 2 + spec[m].imag ** 2) / n for m in range(1, half + 1)]
    two_pi_over_n = 2.0 * math.pi / n
    freqs = [two_pi_over_n * m for m in range(1, half + 1)]
    psd_th = [(b * b + 1.0 - 2.0 * b * math.cos(w)) / 12.0 for w in freqs]

    bin_emp: list[float] = []
    bin_th: list[float] = []
    step = math.pi / n_bins
    idx = 0
    total_m = len(freqs)
    for j in range(n_bins):
        hi = (j + 1) * step + 1e-12
        s_emp = 0.0
        s_th = 0.0
        cnt = 0
        while idx < total_m and freqs[idx] <= hi:
            s_emp += psd[idx]
            s_th += psd_th[idx]
            cnt += 1
            idx += 1
        bin_emp.append(s_emp / cnt)
        bin_th.append(s_th / cnt)

    mean_th = sum(bin_th) / n_bins
    ss_res = sum((a - t) ** 2 for a, t in zip(bin_emp, bin_th))
    ss_tot = sum((t - mean_th) ** 2 for t in bin_th)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 1e-18 else 1.0
    mean_ratio = sum(a / t for a, t in zip(bin_emp, bin_th)) / n_bins

    alpha = 0.0
    if b == 1:
        log_lo = math.log(0.02)
        log_hi = math.log(0.8)
        edges = [math.exp(log_lo + (log_hi - log_lo) * j / 10) for j in range(11)]
        xs: list[float] = []
        ys: list[float] = []
        for j in range(10):
            lo_e, hi_e = edges[j], edges[j + 1]
            sub = [
                (freqs[k], psd[k]) for k in range(total_m) if lo_e <= freqs[k] < hi_e
            ]
            if len(sub) >= 5:
                xs.append(math.log(sum(w for w, _ in sub) / len(sub)))
                ys.append(math.log(sum(p for _, p in sub) / len(sub)))
        mx = sum(xs) / len(xs)
        my = sum(ys) / len(ys)
        alpha = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum(
            (x - mx) ** 2 for x in xs
        )
    return r2, mean_ratio, alpha


def welch_psd_binned(
    e_seq: list[float],
    seg_len: int = 4096,
    hop: int = 2048,
    n_bins: int = 20,
    b: int = 1,
) -> dict[str, Any]:
    """Compute Hann-windowed Welch PSD, binned on log-spaced frequencies.

    Removes the global mean (not per-segment means, whose telescoping sums at
    b=1 would inject an O(1) low-frequency leakage term) and compares against
    S_e(omega) = (b^2 + 1 - 2*b*cos(omega)) / 12.
    """
    hann = [0.5 * (1.0 - math.cos(2.0 * math.pi * n / seg_len)) for n in range(seg_len)]
    norm = sum(w * w for w in hann)
    half = seg_len // 2
    acc = [0.0] * half
    n_segs = 0
    mu = sum(e_seq) / len(e_seq)
    for start in range(0, len(e_seq) - seg_len + 1, hop):
        buf = [complex((e_seq[start + k] - mu) * hann[k], 0.0) for k in range(seg_len)]
        spec = radix2_fft(buf)
        for m in range(1, half + 1):
            acc[m - 1] += (spec[m].real ** 2 + spec[m].imag ** 2) / norm
        n_segs += 1

    freqs = [2.0 * math.pi * m / seg_len for m in range(1, half + 1)]
    psd = [val / n_segs for val in acc]
    log_lo = math.log(freqs[0] * 0.999)
    log_hi = math.log(math.pi * 1.001)
    edges = [
        math.exp(log_lo + (log_hi - log_lo) * j / n_bins) for j in range(n_bins + 1)
    ]

    bins: list[dict[str, float]] = []
    for j in range(n_bins):
        sub = [
            (freqs[k], psd[k])
            for k in range(half)
            if edges[j] <= freqs[k] < edges[j + 1]
        ]
        if sub:
            w_mean = sum(w for w, _ in sub) / len(sub)
            p_mean = sum(p for _, p in sub) / len(sub)
            th_mean = sum(
                (b * b + 1.0 - 2.0 * b * math.cos(w)) / 12.0 for w, _ in sub
            ) / len(sub)
            bins.append(
                {
                    "omega": float(f"{w_mean:.6f}"),
                    "s_theory": float(f"{th_mean:.6e}"),
                    "s_emp": float(f"{p_mean:.6e}"),
                }
            )

    l_emp = [math.log10(item["s_emp"]) for item in bins]
    l_th = [math.log10(item["s_theory"]) for item in bins]
    m_th = sum(l_th) / len(l_th)
    ss_res = sum((a - t) ** 2 for a, t in zip(l_emp, l_th))
    ss_tot = sum((t - m_th) ** 2 for t in l_th)
    r2_log = 1.0 - ss_res / ss_tot if ss_tot > 1e-18 else 1.0

    low = [item for item in bins if item["omega"] <= 0.5]
    xs = [math.log(item["omega"]) for item in low]
    ys = [math.log(item["s_emp"]) for item in low]
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    alpha = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum(
        (x - mx) ** 2 for x in xs
    )
    return {
        "seg_len": seg_len,
        "hop": hop,
        "n_segments": n_segs,
        "r2_log": round(r2_log, 6),
        "alpha": round(alpha, 4),
        "bins": bins,
    }


def run_carry_chain_float(
    u: list[float], b: int, r0: float = 0.0
) -> tuple[list[float], list[float], list[float]]:
    """Run s_k = b*r_{k-1} + u_k, c_k = floor(s_k), r_k = s_k - c_k in float64."""
    c: list[float] = []
    r: list[float] = [r0]
    e: list[float] = []
    rb = r0
    bf = float(b)
    for uk in u:
        s = bf * rb + uk
        ck = math.floor(s)
        rb = s - ck
        c.append(float(ck))
        r.append(rb)
        e.append(ck - uk)
    return c, r, e


def run_weyl_linear_b2_exact_int(
    n: int, r0_frac: Fraction = Fraction(0)
) -> tuple[list[float], list[float], list[float]]:
    """Exact bit-accurate b=2 carry chain for u_k = {k * phi^{-1}} using pure-stdlib integers.

    Uses fixed-point precision P = n + 128 bits so all n doublings retain >120 exact guard bits.
    """
    prec = n + 128
    scale = 1 << prec
    mask = scale - 1
    s5 = math.isqrt(5 << (2 * prec))
    phi_int = (s5 - scale) >> 1
    r_int = (r0_frac.numerator * scale) // r0_frac.denominator
    inv_top = 2.0**-53
    shift_out = prec - 53

    c_out: list[float] = []
    r_out: list[float] = [(r_int >> shift_out) * inv_top]
    e_out: list[float] = []

    u_int = 0
    for _ in range(1, n + 1):
        u_int = (u_int + phi_int) & mask
        s_int = (r_int << 1) + u_int
        ck = s_int >> prec
        r_int = s_int & mask
        u_f = (u_int >> shift_out) * inv_top
        r_f = (r_int >> shift_out) * inv_top
        c_out.append(float(ck))
        r_out.append(r_f)
        e_out.append(ck - u_f)
    return c_out, r_out, e_out


# ---------------------------------------------------------------------------
# PART I: Theorems 1, 2, 3 and Proposition 4
# ---------------------------------------------------------------------------


def verify_theorem1_duality_and_injectivity() -> None:
    """Verify Theorem 1: exact retrospective duality, injectivity, k_div bound, Lyapunov, and redundancy."""
    print("=" * 74)
    print("[THEOREM 1] Exact Retrospective Contractive Duality & Injectivity")
    print("=" * 74)

    primes_120 = first_primes(120)
    prec_bits = 64
    scale = 1 << prec_bits
    s5_64 = math.isqrt(5 << (2 * prec_bits))
    phi_64 = (s5_64 - scale) >> 1
    mask_64 = scale - 1

    rat_seqs: dict[str, list[Fraction]] = {
        "sqrt_primes": [
            Fraction(
                (math.isqrt(p << (2 * prec_bits)) - (math.isqrt(p) << prec_bits)), scale
            )
            for p in primes_120
        ],
        "sqrt_naturals": [
            Fraction(
                (math.isqrt(k << (2 * prec_bits)) - (math.isqrt(k) << prec_bits)), scale
            )
            for k in range(1, 121)
        ],
        "cbrt_primes": [
            Fraction(
                (iroot(p << (3 * prec_bits), 3) - (iroot(p, 3) << prec_bits)), scale
            )
            for p in primes_120
        ],
        "weyl_linear": [
            Fraction(((k * phi_64) & mask_64), scale) for k in range(1, 121)
        ],
    }

    M = 100
    exact_checks = 0
    for name, u_seq in rat_seqs.items():
        for b in (2, 3, 5, 10):
            for r0 in (Fraction(0), Fraction(1, 7), Fraction(355, 113) - 3):
                c: list[int] = []
                r: list[Fraction] = [r0]
                for uk in u_seq:
                    s = b * r[-1] + uk
                    ck = math.floor(s)
                    rk = s - ck
                    assert 0 <= ck <= b and 0 <= rk < 1
                    c.append(ck)
                    r.append(rk)
                b_pow_M = Fraction(b**M)
                for k in (0, 1, 5, 15):
                    s_trunc = Fraction(0)
                    for j in range(M, 0, -1):
                        s_trunc = (s_trunc + c[k + j - 1] - u_seq[k + j - 1]) / b
                    tail = r[k + M] / b_pow_M
                    assert r[k] == s_trunc + tail, f"Identity fail: {name} b={b} k={k}"
                    trunc_err = r[k] - s_trunc
                    assert 0 <= trunc_err < Fraction(1, b**M)
                    exact_checks += 1
    print(
        "  [EXACT] Retrospective identity r_k = sum_{j=1}^M (c_{k+j}-u_{k+j})b^{-j} + r_{k+M}b^{-M}"
    )
    print(
        f"          verified with ZERO rational residual across {exact_checks} (seq, b, r0, k) cases (M={M})."
    )

    # High-precision M=500 Decimal verification on sqrt(p_k), b=2, r0=1/7 (self-contained, 560 digits)
    primes_500 = first_primes(500)
    with localcontext() as ctx:
        ctx.prec = 560
        u_500 = [Decimal(p).sqrt() - math.isqrt(p) for p in primes_500]
        r0_500 = Decimal(1) / Decimal(7)
        c_500: list[int] = []
        r_500: list[Decimal] = [r0_500]
        for uk in u_500:
            s = 2 * r_500[-1] + uk
            ck = int(s)
            c_500.append(ck)
            r_500.append(s - ck)
        s_trunc_500 = Decimal(0)
        for j in range(500, 0, -1):
            s_trunc_500 = (
                s_trunc_500 + Decimal(c_500[j - 1]) - u_500[j - 1]
            ) / Decimal(2)
        tail_500 = r_500[500] / (Decimal(2) ** 500)
        res_500 = abs(r0_500 - (s_trunc_500 + tail_500))
        trunc_err_500 = r0_500 - s_trunc_500
        bound_500 = Decimal(2) ** -500
        assert res_500 < Decimal("1e-555")
        assert Decimal(0) <= trunc_err_500 < bound_500
    print(
        f"  [EXACT] M=500 560-digit Decimal check on sqrt(p_k) (b=2): residual={res_500:.2e}, "
        f"trunc_err={trunc_err_500:.4e} < 2^-500 ({bound_500:.3e})."
    )

    # High-precision sensitivity, divergence bound k_div <= ceil(log_b(1/delta)), and Lyapunov ln(b)
    primes_360 = first_primes(360)
    with localcontext() as ctx:
        ctx.prec = 160
        u_dec = [Decimal(p).sqrt() - math.isqrt(p) for p in primes_360]
        r0_base = Decimal(1) / Decimal(7)
        deltas = [
            Decimal("1e-1"),
            Decimal("1e-10"),
            Decimal("1e-50"),
            Decimal("1e-100"),
        ]
        sens_checks = 0
        for b in (2, 3, 5, 10):
            c0: list[int] = []
            r0_orb: list[Decimal] = [r0_base]
            for uk in u_dec:
                s = b * r0_orb[-1] + uk
                ck = int(s)
                c0.append(ck)
                r0_orb.append(s - ck)
            for delta in deltas:
                c1: list[int] = []
                r1_orb: list[Decimal] = [r0_base + delta]
                for uk in u_dec:
                    s = b * r1_orb[-1] + uk
                    ck = int(s)
                    c1.append(ck)
                    r1_orb.append(s - ck)
                k_div = next(i + 1 for i in range(len(c0)) if c0[i] != c1[i])
                exp_neg = round(-float(delta.ln() / Decimal(10).ln()))
                assert Decimal(b ** (k_div - 1)) * delta < Decimal(1)
                bound_floor = math.floor(exp_neg * math.log(10) / math.log(b)) + 1
                assert k_div <= bound_floor, (
                    f"Bound violated: b={b} delta={delta} k_div={k_div}"
                )
                if k_div > 1:
                    k_prev = k_div - 1
                    amp_ratio = (r1_orb[k_prev] - r0_orb[k_prev]) / (
                        Decimal(b**k_prev) * delta
                    )
                    assert abs(amp_ratio - Decimal(1)) < Decimal("1e-40")
                    lyap_emp = (
                        float((abs(r1_orb[k_prev] - r0_orb[k_prev]) / delta).ln())
                        / k_prev
                    )
                    assert abs(lyap_emp - math.log(b)) < 1e-12
                sens_checks += 1

        r_b1_a = r0_base
        r_b1_b = r0_base + Decimal("1e-10")
        c_diffs_b1 = 0
        max_mod1_err = Decimal(0)
        for uk in u_dec:
            sa = r_b1_a + uk
            sb = r_b1_b + uk
            ca, cb = int(sa), int(sb)
            if ca != cb:
                c_diffs_b1 += 1
            r_b1_a = sa - ca
            r_b1_b = sb - cb
            diff = (r_b1_b - r_b1_a) % Decimal(1)
            err = abs(diff - Decimal("1e-10"))
            max_mod1_err = max(max_mod1_err, err)
        assert c_diffs_b1 == 0 and max_mod1_err < Decimal("1e-140")
    print(
        "  [EXACT] Injectivity, sharp bound k_div <= ceil(log_b(1/delta)) <= floor(log_b(1/delta))+1,"
    )
    print(
        f"          exact b^k amplification & Lyapunov ln(b) verified on {sens_checks} (b, delta) pairs;"
    )
    print(
        f"          b=1 contrast confirmed isometric (0 diffs in 360 steps, mod-1 shift err {max_mod1_err:.2e})."
    )

    # Abstract alphabet redundancy vs dynamical uniqueness on sqrt(p_k), b=2, r0=0
    res20 = certified_root_chain(first_primes(20), base=2, model="B")
    carries = list(res20.carries)
    idx_flip = next(
        k for k in range(len(carries) - 1) if carries[k] >= 1 and carries[k + 1] == 0
    )
    assert idx_flip + 1 == 5 and (carries[idx_flip], carries[idx_flip + 1]) == (1, 0)
    alt = list(carries)
    alt[idx_flip] -= 1
    alt[idx_flip + 1] += 2
    sum_orig = sum(Fraction(carries[j], 2 ** (j + 1)) for j in range(len(carries)))
    sum_alt = sum(Fraction(alt[j], 2 ** (j + 1)) for j in range(len(alt)))
    assert sum_orig == sum_alt
    implied_r = res20.remainders[idx_flip] + 1.0
    assert implied_r >= 1.0
    print(
        f"  [EXACT] Alphabet redundancy vs dynamical uniqueness: step k={idx_flip + 1} flip (1,0)->(0,2)"
    )
    print(
        f"          preserves sum identically (diff=0) yet forces r'_5 = {implied_r:.6f} >= 1 (invalid)."
    )


def run_exact_root_chain_adaptive(
    vals: list[int], k_root: int, b: int, guard: int = 160
) -> tuple[list[int], float, int]:
    """Exact fixed-point integer carry chain with adaptive shrinking precision W_k.

    At step k (0-indexed over n = len(vals)), uses W_k = ceil((n - k)*log2(b)) + guard
    fractional bits, ensuring accumulated truncation error stays < 2*n * 2^{-guard}.
    Uses gmpy2 when available for FFT-accelerated large-integer roots, or pure stdlib.
    """
    n = len(vals)
    W0 = math.ceil(n * math.log2(b)) + guard
    W_prev = W0
    inv53 = 2.0**-53
    min_dist_nonint = 1.0
    exact_ties = 0
    c_out: list[int] = []

    use_gmpy2 = _backend.HAS_GMPY2
    if use_gmpy2:
        import gmpy2  # type: ignore[import-untyped]

        mpz = gmpy2.mpz
        r_g = mpz(0)
        for k, v in enumerate(vals):
            Wk = math.ceil((n - k) * math.log2(b)) + guard
            shift = W_prev - Wk
            if shift:
                r_g >>= shift
            if k_root == 2:
                root_g = gmpy2.isqrt(mpz(v) << (2 * Wk))
            elif k_root == 3:
                root_g = gmpy2.iroot(mpz(v) << (3 * Wk), 3)[0]
            else:
                raise ValueError(f"Unsupported root degree {k_root}")
            mask_g = (mpz(1) << Wk) - 1
            u_g = root_g & mask_g
            s_g = b * r_g + u_g
            ck = int(s_g >> Wk)
            r_g = s_g & mask_g
            W_prev = Wk
            rf = float(r_g >> (Wk - 53)) * inv53
            if k_root == 2 and math.isqrt(v) ** 2 == v and r_g == 0:
                exact_ties += 1
            else:
                d_z = min(rf, 1.0 - rf)
                if d_z < min_dist_nonint:
                    min_dist_nonint = d_z
            c_out.append(ck)
    else:
        r_i = 0
        for k, v in enumerate(vals):
            Wk = math.ceil((n - k) * math.log2(b)) + guard
            shift = W_prev - Wk
            if shift:
                r_i >>= shift
            if k_root == 2:
                root_i = math.isqrt(v << (2 * Wk))
            elif k_root == 3:
                root_i = iroot(v << (3 * Wk), 3)
            else:
                raise ValueError(f"Unsupported root degree {k_root}")
            mask_i = (1 << Wk) - 1
            u_i = root_i & mask_i
            s_i = b * r_i + u_i
            ck = s_i >> Wk
            r_i = s_i & mask_i
            W_prev = Wk
            rf = (r_i >> (Wk - 53)) * inv53
            if k_root == 2 and math.isqrt(v) ** 2 == v and r_i == 0:
                exact_ties += 1
            else:
                d_z = min(rf, 1.0 - rf)
                if d_z < min_dist_nonint:
                    min_dist_nonint = d_z
            c_out.append(ck)
    return c_out, min_dist_nonint, exact_ties


def run_weyl_quadratic_b2_exact_int(
    n: int, guard: int = 160
) -> tuple[list[float], list[float]]:
    """Exact fixed-point b=2 carry chain for u_k = {k^2 * phi^{-1}}."""
    W = n + guard
    scale = 1 << W
    mask = scale - 1
    sh = W - 53
    inv53 = 2.0**-53
    s5 = math.isqrt(5 << (2 * W))
    phi_w = (s5 - scale) >> 1
    r = 0
    c_out: list[float] = []
    e_out: list[float] = []
    for k in range(1, n + 1):
        u = ((k * k) * phi_w) & mask
        uf = (u >> sh) * inv53
        s = (r << 1) + u
        ck = s >> W
        r = s & mask
        c_out.append(float(ck))
        e_out.append(ck - uf)
    return c_out, e_out


def run_dyadic_exact_b2_int(
    u_floats: list[float], guard: int = 160
) -> tuple[list[float], list[float]]:
    """Exact fixed-point b=2 carry chain for 53-bit dyadic float inputs without rounding."""
    n = len(u_floats)
    W = n + guard
    mask = (1 << W) - 1
    sh = W - 53
    r = 0
    c_out: list[float] = []
    e_out: list[float] = []
    for uk in u_floats:
        ui = int(uk * (1 << 53)) << sh
        s = (r << 1) + ui
        ck = s >> W
        r = s & mask
        c_out.append(float(ck))
        e_out.append(ck - uk)
    return c_out, e_out


def _load_or_verify_exact_100k_chains(
    primes_N: list[int], recompute_exact: bool = False
) -> tuple[dict[str, list[int]], dict[str, Any]]:
    """Verify exact N=100,000 root carry chains (live prefix + full certificate/recompute)."""
    N = SIGMADELTA_N
    assert EXACT_CHAINS_JSON_PATH.is_file(), f"Missing {EXACT_CHAINS_JSON_PATH}"
    committed_chains = json.loads(EXACT_CHAINS_JSON_PATH.read_text(encoding="utf-8"))
    specs = [
        ("sqrt_p_b2", primes_N, 2, 2),
        ("sqrt_p_b3", primes_N, 2, 3),
        ("sqrt_n_b2", list(range(1, N + 1)), 2, 2),
        ("cbrt_p_b2", primes_N, 3, 2),
    ]
    decoded: dict[str, list[int]] = {}
    cert_summaries: dict[str, Any] = {}
    n_live = 2000

    for key, vals, kr, b in specs:
        entry = committed_chains[key]
        assert entry["N"] == N and entry["b"] == b and entry["k_root"] == kr
        assert entry["guard_bits"] >= 160
        assert entry["min_dist_to_Z_noninteger"] > 2.0**-128
        raw = zlib.decompress(base64.b64decode(entry["carries_zlib_b64"]))
        assert hashlib.sha256(raw).hexdigest() == entry["carries_sha256"]
        c_full = list(raw)
        assert len(c_full) == N

        # Live pure-stdlib/gmpy2 prefix verification from scratch (k=1..2000)
        c_prefix, md_prefix, _ = run_exact_root_chain_adaptive(
            vals[:n_live], kr, b, guard=160
        )
        assert c_prefix == c_full[:n_live], f"Live exact prefix mismatch for {key}"
        assert md_prefix > 2.0**-128

        if recompute_exact:
            c_recomp, md_full, ties_full = run_exact_root_chain_adaptive(
                vals, kr, b, guard=160
            )
            sha_recomp = hashlib.sha256(bytes(c_recomp)).hexdigest()
            assert sha_recomp == entry["carries_sha256"], (
                f"Full exact recompute mismatch for {key}"
            )
            assert ties_full == entry["exact_integer_ties"]
            assert md_full > 2.0**-128

        decoded[key] = c_full
        cert_summaries[key] = {
            "N": N,
            "b": b,
            "k_root": kr,
            "W0": entry["W0"],
            "guard_bits": entry["guard_bits"],
            "min_dist_to_Z_noninteger": entry["min_dist_to_Z_noninteger"],
            "carries_sha256": entry["carries_sha256"],
        }

    # Live check of first float64-vs-exact carry divergence index across b=2..10 on sqrt(p_k)
    uf_300 = [math.sqrt(p) - math.isqrt(p) for p in primes_N[:300]]
    div_expected = {2: 52, 3: 35, 4: 28, 5: 25, 6: 21, 7: 20, 8: 18, 9: 18, 10: 18}
    for b_div, exp_step in div_expected.items():
        cf_d, _, _ = run_carry_chain_float(uf_300, b_div, 0.0)
        ce_d, _, _ = run_exact_root_chain_adaptive(primes_N[:300], 2, b_div, guard=160)
        first_step = next(i + 1 for i in range(300) if int(cf_d[i]) != ce_d[i])
        assert first_step == exp_step, (
            f"Float64 divergence step mismatch at b={b_div}: {first_step} != {exp_step}"
        )

    return decoded, cert_summaries


def compute_sigmadelta_table_data(
    recompute_exact: bool = False,
) -> tuple[
    dict[str, float],
    list[dict[str, Any]],
    dict[str, dict[str, Any]],
    dict[str, dict[str, Any]],
    dict[str, Any],
]:
    """Deterministically generate Table 1 (tab:sigmadelta), Welch PSD, and trap metrics.

    Uses N = 100,000 terms, non-overlapping windows of length L = 100 (R = 1,000 windows),
    N_fft = 65,536 for radix-2 FFT PSD, r0 = 0.0, and fixed RNG seed 20261207.
    All deterministic driving chains use exact fixed-point integer arithmetic.
    """
    N = SIGMADELTA_N
    N_fft = SIGMADELTA_FFT_N
    L = SIGMADELTA_L
    primes_N = first_primes(N)
    s5_128 = math.isqrt(5 << 256)
    phi_128 = (s5_128 - (1 << 128)) >> 1
    mask_128 = (1 << 128) - 1
    inv_128 = 2.0**-128
    mask_64 = (1 << 64) - 1
    inv_64 = 2.0**-64
    rng = random.Random(SEED)

    u_sqrt_p = [((math.isqrt(p << 128)) & mask_64) * inv_64 for p in primes_N]
    u_sqrt_n = [((math.isqrt(k << 128)) & mask_64) * inv_64 for k in range(1, N + 1)]
    u_cbrt_p = [((iroot(p << 192, 3)) & mask_64) * inv_64 for p in primes_N]
    u_weyl_lin = [((k * phi_128) & mask_128) * inv_128 for k in range(1, N + 1)]
    u_weyl_quad = [(((k * k) * phi_128) & mask_128) * inv_128 for k in range(1, N + 1)]
    u_iid = [rng.random() for _ in range(N)]

    exact_carries, exact_certs = _load_or_verify_exact_100k_chains(
        primes_N, recompute_exact=recompute_exact
    )

    # Exact bit-accurate Weyl linear b=2 vs float64 collapse trap
    _, r_f64, e_f64 = run_carry_chain_float(u_weyl_lin, 2, 0.0)
    r2_f64, _, _ = psd_fit_r2(e_f64[:N_fft], 2)
    rho1_r_f64 = sample_autocorr(r_f64[1:], 1)
    c_weyl_b2, _, e_weyl_b2 = run_weyl_linear_b2_exact_int(N)
    c_wquad_b2, e_wquad_b2 = run_weyl_quadratic_b2_exact_int(N)
    c_iid_b2, e_iid_b2 = run_dyadic_exact_b2_int(u_iid)

    specs: list[tuple[str, list[float], list[int]]] = [
        ("sqrt(p_k)", u_sqrt_p, [1, 2, 3]),
        ("sqrt(n)", u_sqrt_n, [1]),
        ("cbrt(p_k)", u_cbrt_p, [1]),
        ("weyl_linear", u_weyl_lin, [2]),
        ("weyl_quadratic", u_weyl_quad, [2]),
        ("iid_uniform", u_iid, [2]),
    ]

    rows: list[dict[str, Any]] = []
    welch_b1: dict[str, dict[str, Any]] = {}
    welch_b2: dict[str, dict[str, Any]] = {}
    trap_info: dict[str, float] = {
        "r2_float64": round(r2_f64, 4),
        "rho1_r_float64": round(rho1_r_f64, 4),
    }

    rho_tol = 3.0 / math.sqrt(N)
    for name, u, bs in specs:
        rho1_u = sample_autocorr(u, 1)
        rho2_u = sample_autocorr(u, 2)
        c1, _, e1 = run_carry_chain_float(u, 1, 0.0)
        if name in ("sqrt(p_k)", "weyl_linear"):
            welch_b1[name] = welch_psd_binned(e1, b=1)
        v1, se1, r_cnt1 = nonoverlapping_window_var(e1, L)
        assert r_cnt1 == SIGMADELTA_R
        if name == "weyl_linear":
            c2, e2 = c_weyl_b2, e_weyl_b2
        elif name == "weyl_quadratic":
            c2, e2 = c_wquad_b2, e_wquad_b2
        elif name == "iid_uniform":
            c2, e2 = c_iid_b2, e_iid_b2
        elif name == "sqrt(p_k)":
            c2_int = exact_carries["sqrt_p_b2"]
            c2 = [float(ck) for ck in c2_int]
            e2 = [ck - uk for ck, uk in zip(c2_int, u)]
        elif name == "sqrt(n)":
            c2_int = exact_carries["sqrt_n_b2"]
            c2 = [float(ck) for ck in c2_int]
            e2 = [ck - uk for ck, uk in zip(c2_int, u)]
        elif name == "cbrt(p_k)":
            c2_int = exact_carries["cbrt_p_b2"]
            c2 = [float(ck) for ck in c2_int]
            e2 = [ck - uk for ck, uk in zip(c2_int, u)]
        else:
            raise ValueError(f"Unexpected spec {name}")
        if name in ("sqrt(p_k)", "weyl_linear"):
            welch_b2[name] = welch_psd_binned(e2, b=2)
        v2, se2, r_cnt2 = nonoverlapping_window_var(e2, L)
        assert r_cnt2 == SIGMADELTA_R

        for b in bs:
            if b == 1:
                c, e = c1, e1
            elif b == 2:
                c, e = c2, e2
            elif b == 3 and name == "sqrt(p_k)":
                c3_int = exact_carries["sqrt_p_b3"]
                c = [float(ck) for ck in c3_int]
                e = [ck - uk for ck, uk in zip(c3_int, u)]
            else:
                raise ValueError(f"Unsupported b={b} for {name}")
            r2, _, alpha = psd_fit_r2(e[:N_fft], b)
            rho1_e = sample_autocorr(e, 1)
            rho1_c = sample_autocorr(c, 1)
            rho2_c = sample_autocorr(c, 2)
            gen1 = (rho1_u - b) / (b * b + 2.0)
            gen2 = rho2_u / (b * b + 2.0)

            assert r2 > 0.99, f"PSD fit failed for {name} b={b}: R2={r2}"
            assert abs(rho1_e - (-b / (b * b + 1.0))) < rho_tol
            assert abs(rho1_c - gen1) < rho_tol, (
                f"rho1(c) mismatch {name} b={b}: {rho1_c} vs {gen1}"
            )
            assert abs(rho2_c - gen2) < rho_tol, (
                f"rho2(c) mismatch {name} b={b}: {rho2_c} vs {gen2}"
            )
            if b == 1:
                assert 1.85 <= alpha <= 2.15, (
                    f"Low-freq slope out of range for {name}: {alpha}"
                )
            assert abs(v1 - 1.0 / 6.0) < 0.02, f"b=1 Var(W_100) off for {name}: {v1}"
            th_v2 = L / 12.0 + 1.0 / 3.0
            assert abs(v2 - th_v2) <= 2.5 * se2, (
                f"b=2 Var(W_100) outside 2.5 SE for {name}: {v2} +/- {se2}"
            )

            if name == "weyl_linear" and b == 2:
                trap_info["r2_exact_int"] = round(r2, 4)
                trap_info["rho1_c_exact_int"] = round(rho1_c, 4)
                trap_info["rho1_c_theory"] = round(
                    (7.0 - 12.0 * ((math.sqrt(5.0) - 1.0) / 2.0) - 2.0) / 6.0, 4
                )

            show_v1 = (b == 1) or (name not in ("sqrt(p_k)",))
            show_v2 = (b == 2) or (name not in ("sqrt(p_k)",))
            rows.append(
                {
                    "input": name,
                    "b": b,
                    "rho1_u": round(rho1_u, 4),
                    "psd_r2": round(r2, 4),
                    "rho1_e": round(rho1_e, 4),
                    "rho1_e_th": round(-b / (b * b + 1.0), 3),
                    "rho1_c": round(rho1_c, 4),
                    "rho1_c_gen": round(gen1, 4),
                    "alpha_b1": round(alpha, 4) if b == 1 else None,
                    "var_w100_b1": round(v1, 4) if show_v1 else None,
                    "se_w100_b1": round(se1, 4) if show_v1 else None,
                    "var_w100_b2": round(v2, 2) if show_v2 else None,
                    "se_w100_b2": round(se2, 2) if show_v2 else None,
                }
            )
    return trap_info, rows, welch_b1, welch_b2, exact_certs


def verify_theorem2_and_theorem3(
    trap_info: dict[str, float],
    rows: list[dict[str, Any]],
    welch_b1: dict[str, dict[str, Any]],
    welch_b2: dict[str, dict[str, Any]],
) -> None:
    """Verify Theorems 2 & 3: algebraic laws, exact Weyl state, float64 trap, and Table 1."""
    print("\n" + "=" * 74)
    print("[THEOREM 2 & 3] Sigma-Delta Noise-Shaping, Hyperuniformity & Table 1")
    print("=" * 74)

    # 1. Exact rational algebra check for generalized carry law & window variance
    for b in (1, 2, 3, 5, 10):
        var_r = Fraction(1, 12)
        var_u = Fraction(1, 12)
        var_e = (b * b + 1) * var_r
        cov_e1 = -b * var_r
        var_c = var_u + var_e
        assert var_e == Fraction(b * b + 1, 12)
        assert var_c == Fraction(b * b + 2, 12)
        assert cov_e1 / var_e == Fraction(-b, b * b + 1)
        assert (Fraction(0) - b) / (b * b + 2) == Fraction(-b, b * b + 2)
        assert (Fraction(1) - b) / (b * b + 2) == Fraction(-(b - 1), b * b + 2)
        for L in (1, 2, 10, 50, 100, 200, 1000):
            var_direct = Fraction(b * b + (L - 1) * (b - 1) ** 2 + 1, 12)
            var_closed = Fraction((b - 1) ** 2 * L, 12) + Fraction(b, 6)
            assert var_direct == var_closed
            if b == 1:
                assert var_closed == Fraction(1, 6)
    print("  [EXACT] Algebraic identities Var(e), Var(c), rho_1(e), rho_1(c), and")
    print(
        "          Var(W_L^(b)) = ((b-1)^2/12)*L + b/6 verified (unique 1/6 plateau at b=1)."
    )

    # 2. Exact telescoping bound at b=1 in Fraction (N=200)
    primes_200 = first_primes(200)
    scale = 1 << 64
    u_rat = [
        Fraction(math.isqrt(p << 128) - (math.isqrt(p) << 64), scale)
        for p in primes_200
    ]
    r0 = Fraction(371, 1000)
    r_cur = r0
    cum = Fraction(0)
    for uk in u_rat:
        s = r_cur + uk
        ck = math.floor(s)
        r_cur = s - ck
        cum += ck - uk
        assert cum == r0 - r_cur
        assert -1 < cum < 1
    print(
        "  [EXACT] Telescoping bound sum_{k=1}^N (c_k - u_k) = r_0 - r_N in (-1, 1) verified (N=200)."
    )

    # 3. Exact identity r_k = {(2^{k+1} - k - 2)*phi^{-1}} for u_k = {k*phi^{-1}}, b=2
    prec_chk = 400
    scale_chk = 1 << prec_chk
    mask_chk = scale_chk - 1
    phi_chk = (math.isqrt(5 << (2 * prec_chk)) - scale_chk) >> 1
    r_int = 0
    for k in range(1, 251):
        uk = (k * phi_chk) & mask_chk
        r_int = ((r_int << 1) + uk) & mask_chk
        closed = (((1 << (k + 1)) - k - 2) * phi_chk) & mask_chk
        assert (r_int >> (prec_chk - 120)) == (closed >> (prec_chk - 120))
    print(
        "  [EXACT] Closed-form Weyl b=2 state identity r_k = {(2^{k+1}-k-2)*phi^{-1}} verified (k=1..250)."
    )

    # 4. Assert exact Table 1 (tab:sigmadelta) values printed in manuscript
    expected_table = [
        ("sqrt(p_k)", 1, 0.9340, 0.9994, -0.5010, -0.0237, -0.0220, 0.1594, None, None),
        ("sqrt(p_k)", 2, 0.9340, 0.9980, -0.3991, -0.1807, -0.1777, None, 8.92, 0.38),
        ("sqrt(p_k)", 3, 0.9340, 0.9908, -0.3061, -0.1950, -0.1878, None, None, None),
        ("sqrt(n)", 1, 0.9813, 0.9973, -0.5004, -0.0075, -0.0062, 0.1738, 8.44, 0.41),
        ("cbrt(p_k)", 1, 0.9937, 0.9995, -0.4989, 0.0004, -0.0021, 0.1653, 8.86, 0.49),
        (
            "weyl_linear",
            2,
            -0.4164,
            0.9976,
            -0.4052,
            -0.4054,
            -0.4027,
            0.1739,
            8.13,
            0.37,
        ),
        (
            "weyl_quadratic",
            2,
            0.0007,
            0.9983,
            -0.3985,
            -0.3340,
            -0.3332,
            0.1668,
            8.43,
            0.38,
        ),
        (
            "iid_uniform",
            2,
            0.0029,
            0.9980,
            -0.4025,
            -0.3353,
            -0.3329,
            0.1738,
            8.43,
            0.36,
        ),
    ]
    assert len(rows) == len(expected_table)
    for row, exp in zip(rows, expected_table):
        (
            e_in,
            e_b,
            e_r1u,
            e_r2,
            e_r1e,
            e_r1c,
            e_gen,
            e_v1,
            e_v2,
            e_se2,
        ) = exp
        assert row["input"] == e_in and row["b"] == e_b
        assert row["rho1_u"] == e_r1u, (
            f"{e_in} b={e_b} rho1_u {row['rho1_u']} != {e_r1u}"
        )
        assert row["psd_r2"] == e_r2, f"{e_in} b={e_b} psd_r2 {row['psd_r2']} != {e_r2}"
        assert row["rho1_e"] == e_r1e, (
            f"{e_in} b={e_b} rho1_e {row['rho1_e']} != {e_r1e}"
        )
        assert row["rho1_c"] == e_r1c, (
            f"{e_in} b={e_b} rho1_c {row['rho1_c']} != {e_r1c}"
        )
        assert row["rho1_c_gen"] == e_gen, (
            f"{e_in} b={e_b} rho1_c_gen {row['rho1_c_gen']} != {e_gen}"
        )
        assert row["var_w100_b1"] == e_v1, (
            f"{e_in} b={e_b} v1 {row['var_w100_b1']} != {e_v1}"
        )
        assert row["var_w100_b2"] == e_v2, (
            f"{e_in} b={e_b} v2 {row['var_w100_b2']} != {e_v2}"
        )
        assert row["se_w100_b2"] == e_se2, (
            f"{e_in} b={e_b} se2 {row['se_w100_b2']} != {e_se2}"
        )

    assert trap_info["r2_float64"] == 0.0032
    assert trap_info["r2_exact_int"] == 0.9976
    assert trap_info["rho1_c_exact_int"] == -0.4054
    assert trap_info["rho1_c_theory"] == -0.4027
    print(
        f"  [EMP]   Float64 53-bit trap on {{k*phi^-1}} (b=2, N={SIGMADELTA_N}, N_fft={SIGMADELTA_FFT_N}): "
        f"float64 R^2={trap_info['r2_float64']:+.4f} -> exact int R^2={trap_info['r2_exact_int']:.4f}."
    )
    print(
        f"  [EMP]   All 8 rows of tab:sigmadelta asserted identically "
        f"(R={SIGMADELTA_R} non-overlapping L={SIGMADELTA_L} windows; Var(W_100^(2)) ~ 8.67)."
    )
    for key in ("sqrt(p_k)", "weyl_linear"):
        w_info = welch_b1[key]
        assert w_info["r2_log"] > 0.999, (
            f"Welch log-R2 failed for {key}: {w_info['r2_log']}"
        )
        assert 1.90 <= w_info["alpha"] <= 2.10, (
            f"Welch slope out of range for {key}: {w_info['alpha']}"
        )
        print(
            f"  [EMP]   Welch PSD (b=1, {w_info['n_segments']}x{w_info['seg_len']}, 50% overlap) "
            f"{key:<11s}: log-R^2={w_info['r2_log']:.6f}, alpha={w_info['alpha']:.4f}."
        )
    for key in ("sqrt(p_k)", "weyl_linear"):
        w2_info = welch_b2[key]
        assert w2_info["r2_log"] > 0.96, (
            f"Welch b=2 log-R2 failed for {key}: {w2_info['r2_log']}"
        )
        assert abs(w2_info["alpha"]) < 0.15, (
            f"Welch b=2 slope not flat for {key}: {w2_info['alpha']}"
        )
        assert w2_info["bins"][0]["s_emp"] > 0.05, (
            f"Welch b=2 low-freq floor missing for {key}: {w2_info['bins'][0]['s_emp']}"
        )
        print(
            f"  [EMP]   Welch PSD (b=2, {w2_info['n_segments']}x{w2_info['seg_len']}, 50% overlap) "
            f"{key:<11s}: log-R^2={w2_info['r2_log']:.6f}, alpha={w2_info['alpha']:.4f} "
            f"(non-hyperuniform S_e(0)=1/12)."
        )


def compute_ceexp_certificates() -> dict[str, Any]:
    """Compute and cross-verify Lambda_2(P) and |Z_cyc| certificates under both backends."""
    M = 300
    res = certified_root_chain(first_primes(M), base=2, model="B")
    num = 0
    for ck in res.carries:
        num = num * 2 + ck
    den = 1 << M
    S_M = Fraction(num, den)
    lo = S_M
    hi = S_M + Fraction(2, den)

    # Cross-check with M=350
    res_ref = certified_root_chain(first_primes(350), base=2, model="B")
    num_ref = 0
    for ck in res_ref.carries:
        num_ref = num_ref * 2 + ck
    S_ref = Fraction(num_ref, 1 << 350)
    excess_units = float((S_ref - S_M) * den)
    assert lo < S_ref < hi
    assert 1.0 < excess_units < 2.0

    # Parity check with force_stdlib() for Lambda_2(P) root chain
    with _backend.force_stdlib():
        res_std = certified_root_chain(first_primes(M), base=2, model="B")
        assert res_std.carries == res.carries

    lambda_expected = {
        "continued_fraction": (87, "5d2e0a7e5ed1"),
        "engel": (21, "aa6ac67484f9"),
        "pierce": (18, "d17acec80110"),
        "luroth": (100, "b8ef3c032fb2"),
        "greedy_egyptian": (7, "f4e374704991"),
    }

    lambda_certs: dict[str, dict[str, Any]] = {}
    for algo, (exp_len, exp_sha) in lambda_expected.items():
        cert_def = certify_rational_interval(algo, lo, hi, max_terms=500)
        ver_def = verify_certificate(cert_def, strict_maximal=True)
        assert ver_def.ok, f"Certificate failed for {algo}: {ver_def}"
        assert len(cert_def.terms) == exp_len
        assert cert_def.terms_sha256.startswith(exp_sha)
        with _backend.force_stdlib():
            cert_std = certify_rational_interval(algo, lo, hi, max_terms=500)
            ver_std = verify_certificate(cert_std, strict_maximal=True)
            assert ver_std.ok
            assert cert_std.terms == cert_def.terms
            assert cert_std.terms_sha256 == cert_def.terms_sha256
            assert cert_std.interval_sha256 == cert_def.interval_sha256
        lambda_certs[algo] = cert_def.to_dict()

    # Algebraic certification of |Z_cyc| for d = 3, 5, 7 via ceexp.algebraic
    alg_specs = [
        ("d3", 3, [-2, 0, 1], Fraction(1), Fraction(2), "sqrt(2)", (1, 2, 2, 2, 2)),
        ("d5", 5, [-3, 0, 1], Fraction(1), Fraction(2), "sqrt(3)", (1, 1, 2, 1, 2)),
        (
            "d7",
            7,
            [2, 0, -4, 0, 1],
            Fraction(1, 2),
            Fraction(1),
            "sqrt(2-sqrt(2))",
            (0, 1, 3, 3, 1),
        ),
    ]
    zcyc_certs: dict[str, dict[str, Any]] = {}
    for key, d_val, coeffs, a_lo, a_hi, expr, prefix5 in alg_specs:
        poly = IntPolynomial(coeffs)
        alg_def = certify_algebraic(
            poly, a_lo, a_hi, expansion="continued_fraction", precision_bits=256
        )
        ver_def = verify_certificate(alg_def.certificate, strict_maximal=True)
        assert ver_def.ok, f"Algebraic certificate failed for {key}: {ver_def}"
        assert alg_def.terms[:5] == prefix5
        with _backend.force_stdlib():
            alg_std = certify_algebraic(
                poly, a_lo, a_hi, expansion="continued_fraction", precision_bits=256
            )
            ver_std = verify_certificate(alg_std.certificate, strict_maximal=True)
            assert ver_std.ok
            assert alg_std.terms == alg_def.terms
            assert alg_std.certificate.terms_sha256 == alg_def.certificate.terms_sha256
            assert (
                alg_std.certificate.interval_sha256
                == alg_def.certificate.interval_sha256
            )
        zcyc_certs[key] = {
            "d": d_val,
            "expression": expr,
            "poly_coeffs_ascending": coeffs,
            "isolating_bounds": [str(a_lo), str(a_hi)],
            "precision_bits": 256,
            "exact_rational": alg_def.exact_rational,
            "bisection_steps": alg_def.bisection_steps,
            "certificate": alg_def.certificate.to_dict(),
        }

    return {
        "schema_version": 1,
        "ceexp_version": _CEEXP_VERSION,
        "lambda2_primes": {
            "M": M,
            "excess_units_M350": round(excess_units, 6),
            "certificates": lambda_certs,
        },
        "z_cyc_algebraic": zcyc_certs,
    }


def _assert_readme_sha256(artifact_path: Path) -> str:
    """Assert that README.md records the exact SHA-256 of artifact_path."""
    assert README_PATH.is_file(), f"Missing README: {README_PATH}"
    actual_sha = hashlib.sha256(artifact_path.read_bytes()).hexdigest()
    readme_text = README_PATH.read_text(encoding="utf-8")
    pattern = rf"^\|\s*`{re.escape(artifact_path.name)}`\s*\|\s*`([0-9a-f]{{64}})`\s*\|"
    match = re.search(pattern, readme_text, flags=re.MULTILINE)
    assert match is not None and match.group(1) == actual_sha, (
        f"README.md sha256 mismatch for {artifact_path.name}: "
        f"{match.group(1) if match else None} != {actual_sha}"
    )
    return actual_sha


def verify_proposition4_and_algebraic_certs(
    computed_certs: dict[str, Any],
) -> None:
    """Verify Proposition 4, ceexp.algebraic |Z_cyc| certs, and committed JSON parity."""
    print("\n" + "=" * 74)
    print("[PROPOSITION 4 & ALGEBRAIC CERTS] ceexp Certification (Dual Backend)")
    print("=" * 74)

    for algo, raw_cert in computed_certs["lambda2_primes"]["certificates"].items():
        cert = ExpansionCertificate.from_dict(raw_cert)
        print(
            f"  [CERT]  Lambda_2(P) {algo:<18}: {len(cert.terms):3d} terms | "
            f"sha={cert.terms_sha256[:12]} | prefix={cert.terms[:5]}"
        )
    excess_u = computed_certs["lambda2_primes"]["excess_units_M350"]
    print(
        f"  [EXACT] M=300 vs M=350 excess = {excess_u:.6f} > 1 (sharp +2*2^-M bracket)."
    )

    for key, entry in computed_certs["z_cyc_algebraic"].items():
        cert = ExpansionCertificate.from_dict(entry["certificate"])
        print(
            f"  [CERT]  |Z_cyc^({entry['d']})|={entry['expression']:<15}: {len(cert.terms):3d} CF terms | "
            f"sha={cert.terms_sha256[:12]} | prefix={cert.terms[:6]}"
        )

    assert CERT_JSON_PATH.is_file(), (
        f"Missing committed certificates JSON: {CERT_JSON_PATH}"
    )
    committed = json.loads(CERT_JSON_PATH.read_text(encoding="utf-8"))
    for algo, raw_live in computed_certs["lambda2_primes"]["certificates"].items():
        c_live = ExpansionCertificate.from_dict(raw_live)
        c_comm = ExpansionCertificate.from_dict(
            committed["lambda2_primes"]["certificates"][algo]
        )
        assert verify_certificate(c_comm, strict_maximal=True).ok
        assert c_comm.terms == c_live.terms
        assert c_comm.terms_sha256 == c_live.terms_sha256
        assert c_comm.interval_sha256 == c_live.interval_sha256
    for key, entry_live in computed_certs["z_cyc_algebraic"].items():
        c_live = ExpansionCertificate.from_dict(entry_live["certificate"])
        c_comm = ExpansionCertificate.from_dict(
            committed["z_cyc_algebraic"][key]["certificate"]
        )
        assert verify_certificate(c_comm, strict_maximal=True).ok
        assert c_comm.terms == c_live.terms
        assert c_comm.terms_sha256 == c_live.terms_sha256
        assert c_comm.interval_sha256 == c_live.interval_sha256
    _assert_readme_sha256(CERT_JSON_PATH)
    print(
        f"  [EXACT] All 8 committed certificates in {CERT_JSON_PATH.name} match default & stdlib bit-for-bit."
    )


# ---------------------------------------------------------------------------
# PART II: Theorems 5, 6, Proposition (Z_cyc closed form), and Theorem 7
# ---------------------------------------------------------------------------


def poly_P_d_coeffs(d: int) -> list[Fraction]:
    """Exact coefficients [c_0, ..., c_{d-1}] of P_d(k)."""
    coeffs = [Fraction(d - 1, 2 * (d + 1))]
    for m in range(1, d):
        coeffs.append(Fraction(d - m, d + 1) * math.comb(d + 1, m))
    return coeffs


def eval_poly_frac(coeffs: list[Fraction], k: int) -> Fraction:
    val = Fraction(0)
    for c in reversed(coeffs):
        val = val * k + c
    return val


def verify_theorem5_block_polynomial() -> None:
    """Verify Theorem 5: exact P_d(k) and cumulative phase Phi_d(m) = sum k^d - m^{d+1}/(d+1) - m/2."""
    print("\n" + "=" * 74)
    print("[THEOREM 5] Exact Block Polynomial P_d(k) & Cumulative Phase Congruence")
    print("=" * 74)

    for d in range(2, 21):
        coeffs = poly_P_d_coeffs(d)
        for k in range(2 * d + 1):
            p_poly = eval_poly_frac(coeffs, k)
            p_int = (
                Fraction(d, d + 1) * ((k + 1) ** (d + 1) - k ** (d + 1))
                - k * ((k + 1) ** d - k**d)
                - Fraction(1, 2)
            )
            assert p_poly == p_int, f"P_d mismatch at d={d}, k={k}"
        phi_acc = Fraction(0)
        pow_acc = 0
        for m in range(1, 4 * (d + 1) + 1):
            phi_acc += eval_poly_frac(coeffs, m - 1)
            pow_acc += m**d
            exact_rhs = (
                Fraction(pow_acc) - Fraction(m ** (d + 1), d + 1) - Fraction(m, 2)
            )
            assert phi_acc == exact_rhs, f"Phi_d exact mismatch at d={d}, m={m}"
            assert frac_mod1(phi_acc) == frac_mod1(
                Fraction(-(m ** (d + 1)), d + 1) - Fraction(m, 2)
            )
    print("  [EXACT] Block polynomial P_d(k) and exact Faulhaber-telescoping identity")
    print(
        "          Phi_d(m) = sum_{j=1}^m j^d - m^{d+1}/(d+1) - m/2 verified for all 2 <= d <= 20."
    )


def verify_theorem6_trichotomy_and_polygons() -> dict[int, float]:
    """Verify Theorem 6, unconditional odd-d non-vanishing CRT/LTE factors (d <= 2001), and polygons d=2..5."""
    print("\n" + "=" * 74)
    print("[THEOREM 6] Complete Symmetry Trichotomy & Closed-Form Z_cyc Families")
    print("=" * 74)

    def phi_mod1(d: int, m: int) -> Fraction:
        n = d + 1
        return frac_mod1(Fraction(-(m**n), n) - Fraction(m, 2))

    even_stars = 0
    even_regular = 0
    odd_beams = 0
    for d in range(2, 61):
        n = d + 1
        R = radical(n)
        if d % 2 == 0:
            pred_M = 2 * R
        elif n % 4 == 2:
            pred_M = R // 2
        else:
            pred_M = R

        actual_M = None
        for M in range(1, 2 * n + 1):
            if (2 * n) % M != 0:
                continue
            if all(phi_mod1(d, m + M) == phi_mod1(d, m) for m in range(2 * n)):
                actual_M = M
                break
        assert actual_M == pred_M, f"M_d mismatch at d={d}: {actual_M} != {pred_M}"

        phis = [phi_mod1(d, m) for m in range(actual_M)]
        z_cyc = sum(cmath.exp(2j * math.pi * float(p)) for p in phis)

        if d % 2 == 0:
            for m in range(R):
                assert phi_mod1(d, m + R) == frac_mod1(phi_mod1(d, m) + Fraction(1, 2))
            assert abs(z_cyc) < 1e-11
            even_stars += 1
            is_prime_n = (
                len(prime_power_factors(n)) == 1 and prime_power_factors(n)[0][1] == 1
            )
            step = Fraction(d - 1, 2 * n)
            is_const = all(
                phi_mod1(d, m) == frac_mod1(m * step) for m in range(actual_M)
            )
            assert is_const == is_prime_n
            if is_const:
                even_regular += 1
        else:
            s_full = sum(
                cmath.exp(2j * math.pi * float(phi_mod1(d, m))) for m in range(n)
            )
            assert abs(s_full - (n / actual_M) * z_cyc) < 1e-9
            a = 0
            u = n
            while u % 2 == 0:
                u //= 2
                a += 1
            alpha = pow(u, -1, 1 << a)
            s_even = (1 << (a - 1)) * (
                1.0 - cmath.exp(-2j * math.pi * alpha / (1 << a))
            )
            prod_factor = s_even
            for q, e in prime_power_factors(u):
                qe = q**e
                gamma = pow(n // qe, -1, qe)
                s_q = sum(
                    cmath.exp(-2j * math.pi * gamma * pow(y, n, qe) / qe)
                    for y in range(qe)
                )
                prod_factor *= s_q
            assert abs(s_full - prod_factor) < 1e-9
            assert abs(z_cyc) > 0.05
            odd_beams += 1

    # Verify non-vanishing |Z_cyc| > 0, CRT factorization, and LTE local factors
    # L_q = q^{e-1}(1 + k_q * eta_q) for all odd 3 <= d <= 2001
    min_abs_z = 1e9
    min_d = -1
    local_factors_checked = 0
    min_local_inner = 1e9
    min_local_info = (-1, -1, -1, -1)
    for d in range(3, 2002, 2):
        n = d + 1
        R = radical(n)
        M_d = R // 2 if n % 4 == 2 else R
        z_cyc = sum(
            cmath.exp(2j * math.pi * ((-(pow(m, n, 2 * n) / n) - m / 2.0) % 1.0))
            for m in range(M_d)
        )
        az = abs(z_cyc)
        a_max = n.bit_length() - 1
        dyn_thresh = 2.0 * math.sin(math.pi / (1 << a_max))
        assert az >= dyn_thresh * (1.0 - 1e-11), (
            f"|Z_cyc| below 2*sin(pi/2^{a_max}) at odd d={d}: {az} < {dyn_thresh}"
        )
        if az < min_abs_z:
            min_abs_z = az
            min_d = d

        a = 0
        u = n
        while u % 2 == 0:
            u //= 2
            a += 1
        alpha = pow(u, -1, 1 << a)
        s_even = (1 << (a - 1)) * (1.0 - cmath.exp(-2j * math.pi * alpha / (1 << a)))
        assert abs(s_even) > 1e-9
        prod_crt = s_even
        for q, e in prime_power_factors(u):
            qe = q**e
            gamma = pow(n // qe, -1, qe)
            for y in range(qe):
                if y % q == 0:
                    assert pow(y, n, qe) == 0
                else:
                    assert pow(y, n, qe) == pow(y % q, n, qe)
            kq = math.gcd(n, q - 1)
            assert kq >= 2 and kq % 2 == 0
            im_counts: dict[int, int] = {}
            for y in range(1, q):
                w = pow(y, n, qe)
                im_counts[w] = im_counts.get(w, 0) + 1
            assert len(im_counts) * kq == q - 1
            assert all(cnt == kq for cnt in im_counts.values())
            eta_q = sum(
                cmath.exp(-2j * math.pi * ((gamma * w) % qe) / qe) for w in im_counts
            )
            inner = 1.0 + kq * eta_q
            abs_inner = abs(inner)
            assert abs_inner > 0.01, (
                f"Local factor |1+k_q*eta_q| collapsed at d={d}, q={q}: {abs_inner}"
            )
            if abs_inner < min_local_inner:
                min_local_inner = abs_inner
                min_local_info = (d, q, e, kq)
            lq_direct = sum(
                cmath.exp(-2j * math.pi * ((gamma * pow(y, n, qe)) % qe) / qe)
                for y in range(qe)
            )
            lq_lte = (q ** (e - 1)) * inner
            assert abs(lq_direct - lq_lte) < 1e-9
            prod_crt *= lq_lte
            local_factors_checked += 1
        z_crt = (M_d / n) * prod_crt
        assert abs(z_cyc - z_crt) < 1e-8, f"CRT product mismatch at d={d}"
    assert min_d == 1023 and abs(min_abs_z - 2.0 * math.sin(math.pi / 1024.0)) < 1e-12

    # Verify infinite family 1: n = 2*q (q odd prime, d = 2q-1) -> |Z_cyc| = sqrt(q)
    gauss_checked = 0
    for q in range(3, 252, 2):
        if not is_prime(q):
            continue
        d = 2 * q - 1
        n = 2 * q
        inv2 = (q + 1) // 2
        for m in range(q):
            assert phi_mod1(d, m) == frac_mod1(Fraction(-inv2 * m * m, q))
        z_gauss = sum(
            cmath.exp(-2j * math.pi * ((inv2 * m * m) % q) / q) for m in range(q)
        )
        assert abs(abs(z_gauss) - math.sqrt(q)) < 1e-10
        gauss_checked += 1

    # Verify infinite family 2: n = 2^a (a >= 2, d = 2^a - 1) -> Z_cyc = 1 - exp(-2pi i / 2^a)
    pow2_checked = 0
    for a in range(2, 11):
        n = 1 << a
        d = n - 1
        assert phi_mod1(d, 0) == Fraction(0)
        assert phi_mod1(d, 1) == Fraction(1, 2) - Fraction(1, n)
        z_pow2 = 1.0 + cmath.exp(2j * math.pi * float(phi_mod1(d, 1)))
        z_closed = 1.0 - cmath.exp(-2j * math.pi / n)
        assert abs(z_pow2 - z_closed) < 1e-12
        assert abs(abs(z_pow2) - 2.0 * math.sin(math.pi / n)) < 1e-12
        pow2_checked += 1

    # Verify Carmichael exception d = 560 (n = 561 = 3*11*17)
    d_carm = 560
    n_carm = 561
    step_carm = Fraction(d_carm - 1, 2 * n_carm)
    for m in range(1, n_carm + 1):
        assert pow(m, n_carm, n_carm) == m % n_carm
        assert frac_mod1(
            Fraction(-pow(m, n_carm, n_carm), n_carm) - Fraction(m, 2)
        ) == frac_mod1(m * step_carm)

    print(
        "  [EXACT] Closed-form minimal period M_d and trichotomy verified for all 2 <= d <= 60:"
    )
    print(
        f"          {even_stars} even stars ({even_regular} regular prime stars, Z_cyc=0), {odd_beams} odd beams."
    )
    print(
        f"  [EXACT] Closed-form Z_cyc verified on {gauss_checked} odd primes q<=251 (|Z|=sqrt(q)) "
        f"and {pow2_checked} powers 2^a<=1024 (|Z|=2sin(pi/2^a));"
    )
    print(
        f"          |Z_cyc| >= 2*sin(pi/2^floor(log2(d+1))) verified for all odd 3<=d<=2001 "
        f"(min={min_abs_z:.6f} at d={min_d}=2^10-1);"
    )
    print(
        f"          CRT + LTE L_q = q^(e-1)*(1+k_q*eta_q) verified across {local_factors_checked} odd local factors "
        f"(min |1+k_q*eta_q|={min_local_inner:.6f} at d={min_local_info[0]}, q={min_local_info[1]}, k_q={min_local_info[3]})."
    )

    # Actual unit-step polygons for d = 2, 3, 4, 5
    configs = [
        (2, 3721, 0.25, 6, 0.992),
        (3, 4913, 2.0 / 3.0, 4, 0.999),
        (4, 14641, 0.375, 10, 0.999),
        (5, 16807, 0.6, 3, 1.000),
    ]
    c_dom_out: dict[int, float] = {}
    for d, N, scale_exp, dom_harm, exp_c_dom in configs:
        inv_d = 1.0 / d
        k_max = iroot(N, d)
        pow_set = {k**d: k for k in range(1, k_max + 2)}
        theta = 0.0
        z = 0.0 + 0.0j
        arm_angles: list[float] = []
        z_pts: list[complex] = [z]
        cur_k = 1
        next_kd = 2**d
        for j in range(1, N + 1):
            if j == next_kd:
                cur_k += 1
                next_kd = (cur_k + 1) ** d
            if j in pow_set:
                u_j = 0.0
            else:
                u_j = (j**inv_d) - cur_k
                if u_j < 0.0:
                    u_j = 0.0
                elif u_j >= 1.0:
                    u_j = 1.0 - 1e-16
            theta += u_j
            if j in pow_set:
                arm_angles.append(2.0 * math.pi * (theta % 1.0))
            rad = 2.0 * math.pi * (theta % 1.0)
            z += complex(math.cos(rad), math.sin(rad))
            z_pts.append(z)
        tail_ang = arm_angles[1:] if len(arm_angles) > 4 else arm_angles
        c_dom = abs(sum(cmath.exp(-1j * dom_harm * a) for a in tail_ang)) / len(
            tail_ang
        )
        assert round(c_dom, 3) == exp_c_dom, (
            f"C_{dom_harm}^arm mismatch for d={d}: {c_dom}"
        )
        c_dom_out[d] = round(c_dom, 3)
        mean_z = sum(z_pts) / len(z_pts)
        max_r = max(abs(pt - mean_z) for pt in z_pts)
        ratio = max_r / (N**scale_exp)
        print(
            f"  [EMP]   Polygon d={d} (N={N:>5}, k_max={k_max:>2}): "
            f"C_{dom_harm}^arm={c_dom:.5f}, |Z|={abs(z):7.2f}, R/N^{scale_exp:.3f}={ratio:.4f}."
        )
    return c_dom_out


def zeta_neg_inv_d_stdlib(d: int, M: int = 50) -> Decimal:
    """Compute zeta(-1/d) to >20 decimal digits via pure-stdlib Decimal Euler-Maclaurin."""
    B_even = (
        (2, Fraction(1, 6)),
        (4, Fraction(-1, 30)),
        (6, Fraction(1, 42)),
        (8, Fraction(-1, 30)),
        (10, Fraction(5, 66)),
    )
    with localcontext() as ctx:
        ctx.prec = 40
        s = Decimal(-1) / Decimal(d)
        inv_d = Decimal(1) / Decimal(d)
        Md = Decimal(M)
        tot = sum(Decimal(j) ** inv_d for j in range(1, M + 1))
        val = (
            tot
            - (Md ** (Decimal(1) + inv_d)) / (Decimal(1) + inv_d)
            - Decimal("0.5") * (Md**inv_d)
        )
        for two_r, B in B_even:
            falling = Decimal(1)
            for i in range(two_r - 1):
                falling *= s + Decimal(i)
            coeff = Decimal(B.numerator) / Decimal(
                B.denominator * math.factorial(two_r)
            )
            val += coeff * falling * (Md ** (inv_d - Decimal(two_r - 1)))
        return +val


def verify_theorem7_euler_maclaurin_and_zeta_lock(
    c_dom_out: dict[int, float],
) -> tuple[list[dict[str, Any]], dict[str, dict[str, float]]]:
    """Verify Theorem 7: O(k^{-d}) Euler-Maclaurin error and zeta(-1/d) table assertions."""
    print("\n" + "=" * 74)
    print("[THEOREM 7] Exact O(k^{-d}) Error & Riemann Zeta(-1/d) Phase-Lock")
    print("=" * 74)

    zeta_refs = {
        2: Decimal("-0.20788622497735456602"),
        3: Decimal("-0.27734304784012952698"),
        4: Decimal("-0.32045126422857728279"),
        5: Decimal("-0.34966628059831413714"),
        6: Decimal("-0.37073765720476201404"),
        7: Decimal("-0.38664273176530440937"),
        8: Decimal("-0.39906966894504503551"),
        560: Decimal("-0.49836223155516462171"),
    }
    table_zeta_6d = {
        2: "-0.207886",
        3: "-0.277343",
        4: "-0.320451",
        5: "-0.349666",
        6: "-0.370738",
        7: "-0.386643",
        8: "-0.399070",
        560: "-0.498362",
    }
    table_md = {2: 6, 3: 2, 4: 10, 5: 3, 6: 14, 7: 2, 8: 6, 560: 1122}
    table_zcyc_str = {
        2: "0",
        3: "sqrt(2)",
        4: "0",
        5: "sqrt(3)",
        6: "0",
        7: "sqrt(2-sqrt(2))",
        8: "0",
        560: "0",
    }

    tab_stars_rows: list[dict[str, Any]] = []
    with localcontext() as ctx:
        ctx.prec = 35
        for d in (2, 3, 4, 5, 6, 7, 8, 560):
            z_val = zeta_neg_inv_d_stdlib(d, M=50)
            z_chk = zeta_neg_inv_d_stdlib(d, M=100)
            assert abs(z_val - z_chk) < Decimal("1e-20"), (
                f"M=50/100 convergence failed for d={d}"
            )
            assert abs(z_val - zeta_refs[d]) < Decimal("1e-18"), (
                f"zeta(-1/{d}) mismatch"
            )
            z_6d = f"{z_val:.6f}"
            assert z_6d == table_zeta_6d[d], (
                f"6-decimal table mismatch for d={d}: {z_6d}"
            )
            tab_stars_rows.append(
                {
                    "d": d,
                    "M_d": table_md[d],
                    "abs_z_cyc": table_zcyc_str[d],
                    "c_dom_arm": c_dom_out.get(d),
                    "zeta_neg_inv_d_20d": f"{z_val:.20f}",
                    "zeta_neg_inv_d_6d": z_6d,
                }
            )
        print(
            "  [EXACT] All 8 tab:stars zeta(-1/d) entries (d=2..8, 560) verified to 20 digits and 6-decimal rounding."
        )

        direct_m_max = {2: 20, 3: 10, 4: 6, 5: 4}
        thm7_checks: dict[str, dict[str, float]] = {}
        for d, m_lim in direct_m_max.items():
            coeffs = poly_P_d_coeffs(d)
            inv_d = Decimal(1) / Decimal(d)
            z_val = zeta_neg_inv_d_stdlib(d, M=50)
            p0 = Decimal(d - 1) / Decimal(2 * (d + 1))
            c_inf = z_val + p0

            cum_eps = Decimal(0)
            last_ratio_b2 = 0.0
            last_ratio_b4 = 0.0
            for k in range(1, m_lim + 1):
                a = k**d
                b_end = (k + 1) ** d
                s_dir = sum(Decimal(j) ** inv_d - Decimal(k) for j in range(a, b_end))
                p_frac = eval_poly_frac(coeffs, k)
                p_dec = Decimal(p_frac.numerator) / Decimal(p_frac.denominator)
                eps = s_dir - p_dec
                cum_eps += eps

                e_b2 = (Decimal(1) / Decimal(12 * d)) * (
                    Decimal(k + 1) ** (1 - d) - Decimal(k) ** (1 - d)
                )
                c3 = inv_d * (inv_d - 1) * (inv_d - 2)
                e_b4 = (
                    (Decimal(-1) / Decimal(720))
                    * c3
                    * (Decimal(k + 1) ** (1 - 3 * d) - Decimal(k) ** (1 - 3 * d))
                )
                last_ratio_b2 = float(eps / e_b2)
                last_ratio_b4 = float((eps - e_b2) / e_b4)

            m_next = m_lim + 1
            pred_cum = c_inf + (Decimal(1) / Decimal(12 * d)) * (
                Decimal(m_next) ** (1 - d)
            )
            s_d = Decimal(-1) / Decimal(d)
            pred_b4_res = (s_d * (s_d + 1) * (s_d + 2) / Decimal(720)) * (
                Decimal(m_next) ** (1 - 3 * d)
            )
            lock_res = cum_eps - pred_cum
            ratio_lock_b4 = float(lock_res / pred_b4_res)
            assert abs(last_ratio_b2 - 1.0) < 0.01
            assert 0.90 <= last_ratio_b4 <= 1.01
            assert 0.95 <= ratio_lock_b4 <= 1.01

            phi_m = sum(eval_poly_frac(coeffs, k) for k in range(m_next))
            phi_m_dec = Decimal(phi_m.numerator) / Decimal(phi_m.denominator)
            direct_total = sum(
                Decimal(j) ** inv_d - Decimal(iroot(j, d)) for j in range(1, m_next**d)
            )
            assert abs(
                direct_total
                - (
                    phi_m_dec
                    + z_val
                    + (Decimal(1) / Decimal(12 * d)) * (Decimal(m_next) ** (1 - d))
                    + lock_res
                )
            ) < Decimal("1e-28")

            thm7_checks[f"d{d}"] = {
                "m": m_next,
                "eps_over_B2": round(last_ratio_b2, 8),
                "eps_rem_over_B4": round(last_ratio_b4, 6),
                "lock_residual": float(f"{float(lock_res):.4e}"),
                "res_over_B4": round(ratio_lock_b4, 6),
            }
            print(
                f"  [EXACT] d={d} (m={m_next:2d}): zeta(-1/{d})={str(z_val)[:14]} | "
                f"eps/E_B2={last_ratio_b2:.8f} | (eps-B2)/B4={last_ratio_b4:.6f} | "
                f"lock_res={float(lock_res):+.3e} (res/B4={ratio_lock_b4:.5f})."
            )
    return tab_stars_rows, thm7_checks


def build_data_manifest(
    trap_info: dict[str, float],
    tab_sigmadelta: list[dict[str, Any]],
    welch_b1: dict[str, dict[str, Any]],
    welch_b2: dict[str, dict[str, Any]],
    exact_certs: dict[str, Any],
    tab_stars: list[dict[str, Any]],
    thm7_checks: dict[str, dict[str, float]],
) -> dict[str, Any]:
    """Assemble deterministic data provenance manifest with canonical SHA-256."""
    payload: dict[str, Any] = {
        "schema_version": 2,
        "seed": SEED,
        "sigmadelta_params": {
            "N": SIGMADELTA_N,
            "N_fft": SIGMADELTA_FFT_N,
            "L_window": SIGMADELTA_L,
            "R_nonoverlapping": SIGMADELTA_R,
            "n_bins": 20,
            "r0": 0.0,
        },
        "float64_trap": trap_info,
        "exact_100k_chains": exact_certs,
        "tab_sigmadelta": tab_sigmadelta,
        "welch_psd_b1": welch_b1,
        "welch_psd_b2": welch_b2,
        "tab_stars": tab_stars,
        "theorem7_checks": thm7_checks,
    }
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode(
        "utf-8"
    )
    payload["manifest_sha256"] = hashlib.sha256(canonical).hexdigest()
    return payload


def verify_tex_and_readme_sync(
    rows: list[dict[str, Any]], welch_b2: dict[str, dict[str, Any]]
) -> None:
    """Assert Table 1, Welch b=2 curve/annotations, and README PDF artifact note stay in sync."""
    tex_text = TEX_PATH.read_text(encoding="utf-8")
    for row in rows:
        if row["rho1_c"] < 0:
            r1c_str = f"$-{abs(row['rho1_c']):.4f}$"
        else:
            r1c_str = f"$+{row['rho1_c']:.4f}$"
        assert r1c_str in tex_text, (
            f"TeX missing Table 1 rho1(c) {r1c_str} for {row['input']} b={row['b']}"
        )
        r2_str = f"${row['psd_r2']:.4f}$"
        assert r2_str in tex_text, (
            f"TeX missing Table 1 PSD R2 {r2_str} for {row['input']} b={row['b']}"
        )
    w_sp2 = welch_b2["sqrt(p_k)"]
    assert f"R^2_{{\\log}} = {w_sp2['r2_log']:.6f}" in tex_text
    assert f"\\alpha={w_sp2['alpha']:.4f}" in tex_text
    for pt in w_sp2["bins"]:
        coord = f"({pt['omega']:.6g},{pt['s_emp']:.7g})"
        assert coord in tex_text, f"TeX Welch b=2 missing coordinate {coord}"

    readme_text = README_PATH.read_text(encoding="utf-8")
    assert "build artifact (not committed; hash depends on TeX distribution)" in readme_text
    _assert_readme_sha256(EXACT_CHAINS_JSON_PATH)


def verify_manifest(live_manifest: dict[str, Any]) -> None:
    """Verify committed paper9_data_manifest.json matches live computation, SHA-256, and README."""
    assert MANIFEST_JSON_PATH.is_file(), f"Missing manifest: {MANIFEST_JSON_PATH}"
    committed = json.loads(MANIFEST_JSON_PATH.read_text(encoding="utf-8"))
    check_copy = {k: v for k, v in committed.items() if k != "manifest_sha256"}
    recomputed_sha = hashlib.sha256(
        json.dumps(check_copy, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    assert committed["manifest_sha256"] == recomputed_sha
    assert committed == live_manifest, "Data manifest mismatch vs committed JSON!"
    file_sha = _assert_readme_sha256(MANIFEST_JSON_PATH)
    print(
        f"  [EXACT] Committed {MANIFEST_JSON_PATH.name} & README sha256 verified "
        f"(content={recomputed_sha[:12]}..., file={file_sha[:12]}...)."
    )


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Verify Paper 9 theorems, data, and ceexp certificates."
    )
    parser.add_argument(
        "--write-artifacts",
        action="store_true",
        help="Write/refresh paper9_certificates.json and paper9_data_manifest.json before verifying.",
    )
    parser.add_argument(
        "--recompute-exact",
        action="store_true",
        help="Recompute all 4 full N=100,000 exact fixed-point chains from scratch (fast with gmpy2).",
    )
    args = parser.parse_args(argv)

    t0 = time.perf_counter()
    print("Paper 9 Self-Contained Verification Suite (stdlib + ceexp)")

    verify_theorem1_duality_and_injectivity()
    trap_info, sd_rows, welch_b1, welch_b2, exact_certs = compute_sigmadelta_table_data(
        recompute_exact=args.recompute_exact
    )
    verify_theorem2_and_theorem3(trap_info, sd_rows, welch_b1, welch_b2)

    computed_certs = compute_ceexp_certificates()
    if args.write_artifacts:
        CERT_JSON_PATH.write_text(
            json.dumps(computed_certs, sort_keys=True, indent=2) + "\n",
            encoding="utf-8",
        )
    verify_proposition4_and_algebraic_certs(computed_certs)

    verify_theorem5_block_polynomial()
    c_dom_out = verify_theorem6_trichotomy_and_polygons()
    tab_stars_rows, thm7_checks = verify_theorem7_euler_maclaurin_and_zeta_lock(
        c_dom_out
    )

    manifest = build_data_manifest(
        trap_info,
        sd_rows,
        welch_b1,
        welch_b2,
        exact_certs,
        tab_stars_rows,
        thm7_checks,
    )
    if args.write_artifacts:
        MANIFEST_JSON_PATH.write_text(
            json.dumps(manifest, sort_keys=True, indent=2) + "\n",
            encoding="utf-8",
        )
    verify_manifest(manifest)
    verify_tex_and_readme_sync(sd_rows, welch_b2)

    elapsed = time.perf_counter() - t0
    print("\n" + "=" * 74)
    print(f"ALL PAPER 9 EXACT & EMPIRICAL CHECKS PASSED in {elapsed:.2f}s.")
    print("=" * 74)


if __name__ == "__main__":
    main()
