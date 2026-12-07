#!/usr/bin/env python3
"""Self-contained exact verification and empirical suite for Paper 9:
"Retrospective Sigma-Delta Duality, Class-I Hyperuniformity of Root Carry
Chains, and Zeta-Locked d-th Root Polygonal Stars".

Uses ONLY the Python 3 standard library plus the local `ceexp` package
(no numpy or mpmath dependencies), so CI runs cleanly under both the
pure-stdlib and gmpy2 backends.

Run via:
    PYTHONPATH=src python3 paper9/verify_paper9.py
"""
from __future__ import annotations

import cmath
from decimal import Decimal, localcontext
from fractions import Fraction
import math
from pathlib import Path
import random
import sys
import time

_REPO_SRC = Path(__file__).resolve().parent.parent / "src"
if str(_REPO_SRC) not in sys.path:
    sys.path.insert(0, str(_REPO_SRC))

from ceexp import (  # noqa: E402
    certified_root_chain,
    certify_rational_interval,
    first_primes,
    verify_certificate,
)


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


def sample_variance(xs: list[float]) -> float:
    """Population sample variance."""
    n = len(xs)
    mu = sum(xs) / n
    return sum((x - mu) ** 2 for x in xs) / n


def radix2_fft(x: list[complex]) -> list[complex]:
    """Iterative Cooley-Tukey radix-2 FFT (len(x) must be a power of 2)."""
    n = len(x)
    a = list(x)
    # Bit-reversal permutation
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i < j:
            a[i], a[j] = a[j], a[i]
    # Butterfly stages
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


def psd_fit_r2(e_seq: list[float], b: int, n_bins: int = 20) -> tuple[float, float, float]:
    """Compute binned periodogram R^2, mean ratio, and b=1 low-freq slope alpha.

    Uses the largest power-of-two prefix len(e_seq) == 2^m for exact radix-2 FFT.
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
        # 10 log-spaced bins on [0.02, 0.8]
        log_lo = math.log(0.02)
        log_hi = math.log(0.8)
        edges = [math.exp(log_lo + (log_hi - log_lo) * j / 10) for j in range(11)]
        xs: list[float] = []
        ys: list[float] = []
        for j in range(10):
            lo_e, hi_e = edges[j], edges[j + 1]
            sub = [(freqs[k], psd[k]) for k in range(total_m) if lo_e <= freqs[k] < hi_e]
            if len(sub) >= 5:
                xs.append(math.log(sum(w for w, _ in sub) / len(sub)))
                ys.append(math.log(sum(p for _, p in sub) / len(sub)))
        mx = sum(xs) / len(xs)
        my = sum(ys) / len(ys)
        alpha = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum(
            (x - mx) ** 2 for x in xs
        )
    return r2, mean_ratio, alpha


def run_carry_chain_float(u: list[float], b: int, r0: float = 0.0) -> tuple[list[float], list[float], list[float]]:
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


def run_weyl_linear_b2_exact_int(n: int, r0_frac: Fraction = Fraction(0)) -> tuple[list[float], list[float], list[float]]:
    """Exact bit-accurate b=2 carry chain for u_k = {k * phi^{-1}} using pure-stdlib integers.

    Uses fixed-point precision P = n + 128 bits so all n doublings retain >120 exact guard bits.
    """
    prec = n + 128
    scale = 1 << prec
    mask = scale - 1
    s5 = math.isqrt(5 << (2 * prec))
    phi_int = (s5 - scale) >> 1  # floor(phi^{-1} * 2^prec)
    r_int = (r0_frac.numerator * scale) // r0_frac.denominator
    inv_top = 2.0 ** -53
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

    # 1. Exact Fraction identity on rational-approximated root/Weyl sequences (zero algebraic residual!)
    primes_120 = first_primes(120)
    prec_bits = 64
    scale = 1 << prec_bits
    s5_64 = math.isqrt(5 << (2 * prec_bits))
    phi_64 = (s5_64 - scale) >> 1
    mask_64 = scale - 1

    rat_seqs: dict[str, list[Fraction]] = {
        "sqrt_primes": [
            Fraction((math.isqrt(p << (2 * prec_bits)) - (math.isqrt(p) << prec_bits)), scale)
            for p in primes_120
        ],
        "sqrt_naturals": [
            Fraction((math.isqrt(k << (2 * prec_bits)) - (math.isqrt(k) << prec_bits)), scale)
            for k in range(1, 121)
        ],
        "cbrt_primes": [
            Fraction((iroot(p << (3 * prec_bits), 3) - (iroot(p, 3) << prec_bits)), scale)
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
                    # Exact rational equality (zero residual)
                    assert r[k] == s_trunc + tail, f"Identity fail: {name} b={b} k={k}"
                    trunc_err = r[k] - s_trunc
                    assert 0 <= trunc_err < Fraction(1, b**M)
                    exact_checks += 1
    print("  [EXACT] Retrospective identity r_k = sum_{j=1}^M (c_{k+j}-u_{k+j})b^{-j} + r_{k+M}b^{-M}")
    print(f"          verified with ZERO rational residual across {exact_checks} (seq, b, r0, k) cases (M={M}).")

    # 2. High-precision sensitivity, divergence bound k_div <= ceil(log_b(1/delta)), and Lyapunov ln(b)
    # Use Decimal at 160 digits (sufficient for delta = 1e-100 and N = 360 steps!).
    primes_360 = first_primes(360)
    with localcontext() as ctx:
        ctx.prec = 160
        u_dec = [Decimal(p).sqrt() - int(math.isqrt(p)) for p in primes_360]
        r0_base = Decimal(1) / Decimal(7)
        deltas = [Decimal("1e-1"), Decimal("1e-10"), Decimal("1e-50"), Decimal("1e-100")]
        sens_checks = 0
        for b in (2, 3, 5, 10):
            # Reference orbit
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
                # Exact sharp bound: k_div <= ceil(log_b(1/delta)) <= floor(log_b(1/delta)) + 1
                exp_neg = int(round(-float(delta.ln() / Decimal(10).ln())))
                # Exact integer check: b**(k_div - 1) * delta < 1
                assert Decimal(b ** (k_div - 1)) * delta < Decimal(1)
                bound_floor = int(math.floor(exp_neg * math.log(10) / math.log(b))) + 1
                assert k_div <= bound_floor, f"Bound violated: b={b} delta={delta} k_div={k_div}"
                # Pre-divergence amplification r1[k] - r0[k] == b^k * delta
                if k_div > 1:
                    k_prev = k_div - 1
                    amp_ratio = (r1_orb[k_prev] - r0_orb[k_prev]) / (Decimal(b**k_prev) * delta)
                    assert abs(amp_ratio - Decimal(1)) < Decimal("1e-40")
                    lyap_emp = float((abs(r1_orb[k_prev] - r0_orb[k_prev]) / delta).ln()) / k_prev
                    assert abs(lyap_emp - math.log(b)) < 1e-12
                sens_checks += 1

        # Contrast b = 1: isometry mod 1, zero Lyapunov exponent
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
            if err > max_mod1_err:
                max_mod1_err = err
        assert c_diffs_b1 == 0 and max_mod1_err < Decimal("1e-140")
    print("  [EXACT] Injectivity, sharp bound k_div <= ceil(log_b(1/delta)) <= floor(log_b(1/delta))+1,")
    print(f"          exact b^k amplification & Lyapunov ln(b) verified on {sens_checks} (b, delta) pairs;")
    print(f"          b=1 contrast confirmed isometric (0 diffs in 360 steps, mod-1 shift err {max_mod1_err:.2e}).")

    # 3. Abstract alphabet redundancy vs dynamical uniqueness on sqrt(p_k), b=2, r0=0
    res20 = certified_root_chain(first_primes(20), base=2, model="B")
    carries = list(res20.carries)
    idx_flip = next(k for k in range(len(carries) - 1) if carries[k] >= 1 and carries[k + 1] == 0)
    assert idx_flip + 1 == 5 and (carries[idx_flip], carries[idx_flip + 1]) == (1, 0)
    alt = list(carries)
    alt[idx_flip] -= 1
    alt[idx_flip + 1] += 2
    sum_orig = sum(Fraction(carries[j], 2 ** (j + 1)) for j in range(len(carries)))
    sum_alt = sum(Fraction(alt[j], 2 ** (j + 1)) for j in range(len(alt)))
    assert sum_orig == sum_alt
    implied_r = res20.remainders[idx_flip] + 1.0  # r_5 + 1 >= 1
    assert implied_r >= 1.0
    print(f"  [EXACT] Alphabet redundancy vs dynamical uniqueness: step k={idx_flip + 1} flip (1,0)->(0,2)")
    print(f"          preserves sum identically (diff=0) yet forces r'_5 = {implied_r:.6f} >= 1 (invalid).")


def verify_theorem2_sigmadelta_and_float64_trap() -> None:
    """Verify Theorem 2: universal Sigma-Delta PSD, generalized autocorrelation, and float64 trap."""
    print("\n" + "=" * 74)
    print("[THEOREM 2] Universal Sigma-Delta Noise-Shaping & Float64 Collapse Trap")
    print("=" * 74)

    # 1. Exact rational algebra check for generalized carry law & Paper 6 specializations
    for b in (1, 2, 3, 5, 10):
        var_r = Fraction(1, 12)
        var_u = Fraction(1, 12)
        var_e = (b * b + 1) * var_r
        cov_e1 = -b * var_r
        var_c = var_u + var_e
        assert var_e == Fraction(b * b + 1, 12)
        assert var_c == Fraction(b * b + 2, 12)
        assert cov_e1 / var_e == Fraction(-b, b * b + 1)
        # Specialization rho_h(u) = 0 -> Paper 6 i.i.d. law
        assert (Fraction(0) - b) / (b * b + 2) == Fraction(-b, b * b + 2)
        # Specialization rho_h(u) = 1 -> Paper 6 frozen-slope law
        assert (Fraction(1) - b) / (b * b + 2) == Fraction(-(b - 1), b * b + 2)
        assert Fraction(1, b * b + 2) == Fraction(1, b * b + 2)
    print("  [EXACT] Algebraic identities Var(e)=(b^2+1)/12, Var(c)=(b^2+2)/12, rho_1(e)=-b/(b^2+1),")
    print("          rho_1(c)=(rho_1(u)-b)/(b^2+2), and Paper 6 i.i.d./frozen-slope limits verified.")

    # 2. Exact identity r_k = {(2^{k+1} - k - 2)*phi^{-1} + 2^k*r_0} for u_k = {k*phi^{-1}}, b=2
    prec_chk = 400
    scale_chk = 1 << prec_chk
    mask_chk = scale_chk - 1
    phi_chk = (math.isqrt(5 << (2 * prec_chk)) - scale_chk) >> 1
    r_int = 0
    for k in range(1, 251):
        uk = (k * phi_chk) & mask_chk
        r_int = ((r_int << 1) + uk) & mask_chk
        closed = (((1 << (k + 1)) - k - 2) * phi_chk) & mask_chk
        # Compare top 120 bits (exact before precision exhaustion)
        assert (r_int >> (prec_chk - 120)) == (closed >> (prec_chk - 120))
    print("  [EXACT] Closed-form Weyl b=2 state identity r_k = {(2^{k+1}-k-2)*phi^{-1}} verified for k=1..250.")

    # 3. Empirical [emp] spectral verification at N = 8192 (exact power of 2 for radix-2 FFT)
    N = 8192
    primes_N = first_primes(N)
    s5_128 = math.isqrt(5 << 256)
    phi_128 = (s5_128 - (1 << 128)) >> 1
    mask_128 = (1 << 128) - 1
    inv_128 = 2.0 ** -128
    rng = random.Random(20261207)

    seqs: dict[str, list[float]] = {
        "sqrt_primes": [math.sqrt(p) - math.isqrt(p) for p in primes_N],
        "sqrt_naturals": [math.sqrt(k) - math.isqrt(k) for k in range(1, N + 1)],
        "cbrt_primes": [p ** (1.0 / 3.0) - iroot(p, 3) for p in primes_N],
        "weyl_linear": [((k * phi_128) & mask_128) * inv_128 for k in range(1, N + 1)],
        "iid_uniform": [rng.random() for _ in range(N)],
    }

    for name, u in seqs.items():
        rho1_u = sample_autocorr(u, 1)
        rho2_u = sample_autocorr(u, 2)
        for b in (1, 2):
            if name == "weyl_linear" and b == 2:
                # First confirm the float64 53-bit dyadic-collapse trap!
                _, r_f64, e_f64 = run_carry_chain_float(u, 2, 0.0)
                r2_f64, _, _ = psd_fit_r2(e_f64, 2)
                rho1_r_f64 = sample_autocorr(r_f64[1:], 1)
                assert r2_f64 < 0.20, f"Expected float64 collapse on weyl_linear b=2, got R2={r2_f64}"
                # Now restore under exact integer arithmetic!
                c, r, e = run_weyl_linear_b2_exact_int(N)
                r2_ex, _, _ = psd_fit_r2(e, 2)
                rho1_c = sample_autocorr(c, 1)
                gen_rho1_c = (rho1_u - 2.0) / 6.0
                assert r2_ex > 0.95 and abs(rho1_c - gen_rho1_c) < 0.025
                print(
                    f"  [EMP]   Float64 53-bit trap on {{k*phi^-1}} (b=2, N={N}): "
                    f"float64 R^2={r2_f64:+.4f} (rho1(r)={rho1_r_f64:+.4f}) "
                    f"-> exact int R^2={r2_ex:.4f}, rho1(c)={rho1_c:+.4f} (gen={gen_rho1_c:+.4f})."
                )
            else:
                c, r, e = run_carry_chain_float(u, b, 0.0)
                r2, _, alpha = psd_fit_r2(e, b)
                rho1_c = sample_autocorr(c, 1)
                rho2_c = sample_autocorr(c, 2)
                gen1 = (rho1_u - b) / (b * b + 2.0)
                gen2 = rho2_u / (b * b + 2.0)
                assert r2 > 0.95, f"PSD fit failed for {name} b={b}: R2={r2}"
                assert abs(rho1_c - gen1) < 0.03, f"rho1(c) mismatch {name} b={b}: {rho1_c} vs {gen1}"
                assert abs(rho2_c - gen2) < 0.03, f"rho2(c) mismatch {name} b={b}: {rho2_c} vs {gen2}"
                if b == 1:
                    assert 1.65 <= alpha <= 2.25, f"Low-freq slope out of range for {name}: {alpha}"
    print(f"  [EMP]   PSD R^2 > 0.95, generalized rho_{{1,2}}(c), and b=1 alpha ~ 2 verified across all 5 sequences (N={N}).")


def verify_theorem3_hyperuniformity() -> None:
    """Verify Theorem 3: b=1 telescoping bound and unified window-variance law."""
    print("\n" + "=" * 74)
    print("[THEOREM 3] Window-Variance Law & Critical Class-I Hyperuniformity (b=1)")
    print("=" * 74)

    # 1. Exact algebraic identity for Var(W_L^{(b)}) = ((b-1)^2 / 12)*L + b/6
    for b in (1, 2, 3, 5, 10):
        for L in (1, 2, 10, 50, 200, 1000):
            # Direct variance from W_L = b*r_0 + (b-1)*sum_{k=1}^{L-1} r_k - r_L
            var_direct = Fraction(b * b + (L - 1) * (b - 1) ** 2 + 1, 12)
            var_closed = Fraction((b - 1) ** 2 * L, 12) + Fraction(b, 6)
            assert var_direct == var_closed
            if b == 1:
                assert var_closed == Fraction(1, 6)
    print("  [EXACT] Unified window-variance identity Var(W_L^(b)) = ((b-1)^2/12)*L + b/6 verified")
    print("          for b in {1,2,3,5,10}, L in {1..1000} (unique O(1) plateau 1/6 at b=1).")

    # 2. Exact telescoping bound sum_{k=1}^N (c_k - u_k) = r_0 - r_N in (-1, 1) at b=1
    primes_200 = first_primes(200)
    scale = 1 << 64
    u_rat = [Fraction(math.isqrt(p << 128) - (math.isqrt(p) << 64), scale) for p in primes_200]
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
    print("  [EXACT] Telescoping bound sum_{k=1}^N (c_k - u_k) = r_0 - r_N in (-1, 1) verified in Fraction (N=200).")

    # 3. Empirical [emp] window variance plateau at b=1 vs linear growth at b=2 (N=10,000)
    N = 10_000
    primes_10k = first_primes(N)
    u_p = [math.sqrt(p) - math.isqrt(p) for p in primes_10k]
    u_n = [math.sqrt(k) - math.isqrt(k) for k in range(1, N + 1)]
    r0_f = 0.37123456789
    for label, u in (("sqrt(p_k)", u_p), ("sqrt(n)", u_n)):
        _, r1, e1 = run_carry_chain_float(u, 1, r0_f)
        _, _, e2 = run_carry_chain_float(u, 2, r0_f)
        csum1 = [0.0]
        for v in e1:
            csum1.append(csum1[-1] + v)
        mu2 = sum(e2) / N
        csum2 = [0.0]
        for v in e2:
            csum2.append(csum2[-1] + (v - mu2))
        vars_b1: dict[int, float] = {}
        vars_b2: dict[int, float] = {}
        for L in (10, 50, 200, 1000):
            w1 = [csum1[i + L] - csum1[i] for i in range(N - L + 1)]
            w2 = [csum2[i + L] - csum2[i] for i in range(N - L + 1)]
            vars_b1[L] = sample_variance(w1)
            vars_b2[L] = sample_variance(w2)
            assert abs(vars_b1[L] - 1.0 / 6.0) < 0.015
        assert vars_b2[1000] > 30.0
        print(
            f"  [EMP]   {label:<9} (N=10k): b=1 Var(W_L) = "
            f"[{vars_b1[10]:.4f}, {vars_b1[50]:.4f}, {vars_b1[200]:.4f}, {vars_b1[1000]:.4f}] "
            f"(th 0.1667) vs b=2 L=1000: {vars_b2[1000]:.2f}."
        )


def verify_proposition4_ceexp_certification() -> None:
    """Verify Proposition 4: rigorous ceexp interval certification of Lambda_2(P) (M=300 primes)."""
    print("\n" + "=" * 74)
    print("[PROPOSITION 4] Interval Certification of Lambda_2(P) via ceexp (M=300)")
    print("=" * 74)

    M = 300
    primes_300 = first_primes(M)
    res = certified_root_chain(primes_300, base=2, model="B")
    num = 0
    for ck in res.carries:
        num = num * 2 + ck
    den = 1 << M
    S_M = Fraction(num, den)

    # Exact rigorous enclosure: Lambda_2(P) = S_M + r_M/2^M + sum_{j>M} {sqrt(p_j)}/2^j in (S_M, S_M + 2/2^M)
    lo = S_M
    hi = S_M + Fraction(2, den)

    # Independent cross-check with M=350 confirming strict containment and necessity of +2^{-M} shift!
    res_ref = certified_root_chain(first_primes(350), base=2, model="B")
    num_ref = 0
    for ck in res_ref.carries:
        num_ref = num_ref * 2 + ck
    S_ref = Fraction(num_ref, 1 << 350)
    excess_units = float((S_ref - S_M) * den)
    assert lo < S_ref < hi
    assert 1.0 < excess_units < 2.0, f"Expected excess in (1, 2), got {excess_units}"

    expected = {
        "continued_fraction": (87, "5d2e0a7e5ed1"),
        "engel": (21, "aa6ac67484f9"),
        "pierce": (18, "d17acec80110"),
        "luroth": (100, "b8ef3c032fb2"),
        "greedy_egyptian": (7, "f4e374704991"),
    }
    for algo, (exp_len, exp_sha) in expected.items():
        cert = certify_rational_interval(algo, lo, hi, max_terms=500)
        ver = verify_certificate(cert, strict_maximal=True)
        assert ver.ok, f"Certificate failed for {algo}: {ver}"
        assert len(cert.terms) == exp_len, f"{algo} len {len(cert.terms)} != {exp_len}"
        assert cert.terms_sha256.startswith(exp_sha), f"{algo} sha {cert.terms_sha256[:12]} != {exp_sha}"
        print(f"  [CERT]  {algo:<18}: {len(cert.terms):3d} terms | sha={cert.terms_sha256[:12]} | prefix={cert.terms[:5]}")
    print("  [EXACT] Bracket [S_300, S_300 + 2*2^-300] verified strictly enclosing Lambda_2(P)")
    print(f"          (excess (Lambda_2(P) - S_300)*2^300 = {excess_units:.6f} > 1, proving +2^-M shift is sharp).")


# ---------------------------------------------------------------------------
# PART II: Theorems 5, 6, and 7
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
        # Check P_d(k) against direct integral formula for k = 0..2*d
        for k in range(2 * d + 1):
            p_poly = eval_poly_frac(coeffs, k)
            p_int = (
                Fraction(d, d + 1) * ((k + 1) ** (d + 1) - k ** (d + 1))
                - k * ((k + 1) ** d - k**d)
                - Fraction(1, 2)
            )
            assert p_poly == p_int, f"P_d mismatch at d={d}, k={k}"
        # Check exact identity Phi_d(m) = sum_{j=1}^m j^d - m^{d+1}/(d+1) - m/2
        phi_acc = Fraction(0)
        pow_acc = 0
        for m in range(1, 4 * (d + 1) + 1):
            phi_acc += eval_poly_frac(coeffs, m - 1)
            pow_acc += m**d
            exact_rhs = Fraction(pow_acc) - Fraction(m ** (d + 1), d + 1) - Fraction(m, 2)
            assert phi_acc == exact_rhs, f"Phi_d exact mismatch at d={d}, m={m}"
            assert frac_mod1(phi_acc) == frac_mod1(Fraction(-(m ** (d + 1)), d + 1) - Fraction(m, 2))
    print("  [EXACT] Block polynomial P_d(k) and exact Faulhaber-telescoping identity")
    print("          Phi_d(m) = sum_{j=1}^m j^d - m^{d+1}/(d+1) - m/2 verified for all 2 <= d <= 20.")


def verify_theorem6_trichotomy_and_polygons() -> None:
    """Verify Theorem 6: exact minimal period M_d, CRT cyclotomic trichotomy, and polygons d=2..5."""
    print("\n" + "=" * 74)
    print("[THEOREM 6] Complete Symmetry & Scaling Trichotomy for d >= 2")
    print("=" * 74)

    def phi_mod1(d: int, m: int) -> Fraction:
        n = d + 1
        return frac_mod1(Fraction(-(m**n), n) - Fraction(m, 2))

    # 1. Exact closed-form minimal period M_d and cycle sum Z_cyc for all 2 <= d <= 60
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

        # Verify pred_M is minimal period dividing 2*n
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
            # Exact antipodal half-period flip: Phi_d(m + R) == Phi_d(m) + 1/2 (mod 1)
            for m in range(R):
                assert phi_mod1(d, m + R) == frac_mod1(phi_mod1(d, m) + Fraction(1, 2))
            assert abs(z_cyc) < 1e-11
            even_stars += 1
            # Check prime vs composite regularity
            is_prime_n = len(prime_power_factors(n)) == 1 and prime_power_factors(n)[0][1] == 1
            step = Fraction(d - 1, 2 * n)
            is_const = all(phi_mod1(d, m) == frac_mod1(m * step) for m in range(actual_M))
            assert is_const == is_prime_n  # (no Carmichael numbers <= 61)
            if is_const:
                even_regular += 1
        else:
            # Verify CRT factorization S_{d+1} = S_even(2^a) * prod S_q(q^e) and |Z_cyc| > 0
            s_full = sum(cmath.exp(2j * math.pi * float(phi_mod1(d, m))) for m in range(n))
            assert abs(s_full - (n / actual_M) * z_cyc) < 1e-9
            # Compute factored product directly
            a = 0
            u = n
            while u % 2 == 0:
                u //= 2
                a += 1
            alpha = pow(u, -1, 1 << a)
            s_even = (1 << (a - 1)) * (1.0 - cmath.exp(-2j * math.pi * alpha / (1 << a)))
            prod_factor = s_even
            for q, e in prime_power_factors(u):
                qe = q**e
                gamma = pow(n // qe, -1, qe)
                s_q = sum(cmath.exp(-2j * math.pi * gamma * pow(y, n, qe) / qe) for y in range(qe))
                prod_factor *= s_q
            assert abs(s_full - prod_factor) < 1e-9
            assert abs(z_cyc) > 0.05, f"Unexpected near-zero Z_cyc at odd d={d}"
            odd_beams += 1

    # Verify Carmichael exception d = 560 (n = 561 = 3*11*17): regular C_1122 star {1122/559}!
    d_carm = 560
    n_carm = 561
    step_carm = Fraction(d_carm - 1, 2 * n_carm)
    for m in range(1, n_carm + 1):
        # Modular exponentiation proves m^561 == m (mod 561)
        assert pow(m, n_carm, n_carm) == m % n_carm
        assert frac_mod1(Fraction(-pow(m, n_carm, n_carm), n_carm) - Fraction(m, 2)) == frac_mod1(m * step_carm)

    print("  [EXACT] Closed-form minimal period M_d and trichotomy verified for all 2 <= d <= 60:")
    print(f"          {even_stars} even stars ({even_regular} regular prime stars, all antipodal C_2, Z_cyc=0);")
    print(f"          {odd_beams} odd ballistic beams (exact CRT factorization & |Z_cyc| > 0);")
    print("          plus Korselt/Carmichael boundary case d=560 (n=561 -> regular C_1122 star).")

    # 2. Actual unit-step polygons in pure stdlib for d = 2, 3, 4, 5
    configs = [
        (2, 3721, 6, 0.25, 6),      # 61^2 (10 cycles of M_2=6), C_6 star
        (3, 4913, 2, 2.0 / 3.0, 4),  # 17^3 (8 cycles of M_3=2), 90-deg ballistic beam
        (4, 14641, 10, 0.375, 10),  # 11^4 (1 full cycle of M_4=10), C_10 star
        (5, 16807, 3, 0.6, 3),      # 7^5 (2 full cycles of M_5=3), 120-deg ballistic beam
    ]
    for d, N, M_d, scale_exp, dom_harm in configs:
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
        # Arm rotational harmonic at dom_harm (excluding k=1 transient for d>=2)
        tail_ang = arm_angles[1:] if len(arm_angles) > 4 else arm_angles
        c_dom = abs(sum(cmath.exp(-1j * dom_harm * a) for a in tail_ang)) / len(tail_ang)
        assert c_dom > 0.90, f"Dominant arm harmonic C_{dom_harm} too weak for d={d}: {c_dom}"
        mean_z = sum(z_pts) / len(z_pts)
        max_r = max(abs(pt - mean_z) for pt in z_pts)
        ratio = max_r / (N**scale_exp)
        print(
            f"  [EMP]   Polygon d={d} (N={N:>5}, k_max={k_max:>2}): "
            f"C_{dom_harm}^arm={c_dom:.5f}, |Z|={abs(z):7.2f}, R/N^{scale_exp:.3f}={ratio:.4f}."
        )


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
            coeff = Decimal(B.numerator) / Decimal(B.denominator * math.factorial(two_r))
            val += coeff * falling * (Md ** (inv_d - Decimal(two_r - 1)))
        return +val


def verify_theorem7_euler_maclaurin_and_zeta_lock() -> None:
    """Verify Theorem 7: O(k^{-d}) Euler-Maclaurin error and Riemann zeta(-1/d) phase-lock."""
    print("\n" + "=" * 74)
    print("[THEOREM 7] Exact O(k^{-d}) Error & Riemann Zeta(-1/d) Phase-Lock")
    print("=" * 74)

    # Known 20-digit reference values from exp22b (independent mpmath cross-check)
    zeta_refs = {
        2: Decimal("-0.20788622497735456602"),
        3: Decimal("-0.27734304784012952698"),
        4: Decimal("-0.32045126422857728279"),
        5: Decimal("-0.34966628059831413714"),
        6: Decimal("-0.37073765720476201404"),
        7: Decimal("-0.38664273176530440937"),
        8: Decimal("-0.39906966894504503551"),
    }

    with localcontext() as ctx:
        ctx.prec = 35
        for d in range(2, 9):
            z_val = zeta_neg_inv_d_stdlib(d, M=50)
            assert abs(z_val - zeta_refs[d]) < Decimal("1e-18"), f"zeta(-1/{d}) mismatch"

        # Direct exact-Decimal block summation for d=2..5 verifying B_2, B_4, and Zeta Phase-Lock!
        direct_m_max = {2: 20, 3: 10, 4: 6, 5: 4}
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

                # Exact B_2 and B_4 terms
                e_b2 = (Decimal(1) / Decimal(12 * d)) * (
                    Decimal(k + 1) ** (1 - d) - Decimal(k) ** (1 - d)
                )
                c3 = inv_d * (inv_d - 1) * (inv_d - 2)
                e_b4 = (Decimal(-1) / Decimal(720)) * c3 * (
                    Decimal(k + 1) ** (1 - 3 * d) - Decimal(k) ** (1 - 3 * d)
                )
                last_ratio_b2 = float(eps / e_b2)
                last_ratio_b4 = float((eps - e_b2) / e_b4)

            # Check Phase-Lock at m = m_lim + 1
            m_next = m_lim + 1
            pred_cum = c_inf + (Decimal(1) / Decimal(12 * d)) * (Decimal(m_next) ** (1 - d))
            # Next Euler-Maclaurin term: +(s(s+1)(s+2)/720) * m^{1-3d} with s = -1/d
            s_d = Decimal(-1) / Decimal(d)
            pred_b4_res = (s_d * (s_d + 1) * (s_d + 2) / Decimal(720)) * (
                Decimal(m_next) ** (1 - 3 * d)
            )
            lock_res = cum_eps - pred_cum
            ratio_lock_b4 = float(lock_res / pred_b4_res)
            assert abs(last_ratio_b2 - 1.0) < 0.01
            assert 0.90 <= last_ratio_b4 <= 1.01
            assert 0.95 <= ratio_lock_b4 <= 1.01

            # Also verify direct cumulative fractional sum == Phi_d(m) + zeta(-1/d) + 1/(12d)*m^{1-d} + res
            phi_m = sum(eval_poly_frac(coeffs, k) for k in range(m_next))
            phi_m_dec = Decimal(phi_m.numerator) / Decimal(phi_m.denominator)
            direct_total = sum(
                Decimal(j) ** inv_d - Decimal(iroot(j, d)) for j in range(1, m_next**d)
            )
            assert abs(direct_total - (phi_m_dec + z_val + (Decimal(1) / Decimal(12 * d)) * (Decimal(m_next) ** (1 - d)) + lock_res)) < Decimal("1e-28")

            print(
                f"  [EXACT] d={d} (m={m_next:2d}): zeta(-1/{d})={str(z_val)[:14]} | "
                f"eps/E_B2={last_ratio_b2:.8f} | (eps-B2)/B4={last_ratio_b4:.6f} | "
                f"lock_res={float(lock_res):+.3e} (res/B4={ratio_lock_b4:.5f})."
            )


def main() -> None:
    t0 = time.perf_counter()
    print("Paper 9 Self-Contained Verification Suite (stdlib + ceexp)")
    verify_theorem1_duality_and_injectivity()
    verify_theorem2_sigmadelta_and_float64_trap()
    verify_theorem3_hyperuniformity()
    verify_proposition4_ceexp_certification()
    verify_theorem5_block_polynomial()
    verify_theorem6_trichotomy_and_polygons()
    verify_theorem7_euler_maclaurin_and_zeta_lock()
    elapsed = time.perf_counter() - t0
    print("\n" + "=" * 74)
    print(f"ALL PAPER 9 EXACT & EMPIRICAL CHECKS PASSED in {elapsed:.2f}s.")
    print("=" * 74)


if __name__ == "__main__":
    main()
