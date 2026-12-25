#!/usr/bin/env python3
"""
verify_paper4.py
Self-contained verification script for Paper 4:
  "Residues, Resonances, and P_b-adic Extinction:
   Arithmetic Dynamics of the Concatenation-Residue Operator"

Strictly standard-library Python 3 (zero external packages, zero hardcoded paths).
Clearly separates EXACT THEOREM VERIFICATIONS from EMPIRICAL ESTIMATES.
"""
from __future__ import annotations

import bisect
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import math
import statistics
import time

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")


# ---------------------------------------------------------------------------
# Number-theoretic helpers (pure stdlib)
# ---------------------------------------------------------------------------

def sieve_primes(limit: int) -> list[int]:
    """Return sorted list of all primes <= limit using a bytearray sieve."""
    if limit < 2:
        return []
    is_prime = bytearray(b"\x01") * (limit + 1)
    is_prime[0] = is_prime[1] = 0
    for i in range(2, math.isqrt(limit) + 1):
        if is_prime[i]:
            is_prime[i * i : limit + 1 : i] = bytearray(
                len(range(i * i, limit + 1, i))
            )
    return [i for i, flag in enumerate(is_prime) if flag]


def first_n_primes(count: int) -> list[int]:
    """Return the first `count` prime numbers."""
    if count <= 0:
        return []
    if count < 6:
        bound = 15
    else:
        bound = int(count * (math.log(count) + math.log(math.log(count)))) + 100
    while True:
        ps = sieve_primes(bound)
        if len(ps) >= count:
            return ps[:count]
        bound *= 2


def sieve_lpf(limit: int) -> list[int]:
    """Return array lpf[n] = largest prime factor of n (lpf[1] = 1)."""
    lpf = [0] * (limit + 1)
    lpf[1] = 1
    for i in range(2, limit + 1):
        if lpf[i] == 0:
            for j in range(i, limit + 1, i):
                lpf[j] = i
    return lpf


def largest_prime_factor_small(k: int) -> int:
    """Largest prime factor of a small positive integer k (1 if k <= 1)."""
    if k <= 1:
        return 1
    d = 2
    res = 1
    while d * d <= k:
        while k % d == 0:
            res = d
            k //= d
        d += 1
    if k > 1:
        res = k
    return res


def prime_factors_list(x: int) -> list[int]:
    """Return sorted distinct prime divisors of positive integer x."""
    primes: list[int] = []
    d = 2
    while d * d <= x:
        if x % d == 0:
            primes.append(d)
            while x % d == 0:
                x //= d
        d += 1
    if x > 1:
        primes.append(x)
    return primes


def split_b_smooth(n: int, b_primes: list[int]) -> tuple[int, int]:
    """Split n = s * u where s is b-smooth and gcd(u, b) = 1."""
    s = 1
    u = n
    for p in b_primes:
        while u % p == 0:
            u //= p
            s *= p
    return s, u


def v_p(n: int, p: int) -> int:
    """p-adic valuation of positive integer n."""
    c = 0
    while n % p == 0:
        n //= p
        c += 1
    return c


def euler_phi(n: int) -> int:
    """Euler's totient function phi(n)."""
    res = n
    x = n
    d = 2
    while d * d <= x:
        if x % d == 0:
            while x % d == 0:
                x //= d
            res -= res // d
        d += 1
    if x > 1:
        res -= res // x
    return res


def mult_order(b: int, m: int) -> int:
    """Multiplicative order of b modulo m (requires gcd(b, m) = 1)."""
    if m == 1:
        return 1
    cur = b % m
    order = 1
    while cur != 1:
        cur = (cur * b) % m
        order += 1
    return order


def digit_length(m: int, b: int) -> int:
    """Exact number of base-b digits of integer m (L_b(0) = 1)."""
    if m <= 0:
        return 1
    if b == 2:
        return m.bit_length()
    k = max(1, int(m.bit_length() / math.log2(b)))
    p = pow(b, k)
    while p <= m:
        p *= b
        k += 1
    while k > 1 and p // b > m:
        p //= b
        k -= 1
    return k


def digits_in_base(m: int, b: int) -> list[int]:
    """Return base-b digit list of non-negative integer m."""
    if m == 0:
        return [0]
    digs: list[int] = []
    while m > 0:
        digs.append(m % b)
        m //= b
    digs.reverse()
    return digs


def ks_uniform(vals: list[float]) -> float:
    """One-sample Kolmogorov-Smirnov distance against Uniform[0, 1)."""
    n = len(vals)
    s = sorted(vals)
    d_max = 0.0
    for i, x in enumerate(s):
        d1 = abs((i + 1) / n - x)
        d2 = abs(i / n - x)
        if d1 > d_max:
            d_max = d1
        if d2 > d_max:
            d_max = d2
    return d_max


def sample_autocorr(vals: list[float], lag: int) -> float:
    """Centered sample autocorrelation at given lag >= 1."""
    n = len(vals)
    if n <= lag:
        return 0.0
    mean = sum(vals) / n
    var = sum((x - mean) ** 2 for x in vals) / n
    if var <= 1e-18:
        return 0.0
    cov = (
        sum((vals[i] - mean) * (vals[i + lag] - mean) for i in range(n - lag))
        / (n - lag)
    )
    return cov / var


def compute_basic_stats(vals: list[float]) -> tuple[float, float, float, float]:
    """Return (mean, variance, lag1_autocorr, ks_uniform)."""
    n = len(vals)
    mean = sum(vals) / n
    var = sum((x - mean) ** 2 for x in vals) / n
    ac1 = sample_autocorr(vals, 1)
    ks = ks_uniform(vals)
    return mean, var, ac1, ks


# ---------------------------------------------------------------------------
# PART 1: Theorem 1 (Exact Fermat-CRT & Cofactor Bias) + Complement Scaling
# ---------------------------------------------------------------------------

def exact_j_distribution(
    b: int, k: int
) -> tuple[list[int], Fraction, Fraction, Fraction, int, int, int]:
    """
    Compute exact distribution of j_b(k, r) / k over r in (Z/LZ)*,
    L = lcm(k, ord_m(b)), where k = s * m with s b-smooth, gcd(m, b) = 1.
    Returns (j_vals, mu_k, rho_k, rho_formula, m, d_b_k, gcd(m, d_b_k))
    with mu_k, rho_k, and rho_formula as exact Fraction values.
    """
    b_primes = prime_factors_list(b)
    _, m = split_b_smooth(k, b_primes)
    om = mult_order(b, m)
    d = om // math.gcd(om, k)
    L = math.lcm(k, om)
    bk = pow(b, k, k)
    j_vals: list[int] = []
    j0 = 0
    for r in range(1, L + 1):
        if math.gcd(r, L) == 1:
            rhs = (pow(b, k * r, k) - bk) % k
            j = (rhs * pow(r, -1, k)) % k
            j_vals.append(j)
            if j == 0:
                j0 += 1
    phi_L = len(j_vals)
    mu_k = Fraction(sum(j_vals), k * phi_L)
    rho_k = Fraction(j0, phi_L)
    rho_formula = Fraction(1, euler_phi(d))
    return j_vals, mu_k, rho_k, rho_formula, m, d, math.gcd(m, d)


def pnt_crt_prediction(b: int, N: int) -> tuple[float, float, float]:
    """
    Compute:
      1) PNT + exact CRT integral predictor M_b^PNT(N)
      2) Leading asymptotic predictor 0.5 - C_b(log_b N) / ln(N)
      3) Exact truncated bias constant C_b(log_b N) = sum_{1 <= k < log_b N} (0.5 - mu_b(k)) / k
    """
    bk: dict[int, int] = {}
    k = 1
    val = b
    while val < N:
        bk[k] = val
        k += 1
        val *= b
    K_max = max(bk.keys())

    deficit_pnt = 0.0
    C_b_trunc = Fraction(0)
    half = Fraction(1, 2)
    for k_val in range(1, K_max + 1):
        j_vals, mu_k, _, _, _, _, _ = exact_j_distribution(b, k_val)
        C_b_trunc += (half - mu_k) / k_val
        j_fracs = [j / k_val for j in j_vals]
        p_lo = max(float(largest_prime_factor_small(k_val)), bk[k_val] / k_val, 2.0)
        p_hi = N / k_val
        if p_hi <= p_lo:
            continue
        steps = 60
        dt = (p_hi - p_lo) / steps
        integ = 0.0
        for s_i in range(steps):
            t = p_lo + (s_i + 0.5) * dt
            eps = bk[k_val] / (k_val * t)
            mean_t = sum((jf + eps) % 1.0 for jf in j_fracs) / len(j_fracs)
            integ += (0.5 - mean_t) / math.log(t) * dt
        deficit_pnt += integ / N

    C_b_float = float(C_b_trunc)
    return 0.5 - deficit_pnt, 0.5 - C_b_float / math.log(N), C_b_float


def _complement_worker(
    args: tuple[int, list[int], tuple[int, ...], tuple[int, ...]]
) -> dict:
    """Worker computing modular powers and per-cofactor covered/complement decomposition."""
    b, primes, checkpoints, tail_cutoffs = args

    # Phase A: Modular powers pass up to max(checkpoints)
    t_pow0 = time.perf_counter()
    s_tot: dict[int, float] = {}
    acc = 0.0
    prev = 0
    for cp in checkpoints:
        for n in range(prev + 1, cp + 1):
            acc += pow(b, n, n) / n
        s_tot[cp] = acc
        prev = cp
    t_pow = time.perf_counter() - t_pow0

    # Phase B: Exact covered-set classification with cached per-cofactor sums S_b(N, k)
    # Each cofactor k < log_b(N_max) is scanned incrementally across checkpoints,
    # and S_b(N, k) is reused instantaneously across all tail cutoffs K (zero extra pow calls).
    t_cls0 = time.perf_counter()
    n_max = checkpoints[-1]
    k_states: list[list] = []
    k = 1
    bk = b
    while bk < n_max:
        p_min = max(largest_prime_factor_small(k), bk // k)
        cur_idx = bisect.bisect_right(primes, p_min)
        k_states.append([k, bk, cur_idx, 0.0, 0])
        k += 1
        bk *= b

    rows = []
    for N in checkpoints:
        ln_N = math.log(N)
        S_b_N: dict[int, float] = {}
        cov_count = 0
        cov_sum_centered = 0.0

        for state in k_states:
            k_val, bk_val, cur_idx, s_k, c_k = state
            if bk_val >= N:
                break
            idx_hi = bisect.bisect_right(primes, N // k_val)
            for idx in range(cur_idx, idx_hi):
                p = primes[idx]
                if b % p != 0:
                    n = k_val * p
                    s_k += pow(b, n, n) / n - 0.5
                    c_k += 1
            state[2] = idx_hi
            state[3] = s_k
            state[4] = c_k
            S_b_N[k_val] = s_k
            cov_sum_centered += s_k
            cov_count += c_k

        tot_centered = (s_tot[N] - 0.5 * N) / N
        cov_contrib = cov_sum_centered / N
        comp_contrib = tot_centered - cov_contrib
        lnN_tail = {
            K: ln_N * (sum(s_k for k_val, s_k in S_b_N.items() if k_val > K) / N)
            for K in tail_cutoffs
        }
        pnt_pred, asym_pred, C_trunc = pnt_crt_prediction(b, N)
        rows.append(
            {
                "N": N,
                "cov_count": cov_count,
                "cov_dens": cov_count / N,
                "comp_dens": 1.0 - cov_count / N,
                "M_obs": 0.5 + tot_centered,
                "M_pnt": pnt_pred,
                "M_asym": asym_pred,
                "C_trunc": C_trunc,
                "lnN_tot": ln_N * tot_centered,
                "lnN_cov": ln_N * cov_contrib,
                "lnN_comp": ln_N * comp_contrib,
                "lnN_tail": lnN_tail,
            }
        )
    t_cls = time.perf_counter() - t_cls0

    return {"b": b, "t_pow": t_pow, "t_cls": t_cls, "rows": rows}


def verify_theorem_1() -> None:
    print("=" * 98)
    print("PART 1: FERMAT-CRT THEOREMS (EXACT) & COVERED/COMPLEMENT DECOMPOSITION (EMPIRICAL)")
    print("=" * 98)

    # 1A. [EXACT] Fermat-CRT identity on all n = k*p <= 5,000 for b in {2, 3, 10}
    lpf_small = sieve_lpf(5_000)
    crt_checks = 0
    for b in (2, 3, 10):
        for n in range(2, 5_001):
            p = lpf_small[n]
            k = n // p
            if k >= 1 and p != 1 and k % p != 0 and b % p != 0:
                lhs_int = pow(b, n, n)
                rhs_mod = (pow(b, k * p, k) - pow(b, k, k)) % k
                j = (rhs_mod * pow(p, -1, k)) % k
                rhs_int = (j * p + pow(b, k, n)) % n
                assert lhs_int == rhs_int, f"CRT mismatch b={b}, n={n}: {lhs_int} vs {rhs_int}"
                crt_checks += 1
    assert crt_checks == 14_185, f"Expected 14,185 CRT checks, got {crt_checks}"
    print(f"[EXACT PASS] Theorem 1A: Fermat-CRT identity verified on {crt_checks:,} / 14,185 triples (0 discrepancies).")

    # 1B. [EXACT] Zero-density rho_b(k) = 1/phi(d_b(k)) and cofactor bias 1/2 - mu_b(k) = 1/(2*phi(d_b(k)))
    rho_checks = 0
    mu_checks = 0
    half = Fraction(1, 2)
    for b in (2, 3, 10):
        for k in range(1, 151):
            _, mu_k, rho_k, rho_f, _, _, g_md = exact_j_distribution(b, k)
            assert rho_k == rho_f, f"rho mismatch b={b}, k={k}: {rho_k} vs {rho_f}"
            rho_checks += 1
            if g_md in (1, 2):
                assert half - mu_k == half * rho_f, (
                    f"mu mismatch b={b}, k={k}: {half - mu_k} vs {half * rho_f}"
                )
                mu_checks += 1
    assert rho_checks == 450 and mu_checks == 444
    print(f"[EXACT PASS] Theorem 1B(1): rho_b(k) = 1/phi(d_b(k)) verified exactly (Fraction) on {rho_checks}/450 cases (0 discrepancies).")
    print(f"[EXACT PASS] Theorem 1B(2): 1/2 - mu_b(k) = 1/(2*phi(d_b(k))) verified exactly (Fraction) on {mu_checks}/444 cases with gcd(m,d)|2.")

    # Composite boundary exception b=2, k=1255 = 5 * 251
    _, mu_ex, rho_ex, rho_f_ex, _, d_ex, g_ex = exact_j_distribution(2, 1255)
    assert rho_ex == rho_f_ex
    assert half - mu_ex == Fraction(1, 40)
    assert half - mu_ex != half * rho_f_ex
    print(
        f"[EXACT PASS] Remark 1.1 (Composite exception b=2, k=1255=5*251): d_2(1255)={d_ex}, "
        f"gcd(m,d)={g_ex}, rho={rho_ex} (== 1/phi(20)), 1/2 - mu = {half - mu_ex} != 1/(2*phi(20)) = {half * rho_f_ex}."
    )

    # 1C. [EMPIRICAL] Exact two-sum decomposition across N = 10^5, 10^6, 10^7 with sieve reuse
    checkpoints = (100_000, 1_000_000, 10_000_000)
    tail_cutoffs = (4, 8, 12)
    N_MAX = checkpoints[-1]
    t_s0 = time.perf_counter()
    primes = sieve_primes(N_MAX)
    t_sieve = time.perf_counter() - t_s0

    t_par0 = time.perf_counter()
    with ProcessPoolExecutor(max_workers=3) as pool:
        results = list(
            pool.map(
                _complement_worker,
                [(b, primes, checkpoints, tail_cutoffs) for b in (2, 3, 10)],
            )
        )
    t_par = time.perf_counter() - t_par0

    print(
        f"\n[EMPIRICAL] Two-sum decomposition M_b(N) - 1/2 = Delta_cov(N) + Delta_comp(N) "
        f"for N in {{10^5, 10^6, 10^7}} (reused sieve: {t_sieve:.3f}s, parallel workers: {t_par:.2f}s):"
    )
    print(
        f"{'b':>3} | {'N':>10} | {'|A|/N':>7} | {'M_b(N) [emp]':>12} | {'M_PNT [pred]':>12} | "
        f"{'C_b [exact]':>11} | {'lnN*tot [emp]':>13} | {'lnN*cov [emp]':>13} | {'lnN*comp [emp]':>14}"
    )
    print("-" * 116)
    for res in results:
        b = res["b"]
        for row in res["rows"]:
            print(
                f"{b:3d} | {row['N']:10,d} | {row['cov_dens']:7.5f} | {row['M_obs']:12.6f} | "
                f"{row['M_pnt']:12.6f} | {row['C_trunc']:11.6f} | {row['lnN_tot']:+13.5f} | "
                f"{row['lnN_cov']:+13.5f} | {row['lnN_comp']:+14.5f}"
            )

    expected_b2_tail = {
        100_000: {4: "-0.4801", 8: "-0.1800", 12: "-0.0002"},
        1_000_000: {4: "-0.5638", 8: "-0.2714", 12: "-0.0683"},
        10_000_000: {4: "-0.6281", 8: "-0.3453", 12: "-0.1453"},
    }
    b2_res = next(res for res in results if res["b"] == 2)
    for row in b2_res["rows"]:
        N_val = row["N"]
        for K in tail_cutoffs:
            got = f"{row['lnN_tail'][K]:+.4f}"
            exp = expected_b2_tail[N_val][K]
            assert got == exp, f"Base-2 tail mismatch N={N_val}, K={K}: got {got}, expected {exp}"

    print(
        "\n[EMPIRICAL] Multi-K cofactor tail ln(N) * Delta_b^tail(N; K) "
        "(cached per-cofactor sums S_b(N, k), zero extra modular powers):"
    )
    print(
        f"{'b':>3} | {'N':>10} | {'lnN*tail(K=4) [emp]':>21} | "
        f"{'lnN*tail(K=8) [emp]':>21} | {'lnN*tail(K=12) [emp]':>22}"
    )
    print("-" * 88)
    for res in results:
        b = res["b"]
        for row in res["rows"]:
            t4 = row["lnN_tail"][4]
            t8 = row["lnN_tail"][8]
            t12 = row["lnN_tail"][12]
            print(
                f"{b:3d} | {row['N']:10,d} | {t4:+21.4f} | {t8:+21.4f} | {t12:+22.4f}"
            )
    print("[EMPIRICAL PASS] Base-2 multi-K tail table matches audit benchmarks to 4 decimals.")

    print("\n[PROFILING] Per-base timings (reused prime sieve up to 10^7):")
    print(f"  Shared prime sieve (N=10^7, pi(N)={len(primes):,}): {t_sieve:.3f}s")
    for res in results:
        print(
            f"  b = {res['b']:2d}: modular powers = {res['t_pow']:.2f}s, "
            f"covered-class & PNT+CRT = {res['t_cls']:.2f}s"
        )

    # 1D. [EMPIRICAL] Cumulative-mode comparison at N = 100,000
    N_CUM = 100_000
    print(f"\n[EMPIRICAL] Comparison: Cumulative digit-length mode at N = {N_CUM:,}:")
    for b in (2, 3, 10):
        D = 0
        s_cum = 0.0
        for n in range(1, N_CUM + 1):
            D += digit_length(n, b)
            s_cum += pow(b, D, n) / n
        mean_cum = s_cum / N_CUM
        print(f"  b = {b:2d}: cumulative mean = {mean_cum:.6f} (bias 0.5 - mean = {0.5 - mean_cum:+.6f})")


# ---------------------------------------------------------------------------
# PART 2: Theorem 2 (Exact Resonances & Autocorrelation Dichotomy)
# ---------------------------------------------------------------------------

def _build_b2_cert_ctx(
    m_cert: int = 1_024,
    max_h: int = 256,
    l_vals: list[int] | None = None,
    y2_frac: list[Fraction] | None = None,
    s_prefix: list[Fraction] | None = None,
) -> dict[str, object]:
    """Build exact Fraction context for blind permanent-positivity certification."""
    need_n = m_cert + max_h
    if l_vals is None or len(l_vals) < need_n:
        l_vals = [1]
        cur = 1
        for n in range(2, need_n + 1):
            cur = math.lcm(cur, n)
            l_vals.append(cur)
    if y2_frac is None or len(y2_frac) < need_n:
        y2_frac = [
            Fraction(pow(2, n, l_vals[n - 1]), l_vals[n - 1])
            for n in range(1, need_n + 1)
        ]
    if s_prefix is None or len(s_prefix) < need_n + 1:
        s_prefix = [Fraction(0)]
        for val in y2_frac:
            s_prefix.append(s_prefix[-1] + val)
    r_rat = Fraction(864, 1000)
    pos_params: dict[int, tuple[Fraction, Fraction, Fraction]] = {}
    for m_pos in (512, 1_024):
        s_m = s_prefix[m_pos]
        eps_s_m = (r_rat ** (m_pos + 1)) / (1 - r_rat)
        eps_b_m = (r_rat ** (2 * m_pos + 2)) / (1 - r_rat * r_rat)
        pos_params[m_pos] = (s_m, s_m + eps_s_m, eps_b_m)
    l_640 = l_vals[512 + 128 - 1]
    l_640_sq = l_640 * l_640
    z_int_640 = [int(y2_frac[i] * l_640) for i in range(512 + 128)]
    return {
        "y2_frac": y2_frac,
        "s_prefix": s_prefix,
        "r_rat": r_rat,
        "pos_params": pos_params,
        "l_640_sq": l_640_sq,
        "z_int_640": z_int_640,
    }


def _ceil_sqrt_fraction(num: Fraction, den: Fraction) -> int:
    """Exact integer ceiling ceil(sqrt(num / den)) for positive Fractions."""
    p_int = num.numerator * den.denominator
    q_int = num.denominator * den.numerator
    root = math.isqrt(p_int // q_int)
    if q_int * root * root < p_int:
        root += 1
    return root


def _floor_sqrt_scaled(num: Fraction, den: Fraction, scale: int) -> int:
    """Exact integer floor(scale * sqrt(num / den)) for positive Fractions."""
    scaled_sq = (num * scale * scale) / den
    return math.isqrt(scaled_sq.numerator // scaled_sq.denominator)


def certify_threshold_blind(
    h: int,
    ctx: dict[str, object] | None = None,
) -> tuple[int, Fraction, Fraction, Fraction, Fraction, int]:
    """
    Blind automatic threshold certifier taking only lag h >= 1.

    Computes the integer-root predictor N_0 = ceil(S * sqrt(h / A_h)), steps locally
    in exact arithmetic to locate the transition N_+(h), and certifies both
    C_{N_+(h)-1, h} < 0 and the uniform rational lower bound C_{N, h} > 0 for all
    N >= N_+(h) in exact Fraction arithmetic.
    """
    if h < 1:
        raise ValueError(f"Lag h must be >= 1, got {h}")
    if ctx is None:
        ctx = _build_b2_cert_ctx(max_h=max(256, h))
    y2_frac: list[Fraction] = ctx["y2_frac"]  # type: ignore[assignment]
    s_prefix: list[Fraction] = ctx["s_prefix"]  # type: ignore[assignment]
    r_rat: Fraction = ctx["r_rat"]  # type: ignore[assignment]
    pos_params: dict[int, tuple[Fraction, Fraction, Fraction]] = ctx["pos_params"]  # type: ignore[assignment]
    l_640_sq: int = ctx["l_640_sq"]  # type: ignore[assignment]
    z_int_640: list[int] = ctx["z_int_640"]  # type: ignore[assignment]

    m_pos = 512 if h <= 128 else 1_024
    s_m, s_hi_m, eps_b_m = pos_params[m_pos]
    if m_pos == 512 and h <= 128:
        a_int = sum(z_int_640[i] * z_int_640[i + h] for i in range(2, m_pos))
        a_m_h = Fraction(a_int, l_640_sq)
    else:
        a_m_h = sum(y2_frac[i] * y2_frac[i + h] for i in range(2, m_pos))
    eps_a_m_h = (r_rat ** h) * eps_b_m
    s_h = s_prefix[h]
    assert s_hi_m >= s_hi_m - s_h > 0

    n_cand = _ceil_sqrt_fraction(h * s_m * s_m, a_m_h + eps_a_m_h)
    n_tail = h + m_pos + 1
    c_tail_lb = (
        a_m_h
        - (s_hi_m / n_tail) * (s_hi_m - s_h)
        - Fraction(h) * (s_hi_m * s_hi_m) / (n_tail * n_tail)
    )
    if c_tail_lb > 0:
        # Short-prefix regime: N_+(h) <= h + m_pos; certify [h+1, h+m_pos] exactly
        # and combine with the uniform tail lower bound c_tail_lb for all N > h + m_pos.
        c_exact: dict[int, Fraction] = {}
        if m_pos == 512 and h <= 128:
            s_int = [0]
            for v in z_int_640:
                s_int.append(s_int[-1] + v)
            s_h_int = s_int[h]
            a_cur_int = 0
            for k in range(1, m_pos + 1):
                n_val = h + k
                a_cur_int += z_int_640[k - 1] * z_int_640[k - 1 + h]
                sn_int = s_int[n_val]
                num_int = (
                    n_val * n_val * a_cur_int
                    - n_val * sn_int * (s_int[n_val - h] - s_h_int)
                    - h * sn_int * sn_int
                )
                c_exact[n_val] = Fraction(num_int, n_val * n_val * l_640_sq)
        else:
            a_cur = Fraction(0)
            for k in range(1, m_pos + 1):
                n_val = h + k
                a_cur += y2_frac[k - 1] * y2_frac[k - 1 + h]
                sn = s_prefix[n_val]
                c_exact[n_val] = (
                    a_cur
                    - (sn / n_val) * (s_prefix[n_val - h] - s_h)
                    - Fraction(h) * (sn * sn) / (n_val * n_val)
                )
        nonpos = [n_val for n_val, c_val in c_exact.items() if c_val <= 0]
        n_cur = (max(nonpos) + 1) if nonpos else (h + 1)
        c_prev_ub = c_exact[n_cur - 1] if n_cur > h + 1 else Fraction(0)
        c_unif_lb = min(
            [c_tail_lb, *(c_exact[n_val] for n_val in range(n_cur, h + m_pos + 1))]
        )
        assert n_cur == h + 1 or c_prev_ub < 0, (
            f"Upper bound C_{{N+-1, h}} < 0 failed at h={h}, N={n_cur}"
        )
        assert c_unif_lb > 0, (
            f"Uniform lower bound C_{{>=N+, h}} > 0 failed at h={h}, N={n_cur}"
        )
        return n_cur, c_prev_ub, c_unif_lb, a_m_h, a_m_h + eps_a_m_h, n_cand

    # Exact integer quadratic representation of N^2 * c_unif_lb(N):
    # a_m_h * N^2 - s_hi_m * (s_hi_m - s_h) * N - h * s_hi_m^2 > 0
    b_lb = s_hi_m * (s_hi_m - s_h)
    c_lb = h * s_hi_m * s_hi_m
    d_lcm = math.lcm(a_m_h.denominator, b_lb.denominator, c_lb.denominator)
    a1 = a_m_h.numerator * (d_lcm // a_m_h.denominator)
    b1 = b_lb.numerator * (d_lcm // b_lb.denominator)
    c1 = c_lb.numerator * (d_lcm // c_lb.denominator)

    n_cur = max(n_cand, h + m_pos + 2)
    while a1 * n_cur * n_cur - b1 * n_cur - c1 <= 0:
        n_cur += 1
    while n_cur - 1 - h > m_pos and (a1 * (n_cur - 1) * (n_cur - 1) - b1 * (n_cur - 1) - c1 > 0):
        n_cur -= 1

    n_prev = n_cur - 1
    assert n_prev - h > m_pos > 101, f"Truncation window violated at h={h}: N={n_cur}"
    c_prev_ub = (
        (a_m_h + eps_a_m_h)
        - (s_m / n_prev) * (s_m - s_h)
        - Fraction(h) * (s_m * s_m) / (n_prev * n_prev)
    )
    c_unif_lb = (
        a_m_h
        - (s_hi_m / n_cur) * (s_hi_m - s_h)
        - Fraction(h) * (s_hi_m * s_hi_m) / (n_cur * n_cur)
    )
    assert c_prev_ub < 0, f"Upper bound C_{{N+-1, h}} < 0 failed at h={h}, N={n_cur}"
    assert c_unif_lb > 0, f"Uniform lower bound C_{{>=N+, h}} > 0 failed at h={h}, N={n_cur}"
    return n_cur, c_prev_ub, c_unif_lb, a_m_h, a_m_h + eps_a_m_h, n_cand


def verify_theorem_2() -> None:
    print("\n" + "=" * 98)
    print("PART 2: EXACT RESONANCE CLASSIFICATION & AUTOCORRELATION DICHOTOMY")
    print("=" * 98)

    # 2A. [EXACT] Jacobsthal J_n = (2^n - (-1)^n) / 3 in base b = 2 up to N = 1,500
    N_JAC = 1_500
    J = [(pow(2, n) - (-1 if n % 2 == 1 else 1)) // 3 for n in range(1, N_JAC + 1)]
    D = 0
    ys_jac: list[float] = []
    max_err_jac = 0.0
    for idx, jn in enumerate(J):
        n = idx + 1
        D += digit_length(jn, 2)
        assert D == 1 + n * (n - 1) // 2, f"D_n mismatch at n={n}"
        r = pow(2, D, jn)
        y = r / jn
        ys_jac.append(y)
        if n >= 8:
            if n % 4 in (0, 2):
                assert r == pow(2, n // 2 + 1), f"Jacobsthal even mismatch at n={n}"
                target = 0.0
            elif n % 4 == 1:
                assert r == 2, f"Jacobsthal n=1 mod 4 mismatch at n={n}"
                target = 0.0
            else:
                assert r == jn - 2, f"Jacobsthal n=3 mod 4 mismatch at n={n}"
                target = 1.0
            if n >= 40:
                max_err_jac = max(max_err_jac, abs(y - target))

    mean_j, var_j, ac1_j, ks_j = compute_basic_stats(ys_jac)
    print(f"[EXACT PASS] Theorem 2A (Jacobsthal J_n, b=2, cum_len, N={N_JAC:,}):")
    print(f"  Exact D_n = 1 + n(n-1)/2 and exact mod-4 residues verified for all n in [8, {N_JAC:,}] ({N_JAC - 7:,}/{N_JAC - 7:,}).")
    print(f"  Max |y_n - limit_4| for n >= 40: {max_err_jac:.3e}")
    print(
        f"  [EMPIRICAL vs EXACT LIMIT] mean={mean_j:.6f} (1/4), var={var_j:.6f} (3/16=0.1875), "
        f"ac1={ac1_j:.6f} (-1/3), KS={ks_j:.6f} (3/4)"
    )

    # 2B. [EXACT] Cyclotomic 2^n + 1 in base b = 8 up to N = 1,000
    N_C8 = 1_000
    D = 0
    ys_c8: list[float] = []
    max_err_c8 = 0.0
    class_limits = {
        0: 0.0, 3: 0.0, 4: 0.0, 7: 0.0, 8: 0.0,
        5: 0.5, 11: 0.5,
        1: 1.0, 2: 1.0, 6: 1.0, 9: 1.0, 10: 1.0,
    }
    for n in range(1, N_C8 + 1):
        cn = pow(2, n) + 1
        D += digit_length(cn, 8)
        rem3 = n % 3
        expected_3D = (n * (n + 5) - rem3 * (rem3 - 1)) // 2
        assert 3 * D == expected_3D, f"3*D_n mismatch at n={n}"
        r = pow(8, D, cn)
        y = r / cn
        ys_c8.append(y)
        if n >= 6:
            m12 = n % 12
            if m12 in (3, 7):
                assert r == 1
            elif m12 in (1, 9):
                assert r == cn - 1
            elif m12 == 5:
                assert r == pow(2, n - 1)
            elif m12 == 11:
                assert r == pow(2, n - 1) + 1
            elif m12 in (0, 4):
                assert r == pow(2, n // 2)
            elif m12 == 8:
                assert r == pow(2, n // 2 - 1)
            elif m12 in (6, 10):
                assert r == cn - pow(2, n // 2)
            elif m12 == 2:
                assert r == cn - pow(2, n // 2 - 1)
        if n >= 40:
            max_err_c8 = max(max_err_c8, abs(y - class_limits[n % 12]))

    mean_8, var_8, _, ks_8 = compute_basic_stats(ys_c8)
    print(f"\n[EXACT PASS] Theorem 2B (2^n + 1, b=8, cum_len, N={N_C8:,}):")
    print(f"  Exact 3*D_n and all 12 mod-12 residue classes verified for all n in [6, {N_C8:,}] ({N_C8 - 5:,}/{N_C8 - 5:,}).")
    print(f"  Max |y_n - limit_12| for n >= 40: {max_err_c8:.3e}")
    print(
        f"  [EMPIRICAL vs EXACT LIMIT] mean={mean_8:.6f} (1/2), var={var_8:.6f} (5/24={5/24:.6f}), "
        f"KS={ks_8:.6f} (5/12={5/12:.6f})"
    )

    # 2C. Punctuated Bernoulli map on L_n = lcm(1..n) (linear mode D_n = n)
    N_LCM = 2_000
    L_vals = [1]
    is_pp = [False]
    cur_L = 1
    for n in range(2, N_LCM + 1):
        new_L = math.lcm(cur_L, n)
        is_pp.append(new_L != cur_L)
        cur_L = new_L
        L_vals.append(cur_L)

    # 2C(1) [EXACT] Phase transition b = 2 < e: zero wrap-arounds for n >= 7, y_n > 0 for n >= 3
    wrap_b2_ge7 = sum(1 for n in range(7, N_LCM + 1) if pow(2, n) >= L_vals[n - 1])
    assert wrap_b2_ge7 == 0, "Unexpected wrap-around for b=2, n>=7"

    # 2C(3a) [EXACT / CERTIFIED] Rigorous Fraction intervals for multi-lag rho_h(2), h in {1,2,3,4,5,6,8}
    # Rosser-Schoenfeld (1962) Thm 10 gives theta(x) > x*(1 - 1/(2 ln x)) > 0.92*x > 0.84*x for x >= 563.
    # For 101 <= n <= 600, verify theta(n) > 0.84*n exactly in integer arithmetic via exp(0.84) < 58/25 < P(n)^(1/n):
    x_084 = Fraction(84, 100)
    exp_084_ub = sum(x_084 ** t / math.factorial(t) for t in range(15)) + (
        (x_084 ** 15) / (math.factorial(15) * (1 - x_084 / 16))
    )
    assert exp_084_ub < Fraction(58, 25)
    primes_600 = set(sieve_primes(600))
    primorial = 1
    for n_chk in range(1, 601):
        if n_chk in primes_600:
            primorial *= n_chk
        if n_chk >= 101:
            assert primorial * (25 ** n_chk) > (58 ** n_chk), (
                f"Finite bound theta(n) > 0.84*n failed at n={n_chk}"
            )
    # Combining both gives psi(n) >= theta(n) > 0.84*n for all n >= 101 => y_n = 2^n / L_n < e^{-(0.84 - ln 2) n} < (864/1000)^n.
    M_CERT = 1_024
    H_CERT = (1, 2, 3, 4, 5, 6, 8)
    max_h = 256
    y2_frac = [Fraction(pow(2, n, L_vals[n - 1]), L_vals[n - 1]) for n in range(1, M_CERT + max_h + 1)]
    assert y2_frac[0] == 0 and y2_frac[1] == 0
    assert all(y2_frac[n - 1] > 0 for n in range(3, M_CERT + max_h + 1))

    B_M = sum(y2_frac[i] * y2_frac[i] for i in range(M_CERT))
    r_rat = Fraction(864, 1000)
    # Exact rational proof that 2 * exp(-0.84) < 864/1000 via lower-bound Taylor partial sum of exp(0.84)
    exp_084_lb = sum(Fraction(84, 100) ** t / math.factorial(t) for t in range(12))
    assert r_rat * exp_084_lb > 2
    eps_B_max = (r_rat ** (2 * M_CERT + 2)) / (1 - r_rat * r_rat)

    expected_12d = {
        1: 674_613_235_377,
        2: 695_790_677_134,
        3: 533_660_854_300,
        4: 475_241_669_341,
        5: 525_411_756_563,
        6: 352_868_113_774,
        8: 165_885_950_535,
    }
    y2_emp_all = [pow(2, n, L_vals[n - 1]) / L_vals[n - 1] for n in range(1, N_LCM + 1)]
    rho_brackets: dict[int, tuple[Fraction, Fraction, int]] = {}
    for h in H_CERT:
        A_M_h = sum(y2_frac[i] * y2_frac[i + h] for i in range(M_CERT))
        eps_A_h = (r_rat ** h) * eps_B_max
        lo = A_M_h / (B_M + eps_B_max)
        hi = (A_M_h + eps_A_h) / B_M
        d12 = expected_12d[h]
        assert Fraction(d12, 10**12) < lo <= hi < Fraction(d12 + 1, 10**12), (
            f"12-digit certification failed for h={h}"
        )
        rho_brackets[h] = (lo, hi, d12)

    assert Fraction(674_613_235, 10**9) < rho_brackets[1][0] <= rho_brackets[1][1] < Fraction(674_613_236, 10**9)
    assert rho_brackets[2][0] > rho_brackets[1][1], "Expected non-monotonic rise rho_2(2) > rho_1(2)"
    assert rho_brackets[8][1] < rho_brackets[6][0], "Expected decay to rho_8(2)"

    print("\n[EXACT / CERTIFIED PASS] Theorem 2D(1) & 2E (b = 2 < e on L_n = lcm(1..n)):")
    print(f"  Zero modular wrap-arounds verified for all n in [7, {N_LCM:,}]; y_n > 0 for all n >= 3.")
    print(f"  Exact Fraction sums (M={M_CERT}) + Rosser-Schoenfeld tail bound (r = 864/1000):")
    print(f"    {'h':>2} | {'Certified rho_h(2) [exact]':>26} | {'Width bound [exact]':>19} | {'rho_h(2)^(1/h)':>14} | {'ac_h(2;2000) [emp]':>18}")
    print("    " + "-" * 90)
    for h in H_CERT:
        lo, hi, d12 = rho_brackets[h]
        w_f = float(hi - lo)
        rth = float(lo) ** (1.0 / h)
        ac_emp = sample_autocorr(y2_emp_all, h)
        print(f"    {h:2d} | 0.{d12:012d}...           | {w_f:19.3e} | {rth:14.6f} | {ac_emp:18.6f}")
    print(f"  Confirmed non-monotonic rise rho_2(2) > rho_1(2) (!= 1/2), decay to rho_8(2), asymptotic limit 2/e = {2 / math.e:.6f}.")

    # Certified convergence-speed sweep rho_h(2)^(1/h) for h in {5, 10, 20, 40, 80} (Theorem 2E)
    expected_2e_roots = (
        (5, 879_225),
        (10, 792_838),
        (20, 762_948),
        (40, 735_088),
        (80, 742_029),
    )
    print("  Certified rho_h(2)^(1/h) approach to 2/e = 0.735759:")
    for h_r, root_x1e6 in expected_2e_roots:
        A_h_r = sum(y2_frac[i] * y2_frac[i + h_r] for i in range(M_CERT))
        eps_A_r = (r_rat ** h_r) * eps_B_max
        lo_r = A_h_r / (B_M + eps_B_max)
        hi_r = (A_h_r + eps_A_r) / B_M
        assert (
            Fraction(2 * root_x1e6 - 1, 2 * 10**6) ** h_r
            < lo_r
            <= hi_r
            < Fraction(2 * root_x1e6 + 1, 2 * 10**6) ** h_r
        ), f"rho_{h_r}(2)^(1/{h_r}) bracket mismatch"
        print(f"    h={h_r:2d}: rho_h(2) in ({float(lo_r):.6e}, {float(hi_r):.6e}), rho_h(2)^(1/h) = {root_x1e6 / 10**6:.6f}")

    # 2C(3c) [EXACT / CERTIFIED] Macro-lag finite-sample sign-flip law (Prop. prop:macro-lag-sign-flip)
    S_M = sum(y2_frac[:M_CERT])
    eps_S_max = (r_rat ** (M_CERT + 1)) / (1 - r_rat)
    S_lo, S_hi = S_M, S_M + eps_S_max
    B_lo, B_hi = B_M, B_M + eps_B_max
    neg_s2_b_lo = -(S_hi * S_hi) / B_lo
    neg_s2_b_hi = -(S_lo * S_lo) / B_hi
    A_M_32 = sum(y2_frac[i] * y2_frac[i + 32] for i in range(M_CERT))
    eps_A_32 = (r_rat ** 32) * eps_B_max
    rho32_lo = A_M_32 / (B_M + eps_B_max)
    rho32_hi = (A_M_32 + eps_A_32) / B_M

    assert Fraction(3_038_850_862_913, 10**12) < S_lo <= S_hi < Fraction(3_038_850_862_914, 10**12)
    assert Fraction(950_721_833_202, 10**12) < B_lo <= B_hi < Fraction(950_721_833_203, 10**12)
    assert Fraction(-9_713_266_535_515, 10**12) < neg_s2_b_lo <= neg_s2_b_hi < Fraction(-9_713_266_535_513, 10**12)
    assert Fraction(378_920_670, 10**12) < rho32_lo <= rho32_hi < Fraction(378_920_671, 10**12)

    # Exact Fraction finite-sample sample autocorrelations via common integer denominator L_{8192}
    N_MACRO = 8_192
    L_macro = list(L_vals)
    cur_L_macro = L_macro[-1]
    for n in range(N_LCM + 1, N_MACRO + 1):
        cur_L_macro = math.lcm(cur_L_macro, n)
        L_macro.append(cur_L_macro)
    L_N_macro = L_macro[-1]
    z_macro: list[int] = []
    prev_L = 0
    prev_q = 0
    for n in range(1, N_MACRO + 1):
        Ln = L_macro[n - 1]
        if Ln != prev_L:
            prev_L = Ln
            prev_q = L_N_macro // Ln
        z_macro.append(pow(2, n, Ln) * prev_q)

    def exact_sample_autocorr_z(n_end: int, lag: int) -> Fraction:
        sub = z_macro[:n_end]
        s_tot = sum(sub)
        s_sq = sum(v * v for v in sub)
        denom = n_end * s_sq - s_tot * s_tot
        s_prod = sum(sub[i] * sub[i + lag] for i in range(n_end - lag))
        s_left = sum(sub[: n_end - lag])
        s_right = sum(sub[lag:])
        num_scaled = (
            n_end * n_end * s_prod
            - n_end * s_tot * (s_left + s_right)
            + (n_end - lag) * s_tot * s_tot
        )
        return Fraction(num_scaled, (n_end - lag) * denom)

    scaled_half_8192 = N_MACRO * exact_sample_autocorr_z(N_MACRO, N_MACRO // 2)
    rho32_33 = exact_sample_autocorr_z(33, 32)
    rho32_34 = exact_sample_autocorr_z(34, 32)
    rho32_35 = exact_sample_autocorr_z(35, 32)
    rho32_128 = exact_sample_autocorr_z(128, 32)
    rho32_512 = exact_sample_autocorr_z(512, 32)
    rho32_911 = exact_sample_autocorr_z(911, 32)
    rho32_912 = exact_sample_autocorr_z(912, 32)

    assert Fraction(-972_480, 10**5) < scaled_half_8192 < Fraction(-972_479, 10**5)
    assert Fraction(41_635_297, 10**8) < rho32_33 < Fraction(41_635_298, 10**8)
    assert Fraction(39_911_842, 10**8) < rho32_34 < Fraction(39_911_843, 10**8)
    assert Fraction(-10_677_404, 10**8) < rho32_35 < Fraction(-10_677_403, 10**8)
    assert Fraction(-2_687_329, 10**8) < rho32_128 < Fraction(-2_687_328, 10**8)
    assert Fraction(-88_624, 10**8) < rho32_512 < Fraction(-88_623, 10**8)
    assert Fraction(-2_807, 10**10) < rho32_911 < Fraction(-2_806, 10**10)
    assert Fraction(58_458, 10**11) < rho32_912 < Fraction(58_459, 10**11)
    assert rho32_911 < 0 < rho32_912

    # Exact verification of the centered cross-sum identity:
    # C_{N, h} = sum_{n=1}^{N-h} (y_n - ybar_N)(y_{n+h} - ybar_N)
    #          = A_{h, N-h} - (S_N / N)*(S_{N-h} - S_h) - h * S_N^2 / N^2
    S_y2_prefix = [Fraction(0)]
    for val in y2_frac:
        S_y2_prefix.append(S_y2_prefix[-1] + val)
    for n_chk in (33, 34, 35, 128, 512, 911, 912):
        ybar_chk = S_y2_prefix[n_chk] / n_chk
        c_direct = sum(
            (y2_frac[i] - ybar_chk) * (y2_frac[i + 32] - ybar_chk)
            for i in range(n_chk - 32)
        )
        a_hm_chk = sum(y2_frac[i] * y2_frac[i + 32] for i in range(n_chk - 32))
        c_ident = (
            a_hm_chk
            - (S_y2_prefix[n_chk] / n_chk) * (S_y2_prefix[n_chk - 32] - S_y2_prefix[32])
            - Fraction(32) * S_y2_prefix[n_chk] * S_y2_prefix[n_chk] / (n_chk * n_chk)
        )
        assert c_direct == c_ident, f"Cross-sum identity failed at N={n_chk}"

    # Exhaustive exact sign classification of C_{N, 32} (and hence rhohat_{32}(2; N))
    # for EVERY 33 <= N <= 912 over exact common integer denominator L_{912}.
    L_912 = L_macro[912 - 1]
    z_912: list[int] = [0]
    prev_L_912 = 0
    prev_q_912 = 0
    for n in range(1, 913):
        Ln = L_macro[n - 1]
        if Ln != prev_L_912:
            prev_L_912 = Ln
            prev_q_912 = L_912 // Ln
        z_912.append(pow(2, n, Ln) * prev_q_912)
    S_912_int = [0]
    for n in range(1, 913):
        S_912_int.append(S_912_int[-1] + z_912[n])
    A_32_int = 0
    for n_cur in range(33, 913):
        A_32_int += z_912[n_cur - 32] * z_912[n_cur]
        s_n = S_912_int[n_cur]
        # num_int = N^2 * L_{912}^2 * C_{N, 32}
        num_int = (
            n_cur * n_cur * A_32_int
            - n_cur * s_n * (S_912_int[n_cur - 32] - S_912_int[32])
            - 32 * s_n * s_n
        )
        if n_cur in (33, 34, 912):
            assert num_int > 0, f"Expected C_{{{n_cur}, 32}} > 0"
        else:
            assert num_int < 0, f"Expected C_{{{n_cur}, 32}} < 0"

    # Unconditional uniform positivity proof for ALL N >= 912:
    # C_{N, 32} > A_{32, 256} - (S_hi / N)*(S_hi - S_{32}) - 32 * S_hi^2 / N^2
    # which is strictly increasing in N >= 912 since S_hi > S_hi - S_{32} > 0.
    A_32_256 = sum(y2_frac[i] * y2_frac[i + 32] for i in range(256))
    S_32 = S_y2_prefix[32]
    assert S_hi > S_hi - S_32 > 0
    C32_unif_lb = (
        A_32_256
        - (S_hi / 912) * (S_hi - S_32)
        - Fraction(32) * (S_hi * S_hi) / (912 * 912)
    )
    assert C32_unif_lb > Fraction(530_560, 10**12)  # > 5.3056e-7

    # Refined asymptotic last-crossing root N_* in (911.324, 911.325) vs naive 905.70:
    A32_lo, A32_hi = A_M_32, A_M_32 + eps_A_32
    x_naive_sq_lo = 32 * (S_lo * S_lo) / A32_hi
    x_naive_sq_hi = 32 * (S_hi * S_hi) / A32_lo
    assert Fraction(90_569, 100) ** 2 < x_naive_sq_lo <= x_naive_sq_hi < Fraction(90_571, 100) ** 2
    x_root_lo = Fraction(911_324, 1000)
    x_root_hi = Fraction(911_325, 1000)
    F_at_lo_hi = A32_hi - S_lo * (S_lo - S_32) / x_root_lo - 32 * (S_lo * S_lo) / (x_root_lo * x_root_lo)
    F_at_hi_lo = A32_lo - S_hi * (S_hi - S_32) / x_root_hi - 32 * (S_hi * S_hi) / (x_root_hi * x_root_hi)
    assert F_at_lo_hi < 0 < F_at_hi_lo
    N_star_approx = (
        float(S_lo * (S_lo - S_32))
        + math.sqrt(float(S_lo * (S_lo - S_32)) ** 2 + 128.0 * float(A32_lo) * float(S_lo) ** 2)
    ) / (2.0 * float(A32_lo))

    print("\n[EXACT / CERTIFIED PASS] Macro-lag finite-sample sign-flip law (b = 2, Prop. prop:macro-lag-sign-flip):")
    print(f"  S = {float(S_lo):.12f} (width {float(eps_S_max):.3e}), B = {float(B_lo):.12f} (width {float(eps_B_max):.3e})")
    print(f"  Certified lambda=1/2 limit -S^2/B = {float(neg_s2_b_lo):.12f} (~ -9.71327, width {float(neg_s2_b_hi - neg_s2_b_lo):.3e})")
    print(f"  Exact N*rho_{{N/2}}(2; N) at N=8,192 = {float(scaled_half_8192):.10f} (~ -9.72480)")
    print(
        f"  Fixed lag h=32 complete sign classification (33 <= N <= 912, 0 exceptions): "
        f"N=33 ({float(rho32_33):+.8f}), N=34 ({float(rho32_34):+.8f}) > 0; "
        f"35 <= N <= 911 < 0 [N=35: {float(rho32_35):+.8f}, N=128: {float(rho32_128):+.8f}, "
        f"N=512: {float(rho32_512):+.8f}, N=911: {float(rho32_911):+.4e}]; "
        f"N=912 ({float(rho32_912):+.4e}) > 0."
    )
    print(
        f"  Uniform lower bound for ALL N >= 912: C_{{N,32}} > {float(C32_unif_lb):.10e} (> 5.3056e-7), "
        f"refined crossing root N_* = {N_star_approx:.6f} in (911.324, 911.325), "
        f"certified limit rho_32(2) = {float(rho32_lo):+.12f} (~ +0.00037892)."
    )

    # 2C(3d) [EXACT / CERTIFIED] Blind general permanent-positivity threshold N_+(h) (Cor. cor:permanent-positivity)
    # Exact Taylor certification of sqrt(e/2) = 1.165822...
    e_lo = sum(Fraction(1, math.factorial(k)) for k in range(15))
    e_hi = e_lo + Fraction(1, math.factorial(14) * 14)
    assert Fraction(11_658_215, 10**7) ** 2 < e_lo / 2 <= e_hi / 2 < Fraction(11_658_225, 10**7) ** 2

    cert_ctx = _build_b2_cert_ctx(
        m_cert=M_CERT,
        max_h=max_h,
        l_vals=L_vals,
        y2_frac=y2_frac,
        s_prefix=S_y2_prefix,
    )
    # Smoke-test single-argument blind API certify_threshold_blind(h) with zero context
    assert certify_threshold_blind(32)[0] == 912
    for h_sm, exp_sm in ((1, 13), (2, 13), (8, 36), (16, 124), (24, 340)):
        n_sm, c_prev_sm, c_lb_sm, _, _, _ = certify_threshold_blind(h_sm, ctx=cert_ctx)
        assert n_sm == exp_sm, f"Short-lag blind N_+({h_sm}) mismatch: {n_sm} != {exp_sm}"
        assert c_prev_sm < 0 < c_lb_sm
    assert certify_threshold_blind(1)[0] == 13
    assert certify_threshold_blind(24)[0] == 340

    # (h, expected_N_+(h), strict_prev_ub, strict_unif_lb, rounded_S_sqrt_h_Ah_x100, rounded_root_x1e6)
    pos_cases = (
        (32, 912, Fraction(-254_700, 10**12), Fraction(530_560, 10**12), 90_570, 1_237_371),
        (40, 9_307, Fraction(-476_200, 10**15), Fraction(442_000, 10**15), 928_819, 1_256_667),
        (41, 7_494, Fraction(-654_400, 10**15), Fraction(1_147_000, 10**15), 748_401, 1_243_098),
        (48, 15_351, Fraction(-174_900, 10**15), Fraction(70_200, 10**15), 1_534_545, 1_222_394),
        (64, 284_154, Fraction(-37_760, 10**18), Fraction(13_750, 10**18), 28_412_784, 1_216_779),
        (96, 9_710_626, Fraction(-9_854, 10**22), Fraction(9_509, 10**22), 971_061_979, 1_182_453),
        (128, 6_334_673_162, Fraction(-8_518, 10**30), Fraction(7_817, 10**31), 633_467_314_772, 1_192_823),
        (
            256,
            1_589_097_205_322_085_199,
            Fraction(-1_777, 10**56),
            Fraction(1_160, 10**54),
            158_909_720_532_208_519_112,
            1_177_872,
        ),
    )

    print(
        "\n[EXACT / CERTIFIED PASS] General permanent-positivity threshold N_+(h) "
        "(Cor. cor:permanent-positivity, blind certifier, M=512 for h<=128, M=1024 for h=256 + RS tail):"
    )
    print(
        f"  {'h':>3} | {'N_+(h) [blind exact]':>25} | {'C_{N+-1,h} ub [exact]':>21} | "
        f"{'C_{>=N+,h} lb [exact]':>21} | {'S*sqrt(h/A_h)':>28} | {'N_+(h)^(1/h)':>12}"
    )
    print("  " + "-" * 124)
    for h, expected_n_plus, prev_ub_lim, unif_lb_lim, asymp_x100, root_x1e6 in pos_cases:
        n_plus, c_prev_ub, c_unif_lb, _, _, _ = certify_threshold_blind(h, ctx=cert_ctx)
        assert n_plus == expected_n_plus, f"Blind N_+(h) mismatch at h={h}: {n_plus} != {expected_n_plus}"
        assert c_prev_ub < prev_ub_lim < 0, f"Negativity check failed for h={h}"
        assert c_unif_lb > unif_lb_lim > 0, f"Uniform positivity check failed for h={h}"

        # Exact Fraction brackets for S*sqrt(h/A_h) and N_+(h)^(1/h)
        A_1024_h = sum(y2_frac[i] * y2_frac[i + h] for i in range(M_CERT))
        A_lo_h, A_hi_h = A_1024_h, A_1024_h + (r_rat ** h) * eps_B_max
        sq_lo = h * (S_lo * S_lo) / A_hi_h
        sq_hi = h * (S_hi * S_hi) / A_lo_h
        assert (
            Fraction(2 * asymp_x100 - 1, 200) ** 2
            < sq_lo
            <= sq_hi
            < Fraction(2 * asymp_x100 + 1, 200) ** 2
        ), f"Asymptotic S*sqrt(h/A_h) bracket failed for h={h}"
        assert (
            Fraction(2 * root_x1e6 - 1, 2 * 10**6) ** h
            < n_plus
            < Fraction(2 * root_x1e6 + 1, 2 * 10**6) ** h
        ), f"Root N_+(h)^(1/h) bracket failed for h={h}"

        asymp_str = f"{asymp_x100 // 100:,}.{asymp_x100 % 100:02d}"
        prev_str = f"{float(prev_ub_lim):+.4e}"
        unif_str = f"{float(unif_lb_lim):+.4e}"
        assert c_prev_ub < Fraction(prev_str) < 0, f"Printed upper bound failed for h={h}: {prev_str}"
        assert c_unif_lb > Fraction(unif_str) > 0, f"Printed lower bound failed for h={h}: {unif_str}"
        print(
            f"  {h:3d} | {n_plus:25,d} | < {prev_str:>19} | "
            f"> {unif_str:>19} | {asymp_str:>28} | {root_x1e6 / 10**6:12.6f}"
        )
    print(f"  Asymptotic growth rate limit sqrt(e/2) = {math.sqrt(math.e / 2):.6f} (certified in (1.1658215, 1.1658225)).")

    # 2C(3e) [EXACT / CERTIFIED] Consecutive-descent criterion 96-step sweep h = 32..128 (Prop. prop:descent-criterion)
    t_sweep0 = time.perf_counter()
    sweep_res: dict[int, tuple[int, Fraction, Fraction, Fraction, Fraction, int]] = {}
    for h_s in range(32, 129):
        sweep_res[h_s] = certify_threshold_blind(h_s, ctx=cert_ctx)

    s_512, s_hi_512, _ = cert_ctx["pos_params"][512]  # type: ignore[index]
    scale_dh = 10**20
    descent_count = 0
    ascent_count = 0
    criterion_matches = 0
    midpoint_sep_certs = 0
    for h_s in range(32, 128):
        n_h, _, _, a_h_lo, a_h_hi, _ = sweep_res[h_s]
        n_h1, _, _, a_h1_lo, a_h1_hi, _ = sweep_res[h_s + 1]
        actual_descent = n_h1 < n_h
        if h_s * a_h1_lo > (h_s + 1) * a_h_hi:
            pred_descent = True
        elif h_s * a_h1_hi < (h_s + 1) * a_h_lo:
            pred_descent = False
        else:
            raise AssertionError(f"Ambiguous A_h interval for h={h_s}")

        assert actual_descent == pred_descent, (
            f"Descent criterion mismatch at h={h_s}: actual={actual_descent} ({n_h} -> {n_h1}), pred={pred_descent}"
        )
        criterion_matches += 1
        if actual_descent:
            descent_count += 1
            # Exact rational brackets for D_h and D_{h+1} give unambiguous midpoint N_sep = floor((D_h + D_{h+1})/2)
            dh_lo = _floor_sqrt_scaled(h_s * s_512 * s_512, a_h_hi, scale_dh)
            dh_hi = _floor_sqrt_scaled(h_s * s_hi_512 * s_hi_512, a_h_lo, scale_dh) + 1
            dh1_lo = _floor_sqrt_scaled((h_s + 1) * s_512 * s_512, a_h1_hi, scale_dh)
            dh1_hi = _floor_sqrt_scaled((h_s + 1) * s_hi_512 * s_hi_512, a_h1_lo, scale_dh) + 1
            n_sep_lo = (dh_lo + dh1_lo) // (2 * scale_dh)
            n_sep_hi = (dh_hi + dh1_hi) // (2 * scale_dh)
            assert n_sep_lo == n_sep_hi, f"Ambiguous midpoint N_sep at h={h_s}"
            n_sep = n_sep_lo
            assert n_sep - (h_s + 1) > 512, f"Separating midpoint window violated at h={h_s}"

            c_sep_ub_h = (
                a_h_hi
                - (s_512 / n_sep) * (s_512 - S_y2_prefix[h_s])
                - Fraction(h_s) * (s_512 * s_512) / (n_sep * n_sep)
            )
            c_sep_lb_h1 = (
                a_h1_lo
                - (s_hi_512 / n_sep) * (s_hi_512 - S_y2_prefix[h_s + 1])
                - Fraction(h_s + 1) * (s_hi_512 * s_hi_512) / (n_sep * n_sep)
            )
            assert c_sep_ub_h < 0 < c_sep_lb_h1, (
                f"Midpoint separation margin failed at h={h_s}: N_sep={n_sep}"
            )
            assert n_h1 <= n_sep < n_h
            midpoint_sep_certs += 1
        else:
            ascent_count += 1

    t_sweep = time.perf_counter() - t_sweep0
    assert descent_count == 27 and ascent_count == 69 and criterion_matches == 96
    assert midpoint_sep_certs == 27
    print(
        f"\n[EXACT / CERTIFIED PASS] Consecutive-descent sweep h = 32..128 (Prop. prop:descent-criterion, {t_sweep:.3f}s):"
    )
    print(
        f"  Blind certifier + interval-certified h*A_{{h+1}} > (h+1)*A_h: "
        f"{criterion_matches}/96 exact matches ({descent_count} descents, {ascent_count} ascents); "
        f"midpoint N=floor((D_h+D_{{h+1}})/2) margin certified on {midpoint_sep_certs}/{descent_count} descents."
    )

    # 2C(3f) [EXACT / CERTIFIED] Transfer Benchmark on second decreasing deterministic sequence z_n = (3/4)^n
    q_tr = Fraction(3, 4)
    s_tr = Fraction(3)
    b_tr = Fraction(9, 7)
    assert -s_tr * s_tr / b_tr == Fraction(-7)

    def exact_c_geom(n_val: int, h_val: int) -> Fraction:
        a_hm = b_tr * (q_tr ** h_val) * (1 - q_tr ** (2 * (n_val - h_val)))
        s_n = s_tr * (1 - q_tr ** n_val)
        s_nmh = s_tr * (1 - q_tr ** (n_val - h_val))
        s_h = s_tr * (1 - q_tr ** h_val)
        return a_hm - (s_n / n_val) * (s_nmh - s_h) - Fraction(h_val) * (s_n * s_n) / (n_val * n_val)

    def unif_lb_geom(n_val: int, h_val: int) -> Fraction:
        a_hm = b_tr * (q_tr ** h_val) * (1 - q_tr ** (2 * (n_val - h_val)))
        return a_hm - (s_tr * s_tr * (q_tr ** h_val)) / n_val - Fraction(h_val) * (s_tr * s_tr) / (n_val * n_val)

    # Cross-check closed-form C_{N, h} against direct summation
    for n_chk, h_chk in ((39, 10), (50, 10), (214, 20)):
        z_seq = [q_tr ** k for k in range(1, n_chk + 1)]
        z_bar = sum(z_seq) / n_chk
        c_dir = sum((z_seq[i] - z_bar) * (z_seq[i + h_chk] - z_bar) for i in range(n_chk - h_chk))
        assert c_dir == exact_c_geom(n_chk, h_chk), f"Closed-form C_{{N,h}} mismatch at N={n_chk}, h={h_chk}"

    # Macro-lag lambda = 1/2 check at N = 1,000, h = 500
    n_mac_tr, h_mac_tr = 1_000, 500
    s_n_tr = s_tr * (1 - q_tr ** n_mac_tr)
    b_n_tr = b_tr * (1 - q_tr ** (2 * n_mac_tr))
    var_n_tr = b_n_tr / n_mac_tr - (s_n_tr / n_mac_tr) ** 2
    scaled_macro_tr = n_mac_tr * exact_c_geom(n_mac_tr, h_mac_tr) / ((n_mac_tr - h_mac_tr) * var_n_tr)
    assert Fraction(-7_049_346, 10**6) < scaled_macro_tr < Fraction(-7_049_345, 10**6)

    # Blind threshold certification for z_n = (3/4)^n at h in {10, 20, 30}
    tr_cases = (
        (10, 39, Fraction(-3_183, 10**6), Fraction(236, 10**6), 3_525_68, 1_106_170),
        (20, 214, Fraction(-2_418, 10**8), Fraction(1_342, 10**8), 21_011_23, 1_018_503),
        (30, 1_088, Fraction(-3_827, 10**10), Fraction(384, 10**10), 108_440_30, 1_003_317),
    )
    print(
        "\n[EXACT / CERTIFIED PASS] Transfer Benchmark z_n = (3/4)^n "
        f"(Rem. rem:transfer-benchmark, S=3, B=9/7, -S^2/B=-7, N=1000 macro-lag={float(scaled_macro_tr):.6f}):"
    )
    for h_tr, exp_n_tr, prev_lim_tr, lb_lim_tr, dh_x1e4, ratio_x1e6 in tr_cases:
        # D_h^2 = 7 * h * (4/3)^h
        dh_sq_tr = Fraction(7 * h_tr) * (Fraction(4, 3) ** h_tr)
        n_cur_tr = max(_ceil_sqrt_fraction(dh_sq_tr, Fraction(1)), h_tr + 2)
        while unif_lb_geom(n_cur_tr, h_tr) <= 0:
            n_cur_tr += 1
        while n_cur_tr - 1 > h_tr and unif_lb_geom(n_cur_tr - 1, h_tr) > 0:
            n_cur_tr -= 1
        assert n_cur_tr == exp_n_tr, f"Transfer N_+(z; {h_tr}) mismatch: {n_cur_tr} != {exp_n_tr}"
        c_prev_tr = exact_c_geom(n_cur_tr - 1, h_tr)
        c_lb_tr = unif_lb_geom(n_cur_tr, h_tr)
        assert c_prev_tr < prev_lim_tr < 0
        assert c_lb_tr > lb_lim_tr > 0
        assert Fraction(2 * dh_x1e4 - 1, 2 * 10**4) ** 2 < dh_sq_tr < Fraction(2 * dh_x1e4 + 1, 2 * 10**4) ** 2
        assert (
            Fraction(2 * ratio_x1e6 - 1, 2 * 10**6) ** 2
            < Fraction(n_cur_tr * n_cur_tr) / dh_sq_tr
            < Fraction(2 * ratio_x1e6 + 1, 2 * 10**6) ** 2
        )
        prev_tr_s = f"{float(prev_lim_tr):+.3e}"
        lb_tr_s = f"{float(lb_lim_tr):+.3e}"
        assert c_prev_tr < Fraction(prev_tr_s) < 0
        assert c_lb_tr > Fraction(lb_tr_s) > 0
        print(
            f"  h={h_tr:2d}: N_+(z;h)={n_cur_tr:4d} (D_h~{dh_x1e4/10**4:9.4f}, N_+/D_h~{ratio_x1e6/10**6:.6f}, "
            f"C_{{N+-1}} < {prev_tr_s}, C_{{>=N+}} > {lb_tr_s})"
        )

    # 2C(2) & 2C(3b) [EXACT multi-lag punctuated identity] + [EMPIRICAL multi-lag autocorrelations]
    print(f"\n[EXACT + EMPIRICAL] Theorem 2C (b >= 3 on L_n, N = {N_LCM:,}, lags h = 1, 2, 3):")
    print(
        f"  {'b':>3} | {'exact h=1 [exact]':>17} | {'exact h=2 [exact]':>17} | "
        f"{'ac1 [emp]':>9} (1/b)   | {'ac2 [emp]':>9} (1/b^2) | {'ac3 [emp]':>9} (1/b^3)"
    )
    print("  " + "-" * 96)
    for b in (3, 4, 5, 6, 10):
        rem = [pow(b, n, L_vals[n - 1]) for n in range(1, N_LCM + 1)]
        ys = [rem[i] / L_vals[i] for i in range(N_LCM)]

        # Verify exact multi-lag identity y_{n+h} = {b^h y_n} whenever {n+1..n+h} has no prime power
        exact_counts: dict[int, tuple[int, int]] = {}
        for h in (1, 2, 3):
            bh = pow(b, h)
            hits = 0
            eligible = 0
            for idx in range(N_LCM - h):
                if not any(is_pp[idx + j] for j in range(1, h + 1)):
                    eligible += 1
                    assert L_vals[idx + h] == L_vals[idx]
                    assert rem[idx + h] == (bh * rem[idx]) % L_vals[idx + h]
                    hits += 1
            assert hits == eligible
            exact_counts[h] = (hits, eligible)

        ac1 = sample_autocorr(ys, 1)
        ac2 = sample_autocorr(ys, 2)
        ac3 = sample_autocorr(ys, 3)
        h1_s = f"{exact_counts[1][0]}/{exact_counts[1][1]}"
        h2_s = f"{exact_counts[2][0]}/{exact_counts[2][1]}"
        print(
            f"  {b:3d} | {h1_s:>17} | {h2_s:>17} | "
            f"{ac1:9.5f} ({1/b:.4f}) | {ac2:9.5f} ({1/b**2:.4f}) | {ac3:9.5f} ({1/b**3:.4f})"
        )

    # 2C(3g) [EMPIRICAL] Conditional Prop. prop:2D-b3 numerical evidence at b = 3 up to N = 50,000
    N_B3_MAX = 50_000
    spf_b3 = list(range(N_B3_MAX + 1))
    for i_p in range(2, math.isqrt(N_B3_MAX) + 1):
        if spf_b3[i_p] == i_p:
            for j_p in range(i_p * i_p, N_B3_MAX + 1, i_p):
                if spf_b3[j_p] == j_p:
                    spf_b3[j_p] = i_p

    L_b3 = 1
    rem_b3 = 0
    ys_b3: list[float] = []
    for n_b3 in range(1, N_B3_MAX + 1):
        p_b3 = spf_b3[n_b3]
        is_pp_b3 = False
        if n_b3 >= 2:
            t_b3 = n_b3
            while t_b3 % p_b3 == 0:
                t_b3 //= p_b3
            is_pp_b3 = t_b3 == 1
        if is_pp_b3:
            L_b3 *= p_b3
            rem_b3 = pow(3, n_b3, L_b3)
        else:
            rem_b3 = (3 * rem_b3) % L_b3
        if n_b3 <= N_LCM:
            assert L_b3 == L_vals[n_b3 - 1]
            assert rem_b3 == pow(3, n_b3, L_b3)
        bl_b3 = L_b3.bit_length()
        if bl_b3 <= 60:
            ys_b3.append(rem_b3 / L_b3)
        else:
            shift_b3 = bl_b3 - 60
            ys_b3.append((rem_b3 >> shift_b3) / (L_b3 >> shift_b3))

    print("\n[EMPIRICAL] Conditional Proposition prop:2D-b3 (b = 3, y_n = {3^n / L_n} for n <= 50,000):")
    for n_chk_b3 in (20_000, 50_000):
        sub_b3 = ys_b3[:n_chk_b3]
        ks_b3 = ks_uniform(sub_b3)
        ac1_b3 = sample_autocorr(sub_b3, 1)
        ac2_b3 = sample_autocorr(sub_b3, 2)
        ac3_b3 = sample_autocorr(sub_b3, 3)
        print(
            f"  N={n_chk_b3:6,d}: KS={ks_b3:.6f}, "
            f"ac1={ac1_b3:.6f} (1/3=0.333333), "
            f"ac2={ac2_b3:.6f} (1/9=0.111111), "
            f"ac3={ac3_b3:.6f} (1/27=0.037037)"
        )


# ---------------------------------------------------------------------------
# PART 3: Theorem 3 (P_b-adic Ratchet Collapse & Base 6 vs Base 10 Crossover)
# ---------------------------------------------------------------------------

def prime_concat_residues(n_terms: int, base: int) -> tuple[list[int], list[int], list[int]]:
    """Return (primes, D_b(n), r_b(n)) for n = 1..n_terms."""
    ps = first_n_primes(n_terms)
    ds: list[int] = []
    rs: list[int] = []
    cum = 0
    for p in ps:
        cum += digit_length(p, base)
        ds.append(cum)
        rs.append(pow(base, cum, p))
    return ps, ds, rs


def verify_theorem_3() -> None:
    print("\n" + "=" * 98)
    print("PART 3: P_b-ADIC RATCHET COLLAPSE & BASE 6 VS BASE 10 EXTINCTION CROSSOVER (EXACT)")
    print("=" * 98)

    # 3A. [EXACT] R_10 and R_6 keep-0 vs skip-0 prefixes
    for b in (10, 6):
        primes, _, r_list = prime_concat_residues(20, base=b)
        zeros = [(i + 1, primes[i]) for i, rv in enumerate(r_list) if rv == 0]
        digs_keep: list[int] = []
        digs_skip: list[int] = []
        for rv in r_list:
            d_rv = digits_in_base(rv, b)
            digs_keep.extend(d_rv)
            if rv != 0:
                digs_skip.extend(d_rv)
        s_keep = "".join(str(x) for x in digs_keep[:24])
        s_skip = "".join(str(x) for x in digs_skip[:24])
        print(f"[EXACT] Base {b:2d}: zeros={zeros}, R_{b}^keep = 0.{s_keep}..., R_{b}^skip = 0.{s_skip}...")

    # 3B. [EXACT] Full iterated residue collapse for b = 10 and b = 6 (N = 10,000 primes)
    N = 10_000
    absorbed_by_level: dict[int, dict[int, int]] = {}
    extinction_level: dict[int, int] = {}

    for b in (10, 6):
        b_primes = prime_factors_list(b)
        v_b = {q: v_p(b, q) for q in b_primes}
        _, _, r1 = prime_concat_residues(N, base=b)

        print(f"\n--- [EXACT] Iterated Residue Collapse: b = {b} (P_b = {b_primes}, N = {N:,} primes) ---")
        p_cols = " ".join(f"E[v_{q}]" for q in b_primes)
        div_cols = " ".join(f"%{q}|x" for q in b_primes)
        print(
            f"{'Lvl':>3} | {'Alive':>6} | {'New0':>5} | {'CumAbs':>6} ({'Abs%':>6}) | {'max(x)':>7} | "
            f"{'med(x)':>7} | {'mean(u)':>8} | {p_cols} | {div_cols}"
        )
        print("-" * 100)

        cur = r1
        ratchet_checks = 0
        u_descent_checks = 0
        zero_char_checks = 0
        absorbed_by_level[b] = {}

        level = 1
        while cur and level <= 25:
            nonzero = [x for x in cur if x > 0]
            new_zeros = len(cur) - len(nonzero)
            cum_abs = N - len(nonzero)
            abs_pct = 100.0 * cum_abs / N
            absorbed_by_level[b][level] = cum_abs

            if not nonzero:
                print(f"{level:3d} | {0:6d} | {new_zeros:5d} | {cum_abs:6d} ({abs_pct:6.2f}%) |       0 |     0.0 |      0.0 |")
                extinction_level[b] = level
                break

            max_x = max(nonzero)
            med_x = statistics.median(nonzero)
            u_vals = [split_b_smooth(x, b_primes)[1] for x in nonzero]
            mean_u = statistics.mean(u_vals)
            mean_vp = " ".join(f"{statistics.mean(v_p(x, q) for x in nonzero):6.3f}" for q in b_primes)
            div_pct = " ".join(f"{100.0 * sum(1 for x in nonzero if x % q == 0) / len(nonzero):5.1f}%" for q in b_primes)
            print(
                f"{level:3d} | {len(nonzero):6d} | {new_zeros:5d} | {cum_abs:6d} ({abs_pct:6.2f}%) | {max_x:7d} | "
                f"{med_x:7.1f} | {mean_u:8.1f} | {mean_vp} | {div_pct}"
            )

            nxt: list[int] = []
            cum_D = 0
            for x in nonzero:
                cum_D += digit_length(x, b)
                y = pow(b, cum_D, x)
                assert 0 <= y < x, "Strict magnitude descent violated!"

                star_holds = all(cum_D * v_b[q] >= v_p(x, q) for q in b_primes)
                if star_holds:
                    _, ux = split_b_smooth(x, b_primes)
                    zero_char_checks += 1
                    assert (y == 0) == (ux == 1), f"Absorption criterion violated at b={b}, x={x}, y={y}"
                    if y > 0:
                        ratchet_checks += 1
                        for q in b_primes:
                            assert v_p(y, q) >= v_p(x, q), f"Ratchet violated at b={b}, q={q}, x={x}, y={y}"
                        _, uy = split_b_smooth(y, b_primes)
                        u_descent_checks += 1
                        assert uy < ux, f"Coprime descent violated at b={b}, x={x}, y={y}"
                nxt.append(y)
            cur = nxt
            level += 1

        print(
            f"[EXACT PASS] b={b}: Total extinction at Level {extinction_level[b]}! "
            f"Under (*): ratchet ({ratchet_checks:,}/{ratchet_checks:,}), "
            f"coprime descent ({u_descent_checks:,}/{u_descent_checks:,}), "
            f"absorption ({zero_char_checks:,}/{zero_char_checks:,}), 0 violations."
        )

    # 3C. [EXACT] Verify base 6 vs base 10 crossover numbers
    assert absorbed_by_level[6][2] == 82 and absorbed_by_level[10][2] == 86
    assert absorbed_by_level[6][3] == 897 and absorbed_by_level[10][3] == 741
    assert absorbed_by_level[6][5] == 5_056 and absorbed_by_level[10][5] == 4_179
    assert extinction_level[6] == 15 and extinction_level[10] == 16
    print(
        "\n[EXACT PASS] Base 6 vs Base 10 Crossover verified: "
        "Level 2 (82 vs 86), Level 3 (897 vs 741), Level 5 (5,056 vs 4,179), "
        "Total extinction Level 15 (b=6) vs Level 16 (b=10)."
    )


# ---------------------------------------------------------------------------
# PART 4: Independent Pure-Python prop:covered & Certified-vs-Simulation Experiment
# ---------------------------------------------------------------------------


def verify_prop_covered_independent() -> None:
    """
    Independent pure-Python (Fraction + integer trial division, zero sieve or helper shortcuts)
    verification of Proposition prop:covered and Conjecture conj:global-mean consistency.
    """
    print("\n" + "=" * 98)
    print("PART 4A: INDEPENDENT PURE-PYTHON VERIFICATION OF PROP. COVERED (FRACTION / ZERO SHORTCUTS)")
    print("=" * 98)

    def _ind_lpf_and_prime(n: int) -> tuple[int, bool]:
        if n < 2:
            return (1, False)
        rem = n
        max_p = 1
        d = 2
        while d * d <= rem:
            while rem % d == 0:
                max_p = d
                rem //= d
            d += 1 if d == 2 else 2
        if rem > 1:
            max_p = rem
        return (max_p, max_p == n)

    def _ind_base_primes(b: int) -> list[int]:
        ps: list[int] = []
        rem = b
        d = 2
        while d * d <= rem:
            if rem % d == 0:
                ps.append(d)
                while rem % d == 0:
                    rem //= d
            d += 1 if d == 2 else 2
        if rem > 1:
            ps.append(rem)
        return ps

    def _ind_mult_order(b: int, m: int) -> int:
        if m == 1:
            return 1
        cur = b % m
        ord_val = 1
        while cur != 1:
            cur = (cur * b) % m
            ord_val += 1
        return ord_val

    def _ind_j_table(b: int, k: int) -> tuple[int, dict[int, int], Fraction, Fraction]:
        b_ps = _ind_base_primes(b)
        m = k
        for q in b_ps:
            while m % q == 0:
                m //= q
        om = _ind_mult_order(b, m)
        d_bk = om // math.gcd(om, k)
        L = math.lcm(k, om)
        bk = pow(b, k, k)
        j_map: dict[int, int] = {}
        zero_cnt = 0
        for r in range(L):
            if math.gcd(r, L) == 1:
                rhs = (pow(b, k * r, k) - bk) % k
                j_val = (rhs * pow(r, -1, k)) % k
                j_map[r] = j_val
                if j_val == 0:
                    zero_cnt += 1
        phi_L = len(j_map)
        mu_bk = Fraction(sum(j_map.values()), k * phi_L)
        rho_bk = Fraction(zero_cnt, phi_L)
        # Verify Euler phi independently by coprime count
        phi_d = sum(1 for x in range(1, d_bk + 1) if math.gcd(x, d_bk) == 1)
        assert rho_bk == Fraction(1, phi_d)
        return L, j_map, mu_bk, rho_bk

    bases_range = tuple(range(2, 11))  # b = 2..10
    K_max_ind = 12
    bk_pairs_checked = 0
    half = Fraction(1, 2)
    c_table: dict[tuple[int, int], tuple[int, dict[int, int], Fraction]] = {}

    for b in bases_range:
        c_acc = Fraction(0)
        for k in range(1, K_max_ind + 1):
            L, j_map, mu_k, _ = _ind_j_table(b, k)
            c_table[(b, k)] = (L, j_map, mu_k)
            c_acc += (half - mu_k) / k
            assert c_acc > 0, f"Expected positive C_b(K+1) at b={b}, K={k}"
            bk_pairs_checked += 1

    # Exact Fraction check of partition A_b(N) vs B_b(N), two-sum identity,
    # non-wrap-around inequality j_b(k, r)/k + b^k/(kp) < 1 for p > b^k,
    # and finite-K covered sum over 2 <= b <= 10 and 2 <= n <= 2,500.
    N_IND = 2_500
    K_CUTS = (2, 4, 6)
    lpf_cache = {n: _ind_lpf_and_prime(n) for n in range(1, N_IND + 1)}

    total_bn_checked = 0
    total_cov_checked = 0
    total_nowrap_checked = 0
    total_kcut_checked = 0

    for b in bases_range:
        sum_tot = Fraction(-1, 2)  # n = 1 has (b^1 mod 1)/1 - 1/2 = -1/2
        sum_cov = Fraction(0)
        sum_comp = Fraction(-1, 2)  # n = 1 lies in B_b(N)
        cov_count = 0
        comp_count = 1

        cov_k_direct: dict[int, Fraction] = {K: Fraction(0) for K in K_CUTS}
        cov_k_crt: dict[int, Fraction] = {K: Fraction(0) for K in K_CUTS}

        for n in range(2, N_IND + 1):
            total_bn_checked += 1
            val_frac = Fraction(pow(b, n, n), n) - half
            sum_tot += val_frac
            p_max, _ = lpf_cache[n]
            k = n // p_max
            is_cov = (b % p_max != 0) and (k % p_max != 0) and (pow(b, k) < n)
            if is_cov:
                total_cov_checked += 1
                cov_count += 1
                sum_cov += val_frac

                if k <= K_max_ind:
                    L_k, j_map_k, _ = c_table[(b, k)]
                    r_mod = p_max % L_k
                    assert r_mod in j_map_k
                    j_val = j_map_k[r_mod]
                    raw_shift = Fraction(j_val, k) + Fraction(pow(b, k), n)
                    # Check exact Theorem 1A identity (with or without mod-1 wrap)
                    wrapped = raw_shift - (raw_shift.numerator // raw_shift.denominator)
                    assert Fraction(pow(b, n, n), n) == wrapped

                    # Key Prop. prop:covered(2) lemma: p > b^k => NO wrap-around (raw_shift < 1)
                    if p_max > pow(b, k):
                        total_nowrap_checked += 1
                        assert raw_shift < 1, (
                            f"Unexpected wrap-around at b={b}, k={k}, p={p_max}: {raw_shift}"
                        )
                        assert Fraction(pow(b, n, n), n) == raw_shift

                    for K in K_CUTS:
                        if k <= K:
                            cov_k_direct[K] += val_frac
                            cov_k_crt[K] += wrapped - half
            else:
                comp_count += 1
                sum_comp += val_frac

        assert cov_count + comp_count == N_IND
        assert sum_tot == sum_cov + sum_comp
        for K in K_CUTS:
            total_kcut_checked += 1
            assert cov_k_direct[K] == cov_k_crt[K]
            assert cov_k_direct[K] < 0

    print(
        f"[EXACT PASS] Proposition prop:covered independent pure-Fraction check: "
        f"{bk_pairs_checked} (b,k) pairs (2<=b<=10, 1<=k<=12), "
        f"{total_bn_checked:,} (b,n) integers (N={N_IND:,}), "
        f"{total_cov_checked:,} covered elements ({total_nowrap_checked:,} p>b^k no-wrap checks), "
        f"and {total_kcut_checked} finite-K sums verified with 0 exceptions."
    )


def verify_certified_vs_simulation_crossover() -> None:
    """
    Reproducible experiment comparing the certified rational bracket of Prop. prop:2D-b2
    against direct finite-N sample autocorrelation simulation rhohat_h(2; N) across
    lags h in {1, 2, 4, 8, 16, 32, 64, 128} and tolerances eps in {1e-4, 1e-6, 1e-8}.
    """
    print("\n" + "=" * 98)
    print("PART 4B: CERTIFIED BRACKET (PROP. 2D-b2) VS DIRECT SIMULATION CROSSOVER EXPERIMENT")
    print("=" * 98)

    M_MIN = 101
    M_REF = 512
    H_LAGS = (1, 2, 4, 8, 16, 32, 64, 128)
    TOLS = (Fraction(1, 10**4), Fraction(1, 10**6), Fraction(1, 10**8))
    r_rat = Fraction(864, 1000)

    # Exact Fraction reference terms y_1..y_{M_REF + max(H_LAGS)}
    need_ref = M_REF + max(H_LAGS)
    L_ref = 1
    y_ref: list[Fraction] = [Fraction(0)]
    for n in range(1, need_ref + 1):
        L_ref = math.lcm(L_ref, n)
        y_ref.append(Fraction(pow(2, n, L_ref), L_ref))

    S_pref_ref = [Fraction(0)]
    B_pref_ref = [Fraction(0)]
    for n in range(1, need_ref + 1):
        S_pref_ref.append(S_pref_ref[-1] + y_ref[n])
        B_pref_ref.append(B_pref_ref[-1] + y_ref[n] * y_ref[n])

    S_inf_q = S_pref_ref[M_REF]
    B_inf_q = B_pref_ref[M_REF]

    # Also build actual sequence up to N_SIM_CHECK = 25,000 for direct verification at eps = 1e-4
    N_SIM_CHECK = 25_000
    L_sim = 1
    y_sim_f: list[float] = [0.0]
    for n in range(1, N_SIM_CHECK + 1):
        L_sim = math.lcm(L_sim, n)
        y_sim_f.append(pow(2, n, L_sim) / L_sim)
    S_sim_p = [0.0]
    B_sim_p = [0.0]
    for n in range(1, N_SIM_CHECK + 1):
        S_sim_p.append(S_sim_p[-1] + y_sim_f[n])
        B_sim_p.append(B_sim_p[-1] + y_sim_f[n] * y_sim_f[n])

    B_101 = sum(y_ref[n] * y_ref[n] for n in range(1, M_MIN + 1))
    eps_B_101 = (r_rat ** (2 * M_MIN + 2)) / (1 - r_rat * r_rat)

    print(
        f"  {'h':>3} | {'N_cert':>6} | {'w_h(101)':>9} | "
        f"{'N_sim(1e-4)':>11} ({'save':>6}) | "
        f"{'N_sim(1e-6)':>11} ({'save':>8}) | "
        f"{'N_sim(1e-8)':>12} ({'save':>10})"
    )
    print("  " + "-" * 94)

    expected_sim: dict[int, tuple[int, int, int]] = {
        1: (24_877, 2_485_973, 248_595_531),
        2: (15_666, 1_563_318, 156_328_521),
        4: (10_720, 1_065_311, 106_524_373),
        8: (7_912, 778_036, 77_790_243),
        16: (1_024, 50_946, 5_397_883),
        32: (1_727, 12_793, 1_128_047),
        64: (2_531, 24_970, 249_358),
        128: (3_596, 35_330, 352_674),
    }

    for h in H_LAGS:
        A_101 = sum(y_ref[n] * y_ref[n + h] for n in range(1, M_MIN + 1))
        lo_101 = A_101 / (B_101 + eps_B_101)
        hi_101 = (A_101 + (r_rat ** h) * eps_B_101) / B_101
        w_101 = float(hi_101 - lo_101)
        assert w_101 < 1e-12 < 1e-8, f"Expected M=101 width < 1e-12 at h={h}, got {w_101}"
        n_cert = M_MIN + h

        A_ref_q = sum(y_ref[n] * y_ref[n + h] for n in range(1, M_REF + 1))
        rho_q = A_ref_q / B_inf_q
        S_h_q = S_pref_ref[h]
        A_ref_f = float(A_ref_q)
        rho_f = float(rho_q)
        S_inf_f = float(S_inf_q)
        B_inf_f = float(B_inf_q)
        S_h_f = float(S_h_q)

        def _abs_err_exact_tail(N_val: int) -> Fraction:
            c_num = (
                A_ref_q
                - (S_inf_q / N_val) * (S_inf_q - S_h_q)
                - Fraction(h) * (S_inf_q * S_inf_q) / (N_val * N_val)
            )
            v_den = B_inf_q - (S_inf_q * S_inf_q) / N_val
            return abs(Fraction(N_val, N_val - h) * (c_num / v_den) - rho_q)

        def _abs_err_sim_f(N_val: int) -> float:
            if N_val < M_REF + h:
                c_num = (
                    sum(y_sim_f[n] * y_sim_f[n + h] for n in range(1, N_val - h + 1))
                    - (S_sim_p[N_val] / N_val) * (S_sim_p[N_val - h] - S_h_f)
                    - h * (S_sim_p[N_val] ** 2) / (N_val * N_val)
                )
                v_den = B_sim_p[N_val] - (S_sim_p[N_val] ** 2) / N_val
            else:
                c_num = (
                    A_ref_f
                    - (S_inf_f / N_val) * (S_inf_f - S_h_f)
                    - h * (S_inf_f ** 2) / (N_val * N_val)
                )
                v_den = B_inf_f - (S_inf_f ** 2) / N_val
            return abs((N_val / (N_val - h)) * (c_num / v_den) - rho_f)

        n_sims: list[int] = []
        for eps_q in TOLS:
            lo_b, hi_b = M_REF + h, 10**10
            while lo_b < hi_b:
                mid_b = (lo_b + hi_b) // 2
                if _abs_err_exact_tail(mid_b) <= eps_q:
                    hi_b = mid_b
                else:
                    lo_b = mid_b + 1
            # For eps = 1e-4, also scan N <= N_SIM_CHECK on actual sequence to catch small-N excursions
            if eps_q == Fraction(1, 10**4):
                eps_f = float(eps_q)
                last_bad = h
                for n_chk in range(max(h + 2, 3), N_SIM_CHECK + 1):
                    if _abs_err_sim_f(n_chk) > eps_f:
                        last_bad = n_chk
                if last_bad + 1 != lo_b and last_bad >= M_REF + h:
                    raise AssertionError(f"Mismatch at h={h}: {last_bad + 1} vs {lo_b}")
                lo_b = max(lo_b, last_bad + 1) if lo_b >= M_REF + h and last_bad < M_REF + h else last_bad + 1
            n_sims.append(lo_b)

        assert tuple(n_sims) == expected_sim[h], f"Mismatch at h={h}: {n_sims} vs {expected_sim[h]}"
        assert n_cert < n_sims[0] < n_sims[1] < n_sims[2]
        print(
            f"  {h:3d} | {n_cert:6d} | {w_101:9.2e} | "
            f"{n_sims[0]:11,d} ({n_sims[0] / n_cert:5.1f}x) | "
            f"{n_sims[1]:11,d} ({n_sims[1] / n_cert:7.1f}x) | "
            f"{n_sims[2]:12,d} ({n_sims[2] / n_cert:9.1f}x)"
        )

    # Reproducible wall-clock measurement at h = 1, eps = 1e-4:
    # certified M=101 bracket (102 terms) vs direct simulation up to N_sim(1, 1e-4) = 24,877
    t0 = time.perf_counter()
    for _ in range(20):
        L_c = 1
        yc: list[Fraction] = [Fraction(0)]
        for n in range(1, 103):
            L_c = math.lcm(L_c, n)
            yc.append(Fraction(pow(2, n, L_c), L_c))
        Bc = sum(yc[n] * yc[n] for n in range(1, 102))
        Ac = sum(yc[n] * yc[n + 1] for n in range(1, 102))
        _ = (Ac / (Bc + eps_B_101), (Ac + r_rat * eps_B_101) / Bc)
    t_cert_ms = ((time.perf_counter() - t0) / 20.0) * 1000.0

    t0 = time.perf_counter()
    L_d = 1
    yd: list[float] = []
    for n in range(1, 24_878):
        L_d = math.lcm(L_d, n)
        yd.append(pow(2, n, L_d) / L_d)
    _ = sample_autocorr(yd, 1)
    t_sim_ms = (time.perf_counter() - t0) * 1000.0
    print(
        f"\n  [BENCH] h=1, eps=1e-4 wall-clock: certified (N_cert=102, exact Fraction) = {t_cert_ms:.3f} ms "
        f"vs direct sim (N_sim=24,877, float) = {t_sim_ms:.1f} ms ({t_sim_ms / t_cert_ms:.0f}x speedup)."
    )
    print(
        "[EXACT PASS] Certified bracket saves sequence terms & work starting at h=1 across all "
        "eps in {1e-4, 1e-6, 1e-8} (minimum savings 8.8x at the h=16 bias-cancellation dip; "
        "up to 2.44e6x at h=1, eps=1e-8)."
    )


def verify_new_lemmas_and_bounds() -> None:
    """Verify Prop. comp-bound, Lemma general-certified-bracket, and generalized Theorem 3."""
    print("\n" + "=" * 98)
    print("PART 5: UNCONDITIONAL COMPLEMENT BOUND, GENERAL CERTIFIED BRACKET & GENERALIZED RATCHET")
    print("=" * 98)

    # 1. Proposition prop:comp-bound (disjoint prime multiples & exact inequality)
    for b in (2, 3, 10):
        for N in (5_000, 10_000):
            primes = sieve_primes(N)
            prime_set = set(primes)
            covered: set[int] = set()
            disjoint_count = 0
            seen_disjoint: set[int] = set()
            k_max = int(math.log(N, b))
            for k in range(1, k_max + 1):
                if b**k >= N * k:
                    break
                # Largest prime factor of k
                lpf_k = 1
                tmp = k
                d = 2
                while d * d <= tmp:
                    while tmp % d == 0:
                        lpf_k = d
                        tmp //= d
                    d += 1
                if tmp > 1:
                    lpf_k = tmp
                p_min_cov = max(lpf_k, (b**k) // k)
                p0_disjoint = max(k_max, (b**k) // k)
                for p in primes:
                    if p > N // k:
                        break
                    if p > p_min_cov:
                        covered.add(k * p)
                    if p > p0_disjoint:
                        n_val = k * p
                        assert n_val not in seen_disjoint
                        seen_disjoint.add(n_val)
                        disjoint_count += 1
            comp_sum = Fraction(0)
            for n in range(1, N + 1):
                if n not in covered:
                    comp_sum += Fraction(pow(b, n, n), n) - Fraction(1, 2)
            delta_comp = abs(comp_sum) / N
            bound = Fraction(1, 2) - Fraction(disjoint_count, 2 * N)
            assert delta_comp <= bound < Fraction(1, 2), f"Failed comp-bound b={b}, N={N}"
            assert seen_disjoint <= covered
            _ = prime_set

    # 2. Lemma lem:general-certified-bracket on exact geometric sequence z_n = (3/4)^n
    r = Fraction(3, 4)
    M = 20
    B_lo = sum((r ** (2 * n)) for n in range(1, M))
    delta_B = (r ** (2 * M)) / (1 - r * r)
    for h in (1, 2, 4, 8):
        A_lo = sum((r ** (2 * n + h)) for n in range(1, M))
        delta_A = (r ** (2 * M + h)) / (1 - r * r)
        lo_br = A_lo / (B_lo + delta_B)
        hi_br = (A_lo + delta_A) / B_lo
        exact_rho = r**h
        assert lo_br <= exact_rho <= hi_br
        width = hi_br - lo_br
        bound_w = delta_A / B_lo + (A_lo * delta_B) / (B_lo * B_lo)
        assert width <= bound_w

    # 3. Generalized Lemma thm:3 on non-prime sequences: odd composites and Fibonacci numbers
    odd_composites = [n for n in range(9, 400, 2) if any(n % d == 0 for d in range(3, math.isqrt(n) + 1))]
    fibs: list[int] = [2, 3]
    while len(fibs) < 28:
        fibs.append(fibs[-1] + fibs[-2])
    for name, seq0 in (("odd_composites", odd_composites), ("fibonacci", fibs)):
        max_init = max(seq0)
        for b in (6, 10):
            seq = list(seq0)
            steps = 0
            while seq:
                steps += 1
                D = 0
                nxt: list[int] = []
                for x in seq:
                    D += len(digits_in_base(x, b))
                    y = pow(b, D, x)
                    if y > 0:
                        nxt.append(y)
                assert not nxt or max(nxt) < max(seq)
                seq = nxt
            assert 1 <= steps <= max_init, f"{name} b={b}: steps={steps} > {max_init}"
    print("[EXACT PASS] Prop. comp-bound, Lemma general-certified-bracket, and generalized Theorem 3 verified (0 errors).")


def main() -> None:
    t0 = time.perf_counter()
    verify_theorem_1()
    verify_theorem_2()
    verify_theorem_3()
    verify_prop_covered_independent()
    verify_certified_vs_simulation_crossover()
    verify_new_lemmas_and_bounds()
    print(f"\nALL PAPER 4 VERIFICATIONS PASSED in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
