#!/usr/bin/env python3
"""
verify_paper7.py
Self-contained verification script for Paper 7:
  "Inverse, Higher-Order, Fractional, and Vectorial Modular Residue Operators"

Uses pure Python 3 standard library plus the local `ceexp` package for
Legendre-symbol cross-checks and certified multi-map interval expansions.
Clearly separates EXACT THEOREM VERIFICATIONS from EMPIRICAL ESTIMATES.
"""
from __future__ import annotations

import math
import sys
import time
from fractions import Fraction
from pathlib import Path

# Allow running either with PYTHONPATH=src or directly from repo root.
_REPO_SRC = Path(__file__).resolve().parent.parent / "src"
if str(_REPO_SRC) not in sys.path:
    sys.path.insert(0, str(_REPO_SRC))

from ceexp import (  # noqa: E402
    certify_rational_interval,
    first_primes,
    legendre,
    ten_is_square_mod,
    verify_certificate,
)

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


def sieve_lpf(limit: int) -> list[int]:
    """Return array lpf[n] = largest prime factor of n (lpf[1] = 1)."""
    lpf = [0] * (limit + 1)
    lpf[1] = 1
    for i in range(2, limit + 1):
        if lpf[i] == 0:
            for j in range(i, limit + 1, i):
                lpf[j] = i
    return lpf


def split_b_smooth(n: int, b: int) -> tuple[int, int]:
    """Split n = s * u where s is b-smooth and gcd(u, b) = 1."""
    s = 1
    u = n
    temp = b
    d = 2
    while d * d <= temp:
        if temp % d == 0:
            while u % d == 0:
                u //= d
                s *= d
            while temp % d == 0:
                temp //= d
        d += 1
    if temp > 1:
        while u % temp == 0:
            u //= temp
            s *= temp
    return s, u


def rad_and_omega(b: int) -> tuple[int, int]:
    """Return (rad(b), omega(b)) for integer b >= 1."""
    rad = 1
    omega = 0
    x = b
    d = 2
    while d * d <= x:
        if x % d == 0:
            rad *= d
            omega += 1
            while x % d == 0:
                x //= d
        d += 1
    if x > 1:
        rad *= x
        omega += 1
    return rad, omega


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


def inverse_modular_residue(b: int, n: int) -> Fraction:
    """Exact N_b^{(-1)}(n) = ((b^{-1})^n mod n) / n for gcd(b, n) = 1."""
    if math.gcd(b, n) != 1:
        raise ValueError(f"gcd({b}, {n}) != 1")
    if n == 1:
        return Fraction(0)
    b_inv = pow(b, -1, n)
    return Fraction(pow(b_inv, n, n), n)


def kth_power_modular_residue(b: int, k: int, n: int) -> Fraction:
    """Exact N_b^{[k]}(n) = (b^{n^k} mod n) / n."""
    if n == 1:
        return Fraction(0)
    return Fraction(pow(b, pow(n, k), n), n)


def half_modular_residue(b: int, n: int) -> Fraction:
    """Exact N_b^{(1/2)}(n) = (b^{floor(n/2)} mod n) / n."""
    if n == 1:
        return Fraction(0)
    return Fraction(pow(b, n // 2, n), n)


def fractional_modular_residue(b: int, x: int, n: int) -> Fraction:
    """Exact N_b^{(1/x)}(n) = (b^{floor((n-1)/x)} mod n) / n."""
    if n == 1:
        return Fraction(0)
    return Fraction(pow(b, (n - 1) // x, n), n)


# ---------------------------------------------------------------------------
# Section 1: Inverse Modular Residue Operator N_b^{(-1)}(n)
# ---------------------------------------------------------------------------


def verify_section1_inverse(primes_200k: list[int], lpf_10k: list[int]) -> None:
    """Verify Theorems 1A, 1B, closed-form variance, and composite CRT law."""
    print("=" * 72)
    print("[SECTION 1] Inverse Modular Residue Operator N_b^{(-1)}(n)")
    print("=" * 72)

    # 1. Exact Fermat modular-inverse formula on primes p <= 30,000
    primes_30k = [p for p in primes_200k if p <= 30_000]
    bases = [2, 3, 4, 5, 6, 8, 9, 10, 12]
    prime_checks = 0
    for b in bases:
        for p in primes_30k:
            if b % p == 0:
                continue
            r = p % b
            c_r = pow(-r, -1, b)
            assert 1 <= c_r < b
            expected = Fraction(c_r, b) + Fraction(1, b * p)
            observed = inverse_modular_residue(b, p)
            assert observed == expected, f"Band formula fail: b={b}, p={p}"
            prime_checks += 1
    print(f"  [EXACT] Theorem 1 (Fermat Prime Inverse Formula) verified on {prime_checks:,} pairs (p <= 30,000).")

    # 2. Exact closed-form prime variance formula for 2 <= b <= 120
    var_table: dict[int, Fraction] = {}
    for b in range(2, 121):
        coprimes = [c for c in range(1, b) if math.gcd(c, b) == 1]
        phi_b = len(coprimes)
        mean_c = sum(Fraction(c, b) for c in coprimes) / phi_b
        assert mean_c == Fraction(1, 2), f"Mean != 1/2 at b={b}"
        var_direct = sum((Fraction(c, b) - Fraction(1, 2)) ** 2 for c in coprimes) / phi_b
        rad, omega = rad_and_omega(b)
        var_closed = Fraction(1, 12) + Fraction(((-1) ** omega) * rad, 6 * b * b)
        assert var_direct == var_closed, f"Variance mismatch at b={b}: {var_direct} vs {var_closed}"
        var_table[b] = var_closed
    assert var_table[2] == Fraction(0)
    assert var_table[3] == Fraction(1, 36)
    assert var_table[4] == Fraction(1, 16)
    assert var_table[5] == Fraction(1, 20)
    assert var_table[6] == Fraction(1, 9)
    assert var_table[10] == Fraction(1, 10)
    print(
        "  [EXACT] Closed-form prime variance sigma_b^2 = 1/12 + (-1)^omega(b)*rad(b)/(6b^2) "
        "verified for all 2 <= b <= 120."
    )
    print(
        "          Exact values: "
        + ", ".join(f"b={b}: {var_table[b]}" for b in (2, 3, 4, 5, 6, 8, 9, 10, 12))
    )

    # 3. Empirical prime mean & variance up to p <= 200,000
    print("  [EMP] Prime mean and variance convergence on p <= 200,000:")
    for b in (2, 3, 4, 5, 6, 10):
        vals = [float(inverse_modular_residue(b, p)) for p in primes_200k if b % p != 0]
        cnt = len(vals)
        emp_mean = sum(vals) / cnt
        emp_var = sum((v - emp_mean) ** 2 for v in vals) / cnt
        print(
            f"    b={b:2d} (primes={cnt:,}): mean={emp_mean:.6f} (lim 0.500000), "
            f"var={emp_var:.6f} (lim {float(var_table[b]):.6f} = {var_table[b]})"
        )

    # 4. Exact Composite Fermat-CRT Law for N_b^{(-1)}(kp)
    crt_checks = 0
    for b in (2, 3, 5, 10):
        for n in range(4, 10_001):
            if math.gcd(b, n) != 1:
                continue
            p = lpf_10k[n]
            k = n // p
            if k > 40 or p == 1 or k % p == 0:
                continue
            bk = b ** k
            r_bk = p % bk
            c_bk = pow(-r_bk, -1, bk)
            if k == 1:
                big_c = c_bk
            else:
                c_k = ((pow(b, k * (1 - p), k) - 1) * pow(p, -1, k)) % k
                # CRT combine big_c = c_bk (mod bk), big_c = c_k (mod k)
                t_crt = ((c_k - c_bk) * pow(bk, -1, k)) % k
                big_c = c_bk + bk * t_crt
            assert 1 <= big_c < k * bk
            rem_expected = (big_c * p + 1) // bk
            assert (big_c * p + 1) % bk == 0
            assert 1 <= rem_expected < n
            expected = Fraction(big_c, k * bk) + Fraction(1, k * bk * p)
            observed = inverse_modular_residue(b, n)
            assert observed == expected, f"Composite CRT fail: b={b}, k={k}, p={p}"
            crt_checks += 1
    print(f"  [EXACT] Composite Inverse Fermat-CRT Identity verified on {crt_checks:,} triples (n <= 10,000, k <= 40).")

    # 5. Exact Zero-Bias Symmetry over (Z / L^{(-1)} Z)^x & sharp exceptions
    sym_verified = 0
    for b in (2, 3, 4, 5, 6):
        for k in range(1, 16):
            if math.gcd(b, k) != 1:
                continue
            bk = b ** k
            w = mult_order(b, k)
            d = w // math.gcd(w, k)
            big_l = math.lcm(k * bk, w)
            if big_l > 120_000:
                continue
            sum_c = Fraction(0)
            tot = 0
            for p_rep in range(1, big_l + 1):
                if math.gcd(p_rep, big_l) != 1:
                    continue
                c_bk = pow(-(p_rep % bk), -1, bk)
                if k == 1:
                    big_c = c_bk
                else:
                    c_k = ((pow(b, k * (1 - p_rep), k) - 1) * pow(p_rep, -1, k)) % k
                    t_crt = ((c_k - c_bk) * pow(bk, -1, k)) % k
                    big_c = c_bk + bk * t_crt
                sum_c += Fraction(big_c, k * bk)
                tot += 1
            mu_inv = sum_c / tot
            g = math.gcd(k * bk, d)
            if g <= 2:
                assert mu_inv == Fraction(1, 2), f"Expected 1/2 at b={b}, k={k}, got {mu_inv}"
                sym_verified += 1
            elif (b, k) == (2, 5):
                assert g == 4 and mu_inv == Fraction(33, 64)
            elif (b, k) == (3, 7):
                assert g == 3 and mu_inv == Fraction(4375, 8748)
    print(
        f"  [EXACT] Inverse CRT symmetry mu_b^{{(-1)}}(k) = 1/2 verified on {sym_verified} pairs "
        f"with gcd(k*b^k, d_b(k)) | 2;"
    )
    print("          sharp exceptions verified: (b=2, k=5) -> 33/64, (b=3, k=7) -> 4375/8748.")

    # 6. Empirical global mean comparison M_b(N) (all & coprime) vs M_b^{(-1)}(N)
    print("  [EMP] Global Cesaro mean M_b(N) [all vs coprime] vs M_b^{(-1)}(N) at N = 100,000:")
    for b in (2, 3, 10):
        s_fwd_all = 0.0
        s_fwd_cop = 0.0
        s_inv = 0.0
        cnt_inv = 0
        for n in range(1, 100_001):
            v_fwd = pow(b, n, n) / n
            s_fwd_all += v_fwd
            if math.gcd(b, n) == 1:
                s_fwd_cop += v_fwd
                if n > 1:
                    s_inv += pow(pow(b, -1, n), n, n) / n
                cnt_inv += 1
        print(
            f"    b={b:2d}: M_b(10^5)={s_fwd_all / 100_000:.6f}, "
            f"M_b^cop(10^5)={s_fwd_cop / cnt_inv:.6f} vs "
            f"M_b^{{(-1)}}(10^5)={s_inv / cnt_inv:.6f} (coprime count={cnt_inv:,})"
        )


# ---------------------------------------------------------------------------
# Section 2: k-th Power Modular Residue Operator N_b^{[k]}(n)
# ---------------------------------------------------------------------------


def verify_section2_kth_power(primes_200k: list[int], lpf_10k: list[int]) -> None:
    """Verify Theorem 2 (Fermat prime congruence, composite CRT, torsion-kernel shift)."""
    print("=" * 72)
    print("[SECTION 2] k-th Power Modular Residue Operator N_b^{[k]}(n)")
    print("=" * 72)

    # 1. Fermat prime congruence b^{p^k} == b (mod p) for all primes p <= 20,000
    primes_20k = [p for p in primes_200k if p <= 20_000]
    inv_checks = 0
    for b in (2, 3, 5, 10):
        for p in primes_20k:
            base_val = pow(b, p, p)
            for k in (1, 2, 3, 4, 5, 7):
                if p > 2:
                    assert pow(p, k, p - 1) == p % (p - 1)
                if p <= 2_000 or k <= 3:
                    assert pow(b, p ** k, p) == base_val
                inv_checks += 1
    print(f"  [EXACT] Theorem 2 (Fermat Prime Congruence b^(p^k)==b mod p) verified on {inv_checks:,} (b, p, k) triples (p <= 20,000).")

    # 2. Composite Fermat-CRT Identity for N_b^{[k]}(mp)
    crt_checks = 0
    for b in (2, 3, 10):
        for k in (1, 2, 3):
            for n in range(4, 5_001):
                p = lpf_10k[n]
                m = n // p
                if m > 30 or p == 1 or (b * m) % p == 0:
                    continue
                rhs = (pow(b, (m ** k) * (p ** k), m) - pow(b, m ** k, m)) % m if m > 1 else 0
                j = (rhs * pow(p, -1, m)) % m if m > 1 else 0
                expected = (Fraction(j, m) + Fraction(pow(b, m ** k), n)) % 1
                observed = Fraction(pow(b, n ** k, n), n)
                assert observed == expected, f"k-th CRT fail: b={b}, k={k}, m={m}, p={p}"
                crt_checks += 1
    print(f"  [EXACT] Composite k-th Power Fermat-CRT Identity verified on {crt_checks:,} tuples (n <= 5,000).")

    # 3. Exact k-Torsion Kernel Density & Cofactor Bias Shift
    rho_checks = 0
    bias_checks = 0
    c_series: dict[tuple[int, int], Fraction] = {}
    sample_shifts: dict[tuple[int, int, int], tuple[Fraction, Fraction]] = {}
    for b in (2, 3, 10):
        for k in (1, 2, 3):
            c_val = Fraction(0)
            for m in range(1, 51):
                _, u = split_b_smooth(m, b)
                w = mult_order(b, u)
                d_k = w // math.gcd(w, m ** k)
                big_l = math.lcm(m, w)

                # Theoretical prediction via k-torsion kernel K_k(d_k)
                if d_k == 1:
                    ker_size = 1
                    phi_d = 1
                else:
                    ker_size = sum(
                        1
                        for r in range(1, d_k + 1)
                        if math.gcd(r, d_k) == 1 and pow(r, k, d_k) == 1
                    )
                    phi_d = euler_phi(d_k)
                pred_rho = Fraction(ker_size, phi_d)

                # Direct evaluation over (Z / L Z)^x
                zeros = 0
                tot = 0
                sum_j = Fraction(0)
                for r in range(1, big_l + 1):
                    if math.gcd(r, big_l) != 1:
                        continue
                    rhs = (pow(b, (m ** k) * (r ** k), m) - pow(b, m ** k, m)) % m if m > 1 else 0
                    j = (rhs * pow(r, -1, m)) % m if m > 1 else 0
                    tot += 1
                    if j == 0:
                        zeros += 1
                    sum_j += Fraction(j, m)
                obs_rho = Fraction(zeros, tot)
                obs_bias = Fraction(1, 2) - sum_j / tot
                assert obs_rho == pred_rho, f"rho^[k] mismatch: b={b}, k={k}, m={m}"
                rho_checks += 1
                if math.gcd(u, d_k) <= 2:
                    assert obs_bias == pred_rho / 2, f"bias^[k] mismatch: b={b}, k={k}, m={m}"
                    bias_checks += 1
                c_val += obs_bias / m
                if m in (5, 7, 13, 19, 25, 37):
                    sample_shifts[(b, k, m)] = (obs_rho, obs_bias)
            c_series[(b, k)] = c_val

    print(
        f"  [EXACT] k-Torsion Kernel Density rho_b^[k](m) verified on {rho_checks}/{rho_checks} pairs; "
        f"bias identity verified on {bias_checks}/{bias_checks} gcd(u, d_k) | 2 pairs."
    )
    for b in (2, 3, 10):
        print(
            f"          b={b:2d} C_b^[k](51): "
            + ", ".join(f"k={k}: {float(c_series[(b, k)]):.6f}" for k in (1, 2, 3))
        )
    print("          Selected cofactor shifts (b=2, m=19):",
          ", ".join(f"k={k}: rho={sample_shifts[(2, k, 19)][0]}, bias={sample_shifts[(2, k, 19)][1]}" for k in (1, 2, 3)))

    # 3b. Exact Divisibility Monotonicity along k | ell across 5,280 inclusions
    div_exps = (1, 2, 3, 4, 6, 12)
    div_pairs = [(k, ell) for k in div_exps for ell in div_exps if k < ell and ell % k == 0]
    assert len(div_pairs) == 12
    div_inclusions = 0
    div_bias_inclusions = 0
    for b in (2, 3, 5, 10):
        for m in range(1, 111):
            _, u = split_b_smooth(m, b)
            w = mult_order(b, u)
            units_w = [r for r in range(1, w + 1) if math.gcd(r, w) == 1]
            phi_w = len(units_w)
            d_map: dict[int, int] = {}
            zero_loci: dict[int, set[int]] = {}
            rho_map: dict[int, Fraction] = {}
            for k in div_exps:
                d_k = w // math.gcd(w, m ** k)
                d_map[k] = d_k
                target = 1 % d_k
                zset = {r for r in units_w if pow(r, k, d_k) == target}
                zero_loci[k] = zset
                rho_map[k] = Fraction(len(zset), phi_w)
            for k, ell in div_pairs:
                assert d_map[k] % d_map[ell] == 0
                assert zero_loci[k].issubset(zero_loci[ell]), (
                    f"Kernel inclusion failed: b={b}, m={m}, k={k}, ell={ell}"
                )
                assert rho_map[k] <= rho_map[ell]
                div_inclusions += 1
                if math.gcd(u, d_map[k]) <= 2:
                    assert math.gcd(u, d_map[ell]) <= 2
                    div_bias_inclusions += 1
            if (b, m) == (2, 37):
                # Explicit non-divisible counterexample: k=1,2,3 -> bias 1/24, 1/6, 1/8; k=6 -> 1/2
                assert rho_map[1] == Fraction(1, 12)
                assert rho_map[2] == Fraction(1, 3)
                assert rho_map[3] == Fraction(1, 4)
                assert rho_map[6] == Fraction(1)
                assert rho_map[2] > rho_map[3]  # non-monotone for 2 \nmid 3
    assert div_inclusions == 5_280
    print(
        f"  [EXACT] Divisibility Monotonicity (k | ell => K_k subseteq K_ell, rho^[k] <= rho^[ell]) "
        f"verified on {div_inclusions:,} inclusions ({div_bias_inclusions:,} with gcd(u, d_k) | 2);"
    )
    print("          non-divisible counterexample verified: (b=2, m=37) gives bias 1/24, 1/6, 1/8, 1/2 at k=1,2,3,6.")

    # 4. Empirical M_b^{[k]}(N) at N = 100,000 showing finite-N covered-window compression
    print("  [EMP] Global mean M_b^{[k]}(100,000) (covered window m < (log_b N)^{1/k} compresses with k):")
    for b in (2, 3, 10):
        means = []
        for k in (1, 2, 3):
            s = 0.0
            for n in range(1, 100_001):
                s += pow(b, n ** k, n) / n
            means.append(f"k={k}: {s / 100_000:.6f}")
        print(f"    b={b:2d}: " + ", ".join(means))


# ---------------------------------------------------------------------------
# Section 3: Half-Exponent Residue Operator N_b^{(1/2)}(n)
# ---------------------------------------------------------------------------


def _dickson_d1_mod(n: int, c: int, p: int) -> int:
    """Compute Dickson polynomial D_n(c, 1) mod p via binary Lucas ladder."""
    if n == 0:
        return 2 % p
    u, v = 2 % p, c % p
    for bit in bin(n)[2:]:
        if bit == "0":
            u, v = (u * u - 2) % p, (u * v - c) % p
        else:
            u, v = (u * v - c) % p, (v * v - 2) % p
    return u


def _fp2_pow_t(exp: int, c: int, p: int) -> tuple[int, int]:
    """Compute t^exp in F_p[t] / (t^2 - c*t + 1) as (a, b) representing a + b*t."""
    ra, rb = 1, 0
    ba, bb = 0, 1
    e = exp
    while e > 0:
        if e & 1:
            ra, rb = (
                (ra * ba - rb * bb) % p,
                (ra * bb + rb * ba + c * rb * bb) % p,
            )
        ba, bb = (
            (ba * ba - bb * bb) % p,
            (2 * ba * bb + c * bb * bb) % p,
        )
        e >>= 1
    return ra, rb


def verify_section3_half_modular_residue(primes_200k: list[int], lpf_10k: list[int]) -> None:
    """Verify Theorem 3 (Euler's criterion, composite parity law, max variance)."""
    print("=" * 72)
    print("[SECTION 3] Half-Exponent Residue Operator N_b^{(1/2)}(n)")
    print("=" * 72)

    primes_25k = [p for p in primes_200k if 3 <= p <= 25_000]
    qr_checks = 0
    for b in (2, 3, 4, 5, 9, 10):
        for p in primes_25k:
            if b % p == 0:
                assert half_modular_residue(b, p) == Fraction(0)
                continue
            leg = legendre(b, p)
            obs = half_modular_residue(b, p)
            if leg == 1:
                assert obs == Fraction(1, p)
            else:
                assert leg == -1 and obs == Fraction(p - 1, p)
            if b == 10:
                assert (leg == 1) == ten_is_square_mod(p)
            qr_checks += 1
    print(f"  [EXACT] Theorem 3 (Euler's Criterion & ceexp.legendre match) verified on {qr_checks:,} odd prime pairs (p <= 25,000).")

    # Composite parity congruence N_b^{(1/2)}(kp)
    comp_checks = 0
    for b in (2, 3, 10):
        for n in range(6, 5_001):
            p = lpf_10k[n]
            k = n // p
            if p == 2 or k > 25 or (2 * b * k) % p == 0:
                continue
            rem = pow(b, n // 2, n)
            if k % 2 == 0:
                assert rem % p == pow(b, k // 2, p)
            else:
                leg = legendre(b, p)
                assert rem % p == (leg * pow(b, (k - 1) // 2, p)) % p
            comp_checks += 1
    print(f"  [EXACT] Composite half-exponent parity law verified on {comp_checks:,} tuples (n <= 5,000).")

    # Discriminant Bridge (Proposition prop:discriminant-bridge): Papers 6 x 7
    primes_1k = [p for p in primes_200k if 3 <= p <= 1_000]
    bridge_checks = 0
    split_cnt = 0
    inert_cnt = 0
    for c_val in range(3, 21):
        delta = c_val * c_val - 4
        for p in primes_1k:
            if delta % p == 0:
                continue
            leg = legendre(delta, p)
            assert leg in (1, -1)
            # Half-exponent modular residue signal matches Legendre symbol
            half_rem = pow(delta, p >> 1, p)
            if leg == 1:
                assert half_rem == 1
                split_cnt += 1
            else:
                assert half_rem == p - 1
                inert_cnt += 1
            # Exact splitting-field identity t^{p - (Delta/p)} == 1 in F_{p^2}^x
            assert _fp2_pow_t(p - leg, c_val, p) == (1, 0)
            assert _fp2_pow_t(p + leg, c_val, p) != (1, 0)
            # Exact Dickson trace criterion D_{p - (Delta/p)}(C, 1) == 2 (mod p)
            assert _dickson_d1_mod(p - leg, c_val, p) == 2 % p
            assert _dickson_d1_mod(p + leg, c_val, p) != 2 % p
            # Engel (C_{k+1} = C_k^2 - 2, C_1 = C -> deg 2^{k-1}) and
            # Pierce (D_{k+1} = D_k^3 - 3 D_k, D_1 = C -> deg 3^{k-1}) trace match on ALL pairs
            ck = c_val % p
            dk = c_val % p
            for k_idx in range(1, 6):
                assert ck == _dickson_d1_mod(1 << (k_idx - 1), c_val, p)
                assert dk == _dickson_d1_mod(3 ** (k_idx - 1), c_val, p)
                ck = (ck * ck - 2) % p
                dk = (dk * dk * dk - 3 * dk) % p
            bridge_checks += 1
    assert bridge_checks == 2_974
    print(
        f"  [EXACT] Discriminant Bridge (t^(p-(Delta/p)) = 1 in F_{{p^2}}^x, Dickson + iterative Engel/Pierce traces) "
        f"verified on all {bridge_checks:,}/{bridge_checks:,} (C, p) pairs (split={split_cnt:,}, inert={inert_cnt:,})."
    )

    # Empirical prime mean and variance on odd primes p <= 200,000
    print("  [EMP] Odd-prime mean and variance on 3 <= p <= 200,000 (Popoviciu max = 0.250000):")
    odd_primes = [p for p in primes_200k if p >= 3]
    for b in (2, 3, 4, 5, 9, 10):
        vals = [pow(b, p // 2, p) / p for p in odd_primes]
        cnt = len(vals)
        mean = sum(vals) / cnt
        var = sum((v - mean) ** 2 for v in vals) / cnt
        kind = "square" if math.isqrt(b) ** 2 == b else "non-sq"
        print(f"    b={b:2d} ({kind:6s}, n={cnt:,}): mean={mean:.6f}, var={var:.6f}")


# ---------------------------------------------------------------------------
# Section 4: Fractional 1/x-th Residue Operator N_b^{(1/x)}(n)
# ---------------------------------------------------------------------------


def verify_section4_fractional(primes_200k: list[int]) -> None:
    """Verify Theorem 4 (roots-of-unity spectrum, exact reflection/pairing laws, densities)."""
    print("=" * 72)
    print("[SECTION 4] Fractional 1/x-th Residue Operator N_b^{(1/x)}(n)")
    print("=" * 72)

    primes_25k = [p for p in primes_200k if p <= 25_000]
    root_checks = 0
    cubic_refl_checks = 0
    quartic_refl_checks = 0

    for x in (2, 3, 4, 5, 6):
        split_primes = [p for p in primes_25k if p % x == 1]
        for b in (2, 3, 4, 5, 10):
            for p in split_primes:
                if b % p == 0:
                    continue
                val = fractional_modular_residue(b, x, p)
                r = val.numerator if val.denominator == p else (val.numerator * (p // val.denominator))
                assert pow(r, x, p) == 1
                root_checks += 1
                if x == 3 and r != 1:
                    val2 = fractional_modular_residue(b * b, 3, p)
                    assert val + val2 == Fraction(p - 1, p), f"Cubic reflection fail at b={b}, p={p}"
                    cubic_refl_checks += 1
                if x == 4 and pow(b, (p - 1) // 2, p) == p - 1:
                    val3 = fractional_modular_residue(b ** 3, 4, p)
                    assert val + val3 == Fraction(1), f"Quartic reflection fail at b={b}, p={p}"
                    quartic_refl_checks += 1

    # Exact polynomial sum of x-th roots of unity mod p and even-x integer pairing sum
    poly_sum_checks = 0
    even_sum_checks = 0
    primes_5k = [p for p in primes_200k if p <= 5_000]
    for x in (2, 3, 4, 5, 6):
        for p in primes_5k:
            if p % x != 1:
                continue
            # Find primitive x-th root by scanning g^((p-1)/x) for smallest generator
            roots = sorted(z for z in range(1, p) if pow(z, x, p) == 1)
            assert len(roots) == x
            assert sum(roots[1:]) % p == p - 1
            poly_sum_checks += 1
            if x % 2 == 0:
                assert sum(roots) == (x // 2) * p
                assert sum(roots[1:]) == (x // 2) * p - 1
                even_sum_checks += 1

    print(f"  [EXACT] Roots-of-unity membership r^x == 1 (mod p) verified on {root_checks:,} triples.")
    print(f"  [EXACT] Cubic non-residue reflection N_b^(1/3)(p) + N_(b^2)^(1/3)(p) = 1 - 1/p verified on {cubic_refl_checks:,} pairs.")
    print(f"  [EXACT] Quartic non-residue reflection N_b^(1/4)(p) + N_(b^3)^(1/4)(p) = 1 verified on {quartic_refl_checks:,} pairs.")
    print(f"  [EXACT] Root-sum identity sum_{{zeta != 1}} zeta == -1 (mod p) verified on {poly_sum_checks:,} (x, p) pairs; even-x integer sum = (x/2)p on {even_sum_checks:,} pairs.")

    # Independent oracle of thm:fractional densities on primes p <= 5,000 for x in {2, 3, 4}, b in {2, 3, 5}
    oracle_5k_checks = 0
    for x in (2, 3, 4):
        split_5k = [p for p in primes_5k if p % x == 1]
        for b in (2, 3, 5):
            usable = [p for p in split_5k if b % p != 0]
            r1_cnt = 0
            for p in usable:
                if p <= 500:
                    xth_sub = {pow(z, x, p) for z in range(1, p)}
                    assert (pow(b, (p - 1) // x, p) == 1) == ((b % p) in xth_sub)
                if fractional_modular_residue(b, x, p) == Fraction(1, p):
                    r1_cnt += 1
                oracle_5k_checks += 1
            assert abs(r1_cnt / len(usable) - 1.0 / x) < 0.035, (
                f"thm:fractional 5k density mismatch at x={x}, b={b}"
            )
    print(
        f"  [EXACT & EMP] thm:fractional independent oracle verified on {oracle_5k_checks:,} (x, b, p) triples "
        f"(p <= 5,000, x in {{2,3,4}}, b in {{2,3,5}}, densities within 0.035 of 1/x)."
    )

    # Empirical Chebotarev densities, means, and variances on p <= 200,000
    print("  [EMP] Spectrum statistics on p <= 200,000 with p == 1 (mod x):")
    for x in (3, 4, 5):
        split_p = [p for p in primes_200k if p % x == 1]
        for b in (2, 3, 4, 10):
            vals = []
            r1 = 0
            rm1 = 0
            for p in split_p:
                if b % p == 0:
                    continue
                r = pow(b, (p - 1) // x, p)
                if r == 1:
                    r1 += 1
                elif r == p - 1:
                    rm1 += 1
                vals.append(r / p)
            cnt = len(vals)
            mean = sum(vals) / cnt
            var = sum((v - mean) ** 2 for v in vals) / cnt
            extra = f", frac(-1)={rm1 / cnt:.4f}" if x == 4 else ""
            theo_r1 = 0.5 if (x == 4 and math.isqrt(b) ** 2 == b) else 1 / x
            print(f"    x={x}, b={b:2d} (n={cnt:,}): frac(1)={r1 / cnt:.5f} (theo {theo_r1:.5f}){extra}, mean={mean:.5f}, var={var:.5f}")


# ---------------------------------------------------------------------------
# Section 5: Partial & Vectorial Residue Operators in [0, 1)^d
# ---------------------------------------------------------------------------


def squarefree_prime_factors(n: int) -> list[int]:
    """Return sorted list of primes dividing n with odd exponent."""
    factors: list[int] = []
    x = n
    d = 2
    while d * d <= x:
        if x % d == 0:
            exp = 0
            while x % d == 0:
                x //= d
                exp += 1
            if exp % 2 == 1:
                factors.append(d)
        d += 1
    if x > 1:
        factors.append(x)
    return factors


def f2_rank_and_allowed_corners(
    bases: tuple[int, ...],
) -> tuple[int, set[tuple[int, ...]]]:
    """Compute F_2-rank r of bases in Q*/(Q*)^2 and exact subspace W_b <= F_2^d."""
    d = len(bases)
    sf_lists = [squarefree_prime_factors(b) for b in bases]
    all_primes = sorted({q for qs in sf_lists for q in qs})
    prime_idx = {q: idx for idx, q in enumerate(all_primes)}

    # Columns are v_i in F_2^t (represented as integer bitmasks of length t)
    col_masks = []
    for qs in sf_lists:
        mask = 0
        for q in qs:
            mask |= 1 << prime_idx[q]
        col_masks.append(mask)

    # Compute rank via Gaussian elimination over F_2 on column masks
    basis: list[int] = []
    for m in col_masks:
        x = m
        for b_vec in basis:
            x = min(x, x ^ b_vec)
        if x:
            basis.append(x)
    rank = len(basis)

    # Allowed corners W_b = {e in F_2^d : e = (a . v_1, ..., a . v_d) for a in F_2^t}
    # Equivalently, W_b = row space of the t x d matrix M_b over F_2!
    row_masks = []
    for j in range(len(all_primes)):
        rmask = 0
        for i, cm in enumerate(col_masks):
            if (cm >> j) & 1:
                rmask |= 1 << i
        row_masks.append(rmask)

    # Span of row_masks in F_2^d
    span_masks = {0}
    for rm in row_masks:
        span_masks |= {s ^ rm for s in span_masks}
    assert len(span_masks) == 1 << rank

    corners = {
        tuple((mask >> i) & 1 for i in range(d))
        for mask in span_masks
    }
    return rank, corners


def verify_section5_vectorial(primes_200k: list[int]) -> None:
    """Verify Theorem 5: trivial prime reduction, F_2-subspace corner law, CRT lattice structure."""
    print("=" * 72)
    print("[SECTION 5] Partial & Vectorial Residue Operators in [0, 1)^d")
    print("=" * 72)

    primes_25k = [p for p in primes_200k if p <= 25_000]
    odd_primes_25k = [p for p in primes_25k if p >= 3]
    odd_primes_200k = [p for p in primes_200k if p >= 3]

    # (a) Trivial prime reduction b_i mod p = b_i for N_b(p) and N_b^{[k]}(p)
    radial_checks = 0
    for bases in ((2, 3), (2, 3, 5), (2, 3, 6), (3, 5, 10)):
        max_b = max(bases)
        for p in primes_25k:
            if p <= max_b:
                continue
            vec = tuple(Fraction(pow(bi, p, p), p) for bi in bases)
            expected = tuple(Fraction(bi, p) for bi in bases)
            assert vec == expected
            for i in range(1, len(bases)):
                assert vec[i] / vec[0] == Fraction(bases[i], bases[0])
            for k in (2, 3):
                vec_k = tuple(Fraction(pow(bi, pow(p, k, p - 1), p), p) for bi in bases)
                assert vec_k == expected
            radial_checks += 1
    print(f"  [EXACT] Theorem 5(a) (Trivial prime reduction b_i mod p = b_i, k=1,2,3) verified on {radial_checks:,} (b-vec, p) pairs (p <= 25,000).")

    # (b) F_2-Subspace Corner Law for N_b^{(1/2)}(p)
    corner_exact_checks = 0
    test_vectors = (
        (2, 3, 5),
        (2, 3, 6),
        (2, 3, 5, 6, 10, 15, 30),
        (2, 4, 8),
        (4, 9),
    )
    print("  [EXACT & EMP] Theorem 5(b) (F_2-Subspace Corner Law on odd primes p <= 200,000):")
    for bases in test_vectors:
        d = len(bases)
        rank, allowed = f2_rank_and_allowed_corners(bases)
        assert len(allowed) == 1 << rank

        # Exact Fraction check on p <= 25,000
        for p in odd_primes_25k:
            if any(bi % p == 0 for bi in bases):
                continue
            vec = tuple(half_modular_residue(bi, p) for bi in bases)
            eps = tuple(1 if legendre(bi, p) == -1 else 0 for bi in bases)
            assert eps in allowed, f"Forbidden corner {eps} for b={bases}, p={p}"
            expected = tuple(Fraction(e) + Fraction(1 - 2 * e, p) for e in eps)
            assert vec == expected
            corner_exact_checks += 1

        # Empirical corner population across all odd primes p <= 200,000
        counts: dict[tuple[int, ...], int] = {c: 0 for c in allowed}
        total = 0
        for p in odd_primes_200k:
            if any(bi % p == 0 for bi in bases):
                continue
            eps = tuple(1 if pow(bi, p // 2, p) == p - 1 else 0 for bi in bases)
            assert eps in counts, f"Forbidden corner {eps} at p={p}"
            counts[eps] += 1
            total += 1
        assert all(cnt > 0 for cnt in counts.values()), f"Unpopulated corner for b={bases}"
        freqs = [cnt / total for cnt in counts.values()]
        theo = 1.0 / (1 << rank)
        print(
            f"    b={bases!s:24s} d={d} r={rank}: "
            f"{len(allowed)}/{1 << d} corners populated (0 forbidden, n={total:,}), "
            f"freq in [{min(freqs):.5f}, {max(freqs):.5f}] (theo {theo:.5f})"
        )
    print(f"  [EXACT] Theorem 5(b) Fraction identity & subspace membership verified on {corner_exact_checks:,} (b-vec, p) pairs (p <= 25,000).")

    # (c) Vectorial CRT Lattice Structure for N_b^{(-1)}(p)
    lattice_exact_checks = 0
    print("  [EXACT & EMP] Theorem 5(c) (Vectorial CRT Lattice Structure on primes p <= 200,000):")
    for bases in ((2, 3), (3, 5), (4, 6), (6, 9), (2, 3, 5)):
        d = len(bases)
        big_l = math.lcm(*bases)
        phi_l = euler_phi(big_l)
        lattice_map: dict[int, tuple[Fraction, ...]] = {}
        for r in range(1, big_l):
            if math.gcd(r, big_l) != 1:
                continue
            pt = tuple(Fraction(pow(-r, -1, bi), bi) for bi in bases)
            lattice_map[r] = pt
        # Verify exact injectivity: |Lambda_b| == phi(L)
        unique_pts = set(lattice_map.values())
        assert len(unique_pts) == phi_l, f"Non-injective lattice for b={bases}"

        # Explicit Cartesian product equality check vs pairwise gcd in {1, 2}
        prod_size = math.prod(euler_phi(bi) for bi in bases)
        pairwise_ok = all(
            math.gcd(bases[i], bases[j]) <= 2
            for i in range(d)
            for j in range(i + 1, d)
        )
        assert (len(unique_pts) == prod_size) == pairwise_ok
        if bases == (4, 6):
            cart_46 = {
                (Fraction(c1, 4), Fraction(c2, 6))
                for c1 in range(1, 4)
                if math.gcd(c1, 4) == 1
                for c2 in range(1, 6)
                if math.gcd(c2, 6) == 1
            }
            assert unique_pts == cart_46 and len(unique_pts) == 4
            cov_46 = sum(
                (pt[0] - Fraction(1, 2)) * (pt[1] - Fraction(1, 2))
                for pt in unique_pts
            ) / phi_l
            assert cov_46 == Fraction(0)
        if bases == (6, 9):
            assert len(unique_pts) == 6 < 12 == prod_size
            cov_69 = sum(
                (pt[0] - Fraction(1, 2)) * (pt[1] - Fraction(1, 2))
                for pt in unique_pts
            ) / phi_l
            var6 = sum((pt[0] - Fraction(1, 2)) ** 2 for pt in unique_pts) / phi_l
            var9 = sum((pt[1] - Fraction(1, 2)) ** 2 for pt in unique_pts) / phi_l
            assert cov_69 == Fraction(1, 54)
            assert var6 == Fraction(1, 9) and var9 == Fraction(25, 324)
            assert (cov_69 * cov_69) / (var6 * var9) == Fraction(1, 25)  # exact corr = +1/5

        # Verify exact centroid == (1/2, ..., 1/2)
        for coord in range(d):
            centroid_i = sum(pt[coord] for pt in unique_pts) / phi_l
            assert centroid_i == Fraction(1, 2)

        # Exact Fraction verification on p <= 25,000
        for p in primes_25k:
            if math.gcd(p, big_l) != 1:
                continue
            vec = tuple(inverse_modular_residue(bi, p) for bi in bases)
            q_pt = lattice_map[p % big_l]
            expected = tuple(q_pt[i] + Fraction(1, bases[i] * p) for i in range(d))
            assert vec == expected
            lattice_exact_checks += 1

        # Empirical frequency (and (4,6) vs (6,9) coordinate correlation) across p <= 200,000
        lat_counts: dict[tuple[Fraction, ...], int] = {pt: 0 for pt in unique_pts}
        total = 0
        xs_emp: list[float] = []
        ys_emp: list[float] = []
        track_corr = bases in ((4, 6), (6, 9))
        for p in primes_200k:
            if math.gcd(p, big_l) != 1:
                continue
            lat_counts[lattice_map[p % big_l]] += 1
            total += 1
            if track_corr:
                xs_emp.append(pow(pow(bases[0], -1, p), p, p) / p)
                ys_emp.append(pow(pow(bases[1], -1, p), p, p) / p)
        assert all(cnt > 0 for cnt in lat_counts.values())
        freqs = [cnt / total for cnt in lat_counts.values()]
        tag = "FULL" if pairwise_ok else "PROPER"
        corr_msg = ""
        if track_corr:
            mx = sum(xs_emp) / total
            my = sum(ys_emp) / total
            cov_emp = sum((x - mx) * (y - my) for x, y in zip(xs_emp, ys_emp)) / total
            vx_emp = sum((x - mx) ** 2 for x in xs_emp) / total
            vy_emp = sum((y - my) ** 2 for y in ys_emp) / total
            emp_corr = cov_emp / math.sqrt(vx_emp * vy_emp)
            if bases == (4, 6):
                assert abs(emp_corr) < 0.01
                corr_msg = f", corr={emp_corr:+.6f} (theo 0)"
            else:
                assert abs(emp_corr - 0.2) < 0.005
                corr_msg = f", corr={emp_corr:+.6f} (theo +1/5=0.200000)"
        print(
            f"    b={bases!s:10s} L={big_l:2d} phi(L)={phi_l:2d} ({tag:6s}): "
            f"{len(unique_pts)}/{prod_size} pts, centroid=(1/2)^{d}, "
            f"freq in [{min(freqs):.5f}, {max(freqs):.5f}] (theo {1.0 / phi_l:.5f}, n={total:,}){corr_msg}"
        )
    print(f"  [EXACT] Theorem 5(c) Vectorial CRT Lattice Structure verified on {lattice_exact_checks:,} (b-vec, p) pairs (p <= 25,000).")

    # Exhaustive iff criterion check: Lambda_b == prod Lambda_{b_i} iff gcd(b_i, b_j) in {1, 2}
    # 2,016 pairs (2 <= b1 < b2 <= 65) + 286 triples (2 <= b1 < b2 < b3 <= 14) = 2,302 cases
    phi_cache = [euler_phi(n) for n in range(66)]
    pair_cases = 0
    pair_full_eq = 0
    for b1 in range(2, 66):
        for b2 in range(b1 + 1, 66):
            g = math.gcd(b1, b2)
            big_l = (b1 // g) * b2
            is_full = euler_phi(big_l) == phi_cache[b1] * phi_cache[b2]
            assert is_full == (g <= 2), f"Pair iff mismatch at ({b1}, {b2})"
            pair_cases += 1
            if is_full:
                pair_full_eq += 1
    triple_cases = 0
    triple_full_eq = 0
    for b1 in range(2, 15):
        for b2 in range(b1 + 1, 15):
            for b3 in range(b2 + 1, 15):
                big_l = math.lcm(b1, b2, b3)
                is_full = euler_phi(big_l) == phi_cache[b1] * phi_cache[b2] * phi_cache[b3]
                cond = (
                    math.gcd(b1, b2) <= 2
                    and math.gcd(b1, b3) <= 2
                    and math.gcd(b2, b3) <= 2
                )
                assert is_full == cond, f"Triple iff mismatch at ({b1}, {b2}, {b3})"
                triple_cases += 1
                if is_full:
                    triple_full_eq += 1
    assert pair_cases == 2_016 and triple_cases == 286 and pair_cases + triple_cases == 2_302
    print(
        f"  [EXACT] Theorem 5(c) Full-Lattice iff Criterion (gcd(b_i, b_j) in {{1, 2}}) verified on "
        f"{pair_cases:,} pairs + {triple_cases:,} triples = {pair_cases + triple_cases:,} cases "
        f"(0 exceptions; full-product cases: {pair_full_eq:,} pairs, {triple_full_eq:,} triples; (4, 6) explicit set match)."
    )


# ---------------------------------------------------------------------------
# Section 6: ceexp Expansion Certificates for Half-Exponent Constants L_b
# ---------------------------------------------------------------------------


def verify_section6_ceexp_certificates() -> None:
    """Certify L_b (b in {2, 3, 5, 10}) from N=2,000 odd primes across all 5 ceexp maps."""
    print("=" * 72)
    print("[SECTION 6] ceexp Interval Certifications (All 5 Expansion Maps, N=2,000 Odd Primes)")
    print("=" * 72)

    algos = [
        "continued_fraction",
        "engel",
        "pierce",
        "luroth",
        "greedy_egyptian",
    ]
    n_bits = 2_000
    odd_primes = first_primes(n_bits + 1)[1:]
    assert len(odd_primes) == n_bits and odd_primes[0] == 3 and odd_primes[-1] == 17_393

    # Fast residue-table bit-stream generation for L_b (b in {2, 3, 5, 10}):
    # By quadratic reciprocity + Theorem 3, for odd prime p:
    #   b=2:  N_2^(1/2)(p) > 1/2 iff p mod 8 in {3, 5}
    #   b=3:  N_3^(1/2)(p) > 1/2 iff p mod 12 in {5, 7}  (p=3 -> 3 mod 12 -> 0)
    #   b=5:  N_5^(1/2)(p) > 1/2 iff p mod 5 in {2, 3}   (p=5 -> 0 mod 5 -> 0)
    #   b=10: N_10^(1/2)(p) > 1/2 iff p mod 40 in {7, 11, 17, 19, 21, 23, 29, 33} (p=5 -> 0)
    residue_tables: dict[int, tuple[int, tuple[int, ...]]] = {
        2: (8, tuple(1 if r in (3, 5) else 0 for r in range(8))),
        3: (12, tuple(1 if r in (5, 7) else 0 for r in range(12))),
        5: (5, tuple(1 if r in (2, 3) else 0 for r in range(5))),
        10: (
            40,
            tuple(
                1 if r in (7, 11, 17, 19, 21, 23, 29, 33) else 0
                for r in range(40)
            ),
        ),
    }

    t_bits_start = time.perf_counter()
    numerators: dict[int, int] = {}
    full_bytes = n_bits >> 3
    full_len = full_bytes << 3
    for b in (2, 3, 5, 10):
        mod, tbl = residue_tables[b]
        buf = bytearray(full_bytes)
        for byte_idx in range(full_bytes):
            i = byte_idx << 3
            buf[byte_idx] = (
                (tbl[odd_primes[i] % mod] << 7)
                | (tbl[odd_primes[i + 1] % mod] << 6)
                | (tbl[odd_primes[i + 2] % mod] << 5)
                | (tbl[odd_primes[i + 3] % mod] << 4)
                | (tbl[odd_primes[i + 4] % mod] << 3)
                | (tbl[odd_primes[i + 5] % mod] << 2)
                | (tbl[odd_primes[i + 6] % mod] << 1)
                | tbl[odd_primes[i + 7] % mod]
            )
        num = int.from_bytes(buf, "big")
        for p in odd_primes[full_len:]:
            num = (num << 1) | tbl[p % mod]
        numerators[b] = num
    t_bits = time.perf_counter() - t_bits_start

    # Exact cross-check against direct integer Euler comparison (2 * (b^{(p-1)/2} mod p) > p)
    for b in (2, 3, 5, 10):
        num_int = 0
        for p in odd_primes:
            num_int = (num_int << 1) | (1 if (pow(b, p >> 1, p) << 1) > p else 0)
        assert numerators[b] == num_int, f"Residue-table bit stream mismatch at b={b}"

    total_certs = 0
    den = 1 << n_bits
    print(f"  [L_b (Half-exponent Legendre binary constants), N={n_bits:,} odd primes (p_1=3..p_2000={odd_primes[-1]:,}), width 2^{{-{n_bits}}}]")
    print(f"  [PERF] Residue-table Legendre bit-stream generation (4 bases x {n_bits:,} primes): {t_bits * 1_000:.3f} ms (exact integer Euler match verified).")

    t_certs_start = time.perf_counter()
    for b in (2, 3, 5, 10):
        num = numerators[b]
        lo = Fraction(num, den)
        hi = Fraction(num + 1, den)
        print(f"  b={b:2d}:")
        for algo in algos:
            cert = certify_rational_interval(algo, lo, hi)
            ver = verify_certificate(cert, strict_maximal=True)
            assert ver.ok and ver.status == "OK", (
                f"ceexp verification failed for L_{b}, algo={algo}: {ver}"
            )
            total_certs += 1
            preview = list(cert.terms[:5])
            print(
                f"    {algo:19s}: len={len(cert.terms):3d} prefix={preview!s:48s} "
                f"terms_sha256={cert.terms_sha256}"
            )
    t_certs = time.perf_counter() - t_certs_start
    assert total_certs == 20
    print(
        f"  [EXACT] All {total_certs}/{total_certs} ceexp ExpansionCertificates verified "
        f"(strict_maximal=True, status='OK') in {t_certs:.3f} s."
    )


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------


def verify_section7_variances_and_rank() -> None:
    """Verify exact composite inverse variances and k-th power counterexample (2,1,3005)."""
    print("\n--- Section 7: Exact Variances and (2,1,3005) Sharpness ---")
    expected_inv = {
        (2, 5): (Fraction(33, 64), Fraction(1699, 20480)),
        (3, 7): (Fraction(4375, 8748), Fraction(44641013, 535692528)),
    }
    for (b, k), (exp_mu, exp_var) in expected_inv.items():
        d = mult_order(b, k)
        L = math.lcm(k * (b**k), d)
        b_inv_k = pow(b, -1, k)
        mod_kbk = k * (b**k)
        vals: list[Fraction] = []
        for r in range(1, L):
            if math.gcd(r, L) != 1:
                continue
            c_bk = (-pow(r, -1, b**k)) % (b**k)
            c_k = ((pow(b_inv_k, k * (r - 1), k) - 1) * pow(r, -1, k)) % k
            inv_bk_mod_k = pow(b**k, -1, k)
            t = ((c_k - c_bk) * inv_bk_mod_k) % k
            c_val = (c_bk + (b**k) * t) % mod_kbk
            vals.append(Fraction(c_val, mod_kbk))
        mu = sum(vals) / len(vals)
        var = sum((v - mu) ** 2 for v in vals) / len(vals)
        assert mu == exp_mu and var == exp_var
    print("  [EXACT] Inverse CRT exceptions verified: (2,5) Var=1699/20480, (3,7) Var=44641013/535692528.")

    b, m = 2, 3005
    d = mult_order(b, m)
    L = math.lcm(m, d)
    vals_m: list[Fraction] = []
    for r in range(1, L):
        if math.gcd(r, L) == 1:
            rhs = (pow(b, m * r, m) - pow(b, m, m)) % m
            j = (rhs * pow(r, -1, m)) % m
            vals_m.append(Fraction(j, m))
    mu_m = sum(vals_m) / len(vals_m)
    rho_m = Fraction(vals_m.count(Fraction(0)), len(vals_m))
    assert d == 100 and math.gcd(m, d) == 5
    assert rho_m == Fraction(1, 8) and mu_m == Fraction(2, 5) != Fraction(1, 2) - rho_m / 2
    print("  [EXACT] Sharpness counterexample (2, 1, 3005): rho=1/8, mu=2/5 != 7/16 verified.")

    # Exact closed-form prime variance in Theorem thm:kth-variance(2):
    # Var(N_b^{[k]}(mp)) = (1 - rho)(1 + 3*rho)/12 - (1 - rho)/(6m) for prime m with d = m - 1.
    prime_kth_cases = [3, 5, 11, 13, 19, 29, 37, 53, 59, 61, 67, 83, 101]
    var_by_m: dict[int, Fraction] = {}
    for p_m in prime_kth_cases:
        d_m = mult_order(2, p_m)
        assert d_m == p_m - 1
        L_m = math.lcm(p_m, d_m)
        vals_p: list[Fraction] = []
        for r in range(1, L_m):
            if math.gcd(r, L_m) == 1:
                rhs = (pow(2, p_m * r, p_m) - pow(2, p_m, p_m)) % p_m
                j = (rhs * pow(r, -1, p_m)) % p_m
                vals_p.append(Fraction(j, p_m))
        mu_p = sum(vals_p) / len(vals_p)
        var_p = sum((v - mu_p) ** 2 for v in vals_p) / len(vals_p)
        rho_p = Fraction(vals_p.count(Fraction(0)), len(vals_p))
        expected_var = (1 - rho_p) * (1 + 3 * rho_p) / 12 - (1 - rho_p) / (6 * p_m)
        assert var_p == expected_var, f"Prime k-th variance mismatch at m={p_m}: {var_p} vs {expected_var}"
        var_by_m[p_m] = var_p
    assert abs(float(var_by_m[11]) - 0.09801136363636363) < 1e-12
    assert abs(float(var_by_m[101]) - 0.08573483910891089) < 1e-12
    print(
        f"  [EXACT] Prime k-th variance formula (1-rho)(1+3rho)/12 - (1-rho)/(6m) verified for "
        f"{len(prime_kth_cases)} primes (m=11 -> {float(var_by_m[11]):.6f}, m=101 -> {float(var_by_m[101]):.6f})."
    )


def main() -> None:
    """Run full Paper 7 verification suite."""
    t0 = time.perf_counter()
    primes_200k = sieve_primes(200_000)
    lpf_10k = sieve_lpf(10_000)

    verify_section1_inverse(primes_200k, lpf_10k)
    verify_section2_kth_power(primes_200k, lpf_10k)
    verify_section3_half_modular_residue(primes_200k, lpf_10k)
    verify_section4_fractional(primes_200k)
    verify_section5_vectorial(primes_200k)
    verify_section6_ceexp_certificates()
    verify_section7_variances_and_rank()

    elapsed = time.perf_counter() - t0
    print("=" * 72)
    print(f"ALL PAPER 7 VERIFICATIONS PASSED in {elapsed:.3f}s.")
    print("=" * 72)


if __name__ == "__main__":
    main()
