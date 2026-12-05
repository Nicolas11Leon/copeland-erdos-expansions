#!/usr/bin/env python3
"""
verify_paper8.py
Self-contained verification script for Paper 8:
  "Fractional, Bivariate, and Matrix Nicolian Operators: Thomae Resonances,
   Multi-Base SVD Collapse, and Split-Inert Dichotomy in GL_2(F_p)"

Uses pure Python 3 standard library (zero external dependencies, zero float64
floor hacks: exact rational Fraction floors and exact integer d-th roots).
Aborts via AssertionError if any theorem check or table entry disagrees.
"""
from __future__ import annotations

from fractions import Fraction
import math
import time


# ---------------------------------------------------------------------------
# Pure-stdlib number-theoretic and linear-algebra helpers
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
    """Exact multiplicative order of b modulo m (gcd(b, m) = 1)."""
    if m == 1:
        return 1
    # Factor m - 1 if m is prime, otherwise trial over divisors of phi(m).
    phi = euler_phi(m)
    order = phi
    x = phi
    d = 2
    while d * d <= x:
        if x % d == 0:
            while x % d == 0:
                x //= d
            while order % d == 0 and pow(b, order // d, m) == 1:
                order //= d
        d += 1
    if x > 1:
        while order % x == 0 and pow(b, order // x, m) == 1:
            order //= x
    return order


def iroot(x: int, k: int) -> int:
    """Exact floor(x^{1/k}) for non-negative integer x and integer k >= 1."""
    if x < 2 or k == 1:
        return x
    u = int(x ** (1.0 / k)) + 1
    while u**k > x:
        u -= 1
    while (u + 1) ** k <= x:
        u += 1
    return u


def jacobi_sym_eigenvalues(M: list[list[float]], max_sweeps: int = 120) -> list[float]:
    """Pure-stdlib Jacobi symmetric eigensolver returning eigenvalues descending."""
    n = len(M)
    A = [row[:] for row in M]
    for _ in range(max_sweeps):
        max_off = 0.0
        p_idx, q_idx = 0, 1
        for i in range(n):
            for j in range(i + 1, n):
                v = abs(A[i][j])
                if v > max_off:
                    max_off = v
                    p_idx, q_idx = i, j
        if max_off < 1e-15:
            break
        app, aqq, apq = A[p_idx][p_idx], A[q_idx][q_idx], A[p_idx][q_idx]
        phi = 0.5 * math.atan2(2.0 * apq, aqq - app)
        c, s = math.cos(phi), math.sin(phi)
        for k in range(n):
            if k != p_idx and k != q_idx:
                akp, akq = A[k][p_idx], A[k][q_idx]
                A[k][p_idx] = A[p_idx][k] = c * akp - s * akq
                A[k][q_idx] = A[q_idx][k] = s * akp + c * akq
        A[p_idx][p_idx] = c * c * app - 2.0 * s * c * apq + s * s * aqq
        A[q_idx][q_idx] = s * s * app + 2.0 * s * c * apq + c * c * aqq
        A[p_idx][q_idx] = A[q_idx][p_idx] = 0.0
    return sorted((max(0.0, A[i][i]) for i in range(n)), reverse=True)


def matrix_rank_rref(mat: list[list[float]], tol: float = 1e-10) -> int:
    """Compute numerical matrix rank via Gaussian elimination with partial pivoting."""
    m = len(mat)
    n = len(mat[0]) if m else 0
    A = [row[:] for row in mat]
    rank = 0
    row = 0
    for col in range(n):
        if row >= m:
            break
        piv = max(range(row, m), key=lambda r: abs(A[r][col]))
        if abs(A[piv][col]) <= tol:
            continue
        A[row], A[piv] = A[piv], A[row]
        piv_val = A[row][col]
        for r in range(row + 1, m):
            factor = A[r][col] / piv_val
            if factor != 0.0:
                for c in range(col, n):
                    A[r][c] -= factor * A[row][c]
        rank += 1
        row += 1
    return rank


def mat2_mul_mod(
    A: tuple[int, int, int, int],
    B: tuple[int, int, int, int],
    mod: int,
) -> tuple[int, int, int, int]:
    """2x2 matrix multiplication modulo mod."""
    return (
        (A[0] * B[0] + A[1] * B[2]) % mod,
        (A[0] * B[1] + A[1] * B[3]) % mod,
        (A[2] * B[0] + A[3] * B[2]) % mod,
        (A[2] * B[1] + A[3] * B[3]) % mod,
    )


def mat2_pow_mod(
    M: tuple[int, int, int, int], exp: int, mod: int
) -> tuple[int, int, int, int]:
    """Binary exponentiation of a 2x2 matrix modulo mod."""
    res = (1 % mod, 0, 0, 1 % mod)
    base = (M[0] % mod, M[1] % mod, M[2] % mod, M[3] % mod)
    e = exp
    while e > 0:
        if e & 1:
            res = mat2_mul_mod(res, base, mod)
        base = mat2_mul_mod(base, base, mod)
        e >>= 1
    return res


def mean_var(xs: list[float]) -> tuple[float, float]:
    """Population mean and variance of a non-empty list."""
    n = len(xs)
    mu = sum(xs) / n
    vr = sum((x - mu) ** 2 for x in xs) / n
    return mu, vr


# ---------------------------------------------------------------------------
# Section 2: Fractional Linear Nicolian & 2-adic Inverse Orbit
# ---------------------------------------------------------------------------


def verify_section2_thomae_and_2adic(primes_200k: list[int]) -> None:
    """Verify Theorem 1, Prop 1, Theorem 2, and Tables 2, 3, 4."""
    print("[Section 2] Verifying Theorems 1 & 2, Prop 1, and Tables 2-4...")
    ps_50k = [p for p in primes_200k if 5 <= p <= 50_000]
    ps_30k = [p for p in ps_50k if p <= 30_000]
    ps_20k = [p for p in ps_50k if p <= 20_000]
    ps_10k = [p for p in ps_50k if p <= 10_000]
    assert len(ps_30k) == 3_243
    assert len(ps_20k) == 2_260

    # 1. Exact Theorem 1(1) equivalence & Theorem 1(3) reflection across bases & rationals
    rationals = [
        Fraction(1, 2),
        Fraction(1, 3),
        Fraction(2, 3),
        Fraction(1, 4),
        Fraction(3, 4),
        Fraction(1, 5),
        Fraction(2, 5),
        Fraction(3, 5),
        Fraction(4, 5),
        Fraction(1, 10),
        Fraction(3, 10),
        Fraction(7, 20),
        Fraction(19, 20),
    ]
    exact_checks = 0
    for b in (2, 3, 5, 10):
        for frac in rationals:
            a, q = frac.numerator, frac.denominator
            comp_a = q - a
            # Precompute primes dividing prod_{j=1}^{q-1} (b^j - 1) via gcd check
            for p in ps_50k:
                if b % p == 0:
                    continue
                e = ((p - 1) * a) // q
                r = pow(b, e, p)
                e_comp = ((p - 1) * comp_a) // q
                r_comp = pow(b, e_comp, p)
                # Reflection identity (Theorem 1(3))
                if (p - 1) % q == 0:
                    assert (r * r_comp) % p == 1, (b, frac, p)
                    assert (r == 1) == (pow(b, (p - 1) // q, p) == 1), (b, frac, p)
                else:
                    assert (b * r * r_comp) % p == 1, (b, frac, p)
                    if r == 1:
                        # Must divide b^s - 1 for some 1 <= s <= q - 1
                        s = ((p - 1) * a) % q
                        assert 1 <= s <= q - 1 and pow(b, s, p) == 1
                exact_checks += 1
    print(f"  [EXACT] Theorem 1(1,3) resonance & reflection verified on {exact_checks:,} (b, alpha, p) triples.")

    # 2. Exact theoretical Chebotarev densities for b=2 (Theorem 1(2))
    def delta_2(q: int) -> Fraction:
        rel_deg = q // 2 if q % 8 == 0 else q
        return Fraction(1, euler_phi(q) * rel_deg)

    assert delta_2(2) == Fraction(1, 2)
    assert delta_2(5) == Fraction(1, 20)
    assert delta_2(500) == Fraction(1, 100_000)
    assert delta_2(625) == Fraction(1, 312_500)
    assert delta_2(5000) == Fraction(1, 5_000_000)

    # 3. Theorem 1(4) irrational Diophantine obstruction on p <= 100,000
    ps_100k = [p for p in primes_200k if 5 <= p <= 100_000]
    phi_inv2 = (3.0 - math.sqrt(5.0)) / 2.0
    pi_frac = math.pi - 3.0
    assert round(phi_inv2, 6) == 0.381966
    assert round(pi_frac, 6) == 0.141593
    irr_hits = 0
    for alpha in (phi_inv2, pi_frac):
        for p in ps_100k:
            e = int((p - 1) * alpha)
            if e >= 1 and pow(2, e, p) == 1:
                ord_p = mult_order(2, p)
                i_p = (p - 1) // ord_p
                m = e // ord_p
                assert 1 <= m < i_p
                assert 0.0 < alpha - (m / i_p) < 1.0 / (p - 1)
                irr_hits += 1
    assert irr_hits > 0
    print(f"  [EXACT] Theorem 1(4) Diophantine obstruction verified on all {irr_hits} irrational resonance hits (p <= 100,000).")

    # 4. Table 2 (tab:thomae-03982) on ps_30k (n=3,243)
    expected_tab2 = [
        ("199/500", Fraction(199, 500), None, 0.49236, 0.08504, 0.00000, 0.9853),
        ("1991/5000", Fraction(1991, 5000), None, 0.49955, 0.08495, 0.00000, 1.0029),
        ("249/625", Fraction(249, 625), None, 0.49988, 0.08620, 0.00000, 0.9850),
        ("2/5", Fraction(2, 5), None, 0.47370, 0.09023, 0.04995, 1.0154),
        ("phi^-2", None, phi_inv2, 0.49738, 0.08368, 0.00062, 0.9922),
        ("pi-3", None, pi_frac, 0.50284, 0.07970, 0.00062, 0.9844),
        ("1/2", Fraction(1, 2), None, 0.50255, 0.24948, 0.49738, 1.1471),
    ]
    for label, frac, flt, e_mu, e_vr, e_p1, e_r1 in expected_tab2:
        if frac is not None:
            exps = [((p - 1) * frac.numerator) // frac.denominator for p in ps_30k]
        else:
            assert flt is not None
            exps = [int((p - 1) * flt) for p in ps_30k]
        vals = [pow(2, e, p) / p for p, e in zip(ps_30k, exps)]
        mu, vr = mean_var(vals)
        p1 = sum(1 for p, e in zip(ps_30k, exps) if pow(2, e, p) == 1) / len(ps_30k)
        d1 = [vals[i + 1] - vals[i] for i in range(len(vals) - 1)]
        _, vd1 = mean_var(d1)
        r1 = vd1 / (2.0 * vr)
        assert round(mu, 5) == e_mu, (label, mu, e_mu)
        assert round(vr, 5) == e_vr, (label, vr, e_vr)
        assert round(p1, 5) == e_p1, (label, p1, e_p1)
        assert round(r1, 4) == e_r1, (label, r1, e_r1)
    print("  [TABLE 2] All 7 rows of Table 2 (exp08, p <= 30,000) verified identically.")

    # 5. Table 3 (tab:linear-scan) on ps_20k (n=2,260)
    expected_tab3 = [
        (Fraction(1, 20), 0.00625, 0.00708, 0.50277, 0.08528, [5, 7, 11, 13, 17, 19], 0.00487, [127]),
        (Fraction(1, 10), 0.02500, 0.02301, 0.49778, 0.09262, [5, 7], 0.02212, []),
        (Fraction(1, 5), 0.05000, 0.05088, 0.46603, 0.08723, [5], 0.05044, []),
        (Fraction(1, 4), 0.12500, 0.11858, 0.50212, 0.12413, [], 0.11858, []),
        (Fraction(3, 10), 0.02500, 0.02212, 0.49846, 0.09205, [], 0.02212, []),
        (Fraction(7, 20), 0.00625, 0.00531, 0.49062, 0.08634, [31, 43], 0.00487, [7]),
        (Fraction(2, 5), 0.05000, 0.05044, 0.47293, 0.08916, [], 0.05088, [7]),
        (Fraction(1, 2), 0.50000, 0.49602, 0.50388, 0.24926, [], 0.49602, []),
        (Fraction(1, 1), 1.00000, 1.00000, 0.00076, 0.00004, [], 1.00000, []),
    ]
    for frac, th_d, e_p1, e_mu, e_vr, exc, e_cp1, c_exc in expected_tab3:
        a, q = frac.numerator, frac.denominator
        if q > 1:
            assert round(float(delta_2(q)), 5) == th_d
        vals = [pow(2, ((p - 1) * a) // q, p) / p for p in ps_20k]
        mu, vr = mean_var(vals)
        p1 = sum(1 for p in ps_20k if pow(2, ((p - 1) * a) // q, p) == 1) / len(ps_20k)
        got_exc = [p for p in ps_20k if pow(2, ((p - 1) * a) // q, p) == 1 and q > 1 and p % q != 1]
        assert round(p1, 5) == e_p1, (frac, p1, e_p1)
        assert round(mu, 5) == e_mu, (frac, mu, e_mu)
        assert round(vr, 5) == e_vr, (frac, vr, e_vr)
        assert got_exc == exc, (frac, got_exc, exc)
        # Complement 1 - alpha
        comp_a = q - a
        cp1 = sum(1 for p in ps_20k if pow(2, ((p - 1) * comp_a) // q, p) == 1) / len(ps_20k)
        got_cexc = [p for p in ps_20k if pow(2, ((p - 1) * comp_a) // q, p) == 1 and q > 1 and p % q != 1]
        assert round(cp1, 5) == e_cp1, (1 - frac, cp1, e_cp1)
        assert got_cexc == c_exc, (1 - frac, got_cexc, c_exc)
    print("  [TABLE 3] All 9 complementary rows of Table 3 (exp07, p <= 20,000) verified identically.")

    # 6. Proposition 1 & Table 4 Left (Smoothed Thomae on ps_10k)
    # Verify Proposition 1 right-sided floor locking vs left-sided shift at alpha_0 = 1/2
    delta_right = 0.5 / (10_000 - 1)
    for p in ps_10k:
        assert int((p - 1) * (0.5 + delta_right)) == (p - 1) // 2
        assert int((p - 1) * (0.5 - delta_right)) == (p - 1) // 2 - 1

    expected_smooth = [
        (0.3982, [0.00165, 0.00217, 0.00332, 0.00020]),
        (0.4000, [0.00439, 0.00278, 0.00588, 0.02161]),
        (0.5000, [0.01574, 0.02461, 0.06271, 0.21629]),
    ]
    sigmas = (0.05, 0.01, 0.002, 0.0002)
    for center, exp_vals in expected_smooth:
        for sigma, exp_v in zip(sigmas, exp_vals):
            tot = 0.0
            for j in range(41):
                t_val = center + sigma * (-1.0 + 2.0 * j / 40.0)
                tot += sum(1 for p in ps_10k if pow(2, int((p - 1) * t_val), p) == 1) / len(ps_10k)
            avg = round(tot / 41.0, 5)
            assert avg == exp_v, (center, sigma, avg, exp_v)
    print("  [TABLE 4A] Proposition 1 & smoothed Thomae table (p <= 10,000) verified identically.")

    # 7. Theorem 2 & Table 4 Right (2-adic Inverse Orbit & Iterated Std Nicolian)
    all_odd_200k = [p for p in primes_200k if p >= 3]
    for p in all_odd_200k:
        x = p
        j = 0
        prod = Fraction(1)
        while x >= 3 and (x & 1) == 1:
            x_next = (x + 1) // 2
            assert x_next == pow(2, -1, x)
            j += 1
            assert x_next == (p - 1) // (1 << j) + 1
            prod *= Fraction(x_next, x)
            x = x_next
        v2 = (p - 1 & -(p - 1)).bit_length() - 1
        assert j == v2 and x % 2 == 0 and x >= 2
        assert prod == Fraction(1, 1 << j) + Fraction((1 << j) - 1, (1 << j) * p)

    ps_5_200k = [p for p in all_odd_200k if p >= 5]
    assert len(ps_5_200k) == 17_982
    depth_hist: dict[int, int] = {}
    half_inv_hits = []
    for p in ps_5_200k:
        v2 = (p - 1 & -(p - 1)).bit_length() - 1
        depth_hist[v2] = depth_hist.get(v2, 0) + 1
        if p % 4 == 1:
            x1 = (p + 1) // 2
            r_half = pow(2, x1 // 2, x1)
            half_inv_hits.append(1 if 2 * r_half > x1 else 0)
    assert len(half_inv_hits) == 8_977
    assert round(sum(half_inv_hits) / len(half_inv_hits), 5) == 0.47666

    expected_depths = {1: 0.50078, 2: 0.25086, 3: 0.12440, 4: 0.06228, 5: 0.03059, 6: 0.01574}
    for k, exp_prob in expected_depths.items():
        got = round(depth_hist[k] / len(ps_5_200k), 5)
        assert got == exp_prob, (k, got, exp_prob)

    expected_iter_std = {
        2: ([0.32252, 0.19186, 0.19385, 0.18694, 0.16544], [19987, 11939, 6511, 3365, 1530]),
        3: ([0.35035, 0.23114, 0.24919, 0.26592, 0.26631], [19881, 13123, 8236, 5168, 2999]),
        10: ([0.39538, 0.30988, 0.32179, 0.28220, 0.21786], [19930, 14103, 9783, 5877, 2844]),
    }
    for b, (exp_means, exp_alive) in expected_iter_std.items():
        cur_vals = list(range(3, 20_003))
        means, alive = [], []
        for _ in range(5):
            next_vals, fracs = [], []
            for x in cur_vals:
                r = pow(b, x, x)
                fracs.append(r / x)
                if r >= 2:
                    next_vals.append(r)
            means.append(round(sum(fracs) / len(fracs), 5))
            alive.append(len(next_vals))
            cur_vals = next_vals
        assert means == exp_means, (b, means, exp_means)
        assert alive == exp_alive, (b, alive, exp_alive)
    print(f"  [TABLE 4B] Exact Theorem 2 on {len(all_odd_200k):,} primes & all orbit/extinction counts verified.")


# ---------------------------------------------------------------------------
# Section 3: Bivariate Partial Nicolian N_{b1, b2}^{(alpha, beta)}(p)
# ---------------------------------------------------------------------------


def verify_section3_bivariate(primes_200k: list[int]) -> None:
    """Verify Theorem 3 and Table 5."""
    print("[Section 3] Verifying Theorem 3 and Table 5...")
    ps_20k = [p for p in primes_200k if 5 <= p <= 20_000]
    ps_3k = [p for p in primes_200k if 5 <= p <= 3_000]
    assert len(ps_3k) == 428

    # 1. Theorem 3(2): exact ridge N_{2,4} == 1/p iff p == 1 mod Q (zero exceptions for p >= 5!)
    #    and exact 1/2-periodicity in beta across all odd primes p >= 3.
    ridge_points = [
        (Fraction(0, 1), Fraction(1, 2)),
        (Fraction(1, 1), Fraction(1, 2)),
        (Fraction(1, 5), Fraction(2, 5)),
        (Fraction(2, 5), Fraction(3, 10)),
        (Fraction(3, 5), Fraction(1, 5)),
        (Fraction(4, 5), Fraction(1, 10)),
        (Fraction(1, 5), Fraction(9, 10)),
        (Fraction(2, 5), Fraction(4, 5)),
    ]
    for fa, fb in ridge_points:
        assert (fa + 2 * fb).denominator == 1
        Q = math.lcm(fa.denominator, fb.denominator)
        for p in ps_20k:
            e1 = ((p - 1) * fa.numerator) // fa.denominator
            e2 = ((p - 1) * fb.numerator) // fb.denominator
            r = (pow(2, e1, p) * pow(4, e2, p)) % p
            assert (r == 1) == (p % Q == 1), (fa, fb, p, r)

    # Exact 1/2-periodicity in beta on all odd primes 3 <= p <= 20,000
    odd_ps_20k = [p for p in primes_200k if 3 <= p <= 20_000]
    for b_idx in range(6):
        fb = Fraction(b_idx, 10)
        fb_shift = fb + Fraction(1, 2)
        for p in odd_ps_20k:
            e = ((p - 1) * fb.numerator) // fb.denominator
            es = ((p - 1) * fb_shift.numerator) // fb_shift.denominator
            assert pow(4, e, p) == pow(4, es, p)

    # 2. Build 11x11 matrices P_{2,4} and P_{2,3} on ps_3k and verify rank & SVDs
    def build_P(b1: int, b2: int) -> list[list[float]]:
        mat = []
        for i in range(11):
            fa = Fraction(i, 10)
            row = []
            for j in range(11):
                fb = Fraction(j, 10)
                c1 = 0
                for p in ps_3k:
                    e1 = ((p - 1) * fa.numerator) // fa.denominator
                    e2 = ((p - 1) * fb.numerator) // fb.denominator
                    if (pow(b1, e1, p) * pow(b2, e2, p)) % p == 1:
                        c1 += 1
                row.append(c1 / len(ps_3k))
            mat.append(row)
        return mat

    P24 = build_P(2, 4)
    P23 = build_P(2, 3)
    assert matrix_rank_rref(P24) == 5
    assert matrix_rank_rref(P23) == 10

    def svd_top6(mat: list[list[float]]) -> list[float]:
        G = [[sum(mat[i][k] * mat[j][k] for k in range(11)) for j in range(11)] for i in range(11)]
        return [round(math.sqrt(ev), 5) for ev in jacobi_sym_eigenvalues(G)[:6]]

    sv24 = svd_top6(P24)
    sv23 = svd_top6(P23)
    assert sv24 == [2.60328, 0.54943, 0.32331, 0.31541, 0.31202, 0.0]
    assert sv23 == [2.28136, 0.24071, 0.20813, 0.03465, 0.02017, 0.01848]

    # Check exact Table 5 peak probabilities
    tab5_24 = [
        (0, 5, 1.00000),
        (10, 5, 1.00000),
        (5, 0, 0.49065),
        (2, 4, 0.24065),
        (4, 3, 0.24065),
        (1, 2, 0.11682),
    ]
    for i, j, exp_v in tab5_24:
        assert round(P24[i][j], 5) == exp_v, ((i, j), P24[i][j], exp_v)
    assert round(P24[3][1], 5) == 0.11449

    tab5_23 = [
        (5, 5, 0.49533),
        (5, 0, 0.49065),
        (0, 5, 0.48598),
        (0, 2, 0.05374),
        (2, 4, 0.04907),
        (2, 3, 0.01636),
    ]
    for i, j, exp_v in tab5_23:
        assert round(P23[i][j], 5) == exp_v, ((i, j), P23[i][j], exp_v)

    print("  [TABLE 5] Theorem 3 ridge/periodicity laws, ranks (5 vs 10), SVDs, and all peaks verified.")


# ---------------------------------------------------------------------------
# Section 4: Multi-Base Order Matrix & Vector Geometry in R^d
# ---------------------------------------------------------------------------


def verify_section4_svd_and_r4(primes_200k: list[int]) -> None:
    """Verify Proposition 2 and Tables 6, 7, 8 (plus exp11 float64 cross-check)."""
    print("[Section 4] Verifying Proposition 2 and Tables 6, 7, 8...")

    # 1. Proposition 2(1): Exact small-alpha linear regime on 3 <= n <= 1002
    N_cut = 1_002
    ints_1k = list(range(3, N_cut + 1))
    alpha_small = 0.05  # < ln(2)/ln(1002) = 0.100317
    assert alpha_small < math.log(2.0) / math.log(N_cut)
    for b in (2, 3, 5, 6, 7, 10):
        direct = sum(pow(b, int(n**alpha_small), n) / n for n in ints_1k) / (N_cut - 2)
        formula = (
            b * sum(1.0 / n for n in range(b + 1, N_cut + 1))
            + sum((b % n) / n for n in range(3, b + 1))
        ) / (N_cut - 2)
        assert abs(direct - formula) < 1e-15

    # Proposition 2(2): saturation thresholds at N = 1002
    expected_sat = {10: 0.159, 7: 0.183, 6: 0.195, 5: 0.211, 3: 0.266, 2: 0.333}
    for b, exp_a in expected_sat.items():
        got = round(math.log(math.log(N_cut) / math.log(b)) / math.log(N_cut), 3)
        assert got == exp_a, (b, got, exp_a)

    # 2. Table 6 (tab:power-n2): N_2^{[alpha]} on primes 5..10000 vs ints 3..5002
    ps_10k = [p for p in primes_200k if 5 <= p <= 10_000]
    ints_5k = list(range(3, 5_003))
    expected_tab6 = [
        (2, 0.01013, 0.00032, 0.01153, 0.00034),
        (4, 0.48700, 0.08327, 0.49497, 0.08301),
        (6, 0.50729, 0.08501, 0.47354, 0.08806),
        (8, 0.49725, 0.08848, 0.46676, 0.09065),
        (10, 0.00269, 0.00029, 0.29910, 0.09937),
        (12, 0.49005, 0.08166, 0.46337, 0.09026),
        (14, 0.49956, 0.08755, 0.46244, 0.08898),
        (16, 0.51039, 0.08360, 0.46511, 0.09014),
        (18, 0.47421, 0.08207, 0.46212, 0.08997),
        (20, 0.00269, 0.00029, 0.35796, 0.09948),
    ]
    for j, e_pmu, e_pvr, e_imu, e_ivr in expected_tab6:
        f = Fraction(j, 10)
        pv = [pow(2, iroot(p**f.numerator, f.denominator), p) / p for p in ps_10k]
        iv = [pow(2, iroot(n**f.numerator, f.denominator), n) / n for n in ints_5k]
        pmu, pvr = mean_var(pv)
        imu, ivr = mean_var(iv)
        assert round(pmu, 5) == e_pmu
        assert round(pvr, 5) == e_pvr
        assert round(imu, 5) == e_imu
        assert round(ivr, 5) == e_ivr
    print("  [TABLE 6] Continuous power Nicolian primes vs integers verified identically.")

    # 3. Table 7 (tab:svd-corr): 6 x 30 Multi-Base Order Matrix via exact iroot + Jacobi
    bases_6 = [2, 3, 5, 6, 7, 10]
    exps_exact = []
    exps_float = []
    for j in range(1, 31):
        f = Fraction(j, 10)
        a_flt = round(0.1 * j, 1)
        exps_exact.append([iroot(n**f.numerator, f.denominator) for n in ints_1k])
        exps_float.append([int(n**a_flt + 1e-12) for n in ints_1k])

    def compute_svd_corr(exps_table: list[list[int]]) -> tuple[list[list[float]], list[float], list[float], list[list[float]]]:
        A = [
            [sum(pow(b, e, n) / n for n, e in zip(ints_1k, exps)) / len(ints_1k) for exps in exps_table]
            for b in bases_6
        ]
        Ac = [[x - sum(row) / 30.0 for x in row] for row in A]
        G = [[sum(Ac[i][k] * Ac[j][k] for k in range(30)) for j in range(6)] for i in range(6)]
        evals = jacobi_sym_eigenvalues(G)
        svs = [math.sqrt(ev) for ev in evals]
        tot_e = sum(evals)
        cum = []
        acc = 0.0
        for ev in evals:
            acc += ev
            cum.append(acc / tot_e)
        corr = []
        for i in range(6):
            row_c = []
            norm_i = math.sqrt(sum(x * x for x in Ac[i]))
            for k in range(6):
                norm_k = math.sqrt(sum(x * x for x in Ac[k]))
                dot = sum(Ac[i][m] * Ac[k][m] for m in range(30))
                row_c.append(dot / (norm_i * norm_k))
            corr.append(row_c)
        return A, svs, cum, corr

    A_ex, sv_ex, cum_ex, corr_ex = compute_svd_corr(exps_exact)
    assert [round(v, 5) for v in sv_ex] == [1.16375, 0.43709, 0.22129, 0.06573, 0.05648, 0.04259]
    assert [round(c, 5) for c in cum_ex] == [0.84452, 0.96365, 0.99419, 0.99688, 0.99887, 1.0]
    assert [round(c * 100.0, 2) for c in cum_ex] == [84.45, 96.36, 99.42, 99.69, 99.89, 100.0]

    expected_corr = [
        [1.0000, 0.8551, 0.8010, 0.6956, 0.5506, 0.6455],
        [0.8551, 1.0000, 0.9572, 0.8392, 0.7013, 0.7836],
        [0.8010, 0.9572, 1.0000, 0.9473, 0.8596, 0.9088],
        [0.6956, 0.8392, 0.9473, 1.0000, 0.9558, 0.9796],
        [0.5506, 0.7013, 0.8596, 0.9558, 1.0000, 0.9701],
        [0.6455, 0.7836, 0.9088, 0.9796, 0.9701, 1.0000],
    ]
    for i in range(6):
        for k in range(6):
            assert round(corr_ex[i][k], 4) == expected_corr[i][k], (i, k, corr_ex[i][k])

    # Cross-check exp11 float64 baseline mentioned in text (4 boundary underflows)
    _, sv_fl, cum_fl, _ = compute_svd_corr(exps_float)
    assert [round(v, 5) for v in sv_fl] == [1.16379, 0.43706, 0.22129, 0.06576, 0.05673, 0.04254]
    assert round(cum_fl[2], 5) == 0.99417
    print("  [TABLE 7] 6x30 SVD (99.42% / 0.99419 + exp11 0.99417 cross-check) & 6x6 correlations verified.")

    # 4. Table 8 (tab:vec-r4): R^4 trajectory for bases (2, 3, 5, 10) over alpha in [0.2, 3.0]
    idx_map = {2: 0, 3: 1, 5: 2, 10: 5}
    bases_4 = (2, 3, 5, 10)
    # Columns j=2..30 correspond to indices 1..29 in A_ex
    curve_4 = [[A_ex[idx_map[b]][col] for b in bases_4] for col in range(1, 30)]
    arc_len = 0.0
    diffs = {b: [] for b in bases_4}
    areas = {b: 0.0 for b in bases_4}
    for t in range(len(curve_4) - 1):
        c0, c1 = curve_4[t], curve_4[t + 1]
        arc_len += math.sqrt(sum((c1[k] - c0[k]) ** 2 for k in range(4)))
        for k, b in enumerate(bases_4):
            diffs[b].append(c1[k] - c0[k])
            areas[b] += 0.5 * (c0[k] + c1[k]) * 0.1
    assert round(arc_len, 5) == 2.38039
    assert {b: round(areas[b], 5) for b in bases_4} == {
        2: 1.17989,
        3: 1.24616,
        5: 1.25319,
        10: 1.27253,
    }
    expected_r4_vals = {
        1: (0.02457, 0.06327, 0.23807, 0.43162),  # alpha=0.2
        2: (0.13430, 0.49115, 0.48723, 0.47730),  # alpha=0.3
        9: (0.28724, 0.31945, 0.34028, 0.38343),  # alpha=1.0
        19: (0.35306, 0.36052, 0.37272, 0.39281),  # alpha=2.0
    }
    for col, exp_t in expected_r4_vals.items():
        got_t = tuple(round(A_ex[idx_map[b]][col], 5) for b in bases_4)
        assert got_t == exp_t, (col, got_t, exp_t)

    expected_meta_corrs = {
        (3, 5): 0.94710,
        (5, 10): 0.77722,
        (3, 10): 0.70740,
        (2, 10): 0.53752,
        (2, 3): 0.48537,
        (2, 5): 0.43159,
    }
    for (b1, b2), exp_r in expected_meta_corrs.items():
        xs, ys = diffs[b1], diffs[b2]
        mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
        vx = sum((x - mx) ** 2 for x in xs)
        vy = sum((y - my) ** 2 for y in ys)
        r = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / math.sqrt(vx * vy)
        assert round(r, 5) == exp_r, ((b1, b2), r, exp_r)
    print("  [TABLE 8] R^4 arc length (2.38039), areas, & all 6 meta-derivative correlations verified.")


# ---------------------------------------------------------------------------
# Section 5: Matrix Nicolian in GL_2(F_p) for the Fibonacci Matrix
# ---------------------------------------------------------------------------


def verify_section5_gl2_fibonacci(primes_200k: list[int]) -> None:
    """Verify Theorem 4, Proposition 3, Remark on p=2,3,5, and Table 9."""
    print("[Section 5] Verifying Theorem 4, Proposition 3, and Table 9...")
    F = (1, 1, 1, 0)

    # 1. Exact Theorem 4 & Proposition 3 checks across all 7 <= p <= 50,000
    ps_50k = [p for p in primes_200k if 7 <= p <= 50_000]
    split_50k = [p for p in ps_50k if p % 5 in (1, 4)]
    inert_50k = [p for p in ps_50k if p % 5 in (2, 3)]

    for p in split_50k:
        assert mat2_pow_mod(F, p - 1, p) == (1, 0, 0, 1)
        M_half = mat2_pow_mod(F, (p - 1) // 2, p)
        if p % 4 == 3:
            assert (M_half[0] + M_half[3]) % p == 0
            assert M_half not in ((1, 0, 0, 1), (p - 1, 0, 0, p - 1))
        else:
            assert M_half in ((1, 0, 0, 1), (p - 1, 0, 0, p - 1))
        # Proposition 3 checks: alpha=2/5 never yields -I, nor +I when p == 4 mod 5
        M_25 = mat2_pow_mod(F, (2 * (p - 1)) // 5, p)
        assert M_25 != (p - 1, 0, 0, p - 1)
        if p % 5 == 4:
            assert M_25 != (1, 0, 0, 1)
        # Proposition 3 check: alpha=1/4 never yields +-I unless p == 1 mod 8
        M_14 = mat2_pow_mod(F, (p - 1) // 4, p)
        if p % 8 != 1:
            assert M_14 not in ((1, 0, 0, 1), (p - 1, 0, 0, p - 1))

    for p in inert_50k:
        assert mat2_pow_mod(F, p + 1, p) == (p - 1, 0, 0, p - 1)
        assert mat2_pow_mod(F, 2 * (p + 1), p) == (1, 0, 0, 1)
        assert mat2_pow_mod(F, p - 1, p) == (p - 1, 1, 1, p - 2)
        M_half = mat2_pow_mod(F, (p + 1) // 2, p)
        assert M_half not in ((1, 0, 0, 1), (p - 1, 0, 0, p - 1))
        assert mat2_mul_mod(M_half, M_half, p) == (p - 1, 0, 0, p - 1)
        if p % 4 == 3:
            assert (M_half[0] + M_half[3]) % p == 0
        else:
            assert (
                M_half[1] == 0
                and M_half[2] == 0
                and M_half[0] == M_half[3]
                and (M_half[0] * M_half[0] + 1) % p == 0
            )
    print(f"  [EXACT] Theorem 4 & Prop 3 verified on all {len(ps_50k):,} primes 7 <= p <= 50,000.")

    # Remark: small primes p in {2, 3, 5}
    assert mat2_pow_mod(F, 3, 2) == (1, 0, 0, 1)
    assert mat2_pow_mod(F, 4, 3) == (2, 0, 0, 2)
    assert mat2_pow_mod(F, 5, 5) == (3, 0, 0, 3)
    assert mat2_pow_mod(F, 20, 5) == (1, 0, 0, 1)
    for k in range(1, 20):
        assert mat2_pow_mod(F, k, 5) != (1, 0, 0, 1)

    # 2. Table 9 (tab:gl2-fib) on all 1,226 primes 7 <= p <= 10,000
    split_10k = [p for p in split_50k if p <= 10_000]
    inert_10k = [p for p in inert_50k if p <= 10_000]
    assert len(split_10k) == 609 and len(inert_10k) == 617

    expected_tab9 = [
        (Fraction(1, 4), (0.05747, 0.05747, 0.36024), (0.0, 0.0, 0.50770), (0.0, 0.0, 0.50934)),
        (Fraction(1991, 5000), (0.0, 0.0, 0.51406), (0.0, 0.0, 0.50825), (0.0, 0.0, 0.50147)),
        (Fraction(2, 5), (0.09852, 0.0, 0.46931), (0.0, 0.0, 0.49562), (0.0, 0.0, 0.49190)),
        (Fraction(1, 2), (0.24959, 0.24631, 0.24629), (0.0, 0.0, 0.50050), (0.0, 0.0, 0.23326)),
        (Fraction(1, 1), (1.0, 0.0, 0.00210), (0.0, 0.0, 0.99605), (0.0, 1.0, 0.99737)),
    ]
    for fa, exp_split, exp_in_m1, exp_in_p1 in expected_tab9:
        for plist, use_p1, exp_t in (
            (split_10k, False, exp_split),
            (inert_10k, False, exp_in_m1),
            (inert_10k, True, exp_in_p1),
        ):
            cI = cnI = 0
            tr_sum = 0.0
            for p in plist:
                base_ord = (p + 1) if use_p1 else (p - 1)
                e = (base_ord * fa.numerator) // fa.denominator
                M = mat2_pow_mod(F, e, p)
                if M == (1, 0, 0, 1):
                    cI += 1
                elif M == (p - 1, 0, 0, p - 1):
                    cnI += 1
                tr_sum += ((M[0] + M[3]) % p) / p
            n = len(plist)
            got = (round(cI / n, 5), round(cnI / n, 5), round(tr_sum / n, 5))
            assert got == exp_t, (fa, use_p1, got, exp_t)
    print("  [TABLE 9] All 45 entries of Table 9 (GL_2(F_p) on 7 <= p <= 10,000) verified identically.")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------


def main() -> None:
    """Run full Paper 8 verification suite."""
    t0 = time.perf_counter()
    primes_200k = sieve_primes(200_000)

    verify_section2_thomae_and_2adic(primes_200k)
    verify_section3_bivariate(primes_200k)
    verify_section4_svd_and_r4(primes_200k)
    verify_section5_gl2_fibonacci(primes_200k)

    elapsed = time.perf_counter() - t0
    print("=" * 72)
    print(f"ALL PAPER 8 VERIFICATIONS PASSED in {elapsed:.3f}s.")
    print("=" * 72)


if __name__ == "__main__":
    main()
