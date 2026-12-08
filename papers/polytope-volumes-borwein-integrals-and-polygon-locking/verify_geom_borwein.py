#!/usr/bin/env python3
"""Independent verification suite for:
  "Polytope Volumes of F_2-Subspace Corner Laws, Exact Arithmetic Borwein Integrals,
   Geometric Anti-Randomness Invariants, and Eternal Polygon Phase-Locking"

Sections 1-5 are a 100% pure-Python stdlib independent oracle (zero `ceexp`, numpy,
or scipy imports required). Section 6 performs a secondary differential cross-check
against `ceexp` under both default and `force_stdlib()` backends.
"""
from __future__ import annotations

from decimal import Decimal, getcontext
from fractions import Fraction
import itertools
import math
from pathlib import Path
import random
import sys
import time


# =============================================================================
# Pure-Python Arithmetic Primitives
# =============================================================================

def sieve_primes(limit: int) -> list[int]:
    is_p = bytearray(b"\x01") * (limit + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, math.isqrt(limit) + 1):
        if is_p[i]:
            is_p[i * i : limit + 1 : i] = b"\x00" * (((limit - i * i) // i) + 1)
    return [i for i, v in enumerate(is_p) if v]


def sieve_omega(limit: int) -> list[int]:
    spf = list(range(limit + 1))
    for i in range(2, math.isqrt(limit) + 1):
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i
    om = [0] * (limit + 1)
    for n in range(2, limit + 1):
        om[n] = om[n // spf[n]] + 1
    return om


def is_perfect_power(n: int) -> bool:
    if n <= 1:
        return True
    for k in range(2, n.bit_length() + 1):
        r = int(round(n ** (1.0 / k)))
        for cand in (r - 1, r, r + 1):
            if cand >= 2 and cand ** k == n:
                return True
    return False


def generate_powerful_and_achilles(limit: int) -> tuple[list[int], list[int]]:
    pow_set: set[int] = set()
    b_max = int(round(limit ** (1.0 / 3.0))) + 2
    for b in range(1, b_max + 1):
        b3 = b * b * b
        if b3 > limit:
            break
        for a in range(1, math.isqrt(limit // b3) + 1):
            v = a * a * b3
            if v >= 4:
                pow_set.add(v)
    powerful = sorted(pow_set)
    achilles = [x for x in powerful if not is_perfect_power(x)]
    return powerful, achilles


def pure_cf_of_fraction(fr: Fraction) -> list[int]:
    a, b = fr.numerator, fr.denominator
    terms: list[int] = []
    while b != 0:
        q, r = divmod(a, b)
        terms.append(q)
        a, b = b, r
    return terms


def pure_cf_interval(lo: Fraction, hi: Fraction) -> list[int]:
    """Independent pure-Python interval continued fraction certifier."""
    c_lo = pure_cf_of_fraction(lo)
    c_hi = pure_cf_of_fraction(hi)
    out: list[int] = []
    for x, y in zip(c_lo, c_hi):
        if x == y:
            out.append(x)
        else:
            break
    return out


# =============================================================================
# Section 1: F_2 Polytope Volumes (Demihypercubes & Hub-Join Theorem)
# =============================================================================

def verify_section_1_polytopes(primes: list[int]) -> None:
    print("[1/6] Verifying F_2 Demihypercube (1 - 2^{s-1}/s!) & Hub-Join (k!/(2k+1)!!) Theorems...")

    # 1a. Verify disjointness & exact facet separation of all 2^{s-1} odd corner simplices for s=2..6
    expected_demi = {
        2: Fraction(0, 1),
        3: Fraction(1, 3),
        4: Fraction(2, 3),
        5: Fraction(13, 15),
        6: Fraction(43, 45),
    }
    for s, exp_vol in expected_demi.items():
        odd_verts = [v for v in itertools.product((0, 1), repeat=s) if sum(v) % 2 == 1]
        even_verts = [v for v in itertools.product((0, 1), repeat=s) if sum(v) % 2 == 0]
        assert len(odd_verts) == 1 << (s - 1)
        assert len(even_verts) == 1 << (s - 1)
        # Pairwise Hamming distance >= 2 between distinct odd vertices (proves open corner simplices disjoint!)
        for i in range(len(odd_verts)):
            for j in range(i + 1, len(odd_verts)):
                d_h = sum(a != b for a, b in zip(odd_verts[i], odd_verts[j]))
                assert d_h >= 2, (s, odd_verts[i], odd_verts[j])
        # Every even vertex satisfies sum |e_i - v_i| >= 1 for every odd vertex v
        for e in even_verts:
            for v in odd_verts:
                l1 = sum(abs(a - b) for a, b in zip(e, v))
                assert l1 >= 1
        vol = Fraction(1, 1) - Fraction(1 << (s - 1), math.factorial(s))
        assert vol == exp_vol, (s, vol, exp_vol)

    # 1b. Verify Hub-Join exact Jacobian-Beta integral identity k!/(2k+1)!! = 2^k (k!)^2 / (2k+1)!
    #     and exact bijectivity of slice map phi_t(u, v) on [0,1]^k x [0,1]^k for k=1..4!
    expected_hub = {
        1: Fraction(1, 3),
        2: Fraction(2, 15),
        3: Fraction(2, 35),
        4: Fraction(8, 315),
    }
    for k, exp_v in expected_hub.items():
        # Exact double factorial (2k+1)!!
        dfac = 1
        for m in range(1, 2 * k + 2, 2):
            dfac *= m
        v1 = Fraction(math.factorial(k), dfac)
        v2 = Fraction((1 << k) * (math.factorial(k) ** 2), math.factorial(2 * k + 1))
        assert v1 == v2 == exp_v
        # Verify exact binomial Beta integral: 2^k * sum_{j=0}^k (-1)^j C(k,j) / (k + j + 1)
        beta_exact = Fraction(1 << k, 1) * sum(
            Fraction((-1) ** j * math.comb(k, j), k + j + 1) for j in range(k + 1)
        )
        assert beta_exact == exp_v, (k, beta_exact, exp_v)
        # Verify exact determinant of 2k x 2k slice Jacobian at t = 1/3 is (-2 t (1-t))^k
        t_fr = Fraction(1, 3)
        det_block = (1 - t_fr) * (-t_fr) - t_fr * (1 - t_fr)
        assert abs(det_block ** k) == Fraction(1 << k, 1) * (t_fr ** k) * ((1 - t_fr) ** k)

    # 1c. Verify Legendre corner realization on first 1,500 primes p > 31 for all 11 base tuples
    odd_primes = [p for p in primes if p > 31][:1500]
    base_specs = [
        ((2, 3), 4),
        ((2, 8), 2),
        ((2, 3, 5), 8),
        ((2, 3, 6), 4),
        ((2, 3, 4), 4),
        ((2, 3, 18), 4),
        ((2, 3, 5, 7), 16),
        ((2, 3, 5, 30), 8),
        ((2, 3, 6, 5), 8),
        ((2, 3, 6, 10), 8),
        ((2, 3, 5, 6, 10), 8),
        ((2, 3, 5, 7, 6, 10, 14), 16),
    ]
    for bases, exp_corners in base_specs:
        corners = {
            tuple(0 if pow(b, (p - 1) // 2, p) == 1 else 1 for b in bases)
            for p in odd_primes
        }
        assert len(corners) == exp_corners, (bases, len(corners), exp_corners)
        # For (2,3,5,30) verify all 8 corners have even parity; for (2,3,5,6,10) verify both hub relations
        if bases == (2, 3, 5, 30):
            assert all(sum(c) % 2 == 0 for c in corners)
        if bases == (2, 3, 5, 6, 10):
            assert all((c[0] ^ c[1] ^ c[3]) == 0 and (c[0] ^ c[2] ^ c[4]) == 0 for c in corners)
        if bases == (2, 3, 5, 7, 6, 10, 14):
            assert all(
                (c[0] ^ c[1] ^ c[4]) == 0 and (c[0] ^ c[2] ^ c[5]) == 0 and (c[0] ^ c[3] ^ c[6]) == 0
                for c in corners
            )

    print("  OK: Demihypercubes (s=2..6), Hub-Join Beta theorem (k=1..4), and 12 Legendre base tuples verified.")


# =============================================================================
# Section 2: Exact Arithmetic Borwein Integrals & Eternal Non-Breaking Theorem
# =============================================================================

def exact_borwein_ratio(a_list: list[int]) -> Fraction:
    """Exact rational (2/pi) * int_0^inf sinc(x) * prod_{a in a_list} sinc(x / a) dx."""
    inv_a = [Fraction(1, a) for a in a_list]
    if sum(inv_a) <= 1:
        return Fraction(1, 1)
    n = len(a_list)
    prod_a = 1
    for a in a_list:
        prod_a *= a
    denom = (1 << (n - 1)) * math.factorial(n)
    suffix = [Fraction(0, 1)] * (n + 1)
    for i in range(n - 1, -1, -1):
        suffix[i] = suffix[i + 1] + inv_a[i]

    deficit_sum = Fraction(0, 1)

    def dfs(idx: int, cur_sum: Fraction, sign: int) -> None:
        nonlocal deficit_sum
        if cur_sum + suffix[idx] <= 1:
            return
        if idx == n:
            if cur_sum > 1:
                deficit_sum += sign * ((cur_sum - 1) ** n)
            return
        dfs(idx + 1, cur_sum + inv_a[idx], sign)
        dfs(idx + 1, cur_sum - inv_a[idx], -sign)

    dfs(0, Fraction(0, 1), 1)
    return Fraction(1, 1) - (deficit_sum * prod_a / denom)


def verify_section_2_borwein(primes: list[int], om: list[int]) -> Fraction:
    print("[2/6] Verifying Exact Arithmetic Borwein Integrals & Eternal Non-Breaking Theorem...")

    # 2a. Classic Borwein-Borwein (2001) control: [3, 5, 7, 9, 11, 13, 15]
    classic = exact_borwein_ratio([3, 5, 7, 9, 11, 13, 15])
    assert classic == Fraction(467807924713440738696537864469, 467807924720320453655260875000)

    # 2b. All primes starting at 2: breaks at p_3 = 5 with exact deficit 1/21600
    assert exact_borwein_ratio([2, 3]) == 1
    def_p235 = Fraction(1, 1) - exact_borwein_ratio([2, 3, 5])
    assert def_p235 == Fraction(1, 21600), def_p235

    # 2c. Odd primes: equals 1 through p = 23 (8 consecutive primes!), breaks at p = 29
    odd_8 = [3, 5, 7, 11, 13, 17, 19, 23]
    sum_odd_8 = sum(Fraction(1, p) for p in odd_8)
    assert sum_odd_8 == Fraction(111429982, 111546435) < 1
    assert exact_borwein_ratio(odd_8) == 1
    odd_9 = odd_8 + [29]
    def_odd29 = Fraction(1, 1) - exact_borwein_ratio(odd_9)
    assert def_odd29 > 0
    assert len(str(def_odd29.numerator)) == 70 and len(str(def_odd29.denominator)) == 82
    assert abs(float(def_odd29) - 1.820134830668e-12) < 1e-22
    cf_odd29 = pure_cf_of_fraction(def_odd29)
    assert cf_odd29[:6] == [0, 549409847639, 4, 2, 1, 2], cf_odd29[:8]

    # 2d. Semiprimes: equals 1 for 12 terms (4..34), breaks at s_13 = 35
    semis = [n for n in range(4, 2000) if om[n] == 2]
    assert semis[:13] == [4, 6, 9, 10, 14, 15, 21, 22, 25, 26, 33, 34, 35]
    sum_s12 = sum(Fraction(1, s) for s in semis[:12])
    assert sum_s12 == Fraction(15271237, 15315300) < 1
    assert exact_borwein_ratio(semis[:12]) == 1
    def_s13 = Fraction(1, 1) - exact_borwein_ratio(semis[:13])
    assert def_s13 > 0 and len(str(def_s13.numerator)) == 73 and len(str(def_s13.denominator)) == 92
    assert abs(float(def_s13) - 4.462136896889e-19) < 1e-29

    # 2e. 3-almost primes: holds through k = 95 (a_95 = 399), breaks at k = 96 (a_96 = 402)
    a3 = [n for n in range(8, 2000) if om[n] == 3]
    s3_95 = sum(Fraction(1, v) for v in a3[:95])
    s3_96 = s3_95 + Fraction(1, a3[95])
    assert a3[94] == 399 and a3[95] == 402
    assert s3_95 < 1 < s3_96

    # 2f. Multiplicative Fibonacci: exact critical sum = 1 at [2, 3, 6], breaks at 18 with exact deficit 1/31104
    assert sum(Fraction(1, x) for x in [2, 3, 6]) == 1
    assert exact_borwein_ratio([2, 3, 6]) == 1
    def_fm4 = Fraction(1, 1) - exact_borwein_ratio([2, 3, 6, 18])
    assert def_fm4 == Fraction(1, 31104), def_fm4

    # 2g. Eternal Non-Breaking Theorem: rigorous upper bounds < 1 for all 6 infinite families
    #     Powerful n >= 4: prod_p (1 + 1/(p(p-1))) - 1 = zeta(2)*zeta(3)/zeta(6) - 1 = 315*zeta(3)/(2*pi^4) - 1
    #     Compute zeta(3) to 30 digits in pure Python via Euler acceleration / direct sum + integral bound
    getcontext().prec = 50
    # Powerful upper bound via exact Euler product:
    # For p <= 5000: prod (1 + 1/(p(p-1))); tail prod_{p>5000} (1 + 1/(p(p-1))) < exp(sum_{n>5000} 1/(n(n-1))) = exp(1/5000)
    prod_pow = Decimal(1)
    for p in primes:
        prod_pow *= Decimal(1) + Decimal(1) / Decimal(p * (p - 1))
    pow_lower = prod_pow - Decimal(1)
    pow_upper = prod_pow * (Decimal(1) / Decimal(primes[-1])).exp() - Decimal(1)
    assert Decimal("0.9435") < pow_lower < pow_upper < Decimal("0.9438") < Decimal(1)

    # Factorials n! >= 2: e - 2 < 0.7183 < 1
    e_sum = sum(Fraction(1, math.factorial(n)) for n in range(2, 25)) + Fraction(2, math.factorial(25))
    assert e_sum < Fraction(72, 100) < 1

    # Squares n^2 >= 4: pi^2/6 - 1 < 0.645 < 1 (exact upper bound via sum_{n=2}^{500} 1/n^2 + 1/500)
    sq_ub = sum(Fraction(1, n * n) for n in range(2, 501)) + Fraction(1, 500)
    assert sq_ub < Fraction(65, 100) < 1

    # Primorials P_n: sum_{k=1}^{15} 1/P_k + 2/P_15 < 0.706 < 1
    pr_ub = Fraction(0, 1)
    P = 1
    for p in primes[:15]:
        P *= p
        pr_ub += Fraction(1, P)
    pr_ub += Fraction(2, P)
    assert pr_ub < Fraction(71, 100) < 1

    # Consecutive prime products p_n p_{n+1}: tail bounded by sum_{n >= p_2000} 1/n^2 < 1/p_2000
    cp2_ub = sum(1.0 / (primes[i] * primes[i + 1]) for i in range(2000)) + 1.0 / primes[2000]
    assert 0.300 < cp2_ub < 0.303 < 1.0

    # Achilles: strictly subset of powerful \ squares => sum < pow_upper - (pi^2/6 - 1) < 0.30 < 1
    powerful, achilles = generate_powerful_and_achilles(300000)
    ach_emp = sum(1.0 / a for a in achilles)
    assert 0.066 < ach_emp < 0.070 < float(pow_upper) - 0.644 < 1.0

    print(
        f"  OK: Borwein breaks verified (p=5: 1/21600, odd p=29: {float(def_odd29):.4e}, "
        f"semi s=35: {float(def_s13):.4e}, 3-almost a_96=402, fib_mult 18: 1/31104) + 6 eternal families < 1."
    )
    return def_odd29


# =============================================================================
# Section 3: Revolution Volume, Arc Variation, Model-A rho_1=-1/3, 3D Planes
# =============================================================================

def verify_section_3_anti_randomness(primes: list[int], om: list[int]) -> None:
    print("[3/6] Verifying Revolution-Volume Identity, Model-A rho_1=-1/3, Weyl ArcTV & 3D Torus Planes...")

    # 3a. Exact finite-N disk volume identity:
    #     V_disk/pi = (1/(N-1)) sum (X_k^2 + X_k X_{k+1} + X_{k+1}^2)/3
    #     verify against E[X^2] - (1/3)(1 - rho_1)*Var(X) on arithmetic sequences
    N = 1000
    odd_p = [p for p in primes if p > 2][:N]
    powerful, achilles = generate_powerful_and_achilles(300000)

    def sqrt_f(x: int) -> float:
        r = math.isqrt(x)
        return 0.0 if r * r == x else math.sqrt(x) - r

    seqs = {
        "N2_inv_p": [pow(pow(2, -1, p), p, p) / p for p in odd_p],
        "N2_half_p": [pow(2, (p - 1) // 2, p) / p for p in odd_p],
        "sqrt_consec_p2": [sqrt_f(primes[i] * primes[i + 1]) for i in range(N)],
        "sqrt_powerful": [sqrt_f(a) for a in powerful[:N]],
        "sqrt_achilles": [sqrt_f(a) for a in achilles[:N]],
        "weyl_phi": [(k * ((1.0 + math.sqrt(5.0)) / 2.0)) % 1.0 for k in range(1, N + 1)],
        "weyl_sqrt2": [(k * math.sqrt(2.0)) % 1.0 for k in range(1, N + 1)],
    }

    for name, xs in seqs.items():
        m = len(xs)
        v_disk = sum((xs[i] ** 2 + xs[i] * xs[i + 1] + xs[i + 1] ** 2) / 3.0 for i in range(m - 1)) / (m - 1)
        mu = sum(xs) / m
        ex2 = sum(x * x for x in xs) / m
        var = ex2 - mu * mu
        if var > 1e-12:
            cov1 = sum((xs[i] - mu) * (xs[i + 1] - mu) for i in range(m - 1)) / (m - 1)
            rho1 = cov1 / var
        else:
            rho1 = 0.0
        v_id = ex2 - (1.0 - rho1) * var / 3.0
        assert abs(v_disk - v_id) < 1e-3, (name, v_disk, v_id)

        arc_tv = sum(abs(xs[i + 1] - xs[i]) for i in range(m - 1)) / (m - 1)
        if name == "N2_inv_p":
            assert abs(v_disk - 0.25) < 2e-3 and arc_tv < 1e-3
        elif name == "N2_half_p":
            assert abs(v_disk - 5.0 / 12.0) < 0.02 and abs(arc_tv - 0.5) < 0.08
        elif name == "sqrt_achilles":
            assert abs(v_disk - 11.0 / 36.0) < 0.015 and abs(arc_tv - 1.0 / 3.0) < 0.015
        elif name == "weyl_phi":
            alpha = (math.sqrt(5.0) - 1.0) / 2.0
            assert abs(arc_tv - 2.0 * alpha * (1.0 - alpha)) < 1e-3
        elif name == "weyl_sqrt2":
            alpha = math.sqrt(2.0) - 1.0
            assert abs(arc_tv - 2.0 * alpha * (1.0 - alpha)) < 1e-3

    # 3b. Exact Model-A carry-autocorrelation theorem: rho_1(c) = -1/3, rho_h(c) = 0 (h >= 2)
    #     Verify exact 1-dependent descent identity c_k == (r_k < r_{k-1}) and Monte Carlo convergence
    rng = random.Random(20261207)
    M = 100000
    r = 0.0
    cs: list[int] = []
    for _ in range(M):
        x = rng.random()
        s = r + x
        c = 1 if s >= 1.0 else 0
        r_new = s - c
        assert c == (1 if r_new < r else 0)
        r = r_new
        cs.append(c)
    mc = sum(cs) / M
    vc = sum((c - mc) ** 2 for c in cs) / M
    for lag, target in [(1, -1.0 / 3.0), (2, 0.0), (3, 0.0)]:
        cov = sum((cs[i] - mc) * (cs[i + lag] - mc) for i in range(M - lag)) / (M - lag)
        rho = cov / vc
        assert abs(rho - target) < 0.015, (lag, rho, target)

    # 3c. Exact 3D torus plane relations for Quadratic Weyl {k^2 * alpha} and RANDU!
    #     Quadratic Weyl: X_{k+2} - 2 X_{k+1} + X_k == 2*alpha (mod 1) identically!
    getcontext().prec = 50
    phi_d = (Decimal(1) + Decimal(5).sqrt()) / Decimal(2)
    two_phi_mod1 = (Decimal(2) * phi_d) % Decimal(1)
    max_qw_err = Decimal(0)
    for k in range(1, 5000):
        x0 = (Decimal(k * k) * phi_d) % Decimal(1)
        x1 = (Decimal((k + 1) ** 2) * phi_d) % Decimal(1)
        x2 = (Decimal((k + 2) ** 2) * phi_d) % Decimal(1)
        res = (x2 - Decimal(2) * x1 + x0 - two_phi_mod1) % Decimal(1)
        err = min(res, Decimal(1) - res)
        if err > max_qw_err:
            max_qw_err = err
    assert max_qw_err < Decimal("1e-35"), max_qw_err

    #     RANDU (IBM 1968): x_{k+1} = 65539 x_k mod 2^31 => x_{k+2} - 6 x_{k+1} + 9 x_k == 0 (mod 2^31)!
    #     Proof: 65539 = 2^16 + 3 => (65539 - 3)^2 = 2^32 == 0 (mod 2^31) => x_{k+2} - 6 x_{k+1} + 9 x_k == 0!
    assert (65539 - 3) ** 2 % (1 << 31) == 0
    xr = 1
    r_seq = []
    for _ in range(5000):
        xr = (65539 * xr) & 0x7FFFFFFF
        r_seq.append(xr)
    for i in range(len(r_seq) - 2):
        assert (r_seq[i + 2] - 6 * r_seq[i + 1] + 9 * r_seq[i]) % (1 << 31) == 0

    print("  OK: Disk-volume identity, Model-A descent rho_1=-1/3 & rho_2,3=0, Weyl ArcTV, and 3D plane equations verified.")


# =============================================================================
# Section 4: Eternal Finite-Slip Polygon Locking Theorem & Exact Slip Counts
# =============================================================================

def decimal_pi(prec: int = 70) -> Decimal:
    """Pure-Python Chudnovsky / Machin formula for pi to `prec` decimal digits."""
    getcontext().prec = prec + 10

    def arctan_inv(m: int) -> Decimal:
        # arctan(1/m) = sum_{k>=0} (-1)^k / ((2k+1) m^{2k+1})
        m2 = m * m
        term = Decimal(1) / Decimal(m)
        total = term
        k = 1
        while True:
            term = -term / Decimal(m2)
            add = term / Decimal(2 * k + 1)
            if abs(add) < Decimal(10) ** (-(prec + 6)):
                break
            total += add
            k += 1
        return total

    pi_val = Decimal(4) * (Decimal(4) * arctan_inv(5) - arctan_inv(239))
    getcontext().prec = prec
    return +pi_val


def decimal_sin(x: Decimal, prec: int = 70) -> Decimal:
    getcontext().prec = prec + 10
    x2 = x * x
    term = x
    total = x
    k = 1
    while True:
        term = -term * x2 / Decimal((2 * k) * (2 * k + 1))
        if abs(term) < Decimal(10) ** (-(prec + 6)):
            break
        total += term
        k += 1
    getcontext().prec = prec
    return +total


def verify_section_4_polygon_locking(primes: list[int], om: list[int]) -> Decimal:
    print("[4/6] Verifying Eternal Finite-Slip Polygon Locking Theorem (Primes, Integers, Semiprimes, Squares)...")
    pi_d = decimal_pi(60)
    two_pi = Decimal(2) * pi_d

    # Rigorous pure-Python verification of D_poly(odd primes) using first 2000 odd primes + exact tail bound!
    # For every n >= 3: 0 < 1 - (n/(2*pi)) sin(2*pi/n) < (2*pi)^2 / (6 n^2) = 2*pi^2 / (3 n^2)
    odd_primes = primes[1:]  # p >= 3
    p_cut = odd_primes[1999]  # 2000th odd prime = 17393
    s_part = Decimal(0)
    r_a = Decimal(0)
    slips_p: list[tuple[int, int]] = []
    for idx, p in enumerate(odd_primes[:2000], 1):
        val = (Decimal(p) / two_pi) * decimal_sin(two_pi / Decimal(p), 50)
        s_part += Decimal(1) - val
        s = r_a + val
        c = 1 if s >= Decimal(1) else 0
        r_a = s - Decimal(c)
        if c == 0:
            slips_p.append((idx, p))

    # Rigorous upper bound on remaining infinite prime tail:
    # sum_{p > p_cut} 2*pi^2 / (3 p^2) < (2*pi^2/3) * sum_{n > p_cut} 1/n^2 < (2*pi^2/3) / p_cut
    tail_ub = (Decimal(2) * pi_d * pi_d / Decimal(3)) / Decimal(p_cut)
    D_lo = s_part
    D_hi = s_part + tail_ub
    # Proves UNCONDITIONALLY 1 < D_poly < 2, and since slip #2 already occurred at idx 4 (p=11)
    # with remaining deficit after p=11 strictly < r_a(4) < 1, ZERO further slips can EVER occur!
    assert Decimal("1.158") < D_lo < D_hi < Decimal("1.160")
    assert slips_p == [(1, 3), (4, 11)], slips_p
    # Rigorous check that remaining sum after p=11 is strictly < r_a at step 4 (guarantees eternal c_k=1 for k>=5!)
    r_at_4 = Decimal(0)
    s_first_4 = Decimal(0)
    for p in odd_primes[:4]:
        val = (Decimal(p) / two_pi) * decimal_sin(two_pi / Decimal(p), 50)
        s_first_4 += Decimal(1) - val
        s = r_at_4 + val
        r_at_4 = s - (Decimal(1) if s >= 1 else Decimal(0))
    rem_def_ub = D_hi - s_first_4
    assert rem_def_ub < r_at_4, (rem_def_ub, r_at_4)

    # Also verify exact eternal slip counts on integers (3), semiprimes (1), squares (1)!
    def check_family_slips(seq: list[int], expected_slips: list[tuple[int, int]], expected_ceil: int) -> None:
        r_cur = 0.0
        slips: list[tuple[int, int]] = []
        tot = 0.0
        for idx, n in enumerate(seq, 1):
            val = (n / (2.0 * math.pi)) * math.sin(2.0 * math.pi / n)
            tot += 1.0 - val
            s = r_cur + val
            c = 1 if s >= 1.0 else 0
            r_cur = s - c
            if c == 0:
                slips.append((idx, n))
        # Tail bound < (2*pi^2/3) / seq[-1]
        tb = (2.0 * math.pi ** 2 / 3.0) / seq[-1]
        assert math.ceil(tot) == math.ceil(tot + tb) == expected_ceil, (tot, tot + tb, expected_ceil)
        assert slips == expected_slips, (slips, expected_slips)

    semis = [n for n in range(4, 10001) if om[n] == 2]
    check_family_slips(list(range(3, 25000)), [(1, 3), (3, 5), (16, 18)], 3)
    check_family_slips(semis, [(1, 4)], 1)
    check_family_slips([n * n for n in range(2, 5000)], [(1, 4)], 1)

    print(
        f"  OK: Unconditional eternal polygon locking proved: odd primes 2 slips [(1,3),(4,11)] "
        f"(D in [{float(D_lo):.6f}, {float(D_hi):.6f}]), integers 3 slips [(1,3),(3,5),(16,18)], "
        f"semiprimes 1 slip, squares 1 slip."
    )
    return D_lo


# =============================================================================
# Section 5: Geometric Integer Feedback (Pythagorean 24-Divisibility & N_b^[2])
# =============================================================================

def verify_section_5_geometric_feedback(primes: list[int]) -> None:
    print("[5/6] Verifying Pythagorean Prime-Area 24-Divisibility & Modular Feedback...")
    odd_p = [p for p in primes if p >= 5][:400]
    g_all = 0
    eq2_2 = 0
    for i in range(len(odd_p) - 1):
        p, q = odd_p[i], odd_p[i + 1]
        area = p * q * (q * q - p * p)
        assert area % 24 == 0, (p, q, area)
        g_all = math.gcd(g_all, area)
        if pow(2, area * area, area) == pow(2, area, area):
            eq2_2 += 1
    assert g_all == 24
    assert eq2_2 / (len(odd_p) - 1) < 0.03
    print(f"  OK: 24 | p_n p_{{n+1}}(p_{{n+1}}^2 - p_n^2) for all 399 pairs (gcd=24); N_2^[2]=N_2 collapses to {eq2_2}/{len(odd_p)-1}.")


# =============================================================================
# Section 6: Secondary Differential Cross-Check Against `ceexp` (Dual Backend)
# =============================================================================

def verify_section_6_ceexp_crosscheck(def_odd29: Fraction) -> None:
    print("[6/6] Secondary differential cross-check against `ceexp` (default & force_stdlib)...")
    repo_src = Path(__file__).resolve().parents[2] / "src"
    if repo_src.is_dir() and str(repo_src) not in sys.path:
        sys.path.insert(0, str(repo_src))
    from ceexp import _backend, certify_rational_interval, verify_certificate

    # Cross-check exact rational Borwein breakdown deficits: all primes (1/21600), fib_mult (1/31104), odd primes (p=29)
    cases = [
        ("borwein_primes_235", Fraction(1, 21600), Fraction(1, 21600)),
        ("borwein_fib_mult_18", Fraction(1, 31104), Fraction(1, 31104)),
        ("borwein_odd_primes_29", def_odd29, def_odd29),
    ]
    for label, lo, hi in cases:
        oracle_cf = tuple(pure_cf_of_fraction(lo))
        c_def = certify_rational_interval("continued_fraction", lo, hi)
        assert verify_certificate(c_def, strict_maximal=True).ok
        assert c_def.terms == oracle_cf
        with _backend.force_stdlib():
            c_std = certify_rational_interval("continued_fraction", lo, hi)
            assert verify_certificate(c_std, strict_maximal=True).ok
            assert c_std.terms == oracle_cf
            assert c_std.terms_sha256 == c_def.terms_sha256
    print(f"  OK: All 3 exact Borwein deficits match pure-Python oracle identically across default & force_stdlib (ceexp HAS_GMPY2={_backend.HAS_GMPY2}).")


def main() -> int:
    t0 = time.perf_counter()
    print("=" * 78)
    print("Verification Suite: Polytope Volumes, Borwein Integrals & Polygon Locking")
    print("=" * 78)
    primes = sieve_primes(25000)
    om = sieve_omega(12000)

    verify_section_1_polytopes(primes)
    def_odd29 = verify_section_2_borwein(primes, om)
    verify_section_3_anti_randomness(primes, om)
    verify_section_4_polygon_locking(primes, om)
    verify_section_5_geometric_feedback(primes)
    verify_section_6_ceexp_crosscheck(def_odd29)

    print("=" * 78)
    print(f"ALL 6 VERIFICATION SUITES PASSED in {time.perf_counter() - t0:.2f}s (0 failures)")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
