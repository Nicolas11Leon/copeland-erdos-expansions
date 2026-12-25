#!/usr/bin/env python3
"""Exact verifier for Paper 19:
Reciprocal Semiprime Zeros of g_b(pq)=0, Triple Modular Obstructions,
Mersenne-Factorization Parametrization, Landau 5q Lock, Composite Wieferich Law,
and Higher-Order Coprime Zeros.
Runs cleanly on stdlib, gmpy2, and rust backends.
"""
from __future__ import annotations

import argparse
import bisect
import math
import time
from fractions import Fraction

import ceexp
from ceexp import _backend, primes_up_to

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")


def f_b(n: int, b: int) -> int:
    return pow(b, n, n) if n > 1 else 0


def g_b_semiprime(p: int, q: int, b: int) -> int:
    return f_b(p * q, b) - f_b(p, b) - f_b(q, b) + f_b(1, b)


def g_b_general(n: int, b: int) -> int:
    """Exact Mobius convolution g_b(n) = sum_{d | n} mu(n/d) f_b(d) via prime factorization."""
    factors: list[tuple[int, int]] = []
    x = n
    d = 2
    while d * d <= x:
        if x % d == 0:
            e = 0
            while x % d == 0:
                x //= d
                e += 1
            factors.append((d, e))
        d += 1
    if x > 1:
        factors.append((x, 1))
    total = 0
    k = len(factors)
    for mask in range(1 << k):
        div = n
        bits = 0
        for i in range(k):
            if (mask >> i) & 1:
                div //= factors[i][0]
                bits += 1
        val = f_b(div, b)
        total += val if bits % 2 == 0 else -val
    return total


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def mult_order(a: int, p: int) -> int:
    o = p - 1
    x = o
    d = 2
    while d * d <= x:
        if x % d == 0:
            while x % d == 0:
                x //= d
            while o % d == 0 and pow(a, o // d, p) == 1:
                o //= d
        d += 1
    if x > 1 and pow(a, o // x, p) == 1:
        o //= x
    return o


def exhaustive_base2_sweep_reference(
    limit: int,
) -> tuple[int, int, int, int, int, list[tuple[int, int, int]]]:
    """Unpruned reference base-2 squarefree semiprime sweep (mod-8 filter only).

    Returns (odd_primes, odd_ord_primes, pre_mod8, post_mod8, discards_mod8, hits),
    with hits sorted in increasing order of n = p * q.
    """
    lim_p = math.isqrt(limit)
    ps_odd = [p for p in primes_up_to(lim_p) if p > 2]
    odd_ord: list[tuple[int, int]] = []
    for p in ps_odd:
        op = mult_order(2, p)
        if op % 2 == 1:
            assert (p & 7) in (1, 7)
            odd_ord.append((p, op))

    pre_mod8 = 0
    post_mod8 = 0
    discards_mod8 = 0
    tested = 0
    hits: list[tuple[int, int, int]] = []
    for p, op in odd_ord:
        step = 2 * op
        q0 = 2 + ((p - 2) // op + 1) * op
        if q0 % 2 == 0:
            q0 += op
        hi = limit // p
        if q0 > hi:
            continue
        assert q0 > p and q0 - step <= p and q0 % 2 == 1 and (q0 - 2) % op == 0
        cnt = (hi - q0) // step + 1
        pre_mod8 += cnt
        step4 = 4 * step
        for r in range(4):
            if r >= cnt:
                break
            q_start = q0 + r * step
            n_mod8 = (cnt - 1 - r) // 4 + 1
            if (q_start & 7) in (1, 7):
                post_mod8 += n_mod8
                for q in range(q_start, hi + 1, step4):
                    tested += 1
                    if pow(2, p - 2, q) == 1 and is_prime(q):
                        hits.append((p, q, p * q))
            else:
                discards_mod8 += n_mod8
    assert discards_mod8 == pre_mod8 - post_mod8
    assert tested == post_mod8
    hits.sort(key=lambda t: t[2])
    return len(ps_odd), len(odd_ord), pre_mod8, post_mod8, discards_mod8, hits


def exhaustive_base2_sweep(
    limit: int,
) -> tuple[int, int, int, int, int, int, int, int, list[tuple[int, int, int]]]:
    """Pruned exact base-2 squarefree semiprime sweep g_2(pq) = 0 over 2 < p < q, pq <= limit.

    Applies two provably exact prunings on top of the mod-8 progression:
      1. Exact Mersenne upper cap: 2^(p-2) === 1 (mod q) implies q <= 2^(p-2) - 1.
      2. Prime-exponent congruence: when ell := p - 2 is prime, 2^ell === 1 (mod q)
         with q > 2 forces ord_q(2) = ell, hence q === 1 (mod ell) by Fermat's
         Little Theorem (applied to each prime factor of q, and thus to q itself).

    Returns (odd_primes, odd_ord_primes, pre_mod8, post_mod8, discards_mod8,
    discards_cap, discards_prime_exp, tested, hits), with hits sorted by n = p * q.
    """
    lim_p = math.isqrt(limit)
    ps_odd = [p for p in primes_up_to(lim_p) if p > 2]
    odd_ord: list[tuple[int, int]] = []
    for p in ps_odd:
        op = mult_order(2, p)
        if op % 2 == 1:
            assert (p & 7) in (1, 7)
            odd_ord.append((p, op))

    pre_mod8 = 0
    post_mod8 = 0
    discards_mod8 = 0
    discards_cap = 0
    discards_prime_exp = 0
    tested = 0
    hits: list[tuple[int, int, int]] = []
    for p, op in odd_ord:
        step = 2 * op
        q0 = 2 + ((p - 2) // op + 1) * op
        if q0 % 2 == 0:
            q0 += op
        hi = limit // p
        if q0 > hi:
            continue
        assert q0 > p and q0 - step <= p and q0 % 2 == 1 and (q0 - 2) % op == 0
        cnt = (hi - q0) // step + 1
        pre_mod8 += cnt
        ell = p - 2
        if ell < hi.bit_length():
            cap_hi = min(hi, (1 << ell) - 1)
        else:
            cap_hi = hi
        ell_is_prime = is_prime(ell)
        step4 = 4 * step
        for r in range(4):
            if r >= cnt:
                break
            q_start = q0 + r * step
            n_mod8 = (cnt - 1 - r) // 4 + 1
            if (q_start & 7) not in (1, 7):
                discards_mod8 += n_mod8
                continue
            post_mod8 += n_mod8
            if q_start > cap_hi:
                discards_cap += n_mod8
                continue
            n_cap = (cap_hi - q_start) // step4 + 1
            discards_cap += n_mod8 - n_cap
            q_iter_start = q_start
            q_iter_step = step4
            if ell_is_prime:
                if step4 % ell != 0:
                    k0 = ((1 - q_start) * pow(step4, -1, ell)) % ell
                    if k0 >= n_cap:
                        discards_prime_exp += n_cap
                        continue
                    q_iter_start = q_start + k0 * step4
                    q_iter_step = step4 * ell
                    n_final = (n_cap - 1 - k0) // ell + 1
                    discards_prime_exp += n_cap - n_final
                elif (q_start - 1) % ell != 0:
                    discards_prime_exp += n_cap
                    continue
            for q in range(q_iter_start, cap_hi + 1, q_iter_step):
                tested += 1
                if pow(2, ell, q) == 1 and is_prime(q):
                    hits.append((p, q, p * q))
    assert discards_mod8 == pre_mod8 - post_mod8
    assert discards_cap + discards_prime_exp + tested == post_mod8
    assert discards_mod8 + discards_cap + discards_prime_exp + tested == pre_mod8
    hits.sort(key=lambda t: t[2])
    return (
        len(ps_odd),
        len(odd_ord),
        pre_mod8,
        post_mod8,
        discards_mod8,
        discards_cap,
        discards_prime_exp,
        tested,
        hits,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Exact verifier for Paper 19.")
    parser.add_argument(
        "--full-1e10",
        action="store_true",
        help="Run the complete exhaustive base-2 semiprime search up to 10^10 (p <= 10^5).",
    )
    args = parser.parse_args()

    t0 = time.perf_counter()
    print(f"Paper 19 verifier | ceexp {ceexp.__version__} | backend={_backend.current_backend()}")

    # 1. Verify all Table 1 multi-base semiprime zeros + CRT & mod-8 obstructions
    table_zeros = [
        (2, 89, 233),
        (2, 127, 1801),
        (2, 73, 48544121),
        (2, 127, 269089806001),
        (2, 367, 9361973132609),
        (4, 89, 601),
        (4, 89, 122921),
        (4, 23, 2099863),
        (5, 7, 17),
        (6, 8191, 8681),
        (7, 31, 919),
        (7, 2953, 99527),
        (9, 337, 10937),
        (9, 337, 50753),
        (10, 31, 457),
        (14, 17, 47),
        (16, 2351, 8191),
        (17, 359, 125591),
        (19, 71, 27017),
        (19, 31, 370537),
        (20, 31, 439),
    ]
    for b, p, q in table_zeros:
        assert is_prime(p) and is_prime(q) and p > b and q > b and p < q
        assert g_b_semiprime(p, q, b) == 0, f"Failed g_{b}({p}*{q}) != 0"
        assert pow(b, q - 1, p) == 2 and pow(b, p - 1, q) == 2
        assert (p % 8) in (1, 7) and (q % 8) in (1, 7)
        if b == 2:
            op = mult_order(2, p)
            assert op % 2 == 1 and (q - 2) % op == 0
            assert ((1 << (p - 2)) - 1) % q == 0
    print(f"  [OK] All {len(table_zeros)} Table 1 semiprime zeros & CRT/mod-8 theorems verified")

    # 2. Verify Theorem 3.1(2): complete p = 127 fiber factorization of 2^125 - 1
    m125_factors = [31, 601, 1801, 269089806001, 4710883168879506001]
    prod = 1
    for q in m125_factors:
        assert is_prime(q)
        prod *= q
    assert prod == (1 << 125) - 1
    sols_127 = [q for q in m125_factors if q % 7 == 2]
    assert sols_127 == [1801, 269089806001]
    print("  [OK] Complete p=127 fiber (2^125 - 1 factorization) verified: exactly {1801, 269089806001}")

    # 3. Verify Remark 2.5: base-3 small-order obstructions
    assert mult_order(3, 13) == 3 and (13 % 8) == 5
    assert mult_order(3, 11) == 5 and (11 % 8) == 3
    assert mult_order(3, 7) == 6 and pow(3, 2, 7) == 2 and math.gcd(2 + 1, 6) == 3
    assert mult_order(3, 31) == 30 and pow(3, 24, 31) == 2 and math.gcd(24 + 1, 30) == 5
    print("  [OK] Remark 2.5 base-3 obstructions (p=7, 11, 13, 31) verified")

    # 4. Verify Introduction same-domain comparison at x=10^7, Hasse rounding, and exhaustive g_2(pq)=0 <= 10^7
    assert abs(Fraction(2797, 9591) - Fraction(7, 24)) == Fraction(1, 25576) < Fraction(4, 100_000)
    assert round(2797 / 9591, 4) == 0.2916 and round(7 / 24, 4) == 0.2917
    ps_odd_third = [p for p in primes_up_to(10_000_000 // 3) if p > 2]
    total_s2 = psp_1e7 = 0
    for i, p in enumerate(ps_odd_third):
        if p * p > 10_000_000:
            break
        hi = bisect.bisect_right(ps_odd_third, 10_000_000 // p)
        total_s2 += hi - (i + 1)
        op = mult_order(2, p)
        step = op if op % 2 == 0 else 2 * op
        q = p + step
        while p * q <= 10_000_000:
            if pow(2, p - 1, q) == 1 and ps_odd_third[bisect.bisect_left(ps_odd_third, q)] == q:
                psp_1e7 += 1
            q += step
    assert total_s2 == 1_555_366 and psp_1e7 == 311
    boundary_limits = [
        49,
        70,
        203,
        217,
        218,
        1000,
        20_736,
        20_737,
        20_738,
        228_726,
        228_727,
        228_728,
        10**6,
        10**7,
    ]
    res_1e7 = None
    for top in boundary_limits:
        ref = exhaustive_base2_sweep_reference(top)
        pruned = exhaustive_base2_sweep(top)
        assert pruned[:5] + (pruned[-1],) == ref, f"Mismatch vs reference at limit={top}: {pruned} != {ref}"
        if top == 10_000_000:
            res_1e7 = pruned
    assert res_1e7 is not None
    (
        n_odd_1e7,
        n_oo_1e7,
        pre8_1e7,
        post8_1e7,
        disc8_1e7,
        disc_cap_1e7,
        disc_pe_1e7,
        tested_1e7,
        found_1e7,
    ) = res_1e7
    assert (n_odd_1e7, n_oo_1e7) == (445, 129)
    assert (pre8_1e7, post8_1e7, disc8_1e7) == (325_690, 162_844, 162_846)
    assert (disc_cap_1e7, disc_pe_1e7, tested_1e7) == (119_045, 21_334, 22_465)
    assert pre8_1e7 == post8_1e7 + disc8_1e7
    assert post8_1e7 == disc_cap_1e7 + disc_pe_1e7 + tested_1e7
    assert found_1e7 == [(89, 233, 20_737), (127, 1_801, 228_727)]
    assert [t[2] for t in found_1e7] == [20_737, 228_727]
    print(
        f"  [OK] Same-domain x=10^7 (|S_2|=1555366, P_2=311, Z_2=2; "
        f"odd_primes={n_odd_1e7}, odd_ord={n_oo_1e7}, pre_mod8={pre8_1e7}, "
        f"post_mod8={post8_1e7}, discards_mod8={disc8_1e7}, "
        f"discards_cap={disc_cap_1e7}, discards_prime_exp={disc_pe_1e7}, "
        f"tested={tested_1e7}, hits={[t[2] for t in found_1e7]}) "
        f"& {len(boundary_limits)}-limit oracle cross-check & Hasse rounding (0.2916 vs 0.2917) verified"
    )

    # 5. Verify Theorem 4.1: Landau 4m^2 + 1 5q lock & 3 multi-base impostors
    lock_cnt = 0
    for m in range(1, 5000):
        n = 4 * m * m + 1
        if n % 5 == 0:
            q = n // 5
            if q > 5 and is_prime(q):
                assert f_b(n, 2) == 32 and g_b_semiprime(5, q, 2) == 28
                lock_cnt += 1
    assert lock_cnt > 100
    for m_imp, n_imp in ((108, 46657), (780, 2433601), (4104, 67371265)):
        assert 4 * m_imp * m_imp + 1 == n_imp and not is_prime(n_imp)
        for b in (2, 3, 5, 10):
            if math.gcd(b, n_imp) == 1:
                assert pow(b, n_imp - 1, n_imp) == 1
    print(f"  [OK] Theorem 4.1 Landau 5q lock ({lock_cnt} cases) & 3 multi-base impostors verified")

    # 6. Verify cubic super-Wieferich hit (b=68, p=113)
    assert is_prime(113) and pow(68, 112, 113**3) == 1
    print("  [OK] Cubic super-Wieferich hit (b=68, p=113) verified: 68^112 === 1 (mod 113^3)")

    # 7. Theorem 5.1: Equilateral Teichmuller Twin Theorem (p=1 mod 3 <= 200)
    for p in primes_up_to(200):
        if p % 3 != 1:
            continue
        roots = [a for a in range(2, p - 1) if (a * a + a + 1) % p == 0]
        assert len(roots) == 2
        for a in roots:
            for k in range(2, 11):
                pk, pk1 = p**k, p ** (k - 1)
                assert (pow(a, pk, pk) - pow(a, pk1, pk1)) == (pow(a + 1, pk, pk) - pow(a + 1, pk1, pk1))
    for b in (2, 3, 10):
        assert pow(b, 7**5, 7**5) - pow(b, 7**4, 7**4) == 0
    for b in (4, 5, 12):
        assert pow(b, 7**3, 7**3) - pow(b, 7**2, 7**2) == 0
    print("  [OK] Theorem 5.1 Equilateral Teichmuller Twin Theorem & simultaneous zeros verified")

    # 8. Theorem 5.2: Generalized Order-Lifting Criterion ((2,3,7) & (2,5,31))
    for q, p, exp_hits in ((3, 7, [3, 7, 19, 33, 34, 42, 43]), (5, 31, [46, 54])):
        hits = []
        for k in range(2, 60):
            pk, pk1 = p**k, p ** (k - 1)
            ck = (pow(2, pk, q) - 1) % q
            ck1 = (pow(2, pk1, q) - 1) % q
            assert pow(2, q * pk, q * pk) == ck * pk + 1
            d_k1 = (pow(2, pk, pk) - pow(2, pk1, pk1)) // pk1
            g_val = (pow(2, q * pk, q * pk) - pow(2, q * pk1, q * pk1)) - (pow(2, pk, pk) - pow(2, pk1, pk1))
            assert g_val == (ck * p - ck1 - d_k1) * pk1
            if g_val == 0:
                hits.append(k)
        assert hits == exp_hits, f"Ord-lift ({q},{p}): {hits} != {exp_hits}"
    print("  [OK] Theorem 5.2 Generalized Order-Lifting Criterion verified ((3,7) & (5,31))")

    # 9. Theorem 5.3: Composite Wieferich Multiplication Law (p=1093 & p=3511) + (10M, 25M] census + 3/4-prime zeros
    for p, ms in ((1093, [3, 5, 7, 9, 13]), (3511, [3, 7, 9, 11])):
        for m in ms:
            assert pow(2, m * p * p, m * p * p) == pow(2, m * p, m * p) == (1 << m)
            assert g_b_general(m * p * p, 2) == 0

    new_25m_zeros = [
        10_061_415,  # 3^5 * 5 * 7^2 * 13^2
        10_609_215,  # 3 * 5 * 29^4
        10_751_841,  # 3^2 * 1093^2
        12_327_121,  # 3511^2
        15_438_249,  # 249^3 = 3^3 * 83^3
        15_530_437,  # 13 * 1093^2
        19_316_025,  # 4395^2 = 3^2 * 5^2 * 293^2
    ]
    for n in new_25m_zeros:
        assert n % 2 == 1 and g_b_general(n, 2) == 0, f"Failed g_2({n}) != 0"

    multi_zeros = [
        (5, [7, 13, 17]),
        (5, [2, 47, 991]),
        (5, [2, 13, 47, 233]),
        (7, [2, 3, 5]),
        (7, [2, 5, 139, 359]),
        (11, [3, 5, 127]),
        (11, [3, 7, 617]),
        (12, [5, 31, 787]),
        (12, [47, 59, 251]),
    ]
    for b, facs in multi_zeros:
        assert all(is_prime(x) for x in facs)
        n = math.prod(facs)
        assert g_b_general(n, b) == 0, f"Failed g_{b}({facs}) != 0"
    print(f"  [OK] Theorem 5.3 Composite Wieferich multiples, 7 new (10M, 25M] zeros & {len(multi_zeros)} squarefree 3/4-prime zeros verified")

    # 10. Corollary 2.3 (coprime-order obstruction & exact d^2 base-class count) + p > b domain check
    for _b, p, q in table_zeros:
        d = math.gcd(p - 1, q - 1)
        assert pow(2, (p - 1) // d, p) == 1 and pow(2, (q - 1) // d, q) == 1
        assert math.gcd(mult_order(2, p), mult_order(2, q)) == 1
    odd500 = [p for p in primes_up_to(500) if p > 2]
    n_pairs = n_mod8 = n_cop = 0
    for i, p in enumerate(odd500):
        for q in odd500[i + 1 :]:
            n_pairs += 1
            if (p % 8) in (1, 7) and (q % 8) in (1, 7):
                n_mod8 += 1
            d = math.gcd(p - 1, q - 1)
            if pow(2, (p - 1) // d, p) == 1 and pow(2, (q - 1) // d, q) == 1:
                n_cop += 1
    assert (n_pairs, n_mod8, n_cop) == (4371, 990, 555)
    odd100 = [p for p in odd500 if p < 100]
    for i, p in enumerate(odd100):
        for q in odd100[i + 1 :]:
            d = math.gcd(p - 1, q - 1)
            expected = d * d if (pow(2, (p - 1) // d, p) == 1 and pow(2, (q - 1) // d, q) == 1) else 0
            cp = sum(1 for x in range(1, p) if pow(x, q - 1, p) == 2)
            cq = sum(1 for y in range(1, q) if pow(y, p - 1, q) == 2)
            assert cp * cq == expected
    # Adversarial p < b check: g_4(9) = 0 despite 4^2 != 1 (mod 9)
    assert g_b_general(9, 4) == 0 and pow(4, 2, 9) != 1
    print("  [OK] Corollary 2.3 (coprime orders, 4371->990->555 filter, exact d^2 count) & p>b domain guard verified")

    # 11. Corollary 2.4 (cross-exclusion with LP26y: (p - 1) | (q - 1) and b < p < q => g_b(pq) != 0)
    excl_cnt = 0
    for b in range(2, 21):
        for i, p in enumerate(odd500):
            if p <= b:
                continue
            for q in odd500[i + 1 :]:
                if (q - 1) % (p - 1) == 0:
                    assert pow(b, q - 1, p) == 1
                    assert g_b_semiprime(p, q, b) != 0
                    excl_cnt += 1
    for _b, p, q in table_zeros:
        assert (q - 1) % (p - 1) != 0
    print(f"  [OK] Corollary 2.4 LP26y cross-exclusion ((p-1)|(q-1)) verified across {excl_cnt} triples (b<=20, q<=500)")

    if args.full_1e10:
        t_full = time.perf_counter()
        (
            n_odd,
            n_oo,
            pre8,
            post8,
            disc8,
            disc_cap,
            disc_pe,
            tested,
            hits_1e10,
        ) = exhaustive_base2_sweep(10_000_000_000)
        assert (n_odd, n_oo) == (9591, 2797)
        assert (pre8, post8, disc8) == (326_544_180, 163_272_121, 163_272_059)
        assert (disc_cap, disc_pe, tested) == (128_881_376, 21_432_620, 12_958_125)
        assert disc_cap + disc_pe + tested == post8
        assert disc8 + disc_cap + disc_pe + tested == pre8
        assert [t[2] for t in hits_1e10] == [20_737, 228_727, 3_543_720_833]
        assert hits_1e10 == [
            (89, 233, 20_737),
            (127, 1_801, 228_727),
            (73, 48_544_121, 3_543_720_833),
        ]
        print(
            f"  [OK] Full 10^10 exhaustive base-2 sweep "
            f"(odd_primes={n_odd}, odd_ord={n_oo}, pre_mod8={pre8}, post_mod8={post8}, "
            f"discards_mod8={disc8}, discards_cap={disc_cap}, discards_prime_exp={disc_pe}, "
            f"tested={tested}, hits={[t[2] for t in hits_1e10]}) verified "
            f"in {time.perf_counter() - t_full:.2f}s"
        )

    print(f"ALL PAPER 19 CHECKS PASSED in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
