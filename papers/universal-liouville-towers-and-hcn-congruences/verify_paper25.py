#!/usr/bin/env python3
"""Exact deterministic verifier for Paper 25 (LP26y):
Universal Liouville Transcendence of Localized Semi-Antiprime Power-Tower Sums,
Exact q_1-Adic Mersenne Peaks, and Carmichael Modular Inverse Laws on Highly Composite Numbers.

Verifies every theorem, corollary, proposition, table entry, Shallit palindrome,
Engel chain, Oppenheim primorial identity, HCN congruence, CRT law, Fermat diagonal
trap, .ceexp v3 Merkle round-trip, and Benjamini-Hochberg FDR negative control.
Runs cleanly with bit-identical masked output on stdlib, gmpy2, and rust backends.
"""
from __future__ import annotations

import math
import sys
import time
from collections import Counter
from fractions import Fraction

sys.set_int_max_str_digits(0)

import ceexp  # noqa: E402
from ceexp import _backend, compute, oppenheim  # noqa: E402
from ceexp.generators import (  # noqa: E402
    iter_coprime_hcns,
    iter_hcns,
    iter_semiprimes,
    iter_tau_r_records,
    iter_z_inv_b_semiprimes,
)

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")

KHINCHIN_K0 = 2.68545200106530644530971483548179569382038229399446
GK_P1 = math.log2(4.0 / 3.0)


def is_prime_exact(n: int) -> bool:
    """Deterministic primality test for all n < 3.317e24."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
        if n == p:
            return True
        if n % p == 0:
            return False
    if n < 43 * 43:
        return True
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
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


def factorize(n: int, trial_cap: int | None = None) -> dict[int, int]:
    pf: dict[int, int] = {}
    x = n
    while (x & 1) == 0:
        pf[2] = pf.get(2, 0) + 1
        x >>= 1
    d = 3
    while d * d <= x:
        if x % d == 0:
            cnt = 0
            while x % d == 0:
                x //= d
                cnt += 1
            pf[d] = cnt
        d += 2
        if trial_cap is not None and d > trial_cap:
            break
    if x > 1:
        pf[x] = pf.get(x, 0) + 1
    return pf


def coprime_primes(b: int, count: int) -> list[int]:
    out: list[int] = []
    n = 2
    while len(out) < count:
        if math.gcd(n, b) == 1 and is_prime_exact(n):
            out.append(n)
        n += 1
    return out


def thm21_tau2_records(b: int, limit: int) -> list[tuple[int, int, int, int]]:
    """Return (m, t, value, tau_2) predicted by Theorem 2.1 up to limit."""
    qs = coprime_primes(b, 80)
    Q = [1]
    for q in qs:
        Q.append(Q[-1] * q)
    out: list[tuple[int, int, int, int]] = []
    m = 1
    while True:
        if m == 1:
            val = qs[0] * qs[0]
            if val > limit:
                break
            out.append((1, 1, val, 1))
        else:
            if Q[m] > limit:
                break
            t_min = 1 if Q[m - 1] < qs[m - 1] else 0
            t_max = max(t for t in range(1, m + 1) if Q[t] < qs[m])
            assert t_min <= t_max
            for t in range(t_min, t_max + 1):
                val = Q[t] * Q[m]
                if val <= limit:
                    out.append((m, t, val, m * (m - 1) // 2 + t))
        m += 1
    return out


def carmichael_lambda_from_pf(pf: dict[int, int]) -> int:
    res = 1
    for p, e in pf.items():
        lam_pe = (1 << (e - 2)) if (p == 2 and e >= 3) else (p - 1) * (p ** (e - 1))
        res = res // math.gcd(res, lam_pe) * lam_pe
    return res


def split_smooth_coprime(n: int, b: int) -> tuple[int, int]:
    """Return (s_b(n), m_b(n)) with s_b supported on rad(gcd(n,b)) and gcd(m_b,b)=1."""
    s = 1
    m = n
    g = math.gcd(m, b)
    while g > 1:
        s *= g
        m //= g
        g = math.gcd(m, b)
    return s, m


def exact_cf_interval(lo: Fraction, hi: Fraction, limit: int = 200) -> list[int]:
    out: list[int] = []
    lo_v, hi_v = lo, hi
    for _ in range(limit):
        a = lo_v.numerator // lo_v.denominator
        if a != hi_v.numerator // hi_v.denominator:
            break
        out.append(a)
        if lo_v == a or hi_v == a:
            break
        lo_v, hi_v = 1 / (hi_v - a), 1 / (lo_v - a)
    return out


def exact_engel_interval(lo: Fraction, hi: Fraction, limit: int = 12) -> list[int]:
    out: list[int] = []
    lo_v, hi_v = lo, hi
    for _ in range(limit):
        if lo_v <= 0:
            break
        a = (lo_v.denominator + lo_v.numerator - 1) // lo_v.numerator
        b = (hi_v.denominator + hi_v.numerator - 1) // hi_v.numerator
        if a != b:
            break
        out.append(a)
        lo_v, hi_v = lo_v * a - 1, hi_v * a - 1
    return out


def _betacf(a: float, b: float, x: float) -> float:
    eps = 3.0e-15
    fpmin = 1.0e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, 201):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def betainc(a: float, b: float, x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    ln_bt = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1.0 - x)
    bt = math.exp(ln_bt) if ln_bt > -745.0 else 0.0
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def binom_upper_tail(k: int, n: int, p0: float) -> float:
    if k <= 0:
        return 1.0
    if k > n:
        return 0.0
    return min(1.0, max(0.0, betainc(k, n - k + 1, p0)))


def binom_upper_tail_exact(k: int, n: int, p0: Fraction) -> Fraction:
    """Exact rational binomial upper tail P(X >= k) for X ~ Binomial(n, p0)."""
    if k <= 0:
        return Fraction(1)
    if k > n:
        return Fraction(0)
    a, d = p0.numerator, p0.denominator
    b = d - a
    dn = d**n
    cdf_num = sum(math.comb(n, j) * (a**j) * (b ** (n - j)) for j in range(k))
    return Fraction(dn - cdf_num, dn)


def binom_two_sided(k: int, n: int, p0: float) -> float:
    if k / n <= p0:
        return min(1.0, 2.0 * betainc(n - k, k + 1, 1.0 - p0))
    return min(1.0, 2.0 * betainc(k, n - k + 1, p0))


def bh_fdr(pvals: list[float], q: float = 0.01) -> tuple[list[float], list[bool]]:
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    qvals = [1.0] * m
    prev = 1.0
    for r_idx in range(m - 1, -1, -1):
        i = order[r_idx]
        adj = min(prev, pvals[i] * m / (r_idx + 1))
        qvals[i] = adj
        prev = adj
    max_k = -1
    for r_idx, i in enumerate(order):
        if pvals[i] <= q * (r_idx + 1) / m:
            max_k = r_idx
    rej = [False] * m
    for r_idx in range(max_k + 1):
        rej[order[r_idx]] = True
    return qvals, rej


def verify_section_2() -> None:
    print("[S2] Theorem 2.1: Exact tau_2^(b) classification (<= 10^8) across 10 bases")
    bases = [1, 2, 3, 5, 6, 10, 12, 15, 30, 210]
    for b in bases:
        raw = list(iter_tau_r_records(2, limit=10**8, coprime_to=b))
        got = [r.value for r in raw]
        got_t2 = [r.score for r in raw]
        pred_rows = thm21_tau2_records(b, 10**8)
        pred = [row[2] for row in pred_rows]
        pred_t2 = [row[3] for row in pred_rows]
        assert got == pred, f"tau_2^({b}) value mismatch"
        assert got_t2 == pred_t2, f"tau_2^({b}) count mismatch"
        # Block-end resynchronization lemma verification (Theorem 2.2(b))
        by_block: dict[int, list[tuple[int, int, int]]] = {}
        for m, t, val, _ in pred_rows:
            by_block.setdefault(m, []).append((t, val, m))
        # Also include full blocks up to largest complete block <= 10^8
        all_rows_1e9 = thm21_tau2_records(b, 10**9)
        max_complete_m = max(m for m, _, _, _ in pred_rows) - 1
        complete_resyncs = 0
        for m in range(1, max_complete_m + 1):
            block_vals = [val for mm, _, val, _ in all_rows_1e9 if mm == m]
            r_m = block_vals[-1]
            fm = factorize(r_m)
            earlier = [val for mm, _, val, _ in all_rows_1e9 if val < r_m]
            for r in earlier:
                fr = factorize(r)
                for p, e in fr.items():
                    assert p in fm, f"b={b}, m={m}: prime {p} | {r} missing from {r_m}"
                    assert e * r < fm[p] * r_m, f"b={b}, m={m}: resync fail at p={p}, {r} -> {r_m}"
            complete_resyncs += 1
        print(f"  b={b:3d}: {len(got):2d} recs <= 10^8, last={got[-1]:8d}, resyncs={complete_resyncs} OK")

    # Edge-case witnesses cited in Theorem 2.1 & 2.2(b)
    b5 = thm21_tau2_records(5, 100)
    assert (2, 2, 36, 3) in b5 and (3, 1, 84, 4) in b5 and 42 not in [r[2] for r in b5] and 2 * 3 < 7
    b15 = thm21_tau2_records(15, 500)
    assert (3, 0, 154, 3) in b15 and (3, 1, 308, 4) in b15 and 308 == 2 * 154
    print("  Edge witnesses: b=5 (Q_5(2)=6<7 -> 36=2^2*3^2 skips 42, t_min(3)=1 -> 84), b=15 (R_3=308=2*154) OK")

    # Direct divisor-enumeration sanity check on tau_2^(b) up to n <= 2,000 (independent of iter_tau_r_records & Thm 2.1)
    def omega_big(x: int) -> int:
        cnt = 0
        while (x & 1) == 0:
            cnt += 1
            x >>= 1
        d = 3
        while d * d <= x:
            while x % d == 0:
                cnt += 1
                x //= d
            d += 2
        if x > 1:
            cnt += 1
        return cnt

    def tau2_brute(n: int) -> int:
        cnt = 0
        root = math.isqrt(n)
        for d in range(1, root + 1):
            if n % d == 0:
                if omega_big(d) == 2:
                    cnt += 1
                other = n // d
                if other != d and omega_big(other) == 2:
                    cnt += 1
        return cnt

    tau2_table = [0] + [tau2_brute(n) for n in range(1, 2001)]
    for b in (1, 2, 3, 5, 6, 10, 15, 30):
        best = 0
        brute_recs: list[tuple[int, int]] = []
        for n in range(1, 2001):
            if math.gcd(n, b) == 1 and tau2_table[n] > best:
                best = tau2_table[n]
                brute_recs.append((n, best))
        pred_small = [(row[2], row[3]) for row in thm21_tau2_records(b, 2000)]
        assert brute_recs == pred_small, f"brute tau_2^({b}) mismatch <= 2000"
    print("  Direct divisor-sum tau_2^(b) check (<= 2,000, 8 bases) OK")

    # Remark (penultimate block records): verify v_p(h^h) <= 2h < n <= v_p(n^n) for first block with t_max(m) >= 3
    for b in (1, 2, 10):
        qs = coprime_primes(b, 80)
        Q = [1]
        for q in qs:
            Q.append(Q[-1] * q)
        m_pen = next(m for m in range(3, len(qs)) if Q[3] < qs[m])
        t_pen = max(t for t in range(1, m_pen + 1) if Q[t] < qs[m_pen])
        assert t_pen >= 3
        n_pen = Q[m_pen] * Q[t_pen - 1]
        n_next = qs[t_pen - 1] * n_pen
        assert n_next == Q[m_pen] * Q[t_pen]
        fm = factorize(n_pen)
        for m0 in range(1, m_pen + 1):
            if m0 == 1:
                ts: list[int] = [1]
            else:
                t_lo = 1 if Q[m0 - 1] < qs[m0 - 1] else 0
                t_hi = max(t for t in range(1, m0 + 1) if Q[t] < qs[m0])
                ts = list(range(t_lo, t_hi + 1))
            for t0 in ts:
                h = Q[t0] * Q[m0]
                if h >= n_pen:
                    continue
                assert 3 * h <= n_pen
                fh = factorize(h)
                for p, e in fh.items():
                    assert p in fm and e * h <= 2 * h < n_pen <= fm[p] * n_pen
    print("  Remark (penultimate block record Liouville shortcut, b in {1,2,10}) OK")

    # Exact tau_3^(b) biquadratic-free & brute-force verification
    def tau3_brute(n: int) -> int:
        cnt = 0
        for d in range(1, n + 1):
            if n % d == 0:
                pf_d = factorize(d)
                if sum(pf_d.values()) == 3:
                    cnt += 1
        return cnt

    best_t3 = -1
    brute_t3_10: list[int] = []
    for n in range(1, 2001):
        if math.gcd(n, 10) == 1:
            t3 = tau3_brute(n)
            if t3 > best_t3:
                best_t3 = t3
                if t3 >= 1:
                    brute_t3_10.append(n)
    got_t3_10_small = [r.value for r in iter_tau_r_records(3, limit=2000, coprime_to=10)]
    assert got_t3_10_small == brute_t3_10 == [27, 189, 693]
    for b in (1, 10, 30):
        qs_set = coprime_primes(b, 20)
        recs3 = [r.value for r in iter_tau_r_records(3, limit=10**7, coprime_to=b)]
        for v in recs3:
            pf = factorize(v)
            exps = [pf.get(q, 0) for q in qs_set]
            # Must be non-increasing and <= 3, supported on initial prefix of qs_set
            nz = [i for i, e in enumerate(exps) if e > 0]
            assert nz == list(range(len(nz))) and max(exps) <= 3
            assert all(exps[i] >= exps[i + 1] for i in range(len(nz) - 1))
        print(f"  tau_3^({b:2d}) <= 10^7: {len(recs3):2d} recs, first 5={recs3[:5]} OK")

    # Theorem 2.2(a): exact first divisibility-chain breaks across all 10 bases <= 10^8
    expected_breaks: dict[int, tuple[int, int, dict[int, tuple[int, int]]] | None] = {
        1: (180, 210, {2: (360, 210), 3: (360, 210)}),
        2: (225225, 255255, {3: (450450, 255255), 5: (450450, 255255)}),
        3: (700, 770, {2: (1400, 770), 5: (1400, 770)}),
        5: (252, 462, {2: (504, 462), 3: (504, 462)}),
        6: None,
        10: (20369349, 22309287, {3: (40738698, 22309287), 7: (40738698, 22309287)}),
        12: None,
        15: (28028, 34034, {2: (56056, 34034), 7: (56056, 34034)}),
        30: (539, 1001, {7: (1078, 1001)}),
        210: (1573, 2431, {11: (3146, 2431)}),
    }
    for b, expected in expected_breaks.items():
        seq = [row[2] for row in thm21_tau2_records(b, 10**8)]
        found = None
        for a, c in zip(seq, seq[1:]):
            fa, fc = factorize(a), factorize(c)
            bad = {p: (fa[p] * a, fc.get(p, 0) * c) for p in fa if fa[p] * a > fc.get(p, 0) * c}
            if bad:
                found = (a, c, bad)
                break
        assert found == expected, f"break mismatch b={b}: got {found}, expected {expected}"
    print("  Theorem 2.2(a) exact first chain breaks (all 10 bases <= 10^8) OK")

    # Theorem 2.2(c): Bertrand's Postulate construction
    for b in (1, 2, 6, 10, 30, 210):
        qs = coprime_primes(b, 200)
        Q = [1]
        for q in qs:
            Q.append(Q[-1] * q)
        # Verify first t >= 1 with Q_b(t+1) >= 2 * max(b, 2)
        t0 = next(t for t in range(1, 20) if Q[t + 1] >= 2 * max(b, 2))
        for t in (t0, t0 + 1):
            X = Q[t + 1]
            # Largest prime strictly below X
            cand = X - 1
            while not is_prime_exact(cand):
                cand -= 1
            assert cand > b and 2 * cand > X
            # Check index in qs
            if cand <= qs[-1]:
                m = qs.index(cand)  # q_{m+1} == cand (0-indexed: qs[m])
                t_max = max(j for j in range(1, m + 1) if Q[j] < cand)
                assert t_max == t
                assert Q[m] > cand  # forces t_min(m+1) = 0
                ratio = Fraction(cand, Q[t])
                assert ratio > Fraction(qs[t], 2)
    print("  Theorem 2.2(c) Bertrand-postulate ratio witnesses (6 bases) OK")

    # Exact pure-Fraction + ceexp oracles for S_{tau_2^(10)}, S_{tau_2^(6)}, S_{tau_2^(30)}
    sub10 = [9, 63, 231, 693]
    D10 = 693**693
    assert all(D10 % (x**x) == 0 for x in sub10)
    lo10 = Fraction(sum(D10 // (x**x) for x in sub10), D10)
    hi10 = lo10 + Fraction(2, 3003**3003)
    cf10 = exact_cf_interval(lo10, hi10, limit=120)
    cf10_ce = list(ceexp.certify_rational_interval("continued_fraction", lo10, hi10, max_terms=120).terms)
    assert cf10 == cf10_ce and len(cf10) == 95
    assert cf10[1] == cf10[94] == 9**9 - 1 == 387_420_488
    assert cf10[3] == cf10[92] == 7**63 * 9**45 - 1 and len(str(cf10[3])) == 97
    assert cf10[4] == cf10[91] == 9**9 == 387_420_489
    assert cf10[5] == cf10[90] == (7**105 * 11**231) // (3**21) and len(str(cf10[5])) == 320
    assert cf10[26] == cf10[69] and len(str(cf10[26])) == 94
    assert (cf10[46], cf10[48], cf10[49]) == (3, 1, 2)
    assert cf10[47] == 3**693 * 231**231 - 1 and len(str(cf10[47])) == 877
    assert sum(1 for i in range(1, 46) if cf10[i] == cf10[95 - i]) == 45
    en10 = exact_engel_interval(lo10, hi10, limit=10)
    assert en10 == [9**9, (63**63) // (9**9), (231**231) // (63**63), (693**693) // (231**231)]
    print("  S_tau2^(10): 45/45 Shallit mirrors, a_47=877d, seam (3,1,2), 4-term Engel chain OK")

    for b, r1, r2, nxt, a3_exp, a3_digs in [
        (6, 25, 175, 385, 7**175 * 25**125 - 1, 323),
        (30, 49, 539, 1001, 11**539 * 49**441 - 1, 1307),
    ]:
        lo_b = Fraction(1, r1**r1) + Fraction(1, r2**r2)
        hi_b = lo_b + Fraction(2, nxt**nxt)
        cfb = exact_cf_interval(lo_b, hi_b, limit=10)
        assert cfb == list(ceexp.certify_rational_interval("continued_fraction", lo_b, hi_b, max_terms=10).terms)
        assert cfb[1] == r1**r1 - 1 and cfb[2] == 1 and cfb[3] == a3_exp and cfb[4] == r1**r1
        assert len(str(cfb[3])) == a3_digs
        print(f"  S_tau2^({b:2d}): a_1={r1}^{r1}-1 ({len(str(cfb[1]))}d), a_3={a3_digs}d OK")

    # Exact Oppenheim/Engel primorial identities
    ps13 = list(ceexp.first_primes(13))
    primorials: list[int] = []
    acc = 1
    for p in ps13:
        acc *= p
        primorials.append(acc)
    s_ep = sum((Fraction(1, primorials[k]) for k in range(12)), Fraction(0))
    ep_lo = s_ep + Fraction(1, primorials[12])
    ep_hi = s_ep + Fraction(2, primorials[12])
    eng_ep = list(oppenheim.certify_oppenheim(ep_lo, ep_hi, scheme=oppenheim.ENGEL, max_terms=12).terms)
    assert eng_ep == ps13[:11]
    s_sp = Fraction(0)
    sup_den = 1
    for k in range(8):
        sup_den *= primorials[k]
        s_sp += Fraction(1, sup_den)
    sp_nxt = sup_den * primorials[8]
    eng_sp = list(
        oppenheim.certify_oppenheim(
            s_sp + Fraction(1, sp_nxt), s_sp + Fraction(2, sp_nxt), scheme=oppenheim.ENGEL, max_terms=8
        ).terms
    )
    assert eng_sp == primorials[:8]
    print("  Oppenheim/Engel primorial identities (11 primes & 8 primorials) OK")


def verify_section_3() -> None:
    print("[S3] Theorem 3.1: S_HCN^(b) exact q_1-adic criteria & Shallit folding")
    bases = [1, 2, 3, 5, 6, 10, 12, 15, 21, 30, 42, 210]
    exact_deficits = {
        1: 0, 2: 0, 3: 0, 5: 0, 10: 0, 15: 0, 21: 0, 42: 0,
        6: 732_687_594, 12: 732_687_594,
        30: 353_229_889,
    }
    for b in bases:
        hcns = list(iter_hcns(limit=10**5)) if b == 1 else list(iter_coprime_hcns(b, limit=10**5))
        q1, q2 = coprime_primes(b, 2)
        h3 = min(q1**3, q1 * q2)
        assert hcns[:4] == [1, q1, q1 * q1, h3], f"b={b}: {hcns[:4]}"
        A = q1**q1
        B = q1 ** (2 * q1 * q1 - q1)
        M = B // A
        sub = [h for h in hcns if h <= 600]
        nxt = next(h for h in hcns if h > 600)
        lo = sum((Fraction(1, h**h) for h in sub), Fraction(0))
        hi = lo + Fraction(2, nxt**nxt)
        cf_ce = list(ceexp.certify_rational_interval("continued_fraction", lo, hi, max_terms=6).terms)
        assert cf_ce[0] == 1 and cf_ce[1] == A - 1 and cf_ce[2] == 1
        # Exact algebraic criterion check on R = S - 1 - 1/A - 1/(AB)
        R_lo = lo - 1 - Fraction(1, A) - Fraction(1, A * B)
        R_hi = hi - 1 - Fraction(1, A) - Fraction(1, A * B)
        thresh = Fraction(1, A * B * (B - 1))
        if R_hi < thresh:
            assert cf_ce[3] == M - 1
            hit = True
        else:
            assert R_lo > thresh and cf_ce[3] < M - 1
            hit = False
        # Cross-check exact closed-form rational expression for x_3
        def eval_x3(R: Fraction) -> Fraction:
            return (M - 1 + Fraction(1, A) - (A - 1) * B * R) / (1 + A * B * R)
        x3_l = eval_x3(R_hi)
        x3_h = eval_x3(R_lo)
        assert x3_l.numerator // x3_l.denominator == x3_h.numerator // x3_h.denominator == cf_ce[3]
        deficit = (M - 1) - cf_ce[3]
        if b in exact_deficits:
            assert deficit == exact_deficits[b]
        else:
            assert b == 210 and len(str(cf_ce[3])) == 230 and len(str(M - 1)) == 230
            assert str(deficit).startswith("81351803552225003631") and str(deficit).endswith("690776184")
            assert len(str(deficit)) == 173
        tag = f"EXACT {q1}^{2*q1*(q1-1)}-1" if hit else f"SHIFTED (len={len(str(cf_ce[3]))}d, def_len={len(str(deficit))}d)"
        print(f"  b={b:3d}: q1={q1:2d}, q2={q2:2d}, h3={h3:3d} | a3: {tag}")

    # Shallit nested double palindrome on S_HCN^(10)
    h10 = [1, 3, 9, 21, 63, 189, 441, 567, 693]
    lcm10: dict[int, int] = {}
    for x in h10:
        for p, e in factorize(x).items():
            lcm10[p] = max(lcm10.get(p, 0), e * x)
    D10 = math.prod(p**e for p, e in lcm10.items())
    lo10 = Fraction(sum(D10 // (x**x) for x in h10), D10)
    hi10 = lo10 + Fraction(2, 2079**2079)
    cf10 = list(ceexp.certify_rational_interval("continued_fraction", lo10, hi10, max_terms=120).terms)
    assert cf10[3] == cf10[54] == cf10[61] == 3**12 - 1 == 531_440
    assert cf10[5] == cf10[52] == cf10[63] == cf10[110] == 38_926_021_618
    assert cf10[29] == cf10[86] == 3**63 * 21**21 - 1 and len(str(cf10[29])) == 58
    assert cf10[57] == 3**315 * 7**63 - 1 and len(str(cf10[57])) == 204
    assert (cf10[56], cf10[58], cf10[59]) == (26, 1, 25)
    assert sum(1 for k in range(2, 57) if cf10[57 - k] == cf10[58 + k]) == 55
    assert cf10[115] == (7**504) // (3**252) - 1 and len(str(cf10[115])) == 306
    print("  S_HCN^(10): 55/55 Shallit mirrors around a_57=204d, a_115=306d OK")

    # Shallit palindrome on S_HCN^(6)
    h6 = [1, 5, 25, 35, 175, 385]
    D6 = 5**385 * 7**385 * 11**385
    lo6 = Fraction(sum(D6 // (x**x) for x in h6), D6) + Fraction(1, 1225**1225)
    hi6 = lo6 + Fraction(1, 1225**1225)
    cf6 = list(ceexp.certify_rational_interval("continued_fraction", lo6, hi6, max_terms=180).terms)
    assert cf6[1] == cf6[138] == 5**5 - 1 == 3_124
    assert cf6[3] == cf6[136] == 5**40 - 732_687_595 and len(str(cf6[3])) == 28
    assert cf6[69] == 5**250 * 7**105 - 1 and len(str(cf6[69])) == 264
    assert (cf6[68], cf6[70], cf6[71]) == (5, 1, 4)
    assert sum(1 for k in range(2, 69) if cf6[69 - k] == cf6[70 + k]) == 67
    assert cf6[139] == (7**35 * 11**385) // (5**315) and len(str(cf6[139])) == 211
    print("  S_HCN^(6): 67/67 Shallit mirrors around a_69=264d, a_139=211d OK")


def verify_section_4() -> None:
    print("[S4] Theorem 4.1, Corollary 4.2 & Theorem 4.3: HCN Carmichael laws")
    cls_hcns = list(iter_hcns(limit=10**26))
    assert len(cls_hcns) == 241
    bases = (2, 3, 5, 6, 7, 10, 30)
    checked_pairs = 0
    for n in cls_hcns:
        pf = factorize(n, trial_cap=200)
        assert all(is_prime_exact(p) for p in pf)
        assert all(n % (p - 1) == 0 for p in pf)
        lam = carmichael_lambda_from_pf(pf)
        assert n % lam == 0
        if n >= 2:
            for b in bases:
                s_b, m_b = split_smooth_coprime(n, b)
                lhs = Fraction(pow(b, n, n), n)
                if m_b == 1:
                    rhs = Fraction(0)
                else:
                    assert pow(b, n, m_b) == 1
                    inv = (-pow(m_b, -1, s_b)) % s_b if s_b > 1 else 0
                    rhs = Fraction(inv, s_b) + Fraction(1, n)
                assert lhs == rhs, f"Cor 4.2 fail n={n}, b={b}"
                checked_pairs += 1
    print(f"  Classical HCNs <= 10^26: 241/241 lambda(n)|n; Cor 4.2 exact across {checked_pairs}/{checked_pairs} (n,b) pairs OK")

    # Theorem 4.3: Z[1/10]-HCN <= 10^40
    h10 = list(iter_coprime_hcns(10, limit=10**40))
    assert len(h10) == 206 and h10[0] == 1
    hits_2n1 = 0
    hits_pm1 = 0
    hits_lam = 0
    cop_ok = 0
    max_pf = 1
    for n in h10:
        pf = factorize(n, trial_cap=200)
        assert all(is_prime_exact(p) for p in pf)
        if pf:
            max_pf = max(max_pf, max(pf))
        if n > 1:
            if pow(2, n, n) == 1:
                hits_2n1 += 1
            if all(n % (p - 1) == 0 for p in pf):
                hits_pm1 += 1
            if n % carmichael_lambda_from_pf(pf) == 0:
                hits_lam += 1
        ok = True
        for p in pf:
            _, cp = split_smooth_coprime(p - 1, 10)
            if n % cp != 0:
                ok = False
        if ok:
            cop_ok += 1
    assert hits_2n1 == 0 and hits_pm1 == 0 and hits_lam == 0 and cop_ok == 206 and max_pf == 97
    print(f"  Z[1/10]-HCN <= 10^40: 0/205 (n>1) satisfy 2^n=1 or (p-1)|n or lam|n; 206/206 rad(10)-coprime part OK (max_p={max_pf})")

    # Odd-base contrast: Z[1/3]-HCN <= 10^12 (rad(3)-coprime part always holds; 3-part fails once 7 | n)
    h3 = list(iter_coprime_hcns(3, limit=10**12))
    h3_full_ok = 0
    h3_cop_ok = 0
    h3_two_ok = 0
    for n in h3:
        pf = factorize(n, trial_cap=200)
        assert all(is_prime_exact(p) for p in pf)
        if all(n % (p - 1) == 0 for p in pf):
            h3_full_ok += 1
        if all(n % split_smooth_coprime(p - 1, 3)[1] == 0 for p in pf):
            h3_cop_ok += 1
        if all(n % ((p - 1) & -(p - 1)) == 0 for p in pf if p > 2):
            h3_two_ok += 1
    assert h3_cop_ok == len(h3) and h3_two_ok == len(h3) and h3_full_ok < len(h3)
    # Explicit odd-base regression check for Theorem 4.3(b): b=3, n=140, p=7
    def tau_brute(n: int) -> int:
        return sum(1 for d in range(1, n + 1) if n % d == 0)

    tau_140 = tau_brute(140)
    max_prior_140 = max(tau_brute(u) for u in range(1, 140) if math.gcd(u, 3) == 1)
    assert math.gcd(140, 3) == 1 and tau_140 == 12 and max_prior_140 == 10 and tau_140 > max_prior_140
    assert 140 % 7 == 0 and math.gcd(6, 3) == 3 > 1 and 140 % 6 != 0
    assert split_smooth_coprime(6, 3)[1] == 2 and 140 % 2 == 0
    assert 140 % carmichael_lambda_from_pf(factorize(140)) != 0
    print(f"  Odd-base control Z[1/3]-HCN <= 10^12: {h3_cop_ok}/{len(h3)} rad(3)-coprime OK, {h3_full_ok}/{len(h3)} full (p-1)|n (b=3,n=140,p=7 regression OK)")


def verify_section_5() -> None:
    print("[S5] Propositions 5.1 & 5.2 + BH-FDR negative controls")
    # Proposition 5.1: 3,000-digit modular Cantor diagonal Delta_10^N & Delta_10^{N'}
    diag = [((pow(10, n, n) * pow(10, n - 1, n)) % n) * 10 // n for n in range(2, 3002)]
    diag_alt = [((pow(10, n, n) * pow(10, n - 2, n)) % n) * 10 // n for n in range(2, 3002)]
    anti = [(d + 1) % 10 for d in diag]
    primes_gt100 = 0
    zeros_diag = 0
    zeros_alt = 0
    for idx, n in enumerate(range(2, 3002)):
        if n > 100 and is_prime_exact(n):
            primes_gt100 += 1
            if diag[idx] == 0:
                zeros_diag += 1
            if diag_alt[idx] == 0:
                zeros_alt += 1
    assert primes_gt100 == 406 and zeros_diag == 406 and zeros_alt == 406
    cnt_d = Counter(diag)
    cnt_a = Counter(diag_alt)
    assert cnt_d[0] == 687 and cnt_a[0] == 883

    diag_s = "".join(str(d) for d in diag)
    anti_s = "".join(str(d) for d in anti)
    alt_s = "".join(str(d) for d in diag_alt)
    pi_s = compute.pi.digits(3005).split(".")[1][:3000]
    assert diag_s.startswith("030064010937460555094460478333")
    assert anti_s.startswith("141175121048571666105571589444")

    expected_certs = {
        "Delta_10^N": (
            5259,
            "0e531d67597d54599cc6328f12a191cb80a37e7b52c8fb55044dc7cd0cd017f4",
            "ab39139eb9047a595d7e26af5e2683e2b2e460c516467126a4b455671e993c2e",
            "8d699d8ed4e3abd980e32aa0ff6b1c557b522de33cbbced4bb3e37e1b97a8165",
        ),
        "Delta_10^N'": (
            5255,
            "f55b596418199d996d9783b8408c8b8e3c983e0dfbaab23f58253fb496e32535",
            "572a309067340937ef1d483da30d55f4461b1fc83c224a00917d8ce3541ad876",
            "81e7e01ab1fe7419201c4c998fe4f1bcb034bad674b7cde37ac45f10a93f2cc6",
        ),
        "Delta_10^alt": (
            5268,
            "1c9e17ddf24c4586425b55a780a6e541930074e2f2d482df48b60cd53698bd6f",
            "adb0b05f8fdde5bde071ab6d2d93d1c3222e2393f2a69af9bf3ee664cb5f1cba",
            "add2f7dce39deb45e2d9fc989336ed2ae328669370585d21f0695c4ed43258c9",
        ),
        "pi_3000": (
            5255,
            "60d9fe2d0df4769454de9eb5d1968450e692b41728cfa7a0cdba273caa3c9d2a",
            "41ac00a2e195a036bc415b92b294652ac1a29469d3049dbc6451a00e31806f70",
            "f1ba90336e8153c9a93f188284db13ba348ae6dbf8bfb4107b033666d46f85ef",
        ),
    }
    stats_rows = {}
    for name, s in [
        ("Delta_10^N", diag_s),
        ("Delta_10^N'", anti_s),
        ("Delta_10^alt", alt_s),
        ("pi_3000", pi_s),
    ]:
        cf = ceexp.certify_expansion("continued_fraction", s)
        lu = ceexp.certify_expansion("luroth", s)
        en = ceexp.certify_expansion("engel", s)
        pi = ceexp.certify_expansion("pierce", s)
        blob = ceexp.to_ceexp(cf, block_size=256)
        reader = ceexp.CeexpReader(blob)
        rt = ceexp.from_ceexp(blob, expected_merkle_root=reader.merkle_root_sha256)
        exp_bytes, exp_terms_h, exp_int_h, exp_merkle_h = expected_certs[name]
        # stdlib tag is 6 bytes, gmpy2 tag is 5 bytes; mathematical hashes are invariant across all 3 backends
        assert len(blob) in (exp_bytes, exp_bytes - 1), f"{name}: unexpected v3 size {len(blob)}"
        assert rt.terms == cf.terms
        assert cf.terms_sha256 == rt.terms_sha256 == exp_terms_h
        assert cf.interval_sha256 == rt.interval_sha256 == exp_int_h
        assert reader.merkle_root_sha256 == exp_merkle_h
        a = cf.terms[1:]
        kh = math.exp(sum(math.log(t) for t in a) / len(a))
        cnt1 = sum(1 for t in a if t == 1)
        gk1 = cnt1 / len(a)
        stats_rows[name] = (len(a), kh, gk1, max(a), len(lu.terms), len(en.terms), len(pi.terms), len(blob), reader.merkle_root_sha256[:8], cnt1)
        print(f"  {name:12s}: |CF|={len(a):4d} K={kh:.4f} GK1={gk1:.4f} max={max(a):4d} | Lu={len(lu.terms)} En={len(en.terms)} Pi={len(pi.terms)} terms={cf.terms_sha256[:8]} merkle={reader.merkle_root_sha256[:8]}")

    assert stats_rows["Delta_10^N"][:4] == (2944, stats_rows["Delta_10^N"][1], stats_rows["Delta_10^N"][2], 6316)
    assert f"{stats_rows['Delta_10^N'][1]:.4f}" == "2.6482" and f"{stats_rows['Delta_10^N'][2]:.4f}" == "0.4158"
    prime_row = stats_rows["Delta_10^N'"]  # no backslash inside an f-string: Python 3.11
    assert f"{prime_row[1]:.4f}" == "2.7086" and f"{prime_row[2]:.4f}" == "0.4036"
    assert stats_rows["Delta_10^N'"][3] == 5139
    assert stats_rows["Delta_10^N"][4:7] == (3303, 115, 108)
    print(f"  Prop 5.1 Fermat trap: {zeros_diag}/{primes_gt100} (d_{{p,p}}=0), {zeros_alt}/{primes_gt100} (d_{{p,p-1}}=0), zero_counts=({cnt_d[0]},{cnt_a[0]}) OK")

    # Proposition 5.2: Exact CRT b^p < pq law on Z[1/10]-semiprimes <= 12,000
    sp10 = list(iter_z_inv_b_semiprimes(10, limit=12000))
    assert len(sp10) == 1991 and sp10[0] == 9 and sp10[-1] == 11993
    n2_all = sum(pow(2, x, x) / x for x in sp10) / len(sp10)
    n10_all = sum(pow(10, x, x) / x for x in sp10) / len(sp10)
    assert f"{n2_all:.4f}" == "0.3346" and f"{n10_all:.4f}" == "0.4331" and f"{n10_all - n2_all:+.4f}" == "+0.0984"

    def spf_odd(n: int) -> int:
        d = 3
        while d * d <= n:
            if n % d == 0:
                return d
            d += 2
        return n

    p3 = [n for n in sp10 if spf_odd(n) == 3]
    p3_q333 = [n for n in p3 if n // 3 > 333]
    p7 = [n for n in sp10 if spf_odd(n) == 7]
    p7_1 = [n for n in p7 if (n // 7) % 6 == 1]
    p7_1_gt = [n for n in p7_1 if n // 7 > 18]
    p7_5 = [n for n in p7 if (n // 7) % 6 == 5]
    p11 = [n for n in sp10 if spf_odd(n) >= 11]

    assert len(p3) == 548 and all(pow(2, n, n) == 8 for n in p3)
    assert len(p3_q333) == 483 and all(pow(10, n, n) == 1000 for n in p3_q333)
    assert len(p7) == 264 and len(p7_1) == 129 and len(p7_5) == 135
    assert len(p7_1_gt) == 127 and all(pow(2, n, n) == 128 for n in p7_1_gt)
    assert len(p11) == 1179

    def mean_nb(xs: list[int], b: int) -> float:
        return sum(pow(b, x, x) / x for x in xs) / len(xs)

    assert f"{mean_nb(p3, 2):.4f}" == "0.0082" and f"{mean_nb(p3, 10):.4f}" == "0.2619" and f"{mean_nb(p3, 30):.4f}" == "0.4968"
    assert f"{mean_nb(p7, 2):.4f}" == "0.3088" and f"{mean_nb(p7, 10):.4f}" == "0.5063" and f"{mean_nb(p7, 30):.4f}" == "0.4931"
    assert f"{mean_nb(p7_1, 2):.4f}" == "0.0688" and f"{mean_nb(p7_5, 2):.4f}" == "0.5381"
    assert f"{mean_nb(p11, 2):.4f}" == "0.4922" and f"{mean_nb(p11, 10):.4f}" == "0.4963" and f"{mean_nb(p11, 30):.4f}" == "0.4932"
    # Contrast witness q = 23 == 5 (mod 6) for p = 7
    assert 23 % 6 == 5 and pow(2, 7 * 23, 7) == 4 and 128 % 7 == 2 and pow(2, 7 * 23, 7 * 23) == 151 != 128
    # Corollary (cross-exclusion with Paper 19 / LP26s): g_b(pq) != 0 whenever b < p < q and (p-1) | (q-1)
    excl_checked = 0
    for n in p3:
        q = n // 3
        if q > 3:  # exclude 9 = 3^2
            assert pow(2, q - 1, 3) == 1 != 2
            gb = pow(2, n, n) - pow(2, 3, 3) - pow(2, q, q)
            assert gb != 0
            excl_checked += 1
    for n in p7_1:
        q = n // 7
        if q > 7:  # exclude 49 = 7^2
            assert (q - 1) % 6 == 0
            for b in (2, 3, 4, 5, 6):
                assert pow(b, q - 1, 7) == 1 != 2
                gb = pow(b, n, n) - pow(b, 7, 7) - pow(b, q, q)
                assert gb != 0
                excl_checked += 1
    print("  Prop 5.2 CRT split: p=3 (548/548: 2^n=8, N_2=0.0082), p=7 (127/127 q=1 mod 6: 2^n=128; q=23 contrast=151), p>=11 (N_2=0.4922 vs N_10=0.4963) OK")
    print(f"  Cor (LP26s cross-exclusion): {excl_checked}/{excl_checked} (n,b) witnesses satisfy b^(q-1)=1 mod p & g_b(pq)!=0 OK")

    # Negative-control BH-FDR audit (baseline odd-composite PSP2 in [9, 30030])
    odd_comps = [n for n in range(9, 30031, 2) if not is_prime_exact(n)]
    psp2_base = sum(1 for n in odd_comps if pow(2, n, n) == 2)
    rate_base = psp2_base / len(odd_comps)
    assert psp2_base == 40 and len(odd_comps) == 11767 and f"{rate_base:.6f}" == "0.003399"

    sp_cls = list(iter_semiprimes(limit=7453))[:2000]
    assert len(sp_cls) == 2000 and sp_cls[-1] == 7453

    # Exact Model A Cantor set D_Cantor(P_k#): coprime m in (Q/2, Q) with no divisor of m*Q in (m, Q)
    def build_dcantor(ps: list[int]) -> list[int]:
        Q = math.prod(ps)
        divs = [1]
        for p in ps:
            divs += [d * p for d in divs]
        divs.sort()
        out = []
        for m in range(Q // 2 + 1, Q):
            if math.gcd(m, Q) != 1:
                continue
            pf_m = factorize(m)
            t_divs = [1]
            for p, e in pf_m.items():
                nxt = []
                pe = 1
                for _ in range(e + 1):
                    for v in t_divs:
                        if v * pe < Q:
                            nxt.append(v * pe)
                    pe *= p
                t_divs = nxt
            killed = False
            for t in t_divs:
                if t >= Q:
                    continue
                for u in divs:
                    ut = u * t
                    if ut >= Q:
                        break
                    if ut > m:
                        killed = True
                        break
                if killed:
                    break
            if not killed:
                out.append(m)
        return out

    dc5 = build_dcantor([2, 3, 5, 7, 11])
    dc5_comp = [m for m in dc5 if not is_prime_exact(m)]
    dc5_psp2 = [m for m in dc5_comp if pow(2, m, m) == 2]
    assert len(dc5) == 172 and len(dc5_comp) == 20 and dc5_psp2 == [2047]

    dc6 = build_dcantor([2, 3, 5, 7, 11, 13])
    dc6_comp = [m for m in dc6 if not is_prime_exact(m)]
    dc6_psp2 = [m for m in dc6_comp if pow(2, m, m) == 2]
    assert len(dc6) == 1729 and len(dc6_comp) == 236 and dc6_psp2 == []

    sp_cls_comp = [x for x in sp_cls if not is_prime_exact(x)]
    sp_cls_psp2 = [x for x in sp_cls_comp if pow(2, x, x) == 2]
    sp10_psp2 = [x for x in sp10 if not is_prime_exact(x) and pow(2, x, x) == 2]
    assert len(sp_cls_psp2) == 9 and len(sp10_psp2) == 12

    # Exact BH-FDR negative-control family (M = 7)
    ctrl_labels = [
        ("Semiprimes_PSP2", len(sp_cls_psp2), len(sp_cls_comp), binom_upper_tail(len(sp_cls_psp2), len(sp_cls_comp), rate_base)),
        ("Z10_Semi_PSP2", len(sp10_psp2), len(sp10), binom_upper_tail(len(sp10_psp2), len(sp10), rate_base)),
        ("DCantor_2310_PSP2", len(dc5_psp2), len(dc5_comp), binom_upper_tail(len(dc5_psp2), len(dc5_comp), rate_base)),
        ("DCantor_30030_PSP2", len(dc6_psp2), len(dc6_comp), binom_upper_tail(len(dc6_psp2), len(dc6_comp), rate_base)),
        ("Delta10N_GK1", stats_rows["Delta_10^N"][9], stats_rows["Delta_10^N"][0], binom_two_sided(stats_rows["Delta_10^N"][9], stats_rows["Delta_10^N"][0], GK_P1)),
        ("Delta10Np_GK1", stats_rows["Delta_10^N'"][9], stats_rows["Delta_10^N'"][0], binom_two_sided(stats_rows["Delta_10^N'"][9], stats_rows["Delta_10^N'"][0], GK_P1)),
        ("Delta10alt_GK1", stats_rows["Delta_10^alt"][9], stats_rows["Delta_10^alt"][0], binom_two_sided(stats_rows["Delta_10^alt"][9], stats_rows["Delta_10^alt"][0], GK_P1)),
    ]
    qvals, rejs = bh_fdr([c[3] for c in ctrl_labels], q=0.01)
    assert not any(rejs), f"Unexpected negative-control rejection: {list(zip(ctrl_labels, qvals, rejs))}"
    for (lbl, k, n, pv), qv, rj in zip(ctrl_labels, qvals, rejs):
        print(f"  BH-FDR ctrl {lbl:18s}: {k:4d}/{n:<4d} p={pv:.5f} q_BH={qv:.5f} rej={rj}")

    # Exact-rational cross-check for binomial upper tails 12/1991, 1/20, and adjusted q_BH
    p0_exact = Fraction(psp2_base, len(odd_comps))
    tail_12_1991 = binom_upper_tail_exact(len(sp10_psp2), len(sp10), p0_exact)
    tail_1_20 = binom_upper_tail_exact(len(dc5_psp2), len(dc5_comp), p0_exact)
    q_bh_1_20 = Fraction(7, 2) * tail_1_20
    assert Fraction(43274, 1_000_000) < tail_12_1991 < Fraction(43275, 1_000_000)
    assert Fraction(65835, 1_000_000) < tail_1_20 < Fraction(65836, 1_000_000)
    assert abs(float(tail_12_1991) - ctrl_labels[1][3]) < 1e-12
    assert abs(float(tail_1_20) - ctrl_labels[2][3]) < 1e-12
    assert q_bh_1_20 > Fraction(23042, 100_000)
    assert min(7 * tail_12_1991, q_bh_1_20) == q_bh_1_20
    assert abs(float(q_bh_1_20) - qvals[1]) < 1e-12 and abs(float(q_bh_1_20) - qvals[2]) < 1e-12
    print(
        f"  Exact Fraction BH-FDR check: tail(12/1991)={float(tail_12_1991):.6f}, "
        f"tail(1/20)={float(tail_1_20):.6f}, q_BH=(7/2)*tail(1/20)={float(q_bh_1_20):.6f} > 23042/100000 OK"
    )

    # AP mirage sanity check: 10001..10200,10202 (since 10201=101^2 is reducible) agrees with 10000/99999 + 10^5/99999^2 for 1,004 digits
    rat_ap = Fraction(10000, 99999) + Fraction(10**5, 99999**2)
    s_ap = "".join(str(10001 + i) for i in range(200)) + "10202"
    s_rat = str(rat_ap.numerator * 10**1050 // rat_ap.denominator).zfill(1050)
    agree = 0
    while agree < len(s_ap) and s_ap[agree] == s_rat[agree]:
        agree += 1
    assert agree == 1004
    print(f"  AP mirage sanity check (10001..10200,10202 vs 10000/99999+10^5/99999^2): {agree} digits OK")


def main() -> None:
    t0 = time.perf_counter()
    print(f"Paper 25 verifier | ceexp {ceexp.__version__} | backend={_backend.current_backend()}")
    verify_section_2()
    verify_section_3()
    verify_section_4()
    verify_section_5()
    print(f"ALL PAPER 25 CHECKS PASSED in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
