#!/usr/bin/env python3
"""Exact verifier for Paper 21:
Power-Tower Engel Closed Form & Liouville Transcendence (Primorials, Factorials, S_tau2),
Complete HCN Doubling Classification & Four-Mersenne-Peak Spectrum (to 2^5040 - 1),
Exact Determinant-b Mobius Law M01 vs M1, and Metallic Zero-Run Amplification.
Runs cleanly on stdlib, gmpy2, and rust backends.
"""
from __future__ import annotations

import math
import sys
import time
from fractions import Fraction

sys.set_int_max_str_digits(0)

import ceexp  # noqa: E402
from ceexp import _backend, certified_interval, certify_rational_interval, continued_fraction, engel, primes_up_to  # noqa: E402
from ceexp.generators import iter_hcns, iter_tau_r_records  # noqa: E402


def fast_power_tower_digits(terms: list[int], n_digits: int) -> str:
    """Return guaranteed matching fractional decimal digits of sum_{n in terms} n^(-n)."""
    scale = 10 ** (n_digits + 20)
    lo = 0
    hi = 0
    for n in terms:
        if n > 1 and n * math.log10(n) > n_digits + 25:
            hi += 2 * (scale // (n**n) + 1)
            break
        q = scale // (n**n)
        lo += q
        hi += q + 1
    sl = str(lo).zfill(n_digits + 20)
    sh = str(hi).zfill(n_digits + 20)
    k = 0
    while k < n_digits and sl[k] == sh[k]:
        k += 1
    return sl[:k]


def main() -> None:
    t0 = time.perf_counter()
    print(f"Paper 21 verifier | ceexp {ceexp.__version__} | backend={_backend.current_backend()}")

    # 1. Theorem 2.1 & Corollary 2.2: Exact Engel closed form & Liouville spikes for Primorials & Factorials
    primorials = [2, 6, 30, 210, 2310]
    digs_p = fast_power_tower_digits(primorials, 2500)
    eng_p = list(certified_interval(engel, digs_p, max_terms=5))
    assert eng_p[:3] == [2**2, (6**6) // (2**2), (30**30) // (6**6)]
    cf_p = list(certified_interval(continued_fraction, digs_p, max_terms=25))
    assert cf_p[5] == cf_p[18] == (5**30) * (6**18) - 1
    assert cf_p[11] == (7**210) * (30**150) - 1
    assert len(str(cf_p[11])) == 400 and str(cf_p[11]).endswith("9" * 150)
    print("  [OK] S_Primorials exact Engel closed form & 400-digit Liouville peak a_11 verified")

    facts = [2, 6, 24, 120, 720]  # fractional part of S_Factorials - 1
    digs_f = fast_power_tower_digits(facts, 2500)
    eng_f = list(certified_interval(engel, digs_f, max_terms=6))
    assert eng_f[:4] == [2**2, (6**6) // (2**2), (24**24) // (6**6), (120**120) // (24**24)]
    cf_f = list(certified_interval(continued_fraction, digs_f, max_terms=25))
    assert len(str(cf_f[11])) == 184 and str(cf_f[11]).endswith("9" * 20)
    print("  [OK] S_Factorials exact Engel closed form & 184-digit Liouville peak a_11 verified")

    # 2. Theorem 2.3: S_tau2 22,000-digit Liouville transcendence & exact Shallit palindromic folding
    tau2 = [rec.value for rec in iter_tau_r_records(2, limit=10**8) if rec.value >= 2]
    digs_t2 = fast_power_tower_digits(tau2, 22_000)
    cf_t2 = list(certified_interval(continued_fraction, digs_t2))
    assert cf_t2[3] == cf_t2[50] == cf_t2[3171] == (3**12) * (2**8) - 1 == 136_048_895
    assert cf_t2[5] == cf_t2[48] == cf_t2[3173] == 2_589_928_271_845_565_177
    assert cf_t2[27] == cf_t2[3194] == (1 << 60) - 1
    assert cf_t2[53] == cf_t2[3168] and len(str(cf_t2[53])) == 193
    assert cf_t2[1611] == (3**1260) * (420**420) - 1
    assert len(str(cf_t2[1611])) == 1703 and str(cf_t2[1611]).endswith("9" * 420)
    assert cf_t2[11089] == ((1 << 4620) // (6**420)) - 1 and len(str(cf_t2[11089])) == 1064
    print("  [OK] Theorem 2.3 S_tau2 22,000d exact Shallit palindromic peaks (1,703d & 1,064d) verified")

    # 3. Theorem 2.4: Complete HCN doubling classification & Four-Mersenne-Peak spectrum (22,000d)
    all_hcns = list(iter_hcns(limit=10**12))
    doublings = [(all_hcns[i], all_hcns[i + 1]) for i in range(len(all_hcns) - 1) if all_hcns[i + 1] >= 2 * all_hcns[i]]
    assert doublings == [(1, 2), (2, 4), (6, 12), (12, 24), (60, 120), (360, 720), (2520, 5040)]

    hcns = [h for h in all_hcns if 2 <= h <= 10_000]
    digs_h = fast_power_tower_digits(hcns, 22_000)
    cf_h = list(certified_interval(continued_fraction, digs_h))
    assert cf_h[3] == (1 << 4) - 1 == 15
    assert cf_h[25] == (1 << 24) - 1 == 16_777_215
    assert cf_h[1799] == (1 << 720) - 1 and len(str(cf_h[1799])) == 217
    assert cf_h[16361] == (1 << 5040) - 1 and len(str(cf_h[16361])) == 1518
    print("  [OK] Theorem 2.4 HCN 7 doublings & 4 exact Mersenne peaks (2^4-1, 2^24-1, 2^720-1, 2^5040-1) verified")

    # 4. Prime Sophomore sum A085724 prefix
    ps = primes_up_to(2000)
    digs_pr = fast_power_tower_digits(ps, 1000)
    assert digs_pr.startswith("2873582513062241797364180458789322069559")
    print("  [OK] S_Primes (A085724) certified prefix verified")

    # 5. Theorem 3.1: Exact determinant-10 Mobius identity across 7 sequences
    seqs = [
        ("N", list(range(1, 200))),
        ("Primes", ps[:100]),
        ("Odds", [2 * k + 1 for k in range(150)]),
        ("Evens", [2 * k for k in range(1, 150)]),
        ("Squares", [k * k for k in range(1, 150)]),
        ("4m2", [4 * k * k for k in range(1, 150)]),
        ("Landau", [4 * k * k + 1 for k in range(1, 150)]),
    ]
    for name, seq in seqs:
        x1 = seq[0]
        d1 = len(str(x1))
        s_m1 = "0".join(str(x) for x in seq)
        s_m01 = str(x1) + "00" + "0".join(str(x) for x in seq[1:])
        L = min(len(s_m1), len(s_m01))
        v_m01 = Fraction(int(s_m01[:L]), 10**L)
        v_m1 = Fraction(int(s_m1[: L - 1]), 10 ** (L - 1))
        assert 10 * v_m01 - v_m1 == Fraction(9 * x1, 10**d1), f"Mobius failed for {name}"
    print("  [OK] Theorem 3.1 exact determinant-10 Mobius identity verified across 7/7 families")

    # 6. Adversarial Theorem 3.1 check: g = 2, s = 1, b = 10 -> scaling ratio 2/5
    for A in (1_000, 10_000, 100_000):
        lo = Fraction(1, 2 + Fraction(1, A + Fraction(1, 3)))
        hi = Fraction(1, 2 + Fraction(1, A + Fraction(2, 3)))
        cert = certify_rational_interval(continued_fraction, 10 * lo - 4, 10 * hi - 4, max_terms=10)
        assert cert.terms == (0, 1, (2 * A) // 5 - 1), f"Expected 2/5-scaled quotient for A={A}, got {cert.terms}"
    print("  [OK] Adversarial Theorem 3.1 g=2 (ratio 2/5) Mobius scaling verified (A=1e3, 1e4, 1e5)")

    # 7. Lemma 4.1: Metallic zero-run amplification (sigma_3, sigma_7 & sigma_10, including g=0 tail shift)
    def metallic_digits(k: int, n_digs: int) -> str:
        scale = 10 ** (n_digs + 5)
        rt = math.isqrt((k * k + 4) * scale * scale)
        val = (rt - k * scale) // 2
        return str(val).zfill(n_digs + 5)[:n_digs]

    def pad_g(digs: str, g: int) -> str:
        return ("0" * g).join(digs)

    d10 = metallic_digits(10, 60)
    a1_10 = [certified_interval(continued_fraction, pad_g(d10, g), max_terms=5)[1] for g in (0, 1, 2, 3)]
    assert a1_10 == [10, 110, 1110, 11110], f"sigma_10 unexpected: {a1_10}"

    d7 = metallic_digits(7, 80)
    assert d7.startswith("1400549446")
    m7_2 = max(certified_interval(continued_fraction, pad_g(d7, 2), max_terms=60)[1:])
    m7_3 = max(certified_interval(continued_fraction, pad_g(d7, 3), max_terms=60)[1:])
    assert m7_2 == 319743 and m7_3 == 31997439

    d3 = metallic_digits(3, 80)
    m3_2 = max(certified_interval(continued_fraction, pad_g(d3, 2), max_terms=60)[1:])
    m3_3 = max(certified_interval(continued_fraction, pad_g(d3, 3), max_terms=60)[1:])
    assert m3_2 == 49825 and m3_3 == 4998250
    print("  [OK] Lemma 4.1 Metallic zero-run amplification (sigma_3, sigma_7, sigma_10) verified")

    print(f"ALL PAPER 21 CHECKS PASSED in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
