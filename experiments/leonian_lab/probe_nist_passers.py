#!/usr/bin/env python3
"""Multi-lens probe on NIST-passing generators and the complexity boundary.

Tests which sequences pass NIST SP 800-22 (9 tests) and whether ANY blind
out-of-sample ceexp / Nicolian / shift / block-base / 5-map probe detects
hidden structure without false positives on os.urandom / SHA-256.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction
import hashlib
import math
import os
from pathlib import Path
import random
import sys
import time

_REPO_SRC = Path(__file__).resolve().parents[2] / "src"
if str(_REPO_SRC) not in sys.path:
    sys.path.insert(0, str(_REPO_SRC))

from ceexp import (  # noqa: E402
    certified_root_chain,
    certify_rational_interval,
    first_primes,
    inverse_nicolian,
    legendre,
    primes_up_to,
)
from nist_suite import run_nist_battery  # noqa: E402

N = 20_000
random.seed(99)


def _rudin_shapiro(n: int) -> list[int]:
    return [bin(i & (i >> 1)).count("1") & 1 for i in range(n)]


def _lcg31_bit(n: int, bit_idx: int) -> list[int]:
    x = 12345
    out = []
    for _ in range(n):
        x = (1103515245 * x + 12345) % (1 << 31)
        out.append((x >> bit_idx) & 1)
    return out


def _lcg20_bit19(n: int) -> list[int]:
    # Smaller modulus 2^20 -> same family as LCG-31, lower algebraic scale
    x = 12345
    out = []
    for _ in range(n):
        x = (48271 * x + 12345) % (1 << 20)
        out.append((x >> 19) & 1)
    return out


def _bbs(n: int, p: int, q: int) -> list[int]:
    m = p * q
    x = 42_424_242 % m
    out = []
    for _ in range(n):
        x = (x * x) % m
        out.append(x & 1)
    return out


def _oos_markov_gain(bits: list[int], k: int = 6) -> float:
    half = len(bits) // 2
    tr, te = bits[:half], bits[half:]

    def ce(order: int) -> float:
        m = (1 << order) - 1
        cnt: dict[int, list[int]] = {}
        c = 0
        for i, x in enumerate(tr):
            if i >= order:
                cnt.setdefault(c, [0, 0])[x] += 1
            c = ((c << 1) | x) & m if order else 0
        tot = 0.0
        c = 0
        for i, x in enumerate(te):
            if i >= order:
                a = cnt.get(c, [0, 0])
                tot -= math.log2((a[x] + 1) / (a[0] + a[1] + 2))
            c = ((c << 1) | x) & m if order else 0
        return tot / (len(te) - order)

    return ce(0) - ce(k)


def _max_shift_xor_gain(bits: list[int], max_lag: int = 32) -> tuple[int, float]:
    """Check shift-XOR differences s_i ^ s_{i+h} for h = 1..max_lag."""
    best_h = 1
    best_g = -999.0
    for h in range(1, max_lag + 1):
        diff = [bits[i] ^ bits[i + h] for i in range(len(bits) - h)]
        g = _oos_markov_gain(diff, k=6)
        if g > best_g:
            best_g = g
            best_h = h
    return best_h, best_g


def _max_stride_gain(bits: list[int], strides: tuple[int, ...] = (2, 3, 4, 5, 7, 8)) -> tuple[int, float]:
    """Check decimated subsequences s_{m*i} (detects multi-rate / automatic patterns)."""
    best_m = 2
    best_g = -999.0
    for m in strides:
        sub = bits[::m]
        if len(sub) < 2_000:
            continue
        g = _oos_markov_gain(sub, k=5)
        if g > best_g:
            best_g = g
            best_m = m
    return best_m, best_g


def _five_map_profile(bits: list[int], prefix_bits: int = 3_000) -> tuple[float, float, float, float]:
    """Certify 5 ceexp maps and return (cf_khinchin, engel_growth, luroth_freq2, luroth_over_cf)."""
    sub = bits[:prefix_bits]
    num = int("".join(map(str, sub)), 2)
    den = 1 << len(sub)
    lo, hi = Fraction(num, den), Fraction(num + 1, den)
    cf = certify_rational_interval("continued_fraction", lo, hi).terms[1:]
    eng = certify_rational_interval("engel", lo, hi).terms
    lur = certify_rational_interval("luroth", lo, hi).terms
    kh = math.exp(sum(math.log(a) for a in cf) / len(cf)) if cf else 0.0
    eng_g = math.exp(math.log(eng[-1]) / len(eng)) if len(eng) >= 2 else 0.0
    lur2 = sum(1 for a in lur if a == 2) / len(lur) if lur else 0.0
    ratio = len(lur) / len(cf) if cf else 0.0
    return kh, eng_g, lur2, ratio


def _nicolian_pair_chi2(bits: list[int], primes: list[int]) -> float:
    """Measure coupling between bit stream and N_{10}^{(-1)}(p) > 1/2 (max |corr|)."""
    # Only well-defined when bits are aligned to odd primes or positional index
    n = min(len(bits), len(primes))
    if n < 5_000:
        return 0.0
    # Compute chi2 of joint 2x2 table (bit_i, bit_i(N_10^{-1}(p_i)))
    both = Counter()
    for i in range(n):
        inv_bit = 1 if inverse_nicolian(10, primes[i]) > Fraction(1, 2) else 0
        both[(bits[i], inv_bit)] += 1
    c0 = sum(both[(0, y)] for y in (0, 1))
    c1 = sum(both[(1, y)] for y in (0, 1))
    r0 = sum(both[(x, 0)] for x in (0, 1))
    r1 = sum(both[(x, 1)] for x in (0, 1))
    if min(c0, c1, r0, r1) == 0:
        return 0.0
    chi2 = 0.0
    for x, cx in ((0, c0), (1, c1)):
        for y, ry in ((0, r0), (1, r1)):
            exp = cx * ry / n
            chi2 += (both[(x, y)] - exp) ** 2 / exp
    return chi2


def main() -> None:
    t0 = time.perf_counter()
    ps_odd = [p for p in primes_up_to(300_000) if p > 30][:N]
    carries_nat = certified_root_chain(list(range(1, N + 1)), base=1, model="A").carries
    carries_primes = certified_root_chain(first_primes(N + 20)[15 : 15 + N], base=1, model="A").carries
    rand_bytes = os.urandom((N + 7) // 8)
    rand_bits = [(rand_bytes[i >> 3] >> (7 - (i & 7))) & 1 for i in range(N)]

    candidates: list[tuple[str, list[int]]] = [
        ("Rudin-Shapiro", _rudin_shapiro(N)),
        ("Carries sqrt(n)", [int(c) for c in carries_nat]),
        ("Carries sqrt(p_k)", [int(c) for c in carries_primes]),
        ("LCG-20 (bit 19)", _lcg20_bit19(N)),
        ("LCG-31 (bit 16)", _lcg31_bit(N, 16)),
        ("LCG-31 (bit 30)", _lcg31_bit(N, 30)),
        ("BBS micro (503*563)", _bbs(N, 503, 563)),
        ("BBS small (2003*2011)", _bbs(N, 2003, 2011)),
        ("BBS med (10007*10079)", _bbs(N, 10007, 10079)),
        ("Legendre (2/p)", [0 if legendre(2, p) == 1 else 1 for p in ps_odd]),
        ("Inv N_10^(-1)(p)", [1 if inverse_nicolian(10, p) > Fraction(1, 2) else 0 for p in ps_odd]),
        ("SHA-256(n) bit 0", [hashlib.sha256(str(i).encode()).digest()[0] >> 7 for i in range(N)]),
        ("os.urandom control", rand_bits),
    ]

    print(f"Frontera de Complejidad: NIST (9 tests) vs Lentes Multi-Mapa, Shift-XOR, Stride y Nicoliano (N={N:,})\n")
    hdr = (
        f"{'Generador':22s} | {'NIST':>5s} | {'5-Map (Kh, EngG, Lur2, L/CF)':29s} | "
        f"{'bestXOR(h)':>14s} | {'bestStride':>12s} | {'Nic10 chi2':>10s}"
    )
    print(hdr)
    print("-" * len(hdr))

    for name, bits in candidates:
        nist = run_nist_battery(bits)
        passed = sum(1 for p in nist.values() if p >= 0.01)
        kh, eng_g, lur2, ratio = _five_map_profile(bits)
        best_h, best_g = _max_shift_xor_gain(bits, max_lag=32)
        best_m, stride_g = _max_stride_gain(bits)
        nic_chi2 = _nicolian_pair_chi2(bits, ps_odd)
        map_str = f"{kh:4.2f}, {eng_g:4.2f}, {lur2:4.2f}, {ratio:4.2f}"
        print(
            f"{name:22s} | {passed:2d}/9  | {map_str:29s} | "
            f"{best_g:+7.4f} (h={best_h:2d}) | {stride_g:+6.4f}(m={best_m}) | {nic_chi2:10.2f}"
        )

    print(f"\nTiempo total: {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
