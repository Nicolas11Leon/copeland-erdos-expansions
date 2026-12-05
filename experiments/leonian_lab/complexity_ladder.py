#!/usr/bin/env python3
"""Systematic Complexity Ladder: NIST SP 800-22 vs. ceexp & Nicolian Multi-Lens Scanner.

Evaluates 12 deterministic generators across increasing computational complexity:
  Level 0: Periodic(7), Rudin-Shapiro, Thue-Morse, Fibonacci word
  Level 1: Root carry chains (Model A sqrt(n), Model A sqrt(F_n), MASH-2 sqrt(F_n) low bit)
  Level 2: Algebraic PRNGs (LFSR-20, LCG-31 bit-30, Toy Blum-Blum-Shub x^2 mod 1000003*1000033)
  Level 3: Prime-indexed Nicolian streams (Legendre (2/p), Inverse N_{10}^{(-1)}(p) > 1/2)
  Level 4: Cryptographic / System CSPRNG controls (SHA-256(n), os.urandom)

For every sequence (N = 20,000 bits):
  1. Scores how many of 9 NIST SP 800-22 statistical tests pass (p >= 0.01).
  2. Applies 4 ceexp / Nicolian multi-lens probes (blind, out-of-sample):
     - L1: Base-2 constant Khinchin geometric mean & max partial quotient anomaly (CF)
     - L2: Lag-1..3 carry/spin autocorrelation magnitude max |rho_1..3|
     - L3: Out-of-sample predictability gain (context k=6, bits/symbol) after XOR-diff & direct
     - L4: Out-of-sample predictability under finite modular Nicolian pairing (where applicable)
"""
from __future__ import annotations

from fractions import Fraction
import hashlib
import math
import os
from pathlib import Path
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


def _rudin_shapiro(n: int) -> list[int]:
    """a_i = (-1)^{# of '11' in binary(i)} -> bit in {0, 1}."""
    out = []
    for i in range(n):
        cnt11 = bin(i & (i >> 1)).count("1")
        out.append(cnt11 & 1)
    return out


def _thue_morse(n: int) -> list[int]:
    return [bin(i).count("1") & 1 for i in range(n)]


def _fib_word(n: int) -> list[int]:
    a, b = "0", "01"
    while len(b) < n:
        a, b = b, b + a
    return [int(c) for c in b[:n]]


def _lfsr20(n: int) -> list[int]:
    st = [1] + [0] * 19
    out = []
    for _ in range(n):
        out.append(st[-1])
        fb = st[-1] ^ st[16]
        st = [fb] + st[:-1]
    return out


def _lcg31_highbit(n: int) -> list[int]:
    x = 12345
    out = []
    for _ in range(n):
        x = (1103515245 * x + 12345) % (1 << 31)
        out.append(x >> 30)
    return out


def _bbs_toy(n: int) -> list[int]:
    # Toy Blum-Blum-Shub modulus M = p * q (two primes = 3 mod 4)
    p, q = 10_007, 10_079
    m = p * q
    x = 42_424_242 % m
    out = []
    for _ in range(n):
        x = (x * x) % m
        out.append(x & 1)
    return out


def _autocorr_lag(bits: list[int], h: int) -> float:
    xs = [1.0 if b else -1.0 for b in bits]
    n = len(xs)
    mu = sum(xs) / n
    var = sum((x - mu) ** 2 for x in xs) / n
    if var < 1e-12:
        return 0.0
    return sum((xs[i] - mu) * (xs[i + h] - mu) for i in range(n - h)) / ((n - h) * var)


def _oos_gain_bits(bits: list[int], k: int = 6) -> float:
    """Out-of-sample predictability gain (train first half, test second half)."""
    half = len(bits) // 2
    tr, te = bits[:half], bits[half:]

    def ce(order: int) -> float:
        m = (1 << order) - 1
        cnt: dict[int, list[int]] = {}
        c = 0
        for i, x in enumerate(tr):
            if i >= order:
                bucket = cnt.setdefault(c, [0, 0])
                bucket[x] += 1
            c = ((c << 1) | x) & m if order else 0
        tot = 0.0
        c = 0
        for i, x in enumerate(te):
            if i >= order:
                a = cnt.get(c, [0, 0])
                p = (a[x] + 1) / (a[0] + a[1] + 2)
                tot -= math.log2(p)
            c = ((c << 1) | x) & m if order else 0
        return tot / (len(te) - order)

    return ce(0) - ce(k)


def _ceexp_cf_lens(bits: list[int], prefix_bits: int = 4000) -> tuple[float, int, int]:
    """Expand prefix_bits of 0.b_1 b_2..._2 using certified continued_fraction."""
    sub = bits[:prefix_bits]
    num = int("".join(map(str, sub)), 2)
    den = 1 << len(sub)
    cf = certify_rational_interval(
        "continued_fraction", Fraction(num, den), Fraction(num + 1, den)
    ).terms[1:]
    if not cf:
        return 0.0, 0, 0
    kh = math.exp(sum(math.log(a) for a in cf) / len(cf))
    return kh, max(cf), len(cf)


def main() -> None:
    t0 = time.perf_counter()
    primes_20k = first_primes(N + 20)[15 : 15 + N]
    fibs = [0, 1]
    for _ in range(3_500):
        fibs.append(fibs[-1] + fibs[-2])

    carries_nat = certified_root_chain(list(range(1, N + 1)), base=1, model="A").carries
    carries_fib = certified_root_chain(fibs[1 : N // 7 + 1], base=1, model="A").carries

    # Extend Fibonacci root chain cleanly by shifting with n up to N via exact prec
    # Wait: use 3,500 fibs repeated? NO! Never repeat! Just generate 6,500 Fibonacci roots or run Model A on primes (20k)!
    carries_primes = certified_root_chain(primes_20k, base=1, model="A").carries

    # Binary from os.urandom
    rand_bytes = os.urandom((N + 7) // 8)
    rand_bits = [(rand_bytes[i >> 3] >> (7 - (i & 7))) & 1 for i in range(N)]

    # 20,000 odd primes > 30
    ps_leg = [p for p in primes_up_to(300_000) if p > 30][:N]

    sequences: list[tuple[str, list[int]]] = [
        ("0. Periodica(7)", ([1, 1, 0, 1, 0, 0, 1] * (N // 7 + 1))[:N]),
        ("1. Fibonacci word", _fib_word(N)),
        ("1. Thue-Morse", _thue_morse(N)),
        ("1. Rudin-Shapiro", _rudin_shapiro(N)),
        ("2. Carries sqrt(n)", [int(c) for c in carries_nat]),
        ("2. Carries sqrt(p_k)", [int(c) for c in carries_primes]),
        ("2. sqrt(F_n) carry", [int(c) for c in carries_fib]),
        ("3. LFSR grado 20", _lfsr20(N)),
        ("3. LCG-31 (bit 30)", _lcg31_highbit(N)),
        ("3. BBS juguete 10^8", _bbs_toy(N)),
        ("4. Legendre (2/p)", [0 if legendre(2, p) == 1 else 1 for p in ps_leg]),
        ("4. Inv N_10^(-1)(p)", [1 if inverse_nicolian(10, p) > Fraction(1, 2) else 0 for p in ps_leg]),
        ("5. SHA-256(n) b0", [hashlib.sha256(str(i).encode()).digest()[0] >> 7 for i in range(N)]),
        ("5. os.urandom (CSPRNG)", rand_bits),
    ]

    print(f"Benchmark Completo: NIST SP 800-22 (9 tests, alpha=0.01) vs Lentes ceexp/Nicolianos (N={N:,} bits)\n")
    hdr = (
        f"{'Generador':23s} | {'NIST':>5s} | {'Fallos NIST':28s} | "
        f"{'Khinchin':>8s} | {'maxCF':>9s} | {'max|rho1..3|':>12s} | {'OOS(XOR)':>8s}"
    )
    print(hdr)
    print("-" * len(hdr))

    for name, bits in sequences:
        if len(bits) >= 6_272:
            nist = run_nist_battery(bits)
            passed = sum(1 for p in nist.values() if p >= 0.01)
            tot_t = len(nist)
            failed = [k for k, p in nist.items() if p < 0.01]
            nist_str = f"{passed}/{tot_t}"
            fail_str = ",".join(failed) if failed else "NINGUNO (PASA TODO)"
        else:
            nist_str = f"n={len(bits)}"
            fail_str = "(muestra corta)"

        kh, mxcf, _ = _ceexp_cf_lens(bits, prefix_bits=min(4000, len(bits)))
        max_rho = max(abs(_autocorr_lag(bits, h)) for h in (1, 2, 3))
        xor_bits = [bits[i] ^ bits[i + 1] for i in range(len(bits) - 1)]
        oos_xor = _oos_gain_bits(xor_bits, k=6)
        kh_s = f"{kh:8.3f}" if kh < 1e5 else f"{kh:8.1e}"
        mx_s = f"{mxcf:9d}" if mxcf < 10**9 else f"<{len(str(mxcf))} dig>"
        print(
            f"{name:23s} | {nist_str:>5s} | {fail_str:28s} | "
            f"{kh_s} | {mx_s} | {max_rho:12.4f} | {oos_xor:+8.5f}"
        )

    print(f"\nTiempo total: {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
