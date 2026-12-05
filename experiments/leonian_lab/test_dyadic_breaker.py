#!/usr/bin/env python3
"""Test dyadic-shift (2^t) and multi-step Nicolian/LTE probes on 9/9 NIST passers."""
from __future__ import annotations

import hashlib
import math
import os
from pathlib import Path
import sys
import time

_REPO_SRC = Path(__file__).resolve().parents[2] / "src"
if str(_REPO_SRC) not in sys.path:
    sys.path.insert(0, str(_REPO_SRC))

from nist_suite import run_nist_battery  # noqa: E402


def _lcg31_bit(n: int, bit_idx: int) -> list[int]:
    x = 12345
    out = []
    for _ in range(n):
        x = (1103515245 * x + 12345) % (1 << 31)
        out.append((x >> bit_idx) & 1)
    return out


def _lcg20_bit19(n: int) -> list[int]:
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


def _xorshift32_bit(n: int, bit_idx: int = 0) -> list[int]:
    x = 2463534242
    out = []
    for _ in range(n):
        x ^= (x << 13) & 0xFFFFFFFF
        x ^= x >> 17
        x ^= (x << 5) & 0xFFFFFFFF
        out.append((x >> bit_idx) & 1)
    return out


def _oos_gain(bits: list[int], k: int = 6) -> float:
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


def _dyadic_probe(bits: list[int], powers: tuple[int, ...]) -> tuple[int, float, float]:
    """Check shift-XOR (h = 2^t) for marginal bias AND out-of-sample gain."""
    best_h = 1
    best_score = -1.0
    best_bias = 0.0
    best_oos = 0.0
    for h in powers:
        if len(bits) - h < 4_000:
            continue
        diff = [bits[i] ^ bits[i + h] for i in range(len(bits) - h)]
        p1 = sum(diff) / len(diff)
        # Marginal entropy bias: 1 - H(p1)
        if 0.0 < p1 < 1.0:
            marg = 1.0 + p1 * math.log2(p1) + (1.0 - p1) * math.log2(1.0 - p1)
        else:
            marg = 1.0
        oos = _oos_gain(diff, k=6)
        score = marg + max(0.0, oos)
        if score > best_score:
            best_score = score
            best_h = h
            best_bias = marg
            best_oos = oos
    return best_h, best_bias, best_oos


def main() -> None:
    t0 = time.perf_counter()
    # Evaluate N = 60,000 bits on NIST-passing algebraic PRNGs & CSPRNG controls
    n_len = 60_000
    rand_bytes = os.urandom((n_len + 7) // 8)
    rand_bits = [(rand_bytes[i >> 3] >> (7 - (i & 7))) & 1 for i in range(n_len)]
    powers = tuple(1 << t for t in range(16))  # h = 1, 2, 4, ..., 32768

    cases = [
        ("LCG-20 (bit 19)", _lcg20_bit19(n_len)),
        ("LCG-31 (bit 16)", _lcg31_bit(n_len, 16)),
        ("LCG-31 (bit 30)", _lcg31_bit(n_len, 30)),
        ("Xorshift32 (bit 0)", _xorshift32_bit(n_len, 0)),
        ("Xorshift32 (bit 31)", _xorshift32_bit(n_len, 31)),
        ("BBS small (2003*2011)", _bbs(n_len, 2003, 2011)),
        ("BBS med (10007*10079)", _bbs(n_len, 10007, 10079)),
        ("SHA-256(n) bit 0", [hashlib.sha256(str(i).encode()).digest()[0] >> 7 for i in range(n_len)]),
        ("os.urandom control", rand_bits),
    ]

    print(f"Probe Diadico (h = 2^t, t=0..15) sobre Generadores que Pasan NIST (N={n_len:,})\n")
    print(f"{'Generador':22s} | {'NIST':>5s} | {'mejor h=2^t':>11s} | {'sesgo marg':>10s} | {'OOS k=6':>10s}")
    print("-" * 70)
    for name, bits in cases:
        nist = run_nist_battery(bits[:20_000])
        passed = sum(1 for p in nist.values() if p >= 0.01)
        bh, bias, oos = _dyadic_probe(bits, powers)
        print(f"{name:22s} | {passed:2d}/9  | {bh:11d} | {bias:10.5f} | {oos:+10.5f}")
    print(f"\nTiempo: {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
