#!/usr/bin/env python3
"""
verify_paper9.py
Self-contained verification script for Paper 9:
  "The Leonian Hierarchy: Multi-Map Number-Theoretic Diagnostics vs. NIST SP 800-22"

Uses only Python 3 standard library, `mpmath`, and the local `ceexp` package
(zero reads from `experimentos/`). Separates exact proved theorems from clearly
labeled [emp] finite-sample diagnostics across:
  1. Theorem 1: Mobius invariance of CF vs. Engel breakdown on e - 2 and pi - 3.
  2. Theorem 2: Alternating factorial alignment in Pierce for cos(1) and sin(1),
     plus the hyperbolic Wick-rotation dual in Engel for cosh(1)-1 and sinh(1)-1.
  3. 32-constant 5-map atlas at 1,600 decimal digits (including 2-step Newton
     zetazero(1)) and the geometric #Luroth/#CF ratio detector.
  4. Linear Champernowne families, formal_rational_tree classification, and
     cross-scale coupling (decimal concatenation vs. Model A carries vs.
     exact CRT mutual-information law for N_6^(-1) vs. N_9^(-1)).
  5. Leonian Complexity Hierarchy L_0--L_5 benchmark (NIST SP 800-22, 5-map
     ceexp, LZMA, autocorrelation, OOS/XOR/dyadic/stride probes, plus ChaCha20).

Run via:
    PYTHONPATH=src python3 paper9/verify_paper9.py
    PYTHONPATH=src python3 paper9/verify_paper9.py --full-42
"""
from __future__ import annotations

import argparse
import cmath
import hashlib
import lzma
import math
import os
import random
import struct
import sys
import time
from collections import Counter
from concurrent.futures import Future, ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

import mpmath as mp

_REPO_SRC = Path(__file__).resolve().parent.parent / "src"
if str(_REPO_SRC) not in sys.path:
    sys.path.insert(0, str(_REPO_SRC))

from ceexp import (  # noqa: E402
    certified_root_chain,
    certify_rational_interval,
    champernowne_digits,
    concatenation_digits,
    copeland_erdos_digits,
    first_primes,
    formal_rational_tree,
    int_from_base_digits,
    inverse_nicolian,
    legendre,
    legendre_bitstream,
    primes_up_to,
    verify_certificate,
)


# ---------------------------------------------------------------------------
# Precision helpers
# ---------------------------------------------------------------------------


def mpf_to_unit_interval(val: mp.mpf, dec_digits: int = 1600) -> tuple[Fraction, Fraction]:
    """Bracket fractional part {val} in (0, 1) as an exact rational interval."""
    frac = val - mp.floor(val)
    if frac <= 0:
        frac = mp.mpf(1) + frac
    scale = mp.mpf(10) ** dec_digits
    lo_int = int(mp.floor(frac * scale))
    den = 10 ** dec_digits
    lo = Fraction(max(1, lo_int), den)
    hi = Fraction(min(den - 1, lo_int + 1), den)
    if lo > hi:
        lo = hi
    return lo, hi


def _fast_gamma1_1650_str() -> str:
    """Compute Im(zetazero(1)) to ~1,650 digits via 2-step Newton on Hardy Z."""
    mp.mp.dps = 430
    z0 = mp.im(mp.zetazero(1))

    def _hardy_z_prime(t: mp.mpf) -> mp.mpf:
        th = mp.siegeltheta(t)
        zp = mp.zeta(mp.mpf("0.5") + 1j * t, derivative=1)
        return mp.re(1j * mp.exp(1j * th) * zp)

    def _hardy_z(t: mp.mpf) -> mp.mpf:
        th = mp.siegeltheta(t)
        zv = mp.zeta(mp.mpf("0.5") + 1j * t)
        return mp.re(mp.exp(1j * th) * zv)

    zp0 = _hardy_z_prime(z0)
    mp.mp.dps = 860
    z1 = z0 - _hardy_z(z0) / zp0
    zp1 = _hardy_z_prime(z1)
    mp.mp.dps = 1650
    z2 = z1 - _hardy_z(z1) / zp1
    return mp.nstr(z2, 1650)


def _mp_bits(val: mp.mpf, n_bits: int) -> list[int]:
    """Extract first n_bits after the binary point of {val}."""
    frac = val - mp.floor(val)
    scaled = int(mp.floor(mp.ldexp(frac, n_bits)))
    return [(scaled >> (n_bits - 1 - i)) & 1 for i in range(n_bits)]


def _khinchin_levy(cf_terms: tuple[int, ...]) -> tuple[float | None, float | None, int]:
    body = cf_terms[1:] if len(cf_terms) > 1 and cf_terms[0] == 0 else cf_terms
    if not body:
        return None, None, 0
    log_sum = sum(math.log(a) for a in body if a > 0)
    mean_log = log_sum / len(body)
    kh = math.exp(mean_log) if mean_log < 50 else float("inf")
    q0, q1 = 1, body[0]
    for a in body[1:]:
        q0, q1 = q1, a * q1 + q0
    levy = math.log(q1) / len(body)
    return (round(kh, 4) if math.isfinite(kh) else None), round(levy, 4), max(body)


def _safe_log_growth(terms: tuple[int, ...]) -> float | None:
    if len(terms) < 3 or terms[-1] <= 1:
        return None
    return round(math.log(terms[-1]) / len(terms), 4)


# ---------------------------------------------------------------------------
# Fast exact NIST SP 800-22 + OOS probes (bit-for-bit equivalent to nist_suite)
# ---------------------------------------------------------------------------


def _igamc(a: float, x: float) -> float:
    if x < 0.0 or a <= 0.0:
        raise ValueError("Invalid arguments to _igamc")
    if x == 0.0:
        return 1.0
    if x < a + 1.0:
        ap = a
        delta = 1.0 / a
        total = delta
        for _ in range(300):
            ap += 1.0
            delta *= x / ap
            total += delta
            if abs(delta) < abs(total) * 1e-15:
                break
        p_val = total * math.exp(-x + a * math.log(x) - math.lgamma(a))
        return max(0.0, min(1.0, 1.0 - p_val))
    tiny = 1e-30
    b = x + 1.0 - a
    c = 1.0 / tiny
    d = 1.0 / b if abs(b) > tiny else 1.0 / tiny
    h = d
    for i in range(1, 300):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-15:
            break
    q_val = h * math.exp(-x + a * math.log(x) - math.lgamma(a))
    return max(0.0, min(1.0, q_val))


_FFT_TWIDDLE_CACHE: dict[int, list[list[complex]]] = {}


def _get_twiddles(n: int) -> list[list[complex]]:
    if n in _FFT_TWIDDLE_CACHE:
        return _FFT_TWIDDLE_CACHE[n]
    stages: list[list[complex]] = []
    length = 2
    while length <= n:
        half = length >> 1
        stages.append([cmath.exp(-2j * math.pi * k / length) for k in range(half)])
        length <<= 1
    _FFT_TWIDDLE_CACHE[n] = stages
    return stages


def _fft_radix2_iter(xs: list[complex]) -> list[complex]:
    n = len(xs)
    a = list(xs)
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i < j:
            a[i], a[j] = a[j], a[i]
    stages = _get_twiddles(n)
    length = 2
    for tw in stages:
        half = length >> 1
        for i in range(0, n, length):
            for k in range(half):
                u = a[i + k]
                v = a[i + k + half] * tw[k]
                a[i + k] = u + v
                a[i + k + half] = u - v
        length <<= 1
    return a


def _bm_gf2_fast(s: list[int]) -> int:
    n = len(s)
    c = 1
    b = 1
    ell = 0
    m = -1
    s_rev = 0
    mask_all = (1 << n) - 1
    for i in range(n):
        s_rev = ((s_rev << 1) | s[i]) & mask_all
        d = ((c & s_rev) & ((1 << (ell + 1)) - 1)).bit_count() & 1
        if d:
            t = c
            c ^= (b << (i - m)) & mask_all
            if 2 * ell <= i:
                ell = i + 1 - ell
                m = i
                b = t
    return ell


def run_nist_battery_fast(bits: list[int]) -> tuple[dict[str, float], float]:
    """Run all 9 NIST SP 800-22 tests; also return mean Berlekamp-Massey complexity."""
    n = len(bits)
    ones = sum(bits)
    s_mono = 2 * ones - n
    p_mono = math.erfc(abs(s_mono) / math.sqrt(2.0 * n))

    m_blk = 128
    nb = n // m_blk
    chi2_bf = 0.0
    for i in range(nb):
        pi = sum(bits[i * m_blk : (i + 1) * m_blk]) / m_blk
        chi2_bf += (pi - 0.5) ** 2
    p_bf = _igamc(nb / 2.0, 2.0 * m_blk * chi2_bf)

    pi_all = ones / n
    if abs(pi_all - 0.5) >= 2.0 / math.sqrt(n):
        p_runs = 0.0
    else:
        v_obs = 1 + sum(1 for i in range(n - 1) if bits[i] != bits[i + 1])
        num = abs(v_obs - 2.0 * n * pi_all * (1.0 - pi_all))
        den = 2.0 * math.sqrt(2.0 * n) * pi_all * (1.0 - pi_all)
        p_runs = math.erfc(num / den)

    probs_lr = (0.1174035788, 0.242955959, 0.249363483, 0.17517706, 0.102701071, 0.112398847)
    cnt_lr = [0] * 6
    for i in range(nb):
        cur = 0
        best = 0
        for b in bits[i * m_blk : (i + 1) * m_blk]:
            if b:
                cur += 1
                if cur > best:
                    best = cur
            else:
                cur = 0
        idx = 0 if best <= 4 else (5 if best >= 9 else best - 4)
        cnt_lr[idx] += 1
    chi2_lr = sum((cnt_lr[j] - nb * probs_lr[j]) ** 2 / (nb * probs_lr[j]) for j in range(6))
    p_lr = _igamc(2.5, chi2_lr / 2.0)

    p2 = 1 << (n.bit_length() - 1)
    sig = [1.0 + 0j if b else -1.0 + 0j for b in bits[:p2]]
    spec = _fft_radix2_iter(sig)
    t_thresh = math.sqrt(math.log(1.0 / 0.05) * p2)
    n0 = 0.95 * p2 / 2.0
    n1 = sum(1 for k in range(1, p2 // 2) if abs(spec[k]) < t_thresh)
    d_dft = (n1 - n0) / math.sqrt(p2 * 0.95 * 0.05 / 4.0)
    p_dft = math.erfc(abs(d_dft) / math.sqrt(2.0))

    def _counts_circular(m: int) -> list[int]:
        aug = bits + bits[: m - 1]
        arr = [0] * (1 << m)
        mask = (1 << m) - 1
        cur = 0
        for i in range(m - 1):
            cur = ((cur << 1) | aug[i]) & mask
        for i in range(m - 1, len(aug)):
            cur = ((cur << 1) | aug[i]) & mask
            arr[cur] += 1
        return arr

    c1 = _counts_circular(1)
    c2 = _counts_circular(2)
    c3 = _counts_circular(3)
    psi1 = sum(v * v for v in c1) * 2.0 / n - n
    psi2 = sum(v * v for v in c2) * 4.0 / n - n
    p_serial = _igamc(1.0, max(0.0, psi2 - psi1) / 2.0)
    phi2 = sum((v / n) * math.log(v / n) for v in c2 if v > 0)
    phi3 = sum((v / n) * math.log(v / n) for v in c3 if v > 0)
    apen = phi2 - phi3
    p_apen = _igamc(2.0, max(0.0, 2.0 * n * (math.log(2.0) - apen)) / 2.0)

    s = 0
    z = 0
    for b in bits:
        s += 1 if b else -1
        if abs(s) > z:
            z = abs(s)
    if z == 0:
        p_cusum = 1.0
    else:
        sqrt_n = math.sqrt(n)
        sum1 = 0.0
        for k in range(int(math.floor((-n / z + 1) / 4)), int(math.floor((n / z - 1) / 4)) + 1):
            a = 0.5 * math.erfc(-((4 * k + 1) * z / sqrt_n) / math.sqrt(2.0))
            b = 0.5 * math.erfc(-((4 * k - 1) * z / sqrt_n) / math.sqrt(2.0))
            sum1 += a - b
        sum2 = 0.0
        for k in range(int(math.floor((-n / z - 3) / 4)), int(math.floor((n / z - 1) / 4)) + 1):
            a = 0.5 * math.erfc(-((4 * k + 3) * z / sqrt_n) / math.sqrt(2.0))
            b = 0.5 * math.erfc(-((4 * k + 1) * z / sqrt_n) / math.sqrt(2.0))
            sum2 += a - b
        p_cusum = max(0.0, min(1.0, 1.0 - sum1 + sum2))

    m_lc = 500
    n_lc = n // m_lc
    mu_lc = m_lc / 2.0 + (9.0 + (-1.0) ** (m_lc + 1)) / 36.0 - (m_lc / 3.0 + 2.0 / 9.0) / (2.0 ** m_lc)
    probs_lc = (0.010417, 0.03125, 0.125, 0.5, 0.25, 0.0625, 0.020833)
    cnt_lc = [0] * 7
    ells = []
    for i in range(n_lc):
        ell = _bm_gf2_fast(bits[i * m_lc : (i + 1) * m_lc])
        ells.append(ell)
        ti = (ell - mu_lc) + 2.0 / 9.0
        if ti <= -2.5:
            cnt_lc[0] += 1
        elif ti <= -1.5:
            cnt_lc[1] += 1
        elif ti <= -0.5:
            cnt_lc[2] += 1
        elif ti <= 0.5:
            cnt_lc[3] += 1
        elif ti <= 1.5:
            cnt_lc[4] += 1
        elif ti <= 2.5:
            cnt_lc[5] += 1
        else:
            cnt_lc[6] += 1
    chi2_lc = sum((cnt_lc[j] - n_lc * probs_lc[j]) ** 2 / (n_lc * probs_lc[j]) for j in range(7))
    p_lc = _igamc(3.0, chi2_lc / 2.0)

    res = {
        "monobit": p_mono,
        "block_freq": p_bf,
        "runs": p_runs,
        "longest_run": p_lr,
        "dft_spectral": p_dft,
        "serial_m2": p_serial,
        "approx_entropy": p_apen,
        "cumsum": p_cusum,
        "linear_comp": p_lc,
    }
    return res, sum(ells) / len(ells)


def _oos_gain_fast(bits: list[int], k: int = 6) -> float:
    half = len(bits) // 2
    tr, te = bits[:half], bits[half:]
    n0 = len(tr) - sum(tr)
    n1 = len(tr) - n0
    t1_0 = sum(te)
    t0_0 = len(te) - t1_0
    den0 = len(tr) + 2
    ce0 = -(t0_0 * math.log2((n0 + 1) / den0) + t1_0 * math.log2((n1 + 1) / den0)) / len(te)

    m = (1 << k) - 1
    sz = 1 << (k + 1)
    cnt_tr = [0] * sz
    cnt_te = [0] * sz
    c = 0
    for i in range(k):
        c = ((c << 1) | tr[i]) & m
    for i in range(k, len(tr)):
        x = tr[i]
        cnt_tr[(c << 1) | x] += 1
        c = ((c << 1) | x) & m
    c = 0
    for i in range(k):
        c = ((c << 1) | te[i]) & m
    for i in range(k, len(te)):
        x = te[i]
        cnt_te[(c << 1) | x] += 1
        c = ((c << 1) | x) & m
    tot = 0.0
    for ctx in range(1 << k):
        a0 = cnt_tr[ctx << 1]
        a1 = cnt_tr[(ctx << 1) | 1]
        t0 = cnt_te[ctx << 1]
        t1 = cnt_te[(ctx << 1) | 1]
        den = a0 + a1 + 2
        if t0:
            tot -= t0 * math.log2((a0 + 1) / den)
        if t1:
            tot -= t1 * math.log2((a1 + 1) / den)
    cek = tot / (len(te) - k)
    return ce0 - cek


def _max_rho(bits: list[int], max_lag: int = 6) -> float:
    xs = [1.0 if b else -1.0 for b in bits]
    n = len(xs)
    mu = sum(xs) / n
    var = sum((x - mu) ** 2 for x in xs) / n
    if var < 1e-12:
        return 0.0
    return max(
        abs(sum((xs[i] - mu) * (xs[i + h] - mu) for i in range(n - h)) / ((n - h) * var))
        for h in range(1, max_lag + 1)
    )


def _lzma_ratio(bits: list[int]) -> float:
    n_bytes = len(bits) // 8
    buf = bytearray(n_bytes)
    for idx in range(n_bytes):
        j = idx << 3
        buf[idx] = (
            (bits[j] << 7)
            | (bits[j + 1] << 6)
            | (bits[j + 2] << 5)
            | (bits[j + 3] << 4)
            | (bits[j + 4] << 3)
            | (bits[j + 5] << 2)
            | (bits[j + 6] << 1)
            | bits[j + 7]
        )
    return len(lzma.compress(bytes(buf), preset=6)) / n_bytes


# ---------------------------------------------------------------------------
# Sequence generators (matching exp02 + RFC 8439 ChaCha20)
# ---------------------------------------------------------------------------


def _rudin_shapiro(n: int) -> list[int]:
    return [bin(i & (i >> 1)).count("1") & 1 for i in range(n)]


def _thue_morse(n: int) -> list[int]:
    return [bin(i).count("1") & 1 for i in range(n)]


def _fib_word(n: int) -> list[int]:
    a, b = "0", "01"
    while len(b) < n:
        a, b = b, b + a
    return [int(c) for c in b[:n]]


def _paperfolding(n: int) -> list[int]:
    return [((k // (k & -k)) >> 1) & 1 for k in range(1, n + 1)]


def _baum_sweet(n: int) -> list[int]:
    out = [1]
    for i in range(1, n):
        s = bin(i)[2:]
        out.append(0 if any(len(blk) % 2 == 1 for blk in s.split("1") if blk) else 1)
    return out


def _kolakoski(n: int) -> list[int]:
    seq = [1, 2, 2]
    idx = 2
    while len(seq) < n:
        val = 1 if idx % 2 == 0 else 2
        seq.extend([val] * seq[idx])
        idx += 1
    return [x - 1 for x in seq[:n]]


def _liouville_lambda_bits(limit: int) -> list[int]:
    omega = [0] * (limit + 1)
    for p in primes_up_to(limit):
        pk = p
        while pk <= limit:
            for j in range(pk, limit + 1, pk):
                omega[j] += 1
            pk *= p
    return [omega[i] & 1 for i in range(1, limit + 1)]


def _mobius_squarefree_bits(n_need: int) -> list[int]:
    limit = int(n_need * 1.75) + 500
    mu = [1] * (limit + 1)
    is_prime = [True] * (limit + 1)
    for p in range(2, limit + 1):
        if is_prime[p]:
            for j in range(p, limit + 1, p):
                is_prime[j] = False
                mu[j] *= -1
            p2 = p * p
            for j in range(p2, limit + 1, p2):
                mu[j] = 0
    return [1 if mu[i] == 1 else 0 for i in range(2, limit + 1) if mu[i] != 0][:n_need]


def _mash2_parity(seq: list[int], prec: int = 128) -> list[int]:
    shift = 1 << prec
    r1 = r2 = prev_c2 = 0
    out = []
    for x in seq:
        fl = math.isqrt(x)
        u = 0 if fl * fl == x else math.isqrt(x << (2 * prec)) - (fl << prec)
        s1 = r1 + u
        c1 = 1 if s1 >= shift else 0
        r1 = s1 - (shift if c1 else 0)
        s2 = r2 + r1
        c2 = 1 if s2 >= shift else 0
        r2 = s2 - (shift if c2 else 0)
        out.append((c1 + c2 - prev_c2) & 1)
        prev_c2 = c2
    return out


def _cbrt_model_a_carries(n_len: int, prec: int = 128) -> list[int]:
    shift = 1 << prec
    scale_3 = 1 << (3 * prec)
    r = 0
    cs = []
    for x in range(1, n_len + 1):
        target = x * scale_3
        lo = 0
        hi = int(round(x ** (1.0 / 3.0)) + 2) << prec
        while lo < hi:
            mid = (lo + hi + 1) >> 1
            if mid * mid * mid <= target:
                lo = mid
            else:
                hi = mid - 1
        fl = int(round(x ** (1.0 / 3.0)))
        while (fl + 1) ** 3 <= x:
            fl += 1
        while fl ** 3 > x:
            fl -= 1
        u = lo - (fl << prec)
        s = r + u
        c = 1 if s >= shift else 0
        r = s - (shift if c else 0)
        cs.append(c)
    return cs


def _gaussian_nicolian_bits(primes: list[int], re_b: int = 2, im_b: int = 1) -> list[int]:
    out = []
    for p in primes:
        ra, rb = 1, 0
        ba, bb = re_b % p, im_b % p
        e = p
        while e > 0:
            if e & 1:
                ra, rb = (ra * ba - rb * bb) % p, (ra * bb + rb * ba) % p
            ba, bb = (ba * ba - bb * bb) % p, (2 * ba * bb) % p
            e >>= 1
        norm_mod = (ra * ra + rb * rb) % p
        out.append(1 if 2 * norm_mod > p else 0)
    return out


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


def _xorshift32(n: int) -> list[int]:
    x = 2463534242
    out = []
    for _ in range(n):
        x ^= (x << 13) & 0xFFFFFFFF
        x ^= x >> 17
        x ^= (x << 5) & 0xFFFFFFFF
        out.append((x >> 31) & 1)
    return out


def _bbs(n: int, p: int, q: int) -> list[int]:
    m = p * q
    x = 42_424_242 % m
    out = []
    for _ in range(n):
        x = (x * x) % m
        out.append(x & 1)
    return out


def _lfsr20(n: int) -> list[int]:
    st = [1] + [0] * 19
    out = []
    for _ in range(n):
        out.append(st[-1])
        fb = st[-1] ^ st[16]
        st = [fb] + st[:-1]
    return out


def _chacha20_bits(n_bits: int) -> list[int]:
    """Deterministic RFC 8439 ChaCha20 (20 rounds, zero key/nonce, counter=0..)."""
    def rotl32(v: int, c: int) -> int:
        return ((v << c) | (v >> (32 - c))) & 0xFFFFFFFF

    def qr(s: list[int], a: int, b: int, c: int, d: int) -> None:
        s[a] = (s[a] + s[b]) & 0xFFFFFFFF; s[d] = rotl32(s[d] ^ s[a], 16)
        s[c] = (s[c] + s[d]) & 0xFFFFFFFF; s[b] = rotl32(s[b] ^ s[c], 12)
        s[a] = (s[a] + s[b]) & 0xFFFFFFFF; s[d] = rotl32(s[d] ^ s[a], 8)
        s[c] = (s[c] + s[d]) & 0xFFFFFFFF; s[b] = rotl32(s[b] ^ s[c], 7)

    n_bytes = (n_bits + 7) // 8
    raw = bytearray()
    ctr = 0
    const = (0x61707865, 0x3320646E, 0x79622D32, 0x6B206574)
    while len(raw) < n_bytes:
        init = list(const) + [0] * 8 + [ctr, 0, 0, 0]
        w = init[:]
        for _ in range(10):
            qr(w, 0, 4, 8, 12); qr(w, 1, 5, 9, 13); qr(w, 2, 6, 10, 14); qr(w, 3, 7, 11, 15)
            qr(w, 0, 5, 10, 15); qr(w, 1, 6, 11, 12); qr(w, 2, 7, 8, 13); qr(w, 3, 4, 9, 14)
        out_words = [(w[i] + init[i]) & 0xFFFFFFFF for i in range(16)]
        raw.extend(struct.pack("<16I", *out_words))
        ctr += 1
    return [(raw[i >> 3] >> (7 - (i & 7))) & 1 for i in range(n_bits)]


def _eval_sequence_worker(task: tuple[str, str, list[int], tuple | None]) -> tuple[str, dict[str, object]]:
    """Worker evaluating NIST, ceexp 5-map, LZMA, autocorr, and OOS probes on one bitstream."""
    name, level, bits, exp_tuple = task
    n_len = len(bits)
    nist_p, mean_lc = run_nist_battery_fast(bits)
    nist_pass = sum(1 for p in nist_p.values() if p >= 0.01)

    sub = bits[:2500]
    num = int("".join(map(str, sub)), 2)
    den = 1 << len(sub)
    cf = certify_rational_interval("continued_fraction", Fraction(num, den), Fraction(num + 1, den)).terms[1:]
    lur = certify_rational_interval("luroth", Fraction(num, den), Fraction(num + 1, den)).terms
    kh = math.exp(sum(math.log(a) for a in cf) / len(cf)) if cf else 0.0
    l_cf = round(len(lur) / len(cf), 3) if cf else 0.0

    lz = round(_lzma_ratio(bits), 4)
    max_rho = round(_max_rho(bits, 6), 4)
    oos_d = round(_oos_gain_fast(bits, 6), 5)
    powers = tuple(1 << t for t in range(14))
    strides = (2, 3, 4, 5, 7, 8)
    best_xor = round(max(_oos_gain_fast([a ^ b for a, b in zip(bits, bits[h:])], 6) for h in range(1, 9)), 5)
    best_dyad = round(max(_oos_gain_fast([a ^ b for a, b in zip(bits, bits[h:])], 6) for h in powers if n_len - h >= 4000), 5)
    best_str = round(max(_oos_gain_fast(bits[::m], 5) for m in strides), 5)

    if exp_tuple is not None:
        exp_nist, exp_lz, exp_oos = exp_tuple
        assert nist_pass == exp_nist, (name, nist_pass, exp_nist)
        assert lz == exp_lz, (name, lz, exp_lz)
        assert abs(oos_d - exp_oos) < 1e-5, (name, oos_d, exp_oos)

    return name, {
        "level": level,
        "nist": nist_pass,
        "kh": round(kh, 4) if kh < 1e6 else None,
        "l_cf": l_cf,
        "rho": max_rho,
        "lz": lz,
        "oos_d": oos_d,
        "xor": best_xor,
        "dyad": best_dyad,
        "stride": best_str,
        "mean_lc": round(mean_lc, 2),
    }


def _gen_model_b_worker(args: tuple[list[int], int]) -> list[int]:
    seq, base = args
    return [int(c) & 1 for c in certified_root_chain(seq, base=base, model="B").carries]


# ---------------------------------------------------------------------------
# Verification modules
# ---------------------------------------------------------------------------


def verify_theorems_1_and_2() -> None:
    print("[1/4] Verifying Theorem 1 (CF Mobius invariance vs. Engel breakdown) and Theorem 2 (Pierce/Engel Wick alignment)...")
    mp.mp.dps = 1800
    dec_prec = 1600

    e_m2 = mpf_to_unit_interval(mp.e - 2, dec_prec)
    comp_e = mpf_to_unit_interval(1 - (mp.e - 2), dec_prec)
    gauss_e = mpf_to_unit_interval(1 / (mp.e - 2), dec_prec)

    cf_e = certify_rational_interval("continued_fraction", *e_m2, max_terms=2000)
    cf_comp_e = certify_rational_interval("continued_fraction", *comp_e, max_terms=2000)
    cf_gauss_e = certify_rational_interval("continued_fraction", *gauss_e, max_terms=2000)
    for c in (cf_e, cf_comp_e, cf_gauss_e):
        assert verify_certificate(c, strict_maximal=True).ok

    assert len(cf_e.terms) == 903
    assert len(cf_comp_e.terms) == 902
    assert len(cf_gauss_e.terms) == 902

    expected_cf_e = [0]
    k = 1
    while len(expected_cf_e) < 903:
        expected_cf_e.extend([1, 2 * k, 1])
        k += 1
    expected_cf_e = expected_cf_e[:903]
    assert list(cf_e.terms) == expected_cf_e
    assert max(cf_e.terms) == 602
    assert list(cf_comp_e.terms) == [0, 3] + expected_cf_e[3:]
    assert list(cf_gauss_e.terms) == [0] + expected_cf_e[2:]

    kh_e, lv_e, _ = _khinchin_levy(cf_e.terms)
    kh_ce, lv_ce, _ = _khinchin_levy(cf_comp_e.terms)
    kh_ge, lv_ge, _ = _khinchin_levy(cf_gauss_e.terms)
    assert kh_e == 6.0877 and kh_ce == 6.1026 and kh_ge == 6.0999
    assert lv_e == 2.0403 and lv_ce == 2.0426 and lv_ge == 2.0422

    eng_e = certify_rational_interval("engel", *e_m2, max_terms=2000)
    eng_ce = certify_rational_interval("engel", *comp_e, max_terms=2000)
    eng_ge = certify_rational_interval("engel", *gauss_e, max_terms=2000)
    for c in (eng_e, eng_ce, eng_ge):
        assert verify_certificate(c, strict_maximal=True).ok
    assert len(eng_e.terms) == 665
    assert list(eng_e.terms) == list(range(2, 667))
    assert _safe_log_growth(eng_e.terms) == 0.0098
    assert len(eng_ce.terms) == 78 and list(eng_ce.terms[:6]) == [4, 8, 67, 266, 9757, 47749]
    assert _safe_log_growth(eng_ce.terms) == 1.1343
    assert len(eng_ge.terms) == 81 and list(eng_ge.terms[:6]) == [3, 6, 17, 61, 71, 1408]
    assert _safe_log_growth(eng_ge.terms) == 1.0597

    pi_m3 = mpf_to_unit_interval(mp.pi - 3, dec_prec)
    comp_pi = mpf_to_unit_interval(1 - (mp.pi - 3), dec_prec)
    gauss_pi = mpf_to_unit_interval(1 / (mp.pi - 3), dec_prec)
    cf_pi = certify_rational_interval("continued_fraction", *pi_m3, max_terms=2000)
    cf_cpi = certify_rational_interval("continued_fraction", *comp_pi, max_terms=2000)
    cf_gpi = certify_rational_interval("continued_fraction", *gauss_pi, max_terms=2000)
    assert len(cf_pi.terms) == 1553 and len(cf_cpi.terms) == 1554 and len(cf_gpi.terms) == 1554
    assert list(cf_cpi.terms) == [0, 1, cf_pi.terms[1] - 1] + list(cf_pi.terms[2:])
    assert list(cf_gpi.terms[: len(cf_pi.terms) - 1]) == [0] + list(cf_pi.terms[2:])

    cos1_iv = mpf_to_unit_interval(mp.cos(1), dec_prec)
    sin1_iv = mpf_to_unit_interval(mp.sin(1), dec_prec)
    pie_cos = certify_rational_interval("pierce", *cos1_iv, max_terms=2000)
    pie_sin = certify_rational_interval("pierce", *sin1_iv, max_terms=2000)
    assert verify_certificate(pie_cos, strict_maximal=True).ok
    assert verify_certificate(pie_sin, strict_maximal=True).ok

    assert len(pie_cos.terms) == 333
    assert len(pie_sin.terms) == 333
    assert list(pie_cos.terms) == [1] + [(2 * k - 3) * (2 * k - 2) for k in range(2, 334)]
    assert list(pie_sin.terms) == [1] + [(2 * k - 2) * (2 * k - 1) for k in range(2, 334)]
    assert _safe_log_growth(pie_cos.terms) == 0.039
    assert _safe_log_growth(pie_sin.terms) == 0.039

    cosh_iv = mpf_to_unit_interval(mp.cosh(1) - 1, dec_prec)
    sinh_iv = mpf_to_unit_interval(mp.sinh(1) - 1, dec_prec)
    eng_cosh = certify_rational_interval("engel", *cosh_iv, max_terms=2000)
    eng_sinh = certify_rational_interval("engel", *sinh_iv, max_terms=2000)
    pie_cosh = certify_rational_interval("pierce", *cosh_iv, max_terms=2000)
    pie_sinh = certify_rational_interval("pierce", *sinh_iv, max_terms=2000)
    assert len(eng_cosh.terms) == 332 and list(eng_cosh.terms) == [(2 * k - 1) * (2 * k) for k in range(1, 333)]
    assert len(eng_sinh.terms) == 332 and list(eng_sinh.terms) == [(2 * k) * (2 * k + 1) for k in range(1, 333)]
    assert len(pie_cosh.terms) == 82 and len(pie_sinh.terms) == 79

    print("  -> Theorem 1 & 2 exact checks PASSED (665/78/81 Engel, 903/902 CF, 333 Pierce, 332 Wick-Engel).")


def verify_32_constants_atlas(gamma1_str: str | None = None) -> None:
    print("[2/4] Verifying 32-constant 5-map atlas at 1,600 decimal digits...")
    s_lam = sum(math.log(m * (m - 1)) / (m * (m - 1)) for m in range(2, 100_000))
    lambda_l = s_lam + (2 * math.log(100_000) + 2) / 100_000
    lambda_cf = math.pi ** 2 / (12 * math.log(2))
    rho_gen = 2 * lambda_cf / lambda_l
    assert abs(rho_gen - 1.159734) < 1e-5

    if gamma1_str is None:
        gamma1_str = _fast_gamma1_1650_str()
    mp.mp.dps = 1800
    gamma1 = mp.mpf(gamma1_str)
    dec_prec = 1600

    pi = mp.pi
    e = mp.e
    phi = (1 + mp.sqrt(5)) / 2
    s2 = mp.sqrt(2)
    s3 = mp.sqrt(3)
    gamma_em = mp.euler
    ln2 = mp.log(2)
    z2 = mp.zeta(2)
    z3 = mp.apery
    cat_g = mp.catalan
    i_to_i = mp.re(mp.power(mp.j, mp.j))
    e_minus_pi = mp.exp(-pi)
    cos1 = mp.cos(1)
    sin1 = mp.sin(1)
    arg_3_4i = mp.atan2(4, 3) / (2 * pi)
    liouv_mp = sum(mp.mpf(10) ** (-math.factorial(k)) for k in range(1, 8))

    ce10_s = copeland_erdos_digits(dec_prec)
    ce10_iv = (Fraction(int(ce10_s), 10 ** dec_prec), Fraction(int(ce10_s) + 1, 10 ** dec_prec))
    c10_digs = champernowne_digits(dec_prec, base=10)
    c10_num = int_from_base_digits(c10_digs, 10)
    c10_iv = (Fraction(c10_num, 10 ** dec_prec), Fraction(c10_num + 1, 10 ** dec_prec))
    c2_digs = champernowne_digits(5200, base=2)
    c2_num = int_from_base_digits(c2_digs, 2)
    c2_iv = (Fraction(c2_num, 1 << 5200), Fraction(c2_num + 1, 1 << 5200))
    l2_num, l2_bits = legendre_bitstream(2, 2000)
    l2_iv = (Fraction(l2_num, 1 << l2_bits), Fraction(l2_num + 1, 1 << l2_bits))

    targets = [
        ("pi - 3", mpf_to_unit_interval(pi - 3, dec_prec)),
        ("e - 2", mpf_to_unit_interval(e - 2, dec_prec)),
        ("phi - 1 (aureo)", mpf_to_unit_interval(phi - 1, dec_prec)),
        ("phi^-2 = (3-sqrt(5))/2", mpf_to_unit_interval(1 / (phi ** 2), dec_prec)),
        ("sqrt(2) - 1", mpf_to_unit_interval(s2 - 1, dec_prec)),
        ("sqrt(3) - 1", mpf_to_unit_interval(s3 - 1, dec_prec)),
        ("gamma (Euler-Mascheroni)", mpf_to_unit_interval(gamma_em, dec_prec)),
        ("ln(2)", mpf_to_unit_interval(ln2, dec_prec)),
        ("zeta(2) - 1 (pi^2/6 - 1)", mpf_to_unit_interval(z2 - 1, dec_prec)),
        ("zeta(3) - 1 (Apery)", mpf_to_unit_interval(z3 - 1, dec_prec)),
        ("Catalan G", mpf_to_unit_interval(cat_g, dec_prec)),
        ("Liouville sum 10^{-k!}", mpf_to_unit_interval(liouv_mp, dec_prec)),
        ("i^i = e^{-pi/2}", mpf_to_unit_interval(i_to_i, dec_prec)),
        ("e^{-pi} = (-1)^i", mpf_to_unit_interval(e_minus_pi, dec_prec)),
        ("cos(1) = Re(e^i)", mpf_to_unit_interval(cos1, dec_prec)),
        ("sin(1) = Im(e^i)", mpf_to_unit_interval(sin1, dec_prec)),
        ("{Im(zetazero_1)}", mpf_to_unit_interval(gamma1, dec_prec)),
        ("arg(3+4i)/(2*pi)", mpf_to_unit_interval(arg_3_4i, dec_prec)),
        ("Champernowne C_10", c10_iv),
        ("Champernowne C_2", c2_iv),
        ("Copeland-Erdos CE_10", ce10_iv),
        ("Half-Nicolian L_2 (2000p)", l2_iv),
        ("1 - (pi - 3)", mpf_to_unit_interval(1 - (pi - 3), dec_prec)),
        ("1 - (e - 2)", mpf_to_unit_interval(1 - (e - 2), dec_prec)),
        ("{1 / (pi - 3)}", mpf_to_unit_interval(1 / (pi - 3), dec_prec)),
        ("{1 / (e - 2)}", mpf_to_unit_interval(1 / (e - 2), dec_prec)),
        ("{pi + e}", mpf_to_unit_interval(pi + e, dec_prec)),
        ("{pi - e}", mpf_to_unit_interval(pi - e, dec_prec)),
        ("{pi * phi}", mpf_to_unit_interval(pi * phi, dec_prec)),
        ("{e / pi}", mpf_to_unit_interval(e / pi, dec_prec)),
        ("sqrt(pi - 3)", mpf_to_unit_interval(mp.sqrt(pi - 3), dec_prec)),
        ("{i^i + phi}", mpf_to_unit_interval(i_to_i + phi, dec_prec)),
    ]
    assert len(targets) == 32

    algos = (
        ("continued_fraction", 2000),
        ("engel", 2000),
        ("pierce", 2000),
        ("luroth", 2000),
        ("greedy_egyptian", 24),
    )
    summary: dict[str, dict[str, object]] = {}
    for name, (lo, hi) in targets:
        maps = {}
        for algo, cap in algos:
            cert = certify_rational_interval(algo, lo, hi, max_terms=cap)
            assert verify_certificate(cert, strict_maximal=True).ok
            maps[algo] = cert
        cf_len = len(maps["continued_fraction"].terms)
        lur_len = len(maps["luroth"].terms)
        l_cf = round(lur_len / cf_len, 4)
        kh, lv, mx = _khinchin_levy(maps["continued_fraction"].terms)
        summary[name] = {
            "cf_len": cf_len,
            "eng_len": len(maps["engel"].terms),
            "pie_len": len(maps["pierce"].terms),
            "lur_len": lur_len,
            "gre_len": len(maps["greedy_egyptian"].terms),
            "l_cf": l_cf,
            "kh": kh,
            "lv": lv,
            "max_cf_dig": len(str(mx)),
            "cf_sha": maps["continued_fraction"].terms_sha256[:12],
            "lur_terms": maps["luroth"].terms,
            "pie_terms": maps["pierce"].terms,
        }

    assert summary["{Im(zetazero_1)}"]["cf_sha"] == "b30c9980a687"
    assert summary["{Im(zetazero_1)}"]["cf_len"] == 1540 and summary["{Im(zetazero_1)}"]["pie_len"] == 87
    assert summary["phi - 1 (aureo)"]["l_cf"] == 0.0155 and summary["phi - 1 (aureo)"]["lur_len"] == 31
    assert summary["phi - 1 (aureo)"]["lur_terms"][:12] == (2, 5, 2, 3, 2, 4, 2, 2, 162, 2, 2, 51842)
    assert summary["sqrt(3) - 1"]["l_cf"] == 0.015 and summary["sqrt(3) - 1"]["lur_len"] == 30
    assert summary["sqrt(3) - 1"]["lur_terms"][:11] == (2, 3, 2, 2, 8, 2, 2, 98, 2, 2, 18818)
    assert summary["Champernowne C_10"]["l_cf"] == 45.1538 and summary["Champernowne C_10"]["cf_len"] == 39
    assert summary["Liouville sum 10^{-k!}"]["l_cf"] == 28.1111 and summary["Liouville sum 10^{-k!}"]["cf_len"] == 63
    assert summary["Liouville sum 10^{-k!}"]["max_cf_dig"] == 480
    generic_names = [
        "pi - 3", "gamma (Euler-Mascheroni)", "ln(2)", "zeta(2) - 1 (pi^2/6 - 1)",
        "zeta(3) - 1 (Apery)", "Catalan G", "i^i = e^{-pi/2}", "e^{-pi} = (-1)^i",
        "{Im(zetazero_1)}", "arg(3+4i)/(2*pi)", "Copeland-Erdos CE_10",
        "1 - (pi - 3)", "{1 / (pi - 3)}", "{pi + e}", "{pi - e}", "{pi * phi}",
        "{e / pi}", "sqrt(pi - 3)", "{i^i + phi}",
    ]
    for gname in generic_names:
        row = summary[gname]
        assert 1515 <= row["cf_len"] <= 1598, (gname, row)
        assert 69 <= row["pie_len"] <= 96, (gname, row)
        assert 74 <= row["eng_len"] <= 96, (gname, row)
        assert 1.1216 <= row["l_cf"] <= 1.2144, (gname, row)
        assert 2.57 <= row["kh"] <= 2.77, (gname, row)

    print("  -> All 32 constants x 5 maps certified & verified (160 strict-maximal SHA-256 certificates).")


def verify_linear_families_and_cross_scale() -> None:
    print("[3/4] Verifying linear Champernowne families, Laurent tree, and cross-scale coupling...")
    n_digs = 1600

    def concat_iv(seq_gen, digits_count: int = n_digs) -> tuple[Fraction, Fraction]:
        chunks = []
        tot = 0
        for val in seq_gen:
            s = str(val)
            chunks.append(s)
            tot += len(s)
            if tot >= digits_count:
                break
        digs = "".join(chunks)[:digits_count]
        den = 10 ** digits_count
        num = int(digs)
        return Fraction(num, den), Fraction(num + 1, den)

    iv_1n = concat_iv(range(1, 5000))
    iv_2n = concat_iv(2 * n for n in range(1, 5000))
    iv_odd = concat_iv(2 * n - 1 for n in range(1, 5000))
    iv_3n = concat_iv(3 * n for n in range(1, 5000))
    iv_5n = concat_iv(5 * n for n in range(1, 5000))
    iv_sum_eo = (iv_2n[0] + iv_odd[0], iv_2n[1] + iv_odd[1])
    iv_diff_eo = (iv_2n[0] - iv_odd[1], iv_2n[1] - iv_odd[0])
    iv_2x1_m_2 = (2 * iv_1n[0] - iv_2n[1], 2 * iv_1n[1] - iv_2n[0])
    pts_r1 = [iv_2n[i] / iv_1n[j] for i in (0, 1) for j in (0, 1)]
    r1_lo, r1_hi = min(pts_r1), max(pts_r1)
    fl1 = math.floor(r1_lo)
    assert fl1 == math.floor(r1_hi)
    iv_ratio_e1 = (r1_lo - fl1, r1_hi - fl1)
    pts_r2 = [iv_odd[i] / iv_1n[j] for i in (0, 1) for j in (0, 1)]
    r2_lo, r2_hi = min(pts_r2), max(pts_r2)
    fl2 = math.floor(r2_lo)
    assert fl2 == math.floor(r2_hi)
    iv_ratio_o1 = (r2_lo - fl2, r2_hi - fl2)
    pts_p = [iv_1n[i] * iv_2n[j] for i in (0, 1) for j in (0, 1)]
    iv_prod = (min(pts_p), max(pts_p))

    expected_exp04 = {
        "C_10": (iv_1n, 39, 166, 147, 20, 1761),
        "C_even": (iv_2n, 32, 81, 100, 26, 2000),
        "C_odd": (iv_odd, 46, 80, 102, 19, 1826),
        "C_3n": (iv_3n, 30, 54, 117, 22, 1877),
        "C_5n": (iv_5n, 97, 498, 108, 13, 2000),
        "C_even + C_odd": (iv_sum_eo, 46, 83, 98, 11, 2000),
        "C_even - C_odd": (iv_diff_eo, 30, 82, 116, 27, 1869),
        "2*C_10 - C_even": (iv_2x1_m_2, 135, 74, 35, 44, 1861),
        "{C_even / C_10}": (iv_ratio_e1, 158, 72, 101, 79, 1850),
        "{C_odd / C_10}": (iv_ratio_o1, 144, 73, 85, 84, 1814),
        "C_10 * C_even": (iv_prod, 340, 59, 82, 82, 1747),
    }
    for name, (iv, cf_l, max_d, eng_l, pie_l, lur_l) in expected_exp04.items():
        cf_c = certify_rational_interval("continued_fraction", *iv, max_terms=2000)
        en_c = certify_rational_interval("engel", *iv, max_terms=2000)
        pi_c = certify_rational_interval("pierce", *iv, max_terms=2000)
        lu_c = certify_rational_interval("luroth", *iv, max_terms=2000)
        for c in (cf_c, en_c, pi_c, lu_c):
            assert verify_certificate(c, strict_maximal=True).ok
        _, _, mx = _khinchin_levy(cf_c.terms)
        assert (len(cf_c.terms), len(str(mx)), len(en_c.terms), len(pi_c.terms), len(lu_c.terms)) == (
            cf_l, max_d, eng_l, pie_l, lur_l
        ), (name, len(cf_c.terms), len(str(mx)), len(en_c.terms), len(pi_c.terms), len(lu_c.terms))

    for num_poly, pb_exp, pd_exp, lb_exp in (
        ([0, 1], 1, (1, 2), 1),
        ([0, 2], 2, (1, 2), 2),
        ([0, 1, 1], 2, (1, 2, 2), 1),
        ([0, 3], 5, (1, 1, 2, 2), 3),
    ):
        pb = formal_rational_tree(num_poly, [1, -2, 1], "pierce", 6)
        lb = formal_rational_tree(num_poly, [1, -2, 1], "luroth", 4)
        assert len(pb) == pb_exp and pb[0].degrees == pd_exp and any(b.terminated for b in pb)
        assert len(lb) == lb_exp and lb[0].degrees == (1, 0, 0, 0)

    def corr_and_mi(xs, ys) -> tuple[float, float]:
        n = min(len(xs), len(ys))
        x, y = xs[:n], ys[:n]
        mx, my = sum(x) / n, sum(y) / n
        vx = sum((a - mx) ** 2 for a in x) / n
        vy = sum((b - my) ** 2 for b in y) / n
        cov = sum((a - mx) * (b - my) for a, b in zip(x, y)) / n
        r = cov / math.sqrt(vx * vy) if vx > 0 and vy > 0 else 0.0
        cx, cy, cxy = Counter(x), Counter(y), Counter(zip(x, y))
        mi = sum((cnt / n) * math.log2((cnt / n) / ((cx[a] / n) * (cy[b] / n))) for (a, b), cnt in cxy.items())
        return round(r, 5), round(mi, 5)

    ps_5k = first_primes(5002)
    fibs, lucas = [0, 1], [2, 1]
    for _ in range(1200):
        fibs.append(fibs[-1] + fibs[-2])
        lucas.append(lucas[-1] + lucas[-2])

    for sx, sy, exp_x_cf, exp_diff_cf in (
        ([2 * k for k in range(1, 2000)], [2 * k - 1 for k in range(1, 2000)], (31, 1385.697, 81), (28, 3237.162, 82)),
        ([3 * k + 1 for k in range(1, 2000)], [3 * k + 2 for k in range(1, 2000)], (20, 2520.906, 54), (6, 3965695017992.353, 59)),
        ([(k + 1) ** 2 for k in range(1, 2000)], [k * k for k in range(1, 2000)], (296, 13.642, 179), (291, 14.536, 179)),
        ([k * k for k in range(1, 2000)], [k * k + 1 for k in range(1, 2000)], (287, 15.309, 178), (302, 13.062, 174)),
        (fibs[1:800], lucas[1:800], (1190, 2.624, 5), (1156, 2.714, 3)),
        (fibs[3:800], fibs[1:800], (1194, 2.599, 4), (1160, 2.704, 4)),
        (ps_5k[1:2000:2], ps_5k[0:2000:2], (1199, 2.584, 3), (1182, 2.607, 4)),
        (ps_5k[1:2000], ps_5k[:1999], (1171, 2.678, 4), (1219, 2.497, 5)),
    ):
        lx, hx = concat_iv(sx, 1200)
        ly, hy = concat_iv(sy, 1200)
        dlo, dhi = (lx - hy, hx - ly) if lx >= hy else (ly - hx, hy - lx)
        cf_x = certify_rational_interval("continued_fraction", lx, hx, max_terms=2000).terms
        body_x = cf_x[1:] if len(cf_x) > 1 and cf_x[0] == 0 else cf_x
        kh_x = math.exp(sum(math.log(a) for a in body_x) / len(body_x))
        mx_x = max(body_x)
        cf_d = certify_rational_interval("continued_fraction", dlo, dhi, max_terms=2000).terms
        body_d = cf_d[1:] if len(cf_d) > 1 and cf_d[0] == 0 else cf_d
        kh_d = math.exp(sum(math.log(a) for a in body_d) / len(body_d))
        mx_d = max(body_d)
        assert (len(cf_x), round(kh_x, 3), len(str(mx_x))) == exp_x_cf
        assert (len(cf_d), round(kh_d, 3), len(str(mx_d))) == exp_diff_cf

    c_2n = certified_root_chain([2 * k for k in range(1, 5001)], base=1, model="A").carries
    c_2nm1 = certified_root_chain([2 * k - 1 for k in range(1, 5001)], base=1, model="A").carries
    r_lin, mi_lin = corr_and_mi(c_2n, c_2nm1)
    r_lin_l1, _ = corr_and_mi(c_2n[1:], c_2nm1[:-1])
    assert r_lin == 0.33197 and r_lin_l1 == 0.26982 and mi_lin == 0.08102

    c_n = certified_root_chain(list(range(1, 5001)), base=1, model="A").carries
    c_np1 = certified_root_chain(list(range(2, 5002)), base=1, model="A").carries
    r_n, mi_n = corr_and_mi(c_n, c_np1)
    r_shift, _ = corr_and_mi(c_n[1:], c_np1[:-1])
    assert r_n == -0.03743 and r_shift == 1.0 and mi_n == 0.00101

    c_q1 = certified_root_chain([k * k + 1 for k in range(1, 5001)], base=1, model="A").carries
    c_q2 = certified_root_chain([k * k + 2 for k in range(1, 5001)], base=1, model="A").carries
    r_q, mi_q = corr_and_mi(c_q1, c_q2)
    assert r_q == -0.00113 and mi_q == 0.0

    c_fp2 = certified_root_chain(fibs[3:1003], base=1, model="A").carries
    c_f = certified_root_chain(fibs[1:1001], base=1, model="A").carries
    c_l = certified_root_chain(lucas[1:1001], base=1, model="A").carries
    assert corr_and_mi(c_fp2, c_f) == (-0.0263, 0.0005)
    assert corr_and_mi(c_f, c_l) == (-0.00651, 3e-05)

    c_pe = certified_root_chain(ps_5k[1:5001:2], base=1, model="A").carries
    c_po = certified_root_chain(ps_5k[0:5000:2], base=1, model="A").carries
    assert corr_and_mi(c_pe, c_po) == (0.25839, 0.04871)

    c_pk = certified_root_chain(ps_5k[:5000], base=1, model="A").carries
    c_pkp1 = certified_root_chain(ps_5k[1:5001], base=1, model="A").carries
    r_p, mi_p = corr_and_mi(c_pkp1, c_pk)
    r_pl1, _ = corr_and_mi(c_pkp1[1:], c_pk[:-1])
    assert r_p == 0.4176 and r_pl1 == 0.17983 and mi_p == 0.12973

    odd_ps = [p for p in primes_up_to(200_000) if p >= 7]
    h2 = [0 if legendre(2, p) == 1 else 1 for p in odd_ps]
    h3 = [0 if legendre(3, p) == 1 else 1 for p in odd_ps]
    h6 = [0 if legendre(6, p) == 1 else 1 for p in odd_ps]
    assert corr_and_mi(h2, h3) == (-0.00507, 2e-05)
    assert corr_and_mi(h2, h6) == (-0.00329, 1e-05)
    n2 = [1 if inverse_nicolian(2, p) > Fraction(1, 2) else 0 for p in odd_ps]
    n3 = [1 if inverse_nicolian(3, p) > Fraction(1, 2) else 0 for p in odd_ps]
    n4 = [1 if inverse_nicolian(4, p) > Fraction(1, 2) else 0 for p in odd_ps]
    n6 = [1 if inverse_nicolian(6, p) > Fraction(1, 2) else 0 for p in odd_ps]
    n9 = [1 if inverse_nicolian(9, p) > Fraction(1, 2) else 0 for p in odd_ps]
    assert corr_and_mi(n2, n3) == (0.0, 0.0)
    r46, mi46 = corr_and_mi(n4, n6)
    r69, mi69 = corr_and_mi(n6, n9)
    assert r46 == -0.00328 and mi46 == 1e-05
    assert r69 == 0.33307 and mi69 == 0.08157
    assert abs(r69 - 1.0 / 3.0) < 5e-4
    assert abs(mi69 - (5.0 / 3.0 - math.log2(3.0))) < 2e-4

    print("  -> Linear families, Laurent tree, Model A carry MI (0.12973 bits), and CRT MI (0.08157 vs 0.08170) PASSED.")


def verify_leonian_hierarchy_benchmark(
    full_42: bool = False,
    pool: ProcessPoolExecutor | None = None,
) -> None:
    print(f"[4/4] Verifying Leonian Hierarchy L_0--L_5 benchmark ({'all 41 deterministic + ChaCha20' if full_42 else 'representative 24 sequences'}, N=20,000 bits)...")
    N = 20_000
    mp.mp.dps = 6500
    pi, e = mp.pi, mp.e
    phi = (1 + mp.sqrt(5)) / 2
    s2 = mp.sqrt(2)
    gamma_em, ln2, z3 = mp.euler, mp.log(2), mp.apery
    i_to_i = mp.re(mp.power(mp.j, mp.j))

    ps_odd = [p for p in primes_up_to(300_000) if p > 30][:N]
    nats = list(range(1, N + 1))
    primes_20k = first_primes(N + 20)[15 : 15 + N]
    mt = random.Random(2026)
    mt_bits = [mt.getrandbits(1) for _ in range(N)]

    # Launch heavy Model B carry chains in worker processes if a pool is provided
    mb2_fut: Future[list[int]] | None = pool.submit(_gen_model_b_worker, (primes_20k, 2)) if pool else None
    mb10_fut: Future[list[int]] | None = pool.submit(_gen_model_b_worker, (primes_20k, 10)) if (pool and full_42) else None

    all_specs: list[tuple[str, str, callable, tuple | None]] = [
        ("Periodica(7)", "L0", lambda: ([1, 1, 0, 1, 0, 0, 1] * (N // 7 + 1))[:N], (0, 0.0368, 0.98423)),
        ("Fibonacci word", "L0", lambda: _fib_word(N), (0, 0.0512, 0.73205)),
        ("Thue-Morse", "L0", lambda: _thue_morse(N), (3, 0.0528, 0.66497)),
        ("Rudin-Shapiro", "L0", lambda: _rudin_shapiro(N), (6, 0.0624, 0.63677)),
        ("Paperfolding (Dragon)", "L0", lambda: _paperfolding(N), (5, 0.056, 0.68482)),
        ("Baum-Sweet", "L0", lambda: _baum_sweet(N), (0, 0.0624, 0.14432)),
        ("Kolakoski", "L0", lambda: _kolakoski(N), (5, 0.392, 0.59051)),
        ("Rotacion {n*phi}>1/2", "L0", lambda: [1 if ((i * float(phi)) % 1.0) > 0.5 else 0 for i in range(1, N + 1)], (3, 0.0592, 0.81244)),
        ("LFSR grado 20", "L1", lambda: _lfsr20(N), (2, 1.024, -0.00982)),
        ("LCG-20 (bit 19)", "L1", lambda: _lcg20_bit19(N), (8, 0.952, -0.00456)),
        ("LCG-31 (bit 16)", "L1", lambda: _lcg31_bit(N, 16), (8, 1.024, -0.00474)),
        ("Xorshift32 (bit 31)", "L1", lambda: _xorshift32(N), (8, 1.024, -0.0053)),
        ("BBS small (2003*2011)", "L1", lambda: _bbs(N, 2003, 2011), (5, 0.104, 0.07816)),
        ("Legendre (2/p)", "L2", lambda: [0 if legendre(2, p) == 1 else 1 for p in ps_odd], (5, 1.024, 0.00787)),
        ("Legendre (3/p)", "L2", lambda: [0 if legendre(3, p) == 1 else 1 for p in ps_odd], (5, 1.024, -7e-05)),
        ("Legendre (10/p)", "L2", lambda: [0 if legendre(10, p) == 1 else 1 for p in ps_odd], (6, 1.024, -0.00216)),
        ("Gauss split (p%4==1)", "L2", lambda: [1 if p % 4 == 1 else 0 for p in ps_odd], (4, 1.024, 0.02021)),
        ("Inv N_10^(-1)(p) > 1/2", "L2", lambda: [1 if inverse_nicolian(10, p) > Fraction(1, 2) else 0 for p in ps_odd], (5, 1.024, 0.01273)),
        ("Gauss Nic |(2+i)^p|>p/2", "L2", lambda: _gaussian_nicolian_bits(ps_odd, 2, 1), (0, 0.0336, -0.0)),
        ("CE_2 concat primos", "L2", lambda: concatenation_digits(N, base=2), (3, 1.024, 0.0031)),
        ("Model A sqrt(n)", "L3", lambda: [int(c) for c in certified_root_chain(nats, base=1, model="A").carries], (5, 0.7072, 0.44991)),
        ("Model A sqrt(p_k)", "L3", lambda: [int(c) for c in certified_root_chain(primes_20k, base=1, model="A").carries], (4, 0.8784, 0.35662)),
        ("Model A cbrt(n)", "L3", lambda: _cbrt_model_a_carries(N), (5, 0.6448, 0.47257)),
        ("MASH-2 sqrt(n) par", "L3", lambda: _mash2_parity(nats), (5, 1.024, 0.0282)),
        ("MASH-2 sqrt(p_k) par", "L3", lambda: _mash2_parity(primes_20k), (8, 1.024, 0.02652)),
        ("bits(pi - 3)", "L4", lambda: _mp_bits(pi - 3, N), (9, 1.024, -0.00425)),
        ("bits(e - 2)", "L4", lambda: _mp_bits(e - 2, N), (9, 1.024, -0.00415)),
        ("bits(phi - 1)", "L4", lambda: _mp_bits(phi - 1, N), (9, 1.024, -0.00615)),
        ("bits(sqrt(2) - 1)", "L4", lambda: _mp_bits(s2 - 1, N), (9, 1.024, -0.00689)),
        ("bits(gamma)", "L4", lambda: _mp_bits(gamma_em, N), (9, 1.024, -0.00406)),
        ("bits(ln 2)", "L4", lambda: _mp_bits(ln2, N), (9, 1.024, -0.00386)),
        ("bits(i^i = e^{-pi/2})", "L4", lambda: _mp_bits(i_to_i, N), (9, 1.024, -0.0037)),
        ("bits(zeta(3) - 1)", "L4", lambda: _mp_bits(z3 - 1, N), (9, 1.024, -0.00358)),
        ("Model B b=2 sqrt(p_k)", "L5a", lambda: mb2_fut.result() if mb2_fut else _gen_model_b_worker((primes_20k, 2)), (9, 1.024, -0.00588)),
        ("Model B b=10 sqrt(p_k)", "L5a", lambda: mb10_fut.result() if mb10_fut else _gen_model_b_worker((primes_20k, 10)), (9, 1.024, -0.00569)),
        ("LCG-31 (bit 30)", "L5a", lambda: _lcg31_bit(N, 30), (9, 1.024, -0.00182)),
        ("BBS med (10007*10079)", "L5a", lambda: _bbs(N, 10007, 10079), (9, 1.024, -0.0053)),
        ("Mersenne Twister", "L5a", lambda: mt_bits, (8, 1.024, -0.00353)),
        ("Liouville lambda(n)", "L5b", lambda: _liouville_lambda_bits(N), (9, 1.024, -0.00606)),
        ("Mobius mu(n)==+1", "L5b", lambda: _mobius_squarefree_bits(N), (9, 1.024, -0.00558)),
        ("SHA-256(n) bit 0", "L5b", lambda: [hashlib.sha256(str(i).encode()).digest()[0] >> 7 for i in range(N)], (8, 1.024, -0.00368)),
        ("ChaCha20 (RFC 8439)", "L5b", lambda: _chacha20_bits(N), None),
    ]

    representative_names = {
        "Periodica(7)", "Fibonacci word", "Thue-Morse", "Rudin-Shapiro",
        "LFSR grado 20", "LCG-20 (bit 19)", "LCG-31 (bit 16)", "Xorshift32 (bit 31)", "BBS small (2003*2011)",
        "Legendre (2/p)", "Gauss split (p%4==1)", "Inv N_10^(-1)(p) > 1/2",
        "Model A sqrt(n)", "MASH-2 sqrt(p_k) par",
        "bits(pi - 3)", "bits(e - 2)", "bits(phi - 1)", "bits(i^i = e^{-pi/2})",
        "Model B b=2 sqrt(p_k)", "LCG-31 (bit 30)", "Liouville lambda(n)", "Mobius mu(n)==+1",
        "SHA-256(n) bit 0", "ChaCha20 (RFC 8439)",
    }

    selected = all_specs if full_42 else [s for s in all_specs if s[0] in representative_names]
    tasks = [(name, level, gen_fn(), exp_t) for name, level, gen_fn, exp_t in selected]
    if pool is not None:
        results = list(pool.map(_eval_sequence_worker, tasks))
    else:
        results = [_eval_sequence_worker(t) for t in tasks]
    metrics = dict(results)

    assert metrics["Rudin-Shapiro"]["dyad"] == 0.99933 and metrics["Rudin-Shapiro"]["rho"] == 0.0003
    assert metrics["LCG-20 (bit 19)"]["dyad"] == 0.63556 and metrics["LCG-20 (bit 19)"]["stride"] == 0.30897
    assert metrics["LCG-31 (bit 16)"]["dyad"] == 0.13457 and metrics["LCG-31 (bit 16)"]["xor"] == -0.00262
    assert metrics["Xorshift32 (bit 31)"]["mean_lc"] == 32.0
    assert metrics["MASH-2 sqrt(p_k) par"]["nist"] == 8 and metrics["MASH-2 sqrt(p_k) par"]["oos_d"] == 0.02652
    assert metrics["bits(phi - 1)"]["kh"] == 1.0 and metrics["bits(phi - 1)"]["l_cf"] == 0.016
    assert metrics["bits(e - 2)"]["kh"] == 4.8895 and metrics["bits(e - 2)"]["l_cf"] == 1.672
    assert metrics["SHA-256(n) bit 0"]["mean_lc"] >= 249.0
    chacha = metrics["ChaCha20 (RFC 8439)"]
    assert chacha["nist"] == 9 and chacha["kh"] == 2.7014 and chacha["l_cf"] == 1.1
    assert chacha["rho"] == 0.0103 and chacha["lz"] == 1.024 and chacha["mean_lc"] == 250.45
    assert (chacha["oos_d"], chacha["xor"], chacha["dyad"], chacha["stride"]) == (-0.00505, -0.00273, -0.00183, -0.00246)

    print(
        f"  -> {len(selected)} sequences verified with 0 discrepancies "
        f"(ChaCha20: {chacha['nist']}/9 NIST, Kh={chacha['kh']}, L/CF={chacha['l_cf']}, "
        f"LZMA={chacha['lz']}, maxOOS={max(chacha['oos_d'], chacha['xor'], chacha['dyad'], chacha['stride']):+.5f})."
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify all theorems and diagnostics for Paper 9.")
    parser.add_argument("--full-42", action="store_true", help="Run all 41 deterministic benchmark sequences plus ChaCha20.")
    args = parser.parse_args()

    t0 = time.perf_counter()
    n_workers = min(os.cpu_count() or 1, 8)
    if n_workers >= 2:
        with ProcessPoolExecutor(max_workers=n_workers) as pool:
            gamma1_fut = pool.submit(_fast_gamma1_1650_str)
            verify_theorems_1_and_2()
            verify_linear_families_and_cross_scale()
            verify_leonian_hierarchy_benchmark(full_42=args.full_42, pool=pool)
            gamma1_str = gamma1_fut.result()
            verify_32_constants_atlas(gamma1_str=gamma1_str)
    else:
        verify_theorems_1_and_2()
        verify_32_constants_atlas()
        verify_linear_families_and_cross_scale()
        verify_leonian_hierarchy_benchmark(full_42=args.full_42)
    elapsed = time.perf_counter() - t0
    print(f"ALL PAPER 9 CHECKS PASSED in {elapsed:.2f}s (0 discrepancies).")


if __name__ == "__main__":
    main()
