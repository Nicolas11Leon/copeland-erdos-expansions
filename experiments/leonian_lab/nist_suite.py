"""Core NIST SP 800-22 statistical test suite (pure Python 3 stdlib).

Implements exact p-values (pass threshold: p >= 0.01) for 9 core tests:
  1. Frequency (Monobit)
  2. Block Frequency (M=128)
  3. Runs
  4. Longest Run of Ones in a Block (M=128)
  5. Discrete Fourier Transform (Spectral, power-of-2 prefix)
  6. Serial (m=2)
  7. Approximate Entropy (m=2)
  8. Cumulative Sums (Forward)
  9. Linear Complexity (Berlekamp-Massey on M=500 blocks)
"""
from __future__ import annotations

import cmath
from collections import Counter
import math


def _igamc(a: float, x: float) -> float:
    """Regularized upper incomplete gamma Q(a, x) = Gamma(a, x) / Gamma(a)."""
    if x < 0.0 or a <= 0.0:
        raise ValueError("Invalid arguments to _igamc")
    if x == 0.0:
        return 1.0
    if x < a + 1.0:
        # Series representation for P(a, x), return 1 - P(a, x)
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
    # Lentz continued fraction for Q(a, x)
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


def test_monobit(bits: list[int]) -> float:
    n = len(bits)
    s = sum(1 if b else -1 for b in bits)
    return math.erfc(abs(s) / math.sqrt(2.0 * n))


def test_block_frequency(bits: list[int], block_len: int = 128) -> float:
    n = len(bits) // block_len
    if n == 0:
        return 0.0
    chi2 = 0.0
    for i in range(n):
        pi = sum(bits[i * block_len : (i + 1) * block_len]) / block_len
        chi2 += (pi - 0.5) ** 2
    chi2 *= 4.0 * block_len
    return _igamc(n / 2.0, chi2 / 2.0)


def test_runs(bits: list[int]) -> float:
    n = len(bits)
    pi = sum(bits) / n
    if abs(pi - 0.5) >= 2.0 / math.sqrt(n):
        return 0.0
    v_obs = 1 + sum(1 for i in range(n - 1) if bits[i] != bits[i + 1])
    num = abs(v_obs - 2.0 * n * pi * (1.0 - pi))
    den = 2.0 * math.sqrt(2.0 * n) * pi * (1.0 - pi)
    return math.erfc(num / den)


def test_longest_run_128(bits: list[int]) -> float:
    # NIST SP 800-22 Section 2.4 parameters for M=128 (N >= 6272 -> 49+ blocks)
    m_len = 128
    n_blocks = len(bits) // m_len
    probs = [0.1174035788, 0.242955959, 0.249363483, 0.17517706, 0.102701071, 0.112398847]
    counts = [0] * 6
    for i in range(n_blocks):
        cur = 0
        best = 0
        for b in bits[i * m_len : (i + 1) * m_len]:
            if b:
                cur += 1
                if cur > best:
                    best = cur
            else:
                cur = 0
        if best <= 4:
            counts[0] += 1
        elif best == 5:
            counts[1] += 1
        elif best == 6:
            counts[2] += 1
        elif best == 7:
            counts[3] += 1
        elif best == 8:
            counts[4] += 1
        else:
            counts[5] += 1
    chi2 = sum((counts[j] - n_blocks * probs[j]) ** 2 / (n_blocks * probs[j]) for j in range(6))
    return _igamc(5.0 / 2.0, chi2 / 2.0)


def _fft_radix2(xs: list[complex]) -> list[complex]:
    n = len(xs)
    if n <= 1:
        return xs
    even = _fft_radix2(xs[0::2])
    odd = _fft_radix2(xs[1::2])
    half = n // 2
    out = [0j] * n
    for k in range(half):
        t = cmath.exp(-2j * math.pi * k / n) * odd[k]
        out[k] = even[k] + t
        out[k + half] = even[k] - t
    return out


def test_dft_spectral(bits: list[int]) -> float:
    # Largest power of 2 <= len(bits)
    p2 = 1 << (len(bits).bit_length() - 1)
    sig = [1.0 + 0j if b else -1.0 + 0j for b in bits[:p2]]
    spec = _fft_radix2(sig)
    t_thresh = math.sqrt(math.log(1.0 / 0.05) * p2)
    n0 = 0.95 * p2 / 2.0
    n1 = sum(1 for k in range(1, p2 // 2) if abs(spec[k]) < t_thresh)
    d = (n1 - n0) / math.sqrt(p2 * 0.95 * 0.05 / 4.0)
    return math.erfc(abs(d) / math.sqrt(2.0))


def _psi2(bits: list[int], m: int) -> float:
    if m == 0:
        return 0.0
    n = len(bits)
    aug = bits + bits[: m - 1]
    cnt: Counter[tuple[int, ...]] = Counter(
        tuple(aug[i : i + m]) for i in range(n)
    )
    total = sum(v * v for v in cnt.values())
    return (total * (1 << m) / n) - n


def test_serial(bits: list[int], m: int = 2) -> float:
    del2 = _psi2(bits, m) - _psi2(bits, m - 1)
    return _igamc(float(1 << (m - 2)), max(0.0, del2) / 2.0)


def test_approx_entropy(bits: list[int], m: int = 2) -> float:
    n = len(bits)

    def phi(length: int) -> float:
        aug = bits + bits[: length - 1]
        cnt: Counter[tuple[int, ...]] = Counter(
            tuple(aug[i : i + length]) for i in range(n)
        )
        return sum((v / n) * math.log(v / n) for v in cnt.values())

    apen = phi(m) - phi(m + 1)
    chi2 = max(0.0, 2.0 * n * (math.log(2.0) - apen))
    return _igamc(float(1 << (m - 1)), chi2 / 2.0)


def test_cumsum(bits: list[int]) -> float:
    n = len(bits)
    s = 0
    z = 0
    for b in bits:
        s += 1 if b else -1
        if abs(s) > z:
            z = abs(s)
    if z == 0:
        return 1.0
    sqrt_n = math.sqrt(n)
    sum1 = 0.0
    k_lo = int(math.floor((-n / z + 1) / 4))
    k_hi = int(math.floor((n / z - 1) / 4))
    for k in range(k_lo, k_hi + 1):
        a = 0.5 * math.erfc(-((4 * k + 1) * z / sqrt_n) / math.sqrt(2.0))
        b = 0.5 * math.erfc(-((4 * k - 1) * z / sqrt_n) / math.sqrt(2.0))
        sum1 += a - b
    sum2 = 0.0
    k2_lo = int(math.floor((-n / z - 3) / 4))
    k2_hi = int(math.floor((n / z - 1) / 4))
    for k in range(k2_lo, k2_hi + 1):
        a = 0.5 * math.erfc(-((4 * k + 3) * z / sqrt_n) / math.sqrt(2.0))
        b = 0.5 * math.erfc(-((4 * k + 1) * z / sqrt_n) / math.sqrt(2.0))
        sum2 += a - b
    p_val = 1.0 - sum1 + sum2
    return max(0.0, min(1.0, p_val))


def _bm_gf2(s: list[int]) -> int:
    n = len(s)
    c = [0] * n
    b = [0] * n
    c[0] = b[0] = 1
    ell = 0
    m = -1
    for i in range(n):
        d = s[i]
        for j in range(1, ell + 1):
            d ^= c[j] & s[i - j]
        if d:
            t = c[:]
            sh = i - m
            for j in range(n - sh):
                c[j + sh] ^= b[j]
            if 2 * ell <= i:
                ell, m, b = i + 1 - ell, i, t
    return ell


def test_linear_complexity(bits: list[int], block_len: int = 500) -> float:
    n_blocks = len(bits) // block_len
    mu = block_len / 2.0 + (9.0 + (-1.0) ** (block_len + 1)) / 36.0 - (block_len / 3.0 + 2.0 / 9.0) / (2.0 ** block_len)
    probs = [0.010417, 0.03125, 0.125, 0.5, 0.25, 0.0625, 0.020833]
    counts = [0] * 7
    sign = (-1.0) ** block_len
    for i in range(n_blocks):
        ell = _bm_gf2(bits[i * block_len : (i + 1) * block_len])
        ti = sign * (ell - mu) + 2.0 / 9.0
        if ti <= -2.5:
            counts[0] += 1
        elif ti <= -1.5:
            counts[1] += 1
        elif ti <= -0.5:
            counts[2] += 1
        elif ti <= 0.5:
            counts[3] += 1
        elif ti <= 1.5:
            counts[4] += 1
        elif ti <= 2.5:
            counts[5] += 1
        else:
            counts[6] += 1
    chi2 = sum((counts[j] - n_blocks * probs[j]) ** 2 / (n_blocks * probs[j]) for j in range(7))
    return _igamc(3.0, chi2 / 2.0)


def run_nist_battery(bits: list[int]) -> dict[str, float]:
    """Run all 9 NIST SP 800-22 tests and return dict[test_name, p_value]."""
    return {
        "monobit": test_monobit(bits),
        "block_freq": test_block_frequency(bits),
        "runs": test_runs(bits),
        "longest_run": test_longest_run_128(bits),
        "dft_spectral": test_dft_spectral(bits),
        "serial_m2": test_serial(bits, m=2),
        "approx_entropy": test_approx_entropy(bits, m=2),
        "cumsum": test_cumsum(bits),
        "linear_comp": test_linear_complexity(bits),
    }
