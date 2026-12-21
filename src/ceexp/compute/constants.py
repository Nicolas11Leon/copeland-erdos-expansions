"""Certified arbitrary-precision mathematical constants via pure-integer algorithms.

Every routine returns a rigorous ``BinInterval(lo, hi, bits)`` containing the
true mathematical value with zero reliance on IEEE-754 float64.

When the optional Rust kernels of ``ceexp-core`` are active, ``pi_interval``,
``e_interval``, ``ln2_interval`` and ``exp_interval`` run natively and return the same
enclosures.
"""

from __future__ import annotations

from fractions import Fraction

from ceexp import _backend
from ceexp.compute.interval_ops import (
    BinInterval,
    _native_bits,
    _native_iv,
    div_ceil,
    div_floor,
    iv_div,
    iv_div_pos_int,
    iv_from_int,
    iv_mul,
    iv_rescale,
    iv_sqrt,
    iv_sub,
    rshift_ceil,
    rshift_floor,
)
from ceexp.zeta import zeta_interval

__all__ = [
    "e_interval",
    "exp_interval",
    "ln2_interval",
    "pi_interval",
    "zeta_bin_interval",
]

# Chudnovsky constants:
# 1 / pi = 12 * sum_{k>=0} (-1)^k (6k)! (A + B*k) / ((3k)! (k!)^3 C^(3k + 3/2))
# where A = 13591409, B = 545140134, C = 640320, C^3 / 24 = 10939058860032000.
_CHUD_A = 13591409
_CHUD_B = 545140134
_CHUD_C3_OVER_24 = 10939058860032000
# Each Chudnovsky term contributes > 47.11 bits (log2(640320^3 / (12^3 * 24))).
_CHUD_BITS_PER_TERM = 47

# The Rust kernels of ceexp-core (contract version 13) compute the same enclosures as
# the functions of this module and of ceexp.compute.transcendentals. A call goes to
# them when the Rust backend is active, the precision is an exact int from 0 to
# 2**63 - 1 and every interval argument is a BinInterval of exact ints. They are faster
# at every precision measured, from 0 bits on (docs/native/contract.md), so there is no
# size threshold. If a kernel raises, the Python code runs instead, so exceptions and
# their messages stay those of Python.


def _native_interval(name: str, *args: object) -> BinInterval | None:
    """The native kernel ``name`` on ``args`` as a ``BinInterval``, or None."""
    out = _backend.call_native(name, *args)
    return None if out is None else BinInterval(*out)


def _chudnovsky_bs(a: int, b: int) -> tuple[int, int, int]:
    """Binary splitting for the Chudnovsky series over k in [a, b)."""
    if b - a == 1:
        if a == 0:
            p = 1
            q = 1
        else:
            p = (6 * a - 5) * (2 * a - 1) * (6 * a - 1)
            q = a * a * a * _CHUD_C3_OVER_24
        t = p * (_CHUD_A + _CHUD_B * a)
        if a & 1:
            t = -t
        return p, q, t
    m = (a + b) // 2
    p1, q1, t1 = _chudnovsky_bs(a, m)
    p2, q2, t2 = _chudnovsky_bs(m, b)
    return p1 * p2, q1 * q2, t1 * q2 + p1 * t2


def pi_interval(bits: int) -> BinInterval:
    """Return a rigorous ``BinInterval`` enclosing pi at precision ``bits``."""
    if _native_bits(bits):
        native = _native_interval("pi_interval", bits)
        if native is not None:
            return native
    if bits < 0:
        raise ValueError("bits must be non-negative")
    work_bits = bits + 24
    # Truncate at n terms; alternating series guarantees |R_n| < |term_n|.
    n = max(2, (work_bits // _CHUD_BITS_PER_TERM) + 2)
    p_all, q_all, t_all = _chudnovsky_bs(0, n)
    # Next term bound: |term_n| = (p_all * p_n * (A + B*n)) / (q_all * q_n).
    p_n = (6 * n - 5) * (2 * n - 1) * (6 * n - 1)
    q_n = n * n * n * _CHUD_C3_OVER_24
    # Remainder satisfies 0 < (-1)^n * R_n < (p_all * p_n * (A + B*n)) / (q_all * q_n).
    # Multiply through by q_all * q_n:
    # S_true = (t_all * q_n + err) / (q_all * q_n) with |err| < err_num.
    err_num = p_all * p_n * (_CHUD_A + _CHUD_B * n)
    sum_den = q_all * q_n
    if n & 1:
        # Next term is negative => true sum < partial sum.
        sum_lo_num = t_all * q_n - err_num
        sum_hi_num = t_all * q_n
    else:
        # Next term is positive => true sum > partial sum.
        sum_lo_num = t_all * q_n
        sum_hi_num = t_all * q_n + err_num
    # pi = (426880 * sqrt(10005)) / S_true.
    sqrt_10005 = iv_sqrt(iv_from_int(10005, work_bits), work_bits)
    num_iv = iv_mul(iv_from_int(426880, work_bits), sqrt_10005, work_bits)
    s_lo = div_floor(sum_lo_num << work_bits, sum_den)
    s_hi = div_ceil(sum_hi_num << work_bits, sum_den)
    sum_iv = BinInterval(s_lo, s_hi, work_bits)
    return iv_div(num_iv, sum_iv, bits)


def _e_bs(a: int, b: int) -> tuple[int, int]:
    """Binary splitting for sum_{k=a}^{b-1} 1/k! returning (num, den) = (P, Q)."""
    if b - a == 1:
        return 1, (1 if a == 0 else a)
    m = (a + b) // 2
    p1, q1 = _e_bs(a, m)
    p2, q2 = _e_bs(m, b)
    return p1 * q2 + p2, q1 * q2


def e_interval(bits: int) -> BinInterval:
    """Return a rigorous ``BinInterval`` enclosing Euler's number e."""
    if _native_bits(bits):
        native = _native_interval("e_interval", bits)
        if native is not None:
            return native
    if bits < 0:
        raise ValueError("bits must be non-negative")
    work_bits = bits + 16
    # Find N such that N * N! > 2**(work_bits + 2).
    n = 4
    fact = 24
    target = 1 << (work_bits + 2)
    while n * fact <= target:
        n += 1
        fact *= n
    # sum_{k=0}^{n} 1/k! = num / den; exact remainder satisfies 0 < R_n < 1/(n * n!).
    num, den = _e_bs(0, n + 1)
    # den == n! exactly because _e_bs(0, n+1) multiplies 1*1*2*...*n.
    lo_num = num * n
    hi_num = num * n + 1
    tot_den = den * n
    return BinInterval(
        div_floor(lo_num << bits, tot_den),
        div_ceil(hi_num << bits, tot_den),
        bits,
    )


def _ln2_bs(a: int, b: int) -> tuple[int, int, int]:
    """Binary splitting for sum_{k=a}^{b-1} 1 / ((2k+1) * 9^k).

    Returns (P, Q, R) such that the partial sum over [a, b) equals P / (Q * 9^a)
    where R = 9^(b-a).
    """
    if b - a == 1:
        return 1, 2 * a + 1, 9
    m = (a + b) // 2
    p1, q1, r1 = _ln2_bs(a, m)
    p2, q2, r2 = _ln2_bs(m, b)
    # sum = p1/q1 + p2/(q2 * r1) = (p1*q2*r1 + p2*q1) / (q1*q2*r1)
    return p1 * q2 * r1 + p2 * q1, q1 * q2 * r1, r1 * r2


def ln2_interval(bits: int) -> BinInterval:
    """Return a rigorous ``BinInterval`` enclosing ln(2) = 2 * artanh(1/3)."""
    if _native_bits(bits):
        native = _native_interval("ln2_interval", bits)
        if native is not None:
            return native
    if bits < 0:
        raise ValueError("bits must be non-negative")
    # Each term decays by 9 = 2**3.1699...; choose N with 3*N > bits + 16.
    n = max(4, (bits // 3) + 8)
    # ln(2) = (2/3) * sum_{k>=0} 1 / ((2k+1) * 9^k).
    p, q, r_pow = _ln2_bs(0, n)
    # Tail: (2/3) * sum_{k>=n} 1/((2k+1)*9^k) < (2/3) * (1/((2n+1)*9^n)) * (9/8)
    #     = 3 / (4 * (2n+1) * 9^n).
    # Main sum = (2*p) / (3*q).
    # Combine with common denominator 12 * q * (2n+1) * r_pow.
    c = 4 * (2 * n + 1) * r_pow
    lo_num = 2 * p * c
    hi_num = lo_num + 9 * q
    den = 3 * q * c
    return BinInterval(
        div_floor(lo_num << bits, den),
        div_ceil(hi_num << bits, den),
        bits,
    )


def _exp_small_interval(r: BinInterval, bits: int, *, shift_bound: int = 0) -> BinInterval:
    """Rigorous exp(r) for |r| <= 2**(-shift_bound) using Taylor series with exact tail."""
    work_bits = bits + 20
    r_w = iv_rescale(r, work_bits)
    # For |r| <= 2**(-s), |R_N| <= 2 * 2**(-s*(N+1)) / (N+1)!.
    n = 4
    fact = 24
    target = 1 << (work_bits + 2)
    while (fact << (shift_bound * (n + 1))) <= target:
        n += 1
        fact *= n
    # Horner evaluation in intervals: 1 + r*(1/1 + r*(1/2 + ...)).
    one_w = 1 << work_bits
    acc = BinInterval(one_w, one_w, work_bits)
    for k in range(n, 0, -1):
        term_iv = iv_div_pos_int(acc, k)
        prod = iv_mul(r_w, term_iv, work_bits)
        acc = BinInterval(prod.lo + one_w, prod.hi + one_w, work_bits)
    # Rigorous tail bound: 2 / ((n+1)! * 2**(shift_bound * (n+1))).
    tail_den = ((n + 1) * fact) << (shift_bound * (n + 1))
    err_ulp = div_ceil(2 << work_bits, tail_den)
    encl = BinInterval(acc.lo - err_ulp, acc.hi + err_ulp, work_bits)
    return iv_rescale(encl, bits)


def exp_interval(x: BinInterval, bits: int) -> BinInterval:
    """Return a rigorous ``BinInterval`` enclosing exp(x)."""
    if _native_bits(bits):
        tx = _native_iv(x)
        if tx is not None:
            native = _native_interval("exp_interval", tx, bits)
            if native is not None:
                return native
    if bits < 0:
        raise ValueError("bits must be non-negative")
    # Range reduction: x = k * ln(2) + r with |r| <= 0.5 (roughly).
    work_bits = bits + 32
    ln2 = ln2_interval(work_bits)
    # Choose integer k near midpoint(x) / ln(2).
    mid_num = x.lo + x.hi
    mid_bits = x.bits + 1
    # k = round(mid / ln2) using integer midpoint of ln2.
    ln2_mid = (ln2.lo + ln2.hi) >> 1
    shift = work_bits - mid_bits
    if shift >= 0:
        k = (mid_num << shift) // ln2_mid
    else:
        k = mid_num // (ln2_mid << (-shift))
    # Ensure |r| <= 1 by using exact interval subtraction.
    k_ln2 = iv_mul(iv_from_int(k, work_bits), ln2, work_bits)
    r = iv_sub(x, k_ln2, work_bits)
    # Halve until |r| <= 1, plus extra argument-reduction halvings s so |r| <= 2**(-s).
    halvings = 0
    max_mag = max(abs(r.lo), abs(r.hi))
    while max_mag > (1 << work_bits):
        r = BinInterval(rshift_floor(r.lo, 1), rshift_ceil(r.hi, 1), work_bits)
        max_mag = max(abs(r.lo), abs(r.hi))
        halvings += 1
    extra_s = min(10, max(0, work_bits.bit_length() - 6))
    if extra_s > 0:
        r = BinInterval(rshift_floor(r.lo, extra_s), rshift_ceil(r.hi, extra_s), work_bits)
        halvings += extra_s
    inner_bits = work_bits + halvings + 12
    res = _exp_small_interval(r, inner_bits, shift_bound=extra_s)
    for _ in range(halvings):
        res = iv_mul(res, res, inner_bits)
    # Multiply by 2**k via exact bit shift of the exponent (scale).
    res_shifted = BinInterval(res.lo, res.hi, res.bits)
    if k >= 0:
        if k <= res_shifted.bits:
            res_scaled = BinInterval(res_shifted.lo, res_shifted.hi, res_shifted.bits - k)
        else:
            res_scaled = BinInterval(
                res_shifted.lo << (k - res_shifted.bits),
                res_shifted.hi << (k - res_shifted.bits),
                0,
            )
    else:
        res_scaled = BinInterval(res_shifted.lo, res_shifted.hi, res_shifted.bits - k)
    return iv_rescale(res_scaled, bits)


def zeta_bin_interval(
    s: int | Fraction,
    bits: int,
    *,
    max_digits: int = 2000,
) -> BinInterval:
    """Bridge ``ceexp.zeta.zeta_interval`` into a rigorous ``BinInterval``."""
    if bits < 0:
        raise ValueError("bits must be non-negative")
    # Convert bits to decimal digits with generous safety margin: ceil(bits * 0.30103) + 6.
    dec_digits = (bits * 302) // 1000 + 8
    z_iv = zeta_interval(s, digits=dec_digits, max_digits=max_digits)
    return BinInterval(
        div_floor(z_iv.lo.numerator << bits, z_iv.lo.denominator),
        div_ceil(z_iv.hi.numerator << bits, z_iv.hi.denominator),
        bits,
    )
