"""Rigorous arbitrary-precision transcendental functions over BinInterval.

All routines operate purely on exact integer dyadic intervals ``BinInterval``
with proven truncation error bounds and zero IEEE-754 float64 usage:
- ``ln_interval(x, bits)``: binary range reduction + ``2 * artanh((m-1)/(m+1))``
- ``atan_interval(x, bits)``: sign/reciprocal reduction + exact half-angle
  bisections ``u -> u / (1 + sqrt(1 + u^2))`` + alternating Taylor series
- ``sin_cos_interval(x, bits)``: quadrant reduction ``x = q * (pi/2) + r`` +
  alternating Taylor series with strict factorial remainder
- ``pow_real_interval(x, y, bits)``: ``exp(y * ln(x))``

When the optional Rust kernels of ``ceexp-core`` are active, ``ln_interval``,
``atan_interval``, ``sin_cos_interval`` and ``pow_real_interval`` run natively and
return the same enclosures (see ``ceexp.compute.constants``); ``sin_interval``,
``cos_interval`` and ``tan_interval`` go through ``sin_cos_interval``.
"""

from __future__ import annotations

from collections.abc import Callable

from ceexp import _backend
from ceexp.compute.constants import _native_interval, exp_interval, ln2_interval, pi_interval
from ceexp.compute.interval_ops import (
    BinInterval,
    _native_bits,
    _native_iv,
    div_ceil,
    div_floor,
    iv_add,
    iv_div,
    iv_from_int,
    iv_mul,
    iv_neg,
    iv_rescale,
    iv_sqrt,
    iv_sub,
)

__all__ = [
    "atan_interval",
    "cos_interval",
    "ln_interval",
    "pow_real_interval",
    "sin_cos_interval",
    "sin_interval",
    "tan_interval",
]


# The reductions of ln_interval and atan_interval stop where the kernels of ceexp-core stop,
# after MAX_REDUCTION_STEPS (rust/ceexp_core/src/transcendentals.rs) or as soon as they cannot
# progress, and the kernels then leave the call to this code (_backend.call_native). Both
# functions increase, so a wide enclosure on which a reduction stops takes the value of each end,
# a point, on which the reductions always end (#504). Every enclosure on which the reductions
# end gives the bits of 4.2.0.
_MAX_REDUCTION_STEPS = 1024


def _hull_of_ends(fn: Callable[[BinInterval, int], BinInterval], x: BinInterval, bits: int) -> BinInterval:
    """``[fn(x.lo).lo, fn(x.hi).hi]`` for an increasing ``fn``, the ends taken as points."""
    if x.lo == x.hi:
        raise ArithmeticError("range reduction does not converge on a point")
    low = fn(BinInterval(x.lo, x.lo, x.bits), bits)
    high = fn(BinInterval(x.hi, x.hi, x.bits), bits)
    return BinInterval(low.lo, high.hi, bits)


def ln_interval(x: BinInterval, bits: int) -> BinInterval:
    """Return a rigorous ``BinInterval`` enclosing ``ln(x)`` for ``x > 0``."""
    if _native_bits(bits):
        tx = _native_iv(x)
        if tx is not None:
            native = _native_interval("ln_interval", tx, bits)
            if native is not None:
                return native
    if bits < 0:
        raise ValueError("bits must be non-negative")
    if x.lo <= 0:
        raise ValueError("ln(x) requires strictly positive interval (lo > 0)")

    work_bits = bits + 32
    # Range reduction: find integer k such that m = x * 2**(-k) lies near 1,
    # specifically m in [0.75, 1.5] so u = (m - 1) / (m + 1) satisfies |u| <= 1/5.
    # Midpoint magnitude in bits: mid_val ~ 2**(mid_len - 1 - x.bits).
    mid = (x.lo + x.hi) >> 1
    k = mid.bit_length() - 1 - x.bits
    # Adjust k by +1 if mid / 2**k > 1.5 (i.e. mid > 3 * 2**(x.bits + k - 1)).
    if k + x.bits - 1 >= 0:
        thresh = 3 << (k + x.bits - 1)
        if mid > thresh:
            k += 1
    else:
        if (mid << (1 - k - x.bits)) > 3:
            k += 1

    # Exact shift: m = x * 2**(-k) simply changes the binary scale to x.bits + k.
    if x.bits + k >= 0:
        m = iv_rescale(BinInterval(x.lo, x.hi, x.bits + k), work_bits)
    else:
        sh = -(x.bits + k)
        m = iv_rescale(BinInterval(x.lo << sh, x.hi << sh, 0), work_bits)

    # Extra halving via sqrt if wide interval still has |u| > 1/3.
    sqrt_steps = 0
    one = iv_from_int(1, work_bits)
    u = iv_div(iv_sub(m, one, work_bits), iv_add(m, one, work_bits), work_bits)
    while max(abs(u.lo), abs(u.hi)) > (1 << (work_bits - 1)):
        if m.lo == 0 or sqrt_steps == _MAX_REDUCTION_STEPS:
            # The small end of a wide enclosure rescaled to zero stays zero under square roots.
            return _hull_of_ends(ln_interval, x, bits)
        m = iv_sqrt(m, work_bits)
        u = iv_div(iv_sub(m, one, work_bits), iv_add(m, one, work_bits), work_bits)
        sqrt_steps += 1

    # Series: ln(m) = 2 * u * sum_{j=0}^{N-1} u^(2j) / (2j + 1) + R_N.
    # Let U = max(|u.lo|, |u.hi|) * 2**(-work_bits) <= 1/2.
    # Each term shrinks by u^2 <= 1/4 (at least 2 bits/term; typically > 4.6 bits/term).
    u2 = iv_mul(u, u, work_bits)
    # Determine N so that 2 * |u|^(2N+1) / ((2N+1) * (1 - u^2)) < 2**(-(work_bits - 8)).
    u_max_int = max(abs(u.lo), abs(u.hi))
    u2_max_int = max(abs(u2.lo), abs(u2.hi))
    scale = 1 << work_bits
    # Compute rigorous upper bound on u^(2N+1) by integer powering.
    pow_num = u_max_int
    n_terms = 1
    target_err = 1 << 8  # in ulps of work_bits: want tail < 2**(-work_bits + 8)
    while pow_num > target_err:
        pow_num = (pow_num * u2_max_int + scale - 1) // scale
        n_terms += 1

    # Horner evaluation of S = sum_{j=0}^{n_terms-1} u2^j / (2j + 1).
    d_last = 2 * n_terms - 1
    acc = BinInterval(div_floor(scale, d_last), div_ceil(scale, d_last), work_bits)
    for j in range(n_terms - 2, -1, -1):
        d = 2 * j + 1
        prod = iv_mul(u2, acc, work_bits)
        acc = BinInterval(
            prod.lo + div_floor(scale, d),
            prod.hi + div_ceil(scale, d),
            work_bits,
        )

    ln_m = iv_mul(iv_from_int(2, work_bits), iv_mul(u, acc, work_bits), work_bits)
    # Rigorous geometric tail bound: |R| <= 2 * |u|^(2N+1) / ((2N+1) * (1 - u^2)).
    # Since u2_max_int < scale, (1 - u^2) >= (scale - u2_max_int) / scale.
    denom_gap = max(1, scale - u2_max_int)
    tail_ulps = div_ceil(2 * pow_num * scale, (2 * n_terms + 1) * denom_gap) + 1
    ln_m = BinInterval(ln_m.lo - tail_ulps, ln_m.hi + tail_ulps, work_bits)

    if sqrt_steps > 0:
        ln_m = BinInterval(ln_m.lo << sqrt_steps, ln_m.hi << sqrt_steps, work_bits)

    if k != 0:
        ln2 = ln2_interval(work_bits)
        ln_m = iv_add(ln_m, iv_mul(iv_from_int(k, work_bits), ln2, work_bits), work_bits)
    return iv_rescale(ln_m, bits)


def _atan_small(u: BinInterval, bits: int) -> BinInterval:
    """Rigorous atan(u) for |u| <= 1/2 via alternating Taylor series."""
    work_bits = bits + 20
    u_w = iv_rescale(u, work_bits)
    u2 = iv_mul(u_w, u_w, work_bits)
    u_max_int = max(abs(u_w.lo), abs(u_w.hi))
    u2_max_int = max(abs(u2.lo), abs(u2.hi))
    scale = 1 << work_bits

    pow_num = u_max_int
    n_terms = 1
    target_err = 1 << 6
    while pow_num > target_err:
        pow_num = (pow_num * u2_max_int + scale - 1) // scale
        n_terms += 1

    # Horner evaluation of sum_{j=0}^{n_terms-1} (-1)^j * u2^j / (2j + 1).
    d_last = 2 * n_terms - 1
    if (n_terms - 1) & 1:
        acc = BinInterval(-div_ceil(scale, d_last), -div_floor(scale, d_last), work_bits)
    else:
        acc = BinInterval(div_floor(scale, d_last), div_ceil(scale, d_last), work_bits)
    for j in range(n_terms - 2, -1, -1):
        d = 2 * j + 1
        prod = iv_mul(u2, acc, work_bits)
        if j & 1:
            acc = BinInterval(
                prod.lo - div_ceil(scale, d),
                prod.hi - div_floor(scale, d),
                work_bits,
            )
        else:
            acc = BinInterval(
                prod.lo + div_floor(scale, d),
                prod.hi + div_ceil(scale, d),
                work_bits,
            )

    res = iv_mul(u_w, acc, work_bits)
    # Alternating series bound: |R_N| <= |u|^(2N+1) / (2N + 1).
    tail_ulps = div_ceil(pow_num, 2 * n_terms + 1) + 1
    return iv_rescale(BinInterval(res.lo - tail_ulps, res.hi + tail_ulps, work_bits), bits)


def atan_interval(x: BinInterval, bits: int) -> BinInterval:
    """Return a rigorous ``BinInterval`` enclosing ``atan(x)`` for any real ``x``."""
    if _native_bits(bits):
        tx = _native_iv(x)
        if tx is not None:
            native = _native_interval("atan_interval", tx, bits)
            if native is not None:
                return native
    if bits < 0:
        raise ValueError("bits must be non-negative")
    work_bits = bits + 28
    u = iv_rescale(x, work_bits)
    one = iv_from_int(1, work_bits)

    # Repeated exact half-angle reduction: atan(u) = 2 * atan(u / (1 + sqrt(1 + u^2))).
    # Works uniformly for ALL real u (including intervals straddling 0 or 1!).
    bisections = 0
    while max(abs(u.lo), abs(u.hi)) > (1 << (work_bits - 2)):  # |u| > 1/4
        u2 = iv_mul(u, u, work_bits)
        square = iv_add(one, u2, work_bits)
        if square.lo <= 0 or bisections == _MAX_REDUCTION_STEPS:
            # u * u of an enclosure across zero reaches -|u.lo u.hi|: when 1 + u^2 reaches 0 the
            # denominator's lower end is 1 and u never shrinks, as the kernels find too.
            return _hull_of_ends(atan_interval, x, bits)
        denom = iv_add(one, iv_sqrt(square, work_bits), work_bits)
        u = iv_div(u, denom, work_bits)
        bisections += 1

    res = _atan_small(u, work_bits)
    if bisections > 0:
        res = BinInterval(res.lo << bisections, res.hi << bisections, work_bits)
    return iv_rescale(res, bits)


def _sin_cos_small(r: BinInterval, bits: int) -> tuple[BinInterval, BinInterval]:
    """Rigorous (sin(r), cos(r)) for |r| <= 1 via Taylor series with strict tail."""
    work_bits = bits + 24
    r_w = iv_rescale(r, work_bits)
    r2 = iv_mul(r_w, r_w, work_bits)

    # For |r| <= 1, |R_N| <= 1 / (2N)!; find N with (2N)! > 2**(work_bits + 4).
    n = 4
    fact = 40320  # 8!
    target = 1 << (work_bits + 4)
    while fact <= target:
        n += 1
        fact *= (2 * n - 1) * (2 * n)

    # sin(r) = r * sum_{j=0}^{n-1} (-1)^j r^(2j) / (2j+1)!
    # cos(r) = sum_{j=0}^{n-1} (-1)^j r^(2j) / (2j)!
    # Compute factorials up to (2n)! once.
    facts = [1] * (2 * n + 2)
    for k in range(1, 2 * n + 2):
        facts[k] = facts[k - 1] * k

    scale = 1 << work_bits
    f_sin_last = facts[2 * n - 1]
    f_cos_last = facts[2 * n - 2]
    if (n - 1) & 1:
        sin_acc = BinInterval(-div_ceil(scale, f_sin_last), -div_floor(scale, f_sin_last), work_bits)
        cos_acc = BinInterval(-div_ceil(scale, f_cos_last), -div_floor(scale, f_cos_last), work_bits)
    else:
        sin_acc = BinInterval(div_floor(scale, f_sin_last), div_ceil(scale, f_sin_last), work_bits)
        cos_acc = BinInterval(div_floor(scale, f_cos_last), div_ceil(scale, f_cos_last), work_bits)
    for j in range(n - 2, -1, -1):
        fs = facts[2 * j + 1]
        fc = facts[2 * j]
        ps = iv_mul(r2, sin_acc, work_bits)
        pc = iv_mul(r2, cos_acc, work_bits)
        if j & 1:
            sin_acc = BinInterval(ps.lo - div_ceil(scale, fs), ps.hi - div_floor(scale, fs), work_bits)
            cos_acc = BinInterval(pc.lo - div_ceil(scale, fc), pc.hi - div_floor(scale, fc), work_bits)
        else:
            sin_acc = BinInterval(ps.lo + div_floor(scale, fs), ps.hi + div_ceil(scale, fs), work_bits)
            cos_acc = BinInterval(pc.lo + div_floor(scale, fc), pc.hi + div_ceil(scale, fc), work_bits)

    sin_iv = iv_mul(r_w, sin_acc, work_bits)
    cos_iv = cos_acc

    # Tail bounds: |R_sin| <= 1 / (2n+1)!, |R_cos| <= 1 / (2n)!.
    err_sin = div_ceil(1 << work_bits, facts[2 * n + 1]) + 1
    err_cos = div_ceil(1 << work_bits, facts[2 * n]) + 1
    sin_out = BinInterval(sin_iv.lo - err_sin, sin_iv.hi + err_sin, work_bits)
    cos_out = BinInterval(cos_iv.lo - err_cos, cos_iv.hi + err_cos, work_bits)
    # Clamp strictly to [-1, 1] since |sin|, |cos| <= 1 always.
    lo_clamp = -(1 << work_bits)
    hi_clamp = 1 << work_bits
    sin_clamped = BinInterval(max(lo_clamp, sin_out.lo), min(hi_clamp, sin_out.hi), work_bits)
    cos_clamped = BinInterval(max(lo_clamp, cos_out.lo), min(hi_clamp, cos_out.hi), work_bits)
    return iv_rescale(sin_clamped, bits), iv_rescale(cos_clamped, bits)


def sin_cos_interval(x: BinInterval, bits: int) -> tuple[BinInterval, BinInterval]:
    """Return rigorous ``(sin(x), cos(x))`` intervals for any real ``x``."""
    if _native_bits(bits):
        tx = _native_iv(x)
        if tx is not None:
            out = _backend.call_native("sin_cos_interval", tx, bits)
            if out is not None:
                return BinInterval(*out[0]), BinInterval(*out[1])
    if bits < 0:
        raise ValueError("bits must be non-negative")
    # Allocate extra bits for large |x| to prevent range-reduction precision loss.
    mag_bits = max(abs(x.lo), abs(x.hi)).bit_length() - x.bits
    work_bits = bits + max(0, mag_bits) + 40
    pi_iv = pi_interval(work_bits)
    # pi / 2 has exact bit shift (scale + 1).
    half_pi = BinInterval(pi_iv.lo, pi_iv.hi, pi_iv.bits + 1)
    half_pi_w = iv_rescale(half_pi, work_bits)

    # Nearest integer q to midpoint(x) / (pi / 2).
    mid_num = x.lo + x.hi
    mid_bits = x.bits + 1
    hp_mid = (half_pi_w.lo + half_pi_w.hi) >> 1
    shift = work_bits - mid_bits
    if shift >= 0:
        scaled_mid = mid_num << shift
        q = (scaled_mid + (hp_mid >> 1)) // hp_mid
    else:
        den_s = hp_mid << (-shift)
        q = (mid_num + (den_s >> 1)) // den_s

    r = iv_sub(x, iv_mul(iv_from_int(q, work_bits), half_pi_w, work_bits), work_bits)
    # If wide interval makes |r| > 1, halve repeatedly using double-angle formulas.
    halvings = 0
    while max(abs(r.lo), abs(r.hi)) > (1 << work_bits):
        r = BinInterval(r.lo >> 1, -((-r.hi) >> 1), work_bits)
        halvings += 1

    s_iv, c_iv = _sin_cos_small(r, work_bits)
    two = iv_from_int(2, work_bits)
    for _ in range(halvings):
        # sin(2t) = 2 sin(t) cos(t), cos(2t) = cos^2(t) - sin^2(t).
        s_new = iv_mul(two, iv_mul(s_iv, c_iv, work_bits), work_bits)
        c_new = iv_sub(iv_mul(c_iv, c_iv, work_bits), iv_mul(s_iv, s_iv, work_bits), work_bits)
        s_iv, c_iv = s_new, c_new

    quad = q & 3
    if quad == 0:
        res_s, res_c = s_iv, c_iv
    elif quad == 1:
        res_s, res_c = c_iv, iv_neg(s_iv)
    elif quad == 2:
        res_s, res_c = iv_neg(s_iv), iv_neg(c_iv)
    else:
        res_s, res_c = iv_neg(c_iv), s_iv
    return iv_rescale(res_s, bits), iv_rescale(res_c, bits)


def sin_interval(x: BinInterval, bits: int) -> BinInterval:
    """Return a rigorous ``BinInterval`` enclosing ``sin(x)``."""
    return sin_cos_interval(x, bits)[0]


def cos_interval(x: BinInterval, bits: int) -> BinInterval:
    """Return a rigorous ``BinInterval`` enclosing ``cos(x)``."""
    return sin_cos_interval(x, bits)[1]


def tan_interval(x: BinInterval, bits: int) -> BinInterval:
    """Return a rigorous ``BinInterval`` enclosing ``tan(x) = sin(x) / cos(x)``."""
    s_iv, c_iv = sin_cos_interval(x, bits + 16)
    return iv_div(s_iv, c_iv, bits)


def pow_real_interval(x: BinInterval, y: BinInterval, bits: int) -> BinInterval:
    """Return a rigorous ``BinInterval`` enclosing ``x**y = exp(y * ln(x))`` for ``x > 0``."""
    if _native_bits(bits):
        tx, ty = _native_iv(x), _native_iv(y)
        if tx is not None and ty is not None:
            native = _native_interval("pow_real_interval", tx, ty, bits)
            if native is not None:
                return native
    if x.lo <= 0:
        raise ValueError("real power x**y requires x > 0")
    work_bits = bits + 32
    ln_x = ln_interval(x, work_bits)
    prod = iv_mul(y, ln_x, work_bits)
    return exp_interval(prod, bits)
