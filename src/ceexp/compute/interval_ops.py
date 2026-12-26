"""Rigorous arbitrary-precision binary interval arithmetic over exact integers.

Every real number x is enclosed by a ``BinInterval(lo, hi, bits)`` satisfying::

    lo * 2**(-bits) <= x <= hi * 2**(-bits),    lo <= hi

All rounding is directed (floor for lower bounds, ceil for upper bounds) using
exact Python integer arithmetic (no IEEE-754 float64 is ever invoked).

When the optional Rust kernels of ``ceexp-core`` are active, the multiplicative
operations on large operands run natively and return the same values.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import isqrt

from ceexp import _backend
from ceexp.constant import int_to_digits

__all__ = [
    "BinInterval",
    "div_ceil",
    "div_floor",
    "iroot_ceil",
    "iroot_floor",
    "iv_abs",
    "iv_add",
    "iv_div",
    "iv_div_pos_int",
    "iv_from_int",
    "iv_from_rational",
    "iv_mul",
    "iv_neg",
    "iv_nth_root",
    "iv_pow_int",
    "iv_rescale",
    "iv_sqrt",
    "iv_sub",
    "iv_to_decimal_bounds",
    "iv_to_decimal_enclosure",
    "iv_to_decimal_rounded",
    "rshift_ceil",
    "rshift_floor",
]

# The Rust kernels of ceexp-core (contract version 14) compute the same values as the
# code below. A call goes to them when the Rust backend is active, every argument is an
# exact int (not bool) of the native domain, and the operation is large enough for the
# native kernel to be faster. The sizes were measured (docs/native/contract.md): they
# change speed, never a result. If a native kernel raises, the Python code runs
# instead, so exceptions and their messages stay those of Python. Additions,
# subtractions, negation, absolute value, rescaling, shifts and division by a small
# integer always stay in Python: crossing into Rust costs more than they do.
# iv_to_decimal_enclosure (4.2.0) stays in Python too: its Rust kernel in ceexp-core has
# no twin in contract 14.
_NATIVE_MIN_BITS = 2048  # products, rational enclosures, integer quotients
_NATIVE_MIN_BITS_DIV = 1024  # interval quotients
_NATIVE_MIN_BITS_SQRT = 1024  # square roots
_NATIVE_MIN_BITS_ROOT = 256  # roots of degree >= 3 and integer powers
_NATIVE_MIN_DIGITS = 600  # decimal output
_I64_MAX = (1 << 63) - 1


def _native_iv(iv: object) -> tuple[int, int, int] | None:
    """``iv`` as a native tuple when it is a ``BinInterval`` of exact ints, else None."""
    if type(iv) is not BinInterval:
        return None
    lo, hi, bits = iv.lo, iv.hi, iv.bits
    if type(lo) is int and type(hi) is int and type(bits) is int and bits <= _I64_MAX:
        return (lo, hi, bits)
    return None


def _native_bits(bits: object) -> bool:
    """Whether ``bits`` is an exact int precision that a native kernel accepts."""
    return type(bits) is int and 0 <= bits <= _I64_MAX


def rshift_floor(n: int, shift: int) -> int:
    """Return floor(n / 2**shift) exactly for shift >= 0."""
    if shift < 0:
        raise ValueError("shift must be non-negative")
    return n >> shift


def rshift_ceil(n: int, shift: int) -> int:
    """Return ceil(n / 2**shift) exactly for shift >= 0."""
    if shift < 0:
        raise ValueError("shift must be non-negative")
    return -((-n) >> shift)


def _big_quotient(num: object, den: object) -> bool:
    return (
        type(num) is int
        and type(den) is int
        and num.bit_length() >= _NATIVE_MIN_BITS
        and den.bit_length() >= _NATIVE_MIN_BITS
    )


def div_floor(num: int, den: int) -> int:
    """Return floor(num / den) exactly for den != 0."""
    if _big_quotient(num, den):
        q: int | None = _backend.call_native("div_floor", num, den)
        if q is not None:
            return q
    return _div_floor(num, den)


def _div_floor(num: int, den: int) -> int:
    if den == 0:
        raise ZeroDivisionError("division by zero in interval arithmetic")
    return num // den


def div_ceil(num: int, den: int) -> int:
    """Return ceil(num / den) exactly for den != 0."""
    if _big_quotient(num, den):
        q: int | None = _backend.call_native("div_ceil", num, den)
        if q is not None:
            return q
    return _div_ceil(num, den)


def _div_ceil(num: int, den: int) -> int:
    if den == 0:
        raise ZeroDivisionError("division by zero in interval arithmetic")
    return -((-num) // den)


def _big_root(n: object, k: object) -> bool:
    if type(n) is not int or type(k) is not int or not 2 <= k <= _I64_MAX:
        return False
    return n.bit_length() >= (_NATIVE_MIN_BITS if k == 2 else _NATIVE_MIN_BITS_ROOT)


def iroot_floor(n: int, k: int) -> int:
    """Return floor(n**(1/k)) exactly for n >= 0 and k >= 1."""
    if _big_root(n, k):
        r: int | None = _backend.call_native("iroot_floor", n, k)
        if r is not None:
            return r
    return _iroot_floor(n, k)


def _iroot_floor(n: int, k: int) -> int:
    if n < 0:
        raise ValueError("iroot_floor requires n >= 0")
    if k < 1:
        raise ValueError("root degree k must be >= 1")
    if k == 1 or n < 2:
        return n
    if k >= n.bit_length():
        # 2 <= n < 2**k, so 1 <= n**(1/k) < 2.
        return 1
    if k == 2:
        return isqrt(n)
    # Initial upper estimate 2**ceil(bit_length / k) guarantees monotone Newton descent.
    x = 1 << ((n.bit_length() + k - 1) // k)
    k1 = k - 1
    while True:
        y = (k1 * x + n // (x**k1)) // k
        if y >= x:
            break
        x = y
    while (x + 1) ** k <= n:
        x += 1
    while x**k > n:
        x -= 1
    return x


def iroot_ceil(n: int, k: int) -> int:
    """Return ceil(n**(1/k)) exactly for n >= 0 and k >= 1."""
    if _big_root(n, k):
        r: int | None = _backend.call_native("iroot_ceil", n, k)
        if r is not None:
            return r
    return _iroot_ceil(n, k)


def _iroot_ceil(n: int, k: int) -> int:
    r = _iroot_floor(n, k)
    return r if r**k == n else r + 1


@dataclass(frozen=True, slots=True)
class BinInterval:
    """Closed dyadic interval ``[lo * 2**(-bits), hi * 2**(-bits)]``."""

    lo: int
    hi: int
    bits: int

    def __post_init__(self) -> None:
        if self.bits < 0:
            raise ValueError("bits must be non-negative")
        if self.lo > self.hi:
            raise ValueError(f"invalid interval: lo={self.lo} > hi={self.hi}")

    @property
    def width_ulps(self) -> int:
        """Return ``hi - lo`` in units of ``2**(-bits)``."""
        return self.hi - self.lo

    def contains_zero(self) -> bool:
        """Return True iff 0 lies in the closed interval."""
        return self.lo <= 0 <= self.hi


def iv_from_int(n: int, bits: int) -> BinInterval:
    """Exact enclosure of integer ``n`` at precision ``bits``."""
    scaled = n << bits
    return BinInterval(scaled, scaled, bits)


def iv_from_rational(num: int, den: int, bits: int) -> BinInterval:
    """Rigorous enclosure of ``num / den`` at precision ``bits``."""
    if (
        type(bits) is int
        and _NATIVE_MIN_BITS <= bits <= _I64_MAX
        and type(num) is int
        and type(den) is int
    ):
        out = _backend.call_native("iv_from_rational", num, den, bits)
        if out is not None:
            return BinInterval(*out)
    if den == 0:
        raise ZeroDivisionError("denominator must be non-zero")
    if den < 0:
        num = -num
        den = -den
    # One quotient with its remainder: the ceiling is the floor plus one unless it is exact (#506).
    q, r = divmod(num << bits, den)
    return BinInterval(q, q + 1 if r else q, bits)


def iv_rescale(iv: BinInterval, bits: int) -> BinInterval:
    """Outward-rounded rescaling of ``iv`` to ``bits`` fractional bits."""
    if bits == iv.bits:
        return iv
    if bits > iv.bits:
        d = bits - iv.bits
        return BinInterval(iv.lo << d, iv.hi << d, bits)
    d = iv.bits - bits
    return BinInterval(rshift_floor(iv.lo, d), rshift_ceil(iv.hi, d), bits)


def iv_neg(iv: BinInterval) -> BinInterval:
    """Exact negation ``[-hi, -lo]``."""
    return BinInterval(-iv.hi, -iv.lo, iv.bits)


def iv_abs(iv: BinInterval) -> BinInterval:
    """Exact absolute value enclosure."""
    if iv.lo >= 0:
        return iv
    if iv.hi <= 0:
        return BinInterval(-iv.hi, -iv.lo, iv.bits)
    return BinInterval(0, max(-iv.lo, iv.hi), iv.bits)


def iv_add(a: BinInterval, b: BinInterval, bits: int) -> BinInterval:
    """Outward-rounded sum ``a + b`` at precision ``bits``."""
    a_r = iv_rescale(a, bits)
    b_r = iv_rescale(b, bits)
    return BinInterval(a_r.lo + b_r.lo, a_r.hi + b_r.hi, bits)


def iv_sub(a: BinInterval, b: BinInterval, bits: int) -> BinInterval:
    """Outward-rounded difference ``a - b`` at precision ``bits``."""
    a_r = iv_rescale(a, bits)
    b_r = iv_rescale(b, bits)
    return BinInterval(a_r.lo - b_r.hi, a_r.hi - b_r.lo, bits)


def iv_mul(a: BinInterval, b: BinInterval, bits: int) -> BinInterval:
    """Outward-rounded product ``a * b`` at precision ``bits``."""
    if type(bits) is int and _NATIVE_MIN_BITS <= bits <= _I64_MAX:
        ta, tb = _native_iv(a), _native_iv(b)
        if ta is not None and tb is not None and min(ta[2], tb[2]) >= _NATIVE_MIN_BITS:
            out = _backend.call_native("iv_mul", ta, tb, bits)
            if out is not None:
                return BinInterval(*out)
    products = (a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi)
    p_lo = min(products)
    p_hi = max(products)
    total_bits = a.bits + b.bits
    if total_bits >= bits:
        shift = total_bits - bits
        return BinInterval(rshift_floor(p_lo, shift), rshift_ceil(p_hi, shift), bits)
    shift = bits - total_bits
    return BinInterval(p_lo << shift, p_hi << shift, bits)


def iv_div(a: BinInterval, b: BinInterval, bits: int) -> BinInterval:
    """Outward-rounded quotient ``a / b`` at precision ``bits``."""
    if type(bits) is int and _NATIVE_MIN_BITS_DIV <= bits <= _I64_MAX:
        ta, tb = _native_iv(a), _native_iv(b)
        if ta is not None and tb is not None and tb[2] >= _NATIVE_MIN_BITS_DIV:
            out = _backend.call_native("iv_div", ta, tb, bits)
            if out is not None:
                return BinInterval(*out)
    if b.contains_zero():
        raise ZeroDivisionError("interval divisor contains zero")
    # Value is (a_scaled / b_scaled) * 2**(b.bits - a.bits); scale by 2**bits.
    net_shift = bits + b.bits - a.bits
    if net_shift >= 0:
        a_lo = a.lo << net_shift
        a_hi = a.hi << net_shift
        d_lo = b.lo
        d_hi = b.hi
    else:
        a_lo = a.lo
        a_hi = a.hi
        d_lo = b.lo << (-net_shift)
        d_hi = b.hi << (-net_shift)
    # Since 0 is not in [d_lo, d_hi], a negative divisor's sign goes to the dividend:
    # a / d = (-a) / (-d). Then 0 < d_lo <= d_hi, the quotient decreases in d where the dividend
    # is positive and increases where it is negative, and only two of the four corners can be
    # the extremes: a_lo / d_lo or a_lo / d_hi below, a_hi / d_lo or a_hi / d_hi above. Floor and
    # ceiling keep the order, so these two quotients give the endpoints that the least floor and
    # the greatest ceiling of all four gave, with two divisions instead of eight (#506), as the
    # kernels of ceexp-core already do.
    if d_hi < 0:
        a_lo, a_hi = -a_hi, -a_lo
        d_lo, d_hi = -d_hi, -d_lo
    lo = a_lo // (d_lo if a_lo < 0 else d_hi)
    hi = -(-a_hi // (d_lo if a_hi > 0 else d_hi))
    return BinInterval(lo, hi, bits)


def iv_div_pos_int(a: BinInterval, d: int) -> BinInterval:
    """Fast exact outward-rounded division of ``a`` by positive integer ``d``."""
    if d <= 0:
        raise ValueError("d must be positive")
    return BinInterval(_div_floor(a.lo, d), _div_ceil(a.hi, d), a.bits)


def iv_sqrt(a: BinInterval, bits: int) -> BinInterval:
    """Outward-rounded square root of a non-negative interval."""
    if type(bits) is int and _NATIVE_MIN_BITS_SQRT <= bits <= _I64_MAX:
        ta = _native_iv(a)
        if ta is not None:
            out = _backend.call_native("iv_sqrt", ta, bits)
            if out is not None:
                return BinInterval(*out)
    if a.lo < 0:
        raise ValueError("sqrt of interval containing negative values")
    # Want lo_s * 2**(-bits) <= sqrt(a.lo * 2**(-a.bits))
    # <=> lo_s <= sqrt(a.lo * 2**(2*bits - a.bits)).
    shift = 2 * bits - a.bits
    if shift >= 0:
        s_lo = a.lo << shift
        s_hi = a.hi << shift
    else:
        k = -shift
        s_lo = rshift_floor(a.lo, k)
        s_hi = rshift_ceil(a.hi, k)
    return BinInterval(_iroot_floor(s_lo, 2), _iroot_ceil(s_hi, 2), bits)


def iv_nth_root(a: BinInterval, n: int, bits: int) -> BinInterval:
    """Outward-rounded real n-th root of interval ``a`` (n >= 1)."""
    if (
        type(bits) is int
        and _NATIVE_MIN_BITS_ROOT <= bits <= _I64_MAX
        and type(n) is int
        and 3 <= n <= _I64_MAX
    ):
        ta = _native_iv(a)
        if ta is not None:
            out = _backend.call_native("iv_nth_root", ta, n, bits)
            if out is not None:
                return BinInterval(*out)
    if n < 1:
        raise ValueError("root degree n must be >= 1")
    if n == 1:
        return iv_rescale(a, bits)
    if n == 2:
        return iv_sqrt(a, bits)
    if n % 2 == 0 and a.lo < 0:
        raise ValueError("even root of interval containing negative values")
    shift = n * bits - a.bits

    def _root_signed(val: int, upper: bool) -> int:
        if val == 0:
            return 0
        neg = val < 0
        mag = -val if neg else val
        if shift >= 0:
            scaled = mag << shift
        else:
            k = -shift
            # For negative values, upper bound corresponds to smaller magnitude.
            need_ceil = (not upper) if neg else upper
            scaled = rshift_ceil(mag, k) if need_ceil else rshift_floor(mag, k)
        if neg:
            r = _iroot_floor(scaled, n) if upper else _iroot_ceil(scaled, n)
            return -r
        return _iroot_ceil(scaled, n) if upper else _iroot_floor(scaled, n)

    return BinInterval(_root_signed(a.lo, False), _root_signed(a.hi, True), bits)


def iv_pow_int(a: BinInterval, exp: int, bits: int) -> BinInterval:
    """Outward-rounded integer power ``a**exp`` at precision ``bits``."""
    if (
        type(bits) is int
        and _NATIVE_MIN_BITS_ROOT <= bits <= _I64_MAX
        and type(exp) is int
        and exp != 0
        and -_I64_MAX - 1 <= exp <= _I64_MAX
    ):
        ta = _native_iv(a)
        if ta is not None:
            out = _backend.call_native("iv_pow_int", ta, exp, bits)
            if out is not None:
                return BinInterval(*out)
    if exp == 0:
        return iv_from_int(1, bits)
    if exp < 0:
        pos = iv_pow_int(a, -exp, bits + 16)
        return iv_div(iv_from_int(1, bits + 16), pos, bits)
    # Work with extra guard bits to avoid intermediate rounding drift.
    work_bits = bits + exp.bit_length() + 16
    if exp % 2 == 0 and a.contains_zero():
        mag = max(-a.lo, a.hi)
        base = BinInterval(0, mag, a.bits)
    else:
        base = a
    acc = iv_from_int(1, work_bits)
    cur = iv_rescale(base, work_bits)
    e = exp
    while e > 0:
        if e & 1:
            acc = iv_mul(acc, cur, work_bits)
        e >>= 1
        if e > 0:
            cur = iv_mul(cur, cur, work_bits)
    return iv_rescale(acc, bits)


def _format_scaled_decimal(scaled_int: int, digits: int) -> str:
    """Format ``scaled_int * 10**(-digits)`` as a decimal string (unlimited length)."""
    neg = scaled_int < 0
    mag = -scaled_int if neg else scaled_int
    s = int_to_digits(mag)
    if digits == 0:
        return f"-{s}" if neg else s
    if len(s) <= digits:
        s = "0" * (digits - len(s) + 1) + s
    int_part = s[:-digits]
    frac_part = s[-digits:]
    prefix = "-" if neg else ""
    return f"{prefix}{int_part}.{frac_part}"


def _scaled_endpoints(iv: BinInterval, digits: int) -> tuple[int, int, int]:
    """``(m_lo, m_hi, shift)`` with ``iv.lo * 10**digits / 2**iv.bits = m_lo / 2**shift``,
    and the same for ``iv.hi`` and ``m_hi`` (#433).

    ``10**digits / 2**bits`` is ``5**digits / 2**(bits - digits)``: the power of two of
    ``10**digits`` cancels against the denominator, so ``5**digits``, of 2.32 bits per
    place instead of 3.32, is the only factor, and from ``bits <= digits`` on the scaled
    endpoints are integers (``shift`` 0). ``m_hi`` is ``m_lo`` plus the width of ``iv``
    times ``5**digits``, a short product for the narrow intervals of a refinement.
    """
    five = 5**digits
    m_lo = iv.lo * five
    m_hi = m_lo + (iv.hi - iv.lo) * five
    shift = iv.bits - digits
    if shift < 0:
        return m_lo << -shift, m_hi << -shift, 0
    return m_lo, m_hi, shift


def _format_pair(lo: int, hi: int, digits: int) -> tuple[str, str, bool]:
    """The texts of two scaled endpoints and whether they agree; one text when they do."""
    lo_str = _format_scaled_decimal(lo, digits)
    if lo == hi:
        return lo_str, lo_str, True
    return lo_str, _format_scaled_decimal(hi, digits), False


def iv_to_decimal_bounds(iv: BinInterval, digits: int) -> tuple[str, str, bool]:
    """Truncate the endpoints of ``iv`` toward zero at ``digits`` decimal places.

    Returns ``(lo_str, hi_str, exact_match)``. When ``iv`` does not hold zero in
    its interior, the two texts are the endpoints truncated toward zero: the
    floor of both when ``iv.lo >= 0``, the ceiling of both when ``iv.hi <= 0``.
    ``exact_match`` is True when they agree, and then every real in ``iv`` has
    exactly the digits ``lo_str`` under truncation.

    The two texts are digits, not an enclosure: ``[1/8, 1/8]`` at two places
    gives ``("0.12", "0.12", True)``, while the smallest decimal interval that
    holds it is ``[0.12, 0.13]``, from ``iv_to_decimal_enclosure``. When ``iv.lo < 0 < iv.hi``, the texts are the floor of
    ``iv.lo`` and the ceiling of ``iv.hi``, which do enclose ``iv``, and
    ``exact_match`` is False.
    """
    if type(digits) is int and _NATIVE_MIN_DIGITS <= digits <= _I64_MAX:
        t = _native_iv(iv)
        if t is not None:
            out: tuple[str, str, bool] | None = _backend.call_native("iv_to_decimal_bounds", t, digits)
            if out is not None:
                return out
    if digits < 0:
        raise ValueError("digits must be non-negative")
    m_lo, m_hi, shift = _scaled_endpoints(iv, digits)
    # Truncation is monotone, so when iv.lo >= 0 every x in [lo, hi] has
    # floor(lo * 10**digits) <= floor(x * 10**digits) <= floor(hi * 10**digits),
    # and equal floors of the endpoints fix the truncated digits of all of iv.
    if iv.lo >= 0:
        return _format_pair(m_lo >> shift, m_hi >> shift, digits)
    if iv.hi <= 0:
        # For negative values, truncate toward zero: ceil(x * 10**digits).
        return _format_pair(-(-m_lo >> shift), -(-m_hi >> shift), digits)
    lo_str = _format_scaled_decimal(m_lo >> shift, digits)
    hi_str = _format_scaled_decimal(-(-m_hi >> shift), digits)
    return lo_str, hi_str, False


def iv_to_decimal_enclosure(iv: BinInterval, digits: int) -> tuple[str, str]:
    """The smallest interval of decimals with ``digits`` places that holds ``iv``.

    Returns ``(lo_str, hi_str)``: the lower endpoint of ``iv`` rounded toward
    -infinity and the upper one toward +infinity, so every real ``x`` in ``iv``
    satisfies ``lo_str <= x <= hi_str`` whatever the signs, and no closer pair
    of decimals with ``digits`` places does: ``[1/8, 1/8]`` at two places gives
    ``("0.12", "0.13")`` and ``[-1/8, -1/8]`` gives ``("-0.13", "-0.12")``. The
    two texts agree only when ``iv`` is one decimal with ``digits`` places.

    These are the ``"floor"`` text of ``iv.lo`` and the ``"ceil"`` text of
    ``iv.hi`` from ``iv_to_decimal_rounded``. The texts of
    ``iv_to_decimal_bounds`` are digits truncated toward zero, not bounds. The
    conversion stays in Python on every backend.
    """
    if digits < 0:
        raise ValueError("digits must be non-negative")
    m_lo, m_hi, shift = _scaled_endpoints(iv, digits)
    lo_str, hi_str, _ = _format_pair(m_lo >> shift, -(-m_hi >> shift), digits)
    return lo_str, hi_str


def iv_to_decimal_rounded(
    iv: BinInterval, digits: int, rounding: str = "truncate"
) -> tuple[str, str, bool]:
    """Convert ``iv`` to certified decimal string under a chosen rounding mode.

    Returns ``(lo_str, hi_str, exact_match)``: each endpoint of ``iv`` rounded
    at ``digits`` places in the mode, and whether the two agree, in which case
    every real in ``iv`` rounds to ``lo_str``. Supported modes:
    - ``"truncate"``: toward zero, as ``iv_to_decimal_bounds`` (its texts are
      digits, not an enclosure).
    - ``"floor"``: toward -infinity.
    - ``"ceil"``: toward +infinity.
    - ``"nearest"``: round half-up (a tie goes toward +infinity); certified iff
      both endpoints round to the same scaled integer (i.e. interval does not
      straddle a half-way tie).

    The ``"floor"`` text of ``iv.lo`` and the ``"ceil"`` text of ``iv.hi`` are
    the smallest decimal interval with ``digits`` places that holds ``iv``, as
    ``iv_to_decimal_enclosure`` returns it.
    """
    if (
        type(digits) is int
        and _NATIVE_MIN_DIGITS <= digits <= _I64_MAX
        and type(rounding) is str
    ):
        t = _native_iv(iv)
        if t is not None:
            out: tuple[str, str, bool] | None = _backend.call_native(
                "iv_to_decimal_rounded", t, digits, rounding
            )
            if out is not None:
                return out
    if digits < 0:
        raise ValueError("digits must be non-negative")
    if rounding == "truncate":
        return iv_to_decimal_bounds(iv, digits)

    if rounding not in ("floor", "ceil", "nearest"):
        raise ValueError(f"unsupported rounding mode: {rounding!r}")
    m_lo, m_hi, shift = _scaled_endpoints(iv, digits)
    if rounding == "floor":
        return _format_pair(m_lo >> shift, m_hi >> shift, digits)
    if rounding == "ceil":
        return _format_pair(-(-m_lo >> shift), -(-m_hi >> shift), digits)
    # Half-up: floor(m / 2**shift + 1/2) = floor((m + 2**(shift - 1)) / 2**shift), and the
    # scaled endpoints are integers when shift is 0.
    half = 1 << shift >> 1
    return _format_pair((m_lo + half) >> shift, (m_hi + half) >> shift, digits)
