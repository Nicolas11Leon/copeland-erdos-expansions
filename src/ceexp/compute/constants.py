"""Certified arbitrary-precision mathematical constants via pure-integer algorithms.

Every routine returns a rigorous ``BinInterval(lo, hi, bits)`` containing the
true mathematical value with zero reliance on IEEE-754 float64.

When the optional Rust kernels of ``ceexp-core`` are active, ``pi_interval``,
``e_interval``, ``ln2_interval`` and ``exp_interval`` run natively and return the same enclosures.
"""

from __future__ import annotations

from collections.abc import Callable
from fractions import Fraction

from ceexp import _backend
from ceexp.compute import _elementary, _splitting
from ceexp.compute.interval_ops import (
    BinInterval,
    _I64_MAX,
    _native_interval,
    div_ceil,
    div_floor,
)
from ceexp.zeta import zeta_interval

__all__ = [
    "e_interval",
    "exp_interval",
    "ln2_interval",
    "pi_interval",
    "zeta_bin_interval",
]

# 1 / pi = 12 * sum_{k>=0} (-1)^k (6k)! (A + B*k) / ((3k)! (k!)^3 C^(3k + 3/2)), by D. and G. Chudnovsky,
# where A = 13591409, B = 545140134, C = 640320, C^3 / 24 = 10939058860032000.
_CHUD_A = 13591409
_CHUD_B = 545140134
_CHUD_C3_OVER_24 = 10939058860032000

# The Rust kernels of ceexp-core (contract version 16) compute the same enclosures of pi, e and
# ln 2 and of the elementary functions. A call goes to them when the Rust backend is active, the
# precision is an exact int from 0 to 2**63 - 1 and the ends of the interval are exact ints. They
# are faster at every precision measured, from 0 bits on (docs/native/contract.md), so there is
# no size threshold. If a kernel raises, the Python code runs instead, so exceptions and their
# messages stay those of Python.


def _native_constant(name: str, bits: int) -> BinInterval | None:
    """The enclosure of the native kernel ``name`` at scale ``bits``, or None to run Python."""
    if type(bits) is not int or not 0 <= bits <= _I64_MAX:
        return None
    out = _backend.call_native(name, bits)
    return None if out is None else BinInterval(*out)


def _optimal(bits: int, value: Callable[[int], tuple[int, int]]) -> BinInterval:
    """The optimal enclosure of an irrational ``c`` at scale ``bits``, from the ``lo < 2**w c < hi`` of ``value(w)``."""
    if bits < 0:
        raise ValueError("bits must be non-negative")
    extra = 32
    while True:
        lo, hi = value(bits + extra)
        floor = int(lo >> extra)
        if floor == hi >> extra:
            return BinInterval(floor, floor + 1, bits)
        extra *= 2


def _number(n: int, w: int) -> int:
    """``n`` in the type that suits a sum of ``w`` bits."""
    if w >= _elementary.MPZ_BITS and _backend.gmpy2 is not None:
        n = _backend.gmpy2.mpz(n)
    return n


def _chudnovsky_bs(a: int, b: int) -> tuple[int, int, int]:
    """``(P, Q, T)`` of the terms ``[a, b)`` by binary splitting: their sum is ``T / Q`` over the term before ``a``."""
    if b - a == 1:
        p = (6 * a - 5) * (2 * a - 1) * (6 * a - 1) if a else 1
        q = a * a * a * _CHUD_C3_OVER_24 if a else 1
        t = p * (_CHUD_A + _CHUD_B * a)
        return p, q, -t if a & 1 else t
    m = (a + b) // 2
    p1, q1, t1 = _chudnovsky_bs(a, m)
    p2, q2, t2 = _chudnovsky_bs(m, b)
    return p1 * p2, q1 * q2, t1 * q2 + p1 * t2


def _pi(w: int) -> tuple[int, int]:
    # The signs alternate and the term n is below (A + B n) 2**(-47.11 n): with these terms the sum is off by less than 2**(-w - 20) of its value.
    _, q, t = _chudnovsky_bs(_number(0, w), _number(w // 47 + 2, w))
    cut = max(0, q.bit_length() - w - 8)
    # pi = 426880 sqrt(10005) Q / T. The bits dropped from Q, T and the root change it by less than 1/16 of a unit.
    v = 426880 * _splitting.root(_number(10005, w) << 2 * w) * (q >> cut) // (t >> cut)
    return v - 1, v + 2


def _e(w: int) -> tuple[int, int]:
    v = _splitting.e(_number(1, w), w)
    return v, v + 2


def _ln2(w: int) -> tuple[int, int]:
    # ln 2 = 18 atanh(1/26) - 2 atanh(1/4801) + 8 atanh(1/8749), because (27/25)**9 (2400/2401) (4375/4374)**4 = 2.
    a, b, c = (_splitting.atanh_inverse(_number(q, w), w) for q in (26, 4801, 8749))
    v = 18 * a - 2 * b + 8 * c
    return v - 3, v + 39  # each one is short by less than 3/2


def pi_interval(bits: int) -> BinInterval:
    """Return the optimal enclosure of pi at scale ``bits``."""
    return _native_constant("pi_interval", bits) or _optimal(bits, _pi)


def e_interval(bits: int) -> BinInterval:
    """Return the optimal enclosure of Euler's number e at scale ``bits``."""
    return _native_constant("e_interval", bits) or _optimal(bits, _e)


def ln2_interval(bits: int) -> BinInterval:
    """Return the optimal enclosure of ln(2) at scale ``bits``."""
    return _native_constant("ln2_interval", bits) or _optimal(bits, _ln2)


def exp_interval(x: BinInterval, bits: int) -> BinInterval:
    """Return the optimal enclosure of ``exp(x)`` at scale ``bits`` (``ceexp.compute._elementary``)."""
    native = _native_interval("exp_interval", bits, x)
    if native is not None:
        return native
    if bits < 0:
        raise ValueError("bits must be non-negative")
    return BinInterval(*_elementary.exp(x.lo, x.hi, x.bits, bits), bits)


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
