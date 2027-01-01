"""Elementary functions of an interval, at any precision and with integers alone.

Every function returns the optimal enclosure: the narrowest ``BinInterval`` at scale ``bits``
that holds the function on the whole interval. ``ceexp.compute._elementary`` computes it, and
``exp_interval`` lives in ``ceexp.compute.constants``. An end past ``2**128`` keeps ``bits + 128``
significant bits. When the optional Rust kernels of ``ceexp-core`` are active, they compute the
same enclosures (see ``ceexp.compute.constants``).
"""

from __future__ import annotations

from ceexp import _backend
from ceexp.compute import _elementary
from ceexp.compute.interval_ops import _I64_MAX, BinInterval, _native_interval, _native_iv

__all__ = [
    "atan_interval",
    "cos_interval",
    "ln_interval",
    "pow_real_interval",
    "sin_cos_interval",
    "sin_interval",
    "tan_interval",
]


def _check(bits: int) -> None:
    if bits < 0:
        raise ValueError("bits must be non-negative")


def ln_interval(x: BinInterval, bits: int) -> BinInterval:
    """Return the optimal enclosure of ``ln(x)`` at scale ``bits``, for ``x > 0``."""
    native = _native_interval("ln_interval", bits, x)
    if native is not None:
        return native
    _check(bits)
    if x.lo <= 0:
        raise ValueError("ln(x) requires strictly positive interval (lo > 0)")
    return BinInterval(*_elementary.ln(x.lo, x.hi, x.bits, bits), bits)


def atan_interval(x: BinInterval, bits: int) -> BinInterval:
    """Return the optimal enclosure of ``atan(x)`` at scale ``bits``."""
    native = _native_interval("atan_interval", bits, x)
    if native is not None:
        return native
    _check(bits)
    return BinInterval(*_elementary.atan(x.lo, x.hi, x.bits, bits), bits)


def sin_cos_interval(x: BinInterval, bits: int) -> tuple[BinInterval, BinInterval]:
    """Return the optimal enclosures of ``sin(x)`` and ``cos(x)`` at scale ``bits``, from one evaluation."""
    ends = _native_iv(x) if type(bits) is int and 0 <= bits <= _I64_MAX else None
    native = None if ends is None else _backend.call_native("sin_cos_interval", ends, bits)
    if native is not None:
        return BinInterval(*native[0]), BinInterval(*native[1])
    _check(bits)
    sin, cos = _elementary.sin_cos(x.lo, x.hi, x.bits, bits)
    return BinInterval(*sin, bits), BinInterval(*cos, bits)


def sin_interval(x: BinInterval, bits: int) -> BinInterval:
    """Return the optimal enclosure of ``sin(x)`` at scale ``bits``."""
    return sin_cos_interval(x, bits)[0]


def cos_interval(x: BinInterval, bits: int) -> BinInterval:
    """Return the optimal enclosure of ``cos(x)`` at scale ``bits``."""
    return sin_cos_interval(x, bits)[1]


def tan_interval(x: BinInterval, bits: int) -> BinInterval:
    """Return the optimal enclosure of ``tan(x)`` at scale ``bits``. ``ZeroDivisionError`` if ``x`` holds a pole."""
    native = _native_interval("tan_interval", bits, x)
    if native is not None:
        return native
    _check(bits)
    return BinInterval(*_elementary.tan(x.lo, x.hi, x.bits, bits), bits)


def pow_real_interval(x: BinInterval, y: BinInterval, bits: int) -> BinInterval:
    """Return the optimal enclosure of ``x**y`` at scale ``bits``, for ``x > 0``."""
    exponent = _native_iv(y)
    native = None if exponent is None else _native_interval("pow_real_interval", bits, x, exponent)
    if native is not None:
        return native
    if x.lo <= 0:
        raise ValueError("real power x**y requires x > 0")
    _check(bits)
    return BinInterval(*_elementary.power(x.lo, x.hi, x.bits, y.lo, y.hi, y.bits, bits), bits)
