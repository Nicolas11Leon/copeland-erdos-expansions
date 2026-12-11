"""Exact streaming generators for irrational digits and continued fractions.

All routines use pure integer arithmetic (zero IEEE-754 float64) and emit
terms lazily without recomputing prefixes from scratch.
"""

from __future__ import annotations

from collections.abc import Iterator
from math import isqrt

__all__ = [
    "iter_cf_e",
    "iter_cf_phi",
    "iter_cf_quadratic",
    "iter_sqrt_digits",
]


def iter_sqrt_digits(
    d: int, *, base: int = 10, include_integer_part: bool = False
) -> Iterator[int]:
    """Yield exact base-``base`` digits of ``sqrt(d)`` via integer digit-by-digit extraction.

    By default yields only fractional digits (e.g. for ``d=2, base=10``:
    ``4, 1, 4, 2, 1, 3, 5, 6, 2, 3, ...``). Set ``include_integer_part=True``
    to yield the integer part ``floor(sqrt(d))`` first.
    """
    if d < 0:
        raise ValueError("d must be non-negative")
    if base < 2:
        raise ValueError("base must be >= 2")

    q = isqrt(d)
    r = d - q * q
    if include_integer_part:
        yield q

    b2 = base * base
    while True:
        r *= b2
        two_bq = 2 * base * q
        if two_bq == 0:
            x = isqrt(r)
        else:
            x = r // two_bq
            if x >= base:
                x = base - 1
            while (two_bq + x) * x > r:
                x -= 1
        r -= (two_bq + x) * x
        q = base * q + x
        yield x


def iter_cf_quadratic(d: int) -> Iterator[int]:
    """Yield the exact continued fraction ``[a_0; a_1, a_2, ...]`` of ``sqrt(d)``.

    Uses Lagrange's exact integer recurrence ``(m_k, d_k, a_k)`` in O(1) per term.
    If ``d`` is a perfect square, yields only ``[isqrt(d)]`` and terminates.
    """
    if d < 0:
        raise ValueError("d must be non-negative")
    a0 = isqrt(d)
    yield a0
    if a0 * a0 == d:
        return
    m = 0
    den = 1
    a = a0
    while True:
        m = den * a - m
        den = (d - m * m) // den
        a = (a0 + m) // den
        yield a


def iter_cf_e() -> Iterator[int]:
    """Yield Euler's exact continued fraction of ``e``: ``[2; 1, 2, 1, 1, 4, 1, 1, 6, ...]``."""
    yield 2
    k = 1
    while True:
        yield 1
        yield 2 * k
        yield 1
        k += 1


def iter_cf_phi() -> Iterator[int]:
    """Yield the exact continued fraction of the golden ratio ``phi = [1; 1, 1, ...]``."""
    while True:
        yield 1
