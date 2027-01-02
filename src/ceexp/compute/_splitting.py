"""Long sums of rational terms by binary splitting: ``e**x`` and ``cos x`` at long precisions, and ``atanh(1/q)``.

A sum of ``n`` terms is that of its two halves, brought to a common denominator. Two numbers of the same length meet at
every level, so with a fast product a level takes about as long as one product of full length, and a series in fixed point
needs one of those for every few terms. ``docs/elementary_functions.md``, section 4.7, proves the bounds."""

from __future__ import annotations

from bisect import bisect_left
from math import isqrt

from ceexp import _backend

SHORT = 12  # an argument is halved until it is below 2**-SHORT
RATIO = 4  # a block of its bits ends at RATIO times the place where it starts
LEAF = 16  # a sum of this many terms or fewer is taken at once
FACTORS = 128  # and with numbers of one digit, of this many
GUARD = 16  # bits that every step keeps beyond those of the result
DIVIDE_E = 400, 1100  # below these bits, with int and with mpz, e takes one short division for each term instead
DIVIDE_ATANH = 700, 5500  # and each atanh(1/q)

Level = tuple[int, int, int]
Wave = tuple[int, int, int, int]  # (re, im, den, e), for (re + i im) / (den 2**e)


def levels(y: int, n: int, leaf: int) -> list[Level]:
    """``(k, y**k, y**(k + 1))`` for ``k = n >> 1, n >> 2, ...`` until a sum of ``n`` terms, halved as often, has no part with more
    than ``leaf``. All the parts of a level have one of those two lengths, and the second power is 0 where none has it."""
    out: list[Level] = []
    for i in range(((n - 1) // leaf).bit_length(), 0, -1):
        k = n >> i
        uneven = n & (1 << i) - 1
        if out:
            half, a, b = out[-1]
            a, b = (a * a, a * b if uneven else 0) if k == 2 * half else (a * b, b * b if uneven else 0)
        else:
            a = y**k
            b = a * y
        out.append((k, a, b))
    out.reverse()
    return out


def _log2_factorial(n: int) -> int:
    """At most ``log2(n!)``: ``n! >= (n / e)**n``, and ``64 log2 e < 93``."""
    return max(0, n * ((n**64).bit_length() - 94) >> 6)


def _size(k: int, turn: bool) -> int:
    """At most the bits of the denominator of the term ``k`` of a block."""
    return _log2_factorial(2 * k + 1 if turn else k)


def _terms(low: int, keep: int, turn: bool) -> int:
    """The terms of a block that count: the next one is below ``2**-(keep + 2)``."""
    return max(1, bisect_left(range(keep // max(1, low) + 2), keep + 2, key=lambda k: k * low + _size(k, turn)) - 1)


def _block(m: int, h: int, low: int, keep: int, turn: bool) -> tuple[int, int, int]:
    """``(q, b, c)``: ``b / (q 2**c)`` is the sum of ``y**k / k!`` for ``k >= 1``, or with ``turn`` that of ``(-y)**k / (2 k + 1)!``,
    where ``y = m / 2**h <= 2**-low`` and ``low > 0``. Off by less than ``2**-keep``."""
    n = _terms(low, keep, turn)
    powers = levels(m, n, LEAF)
    depth = len(powers)
    keep += depth + 3  # so that the units lost at all the nodes count less than half a unit together

    def node(a: int, b: int, level: int) -> tuple[int, int, int]:
        """The sum over ``(a, b]``, over the term ``a``: ``(q, t, c)`` for ``t / (q 2**c)``, with the bits that count in the end."""
        c = max(0, min(h * (b - a), keep - a * low - _size(b, turn)))
        if level == depth:
            q, t = 1, 0
            for k in range(b, a, -1):
                t = (q << h * (b - k)) + (-t * m if turn else t * m)
                q *= 2 * k * (2 * k + 1) if turn else k
            t *= m
            return q, (-t if turn else t) >> h * (b - a) - c, c
        mid = a + (b - a >> 1)
        q1, t1, c1 = node(a, mid, level + 1)
        q2, t2, c2 = node(mid, b, level + 1)
        k, even, odd = powers[level]
        y = even if mid - a == k else odd
        down = c2 + h * (mid - a) - c
        cut = max(0, down - t2.bit_length())  # the bits of y that do not reach a unit
        t2 = (y >> cut) * t2 >> down - cut
        t1 *= q2
        t1 = t1 << c - c1 if c >= c1 else t1 >> c1 - c
        return q1 * q2, t1 - t2 if turn and (mid - a) & 1 else t1 + t2, c

    return node(0, n, 0)


def wave(x: int, w: int, end: int, turn: bool) -> tuple[Wave, int]:
    """``e**(y / 2**w)``, or with ``turn`` ``e**(i y / 2**w)``, and the rest ``x - y < 2**(w - end)``, where ``y`` is the part of
    ``0 < x < 2**(w - SHORT)`` in the blocks of bits that start before the place ``end``, for ``SHORT < end <= w``.

    The value is the product of those of the blocks: the first ones have short numerators, and the others fewer terms. It is off
    by less than ``2**-(w + 6)``, and its real part is never above. The sine and the cosine are the two parts of ``e**(i y)``."""
    keep = w + GUARD
    re, im, den, e = 1, 0, 1, 0
    while (low := w - x.bit_length()) < end:
        h = min(RATIO * low, w)
        m = x >> w - h
        x -= m << w - h
        q, t, c = _block(m * m, 2 * h, 2 * low, keep, True) if turn else _block(m, h, low, keep, False)
        drop = c + q.bit_length() - keep
        one = q << c - drop if c >= drop else q >> drop - c
        a = one + (t >> drop if drop >= 0 else t << -drop)
        if turn:  # a is now sin(y) / y, over the same denominator as one
            b = a * m >> h
            a = root(one * one - b * b)
            re, im = re * a - im * b, re * b + im * a
        else:
            re *= a
        den *= q
        e += c - drop
        cut = max(0, re.bit_length() - keep)
        re >>= cut
        im >>= cut
        e -= cut
    return (re - (1 << GUARD // 2), im, den, e), x  # the part taken off is more than all the errors so far


def real(wave: Wave, cos: int, sin: int) -> int:
    """The real part of the value times ``cos + i sin``, rounded down."""
    re, im, den, e = wave
    v = re * cos - im * sin if sin else re * cos
    return (v >> e if e >= 0 else v << -e) // den


def root(x: int) -> int:
    """``isqrt(x)`` in the type of ``x``."""
    if type(x) is int:
        return isqrt(x)
    out: int = _backend.gmpy2.isqrt(x)
    return out


def _factorials(one: int, a: int, b: int) -> tuple[int, int]:
    """The product ``q`` of the numbers in ``(a, b]``, and the sum ``t / q`` of their ``a! / k!``."""
    if b - a <= FACTORS:
        q, t = one, 0
        for k in range(b, a, -1):
            t += q
            q *= k
        return q, t
    mid = a + b >> 1
    q1, t1 = _factorials(one, a, mid)
    q2, t2 = _factorials(one, mid, b)
    return q1 * q2, t1 * q2 + t2


def e(one: int, w: int) -> int:
    """``2**w e``, for ``one = 1`` as an int or an mpz: short by less than 3/2."""
    if w < DIVIDE_E[type(one) is not int]:
        a = one << w + GUARD
        v = 2 * a
        k = 1
        while a:
            k += 1
            a //= k
            v += a
        return v >> GUARD
    q, t = _factorials(one, 0, _terms(0, w, False))  # the terms left out are below 2**-(w + 2)
    return (q + t << w) // q


def atanh_inverse(q: int, w: int) -> int:
    """``2**w atanh(1/q)`` for an int or mpz ``q >= 2``, short by less than 3/2, from the sum of ``1 / ((2 k + 1) q**(2 k + 1))``."""
    y = q * q
    if w < DIVIDE_ATANH[type(q) is not int]:
        v = a = (1 << w + GUARD) // q
        k = 1
        while a:
            a //= y
            k += 2
            v += a // k
        return v >> GUARD
    n = (w << 6) // ((y**64).bit_length() - 1) + 1  # y**n > 2**w
    powers = levels(y, n, LEAF)
    depth = len(powers)

    def node(a: int, b: int, level: int) -> tuple[int, int]:
        """``(t, d)``: ``t / d`` is the sum of ``y**(b - k) / (2 k + 1)`` over ``[a, b)``, and ``d`` the product of the ``2 k + 1``."""
        if level == depth:
            t, d, power = 0, 1, y
            for k in range(b - 1, a - 1, -1):
                t = t * (2 * k + 1) + d * power
                d *= 2 * k + 1
                power *= y
            return t, d
        mid = b - (b - a >> 1)
        t1, d1 = node(a, mid, level + 1)
        t2, d2 = node(mid, b, level + 1)
        k, even, odd = powers[level]
        return t1 * (d2 * (even if b - mid == k else odd)) + d1 * t2, d1 * d2

    t, d = node(0, n, 0)
    den: int = d * y**n * q
    return (t << w) // den
