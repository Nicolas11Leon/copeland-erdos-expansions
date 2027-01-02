"""Rectangles of the complex plane with dyadic sides, and their exact arithmetic.

A complex number is enclosed by a ``ComplexInterval(re, im)``: its real part lies in ``re`` and its
imaginary part in ``im``, two ``BinInterval`` of the same scale. Every operation but the powers
returns the least rectangle of its scale that holds its result at every point of its operands: it
finds the exact range of each part and rounds it outwards once (``docs/complex_numbers.md``).

As in ``ceexp.compute.interval_ops``, everything is exact integer arithmetic, and the last argument
of an operation is the scale of its result. ``GaussianRational`` holds an exact number with rational
parts.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import isqrt

from ceexp.compute.interval_ops import BinInterval, iv_abs, iv_add, iv_from_rational, iv_mul, iv_neg, iv_rescale, iv_sqrt, iv_sub

__all__ = [
    "ComplexInterval",
    "GaussianRational",
    "civ_abs",
    "civ_add",
    "civ_conj",
    "civ_div",
    "civ_from_rational",
    "civ_mul",
    "civ_neg",
    "civ_norm",
    "civ_pow_int",
    "civ_rescale",
    "civ_sqr",
    "civ_sqrt",
    "civ_sub",
]


def _text(x: Fraction) -> str:
    return str(x) if x.denominator == 1 else f"({x})"


class GaussianRational:
    """The exact number ``re + im i``, whose parts are rational: ``GaussianRational(1, 2)`` is ``1+2i``.

    It adds, subtracts, multiplies, divides and compares for equality with integers, fractions and its
    own kind, and has integer powers."""

    __slots__ = ("_im", "_re")
    _re: Fraction
    _im: Fraction

    def __init__(self, re: int | Fraction = 0, im: int | Fraction = 0) -> None:
        for part in (re, im):
            if not isinstance(part, (int, Fraction)):
                raise TypeError(f"the parts must be int or Fraction, not {type(part).__name__}")
        self._re, self._im = Fraction(re), Fraction(im)

    @property
    def re(self) -> Fraction:
        """The real part."""
        return self._re

    @property
    def im(self) -> Fraction:
        """The imaginary part."""
        return self._im

    def conjugate(self) -> GaussianRational:
        """``re - im i``."""
        return GaussianRational(self._re, -self._im)

    def norm(self) -> Fraction:
        """``re**2 + im**2``, the square of the modulus."""
        return self._re**2 + self._im**2

    def is_integer(self) -> bool:
        """Return True iff both parts are integers."""
        return self._re.denominator == self._im.denominator == 1

    @staticmethod
    def _of(x: object) -> GaussianRational | None:
        if isinstance(x, GaussianRational):
            return x
        return GaussianRational(x) if isinstance(x, (int, Fraction)) else None

    def __add__(self, other: object) -> GaussianRational:
        y = self._of(other)
        return NotImplemented if y is None else GaussianRational(self._re + y._re, self._im + y._im)

    __radd__ = __add__

    def __neg__(self) -> GaussianRational:
        return GaussianRational(-self._re, -self._im)

    def __pos__(self) -> GaussianRational:
        return self

    def __sub__(self, other: object) -> GaussianRational:
        y = self._of(other)
        return NotImplemented if y is None else GaussianRational(self._re - y._re, self._im - y._im)

    def __rsub__(self, other: object) -> GaussianRational:
        y = self._of(other)
        return NotImplemented if y is None else y - self

    def __mul__(self, other: object) -> GaussianRational:
        y = self._of(other)
        if y is None:
            return NotImplemented
        return GaussianRational(self._re * y._re - self._im * y._im, self._re * y._im + self._im * y._re)

    __rmul__ = __mul__

    def __truediv__(self, other: object) -> GaussianRational:
        y = self._of(other)
        if y is None:
            return NotImplemented
        norm = y.norm()
        if not norm:
            raise ZeroDivisionError("division of a GaussianRational by zero")
        z = self * y.conjugate()
        return GaussianRational(z._re / norm, z._im / norm)

    def __rtruediv__(self, other: object) -> GaussianRational:
        y = self._of(other)
        return NotImplemented if y is None else y / self

    def __pow__(self, n: int) -> GaussianRational:
        if not isinstance(n, int):
            return NotImplemented
        if n < 0:
            return 1 / self**-n
        power = GaussianRational(1)
        for digit in bin(n)[2:]:
            power *= power
            if digit == "1":
                power *= self
        return power

    def __bool__(self) -> bool:
        return bool(self._re or self._im)

    def __eq__(self, other: object) -> bool:
        y = self._of(other)
        return NotImplemented if y is None else self._re == y._re and self._im == y._im

    def __hash__(self) -> int:
        return hash((self._re, self._im)) if self._im else hash(self._re)

    def __complex__(self) -> complex:
        return complex(self._re, self._im)

    def __repr__(self) -> str:
        return f"GaussianRational({self._re}, {self._im})" if self.is_integer() else f"GaussianRational({self._re!r}, {self._im!r})"

    def __str__(self) -> str:
        if not self._im:
            return str(self._re)
        size = "" if abs(self._im) == 1 else _text(abs(self._im))
        sign = "-" if self._im < 0 else "+" if self._re else ""
        return f"{self._re if self._re else ''}{sign}{size}i"


@dataclass(frozen=True, slots=True)
class ComplexInterval:
    """Closed rectangle of the complex numbers ``x + i y`` with ``x`` in ``re`` and ``y`` in ``im``."""

    re: BinInterval
    im: BinInterval

    def __post_init__(self) -> None:
        if self.re.bits != self.im.bits:
            raise ValueError(f"both sides must have the same scale: {self.re.bits} and {self.im.bits} bits")

    @property
    def bits(self) -> int:
        """The scale of both sides: their ends are multiples of ``2**(-bits)``."""
        return self.re.bits

    def contains_zero(self) -> bool:
        """Return True iff 0 lies in the closed rectangle."""
        return self.re.contains_zero() and self.im.contains_zero()


def civ_from_rational(re: int | Fraction, im: int | Fraction, bits: int) -> ComplexInterval:
    """The least rectangle at scale ``bits`` that holds ``re + i im``."""
    return ComplexInterval(
        iv_from_rational(re.numerator, re.denominator, bits), iv_from_rational(im.numerator, im.denominator, bits)
    )


def civ_rescale(z: ComplexInterval, bits: int) -> ComplexInterval:
    """``z`` at scale ``bits``, rounded outwards."""
    return ComplexInterval(iv_rescale(z.re, bits), iv_rescale(z.im, bits))


def civ_neg(z: ComplexInterval) -> ComplexInterval:
    """``-z``, exactly."""
    return ComplexInterval(iv_neg(z.re), iv_neg(z.im))


def civ_conj(z: ComplexInterval) -> ComplexInterval:
    """The conjugate of ``z``, exactly."""
    return ComplexInterval(z.re, iv_neg(z.im))


def civ_add(x: ComplexInterval, y: ComplexInterval, bits: int) -> ComplexInterval:
    """``x + y`` at scale ``bits``."""
    s = max(x.bits, y.bits)
    return ComplexInterval(iv_rescale(iv_add(x.re, y.re, s), bits), iv_rescale(iv_add(x.im, y.im, s), bits))


def civ_sub(x: ComplexInterval, y: ComplexInterval, bits: int) -> ComplexInterval:
    """``x - y`` at scale ``bits``."""
    s = max(x.bits, y.bits)
    return ComplexInterval(iv_rescale(iv_sub(x.re, y.re, s), bits), iv_rescale(iv_sub(x.im, y.im, s), bits))


def civ_mul(x: ComplexInterval, y: ComplexInterval, bits: int) -> ComplexInterval:
    """``x y`` at scale ``bits``."""
    # Each part is a sum of two products with no side in common, so the sum of their ranges is its range.
    s = x.bits + y.bits
    a, b, c, d = x.re, x.im, y.re, y.im
    return ComplexInterval(
        iv_rescale(iv_sub(iv_mul(a, c, s), iv_mul(b, d, s), s), bits),
        iv_rescale(iv_add(iv_mul(a, d, s), iv_mul(b, c, s), s), bits),
    )


def civ_sqr(z: ComplexInterval, bits: int) -> ComplexInterval:
    """``z**2`` at scale ``bits``, as a function of one number: ``civ_mul(z, z, bits)`` may be wider."""
    s = 2 * z.bits
    a, b = iv_abs(z.re), iv_abs(z.im)
    # a^2 - b^2 grows with |a| and falls with |b|, so each end is a difference of two squares.
    re = BinInterval((a.lo - b.hi) * (a.lo + b.hi), (a.hi - b.lo) * (a.hi + b.lo), s)
    im = iv_mul(z.re, z.im, s)
    return ComplexInterval(iv_rescale(re, bits), iv_rescale(BinInterval(2 * im.lo, 2 * im.hi, s), bits))


def _norm(z: ComplexInterval) -> BinInterval:
    """The exact range of ``|z|**2``, at twice the scale of ``z``."""
    s = 2 * z.bits
    a, b = iv_abs(z.re), iv_abs(z.im)
    return iv_add(iv_mul(a, a, s), iv_mul(b, b, s), s)


def civ_norm(z: ComplexInterval, bits: int) -> BinInterval:
    """``|z|**2`` at scale ``bits``."""
    return iv_rescale(_norm(z), bits)


def civ_abs(z: ComplexInterval, bits: int) -> BinInterval:
    """``|z|`` at scale ``bits``."""
    return iv_sqrt(_norm(z), bits)


def _round_up(num: int, den: int, shift: int) -> int:
    """The ceiling of ``2**shift * num / den``, for ``den > 0``."""
    return -((-num << shift) // den) if shift >= 0 else -(-num // (den << -shift))


def _max_re(a: tuple[int, int], b: tuple[int, int], c: tuple[int, int], d: tuple[int, int], shift: int) -> int:
    """The ceiling of ``2**shift`` times the greatest real part of ``(a + i b) / (c + i d)``.

    Each argument is the range of an integer, and no point has ``c = d = 0``."""
    best = []
    # By the symmetries (a, c) -> (-a, -c) and (b, d) -> (-b, -d), with c and d not negative.
    for c0, c1, p in ((max(c[0], 0), c[1], a[1]), (max(-c[1], 0), -c[0], -a[0])):
        for d0, d1, q in ((max(d[0], 0), d[1], b[1]), (max(-d[1], 0), -d[0], -b[0])):
            if c0 > c1 or d0 > d1:
                continue
            # f = (p c + q d) / (c^2 + d^2) has its maximum at a corner, or inside one of the two
            # sides nearest to 0 where its derivative goes from positive to negative.
            best += [_round_up(p * u + q * v, u * u + v * v, shift) for u in (c0, c1) for v in (d0, d1)]
            for near, v0, v1, r, s in ((c0, d0, d1, p, q), (d0, c0, c1, q, p)):
                if near and all((s * (near * near - v * v) - 2 * r * near * v) * sign > 0 for v, sign in ((v0, 1), (v1, -1))):
                    # Its value there is (r + |p + i q|) / (2 near).
                    k = max(shift, 0)
                    best.append(_round_up((r << k) + _isqrt_up((p * p + q * q) << 2 * k), 2 * near, shift - k))
    return max(best)


def _isqrt_up(n: int) -> int:
    """The ceiling of the square root of ``n >= 0``."""
    return isqrt(n - 1) + 1 if n else 0


def _slopes(x: ComplexInterval, y: ComplexInterval) -> tuple[bool, bool, bool, bool] | None:
    """Whether ``Re(a conj(w)**2)``, ``Im(a conj(w)**2)``, ``Re w`` and ``Im w`` are positive for all ``a`` in ``x`` and ``w`` in ``y``.

    None where the first bits of the sides do not tell, or some sign changes."""
    c, d = y.re, y.im
    if c.lo <= 0 <= c.hi or d.lo <= 0 <= d.hi:
        return None
    # The first 64 bits of each number, rounded outwards, with |c| and |d| for c and d.
    cut = max(0, max(-c.lo, c.hi, -d.lo, d.hi).bit_length() - 64)
    c0, c1 = ((-c.hi if c.hi < 0 else c.lo) >> cut, -(-max(-c.lo, c.hi) >> cut))
    d0, d1 = ((-d.hi if d.hi < 0 else d.lo) >> cut, -(-max(-d.lo, d.hi) >> cut))
    cut = max(0, max(-x.re.lo, x.re.hi, -x.im.lo, x.im.hi).bit_length() - 64)
    a = x.re.lo >> cut, -(-x.re.hi >> cut)
    b = x.im.lo >> cut, -(-x.im.hi >> cut)
    # conj(w)**2 = p - i q
    p = c0 * c0 - d1 * d1, c1 * c1 - d0 * d0
    q = 2 * c0 * d0, 2 * c1 * d1
    if (c.hi < 0) != (d.hi < 0):
        q = -q[1], -q[0]
    ap, aq, bp, bq = ([u * v for u in m for v in n] for m, n in ((a, p), (a, q), (b, p), (b, q)))
    re = min(ap) + min(bq), max(ap) + max(bq)
    im = min(bp) - max(aq), max(bp) - min(aq)
    if re[0] <= 0 <= re[1] or im[0] <= 0 <= im[1]:
        return None
    return re[0] > 0, im[0] > 0, c.lo > 0, d.lo > 0


def civ_div(x: ComplexInterval, y: ComplexInterval, bits: int) -> ComplexInterval:
    """``x / y`` at scale ``bits``. Raises ``ZeroDivisionError`` when ``y`` holds 0."""
    if y.contains_zero():
        raise ZeroDivisionError("complex interval divisor contains zero")
    shift = bits + y.bits - x.bits
    a, b, c, d = ((v.lo, v.hi) for v in (x.re, x.im, y.re, y.im))
    if a[0] == a[1] and b[0] == b[1] and c[0] == c[1] and d[0] == d[1]:
        p, q, u, v = a[0], b[0], c[0], d[0]
        norm = u * u + v * v
        re, im = p * u + q * v, q * u - p * v
        return ComplexInterval(
            BinInterval(-_round_up(-re, norm, shift), _round_up(re, norm, shift), bits),
            BinInterval(-_round_up(-im, norm, shift), _round_up(im, norm, shift), bits),
        )
    signs = _slopes(x, y)
    if signs is not None:
        # Each part of a / w goes up or down along every side: its two ends are at opposite corners. With s = a conj(w)**2 / |w|**4, the
        # real part has the slopes Re w and Im w along a = p + i q, over |w|**2, and -Re s and Im s along w; the imaginary part has -Im w,
        # Re w, -Im s and -Re s.
        s, t, right, up = signs

        def end(p: int, q: int, u: int, v: int, imaginary: bool, sign: int) -> int:
            """``sign`` times the ceiling of ``sign`` times a part of the quotient at a corner."""
            p, q, u, v = a[p], b[q], c[u], d[v]
            return sign * _round_up(sign * (q * u - p * v if imaginary else p * u + q * v), u * u + v * v, shift)

        return ComplexInterval(
            BinInterval(end(not right, not up, s, not t, False, -1), end(right, up, not s, t, False, 1), bits),
            BinInterval(end(up, not right, t, s, True, -1), end(not up, right, not t, not s, True, 1), bits),
        )
    minus_a, minus_b = (-a[1], -a[0]), (-b[1], -b[0])
    # The imaginary part of (a + i b) / w is the real part of (b - i a) / w.
    return ComplexInterval(
        BinInterval(-_max_re(minus_a, minus_b, c, d, shift), _max_re(a, b, c, d, shift), bits),
        BinInterval(-_max_re(minus_b, a, c, d, shift), _max_re(b, minus_a, c, d, shift), bits),
    )


def _half_root(a: int, b: int, shift: int, up: bool) -> int:
    """``sqrt(2**shift * (a + |a + i b|))``, rounded to an integer."""
    norm, k = a * a + b * b, max(shift, 0)
    if up:
        return _isqrt_up(_round_up((a << k) + _isqrt_up(norm << 2 * k), 1, shift - k))
    return isqrt(((a << k) + isqrt(norm << 2 * k)) >> k - shift)


def civ_sqrt(z: ComplexInterval, bits: int) -> ComplexInterval:
    """The principal square root of ``z`` at scale ``bits``: its real part is not negative.

    It jumps across the negative real axis, where it takes the values from above, as ``cmath.sqrt``
    does for an imaginary part ``+0.0``. Raises ``ValueError`` when ``z`` lies on both sides."""
    a, b = z.re, z.im
    if a.lo < 0 and b.lo < 0 <= b.hi:
        raise ValueError("square root of a complex interval across the negative real axis")
    # sqrt(x + i y) = u + i v, with u = sqrt((|z| + x) / 2) and |v| = sqrt((|z| - x) / 2). Both grow
    # with |y|, u grows with x and |v| falls.
    shift = 2 * bits - z.bits - 1
    near, far = iv_abs(b).lo, iv_abs(b).hi
    re = BinInterval(_half_root(a.lo, near, shift, False), _half_root(a.hi, far, shift, True), bits)
    if b.lo >= 0:
        im = BinInterval(_half_root(-a.hi, near, shift, False), _half_root(-a.lo, far, shift, True), bits)
    elif b.hi < 0:
        im = BinInterval(-_half_root(-a.lo, far, shift, True), -_half_root(-a.hi, near, shift, False), bits)
    else:
        im = BinInterval(-_half_root(-a.lo, b.lo, shift, True), _half_root(-a.lo, b.hi, shift, True), bits)
    return ComplexInterval(re, im)


def civ_pow_int(z: ComplexInterval, n: int, bits: int) -> ComplexInterval:
    """``z**n`` at scale ``bits`` for an integer ``n``. Raises ``ZeroDivisionError`` when ``n`` is
    negative and ``z`` holds 0.

    For a point, no side is more than two units long."""
    if n == 0:
        return civ_from_rational(1, 0, bits)
    if n > 0:
        size = _isqrt_up(_norm(z).hi).bit_length() - z.bits
    else:
        # From the least modulus, which is 0 to these bits only when 1 / |z| < 2**(z.bits + 1).
        size = z.bits + 1 - isqrt(_norm(z).lo).bit_length()
    # Now z stands for its inverse when n < 0: |z| <= 2**size, and z**k is at most 2**(k size). Each step makes the relative width of a
    # power four times as large at most, and no power keeps fewer bits than its own size asks for.
    n, inverse = abs(n), n < 0
    spare = max(0, bits + n * size) + 2 * n.bit_length() + 4
    if inverse:
        z = civ_div(civ_from_rational(1, 0, 0), z, spare - size)
    power, k = z, 1
    for digit in bin(n)[3:]:
        k *= 2
        power = civ_sqr(power, spare - k * size)
        if digit == "1":
            k += 1
            power = civ_mul(power, z, spare - k * size)
    return civ_rescale(power, bits)
