"""NLPComplex — complex numbers whose parts are lazy reals (ADR-0018).

``NLPComplex(re, im)`` is a pair of ``NLPReal``. An operation builds the expressions of its two parts from those of its
operands, so each part has certified digits, from the same engines as any other real. A part that is known to be a
rational, and so to be zero, is kept as such by the operations that allow it.

``exp``, ``ln``, ``log``, ``sqrt``, ``sin``, ``cos``, ``tan`` and ``atan`` of ``ceexp.compute`` accept these numbers. Their
branches are those of ``cmath``, and a part known to be zero counts there as ``+0.0``.
"""

from __future__ import annotations

from collections.abc import Callable
from fractions import Fraction

from ceexp.compute.complex_ops import ComplexInterval, GaussianRational
from ceexp.compute.context import RoundingMode
from ceexp.compute.interval_ops import iv_add, iv_sub
from ceexp.compute.real import (
    _SQUARES,
    NLPReal,
    PrecisionLimitError,
    _may_be_square,
    _Mul,
    _op_real,
    _Root,
    _RootPart,
    _Sum,
    _Wider,
    atan,
    atan2,
    cos,
    exp,
    ln,
    sin,
    sqrt,
    tan,
)

__all__ = ["NLPComplex"]

_ZERO = NLPReal(0)
_ONE = NLPReal(1)
_TWO = NLPReal(2)
_HALF = NLPReal(Fraction(1, 2))
_QUARTER = NLPReal(Fraction(1, 4))


# --- Real arithmetic that keeps what is known to be zero ------------------------------------------


def _zero(x: NLPReal) -> bool:
    """Whether ``x`` is known to be 0."""
    q = x._exact_rational
    return q is not None and not q


def _add(x: NLPReal, y: NLPReal) -> NLPReal:
    return y if _zero(x) else x if _zero(y) else x + y


def _sub(x: NLPReal, y: NLPReal) -> NLPReal:
    return x if _zero(y) else -y if _zero(x) else x - y


def _mul(x: NLPReal, y: NLPReal) -> NLPReal:
    for q, other in ((x._exact_rational, y), (y._exact_rational, x)):
        if q is not None and q.denominator == 1 and -1 <= q.numerator <= 1:
            return other if q.numerator == 1 else -other if q.numerator else _ZERO
    return x * y


def _div(x: NLPReal, y: NLPReal) -> NLPReal:
    return _ZERO if _zero(x) else x / y


def _sin_cos(x: NLPReal) -> tuple[NLPReal, NLPReal]:
    return (_ZERO, _ONE) if _zero(x) else (sin(x), cos(x))


def _sinh_cosh(x: NLPReal) -> tuple[NLPReal, NLPReal]:
    if _zero(x):
        return _ZERO, _ONE
    up = exp(x)
    down = 1 / up
    return _HALF * (up - down), _HALF * (up + down)


# --- Norms of two rationals -----------------------------------------------------------------------
# They are known exactly, but their lowest terms take longer to find than the digits of most functions. So they stay as
# expressions, except where a function needs the exact value, which their remainder by ``_SQUARES`` tells almost always.


def _remainders(p: Fraction, q: Fraction) -> tuple[int, int]:
    """``N`` and ``D**2`` modulo ``_SQUARES``, for ``p**2 + q**2 = N / D**2``."""
    a, b, c, d = (n % _SQUARES for n in (p.numerator, q.numerator, p.denominator, q.denominator))
    return ((a * d) ** 2 + (b * c) ** 2) % _SQUARES, (c * d) ** 2 % _SQUARES


def _square(x: NLPReal) -> NLPReal:
    return _op_real(_Mul(x, x))


def _norm(a: NLPReal, b: NLPReal, needed: Callable[[int, int], bool] | None = None) -> NLPReal:
    """``a**2 + b**2``; that of two rationals is exact when it is next to 0, or ``needed`` may be true of its remainders."""
    p, q = a._exact_rational, b._exact_rational
    if p is None or q is None or not p or not q or (needed is not None and needed(*_remainders(p, q))):
        return _add(a**2, b**2)
    if all(x.numerator.bit_length() - x.denominator.bit_length() < -32 for x in (p, q)):
        return _add(a**2, b**2)
    return _op_real(_Sum(_square(a), _square(b), iv_add, 6))


class NLPComplex(_Wider):
    """The complex number ``re + im i``, with certified digits in each part.

    A part is what ``NLPReal`` accepts: an ``int``, a ``Fraction``, a decimal ``str``, an ``NLPReal`` or an interval
    oracle; the imaginary one is 0 when it is left out. The operators take real numbers and ``GaussianRational`` too.

    The argument of a number, and so its logarithm, its square root and its powers, jump across the negative real axis.
    When the two parts do not tell on which side of it the number lies, their digits raise ``PrecisionLimitError``.
    """

    __slots__ = ("_im", "_re")
    _re: NLPReal
    _im: NLPReal

    def __init__(self, re: NLPReal | int | Fraction | str, im: NLPReal | int | Fraction | str = 0) -> None:
        self._re = re if isinstance(re, NLPReal) else NLPReal(re)
        self._im = im if isinstance(im, NLPReal) else NLPReal(im)

    @property
    def re(self) -> NLPReal:
        """The real part."""
        return self._re

    @property
    def im(self) -> NLPReal:
        """The imaginary part."""
        return self._im

    @property
    def exact_rational(self) -> GaussianRational | None:
        """The number as a ``GaussianRational`` if both parts are known to be rational, else ``None``."""
        p, q = self._re._exact_rational, self._im._exact_rational
        return None if p is None or q is None else GaussianRational(p, q)

    def interval(self, bits: int) -> ComplexInterval:
        """Return a rectangle at ``bits`` bits that encloses the number."""
        return ComplexInterval(self._re.interval(bits), self._im.interval(bits))

    def digits(
        self, n: int | None = None, *, rounding: RoundingMode | None = None, max_digits: int | None = None
    ) -> tuple[str, str]:
        """The certified decimals of the real and the imaginary part, each one as ``NLPReal.digits`` gives them."""
        return (
            self._re.digits(n, rounding=rounding, max_digits=max_digits),
            self._im.digits(n, rounding=rounding, max_digits=max_digits),
        )

    # --- Parts, modulus and argument ---

    def conjugate(self) -> NLPComplex:
        """``re - im i``."""
        return NLPComplex(self._re, -self._im)

    def norm(self) -> NLPReal:
        """``re**2 + im**2``, the square of the modulus."""
        return _add(self._re**2, self._im**2)

    def __abs__(self) -> NLPReal:
        if _zero(self._im):
            return abs(self._re)
        return abs(self._im) if _zero(self._re) else sqrt(_norm(self._re, self._im, lambda n, _: _may_be_square(n)))

    def arg(self) -> NLPReal:
        """The argument in ``(-pi, pi]``, ``atan2(im, re)``; 0 for a number known to be 0."""
        return atan2(self._im, self._re)

    # --- Arithmetic ---

    @staticmethod
    def _of(value: object) -> NLPComplex | None:
        """``value`` as an ``NLPComplex``, or None when it is not a number of this library."""
        if isinstance(value, NLPComplex):
            return value
        if isinstance(value, GaussianRational):
            return NLPComplex(value.re, value.im)
        return NLPComplex(value) if isinstance(value, (NLPReal, int, Fraction, str)) else None

    def __pos__(self) -> NLPComplex:
        return self

    def __neg__(self) -> NLPComplex:
        return NLPComplex(-self._re, -self._im)

    def __add__(self, other: NLPComplex | GaussianRational | NLPReal | int | Fraction | str) -> NLPComplex:
        w = self._of(other)
        return NotImplemented if w is None else NLPComplex(_add(self._re, w._re), _add(self._im, w._im))

    __radd__ = __add__

    def __sub__(self, other: NLPComplex | GaussianRational | NLPReal | int | Fraction | str) -> NLPComplex:
        w = self._of(other)
        return NotImplemented if w is None else NLPComplex(_sub(self._re, w._re), _sub(self._im, w._im))

    def __rsub__(self, other: GaussianRational | NLPReal | int | Fraction | str) -> NLPComplex:
        w = self._of(other)
        return NotImplemented if w is None else w - self

    def __mul__(self, other: NLPComplex | GaussianRational | NLPReal | int | Fraction | str) -> NLPComplex:
        if other is self:
            return self._square()
        w = self._of(other)
        if w is None:
            return NotImplemented
        a, b, c, d = self._re, self._im, w._re, w._im
        return NLPComplex(_sub(_mul(a, c), _mul(b, d)), _add(_mul(a, d), _mul(b, c)))

    __rmul__ = __mul__

    def _square(self) -> NLPComplex:
        a, b = self._re, self._im
        return NLPComplex(_mul(_sub(a, b), _add(a, b)), _mul(_TWO, _mul(a, b)))

    def __truediv__(self, other: NLPComplex | GaussianRational | NLPReal | int | Fraction | str) -> NLPComplex:
        w = self._of(other)
        if w is None:
            return NotImplemented
        a, b, c, d = self._re, self._im, w._re, w._im
        if _zero(d):
            if _zero(c):
                raise ZeroDivisionError("division of an NLPComplex by zero")
            return NLPComplex(_div(a, c), _div(b, c))
        if _zero(c):
            return NLPComplex(_div(b, d), -_div(a, d))
        norm = w.norm()
        return NLPComplex(
            _div(_add(_mul(a, c), _mul(b, d)), norm), _div(_sub(_mul(b, c), _mul(a, d)), norm)
        )

    def __rtruediv__(self, other: GaussianRational | NLPReal | int | Fraction | str) -> NLPComplex:
        w = self._of(other)
        return NotImplemented if w is None else w / self

    def __pow__(self, exponent: NLPComplex | GaussianRational | NLPReal | int | Fraction | str) -> NLPComplex:
        """``self**exponent``: products for an integer, and ``exp(exponent ln(self))`` for any other."""
        w = self._of(exponent)
        if w is None:
            return NotImplemented
        q = w.exact_rational
        if q is not None and not q.im and q.re.denominator == 1:
            return self._power(q.re.numerator)
        if _zero(self._re) and _zero(self._im):
            if not _zero(w._im) or w._re < 0:
                raise ZeroDivisionError("zero to a negative or complex power")
            return NLPComplex(0)
        return (w * self._ln())._exp()

    def __rpow__(self, base: GaussianRational | NLPReal | int | Fraction | str) -> NLPComplex:
        w = self._of(base)
        return NotImplemented if w is None else w**self

    def _power(self, n: int) -> NLPComplex:
        exact = self.exact_rational
        if exact is not None:
            exact **= n
            return NLPComplex(exact.re, exact.im)
        if n <= 0:
            return 1 / self._power(-n) if n else NLPComplex(1)
        if _zero(self._im):
            return NLPComplex(self._re**n)
        if _zero(self._re):
            size = self._im**n if n & 3 < 2 else -(self._im**n)
            return NLPComplex(0, size) if n & 1 else NLPComplex(size)
        power = self
        for digit in bin(n)[3:]:
            power = power._square()
            if digit == "1":
                power *= self
        return power

    # --- Functions, which ``ceexp.compute`` calls ---

    def _exp(self) -> NLPComplex:
        s, c = _sin_cos(self._im)
        if _zero(self._re):
            return NLPComplex(c, s)
        size = exp(self._re)
        return NLPComplex(_mul(size, c), _mul(size, s))

    def _ln(self) -> NLPComplex:
        a, b = self._re, self._im
        if _zero(b):
            if _zero(a):
                raise ValueError("ln(z) requires z != 0")
            return NLPComplex(ln(abs(a)), atan2(b, a))
        # On the unit circle the logarithm of the norm is 0.
        return NLPComplex(ln(abs(b)) if _zero(a) else _HALF * ln(_norm(a, b, int.__eq__)), atan2(b, a))

    def _sqrt(self) -> NLPComplex:
        a, b = self._re, self._im
        p, q = a._exact_rational, b._exact_rational
        if p is not None and q is not None and _may_be_square(_remainders(p, q)[0]):
            size = sqrt(p * p + q * q)._exact_rational
            if size is not None:  # the modulus is rational, and the parts are roots of rationals
                long = sqrt((size + abs(p)) / 2)
                short = long if not p else _div(NLPReal(abs(q)), 2 * long)
                u, v = (long, short) if p >= 0 else (short, long)
                return NLPComplex(u, v if q >= 0 else -v)
        root = _Root()
        return NLPComplex(_op_real(_RootPart(a, b, 0, root)), _op_real(_RootPart(a, b, 1, root)))

    def _sin(self) -> NLPComplex:
        s, c = _sin_cos(self._re)
        sh, ch = _sinh_cosh(self._im)
        return NLPComplex(_mul(s, ch), _mul(c, sh))

    def _cos(self) -> NLPComplex:
        s, c = _sin_cos(self._re)
        sh, ch = _sinh_cosh(self._im)
        return NLPComplex(_mul(c, ch), -_mul(s, sh))

    def _tan(self) -> NLPComplex:
        if _zero(self._im):
            return NLPComplex(tan(self._re))
        s, c = _sin_cos(_mul(_TWO, self._re))
        sh, ch = _sinh_cosh(_mul(_TWO, self._im))
        size = c + ch
        return NLPComplex(_div(s, size), sh / size)

    def _atan(self) -> NLPComplex:
        a, b = self._re, self._im
        if _zero(b):
            return NLPComplex(atan(a))
        up, down = b + 1, b - 1
        if _zero(a) and (_zero(up) or _zero(down)):
            raise ValueError("atan(z) requires z != i and z != -i")
        rest = 1 - b**2
        # With both parts rational the abscissa stays as an expression too: the ordinate tells the side.
        exact = a._exact_rational and rest._exact_rational is not None
        across = _op_real(_Sum(rest, _square(a), iv_sub, 7)) if exact else _sub(rest, a**2)
        angle = atan2(_mul(_TWO, a), across)
        return NLPComplex(_mul(_HALF, angle), _QUARTER * ln(_norm(a, up) / _norm(a, down)))

    # --- Equality ---

    def is_exact_equal(self, other: NLPComplex | GaussianRational | NLPReal | int | Fraction | str) -> bool:
        """Whether both parts are known to be equal, as ``NLPReal.is_exact_equal``."""
        w = self._of(other)
        return w is not None and self._re.is_exact_equal(w._re) and self._im.is_exact_equal(w._im)

    def agrees_to(
        self, other: NLPComplex | GaussianRational | NLPReal | int | Fraction | str, digits: int | None = None
    ) -> bool:
        """Certify whether ``|self - other| < 10**(-digits)``."""
        return abs(self - other).agrees_to(0, digits)

    def __eq__(self, other: object) -> bool:
        w = None if isinstance(other, bool) else self._of(other)
        if w is None:
            return NotImplemented
        undecided: PrecisionLimitError | None = None
        for x, y in ((self._re, w._re), (self._im, w._im)):
            try:
                if x != y:
                    return False
            except PrecisionLimitError as error:
                undecided = error
        if undecided is not None:
            raise undecided
        return True

    def __str__(self) -> str:
        re, im = self.digits()
        return f"{re}{im}i" if im.startswith("-") else f"{re}+{im}i"

    def __repr__(self) -> str:
        return f"NLPComplex({self._re!r}, {self._im!r})"
