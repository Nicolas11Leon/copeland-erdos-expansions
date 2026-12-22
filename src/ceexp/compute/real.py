"""NLPReal — Nested Lazy Precision Real computable number type.

``NLPReal`` replaces fixed-width IEEE-754 ``float64`` with a lazy,
precision-adaptive computable real backed by exact integer dyadic intervals
``BinInterval(lo, hi, bits)``. Operations build an exact refinement DAG without
truncating; digits and certified expansions (Engel, Pierce, CF, Luroth) are
computed on demand with automatic guard-bit doubling.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from fractions import Fraction
import re

from ceexp.certificate import certify_rational_interval
from ceexp.constant import int_from_digits
from ceexp.compute.constants import (
    e_interval,
    exp_interval,
    ln2_interval,
    pi_interval,
    zeta_bin_interval,
)
from ceexp.compute.context import RoundingMode, get_precision
from ceexp.compute.decimal_predict import (
    DecimalPrediction,
    cylinder_from_cf,
    cylinder_from_engel,
    cylinder_from_luroth,
    cylinder_from_pierce,
    predict_decimal_from_rational_interval,
)
from ceexp.compute.interval_ops import (
    BinInterval,
    _format_scaled_decimal,
    iv_abs,
    iv_add,
    iv_div,
    iv_from_int,
    iv_from_rational,
    iv_mul,
    iv_neg,
    iv_nth_root,
    iv_pow_int,
    iv_rescale,
    iv_sqrt,
    iv_sub,
    iv_to_decimal_rounded,
)
from ceexp.compute.transcendentals import (
    atan_interval,
    cos_interval,
    ln_interval,
    pow_real_interval,
    sin_interval,
    tan_interval,
)

__all__ = [
    "NLPReal",
    "PrecisionLimitError",
    "atan",
    "cos",
    "e",
    "exp",
    "ln",
    "ln2",
    "log",
    "nth_root",
    "pi",
    "sin",
    "sqrt",
    "tan",
    "zeta",
]

# Decimal string parser: optional sign, integer/fractional digits, optional exponent.
_DECIMAL_RE = re.compile(
    r"^\s*([+-]?)(?:(\d+)(?:\.(\d*))?|\.(\d+))(?:[eE]([+-]?\d+))?\s*$"
)
# Bit-to-decimal conversion constant: log2(10) ~ 3.321928094887362 < 3322/1000.
_BITS_PER_DEC_NUM = 3322
_BITS_PER_DEC_DEN = 1000


class PrecisionLimitError(RuntimeError):
    """Raised when adaptive refinement exceeds ``max_digits`` without certifying."""


def _parse_decimal_to_fraction(text: str) -> Fraction:
    """Parse an arbitrary-length decimal string exactly into a ``Fraction``."""
    m = _DECIMAL_RE.match(text)
    if m is None:
        raise ValueError(f"invalid decimal literal for NLPReal: {text!r}")
    sign_s, int_s, frac_s, leading_frac_s, exp_s = m.groups()
    if leading_frac_s is not None:
        digits = leading_frac_s
        exp10 = -len(leading_frac_s)
    else:
        frac = frac_s or ""
        digits = (int_s or "0") + frac
        exp10 = -len(frac)
    if exp_s is not None:
        exp10 += int(exp_s)
    num = int_from_digits(digits)
    if sign_s == "-":
        num = -num
    if exp10 >= 0:
        return Fraction(num * (10**exp10), 1)
    return Fraction(num, 10 ** (-exp10))


def _coerce(value: NLPReal | int | Fraction | str) -> NLPReal:
    if isinstance(value, NLPReal):
        return value
    return NLPReal(value)


class NLPReal:
    """Nested Lazy Precision Real — computable real with adaptive exact intervals.

    Construct from:
    - ``int`` or ``Fraction`` (exact rational),
    - ``str`` decimal of arbitrary length (e.g. ``"0.20040008000016..."``),
    - another ``NLPReal``,
    - a custom interval oracle ``bound(bits: int) -> BinInterval``.
    """

    __slots__ = ("_bound", "_cache_iv", "_exact_rational", "_label")

    def __init__(
        self,
        value: NLPReal | int | Fraction | str | Callable[[int], BinInterval],
        *,
        label: str | None = None,
    ) -> None:
        self._cache_iv: BinInterval | None = None
        self._exact_rational: Fraction | None = None
        self._label: str | None = label
        self._bound: Callable[[int], BinInterval]

        if isinstance(value, NLPReal):
            self._bound = value._bound
            self._cache_iv = value._cache_iv
            self._exact_rational = value._exact_rational
            if label is None:
                self._label = value._label
        elif isinstance(value, bool):
            raise TypeError("bool is not accepted as NLPReal; pass int explicitly")
        elif isinstance(value, int):
            q = Fraction(value, 1)
            self._exact_rational = q
            n_val = value

            def _int_bound(bits: int) -> BinInterval:
                return iv_from_int(n_val, bits)

            self._bound = _int_bound
        elif isinstance(value, Fraction):
            self._exact_rational = value
            num, den = value.numerator, value.denominator

            def _frac_bound(bits: int) -> BinInterval:
                return iv_from_rational(num, den, bits)

            self._bound = _frac_bound
        elif isinstance(value, str):
            q = _parse_decimal_to_fraction(value)
            self._exact_rational = q
            num, den = q.numerator, q.denominator

            def _str_bound(bits: int) -> BinInterval:
                return iv_from_rational(num, den, bits)

            self._bound = _str_bound
        elif callable(value):
            self._bound = value
        else:
            raise TypeError(
                f"NLPReal does not accept {type(value).__name__!r}; "
                "use int, Fraction, str, or an interval oracle (never float64)"
            )

    @property
    def exact_rational(self) -> Fraction | None:
        """Return exact ``Fraction`` if known to be rational, else ``None``."""
        return self._exact_rational

    def interval(self, bits: int) -> BinInterval:
        """Return a rigorous ``BinInterval`` enclosing this real at ``bits`` bits."""
        if bits < 0:
            raise ValueError("bits must be non-negative")
        cached = self._cache_iv
        if cached is not None and cached.bits >= bits:
            return iv_rescale(cached, bits)
        iv = self._bound(bits)
        if cached is None or iv.bits > cached.bits:
            self._cache_iv = iv
        return iv_rescale(iv, bits)

    def digits(
        self,
        n: int | None = None,
        *,
        rounding: RoundingMode | None = None,
        max_digits: int | None = None,
    ) -> str:
        """Compute and certify exactly ``n`` decimal places after the decimal point.

        Uses adaptive precision doubling until lower and upper bounds agree on
        all ``n`` fractional digits under ``rounding`` (``"truncate"``,
        ``"nearest"``, ``"floor"``, or ``"ceil"``). Defaults come from the active
        ``with precision(...)`` context. ``"nearest"`` rounds a tie toward
        +infinity.

        A real known to be an exact rational (built from an ``int``, a
        ``Fraction`` or a decimal ``str``, or exact arithmetic on those) is
        rounded exactly in every mode, with no refinement, so ``max_digits``
        never limits it: ``NLPReal(Fraction(1, 10)).digits(1, rounding="ceil")``
        is ``"0.1"``. Any other real that lies exactly on a decimal boundary of
        ``rounding`` (or on a tie, for ``"nearest"``) raises
        ``PrecisionLimitError``.
        """
        ctx = get_precision()
        d = ctx.digits if n is None else n
        rnd = ctx.rounding if rounding is None else rounding
        cap = ctx.max_digits if max_digits is None else max_digits
        if d < 0:
            raise ValueError("n must be non-negative")
        if cap < d:
            cap = d + 64
        q = self._exact_rational
        if q is not None and rnd in ("truncate", "floor", "ceil", "nearest"):
            # Exact rounding of a known rational a/b, b > 0, at d places: divmod gives
            # a * 10**d = b*t + r with 0 <= r < b, so floor is t, ceil is t + [r > 0],
            # truncation (toward zero) is t + [a < 0 and r > 0], and nearest (half toward
            # +infinity, as iv_to_decimal_rounded) is t + [2r >= b]. Comparing integers
            # decides a decimal boundary such as 1/10, which lies strictly inside every
            # dyadic enclosure, so the refinement below could never certify it (#424).
            scaled = q.numerator * 10**d
            t, r = divmod(scaled, q.denominator)
            if r and (
                rnd == "ceil"
                or (rnd == "truncate" and scaled < 0)
                or (rnd == "nearest" and 2 * r >= q.denominator)
            ):
                t += 1
            return _format_scaled_decimal(t, d)

        guard = 32
        max_bits = ((cap * _BITS_PER_DEC_NUM) // _BITS_PER_DEC_DEN) + 64
        base_bits = ((d * _BITS_PER_DEC_NUM) // _BITS_PER_DEC_DEN) + 16
        while True:
            bits = base_bits + guard
            iv = self.interval(bits)
            lo_s, _hi_s, ok = iv_to_decimal_rounded(iv, d, rounding=rnd)
            if ok:
                return lo_s
            if bits >= max_bits:
                raise PrecisionLimitError(
                    f"could not certify {d} decimal digits (rounding={rnd!r}) "
                    f"within max_digits={cap} (last bounds: [{lo_s}, {_hi_s}])"
                )
            guard *= 2

    def _certify_map(
        self, map_name: str, count: int, *, max_digits: int = 5_000
    ) -> list[int]:
        """Extract ``count`` certified expansion terms via adaptive refinement."""
        if count < 0:
            raise ValueError("count must be non-negative")
        if count == 0:
            return []
        max_bits = ((max_digits * _BITS_PER_DEC_NUM) // _BITS_PER_DEC_DEN) + 64
        # Initial bit budget scaled conservatively by expansion type.
        bits = max(64, count * (24 if map_name in ("engel", "pierce") else 12))
        while True:
            iv = self.interval(bits)
            den = 1 << iv.bits
            cert = certify_rational_interval(
                map_name,
                Fraction(iv.lo, den),
                Fraction(iv.hi, den),
                max_terms=count,
            )
            if len(cert.terms) >= count:
                return list(cert.terms[:count])
            if bits >= max_bits:
                raise PrecisionLimitError(
                    f"only {len(cert.terms)}/{count} {map_name} terms certified "
                    f"within max_digits={max_digits}"
                )
            bits = min(max_bits, bits * 2)

    def engel(self, count: int, *, max_digits: int = 5_000) -> list[int]:
        """Return the first ``count`` certified Engel terms."""
        return self._certify_map("engel", count, max_digits=max_digits)

    def pierce(self, count: int, *, max_digits: int = 5_000) -> list[int]:
        """Return the first ``count`` certified Pierce terms."""
        return self._certify_map("pierce", count, max_digits=max_digits)

    def cf(self, count: int, *, max_digits: int = 5_000) -> list[int]:
        """Return the first ``count`` certified continued-fraction terms."""
        return self._certify_map("continued_fraction", count, max_digits=max_digits)

    def luroth(self, count: int, *, max_digits: int = 5_000) -> list[int]:
        """Return the first ``count`` certified Luroth terms."""
        return self._certify_map("luroth", count, max_digits=max_digits)

    # --- Inverse constructors from certified expansion cylinders ---

    @classmethod
    def _from_cylinder(
        cls, lo: Fraction, hi: Fraction, label: str
    ) -> tuple[NLPReal, DecimalPrediction]:
        def _bound(bits: int) -> BinInterval:
            a = iv_from_rational(lo.numerator, lo.denominator, bits)
            b = iv_from_rational(hi.numerator, hi.denominator, bits)
            return BinInterval(a.lo, b.hi, bits)

        return cls(_bound, label=label), predict_decimal_from_rational_interval(lo, hi)

    @classmethod
    def from_engel(cls, terms: Sequence[int]) -> tuple[NLPReal, DecimalPrediction]:
        """Construct an ``NLPReal`` cylinder and decimal prediction from Engel terms."""
        lo, hi = cylinder_from_engel(terms)
        return cls._from_cylinder(lo, hi, f"Engel({len(terms)})")

    @classmethod
    def from_pierce(cls, terms: Sequence[int]) -> tuple[NLPReal, DecimalPrediction]:
        """Construct an ``NLPReal`` cylinder and decimal prediction from Pierce terms."""
        lo, hi = cylinder_from_pierce(terms)
        return cls._from_cylinder(lo, hi, f"Pierce({len(terms)})")

    @classmethod
    def from_cf(cls, terms: Sequence[int]) -> tuple[NLPReal, DecimalPrediction]:
        """Construct an ``NLPReal`` cylinder and decimal prediction from CF terms."""
        lo, hi = cylinder_from_cf(terms)
        return cls._from_cylinder(lo, hi, f"CF({len(terms)})")

    @classmethod
    def from_luroth(cls, terms: Sequence[int]) -> tuple[NLPReal, DecimalPrediction]:
        """Construct an ``NLPReal`` cylinder and decimal prediction from Luroth terms."""
        lo, hi = cylinder_from_luroth(terms)
        return cls._from_cylinder(lo, hi, f"Luroth({len(terms)})")

    # --- Arithmetic operators (exact lazy DAG composition) ---

    def __neg__(self) -> NLPReal:
        if self._exact_rational is not None:
            return NLPReal(-self._exact_rational)
        return NLPReal(lambda bits: iv_neg(self.interval(bits)))

    def __pos__(self) -> NLPReal:
        return self

    def __abs__(self) -> NLPReal:
        if self._exact_rational is not None:
            return NLPReal(abs(self._exact_rational))
        return NLPReal(lambda bits: iv_abs(self.interval(bits)))

    def __add__(self, other: NLPReal | int | Fraction | str) -> NLPReal:
        rhs = _coerce(other)
        if self._exact_rational is not None and rhs._exact_rational is not None:
            return NLPReal(self._exact_rational + rhs._exact_rational)
        return NLPReal(
            lambda bits: iv_add(self.interval(bits + 4), rhs.interval(bits + 4), bits)
        )

    def __radd__(self, other: int | Fraction | str) -> NLPReal:
        return _coerce(other) + self

    def __sub__(self, other: NLPReal | int | Fraction | str) -> NLPReal:
        rhs = _coerce(other)
        if self._exact_rational is not None and rhs._exact_rational is not None:
            return NLPReal(self._exact_rational - rhs._exact_rational)
        return NLPReal(
            lambda bits: iv_sub(self.interval(bits + 4), rhs.interval(bits + 4), bits)
        )

    def __rsub__(self, other: int | Fraction | str) -> NLPReal:
        return _coerce(other) - self

    def __mul__(self, other: NLPReal | int | Fraction | str) -> NLPReal:
        rhs = _coerce(other)
        if self._exact_rational is not None and rhs._exact_rational is not None:
            return NLPReal(self._exact_rational * rhs._exact_rational)

        def _bound(bits: int) -> BinInterval:
            # Estimate magnitude of both operands at coarse precision to allocate guard bits.
            a0 = self.interval(16)
            b0 = rhs.interval(16)
            mag_a = max(abs(a0.lo), abs(a0.hi)).bit_length()
            mag_b = max(abs(b0.lo), abs(b0.hi)).bit_length()
            extra = max(16, mag_a + mag_b)
            return iv_mul(self.interval(bits + extra), rhs.interval(bits + extra), bits)

        return NLPReal(_bound)

    def __rmul__(self, other: int | Fraction | str) -> NLPReal:
        return _coerce(other) * self

    def __truediv__(self, other: NLPReal | int | Fraction | str) -> NLPReal:
        rhs = _coerce(other)
        if self._exact_rational is not None and rhs._exact_rational is not None:
            return NLPReal(self._exact_rational / rhs._exact_rational)

        def _bound(bits: int) -> BinInterval:
            guard = 32
            while guard <= bits + 4096:
                b_iv = rhs.interval(bits + guard)
                if not b_iv.contains_zero():
                    a_iv = self.interval(bits + guard)
                    return iv_div(a_iv, b_iv, bits)
                guard *= 2
            raise ZeroDivisionError("divisor interval still contains zero after refinement")

        return NLPReal(_bound)

    def __rtruediv__(self, other: int | Fraction | str) -> NLPReal:
        return _coerce(other) / self

    def __pow__(self, exponent: NLPReal | int | Fraction | str) -> NLPReal:
        if isinstance(exponent, bool):
            raise TypeError("bool is not accepted as an NLPReal exponent")
        if isinstance(exponent, int):
            if self._exact_rational is not None:
                return NLPReal(self._exact_rational**exponent)
            if exponent == 0:
                return NLPReal(1)
            if exponent == 1:
                return self
            return NLPReal(
                lambda bits: iv_pow_int(
                    self.interval(bits + abs(exponent).bit_length() + 24), exponent, bits
                )
            )
        exp_real = _coerce(exponent)
        return NLPReal(
            lambda bits: pow_real_interval(
                self.interval(bits + 32), exp_real.interval(bits + 32), bits
            )
        )

    # --- Certified ordering & trichotomic equality ---

    def _compare(
        self,
        other: NLPReal | int | Fraction | str,
        *,
        max_bits: int | None = None,
    ) -> int:
        rhs = _coerce(other)
        if self is rhs:
            return 0
        if self._exact_rational is not None and rhs._exact_rational is not None:
            if self._exact_rational < rhs._exact_rational:
                return -1
            if self._exact_rational > rhs._exact_rational:
                return 1
            return 0
        if max_bits is None:
            ctx = get_precision()
            max_bits = ((ctx.max_digits * _BITS_PER_DEC_NUM) // _BITS_PER_DEC_DEN) + 64
        bits = 64
        while True:
            a = self.interval(bits)
            b = rhs.interval(bits)
            if a.hi < b.lo:
                return -1
            if a.lo > b.hi:
                return 1
            if bits >= max_bits:
                break
            bits = min(max_bits, bits * 2)
        raise PrecisionLimitError(
            f"cannot separate NLPReal operands within {max_bits} bits "
            "(equal or differing beyond max_digits; use agrees_to() or raise max_digits)"
        )

    def is_exact_equal(self, other: NLPReal | int | Fraction | str) -> bool:
        """Structural/rational exact equality (the rigorous analogue of '===')."""
        rhs = _coerce(other)
        if self is rhs:
            return True
        if self._exact_rational is not None and rhs._exact_rational is not None:
            return self._exact_rational == rhs._exact_rational
        return False

    def agrees_to(
        self,
        other: NLPReal | int | Fraction | str,
        digits: int | None = None,
    ) -> bool:
        """Certify whether ``|self - other| < 10**(-digits)`` rigorously.

        Never claims infinite equality; certifies strictly the stated tolerance.
        """
        ctx = get_precision()
        d = ctx.digits if digits is None else digits
        if d < 0:
            raise ValueError("digits must be non-negative")
        rhs = _coerce(other)
        if self.is_exact_equal(rhs):
            return True
        diff = abs(self - rhs)
        tol = NLPReal(Fraction(1, 10**d))
        need_bits = ((d * _BITS_PER_DEC_NUM) // _BITS_PER_DEC_DEN) + 64
        max_bits = max(need_bits + 128, ((ctx.max_digits * _BITS_PER_DEC_NUM) // _BITS_PER_DEC_DEN) + 64)
        bits = need_bits
        while True:
            d_iv = diff.interval(bits)
            t_iv = tol.interval(bits)
            if d_iv.hi < t_iv.lo:
                return True
            if d_iv.lo >= t_iv.hi:
                return False
            if bits >= max_bits:
                break
            bits = min(max_bits, bits * 2)
        raise PrecisionLimitError(
            f"cannot decide |a - b| < 10^(-{d}) within max_bits={max_bits}"
        )

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, (NLPReal, int, Fraction, str)) or isinstance(other, bool):
            return NotImplemented
        return self._compare(other) == 0

    def __lt__(self, other: NLPReal | int | Fraction | str) -> bool:
        return self._compare(other) < 0

    def __gt__(self, other: NLPReal | int | Fraction | str) -> bool:
        return self._compare(other) > 0

    def __le__(self, other: NLPReal | int | Fraction | str) -> bool:
        return self._compare(other) <= 0

    def __ge__(self, other: NLPReal | int | Fraction | str) -> bool:
        return self._compare(other) >= 0

    def __str__(self) -> str:
        return self.digits()

    def __repr__(self) -> str:
        if self._label is not None:
            return f"NLPReal({self._label})"
        if self._exact_rational is not None:
            return f"NLPReal({self._exact_rational!r})"
        return f"NLPReal(~{self.digits(15)})"


# --- Predefined computable constants & elementary constructors ---

pi: NLPReal = NLPReal(pi_interval, label="pi")
e: NLPReal = NLPReal(e_interval, label="e")
ln2: NLPReal = NLPReal(ln2_interval, label="ln2")


def sqrt(value: NLPReal | int | Fraction | str) -> NLPReal:
    """Return the exact computable square root as an ``NLPReal``."""
    x = _coerce(value)
    return NLPReal(lambda bits: iv_sqrt(x.interval(bits + 16), bits))


def nth_root(value: NLPReal | int | Fraction | str, n: int) -> NLPReal:
    """Return the exact computable n-th root as an ``NLPReal``."""
    if n < 1:
        raise ValueError("root degree n must be >= 1")
    x = _coerce(value)
    return NLPReal(lambda bits: iv_nth_root(x.interval(bits + 16), n, bits))


def exp(value: NLPReal | int | Fraction | str) -> NLPReal:
    """Return the exact computable exponential ``exp(value)`` as an ``NLPReal``."""
    x = _coerce(value)
    return NLPReal(lambda bits: exp_interval(x.interval(bits + 32), bits))


def ln(value: NLPReal | int | Fraction | str) -> NLPReal:
    """Return the exact computable natural logarithm ``ln(value)`` for ``value > 0``."""
    x = _coerce(value)
    return NLPReal(lambda bits: ln_interval(x.interval(bits + 32), bits))


def log(
    value: NLPReal | int | Fraction | str,
    base: NLPReal | int | Fraction | str | None = None,
) -> NLPReal:
    """Return ``ln(value)`` (or ``ln(value) / ln(base)`` when ``base`` is given)."""
    if base is None:
        return ln(value)
    return ln(value) / ln(base)


def sin(value: NLPReal | int | Fraction | str) -> NLPReal:
    """Return the exact computable sine ``sin(value)`` as an ``NLPReal``."""
    x = _coerce(value)
    return NLPReal(lambda bits: sin_interval(x.interval(bits + 32), bits))


def cos(value: NLPReal | int | Fraction | str) -> NLPReal:
    """Return the exact computable cosine ``cos(value)`` as an ``NLPReal``."""
    x = _coerce(value)
    return NLPReal(lambda bits: cos_interval(x.interval(bits + 32), bits))


def tan(value: NLPReal | int | Fraction | str) -> NLPReal:
    """Return the exact computable tangent ``tan(value)`` as an ``NLPReal``."""
    x = _coerce(value)
    return NLPReal(lambda bits: tan_interval(x.interval(bits + 32), bits))


def atan(value: NLPReal | int | Fraction | str) -> NLPReal:
    """Return the exact computable arctangent ``atan(value)`` as an ``NLPReal``."""
    x = _coerce(value)
    return NLPReal(lambda bits: atan_interval(x.interval(bits + 32), bits))


def zeta(s: int | Fraction, *, max_digits: int = 2000) -> NLPReal:
    """Return the Riemann zeta value ``zeta(s)`` as an ``NLPReal``."""
    return NLPReal(
        lambda bits: zeta_bin_interval(s, bits, max_digits=max_digits),
        label=f"zeta({s})",
    )
