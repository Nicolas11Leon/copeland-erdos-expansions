"""Exact inverse decimal prediction from certified expansion prefixes.

Given a finite prefix ``[a_1, ..., a_k]`` of an Engel, Pierce, continued
fraction, or Luroth expansion, computes the exact rational cylinder interval
``[lo, hi]`` containing every real number sharing that prefix, and extracts
the maximal prefix of decimal digits that are mathematically frozen
(guaranteed invariant across the entire cylinder).

When the optional Rust kernels of ``ceexp-core`` are active, cylinders and
predictions are computed natively and are identical.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from typing import Any

from ceexp import _backend

__all__ = [
    "DecimalPrediction",
    "cylinder_from_cf",
    "cylinder_from_engel",
    "cylinder_from_luroth",
    "cylinder_from_pierce",
    "predict_decimal_from_cf",
    "predict_decimal_from_engel",
    "predict_decimal_from_luroth",
    "predict_decimal_from_pierce",
    "predict_decimal_from_rational_interval",
]

# The Rust kernels of ceexp-core (contract version 14) compute the same cylinders and
# predictions. A call goes to them when the Rust backend is active and every argument is
# an exact int or Fraction; if a kernel raises, the Python code below runs instead, so
# exceptions and their messages stay those of Python.
_I64_MAX = (1 << 63) - 1
# The kernels return normalized fractions. Python 3.12+ can build them without a second
# gcd through this private constructor; elsewhere the public one gives the same value.
_FROM_COPRIME: Any = getattr(Fraction, "_from_coprime_ints", None)


def _fraction(num: int, den: int) -> Fraction:
    """``Fraction(num, den)`` for coprime ``num`` and ``den > 0``."""
    if _FROM_COPRIME is not None:
        q: Fraction = _FROM_COPRIME(num, den)
        return q
    return Fraction(num, den)


def _native_cylinder(kernel: str, terms: Sequence[int]) -> tuple[Fraction, Fraction] | None:
    """Cylinder from the native kernel, or None to run the Python code."""
    if (
        _backend.native() is None
        or type(terms) not in (list, tuple)
        or not all(type(t) is int for t in terms)
    ):
        return None
    out = _backend.call_native(kernel, terms)
    if out is None:
        return None
    lo_num, lo_den, hi_num, hi_den = out
    return _fraction(lo_num, lo_den), _fraction(hi_num, hi_den)


@dataclass(frozen=True, slots=True)
class DecimalPrediction:
    """Certified decimal prefix frozen by a rational cylinder ``[lo, hi]``."""

    guaranteed_decimal: str
    certified_fractional_digits: int
    lo: Fraction
    hi: Fraction
    next_digit_range: tuple[int, int] | None


def cylinder_from_engel(terms: Sequence[int]) -> tuple[Fraction, Fraction]:
    """Return exact cylinder ``(lo, hi)`` for Engel prefix ``[a_1, ..., a_k]``.

    Requires ``2 <= a_1 <= a_2 <= ... <= a_k``. For any infinite Engel
    expansion starting with these terms::

        S_k = sum_{j=1}^k 1/(a_1 * ... * a_j)
        S_k <= x <= S_k + 1 / (a_1 * ... * a_k * (a_k - 1))
    """
    native = _native_cylinder("cylinder_engel", terms)
    if native is not None:
        return native
    if not terms:
        return Fraction(0, 1), Fraction(1, 1)
    prev = 2
    num = 0
    den = 1
    for a in terms:
        if a < prev:
            raise ValueError(f"Engel terms must be non-decreasing >= 2; got {a} after {prev}")
        prev = a
        den *= a
        num = num * a + 1
    last = terms[-1] - 1
    return Fraction(num, den), Fraction(num * last + 1, den * last)


def cylinder_from_pierce(terms: Sequence[int]) -> tuple[Fraction, Fraction]:
    """Return exact cylinder ``(lo, hi)`` for Pierce prefix ``[b_1, ..., b_k]``.

    Requires ``1 <= b_1 < b_2 < ... < b_k``. Because the Pierce series is
    strictly alternating with strictly decreasing terms, the true value lies
    between ``S_k`` and ``S_k + (-1)**k / (b_1 * ... * b_k * (b_k + 1))``.
    """
    native = _native_cylinder("cylinder_pierce", terms)
    if native is not None:
        return native
    if not terms:
        return Fraction(0, 1), Fraction(1, 1)
    prev = 0
    # S_j = num / den over den = b_1 * ... * b_j, reduced once at the end: a gcd per term
    # took four fifths of the time (V421-5.1).
    num = 0
    den = 1
    for idx, b in enumerate(terms):
        if b <= prev:
            raise ValueError(f"Pierce terms must be strictly increasing >= 1; got {b} after {prev}")
        prev = b
        den *= b
        if type(b) is not int:
            Fraction(1, den)  # TypeError at the first term that is not rational
        num = num * b + (1 if idx % 2 == 0 else -1)
    last = terms[-1] + 1
    s = Fraction(num, den)
    if len(terms) % 2 == 1:
        # Next term is subtracted: true value lies in [S_k - tail, S_k].
        return Fraction(num * last - 1, den * last), s
    # Next term is added: true value lies in [S_k, S_k + tail].
    return s, Fraction(num * last + 1, den * last)


def cylinder_from_cf(terms: Sequence[int]) -> tuple[Fraction, Fraction]:
    """Return exact cylinder ``(lo, hi)`` for CF prefix ``[a_0; a_1, ..., a_k]``.

    Requires ``a_i >= 1`` for ``i >= 1``. The cylinder endpoints are the
    convergent ``p_k / q_k`` and the mediant ``(p_k + p_{k-1}) / (q_k + q_{k-1})``.
    """
    native = _native_cylinder("cylinder_cf", terms)
    if native is not None:
        return native
    if not terms:
        raise ValueError("continued fraction prefix must contain at least a_0")
    if len(terms) == 1:
        a0 = terms[0]
        return Fraction(a0, 1), Fraction(a0 + 1, 1)
    p_prev, p_cur = 1, terms[0]
    q_prev, q_cur = 0, 1
    for a in terms[1:]:
        if a < 1:
            raise ValueError(f"continued fraction partial quotients must be >= 1; got {a}")
        p_prev, p_cur = p_cur, a * p_cur + p_prev
        q_prev, q_cur = q_cur, a * q_cur + q_prev
    e1 = Fraction(p_cur, q_cur)
    e2 = Fraction(p_cur + p_prev, q_cur + q_prev)
    return (e1, e2) if e1 <= e2 else (e2, e1)


def cylinder_from_luroth(terms: Sequence[int]) -> tuple[Fraction, Fraction]:
    """Return exact cylinder ``(lo, hi)`` for Luroth prefix ``[d_1, ..., d_k]``.

    Requires ``d_i >= 2``. Every x in ``(0, 1]`` with this Luroth prefix lies
    in ``[L_k, L_k + prod_{i=1}^k 1 / (d_i * (d_i - 1))]``.
    """
    native = _native_cylinder("cylinder_luroth", terms)
    if native is not None:
        return native
    if not terms:
        return Fraction(0, 1), Fraction(1, 1)
    # L_j = num / den, where 1 / den is the width of the cylinder after j digits; reduced
    # once at the end, as in cylinder_from_pierce.
    num = 0
    den = 1
    for d in terms:
        if d < 2:
            raise ValueError(f"Luroth digits must be >= 2; got {d}")
        if type(d) is not int:
            Fraction(1, d)  # TypeError at the first digit that is not rational
        num = (num * d + 1) * (d - 1)
        den *= d * (d - 1)
    return Fraction(num, den), Fraction(num + 1, den)


def predict_decimal_from_rational_interval(
    lo: Fraction,
    hi: Fraction,
    *,
    max_digits: int = 10_000,
) -> DecimalPrediction:
    """Extract all decimal digits frozen by the exact rational interval ``[lo, hi]``."""
    if (
        type(lo) is Fraction
        and type(hi) is Fraction
        and type(max_digits) is int
        and 0 <= max_digits <= _I64_MAX
    ):
        out = _backend.call_native(
            "predict_decimal",
            (lo.numerator, lo.denominator),
            (hi.numerator, hi.denominator),
            max_digits,
        )
        if out is not None:
            frozen, negative, int_part, frozen_digits, next_digits = out
            if not frozen:
                return DecimalPrediction(
                    guaranteed_decimal="",
                    certified_fractional_digits=0,
                    lo=lo,
                    hi=hi,
                    next_digit_range=None,
                )
            sign = "-" if negative else ""
            text = f"{sign}{int_part}.{frozen_digits}" if frozen_digits else f"{sign}{int_part}"
            return DecimalPrediction(
                guaranteed_decimal=text,
                certified_fractional_digits=len(frozen_digits),
                lo=lo,
                hi=hi,
                next_digit_range=next_digits,
            )
    if lo > hi:
        raise ValueError(f"invalid interval: lo={lo} > hi={hi}")
    if max_digits < 0:
        raise ValueError("max_digits must be non-negative")
    # Handle sign: if interval crosses 0 strictly, no integer digit is frozen.
    if lo < 0 < hi:
        return DecimalPrediction(
            guaranteed_decimal="",
            certified_fractional_digits=0,
            lo=lo,
            hi=hi,
            next_digit_range=None,
        )
    neg = hi <= 0 and lo < 0
    if neg:
        a, b = -hi, -lo
    else:
        a, b = lo, hi

    int_lo = a.numerator // a.denominator
    int_hi = b.numerator // b.denominator
    if int_lo != int_hi:
        return DecimalPrediction(
            guaranteed_decimal="",
            certified_fractional_digits=0,
            lo=lo,
            hi=hi,
            next_digit_range=None,
        )

    rem_lo = a.numerator % a.denominator
    den_lo = a.denominator
    rem_hi = b.numerator % b.denominator
    den_hi = b.denominator

    digits: list[str] = []
    next_range: tuple[int, int] | None = None
    for _ in range(max_digits):
        rem_lo *= 10
        d_lo = rem_lo // den_lo
        rem_lo %= den_lo

        rem_hi *= 10
        d_hi = rem_hi // den_hi
        rem_hi %= den_hi

        if d_lo == d_hi:
            digits.append(str(d_lo))
        else:
            next_range = (d_lo, d_hi)
            break

    sign_str = "-" if neg else ""
    if digits:
        dec_str = f"{sign_str}{int_lo}.{''.join(digits)}"
    else:
        dec_str = f"{sign_str}{int_lo}"
    return DecimalPrediction(
        guaranteed_decimal=dec_str,
        certified_fractional_digits=len(digits),
        lo=lo,
        hi=hi,
        next_digit_range=next_range,
    )


def predict_decimal_from_engel(
    terms: Sequence[int], *, max_digits: int = 10_000
) -> DecimalPrediction:
    """Predict all guaranteed decimal digits from an Engel prefix."""
    lo, hi = cylinder_from_engel(terms)
    return predict_decimal_from_rational_interval(lo, hi, max_digits=max_digits)


def predict_decimal_from_pierce(
    terms: Sequence[int], *, max_digits: int = 10_000
) -> DecimalPrediction:
    """Predict all guaranteed decimal digits from a Pierce prefix."""
    lo, hi = cylinder_from_pierce(terms)
    return predict_decimal_from_rational_interval(lo, hi, max_digits=max_digits)


def predict_decimal_from_cf(
    terms: Sequence[int], *, max_digits: int = 10_000
) -> DecimalPrediction:
    """Predict all guaranteed decimal digits from a continued-fraction prefix."""
    lo, hi = cylinder_from_cf(terms)
    return predict_decimal_from_rational_interval(lo, hi, max_digits=max_digits)


def predict_decimal_from_luroth(
    terms: Sequence[int], *, max_digits: int = 10_000
) -> DecimalPrediction:
    """Predict all guaranteed decimal digits from a Luroth prefix."""
    lo, hi = cylinder_from_luroth(terms)
    return predict_decimal_from_rational_interval(lo, hi, max_digits=max_digits)
