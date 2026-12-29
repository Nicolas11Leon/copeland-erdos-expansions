"""Exact minimal-polynomial algebraic number isolation and interval certification.

Represents integer polynomials ``P(x) = sum_{i=0}^d c_i x^i`` in ``Z[x]`` in
ascending degree order ``(c_0, c_1, ..., c_d)`` with zero floating-point
arithmetic. Provides exact Horner evaluation, derivative, content/primitive part,
sign-preserving pseudo-remainder, polynomial GCD, square-free reduction, Sturm
real-root counting and isolation, integer/rational sign-bisection refinement,
and direct certification into ``ExpansionCertificate`` artifacts via
``certify_rational_interval``.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
import math
from typing import Any

from . import _backend
from .certificate import (
    ExpansionCertificate,
    _ALGORITHM_ALIASES,
    _BUILTIN_ALGORITHMS,
    _common_denominator,
    _rational_interval_terms,
    certify_rational_interval,
)
from .expansions import _NestedCFTerms, _validate_max_terms

_SUPPORTED_ALGORITHMS = frozenset(_BUILTIN_ALGORITHMS)

# The Rust kernels of ceexp-core (contract version 14) run the polynomial gcd, the
# square-free part, the Sturm sequences, the root isolation and the sign bisection of this
# module when the Rust backend is active. Coefficients are exact ints (IntPolynomial checks
# them) and rationals pass as (numerator, denominator) pairs. A kernel refuses what this
# module rejects, and the Python code then raises its own error. A single pseudo-remainder,
# exact division or sign-variation count stays in Python: converting its operands costs
# about as much as the operation (docs/native/contract.md). The gcd, square-free part and
# Sturm sequences do not use gmpy2; the evaluation loops do, and with gmpy2 installed and
# the auto backend they keep the gmpy2 path above a size estimate, in bits (ADR-0005 §4).
# Measured again in 4.2.0 on the integer engine of 4.1.0 (#426; docs/native/contract.md),
# the kernels were faster at every size measured, up to 2**17 bits, but by less at each
# doubling, so the gmpy2 path is kept above that size.
_NATIVE_GMPY2_MAX_EVAL_BITS = 1 << 17


def _native_eval_allowed(bits: int) -> bool:
    """Whether an evaluation loop on operands of about ``bits`` bits may use the kernels."""
    if _backend.native() is None:
        return False
    return not (
        _backend.gmpy2 is not None
        and bits > _NATIVE_GMPY2_MAX_EVAL_BITS
        and _backend.current_backend() == "auto"
    )


# The kernels return normalized fractions. Python 3.12+ can build them without a second
# gcd through this private constructor; elsewhere the public one gives the same value.
_FROM_COPRIME: Any = getattr(Fraction, "_from_coprime_ints", None)


def _fraction(num: int, den: int) -> Fraction:
    """``Fraction(num, den)`` for coprime ``num`` and ``den > 0``."""
    if _FROM_COPRIME is not None:
        q: Fraction = _FROM_COPRIME(num, den)
        return q
    return Fraction(num, den)


def _pair(x: Fraction) -> tuple[int, int]:
    return (x.numerator, x.denominator)


def _poly_bits(p: IntPolynomial) -> int:
    return max((abs(c).bit_length() for c in p.coeffs), default=0)


def _native_poly(kernel: str, *args: Any) -> IntPolynomial | None:
    out = _backend.call_native(kernel, *args)
    return None if out is None else IntPolynomial(out)


def _require_int(value: object, name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError(f"{name} must be an int, got {type(value).__name__}")
    return int(value)


def _to_fraction(value: Fraction | int, name: str) -> Fraction:
    if isinstance(value, bool) or not isinstance(value, Fraction | int):
        raise TypeError(f"{name} must be Fraction or int, got {type(value).__name__}")
    return Fraction(value)


def _sign_int(value: int) -> int:
    if value > 0:
        return 1
    if value < 0:
        return -1
    return 0


def _strip_trailing_zeros(coeffs: Sequence[int]) -> tuple[int, ...]:
    validated = [_require_int(c, "coefficient") for c in coeffs]
    while validated and validated[-1] == 0:
        validated.pop()
    return tuple(validated)


def _eval_homogeneous(coeffs: tuple[int, ...], num: int, den: int) -> tuple[int, int]:
    """Return exact integer ``(acc, den^deg)`` such that ``P(num/den) = acc / den^deg``."""
    if not coeffs:
        return 0, 1
    deg = len(coeffs) - 1
    if deg == 0 or num == 0:
        return coeffs[0], 1

    gmpy2_mod = _backend.gmpy2
    use_gmpy2 = gmpy2_mod is not None and (
        deg >= 4 or num.bit_length() > 64 or den.bit_length() > 64
    )

    if den == 1:
        if use_gmpy2:
            assert gmpy2_mod is not None
            p_m = gmpy2_mod.mpz(num)
            acc_m = gmpy2_mod.mpz(coeffs[-1])
            for c in reversed(coeffs[:-1]):
                acc_m = acc_m * p_m + c
            return int(acc_m), 1
        acc = coeffs[-1]
        for c in reversed(coeffs[:-1]):
            acc = acc * num + c
        return acc, 1

    if use_gmpy2:
        assert gmpy2_mod is not None
        p_m = gmpy2_mod.mpz(num)
        q_m = gmpy2_mod.mpz(den)
        acc_m = gmpy2_mod.mpz(coeffs[-1])
        q_pow_m = gmpy2_mod.mpz(1)
        for c in reversed(coeffs[:-1]):
            q_pow_m *= q_m
            acc_m = acc_m * p_m + gmpy2_mod.mpz(c) * q_pow_m
        return int(acc_m), int(q_pow_m)

    acc = coeffs[-1]
    q_pow = 1
    for c in reversed(coeffs[:-1]):
        q_pow *= den
        acc = acc * num + c * q_pow
    return acc, q_pow


def _sign_at_ratio(coeffs: tuple[int, ...], num: int, den: int) -> int:
    """Exact sign in ``{-1, 0, 1}`` of ``P(num / den)`` for ``den > 0`` without Fraction allocation."""
    if not coeffs:
        return 0
    deg = len(coeffs) - 1
    if deg == 0 or num == 0:
        return _sign_int(coeffs[0])

    gmpy2_mod = _backend.gmpy2
    use_gmpy2 = gmpy2_mod is not None and (
        deg >= 4 or num.bit_length() > 64 or den.bit_length() > 64
    )

    if den == 1:
        if use_gmpy2:
            assert gmpy2_mod is not None
            p_m = gmpy2_mod.mpz(num)
            acc_m = gmpy2_mod.mpz(coeffs[-1])
            for c in reversed(coeffs[:-1]):
                acc_m = acc_m * p_m + c
            return _sign_int(int(acc_m))
        acc = coeffs[-1]
        for c in reversed(coeffs[:-1]):
            acc = acc * num + c
        return _sign_int(acc)

    if use_gmpy2:
        assert gmpy2_mod is not None
        p_m = gmpy2_mod.mpz(num)
        q_m = gmpy2_mod.mpz(den)
        acc_m = gmpy2_mod.mpz(coeffs[-1])
        q_pow_m = gmpy2_mod.mpz(1)
        for c in reversed(coeffs[:-1]):
            q_pow_m *= q_m
            acc_m = acc_m * p_m + gmpy2_mod.mpz(c) * q_pow_m
        if acc_m > 0:
            return 1
        if acc_m < 0:
            return -1
        return 0

    acc = coeffs[-1]
    q_pow = 1
    for c in reversed(coeffs[:-1]):
        q_pow *= den
        acc = acc * num + c * q_pow
    return _sign_int(acc)


@dataclass(frozen=True)
class IntPolynomial:
    """Exact univariate polynomial ``P(x) = sum_{i=0}^d c_i x^i`` in ``Z[x]``.

    Coefficients are stored in ascending power order ``(c_0, c_1, ..., c_d)`` with
    no trailing zero coefficients; the zero polynomial has ``coeffs == ()`` and
    ``degree == -1``.
    """

    coeffs: tuple[int, ...]

    def __init__(self, coeffs: Sequence[int]) -> None:
        object.__setattr__(self, "coeffs", _strip_trailing_zeros(coeffs))

    @classmethod
    def from_descending(cls, coeffs: Sequence[int]) -> IntPolynomial:
        """Construct ``IntPolynomial`` from descending coefficients ``(c_d, ..., c_0)``."""
        return cls(list(reversed(coeffs)))

    @property
    def degree(self) -> int:
        """Polynomial degree (``-1`` for the zero polynomial)."""
        return len(self.coeffs) - 1

    @property
    def is_zero(self) -> bool:
        """Return ``True`` when this is the identically zero polynomial."""
        return not self.coeffs

    @property
    def leading_coeff(self) -> int:
        """Leading coefficient ``c_d``, or ``0`` for the zero polynomial."""
        return self.coeffs[-1] if self.coeffs else 0

    def __bool__(self) -> bool:
        return bool(self.coeffs)

    def __neg__(self) -> IntPolynomial:
        return IntPolynomial([-c for c in self.coeffs])

    def __add__(self, other: IntPolynomial | int) -> IntPolynomial:
        if isinstance(other, int) and not isinstance(other, bool):
            other_p = IntPolynomial((other,))
        elif isinstance(other, IntPolynomial):
            other_p = other
        else:
            return NotImplemented
        n = max(len(self.coeffs), len(other_p.coeffs))
        out = [
            (self.coeffs[i] if i < len(self.coeffs) else 0)
            + (other_p.coeffs[i] if i < len(other_p.coeffs) else 0)
            for i in range(n)
        ]
        return IntPolynomial(out)

    def __radd__(self, other: int) -> IntPolynomial:
        if isinstance(other, int) and not isinstance(other, bool):
            return self + other
        return NotImplemented

    def __sub__(self, other: IntPolynomial | int) -> IntPolynomial:
        if isinstance(other, int) and not isinstance(other, bool):
            return self + (-other)
        if isinstance(other, IntPolynomial):
            return self + (-other)
        return NotImplemented

    def __rsub__(self, other: int) -> IntPolynomial:
        if isinstance(other, int) and not isinstance(other, bool):
            return (-self) + other
        return NotImplemented

    def __mul__(self, other: IntPolynomial | int) -> IntPolynomial:
        if isinstance(other, int) and not isinstance(other, bool):
            if other == 0 or self.is_zero:
                return IntPolynomial(())
            return IntPolynomial([c * other for c in self.coeffs])
        if isinstance(other, IntPolynomial):
            if self.is_zero or other.is_zero:
                return IntPolynomial(())
            out = [0] * (len(self.coeffs) + len(other.coeffs) - 1)
            for i, a in enumerate(self.coeffs):
                if a == 0:
                    continue
                for j, b in enumerate(other.coeffs):
                    out[i + j] += a * b
            return IntPolynomial(out)
        return NotImplemented

    def __rmul__(self, other: int) -> IntPolynomial:
        return self * other

    def eval(self, x: Fraction | int) -> Fraction:
        """Evaluate ``P(x)`` at exact ``Fraction`` or ``int`` via homogeneous Horner.

        Guarantee: Exact.
        """
        xf = _to_fraction(x, "x")
        acc, den_pow = _eval_homogeneous(self.coeffs, xf.numerator, xf.denominator)
        return Fraction(acc, den_pow)

    def __call__(self, x: Fraction | int) -> Fraction:
        return self.eval(x)

    def sign_at(self, x: Fraction | int) -> int:
        """Return exact sign ``-1``, ``0``, or ``+1`` of ``P(x)`` at ``Fraction | int``.

        Guarantee: Exact.
        """
        xf = _to_fraction(x, "x")
        return _sign_at_ratio(self.coeffs, xf.numerator, xf.denominator)

    def derivative(self) -> IntPolynomial:
        """Return the exact formal derivative ``P'(x)`` in ``Z[x]``.

        Guarantee: Exact.
        """
        if len(self.coeffs) <= 1:
            return IntPolynomial(())
        return IntPolynomial([i * c for i, c in enumerate(self.coeffs[1:], start=1)])

    def content(self) -> int:
        """Return the non-negative integer content ``gcd(|c_0|, ..., |c_d|)``.

        Guarantee: Exact.
        """
        if not self.coeffs:
            return 0
        g = 0
        for c in self.coeffs:
            g = math.gcd(g, abs(c))
            if g == 1:
                return 1
        return g

    def primitive_part(self, *, normalize_sign: bool = False) -> IntPolynomial:
        """Divide by positive ``content()``; optionally enforce positive leading coefficient.

        Guarantee: Exact.
        """
        if self.is_zero:
            return self
        cont = self.content()
        if normalize_sign and self.leading_coeff < 0:
            cont = -cont
        if cont == 1:
            return self
        return IntPolynomial([c // cont for c in self.coeffs])

    def pseudo_rem(self, divisor: IntPolynomial, *, preserve_sign: bool = True) -> IntPolynomial:
        """Exact pseudo-remainder of ``self`` divided by ``divisor`` in ``Z[x]``.

        Uses a strictly positive step multiplier ``|lc(divisor)| / gcd(|lc(divisor)|, |lc(rem)|)``
        when ``preserve_sign=True`` (default), so ``M * self = Q * divisor + rem`` holds
        with ``M > 0`` and ``deg(rem) < deg(divisor)``, preserving signs at roots of
        ``divisor`` while curbing coefficient growth.

        Guarantee: Exact.
        """
        if divisor.is_zero:
            raise ZeroDivisionError("polynomial division by zero")
        if self.degree < divisor.degree:
            return self
        rem = list(self.coeffs)
        b = divisor.coeffs
        deg_b = divisor.degree
        lc_b = b[-1]
        abs_lc_b = abs(lc_b)
        sign_lc_b = 1 if lc_b > 0 else -1

        while len(rem) - 1 >= deg_b:
            deg_r = len(rem) - 1
            lc_r = rem[-1]
            if lc_r != 0:
                shift = deg_r - deg_b
                if preserve_sign:
                    g = math.gcd(abs_lc_b, abs(lc_r))
                    alpha = abs_lc_b // g
                    scale_b = sign_lc_b * (lc_r // g)
                else:
                    g = math.gcd(abs_lc_b, abs(lc_r))
                    alpha = lc_b // g
                    scale_b = lc_r // g
                if alpha != 1:
                    rem = [c * alpha for c in rem]
                for i, bi in enumerate(b):
                    rem[i + shift] -= scale_b * bi
            rem.pop()
            while rem and rem[-1] == 0:
                rem.pop()
        return IntPolynomial(rem)

    def exact_div(self, divisor: IntPolynomial) -> IntPolynomial:
        """Return exact quotient ``self / divisor`` in ``Z[x]``, or raise ``ValueError``.

        Guarantee: Exact.
        """
        if divisor.is_zero:
            raise ZeroDivisionError("polynomial division by zero")
        if self.is_zero:
            return self
        if self.degree < divisor.degree:
            raise ValueError("polynomial is not divisible by divisor in Z[x]")
        rem = list(self.coeffs)
        b = divisor.coeffs
        deg_b = divisor.degree
        lc_b = b[-1]
        quot = [0] * (self.degree - deg_b + 1)
        for deg_r in range(self.degree, deg_b - 1, -1):
            coeff = rem[deg_r]
            if coeff == 0:
                continue
            q_i, r_i = divmod(coeff, lc_b)
            if r_i != 0:
                raise ValueError("polynomial is not divisible by divisor in Z[x]")
            shift = deg_r - deg_b
            quot[shift] = q_i
            for i, bi in enumerate(b):
                rem[i + shift] -= q_i * bi
        if any(c != 0 for c in rem):
            raise ValueError("polynomial is not divisible by divisor in Z[x]")
        return IntPolynomial(quot)

    def gcd(self, other: IntPolynomial) -> IntPolynomial:
        """Exact content-preserving GCD in ``Z[x]`` with non-negative leading coefficient.

        Guarantee: Exact.
        """
        if isinstance(other, IntPolynomial) and not self.is_zero and not other.is_zero:
            native = _native_poly("poly_gcd", self.coeffs, other.coeffs)
            if native is not None:
                return native
        if self.is_zero:
            return other.primitive_part(normalize_sign=True) * other.content()
        if other.is_zero:
            return self.primitive_part(normalize_sign=True) * self.content()
        g_cont = math.gcd(self.content(), other.content())
        a = self.primitive_part(normalize_sign=True)
        b = other.primitive_part(normalize_sign=True)
        while not b.is_zero:
            rem = a.pseudo_rem(b, preserve_sign=True)
            a = b
            b = rem.primitive_part(normalize_sign=True)
        return a.primitive_part(normalize_sign=True) * g_cont

    def square_free_part(self) -> IntPolynomial:
        """Return primitive square-free polynomial ``P / gcd(P, P')`` sharing all roots.

        Guarantee: Exact.
        """
        if self.is_zero:
            return self
        if self.degree == 0:
            return IntPolynomial((1 if self.coeffs[0] > 0 else -1,))
        native = _native_poly("poly_square_free_part", self.coeffs)
        if native is not None:
            return native
        g = self.gcd(self.derivative())
        return self.exact_div(g).primitive_part()

    def cauchy_bound(self) -> int:
        """Return integer ``B >= 1`` such that every root ``r`` satisfies ``|r| < B``.

        Guarantee: Exact.
        """
        if self.degree <= 0:
            return 1
        abs_lc = abs(self.leading_coeff)
        max_num = max((abs(c) for c in self.coeffs[:-1]), default=0)
        if max_num == 0:
            return 1
        return 1 + (max_num + abs_lc - 1) // abs_lc


def _as_poly(poly: IntPolynomial | Sequence[int]) -> IntPolynomial:
    if isinstance(poly, IntPolynomial):
        return poly
    return IntPolynomial(poly)


def poly_eval(poly: IntPolynomial | Sequence[int], x: Fraction | int) -> Fraction:
    """Evaluate ``poly(x)`` exactly at ``Fraction`` or ``int``.

    Guarantee: Exact.
    """
    return _as_poly(poly).eval(x)


def poly_sign(poly: IntPolynomial | Sequence[int], x: Fraction | int) -> int:
    """Return exact sign ``-1``, ``0``, or ``+1`` of ``poly(x)``.

    Guarantee: Exact.
    """
    return _as_poly(poly).sign_at(x)


def poly_derivative(poly: IntPolynomial | Sequence[int]) -> IntPolynomial:
    """Return the exact derivative polynomial in ``Z[x]``.

    Guarantee: Exact.
    """
    return _as_poly(poly).derivative()


def poly_content(poly: IntPolynomial | Sequence[int]) -> int:
    """Return the non-negative content of ``poly``.

    Guarantee: Exact.
    """
    return _as_poly(poly).content()


def poly_primitive_part(
    poly: IntPolynomial | Sequence[int], *, normalize_sign: bool = False
) -> IntPolynomial:
    """Return the primitive part of ``poly``.

    Guarantee: Exact.
    """
    return _as_poly(poly).primitive_part(normalize_sign=normalize_sign)


def poly_pseudo_rem(
    dividend: IntPolynomial | Sequence[int],
    divisor: IntPolynomial | Sequence[int],
    *,
    preserve_sign: bool = True,
) -> IntPolynomial:
    """Return the exact pseudo-remainder of ``dividend`` divided by ``divisor``.

    Guarantee: Exact.
    """
    return _as_poly(dividend).pseudo_rem(_as_poly(divisor), preserve_sign=preserve_sign)


def poly_gcd(
    a: IntPolynomial | Sequence[int], b: IntPolynomial | Sequence[int]
) -> IntPolynomial:
    """Return exact content-preserving GCD in ``Z[x]``.

    Guarantee: Exact.
    """
    return _as_poly(a).gcd(_as_poly(b))


def poly_square_free_part(poly: IntPolynomial | Sequence[int]) -> IntPolynomial:
    """Return the primitive square-free part of ``poly``.

    Guarantee: Exact.
    """
    return _as_poly(poly).square_free_part()


def sturm_sequence(
    poly: IntPolynomial | Sequence[int], *, square_free: bool = True
) -> tuple[IntPolynomial, ...]:
    """Compute an exact sign-preserving primitive Sturm sequence for ``poly``.

    Guarantee: Exact.
    """
    p = _as_poly(poly)
    if p.is_zero:
        raise ValueError("sturm_sequence is undefined for the zero polynomial")
    native = _backend.call_native("sturm_sequence", p.coeffs, bool(square_free))
    if native is not None:
        return tuple(IntPolynomial(c) for c in native)
    p = p.square_free_part() if square_free else p.primitive_part()
    if p.degree == 0:
        return (p,)
    seq: list[IntPolynomial] = [p, p.derivative().primitive_part()]
    while seq[-1].degree > 0:
        rem = seq[-2].pseudo_rem(seq[-1], preserve_sign=True)
        if rem.is_zero:
            break
        seq.append((-rem).primitive_part())
    return tuple(seq)


def _count_sign_changes(signs: Sequence[int]) -> int:
    changes = 0
    prev = 0
    for s in signs:
        if s == 0:
            continue
        if prev != 0 and s != prev:
            changes += 1
        prev = s
    return changes


def sturm_variations_at(sequence: Sequence[IntPolynomial], x: Fraction | int) -> int:
    """Count sign variations of a Sturm sequence evaluated at exact rational ``x``.

    Guarantee: Exact.
    """
    xf = _to_fraction(x, "x")
    signs = [s.sign_at(xf) for s in sequence]
    return _count_sign_changes(signs)


def sturm_variations_at_inf(sequence: Sequence[IntPolynomial], *, positive: bool = True) -> int:
    """Count sign variations of a Sturm sequence at ``+inf`` or ``-inf``.

    Guarantee: Exact.
    """
    signs: list[int] = []
    for s in sequence:
        if s.is_zero:
            continue
        lc_sign = 1 if s.leading_coeff > 0 else -1
        if positive or s.degree % 2 == 0:
            signs.append(lc_sign)
        else:
            signs.append(-lc_sign)
    return _count_sign_changes(signs)


def count_real_roots(
    poly: IntPolynomial | Sequence[int],
    lo: Fraction | int | None = None,
    hi: Fraction | int | None = None,
    *,
    closed_lo: bool = True,
    closed_hi: bool = True,
) -> int:
    """Count distinct real roots of ``poly`` in ``[lo, hi]`` (or all ``R`` when unbounded).

    Guarantee: Exact (via Sturm's theorem on ``square_free_part(poly)``).
    """
    p = _as_poly(poly)
    if p.is_zero:
        raise ValueError("zero polynomial has infinitely many roots")
    p_sf = p.square_free_part()
    if p_sf.degree <= 0:
        return 0
    seq = sturm_sequence(p_sf, square_free=False)
    if lo is None and hi is None:
        return sturm_variations_at_inf(seq, positive=False) - sturm_variations_at_inf(
            seq, positive=True
        )
    lo_f = _to_fraction(lo, "lo") if lo is not None else None
    hi_f = _to_fraction(hi, "hi") if hi is not None else None
    if lo_f is not None and hi_f is not None:
        if hi_f < lo_f:
            raise ValueError(f"hi must be >= lo, got lo={lo_f}, hi={hi_f}")
        if hi_f == lo_f:
            return 1 if (closed_lo and closed_hi and p_sf.sign_at(lo_f) == 0) else 0

    v_lo = (
        sturm_variations_at_inf(seq, positive=False)
        if lo_f is None
        else sturm_variations_at(seq, lo_f)
    )
    v_hi = (
        sturm_variations_at_inf(seq, positive=True)
        if hi_f is None
        else sturm_variations_at(seq, hi_f)
    )
    half_open = v_lo - v_hi
    has_lo = 1 if (lo_f is not None and closed_lo and p_sf.sign_at(lo_f) == 0) else 0
    has_hi_exclude = 1 if (hi_f is not None and not closed_hi and p_sf.sign_at(hi_f) == 0) else 0
    return half_open + has_lo - has_hi_exclude


def isolate_roots(
    poly: IntPolynomial | Sequence[int],
    lo: Fraction | int | None = None,
    hi: Fraction | int | None = None,
) -> tuple[tuple[Fraction, Fraction], ...]:
    """Isolate all distinct real roots of ``poly`` in ``[lo, hi]`` (or all ``R``).

    Returns sorted non-overlapping rational intervals ``((a_1, b_1), ..., (a_k, b_k))``.
    Exact rational endpoints or bisection midpoints that hit roots are returned as
    degenerate point intervals ``(r, r)``; all remaining intervals satisfy ``a_i < b_i``
    and ``P_sf(a_i) * P_sf(b_i) < 0`` with a unique simple root in ``(a_i, b_i)``.

    Guarantee: Exact (Sturm sequence + exact rational bisection).
    """
    p = _as_poly(poly)
    if p.is_zero:
        raise ValueError("zero polynomial has infinitely many roots")
    p_sf = p.square_free_part()
    if p_sf.degree <= 0:
        return ()

    if lo is None or hi is None:
        bound = Fraction(p_sf.cauchy_bound())
        a = -bound if lo is None else _to_fraction(lo, "lo")
        b = bound if hi is None else _to_fraction(hi, "hi")
    else:
        a = _to_fraction(lo, "lo")
        b = _to_fraction(hi, "hi")

    if b < a:
        raise ValueError(f"hi must be >= lo, got lo={a}, hi={b}")

    if p_sf.degree == 1:
        root = Fraction(-p_sf.coeffs[0], p_sf.coeffs[1])
        if a <= root <= b:
            return ((root, root),)
        return ()

    if _native_eval_allowed(
        p_sf.degree * max(a.denominator.bit_length(), b.denominator.bit_length(), 64)
        + _poly_bits(p_sf)
    ):
        native = _backend.call_native("isolate_roots", p_sf.coeffs, _pair(a), _pair(b))
        if native is not None:
            return tuple(
                (_fraction(*lo_pair), _fraction(*hi_pair)) for lo_pair, hi_pair in native
            )
    seq = sturm_sequence(p_sf, square_free=False)
    roots: list[tuple[Fraction, Fraction]] = []

    has_a = p_sf.sign_at(a) == 0
    if has_a:
        roots.append((a, a))
    if a == b:
        return tuple(roots)

    has_b = p_sf.sign_at(b) == 0
    v_a = sturm_variations_at(seq, a)
    v_b = sturm_variations_at(seq, b)

    # Stack items: ("interval", u, v, v_u, v_v, has_u, has_v) or ("point", r)
    stack: list[
        tuple[str, Fraction, Fraction, int, int, bool, bool] | tuple[str, Fraction]
    ] = [("interval", a, b, v_a, v_b, has_a, has_b)]

    while stack:
        item = stack.pop()
        if item[0] == "point":
            r_pt = item[1]
            assert isinstance(r_pt, Fraction)
            roots.append((r_pt, r_pt))
            continue
        assert len(item) == 7
        _, u, v, v_u, v_v, has_u, has_v = item
        n_open = (v_u - v_v) - (1 if has_v else 0)
        if n_open <= 0:
            continue
        if n_open == 1 and not has_u and not has_v:
            roots.append((u, v))
            continue
        mid = (u + v) / 2
        v_mid = sturm_variations_at(seq, mid)
        has_mid = p_sf.sign_at(mid) == 0
        stack.append(("interval", mid, v, v_mid, v_v, has_mid, has_v))
        if has_mid:
            stack.append(("point", mid))
        stack.append(("interval", u, mid, v_u, v_mid, has_u, has_mid))

    if has_b:
        roots.append((b, b))
    return tuple(roots)


def _simplest_rational_between(lo: Fraction, hi: Fraction) -> Fraction:
    """Return the unique rational ``p/q`` in ``(lo, hi)`` with minimal denominator ``q``."""
    if lo >= hi:
        raise ValueError(f"require lo < hi, got lo={lo}, hi={hi}")
    if lo < 0 < hi:
        return Fraction(0)
    if hi <= 0:
        return -_simplest_rational_between(-hi, -lo)

    a_n, a_d = lo.numerator, lo.denominator
    b_n, b_d = hi.numerator, hi.denominator
    p0, p1 = 1, 0
    q0, q1 = 0, 1

    while True:
        fa, ra = divmod(a_n, a_d)
        fb, rb = divmod(b_n, b_d)
        if fa != fb:
            if fb > fa + 1 or (fb == fa + 1 and rb > 0):
                k = fa + 1
                return Fraction(p0 * k + p1, q0 * k + q1)
            if ra == 0:
                num = p0 * (2 * fa + 1) + 2 * p1
                den = q0 * (2 * fa + 1) + 2 * q1
                return Fraction(num, den)
            p0, p1 = p0 * fa + p1, p0
            q0, q1 = q0 * fa + q1, q0
            a_n, a_d, b_n, b_d = 1, 1, a_d, ra
            continue
        if ra == 0:
            m = b_d // rb + 1
            num = p0 * (fa * m + 1) + p1 * m
            den = q0 * (fa * m + 1) + q1 * m
            return Fraction(num, den)
        p0, p1 = p0 * fa + p1, p0
        q0, q1 = q0 * fa + q1, q0
        a_n, a_d, b_n, b_d = b_d, rb, a_d, ra


def _prepare_isolating_interval(
    poly: IntPolynomial | Sequence[int],
    lo: Fraction | int,
    hi: Fraction | int,
    *,
    verify_unique: bool = True,
) -> tuple[IntPolynomial, Fraction, Fraction]:
    """Validate ``[lo, hi]`` on ``square_free_part(poly)`` and snap degree-1/endpoint roots."""
    p = _as_poly(poly)
    if p.is_zero:
        raise ValueError("zero polynomial has infinitely many roots")
    p_sf = p.square_free_part()
    if p_sf.degree <= 0:
        raise ValueError("polynomial has no roots")

    lo_f = _to_fraction(lo, "lo")
    hi_f = _to_fraction(hi, "hi")
    if hi_f < lo_f:
        raise ValueError(f"hi must be >= lo, got lo={lo_f}, hi={hi_f}")

    if verify_unique:
        n_roots = count_real_roots(p_sf, lo_f, hi_f)
        if n_roots != 1:
            raise ValueError(
                f"interval [{lo_f}, {hi_f}] contains {n_roots} real root(s); expected 1"
            )

    s_lo = p_sf.sign_at(lo_f)
    if s_lo == 0:
        return p_sf, lo_f, lo_f
    if lo_f == hi_f:
        raise ValueError(f"point interval [{lo_f}, {hi_f}] is not a root")
    s_hi = p_sf.sign_at(hi_f)
    if s_hi == 0:
        return p_sf, hi_f, hi_f
    if s_lo * s_hi > 0:
        raise ValueError(
            f"polynomial has the same sign at endpoints [{lo_f}, {hi_f}]; "
            "cannot apply sign bisection"
        )
    if p_sf.degree == 1:
        root = Fraction(-p_sf.coeffs[0], p_sf.coeffs[1])
        if lo_f <= root <= hi_f:
            return p_sf, root, root
    return p_sf, lo_f, hi_f


def _compute_width_target(
    precision_bits: int | None, tol: Fraction | int | None
) -> Fraction | None:
    targets: list[Fraction] = []
    if precision_bits is not None:
        bits = _require_int(precision_bits, "precision_bits")
        if bits < 0:
            raise ValueError(f"precision_bits must be >= 0, got {bits}")
        targets.append(Fraction(1, 1 << bits))
    if tol is not None:
        tol_f = _to_fraction(tol, "tol")
        if tol_f <= 0:
            raise ValueError(f"tol must be > 0, got {tol_f}")
        targets.append(tol_f)
    if not targets:
        return None
    return min(targets)


def _native_bisect(
    p_sf: IntPolynomial,
    lo_f: Fraction,
    hi_f: Fraction,
    width_target: Fraction | None,
    max_steps: int | None,
    check_simplest: bool,
) -> tuple[Fraction, Fraction, int] | None:
    """``_bisect_loop`` by the Rust kernel, or None to run the Python loop."""
    if max_steps is not None and type(max_steps) is not int:
        return None
    if width_target is None and max_steps is None:
        return None
    # The midpoints end with about this many bits: the starting denominators plus one bit
    # per step, until the width target or the step limit stops the loop.
    steps_bits = width_target.denominator.bit_length() if width_target is not None else 0
    if max_steps is not None:
        steps_bits = min(steps_bits, max_steps) if width_target is not None else max_steps
    den_bits = max(lo_f.denominator.bit_length(), hi_f.denominator.bit_length()) + steps_bits
    if not _native_eval_allowed(p_sf.degree * den_bits + _poly_bits(p_sf)):
        return None
    out = _backend.call_native(
        "root_bisect",
        p_sf.coeffs,
        _pair(lo_f),
        _pair(hi_f),
        None if width_target is None else _pair(width_target),
        max_steps,
        bool(check_simplest),
    )
    if out is None:
        return None
    lo_pair, hi_pair, steps = out
    return _fraction(*lo_pair), _fraction(*hi_pair), int(steps)


def _iroot_from_above(radicand: int, n: int, upper: int) -> int:
    """``floor(radicand ** (1/n))`` for ``radicand >= 0`` and ``n >= 2``, given ``upper >= 1``
    at or above it.

    Integer Newton steps from above never fall below the root and decrease until they reach
    it, so a close ``upper`` (the previous bracket of a bisection) takes one or two steps.
    """
    if radicand == 0:
        return 0
    x, n1 = upper, n - 1
    while True:
        y = (n1 * x + radicand // x**n1) // n
        if y >= x:
            return x
        x = y


def _cell_fraction(num: int, odd: int, twos: int) -> Fraction:
    """``num / (odd * 2^twos)`` in lowest terms, for an odd ``odd >= 1`` (#431).

    The gcd with the denominator is a power of two times ``gcd(num, odd)``: a division by the
    short odd part of the denominator instead of a gcd of two long integers.
    """
    if num == 0:
        return Fraction(0)
    t = min((num & -num).bit_length() - 1, twos)
    num >>= t
    g = math.gcd(num, odd)
    if g != 1:
        num //= g
        odd //= g
    return _fraction(num, odd << (twos - t))


def _binomial_root(coeffs: tuple[int, ...]) -> tuple[int, int, int] | None:
    """``(n, num, den)`` when ``coeffs`` is ``c_0 + c_n x^n`` with ``n >= 2``, real roots, and
    no rational root: every real root ``x`` then has ``|x|^n = num / den`` in lowest terms.
    None for every other polynomial, which keeps the bisection by signs (#431).
    """
    n = len(coeffs) - 1
    if n < 2 or not coeffs[0] or any(coeffs[1:-1]):
        return None
    c0, cn = coeffs[0], coeffs[-1]
    if n % 2 == 0 and (c0 > 0) == (cn > 0):
        return None  # c_0 + c_n x^n keeps the sign of c_0: no real root.
    g = math.gcd(c0, cn)
    num, den = abs(c0) // g, abs(cn) // g
    # A root p/q in lowest terms has p^n = num and q^n = den (rational root theorem).
    if all(
        _iroot_from_above(v, n, 1 << -(-v.bit_length() // n)) ** n == v for v in (num, den)
    ):
        return None
    return n, num, den


def _closed_form_steps(
    width: int, den: int, width_target: Fraction | None, max_steps: int | None
) -> int | None:
    """The steps ``_bisect_loop`` takes from an interval of width ``width / den`` that never
    meets a root: the least ``k`` with ``width / den / 2^k <= width_target``, capped by
    ``max_steps``. None when neither rule stops it.
    """
    by_width: int | None = None
    if width_target is not None and width_target > 0:
        x = width * width_target.denominator
        y = width_target.numerator * den
        k = max(0, x.bit_length() - y.bit_length())
        while (y << k) < x:
            k += 1
        while k > 0 and (y << (k - 1)) >= x:
            k -= 1
        by_width = k
    if max_steps is None:
        return by_width
    cap = max(max_steps, 0)
    return cap if by_width is None else min(by_width, cap)


def _binomial_bisect(
    p_sf: IntPolynomial,
    lo_f: Fraction,
    hi_f: Fraction,
    width_target: Fraction | None,
    max_steps: int | None,
) -> tuple[Fraction, Fraction, int] | None:
    """``_bisect_loop`` in closed form for the binomials of ``_binomial_root`` (#431).

    Over a common denominator ``den``, the loop keeps after ``s`` steps the cell
    ``[(A + j w) / C, (A + (j + 1) w) / C]`` that holds the root ``x``, with ``C = den * 2^s``,
    ``A = lo * C`` and ``w = (hi - lo) * den``: no midpoint and no simplest rational of a cell
    is a root, since ``x`` is irrational. So ``j = floor((x C - A) / w) = (floor(x C) - A) // w``,
    and ``floor(|x| C)`` is the integer n-th root of ``floor(num C^n / den)``. The signs at both
    ends of the cell are then checked, which proves it is the cell the loop keeps; None hands
    any other case back to the loop.
    """
    if max_steps is not None and type(max_steps) is not int:
        return None
    root = _binomial_root(p_sf.coeffs)
    if root is None:
        return None
    n, num, den_x = root
    coeffs = p_sf.coeffs
    s_lo = _sign_at_ratio(coeffs, lo_f.numerator, lo_f.denominator)
    s_hi = _sign_at_ratio(coeffs, hi_f.numerator, hi_f.denominator)
    if s_lo * s_hi >= 0:
        return None
    den = math.lcm(lo_f.denominator, hi_f.denominator)
    lo_v = lo_f.numerator * (den // lo_f.denominator)
    hi_v = hi_f.numerator * (den // hi_f.denominator)
    width = hi_v - lo_v
    steps = _closed_form_steps(width, den, width_target, max_steps)
    if steps is None:
        return None
    if steps == 0:
        return lo_f, hi_f, 0
    scale = den << steps
    lo_s = lo_v << steps
    # The only root in (lo, hi) is positive when lo >= 0, or when 0 lies inside and p(0) = c_0
    # has the sign of p(lo).
    positive = lo_f >= 0 or (hi_f > 0 and _sign_int(coeffs[0]) == s_lo)
    gmpy2_mod = _backend.gmpy2
    if gmpy2_mod is not None:
        radicand = gmpy2_mod.mpz(num) * gmpy2_mod.mpz(scale) ** n // den_x
        r = int(gmpy2_mod.iroot(radicand, n)[0])
    else:
        r = _iroot_from_above(num * scale**n // den_x, n, (hi_v if positive else -lo_v) << steps)
    floor_x = r if positive else -r - 1
    j = (floor_x - lo_s) // width
    if j < 0 or j >> steps:
        return None
    cell_lo = lo_s + j * width
    cell_hi = cell_lo + width
    if (
        _sign_at_ratio(coeffs, cell_lo, scale) != s_lo
        or _sign_at_ratio(coeffs, cell_hi, scale) != s_hi
    ):
        return None
    twos = (den & -den).bit_length() - 1
    odd = den >> twos
    return _cell_fraction(cell_lo, odd, twos + steps), _cell_fraction(cell_hi, odd, twos + steps), steps


def _bisect_loop(
    p_sf: IntPolynomial,
    lo_f: Fraction,
    hi_f: Fraction,
    *,
    width_target: Fraction | None = None,
    max_steps: int | None = None,
    check_simplest: bool = True,
) -> tuple[Fraction, Fraction, int]:
    """Exact integer-scaled sign bisection on ``[lo_f, hi_f]``."""
    if lo_f == hi_f:
        return lo_f, hi_f, 0
    native = _native_bisect(p_sf, lo_f, hi_f, width_target, max_steps, check_simplest)
    if native is not None:
        return native
    closed = _binomial_bisect(p_sf, lo_f, hi_f, width_target, max_steps)
    if closed is not None:
        return closed

    if check_simplest:
        cand = _simplest_rational_between(lo_f, hi_f)
        s_cand = p_sf.sign_at(cand)
        if s_cand == 0:
            return cand, cand, 0

    s_lo = p_sf.sign_at(lo_f)
    den = math.lcm(lo_f.denominator, hi_f.denominator)
    lo_num = lo_f.numerator * (den // lo_f.denominator)
    hi_num = hi_f.numerator * (den // hi_f.denominator)

    use_gmpy2 = _backend.gmpy2 is not None
    if use_gmpy2:
        assert _backend.gmpy2 is not None
        mpz = _backend.gmpy2.mpz
        lo_v: int = mpz(lo_num)
        hi_v: int = mpz(hi_num)
        den_v: int = mpz(den)
    else:
        lo_v, hi_v, den_v = lo_num, hi_num, den

    wt_num = width_target.numerator if width_target is not None else 0
    wt_den = width_target.denominator if width_target is not None else 1

    steps = 0
    while True:
        if width_target is not None and (hi_v - lo_v) * wt_den <= wt_num * den_v:
            break
        if max_steps is not None and steps >= max_steps:
            break
        if ((lo_v + hi_v) & 1) == 0:
            mid_v = (lo_v + hi_v) >> 1
        else:
            lo_v <<= 1
            hi_v <<= 1
            den_v <<= 1
            mid_v = (lo_v + hi_v) >> 1
        steps += 1
        s_mid = _sign_at_ratio(p_sf.coeffs, int(mid_v), int(den_v))
        if s_mid == 0:
            exact = Fraction(int(mid_v), int(den_v))
            return exact, exact, steps
        if s_mid == s_lo:
            lo_v = mid_v
        else:
            hi_v = mid_v

    lo_out = Fraction(int(lo_v), int(den_v))
    hi_out = Fraction(int(hi_v), int(den_v))
    if check_simplest and steps > 0 and lo_out < hi_out:
        cand = _simplest_rational_between(lo_out, hi_out)
        if p_sf.sign_at(cand) == 0:
            return cand, cand, steps
    return lo_out, hi_out, steps


def refine_root(
    poly: IntPolynomial | Sequence[int],
    lo: Fraction | int,
    hi: Fraction | int,
    *,
    precision_bits: int | None = 128,
    tol: Fraction | int | None = None,
    verify_unique: bool = True,
) -> tuple[Fraction, Fraction]:
    """Refine an isolating interval ``[lo, hi]`` for a real root of ``poly``.

    Performs exact integer/rational sign bisection (with exact endpoint, midpoint,
    and simplest-rational root snapping) until ``lo == hi`` or ``hi - lo`` is at
    most ``min(2^-precision_bits, tol)``.

    Guarantee: Exact.
    """
    p_sf, lo_f, hi_f = _prepare_isolating_interval(poly, lo, hi, verify_unique=verify_unique)
    width_target = _compute_width_target(precision_bits, tol)
    if width_target is None:
        width_target = Fraction(1, 1 << 128)
    lo_out, hi_out, _ = _bisect_loop(
        p_sf, lo_f, hi_f, width_target=width_target, check_simplest=True
    )
    return lo_out, hi_out


@dataclass(frozen=True)
class AlgebraicCertification:
    """Certified rational root enclosure and ``ExpansionCertificate`` for a polynomial root."""

    polynomial: IntPolynomial
    lo: Fraction
    hi: Fraction
    certificate: ExpansionCertificate
    exact_rational: bool
    bisection_steps: int

    @property
    def bounds(self) -> tuple[Fraction, Fraction]:
        """Exact rational isolating bounds ``(lo, hi)``."""
        return (self.lo, self.hi)

    @property
    def terms(self) -> tuple[int, ...]:
        """Certified expansion terms."""
        return self.certificate.terms

    @property
    def width(self) -> Fraction:
        """Exact width ``hi - lo`` of the certified root interval."""
        return self.hi - self.lo


def _canonical_algorithm(expansion: str) -> str:
    if not isinstance(expansion, str) or not expansion:
        raise TypeError("expansion must be a non-empty algorithm name string")
    algo = _ALGORITHM_ALIASES.get(expansion, expansion)
    if algo not in _SUPPORTED_ALGORITHMS:
        valid = ", ".join(sorted(_SUPPORTED_ALGORITHMS))
        raise ValueError(f"unsupported expansion {expansion!r}; expected one of ({valid})")
    return algo


def _narrow_to_domain(
    p_sf: IntPolynomial, lo_f: Fraction, hi_f: Fraction, algo: str
) -> tuple[Fraction, Fraction, int]:
    """Clamp/validate root location against ``algo`` domain and clear boundary endpoints."""
    steps = 0

    if lo_f < 0:
        if hi_f < 0:
            raise ValueError(
                f"root in [{lo_f}, {hi_f}] is negative; ceexp certifies non-negative reals"
            )
        if p_sf.sign_at(0) == 0:
            if algo != "continued_fraction":
                raise ValueError(f"{algo} expansion requires root > 0, got exact root 0")
            return Fraction(0), Fraction(0), 0
        if count_real_roots(p_sf, lo_f, 0, closed_hi=False) == 1:
            raise ValueError(
                f"root in [{lo_f}, {hi_f}] is negative; ceexp certifies non-negative reals"
            )
        lo_f = Fraction(0)

    if lo_f == hi_f:
        if algo in ("engel", "greedy_egyptian") and lo_f <= 0:
            raise ValueError(f"{algo} expansion requires root > 0, got {lo_f}")
        if algo == "pierce" and not (0 < lo_f < 1):
            raise ValueError(f"pierce expansion requires 0 < root < 1, got {lo_f}")
        if algo == "luroth" and not (0 < lo_f <= 1):
            raise ValueError(f"luroth expansion requires 0 < root <= 1, got {lo_f}")
        return lo_f, hi_f, 0

    if algo in ("pierce", "luroth"):
        if lo_f > 1 or (algo == "pierce" and lo_f >= 1):
            upper_br = ")" if algo == "pierce" else "]"
            raise ValueError(f"{algo} expansion requires root in (0, 1{upper_br}")
        if hi_f >= 1:
            if p_sf.sign_at(1) == 0:
                if algo == "pierce":
                    raise ValueError("pierce expansion requires 0 < root < 1, got exact root 1")
                return Fraction(1), Fraction(1), 0
            if count_real_roots(p_sf, 1, hi_f, closed_lo=False) == 1:
                raise ValueError(f"{algo} expansion requires root <= 1")
            hi_f = Fraction(1)

    if algo != "continued_fraction":
        # Clear lo == 0 or hi == 1 (for pierce) so open-domain interval certification succeeds.
        while lo_f < hi_f and (
            lo_f <= 0 or (algo == "pierce" and hi_f >= 1) or (algo == "luroth" and hi_f > 1)
        ):
            lo_f, hi_f, step_inc = _bisect_loop(
                p_sf, lo_f, hi_f, max_steps=1, check_simplest=True
            )
            steps += step_inc
            if lo_f == hi_f:
                return _narrow_to_domain(p_sf, lo_f, hi_f, algo)

    return lo_f, hi_f, steps


def certify_algebraic(
    poly: IntPolynomial | Sequence[int],
    lo: Fraction | int | None = None,
    hi: Fraction | int | None = None,
    *,
    expansion: str = "continued_fraction",
    max_terms: int | None = None,
    target_terms: int | None = None,
    precision_bits: int | None = None,
    tol: Fraction | int | None = None,
    root_index: int | None = None,
    guard: int | None = None,
    verify_unique: bool = True,
    max_bisection_steps: int = 16384,
) -> AlgebraicCertification:
    """Isolate, refine, and certify a real algebraic root into an ``ExpansionCertificate``.

    Accepts either an explicit isolating interval ``[lo, hi]`` or automatic Sturm
    root isolation (selecting ``root_index`` or the unique real root when ``lo`` and
    ``hi`` are omitted). Refines via exact integer/rational sign bisection to the
    requested ``precision_bits`` / ``tol`` and/or until at least ``target_terms`` (or
    ``max_terms`` when no width tolerance is provided) stabilize, or an exact rational
    root is discovered.

    Guarantee: Certified (exact polynomial Sturm isolation, exact rational bisection,
    and formal ``certify_rational_interval`` cylinder proof).
    """
    algo = _canonical_algorithm(expansion)
    max_terms_v = _validate_max_terms(max_terms)
    target_terms_v = _validate_max_terms(target_terms)
    max_steps_v = _require_int(max_bisection_steps, "max_bisection_steps")
    if max_steps_v < 0:
        raise ValueError("max_bisection_steps must be non-negative")

    p_in = _as_poly(poly)
    if p_in.is_zero:
        raise ValueError("zero polynomial has infinitely many roots")

    if lo is None and hi is None:
        isolated = isolate_roots(p_in)
        if not isolated:
            raise ValueError("polynomial has no real roots")
        if root_index is None:
            if len(isolated) != 1:
                raise ValueError(
                    f"polynomial has {len(isolated)} real roots; specify (lo, hi) or root_index"
                )
            lo_init, hi_init = isolated[0]
        else:
            idx = _require_int(root_index, "root_index")
            if idx < -len(isolated) or idx >= len(isolated):
                raise IndexError(
                    f"root_index {idx} out of range for {len(isolated)} real root(s)"
                )
            lo_init, hi_init = isolated[idx]
        p_sf, lo_f, hi_f = _prepare_isolating_interval(
            p_in, lo_init, hi_init, verify_unique=False
        )
    elif lo is not None and hi is not None:
        if root_index is not None:
            isolated = isolate_roots(p_in, lo, hi)
            idx = _require_int(root_index, "root_index")
            if idx < -len(isolated) or idx >= len(isolated):
                raise IndexError(
                    f"root_index {idx} out of range for {len(isolated)} real root(s) in [{lo}, {hi}]"
                )
            lo_init, hi_init = isolated[idx]
            p_sf, lo_f, hi_f = _prepare_isolating_interval(
                p_in, lo_init, hi_init, verify_unique=False
            )
        else:
            p_sf, lo_f, hi_f = _prepare_isolating_interval(
                p_in, lo, hi, verify_unique=verify_unique
            )
    else:
        raise ValueError("provide both lo and hi, or omit both to isolate automatically")

    # From here on lo_f <= hi_f, so the comparisons below are equalities: `<` on two fractions
    # multiplies each numerator by the other denominator, at every step of the loop (#517).
    lo_f, hi_f, total_steps = _narrow_to_domain(p_sf, lo_f, hi_f, algo)

    width_target = _compute_width_target(precision_bits, tol)
    needed_terms: int | None
    if target_terms_v is not None:
        needed_terms = target_terms_v
    elif width_target is None and max_terms_v is not None:
        needed_terms = max_terms_v
    else:
        needed_terms = None

    if width_target is None and needed_terms is None:
        width_target = Fraction(1, 1 << 128)

    if width_target is not None and lo_f != hi_f:
        remaining = max(0, max_steps_v - total_steps)
        lo_f, hi_f, step_inc = _bisect_loop(
            p_sf,
            lo_f,
            hi_f,
            width_target=width_target,
            max_steps=remaining,
            check_simplest=True,
        )
        total_steps += step_inc

    def _eff_max(cur_lo: Fraction, cur_hi: Fraction) -> int | None:
        if cur_lo == cur_hi and algo == "luroth" and max_terms_v is None and needed_terms is not None:
            return needed_terms
        return max_terms_v

    def _certify_bounds(cur_lo: Fraction, cur_hi: Fraction) -> ExpansionCertificate:
        return certify_rational_interval(
            algo,
            cur_lo,
            cur_hi,
            max_terms=_eff_max(cur_lo, cur_hi),
            guard=guard,
        )

    cert = _certify_bounds(lo_f, hi_f)
    if needed_terms is not None and lo_f != hi_f and len(cert.terms) < needed_terms:
        # The loop needs only the number of terms of each cell: it counts them without the
        # certificate and certifies the last cell (#431). Without the kernels, the continued
        # fraction of each cell resumes from the terms of the cell before (_NestedCFTerms).
        counter = (
            _NestedCFTerms(max_terms_v)
            if algo == "continued_fraction"
            and (guard is None or guard == 40)
            and _backend.native() is None
            else None
        )
        n_terms = len(cert.terms)
        while lo_f != hi_f and n_terms < needed_terms:
            if total_steps >= max_steps_v:
                raise ValueError(
                    f"reached max_bisection_steps={max_bisection_steps} with only "
                    f"{n_terms} certified terms (requested {needed_terms})"
                )
            gap = needed_terms - n_terms
            batch = min(max(8, gap * 2), max_steps_v - total_steps)
            lo_f, hi_f, step_inc = _bisect_loop(
                p_sf,
                lo_f,
                hi_f,
                max_steps=batch,
                check_simplest=True,
            )
            total_steps += step_inc
            if counter is not None:
                n_terms = counter.extend(*_common_denominator(lo_f, hi_f))
            else:
                n_terms = len(
                    _rational_interval_terms(
                        algo, lo_f, hi_f, max_terms=_eff_max(lo_f, hi_f), guard=guard
                    )
                )
        cert = _certify_bounds(lo_f, hi_f)
        assert len(cert.terms) == n_terms, (len(cert.terms), n_terms)

    return AlgebraicCertification(
        polynomial=p_in,
        lo=lo_f,
        hi=hi_f,
        certificate=cert,
        exact_rational=(lo_f == hi_f),
        bisection_steps=total_steps,
    )


__all__ = [
    "AlgebraicCertification",
    "IntPolynomial",
    "certify_algebraic",
    "count_real_roots",
    "isolate_roots",
    "poly_content",
    "poly_derivative",
    "poly_eval",
    "poly_gcd",
    "poly_primitive_part",
    "poly_pseudo_rem",
    "poly_sign",
    "poly_square_free_part",
    "refine_root",
    "sturm_sequence",
    "sturm_variations_at",
    "sturm_variations_at_inf",
]
