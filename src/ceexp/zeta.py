"""Outward-rounded Decimal intervals and certified Riemann zeta enclosures.

Provides:
- ``DecimalInterval``: immutable closed ``Decimal`` interval ``[lo, hi]`` with
  strictly outward-rounded arithmetic (``ROUND_FLOOR`` / ``ROUND_CEILING`` via
  isolated ``decimal.Context`` objects; never mutates global state) and
  fixed-precision binary exponentiation (``pow_int``) that avoids expensive
  giant integer-to-fraction conversions.
- ``decimal_zeta_interval(s, digits=50, ...) -> DecimalInterval``: certified
  Euler--Maclaurin enclosure of $\\zeta(s)$ for rational $s \\ne 1$ (including
  integers $s \\ge 2$, rational arguments such as $s = 3/2$ or $s = 2/3$, and
  exact rational non-positive integers $s \\le 0$).
- ``zeta_interval(s, digits=50, ...) -> ExactInterval``: exact rational
  ``ExactInterval`` enclosure of $\\zeta(s)$ composable directly with
  ``ceexp.certify_rational_interval`` and ``ExactInterval``.
"""
from __future__ import annotations

import functools
import math
import threading
from collections.abc import Callable
from dataclasses import dataclass
from decimal import (
    MAX_EMAX,
    MIN_EMIN,
    ROUND_CEILING,
    ROUND_FLOOR,
    ROUND_HALF_EVEN,
    Context,
    Decimal,
)
from fractions import Fraction
from typing import Any

from . import _backend
from .certificate import ExpansionCertificate
from .constant import int_from_digits, int_to_digits
from .experimental.rootchains import _iroot
from .intervals import ExactInterval, RationalLike, _require_int, _to_fraction

_ZERO = Decimal(0)
_ONE = Decimal(1)
_TWO = Decimal(2)
_NEG_ONE = Decimal(-1)

# Exact-integer pow_int fast path only when m**abs(n) fits inside a small bit budget;
# larger powers use fixed-precision outward-rounded binary multiplication (_pow_nonneg),
# avoiding multi-thousand-digit Fraction -> Decimal division bottlenecks.
_EXACT_POW_MAX_EXP = 10_000
_EXACT_POW_MAX_BITS = 256

# Exact integer iroot is faster than Decimal exp/ln only for small denominator q
# (especially q == 2 using C isqrt) and small intermediate digit count q * prec.
_SMALL_IROOT_MAX_Q = 24
_SMALL_IROOT_MAX_DIGITS = 4096

# Rational upper bounds strictly exceeding log10(2) ~ 0.3010299956639812 and
# log2(10) ~ 3.3219280948873623 so bit-length bounds remain rigorous without float.
_LOG10_2_NUM = 30_103
_LOG10_2_DEN = 100_000
_LOG2_10_NUM = 33_219_281
_LOG2_10_DEN = 10_000_000

# Default upper limit on estimated working/result decimal digits to prevent
# accidental multi-million-digit hangs on extreme negative s or extreme pole proximity.
_DEFAULT_MAX_DIGITS = 50_000
_LOG10_2PI_E = math.log10(2.0 * math.pi * math.e)

_BERNOULLI_LOCK = threading.Lock()
_BERNOULLI_EVEN: list[Fraction] = [Fraction(1)]  # _BERNOULLI_EVEN[k] == B_{2k}
# Last column of the tangent-number recurrence: _TANGENT_COLUMN[i] == T(n, i + 1) for the
# largest cached index n = len(_BERNOULLI_EVEN) - 1 (see _ensure_bernoulli_even).
_TANGENT_COLUMN: list[int] = []

# Integers above this size reach Decimal through their decimal string (see _decimal_from_int).
_DECIMAL_DIRECT_MAX_BITS = 2048

# The Rust kernels of ceexp-core (contract version 10) run one Euler--Maclaurin attempt
# (_euler_maclaurin_zeta_once, with the direct sum and the powers it needs), the direct
# path of decimal_zeta_interval for moderately large s and the Bernoulli numbers of this
# module when the Rust backend is active. They repeat the Decimal operations of this module
# one by one and return the same endpoints, exponents included, as decimal strings;
# rationals pass as (numerator, denominator) pairs. Python keeps the choice of the
# parameters, the guards and the error messages. A kernel refuses what it cannot
# reproduce, and the Python code then runs instead.

# Outcomes of one Euler--Maclaurin attempt, numbered as the kernel reports them.
_EM_ENCLOSURE = 0
_EM_REMAINDER = 1
_EM_WIDTH = 2
_EM_TURNED = 3
_EM_NO_BRACKET = 4

# The Bernoulli kernel returns a normalized fraction. Python 3.12+ can build it without a
# second gcd through this private constructor; elsewhere the public one gives the same value.
_FROM_COPRIME: Any = getattr(Fraction, "_from_coprime_ints", None)

# The Bernoulli numbers that the kernel has returned, by index. Converting a numerator to a
# Python int takes longer than a lookup in _BERNOULLI_EVEN, so a repeated lookup is answered
# here; the kernel computes each B_{2k} once, and the Python table stays untouched.
_NATIVE_BERNOULLI: dict[int, Fraction] = {}

__all__ = [
    "DecimalInterval",
    "decimal_zeta_interval",
    "zeta_interval",
]


def _contexts(prec: int) -> tuple[Context, Context]:
    """Return isolated ``(ROUND_FLOOR, ROUND_CEILING)`` Decimal contexts."""
    return (
        Context(prec=prec, rounding=ROUND_FLOOR, Emin=MIN_EMIN, Emax=MAX_EMAX),
        Context(prec=prec, rounding=ROUND_CEILING, Emin=MIN_EMIN, Emax=MAX_EMAX),
    )


def _ensure_bernoulli_even(max_k: int) -> list[Fraction]:
    """Ensure cached exact ``B_{2k}`` values up to index ``max_k`` via integer tangent numbers.

    The tangent numbers ``T_j`` come from the integer recurrence (Brent--Harvey)
    ``T(j, 1) = (j - 1)!``, ``T(j, k) = (j - k) T(j - 1, k) + (j - k + 2) T(j, k - 1)``
    for ``2 <= k <= j``, ``T_j = T(j, j)``, evaluated one column ``j`` at a time. Keeping the
    last column lets every call extend the table without recomputing it, so incremental
    Euler--Maclaurin loops cost O(M^2) integer operations in total. Then
    ``B_{2k} = (-1)^(k-1) 2k T_k / (4^k (4^k - 1))``.
    """
    with _BERNOULLI_LOCK:
        start = len(_BERNOULLI_EVEN)
        if max_k < start:
            return _BERNOULLI_EVEN
        col = _TANGENT_COLUMN
        if len(col) != start - 1:
            # The table was reset without its column: rebuild from the first index.
            del _BERNOULLI_EVEN[1:]
            col.clear()
            start = 1
        gmpy2_mod = _backend.gmpy2
        # Run the recurrence in the active backend's integer type.
        if gmpy2_mod is not None:
            if col and type(col[0]) is int:
                col[:] = [gmpy2_mod.mpz(v) for v in col]
            one: int = gmpy2_mod.mpz(1)
        else:
            if col and type(col[0]) is not int:
                col[:] = [int(v) for v in col]
            one = 1
        for j in range(start, max_k + 1):
            if j == 1:
                v = one
                new = [v]
            else:
                v = (j - 1) * col[0]
                new = [v]
                for k in range(2, j):
                    v = (j - k) * col[k - 1] + (j - k + 2) * v
                    new.append(v)
                v = v + v  # k == j: T(j, j) = 2 T(j, j - 1)
                new.append(v)
            col[:] = new
            sign = 1 if j % 2 == 1 else -1
            p4 = 1 << (2 * j)
            _BERNOULLI_EVEN.append(Fraction(sign * 2 * j * int(v), p4 * (p4 - 1)))
        return _BERNOULLI_EVEN


def _fraction(num: int, den: int) -> Fraction:
    """``Fraction(num, den)`` for coprime ``num`` and ``den > 0``."""
    if _FROM_COPRIME is not None:
        q: Fraction = _FROM_COPRIME(num, den)
        return q
    return Fraction(num, den)


def _bernoulli_even(k: int) -> Fraction:
    """Return exact Bernoulli number ``B_{2k}`` for ``k >= 0``."""
    if _backend.native() is not None:
        known = _NATIVE_BERNOULLI.get(k)
        if known is not None:
            return known
        native = _backend.call_native("zeta_bernoulli_even", k)
        if native is not None:
            value = _fraction(*native)
            _NATIVE_BERNOULLI[k] = value
            return value
    table = _ensure_bernoulli_even(k)
    return table[k]


def _decimal_from_int(n: int) -> Decimal:
    """Exact ``Decimal`` value of the integer ``n``.

    ``Decimal(int)`` converts large integers in quadratic time; parsing the decimal string
    (from GMP when available, else the divide-and-conquer ``int_to_digits``) yields the
    same exact value, with exponent 0, much faster.
    """
    if n.bit_length() <= _DECIMAL_DIRECT_MAX_BITS:
        return Decimal(n)
    gmpy2_mod = _backend.gmpy2
    if gmpy2_mod is not None:
        return Decimal(str(gmpy2_mod.mpz(n)))
    if n < 0:
        return Decimal("-" + int_to_digits(-n))
    return Decimal(int_to_digits(n))


@functools.lru_cache(maxsize=4096)
def _bernoulli_over_fact_decimal(k: int, prec: int) -> DecimalInterval:
    """Cached ``DecimalInterval`` for ``B_{2k} / (2k)!`` at precision ``prec``."""
    b2k = _ensure_bernoulli_even(k)[k]
    ctx_lo, ctx_hi = _contexts(prec)
    num = _decimal_from_int(b2k.numerator)
    den = _decimal_from_int(b2k.denominator * math.factorial(2 * k))
    return DecimalInterval(ctx_lo.divide(num, den), ctx_hi.divide(num, den), prec)


def _pow_nonneg_decimals(
    lo: Decimal,
    hi: Decimal,
    exp: int,
    ctx_lo: Context,
    ctx_hi: Context,
) -> tuple[Decimal, Decimal]:
    """Outward-rounded binary exponentiation for ``0 <= lo <= hi`` and ``exp > 0``."""
    res_lo, res_hi = _ONE, _ONE
    base_lo, base_hi = lo, hi
    e = exp
    while e > 0:
        if e & 1:
            res_lo = ctx_lo.multiply(res_lo, base_lo)
            res_hi = ctx_hi.multiply(res_hi, base_hi)
        e >>= 1
        if e > 0:
            base_lo = ctx_lo.multiply(base_lo, base_lo)
            base_hi = ctx_hi.multiply(base_hi, base_hi)
    return res_lo, res_hi


def _decimal_root_scalar(x: Decimal, q: int, prec: int, *, round_up: bool) -> Decimal:
    """Certified outward-rounded ``x**(1/q)`` for finite ``x >= 0`` and ``q >= 2``."""
    if x == _ZERO:
        return _ZERO
    if x == _ONE:
        return _ONE
    _, digits_tup, exp = x.as_tuple()
    assert isinstance(exp, int)
    m = int_from_digits("".join(chr(48 + d) for d in digits_tup))
    root_adj = x.adjusted() // q
    scale_exp = (prec + 4) - root_adj
    shift = q * scale_exp + exp
    if shift >= 0:
        scaled_m = m * (10**shift)
        r_raw, exact = _iroot(scaled_m, q)
        r_int = r_raw + (1 if (round_up and not exact) else 0)
    else:
        den = 10 ** (-shift)
        if round_up:
            m_hi = -(-m // den)
            r_raw, exact_hi = _iroot(m_hi, q)
            r_int = r_raw if exact_hi else r_raw + 1
        else:
            m_lo = m // den
            r_int, _ = _iroot(m_lo, q)
    ctx_lo, ctx_hi = _contexts(prec)
    ctx = ctx_hi if round_up else ctx_lo
    return ctx.scaleb(Decimal(r_int), Decimal(-scale_exp))


def _int_iroot_decimal(
    n: int,
    q: int,
    prec: int,
    ctx_lo: Context,
    ctx_hi: Context,
) -> tuple[Decimal, Decimal]:
    """Tight 1-ulp ``Decimal`` enclosure of ``n**(1/q)`` for integer ``n >= 1``, ``q >= 2``."""
    if n == 1:
        return _ONE, _ONE
    r0, exact0 = _iroot(n, q)
    if exact0:
        d = Decimal(r0)
        return d, d
    int_digs = len(int_to_digits(r0))
    scale_exp = max(1, prec + 2 - int_digs)
    rs, exact_s = _iroot(n * (10 ** (q * scale_exp)), q)
    lo = ctx_lo.scaleb(Decimal(rs), Decimal(-scale_exp))
    hi = ctx_hi.scaleb(Decimal(rs + (0 if exact_s else 1)), Decimal(-scale_exp))
    return lo, hi


def _int_pow_exp_ln_endpoints(
    n: int,
    exp: Fraction,
    prec: int,
    ctx_lo: Context,
    ctx_hi: Context,
) -> tuple[Decimal, Decimal]:
    """Certified outward-rounded ``n**exp`` via ``exp(exp * ln(n))`` at guarded precision.

    Uses ``Decimal.ln`` and ``Decimal.exp`` (documented as correctly rounded in
    ``ROUND_HALF_EVEN``, i.e. error <= 0.5 ulp) widened conservatively by 2 ulps
    in each direction at internal precision ``p_int = prec + arg_digits + 16``.
    Because relative error of ``exp(u)`` equals absolute error of ``u``, adding
    ``arg_digits >= ceil(log10(max(1, |exp| * ln(n))))`` keeps final relative width
    at ~``10^-(prec + 14)`` before outward rounding to ``prec``.
    """
    p = exp.numerator
    q = exp.denominator
    abs_p = abs(p)

    # Bound |exp| * ln(n) < 2^(alpha_bits + ceil(log2(n.bit_length()))) without float.
    alpha_bits = max(0, abs_p.bit_length() - q.bit_length() + 1)
    total_bits = alpha_bits + n.bit_length().bit_length()
    arg_digits = (total_bits * _LOG10_2_NUM + (_LOG10_2_DEN - 1)) // _LOG10_2_DEN
    p_int = prec + arg_digits + 16

    ctx_p = Context(prec=p_int, rounding=ROUND_HALF_EVEN, Emin=MIN_EMIN, Emax=MAX_EMAX)
    ctx_p_lo, ctx_p_hi = _contexts(p_int)

    l_hat = ctx_p.ln(Decimal(n))
    l_lo = ctx_p.next_minus(ctx_p.next_minus(l_hat))
    l_hi = ctx_p.next_plus(ctx_p.next_plus(l_hat))

    if q == 1:
        a_lo = a_hi = Decimal(p)
    else:
        num_d = Decimal(p)
        den_d = Decimal(q)
        a_lo = ctx_p_lo.divide(num_d, den_d)
        a_hi = ctx_p_hi.divide(num_d, den_d)

    if p > 0:
        u_lo = ctx_p_lo.multiply(a_lo, l_lo)
        u_hi = ctx_p_hi.multiply(a_hi, l_hi)
    else:
        u_lo = ctx_p_lo.multiply(a_lo, l_hi)
        u_hi = ctx_p_hi.multiply(a_hi, l_lo)

    e_lo_raw = ctx_p.exp(u_lo)
    e_hi_raw = ctx_p.exp(u_hi)
    e_lo = max(_ZERO, ctx_p.next_minus(ctx_p.next_minus(e_lo_raw)))
    e_hi = ctx_p.next_plus(ctx_p.next_plus(e_hi_raw))
    return ctx_lo.plus(e_lo), ctx_hi.plus(e_hi)


def _int_pow_rational_endpoints(
    n: int,
    exp: Fraction,
    prec: int,
    ctx_lo: Context,
    ctx_hi: Context,
) -> tuple[Decimal, Decimal]:
    """Certified outward-rounded ``n**exp`` for integer ``n >= 1`` and rational ``exp != 0``."""
    if n == 1:
        return _ONE, _ONE
    p = exp.numerator
    q = exp.denominator
    abs_p = abs(p)
    # Since n >= 2 and 2**4 = 16 > 10, |exp| >= 4*(prec + 16) implies 0 < n**exp < 10^-(prec + 16).
    if p < 0 and abs_p >= q * 4 * (prec + 16):
        return _ZERO, ctx_hi.plus(Decimal((0, (1,), -(prec + 16))))

    if q == 1:
        if abs_p <= _EXACT_POW_MAX_EXP and abs_p * n.bit_length() <= min(_EXACT_POW_MAX_BITS, 3 * prec):
            exact_pow = Decimal(n**abs_p)
            if p > 0:
                return exact_pow, exact_pow
            return ctx_lo.divide(_ONE, exact_pow), ctx_hi.divide(_ONE, exact_pow)
        d_n = Decimal(n)
        pow_lo, pow_hi = _pow_nonneg_decimals(d_n, d_n, abs_p, ctx_lo, ctx_hi)
        if p > 0:
            return pow_lo, pow_hi
        return ctx_lo.divide(_ONE, pow_hi), ctx_hi.divide(_ONE, pow_lo)

    use_iroot = (
        abs_p <= _EXACT_POW_MAX_EXP
        and (q == 2 or (q <= _SMALL_IROOT_MAX_Q and q * (prec + 2) <= _SMALL_IROOT_MAX_DIGITS))
    )
    if not use_iroot:
        return _int_pow_exp_ln_endpoints(n, exp, prec, ctx_lo, ctx_hi)

    if abs_p <= 4:
        r_lo, r_hi = _int_iroot_decimal(n**abs_p, q, prec, ctx_lo, ctx_hi)
    else:
        b_lo, b_hi = _int_iroot_decimal(n, q, prec, ctx_lo, ctx_hi)
        r_lo, r_hi = _pow_nonneg_decimals(b_lo, b_hi, abs_p, ctx_lo, ctx_hi)
    if p > 0:
        return r_lo, r_hi
    return ctx_lo.divide(_ONE, r_hi), ctx_hi.divide(_ONE, r_lo)


@dataclass(frozen=True)
class DecimalInterval:
    """Outward-rounded closed ``Decimal`` interval ``[lo, hi]`` at working precision ``prec``.

    Every operation uses isolated ``decimal.Context`` instances with
    ``ROUND_FLOOR`` for ``lo`` and ``ROUND_CEILING`` for ``hi``, guaranteeing
    strict enclosure of the true real result without mutating global Python state.

    Guarantee: Certified (outward-rounded arbitrary-precision Decimal enclosures).
    """

    lo: Decimal
    hi: Decimal
    prec: int

    def __post_init__(self) -> None:
        prec_i = _require_int(self.prec, "prec", min_value=1)
        if not isinstance(self.lo, Decimal) or not isinstance(self.hi, Decimal):
            raise TypeError(
                f"DecimalInterval endpoints must be Decimal, got ({type(self.lo).__name__}, {type(self.hi).__name__})"
            )
        if not (self.lo.is_finite() and self.hi.is_finite()):
            raise ValueError("DecimalInterval endpoints must be finite")
        if self.lo > self.hi:
            raise ValueError(f"DecimalInterval requires lo <= hi, got lo={self.lo}, hi={self.hi}")
        object.__setattr__(self, "prec", prec_i)

    @classmethod
    def point(cls, value: Decimal | int, prec: int = 50) -> DecimalInterval:
        """Construct a point interval ``[value, value]`` at precision ``prec``."""
        prec_i = _require_int(prec, "prec", min_value=1)
        if isinstance(value, Decimal):
            if not value.is_finite():
                raise ValueError("value must be finite")
            return cls(value, value, prec_i)
        if not isinstance(value, bool) and isinstance(value, int):
            d = Decimal(value)
            return cls(d, d, prec_i)
        raise TypeError(f"value must be Decimal or int, got {type(value).__name__}")

    @classmethod
    def from_int(cls, n: int, prec: int) -> DecimalInterval:
        """Construct an exact point interval ``[n, n]`` from an integer ``n``."""
        n_i = _require_int(n, "n")
        prec_i = _require_int(prec, "prec", min_value=1)
        d = Decimal(n_i)
        return cls(d, d, prec_i)

    @classmethod
    def from_fraction(cls, fr: RationalLike, prec: int) -> DecimalInterval:
        """Construct an outward-rounded interval enclosing exact rational ``fr``."""
        f = _to_fraction(fr, "fr")
        prec_i = _require_int(prec, "prec", min_value=1)
        if f.denominator == 1:
            d = Decimal(f.numerator)
            return cls(d, d, prec_i)
        num = Decimal(f.numerator)
        den = Decimal(f.denominator)
        ctx_lo, ctx_hi = _contexts(prec_i)
        return cls(ctx_lo.divide(num, den), ctx_hi.divide(num, den), prec_i)

    @classmethod
    def from_exact_interval(cls, interval: ExactInterval, prec: int) -> DecimalInterval:
        """Convert an ``ExactInterval`` into an enclosing ``DecimalInterval``."""
        if not isinstance(interval, ExactInterval):
            raise TypeError(f"interval must be ExactInterval, got {type(interval).__name__}")
        prec_i = _require_int(prec, "prec", min_value=1)
        if interval.lo == interval.hi:
            return cls.from_fraction(interval.lo, prec_i)
        lo_iv = cls.from_fraction(interval.lo, prec_i)
        hi_iv = cls.from_fraction(interval.hi, prec_i)
        return cls(lo_iv.lo, hi_iv.hi, prec_i)

    def to_exact_interval(self) -> ExactInterval:
        """Convert ``[lo, hi]`` losslessly into an exact rational ``ExactInterval``."""
        return ExactInterval(Fraction(self.lo), Fraction(self.hi))

    def certify(
        self,
        expansion: str | Callable[..., list[int]] | None,
        *,
        max_terms: int | None = None,
        guard: int | None = None,
        interval_certifier: Callable[[Fraction, Fraction, int | None], list[int]] | None = None,
        assume_interval_cylinders: bool = False,
        algorithm: str | None = None,
    ) -> ExpansionCertificate:
        """Certify an expansion prefix over ``[lo, hi]`` via ``ExactInterval.certify``."""
        return self.to_exact_interval().certify(
            expansion,
            max_terms=max_terms,
            guard=guard,
            interval_certifier=interval_certifier,
            assume_interval_cylinders=assume_interval_cylinders,
            algorithm=algorithm,
        )

    def _coerce(self, other: object) -> DecimalInterval | None:
        if isinstance(other, DecimalInterval):
            return other
        if not isinstance(other, bool) and isinstance(other, int):
            return DecimalInterval.from_int(other, self.prec)
        if isinstance(other, Fraction):
            return DecimalInterval.from_fraction(other, self.prec)
        return None

    def __neg__(self) -> DecimalInterval:
        return DecimalInterval(self.hi.copy_negate(), self.lo.copy_negate(), self.prec)

    def __pos__(self) -> DecimalInterval:
        return self

    def __abs__(self) -> DecimalInterval:
        if self.lo >= _ZERO:
            return self
        if self.hi <= _ZERO:
            return -self
        return DecimalInterval(_ZERO, max(self.lo.copy_negate(), self.hi), self.prec)

    def __add__(self, other: DecimalInterval | RationalLike) -> DecimalInterval:
        rhs = self._coerce(other)
        if rhs is None:
            return NotImplemented
        p = max(self.prec, rhs.prec)
        ctx_lo, ctx_hi = _contexts(p)
        return DecimalInterval(ctx_lo.add(self.lo, rhs.lo), ctx_hi.add(self.hi, rhs.hi), p)

    def __radd__(self, other: RationalLike) -> DecimalInterval:
        return self.__add__(other)

    def __sub__(self, other: DecimalInterval | RationalLike) -> DecimalInterval:
        rhs = self._coerce(other)
        if rhs is None:
            return NotImplemented
        p = max(self.prec, rhs.prec)
        ctx_lo, ctx_hi = _contexts(p)
        return DecimalInterval(
            ctx_lo.subtract(self.lo, rhs.hi),
            ctx_hi.subtract(self.hi, rhs.lo),
            p,
        )

    def __rsub__(self, other: RationalLike) -> DecimalInterval:
        lhs = self._coerce(other)
        if lhs is None:
            return NotImplemented
        return lhs.__sub__(self)

    def __mul__(self, other: DecimalInterval | RationalLike) -> DecimalInterval:
        rhs = self._coerce(other)
        if rhs is None:
            return NotImplemented
        p = max(self.prec, rhs.prec)
        ctx_lo, ctx_hi = _contexts(p)
        a0, a1 = self.lo, self.hi
        b0, b1 = rhs.lo, rhs.hi
        if a0 >= _ZERO and b0 >= _ZERO:
            return DecimalInterval(ctx_lo.multiply(a0, b0), ctx_hi.multiply(a1, b1), p)
        if a1 <= _ZERO and b1 <= _ZERO:
            return DecimalInterval(ctx_lo.multiply(a1, b1), ctx_hi.multiply(a0, b0), p)
        if a0 >= _ZERO and b1 <= _ZERO:
            return DecimalInterval(ctx_lo.multiply(a1, b0), ctx_hi.multiply(a0, b1), p)
        if a1 <= _ZERO and b0 >= _ZERO:
            return DecimalInterval(ctx_lo.multiply(a0, b1), ctx_hi.multiply(a1, b0), p)
        if a0 >= _ZERO:
            return DecimalInterval(ctx_lo.multiply(a1, b0), ctx_hi.multiply(a1, b1), p)
        if b0 >= _ZERO:
            return DecimalInterval(ctx_lo.multiply(a0, b1), ctx_hi.multiply(a1, b1), p)
        if a1 <= _ZERO:
            return DecimalInterval(ctx_lo.multiply(a0, b1), ctx_hi.multiply(a0, b0), p)
        if b1 <= _ZERO:
            return DecimalInterval(ctx_lo.multiply(a1, b0), ctx_hi.multiply(a0, b0), p)
        lo = min(ctx_lo.multiply(a0, b1), ctx_lo.multiply(a1, b0))
        hi = max(ctx_hi.multiply(a0, b0), ctx_hi.multiply(a1, b1))
        return DecimalInterval(lo, hi, p)

    def __rmul__(self, other: RationalLike) -> DecimalInterval:
        return self.__mul__(other)

    def reciprocal(self) -> DecimalInterval:
        """Return the outward-rounded reciprocal interval ``[1/hi, 1/lo]``."""
        if self.lo <= _ZERO <= self.hi:
            raise ZeroDivisionError("Interval division by interval containing zero")
        ctx_lo, ctx_hi = _contexts(self.prec)
        return DecimalInterval(
            ctx_lo.divide(_ONE, self.hi),
            ctx_hi.divide(_ONE, self.lo),
            self.prec,
        )

    def __truediv__(self, other: DecimalInterval | RationalLike) -> DecimalInterval:
        rhs = self._coerce(other)
        if rhs is None:
            return NotImplemented
        if rhs.lo <= _ZERO <= rhs.hi:
            raise ZeroDivisionError("Interval division by interval containing zero")
        p = max(self.prec, rhs.prec)
        ctx_lo, ctx_hi = _contexts(p)
        if self.lo >= _ZERO and rhs.lo > _ZERO:
            return DecimalInterval(
                ctx_lo.divide(self.lo, rhs.hi),
                ctx_hi.divide(self.hi, rhs.lo),
                p,
            )
        lo = min(
            ctx_lo.divide(self.lo, rhs.lo),
            ctx_lo.divide(self.lo, rhs.hi),
            ctx_lo.divide(self.hi, rhs.lo),
            ctx_lo.divide(self.hi, rhs.hi),
        )
        hi = max(
            ctx_hi.divide(self.lo, rhs.lo),
            ctx_hi.divide(self.lo, rhs.hi),
            ctx_hi.divide(self.hi, rhs.lo),
            ctx_hi.divide(self.hi, rhs.hi),
        )
        return DecimalInterval(lo, hi, p)

    def __rtruediv__(self, other: RationalLike) -> DecimalInterval:
        lhs = self._coerce(other)
        if lhs is None:
            return NotImplemented
        return lhs.__truediv__(self)

    @staticmethod
    def _pow_nonneg(iv: DecimalInterval, k: int) -> DecimalInterval:
        """Strictly outward-rounded binary exponentiation for ``iv.lo >= 0`` and ``k > 0``."""
        ctx_lo, ctx_hi = _contexts(iv.prec)
        lo, hi = _pow_nonneg_decimals(iv.lo, iv.hi, k, ctx_lo, ctx_hi)
        return DecimalInterval(lo, hi, iv.prec)

    def pow_int(self, n: int) -> DecimalInterval:
        """Raise the interval to integer power ``n`` using fixed-precision binary multiplication.

        Avoids expensive ``from_fraction`` conversions on large integer powers by
        bounding exact-integer shortcuts to ``<= 256`` bits and delegating larger
        powers to outward-rounded binary exponentiation at precision ``self.prec``.
        """
        n_i = _require_int(n, "n")
        if n_i == 0:
            return DecimalInterval.from_int(1, self.prec)
        if self.lo == self.hi:
            val = self.lo
            if val == _ZERO:
                if n_i < 0:
                    raise ZeroDivisionError("Negative power of interval containing zero")
                return DecimalInterval(_ZERO, _ZERO, self.prec)
            if val == _ONE:
                return DecimalInterval(_ONE, _ONE, self.prec)
            if val == _NEG_ONE:
                d = _ONE if n_i % 2 == 0 else _NEG_ONE
                return DecimalInterval(d, d, self.prec)
            if (
                abs(n_i) <= _EXACT_POW_MAX_EXP
                and 0 <= val.adjusted() <= 64
                and val
                == val.to_integral_value(
                    context=Context(
                        prec=max(self.prec, len(val.as_tuple().digits) + 8),
                        Emin=MIN_EMIN,
                        Emax=MAX_EMAX,
                    )
                )
            ):
                m = int(val)
                if abs(n_i) * m.bit_length() <= min(_EXACT_POW_MAX_BITS, 3 * self.prec):
                    if n_i > 0:
                        return DecimalInterval.from_int(m**n_i, self.prec)
                    return DecimalInterval.from_fraction(
                        Fraction(1, m ** (-n_i)), self.prec
                    )
        if n_i < 0:
            if self.lo <= _ZERO <= self.hi:
                raise ZeroDivisionError("Negative power of interval containing zero")
            return self.pow_int(-n_i).reciprocal()
        if self.lo >= _ZERO:
            return self._pow_nonneg(self, n_i)
        if self.hi <= _ZERO:
            pos = self._pow_nonneg(-self, n_i)
            return pos if n_i % 2 == 0 else -pos
        if n_i % 2 == 0:
            m_dec = max(self.lo.copy_negate(), self.hi)
            hi = self._pow_nonneg(DecimalInterval(m_dec, m_dec, self.prec), n_i).hi
            return DecimalInterval(_ZERO, hi, self.prec)
        neg_lo = self.lo.copy_negate()
        lo = self._pow_nonneg(DecimalInterval(neg_lo, neg_lo, self.prec), n_i).hi.copy_negate()
        hi = self._pow_nonneg(DecimalInterval(self.hi, self.hi, self.prec), n_i).hi
        return DecimalInterval(lo, hi, self.prec)

    def __pow__(self, exponent: int) -> DecimalInterval:
        if isinstance(exponent, bool) or not isinstance(exponent, int):
            return NotImplemented
        return self.pow_int(exponent)

    def root_int(self, q: int) -> DecimalInterval:
        """Certified outward-rounded principal ``q``-th root ``[lo**(1/q), hi**(1/q)]`` for ``lo >= 0``."""
        q_i = _require_int(q, "q", min_value=1)
        if self.lo < _ZERO:
            raise ValueError(f"root_int requires lo >= 0, got lo={self.lo}")
        if q_i == 1:
            return self
        if q_i == 2:
            return self.sqrt()
        lo = _decimal_root_scalar(self.lo, q_i, self.prec, round_up=False)
        hi = _decimal_root_scalar(self.hi, q_i, self.prec, round_up=True)
        return DecimalInterval(lo, hi, self.prec)

    def sqrt(self) -> DecimalInterval:
        """Certified outward-rounded square root ``[sqrt(lo), sqrt(hi)]`` for ``lo >= 0``."""
        if self.lo < _ZERO:
            raise ValueError(f"sqrt requires lo >= 0, got lo={self.lo}")
        ctx_lo, ctx_hi = _contexts(self.prec)
        r_lo = ctx_lo.sqrt(self.lo)
        r_hi = ctx_hi.sqrt(self.hi)
        # Verify exact squaring bounds independently of libmpdec's sqrt rounding.
        check_prec = max(2 * self.prec + 16, self.lo.adjusted() + 16, self.hi.adjusted() + 16)
        ctx_exact = Context(prec=check_prec, rounding=ROUND_CEILING, Emin=MIN_EMIN, Emax=MAX_EMAX)
        while ctx_exact.multiply(r_lo, r_lo) > self.lo:
            r_lo = ctx_lo.next_minus(r_lo)
        ctx_exact_lo = Context(prec=check_prec, rounding=ROUND_FLOOR, Emin=MIN_EMIN, Emax=MAX_EMAX)
        while ctx_exact_lo.multiply(r_hi, r_hi) < self.hi:
            r_hi = ctx_hi.next_plus(r_hi)
        return DecimalInterval(r_lo, r_hi, self.prec)

    def width(self) -> Decimal:
        """Upper bound on interval width ``hi - lo``."""
        _, ctx_hi = _contexts(self.prec)
        return ctx_hi.subtract(self.hi, self.lo)

    def half_width(self) -> Decimal:
        """Upper bound on interval half-width ``(hi - lo) / 2``."""
        _, ctx_hi = _contexts(self.prec)
        return ctx_hi.divide(ctx_hi.subtract(self.hi, self.lo), _TWO)

    def midpoint(self) -> Decimal:
        """Midpoint ``(lo + hi) / 2`` rounded at working precision ``prec``."""
        ctx_mid = Context(prec=self.prec, Emin=MIN_EMIN, Emax=MAX_EMAX)
        ctx_sum = Context(prec=self.prec + 4, Emin=MIN_EMIN, Emax=MAX_EMAX)
        return ctx_mid.divide(ctx_sum.add(self.lo, self.hi), _TWO)

    def overlaps(self, other: DecimalInterval) -> bool:
        """Return ``True`` iff ``self`` and ``other`` have non-empty intersection."""
        if not isinstance(other, DecimalInterval):
            raise TypeError(f"other must be DecimalInterval, got {type(other).__name__}")
        return self.lo <= other.hi and other.lo <= self.hi

    def contains(self, x: DecimalInterval | Decimal | RationalLike) -> bool:
        """Return ``True`` iff ``x`` (a scalar or sub-interval) lies inside ``[lo, hi]``."""
        if isinstance(x, DecimalInterval):
            return self.lo <= x.lo and x.hi <= self.hi
        if isinstance(x, Decimal):
            if not x.is_finite():
                return False
            return self.lo <= x <= self.hi
        if isinstance(x, Fraction):
            return Fraction(self.lo) <= x <= Fraction(self.hi)
        if not isinstance(x, bool) and isinstance(x, int):
            dx = Decimal(x)
            return self.lo <= dx <= self.hi
        raise TypeError(f"unsupported type for contains: {type(x).__name__}")

    def __contains__(self, x: object) -> bool:
        if isinstance(x, DecimalInterval | Decimal | Fraction) or (
            not isinstance(x, bool) and isinstance(x, int)
        ):
            return self.contains(x)
        return False


def _direct_zeta_sum(
    s: Fraction,
    n_cut: int,
    work_prec: int,
    ctx_lo: Context,
    ctx_hi: Context,
) -> DecimalInterval:
    """Evaluate ``sum_{k=1}^{n_cut - 1} k**(-s)`` using SPF factorization and prime powers."""
    if n_cut <= 2:
        return DecimalInterval(_ONE, _ONE, work_prec)
    spf = list(range(n_cut))
    limit = math.isqrt(n_cut - 1)
    for i in range(2, limit + 1):
        if spf[i] == i:
            for j in range(i * i, n_cut, i):
                if spf[j] == j:
                    spf[j] = i

    neg_s = -s
    inv_lo = [_ZERO] * n_cut
    inv_hi = [_ZERO] * n_cut
    inv_lo[1] = _ONE
    inv_hi[1] = _ONE
    sum_lo = _ONE
    sum_hi = _ONE
    for k in range(2, n_cut):
        pk = spf[k]
        if pk == k:
            lo_k, hi_k = _int_pow_rational_endpoints(k, neg_s, work_prec, ctx_lo, ctx_hi)
        else:
            q_part = k // pk
            lo_k = ctx_lo.multiply(inv_lo[pk], inv_lo[q_part])
            hi_k = ctx_hi.multiply(inv_hi[pk], inv_hi[q_part])
        inv_lo[k] = lo_k
        inv_hi[k] = hi_k
        sum_lo = ctx_lo.add(sum_lo, lo_k)
        sum_hi = ctx_hi.add(sum_hi, hi_k)
    return DecimalInterval(sum_lo, sum_hi, work_prec)


def _em_failure(
    status: int,
    value: Decimal | None,
    s: Fraction,
    digits: int,
    n_cut: int,
    m_limit: int,
) -> ValueError:
    """The error of a failed Euler--Maclaurin attempt whose parameters the caller chose."""
    if status == _EM_REMAINDER:
        return ValueError(
            f"zeta_interval remainder {value} exceeds 10^-{digits} "
            f"for s={_short_frac_repr(s)}, n_cut={n_cut}, m_terms={m_limit}"
        )
    if status == _EM_WIDTH:
        return ValueError(
            f"zeta_interval enclosure width {value} exceeds 10^-{digits} "
            f"for s={_short_frac_repr(s)}, n_cut={n_cut}, m_terms={m_limit}"
        )
    if status == _EM_TURNED:
        return ValueError(
            f"Euler-Maclaurin asymptotic series turned before reaching 10^-{digits} "
            f"for s={_short_frac_repr(s)}, n_cut={n_cut}"
        )
    return ValueError(
        f"Euler-Maclaurin did not reach bracketing condition for s={_short_frac_repr(s)}, m_terms={m_limit}"
    )


def _euler_maclaurin_zeta_once(
    s: Fraction,
    digits: int,
    n_cut: int,
    m_limit: int,
    work_prec: int,
    *,
    strict_user_params: bool,
) -> DecimalInterval | None:
    """Single Euler--Maclaurin attempt at ``(n_cut, m_limit, work_prec)``.

    Returns ``None`` when automatic mode needs a larger ``n_cut`` / ``work_prec``.
    Raises ``ValueError`` if ``strict_user_params`` is True and bounds fail.
    """
    native = _backend.call_native(
        "zeta_euler_maclaurin", (s.numerator, s.denominator), digits, n_cut, m_limit, work_prec
    )
    if native is not None:
        status, first, second = native
        if status == _EM_ENCLOSURE:
            return DecimalInterval(Decimal(first), Decimal(second), work_prec)
        if not strict_user_params:
            return None
        raise _em_failure(status, Decimal(first) if first else None, s, digits, n_cut, m_limit)

    ctx_lo, ctx_hi = _contexts(work_prec)
    eps_req = Decimal((0, (1,), -digits))
    eps_stop = Decimal((0, (1,), -(digits + 14)))

    tot = _direct_zeta_sum(s, n_cut, work_prec, ctx_lo, ctx_hi)
    n_neg_s_lo, n_neg_s_hi = _int_pow_rational_endpoints(n_cut, -s, work_prec, ctx_lo, ctx_hi)
    n_neg_s = DecimalInterval(n_neg_s_lo, n_neg_s_hi, work_prec)
    n_one_minus_s = DecimalInterval.from_int(n_cut, work_prec) * n_neg_s
    tot = tot + n_one_minus_s / (s - 1) + n_neg_s / 2

    rising_iv = DecimalInterval.from_fraction(s, work_prec)
    n_pow = n_neg_s / n_cut  # N^{-(s + 1)}
    inv_n2 = DecimalInterval.from_fraction(Fraction(1, n_cut * n_cut), work_prec)

    prev_term_abs: Decimal | None = None
    for j in range(1, m_limit + 2):
        c_j = _bernoulli_over_fact_decimal(j, work_prec)
        term_iv = (c_j * rising_iv) * n_pow
        term_abs = max(term_iv.lo.copy_abs(), term_iv.hi.copy_abs())
        # Remainder R_{j-1} is strictly bracketed between 0 and T_j = term_iv once
        # s + 2*j - 1 > 0 (all subsequent rising factors positive; f^{(2j)} monotone to 0).
        can_bracket = (s + 2 * j - 1) > 0

        if can_bracket and (j == m_limit + 1 or term_abs < eps_stop):
            if term_abs > eps_req:
                if not strict_user_params:
                    return None
                raise _em_failure(_EM_REMAINDER, term_abs, s, digits, n_cut, m_limit)
            rem_iv = DecimalInterval(min(_ZERO, term_iv.lo), max(_ZERO, term_iv.hi), work_prec)
            res = tot + rem_iv
            width = res.width()
            if width > eps_req:
                if not strict_user_params:
                    return None
                raise _em_failure(_EM_WIDTH, width, s, digits, n_cut, m_limit)
            return res

        if can_bracket and prev_term_abs is not None and term_abs > prev_term_abs:
            if not strict_user_params:
                return None
            raise _em_failure(_EM_TURNED, None, s, digits, n_cut, m_limit)

        tot = tot + term_iv
        if can_bracket:
            prev_term_abs = term_abs
        rising_iv = rising_iv * (s + (2 * j - 1)) * (s + (2 * j))
        n_pow = n_pow * inv_n2

    if not strict_user_params:  # pragma: no cover - defensive fallback
        return None
    raise _em_failure(_EM_NO_BRACKET, None, s, digits, n_cut, m_limit)


def _short_int_repr(n: int) -> str:
    """Format an integer safely below Python's 4300-digit int->str limit."""
    if n.bit_length() < 13_000:
        return str(n)
    sign = "-" if n < 0 else ""
    return f"~{sign}2^{n.bit_length()}"


def _short_frac_repr(fr: Fraction) -> str:
    """Format a Fraction safely below Python's 4300-digit int->str limit."""
    if fr.denominator == 1:
        return _short_int_repr(fr.numerator)
    if max(fr.numerator.bit_length(), fr.denominator.bit_length()) < 13_000:
        return str(fr)
    return f"{_short_int_repr(fr.numerator)}/{_short_int_repr(fr.denominator)}"


def _ceil_log2_10_mult(d: int) -> int:
    """Exact integer upper bound on ``ceil(d * log2(10))`` without floating-point."""
    return (d * _LOG2_10_NUM + (_LOG2_10_DEN - 1)) // _LOG2_10_DEN


def _ceil_fraction(x: Fraction) -> int:
    """Exact ``ceil(x)`` for a ``Fraction`` without floating-point conversion."""
    return (x.numerator + x.denominator - 1) // x.denominator


def _exact_pole_guard(s: Fraction) -> int:
    """Exact bit-length upper bound on extra decimal digits needed near the ``s = 1`` pole."""
    delta = abs(s - 1)
    if delta.numerator >= delta.denominator:
        return 0
    diff_bits = delta.denominator.bit_length() - delta.numerator.bit_length() + 1
    return (diff_bits * _LOG10_2_NUM + (_LOG10_2_DEN - 1)) // _LOG10_2_DEN + 2


def _estimate_neg_zeta_mag_digits(t_floor: int) -> int:
    """Upper-envelope estimate of decimal digits of ``|zeta(1 - t)|`` via Stirling."""
    if t_floor.bit_length() > 60:
        return t_floor
    if t_floor < 18:
        return 0
    return max(
        0,
        math.ceil((t_floor - 0.5) * math.log10(t_floor) - t_floor * _LOG10_2PI_E) + 1,
    )


def _estimate_negative_zeta_work_digits(
    s: Fraction,
    d_req: int,
    pole_guard: int,
    n_cut: int | None,
) -> tuple[int, int]:
    """Estimate ``(magnitude_digits, working_prec)`` for ``s < 0`` without big arithmetic."""
    abs_s_ceil = _ceil_fraction(-s)
    if abs_s_ceil.bit_length() > 60:
        return abs_s_ceil, abs_s_ceil + d_req + pole_guard
    t_floor = 1 + ((-s.numerator) // s.denominator)
    est_mag = _estimate_neg_zeta_mag_digits(t_floor)
    est_n = (
        n_cut
        if n_cut is not None
        else max(20, math.ceil(0.48 * (d_req + 24)) + abs_s_ceil + 8)
    )
    one_minus_s_ceil = _ceil_fraction(1 - s)
    est_cancel = (
        max(0, (one_minus_s_ceil * math.ceil(math.log10(max(2, est_n)) * 1000) + 999) // 1000)
        + 4
    )
    return est_mag, d_req + 24 + pole_guard + est_cancel


def _exact_nonpositive_integer_zeta(n: int) -> Fraction:
    """Exact rational value of ``zeta(n)`` for integer ``n <= 0``."""
    m = -n
    if m == 0:
        return Fraction(-1, 2)
    if m % 2 == 0:
        return Fraction(0)
    return -_bernoulli_even((m + 1) // 2) / (m + 1)


def _guard_nonpositive_integer_zeta(
    n: int,
    d_req: int,
    max_digits: int | None,
) -> Fraction:
    """Return exact ``zeta(n)`` for ``n <= 0``, guarding huge odd negative integers."""
    if n == 0 or n % 2 == 0:
        return _exact_nonpositive_integer_zeta(n)
    if max_digits is not None:
        est_mag = _estimate_neg_zeta_mag_digits(1 - n)
        if est_mag + d_req > max_digits:
            raise ValueError(
                f"Estimated magnitude ({_short_int_repr(est_mag)} digits) for s={_short_int_repr(n)} "
                f"exceeds max_digits={max_digits}; pass a larger max_digits or max_digits=None to override"
            )
    return _exact_nonpositive_integer_zeta(n)


def decimal_zeta_interval(
    s: RationalLike,
    digits: int = 50,
    *,
    n_cut: int | None = None,
    m_terms: int | None = None,
    max_digits: int | None = _DEFAULT_MAX_DIGITS,
) -> DecimalInterval:
    """Return a certified ``DecimalInterval`` enclosing Riemann ``zeta(s)`` to ``digits`` digits.

    Supports any rational ``s != 1`` (`int` or `fractions.Fraction`):
    - Non-positive integers ``s <= 0`` are returned from exact Bernoulli formulas.
    - Large ``s >= 3`` with ``2^{1-s} <= 10^{-digits}`` short-circuit to ``[1, 1 + 10^-digits]``.
    - Moderately large ``s > 1`` automatically use direct finite truncation with rigorous
      integral tail bounds ``N^{-s} + N^{1-s}/(s - 1)``.
    - All remaining ``s != 1`` use Euler--Maclaurin summation with outward-rounded
      ``DecimalInterval`` arithmetic and rigorously bracketed remainder.
    - ``max_digits`` (default ``50_000``, or ``None`` to disable) rejects inputs whose
      estimated result magnitude or required working precision exceeds the digit budget.

    Guarantee: Certified (outward-rounded enclosure with guaranteed ``width <= 10^-digits``).
    """
    s_frac = _to_fraction(s, "s")
    d_req = _require_int(digits, "digits", min_value=1)
    if n_cut is not None:
        _require_int(n_cut, "n_cut", min_value=1)
    if m_terms is not None:
        _require_int(m_terms, "m_terms", min_value=1)
    max_digits_i = (
        _require_int(max_digits, "max_digits", min_value=1)
        if max_digits is not None
        else None
    )
    if s_frac == 1:
        raise ValueError("zeta_interval is undefined at the simple pole s = 1")
    if max_digits_i is not None and d_req > max_digits_i:
        raise ValueError(
            f"Requested digits={d_req} exceeds max_digits={max_digits_i}; "
            "pass a larger max_digits or max_digits=None to override"
        )

    if s_frac.denominator == 1 and s_frac.numerator <= 0:
        exact_val = _guard_nonpositive_integer_zeta(s_frac.numerator, d_req, max_digits_i)
        return DecimalInterval.from_fraction(exact_val, d_req + 24)

    pole_guard = _exact_pole_guard(s_frac)
    if max_digits_i is not None and d_req + 24 + pole_guard > max_digits_i:
        raise ValueError(
            f"Estimated working precision ({d_req + 24 + pole_guard} digits due to pole proximity) "
            f"exceeds max_digits={max_digits_i}; pass a larger max_digits or max_digits=None to override"
        )

    # Fast paths for s > 1 when no explicit Euler-Maclaurin parameters were forced.
    if n_cut is None and m_terms is None and s_frac > 1:
        work_prec = d_req + 24 + pole_guard
        ctx_lo, ctx_hi = _contexts(work_prec)
        eps_stop = Decimal((0, (1,), -(d_req + 14)))
        eps_req = Decimal((0, (1,), -d_req))

        # 1. Very large s >= 3: zeta(s) - 1 <= 2^{-s} + 2^{1-s}/(s-1) <= 2^{1-s} <= 10^{-d_req}.
        if s_frac >= 3 and s_frac >= _ceil_log2_10_mult(d_req) + 2:
            return DecimalInterval(_ONE, ctx_hi.add(_ONE, eps_req), work_prec)

        # 2. Moderately large s: <= 64 direct terms suffice without Bernoulli numbers.
        s_minus_1 = s_frac - 1
        if s_minus_1 * 1806 > (d_req + 16) * 1000:
            ratio = Fraction(d_req + 16, 1) / s_minus_1
            ctx16_hi = Context(prec=16, rounding=ROUND_CEILING, Emin=MIN_EMIN, Emax=MAX_EMAX)
            ratio_f = float(ctx16_hi.divide(Decimal(ratio.numerator), Decimal(ratio.denominator)))
            n_dir = min(64, max(3, math.ceil(10.0**ratio_f) + 2))
            native = _backend.call_native(
                "zeta_direct_path", (s_frac.numerator, s_frac.denominator), d_req, n_dir, work_prec
            )
            if native is not None:
                found, lo, hi = native
                if found:
                    return DecimalInterval(Decimal(lo), Decimal(hi), work_prec)
            else:
                tot_dir = _direct_zeta_sum(s_frac, n_dir, work_prec, ctx_lo, ctx_hi)
                n_lo, n_hi = _int_pow_rational_endpoints(
                    n_dir, -s_frac, work_prec, ctx_lo, ctx_hi
                )
                n_iv = DecimalInterval(n_lo, n_hi, work_prec)
                tail_dir = n_iv * (Fraction(1) + Fraction(n_dir) / s_minus_1)
                if tail_dir.hi <= eps_stop:
                    res_dir = tot_dir + DecimalInterval(_ZERO, tail_dir.hi, work_prec)
                    if res_dir.width() <= eps_req:
                        return res_dir

    if s_frac < 0:
        est_mag, est_work = _estimate_negative_zeta_work_digits(
            s_frac, d_req, pole_guard, n_cut
        )
        if max_digits_i is not None and max(est_mag + d_req, est_work) > max_digits_i:
            raise ValueError(
                f"Estimated magnitude ({_short_int_repr(est_mag)} digits, "
                f"working precision {_short_int_repr(est_work)} digits) "
                f"for s={_short_frac_repr(s_frac)} exceeds max_digits={max_digits_i}; "
                "pass a larger max_digits or max_digits=None to override"
            )
        extra_neg = _ceil_fraction(-s_frac)
    else:
        extra_neg = 0

    strict_user = n_cut is not None or m_terms is not None
    cur_n = (
        n_cut
        if n_cut is not None
        else max(20, math.ceil(0.48 * (d_req + 24)) + extra_neg + 8)
    )
    extra_guard = 0
    one_minus_s_ceil = _ceil_fraction(1 - s_frac) if s_frac < 1 else 0

    for _attempt in range(6):
        cancel_guard = pole_guard + extra_guard
        if s_frac < 1:
            cancel_guard += (
                max(
                    0,
                    (one_minus_s_ceil * math.ceil(math.log10(max(2, cur_n)) * 1000) + 999)
                    // 1000,
                )
                + 4
            )
        work_prec = d_req + 24 + cancel_guard
        if max_digits_i is not None and work_prec > max_digits_i:
            raise ValueError(
                f"Required working precision ({_short_int_repr(work_prec)} digits) for s={_short_frac_repr(s_frac)} exceeds "
                f"max_digits={max_digits_i}; pass a larger max_digits or max_digits=None to override"
            )
        cur_m = (
            m_terms
            if m_terms is not None
            else max(64, int(3.5 * cur_n) + extra_neg + 16)
        )
        res = _euler_maclaurin_zeta_once(
            s_frac,
            d_req,
            cur_n,
            cur_m,
            work_prec,
            strict_user_params=strict_user,
        )
        if res is not None:
            return res
        cur_n = int(cur_n * 1.5) + 8
        extra_guard += 16

    raise ValueError(f"zeta_interval failed to converge to {d_req} digits for s={_short_frac_repr(s_frac)}")


def zeta_interval(
    s: RationalLike,
    digits: int = 50,
    *,
    n_cut: int | None = None,
    m_terms: int | None = None,
    max_digits: int | None = _DEFAULT_MAX_DIGITS,
) -> ExactInterval:
    """Return a certified ``ExactInterval`` enclosing Riemann ``zeta(s)`` to ``digits`` digits.

    Uses outward-rounded Euler--Maclaurin interval arithmetic (or exact Bernoulli
    identities for non-positive integers ``s <= 0``) and converts the resulting
    bracket losslessly into exact ``fractions.Fraction`` bounds ``[lo, hi]`` with
    ``width <= 10^-digits``.

    Guarantee: Certified (exact rational enclosure of proved width ``<= 10^-digits``).
    """
    s_frac = _to_fraction(s, "s")
    d_req = _require_int(digits, "digits", min_value=1)
    max_digits_i = (
        _require_int(max_digits, "max_digits", min_value=1)
        if max_digits is not None
        else None
    )
    if s_frac == 1:
        raise ValueError("zeta_interval is undefined at the simple pole s = 1")
    if max_digits_i is not None and d_req > max_digits_i:
        raise ValueError(
            f"Requested digits={d_req} exceeds max_digits={max_digits_i}; "
            "pass a larger max_digits or max_digits=None to override"
        )
    if s_frac.denominator == 1 and s_frac.numerator <= 0:
        if n_cut is not None:
            _require_int(n_cut, "n_cut", min_value=1)
        if m_terms is not None:
            _require_int(m_terms, "m_terms", min_value=1)
        return ExactInterval.point(
            _guard_nonpositive_integer_zeta(s_frac.numerator, d_req, max_digits_i)
        )
    return decimal_zeta_interval(
        s_frac,
        d_req,
        n_cut=n_cut,
        m_terms=m_terms,
        max_digits=max_digits_i,
    ).to_exact_interval()
