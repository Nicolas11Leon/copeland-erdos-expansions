"""Exact rational intervals, high-precision constant synthesis, and Möbius–Teichmüller helpers.

Phase 1 foundation for ``ceexp`` (zero external dependencies; pure Python
exact integers and ``fractions.Fraction``):

- ``ExactInterval``: closed exact rational enclosure ``[lo, hi]`` with
  outward-safe arithmetic (``+``, ``-``, ``*``, ``/``, ``reciprocal``,
  integer powers, scalar shifts) and direct delegation to
  ``certify_rational_interval``.
- Binary-splitting exact interval generators for classical transcendental
  constants (``e``, ``ln2``, ``pi``) and research constants
  (``leonian_primes_base2`` for $\\Lambda_2(\\mathcal{P})$ via
  ``certified_root_chain``; ``teichmuller_real`` for $\\Theta_{b,p}$ via
  quadratic Hensel lifting).
- Exact Möbius–Teichmüller $p$-adic digit extraction helpers
  (``mobius``, ``mobius_residue_antisequence``, ``teichmuller_lift``,
  ``teichmuller_digits``, ``is_wieferich_prime``).
- ``certify_constant``: high-level adaptive precision-doubling driver that
  certifies any built-in constant, static interval, or user-supplied exact
  series bracket into a verifiable ``ExpansionCertificate``.
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from fractions import Fraction
from typing import TypeAlias

from .certificate import ExpansionCertificate, certify_rational_interval
from .constant import first_primes, int_from_base_digits, int_from_digits
from .expansions import _validate_decimal_digits, _validate_max_terms
from .experimental.rootchains import certified_root_chain
from .residue import _is_prime_mr

RationalLike: TypeAlias = Fraction | int
IntervalLike: TypeAlias = "ExactInterval | tuple[RationalLike, RationalLike]"
TailBoundResult: TypeAlias = "RationalLike | tuple[RationalLike, RationalLike] | ExactInterval"
BracketCallable: TypeAlias = Callable[[int], "ExactInterval | tuple[RationalLike, RationalLike] | RationalLike"]
TailBoundCallable: TypeAlias = Callable[[int], TailBoundResult]

BUILTIN_CONSTANTS: tuple[str, ...] = (
    "e",
    "ln2",
    "pi",
    "leonian_primes_base2",
    "teichmuller_real",
)

_CONSTANT_ALIASES: dict[str, str] = {
    "prime_root_carry_base2": "leonian_primes_base2",
}

_DEFAULT_SINGLE_PRECISION = 64
_DEFAULT_PRECISION_SCHEDULE: tuple[int, ...] = (16, 32, 64, 128, 256, 512, 1024, 2048, 4096)

__all__ = [
    "BUILTIN_CONSTANTS",
    "ExactInterval",
    "certify_constant",
    "e_interval",
    "is_wieferich_prime",
    "leonian_primes_interval",
    "ln2_interval",
    "mobius",
    "mobius_residue_antisequence",
    "pi_interval",
    "teichmuller_digits",
    "teichmuller_lift",
    "teichmuller_real_interval",
]


def _require_int(value: object, name: str, *, min_value: int | None = None) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError(f"{name} must be an int, got {type(value).__name__}")
    if min_value is not None and value < min_value:
        raise ValueError(f"{name} must be >= {min_value}, got {value}")
    return value


def _to_fraction(value: object, name: str) -> Fraction:
    if isinstance(value, bool) or not isinstance(value, Fraction | int):
        raise TypeError(f"{name} must be Fraction or int, got {type(value).__name__}")
    return value if isinstance(value, Fraction) else Fraction(value)


def _coerce_interval_operand(other: object) -> ExactInterval | None:
    if isinstance(other, ExactInterval):
        return other
    if not isinstance(other, bool) and isinstance(other, Fraction | int):
        f = other if isinstance(other, Fraction) else Fraction(other)
        return ExactInterval(f, f)
    return None


@dataclass(frozen=True)
class ExactInterval:
    """Closed exact rational interval ``[lo, hi]`` with outward-safe arithmetic.

    Both endpoints are stored as exact ``fractions.Fraction`` values satisfying
    ``lo <= hi``. Integer inputs are coerced to exact ``Fraction`` values;
    ``bool`` and floating-point inputs are rejected with ``TypeError``.

    Guarantee: Exact (zero floating-point intermediaries).
    """

    lo: Fraction
    hi: Fraction

    def __post_init__(self) -> None:
        lo_f = _to_fraction(self.lo, "lo")
        hi_f = _to_fraction(self.hi, "hi")
        if lo_f > hi_f:
            raise ValueError(f"ExactInterval requires lo <= hi, got lo={lo_f}, hi={hi_f}")
        object.__setattr__(self, "lo", lo_f)
        object.__setattr__(self, "hi", hi_f)

    @classmethod
    def point(cls, value: RationalLike) -> ExactInterval:
        """Construct a degenerate point interval ``[value, value]``."""
        f = _to_fraction(value, "value")
        return cls(f, f)

    @classmethod
    def from_bounds(cls, lo: RationalLike, hi: RationalLike) -> ExactInterval:
        """Construct ``ExactInterval(Fraction(lo), Fraction(hi))``."""
        return cls(_to_fraction(lo, "lo"), _to_fraction(hi, "hi"))

    @classmethod
    def from_decimal_digits(cls, digits: str) -> ExactInterval:
        """Construct the decimal prefix interval ``[0.digits, 0.digits + 10^-N]``."""
        if not isinstance(digits, str):
            raise TypeError(f"digits must be str, got {type(digits).__name__}")
        if digits == "":
            return cls(Fraction(0), Fraction(1))
        _validate_decimal_digits(digits)
        lo_int = int_from_digits(digits)
        den = 10 ** len(digits)
        return cls(Fraction(lo_int, den), Fraction(lo_int + 1, den))

    @property
    def width(self) -> Fraction:
        """Exact rational width ``hi - lo >= 0``."""
        return self.hi - self.lo

    @property
    def midpoint(self) -> Fraction:
        """Exact rational midpoint ``(lo + hi) / 2``."""
        return (self.lo + self.hi) / 2

    @property
    def is_point(self) -> bool:
        """Return ``True`` iff ``lo == hi``."""
        return self.lo == self.hi

    def contains(self, x: RationalLike | ExactInterval) -> bool:
        """Return ``True`` iff ``x`` (a rational point or sub-interval) lies in ``[lo, hi]``."""
        if isinstance(x, ExactInterval):
            return self.lo <= x.lo and x.hi <= self.hi
        f = _to_fraction(x, "x")
        return self.lo <= f <= self.hi

    def __contains__(self, x: object) -> bool:
        if isinstance(x, ExactInterval):
            return self.contains(x)
        if not isinstance(x, bool) and isinstance(x, Fraction | int):
            return self.contains(x)
        return False

    def overlaps(self, other: ExactInterval) -> bool:
        """Return ``True`` iff ``self`` and ``other`` have non-empty intersection."""
        if not isinstance(other, ExactInterval):
            raise TypeError(f"other must be ExactInterval, got {type(other).__name__}")
        return self.lo <= other.hi and other.lo <= self.hi

    def intersect(self, other: ExactInterval) -> ExactInterval:
        """Return the exact intersection ``self ∩ other``, or raise ``ValueError`` if disjoint."""
        if not isinstance(other, ExactInterval):
            raise TypeError(f"other must be ExactInterval, got {type(other).__name__}")
        lo = max(self.lo, other.lo)
        hi = min(self.hi, other.hi)
        if lo > hi:
            raise ValueError(f"intervals {self} and {other} are disjoint")
        return ExactInterval(lo, hi)

    def hull(self, other: ExactInterval) -> ExactInterval:
        """Return the tightest interval enclosing ``self ∪ other``."""
        if not isinstance(other, ExactInterval):
            raise TypeError(f"other must be ExactInterval, got {type(other).__name__}")
        return ExactInterval(min(self.lo, other.lo), max(self.hi, other.hi))

    def shift(self, delta: RationalLike) -> ExactInterval:
        """Translate the interval by an exact rational scalar ``delta``."""
        d = _to_fraction(delta, "delta")
        return ExactInterval(self.lo + d, self.hi + d)

    def reciprocal(self) -> ExactInterval:
        """Return the exact reciprocal interval ``[1/hi, 1/lo]`` when ``0`` is excluded.

        Raises ``ZeroDivisionError`` if ``lo <= 0 <= hi``.
        """
        if self.lo <= 0 <= self.hi:
            raise ZeroDivisionError(
                f"cannot take reciprocal of interval containing zero: [{self.lo}, {self.hi}]"
            )
        return ExactInterval(Fraction(1, 1) / self.hi, Fraction(1, 1) / self.lo)

    def __neg__(self) -> ExactInterval:
        return ExactInterval(-self.hi, -self.lo)

    def __pos__(self) -> ExactInterval:
        return self

    def __abs__(self) -> ExactInterval:
        if self.lo >= 0:
            return self
        if self.hi <= 0:
            return -self
        return ExactInterval(Fraction(0), max(-self.lo, self.hi))

    def __add__(self, other: ExactInterval | RationalLike) -> ExactInterval:
        rhs = _coerce_interval_operand(other)
        if rhs is None:
            return NotImplemented
        return ExactInterval(self.lo + rhs.lo, self.hi + rhs.hi)

    def __radd__(self, other: RationalLike) -> ExactInterval:
        lhs = _coerce_interval_operand(other)
        if lhs is None:
            return NotImplemented
        return ExactInterval(lhs.lo + self.lo, lhs.hi + self.hi)

    def __sub__(self, other: ExactInterval | RationalLike) -> ExactInterval:
        rhs = _coerce_interval_operand(other)
        if rhs is None:
            return NotImplemented
        return ExactInterval(self.lo - rhs.hi, self.hi - rhs.lo)

    def __rsub__(self, other: RationalLike) -> ExactInterval:
        lhs = _coerce_interval_operand(other)
        if lhs is None:
            return NotImplemented
        return ExactInterval(lhs.lo - self.hi, lhs.hi - self.lo)

    def __mul__(self, other: ExactInterval | RationalLike) -> ExactInterval:
        rhs = _coerce_interval_operand(other)
        if rhs is None:
            return NotImplemented
        p1 = self.lo * rhs.lo
        p2 = self.lo * rhs.hi
        p3 = self.hi * rhs.lo
        p4 = self.hi * rhs.hi
        return ExactInterval(min(p1, p2, p3, p4), max(p1, p2, p3, p4))

    def __rmul__(self, other: RationalLike) -> ExactInterval:
        return self.__mul__(other)

    def __truediv__(self, other: ExactInterval | RationalLike) -> ExactInterval:
        rhs = _coerce_interval_operand(other)
        if rhs is None:
            return NotImplemented
        return self * rhs.reciprocal()

    def __rtruediv__(self, other: RationalLike) -> ExactInterval:
        lhs = _coerce_interval_operand(other)
        if lhs is None:
            return NotImplemented
        return lhs * self.reciprocal()

    def __pow__(self, exponent: int) -> ExactInterval:
        if isinstance(exponent, bool) or not isinstance(exponent, int):
            return NotImplemented
        if exponent == 0:
            return ExactInterval(Fraction(1), Fraction(1))
        if exponent < 0:
            return self.reciprocal() ** (-exponent)
        if exponent % 2 == 1:
            return ExactInterval(self.lo**exponent, self.hi**exponent)
        if self.lo >= 0:
            return ExactInterval(self.lo**exponent, self.hi**exponent)
        if self.hi <= 0:
            return ExactInterval(self.hi**exponent, self.lo**exponent)
        mag = max(-self.lo, self.hi)
        return ExactInterval(Fraction(0), mag**exponent)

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
        """Certify an expansion prefix over ``[lo, hi]`` via ``certify_rational_interval``.

        Guarantee: Certified (for built-in maps and ``interval_certifier``); Heuristic
        when passing a custom ``expansion`` callable without ``interval_certifier``.
        """
        return certify_rational_interval(
            expansion,
            self.lo,
            self.hi,
            max_terms=max_terms,
            guard=guard,
            interval_certifier=interval_certifier,
            assume_interval_cylinders=assume_interval_cylinders,
            algorithm=algorithm,
        )


# ---------------------------------------------------------------------------
# Binary-splitting exact rational series evaluators
# ---------------------------------------------------------------------------


def _binary_split_exp_unit(a: int, b: int) -> tuple[int, int]:
    """Return ``(P, Q)`` with ``Q = b!/a!`` and ``P/Q = sum_{k=a+1}^{b} a!/k!``."""
    if b - a == 1:
        return 1, b
    m = (a + b) // 2
    p1, q1 = _binary_split_exp_unit(a, m)
    p2, q2 = _binary_split_exp_unit(m, b)
    return p1 * q2 + p2, q1 * q2


def _binary_split_odd_geom(a: int, b: int, q: int, alternating: bool) -> tuple[int, int, int]:
    """Return ``(P, Q, q^(b-a))`` for ``sum_{k=a}^{b-1} (s^(k-a)) / ((2k+1) * q^(k-a))``."""
    if b - a == 1:
        return 1, 2 * a + 1, q
    m = (a + b) // 2
    p1, q1, r1 = _binary_split_odd_geom(a, m, q, alternating)
    p2, q2, r2 = _binary_split_odd_geom(m, b, q, alternating)
    if alternating and (m - a) % 2 == 1:
        p2 = -p2
    return p1 * q2 * r1 + p2 * q1, q1 * q2 * r1, r1 * r2


def e_interval(n_terms: int = 32) -> ExactInterval:
    """Return a proved exact rational enclosure ``[lo, hi]`` of Euler's number ``e``.

    Uses binary splitting on $S_N = \\sum_{k=0}^{N} 1/k!$ together with the
    unconditional geometric remainder bound $0 < e - S_N < \\frac{1}{N \\cdot N!}$
    for every $N \\ge 1$.

    Guarantee: Certified (exact rational enclosure).
    """
    n = _require_int(n_terms, "n_terms", min_value=1)
    p, q = _binary_split_exp_unit(0, n)
    # S_n = 1 + p/q = (q + p)/q;  e in [S_n, S_n + 1/(n * q)]
    num_lo = q + p
    lo = Fraction(num_lo, q)
    hi = Fraction(num_lo * n + 1, q * n)
    return ExactInterval(lo, hi)


def ln2_interval(n_terms: int = 32) -> ExactInterval:
    """Return a proved exact rational enclosure ``[lo, hi]`` of ``ln(2)``.

    Evaluates the positive hyperbolic series
    $\\ln 2 = 2 \\operatorname{artanh}(1/3) = \\frac{2}{3} \\sum_{k=0}^{\\infty} \\frac{1}{(2k+1) 9^k}$
    via binary splitting with the exact geometric tail bound
    $0 < \\ln 2 - S_N < \\frac{3}{4(2N+1) 9^N}$ for every $N \\ge 1$.

    Guarantee: Certified (exact rational enclosure).
    """
    n = _require_int(n_terms, "n_terms", min_value=1)
    p, q, nine_n = _binary_split_odd_geom(0, n, 9, alternating=False)
    lo = Fraction(2 * p, 3 * q)
    tail = Fraction(3, 4 * (2 * n + 1) * nine_n)
    return ExactInterval(lo, lo + tail)


def _arctan_inv_interval(m: int, n_terms: int) -> ExactInterval:
    """Exact enclosure of ``arctan(1/m)`` ($m \\ge 2$) via alternating binary splitting."""
    p, q, m2_n = _binary_split_odd_geom(0, n_terms, m * m, alternating=True)
    s_n = Fraction(p, m * q)
    first_omitted = Fraction(1, (2 * n_terms + 1) * m * m2_n)
    if n_terms % 2 == 0:
        # First omitted term (+1 / ((2N+1) m^{2N+1})) is positive.
        return ExactInterval(s_n, s_n + first_omitted)
    # First omitted term is negative.
    return ExactInterval(s_n - first_omitted, s_n)


def pi_interval(n_terms: int = 32) -> ExactInterval:
    """Return a proved exact rational enclosure ``[lo, hi]`` of ``pi``.

    Uses Machin's identity $\\pi = 16 \\arctan(1/5) - 4 \\arctan(1/239)$ with
    alternating-series binary splitting and outward ``ExactInterval`` arithmetic.

    Guarantee: Certified (exact rational enclosure).
    """
    n = _require_int(n_terms, "n_terms", min_value=1)
    # log(239^2) / log(5^2) ~ 3.40, so ceil(n/3) + 1 terms match precision cleanly.
    n_239 = max(1, (n + 2) // 3 + 1)
    atan_5 = _arctan_inv_interval(5, n)
    atan_239 = _arctan_inv_interval(239, n_239)
    return atan_5 * 16 - atan_239 * 4


def leonian_primes_interval(
    n_primes: int = 64,
    *,
    base: int = 2,
    guard_bits: int = 96,
) -> ExactInterval:
    """Return a proved exact rational enclosure of the carry-generating constant ``Lambda_b(P)``.

    By the Retrospective Sigma–Delta Duality (Paper 9), the Model B square-root
    carry constant on primes satisfies
    $\\Lambda_b(\\mathcal{P}) = \\sum_{j=1}^{\\infty} c_j^{(b)} b^{-j} = \\sum_{j=1}^{\\infty} \\{\\sqrt{p_j}\\} b^{-j}$,
    where $c_j^{(b)} \\in \\{0, 1, \\dots, b\\}$ are the 0-ambiguity certified carries
    returned by ``ceexp.rootchains.certified_root_chain``. Truncating at $N$
    primes yields the exact enclosure
    $[S_N,\\; S_N + \\frac{b}{(b-1)b^N}]$.

    Guarantee: Certified (0-ambiguity carries + exact rational tail bound).
    """
    n = _require_int(n_primes, "n_primes", min_value=1)
    b = _require_int(base, "base", min_value=2)
    g = _require_int(guard_bits, "guard_bits", min_value=16)

    primes = first_primes(n)
    chain = certified_root_chain(primes, base=b, model="B", guard_bits=g, max_lag=0)
    num = 0
    for carry in chain.carries:
        num = num * b + carry
    den = b**n
    lo = Fraction(num, den)
    hi = Fraction(num * (b - 1) + b, (b - 1) * den)
    return ExactInterval(lo, hi)


# ---------------------------------------------------------------------------
# Exact Möbius–Teichmüller p-adic helpers (Paper 8)
# ---------------------------------------------------------------------------


def mobius(n: int) -> int:
    """Exact Möbius function ``mu(n)`` in ``{-1, 0, 1}`` for integer ``n >= 1``.

    Guarantee: Exact.
    """
    x = _require_int(n, "n", min_value=1)
    if x == 1:
        return 1
    sign = 1
    d = 2
    while d * d <= x:
        if x % d == 0:
            x //= d
            if x % d == 0:
                return 0
            sign = -sign
        d = 3 if d == 2 else d + 2
    if x > 1:
        sign = -sign
    return sign


def _divisors(n: int) -> list[int]:
    """Return all positive divisors of ``n >= 1`` in sorted order."""
    small: list[int] = []
    large: list[int] = []
    d = 1
    while d * d <= n:
        if n % d == 0:
            small.append(d)
            q = n // d
            if q != d:
                large.append(q)
        d += 1
    large.reverse()
    return small + large


# Mobius anti-sequence of modular residues g_b(n) & reciprocal semiprime zeros
# (Parra-Mobius anti-sequence / Anti-sucesion de Parra; Ceros Reciprocos de Parra).
def mobius_residue_antisequence(b: int, n: int) -> int:
    """Exact Möbius anti-sequence ``g_b(n) = (mu * f_b)(n)`` for ``f_b(d) = b^d mod d``.

    Evaluates the Dirichlet convolution
    $g_b(n) = \\sum_{d \\mid n} \\mu(n / d)\\,(b^d \\bmod d)$ with $f_b(1) = 0$.
    At every prime power $n = p^k$ ($k \\ge 1$), satisfies the exact
    Möbius–Teichmüller digit-extraction identity
    $g_b(p^k) = d_{k-1}(b, p)\\, p^{k-1}$ (Paper 8), so $g_b(p^2) = 0$
    characterizes base-$b$ Wieferich primes ($1 \\le b < p$).

    Guarantee: Exact.
    """
    b_i = _require_int(b, "b", min_value=1)
    n_i = _require_int(n, "n", min_value=1)
    total = 0
    for d in _divisors(n_i):
        mu_val = mobius(n_i // d)
        if mu_val == 0:
            continue
        f_d = 0 if d == 1 else pow(b_i, d, d)
        total += mu_val * f_d
    return total


def _require_prime(p: int, name: str = "p") -> int:
    p_i = _require_int(p, name, min_value=2)
    if not _is_prime_mr(p_i):
        raise ValueError(f"{name} must be prime, got {p_i}")
    return p_i


def is_wieferich_prime(p: int, base: int = 2) -> bool:
    """Return ``True`` iff prime ``p`` is a base-``base`` Wieferich prime (``base^(p-1) == 1 mod p^2``).

    Returns ``False`` when ``p | base``.

    Guarantee: Exact.
    """
    p_i = _require_prime(p, "p")
    b_i = _require_int(base, "base", min_value=2)
    if b_i % p_i == 0:
        return False
    return pow(b_i, p_i - 1, p_i * p_i) == 1


def teichmuller_lift(b: int, p: int, precision: int) -> int:
    """Compute the exact Teichmüller representative ``omega_p(b) mod p^precision``.

    Uses quadratic Hensel lifting on $x^{p-1} - 1 = 0$ in $\\mathbb{Z}_p$
    ($O(\\log \\text{precision})$ Newton steps), returning the unique integer in
    $[0, p^{\\text{precision}})$ satisfying $x \\equiv b \\pmod p$ and
    $x^p \\equiv x \\pmod{p^{\\text{precision}}}$.

    Guarantee: Exact.
    """
    b_i = _require_int(b, "b", min_value=0)
    p_i = _require_prime(p, "p")
    prec = _require_int(precision, "precision", min_value=1)

    r = b_i % p_i
    if r == 0:
        return 0
    if p_i == 2:
        return 1

    x = r
    m = 1
    while m < prec:
        next_m = min(2 * m, prec)
        next_mod = p_i**next_m
        x_pm2 = pow(x, p_i - 2, next_mod)
        fx = (x_pm2 * x - 1) % next_mod
        dfx = ((p_i - 1) * x_pm2) % next_mod
        x = (x - fx * pow(dfx, -1, next_mod)) % next_mod
        m = next_m
    return x


def _int_to_base_digits_le(val: int, base: int, count: int) -> list[int]:
    """Extract exactly ``count`` little-endian base-``base`` digits via divide-and-conquer."""
    if count <= 32:
        out: list[int] = []
        cur = val
        for _ in range(count):
            cur, d = divmod(cur, base)
            out.append(d)
        return out
    half = count // 2
    q, r = divmod(val, base**half)
    return _int_to_base_digits_le(r, base, half) + _int_to_base_digits_le(q, base, count - half)


def teichmuller_digits(b: int, p: int, count: int) -> tuple[int, ...]:
    """Return the first ``count`` canonical $p$-adic digits ``(d_0, d_1, ..., d_{count-1})`` of ``omega_p(b)``.

    Satisfies $\\omega_p(b) \\equiv \\sum_{k=0}^{\\text{count}-1} d_k p^k \\pmod{p^{\\text{count}}}$
    with $d_0 = b \\bmod p$ and $0 \\le d_k < p$.

    Guarantee: Exact.
    """
    b_i = _require_int(b, "b", min_value=0)
    p_i = _require_prime(p, "p")
    cnt = _require_int(count, "count", min_value=1)
    lifted = teichmuller_lift(b_i, p_i, cnt)
    return tuple(_int_to_base_digits_le(lifted, p_i, cnt))


def teichmuller_real_interval(
    base: int = 2,
    prime: int = 5,
    precision: int = 64,
) -> ExactInterval:
    """Return a proved exact rational enclosure of the Teichmüller–Monna real ``Theta_{b,p}``.

    For $\\omega_p(b) = \\sum_{k=0}^{\\infty} d_k p^k \\in \\mathbb{Z}_p$, embeds the
    $p$-adic digits into $[0, 1]$ via the canonical Monna map (Paper 8):
    $$\\Theta_{b,p} = \\sum_{k=0}^{\\infty} \\frac{d_k}{p^{k+1}} = \\sum_{r=1}^{\\infty} \\frac{g_b(p^r)}{p^{2r-1}} = (0.d_0 d_1 d_2 \\dots)_p.$$
    Truncating at ``precision`` digits yields the exact base-$p$ cylinder
    $[M / p^{\\text{precision}},\\; (M + 1) / p^{\\text{precision}}]$.

    Guarantee: Certified (exact $p$-adic lift + exact base-$p$ cylinder enclosure).
    """
    b_i = _require_int(base, "base", min_value=1)
    p_i = _require_prime(prime, "prime")
    prec = _require_int(precision, "precision", min_value=1)

    digits = teichmuller_digits(b_i, p_i, prec)
    num = int_from_base_digits(digits, p_i)
    den = p_i**prec
    return ExactInterval(Fraction(num, den), Fraction(num + 1, den))


# ---------------------------------------------------------------------------
# High-level constant certification driver
# ---------------------------------------------------------------------------


def _build_precision_schedule(
    precision_steps: int | Sequence[int] | None,
    max_terms: int | None,
) -> tuple[int, ...]:
    if precision_steps is None:
        if max_terms is None:
            return (_DEFAULT_SINGLE_PRECISION,)
        return _DEFAULT_PRECISION_SCHEDULE
    if isinstance(precision_steps, bool):
        raise TypeError("precision_steps must be an int, Sequence[int], or None, got bool")
    if isinstance(precision_steps, int):
        cap = _require_int(precision_steps, "precision_steps", min_value=1)
        if max_terms is None:
            return (cap,)
        steps: list[int] = []
        cur = min(16, cap)
        while cur < cap:
            steps.append(cur)
            cur *= 2
        steps.append(cap)
        return tuple(steps)
    if isinstance(precision_steps, str | bytes) or not isinstance(precision_steps, Sequence):
        raise TypeError(
            f"precision_steps must be an int, Sequence[int], or None, got {type(precision_steps).__name__}"
        )
    if not precision_steps:
        raise ValueError("precision_steps sequence must be non-empty")
    validated = tuple(_require_int(s, "precision_steps element", min_value=1) for s in precision_steps)
    if max_terms is None:
        return (validated[-1],)
    return validated


def _coerce_interval(raw: object, context: str) -> ExactInterval:
    if isinstance(raw, ExactInterval):
        return raw
    if isinstance(raw, tuple) and len(raw) == 2:
        return ExactInterval(_to_fraction(raw[0], f"{context}[0]"), _to_fraction(raw[1], f"{context}[1]"))
    raise TypeError(
        f"{context} must return ExactInterval or a 2-tuple (lo, hi), got {type(raw).__name__}"
    )


def _evaluate_step_interval(
    fn: BracketCallable,
    n: int,
    tail_bound: TailBoundCallable | None,
) -> ExactInterval:
    val = fn(n)
    if tail_bound is None:
        if not isinstance(val, bool) and isinstance(val, Fraction | int):
            raise ValueError(
                "tail_bound must be provided when term_or_bracket(N) returns a scalar partial sum"
            )
        return _coerce_interval(val, "term_or_bracket(N)")

    if isinstance(val, ExactInterval | tuple):
        raise ValueError(
            "tail_bound is only used when term_or_bracket(N) returns a scalar rational partial sum"
        )
    s_n = _to_fraction(val, "term_or_bracket(N)")
    tb = tail_bound(n)
    if isinstance(tb, ExactInterval):
        return ExactInterval(s_n + tb.lo, s_n + tb.hi)
    if isinstance(tb, tuple) and len(tb) == 2:
        t_lo = _to_fraction(tb[0], "tail_bound(N)[0]")
        t_hi = _to_fraction(tb[1], "tail_bound(N)[1]")
        if t_lo > t_hi:
            raise ValueError(f"tail_bound(N) requires tail_lo <= tail_hi, got ({t_lo}, {t_hi})")
        return ExactInterval(s_n + t_lo, s_n + t_hi)
    err = _to_fraction(tb, "tail_bound(N)")
    if err < 0:
        raise ValueError(f"scalar tail_bound(N) must be >= 0, got {err}")
    return ExactInterval(s_n - err, s_n + err)


def _resolve_builtin_bracket(
    name: str,
    *,
    base: int,
    prime: int,
) -> Callable[[int], ExactInterval]:
    canonical = _CONSTANT_ALIASES.get(name, name)
    if canonical == "e":
        return e_interval
    if canonical == "ln2":
        return ln2_interval
    if canonical == "pi":
        return pi_interval
    if canonical == "leonian_primes_base2":
        return lambda n: leonian_primes_interval(n, base=2)
    if canonical == "teichmuller_real":
        b_i = _require_int(base, "base", min_value=1)
        p_i = _require_prime(prime, "prime")
        return lambda n: teichmuller_real_interval(base=b_i, prime=p_i, precision=n)
    valid = ", ".join(BUILTIN_CONSTANTS)
    raise ValueError(f"unknown built-in constant {name!r}; expected one of: {valid}")


def certify_constant(
    expansion: str | Callable[..., list[int]] | None,
    term_or_bracket: (
        str
        | ExactInterval
        | tuple[RationalLike, RationalLike]
        | BracketCallable
    ),
    *,
    tail_bound: TailBoundCallable | None = None,
    precision_steps: int | Sequence[int] | None = None,
    max_terms: int | None = None,
    guard: int | None = None,
    interval_certifier: Callable[[Fraction, Fraction, int | None], list[int]] | None = None,
    assume_interval_cylinders: bool = False,
    algorithm: str | None = None,
    base: int = 2,
    prime: int = 5,
) -> ExpansionCertificate:
    """Certify an expansion prefix of a real constant from an exact enclosure or series.

    Accepts any of three exact constant specifications in ``term_or_bracket``:

    1. **Built-in named constant (``str``):** ``"e"``, ``"ln2"``, ``"pi"``,
       ``"leonian_primes_base2"`` ($\\Lambda_2(\\mathcal{P})$ via
       ``certified_root_chain``), or ``"teichmuller_real"`` ($\\Theta_{b,p}$ via
       exact $p$-adic lift; configure ``base`` and ``prime``, default ``(2, 5)``).
    2. **Static exact bracket:** an ``ExactInterval`` or ``(lo, hi)`` rational pair.
    3. **Convergent series / bracket callable:** ``fn(N) -> ExactInterval | (lo, hi)``
       (with ``tail_bound=None``), or ``partial_sum_fn(N) -> Fraction`` paired with
       ``tail_bound(N)`` returning either a non-negative symmetric error bound
       $E_N \\ge 0$ (forming $[S_N - E_N, S_N + E_N]$) or a directed interval
       ``(tail_lo, tail_hi)`` / ``ExactInterval`` (forming
       $[S_N + \\text{tail\\_lo}, S_N + \\text{tail\\_hi}]$).

    When ``max_terms`` is specified for a callable or built-in constant,
    automatically advances through ``precision_steps`` (default doubling schedule
    ``16, 32, 64, ..., 4096``) until at least ``max_terms`` terms are certified
    or the final precision budget is reached.

    Guarantee: Certified (for built-in maps and ``interval_certifier`` over proved
    input enclosures).
    """
    effective_max_terms = _validate_max_terms(max_terms)

    # Static ExactInterval or (lo, hi) tuple
    if isinstance(term_or_bracket, ExactInterval) or (
        isinstance(term_or_bracket, tuple) and len(term_or_bracket) == 2
    ):
        if tail_bound is not None:
            raise ValueError("tail_bound cannot be passed with a static interval bracket")
        iv = _coerce_interval(term_or_bracket, "term_or_bracket")
        return iv.certify(
            expansion,
            max_terms=effective_max_terms,
            guard=guard,
            interval_certifier=interval_certifier,
            assume_interval_cylinders=assume_interval_cylinders,
            algorithm=algorithm,
        )

    if isinstance(term_or_bracket, str):
        if tail_bound is not None:
            raise ValueError("tail_bound cannot be passed with a built-in constant name")
        bracket_fn: BracketCallable = _resolve_builtin_bracket(
            term_or_bracket, base=base, prime=prime
        )
        eff_tail_bound: TailBoundCallable | None = None
    elif callable(term_or_bracket):
        if tail_bound is not None and not callable(tail_bound):
            raise TypeError(f"tail_bound must be callable or None, got {type(tail_bound).__name__}")
        bracket_fn = term_or_bracket
        eff_tail_bound = tail_bound
    else:
        raise TypeError(
            "term_or_bracket must be a built-in constant name, ExactInterval, "
            f"(lo, hi) tuple, or callable, got {type(term_or_bracket).__name__}"
        )

    schedule = _build_precision_schedule(precision_steps, effective_max_terms)
    last_cert: ExpansionCertificate | None = None
    for idx, n_step in enumerate(schedule):
        iv = _evaluate_step_interval(bracket_fn, n_step, eff_tail_bound)
        is_last = idx == len(schedule) - 1
        # If an early coarse bracket straddles zero (lo < 0 <= hi), keep refining.
        if iv.lo < 0 <= iv.hi and not is_last:
            continue
        cert = iv.certify(
            expansion,
            max_terms=effective_max_terms,
            guard=guard,
            interval_certifier=interval_certifier,
            assume_interval_cylinders=assume_interval_cylinders,
            algorithm=algorithm,
        )
        last_cert = cert
        if effective_max_terms is None or len(cert.terms) >= effective_max_terms:
            return cert

    assert last_cert is not None  # schedule is always non-empty
    return last_cert
