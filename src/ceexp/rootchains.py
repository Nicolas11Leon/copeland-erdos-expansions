"""Quadratic-unit expansion unification and interval-certified root remainder chains.

Implements core computational primitives from Paper 6:
  - Exact quadratic-field arithmetic in Q(sqrt(D)) for unifying all five
    classical expansion maps (continued fraction, Engel, Pierce, Luroth,
    greedy Egyptian) on quadratic units t^2 - C*t + 1 = 0 (C >= 3).
  - Exact rational interval bracketing of quadratic irrationals (A + B*sqrt(D))/C.
  - Exact shrinking-precision interval-certified square-root remainder and carry
    chains (Model A for base=1, Model B for base >= 2) with 0-ambiguity assertion
    on every carry step and optional gmpy2.isqrt acceleration.
  - Exact high-precision evaluation of the Fibonacci square-root triple residual
    sqrt(F_{n+4}) - sqrt(F_{n+2}) - sqrt(F_n) and its Binet asymptotic leading term.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
import math

try:
    from gmpy2 import isqrt as _isqrt
except ImportError:  # pragma: no cover - optional backend
    from math import isqrt as _isqrt

__all__ = [
    "FibonacciTripleResidual",
    "QuadraticUnitExpansions",
    "RootChainResult",
    "certified_root_chain",
    "fibonacci_triple_residual",
    "quad_rational_interval",
    "quadratic_unit_expansions",
]


def _require_int(value: object, name: str, *, min_value: int | None = None) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError(f"{name} must be an int, got {type(value).__name__}")
    if min_value is not None and value < min_value:
        raise ValueError(f"{name} must be >= {min_value}, got {value}")
    return value


def _reduce_quad(a: int, b: int, c: int) -> tuple[int, int, int]:
    if c < 0:
        a, b, c = -a, -b, -c
    g = math.gcd(math.gcd(abs(a), abs(b)), c)
    return a // g, b // g, c // g


def _floor_quad(a: int, b: int, c: int, d: int) -> int:
    """Exact floor((a + b*sqrt(d)) / c) for c > 0 and non-square d > 0."""
    if b >= 0:
        num = a + int(_isqrt(b * b * d))
    else:
        bbd = b * b * d
        s = int(_isqrt(bbd))
        num = a - (s if s * s == bbd else s + 1)
    return num // c


def _ceil_quad(a: int, b: int, c: int, d: int) -> int:
    """Exact ceil((a + b*sqrt(d)) / c) for c > 0 and non-square d > 0."""
    fl = _floor_quad(a, b, c, d)
    if b == 0 and a % c == 0:
        return fl
    return fl + 1


def _inv_quad(a: int, b: int, c: int, d: int) -> tuple[int, int, int]:
    den = a * a - b * b * d
    na, nb = c * a, -c * b
    if den < 0:
        den, na, nb = -den, -na, -nb
    return _reduce_quad(na, nb, den)


def _run_quad_map(
    mode: str, a: int, b: int, c: int, d: int, steps: int
) -> tuple[int, ...]:
    terms: list[int] = []
    if mode == "continued_fraction":
        a0 = _floor_quad(a, b, c, d)
        terms.append(a0)
        a, b, c = _reduce_quad(a - a0 * c, b, c)
        for _ in range(steps - 1):
            na, nb, den = _inv_quad(a, b, c, d)
            t = _floor_quad(na, nb, den, d)
            terms.append(t)
            a, b, c = _reduce_quad(na - t * den, nb, den)
        return tuple(terms)

    for _ in range(steps):
        na, nb, den = _inv_quad(a, b, c, d)
        if mode == "pierce":
            t = _floor_quad(na, nb, den, d)
            a, b, c = _reduce_quad(c - t * a, -t * b, c)
        elif mode == "engel":
            t = _ceil_quad(na, nb, den, d)
            a, b, c = _reduce_quad(t * a - c, t * b, c)
        elif mode == "luroth":
            t = _ceil_quad(na, nb, den, d)
            a, b, c = _reduce_quad((t - 1) * (t * a - c), (t - 1) * t * b, c)
        elif mode == "greedy_egyptian":
            t = _ceil_quad(na, nb, den, d)
            a, b, c = _reduce_quad(t * a - c, t * b, c * t)
        else:  # pragma: no cover - internal invariant
            raise ValueError(f"unknown mode: {mode}")
        terms.append(t)
    return tuple(terms)


@dataclass(frozen=True)
class QuadraticUnitExpansions:
    """All five classical expansions of the quadratic unit t = (C - sqrt(C^2 - 4)) / 2."""

    C: int
    discriminant: int
    steps: int
    continued_fraction: tuple[int, ...]
    engel: tuple[int, ...]
    pierce: tuple[int, ...]
    luroth: tuple[int, ...]
    greedy_egyptian: tuple[int, ...]
    engel_traces: tuple[int, ...]
    pierce_traces: tuple[int, ...]


def quadratic_unit_expansions(C: int, steps: int = 8) -> QuadraticUnitExpansions:
    """Compute exact prefixes of all 5 expansions for the unit t^2 - C*t + 1 = 0.

    For integer trace C >= 3, t = (C - sqrt(C^2 - 4)) / 2 lies in (0, 1).
    Also returns the exact Engel trace recurrence C_{k+1} = C_k^2 - 2 and
    Pierce trace recurrence D_{k+1} = D_k^3 - 3*D_k (Paper 6, Theorem 2.1).
    """
    c_i = _require_int(C, "C", min_value=3)
    steps_i = _require_int(steps, "steps", min_value=1)
    delta = c_i * c_i - 4

    cf = _run_quad_map("continued_fraction", c_i, -1, 2, delta, steps_i)
    eng = _run_quad_map("engel", c_i, -1, 2, delta, steps_i)
    prc = _run_quad_map("pierce", c_i, -1, 2, delta, steps_i)
    lur = _run_quad_map("luroth", c_i, -1, 2, delta, steps_i)
    egy = _run_quad_map("greedy_egyptian", c_i, -1, 2, delta, steps_i)

    e_traces: list[int] = [c_i]
    p_traces: list[int] = [c_i]
    for _ in range(steps_i - 1):
        prev_e = e_traces[-1]
        e_traces.append(prev_e * prev_e - 2)
        prev_p = p_traces[-1]
        p_traces.append(prev_p * prev_p * prev_p - 3 * prev_p)

    return QuadraticUnitExpansions(
        C=c_i,
        discriminant=delta,
        steps=steps_i,
        continued_fraction=cf,
        engel=eng,
        pierce=prc,
        luroth=lur,
        greedy_egyptian=egy,
        engel_traces=tuple(e_traces),
        pierce_traces=tuple(p_traces),
    )


def quad_rational_interval(
    A: int,
    B: int,
    C: int,
    D: int,
    *,
    prec_bits: int = 256,
) -> tuple[Fraction, Fraction]:
    """Return an exact rational interval [lo, hi] bracketing (A + B*sqrt(D)) / C.

    Width is at most 1 / (C * 2^prec_bits) (zero when B^2*D is a perfect square).
    """
    a_i = _require_int(A, "A")
    b_i = _require_int(B, "B")
    c_i = _require_int(C, "C", min_value=1)
    d_i = _require_int(D, "D", min_value=0)
    p_i = _require_int(prec_bits, "prec_bits", min_value=1)

    den = c_i << p_i
    shifted = (b_i * b_i * d_i) << (2 * p_i)
    s = int(_isqrt(shifted))
    exact = s * s == shifted
    if b_i >= 0:
        lo_num = (a_i << p_i) + s
        hi_num = lo_num if exact else lo_num + 1
    else:
        hi_num = (a_i << p_i) - s
        lo_num = hi_num if exact else hi_num - 1
    return Fraction(lo_num, den), Fraction(hi_num, den)


def _autocorr(xs: Sequence[float] | Sequence[int], max_lag: int) -> tuple[float, ...]:
    n = len(xs)
    if n <= 1 or max_lag <= 0:
        return ()
    mu = sum(xs) / n
    var = sum((x - mu) ** 2 for x in xs) / n
    if var == 0.0:
        return tuple(0.0 for _ in range(min(max_lag, n - 1)))
    lags = min(max_lag, n - 1)
    return tuple(
        sum((xs[i] - mu) * (xs[i + h] - mu) for i in range(n - h))
        / ((n - h) * var)
        for h in range(1, lags + 1)
    )


def _discrepancies(xs: Sequence[float]) -> tuple[float, float]:
    """Return (star_discrepancy D*, Kolmogorov-Smirnov D) against Uniform[0, 1)."""
    n = len(xs)
    if n == 0:
        return 0.0, 0.0
    s = sorted(xs)
    max_plus = max((i + 1) / n - x for i, x in enumerate(s))
    max_minus = max(x - i / n for i, x in enumerate(s))
    return max(max_plus, max_minus), max_plus + max_minus


@dataclass(frozen=True)
class RootChainResult:
    """Result of an interval-certified square-root remainder and carry chain."""

    model: str
    base: int
    length: int
    carries: tuple[int, ...]
    remainders: tuple[float, ...]
    mean_carry: float
    mean_remainder: float
    carry_autocorrelation: tuple[float, ...]
    remainder_autocorrelation: tuple[float, ...]
    star_discrepancy: float
    ks_discrepancy: float


def certified_root_chain(
    values: Sequence[int],
    base: int = 2,
    *,
    model: str = "B",
    guard_bits: int = 96,
    max_lag: int = 3,
) -> RootChainResult:
    """Run an exact interval-certified square-root remainder/carry chain.

    Parameters
    ----------
    values:
        Non-empty sequence of non-negative integers v_1, ..., v_N.
    base:
        Base multiplier b. Must be 1 for model="A" and >= 2 for model="B".
    model:
        "A" (additive, r_k = {r_{k-1} + {sqrt(v_k)}}) or
        "B" (coupled base-b, r_k = {b*r_{k-1} + {sqrt(v_k)}}).
    guard_bits:
        Extra binary guard precision bits (default 96). Uses shrinking precision
        P_k = ceil((N - 1 - k) * log2(b)) + guard_bits for Model B and verifies
        c_lo == c_hi on every step (0 ambiguous carries).
    max_lag:
        Number of autocorrelation lags to compute (default 3).
    """
    if not values:
        raise ValueError("values must be non-empty")
    seq = [_require_int(v, "value", min_value=0) for v in values]
    guard = _require_int(guard_bits, "guard_bits", min_value=16)
    max_lag_i = _require_int(max_lag, "max_lag", min_value=0)
    b_i = _require_int(base, "base", min_value=1)

    if model not in ("A", "B"):
        raise ValueError(f"model must be 'A' or 'B', got {model!r}")
    if model == "A" and b_i != 1:
        raise ValueError(f"model 'A' requires base == 1, got {b_i}")
    if model == "B" and b_i < 2:
        raise ValueError(f"model 'B' requires base >= 2, got {b_i}")

    n = len(seq)
    carries: list[int] = []
    remainders: list[float] = []

    if model == "A":
        prec = max(128, guard)
        shift = 1 << prec
        r_lo = 0
        r_hi = 0
        for k, x in enumerate(seq):
            fl = int(_isqrt(x))
            if fl * fl == x:
                f_lo = f_hi = 0
            else:
                sq = int(_isqrt(x << (2 * prec)))
                f_lo = sq - (fl << prec)
                f_hi = f_lo + 1
            s_lo = r_lo + f_lo
            s_hi = r_hi + f_hi
            c_lo = 1 if s_lo >= shift else 0
            c_hi = 1 if s_hi >= shift else 0
            if c_lo != c_hi:  # pragma: no cover - guarded by prec >= 128
                raise RuntimeError(
                    f"Ambiguous Model A carry at step {k + 1}; increase guard_bits"
                )
            r_lo = s_lo - (shift if c_lo else 0)
            r_hi = s_hi - (shift if c_lo else 0)
            carries.append(c_lo)
            remainders.append((r_lo >> (prec - 64)) / (1 << 64))
    else:
        log2b = math.log2(b_i)
        precs = [math.ceil((n - 1 - k) * log2b) + guard for k in range(n)]
        r_lo = 0
        r_hi = 0
        prev_p = precs[0]
        for k, (x, p) in enumerate(zip(seq, precs)):
            if k > 0 and p < prev_p:
                dshift = prev_p - p
                r_lo = r_lo >> dshift
                r_hi = (r_hi + (1 << dshift) - 1) >> dshift
            prev_p = p
            shift = 1 << p
            fl = int(_isqrt(x))
            if fl * fl == x:
                f_lo = f_hi = 0
            else:
                sq = int(_isqrt(x << (2 * p)))
                f_lo = sq - (fl << p)
                f_hi = f_lo + 1
            s_lo = b_i * r_lo + f_lo
            s_hi = b_i * r_hi + f_hi
            c_lo = s_lo >> p
            c_hi = s_hi >> p
            if c_lo != c_hi:  # pragma: no cover - guarded by shrinking precision
                raise RuntimeError(
                    f"Ambiguous Model B carry at step {k + 1}; increase guard_bits"
                )
            r_lo = s_lo - (c_lo << p)
            r_hi = s_hi - (c_lo << p)
            carries.append(c_lo)
            if p >= 64:
                remainders.append((r_lo >> (p - 64)) / (1 << 64))
            else:
                remainders.append(r_lo / shift)

    mean_c = sum(carries) / n
    mean_r = sum(remainders) / n
    ac_c = _autocorr(carries, max_lag_i)
    ac_r = _autocorr(remainders, max_lag_i)
    d_star, d_ks = _discrepancies(remainders)

    return RootChainResult(
        model=model,
        base=b_i,
        length=n,
        carries=tuple(carries),
        remainders=tuple(remainders),
        mean_carry=mean_c,
        mean_remainder=mean_r,
        carry_autocorrelation=ac_c,
        remainder_autocorrelation=ac_r,
        star_discrepancy=d_star,
        ks_discrepancy=d_ks,
    )


def _fibonacci_pair(n: int) -> tuple[int, int]:
    """Fast doubling returning (F_n, F_{n+1}) in O(log n) operations."""
    if n == 0:
        return (0, 1)
    a, b = _fibonacci_pair(n >> 1)
    c = a * ((b << 1) - a)
    d = a * a + b * b
    if n & 1:
        return (d, c + d)
    return (c, d)


@dataclass(frozen=True)
class FibonacciTripleResidual:
    """Certified evaluation of sqrt(F_{n+4}) - sqrt(F_{n+2}) - sqrt(F_n)."""

    n: int
    prec_bits: int
    lower_bound: float
    upper_bound: float
    midpoint: float
    asymptotic_prediction: float
    relative_error: float


def fibonacci_triple_residual(
    n: int, *, prec_bits: int = 256
) -> FibonacciTripleResidual:
    """Evaluate sqrt(F_{n+4}) - sqrt(F_{n+2}) - sqrt(F_n) with certified bounds.

    By Proposition `prop:fib-triple-relation` of Paper 6:
      sqrt(F_{n+4}) - sqrt(F_{n+2}) - sqrt(F_n)
        = (-1)^n * (5^(3/4) / (2 * phi^3)) * phi^(-3n/2) + O(phi^(-7n/2)).
    """
    n_i = _require_int(n, "n", min_value=1)
    p_i = _require_int(prec_bits, "prec_bits", min_value=64)

    fn, fn1 = _fibonacci_pair(n_i)
    fn2 = fn + fn1
    fn3 = fn1 + fn2
    fn4 = fn2 + fn3

    s0 = int(_isqrt(fn << (2 * p_i)))
    s2 = int(_isqrt(fn2 << (2 * p_i)))
    s4 = int(_isqrt(fn4 << (2 * p_i)))
    scale = float(1 << p_i)

    # Exact lower/upper interval bounds using floor(sqrt(x*2^{2p})) <= sqrt(x)*2^p <= floor + 1
    lo = (s4 - (s2 + 1) - (s0 + 1)) / scale
    hi = ((s4 + 1) - s2 - s0) / scale
    mid = 0.5 * (lo + hi)

    phi = (1.0 + math.sqrt(5.0)) / 2.0
    lead_c = (5.0**0.75) / (2.0 * (phi**3))
    pred = ((-1.0) ** n_i) * lead_c * (phi ** (-1.5 * n_i))
    rel_err = abs(mid / pred - 1.0) if pred != 0.0 else 0.0

    return FibonacciTripleResidual(
        n=n_i,
        prec_bits=p_i,
        lower_bound=lo,
        upper_bound=hi,
        midpoint=mid,
        asymptotic_prediction=pred,
        relative_error=rel_err,
    )
