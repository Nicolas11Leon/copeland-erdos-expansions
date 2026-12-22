"""Quadratic-unit expansion unification and interval-certified root remainder chains.

Implements core computational primitives from Paper 6:
  - Exact quadratic-field arithmetic in Q(sqrt(D)) for unifying all five
    classical expansion maps (continued fraction, Engel, Pierce, Luroth,
    greedy Egyptian) on quadratic units t^2 - C*t + 1 = 0 (C >= 3).
  - Exact rational interval bracketing of quadratic irrationals (A + B*sqrt(D))/C.
  - Exact shrinking-precision interval-certified m-th root remainder and carry
    chains (Model A for base=1, Model B for base >= 2) with 0-ambiguity assertion
    on every carry step and optional gmpy2.isqrt / gmpy2.iroot acceleration.
  - Exact high-precision evaluation of the Fibonacci square-root triple residual
    sqrt(F_{n+4}) - sqrt(F_{n+2}) - sqrt(F_n) and its Binet asymptotic leading term.
"""
# Original colloquial lab name by the author: "Leonian" carry-chain, n-th root chain, and multi-map engine (source-only).
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction
import math

from .. import _backend

__all__ = [
    "FibonacciTripleResidual",
    "QuadraticUnitExpansions",
    "RootChainResult",
    "certified_root_chain",
    "fibonacci_triple_residual",
    "lucas_sequence",
    "nth_root_chain",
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


def _isqrt(n: int) -> int:
    """Return ``floor(sqrt(n))`` using ``gmpy2.isqrt`` when active, else ``math.isqrt``."""
    gmpy2_mod = _backend.gmpy2
    if gmpy2_mod is not None:
        return int(gmpy2_mod.isqrt(n))
    return math.isqrt(n)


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


# The Rust kernels of ceexp-core (contract version 14) run _run_quad_map and the carry
# loops of certified_root_chain when the Rust backend is active; every argument is then an
# exact int, checked by the public functions. A kernel refuses an ambiguous carry, and the
# Python loop then raises its own RuntimeError.
#
# With gmpy2 installed, the auto backend keeps the gmpy2 path where gmpy2.isqrt and
# gmpy2.iroot are faster than the kernels (ADR-0005 §4; docs/native/contract.md, measured
# again in 4.2.0 on the integer engine of 4.1.0, #426). A chain forwards while m times the
# mean working precision of the chain is at most a threshold, in bits (the precision is
# constant in Model A and falls linearly in Model B, so the mean is that of the first and
# last steps). The kernels take a root whose order m is a power of two as repeated square
# roots, faster than gmpy2 at every size measured, up to 2**16 bits; any other order by
# Newton's iteration, which GMP outruns above 2**10 bits.
_NATIVE_GMPY2_MAX_SQRT_BITS = 1 << 16
_NATIVE_GMPY2_MAX_ROOT_BITS = 1 << 10


def _model_b_precisions(n: int, b: int, guard: int) -> list[int]:
    """The shrinking working precisions ``P_k >= ceil((n - 1 - k) * log2(b)) + guard``."""
    if b & (b - 1) == 0:
        shift_per_step = b.bit_length() - 1
        return [(n - 1 - k) * shift_per_step + guard for k in range(n)]
    # Exact integer upper bound for ceil((n - 1 - k) * log2(b)) without float.
    b_bits_64 = (b**64).bit_length()
    return [((n - 1 - k) * b_bits_64 + 63) // 64 + guard for k in range(n)]


def _native_chain_allowed(model: str, n: int, b: int, guard: int, m: int) -> bool:
    """Whether a root chain may run on the kernels (see the thresholds above)."""
    if _backend.gmpy2 is None or _backend.current_backend() != "auto":
        return True
    limit = _NATIVE_GMPY2_MAX_SQRT_BITS if m & (m - 1) == 0 else _NATIVE_GMPY2_MAX_ROOT_BITS
    if model == "A":
        first = last = max(128, guard)
    else:
        first, last = _model_b_precisions(n, b, guard)[0], guard
    return m * (first + last) <= 2 * limit


def _run_quad_map(
    mode: str, a: int, b: int, c: int, d: int, steps: int
) -> tuple[int, ...]:
    native = _backend.call_native("quad_unit_map", mode, a, b, c, d, steps)
    if native is not None:
        return tuple(native)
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

    Guarantee: Exact.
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

    Guarantee: Certified (exact rational interval containment).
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


def _iroot(n: int, m: int) -> tuple[int, bool]:
    """Return ``(floor(n**(1/m)), is_exact)`` for integers ``n >= 0`` and ``m >= 1``."""
    if m == 1:
        return n, True
    gmpy2_mod = _backend.gmpy2
    if gmpy2_mod is not None:
        r, exact = gmpy2_mod.iroot(n, m)
        return int(r), bool(exact)
    if m == 2:
        r = math.isqrt(n)
        return r, r * r == n
    if n <= 1:
        return n, True
    # Exact integer Newton iteration starting from strict upper bound 2^ceil(bit_len/m).
    k = (n.bit_length() + m - 1) // m
    u = 1 << k
    m1 = m - 1
    while True:
        nxt = (m1 * u + n // (u**m1)) // m
        if nxt >= u:
            return u, (u**m == n)
        u = nxt


def _root_frac_bounds(x: int, root_order: int, prec: int) -> tuple[int, int]:
    """Return ``(f_lo, f_hi)`` such that ``f_lo / 2^prec <= {x**(1/m)} <= f_hi / 2^prec``."""
    fl, exact = _iroot(x, root_order)
    if exact:
        return 0, 0
    sq, _ = _iroot(x << (root_order * prec), root_order)
    f_lo = sq - (fl << prec)
    return f_lo, f_lo + 1


@dataclass(frozen=True)
class RootChainResult:
    """Result of an interval-certified m-th root remainder and carry chain."""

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
    root_order: int = 2


def certified_root_chain(
    values: Sequence[int],
    base: int = 2,
    *,
    model: str = "B",
    guard_bits: int = 96,
    max_lag: int = 3,
    root_order: int = 2,
) -> RootChainResult:
    """Run an interval-certified m-th root carry chain with exact carry verification.

    Integer carries are certified with 0 ambiguity via exact shrinking-precision
    integer interval arithmetic; ``remainders`` and summary statistics are
    quantized IEEE-754 ``float`` diagnostics derived from the certified interval.

    Parameters
    ----------
    values:
        Non-empty sequence of non-negative integers v_1, ..., v_N.
    base:
        Base multiplier b. Must be 1 for model="A" and >= 2 for model="B".
    model:
        "A" (additive, r_k = {r_{k-1} + {v_k^{1/m}}}) or
        "B" (coupled base-b, r_k = {b*r_{k-1} + {v_k^{1/m}}}).
    guard_bits:
        Extra binary guard precision bits (default 96). Uses shrinking precision
        P_k >= ceil((N - 1 - k) * log2(b)) + guard_bits for Model B and verifies
        c_lo == c_hi on every step (0 ambiguous carries).
    max_lag:
        Number of autocorrelation lags to compute (default 3).
    root_order:
        Root order m >= 2 (default 2 for square roots).

    Guarantee: Certified (0-ambiguity integer carries; remainder diagnostics are float summaries).
    """
    if not values:
        raise ValueError("values must be non-empty")
    seq = [_require_int(v, "value", min_value=0) for v in values]
    guard = _require_int(guard_bits, "guard_bits", min_value=16)
    max_lag_i = _require_int(max_lag, "max_lag", min_value=0)
    b_i = _require_int(base, "base", min_value=1)
    m_i = _require_int(root_order, "root_order", min_value=2)

    if model not in ("A", "B"):
        raise ValueError(f"model must be 'A' or 'B', got {model!r}")
    if model == "A" and b_i != 1:
        raise ValueError(f"model 'A' requires base == 1, got {b_i}")
    if model == "B" and b_i < 2:
        raise ValueError(f"model 'B' requires base >= 2, got {b_i}")

    n = len(seq)
    carries: list[int] = []
    remainders: list[float] = []

    native = None
    if _native_chain_allowed(model, n, b_i, guard, m_i):
        native = _backend.call_native("root_chain", seq, b_i, model, guard, m_i)
    if native is not None:
        carries, remainders = native
    elif model == "A":
        prec = max(128, guard)
        shift = 1 << prec
        r_lo = 0
        r_hi = 0
        for k, x in enumerate(seq):
            f_lo, f_hi = _root_frac_bounds(x, m_i, prec)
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
        precs = _model_b_precisions(n, b_i, guard)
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
            f_lo, f_hi = _root_frac_bounds(x, m_i, p)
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
        root_order=m_i,
    )


def nth_root_chain(
    values: Sequence[int],
    m: int = 3,
    base: int = 2,
    *,
    model: str = "B",
    guard_bits: int = 96,
    max_lag: int = 3,
) -> RootChainResult:
    """Run an interval-certified ``m``-th root carry chain.

    Convenience wrapper around ``certified_root_chain(..., root_order=m)``
    for ``m >= 2`` (default ``m = 3`` for cube roots).

    Guarantee: Certified (0-ambiguity integer carries; remainder diagnostics are float summaries).
    """
    m_i = _require_int(m, "m", min_value=2)
    return certified_root_chain(
        values,
        base=base,
        model=model,
        guard_bits=guard_bits,
        max_lag=max_lag,
        root_order=m_i,
    )


def lucas_sequence(n: int) -> list[int]:
    """Generate the first ``n`` exact Lucas numbers ``[L_0, L_1, ..., L_{n-1}]``.

    Defined by ``L_0 = 2``, ``L_1 = 1``, and ``L_k = L_{k-1} + L_{k-2}`` for ``k >= 2``.

    Guarantee: Exact.
    """
    n_i = _require_int(n, "n", min_value=0)
    if n_i == 0:
        return []
    if n_i == 1:
        return [2]
    seq = [2, 1]
    for _ in range(2, n_i):
        seq.append(seq[-1] + seq[-2])
    return seq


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
    """Certified evaluation of Delta_n = sqrt(F_{n+4}) - sqrt(F_{n+2}) - sqrt(F_n).

    All interval bounds (`lower_bound`, `upper_bound`, `midpoint`) are exact
    arbitrary-precision `fractions.Fraction` values computed from the
    cancellation-free Cassini double-rationalization identity:

        Delta_n = 2*(-1)^n / ((F_{n+1} + sqrt(F_n*F_{n+2}))
                              * (sqrt(F_{n+4}) + sqrt(F_{n+2}) + sqrt(F_n))),

    guaranteeing strict containment `lower_bound <= Delta_n <= upper_bound`
    for every n >= 1 and arbitrary `prec_bits` without floating-point rounding
    loss or overflow.
    """

    n: int
    prec_bits: int
    lower_bound: Fraction
    upper_bound: Fraction
    midpoint: Fraction
    asymptotic_prediction: Decimal
    relative_error: Decimal


def _isqrt_bounds(x: int, prec_bits: int) -> tuple[int, int]:
    """Return (s_lo, s_hi) such that s_lo / 2^p <= sqrt(x) <= s_hi / 2^p."""
    shifted = x << (2 * prec_bits)
    s = int(_isqrt(shifted))
    if s * s == shifted:
        return s, s
    return s, s + 1


def fibonacci_triple_residual(
    n: int, *, prec_bits: int = 256
) -> FibonacciTripleResidual:
    """Evaluate sqrt(F_{n+4}) - sqrt(F_{n+2}) - sqrt(F_n) with certified exact bounds.

    Uses the exact Cassini double-rationalization identity (Paper 6,
    Proposition `prop:fib-triple-relation`) so that:
      - `lower_bound <= Delta_n <= upper_bound` holds strictly as exact `Fraction`
        values for every `n >= 1` and arbitrary `prec_bits` (including >= 1024).
      - Sign is provably `(-1)^n` and `Delta_n != 0` for all finite `n >= 1`.
      - `asymptotic_prediction` and `relative_error` are computed in arbitrary-exponent
        `decimal.Decimal` arithmetic so large `n` (e.g. `n = 2000`) never underflow.

    Guarantee: Certified (exact Fraction interval bounds via Cassini double-rationalization).
    """
    n_i = _require_int(n, "n", min_value=1)
    p_i = _require_int(prec_bits, "prec_bits", min_value=64)

    fn, fn1 = _fibonacci_pair(n_i)
    fn2 = fn + fn1
    fn3 = fn1 + fn2
    fn4 = fn2 + fn3

    # Exact integer bounds for all four positive square roots in the denominator:
    # A = F_{n+1} + sqrt(F_n * F_{n+2}), B = sqrt(F_{n+4}) + sqrt(F_{n+2}) + sqrt(F_n).
    s02_lo, s02_hi = _isqrt_bounds(fn * fn2, p_i)
    s0_lo, s0_hi = _isqrt_bounds(fn, p_i)
    s2_lo, s2_hi = _isqrt_bounds(fn2, p_i)
    s4_lo, s4_hi = _isqrt_bounds(fn4, p_i)

    fn1_shifted = fn1 << p_i
    a_lo = fn1_shifted + s02_lo
    a_hi = fn1_shifted + s02_hi
    b_lo = s4_lo + s2_lo + s0_lo
    b_hi = s4_hi + s2_hi + s0_hi

    # |Delta_n| = 2 / (A * B), with 0 < a_lo*b_lo/2^{2p} <= A*B <= a_hi*b_hi/2^{2p}
    num_2 = 2 << (2 * p_i)
    mag_lo = Fraction(num_2, a_hi * b_hi)
    mag_hi = Fraction(num_2, a_lo * b_lo)

    if n_i % 2 == 0:
        lo = mag_lo
        hi = mag_hi
    else:
        lo = -mag_hi
        hi = -mag_lo
    mid = (lo + hi) / 2

    # Arbitrary-exponent Decimal evaluation for the Binet leading term:
    # (-1)^n * (5^(3/4) / (2 * phi^3)) * phi^(-3n/2)
    dec_prec = max(60, (p_i * 7 + 19) // 20 + 40)
    with localcontext() as ctx:
        ctx.prec = dec_prec
        ctx.Emax = 999_999_999
        ctx.Emin = -999_999_999
        sqrt5 = Decimal(5).sqrt()
        phi = (Decimal(1) + sqrt5) / Decimal(2)
        five_3_4 = sqrt5 * sqrt5.sqrt()
        lead_c = five_3_4 / (Decimal(2) * (phi**3))
        phi_3n_half = (phi ** (3 * n_i)).sqrt()
        sign = Decimal(1) if n_i % 2 == 0 else Decimal(-1)
        pred = sign * lead_c / phi_3n_half
        mid_dec = Decimal(mid.numerator) / Decimal(mid.denominator)
        rel_err = abs(mid_dec / pred - Decimal(1))

    return FibonacciTripleResidual(
        n=n_i,
        prec_bits=p_i,
        lower_bound=lo,
        upper_bound=hi,
        midpoint=mid,
        asymptotic_prediction=pred,
        relative_error=rel_err,
    )
