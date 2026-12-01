"""Classical expansions of a positive real given to finite precision.

Every function takes the real as an exact rational n/d (typically d = 10^N for N known
digits) and returns only terms that the available precision certifies: a term is emitted
only while the digits it consumes stay below the precision budget minus `guard` digits.
Use ``certified_interval`` for a formal interval proof over [0.digits, 0.digits + 10^-N].

Definitions (x > 0):
  Engel:   x = 1/a1 + 1/(a1 a2) + 1/(a1 a2 a3) + ...,  a_k = ceil(1/x_k),  x_{k+1} = a_k x_k - 1
  Pierce:  x = 1/b1 - 1/(b1 b2) + 1/(b1 b2 b3) - ..., b_k = floor(1/x_k), x_{k+1} = 1 - b_k x_k
  Greedy (Fibonacci-Sylvester) Egyptian fraction:
           x = 1/g1 + 1/g2 + ...,  g_k = ceil(1/x_k),  x_{k+1} = x_k - 1/g_k
"""
from __future__ import annotations

import warnings
from math import log10

try:
    import gmpy2  # type: ignore[import-not-found]
except ImportError:  # pragma: no cover - optional dependency
    gmpy2 = None

from .constant import int_from_digits

LOG10_2 = 0.30102999566398120


def _digits(n: int) -> float:
    """Approximate log10(n) for a positive integer of any size."""
    return n.bit_length() * LOG10_2


def _ceil_div_rem(d: int, n: int) -> tuple[int, int]:
    """Exact (a, a*n - d) with a = ceil(d / n), avoiding O(N^2) Python division."""
    bl_n = n.bit_length()
    q_bits = max(0, d.bit_length() - bl_n)
    shift = bl_n - (q_bits + 64)
    if shift > 256 and type(d) is int:
        a = (d >> shift) // (n >> shift)
        prod = n * a
        if prod < d:
            while prod < d:
                a += 1
                prod += n
        else:
            while prod - n >= d:
                a -= 1
                prod -= n
        return a, prod - d
    q, r = divmod(d, n)
    if r == 0:
        return q, 0
    return q + 1, n - r


def _floor_div_rem(d: int, n: int) -> tuple[int, int]:
    """Exact (b, d - b*n) with b = floor(d / n), avoiding O(N^2) Python division."""
    bl_n = n.bit_length()
    q_bits = max(0, d.bit_length() - bl_n)
    shift = bl_n - (q_bits + 64)
    if shift > 256 and type(d) is int:
        b = (d >> shift) // (n >> shift)
        prod = n * b
        if prod > d:
            while prod > d:
                b -= 1
                prod -= n
        else:
            while prod + n <= d:
                b += 1
                prod += n
        return b, d - prod
    return divmod(d, n)


def engel(n: int, d: int, max_terms: int = 10**6, guard: int = 40) -> list[int]:
    budget = _digits(d) - guard
    out, used = [], 0.0
    for _ in range(max_terms):
        if n <= 0:
            break
        a, n_next = _ceil_div_rem(d, n)
        used += _digits(a) if a > 1 else 0.0
        if used > budget:
            break
        out.append(a)
        n = n_next
    return out


def pierce(n: int, d: int, max_terms: int = 10**6, guard: int = 40) -> list[int]:
    if not 0 < n < d:
        raise ValueError("Pierce expansion needs 0 < x < 1")
    budget = _digits(d) - guard
    out, used = [], 0.0
    for _ in range(max_terms):
        if n <= 0:
            break
        b, n_next = _floor_div_rem(d, n)
        used += _digits(b) if b > 1 else LOG10_2
        if used > budget:
            break
        out.append(b)
        n = n_next
    return out


def greedy_egyptian(n: int, d: int, max_terms: int = 64, guard: int = 40) -> list[int]:
    budget = _digits(d) - guard
    out = []
    for _ in range(max_terms):
        if n <= 0:
            break
        g = -(-d // n)
        if 2 * _digits(g) > budget:  # the remainder after 1/g is about 1/g^2
            break
        out.append(g)
        n, d = n * g - d, d * g
    return out


def common_prefix(a: list[int], b: list[int]) -> list[int]:
    k = 0
    while k < min(len(a), len(b)) and a[k] == b[k]:
        k += 1
    return a[:k]


def certified_interval(expansion, digits: str, **kw) -> list[int]:
    """Terms rigorously valid for every x in [L, U], L = 0.digits, U = L + 10^-N.

    For the Engel, Pierce, greedy, Luroth, and continued-fraction maps the set of x
    sharing their first k terms is an interval, and each map is continuous and monotone
    on it, so if L and U share their first k terms, every x in [L, U] does. Uses
    ``gmpy2.mpz`` automatically when installed, falling back to Python ``int``.
    """
    n_int = int_from_digits(digits)
    if gmpy2 is not None:
        n = gmpy2.mpz(n_int)
        d = gmpy2.mpz(10) ** len(digits)
        return [int(t) for t in common_prefix(expansion(n, d, **kw), expansion(n + 1, d, **kw))]
    d = 10 ** len(digits)
    return common_prefix(expansion(n_int, d, **kw), expansion(n_int + 1, d, **kw))


def certified(expansion, digits: str, *, ratio: int = 2, **kw) -> list[int]:
    """Deprecated heuristic check: terms that agree when precision is cut by `ratio`.

    Use ``certified_interval`` for a formal mathematical proof of every returned term.
    """
    warnings.warn(
        "certified() is a precision-halving heuristic; use certified_interval() for a "
        "formal interval proof.",
        DeprecationWarning,
        stacklevel=2,
    )
    hi = expansion(int_from_digits(digits), 10 ** len(digits), **kw)
    cut = len(digits) // ratio
    lo = expansion(int_from_digits(digits[:cut]), 10**cut, **kw)
    return common_prefix(lo, hi)


def luroth(n: int, d: int, max_terms: int = 10**6, guard: int = 40) -> list[int]:
    """Luroth expansion: a_k = ceil(1/x_k), x_{k+1} = (a_k - 1)(a_k x_k - 1)."""
    budget = _digits(d) - guard
    out, used = [], 0.0
    for _ in range(max_terms):
        if n <= 0:
            break
        a, rem = _ceil_div_rem(d, n)
        used += _digits(a) + (_digits(a - 1) if a > 2 else 0.0)
        if used > budget:
            break
        out.append(a)
        n = (a - 1) * rem
    return out


def continued_fraction(n: int, d: int, max_terms: int = 10**6, guard: int = 40) -> list[int]:
    """Regular continued fraction [a_0; a_1, ...] via Euclidean division."""
    budget = _digits(d) - guard
    out, used = [], 0.0
    for _ in range(max_terms):
        if d <= 0:
            break
        q, r = divmod(n, d)
        used += (2.0 * _digits(q)) if q > 0 else 0.0
        if used > budget:
            break
        out.append(q)
        if r == 0:
            break
        n, d = d, r
    return out


__all__ = [
    "engel",
    "pierce",
    "greedy_egyptian",
    "luroth",
    "continued_fraction",
    "certified",
    "certified_interval",
    "common_prefix",
]
