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

import functools
import warnings
from collections.abc import Callable
from typing import Any

try:
    import gmpy2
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


def _validate_max_terms(max_terms: int | None) -> int | None:
    if max_terms is not None and max_terms < 0:
        raise ValueError("max_terms must be non-negative or None")
    return max_terms


def engel(n: int, d: int, max_terms: int | None = None, guard: int = 40) -> list[int]:
    max_terms = _validate_max_terms(max_terms)
    budget = _digits(d) - guard
    out: list[int] = []
    used = 0.0
    while max_terms is None or len(out) < max_terms:
        if n <= 0:
            break
        a, n_next = _ceil_div_rem(d, n)
        used += _digits(a) if a > 1 else 0.0
        if used > budget:
            break
        out.append(a)
        n = n_next
    return out


def pierce(n: int, d: int, max_terms: int | None = None, guard: int = 40) -> list[int]:
    max_terms = _validate_max_terms(max_terms)
    if not 0 < n < d:
        raise ValueError("Pierce expansion needs 0 < x < 1")
    budget = _digits(d) - guard
    out: list[int] = []
    used = 0.0
    while max_terms is None or len(out) < max_terms:
        if n <= 0:
            break
        b, n_next = _floor_div_rem(d, n)
        used += _digits(b) if b > 1 else LOG10_2
        if used > budget:
            break
        out.append(b)
        n = n_next
    return out


def greedy_egyptian(n: int, d: int, max_terms: int | None = 64, guard: int = 40) -> list[int]:
    max_terms = _validate_max_terms(max_terms)
    budget = _digits(d) - guard
    out: list[int] = []
    while max_terms is None or len(out) < max_terms:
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


def _certified_single_pass_reference(
    mode: str, digits: str, max_terms: int | None = None
) -> list[int]:
    """Reference single-pass outward-rounded interval certification with bit-pruning.

    Kept as ground-truth oracle for differential testing against the recursive
    divide-and-conquer affine block engine ``_certified_block_recursive``.
    """
    max_terms = _validate_max_terms(max_terms)
    n_len = len(digits)
    if n_len == 0:
        return []
    lo_int = int_from_digits(digits)
    if lo_int <= 0:
        return []
    if gmpy2 is not None:
        lo: int = gmpy2.mpz(lo_int)
        hi: int = lo + 1
        d: int = gmpy2.mpz(10) ** n_len
    else:
        lo = lo_int
        hi = lo_int + 1
        d = 10**n_len
    if mode == "pierce" and hi >= d:
        return []

    out: list[int] = []
    while max_terms is None or len(out) < max_terms:
        if lo <= 0 or hi <= lo:
            break
        if mode == "engel":
            a, lo_next = _ceil_div_rem(d, lo)
            hi_next = lo_next + a * (hi - lo)
            if hi_next >= hi:
                break
            out.append(int(a))
            lo, hi = lo_next, hi_next
        elif mode == "luroth":
            a, lo_next = _ceil_div_rem(d, lo)
            hi_next = lo_next + a * (hi - lo)
            if hi_next >= hi:
                break
            out.append(int(a))
            scale = a - 1
            lo, hi = scale * lo_next, scale * hi_next
        else:
            b, hi_next = _floor_div_rem(d, lo)
            lo_next = hi_next - b * (hi - lo)
            if lo_next < 0:
                break
            out.append(int(b))
            lo, hi = lo_next, hi_next
        w = (hi - lo).bit_length()
        d_bits = d.bit_length()
        if w > 128 and d_bits > 256:
            s = min(w - 96, d_bits - 128)
            # Outward rounding preserves exact containment:
            # ((lo >> s) - 1) / (d >> s) <= lo / d <= hi / d <= ceil(hi / 2^s) / (d >> s).
            lo = (lo >> s) - 1
            hi = -(-hi >> s)
            d >>= s
    return out


def _interval_step(mode: str, lo: int, hi: int, d: int) -> tuple[int, int, int] | None:
    """Single outward-certified interval step; returns (term, lo_next, hi_next) or None."""
    if mode == "pierce":
        b, hi_next = _floor_div_rem(d, lo)
        lo_next = hi_next - b * (hi - lo)
        if lo_next < 0:
            return None
        return int(b), lo_next, hi_next
    a, lo_next = _ceil_div_rem(d, lo)
    hi_next = lo_next + a * (hi - lo)
    if hi_next >= hi:
        return None
    if mode == "engel":
        return int(a), lo_next, hi_next
    scale = a - 1  # luroth
    return int(a), scale * lo_next, scale * hi_next


def _interval_iterate(
    mode: str, lo: int, hi: int, d: int, out: list[int], max_terms: int | None
) -> None:
    """Base-case iterative single-pass loop with outward bit-pruning."""
    while lo > 0 and hi > lo and (max_terms is None or len(out) < max_terms):
        step = _interval_step(mode, lo, hi, d)
        if step is None:
            break
        term, lo, hi = step
        out.append(term)
        w = (hi - lo).bit_length()
        d_bits = d.bit_length()
        if w > 128 and d_bits > 256:
            s = min(w - 96, d_bits - 128)
            lo = (lo >> s) - 1
            hi = -(-hi >> s)
            d >>= s


def _compose_affine(mode: str, terms: list[int]) -> tuple[int, int]:
    """Exact balanced-tree composition of affine maps x -> (alpha * x + beta * d) / d."""
    use_mpz = gmpy2 is not None

    def leaf(t: int) -> tuple[int, int]:
        tv: int = gmpy2.mpz(t) if use_mpz else t
        if mode == "engel":
            return tv, -1
        if mode == "pierce":
            return -tv, 1
        s = tv - 1
        return tv * s, -s

    def tree(i: int, j: int) -> tuple[int, int]:
        if j - i == 1:
            return leaf(terms[i])
        mid = (i + j) // 2
        f0, f1 = tree(i, mid)
        g0, g1 = tree(mid, j)
        return g0 * f0, g0 * f1 + g1

    return tree(0, len(terms))


def _certify_rec(
    mode: str,
    lo: int,
    hi: int,
    d: int,
    max_terms: int | None,
    base_bits: int,
) -> list[int]:
    """Recursive divide-and-conquer affine block certification (half-GCD style).

    Certifies terms on the top half of bits using an outward-widened interval
    [(lo >> s) - 1, ceil(hi / 2^s)] / (d >> s) that strictly contains [lo, hi] / d,
    then composes the certified block into a single exact integer affine map
    x -> (alpha * x + beta * d) / d and applies it once to the exact endpoints.
    """
    out: list[int] = []
    while lo > 0 and hi > lo and (max_terms is None or len(out) < max_terms):
        bits = d.bit_length()
        if bits <= base_bits:
            _interval_iterate(mode, lo, hi, d, out, max_terms)
            break
        s = bits // 2
        lo_w = (lo >> s) - 1
        hi_w = -(-hi >> s)
        d_w = d >> s
        rem = None if max_terms is None else max_terms - len(out)
        if lo_w <= 0 or hi_w <= lo_w or (mode == "pierce" and hi_w >= d_w):
            blk: list[int] = []
        else:
            blk = _certify_rec(mode, lo_w, hi_w, d_w, rem, base_bits)
        if not blk:
            _interval_iterate(mode, lo, hi, d, out, max_terms)
            break
        alpha, beta = _compose_affine(mode, blk)
        a_lo = alpha * lo + beta * d
        a_hi = alpha * hi + beta * d
        if alpha < 0:
            a_lo, a_hi = a_hi, a_lo
        lo, hi = a_lo, a_hi
        out.extend(blk)
        w = (hi - lo).bit_length()
        d_bits = d.bit_length()
        if w > 128 and d_bits > 256:
            s2 = min(w - 96, d_bits - 128)
            lo = (lo >> s2) - 1
            hi = -(-hi >> s2)
            d >>= s2
    return out


def _certified_block_recursive(
    mode: str, digits: str, max_terms: int | None = None, base_bits: int = 4096
) -> list[int]:
    """Outward-rounded interval certification via recursive affine block composition."""
    max_terms = _validate_max_terms(max_terms)
    n_len = len(digits)
    if n_len == 0 or max_terms == 0:
        return []
    lo_int = int_from_digits(digits)
    if lo_int <= 0:
        return []
    if gmpy2 is not None:
        lo: int = gmpy2.mpz(lo_int)
        hi: int = lo + 1
        d: int = gmpy2.mpz(10) ** n_len
    else:
        lo = lo_int
        hi = lo_int + 1
        d = 10**n_len
    if mode == "pierce" and hi >= d:
        return []
    return _certify_rec(mode, lo, hi, d, max_terms, base_bits)


def _resolve_fast_mode(
    expansion: Callable[..., list[int]], kw: dict[str, Any]
) -> tuple[str | None, int | None]:
    """Return (mode, max_terms) if `expansion` is eligible for recursive block certification.

    Only exact identity with ``engel`` / ``pierce`` / ``luroth`` (or a ``functools.partial``
    binding keyword arguments only, with no positional args and default ``guard=40``) is
    accepted. Arbitrary wrappers (including ``functools.wraps`` decorators) are never
    unwrapped because they may alter the underlying mathematical function.
    """
    target: Callable[..., list[int]] = expansion
    merged_kw = dict(kw)
    if isinstance(target, functools.partial):
        if target.args:
            return None, None
        if target.keywords:
            merged_kw = {**target.keywords, **merged_kw}
        target = target.func

    if any(k not in ("max_terms", "guard") for k in merged_kw):
        return None, None
    if merged_kw.get("guard", 40) != 40:
        return None, None
    raw_max = merged_kw.get("max_terms", None)
    max_terms = None if raw_max is None else int(raw_max)
    if target is engel:
        return "engel", max_terms
    if target is pierce:
        return "pierce", max_terms
    if target is luroth:
        return "luroth", max_terms
    return None, None


def certified_interval(
    expansion: Callable[..., list[int]], digits: str, **kw: Any
) -> list[int]:
    """Terms rigorously valid for every x in [L, U], L = 0.digits, U = L + 10^-N.

    For the Engel, Pierce, greedy, Luroth, and continued-fraction maps the set of x
    sharing their first k terms is an interval, and each map is continuous and monotone
    on it, so if L and U share their first k terms, every x in [L, U] does. Uses
    recursive divide-and-conquer affine block certification with outward bit-pruning
    for Engel, Pierce, and Luroth (and keyword-only ``functools.partial`` bindings
    with default ``guard=40``), and ``gmpy2.mpz`` automatically when installed.
    """
    mode, max_terms = _resolve_fast_mode(expansion, kw)
    if mode is not None:
        return _certified_block_recursive(mode, digits, max_terms=max_terms)
    n_int = int_from_digits(digits)
    if gmpy2 is not None:
        n = gmpy2.mpz(n_int)
        d = gmpy2.mpz(10) ** len(digits)
        return [int(t) for t in common_prefix(expansion(n, d, **kw), expansion(n + 1, d, **kw))]
    d = 10 ** len(digits)
    return common_prefix(expansion(n_int, d, **kw), expansion(n_int + 1, d, **kw))


def certified(
    expansion: Callable[..., list[int]], digits: str, *, ratio: int = 2, **kw: Any
) -> list[int]:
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


def luroth(n: int, d: int, max_terms: int | None = None, guard: int = 40) -> list[int]:
    """Luroth expansion: a_k = ceil(1/x_k), x_{k+1} = (a_k - 1)(a_k x_k - 1)."""
    max_terms = _validate_max_terms(max_terms)
    budget = _digits(d) - guard
    out: list[int] = []
    used = 0.0
    while max_terms is None or len(out) < max_terms:
        if n <= 0:
            break
        a, rem = _ceil_div_rem(d, n)
        used += _digits(a) + (_digits(a - 1) if a > 2 else 0.0)
        if used > budget:
            break
        out.append(a)
        n = (a - 1) * rem
    return out


def continued_fraction(n: int, d: int, max_terms: int | None = None, guard: int = 40) -> list[int]:
    """Regular continued fraction [a_0; a_1, ...] via Euclidean division."""
    max_terms = _validate_max_terms(max_terms)
    budget = _digits(d) - guard
    out: list[int] = []
    used = 0.0
    while max_terms is None or len(out) < max_terms:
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
