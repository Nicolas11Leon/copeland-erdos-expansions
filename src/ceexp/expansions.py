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
from collections.abc import Callable, Sequence
from fractions import Fraction
from typing import Any

from . import _backend
from ._backend import gmpy2 as gmpy2

from .constant import _int_from_checked_base_digits, _plain_digits_below, int_from_digits

LOG10_2 = 0.30102999566398120


def _digits(n: int) -> float:
    """Approximate log10(n) for a positive integer of any size."""
    return n.bit_length() * LOG10_2


def _ceil_div_rem(d: int, n: int) -> tuple[int, int]:
    """Exact (a, a*n - d) with a = ceil(d / n), avoiding O(N^2) Python division."""
    if type(d) is int:
        bl_n = n.bit_length()
        q_bits = max(0, d.bit_length() - bl_n)
        shift = bl_n - (q_bits + 64)
        if shift > 256:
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
    if type(d) is int:
        bl_n = n.bit_length()
        q_bits = max(0, d.bit_length() - bl_n)
        shift = bl_n - (q_bits + 64)
        if shift > 256:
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
    if max_terms is None:
        return None
    if isinstance(max_terms, bool) or not isinstance(max_terms, int):
        raise TypeError(f"max_terms must be int or None, got {type(max_terms).__name__}")
    if max_terms < 0:
        raise ValueError("max_terms must be non-negative or None")
    return max_terms


def _validate_base_digits(base_digits: Sequence[int], base: int) -> tuple[int, ...]:
    """``base_digits`` as a tuple, after checking that every entry is an int in ``[0, base)``.

    A tuple or a list of plain ints passes with the loops in C of ``_plain_digits_below``
    (a tuple is returned as it is); any other sequence, or one with a bad entry, is read
    once, in order, and the first bad entry raises.
    """
    if isinstance(base, bool) or not isinstance(base, int) or base < 2:
        raise ValueError(f"base must be >= 2, got {base}")
    if _plain_digits_below(base_digits, base):
        return tuple(base_digits)
    out: list[int] = []
    for d in base_digits:
        if isinstance(d, bool) or not isinstance(d, int):
            raise TypeError(f"base_digits must contain integers, got {type(d).__name__}")
        if not (0 <= d < base):
            raise ValueError(f"digit {d!r} out of range for base {base}")
        out.append(d)
    return tuple(out)


def engel(n: int, d: int, max_terms: int | None = None, guard: int = 40) -> list[int]:
    """Engel expansion of n/d with precision-budget guard truncation.

    Guarantee: Heuristic (exact step arithmetic with guard-digit truncation; use
    ``certified_interval`` for a formal interval proof).
    """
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
    """Pierce expansion of n/d in (0, 1) with precision-budget guard truncation.

    Guarantee: Heuristic (exact step arithmetic with guard-digit truncation; use
    ``certified_interval`` for a formal interval proof).
    """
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
    """Greedy (Fibonacci-Sylvester) Egyptian fraction expansion of n/d.

    Guarantee: Heuristic (exact step arithmetic with guard-digit truncation; use
    ``certified_interval`` for a formal interval proof).
    """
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


def _luroth_unit_endpoint_count(lo: int, d: int) -> int:
    """Exact number of common leading 2s for Luroth on [lo/d, 1] with 0 < lo < d.

    On I_2 = [1/2, 1], T_2(x) = 2x - 1 preserves the upper endpoint 1 and doubles
    the distance 1 - lo/d at each step; the k-th step stays inside [1/2, 1] iff
    2^k * (d - lo) <= d, after which the interval straddles 1/2 and terminates.
    """
    delta = d - lo
    k = d.bit_length() - delta.bit_length()
    if (delta << k) > d:
        k -= 1
    return k


def _digits_to_mpz_or_int(digits: str) -> int:
    """Parse validated ASCII decimal digits directly via gmpy2.mpz when GMP is installed."""
    if _backend.gmpy2 is not None:
        val: int = _backend.gmpy2.mpz(digits, 10) if digits else _backend.gmpy2.mpz(0)
        return val
    return int_from_digits(digits)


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
    lo = _digits_to_mpz_or_int(digits)
    if lo <= 0:
        return []
    hi = lo + 1
    d: int = _backend.gmpy2.mpz(10) ** n_len if _backend.gmpy2 is not None else 10**n_len
    if mode == "pierce" and hi >= d:
        return []

    out: list[int] = []
    while max_terms is None or len(out) < max_terms:
        if lo <= 0 or hi <= lo:
            break
        if mode == "luroth" and hi == d:
            k = _luroth_unit_endpoint_count(lo, d)
            if max_terms is not None:
                k = min(k, max_terms - len(out))
            if k > 0:
                out.extend([2] * k)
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
            # I_2 = [1/2, 1] is closed at x = 1 (a = 2, hi_next == hi == d); I_a (a >= 3) is half-open.
            if hi_next > hi or (hi_next == hi and a != 2):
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
            # Outward rounding preserves exact containment; clamp hi <= d when hi/d <= 1.
            was_le_one = hi <= d
            lo = (lo >> s) - 1
            hi = -(-hi >> s)
            d >>= s
            if was_le_one and hi > d:
                hi = d
    return out


def _interval_step(mode: str, lo: int, hi: int, d: int) -> tuple[int, int, int] | None:
    """Single outward-certified Engel or Pierce interval step; (term, lo_next, hi_next) or None."""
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
    return int(a), lo_next, hi_next


def _interval_iterate(
    mode: str, lo: int, hi: int, d: int, out: list[int], max_terms: int | None, *, prune: bool
) -> None:
    """Iterate exact Engel or Pierce steps, with optional outward pruning for speculative blocks."""
    append = out.append
    d_bits = d.bit_length() if prune else 0
    while lo > 0 and hi > lo and (max_terms is None or len(out) < max_terms):
        step = _interval_step(mode, lo, hi, d)
        if step is None:
            break
        term, lo, hi = step
        append(term)
        if prune and d_bits > 256:
            w = (hi - lo).bit_length()
            if w > 128:
                s = w - 96
                max_s = d_bits - 128
                if s > max_s:
                    s = max_s
                was_le_one = hi <= d
                lo = (lo >> s) - 1
                hi = -(-hi >> s)
                d >>= s
                d_bits -= s
                if was_le_one and hi > d:
                    hi = d


def _compose_affine(mode: str, terms: list[int]) -> tuple[int, int]:
    """Exact balanced-tree composition of Engel/Pierce maps x -> (alpha * x + beta * d) / d."""
    use_mpz = _backend.gmpy2 is not None

    def leaf(t: int) -> tuple[int, int]:
        tv: int = _backend.gmpy2.mpz(t) if use_mpz else t
        if mode == "engel":
            return tv, -1
        return -tv, 1

    def tree(i: int, j: int) -> tuple[int, int]:
        if j - i == 1:
            return leaf(terms[i])
        mid = (i + j) // 2
        f0, f1 = tree(i, mid)
        g0, g1 = tree(mid, j)
        return g0 * f0, g0 * f1 + g1

    return tree(0, len(terms))


def _merge_affine(
    acc: tuple[int, int] | None, nxt: tuple[int, int]
) -> tuple[int, int]:
    if acc is None:
        return nxt
    f0, f1 = acc
    g0, g1 = nxt
    return g0 * f0, g0 * f1 + g1


def _certify_rec_map(
    mode: str,
    lo: int,
    hi: int,
    d: int,
    max_terms: int | None,
    base_bits: int,
    need_map: bool,
) -> tuple[list[int], tuple[int, int] | None]:
    """Recursive divide-and-conquer Engel/Pierce block certification returning composed maps upward.

    Lüroth uses ``_certify_luroth`` instead.
    """
    out: list[int] = []
    acc_map: tuple[int, int] | None = None
    while lo > 0 and hi > lo and (max_terms is None or len(out) < max_terms):
        bits = d.bit_length()
        if bits <= base_bits:
            prev = len(out)
            _interval_iterate(mode, lo, hi, d, out, max_terms, prune=True)
            if need_map and len(out) > prev:
                acc_map = _merge_affine(acc_map, _compose_affine(mode, out[prev:]))
            break
        s = bits // 2
        was_le_one = hi <= d
        lo_w = (lo >> s) - 1
        hi_w = -(-hi >> s)
        d_w = d >> s
        if was_le_one and hi_w > d_w:
            hi_w = d_w
        rem = None if max_terms is None else max_terms - len(out)
        if lo_w <= 0 or hi_w <= lo_w or (mode == "pierce" and hi_w >= d_w):
            blk: list[int] = []
            blk_map: tuple[int, int] | None = None
        else:
            blk, blk_map = _certify_rec_map(mode, lo_w, hi_w, d_w, rem, base_bits, True)
        if not blk or blk_map is None:
            prev = len(out)
            _interval_iterate(mode, lo, hi, d, out, max_terms, prune=True)
            if need_map and len(out) > prev:
                acc_map = _merge_affine(acc_map, _compose_affine(mode, out[prev:]))
            break
        alpha, beta = blk_map
        a_lo = alpha * lo + beta * d
        a_hi = a_lo + alpha * (hi - lo)
        if alpha < 0:
            a_lo, a_hi = a_hi, a_lo
        lo, hi = a_lo, a_hi
        out.extend(blk)
        if need_map:
            acc_map = _merge_affine(acc_map, blk_map)
        w = (hi - lo).bit_length()
        d_bits = d.bit_length()
        if w > 128 and d_bits > 256:
            s2 = min(w - 96, d_bits - 128)
            was_le_one2 = hi <= d
            lo = (lo >> s2) - 1
            hi = -(-hi >> s2)
            d >>= s2
            if was_le_one2 and hi > d:
                hi = d
    return out, acc_map


# Word size of the Lehmer-style Lüroth batches; every batch certifies roughly a third of
# this many terms on small Python integers before touching the full-width endpoints.
_LUROTH_WORD_BITS = 240


def _luroth_word_batch(
    lw: int, hw: int, dw: int, append: Callable[[int], None]
) -> tuple[int, int]:
    """Append the Lüroth digits shared by all of [lw/dw, hw/dw] (0 < lw < hw < dw).

    Returns the transformed word endpoints. The word arithmetic is exact and affine with a
    fixed ``dw``, so the caller recovers the batch map from the endpoints alone.
    """
    divmod_ = divmod
    while True:
        dl = lw + lw
        if dl >= dw:
            # Digit 2 on [1/2, 1): x -> 2x - 1 (hw < dw holds throughout the batch).
            lw = dl - dw
            hw += hw - dw
            append(2)
            if not lw:
                return lw, hw
            continue
        q, r = divmod_(dw, lw)
        # Digit a = ceil(dw/lw) >= 3; hw shares it iff (a - 1) * hw < dw, since the
        # cylinder [1/a, 1/(a - 1)) is open on the right. Then x -> (a - 1)(a x - 1).
        if r:
            t = q * hw
            if t >= dw:
                return lw, hw
            lw = q * (lw - r)
            hw = q * (t + hw - dw)
            append(q + 1)
        else:
            sc = q - 1
            t = sc * hw
            if t >= dw:
                return lw, hw
            append(q)
            return 0, sc * (t + hw - dw)


def _luroth_compose(terms: Sequence[int]) -> tuple[int, int]:
    """Affine map x -> alpha * x + beta of the Lüroth steps for ``terms``, in order."""
    alpha = 1
    beta = 0
    for t in terms:
        sc = t - 1
        m = t * sc
        alpha *= m
        beta = m * beta - sc
    return alpha, beta


def _luroth_lehmer(
    lo: int,
    hi: int,
    d: int,
    out: list[int],
    max_terms: int | None,
    max_batches: int | None = None,
) -> tuple[int, int] | None:
    """Speculative Lüroth block on [lo/d, hi/d] using Lehmer-style word batches.

    Each batch rounds the current interval outward to a word-size enclosure, certifies
    terms on it with small integers, and applies the batch's affine map exactly to the full
    endpoints before outward pruning, so every appended term holds for the whole input
    interval. When a batch certifies nothing, one exact step is taken on the current
    endpoints; in particular an empty result means the input interval itself leaves a
    Lüroth cylinder at its first step. ``max_terms`` caps ``len(out)``. Returns the composed
    map ``x -> alpha * x + beta`` of the appended terms, or ``None`` when nothing was
    appended.
    """
    append = out.append
    word_bits = _LUROTH_WORD_BITS
    # Accumulate in the backend's integer type so callers multiply composed maps with GMP.
    acc_a: int = _backend.gmpy2.mpz(1) if _backend.gmpy2 is not None else 1
    acc_b: int = acc_a - 1
    got = False
    d_bits = d.bit_length()
    batches = 0
    while lo > 0 and hi > lo:
        n0 = len(out)
        room = -1 if max_terms is None else max_terms - n0
        if room == 0 or (max_batches is not None and batches >= max_batches):
            break
        batches += 1
        if hi == d:
            # [lo/d, 1]: x = 1 keeps digit 2 forever, so only the common run of 2s is certified.
            k = _luroth_unit_endpoint_count(lo, d)
            if 0 <= room < k:
                k = room
            if k > 0:
                out.extend([2] * k)
                p2 = 1 << k
                acc_a, acc_b = p2 * acc_a, p2 * acc_b + 1 - p2
                got = True
            break
        s = d_bits - word_bits
        if s > 0:
            lw = int(lo >> s) - 1
            hw = int(-(-hi >> s))
            dw = int(d >> s)
            if hw > dw and hi <= d:
                hw = dw
        else:
            lw, hw, dw = int(lo), int(hi), int(d)
        alpha = 0
        beta = 0
        if lw > 0:
            if hw == dw:
                k = _luroth_unit_endpoint_count(lw, dw)
                if 0 <= room < k:
                    k = room
                if k > 0:
                    out.extend([2] * k)
                    alpha = 1 << k
                    beta = 1 - alpha
            else:
                lw_end, hw_end = _luroth_word_batch(lw, hw, dw, append)
                k = len(out) - n0
                if k:
                    if 0 <= room < k:
                        del out[n0 + room :]
                        alpha, beta = _luroth_compose(out[n0:])
                    else:
                        # Exact: lw_end = alpha*lw + beta*dw and hw_end = alpha*hw + beta*dw.
                        alpha = (hw_end - lw_end) // (hw - lw)
                        beta = (lw_end - alpha * lw) // dw
        if alpha:
            lo_next = alpha * lo + beta * d
            hi = lo_next + alpha * (hi - lo)
            lo = lo_next
        else:
            # The word enclosure is too coarse here: take one exact step instead.
            dl = lo << 1
            if dl >= d:
                lo = dl - d
                hi = (hi << 1) - d
                alpha = 2
                beta = -1
                append(2)
            else:
                q, r = divmod(d, lo)
                a = q + 1 if r else q
                sc = a - 1
                t = sc * hi
                if t >= d:
                    break
                lo = sc * (a * lo - d)
                hi = sc * (t + hi - d)
                alpha = a * sc
                beta = -sc
                append(int(a))
        acc_a, acc_b = alpha * acc_a, alpha * acc_b + beta
        got = True
        if d_bits > 256:
            w = (hi - lo).bit_length()
            if w > 128:
                s2 = w - 96
                if s2 > d_bits - 128:
                    s2 = d_bits - 128
                was_le_one = hi <= d
                lo = (lo >> s2) - 1
                hi = -(-hi >> s2)
                d >>= s2
                d_bits -= s2
                if was_le_one and hi > d:
                    hi = d
    return (acc_a, acc_b) if got else None


def _luroth_rec_map(
    lo: int, hi: int, d: int, max_terms: int | None, base_bits: int
) -> tuple[list[int], tuple[int, int] | None]:
    """Speculative recursive Lüroth block on [lo/d, hi/d] with its composed affine map.

    Half-precision sub-blocks are certified recursively on outward-rounded copies and
    applied exactly, with outward pruning in between; word batches (``_luroth_lehmer``)
    handle intervals of at most ``base_bits`` bits. Every returned term holds for the whole
    input interval, but the block may stop before the maximal prefix.
    """
    out: list[int] = []
    acc: tuple[int, int] | None = None
    while lo > 0 and hi > lo and (max_terms is None or len(out) < max_terms):
        rem = None if max_terms is None else max_terms - len(out)
        bits = d.bit_length()
        blk: list[int] = []
        blk_map: tuple[int, int] | None = None
        if bits > base_bits and hi != d:
            s = bits // 2
            was_le_one = hi <= d
            lo_w = (lo >> s) - 1
            hi_w = -(-hi >> s)
            d_w = d >> s
            if was_le_one and hi_w > d_w:
                hi_w = d_w
            if lo_w > 0 and hi_w > lo_w:
                blk, blk_map = _luroth_rec_map(lo_w, hi_w, d_w, rem, base_bits)
        if blk_map is None:
            blk_map = _luroth_lehmer(lo, hi, d, blk, rem, None if bits <= base_bits else 1)
            if blk_map is None:
                break
            if bits <= base_bits:
                out.extend(blk)
                acc = blk_map if acc is None else _merge_affine(acc, blk_map)
                break
        alpha, beta = blk_map
        lo_next = alpha * lo + beta * d
        hi = lo_next + alpha * (hi - lo)
        lo = lo_next
        out.extend(blk)
        acc = blk_map if acc is None else _merge_affine(acc, blk_map)
        w = (hi - lo).bit_length()
        d_bits = d.bit_length()
        if w > 128 and d_bits > 256:
            s2 = min(w - 96, d_bits - 128)
            was_le_one2 = hi <= d
            lo = (lo >> s2) - 1
            hi = -(-hi >> s2)
            d >>= s2
            if was_le_one2 and hi > d:
                hi = d
    return out, acc


def _certify_luroth(
    lo: int, hi: int, d: int, max_terms: int | None, base_bits: int
) -> list[int]:
    """Maximal certified Lüroth prefix of [lo/d, hi/d] (0 < lo, hi <= d).

    Speculative blocks are applied to the exact endpoints, which are never rounded, so the
    loop ends only when an exact step leaves a cylinder (or ``max_terms`` is reached): the
    result is the longest prefix shared by every point of the interval.
    """
    out: list[int] = []
    while lo > 0 and hi > lo and (max_terms is None or len(out) < max_terms):
        rem = None if max_terms is None else max_terms - len(out)
        bits = d.bit_length()
        blk: list[int] = []
        blk_map: tuple[int, int] | None = None
        if bits > base_bits and hi != d:
            # Half precision on the first pass; afterwards keep only the bits the width allows.
            s = max(bits // 2, (hi - lo).bit_length() - 96)
            was_le_one = hi <= d
            lo_w = (lo >> s) - 1
            hi_w = -(-hi >> s)
            d_w = d >> s
            if was_le_one and hi_w > d_w:
                hi_w = d_w
            if lo_w > 0 and hi_w > lo_w:
                blk, blk_map = _luroth_rec_map(lo_w, hi_w, d_w, rem, base_bits)
        if blk_map is None:
            blk_map = _luroth_lehmer(lo, hi, d, blk, rem, None if bits <= base_bits else 1)
            if blk_map is None:
                break
        alpha, beta = blk_map
        lo_next = alpha * lo + beta * d
        hi = lo_next + alpha * (hi - lo)
        lo = lo_next
        out.extend(blk)
    return out


# The Rust kernels of ceexp-core (contract version 14) return the terms of _certify_rec,
# _certify_rec_cf and _certify_greedy_interval. A call goes to them when the Rust
# backend is active and every integer argument is an exact int or a gmpy2 integer
# (converted to int). The kernels refuse, with ValueError, the arguments outside the
# domain on which they are known to agree with this module (continued fractions with a
# negative endpoint, for instance); the Python code then runs. With gmpy2 installed and
# the auto backend, a call keeps the gmpy2 path above the size from which GMP's
# arithmetic is faster than the kernels' (ADR-0005 §4). The sizes were measured again in
# 4.2.0 on the integer engine of 4.1.0 (#426; docs/native/contract.md). The kernels of
# Lüroth and of continued fractions were faster than gmpy2 at every size measured, by a
# margin that held up to the largest, 2,525,223 digits (8,388,610 bits), so they have no
# threshold (None). Those of Engel and Pierce alternate with gmpy2 within 10 % from about
# 2**20 bits on; 2**21 keeps auto closest to the faster path. The explicit rust backend
# always uses the kernels.
_NATIVE_GMPY2_MAX_BITS: dict[str, int | None] = {
    "engel": 1 << 21,
    "pierce": 1 << 21,
    "luroth": None,
    "continued_fraction": None,
    "greedy_egyptian": 1 << 18,
}


def _native_terms(expansion: str, bits: int, kernel: str, *args: Any) -> list[int] | None:
    """Terms from the native kernel ``kernel`` on ``args``, or None to run the Python code.

    ``bits`` is the size of the interval's denominator, compared with the gmpy2 threshold
    of ``expansion`` (None: no threshold).
    """
    if expansion not in _NATIVE_GMPY2_MAX_BITS or _backend.native() is None:
        return None
    limit = _NATIVE_GMPY2_MAX_BITS[expansion]
    mpz = _backend.gmpy2.mpz if _backend.gmpy2 is not None else None
    if mpz is not None and limit is not None and bits > limit and _backend.current_backend() == "auto":
        return None
    plain: list[object] = []
    for value in args:
        kind = type(value)
        if kind is int or kind is str or value is None:
            plain.append(value)
        elif mpz is not None and kind is mpz:
            plain.append(int(value))
        else:
            return None
    out: list[int] | None = _backend.call_native(kernel, *plain)
    return out


def _certify_rec(
    mode: str,
    lo: int,
    hi: int,
    d: int,
    max_terms: int | None,
    base_bits: int,
) -> list[int]:
    """Recursive divide-and-conquer affine block certification (half-GCD style)."""
    native = _native_terms(mode, d.bit_length(), "certify_rec", mode, lo, hi, d, max_terms, base_bits)
    if native is not None:
        return native
    if mode == "luroth":
        return _certify_luroth(lo, hi, d, max_terms, base_bits)
    return _certify_rec_map(mode, lo, hi, d, max_terms, base_bits, False)[0]


# An Engel interval above 1 starts with a run of terms 1: each step maps [lo, hi] to
# [lo - d, hi - d], so the run has about lo // d terms, and the functions above take them one at
# a time and keep each in their list. The functions below give the same terms as the leading
# count of ones and the list of the others, taking the run in a few steps (#535). They follow
# the code above step for step while the run lasts, outward pruning and truncation included,
# and hand the rest to it once the run is over, so their terms are the same.


def _engel_run(
    lo: int, hi: int, d: int, max_terms: int | None, ones: int, *, prune: bool
) -> tuple[int, int, int, int]:
    """The leading Engel terms 1 that ``_interval_iterate`` would take from ``[lo, hi] / d``.

    Returns ``(ones, lo, hi, d)`` after them, ``ones`` counting from the given value, which
    also counts against ``max_terms``. A term 1 keeps ``hi - lo``, so the pruning of
    ``_interval_iterate`` either acts at the first of them or at none, and the run between two
    prunings is exact.
    """
    d_bits = d.bit_length() if prune else 0
    while lo >= d and lo > 0 and hi > lo and (max_terms is None or ones < max_terms):
        if prune and d_bits > 256 and (hi - lo).bit_length() > 128:
            lo, hi, ones = lo - d, hi - d, ones + 1
            s = (hi - lo).bit_length() - 96
            max_s = d_bits - 128
            if s > max_s:
                s = max_s
            was_le_one = hi <= d
            lo = (lo >> s) - 1
            hi = -(-hi >> s)
            d >>= s
            d_bits -= s
            if was_le_one and hi > d:
                hi = d
            continue
        k = int(lo // d)
        if max_terms is not None and k > max_terms - ones:
            k = max_terms - ones
        lo, hi, ones = lo - k * d, hi - k * d, ones + k
    return ones, lo, hi, d


def _interval_iterate_runs(
    mode: str, lo: int, hi: int, d: int, max_terms: int | None, *, prune: bool
) -> tuple[int, list[int]]:
    """``_interval_iterate`` into an empty list, as the count of leading ones and the rest."""
    ones = 0
    if mode == "engel":
        ones, lo, hi, d = _engel_run(lo, hi, d, max_terms, 0, prune=prune)
    rest: list[int] = []
    _interval_iterate(
        mode, lo, hi, d, rest, None if max_terms is None else max_terms - ones, prune=prune
    )
    return ones, rest


def _runs_affine(mode: str, ones: int, rest: list[int]) -> tuple[int, int]:
    """``_compose_affine`` of ``[1] * ones + rest`` (not both empty): the Engel map of a term 1
    is ``(1, -1)``, and ``ones`` of them compose to ``(1, -ones)``."""
    if not ones:
        return _compose_affine(mode, rest)
    one: int = _backend.gmpy2.mpz(1) if _backend.gmpy2 is not None else 1
    run = (one, -one * ones)
    return _merge_affine(run, _compose_affine(mode, rest)) if rest else run


def _certify_rec_map_runs(
    mode: str,
    lo: int,
    hi: int,
    d: int,
    max_terms: int | None,
    base_bits: int,
    need_map: bool,
) -> tuple[int, list[int], tuple[int, int] | None]:
    """``_certify_rec_map`` as ``(ones, rest, map)``: its terms are ``[1] * ones + rest``.

    The loop is that of ``_certify_rec_map`` while ``lo >= d``. Once ``lo < d`` the run is over
    at this level, and the rest of the loop is a fresh call from the same state: the outer one
    through ``_certify_rec``, which may run in Rust, the nested ones through
    ``_certify_rec_map``, which also returns their map.
    """
    ones = 0
    rest: list[int] = []
    acc_map: tuple[int, int] | None = None
    while lo > 0 and hi > lo and (max_terms is None or ones + len(rest) < max_terms):
        rem = None if max_terms is None else max_terms - ones - len(rest)
        if lo < d:
            if need_map:
                terms, tail_map = _certify_rec_map(mode, lo, hi, d, rem, base_bits, True)
                rest.extend(terms)
                if tail_map is not None:
                    acc_map = _merge_affine(acc_map, tail_map)
            else:
                rest.extend(_certify_rec(mode, lo, hi, d, rem, base_bits))
            break
        bits = d.bit_length()
        if bits <= base_bits:
            if not need_map and mode == "engel":
                # The outer loop would iterate to the end: past the run, _certify_rec on the
                # remaining interval iterates the same way, and may run in Rust.
                o, lo, hi, d = _engel_run(lo, hi, d, rem, 0, prune=True)
                ones += o
                if lo > 0 and hi > lo and (rem is None or o < rem):
                    rest.extend(_certify_rec(mode, lo, hi, d, None if rem is None else rem - o, base_bits))
                break
            o, r = _interval_iterate_runs(mode, lo, hi, d, rem, prune=True)
            if need_map and (o or r):
                acc_map = _merge_affine(acc_map, _runs_affine(mode, o, r))
            ones += o
            rest.extend(r)
            break
        s = bits // 2
        was_le_one = hi <= d
        lo_w = (lo >> s) - 1
        hi_w = -(-hi >> s)
        d_w = d >> s
        if was_le_one and hi_w > d_w:
            hi_w = d_w
        b_ones = 0
        b_rest: list[int] = []
        b_map: tuple[int, int] | None = None
        if not (lo_w <= 0 or hi_w <= lo_w or (mode == "pierce" and hi_w >= d_w)):
            b_ones, b_rest, b_map = _certify_rec_map_runs(mode, lo_w, hi_w, d_w, rem, base_bits, True)
        if (not b_ones and not b_rest) or b_map is None:
            o, r = _interval_iterate_runs(mode, lo, hi, d, rem, prune=True)
            if need_map and (o or r):
                acc_map = _merge_affine(acc_map, _runs_affine(mode, o, r))
            ones += o
            rest.extend(r)
            break
        alpha, beta = b_map
        a_lo = alpha * lo + beta * d
        a_hi = a_lo + alpha * (hi - lo)
        if alpha < 0:
            a_lo, a_hi = a_hi, a_lo
        lo, hi = a_lo, a_hi
        ones += b_ones
        rest.extend(b_rest)
        if need_map:
            acc_map = _merge_affine(acc_map, b_map)
        w = (hi - lo).bit_length()
        d_bits = d.bit_length()
        if w > 128 and d_bits > 256:
            s2 = min(w - 96, d_bits - 128)
            was_le_one2 = hi <= d
            lo = (lo >> s2) - 1
            hi = -(-hi >> s2)
            d >>= s2
            if was_le_one2 and hi > d:
                hi = d
    return ones, rest, acc_map


def _certify_rec_runs(
    mode: str, lo: int, hi: int, d: int, max_terms: int | None, base_bits: int
) -> tuple[int, list[int]]:
    """``_certify_rec`` as ``(ones, rest)``: its terms are ``[1] * ones + rest`` (#535)."""
    if mode != "engel" or lo < d:
        return 0, _certify_rec(mode, lo, hi, d, max_terms, base_bits)
    ones, rest, _ = _certify_rec_map_runs(mode, lo, hi, d, max_terms, base_bits, False)
    return ones, rest


def _certified_block_recursive(
    mode: str, digits: str, max_terms: int | None = None, base_bits: int = 4096
) -> list[int]:
    """Outward-rounded interval certification via recursive affine block composition."""
    max_terms = _validate_max_terms(max_terms)
    n_len = len(digits)
    if n_len == 0 or max_terms == 0:
        return []
    lo = _digits_to_mpz_or_int(digits)
    if lo <= 0:
        return []
    hi = lo + 1
    d: int = _backend.gmpy2.mpz(10) ** n_len if _backend.gmpy2 is not None else 10**n_len
    if mode == "pierce" and hi >= d:
        return []
    return _certify_rec(mode, lo, hi, d, max_terms, base_bits)


def _cf_single_pass_reference(
    lo_n: int, lo_d: int, hi_n: int, hi_d: int, max_terms: int | None = None
) -> list[int]:
    """Reference single-pass continued-fraction interval certification on [lo_n/lo_d, hi_n/hi_d]."""
    max_terms = _validate_max_terms(max_terms)
    out: list[int] = []
    while lo_d > 0 and hi_d > 0 and (max_terms is None or len(out) < max_terms):
        q_lo, r_lo = divmod(lo_n, lo_d)
        q_hi, r_hi = divmod(hi_n, hi_d)
        if q_lo != q_hi:
            break
        out.append(int(q_lo))
        if r_lo == 0 or r_hi == 0:
            break
        lo_n, lo_d, hi_n, hi_d = hi_d, r_hi, lo_d, r_lo
    return out


# Word size of the Lehmer-style continued-fraction batches; a batch certifies roughly
# word/3.4 quotients on small Python integers before touching the full-width endpoints.
_CF_WORD_BITS = 200


def _cf_word_batch(
    a_lo: int, b_lo: int, a_hi: int, b_hi: int, append: Callable[[int], None]
) -> tuple[int, int, int, int]:
    """Append the quotients shared by all of [a_lo/b_lo, a_hi/b_hi] (b_lo, b_hi > 0, lo < hi).

    Returns the endpoints after the appended steps, in the order the steps leave them (each
    step x -> 1/(x - q) reverses the interval). The lower denominator stays positive, since
    an upper endpoint equal to q would contradict lo < hi; the upper one reaches 0 only when
    the lower endpoint was exactly q, and then the next range test ends the batch.
    """
    divmod_ = divmod
    while True:
        q, r_lo = divmod_(a_lo, b_lo)
        r_hi = a_hi - q * b_hi
        if r_hi < 0 or r_hi >= b_hi:
            return a_lo, b_lo, a_hi, b_hi
        append(q)
        a_lo, b_lo, a_hi, b_hi = b_hi, r_hi, b_lo, r_lo


def _cf_compose_terms(terms: Sequence[int]) -> tuple[int, int, int, int]:
    """Product M(q_k) ... M(q_1) of M(q) = [[0, 1], [1, -q]] for ``terms``, in order."""
    a0, a1, a2, a3 = 1, 0, 0, 1
    for q in terms:
        a0, a1, a2, a3 = a2, a3, a0 - q * a2, a1 - q * a3
    return a0, a1, a2, a3


def _cf_iterate(
    lo_n: int,
    lo_d: int,
    hi_n: int,
    hi_d: int,
    out: list[int],
    max_terms: int | None,
    need_mat: bool = False,
) -> tuple[int, int, int, int] | None:
    """Certify CF quotients of [lo_n/lo_d, hi_n/hi_d] with Lehmer-style word batches.

    Every appended quotient is shared by both exact endpoints: batches run on outward-rounded
    word enclosures (or on the exact values once they fit in a word), and when a batch
    certifies nothing one exact step decides. ``max_terms`` caps ``len(out)``. With
    ``need_mat``, returns the product of the step matrices of the appended quotients
    (``None`` when nothing was appended); otherwise returns ``None``.
    """
    append = out.append
    word = _CF_WORD_BITS
    acc: tuple[int, int, int, int] | None = None
    while lo_d > 0 and hi_d > 0 and (max_terms is None or len(out) < max_terms):
        n0 = len(out)
        s = min(lo_d.bit_length(), hi_d.bit_length()) - word
        if s > 0:
            a_lo = int(lo_n >> s)
            b_lo = int(lo_d >> s) + 1
            a_hi = int(-(-hi_n >> s))
            b_hi = int(hi_d >> s)
        else:
            a_lo, b_lo, a_hi, b_hi = int(lo_n), int(lo_d), int(hi_n), int(hi_d)
        det = a_lo * b_hi - a_hi * b_lo
        if b_hi > 0 and det < 0:
            f_lo_n, f_lo_d, f_hi_n, f_hi_d = _cf_word_batch(a_lo, b_lo, a_hi, b_hi, append)
            k = len(out) - n0
            if k:
                if max_terms is not None and len(out) > max_terms:
                    del out[max_terms:]
                    k = max_terms - n0
                    u0, u1, u2, u3 = _cf_compose_terms(out[n0:])
                else:
                    # Recover the batch matrix U from U.[lo | hi] = the final endpoints, where
                    # an odd number of steps swaps the two endpoints.
                    if k & 1:
                        x1, x2, y1, y2 = f_hi_n, f_hi_d, f_lo_n, f_lo_d
                    else:
                        x1, x2, y1, y2 = f_lo_n, f_lo_d, f_hi_n, f_hi_d
                    u0 = (x1 * b_hi - y1 * b_lo) // det
                    u1 = (y1 * a_lo - x1 * a_hi) // det
                    u2 = (x2 * b_hi - y2 * b_lo) // det
                    u3 = (y2 * a_lo - x2 * a_hi) // det
                new_lo_n = u0 * lo_n + u1 * lo_d
                new_lo_d = u2 * lo_n + u3 * lo_d
                new_hi_n = u0 * hi_n + u1 * hi_d
                new_hi_d = u2 * hi_n + u3 * hi_d
                if k & 1:
                    lo_n, lo_d, hi_n, hi_d = new_hi_n, new_hi_d, new_lo_n, new_lo_d
                else:
                    lo_n, lo_d, hi_n, hi_d = new_lo_n, new_lo_d, new_hi_n, new_hi_d
                if need_mat:
                    if acc is None:
                        acc = _cf_backend_mat((u0, u1, u2, u3))
                    else:
                        acc = _merge_cf_mat(acc, (u0, u1, u2, u3))
                continue
        q_lo, r_lo = divmod(lo_n, lo_d)
        q_hi, r_hi = divmod(hi_n, hi_d)
        if q_lo != q_hi:
            break
        append(q_lo if type(q_lo) is int else int(q_lo))
        if need_mat:
            step = (0, 1, 1, -int(q_lo))
            acc = _cf_backend_mat(step) if acc is None else _merge_cf_mat(acc, step)
        if r_lo == 0 or r_hi == 0:
            break
        lo_n, lo_d, hi_n, hi_d = hi_d, r_hi, lo_d, r_lo
    return acc


def _cf_backend_mat(mat: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    """``mat`` in the backend's integer type, so composed matrices multiply with GMP."""
    if _backend.gmpy2 is None:
        return mat
    mpz = _backend.gmpy2.mpz
    return mpz(mat[0]), mpz(mat[1]), mpz(mat[2]), mpz(mat[3])


def _merge_cf_mat(
    acc: tuple[int, int, int, int] | None, nxt: tuple[int, int, int, int]
) -> tuple[int, int, int, int]:
    if acc is None:
        return nxt
    a0, a1, a2, a3 = acc
    b0, b1, b2, b3 = nxt
    return (
        b0 * a0 + b1 * a2,
        b0 * a1 + b1 * a3,
        b2 * a0 + b3 * a2,
        b2 * a1 + b3 * a3,
    )


def _certify_rec_cf_map(
    lo_n: int,
    lo_d: int,
    hi_n: int,
    hi_d: int,
    max_terms: int | None,
    base_bits: int,
    need_map: bool,
) -> tuple[list[int], tuple[int, int, int, int] | None]:
    """Recursive divide-and-conquer 2x2 half-GCD certification returning composed matrices upward."""
    out: list[int] = []
    acc_mat: tuple[int, int, int, int] | None = None
    while lo_d > 0 and hi_d > 0 and (max_terms is None or len(out) < max_terms):
        bits = max(lo_d.bit_length(), hi_d.bit_length())
        blk: list[int] = []
        blk_mat: tuple[int, int, int, int] | None = None
        if bits > base_bits:
            target_bits = bits // 2
            s_lo = max(0, lo_d.bit_length() - target_bits)
            s_hi = max(0, hi_d.bit_length() - target_bits)
            if s_lo and s_hi:
                lo_w_n = lo_n >> s_lo
                lo_w_d = (lo_d >> s_lo) + 1
                hi_w_n = -(-hi_n >> s_hi)
                hi_w_d = hi_d >> s_hi
                # hi_w_n*lo_w_d - lo_w_n*hi_w_d, from the small endpoint differences.
                cross = (hi_w_n - lo_w_n) * lo_w_d - lo_w_n * (hi_w_d - lo_w_d)
                if lo_w_d > 0 and hi_w_d > 0 and cross > 0:
                    rem = None if max_terms is None else max_terms - len(out)
                    blk, blk_mat = _certify_rec_cf_map(
                        lo_w_n, lo_w_d, hi_w_n, hi_w_d, rem, base_bits, True
                    )
        if blk_mat is None:
            mat = _cf_iterate(lo_n, lo_d, hi_n, hi_d, out, max_terms, need_map)
            if need_map and mat is not None:
                acc_mat = _merge_cf_mat(acc_mat, mat)
            break
        a, b, c, e = blk_mat
        # Exact images; the hi endpoint is the lo image plus the image of the (small) difference.
        dn = hi_n - lo_n
        dd = hi_d - lo_d
        new_lo_n = a * lo_n + b * lo_d
        new_lo_d = c * lo_n + e * lo_d
        new_hi_n = new_lo_n + (a * dn + b * dd)
        new_hi_d = new_lo_d + (c * dn + e * dd)
        if len(blk) % 2 == 1:
            new_lo_n, new_lo_d, new_hi_n, new_hi_d = new_hi_n, new_hi_d, new_lo_n, new_lo_d
        out.extend(blk)
        if need_map:
            acc_mat = _merge_cf_mat(acc_mat, blk_mat)
        lo_n, lo_d, hi_n, hi_d = new_lo_n, new_lo_d, new_hi_n, new_hi_d
    return out, acc_mat


def _certify_rec_cf(
    lo_n: int,
    lo_d: int,
    hi_n: int,
    hi_d: int,
    max_terms: int | None,
    base_bits: int | None = None,
) -> list[int]:
    """Recursive divide-and-conquer 2x2 half-GCD interval certification for continued fractions."""
    native = _native_terms(
        "continued_fraction",
        max(lo_d.bit_length(), hi_d.bit_length()),
        "certify_rec_cf",
        lo_n,
        lo_d,
        hi_n,
        hi_d,
        max_terms,
        base_bits,
    )
    if native is not None:
        return native
    # A short shared prefix can end at a small rational even for very long inputs.
    if max_terms is None and _backend.gmpy2 is None and max(lo_d.bit_length(), hi_d.bit_length()) > 4096:
        prefix: list[int] = []
        _cf_iterate(lo_n, lo_d, hi_n, hi_d, prefix, 4)
        if len(prefix) < 4:
            return prefix
    if base_bits is None:
        # With word-batched leaves the cutoff barely matters on either backend.
        base_bits = 4096
    return _certify_rec_cf_map(lo_n, lo_d, hi_n, hi_d, max_terms, base_bits, False)[0]


class _NestedCFTerms:
    """Counts the terms ``_certify_rec_cf`` certifies on each interval of a nested sequence,
    resuming each interval from the terms of the one before (#431).

    The terms of an interval inside another begin with the terms of the outer one. Each
    shared quotient ``q`` puts the outer interval in ``[q, q + 1)``. The step
    ``x -> 1/(x - q)`` keeps the inner interval inside the image of the outer one, and an inner
    endpoint can meet ``q`` only where an outer endpoint does. So each interval needs only its
    image under the matrix of the terms counted so far. ``certify_algebraic`` counts the cells
    of its bisection this way, and the whole sequence costs about one certification of the last
    cell instead of one per cell.
    """

    def __init__(self, max_terms: int | None) -> None:
        self.max_terms = max_terms
        self.count = 0
        self._mat: tuple[int, int, int, int] | None = None

    def extend(self, lo_n: int, hi_n: int, den: int) -> int:
        """The terms certified on ``[lo_n / den, hi_n / den]`` (``den > 0``), an interval inside
        every interval counted before."""
        if self.max_terms is not None and self.count >= self.max_terms:
            return self.count
        if _backend.gmpy2 is not None:
            mpz = _backend.gmpy2.mpz
            lo_n, hi_n, den = mpz(lo_n), mpz(hi_n), mpz(den)
        mat = self._mat
        if mat is None:
            l_n, l_d, h_n, h_d = lo_n, den, hi_n, den
        else:
            a, b, c, e = mat
            l_n, l_d = a * lo_n + b * den, c * lo_n + e * den
            h_n, h_d = a * hi_n + b * den, c * hi_n + e * den
            if self.count & 1:
                # An odd number of steps x -> 1/(x - q) reverses the interval.
                l_n, l_d, h_n, h_d = h_n, h_d, l_n, l_d
        rem = None if self.max_terms is None else self.max_terms - self.count
        more, step = _certify_rec_cf_map(l_n, l_d, h_n, h_d, rem, 4096, True)
        self.count += len(more)
        if step is not None:
            self._mat = _merge_cf_mat(mat, step)
        return self.count


def _certified_cf_block_recursive(
    digits: str, max_terms: int | None = None, base_bits: int | None = None
) -> list[int]:
    max_terms = _validate_max_terms(max_terms)
    n_len = len(digits)
    if n_len == 0 or max_terms == 0:
        return []
    lo = _digits_to_mpz_or_int(digits)
    d: int = _backend.gmpy2.mpz(10) ** n_len if _backend.gmpy2 is not None else 10**n_len
    return _certify_rec_cf(lo, d, lo + 1, d, max_terms, base_bits)


def _certify_greedy_interval(
    lo: int,
    hi: int,
    d: int,
    max_terms: int | None,
) -> list[int]:
    """Exact greedy Egyptian (Fibonacci-Sylvester) interval certification on [lo/d, hi/d].

    On each unit-fraction cylinder [1/a, 1/(a - 1)) (for a > 1; [1, +inf) for a = 1),
    the remainder map x -> x - 1/a is strictly increasing and maps [lo, hi] onto
    [lo - 1/a, hi - 1/a]. Advances while lo > 0 and both endpoints share
    ceil(1/lo) == ceil(1/hi), stopping immediately if lo reaches 0 while hi > 0
    (since lo terminated while hi still has further terms).
    """
    max_terms = _validate_max_terms(max_terms)
    if max_terms == 0 or lo <= 0 or hi < lo or d <= 0:
        return []
    native = _native_terms(
        "greedy_egyptian", d.bit_length(), "certify_greedy_interval", lo, hi, d, max_terms
    )
    if native is not None:
        return native
    if lo == hi:
        cap = 64 if max_terms is None else max_terms
        out_pt: list[int] = []
        while lo > 0 and len(out_pt) < cap:
            a, rem = _ceil_div_rem(d, lo)
            out_pt.append(int(a))
            if rem == 0:
                break
            lo = rem
            d *= a
        return out_pt
    out: list[int] = []
    while lo > 0 and (max_terms is None or len(out) < max_terms):
        a_lo, lo_next = _ceil_div_rem(d, lo)
        # Since hi >= lo > 0, a_lo * hi >= a_lo * lo >= d holds automatically, so
        # ceil(d / hi) == a_lo iff (a_lo - 1) * hi < d. Substituting d = a_lo * lo - lo_next
        # turns this into (a_lo - 1) * (hi - lo) < lo - lo_next, avoiding both a second
        # division and multiplying a_lo by the full-width hi.
        delta = hi - lo
        prod = (a_lo - 1) * delta
        if prod >= lo - lo_next:
            break
        out.append(int(a_lo))
        if lo_next == 0:
            break
        hi = lo_next + prod + delta
        lo = lo_next
        d = d * a_lo
    return out


def _certify_greedy_interval_runs(
    lo: int, hi: int, d: int, max_terms: int | None
) -> tuple[int, list[int]]:
    """``_certify_greedy_interval`` as ``(ones, rest)``: its terms are ``[1] * ones + rest`` (#535).

    From an interval above 1 each greedy step takes the unit fraction 1/1 and maps ``[lo, hi]``
    to ``[lo - d, hi - d]``, exactly, so the run of terms 1 has ``lo // d`` terms, within
    ``max_terms`` (and within 64 for a point when ``max_terms`` is None). It ends the expansion
    when it reaches 0; otherwise ``_certify_greedy_interval`` goes on from the interval it leaves.
    """
    max_terms = _validate_max_terms(max_terms)
    if max_terms == 0 or lo <= 0 or hi < lo or d <= 0 or lo < d:
        return 0, _certify_greedy_interval(lo, hi, d, max_terms)
    cap = (64 if max_terms is None else max_terms) if lo == hi else max_terms
    k = int(lo // d)
    if cap is not None and k > cap:
        k = cap
    lo, hi = lo - k * d, hi - k * d
    if lo == 0 or (cap is not None and k == cap):
        return k, []
    return k, _certify_greedy_interval(lo, hi, d, None if cap is None else cap - k)


def _certified_greedy_digits(digits: str, max_terms: int | None = None) -> list[int]:
    max_terms = _validate_max_terms(max_terms)
    n_len = len(digits)
    if n_len == 0 or max_terms == 0:
        return []
    lo = _digits_to_mpz_or_int(digits)
    if lo <= 0:
        return []
    d: int = _backend.gmpy2.mpz(10) ** n_len if _backend.gmpy2 is not None else 10**n_len
    return _certify_greedy_interval(lo, lo + 1, d, max_terms)


def _resolve_fast_mode(
    expansion: Callable[..., list[int]], kw: dict[str, Any]
) -> tuple[str | None, int | None]:
    """Return (mode, max_terms) if `expansion` is eligible for exact fast interval certification.

    Only exact identity with ``engel`` / ``pierce`` / ``luroth`` / ``continued_fraction`` /
    ``greedy_egyptian`` (or a ``functools.partial`` binding keyword arguments only, with no
    positional args and default ``guard=40``) is accepted. Arbitrary wrappers (including
    ``functools.wraps`` decorators) are never unwrapped because they may alter the
    underlying mathematical function.
    """
    target: Callable[..., list[int]] = expansion
    partial_kw: dict[str, Any] = {}
    chain: list[functools.partial[Any]] = []
    while isinstance(target, functools.partial):
        if target.args:
            return None, None
        chain.append(target)
        target = target.func
    for layer in reversed(chain):
        if layer.keywords:
            partial_kw.update(layer.keywords)
    merged_kw = {**partial_kw, **kw}

    if "max_terms" in merged_kw:
        _validate_max_terms(merged_kw["max_terms"])
    if any(k not in ("max_terms", "guard") for k in merged_kw):
        return None, None
    if merged_kw.get("guard", 40) != 40:
        return None, None
    max_terms = _validate_max_terms(merged_kw.get("max_terms", None))
    if target is engel:
        return "engel", max_terms
    if target is pierce:
        return "pierce", max_terms
    if target is luroth:
        return "luroth", max_terms
    if target is continued_fraction:
        return "continued_fraction", max_terms
    if target is greedy_egyptian:
        return "greedy_egyptian", max_terms
    return None, None


def _validate_decimal_digits(digits: str) -> str:
    if not isinstance(digits, str):
        raise TypeError(f"digits must be str, got {type(digits).__name__}")
    if not digits:
        return digits
    if len(digits) > 4096:
        try:
            ok = digits.encode("ascii").isdigit()
        except UnicodeEncodeError:
            ok = False
        if not ok:
            raise ValueError("digits must contain only ASCII decimal digits '0'-'9'")
    elif not (digits.isascii() and digits.isdigit()):
        raise ValueError("digits must contain only ASCII decimal digits '0'-'9'")
    return digits


def _unwrap_builtin_target(
    expansion: Callable[..., list[int]],
) -> Callable[..., list[int]] | None:
    """Return the built-in map function if `expansion` is one (or keyword-only partial), else None."""
    target: Callable[..., list[int]] = expansion
    while isinstance(target, functools.partial):
        if target.args:
            return None
        target = target.func
    if (
        target is engel
        or target is pierce
        or target is luroth
        or target is continued_fraction
        or target is greedy_egyptian
    ):
        return target
    return None


def _is_builtin_interval_cylinder_map(expansion: Callable[..., list[int]]) -> bool:
    """Return True iff `expansion` is one of the 5 built-in interval-cylinder maps.

    Only exact identity with ``engel``, ``pierce``, ``luroth``, ``continued_fraction``,
    or ``greedy_egyptian`` (optionally wrapped in keyword-only ``functools.partial``
    bindings with no positional arguments) is accepted. Arbitrary user wrappers
    (including ``@functools.wraps`` decorators) are never unwrapped.
    """
    return _unwrap_builtin_target(expansion) is not None


def _warn_custom_expander(stacklevel: int = 3) -> None:
    """Warn when endpoint comparison is used on an unverified custom expander."""
    warnings.warn(
        "Endpoint comparison for custom expansion callables is only mathematically "
        "certified when every prefix cylinder {x in (0, 1) : prefix(x) >= w} is an "
        "interval (the interval-cylinder / quasimonotone property satisfied by the "
        "5 built-in maps: engel, pierce, luroth, continued_fraction, greedy_egyptian). "
        "Pass interval_certifier=... (with expansion=None) for an exact interval "
        "proof, or set assume_interval_cylinders=True to acknowledge this hypothesis.",
        UserWarning,
        stacklevel=stacklevel,
    )


def _validate_certifier_args(
    expansion: Callable[..., list[int]] | None,
    interval_certifier: Callable[[Fraction, Fraction, int | None], list[int]] | None,
) -> None:
    if expansion is not None and interval_certifier is not None:
        raise ValueError("pass either expansion or interval_certifier, not both")
    if expansion is None and interval_certifier is None:
        raise ValueError("either expansion or interval_certifier must be provided")


def certified_interval(
    expansion: Callable[..., list[int]] | None,
    digits: str,
    *,
    interval_certifier: Callable[[Fraction, Fraction, int | None], list[int]] | None = None,
    assume_interval_cylinders: bool = False,
    **kw: Any,
) -> list[int]:
    """Terms rigorously valid for every x in [L, U], L = 0.digits, U = L + 10^-N.

    Mathematical guarantee (Interval-Cylinder Property):
      Endpoint agreement ``prefix(L) >= w`` and ``prefix(U) >= w`` certifies
      ``prefix(x) >= w`` for every ``x in [L, U]`` if and only if every prefix
      cylinder ``C(w) = {x in (0, 1) : prefix(x) >= w}`` is an interval. This
      quasimonotone / interval-cylinder property holds for all five built-in maps
      (``engel``, ``pierce``, ``luroth``, ``continued_fraction``, and
      ``greedy_egyptian``), because each step restricts to a subinterval on which
      the remainder map is continuous and strictly monotone.

    Engine & custom maps:
      - For ``engel``, ``pierce``, ``luroth``, and ``continued_fraction`` (and
        keyword-only ``functools.partial`` bindings with default ``guard=40``),
        uses recursive divide-and-conquer affine/matrix block certification with
        outward bit-pruning, and ``gmpy2.mpz`` automatically when installed.
      - For arbitrary custom maps whose prefix cylinders are not known to be
        intervals, pass ``expansion=None`` together with an exact
        ``interval_certifier(lo: Fraction, hi: Fraction, max_terms: int | None) -> list[int]``.
      - Passing a custom ``expansion`` callable without ``interval_certifier``
        preserves backward-compatible endpoint comparison and emits a
        ``UserWarning`` unless ``assume_interval_cylinders=True`` is explicitly set.

    Guarantee: Certified (built-in maps and ``interval_certifier``); Heuristic
    when passing a custom ``expansion`` callable without ``interval_certifier``.
    """
    _validate_certifier_args(expansion, interval_certifier)
    _validate_decimal_digits(digits)
    if "max_terms" in kw:
        _validate_max_terms(kw["max_terms"])
    if interval_certifier is not None:
        max_terms = _validate_max_terms(kw.pop("max_terms", None))
        if kw:
            raise TypeError(
                f"unexpected keyword arguments with interval_certifier: {', '.join(sorted(kw))}"
            )
        if not digits or max_terms == 0:
            return []
        lo_int = int_from_digits(digits)
        den = 10 ** len(digits)
        res = interval_certifier(Fraction(lo_int, den), Fraction(lo_int + 1, den), max_terms)
        return [int(t) for t in (res[:max_terms] if max_terms is not None else res)]

    assert expansion is not None
    mode, max_terms = _resolve_fast_mode(expansion, kw)
    if mode is not None and max_terms is not None and max_terms > 0 and len(digits) > 64:
        k = 32
        n_len = len(digits)
        # Skip the final prefix step if within 1/16 of n_len to avoid duplicate work on PARTIAL inputs.
        while k * 16 < n_len * 15:
            prefix = digits[:k]
            if mode == "continued_fraction":
                res = _certified_cf_block_recursive(prefix, max_terms=max_terms)
            elif mode == "greedy_egyptian":
                res = _certified_greedy_digits(prefix, max_terms=max_terms)
            else:
                res = _certified_block_recursive(mode, prefix, max_terms=max_terms)
            if len(res) >= max_terms:
                return res[:max_terms]
            k *= 2
    if mode == "continued_fraction":
        return _certified_cf_block_recursive(digits, max_terms=max_terms)
    if mode == "greedy_egyptian":
        return _certified_greedy_digits(digits, max_terms=max_terms)
    if mode is not None:
        return _certified_block_recursive(mode, digits, max_terms=max_terms)
    builtin_target = _unwrap_builtin_target(expansion)
    if builtin_target is None and not assume_interval_cylinders:
        _warn_custom_expander()
    n = _digits_to_mpz_or_int(digits)
    if _backend.gmpy2 is not None:
        d = _backend.gmpy2.mpz(10) ** len(digits)
        if builtin_target is pierce and (n <= 0 or n + 1 >= d):
            return []
        return [int(t) for t in common_prefix(expansion(n, d, **kw), expansion(n + 1, d, **kw))]
    d = 10 ** len(digits)
    if builtin_target is pierce and (n <= 0 or n + 1 >= d):
        return []
    return common_prefix(expansion(n, d, **kw), expansion(n + 1, d, **kw))


def _certify_fast_base_digits(
    mode: str,
    bd_tuple: tuple[int, ...],
    base: int,
    max_terms: int | None,
) -> list[int]:
    """Certify a built-in expansion on [L_b, L_b + b^-M] from validated base-b digits."""
    n_len = len(bd_tuple)
    lo_int = _int_from_checked_base_digits(bd_tuple, base)
    if _backend.gmpy2 is not None:
        lo: int = _backend.gmpy2.mpz(lo_int)
        d: int = _backend.gmpy2.mpz(base) ** n_len
    else:
        lo = lo_int
        d = base**n_len
    if mode == "continued_fraction":
        return _certify_rec_cf(lo, d, lo + 1, d, max_terms)
    if mode == "greedy_egyptian":
        return _certify_greedy_interval(lo, lo + 1, d, max_terms)
    if lo <= 0:
        return []
    hi = lo + 1
    if mode == "pierce" and hi >= d:
        return []
    return _certify_rec(mode, lo, hi, d, max_terms, 4096)


def certified_base_interval(
    expansion: Callable[..., list[int]] | None,
    base_digits: Sequence[int],
    base: int = 10,
    *,
    interval_certifier: Callable[[Fraction, Fraction, int | None], list[int]] | None = None,
    assume_interval_cylinders: bool = False,
    **kw: Any,
) -> list[int]:
    """Certify terms valid for all x in [L_b, L_b + b^-M] directly in `base` (>= 2).

    Avoids decimal conversion overhead and guard-digit loss when working with base-b
    concatenation constants (e.g. Champernowne C_b or Copeland-Erdos CE_b).

    Endpoint comparison is mathematically certified under the interval-cylinder
    property (every prefix cylinder ``{x in (0, 1) : prefix(x) >= w}`` is an
    interval), which holds for all five built-in maps (``engel``, ``pierce``,
    ``luroth``, ``continued_fraction``, and ``greedy_egyptian``). For arbitrary
    custom maps, pass ``expansion=None`` with an exact
    ``interval_certifier(lo, hi, max_terms)``, or set
    ``assume_interval_cylinders=True`` to silence the ``UserWarning``.

    Guarantee: Certified (built-in maps and ``interval_certifier``); Heuristic
    when passing a custom ``expansion`` callable without ``interval_certifier``.
    """
    _validate_certifier_args(expansion, interval_certifier)
    return _certified_base_tuple(
        expansion,
        _validate_base_digits(base_digits, base),
        base,
        interval_certifier=interval_certifier,
        assume_interval_cylinders=assume_interval_cylinders,
        **kw,
    )


def _certified_base_tuple(
    expansion: Callable[..., list[int]] | None,
    bd_tuple: tuple[int, ...],
    base: int,
    *,
    interval_certifier: Callable[[Fraction, Fraction, int | None], list[int]] | None,
    assume_interval_cylinders: bool,
    **kw: Any,
) -> list[int]:
    """``certified_base_interval`` on the output of ``_validate_base_digits``, after
    ``_validate_certifier_args``: ``certify_expansion`` calls it so as not to check the digits twice."""
    if "max_terms" in kw:
        _validate_max_terms(kw["max_terms"])
    n_len = len(bd_tuple)
    if interval_certifier is not None:
        max_terms = _validate_max_terms(kw.pop("max_terms", None))
        if kw:
            raise TypeError(
                f"unexpected keyword arguments with interval_certifier: {', '.join(sorted(kw))}"
            )
        if n_len == 0 or max_terms == 0:
            return []
        lo_int = _int_from_checked_base_digits(bd_tuple, base)
        den = base**n_len
        res = interval_certifier(Fraction(lo_int, den), Fraction(lo_int + 1, den), max_terms)
        return [int(t) for t in (res[:max_terms] if max_terms is not None else res)]

    assert expansion is not None
    mode, max_terms = _resolve_fast_mode(expansion, kw)
    if n_len == 0:
        if not _is_builtin_interval_cylinder_map(expansion) and not assume_interval_cylinders:
            _warn_custom_expander()
        return []
    if mode is not None and max_terms == 0:
        return []
    if mode is not None:
        if max_terms is not None and max_terms > 0 and n_len > 64:
            k = 32
            # Skip the final prefix step if within 1/16 of n_len to avoid duplicate work on PARTIAL inputs.
            while k * 16 < n_len * 15:
                res = _certify_fast_base_digits(mode, bd_tuple[:k], base, max_terms)
                if len(res) >= max_terms:
                    return res[:max_terms]
                k *= 2
        return _certify_fast_base_digits(mode, bd_tuple, base, max_terms)
    builtin_target = _unwrap_builtin_target(expansion)
    if builtin_target is None and not assume_interval_cylinders:
        _warn_custom_expander()
    lo_int = _int_from_checked_base_digits(bd_tuple, base)
    if _backend.gmpy2 is not None:
        lo_c: int = _backend.gmpy2.mpz(lo_int)
        d_c: int = _backend.gmpy2.mpz(base) ** n_len
    else:
        lo_c = lo_int
        d_c = base**n_len
    if builtin_target is pierce and (lo_c <= 0 or lo_c + 1 >= d_c):
        return []
    return [int(t) for t in common_prefix(expansion(lo_c, d_c, **kw), expansion(lo_c + 1, d_c, **kw))]


def certified(
    expansion: Callable[..., list[int]], digits: str, *, ratio: int = 2, **kw: Any
) -> list[int]:
    """Deprecated heuristic check: terms that agree when precision is cut by `ratio`.

    Use ``certified_interval`` for a formal mathematical proof of every returned term.

    Guarantee: Heuristic (deprecated precision-halving check).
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
    """Luroth expansion: a_k = ceil(1/x_k) for x_k < 1 (and a(1) = 2), x_{k+1} = (a_k - 1)(a_k x_k - 1).

    Guarantee: Heuristic (exact step arithmetic with guard-digit truncation; use
    ``certified_interval`` for a formal interval proof).
    """
    max_terms = _validate_max_terms(max_terms)
    budget = _digits(d) - guard
    out: list[int] = []
    used = 0.0
    while max_terms is None or len(out) < max_terms:
        if n <= 0:
            break
        if n == d:
            a, rem = 2, d
        else:
            a, rem = _ceil_div_rem(d, n)
        used += _digits(a) + (_digits(a - 1) if a > 2 else 0.0)
        if used > budget:
            break
        out.append(a)
        n = (a - 1) * rem
    return out


def continued_fraction(n: int, d: int, max_terms: int | None = None, guard: int = 40) -> list[int]:
    """Regular continued fraction [a_0; a_1, ...] via Euclidean division.

    Guarantee: Heuristic (exact step arithmetic with guard-digit truncation; use
    ``certified_interval`` for a formal interval proof).
    """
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


def detect_constant_runs(
    terms: Sequence[int], min_length: int = 2
) -> list[tuple[int, int, int]]:
    """Return ``(start_0based, length, value)`` for maximal constant runs of length >= `min_length`.

    Guarantee: Exact.
    """
    if min_length < 2:
        raise ValueError("min_length must be >= 2")
    n = len(terms)
    runs: list[tuple[int, int, int]] = []
    i = 0
    while i < n:
        j = i + 1
        while j < n and terms[j] == terms[i]:
            j += 1
        if j - i >= min_length:
            runs.append((i, j - i, terms[i]))
        i = j
    return runs


def detect_periodic_echoes(
    terms: Sequence[int], min_repeats: int = 3, max_period: int = 12
) -> list[tuple[int, int, tuple[int, ...]]]:
    """Return ``(start_0based, repeats, cycle)`` for contiguous primitive periodic blocks (period >= 2).

    Guarantee: Exact.
    """
    if min_repeats < 2:
        raise ValueError("min_repeats must be >= 2")
    if max_period < 2:
        raise ValueError("max_period must be >= 2")
    n = len(terms)
    echoes: list[tuple[int, int, tuple[int, ...]]] = []
    i = 0
    while i < n:
        found: tuple[int, int, tuple[int, ...]] | None = None
        for p in range(2, min(max_period, (n - i) // min_repeats) + 1):
            cycle = tuple(terms[i : i + p])
            if len(set(cycle)) <= 1:
                continue
            # Ensure `cycle` is primitive (not a repetition of a smaller period).
            if any(p % q == 0 and cycle == cycle[:q] * (p // q) for q in range(1, p)):
                continue
            reps = 1
            while i + (reps + 1) * p <= n and tuple(terms[i + reps * p : i + (reps + 1) * p]) == cycle:
                reps += 1
            if reps >= min_repeats:
                found = (i, reps, cycle)
                break
        if found is not None:
            echoes.append(found)
            i += found[1] * len(found[2])
        else:
            i += 1
    return echoes


__all__ = [
    "engel",
    "pierce",
    "greedy_egyptian",
    "luroth",
    "continued_fraction",
    "certified",
    "certified_interval",
    "certified_base_interval",
    "common_prefix",
    "detect_constant_runs",
    "detect_periodic_echoes",
]
