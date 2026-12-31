"""Arithmetic embedding operators: radical map Phi_b, staircase L_b^A, and Engel dual Psi(A).

Implements the exact, carry-free embeddings from Paper 15 and their
generalizations to arbitrary strictly increasing sequences A:
- ``rad(n)``, ``rad_sequence(seq)`` and ``rad_sequence_buffer(seq)``
- ``radical_embed_digits(n, base=10)``: Phi_b(n) = sum_{p_j | n} p_j * b^{-S_j}
- ``staircase_digits(seq, terms, base=10)``: L_b^A = sum_{j=1}^T b^{-S_j^A}
- ``engel_dual_fraction(seq, terms)``: Psi(A) = sum_{k=1}^T 1 / (a_1 * ... * a_k)
"""

from __future__ import annotations

from array import array
from collections.abc import Iterable, Iterator
from fractions import Fraction

from ceexp import _backend
from ceexp.operators._batches import (
    BUFFERS,
    U64_MAX,
    WINDOW_MIN_BUFFER,
    WINDOW_MIN_LENGTH,
    is_base,
    is_u64,
    native_windows,
    reachable,
    readable,
)
from ceexp.operators.positional import format_in_base

__all__ = [
    "engel_dual_digits",
    "engel_dual_fraction",
    "rad",
    "rad_sequence",
    "rad_sequence_buffer",
    "radical_embed_digits",
    "staircase_digits",
]

# The Rust kernels of ceexp-core (contract version 15) compute rad(n) for n up to
# 2**64 - 1 by Pollard-Brent factorization, the same value as the trial division below.
# Under RAD_NATIVE_MIN that division takes less time than the call (contract version 9,
# Speed).
RAD_NATIVE_MIN = 1 << 7


def rad(n: int) -> int:
    """Return the radical (largest squarefree divisor) of positive integer ``n``."""
    if n < 1:
        raise ValueError("rad(n) requires n >= 1")
    if _backend._NATIVE is not None and type(n) is int and RAD_NATIVE_MIN <= n <= U64_MAX:
        radical: int | None = _backend.call_native("rad", n)
        if radical is not None:
            return radical
    result = 1
    rem = n
    if rem % 2 == 0:
        result *= 2
        while rem % 2 == 0:
            rem //= 2
    d = 3
    while d * d <= rem:
        if rem % d == 0:
            result *= d
            while rem % d == 0:
                rem //= d
        d += 2
    if rem > 1:
        result *= rem
    return result


def rad_sequence(seq: Iterable[int]) -> Iterator[int]:
    """Lazily map each positive term ``a_k`` to ``rad(a_k)``."""
    if readable(seq, WINDOW_MIN_LENGTH, WINDOW_MIN_BUFFER):
        yield from native_windows((seq,), "rad_window", rad)
        return
    for a in seq:
        yield rad(a)


# rad_sequence_buffer reads the sequences of readable() in windows of this many terms: the
# list of int objects that the kernel returns for a window lives only until its values are
# copied into the array, about 2.4 MB for one of 65,536 radicals, and a call costs a few
# microseconds against the 1 to 4 ms that the kernel takes for such a window.
_BUFFER_WINDOW = 1 << 16


def rad_sequence_buffer(seq: Iterable[int]) -> memoryview:
    """``rad(a_k)`` for every term of ``seq``, as a read-only ``memoryview`` of format ``"Q"``.

    The values of :func:`rad_sequence`, in the same order, as unsigned 64-bit integers in
    the native byte order: 8 bytes per value, and no ``int`` object until one is read.
    ``view.tolist() == list(rad_sequence(seq))``, and the errors are those of
    ``array("Q", rad_sequence(seq))``: ``rad`` raises for a term below 1, and a radical of
    ``2**64`` or more raises ``OverflowError``. With ``ceexp-core``, the Rust kernel of
    ``rad_sequence`` computes the radicals of an exact ``range``, ``tuple`` or ``list``, or
    of an ``array`` or ``memoryview`` of integers, a window at a time, on its thread pool;
    without it, or for any other iterable, ``rad`` computes them one at a time (#439).
    """
    out = array("Q")
    if not readable(seq):
        out.extend(map(rad, seq))
        return memoryview(out).toreadonly()
    if type(seq) in BUFFERS:
        for start in range(0, len(seq), _BUFFER_WINDOW):
            terms: list[int] = seq[start : start + _BUFFER_WINDOW].tolist()  # type: ignore[attr-defined]
            out.frombytes(rad_sequence_buffer(terms).cast("B"))
        return memoryview(out).toreadonly()
    # As native_windows: the length is read again after each term that rad computes, which
    # may run code of the caller's objects.
    index = 0
    while index < (length := len(seq)):
        count = min(_BUFFER_WINDOW, length - index)
        window: list[int] | None = _backend.call_native("rad_window", seq, index, count)
        if window is None:
            break  # the kernel refused the arguments: rad takes the rest
        out.extend(window)
        index += len(window)
        if len(window) < count and index < len(seq):
            out.append(rad(seq[index]))  # the kernel stopped before a term it does not take
            index += 1
    while index < len(seq):
        out.append(rad(seq[index]))
        index += 1
    return memoryview(out).toreadonly()


def _first_primes(count: int) -> list[int]:
    """Return the first ``count`` primes (self-contained for zero circular imports)."""
    primes: list[int] = []
    cand = 2
    while len(primes) < count:
        is_p = True
        for p in primes:
            if p * p > cand:
                break
            if cand % p == 0:
                is_p = False
                break
        if is_p:
            primes.append(cand)
        cand += 1 if cand == 2 else 2
    return primes


# Carry-free radical embedding Phi_b & Cantor-set prime splitting (Leon splitting / Escision de Leon).
def radical_embed_digits(
    n: int,
    *,
    base: int = 10,
    min_primes: int | None = None,
) -> str:
    """Return exact carry-free base-``base`` fractional digits of ``Phi_b(n)``.

    For each prime ``p_j`` dividing ``n``, places the base-``base`` digits of
    ``p_j`` in the band ``[S_{j-1}+1, S_j]`` and fills non-dividing bands with
    zeros. Trailing zeros past the largest prime divisor are omitted unless
    ``min_primes`` pads to at least ``min_primes`` prime bands.
    """
    if n < 1:
        raise ValueError("n must be >= 1")
    if not (2 <= base <= 36):
        raise ValueError("base must be between 2 and 36")
    if is_u64(n) and is_base(base) and (min_primes is None or is_u64(min_primes)):
        digits: str | None = _backend.call_native("radical_embed_digits", n, base, min_primes or 0)
        if digits is not None:
            return digits

    # Factor n into its distinct prime support.
    support: set[int] = set()
    rem = n
    if rem % 2 == 0:
        support.add(2)
        while rem % 2 == 0:
            rem //= 2
    d = 3
    while d * d <= rem:
        if rem % d == 0:
            support.add(d)
            while rem % d == 0:
                rem //= d
        d += 2
    if rem > 1:
        support.add(rem)

    max_p = max(support) if support else 0
    primes: list[int] = []
    cand = 2
    while (primes[-1] if primes else 0) < max_p or (
        min_primes is not None and len(primes) < min_primes
    ):
        is_p = True
        for p in primes:
            if p * p > cand:
                break
            if cand % p == 0:
                is_p = False
                break
        if is_p:
            primes.append(cand)
        cand += 1 if cand == 2 else 2

    parts: list[str] = []
    for p in primes:
        s = format_in_base(p, base)
        if p in support:
            parts.append(s)
        else:
            parts.append("0" * len(s))
    return "".join(parts) if parts else "0"


def staircase_digits(
    seq: Iterable[int],
    *,
    terms: int = 32,
    base: int = 10,
) -> str:
    """Return exact base-``base`` fractional digits of ``L_b^A = sum_{j=1}^terms b^{-S_j^A}``.

    Places a ``1`` at each cumulative base-``base`` digit boundary ``S_j^A``
    and ``0`` elsewhere (carry-free since ``L_j^A >= 1``).
    """
    if terms < 0:
        raise ValueError("terms must be non-negative")
    if not (2 <= base <= 36):
        raise ValueError("base must be between 2 and 36")
    if readable(seq) and is_u64(terms) and is_base(base):
        digits: str | None = _backend.call_native(
            "staircase_digits", reachable(seq, terms), terms, base
        )
        if digits is not None:
            return digits
    parts: list[str] = []
    for idx, val in enumerate(seq):
        if idx >= terms:
            break
        if val < 1:
            raise ValueError(f"staircase_digits requires positive integers; got {val}")
        length = len(format_in_base(val, base))
        parts.append("0" * (length - 1) + "1")
    return "".join(parts) if parts else "0"


def engel_dual_fraction(seq: Iterable[int], *, terms: int = 16) -> Fraction:
    """Return exact partial sum ``Psi_T(A) = sum_{k=1}^terms 1 / (a_1 * ... * a_k)``."""
    if terms < 0:
        raise ValueError("terms must be non-negative")
    num = 0
    den = 1
    for idx, a in enumerate(seq):
        if idx >= terms:
            break
        if a < 1:
            raise ValueError(f"engel_dual_fraction requires positive integers; got {a}")
        den *= a
        num = num * a + 1
    return Fraction(num, den)


def engel_dual_digits(seq: Iterable[int], *, terms: int = 16, digits: int = 60) -> str:
    """Return ``digits`` truncated base-10 fractional digits of ``Psi_T(A)``."""
    if digits < 0:
        raise ValueError("digits must be non-negative")
    f = engel_dual_fraction(seq, terms=terms)
    scaled = (f.numerator * (10**digits)) // f.denominator
    s = str(scaled)
    if len(s) < digits:
        s = "0" * (digits - len(s)) + s
    return s[-digits:] if digits > 0 else ""
