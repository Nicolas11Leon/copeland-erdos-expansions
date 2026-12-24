"""Decimal-ring Z[1/b] irreducibles, semiprimes, and finite-level D_k generators.

In the localized ring Z[1/b], every prime factor of ``b`` is a unit (for b=10,
2 and 5 are units). The irreducibles of Z[1/b] up to associates are therefore
the rational primes ``p`` with ``gcd(p, b) == 1``.
"""

from __future__ import annotations

# Bounded-precision base-b irreducibles D_k^(b), Z[1/b] primes & rq survival dichotomy
# (Nicolian primes & Nicolian survival dichotomy / Primos Nicolianos y Dicotomia Nicoliana de Supervivencia).
# Exact infinite coalescence C_b <-> Z_b & finite pseudo-coalescence (Leon coalescence / Coalescencia de Leon).
from collections.abc import Iterator
from math import gcd

from ceexp import _backend
from ceexp.generators._streams import (
    PRIME_STREAM_MIN_LIMIT,
    SEMIPRIME_STREAM_MIN_LIMIT,
    is_u64,
    native_terms,
)
from ceexp.generators.primes import iter_primes, iter_semiprimes

__all__ = [
    "decimal_cross_level_uncovered",
    "decimal_level_irreducibles",
    "iter_z_inv_b_primes",
    "iter_z_inv_b_semiprimes",
]

# The Rust streams and kernels of ceexp-core (contract version 14) yield the Z[1/b] primes
# and semiprimes and return the D_k irreducibles and uncovered numerators of this module
# when the Rust backend is active and base and limit are ints below 2**64 (limits below
# 3 for the primes and 6 for the semiprimes stay in Python, which returns sooner than a
# stream; see _streams). They give the same integers in the same order. They refuse the
# arguments that this module rejects; the Python code then runs and raises its own
# error. A stream that cannot go on (past 2**64) hands over to the Python generator,
# which skips the terms already yielded.


# Irreducibles of Z[1/b] (primos nicolianos, for b = 10).
def iter_z_inv_b_primes(
    base: int = 10, *, limit: int | None = None
) -> Iterator[int]:
    """Yield primes ``p`` coprime to ``base`` (irreducibles of Z[1/base]).

    For ``base=10``: ``3, 7, 11, 13, 17, 19, 23, 29, 31, ...``.
    """
    if base < 2:
        raise ValueError("base must be >= 2")
    if is_u64(base) and (limit is None or (is_u64(limit) and limit >= PRIME_STREAM_MIN_LIMIT)):
        stream = _backend.call_native("prime_stream", limit, base)
        if stream is not None:
            yield from native_terms(stream, lambda: _python_z_inv_b_primes(base, limit))
            return
    # The loop of _python_z_inv_b_primes, written out: delegating to it would put one more
    # generator between each prime and the caller, about 2 % of the time of the loop (#264).
    for p in iter_primes(limit=limit):
        if gcd(p, base) == 1:
            yield p


def _python_z_inv_b_primes(base: int, limit: int | None) -> Iterator[int]:
    """The Python filter of ``iter_z_inv_b_primes``, for the hand-over of a stream."""
    for p in iter_primes(limit=limit):
        if gcd(p, base) == 1:
            yield p


def iter_z_inv_b_semiprimes(
    base: int = 10, *, limit: int | None = None
) -> Iterator[int]:
    """Yield semiprimes ``n = p * q`` coprime to ``base`` (Z[1/base] semiprimes).

    For ``base=10``: ``9, 21, 33, 39, 49, 51, 57, 69, 77, ...``.
    """
    if base < 2:
        raise ValueError("base must be >= 2")
    if is_u64(base) and (
        limit is None or (is_u64(limit) and limit >= SEMIPRIME_STREAM_MIN_LIMIT)
    ):
        stream = _backend.call_native("almost_prime_stream", 2, limit, base)
        if stream is not None:
            yield from native_terms(
                stream, lambda: _python_z_inv_b_semiprimes(base, limit)
            )
            return
    # The loop of _python_z_inv_b_semiprimes, written out, as in iter_z_inv_b_primes.
    for n in iter_semiprimes(limit=limit):
        if gcd(n, base) == 1:
            yield n


def _python_z_inv_b_semiprimes(base: int, limit: int | None) -> Iterator[int]:
    """The Python filter of ``iter_z_inv_b_semiprimes``, for the hand-over of a stream."""
    for n in iter_semiprimes(limit=limit):
        if gcd(n, base) == 1:
            yield n


# Irreducibles of the bounded decimal level D_k (primos nicolianos, for base 10).
def decimal_level_irreducibles(k: int, *, base: int = 10) -> list[int]:
    """Return numerators ``m in [1, base^k - 1]`` irreducible in ``D_k x D_k``.

    A level-k decimal ``x = m * base^(-k) in (0, 1)`` is reducible inside
    ``D_k`` iff ``x = (a * base^(-k)) * (c * base^(-k))`` for some
    ``1 <= a, c < base^k``, equivalently ``m * base^k = a * c``.
    This function returns all ``m`` for which no such factorization exists.
    """
    native: list[int] | None = _backend.call_native("decimal_level_irreducibles", k, base)
    if native is not None:
        return native
    if k < 1:
        raise ValueError("k must be >= 1")
    if base < 2:
        raise ValueError("base must be >= 2")
    bound = base**k
    reducible = bytearray(bound)
    # Mark all products a * c divisible by bound with quotient < bound.
    for a in range(1, bound):
        step = bound // gcd(a, bound)
        # c must be a multiple of step in [1, bound - 1] with (a * c) // bound < bound.
        for c in range(step, bound, step):
            m = (a * c) // bound
            if 1 <= m < bound:
                reducible[m] = 1
    return [m for m in range(1, bound) if not reducible[m]]


def decimal_cross_level_uncovered(k: int, *, base: int = 10) -> list[int]:
    """Return numerators ``m in [1, base^k - 1]`` not formed by ``D_i x D_{k-i}``.

    For ``k = 2, base = 10``: returns all ``m in 1..99`` that cannot be written
    as ``a * c`` with ``1 <= a, c <= 9`` (i.e., decimals in D_2 not reachable
    as products of two 1-digit decimals from D_1).
    """
    native: list[int] | None = _backend.call_native("decimal_cross_level_uncovered", k, base)
    if native is not None:
        return native
    if k < 2:
        raise ValueError("k must be >= 2")
    if base < 2:
        raise ValueError("base must be >= 2")
    bound = base**k
    covered = bytearray(bound)
    for i in range(1, k // 2 + 1):
        b_left = base**i
        b_right = base ** (k - i)
        for a in range(1, b_left):
            for c in range(1, b_right):
                prod = a * c
                if prod < bound:
                    covered[prod] = 1
    return [m for m in range(1, bound) if not covered[m]]
