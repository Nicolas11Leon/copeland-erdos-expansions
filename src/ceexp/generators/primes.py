"""High-throughput segmented sieves and prime-family lazy generators.

All generators are pure Python (zero dependencies), strictly integer-based,
and stream arbitrarily far in O(sqrt(N)) working memory via segmented
``bytearray`` slice sieving.
"""

from __future__ import annotations

from collections.abc import Iterator
from math import isqrt

from ceexp import _backend
from ceexp.generators._streams import (
    PRIME_STREAM_MIN_LIMIT,
    SEMIPRIME_STREAM_MIN_LIMIT,
    is_u64,
    native_terms,
)

__all__ = [
    "iter_k_almost_primes",
    "iter_primes",
    "iter_primorials",
    "iter_semiprimes",
]

# Default segment size (65,536 odds = 131,072 integers per block; fits in L1/L2 cache).
_DEFAULT_SEGMENT_SIZE = 1 << 16

# The first window of the Python sieve, and its first segment, hold this many odd numbers
# (or segment_size, if smaller), and each later segment twice as many as the one before,
# up to segment_size (#430). A stream that takes its first 97 primes sieves only the 512
# integers of its first window, where 4.1.0 first sieved every integer below segment_size
# (65,536 by default), and a long sweep reaches full segments of the default size after
# eight doublings. benchmarks/bench_prime_window.py compares first windows of 64, 256,
# 1,024 and 65,536 odd numbers.
_FIRST_SEGMENT_SIZE = 1 << 8

# The Rust streams of ceexp-core (contract version 14) yield the primes and the k-almost
# primes (2 <= k <= 63) of this module, a batch at a time, when the Rust backend is
# active and the limit is None or an int up to 2**64 - 1 from 3 for the primes, 6 for
# the semiprimes and the first term, 2**k, for the other k-almost primes (below these
# limits Python returns sooner than a stream; see _streams). They yield the same
# integers in the same order; segment_size, once valid, changes only the speed of the
# Python sieves. A stream that cannot go on (past 2**64) hands over to the Python
# generator, which skips the terms already yielded.


def _small_primes(limit: int) -> list[int]:
    """Fast bytearray sieve of odd primes up to ``limit`` (including 2)."""
    if limit < 2:
        return []
    if limit == 2:
        return [2]
    # Index i represents odd integer 2*i + 1.
    size = (limit - 1) // 2 + 1
    sieve = bytearray(b"\x01") * size
    sieve[0] = 0  # 1 is not prime
    root = isqrt(limit)
    for i in range(1, (root - 1) // 2 + 1):
        if sieve[i]:
            p = 2 * i + 1
            start = (p * p - 1) // 2
            sieve[start::p] = b"\x00" * (((size - 1 - start) // p) + 1)
    primes = [2]
    primes.extend(2 * i + 1 for i, is_p in enumerate(sieve) if is_p)
    return primes


def iter_primes(
    *, limit: int | None = None, segment_size: int = _DEFAULT_SEGMENT_SIZE
) -> Iterator[int]:
    """Yield all prime numbers in ascending order using a segmented odd sieve.

    If ``limit`` is provided, stops once primes exceed ``limit``.
    """
    if (
        (limit is None or (is_u64(limit) and limit >= PRIME_STREAM_MIN_LIMIT))
        and type(segment_size) is int
        and segment_size >= 64
    ):
        stream = _backend.call_native("prime_stream", limit, None)
        if stream is not None:
            yield from native_terms(stream, lambda: _python_primes(limit, segment_size))
            return
    yield from _python_primes(limit, segment_size)


def _python_primes(limit: int | None, segment_size: int) -> Iterator[int]:
    """The Python sieve of ``iter_primes``."""
    if limit is not None and limit < 2:
        return
    if segment_size < 64:
        raise ValueError("segment_size must be >= 64")

    # Small bootstrap window handles tiny limits with zero overhead.
    if limit is not None and limit <= 2 * segment_size:
        yield from _small_primes(limit)
        return

    # The sieving primes beyond the first window come from the loop below, which extends
    # them as the segments grow, so a bounded stream starts as soon as an unbounded one.
    first = min(_FIRST_SEGMENT_SIZE, segment_size)
    base_limit = 2 * first
    base_primes = _small_primes(base_limit)
    for p in base_primes:
        if limit is not None and p > limit:
            return
        yield p

    # Maintain odd primes needed to sieve up to current segment high.
    odd_primes: list[int] = [p for p in base_primes if p > 2]
    sieved_prime_bound = base_limit

    low = base_limit + 1
    if low % 2 == 0:
        low += 1  # Always start on an odd integer.

    span = 2 * first
    while True:
        high = low + span - 2
        if limit is not None and high > limit:
            high = limit
        if low > high:
            return

        need_root = isqrt(high)
        if need_root > sieved_prime_bound:
            # Extend base odd primes dynamically for unbounded streaming.
            new_bound = max(need_root + 1, sieved_prime_bound * 2)
            odd_primes = [p for p in _small_primes(new_bound) if p > 2]
            sieved_prime_bound = new_bound

        seg_len = (high - low) // 2 + 1
        seg = bytearray(b"\x01") * seg_len
        for p in odd_primes:
            p2 = p * p
            if p2 > high:
                break
            # First odd multiple of p >= max(p^2, low).
            start = p2 if p2 >= low else ((low + p - 1) // p) * p
            if start % 2 == 0:
                start += p
            if start <= high:
                idx = (start - low) // 2
                seg[idx::p] = b"\x00" * (((seg_len - 1 - idx) // p) + 1)

        for i, is_p in enumerate(seg):
            if is_p:
                yield low + 2 * i

        if limit is not None and high >= limit:
            return
        low = high + 1
        if low % 2 == 0:
            low += 1
        span = min(2 * span, 2 * segment_size)


def iter_primorials(*, coprime_to: int | None = None) -> Iterator[int]:
    """Yield primorials ``p_1# = 2, 6, 30, 210, ...`` (or coprime-to-b primorials)."""
    if coprime_to is not None and coprime_to < 1:
        raise ValueError("coprime_to must be >= 1")
    prod = 1
    for p in iter_primes():
        if coprime_to is not None and coprime_to % p == 0:
            continue
        prod *= p
        yield prod


def iter_k_almost_primes(
    k: int, *, limit: int | None = None, segment_size: int = 1 << 15
) -> Iterator[int]:
    """Yield integers with exactly ``k`` prime factors counted with multiplicity (Omega(n) = k).

    Uses a segmented prime-power counting sieve in O(N log log N) time and
    O(segment_size + sqrt(N)) memory.
    """
    if (
        type(k) is int
        and 2 <= k <= 63
        and (limit is None or (is_u64(limit) and limit >= 1 << k))
        and type(segment_size) is int
        and segment_size >= 1
    ):
        stream = _backend.call_native("almost_prime_stream", k, limit, None)
        if stream is not None:
            yield from native_terms(
                stream, lambda: _python_k_almost_primes(k, limit, segment_size)
            )
            return
    yield from _python_k_almost_primes(k, limit, segment_size)


def _python_k_almost_primes(
    k: int, limit: int | None, segment_size: int
) -> Iterator[int]:
    """The Python sieve of ``iter_k_almost_primes``."""
    if k < 1:
        raise ValueError("k must be >= 1")
    if k == 1:
        yield from iter_primes(limit=limit)
        return
    start_val = 1 << k  # 2^k is the smallest k-almost prime.
    if limit is not None and limit < start_val:
        return

    low = start_val
    prime_bound = 256
    primes = _small_primes(prime_bound)

    while True:
        high = low + segment_size - 1
        if limit is not None and high > limit:
            high = limit
        if low > high:
            return

        need_root = isqrt(high)
        if need_root > prime_bound:
            prime_bound = max(need_root + 1, prime_bound * 2)
            primes = _small_primes(prime_bound)

        seg_len = high - low + 1
        omega = bytearray(seg_len)
        rem = list(range(low, high + 1))

        # Fast-path p = 2 using trailing-zero count (no modulo loop).
        first2 = (2 - (low & 1)) & 1
        for idx in range(first2, seg_len, 2):
            val = rem[idx]
            tz = (val & -val).bit_length() - 1
            rem[idx] = val >> tz
            omega[idx] = tz if tz <= k + 1 else k + 1

        for p in primes[1:]:
            if p > need_root:
                break
            first = ((low + p - 1) // p) * p
            for idx in range(first - low, seg_len, p):
                cnt = omega[idx]
                if cnt > k:
                    continue
                val = rem[idx] // p
                cnt += 1
                while val % p == 0:
                    val //= p
                    cnt += 1
                rem[idx] = val
                omega[idx] = cnt if cnt <= k + 1 else k + 1

        for idx in range(seg_len):
            cnt = omega[idx]
            if rem[idx] > 1:
                cnt += 1
            if cnt == k:
                yield low + idx

        if limit is not None and high >= limit:
            return
        low = high + 1


def iter_semiprimes(*, limit: int | None = None) -> Iterator[int]:
    """Yield semiprimes ``4, 6, 9, 10, 14, 15, ...`` (Omega(n) = 2)."""
    if limit is None or (is_u64(limit) and limit >= SEMIPRIME_STREAM_MIN_LIMIT):
        stream = _backend.call_native("almost_prime_stream", 2, limit, None)
        if stream is not None:
            yield from native_terms(stream, lambda: _python_semiprimes(limit))
            return
    yield from _python_semiprimes(limit)


def _python_semiprimes(limit: int | None) -> Iterator[int]:
    """The Python sieves of ``iter_semiprimes``."""
    if limit is not None and limit < 4:
        return
    # Fast path for bounded limits <= 2_000_000: mark exact p*q products directly
    # (one operation per semiprime, zero wasted divisions on Omega(n) >= 3).
    if limit is not None and limit <= 2_000_000:
        primes = _small_primes(limit // 2)
        root = isqrt(limit)
        marks = bytearray(limit + 1)
        for i, p in enumerate(primes):
            if p > root:
                break
            max_q = limit // p
            for q in primes[i:]:
                if q > max_q:
                    break
                marks[p * q] = 1
        for n in range(4, limit + 1):
            if marks[n]:
                yield n
        return
    yield from _python_k_almost_primes(2, limit, 1 << 15)
