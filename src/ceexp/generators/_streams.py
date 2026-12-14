"""Iteration over the native streams of contract version 8 (``docs/native/contract.md``).

A native stream hands out the terms of one ``ceexp.generators`` sequence a batch at a
time. When it refuses a batch, the iteration goes on with the Python generator of the
same sequence, past the terms already yielded, so the caller sees one sequence.
"""

from __future__ import annotations

from collections.abc import Callable, Iterator
from itertools import islice
from typing import Any, TypeVar

from ceexp import _backend

__all__ = [
    "PRIME_STREAM_MIN_LIMIT",
    "SEMIPRIME_STREAM_MIN_LIMIT",
    "U64_MAX",
    "is_u64",
    "native_terms",
]

T = TypeVar("T")

# Largest limit or base that a native stream takes (an unsigned 64-bit integer).
U64_MAX = (1 << 64) - 1

# Terms asked for in the first batch of a stream. Each later batch asks for twice as
# many, up to _LAST_BATCH. A caller that takes a few terms then pays for at most 64,
# and one that takes many pays the fixed cost of a call (about 0.2 microseconds) once
# per 65,536 terms; the last batch overshoots what the caller takes by at most as
# many terms, which bounds the memory of a batch.
_FIRST_BATCH = 64
_LAST_BATCH = 1 << 16

# The smallest limits at which the primes (also those of Z[1/b]) and the semiprimes
# (also those of Z[1/b]) come from a stream. With limit 2 for the primes and 4 or 5 for
# the semiprimes, the Python generators return in 0.8 to 2.1 microseconds and a stream
# took 1.1 to 2.4 times as long; from 3 and 6 on the streams were at least as fast
# (contract version 8, Speed). The other k-almost primes come from a stream from their
# first term, 2**k, on: their Python sieve is slower from the start.
PRIME_STREAM_MIN_LIMIT = 3
SEMIPRIME_STREAM_MIN_LIMIT = 6


def is_u64(value: object) -> bool:
    """Whether ``value`` is an ``int`` (not a ``bool``) in ``[0, 2**64 - 1]``."""
    return type(value) is int and 0 <= value <= U64_MAX


def native_terms(stream: Any, python: Callable[[], Iterator[T]]) -> Iterator[T]:
    """Yield the terms of the native ``stream``, a batch at a time.

    ``python`` builds the Python generator of the same sequence. If the stream refuses
    a batch, the terms that follow the ones already yielded come from it.
    """
    # Each term is yielded on its own, never with ``yield from`` over a list or an
    # ``islice``, which have no ``send``: a value sent into the generator is then
    # ignored, as by the Python generators.
    yielded = 0
    size = _FIRST_BATCH
    while True:
        try:
            batch: list[T] = stream.next_batch(size)
        except _backend.NATIVE_ERRORS:
            for term in islice(python(), yielded, None):
                yield term
            return
        for term in batch:
            yield term
        if len(batch) < size:
            return  # a stream returns a short batch only once it has ended
        yielded += len(batch)
        size = min(2 * size, _LAST_BATCH)
