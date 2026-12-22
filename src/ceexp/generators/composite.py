"""Constructive priority-queue generators for multiplicative record sequences.

Instead of linear sieving, symmetric multiplicative record families — Highly
Composite Numbers (HCN), coprime-to-b HCNs (Z[1/b]-HCN), and tau_r-records
(Highly r-Almost-Prime-Divisible numbers, including antisemiprimes for r = 2)
— are generated directly by traversing the non-increasing exponent DAG
``e_0 >= e_1 >= ... >= e_{k-1} >= 1`` in ascending order of ``n`` using a
binary min-heap (``heapq``).

This generates records up to 10^18+ in milliseconds with pure Python integers.
The records of tau_1 and tau_2 skip the heap: they are enumerated directly from
the primorials of the allowed primes (``_direct_tau_records``).
"""

from __future__ import annotations

from collections.abc import Callable, Iterator
from dataclasses import dataclass
from functools import cache, partial
import heapq
from itertools import islice
from math import gcd

from ceexp import _backend
from ceexp.generators.primes import _python_primes, _small_primes, iter_primes

__all__ = [
    "MultiplicativeRecord",
    "divisor_count_from_exponents",
    "iter_coprime_hcns",
    "iter_hcns",
    "iter_multiplicative_records",
    "iter_tau_r_records",
    "tau_r_from_exponents",
]


@dataclass(frozen=True, slots=True)
class MultiplicativeRecord:
    """A strict record of a symmetric multiplicative score function."""

    value: int
    score: int
    exponents: tuple[int, ...]
    primes: tuple[int, ...]

    def factorization_dict(self) -> dict[int, int]:
        """Return ``{p: e}`` for the record's prime factorization."""
        return dict(zip(self.primes, self.exponents, strict=True))


def divisor_count_from_exponents(exponents: tuple[int, ...]) -> int:
    """Return tau(n) = prod (e_i + 1) from prime exponents."""
    prod = 1
    for e in exponents:
        prod *= e + 1
    return prod


def tau_r_from_exponents(exponents: tuple[int, ...], r: int) -> int:
    """Return tau_r(n) = #{d | n : Omega(d) = r} via exact truncated polynomial DP.

    Equals the coefficient ``[x^r] prod_i (1 + x + ... + x^{e_i})``.
    For r = 2 (antisemiprimes), this equals ``C(omega(n), 2) + #{i : e_i >= 2}``.
    """
    if r < 0:
        raise ValueError("r must be >= 0")
    if r == 0:
        return 1
    if r == 1:
        return len(exponents)
    if r == 2:
        w = len(exponents)
        s2 = sum(1 for e in exponents if e >= 2)
        return (w * (w - 1)) // 2 + s2
    dp = [0] * (r + 1)
    dp[0] = 1
    for e in exponents:
        cap = e if e < r else r
        # Prefix-sum convolution with 1 + x + ... + x^cap in O(r).
        new_dp = [0] * (r + 1)
        window = 0
        for j in range(r + 1):
            window += dp[j]
            if j > cap:
                window -= dp[j - cap - 1]
            new_dp[j] = window
        dp = new_dp
    return dp[r]


def iter_multiplicative_records(
    score_fn: Callable[[tuple[int, ...]], int],
    *,
    limit: int | None = None,
    max_exp: int | None = None,
    coprime_to: int | None = None,
    include_one: bool = False,
) -> Iterator[MultiplicativeRecord]:
    """Meta-generator for strict records of any symmetric exponent score function.

    Because ``score_fn(exponents)`` is invariant under permuting primes, every
    minimal-``n`` record necessarily assigns non-increasing exponents
    ``e_0 >= e_1 >= ... >= e_{k-1} >= 1`` to the smallest allowed primes.
    """
    if max_exp is not None and max_exp < 1:
        raise ValueError("max_exp must be >= 1")
    if coprime_to is not None and coprime_to < 1:
        raise ValueError("coprime_to must be >= 1")

    # Lazy list of allowed primes (all primes, or primes not dividing coprime_to).
    prime_stream = iter_primes()
    allowed_primes: list[int] = []

    def _prime_at(idx: int) -> int:
        while len(allowed_primes) <= idx:
            p = next(prime_stream)
            if coprime_to is None or gcd(p, coprime_to) == 1:
                allowed_primes.append(p)
        return allowed_primes[idx]

    best_score = -1
    if include_one:
        if limit is None or 1 <= limit:
            s0 = score_fn(())
            best_score = s0
            yield MultiplicativeRecord(value=1, score=s0, exponents=(), primes=())
    else:
        best_score = score_fn(())

    p0 = _prime_at(0)
    if limit is not None and p0 > limit:
        return

    heap: list[tuple[int, tuple[int, ...]]] = [(p0, (1,))]
    seen: set[int] = {p0}

    while heap:
        n, exps = heapq.heappop(heap)
        if limit is not None and n > limit:
            return

        sc = score_fn(exps)
        if sc > best_score:
            best_score = sc
            k = len(exps)
            yield MultiplicativeRecord(
                value=n,
                score=sc,
                exponents=exps,
                primes=tuple(allowed_primes[:k]),
            )

        k = len(exps)
        # Child 1: append next allowed prime with exponent 1.
        p_next = _prime_at(k)
        cand = n * p_next
        if (limit is None or cand <= limit) and cand not in seen:
            seen.add(cand)
            heapq.heappush(heap, (cand, exps + (1,)))

        # Child 2: increment e_i where non-increasing constraint (and max_exp) holds.
        for i in range(k):
            e_i = exps[i]
            if max_exp is not None and e_i >= max_exp:
                continue
            if i == 0 or e_i < exps[i - 1]:
                cand = n * allowed_primes[i]
                if (limit is None or cand <= limit) and cand not in seen:
                    seen.add(cand)
                    new_exps = exps[:i] + (e_i + 1,) + exps[i + 1 :]
                    heapq.heappush(heap, (cand, new_exps))


# The Rust record streams of ceexp-core (contract version 13) walk the heap of
# iter_multiplicative_records for the scores tau and tau_r (iter_hcns, iter_coprime_hcns,
# iter_tau_r_records for r >= 3) when the Rust backend is active, one record per call, with
# the same children, the same seen set and the same records. They take limits of any size, and
# max_exp, r and coprime_to as unsigned machine integers; for other arguments, and for the
# arguments that iter_multiplicative_records rejects, the Python generator runs instead.
# A stream that cannot go on (a score past 2**64) hands over to the Python generator,
# which skips the records already yielded. A custom score_fn always runs in Python.


def _score_records(
    r: int | None,
    *,
    limit: int | None,
    max_exp: int | None,
    coprime_to: int | None,
    include_one: bool,
) -> Iterator[MultiplicativeRecord]:
    """Records of tau (``r`` None) or of tau_r, from the native stream when it runs."""
    score_fn: Callable[[tuple[int, ...]], int] = (
        divisor_count_from_exponents if r is None else partial(tau_r_from_exponents, r=r)
    )

    def python() -> Iterator[MultiplicativeRecord]:
        return iter_multiplicative_records(
            score_fn,
            limit=limit,
            max_exp=max_exp,
            coprime_to=coprime_to,
            include_one=include_one,
        )

    stream = _backend.call_native(
        "record_stream", r, limit, max_exp, coprime_to, include_one
    )
    if stream is None:
        yield from python()
        return
    yielded = 0
    while True:
        try:
            record = stream.next_record()
        except _backend.NATIVE_ERRORS:
            # One yield per record, never ``yield from`` an islice (see native_terms).
            for item in islice(python(), yielded, None):
                yield item
            return
        if record is None:
            return
        value, score, exponents, primes = record
        yield MultiplicativeRecord(
            value=value,
            score=score,
            exponents=tuple(exponents),
            primes=tuple(primes),
        )
        yielded += 1


def iter_hcns(*, limit: int | None = None, include_one: bool = True) -> Iterator[int]:
    """Yield Highly Composite Numbers (antiprimes): ``1, 2, 4, 6, 12, 24, 36, ...``."""
    for rec in _score_records(
        None,
        limit=limit,
        max_exp=None,
        coprime_to=None,
        include_one=include_one,
    ):
        yield rec.value


# Coprime-to-b highly composite numbers, Z[1/b]-HCN (antiprimos decimales, for b = 10).
def iter_coprime_hcns(
    base: int = 10, *, limit: int | None = None, include_one: bool = True
) -> Iterator[int]:
    """Yield coprime-to-``base`` HCNs (Z[1/base] antiprimes).

    For ``base=10``: ``1, 3, 9, 21, 63, 189, 441, 567, 693, 2079, ...``.
    """
    for rec in _score_records(
        None,
        limit=limit,
        max_exp=None,
        coprime_to=base,
        include_one=include_one,
    ):
        yield rec.value


# Highly r-almost-prime-divisible numbers / tau_r-records & Double-Primorial Theorem
# (Parra records & Parra Double-Primorial / Records de Parra y Doble-Primorial de Parra).
def iter_tau_r_records(
    r: int = 2,
    *,
    limit: int | None = None,
    coprime_to: int | None = None,
) -> Iterator[MultiplicativeRecord]:
    """Yield strict records of ``tau_r(n) = #{d | n : Omega(d) = r}``.

    By the (r+1)-free theorem, every record satisfies ``v_p(n) <= r``, so
    ``max_exp=r`` is exact. For ``r=2`` (antisemiprimes), yields::

        4, 12, 30, 60, 180, 210, 420, 1260, 2310, 4620, 13860, 30030, ...
    """
    if r < 1:
        raise ValueError("r must be >= 1")
    if (
        type(r) is int
        and r <= 2
        and (limit is None or type(limit) is int)
        and (coprime_to is None or (type(coprime_to) is int and coprime_to >= 1))
    ):
        yield from _direct_tau_records(r, limit, coprime_to)
        return
    yield from _score_records(
        r,
        limit=limit,
        max_exp=r,
        coprime_to=coprime_to,
        include_one=False,
    )


# The records of tau_1 and tau_2 by direct enumeration (#428).
# Let q_1 < q_2 < ... be the allowed primes (those coprime to coprime_to) and
# P_k = q_1 * ... * q_k, P_0 = 1. An n with k distinct allowed primes, j of them with
# exponent >= 2, has tau_1(n) = k and tau_2(n) = C(k, 2) + j, and the least integer of that
# shape is P_k * P_j (rearrangement: the largest exponents on the smallest primes, cut at 2).
# For r = 2, when P_j >= q_{k+1} the smaller P_{k+1} = P_k * q_{k+1} already has the score
# C(k + 1, 2) >= C(k, 2) + j: Double-Primorial Theorem (Parra Double-Primorial), Paper 16
# (thm:double-primorial), here over the allowed primes. So every n is matched by a candidate
# P_k * P_j <= n, 0 <= j <= k, P_j < q_{k+1}, of at least its score, and the records are
# exactly the candidates that beat every earlier one. The candidates ascend without sorting:
# block k lies in [P_k, P_{k+1}) and is ordered by j. For r = 1 they are the P_k, each a
# record. There is no heap and no seen set, and the work per record is O(k), that of
# building its tuples.
#
# The allowed primes come from two tables, each sieved once per process when a call first
# needs it: the 18 primes below 64 (about 4 us) and the 309 primes below 2,048 (about 60 us).
# A call that needs no allowed prime above 61, as one without coprime_to whose records stay
# below P_18 > 10**23, builds only the first, so even the first call of a process costs less
# than one of the native record stream. The 1,389 records of tau_2 below 10**800 hold at most
# 290 primes, and P_309 exceeds 10**860: the second table covers them. Past it, the Python
# sieve of iter_primes takes over with a window of 256 odd numbers.
_RECORD_PRIME_TABLES = (64, 2_048)
_RECORD_PRIME_WINDOW = 256


@cache
def _record_primes(bound: int) -> tuple[int, ...]:
    """The primes below ``bound``, sieved once per process."""
    return tuple(_small_primes(bound - 1))


def _direct_tau_records(
    r: int, limit: int | None, coprime_to: int | None
) -> Iterator[MultiplicativeRecord]:
    """Strict records of tau_1 (``r`` 1) or tau_2 (``r`` 2) from the primorials."""
    bounds = iter(_RECORD_PRIME_TABLES)
    table = _record_primes(next(bounds))
    primes: Iterator[int] = iter(table)
    allowed: list[int] = []

    def allowed_prime(idx: int) -> int:
        nonlocal primes, table
        while len(allowed) <= idx:
            p = next(primes, 0)
            if p == 0:
                # Past a table: the next table, then the Python sieve, from the first prime
                # above it (each table extends the one before).
                bound = next(bounds, None)
                if bound is None:
                    primes = islice(_python_primes(None, _RECORD_PRIME_WINDOW), len(table), None)
                else:
                    larger = _record_primes(bound)
                    primes = islice(larger, len(table), None)
                    table = larger
                continue
            if coprime_to is None or gcd(p, coprime_to) == 1:
                allowed.append(p)
        return allowed[idx]

    primorials = [1]  # P_0, P_1, ..., P_k
    support: tuple[int, ...] = ()  # q_1, ..., q_k
    # The exponents (2,) * j + (1,) * (k - j) of P_k * P_j are the slice
    # shapes[width - j : width - j + k] of shapes = (2,) * width + (1,) * width, k <= width.
    width = 0
    shapes: tuple[int, ...] = ()
    best = 0  # tau_r(1)
    k = 0
    while True:
        q = allowed_prime(k)
        p_k = primorials[k] * q
        k += 1
        if limit is not None and p_k > limit:
            return
        primorials.append(p_k)
        support += (q,)
        if k > width:
            width = 2 * k
            shapes = (2,) * width + (1,) * width
        if r == 1:
            yield MultiplicativeRecord(p_k, k, shapes[width : width + k], support)
            continue
        q_next = allowed_prime(k)
        pairs = (k * (k - 1)) // 2
        j = 0
        while j <= k and primorials[j] < q_next:
            if pairs + j > best:
                value = p_k * primorials[j]
                if limit is not None and value > limit:
                    return
                best = pairs + j
                yield MultiplicativeRecord(value, best, shapes[width - j : width - j + k], support)
            j += 1
