"""Decimal-ring Z[1/b] irreducibles, semiprimes, and finite-level D_k generators.

In the localized ring Z[1/b], every prime factor of ``b`` is a unit (for b=10,
2 and 5 are units). The irreducibles of Z[1/b] up to associates are therefore
the rational primes ``p`` with ``gcd(p, b) == 1``.
"""

from __future__ import annotations

# Bounded-precision base-b irreducibles D_k^(b), Z[1/b] primes & rq survival dichotomy
# (Nicolian primes & Nicolian survival dichotomy / Primos Nicolianos y Dicotomia Nicoliana de Supervivencia).
# Exact infinite coalescence C_b <-> Z_b & finite pseudo-coalescence (Leon coalescence / Coalescencia de Leon).
from array import array
from bisect import bisect_right
from collections.abc import Iterator
from dataclasses import dataclass
from fractions import Fraction
from heapq import heappop, heappush
from math import gcd, isqrt

from ceexp import _backend
from ceexp.constant import primes_up_to
from ceexp.generators._streams import (
    PRIME_STREAM_MIN_LIMIT,
    SEMIPRIME_STREAM_MIN_LIMIT,
    is_u64,
    native_terms,
)
from ceexp.generators.primes import iter_primes, iter_semiprimes
from ceexp.residue import _is_prime_mr, _prime_factors

__all__ = [
    "PrimePurityCertificate",
    "certify_prime_purity_thresholds",
    "decimal_cross_level_uncovered",
    "decimal_level_irreducibles",
    "decimal_super_unit_irreducibles",
    "hereditary_irreducible_tree",
    "iter_z_inv_b_primes",
    "iter_z_inv_b_semiprimes",
    "super_unit_wall",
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


# Super-unit irreducibles M_k^(b), their wall W_k(b), the prime-purity thresholds
# theta*(b) and Theta*(b), and the hereditary trees T_k^(b) of Papers 22 to 24 (#446).
# Pure Python on every backend; the factorizations take the prime factors of ceexp.residue,
# which use the kernel prime_factors of ceexp-core when it is present.


def _check_level(k: int, base: int) -> None:
    if type(k) is not int or type(base) is not int:
        raise TypeError("k and base must be ints")
    if k < 1:
        raise ValueError("k must be >= 1")
    if base < 2:
        raise ValueError("base must be >= 2")


def _factor(n: int) -> dict[int, int]:
    """The prime factorization of ``n >= 1``, primes in increasing order."""
    out: dict[int, int] = {}
    for p in sorted(_prime_factors(n)):
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        out[p] = e
    return out


def _smallest_prime_factors(limit: int) -> array[int]:
    """``spf[n]``, the smallest prime factor of every composite ``n <= limit``, and 0 for the
    primes, 0 and 1: each prime ``p <= isqrt(limit)`` marks ``p^2, p^2 + p, ...`` in decreasing
    order of ``p``, so the smallest marks last."""
    spf = array("I", [0]) * (limit + 1)
    for p in reversed(primes_up_to(isqrt(limit))):
        start = p * p
        spf[start::p] = array("I", [p]) * len(range(start, limit + 1, p))
    return spf


def _factor_with(n: int, spf: array[int]) -> dict[int, int]:
    """The prime factorization of ``2 <= n <= len(spf) - 1`` from its smallest prime factors."""
    out: dict[int, int] = {}
    while n > 1:
        p = spf[n] or n
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        out[p] = e
    return out


def _divisors(factors: dict[int, int]) -> list[int]:
    divisors = [1]
    for p, e in factors.items():
        powers = [p**i for i in range(e + 1)]
        divisors = [d * q for d in divisors for q in powers]
    return divisors


def _has_divisor_between(
    factors: dict[int, int],
    level: dict[int, int],
    low: int,
    high: int,
    smooth_cache: dict[tuple[int, ...], list[int]],
) -> bool:
    """Whether ``m * B`` has a divisor ``a`` with ``low < a < high``, for ``m`` and ``B = b^k``
    given by their factorizations (``level``, the primes of ``b`` with exponents ``k e_i``).

    A divisor is ``s t`` with ``s`` dividing ``g B``, where ``g`` is the part of ``m`` on the
    primes of ``b``, and ``t`` dividing the part ``m'`` of ``m`` coprime to ``b``. For each ``t``
    the least ``s`` with ``s t > low`` comes from the sorted divisors of ``g B`` by bisection,
    and it lands below ``high`` exactly when some divisor lies in the interval.
    """
    on_base = tuple(factors.get(p, 0) for p in level)
    smooth = smooth_cache.get(on_base)
    if smooth is None:
        smooth = sorted(_divisors({p: e + extra for (p, e), extra in zip(level.items(), on_base, strict=True)}))
        smooth_cache[on_base] = smooth
    coprime = {p: e for p, e in factors.items() if p not in level}
    for t in _divisors(coprime):
        i = bisect_right(smooth, low // t)
        if i < len(smooth) and smooth[i] * t < high:
            return True
    return False


def super_unit_wall(k: int, *, base: int = 10) -> Fraction:
    """The wall ``W_k(b)``: the largest ratio of consecutive divisors of ``base^k``.

    Above ``W_k(b) * base^k`` the super-unit irreducibles of level ``k`` are exactly the primes
    (Paper 23, Theorem 2.1). With ``base^k = p_1^E_1 ... p_s^E_s`` (``p_1 < ... < p_s``) it is
    ``max_i p_i / (p_1^E_1 ... p_{i-1}^E_{i-1})``, a closed form that enumerates no divisor.
    ``super_unit_wall(1)`` is ``5/2``; ``super_unit_wall(2)`` is 2.
    """
    _check_level(k, base)
    best = Fraction(0)
    below = 1
    for p, e in _factor(base).items():
        best = max(best, Fraction(p, below))
        below *= p ** (e * k)
    return best


def decimal_super_unit_irreducibles(
    k: int, *, base: int = 10, limit: int | None = None, coprime: bool = False
) -> list[int]:
    """Return the super-unit irreducibles ``M_k^(b)``: the numerators ``m`` with
    ``base^k < m <= limit``, ``base`` not dividing ``m``, and no factorization
    ``m * base^k = a * c`` with ``base^k < a, c < m``.

    They are the numerators above 1 of the graded irreducibles of degree ``k``,
    ``N_k^(b) = {m / base^k}`` (Paper 23); below 1, those are the ``m`` of
    :func:`decimal_level_irreducibles` that ``base`` does not divide. Every prime above
    ``base^k`` is one, and above the wall ``W_k(b) * base^k`` (:func:`super_unit_wall`) only the
    primes are: ``limit`` defaults to ``floor(W_k(b) * base^k)``, which holds every composite.
    With ``coprime=True``, only the ``m`` coprime to ``base`` (``M_k^(b),x``). Each ``m`` is
    factored with a sieve of smallest prime factors up to ``limit``, and tested with the
    divisors of ``base^k`` next to its own (the ``b``-smooth predecessor criterion).

    For ``base=10, k=1``: ``11, 12, 13, 14, 15, 16, 17, 19, 23, 25``, whose composites ``12``,
    ``14``, ``15``, ``16`` and ``25 = 5^2`` (the last on the wall ``5/2``) do not all avoid ``base``.
    """
    _check_level(k, base)
    if limit is not None and type(limit) is not int:
        raise TypeError("limit must be an int")
    if type(coprime) is not bool:
        raise TypeError("coprime must be a bool")
    bound = base**k
    level = {p: e * k for p, e in _factor(base).items()}
    if limit is None:
        wall = super_unit_wall(k, base=base)
        limit = wall.numerator * bound // wall.denominator
    if limit <= bound:
        return []
    spf = _smallest_prime_factors(limit)
    cache: dict[tuple[int, ...], list[int]] = {}
    out: list[int] = []
    for m in range(bound + 1, limit + 1):
        if m % base == 0 or (coprime and gcd(m, base) != 1):
            continue
        p = spf[m]
        if p == 0:
            out.append(m)  # a prime above base^k
        elif m // p <= bound and not _has_divisor_between(_factor_with(m, spf), level, bound, m, cache):
            # m / p, its largest proper divisor, above base^k would itself lie between them.
            out.append(m)
    return out


def hereditary_irreducible_tree(
    k: int, *, base: int = 10, nonzero: bool = False, root: int | None = None
) -> list[int]:
    """Return the hereditary tree ``T_k^(b)``: the ``m`` in ``[1, base^k - 1]`` whose every
    prefix of ``j`` base-``base`` digits, ``m // base^(k - j)``, lies in ``D_j^(b)``
    (:func:`decimal_level_irreducibles`) for ``1 <= j <= k`` (Paper 24).

    With ``nonzero=True``, only the ``m`` with no digit 0 (``T_k^(b),nz``). With ``root``, an
    integer of ``r <= k`` digits, only the nodes that begin with its digits: the subtree below
    it, empty when ``root`` is no node of ``T_r^(b)``. The tree grows one level at a time: each
    node of level ``j - 1`` tries the ``base`` digits that can follow it, and a child stays when
    no divisor of ``child * base^j`` lies strictly between them.

    For ``base=10``: ``T_1 = [5, 6, 7, 8, 9]``, and ``T_2`` has 36 nodes.
    """
    _check_level(k, base)
    if type(nonzero) is not bool:
        raise TypeError("nonzero must be a bool")
    if root is not None and type(root) is not int:
        raise TypeError("root must be an int")
    if root is not None and not 1 <= root < base**k:
        raise ValueError("root must have between 1 and k digits")
    factors_of_base = _factor(base)
    # Below 2^22 one sieve of smallest prime factors factors every node; above, each node is
    # factored on its own.
    spf = _smallest_prime_factors(base**k - 1) if base**k <= 1 << 22 else None

    def survivors(candidates: list[int], j: int) -> list[int]:
        bound = base**j
        level = {p: e * j for p, e in factors_of_base.items()}
        cache: dict[tuple[int, ...], list[int]] = {}
        return [
            c
            for c in candidates
            if not _has_divisor_between(
                _factor_with(c, spf) if spf is not None else _factor(c), level, c, bound, cache
            )
        ]

    digits = range(1, base) if nonzero else range(base)
    if root is None:
        first, nodes = 1, survivors(list(range(1, base)), 1)
    else:
        prefixes = [root]
        while prefixes[-1] >= base:
            prefixes.append(prefixes[-1] // base)
        prefixes.reverse()
        if nonzero and any(prefix % base == 0 for prefix in prefixes):
            return []
        if any(not survivors([prefix], j) for j, prefix in enumerate(prefixes, 1)):
            return []
        first, nodes = len(prefixes), [root]
    for j in range(first + 1, k + 1):
        nodes = survivors([base * m + d for m in nodes for d in digits], j)
    return nodes


@dataclass(frozen=True)
class PrimePurityCertificate:
    """The prime-purity thresholds of a base with two or more prime factors (Papers 22, 23).

    ``lower_threshold`` is ``theta*(b) = min p / next(p)`` and ``upper_threshold`` is
    ``Theta*(b) = max p / prev(p)`` over the primes ``p`` that do not divide ``base``, with
    ``next(p)`` and ``prev(p)`` the ``base``-smooth integers around ``p``; each witness is the
    pair ``(p, next(p))`` or ``(p, prev(p))`` that attains it. Each window ``L`` is a
    ``base``-smooth integer above the least prime that does not divide ``base``, such that no
    prime below ``L`` beats the threshold and no ratio of consecutive ``base``-smooth integers in
    ``[L, p_1 L]`` exceeds it (or its inverse, below): then no prime above ``L`` beats it either
    (Paper 23, Proposition 4.3). :meth:`verify` checks both conditions again.
    """

    base: int
    lower_threshold: Fraction
    lower_witness: tuple[int, int]
    lower_window: int
    upper_threshold: Fraction
    upper_witness: tuple[int, int]
    upper_window: int

    def verify(self) -> bool:
        """Check the witnesses and both conditions of each window, from scratch.

        The fields must have their declared types before any arithmetic: an ``int`` base of at
        least 2 and ``int`` windows, ``Fraction`` thresholds, and witnesses that are tuples of two
        positive ``int``. Anything else gives ``False``, numerically equal floats included, as do
        booleans, text, ``None`` and a witness over zero: the verifier answers, it does not raise
        (#510).
        """
        if not _well_formed(self):
            return False
        primes = sorted(_factor(self.base))
        if len(primes) < 2:
            return False
        p1 = primes[0]
        first = next(p for p in primes_up_to(2 * primes[-1] + 2) if self.base % p)
        windows = (
            (self.lower_threshold, self.lower_witness, self.lower_window, False),
            (self.upper_threshold, self.upper_witness, self.upper_window, True),
        )
        # The two sides often share their window: its smooth integers and primes are listed once.
        listed: dict[int, tuple[list[int], list[int]]] = {}
        for threshold, witness, window, upper in windows:
            if window <= first:
                return False
            if window not in listed:
                listed[window] = (_smooth_up_to(primes, p1 * window), primes_up_to(window - 1))
            smooth, below = listed[window]
            position = bisect_right(smooth, window) - 1
            if position < 0 or smooth[position] != window:
                return False
            # (1) No prime below the window beats the threshold, and the witness attains it.
            ratios: list[Fraction] = []
            for p in below:
                if self.base % p == 0:
                    continue
                i = bisect_right(smooth, p)
                ratios.append(Fraction(p, smooth[i - 1]) if upper else Fraction(p, smooth[i]))
            extreme = max(ratios) if upper else min(ratios)
            p, u = witness
            if extreme != threshold or Fraction(p, u) != threshold or p >= window:
                return False
            if not _is_prime_mr(p) or self.base % p == 0:
                return False
            if smooth[bisect_right(smooth, p) - (1 if upper else 0)] != u:
                return False
            # (2) The ratios of consecutive smooth integers in [L, p1 L] stay within it, or within its
            # inverse below, compared in integers: the threshold equals a positive ratio here.
            num, den = (threshold.numerator, threshold.denominator) if upper else (threshold.denominator, threshold.numerator)
            if any(smooth[i + 1] * den > smooth[i] * num for i in range(position, len(smooth) - 1)):
                return False
        return True


def _well_formed(cert: PrimePurityCertificate) -> bool:
    """Whether the fields of ``cert`` have their declared types, with a base of at least 2 and
    witnesses of two positive integers, so that :meth:`PrimePurityCertificate.verify` can check
    them without raising (#510)."""
    lower, upper = cert.lower_witness, cert.upper_witness
    if not (isinstance(lower, tuple) and isinstance(upper, tuple) and len(lower) == 2 and len(upper) == 2):
        return False
    for n in (cert.base, cert.lower_window, cert.upper_window, *lower, *upper):
        if not isinstance(n, int) or isinstance(n, bool):
            return False
    if cert.base < 2 or min(*lower, *upper) < 1:
        return False
    return isinstance(cert.lower_threshold, Fraction) and isinstance(cert.upper_threshold, Fraction)


def _smooth_up_to(primes: list[int], limit: int) -> list[int]:
    """The integers ``1 <= n <= limit`` whose prime factors all lie in ``primes``, sorted."""
    out = [1]
    for p in primes:
        grown = []
        for n in out:
            while n <= limit:
                grown.append(n)
                n *= p
        out = grown
    return sorted(out)


def certify_prime_purity_thresholds(base: int) -> PrimePurityCertificate:
    """Certify ``theta*(base)`` and ``Theta*(base)``, for a base with two or more distinct prime
    factors, with the least window of Proposition 4.3 of Paper 23 on each side.

    The ``base``-smooth integers come in increasing order; between two consecutive ones, the
    least prime gives the candidate ``p / next(p)`` and the greatest the candidate
    ``p / prev(p)`` (a prime between them never divides ``base``), and a gap is searched only
    when it can beat the best candidate so far. After each run of smooth integers, the window of
    a side is the least smooth ``L`` above the least prime not dividing ``base`` whose
    ``[L, p_1 L]`` keeps every ratio of consecutive smooth integers within the threshold. A
    prime power raises ``ValueError``: its thresholds are approached, not attained. For
    ``base=10``: ``theta* = 11/16`` (window 16) and ``Theta* = 3/2`` (window 16).
    """
    if type(base) is not int:
        raise TypeError("base must be an int")
    if base < 2:
        raise ValueError("base must be >= 2")
    primes = sorted(_factor(base))
    if len(primes) < 2:
        raise ValueError("theta* and Theta* need a base with two or more distinct prime factors")
    p1 = primes[0]
    first = next(p for p in primes_up_to(2 * primes[-1] + 2) if base % p)
    heap = [1]
    seen = {1}
    smooth: list[int] = []
    lower, lower_witness = Fraction(1), (0, 0)
    upper, upper_witness = Fraction(1), (0, 0)
    lower_window: int | None = None
    upper_window: int | None = None
    checked = 0
    while lower_window is None or upper_window is None:
        if len(smooth) > 1_000_000:
            raise RuntimeError(f"no window certifies the thresholds of {base} within 10^6 smooth integers")
        for _ in range(2_048):
            v = heappop(heap)
            smooth.append(v)
            for p in primes:
                w = v * p
                if w not in seen:
                    seen.add(w)
                    heappush(heap, w)
        while checked < len(smooth) - 1:
            u, v = smooth[checked], smooth[checked + 1]
            if (u + 1) * lower.denominator < v * lower.numerator:
                p = u + 1
                while p < v and not _is_prime_mr(p):
                    p += 1
                if p < v and Fraction(p, v) < lower:
                    lower, lower_witness = Fraction(p, v), (p, v)
            if (v - 1) * upper.denominator > u * upper.numerator:
                p = v - 1
                while p > u and not _is_prime_mr(p):
                    p -= 1
                if p > u and Fraction(p, u) > upper:
                    upper, upper_witness = Fraction(p, u), (p, u)
            checked += 1
        top = smooth[-1]
        if lower_window is None and lower < 1:
            lower_window = _least_window(smooth, p1, first, top, lower.denominator, lower.numerator)
        if upper_window is None and upper > 1:
            upper_window = _least_window(smooth, p1, first, top, upper.numerator, upper.denominator)
    assert lower_window is not None and upper_window is not None
    return PrimePurityCertificate(
        base, lower, lower_witness, lower_window, upper, upper_witness, upper_window
    )


def _least_window(smooth: list[int], p1: int, first: int, top: int, num: int, den: int) -> int | None:
    """The least ``L`` of ``smooth`` above ``first``, with ``p1 L <= top``, whose consecutive
    ratios in ``[L, p1 L]`` are at most ``num / den``; None when there is none yet."""
    for i, low in enumerate(smooth):
        if p1 * low > top:
            return None
        if low <= first:
            continue
        j = i
        while smooth[j] < p1 * low:
            if smooth[j + 1] * den > smooth[j] * num:
                break
            j += 1
        else:
            return low
    return None
