"""High-efficiency generic pattern and recurrence generators (O(1) per term).

Provides composable, pure-integer lazy generators for arbitrary user-defined
arithmetic patterns: linear recurrences, finite-difference polynomials (zero
multiplications per step), geometric progressions, factorials, and generic
stateful automata.
"""

from __future__ import annotations

from collections import deque
from collections.abc import Callable, Iterable, Iterator, Sequence
from itertools import islice
from typing import TypeVar

__all__ = [
    "iter_factorials",
    "iter_filtered",
    "iter_geometric",
    "iter_kbonacci",
    "iter_linear_recurrence",
    "iter_mapped",
    "iter_pattern",
    "iter_polynomial",
    "iter_powers",
    "take",
]

T = TypeVar("T")
U = TypeVar("U")


def take(iterable: Iterable[T], count: int) -> list[T]:
    """Consume and return the first ``count`` items from ``iterable``."""
    if count < 0:
        raise ValueError("count must be non-negative")
    return list(islice(iterable, count))


def iter_linear_recurrence(
    coeffs: Sequence[int],
    init: Sequence[int],
) -> Iterator[int]:
    """Yield any homogeneous linear recurrence ``a_n = sum_{i=1}^k coeffs[i-1] * a_{n-i}``.

    Examples:
    - Fibonacci: ``iter_linear_recurrence((1, 1), (1, 1))``
    - Tribonacci: ``iter_linear_recurrence((1, 1, 1), (1, 1, 2))``
    - Pell: ``iter_linear_recurrence((2, 1), (0, 1))``
    """
    k = len(coeffs)
    if k == 0:
        raise ValueError("coeffs must be non-empty")
    if len(init) != k:
        raise ValueError(f"init length ({len(init)}) must match coeffs length ({k})")
    window: deque[int] = deque(init, maxlen=k)
    yield from init
    # Fast paths for common unit-weight k-bonacci recurrences.
    if all(c == 1 for c in coeffs):
        running = sum(window)
        while True:
            nxt = running
            yield nxt
            oldest = window[0]
            window.append(nxt)
            running += nxt - oldest
    rev_coeffs = tuple(reversed(coeffs))
    while True:
        nxt = sum(c * v for c, v in zip(rev_coeffs, window, strict=True))
        yield nxt
        window.append(nxt)


def iter_kbonacci(k: int = 2, *, init: Sequence[int] | None = None) -> Iterator[int]:
    """Yield the k-bonacci sequence (default k=2 Fibonacci: 1, 1, 2, 3, 5, 8, ...)."""
    if k < 1:
        raise ValueError("k must be >= 1")
    seed = tuple(init) if init is not None else (1,) * k
    yield from iter_linear_recurrence((1,) * k, seed)


def iter_polynomial(coeffs: Sequence[int], *, start: int = 1) -> Iterator[int]:
    """Yield ``P(n) = sum_{d=0}^D coeffs[d] * n^d`` for ``n = start, start+1, ...``.

    Uses Newton forward finite differences: after O(D^2) initialization, each
    new term costs only ``D`` integer additions (zero multiplications or powers).
    """
    if not coeffs:
        raise ValueError("coeffs must be non-empty")
    deg = len(coeffs) - 1
    if deg == 0:
        c0 = coeffs[0]
        while True:
            yield c0

    # Evaluate P(start), ..., P(start + deg) via Horner's method.
    def _horner(x: int) -> int:
        acc = 0
        for c in reversed(coeffs):
            acc = acc * x + c
        return acc

    diffs = [_horner(start + i) for i in range(deg + 1)]
    # Build forward difference table in place: diffs[0] = P(n), diffs[j] = Delta^j P(n).
    table = [diffs[0]]
    cur = diffs
    for _ in range(deg):
        cur = [cur[i + 1] - cur[i] for i in range(len(cur) - 1)]
        table.append(cur[0])

    while True:
        yield table[0]
        for j in range(deg):
            table[j] += table[j + 1]


def iter_geometric(first: int, ratio: int) -> Iterator[int]:
    """Yield ``first, first*ratio, first*ratio^2, ...`` in O(1) multiplication/step."""
    val = first
    while True:
        yield val
        val *= ratio


def iter_powers(base: int, *, start_exp: int = 1) -> Iterator[int]:
    """Yield ``base**start_exp, base**(start_exp+1), ...``."""
    if start_exp < 0:
        raise ValueError("start_exp must be >= 0")
    yield from iter_geometric(base**start_exp, base)


def iter_factorials(*, start: int = 1) -> Iterator[int]:
    """Yield ``start!, (start+1)!, ...`` in O(1) multiplication/step."""
    if start < 0:
        raise ValueError("start must be >= 0")
    n = start
    acc = 1
    for i in range(2, n + 1):
        acc *= i
    while True:
        yield acc
        n += 1
        acc *= n


def iter_pattern(step_fn: Callable[[T], T], seed: T) -> Iterator[T]:
    """Yield ``seed, step_fn(seed), step_fn(step_fn(seed)), ...``."""
    state = seed
    while True:
        yield state
        state = step_fn(state)


def iter_filtered(seq: Iterable[T], predicate: Callable[[T], bool]) -> Iterator[T]:
    """Lazily yield items of ``seq`` satisfying ``predicate``."""
    for item in seq:
        if predicate(item):
            yield item


def iter_mapped(seq: Iterable[T], fn: Callable[[T], U]) -> Iterator[U]:
    """Lazily yield ``fn(item)`` for each item in ``seq``."""
    for item in seq:
        yield fn(item)
