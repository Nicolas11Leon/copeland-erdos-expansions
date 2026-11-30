"""Digits of the Copeland-Erdos constant and related prime-counting helpers.

The Copeland-Erdos constant is C = 0.2357111317192329..., obtained by concatenating
the primes in base 10 (OEIS A033308). Everything here uses exact integer arithmetic.
"""
from __future__ import annotations

import sys
from contextlib import contextmanager
from itertools import accumulate


@contextmanager
def unlimited_int_digits():
    """Temporarily lift Python's limit on int <-> str conversion of huge numbers."""
    old = sys.get_int_max_str_digits()
    sys.set_int_max_str_digits(0)
    try:
        yield
    finally:
        sys.set_int_max_str_digits(old)


def int_from_digits(digits: str) -> int:
    with unlimited_int_digits():
        return int(digits)


def primes_up_to(limit: int) -> list[int]:
    """All primes p <= limit (sieve of Eratosthenes)."""
    if limit < 2:
        return []
    sieve = bytearray([1]) * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit**0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = bytearray(len(range(i * i, limit + 1, i)))
    return [i for i, flag in enumerate(sieve) if flag]


def first_primes(count: int) -> list[int]:
    """The first `count` primes."""
    limit = 30
    while True:
        ps = primes_up_to(limit)
        if len(ps) >= count:
            return ps[:count]
        limit *= 2


def digits_in_base(n: int, base: int = 10) -> list[int]:
    """Digits of n >= 1 in the given base, most significant first."""
    out = []
    while n:
        n, r = divmod(n, base)
        out.append(r)
    return out[::-1]


def concatenation_digits(n_digits: int, base: int = 10) -> list[int]:
    """First `n_digits` digits after the radix point of 0.(2)(3)(5)(7)(11)... in `base`."""
    out: list[int] = []
    limit = max(100, n_digits)
    while True:
        out.clear()
        for p in primes_up_to(limit):
            out.extend(digits_in_base(p, base))
            if len(out) >= n_digits:
                return out[:n_digits]
        limit *= 2


def copeland_erdos_digits(n_digits: int) -> str:
    """First `n_digits` decimal digits of the Copeland-Erdos constant, as a string."""
    return "".join(map(str, concatenation_digits(n_digits, 10)))


def cumulative_digit_counts(primes: list[int], base: int = 10) -> list[int]:
    """d(n) = number of base-`base` digits in the concatenation of primes[0..n-1] (A068670 for base 10)."""
    return list(accumulate(len(digits_in_base(p, base)) for p in primes))
