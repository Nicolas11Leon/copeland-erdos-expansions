"""Digits of the Copeland-Erdos constant and related prime-counting helpers.

The Copeland-Erdos constant is C = 0.2357111317192329..., obtained by concatenating
the primes in base 10 (OEIS A033308). Everything here uses exact integer arithmetic
without mutating global Python limits.
"""
from __future__ import annotations

import math
import sys
import warnings
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from itertools import accumulate

# Stay strictly under Python 3.11+'s default 4300-digit int <-> str limit.
_STR_CHUNK = 2000
_SAFE_BIT_LEN = 13000  # 2^13000 < 10^3914 < 10^4300


@contextmanager
def unlimited_int_digits() -> Iterator[None]:
    """Deprecated: mutates the process-global int <-> str limit (not thread-safe).

    Prefer ``int_from_digits`` and ``int_to_digits``, which convert arbitrary-size
    integers via divide-and-conquer without touching global state.
    """
    warnings.warn(
        "unlimited_int_digits mutates global Python state and is not thread-safe; "
        "use int_from_digits/int_to_digits instead.",
        DeprecationWarning,
        stacklevel=2,
    )
    old = sys.get_int_max_str_digits()
    sys.set_int_max_str_digits(0)
    try:
        yield
    finally:
        sys.set_int_max_str_digits(old)


def _int_from_digits_dc(digits: str, pow10_cache: dict[int, int]) -> int:
    n = len(digits)
    if n <= _STR_CHUNK:
        return int(digits)
    mid = n // 2
    right_len = n - mid
    if right_len not in pow10_cache:
        pow10_cache[right_len] = 10**right_len
    return (
        _int_from_digits_dc(digits[:mid], pow10_cache) * pow10_cache[right_len]
        + _int_from_digits_dc(digits[mid:], pow10_cache)
    )


def int_from_digits(digits: str) -> int:
    """Parse an arbitrary-length decimal string without mutating global limits."""
    if not digits:
        return 0
    return _int_from_digits_dc(digits, {})


def _int_to_digits_dc(n: int, pow10_cache: dict[int, int]) -> str:
    if n.bit_length() <= _SAFE_BIT_LEN:
        return str(n)
    approx_digits = int(n.bit_length() * 0.3010299956639812) + 1
    half = max(_STR_CHUNK, approx_digits // 2)
    if half not in pow10_cache:
        pow10_cache[half] = 10**half
    q, r = divmod(n, pow10_cache[half])
    return _int_to_digits_dc(q, pow10_cache) + _int_to_digits_dc(r, pow10_cache).zfill(half)


def int_to_digits(n: int) -> str:
    """Convert an arbitrary-size non-negative int to decimal str without global state."""
    if n < 0:
        raise ValueError("int_to_digits expects a non-negative integer")
    if n == 0:
        return "0"
    return _int_to_digits_dc(n, {})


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
    """The first `count` primes, using the Rosser-Schoenfeld upper bound (single sieve)."""
    if count <= 0:
        return []
    # Rosser-Schoenfeld (1962): p_n < n * (ln n + ln ln n) for all n >= 6.
    limit = 15 if count < 6 else math.ceil(count * (math.log(count) + math.log(math.log(count)))) + 3
    while True:
        ps = primes_up_to(limit)
        if len(ps) >= count:
            return ps[:count]
        limit *= 2


def digits_in_base(n: int, base: int = 10) -> list[int]:
    """Digits of n >= 1 in the given base (>= 2), most significant first."""
    if base < 2:
        raise ValueError(f"base must be >= 2, got {base}")
    if n < 1:
        raise ValueError(f"n must be >= 1, got {n}")
    out = []
    while n:
        n, r = divmod(n, base)
        out.append(r)
    return out[::-1]


def concatenation_digits(n_digits: int, base: int = 10) -> list[int]:
    """First `n_digits` digits after the radix point of 0.(2)(3)(5)(7)(11)... in `base`."""
    if n_digits <= 0:
        return []
    # Total base-b digits of primes <= X is ~ X / ln(base) by PNT.
    limit = max(100, int(n_digits * math.log(base) * 1.15) + 100)
    out: list[int] = []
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


def champernowne_digits(n_digits: int, base: int = 10) -> list[int]:
    """First `n_digits` digits after the radix point of 0.(1)(2)(3)... in `base`."""
    if base < 2:
        raise ValueError(f"base must be >= 2, got {base}")
    if n_digits <= 0:
        return []
    out: list[int] = []
    k = 1
    while len(out) < n_digits:
        out.extend(digits_in_base(k, base))
        k += 1
    return out[:n_digits]


def int_from_base_digits(digits: Sequence[int], base: int) -> int:
    """Convert a base-`base` digit sequence to int via divide-and-conquer."""
    if base < 2:
        raise ValueError(f"base must be >= 2, got {base}")
    n = len(digits)
    if n == 0:
        return 0
    for d in digits:
        if not (0 <= d < base):
            raise ValueError(f"digit {d!r} out of range for base {base}")

    def dc(lo: int, hi: int, pow_cache: dict[int, int]) -> int:
        m = hi - lo
        if m <= 64:
            acc = 0
            for idx in range(lo, hi):
                acc = acc * base + digits[idx]
            return acc
        mid = (lo + hi) // 2
        rlen = hi - mid
        if rlen not in pow_cache:
            pow_cache[rlen] = base**rlen
        return dc(lo, mid, pow_cache) * pow_cache[rlen] + dc(mid, hi, pow_cache)

    return dc(0, n, {})


def cumulative_digit_counts(primes: list[int], base: int = 10) -> list[int]:
    """d(n) = number of base-`base` digits in the concatenation of primes[0..n-1] (A068670 for base 10)."""
    return list(accumulate(len(digits_in_base(p, base)) for p in primes))
