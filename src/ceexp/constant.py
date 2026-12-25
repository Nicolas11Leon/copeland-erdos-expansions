"""Digits of the Copeland-Erdos constant and related prime-counting helpers.

The Copeland-Erdos constant is C = 0.2357111317192329..., obtained by concatenating
the primes in base 10 (OEIS A033308). Everything here uses exact integer arithmetic
without mutating global Python limits; the only exception is the deprecated, opt-in
compatibility shim ``unlimited_int_digits``, which no library code path calls.
"""
from __future__ import annotations

import math
import sys
import warnings
from array import array
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from itertools import accumulate, compress

from . import _backend

# Stay strictly under Python 3.11+'s default 4300-digit int <-> str limit.
_STR_CHUNK = 2000
_SAFE_BIT_LEN = 13000  # 2^13000 < 10^3914 < 10^4300

# The Rust kernels (ceexp-core) return one byte per digit, so they take bases up to
# 256. Exact ints up to _NATIVE_MAX_SIZE go to them when the backend allows it; every
# other argument keeps the pure-Python path below, with its results and exceptions.
_NATIVE_MAX_BASE = 256
_NATIVE_MAX_SIZE = 1 << 40

# Digit values to ASCII, for the text of a digit sequence: int() parses the bases 2, 4, 8,
# 16 and 32 in linear time and without the int <-> str limit, and base 10 goes through
# int_from_digits, which keeps under it.
_DECIMAL_CHARS = bytes.maketrans(bytes(range(10)), b"0123456789")
_ALNUM_CHARS = bytes.maketrans(bytes(range(32)), b"0123456789abcdefghijklmnopqrstuv")
_LINEAR_INT_BASES = frozenset((2, 4, 8, 16, 32))


@contextmanager
def unlimited_int_digits() -> Iterator[None]:
    """Deprecated compatibility shim that lifts the process-global int <-> str limit.

    Contract, unchanged within the 1.x series: entering the context emits
    ``DeprecationWarning`` and calls ``sys.set_int_max_str_digits(0)``; leaving it
    restores the previous limit, also when the block raises. The limit is shared by
    every thread, so the shim is not thread-safe. It is the only place in ``ceexp``
    that changes this global, and only when a caller enters it explicitly: no library
    code path calls it (enforced by ``tests/test_intervals_and_constants.py``). It may
    be removed in the next major release.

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


def _active_str_limits() -> tuple[int, int]:
    """Return (chunk_digits, safe_bit_len) strictly below the active int<->str limit."""
    limit = sys.get_int_max_str_digits()
    if limit == 0 or limit >= 4300:
        return _STR_CHUNK, _SAFE_BIT_LEN
    chunk = max(1, min(_STR_CHUNK, limit // 2))
    safe_bits = max(1, int((limit - 1) * 3.321928) - 2)
    return chunk, safe_bits


def _int_from_digits_dc(digits: str, pow10_cache: dict[int, int], chunk: int) -> int:
    n = len(digits)
    if n <= chunk:
        return int(digits)
    mid = n // 2
    right_len = n - mid
    if right_len not in pow10_cache:
        pow10_cache[right_len] = 10**right_len
    return (
        _int_from_digits_dc(digits[:mid], pow10_cache, chunk) * pow10_cache[right_len]
        + _int_from_digits_dc(digits[mid:], pow10_cache, chunk)
    )


def int_from_digits(digits: str) -> int:
    """Parse an arbitrary-length ASCII decimal string without mutating global limits."""
    if not isinstance(digits, str):
        raise TypeError(f"digits must be str, got {type(digits).__name__}")
    if not digits:
        return 0
    if len(digits) > 4096:
        try:
            ok = digits.encode("ascii").isdigit()
        except UnicodeEncodeError:
            ok = False
        if not ok:
            raise ValueError("digits must contain only ASCII decimal digits '0'-'9'")
    elif not (digits.isascii() and digits.isdigit()):
        raise ValueError("digits must contain only ASCII decimal digits '0'-'9'")
    chunk, _ = _active_str_limits()
    if len(digits) <= chunk:
        return int(digits)
    from ceexp import _backend

    if _backend.gmpy2 is not None:
        return int(_backend.gmpy2.mpz(digits))
    return _int_from_digits_dc(digits, {}, chunk)


def _int_to_digits_dc(n: int, pow10_cache: dict[int, int], chunk: int, safe_bits: int) -> str:
    if n.bit_length() <= safe_bits:
        return str(n)
    approx_digits = int(n.bit_length() * 0.3010299956639812) + 1
    half = max(chunk, approx_digits // 2)
    if half not in pow10_cache:
        pow10_cache[half] = 10**half
    q, r = divmod(n, pow10_cache[half])
    return _int_to_digits_dc(q, pow10_cache, chunk, safe_bits) + _int_to_digits_dc(
        r, pow10_cache, chunk, safe_bits
    ).zfill(half)


def int_to_digits(n: int) -> str:
    """Convert an arbitrary-size non-negative int to decimal str without global state."""
    if n < 0:
        raise ValueError("int_to_digits expects a non-negative integer")
    if n == 0:
        return "0"
    chunk, safe_bits = _active_str_limits()
    return _int_to_digits_dc(n, {}, chunk, safe_bits)


def _sieve_flags(limit: int) -> bytearray:
    """The sieve of Eratosthenes up to ``limit >= 2``: a byte per integer, 1 at the primes."""
    sieve = bytearray([1]) * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit**0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = bytearray(len(range(i * i, limit + 1, i)))
    return sieve


def primes_up_to(limit: int) -> list[int]:
    """All primes p <= limit (sieve of Eratosthenes)."""
    if limit < 2:
        return []
    native = _backend.native()
    if native is not None and type(limit) is int and limit <= _NATIVE_MAX_SIZE:
        primes: list[int] = native.primes_up_to(limit)
        return primes
    sieve = _sieve_flags(limit)
    return [i for i, flag in enumerate(sieve) if flag]


def primes_up_to_buffer(limit: int) -> memoryview:
    """All primes p <= limit, as a read-only ``memoryview`` of format ``"Q"``.

    The primes of :func:`primes_up_to`, in the same order, as unsigned 64-bit integers
    in the native byte order: 8 bytes per prime, and no ``int`` object until one is
    read. ``view.tolist() == primes_up_to(limit)``. With ``ceexp-core`` the view is over
    the buffer that the Rust sieve fills, with no copy; ``numpy.frombuffer(view,
    dtype=numpy.uint64)`` reads it with no copy either. Without it, the pure-Python sieve
    fills an ``array("Q")`` without building a list.
    """
    if limit < 2:
        return memoryview(array("Q")).toreadonly()
    native = _backend.native()
    if native is not None and type(limit) is int and limit <= _NATIVE_MAX_SIZE:
        return memoryview(native.primes_up_to_bytes(limit)).cast("Q").toreadonly()
    primes = array("Q", compress(range(limit + 1), _sieve_flags(limit)))
    return memoryview(primes).toreadonly()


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


def _iter_primes(seg_half: int = 262_144) -> Iterator[int]:
    """Yield primes 2, 3, 5, ... incrementally via a segmented odd-only sieve."""
    yield 2
    base_primes: list[int] = []
    base_limit = 1
    seg_low = 3
    while True:
        seg_high = seg_low + 2 * seg_half
        root = math.isqrt(seg_high - 1)
        if root > base_limit:
            new_lim = max(root, 64)
            half = (new_lim - 1) // 2
            bs = bytearray(b"\x01") * (half + 1)
            bs[0] = 0
            for i in range(1, (math.isqrt(new_lim) - 1) // 2 + 1):
                if bs[i]:
                    p = 2 * i + 1
                    start = (p * p - 1) // 2
                    bs[start::p] = b"\x00" * ((half - start) // p + 1)
            base_primes = list(compress(range(1, new_lim + 1, 2), bs))
            base_limit = new_lim
        seg = bytearray(b"\x01") * seg_half
        for p in base_primes:
            p2 = p * p
            if p2 >= seg_high:
                break
            if p2 >= seg_low:
                start = p2
            else:
                rem = (seg_low - p2) % (2 * p)
                start = seg_low + ((2 * p - rem) if rem else 0)
            idx0 = (start - seg_low) // 2
            if idx0 < seg_half:
                seg[idx0::p] = b"\x00" * ((seg_half - idx0 + p - 1) // p)
        yield from compress(range(seg_low, seg_high, 2), seg)
        seg_low = seg_high


def concatenation_digits(n_digits: int, base: int = 10) -> list[int]:
    """First `n_digits` digits after the radix point of 0.(2)(3)(5)(7)(11)... in `base`."""
    if n_digits <= 0:
        return []
    native = _backend.native()
    if (
        native is not None
        and type(n_digits) is int
        and type(base) is int
        and 2 <= base <= _NATIVE_MAX_BASE
        and n_digits <= _NATIVE_MAX_SIZE
    ):
        return list(native.concatenation_digits(n_digits, base))
    seg_half = min(262_144, max(64, n_digits * 2))
    out: list[int] = []
    for p in _iter_primes(seg_half):
        out.extend(digits_in_base(p, base))
        if len(out) >= n_digits:
            return out[:n_digits]
    return out


def copeland_erdos_digits(n_digits: int) -> str:
    """First `n_digits` decimal digits of the Copeland-Erdos constant, as a string."""
    if n_digits <= 0:
        return ""
    native = _backend.native()
    if native is not None and type(n_digits) is int and n_digits <= _NATIVE_MAX_SIZE:
        digits: str = native.copeland_erdos_digits(n_digits)
        return digits
    seg_half = min(262_144, max(64, n_digits * 2))
    buf = bytearray()
    for p in _iter_primes(seg_half):
        buf.extend(str(p).encode("ascii"))
        if len(buf) >= n_digits:
            return buf[:n_digits].decode("ascii")
    return ""


def champernowne_digits(n_digits: int, base: int = 10) -> list[int]:
    """First `n_digits` digits after the radix point of 0.(1)(2)(3)... in `base`."""
    if base < 2:
        raise ValueError(f"base must be >= 2, got {base}")
    if n_digits <= 0:
        return []
    native = _backend.native()
    if (
        native is not None
        and type(n_digits) is int
        and type(base) is int
        and base <= _NATIVE_MAX_BASE
        and n_digits <= _NATIVE_MAX_SIZE
    ):
        return list(native.champernowne_digits(n_digits, base))
    out: list[int] = []
    k = 1
    while len(out) < n_digits:
        out.extend(digits_in_base(k, base))
        k += 1
    return out[:n_digits]


def _plain_digits_below(digits: object, base: int) -> bool:
    """Whether ``digits`` is a tuple or a list of ``int`` (no subclass) in ``[0, base)``.

    The common case of a digit sequence, checked with three loops in C (the types, the
    minimum and the maximum). False does not mean invalid: the caller then checks the
    entries one by one, in order, so that the first bad entry raises the same error as
    before, and int subclasses other than ``bool`` stay accepted.
    """
    if not isinstance(digits, (tuple, list)):
        return False
    return not digits or (set(map(type, digits)) == {int} and min(digits) >= 0 and max(digits) < base)


def _int_from_checked_base_digits(digits: Sequence[int], base: int) -> int:
    """The value of the base-``base`` digits ``digits``, each already checked to be an int in
    ``[0, base)``: by ``int.from_bytes`` in base 256, by ``int`` on their text in the bases 2,
    4, 8, 16 and 32 and through ``int_from_digits`` in base 10, and by divide and conquer in
    the other bases."""
    n = len(digits)
    if n == 0:
        return 0
    if base == 256:
        return int.from_bytes(bytes(digits), "big")
    if base in _LINEAR_INT_BASES:
        return int(bytes(digits).translate(_ALNUM_CHARS).decode("ascii"), base)
    if base == 10:
        return int_from_digits(bytes(digits).translate(_DECIMAL_CHARS).decode("ascii"))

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


def int_from_base_digits(digits: Sequence[int], base: int) -> int:
    """Convert a base-`base` digit sequence to int: in linear time in the bases 2, 4, 8, 16, 32
    and 256, through the decimal text in base 10, and via divide-and-conquer otherwise."""
    if isinstance(base, bool) or not isinstance(base, int) or base < 2:
        raise ValueError(f"base must be >= 2, got {base}")
    n = len(digits)
    if n == 0:
        return 0
    if not _plain_digits_below(digits, base):
        for d in digits:
            if isinstance(d, bool) or not isinstance(d, int):
                raise TypeError(f"base_digits must contain integers, got {type(d).__name__}")
            if not (0 <= d < base):
                raise ValueError(f"digit {d!r} out of range for base {base}")
    return _int_from_checked_base_digits(digits, base)


def cumulative_digit_counts(primes: list[int], base: int = 10) -> list[int]:
    """d(n) = number of base-`base` digits in the concatenation of primes[0..n-1] (A068670 for base 10)."""
    return list(accumulate(len(digits_in_base(p, base)) for p in primes))
