"""Positional concatenation and zero-padding stretching operators (M0, M1, M2, pad_func).

Pure-integer, zero-dependency digit builders that convert any integer sequence
into a fractional digit string in arbitrary base ``2 <= b <= 36``, ready for
direct certification via ``ceexp.certify_decimal_maps`` or ``ceexp.compute``.
"""

from __future__ import annotations

import sys
from collections.abc import Callable, Iterable
from itertools import islice

from ceexp import _backend
from ceexp.operators._batches import is_base, is_u64, native_digits, optional_u64, readable

__all__ = [
    "concat_digits",
    "format_in_base",
    "pad_const",
    "pad_func",
    "pad_linear",
]

_DIGITS = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"

# The Rust kernels of ceexp-core (contract version 14) write the digits of an int in a
# base other than 10; base 10 keeps str(), with its limit on the number of digits. For
# fewer than FORMAT_NATIVE_MIN_DIGITS digits the loop below takes no more time than the
# call, in every base (contract version 9, Speed).
FORMAT_NATIVE_MIN_DIGITS = 5
_FORMAT_NATIVE_MIN = tuple(b ** (FORMAT_NATIVE_MIN_DIGITS - 1) for b in range(37))


def format_in_base(n: int, base: int = 10) -> str:
    """Format non-negative integer ``n`` in base ``base`` (2 <= base <= 36)."""
    if n < 0:
        raise ValueError("n must be non-negative")
    if not (2 <= base <= 36):
        raise ValueError("base must be between 2 and 36")
    if base == 10:
        return str(n)
    if n == 0:
        return "0"
    if _backend._NATIVE is not None and type(n) is int and type(base) is int and n >= _FORMAT_NATIVE_MIN[base]:
        digits: str | None = _backend.call_native("format_in_base", n, base)
        if digits is not None:
            return digits
    chars: list[str] = []
    cur = n
    while cur > 0:
        cur, rem = divmod(cur, base)
        chars.append(_DIGITS[rem])
    chars.reverse()
    return "".join(chars)


def pad_func(
    seq: Iterable[int],
    gap_fn: Callable[[int], int],
    *,
    max_terms: int | None = None,
    max_digits: int | None = None,
    base: int = 10,
) -> str:
    """Concatenate terms of ``seq`` inserting ``gap_fn(j)`` zeros before the j-th term (j >= 2).

    At least one of ``max_terms`` or ``max_digits`` should be supplied for
    infinite iterables.
    """
    if max_terms is not None and max_terms < 0:
        raise ValueError("max_terms must be non-negative")
    if max_digits is not None and max_digits < 0:
        raise ValueError("max_digits must be non-negative")
    if not (2 <= base <= 36):
        raise ValueError("base must be between 2 and 36")

    parts: list[str] = []
    total_len = 0
    if max_digits == 0:
        return ""
    # The terms are read through islice, so that an iterator loses no term past max_terms (#499);
    # islice takes at most sys.maxsize, and no sequence holds more.
    terms = seq if max_terms is None else islice(seq, min(max_terms, sys.maxsize))
    for idx, val in enumerate(terms, start=1):
        if idx >= 2:
            zeros = gap_fn(idx)
            if zeros < 0:
                raise ValueError(f"gap_fn({idx}) returned negative zero count {zeros}")
            if zeros > 0:
                if max_digits is not None and total_len + zeros >= max_digits:
                    parts.append("0" * (max_digits - total_len))
                    return "".join(parts)
                parts.append("0" * zeros)
                total_len += zeros
        chunk = format_in_base(val, base)
        if max_digits is not None and total_len + len(chunk) >= max_digits:
            parts.append(chunk[: max_digits - total_len])
            return "".join(parts)
        parts.append(chunk)
        total_len += len(chunk)
    return "".join(parts)


def _decimal_range(
    seq: Iterable[int], zeros: int, max_terms: int | None, max_digits: int | None, base: int
) -> str | None:
    """The digits that ``pad_func`` gives for a ``range`` of non-negative integers in base 10
    with ``zeros`` zeros between terms, in one join of ``map(str, ...)`` (#508); None when the
    general path must answer.

    The range is cut first to ``max_terms`` terms and to ``max_digits`` terms, since every term
    has at least one digit, so no term is formatted that the loop would not reach. The largest
    term must also stay below the interpreter's limit of ``str(int)``: otherwise a term that the
    loop would not reach could raise.
    """
    if type(seq) is not range or base != 10 or not seq:
        return None
    if (max_terms is not None and max_terms < 0) or (max_digits is not None and max_digits < 0):
        return None  # pad_func raises
    first, last = seq[0], seq[-1]
    if min(first, last) < 0:
        return None
    limit = getattr(sys, "get_int_max_str_digits", lambda: 0)()
    if limit and max(first, last).bit_length() > 3 * (limit - 1):
        return None
    terms = seq if max_terms is None else seq[:max_terms]
    if max_digits is None:
        return ("0" * zeros).join(map(str, terms))
    return ("0" * zeros).join(map(str, terms[:max_digits]))[:max_digits]


def concat_digits(
    seq: Iterable[int],
    *,
    max_terms: int | None = None,
    max_digits: int | None = None,
    base: int = 10,
) -> str:
    """Mode M0: classic concatenation ``0.a_1 a_2 a_3 ...`` (zero padding)."""
    if readable(seq) and optional_u64(max_terms) and optional_u64(max_digits) and is_base(base):
        digits = native_digits("pad_const_digits", seq, 0, max_terms, max_digits, base)
        if digits is not None:
            return digits
    text = _decimal_range(seq, 0, max_terms, max_digits, base)
    if text is not None:
        return text
    return pad_func(
        seq,
        lambda _j: 0,
        max_terms=max_terms,
        max_digits=max_digits,
        base=base,
    )


# Positional zero-padding operators M1, M2, CrossPad & determinant-b padded Mobius scaling
# (Parra positional stretching & Leon scaling law / Estiramiento Posicional de Parra y Ley de Escala de Leon).
def pad_const(
    seq: Iterable[int],
    zeros: int = 1,
    *,
    max_terms: int | None = None,
    max_digits: int | None = None,
    base: int = 10,
) -> str:
    """Mode M1: constant zero-separator ``0.a_1 0^k a_2 0^k a_3 ...``."""
    if zeros < 0:
        raise ValueError("zeros must be non-negative")
    if (
        readable(seq)
        and is_u64(zeros)
        and optional_u64(max_terms)
        and optional_u64(max_digits)
        and is_base(base)
    ):
        digits = native_digits("pad_const_digits", seq, zeros, max_terms, max_digits, base)
        if digits is not None:
            return digits
    text = _decimal_range(seq, zeros, max_terms, max_digits, base)
    if text is not None:
        return text
    return pad_func(
        seq,
        lambda _j: zeros,
        max_terms=max_terms,
        max_digits=max_digits,
        base=base,
    )


def pad_linear(
    seq: Iterable[int],
    *,
    start_zeros: int = 2,
    step: int = 1,
    max_terms: int | None = None,
    max_digits: int | None = None,
    base: int = 10,
) -> str:
    """Mode M2: linear zero-stretching ``0.a_1 00 a_2 000 a_3 0000 a_4 ...``.

    Before term ``j >= 2``, inserts ``start_zeros + (j - 2) * step`` zeros
    (default: ``j`` zeros before term ``j``).
    """
    if start_zeros < 0 or step < 0:
        raise ValueError("start_zeros and step must be non-negative")
    if (
        readable(seq)
        and is_u64(start_zeros)
        and is_u64(step)
        and optional_u64(max_terms)
        and optional_u64(max_digits)
        and is_base(base)
    ):
        digits = native_digits(
            "pad_linear_digits", seq, start_zeros, step, max_terms, max_digits, base
        )
        if digits is not None:
            return digits
    return pad_func(
        seq,
        lambda j: start_zeros + (j - 2) * step,
        max_terms=max_terms,
        max_digits=max_digits,
        base=base,
    )
