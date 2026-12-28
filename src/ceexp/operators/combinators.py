"""Parallel, diagonal, cross-padded, and ternary/hexagonal sequence combinators."""

from __future__ import annotations

from collections.abc import Iterable, Iterator

from ceexp import _backend
from ceexp.operators._batches import (
    U64_MAX,
    WINDOW_MIN_BUFFER,
    WINDOW_MIN_LENGTH,
    is_base,
    is_u64,
    native_windows,
    optional_u64,
    reachable,
    readable,
)
from ceexp.operators.arithmetic import rad
from ceexp.operators.positional import format_in_base

__all__ = [
    "cross_pad",
    "diag_add",
    "diag_mul",
    "diag_rad",
    "hex_combine",
    "interleave",
]


def interleave(*seqs: Iterable[int]) -> Iterator[int]:
    """Yield terms in parallel round-robin: ``a_1, b_1, ..., a_2, b_2, ...``."""
    if not seqs:
        return
    for row in zip(*seqs, strict=False):
        yield from row


def diag_mul(seq_a: Iterable[int], seq_b: Iterable[int]) -> Iterator[int]:
    """Yield diagonal product ``a_k * b_k``."""
    for a, b in zip(seq_a, seq_b, strict=False):
        yield a * b


def diag_add(seq_a: Iterable[int], seq_b: Iterable[int]) -> Iterator[int]:
    """Yield diagonal sum ``a_k + b_k``."""
    for a, b in zip(seq_a, seq_b, strict=False):
        yield a + b


def _rad_of_product(a: int, b: int) -> int:
    """``rad(a * b)``, from the Rust kernel as ``lcm(rad(a), rad(b))`` past 64 bits."""
    product = a * b
    if type(product) is int and product > U64_MAX and is_u64(a) and is_u64(b):
        radical: int | None = _backend.call_native("rad_lcm", a, b)
        if radical is not None:
            return radical
    return rad(product)


def diag_rad(seq_a: Iterable[int], seq_b: Iterable[int]) -> Iterator[int]:
    """Yield diagonal radical ``rad(a_k * b_k)``."""
    if readable(seq_a, WINDOW_MIN_LENGTH, WINDOW_MIN_BUFFER) and readable(
        seq_b, WINDOW_MIN_LENGTH, WINDOW_MIN_BUFFER
    ):
        yield from native_windows((seq_a, seq_b), "rad_lcm_window", _rad_of_product)
        return
    for a, b in zip(seq_a, seq_b, strict=False):
        yield _rad_of_product(a, b)


# CrossPad, the cross zero-padding operator (estiramiento).
def cross_pad(
    values: Iterable[int],
    zeros_seq: Iterable[int],
    *,
    max_terms: int | None = None,
    max_digits: int | None = None,
    cap_zeros: int | None = None,
    base: int = 10,
) -> str:
    """Concatenate ``values`` inserting ``zeros_seq[j-1]`` zeros before term ``j >= 2``.

    Produces the cross-stretched fractional digits ``0.a_1 0^{z_1} a_2 0^{z_2} ...``.
    """
    if (
        readable(values)
        and readable(zeros_seq)
        and optional_u64(max_terms)
        and optional_u64(max_digits)
        and optional_u64(cap_zeros)
        and is_base(base)
    ):
        digits: str | None = _backend.call_native(
            "cross_pad_digits",
            reachable(values, max_terms, max_digits),
            reachable(zeros_seq, max_terms, max_digits),
            max_terms,
            max_digits,
            cap_zeros,
            base,
        )
        if digits is not None:
            return digits
    if max_terms is not None and max_terms < 0:
        raise ValueError("max_terms must be non-negative")
    if max_digits is not None and max_digits < 0:
        raise ValueError("max_digits must be non-negative")
    if cap_zeros is not None and cap_zeros < 0:
        raise ValueError("cap_zeros must be non-negative")
    if not (2 <= base <= 36):
        raise ValueError("base must be between 2 and 36")

    z_iter = iter(zeros_seq)
    parts: list[str] = []
    total_len = 0

    for idx, val in enumerate(values, start=1):
        if max_terms is not None and idx > max_terms:
            break
        if idx >= 2:
            try:
                zeros = next(z_iter)
            except StopIteration:
                break
            if zeros < 0:
                raise ValueError(f"zeros_seq yielded negative count {zeros}")
            if cap_zeros is not None and zeros > cap_zeros:
                zeros = cap_zeros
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


def hex_combine(
    values: Iterable[int],
    zeros_seq: Iterable[int],
    mod_seq: Iterable[int],
    *,
    max_terms: int | None = None,
    max_digits: int | None = None,
    cap_zeros: int | None = 32,
    base: int = 10,
) -> str:
    """Ternary/hexagonal operator combining ``(values, zeros_seq, mod_seq)``.

    Transforms each value via ``a_k % m_k`` (using ``a_k`` directly if ``m_k <= 1``)
    and spaces consecutive chunks by ``zeros_seq``.
    """
    if (
        readable(values)
        and readable(zeros_seq)
        and readable(mod_seq)
        and optional_u64(max_terms)
        and optional_u64(max_digits)
        and optional_u64(cap_zeros)
        and is_base(base)
    ):
        digits: str | None = _backend.call_native(
            "hex_combine_digits",
            reachable(values, max_terms, max_digits),
            reachable(zeros_seq, max_terms, max_digits),
            reachable(mod_seq, max_terms, max_digits),
            max_terms,
            max_digits,
            cap_zeros,
            base,
        )
        if digits is not None:
            return digits
    reduced = (a % m if m > 1 else a for a, m in zip(values, mod_seq, strict=False))
    return cross_pad(
        reduced,
        zeros_seq,
        max_terms=max_terms,
        max_digits=max_digits,
        cap_zeros=cap_zeros,
        base=base,
    )
