"""Native kernels for the operators of contract version 9 (``docs/native/contract.md``).

The lazy operators (``rad_sequence``, ``diag_rad``, ``iter_modular_residue``) read an
exact ``range``, ``tuple`` or ``list`` ahead, a window at a time, and the Rust kernels
compute each window with the GIL released, on the rayon thread pool when it is long.
Any other iterable is read one term at a time, as before: reading ahead would consume
terms the caller has not asked for.

The digit builders hand their whole ``range``, ``tuple`` or ``list`` arguments to one
kernel. When a kernel refuses an element, the Python code runs instead, from the start
or from that element: reading these types again runs no Python code, so the caller
cannot tell.
"""

from __future__ import annotations

from collections.abc import Callable, Iterator, Sequence
from typing import Any, TypeGuard

from ceexp import _backend
from ceexp._backend import U64_MAX, is_u64

__all__ = [
    "U64_MAX",
    "WINDOW_MIN_LENGTH",
    "is_base",
    "is_u64",
    "native_digits",
    "native_windows",
    "optional_u64",
    "readable",
]

# Elements in the first window; each later window holds twice as many, up to
# _LAST_WINDOW. A caller that takes a few terms then pays for at most 64, and one that
# takes many pays the fixed cost of a call once per 65,536 terms; the last window reads
# at most as many terms ahead of the caller, which bounds the memory of a window.
_FIRST_WINDOW = 64
_LAST_WINDOW = 1 << 16

# The lazy operators read shorter lists, tuples and ranges one term at a time. With the
# cheapest terms, 1 to 15, the Python operators return sooner than a window; from 16
# terms on the windows are at least as fast (contract version 9, Speed).
WINDOW_MIN_LENGTH = 16


def readable(seq: object, min_length: int = 0) -> TypeGuard[Sequence[Any]]:
    """Whether the Rust kernels are on and may read ``seq`` ahead.

    That is, whether ``seq`` is exactly a ``range``, ``tuple`` or ``list`` (reading those
    runs no Python code) of at least ``min_length`` elements, and of at most
    ``sys.maxsize``. A list that the caller changes while a lazy operator runs is the one
    difference: a window holds the terms of the list as it was when it was read.
    """
    if type(seq) not in (range, tuple, list) or _backend.native() is None:
        return False
    try:
        length = len(seq)  # type: ignore[arg-type]
    except OverflowError:  # a range of more than sys.maxsize elements
        return False
    return length >= min_length


def native_windows(
    seqs: tuple[Sequence[Any], ...],
    kernel: str,
    term: Callable[..., int],
    *args: object,
) -> Iterator[int]:
    """Yield ``term(*elements)`` for the elements of ``seqs`` taken in parallel, as ``zip``.

    The native ``kernel(*seqs, start, count, *args)`` returns the terms of up to
    ``count`` elements from index ``start`` on, and stops before the first element it
    does not take. That term comes from ``term``, which raises where the Python operator
    raises, and the next window starts after it.
    """
    # Each term is yielded on its own, never with ``yield from`` over a list, which has
    # no ``send``: a value sent into the generator is then ignored, as by the Python
    # operators.
    index = 0
    size = _FIRST_WINDOW
    while index < (length := min(map(len, seqs))):
        count = min(size, length - index)
        terms: list[int] | None = _backend.call_native(kernel, *seqs, index, count, *args)
        if terms is None:
            break  # the kernel refused the arguments: Python takes the rest
        for value in terms:
            yield value
        index += len(terms)
        if len(terms) < count and index < min(map(len, seqs)):
            yield term(*(seq[index] for seq in seqs))
            index += 1
        size = min(2 * size, _LAST_WINDOW)
    while index < min(map(len, seqs)):
        yield term(*(seq[index] for seq in seqs))
        index += 1


def native_digits(kernel: str, *args: object) -> str | None:
    """The digit string of the native ``kernel`` on ``args``, or None (see ``call_native``)."""
    digits: str | None = _backend.call_native(kernel, *args)
    return digits


def optional_u64(value: object) -> bool:
    """Whether ``value`` is None or an ``int`` in ``[0, 2**64 - 1]``."""
    return value is None or is_u64(value)


def is_base(value: object) -> bool:
    """Whether ``value`` is an ``int`` (not a ``bool``) in ``[2, 36]``."""
    return type(value) is int and 2 <= value <= 36
