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

Nor does reading an ``array`` or a ``memoryview`` of integers, such as the one of
``primes_up_to_buffer``: the kernels take their elements as lists, a window at a time or
as far as a digit builder may read (V421-5.1).
"""

from __future__ import annotations

from array import array
from collections.abc import Callable, Iterator, Sequence
from typing import Any, TypeGuard

from ceexp import _backend
from ceexp._backend import U64_MAX, is_u64

__all__ = [
    "BUFFERS",
    "U64_MAX",
    "WINDOW_MIN_BUFFER",
    "WINDOW_MIN_LENGTH",
    "is_base",
    "is_u64",
    "native_windows",
    "optional_u64",
    "reachable",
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

# The types that the kernels read, those whose elements they take as a list, which the
# callers build, and the codes of the integers of C, the formats of the arrays and views
# whose elements are ints.
_SEQUENCES = frozenset((range, tuple, list))
BUFFERS = frozenset((array, memoryview))
_INT_CODES = frozenset("bBhHiIlLqQ")

# Under these lengths the Python code reads an array or a view sooner than a kernel takes
# its list: 16 elements for one call, and 64, the first window, for the lazy operators.
_BUFFER_MIN_LENGTH = 16
WINDOW_MIN_BUFFER = _FIRST_WINDOW


def _holds_ints(seq: Any, min_length: int) -> bool:
    """Whether the Rust kernels are on and ``seq``, one of the ``BUFFERS``, holds
    ``min_length`` integers or more in a row."""
    try:
        if len(seq) < min_length or _backend.native() is None:
            return False
        if type(seq) is array:
            return seq.typecode in _INT_CODES
        return seq.format in _INT_CODES and seq.ndim == 1
    except (TypeError, ValueError):  # a view without dimensions, or released: Python raises
        return False


def readable(
    seq: object, min_length: int = 0, min_buffer: int = _BUFFER_MIN_LENGTH
) -> TypeGuard[Sequence[Any]]:
    """Whether the Rust kernels are on and may take the elements of ``seq`` ahead.

    That is, whether ``seq`` is exactly a ``range``, ``tuple`` or ``list`` of at least
    ``min_length`` elements, and of at most ``sys.maxsize``, or an ``array`` or
    ``memoryview`` of at least ``min_buffer`` integers: reading those runs no Python code.
    The kernels read the first three themselves; a caller gives them lists of the elements
    of the ``BUFFERS``. A list that the caller changes while a lazy operator runs is the
    one difference: a window holds the terms of the list as it was when it was read.
    """
    kind = type(seq)
    if kind in BUFFERS:
        return _holds_ints(seq, min_buffer)
    if kind not in _SEQUENCES or _backend.native() is None:
        return False
    try:
        length = len(seq)  # type: ignore[arg-type]
    except OverflowError:  # a range of more than sys.maxsize elements
        return False
    return length >= min_length


def reachable(
    seq: Sequence[Any], max_terms: int | None = None, max_digits: int | None = None
) -> Sequence[Any]:
    """``seq`` for the kernel of a digit builder, which reads it from the start.

    An ``array`` or a ``memoryview`` goes as a list of the elements that the kernel may
    read: at most one past ``max_terms``, and one past ``max_digits``.
    """
    if type(seq) not in BUFFERS:
        return seq
    stop = len(seq)
    for limit in (max_terms, max_digits):
        if limit is not None and limit < stop:
            stop = limit + 1
    elements: list[int] = seq[:stop].tolist()  # type: ignore[attr-defined]
    return elements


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
    if type(seqs[0]) in BUFFERS or type(seqs[-1]) in BUFFERS:
        yield from _buffer_windows(seqs, kernel, term, *args)
        return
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
    else:
        return
    while index < min(map(len, seqs)):
        yield term(*(seq[index] for seq in seqs))
        index += 1


def _buffer_windows(
    seqs: tuple[Sequence[Any], ...],
    kernel: str,
    term: Callable[..., int],
    *args: object,
) -> Iterator[int]:
    """The terms of ``native_windows`` when one of ``seqs`` is an ``array`` or a ``memoryview``.

    ``live`` reads the elements of each term when the caller asks for it, as the loops of
    the Python operators do. A term whose elements the caller has changed since the window
    was read comes from ``term``, so that here nothing differs from those loops.
    """
    live: Iterator[Any]
    if len(seqs) == 1:  # the elements themselves, which take less time than tuples of one
        live, of = iter(seqs[0]), term
    else:
        live, of = zip(*seqs, strict=False), lambda elements: term(*elements)
    index = 0
    size = _FIRST_WINDOW
    length = min(map(len, seqs))  # read once: the caller may release a view after its last term
    while index < length:
        window = [reachable(seq[index : index + size]) for seq in seqs]
        count = min(map(len, window))
        if not count:
            break  # the caller has cut the array
        terms: list[int] | None = _backend.call_native(kernel, *window, 0, count, *args)
        if terms is None:
            break  # the kernel refused the arguments: Python takes the rest
        ahead = window[0] if len(seqs) == 1 else zip(*window, strict=False)
        for value, read, now in zip(terms, ahead, live, strict=False):
            yield value if now == read else of(now)
        index += len(terms)
        if len(terms) < count:
            for now in live:  # the elements the kernel does not take, if they are still there
                yield of(now)
                break
            index += 1
        size = min(2 * size, _LAST_WINDOW)
    for now in live:
        yield of(now)


def optional_u64(value: object) -> bool:
    """Whether ``value`` is None or an ``int`` in ``[0, 2**64 - 1]``."""
    return value is None or is_u64(value)


def is_base(value: object) -> bool:
    """Whether ``value`` is an ``int`` (not a ``bool``) in ``[2, 36]``."""
    return type(value) is int and 2 <= value <= 36
