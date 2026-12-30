"""Exact rationals in a compact batch: numerators of a common scale (#445).

A :class:`ScaledRationalBatch` keeps a sequence of exact rationals ``x_i`` as the numerators
``n_i = x_i * scale`` of one positive integer ``scale``, packed as signed 64-bit integers in an
``array('q')``: 8 bytes a row, where a list of ``Fraction`` objects takes about a hundred. A
value that is not a multiple of ``1 / scale``, or whose numerator does not fit in 64 bits, is an
*exception*: its row holds a marker, and the value is kept beside the array as a ``Fraction``,
with its row in a second ``array('q')``. Every value comes back exactly, as a ``Fraction``.

The reductions run on the packed integers, with one quotient by the scale at the end:
``sum`` and ``mean`` of the batch, ``maximum`` and ``minimum`` with every index that attains
them (exact ties), and ``window_sums`` and ``window_means`` of every window of consecutive
rows, which return batches themselves (the means at ``width`` times the scale of the sums), so a
million windows build no ``Fraction``. When the exceptions have small denominators (a few thirds
among decimals), the windows are numerators of the least common multiple of the scale and of
those denominators, and stay packed too.

The batch holds rationals only: an ``int``, a ``Fraction``, or an ``NLPReal`` known to be an
exact rational. A ``float``, a ``bool`` or another real raises ``TypeError``: a binary float is
no measurement in exact decimal, and a real known only through intervals has no row. A batch
keeps no label, no callback and no graph; appending is the only way it changes.

Guarantee: Exact.
"""

from __future__ import annotations

from array import array
from bisect import bisect_left, bisect_right
from collections.abc import Iterable, Iterator
from fractions import Fraction
from itertools import accumulate, chain, islice
from math import lcm
from operator import itemgetter, sub
from struct import Struct
from typing import TYPE_CHECKING, overload

if TYPE_CHECKING:
    from ceexp.compute.real import NLPReal

__all__ = ["ScaledRationalBatch"]

# The marker of an exception row; regular numerators lie in [_LOW, _HIGH].
_MARK = -(1 << 63)
_LOW = _MARK + 1
_HIGH = (1 << 63) - 1

# Numerators read from an iterable, or written into an array, at a time (#512): a construction
# from a range or an iterator holds one chunk beside the array instead of a list of every
# numerator, which took about 36 bytes a row on top of the 8 of the array.
_CHUNK = 1 << 10
# A chunk of a range written straight into the array: the native "q" of struct is the C long long
# of array("q"), and packing from the arguments is about twice as fast as array("q", a range).
_PACK_CHUNK = Struct(f"{_CHUNK}q").pack_into
_INT = frozenset((int,))


def _as_fraction(value: object) -> Fraction:
    """``value`` as an exact ``Fraction``: an ``int``, a ``Fraction`` or a rational ``NLPReal``."""
    if isinstance(value, bool) or isinstance(value, float):
        raise TypeError(f"a ScaledRationalBatch holds exact rationals, not {type(value).__name__}")
    if isinstance(value, int):
        return Fraction(int(value))
    if isinstance(value, Fraction):
        return value if type(value) is Fraction else Fraction(value.numerator, value.denominator)
    exact = getattr(value, "exact_rational", None)
    if isinstance(exact, Fraction):
        return exact
    raise TypeError(f"a ScaledRationalBatch holds exact rationals, not {type(value).__name__}")


def _window_sums(nums: array[int], width: int) -> Iterator[int]:
    """The sums of the windows of ``width`` consecutive integers of ``nums``: differences of
    two running sums, one ``width`` rows ahead, with no list of prefix sums."""
    ahead = islice(accumulate(nums), width - 1, None)
    behind = chain((0,), accumulate(nums))
    return map(sub, ahead, behind)


class ScaledRationalBatch:
    """Exact rationals as the 64-bit numerators of a common ``scale``, with exceptions."""

    __slots__ = ("_exception_rows", "_exception_values", "_numerators", "_scale")

    def __init__(self, scale: int, values: Iterable[int | Fraction | NLPReal] = ()) -> None:
        if type(scale) is not int:
            raise TypeError("scale must be an int")
        if scale < 1:
            raise ValueError("scale must be a positive int")
        self._scale = scale
        self._numerators = array("q")
        # The rows of the exceptions in increasing order, and their exact values. Appending keeps
        # the rows sorted, and the two flat sequences take about 16 bytes an exception, where a
        # dict from row to value took 70 to 90 (its table, and an int key for each row).
        self._exception_rows = array("q")
        self._exception_values: list[Fraction] = []
        if isinstance(values, (list, tuple)):
            # A sized input fills an array of its exact length: appending one row at a time
            # leaves the slack of a growing array, about 6 %.
            nums = array("q", [0]) * len(values)
            rows = self._exception_rows
            exact = self._exception_values
            for i, value in enumerate(values):
                kind = type(value)
                q = value if kind is Fraction else Fraction(value) if kind is int else _as_fraction(value)
                scaled, rest = divmod(q.numerator * scale, q.denominator)
                if not rest and _LOW <= scaled <= _HIGH:
                    nums[i] = scaled
                else:
                    rows.append(i)
                    exact.append(q)
                    nums[i] = _MARK
            self._numerators = nums
        else:
            self.extend(values)

    @classmethod
    def from_numerators(cls, scale: int, numerators: Iterable[int]) -> ScaledRationalBatch:
        """The batch of the values ``n / scale`` for the integers ``n`` of ``numerators``.

        The fast way in when the values are already scaled: inside 64 bits they are packed
        as they come, in one pass of ``array``; the others become exceptions. A list, a tuple
        or an ``array('q')`` is packed whole; a ``range`` inside 64 bits fills an array of its
        length, and any other iterable is read a chunk at a time, so that neither needs a list
        of the numerators beside the array (#512).
        """
        batch = cls(scale)
        if isinstance(numerators, array) and numerators.typecode == "q":
            items: array[int] | list[int] | tuple[int, ...] = numerators
        elif isinstance(numerators, (list, tuple)):
            items = numerators
            if not all(type(n) is int for n in items):
                raise TypeError("numerators must be ints")
        else:
            batch._pack(numerators)
            return batch
        try:
            packed: array[int] | None = array("q", items)
        except OverflowError:
            packed = None
        if packed is not None and _MARK not in packed:
            batch._numerators = packed
            return batch
        nums = batch._numerators
        rows = batch._exception_rows
        exact = batch._exception_values
        for n in items:
            if _LOW <= n <= _HIGH:
                nums.append(n)
            else:
                rows.append(len(nums))
                exact.append(Fraction(n, scale))
                nums.append(_MARK)
        return batch

    def _pack(self, numerators: Iterable[int]) -> None:
        """Pack ``numerators``, neither a list, a tuple nor an ``array('q')``, into this empty
        batch, with the rows, exceptions and errors of 4.2.0, which read them into a list first.

        A ``range`` inside 64 bits fills an array of its exact length, a chunk at a time. Any
        other iterable is read a chunk at a time, and a chunk inside 64 bits without a marker
        joins the array in one pass, which grows as ``extend`` grows it (by about 1/16). A
        numerator that is not an ``int`` raises ``TypeError`` once the iterable has ended, as
        after the list of 4.2.0: until then an error of the iterable itself comes first.
        """
        if type(numerators) is range:
            # len() raises OverflowError past sys.maxsize rows, as list() did; every numerator
            # lies between the first and the last.
            count = len(numerators)
            if count and _LOW <= numerators[0] <= _HIGH and _LOW <= numerators[-1] <= _HIGH:
                if count < _CHUNK:
                    self._numerators = array("q", list(numerators))
                    return
                nums = array("q", [0]) * count
                full = count - count % _CHUNK
                for start in range(0, full, _CHUNK):
                    _PACK_CHUNK(nums, start * nums.itemsize, *numerators[start : start + _CHUNK])
                nums[full:] = array("q", list(numerators[full:]))
                self._numerators = nums
                return
        it = iter(numerators)
        nums = self._numerators
        rows = self._exception_rows
        exact = self._exception_values
        scale = self._scale
        while True:
            chunk = list(islice(it, _CHUNK))
            if not set(map(type, chunk)) <= _INT:
                if len(chunk) == _CHUNK:
                    list(it)  # the rest, read before the error as by the list of 4.2.0
                raise TypeError("numerators must be ints")
            packed = _MARK not in chunk
            if packed:
                try:
                    nums.fromlist(chunk)
                except OverflowError:
                    packed = False
            if not packed:
                for n in chunk:
                    if _LOW <= n <= _HIGH:
                        nums.append(n)
                    else:
                        rows.append(len(nums))
                        exact.append(Fraction(n, scale))
                        nums.append(_MARK)
            if len(chunk) < _CHUNK:
                return

    @property
    def scale(self) -> int:
        """The common denominator of the packed numerators."""
        return self._scale

    @property
    def exception_count(self) -> int:
        """The number of rows kept beside the array, as ``Fraction``."""
        return len(self._exception_values)

    def append(self, value: int | Fraction | NLPReal) -> None:
        """Add one exact rational at the end."""
        q = _as_fraction(value)
        scaled, rest = divmod(q.numerator * self._scale, q.denominator)
        if not rest and _LOW <= scaled <= _HIGH:
            self._numerators.append(scaled)
        else:
            self._exception_rows.append(len(self._numerators))
            self._exception_values.append(q)
            self._numerators.append(_MARK)

    def extend(self, values: Iterable[int | Fraction | NLPReal]) -> None:
        """Add exact rationals at the end, in order."""
        for value in values:
            self.append(value)

    def __len__(self) -> int:
        return len(self._numerators)

    @overload
    def __getitem__(self, index: int) -> Fraction: ...

    @overload
    def __getitem__(self, index: slice) -> ScaledRationalBatch: ...

    def __getitem__(self, index: int | slice) -> Fraction | ScaledRationalBatch:
        if isinstance(index, slice):
            rows = range(len(self._numerators))[index]
            out = ScaledRationalBatch(self._scale)
            out._numerators = self._numerators[index]
            if self._exception_rows and rows:
                # The exceptions from the least to the greatest row of the slice, those on its
                # rows, at their places in the slice (in reverse order for a negative step).
                lo = bisect_left(self._exception_rows, min(rows[0], rows[-1]))
                hi = bisect_right(self._exception_rows, max(rows[0], rows[-1]))
                picked = [
                    (rows.index(row), value)
                    for row, value in zip(self._exception_rows[lo:hi], self._exception_values[lo:hi])
                    if row in rows
                ]
                if rows.step < 0:
                    picked.reverse()
                out._exception_rows = array("q", [j for j, _ in picked])
                out._exception_values = [value for _, value in picked]
            return out
        n = self._numerators[index]
        if n == _MARK:
            row = range(len(self._numerators))[index]
            return self._exception_values[bisect_left(self._exception_rows, row)]
        return Fraction(n, self._scale)

    def __iter__(self) -> Iterator[Fraction]:
        """The values of the rows that the batch holds when the iteration begins: rows appended
        meanwhile, as ``b.extend(b)`` or ``b.extend(iter(b))`` append them, are left out, so
        that extending a batch by itself doubles it instead of never ending (#499)."""
        scale = self._scale
        # The rows of the exceptions are those of the markers, in the same order; appended
        # exceptions go after them, so the markers of the first rows take the first values.
        exact = iter(self._exception_values)
        for n in islice(self._numerators, len(self._numerators)):
            yield next(exact) if n == _MARK else Fraction(n, scale)

    def __repr__(self) -> str:
        return (
            f"ScaledRationalBatch(scale={self._scale}, rows={len(self._numerators)}, "
            f"exceptions={len(self._exception_values)})"
        )

    def _regular_sum(self) -> int:
        """The sum of the packed numerators, the markers left out."""
        return sum(self._numerators) - _MARK * len(self._exception_values)

    def sum(self) -> Fraction:
        """The exact sum of every value: one sum of integers, one quotient, and the exceptions."""
        total = Fraction(self._regular_sum(), self._scale)
        for value in self._exception_values:
            total += value
        return total

    def mean(self) -> Fraction:
        """The exact mean of every value; ``ValueError`` for an empty batch."""
        if not self._numerators:
            raise ValueError("mean of an empty ScaledRationalBatch")
        return self.sum() / len(self._numerators)

    def _extreme(self, largest: bool) -> tuple[Fraction, list[int]]:
        if not self._numerators:
            raise ValueError("extreme of an empty ScaledRationalBatch")
        nums = self._numerators
        exceptions = len(self._exception_values)
        best: Fraction | None = None
        indices: list[int] = []
        if exceptions < len(nums):
            # The regular rows compare as integers; a marker is the least int64, so it never
            # wins a maximum, and a minimum skips it.
            if largest:
                top = max(nums)
            elif exceptions:
                top = min(n for n in nums if n != _MARK)
            else:
                top = min(nums)
            best = Fraction(top, self._scale)
            i = nums.index(top)
            while True:
                indices.append(i)
                try:
                    i = nums.index(top, i + 1)
                except ValueError:
                    break
        for i, value in zip(self._exception_rows, self._exception_values):
            if best is None or (value > best if largest else value < best):
                best, indices = value, [i]
            elif value == best:
                indices.append(i)
        assert best is not None
        indices.sort()
        return best, indices

    def maximum(self) -> tuple[Fraction, list[int]]:
        """The largest value and every index that holds it, in increasing order (exact ties)."""
        return self._extreme(True)

    def minimum(self) -> tuple[Fraction, list[int]]:
        """The smallest value and every index that holds it, in increasing order (exact ties)."""
        return self._extreme(False)

    def _common_scale(self) -> tuple[int, array[int]] | None:
        """The least common multiple ``L`` of the scale and of the denominators of the
        exceptions, with every value as a numerator of ``L``, when they all fit in 64 bits (as
        for a few thirds among decimals); None otherwise, and for a batch without exceptions."""
        values = self._exception_values
        if not values:
            return None
        # The multiple only grows as denominators join it, and past scale * 2**20 the compact
        # path is out: stop there instead of building the multiple of every denominator, which
        # incompatible ones make huge (#507). The chunks double from 8, so that a few denominators
        # decide a hard batch while many go through the loop of math.lcm in an easy one.
        common = self._scale
        limit = common << 20
        start, size = 0, 8
        while start < len(values):
            common = lcm(common, *(q.denominator for q in values[start : start + size]))
            if common > limit:
                return None
            start += size
            size = min(size * 2, 4096)
        factor = common // self._scale
        # The exceptions first: they are few, and one past 64 bits ends the attempt.
        exceptions = array("q")
        for q in self._exception_values:
            scaled = q.numerator * (common // q.denominator)
            if not _LOW <= scaled <= _HIGH:
                return None
            exceptions.append(scaled)
        try:
            # The markers become 0 here; their rows take the numerators of the exceptions.
            nums = array("q", (0 if n == _MARK else n * factor for n in self._numerators))
        except OverflowError:
            return None
        for i, scaled in zip(self._exception_rows, exceptions):
            nums[i] = scaled
        return common, nums

    def window_sums(self, width: int) -> ScaledRationalBatch:
        """The exact sums of the ``len(self) - width + 1`` windows of ``width`` consecutive rows,
        as a batch.

        The windows are differences of running sums, in passes of ``itertools`` and ``array``,
        at the scale of the batch; when the batch has exceptions whose values, and those of every
        row, are numerators within 64 bits of the least common multiple of the scale and of their
        denominators (a few thirds among decimals), at that multiple, so that the result has no
        exception. Otherwise a window with an exception, or whose numerator leaves 64 bits,
        becomes an exception of the result.
        """
        if type(width) is not int:
            raise TypeError("width must be an int")
        if width < 1:
            raise ValueError("width must be a positive int")
        out = ScaledRationalBatch(self._scale)
        if len(self._numerators) < width:
            return out
        common = self._common_scale()
        if common is not None:
            out._scale, rescaled = common
            try:
                packed_common: array[int] | None = array("q", _window_sums(rescaled, width))
            except OverflowError:
                packed_common = None
            if packed_common is not None and _MARK not in packed_common:
                out._numerators = packed_common
                return out
            out._scale = self._scale
        nums = self._numerators
        positions = self._exception_rows
        exact = self._exception_values
        if exact:
            nums = array("q", nums)
            for i in positions:
                nums[i] = 0
        try:
            packed: array[int] | None = array("q", _window_sums(nums, width))
        except OverflowError:
            packed = None
        if packed is None:
            # A window leaves 64 bits: every window as an integer, then the same marks.
            sums: array[int] | list[int] = list(_window_sums(nums, width))
            windows = array("q", [0]) * len(sums)
        else:
            sums = windows = packed
        scale = self._scale
        rows = out._exception_rows
        values = out._exception_values
        # The windows that hold an exception, in increasing order: the starts within width - 1
        # rows before each exception. Each such window takes the running sum of the exceptions
        # inside it, which each exception enters and leaves once.
        count = len(positions)
        extra = Fraction(0)
        entered = left = 0
        start = 0
        for p in positions:
            first = max(start, p - width + 1)
            last = min(p, len(sums) - 1)
            for s in range(first, last + 1):
                while entered < count and positions[entered] < s + width:
                    extra += exact[entered]
                    entered += 1
                while positions[left] < s:
                    extra -= exact[left]
                    left += 1
                rows.append(s)
                values.append(Fraction(sums[s], scale) + extra)
            start = max(start, last + 1)
        # The other windows hold their integer sums, unless one left 64 bits or is the marker:
        # those become exceptions too, merged in row order with the windows above.
        if packed is None or _MARK in windows:
            more: list[tuple[int, Fraction]] = []
            k = 0
            for s, value in enumerate(sums):
                while k < len(rows) and rows[k] < s:
                    k += 1
                if k < len(rows) and rows[k] == s:
                    continue
                if _LOW <= value <= _HIGH:
                    windows[s] = value
                else:
                    more.append((s, Fraction(value, scale)))
            if more:
                merged = sorted(chain(zip(rows, values), more), key=itemgetter(0))
                rows = out._exception_rows = array("q", [s for s, _ in merged])
                out._exception_values = [value for _, value in merged]
        for s in rows:
            windows[s] = _MARK
        out._numerators = windows
        return out

    def window_means(self, width: int) -> ScaledRationalBatch:
        """The exact means of the windows of :meth:`window_sums`, as a batch of ``width`` times
        its scale: the same numerators, so no quotient is taken."""
        sums = self.window_sums(width)
        out = ScaledRationalBatch(sums._scale * width)
        out._numerators = sums._numerators
        out._exception_rows = sums._exception_rows
        out._exception_values = [value / width for value in sums._exception_values]
        return out
