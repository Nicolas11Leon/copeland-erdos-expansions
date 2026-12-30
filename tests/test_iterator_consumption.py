"""How batches and positional operators consume iterators (V421-1.3, #499).

A ``ScaledRationalBatch`` iterated over the array it was growing: ``b.extend(b)`` and
``b.extend(iter(b))`` kept reading the rows they appended and never ended. ``pad_func``, the
Python path of the concatenation and the paddings for iterators, read one term past
``max_terms`` before stopping, and a term even with ``max_digits=0``, so a caller's iterator lost
a term (audit S08, S12). A batch is now iterated over the rows it holds when the iteration begins,
and the terms are read through ``islice``, so that no term is read that is not used.
"""

from __future__ import annotations

import sys
import unittest
from collections.abc import Callable, Iterator
from fractions import Fraction
from typing import Any

from ceexp.experimental.batch import ScaledRationalBatch
from ceexp.operators.positional import concat_digits, pad_const, pad_func, pad_linear


class _Counted:
    """An iterator over ``values`` that counts the terms read."""

    def __init__(self, values: list[int]) -> None:
        self.values = values
        self.read = 0

    def __iter__(self) -> Iterator[int]:
        return self

    def __next__(self) -> int:
        if self.read == len(self.values):
            raise StopIteration
        self.read += 1
        return self.values[self.read - 1]


def _batches() -> dict[str, Callable[[], ScaledRationalBatch]]:
    return {
        "empty": lambda: ScaledRationalBatch(100),
        "one": lambda: ScaledRationalBatch(100, [Fraction(7, 100)]),
        "regular": lambda: ScaledRationalBatch.from_numerators(100, range(-5, 6)),
        "thirds": lambda: ScaledRationalBatch(100, [Fraction(i, 3) if i % 4 == 0 else Fraction(i, 100) for i in range(30)]),
        "past 64 bits": lambda: ScaledRationalBatch(1, [2**70, -3, Fraction(1, 7), 5]),
        "chunks": lambda: ScaledRationalBatch.from_numerators(1, range(2050)),
    }


class BatchSelfExtensionTests(unittest.TestCase):
    def test_extending_a_batch_by_itself_doubles_it(self) -> None:
        for label, make in _batches().items():
            for how in ("batch", "iterator", "generator"):
                with self.subTest(batch=label, how=how):
                    b = make()
                    before = list(b)
                    source: Any = {"batch": b, "iterator": iter(b), "generator": (v for v in b)}[how]
                    b.extend(source)
                    self.assertEqual(list(b), before + before)
                    self.assertEqual(b.exception_count, 2 * make().exception_count)

    def test_an_iterator_already_started_gives_the_rows_left(self) -> None:
        b = ScaledRationalBatch(100, [Fraction(1, 3), Fraction(1, 100), Fraction(2, 3), Fraction(3, 100)])
        it = iter(b)
        first = next(it)
        b.extend(it)
        self.assertEqual(first, Fraction(1, 3))
        self.assertEqual(list(b), [Fraction(1, 3), Fraction(1, 100), Fraction(2, 3), Fraction(3, 100), Fraction(1, 100), Fraction(2, 3), Fraction(3, 100)])

    def test_appending_while_iterating_sees_the_first_rows_only(self) -> None:
        b = ScaledRationalBatch(10, [Fraction(1, 10), Fraction(1, 3), Fraction(2, 10)])
        for value in b:
            b.append(value * 2)
        self.assertEqual(list(b), [Fraction(1, 10), Fraction(1, 3), Fraction(2, 10), Fraction(2, 10), Fraction(2, 3), Fraction(4, 10)])

    def test_a_derived_iterator_wrapping_the_batch(self) -> None:
        b = ScaledRationalBatch.from_numerators(4, range(8))
        b.extend(v * 3 for v in b if v > 0)
        self.assertEqual(len(b), 15)
        self.assertEqual(list(b)[8:], [Fraction(3 * n, 4) for n in range(1, 8)])


class PositionalConsumptionTests(unittest.TestCase):
    def test_no_term_is_read_past_the_limits(self) -> None:
        operators: dict[str, Callable[..., str]] = {
            "concat_digits": concat_digits,
            "pad_const": lambda seq, **kw: pad_const(seq, 2, **kw),
            "pad_linear": pad_linear,
            "pad_func": lambda seq, **kw: pad_func(seq, lambda j: j % 3, **kw),
        }
        for name, fn in operators.items():
            for limit in (0, 1, 2, 5, 9):
                with self.subTest(operator=name, max_terms=limit):
                    seq = _Counted(list(range(1, 10)))
                    fn(seq, max_terms=limit)
                    self.assertEqual(seq.read, limit)
                    self.assertEqual(list(seq), list(range(limit + 1, 10)))
            with self.subTest(operator=name, max_digits=0):
                seq = _Counted([5, 6, 7])
                self.assertEqual(fn(seq, max_digits=0), "")
                self.assertEqual(seq.read, 0)

    def test_the_digit_limit_reads_up_to_the_term_that_reaches_it(self) -> None:
        seq = _Counted([12, 34, 56, 78])
        self.assertEqual(concat_digits(seq, max_digits=4), "1234")
        self.assertEqual(seq.read, 2)
        seq = _Counted([12, 34, 56, 78])
        self.assertEqual(concat_digits(seq, max_digits=5), "12345")
        self.assertEqual(seq.read, 3)

    def test_limits_of_every_size_and_booleans(self) -> None:
        seq = _Counted([3, 4, 5])
        self.assertEqual(concat_digits(seq, max_terms=sys.maxsize + 10), "345")
        self.assertEqual(seq.read, 3)
        # A boolean limit keeps the meaning it had, that of the int it is.
        seq = _Counted([3, 4, 5])
        self.assertEqual(concat_digits(seq, max_terms=True), "3")
        self.assertEqual(seq.read, 1)
        seq = _Counted([3, 4, 5])
        self.assertEqual(concat_digits(seq, max_terms=False), "")
        self.assertEqual(seq.read, 0)

    def test_lists_and_ranges_give_the_same_digits(self) -> None:
        for seq in ([0, 7, 10, 2**64, 99], range(1, 200), range(5, 3000, 37)):
            for terms, digits in ((None, 300), (10, None), (3, 7), (0, None)):
                with self.subTest(seq=seq, terms=terms, digits=digits):
                    expected = "".join(str(v) for v in list(seq)[:terms])
                    expected = expected if digits is None else expected[:digits]
                    self.assertEqual(concat_digits(seq, max_terms=terms, max_digits=digits), expected)
                    self.assertEqual(concat_digits(iter(seq), max_terms=terms, max_digits=digits), expected)


if __name__ == "__main__":
    unittest.main()
