"""Concatenation and constant padding of ranges in pure Python (V421-3.3, #508).

Without ``ceexp-core``, ``concat_digits`` and ``pad_const`` went through the general loop of
``pad_func`` for a ``range`` too. A range of non-negative integers in base 10 now takes joins of
``map(str, ...)``: one without ``max_digits``, and with it blocks that stop at the cut, with the
zeros between terms cut to it as well (audit S12). Every output must be that of the general
loop, which this file calls directly as the oracle.
"""

from __future__ import annotations

import random
import sys
import unittest
from typing import Any
from unittest import mock

from ceexp._backend import force_backend
from ceexp.operators import positional
from ceexp.operators.positional import concat_digits, pad_const, pad_func


def _terms_the_loop_formats(seq: range, zeros: int, max_digits: int) -> int:
    """How many terms of ``seq`` the general loop formats before it reaches ``max_digits``."""
    total = count = 0
    for count, term in enumerate(seq, start=1):
        if count > 1:
            total += zeros
            if total >= max_digits:
                return count - 1
        total += len(str(term))
        if total >= max_digits:
            return count
    return count


def _dispatch(seq: range, zeros: int, max_digits: int | None) -> tuple[str, int, bool]:
    """``pad_const``'s digits, the terms formatted on the way, and whether the general loop
    answered: ``str`` and ``pad_func`` are watched in the module."""
    formatted = 0
    looped = False

    def counting_str(value: object) -> str:
        nonlocal formatted
        formatted += 1
        return str(value)

    def watched_loop(*args: Any, **kwargs: Any) -> str:
        nonlocal looped
        looped = True
        return pad_func(*args, **kwargs)

    with mock.patch.object(positional, "str", counting_str, create=True), mock.patch.object(positional, "pad_func", watched_loop):
        text = pad_const(seq, zeros, max_digits=max_digits)
    return text, formatted, looped


class RangeConcatenationTests(unittest.TestCase):
    def test_outputs_of_the_general_loop(self) -> None:
        rng = random.Random(508)
        cases = 0
        with force_backend("stdlib"):
            for _ in range(1600):
                start = rng.choice((0, 1, 7, 99, 10**6, 2**64 - 3, 10**30, -5))
                step = rng.choice((1, 1, 2, 13, 1000, -1, -7))
                length = rng.choice((0, 1, 2, 10, 300))
                seq = range(start, start + step * length, step)
                terms = rng.choice((None, None, 0, 1, 5, 299, 10**30, True))
                digits = rng.choice((None, 0, 1, 7, 100, 5000))
                zeros = rng.choice((0, 1, 3))
                for fn, gap in ((concat_digits, 0), (lambda s, **kw: pad_const(s, zeros, **kw), zeros)):
                    with self.subTest(seq=seq, terms=terms, digits=digits, zeros=gap):
                        try:
                            expected: str | type[BaseException] = pad_func(seq, lambda _j, g=gap: g, max_terms=terms, max_digits=digits)
                        except ValueError as exc:
                            expected = type(exc)
                        if isinstance(expected, str):
                            self.assertEqual(fn(seq, max_terms=terms, max_digits=digits), expected)
                        else:
                            with self.assertRaises(expected):
                                fn(seq, max_terms=terms, max_digits=digits)
                    cases += 1
        self.assertEqual(cases, 3200)

    def test_the_limit_of_str_of_int(self) -> None:
        # Below the interpreter's limit every term formats; above it the general loop answers,
        # and raises only at a term it reaches.
        self.addCleanup(sys.set_int_max_str_digits, sys.get_int_max_str_digits())
        sys.set_int_max_str_digits(640)
        big = 10**640  # 641 digits: one past the limit, where the range crosses it
        seq = range(big - 2, big + 3)
        with force_backend("stdlib"):
            self.assertEqual(concat_digits(seq, max_digits=10), str(big - 2)[:10])
            with self.assertRaises(ValueError):
                concat_digits(seq)
            self.assertEqual(concat_digits(range(5, 9)), "5678")

    def test_zero_counts_that_only_a_cut_bounds(self) -> None:
        # The zeros between two terms are cut to max_digits and built only for two terms, as the
        # loop does: 2**32 zeros would otherwise ask for 4 GiB, and 2**64 would overflow.
        with force_backend("stdlib"):
            for zeros in (1 << 32, (1 << 64) - 1, 1 << 64):
                for seq in (range(5, 6), range(0, 3), range(7, 100, 3), range(2**64 - 3, 2**64 + 2)):
                    for terms in (None, 0, 1, 2, 50):
                        for digits in (0, 1, 2, 7, 50, 2000):
                            with self.subTest(zeros=zeros, seq=seq, terms=terms, digits=digits):
                                expected = pad_func(seq, lambda _j, g=zeros: g, max_terms=terms, max_digits=digits)
                                self.assertEqual(pad_const(seq, zeros, max_terms=terms, max_digits=digits), expected)
                self.assertEqual(pad_const(range(5, 6), zeros), "5")
                self.assertEqual(pad_const(range(0, 10), zeros, max_terms=1), "0")
            # Past sys.maxsize zeros between two terms, both raise.
            with self.assertRaises(OverflowError):
                pad_func(range(3), lambda _j: 1 << 64)
            with self.assertRaises(OverflowError):
                pad_const(range(3), 1 << 64)

    def test_a_cut_formats_about_the_terms_that_the_loop_reaches(self) -> None:
        # With max_digits the terms are joined in blocks that stop at the cut, not max_digits
        # terms at once: twenty-digit terms, ranges across many decades in either direction, and
        # zeros between terms.
        cases = (
            (range(10**19, 10**19 + 10**6), 0, 2000),
            (range(10**19 + 10**6, 10**19, -1), 3, 2000),
            (range(1, 10**12), 0, 10**5),
            (range(10**6, 0, -1), 0, 10**5),
            (range(1, 10**30), 2, 10**4),
            (range(10**30, 0, -1), 0, 10**4),
            (range(7, 10**9, 13), 5, 77777),
            (range(0, 10**6), 50, 2000),
        )
        with force_backend("stdlib"):
            for seq, zeros, digits in cases:
                with self.subTest(seq=seq, zeros=zeros, digits=digits):
                    text, formatted, looped = _dispatch(seq, zeros, digits)
                    self.assertEqual(text, pad_func(seq, lambda _j, g=zeros: g, max_digits=digits))
                    self.assertFalse(looped)
                    self.assertGreater(formatted, 0)
                    self.assertLessEqual(formatted, 2 * _terms_the_loop_formats(seq, zeros, digits) + 2)

    def test_short_cuts_and_long_terms_keep_the_loop(self) -> None:
        # A cut that holds few terms, terms past 128 bits under a cut, and a single term cost less
        # in the general loop, which answers them.
        cases = (
            (range(1, 10**6), 0, 9),
            (range(10**19, 10**19 + 10**6), 0, 100),
            (range(0, 10**6), 1 << 32, 2000),
            (range(10**60, 10**60 + 10**6), 0, 10**5),
            (range(5, 6), 0, None),
        )
        with force_backend("stdlib"):
            for seq, zeros, digits in cases:
                with self.subTest(seq=seq, zeros=zeros, digits=digits):
                    text, _formatted, looped = _dispatch(seq, zeros, digits)
                    self.assertEqual(text, pad_func(seq, lambda _j, g=zeros: g, max_digits=digits))
                    self.assertTrue(looped)

    def test_other_bases_and_iterators_keep_the_loop(self) -> None:
        with force_backend("stdlib"):
            self.assertEqual(concat_digits(range(10, 13), base=16), "ABC")
            self.assertEqual(concat_digits(iter(range(3)), max_terms=2), "01")
            with self.assertRaises(ValueError):
                concat_digits(range(3), max_terms=-1)
            with self.assertRaises(ValueError):
                concat_digits(range(-2, 2))


if __name__ == "__main__":
    unittest.main()
