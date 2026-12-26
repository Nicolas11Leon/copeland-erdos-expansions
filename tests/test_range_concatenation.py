"""Concatenation and constant padding of ranges in pure Python (V421-3.3, #508).

Without ``ceexp-core``, ``concat_digits`` and ``pad_const`` went through the general loop of
``pad_func`` for a ``range`` too. A range of non-negative integers in base 10 now takes one join
of ``map(str, ...)``, cut first to the terms that the limits can reach (audit S12). Every output
must be that of the general loop, which this file calls directly as the oracle.
"""

from __future__ import annotations

import random
import sys
import unittest

from ceexp._backend import force_backend
from ceexp.operators.positional import concat_digits, pad_const, pad_func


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
