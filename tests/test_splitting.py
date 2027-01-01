"""``ceexp.compute._splitting``: long sums by binary splitting, and the bounds they rest on.

The bounds of ``docs/elementary_functions.md``, section 4.7, are checked where the roundings are large beside the values: at few
bits, without guard bits and with short leaves. The exact values are rational sums, or come from ``tests/elementary_oracle.py``."""

from __future__ import annotations

import os
import random
import sys
import unittest
from fractions import Fraction
from math import factorial
from pathlib import Path
from typing import Any
from unittest import mock

from ceexp import _backend
from ceexp.compute import _splitting as splitting
from ceexp.compute import constants

TESTS = Path(__file__).resolve().parent
if str(TESTS) not in sys.path:
    sys.path.insert(0, str(TESTS))
import elementary_oracle as oracle  # noqa: E402

EXAMPLES = int(os.environ.get("CEEXP_FUZZ_EXAMPLES", "40"))
NEVER, ALWAYS = (10**9, 10**9), (0, 0)  # when to split


def _divide(e: tuple[int, int], atanh: tuple[int, int]) -> Any:
    """With other sizes from which the constants split their sums."""
    return mock.patch.multiple(splitting, DIVIDE_E=e, DIVIDE_ATANH=atanh)


def _error(name: str, q: Fraction, w: int, v: int | Fraction, factor: Fraction = Fraction(1)) -> tuple[Fraction, Fraction]:
    """Between which two numbers ``2**w factor f(q) - v`` lies, less than a thousandth apart."""
    guard = 24
    while True:
        lo, hi = oracle.enclosure(name, (q,), w + guard)
        if (hi - lo) << 10 < 1 << guard:
            return Fraction(lo, 1 << guard) * factor - v, Fraction(hi, 1 << guard) * factor - v
        guard *= 2


class TestParts(unittest.TestCase):
    def test_the_levels_hold_the_powers_of_the_halves(self) -> None:
        for leaf in (2, 3, 5, 16):
            for n in range(1, 200):
                parts = {n}
                for k, even, odd in splitting.levels(3, n, leaf):
                    halves = {size >> 1 for size in parts}
                    self.assertLessEqual(halves, {k, k + 1})
                    self.assertEqual(even, 3**k)
                    self.assertIn(odd, (0, 3 ** (k + 1)))
                    self.assertTrue(odd or k + 1 not in halves, (n, leaf))
                    parts = halves | {size - (size >> 1) for size in parts}
                self.assertLessEqual(max(parts), leaf)

    def test_log2_factorial(self) -> None:
        for n in (*range(300), 1000, 12_345):
            size = factorial(n).bit_length()
            self.assertLess(splitting._log2_factorial(n), max(1, size))
            self.assertLess(size, splitting._log2_factorial(n) + n // 32 + 13)

    def test_a_block_is_off_by_less_than_it_says(self) -> None:
        rng = random.Random(2)
        worst = {False: Fraction(0), True: Fraction(0)}
        for _ in range(10 * EXAMPLES):
            keep = rng.randrange(1, rng.choice((12, 60, 400)))
            low = rng.choice((1, 1, 2, rng.randrange(1, 40)))
            h = low + rng.randrange(rng.choice((1, 4, 2 * low + 1, 60)))
            m = (1 << h - low) - rng.choice((0, 0, rng.randrange((1 << h - low) + 1)))
            turn = rng.random() < 0.5
            with mock.patch.object(splitting, "LEAF", rng.choice((2, 2, 3, 16))):
                q, t, c = splitting._block(m, h, low, keep, turn)
            term, total, k = Fraction(1), Fraction(0), 0
            while abs(term) * 2 ** (keep + 20) > 1:
                k += 1
                term *= Fraction(-m if turn else m, (2 * k * (2 * k + 1) if turn else k) << h)
                total += term
            share = abs(Fraction(t, q << c) - total) * 2**keep
            self.assertLess(share + Fraction(1, 1 << 19), 1, (m, h, low, keep, turn))
            worst[turn] = max(worst[turn], share)
        self.assertGreater(worst[False], Fraction(1, 10))
        self.assertGreater(worst[True], Fraction(1, 40))


class TestValues(unittest.TestCase):
    def wave(self, x: int, w: int, end: int, turn: bool) -> tuple[Fraction, Fraction]:
        """Between which two numbers the error of the real part lies, in units of ``2**-w``."""
        wave, rest = splitting.wave(x, w, end, turn)
        self.assertLess(rest, 1 << w - end)
        self.assertTrue(not rest or end < w)
        return _error("cos" if turn else "exp", Fraction(x - rest, 1 << w), w, splitting.real(wave, 1 << w, 0))

    def test_a_wave_is_never_above_the_value(self) -> None:
        rng = random.Random(3)
        worst = {False: Fraction(0), True: Fraction(0)}
        for _ in range(10 * EXAMPLES):
            w = rng.randrange(splitting.SHORT + 1, rng.choice((20, 40, 200, 1000)))
            size = w - splitting.SHORT
            x = rng.choice((rng.getrandbits(size) | 1, 1 << size - 1, (1 << size) - 1 - (rng.getrandbits(size) >> size // 2 + 1)))
            end = rng.choice((w, w, rng.randrange(splitting.SHORT, w) + 1))
            x = max(1, x >> rng.choice((0, 0, 0, rng.randrange(size)))) << (0 if end == w else w - end)
            x &= (1 << size) - 1
            if w - x.bit_length() >= end:
                continue  # it takes nothing off
            turn = rng.random() < 0.5
            (re, im, den, e), rest = splitting.wave(x, w, end, turn)
            # As a fraction, before any rounding: in units of 2**-(w + 6).
            q, unit = Fraction(x - rest, 1 << w), Fraction(2) ** (w + 6 - e) / den
            low, high = _error("cos" if turn else "exp", q, w + 6, re * unit)
            self.assertGreater(low, 0, (x, w, end, turn))
            self.assertLess(high, 1, (x, w, end, turn))
            if turn:
                low, high = _error("sin", q, w + 6, im * unit)
                self.assertLess(max(-low, high), 1, (x, w, end))
            low, high = self.wave(x, w, end, turn)
            self.assertGreaterEqual(high, 0, (x, w, end, turn))
            self.assertLess(high, Fraction(102, 100), (x, w, end, turn))
            if x.bit_length() > w // 2 + 2:  # nearer to 1 the value is almost a whole number of units
                self.assertGreater(low, 0)
            worst[turn] = max(worst[turn], low)
        self.assertGreater(min(worst.values()), Fraction(95, 100))

    def test_the_guard_bits_cover_the_errors_of_the_blocks(self) -> None:
        """Without them each block may cost the 10.1 units of the proof, and the last steps cost 3."""
        rng = random.Random(4)
        most = Fraction(0)
        for _ in range(10 * EXAMPLES):
            w = rng.randrange(40, 1500)
            x, turn = rng.getrandbits(w - splitting.SHORT) | 1, rng.random() < 0.5
            with mock.patch.object(splitting, "GUARD", 0), mock.patch.object(splitting, "_block", wraps=splitting._block) as block:
                low, high = self.wave(x, w, w, turn)
            share = max(abs(low), abs(high)) / (Fraction(101, 10) * block.call_count + 3)
            self.assertLess(share, 1, (x, w, turn))
            most = max(most, share)
        self.assertGreater(most, Fraction(1, 10))

    def test_both_ways_to_the_constants(self) -> None:
        rng = random.Random(5)
        number = [int] if _backend.gmpy2 is None else [int, _backend.gmpy2.mpz]
        worst = Fraction(0)
        for i in range(4 * EXAMPLES):
            w, kind = rng.randrange(1, rng.choice((20, 300, 1500))), number[i % len(number)]
            q = rng.choice((2, 3, 26, 4801, 8749, rng.randrange(2, 1 << 30)))
            for split in (NEVER, ALWAYS):
                with _divide(split, split), mock.patch.object(splitting, "FACTORS", rng.choice((1, 2, 5, 128))):
                    a, e = splitting.atanh_inverse(kind(q), w), splitting.e(kind(1), w)
                self.assertIs(type(a), kind)
                low, high = _error("ln", Fraction(q + 1, q - 1), w, a, Fraction(1, 2))  # 2 atanh(1/q)
                self.assertGreater(high, 0, (q, w, split))
                self.assertLess(high, Fraction(3, 2), (q, w, split))
                worst = max(worst, low)
                low, high = _error("exp", Fraction(1), w, e)
                self.assertGreater(high, 0, (w, split))
                self.assertLess(high, Fraction(3, 2), (w, split))
        self.assertGreater(worst, Fraction(9, 10))


class TestConstants(unittest.TestCase):
    def test_the_enclosures_are_optimal(self) -> None:
        for name, interval in (("pi", constants.pi_interval), ("e", constants.e_interval), ("ln2", constants.ln2_interval)):
            exact = oracle.enclosure("exp", (Fraction(1),), 6000)[0] if name == "e" else oracle.enclosure(name, (), 6000)[0]
            for splits in ((NEVER, NEVER), (ALWAYS, ALWAYS), (splitting.DIVIDE_E, splitting.DIVIDE_ATANH)):
                with _divide(*splits):
                    for bits in (*range(70), 200, *(size - 32 + i for size in (400, 700, 1100, 5500) for i in (-1, 0, 1)), 5800):
                        iv = interval(bits)
                        floor = exact >> 6000 - bits
                        self.assertEqual((iv.lo, iv.hi, iv.bits), (floor, floor + 1, bits), name)
                        self.assertIs(type(iv.lo), int)
                        self.assertIs(type(iv.hi), int)
            with self.assertRaises(ValueError):
                interval(-1)

    def test_the_bounds_of_each_sum(self) -> None:
        for name, bounds in (("pi", constants._pi), ("e", constants._e), ("ln2", constants._ln2)):
            exact = oracle.enclosure("exp", (Fraction(1),), 2100)[0] if name == "e" else oracle.enclosure(name, (), 2100)[0]
            for split in (NEVER, ALWAYS):
                with _divide(split, split):
                    for w in (*range(1, 120), 500, 900, 1713, 2028):  # at the last two, short divisions leave e short by more than 1
                        lo, hi = bounds(w)
                        self.assertLessEqual(lo << 2100 - w, exact, (name, w, split))
                        self.assertLess(exact, hi << 2100 - w, (name, w, split))

    def test_more_bits_when_the_first_ones_do_not_decide(self) -> None:
        calls = []

        def value(w: int) -> tuple[int, int]:
            calls.append(w)
            v = (5 << w) + 7  # 5 + 7 / 2**w: an interval around it holds a whole number of units until the error is small
            return (v - 9, v + 1) if w < 200 else (v, v + 1)

        iv = constants._optimal(3, value)
        self.assertEqual((iv.lo, iv.hi, iv.bits), (40, 41, 3))
        self.assertEqual(calls, [35, 67, 131, 259])


if __name__ == "__main__":
    unittest.main()
