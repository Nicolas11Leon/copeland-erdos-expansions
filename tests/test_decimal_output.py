"""Decimal texts of dyadic intervals since 4.2.0 (#433): those of 4.1.0, computed another way.

``iv_to_decimal_bounds``, ``iv_to_decimal_rounded`` and ``iv_to_decimal_enclosure`` multiply the
endpoints by ``5**digits`` and shift them by ``bits - digits`` (``_scaled_endpoints``), and format
one text when both endpoints round to the same integer. 4.1.0 multiplied each endpoint by
``10**digits``, shifted it by ``bits`` and formatted both texts. This test compares the texts
with that formula on intervals of both signs, across zero, degenerate, narrow and wider than one
unit, with ``bits`` below, at and above ``digits`` (so the shift is negative, zero and positive)
and endpoints on decimal boundaries and ties of ``"nearest"``. The places run on both sides of
the native threshold of 600, so ``ceexp-core`` answers the longer ones under ``rust``.
"""

from __future__ import annotations

import random
import unittest

from ceexp.compute import interval_ops as io

MODES = ("truncate", "floor", "ceil", "nearest")
BITS = (0, 1, 2, 3, 7, 10, 33, 64, 65, 129, 700, 2100)
PLACES = (0, 1, 2, 3, 9, 20, 64, 300, 599, 600, 601, 650, 1000)


def _text(scaled: int, places: int) -> str:
    """``scaled * 10**-places`` written out, independently of ``_format_scaled_decimal``."""
    sign = "-" if scaled < 0 else ""
    text = str(abs(scaled)).rjust(places + 1, "0")
    return f"{sign}{text[:-places]}.{text[-places:]}" if places else f"{sign}{text}"


def _texts_4_1_0(iv: io.BinInterval, places: int, mode: str) -> tuple[str, str, bool]:
    """The formula of 4.1.0: each endpoint times ``10**places``, shifted right by ``bits``."""
    scale = 10**places
    lo, hi, k = iv.lo * scale, iv.hi * scale, iv.bits
    if mode == "floor" or (mode == "truncate" and iv.lo >= 0):
        a, b = lo >> k, hi >> k
    elif mode == "ceil" or (mode == "truncate" and iv.hi <= 0):
        a, b = -(-lo >> k), -(-hi >> k)
    elif mode == "truncate":  # across zero: the floor of lo and the ceiling of hi
        a, b = lo >> k, -(-hi >> k)
    else:  # half-up: floor(x * 10**places + 1/2)
        a, b = (2 * lo + (1 << k)) >> (k + 1), (2 * hi + (1 << k)) >> (k + 1)
    return _text(a, places), _text(b, places), a == b


def _intervals(rng: random.Random, bits: int, places: int) -> list[io.BinInterval]:
    one = 1 << bits
    lows = [0, 1, -1, one, -one]
    for _ in range(2):
        # Reals near 2**24 and below 1, of either sign.
        for v in ((rng.getrandbits(64) << bits) >> 40, rng.getrandbits(bits)):
            lows.append(v if rng.getrandbits(1) else -v)
    # A tie of "nearest" is an odd multiple of 2**-(places + 1) and a decimal boundary a
    # multiple of 2**-places: both are on the grid of bits from there on.
    odd = 2 * rng.randrange(1_000) + 1
    if bits > places:
        lows += [odd << (bits - places - 1), -(odd << (bits - places - 1))]
    if bits >= places:
        lows += [odd << (bits - places), -(odd << (bits - places))]
    widths = (0, 1, 2, rng.randrange(1_000), one + 3)
    return [io.BinInterval(lo, lo + w, bits) for lo in lows for w in widths]


class TestDecimalOutput(unittest.TestCase):
    def test_texts_of_4_1_0(self) -> None:
        rng = random.Random(433)
        checked = 0
        for bits in BITS:
            for places in PLACES:
                for iv in _intervals(rng, bits, places):
                    label = f"[{iv.lo}, {iv.hi}] / 2**{bits} at {places} places"
                    texts = {mode: _texts_4_1_0(iv, places, mode) for mode in MODES}
                    for mode in MODES:
                        got = io.iv_to_decimal_rounded(iv, places, mode)
                        self.assertEqual(got, texts[mode], f"{label}, {mode}")
                        if got[2] and places < io._NATIVE_MIN_DIGITS:
                            self.assertIs(got[0], got[1], f"{label}, {mode}: formatted twice")
                    self.assertEqual(io.iv_to_decimal_bounds(iv, places), texts["truncate"], label)
                    enclosure = (texts["floor"][0], texts["ceil"][1])
                    self.assertEqual(io.iv_to_decimal_enclosure(iv, places), enclosure, label)
                    checked += 1
        self.assertEqual(checked, 8_390)

    def test_errors(self) -> None:
        iv = io.BinInterval(1, 2, 3)
        for digits in (-1, -700):
            with self.assertRaisesRegex(ValueError, "digits must be non-negative"):
                io.iv_to_decimal_bounds(iv, digits)
            with self.assertRaisesRegex(ValueError, "digits must be non-negative"):
                io.iv_to_decimal_enclosure(iv, digits)
            for mode in (*MODES, "up"):
                with self.assertRaisesRegex(ValueError, "digits must be non-negative"):
                    io.iv_to_decimal_rounded(iv, digits, mode)
        for digits in (3, 700):
            with self.assertRaisesRegex(ValueError, "unsupported rounding mode: 'up'"):
                io.iv_to_decimal_rounded(iv, digits, "up")


if __name__ == "__main__":
    unittest.main()
