"""``ceexp.compute._elementary``: the optimal enclosures of the elementary functions, and the bounds they rest on.

Three kinds of check, none of which trusts the code under test:

- every kernel returns ``v`` and ``u`` with ``|2**w f - v| < u``. At few bits the roundings are large beside the values, so the
  bounds are checked where they are tightest, against ``tests/elementary_oracle.py``;
- the enclosures equal the optimal ones of the oracle on seeded points and intervals: tiny, wide, next to the exact values,
  around the multiples of pi/2, on exact roots and past the cap of large ends. ``CEEXP_FUZZ_EXAMPLES`` sets how many;
- the optimal enclosure at scale ``p`` is the one at ``p + k`` rounded outward, whatever the algorithm. That checks thousands
  of bits without an oracle, and each method of ``ln`` and ``atan`` against the other.
"""

from __future__ import annotations

import os
import random
import sys
import unittest
from collections.abc import Callable, Iterator
from contextlib import nullcontext
from fractions import Fraction
from math import isqrt
from pathlib import Path
from typing import Any
from unittest import mock

from ceexp import _backend
from ceexp.compute import _elementary as elementary
from ceexp.compute.constants import exp_interval, pi_interval
from ceexp.compute.interval_ops import BinInterval
from ceexp.compute.transcendentals import (
    atan_interval,
    cos_interval,
    ln_interval,
    pow_real_interval,
    sin_cos_interval,
    sin_interval,
    tan_interval,
)

TESTS = Path(__file__).resolve().parent
if str(TESTS) not in sys.path:
    sys.path.insert(0, str(TESTS))
import elementary_oracle as oracle  # noqa: E402

EXAMPLES = int(os.environ.get("CEEXP_FUZZ_EXAMPLES", "40"))
CAP = elementary.CAP
SCALES = (0, 1, 5, 16, 53, 64, 65, 128, 200, 330, 500)
UNARY: dict[str, Callable[[BinInterval, int], BinInterval]] = {
    "exp": exp_interval,
    "ln": ln_interval,
    "sin": sin_interval,
    "cos": cos_interval,
    "tan": tan_interval,
    "atan": atan_interval,
}

Dyadic = tuple[int, int, int]  # lo, hi, bits
Ends = tuple[int, int]


def _capped(ends: Ends, p: int) -> Ends:
    """The ends ``floor(2**p min)`` and ``ceil(2**p max)`` with ``p + CAP`` significant bits past ``2**CAP``."""
    lo, hi = ends
    a = max(0, abs(lo if lo >= 0 else lo + 1).bit_length() - p - CAP)
    b = max(0, abs(hi - 1 if hi > 0 else hi).bit_length() - p - CAP)
    return lo >> a << a, -(-hi >> b << b)


def _optimal(name: str, boxes: tuple[Dyadic, ...], p: int) -> Ends | None:
    """The oracle's enclosure; None when a pole of the tangent lies inside."""
    try:
        return _capped(oracle.optimal(name, boxes, p), p)
    except AssertionError:
        return None


def _enclosure(name: str, box: Dyadic, p: int) -> Ends | None:
    try:
        out = UNARY[name](BinInterval(*box), p)
    except ZeroDivisionError:
        return None
    assert out.bits == p and type(out.lo) is type(out.hi) is int
    return out.lo, out.hi


def _power(x: Dyadic, y: Dyadic, p: int) -> Ends:
    out = pow_real_interval(BinInterval(*x), BinInterval(*y), p)
    assert out.bits == p and type(out.lo) is type(out.hi) is int
    return out.lo, out.hi


class TestKernels(unittest.TestCase):
    """The bounds of docs/elementary_functions.md, where roundings are large beside the values."""

    def check(self, name: str, q: Fraction, w: int, v: int, u: int) -> Fraction:
        """The share of the bound ``u`` that the error of ``v`` takes, with the error known to a thousandth of a unit: next to
        an axis the second order of a step takes all of its bound but the units of the roundings."""
        guard = 24
        while True:
            lo, hi = oracle.enclosure(name, (q,), max(0, w + guard))
            if w + guard >= 0 and (hi - lo) << 10 < 1 << guard:
                break
            guard = 2 * guard + 8
        share = Fraction(max(abs(lo - (v << guard)), abs(hi - (v << guard))), u << guard)
        self.assertLess(share, 1, (name, q, w, v, u))
        return share

    def test_series_and_reductions(self) -> None:
        rng = random.Random(1)
        worst = dict.fromkeys(("exp", "versin", "sine", "atanh", "atan", "ln", "angle"), Fraction(0))

        def note(kind: str, share: Fraction) -> None:
            worst[kind] = max(worst[kind], share)

        for _ in range(60 * EXAMPLES):
            w = rng.randrange(8, 60)
            s = rng.randrange(1, 9)
            t = rng.randrange(7 * (1 << w) // 10)
            v, m = elementary._exp(t, w, s)
            note("exp", self.check("exp", Fraction(t, 1 << w), w, v, m << s))
            t = rng.randrange(2 << w)
            u, m = elementary._versin(t, w, s)
            note("versin", self.check("cos", Fraction(t, 1 << w), w, (1 << w) - u, m << 2 * s))
            if t < 3 << w:  # the sine is positive up to pi
                sin, err = elementary._sine(u, w, m << 2 * s)
                note("sine", self.check("sin", Fraction(t, 1 << w), w, sin, err))
            z = rng.randrange(-(1 << w - 2), (1 << w - 2) + 1)
            v, m = elementary._odd_series(z, w, -1)
            note("atan", self.check("atan", Fraction(z, 1 << w), w, v, m))
            v, m = elementary._odd_series(z, w, 1)  # 2 atanh z = ln((1 + z) / (1 - z))
            note("atanh", self.check("ln", Fraction((1 << w) + z, (1 << w) - z), w, 2 * v, 2 * m))
        for _ in range(12 * EXAMPLES):
            w = rng.choice((rng.randrange(24, 60), rng.randrange(60, 500)))
            y = (1 << w) + rng.getrandbits(w)
            v, m = elementary._ln(y, w)
            note("ln", self.check("ln", Fraction(y, 1 << w), w, v, m))
            n, d = rng.getrandbits(w), rng.randrange(1 << w - 1, 1 << w)
            if rng.random() < 0.5:
                n, d = d, max(1, n)
            v, m = elementary._angle(n, d, w)
            note("angle", self.check("atan", Fraction(n, d), w, v, m))
        for kind, share in worst.items():  # bounds that are met, and not a hundred times too large either
            self.assertGreater(share, Fraction(1, 25), (kind, float(share)))

    def test_long_sums(self) -> None:
        """The exponential and the cosine with the first bits of their argument by binary splitting, which the lengths of
        ``test_series_and_reductions`` do not reach."""
        rng = random.Random(6)
        worst = {"exp": Fraction(0), "versin": Fraction(0)}
        taken = 0
        with mock.patch.object(elementary, "SPLIT", (600, 600)):
            for _ in range(EXAMPLES):
                w = rng.randrange(600, 1200)
                s = elementary._steps(w)
                t = rng.randrange(7 * (1 << w) // 10) >> rng.choice((0, 0, 0, 5, 20, 40, 300))
                parts = elementary._split(t, w, False)
                v, m = elementary._exp(t, w, s)
                share = self.check("exp", Fraction(t, 1 << w), w, v, m << (parts[2] if parts else s))
                if parts:
                    self.assertLessEqual(parts[2], s)
                    worst["exp"] = max(worst["exp"], share)
                    taken += 1
                t = rng.randrange(2 << w) >> rng.choice((0, 0, 0, 5, 20, 40, 300))
                parts = elementary._split(t, w, True)
                u, m = elementary._versin(t, w, s)
                share = self.check("cos", Fraction(t, 1 << w), w, (1 << w) - u, m << 2 * (parts[2] if parts else s))
                if parts:
                    self.assertLessEqual(parts[2], s)
                    worst["versin"] = max(worst["versin"], share)
                    taken += 1
        self.assertGreater(worst["exp"], Fraction(1, 5))
        self.assertGreater(worst["versin"], Fraction(1, 5))
        self.assertTrue(EXAMPLES < taken < 2 * EXAMPLES)

    def test_points(self) -> None:
        rng = random.Random(2)
        for _ in range(20 * EXAMPLES):
            e = rng.choice((0, 3, 30, 64, 300))
            n = max(1, rng.getrandbits(max(1, e + rng.choice((-20, -3, 0, 1, 5, 12)))))
            w = rng.choice((8, 20, 64, 128, 260, 330, 700))
            step = rng.randrange(1, 9)
            gap = elementary._narrow(step, e, 8)  # any gap below 1/32 will do; the narrower, the finer the second value
            relative = elementary._narrow(step, n.bit_length() - 1, 8)
            q, q2 = Fraction(n, 1 << e), Fraction(n + gap, 1 << e)
            for name, kernel, first, second in (
                ("exp", elementary._exp_point, n, gap),
                ("exp", elementary._exp_point, -n - gap, gap),
                ("ln", elementary._ln_point, n, relative),
                ("ln", elementary._ln_point, n + relative, -relative),
                ("atan", elementary._atan_point, n, gap),
            ):
                v, u, w2, v2, u2 = kernel(first, second, e, w)
                self.check(name, Fraction(first, 1 << e), w2, v, u)
                self.check(name, Fraction(first + second, 1 << e), w2, v2, u2)
            turn, w2, at, other = elementary._sin_cos_point(n, gap, e, w)
            if turn >= 0:
                self.assertEqual(turn, oracle._quarter_turns(q))
                self.check("sin", q, w2, *at[:2])
                self.check("cos", q, w2, *at[2:])
                if other is not None:
                    self.assertEqual(turn, oracle._quarter_turns(q2))
                    self.check("sin", q2, w2, *other[:2])
                    self.check("cos", q2, w2, *other[2:])


    def test_points_next_to_a_multiple_of_a_quarter_turn(self) -> None:
        """Where the distance ``z`` is below ``2**(-w/3)``, the two values are ``z`` and ``1 - z**2/2``, without a series. The
        error passes one unit below a large multiple, where that of pi and the one of the last shift add up."""
        rng = random.Random(3)
        pi = oracle.enclosure("pi", (), 700)[0]
        series = mock.Mock(side_effect=elementary._versin)
        worst = [Fraction(0), Fraction(0)]
        count = 0
        with mock.patch.object(elementary, "_versin", series):
            for _ in range(20 * EXAMPLES):
                w = rng.randrange(8, rng.choice((60, 300)))
                e = rng.randrange(w // 4, 2 * w)
                k = rng.choice((rng.randrange(13), 2 * 7 ** rng.randrange(40) // 11))
                n = (k * pi >> (701 - e)) + rng.choice((1, -1)) * rng.getrandbits(rng.randrange(1, max(2, e - w // 4)))
                gap = elementary._narrow(rng.randrange(4), e, 8)
                if n <= 0:
                    continue
                series.reset_mock()
                turn, w2, at, other = elementary._sin_cos_point(n, gap, e, w)
                if turn < 0 or series.called:
                    continue
                count += 1
                q, q2 = Fraction(n, 1 << e), Fraction(n + gap, 1 << e)
                self.assertEqual(turn, oracle._quarter_turns(q))
                shares = self.check("sin", q, w2, *at[:2]), self.check("cos", q, w2, *at[2:])
                worst = [max(pair) for pair in zip(worst, shares)]
                if other is not None:
                    self.assertEqual(turn, oracle._quarter_turns(q2))
                    self.check("sin", q2, w2, *other[:2])
                    self.check("cos", q2, w2, *other[2:])
        self.assertGreater(count, 2 * EXAMPLES)
        self.assertGreater(min(worst), Fraction(1, 3), worst)  # bounds of 3 units for errors that pass 1

    def test_ends_that_the_other_function_decides(self) -> None:
        """A value within its error of 1 or of -1 takes its ends from the other one, and only where that is small enough. Every
        cosine within ``b`` units of a short one, with the sine that goes with it, at few bits and both ways round."""
        decided = 0
        for w in range(3, 10):
            for c, b in ((c, b) for c in range(-9, 10) for b in (1, 2, 5, 11) if abs(c) < 1 << w - 1):
                s, a = isqrt((1 << 2 * w) - c * c), 2
                pairs = []  # the cosines x / 2**(w + 2) that these errors allow, and the squares of their sines over 4**(w + 2)
                for x in range(4 * (c - b) + 1, 4 * (c + b)):
                    y = (1 << 2 * w + 4) - x * x
                    if x and max(0, s - a) ** 2 < y / 16 < (s + a) ** 2:
                        pairs.append((x, y))
                for p in range(w + 3):
                    for v in (s, -s):
                        out = elementary._wave_ends((v, a, c, b), w, p)
                        self.assertEqual(elementary._wave_ends((c, b, v, a), w, p), out and out[::-1])
                        for x, y in pairs if out is not None else ():
                            root = isqrt((y << 2 * p) >> 2 * w + 4)
                            sine = (root, root + 1) if v > 0 else (-root - 1, -root)
                            self.assertEqual(out, (sine, ((x << p) >> w + 2, -(-(x << p) >> w + 2))), (w, p, v, c, b, x))
                            decided += 1
        self.assertGreater(decided, 1000)


class TestOptimalEnclosures(unittest.TestCase):
    def test_unary_functions_against_the_oracle(self) -> None:
        for name in UNARY:
            rng = random.Random(f"elementary {name}")
            for p in SCALES:
                for box in oracle.boxes(name, rng, p + rng.randrange(3), EXAMPLES // 2):
                    self.assertEqual(_enclosure(name, box, p), _optimal(name, (box,), p), (name, box, p))

    def test_real_powers_against_the_oracle(self) -> None:
        rng = random.Random("elementary pow")
        for p in SCALES:
            for x, y in oracle.powers(rng, p, EXAMPLES):
                self.assertEqual(_power(x, y, p), _optimal("pow", (x, y), p), (x, y, p))

    def test_exact_powers(self) -> None:
        rng = random.Random("exact powers")
        for _ in range(10 * EXAMPLES):
            k = rng.randrange(4)
            root, shift = rng.randrange(1, 40), rng.randrange(-6, 7)
            x = Fraction(root) ** (1 << k) * Fraction(2) ** (shift << k)
            u = rng.choice((-5, -3, -1, 0, 1, 2, 3, 7))
            e = max(0, -shift << k)
            n = int(x * (1 << e))
            p = rng.choice((0, 1, 7, 64, 200))
            value = (Fraction(root) * Fraction(2) ** shift) ** u * (1 << p)
            self.assertEqual(_power((n, n, e), (u, u, k), p), _capped((value.__floor__(), value.__ceil__()), p), (x, u, k, p))
        self.assertEqual(_power((1, 9, 0), (0, 0, 0), 10), (1 << 10, 1 << 10))
        self.assertEqual(_power((4, 4, 2), (-5, 7, 1), 10), (1 << 10, 1 << 10))
        self.assertEqual(_power((4, 9, 0), (-1, 1, 1), 1), (0, 6))  # [1/3, 3]

    def test_values_that_are_exact(self) -> None:
        for p in (0, 1, 64, 5000):
            one = 1 << p
            for name, point, want in (("exp", 0, one), ("ln", 1, 0), ("sin", 0, 0), ("cos", 0, one), ("tan", 0, 0), ("atan", 0, 0)):
                for e in (0, 200):
                    self.assertEqual(_enclosure(name, (point << e, point << e, e), p), (want, want), (name, p, e))

    def test_next_to_the_exact_values(self) -> None:
        """Arguments at ``2**-k`` of the exact value, where ``f`` lies closer to a multiple of ``2**-p`` than any fixed number of guard bits."""
        for k in (3, 20, 64, 200, 1500):
            for p in (0, 1, 20, 63, 64, 200, 401):
                for n in (1, -1, 3, -3):
                    x = Fraction(n, 1 << k)
                    for name in UNARY:
                        q = 1 + x if name == "ln" else x
                        e = q.denominator.bit_length() - 1
                        box = (q.numerator, q.numerator, e)
                        if k <= 200:
                            self.assertEqual(_enclosure(name, box, p), _optimal(name, (box,), p), (name, box, p))
                        else:  # one unit wide, on the side that the sign of the first term says
                            base = 1 << p if name in ("exp", "cos") else 0
                            below = n < 0 or name == "cos"
                            self.assertEqual(_enclosure(name, box, p), (base - below, base - below + 1), (name, n, k, p))
        tiny = (1, 1, 1000)
        self.assertEqual(_power(((1 << 1000) + 1,) * 2 + (1000,), tiny, 64), (1 << 64, (1 << 64) + 1))
        self.assertEqual(_power(((1 << 1000) - 1,) * 2 + (1000,), tiny, 64), ((1 << 64) - 1, 1 << 64))
        self.assertEqual(_power(((4 << 700) + 1,) * 2 + (700,), (1, 1, 1), 64), (2 << 64, (2 << 64) + 1))
        self.assertEqual(_power(((4 << 700) - 1,) * 2 + (700,), (1, 1, 1), 64), ((2 << 64) - 1, 2 << 64))

    def test_short_numbers_at_huge_scales(self) -> None:
        """They take the time of their own bits: a power of two as long as these scales would not fit in memory."""
        for e in (10**6, 1 << 40, (1 << 63) - 1, 1 << 70):
            for p in (0, 1, 64, 1000):
                one = 1 << p
                w = p + e.bit_length() + 40
                ln2 = oracle.enclosure("ln2", (), w)
                for n in (1, 3, (1 << 200) + 1):
                    for name in UNARY:
                        if name == "ln":  # ln n - e ln 2
                            ln = oracle.enclosure("ln", (Fraction(n),), w)
                            low = ln[0] - e * ln2[1] >> w - p
                            self.assertEqual(low, ln[1] - e * ln2[0] >> w - p)
                            self.assertEqual(_enclosure(name, (n, n, e), p), (low, low + 1), (n, e, p))
                            continue
                        base = one if name in ("exp", "cos") else 0
                        below = name == "cos"
                        self.assertEqual(_enclosure(name, (n, n, e), p), (base - below, base + (not below)), (name, n, e, p))
                        below = name != "cos" or below
                        self.assertEqual(_enclosure(name, (-n - 1, -n, e), p), (base - below, base + (not below)), (name, n, e, p))
                    for name in ("exp", "sin", "tan", "atan"):
                        base = one if name == "exp" else 0
                        self.assertEqual(_enclosure(name, (-1, n, e), p), (base - 1, base + 1), (name, n, e, p))
                    # x**y = 1 + y ln x + ..., for any x that is not next to 1
                    for x, grows in (((3, 3, 10), False), ((3, 3, 2), False), ((5, 5, 2), True), ((3, 3, 0), True), ((n + 2, n + 2, e), False)):
                        size = 0 if x[2] != e else 200
                        y = (n, n, e + size)
                        self.assertEqual(_power(x, y, p), (one - (not grows), one + grows), (x, y, p))
                        self.assertEqual(_power(x, (-n, -n, e + size), p), (one - grows, one + (not grows)), (x, y, p))
        for e in (1 << 40, 1 << 62):
            f = e.bit_length() - 3
            for p in (4, 64, 300):
                self.assertEqual(_power((1, 1, e), (1, 1, f), p), (1 << p - 4,) * 2)
                self.assertEqual(_power((3, 3, e), (1, 1, f), p), _optimal("pow", ((3, 3, 0), (1, 1, f)), p - 4))
                self.assertEqual(_power((3, 5, e), (1, 1, 0), p), (0, 1))
        self.assertEqual(_power((1, 1, 1), (3, 3, 1 << 40), 64), ((1 << 64) - 1, 1 << 64))

    def test_a_narrow_interval_with_a_unit_inside(self) -> None:
        """One evaluation gives both ends of an interval of a few units of ``2**-e``. Here ``f`` passes a multiple of ``2**-p``
        between two neighbours, so the two ends are not those of one point."""
        rng = random.Random(4)
        for name, least, most in (("exp", -3, 3), ("ln", 1, 9), ("sin", 0, 1), ("cos", 0, 3), ("tan", 0, 1), ("atan", 0, 20)):
            rises = name != "cos"
            for p in (3, 9, 20, 45, 100):
                e = 2 * p + 40
                first, last = (oracle.value(name, (Fraction(x),), p)[0] for x in (least, most))
                k = rng.randint(min(first, last) + 1, max(first, last))
                lo, hi = least << e, most << e
                while hi - lo > 1:  # floor(2**p f) is below k on one side and k or more on the other
                    mid = lo + hi >> 1
                    if (oracle.value(name, (Fraction(mid, 1 << e),), p)[0] >= k) == rises:
                        hi = mid
                    else:
                        lo = mid
                for box in ((lo, hi, e), (lo - 2, hi, e), (lo, hi + 3, e)):
                    self.assertEqual(_enclosure(name, box, p), (k - 1, k + 1), (name, box, p))
                for n in (lo, hi):
                    self.assertEqual(_enclosure(name, (n, n, e), p), (k - 1, k) if (n == lo) == rises else (k, k + 1), (name, n, e, p))

    def test_around_the_multiples_of_a_quarter_turn(self) -> None:
        for e in (10, 64, 300):
            pi = oracle.enclosure("pi", (), e + 40)[0]
            for k in (1, 2, 3, 4, 5, 6, 7, 10**6 + 1):
                n = k * pi >> 41  # the last multiple of 2**-e below k pi / 2
                for sign in (1, -1):
                    lo, hi = sorted((sign * n, sign * (n + 1)))
                    for p in (0, 30, 200):
                        for box in ((lo, lo, e), (hi, hi, e), (lo, hi, e), (lo - 5, lo, e), (hi, hi + 5, e), (lo - 99, hi + 70, e)):
                            for name in ("sin", "cos", "tan"):
                                self.assertEqual(_enclosure(name, box, p), _optimal(name, (box,), p), (name, box, p))

    def test_wide_intervals(self) -> None:
        one = 1 << 40
        self.assertEqual(_enclosure("sin", (0, 10, 0), 40), (-one, one))
        self.assertEqual(_enclosure("cos", (0, 10, 0), 40), (-one, one))
        self.assertEqual(_enclosure("sin", (-(10**30), 10**30, 3), 40), (-one, one))
        self.assertEqual(_enclosure("cos", (-1, 1, 0), 40), _optimal("cos", ((-1, 1, 0),), 40))
        self.assertIsNone(_enclosure("tan", (-1, 3, 0), 40))
        self.assertIsNone(_enclosure("tan", (-(10**30), 10**30, 3), 40))
        self.assertEqual(_enclosure("exp", (-(10**30), 0, 0), 40), (0, one))
        self.assertEqual(_enclosure("exp", (-(10**30), -(10**29), 0), 40), (0, 1))
        self.assertEqual(_enclosure("atan", (-(10**30), 10**30, 0), 40), _optimal("atan", ((-(10**30), 10**30, 0),), 40))
        self.assertEqual(_enclosure("ln", (1, 1 << 200, 100), 40), _optimal("ln", ((1, 1 << 200, 100),), 40))

    def test_large_ends_keep_a_bounded_number_of_bits(self) -> None:
        for p in (0, 64, 500):
            for x in (88, 89, 90, 5000, 10**6):  # 2**128 lies between exp(88) and exp(89)
                out = exp_interval(BinInterval(x, x, 0), p)
                digits = out.lo // (out.lo & -out.lo)
                self.assertLessEqual(digits.bit_length(), p + CAP)
                unit = 1 << max(0, out.lo.bit_length() - p - CAP)
                self.assertEqual(out.hi - out.lo, unit)
            for x, y in ((3, 100), (3, 10**5), (10**9, 77)):
                exact = x**y << p
                self.assertEqual(_power((x, x, 0), (y, y, 0), p), _capped((exact, exact), p))

    def test_large_ends_next_to_a_power_of_two(self) -> None:
        """Tangents of ``2**200 (1 - 2**-k)``, with either sign: the end above has one bit more than the value."""
        w = 900
        half_pi = oracle.enclosure("pi", (), w)[0] >> 1
        for k in (3, 100, 140, 150):
            t = (1 << 200) - (1 << 200 - k)
            for sign in (1, -1):
                x = half_pi - sign * ((1 << w) // t - (1 << w) // (3 * t**3))
                for p in (0, 8, 13, 23, 64):
                    want = _optimal("tan", ((x, x, w),), p)
                    self.assertEqual(_enclosure("tan", (x, x, w), p), want, (k, sign, p))
                    if k >= p + CAP:
                        self.assertIn(sign << 200 + p, want or ())

    def test_errors(self) -> None:
        one = BinInterval(1, 1, 0)
        for fn in (*UNARY.values(), sin_cos_interval, lambda x, bits: pow_real_interval(x, x, bits)):
            with self.assertRaisesRegex(ValueError, "bits must be non-negative"):
                fn(one, -1)
        for lo in (0, -1):
            with self.assertRaisesRegex(ValueError, r"ln\(x\) requires strictly positive interval \(lo > 0\)"):
                ln_interval(BinInterval(lo, 1, 0), 10)
            with self.assertRaisesRegex(ValueError, r"real power x\*\*y requires x > 0"):
                pow_real_interval(BinInterval(lo, 1, 0), one, 10)
        with self.assertRaisesRegex(ZeroDivisionError, "interval divisor contains zero"):
            tan_interval(BinInterval(1, 2, 0), 10)


class TestTheAlgorithmDoesNotShow(unittest.TestCase):
    """The enclosure is a property of the function: neither the scale it is computed at, nor the method, nor the calls before
    may change it."""

    def arguments(self, seed: int, p: int) -> Iterator[tuple[str, Dyadic]]:
        rng = random.Random(seed)
        for name in UNARY:
            for width in (0, 3, 1 << p // 3):
                yield name, (n := rng.getrandbits(p + 34), n + width, p + 32)
            if name in ("sin", "cos", "tan"):  # next to a multiple of pi/2, and around one
                pi = pi_interval(p + 40).lo
                for width in (0, 1, 1 << p // 3):
                    yield name, (n := (rng.randrange(1, 50) * pi >> 9) - width // 2, n + width, p + 32)

    def test_a_coarser_scale_rounds_a_finer_one(self) -> None:
        for p in (100, 1000, 3000, 9000):
            for name, box in self.arguments(p, p):
                fine = _enclosure(name, box, p + 77)
                coarse = _enclosure(name, box, p)
                if fine is None:
                    self.assertIsNone(coarse)
                else:
                    self.assertEqual(coarse, _capped((fine[0] >> 77, -(-fine[1] >> 77)), p), (name, box, p))
            x, y = ((n := random.Random(p).getrandbits(p + 33) | 1, n + 3, p + 32) for _ in range(2))
            low, high = _power(x, y, p + 77)
            self.assertEqual(_power(x, y, p), (low >> 77, -(-high >> 77)))

    def test_no_series_next_to_a_multiple_of_a_quarter_turn(self) -> None:
        """An interval of ``pi`` has such ends, and there one of the two values is so near 1 that no fixed number of guard bits
        tells it from 1: the other one does, and it takes a reduction alone."""
        refuse = mock.Mock(side_effect=AssertionError("a series"))
        points = mock.Mock(side_effect=elementary._sin_cos_point)
        with _backend.force_stdlib(), mock.patch.multiple(elementary, _versin=refuse, _sin_cos_point=points):
            for p in (64, 1000, 5000):
                pi = pi_interval(p + 40).lo
                for k in range(1, 9):
                    n = k * pi >> 9  # over 2**(p + 32)
                    for lo, hi in ((n, n), (n, n + 1), (n + 1, n + 3), (-n - 1, -n)):
                        points.reset_mock()
                        sin, cos = elementary.sin_cos(lo, hi, p + 32, p)
                        self.assertLessEqual(points.call_count, 4)
                        for low, high in (sin, cos):
                            self.assertLessEqual(high - low, 2)
                        near_one = sin if k % 2 else cos
                        self.assertIn(1 << p, (near_one[1], -near_one[0]))

    def test_both_methods_of_ln_and_atan_agree(self) -> None:
        for p in (40, 300, 700):
            for name, box in self.arguments(p, p):
                outs = set()
                for direct in (32, 10**9):
                    with mock.patch.object(elementary, "DIRECT", direct):
                        outs.add(_enclosure(name, box, p))
                self.assertEqual(len(outs), 1, (name, box, p))

    def test_both_ways_to_sum_the_series_agree(self) -> None:
        for p in (600, 1500, 4000):
            for name, box in self.arguments(p + 4, p):
                outs = set()
                for split in ((600, 600), (10**9, 10**9)):
                    with mock.patch.object(elementary, "SPLIT", split):
                        outs.add(_enclosure(name, box, p))
                self.assertEqual(len(outs), 1, (name, box, p))

    def test_the_number_type_does_not_matter(self) -> None:
        if _backend.gmpy2 is None:
            self.skipTest("gmpy2 is not in use")
        for p in (40, 700):
            for name, box in self.arguments(p + 1, p):
                outs = set()
                for limit in (0, 10**9):
                    with mock.patch.object(elementary, "MPZ_BITS", limit):
                        outs.add(_enclosure(name, box, p))  # which checks that the ends are ints
                self.assertEqual(len(outs), 1, (name, box, p))

    def test_earlier_calls_do_not_matter(self) -> None:
        cases = [case for p in (64, 900) for case in self.arguments(p + 2, p)]
        fresh = []
        for name, box in cases:
            with mock.patch.dict(elementary._kept, clear=True):
                fresh.append(_enclosure(name, box, box[2] - 32))
        self.assertEqual([_enclosure(name, box, box[2] - 32) for name, box in reversed(cases)], fresh[::-1])

    def test_the_constants_kept_are_bounded(self) -> None:
        with mock.patch.dict(elementary._kept, clear=True), mock.patch.object(elementary, "KEEP", 1000):
            for w in (10, 500, 990, 3000, 700):
                lo, hi = oracle.enclosure("ln2", (), w + 40)
                self.assertEqual({lo >> 40, hi >> 40}, {elementary._constant("ln2", w)})
                self.assertLessEqual(elementary._kept["ln2", 0][0], 1000)

    def test_python_and_gmpy2_agree(self) -> None:
        for p in (64, 450, 2000):
            for name, box in self.arguments(p + 3, p):
                with _backend.force_stdlib():
                    want = _enclosure(name, box, p)
                context: Any = _backend.force_backend("gmpy2") if _backend.gmpy2 is not None else nullcontext()
                with context:
                    self.assertEqual(_enclosure(name, box, p), want, (name, box, p))


if __name__ == "__main__":
    unittest.main()
