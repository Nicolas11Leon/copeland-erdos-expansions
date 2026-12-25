"""``ScaledRationalBatch``: exact rationals as 64-bit numerators of a common scale (#445).

Every value comes back exactly, and every reduction equals the same reduction on ``Fraction``
objects, the independent oracle of this file: on the batch of the audit of 4.1.0, whose prefix
sums have a closed form, on random batches with 0, 1 and 10 % of exceptions, at the edges of 64
bits and on windows whose sums leave them. ``tracemalloc`` counts the bytes that a batch keeps.
"""

from __future__ import annotations

import gc
import random
import tracemalloc
import unittest
from array import array
from fractions import Fraction

from ceexp.compute import NLPReal, sqrt
from ceexp.experimental import ScaledRationalBatch

try:
    from hypothesis import given, settings, strategies as st

    HAS_HYPOTHESIS = True
except ImportError:  # pragma: no cover - optional dependency
    HAS_HYPOTHESIS = False

TOP = (1 << 63) - 1
MARK = -(1 << 63)


def audit_values(count: int = 50_000) -> list[Fraction]:
    """The rationals of the audit of 4.1.0: (2i - (count - 1)) / 2^20 for 0 <= i < count."""
    return [Fraction(2 * i - (count - 1), 1 << 20) for i in range(count)]


def random_values(rng: random.Random, count: int, scale: int, exceptions: float) -> list[Fraction]:
    """Multiples of 1/scale, and a share of exceptions: other denominators and large values."""
    out = []
    for _ in range(count):
        if rng.random() < exceptions:
            if rng.random() < 0.5:
                out.append(Fraction(rng.randrange(-10**6, 10**6), rng.choice([3, 7, 11, 1000003])))
            else:
                out.append(Fraction(rng.choice([-1, 1]) * rng.randrange(1 << 64, 1 << 70), scale))
        else:
            out.append(Fraction(rng.randrange(-(10**12), 10**12), scale))
    return out


class TestValues(unittest.TestCase):
    def test_every_value_comes_back_exactly(self) -> None:
        rng = random.Random(445)
        for scale in (1, 1 << 20, 10**6, 3 * 10**9):
            for share in (0.0, 0.01, 0.1):
                values = random_values(rng, 2_000, scale, share)
                batch = ScaledRationalBatch(scale, values)
                self.assertEqual(len(batch), len(values))
                self.assertEqual(list(batch), values)
                for i in rng.sample(range(len(values)), 50):
                    self.assertEqual(batch[i], values[i])
                    self.assertEqual(batch[i - len(values)], values[i])
                self.assertEqual(list(batch[100:900:7]), values[100:900:7])
                self.assertEqual(list(batch[::-3]), values[::-3])

    def test_the_edges_of_64_bits(self) -> None:
        values = [Fraction(TOP), Fraction(-TOP), Fraction(MARK), Fraction(TOP + 1), Fraction(MARK - 1), Fraction(0), Fraction(10**40), Fraction(-1, 3)]
        batch = ScaledRationalBatch(1, values)
        self.assertEqual(list(batch), values)
        # 2^63 - 1 and its negation are rows; -2^63 (the marker), +-2^63 + 1 beyond, 10^40 and
        # -1/3 are exceptions.
        self.assertEqual(batch.exception_count, 5)
        numerators = [TOP, -TOP, MARK, TOP + 1, MARK - 1, 0, 10**40]
        packed = ScaledRationalBatch.from_numerators(1, numerators)
        self.assertEqual(list(packed), [Fraction(n) for n in numerators])
        self.assertEqual(packed.exception_count, 4)
        self.assertEqual(list(ScaledRationalBatch.from_numerators(7, array("q", [1, -2, 3]))), [Fraction(1, 7), Fraction(-2, 7), Fraction(3, 7)])
        self.assertEqual(list(ScaledRationalBatch.from_numerators(7, iter([4, 5]))), [Fraction(4, 7), Fraction(5, 7)])

    def test_appending_and_the_types_it_takes(self) -> None:
        batch = ScaledRationalBatch(4)
        batch.append(3)
        batch.append(Fraction(1, 4))
        batch.append(NLPReal(Fraction(-3, 2)))
        batch.extend([Fraction(1, 3), 0])
        self.assertEqual(list(batch), [3, Fraction(1, 4), Fraction(-3, 2), Fraction(1, 3), 0])
        self.assertEqual(batch.exception_count, 1)
        self.assertEqual(batch.scale, 4)
        self.assertEqual(repr(batch), "ScaledRationalBatch(scale=4, rows=5, exceptions=1)")
        for bad in (1.5, True, "1/2", None, sqrt(2)):
            with self.subTest(bad=bad), self.assertRaises(TypeError):
                batch.append(bad)  # type: ignore[arg-type]
        for scale in (0, -3):
            with self.assertRaises(ValueError):
                ScaledRationalBatch(scale)
        for scale in (2.0, True, Fraction(1, 2)):
            with self.assertRaises(TypeError):
                ScaledRationalBatch(scale)  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            ScaledRationalBatch.from_numerators(4, [1, 2.0])  # type: ignore[list-item]
        with self.assertRaises(TypeError):
            ScaledRationalBatch.from_numerators(4, [1, True])
        with self.assertRaises(IndexError):
            batch[5]


class TestReductions(unittest.TestCase):
    def test_the_sums_of_the_audit_against_their_closed_form(self) -> None:
        # The sum of the first m values is m (m - 50000) / 2^20.
        batch = ScaledRationalBatch.from_numerators(1 << 20, range(-49_999, 50_000, 2))
        self.assertEqual(list(batch), audit_values())
        for m in (1, 2, 3, 1_000, 24_999, 25_000, 25_001, 49_998, 49_999, 50_000):
            self.assertEqual(batch[:m].sum(), Fraction(m * (m - 50_000), 1 << 20))
        self.assertEqual(batch[:49_999].sum(), Fraction(-49_999, 1_048_576))
        self.assertEqual(batch.sum(), 0)
        self.assertEqual(batch.mean(), 0)
        self.assertEqual(batch.maximum(), (Fraction(49_999, 1 << 20), [49_999]))
        self.assertEqual(batch.minimum(), (Fraction(-49_999, 1 << 20), [0]))

    def test_sums_and_means_against_fractions(self) -> None:
        rng = random.Random(4450)
        for share in (0.0, 0.01, 0.1):
            values = random_values(rng, 5_000, 10**6, share)
            batch = ScaledRationalBatch(10**6, values)
            self.assertEqual(batch.sum(), sum(values, Fraction(0)))
            self.assertEqual(batch.mean(), sum(values, Fraction(0)) / len(values))
        with self.assertRaises(ValueError):
            ScaledRationalBatch(3).mean()

    def test_windows_against_fractions(self) -> None:
        rng = random.Random(4451)
        for share in (0.0, 0.01, 0.1):
            values = random_values(rng, 1_200, 10**6, share)
            batch = ScaledRationalBatch(10**6, values)
            for width in (1, 2, 7, 100, 1_199, 1_200):
                expected = [sum(values[i : i + width], Fraction(0)) for i in range(len(values) - width + 1)]
                sums = batch.window_sums(width)
                self.assertEqual(sums.scale % 10**6, 0)
                self.assertEqual(list(sums), expected)
                means = batch.window_means(width)
                self.assertEqual(means.scale, sums.scale * width)
                self.assertEqual(list(means), [s / width for s in expected])
            self.assertEqual(len(batch.window_sums(1_201)), 0)
        for width in (0, -1):
            with self.assertRaises(ValueError):
                ScaledRationalBatch(2, [1, 2]).window_sums(width)
        with self.assertRaises(TypeError):
            ScaledRationalBatch(2, [1, 2]).window_sums(1.0)  # type: ignore[arg-type]

    def test_windows_at_a_common_multiple_of_the_scale(self) -> None:
        # Thirds among decimals: every window is a numerator of 3 * 10^6, so the result keeps
        # no exception; a value of 1/1000003 makes the multiple too large, and the windows with
        # it become exceptions at the scale of the batch.
        rng = random.Random(4453)
        values = [Fraction(rng.randrange(-(10**9), 10**9), 10**6) for _ in range(3_000)]
        for i in range(17, 3_000, 101):
            values[i] += Fraction(1, 3)
        batch = ScaledRationalBatch(10**6, values)
        self.assertGreater(batch.exception_count, 0)
        for width in (1, 50, 1_000):
            expected = [sum(values[i : i + width], Fraction(0)) for i in range(len(values) - width + 1)]
            sums = batch.window_sums(width)
            self.assertEqual((sums.scale, sums.exception_count), (3 * 10**6, 0))
            self.assertEqual(list(sums), expected)
            means = batch.window_means(width)
            self.assertEqual((means.scale, means.exception_count), (3 * 10**6 * width, 0))
            self.assertEqual(list(means), [s / width for s in expected])
        values[5] = Fraction(1, 1_000_003)
        far = ScaledRationalBatch(10**6, values)
        sums = far.window_sums(50)
        self.assertEqual(sums.scale, 10**6)
        self.assertEqual(list(sums), [sum(values[i : i + 50], Fraction(0)) for i in range(len(values) - 49)])

    def test_windows_that_leave_64_bits(self) -> None:
        # Numerators near 2^62: two of them pass 2^63, so those windows become exceptions.
        numerators = [(1 << 62) + 5, (1 << 62) + 7, -3, (1 << 62), -(1 << 62), -(1 << 62) - 9]
        batch = ScaledRationalBatch.from_numerators(3, numerators)
        values = [Fraction(n, 3) for n in numerators]
        for width in (1, 2, 3):
            expected = [sum(values[i : i + width], Fraction(0)) for i in range(len(values) - width + 1)]
            self.assertEqual(list(batch.window_sums(width)), expected)
            self.assertEqual(list(batch.window_means(width)), [s / width for s in expected])
        self.assertGreater(batch.window_sums(2).exception_count, 0)

    def test_extremes_and_their_exact_ties(self) -> None:
        # 1/10 + 2/10 and 3/10 are equal, though their float64 values are not; so are the three
        # copies of the largest value.
        values = [Fraction(1, 10) + Fraction(2, 10), Fraction(3, 10), Fraction(-7, 10), Fraction(9, 10), Fraction(9, 10), Fraction(-7, 10), Fraction(9, 10)]
        batch = ScaledRationalBatch(10, values)
        self.assertEqual(batch.maximum(), (Fraction(9, 10), [3, 4, 6]))
        self.assertEqual(batch.minimum(), (Fraction(-7, 10), [2, 5]))
        self.assertNotEqual(0.1 + 0.2, 0.3)
        self.assertEqual(batch.window_sums(1).maximum()[1], [3, 4, 6])
        # Exceptions take part, and may hold the extreme.
        mixed = ScaledRationalBatch(10, [Fraction(1, 3), Fraction(3, 10), Fraction(1, 3), Fraction(-5, 3)])
        self.assertEqual(mixed.maximum(), (Fraction(1, 3), [0, 2]))
        self.assertEqual(mixed.minimum(), (Fraction(-5, 3), [3]))
        only = ScaledRationalBatch(10, [Fraction(1, 3), Fraction(1, 7)])
        self.assertEqual(only.maximum(), (Fraction(1, 3), [0]))
        self.assertEqual(only.minimum(), (Fraction(1, 7), [1]))
        with self.assertRaises(ValueError):
            ScaledRationalBatch(1).maximum()


class TestMemory(unittest.TestCase):
    def kept_per_row(self, share: float, rows: int = 50_000) -> float:
        """The bytes that a batch of ``rows`` rows keeps, its exceptions counted: the values are
        made inside the traced window, and their list freed before it closes."""
        rng = random.Random(4452)
        gc.collect()
        tracemalloc.start()
        before = tracemalloc.get_traced_memory()[0]
        values = random_values(rng, rows, 1 << 20, share)
        batch = ScaledRationalBatch(1 << 20, values)
        del values
        gc.collect()
        kept = tracemalloc.get_traced_memory()[0] - before
        tracemalloc.stop()
        self.assertEqual(len(batch), rows)
        return kept / rows

    def test_bytes_per_row(self) -> None:
        # A common scale: the 8 bytes of a row, and a few hundred bytes for the header of the
        # array, the empty containers of the exceptions and what the rest of the suite leaves in
        # the traced window (512 B in the full suite), over 200,000 rows: 8.003 B (the audit of
        # 4.1.0 measured 8.0048). Each exception keeps its row in a second array, a slot of a
        # list and its Fraction, about 110 B in this mix: 9.2 B a row with 1 % of them and 19.0 B
        # with 10 % (17.4 and 30.0 in the two columns of the audit).
        self.assertLessEqual(self.kept_per_row(0.0, rows=200_000), 8.01)
        self.assertLessEqual(self.kept_per_row(0.01), 10.0)
        self.assertLessEqual(self.kept_per_row(0.1), 21.0)


@unittest.skipUnless(HAS_HYPOTHESIS, "hypothesis is not installed")
class TestProperties(unittest.TestCase):
    if HAS_HYPOTHESIS:

        @settings(max_examples=200, deadline=None)
        @given(
            st.integers(1, 10**12),
            st.lists(st.fractions(max_denominator=50) | st.integers(-(1 << 66), 1 << 66), max_size=60),
            st.integers(1, 8),
        )
        def test_values_sums_windows_and_extremes(self, scale: int, raw: list[Fraction | int], width: int) -> None:
            values = [Fraction(v) for v in raw]
            batch = ScaledRationalBatch(scale, values)
            self.assertEqual(list(batch), values)
            self.assertEqual(batch.sum(), sum(values, Fraction(0)))
            expected = [sum(values[i : i + width], Fraction(0)) for i in range(len(values) - width + 1)]
            self.assertEqual(list(batch.window_sums(width)), expected)
            self.assertEqual(list(batch.window_means(width)), [s / width for s in expected])
            if values:
                top = max(values)
                self.assertEqual(batch.maximum(), (top, [i for i, v in enumerate(values) if v == top]))
                low = min(values)
                self.assertEqual(batch.minimum(), (low, [i for i, v in enumerate(values) if v == low]))

        @settings(max_examples=300, deadline=None)
        @given(
            st.integers(1, 10**6),
            st.lists(st.fractions(max_denominator=7) | st.integers(-(1 << 65), 1 << 65), max_size=40),
            st.data(),
        )
        def test_indices_and_slices(self, scale: int, raw: list[Fraction | int], data: st.DataObject) -> None:
            values = [Fraction(v) for v in raw]
            batch = ScaledRationalBatch(scale, values)
            for i in range(-len(values), len(values)):
                self.assertEqual(batch[i], values[i])
            cut = data.draw(st.slices(len(values)))
            part, expected = batch[cut], values[cut]
            self.assertEqual(list(part), expected)
            self.assertEqual([part[i] for i in range(len(part))], expected)
            exceptions = [v for v in expected if (v * scale).denominator != 1 or not MARK < v * scale <= TOP]
            self.assertEqual(part.exception_count, len(exceptions))
            self.assertEqual(part.sum(), sum(expected, Fraction(0)))
            self.assertEqual(list(part.window_sums(2)), [a + b for a, b in zip(expected, expected[1:])])


if __name__ == "__main__":
    unittest.main()
