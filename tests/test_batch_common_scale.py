"""The common scale of a batch stops as soon as the compact path is out (V421-3.2, #507).

``ScaledRationalBatch._common_scale`` built the least common multiple of the scale and of every
denominator of the exceptions before checking that it stays within ``scale * 2**20``; with
thousands of incompatible denominators that multiple has hundreds of thousands of bits (audit
S08). The multiple only grows, so it now stops at the first chunk past the bound. The answer must
be that of 4.2.0, whose definition this file keeps as the oracle.
"""

from __future__ import annotations

import random
import unittest
from array import array
from fractions import Fraction
from math import lcm

from ceexp.experimental.batch import _HIGH, _LOW, _MARK, ScaledRationalBatch


def _common_scale_4_2_0(b: ScaledRationalBatch) -> tuple[int, array[int]] | None:
    """``_common_scale`` as 4.2.0 wrote it."""
    if not b._exception_values:
        return None
    common = lcm(b._scale, *(q.denominator for q in b._exception_values))
    factor = common // b._scale
    if factor > 1 << 20:
        return None
    exceptions = array("q")
    for q in b._exception_values:
        scaled = q.numerator * (common // q.denominator)
        if not _LOW <= scaled <= _HIGH:
            return None
        exceptions.append(scaled)
    try:
        nums = array("q", (0 if n == _MARK else n * factor for n in b._numerators))
    except OverflowError:
        return None
    for i, scaled in zip(b._exception_rows, exceptions):
        nums[i] = scaled
    return common, nums


class CommonScaleTests(unittest.TestCase):
    def check(self, b: ScaledRationalBatch) -> None:
        self.assertEqual(b._common_scale(), _common_scale_4_2_0(b))

    def test_the_bound_itself(self) -> None:
        for scale in (1, 3, 100, 2**40):
            for factor in (2**20 - 1, 2**20, 2**20 + 1, 3 * 2**19, 2**21):
                with self.subTest(scale=scale, factor=factor):
                    self.check(ScaledRationalBatch(scale, [Fraction(1, scale * factor), Fraction(5, scale)]))

    def test_the_bound_crossed_after_the_first_chunks(self) -> None:
        for compatible in (0, 7, 8, 9, 23, 24, 25, 200):
            values = [Fraction(i, 3) for i in range(1, compatible + 1)] + [Fraction(1, 1_000_003), Fraction(1, 1_000_033)]
            with self.subTest(compatible=compatible):
                self.check(ScaledRationalBatch(100, values))

    def test_random_batches(self) -> None:
        rng = random.Random(507)
        dens = (1, 2, 3, 7, 9, 11, 13, 97, 101, 1024, 3**12, 9973, 2**31 - 1, 2**61 - 1)
        for _ in range(300):
            scale = rng.choice((1, 10, 100, 360, 2**20, 10**6))
            values = [Fraction(rng.randrange(-(10**6), 10**6), rng.choice(dens)) for _ in range(rng.choice((1, 5, 40, 300)))]
            with self.subTest(scale=scale, values=len(values)):
                self.check(ScaledRationalBatch(scale, values))

    def test_many_thirds_and_hard_denominators(self) -> None:
        rng = random.Random(5070)
        thirds = [Fraction(rng.randrange(-900, 900), rng.choice((1, 3, 100))) for _ in range(20_000)]
        self.check(ScaledRationalBatch(100, thirds))
        primes = [p for p in range(10_007, 60_000) if all(p % d for d in range(2, int(p**0.5) + 1))][:4000]
        hard = [Fraction(rng.randrange(1, 10**4), p) for p in primes]
        b = ScaledRationalBatch(1, hard)
        self.assertIsNone(b._common_scale())
        self.check(b)


if __name__ == "__main__":
    unittest.main()
