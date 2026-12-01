"""Tests for Version 0.4 theorems: Champernowne C_b Pierce jump and Engel constant run."""

import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from ceexp import certified_interval, digits_in_base, engel, pierce  # noqa: E402


def _champernowne_decimal(base: int, n_dec: int = 250) -> str:
    n_b = math.ceil(n_dec * math.log(10) / math.log(base)) + 40
    digs: list[int] = []
    k = 1
    while len(digs) < n_b:
        digs.extend(digits_in_base(k, base))
        k += 1
    digs = digs[:n_b]
    num = 0
    for d in digs:
        num = num * base + d
    scaled = (num * 10**n_dec) // (base**n_b)
    return str(scaled).zfill(n_dec)


class TestTheoremsV04(unittest.TestCase):
    def test_theorem_pierce_cb_prefix_and_jump(self) -> None:
        for b in (8, 9, 10, 12, 16, 20):
            dec = _champernowne_decimal(b, n_dec=300)
            terms = certified_interval(pierce, dec)
            self.assertEqual(terms[:3], [b - 2, b * (b - 2), (b - 1) ** 2])
            # Leading asymptotic b_4 ~ b^(b-2) / ((b-2)^2 (b-1)^2)
            asymp = (b ** (b - 2)) / (((b - 2) ** 2) * ((b - 1) ** 2))
            self.assertGreater(terms[3], 0.90 * asymp)
            self.assertLess(terms[3], 1.01 * asymp)

    def test_theorem_engel_cb_constant_run(self) -> None:
        for b in (5, 6, 8, 10, 12, 16):
            dec = _champernowne_decimal(b, n_dec=250)
            terms = certified_interval(engel, dec)
            self.assertEqual(terms[0], b - 1)
            self.assertEqual(terms[1 : b - 2], [b] * (b - 3))


if __name__ == "__main__":
    unittest.main()
