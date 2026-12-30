"""ln and atan of wide enclosures (V421-2.3, #504).

The reductions of ``ln_interval`` and ``atan_interval`` could not progress on some wide
enclosures and never returned: in ``ln``, the small end of ``[1, 2**200]`` rescaled at a low
precision is zero, and square roots keep it zero; in ``atan``, ``u * u`` of an enclosure across zero
reaches ``-|u.lo u.hi|``, so ``1 + u**2`` reaches zero and ``u`` never shrinks (or, past ``-1``,
the square root of ``1 + u**2`` raised). The kernels of ``ceexp-core`` already stop there and
leave the call to Python (audit S03). The reductions now stop where the kernels stop and take the
value at each end, since both functions increase. Every enclosure on which the reductions end
gives the bits of 4.2.0, by construction: the new branches run only where the old loops could
not end.
"""

from __future__ import annotations

import os
import subprocess
import sys
import unittest
from fractions import Fraction
from pathlib import Path

from ceexp.compute.interval_ops import BinInterval, iv_from_rational
from ceexp.compute.real import NLPReal, ln
from ceexp.compute.transcendentals import atan_interval, ln_interval

PI_DIGITS = (Path(__file__).resolve().parent / "fixtures" / "pi_2000.txt").read_text(encoding="utf-8").strip()


def _ln2_bounds(bits: int) -> tuple[Fraction, Fraction]:
    """``ln 2 = 2 * sum 1 / ((2k + 1) 3**(2k + 1))``, with the tail below its first term over 8/9."""
    total, k = Fraction(0), 0
    while True:
        term = Fraction(2, (2 * k + 1) * 3 ** (2 * k + 1))
        if term < Fraction(1, 1 << (bits + 4)):
            return total, total + term * Fraction(9, 8)
        total += term
        k += 1


def _contains(iv: BinInterval, lo: Fraction, hi: Fraction) -> bool:
    return Fraction(iv.lo, 1 << iv.bits) <= lo and hi <= Fraction(iv.hi, 1 << iv.bits)


class WideEnclosureTests(unittest.TestCase):
    def test_ln_of_an_enclosure_whose_small_end_rescales_to_zero(self) -> None:
        for b in (0, 8, 64):
            for bits in (16, 64, 128):
                with self.subTest(b=b, bits=bits):
                    x = BinInterval(1 << b, 1 << (b + 200), b)
                    out = ln_interval(x, bits)
                    low, high = _ln2_bounds(bits + 64)
                    # ln 1 = 0 and ln 2**200 = 200 ln 2 lie inside, and the result is the hull of the ends.
                    self.assertTrue(_contains(out, Fraction(0), 200 * high), out)
                    self.assertTrue(200 * low <= Fraction(out.hi, 1 << out.bits))
                    ends = (ln_interval(BinInterval(x.lo, x.lo, b), bits), ln_interval(BinInterval(x.hi, x.hi, b), bits))
                    self.assertEqual(out, BinInterval(ends[0].lo, ends[1].hi, bits))

    def test_atan_of_enclosures_across_zero(self) -> None:
        quarter_pi_lo = Fraction(int(PI_DIGITS[:400]), 4 * 10**399)
        quarter_pi_hi = quarter_pi_lo + Fraction(1, 10**398)
        for lo, hi in ((-1, 1), (-2, 3), (-5, 1), (-1, 7)):
            for bits in (16, 64, 128):
                with self.subTest(lo=lo, hi=hi, bits=bits):
                    x = BinInterval(lo << bits, hi << bits, bits)
                    out = atan_interval(x, bits)
                    ends = (atan_interval(BinInterval(x.lo, x.lo, bits), bits), atan_interval(BinInterval(x.hi, x.hi, bits), bits))
                    self.assertEqual(out, BinInterval(ends[0].lo, ends[1].hi, bits))
                    if (lo, hi) == (-1, 1):
                        self.assertTrue(_contains(out, -quarter_pi_hi, quarter_pi_hi))
                        self.assertLessEqual(Fraction(out.hi, 1 << bits), quarter_pi_lo + Fraction(2, 1 << bits))

    def test_narrow_enclosures_keep_their_path(self) -> None:
        # One reduction step where the old loop ended: the new branches are not taken.
        for num, den in ((1, 3), (5, 2), (-7, 4), (1, 1000)):
            x = iv_from_rational(num, den, 96)
            self.assertLess(x.hi - x.lo, 2)
            self.assertLessEqual(atan_interval(x, 64).hi - atan_interval(x, 64).lo, 4)
            if num > 0:
                self.assertLessEqual(ln_interval(x, 64).hi - ln_interval(x, 64).lo, 4)

    def test_logarithms_of_values_whose_first_enclosures_are_wide(self) -> None:
        # The audit's 200 cases: log(2**-j) through an oracle that gives [2**-j, 2**(200 - j)]
        # below 150 bits; 4.2.0 ended on 113 of them on a fresh object.
        low, high = _ln2_bounds(600)
        for j in range(1, 201):
            def oracle(b: int, j: int = j) -> BinInterval:
                if b < 150:
                    return BinInterval(1 << max(0, b - j), 1 << (b + 200 - j), b)
                return iv_from_rational(1, 1 << j, b)

            with self.subTest(j=j):
                value = ln(NLPReal(oracle)).digits(10, rounding="nearest")
                lo_t, hi_t = -j * high * 10**10, -j * low * 10**10
                expected = (lo_t + Fraction(1, 2)).__floor__()
                self.assertEqual((hi_t + Fraction(1, 2)).__floor__(), expected)
                digits = str(abs(expected)).rjust(11, "0")
                self.assertEqual(value, f"-{digits[:-10]}.{digits[-10:]}")

    def test_the_cold_queries_of_the_audit_end_quickly(self) -> None:
        code = (
            "from ceexp.compute.interval_ops import BinInterval\n"
            "from ceexp.compute.real import NLPReal, atan, ln\n"
            "for wide in (lambda b: BinInterval(-(1 << b), 1 << b, b) if b < 150 else BinInterval(0, 0, b),):\n"
            "    print(atan(NLPReal(wide)).digits(30, rounding='nearest'))\n"
            "print(ln(NLPReal(lambda b: BinInterval(1 << b, 1 << (b + 200), b) if b < 150 else BinInterval(1 << b, 1 << b, b))).digits(30, rounding='nearest'))\n"
        )
        out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=30, env=dict(os.environ))
        self.assertEqual(out.stdout.split(), ["0." + "0" * 30, "0." + "0" * 30], out.stderr[-2000:])


if __name__ == "__main__":
    unittest.main()
