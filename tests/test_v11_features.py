"""Tests for v1.1.0 features: CF half-GCD, native base-b certification, and run/echo detectors."""

import functools
import random
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import ceexp  # noqa: E402
from ceexp.expansions import _cf_single_pass_reference, _certify_rec_cf  # noqa: E402


class TestV11Features(unittest.TestCase):
    def test_cf_halfgcd_differential_against_reference(self) -> None:
        rng = random.Random(20261202)
        for n_digits in (200, 1500, 5000):
            c10 = "".join(str(d) for d in ceexp.champernowne_digits(n_digits, 10))
            cases = {
                "copeland_erdos": ceexp.copeland_erdos_digits(n_digits),
                "champernowne_10": c10,
                "random": "".join(str(rng.randrange(10)) for _ in range(n_digits)),
                "zeros": "0" * (n_digits // 4) + "123456" + "0" * (n_digits - n_digits // 4 - 6),
                "nines": "9" * (n_digits // 4) + "876543" + "9" * (n_digits - n_digits // 4 - 6),
            }
            for name, digits in cases.items():
                lo = ceexp.int_from_digits(digits)
                d = 10**n_digits
                ref = _cf_single_pass_reference(lo, d, lo + 1, d)
                got = ceexp.certified_interval(ceexp.continued_fraction, digits)
                self.assertEqual(got, ref, f"CF mismatch for {name} N={n_digits}")
                # Also force small base_bits to exercise deep recursion on all sizes.
                got_small_bb = _certify_rec_cf(lo, d, lo + 1, d, None, base_bits=512)
                self.assertEqual(got_small_bb, ref, f"CF small base_bits mismatch for {name}")

    def test_cf_partial_and_max_terms_caps(self) -> None:
        digits = ceexp.copeland_erdos_digits(4000)
        full = ceexp.certified_interval(ceexp.continued_fraction, digits)
        for cap in (0, 1, 13, 100):
            got = ceexp.certified_interval(ceexp.continued_fraction, digits, max_terms=cap)
            self.assertEqual(got, full[:cap])
            p_cf = functools.partial(ceexp.continued_fraction, max_terms=cap)
            self.assertEqual(ceexp.certified_interval(p_cf, digits), full[:cap])
        with self.assertRaises(ValueError):
            ceexp.certified_interval(ceexp.continued_fraction, digits, max_terms=-1)

    def test_certified_base_interval_matches_base10_and_custom(self) -> None:
        digits = ceexp.copeland_erdos_digits(1200)
        dig_list = [int(ch) for ch in digits]
        for fn in (
            ceexp.engel,
            ceexp.pierce,
            ceexp.luroth,
            ceexp.continued_fraction,
            ceexp.greedy_egyptian,
        ):
            self.assertEqual(
                ceexp.certified_base_interval(fn, dig_list, base=10),
                ceexp.certified_interval(fn, digits),
            )
        self.assertEqual(ceexp.certified_base_interval(ceexp.engel, [], base=8), [])
        with self.assertRaises(ValueError):
            ceexp.certified_base_interval(ceexp.engel, [0, 1], base=1)
        with self.assertRaises(ValueError):
            ceexp.certified_base_interval(ceexp.engel, [1, 8], base=8)

    def test_native_base_luroth_champernowne_runs_and_echoes(self) -> None:
        # Verify native base-b certification reproduces exact Paper-2 Luroth anomalies & detectors.
        c6 = ceexp.champernowne_digits(400, 6)
        runs6 = ceexp.detect_constant_runs(ceexp.certified_base_interval(ceexp.luroth, c6, base=6), min_length=10)
        self.assertIn((20, 115, 2), runs6)

        c10 = ceexp.champernowne_digits(500, 10)
        runs10 = ceexp.detect_constant_runs(ceexp.certified_base_interval(ceexp.luroth, c10, base=10), min_length=10)
        self.assertIn((55, 85, 8), runs10)

        c12 = ceexp.champernowne_digits(400, 12)
        terms12 = ceexp.certified_base_interval(ceexp.luroth, c12, base=12)
        echoes12 = ceexp.detect_periodic_echoes(terms12, min_repeats=5, max_period=4)
        self.assertTrue(any(cyc == (2, 9) and reps >= 10 for _, reps, cyc in echoes12))

    def test_detectors_and_base_utils_validation(self) -> None:
        self.assertEqual(ceexp.champernowne_digits(0, 10), [])
        self.assertEqual(ceexp.champernowne_digits(11, 10), [1, 2, 3, 4, 5, 6, 7, 8, 9, 1, 0])
        self.assertEqual(ceexp.int_from_base_digits([], 16), 0)
        self.assertEqual(ceexp.int_from_base_digits([1, 15], 16), 31)
        self.assertEqual(ceexp.detect_constant_runs([1, 2, 2, 2, 3, 4, 4]), [(1, 3, 2), (5, 2, 4)])
        self.assertEqual(
            ceexp.detect_periodic_echoes([9, 2, 5, 2, 5, 2, 5, 2, 5, 1], min_repeats=3, max_period=4),
            [(1, 4, (2, 5))],
        )
        with self.assertRaises(ValueError):
            ceexp.champernowne_digits(10, 1)
        with self.assertRaises(ValueError):
            ceexp.detect_constant_runs([1, 1], min_length=1)
        with self.assertRaises(ValueError):
            ceexp.detect_periodic_echoes([1, 2, 1, 2], min_repeats=1)
        with self.assertRaises(ValueError):
            ceexp.detect_periodic_echoes([1, 2, 1, 2], max_period=1)


if __name__ == "__main__":
    unittest.main()
