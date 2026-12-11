"""Unit tests for ceexp.analyzers (seismograph, dynamics, Borwein, modular, patterns)."""

from __future__ import annotations

import unittest

from ceexp.analyzers import (
    analyze_borwein_staircase,
    analyze_digits_seismograph,
    analyze_modular_thermometer,
    detect_patterns,
    root_carry_locking_stats,
    sigma_delta_variance,
)


class TestAnalyzers(unittest.TestCase):
    def test_seismograph_powers_of_2_m2_breaks_at_4(self) -> None:
        # 0.20040008000016... (PowersOf2 M2)
        parts = ["2"]
        for j in range(2, 16):
            parts.append("0" * j)
            parts.append(str(2**j))
        dig = "".join(parts)[:120]
        rep = analyze_digits_seismograph(dig)
        self.assertEqual(rep.engel[:5], (5, 500, 5000, 500000, 5000000))
        self.assertEqual(rep.float64_engel_divergence, 4)
        self.assertEqual(len(rep.sha256_summary), 64)

    def test_root_carry_locking_rigid_vs_ballistic(self) -> None:
        # First 30 primes: rigid regime (0 jumps > 1).
        primes = [
            2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
            53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113,
        ]
        st_p = root_carry_locking_stats(primes)
        self.assertEqual(st_p.jump_count, 0)
        self.assertEqual(st_p.max_delta, 1)

        # HCNs <= 200k subset: ballistic regime with jumps > 1.
        hcns = [1, 2, 4, 6, 12, 24, 36, 48, 60, 120, 180, 240, 360, 720, 840, 1260, 1680, 2520, 5040]
        st_h = root_carry_locking_stats(hcns)
        self.assertGreater(st_h.jump_count, 5)
        self.assertGreater(st_h.max_delta, 10)

        # Sigma-Delta variance returns valid floats for windows smaller than len - 5.
        sd = sigma_delta_variance(primes, windows=(5, 10, 50))
        self.assertIsNotNone(sd[5])
        self.assertIsNotNone(sd[10])
        self.assertIsNone(sd[50])

    def test_borwein_unbroken_and_zero_free(self) -> None:
        hcns_z10 = [3, 9, 21, 63, 189, 441, 567, 693, 2079, 4851, 6237, 9009, 27027]
        rep = analyze_borwein_staircase(hcns_z10, base=10)
        self.assertTrue(rep.unbroken)
        self.assertLess(rep.sigma_zero_free, -0.5)

    def test_modular_thermometer_and_pattern_finder(self) -> None:
        pow2 = [2**k for k in range(1, 15)]
        rep2 = analyze_modular_thermometer(pow2, base=2)
        self.assertEqual(rep2.mean_normalized, 0.0)
        self.assertEqual(rep2.extinction_count, len(pow2))

        hcns = [1, 2, 4, 6, 12, 24, 36, 48, 60, 120, 180, 240, 360, 720, 840]
        findings = detect_patterns(
            hcns,
            cf_terms=[0, 4, 1, 99, 5, 2, 2],
            engel_terms=[10, 10, 10, 10, 100, 100],
            cf_peak_threshold=50,
            min_plateau_len=3,
        )
        self.assertEqual(findings.cf_peaks, ((3, 99),))
        self.assertIn((6, 5), findings.rad_plateaus)
        self.assertIn((30, 6), findings.rad_plateaus)
        self.assertEqual(findings.engel_constant_runs, ((10, 4),))


if __name__ == "__main__":
    unittest.main()
