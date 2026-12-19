"""Tests for the two-phase FDR/Bonferroni anti-mirage sieve (B5.1, #363)."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from fdr_sieve import (  # noqa: E402
    HypothesisRecord,
    benjamini_hochberg_qvalues,
    run_two_phase_sieve,
    two_sided_z_pvalue,
)


class TestFdrSieve(unittest.TestCase):
    def test_bh_qvalues_monotone_and_bounded(self) -> None:
        qs = benjamini_hochberg_qvalues([0.001, 0.02, 0.04, 0.50, 0.90])
        self.assertAlmostEqual(qs[0], 0.005, places=12)
        self.assertAlmostEqual(qs[1], 0.05, places=12)
        self.assertAlmostEqual(qs[2], 0.06666666666666667, places=12)
        self.assertTrue(all(0.0 <= q <= 1.0 for q in qs))

    def test_two_phase_separates_theorems_signals_and_mirages(self) -> None:
        records = [
            HypothesisRecord("T1", "Proved algebraic identity", 0.0, 0.0, deterministic_proof=True),
            HypothesisRecord("S1", "True bias replicating on holdout", 1e-8, 1e-9),
            HypothesisRecord("M1", "Phase-1 mirage failing holdout", 0.002, 0.42),
            HypothesisRecord("N1", "Pure noise", 0.71, 0.63),
        ]
        verdicts, digest1 = run_two_phase_sieve(records, fdr_alpha=0.05, holdout_alpha=0.01)
        by_id = {v.hypothesis_id: v for v in verdicts}
        self.assertEqual(by_id["T1"].classification, "PROVED_THEOREM")
        self.assertEqual(by_id["S1"].classification, "CONFIRMED_SIGNAL")
        self.assertEqual(by_id["M1"].classification, "STATISTICAL_NOISE")
        self.assertEqual(by_id["N1"].classification, "STATISTICAL_NOISE")

        # Deterministic digest.
        _, digest2 = run_two_phase_sieve(records, fdr_alpha=0.05, holdout_alpha=0.01)
        self.assertEqual(digest1, digest2)
        self.assertEqual(len(digest1), 64)

        # Sanity on z -> p.
        self.assertAlmostEqual(two_sided_z_pvalue(0.0), 1.0, places=12)
        self.assertLess(two_sided_z_pvalue(5.0), 1e-6)


if __name__ == "__main__":
    unittest.main()
