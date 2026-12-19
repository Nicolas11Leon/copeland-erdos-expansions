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

    def test_mutation_killers_boundary_equality_and_bonferroni(self) -> None:
        # 1. Kills changing `<=` to `<` on Phase-1 FDR and Phase-2 Bonferroni boundaries:
        #    Single hypothesis with discovery_p == fdr_alpha and holdout_p == holdout_alpha
        #    MUST pass both phases.
        exact_boundary = [
            HypothesisRecord("B1", "Exact threshold match", 0.05, 0.01),
        ]
        verdicts, _ = run_two_phase_sieve(exact_boundary, fdr_alpha=0.05, holdout_alpha=0.01)
        self.assertTrue(verdicts[0].passed_phase1_fdr)
        self.assertTrue(verdicts[0].passed_phase2_bonferroni)
        self.assertEqual(verdicts[0].classification, "CONFIRMED_SIGNAL")

        # 2. Kills removing Bonferroni division by `phase1_survivors`:
        #    With 3 Phase-1 survivors and holdout_alpha = 0.01, Bonferroni threshold is 0.01 / 3 = 0.00333...
        #    A candidate with holdout_p = 0.005 passes naive alpha=0.01 but MUST FAIL Bonferroni!
        multi = [
            HypothesisRecord("H1", "Strong survivor", 1e-5, 1e-6),
            HypothesisRecord("H2", "Passes naive 0.01, fails Bonferroni 0.01/3", 1e-4, 0.005),
            HypothesisRecord("H3", "Strong survivor 2", 2e-4, 1e-6),
        ]
        v_multi, _ = run_two_phase_sieve(multi, fdr_alpha=0.05, holdout_alpha=0.01)
        by_id = {v.hypothesis_id: v for v in v_multi}
        self.assertEqual(by_id["H1"].classification, "CONFIRMED_SIGNAL")
        self.assertTrue(by_id["H2"].passed_phase1_fdr)
        self.assertFalse(by_id["H2"].passed_phase2_bonferroni)
        self.assertEqual(by_id["H2"].classification, "STATISTICAL_NOISE")
        self.assertEqual(by_id["H3"].classification, "CONFIRMED_SIGNAL")

        # 3. Kills changing `<=` to `<` in `phase1_survivors` counter:
        #    H1 (0.01) and H2 (0.05) yield BH q = [0.02, 0.05]. Both <= 0.05 => 2 survivors =>
        #    Bonferroni threshold = 0.01 / 2 = 0.005, so H1 (holdout_p=0.0075) MUST fail.
        tie_counter = [
            HypothesisRecord("H1", "Fails when H2 is counted at q == 0.05", 0.01, 0.0075),
            HypothesisRecord("H2", "Exact boundary q == 0.05", 0.05, 0.001),
        ]
        v_tie, _ = run_two_phase_sieve(tie_counter, fdr_alpha=0.05, holdout_alpha=0.01)
        by_tie = {v.hypothesis_id: v for v in v_tie}
        self.assertEqual(by_tie["H1"].classification, "STATISTICAL_NOISE")
        self.assertEqual(by_tie["H2"].classification, "CONFIRMED_SIGNAL")

        # 4. Deterministic theorems MUST NOT contaminate empirical BH q-values.
        emp_only = [
            HypothesisRecord("E1", "emp 1", 0.04, 0.001),
            HypothesisRecord("E2", "emp 2", 0.50, 0.001),
        ]
        with_theorems = emp_only + [
            HypothesisRecord(f"T{i}", f"thm {i}", 0.0, 0.0, deterministic_proof=True)
            for i in range(4)
        ]
        v_emp, _ = run_two_phase_sieve(emp_only, fdr_alpha=0.05, holdout_alpha=0.01)
        v_mix, _ = run_two_phase_sieve(with_theorems, fdr_alpha=0.05, holdout_alpha=0.01)
        self.assertEqual(v_emp[0].bh_q_value, v_mix[0].bh_q_value)
        self.assertEqual(v_mix[0].classification, "STATISTICAL_NOISE")

        # 5. Negative, >1, or bool probabilities/alphas and non-bool deterministic_proof MUST raise.
        with self.assertRaises(ValueError):
            run_two_phase_sieve([HypothesisRecord("BAD", "neg holdout", 0.001, -1.0)])
        with self.assertRaises(ValueError):
            run_two_phase_sieve([HypothesisRecord("BAD2", "gt1 holdout", 0.001, 1.5)])
        with self.assertRaises(ValueError):
            run_two_phase_sieve([HypothesisRecord("BAD3", "str proof", 1.0, 1.0, deterministic_proof="false")])  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            run_two_phase_sieve([HypothesisRecord("OK", "ok", 0.01, 0.001)], fdr_alpha=True)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            run_two_phase_sieve([HypothesisRecord("OK", "ok", 0.01, 0.001)], holdout_alpha=True)  # type: ignore[arg-type]

    def test_exact_rational_comparisons_prevent_float_misclassification(self) -> None:
        # 1. Three tied p=0.05 at alpha=0.05: exact q == 0.05 (float 0.05*3/3 gave 0.05000000000000001).
        tied3 = [HypothesisRecord(f"T{i}", "tied", 0.05, 0.0001) for i in range(3)]
        v_tied, _ = run_two_phase_sieve(tied3, fdr_alpha=0.05, holdout_alpha=0.01)
        self.assertTrue(all(v.classification == "CONFIRMED_SIGNAL" for v in v_tied))

        # 2. Five p=0.04166666666666667 + one p=1.0: exact 6*p - 5*0.05 > 0 -> MUST NOT pass BH.
        fp_case = [HypothesisRecord(f"F{i}", "above 5/120", 0.04166666666666667, 1e-6) for i in range(5)]
        fp_case.append(HypothesisRecord("F5", "null", 1.0, 1.0))
        v_fp, _ = run_two_phase_sieve(fp_case, fdr_alpha=0.05, holdout_alpha=0.01)
        self.assertTrue(all(v.classification == "STATISTICAL_NOISE" for v in v_fp))

        # 3. Bonferroni: 3 survivors, p_h = 0.0033333333333333335 => 3*p_h > 0.01 -> MUST NOT pass.
        bonf_case = [
            HypothesisRecord(f"B{i}", "above 0.01/3", 1e-5, 0.0033333333333333335)
            for i in range(3)
        ]
        v_bonf, _ = run_two_phase_sieve(bonf_case, fdr_alpha=0.05, holdout_alpha=0.01)
        self.assertTrue(all(v.classification == "STATISTICAL_NOISE" for v in v_bonf))


if __name__ == "__main__":
    unittest.main()
