"""Tests for the precision-failure benchmark module."""

import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from ceexp import benchmark  # noqa: E402


class TestPrecisionBenchmark(unittest.TestCase):
    def test_first_divergence_index(self) -> None:
        self.assertIsNone(benchmark.first_divergence_index([1, 2, 3], [1, 2, 3]))
        self.assertEqual(
            benchmark.first_divergence_index([5, 6, 15, 15], [5, 6, 15, 16]), 4
        )
        self.assertEqual(benchmark.first_divergence_index([4, 17], [5, 17]), 1)

    def test_small_scale_benchmark_detects_silent_divergence(self) -> None:
        report = benchmark.run_benchmark(
            n_digits=4000,
            decimal_precs=(50,),
            trunc_digits=(500,),
        )
        self.assertEqual(report["n_digits"], 4000)
        ce_engel = report["cases"]["copeland_erdos_10"]["engel"]
        self.assertGreater(ce_engel["certified_terms"], 100)
        self.assertIsNotNone(ce_engel["engines"]["float64"]["first_divergence_k"])
        self.assertIsNotNone(ce_engel["engines"]["decimal_50"]["first_divergence_k"])
        self.assertIsNotNone(ce_engel["engines"]["trunc_500"]["first_divergence_k"])

        ch16_pierce = report["cases"]["champernowne_16"]["pierce"]
        self.assertEqual(ch16_pierce["engines"]["float64"]["first_divergence_k"], 4)

    def test_saved_benchmark_report_exists(self) -> None:
        out_path = ROOT / "experiments" / "results" / "precision_benchmark.json"
        self.assertTrue(out_path.exists())
        data = json.loads(out_path.read_text(encoding="utf-8"))
        self.assertEqual(data["n_digits"], 50000)
        self.assertIn("copeland_erdos_10", data["cases"])
        self.assertIn("champernowne_16", data["cases"])


if __name__ == "__main__":
    unittest.main()
