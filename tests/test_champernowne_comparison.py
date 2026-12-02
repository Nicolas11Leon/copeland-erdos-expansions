"""Tests for the certified Champernowne vs. Copeland-Erdos comparison."""

import json
import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
if (ROOT / "experiments").is_dir():
    sys.path.insert(0, str(ROOT / "experiments"))

try:
    import champernowne_comparison as cc  # noqa: E402
except ImportError:
    cc = None  # type: ignore[assignment]


@unittest.skipUnless(cc is not None, "requires full repository checkout (experiments/)")
class TestChampernowneComparison(unittest.TestCase):
    def test_champernowne_digits_base10_and_base2(self) -> None:
        self.assertEqual(
            cc.champernowne_digits(15, 10),
            [1, 2, 3, 4, 5, 6, 7, 8, 9, 1, 0, 1, 1, 1, 2],
        )
        # 1, 10, 11, 100, 101, 110 -> first 12 bits
        self.assertEqual(
            cc.champernowne_digits(12, 2),
            [1, 1, 0, 1, 1, 1, 0, 0, 1, 0, 1, 1],
        )

    def test_binary_champernowne_decimal_prefix_A066716(self) -> None:
        n_digits = 20
        n_bits = math.ceil(n_digits * math.log2(10)) + cc.BINARY_GUARD_BITS
        bits = cc.champernowne_digits(n_bits, 2)
        dec = cc.binary_bits_to_decimal_str(bits, n_digits)
        self.assertEqual(dec, "86224012586805457155")

    def test_analyze_expansion_metrics(self) -> None:
        terms = [2, 3, 3, 3, 5]
        stats = cc.analyze_expansion(terms)
        self.assertEqual(stats["terms_certified"], 5)
        self.assertEqual(stats["repetitions"], 2)
        self.assertEqual(stats["max_run_length"], 3)
        self.assertEqual(
            stats["runs_ge_2"],
            [{"start_1based": 2, "end_1based": 4, "length": 3, "value": 3}],
        )

    def test_saved_comparison_results_structure(self) -> None:
        results_path = ROOT / "experiments" / "results" / "champernowne_comparison.json"
        self.assertTrue(results_path.exists())
        data = json.loads(results_path.read_text(encoding="utf-8"))
        self.assertEqual(data["n_digits"], 200000)
        constants = data["constants"]
        self.assertEqual(constants["champernowne_10"]["engel"]["repetitions"], 67)
        self.assertEqual(constants["champernowne_10"]["engel"]["max_run_length"], 62)
        for key in (
            "copeland_erdos_10",
            "copeland_erdos_10_prefix1",
            "champernowne_2",
            "copeland_erdos_2",
        ):
            self.assertLessEqual(constants[key]["engel"]["repetitions"], 2)
            self.assertEqual(constants[key]["pierce"]["repetitions"], 0)


if __name__ == "__main__":
    unittest.main()
