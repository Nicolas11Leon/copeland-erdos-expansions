"""Tests for base/sequence concatenation variants and arithmetic profile."""

import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
if (ROOT / "experiments").is_dir():
    sys.path.insert(0, str(ROOT / "experiments"))

try:
    import variants_and_arithmetic as va  # noqa: E402
except ImportError:
    va = None  # type: ignore[assignment]


@unittest.skipUnless(va is not None, "requires full repository checkout (experiments/)")
class TestVariantsAndArithmetic(unittest.TestCase):
    def test_composite_and_square_digits(self) -> None:
        self.assertEqual(va.composite_digits(8, 10), [4, 6, 8, 9, 1, 0, 1, 2])
        self.assertEqual(va.square_digits(8, 10), [1, 4, 9, 1, 6, 2, 5, 3])

    def test_digits_to_int_dc_matches_int(self) -> None:
        digits = [1, 2, 3, 4, 5, 6, 7, 8, 9, 0] * 10
        cache: dict[int, int] = {}
        val = va.digits_to_int_dc(digits, 10, cache)
        self.assertEqual(val, int("".join(str(d) for d in digits)))

    def test_base_digits_to_decimal_str_exact_fraction(self) -> None:
        # 0.1_2 = 0.5_10
        self.assertEqual(va.base_digits_to_decimal_str([1, 0, 0, 0], 2, 6), "500000")
        # 0.1_16 = 1/16 = 0.0625_10
        self.assertEqual(va.base_digits_to_decimal_str([1, 0, 0], 16, 6), "062500")

    def test_saved_variants_and_arithmetic_results(self) -> None:
        results_path = (
            ROOT / "experiments" / "results" / "variants_and_arithmetic.json"
        )
        self.assertTrue(results_path.exists())
        data = json.loads(results_path.read_text(encoding="utf-8"))
        self.assertEqual(data["n_digits"], 200000)

        variants = data["variants"]
        # Champernowne anomalies grow sharply with base (b = 3, 5, 16).
        self.assertGreater(variants["champernowne_16"]["engel"]["repetitions"], 100)
        self.assertLess(variants["champernowne_16"]["pierce"]["terms_certified"], 500)
        # All Copeland-Erdos bases and prime/composite/square variants stay typical.
        for key in (
            "odd_primes_10",
            "composites_10",
            "squares_10",
            "copeland_erdos_3",
            "copeland_erdos_5",
            "copeland_erdos_16",
        ):
            self.assertLessEqual(variants[key]["engel"]["repetitions"], 2)
            self.assertEqual(variants[key]["pierce"]["repetitions"], 0)


if __name__ == "__main__":
    unittest.main()
