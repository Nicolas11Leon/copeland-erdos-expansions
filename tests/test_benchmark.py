"""Tests for the scaled precision-failure benchmark and new expansions."""

import contextlib
import io
import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from ceexp import (  # noqa: E402
    _backend,
    benchmark,
    certified_interval,
    continued_fraction,
    copeland_erdos_digits,
    luroth,
)


class TestPrecisionBenchmark(unittest.TestCase):
    def test_first_divergence_index(self) -> None:
        self.assertIsNone(benchmark.first_divergence_index([1, 2, 3], [1, 2, 3]))
        self.assertEqual(
            benchmark.first_divergence_index([5, 6, 15, 15], [5, 6, 15, 16]), 4
        )
        self.assertEqual(benchmark.first_divergence_index([4, 17], [5, 17]), 1)

    def test_luroth_and_continued_fraction_certified(self) -> None:
        # 1/2 -> [2], 1/3 -> [3]
        self.assertEqual(luroth(10**45, 2 * 10**45), [2])
        self.assertEqual(luroth(10**45, 3 * 10**45), [3])

        c_digits = "".join(str(d) for d in copeland_erdos_digits(500))
        cf_cert = certified_interval(continued_fraction, c_digits)
        # First terms of A030168 (continued fraction of Copeland-Erdos)
        self.assertEqual(cf_cert[:6], [0, 4, 4, 8, 16, 18])

    def test_small_scale_benchmark_detects_silent_divergence(self) -> None:
        report = benchmark.run_benchmark(
            n_digits=4000,
            decimal_precs=(50,),
            trunc_digits=(500,),
        )
        self.assertEqual(report["n_digits"], 4000)
        for mode in ("engel", "pierce", "luroth", "continued_fraction"):
            ce_mode = report["cases"]["copeland_erdos_10"][mode]
            self.assertGreater(ce_mode["certified_terms"], 50)
            self.assertIsNotNone(ce_mode["engines"]["float64"]["first_divergence_k"])
            self.assertIsNotNone(ce_mode["engines"]["decimal_50"]["first_divergence_k"])
            if benchmark.mpmath is not None:
                self.assertIsNotNone(
                    ce_mode["engines"]["mpmath_50"]["first_divergence_k"]
                )

        ch16_pierce = report["cases"]["champernowne_16"]["pierce"]
        self.assertEqual(ch16_pierce["engines"]["float64"]["first_divergence_k"], 4)

    @unittest.skipUnless(
        (ROOT / "experiments" / "results" / "precision_benchmark.json").exists(),
        "requires full repository checkout (experiments/results/)",
    )
    def test_saved_benchmark_report_exists(self) -> None:
        out_path = ROOT / "experiments" / "results" / "precision_benchmark.json"
        self.assertTrue(out_path.exists())
        data = json.loads(out_path.read_text(encoding="utf-8"))
        self.assertEqual(data["n_digits"], 50000)
        self.assertIn("luroth", data["cases"]["copeland_erdos_10"])
        self.assertIn("continued_fraction", data["cases"]["copeland_erdos_10"])

    def test_force_stdlib_switches_benchmark_backend_and_restores(self) -> None:
        prev_gmpy2 = _backend.gmpy2
        prev_has_gmpy2 = _backend.HAS_GMPY2
        with _backend.force_stdlib():
            self.assertIsNone(_backend.gmpy2)
            self.assertFalse(_backend.HAS_GMPY2)
            report = benchmark.run_benchmark(
                n_digits=400,
                decimal_precs=(50,),
                trunc_digits=(),
                modes=("engel",),
            )
            self.assertEqual(report["backend"], "python-int")

            with tempfile.TemporaryDirectory() as tmp_dir:
                out_json = Path(tmp_dir) / "bench.json"
                stdout_buf = io.StringIO()
                with contextlib.redirect_stdout(stdout_buf):
                    benchmark.main(["200", "--output", str(out_json)])
                self.assertIn("backend=python-int", stdout_buf.getvalue())
                self.assertIn('pip install "ceexp[fast]"', stdout_buf.getvalue())
                saved = json.loads(out_json.read_text(encoding="utf-8"))
                self.assertEqual(saved["backend"], "python-int")

        self.assertIs(_backend.gmpy2, prev_gmpy2)
        self.assertEqual(_backend.HAS_GMPY2, prev_has_gmpy2)
        restored_report = benchmark.run_benchmark(
            n_digits=400,
            decimal_precs=(50,),
            trunc_digits=(),
            modes=("engel",),
        )
        expected_backend = "gmpy2" if prev_gmpy2 is not None else "python-int"
        self.assertEqual(restored_report["backend"], expected_backend)


if __name__ == "__main__":
    unittest.main()
