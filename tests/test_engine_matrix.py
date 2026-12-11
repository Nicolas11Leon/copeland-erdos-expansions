"""Unit tests for ceexp.engine (ExperimentMatrix, SHA-256 caching, parallel parity & exports)."""

from __future__ import annotations

from collections.abc import Sequence
import json
import tempfile
import unittest

from ceexp.engine import ExperimentMatrix


def _m0(seq: Sequence[int]) -> str:
    return "".join(str(x) for x in seq)[:100]


def _m2(seq: Sequence[int]) -> str:
    parts = [str(seq[0])]
    for j, x in enumerate(seq[1:], start=2):
        parts.append("0" * j)
        parts.append(str(x))
    return "".join(parts)[:100]


class TestExperimentMatrix(unittest.TestCase):
    def test_serial_parallel_and_cached_sha256_parity(self) -> None:
        families = {
            "Primes": [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47],
            "PowersOf2": [2**k for k in range(1, 16)],
            "Fibonacci": [1, 2, 3, 5, 8, 13, 21, 34, 55, 89, 144, 233, 377, 610, 987],
        }
        operators = {
            "M0": _m0,
            "M2": _m2,
        }

        with tempfile.TemporaryDirectory() as tmp:
            m = ExperimentMatrix(families, operators, cache_dir=tmp)
            rep_serial = m.run(workers=1)
            rep_cached = m.run(workers=1)
            self.assertEqual(rep_serial.sha256, rep_cached.sha256)
            self.assertEqual(len(rep_serial.cells), 6)

        rep_par = ExperimentMatrix(families, operators).run(workers=2)
        self.assertEqual(rep_serial.sha256, rep_par.sha256)

        # Verify PowersOf2 M2 cell matches known Engel cascade and f64#4 break.
        pow2_m2 = next(
            c for c in rep_serial.cells if c.family == "PowersOf2" and c.operator == "M2"
        )
        self.assertEqual(pow2_m2.engel_prefix[:5], (5, 500, 5000, 500000, 5000000))
        self.assertEqual(pow2_m2.float64_engel_divergence, 4)

        # Verify JSON, Markdown, and LaTeX exporters.
        j = json.loads(rep_serial.to_json())
        self.assertEqual(j["schema"], "ceexp.engine.matrix_report.v1")
        self.assertEqual(j["sha256"], rep_serial.sha256)
        self.assertEqual(j["count"], 6)

        md = rep_serial.to_markdown()
        self.assertIn("| Family | Operator |", md)
        self.assertIn(rep_serial.sha256, md)

        tex = rep_serial.to_latex()
        self.assertIn(r"\begin{tabular}", tex)
        self.assertIn("PowersOf2", tex)


if __name__ == "__main__":
    unittest.main()
