"""Automated tests for Papers 18-21 campaign consolidation invariants (B5.2, #364)."""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))

import consolidate_campaign_s7_s9 as c79  # noqa: E402


class TestCampaignConsolidation(unittest.TestCase):
    def test_saved_certificate_has_four_nonempty_verifiers_and_existing_drafts(self) -> None:
        cert_path = ROOT / "docs/auditorias/campaign_s7_s9_certificate.json"
        data = json.loads(cert_path.read_text(encoding="utf-8"))
        results = data["papers_18_21"]
        c79._validate_manifest(results, tuple(data["oeis_package"]["ready_drafts"]))
        self.assertEqual(len(c79.PAPERS_18_21), 4)

    def test_validate_manifest_rejects_missing_verifier_empty_stdout_and_missing_draft(self) -> None:
        valid_four = [
            {"script": f"p{i}.py", "stdout_lines": 10, "stdout_sha256": "a" * 64}
            for i in range(4)
        ]
        # Missing verifier (3 instead of 4)
        with self.assertRaises(RuntimeError):
            c79._validate_manifest(valid_four[:3], c79.OEIS_DRAFTS)
        # Empty stdout (e.g. hashing stderr instead of stdout)
        empty_one = list(valid_four)
        empty_one[0] = {"script": "p0.py", "stdout_lines": 0, "stdout_sha256": "e3b0c442"}
        with self.assertRaises(RuntimeError):
            c79._validate_manifest(empty_one, c79.OEIS_DRAFTS)
        # Missing OEIS draft path
        with self.assertRaises(FileNotFoundError):
            c79._validate_manifest(valid_four, ("docs/oeis/does_not_exist.md",))

    def test_timing_mask_produces_identical_digest_for_different_runtimes(self) -> None:
        a = c79.mask_volatile_timings("Paper 18 OK (0.24 s)\nTotal: 0.36 s")
        b = c79.mask_volatile_timings("Paper 18 OK (0.22 s)\nTotal: 0.37 s")
        self.assertEqual(a, b)


if __name__ == "__main__":
    unittest.main()
