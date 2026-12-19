"""Automated end-to-end tests for Papers 18-21 campaign consolidation (B5.2 part 1, #364)."""

from __future__ import annotations

import hashlib
import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = ROOT / "scripts"
if not (SCRIPTS_DIR / "consolidate_campaign_s7_s9.py").exists():
    raise unittest.SkipTest("scripts/consolidate_campaign_s7_s9.py is not packaged in sdist")
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

import ceexp  # noqa: E402
import consolidate_campaign_s7_s9 as c79  # noqa: E402


class TestCampaignConsolidation(unittest.TestCase):
    def test_saved_certificate_and_report_are_strictly_synchronized(self) -> None:
        cert_path = ROOT / "docs/auditorias/campaign_s7_s9_certificate.json"
        report_path = ROOT / "docs/auditorias/campaign_s7_s9_report.md"
        data = json.loads(cert_path.read_text(encoding="utf-8"))
        c79._validate_manifest(data["papers_18_21"], tuple(data["oeis_package"]["ready_drafts"]))

        # Verify manifest_sha256 matches exact contents excluding manifest_sha256 itself.
        base = {k: v for k, v in data.items() if k != "manifest_sha256"}
        expected_manifest_sha = hashlib.sha256(
            json.dumps(base, sort_keys=True, separators=(",", ":")).encode("utf-8")
        ).hexdigest()
        self.assertEqual(data["manifest_sha256"], expected_manifest_sha)

        # Verify Markdown report matches the exact canonical renderer byte-for-byte.
        self.assertEqual(report_path.read_text(encoding="utf-8"), c79.render_report_markdown(data))

    def test_consolidate_end_to_end_timing_invariance_and_mutation_killers(self) -> None:
        def _make_runner(elapsed_str: str):
            def _runner(label: str, rel: str) -> dict[str, object]:
                raw = f"{label} VERIFIED OK ({elapsed_str})\nTotal: {elapsed_str}"
                masked = c79.mask_volatile_timings(raw)
                return {
                    "paper": label,
                    "script": rel,
                    "returncode": 0,
                    "stdout_lines": len(masked.splitlines()),
                    "stdout_sha256": hashlib.sha256(masked.encode("utf-8")).hexdigest(),
                }

            return _runner

        with tempfile.TemporaryDirectory() as td1, tempfile.TemporaryDirectory() as td2:
            p1, p2 = Path(td1), Path(td2)
            c79.consolidate(out_dir=p1, runner=_make_runner("0.24 s"))
            c79.consolidate(out_dir=p2, runner=_make_runner("0.37 s"))
            self.assertEqual(
                (p1 / "campaign_s7_s9_certificate.json").read_bytes(),
                (p2 / "campaign_s7_s9_certificate.json").read_bytes(),
            )
            self.assertEqual(
                (p1 / "campaign_s7_s9_report.md").read_bytes(),
                (p2 / "campaign_s7_s9_report.md").read_bytes(),
            )

            # 1. Kills omitting the 4th verifier inside consolidate().
            with self.assertRaises(RuntimeError):
                c79.consolidate(out_dir=p1, runner=_make_runner("0.24 s"), papers=c79.PAPERS_18_21[:3])

            # 2. Kills repeating Paper 18 four times instead of running all 4 unique papers.
            dup_papers = (c79.PAPERS_18_21[0],) * 4
            with self.assertRaises(RuntimeError):
                c79.consolidate(out_dir=p1, runner=_make_runner("0.24 s"), papers=dup_papers)

            # 3. Kills empty stdout (e.g. accidentally reading empty stderr instead of stdout).
            def _empty_runner(label: str, rel: str) -> dict[str, object]:
                return {
                    "paper": label,
                    "script": rel,
                    "returncode": 0,
                    "stdout_lines": 0,
                    "stdout_sha256": hashlib.sha256(b"").hexdigest(),
                }

            with self.assertRaises(RuntimeError):
                c79.consolidate(out_dir=p1, runner=_empty_runner)

            # 4. Kills missing OEIS draft file on disk.
            with self.assertRaises(FileNotFoundError):
                c79.consolidate(
                    out_dir=p1,
                    runner=_make_runner("0.24 s"),
                    root_dir=p1,  # empty temp dir lacks docs/oeis/*.md
                )

    def test_pierce_copeland_erdos_3000_digits_matches_exact_prefix(self) -> None:
        # Reproducible fast verification of Pierce expansion prefix (123 certified terms at 3,000 digits).
        digits = ceexp.copeland_erdos_digits(3000)
        cert = ceexp.certify_expansion("pierce", digits)
        self.assertEqual(len(cert.terms), 123)
        self.assertEqual(
            cert.terms[:10],
            (4, 17, 35, 133, 611, 725, 1005, 1472, 2006, 2839),
        )


if __name__ == "__main__":
    unittest.main()
