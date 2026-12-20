"""Automated end-to-end tests for Papers 18-21 campaign consolidation (B5.2 part 1, #364)."""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = ROOT / "scripts"
if not (SCRIPTS_DIR / "consolidate_papers_18_21_bundle.py").exists():
    raise unittest.SkipTest("scripts/consolidate_papers_18_21_bundle.py is not packaged in sdist")
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

import ceexp  # noqa: E402
import consolidate_papers_18_21_bundle as c18  # noqa: E402


class TestCampaignConsolidation(unittest.TestCase):
    def test_saved_certificate_and_report_are_strictly_synchronized(self) -> None:
        cert_path = ROOT / "docs/auditorias/papers_18_21_bundle_certificate.json"
        report_path = ROOT / "docs/auditorias/papers_18_21_bundle_report.md"
        data = json.loads(cert_path.read_text(encoding="utf-8"))
        c18._validate_manifest(data["papers_18_21"], tuple(data["oeis_package"]["ready_drafts"]))

        # Verify inner bundle_sha256 independently over papers_18_21.
        expected_bundle_sha = hashlib.sha256(
            json.dumps(data["papers_18_21"], sort_keys=True, separators=(",", ":")).encode("utf-8")
        ).hexdigest()
        self.assertEqual(data["bundle_sha256"], expected_bundle_sha)

        # Verify manifest_sha256 matches exact contents excluding manifest_sha256 itself.
        base = {k: v for k, v in data.items() if k != "manifest_sha256"}
        expected_manifest_sha = hashlib.sha256(
            json.dumps(base, sort_keys=True, separators=(",", ":")).encode("utf-8")
        ).hexdigest()
        self.assertEqual(data["manifest_sha256"], expected_manifest_sha)

        # Verify Markdown report matches the exact canonical renderer byte-for-byte.
        self.assertEqual(report_path.read_text(encoding="utf-8"), c18.render_report_markdown(data))

        # Live staleness guard via the real CLI `--check` path (kills S4: inverted `!=` check).
        if (ROOT / c18.PAPERS_18_21[0][1]).is_file():
            import contextlib
            import io

            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                c18.main(["--check"])
            self.assertIn("OK:", buf.getvalue())

            with tempfile.TemporaryDirectory() as td:
                stale_dir = Path(td)
                (stale_dir / "papers_18_21_bundle_certificate.json").write_text("{}\n", encoding="utf-8")
                (stale_dir / "papers_18_21_bundle_report.md").write_text(
                    report_path.read_text(encoding="utf-8"), encoding="utf-8"
                )
                with self.assertRaises(SystemExit) as cm:
                    c18.main(["--check"], committed_dir=stale_dir)
                self.assertIn("STALE ARTIFACT", str(cm.exception))

    def test_consolidate_exercises_real_run_verifier_and_kills_all_mutants(self) -> None:
        # Patch ONLY subprocess.run so production `_run_verifier` executes completely:
        # kills switching stdout->stderr AND kills removing mask_volatile_timings().
        def _make_fake_subprocess(elapsed_str: str, stderr_str: str, payload: str = "VERIFIED OK"):
            def _fake_run(cmd, **_kwargs):
                script_name = Path(cmd[1]).name
                out = f"{script_name} {payload} ({elapsed_str})\nTotal: {elapsed_str}\n"
                return subprocess.CompletedProcess(
                    args=cmd, returncode=0, stdout=out, stderr=stderr_str
                )

            return _fake_run

        with tempfile.TemporaryDirectory() as td1, tempfile.TemporaryDirectory() as td2, tempfile.TemporaryDirectory() as td3:
            p1, p2, p3 = Path(td1), Path(td2), Path(td3)
            with mock.patch.object(
                c18.subprocess, "run", side_effect=_make_fake_subprocess("0.24 s", "stderr-run-1")
            ):
                a1 = c18.consolidate(out_dir=p1)
            with mock.patch.object(
                c18.subprocess, "run", side_effect=_make_fake_subprocess("0.37 s", "stderr-run-2")
            ):
                a2 = c18.consolidate(out_dir=p2)
            with mock.patch.object(
                c18.subprocess,
                "run",
                side_effect=_make_fake_subprocess("0.24 s", "stderr-run-1", payload="CHANGED"),
            ):
                a3 = c18.consolidate(out_dir=p3)

            # Same mathematical output with different timings & stderr -> identical bytes.
            self.assertEqual(
                (p1 / "papers_18_21_bundle_certificate.json").read_bytes(),
                (p2 / "papers_18_21_bundle_certificate.json").read_bytes(),
            )
            self.assertEqual(
                (p1 / "papers_18_21_bundle_report.md").read_bytes(),
                (p2 / "papers_18_21_bundle_report.md").read_bytes(),
            )
            self.assertEqual(a1["bundle_sha256"], a2["bundle_sha256"])
            # Altered mathematical stdout MUST change the bundle SHA-256.
            self.assertNotEqual(a1["bundle_sha256"], a3["bundle_sha256"])

            # 1. Kills omitting the 4th verifier inside consolidate().
            with mock.patch.object(
                c18.subprocess, "run", side_effect=_make_fake_subprocess("0.24 s", "")
            ):
                with self.assertRaises(RuntimeError):
                    c18.consolidate(out_dir=p1, papers=c18.PAPERS_18_21[:3])

                # 2. Kills repeating Paper 18 four times instead of running all 4 unique papers.
                with self.assertRaises(RuntimeError):
                    c18.consolidate(out_dir=p1, papers=(c18.PAPERS_18_21[0],) * 4)

                # 3. Kills missing OEIS draft file on disk & duplicate draft entries.
                with self.assertRaises(FileNotFoundError):
                    c18.consolidate(out_dir=p1, root_dir=p1)
                with self.assertRaises(RuntimeError):
                    c18.consolidate(out_dir=p1, drafts=c18.OEIS_DRAFTS + (c18.OEIS_DRAFTS[0],))

            # 4. Kills empty stdout from subprocess.
            with mock.patch.object(
                c18.subprocess,
                "run",
                side_effect=lambda cmd, **_kw: subprocess.CompletedProcess(
                    args=cmd, returncode=0, stdout="", stderr="non-empty stderr"
                ),
            ):
                with self.assertRaises(RuntimeError):
                    c18.consolidate(out_dir=p1)

            # 5. Kills accepting non-zero returncode (e.g. 7) or non-hex 64-char sha256 ("z"*64).
            def _bad_rc_runner(label: str, rel: str) -> dict[str, object]:
                return {
                    "paper": label,
                    "script": rel,
                    "returncode": 7,
                    "stdout_lines": 1,
                    "stdout_sha256": "a" * 64,
                }

            with self.assertRaises(RuntimeError):
                c18.consolidate(out_dir=p1, runner=_bad_rc_runner)

            def _bad_hex_runner(label: str, rel: str) -> dict[str, object]:
                return {
                    "paper": label,
                    "script": rel,
                    "returncode": 0,
                    "stdout_lines": 1,
                    "stdout_sha256": "z" * 64,
                }

            with self.assertRaises(RuntimeError):
                c18.consolidate(out_dir=p1, runner=_bad_hex_runner)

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
