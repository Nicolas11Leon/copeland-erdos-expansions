"""Tests for v0.4.0 features: Luroth single-pass, reconstruct_luroth, and b-file verification."""

import io
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import ceexp  # noqa: E402
from ceexp import cli, verify  # noqa: E402


class TestVerifyV04(unittest.TestCase):
    def test_reconstruct_luroth_matches_copeland_erdos(self) -> None:
        digits = ceexp.copeland_erdos_digits(400)
        terms = ceexp.certified_interval(ceexp.luroth, digits)
        self.assertGreater(len(terms), 350)
        recon = verify.reconstruct_luroth(terms, 400)
        self.assertGreater(verify.matching_digits(recon, digits), 350)

    def test_verify_real_engel_bfile(self) -> None:
        bfile = ROOT / "data" / "b_engel_copeland_erdos_1000.txt"
        digits = ceexp.copeland_erdos_digits(5000)
        ok, checked, mismatch = verify.verify_bfile(bfile, ceexp.engel, digits)
        self.assertTrue(ok)
        self.assertGreater(checked, 150)
        self.assertIsNone(mismatch)

    def test_verify_detects_corrupted_bfile_and_cli_exit_code(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            bad = Path(tmp) / "bad.txt"
            bad.write_text("# corrupted term 4\n1 5\n2 6\n3 15\n4 999\n", encoding="utf-8")
            ok, checked, mismatch = verify.verify_bfile(
                bad, ceexp.engel, ceexp.copeland_erdos_digits(200)
            )
            self.assertFalse(ok)
            self.assertEqual(checked, 4)
            self.assertEqual(mismatch, 4)

            buf = io.StringIO()
            with redirect_stdout(buf):
                rc = cli.main(
                    ["verify", "--bfile", str(bad), "--expansion", "engel", "--digits", "200"]
                )
            self.assertEqual(rc, 1)
            self.assertIn("FAIL: mismatch at term 4", buf.getvalue())

    def test_cli_verify_real_bfile_succeeds(self) -> None:
        bfile = ROOT / "data" / "b_engel_copeland_erdos_1000.txt"
        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = cli.main(
                ["verify", "--bfile", str(bfile), "--expansion", "engel", "--digits", "2000"]
            )
        self.assertEqual(rc, 0)
        self.assertIn("OK:", buf.getvalue())


if __name__ == "__main__":
    unittest.main()
