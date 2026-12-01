"""Tests for v0.4.x features: Luroth reconstruction, strict b-file verification, and CLI edge cases."""

import functools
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

    def test_verify_partial_when_digits_insufficient(self) -> None:
        # 1000-term b-file with only 5000 digits (~161 certifiable) must return PARTIAL (not OK!).
        bfile = ROOT / "data" / "b_engel_copeland_erdos_1000.txt"
        digits = ceexp.copeland_erdos_digits(5000)
        res = verify.verify_bfile(bfile, ceexp.engel, digits)
        self.assertEqual(res.status, "PARTIAL")
        self.assertFalse(res.ok)
        self.assertGreater(res.checked, 150)
        self.assertEqual(res.total, 1000)

        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = cli.main(
                ["verify", "--bfile", str(bfile), "--expansion", "engel", "--digits", "5000"]
            )
        self.assertEqual(rc, 2)
        self.assertIn("PARTIAL:", buf.getvalue())

    def test_verify_full_ok_and_index_errors(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            good = Path(tmp) / "good100.txt"
            terms_100 = ceexp.certified_interval(ceexp.engel, ceexp.copeland_erdos_digits(5000))[:100]
            good.write_text(
                "\n".join(f"{i} {v}" for i, v in enumerate(terms_100, start=1)) + "\n",
                encoding="utf-8",
            )
            buf = io.StringIO()
            with redirect_stdout(buf):
                rc = cli.main(
                    ["verify", "--bfile", str(good), "--expansion", "engel", "--digits", "5000", "--offset", "1"]
                )
            self.assertEqual(rc, 0)
            self.assertIn("OK: all 100 of 100", buf.getvalue())

            # Shifted indices (+5) must fail INDEX_ERROR when --offset 1 is required.
            shifted = Path(tmp) / "shifted.txt"
            shifted.write_text(
                "\n".join(f"{i + 5} {v}" for i, v in enumerate(terms_100[:10], start=1)) + "\n",
                encoding="utf-8",
            )
            res_shift = verify.verify_bfile(
                shifted, ceexp.engel, ceexp.copeland_erdos_digits(1000), expected_offset=1
            )
            self.assertEqual(res_shift.status, "INDEX_ERROR")
            self.assertFalse(res_shift.ok)

            # Non-consecutive gap in indices must fail even without explicit offset.
            gapped = Path(tmp) / "gapped.txt"
            gapped.write_text("1 5\n2 6\n4 15\n", encoding="utf-8")
            res_gap = verify.verify_bfile(gapped, ceexp.engel, ceexp.copeland_erdos_digits(500))
            self.assertEqual(res_gap.status, "INDEX_ERROR")
            self.assertFalse(res_gap.ok)

    def test_verify_detects_corrupted_bfile_and_cli_exit_code(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            bad = Path(tmp) / "bad.txt"
            bad.write_text("# corrupted term 4\n1 5\n2 6\n3 15\n4 999\n", encoding="utf-8")
            res = verify.verify_bfile(
                bad, ceexp.engel, ceexp.copeland_erdos_digits(200)
            )
            self.assertEqual(res.status, "MISMATCH")
            self.assertFalse(res.ok)
            self.assertEqual(res.mismatch_index, 4)

            buf = io.StringIO()
            with redirect_stdout(buf):
                rc = cli.main(
                    ["verify", "--bfile", str(bad), "--expansion", "engel", "--digits", "200"]
                )
            self.assertEqual(rc, 1)
            self.assertIn("MISMATCH:", buf.getvalue())

    def test_digits_file_rejects_nonzero_integer_part_unless_stripped(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            pi_file = Path(tmp) / "pi.txt"
            pi_file.write_text("3.14159265358979323846264338327950288419716939937510\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                cli.main(["certify", "--digits-file", str(pi_file), "--digits", "50"])

            buf = io.StringIO()
            with redirect_stdout(buf):
                rc = cli.main(
                    ["certify", "--digits-file", str(pi_file), "--strip-integer-part", "--digits", "50", "--limit", "5"]
                )
            self.assertEqual(rc, 0)
            self.assertIn("Certified", buf.getvalue())

    def test_partial_wrapper_uses_fast_single_pass(self) -> None:
        digits = ceexp.copeland_erdos_digits(1000)
        p_engel = functools.partial(ceexp.engel, max_terms=40)
        got = ceexp.certified_interval(p_engel, digits)
        ref = ceexp.certified_interval(ceexp.engel, digits)[:40]
        self.assertEqual(got, ref)


if __name__ == "__main__":
    unittest.main()
