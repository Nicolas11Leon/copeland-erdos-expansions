"""Tests for v0.4.x features: Luroth reconstruction, strict b-file verification, and CLI edge cases."""

import functools
import io
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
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

    @unittest.skipUnless(
        (ROOT / "data" / "b_engel_copeland_erdos_1000.txt").exists(),
        "requires full repository checkout (data/)",
    )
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

            # Shifted indices (+5) must fail INDEX_ERROR by default (without passing --offset).
            shifted = Path(tmp) / "shifted.txt"
            shifted.write_text(
                "\n".join(f"{i + 5} {v}" for i, v in enumerate(terms_100[:10], start=1)) + "\n",
                encoding="utf-8",
            )
            res_shift = verify.verify_bfile(
                shifted, ceexp.engel, ceexp.copeland_erdos_digits(1000)
            )
            self.assertEqual(res_shift.status, "INDEX_ERROR")
            self.assertFalse(res_shift.ok)

            buf_shift = io.StringIO()
            with redirect_stdout(buf_shift):
                rc_shift = cli.main(
                    ["verify", "--bfile", str(shifted), "--expansion", "engel", "--digits", "1000"]
                )
            self.assertEqual(rc_shift, 1)
            self.assertIn("INDEX_ERROR:", buf_shift.getvalue())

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
            err_buf = io.StringIO()
            with redirect_stderr(err_buf):
                rc_err = cli.main(["certify", "--digits-file", str(pi_file), "--digits", "50"])
            self.assertEqual(rc_err, 3)
            self.assertIn("ERROR:", err_buf.getvalue())

            buf = io.StringIO()
            with redirect_stdout(buf):
                rc = cli.main(
                    ["certify", "--digits-file", str(pi_file), "--strip-integer-part", "--digits", "50", "--limit", "5"]
                )
            self.assertEqual(rc, 0)
            self.assertIn("Certified", buf.getvalue())

    def test_bfile_extra_columns_large_ints_and_cf_default_offset(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            # Extra column must be rejected (ValueError in API, exit code 3 in CLI).
            extra = Path(tmp) / "extra.txt"
            extra.write_text("1 5 999\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                verify.parse_bfile(extra)
            err_buf = io.StringIO()
            with redirect_stderr(err_buf):
                rc_extra = cli.main(["verify", "--bfile", str(extra), "--expansion", "engel", "--digits", "100"])
            self.assertEqual(rc_extra, 3)
            self.assertIn("ERROR:", err_buf.getvalue())

            # Arbitrary-size integer (>4300 digits) must parse without hitting Python's str limit.
            huge = Path(tmp) / "huge.txt"
            huge_val = "1" + ("0" * 5000)
            huge.write_text(f"1 {huge_val}\n", encoding="utf-8")
            parsed = verify.parse_bfile(huge)
            self.assertEqual(parsed[0][0], 1)
            self.assertEqual(parsed[0][1], 10**5000)

            # Continued fraction b-file starting at OEIS offset 0 must succeed by default.
            cf_terms = ceexp.certified_interval(ceexp.continued_fraction, ceexp.copeland_erdos_digits(200))[:10]
            cf_file = Path(tmp) / "cf.txt"
            cf_file.write_text(
                "\n".join(f"{i} {v}" for i, v in enumerate(cf_terms, start=0)) + "\n",
                encoding="utf-8",
            )
            res_cf = verify.verify_bfile(cf_file, ceexp.continued_fraction, ceexp.copeland_erdos_digits(200))
            self.assertEqual(res_cf.status, "OK")
            self.assertTrue(res_cf.ok)
            buf_cf = io.StringIO()
            with redirect_stdout(buf_cf):
                rc_cf = cli.main(["verify", "--bfile", str(cf_file), "--expansion", "continued_fraction", "--digits", "200"])
            self.assertEqual(rc_cf, 0)
            self.assertIn("OK:", buf_cf.getvalue())

    def test_partial_wrapper_uses_fast_single_pass(self) -> None:
        digits = ceexp.copeland_erdos_digits(1000)
        p_engel = functools.partial(ceexp.engel, max_terms=40)
        got = ceexp.certified_interval(p_engel, digits)
        ref = ceexp.certified_interval(ceexp.engel, digits)[:40]
        self.assertEqual(got, ref)

    def test_functools_wraps_semantic_wrapper_is_not_bypassed(self) -> None:
        # Regression test: a @functools.wraps(engel) decorator that alters semantics (e.g. 2x)
        # must NOT be unwrapped to the raw engel fast path.
        @functools.wraps(ceexp.engel)
        def engel_of_double(n: int, d: int, **kw: int) -> list[int]:
            return ceexp.engel(2 * n, d, **kw)

        digits = ceexp.copeland_erdos_digits(300)
        got = ceexp.certified_interval(engel_of_double, digits)
        raw = ceexp.certified_interval(ceexp.engel, digits)
        # For C = 0.2357..., 2C = 0.4714... has Engel prefix [3, 3, 5, ...], not [5, 6, 15, ...].
        self.assertEqual(got[:3], [3, 3, 5])
        self.assertNotEqual(got[:3], raw[:3])

    def test_cli_greedy_large_digits_no_str_limit_crash(self) -> None:
        # At N=20,000, the last greedy denominator exceeds Python's 4300-digit str(int) limit.
        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = cli.main(["certify", "--expansion", "greedy", "--digits", "20000", "--limit", "0"])
        self.assertEqual(rc, 0)
        out = buf.getvalue()
        self.assertIn("Certified", out)
        self.assertGreater(len(out), 6000)

    def test_verify_bfile_huge_mismatch_no_str_limit_crash(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            bad = Path(tmp) / "huge_mismatch.txt"
            bad.write_text("1 " + ("9" * 5000) + "\n", encoding="utf-8")
            res = verify.verify_bfile(bad, ceexp.engel, ceexp.copeland_erdos_digits(200))
            self.assertEqual(res.status, "MISMATCH")
            self.assertFalse(res.ok)
            self.assertEqual(res.mismatch_index, 1)
            self.assertIn("certified=5", res.detail)

    def test_greedy_negative_max_terms_and_reconstruct_empty(self) -> None:
        with self.assertRaises(ValueError):
            ceexp.greedy_egyptian(1, 3, max_terms=-1)
        self.assertEqual(verify.reconstruct([], False, 10), "0" * 10)
        self.assertEqual(verify.reconstruct([], True, 5), "0" * 5)


if __name__ == "__main__":
    unittest.main()
