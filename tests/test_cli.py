"""Tests for the ceexp command-line interface."""

import io
import os
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from ceexp import benchmark, cli  # noqa: E402


class TestCLI(unittest.TestCase):
    def test_certify_copeland_erdos_engel(self) -> None:
        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = cli.main(
                ["certify", "--expansion", "engel", "--digits", "1000", "--limit", "6"]
            )
        self.assertEqual(rc, 0)
        out = buf.getvalue()
        self.assertIn("5, 6, 15, 15, 20, 360", out)

    def test_certify_custom_digits_file(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "custom.txt"
            # 2/5 = 0.4000... -> Luroth [3, 3, 3, ...]
            p.write_text("0.4" + "0" * 199 + "\n", encoding="utf-8")
            buf = io.StringIO()
            with redirect_stdout(buf):
                rc = cli.main(
                    [
                        "certify",
                        "--expansion",
                        "luroth",
                        "--digits-file",
                        str(p),
                        "--digits",
                        "200",
                        "--limit",
                        "5",
                    ]
                )
            self.assertEqual(rc, 0)
            self.assertIn("3, 3, 3, 3, 3", buf.getvalue())

    def test_order_subcommand(self) -> None:
        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = cli.main(["order", "10", "100000000000031"])
        self.assertEqual(rc, 0)
        self.assertIn("ord_100000000000031(10) = 50000000000015", buf.getvalue())

    def test_order_subcommand_invalid_inputs_exit_3(self) -> None:
        for argv in (["order", "10", "4"], ["order", "10", "5"], ["order", "0", "7"]):
            err_buf = io.StringIO()
            with redirect_stderr(err_buf):
                rc = cli.main(argv)
            self.assertEqual(rc, 3, f"expected exit 3 for {argv}")
            self.assertIn("ERROR:", err_buf.getvalue())

    def test_bench_subcommand_with_memory_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out_json = Path(tmp) / "bench.json"
            buf = io.StringIO()
            with redirect_stdout(buf):
                rc = cli.main(["bench", "1000", "--memory", "--output", str(out_json)])
            self.assertEqual(rc, 0)
            self.assertTrue(out_json.exists())
            out = buf.getvalue()
            self.assertIn("backend=", out)
            self.assertIn("KB)", out)

    def test_bench_default_output_writes_to_cwd_and_rejects_unknown_flags(self) -> None:
        tracked = ROOT / "experiments" / "results" / "precision_benchmark.json"
        before_bytes = tracked.read_bytes() if tracked.exists() else None
        orig_cwd = Path.cwd()
        with tempfile.TemporaryDirectory() as tmp:
            try:
                os.chdir(tmp)
                buf = io.StringIO()
                with redirect_stdout(buf):
                    rc = cli.main(["bench", "500"])
                self.assertEqual(rc, 0)
                self.assertTrue((Path(tmp) / "precision_benchmark.json").exists())
            finally:
                os.chdir(orig_cwd)
        if before_bytes is not None:
            self.assertEqual(tracked.read_bytes(), before_bytes)
        else:
            self.assertFalse(tracked.exists())

        for argv in (["--outptu", "bad.json"], ["0"], ["-1"]):
            err_buf = io.StringIO()
            with redirect_stderr(err_buf):
                with self.assertRaises(SystemExit) as ctx:
                    benchmark.main(argv)
            self.assertEqual(ctx.exception.code, 2)

    def test_digits_file_uses_full_file_when_digits_omitted(self) -> None:
        from ceexp import copeland_erdos_digits

        with tempfile.TemporaryDirectory() as tmp:
            big_file = Path(tmp) / "ce_6000.txt"
            big_file.write_text("0." + copeland_erdos_digits(6000) + "\n", encoding="utf-8")
            buf = io.StringIO()
            with redirect_stdout(buf):
                rc = cli.main(["certify", "--expansion", "engel", "--digits-file", str(big_file), "--limit", "5"])
            self.assertEqual(rc, 0)
            self.assertIn("N=6000 digits", buf.getvalue())

            # Requesting more digits than available in file emits a warning on stderr.
            buf_out = io.StringIO()
            buf_err = io.StringIO()
            with redirect_stdout(buf_out), redirect_stderr(buf_err):
                rc_warn = cli.main(
                    ["certify", "--expansion", "engel", "--digits-file", str(big_file), "--digits", "10000", "--limit", "5"]
                )
            self.assertEqual(rc_warn, 0)
            self.assertIn("WARNING:", buf_err.getvalue())
            self.assertIn("N=6000 digits", buf_out.getvalue())

    def test_nonpositive_digits_rejected_with_exit_3(self) -> None:
        bad_invocations = (
            ["bench", "0"],
            ["bench", "-1"],
            ["certify", "--digits", "0"],
            ["certify", "--digits", "-5"],
            ["certify", "--digits", "100", "--limit", "-1"],
        )
        for argv in bad_invocations:
            err_buf = io.StringIO()
            with redirect_stderr(err_buf):
                rc = cli.main(argv)
            self.assertEqual(rc, 3, f"expected exit 3 for {argv}")
            self.assertIn("ERROR:", err_buf.getvalue())


if __name__ == "__main__":
    unittest.main()
