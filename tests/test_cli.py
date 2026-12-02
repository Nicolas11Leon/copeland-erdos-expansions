"""Tests for the ceexp command-line interface."""

import io
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from ceexp import cli  # noqa: E402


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


if __name__ == "__main__":
    unittest.main()
