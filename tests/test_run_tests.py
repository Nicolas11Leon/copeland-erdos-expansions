"""`scripts/run_tests.py`, which runs several files of the suite at the same time in the CI."""

from __future__ import annotations

import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "run_tests.py"
if not SCRIPT.exists():
    raise unittest.SkipTest("scripts/run_tests.py is not packaged in the sdist")

HEAD = "import os, pathlib, time, unittest, warnings\nclass T(unittest.TestCase):\n"
PASSES = HEAD + "    def test_one(self): pass\n    def test_two(self): pass\n"
FAILS = HEAD + "    def test_bad(self): self.assertEqual(1, 2)\n"
SKIPS = "import unittest\nraise unittest.SkipTest('not here')\n"
# Each of two files writes its name and waits for the other: one after another they never end.
MEETS = (
    HEAD
    + """    def test_meet(self):
        here = pathlib.Path(__file__)
        (here.parent / (here.stem + '.here')).touch()
        end = time.monotonic() + 30
        while len(list(here.parent.glob('*.here'))) < 2:
            self.assertLess(time.monotonic(), end, 'the other file did not start')
            time.sleep(0.02)
"""
)


class TestRunTests(unittest.TestCase):
    def run_suite(
        self, files: dict[str, str], *args: str, options: tuple[str, ...] = (), **env: str
    ) -> tuple[int, str]:
        """The exit status and the output of the script on a repository with these test files."""
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / "scripts").mkdir()
            (root / "tests").mkdir()
            shutil.copy(SCRIPT, root / "scripts")
            for name, text in files.items():
                (root / "tests" / name).write_text(text, encoding="utf-8")
            clean = {k: v for k, v in os.environ.items() if k != "GITHUB_ACTIONS"}
            done = subprocess.run(
                [sys.executable, *options, str(root / "scripts" / "run_tests.py"), *args],
                capture_output=True,
                env=clean | env,
                timeout=120,
            )
        return done.returncode, done.stdout.decode("utf-8").replace("\r\n", "\n")

    def test_every_file_passes(self) -> None:
        code, text = self.run_suite({"test_a.py": PASSES, "test_b.py": SKIPS, "helper.py": "1 / 0"})
        self.assertEqual(code, 0, text)
        self.assertRegex(text, r"(?m)^test_a\.py: 2 tests, 0 skipped, ")
        self.assertRegex(text, r"(?m)^test_b\.py: 1 tests, 1 skipped, ")
        self.assertRegex(text, r"(?m)^2 files, 3 tests, 1 skipped, ")
        self.assertTrue(text.endswith("OK\n"), text)
        self.assertNotIn("test_one", text)

    def test_a_failure_fails_the_suite_and_prints_its_output(self) -> None:
        code, text = self.run_suite({"test_a.py": PASSES, "test_b.py": FAILS})
        self.assertEqual(code, 1)
        self.assertRegex(text, r"(?m)^FAILED \(exit status 1\) test_b\.py: 1 tests")
        self.assertIn("AssertionError: 1 != 2", text)
        self.assertRegex(text, r"(?m)^2 files, 3 tests, 0 skipped, ")
        self.assertTrue(text.endswith("FAILED: test_b.py (exit status 1)\n"), text)

    def test_a_file_that_does_not_load_or_runs_nothing_fails(self) -> None:
        code, text = self.run_suite({"test_a.py": "import a_module_that_is_not_there\n", "test_b.py": "\n"})
        self.assertEqual(code, 1)
        self.assertIn("a_module_that_is_not_there", text)
        self.assertRegex(text, r"FAILED: test_a\.py \(exit status 1\), test_b\.py \((exit status 5|no test ran)\)\n$")

    def test_a_file_past_the_timeout_fails(self) -> None:
        slow = HEAD + "    def test_slow(self):\n        print('it began', flush=True)\n        time.sleep(60)\n"
        code, text = self.run_suite({"test_a.py": slow}, "--timeout", "3")
        self.assertEqual(code, 1)
        self.assertIn("it began", text)
        self.assertTrue(text.endswith("FAILED: test_a.py (stopped at the timeout)\n"), text)

    def test_files_run_at_the_same_time(self) -> None:
        code, text = self.run_suite({"test_a.py": MEETS, "test_b.py": MEETS}, "-j", "2")
        self.assertEqual(code, 0, text)

    def test_warnings_and_environment_reach_the_tests(self) -> None:
        warns = HEAD + "    def test_warns(self): warnings.warn('old', DeprecationWarning)\n"
        self.assertEqual(self.run_suite({"test_a.py": warns})[0], 0)
        code, text = self.run_suite({"test_a.py": warns}, options=("-W", "error::DeprecationWarning"))
        self.assertEqual(code, 1)
        self.assertIn("DeprecationWarning: old", text)
        reads = HEAD + "    def test_reads(self): self.assertEqual(os.environ['CEEXP_BACKEND'], 'rust')\n"
        self.assertEqual(self.run_suite({"test_a.py": reads}, CEEXP_BACKEND="rust")[0], 0)

    def test_the_log_of_github_folds_what_passes(self) -> None:
        code, text = self.run_suite({"test_a.py": PASSES, "test_b.py": FAILS}, GITHUB_ACTIONS="true")
        self.assertEqual(code, 1)
        group = text[text.index("::group::test_a.py: 2 tests") : text.index("::endgroup::")]
        self.assertIn("test_one", group)
        self.assertRegex(text, r"(?m)^::error::FAILED \(exit status 1\) test_b\.py")
        self.assertNotIn("::group::test_b.py", text)

    def test_patterns_choose_files_and_none_is_an_error(self) -> None:
        files = {"test_a.py": PASSES, "test_b.py": FAILS}
        self.assertEqual(self.run_suite(files, "test_a.py")[0], 0)
        self.assertEqual(self.run_suite(files, "test_c*.py")[0], 2)
        self.assertEqual(self.run_suite(files, "-j", "0")[0], 2)

    def test_the_named_files_exist_and_no_file_is_left_out(self) -> None:
        spec = importlib.util.spec_from_file_location("run_tests", SCRIPT)
        assert spec is not None and spec.loader is not None
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module  # the dataclass looks its module up
        try:
            spec.loader.exec_module(module)
            names = module.select(["test*.py"])
        finally:
            del sys.modules[spec.name]
        self.assertEqual(sorted(names), sorted(path.name for path in (ROOT / "tests").glob("test*.py")))
        self.assertEqual(tuple(names[: len(module.LONGEST)]), module.LONGEST)
        self.assertLessEqual(set(module.ALONE), set(names))


if __name__ == "__main__":
    unittest.main()
