"""`scripts/run_together.sh`, which runs the parts of a CI job at the same time, and the names
by which `rerun-unstarted-jobs.yml` finds the workflows that it watches."""

from __future__ import annotations

import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "run_together.sh"
WORKFLOWS = ROOT / ".github" / "workflows"
if not SCRIPT.exists() or not WORKFLOWS.exists():
    raise unittest.SkipTest("the CI scripts are not packaged in the sdist")


@unittest.skipIf(sys.platform == "win32" or shutil.which("bash") is None, "needs a POSIX bash")
class TestRunTogether(unittest.TestCase):
    def run_parts(self, *parts: str, cwd: str | None = None) -> tuple[int, list[str], str]:
        done = subprocess.run(
            ["bash", str(SCRIPT), *parts], capture_output=True, text=True, timeout=60, cwd=cwd
        )
        return done.returncode, done.stdout.splitlines(), done.stderr

    def test_all_parts_pass(self) -> None:
        code, lines, _ = self.run_parts("one", "echo a; echo b >&2", "two", "printf c")
        self.assertEqual(code, 0)
        text = "\n".join(lines)
        for line in ("[one] a", "[one] b", "[two] c"):
            self.assertIn(line, text)
        self.assertRegex(text, r"(?m)^one: passed after \d+ s$")
        self.assertRegex(text, r"(?m)^two: passed after \d+ s$")
        self.assertNotIn("its whole output", text)

    def test_a_failure_fails_the_whole_and_stops_nothing(self) -> None:
        code, lines, _ = self.run_parts(
            "bad", "echo before; exit 3", "good", "sleep 0.3; echo finished"
        )
        self.assertEqual(code, 1)
        self.assertIn("[good] finished", lines)
        again = lines.index("=== bad failed; its whole output:")
        self.assertEqual(lines[again + 1 : again + 3], ["before", "=== parts run at the same time"])
        self.assertRegex("\n".join(lines), r"(?m)^bad: FAILED \(exit 3\) after \d+ s$")

    def test_each_part_is_strict(self) -> None:
        for command in ("false; echo past", "false | cat; echo past", "echo $unset_name; echo past"):
            with self.subTest(command=command):
                code, lines, _ = self.run_parts("strict", command)
                self.assertEqual(code, 1)
                self.assertNotIn("[strict] past", lines)

    def test_parts_run_at_the_same_time(self) -> None:
        # Each part waits for a file that the other writes: one after another they never end.
        wait = "for _ in $(seq 200); do [ -e {0} ] && exit 0; sleep 0.05; done; exit 1"
        with tempfile.TemporaryDirectory() as folder:
            code, lines, _ = self.run_parts(
                "left", "touch a; " + wait.format("b"), "right", "touch b; " + wait.format("a"),
                cwd=folder,
            )
        self.assertEqual(code, 0, lines)

    def test_names_and_lines_are_printed_as_they_are(self) -> None:
        code, lines, _ = self.run_parts("a|b&c\\d %s", "printf '  x\\\\y %%d\\n\\nlast'")
        self.assertEqual(code, 0)
        self.assertEqual(lines[:3], ["[a|b&c\\d %s]   x\\y %d", "[a|b&c\\d %s] ", "[a|b&c\\d %s] last"])

    def test_usage(self) -> None:
        for parts in ((), ("name",), ("name", "true", "other")):
            with self.subTest(parts=parts):
                code, _, err = self.run_parts(*parts)
                self.assertEqual(code, 2)
                self.assertIn("usage:", err)


class TestWatchedWorkflows(unittest.TestCase):
    def test_watched_workflows_exist_by_name(self) -> None:
        # GitHub matches `workflow_run.workflows` by name and says nothing when a name matches no
        # workflow, so a renamed workflow would stop being re-run without a sign.
        names = set()
        for path in WORKFLOWS.glob("*.yml"):
            found = re.search(r"(?m)^name: (.+)$", path.read_text(encoding="utf-8"))
            self.assertIsNotNone(found, path.name)
            assert found is not None
            names.add(found.group(1).strip())
        text = (WORKFLOWS / "rerun-unstarted-jobs.yml").read_text(encoding="utf-8")
        watched = re.search(r"(?m)^    workflows: \[(.+)\]$", text)
        self.assertIsNotNone(watched)
        assert watched is not None
        listed = [name.strip() for name in watched.group(1).split(",")]
        self.assertEqual(listed, ["CI", "Publish to PyPI"])
        self.assertLessEqual(set(listed), names)


if __name__ == "__main__":
    unittest.main()
