"""The cases of docs/tutorial.md and the inline examples of docs/api.md run as they are written (#516).

The ``test`` job of the CI runs the tutorial with pure Python; here it runs with every backend of
the suite. So does each ``Example:`` of the API reference, with the names that its section
documents, and a comment that is a value must be the value of the example. The examples of
docs/readers_and_buffers.md run in tests/test_readers_and_buffers.py.
"""

from __future__ import annotations

import ast
import contextlib
import importlib
import io
import re
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path
from typing import Any

import ceexp
from ceexp import _backend

DOCS = Path(__file__).resolve().parent.parent / "docs"
TUTORIAL = DOCS / "tutorial.md"
API = DOCS / "api.md"
GUIDE = DOCS / "readers_and_buffers.md"


def _anchors(text: str) -> set[str]:
    """The anchors that GitHub gives to the headings of a page without repeated headings."""
    headings = re.findall(r"^#+ (.+)$", re.sub(r"^```.*?^```$", "", text, flags=re.DOTALL | re.MULTILINE), re.MULTILINE)
    return {re.sub(r"[^\w\- ]", "", heading.lower()).replace(" ", "-") for heading in headings}


@unittest.skipUnless(TUTORIAL.is_file(), "Requires full repository checkout")
class TestTutorial(unittest.TestCase):
    def test_every_case_runs(self) -> None:
        text = TUTORIAL.read_text(encoding="utf-8")
        blocks = re.findall(r"```python\n(.*?)```", text, re.DOTALL)  # as .github/workflows/ci.yml reads them
        cases = re.findall(r"^## Case (\d+): ", text, re.MULTILINE)
        self.assertEqual(cases, [str(case) for case in range(1, len(blocks) + 1)])
        self.assertIn(f" {len(blocks)} Runnable Cases", text.partition("\n")[0])
        for case, code in enumerate(blocks, 1):
            with self.subTest(case=case), contextlib.redirect_stdout(io.StringIO()):
                exec(compile(code, f"docs/tutorial.md#case-{case}", "exec"), {})


@unittest.skipUnless(API.is_file(), "Requires full repository checkout")
class TestApiExamples(unittest.TestCase):
    def test_every_inline_example_runs(self) -> None:
        text = API.read_text(encoding="utf-8")
        ran = checked = 0
        with tempfile.TemporaryDirectory() as folder, contextlib.chdir(folder):
            terms = ceexp.certified_interval(ceexp.engel, "23571113")
            Path("b_engel.txt").write_text("".join(f"{n} {a}\n" for n, a in enumerate(terms, 1)), encoding="utf-8")
            Path("b_mmax2.txt").write_text("3 9\n4 21\n5 49\n", encoding="utf-8")
            for section in re.split(r"^## ", text, flags=re.MULTILINE):
                names: dict[str, Any] = {"ceexp": ceexp, "Fraction": Fraction, "Path": Path}
                for module in re.findall(r"`(ceexp[\w.]*)`", section.partition("\n")[0]):
                    names |= {k: v for k, v in vars(importlib.import_module(module)).items() if not k.startswith("__")}
                for example in re.findall(r"Example: `([^`\n]+)`", section):
                    ran += 1
                    if 'force_backend("rust")' in example and _backend.native() is None:
                        continue
                    with self.subTest(example=example):
                        checked += self._run_example(example, names)
        self.assertEqual(ran, text.count("Example:"), "an example is not in the form that this test reads")
        self.assertGreaterEqual(ran, 80)
        self.assertGreaterEqual(checked, 10)

    def _run_example(self, example: str, names: dict[str, Any]) -> bool:
        """Run one example; if its comment is a value, compare it and return True."""
        code, _, comment = example.partition("  # ")
        try:
            ast.parse(code, mode="eval")
        except SyntaxError:
            exec(code, names)
            return False
        value = eval(code, names)
        try:
            expected = eval(comment, names)
        except (SyntaxError, NameError):
            return False
        self.assertEqual(value, expected)
        return True


@unittest.skipUnless(API.is_file() and TUTORIAL.is_file() and GUIDE.is_file(), "Requires full repository checkout")
class TestLinks(unittest.TestCase):
    def test_links_between_the_guides(self) -> None:
        """Every link among the three pages, and within each, names a heading that exists."""
        pages = {page.name: page.read_text(encoding="utf-8") for page in (TUTORIAL, API, GUIDE)}
        links = 0
        for name, text in pages.items():
            for page, anchor in re.findall(r"\]\((\w+\.md)?(?:#([^)\s]+))?\)", text):
                target = page or name
                if target not in pages:
                    self.assertTrue((DOCS / target).is_file(), f"{name} links to {target}, which does not exist")
                elif anchor:
                    links += 1
                    self.assertIn(anchor, _anchors(pages[target]), f"{name} links to {target}#{anchor}")
        self.assertGreaterEqual(links, 5)


if __name__ == "__main__":
    unittest.main()
