"""Unit tests for scripts/audit_all_papers.py."""

from __future__ import annotations

import contextlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = ROOT / "scripts"
if not (SCRIPTS_DIR / "audit_all_papers.py").exists():
    raise unittest.SkipTest("scripts/audit_all_papers.py is not packaged in sdist")
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import audit_all_papers  # noqa: E402


class TestDiscoveryAndFiltering(unittest.TestCase):
    def test_discovers_paper_and_papers_dirs_and_skips_markdown_only(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp)
            (repo / "src" / "ceexp").mkdir(parents=True)

            p1 = repo / "paper"
            p1.mkdir()
            (p1 / "main.tex").write_text(
                "\\documentclass{amsart}\n\\begin{document}\nHello.\n\\end{document}\n",
                encoding="utf-8",
            )
            (p1 / "numbers.tex").write_text("\\newcommand{\\Foo}{1}\n", encoding="utf-8")

            p9 = repo / "paper9"
            p9.mkdir()
            (p9 / "root_stars.tex").write_text(
                "\\documentclass{amsart}\n\\begin{document}\nClean.\n\\end{document}\n",
                encoding="utf-8",
            )

            joss = repo / "papers" / "joss"
            joss.mkdir(parents=True)
            (joss / "paper.md").write_text("# JOSS Paper\n", encoding="utf-8")

            code, report = audit_all_papers.run_audit(
                repo, skip_latex=True, skip_verifiers=True
            )
            self.assertEqual(code, 0)
            self.assertTrue(report["ok"])
            papers = report["papers"]
            assert isinstance(papers, list)
            by_dir = {entry["directory"]: entry for entry in papers}

            self.assertEqual(set(by_dir.keys()), {"paper", "paper9", "papers/joss"})
            self.assertEqual(by_dir["paper"]["status"], "passed")
            self.assertEqual(by_dir["paper"]["main_tex_files"], ["paper/main.tex"])
            self.assertEqual(
                by_dir["paper"]["tex_files"],
                ["paper/main.tex", "paper/numbers.tex"],
            )
            self.assertEqual(by_dir["paper9"]["status"], "passed")
            self.assertEqual(by_dir["papers/joss"]["status"], "skipped")
            self.assertIn("markdown-only", by_dir["papers/joss"]["reason"])

    def test_positional_filter_and_missing_target(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp)
            p2 = repo / "paper2"
            p2.mkdir()
            (p2 / "doc.tex").write_text(
                "\\documentclass{article}\n\\begin{document}OK\\end{document}\n",
                encoding="utf-8",
            )
            p3 = repo / "paper3"
            p3.mkdir()
            (p3 / "bad.tex").write_text("The Nicolian residue.\n", encoding="utf-8")

            code_ok, report_ok = audit_all_papers.run_audit(
                repo, targets=["paper2/doc.tex"], skip_latex=True, skip_verifiers=True
            )
            self.assertEqual(code_ok, 0)
            self.assertEqual(len(report_ok["papers"]), 1)

            code_missing, report_missing = audit_all_papers.run_audit(
                repo, targets=["paper99"], skip_latex=True, skip_verifiers=True
            )
            self.assertEqual(code_missing, 1)
            self.assertFalse(report_missing["ok"])
            self.assertTrue(report_missing["target_errors"])


class TestNicknameDetection(unittest.TestCase):
    def _scan_text(self, content: str) -> list[audit_all_papers.NicknameViolation]:
        with tempfile.TemporaryDirectory() as tmp:
            tex = Path(tmp) / "sample.tex"
            tex.write_text(content, encoding="utf-8")
            return audit_all_papers.scan_tex_for_nicknames(tex)

    def test_flags_colloquial_nicknames_in_prose_and_titles(self) -> None:
        samples = [
            "We define the Nico-Leon series below.",
            r"Consider the Nico--Le\'on series.",
            "Using Nico–León expansions we get quadratic growth.",
            "The Nicolian residue $r_b(n)$ vanishes infinitely often.",
            "We study the Nicolian operators on composites.",
            "Orbit enters the Nicolean traps at step 3.",
            "We call $p$ a Leonian prime in base 2.",
            "The Leonian constant $\\Lambda_b$ telescopes.",
            "By Parra's duality we obtain Class-I hyperuniformity.",
            "La Dualidad de Parra y las Estrellas de Parra.",
            r"The Parra--M\"obius anti-sequence extracts $p$-adic digits.",
            r"By the Le\'on--Parra threshold laws, the bound is sharp.",
            r"Using Le\'on duality between Pierce and Engel trees.",
            r"\hypersetup{pdftitle={A Study of Nicolian Operators}, pdfauthor={Nicol\'as Le\'on Parra}}",
            r"\begin{thebibliography}{9}\bibitem{X} A.~Smith, \emph{The Nicolean Trap}, 2026.\end{thebibliography}",
        ]
        for snippet in samples:
            with self.subTest(snippet=snippet):
                violations = self._scan_text(snippet)
                self.assertGreater(len(violations), 0, f"Expected violation for: {snippet}")

    def test_allows_author_metadata_urls_and_bibliography(self) -> None:
        clean_tex = "\n".join(
            [
                r"\documentclass[11pt]{amsart}",
                r"\hypersetup{",
                r"  pdftitle={Doubly-Exponential Luroth Traps and Modular Residue Operators},",
                r"  pdfauthor={Nicol\'as Le\'on Parra},",
                r"  pdfkeywords={Luroth expansion, Pierce expansion}",
                r"}",
                r"\author{Nicol\'as Le\'on Parra}",
                r"\author[N.~Le\'on Parra]{Nicol\'as Le\'on Parra}",
                r"\begin{document}",
                r"% Comment mentioning Nico-Leon or Nicolian is ignored.",
                r"Available at \url{https://github.com/Nicolas11Leon/copeland-erdos-expansions}",
                r"and \href{https://github.com/Nicolas11Leon/copeland-erdos-expansions}{the repository}.",
                r"We follow L\"uroth, Erd\H{o}s, Shallit, and Richaud--Degert~\cite{LP26}.",
                r"\begin{thebibliography}{9}",
                r"\bibitem{LP26}",
                r"N.~Le\'on Parra,",
                r"\emph{Engel and Pierce expansions of concatenation-normal constants},",
                r"Zenodo, 2026, \doi{10.5281/zenodo.24693622}.",
                r"\bibitem{LP26b} Nicol\'as Le\'on Parra, \emph{Formal Laurent dichotomies}, 2026.",
                r"\end{thebibliography}",
                r"\end{document}",
            ]
        )
        violations = self._scan_text(clean_tex)
        self.assertEqual(violations, [])


class TestLogParsing(unittest.TestCase):
    def test_detects_overfull_and_reference_warnings(self) -> None:
        log_text = "\n".join(
            [
                "This is pdfTeX, Version 3.141592653",
                "Underfull \\hbox (badness 10000) in paragraph at lines 5--7",
                "Overfull \\hbox (12.345pt too wide) in paragraph at lines 10--12",
                "Overfull \\vbox (4.2pt too high) has occurred while \\output is active",
                "LaTeX Warning: Reference `thm:missing' on page 2 undefined on input line 55.",
                "LaTeX Warning: Citation `Ghost2026' on page 3 undefined on input line 88.",
                "LaTeX Warning: Label `eq:dup' multiply",
                "defined.",
                "LaTeX Warning: There were undefined references.",
                "LaTeX Warning: There were undefined citations.",
                "LaTeX Warning: There were multiply-defined labels.",
            ]
        )
        overfull, refs = audit_all_papers.parse_latex_log(log_text)
        self.assertEqual(len(overfull), 2)
        self.assertEqual([o.line for o in overfull], [3, 4])
        self.assertEqual(
            [r.kind for r in refs],
            [
                "undefined_reference",
                "undefined_citation",
                "multiply_defined_label",
                "undefined_references_summary",
                "undefined_citations_summary",
                "multiply_defined_summary",
            ],
        )
        self.assertEqual(refs[2].line, 7)

    def test_clean_log_reports_zero_issues(self) -> None:
        clean_log = "\n".join(
            [
                "This is pdfTeX",
                "Underfull \\hbox (badness 1200) in paragraph at lines 12--15",
                "Output written on paper.pdf (10 pages, 200000 bytes).",
            ]
        )
        overfull, refs = audit_all_papers.parse_latex_log(clean_log)
        self.assertEqual(overfull, [])
        self.assertEqual(refs, [])


class TestLatexBuildCleanupAndCLI(unittest.TestCase):
    def test_cleans_new_artifacts_and_preserves_preexisting_pdf(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp)
            pdir = repo / "paper"
            pdir.mkdir()
            tex = pdir / "manuscript.tex"
            tex.write_text(
                "\\documentclass{article}\n\\begin{document}Hi\\end{document}\n",
                encoding="utf-8",
            )
            tracked_pdf = pdir / "manuscript.pdf"
            tracked_pdf.write_bytes(b"ORIGINAL_TRACKED_PDF")

            def fake_latexmk(
                cmd: list[str], *, cwd: Path, **kwargs: object
            ) -> mock.MagicMock:
                self.assertEqual(cmd[:4], ["latexmk", "-pdf", "-halt-on-error", "-interaction=nonstopmode"])
                (cwd / "manuscript.aux").write_text("\\relax\n", encoding="utf-8")
                (cwd / "manuscript.log").write_text("Output written on manuscript.pdf\n", encoding="utf-8")
                (cwd / "manuscript.pdf").write_bytes(b"REBUILT_PDF")
                res = mock.MagicMock()
                res.returncode = 0
                return res

            with (
                mock.patch("shutil.which", return_value="/usr/bin/latexmk"),
                mock.patch("subprocess.run", side_effect=fake_latexmk),
            ):
                result = audit_all_papers.compile_and_check_latex(
                    tex, repo_root=repo, keep_build=False
                )

            self.assertEqual(result.status, "passed")
            self.assertFalse((pdir / "manuscript.aux").exists())
            self.assertFalse((pdir / "manuscript.log").exists())
            self.assertEqual(tracked_pdf.read_bytes(), b"ORIGINAL_TRACKED_PDF")

    def test_keep_build_retains_generated_artifacts(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp)
            pdir = repo / "paper3"
            pdir.mkdir()
            tex = pdir / "manuscript.tex"
            tex.write_text(
                "\\documentclass{article}\n\\begin{document}Hi\\end{document}\n",
                encoding="utf-8",
            )

            def fake_latexmk(
                cmd: list[str], *, cwd: Path, **kwargs: object
            ) -> mock.MagicMock:
                (cwd / "manuscript.log").write_text("Overfull \\hbox (2pt too wide)\n", encoding="utf-8")
                (cwd / "manuscript.pdf").write_bytes(b"NEW_PDF")
                res = mock.MagicMock()
                res.returncode = 0
                return res

            with (
                mock.patch("shutil.which", return_value="/usr/bin/latexmk"),
                mock.patch("subprocess.run", side_effect=fake_latexmk),
            ):
                result = audit_all_papers.compile_and_check_latex(
                    tex, repo_root=repo, keep_build=True
                )

            self.assertEqual(result.status, "failed")
            self.assertEqual(len(result.overfull_boxes), 1)
            self.assertTrue((pdir / "manuscript.log").exists())
            self.assertTrue((pdir / "manuscript.pdf").exists())

    def test_verifier_execution_and_json_cli(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp)
            (repo / "src" / "ceexp").mkdir(parents=True)
            (repo / "src" / "ceexp" / "__init__.py").write_text("VALUE = 42\n", encoding="utf-8")

            pdir = repo / "paper"
            pdir.mkdir()
            (pdir / "paper.md").write_text("# JOSS\n", encoding="utf-8")
            (pdir / "reproduce_table.py").write_text(
                "import argparse, ceexp\n"
                "p = argparse.ArgumentParser()\n"
                "p.add_argument('--verify', action='store_true')\n"
                "args = p.parse_args()\n"
                "assert args.verify and ceexp.VALUE == 42\n",
                encoding="utf-8",
            )

            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                code = audit_all_papers.main(
                    ["--repo-root", str(repo), "--skip-latex", "--json"]
                )
            self.assertEqual(code, 0)
            payload = json.loads(buf.getvalue())
            self.assertTrue(payload["ok"])
            self.assertEqual(payload["summary"]["passed"], 1)
            self.assertEqual(
                payload["papers"][0]["verifier_results"][0]["status"],
                "passed",
            )


if __name__ == "__main__":
    unittest.main()
