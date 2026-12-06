"""Offline unit tests for scripts/bibcheck.py."""

from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import bibcheck  # noqa: E402


class TestBibcheckOffline(unittest.TestCase):
    def test_extract_dois_and_arxiv_ids(self) -> None:
        sample = (
            r"\bibitem{A} A.~Author, \emph{Title}, J. Math. (2020). "
            r"\doi{10.1090/S0002-9904-1946-08657-7}."
            "\n"
            r"\bibitem{B} B.~Author, \emph{Preprint}, \texttt{arXiv:1209.4396}, 2012."
            "\n"
            r"Archived at 10.5281/zenodo.24693622, and see arXiv:2401.12345v2."
        )
        self.assertEqual(
            bibcheck.extract_dois(sample),
            ["10.1090/S0002-9904-1946-08657-7", "10.5281/zenodo.24693622"],
        )
        self.assertEqual(
            bibcheck.extract_arxiv_ids(sample),
            ["1209.4396", "2401.12345v2"],
        )

    def test_strip_latex_accents_preserves_words(self) -> None:
        self.assertEqual(bibcheck.strip_latex_accents(r"L{\"u}roth, J."), "Luroth, J.")
        self.assertEqual(bibcheck.strip_latex_accents(r"P.~Erd\H{o}s"), "P. Erdos")
        self.assertEqual(bibcheck.strip_latex_accents(r"Le{\'o}n Parra"), "Leon Parra")

    def test_offline_rejects_missing_year_and_title(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tex = Path(tmp) / "bad.tex"
            tex.write_text(
                "\\begin{thebibliography}{9}\n"
                "\\bibitem{NoYear} J.~Doe, \\emph{A Real Title}, J. Math.\n"
                "\\bibitem{NoTitle} J.~Doe, 2020.\n"
                "\\end{thebibliography}\n",
                encoding="utf-8",
            )
            code, msgs = bibcheck.run_checks([str(tex)], online=False)
            self.assertEqual(code, 1)
            joined = "\n".join(msgs)
            self.assertIn("missing publication year", joined)
            self.assertIn("missing title", joined)

    def test_offline_rejects_duplicates_and_corrupt_patterns(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            bib = Path(tmp) / "dup.bib"
            bib.write_text(
                "@article{KeyOne,\n"
                "  author = {Doe, J.},\n"
                "  title = {First Paper},\n"
                "  year = {2021},\n"
                "  doi = {10.5802/jtnb.41}\n"
                "}\n"
                "@article{KeyOne,\n"
                "  author = {Doe, J.},\n"
                "  title = {Second Paper TODO},\n"
                "  year = {2022},\n"
                "  doi = {10.5802/jtnb.41}\n"
                "}\n",
                encoding="utf-8",
            )
            code, msgs = bibcheck.run_checks([str(bib)], online=False)
            self.assertEqual(code, 1)
            joined = "\n".join(msgs)
            self.assertIn("duplicate citation key 'KeyOne'", joined)
            self.assertIn("duplicate DOI '10.5802/jtnb.41'", joined)
            self.assertIn("unresolved placeholder token", joined)

    def test_offline_rejects_malformed_arxiv_and_placeholder_doi(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tex = Path(tmp) / "corrupt.tex"
            tex.write_text(
                "\\begin{thebibliography}{9}\n"
                "\\bibitem{Fake} A.~Author, \\emph{Test}, preprint, arXiv:badid, 2024.\n"
                "\\bibitem{FakeDoi} B.~Author, \\emph{Test Two}, 2024, \\doi{10.1234/fake.99}.\n"
                "\\end{thebibliography}\n",
                encoding="utf-8",
            )
            code, msgs = bibcheck.run_checks([str(tex)], online=False)
            self.assertEqual(code, 1)
            joined = "\n".join(msgs)
            self.assertIn("malformed arXiv ID", joined)
            self.assertIn("placeholder DOI", joined)

    def test_metadata_matches_author_or_title_and_catches_mismatch(self) -> None:
        occ = bibcheck.IdentifierOccurrence(
            kind="doi",
            value="10.1007/BF01443883",
            path=Path("paper/paper.bib"),
            entry_key="Luroth1883",
            authors_text=r"L{\"u}roth, J.",
            title_text="Ueber eine eindeutige Entwickelung von Zahlen in eine unendliche Reihe",
            context_text="",
        )
        good_remote = bibcheck.RemoteMetadata(
            source="Crossref",
            authors=("Lüroth",),
            title="Ueber eine eindeutige Entwickelung von Zahlen in eine unendliche Reihe",
        )
        ok, _ = bibcheck.metadata_matches(occ, good_remote)
        self.assertTrue(ok)

        wrong_remote = bibcheck.RemoteMetadata(
            source="Crossref",
            authors=("CompletelyDifferent",),
            title="Unrelated Quantum Gravity Monograph",
        )
        ok_bad, _ = bibcheck.metadata_matches(occ, wrong_remote)
        self.assertFalse(ok_bad)

    def test_repo_papers_pass_offline(self) -> None:
        code, msgs = bibcheck.run_checks(
            [str(p) for p in sorted(ROOT.glob("paper*")) if p.is_dir()],
            online=False,
        )
        self.assertEqual(code, 0, msg="\n".join(msgs))


if __name__ == "__main__":
    unittest.main()
