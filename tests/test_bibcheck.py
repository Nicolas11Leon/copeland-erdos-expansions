"""Offline unit tests for scripts/bibcheck.py."""

from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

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

    def test_metadata_matches_requires_both_author_and_title(self) -> None:
        occ = bibcheck.IdentifierOccurrence(
            kind="doi",
            value="10.1007/BF01443883",
            path=Path("paper/paper.bib"),
            entry_key="Luroth1883",
            authors_text=r"L{\"u}roth, J.",
            title_text="Ueber eine eindeutige Entwickelung von Zahlen in eine unendliche Reihe",
            context_text="",
            year_text="1883",
        )
        # Same author, unrelated title -> must fail
        wrong_title = bibcheck.RemoteMetadata(
            source="Crossref",
            authors=("Lüroth",),
            title="Unrelated Quantum Gravity Monograph",
            year=1883,
        )
        ok_title, _ = bibcheck.metadata_matches(occ, wrong_title)
        self.assertFalse(ok_title)

        # Same title, unrelated author -> must fail
        wrong_author = bibcheck.RemoteMetadata(
            source="Crossref",
            authors=("CompletelyDifferent",),
            title="Ueber eine eindeutige Entwickelung von Zahlen in eine unendliche Reihe",
            year=1883,
        )
        ok_author, _ = bibcheck.metadata_matches(occ, wrong_author)
        self.assertFalse(ok_author)

    def test_regression_fake_title_real_arxiv_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tex = Path(tmp) / "fake_arxiv_title.tex"
            tex.write_text(
                "\\begin{thebibliography}{9}\n"
                "\\bibitem{La13}\n"
                "J.~C.~Lagarias,\n"
                "\\emph{The arithmetic derivative and its generalizations},\n"
                "preprint, \\texttt{arXiv:1303.1856}, 2013.\n"
                "\\end{thebibliography}\n",
                encoding="utf-8",
            )
            real_lagarias = bibcheck.RemoteMetadata(
                source="arXiv",
                authors=("Lagarias",),
                title="Euler's constant: Euler's work and modern developments",
                year=2013,
            )
            with mock.patch.object(bibcheck, "fetch_arxiv_metadata", return_value=real_lagarias):
                code, msgs = bibcheck.run_checks([str(tex)], online=True, skip_self_titles=True)
            self.assertEqual(code, 1, msg="\n".join(msgs))
            joined = "\n".join(msgs)
            self.assertIn("La13", joined)
            self.assertIn("0 overlapping keywords", joined)

    def test_regression_fabricated_no_id_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tex = Path(tmp) / "fabricated_no_id.tex"
            tex.write_text(
                "\\begin{thebibliography}{9}\n"
                "\\bibitem{Inv24}\n"
                "Q.~Inventado,\n"
                "\\emph{On Imaginary Hyperbolic Congruences},\n"
                "Ann.\\ Fict.\\ Math.\\ (2024), 1--10.\n"
                "\\end{thebibliography}\n",
                encoding="utf-8",
            )
            with mock.patch.object(bibcheck, "fetch_bibliographic_metadata", return_value=None):
                code, msgs = bibcheck.run_checks([str(tex)], online=True, skip_self_titles=True)
            self.assertEqual(code, 1, msg="\n".join(msgs))
            self.assertIn("Inv24", "\n".join(msgs))

            unrelated = bibcheck.RemoteMetadata(
                source="Crossref-search",
                authors=("RealAuthor",),
                title="Completely Unrelated Paper on Topology",
                year=2024,
            )
            with mock.patch.object(
                bibcheck, "fetch_bibliographic_metadata", return_value=unrelated
            ):
                code2, msgs2 = bibcheck.run_checks([str(tex)], online=True, skip_self_titles=True)
            self.assertEqual(code2, 1, msg="\n".join(msgs2))
            self.assertIn("Inv24", "\n".join(msgs2))

    def test_regression_wrong_edition_year_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tex = Path(tmp) / "wrong_edition_year.tex"
            tex.write_text(
                "\\begin{thebibliography}{9}\n"
                "\\bibitem{IR90}\n"
                "K.~Ireland and M.~Rosen,\n"
                "\\emph{A Classical Introduction to Modern Number Theory},\n"
                "2nd ed., Springer, New York, 1990.\n"
                "\\doi{10.1007/978-1-4757-1779-2}\n"
                "\\end{thebibliography}\n",
                encoding="utf-8",
            )
            remote_1982 = bibcheck.RemoteMetadata(
                source="Crossref",
                authors=("Ireland", "Rosen"),
                title="A Classical Introduction to Modern Number Theory",
                year=1982,
            )
            with mock.patch.object(bibcheck, "fetch_doi_metadata", return_value=remote_1982):
                code, msgs = bibcheck.run_checks([str(tex)], online=True, skip_self_titles=True)
            self.assertEqual(code, 1, msg="\n".join(msgs))
            joined = "\n".join(msgs)
            self.assertIn("IR90", joined)
            self.assertIn("year mismatch: cited 1990 vs Crossref 1982", joined)

    def test_self_citation_consistency_detects_desync(self) -> None:
        synced = bibcheck.BibEntry(
            source_kind="bibitem",
            key="LP26",
            raw_text="",
            authors_text=r"N.~Le\'on Parra",
            title_text="Engel and Pierce expansions of concatenation-normal constants",
            year_text="2026",
            dois=(),
            arxiv_ids=(),
            has_url=False,
            entry_type="bibitem",
            path=Path("paper2/test.tex"),
        )
        self.assertEqual(bibcheck.check_self_citations(ROOT, [synced]), [])

        desynced = bibcheck.BibEntry(
            source_kind="bibitem",
            key="LP26",
            raw_text="",
            authors_text=r"N.~Le\'on Parra",
            title_text="Pierce and Engel expansions of Copeland--Erdos constants",
            year_text="2026",
            dois=(),
            arxiv_ids=(),
            has_url=False,
            entry_type="bibitem",
            path=Path("paper3/test.tex"),
        )
        errs = bibcheck.check_self_citations(ROOT, [desynced])
        self.assertEqual(len(errs), 1)
        self.assertIn("self-citation title mismatch", errs[0])

    def test_offline_strict_no_id_rejects_unlisted(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tex = Path(tmp) / "unlisted_no_id.tex"
            tex.write_text(
                "\\begin{thebibliography}{9}\n"
                "\\bibitem{Unk24}\n"
                "Q.~Inventado,\n"
                "\\emph{On Imaginary Hyperbolic Congruences},\n"
                "Ann.\\ Fict.\\ Math.\\ (2024), 1--10.\n"
                "\\end{thebibliography}\n",
                encoding="utf-8",
            )
            code_warn, msgs_warn = bibcheck.run_checks(
                [str(tex)], online=False, strict_no_id=False, skip_self_titles=True
            )
            self.assertEqual(code_warn, 0, msg="\n".join(msgs_warn))
            self.assertIn("WARNING:", "\n".join(msgs_warn))

            code_strict, msgs_strict = bibcheck.run_checks(
                [str(tex)], online=False, strict_no_id=True, skip_self_titles=True
            )
            self.assertEqual(code_strict, 1, msg="\n".join(msgs_strict))
            self.assertIn("Unk24", "\n".join(msgs_strict))

    def test_repo_papers_pass_offline(self) -> None:
        # Structural, duplicate, format, and allowlist offline checks pass on paper*/.
        # Self-citation title drift on qa is verified separately by test_self_citation_consistency_detects_desync.
        code, msgs = bibcheck.run_checks(
            [str(p) for p in sorted(ROOT.glob("paper*")) if p.is_dir()],
            online=False,
            strict_no_id=True,
            skip_self_titles=True,
        )
        self.assertEqual(code, 0, msg="\n".join(msgs))


if __name__ == "__main__":
    unittest.main()
