"""Offline unit tests for scripts/bibcheck.py."""

from __future__ import annotations

import email.message
import json
import sys
import tempfile
import unittest
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = ROOT / "scripts"
if not (SCRIPTS_DIR / "bibcheck.py").exists():
    raise unittest.SkipTest("scripts/bibcheck.py is not packaged in sdist")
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

    def test_regression_t4_wrong_volume_and_pages_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tex = Path(tmp) / "t4_wrong_vol_pages.tex"
            tex.write_text(
                "\\begin{thebibliography}{9}\n"
                "\\bibitem{Sh84}\n"
                "J.~O.~Shallit,\n"
                "\\emph{Some predictable Pierce expansions},\n"
                "Fibonacci Quart.\\ 29 (1984), 101--105.\n"
                "\\doi{10.1080/00150517.1984.12429869}\n"
                "\\end{thebibliography}\n",
                encoding="utf-8",
            )
            real_shallit = bibcheck.RemoteMetadata(
                source="Crossref",
                authors=("Shallit",),
                title="Some Predictable Pierce Expansions",
                year=1984,
                volume="22",
                first_page="332",
            )
            with mock.patch.object(bibcheck, "fetch_doi_metadata", return_value=real_shallit):
                code, msgs = bibcheck.run_checks([str(tex)], online=True, skip_self_titles=True)
            self.assertEqual(code, 1, msg="\n".join(msgs))
            joined = "\n".join(msgs)
            self.assertIn("Sh84", joined)
            self.assertIn("volume mismatch", joined)

            # Matching volume (22) with wrong pages (101--105) must still fail on first page
            tex_vol_ok = Path(tmp) / "t4_wrong_pages_only.tex"
            tex_vol_ok.write_text(
                "\\begin{thebibliography}{9}\n"
                "\\bibitem{Sh84}\n"
                "J.~O.~Shallit,\n"
                "\\emph{Some predictable Pierce expansions},\n"
                "Fibonacci Quart.\\ \\textbf{22}(4) (1984), 101--105.\n"
                "\\doi{10.1080/00150517.1984.12429869}\n"
                "\\end{thebibliography}\n",
                encoding="utf-8",
            )
            with mock.patch.object(bibcheck, "fetch_doi_metadata", return_value=real_shallit):
                code_p, msgs_p = bibcheck.run_checks(
                    [str(tex_vol_ok)], online=True, skip_self_titles=True
                )
            self.assertEqual(code_p, 1, msg="\n".join(msgs_p))
            self.assertIn("first page mismatch", "\n".join(msgs_p))

    def test_regression_t5_single_title_word_swapped_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tex = Path(tmp) / "t5_swapped_title.tex"
            tex.write_text(
                "\\begin{thebibliography}{9}\n"
                "\\bibitem{Sh84}\n"
                "J.~O.~Shallit,\n"
                "\\emph{Some predictable Engel expansions},\n"
                "Fibonacci Quart.\\ \\textbf{22}(4) (1984), 332--335.\n"
                "\\doi{10.1080/00150517.1984.12429869}\n"
                "\\end{thebibliography}\n",
                encoding="utf-8",
            )
            real_shallit = bibcheck.RemoteMetadata(
                source="Crossref",
                authors=("Shallit",),
                title="Some Predictable Pierce Expansions",
                year=1984,
                volume="22",
                first_page="332",
            )
            with mock.patch.object(bibcheck, "fetch_doi_metadata", return_value=real_shallit):
                code, msgs = bibcheck.run_checks([str(tex)], online=True, skip_self_titles=True)
            self.assertEqual(code, 1, msg="\n".join(msgs))
            joined = "\n".join(msgs)
            self.assertIn("Sh84", joined)
            self.assertIn("engel", joined)

    def test_regression_t6_missing_coauthors_and_swapped_word_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tex = Path(tmp) / "t6_bbdk96.tex"
            tex.write_text(
                "\\begin{thebibliography}{9}\n"
                "\\bibitem{BBDK96}\n"
                "K.~Dajani and C.~Kraaikamp,\n"
                "\\emph{Ergodic properties of generalized Engel series},\n"
                "Acta Arith.\\ \\textbf{74} (1996), no.~4, 311--327.\n"
                "\\doi{10.4064/aa-74-4-311-327}\n"
                "\\end{thebibliography}\n",
                encoding="utf-8",
            )
            real_bbdk = bibcheck.RemoteMetadata(
                source="Crossref",
                authors=("Barrionuevo", "Burton", "Dajani", "Kraaikamp"),
                title="Ergodic properties of generalized Lüroth series",
                year=1996,
                volume="74",
                first_page="311",
            )
            with mock.patch.object(bibcheck, "fetch_doi_metadata", return_value=real_bbdk):
                code, msgs = bibcheck.run_checks([str(tex)], online=True, skip_self_titles=True)
            self.assertEqual(code, 1, msg="\n".join(msgs))
            self.assertIn("BBDK96", "\n".join(msgs))

    def test_missing_coauthors_with_identical_title_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tex = Path(tmp) / "missing_coauthors.tex"
            tex.write_text(
                "\\begin{thebibliography}{9}\n"
                "\\bibitem{BBDK96}\n"
                "K.~Dajani and C.~Kraaikamp,\n"
                "\\emph{Ergodic properties of generalized L\\\"uroth series},\n"
                "Acta Arith.\\ \\textbf{74} (1996), no.~4, 311--327.\n"
                "\\doi{10.4064/aa-74-4-311-327}\n"
                "\\end{thebibliography}\n",
                encoding="utf-8",
            )
            real_bbdk = bibcheck.RemoteMetadata(
                source="Crossref",
                authors=("Barrionuevo", "Burton", "Dajani", "Kraaikamp"),
                title="Ergodic properties of generalized Lüroth series",
                year=1996,
                volume="74",
                first_page="311",
            )
            with mock.patch.object(bibcheck, "fetch_doi_metadata", return_value=real_bbdk):
                code, msgs = bibcheck.run_checks([str(tex)], online=True, skip_self_titles=True)
            self.assertEqual(code, 1, msg="\n".join(msgs))
            joined = "\n".join(msgs)
            self.assertIn("BBDK96", joined)
            self.assertIn("author count mismatch", joined)

    def test_et_al_and_book_subtitle_omission_pass_while_swapped_subtitle_fails(self) -> None:
        occ_etal = bibcheck.IdentifierOccurrence(
            kind="doi",
            value="10.6028/NIST.SP.800-22r1a",
            path=Path("paper/test.tex"),
            entry_key="NIST",
            authors_text=r"A.~Rukhin et al., \emph{",
            title_text="A statistical test suite for random and pseudorandom number generators for cryptographic applications",
            context_text="",
            year_text="2010",
            source_kind="bibitem",
        )
        remote_nist = bibcheck.RemoteMetadata(
            source="Crossref",
            authors=("Bassham", "Rukhin", "Soto", "Nechvatal", "Smid"),
            title="A statistical test suite for random and pseudorandom number generators for cryptographic applications",
            year=2010,
        )
        ok_etal, _ = bibcheck.metadata_matches(occ_etal, remote_nist)
        self.assertTrue(ok_etal)

        occ_short_book = bibcheck.IdentifierOccurrence(
            kind="doi",
            value="10.1000/book",
            path=Path("paper/test.tex"),
            entry_key="Ri90",
            authors_text=r"T.~J.~Rivlin, \emph{",
            title_text="Chebyshev Polynomials",
            context_text="",
            year_text="1990",
            source_kind="bibitem",
        )
        remote_book = bibcheck.RemoteMetadata(
            source="Crossref",
            authors=("Rivlin",),
            title="Chebyshev Polynomials: From Approximation Theory to Algebra and Number Theory",
            year=1990,
        )
        ok_book, _ = bibcheck.metadata_matches(occ_short_book, remote_book)
        self.assertTrue(ok_book)

        occ_bad_book = bibcheck.IdentifierOccurrence(
            kind="doi",
            value="10.1000/book",
            path=Path("paper/test.tex"),
            entry_key="Ri90",
            authors_text=r"T.~J.~Rivlin, \emph{",
            title_text="Chebyshev Expansions",
            context_text="",
            year_text="1990",
            source_kind="bibitem",
        )
        ok_bad_book, _ = bibcheck.metadata_matches(occ_bad_book, remote_book)
        self.assertFalse(ok_bad_book)

    def test_bibtex_wrong_volume_or_page_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            bib = Path(tmp) / "bad_vol.bib"
            bib.write_text(
                "@article{Shallit1984,\n"
                "  author = {Shallit, Jeffrey O.},\n"
                "  title = {Some predictable {Pierce} expansions},\n"
                "  journal = {The Fibonacci Quarterly},\n"
                "  volume = {29},\n"
                "  pages = {101--105},\n"
                "  year = {1984},\n"
                "  doi = {10.1080/00150517.1984.12429869}\n"
                "}\n",
                encoding="utf-8",
            )
            real_shallit = bibcheck.RemoteMetadata(
                source="Crossref",
                authors=("Shallit",),
                title="Some Predictable Pierce Expansions",
                year=1984,
                volume="22",
                first_page="332",
            )
            with mock.patch.object(bibcheck, "fetch_doi_metadata", return_value=real_shallit):
                code, msgs = bibcheck.run_checks([str(bib)], online=True, skip_self_titles=True)
            self.assertEqual(code, 1, msg="\n".join(msgs))
            self.assertIn("volume mismatch", "\n".join(msgs))

    def test_allowlist_entry_sha256_invalidated_on_edit(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            original_raw = (
                "J.~H.~E.~Cohn,\n"
                "\\emph{On square Fibonacci numbers},\n"
                "J.\\ London Math.\\ Soc.\\ \\textbf{39} (1964), 537--540."
            )
            valid_hash = bibcheck.compute_entry_sha256(original_raw)
            allowlist_file = tmp_path / "allowlist.json"
            allowlist_file.write_text(
                json.dumps(
                    {
                        "entries": {
                            "Co64": {
                                "author": "J. H. E. Cohn",
                                "title": "On square Fibonacci numbers",
                                "year": 1964,
                                "entry_sha256": valid_hash,
                            }
                        }
                    }
                ),
                encoding="utf-8",
            )

            tex = tmp_path / "paper.tex"
            tex.write_text(
                f"\\begin{{thebibliography}}{{9}}\n\\bibitem{{Co64}}\n{original_raw}\n\\end{{thebibliography}}\n",
                encoding="utf-8",
            )
            code_ok, msgs_ok = bibcheck.run_checks(
                [str(tex)],
                online=False,
                strict_no_id=True,
                skip_self_titles=True,
                allowlist_path=allowlist_file,
            )
            self.assertEqual(code_ok, 0, msg="\n".join(msgs_ok))

            # Support list of hashes (e.g. same key formatted slightly differently across papers)
            allowlist_file.write_text(
                json.dumps(
                    {
                        "entries": {
                            "Co64": {
                                "author": "J. H. E. Cohn",
                                "title": "On square Fibonacci numbers",
                                "year": 1964,
                                "entry_sha256": ["0" * 64, valid_hash],
                            }
                        }
                    }
                ),
                encoding="utf-8",
            )
            code_list_ok, msgs_list_ok = bibcheck.run_checks(
                [str(tex)],
                online=False,
                strict_no_id=True,
                skip_self_titles=True,
                allowlist_path=allowlist_file,
            )
            self.assertEqual(code_list_ok, 0, msg="\n".join(msgs_list_ok))

            # Editing a number (pages 537--540 -> 537--541) must invalidate entry_sha256
            edited_num_raw = original_raw.replace("537--540", "537--541")
            tex.write_text(
                f"\\begin{{thebibliography}}{{9}}\n\\bibitem{{Co64}}\n{edited_num_raw}\n\\end{{thebibliography}}\n",
                encoding="utf-8",
            )
            code_num, msgs_num = bibcheck.run_checks(
                [str(tex)],
                online=False,
                strict_no_id=True,
                skip_self_titles=True,
                allowlist_path=allowlist_file,
            )
            self.assertEqual(code_num, 1, msg="\n".join(msgs_num))
            self.assertIn("entry_sha256 mismatch", "\n".join(msgs_num))

            # Editing a word (London -> Oxford) must invalidate entry_sha256
            edited_word_raw = original_raw.replace("London", "Oxford")
            tex.write_text(
                f"\\begin{{thebibliography}}{{9}}\n\\bibitem{{Co64}}\n{edited_word_raw}\n\\end{{thebibliography}}\n",
                encoding="utf-8",
            )
            code_word, msgs_word = bibcheck.run_checks(
                [str(tex)],
                online=False,
                strict_no_id=True,
                skip_self_titles=True,
                allowlist_path=allowlist_file,
            )
            self.assertEqual(code_word, 1, msg="\n".join(msgs_word))
            self.assertIn("entry_sha256 mismatch", "\n".join(msgs_word))

    def test_discover_files_and_manuscript_titles_recurse_into_papers_and_ignore_artifacts(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp)
            p1 = repo / "paper"
            p1.mkdir()
            p1_tex = p1 / "expansions-copeland-erdos.tex"
            p1_tex.write_text(
                r"\title{Engel and Pierce expansions of concatenation-normal constants}" + "\n",
                encoding="utf-8",
            )

            p12 = repo / "papers" / "prime-power-residue-conservation"
            p12.mkdir(parents=True)
            p12_tex = p12 / "prime-power-residue-conservation.tex"
            p12_tex.write_text(
                r"\title{Prime-Power Residue Invariance, Vandermonde Conservation Laws, and One-Dimensional Matrix Fermat Quotients}"
                + "\n"
                + r"\begin{thebibliography}{9}"
                + "\n"
                + r"\bibitem{OEIS} OEIS Foundation Inc., \emph{The On-Line Encyclopedia of Integer Sequences}, \url{https://oeis.org} (accessed 2026-12-08)."
                + "\n"
                + r"\end{thebibliography}"
                + "\n",
                encoding="utf-8",
            )
            p12_bib = p12 / "extra.bib"
            p12_bib.write_text(
                "@article{Sh84, author={J. O. Shallit}, title={Some predictable Pierce expansions}, year={1984}, doi={10.1080/00150517.1984.12429869}}\n",
                encoding="utf-8",
            )

            # Ignored directories must never be discovered
            for ignored_name in (".hidden", "tmp", "build", "site", "auditorias"):
                ign = repo / "papers" / ignored_name
                ign.mkdir(parents=True)
                (ign / "ignored.tex").write_text(r"\title{Should Be Ignored}" + "\n", encoding="utf-8")
                (ign / "ignored.bib").write_text("@misc{X, title={Ignored}, year={2026}}\n", encoding="utf-8")

            discovered = bibcheck.discover_files(None, base_dir=repo)
            rel_discovered = {p.relative_to(repo).as_posix() for p in discovered}
            self.assertEqual(
                rel_discovered,
                {
                    "paper/expansions-copeland-erdos.tex",
                    "papers/prime-power-residue-conservation/prime-power-residue-conservation.tex",
                    "papers/prime-power-residue-conservation/extra.bib",
                },
            )

            titles = bibcheck.discover_manuscript_titles(repo)
            rel_titles = {p.relative_to(repo).as_posix(): t for p, t in titles.items()}
            self.assertIn(
                "papers/prime-power-residue-conservation/prime-power-residue-conservation.tex",
                rel_titles,
            )
            self.assertEqual(len(rel_titles), 2)

            lp26e = bibcheck.BibEntry(
                source_kind="bibitem",
                key="LP26e",
                raw_text="",
                authors_text=r"N.~Le\'on Parra",
                title_text="Prime-Power Residue Invariance, Vandermonde Conservation Laws, and One-Dimensional Matrix Fermat Quotients",
                year_text="2026",
                dois=(),
                arxiv_ids=(),
                has_url=False,
                entry_type="bibitem",
                path=Path("papers/multiplicative-fibonacci-concatenations/main.tex"),
            )
            self.assertEqual(bibcheck.check_self_citations(repo, [lp26e]), [])

            # Both old and new OEIS hashes pass against real repository allowlist
            code, msgs = bibcheck.run_checks(
                [str(p12_tex)], online=False, strict_no_id=True, skip_self_titles=True
            )
            self.assertEqual(code, 0, msg="\n".join(msgs))

    def test_load_allowlist_merges_dropin_directory_and_hashes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            main_allow = root / "bibcheck_allowlist.json"
            dropin_dir = root / "bibcheck_allowlist.d"
            dropin_dir.mkdir()

            h1 = "ca7285774d41027f13f5fb94e36a9bb769bdf1a6b03432c2382e3c8176d27faf"
            h2 = "496d12356bf3d2821fea2f0a59c3c6f610afd8571ef125dd221f14ded7f011f3"
            main_allow.write_text(
                json.dumps(
                    {
                        "entries": {
                            "OEIS": {
                                "author": "OEIS Foundation Inc.",
                                "title": "The On-Line Encyclopedia of Integer Sequences",
                                "year": None,
                                "entry_sha256": h1,
                            }
                        }
                    }
                ),
                encoding="utf-8",
            )
            (dropin_dir / "OEIS.json").write_text(
                json.dumps(
                    {
                        "entries": {
                            "OEIS": {
                                "author": "OEIS Foundation Inc.",
                                "title": "The On-Line Encyclopedia of Integer Sequences",
                                "year": None,
                                "entry_sha256": h2,
                            }
                        }
                    }
                ),
                encoding="utf-8",
            )
            (dropin_dir / "Ma37.json").write_text(
                json.dumps(
                    {
                        "author": "K. Mahler",
                        "title": "Arithmetische Eigenschaften einer Klasse von Dezimalbrüchen",
                        "year": 1937,
                        "entry_sha256": "827e013d03c161f412d9330ddf8da720ff156dd5758d35684a3e72d7de16d7e5",
                    }
                ),
                encoding="utf-8",
            )

            merged = bibcheck.load_allowlist(main_allow)
            self.assertEqual(set(merged.keys()), {"OEIS", "Ma37"})
            self.assertEqual(merged["OEIS"]["entry_sha256"], [h1, h2])

        # Verify actual repository allowlist + drop-ins load cleanly
        repo_allow = bibcheck.load_allowlist()
        self.assertIn("OEIS", repo_allow)
        self.assertIsInstance(repo_allow["OEIS"]["entry_sha256"], list)
        self.assertEqual(
            set(repo_allow["OEIS"]["entry_sha256"]),  # type: ignore[arg-type]
            {
                "ca7285774d41027f13f5fb94e36a9bb769bdf1a6b03432c2382e3c8176d27faf",
                "496d12356bf3d2821fea2f0a59c3c6f610afd8571ef125dd221f14ded7f011f3",
            },
        )
        for key in ("DK11", "La09", "Ma37", "HB96", "Se43"):
            self.assertIn(key, repo_allow)

    def test_crossref_multiple_publication_years_accepts_print_year(self) -> None:
        # Crossref works can report online-first 'issued' (e.g., 2016) and later 'published-print' (2018).
        payload = {
            "status": "ok",
            "message": {
                "author": [{"given": "Pierre", "family": "Dusart"}],
                "title": ["Explicit estimates of some functions over primes"],
                "issued": {"date-parts": [[2016, 10, 27]]},
                "published-online": {"date-parts": [[2016, 10, 27]]},
                "published-print": {"date-parts": [[2018, 1]]},
                "journal-issue": {"issue": "1", "published-print": {"date-parts": [[2018, 1]]}},
                "volume": "45",
                "issue": "1",
                "page": "227-251",
            },
        }
        body = json.dumps(payload).encode("utf-8")
        with tempfile.TemporaryDirectory() as tmp:
            tex = Path(tmp) / "du18.tex"
            tex.write_text(
                "\\begin{thebibliography}{9}\n"
                "\\bibitem{Du18}\n"
                "P.~Dusart,\n"
                "\\emph{Explicit estimates of some functions over primes},\n"
                "Ramanujan J.\\ \\textbf{45} (2018), no.~1, 227--251. "
                "\\doi{10.1007/s11139-016-9839-4}\n"
                "\\end{thebibliography}\n",
                encoding="utf-8",
            )
            empty_allow = Path(tmp) / "empty_allowlist.json"
            empty_allow.write_text('{"entries": {}}\n', encoding="utf-8")
            with mock.patch.object(bibcheck, "_http_get", return_value=(200, body)):
                code, msgs = bibcheck.run_checks(
                    [str(tex)],
                    online=True,
                    skip_self_titles=True,
                    allowlist_path=empty_allow,
                )
            self.assertEqual(code, 0, msg="\n".join(msgs))

            # Citing a year outside drift of all Crossref dates must still fail.
            tex_bad = Path(tmp) / "du18_bad_year.tex"
            tex_bad.write_text(
                "\\begin{thebibliography}{9}\n"
                "\\bibitem{Du18}\n"
                "P.~Dusart,\n"
                "\\emph{Explicit estimates of some functions over primes},\n"
                "Ramanujan J.\\ \\textbf{45} (2021), no.~1, 227--251. "
                "\\doi{10.1007/s11139-016-9839-4}\n"
                "\\end{thebibliography}\n",
                encoding="utf-8",
            )
            with mock.patch.object(bibcheck, "_http_get", return_value=(200, body)):
                code_bad, msgs_bad = bibcheck.run_checks(
                    [str(tex_bad)],
                    online=True,
                    skip_self_titles=True,
                    allowlist_path=empty_allow,
                )
            self.assertEqual(code_bad, 1, msg="\n".join(msgs_bad))
            self.assertIn("year mismatch", "\n".join(msgs_bad))

            # Years only inside journal-issue are also collected.
            ji_msg: dict[str, object] = {
                "author": [{"family": "Dusart"}],
                "title": ["Explicit estimates of some functions over primes"],
                "issued": {"date-parts": [[2016]]},
                "journal-issue": {"published-print": {"date-parts": [[2018]]}},
            }
            ji_meta = bibcheck._parse_crossref_work(ji_msg)
            self.assertEqual(ji_meta.years, (2016, 2018))

    def test_repo_papers_pass_offline(self) -> None:
        # Structural, duplicate, format, and allowlist offline checks pass on paper*/.
        # Self-citation title drift on qa is verified separately by test_self_citation_consistency_detects_desync.
        discovered = bibcheck.discover_files(None, base_dir=ROOT)
        self.assertGreaterEqual(len(discovered), 10)
        code, msgs = bibcheck.run_checks(
            [str(p) for p in sorted(ROOT.glob("paper*")) if p.is_dir()],
            online=False,
            strict_no_id=True,
            skip_self_titles=True,
        )
        self.assertEqual(code, 0, msg="\n".join(msgs))


ARXIV_URL = "https://export.arxiv.org/api/query?id_list=1209.4396"
CROSSREF_URL = "https://api.crossref.org/works/10.1080/00150517.1984.12429869"
SHALLIT_1984 = (
    "\\begin{thebibliography}{9}\n"
    "\\bibitem{Sh84}\n"
    "J.~Shallit,\n"
    "\\emph{Some predictable Pierce expansions},\n"
    "Fibonacci Quart.\\ \\textbf{22} (1984), 332--335.\n"
    "\\doi{10.1080/00150517.1984.12429869}\n"
    "\\end{thebibliography}\n"
)


def _http_error(code: int, retry_after: str | None = None) -> urllib.error.HTTPError:
    """Return an HTTP error as ``urlopen`` raises it, with an optional Retry-After header."""
    headers = email.message.Message()
    if retry_after is not None:
        headers["Retry-After"] = retry_after
    return urllib.error.HTTPError("https://example.invalid/", code, "scripted", headers, None)


class _FakeResponse:
    def __init__(self, status: int, body: bytes) -> None:
        self.status = status
        self._body = body

    def __enter__(self) -> _FakeResponse:
        return self

    def __exit__(self, *args: object) -> None:
        return None

    def read(self) -> bytes:
        return self._body


class _FakeNetwork:
    """Scripted stand-ins for ``urlopen``, ``time.sleep`` and ``time.monotonic``.

    Each outcome of *script* answers one request: an exception is raised, a pair
    ``(status, body)`` is returned. A request takes 0.1 s of fake time; a sleep advances
    the fake clock by its length. Nothing touches the network.
    """

    def __init__(self, *script: BaseException | tuple[int, bytes]) -> None:
        self.script = list(script)
        self.now = 1000.0
        self.sleeps: list[float] = []
        self.request_times: list[float] = []
        self.log: list[str] = []

    def urlopen(self, req: urllib.request.Request, timeout: float = 0.0) -> _FakeResponse:
        self.request_times.append(self.now)
        self.now += 0.1
        outcome = self.script.pop(0)
        if isinstance(outcome, BaseException):
            raise outcome
        return _FakeResponse(*outcome)

    def sleep(self, seconds: float) -> None:
        self.sleeps.append(seconds)
        self.now += seconds

    def clock(self) -> float:
        return self.now

    def get(self, url: str, state: bibcheck.RetryState | None = None) -> tuple[int, bytes]:
        return bibcheck._http_get(
            url,
            timeout=5.0,
            opener=self.urlopen,
            sleep=self.sleep,
            clock=self.clock,
            state=state if state is not None else bibcheck.RetryState(),
            log=self.log.append,
        )


class TestBibcheckRetries(unittest.TestCase):
    """Retries of the online checks (#480), with a scripted network and clock."""

    def test_parse_retry_after_seconds_and_dates(self) -> None:
        now = datetime(2026, 12, 24, 12, 0, 0, tzinfo=timezone.utc)
        self.assertEqual(bibcheck.parse_retry_after("120", now=now), 120.0)
        self.assertEqual(bibcheck.parse_retry_after(" 0 ", now=now), 0.0)
        self.assertEqual(
            bibcheck.parse_retry_after("Thu, 24 Dec 2026 12:01:30 GMT", now=now), 90.0
        )
        # A date without a zone (-0000) is read as UTC; a date in the past asks for no wait.
        self.assertEqual(
            bibcheck.parse_retry_after("Thu, 24 Dec 2026 12:00:05 -0000", now=now), 5.0
        )
        self.assertEqual(
            bibcheck.parse_retry_after("Wed, 21 Oct 2015 07:28:00 GMT", now=now), 0.0
        )
        for malformed in (None, "", "soon", "-5", "1.5", "12 s", "Thu, 24 Dec 99999 12:00:00 GMT"):
            self.assertIsNone(bibcheck.parse_retry_after(malformed, now=now), msg=repr(malformed))

    def test_arxiv_429_backs_off_for_minutes_before_success(self) -> None:
        net = _FakeNetwork(*[_http_error(429)] * 4, (200, b"<feed/>"))
        state = bibcheck.RetryState()
        self.assertEqual(net.get(ARXIV_URL, state), (200, b"<feed/>"))
        self.assertEqual(net.sleeps, [10.0, 20.0, 40.0, 60.0])
        self.assertEqual(len(net.request_times), 5)
        self.assertEqual(state.budget_sec, bibcheck.RETRY_BUDGET_SEC - 130.0)
        self.assertIn("export.arxiv.org: HTTP 429; retry 1 of 6 in 10 s", net.log[0])

    def test_arxiv_429_that_persists_fails_after_250_seconds(self) -> None:
        net = _FakeNetwork(*[_http_error(429)] * 7)
        self.assertEqual(net.get(ARXIV_URL), (429, b""))
        self.assertEqual(net.sleeps, list(bibcheck.ARXIV_RETRY_DELAYS_SEC))
        self.assertEqual(sum(net.sleeps), 250.0)
        self.assertEqual(len(net.request_times), 7)
        self.assertIn("giving up after 6 retries", net.log[-1])

    def test_arxiv_timeout_follows_the_arxiv_schedule(self) -> None:
        net = _FakeNetwork(TimeoutError("The read operation timed out"), (200, b"<feed/>"))
        self.assertEqual(net.get(ARXIV_URL), (200, b"<feed/>"))
        self.assertEqual(net.sleeps, [10.0])

    def test_arxiv_requests_stay_three_seconds_apart(self) -> None:
        state = bibcheck.RetryState()
        net = _FakeNetwork((200, b"first"), (200, b"second"))
        self.assertEqual(net.get(ARXIV_URL, state), (200, b"first"))
        net.now += 0.5
        self.assertEqual(net.get(ARXIV_URL, state), (200, b"second"))
        self.assertEqual(len(net.sleeps), 1)
        self.assertAlmostEqual(net.sleeps[0], 2.5)
        # The second request starts three seconds after the first one ended.
        self.assertAlmostEqual(net.request_times[1] - (net.request_times[0] + 0.1), 3.0)

    def test_retry_after_longer_than_the_schedule_is_honoured(self) -> None:
        net = _FakeNetwork(_http_error(429, "7"), (200, b"{}"))
        self.assertEqual(net.get(CROSSREF_URL), (200, b"{}"))
        self.assertEqual(net.sleeps, [7.0])

    def test_retry_after_shorter_than_the_schedule_keeps_the_schedule(self) -> None:
        net = _FakeNetwork(
            _http_error(429, "1"),
            _http_error(503, "Wed, 21 Oct 2015 07:28:00 GMT"),
            (200, b"{}"),
        )
        self.assertEqual(net.get(CROSSREF_URL), (200, b"{}"))
        self.assertEqual(net.sleeps, [2.0, 4.0])

    def test_retry_after_beyond_the_cap_fails_at_once(self) -> None:
        net = _FakeNetwork(_http_error(429, "3600"))
        self.assertEqual(net.get(ARXIV_URL), (429, b""))
        self.assertEqual(net.sleeps, [])
        self.assertEqual(len(net.request_times), 1)
        self.assertIn("Retry-After asks for 3600 s, more than 120 s", net.log[-1])

    def test_retry_budget_bounds_the_waits_of_a_run(self) -> None:
        state = bibcheck.RetryState(budget_sec=31.0)
        net = _FakeNetwork(*[_http_error(429)] * 3)
        self.assertEqual(net.get(ARXIV_URL, state), (429, b""))
        self.assertEqual(net.sleeps, [10.0, 20.0])
        self.assertEqual(state.budget_sec, 1.0)
        self.assertIn("1 s left of the retry budget of 300 s, short of 40 s", net.log[-1])
        # The next request of the same run gets no wait it cannot afford.
        later = _FakeNetwork(_http_error(503))
        self.assertEqual(later.get(CROSSREF_URL, state), (503, b""))
        self.assertEqual(later.sleeps, [])

    def test_throttling_from_crossref_uses_the_longer_schedule(self) -> None:
        net = _FakeNetwork(*[_http_error(429)] * 5, (200, b"{}"))
        self.assertEqual(net.get(CROSSREF_URL), (200, b"{}"))
        self.assertEqual(net.sleeps, [2.0, 4.0, 8.0, 16.0, 32.0])
        net = _FakeNetwork(_http_error(503), (200, b"{}"))
        self.assertEqual(net.get(CROSSREF_URL), (200, b"{}"))
        self.assertEqual(net.sleeps, [2.0])

    def test_transient_failures_keep_the_schedule_of_4_2_0(self) -> None:
        net = _FakeNetwork(_http_error(502), _http_error(500), (200, b"{}"))
        self.assertEqual(net.get(CROSSREF_URL), (200, b"{}"))
        self.assertEqual(net.sleeps, [0.75, 1.5])
        net = _FakeNetwork(*[TimeoutError("The read operation timed out")] * 4)
        with self.assertRaisesRegex(RuntimeError, r"Network error fetching .*timed out"):
            net.get(CROSSREF_URL)
        self.assertEqual(net.sleeps, [0.75, 1.5, 3.0])

    def test_client_errors_are_not_retried(self) -> None:
        for code in (400, 403, 404):
            net = _FakeNetwork(_http_error(code))
            self.assertEqual(net.get(CROSSREF_URL), (code, b""))
            self.assertEqual(net.sleeps, [])
            self.assertEqual(net.log, [])

    def test_datacite_failure_is_not_reported_as_a_missing_doi(self) -> None:
        doi = "10.5281/zenodo.24693622"
        with mock.patch.object(bibcheck, "_http_get", side_effect=[(404, b""), (503, b"")]):
            with self.assertRaisesRegex(RuntimeError, r"DataCite returned HTTP 503 .*Crossref: HTTP 404"):
                bibcheck.fetch_doi_metadata(doi, timeout=1.0)
        with mock.patch.object(bibcheck, "_http_get", side_effect=[(404, b""), (404, b"")]):
            with self.assertRaisesRegex(RuntimeError, "not found on Crossref or DataCite"):
                bibcheck.fetch_doi_metadata(doi, timeout=1.0)

    def test_failed_lookup_fails_every_occurrence_with_one_request(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            paths = []
            for name in ("first.tex", "second.tex"):
                path = Path(tmp) / name
                path.write_text(SHALLIT_1984, encoding="utf-8")
                paths.append(str(path))
            failure = RuntimeError("Crossref returned HTTP 429 for DOI '10.1080/00150517.1984.12429869'")
            with (
                mock.patch.object(bibcheck, "fetch_doi_metadata", side_effect=failure) as fetch,
                mock.patch.object(bibcheck.time, "sleep"),
            ):
                code, msgs = bibcheck.run_checks(paths, online=True, skip_self_titles=True)
        self.assertEqual(code, 1, msg="\n".join(msgs))
        self.assertEqual(fetch.call_count, 1)
        failed = [m for m in msgs if m.startswith("ERROR:") and "HTTP 429" in m]
        self.assertEqual(len(failed), 2, msg="\n".join(msgs))
        self.assertTrue(any("first.tex" in m for m in failed))
        self.assertTrue(any("second.tex" in m for m in failed))

    def test_each_online_run_starts_with_the_full_retry_budget(self) -> None:
        saved = bibcheck._RETRY_STATE.budget_sec
        self.addCleanup(setattr, bibcheck._RETRY_STATE, "budget_sec", saved)
        bibcheck._RETRY_STATE.budget_sec = 0.0
        real_shallit = bibcheck.RemoteMetadata(
            source="Crossref",
            authors=("Shallit",),
            title="Some Predictable Pierce Expansions",
            year=1984,
            volume="22",
            first_page="332",
        )
        with tempfile.TemporaryDirectory() as tmp:
            tex = Path(tmp) / "sh84.tex"
            tex.write_text(SHALLIT_1984, encoding="utf-8")
            with (
                mock.patch.object(bibcheck, "fetch_doi_metadata", return_value=real_shallit),
                mock.patch.object(bibcheck.time, "sleep"),
            ):
                code, msgs = bibcheck.run_checks([str(tex)], online=True, skip_self_titles=True)
        self.assertEqual(code, 0, msg="\n".join(msgs))
        self.assertEqual(bibcheck._RETRY_STATE.budget_sec, bibcheck.RETRY_BUDGET_SEC)


if __name__ == "__main__":
    unittest.main()
