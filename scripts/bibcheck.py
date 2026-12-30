#!/usr/bin/env python3
"""Verify LaTeX and BibTeX bibliography references offline and online.

Scans ``.tex`` and ``.bib`` files under ``paper*/`` (or paths passed via CLI),
extracts DOIs and arXiv IDs, checks structural validity / duplicates / corrupt
patterns offline, and in ``--online`` mode verifies every DOI and arXiv ID
against Crossref (with DataCite fallback for Zenodo/DataCite DOIs) and arXiv.

Usage:
    python3 scripts/bibcheck.py --offline
    python3 scripts/bibcheck.py --online
"""

from __future__ import annotations

import argparse
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from datetime import datetime, timezone
import difflib
import email.utils
import hashlib
import json
from pathlib import Path
import re
import sys
import time
from typing import Any
import unicodedata
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

DOI_RE = re.compile(r"10\.\d{4,9}/[^\s}\],;\"'<>]+")
ARXIV_RE = re.compile(
    r"(?i)arXiv:(\d{4}\.\d{4,5}(?:v\d+)?|[a-z-]+(?:\.[A-Z]{2})?/\d{7}(?:v\d+)?)"
)
ARXIV_CANDIDATE_RE = re.compile(r"(?i)arXiv:([^\s}\],;\"'<>]+)")
DOI_CMD_RE = re.compile(r"\\doi\{([^}]*)\}")
BIBITEM_RE = re.compile(r"\\bibitem(?:\[[^\]]*\])?\{([^}]+)\}")
BIBTEX_HEAD_RE = re.compile(r"@([A-Za-z]+)\s*\{\s*([^,\s]+)\s*,")
YEAR_RE = re.compile(r"\b(1[6-9]\d{2}|20\d{2})\b")
CORRUPT_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("unresolved placeholder token", re.compile(r"\b(?:TODO|FIXME|TBD|XXXX)\b|\?\?\?")),
    ("bracketed template placeholder", re.compile(r"\[(?:year|title|doi|author|arxiv)\]", re.I)),
    ("placeholder DOI", re.compile(r"10\.(?:0000|1234|9999)/", re.I)),
    ("placeholder arXiv ID", re.compile(r"(?i)arXiv:(?:0000\.0000|1234\.5678|9999\.9999)")),
)

VALID_DOI_RE = re.compile(r"^10\.\d{4,9}/[A-Za-z0-9._;()/:+-]+$")
VALID_ARXIV_NEW_RE = re.compile(r"^(\d{2})(0[1-9]|1[0-2])\.\d{4,5}(?:v\d+)?$")
VALID_ARXIV_OLD_RE = re.compile(r"^[a-z-]+(?:\.[A-Z]{2})?/\d{7}(?:v\d+)?$")

STOPWORDS = frozenset(
    {
        # English function words
        "a",
        "about",
        "after",
        "all",
        "among",
        "an",
        "and",
        "any",
        "are",
        "as",
        "at",
        "be",
        "before",
        "between",
        "both",
        "but",
        "by",
        "can",
        "during",
        "each",
        "for",
        "from",
        "had",
        "has",
        "have",
        "her",
        "here",
        "his",
        "how",
        "in",
        "into",
        "is",
        "it",
        "its",
        "more",
        "most",
        "no",
        "not",
        "of",
        "on",
        "or",
        "other",
        "our",
        "out",
        "over",
        "same",
        "several",
        "should",
        "so",
        "some",
        "such",
        "than",
        "that",
        "the",
        "their",
        "them",
        "then",
        "there",
        "these",
        "they",
        "this",
        "those",
        "through",
        "to",
        "under",
        "upon",
        "via",
        "was",
        "were",
        "what",
        "when",
        "where",
        "which",
        "while",
        "who",
        "with",
        "within",
        "without",
        # German function words
        "als",
        "am",
        "auf",
        "aus",
        "bei",
        "bis",
        "das",
        "dem",
        "den",
        "der",
        "des",
        "die",
        "durch",
        "ein",
        "eine",
        "einem",
        "einen",
        "einer",
        "eines",
        "fur",
        "gegen",
        "im",
        "mit",
        "nach",
        "ohne",
        "uber",
        "um",
        "und",
        "unter",
        "vom",
        "von",
        "vor",
        "wie",
        "zu",
        "zum",
        "zur",
        # French function words
        "au",
        "aux",
        "avec",
        "ce",
        "ces",
        "dans",
        "de",
        "des",
        "du",
        "elle",
        "en",
        "et",
        "il",
        "la",
        "le",
        "les",
        "leur",
        "leurs",
        "mais",
        "ou",
        "par",
        "pour",
        "que",
        "qui",
        "sans",
        "ses",
        "son",
        "sur",
        "un",
        "une",
    }
)

USER_AGENT = (
    "ceexp-bibcheck/1.0 "
    "(https://github.com/Nicolas11Leon/copeland-erdos-expansions; "
    "mailto:leonparranicolas@gmail.com)"
)
AUTHOR_STOPWORDS = frozenset(
    {"and", "und", "et", "van", "von", "de", "la", "del", "der", "den", "da", "di", "le"}
)
AUTHOR_SUFFIXES = frozenset({"jr", "sr", "ii", "iii", "iv", "inc", "corp", "ltd"})
DEFAULT_ALLOWLIST_PATH = Path(__file__).resolve().parent / "bibcheck_allowlist.json"
DEFAULT_ALLOWLIST_DIR = Path(__file__).resolve().parent / "bibcheck_allowlist.d"
_IGNORED_DIR_NAMES = frozenset(
    {
        "__pycache__",
        "_build",
        "auditorias",
        "build",
        "dist",
        "site",
        "temp",
        "tmp",
    }
)
TITLE_SEQ_MIN_SIMILARITY = 0.70
TITLE_OFFICIAL_COVERAGE_MIN = 0.80
TITLE_SHORT_MAX_CONTENT_WORDS = 6
SELF_TITLE_MIN_SIMILARITY = 0.80
YEAR_MAX_DRIFT = 1
ARXIV_HOST = "export.arxiv.org"
# arXiv's terms of use for its legacy APIs: at most one request every three seconds.
ARXIV_MIN_INTERVAL_SEC = 3.0

# Retries of --online. A failed request is retried after the waits, in seconds, of one
# of three schedules, chosen by the failure:
#
# * TRANSIENT_RETRY_DELAYS_SEC, for HTTP 500, 502 or 504, a timeout or a connection
#   error from Crossref or DataCite: the schedule of 4.2.0. These hosts answer about
#   160 requests per run, and long waits on each would stretch an outage over all.
# * THROTTLED_RETRY_DELAYS_SEC, for HTTP 429 or 503 from Crossref or DataCite, which
#   ask the client to slow down: doubling from 2 s, 62 s in all. The 5.25 s of the
#   schedule of 4.2.0 let HTTP 429 fail six DOIs of one run of CI.
# * ARXIV_RETRY_DELAYS_SEC, for any retryable failure from export.arxiv.org: doubling
#   from 10 s up to 60 s, 250 s in all. When its servers are at capacity, arXiv answers
#   HTTP 429 "Rate exceeded." whatever the client's own rate, with no Retry-After in
#   the responses reported, and its staff advise trying again later. A run of CI sends
#   arXiv a single request (one identifier in the corpus), and the four attempts of
#   4.2.0, all within 10 s, lost it to HTTP 429 twice and to a read timeout once (#480).
#
# A Retry-After header on HTTP 429 or 503 (RFC 9110, section 10.2.3) is honoured: the
# wait is the longer of the header and the schedule, and a request whose server asks
# for more than RETRY_AFTER_MAX_SEC fails at once. All the waits of a run share
# RETRY_BUDGET_SEC, which bounds the time that retries add to it: a wait that would
# overrun the budget is not taken, and the failure stands.
TRANSIENT_RETRY_DELAYS_SEC: tuple[float, ...] = (0.75, 1.5, 3.0)
THROTTLED_RETRY_DELAYS_SEC: tuple[float, ...] = (2.0, 4.0, 8.0, 16.0, 32.0)
ARXIV_RETRY_DELAYS_SEC: tuple[float, ...] = (10.0, 20.0, 40.0, 60.0, 60.0, 60.0)
RETRY_AFTER_MAX_SEC = 120.0
RETRY_BUDGET_SEC = 300.0
THROTTLED_STATUSES = frozenset({429, 503})
RETRYABLE_STATUSES = frozenset({429, 500, 502, 503, 504})
_RETRY_AFTER_SECONDS_RE = re.compile(r"[0-9]+")


@dataclass(frozen=True)
class IdentifierOccurrence:
    """A DOI or arXiv identifier extracted from a source file."""

    kind: str  # "doi" or "arxiv"
    value: str
    path: Path
    entry_key: str | None
    authors_text: str
    title_text: str
    context_text: str
    year_text: str | None = None
    volume_text: str | None = None
    first_page_text: str | None = None
    source_kind: str = ""


@dataclass(frozen=True)
class BibEntry:
    """A parsed BibTeX entry or LaTeX \\bibitem entry."""

    source_kind: str  # "bibtex" or "bibitem"
    key: str
    raw_text: str
    authors_text: str
    title_text: str
    year_text: str | None
    dois: tuple[str, ...]
    arxiv_ids: tuple[str, ...]
    has_url: bool
    entry_type: str = ""
    path: Path | None = None
    volume_text: str | None = None
    first_page_text: str | None = None


@dataclass(frozen=True)
class RemoteMetadata:
    """Author surnames, title, year, volume, and page from a remote registry."""

    source: str
    authors: tuple[str, ...]
    title: str
    year: int | None = None
    volume: str | None = None
    first_page: str | None = None
    issue: str | None = None
    years: tuple[int, ...] = ()


def _clean_doi(raw: str) -> str:
    """Trim sentence-ending punctuation from a matched DOI."""
    doi = raw.strip()
    while doi and doi[-1] in ".,;:!?)":
        if doi[-1] == ")" and doi.count("(") >= doi.count(")"):
            break
        doi = doi[:-1]
    return doi


def _replace_texorpdfstring(text: str) -> str:
    """Replace ``\\texorpdfstring{tex}{pdf}`` with its plain PDF fallback."""
    out: list[str] = []
    idx = 0
    marker = "\\texorpdfstring"
    n = len(text)
    while idx < n:
        pos = text.find(marker, idx)
        if pos == -1:
            out.append(text[idx:])
            break
        out.append(text[idx:pos])
        cur = pos + len(marker)
        while cur < n and text[cur].isspace():
            cur += 1
        if cur < n and text[cur] == "{":
            _, cur = _extract_braced_value(text, cur)
            while cur < n and text[cur].isspace():
                cur += 1
            if cur < n and text[cur] == "{":
                fallback, cur = _extract_braced_value(text, cur)
                out.append(f" {fallback} ")
                idx = cur
                continue
        out.append(marker)
        idx = pos + len(marker)
    return "".join(out)


_GREEK_LATEX_MAP: tuple[tuple[str, str], ...] = (
    (r"\\varphi\b", " phi "),
    (r"\\phi\b", " phi "),
    (r"\\alpha\b", " alpha "),
    (r"\\beta\b", " beta "),
    (r"\\gamma\b", " gamma "),
    (r"\\delta\b", " delta "),
    (r"\\varepsilon\b", " epsilon "),
    (r"\\epsilon\b", " epsilon "),
    (r"\\theta\b", " theta "),
    (r"\\lambda\b", " lambda "),
    (r"\\mu\b", " mu "),
    (r"\\pi\b", " pi "),
    (r"\\sigma\b", " sigma "),
    (r"\\tau\b", " tau "),
    (r"\\psi\b", " psi "),
    (r"\\omega\b", " omega "),
)


def strip_latex_accents(text: str) -> str:
    """Convert LaTeX diacritics and commands into plain ASCII-friendly text."""
    s = _replace_texorpdfstring(text)
    # Braced and unbraced LaTeX accent commands such as {\"u}, \H{o}, \'e, \"u
    s = re.sub(r"\{\\(?:['\"`^~.=Huvckrb])\{?([A-Za-z])\}?\}", r"\1", s)
    s = re.sub(r"\\(?:['\"`^~.=Huvckrb])\{([A-Za-z])\}", r"\1", s)
    s = re.sub(r"\\(?:['\"`^~.=])([A-Za-z])", r"\1", s)
    for pat, repl in _GREEK_LATEX_MAP:
        s = re.sub(pat, repl, s)
    s = re.sub(r"\\(?:emph|textit|textbf|texttt|url|doi|text)\{([^{}]*)\}", r" \1 ", s)
    s = s.replace("\\\\", " ").replace(r"\&", " ").replace(r"\_", " ")
    s = re.sub(r"\\[A-Za-z]+\*?(?:\[[^\]]*\])?", " ", s)
    s = s.replace("{", "").replace("}", "").replace("~", " ")
    # Separate Unicode superscripts from preceding digits so "10⁹" matches LaTeX "10^9"
    s = re.sub(r"(\d)([⁰¹²³⁴⁵⁶⁷⁸⁹]+)", r"\1 \2", s)
    # Fold Unicode combining marks (e.g., ö -> o, ó -> o)
    decomposed = unicodedata.normalize("NFKD", s)
    folded = "".join(ch for ch in decomposed if unicodedata.category(ch) != "Mn")
    return re.sub(r"\s+", " ", folded).strip()


def normalize_title(text: str) -> str:
    """Normalize a LaTeX or Unicode title to lowercase alphanumeric words."""
    clean = strip_latex_accents(text).lower()
    return re.sub(r"[^a-z0-9]+", " ", clean).strip()


def _tokenize_words(text: str) -> set[str]:
    """Return lowercase alphanumeric tokens from normalized text."""
    clean = strip_latex_accents(text).lower()
    return set(re.findall(r"[a-z0-9]{2,}", clean))


def _author_tokens(text: str) -> set[str]:
    """Return normalized author surname/name tokens, excluding conjunctions and particles."""
    return {w for w in _tokenize_words(text) if w not in AUTHOR_STOPWORDS}


def _title_keywords(text: str) -> set[str]:
    """Return significant content words (>=3 chars, excluding function stopwords)."""
    words = _tokenize_words(text)
    kw = {w for w in words if len(w) >= 3 and w not in STOPWORDS}
    if kw:
        return kw
    return {w for w in words if w not in STOPWORDS}


def _word_matches_set(word: str, target_words: set[str]) -> bool:
    """Return True if *word* matches *target_words* exactly or via simple singular/plural."""
    if word in target_words:
        return True
    candidates: list[str] = [f"{word}s", f"{word}es"]
    if word.endswith("s") and len(word) > 3:
        candidates.append(word[:-1])
    if word.endswith("es") and len(word) > 4:
        candidates.append(word[:-2])
    if word.endswith("ies") and len(word) > 4:
        candidates.append(f"{word[:-3]}y")
    if word.endswith("y") and len(word) > 3:
        candidates.append(f"{word[:-1]}ies")
    return any(c in target_words for c in candidates)


def _split_cited_authors(authors_text: str, *, is_bibtex: bool) -> tuple[list[set[str]], bool]:
    """Split cited author text into per-author surname/name token sets and an ``et al.`` flag."""
    cleaned = re.sub(r"\\(?:emph|textit)\s*\{?\s*$", "", authors_text).strip()
    plain = strip_latex_accents(cleaned)
    has_et_al = bool(re.search(r"\bet\s+al\.?\b", plain, re.I))
    plain = re.sub(r"\bet\s+al\.?\b", " ", plain, flags=re.I)

    if is_bibtex:
        raw_parts = re.split(r"\s+and\s+", plain, flags=re.I)
    else:
        raw_parts = re.split(r",\s+and\s+|\s+and\s+|,\s*", plain, flags=re.I)

    authors: list[set[str]] = []
    for part in raw_parts:
        seg = part.strip(" ,;.")
        if not seg:
            continue
        if is_bibtex and "," in seg:
            surname_part = seg.split(",", 1)[0]
            tokens = _author_tokens(surname_part) or _author_tokens(seg)
        else:
            tokens = _author_tokens(seg)
        tokens = {t for t in tokens if t not in AUTHOR_SUFFIXES}
        if tokens:
            authors.append(tokens)
    return authors, has_et_al


def _extract_first_page(page_text: str | None) -> str | None:
    """Extract the starting page token from a page or page-range string."""
    if not page_text:
        return None
    cleaned = strip_latex_accents(page_text).strip()
    if not cleaned:
        return None
    first = re.split(r"[-–—]+", cleaned, maxsplit=1)[0].strip(" .,;:")
    return first or None


def extract_dois(text: str) -> list[str]:
    """Extract cleaned DOIs in order of appearance."""
    return [_clean_doi(m.group(0)) for m in DOI_RE.finditer(text)]


def extract_arxiv_ids(text: str) -> list[str]:
    """Extract arXiv identifiers in order of appearance."""
    return [m.group(1) for m in ARXIV_RE.finditer(text)]


def validate_doi_format(doi: str) -> str | None:
    """Return an error reason if *doi* is malformed, else ``None``."""
    if not VALID_DOI_RE.match(doi):
        return f"malformed DOI '{doi}'"
    if re.search(r"10\.(?:0000|1234|9999)/", doi):
        return f"placeholder DOI '{doi}'"
    suffix = doi.split("/", 1)[1]
    if len(suffix) < 2 or suffix.lower() in {"todo", "tbd", "xxxx", "example", "none"}:
        return f"invalid DOI suffix in '{doi}'"
    return None


def validate_arxiv_format(arxiv_id: str) -> str | None:
    """Return an error reason if *arxiv_id* is malformed, else ``None``."""
    if VALID_ARXIV_NEW_RE.match(arxiv_id) or VALID_ARXIV_OLD_RE.match(arxiv_id):
        if re.match(r"^(?:0000\.0000|1234\.5678|9999\.9999)", arxiv_id):
            return f"placeholder arXiv ID '{arxiv_id}'"
        return None
    return f"malformed arXiv ID '{arxiv_id}'"


def _extract_braced_value(text: str, start_idx: int) -> tuple[str, int]:
    """Read a brace-delimited BibTeX value starting at ``{``."""
    depth = 0
    idx = start_idx
    n = len(text)
    while idx < n:
        ch = text[idx]
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth == 0:
                return text[start_idx + 1 : idx], idx + 1
        idx += 1
    return text[start_idx + 1 :], n


def _parse_bibtex_fields(body: str) -> dict[str, str]:
    """Parse ``field = {value}`` or ``field = "value"`` pairs from a BibTeX body."""
    fields: dict[str, str] = {}
    idx = 0
    n = len(body)
    while idx < n:
        m = re.match(r"\s*([A-Za-z][A-Za-z0-9_-]*)\s*=\s*", body[idx:])
        if not m:
            idx += 1
            continue
        name = m.group(1).lower()
        idx += m.end()
        if idx >= n:
            break
        if body[idx] == "{":
            val, idx = _extract_braced_value(body, idx)
        elif body[idx] == '"':
            end_q = body.find('"', idx + 1)
            if end_q == -1:
                val, idx = body[idx + 1 :], n
            else:
                val, idx = body[idx + 1 : end_q], end_q + 1
        else:
            m_bare = re.match(r"([^,\s}]+)", body[idx:])
            val = m_bare.group(1) if m_bare else ""
            idx += len(val)
        fields[name] = val.strip()
        while idx < n and body[idx] in " ,\r\n\t":
            idx += 1
    return fields


def parse_bibtex_entries(text: str) -> list[BibEntry]:
    """Parse all BibTeX entries from a ``.bib`` file."""
    entries: list[BibEntry] = []
    idx = 0
    n = len(text)
    while idx < n:
        m = BIBTEX_HEAD_RE.search(text, idx)
        if not m:
            break
        entry_type = m.group(1).lower()
        key = m.group(2).strip()
        if entry_type in {"comment", "preamble", "string"}:
            idx = m.end()
            continue
        brace_open = text.find("{", m.start())
        raw_inner, end_idx = _extract_braced_value(text, brace_open)
        raw_entry = text[m.start() : end_idx]
        comma_pos = raw_inner.find(",")
        body = raw_inner[comma_pos + 1 :] if comma_pos != -1 else ""
        fields = _parse_bibtex_fields(body)
        authors = fields.get("author") or fields.get("editor") or ""
        title = fields.get("title", "")
        year_raw = fields.get("year", "")
        year_m = YEAR_RE.search(year_raw)
        year = year_m.group(1) if year_m else None
        volume_raw = strip_latex_accents(fields.get("volume", "")).strip()
        volume = volume_raw or None
        first_page = _extract_first_page(fields.get("pages", ""))
        doi_field = fields.get("doi", "")
        dois = extract_dois(doi_field) if doi_field else extract_dois(raw_entry)
        arxiv_ids = extract_arxiv_ids(raw_entry)
        has_url = bool(fields.get("url"))
        entries.append(
            BibEntry(
                source_kind="bibtex",
                key=key,
                raw_text=raw_entry,
                authors_text=authors,
                title_text=title,
                year_text=year,
                dois=tuple(dois),
                arxiv_ids=tuple(arxiv_ids),
                has_url=has_url,
                entry_type=entry_type,
                volume_text=volume,
                first_page_text=first_page,
            )
        )
        idx = end_idx
    return entries


def _extract_bibitem_title(raw_entry: str) -> str:
    """Extract the emphasized or quoted title from a LaTeX ``\\bibitem``."""
    for pat in (
        r"\\(?:emph|textit)\{([^{}]*(?:\{[^{}]*\}[^{}]*)*)\}",
        r"``([^']+)''",
        r'"([^"]+)"',
    ):
        m = re.search(pat, raw_entry)
        if m:
            return m.group(1).strip()
    return ""


def _extract_bibitem_volume_and_page(
    raw_entry: str, title: str
) -> tuple[str | None, str | None]:
    """Extract volume and starting page from the bibliographic tail of a ``\\bibitem``."""
    tail = raw_entry
    if title:
        pos = raw_entry.find(title)
        if pos != -1:
            tail = raw_entry[pos + len(title) :]
    cleaned = re.sub(r"\\(?:doi|url)\{[^}]*\}", " ", tail)
    cleaned = re.sub(r"https?://\S+", " ", cleaned)
    cleaned = ARXIV_RE.sub(" ", cleaned)
    cleaned = re.sub(r"\bzbMATH\s*\S+", " ", cleaned, flags=re.I)

    volume: str | None = None
    m_bf = re.search(
        r"(?:\\textbf\{([^}]+)\}|\{\\bf\s+([^}]+)\})\s*(?:\(\d+\)\s*)?(?:\(\s*(?:1[6-9]\d{2}|20\d{2})\s*\)|,)",
        cleaned,
    )
    if m_bf:
        cand = (m_bf.group(1) or m_bf.group(2) or "").strip()
        if re.search(r"\d", cand):
            volume = cand
    if volume is None:
        m_vol = re.search(r"\bvol\.~?\s*([A-Za-z0-9-]+)", cleaned, flags=re.I)
        if m_vol and re.search(r"\d", m_vol.group(1)):
            volume = m_vol.group(1).strip()
    if volume is None:
        m_plain = re.search(
            r"(?:^|[\s,])([A-Za-z0-9-]+)\s*(?:\(\d+\)\s*)?\(\s*(?:1[6-9]\d{2}|20\d{2})\s*\)",
            cleaned,
        )
        if m_plain and re.search(r"\d", m_plain.group(1)):
            volume = m_plain.group(1).strip()

    m_yr = re.search(r"\(\s*(?:1[6-9]\d{2}|20\d{2})\s*\)", cleaned)
    page_scope = cleaned[m_yr.end() :] if m_yr else cleaned
    range_pat = r"\b(\d+)\s*(?:--|-|–)\s*\d+\b" if m_yr else r"\b(\d+)\s*(?:--|–)\s*\d+\b"
    first_page: str | None = None
    m_range = re.search(range_pat, page_scope)
    if m_range:
        first_page = m_range.group(1)
    elif m_yr:
        m_single = re.search(
            r"^\s*,\s*(?:no\.~?\s*\d+\s*,\s*)?(?:pp?\.\s*)?(\d+)\s*[.,;]",
            page_scope,
            flags=re.I,
        )
        if m_single:
            first_page = m_single.group(1)
    return volume, first_page


def parse_tex_bibitems(text: str) -> list[BibEntry]:
    """Parse ``\\bibitem`` entries inside ``thebibliography`` blocks."""
    entries: list[BibEntry] = []
    block_re = re.compile(
        r"\\begin\{thebibliography\}(?:\{[^}]*\})?(.*?)\\end\{thebibliography\}",
        re.DOTALL,
    )
    for block_match in block_re.finditer(text):
        block = block_match.group(1)
        matches = list(BIBITEM_RE.finditer(block))
        for i, m in enumerate(matches):
            key = m.group(1).strip()
            start = m.end()
            end = matches[i + 1].start() if i + 1 < len(matches) else len(block)
            raw = block[start:end].strip()
            title = _extract_bibitem_title(raw)
            if title:
                title_idx = raw.find(title)
                authors = raw[:title_idx]
            else:
                authors = raw.split(",", 1)[0] if "," in raw else raw
            year_m = YEAR_RE.search(raw)
            year = year_m.group(1) if year_m else None
            volume, first_page = _extract_bibitem_volume_and_page(raw, title)
            dois = tuple(extract_dois(raw))
            arxiv_ids = tuple(extract_arxiv_ids(raw))
            has_url = "\\url{" in raw or "http://" in raw or "https://" in raw
            entries.append(
                BibEntry(
                    source_kind="bibitem",
                    key=key,
                    raw_text=raw,
                    authors_text=authors,
                    title_text=title,
                    year_text=year,
                    dois=dois,
                    arxiv_ids=arxiv_ids,
                    has_url=has_url,
                    entry_type="bibitem",
                    volume_text=volume,
                    first_page_text=first_page,
                )
            )
    return entries


def _has_ignored_dir(rel_path: Path) -> bool:
    """Return True if any directory component of *rel_path* is hidden, temp, build, site, or audit output."""
    for part in rel_path.parent.parts:
        if part in ("", ".", ".."):
            continue
        if (
            part.startswith(".")
            or part in _IGNORED_DIR_NAMES
            or part.endswith((".tmp", ".egg-info"))
        ):
            return True
    return False


def discover_files(
    paths: list[str] | None, *, base_dir: Path | None = None
) -> list[Path]:
    """Discover ``.tex`` and ``.bib`` files recursively in ``paper*/`` (including ``papers/*/``) or explicit CLI paths."""
    root = base_dir if base_dir is not None else Path(".")
    found: list[Path] = []
    if not paths:
        for paper_dir in sorted(root.glob("paper*")):
            if not paper_dir.is_dir() or paper_dir.name in _IGNORED_DIR_NAMES:
                continue
            for ext in ("*.tex", "*.bib"):
                for candidate in sorted(paper_dir.rglob(ext)):
                    if candidate.is_file() and not _has_ignored_dir(
                        candidate.relative_to(paper_dir)
                    ):
                        found.append(candidate)
    else:
        for raw in paths:
            p = Path(raw)
            if p.is_dir():
                for ext in ("*.tex", "*.bib"):
                    for candidate in sorted(p.rglob(ext)):
                        if candidate.is_file() and not _has_ignored_dir(
                            candidate.relative_to(p)
                        ):
                            found.append(candidate)
            elif p.is_file():
                found.append(p)
            else:
                raise FileNotFoundError(f"Path not found: {raw}")
    # Preserve order while deduplicating resolved paths
    unique: list[Path] = []
    seen: set[Path] = set()
    for p in found:
        rp = p.resolve()
        if rp not in seen:
            seen.add(rp)
            unique.append(p)
    return unique


def _analyze_file_with_entries(
    path: Path,
) -> tuple[list[str], list[IdentifierOccurrence], list[BibEntry]]:
    """Run offline checks on one ``.tex`` or ``.bib`` file and return parsed entries."""
    text = path.read_text(encoding="utf-8")
    errors: list[str] = []
    occurrences: list[IdentifierOccurrence] = []

    is_bib = path.suffix.lower() == ".bib"
    parsed_entries = parse_bibtex_entries(text) if is_bib else parse_tex_bibitems(text)
    entries = [
        BibEntry(
            source_kind=e.source_kind,
            key=e.key,
            raw_text=e.raw_text,
            authors_text=e.authors_text,
            title_text=e.title_text,
            year_text=e.year_text,
            dois=e.dois,
            arxiv_ids=e.arxiv_ids,
            has_url=e.has_url,
            entry_type=e.entry_type,
            path=path,
            volume_text=e.volume_text,
            first_page_text=e.first_page_text,
        )
        for e in parsed_entries
    ]

    if is_bib and not entries and text.strip():
        errors.append(f"{path}: BibTeX file contains no parseable entries")

    seen_keys: dict[str, int] = {}
    seen_entry_dois: dict[str, tuple[int, str]] = {}
    seen_entry_arxiv: dict[str, tuple[int, str]] = {}

    for entry_idx, entry in enumerate(entries):
        if entry.key in seen_keys:
            errors.append(f"{path}: duplicate citation key '{entry.key}'")
        seen_keys[entry.key] = seen_keys.get(entry.key, 0) + 1

        # Required title and year checks
        if not strip_latex_accents(entry.title_text):
            errors.append(f"{path} [{entry.key}]: missing title")

        is_living_url_only = (
            entry.source_kind == "bibitem"
            and entry.has_url
            and not entry.dois
            and not entry.arxiv_ids
            and "preprint" not in entry.raw_text.lower()
        )
        if entry.year_text is None and not is_living_url_only:
            errors.append(f"{path} [{entry.key}]: missing publication year")

        for label, pat in CORRUPT_PATTERNS:
            if pat.search(entry.raw_text):
                errors.append(f"{path} [{entry.key}]: {label} detected")

        for doi_cmd in DOI_CMD_RE.findall(entry.raw_text):
            cleaned = _clean_doi(doi_cmd)
            err = validate_doi_format(cleaned)
            if err:
                errors.append(f"{path} [{entry.key}]: {err} in \\doi{{}}")

        for doi in entry.dois:
            err = validate_doi_format(doi)
            if err:
                errors.append(f"{path} [{entry.key}]: {err}")
            norm_doi = doi.lower()
            prev = seen_entry_dois.get(norm_doi)
            if prev is not None and prev[0] != entry_idx:
                errors.append(
                    f"{path}: duplicate DOI '{doi}' in entries '{prev[1]}' and '{entry.key}'"
                )
            seen_entry_dois[norm_doi] = (entry_idx, entry.key)
            occurrences.append(
                IdentifierOccurrence(
                    kind="doi",
                    value=doi,
                    path=path,
                    entry_key=entry.key,
                    authors_text=entry.authors_text,
                    title_text=entry.title_text,
                    context_text=entry.raw_text,
                    year_text=entry.year_text,
                    volume_text=entry.volume_text,
                    first_page_text=entry.first_page_text,
                    source_kind=entry.source_kind,
                )
            )

        for arxiv_id in entry.arxiv_ids:
            err = validate_arxiv_format(arxiv_id)
            if err:
                errors.append(f"{path} [{entry.key}]: {err}")
            norm_arxiv = arxiv_id.lower()
            prev = seen_entry_arxiv.get(norm_arxiv)
            if prev is not None and prev[0] != entry_idx:
                errors.append(
                    f"{path}: duplicate arXiv ID '{arxiv_id}' in entries '{prev[1]}' and '{entry.key}'"
                )
            seen_entry_arxiv[norm_arxiv] = (entry_idx, entry.key)
            occurrences.append(
                IdentifierOccurrence(
                    kind="arxiv",
                    value=arxiv_id,
                    path=path,
                    entry_key=entry.key,
                    authors_text=entry.authors_text,
                    title_text=entry.title_text,
                    context_text=entry.raw_text,
                    year_text=entry.year_text,
                    volume_text=entry.volume_text,
                    first_page_text=entry.first_page_text,
                    source_kind=entry.source_kind,
                )
            )

    # Catch malformed arXiv:... or \doi{...} anywhere in the document
    for cand in ARXIV_CANDIDATE_RE.findall(text):
        cand_clean = cand.rstrip(".,;:!?)")
        err = validate_arxiv_format(cand_clean)
        if err:
            errors.append(f"{path}: {err}")

    for doi_cmd in DOI_CMD_RE.findall(text):
        cleaned = _clean_doi(doi_cmd)
        err = validate_doi_format(cleaned)
        if err:
            errors.append(f"{path}: {err} in \\doi{{}}")

    # Also capture DOIs / arXiv IDs appearing in body text outside bibliography entries
    entry_raw_spans = "\n".join(e.raw_text for e in entries)
    for m in DOI_RE.finditer(text):
        doi = _clean_doi(m.group(0))
        err = validate_doi_format(doi)
        if err:
            errors.append(f"{path}: {err}")
        if not any(occ.kind == "doi" and occ.value == doi for occ in occurrences):
            lo = max(0, m.start() - 300)
            hi = min(len(text), m.end() + 300)
            occurrences.append(
                IdentifierOccurrence(
                    kind="doi",
                    value=doi,
                    path=path,
                    entry_key=None,
                    authors_text="",
                    title_text="",
                    context_text=text[lo:hi],
                )
            )

    for m in ARXIV_RE.finditer(text):
        arxiv_id = m.group(1)
        if arxiv_id not in entry_raw_spans and not any(
            occ.kind == "arxiv" and occ.value == arxiv_id for occ in occurrences
        ):
            lo = max(0, m.start() - 300)
            hi = min(len(text), m.end() + 300)
            occurrences.append(
                IdentifierOccurrence(
                    kind="arxiv",
                    value=arxiv_id,
                    path=path,
                    entry_key=None,
                    authors_text="",
                    title_text="",
                    context_text=text[lo:hi],
                )
            )

    return errors, occurrences, entries


def analyze_file(path: Path) -> tuple[list[str], list[IdentifierOccurrence]]:
    """Run offline checks on one ``.tex`` or ``.bib`` file and collect identifiers."""
    errors, occurrences, _ = _analyze_file_with_entries(path)
    return errors, occurrences


@dataclass
class RetryState:
    """Retry budget and arXiv request clock, shared by the requests of one run."""

    budget_sec: float = RETRY_BUDGET_SEC
    last_arxiv_request: float | None = None


_RETRY_STATE = RetryState()


def parse_retry_after(value: str | None, *, now: datetime | None = None) -> float | None:
    """Return the wait in seconds that an HTTP ``Retry-After`` value asks for.

    The value is a whole number of seconds or an HTTP-date (RFC 9110, section 10.2.3); a
    date in the past asks for no wait. Returns ``None`` for a missing or malformed value.
    *now* (aware, UTC) stands in for the current time in tests.
    """
    if value is None:
        return None
    text = value.strip()
    if _RETRY_AFTER_SECONDS_RE.fullmatch(text):
        return float(int(text))
    try:
        when = email.utils.parsedate_to_datetime(text)
    except (TypeError, ValueError, IndexError, OverflowError):
        return None
    if when.tzinfo is None:
        when = when.replace(tzinfo=timezone.utc)
    reference = now if now is not None else datetime.now(timezone.utc)
    return max(0.0, (when - reference).total_seconds())


def _retry_delays(host: str, status: int | None) -> tuple[float, ...]:
    """Return the schedule of waits for a failure from *host* (*status* ``None``: network error)."""
    if host == ARXIV_HOST:
        return ARXIV_RETRY_DELAYS_SEC
    if status in THROTTLED_STATUSES:
        return THROTTLED_RETRY_DELAYS_SEC
    return TRANSIENT_RETRY_DELAYS_SEC


def _log_retry(message: str) -> None:
    """Report a retry on stderr as it happens, so that the logs of CI show each wait."""
    print(message, file=sys.stderr, flush=True)


def _http_get(
    url: str,
    timeout: float,
    *,
    opener: Callable[..., Any] | None = None,
    sleep: Callable[[float], None] | None = None,
    clock: Callable[[], float] | None = None,
    state: RetryState | None = None,
    log: Callable[[str], None] | None = None,
) -> tuple[int, bytes]:
    """Perform an HTTP GET with a polite User-Agent, arXiv's spacing, and bounded retries.

    Returns ``(status, body)``: the body on success, ``(404, b"")`` at once on HTTP 404,
    and ``(status, b"")`` on an HTTP error that is not retryable or that outlasts its
    retries. Raises ``RuntimeError`` when a network error outlasts its retries. The
    retries follow the schedules, the Retry-After rule and the budget described with
    ``RETRY_BUDGET_SEC``. *opener*, *sleep*, *clock*, *state* and *log* default to
    ``urllib.request.urlopen``, ``time.sleep``, ``time.monotonic``, the state shared by
    the run and stderr; tests pass fakes.
    """
    urlopen = opener if opener is not None else urllib.request.urlopen
    pause = sleep if sleep is not None else time.sleep
    monotonic = clock if clock is not None else time.monotonic
    retry_state = state if state is not None else _RETRY_STATE
    report = log if log is not None else _log_retry
    host = urllib.parse.urlsplit(url).netloc.lower()
    is_arxiv = host == ARXIV_HOST
    retry = 0
    while True:
        if is_arxiv and retry_state.last_arxiv_request is not None:
            elapsed = monotonic() - retry_state.last_arxiv_request
            if elapsed < ARXIV_MIN_INTERVAL_SEC:
                pause(ARXIV_MIN_INTERVAL_SEC - elapsed)
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        status = 0
        network_error: Exception | None = None
        retry_after: float | None = None
        try:
            with urlopen(req, timeout=timeout) as resp:
                return resp.status, resp.read()
        except urllib.error.HTTPError as exc:
            if exc.code not in RETRYABLE_STATUSES:
                return exc.code, b""
            status = exc.code
            if status in THROTTLED_STATUSES and exc.headers is not None:
                retry_after = parse_retry_after(exc.headers.get("Retry-After"))
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            network_error = exc
        finally:
            if is_arxiv:
                retry_state.last_arxiv_request = monotonic()

        if network_error is None:
            failure = f"HTTP {status}"
            delays = _retry_delays(host, status)
        else:
            failure = f"{type(network_error).__name__}: {network_error}"
            delays = _retry_delays(host, None)
        give_up = ""
        delay = 0.0
        if retry >= len(delays):
            give_up = f"after {retry} retries"
        else:
            delay = delays[retry]
            if retry_after is not None:
                if retry_after > RETRY_AFTER_MAX_SEC:
                    give_up = (
                        f"at once: Retry-After asks for {retry_after:g} s, "
                        f"more than {RETRY_AFTER_MAX_SEC:g} s"
                    )
                delay = max(delay, retry_after)
            if not give_up and delay > retry_state.budget_sec:
                give_up = (
                    f"with {retry_state.budget_sec:g} s left of the retry budget "
                    f"of {RETRY_BUDGET_SEC:g} s, short of {delay:g} s"
                )
        if give_up:
            report(f"bibcheck: {host}: {failure}; giving up {give_up}")
            if network_error is not None:
                raise RuntimeError(f"Network error fetching {url}: {network_error}") from network_error
            return status, b""
        report(f"bibcheck: {host}: {failure}; retry {retry + 1} of {len(delays)} in {delay:g} s")
        retry_state.budget_sec -= delay
        pause(delay)
        retry += 1


def _extract_date_parts_year(val: object) -> int | None:
    """Extract an integer year from a Crossref date dict (``date-parts``)."""
    if not isinstance(val, dict):
        return None
    parts = val.get("date-parts")
    if isinstance(parts, list) and parts and isinstance(parts[0], list) and parts[0]:
        yr = parts[0][0]
        if isinstance(yr, int) and not isinstance(yr, bool):
            return yr
    return None


def _extract_crossref_years(msg: dict[str, object]) -> tuple[int, ...]:
    """Collect all distinct publication years across Crossref date fields."""
    years: list[int] = []
    seen: set[int] = set()

    def _add(val: object) -> None:
        yr = _extract_date_parts_year(val)
        if yr is not None and yr not in seen:
            seen.add(yr)
            years.append(yr)

    for field in ("issued", "published-print", "published-online", "published"):
        _add(msg.get(field))

    journal_issue = msg.get("journal-issue")
    if isinstance(journal_issue, dict):
        _add(journal_issue)
        for subfield in ("published-print", "published-online", "published", "issued"):
            _add(journal_issue.get(subfield))

    return tuple(years)


def _extract_crossref_year(msg: dict[str, object]) -> int | None:
    """Extract the primary publication year from a Crossref work payload."""
    years = _extract_crossref_years(msg)
    return years[0] if years else None


def _parse_crossref_work(
    msg: dict[str, object], *, source: str = "Crossref"
) -> RemoteMetadata:
    """Convert a Crossref ``message`` work dict into ``RemoteMetadata``."""
    authors: list[str] = []
    raw_authors = msg.get("author") or []
    if isinstance(raw_authors, list):
        for author in raw_authors:
            if isinstance(author, dict):
                family = str(author.get("family") or author.get("name") or "")
                if family:
                    authors.append(family)
    raw_titles = msg.get("title") or []
    title = str(raw_titles[0]) if isinstance(raw_titles, list) and raw_titles else ""
    raw_subtitles = msg.get("subtitle") or []
    if isinstance(raw_subtitles, list) and raw_subtitles and raw_subtitles[0]:
        sub = str(raw_subtitles[0])
        title = f"{title}: {sub}" if title else sub
    years = _extract_crossref_years(msg)
    year = years[0] if years else None
    raw_vol = msg.get("volume")
    volume = str(raw_vol).strip() if raw_vol not in (None, "") else None
    raw_issue = msg.get("issue")
    issue = str(raw_issue).strip() if raw_issue not in (None, "") else None
    raw_page = msg.get("page")
    first_page = _extract_first_page(str(raw_page)) if raw_page not in (None, "") else None
    return RemoteMetadata(
        source=source,
        authors=tuple(authors),
        title=title,
        year=year,
        volume=volume,
        first_page=first_page,
        issue=issue,
        years=years,
    )


def fetch_doi_metadata(doi: str, timeout: float) -> RemoteMetadata:
    """Query Crossref (and DataCite on 404) for official DOI metadata."""
    encoded = urllib.parse.quote(doi, safe="/")
    cr_url = f"https://api.crossref.org/works/{encoded}"
    status, body = _http_get(cr_url, timeout=timeout)
    if status == 200:
        msg = json.loads(body.decode("utf-8"))["message"]
        return _parse_crossref_work(msg, source="Crossref")

    if status == 404:
        dc_url = f"https://api.datacite.org/dois/{encoded}"
        dc_status, dc_body = _http_get(dc_url, timeout=timeout)
        if dc_status == 200:
            attrs = json.loads(dc_body.decode("utf-8"))["data"]["attributes"]
            authors: list[str] = []
            for creator in attrs.get("creators", []):
                name = creator.get("familyName") or creator.get("name") or ""
                if name:
                    authors.append(name)
            titles = attrs.get("titles") or []
            title = titles[0].get("title", "") if titles else ""
            pub_year = attrs.get("publicationYear")
            year = (
                int(pub_year)
                if isinstance(pub_year, (int, str)) and str(pub_year).isdigit()
                else None
            )
            return RemoteMetadata(
                source="DataCite", authors=tuple(authors), title=title, year=year
            )
        if dc_status == 404:
            raise RuntimeError(f"DOI '{doi}' not found on Crossref or DataCite (HTTP 404)")
        raise RuntimeError(
            f"DataCite returned HTTP {dc_status} for DOI '{doi}' (Crossref: HTTP 404)"
        )

    raise RuntimeError(f"Crossref returned HTTP {status} for DOI '{doi}'")


def fetch_arxiv_metadata(arxiv_id: str, timeout: float) -> RemoteMetadata:
    """Query the arXiv Atom API for official entry metadata."""
    clean_id = re.sub(r"v\d+$", "", arxiv_id)
    url = f"https://export.arxiv.org/api/query?id_list={urllib.parse.quote(clean_id)}"
    status, body = _http_get(url, timeout=timeout)
    if status != 200:
        raise RuntimeError(f"arXiv API returned HTTP {status} for '{arxiv_id}'")
    root = ET.fromstring(body.decode("utf-8"))
    ns = {"atom": "http://www.w3.org/2005/Atom"}
    entries = root.findall("atom:entry", ns)
    if not entries:
        raise RuntimeError(f"arXiv ID '{arxiv_id}' returned no entry")
    entry = entries[0]
    title_el = entry.find("atom:title", ns)
    title = (title_el.text or "").strip() if title_el is not None else ""
    if not title or title.lower() == "error":
        raise RuntimeError(f"arXiv ID '{arxiv_id}' does not exist (Error entry)")
    id_el = entry.find("atom:id", ns)
    entry_id = (id_el.text or "") if id_el is not None else ""
    if clean_id not in entry_id:
        raise RuntimeError(f"arXiv ID '{arxiv_id}' mismatch in returned id '{entry_id}'")
    authors: list[str] = []
    for author_el in entry.findall("atom:author", ns):
        name_el = author_el.find("atom:name", ns)
        if name_el is not None and name_el.text:
            parts = name_el.text.strip().split()
            if parts:
                authors.append(parts[-1])
    pub_el = entry.find("atom:published", ns)
    year: int | None = None
    if pub_el is not None and pub_el.text:
        ym = re.match(r"(\d{4})", pub_el.text.strip())
        if ym:
            year = int(ym.group(1))
    return RemoteMetadata(source="arXiv", authors=tuple(authors), title=title, year=year)


def fetch_bibliographic_metadata(
    entry: BibEntry, timeout: float
) -> RemoteMetadata | None:
    """Query Crossref bibliographic search for an external entry lacking DOI/arXiv."""
    clean_authors = re.sub(r"[,;\s]+$", "", strip_latex_accents(entry.authors_text))
    clean_title = strip_latex_accents(entry.title_text)
    parts = [p for p in (clean_authors, clean_title, entry.year_text or "") if p]
    query = " ".join(parts).strip() or strip_latex_accents(entry.raw_text)
    url = (
        "https://api.crossref.org/works?query.bibliographic="
        + urllib.parse.quote(query)
        + "&rows=1"
    )
    status, body = _http_get(url, timeout=timeout)
    if status != 200:
        raise RuntimeError(f"Crossref bibliographic search returned HTTP {status}")
    items = json.loads(body.decode("utf-8")).get("message", {}).get("items", [])
    if not items:
        return None
    return _parse_crossref_work(items[0], source="Crossref-search")


def _check_authors_match(
    occ: IdentifierOccurrence, remote: RemoteMetadata
) -> tuple[bool, str, list[str]]:
    """Verify strict author surname containment and author count against *remote*."""
    remote_author_groups = [
        {t for t in _author_tokens(ra) if t not in AUTHOR_SUFFIXES}
        for ra in remote.authors
    ]
    remote_author_groups = [g for g in remote_author_groups if g]
    if not remote_author_groups:
        return True, "", ["unavailable-in-remote"]

    is_bibtex = occ.source_kind == "bibtex" or occ.path.suffix.lower() == ".bib"
    cited_author_groups, has_et_al = _split_cited_authors(
        occ.authors_text, is_bibtex=is_bibtex
    )
    if not cited_author_groups:
        return (
            False,
            f"author mismatch: cited {occ.authors_text!r} vs "
            f"{remote.source} {list(remote.authors)!r}",
            [],
        )

    if not has_et_al and len(cited_author_groups) != len(remote_author_groups):
        return (
            False,
            f"author count mismatch: cited {len(cited_author_groups)} author(s) "
            f"({occ.authors_text!r}) vs {remote.source} {len(remote_author_groups)} "
            f"author(s) ({list(remote.authors)!r})",
            [],
        )

    used_remote_indices: set[int] = set()
    matched_tokens: list[str] = []
    for cited_group in cited_author_groups:
        matched_idx: int | None = None
        overlap: list[str] = []
        for idx, remote_group in enumerate(remote_author_groups):
            if idx in used_remote_indices:
                continue
            common = sorted(cited_group & remote_group)
            if common:
                matched_idx = idx
                overlap = common
                break
        if matched_idx is None:
            return (
                False,
                f"author mismatch: cited author {sorted(cited_group)!r} in "
                f"{occ.authors_text!r} not found in {remote.source} {list(remote.authors)!r}",
                [],
            )
        used_remote_indices.add(matched_idx)
        matched_tokens.extend(overlap)

    return True, "", sorted(set(matched_tokens))


def _eval_title_against_target(
    cited_title: str,
    cited_kw: set[str],
    target_title: str,
    target_kw: set[str],
    remote_source: str,
) -> tuple[bool, str, list[str], float]:
    """Evaluate strict content-word containment, coverage, and SequenceMatcher."""
    overlap = sorted(w for w in cited_kw if _word_matches_set(w, target_kw))
    if not overlap:
        return (
            False,
            f"title mismatch (0 overlapping keywords): cited {cited_title!r} "
            f"vs {remote_source} {target_title!r}",
            [],
            0.0,
        )

    missing_cited = sorted(w for w in cited_kw if not _word_matches_set(w, target_kw))
    if missing_cited:
        return (
            False,
            f"title word mismatch (missing from {remote_source}: {missing_cited}): "
            f"cited {cited_title!r} vs {remote_source} {target_title!r}",
            overlap,
            0.0,
        )

    matched_target = [w for w in target_kw if _word_matches_set(w, cited_kw)]
    coverage = len(matched_target) / len(target_kw) if target_kw else 0.0
    if coverage < TITLE_OFFICIAL_COVERAGE_MIN:
        return (
            False,
            f"title coverage too low ({len(matched_target)}/{len(target_kw)} = "
            f"{coverage:.2f} < {TITLE_OFFICIAL_COVERAGE_MIN:.2f}): "
            f"cited {cited_title!r} vs {remote_source} {target_title!r}",
            overlap,
            0.0,
        )

    seq_ratio = difflib.SequenceMatcher(
        None, normalize_title(cited_title), normalize_title(target_title)
    ).ratio()
    if seq_ratio < TITLE_SEQ_MIN_SIMILARITY:
        return (
            False,
            f"title similarity too low (seq={seq_ratio:.2f} < "
            f"{TITLE_SEQ_MIN_SIMILARITY:.2f}): cited {cited_title!r} "
            f"vs {remote_source} {target_title!r}",
            overlap,
            seq_ratio,
        )
    return True, "", overlap, seq_ratio


def _check_title_match(
    cited_title: str, remote_title: str, remote_source: str
) -> tuple[bool, str, list[str], float]:
    """Verify strict title match, cleanly allowing omitted ``: subtitle`` on books."""
    cited_kw = _title_keywords(cited_title)
    remote_kw = _title_keywords(remote_title)
    if not cited_kw or not remote_kw:
        return (
            False,
            f"title mismatch (empty keywords): cited {cited_title!r} vs {remote_source} {remote_title!r}",
            [],
            0.0,
        )

    ok, err, overlap, seq_ratio = _eval_title_against_target(
        cited_title, cited_kw, remote_title, remote_kw, remote_source
    )
    if ok:
        return True, "", overlap, seq_ratio

    # Allow short title without subtitle when remote title has ":" and cited title omits ":"
    if ":" in remote_title and ":" not in cited_title:
        main_part = remote_title.split(":", 1)[0].strip()
        main_kw = _title_keywords(main_part)
        if main_kw and (len(main_kw) >= 2 or cited_kw == main_kw):
            ok_sub, _, overlap_sub, seq_sub = _eval_title_against_target(
                cited_title, cited_kw, main_part, main_kw, remote_source
            )
            if ok_sub:
                return True, "", overlap_sub, seq_sub

    return False, err, overlap, seq_ratio


def metadata_matches(occ: IdentifierOccurrence, remote: RemoteMetadata) -> tuple[bool, str]:
    """Verify strict author, title, year, volume, and starting-page match."""
    remote_author_tokens = _author_tokens(" ".join(remote.authors))
    remote_title_tokens = _title_keywords(remote.title)

    if occ.entry_key is not None:
        author_ok, author_err, author_info = _check_authors_match(occ, remote)
        if not author_ok:
            return False, author_err

        title_ok, title_err, title_overlap, seq_ratio = _check_title_match(
            occ.title_text, remote.title, remote.source
        )
        if not title_ok:
            return False, title_err

        candidate_years: tuple[int, ...] = remote.years
        if not candidate_years and remote.year is not None:
            candidate_years = (remote.year,)
        elif remote.year is not None and remote.year not in candidate_years:
            candidate_years = (remote.year, *candidate_years)

        if occ.year_text is not None and candidate_years:
            cited_year = int(occ.year_text)
            if all(abs(cited_year - ry) > YEAR_MAX_DRIFT for ry in candidate_years):
                years_desc = "/".join(str(ry) for ry in candidate_years)
                return (
                    False,
                    f"year mismatch: cited {cited_year} vs {remote.source} {years_desc}",
                )

        if occ.volume_text is not None and remote.volume is not None:
            v_cited = occ.volume_text.strip().lower()
            v_remote = remote.volume.strip().lower()
            allowed_vols = {v_remote}
            if (
                candidate_years
                and any(v_remote == str(ry) for ry in candidate_years)
                and remote.issue
            ):
                allowed_vols.add(remote.issue.strip().lower())
            if v_cited not in allowed_vols:
                return (
                    False,
                    f"volume mismatch: cited {occ.volume_text!r} vs "
                    f"{remote.source} {remote.volume!r}",
                )

        if occ.first_page_text is not None and remote.first_page is not None:
            p_cited = occ.first_page_text.strip().lower()
            p_remote = remote.first_page.strip().lower()
            if p_cited != p_remote:
                return (
                    False,
                    f"first page mismatch: cited {occ.first_page_text!r} vs "
                    f"{remote.source} {remote.first_page!r}",
                )

        return (
            True,
            f"authors={author_info}, title_keywords={title_overlap}, seq={seq_ratio:.2f}",
        )

    # Inline reference outside bibliography block: check surrounding context tokens
    ctx_tokens = _tokenize_words(occ.context_text)
    if (ctx_tokens & remote_author_tokens) or (ctx_tokens & remote_title_tokens):
        return True, "inline context matched"
    return (
        False,
        f"inline context around {occ.value} did not match {remote.source} "
        f"({list(remote.authors)!r} / {remote.title!r})",
    )


def is_self_citation(entry: BibEntry) -> bool:
    """Return True if *entry* is an author self-citation (``LP26*`` or León/Leon)."""
    if entry.key.startswith("LP26"):
        return True
    norm_authors = strip_latex_accents(entry.authors_text).lower()
    author_tokens = set(re.findall(r"[a-z]+", norm_authors))
    return "leon" in author_tokens


def _extract_latex_title(text: str) -> str | None:
    """Extract the argument of ``\\title{...}`` (or ``\\title[short]{...}``)."""
    m = re.search(r"\\title\b", text)
    if not m:
        return None
    idx = m.end()
    n = len(text)
    while idx < n and text[idx].isspace():
        idx += 1
    if idx < n and text[idx] == "[":
        close_sq = text.find("]", idx + 1)
        if close_sq == -1:
            return None
        idx = close_sq + 1
        while idx < n and text[idx].isspace():
            idx += 1
    if idx < n and text[idx] == "{":
        val, _ = _extract_braced_value(text, idx)
        return val.strip()
    return None


def _extract_citation_cff_title(repo_root: Path) -> str | None:
    """Read the top-level ``title:`` field from ``CITATION.cff`` if present."""
    cff = repo_root / "CITATION.cff"
    if not cff.is_file():
        return None
    for line in cff.read_text(encoding="utf-8").splitlines():
        m = re.match(r'^title:\s*["\']?(.+?)["\']?\s*$', line)
        if m:
            return m.group(1).strip()
    return None


def discover_manuscript_titles(repo_root: Path) -> dict[Path, str]:
    """Read real ``\\title{...}`` strings from ``paper/expansions-copeland-erdos.tex`` and ``paper*`` (including ``papers/*/*.tex``)."""
    titles: dict[Path, str] = {}
    candidates: list[Path] = []
    seen: set[Path] = set()
    main_p1 = repo_root / "paper" / "expansions-copeland-erdos.tex"
    if main_p1.is_file():
        candidates.append(main_p1)
        seen.add(main_p1.resolve())
    for paper_dir in sorted(repo_root.glob("paper*")):
        if not paper_dir.is_dir() or paper_dir.name in _IGNORED_DIR_NAMES:
            continue
        for tex in sorted(paper_dir.rglob("*.tex")):
            if not tex.is_file() or _has_ignored_dir(tex.relative_to(paper_dir)):
                continue
            r_tex = tex.resolve()
            if r_tex not in seen:
                seen.add(r_tex)
                candidates.append(tex)
    for tex in candidates:
        raw_title = _extract_latex_title(tex.read_text(encoding="utf-8"))
        if raw_title:
            titles[tex] = raw_title
    return titles


def check_self_citations(
    repo_root: Path,
    entries: Sequence[BibEntry | tuple[Path, BibEntry]],
) -> list[str]:
    """Verify that every self-citation matches a real manuscript title (>= 0.80)."""
    manuscript_titles = discover_manuscript_titles(repo_root)
    if not manuscript_titles:
        return []
    norm_manuscripts = {p: normalize_title(t) for p, t in manuscript_titles.items()}
    cff_title = _extract_citation_cff_title(repo_root)

    errors: list[str] = []
    for item in entries:
        if isinstance(item, tuple):
            loc, entry = item
        else:
            entry = item
            loc = entry.path or Path("<entry>")
        if not is_self_citation(entry):
            continue

        cited_norm = normalize_title(entry.title_text)
        if entry.entry_type == "software" and cff_title:
            cff_ratio = difflib.SequenceMatcher(
                None, cited_norm, normalize_title(cff_title)
            ).ratio()
            if cff_ratio >= SELF_TITLE_MIN_SIMILARITY:
                continue

        best_ratio = max(
            difflib.SequenceMatcher(None, cited_norm, real_norm).ratio()
            for real_norm in norm_manuscripts.values()
        )
        if best_ratio < SELF_TITLE_MIN_SIMILARITY:
            errors.append(
                f"{loc} [{entry.key}]: self-citation title mismatch "
                f"(best SequenceMatcher={best_ratio:.2f} < {SELF_TITLE_MIN_SIMILARITY:.2f}): "
                f"{entry.title_text!r}"
            )
    return errors


def _normalize_entry_hashes(raw: object) -> list[str]:
    """Normalize an ``entry_sha256`` scalar or list field into lowercase hex strings."""
    if isinstance(raw, str) and raw.strip():
        return [raw.strip().lower()]
    if isinstance(raw, list):
        return [
            item.strip().lower()
            for item in raw
            if isinstance(item, str) and item.strip()
        ]
    return []


def _parse_allowlist_entries(
    file_path: Path, *, allow_single_entry: bool = False
) -> dict[str, dict[str, object]]:
    """Parse entries from a main allowlist JSON or drop-in ``bibcheck_allowlist.d/*.json``."""
    data = json.loads(file_path.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError(f"Invalid allowlist schema in {file_path}: root must be an object")
    if "entries" in data:
        raw_entries = data["entries"]
        if not isinstance(raw_entries, dict):
            raise ValueError(
                f"Invalid allowlist schema in {file_path}: 'entries' must be an object"
            )
        return {str(k): v for k, v in raw_entries.items() if isinstance(v, dict)}
    if allow_single_entry and any(
        field in data for field in ("author", "title", "entry_sha256", "verified_against")
    ):
        key = str(data.get("key") or file_path.stem)
        return {key: {k: v for k, v in data.items() if k != "key"}}
    if allow_single_entry:
        return {str(k): v for k, v in data.items() if isinstance(v, dict)}
    return {}


def _merge_allowlist_entries(
    merged: dict[str, dict[str, object]],
    incoming: dict[str, dict[str, object]],
) -> None:
    """Merge *incoming* allowlist entries into *merged*, uniting ``entry_sha256`` hashes on key collision."""
    for key, spec in incoming.items():
        if key not in merged:
            merged[key] = dict(spec)
            continue
        prev = merged[key]
        combined = dict(prev)
        hashes = list(
            dict.fromkeys(
                [
                    *_normalize_entry_hashes(prev.get("entry_sha256")),
                    *_normalize_entry_hashes(spec.get("entry_sha256")),
                ]
            )
        )
        for k_field, v_field in spec.items():
            if k_field != "entry_sha256":
                combined[k_field] = v_field
        if len(hashes) == 1:
            combined["entry_sha256"] = hashes[0]
        elif len(hashes) > 1:
            combined["entry_sha256"] = hashes
        merged[key] = combined


def load_allowlist(
    allowlist_path: Path | None = None,
    allowlist_dir: Path | None = None,
) -> dict[str, dict[str, object]]:
    """Load verified no-ID external entries from ``bibcheck_allowlist.json`` and ``bibcheck_allowlist.d/*.json``."""
    path = allowlist_path or DEFAULT_ALLOWLIST_PATH
    merged: dict[str, dict[str, object]] = {}
    if path.is_file():
        _merge_allowlist_entries(merged, _parse_allowlist_entries(path))

    dropin_dirs: list[Path]
    if allowlist_dir is not None:
        dropin_dirs = [allowlist_dir]
    elif allowlist_path is None:
        dropin_dirs = [DEFAULT_ALLOWLIST_DIR]
    else:
        dropin_dirs = list(
            dict.fromkeys((path.with_suffix(".d"), path.parent / "bibcheck_allowlist.d"))
        )

    for d_dir in dropin_dirs:
        if d_dir.is_dir():
            for dropin_file in sorted(d_dir.glob("*.json")):
                if dropin_file.is_file():
                    _merge_allowlist_entries(
                        merged,
                        _parse_allowlist_entries(dropin_file, allow_single_entry=True),
                    )
    return merged


def compute_entry_sha256(raw_text: str) -> str:
    """Compute the SHA-256 hex digest of normalized bibliography entry text."""
    normalized = re.sub(r"\s+", " ", strip_latex_accents(raw_text)).strip().lower()
    return hashlib.sha256(normalized.encode("utf-8")).hexdigest()


def allowlist_matches(entry: BibEntry, spec: dict[str, object]) -> tuple[bool, str]:
    """Verify that a no-ID *entry* matches its allowlist metadata specification."""
    if "entry_sha256" in spec:
        expected_raw = spec["entry_sha256"]
        if isinstance(expected_raw, str) and expected_raw.strip():
            expected_hashes = [expected_raw.strip().lower()]
        elif isinstance(expected_raw, list) and expected_raw and all(
            isinstance(item, str) and item.strip() for item in expected_raw
        ):
            expected_hashes = [item.strip().lower() for item in expected_raw]
        else:
            return False, "invalid allowlist 'entry_sha256' schema"
        actual_hash = compute_entry_sha256(entry.raw_text)
        if actual_hash not in expected_hashes:
            return (
                False,
                f"entry_sha256 mismatch: actual {actual_hash} not in {expected_hashes}",
            )

    year_val = spec.get("year")
    allow_year = int(year_val) if isinstance(year_val, int) else None
    raw_author = str(spec.get("author") or "").strip()
    allow_authors = tuple(
        part.strip(" ,;.")
        for part in re.split(r",\s+and\s+|\s+and\s+|,\s*", raw_author, flags=re.I)
        if part.strip(" ,;.")
    )
    remote = RemoteMetadata(
        source="allowlist",
        authors=allow_authors,
        title=str(spec.get("title") or ""),
        year=allow_year,
    )
    occ = IdentifierOccurrence(
        kind="allowlist",
        value=entry.key,
        path=entry.path or Path("<entry>"),
        entry_key=entry.key,
        authors_text=entry.authors_text,
        title_text=entry.title_text,
        context_text=entry.raw_text,
        year_text=entry.year_text,
        volume_text=entry.volume_text,
        first_page_text=entry.first_page_text,
        source_kind=entry.source_kind,
    )
    return metadata_matches(occ, remote)


def _find_repo_root(files: Sequence[Path]) -> Path:
    """Locate the repository root containing ``paper*/`` manuscripts."""
    script_root = Path(__file__).resolve().parent.parent
    for candidate in [Path.cwd().resolve(), *(f.resolve().parent for f in files), script_root]:
        for base in (candidate, *candidate.parents):
            if (base / "paper" / "expansions-copeland-erdos.tex").is_file():
                return base
    return script_root


def run_checks(
    paths: list[str] | None,
    *,
    online: bool = False,
    timeout: float = 15.0,
    verbose: bool = False,
    strict_no_id: bool = False,
    skip_self_titles: bool = False,
    allowlist_path: Path | None = None,
    repo_root: Path | None = None,
) -> tuple[int, list[str]]:
    """Run offline (and optionally online) bibliography checks.

    Returns ``(exit_code, messages)``.
    """
    files = discover_files(paths)
    if not files:
        return 1, ["No .tex or .bib files found to check."]

    errors: list[str] = []
    warnings: list[str] = []
    all_occurrences: list[IdentifierOccurrence] = []
    all_entries: list[BibEntry] = []

    for fpath in files:
        file_errors, occs, entries = _analyze_file_with_entries(fpath)
        errors.extend(file_errors)
        all_occurrences.extend(occs)
        all_entries.extend(entries)

    effective_repo_root = repo_root or _find_repo_root(files)
    if not skip_self_titles:
        errors.extend(check_self_citations(effective_repo_root, all_entries))

    allowlist = load_allowlist(allowlist_path)
    external_no_id = [
        e
        for e in all_entries
        if not e.dois and not e.arxiv_ids and not is_self_citation(e)
    ]

    messages: list[str] = [
        f"Scanned {len(files)} file(s); found {len(all_occurrences)} identifier occurrence(s)."
    ]

    unlisted_no_id: list[BibEntry] = []
    for entry in external_no_id:
        loc = entry.path or Path("<entry>")
        if entry.key in allowlist:
            ok, detail = allowlist_matches(entry, allowlist[entry.key])
            if not ok:
                errors.append(f"{loc} [{entry.key}] (allowlist): {detail}")
            elif verbose:
                messages.append(
                    f"  OK allowlist:{entry.key} [{loc.name}:{entry.key}] ({detail})"
                )
        else:
            unlisted_no_id.append(entry)
            if not online:
                msg = (
                    f"{loc} [{entry.key}]: external entry has no DOI/arXiv "
                    "and is not in scripts/bibcheck_allowlist.json or scripts/bibcheck_allowlist.d/"
                )
                if strict_no_id:
                    errors.append(msg)
                else:
                    warnings.append(f"WARNING: {msg}")

    if online:
        _RETRY_STATE.budget_sec = RETRY_BUDGET_SEC
        cache: dict[tuple[str, str], RemoteMetadata] = {}
        # A lookup that failed fails the later occurrences of its identifier without being
        # sent again: the run fails either way, and repeating it would spend the retry
        # budget on a registry that is already failing.
        fetch_errors: dict[tuple[str, str], str] = {}
        for occ in all_occurrences:
            fmt_err = (
                validate_doi_format(occ.value)
                if occ.kind == "doi"
                else validate_arxiv_format(occ.value)
            )
            if fmt_err:
                continue
            key = (occ.kind, occ.value)
            if key in fetch_errors:
                errors.append(
                    f"{occ.path} [{occ.entry_key or 'inline'}] ({occ.kind}:{occ.value}): {fetch_errors[key]}"
                )
                continue
            try:
                if key not in cache:
                    time.sleep(0.15)
                    try:
                        if occ.kind == "doi":
                            cache[key] = fetch_doi_metadata(occ.value, timeout=timeout)
                        else:
                            cache[key] = fetch_arxiv_metadata(occ.value, timeout=timeout)
                    except Exception as exc:
                        fetch_errors[key] = str(exc)
                        raise
                remote = cache[key]
                matched, detail = metadata_matches(occ, remote)
                if not matched:
                    errors.append(
                        f"{occ.path} [{occ.entry_key or 'inline'}] ({occ.kind}:{occ.value}): {detail}"
                    )
                elif verbose:
                    messages.append(
                        f"  OK {occ.kind}:{occ.value} via {remote.source} "
                        f"[{occ.path.name}:{occ.entry_key or 'inline'}] ({detail})"
                    )
            except Exception as exc:
                errors.append(
                    f"{occ.path} [{occ.entry_key or 'inline'}] ({occ.kind}:{occ.value}): {exc}"
                )

        for entry in unlisted_no_id:
            loc = entry.path or Path("<entry>")
            try:
                time.sleep(0.15)
                remote_opt = fetch_bibliographic_metadata(entry, timeout=timeout)
                if remote_opt is None:
                    errors.append(
                        f"{loc} [{entry.key}] (no-id): not in allowlist and "
                        "Crossref bibliographic search returned no match"
                    )
                    continue
                occ = IdentifierOccurrence(
                    kind="crossref-query",
                    value=entry.key,
                    path=loc,
                    entry_key=entry.key,
                    authors_text=entry.authors_text,
                    title_text=entry.title_text,
                    context_text=entry.raw_text,
                    year_text=entry.year_text,
                    volume_text=entry.volume_text,
                    first_page_text=entry.first_page_text,
                    source_kind=entry.source_kind,
                )
                matched, detail = metadata_matches(occ, remote_opt)
                if not matched:
                    errors.append(f"{loc} [{entry.key}] (no-id): {detail}")
                elif verbose:
                    messages.append(
                        f"  OK no-id:{entry.key} via {remote_opt.source} "
                        f"[{loc.name}:{entry.key}] ({detail})"
                    )
            except Exception as exc:
                errors.append(f"{loc} [{entry.key}] (no-id): {exc}")

    messages.extend(warnings)
    if errors:
        messages.extend(f"ERROR: {err}" for err in errors)
        return 1, messages

    mode = "online" if online else "offline"
    messages.append(f"bibcheck ({mode}) PASSED.")
    return 0, messages


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Verify LaTeX/BibTeX references offline and against Crossref/arXiv."
    )
    mode_group = parser.add_mutually_exclusive_group()
    mode_group.add_argument(
        "--offline",
        action="store_true",
        help="Run fast offline format, duplicate, and structural checks (default).",
    )
    mode_group.add_argument(
        "--online",
        action="store_true",
        help="Verify DOIs, arXiv IDs, and unlisted no-ID references online.",
    )
    parser.add_argument(
        "--strict-no-id",
        action="store_true",
        help="Fail in --offline mode on external references lacking DOI/arXiv and not allowlisted.",
    )
    parser.add_argument(
        "--skip-self-titles",
        action="store_true",
        help="Skip self-citation title consistency checks (intended only for standalone files outside the repo).",
    )
    parser.add_argument(
        "--allowlist",
        type=Path,
        default=None,
        help="Optional path to a JSON allowlist for external entries without DOI/arXiv.",
    )
    parser.add_argument(
        "--timeout",
        type=float,
        default=15.0,
        help="HTTP request timeout in seconds for --online mode (default: 15.0).",
    )
    parser.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="Print per-identifier verification details.",
    )
    parser.add_argument(
        "paths",
        nargs="*",
        help="Optional .tex/.bib files or directories (defaults to paper*/).",
    )
    args = parser.parse_args(argv)

    code, messages = run_checks(
        args.paths or None,
        online=bool(args.online),
        timeout=args.timeout,
        verbose=args.verbose,
        strict_no_id=bool(args.strict_no_id),
        skip_self_titles=bool(args.skip_self_titles),
        allowlist_path=args.allowlist,
    )
    stream = sys.stderr if code != 0 else sys.stdout
    for msg in messages:
        print(msg, file=stream)
    return code


if __name__ == "__main__":
    raise SystemExit(main())
