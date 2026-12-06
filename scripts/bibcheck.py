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
from collections.abc import Sequence
from dataclasses import dataclass
import difflib
import json
from pathlib import Path
import re
import sys
import time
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
        "about",
        "abstract",
        "acta",
        "algebraic",
        "amer",
        "annals",
        "applications",
        "approx",
        "approximate",
        "arxiv",
        "berlin",
        "bull",
        "camb",
        "cambridge",
        "certain",
        "comp",
        "comput",
        "constant",
        "constants",
        "construction",
        "continued",
        "decimal",
        "decimals",
        "defined",
        "development",
        "digital",
        "edition",
        "equations",
        "ergodic",
        "expansion",
        "expansions",
        "finite",
        "from",
        "functions",
        "general",
        "handbook",
        "heidelberg",
        "infinite",
        "integers",
        "international",
        "into",
        "journal",
        "lecture",
        "london",
        "math",
        "mathematical",
        "mathematics",
        "monographs",
        "monthly",
        "new",
        "note",
        "notes",
        "number",
        "numbers",
        "online",
        "over",
        "paper",
        "papers",
        "preprint",
        "press",
        "proceedings",
        "properties",
        "quart",
        "real",
        "representations",
        "research",
        "review",
        "scale",
        "science",
        "series",
        "software",
        "some",
        "special",
        "springer",
        "statistical",
        "studies",
        "survey",
        "tables",
        "that",
        "their",
        "them",
        "theory",
        "these",
        "this",
        "through",
        "transactions",
        "under",
        "university",
        "upon",
        "using",
        "version",
        "volume",
        "with",
        "work",
        "zenodo",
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
TITLE_FALLBACK_STOPWORDS = frozenset(
    {"an", "and", "as", "at", "by", "for", "in", "is", "it", "its", "of", "on", "or", "the", "to", "via"}
)
DEFAULT_ALLOWLIST_PATH = Path(__file__).resolve().parent / "bibcheck_allowlist.json"
TITLE_SEQ_MIN_SIMILARITY = 0.70
TITLE_KW_MIN_RATIO = 0.60
SELF_TITLE_MIN_SIMILARITY = 0.80
YEAR_MAX_DRIFT = 1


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


@dataclass(frozen=True)
class RemoteMetadata:
    """Author surnames, title, and publication year from a remote registry."""

    source: str
    authors: tuple[str, ...]
    title: str
    year: int | None = None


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


def strip_latex_accents(text: str) -> str:
    """Convert LaTeX diacritics and commands into plain ASCII-friendly text."""
    s = _replace_texorpdfstring(text)
    # Braced and unbraced LaTeX accent commands such as {\"u}, \H{o}, \'e, \"u
    s = re.sub(r"\{\\(?:['\"`^~.=Huvckrb])\{?([A-Za-z])\}?\}", r"\1", s)
    s = re.sub(r"\\(?:['\"`^~.=Huvckrb])\{([A-Za-z])\}", r"\1", s)
    s = re.sub(r"\\(?:['\"`^~.=])([A-Za-z])", r"\1", s)
    s = re.sub(r"\\(?:emph|textit|textbf|texttt|url|doi|text)\{([^{}]*)\}", r" \1 ", s)
    s = s.replace("\\\\", " ").replace(r"\&", " ").replace(r"\_", " ")
    s = re.sub(r"\\[A-Za-z]+\*?(?:\[[^\]]*\])?", " ", s)
    s = s.replace("{", "").replace("}", "").replace("~", " ")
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
    """Return significant title keywords (>=4 chars, excluding stopwords)."""
    words = _tokenize_words(text)
    kw = {w for w in words if len(w) >= 4 and w not in STOPWORDS}
    if kw:
        return kw
    return {w for w in words if w not in TITLE_FALLBACK_STOPWORDS}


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
                )
            )
    return entries


def discover_files(paths: list[str] | None) -> list[Path]:
    """Discover ``.tex`` and ``.bib`` files in ``paper*/`` or explicit CLI paths."""
    found: list[Path] = []
    if not paths:
        for paper_dir in sorted(Path(".").glob("paper*")):
            if paper_dir.is_dir():
                for ext in ("*.tex", "*.bib"):
                    found.extend(sorted(paper_dir.glob(ext)))
    else:
        for raw in paths:
            p = Path(raw)
            if p.is_dir():
                for ext in ("*.tex", "*.bib"):
                    found.extend(sorted(p.rglob(ext)))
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


def _http_get(url: str, timeout: float, retries: int = 3) -> tuple[int, bytes]:
    """Perform an HTTP GET with polite User-Agent and 429/5xx backoff."""
    delay = 0.75
    for attempt in range(retries + 1):
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.status, resp.read()
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return 404, b""
            if exc.code in {429, 500, 502, 503, 504} and attempt < retries:
                time.sleep(delay)
                delay *= 2.0
                continue
            return exc.code, b""
        except urllib.error.URLError as exc:
            if attempt < retries:
                time.sleep(delay)
                delay *= 2.0
                continue
            raise RuntimeError(f"Network error fetching {url}: {exc}") from exc
    return 500, b""


def _extract_crossref_year(msg: dict[str, object]) -> int | None:
    """Extract the earliest publication year from a Crossref work payload."""
    for field in ("issued", "published-print", "published-online", "published"):
        val = msg.get(field)
        if isinstance(val, dict):
            parts = val.get("date-parts")
            if isinstance(parts, list) and parts and isinstance(parts[0], list) and parts[0]:
                yr = parts[0][0]
                if isinstance(yr, int):
                    return yr
    return None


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
    year = _extract_crossref_year(msg)
    return RemoteMetadata(source=source, authors=tuple(authors), title=title, year=year)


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
        raise RuntimeError(f"DOI '{doi}' not found on Crossref or DataCite (HTTP 404)")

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


def metadata_matches(occ: IdentifierOccurrence, remote: RemoteMetadata) -> tuple[bool, str]:
    """Verify strict author, title, and publication-year match against remote metadata."""
    remote_author_tokens = _author_tokens(" ".join(remote.authors))
    remote_title_tokens = _title_keywords(remote.title)

    if occ.entry_key is not None:
        cited_author_tokens = _author_tokens(occ.authors_text)
        author_overlap = sorted(cited_author_tokens & remote_author_tokens)
        if remote_author_tokens and not author_overlap:
            return (
                False,
                f"author mismatch: cited {occ.authors_text!r} vs "
                f"{remote.source} {list(remote.authors)!r}",
            )

        cited_title_tokens = _title_keywords(occ.title_text)
        title_overlap = sorted(cited_title_tokens & remote_title_tokens)
        if not title_overlap:
            return (
                False,
                f"title mismatch (0 overlapping keywords): cited {occ.title_text!r} "
                f"vs {remote.source} {remote.title!r}",
            )

        cited_title_norm = normalize_title(occ.title_text)
        remote_title_norm = normalize_title(remote.title)
        seq_ratio = difflib.SequenceMatcher(None, cited_title_norm, remote_title_norm).ratio()
        kw_ratio = len(title_overlap) / len(cited_title_tokens)
        min_kw = 2 if len(cited_title_tokens) >= 2 else 1
        title_ok = seq_ratio >= TITLE_SEQ_MIN_SIMILARITY or (
            kw_ratio >= TITLE_KW_MIN_RATIO and len(title_overlap) >= min_kw
        )
        if not title_ok:
            return (
                False,
                f"title similarity too low (seq={seq_ratio:.2f}, "
                f"keywords={len(title_overlap)}/{len(cited_title_tokens)}): "
                f"cited {occ.title_text!r} vs {remote.source} {remote.title!r}",
            )

        if occ.year_text is not None and remote.year is not None:
            cited_year = int(occ.year_text)
            if abs(cited_year - remote.year) > YEAR_MAX_DRIFT:
                return (
                    False,
                    f"year mismatch: cited {cited_year} vs {remote.source} {remote.year}",
                )

        author_info = author_overlap if remote_author_tokens else ["unavailable-in-remote"]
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
    """Read real ``\\title{...}`` strings from ``paper/expansions-copeland-erdos.tex`` and ``paper*/*.tex``."""
    titles: dict[Path, str] = {}
    candidates: list[Path] = []
    main_p1 = repo_root / "paper" / "expansions-copeland-erdos.tex"
    if main_p1.is_file():
        candidates.append(main_p1)
    for paper_dir in sorted(repo_root.glob("paper*")):
        if paper_dir.is_dir():
            for tex in sorted(paper_dir.glob("*.tex")):
                if tex not in candidates:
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


def load_allowlist(allowlist_path: Path | None = None) -> dict[str, dict[str, object]]:
    """Load verified no-ID external entries from ``scripts/bibcheck_allowlist.json``."""
    path = allowlist_path or DEFAULT_ALLOWLIST_PATH
    if not path.is_file():
        return {}
    data = json.loads(path.read_text(encoding="utf-8"))
    raw_entries = data.get("entries", {})
    if not isinstance(raw_entries, dict):
        raise ValueError(f"Invalid allowlist schema in {path}: 'entries' must be an object")
    return {str(k): v for k, v in raw_entries.items() if isinstance(v, dict)}


def allowlist_matches(entry: BibEntry, spec: dict[str, object]) -> tuple[bool, str]:
    """Verify that a no-ID *entry* matches its allowlist metadata specification."""
    year_val = spec.get("year")
    allow_year = int(year_val) if isinstance(year_val, int) else None
    remote = RemoteMetadata(
        source="allowlist",
        authors=(str(spec.get("author") or ""),),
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
                    "and is not in scripts/bibcheck_allowlist.json"
                )
                if strict_no_id:
                    errors.append(msg)
                else:
                    warnings.append(f"WARNING: {msg}")

    if online:
        cache: dict[tuple[str, str], RemoteMetadata] = {}
        for occ in all_occurrences:
            fmt_err = (
                validate_doi_format(occ.value)
                if occ.kind == "doi"
                else validate_arxiv_format(occ.value)
            )
            if fmt_err:
                continue
            key = (occ.kind, occ.value)
            try:
                if key not in cache:
                    time.sleep(0.15)
                    if occ.kind == "doi":
                        cache[key] = fetch_doi_metadata(occ.value, timeout=timeout)
                    else:
                        cache[key] = fetch_arxiv_metadata(occ.value, timeout=timeout)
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
