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
from dataclasses import dataclass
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


@dataclass(frozen=True)
class RemoteMetadata:
    """Author surnames and title returned by Crossref, DataCite, or arXiv."""

    source: str
    authors: tuple[str, ...]
    title: str


def _clean_doi(raw: str) -> str:
    """Trim sentence-ending punctuation from a matched DOI."""
    doi = raw.strip()
    while doi and doi[-1] in ".,;:!?)":
        if doi[-1] == ")" and doi.count("(") >= doi.count(")"):
            break
        doi = doi[:-1]
    return doi


def strip_latex_accents(text: str) -> str:
    """Convert LaTeX diacritics and commands into plain ASCII-friendly text."""
    # Braced and unbraced LaTeX accent commands such as {\"u}, \H{o}, \'e, \"u
    s = re.sub(r"\{\\(?:['\"`^~.=Huvckrb])\{?([A-Za-z])\}?\}", r"\1", text)
    s = re.sub(r"\\(?:['\"`^~.=Huvckrb])\{([A-Za-z])\}", r"\1", s)
    s = re.sub(r"\\(?:['\"`^~.=])([A-Za-z])", r"\1", s)
    s = re.sub(r"\\(?:emph|textit|textbf|texttt|url|doi|text)\{([^{}]*)\}", r" \1 ", s)
    s = re.sub(r"\\[A-Za-z]+\*?(?:\[[^\]]*\])?", " ", s)
    s = s.replace("{", "").replace("}", "").replace("~", " ")
    # Fold Unicode combining marks (e.g., ö -> o, ó -> o)
    decomposed = unicodedata.normalize("NFKD", s)
    folded = "".join(ch for ch in decomposed if unicodedata.category(ch) != "Mn")
    return re.sub(r"\s+", " ", folded).strip()


def _tokenize_words(text: str) -> set[str]:
    """Return lowercase alphanumeric tokens from normalized text."""
    clean = strip_latex_accents(text).lower()
    return set(re.findall(r"[a-z0-9]{2,}", clean))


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


def analyze_file(path: Path) -> tuple[list[str], list[IdentifierOccurrence]]:
    """Run offline checks on one ``.tex`` or ``.bib`` file and collect identifiers."""
    text = path.read_text(encoding="utf-8")
    errors: list[str] = []
    occurrences: list[IdentifierOccurrence] = []

    is_bib = path.suffix.lower() == ".bib"
    entries = parse_bibtex_entries(text) if is_bib else parse_tex_bibitems(text)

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


def fetch_doi_metadata(doi: str, timeout: float) -> RemoteMetadata:
    """Query Crossref (and DataCite on 404) for official DOI metadata."""
    encoded = urllib.parse.quote(doi, safe="/")
    cr_url = f"https://api.crossref.org/works/{encoded}"
    status, body = _http_get(cr_url, timeout=timeout)
    if status == 200:
        msg = json.loads(body.decode("utf-8"))["message"]
        authors: list[str] = []
        for author in msg.get("author", []):
            family = author.get("family") or author.get("name") or ""
            if family:
                authors.append(family)
        titles = msg.get("title") or []
        title = titles[0] if titles else ""
        return RemoteMetadata(source="Crossref", authors=tuple(authors), title=title)

    if status == 404:
        dc_url = f"https://api.datacite.org/dois/{encoded}"
        dc_status, dc_body = _http_get(dc_url, timeout=timeout)
        if dc_status == 200:
            attrs = json.loads(dc_body.decode("utf-8"))["data"]["attributes"]
            authors = []
            for creator in attrs.get("creators", []):
                name = creator.get("familyName") or creator.get("name") or ""
                if name:
                    authors.append(name)
            titles = attrs.get("titles") or []
            title = titles[0].get("title", "") if titles else ""
            return RemoteMetadata(source="DataCite", authors=tuple(authors), title=title)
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
    return RemoteMetadata(source="arXiv", authors=tuple(authors), title=title)


def metadata_matches(occ: IdentifierOccurrence, remote: RemoteMetadata) -> tuple[bool, str]:
    """Check whether cited author surnames or title keywords match remote metadata."""
    remote_author_tokens = _tokenize_words(" ".join(remote.authors))
    remote_title_tokens = {
        w for w in _tokenize_words(remote.title) if len(w) >= 4 and w not in STOPWORDS
    }

    if occ.entry_key is not None:
        cited_author_tokens = _tokenize_words(occ.authors_text)
        cited_title_tokens = {
            w for w in _tokenize_words(occ.title_text) if len(w) >= 4 and w not in STOPWORDS
        }
        author_overlap = sorted(cited_author_tokens & remote_author_tokens)
        title_overlap = sorted(cited_title_tokens & remote_title_tokens)
        if author_overlap or title_overlap:
            return True, f"authors={author_overlap}, title_keywords={title_overlap}"
        return (
            False,
            f"cited ({occ.authors_text!r} / {occ.title_text!r}) did not match "
            f"{remote.source} ({list(remote.authors)!r} / {remote.title!r})",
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


def run_checks(
    paths: list[str] | None,
    *,
    online: bool = False,
    timeout: float = 15.0,
    verbose: bool = False,
) -> tuple[int, list[str]]:
    """Run offline (and optionally online) bibliography checks.

    Returns ``(exit_code, messages)``.
    """
    files = discover_files(paths)
    if not files:
        return 1, ["No .tex or .bib files found to check."]

    errors: list[str] = []
    all_occurrences: list[IdentifierOccurrence] = []

    for fpath in files:
        file_errors, occs = analyze_file(fpath)
        errors.extend(file_errors)
        all_occurrences.extend(occs)

    messages: list[str] = [
        f"Scanned {len(files)} file(s); found {len(all_occurrences)} identifier occurrence(s)."
    ]

    if online and not errors:
        cache: dict[tuple[str, str], RemoteMetadata] = {}
        for occ in all_occurrences:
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
        help="Verify DOIs and arXiv IDs online against Crossref/DataCite and arXiv.",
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
    )
    stream = sys.stderr if code != 0 else sys.stdout
    for msg in messages:
        print(msg, file=stream)
    return code


if __name__ == "__main__":
    raise SystemExit(main())
