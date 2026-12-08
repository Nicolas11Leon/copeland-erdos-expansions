#!/usr/bin/env python3
"""Reproducible audit script for all LaTeX manuscripts and paper verifiers.

Discovers manuscript directories across ``paper*/`` and ``papers/*/`` (gracefully
skipping non-LaTeX directories such as markdown-only JOSS folders) and runs:

1. LaTeX compilation via ``latexmk -pdf -halt-on-error -interaction=nonstopmode``
   with ``.log`` inspection for ``Overfull \\hbox``/``\\vbox`` boxes and
   undefined or multiply-defined references/citations, cleaning generated build
   artifacts (while preserving pre-existing files) unless ``--keep-build`` is set.
2. Zero-tolerance colloquial author nickname leakage scanning across ``.tex``
   files, aligned with ``docs/terminology.md`` while permitting legitimate
   author metadata (``\\author{...}``, ``pdfauthor={...}``), URLs, and
   bibliographic author citations inside ``thebibliography``.
3. Paper verifier execution (``verify_*.py`` / ``reproduce_*.py``) with
   ``PYTHONPATH=<repo_root>/src``.

Usage:
    python3 scripts/audit_all_papers.py
    python3 scripts/audit_all_papers.py --skip-latex
    python3 scripts/audit_all_papers.py --json paper3 paper7
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from dataclasses import asdict, dataclass
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import unicodedata

DEFAULT_REPO_ROOT = Path(__file__).resolve().parent.parent

BUILD_ARTIFACT_EXTENSIONS: tuple[str, ...] = (
    ".aux",
    ".log",
    ".out",
    ".bbl",
    ".blg",
    ".fls",
    ".fdb_latexmk",
    ".toc",
    ".pdf",
    ".synctex.gz",
    ".nav",
    ".snm",
    ".vrb",
    ".lof",
    ".lot",
    ".idx",
    ".ind",
    ".ilg",
    ".xdv",
    ".dvi",
)

OVERFULL_RE = re.compile(r"\bOverfull\s+\\[hv]box\b")

LOG_REFERENCE_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    (
        "undefined_reference",
        re.compile(r"LaTeX Warning:\s+Reference\s+.*?\bundefined\b", re.IGNORECASE),
    ),
    (
        "undefined_citation",
        re.compile(r"LaTeX Warning:\s+Citation\s+.*?\bundefined\b", re.IGNORECASE),
    ),
    (
        "undefined_references_summary",
        re.compile(r"LaTeX Warning:\s+There were undefined references\b", re.IGNORECASE),
    ),
    (
        "undefined_citations_summary",
        re.compile(r"LaTeX Warning:\s+There were undefined citations\b", re.IGNORECASE),
    ),
    (
        "multiply_defined_label",
        re.compile(r"LaTeX Warning:\s+Label\s+.*?\bmultiply[\s-]+defined\b", re.IGNORECASE),
    ),
    (
        "multiply_defined_summary",
        re.compile(r"LaTeX Warning:\s+There were multiply[\s-]+defined labels\b", re.IGNORECASE),
    ),
)

_AUTHOR_NOUNS = (
    r"series|residue|residues|operator|operators|anti[- ]?sequence|antisequence|"
    r"chain|chains|constant|constants|duality|dualities|star|stars|trap|traps|"
    r"threshold|thresholds|law|laws|theorem|theorems|lemma|lemmas|proposition|"
    r"propositions|corollary|corollaries|conjecture|conjectures|map|maps|"
    r"family|families|construction|constructions|sequence|sequences|manifold|"
    r"manifolds|involution|involutions|criterion|criteria|prime|primes|"
    r"d-root|\$d\$-root|serie|residuo|residuos|operador|operadores|"
    r"anti[- ]?sucesion|cadena|cadenas|constante|constantes|dualidad|"
    r"estrella|estrellas|trampa|trampas|ley|leyes|teorema|teoremas"
)

# Banned colloquial author nicknames from docs/terminology.md (normalized ASCII).
# All three rotating author names (Nicolas/Nicolian/Nicolean, Leon/Leonian, Parra)
# are covered in their coined/colloquial forms while never matching plain
# bibliographic author names such as "Nicolas Leon Parra" or "N. Leon Parra".
NICKNAME_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("Nico-Leon", re.compile(r"\bNico(?:\s*[-–—]+\s*|\s+)Leon\b", re.IGNORECASE)),
    ("nico_leon", re.compile(r"\bnico[_-]?leon(?:_series)?\b", re.IGNORECASE)),
    ("Nicolian", re.compile(r"\bNicolian(?:s|o|a|os|as)?\b", re.IGNORECASE)),
    ("Nicolean", re.compile(r"\bNicolean(?:s|o|a|os|as)?(?:'s|’s)?\b", re.IGNORECASE)),
    ("Leonian", re.compile(r"\bLeonian(?:s|o|a|os|as)?(?:_[a-z0-9_]+)?\b", re.IGNORECASE)),
    ("Parra's", re.compile(r"\bParra(?:'s|’s)\b", re.IGNORECASE)),
    ("de Parra", re.compile(r"\bde\s+Parra\b", re.IGNORECASE)),
    ("Leon-Parra", re.compile(r"\bLeon\s*[-–—]+\s*Parra\b", re.IGNORECASE)),
    ("Parra-Mobius", re.compile(r"\bParra\s*[-–—]+\s*Mobius\b", re.IGNORECASE)),
    ("Parra <term>", re.compile(rf"\bParra\s+(?:{_AUTHOR_NOUNS})\b", re.IGNORECASE)),
    ("Leon <term>", re.compile(rf"\bLeon\s+(?:{_AUTHOR_NOUNS})\b", re.IGNORECASE)),
    ("Dualidad de Leon", re.compile(r"\bDualidad\s+de\s+Leon\b", re.IGNORECASE)),
    ("Nicolas <term>", re.compile(rf"\bNicolas\s+(?:{_AUTHOR_NOUNS})\b", re.IGNORECASE)),
    ("Leon's/Nicolas's", re.compile(r"\b(?:Leon|Nicolas)(?:'s|’s)\b", re.IGNORECASE)),
    ("Nico", re.compile(r"\bNico(?:'s|’s)?\b", re.IGNORECASE)),
)

DOCUMENTCLASS_RE = re.compile(r"\\documentclass(?:\[[^\]]*\])?\s*\{")
TEX_COMMENT_RE = re.compile(r"(?<!\\)%.*$", re.MULTILINE)
AUTHOR_CMD_RE = re.compile(r"\\author(?:\s*\[[^\]]*\])?\s*\{")
PDFAUTHOR_RE = re.compile(r"\bpdfauthor\s*=\s*\{")
URL_CMD_RE = re.compile(r"\\(?:url|href)\s*\{")


@dataclass(frozen=True)
class NicknameViolation:
    """A colloquial author nickname detected in a LaTeX file."""

    path: str
    line: int
    pattern: str
    excerpt: str


@dataclass(frozen=True)
class LogIssue:
    """An Overfull box or reference/citation warning parsed from a LaTeX log."""

    kind: str
    line: int
    message: str


@dataclass(frozen=True)
class LatexCheckResult:
    """Compilation and log inspection result for a single main ``.tex`` file."""

    tex_file: str
    status: str  # "passed", "failed", "skipped"
    returncode: int | None
    overfull_boxes: list[LogIssue]
    reference_issues: list[LogIssue]
    error: str | None = None


@dataclass(frozen=True)
class VerifierResult:
    """Execution result for a ``verify_*.py`` or ``reproduce_*.py`` script."""

    script: str
    command: list[str]
    status: str  # "passed", "failed"
    returncode: int | None
    error: str | None = None


@dataclass(frozen=True)
class PaperAuditResult:
    """Aggregated audit result for one discovered paper directory."""

    directory: str
    status: str  # "passed", "failed", "skipped"
    reason: str | None
    tex_files: list[str]
    main_tex_files: list[str]
    latex_results: list[LatexCheckResult]
    nickname_violations: list[NicknameViolation]
    verifier_results: list[VerifierResult]


def _natural_sort_key(path: Path) -> tuple[tuple[int, int | str], ...]:
    """Sort paths naturally so ``paper2`` precedes ``paper10``."""
    parts = re.split(r"(\d+)", path.as_posix())
    return tuple((0, int(p)) if p.isdigit() else (1, p) for p in parts)


def _strip_tex_comments(text: str) -> str:
    """Remove TeX ``%`` comments while preserving line structure."""
    return TEX_COMMENT_RE.sub("", text)


def _mask_preserving_newlines(text: str, start: int, end: int) -> str:
    """Replace ``text[start:end]`` with spaces while keeping newlines intact."""
    segment = text[start:end]
    masked = "".join("\n" if ch == "\n" else " " for ch in segment)
    return text[:start] + masked + text[end:]


def _find_matching_brace(text: str, open_brace_idx: int) -> int:
    """Return index right after matching ``}`` for brace at ``open_brace_idx``."""
    depth = 0
    idx = open_brace_idx
    n = len(text)
    while idx < n:
        ch = text[idx]
        if ch == "\\" and idx + 1 < n and text[idx + 1] in "{}":
            idx += 2
            continue
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth == 0:
                return idx + 1
        idx += 1
    return n


def _mask_brace_command_spans(text: str, pattern: re.Pattern[str]) -> str:
    """Mask brace-delimited command/key-value spans matched by ``pattern``."""
    out = text
    idx = 0
    while True:
        match = pattern.search(out, idx)
        if not match:
            break
        open_idx = match.end() - 1
        close_idx = _find_matching_brace(out, open_idx)
        out = _mask_preserving_newlines(out, match.start(), close_idx)
        idx = close_idx
    return out


def strip_latex_accents(text: str) -> str:
    """Fold LaTeX diacritics and Unicode combining marks to plain ASCII."""
    s = re.sub(r"\{\\(?:['\"`^~.=Huvckrb])\{?([A-Za-z])\}?\}", r"\1", text)
    s = re.sub(r"\\(?:['\"`^~.=Huvckrb])\{([A-Za-z])\}", r"\1", s)
    s = re.sub(r"\\(?:['\"`^~.=])([A-Za-z])", r"\1", s)
    s = s.replace("~", " ")
    decomposed = unicodedata.normalize("NFKD", s)
    return "".join(ch for ch in decomposed if unicodedata.category(ch) != "Mn")


def mask_allowed_tex_metadata(text: str) -> str:
    """Strip comments, URLs, and author metadata while preserving line numbers."""
    cleaned = _strip_tex_comments(text)
    for pat in (AUTHOR_CMD_RE, PDFAUTHOR_RE, URL_CMD_RE):
        cleaned = _mask_brace_command_spans(cleaned, pat)
    return cleaned


def scan_tex_for_nicknames(
    tex_path: Path,
    *,
    display_path: str | None = None,
) -> list[NicknameViolation]:
    """Scan a ``.tex`` file for colloquial author nickname leakage."""
    raw = tex_path.read_text(encoding="utf-8", errors="replace")
    masked = mask_allowed_tex_metadata(raw)
    violations: list[NicknameViolation] = []
    rel = display_path or tex_path.as_posix()

    for lineno, line in enumerate(masked.splitlines(), start=1):
        if not line.strip():
            continue
        normalized = strip_latex_accents(line)
        seen_spans: set[tuple[int, int, str]] = set()
        for label, pat in NICKNAME_PATTERNS:
            for match in pat.finditer(normalized):
                span_key = (match.start(), match.end(), label)
                if span_key in seen_spans:
                    continue
                seen_spans.add(span_key)
                violations.append(
                    NicknameViolation(
                        path=rel,
                        line=lineno,
                        pattern=label,
                        excerpt=line.strip(),
                    )
                )
    return violations


def is_main_tex_file(tex_path: Path) -> bool:
    """Return True if ``tex_path`` defines a standalone ``\\documentclass``."""
    raw = tex_path.read_text(encoding="utf-8", errors="replace")
    return bool(DOCUMENTCLASS_RE.search(_strip_tex_comments(raw)))


def _reconstruct_log_records(log_text: str) -> list[tuple[int, str]]:
    """Join TeX-wrapped warning/log lines while tracking starting 1-based line numbers."""
    raw_lines = log_text.splitlines()
    records: list[tuple[int, str]] = []
    idx = 0
    n = len(raw_lines)
    warning_start = re.compile(r"^(?:LaTeX|Package\s+\S+|Class\s+\S+)\s+Warning:")
    stop_line = re.compile(
        r"^(?:Overfull|Underfull|!|\[|\(|\\|(?:LaTeX|Package\s+\S+|Class\s+\S+)\s+Warning:)"
    )

    while idx < n:
        line = raw_lines[idx]
        start_lineno = idx + 1
        if warning_start.match(line):
            parts = [line]
            prev_len = len(line)
            idx += 1
            while idx < n:
                nxt = raw_lines[idx]
                if not nxt.strip() or stop_line.match(nxt):
                    break
                # TeX hard-wraps log lines at 79 columns without inserting spaces.
                sep = "" if prev_len >= 79 else " "
                parts.append(sep + nxt.lstrip() if sep else nxt)
                prev_len = len(nxt)
                idx += 1
            records.append((start_lineno, "".join(parts)))
            continue

        if len(line) >= 79 and line.startswith("Overfull"):
            parts = [line]
            idx += 1
            while idx < n and raw_lines[idx].strip() and not stop_line.match(raw_lines[idx]):
                parts.append(raw_lines[idx])
                if len(raw_lines[idx]) < 79:
                    idx += 1
                    break
                idx += 1
            records.append((start_lineno, "".join(parts)))
            continue

        records.append((start_lineno, line))
        idx += 1

    return records


def parse_latex_log(log_text: str) -> tuple[list[LogIssue], list[LogIssue]]:
    """Parse a LaTeX ``.log`` string for Overfull boxes and reference/citation issues."""
    overfull_boxes: list[LogIssue] = []
    reference_issues: list[LogIssue] = []

    for lineno, record in _reconstruct_log_records(log_text):
        if OVERFULL_RE.search(record):
            overfull_boxes.append(
                LogIssue(kind="overfull", line=lineno, message=record.strip())
            )
        for kind, pat in LOG_REFERENCE_PATTERNS:
            if pat.search(record):
                reference_issues.append(
                    LogIssue(kind=kind, line=lineno, message=record.strip())
                )

    return overfull_boxes, reference_issues


def _snapshot_build_artifacts(paper_dir: Path) -> dict[Path, bytes]:
    """Snapshot pre-existing build-extension files in ``paper_dir`` before ``latexmk``."""
    backups: dict[Path, bytes] = {}
    for entry in paper_dir.iterdir():
        if entry.is_file() and _has_build_artifact_suffix(entry):
            backups[entry.resolve()] = entry.read_bytes()
    return backups


def _has_build_artifact_suffix(path: Path) -> bool:
    """Return True if ``path`` ends with a known LaTeX build artifact extension."""
    name = path.name
    return any(name.endswith(ext) for ext in BUILD_ARTIFACT_EXTENSIONS)


def _cleanup_build_artifacts(
    paper_dir: Path,
    pre_existing_files: set[Path],
    backups: dict[Path, bytes],
) -> None:
    """Remove newly created build artifacts and restore pre-existing artifact files."""
    for entry in list(paper_dir.iterdir()):
        resolved = entry.resolve()
        if not entry.is_file() or not _has_build_artifact_suffix(entry):
            continue
        if resolved not in pre_existing_files:
            entry.unlink()
        elif resolved in backups and entry.read_bytes() != backups[resolved]:
            entry.write_bytes(backups[resolved])


def compile_and_check_latex(
    tex_path: Path,
    *,
    repo_root: Path,
    keep_build: bool = False,
) -> LatexCheckResult:
    """Compile ``tex_path`` via ``latexmk`` and inspect its ``.log`` file."""
    rel_tex = _display_relpath(tex_path, repo_root)
    if shutil.which("latexmk") is None:
        return LatexCheckResult(
            tex_file=rel_tex,
            status="failed",
            returncode=None,
            overfull_boxes=[],
            reference_issues=[],
            error="latexmk executable not found in PATH",
        )

    paper_dir = tex_path.parent
    pre_existing_files = {p.resolve() for p in paper_dir.iterdir() if p.is_file()}
    backups = {} if keep_build else _snapshot_build_artifacts(paper_dir)
    log_path = tex_path.with_suffix(".log")

    try:
        proc = subprocess.run(
            [
                "latexmk",
                "-pdf",
                "-halt-on-error",
                "-interaction=nonstopmode",
                tex_path.name,
            ],
            cwd=paper_dir,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            check=False,
        )
        overfull_boxes: list[LogIssue] = []
        reference_issues: list[LogIssue] = []
        error: str | None = None

        if log_path.is_file():
            log_text = log_path.read_text(encoding="utf-8", errors="replace")
            overfull_boxes, reference_issues = parse_latex_log(log_text)
        elif proc.returncode != 0:
            error = f"latexmk exited with code {proc.returncode} and produced no .log file"

        if proc.returncode != 0 and error is None:
            error = f"latexmk exited with code {proc.returncode}"

        failed = proc.returncode != 0 or bool(overfull_boxes) or bool(reference_issues)
        return LatexCheckResult(
            tex_file=rel_tex,
            status="failed" if failed else "passed",
            returncode=proc.returncode,
            overfull_boxes=overfull_boxes,
            reference_issues=reference_issues,
            error=error,
        )
    finally:
        if not keep_build:
            _cleanup_build_artifacts(paper_dir, pre_existing_files, backups)


def find_verifier_scripts(paper_dir: Path) -> list[Path]:
    """Return sorted ``verify_*.py`` and ``reproduce_*.py`` scripts in ``paper_dir``."""
    scripts = list(paper_dir.glob("verify_*.py")) + list(paper_dir.glob("reproduce_*.py"))
    return sorted(scripts, key=_natural_sort_key)


def _verifier_command(script_path: Path) -> list[str]:
    """Build the Python invocation for a paper verifier or reproduction script."""
    cmd = [sys.executable, str(script_path)]
    if script_path.name.startswith("reproduce_"):
        text = script_path.read_text(encoding="utf-8", errors="replace")
        if "--verify" in text:
            cmd.append("--verify")
    return cmd


def run_verifier_script(script_path: Path, *, repo_root: Path) -> VerifierResult:
    """Run one verifier script with ``PYTHONPATH=<repo_root>/src``."""
    cmd = _verifier_command(script_path)
    rel_script = _display_relpath(script_path, repo_root)
    env = os.environ.copy()
    src_dir = str(repo_root / "src")
    existing_pp = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = f"{src_dir}{os.pathsep}{existing_pp}" if existing_pp else src_dir

    proc = subprocess.run(
        cmd,
        cwd=repo_root,
        env=env,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        check=False,
    )
    error: str | None = None
    if proc.returncode != 0:
        tail = (proc.stderr or proc.stdout or "").strip().splitlines()[-5:]
        snippet = " | ".join(tail) if tail else "no output"
        error = f"verifier exited with code {proc.returncode}: {snippet}"

    return VerifierResult(
        script=rel_script,
        command=[os.path.basename(cmd[0]), _display_relpath(script_path, repo_root), *cmd[2:]],
        status="passed" if proc.returncode == 0 else "failed",
        returncode=proc.returncode,
        error=error,
    )


def _display_relpath(path: Path, repo_root: Path) -> str:
    """Return ``path`` relative to ``repo_root`` when possible, else POSIX string."""
    try:
        return path.resolve().relative_to(repo_root.resolve()).as_posix()
    except ValueError:
        return path.as_posix()


def discover_paper_targets(
    repo_root: Path,
    targets: Sequence[str] | None = None,
) -> tuple[list[tuple[Path, list[Path] | None]], list[str]]:
    """Discover paper directories across ``paper*/`` and ``papers/*/`` or CLI filters."""
    errors: list[str] = []
    if not targets:
        dirs: list[Path] = []
        seen: set[Path] = set()
        candidates = [p for p in repo_root.glob("paper*") if p.name != "papers"]
        papers_parent = repo_root / "papers"
        if papers_parent.is_dir():
            candidates.extend(papers_parent.glob("*"))
        for cand in sorted(candidates, key=_natural_sort_key):
            if not cand.is_dir():
                continue
            resolved = cand.resolve()
            if resolved not in seen:
                seen.add(resolved)
                dirs.append(cand)
        return [(d, None) for d in dirs], errors

    dir_order: list[Path] = []
    dir_tex_filters: dict[Path, list[Path] | None] = {}
    for raw in targets:
        p = Path(raw)
        if not p.is_absolute():
            cwd_cand = Path.cwd() / p
            repo_cand = repo_root / p
            p = cwd_cand if cwd_cand.exists() else repo_cand
        if not p.exists():
            errors.append(f"Target path not found: {raw}")
            continue
        if p.is_dir():
            resolved_dir = p.resolve()
            if resolved_dir not in dir_tex_filters:
                dir_order.append(p)
            dir_tex_filters[resolved_dir] = None
        elif p.is_file():
            resolved_dir = p.parent.resolve()
            if resolved_dir not in dir_tex_filters:
                dir_order.append(p.parent)
                dir_tex_filters[resolved_dir] = []
            existing = dir_tex_filters[resolved_dir]
            if existing is not None and p not in existing:
                existing.append(p)

    return [(d, dir_tex_filters[d.resolve()]) for d in dir_order], errors


def audit_paper_directory(
    paper_dir: Path,
    *,
    repo_root: Path,
    explicit_tex_files: list[Path] | None = None,
    skip_latex: bool = False,
    skip_verifiers: bool = False,
    keep_build: bool = False,
) -> PaperAuditResult:
    """Run all enabled audit checks on a single paper directory."""
    rel_dir = _display_relpath(paper_dir, repo_root)
    tex_files = (
        sorted(explicit_tex_files, key=_natural_sort_key)
        if explicit_tex_files is not None
        else sorted(paper_dir.rglob("*.tex"), key=_natural_sort_key)
    )
    main_tex_files = [t for t in tex_files if is_main_tex_file(t)]
    verifier_scripts = [] if skip_verifiers else find_verifier_scripts(paper_dir)

    nickname_violations: list[NicknameViolation] = []
    for tex in tex_files:
        nickname_violations.extend(
            scan_tex_for_nicknames(tex, display_path=_display_relpath(tex, repo_root))
        )

    latex_results: list[LatexCheckResult] = []
    if not skip_latex:
        for tex in main_tex_files:
            latex_results.append(
                compile_and_check_latex(tex, repo_root=repo_root, keep_build=keep_build)
            )

    verifier_results: list[VerifierResult] = []
    for script in verifier_scripts:
        verifier_results.append(run_verifier_script(script, repo_root=repo_root))

    if not tex_files and not verifier_results:
        skip_reason = (
            "markdown-only / non-LaTeX directory (no .tex files)"
            if (paper_dir / "paper.md").is_file()
            else "no .tex files found"
        )
        return PaperAuditResult(
            directory=rel_dir,
            status="skipped",
            reason=skip_reason,
            tex_files=[],
            main_tex_files=[],
            latex_results=[],
            nickname_violations=[],
            verifier_results=[],
        )

    has_failure = (
        bool(nickname_violations)
        or any(r.status == "failed" for r in latex_results)
        or any(r.status == "failed" for r in verifier_results)
    )
    reason: str | None = None
    if not tex_files:
        reason = "no .tex files (verifiers only)"
    elif not main_tex_files and not skip_latex:
        reason = "no \\documentclass entrypoint in .tex files"

    return PaperAuditResult(
        directory=rel_dir,
        status="failed" if has_failure else "passed",
        reason=reason,
        tex_files=[_display_relpath(t, repo_root) for t in tex_files],
        main_tex_files=[_display_relpath(t, repo_root) for t in main_tex_files],
        latex_results=latex_results,
        nickname_violations=nickname_violations,
        verifier_results=verifier_results,
    )


def run_audit(
    repo_root: Path,
    *,
    targets: Sequence[str] | None = None,
    skip_latex: bool = False,
    skip_verifiers: bool = False,
    keep_build: bool = False,
) -> tuple[int, dict[str, object]]:
    """Run the repository-wide paper audit and return ``(exit_code, report_dict)``."""
    discovered, target_errors = discover_paper_targets(repo_root, targets)
    results = [
        audit_paper_directory(
            paper_dir,
            repo_root=repo_root,
            explicit_tex_files=explicit_tex,
            skip_latex=skip_latex,
            skip_verifiers=skip_verifiers,
            keep_build=keep_build,
        )
        for paper_dir, explicit_tex in discovered
    ]

    passed_count = sum(1 for r in results if r.status == "passed")
    skipped_count = sum(1 for r in results if r.status == "skipped")
    failed_count = sum(1 for r in results if r.status == "failed")
    ok = not target_errors and failed_count == 0

    report: dict[str, object] = {
        "ok": ok,
        "repo_root": repo_root.as_posix(),
        "options": {
            "skip_latex": skip_latex,
            "skip_verifiers": skip_verifiers,
            "keep_build": keep_build,
        },
        "target_errors": target_errors,
        "summary": {
            "directories_audited": len(results),
            "passed": passed_count,
            "skipped": skipped_count,
            "failed": failed_count,
            "nickname_violations": sum(len(r.nickname_violations) for r in results),
            "overfull_boxes": sum(
                len(lr.overfull_boxes) for r in results for lr in r.latex_results
            ),
            "reference_issues": sum(
                len(lr.reference_issues) for r in results for lr in r.latex_results
            ),
            "verifiers_failed": sum(
                1 for r in results for vr in r.verifier_results if vr.status == "failed"
            ),
        },
        "papers": [asdict(r) for r in results],
    }
    return (0 if ok else 1), report


def _format_text_report(report: dict[str, object]) -> str:
    """Format an audit report dictionary as human-readable text."""
    lines: list[str] = []
    target_errors = report["target_errors"]
    assert isinstance(target_errors, list)
    for err in target_errors:
        lines.append(f"[ERROR] {err}")

    papers = report["papers"]
    assert isinstance(papers, list)
    for paper in papers:
        assert isinstance(paper, dict)
        status = str(paper["status"]).upper()
        directory = paper["directory"]
        reason = f" ({paper['reason']})" if paper.get("reason") else ""
        lines.append(f"[{status}] {directory}{reason}")

        for lr in paper["latex_results"]:
            lines.append(
                f"  latex [{lr['status'].upper()}] {lr['tex_file']} "
                f"(overfull={len(lr['overfull_boxes'])}, ref_issues={len(lr['reference_issues'])})"
            )
            if lr.get("error"):
                lines.append(f"    error: {lr['error']}")
            for issue in lr["overfull_boxes"]:
                lines.append(f"    line {issue['line']}: {issue['message']}")
            for issue in lr["reference_issues"]:
                lines.append(f"    line {issue['line']} ({issue['kind']}): {issue['message']}")

        for nv in paper["nickname_violations"]:
            lines.append(
                f"  nickname [FAIL] {nv['path']}:{nv['line']} "
                f"[{nv['pattern']}]: {nv['excerpt']}"
            )

        for vr in paper["verifier_results"]:
            lines.append(f"  verifier [{vr['status'].upper()}] {vr['script']}")
            if vr.get("error"):
                lines.append(f"    {vr['error']}")

    summary = report["summary"]
    assert isinstance(summary, dict)
    lines.append(
        "Summary: "
        f"{summary['directories_audited']} directories "
        f"(passed={summary['passed']}, skipped={summary['skipped']}, failed={summary['failed']}), "
        f"nicknames={summary['nickname_violations']}, "
        f"overfull={summary['overfull_boxes']}, "
        f"ref_issues={summary['reference_issues']}, "
        f"verifiers_failed={summary['verifiers_failed']}"
    )
    return "\n".join(lines)


def build_arg_parser() -> argparse.ArgumentParser:
    """Build the CLI argument parser for ``audit_all_papers.py``."""
    parser = argparse.ArgumentParser(
        description=(
            "Audit all paper*/ and papers/*/ manuscripts for clean LaTeX builds, "
            "zero colloquial author nickname leakage, and passing verifier scripts."
        )
    )
    parser.add_argument(
        "targets",
        nargs="*",
        help="Optional paper directory or .tex file filters (default: all paper*/ and papers/*/).",
    )
    parser.add_argument(
        "--skip-latex",
        action="store_true",
        help="Skip latexmk compilation and .log checks.",
    )
    parser.add_argument(
        "--skip-verifiers",
        action="store_true",
        help="Skip executing verify_*.py and reproduce_*.py scripts.",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        dest="json_output",
        help="Print structured JSON output instead of human-readable text.",
    )
    parser.add_argument(
        "--keep-build",
        action="store_true",
        help="Keep generated LaTeX build artifacts instead of cleaning them.",
    )
    parser.add_argument(
        "--repo-root",
        type=Path,
        default=DEFAULT_REPO_ROOT,
        help="Repository root directory (default: parent of scripts/).",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entry point."""
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    code, report = run_audit(
        args.repo_root.resolve(),
        targets=args.targets,
        skip_latex=args.skip_latex,
        skip_verifiers=args.skip_verifiers,
        keep_build=args.keep_build,
    )
    if args.json_output:
        print(json.dumps(report, indent=2))
    else:
        print(_format_text_report(report))
    return code


if __name__ == "__main__":
    raise SystemExit(main())
