"""Deterministic ExperimentMatrix orchestrator with SHA-256 caching and parallel workers."""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from concurrent.futures import ProcessPoolExecutor
import contextlib
import hashlib
import json
import os
from pathlib import Path
import uuid

from ceexp.analyzers.seismograph import analyze_digits_seismograph
from ceexp.engine.report import MatrixCell, MatrixReport

__all__ = [
    "ExperimentMatrix",
]

# Terms of each expansion that a cell keeps.
_ENGEL_PREFIX = 8
_CF_PREFIX = 10

# The cache of 4.2.0 hashed the names, the window and the digits joined by NUL characters, so
# ("A\0B", "C") and ("A", "B\0C") shared an entry; its files are no longer read (#500).
_CACHE_FORMAT = "ceexp.ExperimentMatrix/2"
_ENTRY_FIELDS = frozenset({"format", "cf_window", "digits_sha256", "cell", "entry_sha256"})
_CELL_FIELDS = frozenset(
    {"family", "operator", "digits_len", "float64_engel_divergence", "max_cf_term", "engel_prefix", "cf_prefix", "sha256"}
)
_HEX = frozenset("0123456789abcdef")


def _evaluate_cell(task: tuple[str, str, str, int]) -> MatrixCell:
    """Top-level picklable worker evaluating a single (family, operator, digits) cell."""
    family, operator, digits, cf_window = task
    rep = analyze_digits_seismograph(
        digits,
        maps=("engel", "continued_fraction"),
        cf_window=cf_window,
    )
    return MatrixCell(
        family=family,
        operator=operator,
        digits_len=rep.digits_len,
        float64_engel_divergence=rep.float64_engel_divergence,
        max_cf_term=rep.max_cf_term,
        engel_prefix=rep.engel[:_ENGEL_PREFIX],
        cf_prefix=rep.cf[:_CF_PREFIX],
        sha256=rep.sha256_summary,
    )


def _cache_ids(family: str, operator: str, digits: str, cf_window: int) -> tuple[str, str]:
    """The key of a cell and the SHA-256 of its digits.

    The key hashes the canonical JSON of the format, both names, the window and the digest of the
    digits: JSON quotes every name and escapes every control character, so two different requests
    never share a key (#500).
    """
    digest = hashlib.sha256(digits.encode("ascii")).hexdigest()
    request = json.dumps([_CACHE_FORMAT, family, operator, cf_window, digest], ensure_ascii=True, separators=(",", ":"))
    return hashlib.sha256(request.encode("ascii")).hexdigest(), digest


def _entry_digest(entry: Mapping[str, object]) -> str:
    """The SHA-256 of the canonical JSON of a cache entry without its own digest: an entry edited
    without it no longer matches, a plausible value included (#500)."""
    fields = {name: value for name, value in entry.items() if name != "entry_sha256"}
    text = json.dumps(fields, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def _count(n: object) -> bool:
    """Whether ``n`` is an ``int``, not a ``bool``, of at least 0."""
    return type(n) is int and n >= 0


def _cell_from_entry(cell: object, family: str, operator: str, digits_len: int) -> MatrixCell | None:
    """The ``MatrixCell`` that a cache entry holds for this request, or None unless every field has
    its exact JSON type and a possible value: nothing is coerced, so ``"7"``, ``7.0``, ``true`` or
    ``-7`` for a count fail (#500)."""
    if type(cell) is not dict or cell.keys() != _CELL_FIELDS:
        return None
    divergence, engel, cf, digest = cell["float64_engel_divergence"], cell["engel_prefix"], cell["cf_prefix"], cell["sha256"]
    if not (
        cell["family"] == family
        and cell["operator"] == operator
        and cell["digits_len"] == digits_len
        and _count(cell["digits_len"])
        and _count(cell["max_cf_term"])
        and (divergence is None or _count(divergence))
        and type(engel) is list
        and len(engel) <= _ENGEL_PREFIX
        and all(_count(t) for t in engel)
        and type(cf) is list
        and len(cf) <= _CF_PREFIX
        and all(_count(t) for t in cf)
        and type(digest) is str
        and len(digest) == 64
        and _HEX.issuperset(digest)
    ):
        return None
    return MatrixCell(
        family=family,
        operator=operator,
        digits_len=digits_len,
        float64_engel_divergence=divergence,
        max_cf_term=cell["max_cf_term"],
        engel_prefix=tuple(engel),
        cf_prefix=tuple(cf),
        sha256=digest,
    )


class ExperimentMatrix:
    """Cartesian sweep over ``families x operators`` with optional multiprocessing & disk cache.

    Parameters
    ----------
    families:
        Mapping ``name -> sequence of positive integers``.
    operators:
        Mapping ``name -> callable(seq) -> decimal digit string``.
    cf_window:
        Number of leading continued-fraction terms scanned for ``max_cf_term``.
    cache_dir:
        Optional directory storing per-cell JSON caches keyed by SHA-256. An entry is used only
        when its format, its own SHA-256, the names, the window, the digest of the digits and every
        field match the request exactly; a missing, unreadable, truncated or altered entry is
        computed again, without an exception. Entries are written through a temporary file and ``os.replace``, so a reader
        never sees part of one. The entries of 4.2.0 are not read (#500).
    """

    def __init__(
        self,
        families: Mapping[str, Sequence[int]],
        operators: Mapping[str, Callable[[Sequence[int]], str]],
        *,
        cf_window: int = 12,
        cache_dir: str | Path | None = None,
    ) -> None:
        self._families = dict(families)
        self._operators = dict(operators)
        self._cf_window = cf_window
        self._cache_dir = Path(cache_dir) if cache_dir is not None else None

    def _load_cached(self, key: str, family: str, operator: str, digits_len: int, digest: str) -> MatrixCell | None:
        """The cell cached under ``key`` for this request, or None: a missing, unreadable,
        truncated or altered entry, or one written for another request, is computed again (#500)."""
        if self._cache_dir is None:
            return None
        try:
            data = json.loads((self._cache_dir / f"{key}.json").read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return None
        if not (
            type(data) is dict
            and data.keys() == _ENTRY_FIELDS
            and data["format"] == _CACHE_FORMAT
            and data["entry_sha256"] == _entry_digest(data)
            and type(data["cf_window"]) is int
            and data["cf_window"] == self._cf_window
            and data["digits_sha256"] == digest
        ):
            return None
        return _cell_from_entry(data["cell"], family, operator, digits_len)

    def _save_cached(self, key: str, cell: MatrixCell, digest: str) -> None:
        """Write the entry of ``cell`` through a temporary file and ``os.replace``: a reader sees the
        old entry or the new one, never a part of it, and two writers of one key leave one whole
        entry. The temporary file is removed if the write fails (#500)."""
        if self._cache_dir is None:
            return
        self._cache_dir.mkdir(parents=True, exist_ok=True)
        entry: dict[str, object] = {"format": _CACHE_FORMAT, "cf_window": self._cf_window, "digits_sha256": digest, "cell": cell.to_dict()}
        entry["entry_sha256"] = _entry_digest(entry)
        text = json.dumps(entry, sort_keys=True)
        temporary = self._cache_dir / f".{key}.{uuid.uuid4().hex}.tmp"
        try:
            with open(temporary, "x", encoding="utf-8") as handle:
                handle.write(text)
            os.replace(temporary, self._cache_dir / f"{key}.json")
        except BaseException:
            with contextlib.suppress(OSError):
                temporary.unlink()
            raise

    def run(self, *, workers: int = 1) -> MatrixReport:
        """Execute all ``(family, operator)`` cells and return a certified ``MatrixReport``."""
        if workers < 1:
            raise ValueError("workers must be >= 1")

        cells: list[MatrixCell] = []
        pending: list[tuple[str, str, tuple[str, str, str, int]]] = []

        for fam_name in sorted(self._families):
            seq = self._families[fam_name]
            for op_name in sorted(self._operators):
                digits = self._operators[op_name](seq)
                key, digest = _cache_ids(fam_name, op_name, digits, self._cf_window)
                cached = self._load_cached(key, fam_name, op_name, len(digits), digest)
                if cached is not None:
                    cells.append(cached)
                else:
                    pending.append((key, digest, (fam_name, op_name, digits, self._cf_window)))

        if pending:
            tasks = [t for _, _, t in pending]
            if workers == 1 or len(tasks) == 1:
                results = [_evaluate_cell(t) for t in tasks]
            else:
                with ProcessPoolExecutor(max_workers=workers) as pool:
                    results = list(pool.map(_evaluate_cell, tasks))
            for (key, digest, _), cell in zip(pending, results, strict=True):
                self._save_cached(key, cell, digest)
                cells.append(cell)

        return MatrixReport.from_cells(cells)
