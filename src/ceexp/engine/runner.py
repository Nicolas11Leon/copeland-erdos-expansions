"""Deterministic ExperimentMatrix orchestrator with SHA-256 caching and parallel workers."""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from concurrent.futures import ProcessPoolExecutor
import hashlib
from pathlib import Path
import json

from ceexp.analyzers.seismograph import analyze_digits_seismograph
from ceexp.engine.report import MatrixCell, MatrixReport

__all__ = [
    "ExperimentMatrix",
]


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
        engel_prefix=rep.engel[:8],
        cf_prefix=rep.cf[:10],
        sha256=rep.sha256_summary,
    )


def _cache_key(family: str, operator: str, digits: str, cf_window: int) -> str:
    h = hashlib.sha256()
    h.update(f"{family}\0{operator}\0{cf_window}\0".encode())
    h.update(digits.encode("ascii"))
    return h.hexdigest()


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
        Optional directory storing per-cell JSON caches keyed by SHA-256.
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

    def _load_cached(self, key: str) -> MatrixCell | None:
        if self._cache_dir is None:
            return None
        path = self._cache_dir / f"{key}.json"
        if not path.is_file():
            return None
        data = json.loads(path.read_text(encoding="utf-8"))
        return MatrixCell(
            family=str(data["family"]),
            operator=str(data["operator"]),
            digits_len=int(data["digits_len"]),
            float64_engel_divergence=(
                int(data["float64_engel_divergence"])
                if data["float64_engel_divergence"] is not None
                else None
            ),
            max_cf_term=int(data["max_cf_term"]),
            engel_prefix=tuple(int(x) for x in data["engel_prefix"]),
            cf_prefix=tuple(int(x) for x in data["cf_prefix"]),
            sha256=str(data["sha256"]),
        )

    def _save_cached(self, key: str, cell: MatrixCell) -> None:
        if self._cache_dir is None:
            return
        self._cache_dir.mkdir(parents=True, exist_ok=True)
        path = self._cache_dir / f"{key}.json"
        path.write_text(json.dumps(cell.to_dict(), sort_keys=True), encoding="utf-8")

    def run(self, *, workers: int = 1) -> MatrixReport:
        """Execute all ``(family, operator)`` cells and return a certified ``MatrixReport``."""
        if workers < 1:
            raise ValueError("workers must be >= 1")

        cells: list[MatrixCell] = []
        pending: list[tuple[str, tuple[str, str, str, int]]] = []

        for fam_name in sorted(self._families):
            seq = self._families[fam_name]
            for op_name in sorted(self._operators):
                digits = self._operators[op_name](seq)
                key = _cache_key(fam_name, op_name, digits, self._cf_window)
                cached = self._load_cached(key)
                if cached is not None:
                    cells.append(cached)
                else:
                    pending.append((key, (fam_name, op_name, digits, self._cf_window)))

        if pending:
            tasks = [t for _, t in pending]
            if workers == 1 or len(tasks) == 1:
                results = [_evaluate_cell(t) for t in tasks]
            else:
                with ProcessPoolExecutor(max_workers=workers) as pool:
                    results = list(pool.map(_evaluate_cell, tasks))
            for (key, _), cell in zip(pending, results, strict=True):
                self._save_cached(key, cell)
                cells.append(cell)

        return MatrixReport.from_cells(cells)
