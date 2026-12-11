"""Certified export formatters (JSON certificate, Markdown, LaTeX) for ExperimentMatrix."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
import hashlib
import json

__all__ = [
    "MatrixCell",
    "MatrixReport",
]


@dataclass(frozen=True, slots=True)
class MatrixCell:
    """Single evaluated cell ``(family, operator)`` in an ExperimentMatrix."""

    family: str
    operator: str
    digits_len: int
    float64_engel_divergence: int | None
    max_cf_term: int
    engel_prefix: tuple[int, ...]
    cf_prefix: tuple[int, ...]
    sha256: str

    def to_dict(self) -> dict[str, object]:
        return {
            "family": self.family,
            "operator": self.operator,
            "digits_len": self.digits_len,
            "float64_engel_divergence": self.float64_engel_divergence,
            "max_cf_term": self.max_cf_term,
            "engel_prefix": list(self.engel_prefix),
            "cf_prefix": list(self.cf_prefix),
            "sha256": self.sha256,
        }


@dataclass(frozen=True, slots=True)
class MatrixReport:
    """Deterministic, SHA-256-certified matrix sweep report."""

    cells: tuple[MatrixCell, ...]
    sha256: str

    @classmethod
    def from_cells(cls, cells: Sequence[MatrixCell]) -> MatrixReport:
        ordered = tuple(sorted(cells, key=lambda c: (c.family, c.operator)))
        payload = json.dumps(
            [c.to_dict() for c in ordered],
            sort_keys=True,
            separators=(",", ":"),
        ).encode("utf-8")
        digest = hashlib.sha256(payload).hexdigest()
        return cls(cells=ordered, sha256=digest)

    def to_json(self, *, indent: int = 2) -> str:
        """Serialize as a canonical JSON certificate string."""
        doc = {
            "schema": "ceexp.engine.matrix_report.v1",
            "sha256": self.sha256,
            "count": len(self.cells),
            "cells": [c.to_dict() for c in self.cells],
        }
        return json.dumps(doc, indent=indent, sort_keys=True)

    def to_markdown(self) -> str:
        """Render as a GitHub-flavored Markdown comparison table."""
        lines = [
            "| Family | Operator | Digits | f64 Break | maxCF | Engel[:5] | SHA-256 (8) |",
            "| :--- | :--- | --: | :-: | --: | :--- | :--- |",
        ]
        for c in self.cells:
            f64 = f"#{c.float64_engel_divergence}" if c.float64_engel_divergence else "—"
            eng_s = str(list(c.engel_prefix[:5]))
            lines.append(
                f"| {c.family} | {c.operator} | {c.digits_len} | {f64} | "
                f"{c.max_cf_term} | `{eng_s}` | `{c.sha256[:8]}` |"
            )
        lines.append("")
        lines.append(f"Report SHA-256: `{self.sha256}`")
        return "\n".join(lines)

    def to_latex(self) -> str:
        """Render as a clean booktabs LaTeX table."""
        lines = [
            r"\begin{tabular}{llrrrl}",
            r"\toprule",
            r"Family & Operator & Digits & f64 & maxCF & Engel[:5] \\",
            r"\midrule",
        ]
        for c in self.cells:
            fam = c.family.replace("_", r"\_")
            op = c.operator.replace("_", r"\_")
            f64 = str(c.float64_engel_divergence) if c.float64_engel_divergence else "--"
            eng_s = ", ".join(str(x) for x in c.engel_prefix[:5])
            lines.append(
                f"{fam} & {op} & {c.digits_len} & {f64} & {c.max_cf_term} & [{eng_s}] \\\\"
            )
        lines.extend([r"\bottomrule", r"\end{tabular}"])
        return "\n".join(lines)
