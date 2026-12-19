"""Two-phase anti-mirage statistical sieve (Benjamini-Hochberg FDR + Bonferroni holdout).

Used in scientific discovery campaigns (B5.1, #363) to prevent look-elsewhere / multiple-testing
false positives by enforcing strict separation between:

- ``PROVED_THEOREM``: exact deterministic algebraic/analytic identity (no statistical test).
- ``CONFIRMED_SIGNAL``: survives Phase 1 (Benjamini-Hochberg FDR) AND Phase 2 (Bonferroni
  on a strictly disjoint holdout domain).
- ``OPEN_CONJECTURE``: survives Phase 1 + Phase 2 or exhibits deterministic finite evidence
  without an unconditional proof.
- ``STATISTICAL_NOISE``: fails Phase 1 FDR or fails Phase 2 holdout replication.

Pure Python ``stdlib`` only (zero external dependencies).
"""

from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Sequence
from dataclasses import asdict, dataclass


@dataclass(frozen=True)
class HypothesisRecord:
    """Single hypothesis evaluated across discovery (Phase 1) and holdout (Phase 2)."""

    hypothesis_id: str
    description: str
    discovery_p: float
    holdout_p: float | None = None
    deterministic_proof: bool = False


@dataclass(frozen=True)
class SieveVerdict:
    """Classification output for a single hypothesis."""

    hypothesis_id: str
    description: str
    discovery_p: float
    bh_q_value: float
    passed_phase1_fdr: bool
    holdout_p: float | None
    passed_phase2_bonferroni: bool
    classification: str  # PROVED_THEOREM | CONFIRMED_SIGNAL | STATISTICAL_NOISE


def two_sided_z_pvalue(z_score: float) -> float:
    """Exact two-sided normal p-value via ``math.erfc``."""
    return math.erfc(abs(z_score) / math.sqrt(2.0))


def benjamini_hochberg_qvalues(p_values: Sequence[float]) -> list[float]:
    """Compute Benjamini-Hochberg FDR-adjusted q-values in original index order."""
    m = len(p_values)
    if m == 0:
        return []
    for p in p_values:
        if not (0.0 <= p <= 1.0):
            raise ValueError(f"p-value out of [0, 1]: {p!r}")
    indexed = sorted(enumerate(p_values), key=lambda kv: kv[1])
    q_sorted = [0.0] * m
    running_min = 1.0
    for rank in range(m, 0, -1):
        _, p = indexed[rank - 1]
        q = min(running_min, (p * m) / rank)
        running_min = q
        q_sorted[rank - 1] = q
    out = [0.0] * m
    for pos, (orig_idx, _) in enumerate(indexed):
        out[orig_idx] = q_sorted[pos]
    return out


def _validate_probability(value: float, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, int | float) or math.isnan(value):
        raise ValueError(f"{name} must be a finite float in [0, 1], got {value!r}")
    v = float(value)
    if not (0.0 <= v <= 1.0):
        raise ValueError(f"{name} out of [0, 1]: {value!r}")
    return v


def run_two_phase_sieve(
    records: Sequence[HypothesisRecord],
    *,
    fdr_alpha: float = 0.05,
    holdout_alpha: float = 0.01,
) -> tuple[list[SieveVerdict], str]:
    """Run Phase 1 (BH-FDR) + Phase 2 (Bonferroni holdout) and return verdicts + SHA-256.

    Deterministic theorems (``deterministic_proof=True``) are excluded from the empirical
    multiple-testing family so they never contaminate Benjamini-Hochberg ranks or ``m``.
    """
    if not (0.0 < fdr_alpha <= 1.0) or not (0.0 < holdout_alpha <= 1.0):
        raise ValueError("alpha levels must lie in (0, 1]")

    empirical_indices: list[int] = []
    empirical_pvals: list[float] = []
    for idx, r in enumerate(records):
        _validate_probability(r.discovery_p, f"{r.hypothesis_id}.discovery_p")
        if r.holdout_p is not None:
            _validate_probability(r.holdout_p, f"{r.hypothesis_id}.holdout_p")
        if not r.deterministic_proof:
            empirical_indices.append(idx)
            empirical_pvals.append(r.discovery_p)

    empirical_qvals = benjamini_hochberg_qvalues(empirical_pvals)
    q_by_idx: dict[int, float] = dict(zip(empirical_indices, empirical_qvals, strict=True))

    phase1_survivors = sum(1 for q in empirical_qvals if q <= fdr_alpha)
    bonf_threshold = holdout_alpha / max(1, phase1_survivors)

    verdicts: list[SieveVerdict] = []
    for idx, r in enumerate(records):
        if r.deterministic_proof:
            verdicts.append(
                SieveVerdict(
                    hypothesis_id=r.hypothesis_id,
                    description=r.description,
                    discovery_p=r.discovery_p,
                    bh_q_value=0.0,
                    passed_phase1_fdr=True,
                    holdout_p=r.holdout_p,
                    passed_phase2_bonferroni=True,
                    classification="PROVED_THEOREM",
                )
            )
            continue
        q = q_by_idx[idx]
        p1 = q <= fdr_alpha
        p2 = p1 and (r.holdout_p is not None) and (r.holdout_p <= bonf_threshold)
        verdicts.append(
            SieveVerdict(
                hypothesis_id=r.hypothesis_id,
                description=r.description,
                discovery_p=r.discovery_p,
                bh_q_value=q,
                passed_phase1_fdr=p1,
                holdout_p=r.holdout_p,
                passed_phase2_bonferroni=p2,
                classification="CONFIRMED_SIGNAL" if p2 else "STATISTICAL_NOISE",
            )
        )

    canonical = json.dumps(
        [asdict(v) for v in verdicts], sort_keys=True, separators=(",", ":")
    ).encode("utf-8")
    digest = hashlib.sha256(b"ceexp:fdr_sieve:v1:" + canonical).hexdigest()
    return verdicts, digest
