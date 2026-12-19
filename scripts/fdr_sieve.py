"""Two-phase anti-mirage statistical sieve (Benjamini-Hochberg FDR + Bonferroni holdout).

Used in scientific discovery campaigns (B5.1, #363) to prevent look-elsewhere / multiple-testing
false positives by enforcing strict separation between:

- ``PROVED_THEOREM``: exact deterministic algebraic/analytic identity (no statistical test).
- ``CONFIRMED_SIGNAL``: survives Phase 1 (Benjamini-Hochberg FDR) AND Phase 2 (Bonferroni
  on a strictly disjoint holdout domain).
- ``STATISTICAL_NOISE``: fails Phase 1 FDR or fails Phase 2 holdout replication.

All threshold comparisons (``m * p_(i) <= i * fdr_alpha`` and ``s * p_h <= holdout_alpha``)
are evaluated in exact rational arithmetic (``fractions.Fraction`` via ``as_integer_ratio()``)
to eliminate IEEE-754 rounding false negatives and false positives. Pure Python ``stdlib`` only.
"""

from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Sequence
from dataclasses import asdict, dataclass
from fractions import Fraction


@dataclass(frozen=True)
class HypothesisRecord:
    """Single hypothesis evaluated across discovery (Phase 1) and holdout (Phase 2)."""

    hypothesis_id: str
    description: str
    discovery_p: float | Fraction
    holdout_p: float | Fraction | None = None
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


def _to_exact_prob(value: float | Fraction, name: str, *, allow_zero: bool = True) -> Fraction:
    if isinstance(value, bool):
        raise ValueError(f"{name} must not be a bool, got {value!r}")
    if isinstance(value, Fraction):
        frac = value
    elif isinstance(value, int):
        frac = Fraction(value, 1)
    elif isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError(f"{name} must be finite, got {value!r}")
        frac = Fraction(*value.as_integer_ratio())
    else:
        raise ValueError(f"{name} must be a real number or Fraction, got {value!r}")
    low_ok = (frac >= 0) if allow_zero else (frac > 0)
    if not (low_ok and frac <= 1):
        bound = "[0, 1]" if allow_zero else "(0, 1]"
        raise ValueError(f"{name} out of {bound}: {value!r}")
    return frac


def _benjamini_hochberg_exact(p_values: Sequence[Fraction]) -> list[Fraction]:
    """Exact rational Benjamini-Hochberg adjusted q-values in original index order."""
    m = len(p_values)
    if m == 0:
        return []
    indexed = sorted(enumerate(p_values), key=lambda kv: kv[1])
    q_sorted: list[Fraction] = [Fraction(0)] * m
    running_min = Fraction(1, 1)
    for rank in range(m, 0, -1):
        _, p = indexed[rank - 1]
        q = min(running_min, p * Fraction(m, rank))
        running_min = q
        q_sorted[rank - 1] = q
    out: list[Fraction] = [Fraction(0)] * m
    for pos, (orig_idx, _) in enumerate(indexed):
        out[orig_idx] = q_sorted[pos]
    return out


def benjamini_hochberg_qvalues(p_values: Sequence[float | Fraction]) -> list[float]:
    """Compute Benjamini-Hochberg FDR-adjusted q-values in original index order."""
    exact_ps = [_to_exact_prob(p, f"p_values[{i}]") for i, p in enumerate(p_values)]
    return [float(q) for q in _benjamini_hochberg_exact(exact_ps)]


def run_two_phase_sieve(
    records: Sequence[HypothesisRecord],
    *,
    fdr_alpha: float | Fraction = 0.05,
    holdout_alpha: float | Fraction = 0.01,
) -> tuple[list[SieveVerdict], str]:
    """Run Phase 1 (BH-FDR) + Phase 2 (Bonferroni holdout) in exact rational arithmetic.

    Deterministic theorems (``deterministic_proof=True``) are excluded from the empirical
    multiple-testing family so they never contaminate Benjamini-Hochberg ranks or ``m``.
    """
    alpha_fdr = _to_exact_prob(fdr_alpha, "fdr_alpha", allow_zero=False)
    alpha_holdout = _to_exact_prob(holdout_alpha, "holdout_alpha", allow_zero=False)

    empirical_indices: list[int] = []
    empirical_pvals: list[Fraction] = []
    exact_holdouts: list[Fraction | None] = []

    for idx, r in enumerate(records):
        if not isinstance(r.deterministic_proof, bool):
            raise ValueError(
                f"{r.hypothesis_id}.deterministic_proof must be an exact bool, "
                f"got {r.deterministic_proof!r}"
            )
        p_disc = _to_exact_prob(r.discovery_p, f"{r.hypothesis_id}.discovery_p")
        p_hold = (
            None
            if r.holdout_p is None
            else _to_exact_prob(r.holdout_p, f"{r.hypothesis_id}.holdout_p")
        )
        exact_holdouts.append(p_hold)
        if not r.deterministic_proof:
            empirical_indices.append(idx)
            empirical_pvals.append(p_disc)

    empirical_qvals = _benjamini_hochberg_exact(empirical_pvals)
    q_by_idx: dict[int, Fraction] = dict(zip(empirical_indices, empirical_qvals, strict=True))

    phase1_survivors = sum(1 for q in empirical_qvals if q <= alpha_fdr)
    bonf_denom = max(1, phase1_survivors)

    verdicts: list[SieveVerdict] = []
    for idx, r in enumerate(records):
        if r.deterministic_proof:
            verdicts.append(
                SieveVerdict(
                    hypothesis_id=r.hypothesis_id,
                    description=r.description,
                    discovery_p=float(r.discovery_p),
                    bh_q_value=0.0,
                    passed_phase1_fdr=True,
                    holdout_p=None if r.holdout_p is None else float(r.holdout_p),
                    passed_phase2_bonferroni=True,
                    classification="PROVED_THEOREM",
                )
            )
            continue
        q = q_by_idx[idx]
        p1 = q <= alpha_fdr
        p_hold = exact_holdouts[idx]
        # Exact rational Bonferroni comparison: s * p_h <= alpha_holdout.
        p2 = p1 and (p_hold is not None) and (p_hold * bonf_denom <= alpha_holdout)
        verdicts.append(
            SieveVerdict(
                hypothesis_id=r.hypothesis_id,
                description=r.description,
                discovery_p=float(r.discovery_p),
                bh_q_value=float(q),
                passed_phase1_fdr=p1,
                holdout_p=None if r.holdout_p is None else float(r.holdout_p),
                passed_phase2_bonferroni=p2,
                classification="CONFIRMED_SIGNAL" if p2 else "STATISTICAL_NOISE",
            )
        )

    canonical = json.dumps(
        [asdict(v) for v in verdicts], sort_keys=True, separators=(",", ":")
    ).encode("utf-8")
    digest = hashlib.sha256(b"ceexp:fdr_sieve:v1:" + canonical).hexdigest()
    return verdicts, digest
