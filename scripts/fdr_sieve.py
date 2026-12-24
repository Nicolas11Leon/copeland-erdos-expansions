"""Two-phase anti-mirage statistical sieve (Benjamini-Hochberg FDR + Bonferroni holdout).

Used in scientific discovery campaigns (B5.1, #363) to prevent look-elsewhere / multiple-testing
false positives by enforcing strict separation between:

- ``PROVED_THEOREM``: deterministic mathematical identity accompanied by an explicit ``proof_ref``.
- ``CONFIRMED_SIGNAL``: survives Phase 1 (Benjamini-Hochberg FDR) AND Phase 2 (Bonferroni
  on a strictly disjoint holdout domain).
- ``PENDING_HOLDOUT``: survives Phase 1 (Benjamini-Hochberg FDR) with no holdout evaluation yet
  (``holdout_p is None``), separated from rejected noise.
- ``STATISTICAL_NOISE``: fails Phase 1 FDR or fails Phase 2 holdout replication.

All threshold comparisons (``m * p_(i) <= i * fdr_alpha`` and ``s * p_h <= holdout_alpha``)
are evaluated in exact rational arithmetic (``fractions.Fraction`` via ``as_integer_ratio()``)
and serialized with exact ``"num/den"`` strings so decisions are 100 % auditable and
reproducible after JSON serialization. Pure Python ``stdlib`` only.
"""

from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Sequence
from dataclasses import dataclass, fields
from fractions import Fraction

SIEVE_SCHEMA_VERSION = 2


@dataclass(frozen=True)
class HypothesisRecord:
    """Single hypothesis evaluated across discovery (Phase 1) and holdout (Phase 2)."""

    hypothesis_id: str
    description: str
    discovery_p: float | Fraction
    holdout_p: float | Fraction | None = None
    deterministic_proof: bool = False
    proof_ref: str | None = None


@dataclass(frozen=True)
class SieveVerdict:
    """Classification output for a single hypothesis with exact rational traceability."""

    hypothesis_id: str
    description: str
    discovery_p: float
    discovery_p_exact: str
    bh_q_value: float
    bh_q_exact: str
    passed_phase1_fdr: bool
    holdout_p: float | None
    holdout_p_exact: str | None
    passed_phase2_bonferroni: bool
    classification: str  # PROVED_THEOREM | CONFIRMED_SIGNAL | PENDING_HOLDOUT | STATISTICAL_NOISE
    proof_ref: str | None = None


# The field names of a verdict, in their order. The payload and the verifier read the fields of a
# verdict by name (#447): dataclasses.asdict builds a tuple of the fields of every verdict and
# walks them to copy containers that a verdict does not hold, and vars() would attach a
# materialized __dict__ to every verdict, which the caller keeps.
_VERDICT_FIELDS = tuple(f.name for f in fields(SieveVerdict))


def two_sided_z_pvalue(z_score: float) -> float:
    """Two-sided normal p-value evaluated via ``math.erfc`` (floating-point approximation).

    Exact rational arithmetic in ``run_two_phase_sieve`` applies to the multiple-testing
    threshold comparisons on the supplied probabilities, not to the normal approximation itself.
    """
    return math.erfc(abs(z_score) / math.sqrt(2.0))


def _format_fraction(f: Fraction) -> str:
    return f"{f.numerator}/{f.denominator}"


def _parse_fraction_str(raw: str) -> Fraction:
    if type(raw) is not str:
        raise ValueError(f"invalid exact rational string: {raw!r}")
    parts = raw.split("/")
    if len(parts) != 2:
        raise ValueError(f"invalid exact rational string: {raw!r}")
    num = int(parts[0])
    den = int(parts[1])
    if den <= 0:
        raise ValueError(f"non-positive denominator in exact rational string: {raw!r}")
    return Fraction(num, den)


def _to_exact_prob(value: float | Fraction, name: str, *, allow_zero: bool = True) -> Fraction:
    # The exact types float and Fraction first, without the isinstance checks against the numbers
    # ABCs that comparisons of fractions make (#447). A float is compared with 0.0 and 1.0, which
    # is exact (Fraction(value), which spares a gcd, raised the peak RSS of 40,000 records); a
    # Fraction has a positive denominator, so 0 <= n/d <= 1 is 0 <= n <= d. Values and errors are
    # those of the general path, which subclasses take.
    if type(value) is float:
        if not math.isfinite(value):
            raise ValueError(f"{name} must be finite, got {value!r}")
        inside = (value >= 0.0 if allow_zero else value > 0.0) and value <= 1.0
        frac = Fraction(*value.as_integer_ratio())
    elif type(value) is Fraction:
        num = value.numerator
        inside = (num >= 0 if allow_zero else num > 0) and num <= value.denominator
        frac = value
    else:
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
        inside = ((frac >= 0) if allow_zero else (frac > 0)) and frac <= 1
    if not inside:
        bound = "[0, 1]" if allow_zero else "(0, 1]"
        raise ValueError(f"{name} out of {bound}: {value!r}")
    return frac


def _benjamini_hochberg_exact(p_values: Sequence[Fraction]) -> list[Fraction]:
    """Exact rational Benjamini-Hochberg adjusted q-values in original index order."""
    m = len(p_values)
    if m == 0:
        return []
    # The indices in the order of their p-values, ties in index order, by a stable sort on
    # (float(p), p): rounding to float is monotone, so the floats order every pair they tell apart
    # and the exact values decide only between equal floats, which spares most comparisons of
    # fractions (#447).
    approx = [float(p) for p in p_values]
    order = sorted(range(m), key=lambda i: (approx[i], p_values[i]))
    out: list[Fraction] = [Fraction(0)] * m
    running_min = Fraction(1, 1)
    run_num, run_den = 1, 1
    for rank in range(m, 0, -1):
        idx = order[rank - 1]
        p = p_values[idx]
        # q = min(running_min, p * m / rank), compared on integers (both denominators are
        # positive); the Fraction, one gcd, is built only for a new minimum (#447).
        num, den = p.numerator * m, p.denominator * rank
        if num * run_den < run_num * den:
            running_min = Fraction(num, den)
            run_num, run_den = running_min.numerator, running_min.denominator
        out[idx] = running_min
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

    Deterministic theorems (``deterministic_proof=True``) must carry a non-empty
    ``proof_ref`` and are excluded from the empirical multiple-testing family so they
    never contaminate Benjamini-Hochberg ranks or ``m``.
    """
    alpha_fdr = _to_exact_prob(fdr_alpha, "fdr_alpha", allow_zero=False)
    alpha_holdout = _to_exact_prob(holdout_alpha, "holdout_alpha", allow_zero=False)

    empirical_indices: list[int] = []
    empirical_pvals: list[Fraction] = []
    exact_disc: list[Fraction] = []
    exact_holdouts: list[Fraction | None] = []

    seen_ids: set[str] = set()
    for idx, r in enumerate(records):
        if type(r.hypothesis_id) is not str or not r.hypothesis_id.strip():
            raise ValueError(f"records[{idx}].hypothesis_id must be a non-empty str")
        if r.hypothesis_id in seen_ids:
            raise ValueError(f"duplicate hypothesis_id: {r.hypothesis_id!r}")
        seen_ids.add(r.hypothesis_id)
        if type(r.deterministic_proof) is not bool:
            raise ValueError(
                f"{r.hypothesis_id}.deterministic_proof must be an exact bool, "
                f"got {r.deterministic_proof!r}"
            )
        if r.deterministic_proof and (type(r.proof_ref) is not str or not r.proof_ref.strip()):
            raise ValueError(
                f"{r.hypothesis_id}: deterministic_proof=True requires a non-empty proof_ref"
            )
        p_disc = _to_exact_prob(r.discovery_p, f"{r.hypothesis_id}.discovery_p")
        p_hold = (
            None
            if r.holdout_p is None
            else _to_exact_prob(r.holdout_p, f"{r.hypothesis_id}.holdout_p")
        )
        exact_disc.append(p_disc)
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
        p_disc = exact_disc[idx]
        p_hold = exact_holdouts[idx]
        if r.deterministic_proof:
            verdicts.append(
                SieveVerdict(
                    hypothesis_id=r.hypothesis_id,
                    description=r.description,
                    discovery_p=float(p_disc),
                    discovery_p_exact=_format_fraction(p_disc),
                    bh_q_value=0.0,
                    bh_q_exact="0/1",
                    passed_phase1_fdr=True,
                    holdout_p=None if p_hold is None else float(p_hold),
                    holdout_p_exact=None if p_hold is None else _format_fraction(p_hold),
                    passed_phase2_bonferroni=True,
                    classification="PROVED_THEOREM",
                    proof_ref=r.proof_ref,
                )
            )
            continue
        q = q_by_idx[idx]
        p1 = q <= alpha_fdr
        if not p1:
            p2 = False
            label = "STATISTICAL_NOISE"
        elif p_hold is None:
            p2 = False
            label = "PENDING_HOLDOUT"
        else:
            # Exact rational Bonferroni comparison: s * p_h <= alpha_holdout.
            p2 = p_hold * bonf_denom <= alpha_holdout
            label = "CONFIRMED_SIGNAL" if p2 else "STATISTICAL_NOISE"
        verdicts.append(
            SieveVerdict(
                hypothesis_id=r.hypothesis_id,
                description=r.description,
                discovery_p=float(p_disc),
                discovery_p_exact=_format_fraction(p_disc),
                bh_q_value=float(q),
                bh_q_exact=_format_fraction(q),
                passed_phase1_fdr=p1,
                holdout_p=None if p_hold is None else float(p_hold),
                holdout_p_exact=None if p_hold is None else _format_fraction(p_hold),
                passed_phase2_bonferroni=p2,
                classification=label,
                proof_ref=None,
            )
        )

    payload = {
        "schema_version": SIEVE_SCHEMA_VERSION,
        "fdr_alpha_exact": _format_fraction(alpha_fdr),
        "holdout_alpha_exact": _format_fraction(alpha_holdout),
        "empirical_family_size": len(empirical_pvals),
        "phase1_survivors": phase1_survivors,
        "verdicts": [{name: getattr(v, name) for name in _VERDICT_FIELDS} for v in verdicts],
    }
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    digest = hashlib.sha256(b"ceexp:fdr_sieve:v2:" + canonical).hexdigest()
    return verdicts, digest


_REQUIRED_VERDICT_KEYS = frozenset(
    {
        "hypothesis_id",
        "description",
        "discovery_p",
        "discovery_p_exact",
        "bh_q_value",
        "bh_q_exact",
        "passed_phase1_fdr",
        "holdout_p",
        "holdout_p_exact",
        "passed_phase2_bonferroni",
        "classification",
        "proof_ref",
    }
)


def verify_serialized_verdicts(
    verdicts_data: Sequence[dict[str, object]],
    *,
    fdr_alpha_exact: str,
    holdout_alpha_exact: str,
    expected_digest: str | None = None,
    expected_records: Sequence[HypothesisRecord] | None = None,
) -> bool:
    """Recompute every decision from exact serialized rationals with strict type checks.

    Verifies exact Python types (rejecting ``1`` in place of ``True``), mandatory keys,
    unique hypothesis IDs, optional external hypothesis registry agreement
    (``expected_records``), and optional canonical SHA-256 digest match (``expected_digest``).
    Note: arithmetic verification proves internal sieve consistency, not the validity of an
    external mathematical proof cited by ``proof_ref``.
    """
    if type(fdr_alpha_exact) is not str or type(holdout_alpha_exact) is not str:
        return False
    try:
        alpha_fdr = _parse_fraction_str(fdr_alpha_exact)
        alpha_holdout = _parse_fraction_str(holdout_alpha_exact)
    except ValueError:
        return False

    if expected_records is not None and len(expected_records) != len(verdicts_data):
        return False

    seen_ids: set[str] = set()
    rebuilt: list[HypothesisRecord] = []
    for idx, row in enumerate(verdicts_data):
        if type(row) is not dict or set(row.keys()) != _REQUIRED_VERDICT_KEYS:
            return False
        hid = row["hypothesis_id"]
        desc = row["description"]
        dp_f = row["discovery_p"]
        dp_s = row["discovery_p_exact"]
        q_f = row["bh_q_value"]
        q_s = row["bh_q_exact"]
        p1_b = row["passed_phase1_fdr"]
        hp_f = row["holdout_p"]
        hp_s = row["holdout_p_exact"]
        p2_b = row["passed_phase2_bonferroni"]
        cls = row["classification"]
        pref = row["proof_ref"]

        if (
            type(hid) is not str
            or not hid.strip()
            or hid in seen_ids
            or type(desc) is not str
            or type(dp_f) is not float
            or type(dp_s) is not str
            or type(q_f) is not float
            or type(q_s) is not str
            or type(p1_b) is not bool
            or (hp_f is not None and type(hp_f) is not float)
            or (hp_s is not None and type(hp_s) is not str)
            or type(p2_b) is not bool
            or type(cls) is not str
            or (pref is not None and type(pref) is not str)
        ):
            return False
        seen_ids.add(hid)

        if expected_records is not None:
            ref_rec = expected_records[idx]
            if (
                hid != ref_rec.hypothesis_id
                or desc != ref_rec.description
                or pref != ref_rec.proof_ref
            ):
                return False
            is_thm = ref_rec.deterministic_proof
        else:
            is_thm = cls == "PROVED_THEOREM"

        try:
            dp_exact = _parse_fraction_str(dp_s)
            hp_exact = None if hp_s is None else _parse_fraction_str(hp_s)
        except ValueError:
            return False

        rebuilt.append(
            HypothesisRecord(
                hypothesis_id=hid,
                description=desc,
                discovery_p=dp_exact,
                holdout_p=hp_exact,
                deterministic_proof=is_thm,
                proof_ref=pref,
            )
        )

    try:
        recomputed, recomputed_digest = run_two_phase_sieve(
            rebuilt, fdr_alpha=alpha_fdr, holdout_alpha=alpha_holdout
        )
        if expected_records is not None:
            ref_verdicts, ref_digest = run_two_phase_sieve(
                expected_records, fdr_alpha=alpha_fdr, holdout_alpha=alpha_holdout
            )
            if recomputed != ref_verdicts or recomputed_digest != ref_digest:
                return False
    except ValueError:
        return False

    if expected_digest is not None and (
        type(expected_digest) is not str or recomputed_digest != expected_digest
    ):
        return False

    for expected, actual in zip(verdicts_data, recomputed, strict=True):
        for key in _VERDICT_FIELDS:
            act_val = getattr(actual, key)
            exp_val = expected[key]
            if type(act_val) is not type(exp_val) or act_val != exp_val:
                return False
    return True
