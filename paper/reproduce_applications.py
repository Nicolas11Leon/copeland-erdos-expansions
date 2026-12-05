"""Reproduce and verify the real-world interval-certification applications in the JOSS paper.

Application 1 (Polyphase audio resampling, 44.1 -> 48 kHz, max denominator 160):
    Demonstrates ``ceexp``'s custom ``interval_certifier`` API by certifying the
    unique optimal rational approximation p/q (1 <= q <= 160) across a relative
    clock-tolerance interval [r(1 - eps), r(1 + eps)] around r = 48000/44100 = 160/147.

Application 2 (Metrology, CODATA 2022 1-sigma uncertainty intervals):
    Uses ``ceexp``'s built-in ``continued_fraction`` rational-interval certifier
    (``certify_rational_interval`` + ``verify_certificate``) on the fractional parts
    of 1/alpha and m_p/m_e to certify 6 and 7 total continued-fraction terms including
    a_0 = 0 (5 and 6 partial quotients after the integer part)—guaranteed for every
    real value inside the adopted 1-sigma uncertainty interval—and stop cleanly where
    endpoints diverge.

Usage:
    PYTHONPATH=src python3 paper/reproduce_applications.py
    PYTHONPATH=src python3 paper/reproduce_applications.py --verify
"""

from __future__ import annotations

import argparse
import sys
from collections.abc import Callable, Sequence
from fractions import Fraction
from typing import Any

from ceexp import ExpansionCertificate, certify_rational_interval, verify_certificate
from ceexp.certificate import GUARANTEE_BUILTIN, GUARANTEE_CUSTOM_CERTIFIER

RESAMPLE_RATIO = Fraction(48_000, 44_100)  # 160 / 147
MAX_RESAMPLE_DEN = 160

CODATA_CASES: tuple[tuple[str, str, str, int, tuple[int, ...], tuple[int, int]], ...] = (
    (
        "inverse_fine_structure_constant (1/alpha)",
        "137.035999177",
        "0.000000021",
        137,
        (0, 27, 1, 3, 1, 1),
        (18, 19),
    ),
    (
        "proton_electron_mass_ratio (m_p/m_e)",
        "1836.152673426",
        "0.000000032",
        1836,
        (0, 6, 1, 1, 4, 1, 1),
        (35, 33),
    ),
)


def _farey_neighbors(target: Fraction, max_den: int) -> tuple[Fraction | None, Fraction]:
    """Return immediate Farey neighbors (c_L, c_R) around ``target`` with den <= max_den.

    When ``target.denominator <= max_den``, uses the O(log b) modular inverse
    characterization of adjacent Farey fractions (|p*b - a*q| = 1) instead of
    scanning all denominators 1..max_den.
    """
    a, b = target.numerator, target.denominator
    if b > max_den:
        c_left: Fraction | None = None
        c_right: Fraction | None = None
        for q in range(1, max_den + 1):
            p_lt = (a * q - 1) // b
            if p_lt >= 0:
                cand_lt = Fraction(p_lt, q)
                if c_left is None or cand_lt > c_left:
                    c_left = cand_lt
            p_gt = (a * q) // b + 1
            cand_gt = Fraction(p_gt, q)
            if c_right is None or cand_gt < c_right:
                c_right = cand_gt
        assert c_right is not None
        return c_left, c_right

    if b == 1:
        c_left = None if a == 0 else Fraction(a * max_den - 1, max_den)
        return c_left, Fraction(a * max_den + 1, max_den)

    inv_a = pow(a, -1, b)
    q_l = inv_a + ((max_den - inv_a) // b) * b
    p_l = (a * q_l - 1) // b
    q_r0 = b - inv_a
    q_r = q_r0 + ((max_den - q_r0) // b) * b
    p_r = (a * q_r + 1) // b
    return Fraction(p_l, q_l), Fraction(p_r, q_r)


def make_best_rational_certifier(
    max_den: int,
) -> Callable[[Fraction, Fraction, int | None], list[int]]:
    """Return a custom ``interval_certifier`` certifying unique best rationals (den <= max_den).

    For an interval ``[lo, hi]``, returns ``[p, q]`` if and only if ``p/q`` is the
    strictly unique closest rational with ``1 <= q <= max_den`` for every ``x in [lo, hi]``
    (i.e., ``[lo, hi]`` lies strictly inside the Voronoi cell of ``p/q``), and ``[]``
    whenever ``[lo, hi]`` straddles a midpoint tie or spans multiple Voronoi cells.
    """
    if max_den < 1:
        raise ValueError(f"max_den must be >= 1, got {max_den}")

    def best_rational_interval(
        lo: Fraction, hi: Fraction, max_terms: int | None = None
    ) -> list[int]:
        if max_terms == 0:
            return []
        if lo < 0 or hi < lo:
            raise ValueError(f"invalid interval [{lo}, {hi}]")

        best_dist: Fraction | None = None
        best_cands: set[Fraction] = set()
        for q in range(1, max_den + 1):
            p_floor = (lo.numerator * q) // lo.denominator
            for p in (p_floor, p_floor + 1):
                cand = Fraction(p, q)
                dist = abs(lo - cand)
                if best_dist is None or dist < best_dist:
                    best_dist = dist
                    best_cands = {cand}
                elif dist == best_dist:
                    best_cands.add(cand)

        if len(best_cands) != 1:
            return []

        cand = next(iter(best_cands))
        c_left, c_right = _farey_neighbors(cand, max_den)
        if c_left is not None and lo <= (c_left + cand) / 2:
            return []
        if hi >= (cand + c_right) / 2:
            return []

        out = [cand.numerator, cand.denominator]
        return out if max_terms is None else out[:max_terms]

    best_rational_interval.__name__ = f"best_rational_den_{max_den}"
    return best_rational_interval


def _exact_rational_cf(x: Fraction) -> list[int]:
    """Return the exact finite regular continued fraction of rational ``x >= 0``."""
    out: list[int] = []
    cur = x
    while True:
        q, r = divmod(cur.numerator, cur.denominator)
        out.append(q)
        if r == 0:
            return out
        cur = Fraction(cur.denominator, r)


def run_audio_resampling() -> dict[str, Any]:
    """Reproduce the 44.1 -> 48 kHz polyphase resampling tolerance certification."""
    certifier = make_best_rational_certifier(MAX_RESAMPLE_DEN)
    c_left, c_right = _farey_neighbors(RESAMPLE_RATIO, MAX_RESAMPLE_DEN)
    assert c_left is not None

    eps_left = (RESAMPLE_RATIO - (c_left + RESAMPLE_RATIO) / 2) / RESAMPLE_RATIO
    eps_right = ((RESAMPLE_RATIO + c_right) / 2 - RESAMPLE_RATIO) / RESAMPLE_RATIO
    eps_threshold = min(eps_left, eps_right)
    ppm_threshold = eps_threshold * 1_000_000

    ppm_results: dict[int, dict[str, Any]] = {}
    for ppm in (5, 50):
        eps = Fraction(ppm, 1_000_000)
        lo = RESAMPLE_RATIO * (1 - eps)
        hi = RESAMPLE_RATIO * (1 + eps)
        cert = certify_rational_interval(None, lo, hi, interval_certifier=certifier)
        restored = ExpansionCertificate.from_json(cert.to_json())
        ver = verify_certificate(restored, interval_certifier=certifier)
        cert_lo = certify_rational_interval(None, lo, lo, interval_certifier=certifier)
        cert_hi = certify_rational_interval(None, hi, hi, interval_certifier=certifier)
        ppm_results[ppm] = {
            "terms": cert.terms,
            "guarantee_level": cert.guarantee_level,
            "verified": ver.ok,
            "verify_status": ver.status,
            "lo_terms": cert_lo.terms,
            "hi_terms": cert_hi.terms,
        }

    # Verify exact symmetric threshold behavior just below and at eps_threshold.
    eps_below = eps_threshold - Fraction(1, 10**12)
    cert_below = certify_rational_interval(
        None,
        RESAMPLE_RATIO * (1 - eps_below),
        RESAMPLE_RATIO * (1 + eps_below),
        interval_certifier=certifier,
    )
    cert_at = certify_rational_interval(
        None,
        RESAMPLE_RATIO * (1 - eps_threshold),
        RESAMPLE_RATIO * (1 + eps_threshold),
        interval_certifier=certifier,
    )

    return {
        "target": RESAMPLE_RATIO,
        "max_den": MAX_RESAMPLE_DEN,
        "left_neighbor": c_left,
        "right_neighbor": c_right,
        "eps_threshold": eps_threshold,
        "ppm_threshold": ppm_threshold,
        "ppm_results": ppm_results,
        "below_threshold_terms": cert_below.terms,
        "at_threshold_terms": cert_at.terms,
    }


def run_codata_metrology() -> list[dict[str, Any]]:
    """Reproduce the CODATA 2022 1-sigma continued-fraction interval certifications."""
    results: list[dict[str, Any]] = []
    for label, val_s, unc_s, int_part, _, _ in CODATA_CASES:
        val = Fraction(val_s)
        unc = Fraction(unc_s)
        lo = (val - unc) - int_part
        hi = (val + unc) - int_part
        cert = certify_rational_interval("continued_fraction", lo, hi)
        restored = ExpansionCertificate.from_json(cert.to_json())
        ver = verify_certificate(restored)
        cf_lo = _exact_rational_cf(lo)
        cf_hi = _exact_rational_cf(hi)
        div_idx = len(cert.terms)
        results.append(
            {
                "label": label,
                "value": val_s,
                "uncertainty": unc_s,
                "int_part": int_part,
                "lo": lo,
                "hi": hi,
                "terms": cert.terms,
                "guarantee_level": cert.guarantee_level,
                "verified": ver.ok,
                "verify_status": ver.status,
                "lo_next_term": cf_lo[div_idx],
                "hi_next_term": cf_hi[div_idx],
                "lo_prefix": tuple(cf_lo[:div_idx]),
                "hi_prefix": tuple(cf_hi[:div_idx]),
            }
        )
    return results


def verify_results(audio: dict[str, Any], codata: list[dict[str, Any]]) -> list[str]:
    """Return a list of deterministic verification failures (empty if all checks pass)."""
    errors: list[str] = []

    if audio["target"] != Fraction(160, 147):
        errors.append(f"unexpected target ratio: {audio['target']}")
    if audio["left_neighbor"] != Fraction(37, 34):
        errors.append(f"unexpected left Farey neighbor: {audio['left_neighbor']}")
    if audio["right_neighbor"] != Fraction(123, 113):
        errors.append(f"unexpected right Farey neighbor: {audio['right_neighbor']}")
    if audio["ppm_threshold"] != Fraction(3125, 113):
        errors.append(f"unexpected ppm threshold: {audio['ppm_threshold']} != 3125/113")

    r5 = audio["ppm_results"][5]
    if r5["terms"] != (160, 147) or not r5["verified"] or r5["guarantee_level"] != GUARANTEE_CUSTOM_CERTIFIER:
        errors.append(f"+/-5 ppm check failed: {r5}")

    r50 = audio["ppm_results"][50]
    if (
        r50["terms"] != ()
        or r50["lo_terms"] != (160, 147)
        or r50["hi_terms"] != (123, 113)
        or not r50["verified"]
        or r50["guarantee_level"] != GUARANTEE_CUSTOM_CERTIFIER
    ):
        errors.append(f"+/-50 ppm check failed: {r50}")

    if audio["below_threshold_terms"] != (160, 147):
        errors.append(f"below threshold check failed: {audio['below_threshold_terms']}")
    if audio["at_threshold_terms"] != ():
        errors.append(f"at threshold boundary tie check failed: {audio['at_threshold_terms']}")

    for res, (_, _, _, _, expected_terms, expected_div_pair) in zip(codata, CODATA_CASES, strict=True):
        label = res["label"]
        if res["terms"] != expected_terms:
            errors.append(f"{label}: terms {res['terms']} != {expected_terms}")
        if not res["verified"] or res["guarantee_level"] != GUARANTEE_BUILTIN:
            errors.append(f"{label}: verification failed ({res['verify_status']}, {res['guarantee_level']})")
        if res["lo_prefix"] != expected_terms or res["hi_prefix"] != expected_terms:
            errors.append(f"{label}: endpoint prefix mismatch")
        if (res["lo_next_term"], res["hi_next_term"]) != expected_div_pair:
            errors.append(
                f"{label}: divergence pair {(res['lo_next_term'], res['hi_next_term'])} != {expected_div_pair}"
            )

    return errors


def print_report(audio: dict[str, Any], codata: list[dict[str, Any]]) -> None:
    """Print human-readable summaries for both applications."""
    print("=== Application 1: Polyphase Audio Resampling (44.1 -> 48 kHz, max_den=160) ===")
    print(f"Nominal ratio: {audio['target']} ({float(audio['target']):.9f})")
    print(f"Farey neighbors (q <= 160): left={audio['left_neighbor']}, right={audio['right_neighbor']}")
    ppm_exact = audio["ppm_threshold"]
    print(f"Exact symmetric uniqueness threshold: {ppm_exact} ppm (~{float(ppm_exact):.6f} ppm)")
    for ppm in (5, 50):
        r = audio["ppm_results"][ppm]
        print(
            f"  +/-{ppm} ppm: certified={r['terms']} | lo={r['lo_terms']} | hi={r['hi_terms']} | "
            f"guarantee_level={r['guarantee_level']} | verify={r['verify_status']}"
        )
    print(
        f"  Threshold check: strictly below -> {audio['below_threshold_terms']}, "
        f"at exact tie -> {audio['at_threshold_terms']}"
    )

    print("\n=== Application 2: CODATA 2022 1-sigma Uncertainty Intervals (continued_fraction) ===")
    for res in codata:
        n_total = len(res["terms"])
        n_partial = max(0, n_total - 1)
        print(
            f"  {res['label']}: {res['value']} +/- {res['uncertainty']} "
            f"(frac interval [{res['lo']}, {res['hi']}])"
        )
        print(
            f"    certified ({n_total} total continued-fraction terms including a_0; "
            f"{n_partial} partial quotients after integer part; holds for every real value "
            f"inside the adopted 1-sigma interval): {res['terms']} | "
            f"next endpoint terms diverge: {res['lo_next_term']} vs {res['hi_next_term']} | "
            f"guarantee_level={res['guarantee_level']} | verify={res['verify_status']}"
        )


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Reproduce and verify real-world interval-certification applications for ceexp."
    )
    parser.add_argument(
        "--verify",
        action="store_true",
        help="Verify exact deterministic certification outputs and exit non-zero on mismatch.",
    )
    args = parser.parse_args(argv)

    audio = run_audio_resampling()
    codata = run_codata_metrology()
    print_report(audio, codata)

    if args.verify:
        errors = verify_results(audio, codata)
        if errors:
            print("\nVERIFICATION FAILED:", file=sys.stderr)
            for err in errors:
                print(f"  - {err}", file=sys.stderr)
            return 1
        print("\nVERIFICATION PASSED: exact deterministic match for audio resampling and CODATA 2022 applications.")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
