"""Reproduce and verify the real-world interval-certification applications in the JOSS paper.

Application 1 (Polyphase audio resampling, 44.1 -> 48 kHz, max denominator 160):
    Demonstrates ``ceexp``'s custom ``interval_certifier`` API by certifying the
    unique optimal rational approximation p/q (1 <= q <= 160) across both:
    - a single-ratio relative tolerance interval [r(1 - eps), r(1 + eps)] around
      r = 48000/44100 = 160/147 (threshold 3125/113 ~ 27.654867 ppm), and
    - a two-clock independent tolerance interval [r(1 - p)/(1 + p), r(1 + p)/(1 - p)]
      when source and sink clocks each drift independently by +/-p (threshold
      10^6/72321 ~ 13.827242 ppm per clock).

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


def _best_rational_approx(x: Fraction, max_den: int) -> Fraction | None:
    """Return the unique closest rational ``p/q`` (``1 <= q <= max_den``) to ``x``.

    Uses ``Fraction.limit_denominator`` (O(log x.denominator)) to locate a closest
    Farey fraction in O(log x.denominator) time and verifies uniqueness against its
    immediate Farey neighbors via ``_farey_neighbors`` (O(log cand.denominator)),
    returning ``None`` when ``x`` lies on an exact midpoint tie.
    """
    if max_den < 1:
        raise ValueError(f"max_den must be >= 1, got {max_den}")
    if x < 0:
        raise ValueError(f"x must be >= 0, got {x}")

    cand = x.limit_denominator(max_den)
    c_left, c_right = _farey_neighbors(cand, max_den)
    if c_left is not None and x == (c_left + cand) / 2:
        return None
    if x == (cand + c_right) / 2:
        return None
    return cand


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

        cand = _best_rational_approx(lo, max_den)
        if cand is None:
            return []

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


def _certify_audio_interval(
    certifier: Callable[[Fraction, Fraction, int | None], list[int]],
    lo: Fraction,
    hi: Fraction,
) -> dict[str, Any]:
    """Certify, JSON-roundtrip, and verify a single rational interval ``[lo, hi]``."""
    cert = certify_rational_interval(None, lo, hi, interval_certifier=certifier)
    restored = ExpansionCertificate.from_json(cert.to_json())
    ver = verify_certificate(restored, interval_certifier=certifier)
    cert_lo = certify_rational_interval(None, lo, lo, interval_certifier=certifier)
    cert_hi = certify_rational_interval(None, hi, hi, interval_certifier=certifier)
    return {
        "terms": cert.terms,
        "guarantee_level": cert.guarantee_level,
        "verified": ver.ok,
        "verify_status": ver.status,
        "lo_terms": cert_lo.terms,
        "hi_terms": cert_hi.terms,
    }


def _single_ratio_bounds(target: Fraction, eps: Fraction) -> tuple[Fraction, Fraction]:
    """Return ``[r(1 - eps), r(1 + eps)]`` for a single-ratio tolerance ``eps``."""
    return target * (1 - eps), target * (1 + eps)


def _two_clock_bounds(target: Fraction, p: Fraction) -> tuple[Fraction, Fraction]:
    """Return ``[r(1 - p)/(1 + p), r(1 + p)/(1 - p)]`` for independent per-clock drift ``p``."""
    return target * (1 - p) / (1 + p), target * (1 + p) / (1 - p)


def run_audio_resampling() -> dict[str, Any]:
    """Reproduce the 44.1 -> 48 kHz polyphase resampling tolerance certifications."""
    certifier = make_best_rational_certifier(MAX_RESAMPLE_DEN)
    c_left, c_right = _farey_neighbors(RESAMPLE_RATIO, MAX_RESAMPLE_DEN)
    assert c_left is not None

    eps_left = (RESAMPLE_RATIO - (c_left + RESAMPLE_RATIO) / 2) / RESAMPLE_RATIO
    eps_right = ((RESAMPLE_RATIO + c_right) / 2 - RESAMPLE_RATIO) / RESAMPLE_RATIO
    eps_threshold = min(eps_left, eps_right)
    ppm_threshold = eps_threshold * 1_000_000

    # Independent two-clock model: r(1 - p)/(1 + p) > m_L and r(1 + p)/(1 - p) < m_R
    # yield p < eps_L / (2 - eps_L) on the left and p < eps_R / (2 + eps_R) on the right.
    two_clock_p_threshold = min(
        eps_left / (2 - eps_left),
        eps_right / (2 + eps_right),
    )
    two_clock_ppm_threshold = two_clock_p_threshold * 1_000_000

    ppm_cases = (5, 20, 50)
    ppm_results: dict[int, dict[str, Any]] = {}
    two_clock_results: dict[int, dict[str, Any]] = {}
    for ppm in ppm_cases:
        tol = Fraction(ppm, 1_000_000)
        lo_sr, hi_sr = _single_ratio_bounds(RESAMPLE_RATIO, tol)
        ppm_results[ppm] = _certify_audio_interval(certifier, lo_sr, hi_sr)
        lo_tc, hi_tc = _two_clock_bounds(RESAMPLE_RATIO, tol)
        two_clock_results[ppm] = _certify_audio_interval(certifier, lo_tc, hi_tc)

    # Verify exact threshold behavior just below and at both thresholds.
    delta = Fraction(1, 10**12)
    cert_below = certify_rational_interval(
        None,
        *_single_ratio_bounds(RESAMPLE_RATIO, eps_threshold - delta),
        interval_certifier=certifier,
    )
    cert_at = certify_rational_interval(
        None,
        *_single_ratio_bounds(RESAMPLE_RATIO, eps_threshold),
        interval_certifier=certifier,
    )
    tc_below = certify_rational_interval(
        None,
        *_two_clock_bounds(RESAMPLE_RATIO, two_clock_p_threshold - delta),
        interval_certifier=certifier,
    )
    tc_at = certify_rational_interval(
        None,
        *_two_clock_bounds(RESAMPLE_RATIO, two_clock_p_threshold),
        interval_certifier=certifier,
    )

    # Verify exact midpoint tie handling across small, application, and Q=16,000 scales.
    c_left_16k, c_right_16k = _farey_neighbors(RESAMPLE_RATIO, 16_000)
    assert c_left_16k is not None
    certifier_16k = make_best_rational_certifier(16_000)
    tie_checks = {
        "max_den_1_half": _best_rational_approx(Fraction(1, 2), 1) is None,
        "max_den_1_three_halves": _best_rational_approx(Fraction(3, 2), 1) is None,
        "max_den_160_left_mid": _best_rational_approx((c_left + RESAMPLE_RATIO) / 2, MAX_RESAMPLE_DEN) is None,
        "max_den_160_right_mid": _best_rational_approx((RESAMPLE_RATIO + c_right) / 2, MAX_RESAMPLE_DEN) is None,
        "max_den_160_left_mid_cert": certify_rational_interval(
            None,
            (c_left + RESAMPLE_RATIO) / 2,
            (c_left + RESAMPLE_RATIO) / 2,
            interval_certifier=certifier,
        ).terms
        == (),
        "max_den_16000_exact": _best_rational_approx(RESAMPLE_RATIO, 16_000) == RESAMPLE_RATIO,
        "max_den_16000_left_mid": _best_rational_approx((c_left_16k + RESAMPLE_RATIO) / 2, 16_000) is None,
        "max_den_16000_right_mid": _best_rational_approx((RESAMPLE_RATIO + c_right_16k) / 2, 16_000) is None,
        "max_den_16000_cert_target": certifier_16k(RESAMPLE_RATIO, RESAMPLE_RATIO, None) == [160, 147],
        "max_den_16000_cert_right_mid": certifier_16k(
            (RESAMPLE_RATIO + c_right_16k) / 2,
            (RESAMPLE_RATIO + c_right_16k) / 2,
            None,
        )
        == [],
    }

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
        "two_clock_p_threshold": two_clock_p_threshold,
        "two_clock_ppm_threshold": two_clock_ppm_threshold,
        "two_clock_results": two_clock_results,
        "two_clock_below_threshold_terms": tc_below.terms,
        "two_clock_at_threshold_terms": tc_at.terms,
        "tie_checks": tie_checks,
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


def _check_audio_case(
    errors: list[str],
    label: str,
    res: dict[str, Any],
    expected_terms: tuple[int, ...],
    expected_lo_terms: tuple[int, ...],
    expected_hi_terms: tuple[int, ...],
) -> None:
    """Validate one audio tolerance case against deterministic expected outputs."""
    if (
        res["terms"] != expected_terms
        or res["lo_terms"] != expected_lo_terms
        or res["hi_terms"] != expected_hi_terms
        or not res["verified"]
        or res["guarantee_level"] != GUARANTEE_CUSTOM_CERTIFIER
    ):
        errors.append(f"{label} check failed: {res}")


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
        errors.append(f"unexpected single-ratio ppm threshold: {audio['ppm_threshold']} != 3125/113")
    if audio["two_clock_ppm_threshold"] != Fraction(1_000_000, 72_321):
        errors.append(
            f"unexpected two-clock ppm threshold: {audio['two_clock_ppm_threshold']} != 1000000/72321"
        )

    single_expected: tuple[tuple[int, tuple[int, ...], tuple[int, ...], tuple[int, ...]], ...] = (
        (5, (160, 147), (160, 147), (160, 147)),
        (20, (160, 147), (160, 147), (160, 147)),
        (50, (), (160, 147), (123, 113)),
    )
    for ppm, exp_terms, exp_lo, exp_hi in single_expected:
        _check_audio_case(
            errors, f"single-ratio +/-{ppm} ppm", audio["ppm_results"][ppm], exp_terms, exp_lo, exp_hi
        )

    two_clock_expected: tuple[tuple[int, tuple[int, ...], tuple[int, ...], tuple[int, ...]], ...] = (
        (5, (160, 147), (160, 147), (160, 147)),
        (20, (), (160, 147), (123, 113)),
        (50, (), (37, 34), (123, 113)),
    )
    for ppm, exp_terms, exp_lo, exp_hi in two_clock_expected:
        _check_audio_case(
            errors, f"two-clock +/-{ppm} ppm", audio["two_clock_results"][ppm], exp_terms, exp_lo, exp_hi
        )

    if audio["below_threshold_terms"] != (160, 147):
        errors.append(f"single-ratio below threshold check failed: {audio['below_threshold_terms']}")
    if audio["at_threshold_terms"] != ():
        errors.append(f"single-ratio at threshold boundary tie check failed: {audio['at_threshold_terms']}")
    if audio["two_clock_below_threshold_terms"] != (160, 147):
        errors.append(f"two-clock below threshold check failed: {audio['two_clock_below_threshold_terms']}")
    if audio["two_clock_at_threshold_terms"] != ():
        errors.append(f"two-clock at threshold boundary tie check failed: {audio['two_clock_at_threshold_terms']}")

    for name, passed in audio["tie_checks"].items():
        if not passed:
            errors.append(f"exact midpoint tie check failed: {name}")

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
    print(f"Single-ratio model [r(1-eps), r(1+eps)] threshold: {ppm_exact} ppm (~{float(ppm_exact):.6f} ppm)")
    for ppm in (5, 20, 50):
        r = audio["ppm_results"][ppm]
        print(
            f"  +/-{ppm} ppm: certified={r['terms']} | lo={r['lo_terms']} | hi={r['hi_terms']} | "
            f"guarantee_level={r['guarantee_level']} | verify={r['verify_status']}"
        )
    print(
        f"  Threshold check: strictly below -> {audio['below_threshold_terms']}, "
        f"at exact tie -> {audio['at_threshold_terms']}"
    )

    tc_ppm_exact = audio["two_clock_ppm_threshold"]
    print(
        "Two-clock independent model [r(1-p)/(1+p), r(1+p)/(1-p)] threshold: "
        f"{tc_ppm_exact} ppm (~{float(tc_ppm_exact):.6f} ppm per clock)"
    )
    for ppm in (5, 20, 50):
        r = audio["two_clock_results"][ppm]
        print(
            f"  +/-{ppm} ppm/clock: certified={r['terms']} | lo={r['lo_terms']} | hi={r['hi_terms']} | "
            f"guarantee_level={r['guarantee_level']} | verify={r['verify_status']}"
        )
    print(
        f"  Threshold check: strictly below -> {audio['two_clock_below_threshold_terms']}, "
        f"at exact tie -> {audio['two_clock_at_threshold_terms']}"
    )
    print(f"  Exact tie checks passed: {sum(audio['tie_checks'].values())}/{len(audio['tie_checks'])}")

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
