"""Certified expansion seismograph and float64 divergence detector."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
import hashlib
import json
import math

from ceexp.certificate import certify_decimal_maps

# Continued-fraction local-global completeness seismograph (Nicolian completeness seismograph / Sismografo Nicoliano de Completitud).
__all__ = [
    "SeismographReport",
    "analyze_digits_seismograph",
    "detect_float64_engel_divergence",
]


@dataclass(frozen=True, slots=True)
class SeismographReport:
    """Simultaneous certified expansion summary for a decimal digit string."""

    digits_len: int
    engel: tuple[int, ...]
    cf: tuple[int, ...]
    pierce: tuple[int, ...]
    luroth: tuple[int, ...]
    float64_engel_divergence: int | None
    max_cf_term: int
    sha256_summary: str


def detect_float64_engel_divergence(
    digits: str, certified_engel: Sequence[int], *, max_check: int = 32
) -> int | None:
    """Return the 1-based index of the first Engel term where IEEE-754 float64 fails.

    Returns ``None`` if float64 agrees across all checked certified terms.
    """
    if not digits or not certified_engel:
        return None
    x = float("0." + digits[:30])
    limit = min(max_check, len(certified_engel))
    for idx in range(limit):
        if x <= 0.0:
            return idx + 1
        a = math.ceil(1.0 / x)
        if a != certified_engel[idx]:
            return idx + 1
        x = a * x - 1.0
    return None


def analyze_digits_seismograph(
    digits: str,
    *,
    maps: Sequence[str] = ("engel", "continued_fraction", "pierce"),
    max_terms: int | None = None,
    cf_window: int = 12,
) -> SeismographReport:
    """Certify expansions of ``0.<digits>`` and measure float64 failure & CF peaks."""
    if not digits or not digits.isdigit():
        raise ValueError("digits must be a non-empty ASCII decimal digit string")
    certs = certify_decimal_maps(digits, maps=maps, max_terms=max_terms)
    eng = tuple(certs["engel"].terms) if "engel" in certs else ()
    cf = tuple(certs["continued_fraction"].terms) if "continued_fraction" in certs else ()
    prc = tuple(certs["pierce"].terms) if "pierce" in certs else ()
    lur = tuple(certs["luroth"].terms) if "luroth" in certs else ()

    div_idx = detect_float64_engel_divergence(digits, eng) if eng else None
    max_cf = max(cf[:cf_window]) if cf else 0

    payload = json.dumps(
        {
            "digits_len": len(digits),
            "engel": list(eng[:32]),
            "cf": list(cf[:32]),
            "pierce": list(prc[:32]),
            "luroth": list(lur[:32]),
            "float64_engel_divergence": div_idx,
        },
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")
    digest = hashlib.sha256(payload).hexdigest()

    return SeismographReport(
        digits_len=len(digits),
        engel=eng,
        cf=cf,
        pierce=prc,
        luroth=lur,
        float64_engel_divergence=div_idx,
        max_cf_term=max_cf,
        sha256_summary=digest,
    )
