"""Automated pattern detector for CF peaks, radical plateaus, and Engel runs."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

__all__ = [
    "PatternFindings",
    "detect_patterns",
]


@dataclass(frozen=True, slots=True)
class PatternFindings:
    """Detected structural anomalies in a sequence or its certified expansions."""

    cf_peaks: tuple[tuple[int, int], ...]
    rad_plateaus: tuple[tuple[int, int], ...]
    engel_constant_runs: tuple[tuple[int, int], ...]


def _rad(n: int) -> int:
    res = 1
    rem = n
    if rem % 2 == 0:
        res *= 2
        while rem % 2 == 0:
            rem //= 2
    d = 3
    while d * d <= rem:
        if rem % d == 0:
            res *= d
            while rem % d == 0:
                rem //= d
        d += 2
    if rem > 1:
        res *= rem
    return res


def _find_runs(values: Sequence[int], min_len: int) -> tuple[tuple[int, int], ...]:
    if not values:
        return ()
    out: list[tuple[int, int]] = []
    cur = values[0]
    run_len = 1
    for v in values[1:]:
        if v == cur:
            run_len += 1
        else:
            if run_len >= min_len:
                out.append((cur, run_len))
            cur = v
            run_len = 1
    if run_len >= min_len:
        out.append((cur, run_len))
    return tuple(out)


def detect_patterns(
    seq: Sequence[int] | None = None,
    *,
    cf_terms: Sequence[int] | None = None,
    engel_terms: Sequence[int] | None = None,
    cf_peak_threshold: int = 50,
    min_plateau_len: int = 3,
) -> PatternFindings:
    """Detect giant CF partial quotients, radical plateaus, and constant Engel runs."""
    cf_peaks: tuple[tuple[int, int], ...] = ()
    if cf_terms is not None:
        cf_peaks = tuple(
            (idx, val) for idx, val in enumerate(cf_terms) if val >= cf_peak_threshold
        )

    rad_plateaus: tuple[tuple[int, int], ...] = ()
    if seq is not None:
        rads = [_rad(a) for a in seq if a >= 1]
        rad_plateaus = _find_runs(rads, min_plateau_len)

    engel_runs: tuple[tuple[int, int], ...] = ()
    if engel_terms is not None:
        engel_runs = _find_runs(engel_terms, min_plateau_len)

    return PatternFindings(
        cf_peaks=cf_peaks,
        rad_plateaus=rad_plateaus,
        engel_constant_runs=engel_runs,
    )
