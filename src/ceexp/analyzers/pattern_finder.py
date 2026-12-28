"""Automated pattern detector for CF peaks, radical plateaus, and Engel runs."""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass

from ceexp import _backend
from ceexp._backend import U64_MAX
from ceexp.operators._batches import BUFFERS, readable
from ceexp.operators.arithmetic import RAD_NATIVE_MIN

__all__ = [
    "PatternFindings",
    "detect_patterns",
]

# The Rust kernels of ceexp-core (contract version 14) compute the radicals of the ints
# in [1, 2**64 - 1] of a list, tuple or range, up to _RADICAL_WINDOW elements per call,
# and skip the ints below 1; long windows run on the thread pool. They take the elements
# of an array or a memoryview of integers as lists of that length. A window stops before
# any other element, which the Python loop takes, so a list changed by the Python code
# of such an element is read as the loop reads it. Other iterables are read one term at
# a time, and each int from RAD_NATIVE_MIN on goes to the kernel of rad. Under
# RADICALS_NATIVE_MIN elements the Python loop takes less time than a window (contract
# version 10, Speed).
RADICALS_NATIVE_MIN = 1 << 3
_RADICAL_WINDOW = 1 << 16


@dataclass(frozen=True, slots=True)
class PatternFindings:
    """Detected structural anomalies in a sequence or its certified expansions."""

    cf_peaks: tuple[tuple[int, int], ...]
    rad_plateaus: tuple[tuple[int, int], ...]
    engel_constant_runs: tuple[tuple[int, int], ...]


def _rad(n: int) -> int:
    if _backend._NATIVE is not None and type(n) is int and RAD_NATIVE_MIN <= n <= U64_MAX:
        radical: int | None = _backend.call_native("rad", n)
        if radical is not None:
            return radical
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


def _radicals(seq: Iterable[int]) -> list[int]:
    """``[_rad(a) for a in seq if a >= 1]``, from the Rust kernels a window at a time."""
    if not readable(seq, RADICALS_NATIVE_MIN):
        return [_rad(a) for a in seq if a >= 1]
    rads: list[int] = []
    if type(seq) in BUFFERS:
        for start in range(0, len(seq), _RADICAL_WINDOW):
            rads += _radicals(seq[start : start + _RADICAL_WINDOW].tolist())  # type: ignore[attr-defined]
        return rads
    index = 0
    # len(seq) is read at every step, as the iterator of a list reads it: the Python code
    # of an element that the kernel does not take may change the list.
    while index < len(seq):
        found: tuple[list[int], int] | None = _backend.call_native(
            "pattern_radicals", seq, index, _RADICAL_WINDOW
        )
        if found is None:
            break  # the kernel refused the sequence: Python reads the rest
        window, read = found
        rads.extend(window)
        index += read
        if read < _RADICAL_WINDOW and index < len(seq):
            # The window stopped before an element that is not an int, or an int past
            # 2**64 - 1.
            a = seq[index]
            index += 1
            if a >= 1:
                rads.append(_rad(a))
    while index < len(seq):
        a = seq[index]
        index += 1
        if a >= 1:
            rads.append(_rad(a))
    return rads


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
        rad_plateaus = _find_runs(_radicals(seq), min_plateau_len)

    engel_runs: tuple[tuple[int, int], ...] = ()
    if engel_terms is not None:
        engel_runs = _find_runs(engel_terms, min_plateau_len)

    return PatternFindings(
        cf_peaks=cf_peaks,
        rad_plateaus=rad_plateaus,
        engel_constant_runs=engel_runs,
    )
