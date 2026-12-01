"""Independent re-implementations and b-file verification helpers.

Uses isolated ``decimal.localcontext()`` (no global state mutation), exact Horner
reconstructions for Engel, Pierce, and Luroth expansions, and strict OEIS b-file
verification.
"""
from __future__ import annotations

import decimal
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

from .constant import int_to_digits
from .expansions import certified_interval


@dataclass(frozen=True)
class BFileVerification:
    """Result of verifying an OEIS b-file against ``certified_interval``."""

    status: str  # "OK", "PARTIAL", "MISMATCH", "INDEX_ERROR", or "EMPTY"
    ok: bool
    checked: int
    total: int
    mismatch_index: int | None = None
    detail: str = ""


def engel_decimal(digits: str, count: int) -> list[int]:
    """Engel expansion using an isolated local Decimal context."""
    with decimal.localcontext() as ctx:
        ctx.prec = len(digits) + 60
        x = decimal.Decimal("0." + digits)
        out = []
        for _ in range(count):
            a = int((1 / x).to_integral_value(rounding=decimal.ROUND_CEILING))
            out.append(a)
            x = a * x - 1
        return out


def pierce_decimal(digits: str, count: int) -> list[int]:
    """Pierce expansion using an isolated local Decimal context."""
    with decimal.localcontext() as ctx:
        ctx.prec = len(digits) + 60
        x = decimal.Decimal("0." + digits)
        out = []
        for _ in range(count):
            b = int((1 / x).to_integral_value(rounding=decimal.ROUND_FLOOR))
            out.append(b)
            x = 1 - b * x
        return out


def reconstruct(terms: list[int], alternating: bool, n_digits: int) -> str:
    """Leading digits of 1/a1 (1 +- 1/a2 (1 +- ...)), the value encoded by Engel/Pierce terms."""
    S = 10 ** (n_digits + 30)
    sign = -1 if alternating else 1
    t = S
    for a in reversed(terms[1:]):
        t = S + sign * (t // a)
    return int_to_digits(t // terms[0]).zfill(n_digits + 30)[:n_digits]


def reconstruct_luroth(terms: list[int], n_digits: int) -> str:
    """Leading fractional digits reconstructed from Luroth terms by exact Horner evaluation."""
    if not terms:
        return "0" * n_digits
    S = 10 ** (n_digits + 30)
    t = 0
    for a in reversed(terms):
        t = (S + t // (a - 1)) // a
    return int_to_digits(t).zfill(n_digits + 30)[:n_digits]


def parse_bfile(path: Path) -> list[tuple[int, int]]:
    """Parse an OEIS b-file into ``(index, value)`` pairs (ignoring ``#`` comments)."""
    pairs: list[tuple[int, int]] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        parts = stripped.split()
        if len(parts) < 2:
            raise ValueError(f"Malformed b-file line: {line!r}")
        pairs.append((int(parts[0]), int(parts[1])))
    return pairs


def verify_bfile(
    path: Path,
    expansion: Callable[..., list[int]],
    digits: str,
    expected_offset: int | None = 1,
) -> BFileVerification:
    """Verify an OEIS b-file strictly against ``certified_interval``.

    Checks that indices are consecutive starting from ``expected_offset`` (defaults
    to ``1``, the standard OEIS offset for fractional expansions; pass ``None`` to
    accept the file's first index), checks every certifiable value, and returns
    ``status="PARTIAL"`` (``ok=False``) if the b-file has more terms than ``digits``
    can certify.
    """
    pairs = parse_bfile(path)
    total = len(pairs)
    if total == 0:
        return BFileVerification("EMPTY", False, 0, 0, None, "b-file contains no entries")

    start_idx = pairs[0][0] if expected_offset is None else expected_offset
    for pos, (idx, _) in enumerate(pairs):
        expected = start_idx + pos
        if idx != expected:
            return BFileVerification(
                "INDEX_ERROR",
                False,
                pos,
                total,
                idx,
                f"expected index {expected} at row {pos + 1}, got {idx}",
            )

    truth = certified_interval(expansion, digits)
    n_check = min(total, len(truth))
    for i in range(n_check):
        if pairs[i][1] != truth[i]:
            return BFileVerification(
                "MISMATCH",
                False,
                i + 1,
                total,
                pairs[i][0],
                f"mismatch at n={pairs[i][0]}: b-file={pairs[i][1]}, certified={truth[i]}",
            )

    if len(truth) < total:
        return BFileVerification(
            "PARTIAL",
            False,
            n_check,
            total,
            None,
            f"certified {n_check} of {total} terms match (provide more digits to certify all {total})",
        )

    return BFileVerification("OK", True, total, total, None, f"all {total} of {total} terms verified")


def matching_digits(a: str, b: str) -> int:
    k = 0
    while k < min(len(a), len(b)) and a[k] == b[k]:
        k += 1
    return k
