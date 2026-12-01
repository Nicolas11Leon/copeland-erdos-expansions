"""Independent re-implementations and b-file verification helpers.

Uses isolated ``decimal.localcontext()`` (no global state mutation), exact Horner
reconstructions for Engel, Pierce, and Luroth expansions, and OEIS b-file verification.
"""
from __future__ import annotations

import decimal
from pathlib import Path
from typing import Callable

from .constant import int_to_digits
from .expansions import certified_interval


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


def parse_bfile(path: Path) -> list[int]:
    """Parse an OEIS b-file (``index value`` per line, ignoring ``#`` comments)."""
    terms: list[int] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        parts = stripped.split()
        if len(parts) < 2:
            raise ValueError(f"Malformed b-file line: {line!r}")
        terms.append(int(parts[1]))
    return terms


def verify_bfile(
    path: Path, expansion: Callable[..., list[int]], digits: str
) -> tuple[bool, int, int | None]:
    """Verify an OEIS b-file against ``certified_interval``.

    Returns ``(ok, checked_terms, first_mismatch_1based)``. ``ok`` is True iff
    every term up to ``min(len(bfile), len(certified))`` matches and at least one
    term was checked.
    """
    claimed = parse_bfile(path)
    truth = certified_interval(expansion, digits)
    n_check = min(len(claimed), len(truth))
    if n_check == 0:
        return False, 0, None
    for i in range(n_check):
        if claimed[i] != truth[i]:
            return False, n_check, i + 1
    return True, n_check, None


def matching_digits(a: str, b: str) -> int:
    k = 0
    while k < min(len(a), len(b)) and a[k] == b[k]:
        k += 1
    return k
