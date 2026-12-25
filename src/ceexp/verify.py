"""Independent re-implementations and b-file verification helpers.

Uses isolated ``decimal.localcontext()`` (no global state mutation), exact Horner
reconstructions for Engel, Pierce, and Luroth expansions, and strict OEIS b-file
verification: of the terms of an expansion against ``certified_interval``, and of an
integer sequence against exact reference terms.
"""
from __future__ import annotations

import decimal
import functools
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from collections.abc import Callable, Sequence

from .constant import int_from_digits, int_to_digits
from .expansions import _resolve_fast_mode, certified_interval, continued_fraction


@dataclass(frozen=True)
class BFileVerification:
    """Result of verifying an OEIS b-file against ``certified_interval`` or exact terms."""

    status: str  # "OK", "PARTIAL", "MISMATCH", "INDEX_ERROR", or "EMPTY"
    ok: bool
    checked: int
    total: int
    mismatch_index: int | None = None
    detail: str = ""


def engel_decimal(digits: str, count: int) -> list[int]:
    """Engel expansion using an isolated local Decimal context."""
    if not digits:
        return []
    if not (digits.isascii() and digits.isdigit()):
        raise ValueError("digits must contain only ASCII decimal digits '0'-'9'")
    with decimal.localcontext() as ctx:
        ctx.prec = len(digits) + 60
        x = decimal.Decimal("0." + digits)
        out = []
        for _ in range(count):
            if x <= 0:
                break
            a = int((1 / x).to_integral_value(rounding=decimal.ROUND_CEILING))
            out.append(a)
            x = a * x - 1
        return out


def pierce_decimal(digits: str, count: int) -> list[int]:
    """Pierce expansion using an isolated local Decimal context."""
    if not digits:
        return []
    if not (digits.isascii() and digits.isdigit()):
        raise ValueError("digits must contain only ASCII decimal digits '0'-'9'")
    with decimal.localcontext() as ctx:
        ctx.prec = len(digits) + 60
        x = decimal.Decimal("0." + digits)
        out = []
        for _ in range(count):
            if x <= 0:
                break
            b = int((1 / x).to_integral_value(rounding=decimal.ROUND_FLOOR))
            out.append(b)
            x = 1 - b * x
        return out


def _fmt_int(n: int) -> str:
    """Format an arbitrary-size signed integer without hitting Python's 4300-digit str limit."""
    return f"-{int_to_digits(-n)}" if n < 0 else int_to_digits(n)


def _div_interval(
    lo: int, lo_strict: bool, hi: int, hi_strict: bool, a: int
) -> tuple[int, bool, int, bool]:
    """Exact outward division of a scaled interval (lo, hi) by a positive integer a."""
    q_lo, r_lo = divmod(lo, a)
    n_lo_strict = lo_strict or (r_lo > 0)
    q_hi, r_hi = divmod(hi, a)
    if r_hi > 0:
        q_hi += 1
        n_hi_strict = True
    else:
        n_hi_strict = hi_strict
    return q_lo, n_lo_strict, q_hi, n_hi_strict


def reconstruct(terms: list[int], alternating: bool, n_digits: int) -> str:
    """Leading digits of 1/a1 (1 +- 1/a2 (1 +- ...)), certified via outward integer Horner bounds."""
    if n_digits <= 0:
        return ""
    if not terms:
        return "0" * n_digits
    sign = -1 if alternating else 1
    for guard in (30, 120, 480):
        g_scale = 10**guard
        scale = 10 ** (n_digits + guard)
        lo, lo_s, hi, hi_s = scale, False, scale, False
        for a in reversed(terms[1:]):
            q_lo, q_lo_s, q_hi, q_hi_s = _div_interval(lo, lo_s, hi, hi_s, a)
            if sign > 0:
                lo, lo_s = scale + q_lo, q_lo_s
                hi, hi_s = scale + q_hi, q_hi_s
            else:
                lo, lo_s = scale - q_hi, q_hi_s
                hi, hi_s = scale - q_lo, q_lo_s
        lo, lo_s, hi, hi_s = _div_interval(lo, lo_s, hi, hi_s, terms[0])
        d_lo, _, d_hi, d_hi_s = _div_interval(lo, lo_s, hi, hi_s, g_scale)
        max_floor = d_hi - 1 if d_hi_s else d_hi
        if d_lo == max_floor:
            return int_to_digits(d_lo).zfill(n_digits)[:n_digits]
    val = Fraction(1, 1)
    for a in reversed(terms[1:]):
        val = 1 + sign * (val / a)
    val = val / terms[0]
    exact_floor = (val.numerator * (10**n_digits)) // val.denominator
    return int_to_digits(exact_floor).zfill(n_digits)[:n_digits]


def reconstruct_luroth(terms: list[int], n_digits: int) -> str:
    """Leading fractional digits reconstructed from Luroth terms via outward integer Horner bounds."""
    if n_digits <= 0:
        return ""
    if not terms:
        return "0" * n_digits
    for guard in (30, 120, 480):
        g_scale = 10**guard
        scale = 10 ** (n_digits + guard)
        lo, lo_s, hi, hi_s = 0, False, 0, False
        for a in reversed(terms):
            q_lo, q_lo_s, q_hi, q_hi_s = _div_interval(lo, lo_s, hi, hi_s, a - 1)
            lo, lo_s, hi, hi_s = _div_interval(scale + q_lo, q_lo_s, scale + q_hi, q_hi_s, a)
        d_lo, _, d_hi, d_hi_s = _div_interval(lo, lo_s, hi, hi_s, g_scale)
        max_floor = d_hi - 1 if d_hi_s else d_hi
        if d_lo == max_floor:
            return int_to_digits(d_lo).zfill(n_digits)[:n_digits]
    val = Fraction(0, 1)
    for a in reversed(terms):
        val = (1 + val / (a - 1)) / a
    exact_floor = (val.numerator * (10**n_digits)) // val.denominator
    return int_to_digits(exact_floor).zfill(n_digits)[:n_digits]


class BFileFormatError(ValueError):
    """Raised when an OEIS b-file has malformed rows or invalid integer tokens."""


def _parse_signed_int(token: str) -> int:
    """Parse an arbitrary-size signed decimal integer without hitting Python's 4300-digit limit."""
    if not token:
        raise BFileFormatError(f"Invalid integer token: {token!r}")
    sign = 1
    body = token
    if body[0] in "+-":
        if body[0] == "-":
            sign = -1
        body = body[1:]
    if not body or not body.isascii() or not body.isdigit():
        raise BFileFormatError(f"Invalid integer token: {token!r}")
    return sign * int_from_digits(body)


def _default_offset(expansion: Callable[..., list[int]]) -> int:
    target: Callable[..., list[int]] = expansion
    if isinstance(target, functools.partial):
        target = target.func
    return 0 if target is continued_fraction else 1


def parse_bfile(path: Path) -> list[tuple[int, int]]:
    """Parse an OEIS b-file into ``(index, value)`` pairs (ignoring ``#`` comments).

    Requires exactly two integer columns per data line and handles arbitrary-size
    integers (e.g. >4300-digit greedy denominators) without mutating global limits.
    """
    pairs: list[tuple[int, int]] = []
    try:
        content = path.read_text(encoding="utf-8")
    except UnicodeDecodeError as exc:
        raise BFileFormatError(f"File {path} is not valid UTF-8: {exc}") from exc
    for line in content.splitlines():
        body = line.split("#", 1)[0].strip()
        if not body:
            continue
        parts = body.split()
        if len(parts) != 2:
            raise BFileFormatError(f"Malformed b-file line (expected 2 columns): {line!r}")
        pairs.append((_parse_signed_int(parts[0]), _parse_signed_int(parts[1])))
    return pairs


def verify_bfile(
    path: Path,
    expansion: Callable[..., list[int]],
    digits: str,
    expected_offset: int | None = None,
) -> BFileVerification:
    """Verify an OEIS b-file strictly against ``certified_interval``.

    Checks that indices are consecutive starting from ``expected_offset`` (defaults
    to ``0`` for ``continued_fraction`` and ``1`` for all other expansions), checks
    every certifiable value, and returns ``status="PARTIAL"`` (``ok=False``) if the
    b-file has more terms than ``digits`` can certify.
    """
    pairs = parse_bfile(path)
    total = len(pairs)
    if total == 0:
        return BFileVerification("EMPTY", False, 0, 0, None, "b-file contains no entries")

    start_idx = _default_offset(expansion) if expected_offset is None else expected_offset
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

    mode, existing_max = _resolve_fast_mode(expansion, {})
    if mode is not None and existing_max is None:
        truth = certified_interval(expansion, digits, max_terms=total)
    else:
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
                f"mismatch at n={pairs[i][0]}: b-file={_fmt_int(pairs[i][1])}, certified={_fmt_int(truth[i])}",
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


def verify_integer_bfile(
    path: Path,
    term: Callable[[int], int] | Sequence[int],
    offset: int = 1,
) -> BFileVerification:
    """Verify an OEIS b-file of an integer sequence against exact reference terms (#449).

    ``term`` gives the reference ``a(n)``: a callable of the index ``n``, called once per
    row in order, or the terms ``a(offset), a(offset + 1), ...`` in a sequence. Checks that
    the indices are consecutive from ``offset`` and that every value is the reference one,
    and returns ``status="PARTIAL"`` (``ok=False``) when a sequence of reference terms is
    shorter than the b-file. Rows are read by :func:`parse_bfile`, so values of any size
    are exact.
    """
    pairs = parse_bfile(path)
    total = len(pairs)
    if total == 0:
        return BFileVerification("EMPTY", False, 0, 0, None, "b-file contains no entries")
    for pos, (idx, _) in enumerate(pairs):
        expected = offset + pos
        if idx != expected:
            return BFileVerification(
                "INDEX_ERROR",
                False,
                pos,
                total,
                idx,
                f"expected index {expected} at row {pos + 1}, got {idx}",
            )
    for pos, (idx, value) in enumerate(pairs):
        if callable(term):
            truth = term(idx)
        elif pos < len(term):
            truth = term[pos]
        else:
            return BFileVerification(
                "PARTIAL",
                False,
                pos,
                total,
                None,
                f"{pos} of {total} terms match (the reference holds only {len(term)})",
            )
        if value != truth:
            return BFileVerification(
                "MISMATCH",
                False,
                pos + 1,
                total,
                idx,
                f"mismatch at n={idx}: b-file={_fmt_int(value)}, reference={_fmt_int(truth)}",
            )
    return BFileVerification("OK", True, total, total, None, f"all {total} of {total} terms verified")


def matching_digits(a: str, b: str) -> int:
    k = 0
    while k < min(len(a), len(b)) and a[k] == b[k]:
        k += 1
    return k
