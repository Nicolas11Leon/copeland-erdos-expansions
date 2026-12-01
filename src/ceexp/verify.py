"""Independent re-implementations used only to cross-check expansions.py.

They use the `decimal` module with an isolated localcontext (no global state
mutation) and an exact Horner reconstruction of the constant from the terms.
"""
from __future__ import annotations

import decimal

from .constant import int_to_digits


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


def matching_digits(a: str, b: str) -> int:
    k = 0
    while k < min(len(a), len(b)) and a[k] == b[k]:
        k += 1
    return k
