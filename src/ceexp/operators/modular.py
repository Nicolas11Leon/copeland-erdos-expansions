"""Modular power residue operators f_b(n) = b^n mod n and Mobius-Teichmuller anti-sequences.

# Internal glossary note: f_b(n) = b^n mod n is referred to as "residuo nicoliano"
# in internal working notes; formal manuscripts use "modular power residue operator".
"""

from __future__ import annotations

from collections.abc import Iterable, Iterator
from fractions import Fraction

__all__ = [
    "extinction_mask",
    "iter_modular_residue",
    "mobius_teichmuller_antiseq",
    "modular_power_residue",
    "normalized_residue_fraction",
]


def modular_power_residue(n: int, *, base: int = 2) -> int:
    """Return ``f_b(n) = base**n mod n`` in O(log n) exact integer arithmetic."""
    if n < 1:
        raise ValueError("n must be >= 1")
    if base < 1:
        raise ValueError("base must be >= 1")
    return pow(base, n, n)


def iter_modular_residue(seq: Iterable[int], *, base: int = 2) -> Iterator[int]:
    """Lazily yield ``f_b(n) = base**n mod n`` for each ``n`` in ``seq``."""
    if base < 1:
        raise ValueError("base must be >= 1")
    for n in seq:
        if n < 1:
            raise ValueError(f"n must be >= 1; got {n}")
        yield pow(base, n, n)


def normalized_residue_fraction(n: int, *, base: int = 2) -> Fraction:
    """Return exact rational ``(base**n mod n) / n``."""
    return Fraction(modular_power_residue(n, base=base), n)


def extinction_mask(seq: Iterable[int], *, base: int = 2) -> Iterator[bool]:
    """Lazily yield True iff ``f_b(n) == 0`` (P_b-adic extinction)."""
    for r in iter_modular_residue(seq, base=base):
        yield r == 0


def mobius_teichmuller_antiseq(n: int, *, base: int = 2) -> int:
    """Return Paper 8 anti-sequence value ``g_b(n) = (base**n mod n) - base``."""
    return modular_power_residue(n, base=base) - base
