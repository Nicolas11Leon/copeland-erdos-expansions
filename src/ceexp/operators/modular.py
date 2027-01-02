"""Modular power residue operators f_b(n) = b^n mod n and Mobius-Teichmuller anti-sequences.

# Internal glossary note: f_b(n) = b^n mod n is referred to as "Operador Nicoliano
# (de residuo modular)" in internal working notes; formal manuscripts use "modular power
# residue operator".
"""

from __future__ import annotations

from collections.abc import Iterable, Iterator
from fractions import Fraction

from ceexp import _backend
from ceexp.operators._batches import (
    U64_MAX,
    WINDOW_MIN_BUFFER,
    WINDOW_MIN_LENGTH,
    is_u64,
    native_windows,
    readable,
)

__all__ = [
    "extinction_mask",
    "iter_modular_residue",
    "mobius_teichmuller_antiseq",
    "modular_power_residue",
    "normalized_residue_fraction",
]

# The Rust kernels of ceexp-core (contract version 17) compute base**n % n for n up to
# 2**64 - 1, with a 64-bit product below 2**32 and a 128-bit one above. Under
# POW_NATIVE_MIN, pow() takes less time than the call (contract version 9, Speed).
POW_NATIVE_MIN = 1 << 12


# The modular power residue operator f_b(n) = b^n mod n (Operador Nicoliano (de residuo
# modular)).
def _power_residue(n: int, base: int) -> int:
    """``pow(base, n, n)``, from the Rust kernel for an int ``n`` from POW_NATIVE_MIN on."""
    if (
        _backend._NATIVE is not None
        and type(n) is int
        and POW_NATIVE_MIN <= n <= U64_MAX
        and is_u64(base)
    ):
        residue: int | None = _backend.call_native("power_residue", n, base)
        if residue is not None:
            return residue
    return pow(base, n, n)


def _residue_term(n: int, base: int) -> int:
    """One term of ``iter_modular_residue``."""
    if n < 1:
        raise ValueError(f"n must be >= 1; got {n}")
    return _power_residue(n, base)


def modular_power_residue(n: int, *, base: int = 2) -> int:
    """Return ``f_b(n) = base**n mod n`` in O(log n) exact integer arithmetic."""
    if n < 1:
        raise ValueError("n must be >= 1")
    if base < 1:
        raise ValueError("base must be >= 1")
    if _backend._NATIVE is None:  # pure Python: pow() at once, as in v2.5.0
        return pow(base, n, n)
    return _power_residue(n, base)


def iter_modular_residue(seq: Iterable[int], *, base: int = 2) -> Iterator[int]:
    """Lazily yield ``f_b(n) = base**n mod n`` for each ``n`` in ``seq``."""
    if base < 1:
        raise ValueError("base must be >= 1")
    if readable(seq, WINDOW_MIN_LENGTH, WINDOW_MIN_BUFFER) and is_u64(base):
        yield from native_windows(
            (seq,), "power_residue_window", lambda n: _residue_term(n, base), base
        )
        return
    if _backend._NATIVE is None:  # pure Python: pow() at once, as in v2.5.0
        for n in seq:
            if n < 1:
                raise ValueError(f"n must be >= 1; got {n}")
            yield pow(base, n, n)
        return
    for n in seq:
        yield _residue_term(n, base)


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
