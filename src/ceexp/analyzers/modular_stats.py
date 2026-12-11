"""Modular power residue thermometer analyzer (f_b(n) = b^n mod n)."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction

__all__ = [
    "ModularThermometerReport",
    "analyze_modular_thermometer",
]


@dataclass(frozen=True, slots=True)
class ModularThermometerReport:
    """Summary statistics of ``f_b(n) = b^n mod n`` over a finite sample."""

    base: int
    sample_size: int
    mean_normalized_exact: Fraction
    extinction_count: int
    fermat_fixed_count: int

    @property
    def mean_normalized(self) -> float:
        return float(self.mean_normalized_exact)

    @property
    def extinction_rate(self) -> float:
        return self.extinction_count / self.sample_size if self.sample_size > 0 else 0.0


def _pairwise_rational_sum(pairs: list[tuple[int, int]]) -> Fraction:
    """Sum ``sum(r / n)`` exactly in O(N log^2 N) via a binary product tree.

    Avoids the O(N^2) denominator blow-up of sequential ``Fraction += r/n``.
    """
    if not pairs:
        return Fraction(0, 1)
    level = pairs
    while len(level) > 1:
        nxt: list[tuple[int, int]] = []
        it = iter(level)
        for a_num, a_den in it:
            b = next(it, None)
            if b is None:
                nxt.append((a_num, a_den))
            else:
                b_num, b_den = b
                nxt.append((a_num * b_den + b_num * a_den, a_den * b_den))
        level = nxt
    num, den = level[0]
    return Fraction(num, den)


def analyze_modular_thermometer(
    seq: Sequence[int], *, base: int = 2
) -> ModularThermometerReport:
    """Compute exact normalized residue mean, extinction count, and Fermat count."""
    if base < 1:
        raise ValueError("base must be >= 1")
    if not seq:
        raise ValueError("seq must be non-empty")

    nonzero_pairs: list[tuple[int, int]] = []
    ext = 0
    fermat = 0
    for n in seq:
        if n < 1:
            raise ValueError(f"sequence terms must be >= 1; got {n}")
        r = pow(base, n, n)
        if r == 0:
            ext += 1
        else:
            nonzero_pairs.append((r, n))
        if r == (base % n):
            fermat += 1

    total = _pairwise_rational_sum(nonzero_pairs)
    return ModularThermometerReport(
        base=base,
        sample_size=len(seq),
        mean_normalized_exact=total / len(seq),
        extinction_count=ext,
        fermat_fixed_count=fermat,
    )
