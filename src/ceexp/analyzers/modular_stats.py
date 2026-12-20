"""Modular power residue thermometer analyzer (f_b(n) = b^n mod n)."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction

from ceexp import _backend
from ceexp._backend import is_u64
from ceexp.operators._batches import readable

__all__ = [
    "ModularThermometerReport",
    "analyze_modular_thermometer",
]

# The Rust kernels of ceexp-core (contract version 12) compute the residues, the two
# counts and the unreduced sum of a list, tuple or range of ints in [1, 2**64 - 1], with
# the long sums on the thread pool; the sum is the pair that the product tree below
# returns. Under THERMOMETER_NATIVE_MIN terms the Python loop takes less time than the
# call (contract version 10, Speed).
THERMOMETER_NATIVE_MIN = 1 << 3


@dataclass(frozen=True, slots=True)
class ModularThermometerReport:
    """Summary statistics of ``f_b(n) = b^n mod n`` over a finite sample."""

    base: int
    sample_size: int
    extinction_count: int
    fermat_fixed_count: int
    _sum_num: int
    _sum_den: int

    @property
    def mean_normalized_exact(self) -> Fraction:
        """Exact rational mean ``(1/N) * sum (b^n mod n) / n`` (reduced lazily)."""
        return Fraction(self._sum_num, self._sum_den * self.sample_size)

    @property
    def mean_normalized(self) -> float:
        """High-precision float mean without paying O(M(N) log N) full GCD reduction."""
        den = self._sum_den * self.sample_size
        # Scale by 10**18 in exact integers so even 100k-digit rationals convert in O(1).
        scaled = (self._sum_num * 10**18) // den
        return scaled / 1e18

    @property
    def extinction_rate(self) -> float:
        return self.extinction_count / self.sample_size if self.sample_size > 0 else 0.0


def _pairwise_rational_sum(pairs: list[tuple[int, int]]) -> tuple[int, int]:
    """Sum ``sum(r / n)`` exactly in O(N log^2 N) via a binary product tree.

    Returns unreduced ``(num, den)`` to defer expensive giant-integer GCD until
    ``mean_normalized_exact`` is explicitly requested.
    """
    if not pairs:
        return 0, 1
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
    return level[0]


def analyze_modular_thermometer(
    seq: Sequence[int], *, base: int = 2
) -> ModularThermometerReport:
    """Compute exact normalized residue mean, extinction count, and Fermat count."""
    if base < 1:
        raise ValueError("base must be >= 1")
    if not seq:
        raise ValueError("seq must be non-empty")

    # The modular power residue operator f_b(n) = b^n mod n (Operador Nicoliano (de
    # residuo modular)).
    if is_u64(base) and readable(seq, THERMOMETER_NATIVE_MIN):
        stats: tuple[int, int, int, int] | None = _backend.call_native(
            "modular_thermometer", seq, base
        )
        if stats is not None:
            extinctions, fermat_fixed, sum_num, sum_den = stats
            return ModularThermometerReport(
                base=base,
                sample_size=len(seq),
                extinction_count=extinctions,
                fermat_fixed_count=fermat_fixed,
                _sum_num=sum_num,
                _sum_den=sum_den,
            )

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

    sum_num, sum_den = _pairwise_rational_sum(nonzero_pairs)
    return ModularThermometerReport(
        base=base,
        sample_size=len(seq),
        extinction_count=ext,
        fermat_fixed_count=fermat,
        _sum_num=sum_num,
        _sum_den=sum_den,
    )
