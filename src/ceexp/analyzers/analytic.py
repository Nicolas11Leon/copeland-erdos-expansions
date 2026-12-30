"""Infinite Borwein integral & zero-free half-plane analyzer for F_b^A(s)."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
import math

__all__ = [
    "BorweinReport",
    "analyze_borwein_staircase",
]


@dataclass(frozen=True, slots=True)
class BorweinReport:
    """Exact Borwein unbrokenness certificate and zero-free abscissa estimate."""

    base: int
    terms_used: int
    w1: Fraction
    tail_sum_exact: Fraction
    unbroken: bool
    sigma_zero_free: float


def _digit_len(n: int, base: int) -> int:
    if n < base:
        return 1
    cnt = 0
    cur = n
    while cur > 0:
        cur //= base
        cnt += 1
    return cnt


def analyze_borwein_staircase(
    seq: Sequence[int],
    *,
    base: int = 10,
    terms: int = 40,
) -> BorweinReport:
    """Certify the infinite Borwein condition ``sum_{j>=2} a_j b^{-S_j} < a_1 b^{-S_1}``.

    Also solves by bisection for the zero-free abscissa ``sigma_0`` where
    ``sum_{j>=2} a_j^{1-sigma} b^{-S_j} = a_1^{1-sigma} b^{-S_1}`` so that
    ``F_b^A(s)`` is strictly zero-free on ``Re(s) > sigma_0``.
    """
    if base < 2:
        raise ValueError("base must be >= 2")
    if len(seq) < 2:
        raise ValueError("seq must contain at least 2 positive integers")
    used = seq[:terms]
    s_cum: list[int] = []
    acc = 0
    for a in used:
        if a < 1:
            raise ValueError(f"sequence terms must be >= 1; got {a}")
        acc += _digit_len(a, base)
        s_cum.append(acc)

    w1 = Fraction(used[0], base ** s_cum[0])
    # Exact sum of terms 2..T, over the denominator b^{S_T} of the last one, plus rigorous
    # upper bound b^{-S_T} for remaining tail.
    num = 0
    for i in range(1, len(used)):
        if type(used[i]) is not int:
            Fraction(used[i], 1)  # TypeError for a term that is not rational
        num = num * base ** (s_cum[i] - s_cum[i - 1]) + used[i]
    den = base ** s_cum[-1]
    tail_partial = Fraction(num, den)
    tail_upper = Fraction(num + 1, den)
    unbroken = tail_upper < w1

    # Bisection for sigma_0 where sum_{j>=2} a_j^{1-sigma} b^{-S_j} == a_1^{1-sigma} b^{-S_1}.
    log_b = math.log(base)
    log_a = [math.log(a) for a in used]

    def _ratio(sigma: float) -> float:
        # Return sum_{j>=2} (a_j / a_1)^(1 - sigma) * b^{-(S_j - S_1)}.
        total = 0.0
        for i in range(1, len(used)):
            expo = (1.0 - sigma) * (log_a[i] - log_a[0]) - (s_cum[i] - s_cum[0]) * log_b
            if expo > 700.0:
                return float("inf")
            if expo > -700.0:
                total += math.exp(expo)
        return total

    lo, hi = -20.0, 5.0
    while _ratio(lo) < 1.0 and lo > -200.0:
        lo *= 2.0
    while _ratio(hi) >= 1.0 and hi < 200.0:
        hi *= 2.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if _ratio(mid) >= 1.0:
            lo = mid
        else:
            hi = mid

    return BorweinReport(
        base=base,
        terms_used=len(used),
        w1=w1,
        tail_sum_exact=tail_partial,
        unbroken=unbroken,
        sigma_zero_free=hi,
    )
