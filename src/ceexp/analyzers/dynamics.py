"""Root carry-locking (Paper 13) and Sigma-Delta hyperuniformity (Paper 9) analyzers."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from math import isqrt

__all__ = [
    "RootCarryStats",
    "root_carry_locking_stats",
    "sigma_delta_variance",
]


@dataclass(frozen=True, slots=True)
class RootCarryStats:
    """Summary of ``Delta_k = floor(sqrt(a_{k+1})) - floor(sqrt(a_k))``."""

    sample_size: int
    lock_count: int
    step1_count: int
    jump_count: int
    max_delta: int

    @property
    def lock_rate(self) -> float:
        denom = self.sample_size - 1
        return self.lock_count / denom if denom > 0 else 0.0

    @property
    def step1_rate(self) -> float:
        denom = self.sample_size - 1
        return self.step1_count / denom if denom > 0 else 0.0

    @property
    def jump_rate(self) -> float:
        denom = self.sample_size - 1
        return self.jump_count / denom if denom > 0 else 0.0


def root_carry_locking_stats(seq: Sequence[int]) -> RootCarryStats:
    """Compute exact integer root carry-locking statistics via ``math.isqrt``."""
    if len(seq) < 2:
        raise ValueError("seq must contain at least 2 integers")
    roots = [isqrt(a) for a in seq]
    locks = 0
    step1 = 0
    jumps = 0
    max_d = 0
    for i in range(len(roots) - 1):
        d = roots[i + 1] - roots[i]
        if d == 0:
            locks += 1
        elif d == 1:
            step1 += 1
        elif d > 1:
            jumps += 1
        if d > max_d:
            max_d = d
    return RootCarryStats(
        sample_size=len(seq),
        lock_count=locks,
        step1_count=step1,
        jump_count=jumps,
        max_delta=max_d,
    )


def sigma_delta_variance(
    seq: Sequence[int],
    *,
    windows: Sequence[int] = (5, 10, 25, 50),
    scale_digits: int = 12,
) -> dict[int, float | None]:
    """Compute b=1 Sigma-Delta window-sum variance ``Var(W_L)`` on ``{sqrt(a_k)}``.

    Uses fixed-point integer ``isqrt(a_k * 10**(2*scale_digits))`` to avoid
    float64 accumulation drift in the Sigma-Delta modulator.
    """
    if scale_digits < 4:
        raise ValueError("scale_digits must be >= 4")
    scale = 10**scale_digits
    scale2 = scale * scale

    # Exact integer Sigma-Delta accumulator (b = 1):
    # u_k = floor({sqrt(a_k)} * scale), s_k = (u_k + r) // scale, r = (u_k + r) % scale.
    r = 0
    bits: list[int] = []
    for a in seq:
        if a < 0:
            raise ValueError(f"sigma_delta_variance requires non-negative integers; got {a}")
        u_k = isqrt(a * scale2) % scale
        total = u_k + r
        if total >= scale:
            bits.append(1)
            r = total - scale
        else:
            bits.append(0)
            r = total

    n = len(bits)
    out: dict[int, float | None] = {}
    for w_len in windows:
        if w_len < 1:
            raise ValueError("window lengths must be >= 1")
        if n <= w_len + 5:
            out[w_len] = None
            continue
        cur = sum(bits[:w_len])
        ws = [cur]
        for m in range(w_len, n):
            cur += bits[m] - bits[m - w_len]
            ws.append(cur)
        mean = sum(ws) / len(ws)
        var = sum((x - mean) ** 2 for x in ws) / len(ws)
        out[w_len] = var
    return out
