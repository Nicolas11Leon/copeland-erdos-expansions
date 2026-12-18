"""Block-wise unit-fraction series of the Copeland-Erdos constant and its variants.

Target: T_k = 0.B1 B2 ... Bk, where each block B_j is written with L_j digits in `base`.
With debt carry ("ceil"):   a_k = ceil(1/(T_k - S_{k-1})),  S_k = S_{k-1} + 1/a_k,  E_k = T_k - S_k >= 0.
With signed carry ("signed"): a_k = round(1/|T_k - S_{k-1}|),  S_k = S_{k-1} + sign/a_k.
Without carry ("none"):     a_k = round(base^{d_k} / B_k), each block approximated on its own.

Block rules:
  "prime"         B_j = p_j                      (whole prime, one step per prime)
  "digit"         one step per digit of the concatenation (zero digits advance the position only)
  "mod_base"      B_j = p_j mod base             (one digit per prime)
  "digital_root"  B_j = 1 + (p_j - 1) mod (base - 1)
"""
from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction

from .constant import digits_in_base, first_primes

# Block-wise unit-fraction concatenation expansion (Nico-Leon series / Serie Nico-Leon).
BLOCK_RULES = ("prime", "digit", "mod_base", "digital_root")
CARRY_MODES = ("ceil", "signed", "none")


def blocks(primes: list[int], rule: str, base: int = 10) -> list[tuple[int, int]]:
    """List of (value, number_of_digits) blocks."""
    if base < 2:
        raise ValueError(f"base must be >= 2, got {base}")
    if rule == "prime":
        return [(p, len(digits_in_base(p, base))) for p in primes]
    if rule == "digit":
        return [(g, 1) for p in primes for g in digits_in_base(p, base)]
    if rule == "mod_base":
        return [(p % base, 1) for p in primes]
    if rule == "digital_root":
        if base < 3:
            raise ValueError("digital root needs base >= 3")
        return [(1 + (p - 1) % (base - 1), 1) for p in primes]
    raise ValueError(f"unknown block rule {rule!r}")


class _ExactSeriesState:
    """Lazy exact rational prefix-sum cache shared by SeriesTerm instances."""

    __slots__ = ("base", "denoms", "targets", "_sums")

    def __init__(self, base: int) -> None:
        self.base = base
        self.denoms: list[int] = []
        self.targets: list[tuple[int, int]] = []
        self._sums: list[Fraction] = []

    def prefix_sum(self) -> Fraction:
        """Exact rational partial sum S_k = sum_{j=1}^k 1/denoms[j-1]."""
        while len(self._sums) < len(self.denoms):
            prev = self._sums[-1] if self._sums else Fraction(0)
            self._sums.append(prev + Fraction(1, self.denoms[len(self._sums)]))
        return self._sums[-1] if self._sums else Fraction(0)

    def u_exact_at(self, idx: int) -> Fraction:
        while len(self._sums) <= idx:
            prev = self._sums[-1] if self._sums else Fraction(0)
            self._sums.append(prev + Fraction(1, self.denoms[len(self._sums)]))
        t_num, t_pos = self.targets[idx]
        a = abs(self.denoms[idx])
        err = abs(Fraction(t_num, self.base**t_pos) - self._sums[idx])
        return Fraction(a * a) * err


@dataclass
class SeriesTerm:
    denominator: int   # signed for the "signed" mode
    u: float           # 9-digit float summary of u_k = a_k^2 * |E_k|
    _u_num: int = field(default=0, repr=False, compare=False)
    _u_den: int = field(default=1, repr=False, compare=False)
    _exact_state: _ExactSeriesState | None = field(default=None, repr=False, compare=False)
    _exact_index: int = field(default=-1, repr=False, compare=False)

    @property
    def u_exact(self) -> Fraction:
        """Exact rational u_k = a_k^2 * |E_k|, computed lazily on access."""
        if self._exact_state is not None and self._exact_index >= 0:
            return self._exact_state.u_exact_at(self._exact_index)
        return Fraction(self._u_num, self._u_den)


def blockwise_series(blks: list[tuple[int, int]], base: int = 10, carry: str = "ceil") -> list[SeriesTerm]:
    if base < 2:
        raise ValueError(f"base must be >= 2, got {base}")
    if carry not in CARRY_MODES:
        raise ValueError(f"unknown carry mode {carry!r}")
    for idx_blk, (value, ndig) in enumerate(blks):
        if ndig < 1:
            raise ValueError(f"block {idx_blk}: ndig must be >= 1, got {ndig}")
        if not (0 <= value < base**ndig):
            raise ValueError(
                f"block {idx_blk}: value {value} out of range [0, {base}**{ndig})"
            )
    total = sum(n for _, n in blks)
    W = 2 * total + 60                      # fixed-point precision, in base-`base` digits
    S = base**W
    target = acc_lo = acc_hi = pos = 0
    exact_target_num = 0
    exact_state = _ExactSeriesState(base) if carry != "none" else None
    out: list[SeriesTerm] = []
    for value, ndig in blks:
        pos += ndig
        exact_target_num = exact_target_num * (base**ndig) + value
        if value == 0:
            continue
        block = value * base ** (W - pos)
        target += block
        if carry == "none":
            b_pos = base**pos
            a = (2 * b_pos + value) // (2 * value)           # round(base^pos / value)
            err = abs(block - S // a)
            exact_u_num = a * abs(a * value - b_pos)
            out.append(SeriesTerm(a, (a * a * err * 10**9 // S) / 1e9, exact_u_num, b_pos))
            continue
        assert exact_state is not None
        # Certified closed integer interval [x_lo, x_hi] containing S * (T_k - S_{k-1}).
        x_lo = target - acc_hi
        x_hi = target - acc_lo
        if carry == "ceil":
            if x_hi <= 0:
                continue
            if x_lo > 0:
                a_lo = -(-S // x_hi)
                a_hi = -(-S // x_lo)
                if a_lo == a_hi:
                    a, sign = a_lo, 1
                else:
                    x_exact = Fraction(exact_target_num, base**pos) - exact_state.prefix_sum()
                    if x_exact <= 0:
                        continue
                    a, sign = -(-x_exact.denominator // x_exact.numerator), 1
            else:
                x_exact = Fraction(exact_target_num, base**pos) - exact_state.prefix_sum()
                if x_exact <= 0:
                    continue
                a, sign = -(-x_exact.denominator // x_exact.numerator), 1
        else:
            if x_lo == 0 and x_hi == 0:
                continue
            if x_lo > 0:
                a_lo = (2 * S + x_hi) // (2 * x_hi)
                a_hi = (2 * S + x_lo) // (2 * x_lo)
                if a_lo == a_hi:
                    a, sign = a_lo, 1
                else:
                    x_exact = Fraction(exact_target_num, base**pos) - exact_state.prefix_sum()
                    if x_exact == 0:
                        continue
                    sign = 1 if x_exact > 0 else -1
                    ax = abs(x_exact)
                    a = (2 * ax.denominator + ax.numerator) // (2 * ax.numerator)
            elif x_hi < 0:
                abs_lo, abs_hi = -x_hi, -x_lo
                a_lo = (2 * S + abs_hi) // (2 * abs_hi)
                a_hi = (2 * S + abs_lo) // (2 * abs_lo)
                if a_lo == a_hi:
                    a, sign = a_lo, -1
                else:
                    x_exact = Fraction(exact_target_num, base**pos) - exact_state.prefix_sum()
                    if x_exact == 0:
                        continue
                    sign = 1 if x_exact > 0 else -1
                    ax = abs(x_exact)
                    a = (2 * ax.denominator + ax.numerator) // (2 * ax.numerator)
            else:
                x_exact = Fraction(exact_target_num, base**pos) - exact_state.prefix_sum()
                if x_exact == 0:
                    continue
                sign = 1 if x_exact > 0 else -1
                ax = abs(x_exact)
                a = (2 * ax.denominator + ax.numerator) // (2 * ax.numerator)
        q, rem = divmod(S, a)
        if sign > 0:
            acc_lo += q
            acc_hi += q + (1 if rem else 0)
        else:
            acc_lo -= q + (1 if rem else 0)
            acc_hi -= q
        acc_mid = (acc_lo + acc_hi) // 2
        err = abs(target - acc_mid)
        idx = len(exact_state.denoms)
        exact_state.denoms.append(sign * a)
        exact_state.targets.append((exact_target_num, pos))
        out.append(
            SeriesTerm(sign * a, (a * a * err * 10**9 // S) / 1e9, a * a * err, S, exact_state, idx)
        )
    return out


def prime_blockwise_series(
    n_primes: int, rule: str = "prime", base: int = 10, carry: str = "ceil"
) -> list[SeriesTerm]:
    """Convenience wrapper: block-wise series built from the first `n_primes` primes."""
    return blockwise_series(blocks(first_primes(n_primes), rule, base), base, carry)


def nico_leon_series(
    n_primes: int, rule: str = "prime", base: int = 10, carry: str = "ceil"
) -> list[SeriesTerm]:
    """Backwards-compatible alias for ``prime_blockwise_series``."""
    return prime_blockwise_series(n_primes, rule=rule, base=base, carry=carry)
