#!/usr/bin/env python3
"""Independent verification suite for:
  "Polytope Volumes of F_2-Subspace Corner Laws, Exact Arithmetic Borwein Integrals,
   Geometric Anti-Randomness Invariants, and Eternal Polygon Phase-Locking"

Sections 1-5 are a 100% pure-Python stdlib independent oracle (zero `ceexp`, numpy,
or scipy imports required). Section 6 performs a secondary differential cross-check
against `ceexp` under both default and `force_stdlib()` backends and verifies the
committed `paper14_certificates.json` artifact.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import itertools
import json
import math
import random
import re
import sys
import time
from dataclasses import dataclass
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, localcontext
from fractions import Fraction
from pathlib import Path

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")

PAPER_DIR = Path(__file__).resolve().parent
CERTS_PATH = PAPER_DIR / "paper14_certificates.json"
CSV_PATH = PAPER_DIR / "paper14_antirandom_table.csv"

_SMALL_SIN_CUTOFF = 1000
_FIRST_ODD_PRIME = 3
_FIVE_TWELFTHS = 5.0 / 12.0


# =============================================================================
# Pure-Python Arithmetic & High-Precision Primitives (No Global State Mutation)
# =============================================================================


def sieve_primes(limit: int) -> list[int]:
    is_p = bytearray(b"\x01") * (limit + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, math.isqrt(limit) + 1):
        if is_p[i]:
            is_p[i * i : limit + 1 : i] = b"\x00" * (((limit - i * i) // i) + 1)
    return [i for i, v in enumerate(is_p) if v]


def sieve_omega(limit: int) -> list[int]:
    spf = list(range(limit + 1))
    for i in range(2, math.isqrt(limit) + 1):
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i
    om = [0] * (limit + 1)
    for n in range(2, limit + 1):
        om[n] = om[n // spf[n]] + 1
    return om


def sieve_mobius(limit: int) -> list[int]:
    mu = [0] * (limit + 1)
    mu[1] = 1
    ps: list[int] = []
    is_c = bytearray(limit + 1)
    for i in range(2, limit + 1):
        if not is_c[i]:
            ps.append(i)
            mu[i] = -1
        for p in ps:
            ip = i * p
            if ip > limit:
                break
            is_c[ip] = 1
            if i % p == 0:
                mu[ip] = 0
                break
            mu[ip] = -mu[i]
    return mu


def is_perfect_power(n: int) -> bool:
    if n <= 1:
        return True
    for k in range(2, n.bit_length() + 1):
        r = round(n ** (1.0 / k))
        for cand in (r - 1, r, r + 1):
            if cand >= 2 and cand**k == n:
                return True
    return False


def generate_powerful_and_achilles(limit: int) -> tuple[list[int], list[int]]:
    pow_set: set[int] = set()
    b_max = round(limit ** (1.0 / 3.0)) + 2
    for b in range(1, b_max + 1):
        b3 = b * b * b
        if b3 > limit:
            break
        for a in range(1, math.isqrt(limit // b3) + 1):
            v = a * a * b3
            if v >= 4:
                pow_set.add(v)
    powerful = sorted(pow_set)
    achilles = [x for x in powerful if not is_perfect_power(x)]
    return powerful, achilles


def pure_cf_of_fraction(fr: Fraction) -> list[int]:
    a, b = fr.numerator, fr.denominator
    terms: list[int] = []
    while b != 0:
        q, r = divmod(a, b)
        terms.append(q)
        a, b = b, r
    return terms


def pure_cf_interval(lo: Fraction, hi: Fraction) -> list[int]:
    """Independent pure-Python interval continued fraction certifier."""
    c_lo = pure_cf_of_fraction(lo)
    c_hi = pure_cf_of_fraction(hi)
    out: list[int] = []
    for x, y in zip(c_lo, c_hi):
        if x == y:
            out.append(x)
        else:
            break
    return out


@dataclass(frozen=True)
class DecimalInterval:
    """Outward-rounded Decimal interval [lo, hi] at working precision `prec`."""

    lo: Decimal
    hi: Decimal
    prec: int

    def __post_init__(self) -> None:
        if self.lo > self.hi:
            raise ValueError(f"Invalid DecimalInterval: lo={self.lo} > hi={self.hi}")

    @classmethod
    def from_int(cls, n: int, prec: int) -> DecimalInterval:
        d = Decimal(n)
        return cls(d, d, prec)

    @classmethod
    def from_fraction(cls, fr: Fraction, prec: int) -> DecimalInterval:
        num = Decimal(fr.numerator)
        den = Decimal(fr.denominator)
        with localcontext() as ctx:
            ctx.prec = prec
            ctx.rounding = ROUND_FLOOR
            lo = num / den
            ctx.rounding = ROUND_CEILING
            hi = num / den
        return cls(lo, hi, prec)

    def _coerce(self, other: DecimalInterval | int | Fraction) -> DecimalInterval:
        if isinstance(other, DecimalInterval):
            return other
        if isinstance(other, int):
            return DecimalInterval.from_int(other, self.prec)
        if isinstance(other, Fraction):
            return DecimalInterval.from_fraction(other, self.prec)
        raise TypeError(f"Unsupported operand type: {type(other)!r}")

    def __neg__(self) -> DecimalInterval:
        return DecimalInterval(self.hi.copy_negate(), self.lo.copy_negate(), self.prec)

    def __add__(self, other: DecimalInterval | int | Fraction) -> DecimalInterval:
        b = self._coerce(other)
        p = max(self.prec, b.prec)
        with localcontext() as ctx:
            ctx.prec = p
            ctx.rounding = ROUND_FLOOR
            lo = self.lo + b.lo
            ctx.rounding = ROUND_CEILING
            hi = self.hi + b.hi
        return DecimalInterval(lo, hi, p)

    def __radd__(self, other: DecimalInterval | int | Fraction) -> DecimalInterval:
        return self.__add__(other)

    def __sub__(self, other: DecimalInterval | int | Fraction) -> DecimalInterval:
        b = self._coerce(other)
        p = max(self.prec, b.prec)
        with localcontext() as ctx:
            ctx.prec = p
            ctx.rounding = ROUND_FLOOR
            lo = self.lo - b.hi
            ctx.rounding = ROUND_CEILING
            hi = self.hi - b.lo
        return DecimalInterval(lo, hi, p)

    def __rsub__(self, other: DecimalInterval | int | Fraction) -> DecimalInterval:
        return self._coerce(other).__sub__(self)

    def __mul__(self, other: DecimalInterval | int | Fraction) -> DecimalInterval:
        b = self._coerce(other)
        p = max(self.prec, b.prec)
        with localcontext() as ctx:
            ctx.prec = p
            ctx.rounding = ROUND_FLOOR
            lo = min(
                self.lo * b.lo,
                self.lo * b.hi,
                self.hi * b.lo,
                self.hi * b.hi,
            )
            ctx.rounding = ROUND_CEILING
            hi = max(
                self.lo * b.lo,
                self.lo * b.hi,
                self.hi * b.lo,
                self.hi * b.hi,
            )
        return DecimalInterval(lo, hi, p)

    def __rmul__(self, other: DecimalInterval | int | Fraction) -> DecimalInterval:
        return self.__mul__(other)

    def __truediv__(self, other: DecimalInterval | int | Fraction) -> DecimalInterval:
        b = self._coerce(other)
        if b.lo <= 0 <= b.hi:
            raise ZeroDivisionError("Interval division by interval containing zero")
        p = max(self.prec, b.prec)
        with localcontext() as ctx:
            ctx.prec = p
            ctx.rounding = ROUND_FLOOR
            lo = min(
                self.lo / b.lo,
                self.lo / b.hi,
                self.hi / b.lo,
                self.hi / b.hi,
            )
            ctx.rounding = ROUND_CEILING
            hi = max(
                self.lo / b.lo,
                self.lo / b.hi,
                self.hi / b.lo,
                self.hi / b.hi,
            )
        return DecimalInterval(lo, hi, p)

    def __rtruediv__(self, other: DecimalInterval | int | Fraction) -> DecimalInterval:
        return self._coerce(other).__truediv__(self)

    @staticmethod
    def _pow_nonneg(iv: DecimalInterval, k: int) -> DecimalInterval:
        """Strictly outward-rounded binary exponentiation for iv.lo >= 0, k > 0."""
        # Non-negativity guarantees monotonicity, so ROUND_FLOOR on lo*lo and
        # ROUND_CEILING on hi*hi match DecimalInterval.__mul__ without 4-way branching.
        res_lo = Decimal(1)
        res_hi = Decimal(1)
        base_lo = iv.lo
        base_hi = iv.hi
        exp = k
        with localcontext() as ctx:
            ctx.prec = iv.prec
            while exp > 0:
                if exp & 1:
                    ctx.rounding = ROUND_FLOOR
                    res_lo = res_lo * base_lo
                    ctx.rounding = ROUND_CEILING
                    res_hi = res_hi * base_hi
                exp >>= 1
                if exp > 0:
                    ctx.rounding = ROUND_FLOOR
                    base_lo = base_lo * base_lo
                    ctx.rounding = ROUND_CEILING
                    base_hi = base_hi * base_hi
        return DecimalInterval(res_lo, res_hi, iv.prec)

    def pow_int(self, n: int) -> DecimalInterval:
        if n == 0:
            return DecimalInterval.from_int(1, self.prec)
        if (
            self.lo == self.hi
            and abs(n) <= 10000
            and self.lo == self.lo.to_integral_value()
        ):
            m = int(self.lo)
            if m == 0 and n < 0:
                raise ZeroDivisionError("Negative power of interval containing zero")
            if abs(n) * m.bit_length() <= 4 * self.prec:
                if n > 0:
                    return DecimalInterval.from_int(m**n, self.prec)
                return DecimalInterval.from_fraction(Fraction(1, m ** (-n)), self.prec)
        if n < 0:
            if self.lo <= 0 <= self.hi:
                raise ZeroDivisionError("Negative power of interval containing zero")
            pos = self.pow_int(-n)
            if pos.lo <= 0 <= pos.hi:
                raise ZeroDivisionError(
                    "Interval underflowed across zero in negative power"
                )
            with localcontext() as ctx:
                ctx.prec = self.prec
                ctx.rounding = ROUND_FLOOR
                lo = Decimal(1) / pos.hi
                ctx.rounding = ROUND_CEILING
                hi = Decimal(1) / pos.lo
            return DecimalInterval(lo, hi, self.prec)
        if self.lo >= 0:
            return self._pow_nonneg(self, n)
        if self.hi <= 0:
            pos = self._pow_nonneg(-self, n)
            return pos if n % 2 == 0 else -pos
        if n % 2 == 0:
            m = max(self.lo.copy_negate(), self.hi)
            hi = self._pow_nonneg(DecimalInterval(m, m, self.prec), n).hi
            return DecimalInterval(Decimal(0), hi, self.prec)
        neg_lo = self.lo.copy_negate()
        lo = self._pow_nonneg(
            DecimalInterval(neg_lo, neg_lo, self.prec), n
        ).hi.copy_negate()
        hi = self._pow_nonneg(DecimalInterval(self.hi, self.hi, self.prec), n).hi
        return DecimalInterval(lo, hi, self.prec)

    def width(self) -> Decimal:
        with localcontext() as ctx:
            ctx.prec = self.prec
            ctx.rounding = ROUND_CEILING
            return self.hi - self.lo

    def half_width(self) -> Decimal:
        with localcontext() as ctx:
            ctx.prec = self.prec
            ctx.rounding = ROUND_CEILING
            return (self.hi - self.lo) / Decimal(2)

    def midpoint(self) -> Decimal:
        with localcontext() as ctx:
            ctx.prec = self.prec
            return (self.lo + self.hi) / Decimal(2)

    def overlaps(self, other: DecimalInterval) -> bool:
        return max(self.lo, other.lo) <= min(self.hi, other.hi)


def decimal_pi_interval(prec: int = 70) -> DecimalInterval:
    """Rigorous Machin-formula interval for pi."""
    work_prec = prec + 20
    eps_stop = Decimal(10) ** (-(prec + 15))

    def arctan_inv_iv(m: int) -> DecimalInterval:
        total = DecimalInterval.from_int(0, work_prec)
        m2 = m * m
        m_pow = m
        sign = 1
        for k in range(2000):
            den = (2 * k + 1) * m_pow
            term_iv = DecimalInterval.from_fraction(Fraction(sign, den), work_prec)
            term_abs = max(abs(term_iv.lo), abs(term_iv.hi))
            if term_abs < eps_stop:
                rem_iv = DecimalInterval(
                    min(Decimal(0), term_iv.lo), max(Decimal(0), term_iv.hi), work_prec
                )
                return total + rem_iv
            total = total + term_iv
            m_pow *= m2
            sign = -sign
        raise RuntimeError(f"arctan_inv_iv({m}) failed to converge at prec={prec}")

    return 4 * (4 * arctan_inv_iv(5) - arctan_inv_iv(239))


def decimal_pi(prec: int = 70) -> Decimal:
    """Pure-Python Machin formula for pi to `prec` decimal digits."""
    val = decimal_pi_interval(prec=prec).midpoint()
    with localcontext() as ctx:
        ctx.prec = prec
        return +val


def decimal_sin(x: Decimal, prec: int = 70) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = prec + 12
        x2 = x * x
        term = x
        total = x
        k = 1
        eps = Decimal(10) ** (-(prec + 8))
        while abs(term) >= eps:
            term = -term * x2 / Decimal((2 * k) * (2 * k + 1))
            total += term
            k += 1
    with localcontext() as ctx:
        ctx.prec = prec
        return +total


def decimal_ln_interval(x_iv: DecimalInterval, prec: int = 70) -> DecimalInterval:
    """Rigorous natural logarithm interval for x >= 1 via 2*artanh((x-1)/(x+1))."""
    if x_iv.lo < 1:
        raise ValueError(f"decimal_ln_interval requires x >= 1, got lo={x_iv.lo}")
    work_prec = max(x_iv.prec, prec + 20)
    eps_stop = Decimal(10) ** (-(prec + 14))

    def ln_point_iv(u: Decimal) -> DecimalInterval:
        if u == 1:
            return DecimalInterval.from_int(0, work_prec)
        u_iv = DecimalInterval(u, u, work_prec)
        y_iv = (u_iv - 1) / (u_iv + 1)
        y2_iv = y_iv * y_iv
        term_iv = y_iv
        tot_iv = DecimalInterval.from_int(0, work_prec)
        for k in range(3000):
            with localcontext() as ctx:
                ctx.prec = work_prec
                ctx.rounding = ROUND_CEILING
                tail_ub = (Decimal(2) * term_iv.hi) / (
                    Decimal(2 * k + 1) * (Decimal(1) - y2_iv.hi)
                )
            if tail_ub < eps_stop:
                return 2 * tot_iv + DecimalInterval(Decimal(0), tail_ub, work_prec)
            tot_iv = tot_iv + term_iv / (2 * k + 1)
            term_iv = term_iv * y2_iv
        raise RuntimeError(f"decimal_ln_interval failed to converge for u={u}")

    lo_iv = ln_point_iv(x_iv.lo)
    hi_iv = ln_point_iv(x_iv.hi)
    return DecimalInterval(lo_iv.lo, hi_iv.hi, work_prec)


def decimal_ln(x: Decimal, prec: int = 70) -> Decimal:
    """Natural logarithm for x >= 1 via 2*artanh((x-1)/(x+1))."""
    val = decimal_ln_interval(DecimalInterval(x, x, prec + 20), prec=prec).midpoint()
    with localcontext() as ctx:
        ctx.prec = prec
        return +val


def build_bernoulli(max_even: int) -> list[Fraction]:
    b_nums = [Fraction(0)] * (max_even + 1)
    b_nums[0] = Fraction(1)
    for m in range(1, max_even + 1):
        s_b = Fraction(0)
        for k in range(m):
            s_b += math.comb(m + 1, k) * b_nums[k]
        b_nums[m] = -s_b / (m + 1)
    return b_nums


_BERNOULLI_CACHE = build_bernoulli(160)
_ZETA_IV_CACHE: dict[tuple[int, int, int, int], DecimalInterval] = {}


def decimal_zeta_interval(
    s: int,
    prec: int = 155,
    n_cut: int = 200,
    m_terms: int = 70,
) -> DecimalInterval:
    """Rigorous Euler--Maclaurin interval enclosure for Riemann zeta(s), integer s >= 2.

    The remainder after `m_terms` Bernoulli terms is strictly bracketed between 0 and
    the first omitted term. Raises RuntimeError if the remainder exceeds 10^-(prec+5).
    """
    cache_key = (s, prec, n_cut, m_terms)
    cached = _ZETA_IV_CACHE.get(cache_key)
    if cached is not None:
        return cached
    if s < 2:
        raise ValueError(f"decimal_zeta_interval requires integer s >= 2, got {s}")
    if 2 * (m_terms + 1) >= len(_BERNOULLI_CACHE):
        raise ValueError(f"m_terms={m_terms} exceeds _BERNOULLI_CACHE capacity")

    work_prec = prec + 20
    eps_req = Decimal(10) ** (-(prec + 5))
    eps_stop = Decimal(10) ** (-(prec + 14))

    if s * math.log10(2) > prec + 12:
        tot = DecimalInterval.from_int(1, work_prec) + DecimalInterval.from_int(
            2, work_prec
        ).pow_int(-s)
        with localcontext() as ctx:
            ctx.prec = work_prec
            ctx.rounding = ROUND_CEILING
            tail_ub = (Decimal(3) ** (-s)) + (Decimal(3) ** (1 - s)) / Decimal(s - 1)
        if tail_ub > eps_req:
            raise RuntimeError(
                f"decimal_zeta_interval(s={s}, prec={prec}) tail {tail_ub} exceeds 10^-{prec + 5}"
            )
        res = tot + DecimalInterval(Decimal(0), tail_ub, work_prec)
        _ZETA_IV_CACHE[cache_key] = res
        return res

    if s * math.log10(n_cut) > prec + 12:
        tot = DecimalInterval.from_int(0, work_prec)
        for n in range(1, n_cut + 1):
            tot = tot + DecimalInterval.from_int(n, work_prec).pow_int(-s)
        with localcontext() as ctx:
            ctx.prec = work_prec
            ctx.rounding = ROUND_CEILING
            tail_ub = (Decimal(n_cut) ** (1 - s)) / Decimal(s - 1)
        if tail_ub > eps_req:
            raise RuntimeError(
                f"decimal_zeta_interval(s={s}, prec={prec}) tail {tail_ub} exceeds 10^-{prec + 5}"
            )
        res = tot + DecimalInterval(Decimal(0), tail_ub, work_prec)
        _ZETA_IV_CACHE[cache_key] = res
        return res

    tot = DecimalInterval.from_int(0, work_prec)
    for n in range(1, n_cut):
        tot = tot + DecimalInterval.from_int(n, work_prec).pow_int(-s)
    n_iv = DecimalInterval.from_int(n_cut, work_prec)
    tot = tot + n_iv.pow_int(1 - s) / (s - 1) + n_iv.pow_int(-s) / 2

    rising = s
    fact = 2
    n_pow = n_iv.pow_int(-(s + 1))
    inv_n2 = n_iv.pow_int(-2)
    for k in range(1, m_terms + 2):
        b2k_iv = DecimalInterval.from_fraction(_BERNOULLI_CACHE[2 * k], work_prec)
        term_iv = ((b2k_iv * rising) / fact) * n_pow
        term_abs = max(abs(term_iv.lo), abs(term_iv.hi))
        if k == m_terms + 1 or term_abs < eps_stop:
            if term_abs > eps_req:
                raise RuntimeError(
                    f"decimal_zeta_interval(s={s}, prec={prec}, n_cut={n_cut}, m_terms={m_terms}) "
                    f"remainder {term_abs} exceeds 10^-{prec + 5}"
                )
            rem_iv = DecimalInterval(
                min(Decimal(0), term_iv.lo), max(Decimal(0), term_iv.hi), work_prec
            )
            res = tot + rem_iv
            _ZETA_IV_CACHE[cache_key] = res
            return res
        tot = tot + term_iv
        rising *= (s + 2 * k - 1) * (s + 2 * k)
        n_pow = n_pow * inv_n2
        fact *= (2 * k + 1) * (2 * k + 2)

    raise RuntimeError("Unreachable state in decimal_zeta_interval")


def decimal_zeta(s: int, prec: int = 155) -> Decimal:
    """High-precision Riemann zeta(s) for integer s >= 2 via rigorous Euler--Maclaurin."""
    val = decimal_zeta_interval(s, prec=prec).midpoint()
    with localcontext() as ctx:
        ctx.prec = prec
        return +val


def prime_zeta_interval(
    s: int,
    mu: list[int],
    prec: int = 175,
    n_cut: int = 200,
    m_terms: int = 70,
) -> DecimalInterval:
    """Rigorous interval for P(s) = sum_{k>=1} (mu(k)/k) * ln(zeta(ks)) with tail bound."""
    work_prec = prec + 20
    tot = DecimalInterval.from_int(0, work_prec)
    k_max = 0
    for k in range(1, len(mu)):
        if k * s > 620:
            break
        k_max = k
        if mu[k] == 0:
            continue
        zk_iv = decimal_zeta_interval(
            k * s, prec=prec + 10, n_cut=n_cut, m_terms=m_terms
        )
        ln_iv = decimal_ln_interval(zk_iv, prec=prec + 10)
        tot = tot + ln_iv * Fraction(mu[k], k)

    # Tail bound: |sum_{k > k_max} (mu(k)/k) * ln(zeta(ks))| <= sum_{k > k_max} (3/k) * 2^{-ks}
    # <= 3 / ((k_max + 1) * (1 - 2^{-s})) * 2^{-(k_max + 1)*s}
    with localcontext() as ctx:
        ctx.prec = work_prec
        ctx.rounding = ROUND_CEILING
        tail_ub = (Decimal(3) * (Decimal(2) ** (-(k_max + 1) * s))) / (
            Decimal(k_max + 1) * (Decimal(1) - Decimal(2) ** (-s))
        )
    return tot + DecimalInterval(-tail_ub, tail_ub, work_prec)


def compute_closed_form_intervals(
    prec: int = 175,
    n_cut: int = 200,
    m_terms: int = 70,
) -> dict[str, DecimalInterval]:
    """Evaluate rigorous intervals for V_d(P) (d=2..5), D_poly, and Sum_Ach 1/n."""
    mu = sieve_mobius(650)
    work_prec = prec + 20
    pi_iv = decimal_pi_interval(prec + 10)
    two_pi_iv = 2 * pi_iv

    v2 = pi_iv * prime_zeta_interval(2, mu, prec=prec, n_cut=n_cut, m_terms=m_terms)
    v3 = (
        Fraction(4, 3)
        * pi_iv
        * prime_zeta_interval(3, mu, prec=prec, n_cut=n_cut, m_terms=m_terms)
    )
    v4 = (
        Fraction(1, 2)
        * pi_iv.pow_int(2)
        * prime_zeta_interval(4, mu, prec=prec, n_cut=n_cut, m_terms=m_terms)
    )
    v5 = (
        Fraction(8, 15)
        * pi_iv.pow_int(2)
        * prime_zeta_interval(5, mu, prec=prec, n_cut=n_cut, m_terms=m_terms)
    )

    d_p3 = DecimalInterval.from_int(0, work_prec)
    d_z3 = DecimalInterval.from_int(0, work_prec)
    d_sq = DecimalInterval.from_int(0, work_prec)
    eps_stop = Decimal(10) ** (-(prec + 12))
    two_pi_2 = two_pi_iv.pow_int(2)
    pow_2pi = two_pi_2
    fact = 6  # (2*1 + 1)!
    sign = 1
    for m in range(1, 140):
        coeff_iv = (pow_2pi * sign) / fact
        coeff_abs = max(abs(coeff_iv.lo), abs(coeff_iv.hi))
        if m >= 10 and coeff_abs < eps_stop:
            tail_ub = Decimal(2) * coeff_abs
            rem_iv = DecimalInterval(-tail_ub, tail_ub, work_prec)
            d_p3 = d_p3 + rem_iv
            d_z3 = d_z3 + rem_iv
            d_sq = d_sq + rem_iv
            break
        pm_iv = prime_zeta_interval(
            2 * m, mu, prec=prec, n_cut=n_cut, m_terms=m_terms
        ) - Fraction(1, 1 << (2 * m))
        z2m_iv = decimal_zeta_interval(
            2 * m, prec=prec + 10, n_cut=n_cut, m_terms=m_terms
        )
        z4m_iv = decimal_zeta_interval(
            4 * m, prec=prec + 10, n_cut=n_cut, m_terms=m_terms
        )
        d_p3 = d_p3 + coeff_iv * pm_iv
        d_z3 = d_z3 + coeff_iv * (z2m_iv - 1 - Fraction(1, 1 << (2 * m)))
        d_sq = d_sq + coeff_iv * (z4m_iv - 1)
        pow_2pi = pow_2pi * two_pi_2
        fact *= (2 * m + 2) * (2 * m + 3)
        sign = -sign
    else:
        raise RuntimeError("D_poly series failed to converge")

    z2_iv = pi_iv.pow_int(2) / 6
    z3_iv = decimal_zeta_interval(3, prec=prec + 10, n_cut=n_cut, m_terms=m_terms)
    z6_iv = pi_iv.pow_int(6) / 945
    ach_iv = (z2_iv * z3_iv) / z6_iv - 1
    k_ach_max = 620
    for k in range(2, k_ach_max + 1):
        if mu[k] != 0:
            zk_iv = decimal_zeta_interval(
                k, prec=prec + 10, n_cut=n_cut, m_terms=m_terms
            )
            ach_iv = ach_iv + mu[k] * (zk_iv - 1)
    with localcontext() as ctx:
        ctx.prec = work_prec
        ctx.rounding = ROUND_CEILING
        ach_tail = Decimal(6) * (Decimal(2) ** (-(k_ach_max + 1)))
    ach_iv = ach_iv + DecimalInterval(-ach_tail, ach_tail, work_prec)

    return {
        "V2_primes": v2,
        "V3_primes": v3,
        "V4_primes": v4,
        "V5_primes": v5,
        "D_poly_odd_primes": d_p3,
        "D_poly_integers_ge3": d_z3,
        "D_poly_squares_ge4": d_sq,
        "achilles_reciprocal_sum": ach_iv,
    }


def compute_closed_form_constants(prec: int = 175) -> dict[str, Decimal]:
    """Evaluate V_d(P) (d=2..5), D_poly(P>=3), D_poly(Z>=3), D_poly(sq>=4), and Sum_Ach 1/n."""
    ivs = compute_closed_form_intervals(prec=prec)
    out: dict[str, Decimal] = {}
    with localcontext() as ctx:
        ctx.prec = prec
        for name, iv in ivs.items():
            out[name] = +iv.midpoint()
    return out


# =============================================================================
# Section 1: F_2 Polytope Volumes, Sharpness Counterexample, & Cut Polytopes
# =============================================================================


def _cut_vectors_of_graph(
    num_vertices: int, edges: list[tuple[int, int]]
) -> set[tuple[int, ...]]:
    """Return all cut vectors in {0, 1}^{|E|} of a graph on {0, ..., num_vertices-1}."""
    cuts: set[tuple[int, ...]] = set()
    for bits in itertools.product((0, 1), repeat=num_vertices - 1):
        assign = (0, *bits)
        cuts.add(tuple(assign[u] ^ assign[v] for u, v in edges))
    return cuts


def verify_section_1_polytopes(primes: list[int]) -> None:
    print(
        "[1/6] Verifying F_2 Demihypercubes, Hub-Join Sharpness (6,10,15), & Cut Polytopes CUT(K_{1,1,k})..."
    )

    # 1a. Odd corner-simplex disjointness & demihypercube volumes s=2..6
    expected_demi = {
        2: Fraction(0, 1),
        3: Fraction(1, 3),
        4: Fraction(2, 3),
        5: Fraction(13, 15),
        6: Fraction(43, 45),
    }
    for s, exp_vol in expected_demi.items():
        odd_verts = [v for v in itertools.product((0, 1), repeat=s) if sum(v) % 2 == 1]
        even_verts = [v for v in itertools.product((0, 1), repeat=s) if sum(v) % 2 == 0]
        assert len(odd_verts) == 1 << (s - 1)
        assert len(even_verts) == 1 << (s - 1)
        for i in range(len(odd_verts)):
            for j in range(i + 1, len(odd_verts)):
                d_h = sum(a != b for a, b in zip(odd_verts[i], odd_verts[j]))
                assert d_h >= 2, (s, odd_verts[i], odd_verts[j])
        for e in even_verts:
            for v in odd_verts:
                assert sum(abs(a - b) for a, b in zip(e, v)) >= 1
        vol = Fraction(1, 1) - Fraction(1 << (s - 1), math.factorial(s))
        assert vol == exp_vol, (s, vol, exp_vol)

    # 1b. Hub-Join Jacobian-Beta identity k!/(2k+1)!! = 2^k (k!)^2 / (2k+1)! for k=1..4
    expected_hub = {
        1: Fraction(1, 3),
        2: Fraction(2, 15),
        3: Fraction(2, 35),
        4: Fraction(8, 315),
    }
    for k, exp_v in expected_hub.items():
        dfac = 1
        for m in range(1, 2 * k + 2, 2):
            dfac *= m
        v1 = Fraction(math.factorial(k), dfac)
        v2 = Fraction((1 << k) * (math.factorial(k) ** 2), math.factorial(2 * k + 1))
        assert v1 == v2 == exp_v
        beta_exact = Fraction(1 << k, 1) * sum(
            Fraction((-1) ** j * math.comb(k, j), k + j + 1) for j in range(k + 1)
        )
        assert beta_exact == exp_v, (k, beta_exact, exp_v)
        t_fr = Fraction(1, 3)
        det_block = (1 - t_fr) * (-t_fr) - t_fr * (1 - t_fr)
        assert abs(det_block**k) == Fraction(1 << k, 1) * (t_fr**k) * ((1 - t_fr) ** k)

    # 1c. Sharpness counterexample (p_0, p_1, p_2) = (6, 10, 15):
    #     Multiplicatively independent over Z (det = -2 != 0), yet 6*10*15 = 30^2!
    #     Thus b = (6, 10, 15, 60, 90) has F_2-rank 2, only 4 vertices, and Vol_5 = 0 != 2/15.
    mat = [[1, 1, 0], [1, 0, 1], [0, 1, 1]]
    det_mat = (
        mat[0][0] * (mat[1][1] * mat[2][2] - mat[1][2] * mat[2][1])
        - mat[0][1] * (mat[1][0] * mat[2][2] - mat[1][2] * mat[2][0])
        + mat[0][2] * (mat[1][0] * mat[2][1] - mat[1][1] * mat[2][0])
    )
    assert det_mat == -2
    assert 6 * 10 * 15 == 30 * 30
    odd_primes = [p for p in primes if p > 31][:1500]
    bad_hub = (6, 10, 15, 60, 90)
    bad_corners = {
        tuple(0 if pow(b, (p - 1) // 2, p) == 1 else 1 for b in bad_hub)
        for p in odd_primes
    }
    assert len(bad_corners) == 4, len(bad_corners)
    assert all((c[0] ^ c[1] ^ c[2]) == 0 for c in bad_corners)

    # 1d. Legendre corner realization & vertex-for-vertex Cut-Polytope verification
    #     - Cycle cut space CUT(C_s) == h\gamma_s for s = 3, 4, 5
    #     - Complete tripartite graph cut space CUT(K_{1,1,k}) == Hub-Join for k = 1, 2, 3
    base_specs = [
        ((2, 3), 4),
        ((2, 8), 2),
        ((2, 3, 5), 8),
        ((2, 3, 6), 4),
        ((2, 3, 4), 4),
        ((2, 3, 18), 4),
        ((2, 3, 5, 7), 16),
        ((2, 3, 5, 30), 8),
        ((2, 3, 6, 5), 8),
        ((2, 3, 6, 10), 8),
        ((2, 3, 5, 6, 10), 8),
        ((2, 3, 5, 7, 6, 10, 14), 16),
    ]
    corner_sets: dict[tuple[int, ...], set[tuple[int, ...]]] = {}
    for bases, exp_corners in base_specs:
        corners = {
            tuple(0 if pow(b, (p - 1) // 2, p) == 1 else 1 for b in bases)
            for p in odd_primes
        }
        assert len(corners) == exp_corners, (bases, len(corners), exp_corners)
        corner_sets[bases] = corners

    # Verify (2, 3, 4): exact face x_3 = 0, while N_4^(1/2)(p) = 1/p lifts finite points
    assert all(c[2] == 0 for c in corner_sets[(2, 3, 4)])
    assert all(pow(4, (p - 1) // 2, p) == 1 for p in odd_primes[:50])

    # Cycle graphs C_s: edges (0, 1), (1, 2), ..., (s-1, 0) give even-weight cut space = h\gamma_s
    for s, bases in [(3, (2, 3, 6)), (4, (2, 3, 5, 30))]:
        c_edges = [(i, (i + 1) % s) for i in range(s)]
        assert corner_sets[bases] == _cut_vectors_of_graph(s, c_edges)
    c5_corners = {
        tuple(0 if pow(b, (p - 1) // 2, p) == 1 else 1 for b in (2, 3, 5, 7, 210))
        for p in odd_primes
    }
    assert c5_corners == _cut_vectors_of_graph(5, [(i, (i + 1) % 5) for i in range(5)])

    # Hub-Join K_{1,1,k}: vertices 0 (root), 1 (hub p_0), and leaves 2..k+1 (p_1..p_k).
    # Edge order matches b = (p_0, p_1..p_k, p_0*p_1..p_0*p_k):
    # (0,1), (0,2)..(0,k+1), (1,2)..(1,k+1)
    hub_tuples = {
        1: (2, 3, 6),
        2: (2, 3, 5, 6, 10),
        3: (2, 3, 5, 7, 6, 10, 14),
    }
    for k, bases in hub_tuples.items():
        k11k_edges = (
            [(0, 1)]
            + [(0, j) for j in range(2, k + 2)]
            + [(1, j) for j in range(2, k + 2)]
        )
        assert corner_sets[bases] == _cut_vectors_of_graph(k + 2, k11k_edges), k

    print(
        "  OK: Demihypercubes, Hub-Join sharpness (6,10,15), CUT(C_s), and CUT(K_{1,1,k}) (k=1..3) verified."
    )


# =============================================================================
# Section 2: Exact Arithmetic Borwein Integrals & Eternal Non-Breaking Theorem
# =============================================================================


def exact_borwein_ratio(a_list: list[int]) -> Fraction:
    """Exact rational (2/pi) * int_0^inf sinc(x) * prod_{a in a_list} sinc(x / a) dx."""
    inv_a = [Fraction(1, a) for a in a_list]
    if sum(inv_a) <= 1:
        return Fraction(1, 1)
    n = len(a_list)
    prod_a = 1
    for a in a_list:
        prod_a *= a
    denom = (1 << (n - 1)) * math.factorial(n)
    suffix = [Fraction(0, 1)] * (n + 1)
    for i in range(n - 1, -1, -1):
        suffix[i] = suffix[i + 1] + inv_a[i]

    deficit_sum = Fraction(0, 1)

    def dfs(idx: int, cur_sum: Fraction, sign: int) -> None:
        nonlocal deficit_sum
        if cur_sum + suffix[idx] <= 1:
            return
        if idx == n:
            if cur_sum > 1:
                deficit_sum += sign * ((cur_sum - 1) ** n)
            return
        dfs(idx + 1, cur_sum + inv_a[idx], sign)
        dfs(idx + 1, cur_sum - inv_a[idx], -sign)

    dfs(0, Fraction(0, 1), 1)
    return Fraction(1, 1) - (deficit_sum * prod_a / denom)


def first_crossing_corner_deficit(a_list: list[int]) -> Fraction:
    """Exact corner-simplex deficit prod(a_k)/(2^{n-1} n!) * (sum 1/a_k - 1)^n."""
    s = sum(Fraction(1, a) for a in a_list)
    a_max = max(a_list)
    assert s > 1
    assert s - Fraction(2, a_max) <= 1
    n = len(a_list)
    prod_a = 1
    for a in a_list:
        prod_a *= a
    return Fraction(prod_a, (1 << (n - 1)) * math.factorial(n)) * ((s - 1) ** n)


def verify_section_2_borwein(
    primes: list[int],
    om: list[int],
    closed_forms: dict[str, Decimal],
) -> dict[str, Fraction]:
    print(
        "[2/6] Verifying Exact Borwein Integrals, Corner-Simplex Identity, & Eternal Families..."
    )

    # 2a. Classic Borwein-Borwein (2001) control
    classic = exact_borwein_ratio([3, 5, 7, 9, 11, 13, 15])
    assert classic == Fraction(
        467807924713440738696537864469, 467807924720320453655260875000
    )

    # 2b. All primes starting at 2: breaks at p_3 = 5 with exact deficit 1/21600
    assert exact_borwein_ratio([2, 3]) == 1
    def_p235 = Fraction(1, 1) - exact_borwein_ratio([2, 3, 5])
    assert def_p235 == Fraction(1, 21600) == first_crossing_corner_deficit([2, 3, 5])

    # 2c. Odd primes: equals 1 through p = 23, breaks at p = 29
    odd_8 = [3, 5, 7, 11, 13, 17, 19, 23]
    sum_odd_8 = sum(Fraction(1, p) for p in odd_8)
    assert sum_odd_8 == Fraction(111429982, 111546435) < 1
    assert exact_borwein_ratio(odd_8) == 1
    odd_9 = [*odd_8, 29]
    def_odd29 = Fraction(1, 1) - exact_borwein_ratio(odd_9)
    assert def_odd29 == first_crossing_corner_deficit(odd_9)
    assert len(str(def_odd29.numerator)) == 70 and len(str(def_odd29.denominator)) == 82
    assert abs(float(def_odd29) - 1.820134830668e-12) < 1e-22
    cf_odd29 = pure_cf_of_fraction(def_odd29)
    assert cf_odd29[:6] == [0, 549409847639, 4, 2, 1, 2], cf_odd29[:8]

    # 2d. Semiprimes: equals 1 for 12 terms (4..34), breaks at s_13 = 35
    semis = [n for n in range(4, 2000) if om[n] == 2]
    assert semis[:13] == [4, 6, 9, 10, 14, 15, 21, 22, 25, 26, 33, 34, 35]
    sum_s12 = sum(Fraction(1, s) for s in semis[:12])
    assert sum_s12 == Fraction(15271237, 15315300) < 1
    assert exact_borwein_ratio(semis[:12]) == 1
    def_s13 = Fraction(1, 1) - exact_borwein_ratio(semis[:13])
    assert def_s13 == first_crossing_corner_deficit(semis[:13])
    assert len(str(def_s13.numerator)) == 73 and len(str(def_s13.denominator)) == 92
    assert abs(float(def_s13) - 4.462136896889e-19) < 1e-29

    # 2e. 3-almost primes: holds through k = 95 (a_95 = 399), breaks at k = 96 (a_96 = 402)
    a3 = [n for n in range(8, 2000) if om[n] == 3]
    s3_95 = sum(Fraction(1, v) for v in a3[:95])
    s3_96 = s3_95 + Fraction(1, a3[95])
    assert a3[94] == 399 and a3[95] == 402
    assert s3_95 < 1 < s3_96

    # 2f. Multiplicative Fibonacci: exact critical sum = 1 at [2, 3, 6], breaks at 18
    assert sum(Fraction(1, x) for x in [2, 3, 6]) == 1
    assert exact_borwein_ratio([2, 3, 6]) == 1
    def_fm4 = Fraction(1, 1) - exact_borwein_ratio([2, 3, 6, 18])
    assert def_fm4 == Fraction(1, 31104) == first_crossing_corner_deficit([2, 3, 6, 18])

    # 2g. Eternal Non-Breaking Theorem: closed forms & rigorous tail brackets < 1
    #     (i) Powerful n >= 4: 315 * zeta(3) / (2 * pi^4) - 1
    with localcontext() as ctx:
        ctx.prec = 60
        pi_d = decimal_pi(60)
        z3 = decimal_zeta(3, 60)
        pow_exact = (Decimal(315) * z3) / (Decimal(2) * (pi_d**4)) - Decimal(1)
        assert abs(pow_exact - Decimal("0.9435964368207592050570703626")) < Decimal(
            "1e-26"
        )

    #     (ii) Factorials n! >= 2: e - 2
    e_sum = sum(Fraction(1, math.factorial(n)) for n in range(2, 25)) + Fraction(
        2, math.factorial(25)
    )
    assert e_sum < Fraction(72, 100) < 1

    #     (iii) Squares n^2 >= 4: pi^2/6 - 1
    sq_ub = sum(Fraction(1, n * n) for n in range(2, 501)) + Fraction(1, 500)
    assert sq_ub < Fraction(65, 100) < 1

    #     (iv) Primorials P_n: sum_{k=1}^{15} 1/P_k + 2/P_15 < 0.705231 < 1
    pr_ub = Fraction(0, 1)
    primorial = 1
    for p in primes[:15]:
        primorial *= p
        pr_ub += Fraction(1, primorial)
    pr_ub += Fraction(2, primorial)
    assert pr_ub < Fraction(705231, 1000000) < 1

    #     (v) Consecutive prime products sum_{n>=1} 1/(p_n p_{n+1}) over primes <= 3*10^6 + tail bound
    #         Tail bound: for p_n >= P_last >= 5, sum_{n >= M} 1/(p_n p_{n+1}) < sum_{m >= P_last, gcd(m,6)=1} 1/m^2 < 1/(3*(P_last - 7))
    cp2_lo = sum(1.0 / (primes[i] * primes[i + 1]) for i in range(len(primes) - 1))
    p_last = primes[-1]
    cp2_tail = 1.0 / (3.0 * (p_last - 7))
    cp2_ub = cp2_lo + cp2_tail
    assert 0.3010931 < cp2_lo < cp2_ub < 0.3010934
    assert cp2_ub < 1.0

    #     (vi) Achilles reciprocal sum: exact closed form verified to >= 25 digits
    ach_exact = closed_forms["achilles_reciprocal_sum"]
    ach_ref = Decimal("0.0691320684158143383627190420")
    assert abs(ach_exact - ach_ref) < Decimal("1e-25"), (ach_exact, ach_ref)
    _powerful, achilles_300k = generate_powerful_and_achilles(300000)
    ach_trunc = sum(1.0 / a for a in achilles_300k)
    assert 0.06727 < ach_trunc < 0.06728 < float(ach_exact) < 1.0

    print(
        f"  OK: Borwein breaks (1/21600, 1/31104, odd p=29, semi s=35, a_96=402), "
        f"Achilles={str(ach_exact)[:18]}..., consec primes in [{cp2_lo:.7f}, {cp2_ub:.7f}]."
    )
    return {
        "borwein_primes_235": def_p235,
        "borwein_fib_mult_18": def_fm4,
        "borwein_odd_primes_29": def_odd29,
        "borwein_semiprimes_35": def_s13,
    }


# =============================================================================
# Section 3: Exact Disk Volume, LO-S Bias, Weyl Theorems, & Anti-Randomness CSV
# =============================================================================


def _linear_fixed_point_stats(
    alpha_int: int, scale: int, n: int
) -> tuple[float, float, float]:
    """Compute (V_disk/pi, ArcTV, rho1(c)) for {k * alpha} in exact integer arithmetic."""
    xs = [((k * alpha_int) % scale) / float(scale) for k in range(1, n + 1)]
    v_disk = sum(
        (xs[i] ** 2 + xs[i] * xs[i + 1] + xs[i + 1] ** 2) / 3.0 for i in range(n - 1)
    ) / (n - 1)
    arc_tv = sum(abs(xs[i + 1] - xs[i]) for i in range(n - 1)) / (n - 1)
    r = 0
    cs: list[int] = []
    for k in range(1, n + 1):
        s = r + ((k * alpha_int) % scale)
        if s >= scale:
            c = 1
            r = s - scale
        else:
            c = 0
            r = s
        cs.append(c)
    mc = sum(cs) / n
    vc = sum((c - mc) ** 2 for c in cs) / n
    rho1_c = (sum((cs[i] - mc) * (cs[i + 1] - mc) for i in range(n - 1)) / (n - 1)) / vc
    return v_disk, arc_tv, rho1_c


def _quadratic_fixed_point_stats(
    alpha_int: int, scale: int, n: int
) -> tuple[float, float, float]:
    """Compute (V_disk/pi, ArcTV, rho1(c)) for {k^2 * alpha} in exact integer arithmetic."""
    xs = [((k * k * alpha_int) % scale) / float(scale) for k in range(1, n + 1)]
    v_disk = sum(
        (xs[i] ** 2 + xs[i] * xs[i + 1] + xs[i + 1] ** 2) / 3.0 for i in range(n - 1)
    ) / (n - 1)
    arc_tv = sum(abs(xs[i + 1] - xs[i]) for i in range(n - 1)) / (n - 1)
    r = 0
    cs: list[int] = []
    for k in range(1, n + 1):
        s = r + ((k * k * alpha_int) % scale)
        if s >= scale:
            c = 1
            r = s - scale
        else:
            c = 0
            r = s
        cs.append(c)
    mc = sum(cs) / n
    vc = sum((c - mc) ** 2 for c in cs) / n
    rho1_c = (sum((cs[i] - mc) * (cs[i + 1] - mc) for i in range(n - 1)) / (n - 1)) / vc
    return v_disk, arc_tv, rho1_c


def verify_section_3_anti_randomness(primes: list[int]) -> None:
    print(
        "[3/6] Verifying Exact E^tr/MSSD Identity, LO-S Prime Bias, Weyl Theorems, & CSV Reproducibility..."
    )

    # 3a. Exact zero-error identity V_disk/pi == E_N^{tr}[X^2] - (1/6) MSSD_N
    n_seq = 1000
    odd_p = [p for p in primes if p >= _FIRST_ODD_PRIME]
    _powerful, achilles = generate_powerful_and_achilles(300000)

    def sqrt_f(x: int) -> float:
        r = math.isqrt(x)
        return 0.0 if r * r == x else math.sqrt(x) - r

    seqs = {
        "N2_inv_p": [pow(pow(2, -1, p), p, p) / p for p in odd_p[:n_seq]],
        "N2_half_p": [pow(2, (p - 1) // 2, p) / p for p in odd_p[:n_seq]],
        "sqrt_achilles": [sqrt_f(a) for a in achilles[:n_seq]],
        "weyl_phi": [
            (k * ((1.0 + math.sqrt(5.0)) / 2.0)) % 1.0 for k in range(1, n_seq + 1)
        ],
    }

    # The identity is checked on correctly rounded sums (math.fsum) so that it holds to
    # 1e-14 on every Python version: the plain float sum() of Python 3.11 is not
    # compensated (3.12 made it so) and drifts past 1e-14 at N = 100,000.
    for name, xs in seqs.items():
        m = len(xs)
        v_disk = math.fsum(
            (xs[i] ** 2 + xs[i] * xs[i + 1] + xs[i + 1] ** 2) / 3.0
            for i in range(m - 1)
        ) / (m - 1)
        e_tr = (math.fsum(x * x for x in xs) - 0.5 * (xs[0] ** 2 + xs[-1] ** 2)) / (m - 1)
        mssd = math.fsum((xs[i + 1] - xs[i]) ** 2 for i in range(m - 1)) / (m - 1)
        assert abs(v_disk - (e_tr - mssd / 6.0)) < 1e-14, (
            name,
            v_disk,
            e_tr - mssd / 6.0,
        )
        if name == "N2_inv_p":
            assert abs(v_disk - 0.25) < 2e-3
        elif name == "sqrt_achilles":
            assert abs(v_disk - 11.0 / 36.0) < 0.015

    # 3b. Conditional 5/12 vs real Lemke Oliver--Soundararajan (2016) bias in N_2^{(1/2)}(p)
    #     Report N = 2000, 50000, 100000 and explicitly assert negative bias rho1 < -0.09, V_disk/pi < 0.410 < 5/12
    for n_los in (2000, 50000, 100000):
        ps = odd_p[:n_los]
        xs = [pow(2, (p - 1) // 2, p) / p for p in ps]
        v_disk = math.fsum(
            (xs[i] ** 2 + xs[i] * xs[i + 1] + xs[i + 1] ** 2) / 3.0
            for i in range(n_los - 1)
        ) / (n_los - 1)
        mu = sum(xs) / n_los
        var = sum(x * x for x in xs) / n_los - mu * mu
        rho1 = (
            sum((xs[i] - mu) * (xs[i + 1] - mu) for i in range(n_los - 1)) / (n_los - 1)
        ) / var
        e_tr = (math.fsum(x * x for x in xs) - 0.5 * (xs[0] ** 2 + xs[-1] ** 2)) / (n_los - 1)
        mssd = math.fsum((xs[i + 1] - xs[i]) ** 2 for i in range(n_los - 1)) / (n_los - 1)
        assert abs(v_disk - (e_tr - mssd / 6.0)) < 1e-14  # correctly rounded sums, as in 3a
        assert abs(v_disk - (5.0 + rho1) / 12.0) < 2e-3, (n_los, v_disk, rho1)
        assert -0.16 < rho1 < -0.09, (n_los, rho1)
        assert -1.6 < rho1 * math.log(ps[-1]) < -1.3, (n_los, rho1 * math.log(ps[-1]))
        assert v_disk < 0.410
        assert (_FIVE_TWELFTHS - v_disk) > 0.007

    # 3c. New Linear & Quadratic Weyl Theorems (exact fixed-point arithmetic at N = 100,000)
    scale = 10**30
    phi_m1 = (math.isqrt(5 * scale * scale) - scale) // 2
    sqrt2_m1 = math.isqrt(2 * scale * scale) - scale
    n_weyl = 100000
    for a_int in (phi_m1, sqrt2_m1):
        alpha = a_int / float(scale)
        v_d, arc_tv, rho1_c = _linear_fixed_point_stats(a_int, scale, n_weyl)
        assert abs(v_d - (1.0 / 3.0 - alpha * (1.0 - alpha) / 6.0)) < 1e-4
        assert abs(arc_tv - 2.0 * alpha * (1.0 - alpha)) < 1e-4
        assert abs(rho1_c - (-2.0 * alpha * (1.0 - alpha))) < 5e-3

    # Quadratic Weyl stealth-order theorem for {k^2 * phi}: V_disk/pi -> 11/36, ArcTV -> 1/3, rho1(c) -> -1/3
    v_dq, arc_q, rho1_q = _quadratic_fixed_point_stats(phi_m1, scale, n_weyl)
    assert abs(v_dq - 11.0 / 36.0) < 1e-3
    assert abs(arc_q - 1.0 / 3.0) < 1e-3
    assert abs(rho1_q - (-1.0 / 3.0)) < 5e-3

    # Counterexample distinguishing rho1(c) = 2*E|X_k + X_{k+1} - 1| - 1 from -ArcTV:
    # For Y = 1 - X with X ~ U[0,1), E|X + Y - 1| = 0 => rho1(c) = -1, while ArcTV_pair = E|1 - 2X| = 1/2.
    rng_ce = random.Random(17)
    r_ce = 0.0
    cs_ce: list[int] = []
    arc_pair = 0.0
    n_ce = 50000
    prev_x = 0.0
    for step in range(n_ce):
        if step % 2 == 0:
            x = rng_ce.random()
            prev_x = x
        else:
            x = 1.0 - prev_x
            arc_pair += abs(x - prev_x)
        s = r_ce + x
        c = 1 if s >= 1.0 else 0
        r_ce = s - c
        cs_ce.append(c)
    mc_ce = sum(cs_ce) / n_ce
    vc_ce = sum((c - mc_ce) ** 2 for c in cs_ce) / n_ce
    even_cov = sum(
        (cs_ce[i] - mc_ce) * (cs_ce[i + 1] - mc_ce) for i in range(0, n_ce - 1, 2)
    ) / (n_ce // 2)
    assert abs((even_cov / vc_ce) - (-1.0)) < 0.02
    assert abs((arc_pair / (n_ce // 2)) - 0.5) < 0.01

    # 3d. Model-A carry descent identity c_k == (r_k < r_{k-1}), rho_1 = -1/3, rho_{2,3} = 0
    rng = random.Random(20261207)
    m_mc = 100000
    r = 0.0
    cs_mc: list[int] = []
    for _ in range(m_mc):
        x = rng.random()
        s = r + x
        c = 1 if s >= 1.0 else 0
        r_new = s - c
        assert c == (1 if r_new < r else 0)
        r = r_new
        cs_mc.append(c)
    mc = sum(cs_mc) / m_mc
    vc = sum((c - mc) ** 2 for c in cs_mc) / m_mc
    for lag, target in [(1, -1.0 / 3.0), (2, 0.0), (3, 0.0)]:
        cov = sum(
            (cs_mc[i] - mc) * (cs_mc[i + lag] - mc) for i in range(m_mc - lag)
        ) / (m_mc - lag)
        assert abs((cov / vc) - target) < 0.015

    # 3e. Exact 3D torus plane relations for {k^2 * phi} and RANDU
    with localcontext() as ctx:
        ctx.prec = 50
        phi_d = (Decimal(1) + Decimal(5).sqrt()) / Decimal(2)
        two_phi_mod1 = (Decimal(2) * phi_d) % Decimal(1)
        max_qw_err = Decimal(0)
        for k in range(1, 5000):
            x0 = (Decimal(k * k) * phi_d) % Decimal(1)
            x1 = (Decimal((k + 1) ** 2) * phi_d) % Decimal(1)
            x2 = (Decimal((k + 2) ** 2) * phi_d) % Decimal(1)
            res = (x2 - Decimal(2) * x1 + x0 - two_phi_mod1) % Decimal(1)
            err = min(res, Decimal(1) - res)
            max_qw_err = max(max_qw_err, err)
        assert max_qw_err < Decimal("1e-35"), max_qw_err

    assert (65539 - 3) ** 2 % (1 << 31) == 0
    xr = 1
    r_seq: list[int] = []
    for _ in range(5000):
        xr = (65539 * xr) & 0x7FFFFFFF
        r_seq.append(xr)
    for i in range(len(r_seq) - 2):
        assert (r_seq[i + 2] - 6 * r_seq[i + 1] + 9 * r_seq[i]) % (1 << 31) == 0

    # 3f. Reproducibility check against `antirandom_table.py` and committed CSV SHA-256
    if str(PAPER_DIR) not in sys.path:
        sys.path.insert(0, str(PAPER_DIR))
    import antirandom_table

    assert CSV_PATH.is_file(), f"Missing committed CSV: {CSV_PATH}"
    expected_csv = antirandom_table.render_csv(antirandom_table.build_antirandom_rows())
    actual_csv = CSV_PATH.read_text(encoding="utf-8")
    assert actual_csv == expected_csv, (
        "paper14_antirandom_table.csv does not match deterministic generator"
    )
    csv_sha = hashlib.sha256(actual_csv.encode("utf-8")).hexdigest()
    assert (
        csv_sha == "a3f43c531216ce01d614011019c21d6233e3c108697acda7c0664a478de82856"
    ), csv_sha

    curves = antirandom_table.lcg_power_curve()
    randu_pts = curves["RANDU (mod 2^31)"]
    small_pts = curves["Small LCG (5*x mod 128)"]
    assert all(p > 0.15 for _n, p, _f in randu_pts), randu_pts
    assert randu_pts[-1][2] > 4000.0 and randu_pts[-1][2] > randu_pts[0][2], randu_pts
    assert (
        small_pts[0][1] > 0.5 and small_pts[-2][1] < 0.01 and small_pts[-1][1] < 1e-4
    ), small_pts

    print(
        "  OK: E^tr/MSSD, LO-S bias, linear/quadratic Weyl theorems, 3D planes, power curves, & CSV sha256 verified."
    )


# =============================================================================
# Section 4: Eternal Finite-Slip Polygon Locking Theorem & Exact Closed Forms
# =============================================================================


def verify_section_4_polygon_locking(
    primes: list[int],
    closed_forms: dict[str, Decimal],
) -> None:
    print("[4/6] Verifying Eternal Polygon Locking, tex:493 Numbers, & Closed Forms...")

    with localcontext() as ctx:
        ctx.prec = 60
        pi_d = decimal_pi(60)
        two_pi = Decimal(2) * pi_d

        odd_primes = [p for p in primes if p >= _FIRST_ODD_PRIME]
        p_cut = odd_primes[1999]  # 17393
        s_part = Decimal(0)
        r_a = Decimal(0)
        slips_p: list[tuple[int, int]] = []
        s_at_3 = Decimal(0)
        s_at_4 = Decimal(0)
        r_at_4 = Decimal(0)

        for idx, p in enumerate(odd_primes[:2000], 1):
            val = (Decimal(p) / two_pi) * decimal_sin(two_pi / Decimal(p), 55)
            s_part += Decimal(1) - val
            s = r_a + val
            c = 1 if s >= Decimal(1) else 0
            r_a = s - Decimal(c)
            if c == 0:
                slips_p.append((idx, p))
            if idx == 3:
                s_at_3 = s_part
            if idx == 4:
                s_at_4 = s_part
                r_at_4 = r_a

        tail_ub = (Decimal(2) * pi_d * pi_d / Decimal(3)) / Decimal(p_cut)
        d_lo = s_part
        d_hi = s_part + tail_ub
        assert Decimal("1.159107") < d_lo < d_hi < Decimal("1.159486")
        assert slips_p == [(1, 3), (4, 11)], slips_p

        # Assert ALL four numbers fixed in tex:493!
        assert abs(s_at_3 - Decimal("0.9586501841")) < Decimal("1e-9"), s_at_3
        assert abs(s_at_4 - Decimal("1.0121479402")) < Decimal("1e-9"), s_at_4
        assert abs(r_at_4 - Decimal("0.9878520598")) < Decimal("1e-9"), r_at_4
        rem_def_ub = d_hi - s_at_4
        rem_exact = closed_forms["D_poly_odd_primes"] - s_at_4
        assert Decimal("0.146") < rem_exact < rem_def_ub < Decimal("0.14734") < r_at_4
        assert abs(rem_exact - Decimal("0.1469946203")) < Decimal("1e-9"), rem_exact

        # Verify closed forms to >= 25 digits
        assert abs(
            closed_forms["D_poly_odd_primes"] - Decimal("1.15914256051465448527528759")
        ) < Decimal("1e-25")
        assert abs(
            closed_forms["D_poly_integers_ge3"]
            - Decimal("2.36097130234127516362559286")
        ) < Decimal("1e-25")
        assert abs(
            closed_forms["D_poly_squares_ge4"] - Decimal("0.49161317055905920160683273")
        ) < Decimal("1e-25")

    # Verify slip counts on integers (3), semiprimes up to 3*10^6 (1), squares (1)
    def check_family_slips(
        seq: list[int],
        expected_slips: list[tuple[int, int]],
        expected_ceil: int,
    ) -> tuple[float, float]:
        r_cur = 0.0
        slips: list[tuple[int, int]] = []
        tot = 0.0
        two_pi_f = 2.0 * math.pi
        for idx, n in enumerate(seq, 1):
            if n < _SMALL_SIN_CUTOFF:
                val = (n / two_pi_f) * math.sin(two_pi_f / n)
                eps = 1.0 - val
            else:
                u2 = (two_pi_f / n) ** 2
                eps = u2 / 6.0 * (1.0 - u2 / 20.0 * (1.0 - u2 / 42.0))
                val = 1.0 - eps
            tot += eps
            s = r_cur + val
            c = 1 if s >= 1.0 else 0
            r_cur = s - c
            if c == 0:
                slips.append((idx, n))
        tb = (2.0 * math.pi**2 / 3.0) / seq[-1]
        assert math.ceil(tot) == math.ceil(tot + tb) == expected_ceil, (
            tot,
            tot + tb,
            expected_ceil,
        )
        assert slips == expected_slips, (slips, expected_slips)
        return tot, tot + tb

    # Generate all semiprimes <= 3*10^6 directly from primes
    n_semi_max = 3_000_000
    semis_list: list[int] = []
    for i, p in enumerate(primes):
        if p * p > n_semi_max:
            break
        lim_q = n_semi_max // p
        for j in range(i, len(primes)):
            q = primes[j]
            if q > lim_q:
                break
            semis_list.append(p * q)
    semis_list.sort()

    check_family_slips(list(range(3, 25000)), [(1, 3), (3, 5), (16, 18)], 3)
    semi_lo, semi_hi = check_family_slips(semis_list, [(1, 4)], 1)
    assert 0.864472 < semi_lo < semi_hi < 0.864475, (semi_lo, semi_hi)
    check_family_slips([n * n for n in range(2, 5000)], [(1, 4)], 1)

    print(
        f"  OK: Polygon locking verified; tex:493 tail={float(rem_exact):.6f} (<0.14734 < r_4={float(r_at_4):.6f}); "
        f"semiprimes in [{semi_lo:.6f}, {semi_hi:.6f}]."
    )


# Classical convergents of pi: 103993/33102 < pi < 355/113 (rechecked by _machin_pi_bounds).
_PI_LO = Fraction(103993, 33102)
_PI_HI = Fraction(355, 113)


def _machin_pi_bounds() -> tuple[Fraction, Fraction]:
    """Exact lo < pi < hi from pi = 16 arctan(1/5) - 4 arctan(1/239) (alternating partial sums)."""

    def atan_inv(x: int, n_terms: int) -> Fraction:
        return sum(
            (Fraction((-1) ** k, (2 * k + 1) * x ** (2 * k + 1)) for k in range(n_terms)),
            Fraction(0),
        )

    return 16 * atan_inv(5, 12) - 4 * atan_inv(239, 3), 16 * atan_inv(5, 11) - 4 * atan_inv(239, 4)


def _polygon_eps_bounds(n: int) -> tuple[Fraction, Fraction]:
    """Exact lo < 1 - sin(u)/u < hi for u = 2*pi/n, n >= 3 (six- and five-term Taylor partial sums)."""

    def term(m: int, pi: Fraction) -> Fraction:
        return (2 * pi / n) ** (2 * m) / math.factorial(2 * m + 1)

    lo = sum((term(m, _PI_LO) if m % 2 else -term(m, _PI_HI) for m in range(1, 7)), Fraction(0))
    hi = sum((term(m, _PI_HI) if m % 2 else -term(m, _PI_LO) for m in range(1, 6)), Fraction(0))
    return lo, hi


def _ceil_fraction(x: Fraction) -> int:
    return -(-x.numerator // x.denominator)


def _certify_family_slips(
    seq: list[int], tail_hi: Fraction, expected_slips: list[tuple[int, int]], expected_total: int
) -> tuple[Fraction, Fraction]:
    """Certify Z(N) = ceil(S_N) slip positions on a prefix and the final count ceil(D) exactly."""
    s_lo = s_hi = Fraction(0)
    slips: list[tuple[int, int]] = []
    prev = 0
    for k, n in enumerate(seq, 1):
        lo, hi = _polygon_eps_bounds(n)
        s_lo += lo
        s_hi += hi
        z = _ceil_fraction(s_lo)
        assert z == _ceil_fraction(s_hi), (k, n)
        if z > prev:
            slips.append((k, n))
        prev = z
    d_hi = s_hi + tail_hi
    assert _ceil_fraction(d_hi) == prev == expected_total, (prev, expected_total)
    assert slips == expected_slips, slips
    return s_lo, d_hi


def verify_section_4b_polygon_exact_certificates(primes: list[int]) -> None:
    print("[4b/6] Exact rational certificates: uniform bound 1 <= Z(inf) <= 3 and family slip counts...")
    pi_lo, pi_hi = _machin_pi_bounds()
    assert _PI_LO < pi_lo < pi_hi < _PI_HI
    # Uniform bound: D < (2 pi^2/3)(1/9 + 1/3) = 8 pi^2/27 < 3872/1323 < 3 for every sequence.
    assert Fraction(8, 27) * Fraction(22, 7) ** 2 == Fraction(3872, 1323) < 3
    assert Fraction(8, 27) * _PI_HI**2 < Fraction(3872, 1323)
    # Coarse lower bound for Z_{>=3} with 3.14 < pi < 22/7 and two Taylor terms.
    low20 = sum(
        (2 * Fraction(314, 100) / n) ** 2 / 6 - (2 * Fraction(22, 7) / n) ** 4 / 120 for n in range(3, 21)
    )
    assert low20 > 2
    tail_coef = Fraction(2, 3) * _PI_HI**2
    z_lo, z_hi = _certify_family_slips(list(range(3, 21)), tail_coef / 20, [(1, 3), (3, 5), (16, 18)], 3)
    assert Fraction("2.0404") < z_lo and z_hi < Fraction("2.3696")
    odd = [p for p in primes if 3 <= p < 200]
    p_lo, p_hi = _certify_family_slips(odd, tail_coef / 199, [(1, 3), (4, 11)], 2)
    assert Fraction("1.1541") < p_lo and p_hi < Fraction("1.1874")
    _, sq_hi = _certify_family_slips([m * m for m in range(2, 31)], tail_coef / (3 * 30**3), [(1, 4)], 1)
    assert sq_hi < Fraction("0.4917")
    semis_1000 = sorted(
        p * q for i, p in enumerate(primes) if p * p <= 1000 for q in primes[i:] if p * q <= 1000
    )
    _, se_hi = _certify_family_slips(semis_1000, tail_coef / 1000, [(1, 4)], 1)
    assert se_hi < Fraction("0.8694")

    # Semiprimes up to 3*10^6: integer-scaled sums of s^(-2m), m <= 6, scale 2^330 (no floats).
    n_semi_max = 3_000_000
    half = n_semi_max // 2
    sieve = bytearray(b"\x01") * (half + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, math.isqrt(half) + 1):
        if sieve[i]:
            sieve[i * i :: i] = bytearray(len(range(i * i, half + 1, i)))
    plist = [i for i, flag in enumerate(sieve) if flag]
    scale = 1 << 330
    a_lo = [0] * 7
    a_hi = [0] * 7
    count = 0
    for i, p in enumerate(plist):
        if p * p > n_semi_max:
            break
        for j in range(i, len(plist)):
            s = p * plist[j]
            if s > n_semi_max:
                break
            count += 1
            s2 = s * s
            pw = 1
            for m in range(1, 7):
                pw *= s2
                quo, rem = divmod(scale, pw)
                a_lo[m] += quo
                a_hi[m] += quo + (rem != 0)

    def coef(m: int, pi: Fraction) -> Fraction:
        return (2 * pi) ** (2 * m) / math.factorial(2 * m + 1)

    part_lo = sum(
        (coef(m, _PI_LO) * Fraction(a_lo[m], scale) if m % 2 else -coef(m, _PI_HI) * Fraction(a_hi[m], scale)
         for m in range(1, 7)),
        Fraction(0),
    )
    part_hi = sum(
        (coef(m, _PI_HI) * Fraction(a_hi[m], scale) if m % 2 else -coef(m, _PI_LO) * Fraction(a_lo[m], scale)
         for m in range(1, 6)),
        Fraction(0),
    )
    tail = tail_coef / n_semi_max
    assert tail < Fraction("2.20e-6")
    assert Fraction("0.8644722") < part_lo < part_hi < Fraction("0.8644725")
    assert Fraction("0.864472") < part_lo and part_hi + tail < Fraction("0.864475")
    print(
        f"  OK: D < 3872/1323 < 3 for every sequence; exact slip certificates for Z>=3 (3), odd primes (2), "
        f"squares and semiprimes (1); {count:,} semiprimes <= 3*10^6 enclose D in "
        f"[{float(part_lo):.7f}, {float(part_hi + tail):.7f}]."
    )


# =============================================================================
# Section 5: Geometric Integer Feedback (Pythagorean 24-Divisibility & N_b^[2])
# =============================================================================


def verify_section_5_geometric_feedback(primes: list[int]) -> None:
    print(
        "[5/6] Verifying Pythagorean Prime-Area 24-Divisibility & Modular Feedback..."
    )
    odd_p = [p for p in primes if p >= 5][:400]
    g_all = 0
    eq2_2 = 0
    for i in range(len(odd_p) - 1):
        p, q = odd_p[i], odd_p[i + 1]
        area = p * q * (q * q - p * p)
        assert area % 24 == 0, (p, q, area)
        g_all = math.gcd(g_all, area)
        if pow(2, area * area, area) == pow(2, area, area):
            eq2_2 += 1
    assert g_all == 24
    assert eq2_2 / (len(odd_p) - 1) < 0.03
    print(
        f"  OK: 24 | p_n p_{{n+1}}(p_{{n+1}}^2 - p_n^2) for 399 pairs (gcd=24); collapse {eq2_2}/{len(odd_p) - 1}."
    )


# =============================================================================
# Section 6: Secondary Differential Cross-Check & JSON Certificate Verification
# =============================================================================


def verify_unit_zeta_and_intervals(
    primes: list[int],
    closed_form_ivs: dict[str, DecimalInterval],
    prec: int = 175,
    n_cut: int = 200,
    m_terms: int = 70,
) -> dict[str, dict[str, object]]:
    """Unit tests for zeta(2,4,6), stopping error, and independent consistency."""
    print(
        "[0/6] Running unit tests for rigorous Euler--Maclaurin zeta & interval consistency..."
    )
    zeta_prec = 160 if prec >= 175 else prec
    pi_iv = decimal_pi_interval(prec=zeta_prec + 5)
    expected_zeta = {
        2: pi_iv.pow_int(2) / 6,
        4: pi_iv.pow_int(4) / 90,
        6: pi_iv.pow_int(6) / 945,
    }
    tol_check = Decimal("1e-150") if prec >= 175 else Decimal(10) ** (-(prec - 10))
    for s_even, ex_iv in expected_zeta.items():
        z_iv = decimal_zeta_interval(
            s_even, prec=zeta_prec, n_cut=n_cut, m_terms=m_terms
        )
        assert z_iv.overlaps(ex_iv), (
            f"zeta({s_even}) interval does not overlap pi^{s_even} identity"
        )
        with localcontext() as ctx:
            ctx.prec = zeta_prec + 20
            diff = abs(z_iv.midpoint() - ex_iv.midpoint())
        assert diff < tol_check, f"zeta({s_even}) error {diff} >= {tol_check}"

    # Rigorous outward-rounded pow_int unit tests (signs, zero-crossing, negative powers, random Fractions)
    for bad_iv in (
        DecimalInterval.from_int(0, 10),
        DecimalInterval(Decimal(-2), Decimal(3), 10),
        DecimalInterval(Decimal(-2), Decimal(0), 10),
        DecimalInterval(Decimal(0), Decimal(2), 10),
    ):
        for neg_exp in (-1, -2, -5):
            try:
                bad_iv.pow_int(neg_exp)
            except ZeroDivisionError:
                pass
            else:
                raise AssertionError(
                    f"Expected ZeroDivisionError for {bad_iv}.pow_int({neg_exp})"
                )

    straddle = DecimalInterval(Decimal(-2), Decimal(3), 10)
    assert straddle.pow_int(0) == DecimalInterval.from_int(1, 10)
    assert straddle.pow_int(2) == DecimalInterval(Decimal(0), Decimal(9), 10)
    assert straddle.pow_int(3) == DecimalInterval(Decimal(-8), Decimal(27), 10)
    assert DecimalInterval(Decimal(-3), Decimal(2), 10).pow_int(2) == DecimalInterval(
        Decimal(0), Decimal(9), 10
    )
    neg_iv = DecimalInterval(Decimal(-3), Decimal(-2), 20)
    neg_inv2 = neg_iv.pow_int(-2)
    assert Fraction(neg_inv2.lo) <= Fraction(1, 9)
    assert Fraction(1, 4) <= Fraction(neg_inv2.hi)
    neg_inv3 = neg_iv.pow_int(-3)
    assert Fraction(neg_inv3.lo) <= Fraction(-1, 8)
    assert Fraction(-1, 27) <= Fraction(neg_inv3.hi)

    rng_pow = random.Random(20261209)
    for _ in range(500):
        rand_prec = rng_pow.choice((6, 10, 18, 35))
        a = Fraction(rng_pow.randint(-50, 50), rng_pow.randint(1, 17))
        b = a + Fraction(rng_pow.randint(0, 40), rng_pow.randint(1, 13))
        lo_d = DecimalInterval.from_fraction(a, rand_prec).lo
        hi_d = DecimalInterval.from_fraction(b, rand_prec).hi
        iv = DecimalInterval(lo_d, hi_d, rand_prec)
        n_exp = rng_pow.randint(-12, 12)
        if n_exp < 0 and lo_d <= 0 <= hi_d:
            continue
        res = iv.pow_int(n_exp)
        samples = [a, b, (a + b) / 2]
        if a <= 0 <= b and n_exp >= 0:
            samples.append(Fraction(0))
        for q in samples:
            exact = Fraction(1) if n_exp == 0 else q**n_exp
            assert Fraction(res.lo) <= exact <= Fraction(res.hi), (
                f"pow_int enclosure failed for [{a}, {b}]**{n_exp} at prec={rand_prec}"
            )
        if lo_d < 0 < hi_d and n_exp > 0 and n_exp % 2 == 0:
            assert res.lo == Decimal(0)

    # Rigorous stopping check: insufficient parameters must raise RuntimeError
    try:
        decimal_zeta_interval(2, prec=160, n_cut=10, m_terms=5)
    except RuntimeError:
        pass
    else:
        raise AssertionError(
            "Expected RuntimeError when Euler-Maclaurin remainder exceeds 10^-(prec+5)"
        )

    # Independent prime-zeta consistency: Mobius-log interval vs direct prime sum + integral tail
    mu = sieve_mobius(650)
    p_max = primes[-1]
    for s in (2, 3, 4, 5):
        pz_iv = prime_zeta_interval(s, mu, prec=prec, n_cut=n_cut, m_terms=m_terms)
        with localcontext() as ctx:
            ctx.prec = 40
            ctx.rounding = ROUND_FLOOR
            s_lo = sum(Decimal(1) / (Decimal(p) ** s) for p in primes)
            ctx.rounding = ROUND_CEILING
            s_hi = sum(Decimal(1) / (Decimal(p) ** s) for p in primes)
            tail_ub = (Decimal(p_max) ** (1 - s)) / Decimal(s - 1)
            direct_hi = s_hi + tail_ub
        assert pz_iv.hi >= s_lo and pz_iv.lo <= direct_hi, (
            f"P({s}) inconsistent with direct prime sum"
        )

    # Independent closed-form consistency via alternative Euler-Maclaurin cutoff
    alt_n_cut = n_cut + 40
    alt_m_terms = m_terms + 5
    alt_ivs = compute_closed_form_intervals(
        prec=prec, n_cut=alt_n_cut, m_terms=alt_m_terms
    )
    indep_refs: dict[str, dict[str, object]] = {}
    for label, iv in closed_form_ivs.items():
        alt_iv = alt_ivs[label]
        assert iv.overlaps(alt_iv), f"Independent EM interval mismatch for {label}"
        assert iv.width() < tol_check, (
            f"Bracket width too large for {label}: {iv.width()}"
        )
        indep_refs[label] = {
            "method": f"Euler-Maclaurin (n_cut={alt_n_cut}, m_terms={alt_m_terms}, prec={prec})",
            "value_approx": f"{alt_iv.midpoint():.20f}",
            "overlaps_bracket": True,
        }

    mpmath_checked = False
    if importlib.util.find_spec("mpmath") is not None:
        import mpmath

        mp_dps = prec + 35
        mp_nstr = prec + 10
        mp_tol = Decimal("1e-165") if prec >= 175 else Decimal(10) ** (-(prec - 5))
        with mpmath.workdps(mp_dps):
            pi_m = mpmath.pi
            two_pi_m = 2 * pi_m
            mp_vals = {
                "V2_primes": pi_m * mpmath.primezeta(2),
                "V3_primes": (mpmath.mpf(4) / 3) * pi_m * mpmath.primezeta(3),
                "V4_primes": (mpmath.mpf(1) / 2) * (pi_m**2) * mpmath.primezeta(4),
                "V5_primes": (mpmath.mpf(8) / 15) * (pi_m**2) * mpmath.primezeta(5),
                "D_poly_odd_primes": mpmath.fsum(
                    ((-1) ** (m + 1))
                    * (two_pi_m ** (2 * m))
                    / mpmath.factorial(2 * m + 1)
                    * (mpmath.primezeta(2 * m) - mpmath.mpf(2) ** (-2 * m))
                    for m in range(1, 140)
                ),
                "D_poly_integers_ge3": mpmath.fsum(
                    ((-1) ** (m + 1))
                    * (two_pi_m ** (2 * m))
                    / mpmath.factorial(2 * m + 1)
                    * (mpmath.zeta(2 * m) - 1 - mpmath.mpf(2) ** (-2 * m))
                    for m in range(1, 140)
                ),
                "D_poly_squares_ge4": mpmath.fsum(
                    ((-1) ** (m + 1))
                    * (two_pi_m ** (2 * m))
                    / mpmath.factorial(2 * m + 1)
                    * (mpmath.zeta(4 * m) - 1)
                    for m in range(1, 140)
                ),
                "achilles_reciprocal_sum": (
                    315 * mpmath.zeta(3) / (2 * (pi_m**4))
                    - 1
                    + mpmath.fsum(
                        mu[k] * (mpmath.zeta(k) - 1)
                        for k in range(2, 650)
                        if mu[k] != 0
                    )
                ),
            }
            for label, val in mp_vals.items():
                iv = closed_form_ivs[label]
                diff = abs(Decimal(mpmath.nstr(val, mp_nstr)) - iv.midpoint())
                assert diff < mp_tol, (label, diff)
        mpmath_checked = True

    print(
        f"  OK: zeta(2,4,6) verified to >={prec - 25} digits, stopping guard tested, and all 8 intervals cross-checked "
        f"(mpmath_ref={mpmath_checked})."
    )
    return indep_refs


def build_certificates(
    closed_form_ivs: dict[str, DecimalInterval],
    borwein_deficits: dict[str, Fraction],
    indep_refs: dict[str, dict[str, object]],
) -> dict[str, object]:
    """Build deterministic `ceexp` strict-maximal certificates across both backends."""
    repo_src = Path(__file__).resolve().parents[2] / "src"
    if repo_src.is_dir() and str(repo_src) not in sys.path:
        sys.path.insert(0, str(repo_src))
    from ceexp import __version__ as ceexp_version
    from ceexp import _backend, certify_rational_interval, verify_certificate

    certs_out: dict[str, object] = {}

    # Exact rational Borwein breakdown deficits
    for label, frac in borwein_deficits.items():
        oracle_cf = tuple(pure_cf_of_fraction(frac))
        c_def = certify_rational_interval("continued_fraction", frac, frac)
        assert verify_certificate(c_def, strict_maximal=True).ok
        assert c_def.terms == oracle_cf
        with _backend.force_stdlib():
            c_std = certify_rational_interval("continued_fraction", frac, frac)
            assert verify_certificate(c_std, strict_maximal=True).ok
            assert c_std.terms == oracle_cf
            assert c_std.terms_sha256 == c_def.terms_sha256
        certs_out[label] = {
            "exact_fraction": f"{frac.numerator}/{frac.denominator}",
            "continued_fraction": c_std.to_dict(),
        }

    # Rigorous outward-rounded rational brackets for fractional parts {x}
    for label, iv in closed_form_ivs.items():
        ip_lo = int(iv.lo)
        ip_hi = int(iv.hi)
        assert ip_lo == ip_hi, (
            f"Interval crosses integer boundary for {label}: [{iv.lo}, {iv.hi}]"
        )
        with localcontext() as ctx:
            ctx.prec = iv.prec + 5
            ctx.rounding = ROUND_FLOOR
            lo_dec = iv.lo - ip_lo
            ctx.rounding = ROUND_CEILING
            hi_dec = iv.hi - ip_lo
        lo = Fraction(lo_dec)
        hi = Fraction(hi_dec)
        assert Fraction(0) <= lo < hi < Fraction(1), (label, lo, hi)

        oracle_cf = tuple(pure_cf_interval(lo, hi))
        cf_def = certify_rational_interval("continued_fraction", lo, hi)
        lu_def = certify_rational_interval("luroth", lo, hi)
        assert verify_certificate(cf_def, strict_maximal=True).ok
        assert verify_certificate(lu_def, strict_maximal=True).ok
        assert cf_def.terms == oracle_cf

        with _backend.force_stdlib():
            cf_std = certify_rational_interval("continued_fraction", lo, hi)
            lu_std = certify_rational_interval("luroth", lo, hi)
            assert verify_certificate(cf_std, strict_maximal=True).ok
            assert verify_certificate(lu_std, strict_maximal=True).ok
            assert cf_std.terms == oracle_cf
            assert cf_std.terms_sha256 == cf_def.terms_sha256
            assert lu_std.terms_sha256 == lu_def.terms_sha256

        terms = cf_std.terms
        n_pq = len(terms) - 1
        half_k = n_pq // 2
        khinchin = math.exp(sum(math.log(t) for t in terms[1:]) / n_pq)
        q_prev, q_curr = 0, 1
        q_half = 1
        for k, a in enumerate(terms[1:], start=1):
            q_prev, q_curr = q_curr, a * q_curr + q_prev
            if k == half_k:
                q_half = q_curr
        levy_rate = math.log(q_curr) / n_pq
        levy_rate_half = math.log(q_half) / half_k
        hw = iv.half_width()
        n_hat = math.floor(0.5 * math.log(1.0 / float(hw)) / levy_rate_half)
        approx_str = f"{iv.midpoint():.20f}"
        certs_out[label] = {
            "value_approx": approx_str,
            "bracket_half_width": f"{hw:.3e}",
            "alt_parameter_crosscheck": indep_refs[label],
            "cf_len": len(terms),
            "lu_len": len(lu_std.terms),
            "lu_over_cf": round(len(lu_std.terms) / len(terms), 4),
            "khinchin_mean": round(khinchin, 4),
            "levy_rate": round(levy_rate, 4),
            "levy_rate_half": round(levy_rate_half, 4),
            "n_hat": n_hat,
            "continued_fraction": cf_std.to_dict(),
            "luroth": lu_std.to_dict(),
        }

    return {
        "schema": "paper14_certificates/v1",
        "ceexp_version": ceexp_version,
        "certificates": certs_out,
    }


def verify_zeta_interval_crosscheck(prec: int = 175) -> tuple[int, ...]:
    """Cross-check P14 `decimal_zeta_interval` against `ceexp.zeta_interval`."""
    from ceexp import _backend
    from ceexp import zeta_interval as ceexp_zeta_interval

    s_values = (2, 3, 4, 5, 6, 8, 10, 12)
    for s in s_values:
        p14_iv = decimal_zeta_interval(s, prec=prec)
        lo1 = Fraction(p14_iv.lo)
        hi1 = Fraction(p14_iv.hi)
        ce_def = ceexp_zeta_interval(s, digits=prec)
        assert max(lo1, ce_def.lo) <= min(hi1, ce_def.hi), (
            f"ceexp.zeta_interval({s}) default mismatch"
        )
        with _backend.force_stdlib():
            ce_std = ceexp_zeta_interval(s, digits=prec)
            assert max(lo1, ce_std.lo) <= min(hi1, ce_std.hi), (
                f"ceexp.zeta_interval({s}) stdlib mismatch"
            )
    return s_values


def verify_section_6_ceexp_crosscheck(
    closed_form_ivs: dict[str, DecimalInterval],
    borwein_deficits: dict[str, Fraction],
    indep_refs: dict[str, dict[str, object]],
    write_certs: bool = False,
    prec: int = 175,
    quick: bool = False,
) -> None:
    print(
        "[6/6] Secondary differential cross-check against `ceexp` & JSON certificate gate..."
    )
    repo_src = Path(__file__).resolve().parents[2] / "src"
    if repo_src.is_dir() and str(repo_src) not in sys.path:
        sys.path.insert(0, str(repo_src))
    from ceexp import ExpansionCertificate, _backend, verify_certificate

    zeta_s = verify_zeta_interval_crosscheck(prec=prec)

    payload = build_certificates(closed_form_ivs, borwein_deficits, indep_refs)
    rendered = json.dumps(payload, sort_keys=True, indent=2) + "\n"
    if write_certs:
        CERTS_PATH.write_text(rendered, encoding="utf-8", newline="\n")
    assert CERTS_PATH.is_file(), f"Missing committed certificates JSON: {CERTS_PATH}"
    committed_raw = CERTS_PATH.read_text(encoding="utf-8")
    if not quick:
        assert committed_raw == rendered, (
            "Committed paper14_certificates.json differs from regenerated output"
        )

    loaded = json.loads(committed_raw)["certificates"]
    for label, entry in loaded.items():
        cf_cert = ExpansionCertificate.from_dict(entry["continued_fraction"])
        assert verify_certificate(cf_cert, strict_maximal=True).ok, label
        with _backend.force_stdlib():
            assert verify_certificate(cf_cert, strict_maximal=True).ok, label
        if "luroth" in entry:
            lu_cert = ExpansionCertificate.from_dict(entry["luroth"])
            assert verify_certificate(lu_cert, strict_maximal=True).ok, label
            with _backend.force_stdlib():
                assert verify_certificate(lu_cert, strict_maximal=True).ok, label

    cert_sha = hashlib.sha256(committed_raw.encode("utf-8")).hexdigest()
    csv_sha = hashlib.sha256(CSV_PATH.read_bytes()).hexdigest()
    readme_text = (PAPER_DIR / "README.md").read_text(encoding="utf-8")
    expected_hashes = {
        "paper14_certificates.json": cert_sha,
        "paper14_antirandom_table.csv": csv_sha,
    }
    for fname, expected_sha in expected_hashes.items():
        m_sha = re.search(
            rf"^\|\s*`{re.escape(fname)}`[^\n]*`([0-9a-f]{{64}})`\s*\|",
            readme_text,
            flags=re.MULTILINE,
        )
        assert m_sha is not None and m_sha.group(1) == expected_sha, (
            f"README.md sha256 mismatch for {fname}: "
            f"{m_sha.group(1) if m_sha else None} != {expected_sha}"
        )
    for row_match in re.finditer(
        r"^\|\s*`([^`]+)`\s*\|[^|\n]*\|\s*`([0-9a-f]{64})`\s*\|",
        readme_text,
        flags=re.MULTILINE,
    ):
        row_file, row_sha = row_match.group(1), row_match.group(2)
        target = PAPER_DIR / row_file
        assert target.is_file(), (
            f"README.md lists SHA-256 for uncommitted artifact {row_file}"
        )
        actual_sha = hashlib.sha256(target.read_bytes()).hexdigest()
        assert row_sha == actual_sha, (
            f"README.md sha256 mismatch for {row_file}: {row_sha} != {actual_sha}"
        )
    print(
        f"  OK: {len(loaded)} certificates verified (strict_maximal=True, default & force_stdlib), "
        f"ceexp.zeta_interval s={list(zeta_s)} overlapped, "
        f"HAS_GMPY2={_backend.HAS_GMPY2}, json_sha256={cert_sha[:16]}..."
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Verify Paper 14 results and certificates."
    )
    parser.add_argument(
        "--write-certs",
        action="store_true",
        help="Regenerate paper14_certificates.json before verifying.",
    )
    parser.add_argument(
        "--quick",
        action="store_true",
        help="Run reduced-precision (~60-digit) quick verification without regenerating JSON.",
    )
    args = parser.parse_args(argv)
    if args.quick and args.write_certs:
        parser.error("--write-certs cannot be combined with --quick")

    prec = 60 if args.quick else 175
    n_cut = 80 if args.quick else 200
    m_terms = 35 if args.quick else 70

    t0 = time.perf_counter()
    print("=" * 78)
    print("Verification Suite: Polytope Volumes, Borwein Integrals & Polygon Locking")
    print("=" * 78)
    primes = sieve_primes(3_000_000)
    om = sieve_omega(12_000)
    closed_form_ivs = compute_closed_form_intervals(
        prec=prec, n_cut=n_cut, m_terms=m_terms
    )
    closed_forms = {k: iv.midpoint() for k, iv in closed_form_ivs.items()}

    indep_refs = verify_unit_zeta_and_intervals(
        primes, closed_form_ivs, prec=prec, n_cut=n_cut, m_terms=m_terms
    )
    verify_section_1_polytopes(primes)
    borwein_deficits = verify_section_2_borwein(primes, om, closed_forms)
    verify_section_3_anti_randomness(primes)
    verify_section_4_polygon_locking(primes, closed_forms)
    verify_section_4b_polygon_exact_certificates(primes)
    verify_section_5_geometric_feedback(primes)
    verify_section_6_ceexp_crosscheck(
        closed_form_ivs,
        borwein_deficits,
        indep_refs,
        write_certs=args.write_certs,
        prec=prec,
        quick=args.quick,
    )

    print("=" * 78)
    mode_tag = " [QUICK 60-digit]" if args.quick else ""
    print(
        f"ALL 6 VERIFICATION SUITES PASSED{mode_tag} in {time.perf_counter() - t0:.2f}s (0 failures)"
    )
    print("=" * 78)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
