#!/usr/bin/env python3
"""Exact verifier for Paper 15 of the ``ceexp`` research series:

    Carry-Free Radical Embeddings into the Copeland--Erdos Scale: Arithmetic
    Cantor Sets, Prime-Ratio Transcendence, and Spectral Hyperuniformity.

Every finite claim of the manuscript is certified with Python integers and
``fractions.Fraction`` only; the script performs no floating-point arithmetic.
Infinite series are enclosed between a truncation and the truncation plus the
tail bound of Theorem 2.1(1), ``sum_{j>k} p_j b^{-S_j} < b^{-S_k}``.

The digit laws of Theorem 5.3 are computed twice: by the independent interval
oracles of this script and by ``ceexp.certify_rational_interval`` under both
arithmetic backends (gmpy2 when available, and ``force_stdlib``), which must
agree term for term and hash for hash.

The regenerated manifest is compared, by SHA-256, with
``paper15_certificates.json``, and the README must quote that digest.

Usage (from the repository root)::

    PYTHONPATH=src python3 papers/radical-copeland-erdos-embeddings/verify_radical_ce.py
    PYTHONPATH=src python3 papers/radical-copeland-erdos-embeddings/verify_radical_ce.py --write-manifest
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import time
from collections.abc import Iterable, Sequence
from fractions import Fraction
from pathlib import Path
from typing import Any

from ceexp import _backend, certify_rational_interval, verify_certificate

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")

HERE = Path(__file__).resolve().parent
MANIFEST_PATH = HERE / "paper15_certificates.json"
README_PATH = HERE / "README.md"

# Largest prime index needed below: every base-b digit class up to b^3 for b <= 40
# (40^3 = 64000), plus the optimality witness c_8 = 2^23 - 3*5*...*19 = 3538763 (prime).
SMALL_PRIME_LIMIT = 70_000
LARGE_PRIME_LIMIT = 3_600_000

FIRST5 = (2, 3, 5, 7, 11)
PERIOD5 = 2 * 3 * 5 * 7 * 11  # 2310


# ---------------------------------------------------------------------------
# Primes and digit offsets
# ---------------------------------------------------------------------------


class PrimeTable:
    """Sieve of Eratosthenes with prime counting and base-b digit offsets S_j."""

    def __init__(self, limit: int) -> None:
        sieve = bytearray(b"\x01") * (limit + 1)
        sieve[0] = sieve[1] = 0
        for i in range(2, math.isqrt(limit) + 1):
            if sieve[i]:
                sieve[i * i :: i] = bytes(len(range(i * i, limit + 1, i)))
        self.limit = limit
        self.sieve = sieve
        self.primes = [i for i in range(min(limit, SMALL_PRIME_LIMIT) + 1) if sieve[i]]
        self._offset_cache: dict[tuple[int, int], int] = {}

    def is_prime(self, n: int) -> bool:
        assert 0 <= n <= self.limit
        return bool(self.sieve[n])

    def pi(self, x: int) -> int:
        """Prime-counting function pi(x) for 0 <= x <= limit."""
        if x < 2:
            return 0
        assert x <= self.limit, x
        return self.sieve.count(1, 0, x + 1)

    def digit_class_counts(self, b: int, d_max: int) -> list[int]:
        """[k_1, ..., k_{d_max}] with k_d = #primes having exactly d base-b digits."""
        return [self.pi(b**d - 1) - self.pi(b ** (d - 1) - 1) for d in range(1, d_max + 1)]

    def offset(self, p: int, b: int) -> int:
        """S_j for p = p_j in base b, i.e. the total digit length of p_1, ..., p_j."""
        key = (p, b)
        cached = self._offset_cache.get(key)
        if cached is not None:
            return cached
        assert self.is_prime(p), p
        length = base_len(p, b)
        s = sum(d * k for d, k in enumerate(self.digit_class_counts(b, length - 1), start=1))
        s += length * (self.pi(p) - self.pi(b ** (length - 1) - 1))
        self._offset_cache[key] = s
        return s


def base_len(n: int, b: int) -> int:
    """Number of base-b digits of n >= 1."""
    k = 0
    while n > 0:
        n //= b
        k += 1
    return k


def build_slots(primes: Sequence[int], b: int, count: int) -> list[tuple[int, int, int]]:
    """List of (p_j, S_j, L_j) for the first ``count`` primes in base b."""
    slots: list[tuple[int, int, int]] = []
    s = 0
    for p in primes[:count]:
        length = base_len(p, b)
        s += length
        slots.append((p, s, length))
    assert len(slots) == count
    return slots


def factorize(n: int) -> dict[int, int]:
    fac: dict[int, int] = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            fac[d] = fac.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        fac[n] = fac.get(n, 0) + 1
    return fac


def rad(n: int) -> int:
    return math.prod(factorize(n))


def mobius(n: int) -> int:
    fac = factorize(n)
    if any(e > 1 for e in fac.values()):
        return 0
    return -1 if len(fac) % 2 else 1


def decimal_digits(n: int) -> int:
    """Number of decimal digits of n >= 1, without str() (no int-to-str limit)."""
    k = (n.bit_length() * 1233) >> 12  # floor(bitlen * log10(2)) lower estimate
    while 10**k <= n:
        k += 1
    while k > 1 and 10 ** (k - 1) > n:
        k -= 1
    return k


def leading_digits(n: int, count: int) -> str:
    """First ``count`` decimal digits of n >= 10^(count-1)."""
    shift = decimal_digits(n) - count
    return str(n // 10**shift)


# ---------------------------------------------------------------------------
# The radical map Phi_b and series enclosures
# ---------------------------------------------------------------------------


def phi_set(primes: Iterable[int], b: int, table: PrimeTable) -> Fraction:
    """Phi_b(A) for a finite set A of primes."""
    return sum((Fraction(p, b ** table.offset(p, b)) for p in primes), Fraction(0))


def phi(n: int, b: int, table: PrimeTable) -> Fraction:
    return phi_set(factorize(n), b, table)


def phi_tilde(n: int, b: int, table: PrimeTable) -> Fraction:
    return sum(
        (Fraction(e * p, b ** table.offset(p, b)) for p, e in factorize(n).items()),
        Fraction(0),
    )


def series_enclosure(
    primes: Sequence[int], b: int, weight_one: bool, precision: int
) -> tuple[int, int]:
    """Truncate sum_j w_j b^{-S_j} (w_j = 1 or p_j) at the first J with S_J >= precision.

    Returns ``(num, S_J)`` with ``sum_{j<=J} w_j b^{-S_j} = num / b^{S_J}``.  The tail
    ``sum_{j>J} w_j b^{-S_j}`` lies in ``(0, b^{-S_J})`` by Theorem 2.1(1).
    """
    num = 0
    s = 0
    powers: dict[int, int] = {}
    for p in primes:
        length = base_len(p, b)
        pw = powers.get(length)
        if pw is None:
            pw = powers[length] = b**length
        num = num * pw + (1 if weight_one else p)
        s += length
        if s >= precision:
            return num, s
    raise AssertionError(f"prime table too short for base {b} and precision {precision}")


def ce_enclosure(primes: Sequence[int], b: int, precision: int) -> tuple[Fraction, Fraction]:
    """Rational enclosure lo < C_b < hi of the base-b Copeland-Erdos constant."""
    num, s = series_enclosure(primes, b, weight_one=False, precision=precision)
    return Fraction(num, b**s), Fraction(num + 1, b**s)


# ---------------------------------------------------------------------------
# Digit maps: exact (rational input) and interval oracles
# ---------------------------------------------------------------------------


def ceil_div(n: int, d: int) -> int:
    return -(-n // d)


def engel_exact(x: Fraction) -> tuple[list[int], list[Fraction]]:
    """Engel digits a_i = ceil(1/x_{i-1}) and remainders x_i = a_i x_{i-1} - 1 of x in (0, 1)."""
    digits: list[int] = []
    rems: list[Fraction] = []
    while x > 0:
        a = ceil_div(x.denominator, x.numerator)
        x = x * a - 1
        digits.append(a)
        rems.append(x)
    return digits, rems


def _common(lo: Fraction, hi: Fraction) -> tuple[int, int, int]:
    """Numerators of lo and hi over a common denominator (no gcd normalisation later)."""
    den = math.lcm(lo.denominator, hi.denominator)
    return lo.numerator * (den // lo.denominator), hi.numerator * (den // hi.denominator), den


# The interval oracles below return the digits shared by every x in [lo, hi] (0 < lo <= hi < 1),
# stopping at the first digit that is not constant on the interval.  They work on integer
# numerators over a fixed denominator, so no gcd is ever computed.


def engel_interval(lo: Fraction, hi: Fraction, max_terms: int) -> list[int]:
    """Engel: a = ceil(1/x), x -> a x - 1 (increasing)."""
    n_lo, n_hi, den = _common(lo, hi)
    out: list[int] = []
    while len(out) < max_terms and n_lo > 0:
        a = ceil_div(den, n_lo)
        if a != ceil_div(den, n_hi):
            break
        out.append(a)
        n_lo, n_hi = a * n_lo - den, a * n_hi - den
    return out


def pierce_interval(lo: Fraction, hi: Fraction, max_terms: int) -> list[int]:
    """Pierce: q = floor(1/x), x -> 1 - q x (decreasing)."""
    n_lo, n_hi, den = _common(lo, hi)
    out: list[int] = []
    while len(out) < max_terms and n_lo > 0:
        q = den // n_hi
        if q != den // n_lo:
            break
        out.append(q)
        n_lo, n_hi = den - q * n_hi, den - q * n_lo
    return out


def luroth_interval(lo: Fraction, hi: Fraction, max_terms: int) -> list[int]:
    """Luroth: d = ceil(1/x), x -> d (d - 1) x - (d - 1) (increasing)."""
    n_lo, n_hi, den = _common(lo, hi)
    out: list[int] = []
    while len(out) < max_terms and n_lo > 0:
        d = ceil_div(den, n_hi)
        if d != ceil_div(den, n_lo):
            break
        out.append(d)
        n_lo = d * (d - 1) * n_lo - (d - 1) * den
        n_hi = d * (d - 1) * n_hi - (d - 1) * den
    return out


def cf_interval(lo: Fraction, hi: Fraction, max_terms: int) -> list[int]:
    """Regular continued fraction [a_0; a_1, ...]: a = floor(x), x -> 1/(x - a)."""
    (p_lo, q_lo), (p_hi, q_hi) = (lo.numerator, lo.denominator), (hi.numerator, hi.denominator)
    out: list[int] = []
    while len(out) < max_terms:
        a = p_lo // q_lo
        if a != p_hi // q_hi:
            break
        out.append(a)
        r_lo, r_hi = p_lo - a * q_lo, p_hi - a * q_hi
        if r_lo == 0 or r_hi == 0:
            break
        (p_lo, q_lo), (p_hi, q_hi) = (q_hi, r_hi), (q_lo, r_lo)
    return out


def stability_radius(digits: Sequence[int], rems: Sequence[Fraction]) -> Fraction:
    """Engel stability radius rho(r) = min_i (1 - (a_i - 1) x_i) / ((a_i - 1) P_i)."""
    best: Fraction | None = None
    prod = 1
    for a, x in zip(digits, rems):
        prod *= a
        val = (1 - (a - 1) * x) / ((a - 1) * prod)
        assert val > 0
        best = val if best is None else min(best, val)
    assert best is not None
    return best


# ---------------------------------------------------------------------------
# Section 1-2: examples, valuation, anti-additivity, staircase
# ---------------------------------------------------------------------------


def check_intro_and_valuation(table: PrimeTable) -> dict[str, Any]:
    b = 10
    assert phi(2, b, table) == Fraction(1, 5)
    assert phi(3, b, table) == Fraction(3, 100)
    assert phi(6, b, table) == phi(12, b, table) == Fraction(23, 100)
    assert phi(10, b, table) == Fraction(205, 1000)
    # Remark after Theorem 2.1: multiplicities overflow the digit bands.
    assert phi_tilde(32, b, table) == 1
    assert phi_tilde(243, b, table) == Fraction(15, 100)
    for n in range(1, 501):
        squarefree = all(e == 1 for e in factorize(n).values())
        assert (phi_tilde(n, b, table) == phi(n, b, table)) == squarefree
    # Theorem 2.1(2): radical injectivity and the lattice identity.
    for a in range(1, 61):
        for c in range(1, 61):
            pa, pc = phi(a, b, table), phi(c, b, table)
            assert (pa == pc) == (rad(a) == rad(c))
            g = math.gcd(a, c)
            assert phi(a * c // g, b, table) + phi(g, b, table) == pa + pc
            if g == 1:
                assert phi(a * c, b, table) == pa + pc
    # Theorem 2.1(1): partial sum plus telescoped bound of the rest stays below b^{-S_k}.
    tail_bases = list(range(2, 17))
    for base in tail_bases:
        slots = build_slots(table.primes, base, 60)
        for k in range(0, 21):
            s_k = 0 if k == 0 else slots[k - 1][1]
            finite = sum((Fraction(p, base**s) for p, s, _ in slots[k:]), Fraction(0))
            assert finite + Fraction(1, base ** slots[-1][1]) < Fraction(1, base**s_k)
    return {"pairs_checked": 60 * 60, "squarefree_defect_n_max": 500, "tail_bound_bases": tail_bases}


def check_anti_additivity(table: PrimeTable) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for b in (2, 3, 10):
        s1 = table.offset(2, b)
        c_lo, c_hi = ce_enclosure(table.primes, b, 400)
        kappa_lo = Fraction(4, b**s1) - c_hi
        kappa_hi = Fraction(4, b**s1) - c_lo
        assert kappa_lo > Fraction(1, b**s1)
        pairs = 0
        for a in range(1, 61):
            for c in range(1, 61):
                if math.gcd(a, c) != 1:
                    continue
                d = phi(a + c, b, table) - phi(a, b, table) - phi(c, b, table)
                assert abs(d) > kappa_hi, (b, a, c)
                pairs += 1
        witnesses: list[dict[str, int]] = []
        for m in range(3, 9):
            odd = table.primes[1:m]
            a_m = math.prod(odd)
            e = a_m.bit_length()  # minimal e with 2^e > a_m (a_m is odd and > 1)
            c_m = 2**e - a_m
            assert 2 ** (e - 1) < a_m < 2**e and math.gcd(a_m, c_m) == 1
            d = phi(2**e, b, table) - phi(a_m, b, table) - phi(c_m, b, table)
            s_m = table.offset(table.primes[m - 1], b)
            assert 0 < abs(d) - kappa_hi and abs(d) - kappa_lo < Fraction(1, b**s_m), (b, m)
            witnesses.append({"m": m, "a_m": a_m, "c_m": c_m, "e": e})
        entry: dict[str, Any] = {"coprime_pairs_checked": pairs, "optimality_witnesses": witnesses}
        if b == 10:
            scale = 10**20
            k_floor = (kappa_lo.numerator * scale) // kappa_lo.denominator
            assert k_floor == (kappa_hi.numerator * scale) // kappa_hi.denominator
            assert k_floor == 16428886828076706862
            entry["kappa_floor_1e20"] = str(k_floor)
        out[str(b)] = entry
    return out


def check_staircase(table: PrimeTable) -> dict[str, Any]:
    counts: dict[tuple[int, ...], int] = {}
    for n in range(PERIOD5):
        pat = tuple(1 if n % p == 0 else 0 for p in FIRST5)
        counts[pat] = counts.get(pat, 0) + 1
    for pat, cnt in counts.items():  # Chinese Remainder Theorem frequencies
        expected = math.prod(Fraction(1, p) if e else 1 - Fraction(1, p) for p, e in zip(FIRST5, pat))
        assert Fraction(cnt, PERIOD5) == expected
    values: dict[str, str] = {}
    patterns = sorted(itertools.product((0, 1), repeat=5))
    for eps in patterns:
        formula = Fraction(0)
        prefix = Fraction(1)
        for p, e in zip(FIRST5, eps):
            if e:
                formula += (1 - Fraction(1, p)) * prefix
            prefix *= Fraction(1, p) if e else 1 - Fraction(1, p)
        smaller = sum(cnt for pat, cnt in counts.items() if pat < eps)
        assert Fraction(smaller, PERIOD5) == formula
        values["".join(map(str, eps))] = str(formula)
    assert values["10000"] == "1/2" and values["01000"] == "1/3"
    # Lexicographic order agrees with the order of the (truncated) values in every base.
    for b in range(2, 17):
        vals = [phi_set([p for p, e in zip(FIRST5, eps) if e], b, table) for eps in patterns]
        assert all(x < y for x, y in zip(vals, vals[1:]))
        s1, s2 = table.offset(2, b), table.offset(3, b)
        _, c_hi = ce_enclosure(table.primes, b, 200)
        assert c_hi - Fraction(2, b**s1) < Fraction(2, b**s1)
        assert c_hi - Fraction(2, b**s1) - Fraction(3, b**s2) < Fraction(3, b**s2)
    return {"period": PERIOD5, "subsets_checked": len(patterns), "G_of_Phi": values}


# ---------------------------------------------------------------------------
# Section 3: transcendence examples and Engel gap seismography
# ---------------------------------------------------------------------------


def check_ratio_examples(table: PrimeTable) -> dict[str, Any]:
    qs: list[int] = []
    for k in range(1, 22):
        q = 2**k
        while not table.is_prime(q):
            q += 1
        assert 2**k <= q < 2 ** (k + 1)
        qs.append(q)
    assert all(qs[i + 2] >= 2 * qs[i] for i in range(len(qs) - 2))
    mersenne_exponents = [3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127]
    for e, e2 in zip(mersenne_exponents, mersenne_exponents[1:]):
        assert 2**e2 - 1 > 4 * (2**e - 1)
    fermat = [2 ** (2**m) + 1 for m in range(5)]
    for m in range(4):
        assert fermat[m + 1] > (2 ** (2**m) - 1) * fermat[m]
    return {"bertrand_example_k_max": 21, "mersenne_pairs": len(mersenne_exponents) - 1}


def gap_step(
    r: Fraction,
    delta_lo: Fraction,
    delta_hi: Fraction,
    s_prime: int,
    b: int,
) -> dict[str, Any]:
    """Certify Theorem 3.4 at one zero gap: r is the prefix, delta in [delta_lo, delta_hi]."""
    digits, rems = engel_exact(r)
    rho = stability_radius(digits, rems)
    assert Fraction(1, b**s_prime) <= rho
    assert Fraction(1, b ** (s_prime + 1)) <= delta_lo <= delta_hi < Fraction(1, b**s_prime)
    p_m = math.prod(digits)
    a_from_hi = ceil_div(delta_hi.denominator, p_m * delta_hi.numerator)
    a_from_lo = ceil_div(delta_lo.denominator, p_m * delta_lo.numerator)
    assert a_from_hi == a_from_lo
    a_next = a_from_lo
    assert b**s_prime < a_next * p_m and a_next <= ceil_div(b ** (s_prime + 1), p_m)
    return {"prefix_engel": digits, "S_prime": s_prime, "a_next": a_next}


def check_seismograph(table: PrimeTable) -> dict[str, Any]:
    b = 10
    off = table.offset
    # Fermat primes {3, 5, 17, 257, 65537, ...}: zero gap before 257 = p_55.
    assert table.pi(257) == 55 and off(251, b) == 133 and off(257, b) == 136
    r3 = phi_set([3, 5, 17], b, table)
    assert r3 == Fraction(350000017, 10**10)
    assert table.pi(65537) == 6543
    s_before_65537 = off(65521, b)  # S_6542: every later Fermat prime has index >= 6543
    delta_lo = Fraction(257, 10**136)
    delta_hi = delta_lo + Fraction(1, 10**s_before_65537)
    fermat = gap_step(r3, delta_lo, delta_hi, 133, b)
    assert len(fermat["prefix_engel"]) == 11 and fermat["prefix_engel"][-1] == 3125000
    rho3 = stability_radius(*engel_exact(r3))
    assert rho3 > Fraction(1, 10**133)
    a12 = fermat["a_next"]
    assert decimal_digits(a12) == 89 and leading_digits(a12, 5) == "28299"
    fermat_out = {
        "prefix": "0.0350000017",
        "prefix_engel": fermat["prefix_engel"],
        "S_prime": 133,
        "a12": str(a12),
        "a12_digits": 89,
    }
    # Reyssat's abc triple 2 + 3^10 * 109 = 23^5.
    assert 2 + 3**10 * 109 == 23**5 and math.gcd(2, 3**10 * 109) == 1
    assert rad(2 * 3**10 * 109 * 23**5) == 2 * 3 * 23 * 109
    x = phi(2 * 3**10 * 109 * 23**5, b, table)
    assert x == phi_set([2, 3, 23, 109], b, table)
    assert [off(p, b) for p in (2, 3, 23, 109)] == [1, 2, 14, 58]
    assert off(19, b) == 12 and off(107, b) == 55
    full, _ = engel_exact(x)
    assert len(full) == 20 and full[:5] == [5, 7, 20, 6211180125, 8000000000]
    assert decimal_digits(max(full)) == 39
    r1 = phi_set([2, 3], b, table)
    assert engel_exact(r1)[0] == [5, 7, 20]
    assert stability_radius(*engel_exact(r1)) == Fraction(1, 13300)
    d1 = x - r1
    s1 = gap_step(r1, d1, d1, 12, b)
    assert s1["a_next"] == full[3] == 6211180125
    r2 = phi_set([2, 3, 23], b, table)
    d2 = x - r2
    s2 = gap_step(r2, d2, d2, 55, b)
    assert s2["prefix_engel"] == full[:5]
    assert s2["a_next"] == full[5]
    assert decimal_digits(full[5]) == 34 and leading_digits(full[5], 5) == "26376"
    reyssat_out = {
        "engel_length": len(full),
        "first_6": [str(t) for t in full[:6]],
        "max_term_digits": 39,
        "gaps_S": [2, 14, 58],
    }
    return {"fermat": fermat_out, "reyssat": reyssat_out}


# ---------------------------------------------------------------------------
# Section 4: dominance threshold sigma_0, discrepancy, hyperuniformity, Ramanujan
# ---------------------------------------------------------------------------


def iroot_floor(n: int, k: int) -> int:
    """Largest r >= 0 with r^k <= n (integer Newton iteration from above)."""
    if n < 2:
        return n
    x = 1 << -(-n.bit_length() // k)
    while True:
        y = ((k - 1) * x + n // x ** (k - 1)) // k
        if y >= x:
            break
        x = y
    assert x**k <= n < (x + 1) ** k
    return x


def half_power_bounds(p: int, u: int, v: int, bits: int) -> tuple[Fraction, Fraction]:
    """Rational bounds lo <= (p/2)^(u/v) < hi of width 2^-bits."""
    assert bits * v >= u
    n = p**u << (bits * v - u)  # exactly (p/2)^u * 2^(bits*v)
    r = iroot_floor(n, v)
    return Fraction(r, 2**bits), Fraction(r + 1, 2**bits)


def f_bounds(b: int, u: int, table: PrimeTable, v: int = 100, terms: int = 40) -> tuple[Fraction, Fraction]:
    """Enclosure of f_b(u/v) = sum_{j>=2} (p_j/2)^(u/v) b^(S_1 - S_j) (Remark 4.2)."""
    slots = build_slots(table.primes, b, terms + 1)
    s1 = slots[0][1]
    lo = Fraction(0)
    hi = Fraction(0)
    for p, s, _ in slots[1:terms]:
        w = Fraction(b**s1, b**s)
        plo, phi_ = half_power_bounds(p, u, v, 96)
        lo += plo * w
        hi += phi_ * w
    # Tail j > J (J = terms): (p_j/2)^t <= 2^(tc (j-1)) with tc = ceil(t) (Bertrand: p_j <= 2^j)
    # and S_j >= S_J + (j - J) L_{J+1}.
    tc = ceil_div(u, v)
    s_j = slots[terms - 1][1]
    l_next = slots[terms][2]
    ratio = Fraction(2**tc, b**l_next)
    assert ratio < 1
    hi += Fraction(2 ** (tc * (terms - 1)) * b**s1, b**s_j) * ratio / (1 - ratio)
    return lo, hi


SIGMA0_BRACKETS: dict[int, tuple[int, int]] = {2: (233, 234), 3: (365, 366), 10: (392, 393), 16: (491, 492)}


def check_dominance(table: PrimeTable) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for b in range(2, 17):  # Theorem 4.1(2) at sigma = 0, Theorem 5.4 and f_b(1) < 1/2
        slots = build_slots(table.primes, b, 60)
        s1 = slots[0][1]
        rest = sum((Fraction(p, b**s) for p, s, _ in slots[1:]), Fraction(0)) + Fraction(1, b ** slots[-1][1])
        assert rest < Fraction(1, b**s1) < Fraction(2, b**s1)
        lo1, hi1 = f_bounds(b, 100, table)
        assert lo1 <= hi1 < Fraction(1, 2)
    for b, (u_lo, u_hi) in SIGMA0_BRACKETS.items():
        _, f_at_lo = f_bounds(b, u_lo, table)
        f_at_hi, _ = f_bounds(b, u_hi, table)
        assert f_at_lo < 1 < f_at_hi, b
        out[str(b)] = {
            "t_b": [f"{u_lo // 100}.{u_lo % 100:02d}", f"{u_hi // 100}.{u_hi % 100:02d}"],
            "sigma0": [f"-{(u_hi - 100) // 100}.{(u_hi - 100) % 100:02d}", f"-{(u_lo - 100) // 100}.{(u_lo - 100) % 100:02d}"],
        }
    return out


def check_discrepancy_and_hyperuniformity(table: PrimeTable) -> dict[str, Any]:
    small = [p for p in table.primes if p <= 120]
    for b in (2, 10):
        c_lo, _ = ce_enclosure(table.primes, b, 400)
        num_l, s_l = series_enclosure(table.primes, b, weight_one=True, precision=400)
        l_lo, l_hi = Fraction(num_l, b**s_l), Fraction(num_l + 1, b**s_l)
        cm_l_lo = c_lo - l_hi  # lower bound for C_b - L_b
        cum = Fraction(0)
        for big_l in range(1, 121):
            cum += phi(big_l, b, table)
            below = [p for p in small if p <= big_l]
            finite = sum((Fraction(big_l - big_l % p, b ** table.offset(p, b)) for p in below), Fraction(0))
            assert cum == finite  # sum_{n<=L} Phi_b(n) = L*L_b - R_b(L): terms with p_j > L cancel
            # R_b(L) = sum_{p_j <= L} (L mod p_j) b^-S_j + L * (L_b - sum_{p_j <= L} b^-S_j)
            r_known = sum((Fraction(big_l % p, b ** table.offset(p, b)) for p in below), Fraction(0))
            head = sum((Fraction(1, b ** table.offset(p, b)) for p in below), Fraction(0))
            r_lo = r_known + big_l * (l_lo - head)
            r_hi = r_known + big_l * (l_hi - head)
            assert 0 < r_lo and r_hi < cm_l_lo
        # Period-2310 truncation psi_5: means, variances and window variances (exact).
        offs = [table.offset(p, b) for p in FIRST5]
        top = offs[-1]
        wts = [b ** (top - s) for s in offs]
        psi = [sum((x % p) * w for p, w in zip(FIRST5, wts)) for x in range(PERIOD5 + 31)]
        den1 = b**top
        mean = Fraction(sum(psi[:PERIOD5]), PERIOD5 * den1)
        assert mean == sum((Fraction(p - 1, 2 * b**s) for p, s in zip(FIRST5, offs)), Fraction(0))
        second = Fraction(sum(v * v for v in psi[:PERIOD5]), PERIOD5 * den1 * den1)
        assert second - mean * mean == sum(
            (Fraction(p * p - 1, 12 * b ** (2 * s)) for p, s in zip(FIRST5, offs)), Fraction(0)
        )
        for big_l in range(1, 31):
            diffs = [psi[x] - psi[x + big_l] for x in range(PERIOD5)]
            assert sum(diffs) == 0
            expected = sum(
                (Fraction((big_l % p) * (p - big_l % p), b ** (2 * s)) for p, s in zip(FIRST5, offs)),
                Fraction(0),
            )
            assert Fraction(sum(d * d for d in diffs), PERIOD5 * den1 * den1) == expected
    return {"discrepancy_L_max": 120, "window_L_max": 30, "period": PERIOD5, "bases": [2, 10]}


def ramanujan_sum(q: int, n: int) -> int:
    """c_q(n) by Kluyver's formula sum_{d | gcd(n, q)} mu(q/d) d."""
    g = math.gcd(n, q)
    return sum(mobius(q // d) * d for d in range(1, g + 1) if g % d == 0)


def check_ramanujan(table: PrimeTable) -> dict[str, Any]:
    small = [p for p in table.primes if p <= 199]  # 46 primes: every prime factor of n <= 200
    # c_p(n) for prime p depends on n mod p only; tabulate it once from Kluyver's formula.
    cp = {p: [ramanujan_sum(p, r) for r in range(p)] for p in small}
    for p in small:
        assert cp[p] == [p - 1] + [-1] * (p - 1)
    for b in (2, 10):
        offs = {p: table.offset(p, b) for p in small}
        mean_trunc = sum((Fraction(1, b**s) for s in offs.values()), Fraction(0))
        for n in range(1, 201):
            ram = mean_trunc + sum((Fraction(cp[p][n % p], b**s) for p, s in offs.items()), Fraction(0))
            assert ram == phi(n, b, table)
    for p in (2, 3, 5, 7, 11, 13):
        for h in range(0, 31):
            assert sum(cp[p][n % p] * cp[p][(n + h) % p] for n in range(p)) == p * cp[p][h % p]
            for q in (2, 3, 5, 7, 11, 13):
                if q != p:
                    assert sum(cp[p][n % p] * cp[q][(n + h) % q] for n in range(p * q)) == 0
    for b in (2, 10):  # truncated autocovariance over the full period 2310
        offs5 = [table.offset(p, b) for p in FIRST5]
        top = offs5[-1]
        wts = [b ** (top - s) for s in offs5]
        mean_scaled = sum(wts)
        vals = [sum(p * w for p, w in zip(FIRST5, wts) if n % p == 0) - mean_scaled for n in range(PERIOD5 + 31)]
        for h in range(0, 31):
            cov = Fraction(sum(vals[n] * vals[n + h] for n in range(PERIOD5)), PERIOD5 * b ** (2 * top))
            assert cov == sum((Fraction(cp[p][h % p], b ** (2 * s)) for p, s in zip(FIRST5, offs5)), Fraction(0))
    return {"identity_n_max": 200, "autocovariance_h_max": 30, "bases": [2, 10]}


# ---------------------------------------------------------------------------
# Section 5: digit-class counts, master remainder, and the laws of L_b
# ---------------------------------------------------------------------------


def certify_both_backends(name: str, lo: Fraction, hi: Fraction, terms: int) -> list[int]:
    """Certify a prefix with ceexp on the default and stdlib backends; enforce parity."""
    cert_default = certify_rational_interval(name, lo, hi, max_terms=terms)
    with _backend.force_stdlib():
        cert_stdlib = certify_rational_interval(name, lo, hi, max_terms=terms)
        ver_std = verify_certificate(cert_stdlib)
    ver_def = verify_certificate(cert_default)
    assert ver_def.ok and ver_std.ok, (name, ver_def.status, ver_std.status)
    assert cert_default.terms == cert_stdlib.terms
    assert cert_default.terms_sha256 == cert_stdlib.terms_sha256
    assert cert_default.interval_sha256 == cert_stdlib.interval_sha256
    return [int(t) for t in cert_default.terms]


def check_prime_counts(table: PrimeTable, b_max: int) -> dict[str, list[int]]:
    out: dict[str, list[int]] = {}
    for b in range(3, b_max + 1):
        k1, k2, k3 = table.digit_class_counts(b, 3)
        assert k1 >= 1 and k2 >= k1 and 3 * k3 >= 2 * k2 + 1, b
        out[str(b)] = [k1, k2, k3]
    return out


def check_lb_laws(table: PrimeTable, b_max: int) -> list[dict[str, Any]]:
    certs: list[dict[str, Any]] = []
    for b in range(3, b_max + 1):
        k1, k2, k3 = table.digit_class_counts(b, 3)
        big_pi = (b + 1) * b ** (k1 - 1)
        assert (big_pi - 2) % (b - 1) == 0
        m_b = (big_pi - 2) // (b - 1)
        n_b = (b * b + b + 1) * b ** (2 * k2 - k1) // (b * b - 1)
        # Lemma 5.2 at precision k1 + 2k2 + 3k3 + 12, in integer arithmetic.
        e = k1 + 2 * k2
        num2, s2 = series_enclosure(table.primes, b, weight_one=True, precision=e + 3 * k3 + 12)
        den2 = b**s2
        u_lo_num = den2 - (b - 1) * (num2 + 1)  # u > u_lo_num / den2
        u_hi_num = den2 - (b - 1) * num2  # u < u_hi_num / den2
        c3 = (b + 1) * (b * b + b + 1)
        # theta > b^-e * beta, beta = b^2 / c3
        assert (u_lo_num * big_pi - den2) * b**e * c3 >= b * b * den2 * big_pi
        # theta < b^-e * (beta + b^-3k3 / (b^2 + b + 1)) = b^-e (b^2 b^3k3 + b + 1) / (c3 b^3k3)
        b3 = b ** (3 * k3)
        assert (u_hi_num * big_pi - den2) * b**e * c3 * b3 <= (b * b * b3 + b + 1) * den2 * big_pi
        assert (b * b * b3 + b + 1) * (b + 1) < c3 * b3  # ... < b^-e / (b + 1)
        # Engel law (Theorem 5.3(1)) through the first three primes with three digits.  The
        # remainder after a digit b^L sits just below 1/(b^L - 1), at a distance governed by the
        # end of the current digit class, so this check uses the precision of Lemma 5.2.
        lo2, hi2 = Fraction(num2, den2), Fraction(num2 + 1, den2)
        n_engel = k1 + k2 + 3
        engel = engel_interval(lo2, hi2, n_engel)
        slots = build_slots(table.primes, b, n_engel)
        assert engel == [b**length for _, _, length in slots], b
        assert certify_both_backends("engel", lo2, hi2, n_engel) == engel, b
        # Pierce, continued-fraction and Luroth laws from an enclosure at precision 6 k2 + 40.
        num, s = series_enclosure(table.primes, b, weight_one=True, precision=6 * k2 + 40)
        lo, hi = Fraction(num, b**s), Fraction(num + 1, b**s)
        pierce = pierce_interval(lo, hi, 3)
        assert pierce == [b - 1, big_pi - 1, big_pi], b
        cf = cf_interval(lo, hi, 7)
        assert cf[:5] == [0, b - 1, m_b, b - 1, n_b], b
        if b >= 6:
            assert len(cf) == 7
            assert cf[5:] == ([b * b - 2, 1] if k1 % 2 == 0 else [b - 1, 1]), b
        entry: dict[str, Any] = {
            "base": b,
            "k": [k1, k2, k3],
            "Pi": big_pi,
            "M": m_b,
            "N_digits": decimal_digits(n_b),
            "pierce": pierce,
            "cf_a5_a6": cf[5:7],
        }
        oracle = {"pierce": pierce, "continued_fraction": cf}
        if b >= 4:
            q_b = (b + 1) * b ** (k1 - 2)
            ell = q_b.bit_length() - 1
            assert q_b & (q_b - 1) != 0  # Q_b is not a power of 2
            lur = luroth_interval(lo, hi, ell + 2)
            assert len(lur) == ell + 2 and lur[0] == b and lur[1 : ell + 1] == [2] * ell and lur[ell + 1] >= 3, b
            entry["luroth_run"] = ell
            oracle["luroth"] = lur
        for name, terms in oracle.items():
            assert certify_both_backends(name, lo, hi, len(terms)) == terms, (b, name)
        certs.append(entry)
    return certs


def check_examples_section5(certs: Sequence[dict[str, Any]]) -> None:
    by_base = {c["base"]: c for c in certs}
    ten = by_base[10]
    assert ten["k"][:2] == [4, 21] and ten["Pi"] == 11000 and ten["M"] == 1222
    assert ten["N_digits"] == 39 and ten["cf_a5_a6"] == [98, 1] and ten["luroth_run"] == 10
    three = by_base[3]
    assert three["pierce"] == [2, 3, 4] and three["M"] == 1


def check_universal_and_hcn(table: PrimeTable) -> dict[str, Any]:
    """Certify Proposition prop:universal-Lb-borwein and prop:hcn-primorial-collapse."""
    seqs = {
        "semiprimes": [
            4, 6, 9, 10, 14, 15, 21, 22, 25, 26, 33, 34, 35, 38, 39,
            46, 49, 51, 55, 57, 58, 62, 65, 69, 74, 77, 82, 85, 86, 87,
            91, 93, 94, 95, 106,
        ],
        "hcn_ge2": [2, 4, 6, 12, 24, 36, 48, 60, 120, 180, 240, 360, 720, 840, 1260],
        "z10_irreducibles": [
            3, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
            61, 67, 71, 73, 79, 83, 89, 97, 101,
        ],
    }
    cert_terms = 10
    universal_results: dict[str, Any] = {}
    for name, seq in seqs.items():
        lengths = [len(str(q)) for q in seq]
        s_acc = []
        cur = 0
        for ell in lengths:
            cur += ell
            s_acc.append(cur)
        lo = sum(Fraction(1, 10**s) for s in s_acc)
        hi = lo + Fraction(1, (10 ** s_acc[-1]) * (10 ** lengths[-1] - 1))
        expected_engel = [10**ell for ell in lengths[:cert_terms]]
        got_engel = certify_both_backends("engel", lo, hi, cert_terms)
        assert got_engel == expected_engel, (name, got_engel, expected_engel)
        tail_sum = sum(Fraction(q, 10**s) for q, s in zip(seq[1:], s_acc[1:]))
        head = Fraction(seq[0], 10 ** s_acc[0])
        assert tail_sum < head and Fraction(10, 9) * Fraction(1, 10 ** s_acc[0]) <= head
        universal_results[name] = {
            "prefix": seq[:cert_terms],
            "engel_terms": len(got_engel),
            "borwein_head_gt_tail": True,
        }

    # HCN primorial radical collapse (Proposition prop:hcn-primorial-collapse)
    primes = table.primes
    hcn_k: list[int] = []
    prev_phi = Fraction(0)
    for n in seqs["hcn_ge2"]:
        divs = [p for p in primes[:20] if n % p == 0]
        k = len(divs)
        assert divs == list(primes[:k]), f"HCN {n} prime support not initial segment: {divs}"
        primorial = 1
        for p in divs:
            primorial *= p
        phi_n = Fraction(0)
        s_pos = 0
        for p in divs:
            s_pos += len(str(p))
            phi_n += Fraction(p, 10**s_pos)
        assert phi_n >= prev_phi
        prev_phi = phi_n
        hcn_k.append(k)
    return {
        "universal_sequences": universal_results,
        "hcn_support_indices": hcn_k,
    }


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------


def verify_all(write_manifest: bool = False) -> dict[str, Any]:
    t0 = time.monotonic()
    table = PrimeTable(LARGE_PRIME_LIMIT)
    b_max = 40
    lb_certs = check_lb_laws(table, b_max)
    check_examples_section5(lb_certs)
    manifest: dict[str, Any] = {
        "schema_version": 2,
        "paper": "radical-copeland-erdos-embeddings",
        "arithmetic": "exact: int and fractions.Fraction, no floating point",
        "valuation": check_intro_and_valuation(table),
        "anti_additivity": check_anti_additivity(table),
        "staircase": check_staircase(table),
        "ratio_examples": check_ratio_examples(table),
        "seismograph": check_seismograph(table),
        "dominance_sigma0": check_dominance(table),
        "hyperuniformity": check_discrepancy_and_hyperuniformity(table),
        "ramanujan": check_ramanujan(table),
        "prime_counts_k1_k2_k3": check_prime_counts(table, b_max),
        "Lb_laws": lb_certs,
        "Lb_laws_bases": [3, b_max],
        "universal_lb_and_hcn": check_universal_and_hcn(table),
        "ceexp_dual_backend_parity": True,
    }

    payload = json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    sha = hashlib.sha256(payload.encode("utf-8")).hexdigest()
    if write_manifest:
        MANIFEST_PATH.write_text(payload, encoding="utf-8")
        print(f"wrote {MANIFEST_PATH.name}; quote this SHA-256 in README.md: {sha}")
    else:
        assert MANIFEST_PATH.exists(), "manifest missing: run with --write-manifest"
        on_disk = hashlib.sha256(MANIFEST_PATH.read_bytes()).hexdigest()
        assert on_disk == sha, f"manifest drift: disk={on_disk} computed={sha}"
        assert sha in README_PATH.read_text(encoding="utf-8"), "README.md does not quote the manifest SHA-256"

    elapsed = time.monotonic() - t0
    print(
        "Paper 15: all finite claims certified in exact arithmetic "
        f"(gmpy2={_backend.HAS_GMPY2}) in {elapsed:.2f}s | manifest SHA-256: {sha}"
    )
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify the finite claims of Paper 15.")
    parser.add_argument("--write-manifest", action="store_true", help="rewrite paper15_certificates.json")
    args = parser.parse_args()
    verify_all(write_manifest=args.write_manifest)


if __name__ == "__main__":
    main()
