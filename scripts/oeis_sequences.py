#!/usr/bin/env python3
"""Exact terms and b-files of the OEIS candidates of Papers 18, 22 and 23 (#449, #204).

Every term is exact, and every primality decision is made below ``2^64``, where the
Miller-Rabin test of ``ceexp`` is deterministic: a sequence stops where that ends.

``level_irreducibles_base10``, ``level_irreducibles_base2``
    ``a(k) = |D_k^(b)|``, the numerators ``m < b^k`` with no factorization
    ``m * b^k = a * c``, ``1 <= a, c < b^k`` (Paper 18). Counted with a segmented bitmap of
    ``[b^k / p_1, b^k)``, below which every ``m`` is reducible: ``m = j * q`` is reducible
    through ``(j, q)`` when a divisor ``g`` of ``b^k`` with ``g > j`` and ``q * g < b^k``
    holds every prime of ``b`` that divides ``q`` to its full power. Base 2 adds the
    recursion ``|D_k^(2)| = sum_{i <= k} |D_i^(2),x|`` over the odd numerators.
``first_composite_impostor_base2``
    ``a(k) = m_imp(2, k)``, ``k >= 4``: the least odd composite of ``D_k^(2)`` (Paper 22).
``largest_super_unit_composite_base2``
    ``a(k) = M_max(2, k)``, ``k >= 3``: the largest odd composite of ``M_k^(2)``, the
    super-unit irreducibles between ``2^k`` and the wall ``2^(k+1)`` (Paper 23).
``lower_threshold_primorial_numerator``, ``..._denominator`` and ``upper_threshold_...``
    The thresholds ``theta*`` (lower) and ``Theta*`` (upper) of Paper 23 at the primorials
    ``P_m# = 2 * 3 * ... * p_m``, ``m >= 2``, from ``certify_prime_purity_thresholds``, whose
    certificate is checked. (Names differ by more than case: b-files share a directory on
    case-insensitive file systems.)

For the two base-2 extremes, an odd ``m`` of bit length ``k`` lies in ``D_k^(2)`` exactly
when no divisor of ``m`` has a larger binary mantissa than ``m``, and an odd ``m`` of bit
length ``k + 1`` lies in ``M_k^(2)`` exactly when no proper divisor ``d > 1`` has a
smaller one. A first member bounds the extreme, and every factor of a better composite
then lies in a window of width ``O(2^(k/2) * eps)`` above (or below) a power of two.

Usage::

    python scripts/oeis_sequences.py --sequence first_composite_impostor_base2 --terms 60 \\
        --out docs/oeis/bfiles
    python scripts/oeis_sequences.py --check docs/oeis/bfiles
"""

from __future__ import annotations

import argparse
import sys
import time
from bisect import bisect_right
from collections.abc import Callable, Iterator
from functools import lru_cache
from math import isqrt, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ceexp import primes_up_to  # noqa: E402
from ceexp.generators import certify_prime_purity_thresholds  # noqa: E402
from ceexp.generators.rings import _factor  # noqa: E402
from ceexp.residue import _is_prime_mr  # noqa: E402
from ceexp.verify import BFileVerification, parse_bfile, verify_integer_bfile  # noqa: E402

DETERMINISTIC_LIMIT = 1 << 64
SEGMENT_BYTES = 1 << 27


class BeyondDeterministicRange(ArithmeticError):
    """A term would need a primality decision at or above ``2^64``."""


def _is_prime(n: int) -> bool:
    if n >= DETERMINISTIC_LIMIT:
        raise BeyondDeterministicRange(n)
    return _is_prime_mr(n)


def _factorization(n: int) -> dict[int, int]:
    if n >= DETERMINISTIC_LIMIT:
        raise BeyondDeterministicRange(n)
    return _factor(n) if n > 1 else {}


def _divisors(factors: dict[int, int]) -> list[int]:
    out = [1]
    for p, e in factors.items():
        out = [d * p**i for d in out for i in range(e + 1)]
    return out


def _merge(a: dict[int, int], b: dict[int, int]) -> dict[int, int]:
    out = dict(a)
    for p, e in b.items():
        out[p] = out.get(p, 0) + e
    return out


# --- |D_k^(b)| -------------------------------------------------------------------------


def _mark(bitmap: bytearray, ones: memoryview, start: int, first: int, last: int, step: int) -> None:
    """Mark ``first, first + step, ..., <= last`` in the segment starting at ``start``,
    clipped to it; ``first`` is the first term of the progression."""
    end = start + len(bitmap) - 1
    if first < start:
        first += (start - first + step - 1) // step * step
    last = min(last, end)
    if first > last:
        return
    count = (last - first) // step + 1
    bitmap[first - start : last - start + 1 : step] = ones[:count]


def count_level_irreducibles(k: int, base: int = 10, *, segment: int = SEGMENT_BYTES, split: int | None = None) -> int:
    """``|D_k^(b)|``: the numerators ``m < b^k`` that no ``m * b^k = a * c`` with
    ``1 <= a, c < b^k`` reaches, counted in segments of ``segment`` numerators. The pairs
    ``(j, q)`` with ``j <= split`` are marked by ``j``, the others by ``q``; any ``split``
    gives the same count."""
    if k < 1 or base < 2:
        raise ValueError("need k >= 1 and base >= 2")
    n = base**k
    primes = sorted(_factor(base))
    rad = prod(primes)
    full = {p: n // _strip(n, p) for p in primes}  # p^(v_p(n))
    lo = n // primes[0]  # every m < n / p_1 is reducible
    if lo == 0:
        lo = 1
    all_divisors = sorted(_divisors(_factor(n)))
    # The admissible divisors g of n for each type: the set of primes of the base that divide q.
    types: dict[frozenset[int], list[int]] = {}
    residues: list[tuple[int, list[int]]] = []
    for r in range(rad):
        kind = frozenset(p for p in primes if r % p == 0)
        if len(kind) == len(primes):
            continue  # g = n, and q * g < n has no solution
        if kind not in types:
            types[kind] = [g for g in all_divisors if all(g % full[p] == 0 for p in kind)]
        residues.append((r, types[kind]))
    # Pairs (j, q) with j <= split by j; the others (q < n / split) by q.
    if split is None:
        split = max(1, isqrt(n // max(1, rad * len(residues))))
    q_last = (n - 1) // (split + 1)
    total = 0
    ones = memoryview(b"\x01" * (segment + 1))
    for start in range(lo, n, segment):
        bitmap = bytearray(min(segment, n - start))
        end = start + len(bitmap) - 1
        for j in range(1, split + 1):
            for r, admissible in residues:
                i = bisect_right(admissible, j)
                if i == len(admissible):
                    continue
                q_max = (n - 1) // admissible[i]
                q_min = max(1, -(-lo // j), -(-start // j))
                q0 = q_min + (r - q_min) % rad
                if q0 > q_max or j * q0 > end:
                    continue
                _mark(bitmap, ones, start, j * q0, j * q_max, j * rad)
        for q in range(1, q_last + 1):
            divisors_of_type = types.get(frozenset(p for p in primes if q % p == 0))
            if divisors_of_type is None:
                continue
            i = bisect_right(divisors_of_type, (n - 1) // q) - 1
            if i < 0:
                continue
            j_max = divisors_of_type[i] - 1
            j_min = max(split + 1, -(-lo // q), -(-start // q))
            if j_min > j_max or j_min * q > end:
                continue
            _mark(bitmap, ones, start, j_min * q, j_max * q, q)
        total += len(bitmap) - bitmap.count(1)
    return total


def _strip(n: int, p: int) -> int:
    while n % p == 0:
        n //= p
    return n


def count_odd_level_irreducibles_base2(i: int, *, segment: int = SEGMENT_BYTES) -> int:
    """``|D_i^(2),x|``: the odd numerators of ``D_i^(2)``. For ``i >= 2`` they lie in
    ``(2^(i-1), 2^i)``, and an odd ``m`` there is reducible exactly when ``m = j * q``
    with ``j, q`` odd and ``bitlen(j) + bitlen(q) = i`` (a carry)."""
    if i < 1:
        raise ValueError("need i >= 1")
    if i == 1:
        return 1  # m = 1
    lo = (1 << (i - 1)) + 1  # the first odd numerator; index (m - lo) // 2
    size = 1 << (i - 2)
    total = 0
    ones = memoryview(b"\x01" * (segment // 3 + 1))
    for start in range(0, size, segment):
        bitmap = bytearray(min(segment, size - start))
        m_first, m_end = lo + 2 * start, lo + 2 * (start + len(bitmap) - 1)
        j = 3
        while j * j < (1 << i):
            q_max = (1 << (i - j.bit_length())) - 1
            q_min = max(j, -(-max(lo, m_first) // j))
            q_min |= 1
            if q_min <= q_max and j * q_min <= m_end:
                first = (j * q_min - lo) // 2
                last = (j * q_max - lo) // 2
                _mark(bitmap, ones, start, first, last, j)
            j += 2
        total += len(bitmap) - bitmap.count(1)
    return total


def level_irreducibles_base2(terms: int) -> list[int]:
    out, running = [], 0
    for i in range(1, terms + 1):
        running += count_odd_level_irreducibles_base2(i)
        out.append(running)
    return out


# --- m_imp(2, k) and M_max(2, k) ----------------------------------------------------------


def _impostor_member(m: int, k: int, factors: dict[int, int]) -> bool:
    """``m`` odd of bit length ``k`` lies in ``D_k^(2)``: no divisor has a larger mantissa."""
    return all(d << (k - d.bit_length()) <= m for d in _divisors(factors))


def _super_unit_member(m: int, k: int, factors: dict[int, int]) -> bool:
    """``m`` odd of bit length ``k + 1`` lies in ``M_k^(2)``: every proper divisor
    ``d > 1`` has a larger mantissa."""
    return all(d << (k + 1 - d.bit_length()) > m for d in _divisors(factors) if 1 < d < m)


def _next_prime(n: int) -> int:
    """The least prime above an even ``n >= 2``."""
    n += 1
    while not _is_prime(n):
        n += 2
    return n


def _previous_prime(n: int) -> int:
    """The largest prime below an even ``n >= 4``."""
    n -= 1
    while not _is_prime(n):
        n -= 2
    return n


def _cofactor(p: int, s: int) -> dict[int, int] | None:
    """The factorization of ``p * s`` when ``p`` is its least prime factor, else ``None``:
    below ``p^2`` the cofactor ``s >= p`` must itself be prime."""
    if s < p * p:
        return {p: 1, s: 1} if _is_prime(s) else None
    cofactor = _factorization(s)
    return _merge({p: 1}, cofactor) if min(cofactor) >= p else None


def first_composite_impostor_base2(k: int) -> int:
    """``m_imp(2, k)``, the least odd composite of ``D_k^(2)`` (``2^k`` if none), ``k >= 4``."""
    if k < 4:
        raise ValueError("m_imp(2, k) is defined for k >= 4")
    lo, hi = 1 << (k - 1), 1 << k
    best = hi
    # A first member: two least primes above powers of two, both below 2^64.
    for a in range(max(1, k - 1 - 63), min(k - 2, 63) + 1):
        p, q = _next_prime(1 << a), _next_prime(1 << (k - 1 - a))
        m = p * q
        if lo < m < best and _impostor_member(m, k, _merge({p: 1}, {q: 1})):
            best = m
    # Every composite member m < best has its least prime factor p <= isqrt(best) with
    # mantissa at most that of m: p << (k - bitlen(p)) <= m < best.
    root = isqrt(best)
    for e in range(2, root.bit_length() + 1):
        p_hi = min((1 << e) - 1, (best - 1) >> (k - e), root)
        for p in range((1 << (e - 1)) | 1, p_hi + 1, 2):
            if not _is_prime(p):
                continue
            s = max(p, lo // p + 1) | 1
            while p * s < best:
                factors = _cofactor(p, s)
                if factors is not None and _impostor_member(p * s, k, factors):
                    best = p * s
                    break
                s += 2
    return best


def largest_super_unit_composite_base2(k: int) -> int:
    """``M_max(2, k)``, the largest odd composite of ``M_k^(2)`` in ``(2^k, 2^(k+1))``, ``k >= 3``."""
    if k < 3:
        raise ValueError("M_max(2, k) is defined for k >= 3")
    lo, hi = 1 << k, 1 << (k + 1)
    best = lo
    for a in range(max(2, k + 1 - 64), min(k - 1, 64) + 1):
        p, q = _previous_prime(1 << a), _previous_prime(1 << (k + 1 - a))
        m = p * q
        if best < m < hi and _super_unit_member(m, k, _merge({p: 1}, {q: 1})):
            best = m
    # Every composite member m > best has its least prime factor p <= isqrt(hi - 1) with
    # mantissa above that of m: p << (k + 1 - bitlen(p)) > m > best.
    root = isqrt(hi - 1)
    for e in range(2, root.bit_length() + 1):
        p_lo = max(1 << (e - 1), (best >> (k + 1 - e)) + 1) | 1
        for p in range(p_lo, min((1 << e) - 1, root) + 1, 2):
            if not _is_prime(p):
                continue
            s = (hi - 1) // p
            s -= s % 2 == 0
            while s >= p and p * s > best:
                factors = _cofactor(p, s)
                if factors is not None and _super_unit_member(p * s, k, factors):
                    best = p * s
                    break
                s -= 2
    if best == lo:
        raise ArithmeticError(f"no odd composite in M_{k}^(2)")
    return best


# --- theta*(P_m#) and Theta*(P_m#) ---------------------------------------------------------


@lru_cache(maxsize=None)
def primorial_thresholds(m: int) -> tuple[tuple[int, int], tuple[int, int]]:
    """``(theta*, Theta*)`` of ``P_m#`` as reduced ``(numerator, denominator)`` pairs, ``m >= 2``,
    from a certificate that is checked from scratch."""
    if m < 2:
        raise ValueError("P_m# needs two distinct primes: m >= 2")
    base = prod(primes_up_to(_nth_prime_bound(m))[:m])
    certificate = certify_prime_purity_thresholds(base)
    if not certificate.verify():
        raise ArithmeticError(f"the certificate of P_{m}# = {base} does not verify")
    low, high = certificate.lower_threshold, certificate.upper_threshold
    return (low.numerator, low.denominator), (high.numerator, high.denominator)


def _nth_prime_bound(m: int) -> int:
    bound = 16
    while len(primes_up_to(bound)) < m:
        bound *= 2
    return bound


# --- Registry, b-files and checks -------------------------------------------------------


Sequence = tuple[int, Callable[[int], int], str]


SEQUENCES: dict[str, Sequence] = {
    "level_irreducibles_base10": (1, lambda k: count_level_irreducibles(k, 10), "a(k) = |D_k^(10)|"),
    "level_irreducibles_base2": (1, lambda k: sum(count_odd_level_irreducibles_base2(i) for i in range(1, k + 1)), "a(k) = |D_k^(2)|"),
    "first_composite_impostor_base2": (4, first_composite_impostor_base2, "a(k) = m_imp(2, k)"),
    "largest_super_unit_composite_base2": (3, largest_super_unit_composite_base2, "a(k) = M_max(2, k)"),
    "lower_threshold_primorial_numerator": (2, lambda m: primorial_thresholds(m)[0][0], "a(m) = numerator of theta*(P_m#)"),
    "lower_threshold_primorial_denominator": (2, lambda m: primorial_thresholds(m)[0][1], "a(m) = denominator of theta*(P_m#)"),
    "upper_threshold_primorial_numerator": (2, lambda m: primorial_thresholds(m)[1][0], "a(m) = numerator of Theta*(P_m#)"),
    "upper_threshold_primorial_denominator": (2, lambda m: primorial_thresholds(m)[1][1], "a(m) = denominator of Theta*(P_m#)"),
}


def terms(name: str, count: int) -> Iterator[tuple[int, int, float]]:
    """``(n, a(n), seconds)`` for the first ``count`` terms of ``name``."""
    offset, function, _ = SEQUENCES[name]
    if name == "level_irreducibles_base2":
        running = 0
        for n in range(offset, offset + count):
            t0 = time.perf_counter()
            running += count_odd_level_irreducibles_base2(n)
            yield n, running, time.perf_counter() - t0
        return
    for n in range(offset, offset + count):
        t0 = time.perf_counter()
        value = function(n)
        yield n, value, time.perf_counter() - t0


def write_bfile(path: Path, name: str, rows: list[tuple[int, int]]) -> None:
    _, _, title = SEQUENCES[name]
    lines = [f"# {name}: {title}", "# Exact terms from scripts/oeis_sequences.py (ceexp, #449)."]
    lines += [f"{n} {value}" for n, value in rows]
    tmp = path.with_suffix(".tmp")
    tmp.write_text("\n".join(lines) + "\n", encoding="utf-8")
    tmp.replace(path)


def check_bfile(path: Path) -> BFileVerification:
    """Recompute every term of the b-file ``b_<name>.txt`` and compare them."""
    name = path.stem.removeprefix("b_")
    offset, function, _ = SEQUENCES[name]
    if name == "level_irreducibles_base2":
        return verify_integer_bfile(path, level_irreducibles_base2(len(parse_bfile(path))), offset)
    return verify_integer_bfile(path, function, offset)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--sequence", choices=sorted(SEQUENCES))
    parser.add_argument("--terms", type=int, default=10)
    parser.add_argument("--out", type=Path, help="directory of the b-file b_<sequence>.txt")
    parser.add_argument("--check", type=Path, help="recompute every b-file of this directory")
    args = parser.parse_args(argv)
    if args.check is not None:
        failed = 0
        for path in sorted(args.check.glob("b_*.txt")):
            result = check_bfile(path)
            print(f"{path.name}: {result.status} ({result.detail})")
            failed += not result.ok
        return 1 if failed else 0
    if args.sequence is None:
        parser.error("give --sequence or --check")
    rows = []
    try:
        for n, value, seconds in terms(args.sequence, args.terms):
            print(f"{n} {value}  [{seconds:.2f} s]", flush=True)
            rows.append((n, value))
    except BeyondDeterministicRange as exc:
        print(f"stopped: the next term needs a primality decision at {exc.args[0]} >= 2^64", flush=True)
    if args.out is not None:
        args.out.mkdir(parents=True, exist_ok=True)
        write_bfile(args.out / f"b_{args.sequence}.txt", args.sequence, rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
