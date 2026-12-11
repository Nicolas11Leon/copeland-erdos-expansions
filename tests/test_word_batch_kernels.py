"""Word-batched Lüroth and continued-fraction kernels versus independent exact oracles.

The Lüroth and continued-fraction kernels in ``ceexp.expansions`` certify terms in
Lehmer-style batches on outward-rounded word enclosures of the interval and apply each
batch's exact map to the full endpoints. These tests compare them, on both backends, with
exact-integer oracles that step both endpoints one term at a time. The intervals are chosen
to stress batch boundaries: cylinder edges, Lüroth fixed points, points near 0 and 1, the
endpoint x = 1, wide rational intervals, ``max_terms`` caps that fall inside a batch, and
small ``base_bits`` values that force the recursive half-precision path.
"""

import ast
import inspect
import random
import unittest
from collections.abc import Iterator
from fractions import Fraction

from ceexp import _backend
from ceexp.expansions import _certify_rec, _certify_rec_cf


# --- Independent exact-integer oracles (no ceexp calls) ---
def luroth_oracle(lo: int, hi: int, d: int, max_terms: int | None) -> list[int]:
    """Lüroth digits shared by every point of [lo/d, hi/d], for 0 < lo < hi <= d."""
    out: list[int] = []
    while lo > 0 and hi > lo and (max_terms is None or len(out) < max_terms):
        # Digit a has cylinder [1/a, 1/(a - 1)); x = 1 has digit 2.
        a_lo = 2 if lo == d else -(-d // lo)
        a_hi = 2 if hi == d else -(-d // hi)
        if a_lo != a_hi:
            break
        out.append(a_lo)
        lo = (a_lo - 1) * (a_lo * lo - d)
        hi = (a_lo - 1) * (a_lo * hi - d)
    return out


def cf_oracle(lo_n: int, lo_d: int, hi_n: int, hi_d: int, max_terms: int | None) -> list[int]:
    """Continued-fraction quotients shared by every point of [lo_n/lo_d, hi_n/hi_d]."""
    out: list[int] = []
    while lo_d > 0 and hi_d > 0 and (max_terms is None or len(out) < max_terms):
        q_lo, r_lo = divmod(lo_n, lo_d)
        q_hi, r_hi = divmod(hi_n, hi_d)
        if q_lo != q_hi:
            break
        out.append(q_lo)
        if r_lo == 0 or r_hi == 0:
            break
        # x -> 1/(x - q) reverses the interval.
        lo_n, lo_d, hi_n, hi_d = hi_d, r_hi, lo_d, r_lo
    return out


def _intervals(rng: random.Random) -> Iterator[tuple[int, int, int]]:
    """Deterministic (lo, hi, d) with 0 < lo < hi <= d."""
    # Digit intervals [n/d, (n + 1)/d] in several bases and sizes.
    for n in (1, 2, 5, 13, 40, 120, 400, 1500):
        d = 10**n
        lo = rng.randrange(1, d)
        yield lo, lo + 1, d
        b = rng.choice((2, 3, 7, 16))
        d = b ** max(1, (n * 10) // (3 * max(1, b.bit_length() - 1)))
        lo = rng.randrange(1, d)
        yield lo, lo + 1, d
    for n in (30, 700):
        d = 10**n
        for k in range(2, 9):
            # Just inside and just outside the Lüroth cylinder edge 1/k.
            for eps_exp in (n // 3, n - 3):
                for sgn in (-1, 1):
                    lo = int((Fraction(1, k) + sgn * Fraction(rng.randrange(1, 9), 10**eps_exp)) * d)
                    if 0 < lo < d - 1:
                        yield lo, lo + 1, d
            # Near the fixed point of the digit-k branch, where digit k repeats.
            fixed = Fraction(k - 1, k * k - k - 1)
            lo = int((fixed + Fraction(rng.randrange(1, 9), 10 ** (n // 2))) * d)
            if 0 < lo < d - 1:
                yield lo, lo + 1, d
        for t in (1, n // 2, n - 2):
            yield d - 10**t, d - 10**t + 1, d  # x close to 1: long runs of digit 2
            yield 10**t, 10**t + 1, d  # tiny x: one huge first digit
        yield d - 1, d, d  # hi = 1 exactly
        yield d // 2, d // 2 + 1, d  # lo = 1/2: the lower endpoint reaches 0 after one digit 2
    # An endpoint exactly on a cylinder edge 1/k (the open end of cylinder k + 1, the closed
    # end of cylinder k), directly or as an exact preimage under a few random digits; small
    # n keeps the batch words exact, large n makes them rounded so the exact step decides.
    for n in (20, 300):
        for k in (2, 3, 5, 9):
            x = Fraction(1, k)
            for _ in range(rng.randrange(0, 4)):
                a = rng.randrange(2, 10)
                x = (x + a - 1) / (a * (a - 1))  # the point of cylinder a that maps to x
            d = x.denominator * 10**n
            e = x.numerator * 10**n
            yield e - 1, e, d  # hi on the edge
            yield e, e + 1, d  # lo on the edge
    # Wide interval above the stdlib short-prefix cutoff (4096 bits).
    d = (1 << 6000) + 12345
    yield d // 3, 2 * d // 3, d
    # Wide rational intervals with arbitrary denominators.
    for _ in range(24):
        bits = rng.choice((8, 64, 300, 2000, 6000))
        d = rng.getrandbits(bits) | 1 | (1 << (bits - 1))
        lo = rng.randrange(1, d - 1)
        hi = min(d, lo + rng.randrange(1, 1 + max(1, d >> rng.randrange(1, bits))))
        yield lo, hi, d


class TestWordBatchKernels(unittest.TestCase):
    def test_oracles_have_zero_ceexp_dependencies(self) -> None:
        source = inspect.getsource(luroth_oracle) + "\n" + inspect.getsource(cf_oracle)
        names = {node.id for node in ast.walk(ast.parse(source)) if isinstance(node, ast.Name)}
        self.assertEqual(names & {"ceexp", "expansions", "_certify_rec", "_certify_rec_cf"}, set())

    def _check_backend(self) -> int:
        gmpy2 = _backend.gmpy2

        def as_backend(v: int) -> int:
            return gmpy2.mpz(v) if gmpy2 is not None else v

        rng = random.Random(20261211)
        checks = 0
        for lo, hi, d in _intervals(rng):
            for cap in (None, rng.randrange(1, 4), rng.randrange(5, 150)):
                for base_bits in (4096, 256):
                    args = (as_backend(lo), as_backend(hi), as_backend(d))
                    got = _certify_rec("luroth", *args, cap, base_bits)
                    self.assertEqual(got, luroth_oracle(lo, hi, d, cap), ("luroth", lo, hi, d, cap, base_bits))
                    # base_bits=None takes the default cutoff and the stdlib short-prefix check.
                    cf_bits = None if base_bits == 4096 else base_bits
                    got_cf = _certify_rec_cf(args[0], args[2], args[1], args[2], cap, cf_bits)
                    self.assertEqual(got_cf, cf_oracle(lo, d, hi, d, cap), ("cf", lo, hi, d, cap, base_bits))
                    self.assertTrue(all(type(t) is int for t in got + got_cf))
                    checks += 1
        return checks

    def test_kernels_match_oracles_default_backend(self) -> None:
        self.assertGreater(self._check_backend(), 300)

    def test_kernels_match_oracles_stdlib_backend(self) -> None:
        with _backend.force_stdlib():
            self.assertGreater(self._check_backend(), 300)


if __name__ == "__main__":
    unittest.main()
