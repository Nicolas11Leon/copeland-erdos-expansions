"""Differential tests: the contract-8 streams of ``ceexp-core`` against the Python reference.

Contract version 8 adds Rust twins of the generators of ``ceexp.generators``: streams that
hand out the primes (all of them, or those coprime to a base), the k-almost primes, the
records of tau and tau_r and the terms of linear recurrences a batch at a time, and the
decimal levels of ``ceexp.generators.rings``. These tests drain the native streams
directly and compare them with the Python generators run under ``force_stdlib()``: the
same terms in the same order, for every argument inside the native domain, and an
exception that ``ceexp`` catches for every argument outside it (``ceexp`` then runs its
Python code; see ``tests/test_native_dispatch.py``). The module is skipped when
``ceexp-core`` is not installed.
"""

from __future__ import annotations

import unittest
from collections.abc import Callable, Iterator
from functools import partial
from itertools import islice
from typing import Any

from ceexp import _backend
from ceexp.generators import composite as gc
from ceexp.generators import patterns as gpat
from ceexp.generators import primes as gpr
from ceexp.generators import rings as gr

KERNELS = (
    "prime_stream",
    "almost_prime_stream",
    "record_stream",
    "recurrence_stream",
    "decimal_level_irreducibles",
    "decimal_cross_level_uncovered",
)
REFUSED = (ArithmeticError, MemoryError, TypeError, ValueError)
U64_MAX = (1 << 64) - 1


def _native() -> Any:
    with _backend.force_backend("rust"):
        return _backend.native()


def _reference(make: Callable[[], Iterator[Any]], count: int | None = None) -> list[Any]:
    """The first ``count`` items (all if None) of the Python generator ``make()``."""
    with _backend.force_stdlib():
        items = make()
        return list(items if count is None else islice(items, count))


def _drain(stream: Any, batch: int, count: int | None = None) -> list[int]:
    """Batches of ``batch`` terms until the stream ends or ``count`` terms arrived."""
    out: list[int] = []
    while count is None or len(out) < count:
        size = batch if count is None else min(batch, count - len(out))
        got = stream.next_batch(size)
        if not got:
            break
        out.extend(got)
    return out


def _records(stream: Any, count: int | None = None) -> list[gc.MultiplicativeRecord]:
    """Records of a native stream, as ``MultiplicativeRecord``."""
    out: list[gc.MultiplicativeRecord] = []
    while count is None or len(out) < count:
        record = stream.next_record()
        if record is None:
            break
        value, score, exponents, primes = record
        out.append(gc.MultiplicativeRecord(value, score, tuple(exponents), tuple(primes)))
    return out


@unittest.skipUnless(_backend.HAS_RUST, "ceexp-core is not installed")
class TestNativeGenerators(unittest.TestCase):
    native: Any

    @classmethod
    def setUpClass(cls) -> None:
        cls.native = _native()

    def test_contract_8_functions_exist(self) -> None:
        self.assertEqual(self.native.CONTRACT_VERSION, _backend.NATIVE_CONTRACT)
        self.assertGreaterEqual(_backend.NATIVE_CONTRACT, 8)
        for name in KERNELS:
            self.assertTrue(callable(getattr(self.native, name)), name)

    def test_bounded_primes(self) -> None:
        # Limits around the segment sizes of both sieves, in batches of every size.
        limits = (0, 1, 2, 3, 4, 10, 100, 1_000, 65_536, 131_071, 131_072, 131_073, 524_289, 10**6)
        for limit in limits:
            expected = _reference(partial(gpr.iter_primes, limit=limit))
            for batch in (1, 7, 64, 100_000):
                got = _drain(self.native.prime_stream(limit, None), batch)
                self.assertEqual(got, expected, f"limit {limit}, batch {batch}")

    def test_unbounded_primes(self) -> None:
        expected = _reference(gpr.iter_primes, 150_000)
        self.assertEqual(_drain(self.native.prime_stream(None, None), 4_096, 150_000), expected)

    def test_primes_coprime_to_a_base(self) -> None:
        for base in (2, 3, 6, 10, 12, 30, 210, 2**61 - 1, U64_MAX):
            expected = _reference(partial(gr.iter_z_inv_b_primes, base), 20_000)
            got = _drain(self.native.prime_stream(None, base), 999, 20_000)
            self.assertEqual(got, expected, f"base {base}")
            expected = _reference(partial(gr.iter_z_inv_b_primes, base, limit=10_000))
            self.assertEqual(_drain(self.native.prime_stream(10_000, base), 64), expected, f"base {base}")

    def test_k_almost_primes(self) -> None:
        for k in (2, 3, 4, 5, 6):
            expected = _reference(partial(gpr.iter_k_almost_primes, k), 20_000)
            got = _drain(self.native.almost_prime_stream(k, None, None), 1_000, 20_000)
            self.assertEqual(got, expected, f"k = {k}")
            for limit in (0, 3, 4, 7, 8, 100, 65_535, 65_536, 65_537):
                expected = _reference(partial(gpr.iter_k_almost_primes, k, limit=limit))
                got = _drain(self.native.almost_prime_stream(k, limit, None), 333)
                self.assertEqual(got, expected, f"k = {k}, limit {limit}")
        # Several segments of the native sieve.
        expected = _reference(partial(gpr.iter_k_almost_primes, 3, limit=300_000))
        self.assertEqual(_drain(self.native.almost_prime_stream(3, 300_000, None), 4_096), expected)

    def test_semiprimes_on_both_python_paths(self) -> None:
        # Python marks products up to 2,000,000 and sieves above; the stream sieves both.
        for limit in (4, 5, 1_000, 1_999_999, 2_000_000, 2_000_001):
            expected = _reference(partial(gpr.iter_semiprimes, limit=limit))
            got = _drain(self.native.almost_prime_stream(2, limit, None), 65_536)
            self.assertEqual(got, expected, f"limit {limit}")
        expected = _reference(gpr.iter_semiprimes, 100_000)
        self.assertEqual(_drain(self.native.almost_prime_stream(2, None, None), 8_192, 100_000), expected)

    def test_semiprimes_coprime_to_a_base(self) -> None:
        for base in (2, 3, 10, 30, 2**61 - 1):
            expected = _reference(partial(gr.iter_z_inv_b_semiprimes, base), 10_000)
            got = _drain(self.native.almost_prime_stream(2, None, base), 500, 10_000)
            self.assertEqual(got, expected, f"base {base}")
            expected = _reference(partial(gr.iter_z_inv_b_semiprimes, base, limit=5_000))
            self.assertEqual(_drain(self.native.almost_prime_stream(2, 5_000, base), 77), expected, f"base {base}")

    def test_divisor_records(self) -> None:
        score = gc.divisor_count_from_exponents
        for include_one in (True, False):
            expected = _reference(partial(gc.iter_multiplicative_records, score, include_one=include_one), 120)
            got = _records(self.native.record_stream(None, None, None, None, include_one), 120)
            self.assertEqual(got, expected, f"include_one {include_one}")
            for limit in (-1, 0, 1, 2, 3, 10**6, 10**30):
                expected = _reference(
                    partial(gc.iter_multiplicative_records, score, limit=limit, include_one=include_one)
                )
                got = _records(self.native.record_stream(None, limit, None, None, include_one))
                self.assertEqual(got, expected, f"limit {limit}, include_one {include_one}")
        for max_exp in (1, 2, 3):
            expected = _reference(partial(gc.iter_multiplicative_records, score, max_exp=max_exp), 40)
            got = _records(self.native.record_stream(None, None, max_exp, None, False), 40)
            self.assertEqual(got, expected, f"max_exp {max_exp}")
        for base in (1, 2, 3, 10, 30, U64_MAX):
            expected = _reference(partial(gc.iter_multiplicative_records, score, coprime_to=base), 50)
            got = _records(self.native.record_stream(None, None, None, base, False), 50)
            self.assertEqual(got, expected, f"coprime to {base}")

    def test_tau_r_records(self) -> None:
        for r in (1, 2, 3, 4, 5, 6):
            score = partial(gc.tau_r_from_exponents, r=r)
            for coprime_to in (None, 10):
                expected = _reference(partial(gc.iter_tau_r_records, r, coprime_to=coprime_to), 35)
                got = _records(self.native.record_stream(r, None, r, coprime_to, False), 35)
                self.assertEqual(got, expected, f"r = {r}, coprime to {coprime_to}")
            expected = _reference(partial(gc.iter_tau_r_records, r, limit=10**15))
            self.assertEqual(_records(self.native.record_stream(r, 10**15, r, None, False)), expected, f"r = {r}")
            # Any order with any exponent cap and with 1: the kernel walks the same heap.
            expected = _reference(
                partial(gc.iter_multiplicative_records, score, max_exp=2, include_one=True), 30
            )
            self.assertEqual(_records(self.native.record_stream(r, None, 2, None, True), 30), expected, f"r = {r}")

    def test_linear_recurrences(self) -> None:
        cases = [
            ((1,), (7,)),
            ((1, 1), (1, 1)),
            ((1, 1), (0, 0)),
            ((1, 1), (2, -1)),
            ((1, 1, 1), (1, 1, 2)),
            ((1, 1, 1, 1, 1), (1, 1, 1, 1, 1)),
            ((2, 1), (0, 1)),
            ((3, -2, 5), (-1, 4, 0)),
            ((0, 0, 1), (5, 6, 7)),
            ((-1,), (3,)),
            ((10**30, -(10**20)), (10**25, 1)),
        ]
        for coeffs, init in cases:
            expected = _reference(partial(gpat.iter_linear_recurrence, coeffs, init), len(init) + 600)
            got = _drain(self.native.recurrence_stream(list(coeffs), list(init)), 97, 600)
            self.assertEqual(got, expected[len(init) :], f"{coeffs} {init}")

    def test_decimal_levels(self) -> None:
        for base, levels in ((10, 4), (2, 9), (3, 6), (7, 4), (12, 3)):
            for k in range(1, levels + 1):
                expected = _reference(lambda: iter([gr.decimal_level_irreducibles(k, base=base)]))[0]
                self.assertEqual(self.native.decimal_level_irreducibles(k, base), expected, f"k = {k}, base {base}")
                if k >= 2:
                    expected = _reference(lambda: iter([gr.decimal_cross_level_uncovered(k, base=base)]))[0]
                    self.assertEqual(
                        self.native.decimal_cross_level_uncovered(k, base), expected, f"k = {k}, base {base}"
                    )

    def test_streams_stay_ended(self) -> None:
        stream = self.native.prime_stream(10, None)
        self.assertEqual(stream.next_batch(100), [2, 3, 5, 7])
        self.assertEqual(stream.next_batch(100), [])
        self.assertEqual(stream.next_batch(100), [])
        stream = self.native.almost_prime_stream(2, 10, None)
        self.assertEqual(stream.next_batch(2), [4, 6])
        self.assertEqual(stream.next_batch(9), [9, 10])
        self.assertEqual(stream.next_batch(9), [])
        stream = self.native.record_stream(None, 6, None, None, True)
        self.assertEqual([stream.next_record()[0] for _ in range(4)], [1, 2, 4, 6])
        self.assertIsNone(stream.next_record())
        self.assertIsNone(stream.next_record())
        # A batch of 0 terms is empty but does not end the stream.
        stream = self.native.prime_stream(None, None)
        self.assertEqual(stream.next_batch(0), [])
        self.assertEqual(stream.next_batch(3), [2, 3, 5])

    def test_refusals_are_exceptions_that_ceexp_catches(self) -> None:
        cases: list[tuple[str, tuple[Any, ...]]] = [
            ("prime_stream", (-1, None)),
            ("prime_stream", (2**64, None)),
            ("prime_stream", (None, 0)),
            ("prime_stream", (None, -10)),
            ("prime_stream", (10.0, None)),
            ("almost_prime_stream", (1, None, None)),
            ("almost_prime_stream", (0, None, None)),
            ("almost_prime_stream", (64, None, None)),
            ("almost_prime_stream", (-2, None, None)),
            ("almost_prime_stream", (2, None, 0)),
            ("almost_prime_stream", (2, 2**64, None)),
            ("record_stream", (None, None, 0, None, True)),
            ("record_stream", (None, None, None, 0, True)),
            ("record_stream", (-1, None, None, None, True)),
            ("record_stream", (2**32, None, None, None, False)),
            ("record_stream", (None, 1e6, None, None, True)),
            ("record_stream", (None, None, None, None, 1)),
            ("recurrence_stream", ([], [])),
            ("recurrence_stream", ([1, 1], [1])),
            ("recurrence_stream", ([1.0], [1])),
            ("decimal_level_irreducibles", (0, 10)),
            ("decimal_level_irreducibles", (2, 1)),
            ("decimal_level_irreducibles", (40, 10)),
            ("decimal_level_irreducibles", (-1, 10)),
            ("decimal_cross_level_uncovered", (1, 10)),
            ("decimal_cross_level_uncovered", (3, 0)),
        ]
        for name, args in cases:
            with self.assertRaises(REFUSED, msg=f"{name}{args}"):
                getattr(self.native, name)(*args)
        stream = self.native.prime_stream(None, None)
        with self.assertRaises(REFUSED):
            stream.next_batch(-1)


if __name__ == "__main__":
    unittest.main()
