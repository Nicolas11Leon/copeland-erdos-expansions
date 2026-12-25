"""Unit tests for ceexp.generators (primes, composite records, and generic patterns)."""

from __future__ import annotations

from bisect import bisect_right
from collections.abc import Iterator
from functools import partial
from itertools import islice
from math import gcd, prod
import unittest
from unittest import mock

from ceexp.generators import composite, primes
from ceexp.generators import (
    iter_coprime_hcns,
    iter_factorials,
    iter_filtered,
    iter_hcns,
    iter_k_almost_primes,
    iter_kbonacci,
    iter_linear_recurrence,
    iter_mapped,
    iter_pattern,
    iter_polynomial,
    iter_powers,
    iter_primes,
    iter_primorials,
    iter_semiprimes,
    iter_tau_r_records,
    take,
    tau_r_from_exponents,
)


# The bases of the 4.2.0 audit (None to 3 * 5 * 7 * 11 * 13) and a few more: a prime, a large
# prime, and an integer past 64 bits.
RECORD_BASES = (None, 1, 2, 3, 5, 6, 7, 10, 30, 97, 210, 2310, 15015, 30030, 510510, 2**64 + 1)


def _heap_records(r: int, limit: int | None, coprime_to: int | None) -> Iterator[composite.MultiplicativeRecord]:
    """The records of tau_r from the heap of iter_multiplicative_records, in Python."""
    return composite.iter_multiplicative_records(
        partial(tau_r_from_exponents, r=r), limit=limit, max_exp=r, coprime_to=coprime_to
    )


class TestPrimeGenerators(unittest.TestCase):
    def test_segmented_primes_exact_counts(self) -> None:
        # pi(100) = 25, pi(100,000) = 9592 (segmented across multiple blocks).
        self.assertEqual(len(list(iter_primes(limit=100))), 25)
        primes_100k = list(iter_primes(limit=100_000, segment_size=512))
        self.assertEqual(len(primes_100k), 9_592)
        self.assertEqual(primes_100k[:10], [2, 3, 5, 7, 11, 13, 17, 19, 23, 29])
        self.assertEqual(primes_100k[-1], 99_991)

    def test_python_sieve_grows_its_segments_from_a_short_first_window(self) -> None:
        # #430: the Python sieve starts with _FIRST_SEGMENT_SIZE odd numbers (segment_size,
        # if smaller), and each segment doubles up to segment_size. The primes are those of
        # one plain sieve whatever the sizes, bounded or not, across the extensions of the
        # sieving primes, which segments reach from 513**2 on with the default sizes (then
        # 1025**2 and 2049**2), and from 129**2 on with a segment_size of 64.
        reference = primes._small_primes(2048**2 + 10_000)
        self.assertEqual(list(islice(primes._python_primes(None, 1 << 16), len(reference))), reference)
        self.assertEqual(list(islice(primes._python_primes(None, 64), 7_000)), reference[:7_000])
        for segment_size, limits in ((64, (129, 4_097, 129**2, 70_001)), (1 << 16, (131_073, 513**2 - 1, 513**2, 513**2 + 1, 2049**2 - 1, 2049**2, 2049**2 + 1))):
            for limit in limits:
                with self.subTest(segment_size=segment_size, limit=limit):
                    expected = reference[: bisect_right(reference, limit)]
                    self.assertEqual(list(primes._python_primes(limit, segment_size)), expected)
        # A short stream sieves only its first window, bounded or not.
        sizes: list[int] = []
        sieve = primes._small_primes
        with mock.patch.object(primes, "_small_primes", side_effect=lambda n: sizes.append(n) or sieve(n)):
            self.assertEqual(list(islice(primes._python_primes(None, 1 << 16), 100)), reference[:100])
            self.assertEqual(list(islice(primes._python_primes(10**12, 1 << 16), 100)), reference[:100])
            self.assertEqual(list(islice(primes._python_primes(None, 100), 10)), reference[:10])
        self.assertEqual(sizes, [2 * primes._FIRST_SEGMENT_SIZE, 2 * primes._FIRST_SEGMENT_SIZE, 200])

    def test_semiprimes_and_k_almost_primes(self) -> None:
        self.assertEqual(
            take(iter_semiprimes(), 12),
            [4, 6, 9, 10, 14, 15, 21, 22, 25, 26, 33, 34],
        )
        self.assertEqual(
            take(iter_k_almost_primes(3), 10),
            [8, 12, 18, 20, 27, 28, 30, 42, 44, 45],
        )
        self.assertEqual(take(iter_primorials(), 6), [2, 6, 30, 210, 2310, 30030])
        self.assertEqual(
            take(iter_primorials(coprime_to=10), 5),
            [3, 21, 231, 3003, 51051],
        )


class TestCompositeRecordGenerators(unittest.TestCase):
    def test_hcns_and_z10_hcns_exact(self) -> None:
        hcns_200k = list(iter_hcns(limit=200_000))
        self.assertEqual(len(hcns_200k), 31)
        self.assertEqual(hcns_200k[:12], [1, 2, 4, 6, 12, 24, 36, 48, 60, 120, 180, 240])
        self.assertEqual(hcns_200k[-1], 166_320)

        z10_200k = list(iter_coprime_hcns(10, limit=200_000))
        self.assertEqual(
            z10_200k,
            [
                1, 3, 9, 21, 63, 189, 441, 567, 693,
                2079, 4851, 6237, 9009, 27027, 63063, 81081, 153153,
            ],
        )

    def test_antisemiprimes_tau2_and_cubefree_theorem(self) -> None:
        recs = list(iter_tau_r_records(2, limit=200_000))
        self.assertEqual(
            [r.value for r in recs],
            [
                4, 12, 30, 60, 180, 210, 420, 1260,
                2310, 4620, 13860, 30030, 60060, 180180,
            ],
        )
        # Verify Cubefree Theorem (v_p <= 2) on 35 records (reaching > 10^14) in ms.
        recs_35 = take(iter_tau_r_records(2), 35)
        self.assertEqual(len(recs_35), 35)
        for rec in recs_35:
            self.assertTrue(all(e <= 2 for e in rec.exponents))
            self.assertEqual(list(rec.exponents), sorted(rec.exponents, reverse=True))

        # Z[1/10] antisemiprimes <= 200,000.
        z10_recs = list(iter_tau_r_records(2, limit=200_000, coprime_to=10))
        self.assertEqual(
            [r.value for r in z10_recs],
            [9, 63, 231, 693, 3003, 9009, 51051, 153153],
        )

    def test_direct_tau1_tau2_records_match_the_heap(self) -> None:
        # #428: r = 1, 2 enumerate the primorial products directly. The checks of the 4.2.0
        # audit, on more bases: the heap of iter_multiplicative_records with the same score is
        # the reference, on unbounded prefixes of 80 records and on limits empty, small, just
        # before, on and just after each of the first 25 records, and up to 10**75.
        compared = 0
        for r in (1, 2):
            for coprime_to in RECORD_BASES:
                prefix = list(islice(_heap_records(r, None, coprime_to), 80))
                with self.subTest(r=r, coprime_to=coprime_to, limit=None):
                    self.assertEqual(list(islice(iter_tau_r_records(r, coprime_to=coprime_to), 80)), prefix)
                limits = {-1, 0, 1, 2, 3, 4, 5, 6, 10, 12, 30, 210, 10_000, 10**6, 10**35, 10**40, 10**75}
                for rec in prefix[:25]:
                    limits |= {rec.value - 1, rec.value, rec.value + 1}
                for limit in sorted(limits):
                    if limit < prefix[-1].value:  # the records up to a limit are a prefix
                        expected = [rec for rec in prefix if rec.value <= limit]
                    else:
                        expected = list(_heap_records(r, limit, coprime_to))
                    with self.subTest(r=r, coprime_to=coprime_to, limit=limit):
                        self.assertEqual(list(iter_tau_r_records(r, limit=limit, coprime_to=coprime_to)), expected)
                    compared += 1
        self.assertGreaterEqual(compared, 2 * len(RECORD_BASES) * 80)

    def test_direct_tau1_tau2_records_match_a_count_of_divisors(self) -> None:
        # An oracle independent of the generators: tau_r(n) counted over the multiples of each
        # divisor with Omega = r, for every n up to 20,000, and its strict records.
        limit = 20_000
        spf = list(range(limit + 1))
        for p in range(2, 142):
            if spf[p] == p:
                for m in range(p * p, limit + 1, p):
                    if spf[m] == m:
                        spf[m] = p
        omega = [0, 0] + [0] * (limit - 1)
        for n in range(2, limit + 1):
            omega[n] = omega[n // spf[n]] + 1
        for r in (1, 2):
            tau = [0] * (limit + 1)
            for d in range(2, limit + 1):
                if omega[d] == r:
                    for m in range(d, limit + 1, d):
                        tau[m] += 1
            for coprime_to in RECORD_BASES:
                expected, best = [], 0
                for n in range(2, limit + 1):
                    if (coprime_to is None or gcd(n, coprime_to) == 1) and tau[n] > best:
                        best = tau[n]
                        expected.append((n, best))
                with self.subTest(r=r, coprime_to=coprime_to):
                    found = [(x.value, x.score) for x in iter_tau_r_records(r, limit=limit, coprime_to=coprime_to)]
                    self.assertEqual(found, expected)

    def test_direct_records_past_the_prime_tables(self) -> None:
        # The direct enumeration takes its primes from the table of the 18 primes below 64,
        # then from that of the 309 primes below 2,048, then from the sieve: bases that exclude
        # all or most of a table, and more primorials than a table holds, cross into the next.
        small, large = (composite._record_primes(bound) for bound in composite._RECORD_PRIME_TABLES)
        self.assertEqual((len(small), len(large)), (18, 309))
        self.assertEqual(large[: len(small)], small)
        cases = [(1, None, 320), (2, None, 120)]
        for table, cut in ((small, 50), (large, 1_000)):
            every, most = prod(table), prod(p for p in table if p < cut)
            cases += [(1, every, 5), (2, every, 12), (2, most, 40)]
        for r, coprime_to, count in cases:
            with self.subTest(r=r, coprime_to=coprime_to is not None, count=count):
                reference = list(islice(_heap_records(r, None, coprime_to), count))
                self.assertEqual(list(islice(iter_tau_r_records(r, coprime_to=coprime_to), count)), reference)

    def test_direct_records_keep_the_other_arguments_on_their_paths(self) -> None:
        # Arguments outside the direct enumeration take the general path, with its results
        # and its errors: a bool or float r or limit, a float coprime_to, or one below 1.
        direct = mock.Mock(side_effect=AssertionError("direct enumeration"))
        with mock.patch.object(composite, "_direct_tau_records", direct):
            self.assertEqual([x.value for x in iter_tau_r_records(True, limit=100)], [2, 6, 30])
            self.assertEqual([x.value for x in iter_tau_r_records(2.0, limit=100)], [4, 12, 30, 60])  # type: ignore[arg-type]
            self.assertEqual([x.value for x in iter_tau_r_records(2, limit=100.5)], [4, 12, 30, 60])  # type: ignore[arg-type]
            with self.assertRaisesRegex(ValueError, "coprime_to must be >= 1"):
                next(iter_tau_r_records(2, coprime_to=0))
            with self.assertRaises(TypeError):
                next(iter_tau_r_records(2, coprime_to=10.0))  # type: ignore[arg-type]
            self.assertEqual(list(iter_tau_r_records(3, limit=10**6)), list(_heap_records(3, 10**6, None)))
        direct.assert_not_called()
        with self.assertRaisesRegex(ValueError, "r must be >= 1"):
            next(iter_tau_r_records(0))
        # Nothing runs before the first record is asked for, not even the table of primes.
        with mock.patch.object(composite, "_record_primes", mock.Mock(side_effect=AssertionError("eager"))):
            pending = iter_tau_r_records(2)
        self.assertEqual(next(pending).value, 4)

    def test_tau3_records_4free(self) -> None:
        # tau_3(n) = #{d | n : Omega(d) = 3}: every record must satisfy v_p <= 3.
        self.assertEqual(tau_r_from_exponents((3,), 3), 1)
        self.assertEqual(tau_r_from_exponents((2, 1), 3), 1)
        self.assertEqual(tau_r_from_exponents((1, 1, 1), 3), 1)
        recs = take(iter_tau_r_records(3), 15)
        self.assertEqual(recs[0].value, 8)  # 2^3 has 1 3-almost-prime divisor
        for rec in recs:
            self.assertTrue(all(e <= 3 for e in rec.exponents))


class TestGenericPatternGenerators(unittest.TestCase):
    def test_polynomial_finite_differences(self) -> None:
        # P(n) = 5 - 2n + n^3 for n = 1..15.
        got = take(iter_polynomial((5, -2, 0, 1), start=1), 15)
        expected = [5 - 2 * n + n**3 for n in range(1, 16)]
        self.assertEqual(got, expected)
        self.assertEqual(take(iter_polynomial((0, 0, 1), start=1), 6), [1, 4, 9, 16, 25, 36])

    def test_recurrences_and_generic_combinators(self) -> None:
        self.assertEqual(take(iter_kbonacci(2), 8), [1, 1, 2, 3, 5, 8, 13, 21])
        self.assertEqual(take(iter_kbonacci(3, init=(1, 1, 2)), 7), [1, 1, 2, 4, 7, 13, 24])
        # Pell numbers: a_n = 2 a_{n-1} + a_{n-2}
        self.assertEqual(
            take(iter_linear_recurrence((2, 1), (0, 1)), 8),
            [0, 1, 2, 5, 12, 29, 70, 169],
        )
        self.assertEqual(take(iter_factorials(), 6), [1, 2, 6, 24, 120, 720])
        self.assertEqual(take(iter_powers(2), 6), [2, 4, 8, 16, 32, 64])
        # Custom pattern: Collatz-like or 2x + 1 (Mersenne numbers).
        mersenne = take(iter_pattern(lambda x: 2 * x + 1, 1), 6)
        self.assertEqual(mersenne, [1, 3, 7, 15, 31, 63])
        even_sq = take(iter_filtered(iter_mapped(iter_powers(2), lambda x: x + 1), lambda x: x % 5 == 0), 3)
        self.assertEqual(even_sq, [5, 65, 1025])


if __name__ == "__main__":
    unittest.main()
