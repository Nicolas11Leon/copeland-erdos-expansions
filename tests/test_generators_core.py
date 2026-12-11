"""Unit tests for ceexp.generators (primes, composite records, and generic patterns)."""

from __future__ import annotations

import unittest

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


class TestPrimeGenerators(unittest.TestCase):
    def test_segmented_primes_exact_counts(self) -> None:
        # pi(100) = 25, pi(100,000) = 9592 (segmented across multiple blocks).
        self.assertEqual(len(list(iter_primes(limit=100))), 25)
        primes_100k = list(iter_primes(limit=100_000, segment_size=512))
        self.assertEqual(len(primes_100k), 9_592)
        self.assertEqual(primes_100k[:10], [2, 3, 5, 7, 11, 13, 17, 19, 23, 29])
        self.assertEqual(primes_100k[-1], 99_991)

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
