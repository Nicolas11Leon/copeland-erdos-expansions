"""Expansions of the Copeland-Erdos constant and the block-wise series variants."""
import importlib.util
import unittest

from ceexp import (blockwise_series, blocks, certified, certified_interval, copeland_erdos_digits, engel,
                   first_primes, greedy_egyptian, pierce)
import ceexp._backend as _backend
import ceexp.expansions as _exp
from ceexp.expansions import _digits_to_mpz_or_int
from ceexp.verify import engel_decimal, matching_digits, pierce_decimal, reconstruct

DIGITS = copeland_erdos_digits(6000)
# A Python built without libmpdec has no C module for ``decimal``, and the one in Python stops at 4,300
# digits: GitHub's Linux builds of 3.15 are such. The second engine, which uses it, gets fewer there.
SECOND_ENGINE = DIGITS if importlib.util.find_spec("_decimal") else DIGITS[:4000]


class TestExpansions(unittest.TestCase):
    def test_engel_two_engines_and_reconstruction(self):
        terms = certified_interval(engel, DIGITS)
        self.assertGreater(len(terms), 100)
        self.assertEqual(terms[:6], [5, 6, 15, 15, 20, 360])
        again = certified_interval(engel, SECOND_ENGINE)
        self.assertEqual(engel_decimal(SECOND_ENGINE, len(again)), again)
        self.assertEqual(again, terms[: len(again)])
        self.assertGreater(matching_digits(reconstruct(terms, False, 6000), DIGITS), 2900)

    def test_pierce_two_engines_and_reconstruction(self):
        terms = certified_interval(pierce, DIGITS)
        self.assertGreater(len(terms), 100)
        self.assertEqual(terms[:6], [4, 17, 35, 133, 611, 725])
        again = certified_interval(pierce, SECOND_ENGINE)
        self.assertEqual(pierce_decimal(SECOND_ENGINE, len(again)), again)
        self.assertEqual(again, terms[: len(again)])
        self.assertGreater(matching_digits(reconstruct(terms, True, 6000), DIGITS), 2900)

    def test_interval_certificate_agrees_with_precision_doubling(self):
        for f in (engel, pierce, greedy_egyptian):
            a = certified_interval(f, DIGITS)
            with self.assertWarns(DeprecationWarning):
                b = certified(f, DIGITS)
            k = min(len(a), len(b))
            self.assertGreater(k, 10)
            self.assertEqual(a[:k], b[:k], f.__name__)

    def test_interval_certificate_contains_the_true_value(self):
        # terms certified from 3000 digits must be a prefix of those certified from 6000 digits
        for f in (engel, pierce, greedy_egyptian):
            short, long = certified_interval(f, DIGITS[:3000]), certified_interval(f, DIGITS)
            self.assertEqual(long[: len(short)], short, f.__name__)

    def test_greedy_first_terms(self):
        terms = certified_interval(greedy_egyptian, DIGITS)
        self.assertEqual(terms[:5], [5, 29, 815, 725041, 857823500393])

    def test_force_stdlib_disables_and_restores_backend(self):
        prev_gmpy2 = _backend.gmpy2
        prev_has_gmpy2 = _backend.HAS_GMPY2
        prev_exp_gmpy2 = _exp.gmpy2
        with _backend.force_stdlib():
            self.assertIsNone(_backend.gmpy2)
            self.assertFalse(_backend.HAS_GMPY2)
            self.assertIsNone(_exp.gmpy2)
            val = _digits_to_mpz_or_int("12345")
            self.assertIs(type(val), int)
            self.assertEqual(val, 12345)
        self.assertIs(_backend.gmpy2, prev_gmpy2)
        self.assertEqual(_backend.HAS_GMPY2, prev_has_gmpy2)
        self.assertIs(_exp.gmpy2, prev_exp_gmpy2)
        if prev_gmpy2 is not None:
            self.assertIs(type(_digits_to_mpz_or_int("12345")), type(prev_gmpy2.mpz(12345)))

        with self.assertRaises(RuntimeError):
            with _backend.force_stdlib():
                self.assertIsNone(_backend.gmpy2)
                raise RuntimeError("boom")
        self.assertIs(_backend.gmpy2, prev_gmpy2)
        self.assertEqual(_backend.HAS_GMPY2, prev_has_gmpy2)
        self.assertIs(_exp.gmpy2, prev_exp_gmpy2)


class TestBlockwiseSeries(unittest.TestCase):
    PS = first_primes(60)

    def first(self, rule, carry, k=6):
        return [t.denominator for t in blockwise_series(blocks(self.PS, rule), 10, carry)][:k]

    def test_prime_blocks_with_debt_carry(self):
        self.assertEqual(self.first("prime", "ceil", 12),
                         [5, 34, 179, 1426, 87867, 7691935, 588231356, 52631578144, 4347826085491,
                          344827586203792, 32258064516124322, 2702702702702696249])

    def test_digit_by_digit_variant(self):
        self.assertEqual(self.first("digit", "ceil"), [5, 34, 179, 1426, 96332, 999924])

    def test_last_digit_variant(self):
        self.assertEqual(self.first("mod_base", "ceil"), [5, 34, 179, 1426, 96332, 333325])

    def test_digital_root_variant(self):
        self.assertEqual(self.first("digital_root", "ceil"), [5, 34, 179, 1426, 49066, 249992])

    def test_no_carry_variant(self):
        self.assertEqual(self.first("prime", "none"), [5, 33, 200, 1429, 90909, 7692308])

    def test_rounding_factor_in_range(self):
        for t in blockwise_series(blocks(self.PS, "prime"), 10, "ceil")[3:]:
            self.assertTrue(0 <= t.u < 1.01)


if __name__ == "__main__":
    unittest.main()
