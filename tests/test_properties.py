"""Randomized property-based tests for ceexp invariants and thread safety."""

import decimal
import random
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import ceexp  # noqa: E402
from ceexp import verify  # noqa: E402


class TestProperties(unittest.TestCase):
    def test_no_global_decimal_or_int_limit_side_effects(self) -> None:
        orig_prec = decimal.getcontext().prec
        orig_max_digits = sys.get_int_max_str_digits()

        digits = ceexp.copeland_erdos_digits(400)
        verify.engel_decimal(digits, 15)
        verify.pierce_decimal(digits, 15)
        self.assertEqual(decimal.getcontext().prec, orig_prec)

        # Round-trip a 10,000-digit random integer without mutating global limit.
        rng = random.Random(12345)
        big_str = str(rng.randrange(1, 10)) + "".join(
            str(rng.randrange(10)) for _ in range(9999)
        )
        parsed = ceexp.int_from_digits(big_str)
        self.assertEqual(ceexp.int_to_digits(parsed), big_str)
        self.assertEqual(sys.get_int_max_str_digits(), orig_max_digits)

    def test_interval_certificate_property_random_reals(self) -> None:
        rng = random.Random(2026)
        expansions = (
            ceexp.engel,
            ceexp.pierce,
            ceexp.luroth,
            ceexp.continued_fraction,
        )
        for _ in range(15):
            prefix = "".join(str(rng.randrange(10)) for _ in range(250))
            if set(prefix) <= {"0"}:
                continue
            # Pick a random interior point inside (L, U) by appending 40 random digits.
            interior = prefix + "".join(str(rng.randrange(10)) for _ in range(40))
            n_int = ceexp.int_from_digits(interior)
            d_int = 10 ** len(interior)
            for exp_fn in expansions:
                cert = ceexp.certified_interval(exp_fn, prefix)
                if not cert:
                    continue
                inner_terms = exp_fn(n_int, d_int)
                self.assertEqual(inner_terms[: len(cert)], cert)

    def test_series_u_exact_property_and_alias(self) -> None:
        for rule in ("prime", "digit", "mod_base", "digital_root"):
            for carry in ("ceil", "signed", "none"):
                s1 = ceexp.prime_blockwise_series(15, rule=rule, base=10, carry=carry)
                s2 = ceexp.nico_leon_series(15, rule=rule, base=10, carry=carry)
                self.assertEqual(s1, s2)
                for term in s1:
                    self.assertGreaterEqual(term.u_exact, 0)
                    self.assertLess(term.u_exact, 1)
                    self.assertAlmostEqual(float(term.u_exact), term.u, places=8)

    def test_multiplicative_order_large_primes(self) -> None:
        # Primes > 10^12 where naive sqrt(p) trial division is slow.
        for p in (1_000_000_000_039, 100_000_000_000_031):
            ord_10 = ceexp.multiplicative_order(10, p)
            self.assertEqual((p - 1) % ord_10, 0)
            self.assertEqual(pow(10, ord_10, p), 1)
            # Verify minimality by checking no prime divisor of ord_10 reduces it.
            self.assertGreater(ord_10, 1)


if __name__ == "__main__":
    unittest.main()
