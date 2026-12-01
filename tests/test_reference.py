"""The implementations must reproduce sequences already accepted in the OEIS."""
import decimal
import json
import unittest
from math import isqrt
from pathlib import Path

from ceexp import certified_interval, concatenation_digits, cumulative_digit_counts, engel, first_primes, greedy_egyptian, luroth, pierce
from ceexp.expansions import common_prefix

FIX = Path(__file__).parent / "fixtures"
REF = json.loads((FIX / "oeis_reference.json").read_text())


def continued_fraction(n: int, d: int, terms: int) -> list[int]:
    out = []
    for _ in range(terms):
        q, r = divmod(n, d)
        out.append(q)
        if r == 0:
            break
        n, d = d, r
    return out


class TestAgainstOEIS(unittest.TestCase):
    def test_engel_pi_A006784(self):
        digits = (FIX / "pi_2000.txt").read_text().strip()
        n, d = int(digits), 10 ** (len(digits) - 1)
        data = REF["A006784"]["data"]
        self.assertEqual(engel(n, d)[: len(data)], data)

    def test_interval_certificate_for_pi_A006784(self):
        digits = (FIX / "pi_2000.txt").read_text().strip()
        n, d = int(digits), 10 ** (len(digits) - 1)
        certified = common_prefix(engel(n, d), engel(n + 1, d))
        data = REF["A006784"]["data"]
        self.assertGreaterEqual(len(certified), len(data))
        self.assertEqual(certified[: len(data)], data)

    def test_engel_sqrt2_A028254(self):
        K = 1500
        data = REF["A028254"]["data"]
        self.assertEqual(engel(isqrt(2 * 10 ** (2 * K)), 10**K)[: len(data)], data)

    def test_pierce_sqrt2_minus_1_A006275(self):
        K = 1500
        data = REF["A006275"]["data"]
        self.assertEqual(pierce(isqrt(2 * 10 ** (2 * K)) - 10**K, 10**K)[: len(data)], data)

    def test_greedy_catalan_A118323(self):
        digits = (FIX / "catalan_2000.txt").read_text().strip()
        data = REF["A118323"]["data"]
        self.assertEqual(greedy_egyptian(int(digits), 10 ** len(digits))[: len(data)], data)

    def test_digit_counts_A068670(self):
        data = REF["A068670"]["data"]          # offset 0: a(0) = 0
        self.assertEqual([0] + cumulative_digit_counts(first_primes(len(data) - 1)), data)

    def test_constant_digits_A033308(self):
        data = REF["A033308"]["data"]
        self.assertEqual(concatenation_digits(len(data)), data)

    def test_continued_fraction_A030168(self):
        data = REF["A030168"]["data"]
        digits = "".join(map(str, concatenation_digits(3000)))
        cf = continued_fraction(int(digits), 10 ** len(digits), len(data))
        self.assertEqual(cf, data)

    def test_luroth_e_A262597(self):
        # First 80 terms of OEIS A262597 (Luroth expansion of e - 2).
        a262597 = [
            2, 3, 2, 5, 2, 2, 10, 11, 2, 2, 2, 2, 2, 2, 2, 3, 3, 2, 8, 2,
            2, 2, 4, 2, 10, 28, 3, 15, 2, 31, 2, 4, 2, 3, 2, 2, 2, 2, 2, 19,
            3, 4, 2, 22, 3, 2, 2, 4, 2, 2, 2, 5, 3, 2, 2, 2, 2, 2, 6, 3,
            5, 87, 2, 2, 2, 4, 2, 4, 10, 23, 10, 2, 3, 2, 6, 16, 10, 4, 2, 3,
        ]
        with decimal.localcontext() as ctx:
            ctx.prec = 300
            e_frac = str(decimal.Decimal(1).exp() - 2)[2:252]
        got = certified_interval(luroth, e_frac)
        self.assertEqual(got[: len(a262597)], a262597)


if __name__ == "__main__":
    unittest.main()
