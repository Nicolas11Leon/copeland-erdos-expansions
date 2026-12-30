"""``tests/elementary_oracle.py``, the oracle of the elementary functions, against exact rational sums, the
published digits of pi and identities. Nothing here uses ``ceexp``, whose functions the oracle judges."""

from __future__ import annotations

import math
import random
import sys
import unittest
from fractions import Fraction
from pathlib import Path

TESTS = Path(__file__).resolve().parent
if str(TESTS) not in sys.path:
    sys.path.insert(0, str(TESTS))
import elementary_oracle as oracle  # noqa: E402


def _series(name: str, x: Fraction, p: int) -> tuple[Fraction, Fraction]:
    """``(s, r)`` with ``|f(x) - s| <= r < 2**-p`` by exact partial sums, for ``|x| <= 1/2``: the terms of every series fall
    at least by half, so the ones left out add up to at most the last one summed."""
    total, power, k = Fraction(0), Fraction(1), 0
    while True:
        if name == "exp":
            term = power / math.factorial(k)
        elif name == "sin":
            term = power / math.factorial(k) * (0, 1, 0, -1)[k % 4]
        elif name == "cos":
            term = power / math.factorial(k) * (1, 0, -1, 0)[k % 4]
        elif name == "atan":
            term = power / max(k, 1) * (0, 1, 0, -1)[k % 4]
        else:  # ln(1 + x)
            term = power / k * (-1) ** (k + 1) if k else Fraction(0)
        total += term
        if abs(power) < Fraction(1, 1 << (p + 1)):
            return total, 2 * abs(power)
        power *= x
        k += 1


class TestElementaryOracle(unittest.TestCase):
    def test_rational_sums(self) -> None:
        rng = random.Random(1)
        for name in ("exp", "sin", "cos", "atan", "ln"):
            for p in (0, 1, 20, 64, 150):
                for _ in range(6):
                    x = Fraction(rng.randrange(-500, 501), rng.randrange(1000, 3000))
                    point = 1 + x if name == "ln" else x
                    if oracle.exact(name, (point,)) is not None:
                        continue
                    s, r = _series(name, x, p + 60)
                    lo, hi = oracle.value(name, (point,), p)
                    with self.subTest(name=name, x=x, p=p):
                        self.assertLess(Fraction(lo, 1 << p), s - r)
                        self.assertLess(s + r, Fraction(hi, 1 << p))
                        self.assertEqual(hi - lo, 1)

    def test_published_digits_of_pi(self) -> None:
        digits = (TESTS / "fixtures" / "pi_2000.txt").read_text(encoding="utf-8").strip()
        self.assertEqual(oracle.decimal(("pi",), len(digits) - 1, "nearest").replace(".", ""), digits)

    def test_identities(self) -> None:
        rng = random.Random(2)
        p = 256
        for _ in range(40):
            x = Fraction(rng.randrange(1, 1 << 40), 1 << rng.randrange(30, 60))
            if rng.random() < 0.5:
                x += Fraction(rng.randrange(1, 900))
            q = ("q", x)
            for tree, exact in (
                (("ln", ("exp", q)), x),
                (("exp", ("ln", q)), x),
                (("add", ("pow", ("sin", q), ("q", Fraction(2))), ("pow", ("cos", q), ("q", Fraction(2)))), Fraction(1)),
                (("sub", ("add", ("atan", q), ("atan", ("q", 1 / x))), ("div", ("pi",), ("q", Fraction(2)))), Fraction(0)),
                (("sub", ("tan", ("atan", q)), q), Fraction(0)),
                (("sub", ("pow", q, ("q", Fraction(1, 2))), ("sqrt", q)), Fraction(0)),
            ):
                if tree[0] == "add" and min(oracle.tree_enclosure(tree[1][1], p)[0], oracle.tree_enclosure(tree[2][1], p)[0]) <= 0:
                    continue  # the oracle raises positive numbers to a power
                lo, hi = oracle.tree_enclosure(tree, p)
                with self.subTest(tree=tree):
                    self.assertLessEqual(Fraction(lo, 1 << p), exact)
                    self.assertLessEqual(exact, Fraction(hi, 1 << p))
                    self.assertLess(hi - lo, 1 << 60)

    def test_values_that_are_exact(self) -> None:
        for name, args, want in (
            ("exp", (Fraction(0),), 1),
            ("ln", (Fraction(1),), 0),
            ("sin", (Fraction(0),), 0),
            ("cos", (Fraction(0),), 1),
            ("tan", (Fraction(0),), 0),
            ("atan", (Fraction(0),), 0),
            ("pow", (Fraction(9, 4), Fraction(-3, 2)), Fraction(8, 27)),
        ):
            for p in (0, 5, 64):
                scaled = want * Fraction(1 << p)
                self.assertEqual(oracle.value(name, args, p), (math.floor(scaled), math.ceil(scaled)), (name, args, p))

    def test_intervals(self) -> None:
        one = 1 << 30
        self.assertEqual(oracle.optimal("sin", ((0, 10, 0),), 30), (-one, one))
        self.assertEqual(oracle.optimal("cos", ((-1, 1, 0),), 30)[1], one)
        self.assertEqual(oracle.optimal("cos", ((3, 4, 0),), 30)[0], -one)  # pi lies between 3 and 4
        self.assertEqual(oracle.optimal("sin", ((2, 3, 0),), 30), (oracle.value("sin", (Fraction(3),), 30)[0], oracle.value("sin", (Fraction(2),), 30)[1]))
        with self.assertRaises(AssertionError):
            oracle.optimal("tan", ((1, 2, 0),), 30)
        lo, hi = oracle.optimal("tan", ((2, 4, 0),), 30)  # between pi/2 and 3 pi/2 the tangent increases
        self.assertEqual((lo, hi), (oracle.value("tan", (Fraction(2),), 30)[0], oracle.value("tan", (Fraction(4),), 30)[1]))
        self.assertEqual(oracle.optimal("pow", ((1, 4, 0), (-1, 2, 0)), 8), (1 << 6, 16 << 8))

    def test_large_arguments(self) -> None:
        # sin and cos of 10**22, a classical test of argument reduction, and the size of exp(5000).
        self.assertEqual(oracle.decimal(("sin", ("q", Fraction(10**22))), 20, "truncate"), "-0.85220084976718880177")
        self.assertEqual(oracle.decimal(("cos", ("q", Fraction(10**22))), 20, "truncate"), "0.52321478539513894549")
        for p in (0, 1, 2, 60):
            for name in ("sin", "cos", "tan"):
                lo, hi = oracle.value(name, (Fraction(-(10**22)),), p)
                self.assertEqual(hi - lo, 1, (name, p))
        self.assertEqual(oracle.value("exp", (Fraction(5000),), 0)[0].bit_length(), 7214)

    def test_optimal_enclosures_hold_the_values_inside(self) -> None:
        rng = random.Random(3)
        for name in ("exp", "ln", "sin", "cos", "atan"):
            for _ in range(25):
                lo = rng.randrange(1, 5000)
                hi = lo + rng.randrange(0, 3000)
                p = rng.choice((0, 3, 12, 40))
                best = oracle.optimal(name, ((lo, hi, 9),), p)
                inside = [oracle.value(name, (Fraction(rng.randrange(lo * 8, hi * 8 + 1), 1 << 12),), p) for _ in range(12)]
                with self.subTest(name=name, lo=lo, hi=hi, p=p):
                    self.assertLessEqual(best[0], min(v[0] for v in inside))
                    self.assertGreaterEqual(best[1], max(v[1] for v in inside))


if __name__ == "__main__":
    unittest.main()
