"""``NLPComplex`` and ``atan2``: complex numbers with certified digits (ADR-0018).

No check trusts the formulas under test:

- the arithmetic holds the exact results, which ``GaussianRational`` gives for rational parts;
- the functions take the branches of ``cmath`` on a grid of 10,000 points that holds their cuts;
- at 1,000 digits, each one agrees with its inverse or with the identities that define it;
- the enclosure of ``atan2`` on a box is the optimal one, from the angles of its corners by ``tests/elementary_oracle.py``.
  ``CEEXP_FUZZ_EXAMPLES`` sets how many boxes and numbers.
"""

from __future__ import annotations

import cmath
import copy
import math
import os
import pickle
import random
import sys
import unittest
from collections.abc import Callable
from fractions import Fraction
from pathlib import Path
from typing import Any

from ceexp.compute import (
    GaussianRational,
    NLPComplex,
    NLPReal,
    PrecisionLimitError,
    atan,
    atan2,
    cos,
    e,
    exp,
    ln,
    log,
    pi,
    precision,
    sin,
    sqrt,
    tan,
)
from ceexp.compute import _elementary as elementary
from ceexp.compute.interval_ops import BinInterval
from ceexp.compute.transcendentals import atan2_interval

TESTS = Path(__file__).resolve().parent
if str(TESTS) not in sys.path:
    sys.path.insert(0, str(TESTS))
import elementary_oracle as oracle  # noqa: E402

EXAMPLES = int(os.environ.get("CEEXP_FUZZ_EXAMPLES", "40"))
UNIT = NLPComplex(0, 1)
Z = NLPComplex(sqrt(2), -sqrt(5))  # two parts that are not rational


def angle_tree(y: int, x: int) -> Any:
    """The angle of ``(x, y)``, for ``y > 0`` and ``x`` not 0, as an expression of the oracle."""
    small, large = sorted((abs(x), y))
    tree: Any = ("atan", ("q", Fraction(small, large)))
    if y > abs(x):
        tree = ("sub", ("div", ("pi",), ("q", Fraction(2))), tree)
    return ("sub", ("pi",), tree) if x < 0 else tree


def angle_ends(y: int, x: int, p: int) -> tuple[int, int]:
    """The floor and the ceiling of ``2**p`` times the angle of ``(x, y)``."""
    if y < 0:
        lo, hi = angle_ends(-y, x, p)
        return -hi, -lo
    if y and x:
        return oracle.optimal_tree(angle_tree(y, x), p)
    if not y and x > 0:
        return 0, 0
    return oracle.optimal_tree(("mul", ("pi",), ("q", Fraction(1, 2) if y else Fraction(1))), p)


class TestAtan2(unittest.TestCase):
    def test_enclosures_of_boxes_are_optimal(self) -> None:
        rng = random.Random(560)
        undefined = 0
        for _ in range(20 * EXAMPLES):
            bits = rng.choice((3, 8, 30, 100, 300))
            p = rng.choice((0, 1, 5, 40, 64, 200, 400))

            def side() -> tuple[int, int]:
                n = rng.getrandbits(rng.choice((bits, rng.randrange(1, bits + 1))))
                at = rng.choice((n, -n, 1 << rng.randrange(bits), -(1 << rng.randrange(bits)), 0))
                return at, at + rng.choice((0, 0, 1, rng.getrandbits(3), rng.getrandbits(rng.randrange(1, bits + 1))))

            (x0, x1), (y0, y1) = side(), side()
            # The two sides may come at different scales.
            up = rng.choice((0, 0, 7))
            x, y = BinInterval(x0, x1, bits), BinInterval(y0 << up, y1 << up, bits + up)
            with self.subTest(x=x, y=y, p=p):
                if (x0 <= 0 <= x1 and y0 <= 0 <= y1) or (x0 < 0 and y0 < 0 <= y1):
                    undefined += 1
                    self.assertRaises(ValueError, atan2_interval, y, x, p)
                    continue
                corners = [angle_ends(v, u, p) for v in (y0, y1) for u in (x0, x1)]
                self.assertEqual(
                    atan2_interval(y, x, p), BinInterval(min(c[0] for c in corners), max(c[1] for c in corners), p)
                )
        self.assertGreater(undefined, EXAMPLES)

    def test_small_angles_next_to_a_multiple_of_the_unit(self) -> None:
        # t = n / d is the multiple N / 2**p and t**3 / 3 more, so its angle is off N / 2**p by about t**5: the first terms of the series do
        # not tell on which side.
        for p in (5, 40, 64, 200):
            x = BinInterval(1 << p, 1 << p, 300)
            for k in range(1, 7):  # k - k**3 / 3 4**p units
                self.assertEqual(atan2_interval(BinInterval(k, k, 300), x, p), BinInterval(k - 1, k, p), (k, p))
        rng = random.Random(562)
        for _ in range(4 * EXAMPLES):
            p = rng.randrange(60, 200)
            n = rng.getrandbits(rng.randrange(8, 2 * p // 3)) + 1
            d = 1 << 5 * p
            y = (n << 4 * p) + ((n**3 << 2 * p) // 3) + rng.choice((0, 1, -1, 2 * n**5 // 15, rng.choice((1, -1)) << rng.randrange(3 * p)))
            x = BinInterval(d, d, 5 * p)
            with self.subTest(n=n, p=p):
                self.assertEqual(atan2_interval(BinInterval(y, y, 5 * p), x, p), BinInterval(*angle_ends(y, d, p), p))

    def test_bounds_of_the_kernel(self) -> None:
        # At few bits the roundings are largest beside the values.
        rng = random.Random(561)
        for _ in range(40 * EXAMPLES):
            w, size = rng.choice((8, 10, 16, 40)), rng.choice((3, 12, 60))
            n, d = rng.getrandbits(size) + 1, rng.choice((1, -1)) * (rng.getrandbits(size) + 1)
            room = max(n, abs(d)) >> rng.randrange(5, 12)
            dn, dd = (rng.randrange(-room, room + 1) for _ in range(2))
            if n + dn <= 0 or (d > 0) != (d + dd > 0) or d + dd == 0:
                dn = dd = 0
            v, u, scale, v2, u2 = elementary._angle_point(n, d, dn, dd, w)
            for value, error, y, x in ((v, u, n, d), (v2, u2, n + dn, d + dd)):
                lo, hi = oracle.tree_enclosure(angle_tree(y, x), scale + 64)
                with self.subTest(y=y, x=x, w=w):
                    self.assertLess(max(abs(lo - (int(value) << 64)), abs(hi - (int(value) << 64))), int(error) << 64)

    def test_values_of_math(self) -> None:
        for i in range(-12, 13):
            for j in range(-12, 13):
                with self.subTest(y=i, x=j):
                    got = atan2(Fraction(i, 3), Fraction(j, 7))
                    self.assertAlmostEqual(float(got.digits(15)), math.atan2(i / 3, j / 7), places=14)

    def test_known_zeros(self) -> None:
        self.assertEqual(atan2(0, 0).exact_rational, 0)
        self.assertEqual(atan2(0, 5).exact_rational, 0)
        self.assertIs(atan2(0, Fraction(-1, 2)), pi)
        self.assertEqual(atan2(0, sqrt(2)).digits(5), "0.00000")
        self.assertTrue(atan2(0, -sqrt(2)).agrees_to(pi, 100))
        self.assertTrue(atan2(sqrt(2), 0).agrees_to(pi / 2, 100))
        self.assertTrue(atan2(-1, 0).agrees_to(-pi / 2, 100))

    def test_tiny_and_huge_coordinates(self) -> None:
        for k in (50, 1000):
            small, large = sqrt(2) / 10**k, sqrt(2) * 10**k
            self.assertTrue(atan2(small, small).agrees_to(pi / 4, 200))
            self.assertTrue(atan2(-large, -large).agrees_to(-3 * pi / 4, 200))
            self.assertTrue((atan2(small, 1) * 10**k).agrees_to(sqrt(2), k))

    def test_undecided_side_of_the_axis(self) -> None:
        zero = sqrt(2) * sqrt(2) - 2
        for y, x in ((zero, -1), (zero, zero), (0, zero), (zero, -sqrt(3))):
            with self.assertRaises(PrecisionLimitError):
                atan2(y, x).digits(10)
        self.assertEqual(atan2(zero, 1).digits(10, rounding="nearest"), "0.0000000000")


class TestArithmetic(unittest.TestCase):
    def exact(self, rng: random.Random) -> GaussianRational:
        def part() -> Fraction:
            size = rng.choice((2, 9, 200))
            return rng.choice((1, -1)) * Fraction(rng.getrandbits(size), rng.getrandbits(size) + 1)

        return GaussianRational(rng.choice((part(), 0)), rng.choice((part(), 0)))

    def hidden(self, z: GaussianRational) -> NLPComplex:
        """``z`` as the sum of two numbers that are not rational, so that nothing knows its parts."""
        return NLPComplex(z.re - sqrt(3), z.im + sqrt(7)) + NLPComplex(sqrt(3), -sqrt(7))

    def assertHolds(self, got: NLPComplex, want: GaussianRational, bits: int) -> None:
        box = got.interval(bits)
        for side, value in ((box.re, want.re), (box.im, want.im)):
            self.assertLessEqual(side.lo, value * 2**bits)
            self.assertGreaterEqual(side.hi, value * 2**bits)
            self.assertLessEqual(side.hi - side.lo, 4 + abs(value) / 2**120)

    def test_exact_numbers(self) -> None:
        rng = random.Random(562)
        operators: list[Callable[[Any, Any], Any]] = [
            lambda x, y: x + y, lambda x, y: x - y, lambda x, y: x * y, lambda x, y: x / y,
        ]
        for _ in range(3 * EXAMPLES):
            z, w, n = self.exact(rng), self.exact(rng), rng.randrange(-6, 12)
            x, y = NLPComplex(z.re, z.im), NLPComplex(w.re, w.im)
            for operator in operators:
                with self.subTest(z=z, w=w, operator=operators.index(operator)):
                    if not w and operator is operators[3]:
                        self.assertRaises(ZeroDivisionError, operator, x, y)
                        continue
                    want = operator(z, w)
                    self.assertEqual(operator(x, y).exact_rational, want)
                    for left, right in ((z, y), (x, w)):  # either operand as a GaussianRational
                        self.assertEqual(operator(left, right).exact_rational, want)
                    self.assertHolds(operator(self.hidden(z), self.hidden(w)), want, rng.choice((0, 64, 300)))
            with self.subTest(z=z, n=n):
                if z or n >= 0:
                    self.assertEqual((x**n).exact_rational, z**n)
                    self.assertHolds(self.hidden(z) ** n, z**n, 100)
                self.assertEqual(x.norm().exact_rational, z.norm())
                self.assertEqual(x.conjugate().exact_rational, z.conjugate())
                self.assertEqual((-x).exact_rational, -z)

    def test_real_operands(self) -> None:
        root = sqrt(2)
        for value in (3, Fraction(-2, 7), "0.25", root):
            real = value if isinstance(value, NLPReal) else NLPReal(value)
            for got, want in (
                (Z + value, NLPComplex(Z.re + real, Z.im)),
                (value + Z, NLPComplex(Z.re + real, Z.im)),
                (Z - value, NLPComplex(Z.re - real, Z.im)),
                (value - Z, NLPComplex(real - Z.re, -Z.im)),
                (Z * value, NLPComplex(Z.re * real, Z.im * real)),
                (value * Z, NLPComplex(Z.re * real, Z.im * real)),
                (Z / value, NLPComplex(Z.re / real, Z.im / real)),
                (value / Z, NLPComplex(real * Z.re / 7, -(real * Z.im) / 7)),
            ):
                with self.subTest(value=value):
                    self.assertIsInstance(got, NLPComplex)
                    self.assertTrue(got.agrees_to(want, 100))
        self.assertTrue((root**UNIT).agrees_to(exp(UNIT * ln(root)), 100))
        self.assertTrue((2**Z).agrees_to(exp(Z * ln(2)), 100))

    def test_powers(self) -> None:
        for n in (1, 2, 3, 7, 20):
            product = NLPComplex(1)
            for _ in range(n):
                product = product * Z
            self.assertTrue((Z**n).agrees_to(product, 100))
            self.assertTrue((Z**-n).agrees_to(1 / product, 100))
            self.assertTrue((Z ** Fraction(n)).agrees_to(product, 100))
            self.assertTrue(((UNIT * sqrt(3)) ** n).agrees_to(UNIT**n * sqrt(3) ** n, 100))
        self.assertEqual((Z**0).exact_rational, 1)
        self.assertEqual((UNIT**2).exact_rational, -1)
        self.assertTrue((UNIT**UNIT).agrees_to(exp(-pi / 2), 500))
        self.assertTrue((NLPComplex(-8) ** Fraction(1, 3)).agrees_to(NLPComplex(1, sqrt(3)), 200))
        self.assertTrue((Z ** Fraction(1, 2)).agrees_to(sqrt(Z), 200))
        self.assertTrue((Z ** NLPComplex(3)).agrees_to(Z * Z * Z, 200))

    def test_zero_to_a_power(self) -> None:
        zero = NLPComplex(0)
        for power in (1, 5, Fraction(1, 2), sqrt(2)):
            self.assertEqual((zero**power).exact_rational, 0)
        self.assertEqual((zero**0).exact_rational, 1)
        for power in (-1, Fraction(-1, 2), -sqrt(2), UNIT, NLPComplex(1, 1)):
            with self.assertRaises(ZeroDivisionError):
                zero**power

    def test_modulus_and_argument(self) -> None:
        self.assertEqual(abs(NLPComplex(3, -4)).exact_rational, 5)
        self.assertEqual(abs(NLPComplex(0, -4)).exact_rational, 4)
        self.assertEqual(abs(NLPComplex(-3)).exact_rational, 3)
        self.assertTrue(abs(Z).agrees_to(sqrt(7), 300))
        self.assertTrue(NLPComplex(-1, 1).arg().agrees_to(3 * pi / 4, 300))
        self.assertEqual(NLPComplex(0).arg().exact_rational, 0)
        self.assertIs(NLPComplex(-2).arg(), pi)
        self.assertTrue((exp(UNIT * Z.arg()) * abs(Z)).agrees_to(Z, 300))

    def test_refused_operands(self) -> None:
        for other in (True, 1.5, 1j, None, [1]):
            with self.subTest(other=other):
                self.assertRaises(TypeError, lambda: Z + other)  # type: ignore[operator]
                self.assertRaises(TypeError, lambda: other * Z)  # type: ignore[operator]
                self.assertRaises(TypeError, NLPComplex, other)
        self.assertRaises(TypeError, lambda: Z**True)
        self.assertRaises(TypeError, NLPReal, Z)
        self.assertRaises(TypeError, lambda: sqrt(2) < Z)  # type: ignore[operator]
        self.assertRaises(ZeroDivisionError, lambda: Z / 0)
        self.assertRaises(ZeroDivisionError, lambda: 1 / NLPComplex(0))
        self.assertRaises(ZeroDivisionError, lambda: NLPComplex(0) ** -2)


class TestFunctions(unittest.TestCase):
    def test_branches_of_cmath(self) -> None:
        # 100 x 100 points with both axes, and so the cuts of every function and their ends.
        pairs: list[tuple[Any, Callable[[complex], complex]]] = [
            (ln, cmath.log), (sqrt, cmath.sqrt), (atan, cmath.atan),
        ]
        if EXAMPLES > 40:
            pairs += [(exp, cmath.exp), (sin, cmath.sin), (cos, cmath.cos), (tan, cmath.tan)]
        for i in range(-50, 50):
            for j in range(-50, 50):
                z = NLPComplex(Fraction(i, 10), Fraction(j, 10))
                for ours, theirs in pairs:
                    try:
                        want = theirs(complex(i / 10, j / 10))
                    except ValueError:
                        with self.assertRaises(ValueError, msg=(ours, i, j)):
                            ours(z)
                        continue
                    re, im = (float(text) for text in ours(z).digits(15, rounding="nearest"))
                    if abs(complex(re, im) - want) > 1e-13 * max(1.0, abs(want)):
                        self.fail(f"{ours.__name__}({z!r}) = {re} + {im} i, and cmath gives {want}")

    def test_powers_of_complex(self) -> None:
        for i in range(-8, 9):
            for j in range(-8, 9):
                z = complex(i / 3, j / 3)
                for w in (Fraction(1, 2), Fraction(-3, 4), GaussianRational(1, 2)):
                    if not z and w != Fraction(1, 2):
                        continue
                    re, im = (float(text) for text in (NLPComplex(Fraction(i, 3), Fraction(j, 3)) ** w).digits(15, rounding="nearest"))
                    want = z ** complex(w)
                    self.assertLess(abs(complex(re, im) - want), 1e-12 * max(1.0, abs(want)), (i, j, w))

    def test_identities_at_a_thousand_digits(self) -> None:
        one = exp(UNIT * pi) + 1
        self.assertTrue(one.interval(4000).contains_zero())
        self.assertTrue(one.agrees_to(0, 1000))
        for z in (Z, NLPComplex(Fraction(-3, 7), 2), NLPComplex(-e, Fraction(1, 10**40)), NLPComplex(Fraction(1, 3), -pi / 5)):
            with self.subTest(z=repr(z)):
                self.assertTrue(ln(exp(z)).agrees_to(z, 1000))
                self.assertTrue(exp(ln(z)).agrees_to(z, 1000))
                root = sqrt(z)
                self.assertTrue((root * root).agrees_to(z, 1000))
                self.assertGreaterEqual(root.re, 0)
                s, c = sin(z), cos(z)
                self.assertTrue((s * s + c * c).agrees_to(1, 1000))
                self.assertTrue((c + UNIT * s).agrees_to(exp(UNIT * z), 1000))
                self.assertTrue(tan(z).agrees_to(s / c, 1000))
                self.assertTrue(tan(atan(z)).agrees_to(z, 1000))
                self.assertTrue(log(z, 10).agrees_to(ln(z) / ln(10), 1000))
        self.assertTrue(log(10, Z).agrees_to(ln(10) / ln(Z), 300))

    def test_known_digits(self) -> None:
        self.assertEqual((exp(NLPComplex(0, pi) / 5)).re.digits(20), "0.80901699437494742410")
        self.assertEqual((UNIT**UNIT).re.digits(20), "0.20787957635076190854")
        self.assertEqual(ln(NLPComplex(-1)).digits(20), ("0.00000000000000000000", "3.14159265358979323846"))
        self.assertEqual(sqrt(NLPComplex(1, 1)).digits(20, rounding="nearest"), ("1.09868411346780996604", "0.45508986056222734130"))
        square = Z * Z.conjugate()  # its imaginary part is 0, and nothing knows it
        self.assertEqual(square.digits(20, rounding="nearest"), ("7.00000000000000000000", "0.00000000000000000000"))
        self.assertEqual(square.im.digits(20), "0.00000000000000000000")
        with precision(digits=5):
            self.assertEqual(str(NLPComplex(Fraction(1, 2), -sqrt(3))), "0.50000-1.73205i")
            self.assertEqual(str(Z), "1.41421-2.23606i")
            self.assertEqual(str(UNIT), "0.00000+1.00000i")

    def test_exact_square_roots(self) -> None:
        for z in (GaussianRational(3, 4), GaussianRational(-3, -4), GaussianRational(-4), GaussianRational(0, 2),
                  GaussianRational(Fraction(-7, 36), Fraction(2, 3)), GaussianRational(0), GaussianRational(9)):
            root = sqrt(NLPComplex(z.re, z.im)).exact_rational
            self.assertIsNotNone(root, z)
            assert root is not None
            self.assertEqual(root * root, z)
            self.assertTrue(root.re > 0 or (root.re == 0 and root.im >= 0), z)
        self.assertTrue(sqrt(NLPComplex(-2)).agrees_to(UNIT * sqrt(2), 300))
        self.assertEqual(sqrt(NLPComplex(-sqrt(5))).digits(5), ("0.00000", "1.49534"))

    def test_norms_of_rationals(self) -> None:
        """Exact where a function needs it: on the unit circle, when the modulus is rational, and next to 0."""
        for p, q, r in ((3, 4, 5), (-20, 21, 29), (-119, -120, 169), (10**300 - 9, 6 * 10**150, 10**300 + 9)):
            z = NLPComplex(Fraction(p, r), Fraction(q, r))
            self.assertEqual(abs(NLPComplex(p, q)).exact_rational, r)
            for mode in ("truncate", "nearest", "floor", "ceil"):
                self.assertEqual(ln(z).re.digits(30, rounding=mode), "0." + "0" * 30)
            self.assertEqual(abs(atan(z).re).digits(40), (pi / 4).digits(40))
        rng = random.Random(560)
        for _ in range(EXAMPLES):
            a, b = (Fraction(rng.randrange(-(10**9), 10**9), 10 ** rng.randrange(8, 12)) for _ in range(2))
            z, x, y = NLPComplex(a, b), NLPReal(a), NLPReal(b)
            norm = a * a + b * b
            self.assertTrue(abs(z).agrees_to(sqrt(norm), 60))
            self.assertTrue(ln(z).re.agrees_to(ln(norm) / 2, 60))
            self.assertTrue(atan(z).im.agrees_to(ln((x**2 + (y + 1) ** 2) / (x**2 + (y - 1) ** 2)) / 4, 60))
        for k in (40, 5_000, 20_000):
            tiny = Fraction(1, 10**k)
            self.assertTrue(ln(NLPComplex(tiny, tiny)).re.agrees_to(ln(2) / 2 - k * ln(10), 50))
            self.assertTrue(abs(NLPComplex(tiny, 2 * tiny)).agrees_to(0, k - 1))
            self.assertTrue(atan(NLPComplex(tiny, 1 + tiny)).im.agrees_to(ln(2) / 4 + k * ln(10) / 2, min(50, k - 2)))
            self.assertTrue(atan(NLPComplex(tiny, 1)).re.agrees_to(pi / 4, min(50, k - 2)))

    def test_real_numbers_take_the_real_functions(self) -> None:
        x = sqrt(2)
        for fn in (exp, ln, sqrt, sin, cos, tan, atan):
            self.assertIsInstance(fn(x), NLPReal)
            got = fn(NLPComplex(x))
            self.assertTrue(got.re.agrees_to(fn(x), 200), fn)
            self.assertEqual(got.im.digits(50), "0." + "0" * 50, fn)

    def test_points_where_a_function_is_not_defined(self) -> None:
        for fn, z in ((ln, NLPComplex(0)), (atan, UNIT), (atan, -UNIT)):
            self.assertRaises(ValueError, fn, z)

    def test_undecided_side_of_a_cut(self) -> None:
        zero = sqrt(2) * sqrt(2) - 2
        for got in (ln(NLPComplex(-1, zero)).im, sqrt(NLPComplex(-1, zero)).im, NLPComplex(-1, zero).arg()):
            self.assertRaises(PrecisionLimitError, got.digits, 10)
        # On the right of 0 there is no cut, and at 0 the square root does not jump.
        for a, want in ((4, "2.0000000000"), (zero, "0.0000000000")):
            self.assertEqual(sqrt(NLPComplex(a, zero)).digits(10, rounding="nearest"), (want, "0.0000000000"))
        # So close to 0 that the sign of its imaginary part is not known, a root has either sign.
        self.assertLess(sqrt(NLPComplex(zero, Fraction(-1, 10**3000))).im.interval(10).lo, 0)
        # Close to the cut it takes more bits, and no error.
        tiny = NLPReal(Fraction(1, 10**2000))
        for side in (1, -1):
            self.assertTrue(sqrt(NLPComplex(-sqrt(3) ** 2, side * tiny)).agrees_to(side * UNIT * sqrt(3), 300))
            self.assertTrue(ln(NLPComplex(-1, side * tiny)).agrees_to(side * UNIT * pi, 300))


class TestEqualityAndCopies(unittest.TestCase):
    def test_equality(self) -> None:
        self.assertTrue(Z == Z)
        self.assertTrue(NLPComplex(2, 3) == GaussianRational(2, 3))
        self.assertTrue(NLPComplex(2) == 2 and 2 == NLPComplex(2) and NLPReal(2) == NLPComplex(2))
        self.assertFalse(NLPComplex(2, 3) == 2)
        self.assertFalse(sqrt(2) == UNIT)
        self.assertEqual([Z == other for other in (None, 1.5, 2j, True, "1.5")], [False] * 5)
        same = NLPComplex(sqrt(2) * sqrt(2), 1)
        self.assertFalse(same == NLPComplex(2, 5))  # the other part tells
        with self.assertRaises(PrecisionLimitError):
            same == NLPComplex(2, 1)  # noqa: B015
        self.assertTrue(Z.is_exact_equal(NLPComplex(Z.re, Z.im)))
        self.assertFalse(same.is_exact_equal(NLPComplex(2, 1)) or Z.is_exact_equal(NLPComplex(Z.re, 1)))
        self.assertTrue(same.agrees_to(NLPComplex(2, 1), 400))
        self.assertFalse(same.agrees_to(NLPComplex(2, Fraction(11, 10)), 3))
        self.assertRaises(TypeError, hash, Z)

    def test_parts_and_enclosures(self) -> None:
        box = Z.interval(70)
        self.assertEqual((box.re, box.im), (Z.re.interval(70), Z.im.interval(70)))
        self.assertIsNone(Z.exact_rational)
        self.assertEqual(repr(NLPComplex(1, pi)), "NLPComplex(NLPReal(Fraction(1, 1)), NLPReal(pi))")
        self.assertEqual(repr(+NLPComplex(1)), "NLPComplex(NLPReal(Fraction(1, 1)), NLPReal(Fraction(0, 1)))")

    def test_copies(self) -> None:
        for z in (copy.copy(Z), copy.deepcopy(Z)):
            self.assertEqual(z.digits(50), Z.digits(50))
        number = GaussianRational(Fraction(1, 2), 3)
        self.assertEqual(pickle.loads(pickle.dumps(number)), number)


if __name__ == "__main__":
    unittest.main()
