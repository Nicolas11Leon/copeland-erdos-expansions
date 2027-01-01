"""``ceexp.compute.complex_ops``: rectangles of the complex plane, against exact numbers of Q(i).

A rectangle must hold the exact result at random points of its operands, and no side may be a unit longer than it needs: some point
comes that near to each one. The exact results are ``GaussianRational`` numbers, which share no code with the rectangles, and the
roots are compared through their squares."""

from __future__ import annotations

import cmath
import os
import random
import unittest
from fractions import Fraction
from unittest import mock

from ceexp.compute import complex_ops as ops
from ceexp.compute.complex_ops import ComplexInterval, GaussianRational
from ceexp.compute.interval_ops import BinInterval

EXAMPLES = int(os.environ.get("CEEXP_FUZZ_EXAMPLES", "40"))
Sides = tuple[tuple[Fraction, Fraction], tuple[Fraction, Fraction]]


def side(rng: random.Random, bits: int) -> BinInterval:
    """A side with ends of any size: a point, a narrow one, or one that may hold 0."""
    n = rng.getrandbits(rng.randrange(1, bits + 8)) * rng.choice((1, -1))
    width = rng.choice((0, 0, 1, rng.getrandbits(3), rng.getrandbits(rng.randrange(1, bits + 8))))
    return BinInterval(n, n + width, bits)


def rectangle(rng: random.Random) -> ComplexInterval:
    bits = rng.randrange(rng.choice((6, 40, 150)))
    return ComplexInterval(side(rng, bits), side(rng, bits))


def flat(rng: random.Random) -> tuple[ComplexInterval, ComplexInterval]:
    """Two rectangles of long numbers where a part of the quotient has almost no slope along a side of the divisor: its slopes are those of
    ``a conj(w)**2``, a real or an imaginary number when ``a`` is ``w**2`` or ``i w**2``."""
    size = rng.choice((60, 100))
    u, v = ((1 << size | rng.getrandbits(size)) * rng.choice((1, -1)) for _ in range(2))
    a = GaussianRational(u, v) ** 2 * GaussianRational(*rng.choice(((1, 0), (0, 1), (-1, 0), (0, -1))))

    def around(n: int, size: int) -> BinInterval:
        n, width = n + rng.randrange(-2, 3), rng.choice((0, 1, 1 << size - 20))
        return BinInterval(n - width * rng.randrange(2), n + width * rng.randrange(1, 3), 0)

    return ComplexInterval(around(int(a.re), 2 * size), around(int(a.im), 2 * size)), ComplexInterval(around(u, size), around(v, size))


def sides(z: ComplexInterval) -> Sides:
    unit = 1 << z.bits
    return (Fraction(z.re.lo, unit), Fraction(z.re.hi, unit)), (Fraction(z.im.lo, unit), Fraction(z.im.hi, unit))


def inside(rng: random.Random, z: ComplexInterval) -> GaussianRational:
    """A point of ``z``, often on its border."""
    return GaussianRational(*(lo + (hi - lo) * rng.choice((0, 1, Fraction(rng.randrange(65), 64))) for lo, hi in sides(z)))


def corners(z: ComplexInterval) -> list[GaussianRational]:
    (a, b), (c, d) = sides(z)
    return [GaussianRational(x, y) for x in {a, b} for y in {c, d}]


def nearest(ends: tuple[Fraction, Fraction]) -> Fraction:
    """The number of an interval that is nearest to 0."""
    return max(ends[0], min(ends[1], Fraction(0)))


def peaks(a: GaussianRational, w: ComplexInterval) -> list[GaussianRational]:
    """Points of the four sides of ``w``, and of its axes, where a part of ``a / w`` is at most ``2**-400`` of its size from a maximum or a
    minimum along them: on the line ``Re w = near`` the derivative changes its sign at the roots of a polynomial of degree two."""
    (c0, c1), (d0, d1) = sides(w)
    out = []
    for near in {c0, c1, nearest((c0, c1))}:
        for p, q in ((a.re, a.im), (a.im, -a.re)):  # the real and the imaginary part are those of p c + q d
            # The derivative of (p near + q v) / (near^2 + v^2) has the sign of q (near^2 - v^2) - 2 p near v.
            out += [GaussianRational(near, v) for v in roots(-q, -2 * p * near, q * near * near) if d0 <= v <= d1]
    for near in {d0, d1, nearest((d0, d1))}:
        for p, q in ((a.re, a.im), (a.im, -a.re)):
            out += [GaussianRational(u, near) for u in roots(-p, -2 * q * near, p * near * near) if c0 <= u <= c1]
    return out


def roots(a: Fraction, b: Fraction, c: Fraction) -> list[Fraction]:
    """The real roots of ``a x^2 + b x + c``, to some 400 bits."""
    if not a:
        return [-c / b] if b else []
    square = b * b - 4 * a * c
    if square < 0:
        return []
    shift = 2 * max(0, 400 + (square.denominator.bit_length() - square.numerator.bit_length()) // 2)
    root = Fraction(ops.isqrt((square.numerator << shift) // square.denominator), 1 << shift // 2)
    return [(-b + sign * root) / (2 * a) for sign in (1, -1)]


class TestExactNumbers(unittest.TestCase):
    def test_arithmetic(self) -> None:
        rng = random.Random(1)
        for _ in range(10 * EXAMPLES):
            a, b, c, d = (Fraction(rng.randrange(-20, 21), rng.randrange(1, 9)) for _ in range(4))
            z, w = GaussianRational(a, b), GaussianRational(c, d)
            self.assertEqual((z + w).re, a + c)
            self.assertEqual((z - w).im, b - d)
            self.assertEqual(((z * w).re, (z * w).im), (a * c - b * d, a * d + b * c))
            self.assertEqual(z * z.conjugate(), z.norm())
            self.assertEqual((z + a, z - a, z * a), (z + GaussianRational(a), z - GaussianRational(a), z * GaussianRational(a)))
            self.assertEqual((a + z, a - z, a * z), (z + a, -(z - a), z * a))
            if w:
                self.assertEqual(z / w * w, z)
                self.assertEqual((a / w) * w, a)
                n = rng.randrange(1, 9)
                power = GaussianRational(1)
                for _ in range(n):
                    power *= w
                self.assertEqual(w**n, power)
                self.assertEqual(w**-n * power, 1)
        self.assertEqual(GaussianRational(3, 4) ** 0, 1)

    def test_as_other_numbers(self) -> None:
        z = GaussianRational(1, -2)
        self.assertEqual((complex(z), z.re, z.im, z.is_integer()), (1 - 2j, 1, -2, True))
        self.assertEqual({GaussianRational(Fraction(1, 2)): 1}[Fraction(1, 2)], 1)
        self.assertEqual(len({z, GaussianRational(1, -2), z.conjugate()}), 2)
        self.assertNotEqual(z, 1)
        self.assertNotEqual(z, "1-2i")
        self.assertFalse(GaussianRational())
        self.assertFalse(GaussianRational(0, Fraction(1, 2)).is_integer())
        half = Fraction(1, 2)
        for number, text in (((1, 2), "1+2i"), ((0, 1), "i"), ((0, -1), "-i"), ((-5, 1), "-5+i"), ((2, 0), "2"), ((0, 0), "0"), ((half, -half), "1/2-(1/2)i")):
            self.assertEqual(str(GaussianRational(*number)), text)
        self.assertEqual(eval(repr(z / 3), {"GaussianRational": GaussianRational, "Fraction": Fraction}), z / 3)
        self.assertEqual(eval(repr(z), {"GaussianRational": GaussianRational}), z)

    def test_errors(self) -> None:
        z = GaussianRational(1, 1)
        for bad in (1.5, 1j, "1"):
            with self.assertRaises(TypeError):
                GaussianRational(bad)  # type: ignore[arg-type]
            for operation in (lambda: z + bad, lambda: bad - z, lambda: z * bad, lambda: bad / z, lambda: z**bad):
                with self.assertRaises(TypeError):
                    operation()
        for operation in (lambda: z / 0, lambda: 1 / GaussianRational(), lambda: GaussianRational() ** -1):
            with self.assertRaises(ZeroDivisionError):
                operation()


class TestRectangles(unittest.TestCase):
    def check(self, got: ComplexInterval, bits: int, exact: list[GaussianRational], near: list[GaussianRational], what: object) -> None:
        """``got`` holds every number of ``exact``, and some of ``near`` is less than a unit away from each side."""
        self.assertEqual(got.bits, bits, what)
        for part, ends in (("re", got.re), ("im", got.im)):
            values = [getattr(z, part) * (1 << bits) for z in exact]
            self.assertLessEqual(ends.lo, min(values), what)
            self.assertGreaterEqual(ends.hi, max(values), what)
            values = [getattr(z, part) * (1 << bits) for z in near]
            self.assertLess(min(values), ends.lo + 1, what)
            self.assertGreater(max(values), ends.hi - 1, what)

    def test_sums_products_and_squares(self) -> None:
        rng = random.Random(2)
        for _ in range(10 * EXAMPLES):
            x, y, bits = rectangle(rng), rectangle(rng), rng.randrange(rng.choice((6, 60, 300)))
            a, b = [inside(rng, x) for _ in range(4)], [inside(rng, y) for _ in range(4)]
            for got, f in ((ops.civ_add, lambda z, w: z + w), (ops.civ_sub, lambda z, w: z - w), (ops.civ_mul, lambda z, w: z * w)):
                near = [f(z, w) for z in corners(x) for w in corners(y)]
                self.check(got(x, y, bits), bits, [*near, *map(f, a, b)], near, (got.__name__, x, y, bits))
            # The square of each side is least at the point nearest to 0.
            re, im = sides(x)
            near = [GaussianRational(u, v) ** 2 for u in (*re, nearest(re)) for v in (*im, nearest(im))]
            self.check(ops.civ_sqr(x, bits), bits, [*near, *(z * z for z in a)], near, ("sqr", x, bits))
            norms = [GaussianRational(u, v).norm() * (1 << bits) for u in (*re, nearest(re)) for v in (*im, nearest(im))]
            norm = ops.civ_norm(x, bits)
            self.assertEqual((norm.lo, norm.hi, norm.bits), (min(norms).__floor__(), max(norms).__ceil__(), bits), (x, bits))

    def test_exact_operations(self) -> None:
        rng = random.Random(3)
        for _ in range(4 * EXAMPLES):
            x, bits = rectangle(rng), rng.randrange(200)
            (a, b), (c, d) = sides(x)
            self.assertEqual(sides(ops.civ_neg(x)), ((-b, -a), (-d, -c)))
            self.assertEqual(sides(ops.civ_conj(x)), ((a, b), (-d, -c)))
            self.assertEqual(x.contains_zero(), a <= 0 <= b and c <= 0 <= d)
            points = corners(x)
            self.check(ops.civ_rescale(x, bits), bits, points, points, (x, bits))
            z = GaussianRational(a / 3, d / 7)
            self.check(ops.civ_from_rational(z.re, z.im, bits), bits, [z], [z], (z, bits))
            self.check(ops.civ_from_rational(5, -2, bits), bits, [GaussianRational(5, -2)], [GaussianRational(5, -2)], bits)
        with self.assertRaises(ValueError):
            ComplexInterval(BinInterval(0, 1, 3), BinInterval(0, 1, 4))

    def test_quotients(self) -> None:
        rng = random.Random(4)
        ways = {True: 0, False: 0}
        peaked = 0
        for i in range(20 * EXAMPLES):
            x, y, bits = rectangle(rng), rectangle(rng), rng.randrange(rng.choice((6, 60, 200)))
            if i % 5 < 2:
                (x, y), bits = flat(rng), 500
            if y.contains_zero():
                with self.assertRaisesRegex(ZeroDivisionError, "contains zero"):
                    ops.civ_div(x, y, bits)
                continue
            near = [z / w for z in corners(x) for w in corners(y)]
            sizes = [(max(values), -min(values)) for values in ([z.re for z in near], [z.im for z in near])]
            re, im = sides(y)
            extra = [GaussianRational(u, v) for u in (*re, nearest(re)) for v in (*im, nearest(im))]
            extra = [z / w for z in corners(x) for w in (*extra, *peaks(z, y)) if w]
            peaked += any(z.re > sizes[0][0] or -z.re > sizes[0][1] or z.im > sizes[1][0] or -z.im > sizes[1][1] for z in extra)
            got = ops.civ_div(x, y, bits)
            points = [inside(rng, x) / inside(rng, y) for _ in range(4)]
            self.check(got, bits, [*near, *extra, *points], near + extra, (x, y, bits))
            ways[ops._slopes(x, y) is not None] += 1
            with mock.patch.object(ops, "_slopes", return_value=None):
                self.assertEqual(ops.civ_div(x, y, bits), got)
        self.assertGreater(min(*ways.values(), 10 * peaked), 2 * EXAMPLES)

    def test_roots_and_moduli(self) -> None:
        rng = random.Random(5)

        def at_most(part: int, z: GaussianRational, h: Fraction) -> bool:
            """Whether ``sqrt((|z| + part Re z) / 2) <= h``, exactly."""
            least = 2 * h * h - part * z.re
            return h >= 0 and least >= 0 and z.norm() <= least * least

        above = 0
        for _ in range(12 * EXAMPLES):
            x, bits = rectangle(rng), rng.randrange(rng.choice((6, 60, 200)))
            unit = Fraction(1, 1 << bits)
            modulus = ops.civ_abs(x, bits)
            re, im = sides(x)
            norms = [GaussianRational(u, v).norm() for u in (*re, nearest(re)) for v in (*im, nearest(im))]
            self.assertTrue((modulus.lo * unit) ** 2 <= min(norms) < ((modulus.lo + 1) * unit) ** 2, (x, bits))
            self.assertTrue(((modulus.hi - 1) * unit) ** 2 < max(norms) <= (modulus.hi * unit) ** 2 or max(norms) == modulus.hi == 0, (x, bits))
            if re[0] < 0 and im[0] < 0 <= im[1]:
                with self.assertRaises(ValueError):
                    ops.civ_sqrt(x, bits)
                continue
            above += re[0] < 0 == im[0]
            got = ops.civ_sqrt(x, bits)
            self.assertEqual(got.bits, bits)
            points = [GaussianRational(u, v) for u in re for v in (*im, nearest(im))]
            for z in (*points, *(inside(rng, x) for _ in range(4))):
                self.assertTrue(at_most(1, z, got.re.hi * unit), (x, bits, z))
                self.assertTrue(got.re.lo == 0 or not at_most(1, z, got.re.lo * unit - unit / 1024), (x, bits, z))
                low, high = (got.im.lo, got.im.hi) if z.im >= 0 else (-got.im.hi, -got.im.lo)
                self.assertTrue(at_most(-1, z, high * unit), (x, bits, z))
                self.assertTrue(low <= 0 or not at_most(-1, z, low * unit - unit / 1024), (x, bits, z))
            # No end is a unit too far: some point is past the next one.
            self.assertTrue(any(at_most(1, z, (got.re.lo + 1) * unit) for z in points), (x, bits))
            self.assertTrue(got.re.hi == 0 or any(not at_most(1, z, (got.re.hi - 1) * unit) for z in points), (x, bits))
            upper, lower = [z for z in points if z.im >= 0], [z for z in points if z.im < 0]
            if upper:
                self.assertTrue(got.im.hi == 0 or any(not at_most(-1, z, (got.im.hi - 1) * unit) for z in upper), (x, bits))
            if lower:
                self.assertTrue(any(not at_most(-1, z, (-got.im.lo - 1) * unit) for z in lower), (x, bits))
            if not lower:
                self.assertTrue(any(at_most(-1, z, (got.im.lo + 1) * unit) for z in upper), (x, bits))
            if not upper:
                self.assertTrue(any(at_most(-1, z, (1 - got.im.hi) * unit) for z in lower), (x, bits))
        self.assertGreater(above, EXAMPLES // 4)

    def test_the_root_is_that_of_cmath(self) -> None:
        for a in (-3.0, -0.75, 0.0, 0.5, 2.0):
            for b in (-2.5, -0.25, 0.0, 1.0):
                got = ops.civ_sqrt(ops.civ_from_rational(Fraction(a), Fraction(b), 40), 40)
                want = cmath.sqrt(complex(a, b))
                self.assertLess(abs(got.re.lo / 2**40 - want.real), 1e-10, (a, b))
                self.assertLess(abs(got.im.hi / 2**40 - want.imag), 1e-10, (a, b))

    def test_powers(self) -> None:
        rng = random.Random(6)
        for _ in range(4 * EXAMPLES):
            x, bits = rectangle(rng), rng.randrange(120)
            n = rng.choice((rng.randrange(-9, 10), rng.randrange(-40, 41), (1 << rng.randrange(8)) - 1))
            if n < 0 and x.contains_zero():
                with self.assertRaises(ZeroDivisionError):
                    ops.civ_pow_int(x, n, bits)
                continue
            got = ops.civ_pow_int(x, n, bits)
            for z in (*corners(x), inside(rng, x), inside(rng, x)):
                power = z**n
                for part, ends in ((power.re, got.re), (power.im, got.im)):
                    self.assertTrue(ends.lo <= part * (1 << bits) <= ends.hi, (x, n, bits, z))
            z = corners(x)[0]
            if z or n >= 0:
                point = ops.civ_pow_int(ops.civ_from_rational(z.re, z.im, x.bits), n, bits)
                self.assertLessEqual(max(point.re.width_ulps, point.im.width_ulps), 2, (z, n, bits))
                self.assertEqual((point.bits, got.bits), (bits, bits))


if __name__ == "__main__":
    unittest.main()
