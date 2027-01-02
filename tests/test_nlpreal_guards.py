"""The guards of the operations of ``NLPReal`` (V43-2.4).

Up to 4.2.1 an operation asked its operands for a fixed number of bits beyond its own scale, or for
one that it found at 16 bits. So the interval of a large product, of a quotient by a small number or of
a root near zero lost bits that ``digits`` had to find by evaluating the whole expression again; the
logarithm of a small number, and a negative power of one, raised; and a chain of products cost the
square of its depth. Now every operation finds, in its first evaluation, the bits that each operand
needs: at every scale the interval of a node is a few units wide or, past 2^128 and unless it is a
product, has 128 significant bits more than its scale.

The expected values are exact: rationals, integer square roots, and identities between functions. An
expression that hides a rational behind numbers that cancel is compared with that rational.
"""

from __future__ import annotations

import unittest
from collections.abc import Callable
from fractions import Fraction
from math import isqrt
from unittest import mock

from ceexp import _backend
from ceexp.compute import NLPReal, PrecisionLimitError, atan, cos, exp, ln, nth_root, pi, sin, sqrt, tan
from ceexp.compute import real as real_module
from ceexp.compute.constants import exp_interval
from ceexp.compute.interval_ops import BinInterval, iv_from_int, iv_from_rational, iv_mul, iv_rescale
from ceexp.compute.transcendentals import sin_cos_interval

WIDEST = 4  # the units of an interval whose value is below 2^128


def oracle(q: Fraction | int, log: list[int] | None = None) -> NLPReal:
    """A leaf that hides that ``q`` is rational, and records the precisions asked of it."""
    value = Fraction(q)

    def bound(bits: int) -> BinInterval:
        if log is not None:
            log.append(bits)
        return iv_from_rational(value.numerator, value.denominator, bits)

    return NLPReal(bound)


def rough(q: Fraction | int, units: int) -> NLPReal:
    """A leaf whose interval takes ``2 * units`` more than it should."""
    value = Fraction(q)

    def bound(bits: int) -> BinInterval:
        iv = iv_from_rational(value.numerator, value.denominator, bits)
        return BinInterval(iv.lo - units, iv.hi + units, bits)

    return NLPReal(bound)


def asked(x: NLPReal, bits: int) -> NLPReal:
    """``x``, after an evaluation at ``bits`` bits."""
    x.interval(bits)
    return x


def holds(iv: BinInterval, value: Fraction) -> bool:
    return Fraction(iv.lo, 1 << iv.bits) <= value <= Fraction(iv.hi, 1 << iv.bits)


def meets(iv: BinInterval, finer: BinInterval) -> bool:
    shift = finer.bits - iv.bits
    return iv.lo << shift <= finer.hi and finer.lo <= iv.hi << shift


def widest(iv: BinInterval) -> int:
    """The units that an interval may take: ``WIDEST``, and past 2^128 the last of ``iv.bits + 128`` bits."""
    size = max(0, iv.lo, -iv.hi).bit_length() - iv.bits
    return WIDEST << max(0, size - 128)


class TestEnclosures(unittest.TestCase):
    """On every installed backend: the interval holds the value, and is a few units wide."""

    def check(
        self,
        label: str,
        make: Callable[[], NLPReal],
        value: Fraction | BinInterval | None,
        scales: tuple[int, ...] = (0, 8, 64, 300),
        most: int | None = None,
    ) -> None:
        """``value`` is exact, or a finer interval of it; ``most``, the units at any size."""
        for name in _backend.available_backends():
            with _backend.force_backend(name):
                for bits in scales:
                    with self.subTest(label, backend=name, bits=bits):
                        iv = make().interval(bits)
                        self.assertEqual(iv.bits, bits)
                        self.assertLessEqual(iv.hi - iv.lo, most or widest(iv))
                        if isinstance(value, Fraction):
                            self.assertTrue(holds(iv, value))
                        elif value is not None:
                            self.assertTrue(meets(iv, value))

    def test_products_and_quotients_of_any_size(self) -> None:
        sizes = (Fraction(1, 3), Fraction(7, 3 << 200), Fraction(5 << 150, 7), Fraction(-(10**40), 9), Fraction(0))
        for a in sizes:
            for b in sizes:
                self.check(f"{float(a):.1e} * {float(b):.1e}", lambda a=a, b=b: oracle(a) * oracle(b), a * b)  # type: ignore[misc]
                self.check(f"{float(a):.1e} * leaf", lambda a=a, b=b: oracle(a) * sqrt(2) * NLPReal(b) / sqrt(2), a * b)  # type: ignore[misc]
                if b:
                    self.check(f"{float(a):.1e} / {float(b):.1e}", lambda a=a, b=b: oracle(a) / oracle(b), a / b)  # type: ignore[misc]

    def test_operands_past_2_to_the_128(self) -> None:
        # exp keeps 128 bits more than its scale: past 2^128 its interval is wider than one unit, by
        # bits that a product, a quotient, a root or a logarithm does not need.
        for n in (100, 300, 1_000):
            self.check(f"exp({n})", lambda n=n: exp(n), exp_interval(iv_from_int(n, 600), 600))  # type: ignore[misc]
            self.check(f"exp({n}) exp(-{n})", lambda n=n: exp(n) * exp(-n), Fraction(1))  # type: ignore[misc]
            self.check(f"exp({n}) / exp({n})", lambda n=n: exp(n) / exp(n), Fraction(1))  # type: ignore[misc]
            self.check(f"ln(exp({n}))", lambda n=n: ln(exp(n)), Fraction(n))  # type: ignore[misc]
            self.check(f"ln(exp(-{n}))", lambda n=n: ln(exp(-n)), Fraction(-n))  # type: ignore[misc]

    def test_products_past_2_to_the_128_keep_every_unit(self) -> None:
        # As in 4.2.1, a product is as narrow as a small one: it asks for what its factors left out.
        def finer(n: int) -> BinInterval:
            return exp_interval(iv_from_int(n, 2_000), 2_000)

        t = Fraction(1, 2**200)
        makers: dict[str, tuple[Callable[[], NLPReal], Fraction | BinInterval]] = {
            "exp(300) exp(350)": (lambda: exp(300) * exp(350), finer(650)),
            "exp(300) exp(300)": (lambda: (lambda b: b * b)(exp(300)), finer(600)),
            "exp(300) (2 / 7)": (lambda: exp(300) * oracle(Fraction(2, 7)) * oracle(Fraction(7, 2)), finer(300)),
            "(2 / 7) exp(300)": (lambda: oracle(Fraction(7, 2)) * (oracle(Fraction(2, 7)) * exp(300)), finer(300)),
            "exp(1000) exp(-850)": (lambda: exp(1_000) * exp(-850), finer(150)),
            "3 exp(300)": (lambda: 3 * exp(300), iv_mul(iv_from_int(3, 2_000), finer(300), 2_000)),
            "exp(5)^60 exp(5)": (lambda: exp(5) ** 60 * exp(5), finer(305)),
            "tan(pi / 2 - t) / t": (lambda: tan(pi / 2 - t) * tan(t) * oracle(2**300), Fraction(2**300)),
            "tan(pi / 2 - t) tan(pi / 2 - t) tan(t)^2 / t": (
                lambda: (lambda p: p * p)(tan(pi / 2 - t)) * (tan(t) ** 2 * 2**200),
                Fraction(2**200),
            ),
        }
        for label, (make, value) in makers.items():
            self.check(label, make, value, most=WIDEST)

    def test_integer_powers_of_any_size(self) -> None:
        # iv_pow_int multiplies at a few bits beyond the scale that it is given: that of its operand.
        for q, n in ((Fraction(7, 3), 40), (Fraction(7, 3), 300), (Fraction(-(10**20), 7), 9), (Fraction(3, 7), 300)):
            self.check(f"({q})^{n}", lambda q=q, n=n: oracle(q) ** n, q**n)  # type: ignore[misc]
            self.check(f"({q})^-{n}", lambda q=q, n=n: oracle(1 / q) ** -n, q**n)  # type: ignore[misc]
            self.check(f"({q})^{n} / ({q})^{n}", lambda q=q, n=n: oracle(q) ** n / oracle(q) ** n, Fraction(1))  # type: ignore[misc]
        self.check("sqrt(120)^40", lambda: sqrt(120) ** 40, Fraction(120**20))
        ln2 = ln(2)
        for name in _backend.available_backends():
            with self.subTest(backend=name), _backend.force_backend(name):
                # At 15 decimals, the most that it may refine: 4.2.1 and the first drafts of 4.3.0 lost
                # the digits of the second.
                x = (sqrt(120) ** 40).digits(10, rounding="nearest", max_digits=15)
                self.assertEqual(x, f"{120**20}.0000000000")
                y = NLPReal(Fraction(528713, 93156)) ** ln2
                z = (NLPReal(Fraction(1812914293715965919494, 3)) ** ln2) ** 40
                self.assertEqual((y * z).digits(3, max_digits=3)[-10:], "157246.722")

    def test_sums_recover_what_large_numbers_left_out(self) -> None:
        # q + exp(n) is as large as exp(n), and its interval as wide. Up to 4.2.1 so was that of the
        # difference, and a function of it gave nothing at any precision below that of exp(n).
        for n in (100, 300, 1_000, 5_000):
            for q in (Fraction(3, 7), Fraction(-5, 3), Fraction(1, 3 << 90), Fraction(0)):
                self.check(f"{q} + exp({n}) - exp({n})", lambda n=n, q=q: oracle(q) + exp(n) - exp(n), q)  # type: ignore[misc]
                self.check(f"exp({n}) - (exp({n}) - {q})", lambda n=n, q=q: exp(n) - (exp(n) - oracle(q)), q)  # type: ignore[misc]
        # What is left may be past 2^128 too: exp(200) is 2^288.5.
        left = exp_interval(iv_from_int(200, 900), 900)
        self.check("exp(200) + exp(300) - exp(300)", lambda: exp(200) + exp(300) - exp(300), left)

    def test_functions_of_what_a_sum_recovered(self) -> None:
        q = Fraction(3, 7)
        functions: dict[str, Callable[[NLPReal], NLPReal]] = {
            "x y": lambda x: x * sqrt(3),
            "x x": lambda x: x * x,
            "x / y": lambda x: x / sqrt(3),
            "y / x": lambda x: sqrt(3) / x,
            "x + y": lambda x: x + sqrt(3),
            "x^3": lambda x: x**3,
            "x^-3": lambda x: x**-3,
            "x^1000": lambda x: (2 * x) ** 1_000,
            "sqrt": sqrt,
            "x^(1/5)": lambda x: nth_root(x, 5),
            "exp": exp,
            "ln": ln,
            "sin": sin,
            "cos": cos,
            "sin cos": lambda x: sin(x) * cos(x),
            "tan": tan,
            "atan": atan,
            "x^y": lambda x: x ** sqrt(3),
            "y^x": lambda x: sqrt(3) ** x,
        }
        for label, function in functions.items():
            with _backend.force_stdlib():
                finer = function(oracle(q)).interval(500)
            for n in (100, 300):
                self.check(f"{label} of {q} and exp({n})", lambda n=n, f=function: f(oracle(q) + exp(n) - exp(n)), finer)  # type: ignore[misc]

    def test_waves_of_large_numbers(self) -> None:
        # Against the kernel on exp(n) at the bits that its size takes beyond the scale.
        for n in (60, 89, 100, 300, 5_000):
            bits = 400 + 3 * n // 2
            sine, cosine = sin_cos_interval(exp_interval(iv_from_int(n, bits), bits), 400)
            self.check(f"sin(exp({n}))", lambda n=n: sin(exp(n)), sine)  # type: ignore[misc]
            self.check(f"cos(exp({n}))", lambda n=n: cos(exp(n)), cosine)  # type: ignore[misc]
            self.check(f"sin^2 + cos^2 of exp({n})", lambda n=n: sin(exp(n)) ** 2 + cos(exp(n)) ** 2, Fraction(1))  # type: ignore[misc]
            self.check(f"tan(exp({n})) cos(exp({n}))", lambda n=n: tan(exp(n)) * cos(exp(n)), sine)  # type: ignore[misc]
            self.check(f"tan(-exp({n})) cos(exp({n}))", lambda n=n: -(tan(-exp(n)) * cos(exp(n))), sine)  # type: ignore[misc]

    def test_past_the_most_that_an_operation_recovers(self) -> None:
        # With 64 bits instead of 65,536: the intervals are wide and hold the value, and digits goes on
        # to scales at which they are not.
        q = Fraction(3, 7)
        with _backend.force_stdlib(), mock.patch.object(real_module, "_MOST_LOST", 64):
            x = oracle(q) + exp(300) - exp(300)
            iv = x.interval(20)
            self.assertTrue(holds(iv, q))
            self.assertGreater(iv.hi - iv.lo, 1 << 100)
            self.assertEqual(x.digits(30), NLPReal(q).digits(30))
            self.assertEqual(sin(exp(300)).interval(20), BinInterval(-1 << 20, 1 << 20, 20))
            wave = sin(exp(300)).digits(30)
        self.assertEqual(wave, sin(exp(300)).digits(30))

    def test_roots_next_to_zero(self) -> None:
        # The root of 2^-k is 2^-(k / 2): an enclosure that reaches zero keeps half of its bits.
        for k in (10, 60, 200, 484, 1_000):
            self.check(f"sqrt(4^-{k})", lambda k=k: sqrt(oracle(Fraction(1, 4**k))), Fraction(1, 2**k))  # type: ignore[misc]
            self.check(f"|4^-{k}|^(1/2)", lambda k=k: sqrt(abs(oracle(Fraction(-1, 4**k)))), Fraction(1, 2**k))  # type: ignore[misc]
            self.check(f"(8^-{k})^(1/3)", lambda k=k: nth_root(oracle(Fraction(1, 8**k)), 3), Fraction(1, 2**k))  # type: ignore[misc]
        # A root of a high degree keeps less than a bit of each request, and goes on.
        for degree in (50, 100, 200):
            self.check(
                f"(2^-{3 * degree})^(1/{degree})",
                lambda n=degree: nth_root(oracle(Fraction(1, 8**n)), n),  # type: ignore[misc]
                Fraction(1, 8),
                scales=(0, 8, 64),
            )
        self.check("sqrt(0)", lambda: sqrt(abs(sqrt(2) * sqrt(2) - 2)), Fraction(0))
        self.check("0^(1/3)", lambda: nth_root(abs(sqrt(2) * sqrt(2) - 2), 3), Fraction(0))
        # A fourth root, as two operations.
        self.check("sqrt(sqrt(16^-90))", lambda: sqrt(sqrt(oracle(Fraction(1, 16**90)))), Fraction(1, 2**90))

    def test_square_roots_against_integers(self) -> None:
        for m in (2, 3, 10**30 + 1, 7):
            for shift in (0, 100, 901):
                q = Fraction(m, 2**shift)
                for name in _backend.available_backends():
                    with _backend.force_backend(name):
                        for bits in (0, 64, 300):
                            iv = sqrt(oracle(q)).interval(bits)
                            # sqrt(m / 2^shift) 2^bits
                            exact = (m << (2 * bits)) >> shift
                            root = isqrt(exact)
                            self.assertTrue(iv.lo <= root + 1 and root <= iv.hi, (m, shift, name, bits))
                            self.assertLessEqual(iv.hi - iv.lo, WIDEST)

    def test_logarithms_and_powers_of_small_numbers(self) -> None:
        # 4.2.1 raised ValueError and ZeroDivisionError for these, asked at few bits.
        for k in (1, 30, 100, 5_000):
            tiny = Fraction(1, 10**k)
            for make in (lambda t=tiny: NLPReal(t), lambda t=tiny: oracle(t)):  # type: ignore[misc]
                if k == 5_000 and make().exact_rational is None:
                    continue  # past the 4,096 bits that an operand of unknown value has
                self.check(f"ln(10^-{k}) / ln(10)", lambda make=make: ln(make()) / ln(10), Fraction(-k))  # type: ignore[misc]
        for k in (30, 100, 1_300):
            self.check(f"(2^-{k})^-2", lambda k=k: oracle(Fraction(1, 2**k)) ** -2, Fraction(4**k))  # type: ignore[misc]
            self.check(f"(-2^-{k})^-3", lambda k=k: oracle(Fraction(-1, 2**k)) ** -3, Fraction(-(8**k)))  # type: ignore[misc]
        self.assertEqual(ln(Fraction(1, 10**30)).digits(5), "-69.07755")
        self.assertEqual(ln(Fraction(1, 2**100)).digits(5), "-69.31471")
        self.assertEqual((oracle(Fraction(1, 2**100)) ** -1).digits(3, rounding="nearest"), f"{2**100}.000")

    def test_tangents_next_to_a_pole(self) -> None:
        # tan(pi / 2 - t) tan(t) = 1, and tan(355 / 226) = -7497258.185..., 355 / 226 being next to pi / 2.
        # 4.2.1 raised ZeroDivisionError for the first three, asked at few bits.
        for k in (20, 64, 100, 1_000):
            t = Fraction(1, 2**k)
            self.check(f"tan(pi / 2 - 2^-{k}) tan(2^-{k})", lambda t=t: tan(pi / 2 - t) * tan(t), Fraction(1))  # type: ignore[misc]
            self.check(f"tan(2^-{k} - pi / 2) tan(2^-{k})", lambda t=t: tan(t - pi / 2) * tan(t), Fraction(-1))  # type: ignore[misc]
            self.check(f"tan(-2^-{k} - pi / 2) tan(2^-{k})", lambda t=t: tan(-t - pi / 2) * tan(t), Fraction(1))  # type: ignore[misc]
        self.check("tan(355 / 226)", lambda: tan(Fraction(355, 226)), None)
        self.assertEqual(tan(Fraction(355, 226)).digits(3), (sin(Fraction(355, 226)) / cos(Fraction(355, 226))).digits(3))

    def test_leaves_wider_than_they_should(self) -> None:
        # An operation asks for what a rough leaf costs, up to the bits of its own guard: 34 in a product
        # and 32 in a function. A sum has 4 and gives a part of the width, as in 4.2.1.
        q = Fraction(3, 7)
        for units in (4, 1 << 20):
            self.check("x y", lambda u=units: rough(q, u) * oracle(Fraction(7, 3)), Fraction(1))  # type: ignore[misc]
            self.check("y x", lambda u=units: oracle(Fraction(7, 3)) * rough(q, u), Fraction(1))  # type: ignore[misc]
            self.check("x / y", lambda u=units: rough(q, u) / oracle(q), Fraction(1))  # type: ignore[misc]
            self.check("ln(exp(-x))", lambda u=units: ln(exp(-rough(-100, u))), Fraction(100))  # type: ignore[misc]
            self.check("exp(-x) exp(-100)", lambda u=units: exp(-rough(-100, u)) * exp(-100), Fraction(1))  # type: ignore[misc]
            self.check("(-x)^3", lambda u=units: (-rough(-(10**15), u)) ** 3, Fraction(10**45))  # type: ignore[misc]
            self.check("x + 1", lambda u=units: rough(q, u) + 1, q + 1, most=units + 4)  # type: ignore[misc]

    def test_sums_functions_and_identities(self) -> None:
        for q in (Fraction(1, 3), Fraction(-22, 7), Fraction(10**6, 7), Fraction(1, 10**9)):
            self.check(f"sin^2 + cos^2 of {q}", lambda q=q: sin(q) ** 2 + cos(q) ** 2, Fraction(1))  # type: ignore[misc]
            self.check(f"tan(atan({q}))", lambda q=q: tan(atan(q)), q)  # type: ignore[misc]
            self.check(f"exp(ln(1 + q^2)) of {q}", lambda q=q: exp(ln(1 + NLPReal(q) ** 2)), 1 + q**2)  # type: ignore[misc]
            self.check(f"(q^3)^(1/3) of {q}", lambda q=q: nth_root(abs(oracle(q)) ** 3, 3), abs(q))  # type: ignore[misc]
            self.check(f"|q|^(sqrt(2) sqrt(2)) of {q}", lambda q=q: abs(oracle(q)) ** (sqrt(2) * sqrt(2)), q**2)  # type: ignore[misc]

    def test_what_was_asked_before_does_not_count(self) -> None:
        # An object that answered at other scales gives an interval as narrow as that of a new one.
        makers: list[tuple[Callable[[], NLPReal], Fraction]] = [
            (lambda: sqrt(oracle(Fraction(1, 4**90))), Fraction(1, 2**90)),
            (lambda: oracle(Fraction(1, 3**90)) * oracle(Fraction(3**90, 7)), Fraction(1, 7)),
            (lambda: ln(oracle(Fraction(1, 2**90))) / ln(2), Fraction(-90)),
            (lambda: 1 / (oracle(Fraction(1, 2**90)) * sqrt(5) / sqrt(5)), Fraction(2**90)),
            (lambda: oracle(Fraction(1, 2**300)) / oracle(Fraction(1, 2**100)), Fraction(1, 2**200)),
            (lambda: oracle(Fraction(1, 7)) + exp(300) - exp(300), Fraction(1, 7)),
            (lambda: sin(exp(300)) ** 2 + cos(exp(300)) ** 2, Fraction(1)),
            (lambda: tan(pi / 2 - Fraction(1, 2**90)) * tan(Fraction(1, 2**90)), Fraction(1)),
            # An operand that another one asked before, at more bits: it left out fewer than it will at
            # the next scale.
            (lambda: (lambda b: b * (2**600 / b))(exp(300)), Fraction(2**600)),
            (lambda: (lambda b: 2**600 / b * b)(exp(300)), Fraction(2**600)),
            (lambda: (lambda b: 1 / b + b - b - 1 / b + Fraction(1, 7))(exp(300)), Fraction(1, 7)),
            (lambda: (lambda b: sin(b) ** 2 + cos(-b) ** 2 + 0 * (1 / b))(exp(300)), Fraction(1)),
            (lambda: (lambda b: ln(b * (2**600 / b)) / ln(2))(exp(300)), Fraction(600)),
            (lambda: asked(exp(300), 1_500) + oracle(Fraction(1, 7)) - exp(300), Fraction(1, 7)),
            (lambda: exp(300) - (asked(exp(300), 1_500) - oracle(Fraction(1, 7))), Fraction(1, 7)),
            (lambda: asked(exp(300), 1_500) * (2**600 / exp(300)), Fraction(2**600)),
            (lambda: 2**600 / exp(300) * asked(exp(300), 1_500), Fraction(2**600)),
            (lambda: (lambda b: b + oracle(Fraction(1, 7)) - b)(asked(exp(300), 304)), Fraction(1, 7)),
            (lambda: (lambda b: b * (2**600 / b))(asked(exp(300), 304)), Fraction(2**600)),
        ]
        for i, (make, value) in enumerate(makers):
            for before in ((), (0,), (700,), (0, 16, 64, 31)):
                x = make()
                for bits in before:
                    x.interval(bits)
                for bits in (20, 128, 1_000):
                    with self.subTest(i=i, before=before, bits=bits):
                        # The operation itself too, which another thread may be evaluating at a scale
                        # below the one of the interval that the node keeps.
                        for iv in (x._op(bits), x.interval(bits)):  # type: ignore[misc]
                            self.assertTrue(holds(iv, value))
                            self.assertLessEqual(iv.hi - iv.lo, WIDEST)

    def test_digits_of_large_numbers(self) -> None:
        # max_digits bounds the scales: those of 20 decimals do not hold 10 of exp(300) = 2^432.8, unless
        # an earlier call found them.
        with _backend.force_stdlib():
            want = exp(300).digits(10)
        self.assertEqual(len(want), 131 + 1 + 10)
        for name in _backend.available_backends():
            with self.subTest(backend=name), _backend.force_backend(name):
                with self.assertRaises(PrecisionLimitError):
                    exp(300).digits(10, max_digits=20)
                self.assertEqual(exp(300).digits(10, max_digits=200), want)
                x = exp(300)
                self.assertEqual(x.digits(100)[:-90], want)
                self.assertEqual(x.digits(10, max_digits=20), want)
                with self.assertRaises(PrecisionLimitError):
                    x.digits(200, max_digits=200)
                # What cancels does not count: the operands of the sum give it.
                y = exp(300) + Fraction(1, 7) - exp(300)
                self.assertEqual(y.digits(10, max_digits=10), "0.1428571428")
                self.assertEqual(sin(exp(300)).digits(10, max_digits=10), sin(exp(300)).digits(10))


class TestWork(unittest.TestCase):
    """The precisions asked of the leaves: once an operation knows its guards, no evaluation repeats."""

    def test_a_chain_of_products_asks_each_factor_once(self) -> None:
        # Every product asks for 34 bits more than it is asked, and for those of the other factor. Up to
        # 4.2.1 it also asked for 16 bits first, so the first factor of n was asked about 2 n times.
        logs: list[list[int]] = [[] for _ in range(200)]
        x = oracle(Fraction(3, 2), logs[0])
        for log in logs[1:]:
            x = x * oracle(Fraction(5, 4) if len(log) % 2 else Fraction(4, 5), log)
        x.interval(64)
        self.assertEqual([len(log) for log in logs], [1] * 200)
        self.assertLess(max(log[0] for log in logs), 64 + 36 * 200)
        # Again at more bits: once more each, with the guards of the first time.
        x.interval(500)
        self.assertEqual([len(log) for log in logs], [2] * 200)
        self.assertLess(max(log[1] for log in logs), 500 + 36 * 200)

    def test_guards_follow_the_sizes(self) -> None:
        # Of a product, each factor is asked for the bits of the other one; of a quotient, each operand
        # for those of 1 / y and of x / y^2.
        big, small = Fraction(3 << 300, 5), Fraction(3, 5 << 300)
        for a, b in ((big, Fraction(1, 3)), (Fraction(1, 3), big), (big, big), (small, small), (big, small)):
            log_a: list[int] = []
            log_b: list[int] = []
            (oracle(a, log_a) * oracle(b, log_b)).interval(100)
            bits_a, bits_b = (max(0, q.numerator.bit_length() - q.denominator.bit_length()) for q in (a, b))
            self.assertLessEqual(max(log_a), 100 + max(80, 34 + bits_b + 1), (a, b))
            self.assertLessEqual(max(log_b), 100 + max(80, 34 + bits_a + 1), (a, b))
            self.assertLessEqual(len(log_a) + len(log_b), 3)
        log_a, log_b = [], []
        (oracle(1, log_a) / oracle(small, log_b)).interval(100)
        self.assertLessEqual(max(log_a), 100 + 34 + 303)
        self.assertLessEqual(max(log_b), 100 + 34 + 2 * 303)
        self.assertGreaterEqual(max(log_b), 100 + 2 * 300)

    def test_products_and_quotients_are_one_unit_wide(self) -> None:
        # Whatever the sizes: also next to those that the first guards cover, 2^80 and 2^48, where the
        # part of a unit that an operand adds would make about half of the results two units wide.
        # None of these results is a dyadic number, which has a unit on each side.
        q = Fraction(10, 11)
        for size in [*range(40, 90), 126, 127, 128, 129, 130, 200, 300]:
            big = Fraction(2**size, 3)
            makers: dict[str, Callable[[], NLPReal]] = {
                "leaf * big": lambda big=big: oracle(q) * oracle(big),  # type: ignore[misc]
                "big * leaf": lambda big=big: oracle(big) * oracle(q),  # type: ignore[misc]
                "rational * sum": lambda big=big: NLPReal(q) * (oracle(big) + oracle(0)),  # type: ignore[misc]
                "sum * sum": lambda big=big: (oracle(q) + oracle(0)) * (oracle(big) + oracle(0)),  # type: ignore[misc]
                "big sum * sum": lambda big=big: (oracle(big) + oracle(0)) * (oracle(q) + oracle(0)),  # type: ignore[misc]
                "leaf / small": lambda big=big: oracle(q) / oracle(1 / big),  # type: ignore[misc]
                "sum / small": lambda big=big: (oracle(q) + oracle(0)) / (oracle(1 / big) + oracle(0)),  # type: ignore[misc]
                "big / leaf": lambda big=big: oracle(big) / oracle(q),  # type: ignore[misc]
                "big / sum": lambda big=big: (oracle(big) + oracle(0)) / (oracle(q) + oracle(0)),  # type: ignore[misc]
            }
            for label, make in makers.items():
                for bits in (0, 64, 333):
                    with self.subTest(label, size=size, bits=bits):
                        iv = make().interval(bits)
                        self.assertEqual(iv.hi - iv.lo, 1)
                        operation = make()._op
                        assert operation is not None
                        self.assertEqual(real_module._evaluate(operation, bits), iv)
        # With a factor that leaves out 31 bits, an eighth of a unit at the first request.
        for n in range(1, 60):
            for x in (rough(Fraction(n, 61), 1 << 30) * oracle(q), oracle(q) * rough(Fraction(n, 61), 1 << 30)):
                iv = x.interval(64)
                self.assertEqual(iv.hi - iv.lo, 1, n)

    def test_a_divisor_is_asked_for_what_the_numerator_can_use(self) -> None:
        log: list[int] = []
        third = Fraction(1, 3)
        # A rational numerator has a known size, and all its bits.
        for size in (1, 40, 200, 1_300):
            for numerator in (2**size, -(2**size), Fraction(2**size, 7)):
                with self.subTest("rational", size=size, numerator=numerator):
                    log.clear()
                    iv = (numerator / oracle(third, log)).interval(64)
                    self.assertEqual(iv.hi - iv.lo, 1 if type(numerator) is Fraction else 2)  # 3 * 2^size is whole
                    self.assertEqual(len(log), 1)
                    self.assertLessEqual(log[0], 64 + 48 + size + 2)
        # Its size, not its length.
        log.clear()
        (Fraction(3**200, 2 * 3**200 + 1) / oracle(third, log)).interval(64)
        self.assertEqual(len(log), 1)
        self.assertLessEqual(log[0], 64 + 48 + 2)
        # A divisor that is exact has no more to give.
        log.clear()
        (exp(300) / oracle(3, log)).interval(64)
        self.assertEqual(len(log), 1)
        # An exponential past 2^128 has 128 significant bits more than its scale, and so has the quotient.
        for n in (100, 1_000, 10_000):
            with self.subTest("exponential", n=n):
                log.clear()
                iv = (exp(n) / oracle(third, log)).interval(64)
                self.assertLessEqual(iv.hi - iv.lo, widest(iv))
                self.assertLessEqual(len(log), 2)
                self.assertLessEqual(max(log), 64 + 34 + 128 + 34 + 4)
        # And what is left of two of them, which asks for all their bits, still has them.
        x = (exp(1_000) / oracle(third) - exp(1_000) * 3) + third
        self.assertTrue(holds(x.interval(64), third))
        self.assertLessEqual(x.interval(64).hi - x.interval(64).lo, 4)

    def test_the_usual_sizes_take_one_evaluation(self) -> None:
        # The first guards cover them: no operand is asked twice, and no function is evaluated twice.
        log: list[int] = []
        third, big = Fraction(1, 3), Fraction(10**22, 3)  # the largest is 2^71.5
        makers: dict[str, tuple[int, Callable[[], NLPReal]]] = {  # with the number of leaves
            "x y": (2, lambda: oracle(third, log) * oracle(Fraction(7, 5), log)),
            "big x": (2, lambda: oracle(big, log) * oracle(third, log)),
            "x big": (2, lambda: oracle(third, log) * oracle(big, log)),
            "x rational": (1, lambda: oracle(third, log) * NLPReal(10**90)),
            "rational x": (1, lambda: 10**90 * oracle(third, log)),
            "sqrt(x) (big + y)": (2, lambda: sqrt(oracle(third, log)) * (oracle(big, log) + sqrt(2))),
            "(big + y) sqrt(x)": (2, lambda: (oracle(big, log) + sqrt(2)) * sqrt(oracle(third, log))),
            "sqrt(big^2) (x + 1)": (2, lambda: sqrt(oracle(big**2, log)) * (oracle(third, log) + 1)),
            "(x + 1) sqrt(big^2)": (2, lambda: (oracle(third, log) + 1) * sqrt(oracle(big**2, log))),
            "(x + 1) (y + 1)": (2, lambda: (oracle(third, log) + 1) * (oracle(Fraction(7, 5), log) + 1)),
            "x / y": (2, lambda: oracle(third, log) / oracle(Fraction(7, 5), log)),
            "big / x": (2, lambda: oracle(big, log) / oracle(Fraction(7, 5), log)),
            "x / small": (2, lambda: oracle(third, log) / oracle(Fraction(1, 7 << 20), log)),
            "x / y = 2": (2, lambda: (oracle(Fraction(2, 3), log) + 0) / (oracle(third, log) + 0)),
            "x y = 1": (2, lambda: (oracle(Fraction(7, 3), log) + 0) * (oracle(Fraction(3, 7), log) + 0)),
            "sqrt(x + y)": (2, lambda: sqrt(oracle(Fraction(1, 3 << 88), log) + oracle(0, log))),
            "(x + y)^(1/3)": (2, lambda: nth_root(oracle(Fraction(1, 3 << 66), log) + oracle(0, log), 3)),
            "exp(x)": (1, lambda: exp(oracle(20, log))),
            "x^y": (2, lambda: oracle(Fraction(7, 3), log) ** oracle(20, log)),
        }
        for n in (2, 3, 7, 27, 28, 40, 100, 1_000, 12_345):
            for x in (Fraction(1, 3), Fraction(7, 5), Fraction(5, 2), Fraction(46, 3)):
                makers[f"({x})^{n}"] = 1, lambda x=x, n=n: oracle(x, log) ** n  # type: ignore[misc]
        for label, (leaves, make) in makers.items():
            for bits in (20, 200, 2_000):
                log.clear()
                iv = make().interval(bits)
                with self.subTest(label, bits=bits):
                    self.assertEqual(len(log), leaves)
                    self.assertLessEqual(iv.hi - iv.lo, widest(iv))
        for name, constructor, numbers in (
            ("iv_sqrt", sqrt, (Fraction(2), Fraction(2, 10**40), Fraction(1, 3 << 901))),
            ("iv_nth_root", lambda q: nth_root(q, 5), (Fraction(3), Fraction(1, 10**300))),
            ("exp_interval", exp, (Fraction(3, 2), Fraction(61, 3), Fraction(100, 3), Fraction(901, 3), Fraction(10**4, 7))),
        ):
            kernel = mock.Mock(side_effect=getattr(real_module, name))
            with _backend.force_stdlib(), mock.patch.object(real_module, name, kernel):
                for q in numbers:
                    for bits in (20, 2_000):
                        with self.subTest(name, q=q, bits=bits):
                            kernel.reset_mock()
                            iv = constructor(q).interval(bits)
                            self.assertEqual(kernel.call_count, 1)
                            self.assertLessEqual(iv.hi - iv.lo, widest(iv))

    def test_an_operation_keeps_what_it_found(self) -> None:
        # One request later, at any scale. The first time two, when it can tell what it lacks, and one
        # for each time that the guard doubles next to a point where it is not defined.
        tiny, q = Fraction(3, 7 << 500), Fraction(901, 3)
        makers: dict[str, tuple[int, Callable[[list[int]], NLPReal]]] = {
            "x y": (2, lambda log: oracle(q, log) * oracle(1 / tiny)),
            "tiny / tiny": (4, lambda log: oracle(2 * tiny) / oracle(tiny, log)),
            "ln(tiny)": (5, lambda log: ln(oracle(tiny, log))),
            "tiny^-2": (7, lambda log: oracle(tiny, log) ** -2),
            "exp(q)": (2, lambda log: exp(oracle(q, log))),
            "q + exp(300) - exp(300)": (2, lambda log: oracle(q, log) + exp(300) - exp(300)),
            "sin(q + exp(300))": (2, lambda log: sin(oracle(q, log) + exp(300))),
            "tan(q + exp(300))": (2, lambda log: tan(oracle(q, log) + exp(300))),
        }
        for label, (first, make) in makers.items():
            log: list[int] = []
            x = make(log)
            x.interval(64)
            with self.subTest(label):
                self.assertEqual(len(log), first)
                for more in (1, 2, 3):  # farther apart than any guard, so that no request finds its answer kept
                    x.interval(64 + 1_000 * more)
                    self.assertEqual(len(log), first + more)

    def test_a_large_result_asks_for_the_bits_that_it_keeps(self) -> None:
        # exp(901 / 3) is 2^433.3: 128 bits more than its scale take 161 of its operand, not 466.
        log: list[int] = []
        exp(oracle(Fraction(901, 3), log)).interval(64)
        self.assertLess(max(log), 64 + 200)
        kernel = mock.Mock(side_effect=exp_interval)
        with _backend.force_stdlib(), mock.patch.object(real_module, "exp_interval", kernel):
            exp(Fraction(10**4, 7)).interval(64)
        self.assertEqual(kernel.call_count, 1)
        self.assertLess(kernel.call_args.args[0].bits, 64 + 200)
        log = []
        (oracle(Fraction(7, 3), log) ** 12_345).interval(64)
        self.assertEqual(len(log), 1)
        self.assertLess(log[0], 64 + 200)
        # A sum that cancels nothing asks for nothing more, however large.
        log = []
        (exp(300) + oracle(Fraction(1, 3), log)).interval(64)
        (exp(300) - oracle(Fraction(1, 3), log)).interval(64)
        self.assertEqual(log, [68, 68])

    def test_an_operand_that_gave_all_it_may_is_asked_once(self) -> None:
        # Of a number past 2^300 that it knows by halves, a sine is [-1, 1]. If each operation on it
        # asked twice, twelve of them would ask 4,096 times.
        functions: dict[str, Callable[[NLPReal], NLPReal]] = {
            "x + y": lambda x: x + sqrt(2),
            "y - x": lambda x: sqrt(2) - x,
            "x + x": lambda x: x + x,
            "x y": lambda x: x * sqrt(3),
            "x y z": lambda x: exp(20) * (x * exp(-20)),
            "x f(x)": lambda x: x * atan(x) / 2,
            "x / y": lambda x: x / sqrt(5),
            "x + y - y": lambda x: x + exp(300) - exp(300),
            "x^5": lambda x: ((x + 3) / 4) ** 5,
            "x^y": lambda x: NLPReal(Fraction(3, 2)) ** (x / 2),
            "sqrt": lambda x: sqrt(x + 2),
            "x^(1/50)": lambda x: nth_root(x + 2, 50),
            "exp": lambda x: exp(x / 3),
            "atan": atan,
            "sin": sin,
            "sin cos": lambda x: sin(x) * cos(x),
        }
        for label, function in functions.items():
            log: list[int] = []

            def halves(bits: int, log: list[int] = log) -> BinInterval:
                log.append(bits)
                return BinInterval(1 << (300 + bits), 2 << (300 + bits), bits)

            x = sin(NLPReal(halves))
            for _ in range(12):
                x = function(x)
            for bits in (100, 400):
                log.clear()
                iv = x.interval(bits)
                with self.subTest(label, bits=bits):
                    self.assertLessEqual(len(log), 14)
                    self.assertLessEqual(max(log), bits + 12 * 320)  # exp(300) leaves out 305
                    self.assertLess(iv.lo, iv.hi)

    def test_more_than_an_operation_may_ask_is_not_asked(self) -> None:
        # exp(300) leaves out 305 bits. With 100 beyond the scale as the most, nothing asks for them, now or
        # later, and at a scale where they are fewer the same object does.
        q = Fraction(3, 7)
        with _backend.force_stdlib(), mock.patch.object(real_module, "_MOST_LOST", 100):
            for label, make in {
                "sin": lambda b: sin(b),
                "sin cos": lambda b: sin(b) ** 2 + cos(b) ** 2,
                "x + q - x": lambda b: b + q - exp(300),
            }.items():
                log: list[int] = []

                def bound(bits: int, log: list[int] = log) -> BinInterval:
                    log.append(bits)
                    return exp_interval(iv_from_int(300, 1_000 + bits), bits)

                x = make(NLPReal(bound))
                with self.subTest(label):
                    for i, bits in enumerate((1, 100), 1):  # a sine and its cosine keep 64 bits more
                        self.assertGreater(x.interval(bits).hi - x.interval(bits).lo, 1 << bits)
                        self.assertEqual(len(log), i)
                        self.assertLess(log[-1], bits + 150)
                    self.assertLessEqual(x.interval(400).hi - x.interval(400).lo, WIDEST)
                    self.assertGreater(log[-1], 700)
            # A tangent is not defined on an interval as wide as that.
            log.clear()
            x = tan(NLPReal(bound))
            with self.assertRaises(ZeroDivisionError):
                x.interval(20)
            self.assertEqual(len(log), 1)
            self.assertLessEqual(x.interval(400).hi - x.interval(400).lo, WIDEST)

    def test_many_bits_are_asked_once(self) -> None:
        # The first evaluation at 8,192 bits or more finds the guards at 64, if they show at that scale.
        big, tiny = Fraction(10**40, 3), Fraction(3, 7 << 500)
        makers: dict[str, Callable[[list[int]], NLPReal]] = {
            "x y": lambda log: oracle(big) * oracle(Fraction(1, 7), log),
            "x / y": lambda log: oracle(big) / oracle(Fraction(1, 7), log),
            "q / x": lambda log: 1 / oracle(tiny, log),
            "ln": lambda log: ln(oracle(tiny, log)),
            "sqrt": lambda log: sqrt(oracle(Fraction(3, 7 << 80), log)),
            "exp": lambda log: exp(oracle(Fraction(901, 3), log)),
            "x + y - y": lambda log: oracle(Fraction(1, 7), log) + exp(300) - exp(300),
            "sin": lambda log: sin(oracle(Fraction(10**60, 7), log) * exp(3)),
        }
        for label, make in makers.items():
            log: list[int] = []
            x = make(log)
            x.interval(10_000)
            with self.subTest(label):
                self.assertEqual(len([bits for bits in log if bits >= 10_000]), 1)
                self.assertLess(log[-2], 2_500)
                log.clear()
                x.interval(30_000)
                self.assertEqual(len(log), 1)
        # What it may ask grows with the scale: with 64 bits it does not find this divisor.
        late = 1 / oracle(Fraction(1, 2**9_500))
        with self.assertRaises(ZeroDivisionError):
            late.interval(64)
        self.assertTrue(holds(late.interval(8_192), Fraction(2**9_500)))
        late = ln(oracle(Fraction(1, 2**9_500))) / ln(2)
        self.assertTrue(holds(late.interval(8_192), Fraction(-9_500)))

    def test_what_is_asked_has_a_limit(self) -> None:
        # An enclosure that never narrows: every operation stops, 4,096 bits beyond its scale next to a
        # point where it is not defined, and at once elsewhere.
        def stuck(size: int, center: int = 0) -> NLPReal:
            log.clear()

            def bound(bits: int) -> BinInterval:
                log.append(bits)
                return BinInterval((center - 1) << (size + bits), (center + 1) << (size + bits), bits)

            return NLPReal(bound)

        log: list[int] = []

        for label, function in {"ln": ln, "1 / x": lambda x: 1 / x, "tan": tan, "x^-2": lambda x: x**-2}.items():
            for size in (1, 300):  # [-2, 2] holds the poles next to zero
                with self.subTest(label, size=size):
                    with self.assertRaises((ValueError, ZeroDivisionError)):
                        function(stuck(size)).interval(64)
                    self.assertLessEqual(max(log), 64 + 2 * (64 + 4_096))
                    self.assertLessEqual(len(log), 9)
        for label, function in {
            "x + y": lambda x: x + 1,
            "x - y": lambda x: 1 - x,
            "sin": sin,
            "sin cos": lambda x: sin(x) * cos(x),
            "x^3": lambda x: x**3,
            "sqrt": lambda x: sqrt(abs(x)),
        }.items():
            for size, center in ((0, 0), (300, 0), (90_000, 0), (300, 5), (70_000, 5)):
                with self.subTest(label, size=size, center=center):
                    iv = function(stuck(size, center)).interval(64)
                    self.assertGreater(iv.hi - iv.lo, WIDEST)
                    self.assertEqual(len(log), 1)
        # One that is known to 84 bits: what it lacks at 64 + 32 is not more than the guard, so the
        # exponential asks again, and only once.
        log.clear()

        def known(bits: int) -> BinInterval:
            log.append(bits)
            return iv_rescale(iv_from_rational(121, 3, 84), bits)

        iv = exp(NLPReal(known)).interval(64)
        self.assertEqual(len(log), 2)
        self.assertGreater(iv.hi - iv.lo, WIDEST)
        self.assertTrue(meets(iv, exp_interval(iv_from_rational(121, 3, 500), 400)))

    def test_a_sine_and_its_cosine_are_one_evaluation(self) -> None:
        calls: list[int] = []
        original = real_module.sin_cos_interval

        def counting(iv: BinInterval, bits: int) -> tuple[BinInterval, BinInterval]:
            calls.append(bits)
            return original(iv, bits)

        refuse = mock.Mock(side_effect=AssertionError("one function alone"))
        with _backend.force_stdlib(), mock.patch.multiple(
            real_module, sin_cos_interval=counting, sin_interval=refuse, cos_interval=refuse
        ):
            x = sqrt(2)
            wave = sin(x) ** 2 + cos(x) ** 2
            self.assertTrue(holds(wave.interval(100), Fraction(1)))
            self.assertEqual(len(calls), 1)
            (sin(x) * cos(x)).interval(100)
            self.assertEqual(len(calls), 1)
            wave.interval(1_000)
            self.assertEqual(len(calls), 2)
        # By the stack too, and each is itself.
        calls.clear()
        with _backend.force_stdlib(), mock.patch.multiple(
            real_module, _RECURSIVE_DEPTH=0, sin_cos_interval=counting, sin_interval=refuse, cos_interval=refuse
        ):
            x = NLPReal(Fraction(1, 2))
            sine, cosine = sin(x), cos(x)
            self.assertLess((sine - Fraction(1, 2)).interval(64).hi, 0)
            self.assertGreater((cosine - Fraction(1, 2)).interval(64).lo, 0)
            self.assertLess((sine - Fraction(1, 2)).interval(32).hi, 0)
            self.assertEqual(len(calls), 1)
        # A real with one of the two takes that one.
        with _backend.force_stdlib(), mock.patch.object(real_module, "sin_cos_interval", refuse):
            sin(sqrt(3)).interval(100)
            cos(sqrt(5)).interval(100)

    def test_an_operand_that_stays_at_zero_has_a_limit(self) -> None:
        # Of a number that is zero nothing proves it: an operation asks for 4,096 bits beyond its scale.
        zero = Fraction(0)
        for label, make in {
            "ln": lambda log: ln(oracle(zero, log)),
            "1 / x": lambda log: 1 / oracle(zero, log),
            "x^(1/2)": lambda log: oracle(zero, log) ** sqrt(2),
        }.items():
            log: list[int] = []
            with self.subTest(label):
                with self.assertRaises((ValueError, ZeroDivisionError)):
                    make(log).interval(64)
                self.assertLessEqual(max(log), 64 + 2 * (64 + 4_096))
                self.assertLessEqual(len(log), 12)
        # Of a negative number nothing is asked again, and a divisor that is wide of both signs at low
        # scales is asked for more, as one next to zero.
        for label, function in {"ln": ln, "sqrt": sqrt, "x^(1/4)": lambda x: nth_root(x, 4), "x^y": lambda x: x ** sqrt(2)}.items():
            log = []
            with self.subTest(label), self.assertRaises(ValueError):
                function(oracle(Fraction(-1, 3), log)).interval(64)
            self.assertEqual(len(log), 1)
        late = NLPReal(lambda bits: BinInterval(-1 << bits, 1 << bits, bits) if bits < 200 else iv_from_rational(1, 3, bits))
        for inverse in (1 / late, late**-1):
            self.assertTrue(holds(inverse.interval(64), Fraction(3)))
        # A root of a high degree needs more than the limit, and its interval stays wide.
        log = []
        iv = nth_root(NLPReal(lambda bits: log.append(bits) or BinInterval(0, 1, bits)), 200).interval(64)  # type: ignore[func-returns-value]
        self.assertTrue(holds(iv, zero) and iv.hi - iv.lo > WIDEST)
        self.assertLessEqual(max(log), 64 + 2 * (64 + 4_096))
        # Another one is defined at zero, and stops when its interval is as narrow as the others.
        log = []
        iv = sqrt(oracle(zero, log)).interval(64)
        self.assertTrue(holds(iv, zero) and iv.hi - iv.lo <= WIDEST)
        self.assertLessEqual(max(log), 64 + 128)


if __name__ == "__main__":
    unittest.main()
