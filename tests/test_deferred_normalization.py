"""Rationals reduced only where that keeps them small (V421-5.1, #515).

``cylinder_from_engel``, ``cylinder_from_pierce``, ``cylinder_from_luroth``,
``reconstruct_oppenheim`` and the tail of ``analyze_borwein_staircase`` keep an integer
numerator over a common denominator and build one ``Fraction`` when the sum ends, where a sum
of ``Fraction`` takes a gcd per term. ``oppenheim_expansion`` reduces its remainder only in the
steps that lengthen the denominator. The references below go term by term in ``Fraction``, as
4.2.0 did: the values, their numerators and denominators, and the exceptions must be the same.
"""

from __future__ import annotations

import math
import random
import unittest
from collections.abc import Callable, Sequence
from decimal import Decimal
from fractions import Fraction
from typing import Any
from unittest import mock

from ceexp import _backend
from ceexp.analyzers import analyze_borwein_staircase
from ceexp.compute import (
    cylinder_from_engel,
    cylinder_from_luroth,
    cylinder_from_pierce,
)
from ceexp.oppenheim import (
    CANTOR_PRODUCT,
    ENGEL,
    LUROTH,
    SYLVESTER,
    OppenheimScheme,
    oppenheim_expansion,
    reconstruct_oppenheim,
)

Terms = Sequence[Any]


def engel_by_terms(terms: Terms) -> tuple[Fraction, Fraction]:
    prev, total, den = 2, Fraction(0), 1
    for a in terms:
        if a < prev:
            raise ValueError(f"Engel terms must be non-decreasing >= 2; got {a} after {prev}")
        prev = a
        den *= a
        total += Fraction(1, den)
    return total, total + Fraction(1, den * (terms[-1] - 1))


def pierce_by_terms(terms: Terms) -> tuple[Fraction, Fraction]:
    prev, total, den = 0, Fraction(0), 1
    for index, b in enumerate(terms):
        if b <= prev:
            raise ValueError(f"Pierce terms must be strictly increasing >= 1; got {b} after {prev}")
        prev = b
        den *= b
        total += Fraction((-1) ** index, 1) * Fraction(1, den)
    tail = Fraction(1, den * (terms[-1] + 1))
    return (total - tail, total) if len(terms) % 2 else (total, total + tail)


def luroth_by_terms(terms: Terms) -> tuple[Fraction, Fraction]:
    total, width = Fraction(0), Fraction(1)
    for d in terms:
        if d < 2:
            raise ValueError(f"Luroth digits must be >= 2; got {d}")
        total += width * Fraction(1, d)
        width *= Fraction(1, d * (d - 1))
    return total, total + width


def oppenheim_by_terms(terms: Sequence[int], scheme: OppenheimScheme) -> Fraction:
    total = Fraction(0)
    for t in reversed(terms):
        if t == 1:
            total = Fraction(1)
        else:
            total = Fraction(1, t) + total / (t * Fraction(scheme.h(t)) / Fraction(scheme.g(t)))
    return total


def expansion_by_terms(x: Fraction, scheme: OppenheimScheme, max_terms: int | None) -> list[int]:
    seen, out = set(), []
    while x and (max_terms is None or len(out) < max_terms):
        if max_terms is None and x in seen:
            raise ValueError("periodic")
        seen.add(x)
        a = math.ceil(1 / x)
        if x == 1 and scheme.unit_term == 2:
            a = 2
        out.append(a)
        if a == 1:
            break
        x = (x - Fraction(1, a)) * a * Fraction(scheme.h(a)) / Fraction(scheme.g(a))
    return out


def borwein_tail_by_terms(seq: Sequence[int], base: int) -> tuple[Fraction, bool]:
    ends, end = [], 0
    for a in seq:
        end += len(_digits(a, base))
        ends.append(end)
    parts = [Fraction(a, base**e) for a, e in zip(seq, ends)]
    tail = sum(parts[1:], Fraction(0))
    return tail, tail + Fraction(1, base**end) < parts[0]


def _digits(n: int, base: int) -> list[int]:
    out = []
    while n:
        n, r = divmod(n, base)
        out.append(r)
    return out


def exact(values: Sequence[Fraction]) -> list[tuple[int, int]]:
    return [(v.numerator, v.denominator) for v in values]


def outcome(fn: Callable[..., Any], *args: Any) -> tuple[Any, ...]:
    try:
        return ("value", exact(fn(*args)))
    except Exception as exc:
        return (type(exc), str(exc))


def large_gcds(fn: Callable[..., Any], *args: Any) -> int:
    """How many gcds ``fn`` takes in Python with an operand past 64 bits."""
    real, count = math.gcd, 0

    def counted(*values: int) -> int:
        nonlocal count
        count += max(abs(v) for v in values).bit_length() > 64
        return real(*values)

    with _backend.force_backend("stdlib"), mock.patch.object(math, "gcd", counted):
        fn(*args)
    return count


class TestDeferredNormalization(unittest.TestCase):
    def setUp(self) -> None:
        self.rng = random.Random(515)

    def prefixes(self) -> list[tuple[list[int], list[int], list[int]]]:
        """Engel, Pierce and Luroth prefixes of 1 to 60 terms, of small and of large terms."""
        out = []
        for length in (1, 2, 3, 4, 7, 16, 33, 60):
            for bits in (2, 4, 12, 70):
                raw = [self.rng.randrange(1, 1 << bits) for _ in range(length)]
                engel = sorted(a + 1 for a in raw)
                pierce = [sum(raw[: k + 1]) for k in range(length)]
                out.append((engel, pierce, [a + 1 for a in raw]))
        return out

    def test_the_cylinders_are_those_of_the_sums_term_by_term(self) -> None:
        for engel, pierce, luroth in self.prefixes():
            for backend in ("stdlib", "auto"):
                with _backend.force_backend(backend):
                    self.assertEqual(exact(cylinder_from_engel(engel)), exact(engel_by_terms(engel)))
                    self.assertEqual(exact(cylinder_from_pierce(pierce)), exact(pierce_by_terms(pierce)))
                    self.assertEqual(exact(cylinder_from_luroth(luroth)), exact(luroth_by_terms(luroth)))

    def test_rational_and_boolean_terms_are_summed_as_before(self) -> None:
        half = Fraction(5, 2)
        for fn, reference, terms in (
            (cylinder_from_engel, engel_by_terms, [half, 3, Fraction(7, 2), 9]),
            (cylinder_from_pierce, pierce_by_terms, [True, half, 3, Fraction(10, 3)]),
            (cylinder_from_luroth, luroth_by_terms, [half, 3, half, Fraction(9, 4)]),
        ):
            for stop in range(1, len(terms) + 1):
                self.assertEqual(exact(fn(terms[:stop])), exact(reference(terms[:stop])))

    def test_the_first_error_is_the_one_of_the_sums_term_by_term(self) -> None:
        # A term that is not rational raises where the sum reaches it, before a later term
        # out of order; past 2**1024 the product by a float overflows first, in Pierce's sum.
        big = 1 << 1100
        cases: dict[Callable[..., Any], tuple[Callable[..., Any], list[Terms]]] = {
            cylinder_from_pierce: (pierce_by_terms, [
                [1, 3, 3], [0], [-2, 5], [2, 1], [2.0, 3], [2, 3.5, 1], [2, Decimal(3), 1],
                [big, 2.0**1023 * 1.5], [big, big + 1, float("inf")], [2, "3"],
            ]),
            cylinder_from_luroth: (luroth_by_terms, [
                [1], [2, 1], [3, 0], [2.0, 3], [3, 2.5, 1], [3, Decimal(4), 1],
                [big, 2.0**1023], [big, float("inf"), 0], [2, "3"],
            ]),
        }
        for fn, (reference, inputs) in cases.items():
            for terms in inputs:
                with self.subTest(fn=fn.__name__, terms=str(terms)[:60]):
                    want = outcome(reference, terms)
                    self.assertNotEqual(want[0], "value")
                    self.assertEqual(outcome(fn, terms), want)
        for seq in ([1, 2.5], [1, big, 2.5], [1, 2, Decimal(3)], [2.0, 3]):
            with self.assertRaisesRegex(TypeError, "Rational"):
                analyze_borwein_staircase(seq, base=10)

    def test_oppenheim_sums_are_those_of_the_terms(self) -> None:
        odd = OppenheimScheme("odd", h=lambda a: Fraction(a - 1, 2), g=lambda a: 3, unit_term=1)
        for scheme in (ENGEL, LUROTH, SYLVESTER, CANTOR_PRODUCT, odd):
            for length in (0, 1, 2, 5, 30):
                terms = [self.rng.randrange(2, 1 << self.rng.choice((2, 9, 80))) for _ in range(length)]
                for tail in ([], [1]) if scheme.unit_term == 1 else ([],):
                    value = reconstruct_oppenheim(terms + tail, scheme)
                    self.assertEqual(exact([value]), exact([oppenheim_by_terms(terms + tail, scheme)]))
        with self.assertRaisesRegex(ValueError, "term 1 can only appear"):
            reconstruct_oppenheim([3, 1, 4], odd)

    def test_oppenheim_expansions_are_those_of_the_reduced_orbit(self) -> None:
        # h(a)/g(a) is an integer in every step, in some steps and, but for a = 2, in none.
        mixed = OppenheimScheme("mixed", h=lambda a: Fraction(a - 1, 2) if a % 3 == 0 else a - 1, unit_term=2)
        points = [Fraction(p, q) for q in range(1, 28) for p in range(1, q + 1) if math.gcd(p, q) == 1]
        big = [Fraction(self.rng.randrange(1, 10**60), 10**60) for _ in range(3)]
        for scheme in (ENGEL, LUROTH, SYLVESTER, CANTOR_PRODUCT, mixed):
            for backend in ("stdlib", "auto"):
                with _backend.force_backend(backend):
                    for x in points + big:
                        self.assertEqual(oppenheim_expansion(x, scheme, 6), expansion_by_terms(x, scheme, 6))
        with _backend.force_backend("stdlib"):
            for x in points:
                self.assertEqual(oppenheim_expansion(x, ENGEL), expansion_by_terms(x, ENGEL, None))
            periodic = [Fraction(3, 17), Fraction(9, 23), Fraction(16, 23), Fraction(5, 26)]
            for scheme, cycles in ((LUROTH, points), (mixed, periodic)):
                for x in cycles:
                    with self.subTest(scheme=scheme.name, x=x):
                        try:
                            want = expansion_by_terms(x, scheme, None)
                        except ValueError:
                            with self.assertRaisesRegex(ValueError, f"rational {x} is periodic"):
                                oppenheim_expansion(x, scheme)
                        else:
                            self.assertEqual(oppenheim_expansion(x, scheme), want)

    def test_the_tail_of_the_staircase_is_that_of_the_terms(self) -> None:
        for base in (2, 3, 10):
            for length in (2, 3, 17, 60):
                seq = [self.rng.randrange(1, 1 << self.rng.choice((1, 6, 40))) for _ in range(length)]
                report = analyze_borwein_staircase(seq, base=base, terms=length)
                tail, unbroken = borwein_tail_by_terms(seq, base)
                self.assertEqual(exact([report.tail_sum_exact]), exact([tail]))
                self.assertEqual(report.unbroken, unbroken)

    def test_the_number_of_large_gcds_does_not_grow_with_the_terms(self) -> None:
        for length in (50, 200):
            rising = list(range(2, length + 2))
            self.assertLessEqual(large_gcds(cylinder_from_engel, rising), 2)
            self.assertLessEqual(large_gcds(cylinder_from_pierce, rising), 2)
            self.assertLessEqual(large_gcds(cylinder_from_luroth, rising), 2)
            self.assertLessEqual(large_gcds(reconstruct_oppenheim, rising, ENGEL), 1)
            self.assertLessEqual(large_gcds(lambda seq: analyze_borwein_staircase(seq, terms=length), rising), 3)
            x = Fraction(self.rng.randrange(1, 10**200), 10**200)
            for scheme in (ENGEL, LUROTH):
                self.assertEqual(large_gcds(oppenheim_expansion, x, scheme, length), 0)


if __name__ == "__main__":
    unittest.main()
