"""Expansions of reals known to be exact rationals (V421-2.1, #502).

``NLPReal.engel``, ``pierce``, ``cf`` and ``luroth`` of a real known to be an exact rational take
the terms of the point itself. Before, they refined a dyadic enclosure of the point, which never
decides a term when the point lies on the boundary of a cylinder, such as ``1/3`` for Engel: the
audit of 2026-12-25 found 1,183 of 6,328 valid requests on the 489 reduced fractions of ``(0, 1)``
with denominator up to 40 raising ``PrecisionLimitError``. Every request is checked here against
integer recurrences written in this file and against the point certificates of
``certify_rational_interval``; requests past the end of an expansion, and values outside the
domain of a map, keep the exceptions of 4.2.0.
"""

from __future__ import annotations

import math
import random
import unittest
from fractions import Fraction
from unittest import mock

from ceexp import certificate
from ceexp.certificate import certify_rational_interval
from ceexp.compute.real import NLPReal, PrecisionLimitError, sqrt

MAPS = {"engel": "engel", "pierce": "pierce", "cf": "continued_fraction", "luroth": "luroth"}
MAX_DEN = 40
MAX_TERMS = 4


def _terms(name: str, x: Fraction, limit: int) -> list[int]:
    """At most ``limit`` terms of ``x`` in ``(0, 1)``: Engel and Luroth take ``a = ceil(1/x)``,
    Pierce ``a = floor(1/x)``, and the continued fraction starts with ``a_0 = 0``."""
    p, q = x.numerator, x.denominator
    out: list[int] = []
    if name == "cf":
        while q and len(out) < limit:
            a = p // q
            out.append(a)
            p, q = q, p - a * q
        return out
    while p and len(out) < limit:
        if name == "pierce":
            a = q // p
            p = q - a * p
        else:
            a = -(-q // p)
            p = a * p - q if name == "engel" else (a - 1) * (a * p - q)
        out.append(a)
    return out


def _fractions() -> list[Fraction]:
    return [Fraction(p, q) for q in range(2, MAX_DEN + 1) for p in range(1, q) if math.gcd(p, q) == 1]


class RationalPointExpansionTests(unittest.TestCase):
    def test_every_request_of_the_audit(self) -> None:
        fractions = _fractions()
        self.assertEqual(len(fractions), 489)
        valid = dict.fromkeys(MAPS, 0)
        for x in fractions:
            real = NLPReal(x)
            for name, algorithm in MAPS.items():
                expected = _terms(name, x, MAX_TERMS)
                point = list(certify_rational_interval(algorithm, x, x, max_terms=MAX_TERMS).terms)
                self.assertEqual(point, expected, (x, name))
                for n in range(1, MAX_TERMS + 1):
                    if n <= len(expected):
                        valid[name] += 1
                        self.assertEqual(getattr(real, name)(n, max_digits=200), expected[:n], (x, name, n))
                    else:
                        with self.assertRaises(PrecisionLimitError, msg=(x, name, n)):
                            getattr(real, name)(n, max_digits=200)
        # The counts of the audit: 1,482 Engel, 1,390 Pierce, 1,767 continued-fraction and
        # 1,689 Luroth requests, 6,328 in all.
        self.assertEqual(valid, {"engel": 1482, "pierce": 1390, "cf": 1767, "luroth": 1689})

    def test_exact_arithmetic_keeps_the_point(self) -> None:
        third = NLPReal(1) / NLPReal(3)
        self.assertEqual(third.exact_rational, Fraction(1, 3))
        self.assertEqual(third.engel(1), [3])
        self.assertEqual((NLPReal(Fraction(1, 6)) + NLPReal(Fraction(1, 6))).luroth(1), [3])
        self.assertEqual(NLPReal("0.2").cf(2), [0, 5])

    def test_requests_past_the_end_and_outside_the_domain(self) -> None:
        with self.assertRaisesRegex(PrecisionLimitError, r"only 1/2 engel terms certified within max_digits=5000"):
            NLPReal(Fraction(1, 2)).engel(2)
        with self.assertRaises(PrecisionLimitError):
            NLPReal(0).engel(1)
        with self.assertRaises(PrecisionLimitError):
            NLPReal(Fraction(3, 2)).pierce(1)
        with self.assertRaisesRegex(ValueError, "lo must be non-negative"):
            NLPReal(Fraction(-1, 3)).engel(1)
        with self.assertRaisesRegex(ValueError, "count must be non-negative"):
            NLPReal(Fraction(1, 3)).engel(-1)
        self.assertEqual(NLPReal(Fraction(1, 3)).engel(0), [])

    def test_reals_that_are_not_known_rationals_refine_as_before(self) -> None:
        root = sqrt(NLPReal(2))
        self.assertIsNone(root.exact_rational)
        self.assertEqual(root.cf(12), [1] + [2] * 11)
        # The Engel terms of sqrt(2) - 1 from exact arithmetic on its isqrt enclosure.
        x = root - NLPReal(1)
        s = math.isqrt(2 << 400)
        lo, hi = Fraction(s, 1 << 200) - 1, Fraction(s + 1, 1 << 200) - 1
        expected = list(certify_rational_interval("engel", lo, hi, max_terms=6).terms)
        self.assertEqual(len(expected), 6)
        self.assertEqual(x.engel(6), expected)


    def test_the_point_recurrence_gives_the_terms_of_the_general_path(self) -> None:
        # The recurrence runs at every size here, not only within its bounds: it must agree with
        # the general path wherever it could be chosen, and the bounds only decide which is faster.
        rng = random.Random(502)
        with mock.patch.object(certificate, "_POINT_RECURRENCE_MAX_WORK", 1 << 40), mock.patch.object(
            certificate, "_POINT_RECURRENCE_NATIVE_MAX_TERMS", 1 << 20
        ):
            for bits in (2, 8, 64, 300, 1024, 4096):
                for _ in range(40):
                    q = rng.randrange(2, 1 << bits) if bits > 1 else 2
                    x = Fraction(rng.randrange(1, q), q)
                    for algorithm in MAPS.values():
                        n = rng.choice((1, 2, 5, 33, 120))
                        with self.subTest(bits=bits, x=x if bits < 64 else None, algorithm=algorithm, n=n):
                            self.assertEqual(
                                certificate._rational_point_terms(algorithm, x, n),
                                certificate._rational_interval_terms(algorithm, x, x, max_terms=n),
                            )
        # Outside (0, 1), and past the bounds, the general path itself answers.
        for x in (Fraction(0), Fraction(1), Fraction(5, 3)):
            for algorithm in MAPS.values():
                self.assertEqual(
                    certificate._rational_point_terms(algorithm, x, 3),
                    certificate._rational_interval_terms(algorithm, x, x, max_terms=3),
                )


if __name__ == "__main__":
    unittest.main()
