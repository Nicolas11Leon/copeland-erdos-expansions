"""Rational interval certificates: dyadic alignment, shared endpoint texts and a short outer
interval for continued fractions (#435).

``certify_rational_interval`` puts dyadic endpoints over the larger power of two by a shift,
writes ``hi_num`` from the text of ``lo_num`` when the endpoints are equal or less than
``10**18`` apart, and certifies at most 128 terms of a continued fraction on an outer interval
of ``6 n + 64`` bits first, keeping its answer only when it has all ``n`` terms. The oracle of
this module writes the texts of 4.1.0 (``int_to_digits`` of the integers over ``math.lcm``),
reads them back into integers by halves, and computes the terms as the common prefix of the
continued fractions of both endpoints by Euclid's algorithm.
"""

from __future__ import annotations

import contextlib
import math
import random
import sys
import unittest
from collections.abc import Iterator
from fractions import Fraction
from unittest import mock

import ceexp.certificate as certificate
from ceexp import _backend
from ceexp.algebraic import certify_algebraic
from ceexp.certificate import ExpansionCertificate, certify_rational_interval, verify_certificate
from ceexp.constant import int_to_digits

EXPANSIONS = ("engel", "pierce", "luroth", "continued_fraction", "greedy_egyptian")
CLASSES = ("adjacent", "equal", "width20", "nondyadic")
TERM_COUNTS = (0, 1, 24, 128, 129, None)


def _cf(p: int, q: int) -> Iterator[int]:
    """The terms of the continued fraction of ``p / q >= 0``, by Euclid's algorithm."""
    while q:
        a, p, q = p // q, q, p % q
        yield a


def _cf_prefix(lo: Fraction, hi: Fraction, n: int | None) -> list[int]:
    out: list[int] = []
    for a, b in zip(_cf(lo.numerator, lo.denominator), _cf(hi.numerator, hi.denominator)):
        if a != b or (n is not None and len(out) == n):
            break
        out.append(a)
    return out


def _int_of(text: str) -> int:
    """The integer of a decimal text, read by halves of at most 500 digits, under any limit."""
    if len(text) <= 500:
        return int(text)
    half = len(text) // 2
    return _int_of(text[:half]) * 10 ** (len(text) - half) + _int_of(text[half:])


def _texts_4_1_0(lo: Fraction, hi: Fraction) -> tuple[str, str, str]:
    """The endpoints that 4.1.0 wrote: the numerators over ``math.lcm`` of the denominators."""
    den = math.lcm(lo.denominator, hi.denominator)
    return (
        int_to_digits(lo.numerator * (den // lo.denominator)),
        int_to_digits(hi.numerator * (den // hi.denominator)),
        int_to_digits(den),
    )


def _seeds() -> list[tuple[str, Fraction, Fraction]]:
    """Sixteen intervals of each class: numerators of 32,768 bits that are consecutive, equal or
    20 apart over ``2**32768``, and consecutive over ``2**32768 + 123``."""
    rng = random.Random(424242)
    big = 1 << 32768
    out = []
    for kind in CLASSES:
        for _ in range(16):
            den = big + 123 if kind == "nondyadic" else big
            num = rng.randrange(den // 8, den)
            step = {"adjacent": 1, "equal": 0, "width20": 20, "nondyadic": 1}[kind]
            out.append((kind, Fraction(num, den), Fraction(num + step, den)))
    return out


class RationalIntervalCertificateTests(unittest.TestCase):
    def assert_certificate(self, cert: ExpansionCertificate, lo: Fraction, hi: Fraction) -> None:
        texts = (cert.lo_num, cert.hi_num, cert.den)
        self.assertEqual(texts, _texts_4_1_0(lo, hi))
        lo_n, hi_n, den = map(_int_of, texts)
        self.assertEqual((Fraction(lo_n, den), Fraction(hi_n, den)), (lo, hi))
        self.assertEqual(verify_certificate(cert).status, "OK")
        self.assertEqual(ExpansionCertificate.from_dict(cert.to_dict()), cert)
        self.assertEqual(ExpansionCertificate.from_ceexp(cert.to_ceexp()), cert)

    def test_the_64_seeds_in_every_expansion(self) -> None:
        seeds = _seeds()
        self.assertEqual(len(seeds), 64)
        for kind, lo, hi in seeds:
            for name in EXPANSIONS:
                if kind == "equal" and name == "greedy_egyptian":
                    # On an exact rational the greedy denominators square at each term, so 24 terms
                    # of a fraction of 32,768 bits would need millions of bits, in 4.1.0 as here.
                    continue
                with self.subTest(kind=kind, expansion=name):
                    cert = certify_rational_interval(name, lo, hi, max_terms=24)
                    self.assert_certificate(cert, lo, hi)
                    if name == "continued_fraction":
                        self.assertEqual(list(cert.terms), _cf_prefix(lo, hi, 24))
                        self.assertEqual(len(cert.terms), 24)

    def test_term_counts_around_the_short_interval(self) -> None:
        """n = 0, 1, 24 and 128 may take the short interval; 129 and None never do."""
        seeds = _seeds()[::8]
        for kind, lo, hi in seeds:
            for n in TERM_COUNTS:
                with self.subTest(kind=kind, n=n):
                    cert = certify_rational_interval("continued_fraction", lo, hi, max_terms=n)
                    self.assertEqual(list(cert.terms), _cf_prefix(lo, hi, n))
                    self.assertEqual(verify_certificate(cert).status, "OK")

    def test_rational_boundaries(self) -> None:
        """Endpoints on or next to rationals with short continued fractions, where the outer
        interval holds fewer than ``n`` terms and the interval itself is certified."""
        big = 1 << 32768
        r = Fraction(355, 113)
        cases = [
            (Fraction(big + 1, big), Fraction(big + 1, big)),  # [1; 2**32768], a point
            (Fraction(1, 2), Fraction(big // 2 + 1, big)),  # [0; 2] against [0; 1, 1, ...]
            (Fraction(big // 2 - 1, big), Fraction(1, 2)),
            (r - Fraction(1, big), r + Fraction(1, big)),
            (r, r + Fraction(1, big)),
            (r - Fraction(1, big), r),
            (r, r),
            (Fraction(0), Fraction(1, big)),
            (Fraction(0), Fraction(0)),
            (Fraction(7), Fraction(7)),
            (Fraction(7), Fraction(7 * big + 1, big)),
            (Fraction(3, 7), Fraction(1, 2)),
        ]
        for lo, hi in cases:
            for n in (1, 2, 3, 24, 128, None):
                with self.subTest(lo=float(lo), hi=float(hi), n=n):
                    cert = certify_rational_interval("continued_fraction", lo, hi, max_terms=n)
                    self.assertEqual(list(cert.terms), _cf_prefix(lo, hi, n))
                    self.assertEqual(verify_certificate(cert).status, "OK")

    def test_aligned_denominators(self) -> None:
        """Dyadic denominators of either order, integers, zero and mixed denominators."""
        cases = [
            (Fraction(3, 1 << 40), Fraction(5, 1 << 9)),
            (Fraction(3, 1 << 9), Fraction(3 * (1 << 31) + 5, 1 << 40)),
            (Fraction(0), Fraction(7, 1 << 70)),
            (Fraction(2), Fraction(9, 4)),
            (Fraction(1, 1 << 64), Fraction(1, 3)),
            (Fraction(1, 6), Fraction(1, 4)),
            (Fraction(5, 1 << 4000), Fraction(5, 1 << 4000)),
        ]
        for lo, hi in cases:
            for name in ("continued_fraction", "engel"):
                with self.subTest(lo=lo, hi=hi, expansion=name):
                    self.assert_certificate(certify_rational_interval(name, lo, hi, max_terms=8), lo, hi)
        self.assertEqual(certify_rational_interval("engel", 1, 2).den, "1")

    def test_errors_as_in_4_1_0(self) -> None:
        cases: list[tuple[object, object, type[Exception], str]] = [
            (Fraction(-1, 2), Fraction(1, 2), ValueError, "lo must be non-negative, got -1/2"),
            (Fraction(-1, 1 << 80), 0, ValueError, f"lo must be non-negative, got -1/{1 << 80}"),
            (Fraction(1, 2), Fraction(1, 3), ValueError, "hi must be >= lo, got lo=1/2, hi=1/3"),
            (Fraction(3, 1 << 9), Fraction(5, 1 << 40), ValueError, f"hi must be >= lo, got lo=3/512, hi=5/{1 << 40}"),
            (True, 1, TypeError, "lo must be Fraction or int, got bool"),
            (0, 0.5, TypeError, "hi must be Fraction or int, got float"),
        ]
        for lo, hi, error, message in cases:
            with self.subTest(lo=lo, hi=hi):
                with self.assertRaises(error) as caught:
                    certify_rational_interval("engel", lo, hi)  # type: ignore[arg-type]
                self.assertEqual(str(caught.exception), message)

    def test_long_endpoints_are_compared_as_integers(self) -> None:
        """An order between two fractions multiplies each numerator by the other denominator. The
        certification of an interval, and each step of ``certify_algebraic``, compares integers
        over one denominator or tests equality instead (#517): no two fractions of more than 200
        bits are ordered."""
        ordered: list[int] = []

        def spy(name: str) -> object:
            real = getattr(Fraction, name)

            def compare(a: Fraction, b: object) -> object:
                ordered.append(min(a.denominator.bit_length(), getattr(b, "denominator", 1).bit_length()))
                return real(a, b)

            return compare

        lo, hi = Fraction(1, 3) + Fraction(1, 1 << 2000), Fraction(1, 3) + Fraction(1, 1 << 1999)
        orders = {name: spy(name) for name in ("__lt__", "__le__", "__gt__", "__ge__")}
        with mock.patch.multiple(Fraction, **orders):
            self.assertLess(Fraction(1, 3), Fraction(1, 2))
            self.assertEqual(ordered, [2])
            ordered.clear()
            for name in EXPANSIONS:
                certify_rational_interval(name, lo, hi, max_terms=8)
            with self.assertRaisesRegex(ValueError, "hi must be >= lo"):
                certify_rational_interval("engel", hi, lo)
            self.assertEqual(ordered, [])
            for forced in (False, True):
                with _backend.force_stdlib() if forced else contextlib.nullcontext():
                    root = certify_algebraic([-2, 0, 0, 1], target_terms=300)
                self.assertGreaterEqual(len(root.terms), 300)
        self.assertGreater(root.lo.denominator.bit_length(), 900)
        self.assertLessEqual(max(ordered, default=0), 200)

    def test_low_interpreter_limit(self) -> None:
        seeds = _seeds()[::4]
        expected = [certify_rational_interval("continued_fraction", lo, hi, max_terms=24) for _, lo, hi in seeds]
        old = sys.get_int_max_str_digits()
        sys.set_int_max_str_digits(640)
        try:
            got = [certify_rational_interval("continued_fraction", lo, hi, max_terms=24) for _, lo, hi in seeds]
        finally:
            sys.set_int_max_str_digits(old)
        self.assertEqual(got, expected)


class EndpointTextTests(unittest.TestCase):
    """The helpers of #435 against ``int_to_digits`` and the oracle."""

    def test_texts_of_close_and_distant_endpoints(self) -> None:
        rng = random.Random(4350)
        lows = [0, 1, 9, 10**18 - 1, 10**19 - 1, 10**19, 10**40 - 5, 10**40 - 10**19, rng.getrandbits(4000)]
        lows += [10**k - 1 for k in (19, 20, 38, 2000)] + [rng.getrandbits(32768) for _ in range(3)]
        steps = [0, 1, 2, 20, 10**18 - 1, 10**18, 10**19 + 7, 1 << 4000]
        for lo in lows:
            for step in steps:
                with self.subTest(lo_bits=lo.bit_length(), step_bits=step.bit_length()):
                    den = (lo + step) * 3 + 1
                    texts = certificate._rational_endpoint_texts(lo, lo + step, den)
                    self.assertEqual(texts, (int_to_digits(lo), int_to_digits(lo + step), int_to_digits(den)))
                    self.assertEqual(tuple(map(_int_of, texts)), (lo, lo + step, den))
                    if step < 10**18:
                        self.assertEqual(certificate._add_to_decimal_str(int_to_digits(lo), step), texts[1])

    def test_common_denominator(self) -> None:
        pairs = [
            (Fraction(3, 1 << 40), Fraction(5, 1 << 9)),
            (Fraction(3, 1 << 9), Fraction(5, 1 << 40)),
            (Fraction(0), Fraction(7, 1 << 70)),
            (Fraction(2), Fraction(9, 4)),
            (Fraction(1, 1 << 64), Fraction(1, 3)),
            (Fraction(1, 6), Fraction(1, 4)),
            (Fraction(-3, 8), Fraction(1, 2)),
        ]
        for lo, hi in pairs:
            with self.subTest(lo=lo, hi=hi):
                den = math.lcm(lo.denominator, hi.denominator)
                expected = (lo.numerator * (den // lo.denominator), hi.numerator * (den // hi.denominator), den)
                self.assertEqual(certificate._common_denominator(lo, hi), expected)

    def test_the_short_interval_answers_or_hands_over(self) -> None:
        """One call on about 6 n + 64 bits when it certifies all n terms; a second call on the
        interval itself when it does not; none when n is above 128 or the interval is short."""
        big = 1 << 32768
        rng = random.Random(4351)
        num = rng.randrange(big // 8, big)
        cases = [
            ((num, num + 1, big, 24), 1),
            ((num, num + 1, big, 128), 1),
            ((num, num + 1, big, 129), 1),
            ((big + 1, big + 1, big, 24), 2),  # [1; 2**32768]: the short interval holds one term
            ((num, num + 1, 1 << 400, 24), 1),  # too short for the attempt
            ((-num, num, big, 24), 1),  # a negative endpoint: no attempt
        ]
        real = certificate._certify_rec_cf
        for (lo, hi, den, n), calls in cases:
            with self.subTest(den_bits=den.bit_length(), n=n, lo_sign=lo > 0):
                with mock.patch.object(certificate, "_certify_rec_cf", wraps=real) as spy:
                    got = certificate._certify_cf_interval(lo, hi, den, n)
                self.assertEqual(got, real(lo, den, hi, den, n))
                self.assertEqual(spy.call_count, calls)
                if calls == 2 or (n <= 128 and den.bit_length() > 2 * (6 * n + 64) and lo >= 0):
                    self.assertLessEqual(spy.call_args_list[0].args[1].bit_length(), 6 * n + 65)


if __name__ == "__main__":
    unittest.main()
