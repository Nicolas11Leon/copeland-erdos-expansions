"""Endpoints of digit certificates against integers computed apart (#434).

``certify_expansion``, ``verify_certificate`` and the interval section of ``.ceexp`` v3
derive ``(lo_num, hi_num, den)`` from checked digits with ``_canonical_base_endpoints``: from
the text of the digits in base 10, by linear conversions in the bases 2, 4, 8, 16, 32 and
256 and by divide and conquer in the others, with ``hi_num`` the decimal successor of
``lo_num``. The oracle of this module computes ``v``, ``v + 1`` and ``base**n`` with integers
of its own and reads the texts back into integers, without the conversions of the library.
The texts must also be those of the formula of 4.1.0, ``int_to_digits`` of the three
integers, so the digests of the certificates do not change.
"""

from __future__ import annotations

import dataclasses
import enum
import random
import sys
import unittest
from collections.abc import Iterator, Sequence

from ceexp.certificate import (
    ExpansionCertificate,
    _canonical_base_endpoints,
    _canonical_decimal_endpoints,
    certify_expansion,
    verify_certificate,
)
from ceexp.constant import int_from_base_digits, int_to_digits
from ceexp.expansions import certified_base_interval, engel

EXPANSIONS = ("engel", "pierce", "luroth", "continued_fraction", "greedy_egyptian")
# Bases with a path of their own (2, 4, 8, 16, 32, 256 and 10) and bases by divide and
# conquer, small and large.
BASES = (2, 3, 4, 7, 8, 10, 16, 32, 36, 100, 256, 1000, 65536)
LENGTHS = (0, 1, 2, 19, 64, 65, 400)
# Random digits; half of them leading zeros; every digit base - 1, so that v + 1 = base**n
# and the decimal successor carries through every digit.
PATTERNS = ("random", "leading_zeros", "top")
# Decimal texts across the chunk of 2,000 digits of int_from_digits, the default limit of
# 4,300 digits of int() and the minimum of 640, up to 100,001 digits.
TEXT_LENGTHS = (1, 2, 3, 18, 19, 20, 63, 64, 65, 600, 640, 641, 4299, 4300, 4301, 10_000, 32_768, 65_537, 100_001)
TEXT_PATTERNS = ("random", "nines", "zeros_then_nines", "zeros")


def _value(digits: Sequence[int], base: int) -> int:
    """The integer of ``digits`` in ``base``, by halves: the oracle's own conversion."""
    n = len(digits)
    if n <= 32:
        value = 0
        for d in digits:
            value = value * base + d
        return value
    half = n // 2
    return _value(digits[:half], base) * base ** (n - half) + _value(digits[half:], base)


def _int_of(text: str) -> int:
    """The integer of a decimal text, read by halves of at most 500 digits, under any limit."""
    if len(text) <= 500:
        return int(text)
    half = len(text) // 2
    return _int_of(text[:half]) * 10 ** (len(text) - half) + _int_of(text[half:])


def _canonical(text: str) -> bool:
    return text.isascii() and text.isdigit() and (text == "0" or text[0] != "0")


def _digits(pattern: str, base: int, n: int, rng: random.Random) -> tuple[int, ...]:
    if pattern == "random":
        return tuple(rng.randrange(base) for _ in range(n))
    if pattern == "leading_zeros":
        return (0,) * (n // 2) + tuple(rng.randrange(base) for _ in range(n - n // 2))
    return (base - 1,) * n


def _text(pattern: str, n: int, rng: random.Random) -> str:
    if pattern == "random":
        return "".join(rng.choice("0123456789") for _ in range(n))
    if pattern == "nines":
        return "9" * n
    if pattern == "zeros_then_nines":
        return "0" * (n // 2) + "9" * (n - n // 2)
    return "0" * n


def _endpoints_4_1_0(digits: Sequence[int], base: int) -> tuple[str, str, str]:
    """The texts that 4.1.0 wrote: the three integers converted with ``int_to_digits``."""
    if not digits:
        return ("0", "1", "1")
    value = _value(digits, base)
    return int_to_digits(value), int_to_digits(value + 1), int_to_digits(base ** len(digits))


class _Digit(enum.IntEnum):
    ZERO = 0
    THREE = 3
    SEVEN = 7


class _Index:
    """Not an int, though ``operator.index`` accepts it: refused, as in 4.1.0."""

    def __init__(self, value: int) -> None:
        self.value = value

    def __index__(self) -> int:
        return self.value


class CertificateEndpointsTests(unittest.TestCase):
    def assert_endpoints(self, endpoints: tuple[str, str, str], digits: Sequence[int], base: int) -> None:
        """Canonical texts of ``v``, ``v + 1`` and ``base**n``, by the oracle."""
        value = _value(digits, base)
        self.assertTrue(all(map(_canonical, endpoints)), [t[:24] for t in endpoints])
        self.assertEqual(tuple(map(_int_of, endpoints)), (value, value + 1, base ** len(digits)))

    def test_certificates_of_every_base_length_pattern_and_expansion(self) -> None:
        rng = random.Random(434)
        checked = 0
        for base in BASES:
            for n in LENGTHS:
                for pattern in PATTERNS:
                    digits = _digits(pattern, base, n, rng)
                    expected = _endpoints_4_1_0(digits, base)
                    self.assert_endpoints(expected, digits, base)
                    for name in EXPANSIONS:
                        with self.subTest(base=base, n=n, pattern=pattern, expansion=name):
                            cert = certify_expansion(name, digits, base=base, max_terms=24)
                            self.assertEqual((cert.lo_num, cert.hi_num, cert.den), expected)
                            self.assertEqual(cert.base_digits, digits)
                            self.assertEqual(verify_certificate(cert).status, "OK")
                            self.assertEqual(ExpansionCertificate.from_dict(cert.to_dict()), cert)
                            self.assertEqual(ExpansionCertificate.from_ceexp(cert.to_ceexp()), cert)
                            checked += 1
        self.assertEqual(checked, len(BASES) * len(LENGTHS) * len(PATTERNS) * len(EXPANSIONS))
        self.assertEqual(checked, 1365)

    def test_decimal_texts_and_digit_tuples_to_100001_places(self) -> None:
        """Decimal digits as a text and as a tuple give the same endpoints, which the oracle
        reads back; the tuple also converts to the integer of the text."""
        rng = random.Random(4340)
        checked = 0
        for n in TEXT_LENGTHS:
            for pattern in TEXT_PATTERNS:
                text = _text(pattern, n, rng)
                digits = tuple(map(int, text))
                with self.subTest(n=n, pattern=pattern):
                    endpoints = _canonical_decimal_endpoints(text)
                    self.assertEqual(_canonical_base_endpoints(digits, 10), endpoints)
                    value = _int_of(text)
                    self.assertEqual(int_from_base_digits(digits, 10), value)
                    self.assertTrue(all(map(_canonical, endpoints)))
                    self.assertEqual(tuple(map(_int_of, endpoints)), (value, value + 1, 10**n))
                    checked += 1
        self.assertEqual(checked, 76)

    def test_large_digit_sequences_in_the_other_bases(self) -> None:
        """About 100,000 bits in each base with a path of its own, and in two bases by divide
        and conquer."""
        rng = random.Random(4341)
        for base, n in ((2, 100_001), (4, 50_001), (8, 33_334), (16, 25_001), (32, 20_001), (256, 12_501), (3, 63_093), (1000, 10_034)):
            for pattern in PATTERNS:
                digits = _digits(pattern, base, n, rng)
                with self.subTest(base=base, n=n, pattern=pattern):
                    self.assertEqual(int_from_base_digits(digits, base), _value(digits, base))
                    self.assert_endpoints(_canonical_base_endpoints(digits, base), digits, base)

    def test_low_interpreter_limit(self) -> None:
        """The endpoints do not depend on ``sys.set_int_max_str_digits``, here at its minimum."""
        rng = random.Random(4342)
        cases = [(base, _digits(pattern, base, n, rng)) for base in (10, 3, 16, 256, 1000) for n in (1, 700, 5000) for pattern in PATTERNS]
        expected = [_canonical_base_endpoints(digits, base) for base, digits in cases]
        old = sys.get_int_max_str_digits()
        sys.set_int_max_str_digits(640)
        try:
            got = [_canonical_base_endpoints(digits, base) for base, digits in cases]
            certs = [certify_expansion("continued_fraction", digits, base=base, max_terms=24) for base, digits in cases]
            statuses = [verify_certificate(cert).status for cert in certs]
        finally:
            sys.set_int_max_str_digits(old)
        self.assertEqual(got, expected)
        self.assertEqual([(c.lo_num, c.hi_num, c.den) for c in certs], expected)
        self.assertEqual(statuses, ["OK"] * len(cases))

    def test_invalid_digits_raise_as_in_4_1_0(self) -> None:
        """The first bad entry, in order, raises the error of 4.1.0, from the three entry points."""
        cases: list[tuple[Sequence[object], object, type[Exception], str]] = [
            ((1, True), 10, TypeError, "base_digits must contain integers, got bool"),
            ((1, False, 2), 10, TypeError, "base_digits must contain integers, got bool"),
            ((1.0,), 10, TypeError, "base_digits must contain integers, got float"),
            (("1",), 10, TypeError, "base_digits must contain integers, got str"),
            ((None,), 10, TypeError, "base_digits must contain integers, got NoneType"),
            ((_Index(1),), 10, TypeError, "base_digits must contain integers, got _Index"),
            ((-1,), 10, ValueError, "digit -1 out of range for base 10"),
            ((10,), 10, ValueError, "digit 10 out of range for base 10"),
            ((2,), 2, ValueError, "digit 2 out of range for base 2"),
            ((256,), 256, ValueError, "digit 256 out of range for base 256"),
            ((10**100,), 1000, ValueError, f"digit {10**100} out of range for base 1000"),
            ((0, 1, True, -1), 10, TypeError, "base_digits must contain integers, got bool"),
            ((0, -1, True), 10, ValueError, "digit -1 out of range for base 10"),
            ([3, 1, 4, 1, 5, 10], 10, ValueError, "digit 10 out of range for base 10"),
            ((1,), 1, ValueError, "base must be >= 2, got 1"),
            ((1,), True, ValueError, "base must be >= 2, got True"),
        ]
        for digits, base, error, message in cases:
            with self.subTest(digits=digits, base=base):
                # max_terms bounds the Engel steps, should a bad digit get through.
                for call in (
                    lambda: certify_expansion("engel", digits, base=base, max_terms=4),  # type: ignore[arg-type]
                    lambda: certified_base_interval(engel, digits, base, max_terms=4),  # type: ignore[arg-type]
                    lambda: int_from_base_digits(digits, base),  # type: ignore[arg-type]
                ):
                    with self.assertRaises(error) as caught:
                        call()
                    self.assertEqual(str(caught.exception), message)

    def test_a_one_pass_sequence_stops_at_its_first_bad_entry(self) -> None:
        read: list[int] = []

        def digits() -> Iterator[int]:
            for d in (1, 2, 12, 3):
                read.append(d)
                yield d

        with self.assertRaisesRegex(ValueError, "^digit 12 out of range for base 10$"):
            certify_expansion("engel", digits(), base=10)
        self.assertEqual(read, [1, 2, 12])

    def test_bad_digits_in_a_certificate(self) -> None:
        """``verify_certificate`` and ``to_ceexp`` refuse them with their messages of 4.1.0."""
        cert = certify_expansion("engel", (3, 1, 4), base=10)
        cases = [
            ((3, True, 4), "base_digits must contain integers, got True"),
            ((3, 1, 10), "base_digits out of range for base"),
        ]
        for digits, detail in cases:
            with self.subTest(digits=digits):
                bad = dataclasses.replace(cert, base_digits=digits)
                result = verify_certificate(bad)
                self.assertEqual((result.status, result.detail), ("INTERVAL_MISMATCH", detail))
                with self.assertRaisesRegex(ValueError, "^base_digits entry .* out of range for base 10$"):
                    bad.to_ceexp()
        with self.assertRaisesRegex(ValueError, "^string digits are only supported for base=10"):
            certify_expansion("engel", "12", base=16)
        with self.assertRaises(TypeError):
            int_from_base_digits(iter((1, 2)), 10)  # type: ignore[arg-type]

    def test_special_sequences_give_the_certificate_of_a_tuple(self) -> None:
        """A list, a one-pass iterator, a range, bytes and an IntEnum: the certificate of the tuple."""
        digits = (3, 0, 7, 7, 0, 3)
        expected = certify_expansion("continued_fraction", digits, base=10)
        sequences: list[object] = [
            list(digits),
            iter(digits),
            (d for d in digits),
            tuple(_Digit(d) for d in digits),
            [_Digit(d) for d in digits],
        ]
        for sequence in sequences:
            with self.subTest(kind=type(sequence).__name__):
                cert = certify_expansion("continued_fraction", sequence, base=10)  # type: ignore[arg-type]
                self.assertEqual(cert, expected)
                self.assertEqual(verify_certificate(cert).status, "OK")
        for sequence, base in ((range(5), 10), (bytes((255, 0, 7, 128)), 256)):
            with self.subTest(kind=type(sequence).__name__):
                cert = certify_expansion("engel", sequence, base=base)  # type: ignore[arg-type]
                self.assertEqual(cert, certify_expansion("engel", tuple(sequence), base=base))
                self.assertEqual(cert.base_digits, tuple(sequence))
        for empty in ((), [], iter(())):
            with self.subTest(empty=type(empty).__name__):
                cert = certify_expansion("engel", empty, base=7)  # type: ignore[arg-type]
                self.assertEqual((cert.lo_num, cert.hi_num, cert.den, cert.terms), ("0", "1", "1", ()))


if __name__ == "__main__":
    unittest.main()
