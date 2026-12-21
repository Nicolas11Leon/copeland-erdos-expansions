"""Differential tests: the Rust kernels of ``ceexp-core`` against the pure-Python reference.

Every case runs the same public function with ``force_backend("rust")`` and with
``force_stdlib()`` and requires identical results (same type, same value). The module
is skipped when ``ceexp-core`` is not installed; the ``rust-native`` CI job installs it
and runs the whole suite with ``CEEXP_BACKEND=rust``.
"""

from __future__ import annotations

import hashlib
import random
import unittest
from collections.abc import Callable
from typing import Any

from ceexp import _backend, certificate, constant

try:
    from hypothesis import given, settings, strategies as st

    HAS_HYPOTHESIS = True
except ImportError:  # pragma: no cover - optional dev dependency
    HAS_HYPOTHESIS = False


class _Subint(int):
    """An int subclass whose str is not that of its value."""

    def __str__(self) -> str:
        return f"subint {int(self)}"


def _rust_and_reference(fn: Callable[..., Any], *args: Any) -> tuple[Any, Any]:
    with _backend.force_backend("rust"):
        fast = fn(*args)
    with _backend.force_stdlib():
        reference = fn(*args)
    return fast, reference


def _outcome(fn: Callable[..., Any], *args: Any) -> tuple[Any, ...]:
    """``("ok", value)`` or ``("error", exception type, message)``."""
    try:
        return ("ok", fn(*args))
    except Exception as exc:  # type and message are what is compared
        return ("error", type(exc), str(exc))


# The terms that decode_ceexp_terms decodes at a time with the GIL released (DECODE_RUN in
# rust/ceexp_py/src/lib.rs).
DECODE_RUN = 1 << 16


@unittest.skipUnless(_backend.HAS_RUST, "ceexp-core is not installed")
class TestNativeKernels(unittest.TestCase):
    def assert_same(self, fn: Callable[..., Any], *args: Any) -> None:
        fast, reference = _rust_and_reference(fn, *args)
        self.assertIs(type(fast), type(reference), f"{fn.__name__}{args}")
        self.assertEqual(fast, reference, f"{fn.__name__}{args}")

    def assert_same_outcome(self, fn: Callable[..., Any], *args: Any) -> tuple[Any, ...]:
        """The same value, or the same exception and message, on both sides; the outcome."""
        with _backend.force_backend("rust"):
            fast = _outcome(fn, *args)
        with _backend.force_stdlib():
            reference = _outcome(fn, *args)
        self.assertEqual(fast, reference)
        if fast[0] == "ok":
            self.assertIs(type(fast[1]), type(reference[1]))
        return reference

    def test_the_native_kernels_are_the_ones_called(self) -> None:
        with _backend.force_backend("rust"):
            native = _backend.native()
            self.assertIsNotNone(native)
            self.assertEqual(native.CONTRACT_VERSION, _backend.NATIVE_CONTRACT)
            self.assertEqual(constant.copeland_erdos_digits(30), native.copeland_erdos_digits(30))

    def test_primes_up_to(self) -> None:
        limits = [*range(400), 961, 1_024, 65_521, 65_536, 999_983, 1_000_000, 3_000_017]
        for limit in limits:
            self.assert_same(constant.primes_up_to, limit)
            self.assert_same(constant.primes_up_to_buffer, limit)

    def test_first_primes(self) -> None:
        for count in (0, 1, 5, 6, 7, 100, 10_000, 100_000):
            self.assert_same(constant.first_primes, count)

    def test_concatenation_digits_in_many_bases(self) -> None:
        rng = random.Random(20261211)
        bases = [2, 3, 7, 10, 16, 36, 255, 256, *rng.sample(range(2, 257), 8)]
        for base in bases:
            for n in (1, 2, 63, 64, 65, 129, 1_000, 30_000):
                self.assert_same(constant.concatenation_digits, n, base)

    def test_copeland_erdos_digits(self) -> None:
        for n in (1, 2, 3, 4, 5, 63, 64, 65, 1_000, 100_000):
            self.assert_same(constant.copeland_erdos_digits, n)

    def test_champernowne_digits(self) -> None:
        for base in (2, 3, 10, 16, 256):
            for n in (1, 9, 10, 11, 189, 190, 191, 10_000):
                self.assert_same(constant.champernowne_digits, n, base)

    def test_million_digit_outputs_have_identical_digests(self) -> None:
        n = 1_000_000
        fast, reference = _rust_and_reference(constant.copeland_erdos_digits, n)
        self.assertEqual(
            hashlib.sha256(fast.encode("ascii")).hexdigest(),
            hashlib.sha256(reference.encode("ascii")).hexdigest(),
        )
        for base in (2, 10):
            fast, reference = _rust_and_reference(constant.concatenation_digits, n, base)
            self.assertEqual(
                hashlib.sha256(bytes(fast)).hexdigest(), hashlib.sha256(bytes(reference)).hexdigest()
            )

    def test_arguments_outside_the_native_domain_keep_python_behaviour(self) -> None:
        self.assert_same(constant.concatenation_digits, 500, 257)
        self.assert_same(constant.champernowne_digits, 500, 1_000)
        self.assert_same(constant.concatenation_digits, True)
        self.assert_same(constant.copeland_erdos_digits, -5)
        self.assert_same(constant.primes_up_to, -7)
        failures: list[tuple[Callable[..., Any], tuple[Any, ...], type[Exception]]] = [
            (constant.concatenation_digits, (5, 1), ValueError),
            (constant.champernowne_digits, (5, 1), ValueError),
            (constant.champernowne_digits, (0, 0), ValueError),
            (constant.primes_up_to, (10.5,), TypeError),
            (constant.copeland_erdos_digits, (2.5,), TypeError),
        ]
        for fn, args, error in failures:
            for backend in ("rust", "stdlib"):
                with self.subTest(fn=fn.__name__, args=args, backend=backend):
                    with _backend.force_backend(backend), self.assertRaises(error):
                        fn(*args)

    def test_terms_sha256(self) -> None:
        rng = random.Random(353)
        mixed = (rng.choice((rng.randrange(10), rng.randrange(2**70), -rng.randrange(2**130))) for _ in range(3_000))
        cases: list[tuple[int, ...] | list[int]] = [
            (),
            (0,),
            (1, 2, 3),
            (-5, 0, 7),
            (2**63 - 1, 2**63, -(2**63), -(2**63) - 1, 2**64, -(2**200) - 1, 10**5_000 + 7),
            tuple(rng.randrange(-(10**6), 10**6) for _ in range(5_000)),
            tuple(mixed),
            tuple(range((1 << 16) + 3)),  # more than one block of terms_ascii
            [1, 22, 333],
            (True, False, 2),  # str(True) is not str(1): the Python join
            (1, _Subint(5), 3),
        ]
        for terms in cases:  # not assert_same: its message would print 10**5_000
            with self.subTest(terms=terms[:4]):
                fast, reference = _rust_and_reference(certificate._compute_terms_sha256, terms)
                self.assertEqual(fast, reference)
                # With gmpy2, auto leaves the terms past 300 digits to _canonical_int_str.
                with _backend.force_backend("auto"):
                    self.assertEqual(certificate._compute_terms_sha256(terms), reference)

    def test_terms_ascii(self) -> None:
        with _backend.force_backend("rust"):
            native = _backend.native()
        terms = (0, -1, 12, 2**64, -(10**40), 10**5_000, 7)
        text = ",".join(map(certificate._canonical_int_str, terms)).encode()
        whole, mark = _backend.U64_MAX, lambda term: "L"
        self.assertEqual(native.terms_ascii(terms, 0, len(terms), whole, mark), text)
        self.assertEqual(native.terms_ascii(list(terms), 0, 99, whole, mark), text)
        self.assertEqual(native.terms_ascii(terms, 2, 4, whole, mark), b"12,18446744073709551616")
        self.assertEqual(native.terms_ascii(terms, 7, 9, whole, mark), b"")
        # large writes the terms with more than 2,100 bits and max_bits: 10**5_000 has
        # 16,610; str writes 2**64 and -(10**40), whatever max_bits.
        marked = text.replace(certificate._canonical_int_str(10**5_000).encode(), b"L")
        self.assertEqual(native.terms_ascii(terms, 0, 7, 0, mark), marked)
        self.assertEqual(native.terms_ascii(terms, 5, 7, 16_609, mark), b"L,7")
        self.assertEqual(native.terms_ascii(terms, 5, 6, 16_610, mark), text.split(b",")[5])
        for wide in (10**300, -(10**400), 2**2_100 - 1):
            self.assertEqual(native.terms_ascii((wide,), 0, 1, 0, mark), str(wide).encode())
        self.assertEqual(native.terms_ascii((2**2_100, 3), 0, 2, 0, mark), b"L,3")

        def refuse(term: int) -> str:
            raise MemoryError

        with self.assertRaises(MemoryError):
            native.terms_ascii((2**2_100,), 0, 1, 0, refuse)
        self.assertIsNone(native.terms_ascii((1, True), 0, 2, whole, mark))
        self.assertIsNone(native.terms_ascii([_Subint(4)], 0, 1, whole, mark))
        with self.assertRaises(TypeError):
            native.terms_ascii(range(3), 0, 3, whole, mark)

    def test_ceexp_codecs(self) -> None:
        # The bytes and terms of _encode_ceexp_terms and _decode_ceexp_terms (contract
        # version 13) on both sides. The huge terms come last: a failure message prints the
        # first terms only.
        rng = random.Random(356)
        huge = 10**5_000 + 7
        cases: list[tuple[str, tuple[int, ...] | list[int]]] = [
            ("elias_gamma_luroth", ()),
            ("elias_gamma_luroth", (2, 3, 2, 5, 17, 1024, 2**63, 2**64 + 1, huge)),
            ("elias_gamma_luroth", tuple(rng.choice((2, 3, 4, rng.randrange(2, 2**70))) for _ in range(3_000))),
            ("elias_gamma_cf", ()),
            ("elias_gamma_cf", (0,)),
            ("elias_gamma_cf", (-3, 1, 2, 1, 1, 4, 257, 2**64, huge)),
            ("elias_gamma_cf", (-(2**70),) + tuple(rng.randrange(1, 50) for _ in range(DECODE_RUN + 3))),
            ("varlen_zigzag", (0, -1, 1, 119, -120, 120, 2**63 - 1, -(2**63), 2**103, 2**111, 2**119, -(2**119), huge, -huge)),
            ("varlen_zigzag", tuple(rng.randrange(-(2**200), 2**200) for _ in range(2_000))),
            ("varlen_zigzag", [5, -6, 7]),
        ]
        for codec, terms in cases:
            with self.subTest(codec=codec, count=len(terms), first=terms[:3]):
                body, reference = _rust_and_reference(certificate._encode_ceexp_terms, terms, codec)
                self.assertIs(type(body), bytes)
                self.assertEqual(body, reference)
                for view in (body, memoryview(body), memoryview(b"xy" + body + b"z")[2:-1]):
                    decoded, expected = _rust_and_reference(certificate._decode_ceexp_terms, view, len(terms), codec)
                    self.assertEqual(decoded, expected)
                    self.assertEqual(decoded, list(terms))

        # Python decides where the bridge refuses: the same exception and message, or the
        # same value when the Python code takes what the bridge does not (bools, subclasses).
        refusals: list[tuple[str, tuple[int, ...] | list[int]]] = [
            ("elias_gamma_luroth", (2, 1)),
            ("elias_gamma_luroth", (True, 3)),
            ("elias_gamma_cf", (5, 0)),
            ("elias_gamma_cf", (5, 1, -2)),
            ("varlen_zigzag", (1, True, 2)),
            ("varlen_zigzag", [_Subint(4), 3]),
            ("lzma", (1, 2)),
        ]
        for codec, terms in refusals:
            with self.subTest(codec=codec, terms=terms):
                self.assert_same_outcome(certificate._encode_ceexp_terms, terms, codec)
        with _backend.force_stdlib():
            luroth = certificate._encode_ceexp_terms((2, 3, 5), "elias_gamma_luroth")
        bodies: list[tuple[bytes, int, str]] = [
            (b"", 1, "elias_gamma_cf"),  # truncated
            (b"\x81", 1, "elias_gamma_luroth"),  # a padding bit set
            (luroth + b"\x00", 3, "elias_gamma_luroth"),  # a byte left over
            (luroth, 4, "elias_gamma_luroth"),  # one term too many
            (luroth, 2, "elias_gamma_luroth"),  # one term too few
            (b"\x00", 9, "elias_gamma_cf"),  # more terms than bits
            (b"", -1, "elias_gamma_cf"),
            (b"\xf0\x0a", 1, "varlen_zigzag"),  # a 1-byte payload below 240
            (b"\xff\x01\x0a", 1, "varlen_zigzag"),  # a LEB128 length below 16
            (b"\xf1\x0a\x00", 1, "varlen_zigzag"),  # a leading zero byte
            (b"\xf2\x0a", 1, "varlen_zigzag"),  # a payload cut short
            (b"\x0a", 1, "lzma"),
        ]
        for body, count, codec in bodies:
            with self.subTest(body=body, count=count, codec=codec):
                self.assert_same_outcome(certificate._decode_ceexp_terms, body, count, codec)

    def test_encode_and_decode_ceexp_terms(self) -> None:
        with _backend.force_backend("rust"):
            native = _backend.native()
        # The golden vector of rust/ceexp_core/src/codec.rs and tests/test_ceexp_binary.py.
        terms = (-3, 1, 2, 1, 1, 4, 257)
        golden = bytes.fromhex("3564008080")
        self.assertEqual(native.encode_ceexp_terms(terms, "elias_gamma_cf"), golden)
        self.assertEqual(native.encode_ceexp_terms(list(terms), "elias_gamma_cf"), golden)
        decoded = native.decode_ceexp_terms(golden, len(terms), "elias_gamma_cf")
        self.assertEqual(decoded, list(terms))
        self.assertIs(type(decoded), list)
        self.assertTrue(all(type(t) is int for t in decoded))
        # Bodies of one run, of one run and one term, and of several runs.
        for count in (DECODE_RUN - 1, DECODE_RUN, DECODE_RUN + 1, 2 * DECODE_RUN + 5):
            twos = (2,) * (count - 1) + (2**80,)
            body = native.encode_ceexp_terms(twos, "elias_gamma_luroth")
            self.assertEqual(native.decode_ceexp_terms(body, count, "elias_gamma_luroth"), list(twos))
        # Terms on both sides of the i64 limit, small and large in turn: the bridge reads
        # a term after a large one by its bit length first.
        boundary = (0, -1, 2**63 - 1, 2**63, -(2**63), -(2**63) - 1, 2**64, -(2**64), 10**400, 3, -(10**400), 5)
        with _backend.force_stdlib():
            expected = certificate._encode_ceexp_terms(boundary, "varlen_zigzag")
        self.assertEqual(native.encode_ceexp_terms(boundary, "varlen_zigzag"), expected)
        self.assertEqual(native.decode_ceexp_terms(expected, len(boundary), "varlen_zigzag"), list(boundary))
        # Not exactly an int: None, and ceexp encodes in Python.
        self.assertIsNone(native.encode_ceexp_terms((1, True), "varlen_zigzag"))
        self.assertIsNone(native.encode_ceexp_terms([_Subint(4)], "varlen_zigzag"))
        refused: list[Callable[[], Any]] = [
            lambda: native.encode_ceexp_terms((1,), "elias_gamma_luroth"),
            lambda: native.encode_ceexp_terms((0, 0), "elias_gamma_cf"),
            lambda: native.encode_ceexp_terms((1,), "lzma"),
            lambda: native.decode_ceexp_terms(b"\x81", 1, "elias_gamma_luroth"),
            lambda: native.decode_ceexp_terms(golden + b"\x00", len(terms), "elias_gamma_cf"),
            lambda: native.decode_ceexp_terms(golden, len(terms) + 1, "elias_gamma_cf"),
            lambda: native.decode_ceexp_terms(b"\x00", 9, "elias_gamma_cf"),
            lambda: native.decode_ceexp_terms(b"\x0a", 1, "lzma"),
        ]
        for call in refused:
            with self.assertRaises(ValueError):
                call()
        for call in (
            lambda: native.encode_ceexp_terms(range(3), "varlen_zigzag"),
            lambda: native.decode_ceexp_terms(bytearray(golden), len(terms), "elias_gamma_cf"),
            lambda: native.decode_ceexp_terms(memoryview(golden), len(terms), "elias_gamma_cf"),
        ):
            with self.assertRaises(TypeError):
                call()
        with self.assertRaises(OverflowError):
            native.decode_ceexp_terms(golden, -1, "elias_gamma_cf")

    if HAS_HYPOTHESIS:

        @settings(max_examples=150, deadline=None)
        @given(n=st.integers(min_value=-3, max_value=4_000), base=st.integers(min_value=2, max_value=300))
        def test_concatenation_digits_property(self, n: int, base: int) -> None:
            self.assert_same(constant.concatenation_digits, n, base)

        @settings(max_examples=150, deadline=None)
        @given(n=st.integers(min_value=-3, max_value=4_000), base=st.integers(min_value=2, max_value=300))
        def test_champernowne_digits_property(self, n: int, base: int) -> None:
            self.assert_same(constant.champernowne_digits, n, base)

        @settings(max_examples=150, deadline=None)
        @given(limit=st.integers(min_value=-3, max_value=200_000))
        def test_primes_up_to_property(self, limit: int) -> None:
            self.assert_same(constant.primes_up_to, limit)
            self.assert_same(constant.primes_up_to_buffer, limit)

        @settings(max_examples=150, deadline=None)
        @given(terms=st.lists(st.integers(min_value=-(2**200), max_value=2**200), max_size=80))
        def test_terms_sha256_property(self, terms: list[int]) -> None:
            self.assert_same(certificate._compute_terms_sha256, tuple(terms))
            self.assert_same(certificate._compute_terms_sha256, terms)

        @settings(max_examples=150, deadline=None)
        @given(
            codec=st.sampled_from(certificate.CEEXP_CODECS),
            terms=st.lists(st.integers(min_value=-(2**200), max_value=2**200), max_size=80),
            in_domain=st.booleans(),
            as_list=st.booleans(),
        )
        def test_ceexp_codecs_property(self, codec: str, terms: list[int], in_domain: bool, as_list: bool) -> None:
            if in_domain and codec == "elias_gamma_luroth":
                terms = [abs(t) + 2 for t in terms]
            elif in_domain and codec == "elias_gamma_cf":
                terms = terms[:1] + [abs(t) + 1 for t in terms[1:]]
            outcome = self.assert_same_outcome(certificate._encode_ceexp_terms, terms if as_list else tuple(terms), codec)
            if outcome[0] == "ok":
                decoded = self.assert_same_outcome(certificate._decode_ceexp_terms, outcome[1], len(terms), codec)
                self.assertEqual(decoded, ("ok", terms))


if __name__ == "__main__":
    unittest.main()
