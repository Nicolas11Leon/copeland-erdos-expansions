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


@unittest.skipUnless(_backend.HAS_RUST, "ceexp-core is not installed")
class TestNativeKernels(unittest.TestCase):
    def assert_same(self, fn: Callable[..., Any], *args: Any) -> None:
        fast, reference = _rust_and_reference(fn, *args)
        self.assertIs(type(fast), type(reference), f"{fn.__name__}{args}")
        self.assertEqual(fast, reference, f"{fn.__name__}{args}")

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


if __name__ == "__main__":
    unittest.main()
