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

from ceexp import _backend, constant

try:
    from hypothesis import given, settings, strategies as st

    HAS_HYPOTHESIS = True
except ImportError:  # pragma: no cover - optional dev dependency
    HAS_HYPOTHESIS = False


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


if __name__ == "__main__":
    unittest.main()
