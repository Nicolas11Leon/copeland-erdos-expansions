"""Differential tests: the contract-9 operator kernels of ``ceexp-core`` against the Python reference.

Contract version 9 adds Rust twins of ``ceexp.operators``: radicals, modular power
residues and digits in a base, windows of them over a list, tuple or range, and the
zero-padded concatenations, the staircase and the radical embedding. These tests call the
kernels directly and compare them with the Python operators run under ``force_stdlib()``:
the same values for every argument inside the native domain, and an exception that
``ceexp`` catches for every argument outside it (``ceexp`` then runs its Python code; see
``tests/test_native_dispatch.py``). The module is skipped when ``ceexp-core`` is not
installed.
"""

from __future__ import annotations

import functools
import math
import os
import random
import signal
import unittest
import warnings
from collections.abc import Callable, Sequence
from typing import Any

from ceexp import _backend
from ceexp import operators as op

KERNELS = (
    "rad",
    "rad_lcm",
    "power_residue",
    "format_in_base",
    "rad_window",
    "rad_lcm_window",
    "power_residue_window",
    "pad_const_digits",
    "pad_linear_digits",
    "cross_pad_digits",
    "hex_combine_digits",
    "staircase_digits",
    "radical_embed_digits",
)
REFUSED = (ArithmeticError, MemoryError, TypeError, ValueError)
U64_MAX = (1 << 64) - 1
# The largest prime below 2**64, and two primes below 2**32.
P64 = 18_446_744_073_709_551_557
P32 = 4_294_967_291
Q32 = 4_294_967_279
# Elements outside [0, 2**64 - 1] or not exactly int, which no kernel takes; with zero,
# which the padded concatenations take (a term, or a count of zeros) and the radicals,
# residues and staircase do not.
NOT_U64: tuple[object, ...] = (-3, 1 << 64, True, 2.0, "7", None)
UNSUPPORTED: tuple[object, ...] = (0, *NOT_U64)


def _native() -> Any:
    with _backend.force_backend("rust"):
        return _backend.native()


def _ref(fn: Callable[..., Any], *args: Any, **kwargs: Any) -> Any:
    """``fn(*args, **kwargs)`` on the pure-Python reference."""
    with _backend.force_stdlib():
        return fn(*args, **kwargs)


@functools.cache
def _ref_rad(n: int) -> int:
    """``rad(n)`` on the pure-Python reference, which divides by every odd number up to
    the square root: keep ``n`` below about 2**40."""
    return int(_ref(op.rad, n))


def _ref_rad_lcm(a: int, b: int) -> int:
    """``rad(a * b)`` as ``lcm(rad(a), rad(b))``: the product may be too large to factor."""
    return math.lcm(_ref_rad(a), _ref_rad(b))


def _ref_window(term: Callable[..., Any], seqs: Sequence[Sequence[Any]], start: int, count: int) -> list[Any]:
    """The terms of a window: ``term`` of the elements from ``start`` on, in parallel."""
    length = min(len(seq) for seq in seqs)
    return [_ref(term, *(seq[i] for seq in seqs)) for i in range(start, min(start + count, length))]


@unittest.skipUnless(_backend.HAS_RUST, "ceexp-core is not installed")
class TestNativeOperators(unittest.TestCase):
    native: Any

    @classmethod
    def setUpClass(cls) -> None:
        cls.native = _native()

    def test_contract_9_functions_exist(self) -> None:
        self.assertEqual(self.native.CONTRACT_VERSION, _backend.NATIVE_CONTRACT)
        for name in KERNELS:
            self.assertTrue(callable(getattr(self.native, name)), name)

    def test_radicals(self) -> None:
        rng = random.Random(9)
        # Python divides by every odd number up to the square root: keep it below 2**32.
        values = list(range(1, 3_000)) + [
            rng.randrange(1 << (bits - 1), 1 << bits) for bits in range(2, 33) for _ in range(20)
        ]
        for n in values:
            self.assertEqual(self.native.rad(n), _ref(op.rad, n), n)
        # Past 2**32, against known factorizations.
        known = [
            (U64_MAX, U64_MAX),  # 3 * 5 * 17 * 257 * 641 * 65537 * 6700417
            (1 << 63, 2),
            (P64, P64),
            (P32 * Q32, P32 * Q32),
            (P32 * P32, P32),
            ((2**31 - 1) ** 2 * 3, (2**31 - 1) * 3),
            (3**40, 3),
            (1_000_003**3, 1_000_003),
            (999_983 * 1_000_003 * 65_537, 999_983 * 1_000_003 * 65_537),
        ]
        for n, radical in known:
            self.assertEqual(self.native.rad(n), radical, n)

    def test_radicals_of_products(self) -> None:
        rng = random.Random(10)
        for _ in range(500):
            a, b = rng.randrange(1, 1 << 16), rng.randrange(1, 1 << 16)
            self.assertEqual(self.native.rad_lcm(a, b), _ref(op.rad, a * b), (a, b))
        self.assertEqual(self.native.rad_lcm(U64_MAX, U64_MAX), U64_MAX)
        self.assertEqual(self.native.rad_lcm(U64_MAX, 2), 2 * U64_MAX)
        self.assertEqual(self.native.rad_lcm(P64, P32 * P32), P64 * P32)
        self.assertEqual(self.native.rad_lcm(1 << 63, 3**40), 6)

    def test_power_residues(self) -> None:
        rng = random.Random(11)
        values = list(range(1, 1_500)) + [rng.randrange(1, 1 << bits) for bits in range(2, 65) for _ in range(30)]
        values += [U64_MAX, P64, 1 << 32, (1 << 32) - 1, (1 << 32) + 1]
        for n in values:
            for base in (1, 2, 3, 10, 255, n, n + 1, U64_MAX):
                if base <= U64_MAX:
                    self.assertEqual(self.native.power_residue(n, base), pow(base, n, n), (n, base))

    def test_digits_in_a_base(self) -> None:
        rng = random.Random(12)
        for base in range(2, 37):
            values = [0, 1, base - 1, base, base**4 - 1, base**4, U64_MAX, U64_MAX + 1]
            values += [rng.getrandbits(bits) for bits in (1, 7, 31, 63, 64, 65, 200, 3_000)]
            for n in values:
                self.assertEqual(self.native.format_in_base(n, base), _ref(op.format_in_base, n, base), (n, base))

    def test_windows(self) -> None:
        seqs: list[Sequence[int]] = [
            list(range(1, 300)),
            tuple(range(1, 300)),
            range(1, 300),
            range(2**33 + 1, 2**33 + 3_000, 11),
            range(5_000, 1, -3),
        ]
        spans = [(0, 64), (5, 1), (100, 128), (250, 64), (299, 5), (300, 5), (0, 0)]
        for seq in seqs:
            for start, count in spans:
                self.assertEqual(
                    self.native.rad_window(seq, start, count),
                    _ref_window(_ref_rad, [seq], start, count),
                    (seq, start, count),
                )
                self.assertEqual(
                    self.native.power_residue_window(seq, start, count, 10),
                    _ref_window(lambda n: pow(10, n, n), [seq], start, count),
                )
                other = seq[::-1]
                self.assertEqual(
                    self.native.rad_lcm_window(seq, other, start, count),
                    _ref_window(_ref_rad_lcm, [seq, other], start, count),
                )

    def test_windows_stop_before_unsupported_elements(self) -> None:
        for bad in UNSUPPORTED:
            seq = [5, 6, bad, 8]
            self.assertEqual(self.native.rad_window(seq, 0, 4), [5, 6], bad)
            self.assertEqual(self.native.rad_window(tuple(seq), 3, 4), [2], bad)
            self.assertEqual(self.native.power_residue_window(seq, 1, 3, 2), [pow(2, 6, 6)], bad)
            self.assertEqual(self.native.rad_lcm_window([2, 3, 4], [5, bad, 7], 0, 3), [10], bad)
            self.assertEqual(self.native.rad_lcm_window([2, bad, 4], [5, 6, 7], 0, 3), [10], bad)
        # Ranges stop at their first element outside [1, 2**64 - 1].
        self.assertEqual(self.native.rad_window(range(-2, 5), 0, 7), [])
        self.assertEqual(self.native.rad_window(range(-2, 5), 3, 7), [1, 2, 3, 2])
        # 2**64 - 2 = 2 * 7**2 * 73 * 127 * 337 * 92737 * 649657; 2**64 - 1 is square-free.
        self.assertEqual(self.native.rad_window(range(U64_MAX - 1, U64_MAX + 5), 0, 6), [(U64_MAX - 1) // 7, U64_MAX])

    def test_long_windows_run_in_parallel_with_the_same_terms(self) -> None:
        # Windows of 1024 terms or more run on the rayon thread pool (with the default
        # features); the terms are the same, in the same order.
        seq = range(1, 70_001)
        self.assertEqual(self.native.rad_window(seq, 0, 65_536), [_ref_rad(n) for n in range(1, 65_537)])
        self.assertEqual(
            self.native.power_residue_window(list(seq), 1_000, 20_000, 7),
            [pow(7, n, n) for n in range(1_001, 21_001)],
        )
        pairs = list(range(1, 5_001)), list(range(5_001, 10_001))
        self.assertEqual(
            self.native.rad_lcm_window(*pairs, 0, 5_000),
            [_ref_rad_lcm(a, b) for a, b in zip(*pairs, strict=True)],
        )

    @unittest.skipUnless(hasattr(os, "fork"), "needs os.fork")
    def test_long_windows_in_a_forked_child(self) -> None:
        # A child forked after the parent built the thread pool has none of its threads:
        # it computes its long windows on its own thread, with the same terms.
        seq = range(1, 5_000)
        windows = (
            lambda: self.native.rad_window(seq, 0, 4_096),
            lambda: self.native.rad_lcm_window(seq, seq, 0, 4_096),
            lambda: self.native.power_residue_window(seq, 0, 4_096, 10),
        )
        expected = [window() for window in windows]
        with warnings.catch_warnings():
            # Python 3.12+ warns that forking a process with threads may deadlock.
            warnings.simplefilter("ignore", DeprecationWarning)
            pid = os.fork()
        if pid == 0:  # pragma: no cover - the child reports through its exit code
            signal.alarm(60)
            same = [window() for window in windows] == expected
            os._exit(0 if same else 1)
        _, status = os.waitpid(pid, 0)
        self.assertEqual(os.waitstatus_to_exitcode(status), 0)

    def test_padded_concatenations(self) -> None:
        value_lists: list[Sequence[int]] = [
            range(1, 40),
            [0, 7, 255, 4_096, U64_MAX],
            (3, 1, 4, 1, 5, 9, 2, 6),
            [],
        ]
        zeros_lists: list[Sequence[int]] = [(), [0], [1, 2, 3], range(0, 100, 7), [5] * 50]
        cuts = [(None, None), (0, None), (3, None), (None, 0), (None, 1), (None, 17), (5, 12), (100, 10_000)]
        for values in value_lists:
            for base in (2, 7, 10, 16, 36):
                for max_terms, max_digits in cuts:
                    cut = {"max_terms": max_terms, "max_digits": max_digits, "base": base}
                    case = (values, base, max_terms, max_digits)
                    self.assertEqual(
                        self.native.pad_const_digits(values, 0, max_terms, max_digits, base),
                        _ref(op.concat_digits, values, **cut),
                        case,
                    )
                    for zeros in (1, 3):
                        self.assertEqual(
                            self.native.pad_const_digits(values, zeros, max_terms, max_digits, base),
                            _ref(op.pad_const, values, zeros, **cut),
                            case,
                        )
                    for start, step in ((0, 0), (2, 1), (1, 3)):
                        self.assertEqual(
                            self.native.pad_linear_digits(values, start, step, max_terms, max_digits, base),
                            _ref(op.pad_linear, values, start_zeros=start, step=step, **cut),
                            case,
                        )
                    for zeros_seq in zeros_lists:
                        for cap in (None, 0, 2):
                            self.assertEqual(
                                self.native.cross_pad_digits(values, zeros_seq, max_terms, max_digits, cap, base),
                                _ref(op.cross_pad, values, zeros_seq, cap_zeros=cap, **cut),
                                case,
                            )
                    for mods in ([1] * 50, range(0, 60), [3, 2**70, -5, 7] * 10):
                        self.assertEqual(
                            self.native.hex_combine_digits(values, [1, 0, 2] * 20, mods, max_terms, max_digits, 32, base),
                            _ref(op.hex_combine, values, [1, 0, 2] * 20, mods, **cut),
                            case,
                        )

    def test_unsupported_elements_fail_only_when_reached(self) -> None:
        for bad in NOT_U64:
            values = [1, 2, bad]
            with self.assertRaises(REFUSED):
                self.native.pad_const_digits(values, 0, None, None, 10)
            # The loop stops before it formats the element.
            self.assertEqual(self.native.pad_const_digits(values, 0, 2, None, 10), "12")
            self.assertEqual(self.native.pad_const_digits(values, 5, None, 8, 10), "10000020")
            with self.assertRaises(REFUSED):
                self.native.cross_pad_digits([1, 2, 3], [1, bad], None, None, None, 10)
            self.assertEqual(self.native.cross_pad_digits([1, 2, 3], [1, bad], 2, None, None, 10), "102")
            # hex_combine reduces each term as it reads it, which Python may fail to do.
            with self.assertRaises(REFUSED):
                self.native.hex_combine_digits([1, bad], [0], [5, 5], 1, None, None, 10)
            self.assertEqual(self.native.hex_combine_digits([1, 2, bad], [0, 0], [5, 5, 5], 1, 1, None, 10), "1")
        # The staircase takes terms from 1 on.
        for bad in UNSUPPORTED:
            with self.assertRaises(REFUSED):
                self.native.staircase_digits([1, bad, 5], 3, 10)
            self.assertEqual(self.native.staircase_digits([1, bad, 5], 1, 10), "1")

    def test_staircase(self) -> None:
        for seq in (range(1, 300), [1, 9, 10, 99, 100, 12_345, U64_MAX], (7,), []):
            for terms in (0, 1, 5, 32, 1_000):
                for base in (2, 10, 36):
                    self.assertEqual(
                        self.native.staircase_digits(seq, terms, base),
                        _ref(op.staircase_digits, seq, terms=terms, base=base),
                        (seq, terms, base),
                    )

    def test_radical_embedding(self) -> None:
        for n in [*range(1, 600), 2 * 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23, 9_973 * 2, 65_536]:
            for base in (2, 10, 16, 36):
                for min_primes in (0, 1, 5, 40):
                    self.assertEqual(
                        self.native.radical_embed_digits(n, base, min_primes),
                        _ref(op.radical_embed_digits, n, base=base, min_primes=min_primes or None),
                        (n, base, min_primes),
                    )

    def test_refusals_are_exceptions_that_ceexp_catches(self) -> None:
        native = self.native
        calls: list[Callable[[], Any]] = [
            lambda: native.rad(0),
            lambda: native.rad(-1),
            lambda: native.rad(1 << 64),
            lambda: native.rad_lcm(0, 5),
            lambda: native.power_residue(0, 2),
            lambda: native.power_residue(5, 1 << 64),
            lambda: native.format_in_base(-1, 2),
            lambda: native.format_in_base(5, 1),
            lambda: native.format_in_base(5, 37),
            lambda: native.format_in_base(5, 300),
            lambda: native.rad_window("abc", 0, 1),
            lambda: native.rad_window(iter([1, 2]), 0, 1),
            lambda: native.rad_window(range(1 << 70, 1 << 71), 0, 1),
            lambda: native.power_residue_window([1, 2], 0, 2, -1),
            lambda: native.rad_lcm_window([1], {1}, 0, 1),
            lambda: native.pad_const_digits([1], 0, None, None, 37),
            lambda: native.pad_const_digits([1], -1, None, None, 10),
            lambda: native.pad_linear_digits(range(1, 5), 1, 1 << 63, None, None, 10),
            lambda: native.cross_pad_digits([1], (x for x in [1]), None, None, None, 10),
            lambda: native.staircase_digits([1], 1, 1),
            lambda: native.radical_embed_digits(0, 10, 0),
            lambda: native.radical_embed_digits(10, 37, 0),
            # A prime factor past 2**32 needs more than 200 million primes: refused.
            lambda: native.radical_embed_digits(2**61 - 1, 10, 0),
            lambda: native.radical_embed_digits(1, 10, 1 << 40),
        ]
        for call in calls:
            with self.assertRaises(REFUSED):
                call()


if __name__ == "__main__":
    unittest.main()
