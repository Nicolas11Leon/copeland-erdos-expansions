"""Differential tests: the contract-10 analyzer kernels of ``ceexp-core`` against the Python reference.

Contract version 10 adds Rust twins of the loops of ``ceexp.analyzers``: the residues,
counts and exact sum of ``analyze_modular_thermometer`` and the radicals of
``detect_patterns``. These tests call the kernels directly and compare them with the
Python code run under ``force_stdlib()``: the same values for every argument inside the
native domain, and an exception that ``ceexp`` catches for every argument outside it
(``ceexp`` then runs its Python code; see ``tests/test_native_dispatch.py``). The module
is skipped when ``ceexp-core`` is not installed.
"""

from __future__ import annotations

import functools
import os
import random
import re
import signal
import sys
import unittest
import warnings
from collections.abc import Sequence
from pathlib import Path
from typing import Any

from ceexp import _backend
from ceexp.analyzers import modular_stats as ms
from ceexp.analyzers import pattern_finder as pf

KERNELS = ("modular_thermometer", "pattern_radicals")
REFUSED = (ArithmeticError, MemoryError, TypeError, ValueError)
U64_MAX = (1 << 64) - 1
# The largest prime below 2**64, and two primes below 2**32.
P64 = 18_446_744_073_709_551_557
P32 = 4_294_967_291
Q32 = 4_294_967_279
# Radicals of integers too large for the trial division of the Python reference.
KNOWN_RADICALS = {
    P64: P64,
    P32 * Q32: P32 * Q32,
    P32**2: P32,
    P32**2 * 9: 3 * P32,
    1 << 63: 2,
    U64_MAX: U64_MAX,  # 3 * 5 * 17 * 257 * 641 * 65537 * 6700417
}
STUBS = Path(__file__).resolve().parents[1] / "rust" / "ceexp_py" / "python" / "ceexp_core" / "_native.pyi"


def _native() -> Any:
    with _backend.force_backend("rust"):
        return _backend.native()


@functools.cache
def _ref_rad(n: int) -> int:
    """The radical of ``n`` as ``detect_patterns`` computes it in pure Python."""
    if n in KNOWN_RADICALS:
        return KNOWN_RADICALS[n]
    with _backend.force_stdlib():
        return pf._rad(n)


def _ref_thermometer(seq: Sequence[int], base: int) -> tuple[int, int, int, int]:
    """``(extinctions, fermat_fixed, num, den)`` of the pure-Python thermometer."""
    with _backend.force_stdlib():
        report = ms.analyze_modular_thermometer(seq, base=base)
    return report.extinction_count, report.fermat_fixed_count, report._sum_num, report._sum_den


def _ref_pattern_radicals(seq: Sequence[Any], start: int, count: int) -> tuple[list[int], int]:
    """The window of ``pattern_radicals``: the radicals of the ints in ``[1, 2**64 - 1]``
    from ``start`` on, none for the ints below 1, up to the first other element."""
    end = min(start + count, len(seq))
    radicals: list[int] = []
    index = start
    while index < end:
        a = seq[index]
        if type(a) is not int or a > U64_MAX:
            break
        if a >= 1:
            radicals.append(_ref_rad(a))
        index += 1
    return radicals, index - start


@unittest.skipUnless(_backend.HAS_RUST, "ceexp-core is not installed")
class TestNativeAnalyzers(unittest.TestCase):
    native: Any

    @classmethod
    def setUpClass(cls) -> None:
        cls.native = _native()

    def test_contract_10_functions_exist(self) -> None:
        self.assertEqual(self.native.CONTRACT_VERSION, _backend.NATIVE_CONTRACT)
        for name in KERNELS:
            self.assertTrue(callable(getattr(self.native, name)), name)

    @unittest.skipUnless(STUBS.is_file(), "needs the source tree")
    def test_the_package_exports_every_function_of_the_stubs(self) -> None:
        # ceexp finds the kernels on the package ceexp_core, which imports them one by
        # one from its extension module: a kernel left out runs in Python without a word.
        names = re.findall(r"^(?:def|class) (\w+)", STUBS.read_text(encoding="utf-8"), re.MULTILINE)
        self.assertIn("modular_thermometer", names)
        exported = set(self.native.__all__)
        for name in names:
            self.assertTrue(hasattr(self.native, name), name)
            self.assertIn(name, exported, name)

    def test_thermometer(self) -> None:
        rng = random.Random(10)
        carmichael = [561, 1_105, 1_729, 2_465, 2_821, 6_601, 8_911, 41_041, 825_265]
        samples: list[Sequence[int]] = [
            [1],
            range(1, 3_000),
            tuple(range(2, 400, 3)),
            [2**k for k in range(64)],
            [10**k for k in range(20)],
            carmichael,
            [P64, P32, Q32, P32 * Q32, U64_MAX, U64_MAX - 1, 1 << 63],
            [rng.randrange(1, 1 << 64) for _ in range(500)],
            [rng.randrange(1, 1 << 20) for _ in range(500)],
            range(U64_MAX - 300, U64_MAX + 1),
        ]
        for seq in samples:
            for base in (1, 2, 3, 10, 12, 2**32 + 15, P64, U64_MAX):
                self.assertEqual(self.native.modular_thermometer(seq, base), _ref_thermometer(seq, base), (seq, base))

    def test_long_sums_match_the_python_product_tree(self) -> None:
        # From 1,024 nonzero residues on, the halves of the sum and the products that join
        # them run on the thread pool; the unreduced pair is the same for any tree.
        rng = random.Random(11)
        for seq in (range(1, 20_000), [rng.randrange(3, 1 << 64) | 1 for _ in range(6_000)]):
            got = self.native.modular_thermometer(seq, 10)
            with _backend.force_stdlib():
                pairs = [(pow(10, n, n), n) for n in seq if pow(10, n, n)]
                self.assertEqual(got[2:], ms._pairwise_rational_sum(pairs))
            self.assertEqual(got, _ref_thermometer(seq, 10))

    def test_thermometer_refuses_elements_outside_its_domain(self) -> None:
        for bad in (0, -3, 1 << 64, True, 2.0, "7", None):
            for seq in ([5, 7, bad], (bad,), [*range(1, 2_000), bad]):
                with self.assertRaises(REFUSED, msg=repr((seq[-1], len(seq)))):
                    self.native.modular_thermometer(seq, 2)
        for seq in (range(0, 5), range(-5, 5), range(U64_MAX - 3, U64_MAX + 2)):
            with self.assertRaises(REFUSED, msg=repr(seq)):
                self.native.modular_thermometer(seq, 2)
        for seq in (iter([3, 5]), {3, 5}, _List([3, 5]), range(2**130, 2**130 + 3)):
            with self.assertRaises(REFUSED, msg=repr(seq)):
                self.native.modular_thermometer(seq, 2)
        for base in (-1, 1 << 64, 2.0, "2"):
            with self.assertRaises(REFUSED, msg=repr(base)):
                self.native.modular_thermometer([3, 5], base)
        # The analyzer checks the base and the length first; the kernel matches pow on both.
        self.assertEqual(self.native.modular_thermometer([3, 5], 0), (2, 2, 0, 1))
        self.assertEqual(self.native.modular_thermometer([], 2), (0, 0, 0, 1))

    def test_pattern_radicals(self) -> None:
        rng = random.Random(12)
        seqs: list[Sequence[Any]] = [
            range(1, 3_000),
            range(-40, 40),
            range(40, -40, -3),
            # The Python reference divides by every odd number up to the square root:
            # 2**64 - 2 = 2 * 7**2 * 73 * 127 * 337 * 92737 * 649657 is quick to factor.
            range(U64_MAX - 1, U64_MAX + 5),
            range(2**100, 2**100 + 5),
            [0, -1, -(2**70), *range(1, 50), 2**64, *range(60, 90)],
            [*range(200, 260), True, 7, 2.0, 9, "x", 11, None, 13],
            [*KNOWN_RADICALS, -(2**63) - 1, -(2**63), 2**63 - 1],
            tuple(rng.randrange(-(2**20), 2**20) for _ in range(500)),
            [],
        ]
        for seq in seqs:
            for start, count in ((0, len(seq)), (0, 7), (3, 10), (len(seq) // 2, sys.maxsize), (len(seq), 5), (0, 0)):
                self.assertEqual(
                    self.native.pattern_radicals(seq, start, count),
                    _ref_pattern_radicals(seq, start, count),
                    (seq, start, count),
                )

    def test_pattern_radicals_refuse_what_they_cannot_read(self) -> None:
        for seq in (iter([3, 5]), {3, 5}, _List([3, 5]), "35", range(2**130, 2**130 + 3)):
            with self.assertRaises(REFUSED, msg=repr(seq)):
                self.native.pattern_radicals(seq, 0, 2)
        for start, count in ((-1, 2), (0, -1), (2**64, 1)):
            with self.assertRaises(REFUSED, msg=repr((start, count))):
                self.native.pattern_radicals([3, 5], start, count)

    @unittest.skipUnless(hasattr(os, "fork"), "needs os.fork")
    def test_long_batches_in_a_forked_child(self) -> None:
        # A child forked after the parent built the thread pool has none of its threads:
        # it computes its long batches and sums on its own thread, with the same values.
        seq = range(1, 5_000)
        calls = (
            lambda: self.native.modular_thermometer(seq, 10),
            lambda: self.native.pattern_radicals(seq, 0, 4_096),
        )
        expected = [call() for call in calls]
        with warnings.catch_warnings():
            # Python 3.12+ warns that forking a process with threads may deadlock.
            warnings.simplefilter("ignore", DeprecationWarning)
            pid = os.fork()
        if pid == 0:  # pragma: no cover - the child reports through its exit code
            signal.alarm(60)
            same = [call() for call in calls] == expected
            os._exit(0 if same else 1)
        _, status = os.waitpid(pid, 0)
        self.assertEqual(os.waitstatus_to_exitcode(status), 0)


class _List(list):  # type: ignore[type-arg]
    """A list subclass, whose items could come from Python code."""


if __name__ == "__main__":
    unittest.main()
