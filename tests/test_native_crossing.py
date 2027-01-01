"""How numbers, sequences and intervals cross between Python and ``ceexp-core`` (#557), and when a kernel gives up the GIL.

Some kernels give back what they receive: an interval rescaled to its own scale, and a recurrence that repeats its initial
values. They show that a number crosses unchanged, whatever its size, its sign and the numbers before it, which decide how the
next one is read. ``BinInterval`` writes its own ``__init__``, so its behaviour as a dataclass has tests here too.
"""

from __future__ import annotations

import copy
import dataclasses
import inspect
import pickle
import sys
import threading
import time
import unittest
from collections import deque
from collections.abc import Callable, Iterator
from fractions import Fraction
from typing import Any

from ceexp import _backend
from ceexp.compute.constants import exp_interval
from ceexp.compute.interval_ops import BinInterval

RUST_ONLY = unittest.skipUnless(_backend.HAS_RUST, "ceexp-core is not installed")

# Next to the sizes where the reading and the writing change: 63 and 64 bits, 127 and 128, whole limbs, and long ones.
SIZES = (0, 1, 31, 62, 63, 64, 65, 126, 127, 128, 129, 191, 192, 193, 256, 1000, 1023, 1024, 65_536)
EDGES = sorted({sign * ((1 << k) + d) for k in SIZES for d in (-1, 0, 1) for sign in (1, -1)})
WIDTHS = (0, 1, 3, (1 << 62) + 1, (1 << 63) - 1, 1 << 63, (1 << 63) + 1, 1 << 64, (1 << 127) - 1, 1 << 128, 1 << 200)


class Sub(int):
    """An ``int`` that subtracts in its own way: a kernel must take its value, never its methods."""

    def __sub__(self, other: int) -> int:
        return 1

    __rsub__ = __sub__


@RUST_ONLY
class TestCrossing(unittest.TestCase):
    def setUp(self) -> None:
        self.native = _backend._NATIVE

    def test_intervals_cross_unchanged(self) -> None:
        for lo in EDGES:
            for width in WIDTHS:
                for scale in (0, 63, 64, 1000):
                    out = self.native.iv_rescale((lo, lo + width, scale), scale)
                    self.assertEqual(out, (lo, lo + width, scale))
                    self.assertEqual([type(v) for v in out], [int, int, int])
            # The two ends as one object, and as two of the same value.
            self.assertEqual(self.native.iv_rescale((lo, lo, 64), 64), (lo, lo, 64))
            self.assertEqual(self.native.iv_neg((lo, lo, 64)), (-lo, -lo, 64))

    def test_integers_cross_unchanged(self) -> None:
        native = self.native
        for n in EDGES:
            for out in (native.div_floor(n, 1), native.div_ceil(n, 1), native.rshift_floor(n, 0)):
                self.assertEqual(out, n)
                self.assertIs(type(out), int)
            self.assertEqual(native.iroot_floor(abs(n), 1), abs(n))
            self.assertEqual(native.div_floor(Sub(n), Sub(-1)), -n)
            if n:
                self.assertEqual(native.div_ceil(n, n), 1)  # a divisor as long as its dividend
                self.assertEqual(native.div_floor(1, n), 1 // n)  # and a longer one
        for args in (("7", 2), (7, "2"), (1 << 200, "2"), (None, None)):
            for call in (native.div_floor, native.div_ceil):
                with self.assertRaises(TypeError):
                    call(*args)
        with self.assertRaisesRegex(TypeError, "'float'"):
            native.iroot_floor(4.0, 2)

    def test_int_subclasses_cross_by_their_value(self) -> None:
        for lo in (5, 1 << 100, -(1 << 300)):
            for hi in (lo, lo + 7, lo + (1 << 80)):
                for ends in ((Sub(lo), Sub(hi)), (lo, Sub(hi)), (Sub(lo), hi)):
                    out = self.native.iv_rescale((*ends, 64), 64)
                    self.assertEqual(out, (lo, hi, 64))
                    self.assertEqual([type(v) for v in out], [int, int, int])
        self.assertEqual(self.native.iv_neg((False, True, 0)), (-1, 0, 0))

    def _echo(self, values: Any) -> list[int]:
        """The numbers of ``values`` as the kernel reads them: the terms of ``a(n) = a(n - k)`` after its ``k`` initial ones."""
        k = len(values)
        out: list[int] = self.native.recurrence_stream([0] * (k - 1) + [1], values).next_batch(k)
        return out

    def test_sequences_cross_unchanged(self) -> None:
        small, wide = [v for v in EDGES if abs(v) < 1 << 63], [v for v in EDGES if abs(v) >= 1 << 63]
        mixed = [v for pair in zip(small, wide) for v in pair]
        runs = small[:5] + wide[:5] + small[5:7] + wide[5:6] + small[7:8] + wide[6:]
        for values in (small, wide, mixed, runs, mixed[::-1], [0], [1 << 63], EDGES):
            for form in (list, tuple, deque):
                out = self._echo(form(values))
                self.assertEqual(out, values)
                self.assertTrue(all(type(v) is int for v in out))
        self.assertEqual(self._echo(range(3, 40, 4)), list(range(3, 40, 4)))
        self.assertEqual(self._echo([True, Sub(1 << 90), 3]), [1, 1 << 90, 3])

    def test_what_is_not_a_sequence_of_integers_is_refused(self) -> None:
        native = self.native
        for values in ("12", None, 5, {1, 2}, iter([1, 2]), [1, "2"], (1 << 70, 2.0), [None], [1, Fraction(2)]):
            for call in (native.cylinder_cf, lambda v: native.poly_gcd(v, [1]), lambda v: native.recurrence_stream([1], v)):
                with self.assertRaises(TypeError):
                    call(values)

    def test_errors_come_in_the_order_of_the_fields(self) -> None:
        for interval, error, message in (
            (("a", 1.5, "b"), TypeError, "'str'"),
            ((1, 1.5, "b"), TypeError, "'float'"),
            ((1 << 200, 1.5, "b"), TypeError, "'float'"),
            ((1, 2, "b"), TypeError, "'str'"),
            ((1, 2, 1 << 70), OverflowError, ""),
            ((2, 1, -1), ValueError, "bits must be non-negative"),
            (((1 << 200) + 1, 1 << 200, 5), ValueError, "invalid interval"),
        ):
            with self.assertRaisesRegex(error, message):
                self.native.iv_neg(interval)
        for interval in ((1, 2), (1, 2, 3, 4), [1, 2, 3], None):
            with self.assertRaises((TypeError, ValueError)):
                self.native.iv_neg(interval)


class TestBinIntervalObject(unittest.TestCase):
    """What ``@dataclass(frozen=True, slots=True)`` gives, with the ``__init__`` that ``BinInterval`` writes itself."""

    def test_construction(self) -> None:
        x = BinInterval(1, 5, 3)
        self.assertEqual((x.lo, x.hi, x.bits), (1, 5, 3))
        self.assertEqual(x, BinInterval(bits=3, hi=5, lo=1))
        self.assertEqual(list(inspect.signature(BinInterval).parameters), ["lo", "hi", "bits"])
        for args in ((), (1,), (1, 2), (1, 2, 3, 4)):
            with self.assertRaises(TypeError):
                BinInterval(*args)
        with self.assertRaisesRegex(ValueError, "^bits must be non-negative$"):
            BinInterval(2, 1, -1)
        with self.assertRaisesRegex(ValueError, "^invalid interval: lo=2 > hi=1$"):
            BinInterval(2, 1, 0)

    def test_dataclass_protocol(self) -> None:
        x = BinInterval(1, 1 << 100, 3)
        self.assertEqual([field.name for field in dataclasses.fields(BinInterval)], ["lo", "hi", "bits"])
        self.assertEqual(dataclasses.astuple(x), (1, 1 << 100, 3))
        self.assertEqual(dataclasses.replace(x, hi=9), BinInterval(1, 9, 3))
        with self.assertRaisesRegex(ValueError, "invalid interval"):
            dataclasses.replace(x, hi=0)
        self.assertEqual(repr(BinInterval(-1, 2, 3)), "BinInterval(lo=-1, hi=2, bits=3)")
        self.assertEqual(hash(x), hash(BinInterval(1, 1 << 100, 3)))
        self.assertEqual(len({x, BinInterval(1, 1 << 100, 3), BinInterval(1, 2, 3)}), 2)
        self.assertNotEqual(x, (1, 1 << 100, 3))
        match x:
            case BinInterval(lo, hi, bits):
                self.assertEqual((lo, hi, bits), (1, 1 << 100, 3))
        for protocol in range(pickle.HIGHEST_PROTOCOL + 1):
            self.assertEqual(pickle.loads(pickle.dumps(x, protocol)), x)
        self.assertEqual(copy.copy(x), x)
        self.assertEqual(copy.deepcopy(x), x)

    def test_frozen_and_without_other_attributes(self) -> None:
        x = BinInterval(1, 2, 3)
        self.assertEqual(BinInterval.__slots__, ("lo", "hi", "bits"))
        self.assertFalse(hasattr(x, "__dict__"))
        for name in ("lo", "hi", "bits"):
            with self.assertRaises(dataclasses.FrozenInstanceError):
                setattr(x, name, 7)
            with self.assertRaises(dataclasses.FrozenInstanceError):
                delattr(x, name)
        self.assertEqual(x, BinInterval(1, 2, 3))


@RUST_ONLY
@unittest.skipUnless(getattr(sys, "_is_gil_enabled", lambda: True)(), "this interpreter has no GIL")
class TestGil(unittest.TestCase):
    """With a switch interval that does not end, a thread that waits for the GIL has it only when the other one gives it up."""

    def setUp(self) -> None:
        self.turns = 0
        self.stop = False
        self.addCleanup(sys.setswitchinterval, sys.getswitchinterval())
        sys.setswitchinterval(1000)
        thread = threading.Thread(target=self._other, daemon=True)
        thread.start()
        self.addCleanup(thread.join)
        self.addCleanup(setattr, self, "stop", True)

    def _other(self) -> None:
        while not self.stop:
            time.sleep(0)  # gives the GIL up, and asks for it again
            self.turns += 1

    def _turns(self, call: Callable[[], Any], times: int) -> Iterator[int]:
        """How many turns the other thread has had after each of ``times`` calls, or of those of two seconds."""
        before, end = self.turns, time.monotonic() + 2
        for _ in range(times):
            call()
            yield self.turns - before
            if time.monotonic() > end:
                return

    def test_a_short_kernel_keeps_it(self) -> None:
        native: Any = _backend._NATIVE
        n, x, y = 1 << 200, (3 << 100, (3 << 100) + 5, 103), (7, 9, 5)
        for name, args in (
            ("rshift_floor", (n, 7)), ("rshift_ceil", (n, 7)), ("div_floor", (n, 7)), ("div_ceil", (n, 7)), ("iroot_floor", (n, 3)), ("iroot_ceil", (n, 3)),
            ("iv_from_int", (5, 64)), ("iv_from_rational", (1, 3, 200)), ("iv_rescale", (x, 64)), ("iv_neg", (x,)), ("iv_abs", (x,)), ("iv_add", (x, y, 64)),
            ("iv_sub", (x, y, 64)), ("iv_mul", (x, y, 64)), ("iv_div", (x, y, 64)), ("iv_div_pos_int", (x, 7)), ("iv_sqrt", (x, 64)), ("iv_nth_root", (x, 3, 64)),
            ("iv_pow_int", (x, 5, 64)), ("iv_to_decimal_bounds", (x, 30)), ("iv_to_decimal_rounded", (x, 30, "nearest")),
            ("pi_interval", (64,)), ("e_interval", (64,)), ("ln2_interval", (64,)), ("exp_interval", (x, 64)), ("ln_interval", (x, 64)),
            ("sin_cos_interval", (x, 64)), ("tan_interval", (x, 64)), ("atan_interval", (x, 64)), ("atan2_interval", (x, y, 64)),
            ("pow_real_interval", (x, y, 64)),
            ("is_probable_prime", (10**18 + 9,)), ("legendre_symbol", (3, 10**9 + 7)), ("rad", (3_000_000_019,)), ("rad_lcm", (60, 3_000_000_019)),
            ("power_residue", (10**15 + 37, 2)), ("format_in_base", (1 << 60, 7)),
        ):  # fmt: skip
            kernel = getattr(native, name)
            with self.subTest(name):
                self.assertEqual(max(self._turns(lambda: kernel(*args), 20)), 0)

    def test_a_long_one_gives_it_up(self) -> None:
        # Every call lasts for more than a millisecond: the other thread takes some tens of microseconds to wake up.
        native: Any = _backend._NATIVE
        third, long = (1 << 200_000) // 3, (1 << 2_000_000) // 3
        x, y = (third, third + 1, 200_000), (long, long + 1, 2_000_000)
        one, two, three = (1, 1, 0), (2, 2, 0), (3, 3, 0)
        for name, args in (
            ("div_floor", (third * third, third - 2)), ("iroot_floor", (long, 2)), ("iv_mul", (y, y, 2_000_000)), ("iv_div", (x, x, 200_000)),
            ("iv_sqrt", (x, 200_000)), ("iv_nth_root", (x, 3, 200_000)), ("iv_to_decimal_bounds", (x, 60_000)), ("pi_interval", (200_000,)),
            ("exp_interval", (x, 200_000)), ("ln_interval", (x, 200_000)), ("sin_cos_interval", (x, 200_000)), ("tan_interval", (x, 200_000)),
            ("atan_interval", (x, 200_000)), ("atan2_interval", (x, x, 200_000)), ("is_probable_prime", ((1 << 1279) - 1,)), ("rad", (4_294_967_291 * 4_294_967_279,)),
            # Short arguments whose result is long: at a high precision, and at a low one.
            ("iv_from_int", (1, 1 << 26)), ("iv_from_rational", (1, 3, 1 << 26)), ("iv_rescale", (one, 1 << 26)), ("iv_sqrt", (two, 200_000)),
            ("iv_nth_root", (two, 1000, 1000)),
            ("iv_to_decimal_bounds", ((1, 1, 1), 1 << 20)), ("ln_interval", (three, 200_000)), ("iv_pow_int", (three, 1 << 20, 0)),
            ("exp_interval", ((1 << 24, 1 << 24, 0), 0)), ("pow_real_interval", (three, (1 << 23, 1 << 23, 0), 0)),
            ("iv_div", (one, (1, 1, 1 << 26), 0)),
            # Long arguments at a low precision.
            ("iv_sqrt", ((long, long + 1, 0), 0)), ("sin_cos_interval", ((third, third, 0), 0)),
        ):  # fmt: skip
            kernel = getattr(native, name)
            with self.subTest(name):
                self.assertTrue(any(self._turns(lambda: kernel(*args), 1000)))

    def test_the_public_functions_too(self) -> None:
        with _backend.force_backend("rust"):
            self.assertEqual(max(self._turns(lambda: exp_interval(BinInterval(1, 2, 3), 64), 20)), 0)
            self.assertTrue(any(self._turns(lambda: exp_interval(BinInterval(1, 2, 3), 200_000), 100)))


if __name__ == "__main__":
    unittest.main()
