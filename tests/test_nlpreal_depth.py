"""``NLPReal`` evaluates its DAG through an explicit stack (#440).

Up to 4.1.0 every operation of an ``NLPReal`` was a closure that called ``interval`` on its
operands, so an expression of about 500 nodes raised ``RecursionError``. Since 4.2.0 an operation is
a generator that asks for the intervals of its operands, and ``_evaluate`` answers it with an
explicit stack; the first levels call ``interval`` instead, which is faster. Both ways ask for the
same intervals, at the same precisions and in the same order, and raise the same exceptions:
``TestOrder`` compares their logs. Python's recursion limit is never raised.

``CEEXP_NLPREAL_DEPTH`` sets the depth of the deep chains (10,000 by default; 65,536 was run locally).
"""

from __future__ import annotations

import gc
import math
import os
import subprocess
import sys
import threading
import unittest
import weakref
from collections.abc import Callable
from fractions import Fraction
from typing import Any

from ceexp.compute import NLPReal, sqrt
from ceexp.compute.interval_ops import BinInterval, iv_from_rational

DEPTH = int(os.environ.get("CEEXP_NLPREAL_DEPTH", "10000"))


def oracle(name: str, q: Fraction, log: list[Any] | None = None) -> NLPReal:
    """A leaf that is not an exact rational to ``NLPReal``, so that no operation folds it."""

    def bound(bits: int) -> BinInterval:
        if log is not None:
            log.append(("leaf", name, bits))
        return iv_from_rational(q.numerator, q.denominator, bits)

    return NLPReal(bound, label=name)


def encloses(iv: BinInterval, value: Fraction) -> bool:
    return Fraction(iv.lo, 1 << iv.bits) <= value <= Fraction(iv.hi, 1 << iv.bits)


def sqrt_bounds(m: int, k: int) -> tuple[int, int]:
    """``a / 2**k <= sqrt(m) <= b / 2**k``."""
    r = math.isqrt(m << (2 * k))
    return r, r if r * r == m << (2 * k) else r + 1


class TestDepth(unittest.TestCase):
    def test_a_sum_of_square_roots(self) -> None:
        # The shape "sum" of the frozen corpus of 4.1.0, which stopped at about 500 nodes, on eleven
        # shared roots: each sum asks for 4 more bits, so distinct roots would each be computed
        # at up to 4 * DEPTH bits.
        roots = [sqrt(m) for m in range(2, 13)]
        x = roots[0]
        for i in range(1, DEPTH):
            x = x + roots[i % 11]
        iv = x.interval(128)
        k = 160
        lo = hi = 0
        for i in range(DEPTH):
            a, b = sqrt_bounds(i % 11 + 2, k)
            lo, hi = lo + a, hi + b
        self.assertLessEqual(Fraction(iv.lo, 1 << iv.bits), Fraction(hi, 1 << k))
        self.assertGreaterEqual(Fraction(iv.hi, 1 << iv.bits), Fraction(lo, 1 << k))
        self.assertLessEqual(iv.hi - iv.lo, 1 << 20)

    def test_a_shared_leaf(self) -> None:
        # The shape "shared": one leaf added and subtracted in turn.
        leaf = sqrt(3)
        y = leaf
        for i in range(1, DEPTH):
            y = y + leaf if i % 2 else y - leaf
        iv = y.interval(256)
        a, b = sqrt_bounds(3, 300)
        factor = 2 if DEPTH % 2 == 0 else 1
        self.assertLessEqual(Fraction(iv.lo, 1 << iv.bits), Fraction(factor * b, 1 << 300))
        self.assertGreaterEqual(Fraction(iv.hi, 1 << iv.bits), Fraction(factor * a, 1 << 300))

    def test_every_operation_but_the_product(self) -> None:
        # Negation, absolute value, sum, difference and quotient, on leaves that do not fold,
        # against the exact value, DEPTH // 5 deep (four times the old limit by default): each
        # quotient asks for 34 more bits, so the deepest quotients divide integers of DEPTH * 2
        # bits. The products are in TestProduct.
        three, five, four = oracle("3", Fraction(3)), oracle("5", Fraction(5)), oracle("4", Fraction(4))
        steps: list[tuple[Callable[[NLPReal], NLPReal], Callable[[Fraction], Fraction]]] = [
            (lambda y: -y, lambda v: -v),
            (abs, abs),
            (lambda y: y + three, lambda v: v + 3),
            (lambda y: y - five, lambda v: v - 5),
            (lambda y: y / four, lambda v: v / 4),
        ]
        y, value = oracle("1/3", Fraction(1, 3)), Fraction(1, 3)
        for i in range(1, DEPTH // 5):
            op, exact = steps[i % len(steps)]
            y, value = op(y), exact(value)
        self.assertTrue(encloses(y.interval(96), value))
        self.assertTrue(encloses(NLPReal(y).interval(200), value))

    def test_the_root_of_a_root(self) -> None:
        # Each root asks for 16 more bits: DEPTH // 10 roots (1,000 by default).
        y = oracle("2", Fraction(2))
        for _ in range(DEPTH // 10):
            y = sqrt(y)
        # The root applied DEPTH // 10 times to 2: 2 ** (2 ** -(DEPTH // 10)), just above 1.
        iv = y.interval(64)
        self.assertLessEqual(iv.lo, 1 << 64)
        self.assertGreaterEqual(iv.hi, 1 << 64)

    def test_the_recursion_limit_is_left_alone(self) -> None:
        limit = sys.getrecursionlimit()
        x = sqrt(2)
        for _ in range(DEPTH):
            x = x + 1
        x.interval(64)
        x.digits(20)
        self.assertEqual(sys.getrecursionlimit(), limit)

    def test_threads_keep_their_own_depth(self) -> None:
        # Each thread counts its own nested evaluations: chains evaluated at once in four threads
        # neither raise RecursionError nor mix their results.
        results: dict[int, BinInterval] = {}
        errors: list[BaseException] = []

        def work(k: int) -> None:
            try:
                leaf = oracle(str(k), Fraction(k, 3))
                y = leaf
                for _ in range(DEPTH // 4):
                    y = y + leaf
                results[k] = y.interval(64)
            except BaseException as exc:  # pragma: no cover - reported below
                errors.append(exc)

        threads = [threading.Thread(target=work, args=(k,)) for k in range(1, 5)]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join()
        self.assertEqual(errors, [])
        for k, iv in results.items():
            self.assertTrue(encloses(iv, Fraction(k * (DEPTH // 4 + 1), 3)), k)

    def test_inner_bound_and_copy(self) -> None:
        roots = [sqrt(m) for m in range(2, 7)]
        x = roots[0]
        for i in range(1, DEPTH):
            x = x + roots[i % 5]
        # The _bound of an inner node, and a copy of the node, evaluate through the stack too.
        self.assertEqual(x._bound(64), NLPReal(x).interval(64))
        self.assertIs(x._bound, x._op)

    def test_a_product_and_a_quotient_of_a_deep_chain(self) -> None:
        # One product over a deep operand: its magnitude at 16 bits and its interval at full
        # precision both go through the stack.
        third = oracle("1/3", Fraction(1, 3))
        y = third
        for _ in range(DEPTH):
            y = y + third
        value = Fraction(DEPTH + 1, 3)
        self.assertTrue(encloses((y * oracle("3/2", Fraction(3, 2))).interval(80), value * Fraction(3, 2)))
        self.assertTrue(encloses((oracle("7", Fraction(7)) / y).interval(80), 7 / value))


class TestProduct(unittest.TestCase):
    def test_every_factor_of_a_chain_is_asked_once(self) -> None:
        # Up to 4.2.1 each product asked for its operands at 16 bits to choose its guard, so a chain
        # was evaluated again under each of its products: this one, past the depth where 4.1.0
        # raised RecursionError, took 12 s. Since #556 the guards come from the first intervals,
        # and each product asks for 34 more bits.
        for depth in (1, 2, 520):
            log: list[Any] = []
            y = oracle("3/2", Fraction(3, 2), log)
            for _ in range(depth):
                y = y * oracle("1", Fraction(1), log)
            self.assertTrue(encloses(y.interval(64), Fraction(3, 2)))
            self.assertEqual(len(log), depth + 1)
            self.assertLessEqual(max(bits for _, _, bits in log), 64 + 35 * depth + 48)


# The log of TestOrder since #556: its length and SHA-256, the same on every backend. Under the
# sources of 4.1.0 to 4.2.1 it was 501 d0e12e7b484f5cf0eccc136e637cc372e56517fa1a12a1cd9d0dcf9f906d6268.
ORDER_LOG = "561 f0cab4c105e2d784add0bd7ef989a587c3c0518a6f8df309186f0485193f2dd8"

# Every interval operation of an NLPReal and every request of a leaf, with its precision and result,
# over DAGs that use every operation, shared leaves, warm and cold caches, the loops of digits,
# comparison and agrees_to, a divisor refined until it excludes zero, and exceptions. It runs in a
# new interpreter: pi, e and ln2 are module constants, whose caches the other tests would fill.
ORDER_SCRIPT = r"""
import hashlib, sys
from fractions import Fraction
import ceexp.compute.real as real
if sys.argv[1:] == ["stack"]:
    real._RECURSIVE_DEPTH = 0  # every operation through the explicit stack of _evaluate
from ceexp.compute import NLPComplex, NLPReal, sqrt, nth_root, exp, ln, sin, cos, tan, atan, atan2, pi, e, ln2
from ceexp.compute.interval_ops import iv_from_rational

log = []
for name in ("iv_add", "iv_sub", "iv_mul", "iv_div", "iv_neg", "iv_abs", "iv_sqrt", "iv_nth_root", "iv_pow_int",
             "pow_real_interval", "exp_interval", "ln_interval", "sin_interval", "cos_interval", "tan_interval", "atan_interval",
             "atan2_interval"):
    fn = getattr(real, name)
    def wrap(*args, _fn=fn, _name=name):
        out = _fn(*args)
        log.append((_name, [a for a in args if isinstance(a, int)], out.lo, out.hi, out.bits))
        return out
    setattr(real, name, wrap)

def oracle(name, q):
    def bound(bits):
        log.append(("leaf", name, bits))
        return iv_from_rational(q.numerator, q.denominator, bits)
    return NLPReal(bound, label=name)

def raising(name, q, fail_at):
    def bound(bits):
        log.append(("leaf", name, bits))
        if bits >= fail_at:
            raise ArithmeticError(f"{name} refuses {bits} bits")
        return iv_from_rational(q.numerator, q.denominator, bits)
    return NLPReal(bound, label=name)

a, b, c = oracle("a", Fraction(7, 3)), oracle("b", Fraction(-5, 11)), oracle("c", Fraction(1, 7))
z = oracle("z", Fraction(0))
small = oracle("s", Fraction(1, 10**30))
cases = {
    "arith": lambda: ((a + b) * (a - c) / (b + 2) - (-a) + abs(b)),
    "shared": lambda: (a * a + a / (a + 1)) * (a - a * b),
    "pow": lambda: (a ** 5 - b ** -3 + (a + c) ** Fraction(3, 2) + abs(b) ** (a / 3)),
    "roots": lambda: sqrt(a + 1) + nth_root(a * c + 2, 5) - sqrt(sqrt(a)),
    "trans": lambda: exp(c) + ln(a) - sin(b) * cos(c) + tan(c) / atan(a) + pi * e - ln2,
    "refine": lambda: a / (small + c - c),
    "angles": lambda: atan2(b, a) * atan2(a, b) - atan2(small, b + small) + abs(sqrt(NLPComplex(b, small))),
}
for name, build in cases.items():
    x = build()
    log.append(("case", name))
    for bits in (16, 64, 64, 200, 128, 512):
        x.interval(bits)
    log.append(("digits", x.digits(40)))
    y = build()
    log.append(("cmp", y > a, y < 10**6, (y + 1)._compare(y, max_bits=512)))
    log.append(("agrees", x.agrees_to(build(), 30)))
try:
    (a / z).interval(64)
except ZeroDivisionError as exc:
    log.append(("raised", type(exc).__name__, str(exc)))
r = raising("r", Fraction(3, 2), 300)
w = (r + a) * (r - b) + sqrt(r)
w.interval(100)
try:
    w.interval(400)
except ArithmeticError as exc:
    log.append(("raised", type(exc).__name__, str(exc)))
log.append(("after", w.interval(100).lo, w.interval(120).lo))
print(len(log), hashlib.sha256(repr(log).encode()).hexdigest())
"""


class TestOrder(unittest.TestCase):
    def test_requests_and_operations_are_those_of_the_log(self) -> None:
        # Both ways of evaluating an operation: bound, recursive (the default for 64 levels),
        # and the generators of the explicit stack, for every operation of the DAG.
        env = dict(os.environ)
        env["PYTHONPATH"] = os.pathsep.join(path for path in sys.path if path)
        for mode in ("recursive", "stack"):
            done = subprocess.run(
                [sys.executable, "-c", ORDER_SCRIPT, mode],
                capture_output=True,
                text=True,
                env=env,
                timeout=600,
                check=True,
            )
            self.assertEqual(done.stdout.strip(), ORDER_LOG, mode)


class TestExceptionsAndReferences(unittest.TestCase):
    def test_an_oracle_that_raises_deep_in_the_stack(self) -> None:
        calls: list[int] = []

        # Each sum asks for 4 more bits, so the shared leaf is asked for 64 + 4 * DEPTH bits first,
        # and for 2,000 + 4 * DEPTH bits by the second evaluation, which it refuses.
        def refusing(bits: int) -> BinInterval:
            calls.append(bits)
            if bits > 4 * DEPTH + 1_000:
                raise ArithmeticError("too many bits")
            return iv_from_rational(1, 3, bits)

        leaf = NLPReal(refusing)
        y = leaf
        for _ in range(DEPTH):
            y = y + leaf
        y.interval(64)
        before = list(calls)
        with self.assertRaisesRegex(ArithmeticError, "too many bits"):
            y.interval(2_000)
        # The chain is still usable, and its caches answer what they hold.
        self.assertTrue(encloses(y.interval(64), Fraction(DEPTH + 1, 3)))
        self.assertEqual(calls[: len(before)], before)

    def test_a_divisor_that_stays_at_zero(self) -> None:
        y = oracle("1", Fraction(1)) / oracle("0", Fraction(0))
        for _ in range(DEPTH):
            y = -y
        with self.assertRaisesRegex(ZeroDivisionError, "still contains zero"):
            y.interval(64)

    def test_no_reference_cycle(self) -> None:
        # Every node is released when the last reference to the chain goes, without the collector:
        # no node refers to itself through its operation. NLPReal and its operations have no weak
        # references (their __slots__), so each level gets a leaf of its own, whose oracle, a
        # function, only the chain holds.
        gc.disable()
        try:
            oracles: list[weakref.ref[Any]] = []
            y = oracle("2", Fraction(2))
            for i in range(1_000):
                q = Fraction(i + 1, 7)

                def bound(bits: int, q: Fraction = q) -> BinInterval:
                    return iv_from_rational(q.numerator, q.denominator, bits)

                oracles.append(weakref.ref(bound))
                y = sqrt(y + NLPReal(bound))
                del bound
            y.interval(64)
            self.assertTrue(all(ref() is not None for ref in oracles))
            del y
            self.assertTrue(all(ref() is None for ref in oracles))
        finally:
            gc.enable()


if __name__ == "__main__":
    unittest.main()
