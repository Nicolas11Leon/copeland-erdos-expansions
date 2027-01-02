"""NLPReal — Nested Lazy Precision Real computable number type.

``NLPReal`` replaces fixed-width IEEE-754 ``float64`` with a lazy,
precision-adaptive computable real backed by exact integer dyadic intervals
``BinInterval(lo, hi, bits)``. Operations build an exact refinement DAG without
truncating; digits and certified expansions (Engel, Pierce, CF, Luroth) are
computed on demand with automatic guard-bit doubling.
"""

from __future__ import annotations

from collections.abc import Callable, Generator, Sequence
from fractions import Fraction
from math import isqrt
import re
import threading
from typing import TYPE_CHECKING, Any, overload

from ceexp import _backend
from ceexp.certificate import _check_rational_bounds, _rational_interval_terms, _rational_point_terms
from ceexp.constant import int_from_digits
from ceexp.compute.complex_ops import ComplexInterval, civ_abs, civ_sqrt
from ceexp.compute.constants import (
    e_interval,
    exp_interval,
    ln2_interval,
    pi_interval,
    zeta_bin_interval,
)
from ceexp.compute.context import RoundingMode, get_precision
from ceexp.compute.decimal_predict import (
    DecimalPrediction,
    cylinder_from_cf,
    cylinder_from_engel,
    cylinder_from_luroth,
    cylinder_from_pierce,
    predict_decimal_from_rational_interval,
)
from ceexp.compute.interval_ops import (
    BinInterval,
    _format_scaled_decimal,
    iv_abs,
    iv_add,
    iv_div,
    iv_from_int,
    iv_from_rational,
    iv_mul,
    iv_neg,
    iv_nth_root,
    iv_pow_int,
    iv_rescale,
    iv_sqrt,
    iv_sub,
    iv_to_decimal_rounded,
)
from ceexp.compute.transcendentals import (
    atan2_interval,
    atan_interval,
    cos_interval,
    ln_interval,
    pow_real_interval,
    sin_cos_interval,
    sin_interval,
    tan_interval,
)

if TYPE_CHECKING:
    from ceexp.compute.complex import NLPComplex

__all__ = [
    "NLPReal",
    "PrecisionLimitError",
    "atan",
    "atan2",
    "cos",
    "e",
    "exp",
    "ln",
    "ln2",
    "log",
    "nth_root",
    "pi",
    "sin",
    "sqrt",
    "tan",
    "zeta",
]

# Decimal string parser: optional sign, integer/fractional digits, optional exponent.
_DECIMAL_RE = re.compile(
    r"^\s*([+-]?)(?:(\d+)(?:\.(\d*))?|\.(\d+))(?:[eE]([+-]?\d+))?\s*$"
)
# Bit-to-decimal conversion constant: log2(10) ~ 3.321928094887362 < 3322/1000.
_BITS_PER_DEC_NUM = 3322
_BITS_PER_DEC_DEN = 1000


# The inner nodes of the DAG of an NLPReal are operations (#440). An operation computes its
# interval in two ways, which ask for the same intervals of its operands at the same precisions:
# ``bound(bits)`` calls ``NLPReal.interval`` on them, and ``steps(bits)`` is a generator that yields
# each request ``(operand, bits)`` and receives the interval. ``NLPReal.interval`` takes ``bound``
# while fewer than ``_RECURSIVE_DEPTH`` operations of the thread are being evaluated, and below that
# ``_evaluate``, which answers the requests of ``steps`` with an explicit stack, so that the depth of
# a DAG never meets Python's recursion limit.
#
# At every scale the interval of a node is a few units wide, when those of its leaves are; past
# 2**128 it may have just 128 significant bits more than its scale, unless it is a product. Every
# operation keeps a guard: the bits that it asks of an operand beyond its own scale. The first covers
# the usual sizes; when the result is wider than it should, the operation asks again for what it
# lacks, and keeps that guard: what the magnitudes of the operands take in a product or a quotient,
# what its result lost in a sum or a function, and what its operands left out in a product, a sum, a
# sine or a cosine.
_Step = Generator[tuple["NLPReal", int], BinInterval, BinInterval]

# Each recursive level takes two frames (interval and bound), three in a first evaluation, so 64
# levels take at most 192 of the 1,000 of Python's default limit. Below them a whole subtree goes
# through the stack, which costs about what recursion costs per operation, after a fixed cost of
# about 10 us per evaluation.
_RECURSIVE_DEPTH = 64

# The bits beyond twice its own scale that a sum, a sine, a cosine or a tangent asks at most for what
# an operand past 2**128 left out: those of a number of 19,766 digits. It asks for no part of more.
_MOST_LOST = 65_536


# The first evaluation of an expression at many bits finds its guards at few, in less than 1 % of the
# time of a square root, so that no operation asks twice at the many.
_PROBE_FROM = 8_192
_PROBE = 64


class _Depth(threading.local):
    """The operations that ``bound`` is evaluating in this thread."""

    depth = 0


_depth = _Depth()


class _Operation:
    """An inner node of the DAG of an ``NLPReal``: see ``_evaluate``."""

    __slots__ = ()
    # How the native module reads it: its code there, and its operands ``x`` and ``y``.
    _opcode: int
    y: NLPReal | int | None = None

    def bound(self, bits: int) -> BinInterval:
        """``steps``, with every request answered by ``NLPReal.interval``. An operation writes what
        it does most often as calls, which are faster, and leaves the rest to this one."""
        step = self.steps(bits)
        iv: Any = None
        while True:
            try:
                x, more = step.send(iv)
            except StopIteration as done:
                out: BinInterval = done.value
                return out
            iv = x.interval(more)

    def steps(self, bits: int) -> _Step:
        raise NotImplementedError

    def __call__(self, bits: int) -> BinInterval:
        """The interval at ``bits``, as the ``_bound`` of the node: recursive or by the stack."""
        state = _depth
        depth = state.depth
        if depth >= _RECURSIVE_DEPTH:
            return _evaluate(self, bits)
        state.depth = depth + 1
        try:
            return self.bound(bits)
        finally:
            state.depth = depth


def _evaluate(op: _Operation, bits: int) -> BinInterval:
    """The interval of ``op`` at ``bits``, its operands evaluated through an explicit stack.

    The generators of the operations ask for the intervals of their operands. An operand whose cache
    holds the precision asked answers at once; a leaf runs its oracle; an operation goes on the
    stack. Each is cached as ``NLPReal.interval`` caches it and rescaled to the precision asked, so
    every interval, every cache and every exception is that of the recursive evaluation, at any
    depth. An exception closes the generators left on the stack.
    """
    # The frames below the current one: the node (None for op, which its caller caches), its cache
    # when its evaluation began, the precision asked of it, and its generator.
    frames: list[tuple[NLPReal | None, BinInterval | None, int, _Step]] = []
    node: NLPReal | None = None
    cached: BinInterval | None = None
    asked = bits
    step = op.steps(bits)
    value: Any = None
    try:
        while True:
            try:
                child, child_bits = step.send(value)
            except StopIteration as done:
                iv: BinInterval = done.value
                if node is None:
                    return iv
                if cached is None or iv.bits > cached.bits:
                    node._cache_iv = iv
                value = iv_rescale(iv, asked)
                node, cached, asked, step = frames.pop()
                continue
            if child_bits < 0:
                raise ValueError("bits must be non-negative")
            child_cached = child._cache_iv
            if child_cached is not None and child_cached.bits >= child_bits:
                value = iv_rescale(child_cached, child_bits)
                continue
            child_op = child._op
            if child_op is None:
                bound = child._bound
                if type(bound) is _Rational:  # as bound(child_bits), without the call of __call__
                    num, den = bound.num, bound.den
                    leaf = iv_from_int(num, child_bits) if den == 1 else iv_from_rational(num, den, child_bits)
                else:
                    leaf = bound(child_bits)
                if child_cached is None or leaf.bits > child_cached.bits:
                    child._cache_iv = leaf
                value = iv_rescale(leaf, child_bits)
                continue
            frames.append((node, cached, asked, step))
            node, cached, asked, step = child, child_cached, child_bits, child_op.steps(child_bits)
            value = None
    finally:
        step.close()
        for frame in reversed(frames):
            frame[3].close()


class _Neg(_Operation):
    __slots__ = ("x",)
    _opcode = 4

    def __init__(self, x: NLPReal) -> None:
        self.x = x

    def bound(self, bits: int) -> BinInterval:
        return iv_neg(self.x.interval(bits))

    def steps(self, bits: int) -> _Step:
        iv = yield self.x, bits
        return iv_neg(iv)


class _Abs(_Operation):
    __slots__ = ("x",)
    _opcode = 5

    def __init__(self, x: NLPReal) -> None:
        self.x = x

    def bound(self, bits: int) -> BinInterval:
        return iv_abs(self.x.interval(bits))

    def steps(self, bits: int) -> _Step:
        iv = yield self.x, bits
        return iv_abs(iv)


def _size(iv: BinInterval) -> int:
    """The least ``k`` with every magnitude in ``iv`` below ``2**k``, or ``-iv.bits`` for zero."""
    return max(-iv.lo, iv.hi).bit_length() - iv.bits


def _lost_bits(iv: BinInterval) -> int:
    """The bits that the operand ``iv`` leaves out, 0 when it is up to three units wide: those of its
    width and, past ``2**128``, all that its size allows, since at this scale it may have some of them
    from an earlier evaluation."""
    width = iv.hi - iv.lo
    return max(width.bit_length(), _size(iv) - 126) if width > 3 else 0


def _short_bits(iv: BinInterval) -> int:
    """The bits that the result ``iv`` lacks to be a few units wide or, past ``2**128``, to have 128
    significant bits more than its scale."""
    width = iv.hi - iv.lo
    if width <= 3:
        return 0
    lost = width.bit_length()
    spare = max(0, iv.lo, -iv.hi).bit_length() - iv.bits - 128  # of the least magnitude in iv
    return lost if spare <= 0 else lost - spare if lost > spare + 2 else 0


def _spent(iv: BinInterval, guard: int) -> bool:
    """Whether the operand ``iv``, asked at ``guard`` bits more than the result, lacks even more than
    those. Its own operation has then asked for all that it may, and nobody asks again: each level
    above would double the work for nothing."""
    return _short_bits(iv) > guard


class _Sum(_Operation):
    """``x + y`` or ``x - y``, as ``combine`` is ``iv_add`` or ``iv_sub``. When two numbers past
    ``2**128`` cancel, it asks for the ``lost`` bits that they left out."""

    __slots__ = ("_opcode", "combine", "lost", "x", "y")
    y: NLPReal

    def __init__(
        self, x: NLPReal, y: NLPReal, combine: Callable[[BinInterval, BinInterval, int], BinInterval], code: int
    ) -> None:
        self.x, self.y, self.combine, self._opcode = x, y, combine, code
        self.lost = 0

    def bound(self, bits: int) -> BinInterval:
        if not self.lost:
            out = self.combine(self.x.interval(bits + 4), self.y.interval(bits + 4), bits)
            if out.hi - out.lo <= 3:
                return out
        return super().bound(bits)

    def steps(self, bits: int) -> _Step:
        most = bits + _MOST_LOST
        guard = 4 + (self.lost if self.lost <= most else 0)
        a = yield self.x, bits + guard
        b = yield self.y, bits + guard
        out = self.combine(a, b, bits)
        if _short_bits(out) and not (_spent(a, guard) or _spent(b, guard)):
            lost = max(_lost_bits(a), _lost_bits(b))
            if lost > self.lost:
                self.lost = lost
                if lost <= most:
                    a = yield self.x, bits + 4 + lost
                    b = yield self.y, bits + 4 + lost
                    return self.combine(a, b, bits)
        return out


# A product or a quotient asks each operand at 34 bits more than its own scale and those by which the
# other one multiplies its error: the operands add less than 2^-30 units to the result, which is one
# unit wide, or two around a number of its own scale. A product asks too for the bits that an operand
# past 2^128 leaves out; they are past those that a quotient as large keeps. One operand is asked
# before the size of the other is known, unless that is a rational: at 80 bits when it is a leaf or a
# function of one, and at 48 when it is an expression, where each level would add them. That is enough
# for a factor up to 2^46 or 2^14, and nearly always up to 2^70 or 2^38; the operand is asked again
# when the result is wider than that.
_GUARD = 34
_FIRST_LEAF = 80
_FIRST = 48


def _first_guard(op: _Operation | None) -> int:
    """The bits that a product or a quotient asks beyond its scale of the operand that it asks first."""
    return _FIRST_LEAF if op is None or (isinstance(op, _Function) and op.x._op is None) else _FIRST


class _Product(_Operation):
    """A product or a quotient, with the guard of each operand, which grows when it falls short. Up to
    4.2.1 a product took one guard for both, from their magnitudes at 16 bits: a chain of products
    asked its first factor for the square of its depth in bits, and evaluated it again for every
    product above it."""

    __slots__ = ("guards", "x", "y")
    y: NLPReal
    guards: tuple[int, int]


class _Mul(_Product):
    """``x y``. It asks first a rational, a leaf or a function of one, or else the factor on the
    right, so that the long side of a chain is asked once, at the precision that it needs."""

    __slots__ = ()
    _opcode = 8

    def __init__(self, x: NLPReal, y: NLPReal) -> None:
        guard = _FIRST_LEAF
        if x._op is not None:
            guard = _first_guard(y._op)
            if guard == _FIRST_LEAF or _first_guard(x._op) == _FIRST:
                x, y = y, x
            else:
                guard = _FIRST_LEAF
        elif type(y._bound) is _Rational:
            x, y = y, x
        self.x, self.y = x, y
        self.guards = guard, _GUARD

    def bound(self, bits: int) -> BinInterval:
        guard_x, guard_y = self.guards
        a = self.x.interval(bits + guard_x)
        b = self.y.interval(bits + max(guard_y, _GUARD + _size(a)))
        out = iv_mul(a, b, bits)
        return out if out.hi - out.lo <= 1 else super().bound(bits)

    def steps(self, bits: int) -> _Step:
        guard_x, guard_y = self.guards
        a = yield self.x, bits + guard_x
        least = _GUARD + max(0, _size(a))
        guard_y = max(guard_y, least)
        b = yield self.y, bits + guard_y
        out = iv_mul(a, b, bits)
        if out.hi - out.lo <= 1:
            return out
        lost = 0 if _spent(b, guard_y) else _lost_bits(b)
        if lost:
            guard_y = least + lost
            b = yield self.y, bits + guard_y
        least = _GUARD + max(0, _size(b)) + (0 if _spent(a, guard_x) else _lost_bits(a))
        if least > guard_x and a.lo != a.hi:
            guard_x = least
            a = yield self.x, bits + guard_x
        elif not lost:
            return out
        self.guards = guard_x, guard_y
        return iv_mul(a, b, bits)


def _sign_guard_limit(x: NLPReal, bits: int) -> int:
    """The largest guard that an operation tries on an operand whose enclosure still holds a point
    where it is not defined: 4096 bits beyond the precision asked, plus, for an exact rational known
    to be nonzero, the bits that its magnitude needs, so that its enclosure leaves zero and the
    answer does not depend on the precisions asked before (#503)."""
    limit = bits + 4096
    q = x._exact_rational
    if q:  # |q| >= 2**-(den_bits - num_bits + 1), and an enclosure narrower than that leaves zero
        limit += max(0, q.denominator.bit_length() - abs(q.numerator).bit_length() + 2)
    return limit


class _Div(_Product):
    """``x / y``. The divisor goes first, with twice the guard while its enclosure holds zero."""

    __slots__ = ()
    _opcode = 9

    def __init__(self, x: NLPReal, y: NLPReal) -> None:
        self.x, self.y = x, y
        q = x._bound
        if type(q) is _Rational:
            self.guards = _GUARD, _FIRST + max(0, q.num.bit_length() - q.den.bit_length() + 1)
        else:
            self.guards = _GUARD, _first_guard(y._op)

    def bound(self, bits: int) -> BinInterval:
        guard_x, guard = self.guards
        b = self.y.interval(bits + guard)
        least = b.lo if b.lo > 0 else -b.hi  # of |y|, in the units of b
        if least <= 0:
            return super().bound(bits)
        low = least.bit_length() - 1 - b.bits
        if guard_x + low < _GUARD:
            guard_x = _GUARD - low
        a = self.x.interval(bits + guard_x)
        out = iv_div(a, b, bits)
        if out.hi - out.lo <= 1:
            return out
        guard = self._more(a, b, low, guard_x, guard)
        return iv_div(a, self.y.interval(bits + guard), bits) if guard else out

    def steps(self, bits: int) -> _Step:
        guard_x, guard = self.guards
        b = yield self.y, bits + guard
        if b.contains_zero():
            limit = _sign_guard_limit(self.y, bits)
            while b.contains_zero():
                if guard >= limit:
                    raise ZeroDivisionError("divisor interval still contains zero after refinement")
                guard = min(2 * guard, limit)
                b = yield self.y, bits + guard
            self.guards = guard_x, guard
        low = max(b.lo, -b.hi).bit_length() - 1 - b.bits  # |y| >= 2**low
        guard_x = max(guard_x, _GUARD - low)
        a = yield self.x, bits + guard_x
        out = iv_div(a, b, bits)
        if out.hi - out.lo <= 1:
            return out
        guard = self._more(a, b, low, guard_x, guard)
        if guard:
            b = yield self.y, bits + guard
            out = iv_div(a, b, bits)
        return out

    def _more(self, a: BinInterval, b: BinInterval, low: int, guard_x: int, guard: int) -> int:
        """The guard at which to ask ``y`` again, which stays for later, or 0 if ``b``, its enclosure at
        ``guard``, has the bits that it takes. The quotient multiplies an error of ``y`` by
        ``|x| / y**2``, and what ``a`` left out of a number past ``2**128`` by ``1 / |y|``: ``y`` gives
        no more than the larger one can use."""
        least = _GUARD + _size(a) - 2 * low - max(0, _lost_bits(a) - guard_x - low)
        if least <= guard or b.lo == b.hi:
            return 0
        self.guards = guard_x, least
        return least


_ROOTS = (11, 12)  # the codes of iv_sqrt and iv_nth_root
_TAN = 17


class _Function(_Operation):
    """``fn(x)``: the square root and the elementary functions.

    While the enclosure of ``x`` reaches a point where the function is not defined (0 for a
    logarithm, a pole for the tangent), the operation asks for twice the guard, up to
    ``_sign_guard_limit``, or with no limit when ``x`` is known to be rational, since then it is
    not that point. And when the result is wider than three units, the function lost bits (a large
    exponential, the tangent next to a pole, the root of a tiny number), and it asks for them; a root
    asks for twice the guard instead while the enclosure of ``x`` reaches zero, since it loses a part
    of any bits there, if ``x`` gave more than half of the guard. The guard that it finds stays, and
    grows if at another scale it falls short: a part of it may have come from an operand evaluated
    before. As the elementary functions do, a result past ``2**128`` keeps ``bits + 128`` significant
    bits."""

    __slots__ = ("_opcode", "fn", "guard", "x")

    def __init__(self, fn: Callable[..., BinInterval], code: int, guard: int, x: NLPReal) -> None:
        self.fn, self._opcode, self.guard, self.x = fn, code, guard, x

    def bound(self, bits: int) -> BinInterval:
        guard, last = self.guard, 0
        while True:
            a = self.x.interval(bits + guard)
            try:
                out = self.fn(a, bits)
            except (ValueError, ZeroDivisionError):
                guard = self._farther(a, guard, bits)
                continue
            if out.hi - out.lo <= 3 and guard == self.guard:
                return out
            last, guard = self._more(a, None, out, guard, bits, last)
            if not last:
                return out

    def steps(self, bits: int) -> _Step:
        guard, last, y = self.guard, 0, self.y
        while True:
            a = yield self.x, bits + guard
            b: Any = y
            if isinstance(y, NLPReal):
                b = yield y, bits + guard
            try:
                out = self.fn(a, bits) if b is None else self.fn(a, b, bits)
            except (ValueError, ZeroDivisionError):
                guard = self._farther(a, guard, bits)
                continue
            last, guard = self._more(a, b, out, guard, bits, last)
            if not last:
                return out

    def _farther(self, a: BinInterval, guard: int, bits: int) -> int:
        """The next guard when ``a``, the enclosure of ``x`` at ``guard``, reaches a point where the
        function is not defined; the error of the function when no guard would take it away."""
        known = self.x._exact_rational is not None
        lost = 0 if _spent(a, guard) else _lost_bits(a)
        far = lost > bits + _MOST_LOST or guard >= _sign_guard_limit(self.x, bits) + lost
        if a.lo == a.hi or (a.hi < 0 and self._opcode != _TAN) or (far and not known):
            raise
        return guard + max(guard, lost)

    def _more(
        self, a: BinInterval, b: BinInterval | int | None, out: BinInterval, guard: int, bits: int, last: int
    ) -> tuple[int, int]:
        """The bits that ``out``, the result on ``a`` and ``b``, lacks, 0 to return it, and the next
        guard. ``last`` are those that the one before lacked: when they are no fewer, more bits do not
        narrow the operands."""
        lost = _short_bits(out)
        if not lost:
            self.guard = guard
            return 0, guard
        if a.lo <= 0 and self._opcode in _ROOTS:
            end = 2 * _short_bits(a) > guard or guard >= _sign_guard_limit(self.x, bits)
            return (0, guard) if end else (lost, 2 * guard)
        if 0 < last <= lost or _spent(a, guard) or (isinstance(b, BinInterval) and _spent(b, guard)):
            return 0, guard
        return lost, guard + lost + 32


class _Function2(_Function):
    """``fn(x, y)`` for an integer or a real ``y``: the powers, and the root of degree ``y``."""

    __slots__ = ("y",)

    def __init__(self, fn: Callable[..., BinInterval], code: int, guard: int, x: NLPReal, y: NLPReal | int) -> None:
        self.fn, self._opcode, self.guard, self.x, self.y = fn, code, guard, x, y

    def bound(self, bits: int) -> BinInterval:
        guard, last, y = self.guard, 0, self.y
        while True:
            a = self.x.interval(bits + guard)
            b = y if type(y) is int else y.interval(bits + guard)  # type: ignore[union-attr]
            try:
                out = self.fn(a, b, bits)
            except (ValueError, ZeroDivisionError):
                guard = self._farther(a, guard, bits)
                continue
            if out.hi - out.lo <= 3 and guard == self.guard:
                return out
            last, guard = self._more(a, b, out, guard, bits, last)
            if not last:
                return out


# The guards of a first evaluation. The one of an operation that magnifies the error of its operand comes
# from the size of a rational operand, which is known, and covers the usual sizes of any other: a power
# of a number up to 2**4, or one past 2**128, and a square root down to 2**-94.
def _power_guard(n: int) -> int:
    return n.bit_length() + (24 + 4 * n if n < 28 else 136)


def _root_guard(x: NLPReal) -> int:
    q = x._bound
    if type(q) is not _Rational:
        return 48
    return 16 if q.den == 1 else 16 + max(0, q.den.bit_length() - q.num.bit_length() + 1)


def _exp_guard(x: NLPReal) -> int:
    q = x._bound
    return 32 if type(q) is not _Rational or q.num <= 20 * q.den else 32 + min(128, 3 * q.num // (2 * q.den))


def _power(a: BinInterval, n: int, bits: int) -> BinInterval:
    """``a**n``. ``iv_pow_int`` multiplies at a few bits more than the scale that it is given, here
    the one that ``a`` has bits for, so that they all count."""
    return iv_rescale(iv_pow_int(a, n, a.bits - n.bit_length() - 24), bits)


class _Wave:
    """The sine and the cosine of one real, which a single evaluation gives: ``pair``, at the highest
    scale asked, once the real has both functions; and the ``lost`` bits that they ask of it."""

    __slots__ = ("both", "lost", "pair")

    def __init__(self) -> None:
        self.both = self.lost = 0
        self.pair: tuple[BinInterval, BinInterval] | None = None


# The other function is often asked at a few more bits, as in a product of the two.
_WAVE_SPARE = 64


class _SinCos(_Operation):
    """``sin x`` or ``cos x``, as ``part`` is 0 or 1. Neither loses bits, but it needs those that
    ``x`` leaves out past ``2**128``."""

    __slots__ = ("_opcode", "part", "wave", "x")

    def __init__(self, x: NLPReal, part: int) -> None:
        wave = x._wave
        if wave is None:
            wave = x._wave = _Wave()
        wave.both |= 1 << part
        self.x, self.part, self.wave, self._opcode = x, part, wave, 15 + part

    def bound(self, bits: int) -> BinInterval:
        wave, pair, scale = self.wave, self.wave.pair, bits
        if wave.both == 3:
            if pair is not None and pair[0].bits >= bits:
                return iv_rescale(pair[self.part], bits)
            scale += _WAVE_SPARE
        if not wave.lost:
            iv = self.x.interval(scale + 32)
            if iv.hi - iv.lo <= 3:
                return self._of(iv, bits, scale)
        return super().bound(bits)

    def steps(self, bits: int) -> _Step:
        wave, pair, scale = self.wave, self.wave.pair, bits
        if wave.both == 3:
            if pair is not None and pair[0].bits >= bits:
                return iv_rescale(pair[self.part], bits)
            scale += _WAVE_SPARE
        most = bits + _MOST_LOST
        guard = 32 + (wave.lost if wave.lost <= most else 0)
        iv = yield self.x, scale + guard
        lost = _lost_bits(iv)
        if lost > wave.lost and not _spent(iv, guard):
            wave.lost = lost
            if lost <= most:
                iv = yield self.x, scale + 32 + lost
        return self._of(iv, bits, scale)

    def _of(self, iv: BinInterval, bits: int, scale: int) -> BinInterval:
        """The function of ``iv``, or both at ``scale`` when the real has the two."""
        if self.wave.both != 3:
            return cos_interval(iv, bits) if self.part else sin_interval(iv, bits)
        pair = self.wave.pair = sin_cos_interval(iv, scale)
        return iv_rescale(pair[self.part], bits)


_ON_THE_CUT = "cannot tell on which side of the negative real axis the point lies, or whether it is 0"


def _off_the_cut(x: NLPReal, y: NLPReal, guard: int, bits: int) -> int:
    """The next guard when the enclosures of ``x`` and ``y`` at ``guard`` reach a cut that a complex function has on
    the negative real axis, or ``PrecisionLimitError`` past the limit of both."""
    limit = max(_sign_guard_limit(x, bits), _sign_guard_limit(y, bits))
    if guard >= limit:
        raise PrecisionLimitError(_ON_THE_CUT) from None
    return min(2 * guard, limit)


class _Angle(_Function2):
    """``atan2(x, y)``: the angle of the point of abscissa ``y`` and ordinate ``x``."""

    __slots__ = ()
    y: NLPReal

    def _farther(self, a: BinInterval, guard: int, bits: int) -> int:
        return _off_the_cut(self.x, self.y, guard, bits)


class _Root:
    """Both parts of the square root of one complex number, which a single evaluation gives: ``pair``, at the highest
    scale asked, and the ``guard`` that it found."""

    __slots__ = ("guard", "pair")

    def __init__(self) -> None:
        self.guard = 48
        self.pair: ComplexInterval | None = None


class _RootPart(_Operation):
    """A part of the principal square root of ``x + i y``: the real one, or the imaginary one when ``part`` is 1."""

    __slots__ = ("_opcode", "part", "root", "x", "y")
    y: NLPReal

    def __init__(self, x: NLPReal, y: NLPReal, part: int, root: _Root) -> None:
        self.x, self.y, self.part, self.root, self._opcode = x, y, part, root, 21 + part

    def steps(self, bits: int) -> _Step:
        root, last = self.root, 0
        pair = root.pair
        if pair is not None and pair.bits >= bits:
            return iv_rescale(pair.im if self.part else pair.re, bits)
        guard = root.guard
        while True:
            a = yield self.x, bits + guard
            b = yield self.y, bits + guard
            z = ComplexInterval(a, b)
            zero = z.contains_zero()
            try:
                pair = civ_sqrt(z, bits)
            except ValueError:
                if not zero:
                    guard = _off_the_cut(self.x, self.y, guard, bits)
                    continue
                # At 0 the root does not jump: it is no longer than that of the greatest modulus.
                most = iv_sqrt(BinInterval(0, civ_abs(z, z.bits).hi, z.bits), bits).hi
                pair = ComplexInterval(BinInterval(0, most, bits), BinInterval(-most, most, bits))
            lost = max(_short_bits(pair.re), _short_bits(pair.im))
            if lost and zero:
                # Next to 0 the root loses a part of any bits.
                if 2 * max(_short_bits(a), _short_bits(b)) <= guard < bits + 4096:
                    guard *= 2
                    continue
            elif lost and not (0 < last <= lost or _spent(a, guard) or _spent(b, guard)):
                last, guard = lost, guard + lost + 32
                continue
            else:
                root.guard = guard
            root.pair = pair
            return pair.im if self.part else pair.re


def _op_real(op: _Operation) -> NLPReal:
    """The ``NLPReal`` of the operation ``op``, which is also its ``_bound``."""
    node: NLPReal = object.__new__(NLPReal)
    node._bound = op
    node._op = op
    node._cache_iv = None
    node._exact_rational = None
    node._label = None
    node._wave = None
    node._ball = None
    return node


class PrecisionLimitError(RuntimeError):
    """Raised when adaptive refinement exceeds ``max_digits`` without certifying."""


def _parse_decimal_to_fraction(text: str) -> Fraction:
    """Parse an arbitrary-length decimal string exactly into a ``Fraction``."""
    m = _DECIMAL_RE.match(text)
    if m is None:
        raise ValueError(f"invalid decimal literal for NLPReal: {text!r}")
    sign_s, int_s, frac_s, leading_frac_s, exp_s = m.groups()
    if leading_frac_s is not None:
        digits = leading_frac_s
        exp10 = -len(leading_frac_s)
    else:
        frac = frac_s or ""
        digits = (int_s or "0") + frac
        exp10 = -len(frac)
    if exp_s is not None:
        exp10 += int(exp_s)
    num = int_from_digits(digits)
    if sign_s == "-":
        num = -num
    if exp10 >= 0:
        return Fraction(num * (10**exp10), 1)
    return Fraction(num, 10 ** (-exp10))


class _Wider:
    """A number that is not a real one, as ``NLPComplex``: the operators of ``NLPReal`` leave it to its own ones, and the
    functions of this module call those of this class."""

    __slots__ = ()

    def _exp(self) -> Any:
        raise NotImplementedError

    def _ln(self) -> Any:
        raise NotImplementedError

    def _sqrt(self) -> Any:
        raise NotImplementedError

    def _sin(self) -> Any:
        raise NotImplementedError

    def _cos(self) -> Any:
        raise NotImplementedError

    def _tan(self) -> Any:
        raise NotImplementedError

    def _atan(self) -> Any:
        raise NotImplementedError


def _coerce(value: NLPReal | int | Fraction | str) -> NLPReal:
    if isinstance(value, NLPReal):
        return value
    return NLPReal(value)


def _operand(value: int | Fraction | str) -> NLPReal | None:
    """The second operand of an operator that is not an ``NLPReal``, or None for a number that answers for itself."""
    return None if isinstance(value, _Wider) else NLPReal(value)


class _Rational:
    """The ``_bound`` of an exact rational leaf (#513): its interval at ``bits`` from ``num / den``,
    two integers in slots, where 4.2.0 kept a closure with its cells and their tuple."""

    # The closures were local to NLPReal.__init__: pickle refused them, and copy and deepcopy shared
    # them. This name keeps the class local for pickle, which refuses it with the same error (a real
    # built from a rational has no pickle yet), and the two methods below share the object.
    __qualname__ = "NLPReal.__init__.<locals>._Rational"
    __slots__ = ("den", "num")
    _opcode = 0  # for the native module, as in _Operation

    def __init__(self, num: int, den: int) -> None:
        self.num, self.den = num, den

    def __call__(self, bits: int) -> BinInterval:
        if self.den == 1:
            return iv_from_int(self.num, bits)
        return iv_from_rational(self.num, self.den, bits)

    def __copy__(self) -> _Rational:
        return self

    def __deepcopy__(self, memo: object) -> _Rational:
        return self


class _Constant:
    """The ``_bound`` of a constant that the native module evaluates too."""

    __slots__ = ("_opcode", "fn")

    def __init__(self, fn: Callable[[int], BinInterval], code: int) -> None:
        self.fn, self._opcode = fn, code

    def __call__(self, bits: int) -> BinInterval:
        return self.fn(bits)


_CONSTANTS = (_Constant(pi_interval, 1), _Constant(e_interval, 2), _Constant(ln2_interval, 3))


class NLPReal:
    """Nested Lazy Precision Real — computable real with adaptive exact intervals.

    Construct from:
    - ``int`` or ``Fraction`` (exact rational),
    - ``str`` decimal of arbitrary length (e.g. ``"0.20040008000016..."``),
    - another ``NLPReal``,
    - a custom interval oracle ``bound(bits: int) -> BinInterval``.
    """

    __slots__ = ("_ball", "_bound", "_cache_iv", "_exact_rational", "_label", "_op", "_wave")

    def __init__(
        self,
        value: NLPReal | int | Fraction | str | Callable[[int], BinInterval],
        *,
        label: str | None = None,
    ) -> None:
        self._cache_iv: BinInterval | None = None
        self._exact_rational: Fraction | None = None
        self._label: str | None = label
        self._bound: Callable[[int], BinInterval]
        # The operation of an inner node of the DAG (#440), which is also its _bound; None for a leaf.
        self._op: _Operation | None = None
        self._wave: _Wave | None = None
        # The value that the native module keeps of an inner node, which only it reads.
        self._ball: object = None

        if isinstance(value, NLPReal):
            self._bound = value._bound
            self._op = value._op
            self._cache_iv = value._cache_iv
            self._exact_rational = value._exact_rational
            self._wave = value._wave
            self._ball = value._ball
            if label is None:
                self._label = value._label
        elif isinstance(value, bool):
            raise TypeError("bool is not accepted as NLPReal; pass int explicitly")
        elif isinstance(value, int):
            q = Fraction(value)  # as Fraction(value, 1), without its gcd
            self._exact_rational = q
            self._bound = _Rational(q.numerator, 1)
        elif isinstance(value, Fraction):
            self._exact_rational = value
            self._bound = _Rational(value.numerator, value.denominator)
        elif isinstance(value, str):
            q = _parse_decimal_to_fraction(value)
            self._exact_rational = q
            self._bound = _Rational(q.numerator, q.denominator)
        elif callable(value):
            self._bound = next((c for c in _CONSTANTS if c.fn is value), value)
        else:
            raise TypeError(
                f"NLPReal does not accept {type(value).__name__!r}; "
                "use int, Fraction, str, or an interval oracle (never float64)"
            )

    @property
    def exact_rational(self) -> Fraction | None:
        """Return exact ``Fraction`` if known to be rational, else ``None``."""
        return self._exact_rational

    def interval(self, bits: int) -> BinInterval:
        """Return a rigorous ``BinInterval`` enclosing this real at ``bits`` bits."""
        if bits < 0:
            raise ValueError("bits must be non-negative")
        cached = self._cache_iv
        if cached is not None and cached.bits >= bits:
            return iv_rescale(cached, bits)
        op = self._op
        if op is None:
            bound = self._bound
            if type(bound) is _Rational:  # as bound(bits), without the call of __call__
                num, den = bound.num, bound.den
                iv = iv_from_int(num, bits) if den == 1 else iv_from_rational(num, den, bits)
            else:
                iv = bound(bits)
        else:
            # As op(bits), the _bound of the node, without the call of __call__ (#440).
            state = _depth
            depth = state.depth
            if depth >= _RECURSIVE_DEPTH:
                iv = _evaluate(op, bits)
            else:
                state.depth = depth + 1
                try:
                    if bits >= _PROBE_FROM and not depth and cached is None:
                        try:
                            op.bound(_PROBE)
                        except (ValueError, ZeroDivisionError):  # it may be defined with more bits
                            pass
                    iv = op.bound(bits)
                finally:
                    state.depth = depth
        if iv.bits == bits:  # more than the cache has
            self._cache_iv = iv
            return iv
        if cached is None or iv.bits > cached.bits:
            self._cache_iv = iv
        return iv_rescale(iv, bits)

    def digits(
        self,
        n: int | None = None,
        *,
        rounding: RoundingMode | None = None,
        max_digits: int | None = None,
    ) -> str:
        """Compute and certify exactly ``n`` decimal places after the decimal point.

        Uses adaptive precision doubling until lower and upper bounds agree on
        all ``n`` fractional digits under ``rounding`` (``"truncate"``,
        ``"nearest"``, ``"floor"``, or ``"ceil"``). Defaults come from the active
        ``with precision(...)`` context. ``"nearest"`` rounds a tie toward
        +infinity.

        A real known to be an exact rational (built from an ``int``, a
        ``Fraction`` or a decimal ``str``, or exact arithmetic on those) is
        rounded exactly in every mode, with no refinement, so ``max_digits``
        never limits it: ``NLPReal(Fraction(1, 10)).digits(1, rounding="ceil")``
        is ``"0.1"``. Any other real that lies exactly on a decimal boundary of
        ``rounding`` (or on a tie, for ``"nearest"``) raises
        ``PrecisionLimitError``. Zero is not one for ``"truncate"``, which takes to it
        every number closer than ``10**-n``.

        ``max_digits`` bounds the refinement, never the digits asked: below ``n``
        it is raised to ``n + 64``. The inner nodes of the expression take the
        guard bits they need beyond it, such as those that bring the enclosure of
        a tiny divisor or of a tiny positive base away from zero, or those of two
        large numbers that cancel. What an earlier call on the same real found
        counts, even if it is more than ``max_digits`` allows.
        """
        ctx = get_precision()
        d = ctx.digits if n is None else n
        rnd = ctx.rounding if rounding is None else rounding
        cap = ctx.max_digits if max_digits is None else max_digits
        if d < 0:
            raise ValueError("n must be non-negative")
        if cap < d:
            cap = d + 64
        q = self._exact_rational
        if q is not None and rnd in ("truncate", "floor", "ceil", "nearest"):
            # Exact rounding of a known rational a/b, b > 0, at d places: divmod gives
            # a * 10**d = b*t + r with 0 <= r < b, so floor is t, ceil is t + [r > 0],
            # truncation (toward zero) is t + [a < 0 and r > 0], and nearest (half toward
            # +infinity, as iv_to_decimal_rounded) is t + [2r >= b]. Comparing integers
            # decides a decimal boundary such as 1/10, which lies strictly inside every
            # dyadic enclosure, so the refinement below could never certify it (#424).
            scaled = q.numerator * 10**d
            t, r = divmod(scaled, q.denominator)
            if r and (
                rnd == "ceil"
                or (rnd == "truncate" and scaled < 0)
                or (rnd == "nearest" and 2 * r >= q.denominator)
            ):
                t += 1
            return _format_scaled_decimal(t, d)

        guard = 32
        max_bits = ((cap * _BITS_PER_DEC_NUM) // _BITS_PER_DEC_DEN) + 64
        base_bits = ((d * _BITS_PER_DEC_NUM) // _BITS_PER_DEC_DEN) + 16
        cached = self._cache_iv
        if self._op is not None and (cached is None or cached.bits < base_bits + guard) and _backend.native():
            # The native module evaluates the whole expression on balls (#443), in one call. It
            # gives the digits only when the intervals below would certify the same ones.
            text: str | None = _backend.call_native("lazy_digits", self, base_bits, max_bits, d, rnd)
            if text is not None:
                return text
        while True:
            bits = base_bits + guard
            iv = self.interval(bits)
            lo_s, _hi_s, ok = iv_to_decimal_rounded(iv, d, rounding=rnd)
            if ok:
                return lo_s
            if rnd == "truncate" and iv.lo < 0 < iv.hi and max(-iv.lo, iv.hi) * 10**d < 1 << bits:
                return _format_scaled_decimal(0, d)  # every number this close to 0 truncates to it
            if bits >= max_bits:
                raise PrecisionLimitError(
                    f"could not certify {d} decimal digits (rounding={rnd!r}) "
                    f"within max_digits={cap} (last bounds: [{lo_s}, {_hi_s}])"
                )
            # Twice the guard, or the first power of two that covers the bits that the interval lost:
            # the precisions between do not certify.
            lost = (iv.hi - iv.lo).bit_length()
            guard *= 2
            while guard < lost and base_bits + guard < max_bits:
                guard *= 2

    def _certify_map(
        self, map_name: str, count: int, *, max_digits: int = 5_000
    ) -> list[int]:
        """Extract ``count`` certified expansion terms via adaptive refinement.

        A real known to be an exact rational takes the terms of the point itself, by the
        exact recurrence of the map, once: refining an enclosure of a point on the boundary
        of a cylinder, such as ``1/3`` for Engel, never decides its term (#502). Any other real
        takes, at each precision, the terms common to its enclosure, as
        ``certify_rational_interval`` finds them, without the digests and decimal texts of a
        certificate that the caller never sees. The first precision follows the terms asked,
        even past ``max_digits``, which bounds the refinement only, as in :meth:`digits`.
        """
        if count < 0:
            raise ValueError("count must be non-negative")
        if count == 0:
            return []
        q = self._exact_rational
        if q is not None:
            _check_rational_bounds(q, q)
            terms = _rational_point_terms(map_name, q, count)
            if len(terms) >= count:
                return terms[:count]
            raise PrecisionLimitError(
                f"only {len(terms)}/{count} {map_name} terms certified within max_digits={max_digits}"
            )
        max_bits = ((max_digits * _BITS_PER_DEC_NUM) // _BITS_PER_DEC_DEN) + 64
        # Initial bit budget scaled conservatively by expansion type.
        bits = max(64, count * (24 if map_name in ("engel", "pierce") else 12))
        while True:
            iv = self.interval(bits)
            den = 1 << iv.bits
            lo, hi = Fraction(iv.lo, den), Fraction(iv.hi, den)
            _check_rational_bounds(lo, hi)
            terms = _rational_interval_terms(map_name, lo, hi, max_terms=count)
            if len(terms) >= count:
                return terms[:count]
            if bits >= max_bits:
                raise PrecisionLimitError(
                    f"only {len(terms)}/{count} {map_name} terms certified "
                    f"within max_digits={max_digits}"
                )
            bits = min(max_bits, bits * 2)

    def engel(self, count: int, *, max_digits: int = 5_000) -> list[int]:
        """Return the first ``count`` certified Engel terms."""
        return self._certify_map("engel", count, max_digits=max_digits)

    def pierce(self, count: int, *, max_digits: int = 5_000) -> list[int]:
        """Return the first ``count`` certified Pierce terms."""
        return self._certify_map("pierce", count, max_digits=max_digits)

    def cf(self, count: int, *, max_digits: int = 5_000) -> list[int]:
        """Return the first ``count`` certified continued-fraction terms."""
        return self._certify_map("continued_fraction", count, max_digits=max_digits)

    def luroth(self, count: int, *, max_digits: int = 5_000) -> list[int]:
        """Return the first ``count`` certified Luroth terms."""
        return self._certify_map("luroth", count, max_digits=max_digits)

    # --- Inverse constructors from certified expansion cylinders ---

    @classmethod
    def _from_cylinder(
        cls, lo: Fraction, hi: Fraction, label: str
    ) -> tuple[NLPReal, DecimalPrediction]:
        def _bound(bits: int) -> BinInterval:
            a = iv_from_rational(lo.numerator, lo.denominator, bits)
            b = iv_from_rational(hi.numerator, hi.denominator, bits)
            return BinInterval(a.lo, b.hi, bits)

        return cls(_bound, label=label), predict_decimal_from_rational_interval(lo, hi)

    @classmethod
    def from_engel(cls, terms: Sequence[int]) -> tuple[NLPReal, DecimalPrediction]:
        """Construct an ``NLPReal`` cylinder and decimal prediction from Engel terms."""
        lo, hi = cylinder_from_engel(terms)
        return cls._from_cylinder(lo, hi, f"Engel({len(terms)})")

    @classmethod
    def from_pierce(cls, terms: Sequence[int]) -> tuple[NLPReal, DecimalPrediction]:
        """Construct an ``NLPReal`` cylinder and decimal prediction from Pierce terms."""
        lo, hi = cylinder_from_pierce(terms)
        return cls._from_cylinder(lo, hi, f"Pierce({len(terms)})")

    @classmethod
    def from_cf(cls, terms: Sequence[int]) -> tuple[NLPReal, DecimalPrediction]:
        """Construct an ``NLPReal`` cylinder and decimal prediction from CF terms."""
        lo, hi = cylinder_from_cf(terms)
        return cls._from_cylinder(lo, hi, f"CF({len(terms)})")

    @classmethod
    def from_luroth(cls, terms: Sequence[int]) -> tuple[NLPReal, DecimalPrediction]:
        """Construct an ``NLPReal`` cylinder and decimal prediction from Luroth terms."""
        lo, hi = cylinder_from_luroth(terms)
        return cls._from_cylinder(lo, hi, f"Luroth({len(terms)})")

    # --- Arithmetic operators (exact lazy DAG composition) ---

    def __neg__(self) -> NLPReal:
        if self._exact_rational is not None:
            return NLPReal(-self._exact_rational)
        return _op_real(_Neg(self))

    def __pos__(self) -> NLPReal:
        return self

    def __abs__(self) -> NLPReal:
        if self._exact_rational is not None:
            return NLPReal(abs(self._exact_rational))
        return _op_real(_Abs(self))

    def __add__(self, other: NLPReal | int | Fraction | str) -> NLPReal:
        rhs = other if isinstance(other, NLPReal) else _operand(other)
        if rhs is None:
            return NotImplemented
        if self._exact_rational is not None and rhs._exact_rational is not None:
            return NLPReal(self._exact_rational + rhs._exact_rational)
        return _op_real(_Sum(self, rhs, iv_add, 6))

    def __radd__(self, other: int | Fraction | str) -> NLPReal:
        return _coerce(other) + self

    def __sub__(self, other: NLPReal | int | Fraction | str) -> NLPReal:
        rhs = other if isinstance(other, NLPReal) else _operand(other)
        if rhs is None:
            return NotImplemented
        if self._exact_rational is not None and rhs._exact_rational is not None:
            return NLPReal(self._exact_rational - rhs._exact_rational)
        return _op_real(_Sum(self, rhs, iv_sub, 7))

    def __rsub__(self, other: int | Fraction | str) -> NLPReal:
        return _coerce(other) - self

    def __mul__(self, other: NLPReal | int | Fraction | str) -> NLPReal:
        rhs = other if isinstance(other, NLPReal) else _operand(other)
        if rhs is None:
            return NotImplemented
        if self._exact_rational is not None and rhs._exact_rational is not None:
            return NLPReal(self._exact_rational * rhs._exact_rational)

        return _op_real(_Mul(self, rhs))

    def __rmul__(self, other: int | Fraction | str) -> NLPReal:
        return _coerce(other) * self

    def __truediv__(self, other: NLPReal | int | Fraction | str) -> NLPReal:
        rhs = other if isinstance(other, NLPReal) else _operand(other)
        if rhs is None:
            return NotImplemented
        if self._exact_rational is not None and rhs._exact_rational is not None:
            return NLPReal(self._exact_rational / rhs._exact_rational)

        return _op_real(_Div(self, rhs))

    def __rtruediv__(self, other: int | Fraction | str) -> NLPReal:
        return _coerce(other) / self

    def __pow__(self, exponent: NLPReal | int | Fraction | str) -> NLPReal:
        if isinstance(exponent, bool):
            raise TypeError("bool is not accepted as an NLPReal exponent")
        if isinstance(exponent, int):
            if self._exact_rational is not None:
                return NLPReal(self._exact_rational**exponent)
            if exponent == 0:
                return NLPReal(1)
            if exponent == 1:
                return self
            if exponent < 0:
                return 1 / self**-exponent
            return _op_real(_Function2(_power, 10, _power_guard(exponent), self, exponent))
        power = exponent if isinstance(exponent, NLPReal) else _operand(exponent)
        if power is None:
            return NotImplemented
        return _op_real(_Function2(pow_real_interval, 19, 32, self, power))

    # --- Certified ordering & trichotomic equality ---

    def _compare(
        self,
        other: NLPReal | int | Fraction | str,
        *,
        max_bits: int | None = None,
    ) -> int:
        rhs = _coerce(other)
        if self is rhs:
            return 0
        if self._exact_rational is not None and rhs._exact_rational is not None:
            if self._exact_rational < rhs._exact_rational:
                return -1
            if self._exact_rational > rhs._exact_rational:
                return 1
            return 0
        if max_bits is None:
            ctx = get_precision()
            max_bits = ((ctx.max_digits * _BITS_PER_DEC_NUM) // _BITS_PER_DEC_DEN) + 64
        bits = 64
        while True:
            a = self.interval(bits)
            b = rhs.interval(bits)
            if a.hi < b.lo:
                return -1
            if a.lo > b.hi:
                return 1
            if bits >= max_bits:
                break
            bits = min(max_bits, bits * 2)
        raise PrecisionLimitError(
            f"cannot separate NLPReal operands within {max_bits} bits "
            "(equal or differing beyond max_digits; use agrees_to() or raise max_digits)"
        )

    def is_exact_equal(self, other: NLPReal | int | Fraction | str) -> bool:
        """Structural/rational exact equality (the rigorous analogue of '===')."""
        rhs = _coerce(other)
        if self is rhs:
            return True
        if self._exact_rational is not None and rhs._exact_rational is not None:
            return self._exact_rational == rhs._exact_rational
        return False

    def agrees_to(
        self,
        other: NLPReal | int | Fraction | str,
        digits: int | None = None,
    ) -> bool:
        """Certify whether ``|self - other| < 10**(-digits)`` rigorously.

        Never claims infinite equality; certifies strictly the stated tolerance.
        """
        ctx = get_precision()
        d = ctx.digits if digits is None else digits
        if d < 0:
            raise ValueError("digits must be non-negative")
        rhs = _coerce(other)
        if self.is_exact_equal(rhs):
            return True
        diff = abs(self - rhs)
        tol = NLPReal(Fraction(1, 10**d))
        need_bits = ((d * _BITS_PER_DEC_NUM) // _BITS_PER_DEC_DEN) + 64
        max_bits = max(need_bits + 128, ((ctx.max_digits * _BITS_PER_DEC_NUM) // _BITS_PER_DEC_DEN) + 64)
        bits = need_bits
        while True:
            d_iv = diff.interval(bits)
            t_iv = tol.interval(bits)
            if d_iv.hi < t_iv.lo:
                return True
            if d_iv.lo >= t_iv.hi:
                return False
            if bits >= max_bits:
                break
            bits = min(max_bits, bits * 2)
        raise PrecisionLimitError(
            f"cannot decide |a - b| < 10^(-{d}) within max_bits={max_bits}"
        )

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, (NLPReal, int, Fraction, str)) or isinstance(other, bool):
            return NotImplemented
        return self._compare(other) == 0

    def __lt__(self, other: NLPReal | int | Fraction | str) -> bool:
        return self._compare(other) < 0

    def __gt__(self, other: NLPReal | int | Fraction | str) -> bool:
        return self._compare(other) > 0

    def __le__(self, other: NLPReal | int | Fraction | str) -> bool:
        return self._compare(other) <= 0

    def __ge__(self, other: NLPReal | int | Fraction | str) -> bool:
        return self._compare(other) >= 0

    def __str__(self) -> str:
        return self.digits()

    def __repr__(self) -> str:
        if self._label is not None:
            return f"NLPReal({self._label})"
        if self._exact_rational is not None:
            return f"NLPReal({self._exact_rational!r})"
        return f"NLPReal(~{self.digits(15)})"


# --- Predefined computable constants & elementary constructors ---

pi: NLPReal = NLPReal(pi_interval, label="pi")
e: NLPReal = NLPReal(e_interval, label="e")
ln2: NLPReal = NLPReal(ln2_interval, label="ln2")


# Quadratic residues: most integers that are not squares fail one of these before an isqrt.
_SQUARE_RESIDUES = tuple((m, frozenset(i * i % m for i in range(m))) for m in (64, 63, 65, 11))
_SQUARES = 64 * 63 * 65 * 11


def _may_be_square(n: int) -> bool:
    """False when ``n >= 0``, or any number with its remainder by ``_SQUARES``, cannot be a perfect square."""
    for modulus, residues in _SQUARE_RESIDUES:
        if n % modulus not in residues:
            return False
    return True


def _exact_isqrt(n: int) -> int | None:
    """The square root of ``n >= 0`` when ``n`` is a perfect square, else None."""
    if not _may_be_square(n):
        return None
    root = isqrt(n)
    return root if root * root == n else None


@overload
def sqrt(value: NLPComplex) -> NLPComplex: ...
@overload
def sqrt(value: NLPReal | int | Fraction | str) -> NLPReal: ...
def sqrt(value: NLPComplex | NLPReal | int | Fraction | str) -> NLPComplex | NLPReal:
    """Return the exact computable square root as an ``NLPReal``.

    The square root of a real known to be an exact rational ``p/q`` (in lowest terms, not
    negative) whose numerator and denominator are squares is that rational, known as such
    (#505): its digits are then rounded exactly in every mode, also on a decimal boundary such
    as ``sqrt(Fraction(1, 100))``, where refining an enclosure never decides. Any other value
    takes the computable square root by intervals, as before.
    """
    if isinstance(value, NLPReal):
        x = value
    elif isinstance(value, _Wider):
        return value._sqrt()
    else:
        x = NLPReal(value)
    q = x._bound
    if type(q) is _Rational and q.num >= 0:
        num = _exact_isqrt(q.num)
        if num is not None:
            den = _exact_isqrt(q.den)
            if den is not None:
                return NLPReal(Fraction(num, den))
    return _op_real(_Function(iv_sqrt, 11, _root_guard(x), x))


def nth_root(value: NLPReal | int | Fraction | str, n: int) -> NLPReal:
    """Return the exact computable n-th root as an ``NLPReal``."""
    if n < 1:
        raise ValueError("root degree n must be >= 1")
    x = _coerce(value)
    return _op_real(_Function2(iv_nth_root, 12, _root_guard(x), x, n))


@overload
def exp(value: NLPComplex) -> NLPComplex: ...
@overload
def exp(value: NLPReal | int | Fraction | str) -> NLPReal: ...
def exp(value: NLPComplex | NLPReal | int | Fraction | str) -> NLPComplex | NLPReal:
    """Return the exact computable exponential ``exp(value)`` as an ``NLPReal``."""
    if isinstance(value, NLPReal):
        x = value
    elif isinstance(value, _Wider):
        return value._exp()
    else:
        x = NLPReal(value)
    return _op_real(_Function(exp_interval, 13, _exp_guard(x), x))


@overload
def ln(value: NLPComplex) -> NLPComplex: ...
@overload
def ln(value: NLPReal | int | Fraction | str) -> NLPReal: ...
def ln(value: NLPComplex | NLPReal | int | Fraction | str) -> NLPComplex | NLPReal:
    """Return the exact computable natural logarithm ``ln(value)`` for ``value > 0``."""
    if isinstance(value, NLPReal):
        x = value
    elif isinstance(value, _Wider):
        return value._ln()
    else:
        x = NLPReal(value)
    return _op_real(_Function(ln_interval, 14, 32, x))


@overload
def log(value: NLPComplex, base: NLPComplex | NLPReal | int | Fraction | str | None = None) -> NLPComplex: ...
@overload
def log(value: NLPReal | int | Fraction | str, base: NLPComplex) -> NLPComplex: ...
@overload
def log(value: NLPReal | int | Fraction | str, base: NLPReal | int | Fraction | str | None = None) -> NLPReal: ...
def log(
    value: NLPComplex | NLPReal | int | Fraction | str,
    base: NLPComplex | NLPReal | int | Fraction | str | None = None,
) -> NLPComplex | NLPReal:
    """Return ``ln(value)`` (or ``ln(value) / ln(base)`` when ``base`` is given)."""
    if base is None:
        return ln(value)
    return ln(value) / ln(base)


@overload
def sin(value: NLPComplex) -> NLPComplex: ...
@overload
def sin(value: NLPReal | int | Fraction | str) -> NLPReal: ...
def sin(value: NLPComplex | NLPReal | int | Fraction | str) -> NLPComplex | NLPReal:
    """Return the exact computable sine ``sin(value)`` as an ``NLPReal``."""
    if isinstance(value, NLPReal):
        x = value
    elif isinstance(value, _Wider):
        return value._sin()
    else:
        x = NLPReal(value)
    return _op_real(_SinCos(x, 0))


@overload
def cos(value: NLPComplex) -> NLPComplex: ...
@overload
def cos(value: NLPReal | int | Fraction | str) -> NLPReal: ...
def cos(value: NLPComplex | NLPReal | int | Fraction | str) -> NLPComplex | NLPReal:
    """Return the exact computable cosine ``cos(value)`` as an ``NLPReal``."""
    if isinstance(value, NLPReal):
        x = value
    elif isinstance(value, _Wider):
        return value._cos()
    else:
        x = NLPReal(value)
    return _op_real(_SinCos(x, 1))


@overload
def tan(value: NLPComplex) -> NLPComplex: ...
@overload
def tan(value: NLPReal | int | Fraction | str) -> NLPReal: ...
def tan(value: NLPComplex | NLPReal | int | Fraction | str) -> NLPComplex | NLPReal:
    """Return the exact computable tangent ``tan(value)`` as an ``NLPReal``."""
    if isinstance(value, NLPReal):
        x = value
    elif isinstance(value, _Wider):
        return value._tan()
    else:
        x = NLPReal(value)
    return _op_real(_Function(tan_interval, 17, 32, x))


@overload
def atan(value: NLPComplex) -> NLPComplex: ...
@overload
def atan(value: NLPReal | int | Fraction | str) -> NLPReal: ...
def atan(value: NLPComplex | NLPReal | int | Fraction | str) -> NLPComplex | NLPReal:
    """Return the exact computable arctangent ``atan(value)`` as an ``NLPReal``."""
    if isinstance(value, NLPReal):
        x = value
    elif isinstance(value, _Wider):
        return value._atan()
    else:
        x = NLPReal(value)
    return _op_real(_Function(atan_interval, 18, 32, x))


def atan2(y: NLPReal | int | Fraction | str, x: NLPReal | int | Fraction | str) -> NLPReal:
    """Return the angle of the point ``(x, y)``, in ``(-pi, pi]``, with the values of ``math.atan2``.

    A ``y`` known to be zero counts as ``+0.0``: the angle is then pi for ``x < 0``, and 0 for ``x`` known to be zero too.
    When neither ``x`` nor ``y`` tells on which side of the negative axis the point lies, or whether it is ``(0, 0)``, the
    digits raise ``PrecisionLimitError``."""
    ordinate, abscissa = _coerce(y), _coerce(x)
    p, q = ordinate._exact_rational, abscissa._exact_rational
    if p == 0 and q is not None:
        return NLPReal(0) if q >= 0 else pi
    return _op_real(_Angle(atan2_interval, 20, 32, ordinate, abscissa))


def zeta(s: int | Fraction, *, max_digits: int = 2000) -> NLPReal:
    """Return the Riemann zeta value ``zeta(s)`` as an ``NLPReal``."""
    return NLPReal(
        lambda bits: zeta_bin_interval(s, bits, max_digits=max_digits),
        label=f"zeta({s})",
    )
