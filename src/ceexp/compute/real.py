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
from typing import Any

from ceexp import _backend
from ceexp.certificate import _check_rational_bounds, _rational_interval_terms, _rational_point_terms
from ceexp.constant import int_from_digits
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
    atan_interval,
    cos_interval,
    ln_interval,
    pow_real_interval,
    sin_interval,
    tan_interval,
)

__all__ = [
    "NLPReal",
    "PrecisionLimitError",
    "atan",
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
# interval in two ways that ask for the same intervals of its operands, at the same precisions and
# in the same order as the closures of 4.1.0: ``bound(bits)`` calls ``NLPReal.interval`` on them,
# and ``steps(bits)`` is a generator that yields each request ``(operand, bits)`` and receives the
# interval. ``NLPReal.interval`` takes ``bound`` while fewer than ``_RECURSIVE_DEPTH`` operations
# of the thread are being evaluated, and below that ``_evaluate``, which answers the requests of
# ``steps`` with an explicit stack, so that the depth of a DAG never meets Python's recursion limit.
_Step = Generator[tuple["NLPReal", int], BinInterval, BinInterval]

# Each recursive level takes two frames (interval and bound), so 64 levels take at most 128 of the
# 1,000 of Python's default limit. Below them a whole subtree goes through the stack, which costs
# about what recursion costs per operation, after a fixed cost of about 10 us per evaluation.
_RECURSIVE_DEPTH = 64


class _Depth(threading.local):
    """The operations that ``bound`` is evaluating in this thread."""

    depth = 0


_depth = _Depth()


class _Operation:
    """An inner node of the DAG of an ``NLPReal``: see ``_evaluate``."""

    __slots__ = ()

    def bound(self, bits: int) -> BinInterval:
        raise NotImplementedError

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

    def __init__(self, x: NLPReal) -> None:
        self.x = x

    def bound(self, bits: int) -> BinInterval:
        return iv_neg(self.x.interval(bits))

    def steps(self, bits: int) -> _Step:
        iv = yield self.x, bits
        return iv_neg(iv)


class _Abs(_Operation):
    __slots__ = ("x",)

    def __init__(self, x: NLPReal) -> None:
        self.x = x

    def bound(self, bits: int) -> BinInterval:
        return iv_abs(self.x.interval(bits))

    def steps(self, bits: int) -> _Step:
        iv = yield self.x, bits
        return iv_abs(iv)


class _Sum(_Operation):
    """``x + y`` or ``x - y``, as ``combine`` is ``iv_add`` or ``iv_sub``."""

    __slots__ = ("combine", "x", "y")

    def __init__(
        self, x: NLPReal, y: NLPReal, combine: Callable[[BinInterval, BinInterval, int], BinInterval]
    ) -> None:
        self.x, self.y, self.combine = x, y, combine

    def bound(self, bits: int) -> BinInterval:
        return self.combine(self.x.interval(bits + 4), self.y.interval(bits + 4), bits)

    def steps(self, bits: int) -> _Step:
        a = yield self.x, bits + 4
        b = yield self.y, bits + 4
        return self.combine(a, b, bits)


class _Mul(_Operation):
    __slots__ = ("x", "y")

    def __init__(self, x: NLPReal, y: NLPReal) -> None:
        self.x, self.y = x, y

    def bound(self, bits: int) -> BinInterval:
        # Estimate magnitude of both operands at coarse precision to allocate guard bits.
        a0 = self.x.interval(16)
        b0 = self.y.interval(16)
        mag_a = max(abs(a0.lo), abs(a0.hi)).bit_length()
        mag_b = max(abs(b0.lo), abs(b0.hi)).bit_length()
        extra = max(16, mag_a + mag_b)
        return iv_mul(self.x.interval(bits + extra), self.y.interval(bits + extra), bits)

    def steps(self, bits: int) -> _Step:
        a0 = yield self.x, 16
        b0 = yield self.y, 16
        mag_a = max(abs(a0.lo), abs(a0.hi)).bit_length()
        mag_b = max(abs(b0.lo), abs(b0.hi)).bit_length()
        extra = max(16, mag_a + mag_b)
        a = yield self.x, bits + extra
        b = yield self.y, bits + extra
        return iv_mul(a, b, bits)


def _sign_guard_limit(x: NLPReal, bits: int) -> int:
    """The largest guard that ``_Div`` and ``_PowReal`` try on an operand whose enclosure still
    holds zero: 4096 bits beyond the precision asked, plus, for an exact rational known to be
    nonzero, the bits that its magnitude needs, so that its enclosure leaves zero and the answer
    does not depend on the precisions asked before (#503)."""
    limit = bits + 4096
    q = x._exact_rational
    if q:  # |q| >= 2**-(den_bits - num_bits + 1), and an enclosure narrower than that leaves zero
        limit += max(0, q.denominator.bit_length() - abs(q.numerator).bit_length() + 2)
    return limit


class _Div(_Operation):
    __slots__ = ("x", "y")

    def __init__(self, x: NLPReal, y: NLPReal) -> None:
        self.x, self.y = x, y

    # The limit is computed only once a first enclosure of the divisor holds zero, so that the
    # common path asks and computes what it did in 4.2.0.

    def bound(self, bits: int) -> BinInterval:
        guard = 32
        limit = bits + 4096
        while guard <= limit:
            b_iv = self.y.interval(bits + guard)
            if not b_iv.contains_zero():
                a_iv = self.x.interval(bits + guard)
                return iv_div(a_iv, b_iv, bits)
            if guard == 32:
                limit = _sign_guard_limit(self.y, bits)
            guard *= 2
        raise ZeroDivisionError("divisor interval still contains zero after refinement")

    def steps(self, bits: int) -> _Step:
        guard = 32
        limit = bits + 4096
        while guard <= limit:
            b_iv = yield self.y, bits + guard
            if not b_iv.contains_zero():
                a_iv = yield self.x, bits + guard
                return iv_div(a_iv, b_iv, bits)
            if guard == 32:
                limit = _sign_guard_limit(self.y, bits)
            guard *= 2
        raise ZeroDivisionError("divisor interval still contains zero after refinement")


class _PowInt(_Operation):
    __slots__ = ("exponent", "x")

    def __init__(self, x: NLPReal, exponent: int) -> None:
        self.x, self.exponent = x, exponent

    def bound(self, bits: int) -> BinInterval:
        n = self.exponent
        return iv_pow_int(self.x.interval(bits + abs(n).bit_length() + 24), n, bits)

    def steps(self, bits: int) -> _Step:
        n = self.exponent
        iv = yield self.x, bits + abs(n).bit_length() + 24
        return iv_pow_int(iv, n, bits)


class _PowReal(_Operation):
    __slots__ = ("x", "y")

    def __init__(self, x: NLPReal, y: NLPReal) -> None:
        self.x, self.y = x, y

    # The base is asked at 32 guard bits, then, while its enclosure holds zero and a positive
    # number, with twice the guard up to _sign_guard_limit: a positive base too small for the
    # first enclosure, such as 2**-128, no longer depends on the precisions asked before (#503).
    # An enclosure that is positive, or at most zero, is used at once, as before.

    def bound(self, bits: int) -> BinInterval:
        guard = 32
        base = self.x.interval(bits + guard)
        if base.lo <= 0 < base.hi:
            limit = _sign_guard_limit(self.x, bits)
            while base.lo <= 0 < base.hi and guard * 2 <= limit:
                guard *= 2
                base = self.x.interval(bits + guard)
        return pow_real_interval(base, self.y.interval(bits + 32), bits)

    def steps(self, bits: int) -> _Step:
        guard = 32
        base = yield self.x, bits + guard
        if base.lo <= 0 < base.hi:
            limit = _sign_guard_limit(self.x, bits)
            while base.lo <= 0 < base.hi and guard * 2 <= limit:
                guard *= 2
                base = yield self.x, bits + guard
        exponent = yield self.y, bits + 32
        return pow_real_interval(base, exponent, bits)


class _Unary(_Operation):
    """``fn(x.interval(bits + extra), bits)``: the roots and the elementary functions."""

    __slots__ = ("extra", "fn", "x")

    def __init__(self, fn: Callable[[BinInterval, int], BinInterval], x: NLPReal, extra: int) -> None:
        self.fn, self.x, self.extra = fn, x, extra

    def bound(self, bits: int) -> BinInterval:
        return self.fn(self.x.interval(bits + self.extra), bits)

    def steps(self, bits: int) -> _Step:
        iv = yield self.x, bits + self.extra
        return self.fn(iv, bits)


class _NthRoot(_Operation):
    __slots__ = ("n", "x")

    def __init__(self, x: NLPReal, n: int) -> None:
        self.x, self.n = x, n

    def bound(self, bits: int) -> BinInterval:
        return iv_nth_root(self.x.interval(bits + 16), self.n, bits)

    def steps(self, bits: int) -> _Step:
        iv = yield self.x, bits + 16
        return iv_nth_root(iv, self.n, bits)


def _op_real(op: _Operation) -> NLPReal:
    """The ``NLPReal`` of the operation ``op``, which is also its ``_bound``."""
    node: NLPReal = object.__new__(NLPReal)
    node._bound = op
    node._op = op
    node._cache_iv = None
    node._exact_rational = None
    node._label = None
    return node


# --- NLPReal.digits on balls (#443) ---
#
# From _BALL_MIN_BITS bits on, NLPReal.digits evaluates the DAG of an expression once as a
# straight-line program of balls in the native module (contract 14), at _BALL_GUARD bits over
# those of the digits, and certifies the digits from the interval of the result widened by its
# own width and one unit. A decimal boundary is then farther from the real than the width of the
# balls. The native module also says whether every operation is conditioned: whether the
# intervals of 4.1.0 lose at most 8 of the bits that they ask of its operands (no root or
# logarithm of a tiny value, no quotient by one, no large exponential), so that their interval of
# the root is a few units wide at every precision. Then they certify the same digits by their last
# precision, whose units are 2^32 times finer: digits() returns what it returned. When the balls
# do not certify or are not conditioned (a boundary within reach, a domain error, a value that
# the intervals resolve worse, no native module), digits() runs the intervals as in 4.1.0, which
# decide and raise as before. interval(), and every result built on it, never sees the balls.
_BALL_MIN_BITS = 4096
_BALL_GUARD = 64

# Codes of ball_program::Op::from_code.
_BALL_CONSTANTS = ((pi_interval, 1), (e_interval, 2), (ln2_interval, 3))
_BALL_UNARY: dict[Callable[..., BinInterval], int] = {
    iv_sqrt: 11,
    exp_interval: 13,
    ln_interval: 14,
    sin_interval: 15,
    cos_interval: 16,
    tan_interval: 17,
    atan_interval: 18,
}
_I64 = 1 << 63

_BallProgram = tuple[list[tuple[int, int, int]], list[tuple[int, int]]]
_NO_PROGRAM: _BallProgram = ([], [])


class _BallEnclosure(BinInterval):
    """The interval of balls from which ``digits`` certified its digits (#443), kept in
    ``_cache_iv`` for a later call: its ``bits`` are -1, so ``interval`` and ``_evaluate`` take it
    for no interval and replace it with theirs, and only ``digits`` reads ``lo``, ``hi`` and
    ``scale``. It never leaves the cache."""

    __slots__ = ("scale",)
    scale: int

    def __init__(self, lo: int, hi: int, scale: int) -> None:
        object.__setattr__(self, "lo", lo)
        object.__setattr__(self, "hi", hi)
        object.__setattr__(self, "bits", -1)
        object.__setattr__(self, "scale", scale)


def _ball_program(root: NLPReal) -> _BallProgram | None:
    """The straight-line program of balls of the DAG of ``root``: its operations in topological
    order, each node once, and its rational leaves; None when a leaf is an oracle other than
    pi, e and ln2, or an operation has no ball (a custom combination). Iterative, as ``_evaluate``:
    any depth."""
    index: dict[int, int] = {}
    ops: list[tuple[int, int, int]] = []
    leaves: list[tuple[int, int]] = []
    stack = [root]
    while stack:
        node = stack[-1]
        op = node._op
        key = id(node) if op is None else id(op)
        if key in index:
            stack.pop()
            continue
        if op is None:
            q = node._exact_rational
            if q is not None:
                entry = (0, len(leaves), 0)
                leaves.append((q.numerator, q.denominator))
            else:
                bound = node._bound
                code = next((c for fn, c in _BALL_CONSTANTS if bound is fn), None)
                if code is None:
                    return None
                entry = (code, 0, 0)
        else:
            y: NLPReal | None = None
            param = 0
            if isinstance(op, _Sum):
                x, y = op.x, op.y
                if op.combine is iv_add:
                    code = 6
                elif op.combine is iv_sub:
                    code = 7
                else:
                    return None
            elif isinstance(op, (_Mul, _Div, _PowReal)):
                x, y = op.x, op.y
                code = 8 if isinstance(op, _Mul) else 9 if isinstance(op, _Div) else 19
            elif isinstance(op, _Unary):
                x = op.x
                found = _BALL_UNARY.get(op.fn)
                if found is None:
                    return None
                code = found
            elif isinstance(op, (_Neg, _Abs)):
                x = op.x
                code = 4 if isinstance(op, _Neg) else 5
            elif isinstance(op, _PowInt):
                x, param, code = op.x, op.exponent, 10
                if not -_I64 <= param < _I64:
                    return None
            elif isinstance(op, _NthRoot):
                x, param, code = op.x, op.n, 12
                if not 2 <= param < _I64:
                    return None
            else:
                return None
            kx = id(x) if x._op is None else id(x._op)
            pending = kx not in index
            if pending:
                stack.append(x)
            ky = 0
            if y is not None:
                ky = id(y) if y._op is None else id(y._op)
                if ky not in index:
                    stack.append(y)
                    pending = True
            if pending:
                continue
            entry = (code, index[kx], index[ky] if y is not None else param)
        index[key] = len(ops)
        ops.append(entry)
        stack.pop()
    return ops, leaves


def _ball_digits(
    node: NLPReal, program: _BallProgram, bits: int, d: int, rounding: RoundingMode
) -> str | None:
    """The ``d`` places of ``node`` under ``rounding`` from its balls at ``bits + _BALL_GUARD``
    bits, or None when they do not certify them. The interval of the balls is widened by its
    width and one unit before the rounding (see the note on ``_BALL_MIN_BITS``). A ball that lost
    bits (a large magnitude, a cancellation) is evaluated once more with them."""
    scale = bits + _BALL_GUARD
    cached = node._cache_iv
    if type(cached) is _BallEnclosure and cached.scale >= scale:
        shift = cached.scale - scale
        lo, hi = cached.lo >> shift, -((-cached.hi) >> shift)
        return _certify_ball(node, lo, hi, scale, d, rounding, keep=False)
    ops, leaves = program
    prec = scale
    for _ in range(2):
        out = _backend.call_native("ball_program_interval", ops, leaves, prec, scale)
        if out is None:
            return None
        (lo, hi, _), conditioned = out
        if not conditioned:
            return None
        text = _certify_ball(node, lo, hi, scale, d, rounding, keep=True)
        if text is not None:
            return text
        # Tight (2^-(bits + 32) or less): a boundary is within reach, and the intervals decide.
        # Wider: the balls lost bits, which a second evaluation takes, unless they are more
        # than those of the digits.
        lost = (hi - lo).bit_length() - _BALL_GUARD // 2
        if lost <= 0 or lost > bits:
            return None
        prec += lost + _BALL_GUARD // 2
    return None


def _certify_ball(
    node: NLPReal, lo: int, hi: int, scale: int, d: int, rounding: RoundingMode, *, keep: bool
) -> str | None:
    """The digits of ``[lo, hi]`` at ``scale``, widened by its width and one unit, if certified;
    with ``keep``, the interval is cached on ``node`` for a later call."""
    margin = hi - lo + 1
    lo_s, _hi_s, ok = iv_to_decimal_rounded(BinInterval(lo - margin, hi + margin, scale), d, rounding)
    if not ok:
        return None
    if keep and (node._cache_iv is None or type(node._cache_iv) is _BallEnclosure):
        node._cache_iv = _BallEnclosure(lo, hi, scale)
    return lo_s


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


def _coerce(value: NLPReal | int | Fraction | str) -> NLPReal:
    if isinstance(value, NLPReal):
        return value
    return NLPReal(value)


class _Rational:
    """The ``_bound`` of an exact rational leaf (#513): its interval at ``bits`` from ``num / den``,
    two integers in slots, where 4.2.0 kept a closure with its cells and their tuple."""

    # The closures were local to NLPReal.__init__: pickle refused them, and copy and deepcopy shared
    # them. This name keeps the class local for pickle, which refuses it with the same error (a real
    # built from a rational has no pickle yet), and the two methods below share the object.
    __qualname__ = "NLPReal.__init__.<locals>._Rational"
    __slots__ = ("den", "num")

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


class NLPReal:
    """Nested Lazy Precision Real — computable real with adaptive exact intervals.

    Construct from:
    - ``int`` or ``Fraction`` (exact rational),
    - ``str`` decimal of arbitrary length (e.g. ``"0.20040008000016..."``),
    - another ``NLPReal``,
    - a custom interval oracle ``bound(bits: int) -> BinInterval``.
    """

    __slots__ = ("_bound", "_cache_iv", "_exact_rational", "_label", "_op")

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

        if isinstance(value, NLPReal):
            self._bound = value._bound
            self._op = value._op
            self._cache_iv = value._cache_iv
            self._exact_rational = value._exact_rational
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
            self._bound = value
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
                    iv = op.bound(bits)
                finally:
                    state.depth = depth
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
        ``PrecisionLimitError``.

        ``max_digits`` bounds the refinement, never the digits asked: below ``n``
        it is raised to ``n + 64``. The inner nodes of the expression take the
        guard bits they need beyond it, such as those that bring the enclosure of
        a tiny divisor or of a tiny positive base away from zero.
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
        program = self._ball_plan(base_bits + guard, max_bits)
        while True:
            bits = base_bits + guard
            if program is not None:
                # Once, at the first precision (#443): if the balls do not certify, the
                # intervals run from it as in 4.1.0.
                text = _ball_digits(self, program, bits, d, rnd)
                program = None
                if text is not None:
                    return text
            iv = self.interval(bits)
            lo_s, _hi_s, ok = iv_to_decimal_rounded(iv, d, rounding=rnd)
            if ok:
                return lo_s
            if bits >= max_bits:
                raise PrecisionLimitError(
                    f"could not certify {d} decimal digits (rounding={rnd!r}) "
                    f"within max_digits={cap} (last bounds: [{lo_s}, {_hi_s}])"
                )
            guard *= 2

    def _ball_plan(self, bits: int, max_bits: int) -> _BallProgram | None:
        """The program of balls of ``digits`` at ``bits`` bits (#443), or None to run the
        intervals: from ``_BALL_MIN_BITS`` bits on, for an inner node with no interval of its
        own at ``bits``, when the native module runs and the last precision of the intervals is
        at least 2^32 times finer than the balls."""
        if bits < _BALL_MIN_BITS or self._op is None or max_bits < bits + _BALL_GUARD + 32:
            return None
        cached = self._cache_iv
        if cached is not None and cached.bits >= bits:
            return None
        if _backend.native() is None:
            return None
        if type(cached) is _BallEnclosure and cached.scale >= bits + _BALL_GUARD:
            return _NO_PROGRAM  # _ball_digits reads the interval of the balls
        return _ball_program(self)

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
        rhs = _coerce(other)
        if self._exact_rational is not None and rhs._exact_rational is not None:
            return NLPReal(self._exact_rational + rhs._exact_rational)
        return _op_real(_Sum(self, rhs, iv_add))

    def __radd__(self, other: int | Fraction | str) -> NLPReal:
        return _coerce(other) + self

    def __sub__(self, other: NLPReal | int | Fraction | str) -> NLPReal:
        rhs = _coerce(other)
        if self._exact_rational is not None and rhs._exact_rational is not None:
            return NLPReal(self._exact_rational - rhs._exact_rational)
        return _op_real(_Sum(self, rhs, iv_sub))

    def __rsub__(self, other: int | Fraction | str) -> NLPReal:
        return _coerce(other) - self

    def __mul__(self, other: NLPReal | int | Fraction | str) -> NLPReal:
        rhs = _coerce(other)
        if self._exact_rational is not None and rhs._exact_rational is not None:
            return NLPReal(self._exact_rational * rhs._exact_rational)

        return _op_real(_Mul(self, rhs))

    def __rmul__(self, other: int | Fraction | str) -> NLPReal:
        return _coerce(other) * self

    def __truediv__(self, other: NLPReal | int | Fraction | str) -> NLPReal:
        rhs = _coerce(other)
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
            return _op_real(_PowInt(self, exponent))
        return _op_real(_PowReal(self, _coerce(exponent)))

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


def _exact_isqrt(n: int) -> int | None:
    """The square root of ``n >= 0`` when ``n`` is a perfect square, else None."""
    for modulus, residues in _SQUARE_RESIDUES:
        if n % modulus not in residues:
            return None
    root = isqrt(n)
    return root if root * root == n else None


def sqrt(value: NLPReal | int | Fraction | str) -> NLPReal:
    """Return the exact computable square root as an ``NLPReal``.

    The square root of a real known to be an exact rational ``p/q`` (in lowest terms, not
    negative) whose numerator and denominator are squares is that rational, known as such
    (#505): its digits are then rounded exactly in every mode, also on a decimal boundary such
    as ``sqrt(Fraction(1, 100))``, where refining an enclosure never decides. Any other value
    takes the computable square root by intervals, as before.
    """
    x = _coerce(value)
    q = x._exact_rational
    if q is not None and q >= 0:
        num = _exact_isqrt(q.numerator)
        if num is not None:
            den = _exact_isqrt(q.denominator)
            if den is not None:
                return NLPReal(Fraction(num, den))
    return _op_real(_Unary(iv_sqrt, x, 16))


def nth_root(value: NLPReal | int | Fraction | str, n: int) -> NLPReal:
    """Return the exact computable n-th root as an ``NLPReal``."""
    if n < 1:
        raise ValueError("root degree n must be >= 1")
    x = _coerce(value)
    return _op_real(_NthRoot(x, n))


def exp(value: NLPReal | int | Fraction | str) -> NLPReal:
    """Return the exact computable exponential ``exp(value)`` as an ``NLPReal``."""
    x = _coerce(value)
    return _op_real(_Unary(exp_interval, x, 32))


def ln(value: NLPReal | int | Fraction | str) -> NLPReal:
    """Return the exact computable natural logarithm ``ln(value)`` for ``value > 0``."""
    x = _coerce(value)
    return _op_real(_Unary(ln_interval, x, 32))


def log(
    value: NLPReal | int | Fraction | str,
    base: NLPReal | int | Fraction | str | None = None,
) -> NLPReal:
    """Return ``ln(value)`` (or ``ln(value) / ln(base)`` when ``base`` is given)."""
    if base is None:
        return ln(value)
    return ln(value) / ln(base)


def sin(value: NLPReal | int | Fraction | str) -> NLPReal:
    """Return the exact computable sine ``sin(value)`` as an ``NLPReal``."""
    x = _coerce(value)
    return _op_real(_Unary(sin_interval, x, 32))


def cos(value: NLPReal | int | Fraction | str) -> NLPReal:
    """Return the exact computable cosine ``cos(value)`` as an ``NLPReal``."""
    x = _coerce(value)
    return _op_real(_Unary(cos_interval, x, 32))


def tan(value: NLPReal | int | Fraction | str) -> NLPReal:
    """Return the exact computable tangent ``tan(value)`` as an ``NLPReal``."""
    x = _coerce(value)
    return _op_real(_Unary(tan_interval, x, 32))


def atan(value: NLPReal | int | Fraction | str) -> NLPReal:
    """Return the exact computable arctangent ``atan(value)`` as an ``NLPReal``."""
    x = _coerce(value)
    return _op_real(_Unary(atan_interval, x, 32))


def zeta(s: int | Fraction, *, max_digits: int = 2000) -> NLPReal:
    """Return the Riemann zeta value ``zeta(s)`` as an ``NLPReal``."""
    return NLPReal(
        lambda bits: zeta_bin_interval(s, bits, max_digits=max_digits),
        label=f"zeta({s})",
    )
