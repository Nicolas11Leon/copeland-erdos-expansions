"""An independent oracle for the elementary functions, in integer arithmetic with outward rounding.

It imports nothing from ``ceexp``, and its reductions are not those of the library, which subtracts multiples of
ln 2 and of pi/2. Here ``exp`` halves its argument and squares back, ``sin`` and ``cos`` halve theirs and double the
angle, and ``ln`` and ``atan`` take square roots until the argument of their series is small. Every function works on
pairs ``(lo, hi)`` of integers at a common scale ``2**-w``, each step rounds outward, and the remainder of each series
is bounded by a geometric one.

- ``value(name, args, p)``: the floor and the ceiling of ``f(args) * 2**p`` at rational points, which are equal where
  ``f(args) * 2**p`` is an integer;
- ``optimal(name, boxes, p)``: the optimal enclosure at scale ``p`` of ``f`` on dyadic intervals ``(lo, hi, bits)``, that is,
  the floor of its least value and the ceiling of its greatest one, times ``2**p``;
- ``tree_enclosure``, ``optimal_tree`` and ``decimal``: enclosures and digits of an expression given as nested tuples, such
  as ``("exp", ("div", ("pi",), ("q", Fraction(3))))``;
- ``boxes`` and ``powers``: seeded arguments, of the kinds that are hard for the library.
"""

from __future__ import annotations

import random
from collections.abc import Iterator
from fractions import Fraction
from functools import lru_cache
from math import isqrt
from typing import Any

Pair = tuple[int, int]


def _of(q: Fraction, w: int) -> Pair:
    n = q.numerator << w
    return n // q.denominator, -(-n // q.denominator)


def _mul(a: Pair, b: Pair, w: int) -> Pair:
    c = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return min(c) >> w, -(-max(c) >> w)


def _div(a: Pair, b: Pair, w: int) -> Pair:
    if b[1] < 0:
        a, b = (-a[1], -a[0]), (-b[1], -b[0])
    if b[0] <= 0:
        raise ZeroDivisionError("the divisor holds zero")
    lo, hi = a[0] << w, a[1] << w
    return lo // (b[1] if lo >= 0 else b[0]), -(-hi // (b[0] if hi >= 0 else b[1]))


def _sqrt(a: Pair, w: int) -> Pair:
    return isqrt(a[0] << w), isqrt(a[1] << w) + 1


def _halvings(q: Fraction, w: int) -> int:
    """``s`` with ``|q| / 2**s <= 2**-t`` for ``t = 3 + sqrt(w) / 3``: about as many halvings as terms saved."""
    return max(0, q.numerator.bit_length() - q.denominator.bit_length() + 1 + 3 + isqrt(w) // 3)


def _terms(x: Pair, w: int) -> list[Pair]:
    """Enclosures of ``x**k / k!`` for k = 0, 1, ... until one is within a unit of zero. ``|x| <= 1/8``, so the
    terms left add up to less than one unit."""
    out: list[Pair] = [(1 << w, 1 << w)]
    while out[-1][0] < -1 or out[-1][1] > 1:
        t = _mul(out[-1], x, w)
        out.append((t[0] // len(out), -(-t[1] // len(out))))
    return out


def _exp(q: Fraction, w: int) -> Pair:
    s = _halvings(q, w)
    terms = _terms(_of(q / (1 << s), w), w)
    y = sum(t[0] for t in terms) - 1, sum(t[1] for t in terms) + 1
    for _ in range(s):
        y = _mul(y, y, w)
    return y


def _sin_cos(q: Fraction, w: int) -> tuple[Pair, Pair]:
    s = _halvings(q, w)
    terms = _terms(_of(q / (1 << s), w), w)
    parts = []
    for first in (1, 0):  # sine: odd powers; cosine: even powers; the signs alternate in both
        plus, minus = terms[first::4], terms[first + 2 :: 4]
        parts.append((sum(t[0] for t in plus) - sum(t[1] for t in minus) - 1, sum(t[1] for t in plus) - sum(t[0] for t in minus) + 1))
    sin, cos = parts
    one = 1 << w
    for _ in range(s):
        sc, cc = _mul(sin, cos, w), _mul(cos, cos, w)
        sin, cos = (2 * sc[0], 2 * sc[1]), (2 * cc[0] - one, 2 * cc[1] - one)
        # Within [-1, 1], or the enclosures of a large argument at a coarse scale would square their size at each step.
        sin, cos = (max(sin[0], -one), min(sin[1], one)), (max(cos[0], -one), min(cos[1], one))
    return sin, cos


def _odd_series(z: Pair, w: int, sign: int) -> Pair:
    """``z + sign z**3/3 + z**5/5 + sign z**7/7 + ...`` for ``0 <= z <= 1/8``: atanh for ``sign`` 1, atan for -1."""
    square = _mul(z, z, w)
    power = total = z
    j = 1
    while power[1] > 1:
        power = _mul(power, square, w)
        j += 2
        t = power[0] // j, -(-power[1] // j)
        if sign < 0 and j % 4 == 3:
            t = -t[1], -t[0]
        total = total[0] + t[0], total[1] + t[1]
    return total[0] - 1, total[1] + 1


def _ln(q: Fraction, w: int) -> Pair:
    if q <= 0:
        raise ValueError("ln of a number that is not positive")
    if q < 1:
        a = _ln(1 / q, w)
        return -a[1], -a[0]
    # ln q = 2**s ln r with r = q**(1 / 2**s) close to 1, and ln r = 2 atanh((r - 1) / (r + 1)).
    s = (q.numerator.bit_length() - q.denominator.bit_length() + 1).bit_length() + 3 + isqrt(w) // 6
    r = _of(q, w)
    for _ in range(s):
        r = _sqrt(r, w)
    one = 1 << w
    a = _odd_series((max(0, _div((r[0] - one, r[0] - one), (r[0] + one, r[0] + one), w)[0]), _div((r[1] - one, r[1] - one), (r[1] + one, r[1] + one), w)[1]), w, 1)
    return a[0] << (s + 1), a[1] << (s + 1)


def _atan(q: Fraction, w: int) -> Pair:
    if q < 0:
        a = _atan(-q, w)
        return -a[1], -a[0]
    # atan x = 2 atan(x / (1 + sqrt(1 + x**2))), and x / (1 + sqrt(1 + x**2)) < 1.
    s = 4 + isqrt(w) // 6
    x = _of(q, w)
    one = 1 << w
    for _ in range(s):
        root = _sqrt((one + (x[0] * x[0] >> w), one - (-x[1] * x[1] >> w)), w)
        x = _div(x, (one + root[0], one + root[1]), w)
    a = _odd_series((max(0, x[0]), x[1]), w, -1)
    return a[0] << s, a[1] << s


def _root(q: Fraction, k: int) -> Fraction | None:
    """The ``2**k``-th root of ``q > 0`` if it is rational."""
    for _ in range(k):
        n, d = isqrt(q.numerator), isqrt(q.denominator)
        if n * n != q.numerator or d * d != q.denominator:
            return None
        q = Fraction(n, d)
    return q


def exact(name: str, args: tuple[Fraction, ...]) -> Fraction | None:
    """The value where it is rational. At any other rational point it is transcendental, by the theorem of Lindemann and
    Weierstrass, or, for ``pow`` with a dyadic exponent, an irrational root."""
    if name in ("exp", "cos"):
        return Fraction(1) if args[0] == 0 else None
    if name in ("sin", "tan", "atan"):
        return Fraction(0) if args[0] == 0 else None
    if name == "ln":
        return Fraction(0) if args[0] == 1 else None
    if name == "pow":
        x, y = args
        if y.denominator & (y.denominator - 1):
            raise ValueError("the oracle takes dyadic exponents")
        root = _root(x, y.denominator.bit_length() - 1)
        return None if root is None else root**y.numerator
    return None


def enclosure(name: str, args: tuple[Fraction, ...], w: int) -> Pair:
    if name == "exp":
        return _exp(args[0], w)
    if name == "ln":
        return _ln(args[0], w)
    if name == "atan":
        return _atan(args[0], w)
    if name in ("sin", "cos", "tan"):
        sin, cos = _sin_cos(args[0], w)
        return sin if name == "sin" else cos if name == "cos" else _div(sin, cos, w)
    if name == "pow":
        lo, hi = sorted(args[1] * end for end in _ln(args[0], w))
        return _exp(lo / (1 << w), w)[0], _exp(hi / (1 << w), w)[1]
    if name == "pi":
        a = _atan(Fraction(1), w)
        return 4 * a[0], 4 * a[1]
    if name == "e":
        return _exp(Fraction(1), w)
    if name == "ln2":
        return _ln(Fraction(2), w)
    raise ValueError(name)


def value(name: str, args: tuple[Fraction, ...], p: int) -> Pair:
    """The floor and the ceiling of ``f(args) * 2**p``."""
    q = exact(name, args)
    if q is not None:
        return _of(q, p)
    guard = 48 + isqrt(p)
    while True:
        try:
            lo, hi = enclosure(name, args, p + guard)
        except ZeroDivisionError:  # the cosine is not yet away from zero
            guard *= 2
            continue
        lo, hi = lo >> guard, -(-hi >> guard)
        if hi - lo <= 1:
            return lo, hi
        guard *= 2


# --- Optimal enclosures on intervals -------------------------------------------------------------

Dyadic = tuple[int, int, int]


def _quarter_turns(q: Fraction) -> int:
    """``floor(q / (pi/2))``. For ``q`` other than 0 the quotient is irrational, so a fine enough scale decides it."""
    if q == 0:
        return 0
    w = 64 + max(0, q.numerator.bit_length() - q.denominator.bit_length())
    while True:
        lo, hi = enclosure("pi", (), w)
        a, b = sorted((q * (2 << w) / lo, q * (2 << w) / hi))
        if a // 1 == b // 1:
            return int(a // 1)
        w *= 2


def optimal(name: str, boxes: tuple[Dyadic, ...], p: int) -> Pair:
    ends = [(Fraction(lo, 1 << bits), Fraction(hi, 1 << bits)) for lo, hi, bits in boxes]
    if name == "pow":  # monotone in each argument: the extremes are at the corners
        corners = [value(name, (x, y), p) for x in ends[0] for y in ends[1]]
        return min(c[0] for c in corners), max(c[1] for c in corners)
    a, b = ends[0]
    if name not in ("sin", "cos", "tan"):  # increasing
        return value(name, (a,), p)[0], value(name, (b,), p)[1]
    turns = range(_quarter_turns(a) + (a != 0), _quarter_turns(b) + 1)  # the k with a <= k pi/2 <= b
    if name == "tan":
        if any(k % 2 for k in turns[:2]):
            raise AssertionError("a pole of the tangent lies in the interval")
        return value(name, (a,), p)[0], value(name, (b,), p)[1]
    first, last = value(name, (a,), p), value(name, (b,), p)
    lo, hi = min(first[0], last[0]), max(first[1], last[1])
    top = 1 if name == "sin" else 0  # sin(k pi/2) = 1 for k = 1 mod 4, cos(k pi/2) = 1 for k = 0 mod 4
    if any(k % 4 == top for k in turns[:4]):
        hi = 1 << p
    if any(k % 4 == top + 2 for k in turns[:4]):
        lo = -(1 << p)
    return lo, hi


# --- Expressions ---------------------------------------------------------------------------------

Tree = tuple[Any, ...]


def tree_enclosure(tree: Tree, w: int) -> Pair:
    """An enclosure of the expression at scale ``w``, every step rounded outward."""
    name, args = tree[0], tree[1:]
    if name == "q":
        return _of(args[0], w)
    if not args or name in ("exp", "ln", "sin", "cos", "tan", "atan") and args[0][0] == "q":
        return enclosure(name, tuple(a[1] for a in args), w)
    pairs = [tree_enclosure(a, w) for a in args]
    if name in ("add", "sub", "mul", "div"):
        a, b = pairs
        if name == "add":
            return a[0] + b[0], a[1] + b[1]
        if name == "sub":
            return a[0] - b[1], a[1] - b[0]
        return _mul(a, b, w) if name == "mul" else _div(a, b, w)
    if name == "sqrt":
        return _sqrt(pairs[0], w)
    if name == "pow":
        x, y = pairs
        logs = _ln(Fraction(x[0], 1 << w), w)[0], _ln(Fraction(x[1], 1 << w), w)[1]
        product = _mul(logs, y, w)
        return _exp(Fraction(product[0], 1 << w), w)[0], _exp(Fraction(product[1], 1 << w), w)[1]
    lo, hi = pairs[0]
    if name in ("exp", "ln", "atan"):  # increasing
        return enclosure(name, (Fraction(lo, 1 << w),), w)[0], enclosure(name, (Fraction(hi, 1 << w),), w)[1]
    sin, cos = _sin_cos(Fraction(lo, 1 << w), w)  # both move at most as much as their argument
    sin, cos = (sin[0] - (hi - lo), sin[1] + (hi - lo)), (cos[0] - (hi - lo), cos[1] + (hi - lo))
    return sin if name == "sin" else cos if name == "cos" else _div(sin, cos, w)


def optimal_tree(tree: Tree, p: int) -> Pair:
    """The floor and the ceiling of ``2**p`` times the value, which must not be a multiple of ``2**-p``."""
    guard = 64 + isqrt(p)
    while guard < 1 << 16:
        lo, hi = tree_enclosure(tree, p + guard)
        lo, hi = lo >> guard, -(-hi >> guard)
        if hi - lo <= 1:
            return lo, hi
        guard *= 2
    raise ArithmeticError("the value may be a multiple of the unit of the scale")


def _rounded(num: int, den: int, mode: str) -> int:
    """``num / den`` as an integer: ties toward +infinity for ``nearest``, as ``NLPReal.digits`` does."""
    if mode == "floor" or mode == "truncate" and num >= 0:
        return num // den
    if mode in ("ceil", "truncate"):
        return -(-num // den)
    return (2 * num + den) // (2 * den)


def decimal(tree: Tree, places: int, mode: str) -> str:
    """The value with ``places`` decimals. It must not lie on a boundary of the rounding."""
    w = places * 10 // 3 + 64
    while w < 1 << 20:
        ends = {_rounded(end * 10**places, 1 << w, mode) for end in tree_enclosure(tree, w)}
        if len(ends) == 1:
            v = ends.pop()
            raw = str(abs(v)).rjust(places + 1, "0")
            return ("-" if v < 0 else "") + (f"{raw[:-places]}.{raw[-places:]}" if places else raw)
        w *= 2
    raise ArithmeticError("the value may lie on a boundary of the rounding")


@lru_cache(maxsize=1)
def _long_pi() -> int:
    """``floor(2**6000 pi)``, for arguments next to the multiples of ``pi/2``."""
    return enclosure("pi", (), 6000)[0]


def boxes(name: str, rng: random.Random, p: int, count: int) -> Iterator[Dyadic]:
    """Up to ``count`` arguments ``(lo, hi, bits)`` of the function ``name`` at scale ``p``: tiny, huge and wide ones, with few
    significant bits, next to 1 or, for the trigonometric ones, to a multiple of ``pi/2``, and with sizes about a whole number of
    64-bit limbs."""
    for _ in range(count):
        e = rng.choice((0, 1, 4, 20, max(0, p - 3), p, p + 32, p + 32, p + 90, 3 * p + 5))
        kind = rng.randrange(10 if name in ("sin", "cos", "sin_cos", "tan") and e < 5900 else 8)
        if kind < 4:
            lo = rng.getrandbits(max(1, e + rng.choice((-130, -64, -61, -40, -20, -9, -3, -1, 0, 1, 2, 5, 9, 62, 66))))
        elif kind == 4:  # a power of two, where the first terms of the series fall on the grid
            lo = 1 << rng.randrange(e + 4)
        elif kind == 5:  # next to 1
            lo = (1 << e) + rng.choice((-1, 1)) * rng.getrandbits(max(1, rng.randrange(e + 1)))
        elif kind > 7:  # next to a multiple of pi/2
            lo = rng.randrange(1, rng.choice((9, 1 << 40))) * _long_pi() >> (6001 - e)
            lo = max(0, lo + rng.choice((0, 0, 1, -1)) * rng.getrandbits(rng.randrange(1, e + 2)))
        else:  # few significant bits
            lo = rng.randrange(1, 50) << max(0, e - rng.randrange(6))
        width = rng.choice((0, 0, rng.randrange(1, 9), rng.getrandbits(rng.randrange(1, e // 2 + 3)), rng.getrandbits(rng.randrange(1, e + 4))))
        if name == "ln" or name == "pow":
            lo = max(1, lo)
        elif rng.random() < 0.45:
            lo = rng.choice((-lo, -lo, -width, -width // 2, 0))
        if name != "exp" or max(abs(lo), abs(lo + width)) >> e < 400:
            yield lo, lo + width, e


def powers(rng: random.Random, p: int, count: int) -> Iterator[tuple[Dyadic, Dyadic]]:
    """Up to ``count`` arguments of ``x**y`` at scale ``p``."""
    for x in boxes("pow", rng, p, count):
        f = rng.choice((0, 1, 2, 5, p + 32))
        lo = rng.getrandbits(max(1, f + rng.choice((-p, -9, 0, 1, 3)))) * rng.choice((1, -1))
        y = (lo, lo + rng.choice((0, 0, 1, 3, 1 << f)), f)
        size = max(abs(end.bit_length() - x[2]) for end in x[:2]) + 1
        if max(map(abs, y[:2])) * size >> f < 400:
            yield x, y
