"""Optimal enclosures of the elementary functions on dyadic intervals, with integers alone (ADR-0017).

The optimal enclosure of ``f`` on ``[a, b]`` at scale ``p`` is ``[floor(2**p min f), ceil(2**p max f)]``. It depends on
``f``, ``a``, ``b`` and ``p`` alone, so a faster algorithm never changes it. Every function takes two steps:

- a kernel evaluates ``f`` at one point ``n / 2**e``: it returns ``v``, ``u`` and ``w`` with ``|2**w f - v| < u``;
- each end is the integer on which ``v - u`` and ``v + u`` agree, with more bits until they do. They come to agree because
  ``f`` is transcendental at every dyadic point but one, by the theorem of Lindemann and Weierstrass, and that point is
  answered apart. Next to it ``f`` can lie within any distance of a multiple of ``2**-p``, and its first terms decide.

The second end of a narrow interval comes from the first one and the derivative, without another evaluation. An end past
``2**CAP`` keeps ``p + CAP`` significant bits: ``exp`` makes them astronomically long.

The comments count errors in units of the last place of the integer that they speak of."""

from __future__ import annotations

from collections.abc import Callable
from math import isqrt

from ceexp import _backend
from ceexp.compute import _splitting

Ends = tuple[int, int]

CAP = 128
KEEP = 1 << 22  # bits of ln 2 and of pi that stay between calls, at most: half a megabyte each
GRID = 64  # ln and atan have tables at the multiples of 1 / GRID, filled in as they are used
DIRECT = 640  # up to these bits they start from the table; past them they correct a guess with one exponential, or one sine and cosine
MPZ_BITS = 400  # from these bits on the kernels and the constants work with mpz where gmpy2 is in use
SPLIT = 2500, 10_000  # from these bits on, with int and with mpz, binary splitting takes the first bits of the argument of e**x and cos x,
SPLIT_REST = 32  # those before the place w / SPLIT_REST, and the rest goes by a series of few terms

_kept: dict[tuple[str, int], Ends] = {}  # constant -> (w, floor(2**w constant)), the finest so far


def _constant(name: str, w: int, i: int = 0) -> int:
    """``floor(2**w c)`` for ``c`` = ln 2 (``"ln2"``), pi (``"pi"``) and, with ``i > 0``, ``ln(1 + i / GRID)`` or ``atan(i / GRID)``."""
    have, value = _kept.get((name, i), (-1, 0))
    if have < w:
        have = max(w, min(w + (w >> 2) + 64, KEEP))
        extra = have.bit_length() + 8
        while True:
            lo, hi = _around(name, have + extra, i)
            value = lo >> extra
            if value == hi >> extra:
                break
            extra *= 2
        if have <= KEEP:
            _kept[name, i] = have, value
    return value >> (have - w)


def _around(name: str, w: int, i: int) -> Ends:
    """Bounds of ``2**w`` times a constant of ``_constant``."""
    if name in ("ln2", "pi"):
        from ceexp.compute import constants  # here, because constants.exp_interval uses this module

        iv = constants.ln2_interval(w) if name == "ln2" else constants.pi_interval(w)
        return iv.lo, iv.hi
    if name == "ln":
        v, m = _odd_series((i << w) // (2 * GRID + i), w, 1)
        return 2 * (v - m - 2), 2 * (v + m + 2)
    if 12 * i <= 5 * GRID:
        v, m = _odd_series((i << w) // GRID, w, -1)
    else:  # pi/4 less a smaller angle
        v, m = _odd_series((GRID - i << w) // (GRID + i), w, -1)
        v = (_constant("pi", w) >> 2) - v
    return v - m - 2, v + m + 2


def _root(x: int) -> int:
    """``isqrt(x)`` in the type of ``x``."""
    if type(x) is int:
        return isqrt(x)
    out: int = _backend.gmpy2.isqrt(x)
    return out


def _scaled(n: int, e: int, w: int) -> int:
    """``floor(2**w n / 2**e)``."""
    if w >= MPZ_BITS and _backend.gmpy2 is not None:
        n = _backend.gmpy2.mpz(n)
    return n << (w - e) if w >= e else n >> (e - w)


# --- Series and reductions in fixed point --------------------------------------------------------


def _steps(w: int) -> int:
    """How many times an argument is halved before its series at ``w`` bits."""
    return isqrt(w) // 2 + 2


def _split(t: int, w: int, turn: bool) -> tuple[_splitting.Wave, int, int] | None:
    """The value of ``_splitting.wave`` at ``t / 2**s``, the rest of it, and ``s``: no more than ``_steps(w)``, from 600 bits on. None where
    the series alone is faster."""
    zeros = w - t.bit_length()
    end = _splitting.SHORT + w // SPLIT_REST
    if w < SPLIT[type(t) is not int] or zeros >= end:
        return None
    s = max(0, _splitting.SHORT - zeros)
    return *_splitting.wave(t >> s, w, end, turn), s


def _exp(t: int, w: int, s: int) -> Ends:
    """``2**w exp(t / 2**w)`` for ``0 <= t <= 0.7 * 2**w`` and ``s >= 1``: ``(v, m)``, short by less than ``2**s m``."""
    parts = _split(t, w, False) if w >= SPLIT[0] else None
    if parts:
        wave, x, s = parts
    else:
        x = t >> s
    u = x * x >> w
    a = even = odd = 1 << w  # a: the terms of cosh, short by less than 2; odd: sinh(x) / x
    j = 0
    while a:
        j += 2
        a = (a * u >> w) // (j * (j - 1))
        even += a
        odd += a // (j + 1)
    v = even + (x * odd >> w)
    if parts:
        v = _splitting.real(wave, v, 0)
    for _ in range(s):
        v = v * v >> w
    return v, 2 * j + 10


def _versin(t: int, w: int, s: int) -> Ends:
    """``2**w (1 - cos(t / 2**w))`` for ``0 <= t <= 2**(w + s)`` and ``t <= 2**(w + 1)``: ``(u, m)``, off by less than ``4**s m``."""
    if w < SPLIT[0] or not (parts := _split(t, w, True)):
        y = t * t >> (w + 2 * s)
        a = plus = y >> 1
        minus = 0
        j = 2
        while a:
            a = (a * y >> w) // ((j + 1) * (j + 2))
            minus += a
            a = (a * y >> w) // ((j + 3) * (j + 4))
            plus += a
            j += 4
        u = plus - minus
        m = (j >> 1) + 4
    else:
        wave, x, s = parts
        cos, sin, m = _cos_sin(x, w)
        u = (1 << w) - _splitting.real(wave, cos, sin)
    for _ in range(s):  # 1 - cos 2x = 4 u - 2 u**2
        u = (u << 2) - (u * u >> (w - 1))
    return u, m


def _cos_sin(x: int, w: int) -> tuple[int, int, int]:
    """``2**w`` times the cosine and the sine of ``x / 2**w < 2**-SHORT``: off by less than the third number less 2."""
    u = -(x * x >> w)
    a = even = odd = 1 << w  # odd: sin(x) / x
    j = 0
    while a:
        j += 2
        a = (a * u >> w) // (j * (j - 1))
        even += a
        odd += a // (j + 1)
    return even, x * odd >> w, j + 2


def _sine(u: int, w: int, err: int) -> Ends:
    """``2**w sqrt(1 - (1 - u / 2**w)**2)``: ``(s, m)``, off by less than ``m`` when ``u`` is off by less than ``err``."""
    s = _root((u << (w + 1)) - u * u)
    return s, (err << (w + 1)) // s + 2 if s else isqrt(err << (w + 1)) + 2


def _odd_series(z: int, w: int, sign: int) -> Ends:
    """``2**w`` times ``atanh`` (``sign`` 1) or ``atan`` (-1) of ``z / 2**w`` for ``|z| <= 5/12 * 2**w``: off by less than the second."""
    y = sign * (z * z >> w)
    a = v = abs(z)
    j = 1
    while a:
        a = a * y >> w
        j += 2
        v += a // j
    return (v if z > 0 else -v), j + 3


def _ln(y: int, w: int) -> Ends:
    """``2**w ln(y / 2**w)`` for ``2**w <= y < 2**(w + 1)``: off by less than the second."""
    if w <= DIRECT:
        i = ((int(y) * GRID >> (w - 1)) - 2 * GRID + 1) >> 1  # the multiple of 1 / GRID next to y - 1
        a = int(y) * GRID
        b = GRID + i << w
        v, m = _odd_series((a - b << w) // (a + b), w, 1)
        return 2 * v + _constant("ln", w, i) if i else 2 * v, 2 * m + 4
    s = _steps(w)
    h = (w >> 2) + 16
    t = _scaled(max(0, _ln(y >> (w - h), h)[0]), h, w)  # any t near ln y will do: the series measures what it lacks
    v, m = _exp(t, w, s)
    c, j = _odd_series(((y - v) << w) // (y + v), w, 1)  # ln y - t = 2 atanh((y - e**t) / (y + e**t))
    return t + 2 * c, (m + 1 << s) + 2 * j + 2


def _angle(n: int, d: int, w: int) -> Ends:
    """``2**w`` times the angle of ``(d, n)`` for ``n, d >= 0``, the larger one in ``[2**(w - 1), 2**w]``: off by less than the second."""
    if w <= DIRECT:
        a, b = (int(d), int(n)) if n > d else (int(n), int(d))
        i = ((a * GRID << 1) // b + 1) >> 1  # the multiple of 1 / GRID next to a / b
        v, m = _odd_series((GRID * a - i * b << w) // (GRID * b + i * a), w, -1)  # turn (b, a) back by its angle
        if i:
            v += _constant("atan", w, i)
        return (_constant("pi", w) >> 1) - v if n > d else v, m + 5
    s = _steps(w) + 1
    h = (w >> 2) + 16
    t = _scaled(max(0, _angle(n >> (w - h), d >> (w - h), h)[0]), h, w)
    u, m = _versin(t, w, s)
    m <<= 2 * s
    sin, err = _sine(u, w, m)
    cos = (1 << w) - u
    c, j = _odd_series(((n * cos - d * sin) << w) // (d * cos + n * sin), w, -1)  # turn (d, n) back by t
    return t + c, 2 * (m + err) + j + 2


# --- Kernels at a point --------------------------------------------------------------------------
#
# Each one evaluates f at n / 2**e with about w bits after the point. When the caller gives a gap > 0, it also takes f to
# (n + gap) / 2**e by the derivative. (v, u, w', v2, u2): |2**w' f(first) - v| < u and |2**w' f(second) - v2| < u2.

Values = tuple[int, int, int, int, int]
Kernel = Callable[[int, int, int, int], Values]
Wave = tuple[int, int, int, int]  # sin, its error, cos, its error


def _reach(gap: int, e: int, w: int) -> int:
    """At least ``2**w gap / 2**e``."""
    return gap << (w - e) if w >= e else (gap >> (e - w)) + 1


def _exp_point(n: int, gap: int, e: int, w: int) -> Values:
    i = n >> e  # x < i + 1, so e**x < 2**(3 i / 2 + 2), and 2**(11 i / 8 + 2) for i < 0
    want = max(8, w + min(CAP, 3 * i // 2 + 2 if i >= 0 else 11 * i // 8 + 2))  # significant bits
    size = n.bit_length() - e
    kb = size + 1 if size > 0 else 1  # x = k ln 2 + r with |k| <= 2**kb
    s = _steps(want)
    g = s + isqrt(want).bit_length() + 5
    q = want + g
    k, r = divmod(_scaled(n, e, q + kb + 1), _constant("ln2", q + kb + 1))
    v, m = _exp(r >> (kb + 1), q, s)  # r is off by less than 2 units of q
    v >>= g
    u = ((m + 4) >> (g - s)) + 2
    w = want - int(k)
    if not gap:
        return v, u, w, v, u
    step = v * gap >> e  # e**(x + y) - e**x lies between y e**x and (y + y**2) e**x
    return v, u, w, v + step, 2 * u + 2 + ((step + u + 1) * gap >> e)


def _ln_point(n: int, gap: int, e: int, w: int) -> Values:
    """For ``n > 0``, and ``gap < 0`` as well."""
    size = n.bit_length()
    k = size - 1 - e  # x = 2**k y with 1 <= y < 2
    w += 8 if w <= DIRECT - 8 else _steps(w) + 8  # the exponential of the correction loses _steps(w) bits
    v, u = _ln(_scaled(n, size - 1, w), w)
    u += 3
    if k:
        kb = k.bit_length()
        v += k * _constant("ln2", w + kb) >> kb
    if not gap:
        return v, u, w, v, u
    step = (gap << w) // n  # ln(x + y) - ln x lies between y/x - (y/x)**2 and y/x, for y/x >= -1/2 too
    return v, u, w, v + step, u + 2 + ((abs(step) + 1) ** 2 >> w)


def _atan_point(n: int, gap: int, e: int, w: int) -> Values:
    """For ``n > 0``."""
    size = n.bit_length()
    w += max(0, e - size)
    w += 8 if w <= DIRECT - 8 else 2 * _steps(w) + 12  # the cosine of the correction loses twice _steps(w) bits
    b = max(size, e + 1)
    v, u = _angle(_scaled(n, b, w), _scaled(1, b - e, w), w)  # both are short by less than 1, and the angle by less than 3
    u += 3
    if not gap:
        return v, u, w, v, u
    c = max(0, e - w)
    f = e - c
    step = (gap << (w + 2 * f)) // (((1 << 2 * f) + (n >> c) ** 2) << e)  # y / (1 + x**2), off by less than y**2 / 2
    return v, u, w, v + step, u + 3 + (_reach(gap, e, w) ** 2 >> (w + 1))


def _angle_point(n: int, d: int, dn: int, dd: int, w: int) -> Values:
    """The angle in ``(0, pi)`` of ``(d, n)`` for ``n > 0``, and with ``dn`` or ``dd`` that of ``(d + dd, n + dn)``, much nearer to it than
    to 0."""
    w += 8 if w <= DIRECT - 8 else 2 * _steps(w) + 12  # as in _atan_point
    size = max(n.bit_length(), d.bit_length())
    a, b = _scaled(n, size, w), _scaled(abs(d), size, w)
    v, u = _angle(a, b, w)  # both are short by less than 1, and the angle is off by less than 3
    u += 3
    if d < 0:
        v = _constant("pi", w) - v
        u += 1
        b = -b
    if not dn and not dd:
        return v, u, w, v, u
    # The step is (d dn - n dd) / (d^2 + n^2), off by less than the square of |dz| / |z|, and dn / 2**size is off by less than 1.
    da, db = (_scaled(abs(x), size, w) * (1 if x > 0 else -1) for x in (dn, dd))
    step = (b * da - a * db << w) // (a * a + b * b)
    return v, u, w, v + step, u + 8 + (4 * (abs(da) + abs(db) + 2) ** 2 >> w)


def _sin_cos_point(n: int, gap: int, e: int, w: int) -> tuple[int, int, Wave, Wave | None]:
    """For ``n > 0``: the quarter turn ``floor(x / (pi/2))``, or -1 if these bits do not decide it, ``w'`` and the values at both
    points, the second one only when it lies in the same quarter."""
    size = n.bit_length() - e
    s = _steps(w) + 1
    if size < 0:  # below 1/2 there is no turn to take off, and the sine is small: it takes as many bits more
        s = max(0, s + size)
        w += 2 * s - size + 8
        t = near = _scaled(n, e, w)
        q = 0
        same = gap > 0  # 1/2 and a gap below 1 are far from pi/2
    else:
        w += 2 * s + 8
        g = size + 2
        half = _constant("pi", w + g - 1)
        q, r = divmod(_scaled(n, e, w + g), half)  # r is off by less than q + 1 <= 2**size
        margin = 1 << size
        if not margin <= r <= half - margin:
            return -1, w, (0, 0, 0, 0), None
        same = gap > 0 and r + _reach(gap, e, w + g) <= half - margin
        t = r >> g
        near = min(r, half - r) >> g
    if 3 * near.bit_length() <= 2 * w:  # so close to a multiple of pi/2, sin z = z and cos z = 1 - z**2/2, and no series is needed
        sin, cos, err, m = near, (1 << w) - (near * near >> w + 1), 3, 3
        if near != t:  # it is the next one
            sin, cos = cos, sin
    else:
        u, m = _versin(t, w, s)
        m = (m << 2 * s) + 2
        cos = (1 << w) - u
        sin, err = _sine(u, w, m)
    if q & 1:
        sin, err, cos, m = cos, m, -sin, err
    if q & 2:
        sin, cos = -sin, -cos
    first = sin, err, cos, m
    if not same:
        return int(q), w, first, None
    m2 = err + m + 2 + (_reach(gap, e, w) ** 2 >> (w + 1))
    return int(q), w, first, (sin + (cos * gap >> e), m2, cos - (sin * gap >> e), m2)


def _tangent(at: Wave, w: int) -> tuple[int, int]:
    """``2**w sin / cos`` and a bound of its error, which is 0 if the cosine may be 0."""
    sin, a, cos, b = at
    left = abs(cos) - b
    if left <= 0:
        return 0, 0
    v = (sin << w) // cos
    return v, ((a << w) + (abs(v) + 1) * b) // left + 2


# --- Ends ----------------------------------------------------------------------------------------


def _ends(v: int, u: int, w: int, p: int) -> Ends | None:
    """The multiples of the unit below and above ``f`` for ``|2**w f - v| < u``, or None if that does not decide them."""
    z = max(0, v.bit_length() - w - CAP)
    d = w - p + z
    if d < 0:
        return None
    m = (v - u) >> d  # the powers of two past 2**CAP are multiples of the unit, so f is on the side of them that v is
    if m != (v + u) >> d:
        return None
    m = int(m)
    return m << z, (m + 1) << z


def _near(base: int, low: int, high: int, scale: int, p: int) -> Ends | None:
    """The ends when ``f`` lies strictly between ``base + low`` and ``base + high`` over ``2**scale``, if that decides them."""
    d = scale - p
    a, b = base + low, base + high
    lo, hi = (a >> d, -(-b >> d)) if d >= 0 else (a << -d, b << -d)
    return (lo, hi) if hi - lo == 1 else None


def _tiny(name: str, n: int, e: int, p: int) -> Ends | None:
    """The ends at ``x = n / 2**e``, or at ``1 + x`` for ``ln``, for ``0 < |x| < 1/4``, if the first terms of ``f`` decide them:

    ``exp x = 1 + x + x**2/2 + r`` and ``sin x = x - r`` with ``r`` between ``x**3/8`` and ``x**3/4``; ``tan x = x + r``,
    ``atan x = x - r`` and ``ln(1 + x) = x - x**2/2 + r`` with ``r`` between ``x**3/4`` and ``x**3/2``; and
    ``cos x = 1 - x**2/2 + r`` with ``r`` between ``x**4/32`` and ``x**4/16``."""
    size = n.bit_length() - e  # |x| < 2**size
    if name == "cos":
        if 2 * size <= -p:
            return (1 << p) - 1, 1 << p
        k = n**4
        return _near(((1 << 2 * e + 1) - n * n) << 2 * e + 4, k, 2 * k, 4 * e + 5, p)
    if size < -p:  # f is less than a unit away from its value at x = 0
        m = (1 << p if name == "exp" else 0) - (n < 0)
        return m, m + 1
    k = n * n * n
    if name == "exp":
        base = ((1 << 2 * e + 1) + (n << e + 1) + n * n) << e + 2
    elif name == "ln":
        base = ((n << e + 1) - n * n) << e + 2
        k *= 2
    else:
        base = n << 2 * e + 3
        k *= {"sin": -1, "tan": 2, "atan": -2}[name]
    return _near(base, min(k, 2 * k), max(k, 2 * k), 3 * e + 3, p)


def _tiny_first(size: int, e: int, p: int, g: int) -> bool:
    """Whether the first terms come before the kernel: at once below ``2**-p``, where they need no arithmetic, and otherwise for
    all but a long argument, which is first tried with as many bits as a short one needs."""
    return size < -p or g > 16 or e <= 4 * p + 256


def _past_one(n: int, e: int) -> int | None:
    """``n - 2**e`` for ``n / 2**e`` in ``[1/2, 2)``, and None elsewhere: ``2**e`` has ``e`` bits, and ``n`` may be short."""
    return n - (1 << e) if 0 <= n.bit_length() - e <= 1 else None


def _narrow(gap: int, e: int, p: int) -> int:
    """The gap if ``2**-e`` times it is so short that its square is far below ``2**-p``, or 0."""
    return gap if 2 * (gap.bit_length() - e) + 8 < -p else 0


def _increasing(name: str, kernel: Kernel, lo: int, hi: int, e: int, p: int, value: int = 0) -> Ends:
    """The ends for an increasing ``f`` with the value ``value / 2**p`` at 0, or at 1 for ``ln``, transcendental at every other
    dyadic point."""

    def away(n: int) -> int | None:
        """How far ``n / 2**e`` lies from that point, over ``2**e``, or None if that is 1/2 or more."""
        return _past_one(n, e) if name == "ln" else n

    def at(n: int, gap: int) -> tuple[int, int | None]:
        """The end below ``f(n / 2**e)`` and the one above ``f((n + gap) / 2**e)``, None where it takes an evaluation of its own."""
        x = away(n)
        size = 0 if x is None else x.bit_length() - e
        near = x if size < -1 and 3 * size <= -p else None
        second = gap and _narrow(gap, n.bit_length() - 1 if name == "ln" else e, p)  # ln takes the relative gap
        g = 16
        while True:
            if near is not None and _tiny_first(size, e, p, g):
                ends = _tiny(name, near, e, p)
                if ends is not None:
                    return ends[0], None if gap else ends[1]
            v, u, w, v2, u2 = kernel(n, second, e, p + g)
            ends = _ends(v, u, w, p)
            if ends is not None:
                if gap:
                    last = _ends(v2, u2, w, p) if second else None
                    return ends[0], None if last is None else last[1]
                return ends
            g *= 4

    low, high = at(lo, hi - lo) if away(lo) != 0 else (value, None)
    if high is None:
        high = at(hi, 0)[1] if away(hi) != 0 else value
        assert high is not None
    return low, high


def exp(lo: int, hi: int, e: int, p: int) -> Ends:
    if lo >> e >= -p - 2:
        return _increasing("exp", _exp_point, lo, hi, e, p, 1 << p)
    # below that, e**x < 2**-p
    return 0, _increasing("exp", _exp_point, hi, hi, e, p, 1 << p)[1] if hi >> e >= -p - 2 else 1


def ln(lo: int, hi: int, e: int, p: int) -> Ends:
    """For ``lo > 0``."""
    return _increasing("ln", _ln_point, lo, hi, e, p)


def atan(lo: int, hi: int, e: int, p: int) -> Ends:
    if lo < 0:  # an odd function
        a, b = atan(max(0, -hi), -lo, e, p)
        return -b, -a if hi <= 0 else atan(0, hi, e, p)[1]
    return _increasing("atan", _atan_point, lo, hi, e, p)


def atan2(y: Ends, x: Ends, p: int) -> Ends:
    """The angles of the points ``(x, y)`` of a box, in ``(-pi, pi]``, for ends in any common unit.

    ``ValueError`` if the box holds 0, or points under the negative axis with others on it or above."""
    if y[1] < 0:
        a, b = atan2((-y[1], -y[0]), x, p)
        return -b, -a
    if y[0] < 0:
        if x[0] <= 0:
            raise ValueError("the box reaches the negative real axis from both sides")
        return -atan2((0, -y[0]), x, p)[1], atan2((0, y[1]), x, p)[1]
    if y[0] == 0 and x[0] <= 0 <= x[1]:
        raise ValueError("the angle of a box that holds 0")

    def half_turns(k: int) -> Ends:
        """The ends of ``k pi / 2``."""
        if not k:
            return 0, 0
        v = int(_constant("pi", p + 1) >> (3 - k))
        return v, v + 1

    def at(n: int, d: int, dn: int, dd: int) -> tuple[int, int | None]:
        """The end below the angle of ``(d, n)`` and the one above that of ``(d + dd, n + dn)``, None where it takes an evaluation."""
        step = bool(dn or dd)
        if not n or not d:
            low, high = half_turns(0 if d > 0 else 1 if n else 2)
            return low, None if step else high
        size = n.bit_length() - d.bit_length()  # n / |d| < 2**(size + 1)
        if d > 0 and size + 1 <= -p:
            return 0, None if step else 1
        far = max(abs(dn), abs(dd)).bit_length() - max(n.bit_length(), d.bit_length())
        close = step and 2 * far + 8 < -p
        g = 16
        while True:
            v, u, w, v2, u2 = _angle_point(n, d, dn if close else 0, dd if close else 0, p + g)
            ends = _ends(v, u, w, p)
            if ends is None and d > 0 and size < -2 and 3 * (size + 1) <= -p:
                # The angle lies between t - t**3 / 2 and t - t**3 / 4, for t = n / d.
                cube = d * d * d
                low = (n * (2 * d * d - n * n) << p) // (2 * cube)
                if n * (4 * d * d - n * n) << p <= (low + 1) * 4 * cube:
                    ends = low, low + 1
            if ends is not None:
                if not step:
                    return ends
                last = _ends(v2, u2, w, p) if close else None
                return ends[0], None if last is None else last[1]
            g *= 4

    # Above the axis the angle falls with x; it grows with y on the right, and falls on the left.
    first = y[0] if x[1] > 0 else y[1], x[1]
    last = y[1] if x[0] >= 0 else y[0], x[0]
    low, high = at(*first, last[0] - first[0], last[1] - first[1])
    if high is None:
        high = at(*last, 0, 0)[1]
        assert high is not None
    return low, high


def _by_one(v: int, other: int, w: int, p: int) -> Ends | None:
    """The ends of the sine or the cosine that is ``v``, when the other one is below ``2**-t`` with ``2 * t >= p``: this one lies
    strictly between ``1 - 4**-t`` and 1, or between their opposites. The ends of the other one are known, so 0 is not within its
    error, and its value is below twice ``other``."""
    if 2 * (w - 1 - other.bit_length()) < max(p, 2):
        return None
    one = 1 << p
    return (one - 1, one) if v > 0 else (-one, 1 - one)


def _wave_ends(at: Wave, w: int, p: int) -> tuple[Ends, Ends] | None:
    """The ends of the sine and the cosine, or None if their values do not decide them."""
    sin, a, cos, b = at
    s, c = _ends(sin, a, w, p), _ends(cos, b, w, p)
    if s is None:
        s = _by_one(sin, cos, w, p)
    elif c is None:
        c = _by_one(cos, sin, w, p)
    return None if s is None or c is None else (s, c)


def _wave(n: int, gap: int, e: int, p: int) -> tuple[int, Ends, Ends, tuple[Ends, Ends] | None]:
    """The quarter turn of ``n / 2**e >= 0`` and the ends of its sine and cosine. Then those of ``(n + gap) / 2**e``, or None where
    they take an evaluation of their own."""
    if not n:
        at = (0, 0), (1 << p, 1 << p)
        return 0, *at, None if gap else at
    size = n.bit_length() - e
    near = size < -1 and 3 * size <= -p
    second = gap and _narrow(gap, e, p)
    g = 16
    while True:
        if near and _tiny_first(size, e, p, g):
            s, c = _tiny("sin", n, e, p), _tiny("cos", n, e, p)
            if s is not None and c is not None:
                return 0, s, c, None if gap else (s, c)
        q, w, first, last = _sin_cos_point(n, second, e, p + g)
        if q >= 0:
            ends = _wave_ends(first, w, p)
            if ends is not None:
                return q, *ends, ends if not gap else None if last is None else _wave_ends(last, w, p)
        g *= 4


def sin_cos(lo: int, hi: int, e: int, p: int) -> tuple[Ends, Ends]:
    if lo < 0:  # the sine is odd and the cosine even
        (a, b), (c, d) = sin_cos(max(0, -hi), -lo, e, p)
        if hi <= 0:
            return (-b, -a), (c, d)
        (a2, b2), (c2, d2) = sin_cos(0, hi, e, p)
        return (min(-b, a2), max(-a, b2)), (min(c, c2), max(d, d2))
    one = 1 << p
    if (hi - lo).bit_length() > e + 3:  # 8 or more, and a turn is less
        return (-one, one), (-one, one)
    q, (a, b), (c, d), last = _wave(lo, hi - lo, e, p)
    q2 = q
    if last is None:
        q2, sin, cos, _ = _wave(hi, 0, e, p)
        last = sin, cos
    (a2, b2), (c2, d2) = last
    a, b, c, d = min(a, a2), max(b, b2), min(c, c2), max(d, d2)
    for k in range(q + 1, q2 + 1):  # at the multiples of pi/2 inside, one of the two is 1 or -1
        k &= 3
        if k == 0:
            d = one
        elif k == 1:
            b = one
        elif k == 2:
            c = -one
        else:
            a = -one
    return (a, b), (c, d)


def tan(lo: int, hi: int, e: int, p: int) -> Ends:
    """``ZeroDivisionError`` if a pole lies in the interval."""
    if lo < 0:  # an odd function
        a, b = tan(max(0, -hi), -lo, e, p)
        return -b, -a if hi <= 0 else tan(0, hi, e, p)[1]

    def at(n: int, gap: int) -> tuple[int, int, int | None]:
        """The quarter turn of ``n / 2**e``, the end below its tangent and the one above that of ``(n + gap) / 2**e``, or None."""
        if not n:
            return 0, 0, None if gap else 0
        size = n.bit_length() - e
        near = size < -1 and 3 * size <= -p
        second = gap and _narrow(gap, e, p)
        g = 16
        more = 0
        while True:
            if near and _tiny_first(size, e, p, g):
                ends = _tiny("tan", n, e, p)
                if ends is not None:
                    return 0, ends[0], None if gap else ends[1]
            q, w, first, last = _sin_cos_point(n, second, e, p + g + more)
            if q >= 0:
                lost = w - abs(first[2]).bit_length()  # a cosine of 2**-lost takes 2 lost bits from the quotient
                lost = min(2 * lost, lost + CAP)
                if lost > more + 4:
                    more = lost
                    continue
                v, u = _tangent(first, w)
                ends = _ends(v, u, w, p) if u else None
                if ends is not None:
                    if not gap:
                        return q, ends[0], ends[1]
                    v, u = _tangent(last, w) if last is not None else (0, 0)
                    other = _ends(v, u, w, p) if u else None
                    return q, ends[0], None if other is None else other[1]
            g *= 4

    q, low, high = at(lo, hi - lo)
    if high is None:
        q2, _, high = at(hi, 0)
        if high is None or (q + 1) // 2 != (q2 + 1) // 2:  # an odd multiple of pi/2 between the two
            raise ZeroDivisionError("interval divisor contains zero")
    return low, high


def _exact_power(n: int, e: int, y: int, f: int, p: int) -> Ends | None:
    """The ends at ``x**(y / 2**f)`` for ``x = n / 2**e > 0`` when that is a dyadic number of at most about ``2 (p + CAP)`` bits."""
    k = (n & -n).bit_length() - 1
    n >>= k
    k -= e  # x = n 2**k with n odd
    if not y or n == 1 and not k:
        return 1 << p, 1 << p
    r = min(f, (y & -y).bit_length() - 1)
    y >>= r
    f -= r  # the exponent is y / 2**f with y odd, or f = 0
    if k and (k & -k).bit_length() <= f:  # 2**f does not divide k
        return None
    if f > 64 and n != 1:  # x has fewer than 2**64 bits, so past 64 square roots only a power of two is left
        return None
    k = (k >> f) * y
    if n != 1:
        if y < 0:
            return None
        for _ in range(f):
            root = isqrt(n) if n & 7 == 1 else 0  # an odd square is 1 modulo 8
            if root * root != n:
                return None
            n = root
        if n != 1:
            if y * (n.bit_length() - 1) >= p + CAP:  # more bits than an end keeps
                return None
            n **= y
    z = max(0, n.bit_length() + k - CAP)  # the value is n 2**k
    d = k + p - z
    if d >= 0:
        return n << d + z, n << d + z
    if -d >= n.bit_length():
        return 0, 1
    m = n >> -d
    return m << z, m + (m << -d != n) << z


def power(lo: int, hi: int, e: int, y_lo: int, y_hi: int, f: int, p: int) -> Ends:
    """The ends for ``x**y`` with ``x`` in ``[lo, hi] / 2**e``, ``lo > 0``, and ``y`` in ``[y_lo, y_hi] / 2**f``."""

    def side(x: int) -> int:
        """A number with the sign of ``ln(x / 2**e)``."""
        away = _past_one(x, e)
        return x.bit_length() - e if away is None else away

    def at(x: int, y: int, x2: int, y2: int) -> tuple[int, int | None]:
        """The end below ``x**y``, and the one above ``x2**y2``, not less than it, or None where it takes an evaluation of its own."""
        point = x == x2 and y == y2
        ends = _exact_power(x, e, y, f, p)
        if ends is not None:
            return ends[0], ends[1] if point else None
        grows = (y > 0) == (side(x) > 0)
        size = y.bit_length() - f
        long = abs(x.bit_length() - e) + 1  # |ln x| < long
        away = _past_one(x, e)
        log = long.bit_length() if away is None else away.bit_length() - e + 1  # |ln x| < 2**log, as |ln x| <= 2 |x - 1| from 1/2 on
        if log + size < -p:  # |y ln x| < 2**-(p + 1)
            return (1 << p) - (not grows), (1 << p) + grows if point else None
        k = min(CAP, (abs(y) * long >> f) + 1) if grows else 0  # x**y < 2**k, or it is past the cap
        gap = x2 - x
        part = gap.bit_length() - x.bit_length() + 1 if gap else -p - f - 9  # |gap / x| < 2**part
        # y2 ln x2 - y ln x < 2**(wide + 2), by the steps in x and in y
        wide = max(part + max(abs(y), abs(y2)).bit_length(), abs(y2 - y).bit_length() + long.bit_length()) - f
        both = not point and part < 0 and 2 * wide + 12 < -p
        if not both:
            gap = 0
        g = 16
        while True:
            a, a_err, w, b, b_err = _ln_point(x, gap, e, p + g + k + max(0, size) + 4)
            t = y * a
            step = max(0, y2 * b - t) if both else 0
            v, u, w2, v2, u2 = _exp_point(t, step, w + f, p + g)
            ends = _ends(v, u + ((v + u) * abs(y) * a_err >> (w + f - 1)) + 1, w2, p)
            if ends is not None:
                if point:
                    return ends
                last = _ends(v2, u2 + ((v2 + u2) * (abs(y) * a_err + abs(y2) * b_err) >> (w + f - 1)) + 1, w2, p) if both else None
                return ends[0], None if last is None else last[1]
            g *= 4

    # y ln x is monotone in x and in y, so its extremes are at corners
    first, last = side(lo), side(hi)
    if y_lo >= 0:
        low = [(lo, y_lo if first >= 0 else y_hi)]
        high = [(hi, y_hi if last >= 0 else y_lo)]
    elif y_hi <= 0:
        low = [(hi, y_lo if last >= 0 else y_hi)]
        high = [(lo, y_hi if first >= 0 else y_lo)]
    else:
        low = [(x, y) for x, y, there in ((hi, y_lo, last > 0), (lo, y_hi, first < 0)) if there] or [(lo, y_lo)]
        high = [(x, y) for x, y, there in ((hi, y_hi, last > 0), (lo, y_lo, first < 0)) if there] or [(lo, y_lo)]
    if len(low) == len(high) == 1:
        a, b = at(*low[0], *high[0])
        if b is None:
            b = at(*high[0], *high[0])[1]
            assert b is not None
        return a, b
    return min(at(x, y, x, y)[0] for x, y in low), max(at(x, y, x, y)[1] or 0 for x, y in high)
