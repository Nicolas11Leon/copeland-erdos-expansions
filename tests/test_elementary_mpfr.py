"""The elementary functions against MPFR, from 1,000 to 215,000 bits.

MPFR rounds correctly, so ``floor(2**p * f)`` and ``ceil(2**p * f)`` come from it with no error to bound. It checks the Python
reference and the native kernels at precisions where the exact oracle of ``tests/elementary_oracle.py`` takes too long. The
arguments have sizes from ``2**-300`` to ``2**300``, half of them about a whole number of 64-bit limbs: the first limb of such
a number has few bits. So does the first limb of every reduced argument of the kernels at about 200,000 bits, where they
halve it some 62 times. Skipped without gmpy2, which brings MPFR. ``CEEXP_FUZZ_EXAMPLES`` sets how many points.
"""

from __future__ import annotations

import os
import random
import unittest
from collections.abc import Callable
from typing import Any

from ceexp import _backend
from ceexp.compute import _elementary as elementary

try:
    import gmpy2
except ImportError:  # pragma: no cover - optional accelerator
    gmpy2 = None

EXAMPLES = int(os.environ.get("CEEXP_FUZZ_EXAMPLES", "40"))
NAMES = ("exp", "ln", "sin", "cos", "tan", "atan", "pow")
CAP = elementary.CAP

Point = tuple[int, int]  # n / 2**e


def _real(x: Point) -> Any:
    n, e = x
    bits = max(2, abs(n).bit_length())
    return gmpy2.context(precision=bits).div_2exp(gmpy2.mpfr(gmpy2.mpz(n), bits), e)


def _mpfr(name: str, args: tuple[Point, ...], p: int) -> tuple[int, int]:
    """The optimal ends of ``f`` at scale ``p``, from MPFR."""

    def value(precision: int, rounding: int) -> Any:
        ctx = gmpy2.context(precision=max(2, precision), round=rounding)
        return getattr(ctx, {"ln": "log"}.get(name, name))(*map(_real, args))

    size = value(64, gmpy2.RoundToNearest)
    e = gmpy2.get_exp(size) if size else 0
    ends = []
    for rounding, sign in ((gmpy2.RoundDown, 1), (gmpy2.RoundUp, -1)):
        n, s = map(int, value(p + (CAP if e > CAP else e + 64), rounding).as_mantissa_exp())
        s += p
        ends.append(n << s if s >= 0 else sign * (sign * n >> -s))
    return ends[0], ends[1]


def _points(rng: random.Random, name: str, p: int) -> tuple[Point, ...]:
    bits = rng.choice((1, 3, 20, 64, 300, p // 3, p + 9))
    size = rng.choice((rng.randrange(-300, 301), 64 * rng.randrange(-4, 5) + rng.randrange(-7, 3)))
    if name == "exp":
        size = min(size, 16)
    n, e = rng.getrandbits(bits) | 1 << bits - 1, bits - size
    n, e = n << max(0, -e), max(0, e)
    if name == "pow":
        # Results of at most about 2^16 bits before or after the point.
        f = rng.randrange(1, 90)
        y = rng.getrandbits(max(1, f + 16 - abs(size).bit_length())) | 1
        return (n, e), (rng.choice((y, -y)), f)
    return ((n if name == "ln" else rng.choice((n, -n)), e),)


@unittest.skipIf(gmpy2 is None, "gmpy2 is not installed")
class TestAgainstMPFR(unittest.TestCase):
    def check(self, enclosure: Callable[[str, tuple[Point, ...], int], tuple[int, int]]) -> None:
        for name in NAMES:
            rng = random.Random(f"mpfr {name}")
            scales = [int(1000 * 40 ** rng.random()) for _ in range(EXAMPLES)]
            for p in [*scales, rng.randrange(190_000, 215_000)]:
                args = _points(rng, name, p)
                if enclosure(name, args, p) != _mpfr(name, args, p):
                    sizes = [(n.bit_length(), e) for n, e in args]
                    self.fail(f"{name} at {p} bits, for arguments of (bits, scale) {sizes}")

    def test_python_reference(self) -> None:
        def enclosure(name: str, args: tuple[Point, ...], p: int) -> tuple[int, int]:
            boxes = [v for n, e in args for v in (n, n, e)]
            if name in ("sin", "cos"):
                lo, hi = elementary.sin_cos(*boxes, p)[name == "cos"]
            else:
                lo, hi = getattr(elementary, {"pow": "power"}.get(name, name))(*boxes, p)
            return int(lo), int(hi)

        self.check(enclosure)

    @unittest.skipUnless(_backend.HAS_RUST, "ceexp-core is not installed")
    def test_native_kernels(self) -> None:
        with _backend.force_backend("rust"):
            native = _backend.native()

        def enclosure(name: str, args: tuple[Point, ...], p: int) -> tuple[int, int]:
            boxes = [(n, n, e) for n, e in args]
            if name in ("sin", "cos"):
                lo, hi, _ = native.sin_cos_interval(*boxes, p)[name == "cos"]
            else:
                lo, hi, _ = getattr(native, {"pow": "pow_real"}.get(name, name) + "_interval")(*boxes, p)
            return lo, hi

        self.check(enclosure)


if __name__ == "__main__":
    unittest.main()
