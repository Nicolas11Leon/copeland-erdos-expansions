#!/usr/bin/env python3
"""Fingerprints of large gcds, roots and modular powers computed with CPython's ``int`` (#301).

They are the independent oracle of the gcd, the roots and the modular powers of
``ceexp_core``'s integer engine on operands too long for the schoolbook arithmetic of its
tests (next to ``dashu-int`` until #303). The Rust test
``gcds_roots_and_powers_match_cpython`` in ``rust/ceexp_core/tests/properties.rs`` builds the
same operands from the same SplitMix64 stream and computes them with the engine. It then
compares the fingerprint of each result with the ones this script prints.

For each length of ``n`` limbs (10^5 and 10^6 decimal digits by default), the stream starts
again from the seed ``0x301``. Its first ``n`` limbs are ``x``, its next ``n`` are ``y`` and
its next ``ceil(n / 4)`` are ``c``, little-endian. The results are ``gcd(x, y)``, ``gcd(x c,
y c)``, ``isqrt(x y)``, and the floors of the cube and seventh roots of ``x y``. Python has no
root of a higher order than 2, so ``iroot`` below finds it by Newton's iteration from above and
checks that ``r^k <= a < (r + 1)^k``.

For each length of ``m`` limbs of the modular powers (64 and 128 by default), the stream starts
again from the seed ``0x302``. Its first ``2m`` limbs are the base ``b``, its next ``m`` the
exponent ``e`` and its next ``m`` the number ``d``. The results are ``pow(b, e, d | 1)`` and
``pow(-b, e, (d & ~1) << 70)``: an odd modulus, and an even one with at least 71 factors 2.

The fingerprint of a result reads its magnitude as little-endian limbs of 64 bits, up to its
top nonzero limb, and folds them from the lowest with ``h = h K + limb mod 2^64``, where
``K = 0x9E3779B97F4A7C15``. Every limb changes it, since ``K`` is odd.
"""

from __future__ import annotations

import argparse
import math
import struct
import time

MASK = (1 << 64) - 1
GOLDEN = 0x9E3779B97F4A7C15
SEED_ROOTS = 0x301
SEED_POWERS = 0x302
# 10^5 and 10^6 decimal digits, in limbs of 64 bits.
DEFAULT_LENGTHS = (5_191, 51_906)
DEFAULT_MODULI = (64, 128)


def splitmix64(state: int, count: int) -> tuple[int, list[int]]:
    """The next ``count`` values of SplitMix64 from ``state``, and the state after them."""
    out = []
    for _ in range(count):
        state = (state + GOLDEN) & MASK
        z = state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
        out.append(z ^ (z >> 31))
    return state, out


def from_limbs(limbs: list[int]) -> int:
    """The natural number whose little-endian limbs of 64 bits are ``limbs``."""
    return int.from_bytes(struct.pack(f"<{len(limbs)}Q", *limbs), "little")


def fingerprint(x: int) -> int:
    """The fingerprint of the magnitude of ``x``, as the module docstring defines it."""
    data = abs(x).to_bytes((abs(x).bit_length() + 7) // 8, "little")
    data += b"\0" * (-len(data) % 8)
    h = 0
    for (limb,) in struct.iter_unpack("<Q", data):
        h = (h * GOLDEN + limb) & MASK
    return h


def iroot(a: int, k: int) -> int:
    """``floor(a^(1/k))`` for ``a >= 0`` and ``k >= 1``, by Newton's iteration from above.

    ``2^ceil(bits(a) / k)`` exceeds the root, and from above every step stays at the root or
    above and decreases until the root, where the next step would not decrease.
    """
    if a < 2:
        return a
    x = 1 << -(-a.bit_length() // k)
    while True:
        y = ((k - 1) * x + a // x ** (k - 1)) // k
        if y >= x:
            break
        x = y
    assert x**k <= a < (x + 1) ** k
    return x


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--lengths",
        nargs="*",
        type=int,
        default=DEFAULT_LENGTHS,
        help="lengths of x and y in limbs (default: 10^5 and 10^6 digits)",
    )
    parser.add_argument(
        "--moduli",
        nargs="*",
        type=int,
        default=DEFAULT_MODULI,
        help="lengths of the moduli in limbs (default: 64 and 128)",
    )
    args = parser.parse_args()
    for n in args.lengths:
        start = time.perf_counter()
        state, xs = splitmix64(SEED_ROOTS, n)
        state, ys = splitmix64(state, n)
        _, cs = splitmix64(state, -(-n // 4))
        x, y, c = from_limbs(xs), from_limbs(ys), from_limbs(cs)
        xy = x * y
        results = [
            math.gcd(x, y),
            math.gcd(x * c, y * c),
            math.isqrt(xy),
            iroot(xy, 3),
            iroot(xy, 7),
        ]
        elapsed = time.perf_counter() - start
        values = ", ".join(f"0x{fingerprint(r):016x}" for r in results)
        print(f"    ({n:_}, [{values}]), // roots, {elapsed:.1f} s")
    for m in args.moduli:
        start = time.perf_counter()
        state, bs = splitmix64(SEED_POWERS, 2 * m)
        state, es = splitmix64(state, m)
        _, ds = splitmix64(state, m)
        b, e, d = from_limbs(bs), from_limbs(es), from_limbs(ds)
        results = [pow(b, e, d | 1), pow(-b, e, (d & ~1) << 70)]
        elapsed = time.perf_counter() - start
        values = ", ".join(f"0x{fingerprint(r):016x}" for r in results)
        print(f"    ({m}, [{values}]), // powers, {elapsed:.1f} s")


if __name__ == "__main__":
    main()
