#!/usr/bin/env python3
"""Fingerprints of large divisions computed with CPython's ``int`` (#300).

They are the independent oracle of the division of ``ceexp_core``'s integer engine on
operands too long for the schoolbook arithmetic of its tests (next to ``dashu-int`` until
#303). The Rust test ``divisions_match_cpython`` in
``rust/ceexp_core/tests/properties.rs`` builds the same operands from the same SplitMix64
stream and divides them with the engine. It then compares the fingerprint of each quotient
and remainder with the ones this script prints.

For each length of ``n`` limbs (10^5, 10^6 and 10^7 decimal digits by default), the stream
starts again from the seed ``0x300``. Its first ``2n`` limbs are the numerator ``a`` and its
next ``n`` are the divisor ``d``, little-endian. The divisions are Python's ``divmod`` of
``a`` by ``d``, of ``-a`` by ``d``, and of ``a`` by the low ``ceil(n / 7)`` limbs of ``d``,
which make a quotient six times as long as its divisor.

The fingerprint of a quotient or remainder reads its magnitude as little-endian limbs of 64
bits, up to its top nonzero limb, and folds them from the lowest with
``h = h K + limb mod 2^64``, where ``K = 0x9E3779B97F4A7C15``. Every limb changes it, since
``K`` is odd.

CPython 3.12 divides large integers by a recursive method in ``_pylong``, over products by
Karatsuba's method, so the divisions of 10^7 digits take minutes.
"""

from __future__ import annotations

import argparse
import struct
import time

MASK = (1 << 64) - 1
GOLDEN = 0x9E3779B97F4A7C15
SEED = 0x300
# 10^5, 10^6 and 10^7 decimal digits, in limbs of 64 bits.
DEFAULT_LENGTHS = (5_191, 51_906, 519_052)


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


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "lengths",
        nargs="*",
        type=int,
        default=DEFAULT_LENGTHS,
        help="divisor lengths in limbs (default: 10^5, 10^6 and 10^7 digits)",
    )
    args = parser.parse_args()
    for n in args.lengths:
        start = time.perf_counter()
        state, a = splitmix64(SEED, 2 * n)
        _, d = splitmix64(state, n)
        x, y = from_limbs(a), from_limbs(d)
        short = from_limbs(d[: -(-n // 7)])
        prints = []
        for num, den in ((x, y), (-x, y), (x, short)):
            q, r = divmod(num, den)
            prints += [fingerprint(q), fingerprint(r)]
        elapsed = time.perf_counter() - start
        values = ", ".join(f"0x{h:016x}" for h in prints)
        print(f"    ({n:_}, [{values}]), // {elapsed:.1f} s")


if __name__ == "__main__":
    main()
