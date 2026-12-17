#!/usr/bin/env python3
"""Fingerprints of large radix conversions computed with CPython's ``int`` (#302).

They are the independent oracle of the radix conversions of ``ceexp_core``'s integer engine
on numbers too long for the schoolbook arithmetic of its tests (next to ``dashu-int`` until
#303). The Rust test ``radix_conversions_match_cpython`` in
``rust/ceexp_core/tests/properties.rs`` builds the same numbers and digit strings from the
same SplitMix64 stream and converts them with the engine. It then compares the fingerprint of
each result with the ones this script prints.

Digits. For each length of ``n`` limbs, the stream starts again from the seed ``0x1302``, and
its first ``n`` limbs, little-endian, are the number ``x``. The script writes ``x`` in each
radix of the list that goes with ``n``, in upper case, and then ``-x`` in base 10, and joins
the texts with newlines. CPython writes bases 2, 8, 10 and 16 itself; the other radixes are
written here by halves, dividing by the powers ``radix^(2^j)``, and every such text is read
back with ``int(text, radix)`` before it counts.

Parsing. For each length of ``d`` digits, the stream starts again from the seed ``0x2302``,
and each of its next ``d`` values ``v`` gives the digit ``v mod 10``. The text is ``00`` and
then those digits, and the result is ``int(text)``.

The fingerprint of a text reads its ASCII bytes as little-endian words of 64 bits, the last
one padded with zero bytes, and folds them from the first with ``h = h K + word mod 2^64``,
where ``K = 0x9E3779B97F4A7C15``. The fingerprint of a number does the same with its
magnitude's little-endian limbs of 64 bits, up to its top nonzero limb. Every word and every
limb changes them, since ``K`` is odd.

CPython limits ``str(int)`` and ``int(str)`` to 4,300 digits by default; this script, not a
library, lifts that limit for its own process.
"""

from __future__ import annotations

import argparse
import struct
import sys
import time

MASK = (1 << 64) - 1
GOLDEN = 0x9E3779B97F4A7C15
SEED_DIGITS = 0x1302
SEED_PARSING = 0x2302
DIGITS = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
ALL_RADIXES = tuple(range(2, 37))
# Lengths in limbs and the radixes written at each: 300 limbs (above the 64 where the engine
# starts to split by powers), 10^5 and 10^6 decimal digits (5,191 and 51,906 limbs).
DEFAULT_WRITTEN = ((300, ALL_RADIXES), (5_191, (7, 10, 36)), (51_906, (10,)))
# Lengths of the parsed texts in digits, before the two leading zeros: above the 2,432
# where the engine starts to parse by halves, 10^5 and 10^6.
DEFAULT_PARSED = (3_000, 100_000, 1_000_000)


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


def fold(data: bytes) -> int:
    """``h = h K + word mod 2^64`` over the little-endian words of ``data``, zero-padded."""
    data += b"\0" * (-len(data) % 8)
    h = 0
    for (word,) in struct.iter_unpack("<Q", data):
        h = (h * GOLDEN + word) & MASK
    return h


def fingerprint(x: int) -> int:
    """The fingerprint of the magnitude of ``x``, as the module docstring defines it."""
    return fold(abs(x).to_bytes((abs(x).bit_length() + 7) // 8, "little"))


def text_fingerprint(text: str) -> int:
    """The fingerprint of an ASCII text, as the module docstring defines it."""
    return fold(text.encode("ascii"))


def by_halves(x: int, radix: int) -> str:
    """The digits of ``x >= 0`` in ``radix``, upper case, dividing by ``radix^(2^j)``."""
    if x == 0:
        return "0"
    powers = [radix]
    while powers[-1] ** 2 <= x:
        powers.append(powers[-1] ** 2)
    parts: list[str] = []

    def write(y: int, level: int, width: int | None) -> None:
        # ``y < powers[level + 1]``: exactly ``width`` digits when given, else no leading
        # zeros. ``powers[level]`` has ``2^level`` digits below it.
        if level < 0 or y < radix**8:
            text = ""
            while y:
                y, r = divmod(y, radix)
                text = DIGITS[r] + text
            if width is None:
                parts.append(text or "0")
            else:
                parts.append(text.rjust(width, "0"))
            return
        high, low = divmod(y, powers[level])
        low_width = 1 << level
        if high or width is not None:
            write(high, level - 1, None if width is None else width - low_width)
            write(low, level - 1, low_width)
        else:
            write(low, level - 1, None)

    write(x, len(powers) - 1, None)
    return "".join(parts)


def to_radix(x: int, radix: int) -> str:
    """The digits of ``x`` in ``radix``, upper case, after ``-`` when ``x < 0``."""
    if x < 0:
        return "-" + to_radix(-x, radix)
    if radix == 10:
        return str(x)
    if radix in (2, 8, 16):
        return format(x, {2: "b", 8: "o", 16: "X"}[radix])
    text = by_halves(x, radix)
    if int(text, radix) != x:
        raise AssertionError(f"the digits in base {radix} do not read back")
    return text


def written(n: int, radixes: tuple[int, ...]) -> int:
    """The fingerprint of ``x`` of ``n`` limbs in each radix, and of ``-x`` in base 10."""
    _, limbs = splitmix64(SEED_DIGITS, n)
    x = from_limbs(limbs)
    texts = [to_radix(x, radix) for radix in radixes]
    texts.append(to_radix(-x, 10))
    return text_fingerprint("\n".join(texts))


def parsed(d: int) -> int:
    """The fingerprint of the number that ``00`` and ``d`` digits of the stream write."""
    _, values = splitmix64(SEED_PARSING, d)
    text = "00" + "".join(DIGITS[v % 10] for v in values)
    return fingerprint(int(text))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--written",
        nargs="*",
        type=int,
        default=[n for n, _ in DEFAULT_WRITTEN],
        help="lengths of the written numbers in limbs (default: 300, 5,191 and 51,906)",
    )
    parser.add_argument(
        "--parsed",
        nargs="*",
        type=int,
        default=DEFAULT_PARSED,
        help="lengths of the parsed texts in digits (default: 3,000, 10^5 and 10^6)",
    )
    args = parser.parse_args()
    sys.set_int_max_str_digits(0)
    radixes_of = dict(DEFAULT_WRITTEN)
    for n in args.written:
        radixes = radixes_of.get(n, ALL_RADIXES)
        start = time.perf_counter()
        value = written(n, radixes)
        elapsed = time.perf_counter() - start
        print(f"    ({n:_}, 0x{value:016x}), // written, {elapsed:.1f} s")
    for d in args.parsed:
        start = time.perf_counter()
        value = parsed(d)
        elapsed = time.perf_counter() - start
        print(f"    ({d:_}, 0x{value:016x}), // parsed, {elapsed:.1f} s")


if __name__ == "__main__":
    main()
