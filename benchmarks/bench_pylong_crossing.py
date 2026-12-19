"""Boundary telemetry for `Int <-> PyLong` conversion under `abi3-py311` (B2.3 part 1, #354).

Measures under paired alternated A/A controls (A5.2):
1. Multi-word `int.from_bytes` / `int.to_bytes` boundary cost in `pi_interval` (100k..2M digits),
   full `zeta_interval(3)` (1k..5k digits), isolated 4-integer Zeta-shaped rational endpoints
   at 100k and 1M decimal digits, and `certify_rec_cf` (100k..1M digits).
2. The irreducible CPython `abi3-py311` `list[int]` boxing floor (`array('q').tolist()`, calling
   `PyList_New` + `PyLong_FromLongLong`) for the `i64` partial-quotient output of `certify_rec_cf`.
"""

from __future__ import annotations

import array
from collections.abc import Callable
import platform
import sys
import time
from typing import TypeVar

import ceexp
from ceexp import _backend

T = TypeVar("T")

_I64_MIN = -(1 << 63)
_I64_MAX = (1 << 63) - 1


def _fits_i64(n: int) -> bool:
    """Return True iff exact integer ``n`` fits in a signed 64-bit integer ``i64``."""
    if isinstance(n, bool) or not isinstance(n, int):
        raise TypeError(f"expected exact int, got {type(n).__name__}")
    return _I64_MIN <= n <= _I64_MAX


def _to_le_bytes(n: int) -> bytes:
    """Encode ``|n|`` in minimal little-endian unsigned bytes (matching ``BigInt::extract``)."""
    if isinstance(n, bool) or not isinstance(n, int):
        raise TypeError(f"expected exact int, got {type(n).__name__}")
    mag = -n if n < 0 else n
    nbytes = max(1, (mag.bit_length() + 7) // 8)
    return mag.to_bytes(nbytes, "little")


def _share_pct(part_ms: float, total_ms: float) -> float:
    """Return ``100 * part_ms / total_ms`` with strict positivity checks."""
    if part_ms < 0.0:
        raise ValueError(f"part_ms must be non-negative, got {part_ms!r}")
    if total_ms <= 0.0:
        raise ValueError(f"total_ms must be positive, got {total_ms!r}")
    return (part_ms / total_ms) * 100.0


def _best_alternated(
    fn_a: Callable[[], T],
    fn_b: Callable[[], T],
    rounds: int = 11,
    clock: Callable[[], float] = time.perf_counter,
) -> tuple[float, float, float, T]:
    """Run ``rounds`` alternated calls of ``fn_a`` and ``fn_b`` (reversing order on odd rounds).

    Returns ``(best_a_ms, best_b_ms, best_a_ms / best_b_ms, last_a)``.
    Passing the same callable for ``fn_a`` and ``fn_b`` yields an A/A control ratio.
    """
    if isinstance(rounds, bool) or not isinstance(rounds, int) or rounds <= 0:
        raise ValueError(f"rounds must be a positive int, got {rounds!r}")
    best_a = float("inf")
    best_b = float("inf")
    last_a: T | None = None
    for r in range(rounds):
        if r % 2 == 0:
            t0 = clock()
            last_a = fn_a()
            dt_a = (clock() - t0) * 1e3
            t1 = clock()
            fn_b()
            dt_b = (clock() - t1) * 1e3
        else:
            t1 = clock()
            fn_b()
            dt_b = (clock() - t1) * 1e3
            t0 = clock()
            last_a = fn_a()
            dt_a = (clock() - t0) * 1e3
        if dt_a < best_a:
            best_a = dt_a
        if dt_b < best_b:
            best_b = dt_b
    assert last_a is not None
    ratio = best_a / best_b if best_b > 0.0 else float("inf")
    return best_a, best_b, ratio, last_a


def main() -> None:
    nat = _backend._NATIVE
    if nat is None:
        raise RuntimeError("Native Rust backend (ceexp_core) is not installed.")

    print(f"Python: {sys.version.split()[0]} ({platform.machine()}, {platform.system()})")
    print(f"ceexp: {ceexp.__version__} | backend: {_backend.current_backend()}")
    print()

    print("## 1. `pi_interval` (Chudnovsky, output `BigInt` x 2 via `int.from_bytes`)")
    print("| Precision | Bits | Total (ms) | A/A | `from_bytes` x2 (ms) | Multi-word share |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: |")
    for label, bits, rounds in [
        ("100k digits", 332_193, 11),
        ("1M digits", 3_321_928, 7),
        ("2M digits", 6_643_856, 5),
    ]:
        fn = lambda bits=bits: nat.pi_interval(bits)  # noqa: E731
        tot_ms, _, aa, (lo, hi, _b) = _best_alternated(fn, fn, rounds)
        b_lo = _to_le_bytes(lo)
        b_hi = _to_le_bytes(hi)
        fb_fn = lambda b_lo=b_lo, b_hi=b_hi: (  # noqa: E731
            int.from_bytes(b_lo, "little"),
            int.from_bytes(b_hi, "little"),
        )
        fb_ms, _, _, _ = _best_alternated(fb_fn, fb_fn, 11)
        print(
            f"| {label} | {bits:,} | {tot_ms:.2f} | {aa:.4f} | "
            f"{fb_ms:.3f} | {_share_pct(fb_ms, tot_ms):.3f} % |"
        )
    print()

    print("## 2a. `zeta_interval(3)` end-to-end (Euler-Maclaurin, output `BigInt` x 4)")
    print("| Digits | Max bits | Cold (ms) | Warm (ms) | A/A | `from_bytes` x4 (ms) | Share (warm) |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for digits, rounds in [(1_000, 11), (3_000, 7), (5_000, 5)]:
        nat.zeta_clear_cache()
        t0 = time.perf_counter()
        iv = ceexp.zeta_interval(3, digits)
        cold_ms = (time.perf_counter() - t0) * 1e3
        zfn = lambda digits=digits: ceexp.zeta_interval(3, digits)  # noqa: E731
        warm_ms, _, aa, iv = _best_alternated(zfn, zfn, rounds)
        nums = [iv.lo.numerator, iv.lo.denominator, iv.hi.numerator, iv.hi.denominator]
        bs = [_to_le_bytes(x) for x in nums]
        fb_fn = lambda bs=bs: [int.from_bytes(x, "little") for x in bs]  # noqa: E731
        fb_ms, _, _, _ = _best_alternated(fb_fn, fb_fn, 11)
        max_bits = max(x.bit_length() for x in nums)
        print(
            f"| {digits:,} | {max_bits:,} | {cold_ms:.2f} | {warm_ms:.2f} | {aa:.4f} | "
            f"{fb_ms:.4f} | {_share_pct(fb_ms, warm_ms):.4f} % |"
        )
    print()

    print("## 2b. Isolated 4-integer Zeta-shaped rational endpoints at 100k and 1M decimal digits")
    print("| Digits | Bits/int | `from_bytes` x4 (ms) | A/A | `to_bytes` x4 (ms) | A/A |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: |")
    for label, bits in [("100k digits", 332_193), ("1M digits", 3_321_928)]:
        lo, hi, b = nat.pi_interval(bits)
        den = 1 << b
        nums = [lo, den, hi, den]
        bs = [_to_le_bytes(x) for x in nums]
        fb_fn = lambda bs=bs: [int.from_bytes(x, "little") for x in bs]  # noqa: E731
        tb_fn = lambda nums=nums: [_to_le_bytes(x) for x in nums]  # noqa: E731
        fb_ms, _, aa_fb, _ = _best_alternated(fb_fn, fb_fn, 11)
        tb_ms, _, aa_tb, _ = _best_alternated(tb_fn, tb_fn, 11)
        print(
            f"| {label} | {bits:,} | {fb_ms:.3f} | {aa_fb:.4f} | {tb_ms:.3f} | {aa_tb:.4f} |"
        )
    print()

    print("## 3. `certify_rec_cf` (input `BigInt` x 4 + output `list[int]` boxing floor)")
    print(
        "| Precision | Terms | Non-i64 | Total (ms) | A/A | `to_bytes` x4 (ms) | "
        "Input share | `array('q').tolist()` (ms) | C boxing floor |"
    )
    print("| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for label, bits, rounds in [
        ("100k digits", 332_193, 11),
        ("300k digits", 996_579, 7),
        ("1M digits", 3_321_928, 5),
    ]:
        lo, hi, b = nat.pi_interval(bits)
        denom = 1 << b
        cf_fn = lambda lo=lo, hi=hi, denom=denom: nat.certify_rec_cf(  # noqa: E731
            lo, denom, hi, denom, 10_000_000, 1024
        )
        tot_ms, _, aa, res = _best_alternated(cf_fn, cf_fn, rounds)
        terms = res[0] if isinstance(res, tuple) else res
        nums = [lo, denom, hi, denom]
        tb_fn = lambda nums=nums: [_to_le_bytes(x) for x in nums]  # noqa: E731
        tb_ms, _, _, _ = _best_alternated(tb_fn, tb_fn, 11)
        non_i64 = sum(1 for t in terms if not _fits_i64(t))
        arr = array.array("q", terms) if non_i64 == 0 else None
        if arr is not None:
            box_fn = lambda arr=arr: arr.tolist()  # noqa: E731
            box_ms, _, _, _ = _best_alternated(box_fn, box_fn, 11)
            box_str = f"{box_ms:.3f}"
            box_share = f"{_share_pct(box_ms, tot_ms):.3f} %"
        else:
            box_str = "N/A"
            box_share = "N/A"
        print(
            f"| {label} | {len(terms):,} | {non_i64} | {tot_ms:.2f} | {aa:.4f} | "
            f"{tb_ms:.3f} | {_share_pct(tb_ms, tot_ms):.3f} % | {box_str} | {box_share} |"
        )


if __name__ == "__main__":
    main()
