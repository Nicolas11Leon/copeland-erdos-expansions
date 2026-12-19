"""Boundary telemetry for `Int <-> PyLong` conversion under `abi3-py311` (B2.3, #354).

Measures the exact cost of Python `int.to_bytes` / `int.from_bytes` boundary crossing
against total kernel runtime for `pi_interval`, `zeta_interval`, and `certify_rec_cf`
at 10^5 to 2*10^6 decimal digits (best of 5 runs per point, matching A5.2).
"""

from __future__ import annotations

import platform
import sys
import time
from collections.abc import Callable
from typing import TypeVar

import ceexp
from ceexp import _backend

T = TypeVar("T")


def _best_of(fn: Callable[[], T], reps: int = 5) -> tuple[float, T]:
    best_ms = float("inf")
    last: T | None = None
    for _ in range(reps):
        t0 = time.perf_counter()
        last = fn()
        dt_ms = (time.perf_counter() - t0) * 1e3
        if dt_ms < best_ms:
            best_ms = dt_ms
    assert last is not None
    return best_ms, last


def _to_le_bytes(n: int) -> bytes:
    nbytes = max(1, (n.bit_length() + 7) // 8)
    return n.to_bytes(nbytes, "little")


def main() -> None:
    nat = _backend._NATIVE
    if nat is None:
        raise RuntimeError("Native Rust backend (ceexp_core) is not installed.")

    print(f"Python: {sys.version.split()[0]} ({platform.machine()}, {platform.system()})")
    print(f"ceexp: {ceexp.__version__} | backend: {_backend.current_backend()}")
    print()

    print("## 1. `pi_interval` (Chudnovsky, output `BigInt` x 2 via `int.from_bytes`)")
    print("| Precision | Bits | Total (ms) | `from_bytes` x2 (ms) | Boundary share |")
    print("| :--- | ---: | ---: | ---: | ---: |")
    for label, bits, reps in [
        ("100k digits", 332_193, 5),
        ("1M digits", 3_321_928, 5),
        ("2M digits", 6_643_856, 5),
    ]:
        tot_ms, (lo, hi, _b) = _best_of(lambda bits=bits: nat.pi_interval(bits), reps)
        b_lo = _to_le_bytes(lo)
        b_hi = _to_le_bytes(hi)
        fb_ms, _ = _best_of(
            lambda b_lo=b_lo, b_hi=b_hi: (
                int.from_bytes(b_lo, "little"),
                int.from_bytes(b_hi, "little"),
            ),
            5,
        )
        print(f"| {label} | {bits:,} | {tot_ms:.2f} | {fb_ms:.3f} | {fb_ms / tot_ms * 100:.3f} % |")
    print()

    print("## 2. `zeta_interval(3)` (Euler-Maclaurin, output `BigInt` x 4 via `int.from_bytes`)")
    print("| Digits | Max bits | Cold (ms) | Warm (ms) | `from_bytes` x4 (ms) | Share (warm) |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: |")
    for digits, reps in [(1_000, 5), (3_000, 5), (5_000, 5)]:
        nat.zeta_clear_cache()
        t0 = time.perf_counter()
        iv = ceexp.zeta_interval(3, digits)
        cold_ms = (time.perf_counter() - t0) * 1e3
        warm_ms, iv = _best_of(lambda digits=digits: ceexp.zeta_interval(3, digits), reps)
        nums = [iv.lo.numerator, iv.lo.denominator, iv.hi.numerator, iv.hi.denominator]
        bs = [_to_le_bytes(x) for x in nums]
        fb_ms, _ = _best_of(lambda bs=bs: [int.from_bytes(x, "little") for x in bs], 5)
        max_bits = max(x.bit_length() for x in nums)
        print(
            f"| {digits:,} | {max_bits:,} | {cold_ms:.2f} | {warm_ms:.2f} | "
            f"{fb_ms:.4f} | {fb_ms / warm_ms * 100:.4f} % |"
        )
    print()

    print("## 3. `certify_rec_cf` (on `pi_interval`, input `BigInt` x 4 via `int.to_bytes`)")
    print("| Precision | Terms | Terms >= 2^63 | Total (ms) | `to_bytes` x4 (ms) | Boundary share |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: |")
    for label, bits, reps in [
        ("100k digits", 332_193, 5),
        ("300k digits", 996_579, 5),
        ("1M digits", 3_321_928, 5),
    ]:
        lo, hi, b = nat.pi_interval(bits)
        denom = 1 << b
        tot_ms, res = _best_of(
            lambda lo=lo, hi=hi, denom=denom: nat.certify_rec_cf(
                lo, denom, hi, denom, 10_000_000, 1024
            ),
            reps,
        )
        terms = res[0] if isinstance(res, tuple) else res
        nums = [lo, denom, hi, denom]
        tb_ms, _ = _best_of(lambda nums=nums: [_to_le_bytes(x) for x in nums], 5)
        big_terms = sum(1 for t in terms if t < -(1 << 63) or t >= (1 << 63))
        print(
            f"| {label} | {len(terms):,} | {big_terms} | {tot_ms:.2f} | "
            f"{tb_ms:.3f} | {tb_ms / tot_ms * 100:.3f} % |"
        )


if __name__ == "__main__":
    main()
