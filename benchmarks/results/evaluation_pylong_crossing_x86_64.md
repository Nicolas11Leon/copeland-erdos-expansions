# `Int <-> PyLong` boundary crossing under `abi3-py311`: evaluation (B2.3, #354)

Issue #354 asked whether replacing the `int.to_bytes` / `int.from_bytes` conversion in
`rust/ceexp_py/src/lib.rs` (`BigInt::extract` and `BigInt::into_pyobject`) could win more
than 1 %, confirmed under the A5.2 protocol, in `pi_interval`, `zeta_interval`, and
`certify_rec_cf` at $10^5$–$10^6+$ decimal digits while preserving `abi3-py311`
compatibility.

It cannot. **No conversion code is changed, and `to_bytes` / `from_bytes` remains the
`abi3-py311` boundary path.**

## ABI constraints (`abi3-py311`)

- `_PyLong_AsByteArray` and `_PyLong_FromByteArray` are private CPython internals and are
  not part of the Limited API (`abi3-py311`).
- Their public replacements (`PyLong_AsNativeBytes` and
  `PyLong_FromUnsignedNativeBytes`) were introduced in Python 3.13 and are therefore
  unavailable when building `abi3-py311` wheels.
- `BigInt::extract` and `BigInt::into_pyobject` already take the `i64` fast path
  (`PyLong_AsLongLong` / `PyLong_FromLongLong`, both in `abi3-py311`) for every integer
  that fits in a signed 64-bit word, and fall back to linear-time `int.to_bytes` /
  `int.from_bytes` only for multi-word integers.

## Method

Machine: Intel Core i5-10300H, Linux x86_64, Python 3.12.3, `ceexp 4.0.0` (`rust+asm`,
release profile). Measurements were produced by running:

```bash
python benchmarks/bench_pylong_crossing.py
```

Each data point reports the best of 5 runs (matching the A5.2 protocol) and isolates the
exact Python `int.from_bytes` / `int.to_bytes` cost of the multi-word integers crossing
the boundary.

## Measurements

### 1. `pi_interval` (Chudnovsky, output `BigInt` × 2 via `int.from_bytes`)

| Precision | Bits | Total (ms) | `from_bytes` × 2 (ms) | Boundary share |
| :--- | ---: | ---: | ---: | ---: |
| 100k digits | 332,193 | 43.50 | 0.076 | **0.176 %** |
| 1M digits | 3,321,928 | 644.29 | 0.700 | **0.109 %** |
| 2M digits | 6,643,856 | 1,492.21 | 1.461 | **0.098 %** |

### 2. `zeta_interval(3)` (Euler–Maclaurin, output `BigInt` × 4 via `int.from_bytes`)

| Digits | Max bits | Cold (ms) | Warm (ms) | `from_bytes` × 4 (ms) | Share (warm) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 1,000 | 3,397 | 37.73 | 19.98 | 0.0022 | **0.0109 %** |
| 3,000 | 10,043 | 743.92 | 425.31 | 0.0053 | **0.0013 %** |
| 5,000 | 16,687 | 3,746.77 | 1,617.95 | 0.0171 | **0.0011 %** |

### 3. `certify_rec_cf` (on `pi_interval`, input `BigInt` × 4 via `int.to_bytes`)

| Precision | Terms | Terms ≥ 2⁶³ | Total (ms) | `to_bytes` × 4 (ms) | Boundary share |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 100k digits | 97,211 | 0 | 47.45 | 0.122 | **0.256 %** |
| 300k digits | 291,335 | 0 | 177.88 | 0.366 | **0.206 %** |
| 1M digits | 970,563 | 0 | 906.16 | 1.224 | **0.135 %** |

All 970,563 partial quotients produced at $10^6$ digits fit in `i64`, so the output
vector never leaves the `PyLong_FromLongLong` fast path.

## Decision

The observed Python `int.to_bytes` / `int.from_bytes` serialization share is **0.26 %** at
$10^5$ digits and **0.14 %** at $10^6$ digits on `certify_rec_cf` (and **0.11 %** on
`pi_interval` at $10^6$ digits, **0.001 %** on `zeta_interval(3)` at 5,000 digits), and
decreases monotonically with precision because `to_bytes` / `from_bytes` is $O(n)$ while
the kernels scale superlinearly. (This isolates the Python `to_bytes` / `from_bytes` share
rather than instrumenting the Rust-side `Vec<u8>`/`PyBytes` copies, which are smaller
linear-time `memcpy` passes of the same buffers.)

Because no `abi3-py311`-compatible path can clear the 1 % confirmed threshold of #354,
`rust/ceexp_py/src/lib.rs` is left unchanged without adding ABI-fragile complexity.
