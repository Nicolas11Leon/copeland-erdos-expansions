# ADR-0005: Big-Integer Arithmetic in `ceexp_core`: `dashu-int` Behind One Internal Module

- **Status:** Accepted; its first decision, the choice of `dashu-int`, superseded by [ADR-0011](0011-motor-bigint-propio-cero-dependencias.md) since #303 (4.0)
- **Date:** 2026-12-11
- **Issues:** #254 (R2.1), epic #240; follows [ADR-0004](0004-nucleo-rust-opcional-ceexp-core.md) §4

## Context

Contract version 1 of `ceexp-core` needed only machine integers. From R2.1 on, the Rust kernels compute with exact integers of any size: the outward-rounded intervals of `ceexp.intervals` and `ceexp.compute.interval_ops`, then lazy reals, binary splitting and the certified expansions. Rust has no arbitrary-precision integers in its standard library, so `ceexp_core` needs a library for them. ADR-0004 left the choice to a measurement and the licence policy to the author.

## Measurement

The candidates were `num-bigint` 0.5.1 and `dashu-int` 0.6.3 (both MIT OR Apache-2.0), `malachite-nz` 0.15.0 (LGPL-3.0-only) and `rug` 1.30.0 over `gmp-mpfr-sys` 1.7.1 (LGPL-3.0+, GMP). The references were what `ceexp` uses today: CPython `int`, and `gmpy2` 2.3.2 with GMP 6.3.0.

Every library received the same inputs (splitmix64, identical bytes on both sides). The operations were the ones the ported code needs:

- multiplication, floor division with remainder, gcd and integer square root;
- conversion from and to decimal strings, and to and from bytes (the cost of crossing between Python and Rust);
- the digits of `e` by binary splitting, with the recursion of `ceexp.intervals.e_interval`. It is a product tree like the ones in the certified expansions.

All 187 results, over 39 operation-and-size cases, are identical across the five libraries. The choice therefore changes speed, licence and build requirements, never a result.

Single operations on numbers of 10^6 decimal digits (`divrem`: 2·10^6 digits by 10^6; `gcd`: 10^5 digits):

| Library | Licence | `mul` | `divrem` | `isqrt` | from decimal | to decimal | `gcd` (10^5) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| CPython `int` | — | 939 ms | 1.91 s | 2.60 s | 873 ms | 811 ms | 191 ms |
| `gmpy2` (GMP) | LGPL-3.0+ | 21.5 ms | 62.0 ms | 49.6 ms | 54.1 ms | 123 ms | 30.2 ms |
| `num-bigint` | MIT OR Apache-2.0 | 144 ms | 356 ms | 4.96 s | 1.31 s | 377 ms | 1.16 s |
| `dashu-int` | MIT OR Apache-2.0 | 89.5 ms | 281 ms | 192 ms | 175 ms | 341 ms | 51.8 ms |
| `malachite-nz` | LGPL-3.0-only | 11.3 ms | 49.0 ms | 47.7 ms | 43.5 ms | 122 ms | 28.6 ms |

Digits of `e` by binary splitting, end to end:

| Library | 10^3 digits | 10^4 | 10^5 | 10^6 |
| :--- | ---: | ---: | ---: | ---: |
| CPython `int` | 311 µs | 6.90 ms | 168 ms | 5.33 s |
| `gmpy2` (GMP) | 367 µs | 3.27 ms | 32.5 ms | 501 ms |
| `num-bigint` | 68 µs | 1.41 ms | 38.7 ms | 1.19 s |
| `dashu-int` | 49 µs | 1.12 ms | 33.6 ms | 1.02 s |
| `malachite-nz` | 47 µs | 1.00 ms | 16.8 ms | 250 ms |

Conditions: Intel i5-10300H, Linux, CPython 3.12.3, Rust 1.100.0, release profile without `target-cpu` (portable, as in a published wheel). Each point is the best of three batches in one run, so differences below about 20 % are not significant. The Rust times exclude the crossing from Python; at 10^6 digits that crossing costs about 1 ms in total, against about 90 ms for one `dashu-int` multiplication. The harness, the raw data and the full tables (eight operations at five sizes) are in [`benchmarks/rust_bigint/`](../../benchmarks/rust_bigint/).

Findings:

- `ceexp` works mostly with numbers of up to some tens of thousands of digits: the benchmark default is 50,000 digits and the research verifiers mostly stay below 1,000. In that range a chained computation favours Rust, because no Python call runs between steps. At 10^4 digits every Rust library computes `e` faster than today's `gmpy2` path (`dashu-int` about three times faster); at 10^5 digits `dashu-int` and `gmpy2` are level.
- On a single isolated operation of 10^4 to 10^5 digits, GMP is 1.4 to 2.7 times faster than `dashu-int`.
- At 10^6 digits, `dashu-int` is 2 to 6.5 times slower than GMP, depending on the operation, and 2.4 to 13.5 times faster than CPython `int`.
- `malachite-nz` stays within 40 % of GMP on single operations up to 10^5 digits, and is level with it or up to about twice as fast from 10^6 digits on. On `e` it is 2 to 8 times faster than the `gmpy2` path. It requires Rust 1.100.
- `num-bigint` is slower than CPython `int` itself for gcd and integer square root at every size measured, and for decimal parsing at 10^6 digits.
- `rug` could not be built on the measuring machine. `gmp-mpfr-sys` compiles the bundled GMP sources and needs a C compiler, `m4` and `make` (MSYS2 on Windows). It does not support cross-compilation, and therefore not `wasm32` either. Its speed is that of the `gmpy2` row.

## Decision

1. **`dashu-int` 0.6** (MIT OR Apache-2.0; minimum Rust 1.68) is the big-integer library of `ceexp_core`, with default features off (`std` only). Its own dependencies are `dashu-base`, `cfg-if` and `static_assertions` (MIT OR Apache-2.0) and `num-modular` (Apache-2.0).
2. **Only `src/bigint.rs` names it.** That module wraps it in the newtype `ceexp_core::bigint::Int`, which exposes the arithmetic operators and a closed set of exact functions: floor and ceiling division, floor and ceiling shifts, integer roots, gcd, and decimal and byte conversion. Every other module, the bindings included, uses only `Int`, so replacing the library means rewriting that one file.
3. **Bundled Rust dependencies are MIT and/or Apache-2.0** (or more permissive), by the author's decision of 2026-12-11. LGPL and GPL code is not compiled into `ceexp-core`. `gmpy2` stays what it is today: an optional dependency of `ceexp` that pip installs from its own authors.
4. **Very large numbers may keep `gmpy2`.** When `gmpy2` is installed, the Python dispatcher of a kernel may keep the `gmpy2` path above a size threshold. The threshold is measured per kernel when its dispatch is added, from R2.2 on. Every path returns identical results, so this is a speed choice only.
5. **Revisiting the choice needs a new ADR.** The obvious candidate is `malachite-nz`, if the licence policy ever changes.

## Future Option: An In-House Big-Integer Engine

Recorded at the author's request. It is not scheduled, and whether it is feasible or worth doing is still open.

- **What it would replace.** Only the bottom layer, the integer operations behind `Int`: addition, multiplication, division, shifts, gcd, integer roots and radix conversion. The algorithms of each function are already the project's own code and are ported in R2.2 and R2.3 regardless of this layer: Newton's method for roots, binary splitting and Machin's formula for `e` and π, and Taylor series with argument reduction for the logarithm, arctangent, sine and cosine.
- **Rough effort**, from what the candidates show:
  - a correct basic engine with schoolbook algorithms: weeks. It would be quadratic, and slower than CPython `int` from about 10^5 digits on;
  - the level of `dashu-int`: months. It needs Karatsuba and Toom–Cook multiplication, number-theoretic-transform multiplication for the largest sizes, divide-and-conquer division and radix conversion, and Lehmer's gcd;
  - the level of GMP or `malachite-nz`: years. GMP has been developed since 1991.
- **Risk.** This layer is the base of every certified result, so a defect there would affect all of them.
- **How it would land.** The internals of `src/bigint.rs` would be replaced one operation at a time, with no change elsewhere. Each operation would be verified against CPython `int` and against `dashu-int`, two independent oracles, with fixed cases, Hypothesis properties and large-size digests, as for every port.

## Alternatives Considered

- **`malachite-nz`.** It is the fastest candidate on large numbers and pure Rust. Rejected because it is LGPL-3.0-only: every `ceexp-core` wheel would carry LGPL code with its notice, source and relinking obligations. It would also raise the minimum Rust version from 1.85 to 1.100.
- **`rug` (GMP).** Rejected for its LGPL licence and its C build, which rules out cross-compilation and `wasm32` (#264).
- **`num-bigint`.** Rejected: under the same licence, it is slower than `dashu-int` everywhere and slower than CPython `int` on several operations.
- **An in-house engine now.** Deferred: it would hold back R2 to R5 for months. See the future option above.

## Consequences

- `ceexp_core` gains its first dependency. Its own code keeps `#![forbid(unsafe_code)]`; `dashu-int` uses `unsafe` internally, as every fast big-integer library does.
- The minimum Rust version stays at 1.85.
- `dashu-int` cannot report an allocation failure: it aborts. Kernels built on `Int` therefore cannot turn out-of-memory into `MemoryError`. Instead, `ceexp_core::bigint` checks every operation that can grow a number by more than one bit (shifts, products, powers) and refuses, with `MemoryError`, any result that could exceed `2**32` bits (512 MiB). Below that bound a real out-of-memory still aborts the process (see the contract).
- The `ceexp-core` wheels must ship the licence notices of these dependencies when they are published (#264).
- `AGENTS.md` §2.1 records the licence policy for Rust dependencies.
