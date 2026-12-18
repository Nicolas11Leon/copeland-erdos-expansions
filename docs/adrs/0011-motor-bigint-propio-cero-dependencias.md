# ADR-0011: An In-House Big-Integer Engine Replaces `dashu-int` Behind `ceexp_core::bigint`

- **Status:** Accepted
- **Date:** 2026-12-15
- **Issues:** #290 (A0.1), epics #286 and #287; carries out the "future option" of [ADR-0005](0005-aritmetica-de-enteros-grandes-dashu.md) and, once #303 lands, supersedes its first decision (the choice of `dashu-int`). The other decisions of ADR-0005 stand: one module names the arithmetic, MIT/Apache-only bundled code, `gmpy2` may be kept above a size threshold, and a change of library needs an ADR.

## Context

The v4.0 cycle (backlog [`BACKLOG_V4_0_MOTOR_PROPIO_ASM.md`](../plans/BACKLOG_V4_0_MOTOR_PROPIO_ASM.md)) asks for a `ceexp_core` with no external mathematical dependency, and for faster big integers. The telemetry baseline of 3.0.1 ([`benchmarks/results/telemetry_v3.0.1.md`](../../benchmarks/results/telemetry_v3.0.1.md), Intel i5-10300H, measured through `ceexp_core::bigint::Int` with the inputs of ADR-0005) gives the operations of `dashu-int` 0.6 at 10^6 decimal digits, next to the GMP figures of ADR-0005:

| Operation at 10^6 digits | `dashu-int` (3.0.1) | GMP 6.3 (ADR-0005) |
| :--- | ---: | ---: |
| `mul` | 68 ms | 21.5 ms |
| `divrem` (2·10^6 by 10^6) | 212 ms | 62.0 ms |
| `isqrt` (of 2·10^6 digits) | 148 ms | 49.6 ms |
| from decimal | 126 ms | 54.1 ms |
| to decimal | 268 ms | 123 ms |
| `gcd` | **4.21 s** | — (30.2 ms at 10^5) |

`gcd` is quadratic in `dashu-int` (47 ms at 10^5 digits, 4.2 s at 10^6). The kernels that spend their time in these operations are binary splitting (π, e, ln 2, `pi_interval` at 10^6 bits takes 0.43 s in the kernel), the exact sums of the modular thermometer (a product tree of about 8·10^6 bits for 200,000 terms near 10^12) and the continued-fraction certificates. GMP and `malachite-nz` stay excluded by the licence policy of ADR-0005.

ADR-0005 estimated the effort of an engine of our own: weeks for a correct quadratic one, months for the level of `dashu-int`, years for the level of GMP.

## Decision

1. **The engine is our own code**, in `rust/ceexp_core/src/bigint/` (natural numbers as little-endian `u64` limbs), over the limb kernels of `ceexp_asm` ([ADR-0012](0012-crate-ceexp-asm-dispatch-runtime.md)). `ceexp_core::bigint::Int` keeps every public signature it has in 3.0.1; no other module of the crate changes because of the engine.
2. **Algorithms**, implemented from their published descriptions and never from LGPL or GPL sources:
   - multiplication and squaring: basecase on the assembly kernels, Karatsuba, Toom-3 (Bodrato's interpolation, exact division by 3), and a three-prime number-theoretic transform with Garner's reconstruction for the largest operands; unbalanced products by blocks;
   - division: one limb by the Möller–Granlund reciprocal, Knuth's algorithm D with a 3-by-2 reciprocal, Burnikel–Ziegler recursion for large divisors, and exact division bottom-up (Jebelean);
   - gcd: binary for small operands, Lehmer, then a subquadratic half-gcd;
   - integer square root by Zimmermann's recursion, `k`-th roots by Newton's method, modular powers by Montgomery multiplication with windows (and a split `m = 2^v · m_odd` for even moduli);
   - radix conversion by divide and conquer over cached powers of the base.

   Each threshold between two algorithms is measured on x86_64 and aarch64 (#309).
3. **Representation.** A sign and a magnitude, whose place one tag holds with the sign; a magnitude below `2^128` is stored inline, in two limbs as in `dashu-int`, without a heap allocation; larger magnitudes are normalized vectors (no leading zero limb). Zero is never negative. (#296 widened the inline magnitude from one limb to two: with one, every sum of numbers between `2^64` and `2^128` would allocate where `dashu-int` does not.) The limit `MAX_BITS = 2^32` and its `MemoryError` stay as in ADR-0005; the checked operations reserve their memory with `try_reserve` and report `KernelError::Alloc`.
4. **Built next to `dashu-int`, switched at once.** Epics E2 and E3 build the engine beside the current `Int`. Every operation is compared with `dashu-int` (property tests, fixed edge cases, large digests) and with arithmetic identities. Only #303 points `Int` at the new engine and removes `dashu-int` from the dependencies and the dev-dependencies; after it, the oracles are CPython `int` and `gmpy2` through the Python suites, and the identities in Rust. (#303 also gave the Rust tests a schoolbook arithmetic of their own, `rust/ceexp_core/tests/schoolbook`, against which every property that compared the engine with `dashu-int` now compares it, with residues modulo four primes on operands too long for it and the fingerprints of CPython. The timing comparison with `dashu-int` moved to `benchmarks/engine_bench`, a crate outside the workspace that nothing ships.)
5. **Gate: never slower.** The engine replaces `dashu-int` only if, for `mul`, `sqr`, `divrem`, `gcd`, `isqrt`, decimal parsing and decimal printing, it is not slower than `dashu-int` at any measured size from one limb to 10^6 digits (`rust/ceexp_core/examples/telemetry.rs`, same machine), and no kernel of the telemetry is slower than in 3.0.1. The GMP figures above are objectives, reported in each pull request, not gates.
6. **Results never change.** An integer operation has one correct result, so every engine returns the same bits; the parity rules of `AGENTS.md` §2.2 and the gates of §2.3 apply unchanged, and any difference is a defect of the engine.

## Consequences

- With `--no-default-features`, `ceexp_core` depends only on `ceexp_asm`, an internal crate of the workspace: no external crate computes a certified result. The licence notices of `dashu-int` and its dependencies leave the wheels.
- The base layer of every certified result becomes the project's responsibility. The rigour campaign of #308 (Miri, sanitizers, fuzzing, emulated CPUs) exists for that reason.
- The crate gains several thousand lines of arithmetic, which the tests of E2 and E3 cover against an independent implementation while both exist.
- `MAX_BITS`, the abort on a real out-of-memory in the unchecked operators, the minimum Rust version (1.85) and the WebAssembly build stay as they are.
- **When to revisit.** If an operation cannot reach the gate after its tuning, `Int` keeps `dashu-int` until it does; the gate is not relaxed silently.

## Alternatives Considered

- **Keep `dashu-int`.** No new code, but a quadratic `gcd` and 2 to 6 times the time of GMP on large operands, with four external crates under every certified result.
- **`malachite-nz` or `rug` (GMP).** The fastest options; rejected again by the licence policy of ADR-0005 (LGPL), and `rug` by its C build.
- **An engine without assembly.** Possible, and it is what the scalar mirror of ADR-0012 provides on WebAssembly; the basecase loops that dominate up to some thousands of digits gain from the carry instructions that compilers do not emit.
