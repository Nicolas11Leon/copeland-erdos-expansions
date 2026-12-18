# ADR-0013: Release 4.0 Ships the In-House Integer Engine and the Assembly Kernels

- **Status:** Accepted
- **Date:** 2026-12-18
- **Issues:** #310 (A5.3), epic #289; releases the engine of [ADR-0011](0011-motor-bigint-propio-cero-dependencias.md) and the kernels of [ADR-0012](0012-crate-ceexp-asm-dispatch-runtime.md) through the wheels of [ADR-0010](0010-version-3-0-ruedas-multiplataforma-reproducibles.md)

## Context

The author reserved the number 4.0 for the assembly kernels when 3.0 shipped (ADR-0010). The v4.0 cycle ([`BACKLOG_V4_0_MOTOR_PROPIO_ASM.md`](../plans/BACKLOG_V4_0_MOTOR_PROPIO_ASM.md)) carried that out in six epics:

- **E0** (#290 to #292): kernel-only telemetry, the internal crate `ceexp_asm` with its scalar mirror and its run-time dispatch, and the CI jobs that test every level of it (`asm-levels`, `sde`, `miri`, `msrv`).
- **E0.5** (#305, #312 to #314): faster algorithms without assembly, for the radicals, the power residues, the sieve of primes and the Bernoulli numbers.
- **E1** (#293 to #295): the limb kernels in assembly, for x86_64 (BMI2 and ADX, AVX2) and aarch64.
- **E2 and E3** (#296 to #303): the integer engine of ADR-0011 (products up to number-theoretic transforms, division, gcd, roots and radix conversion), which became the body of `Int` and removed `dashu-int` from the dependencies (#303).
- **E4** (#304, #306, #307): the hot spots of the telemetry: the tangent numbers of `zeta` on `addmul_1`, with one division per interval (#304); modular powers by batches and shared transforms in the exact sum of the thermometer (#306); and the leaves of the continued-fraction certifier on limbs (#307).
- **E5** (#308 to #310): the rigor campaign, the calibration of the thresholds, and this release.

The contract between `ceexp` and `ceexp-core` stayed at version 10 through the cycle: no kernel changed its arguments or its results, and every backend returns the same bits as before.

## Decision

1. **Version 4.0.0 for both packages.** `ceexp.__version__`, the workspace version of `rust/Cargo.toml`, `CITATION.cff` and `docs/api.md` name 4.0.0, and the extra `ceexp[rust]` requires `ceexp-core~=4.0.0`. The contract version stays 10, so `ceexp` still loads any `ceexp-core` that implements it (rule 1 of Loading and Selection); the extra keeps both packages of a release together.
2. **No external mathematical dependency in `ceexp_core`.** Its only dependency is `rayon`, behind the default feature `parallel`; `ceexp_asm` has none. Big integers go through `ceexp_core::bigint` alone (ADR-0011).
3. **The kernels are chosen at run time.** The wheels are built for each platform's baseline, with no `-C target-cpu`. `ceexp_asm` reads the CPU once, through the detection macros of the standard library, and `CEEXP_ASM_MODE` can only lower the level it picks. Every version of every kernel returns the bits of its scalar mirror; WebAssembly and the builds without the feature `asm` run the mirror.
4. **The no-regression gate is a release condition.** On every cell of `benchmarks/engine_bench` the engine is not slower than `dashu-int`, the arithmetic of 3.0.1; with `ceexp-core`, the 16 public calls of the contract, each in a fresh process, take from 1.00× to 2.61× less time than under 3.0.1, and the kernels alone from 2.20× to 69.0× less, each with the same SHA-256 digest (`benchmarks/results/`, and the section "Release 4.0 Against `v3.0.1`" of the contract). Peak memory changes by −12.1 to +2.0 MiB.
5. **Measured thresholds.** The sizes at which the engine changes method come from `benchmarks/calibrate_thresholds.py`, on x86_64 (an Intel Core i5-10300H) and on aarch64 (the CI job `calibrate (aarch64)`, a Neoverse V3 of GitHub's ARM runners), and may differ by architecture: `KARATSUBA_MUL`, `GCD_DC` and the tables of the transforms take other values on aarch64, through `cfg!(target_arch = "aarch64")`. The variables `CEEXP_TUNE_*` that the calibration uses are read at compile time; no build of the distributed packages sets one.
6. **Evidence of rigor.** The campaign of #308 ([`docs/auditorias/2026-12-17-b5a11e4-campana-de-rigor-v4.md`](../auditorias/2026-12-17-b5a11e4-campana-de-rigor-v4.md)): fuzzing under AddressSanitizer with guard pages around the buffers of the assembly, Miri, the boundary gate on four backends, and planted faults. The CI keeps short runs of it on every pull request (jobs `fuzz`, `miri`, `rigor`, `asm-levels`, `sde`).
7. **Publication as in 3.0.** The same five abi3 wheels and the sdist, built twice and compared byte for byte, with Trusted Publishing and attestations (ADR-0010). The pull request of #310 prepares the versions, this record, the manifests of the papers and the wheels; the author promotes `qa` to `main`, creates the release `v4.0.0` and publishes.

## Consequences

- `pip install "ceexp[rust]==4.0.0"` installs the new engine on the five platforms with no Rust toolchain; the sdist still needs Rust 1.85 or later.
- The kernels in assembly carry `unsafe` code, confined to `ceexp_asm` with a `// SAFETY:` comment per block; `ceexp_core` keeps `#![forbid(unsafe_code)]`.
- The AVX-512 IFMA kernels run only under Intel SDE in the CI: no runner and no machine of the author has that level, so their speed is unmeasured. No kernel hashes: the SHA-256 of the certificates stays on `hashlib` (ADR-0012, decision 11).
- The CI grows to 31 checks on each pull request; the emulated CPUs (QEMU, SDE), Miri and the fuzzing are the slowest.
- A change of method threshold needs a new calibration on both architectures, and the CI job `calibrate (aarch64)` runs again when its results file is removed.
- **When to revisit.** When a supported platform gains a level worth a kernel (AVX-512 on desktop CPUs, SVE on aarch64), or when a release changes the contract.

## Alternatives Considered

- **GMP through FFI.** Faster at the largest sizes, but LGPL: ADR-0005 keeps bundled code MIT or Apache-2.0, and `gmpy2` stays an optional path above measured sizes.
- **Keeping `dashu-int`.** No assembly, and the v4.0 targets need it (ADR-0011).
- **Wheels per CPU level** (`-C target-cpu`). Faster dispatch, but more wheels per platform and a wrong choice crashes with `SIGILL` on older CPUs; the run-time dispatch costs one indirect call per kernel.
- **A 3.1 release.** The contract did not change, but the engine under every kernel did, and the author reserved 4.0 for it (ADR-0010).
