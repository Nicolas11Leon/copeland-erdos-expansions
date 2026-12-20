# ADR-0012: Assembly and SIMD Kernels Live in an Internal `ceexp_asm` Crate, Chosen at Run Time

- **Status:** Accepted; Decision 1 amended by [ADR-0015](0015-extraccion-crate-ceexp-bigint-y-versionado.md) (#365)
- **Date:** 2026-12-15
- **Issues:** #290 (A0.1), #291 (A0.2), #292 (A0.3), epics #284 and #285; serves the engine of [ADR-0011](0011-motor-bigint-propio-cero-dependencias.md) and keeps the portable wheels of [ADR-0010](0010-version-3-0-ruedas-multiplataforma-reproducibles.md)

## Context

The innermost loops of big-integer arithmetic (`addmul_1`, the basecase products, shifts, division by one limb) chain carries from one limb to the next. On x86_64 the instructions `mulx`, `adcx` and `adox` (BMI2 and ADX) run two carry chains at once; compilers do not produce that interleaving from Rust or from the `_addcarryx_u64` intrinsic. Some other kernels gain from SIMD: AVX-512 IFMA multiplies 52-bit lanes, and SHA-NI and the ARMv8 cryptographic extensions compute SHA-256 rounds.

Four constraints frame the choice:

- `ceexp_core` declares `#![forbid(unsafe_code)]`, and assembly and SIMD need `unsafe`.
- A published wheel must run on every CPU of its architecture, so no build may use `-C target-cpu=native` or enable target features; PyPI has no tag for a CPU level.
- The machines differ. The development machine (Intel i5-10300H) has BMI2, ADX and AVX2 but neither AVX-512 nor SHA-NI. The x86_64 runners of GitHub Actions do not guarantee any extension beyond AVX2. On aarch64, NEON is part of the baseline of every target that the wheels support.
- The test tools differ too. Miri cannot execute inline assembly. QEMU's TCG emulates AVX2 but not AVX-512. Intel's Software Development Emulator (SDE) emulates AVX-512 IFMA and SHA-NI on any x86_64 machine.

## Decision

1. **One internal crate holds all `unsafe` code.** `rust/ceexp_asm` is a workspace member with `publish = false` and no runtime dependency. It declares `#![deny(unsafe_op_in_unsafe_fn)]` and `#![warn(clippy::undocumented_unsafe_blocks)]`, and every `unsafe` block carries a `// SAFETY:` comment. `ceexp_core` keeps `#![forbid(unsafe_code)]` and calls only the safe functions of `ceexp_asm`. *(Amended by [ADR-0015](0015-extraccion-crate-ceexp-bigint-y-versionado.md): during Phase 2 extraction of the standalone first-party crate `ceexp-bigint`, the `asm` kernels and scalar mirror move inside `ceexp-bigint` behind its default `asm` feature with module-level `unsafe` isolation — `#![cfg_attr(not(feature = "asm"), forbid(unsafe_code))]` and `#![cfg_attr(feature = "asm", deny(unsafe_code))]`, permitting `#[allow(unsafe_code)]` only inside the internal `asm` module — while `ceexp_core` retains unconditional `#![forbid(unsafe_code)]`.)*
2. **A scalar mirror defines every result.** Each kernel exists in safe Rust in `ceexp_asm::scalar`. The kernels compute exact integer functions, so every path returns the same bits as the mirror, which the tests check.
3. **The CPU is read once, at run time.** `ceexp_asm::dispatch` detects the features with the standard library's `is_x86_feature_detected!` and `is_aarch64_feature_detected!` (part of `std`, not a dependency, and working on Linux, macOS and Windows alike, where `getauxval` exists only on Linux), and caches the result in a `OnceLock`. The levels are:
   - x86_64: `baseline` (`mul`, `adc`, `sbb`), `adx` (BMI2 and ADX), `avx2` (AVX2, and FMA since #306, as in x86-64-v3) and `avx512` (AVX-512F, VL and IFMA);
   - aarch64: `baseline` (`mul`, `umulh`, `adds`/`adcs`, NEON), which needs no detection;
   - every other target, WebAssembly included: the scalar mirror.
4. **`CEEXP_ASM_MODE` can only lower the level.** `auto` (the default), `scalar`, `baseline`, `adx`, `avx2` or `avx512` caps the level for tests and benchmarks. A request above what the CPU has gives the highest level it has: the variable never makes a kernel run an instruction that the CPU lacks. It is read once, with the CPU features.
5. **Inline assembly for carry chains, intrinsics for SIMD.** The carry-chain kernels (`add_n`, `sub_n`, `mul_1`, `addmul_1`, `submul_1`, the basecases, the shifts, `divrem_1`) use `core::arch::asm!`. SIMD kernels use the intrinsics of `core::arch` inside functions marked `#[target_feature(enable = "...")]`, so that the compiler allocates the registers. With the minimum Rust version at 1.85, such functions are `unsafe fn` (safe `#[target_feature]` functions need 1.86). The AVX-512 target features became stable only in Rust 1.89, so the AVX-512 IFMA kernels are inline assembly too, on explicitly named and clobbered registers, without mask registers; their detection, `is_x86_feature_detected!("avx512ifma")`, is stable since Rust 1.27. The CI job `msrv` builds the crates with Rust 1.85.
6. **Safe wrappers check every precondition.** Lengths and overlaps are checked before an `unsafe` kernel is entered; a violated precondition panics instead of reading or writing out of bounds.
7. **A Cargo feature turns the assembly off.** `ceexp_asm` has a default feature `asm`, and `ceexp_core` a default feature `asm` that enables it. Without it (the WebAssembly build, `--no-default-features`), `ceexp_asm` compiles only the scalar mirror and contains no `unsafe` code.
8. **Each path is tested where it can run** (CI jobs `asm-levels`, `sde`, `miri`, `platforms` and `rigor`, from #292).
   - Property tests compare every level available on the machine with the scalar mirror.
   - Miri runs the scalar mirror and the dispatch with the feature `asm` off.
   - In CI, the x86_64 tests run once per level of `CEEXP_ASM_MODE`, and once under `qemu-x86_64 -cpu qemu64`, a CPU with none of the extensions, where any stray instruction raises `SIGILL`. Those binaries link musl statically (`x86_64-unknown-linux-musl`), because a glibc built for x86-64-v3, as on Ubuntu's `amd64v3` archive, would raise it first.
   - The AVX-512 IFMA paths run under Intel SDE (a CI job, and locally), on an emulated Ice Lake server and Sapphire Rapids. `scripts/sde_run.sh` retries only the start-up failures of Pin, which happen before the program runs.
   - The aarch64 paths run on the `linux-aarch64` and `macos-arm64` runners, and locally under `qemu-aarch64`.
   - #308 adds AddressSanitizer and fuzzing of every path against the mirror.
9. **No version slower than the mirror.** A version enters the table of a level only if `rust/ceexp_asm/examples/limb_bench.rs` finds it no slower than the scalar mirror at any length from 1 to 8,192 limbs, or, for the products, at any length of a basecase up to 128 limbs. Its wrapper may hand the lengths where its block starts too slowly to a faster path: a single limb in Rust, the block of a lower level, or the mirror's own code (#293). The CI job `platforms` prints that comparison on every runner. The one exception is the `mul_basecase` of AVX-512 IFMA (#294). No machine at hand has IFMA, so it entered the table of level `avx512` on a count of its instructions, for two operands of 32 to 128 limbs. A runner with IFMA prints its time, and a loss there takes it out: on the five GitHub runners with IFMA of #350 it took 1.17 to 1.42 times as long as the version of `adx` at 32 limbs, and up to 1.06 times at 48, so it now takes two operands of 64 to 128 limbs only. The `powmod_batch` of AVX-512 IFMA (#306) had entered that table untimed too. Timed on the five GitHub runners with IFMA of #350, it took 2.2 to 4.6 times as long as the FMA version of level `avx2`, and was removed: level `avx512` takes the FMA version (`benchmarks/results/powmod_ifma_x86_64.md`).
10. **A read-only diagnostic.** `ceexp_core::cpu_features()` and `ceexp_core._native.cpu_features()` report the detected features and the level in use, for telemetry and bug reports.
11. **No digest kernel (#307, revised for #309).** The SHA-256 of a certificate stays on `hashlib`. Measured on the Copeland–Erdős digits at 10^5 digits, hashing takes 0.46 ms of the 77.7 ms of `certify_expansion` (0.59 %); OpenSSL, under `hashlib`, already takes SHA-NI on x86_64 and the cryptographic extensions of ARMv8 where the processor has them, so a kernel could at most match it, on paths that no machine at hand can time. The dispatch therefore reads neither SHA-NI nor the SHA-2 extension: it reads only the features that some kernel uses, and on aarch64, where every kernel takes the baseline, it reads nothing.

## Consequences

- The workspace gains `unsafe` code, confined to one crate whose every kernel has a safe twin.
- The CI gains jobs for Miri, the CPU levels, QEMU and SDE. Paths that no runner's hardware has are proved only on emulators.
- No C compiler or assembler enters the build: rustc assembles the inline code, on Linux, macOS and Windows alike, and the wheels stay reproducible.
- The speed of a wheel depends on the CPU that runs it, so the thresholds between algorithms are measured per architecture (#309), and the telemetry records the detected features.
- **When to revisit.** If the minimum Rust version reaches 1.86 (safe `#[target_feature]` functions), or if a target without `std` needs the kernels (the detection would then need CPUID directly).

## Alternatives Considered

- **External `.S` files built by a build script.** They need an assembler on every platform, and Linux, macOS and Windows use different calling conventions; inline assembly avoids both.
- **Wheels compiled for a CPU level, or `-C target-cpu=native`.** PyPI cannot choose a wheel by CPU level, and a wheel built for one CPU crashes on an older one.
- **Intrinsics only.** `_addcarryx_u64` and `_mulx_u64` exist, but compilers do not schedule two independent carry chains with them.
- **Detection crates (`cpufeatures`, `multiversion`).** External dependencies for what the standard library already provides.
