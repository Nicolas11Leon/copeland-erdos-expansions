# ADR-0015: Extracción del Motor de Enteros Grandes al Crate `ceexp-bigint` y Política de Versionado

- **Status:** Accepted; amended on 2026-12-20 by Phase 2, before any publication, for the threads, thresholds and refusals of the engine ([Amendment](#amendment-2026-12-20-phase-2-threads-thresholds-and-refusals))
- **Date:** 2026-12-20
- **Milestones:** Policy accepted 2026-12-20 (Phase 1 merge, syncing `docs/adrs/README.md`, `ADR-0012`, and `AGENTS.md §2.1`) → Crate extraction (Phase 2) → Distributed release effect (`v4.1.0` release merge)
- **Tracking:** Epic E5 (#362), Ticket B5.3 (#365)

## Context

In `v4.0.0`, `ceexp_core::bigint` (ADR-0011) and `ceexp_asm` (ADR-0012) established a zero-dependency big-integer and assembly engine inside the `rust/` workspace. Under `AGENTS.md §2.1` and ADR-0010, two rules currently govern this code:

1. Big-integer arithmetic passes exclusively through `ceexp_core::bigint` with no external crates (ADR-0011).
2. `ceexp` (Python) and `ceexp-core` (Rust/PyO3 wheel) share a single coupled version number (ADR-0010).

Publishing the standalone big-integer engine to `crates.io` requires defining a clear first-party crate policy, a compliant public crate name under `AGENTS.md §1`, and an independent semantic-versioning policy for the Rust crate without weakening either the zero-external-dependency guarantee or the coupled `ceexp` / `ceexp-core` Python release contract.

## Decision

1. **Compliant public crate name and dual licensing (`AGENTS.md §1` & `§2.1`):**
   - The standalone Rust crate is named **`ceexp-bigint`** with **zero external dependencies**.
   - `ceexp-bigint` is explicitly dual-licensed **`MIT OR Apache-2.0`** (standard for `crates.io` crates, providing Apache-2.0's explicit patent grant alongside MIT compatibility with the repository's root `LICENSE` file and `AGENTS.md §2.1`). Phase 2 extraction must bundle both `LICENSE-MIT` and `LICENSE-APACHE` inside `rust/ceexp_bigint/` and declare `license = "MIT OR Apache-2.0"` in `rust/ceexp_bigint/Cargo.toml`.
   - No colloquial or personal names appear in the crate name, module paths, or public API identifiers of classical big-integer algorithms.
2. **Self-contained assembly integration (amending ADR-0012 Decision 1 to remove `ceexp_asm` `publish = false` blocker):**
   - A published crate on `crates.io` cannot depend on a workspace crate marked `publish = false`. Therefore, during Phase 2 extraction, the limb/NTT assembly kernels and safe scalar mirror currently in `ceexp_asm` (ADR-0012) are **integrated directly inside `ceexp-bigint`** behind the default `asm` feature (leaving `ceexp-bigint` completely self-contained with zero workspace or third-party dependencies).
   - **Explicit amendment to ADR-0012 Decision 1:** ADR-0012 Decision 1 isolated all `unsafe` code inside a separate `publish = false` crate (`rust/ceexp_asm`). This ADR explicitly amends ADR-0012 Decision 1 so that `unsafe` isolation moves from crate-level to module-level inside `ceexp-bigint`, enforced by:
     - `#![cfg_attr(not(feature = "asm"), forbid(unsafe_code))]` (guaranteeing zero `unsafe` under `--no-default-features` and `wasm32-unknown-unknown`);
     - `#![cfg_attr(feature = "asm", deny(unsafe_code))]` at the crate root, with `#[allow(unsafe_code)]` permitted **only** inside the internal `asm` dispatch module (keeping all high-level big-integer modules safe Rust and preserving `ceexp_core`'s unconditional `#![forbid(unsafe_code)]`).
     - `docs/adrs/0012-crate-ceexp-asm-dispatch-runtime.md` is annotated with `Amended by ADR-0015` (and reflected in `docs/adrs/README.md`).
   - **Workspace access for `ceexp_core` and `rust/fuzz`:** Because `ceexp_core::expansions` (`mat2_apply`, `mul_1`, `addmul_1`, `mul_1_in`), `ceexp_core::lib` (CPU feature diagnostics), and `rust/fuzz` call the limb/dispatch kernels directly, `ceexp-bigint` re-exports those low-level entry points through a dedicated `#[doc(hidden)] pub mod limb` module (explicitly documented as workspace-internal and exempt from public SemVer guarantees), eliminating code duplication and maintaining a single runtime CPU dispatch table.
   - `AGENTS.md §2.1` is updated so `ceexp_core::bigint` may consume the first-party crate `ceexp-bigint` in Phase 2 while preserving **zero third-party external crates** and **zero external C dependencies** (ADR-0012 decision 11).
3. **Decoupled `crates.io` versioning vs. coupled PyPI versioning:**
   - `ceexp-bigint` follows independent SemVer on `crates.io` (starting at `0.1.0`), allowing Rust consumers to depend on it without coupling to Python wheel releases.
   - `ceexp` and `ceexp-core` continue to share an identical release version on PyPI (e.g., `4.1.0`, ADR-0010), verified by CI.
4. **Unambiguous ordered execution sequence (acceptance strictly precedes extraction):**
   1. **Formal acceptance of `ADR-0015` (this PR, Phase 1):** accepted on `2026-12-20` with `docs/adrs/README.md` synchronized to `Accepted`, `ADR-0012` Decision 1 annotated as amended, and `AGENTS.md §2.1` updated without duplicating `bigint` code or touching `rust/Cargo.toml`.
   2. **Crate extraction (Phase 2, targeting a revision where `Accepted` is already recorded and after `#375`–`#392` merge into `qa`):** move the existing `ceexp_core::bigint` implementation and its internal `asm` limb/NTT kernels (preserving all unit tests, `proptest` properties, and `CEEXP_ASM_MODE` dispatch parity) into `rust/ceexp_bigint` alongside `LICENSE-MIT` and `LICENSE-APACHE`.
   3. **Parity & dependency verification:** confirm zero external crates, `#![forbid(unsafe_code)]` under `--no-default-features`, `MIT OR Apache-2.0` license files packaged, clean `wasm32-unknown-unknown` build, and 100 % bit-for-bit parity across `rust+asm`, `rust+scalar`, `gmpy2`, and `stdlib`.
   4. **Dry-run packaging:** `cargo publish --dry-run -p ceexp-bigint` with zero warnings and zero unpublished path dependencies.
   5. **Multi-platform reproducibility:** verify reproducible wheels (`scripts/check_reproducible.py`) across Linux, macOS, and Windows with coupled `ceexp` / `ceexp-core` version `4.1.0`.
   6. **Publication & release:** publish `ceexp-bigint` to `crates.io` and `ceexp 4.1.0` + `ceexp-core 4.1.0` to PyPI.

## Required Verification Criteria for Phase 2

- `ceexp-bigint` must be self-contained (internal `asm` module, no dependency on `publish = false` crates, zero external crates), bundle `LICENSE-MIT` and `LICENSE-APACHE` (`MIT OR Apache-2.0`), compile with `#![forbid(unsafe_code)]` under `--no-default-features`, and build with zero warnings on `wasm32-unknown-unknown`.
- `ceexp` must preserve 100 % bit-for-bit parity across `rust+asm`, `rust+scalar`, `gmpy2`, and `stdlib` after consuming `ceexp-bigint` from `ceexp_core`.
- `cargo publish --dry-run -p ceexp-bigint` and reproducible multi-platform wheels (`scripts/check_reproducible.py`) must pass before any publication to `crates.io` or PyPI.

## Amendment (2026-12-20, Phase 2: threads, thresholds and refusals)

Phase 2 found three ties between the engine and the rest of `ceexp_core` that the decisions above leave open:

1. **Threads.** From 8,192 points on (`PARALLEL_LEN`), the engine ran the three primes of a number-theoretic transform on the `rayon` pool of `ceexp_core` (`ceexp_core::threads`), and so did the three products of `Int::fraction_join` when its caller asked for threads. It also read the width of that pool to choose its crossover table between Toom-3 and the transforms (`ntt::faster`: `THREADED_FROM` with three threads or more, `SEQUENTIAL_FROM` otherwise). `rayon` is a third-party crate, which Decision 1 excludes.
2. **Thresholds.** The nine thresholds of the engine, and the mode in which the calibration times its transforms (`CEEXP_TUNE_NTT_MODE`), are read from `CEEXP_TUNE_*` variables when the crate is compiled, by `ceexp_core::tune::tuned` (#309). The same function reads the two thresholds of the radical sieve of `ceexp_core`.
3. **Refusals.** The engine refused with `KernelError::Alloc` and `KernelError::TooLarge`. That type belongs to `ceexp_core`, and its other variants (`InvalidArgument`, `DivisionByZero`) serve its own kernels and bindings.

The amendment decides:

1. **A parallelism hook set at run time.** `ceexp-bigint` has no thread pool, and no dependency to build one.
   - **The hook.** Its public module `threads` holds:
     - the trait `Parallelism`, with `width(&self) -> usize` and `join(&self, a: &mut (dyn FnMut() + Send), b: &mut (dyn FnMut() + Send))`;
     - `set_parallelism(&'static dyn Parallelism) -> Result<(), AlreadySet>`;
     - `width() -> usize`.
   - **Lending a pool.** A host lends its pool once per process, kept in a `std::sync::OnceLock`, as a logger is set once in the `log` crate.
     - The engine reads the pool with one atomic load. Without a pool, it runs both parts of every join on the calling thread.
     - The parts go to the pool as references to closures on the caller's stack, so a join allocates nothing on the heap.
   - **Safety and WebAssembly.** The module is safe Rust, under the crate's `forbid(unsafe_code)` or `deny(unsafe_code)` (item 5). It builds without warnings for `wasm32-unknown-unknown` with `--no-default-features`, where no host lends a pool.
   - **The host in this workspace.** `ceexp_core::threads::lend_to_engine()` lends the `rayon` pool of `ceexp_core` when its feature `parallel` is on. It keeps the guard of a forked child, which runs on its calling thread.
     - `ceexp_py` calls it when Python imports `ceexp_core._native`, before any kernel runs.
     - The examples of `ceexp_core` that time the engine, and the fuzz targets that reach it, call it at their start.
     - A Rust program that omits the call gets the same values, with the sequential crossover table. From 8,192 points on, on machines with three threads or more, it is slower.
   - **Rejected alternatives:**
     - An optional dependency on `rayon` behind a feature of `ceexp-bigint`. Every consumer that enables the feature builds a third-party crate, and gets a second pool when its version of `rayon` differs from that of `ceexp_core`.
     - Scoped threads of the standard library inside the engine. They run outside the host's pool and ignore `RAYON_NUM_THREADS`. Each join spawns a thread, and nested product trees oversubscribe the CPU.
2. **Thresholds.** `tune` moves to `ceexp-bigint`, hidden from its documentation, and `ceexp_core` reads the thresholds of its radical sieve with the same function.
   - The names, bounds and defaults of the `CEEXP_TUNE_*` variables do not change.
   - Cargo rebuilds each crate when one of its own variables changes.
   - `benchmarks/calibrate_thresholds.py` checks the bounds with the unit tests of both crates.
3. **Refusals.** `ceexp-bigint` defines `Error`, with the variants `Alloc` and `TooLarge`; it implements `Display` and `std::error::Error`.
   - `ceexp_core` converts it with `From<ceexp_bigint::Error> for KernelError`, one variant for one. The bindings raise `MemoryError` for both, as before.
   - The match has no catch-all arm: a refusal added to the engine stops the build of `ceexp_core` until it has a mapping.
4. **Items hidden from the documentation.** Besides `limb` (Decision 2), `ceexp_core` uses the following items, which become `#[doc(hidden)] pub` and stay outside the semantic versioning of the crate:
   - the modules `raw` and `tune`;
   - `Int::fraction_join`, `Int::mat2_images` and `Int::magnitude_limbs`;
   - `fraction_sum_words`, `FRACTION_WORDS_MAX` and `add_mul_limbs`.

   `ceexp_core` re-exports the crate as `ceexp_core::bigint`, so the paths of `ceexp_core`, of `ceexp_py` and of the fuzz targets do not change.
5. **Unsafe code by target.** This item refines the attributes of Decision 2, which keyed them on the feature `asm` alone. They also take the architecture into account, since only x86_64 and aarch64 have versions in assembly or SIMD:
   - the crate forbids unsafe code (`forbid(unsafe_code)`) without the feature `asm`, and also with it on any other architecture, as on `wasm32-unknown-unknown` with the default features;
   - with `asm` on x86_64 and aarch64, it denies unsafe code (`deny(unsafe_code)`) everywhere except in `asm::arch`, the versions in assembly and SIMD, and `asm::dispatch`, which calls them. Decision 2 named the dispatch module only; both are submodules of the internal module `asm`.

Consequences:

- **Crossover.** The crossover between Toom-3 and the transforms follows the lent pool, as it followed the pool of `ceexp_core`. The unit test of `ntt::faster` checks both tables, at the fixed widths 1 and 3, on any machine.
- **Tests of the hook:**
  - The unit tests of `ceexp-bigint` run with no pool lent.
  - `tests/threads.rs` lends a pool of scoped threads, of width 4. It checks long products and fraction joins on that pool against the schoolbook product.
  - The unit tests of `threads` check the order of the values, the propagation of a panic, and a pool that skips a closure; they also run under Miri.
  - A test of `ceexp_core` checks that its pool is lent once and that the engine reads its width.
- **No regression.** The extraction is measured against `qa` under the protocol of A5.2, in time and in peak memory.
