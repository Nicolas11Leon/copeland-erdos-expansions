# ADR-0015: Extracción del Motor de Enteros Grandes al Crate `ceexp-bigint` y Política de Versionado

- **Status:** Proposed
- **Date:** 2026-12-19
- **Milestones:** Policy acceptance & extraction authorization (Phase 1 merge, syncing `docs/adrs/README.md` to `Accepted`) → Crate extraction (Phase 2, branching from a revision where `Accepted` is recorded) → Distributed release effect (`v4.1.0` release merge)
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
     - Upon formal acceptance of `ADR-0015`, `docs/adrs/0012-crate-ceexp-asm-dispatch-runtime.md` will be annotated with `Amended by ADR-0015`.
   - **Workspace access for `ceexp_core` and `rust/fuzz`:** Because `ceexp_core::expansions` (`mat2_apply`, `mul_1`, `addmul_1`, `mul_1_in`), `ceexp_core::lib` (CPU feature diagnostics), and `rust/fuzz` call the limb/dispatch kernels directly, `ceexp-bigint` re-exports those low-level entry points through a dedicated `#[doc(hidden)] pub mod limb` module (explicitly documented as workspace-internal and exempt from public SemVer guarantees), eliminating code duplication and maintaining a single runtime CPU dispatch table.
   - Once `ADR-0015` is marked `Accepted`, `AGENTS.md §2.1` will be updated so `ceexp_core::bigint` consumes the first-party crate `ceexp-bigint` while preserving **zero third-party external crates** and **zero external C dependencies** (ADR-0012 decision 11). `AGENTS.md` is intentionally NOT modified while this ADR remains `Proposed`.
3. **Decoupled `crates.io` versioning vs. coupled PyPI versioning:**
   - `ceexp-bigint` follows independent SemVer on `crates.io` (starting at `0.1.0`), allowing Rust consumers to depend on it without coupling to Python wheel releases.
   - `ceexp` and `ceexp-core` continue to share an identical release version on PyPI (e.g., `4.1.0`, ADR-0010), verified by CI.
4. **Unambiguous ordered execution sequence (acceptance strictly precedes extraction):**
   1. **Formal acceptance of `ADR-0015` (this PR, Phase 1):** remains `Proposed` until explicit author approval; on acceptance, record the policy acceptance date, synchronize `docs/adrs/README.md` to `Accepted`, and update `AGENTS.md §2.1` without duplicating `bigint` code or touching `rust/Cargo.toml`.
   2. **Crate extraction (Phase 2, targeting a revision where `Accepted` is already recorded and after `#375`–`#392` merge into `qa`):** move the existing `ceexp_core::bigint` implementation and its internal `asm` limb/NTT kernels (preserving all unit tests, `proptest` properties, and `CEEXP_ASM_MODE` dispatch parity) into `rust/ceexp_bigint` alongside `LICENSE-MIT` and `LICENSE-APACHE`.
   3. **Parity & dependency verification:** confirm zero external crates, `#![forbid(unsafe_code)]` under `--no-default-features`, `MIT OR Apache-2.0` license files packaged, clean `wasm32-unknown-unknown` build, and 100 % bit-for-bit parity across `rust+asm`, `rust+scalar`, `gmpy2`, and `stdlib`.
   4. **Dry-run packaging:** `cargo publish --dry-run -p ceexp-bigint` with zero warnings and zero unpublished path dependencies.
   5. **Multi-platform reproducibility:** verify reproducible wheels (`scripts/check_reproducible.py`) across Linux, macOS, and Windows with coupled `ceexp` / `ceexp-core` version `4.1.0`.
   6. **Publication & release:** publish `ceexp-bigint` to `crates.io` and `ceexp 4.1.0` + `ceexp-core 4.1.0` to PyPI.

## Required Verification Criteria for Phase 2

- `ceexp-bigint` must be self-contained (internal `asm` module, no dependency on `publish = false` crates, zero external crates), bundle `LICENSE-MIT` and `LICENSE-APACHE` (`MIT OR Apache-2.0`), compile with `#![forbid(unsafe_code)]` under `--no-default-features`, and build with zero warnings on `wasm32-unknown-unknown`.
- `ceexp` must preserve 100 % bit-for-bit parity across `rust+asm`, `rust+scalar`, `gmpy2`, and `stdlib` after consuming `ceexp-bigint` from `ceexp_core`.
- `cargo publish --dry-run -p ceexp-bigint` and reproducible multi-platform wheels (`scripts/check_reproducible.py`) must pass before any publication to `crates.io` or PyPI.
