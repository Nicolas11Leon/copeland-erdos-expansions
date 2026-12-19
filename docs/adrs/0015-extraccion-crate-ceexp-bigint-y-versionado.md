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

1. **Compliant public crate name (`AGENTS.md §1`):**
   - The standalone Rust crate is named **`ceexp-bigint`** (dual-licensed `MIT OR Apache-2.0`, zero external dependencies).
   - No colloquial or personal names appear in the crate name, module paths, or public API identifiers of classical big-integer algorithms.
2. **First-party crate policy (`AGENTS.md §2.1` update):**
   - `ceexp_core::bigint` may consume the first-party in-workspace crate `ceexp-bigint` (and `ceexp_asm`), maintaining **zero third-party external crates** in the big-integer engine and **zero external C dependencies** (ADR-0012 decision 11).
3. **Decoupled `crates.io` versioning vs. coupled PyPI versioning:**
   - `ceexp-bigint` follows independent SemVer on `crates.io` (starting at `0.1.0`), allowing Rust consumers to depend on it without coupling to Python wheel releases.
   - `ceexp` and `ceexp-core` continue to share an identical release version on PyPI (e.g., `4.1.0`, ADR-0010), verified by CI.
4. **Unambiguous ordered execution sequence (acceptance strictly precedes extraction):**
   1. **Formal acceptance of `ADR-0015` (this PR, Phase 1):** remains `Proposed` until explicit author approval; on acceptance, record the policy acceptance date, synchronize `docs/adrs/README.md` to `Accepted`, and update `AGENTS.md §2.1` without duplicating `bigint` code or touching `rust/Cargo.toml`.
   2. **Crate extraction (Phase 2, targeting a revision where `Accepted` is already recorded and after `#375`–`#392` merge into `qa`):** move the existing `ceexp_core::bigint` implementation (preserving all unit tests, properties, and `ceexp_asm` parity) into `rust/ceexp_bigint`.
   3. **Parity & dependency verification:** confirm zero external crates, `#![forbid(unsafe_code)]`, `MIT OR Apache-2.0`, `wasm32`, and 100 % bit-for-bit parity across `rust+asm`, `rust+scalar`, `gmpy2`, and `stdlib`.
   4. **Dry-run packaging:** `cargo publish --dry-run -p ceexp-bigint` with zero warnings.
   5. **Multi-platform reproducibility:** verify reproducible wheels (`scripts/check_reproducible.py`) across Linux, macOS, and Windows with coupled `ceexp` / `ceexp-core` version `4.1.0`.
   6. **Publication & release:** publish `ceexp-bigint` to `crates.io` and `ceexp 4.1.0` + `ceexp-core 4.1.0` to PyPI.

## Required Verification Criteria for Phase 2

- `ceexp-bigint` must compile with `#![forbid(unsafe_code)]`, `MIT OR Apache-2.0` licensing, zero external dependencies, and zero warnings on `wasm32-unknown-unknown`.
- `ceexp` must preserve 100 % bit-for-bit parity across `rust+asm`, `rust+scalar`, `gmpy2`, and `stdlib` after consuming `ceexp-bigint` from `ceexp_core`.
- `cargo publish --dry-run -p ceexp-bigint` and reproducible multi-platform wheels (`scripts/check_reproducible.py`) must pass before any publication to `crates.io` or PyPI.
