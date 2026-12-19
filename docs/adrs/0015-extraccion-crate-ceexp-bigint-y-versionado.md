# ADR-0015: Extracción del Motor de Enteros Grandes al Crate `ceexp-bigint` y Política de Versionado

- **Status:** Proposed (activates on `v4.1.0` release merge)
- **Date:** 2026-12-19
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
4. **Phased migration without merge conflicts:**
   - This PR introduces `ADR-0015`, updates `AGENTS.md §2.1`, and scaffolds the publishable `rust/ceexp_bigint` crate verified with `cargo publish --dry-run`.
   - Moving the full `bigint/*` implementation from `ceexp_core` into `ceexp-bigint` and bumping `ceexp` / `ceexp-core` to `4.1.0` happens as the final integration commit on `qa` once all `v4.1.0` feature PRs (`B1.1`–`B5.2`) are merged.

## Consequences

- External Rust projects can depend on `ceexp-bigint` with `MIT OR Apache-2.0` licensing, `#![forbid(unsafe_code)]` core safety, `wasm32` support, and zero external dependencies.
- `ceexp` retains 100 % bit-for-bit parity across `rust+asm`, `rust+scalar`, `gmpy2`, and `stdlib`.
- No merge conflicts are introduced against the open `v4.1.0` PR stack (`#375`–`#392`).
