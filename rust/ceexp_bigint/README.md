# `ceexp-bigint`

Zero-dependency, `MIT OR Apache-2.0`, `#![forbid(unsafe_code)]` arbitrary-precision integer
primitives extracted from the [`ceexp`](https://github.com/Nicolas11Leon/copeland-erdos-expansions)
workspace under **ADR-0015**.

## Design Guarantees

- **Zero external dependencies** (no C libraries, no OpenSSL, no GMP).
- **`#![forbid(unsafe_code)]`** in the portable Rust core (`wasm32-unknown-unknown`-clean).
- **Independent SemVer** on `crates.io` (decoupled from `ceexp` / `ceexp-core` Python releases).
