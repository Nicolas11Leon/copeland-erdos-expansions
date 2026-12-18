# ADR-0004: Optional Rust Kernels in a Separate `ceexp-core` Distribution

- **Status:** Accepted
- **Date:** 2026-12-11
- **Issues:** #239, #253 (epic #240, release 3.0.0, which the issues call `v4.0.0`; see [ADR-0010](0010-version-3-0-ruedas-multiplataforma-reproducibles.md))

## Context

The 3.0 line moves the hot kernels of `ceexp` to Rust (epic #240). [ADR-0002](0002-arquitectura-modular-stdlib-y-aceleracion-gmp.md) requires that `ceexp` installs and runs on the Python standard library alone, with optional accelerators that never change a result. If the Rust code were compiled into `ceexp` itself, with maturin as its build backend, installing from the sdist would require a Rust compiler. That breaks `pip install ceexp` on every platform without a prebuilt wheel.

## Decision

1. **Two distributions, one repository.**
   - `ceexp` stays pure Python, built by setuptools, with zero runtime dependencies, exactly as today.
   - The Rust code lives in a Cargo workspace under `rust/`:
     - `ceexp_core` is a pure Rust library with no Python dependency and `#![forbid(unsafe_code)]`;
     - `ceexp_py` holds the PyO3 bindings, which maturin builds into the separate, optional package `ceexp-core`. It installs the Python package `ceexp_core` with the native module `ceexp_core._native`, as abi3 wheels for CPython 3.11 and later.
2. **Transparent selection.**
   - `ceexp._backend` imports `ceexp_core` when it is installed and implements the same contract version (`NATIVE_CONTRACT`). Otherwise `ceexp` runs without it.
   - `CEEXP_BACKEND=auto|rust|gmpy2|stdlib` sets the process default, and `force_backend()` overrides it per block. The Rust-or-Python choice is stored in a `ContextVar`.
   - Asking for an unavailable backend raises an error instead of falling back silently.
3. **Python remains the reference.**
   - Every native function has a pure-Python twin that defines its results and its exceptions. The Python wrapper validates the arguments and forwards to Rust only the inputs inside the native domain.
   - Parity is tested on every backend: the golden corpora, the differential suite `tests/test_native_kernels.py`, Rust unit tests against independent oracles, and the research verifiers run with `CEEXP_BACKEND=rust`.
4. **Big integers are decided later.**
   - Contract version 1 needs only machine integers.
   - The big-integer library is chosen in #254 (R2.1), after measuring the candidates. Whether a library under LGPL may be bundled, or only MIT/Apache ones, is the author's decision.
5. **Publication follows the wheels.** The extra is added when multi-platform wheels are published to PyPI (#264). It is `ceexp[rust]`, which requires `ceexp-core~=3.0.0` ([ADR-0010](0010-version-3-0-ruedas-multiplataforma-reproducibles.md)). Before 3.0.0, `ceexp-core` is built from source with `pip install ./rust/ceexp_py`.

## Alternatives Considered

- **maturin as the build backend of `ceexp`.** Rejected: the sdist would need Rust to install.
- **One `ceexp` package built by setuptools-rust, with an optional extension and a pure fallback.** This is viable and would make the native kernels the default wherever a wheel exists. It was set aside for now because it ties the pure package's build to Rust tooling. It can be revisited when the wheel matrix exists (#264).

## Consequences

- `pip install ceexp` is unchanged: no compiler and no runtime dependency.
- `ceexp` and `ceexp-core` have separate version numbers. The integer contract version, checked at import, keeps an incompatible pair from being used together.
- CI gains the `rust-native` job: `cargo fmt`, `clippy -D warnings` and `cargo test`, then the whole Python suite and the research verifiers with `CEEXP_BACKEND=rust`.
- `AGENTS.md` §2.1–§2.3 now name the Rust kernels as an optional accelerator and add three-backend parity and the Rust gates.
