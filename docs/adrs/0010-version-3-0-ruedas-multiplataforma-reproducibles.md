# ADR-0010: Release 3.0 Ships `ceexp-core` as Reproducible Wheels for Linux, macOS and Windows

- **Status:** Proposed
- **Date:** 2026-12-14
- **Issues:** #264 (R5.3), epic #240; publishes the kernels of [ADR-0004](0004-nucleo-rust-opcional-ceexp-core.md) through the trusted delivery of [ADR-0003](0003-puertas-de-calidad-ci-cd-y-oraculos-exactos.md)

## Context

Issue #264 asks for a CI matrix on Linux, macOS and Windows plus a WebAssembly target, a comparison of time and memory against `v2.5.0`, reproducible wheels, and the release tag. The issue names the release `v4.0.0`. The author set it to 3.0.0 instead, and reserved 4.0 for the assembly kernels that come later (Phase 5 of the [roadmap](../ROADMAP.md)). For WebAssembly the author asked only for a check that the kernels compile.

The state before #264:

- **Platforms.** Every CI job ran on Ubuntu: the CI had never run `ceexp`, which is pure Python, on macOS or Windows. `ceexp-core` was built only from source (`pip install ./rust/ceexp_py`), and was not on PyPI, so using the kernels needed a Rust toolchain.
- **Reproducibility.** Nothing checked that two builds of the same sources give the same wheel. maturin 1.16 adds a software bill of materials (CycloneDX) to the wheel, which carries the time of the build. Two builds without `SOURCE_DATE_EPOCH` therefore differ, and two builds with it are identical, even with different target directories (measured on Linux). The `ceexp` wheel built by setuptools is identical across builds too. Its sdist is not: setuptools writes the build time into the tar and gzip headers, although the files inside are the same.
- **Windows.** The MSVC linker writes the build time into every DLL unless it is given `/Brepro`, and rustc does not pass that flag.
- **WebAssembly.** Without its default feature `parallel`, `ceexp_core` uses no thread, file or clock. It compiles for `wasm32-unknown-unknown` with no change, and clippy reports nothing there.
- **Speed without the kernels.** In a pure-Python install, the functions that run once per term still called `call_native()`, which then returned `None`. Against `v2.5.0` that call made `modular_power_residue` 32 % slower, `iter_modular_residue` 38 %, `format_in_base` 18 %, and `rad` and `detect_patterns` 9 to 10 % (measured on 100,000 to 200,000 terms). `iter_z_inv_b_primes` was about 5 % slower, because each prime passed through two more generators than in `v2.5.0`: its own and that of `iter_primes`, which choose between a native stream and the Python code.

## Decision

1. **One version for both packages.**
   - From 3.0.0 on, `ceexp` and `ceexp-core` are released together under the same number: `ceexp.__version__` and the workspace version of `rust/Cargo.toml`.
   - `ceexp` loads `ceexp-core` only when both implement the same contract version, so a new contract version needs a new minor release.
   - The extra `ceexp[rust]` requires `ceexp-core~=3.0.0`: the patch releases of the same minor line. It is named after the backend `CEEXP_BACKEND=rust`, and replaces the `ceexp[native]` that ADR-0004 planned.
   - `tests/test_docs_sync.py` checks the three numbers against each other, and the publish workflow checks both versions against the release tag.
2. **abi3 wheels for five platforms.** Each platform gets one `cp311-abi3` wheel, built on a native runner:
   - Linux x86_64 and aarch64, as manylinux2014, built inside the manylinux containers by `PyO3/maturin-action`;
   - macOS arm64 and x86_64;
   - Windows x86_64.

   A source distribution comes with them. On other platforms `pip` builds that sdist, which needs Rust 1.85 or later.
3. **The CI tests the release build on every platform.** The new job `platforms` builds the wheel the way the release does, on the five runners. Each entry runs the Rust tests, then the whole Python suite on pure Python before the wheel is installed, then the suite again on the installed wheel with `CEEXP_BACKEND=rust`. Python 3.11, the floor of the abi3 wheel, and Python 3.14, the newest, each run on Linux, macOS and Windows.
4. **Reproducible wheels, checked.**
   - Every wheel carries the date of the last commit as its build time (`SOURCE_DATE_EPOCH`, passed into the manylinux container).
   - `rust/.cargo/config.toml` passes `/Brepro` to the MSVC linker.
   - The wheel leaves out the bytecode that a development install leaves next to the sources.
   - The job `platforms` builds each `ceexp-core` wheel twice from a clean build directory, and `build-package` builds the `ceexp` wheel twice. `scripts/check_reproducible.py` requires the same bytes and, when they differ, names the archive members that differ.
5. **WebAssembly: a compile check.** The new job `wasm` runs the Rust tests without `parallel` on Linux, then builds and lints `ceexp_core` for `wasm32-unknown-unknown` with `-D warnings`. Nothing runs the WebAssembly build, and no WebAssembly package is made.
6. **Trusted Publishing for `ceexp-core`.**
   - On a published GitHub release, `publish.yml` builds the five wheels and the sdist, runs the whole suite on each wheel with `CEEXP_BACKEND=rust`, and publishes `ceexp-core` with attestations from the environment `pypi`.
   - `ceexp` is published after `ceexp-core`, because its extra `rust` requires it.
   - PyPI accepts the first upload only once the owner of the project has registered the publisher: project `ceexp-core`, workflow `publish.yml`, environment `pypi`.
7. **No dispatch cost without the kernels.** The functions that run once per term test whether `ceexp-core` is loaded before they call `call_native()`. When it is not loaded, the power residues call `pow()` directly, as `v2.5.0` did. The generators of Z[1/b] filter their primes and semiprimes in their own loop again, and keep their delegating generator only for the hand-over of a native stream. `tests/test_backend_selector.py` checks that a pure-Python install never asks for a kernel in the functions that run once per term.
8. **Line endings.** `.gitattributes` checks text files out with LF on every platform, because the tests and the verifiers compare some files byte for byte.

## Consequences

- `pip install "ceexp[rust]"` installs the native kernels without a Rust toolchain on the five platforms. `pip install ceexp` is unchanged and needs nothing else.
- Every pull request runs the six entries of `platforms` (two of them on macOS runners) and the job `wasm`; the slowest entry runs the Python suite twice. The CI now has 13 jobs.
- `benchmarks/bench_release.py` measures 16 calls of the public API under `v2.5.0` and 3.0, each in a fresh process. Every call returns the same SHA-256 digest under all six configurations, and the figures are in the [contract](../native/contract.md#release-30-against-v250). With the kernels, the calls run 2.7 to 33 times faster than under `v2.5.0`. Without them, 3.0 takes 99 to 102 % of the time of `v2.5.0` in 12 of the 16 calls, and no call peaks higher in memory.
- Without the kernels, the four generators of the benchmark stay 1 to 5 % slower than in `v2.5.0`. Each term still passes through the generator that chooses between the native stream and the Python code, and removing it would need a second copy of that code.
- Two more inputs enter the release: `PyO3/maturin-action`, pinned to the commit of v1.51.0, and the manylinux2014 images that it pulls by their tag `latest`. The CI compares two builds in the same run and the same image; a later build in a newer image may differ.
- Reproducibility assumes the same toolchain, the same image and the same source path, because the bill of materials that maturin writes records the path of the sources.
- The job `wasm` proves that the kernels compile and pass clippy for `wasm32`, whose `usize` has 32 bits. It does not prove that they compute correctly there: their tests run on 64-bit Linux.
- `ceexp-core` must be published again with every release of `ceexp`, even when the kernels have not changed.
- **When to revisit.** When a user needs another platform (musllinux, Windows on ARM) or a WebAssembly package (Pyodide), or when `maturin-action` or the manylinux images change their defaults.

## Alternatives Considered

- **cibuildwheel.** It builds and tests one wheel per Python version. With abi3, one build per platform is enough, and the workflows that `maturin generate-ci github` writes use `maturin-action`.
- **One universal2 wheel for macOS.** One build would cover both architectures, but testing its x86_64 half still needs an x86_64 runner, and every Mac would download both halves.
- **Independent versions for the two packages.** The extra would then need a range tied to the contract version, which `pip` cannot see. One number for each release is simpler, at the cost of republishing an unchanged `ceexp-core`.
- **manylinux_2_28.** It drops the systems with glibc 2.17 to 2.27, which manylinux2014 still covers, and nothing in the kernels needs a newer glibc.
- **Running the WebAssembly build** (wasmtime, Pyodide). Outside the scope that the author chose for 3.0.
