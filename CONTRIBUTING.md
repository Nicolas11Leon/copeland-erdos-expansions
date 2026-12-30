# Contributing to ceexp

Contributions, bug reports, new certified constants, new arithmetic engine adapters, and new applications are welcome.

## Development Setup

```bash
git clone https://github.com/Nicolas11Leon/copeland-erdos-expansions.git
cd copeland-erdos-expansions
PYTHONPATH=src python3 -W error::DeprecationWarning:ceexp -m unittest discover -s tests -v
```

The same tests, with as many files at the same time as the machine has processors (the CI jobs `platforms`, `rust-native` and `rigor` run them this way):

```bash
PYTHONPATH=src python3 -W error::DeprecationWarning:ceexp scripts/run_tests.py
```

Static checks (same commands as CI):

```bash
ruff check --select E,F,W --ignore E501 src/ceexp tests
mypy --ignore-missing-imports --warn-unused-ignores --warn-redundant-casts --disallow-untyped-defs src/ceexp
```

To run the precision-failure benchmark (optionally with `gmpy2` and/or `mpmath`):

```bash
PYTHONPATH=src python3 -m ceexp.benchmark 50000
```

## Checking that an Optimisation Changes Nothing

Two golden corpora record the outputs of the reference implementation, and every change must
reproduce them bit for bit on the default backend and under `force_stdlib()`:

- `tests/test_api_golden.py` runs every public function, method and operator of `ceexp` on fixed
  inputs chosen on both sides of each internal size threshold (about 470 cases, a few seconds).
  Its coverage check fails when a public name has no case, so new API needs a case (or an
  `EXEMPT` entry with a reason).
- `tests/test_parity_golden.py` runs the certified kernels on inputs of up to 60,000 digits.

Run both before and after the change; each prints its slowest cases and lists any case whose
output moved:

```bash
PYTHONPATH=src python3 tests/test_api_golden.py
PYTHONPATH=src python3 tests/test_parity_golden.py
```

Regenerate a fixture with `--write` only when an output change is intended and reviewed (the
fixture diff shows one line per changed case), never to make an optimisation pass.

## Working on the Rust Kernels

The optional Rust kernels live in `rust/` ([ADR-0004](docs/adrs/0004-nucleo-rust-opcional-ceexp-core.md); the contract is in [`docs/native/contract.md`](docs/native/contract.md)). `ceexp_core` is the pure Rust library and `ceexp_py` holds the PyO3 bindings that build the `ceexp-core` package. You need Rust 1.85 or later; CI pins 1.100.0.

```bash
cd rust && cargo fmt --all && cargo clippy --workspace --all-targets -- -D warnings && cargo test -p ceexp_core --release
```

```bash
pip install ./rust/ceexp_py
```

```bash
CEEXP_BACKEND=rust PYTHONPATH=src python3 -W error::DeprecationWarning:ceexp -m unittest discover -s tests
```

Users get the same kernels from the wheels on PyPI with `pip install "ceexp[rust]"`. The kernels must also compile, without threads, for WebAssembly (after `rustup target add wasm32-unknown-unknown`):

```bash
cd rust && cargo clippy -p ceexp_core --no-default-features --target wasm32-unknown-unknown -- -D warnings
```

A port is ready for review when:

1. the Python function is still the reference: change semantics in Python first, with tests, never only in Rust;
2. the Rust code has unit tests against an independent oracle written in Rust;
3. the `tests/test_native_*.py` modules compare the native and pure-Python paths on fixed and Hypothesis inputs, and both golden corpora pass on every backend;
4. the research verifiers pass with `CEEXP_BACKEND=rust`;
5. the properties of `rust/ceexp_core/tests/properties.rs` and the differential fuzzing of `tests/test_differential_fuzz.py` cover the kernel, and `scripts/cross_validate_verifiers.py --backends stdlib,gmpy2,rust` finds no difference between the outputs of the verifiers.

When a kernel implements one of the author's own discoveries, add a `//` comment with its colloquial name from [`docs/terminology.md`](docs/terminology.md), in the registry format. Never use the name in identifiers or `///` doc comments (AGENTS.md §1).

## Releasing

`ceexp` and `ceexp-core` are released together under one version number ([ADR-0010](docs/adrs/0010-version-3-0-ruedas-multiplataforma-reproducibles.md)):

1. Set the same version in `src/ceexp/__init__.py` (`__version__`), in `rust/Cargo.toml` (`[workspace.package]`) and in the title of `docs/api.md`. When the minor version changes, move the extra `rust` of `pyproject.toml` to the new line (`ceexp-core~=X.Y.0`). `tests/test_docs_sync.py` checks all of them.
2. Date the release heading of `CHANGELOG.md`.
3. Merge into `main`, tag `vX.Y.Z` and publish a GitHub release. `publish.yml` checks the tag against both versions, builds the five wheels of `ceexp-core` and its sdist, runs the whole suite on each wheel, publishes `ceexp-core`, and then tests, builds and publishes `ceexp`.

Before the first release of `ceexp-core`, the owner of the project on PyPI registers its trusted publisher there (a "pending publisher"): project `ceexp-core`, owner `Nicolas11Leon`, repository `copeland-erdos-expansions`, workflow `publish.yml`, environment `pypi`.

## Ways to Contribute

1. **New engine adapters in `src/ceexp/benchmark.py`:** Add adapters for libraries such as `python-flint`, `bigfloat`, or native C/Rust arbitrary-precision backends and compare their divergence points against `certified_interval` (`gmpy2` and `mpmath` are already supported).
2. **New certified constants or expansions:** Any monotone cylinder expansion (like Engel, Pierce, Lüroth, or continued fractions) can use `ceexp.certified_interval` and should include unit tests against known OEIS or rational identities.
3. **Kernel optimizations:** Any optimization to `certified_interval` must preserve `_certified_single_pass_reference` untouched as a ground-truth oracle, pass differential tests in `tests/test_block_certification.py`, and leave both golden corpora unchanged.
4. **Pull Requests:** Keep changes focused, include unit tests in `tests/`, and ensure `unittest`, `ruff`, and `mypy` all pass cleanly.
