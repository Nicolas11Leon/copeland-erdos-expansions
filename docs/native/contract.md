# Native Kernels Contract (`ceexp-core`), Version 1

This document specifies how `ceexp` uses the optional Rust kernels of `ceexp-core`, and what each kernel must guarantee to be accepted. It covers issues #239 and #253 of the `v4.0` migration (epic #240). The packaging decision is recorded in [ADR-0004](../adrs/0004-nucleo-rust-opcional-ceexp-core.md).

## Components

| Path | Role |
| :--- | :--- |
| `rust/ceexp_core` | Pure Rust library: no Python dependency, `#![forbid(unsafe_code)]`, one module per kernel family, unit tests against independent oracles. |
| `rust/ceexp_py` | PyO3 bindings, built by maturin into the `ceexp-core` package: Python package `ceexp_core`, native module `ceexp_core._native`, abi3 for CPython ≥ 3.11. |
| `src/ceexp/_backend.py` | Discovery, contract check and backend selection. |
| `src/ceexp/<module>.py` | Public API: validates arguments and dispatches to the native kernel or to its own pure-Python code. |

## Loading and Selection

1. At import, `ceexp._backend` tries `import ceexp_core`. It uses the module only if `ceexp_core.CONTRACT_VERSION == ceexp._backend.NATIVE_CONTRACT`. When the package is missing, fails to load or implements another contract, `HAS_RUST` is `False` and `RUST_UNAVAILABLE_REASON` says why.
2. `CEEXP_BACKEND` (`auto`, `rust`, `gmpy2` or `stdlib`; default `auto`; case and surrounding spaces ignored) sets the process default once, at import. An unknown value, or a backend that is not available, makes the import fail with `ImportError`, so a parity run can never fall back to Python unnoticed.
3. `force_backend(name)` overrides the default for one block. The Rust-or-Python choice lives in a `ContextVar`: it is local to the thread or asyncio task that makes it. `force_backend("stdlib")` and `force_stdlib()` also disable `gmpy2` by replacing module globals. That part is process-wide and not thread-safe, but it can change only speed, because every backend returns the same results.
4. `native()` returns the `ceexp_core` module when the current context is `auto` or `rust` and the module is loaded; otherwise `None`. Public functions call it once per call, never per term.

## Calling Convention

1. **Python validates.** The public function keeps its argument checks, its results and its exception messages. It forwards to Rust only arguments inside the native domain: exact `int` values (not `bool`), bases from 2 to 256, and sizes up to `2**40`. Everything else takes the unchanged Python path.
2. **The GIL is released** while a kernel runs (`Python::detach`).
3. **Never abort.** Output buffers are reserved with `try_reserve`. An allocation failure becomes `MemoryError`, and an argument outside the domain becomes `ValueError`.
4. **Same objects.** A kernel returns the Python type and value of the pure-Python path: `list[int]` directly, or `bytes` that the wrapper turns into a list of digit values with `list(...)`, or `str`.
5. **Exactness.**
   - No floating-point value ever reaches a result. A float may only size a buffer, as the `primes_up_to` capacity hint does; such code must say so in a comment.
   - Kernels keep no global state.

## Contract Version 1

| Native function (positional only) | Serves | Native domain | Returns |
| :--- | :--- | :--- | :--- |
| `primes_up_to(limit)` | `constant.primes_up_to`, and through it `constant.first_primes` | `2 <= limit <= 2**40` | `list[int]` |
| `concatenation_digits(n_digits, base)` | `constant.concatenation_digits` | `1 <= n_digits <= 2**40`, `2 <= base <= 256` | `bytes`, one digit value per byte |
| `copeland_erdos_digits(n_digits)` | `constant.copeland_erdos_digits` | `1 <= n_digits <= 2**40` | `str` |
| `champernowne_digits(n_digits, base)` | `constant.champernowne_digits` | `1 <= n_digits <= 2**40`, `2 <= base <= 256` | `bytes`, one digit value per byte |

`CONTRACT_VERSION` and `__version__` are module attributes. Any change to this table, whether a new function or a change of semantics, raises the contract version on both sides in the same pull request.

## Acceptance of a Port

A kernel is merged only when all of the following hold:

1. **Rust unit tests** compare it with an independent oracle written in Rust: trial division, naive digit conversion, or exact rational recomputation.
2. **Differential tests** in `tests/test_native_kernels.py` compare `force_backend("rust")` with `force_stdlib()` on fixed inputs, on Hypothesis inputs, and on SHA-256 digests of outputs with a million digits or more.
3. **Golden corpora:** `tests/test_api_golden.py` (every public name) and `tests/test_parity_golden.py` (large kernels) pass on every available backend.
4. **Research verifiers** of P1–P17 and the JOSS scripts reproduce their manifests with `CEEXP_BACKEND=rust`.
5. **Rust gates:** `cargo fmt --check`, `cargo clippy -D warnings` and `cargo test` report nothing.

## Port Order (`v4.0` Backlog)

| Issue | Python modules | Planned Rust modules |
| :--- | :--- | :--- |
| #254 (R2.1) | `intervals.py` (`ExactInterval`), `compute/interval_ops.py` (`BinInterval`) | big-integer layer and outward-rounded intervals; the library is chosen by measurement, and its licence policy is the author's decision |
| #255 (R2.2) | `compute/real.py` (`NLPReal`), `compute/context.py`, `compute/decimal_predict.py` | lazy reals and precision contexts |
| #256 (R2.3) | `compute/constants.py`, `compute/transcendentals.py` | binary splitting and transcendental functions |
| #257 (R3.1) | `expansions.py` (Engel, Pierce, Lüroth and CF word batches, Lehmer, Half-GCD), `oppenheim.py`, hashing in `certificate.py` | the five maps and certificate digests |
| #258 (R3.2) | `algebraic.py`, `rootchains.py`, `experimental/rootchains.py`, `residue.py`, `laurent.py` | algebraic kernels, root chains, residues, `Q((t))` |
| #259 (R3.3) | `zeta.py` | Euler–Maclaurin with the tangent-number Bernoulli table |
| #260 (R4.1) | `generators/` | streaming generators (reusing `sieve.rs`) |
| #261 (R4.2) | `operators/` | positional and modular operators with `rayon` |
| #262 (R5.1) | `analyzers/` | heavy analyzer kernels behind `ExperimentMatrix` |
| #263 (R5.2) | all ported kernels | `proptest`, Hypothesis and differential fuzzing |
| #264 (R5.3) | packaging | wheels for Linux, macOS, Windows and WASM; PyPI; release gate `v4.0.0` |

`ceexp_core` uses no operating-system services (no threads, files or clocks), which keeps the `wasm32` target of #264 open. That build is not tested yet.

## Naming

Code follows the standard mathematical terminology of `AGENTS.md` §1. When a kernel implements one of the author's own discoveries, a `//` comment next to it gives the colloquial name in the registry format of [`docs/terminology.md`](../terminology.md). The name never appears in identifiers, in Rust doc comments (`///`, `//!`) or in generated documentation. Contract version 1 contains only classical objects (the sieve of Eratosthenes and the Copeland–Erdős and Champernowne constants), so it carries no such comments.
