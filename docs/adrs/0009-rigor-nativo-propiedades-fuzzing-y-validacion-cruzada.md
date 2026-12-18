# ADR-0009: Native Kernels Checked by Properties, Differential Fuzzing and Cross-Validated Verifiers in CI

- **Status:** Accepted
- **Date:** 2026-12-14
- **Issues:** #263 (R5.2), epic #240; extends level 2 of [ADR-0003](0003-puertas-de-calidad-ci-cd-y-oraculos-exactos.md) to the kernels of [ADR-0004](0004-nucleo-rust-opcional-ceexp-core.md)

## Context

Issue #263 asks for property tests of the Rust kernels (`proptest`), differential tests of Python against Rust (Hypothesis), a cross-validation on the research verifiers of P1–P17, and no regression in `tests/test_api_golden.py`.

Each port from R1 to R5.1 came with Rust unit tests, Python tests that compare the kernels with the pure-Python reference, and a run of the research verifiers under `CEEXP_BACKEND=rust` (job `rust-native`). Three gaps remained:

- **Volume.** The Rust unit tests check each kernel against an oracle on chosen inputs; a few also loop over a few thousand deterministic pseudo-random inputs (xorshift64* in `bigint.rs`, `decimal_predict.rs` and `expansions.rs`). No test drew thousands of cases of every kernel.
- **The dispatch of versions 8 to 10.** The Python tests of versions 1 to 7 draw Hypothesis inputs; those of versions 8 to 10 (`tests/test_native_generators.py`, `tests/test_native_operators.py`, `tests/test_native_analyzers.py`) use fixed and seeded random inputs only. In these versions the public functions decide what to forward by size thresholds, by the type of the sequence and element by element, and a mistake in those decisions shows only on the inputs around them.
- **What the verifiers print.** `verify-research` and `rust-native` check that each verifier exits with status 0. A verifier prints more values than it asserts, so two backends could both pass and still print different numbers.

ADR-0003 places fuzzing in its level 3, as an audit before a promotion to `main`. A kernel change that breaks a rare input should instead fail on its own pull request, before it reaches `qa`.

## Decision

1. **Properties in Rust, against oracles of their own.** `rust/ceexp_core/tests/properties.rs` holds `proptest` properties for the kernels of contract versions 1 to 10. Its oracles are written from definitions (trial division, long division, exact rationals, the recurrences and inequalities that define each result), never from the code of the kernels. Each property sets its number of cases for `cargo test`, from 24 to 1,024 by the cost of a case; `PROPTEST_CASES` overrides them all.
2. **`proptest` as a dev-dependency without its default features.** It is never compiled into `ceexp-core`. Without the features `fork` and `timeout` it starts no subprocess, and the properties set `failure_persistence: None`, so it writes no file into the repository. A failure prints its shrunk input, which a unit test can then keep.
3. **Differential fuzzing of the dispatch, in Python.** `tests/test_differential_fuzz.py` draws arguments for the public functions of versions 8 to 10 around every threshold, the 64-bit limit of the kernels, the length at which batches go to the thread pool and the elements that the kernels refuse, over every kind of sequence, and compares `force_backend("rust")` with `force_stdlib()` item by item, exceptions and messages included. `CEEXP_FUZZ_EXAMPLES` sets the number of examples.
4. **Cross-validation of the verifiers by their output.** `scripts/cross_validate_verifiers.py` runs every research verifier and the two JOSS scripts under `stdlib`, `gmpy2` and `rust`, and compares their outputs line by line after masking only what changes from one run or machine to the next: durations, sizes, ratios, timestamps, worker counts, package versions and backend names, with the padding that fixed-width fields add around them. Everything else, certified values, term counts and digests included, must be equal.
5. **One CI job, `rigor`.** It runs the three layers at depth (4,096 cases per property, 400 examples per fuzzing property, three backends) on Linux with Python 3.12, beside the other jobs, with a limit of 60 minutes. `rust-native` keeps the default case counts.

## Consequences

- Every pull request runs 4,096 cases of each of the 50 properties, 400 examples of each of the 19 fuzzing properties and 54 verifier runs (18 scripts on three backends). On the machine of the [contract](../native/contract.md#property-tests-differential-fuzzing-and-cross-validation), these took 3.7, 1.3 and 10.5 minutes.
- 18 crates enter `rust/Cargo.lock` as dev-dependencies of `ceexp_core`. Each is licensed under MIT or Apache-2.0, some also under other licenses, and none reaches the extension or the wheels. `proptest` 1.11 needs Rust 1.85, the MSRV of the workspace.
- The masks are a list in the script. A verifier that starts printing a new kind of measurement fails the job until the list covers it, which errs on the safe side. A mask that is too broad could hide a changed value, so the masks leave bare numbers alone except in the cells of table columns whose header names a unit of time.
- The Rust unit tests and `tests/test_native_*.py` stay: the properties add volume and independent oracles; they replace nothing.
- **When to revisit.** If a kernel needs a coverage-guided fuzzing target, or if the job outgrows its limit, which the case counts can trade against.

## Alternatives Considered

- **`quickcheck`.** Its generators belong to types rather than composable strategies, and its shrinking is weaker on the structured inputs here (intervals over a shared denominator, planted roots, Oppenheim schemes).
- **Coverage-guided fuzzing (`cargo fuzz`, libFuzzer).** It needs a nightly toolchain and a corpus to keep, and it finds crashes better than wrong values, which need an oracle anyway. Not excluded for later.
- **Comparing only exit statuses.** That is what `verify-research` already does; it misses a number that a verifier prints but does not check.
- **Comparing raw outputs.** Every timing would differ, and the JOSS table prints its timings in table cells without units.
- **Deep runs inside `rust-native`.** Its matrix runs two Python versions, so the deep runs would run twice, although the kernels do not depend on the Python version.
