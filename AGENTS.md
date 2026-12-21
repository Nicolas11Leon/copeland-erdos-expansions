# Project Constitution & Operating Rules: `copeland-erdos-expansions` (`ceexp`)

This document codifies the permanent engineering, mathematical, and editorial rules for all AI agents and human contributors working in the `copeland-erdos-expansions` (`ceexp`) repository.

---

## 1. Strict Nomenclature & Originality Policy

1. **Formal Standard Terminology in Manuscripts and Public API:**
   - All academic manuscripts (`paper*/*.tex`, `paper/paper.md`) and the public Python API of `ceexp` MUST use 100% standard, journal-friendly mathematical terminology.
   - Personal or colloquial nicknames MUST NOT appear inside theorem statements, proofs, abstract/section headings, or public `ceexp` module/function/class identifiers (the pre-existing backwards-compatible alias `ceexp.nico_leon_series` and the explicit constant registry key `"leonian_primes_base2"` are the only legacy/registry exceptions).
2. **Authoritative Location & Required Format for Colloquial Author Names:**
   - Colloquial author names live **exclusively** in [`docs/terminology.md`](docs/terminology.md) and the concise mapping table in [`README.md`](README.md). The only other place they may appear is a source-only comment next to code that implements one of the author's own discoveries (`#` in Python, `//` in Rust), in the format below; never in identifiers, docstrings, Rust doc comments (`///`, `//!`) or generated documentation.
   - Every entry MUST follow the exact format:
     `Technical term used in papers & ceexp (colloquial author name)`
3. **Strict Originality Rule (Non-Negotiable):**
   - Colloquial author names may ONLY be assigned to objects, series, operators, constants, trap manifolds, dualities, or theorems **genuinely discovered or introduced by Nicolás León Parra**.
   - **NEVER** attach a colloquial author nickname to pre-existing classical mathematical objects, theorems, algorithms, or frameworks — including, without limitation:
     - Engel, Pierce, Lüroth, greedy Egyptian (Fibonacci–Sylvester), or regular continued-fraction expansions;
     - the Möbius function $\mu(n)$ or classical Dirichlet convolution;
     - the Teichmüller character / $p$-adic Teichmüller lift $\omega_p(b)$ or Monna map;
     - Wieferich primes or Fermat quotients;
     - Richaud–Degert quadratic fields, Pell equations, Cassini's identity, or Dickson/Lucas/Fibonacci sequences;
     - Shallit's predictable-expansion recurrences;
     - Besicovitch's theorem, Weyl's equidistribution criterion, Euler–Maclaurin summation, or Chebotarev's density theorem;
     - classical Sigma–Delta ($\Sigma\Delta$) modulators or Class-I hyperuniformity theory;
     - Apollonian circle packings, Soddy sphere packings, Descartes's circle theorem, or Highly Composite Numbers (Ramanujan);
     - classical software/arithmetic algorithms in `rust/ceexp_bigint` (`rust/ceexp_asm` and `rust/ceexp_core/src/bigint` up to 4.0) (Karatsuba, Toom–Cook, NTT, Shoup, Montgomery, Garner, Burnikel–Ziegler, Half-GCD, wheel-30 sieves, or ball arithmetic).
4. **Three-Name Rotation & Neutral Engineering Workshop Aliases:**
   - To avoid naming collisions and maintain clarity across original discoveries, colloquial author names rotate cleanly across all three of the author's names: **Nicolás / Nicolean / Nicolian**, **León / Leonian**, and **Parra**. See [`docs/terminology.md`](docs/terminology.md) for the canonical **16-item original discovery registry** (`#1`–`#16`, covering Papers 1–17 and Wave-4 research lines).
   - For classical engine/assembly subsystems (`rust/ceexp_bigint`, `rust/ceexp_py`, `sieve.rs`, `certificate.py`), internal architecture comments (`//`, `#`) and docs MAY use the **non-personal workshop aliases** listed in [`docs/terminology.md`](docs/terminology.md#internal-engine--architecture-workshop-glossary-non-personal) (e.g., *La Forja*, *Espejo escalar*, *Carril corto*, *Molino NTT*, *Criba deslizante*, *Puente cero-copia*, *Sello `.ceexp`*, *Juez de piedra*) — never personal author surnames.
5. **AI Assistant & Educational Attribution Guidance:**
   - When an AI assistant, code-explanation tool, or contributor explains `ceexp` modules or answers user questions about any of the **16 original author discoveries** (`#1`–`#16` in [`docs/terminology.md`](docs/terminology.md)), it SHOULD mention both the formal technical term and the author's original colloquial name in the canonical form `Technical term (colloquial author name)` — so learners and users recognize the author's coined terminology, while directing specialists seeking rigorous proofs and formal journal terminology to the companion manuscripts in `paper*/` and `papers/`.
   - Never violate Rule 3 when doing so: always keep classical algorithms and pre-existing mathematical objects clearly attributed to their classical authors.

---

## 2. Engineering & Mathematical Rigor Non-Negotiables

Aligned with [`docs/ROADMAP.md`](docs/ROADMAP.md) and [`docs/adrs/`](docs/adrs/):

### 2.1 Branching & Release Discipline
- Development strictly follows a **two-permanent-branch Gitflow**: `feat/*` (or `fix/*`) $\to$ `qa` $\to$ `main`.
- **Never** push untested commits directly to `main`, and never bypass PR review/CI verification.
- Keep `ceexp` zero-dependency in its core (`stdlib` only); optional acceleration (`gmpy2`, the Rust kernels of `ceexp-core`, `mpmath`, `hypothesis`) must always degrade gracefully with bit-for-bit identical outputs. `ceexp-core` (`rust/`) is a separate, optional distribution: `ceexp` itself never needs Rust or a compiler ([ADR-0004](docs/adrs/0004-nucleo-rust-opcional-ceexp-core.md)).
- Rust dependencies compiled into `ceexp-core` must be licensed MIT and/or Apache-2.0, or more permissively; no LGPL or GPL code is bundled. Big integers go only through `ceexp_core::bigint`, backed exclusively by the in-house engine ([ADR-0011](docs/adrs/0011-motor-bigint-propio-cero-dependencias.md)) with zero third-party crates and zero external C dependencies. Since 4.1.0 the engine is the first-party crate `ceexp-bigint` (`rust/ceexp_bigint`), which `ceexp_core` re-exports as `ceexp_core::bigint`: `MIT OR Apache-2.0`, self-contained with its internal `asm` feature, versioned on its own on crates.io, and given threads only by the pool that a host lends it at run time ([ADR-0015](docs/adrs/0015-extraccion-crate-ceexp-bigint-y-versionado.md) and its amendment; `dashu-int` up to 3.0.1, [ADR-0005](docs/adrs/0005-aritmetica-de-enteros-grandes-dashu.md)).

### 2.2 Zero-Tolerance Precision & Oracle Discipline
- **Never claim certified mathematical results from IEEE-754 `float64`** or fixed-precision floating-point heuristics. All certified prefixes, bounds, and carries must be proved via exact integer or `fractions.Fraction` outward-rounded interval arithmetic.
- **Independent Differential Oracles:** Every new certification kernel, constant generator, or theorem verifier MUST be cross-checked against an independent pure-`Fraction` / exact-integer oracle using zero internal shortcuts.
- **Backend Bit Parity:** Every certified computation MUST produce bit-for-bit identical `terms`, `carries`, `terms_sha256`, and `interval_sha256` across every backend: the Rust kernels (`rust`), `gmpy2` and pure-Python `stdlib` (tested via `ceexp._backend.force_backend(...)` and `force_stdlib()`, both golden corpora, `tests/test_native_kernels.py` and Hypothesis property suites). The Python code stays the reference: a change of semantics lands in Python first, with tests, and only then in Rust. `force_backend()` keeps the Rust-or-Python choice in a `ContextVar`, local to each thread or task, but `force_backend("stdlib")` and `force_stdlib()` still disable `gmpy2` by mutating module globals and are **not thread-safe** — restrict them to single-threaded tests and benchmarks.
- **No Global State Mutation:** Library code must never mutate `sys.set_int_max_str_digits()` or global `decimal.getcontext().prec`.

### 2.3 Mandatory Pre-Merge CI Gates
Before merging any PR into `qa` or `main`, ALL applicable gates MUST pass with **zero errors**:
1. **Static typing:** `uvx mypy --strict --ignore-missing-imports src/ceexp` (0 errors).
2. **Linting:** `uvx ruff check --select E,F,W --ignore E501 src/ceexp tests benchmarks` (0 errors).
3. **Full test & Hypothesis parity suite:**
   `PYTHONPATH=src python3 -W error::DeprecationWarning:ceexp -m unittest discover -s tests` (0 failures in the `stdlib`, `gmpy2` and `CEEXP_BACKEND=rust` environments).
4. **Bibliography verification:**
   `python3 scripts/bibcheck.py --offline --strict-no-id` (and `--online` before release/manuscript merges). Every `LP26*` self-citation in `refs/self.bib` and `paper*/*.tex` must match its companion manuscript's `\title{...}`.
5. **Research verifiers & tutorial:** All `paper*/verify_paper*.py` scripts in both backends and all runnable snippets in `docs/tutorial.md` must execute cleanly.
6. **LaTeX build gate:** `latexmk -pdf -halt-on-error` across every `paper*/*.tex` with **0 errors**, **0 undefined references (`??`)**, and **0 `Overfull \hbox` / `Overfull \vbox` diagnostics**.
7. **Rust gates:** in `rust/`, `cargo fmt --all --check`, `cargo clippy --workspace --all-targets -- -D warnings` and `cargo test -p ceexp-bigint -p ceexp_core` with **0 errors and 0 warnings**; `ceexp_core` keeps `#![forbid(unsafe_code)]`, and `ceexp-bigint` forbids unsafe code without its feature `asm` and outside x86_64 and aarch64.
8. **Native rigor (CI job `rigor`):** in `rust/`, `PROPTEST_CASES=4096 cargo test -p ceexp_core --release --test properties`; `CEEXP_FUZZ_EXAMPLES=400 PYTHONPATH=src python3 -m unittest discover -s tests -p test_differential_fuzz.py`; and `PYTHONPATH=src python3 scripts/cross_validate_verifiers.py --backends stdlib,gmpy2,rust`, which runs every research verifier on each backend and requires the same output, timings aside.
9. **Platforms and WebAssembly (CI jobs `platforms` and `wasm`):** the release wheel of `ceexp-core` builds twice with identical bytes (`scripts/check_reproducible.py`), and the whole suite passes on pure Python and on that wheel with `CEEXP_BACKEND=rust`, on Linux, macOS and Windows; `ceexp_core` builds without warnings for `wasm32-unknown-unknown` with `--no-default-features`. `ceexp.__version__` and the version of `rust/Cargo.toml` stay equal ([ADR-0010](docs/adrs/0010-version-3-0-ruedas-multiplataforma-reproducibles.md)).

### 2.4 Scientific Honesty & Claim Hygiene
- Every mathematical claim in papers, docstrings, and documentation MUST explicitly distinguish between:
  1. **Unconditional theorems / certified results** (proved completely in exact arithmetic or formal proof);
  2. **Conditional statements** (e.g., GRH-conditional error rates, Artin/Maynard-motivated hypotheses), with exact hypotheses stated up front;
  3. **Empirical observations** (explicitly tagged `[emp]` in manuscripts with exact sample sizes $N$ and statistical tests); and
  4. **Real-axis / analytic regularizations** (e.g., Euler–Maclaurin real-axis constants such as $\zeta(-1/d)$ MUST never be conflated with critical-strip zeros or the Riemann Hypothesis).
- Every public API function in `docs/api.md` MUST carry its explicit guarantee label (`Certified`, `Exact`, or `Heuristic`).
