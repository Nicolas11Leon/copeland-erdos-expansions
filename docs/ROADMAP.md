# Master Roadmap & Phase-Gate Architecture (`ceexp`)

This roadmap defines the sequential engineering and research phases governing the evolution of `ceexp`, from the `v1.6.0` certified baseline through $10^8+$-digit Python algorithmic scaling, Rust multi-core kernels, and architecture-specific SIMD/assembly hot paths. No phase may advance until every mandatory Phase-Gate criterion is verified and passed.

---

## Mandatory Phase-Gate Protocol

Every release phase (`Phase 0` through `Phase 5`) is gated on five non-negotiable verification invariants:

1. **Audit Quality Gate ($\ge 9.5$):** Independent code, mathematical proof, and documentation audit score $\ge 9.5/10$ with zero open soundness, reproducibility, or typesetting defects.
2. **Bit-for-Bit Differential Oracle:** Every optimization or native backend (`stdlib`, `gmpy2`, Rust/`rayon`, SIMD/asm) must emit bit-identical certified term prefixes, `terms_sha256`, and `interval_sha256` digests against the single-pass exact rational reference oracle (`with ceexp._backend.force_stdlib():` and Hypothesis property suites).
3. **Static Type & Lint Integrity:** Zero errors under `uvx mypy --strict --ignore-missing-imports src/ceexp` and `uvx ruff check --select E,F,W --ignore E501 src/ceexp tests benchmarks`.
4. **Dual-Backend Test Parity:** 100% passing test suite under both pure-Python `stdlib` and `gmpy2` environments (`PYTHONPATH=src uvx --with gmpy2 --with hypothesis pytest -q` and `PYTHONPATH=src uvx --with hypothesis pytest -q`).
5. **Manuscript & Citation Integrity:** Zero errors under `python3 scripts/bibcheck.py --offline --strict-no-id`, and zero warnings, undefined references (`??`), `Overfull \hbox`, or `Overfull \vbox` diagnostics across all LaTeX builds.

---

## Phase Overview

### Phase 0: `v1.6.0` — Hardened Certified Baseline & Papers 1–6
- **Scope:** Dual `stdlib` / optional `gmpy2` exact integer-interval architecture across the five built-in expansion maps (`continued_fraction`, `engel`, `pierce`, `luroth`, `greedy_egyptian`), `schema_version = 2` self-interpretable portable JSON certificates, `certify_batch` multiprocessing, `force_stdlib()` differential-testing harness, Hypothesis backend-invariance property tests, JOSS manuscript (`paper/paper.md`), and Papers 1–6 (plus companion `paper2` and Paper 7 line).
- **Exit Gate:** All theorem regression tests, dual-backend CI checks, `bibcheck`, `mypy --strict`, `ruff`, and zero-overfull LaTeX builds passing cleanly on `qa` / `main`.

### Phase 1: `v2.0.0` — Certified Computation Engine & Papers 8–10
- **Core Primitives:** Introduce composable `ExactInterval` / `CertifiedBall` exact enclosure types with outward-rounded arithmetic, eliminating ad-hoc enclosure plumbing across map implementations.
- **High-Precision Constant Synthesis:** Implement binary-splitting series evaluation and `certify_constant()` for algebraic, logarithmic, exponential, and classical transcendental constants without floating-point intermediaries.
- **Adversarial & Diophantine Gates:** Add a permanent **Liouville regression gate** (testing nearly-rational / ultra-rapidly converging Diophantine inputs where naive heuristics mis-certify cylinder boundaries).
- **Research Deliverables:** Papers 8–10 extending interval-certified Diophantine and recurrence theorems.
- **Exit Gate:** Bit-for-bit oracle parity between `ExactInterval`/`CertifiedBall` and legacy interval paths; Liouville regression suite passing under both `stdlib` and `gmpy2`; $\ge 9.5$ audit gate.

### Phase 2: `v2.1.0` — Algorithmic Optimization in Python
- **Subquadratic Continued Fractions:** Upgrade block certification to a full Lehmer / Half-GCD pipeline achieving $O(M(N)\log N)$ bit complexity for large-integer continued-fraction and matrix unimodular steps.
- **Memory & Precision Scaling:** Add lazy digit streaming (avoiding full-string materialization for multi-million-digit inputs) and adaptive **precision lifting** (incremental refinement of enclosures without restarting completed prefixes).
- **Exit Gate:** Verified asymptotic speedup on $\ge 10^6$-digit benchmarks (`benchmarks/`), zero regression in RSS memory bounds, bit-identical SHA-256 parity against Phase 1 oracles, and `mypy --strict` + $\ge 9.5$ audit gate.

### Phase 3: `v3.0.0` — Second Research Wave (Papers 11–20, $10^8+$ Digits)
- **Large-Scale Computation:** Scale certified expansion pipelines and OEIS/archival certificate verification to **$10^8+$ digits** using Phase 2 streaming, precision lifting, and Half-GCD engines.
- **Research Deliverables:** Papers 11–20 establishing long-range asymptotic, carry-chain, and multi-map structural laws backed by archived SHA-256 `ceexp` certificates.
- **Exit Gate:** Reproducible $10^8+$-digit verification scripts, `bibcheck --offline --strict-no-id` clean across all 20 manuscripts, and $\ge 9.5$ audit gate.

### Phase 4: `v3.5.0` — Rust Core via `PyO3` / `maturin` + `rayon`
- **Native In-Process Acceleration:** Implement an optional Rust extension module (`PyO3` / `maturin`) mirroring the pure-Python domain semantics with multi-core work-stealing parallelism via `rayon` (eliminating Python `ProcessPoolExecutor` IPC/pickle overhead for large batches and sub-interval splits).
- **Zero-Lock Fallback:** Preserve pure-Python `stdlib` as the zero-dependency reference baseline and `gmpy2` as an optional intermediate backend; maintain unified `schema_version = 2` certificate serialization.
- **Exit Gate:** Cross-backend differential fuzzing (`stdlib` == `gmpy2` == Rust/`rayon` bit-for-bit on all `terms_sha256` and `interval_sha256` digests), CI wheel/sdist build validation, and $\ge 9.5$ audit gate.

### Phase 5: `v4.0.0` — Surgical SIMD & Inline Assembly Hot Kernels (`x86_64` / `aarch64`)
- **Hot-Kernel Optimization:** Target profiled inner loops (multi-limb carry propagation, Half-GCD $2 \times 2$ unimodular matrix-vector products, and base-$b$ radix conversions) with surgical SIMD intrinsics and inline assembly on `x86_64` (AVX2/AVX-512) and `aarch64` (NEON), guarded by runtime CPU feature detection.
- **Safety & Determinism:** Every assembly/SIMD kernel remains strictly encapsulated behind safe Rust wrappers and continuously cross-checked against the scalar Rust and pure-Python `stdlib` differential oracles.
- **Exit Gate:** Deterministic differential verification across scalar, SIMD, `gmpy2`, and `stdlib` on both `x86_64` and `aarch64` targets, reproducible benchmark gains, and $\ge 9.5$ final audit gate.
