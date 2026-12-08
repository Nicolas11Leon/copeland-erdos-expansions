# Release Gate `v1.6.0`, `qa -> main` Promotion Checklist & Group B Disposition

This document defines the formal release gate for consolidating `US-01` through `US-12` onto `qa`, executing post-merge integration updates, verifying all mandatory CI and mathematical-rigor gates, promoting `qa -> main` for `v1.6.0`, and recording the formal disposition of the four Group B draft branches.

Master story-to-issue-to-PR tracking lives in [`docs/BACKLOG.md`](BACKLOG.md).

---

## 1. Conflict-Free Merge Sequence into `qa`

All 12 open Pull Requests (`US-01` through `US-12`) modify **strictly disjoint file paths** relative to `origin/qa` and report `MERGEABLE` with `10/10` passing CI checks (`test-stdlib (3.11)`, `test-stdlib (3.12)`, `test-stdlib (3.13)`, `test-optional-backends`, `typecheck`, `verify-research (stdlib)`, `verify-research (gmpy2)`, `bibcheck`, `build-package`, `compile-papers`).

### Recommended Merge Order

1. **Step 1 — Merge PR `#168` (`US-01`, `feat/ceexp-terminology-and-phase1-core`) FIRST:**
   - **Why first:** PR `#168` establishes the repository-wide governance constitution ([`AGENTS.md`](../AGENTS.md)), the canonical author nomenclature registry (`docs/terminology.md`), the updated self-citation registry (`refs/self.bib` adding `LP26h` for Paper 8 and `LP26i` for Paper 9), the Phase 1 interval/constant core (`src/ceexp/intervals.py`), and the baseline exports in `src/ceexp/__init__.py` (`ExactInterval`, `certify_constant`).
   - Merging `#168` first ensures that `scripts/bibcheck.py` has `LP26h` and `LP26i` registered before Paper 8 (`#169`) and Paper 9 (`#170`) land on `qa`, and places `AGENTS.md` and `docs/terminology.md` in `qa` before the paper audit script (`#189`) and Papers 8–14 (`#169`, `#170`, `#182`–`#186`) are integrated.
2. **Step 2 — Merge Core Modules & Tooling (`#188`, `#187`, `#189`) in any order:**
   - **PR `#188` (`US-02`, `feat/us02-algebraic-certifier`):** Adds `src/ceexp/algebraic.py` and `tests/test_algebraic.py` (imports only `_backend`, `certificate`, `expansions` already on `qa`).
   - **PR `#187` (`US-03`, `feat/us03-oppenheim-engine`):** Adds `src/ceexp/oppenheim.py` and `tests/test_oppenheim.py` (imports only `_backend`, `certificate`, `expansions` already on `qa`).
   - **PR `#189` (`US-04`, `feat/us04-audit-script`):** Adds `scripts/audit_all_papers.py` and `tests/test_audit_all_papers.py`.
3. **Step 3 — Merge Companion Manuscripts (`#169`, `#170`, `#186`, `#185`, `#184`, `#183`, `#182`) in any order:**
   - **PR `#169` (`US-05`, Paper 8):** Adds `paper8/README.md`, `paper8/mobius-teichmuller-anti-sequences.tex`, `paper8/verify_paper8.py`.
   - **PR `#170` (`US-06`, Paper 9):** Adds `paper9/README.md`, `paper9/sigmadelta-hyperuniformity-droot-stars.tex`, `paper9/verify_paper9.py`.
   - **PR `#186` (`US-07`, P10):** Adds `papers/almost-prime-expansions-and-lcm-extinction/`.
   - **PR `#185` (`US-08`, P11):** Adds `papers/multiplicative-fibonacci-concatenations/`.
   - **PR `#184` (`US-09`, P12):** Adds `papers/prime-power-residue-conservation/`.
   - **PR `#183` (`US-10`, P13):** Adds `papers/prime-gap-root-carry-locking/`.
   - **PR `#182` (`US-11`, P14):** Adds `papers/polytope-volumes-borwein-integrals-and-polygon-locking/`.
4. **Step 4 — Merge US-12 PR ([#191](https://github.com/Nicolas11Leon/copeland-erdos-expansions/pull/191), `feat/us12-release-checklist-and-backlog`):**
   - Adds `docs/BACKLOG.md` and `docs/release_v160_checklist.md`.

**Conflict-Free Rationale:** Across all 12 PRs (`#168`, `#169`, `#170`, `#182`–`#189`, and `#191`), no two PRs modify the same file path relative to `origin/qa`. Every PR only creates new files or (solely in `#168`) edits the top-level package/documentation registry files.

---

## 2. Mandatory Post-Merge Integration Tasks (On `qa` via Dedicated Integration PR)

Because `US-01`–`US-12` were isolated to avoid merge conflicts, a dedicated follow-up integration PR against `qa` MUST complete the following wiring before promoting `qa -> main`:

- [ ] **2.1 Re-export `ceexp.algebraic` and `ceexp.oppenheim` in `src/ceexp/__init__.py` (after `#168`, `#187`, `#188` merge):**
  - Expose `ceexp.algebraic.__all__`: `AlgebraicCertification`, `IntPolynomial`, `certify_algebraic`, `count_real_roots`, `isolate_roots`, `poly_content`, `poly_derivative`, `poly_eval`, `poly_gcd`, `poly_primitive_part`, `poly_pseudo_rem`, `poly_sign`, `poly_square_free_part`, `refine_root`, `sturm_sequence`, `sturm_variations_at`, `sturm_variations_at_inf`.
  - Expose `ceexp.oppenheim.__all__`: `CANTOR_PRODUCT`, `ENGEL`, `LUROTH`, `OppenheimScheme`, `SYLVESTER`, `certify_oppenheim`, `make_oppenheim_certifier`, `oppenheim_expansion`, `oppenheim_interval_certifier`, `reconstruct_oppenheim`.
  - Document their public signatures and explicit guarantee levels (`Certified` / `Exact`) in `docs/api.md` and `README.md`.
- [ ] **2.2 Assign Citation Keys & Update `refs/self.bib` / `scripts/bibcheck.py` for P10–P14 (after `#182`–`#186` merge):**
  - If Papers P10–P14 (`papers/almost-prime-expansions-and-lcm-extinction/`, `papers/multiplicative-fibonacci-concatenations/`, `papers/prime-power-residue-conservation/`, `papers/prime-gap-root-carry-locking/`, `papers/polytope-volumes-borwein-integrals-and-polygon-locking/`) are assigned formal self-citation keys (e.g., `LP26j`–`LP26n`), add matching `@unpublished` entries in `refs/self.bib` whose `title` fields match each manuscript's `\title{...}` verbatim.
  - Cross-reference Papers 8–14 in `README.md` (and `docs/api.md` / `docs/terminology.md` where applicable).
  - Note: `scripts/bibcheck.py` (`discover_files` and `discover_manuscript_titles`) currently defaults to `paper*/` only; update `scripts/bibcheck.py` (or pass `papers/` explicitly in CI) so P10–P14 `.tex` files are checked by `bibcheck` alongside `paper*/`.
- [ ] **2.3 Update `.github/workflows/ci.yml` Matrices & Audit Invocation (after `#169`, `#170`, `#182`–`#186`, `#189` merge):**
  - **`typecheck` job:** Extend the `ruff check --select E,F,W --ignore E501 ...` target list to include `src/ceexp/intervals.py`, `src/ceexp/algebraic.py`, `src/ceexp/oppenheim.py`, `scripts/audit_all_papers.py`, `paper8/verify_paper8.py`, `paper9/verify_paper9.py`, and all `papers/*/verify_*.py` scripts.
  - **`verify-research` job (`stdlib` & `gmpy2`):** Add `paper8/verify_paper8.py`, `paper9/verify_paper9.py`, and all five `papers/*/verify_*.py` verifiers (or run `PYTHONPATH=src python3 scripts/audit_all_papers.py --skip-latex`).
  - **`compile-papers` job:** Add `paper8/mobius-teichmuller-anti-sequences.tex`, `paper9/sigmadelta-hyperuniformity-droot-stars.tex`, and the five `papers/*/*.tex` manuscripts to `PAPERS=(...)`, or invoke `PYTHONPATH=src python3 scripts/audit_all_papers.py` directly so every `paper*/` and `papers/*/` manuscript is compiled, checked for zero `Overfull \hbox`/`\vbox`, checked for zero undefined references/citations (`??`), scanned for colloquial nickname leakage, and verified in one reproducible pass.
  - **`bibcheck` job:** Pass `paper* papers` (or update `discover_files` in `scripts/bibcheck.py`) so `bibcheck --offline` and `bibcheck --online --verbose` cover Papers 1–14.

---

## 3. Mandatory `v1.6.0` Verification & `qa -> main` Promotion Gates

Aligned with [`.github/workflows/ci.yml`](../.github/workflows/ci.yml), [`docs/ROADMAP.md`](ROADMAP.md), and `AGENTS.md` (introduced in `#168`), **every gate below MUST pass with zero errors on `qa` before opening and merging the `qa -> main` promotion PR**:

- [ ] **3.1 Python Unit, Property & Coverage Suites (`stdlib`, Python `3.11`, `3.12`, `3.13`):**
  ```bash
  PYTHONPATH=src python3 -W error::DeprecationWarning:ceexp -m coverage run --source=ceexp -m unittest discover -s tests -v
  python3 -m coverage report -m --fail-under=88
  ```
  Plus runnable tutorial verification for `docs/tutorial.md` Python code blocks.
- [ ] **3.2 Optional High-Precision & Property Backends (`gmpy2` + `mpmath` + `hypothesis`):**
  ```bash
  PYTHONPATH=src python3 -W error::DeprecationWarning:ceexp -m unittest discover -s tests -v
  ```
  Must demonstrate bit-for-bit parity (`terms`, `carries`, `terms_sha256`, `interval_sha256`) between `gmpy2` and pure-Python `stdlib` (`force_stdlib()`).
- [ ] **3.3 Strict Static Type Checking & Linting (`typecheck`):**
  ```bash
  uvx ruff check --select E,F,W --ignore E501 src/ceexp tests scripts benchmarks paper/ paper2/ paper3/verify_paper3.py paper4/verify_paper4.py paper6/verify_paper6.py paper7/verify_paper7.py paper8/verify_paper8.py paper9/verify_paper9.py papers/
  uvx mypy --strict --ignore-missing-imports src/ceexp
  ```
  Zero errors across all targets.
- [ ] **3.4 Bibliography Integrity (`bibcheck`):**
  ```bash
  python3 scripts/bibcheck.py --offline --strict-no-id
  python3 scripts/bibcheck.py --online --verbose
  ```
  Verify all `LP26*` self-citation titles in `refs/self.bib` match their manuscript `\title{...}` strings and all DOIs/arXiv IDs resolve cleanly.
- [ ] **3.5 Reproducible Repository Paper Audit & LaTeX Gate (`scripts/audit_all_papers.py` + `compile-papers`):**
  ```bash
  PYTHONPATH=src python3 scripts/audit_all_papers.py
  ```
  Verify across **all** `paper*/` and `papers/*/` manuscripts:
  - `latexmk -pdf -halt-on-error -interaction=nonstopmode` succeeds with exit code `0`;
  - `0` `Overfull \hbox` / `Overfull \vbox` diagnostics in `.log`;
  - `0` undefined or multiply-defined references/citations (`??`);
  - `0` colloquial author nickname leaks in manuscript prose, titles, or headings;
  - All `verify_*.py` and `reproduce_*.py` scripts pass under both `stdlib` and `gmpy2` backends.
- [ ] **3.6 Packaging & Distribution Metadata (`build-package`):**
  ```bash
  python -m build
  twine check dist/*
  ```
- [ ] **3.7 `qa -> main` Promotion & Release Tagging (`v1.6.0`):**
  - Confirm `src/ceexp/__init__.py` (`__version__`) and `CITATION.cff` / `refs/self.bib` (`LP26e`) align on `1.6.0`.
  - Open a clean PR `qa -> main`, confirm all CI jobs pass on the PR head, merge to `main`, confirm all CI jobs pass on `main`, and create annotated release tag `v1.6.0` on `main`.

---

## 4. Group B Draft Branch Disposition

Four Group B exploratory manuscript branches remain on `origin`. **Per repository policy, NO branches are deleted**; all four branches are preserved intact on `origin` for provenance while formally dispositioned below under `AGENTS.md` §1 (*Strict Nomenclature & Originality Policy*) and `docs/ROADMAP.md` (*Phase-Gate Protocol*).

| Branch | Verified Head Commit SHA | Changed Files on Branch | Disposition | Formal Rationale (`AGENTS.md` & `docs/ROADMAP.md`) |
| :--- | :--- | :--- | :--- | :--- |
| `origin/feat/paper8-fractional-matrix-nicolian` | `69cd68358a85582fd40b19ce6ab17f4811c3ee86` (`69cd683`) | `paper8/fractional-matrix-nicolian.tex` (675 lines), `paper8/verify_paper8.py` (790 lines) | **Superseded / Archived** *(branch preserved, not deleted)* | **1. Slot collision:** The `paper8/` slot on `qa` is assigned to **US-05** (PR `#169`, *Möbius–Teichmüller Anti-Sequences of Modular Residue Operators*, `LP26h`). **2. Nomenclature violation (`AGENTS.md` §1):** Title (*"Fractional, Bivariate, and Matrix Nicolian Operators..."*) and section headers embed `"Nicolian"` directly in manuscript titles/prose instead of reserving colloquial author terms exclusively for `docs/terminology.md`. **3. Functional replacement:** The $\mathrm{GL}_2(\mathbb{F}_p)$ matrix Fermat quotient line is refactored in standard mathematical terminology in **US-09 / P12** (PR `#184`, `papers/prime-power-residue-conservation/`). |
| `origin/feat/paper9-leonian-hierarchy` | `5a4f2ff026a89714c61cc69c4bfe8180f899cb15` (`5a4f2ff`) | `paper9/leonian-hierarchy-multimap.tex` (684 lines), `paper9/verify_paper9.py` (1242 lines) | **Superseded / Archived** *(branch preserved, not deleted)* | **1. Slot collision:** The `paper9/` slot on `qa` is assigned to **US-06** (PR `#170`, *Retrospective Sigma–Delta Duality, Class-I Hyperuniformity, and $d$-th Root Stars*, `LP26i`). **2. Nomenclature violation (`AGENTS.md` §1):** Filename, title (*"The Leonian Hierarchy: Multi-Map Number-Theoretic Diagnostics vs. NIST SP 800-22"*), and section heading (`"Leonian Complexity Hierarchy"`) embed `"Leonian"` directly in manuscript identifiers/headings. **3. Overlap:** Multi-map randomness/anti-randomness diagnostics overlap conceptually with the geometric anti-randomness invariants formalized in **US-11 / P14** (PR `#182`). |
| `origin/feat/paper10-order-space-geometry` | `5cb810188045044093b9e513e7729ee4cb10bd60` (`5cb8101`) | `paper10/order-space-geometry-fractional.tex` (655 lines), `paper10/verify_paper10.py` (898 lines) | **Archived / Deferred** *(branch preserved, not deleted)* | **1. Slot reassignment:** The Paper 10 slot on `qa` is assigned to **US-07 / P10** (PR `#186`, `papers/almost-prime-expansions-and-lcm-extinction/`). **2. Nomenclature violation (`AGENTS.md` §1):** Title (*"...Lagarias–Nicolian Bridges"*) and section 5 (`"...Nicolian Operators"`) embed `"Nicolian"` directly in manuscript headings. **3. Phase-Gate deferral:** Deferred past `v1.6.0`; any future promotion requires relocation under `papers/` and full nomenclature refactoring into standard journal terminology. |
| `origin/feat/physics-paper1-nicolian-physics` | `35c9aa8d8efda0acce96c66752d1039ffc82d6b9` (`35c9aa8`) | `physics_paper1/nicolian-mathematical-physics-1.tex` (368 lines), `physics_paper1/verify_physics_paper1.py` (465 lines) | **Deferred / Archived** *(branch preserved, not deleted)* | **1. Scope boundary (`docs/ROADMAP.md` Phase 0–1):** Interdisciplinary mathematical-physics framing (relativistic Källén kinematics, MASH-$m$ $\Sigma\Delta$, prime Ising models) lies outside the core number-theory & `ceexp` `v1.6.0` release gate. **2. Nomenclature violation (`AGENTS.md` §1):** Directory/file naming (`nicolian-mathematical-physics-1.tex`), running short title (*"Nicolian Mathematical Physics I..."*), and section heading (`"Vectorial Half-Nicolian Operators"`) embed colloquial author names in manuscript headers. **3. Partial refactoring:** Core MASH-1 $\Sigma\Delta$ carry-chain duality and Ising/polytope spin-corner results are already captured in standard terminology in **US-06** (PR `#170`) and **US-11** (PR `#182`). |
