# ADR-0001: Gitflow (`feat/* -> qa -> main`), Discovery-Driven PRs, and Research-to-Code Traceability

- **Status:** Accepted
- **Date:** 2026-12-03

## Context

`ceexp` is both a published Python library (PyPI, Zenodo) and the executable companion of peer-reviewed mathematical manuscripts. Unlike conventional product development driven by static sprint backlogs or issue trackers, mathematical software evolves from newly proved theorems, independent audits, and algorithmic discoveries.

As the repository scales toward `v2.0` (parallel research tracks for Paper 3A, Paper 3B, and a JOSS software paper), integrating experimental branches directly into `main` risks destabilizing production releases and breaking the 1-to-1 correspondence between published code and proved results.

## Decision

1. **Two permanent branches (`main` and `qa`):**
   - `main` is the protected production branch. Every commit promoted to `main` for release corresponds to a tagged GitHub Release, PyPI wheel/sdist with digital attestations, and Zenodo archive.
   - `qa` is the permanent integration, cross-discovery testing, and pre-release verification branch. Feature, fix, research, and documentation branches (`feat/*`, `fix/*`, `chore/*`) merge first via Pull Request into `qa`.
   - Promotion to production occurs exclusively via a dedicated PR from `qa` to `main` after full CI, cross-discovery verification, and audit sign-off.
2. **Discovery-Driven PRs & Comparative Selection Gate before `qa`:**
   - Every parallel research track develops in its own isolated branch (`feat/<track>`) with 1 discovery or audit round = 1 atomic, cleanly revertible PR.
   - When parallel tracks complete, their outputs are **comparatively evaluated before merging into `qa`**: only discoveries and library additions that demonstrate genuine mathematical value, API coherence, and maturity are selected for promotion into `qa`.
3. **Cross-Discovery & Library Integration Testing on `qa`:**
   - `qa` does not exist solely to verify that branches merge cleanly without breaking CI.
   - On `qa`, new library functions must also undergo **cross-discovery integration tests** — exercising theorems and objects from one research branch against algorithms and invariants introduced by other branches (e.g., symmetry/duality operators acting on new concatenation/residue families) to expose synergies, edge cases, or inconsistencies prior to release.
4. **Mandatory Research-to-Code Traceability Rule:**
   - Every new algorithm, mathematical function, or structural improvement added to `src/ceexp/` **must** cite its corresponding theorem, proposition, or corollary in the companion manuscripts (in docstrings, `docs/api.md`, and `CHANGELOG.md`), include exact regression tests, and preserve clean PyPI packaging (`python -m build` + `twine check`).
   - Exploratory prototypes remain isolated outside tracked source paths until mathematically proved.

## Consequences

- `main` stays permanently release-ready and synchronized with published papers.
- Multiple parallel research tracks can be integrated, tested together, and audited on `qa` before cutting a release.
- Every public Python API in `ceexp` maintains verifiable mathematical provenance and documentation.
