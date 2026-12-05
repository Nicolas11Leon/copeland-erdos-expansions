# ADR-0003: Three-Level Quality Gates, Exact Mathematical Oracles, and Trusted CD

- **Status:** Accepted
- **Date:** 2026-12-03

## Context

Silent precision bugs (e.g., decimal-boundary truncation in Horner reconstruction, pseudoprimes bypassing 12-base Miller–Rabin, or malformed CLI digit files) are rarely caught by simple unit tests alone.

## Decision

Enforce three complementary quality gates across both `qa` and `main`:

1. **Level 1 — Static & Packaging Gate (CI):**
   - `ruff check` on `src/ceexp` and `tests`.
   - `mypy --disallow-untyped-defs` on `src/ceexp`.
   - `python -m build` and `twine check dist/*` validating wheel and sdist metadata.
   - `pdflatex` compilation of companion papers with zero undefined references and zero Overfull `\hbox` warnings.
2. **Level 2 — Differential, Cross-Engine, and Cross-Discovery Test Gate (CI & `qa`):**
   - Full `unittest` suite across Python 3.11, 3.12, and 3.13 (stdlib, coverage $\ge 88\%$, strict `DeprecationWarning` errors) and Python 3.12 with `gmpy2` + `mpmath`.
   - Differential testing against exact `Fraction` oracles, single-pass reference interval certifiers, OEIS reference sequences, and subprocess tests under `-X int_max_str_digits=640`.
   - Cross-discovery integration suites on `qa` validating interactions between newly promoted mathematical theorems and new `ceexp` public functions across branches (not merely merge conflict safety).
3. **Level 3 — Adversarial Audit & Trusted Publishing CD:**
   - Independent fuzzing, boundary-case audits, and SHA-256 verification prior to promotion from `qa` to `main`.
   - Automated PyPI Trusted Publishing with digital attestations (`.github/workflows/publish.yml`) triggered strictly by tagged GitHub Releases on `main`.

## Consequences

- Regressions in types, packaging, stdlib/GMP parity, or mathematical exactness are blocked before merging into `qa` or `main`.
- Published artifacts on GitHub, PyPI, and Zenodo maintain verifiable byte-for-byte reproducibility.
