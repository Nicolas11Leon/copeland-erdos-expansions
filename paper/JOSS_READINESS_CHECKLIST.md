# JOSS Submission Readiness Checklist for `ceexp` (`v1.8.0`)

**Status (2026-12-10):** in preparation, not yet submitted. `papers/INDEX.yaml` records P5 as `in-preparation-joss`; switch it to `submitted-joss` together with a link to the JOSS pre-review issue once the paper is submitted.

## 1. Eligibility Timeline (6-Month Public History Requirement)

JOSS requires submitted software to be mature, openly developed, and have at least **6 months of public development history** (or equivalent documented history) prior to review.

- **Public repository creation date:** `2026-11-30` (`https://github.com/Nicolas11Leon/copeland-erdos-expansions`)
- **Earliest eligible JOSS submission date:** **June 2027** (6+ months of public commit history, releases, and issue tracking).
- **Recommended action during Dec 2026 – May 2027:** Maintain active public releases, respond to external issues/PRs, keep CI green across Python 3.11–3.14, and accumulate independent adoption evidence (Section 3).

## 2. Already Satisfied in Repository

- **OSI-approved license:** MIT (`LICENSE`) for code; CC BY 4.0 (`LICENSE-docs.md`) for text and certified datasets.
- **JOSS manuscript & reproducibility artifacts:**
  - `paper/paper.md` (official JOSS markdown format, ~1,350 prose words, including mandatory AI Usage Disclosure).
  - `paper/paper.bib` (13 verified references with DOIs).
  - `paper/reproduce_joss_table.py` and `paper/expected_joss_results.json` (deterministic SHA-256 verification via `PYTHONPATH=src python3 paper/reproduce_joss_table.py --verify`), plus `benchmarks/stress_10m_and_wheel.py --full-all` for all four 10M-digit full-prefix stress columns.
- **Certificates (`v1.8.0`):** `ExpansionCertificate` uses a versioned JSON schema (`schema_version=2`) preserving effective `max_terms`, `guard`, and `guarantee_level` alongside exact rational interval bounds and SHA-256 digests.
- **Documentation & API reference:** `README.md` (installation, quickstart CLI and Python examples) and `docs/api.md` (complete public API).
- **Automated tests & CI:** `320+` standard-library `unittest` tests (unit, property, differential, and cross-discovery tests, including 8 OEIS reference checks: 6 expansion-term validations + 2 digit/count validations), `ruff`, and strict `mypy` in `.github/workflows/ci.yml`, plus extracted-`sdist` verification on PyPI release.
- **Community & governance files:** `CONTRIBUTING.md` and `CODE_OF_CONDUCT.md` are present in the repository root.
- **Citation & archival metadata:** `CITATION.cff` (set its `version` and `date-released` to the submitted release), `.zenodo.json`, and Zenodo Concept DOI `10.5281/zenodo.24693622`.

## 3. Concrete Checklist for Independent Adoption Evidence (Pre-June 2027)

Before submitting to JOSS, collect and document concrete, verifiable evidence of use beyond the author's own manuscripts:

1. **OEIS sequence submissions citing `ceexp`:** Submit certified datasets (e.g., Engel, Pierce, and greedy Egyptian expansions of the Copeland–Erdős constant $\mathcal{C}$, or certified base-$b$ Champernowne anomaly tables) to the OEIS with explicit attribution to `ceexp` and its Zenodo DOI.
2. **External user engagement:** Document external GitHub issues, pull requests, discussions, or downstream citations/imports (e.g., from experimental number theory or Python scientific computing communities).
3. **PyPI adoption metrics:** Record non-CI download statistics (e.g., via pypistats / BigQuery public PyPI dataset) across multiple minor releases.
4. **Companion research citations:** Link arXiv preprints / published papers that cite `ceexp` (`10.5281/zenodo.24693622`) and reproduce certified tables via `paper/reproduce_joss_table.py`.

## 4. Final Pre-Submission Technical Checks (June 2027)

1. **Add verified corresponding author ORCID:** Insert `orcid: 0000-000X-XXXX-XXXX` under `authors:` in `paper/paper.md` (and sync with `CITATION.cff` and `.zenodo.json`).
2. **Review AI Usage Disclosure wording:** Confirm the `AI usage disclosure` section in `paper/paper.md` accurately reflects the final repository state at submission time.
3. **Re-run deterministic reproduction script:** Execute `PYTHONPATH=src python3 paper/reproduce_joss_table.py --verify` (both with `stdlib` and with `ceexp[fast]`/`gmpy2` if installed) and confirm 100% SHA-256 hash match.
4. **Compile PDF with `openjournals/inara`:** Run the official JOSS `inara` container (or JOSS preview GitHub Action) on `paper/paper.md` to verify clean 2–4 page PDF rendering, KaTeX/LaTeX math formatting, table widths, and clickable BibTeX DOI links before submitting at `https://joss.theoj.org/papers/new`.
