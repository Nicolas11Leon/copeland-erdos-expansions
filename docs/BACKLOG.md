# Master Engineering & Research Backlog (`copeland-erdos-expansions`)

**Target Release:** `v1.6.0` (Integration Baseline on `qa` $\to$ `main`)
**Governance Model:** Strict `1 User Story = 1 GitHub Issue = 1 Pull Request` targeting `qa`
**Release Gate & Disposition Reference:** [`docs/release_v160_checklist.md`](release_v160_checklist.md)

---

## 1. Governance Policy (`1 US = 1 Issue = 1 PR`)

All engineering features, infrastructure scripts, and companion manuscripts progressing toward `v1.6.0` follow a strict, auditable traceability rule:

1. **One User Story per Issue:** Every discrete deliverable (`US-01` through `US-12`) is tracked by a single dedicated GitHub Issue defining its scope and acceptance criteria.
2. **One Pull Request per Issue:** Every User Story is implemented on an isolated `feat/*` branch off `qa` and delivered via a single dedicated Pull Request targeting `qa` with `Closes #<issue>` in the PR body.
3. **Two-Permanent-Branch Gitflow (`feat/*` $\to$ `qa` $\to$ `main`):** No feature branch targets `main` directly, and no PR is merged into `qa` until all CI gates (`test-stdlib`, `test-optional-backends`, `typecheck`, `verify-research`, `bibcheck`, `build-package`, `compile-papers`) pass with zero errors.
4. **No Out-of-Scope Cross-Edits:** Each PR modifies only the files belonging to its User Story; cross-cutting integration updates (`src/ceexp/__init__.py` re-exports, `refs/self.bib` extensions, `.github/workflows/ci.yml` matrix updates) are sequenced cleanly post-merge as documented in [`docs/release_v160_checklist.md`](release_v160_checklist.md).

---

## 2. Master User Story Traceability Matrix (`US-01` – `US-12`)

| Story | Track | Scope & Deliverable | GitHub Issue | Pull Request | Head Branch (`-> qa`) | Status |
| :---: | :---: | :--- | :---: | :---: | :--- | :--- |
| **US-01** | Core & Docs | Phase 1 `ExactInterval` / `certify_constant`, `AGENTS.md`, author terminology registry (`docs/terminology.md`), `LP26h`/`LP26i` in `refs/self.bib` | [#171](https://github.com/Nicolas11Leon/copeland-erdos-expansions/issues/171) | [#168](https://github.com/Nicolas11Leon/copeland-erdos-expansions/pull/168) | `feat/ceexp-terminology-and-phase1-core` | `OPEN` (`MERGEABLE`, 10/10 CI green) |
| **US-02** | Core | Exact minimal-polynomial algebraic number certifier (`src/ceexp/algebraic.py`, `tests/test_algebraic.py`) | [#172](https://github.com/Nicolas11Leon/copeland-erdos-expansions/issues/172) | [#188](https://github.com/Nicolas11Leon/copeland-erdos-expansions/pull/188) | `feat/us02-algebraic-certifier` | `OPEN` (`MERGEABLE`, 10/10 CI green) |
| **US-03** | Core | Unified interval-certified Oppenheim expansion engine (`src/ceexp/oppenheim.py`, `tests/test_oppenheim.py`) | [#173](https://github.com/Nicolas11Leon/copeland-erdos-expansions/issues/173) | [#187](https://github.com/Nicolas11Leon/copeland-erdos-expansions/pull/187) | `feat/us03-oppenheim-engine` | `OPEN` (`MERGEABLE`, 10/10 CI green) |
| **US-04** | Tooling & CI | Reproducible repository paper audit script (`scripts/audit_all_papers.py`, `tests/test_audit_all_papers.py`) | [#174](https://github.com/Nicolas11Leon/copeland-erdos-expansions/issues/174) | [#189](https://github.com/Nicolas11Leon/copeland-erdos-expansions/pull/189) | `feat/us04-audit-script` | `OPEN` (`MERGEABLE`, 10/10 CI green) |
| **US-05** | Paper 8 | Möbius–Teichmüller anti-sequences of modular residue operators (`paper8/mobius-teichmuller-anti-sequences.tex`, `paper8/verify_paper8.py`) | [#175](https://github.com/Nicolas11Leon/copeland-erdos-expansions/issues/175) | [#169](https://github.com/Nicolas11Leon/copeland-erdos-expansions/pull/169) | `feat/paper8-mobius-teichmuller` | `OPEN` (`MERGEABLE`, 10/10 CI green) |
| **US-06** | Paper 9 | Retrospective Sigma–Delta duality, Class-I hyperuniformity, and $d$-th root stars (`paper9/sigmadelta-hyperuniformity-droot-stars.tex`, `paper9/verify_paper9.py`) | [#176](https://github.com/Nicolas11Leon/copeland-erdos-expansions/issues/176) | [#170](https://github.com/Nicolas11Leon/copeland-erdos-expansions/pull/170) | `feat/paper9-sigmadelta-droot-stars` | `OPEN` (`MERGEABLE`, 10/10 CI green) |
| **US-07** | Paper P10 | $k$-almost prime expansions and non-monotonic LCM extinction (`papers/almost-prime-expansions-and-lcm-extinction/`) | [#177](https://github.com/Nicolas11Leon/copeland-erdos-expansions/issues/177) | [#186](https://github.com/Nicolas11Leon/copeland-erdos-expansions/pull/186) | `feat/us07-almost-prime-paper` | `OPEN` (`MERGEABLE`, 10/10 CI green) |
| **US-08** | Paper P11 | Multiplicative Fibonacci concatenations: transcendence and giant partial quotients (`papers/multiplicative-fibonacci-concatenations/`) | [#178](https://github.com/Nicolas11Leon/copeland-erdos-expansions/issues/178) | [#185](https://github.com/Nicolas11Leon/copeland-erdos-expansions/pull/185) | `feat/us08-mult-fib-paper` | `OPEN` (`MERGEABLE`, 10/10 CI green) |
| **US-09** | Paper P12 | Prime-power residue conservation and $\mathrm{GL}_2$ matrix Fermat quotients (`papers/prime-power-residue-conservation/`) | [#179](https://github.com/Nicolas11Leon/copeland-erdos-expansions/issues/179) | [#184](https://github.com/Nicolas11Leon/copeland-erdos-expansions/pull/184) | `feat/us09-prime-power-paper` | `OPEN` (`MERGEABLE`, 10/10 CI green) |
| **US-10** | Paper P13 | Prime-gap root carry-locking and square-freezing dichotomies (`papers/prime-gap-root-carry-locking/`) | [#180](https://github.com/Nicolas11Leon/copeland-erdos-expansions/issues/180) | [#183](https://github.com/Nicolas11Leon/copeland-erdos-expansions/pull/183) | `feat/us10-prime-gap-paper` | `OPEN` (`MERGEABLE`, 10/10 CI green) |
| **US-11** | Paper P14 | $\mathbb{F}_2$ polytope volumes, arithmetic Borwein integrals, and polygon locking (`papers/polytope-volumes-borwein-integrals-and-polygon-locking/`) | [#181](https://github.com/Nicolas11Leon/copeland-erdos-expansions/issues/181) | [#182](https://github.com/Nicolas11Leon/copeland-erdos-expansions/pull/182) | `feat/us11-polytope-borwein-paper` | `OPEN` (`MERGEABLE`, 10/10 CI green) |
| **US-12** | Release Gate | Master backlog (`docs/BACKLOG.md`), `v1.6.0` Release Gate & `qa -> main` promotion checklist, and Group B branch disposition (`docs/release_v160_checklist.md`) | [#190](https://github.com/Nicolas11Leon/copeland-erdos-expansions/issues/190) | [#191](https://github.com/Nicolas11Leon/copeland-erdos-expansions/pull/191) | `feat/us12-release-checklist-and-backlog` | `OPEN` (CI running) |

---

## 3. Group B Draft Branches (Archived / Superseded / Deferred — Preserved, Not Deleted)

Four earlier Group B experimental manuscript branches exist on `origin` outside the active `US-01`–`US-12` release train. Per project governance, **none of these branches are deleted**; they remain preserved on `origin` as historical research drafts while their formal dispositions are recorded in full in [`docs/release_v160_checklist.md`](release_v160_checklist.md#4-group-b-draft-branch-disposition):

| Branch | Head Commit SHA | Draft Manuscript & Verifier | Disposition | Active Replacement / Alignment |
| :--- | :---: | :--- | :--- | :--- |
| `origin/feat/paper8-fractional-matrix-nicolian` | `69cd683` (`69cd68358a85582fd40b19ce6ab17f4811c3ee86`) | `paper8/fractional-matrix-nicolian.tex`, `paper8/verify_paper8.py` | **Superseded / Archived** | `paper8/` slot assigned to **US-05** (PR `#169`); $\mathrm{GL}_2(\mathbb{F}_p)$ matrix Fermat quotient line refactored under standard nomenclature in **US-09 / P12** (PR `#184`). |
| `origin/feat/paper9-leonian-hierarchy` | `5a4f2ff` (`5a4f2ff026a89714c61cc69c4bfe8180f899cb15`) | `paper9/leonian-hierarchy-multimap.tex`, `paper9/verify_paper9.py` | **Superseded / Archived** | `paper9/` slot assigned to **US-06** (PR `#170`); multi-map randomness diagnostics overlap with geometric anti-randomness invariants in **US-11 / P14** (PR `#182`). |
| `origin/feat/paper10-order-space-geometry` | `5cb8101` (`5cb810188045044093b9e513e7729ee4cb10bd60`) | `paper10/order-space-geometry-fractional.tex`, `paper10/verify_paper10.py` | **Archived / Deferred** | Paper 10 slot assigned to **US-07 / P10** (PR `#186`); deferred beyond `v1.6.0` due to `AGENTS.md` colloquial-nomenclature refactoring required before promotion. |
| `origin/feat/physics-paper1-nicolian-physics` | `35c9aa8` (`35c9aa8d8efda0acce96c66752d1039ffc82d6b9`) | `physics_paper1/nicolian-mathematical-physics-1.tex`, `physics_paper1/verify_physics_paper1.py` | **Deferred / Archived** | Out of `v1.6.0` number-theory scope; MASH $\Sigma\Delta$ and Ising/corner structures refactored under standard terminology in **US-06** (PR `#170`) and **US-11** (PR `#182`). |
