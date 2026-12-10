# Project Constitution & Operating Rules: `copeland-erdos-expansions` (`ceexp`)

This document codifies the permanent engineering, mathematical, and editorial rules for all AI agents and human contributors working in the `copeland-erdos-expansions` (`ceexp`) repository.

---

## 1. Strict Nomenclature & Originality Policy

1. **Formal Standard Terminology in Manuscripts and Public API:**
   - All academic manuscripts (`paper*/*.tex`, `paper/paper.md`) and the public Python API of `ceexp` MUST use 100% standard, journal-friendly mathematical terminology.
   - Personal or colloquial nicknames MUST NOT appear inside theorem statements, proofs, abstract/section headings, or public `ceexp` module/function/class identifiers (the pre-existing backwards-compatible alias `ceexp.nico_leon_series` and the explicit constant registry key `"leonian_primes_base2"` are the only legacy/registry exceptions).
2. **Authoritative Location & Required Format for Colloquial Author Names:**
   - Colloquial author names live **exclusively** in [`docs/terminology.md`](docs/terminology.md) and the concise mapping table in [`README.md`](README.md).
   - Every entry MUST follow the exact format:
     `Technical term used in papers & ceexp (colloquial author name)`
3. **Strict Originality Rule (Non-Negotiable):**
   - Colloquial author names may ONLY be assigned to objects, series, operators, constants, trap manifolds, dualities, or theorems **genuinely discovered or introduced by Nicolás León Parra**.
   - **NEVER** attach a colloquial author nickname to pre-existing classical mathematical objects, theorems, or frameworks — including, without limitation:
     - Engel, Pierce, Lüroth, greedy Egyptian (Fibonacci–Sylvester), or regular continued-fraction expansions;
     - the Möbius function $\mu(n)$ or classical Dirichlet convolution;
     - the Teichmüller character / $p$-adic Teichmüller lift $\omega_p(b)$ or Monna map;
     - Wieferich primes or Fermat quotients;
     - Richaud–Degert quadratic fields, Pell equations, Cassini's identity, or Dickson/Lucas/Fibonacci sequences;
     - Shallit's predictable-expansion recurrences;
     - Besicovitch's theorem, Weyl's equidistribution criterion, Euler–Maclaurin summation, or Chebotarev's density theorem;
     - classical Sigma–Delta ($\Sigma\Delta$) modulators or Class-I hyperuniformity theory.
4. **Three-Name Rotation:**
   - To avoid naming collisions and maintain clarity across original discoveries, colloquial author names rotate cleanly across all three of the author's names: **Nicolás / Nicolean / Nicolian**, **León / Leonian**, and **Parra**. See [`docs/terminology.md`](docs/terminology.md) for the canonical 9-item registry.

---

## 2. Engineering & Mathematical Rigor Non-Negotiables

Aligned with [`docs/ROADMAP.md`](docs/ROADMAP.md) and [`docs/adrs/`](docs/adrs/):

### 2.1 Branching & Release Discipline
- Development strictly follows a **two-permanent-branch Gitflow**: `feat/*` (or `fix/*`) $\to$ `qa` $\to$ `main`.
- **Never** push untested commits directly to `main`, and never bypass PR review/CI verification.
- Keep `ceexp` zero-dependency in its core (`stdlib` only); optional acceleration (`gmpy2`, `mpmath`, `hypothesis`) must always degrade gracefully with bit-for-bit identical outputs.

### 2.2 Zero-Tolerance Precision & Oracle Discipline
- **Never claim certified mathematical results from IEEE-754 `float64`** or fixed-precision floating-point heuristics. All certified prefixes, bounds, and carries must be proved via exact integer or `fractions.Fraction` outward-rounded interval arithmetic.
- **Independent Differential Oracles:** Every new certification kernel, constant generator, or theorem verifier MUST be cross-checked against an independent pure-`Fraction` / exact-integer oracle using zero internal shortcuts.
- **Dual-Backend Bit Parity:** Every certified computation MUST produce bit-for-bit identical `terms`, `carries`, `terms_sha256`, and `interval_sha256` across the default (`gmpy2`) backend and pure-Python `stdlib` (tested via `with ceexp._backend.force_stdlib():` and Hypothesis property suites). Note that `force_stdlib()` mutates module globals and is **not thread-safe** — restrict its use to single-threaded tests and benchmarks.
- **No Global State Mutation:** Library code must never mutate `sys.set_int_max_str_digits()` or global `decimal.getcontext().prec`. The deprecated opt-in shim `ceexp.constant.unlimited_int_digits()` is the single legacy exception until its removal: it changes the limit only while a caller explicitly holds it, and no library code path may call it (enforced by `tests/test_intervals_and_constants.py`).

### 2.3 Mandatory Pre-Merge CI Gates
Before merging any PR into `qa` or `main`, ALL applicable gates MUST pass with **zero errors**:
1. **Static typing:** `uvx mypy --strict --ignore-missing-imports src/ceexp` (0 errors).
2. **Linting:** `uvx ruff check --select E,F,W --ignore E501 src/ceexp tests benchmarks` (0 errors).
3. **Full test & Hypothesis parity suite:**
   `PYTHONPATH=src python3 -W error::DeprecationWarning:ceexp -m unittest discover -s tests` (0 failures, both `stdlib` and `gmpy2` environments).
4. **Bibliography verification:**
   `python3 scripts/bibcheck.py --offline --strict-no-id` (and `--online` before release/manuscript merges). Every `LP26*` self-citation in `refs/self.bib` and `paper*/*.tex` must match its companion manuscript's `\title{...}`.
5. **Research verifiers & tutorial:** All `paper*/verify_paper*.py` scripts in both backends and all runnable snippets in `docs/tutorial.md` must execute cleanly.
6. **LaTeX build gate:** `latexmk -pdf -halt-on-error` across every `paper*/*.tex` with **0 errors**, **0 undefined references (`??`)**, and **0 `Overfull \hbox` / `Overfull \vbox` diagnostics**.

### 2.4 Scientific Honesty & Claim Hygiene
- Every mathematical claim in papers, docstrings, and documentation MUST explicitly distinguish between:
  1. **Unconditional theorems / certified results** (proved completely in exact arithmetic or formal proof);
  2. **Conditional statements** (e.g., GRH-conditional error rates, Artin/Maynard-motivated hypotheses), with exact hypotheses stated up front;
  3. **Empirical observations** (explicitly tagged `[emp]` in manuscripts with exact sample sizes $N$ and statistical tests); and
  4. **Real-axis / analytic regularizations** (e.g., Euler–Maclaurin real-axis constants such as $\zeta(-1/d)$ MUST never be conflated with critical-strip zeros or the Riemann Hypothesis).
- Every public API function in `docs/api.md` MUST carry its explicit guarantee label (`Certified`, `Exact`, or `Heuristic`).
