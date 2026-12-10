# Paper 3 — Doubly-exponential Lüroth traps, Pierce reflection, formal Laurent duality, and divisor-spectrum menu densities

`luroth-traps-laurent-duality.tex` is the source manuscript for Paper 3, verified against the in-repo `ceexp` package.
`verify_paper3.py` is its reproducibility script.

## What the verifier checks

Every theorem group of the manuscript, in exact `fractions.Fraction` / exact quadratic-field arithmetic (no floating-point in any assertion):

- **Theorem 1** (Lüroth invariant trap manifold, direct-entry iff, 2-adic obstruction): cylinder boundaries, exact trap values, angle-doubling semiconjugacy, odd-`T_n` 2-adic isometry checks and the quadratic classification.
- **Theorem 2** (Pierce `x <-> 1-x` reflection involution and cubic recurrence): endpoints, all reduced fractions with `q <= 100`, and odd-root pairs.
- **Theorems 3-5** (formal Laurent duality, obstruction families, Engel repetition): exp duality, 22-branch duality, ln obstruction, `t -> it` mod-3 counterexample, and all `(b,h)` pairs with `b <= 40`.
- An independent pure-Python formal Laurent and menu-density oracle (zero calls to `ceexp.laurent`).

It regenerates `tables_generated.tex` deterministically and prints timing/memory benchmarks to stdout (`--write-benchmarks` also rewrites `benchmarks_generated.tex`).

## Run

Run from the repository root. The script needs only the standard library; `gmpy2` is an optional accelerator and is picked up automatically when installed (there is no environment switch; the pure-Python `stdlib` run is simply an interpreter without `gmpy2`).

```bash
# stdlib backend (no gmpy2 installed)
PYTHONPATH=src python3 paper3/verify_paper3.py

# gmpy2 backend
pip install gmpy2
PYTHONPATH=src python3 paper3/verify_paper3.py
```

The exit status is non-zero on any failure, which is what the `verify-research` CI job relies on.

## Measured result

Measured on the development machine (Python 3.12, Linux, single run; timings are indicative only):

| Backend | Wall-clock time | Result |
| --- | --- | --- |
| `stdlib` | 12.7 s | PASS |
| `gmpy2` | 5.3 s | PASS |

Final line printed on success: `ALL PAPER 3 VERIFICATIONS PASSED WITH 0 ERRORS.`
