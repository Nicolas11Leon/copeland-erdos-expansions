# Paper 7 — Inverse, Higher-Order, Fractional, and Vectorial Modular Residue Operators

`modular-residue-operators.tex` is the source manuscript for Paper 7, verified against the in-repo `ceexp` package.
`verify_paper7.py` is its reproducibility script.

## What the verifier checks

Pure standard-library checks plus the local `ceexp` package (Legendre-symbol cross-checks and certified multi-map interval expansions), clearly separating exact theorem verifications from empirical estimates:

- Sections 1-5: the inverse operator `N_b^(-1)`, the `k`-th power operator `N_b^[k]`, the half-exponent operator `N_b^(1/2)`, the fractional `1/x` operator, and the partial/vectorial operators in `[0,1)^d`.
- Section 6: `ceexp` interval certifications for all five expansion maps (`N = 2,000` odd primes, 20/20 certificates verified with `strict_maximal=True`).
- Section 7: variances and rank statements.

## Run

Run from the repository root. The script needs only the standard library; `gmpy2` is an optional accelerator and is picked up automatically when installed (there is no environment switch; the pure-Python `stdlib` run is simply an interpreter without `gmpy2`).

```bash
# stdlib backend (no gmpy2 installed)
PYTHONPATH=src python3 paper7/verify_paper7.py

# gmpy2 backend
pip install gmpy2
PYTHONPATH=src python3 paper7/verify_paper7.py
```

The exit status is non-zero on any failure, which is what the `verify-research` CI job relies on.

## Measured result

Measured on the development machine (Python 3.12, Linux, single run; timings are indicative only):

| Backend | Wall-clock time | Result |
| --- | --- | --- |
| `stdlib` | 7.5 s | PASS |
| `gmpy2` | 7.3 s | PASS |

Final line printed on success: `ALL PAPER 7 VERIFICATIONS PASSED in ...s.`
