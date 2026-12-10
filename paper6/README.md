# Paper 6 — Prime-Square-Root Rationalizations, Richaud--Degert Collapse Laws, and Multi-Sequence Remainder Chains across Five Expansion Maps

`prime-root-remainder-chains.tex` is the source manuscript for Paper 6, verified against the in-repo `ceexp` package.
`verify_paper6.py` is its reproducibility script.

## What the verifier checks

Exact `Fraction` / quadratic-field arithmetic with interval-tracked fixed-point arithmetic, plus `ceexp.certify_rational_interval` / `certify_expansion` + `verify_certificate` across all five built-in expansion maps. Covered items (each printed as `[THM ...] ... -> PASS`):

- Theorem 2.1 (hyperbolic quadratic units `U_C`, `3 <= C <= 100` and `C = 322`) and the Laurent dichotomy with the `a_7, a_8, a_9` laws.
- Theorem 3.1 / Corollary 3.2 (Richaud-Degert prime-root collapse laws), Theorem 3.3 (reflected selection laws for `1 - alpha`), Theorem 3.4 (Cassini-Richaud-Degert and Fibonacci-Lucas bridges).
- Theorem 4.2 and later results (collision counts, Cohn's tail, sawtooth laws), the Fibonacci square-root triple relation, an independent Model-A/B oracle and the empirical suite.

## Run

Run from the repository root. The script needs only the standard library; `gmpy2` is an optional accelerator and is picked up automatically when installed (there is no environment switch; the pure-Python `stdlib` run is simply an interpreter without `gmpy2`).

```bash
# stdlib backend (no gmpy2 installed)
PYTHONPATH=src python3 paper6/verify_paper6.py

# gmpy2 backend
pip install gmpy2
PYTHONPATH=src python3 paper6/verify_paper6.py
```

The exit status is non-zero on any failure, which is what the `verify-research` CI job relies on.

## Measured result

Measured on the development machine (Python 3.12, Linux, single run; timings are indicative only):

| Backend | Wall-clock time | Result |
| --- | --- | --- |
| `stdlib` | 71.9 s | PASS |
| `gmpy2` | 17.3 s | PASS |

Final line printed on success: `ALL PAPER 6 VERIFICATIONS PASSED in ...s.`
