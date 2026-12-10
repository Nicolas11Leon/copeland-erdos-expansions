# Paper 4 — Residues, Resonances, and $P_b$-adic Extinction: Arithmetic Dynamics of the Concatenation-Residue Operator

`residues-resonances-extinction.tex` is the source manuscript for Paper 4, verified against the in-repo `ceexp` package.
`verify_paper4.py` is its reproducibility script.

## What the verifier checks

Self-contained, stdlib-only checks that separate **exact theorem verifications** from **empirical estimates** (the script tags each line `[EXACT PASS]`, `[EXACT / CERTIFIED PASS]`, `[EMPIRICAL]`):

- **Theorem 1** (Fermat-CRT identity, `rho_b(k) = 1/phi(d_b(k))`, the composite exception for `b=2, k=1255`): exact `Fraction` checks; the covered/complement two-sum decomposition up to `N = 10^7` is reported as empirical.
- **Theorem 2** (Jacobsthal / `2^n+1` cumulative-length cases, `L_n = lcm(1..n)` certified checks, macro-lag sign-flip law).
- **Theorem 3**, the independent covered-class proposition, the certified-versus-simulation crossover, and the auxiliary lemmas and bounds.

## Run

Run from the repository root. The script needs only the standard library; `gmpy2` is an optional accelerator and is picked up automatically when installed (there is no environment switch; the pure-Python `stdlib` run is simply an interpreter without `gmpy2`).

```bash
# stdlib backend (no gmpy2 installed)
PYTHONPATH=src python3 paper4/verify_paper4.py

# gmpy2 backend
pip install gmpy2
PYTHONPATH=src python3 paper4/verify_paper4.py
```

The exit status is non-zero on any failure, which is what the `verify-research` CI job relies on.

## Measured result

Measured on the development machine (Python 3.12, Linux, single run; timings are indicative only):

| Backend | Wall-clock time | Result |
| --- | --- | --- |
| `stdlib` | 31.7 s | PASS |
| `gmpy2` | 30.1 s | PASS |

Final line printed on success: `ALL PAPER 4 VERIFICATIONS PASSED in ...s.`
