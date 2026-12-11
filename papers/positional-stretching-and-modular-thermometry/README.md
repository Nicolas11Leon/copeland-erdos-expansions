# Paper 17 — Positional Zero-Padding Operators, Exact Multiplicative Engel Cascades, Diophantine Liouville Transitions, and Modular Power-Residue Thermometry

## Files
- `positional-stretching-and-modular-thermometry.tex`: LaTeX manuscript (compiles cleanly with `latexmk -pdf`, 0 warnings).
- `verify_stretching_modular.py`: exact certified verifier powered by `ceexp v3.0`.
- `paper17_certificates.json`: canonical certified output (`SHA-256`: `62a331e141f596d5625cdd7b37cfd9f0fcf10d0ea76c932008decc352c0bd735`).

## Reproducibility
```bash
PYTHONPATH=src python3 papers/positional-stretching-and-modular-thermometry/verify_stretching_modular.py
latexmk -pdf -cd papers/positional-stretching-and-modular-thermometry/positional-stretching-and-modular-thermometry.tex
```
