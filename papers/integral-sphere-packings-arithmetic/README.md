# Paper 20 — Arithmetic Dynamics of Integral Sphere Packings: Modular Extinction Filters, Eisenstein Collapse, and Continued-Fraction Seismographs for Local–Global Completeness

## Files
- `arithmetic-dynamics-integral-sphere-packings.tex`: LaTeX manuscript (compiles cleanly with `latexmk -pdf`, 0 `Overfull` boxes).
- `verify_paper20.py`: deterministic verifier powered by `ceexp v4.0.0` (verified bit-identical across `stdlib`, `gmpy2`, and `rust`).

## Reproducibility
```bash
PYTHONPATH=src python3 papers/integral-sphere-packings-arithmetic/verify_paper20.py
latexmk -pdf -cd papers/integral-sphere-packings-arithmetic/arithmetic-dynamics-integral-sphere-packings.tex
```
