# Paper 21 — Diophantine Rigidity of Super-Exponential Power-Tower Sums, Exact Determinant-b Möbius Scaling in Padded Continued Fractions, and Zero-Run Amplification on Metallic Numbers

## Files
- `power-tower-transcendence-and-mobius-scaling.tex`: LaTeX manuscript (compiles cleanly with `latexmk -pdf`, 0 `Overfull` boxes).
- `verify_paper21.py`: deterministic verifier powered by `ceexp v4.0.0` (verified bit-identical across `stdlib`, `gmpy2`, and `rust`).

## Reproducibility
```bash
PYTHONPATH=src python3 papers/power-towers-mobius-scaling/verify_paper21.py
latexmk -pdf -cd papers/power-towers-mobius-scaling/power-tower-transcendence-and-mobius-scaling.tex
```
