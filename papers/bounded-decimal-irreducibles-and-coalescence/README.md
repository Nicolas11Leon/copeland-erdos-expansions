# Paper 18 — Bounded-Precision Decimal Irreducibles $D_k^{(b)}$, Exact Semiprime Survival Dichotomies, and Algebraic Coalescence of Copeland–Erdős Expansions

## Files
- `bounded-decimal-irreducibles-and-coalescence.tex`: LaTeX manuscript (compiles cleanly with `latexmk -pdf`, 0 `Overfull` boxes).
- `verify_paper18.py`: deterministic verifier powered by `ceexp v4.0.0` (verified bit-identical across `stdlib`, `gmpy2`, and `rust`).

## Reproducibility
```bash
PYTHONPATH=src python3 papers/bounded-decimal-irreducibles-and-coalescence/verify_paper18.py
latexmk -pdf -cd papers/bounded-decimal-irreducibles-and-coalescence/bounded-decimal-irreducibles-and-coalescence.tex
```
