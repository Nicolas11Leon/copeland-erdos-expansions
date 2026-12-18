# Paper 19 — Reciprocal Semiprime Zeros of the Möbius–Teichmüller Anti-Sequence $g_b(pq) = 0$, Triple Modular Obstructions, and Mersenne-Factorization Parametrization

## Files
- `semiprime-zeros-mobius-teichmuller.tex`: LaTeX manuscript (compiles cleanly with `latexmk -pdf`, 0 `Overfull` boxes).
- `verify_paper19.py`: deterministic verifier powered by `ceexp v4.0.0` (verified bit-identical across `stdlib`, `gmpy2`, and `rust`).

## Reproducibility
```bash
PYTHONPATH=src python3 papers/semiprime-zeros-mobius-teichmuller/verify_paper19.py
latexmk -pdf -cd papers/semiprime-zeros-mobius-teichmuller/semiprime-zeros-mobius-teichmuller.tex
```
