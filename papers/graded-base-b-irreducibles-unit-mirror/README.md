# Paper 23 — Graded Base-$b$ Irreducibles Across the Unit Mirror: Mersenne-Prime Frontiers, Dual Prime-Purity Invariants, Sharp Upper Walls, Asymmetric $r$-Ary Shattering, and Prime-Zeta Transfer

## Files
- `graded-base-b-irreducibles-unit-mirror.tex`: LaTeX manuscript (compiles cleanly with `latexmk -pdf`, 0 `Overfull` boxes).
- `verify_paper23.py`: deterministic verifier powered by `ceexp` (verified bit-identical across `stdlib`, `gmpy2`, and `rust`).

## Reproducibility
```bash
PYTHONPATH=src python3 papers/graded-base-b-irreducibles-unit-mirror/verify_paper23.py
latexmk -pdf -cd papers/graded-base-b-irreducibles-unit-mirror/graded-base-b-irreducibles-unit-mirror.tex
```
