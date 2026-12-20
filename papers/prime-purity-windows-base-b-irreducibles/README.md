# Paper 22 — Prime-Purity Windows in Bounded-Precision Base-$b$ Irreducibles: Fermat-Prime Frontiers, Macroscopic Phase Transitions, Prime-Base Collapse, and $r$-Ary Shattering

## Files
- `prime-purity-windows-base-b-irreducibles.tex`: LaTeX manuscript (compiles cleanly with `latexmk -pdf`, 0 `Overfull` boxes).
- `verify_paper22.py`: deterministic verifier powered by `ceexp` (verified bit-identical across `stdlib`, `gmpy2`, and `rust`).

## Reproducibility
```bash
PYTHONPATH=src python3 papers/prime-purity-windows-base-b-irreducibles/verify_paper22.py
latexmk -pdf -cd papers/prime-purity-windows-base-b-irreducibles/prime-purity-windows-base-b-irreducibles.tex
```
