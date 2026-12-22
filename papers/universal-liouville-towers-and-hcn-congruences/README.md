# Paper 25 — Universal Liouville Transcendence of Localized Semi-Antiprime Power-Tower Sums, Exact $q_1$-Adic Mersenne Peaks, and Carmichael Modular Inverse Laws on Highly Composite Numbers

## Files
- `universal-liouville-towers-and-hcn-congruences.tex`: LaTeX manuscript (compiles cleanly with `latexmk -pdf -halt-on-error`, 0 errors, 0 `Overfull`/`Underfull` boxes, 0 `hyperref` or undefined-reference warnings).
- `verify_paper25.py`: deterministic verifier powered by `ceexp v4.1.0` (verified bit-identical across `stdlib` and `rust` backends).

## Reproducibility
```bash
PYTHONPATH=src python3 papers/universal-liouville-towers-and-hcn-congruences/verify_paper25.py
latexmk -pdf -halt-on-error -cd papers/universal-liouville-towers-and-hcn-congruences/universal-liouville-towers-and-hcn-congruences.tex
```
