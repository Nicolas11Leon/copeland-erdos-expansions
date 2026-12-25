# Paper 24 — Bilateral Near-Unit Barriers, Hereditary Truncatable Trees, Cantor Primorial Exhaustion, and Bounded-Factorization Antiprimes in Base-$b$ Irreducibles

## Files
- `hereditary-base-b-irreducibles-antiprimes.tex`: LaTeX manuscript (compiles cleanly with `latexmk -pdf -halt-on-error`, zero errors, zero `Overfull`/`Underfull` boxes, zero `hyperref` or undefined-reference warnings).
- `verify_paper24.py`: deterministic self-contained verifier powered by `ceexp` (verified bit-identical across `stdlib` and `rust` backends).

## Reproducibility
```bash
PYTHONPATH=src CEEXP_BACKEND=stdlib python3 papers/hereditary-base-b-irreducibles-antiprimes/verify_paper24.py
PYTHONPATH=src CEEXP_BACKEND=rust   python3 papers/hereditary-base-b-irreducibles-antiprimes/verify_paper24.py
latexmk -pdf -halt-on-error -cd papers/hereditary-base-b-irreducibles-antiprimes/hereditary-base-b-irreducibles-antiprimes.tex
```
