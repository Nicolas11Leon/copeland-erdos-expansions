# Paper 9: Retrospective Sigma–Delta Duality, Class-I Hyperuniformity, and $d$-th Root Polygonal Stars

- **Manuscript:** [`sigmadelta-hyperuniformity-droot-stars.tex`](sigmadelta-hyperuniformity-droot-stars.tex)
- **Self-contained verifier:** [`verify_paper9.py`](verify_paper9.py)

## Build & Verify

```bash
# Run all exact theorems, Sigma-Delta & hyperuniformity checks, ceexp certification, and polygon checks (~2.5 s)
PYTHONPATH=src python3 paper9/verify_paper9.py

# Compile PDF (0 Overfull, 0 undefined references)
(cd paper9 && latexmk -pdf -halt-on-error sigmadelta-hyperuniformity-droot-stars.tex)
```
