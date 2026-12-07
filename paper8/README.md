# Paper 8: Möbius–Teichmüller Anti-Sequences of Modular Residue Operators

- **Manuscript:** [`mobius-teichmuller-anti-sequences.tex`](mobius-teichmuller-anti-sequences.tex)
- **Self-contained verifier:** [`verify_paper8.py`](verify_paper8.py)

## Build & Verify

```bash
# Run all exact proofs, censuses, and ceexp interval certifications (~2 s)
PYTHONPATH=src python3 paper8/verify_paper8.py

# Compile PDF (0 Overfull, 0 undefined references)
(cd paper8 && latexmk -pdf -halt-on-error mobius-teichmuller-anti-sequences.tex)
```
