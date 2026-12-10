# Paper 8: Möbius–Teichmüller Anti-Sequences of Modular Residue Operators

- **Manuscript:** [`mobius-teichmuller-anti-sequences.tex`](mobius-teichmuller-anti-sequences.tex)
- **Self-contained verifier:** [`verify_paper8.py`](verify_paper8.py) (pure Python stdlib + `ceexp v1.7.0`)
- **Deterministic certificate manifest:** [`paper8_certificates.json`](paper8_certificates.json)

## Build & Verify

```bash
# Run all exact proofs, censuses, Carmichael/Chernick checks, and ceexp interval certifications (under 4 s)
PYTHONPATH=src python3 papers/mobius-teichmuller-anti-sequences/verify_paper8.py

# Compile PDF (0 Overfull, 0 undefined references)
(cd papers/mobius-teichmuller-anti-sequences && latexmk -pdf -halt-on-error -interaction=nonstopmode mobius-teichmuller-anti-sequences.tex)

# Verify bibliography offline and online
python3 scripts/bibcheck.py --offline --strict-no-id papers/mobius-teichmuller-anti-sequences/mobius-teichmuller-anti-sequences.tex
python3 scripts/bibcheck.py --online papers/mobius-teichmuller-anti-sequences/mobius-teichmuller-anti-sequences.tex
```

## Artifact Checksums (`ceexp v1.7.0`)

- `mobius-teichmuller-anti-sequences.pdf` (18 pages, 0 Overfull boxes, compiled with TeX Live 2026 `pdflatex`):
  - build artifact (not committed; hash depends on TeX distribution)
- `paper8_certificates.json`:
  - SHA-256: `6a90b5c157e718e7dc2fbb3121c18d73d7fcc4974557c1f5d9270f3d6385c902`
