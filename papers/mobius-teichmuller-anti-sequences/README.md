# Paper 8: Möbius–Teichmüller Anti-Sequences of Modular Residue Operators

- **Manuscript:** [`mobius-teichmuller-anti-sequences.tex`](mobius-teichmuller-anti-sequences.tex)
- **Self-contained verifier:** [`verify_paper8.py`](verify_paper8.py) (pure Python stdlib + `ceexp v1.7.0`)
- **Deterministic certificate manifest:** [`paper8_certificates.json`](paper8_certificates.json)

## Build & Verify

```bash
# Run all exact proofs, censuses, Carmichael/Chernick checks, and ceexp interval certifications (~1.7 s)
PYTHONPATH=src python3 papers/mobius-teichmuller-anti-sequences/verify_paper8.py

# Compile PDF (0 Overfull, 0 undefined references)
(cd papers/mobius-teichmuller-anti-sequences && latexmk -pdf -halt-on-error -interaction=nonstopmode mobius-teichmuller-anti-sequences.tex)

# Verify bibliography offline and online
python3 scripts/bibcheck.py --offline --strict-no-id papers/mobius-teichmuller-anti-sequences/mobius-teichmuller-anti-sequences.tex
python3 scripts/bibcheck.py --online papers/mobius-teichmuller-anti-sequences/mobius-teichmuller-anti-sequences.tex
```

## Artifact Checksums (`ceexp v1.7.0`)

- `mobius-teichmuller-anti-sequences.pdf` (16 pages, compiled with TeX Live 2026 `pdflatex`):
  - SHA-256: `ef984d31899942f824492561c713c7c5f7b1fba68f3c22e9461607944b68539c`
- `paper8_certificates.json`:
  - SHA-256: `d4732383891594a6d3362f5dd9e3ee9f31d8b495f80935ee4b6c3257ecee1a6e`
