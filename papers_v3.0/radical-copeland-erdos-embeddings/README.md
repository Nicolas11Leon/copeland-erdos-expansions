# Paper 15 (v3.0 Series): Carry-Free Radical Embeddings into the Copeland–Erdős Scale

- **Manuscript:** [`radical-copeland-erdos-embeddings.tex`](radical-copeland-erdos-embeddings.tex)
- **Self-contained verifier:** [`verify_radical_ce.py`](verify_radical_ce.py) (pure Python stdlib + `ceexp v1.8.0`)
- **Deterministic certificate manifest:** [`paper15_certificates.json`](paper15_certificates.json)

## Build & Verify

```bash
# Run all 12 theorem verifications and certificate manifest check (< 0.2 s)
PYTHONPATH=src python3 papers_v3.0/radical-copeland-erdos-embeddings/verify_radical_ce.py

# Compile PDF (0 Overfull, 0 undefined references)
(cd papers_v3.0/radical-copeland-erdos-embeddings && latexmk -pdf -halt-on-error -interaction=nonstopmode radical-copeland-erdos-embeddings.tex)

# Verify bibliography offline
python3 scripts/bibcheck.py --offline --strict-no-id papers_v3.0/radical-copeland-erdos-embeddings/radical-copeland-erdos-embeddings.tex
```

## Artifact Checksums (`ceexp v1.8.0`)

- `paper15_certificates.json`:
  - SHA-256: `d71bf901248bb11d1a9315188c3240df09f5586f230290ecd3e0a6f8c7e4d788`
