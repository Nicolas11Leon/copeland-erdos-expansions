# Paper 9: Retrospective Sigma–Delta Duality, Class-I Hyperuniformity, and $d$-th Root Polygonal Stars

- **Manuscript:** [`sigmadelta-hyperuniformity-droot-stars.tex`](sigmadelta-hyperuniformity-droot-stars.tex)
- **Self-contained verifier:** [`verify_paper9.py`](verify_paper9.py) (pure Python 3 stdlib + `ceexp v1.7.0`, including `ceexp.algebraic`; zero external dependencies)
- **Certified expansions & algebraic roots:** [`paper9_certificates.json`](paper9_certificates.json)
- **Deterministic data provenance manifest:** [`paper9_data_manifest.json`](paper9_data_manifest.json)

## Build & Verify

```bash
# Run all exact theorems, Sigma-Delta & hyperuniformity checks, ceexp v1.7.0 interval/algebraic
# certifications (default + force_stdlib()), and polygon checks (~10.2 s on laptop CPU)
PYTHONPATH=src python3 papers/sigmadelta-hyperuniformity-droot-stars/verify_paper9.py

# Compile PDF (0 Overfull boxes, 0 undefined references) and clean build artifacts
(cd papers/sigmadelta-hyperuniformity-droot-stars && latexmk -pdf -halt-on-error -interaction=nonstopmode sigmadelta-hyperuniformity-droot-stars.tex && latexmk -C)

# Verify bibliography offline and online
python3 scripts/bibcheck.py --online papers/sigmadelta-hyperuniformity-droot-stars/sigmadelta-hyperuniformity-droot-stars.tex
```

## Artifact Checksums (SHA-256)

| Artifact | SHA-256 | Notes |
| :--- | :--- | :--- |
| `sigmadelta-hyperuniformity-droot-stars.pdf` | `d53502512f5cecda98b8905900de899130e0a838adde16a5f9a0730f0a1ed75e` | 13 pages, 0 Overfull boxes |
| `paper9_certificates.json` | `75189700509f23ab3b6dc092ba482dd3f8d743457c49c68ed26cd4df317a3b31` | 5 $\Lambda_2(\mathcal{P})$ + 3 $\|Z_{\mathrm{cyc}}^{(d)}\|$ (`ceexp.algebraic`) certs |
| `paper9_data_manifest.json` | `7511b5711237478cfe80c0d89ba4cb225425dc8dd8db92bec4e0c679454abfdf` | Seed `20261207`, $N=100{,}000$, $L=100$, $R=1{,}000$, Welch PSD ($b=1,2$) |
