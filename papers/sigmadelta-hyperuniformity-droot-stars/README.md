# Paper 9: Retrospective Sigma–Delta Duality, Class-I Hyperuniformity, and $d$-th Root Polygonal Stars

- **Manuscript:** [`sigmadelta-hyperuniformity-droot-stars.tex`](sigmadelta-hyperuniformity-droot-stars.tex)
- **Self-contained verifier:** [`verify_paper9.py`](verify_paper9.py) (pure Python 3 stdlib + `ceexp v1.7.0`, including `ceexp.algebraic`; zero external dependencies)
- **Certified expansions & algebraic roots:** [`paper9_certificates.json`](paper9_certificates.json)
- **Deterministic data provenance manifest:** [`paper9_data_manifest.json`](paper9_data_manifest.json)
- **Exact $N=100{,}000$ fixed-point $b \ge 2$ carry certificates:** [`paper9_exact_chains_100k.json`](paper9_exact_chains_100k.json)

## Build & Verify

```bash
# Run all exact theorems, Sigma-Delta & hyperuniformity checks, ceexp interval/algebraic
# certifications (default + force_stdlib()), and polygon checks (~10 s on laptop CPU)
PYTHONPATH=src python3 papers/sigmadelta-hyperuniformity-droot-stars/verify_paper9.py

# Optional: recompute all four N=100,000 exact integer fixed-point chains from scratch (~98 s with gmpy2)
PYTHONPATH=src python3 papers/sigmadelta-hyperuniformity-droot-stars/verify_paper9.py --recompute-exact

# Compile PDF (0 Overfull boxes, 0 undefined references) and clean build artifacts
(cd papers/sigmadelta-hyperuniformity-droot-stars && latexmk -pdf -halt-on-error -interaction=nonstopmode sigmadelta-hyperuniformity-droot-stars.tex && latexmk -C)

# Verify bibliography offline and online
python3 scripts/bibcheck.py --online papers/sigmadelta-hyperuniformity-droot-stars/sigmadelta-hyperuniformity-droot-stars.tex
```

## Artifact Checksums (SHA-256)

| Artifact | SHA-256 | Notes |
| :--- | :--- | :--- |
| `sigmadelta-hyperuniformity-droot-stars.pdf` | `build artifact` | `13 pages`, 0 Overfull boxes (build artifact (not committed; hash depends on TeX distribution)) |
| `paper9_certificates.json` | `75189700509f23ab3b6dc092ba482dd3f8d743457c49c68ed26cd4df317a3b31` | 5 $\Lambda_2(\mathcal{P})$ + 3 $\|Z_{\mathrm{cyc}}^{(d)}\|$ (`ceexp.algebraic`) certs |
| `paper9_data_manifest.json` | `21044d0418247b10738d549a535041b67c894a8abc99715bf1b37cdd64457522` | Seed `20261207`, $N=100{,}000$, $L=100$, $R=1{,}000$, exact integer chains, Welch PSD ($b=1,2$) |
| `paper9_exact_chains_100k.json` | `48a12cf293c4bf892bd20f9aecee284b2d6c8869779855c85964446b80e8697c` | Compressed exact fixed-point carry arrays ($W_k = \lceil (N-k)\log_2 b \rceil + 160$) |
