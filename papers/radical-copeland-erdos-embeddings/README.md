# Paper 15: Carry-Free Radical Embeddings into the Copeland–Erdős Scale

- **Manuscript:** [`radical-copeland-erdos-embeddings.tex`](radical-copeland-erdos-embeddings.tex)
- **Verifier:** [`verify_radical_ce.py`](verify_radical_ce.py). It uses exact arithmetic only (Python integers and `fractions.Fraction`, no floating point). The digit laws of Theorem 5.3 are also recomputed with `ceexp.certify_rational_interval` on both arithmetic backends (gmpy2 and `force_stdlib`), which must agree term for term and hash for hash.
- **Certificate manifest:** [`paper15_certificates.json`](paper15_certificates.json)

## What the verifier certifies

| Manuscript item | Finite claims checked |
| :--- | :--- |
| Section 1, Remark 2.2 | Base-10 examples; multiplicity overflow of the weighted map; the radical defect vanishes exactly on squarefree `n` (`n ≤ 500`) |
| Theorem 2.1 | Radical injectivity and the lcm/gcd identity (`a, c ≤ 60`); tail bound for `2 ≤ b ≤ 16`, `k ≤ 20` |
| Proposition 2.3 | Gap above `κ_b` for coprime `a, c ≤ 60` (`b = 2, 3, 10`); optimality witnesses for `3 ≤ m ≤ 8`; `κ_10` to 20 digits |
| Theorem 2.5 | Staircase formula for the 32 subsets of `{2, 3, 5, 7, 11}` against exact counts over the period 2310; the two plateaus |
| Corollary 3.2, Remark 3.3 | Mersenne and Fermat ratio bounds; the Bertrand example |
| Theorem 3.4 | Fermat example (`a_12`, 89 digits) and Reyssat example, including the stability-radius hypothesis |
| Theorem 4.1, Remark 4.2 | Dominance at `σ = 0` for `2 ≤ b ≤ 16`; enclosures of `σ_0(b)` for `b = 2, 3, 10, 16` |
| Theorems 4.4 and 4.5 | Discrepancy identity (`L ≤ 120`); moments, window variances and autocovariances of the period-2310 truncations; Ramanujan expansion (`n ≤ 200`) |
| Lemmas 5.1, 5.2, Theorem 5.3 | Digit-class counts, master-remainder bounds, and the Engel, Pierce, continued-fraction and Lüroth laws for `3 ≤ b ≤ 40` |
| Theorem 5.4 | Borwein condition for `2 ≤ b ≤ 16` |
| Propositions 5.5 and 5.6 | Universal $\mathcal{L}_b^{\mathcal{A}}$ Engel and Borwein certificates (semiprimes, $\mathrm{HCN}_{\ge 2}$, $\mathbb{Z}[1/10]$-irreducibles); HCN primorial radical collapse |

## Build and verify

Run these from the repository root.

```bash
# Certify every finite claim and check the manifest digest (a few seconds)
PYTHONPATH=src python3 papers/radical-copeland-erdos-embeddings/verify_radical_ce.py

# Regenerate the manifest after an intentional change, then update the digest below
PYTHONPATH=src python3 papers/radical-copeland-erdos-embeddings/verify_radical_ce.py --write-manifest

# Compile the PDF (0 overfull boxes, 0 undefined references)
(cd papers/radical-copeland-erdos-embeddings && latexmk -pdf -halt-on-error -interaction=nonstopmode radical-copeland-erdos-embeddings.tex)

# Check the bibliography offline
python3 scripts/bibcheck.py --offline --strict-no-id
```

## Artifact checksum

- `paper15_certificates.json`, SHA-256: `c8261a0062f42ef6bccce31bdab2c899cbefd88a76326a42de70a6c0245ab17e`
