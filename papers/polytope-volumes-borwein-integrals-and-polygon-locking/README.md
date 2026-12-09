# Polytope Volumes of $\mathbb{F}_2$-Subspace Corner Laws, Exact Arithmetic Borwein Integrals, Geometric Anti-Randomness Invariants, and Eternal Polygon Phase-Locking

Manuscript source (`polytope-volumes-borwein-integrals-and-polygon-locking.tex`) and independent pure-Python verification suite (`verify_geom_borwein.py`, `antirandom_table.py`) built on **`ceexp v1.7.0`** (`doi:10.5281/zenodo.24693622`).

## Objective

1. **Cut-Polytope & $\mathbb{F}_2$-Subspace Volumes:** Establish exact Euclidean volumes of limiting Legendre polytopes $\mathcal{P}(\mathbf{b}) = \operatorname{conv}(C(\mathbf{b}))$: demihypercubes $h\gamma_s = \mathrm{CUT}(C_s)$ with volume $1 - 2^{s-1}/s!$ ($s \ge 3$) and hub-joins $\mathrm{CUT}(K_{1,1,k})$ with volume $k!/(2k+1)!!$ under $\mathbb{F}_2$-linear independence in $\mathbb{Q}^\times/(\mathbb{Q}^\times)^2$ (with sharpness counterexample $(6, 10, 15)$).
2. **Exact Arithmetic Borwein Integrals:** Compute exact rational breakdown deficits on primes ($1/21600$), odd primes ($p=29$, $70/82$-digit deficit), semiprimes ($s_{13}=35$, $73/92$-digit deficit), $3$-almost primes ($a_{96}^{(3)}=402$), and multiplicative Fibonacci ($1/31104$), alongside six eternal non-breaking families including the exact Goldbach--Euler Achilles sum ($0.069132068415814338\ldots$), unified with $h\gamma_s$ via $L^1$ corner-simplex slicing.
3. **Geometric Anti-Randomness & Weyl Carry Laws:** Unify disk volume ($V_{\mathrm{disk}}/\pi = \mathbb{E}_N^{\mathrm{tr}}[X^2] - \frac{1}{6}\mathrm{MSSD}_N$) with von Neumann's MSSD ratio, Levene--Wolfowitz descent correlations, and Holte--Diaconis--Fulman carries; prove exact Weyl carry/disk laws for $\{k\alpha\}$ and stealth-order $\{k^2\alpha\}$; and quantify the Lemke Oliver--Soundararajan consecutive-prime bias in $N_2^{(1/2)}(p)$.
4. **Eternal Finite-Slip Polygon Locking:** Prove exact eternal Model~A slip counts ($2$ on odd primes, $3$ on $\mathbb{Z}_{\ge 3}$, $1$ on semiprimes and squares) with closed-form zeta series and $\ge 186$-digit (half-width $\le 6.9 \times 10^{-187}$) `ceexp` continued-fraction / L\"uroth certificates.

## Compile & Verify Commands

Run from the repository root:

```bash
# 1. Regenerate anti-randomness CSV (100% pure Python stdlib, ~1.5s)
python3 papers/polytope-volumes-borwein-integrals-and-polygon-locking/antirandom_table.py

# 2. Run full 6-part verification suite + ceexp dual-backend cross-check (~4.3s)
PYTHONPATH=src python3 papers/polytope-volumes-borwein-integrals-and-polygon-locking/verify_geom_borwein.py

# 3. Compile manuscript (0 Overfull boxes, 0 undefined refs/cites)
(cd papers/polytope-volumes-borwein-integrals-and-polygon-locking && \
 latexmk -pdf -halt-on-error -interaction=nonstopmode polytope-volumes-borwein-integrals-and-polygon-locking.tex)

# 4. Verify bibliography offline and online
python3 scripts/bibcheck.py --online \
  papers/polytope-volumes-borwein-integrals-and-polygon-locking/polytope-volumes-borwein-integrals-and-polygon-locking.tex
```

## Artifact Checksums (SHA-256)

| Artifact | Description | SHA-256 |
|---|---|---|
| `polytope-volumes-borwein-integrals-and-polygon-locking.pdf` | Compiled 14-page manuscript (0 Overfull) | `b1cf40bdfbb43100ae5bf49669606dcb22bbe94e71c3ccfb9d8fe0df5a8ca5ef` |
| `paper14_antirandom_table.csv` | Deterministic `tab:antirandom` dataset (12 rows) | `b1cf40bdfbb43100ae5bf49669606dcb22bbe94e71c3ccfb9d8fe0df5a8ca5ef` |
| `paper14_certificates.json` | 20 `ceexp v1.7.0` `strict_maximal=True` certificates across 12 entries | `b1cf40bdfbb43100ae5bf49669606dcb22bbe94e71c3ccfb9d8fe0df5a8ca5ef` |
