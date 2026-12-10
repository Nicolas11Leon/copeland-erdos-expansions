# Paper 2 (Version 1.1.0)

`luroth-mbonacci-concatenations.tex` is the camera-ready source of the second paper,
building on Paper 1 (`../paper/expansions-copeland-erdos.pdf`, `doi:10.5281/zenodo.24693622`)
and `ceexp v1.7.0`.

It establishes:
1. The **General Lüroth Left/Right Perturbation Theorem** (finite rationals, fixed points, and arbitrary $q$-cycles) with closed-form Champernowne approximants $R_{b,k}$ (Eq. 1) matching all nine certified $C_b$ anomalies with zero integer error, contrasted with the 59-base $\mathrm{CE}_b$ i.i.d. Lüroth–Khinchin baseline.
2. The **Complete $m$-bonacci Pierce Remainder-Chain Theorem** for all $m \ge 3$ and all $b \ge m$.
3. The **Unified Formal Laurent Theory in $\mathbb{Q}((t))$ across Pierce, Engel, and Lüroth**:
   - Per-branch **Quasipolynomial–Jump/Run Dichotomy** for Pierce and Engel (proving universal quasipolynomiality of both $b_k(\mathrm{CE}_b)$ and $a_k^{\mathrm{Eng}}(\mathrm{CE}_b)$ for every fixed $k \ge 1$).
   - **Lüroth Order-$0$ Collapse & Exact Initial Run Theorem for $\mathrm{CE}_b$**: proving for every even $b \ge 8$ (sharp) and every odd $b \ge 9$ (sharp) the exact logarithmic run lengths $\lfloor \log_2((b-3)/3) \rfloor$ and $\lfloor \log_2((b-4)/5) \rfloor$.
4. **Universal 9-prime polynomial-interval certificates** proving sharp closed-form Pierce thresholds for $\mathrm{CE}_b$ ($6 \mid b, b \ge 30$; $b \equiv 3 \pmod 6, b \ge 81$; $b \equiv 5 \pmod 6, b \ge 245$).

Build (pdfLaTeX):

```bash
cd paper2 && pdflatex luroth-mbonacci-concatenations.tex && pdflatex luroth-mbonacci-concatenations.tex
```

Verify (independent exact-arithmetic checks of the theorems above; runs `tests/test_paper2_theorems.py` under the active backend and again under `ceexp._backend.force_stdlib()`, exits non-zero on any failure; about 25 s in total, 12 s per backend pass):

```bash
PYTHONPATH=src python3 paper2/verify_paper2.py
```
