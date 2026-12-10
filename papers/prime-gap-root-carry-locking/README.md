# Paper 13 — Prime-Gap Root Carry-Locking and Square-Freezing Dichotomies

`prime-gap-root-carry-locking.tex` is the source manuscript for Paper 13, built and verified against **`ceexp v1.8.0`** (`ceexp.algebraic`, `ceexp.certify_rational_interval`, `verify_certificate`).

## Objective

This manuscript analyzes two opposite boundary-collapse regimes in coupled square-root remainder chains (additive Model~A and expanding base-$b$ Model~B):

1. **Upper-boundary carry phase-locking ($x_k \to 1^-$) on consecutive prime products $\sqrt{p_k p_{k+1}}$:**
   - Exact rationalizations, sharp thresholds for $\lfloor \sqrt{ab} \rfloor = m - 1$ and $a_1 = 1$, and closed-form $a_2 = \lceil 2m/h^2 \rceil - 2$.
   - Twin-prime exclusivity of the negative Richaud--Degert condition $h^2 \mid 2(p+h)$ ($\sqrt{p(p+2)} = [p; \overline{1, 2p}]$) and a universal period-$6$ continued-fraction law for cousin primes $\sqrt{p(p+4)}$.
   - Elementary telescoping phase-slip identity $Z(N) = \lceil \sum_{k=1}^N \varepsilon_k \rceil$ (with Besicovitch non-integrality $\sum_{k=1}^N \varepsilon_k \notin \Q$), unconditional $100\%$ carry locking $\bar{c}_N \to 1$, and unconditional lower bound $Z(N) \ge (\frac{1}{16} - o(1))(\log p_N)^2$, casting $Z(N)$ as a gap-free observable of $W_2(N)$.
   - Model~B base-$b$ shift and $1$D-equidistribution consequences, contrasted with triple consecutive prime products $\sqrt{p_k p_{k+1} p_{k+2}}$.
2. **Lower-boundary square-freezing ($x_k = 0$) on powerful numbers vs.\ equidistribution recovery on Achilles numbers:**
   - Unconditional mixed limiting law $\delta_\square \delta_0 + (1 - \delta_\square)\lambda_{[0,1)}$ ($\delta_\square = \zeta(3)/\zeta(3/2)$) on powerful numbers vs.\ uniform distribution modulo~$1$ on Achilles numbers, yielding Model~A carry limits $\frac{1-\delta_\square}{2}$ vs.\ $\frac{1}{2}$ ($O(N^{-1/3})$ convergence via Bateman--Grosswald).
   - Maximum consecutive-square run length~$3$ (via $2\sqrt{2} < 3$), exact $(h+1)$-tuple square densities via Besicovitch--Weyl, and the `[Probabilistic Freeze-Bridge Model]` autocorrelation cutoffs (lag~$4$ for remainders, lag~$5$ for carries).

## Verification & Build Commands

Run the full verification suite and validate `paper13_certificates.json`, all LaTeX tables/figures, and `README.md` checksums (pure Python stdlib exact arithmetic + `ceexp v1.8.0`, verified under both default and `force_stdlib()` backends, runtime about $3\,\mathrm{s}$, under $5\,\mathrm{s}$):

```bash
PYTHONPATH=src python3 papers/prime-gap-root-carry-locking/verify_root_carry_locking.py
```

Recompute the extended $N = 10^8$ segmented-sieve phase-slip and second-moment census (`eq:Z-exact`, Table `tab:phase-slip-ext`) from scratch, including the dyadic integer enclosures ($S = 2^{33}$) that certify $Z(N)$ at $N = 10^5, 10^6, 10^7, 10^8$; the default run rechecks those enclosures and recomputes the $N = 10^5$ numerators (pass `--write-certs` to refresh `paper13_certificates.json`):

```bash
PYTHONPATH=src python3 papers/prime-gap-root-carry-locking/verify_root_carry_locking.py --extended
```

Compile the LaTeX manuscript (0 errors, 0 Overfull boxes, 0 Underfull boxes, 0 undefined references):

```bash
cd papers/prime-gap-root-carry-locking
latexmk -pdf -halt-on-error -interaction=nonstopmode prime-gap-root-carry-locking.tex
latexmk -c
```

Verify bibliography DOIs:

```bash
python3 scripts/bibcheck.py --online papers/prime-gap-root-carry-locking/prime-gap-root-carry-locking.tex
```

## Artifact Digests

- `ceexp` version: `1.8.0`

| Artifact | Description | SHA-256 |
|---|---|---|
| `prime-gap-root-carry-locking.pdf` | Compiled 21-page manuscript (0 Overfull, 0 Underfull) | build artifact (not committed; hash depends on TeX distribution) |
| `paper13_certificates.json` | Algebraic, Euler--Maclaurin zeta, table hashes, and $10^8$ census manifest | `fc4f2416a7f5c473939a8bd8dcffc5b0082db149e06ede0c41313871882dc044` |
