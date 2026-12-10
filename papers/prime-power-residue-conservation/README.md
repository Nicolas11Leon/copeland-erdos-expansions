# Paper 12 — Prime-Power Residue Invariance, Vandermonde Conservation Laws, and One-Dimensional Matrix Fermat Quotients

Aligned with `ceexp v1.7.0`.

## Objective

`prime-power-residue-conservation.tex` develops the algebraic and $p$-adic theory of normalized modular power-residue operators on prime powers, powerful/Achilles moduli, mixed $p^2 q$ vs. $p^2 q^2$ moduli, and $2 \times 2$ companion matrices in $\mathrm{GL}_2(\mathbb{Z}/p^2\mathbb{Z})$:

1. **Strengthened Prime-Power Invariance:** Proves $b^{p^{kr}} \equiv b^{p^r} \pmod{p^{r+1}}$ unconditionally and determines the exact $k$-independent valuation $v_p(b^{p^{kr}} - b^{p^r})$ across $p \mid b$, odd $p \nmid b$, and $p = 2$.
2. **Half-Exponent Parity Dichotomy:** Proves $b^{(p^r-1)/2} \equiv (\frac{b}{p})^r \pmod p$ with exact $\bmod\,p^2$ and $\bmod\,p^3$ expansions explaining the abrupt phase transition at $r = 2$, alongside empirical `[emp]` Kolmogorov--Smirnov uniformity diagnostics using the Stephens (1970) finite-sample modification.
3. **Universal Vandermonde Conservation & Wieferich Characterization:** Proves a universal $\bmod\,p^m$ conservation theorem valid for all odd $p \nmid b$ (including $p \le m$) with exact Wieferich valuation amplification $v_0 + m\,\omega_p(b)$ and a one-to-one operator characterization of order-$r$ Wieferich primes.
4. **Radical CRT Criterion & $p^2 q$ vs. $p^2 q^2$ Collapse:** Proves $N_b^{[k]}(n) = N_b(n) \iff \forall p \mid n\ (p \nmid b),\ \mathrm{ord}_p(b) \mid n(n^{k-1}-1)$, refutes powerful/Achilles extensions (minimal counterexample $392 = 2^3 \cdot 7^2$ for $b \in \{2, 3, 5, 10\}$), characterizes the universal invariance set $\{n : \lambda(n) \mid n(n-1)\}$ as primes $\cup$ proper prime powers $\cup$ Carmichael numbers $\cup$ an infinite class (`6, 12, 18, 20, 21, 24, 28, 36, ...`), and contrasts $p^2 q$ collapse/banding against $p^2 q^2$ Fermat-quotient restoration.
5. **$\mathrm{GL}_2(\mathbb{Z}/p^2\mathbb{Z})$ Matrix Fermat--Lucas Quotients:** Proves the exact two-component decomposition of $Q_p(M_{P,Q})$ into its scalar Fermat-quotient part and traceless $\mathfrak{sl}_2(\mathbb{F}_p)$ component, rank-$0$/$2$ collapse for unimodular companions ($Q = \pm 1$), strengthened $M_{P,Q}^{p^{2k}} \equiv M_{P,Q}^{p^2} \pmod{p^3}$ invariance with $\bmod\,p^4$ Lucas--Wieferich / Wall--Sun--Sun characterization, and binary Lucas-ladder acceleration.

## Build and Verification Commands

Compile the manuscript (requires `latexmk` and TeX Live / TinyTeX; must yield 0 Overfull boxes and 0 undefined references):

```bash
cd papers/prime-power-residue-conservation
PATH="$HOME/.local/bin:$PATH" latexmk -pdf -halt-on-error -interaction=nonstopmode prime-power-residue-conservation.tex
```

Run the pure-Python stdlib verification oracle (verifies all theorems, counterexamples, $M_{3,-2}$ at $p = 83$ with $83^2 \mid U_{82}$, the $\{n : \lambda(n) \mid n(n-1)\}$ sequence, and every row/SHA-256 in `paper12_tables_manifest.json`):

```bash
PYTHONPATH=src python3 papers/prime-power-residue-conservation/verify_prime_power_residues.py
# Optional Lucas-vs-mat2 wall-clock benchmark and 10^7 class (iv) count:
PYTHONPATH=src python3 papers/prime-power-residue-conservation/verify_prime_power_residues.py --bench --extended
```

Verify bibliography DOIs and metadata online:

```bash
python3 scripts/bibcheck.py --online papers/prime-power-residue-conservation/prime-power-residue-conservation.tex
```

## Verification Metrics and Digests

- **Environment:** `ceexp v1.7.0` (verification script is 100% pure Python 3 stdlib, zero external dependencies).
- **Verifier runtime:** about 3s (under 5s, exit code 0; `--bench` adds ~5s, `--extended` adds ~9.5s).
- **Compiled PDF (`prime-power-residue-conservation.pdf`, 21 pp., untracked build artifact):**
  build artifact (not committed; hash depends on TeX distribution)
- **Table manifest (`paper12_tables_manifest.json`):**
  `file sha256: 91281791c0969df2e14510fbaa9982860f23e4d4633fdcf8abebda003e388281`
  `tables canonical sha256: 240086fefa7a9ffd7abce41875670e01b8f1e787bee47f30d834adf84a3ba136`
- **Search manifest (`paper12_search_manifest.json`):**
  `file sha256: f5b36009df14686d3997a8c2bb920cbf25b5f6173fc8e562b3c49e5df8c5a19a`
  `searches canonical sha256: 6c94f879e30a7e9d6fc4b420b6513fa871cbdecf03dcd5387725ace848bac906`
