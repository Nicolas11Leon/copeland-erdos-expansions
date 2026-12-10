# Paper 10: Universal Modulo-$2^k$ Expansions of $k$-Almost Prime Concatenation Constants and Non-Monotonic LCM Extinction

## Objective

Unifies the base-$b$ concatenation constants $\mathrm{AP}_b^{(k)}$ of the $k$-almost primes $\mathcal{A}^{(k)} = \{n \ge 2 : \Omega(n) = k\}$ with the running least common multiple $L_n^{(k)} = \operatorname{lcm}(a_1^{(k)}, \dots, a_n^{(k)})$ and its modular overflow dynamics $b^n \bmod L_n^{(k)}$:

1. **Universal Prefix & Modulo-$2^k$ Laws:** Proves $(a_1^{(k)}, \dots, a_4^{(k)}) = (2^k, 3\cdot 2^{k-1}, 9\cdot 2^{k-2}, 5\cdot 2^{k-1})$ for all $k \ge 2$, yielding exact $\bmod\, 2^k$ closed forms across Pierce, Engel, Lüroth, and regular continued fractions ($b > 5\cdot 2^{k-1}$) plus universal depth-$3$ special branches.
2. **Floor–Ceiling Cascade Bifurcation:** Explains why $\mathrm{SE}_b = \mathrm{AP}_b^{(2)}$ exhibits Pierce quadratic escape ($b_4 = 2b + 28$ sharply at $b \ge 466$, $b_5 \sim b^2/224$) versus Engel linear persistence ($a_5 = 2b + 37$ sharply at $b \ge 521$, $a_6 = 2b + 1049$ sharply at $b \ge B^* = 544{,}477$, $a_7 = 2b + 1{,}088{,}965$ sharply at $b \ge B^{**} = 592{,}916{,}394{,}097$, and $a_8 = 2b + 1{,}185{,}832{,}788{,}201$ sharply at $b \ge B_8 = 703{,}099{,}700{,}779{,}754{,}322{,}513{,}773$ with unconditional all-depth linear persistence), alongside $\bmod\, 12$/$\bmod\, 4$ Lüroth laws and universal $k \ge 3$ depth-$4$ bifurcation.
3. **Exact Valuation & Superlinear Extinction:** Establishes $v_p(L_n^{(k)}) = \#\{1 \le e \le k : p^e 2^{k-e} \le a_n^{(k)}\}$ and $\log L_n^{(k)} = \sum_{e=1}^k \vartheta((a_n^{(k)}/2^{k-e})^{1/e})$, collapsing the $2 < e < 3$ base dichotomy for all $k \ge 1$ with unconditional exact thresholds $N_{\mathrm{last}}^{(1)}(2..10)$ and $N_{\mathrm{last}}^{(2)}(2, 3, 4, 5, 6, 7, 10)$ (up to $N_{\mathrm{last}}^{(2)}(10) = 103{,}448$).
4. **Landau Trough & Three-Phase Non-Monotonicity:** Proves the Landau trough minimum $x_k^* = \exp(e^{k-1})$, $f_k^{\min} = \frac{(k-1)!}{(k-1)^{k-1}}(e/2)^{k-1} \to 0$, and unconditional extinction–reappearance–re-extinction for all $b \ge 2$ ($k \ge k_0(b)$) and in binary ($b = 2$) for all $k \ge 4$ (reappearing at $n = 6{,}100$ for $k = 4$ with $28$ finite oscillation intervals through $n = 7{,}453$ before continuous overflow at $n \ge 7{,}454$).

## Verification & Compilation

Run from repository root (`ceexp v1.7.0`):

```bash
# Independent pure-Python oracle + ceexp dual-backend differential cross-check (about 4 s)
PYTHONPATH=src python3 papers/almost-prime-expansions-and-lcm-extinction/verify_almost_primes.py

# Bibliography verification (offline strict & online Crossref/DataCite)
python3 scripts/bibcheck.py --offline --strict-no-id papers/almost-prime-expansions-and-lcm-extinction/almost-prime-expansions-and-lcm-extinction.tex
python3 scripts/bibcheck.py --online papers/almost-prime-expansions-and-lcm-extinction/almost-prime-expansions-and-lcm-extinction.tex

# LaTeX build (0 Overfull boxes, 0 undefined references)
cd papers/almost-prime-expansions-and-lcm-extinction
latexmk -pdf -halt-on-error -interaction=nonstopmode almost-prime-expansions-and-lcm-extinction.tex
latexmk -c
```

## Artifacts & Checksums (`ceexp v1.7.0`)

- **Verifier timing:** about `4 s` (8/8 suites passed, 0 failures; tested under `gmpy2` and `ceexp._backend.force_stdlib()`).
- **`paper10_certificates.json` (44 `strict_maximal=True` certificates + `cauchy_pole_enclosure`):**
  - SHA-256: `9d184421d75a0c63083d42c0ce4cab8692efa34c795305ea270cad5bebd3b193`
- **Compiled PDF (`almost-prime-expansions-and-lcm-extinction.pdf`; pagination depends on the TeX distribution):**
  - SHA-256: build artifact (not committed; hash depends on TeX distribution)
