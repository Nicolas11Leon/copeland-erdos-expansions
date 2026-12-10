# Paper 11 — Transcendence, Irrationality Measures, and Giant Partial Quotients of Multiplicative Fibonacci Concatenations

`multiplicative-fibonacci-concatenations.tex` is the source manuscript for Paper 11, built and verified against **`ceexp v1.7.0`** (`ceexp.certify_rational_interval`, `verify_certificate`).

## Objective

This manuscript develops a complete three-tier Diophantine theory for base-$b$ concatenations of multiplicative Fibonacci sequences $x_b(m_1, m_2) = \sum_{k=1}^{\infty} m_k b^{-S_k}$ governed by the denominator-growth constant $c_D(m_1, m_2; b) \in [\phi^{-1}, 1]$:

1. **Unified telescoping & exact reduced denominators:** Four- and five-term rational collapse identities for $R_n = P_n/Q_n$, an exact prime-by-prime reduced denominator factorization with effective threshold $N_0(m_1, m_2, b)$, and unconditional irrationality whenever $m_1, m_2$ are not both integer powers of $b$.
2. **Ridout vs. Roth transcendence & five-regime classification:** Unconditional transcendence via Ridout's theorem whenever $\gcd(m_1 m_2, b) > 1$, versus Roth transcendence ($\mu(x_b) \ge \frac{3}{\sqrt{5}\, c_D} > 2$) and giant continued-fraction partial quotients when $c_D < \frac{3}{2\sqrt{5}}$, partitioned exhaustively across five regimes:
   - Regime (1): Optimal partial cancellation ($c_D = \phi^{-1}$, including asymmetric powers $b = 12, 90, 180$);
   - Regime (2): $q$-extinct single-prime extinction (archetype $x_{60}(2, 3)$);
   - Regime (3): Double-prime extinction ($x_{3006}(2, 3)$, $x_{4518}(2, 3)$);
   - Regime (4): Single-prime-dividing-$b$ threshold $m_2 > m_1^{3\phi - 1}$ and decimal $2$-vs-$5$ asymmetry;
   - Regime (5): Mirror $p$-extinct single-prime extinction (archetype $x_{666}(2, 3)$, $43$ bases $18M$ and $994$ bases $54M$).
3. **Secondary convergents & certified continued fractions:** Complementary steps ($\delta_n = -1, \delta_{n-1} = 0$, including $R_{18} = p_{862}/q_{862}$ followed by the $72$-digit $a_{863}$ of $x_{60}(2, 3)$), $10$-term nested mediants $R_n^*$ and shifted cousins $R_n^{\dagger}$, and signed mediants, accounting exactly for every partial quotient $> 10^3$ at $K = 17$ ($861$ terms) and every partial quotient $> 10^4$ at $K = 20$ ($4{,}941$ terms, up to $348$-digit $a_{3665}$) in $x_{60}(2, 3)$, plus $K = 19$ in mirror $x_{666}(2, 3)$.

## Verification & Build Commands

Run the full verification suite (pure Python stdlib exact oracle + `ceexp v1.7.0` dual-backend cross-check across 17 certificates / 14 constants under default and `force_stdlib()`, runtime about $6.8\,\mathrm{s}$, under $8\,\mathrm{s}$):

```bash
PYTHONPATH=src python3 papers/multiplicative-fibonacci-concatenations/verify_mult_fib.py
```

Regenerate `paper11_certificates.json`:

```bash
PYTHONPATH=src python3 papers/multiplicative-fibonacci-concatenations/verify_mult_fib.py --write-manifest
```

Compile the LaTeX manuscript (0 errors, 0 Overfull boxes, 0 undefined references):

```bash
cd papers/multiplicative-fibonacci-concatenations
latexmk -pdf -halt-on-error -interaction=nonstopmode multiplicative-fibonacci-concatenations.tex
latexmk -c
```

Verify bibliography DOIs:

```bash
python3 scripts/bibcheck.py --online papers/multiplicative-fibonacci-concatenations/multiplicative-fibonacci-concatenations.tex
```

## Artifact Digests

- `ceexp` version: `1.7.0`
- `paper11_certificates.json` SHA-256: `bf6eec8e18a04e02b7c41c90c31a1d37a85a2211acf0754cf61aee27700a0f93`
- Compiled `multiplicative-fibonacci-concatenations.pdf` (23 pages): build artifact (not committed; hash depends on TeX distribution)
