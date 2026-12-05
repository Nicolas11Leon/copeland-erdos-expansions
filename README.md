# Expansions and residues of the Copeland–Erdős constant (`ceexp`)

[![CI](https://github.com/Nicolas11Leon/copeland-erdos-expansions/actions/workflows/ci.yml/badge.svg)](https://github.com/Nicolas11Leon/copeland-erdos-expansions/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/ceexp.svg)](https://pypi.org/project/ceexp/)
[![Python](https://img.shields.io/pypi/pyversions/ceexp.svg)](https://pypi.org/project/ceexp/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24693622.svg)](https://doi.org/10.5281/zenodo.24693622)

Interval-certified computations, proofs, and precision-failure benchmarks on classical unit-fraction
expansions (**Engel, Pierce, Lüroth, greedy Egyptian, and continued fractions**) of the
**Copeland–Erdős constant** `C = 0.235711131719232931374143…` (OEIS [A033308](https://oeis.org/A033308))
and base-$b$ concatenation constants (Champernowne, $k$-Fibonacci / Pell, geometric powers,
Jacobsthal, and Chebyshev).

**Author:** Nicolás León Parra · **Version:** v1.4.8 · **Code:** MIT · **Text and data:** CC BY 4.0

## Quickstart

```bash
pip install ceexp               # zero required dependencies (Python 3.11+)
pip install "ceexp[fast]"       # recommended for large N: optional gmpy2 acceleration (up to 8x faster)
pip install "ceexp[benchmark]"  # optional mpmath comparison
```

```bash
ceexp certify --expansion engel --digits 10000 --limit 10
ceexp certify --expansion luroth --digits-file my_constant.txt
ceexp verify --bfile data/b_engel_copeland_erdos_1000.txt --expansion engel --digits 10000  # quick check (certifies 224/1,000; use --digits 250000 for all 1,000)
ceexp bench 50000                                                            # writes ./precision_benchmark.json
ceexp bench 50000 --output experiments/results/precision_benchmark.json      # regenerate tracked paper benchmark
ceexp order 10 100000000000031
```

```python
from ceexp import copeland_erdos_digits, certified_interval, certify_expansion, engel, verify_certificate

digits = copeland_erdos_digits(20000)
terms = certified_interval(engel, digits)   # proved terms (exact interval certificate)
print(len(terms), terms[:10])               # 311 [5, 6, 15, 15, 20, 360, 644, 807, 1508, 3651]

cert = certify_expansion("engel", digits)   # exportable JSON certificate with SHA-256 digests
assert verify_certificate(cert).ok
```

To run the full test suite from a local clone (`165` unit tests, standard library only):

```bash
git clone https://github.com/Nicolas11Leon/copeland-erdos-expansions.git
cd copeland-erdos-expansions
PYTHONPATH=src python3 -W error::DeprecationWarning:ceexp -m unittest discover -s tests -v
```

See [docs/api.md](docs/api.md) for the full Python API reference and [docs/adrs/](docs/adrs/) for Architecture Decision Records (including the `feat/* -> qa -> main` Gitflow, cross-discovery QA integration gate, and CI research-verification workflow).

## What is in this repository

| Object | Definition | Status |
| :--- | :--- | :--- |
| Engel expansion of `C` | `C = 1/a₁ + 1/(a₁a₂) + 1/(a₁a₂a₃) + …` | 2,136 proved terms; not in the OEIS |
| Pierce expansion of `C` | `C = 1/b₁ − 1/(b₁b₂) + 1/(b₁b₂b₃) − …` | 2,155 proved terms; not in the OEIS |
| Greedy Egyptian-fraction expansion of `C` | `C = 1/g₁ + 1/g₂ + …`, `gₖ = ⌈1/xₖ⌉` | 20 proved terms (the last has 411,255 digits); not in the OEIS |
| Pierce & Engel perturbation theorems | Dual three-regime classification across base-$b$ concatenations | Proved with sharp thresholds (`tests/test_theorems_v04..v09.py`) |
| Block-wise unit-fraction expansion | One unit fraction per block of digits of `C`, with debt/signed/no carry | 4 block rules × 3 carry modes × several bases |
| Prime-concatenation residue | `r(n) = 10^d(n) mod pₙ`, `d(n)` = digits of the first `n` primes ([A068670](https://oeis.org/A068670)) | Structure proved; tested with TestU01, PractRand, and NIST STS |

In the author's working notes the block-wise expansion is called the *Nico León series* and the residue the *Nicolian residue*.
The two families are linked: `r(n)` is exactly the rounding error of the block-wise expansion without carry.

## Main results

1. **Three proven Pierce–Engel growth regimes for base-$b$ concatenation constants.**
   Building on two general *if and only if* perturbation theorems — for Pierce (Part 1 restating Shallit's 1986 cylinder lemma; Part 2 covering opposite-sign perturbations) and for Engel left-perturbations (exact constant run length $R = \lfloor -\ln(Q_m \delta) / \ln(a_m + 1) \rfloor$) — the paper proves a complete dual classification:
   - **Polynomial with rational approximant** (Champernowne $C_b$): super-exponential Pierce jump $b_4(C_b) = \Theta(b^{b-6})$ ($b \ge 8$) and linear Engel constant run of exact length $b - 3$ ($b \ge 5$).
   - **Exponential linear recurrences** (geometric powers $G_b^{(c)}$, Jacobsthal $J_b$ sharp $b \ge 12$ in both Pierce and Engel, Chebyshev $T_b^{(k)}$ for $k \ge 3$, and the **complete $k$-Fibonacci / metallic-mean family** $F_b^{(k)}$ for **all $k \ge 1$ and all sufficiently large bases $b$**): super-polynomial Pierce jump $b^{\log_\alpha b + O(1)}$ (with universal remainder-chain parity switch) and logarithmic Engel constant run $R = \Theta(\log_\alpha b)$.
   - **Non-rational arithmetic** (Copeland–Erdős $\mathrm{CE}_b$): polynomial Pierce growth ($b_4 = \Theta(b^2)$) across even and odd bases, and no constant Engel run from $a_1$ or $a_2$ ($a_1(\mathrm{CE}_b) < a_2(\mathrm{CE}_b) < a_3(\mathrm{CE}_b)$ for all $b \ge 7$, sharp at $b = 6$ where $\mathrm{CE}_6 = \langle 3, 4, 4, \dots \rangle$).
2. **Interval-certified expansions and precision-failure benchmark.**
   Every published term is proved by outward-rounded exact interval arithmetic (`ceexp.certified_interval`), independently validated against **eight** OEIS reference sequences (Engel of $\pi$ [A006784](https://oeis.org/A006784) and $\sqrt{2}$ [A028254](https://oeis.org/A028254), Pierce of $\sqrt{2} - 1$ [A006275](https://oeis.org/A006275), Lüroth of $e - 2$ [A262597](https://oeis.org/A262597), greedy Egyptian of Catalan's constant [A118323](https://oeis.org/A118323), continued fraction of `C` [A030168](https://oeis.org/A030168), digits [A033308](https://oeis.org/A033308), and `d(n)` [A068670](https://oeis.org/A068670)). `ceexp.benchmark` quantifies silent divergence of `float64`, fixed `Decimal`, and uncertified truncation.
3. **Algebraic structure of the residue and statistical blind spots.**
   Proved: `r(n) ≠ 0` for `pₙ ≠ 2, 5`; `r(n) ∈ ⟨10⟩ ⊂ (ℤ/pₙℤ)×`; quadratic character `(10/pₙ)^d(n)`; constant parity of `d(n)` on even-digit prime blocks; `r(n) = 1` iff `ord_{pₙ}(10) | d(n)`. On NIST STS, the base-10 residue gives `2` of `188` marginal results (`95/100`) on the first range and `0` of `188` on a disjoint range, while its all-quadratic-residue base-9 variant gives `0` of `188`, serving as proved negative controls for black-box randomness suites.
4. **Paper 2: Unified formal Laurent theory across Pierce, Engel & Lüroth, and `ceexp.laurent`.**
   Proves the General Lüroth Perturbation Theorem (finite rationals and arbitrary $q$-cycles, predicting all 9 certified Champernowne anomalies with 0 error, including `5,046` twos in $C_9$ and `127` repeats of `[2, 9]` in $C_{12}$), the Complete $m$-bonacci Pierce Remainder-Chain Theorem ($m \ge 3, b \ge m$), the per-branch **Quasipolynomial–Jump/Run Dichotomy** in $\mathbb{Q}((t))$ for Pierce and Engel (proving universal quasipolynomiality of $\mathrm{CE}_b$ for every fixed $k \ge 1$), and **Lüroth Order-$0$ Collapse** on $\mathrm{CE}_b$ (exact initial run of $\lfloor \log_2((b-3)/3) \rfloor$ twos for all even $b \ge 8$ and $\lfloor \log_2((b-4)/5) \rfloor$ for all odd $b \ge 9$, sharp). Implemented symbolically in `ceexp.laurent`.

5. **Paper 3: Doubly-exponential Lüroth traps, Pierce reflection, and formal Laurent duality (`paper3/`).**
   Proves the invariant Lüroth trap manifold $y(u)$ ($T_L^3(y(u)) = y(2u^2 - 1)$, digits $(2, 2, 2u^2)$), the exact $2$-adic direct-entry criterion $m = 2^r + 1$ and no-late-entry obstruction for $x_m = \sqrt{m^2 - 1} - (m - 1)$, the complete piecewise Pierce reflection involution $x \leftrightarrow 1 - x$ on $(0, 1)$, and the formal $t \mapsto -t$ / Wick-rotated $t \mapsto it$ duality and obstruction family $f_h(t) = t + t^3/(1 + h t^4)$ (`paper3/verify_paper3.py`).
6. **Paper 4: Fermat–CRT residue identities, autocorrelation dichotomy, and $\mathcal{P}_b$-adic extinction (`paper4/`).**
   Proves exact Fermat–CRT residue representations, zero-density $\rho_b(k) = 1/\varphi(d_b(k))$ and cofactor bias, the punctuated Bernoulli autocorrelation dichotomy on $L_n = \operatorname{lcm}(1, \dots, n)$ with rigorous certified enclosure $\rho_1(2) \in (0.674613235, 0.674613236)$, and $\mathcal{P}_b$-adic ratchet collapse and finite-prefix extinction (`paper4/verify_paper4.py`).

Full statements, proofs, and limitations: [`paper/expansions-copeland-erdos.pdf`](paper/expansions-copeland-erdos.pdf) (Paper 1), [`paper2/luroth-mbonacci-concatenations.pdf`](paper2/luroth-mbonacci-concatenations.pdf) (Paper 2), [`paper3/luroth-traps-laurent-duality.tex`](paper3/luroth-traps-laurent-duality.tex) (Paper 3), [`paper4/residues-resonances-extinction.tex`](paper4/residues-resonances-extinction.tex) (Paper 4), and [`paper/paper.md`](paper/paper.md) (JOSS software manuscript).

## Repository layout

```text
src/ceexp/        expansions, exportable certificates (ceexp.certificate), formal Laurent engine (ceexp.laurent),
                  block-wise series, residues, verifier, benchmark, CLI
tests/            165 unit tests (OEIS references, cross-discovery Paper 3/4/5 QA, formal Laurent engine, Paper 1 & 2, CLI)
benchmarks/       1M/10M-digit profiling, memory stress benchmarks, and wheel end-to-end hash parity checks
data/             b-files in OEIS format ("n a(n)") for certified sequences
experiments/      scripts and raw logs behind the paper tables and figures
paper/            Paper 1 (LaTeX + PDF) and JOSS manuscript (paper.md + reproduce_joss_table.py)
paper2/           Paper 2 (Version 1.0.17: Formal Laurent Dichotomies, Lüroth & m-bonacci)
paper3/           Paper 3 (Lüroth traps, Pierce reflection, Laurent duality) + verify_paper3.py
paper4/           Paper 4 (Fermat–CRT residues, resonances, P_b-adic extinction) + verify_paper4.py
docs/             API reference, Architecture Decision Records (docs/adrs/), taxonomy of variants, and notes
```

## Development & `qa` branch workflow

Development follows a two-permanent-branch Gitflow (`feat/* -> qa -> main`, see [ADR-0001](docs/adrs/0001-gitflow-qa-main-y-discovery-prs.md)):
- Feature and research branches merge via PR into `qa`, where CI runs stdlib (`3.11`–`3.13`, coverage $\ge 88\%$), `gmpy2`/`mpmath` parity, `ruff`, strict `mypy`, wheel/sdist checks, cross-discovery integration tests, and the `verify-research` gate (`paper3/verify_paper3.py`, `paper4/verify_paper4.py`, `paper/reproduce_joss_table.py --verify`).
- Only audited, verified `qa` states are promoted via PR to `main` for tagged releases, PyPI Trusted Publishing, and Zenodo archival.

The statistical experiments in `experiments/` additionally use NumPy and SciPy; third-party randomness test suites are not redistributed (see `experiments/README.md`).

## How to cite

Every release is archived on Zenodo with its own version DOI, and PyPI releases are published automatically with verified provenance attestations.

- **Concept DOI (always resolves to the latest release):** [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24693622.svg)](https://doi.org/10.5281/zenodo.24693622)

See [`CITATION.cff`](CITATION.cff) for structured citation metadata.

## Resumen en español

Cálculos certificados por intervalos, demostraciones y benchmarks reproducibles sobre expansiones en fracciones unitarias (**Engel, Pierce, Lüroth, egipcia voraz y fracciones continuas**) de la constante de **Copeland–Erdős** (`C = 0.23571113…`) y constantes de concatenación en base $b$. Incluye la clasificación dual demostrada en tres regímenes de crecimiento para **Pierce y Engel** (Champernowne con salto súper-exponencial y racha lineal, recurrencias exponenciales $k$-Fibonacci / Pell con alternancia de paridad / potencias / Jacobsthal / Chebyshev con salto súper-polinomial y racha logarítmica, y Copeland–Erdős puramente polinomial y sin racha inicial), certificación recursiva por bloques afines, la serie por bloques con arrastre de deuda y el residuo modular `10^d(n) mod pₙ`.
