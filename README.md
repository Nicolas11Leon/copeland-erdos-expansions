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

**Author:** Nicolás León Parra · **Version:** v0.8.0 · **Code:** MIT · **Text and data:** CC BY 4.0

## Quickstart

```bash
pip install ceexp               # zero required dependencies (Python 3.11+)
pip install "ceexp[fast]"       # optional gmpy2 acceleration
pip install "ceexp[benchmark]"  # optional mpmath comparison
```

```bash
ceexp certify --expansion engel --digits 10000 --limit 10
ceexp certify --expansion luroth --digits-file my_constant.txt
ceexp verify --bfile data/b_engel_copeland_erdos_1000.txt --expansion engel --digits 10000
ceexp bench 50000                                                            # writes ./precision_benchmark.json
ceexp bench 50000 --output experiments/results/precision_benchmark.json      # regenerate tracked paper benchmark
ceexp order 10 100000000000031
```

```python
from ceexp import copeland_erdos_digits, certified_interval, engel

digits = copeland_erdos_digits(20000)
terms = certified_interval(engel, digits)   # proved terms (exact interval certificate)
print(len(terms), terms[:10])               # 311 [5, 6, 15, 15, 20, 360, 644, 807, 1508, 3651]
```

To run the full test suite from a local clone (`81` unit tests, standard library only):

```bash
git clone https://github.com/Nicolas11Leon/copeland-erdos-expansions.git
cd copeland-erdos-expansions
PYTHONPATH=src python3 -W error::DeprecationWarning:ceexp -m unittest discover -s tests -v
```

See [docs/api.md](docs/api.md) for the full Python API reference.

## What is in this repository

| Object | Definition | Status |
| :--- | :--- | :--- |
| Engel expansion of `C` | `C = 1/a₁ + 1/(a₁a₂) + 1/(a₁a₂a₃) + …` | 2,136 proved terms; not in the OEIS |
| Pierce expansion of `C` | `C = 1/b₁ − 1/(b₁b₂) + 1/(b₁b₂b₃) − …` | 2,155 proved terms; not in the OEIS |
| Greedy Egyptian-fraction expansion of `C` | `C = 1/g₁ + 1/g₂ + …`, `gₖ = ⌈1/xₖ⌉` | 20 proved terms (the last has 411,255 digits); not in the OEIS |
| Pierce perturbation theorems | Three proven growth regimes across base-$b$ concatenations | Proved with 11 sharp base thresholds (`tests/test_theorems_v04..v07.py`) |
| Block-wise unit-fraction expansion | One unit fraction per block of digits of `C`, with debt/signed/no carry | 4 block rules × 3 carry modes × several bases |
| Prime-concatenation residue | `r(n) = 10^d(n) mod pₙ`, `d(n)` = digits of the first `n` primes ([A068670](https://oeis.org/A068670)) | Structure proved; tested with TestU01, PractRand, and NIST STS |

In the author's working notes the block-wise expansion is called the *Nico León series* and the residue the *Nicolian residue*.
The two families are linked: `r(n)` is exactly the rounding error of the block-wise expansion without carry.

## Main results

1. **Three proven Pierce growth regimes for base-$b$ concatenation constants.**
   Building on a two-sided *if and only if* rational-perturbation theorem (Part 1 restating Shallit's 1986 cylinder lemma; Part 2 covering opposite-sign perturbations), the paper proves:
   - **Polynomial with rational approximant** (Champernowne $C_b$, $b \ge 8$): super-exponential jump $b_4(C_b) = \Theta(b^{b-6})$ and unconditional Engel constant run of length $b - 3$ ($b \ge 5$).
   - **Exponential linear recurrences** (geometric powers $G_b^{(c)}$, Jacobsthal $J_b$ sharp $b \ge 12$, Chebyshev $T_b^{(k)}$ for $k \ge 3$, and the **complete $k$-Fibonacci / metallic-mean family** $F_b^{(k)}$ for **all $k \ge 1$ and all sufficiently large bases $b$**, classified via $g = \gcd(k, b^2 - 1)$ and the remainder chain $r_{j+1} = (D/g) \bmod r_j$): super-polynomial jump $b^{\log_\alpha b + O(1)}$, with a universal Part 1 / Part 2 parity switch governed by the parity of the chain length $m$ (including Pell odd $b \ge 987$ vs. even $b \ge 1182$, and sharp $b > u_9^{(k)}$ for $k \in \{2,\dots,6\}$ when $k \mid (b^2 - 1)$).
   - **Non-rational arithmetic** (Copeland–Erdős $\mathrm{CE}_b$): exact prefixes for even ($b_1 \dots b_4$ for $b \ge 18$; $b_5$ for $b \ge 44, 6 \nmid b$) and odd bases ($b_1, b_2$ for $b \ge 7$; $b_3$ across all three classes $\bmod 6$), growing only polynomially ($b_4 = \Theta(b^2)$).
2. **Interval-certified expansions and precision-failure benchmark.**
   Every published term is proved by outward-rounded exact interval arithmetic (`ceexp.certified_interval`), independently validated against **eight** OEIS reference sequences (Engel of $\pi$ [A006784](https://oeis.org/A006784) and $\sqrt{2}$ [A028254](https://oeis.org/A028254), Pierce of $\sqrt{2} - 1$ [A006275](https://oeis.org/A006275), Lüroth of $e - 2$ [A262597](https://oeis.org/A262597), greedy Egyptian of Catalan's constant [A118323](https://oeis.org/A118323), continued fraction of `C` [A030168](https://oeis.org/A030168), digits [A033308](https://oeis.org/A033308), and `d(n)` [A068670](https://oeis.org/A068670)). `ceexp.benchmark` quantifies silent divergence of `float64`, fixed `Decimal`, and uncertified truncation.
3. **Algebraic structure of the residue and statistical blind spots.**
   Proved: `r(n) ≠ 0` for `pₙ ≠ 2, 5`; `r(n) ∈ ⟨10⟩ ⊂ (ℤ/pₙℤ)×`; quadratic character `(10/pₙ)^d(n)`; constant parity of `d(n)` on even-digit prime blocks; `r(n) = 1` iff `ord_{pₙ}(10) | d(n)`. On NIST STS, the base-10 residue gives `2` of `188` marginal results (`95/100`) on the first range and `0` of `188` on a disjoint range, while its all-quadratic-residue base-9 variant gives `0` of `188`, serving as proved negative controls for black-box randomness suites.

Full statements, proofs, and limitations: [`paper/expansions-copeland-erdos.pdf`](paper/expansions-copeland-erdos.pdf).

## Repository layout

```text
src/ceexp/        expansions, block-wise series, residues, verifier, benchmark, CLI
tests/            81 unit tests (OEIS references, theorem verifications, CLI & property tests)
data/             b-files in OEIS format ("n a(n)") for certified sequences
experiments/      scripts and raw logs behind the paper tables and figures
paper/            LaTeX source and compiled PDF of the technical paper
docs/             API reference, taxonomy of variants, and notes
```

The statistical experiments in `experiments/` additionally use NumPy and SciPy; third-party randomness test suites are not redistributed (see `experiments/README.md`).

## How to cite

Releases are archived on Zenodo, and PyPI releases are published automatically with verified provenance attestations.

| Use | DOI |
| :--- | :--- |
| Cite the project in general (always resolves to the latest archived version) | [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24693622.svg)](https://doi.org/10.5281/zenodo.24693622) |
| Archived version snapshot (v0.7.2) | [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24739440.svg)](https://doi.org/10.5281/zenodo.24739440) |

See [`CITATION.cff`](CITATION.cff) for structured citation metadata.

## Resumen en español

Cálculos certificados por intervalos, demostraciones y benchmarks reproducibles sobre expansiones en fracciones unitarias (**Engel, Pierce, Lüroth, egipcia voraz y fracciones continuas**) de la constante de **Copeland–Erdős** (`C = 0.23571113…`) y constantes de concatenación en base $b$. Incluye la clasificación demostrada en tres regímenes de crecimiento en Pierce (Champernowne súper-exponencial, recurrencias exponenciales $k$-Fibonacci / Pell con alternancia de paridad / potencias / Jacobsthal / Chebyshev con salto súper-polinomial, y Copeland–Erdős puramente polinomial), la serie por bloques con arrastre de deuda y el residuo modular `10^d(n) mod pₙ`.
