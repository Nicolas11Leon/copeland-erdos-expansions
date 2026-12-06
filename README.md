# `ceexp` — Interval-Certified Unit-Fraction Expansions, Portable Certificates & Residues

[![CI](https://github.com/Nicolas11Leon/copeland-erdos-expansions/actions/workflows/ci.yml/badge.svg)](https://github.com/Nicolas11Leon/copeland-erdos-expansions/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/ceexp.svg)](https://pypi.org/project/ceexp/)
[![Python](https://img.shields.io/pypi/pyversions/ceexp.svg)](https://pypi.org/project/ceexp/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24693622.svg)](https://doi.org/10.5281/zenodo.24693622)

**Given only $N$ decimal digits (or an exact rational uncertainty interval $[L, U]$) of a real constant, how many terms of its expansion can be published with mathematical certainty?**

`ceexp` is a zero-dependency Python library (with optional `gmpy2` acceleration) for **interval-certified computations**, **portable SHA-256 verifiable JSON certificates (`schema_version = 2`)**, **formal Laurent series analysis**, and **modular residue arithmetic** across five classical unit-fraction expansions: **Engel, Pierce, Lüroth, greedy Egyptian, and continued fractions**.

On the **Copeland–Erdős constant** `C = 0.235711131719232931374143…` (OEIS [A033308](https://oeis.org/A033308)), standard `float64` silently diverges at **term 7** (Pierce), **9** (Engel), **16** (continued fraction), and **21** (Lüroth), and even 1,000-digit `Decimal` / `mpmath` fail at **term 73–74**. `ceexp` proves every emitted term via outward-rounded exact integer/interval arithmetic and stops cleanly where interval uncertainty prevents further certification — scaling to **10,000,000 digits** (**11.25M Lüroth** and **9.70M continued-fraction terms**).

**Author:** Nicolás León Parra · **Version:** `v1.5.0` · **Code:** MIT · **Text & data:** CC BY 4.0

---

## Installation

```bash
pip install ceexp               # zero required dependencies (Python 3.11+)
pip install "ceexp[fast]"       # recommended for large N: optional gmpy2 acceleration (up to 8x faster)
pip install "ceexp[benchmark]"  # optional mpmath precision-failure comparison
```

## Quickstart

### 1. Certified expansions & portable JSON certificates (`schema_version = 2`)

```python
from fractions import Fraction
from ceexp import (
    ExpansionCertificate,
    certified_interval,
    certify_expansion,
    certify_rational_interval,
    copeland_erdos_digits,
    engel,
    verify_certificate,
)

# Certify Engel terms of Copeland-Erdos from 20,000 decimal digits
digits = copeland_erdos_digits(20_000)
terms = certified_interval(engel, digits)
print(len(terms), terms[:10])  # 311 [5, 6, 15, 15, 20, 360, 644, 807, 1508, 3651]

# Emit a self-interpretable, archival JSON certificate (portable even under -X int_max_str_digits=640)
cert = certify_expansion("engel", digits)
payload = cert.to_json()

# Independent stateless verification from JSON
loaded = ExpansionCertificate.from_json(payload)
result = verify_certificate(loaded)
assert result.ok and result.status == "OK"

# Exact rational interval certification (e.g., metrology / CODATA 2022 1-sigma bounds)
rat_cert = certify_rational_interval("continued_fraction", Fraction(2, 5), Fraction(41, 100))
assert verify_certificate(rat_cert).ok
```

### 2. Command-line interface

```bash
ceexp certify --expansion engel --digits 10000 --limit 10
ceexp certify --expansion luroth --digits-file my_constant.txt
ceexp verify --bfile data/b_engel_copeland_erdos_1000.txt --expansion engel --digits 10000
ceexp bench 50000                                                            # writes ./precision_benchmark.json
ceexp order 10 100000000000031
```

### 3. Reproducible benchmarks & real-world applications

```bash
PYTHONPATH=src python3 paper/reproduce_joss_table.py --verify        # 1M-digit divergence & SHA-256 verification
PYTHONPATH=src python3 paper/reproduce_applications.py --verify      # 44.1->48 kHz audio resampling & CODATA 2022
PYTHONPATH=src python3 benchmarks/stress_10m_and_wheel.py --full-all # 10M-digit full-prefix & wheel parity
PYTHONPATH=src python3 -W error::DeprecationWarning:ceexp -m unittest discover -s tests -v  # 167 tests (stdlib)
```

---

## What is new in `v1.5.0`

- **Portable Archival Certificates (`ceexp.certificate`, `schema_version = 2`):**
  - Frozen `ExpansionCertificate` with engine-independent streaming SHA-256 digests (**47% lower peak RAM** on 1M-digit CF certificates), `guarantee_level` (`builtin_interval_cylinder`, `custom_interval_certifier`, `user_assumed_interval_cylinders`), preserved effective `max_terms` and `guard`, and `certify_rational_interval()`.
  - **Cross-environment portability:** fixed 600-digit string-serialization threshold + exact legacy bare-integer reader without mutating `sys.set_int_max_str_digits()` (verified under `python3 -X int_max_str_digits=640`).
  - **Long-term historical verification:** `verify_certificate(..., strict_maximal=False)` distinguishes `OK`, `OK_PREFIX_CERTIFIED` (archived prefix still valid under a stronger engine), and `NON_MAXIMAL_PREFIX`, with zero-copy comparison.
- **Custom Map Certification Contract:**
  - `certified_interval()` and `certified_base_interval()` accept an explicit `interval_certifier` callable for arbitrary non-monotone maps, emit a `UserWarning` when custom `expander` callables rely on unproved endpoint comparison, and support `assume_interval_cylinders=True`.
- **Exact Greedy Egyptian Interval Recurrence:**
  - Advances exact rational intervals while $\lceil 1/\mathrm{lo}\rceil = \lceil 1/\mathrm{hi}\rceil$ using a single-division upper-endpoint check (`1.47x` faster at 100k digits, certifying strictly longer prefixes on 466/1,711 test intervals).
- **Performance & Scalability:**
  - Segmented odd-only prime sieve in `copeland_erdos_digits()`: **10M digits in `0.73 s` and `46.9 MiB` RSS** (`2.22x` faster, `2.34x` less RAM, bit-identical SHA-256).
  - 16-step block matrix composition in continued fractions (`23%` faster at 1M digits with `gmpy2`) and adaptive prefix-doubling in `certified_base_interval` (`2.5–3.7x` faster on 200k-digit base-2/base-16 queries).
- **Applied Certification Examples (`paper/reproduce_applications.py`):**
  - **Polyphase audio resampling ($44.1 \to 48\,\text{kHz}$, max denominator $160$):** compares single-ratio tolerance (uniqueness threshold $3125/113 \approx 27.655\,\text{ppm}$) vs. independent two-clock tolerance ($10^6/72321 \approx 13.83\,\text{ppm}$ per clock; at $\pm 20\,\text{ppm}$, single-ratio certifies `160/147` while two-clock returns `()`).
  - **Metrology (CODATA 2022 $1\sigma$ intervals):** certifies 6 and 7 total continued-fraction terms (including $a_0$) for $1/\alpha$ and $m_p/m_e$, stopping cleanly where measurement uncertainty prevents further certification.

---

## Scalability at 10,000,000 digits

Measured on pre-loaded $N = 10{,}000{,}000$ decimal digits of Copeland–Erdős (`gmpy2 2.3.2`, Python `3.12.3`, Intel Core i5-10300H, each row in an isolated subprocess; 10M-digit generation takes `0.73 s` / `46.9 MiB`, and 20-term queries take `10–11 ms`):

| Expansion | Certified terms (10M digits) | Full-prefix time | Peak RSS |
| :--- | ---: | ---: | ---: |
| **Engel** | `6,799` | `6.65 s` | `107.2 MiB` |
| **Pierce** | `6,787` | `6.55 s` | `106.1 MiB` |
| **Continued fraction** | `9,701,394` | `31.29 s` | `259.6 MiB` |
| **Lüroth** | `11,254,679` | `31.12 s` | `207.6 MiB` |

Every built-in map is validated against **eight** OEIS reference sequences (6 expansion-term references: [A006784](https://oeis.org/A006784), [A028254](https://oeis.org/A028254), [A006275](https://oeis.org/A006275), [A118323](https://oeis.org/A118323), [A262597](https://oeis.org/A262597), [A030168](https://oeis.org/A030168); and 2 prime-concatenation digit/count references: [A033308](https://oeis.org/A033308), [A068670](https://oeis.org/A068670)).

---

## Companion research manuscripts

| Manuscript | Focus & main proved results | Source & verifier |
| :--- | :--- | :--- |
| **Paper 1** (preprint) | Dual three-regime Pierce–Engel perturbation classification across Champernowne, $k$-Fibonacci, geometric, Jacobsthal, Chebyshev, and Copeland–Erdős; residue algebraic structure & conditional QR non-convergence. | [`paper/expansions-copeland-erdos.tex`](paper/expansions-copeland-erdos.tex) · [`paper/expansions-copeland-erdos.pdf`](paper/expansions-copeland-erdos.pdf) |
| **Paper 2** (`v1.0.17`) | Unified formal Laurent theory (`ceexp.laurent`) across Pierce, Engel & Lüroth; general Lüroth perturbation theorem; $m$-bonacci eventual period $L = \operatorname{lcm}(1, \dots, D_m(m))$; exact $O(\sqrt{t})$ Lüroth block sum. | [`paper2/luroth-mbonacci-concatenations.pdf`](paper2/luroth-mbonacci-concatenations.pdf) |
| **Paper 3** | Doubly-exponential Lüroth trap $T_L^3(y(u)) = y(2u^2 - 1)$ & $2$-adic no-late-entry obstruction; Pierce reflection involution; formal/$t \mapsto it$ Laurent duality & obstruction family $f_h(t)$; bijective divisor parametrization, fixed-ratio/joint density, and $k$-menu $2^{k-1}$ dependence bound. | [`paper3/luroth-traps-laurent-duality.tex`](paper3/luroth-traps-laurent-duality.tex) · [`paper3/verify_paper3.py`](paper3/verify_paper3.py) |
| **Paper 4** | Fermat–CRT residue identities & exact cofactor biases; punctuated Bernoulli autocorrelation dichotomy on $L_n = \operatorname{lcm}(1,\dots,n)$ ($\lim \rho_h(2)^{1/h} = 2/e$ vs. conditional $b^{-h}$); macro-lag sign-flip law & permanent-positivity thresholds $N_+(h)$ certified through $h = 256$; $\mathcal{P}_b$-adic extinction. | [`paper4/residues-resonances-extinction.tex`](paper4/residues-resonances-extinction.tex) · [`paper4/verify_paper4.py`](paper4/verify_paper4.py) |
| **Paper 5 (JOSS)** | Software paper documenting `ceexp` (`v1.5.0` on Zenodo) interval-cylinder guarantees, portable `schema_version = 2` certificates, 10M-digit scalability, and audio/CODATA applications. | [`paper/paper.md`](paper/paper.md) · [`paper/reproduce_joss_table.py`](paper/reproduce_joss_table.py) |

---

## Repository layout

```text
src/ceexp/        expansions, portable certificates (ceexp.certificate), formal Laurent engine (ceexp.laurent),
                  block-wise series, residues, verifier, benchmark, CLI
tests/            167 unit, property, differential, OEIS, and cross-discovery QA tests
benchmarks/       1M/10M-digit stress suite, phase-breakdown profiler, and wheel parity verification
data/             b-files in OEIS format ("n a(n)") for certified sequences
experiments/      scripts and raw logs behind the paper tables and figures
paper/            Paper 1 (LaTeX + PDF) and JOSS manuscript (paper.md + repro scripts)
paper2/           Paper 2 (Formal Laurent Dichotomies, Lüroth & m-bonacci)
paper3/           Paper 3 (Lüroth traps, Pierce reflection, Laurent duality, k-menu density)
paper4/           Paper 4 (Fermat-CRT residues, autocorrelation dichotomy, P_b-adic extinction)
docs/             API reference (docs/api.md), Architecture Decision Records (docs/adrs/), notes
```

## Engineering governance & CI/CD

Development follows a two-permanent-branch Gitflow (`feat/* -> qa -> main`) with mandatory Research-to-Code Traceability (see [docs/adrs/](docs/adrs/) and [docs/api.md](docs/api.md)):
- Every PR targeting `qa` or `main` runs **7 CI jobs**: `ruff` + strict `mypy`, `unittest` across Python 3.11–3.13 (`stdlib`, coverage $\ge 88\%$), `gmpy2`/`mpmath` parity, `build` + `twine check`, and `verify-research` (`paper3/verify_paper3.py`, `paper4/verify_paper4.py`, `paper/reproduce_joss_table.py --verify`, `paper/reproduce_applications.py --verify`).
- Tagged GitHub Releases on `main` publish automatically to PyPI via Trusted Publishing with digital provenance attestations and archive to Zenodo.

## How to cite

- **Software (`ceexp` `v1.5.0`, Zenodo Concept DOI — always resolves to the latest release; `LP26e` in [`refs/self.bib`](refs/self.bib)):** [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24693622.svg)](https://doi.org/10.5281/zenodo.24693622)
- **Paper 1 companion preprint (`LP26` in [`refs/self.bib`](refs/self.bib)):** [`paper/expansions-copeland-erdos.tex`](paper/expansions-copeland-erdos.tex) · [`paper/expansions-copeland-erdos.pdf`](paper/expansions-copeland-erdos.pdf)
- Structured software metadata: [`CITATION.cff`](CITATION.cff)

## Resumen en español

`ceexp` es una librería en Python puro (sin dependencias obligatorias y con aceleración opcional vía `gmpy2`) para calcular, certificar y archivar expansiones en fracciones unitarias (**Engel, Pierce, Lüroth, egipcia voraz y fracciones continuas**) con **aritmética exacta de intervalos** y **certificados JSON portables (`schema_version = 2`)** con huellas SHA-256 verificables entre entornos. Escala hasta **10 millones de dígitos** (`11,25M` términos de Lüroth y `9,70M` de fracción continua), incluye ejemplos aplicados de **remuestreo de audio ($44{,}1 \to 48\,\text{kHz}$)** y **metrología (CODATA 2022)**, y sirve como acompañante ejecutable y verificable de los **Papers 1–4** y el artículo de software **JOSS**.
