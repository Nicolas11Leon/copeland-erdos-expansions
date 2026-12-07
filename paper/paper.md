---
title: 'ceexp: Interval-certified unit-fraction expansions and formal Laurent branching in Python'
tags:
  - Python
  - number theory
  - interval arithmetic
  - unit-fraction expansions
  - continued fractions
  - formal Laurent series
  - experimental mathematics
authors:
  - name: Nicolás León Parra
    corresponding: true
    affiliation: 1
affiliations:
  - name: Pontificia Universidad Javeriana, Bogotá, Colombia
    index: 1
date: 3 December 2026
bibliography: paper.bib
---

# Summary

Given only $N$ decimal digits of a real constant, how many terms of its expansion can be published with mathematical certainty? `ceexp` is a zero-dependency, MIT-licensed Python 3.11+ package that answers this question rigorously for classical unit-fraction and continued-fraction expansions—Engel, Pierce [@Pierce1929], Lüroth [@Luroth1883], greedy Egyptian, and regular continued fractions. From any finite base-$b$ prefix, `ceexp` forms the exact rational enclosure $[L, U]$ and returns only terms proved valid for every $x \in [L, U]$. The `v1.6.0` release [@LeonParra2026ceexp] ships certified expansion kernels, symbolic $\mathbb{Q}((t))$ Laurent branching (`ceexp.laurent`), OEIS b-file verification, prime-concatenation residue arithmetic, precision-failure benchmarks, tamper-evident JSON certificates (`ceexp.certificate`), custom `interval_certifier` hooks, and `guarantee_level` provenance tracking. `ceexp` ships `py.typed` metadata, runs on the Python standard library, and optionally accelerates big-integer arithmetic via `gmpy2` (`ceexp[fast]`).

# Statement of need

Classical series representations—Engel, Pierce, and Lüroth expansions [@Galambos1976; @Shallit1986; @ErdosShallit1991]—apply expanding piecewise-affine or Möbius maps that amplify rounding errors exponentially. For concatenation-normal constants such as Champernowne's constant $C_b$ [@Champernowne1933] and the Copeland–Erdős constant $\mathcal{C} = 0.235711131719\dots$ [@Copeland1946], standard floating-point and fixed-precision workflows fail **silently**, emitting plausible but wrong denominators. On $\mathcal{C}$, IEEE-754 `float64` diverges at term $k = 7$ (Pierce), $9$ (Engel), $16$ (continued fraction), and $21$ (Lüroth); even at $1{,}000$ decimal digits, `decimal.Decimal` and `mpmath.mpf` fail silently at $k = 73$ (Pierce), $74$ (Engel), $947/948$ (continued fraction), and $1{,}186$ (Lüroth). Conversely, `ceexp` certifies $2{,}155$ Pierce, $2{,}136$ Engel, $969{,}344$ continued-fraction, and $1{,}125{,}611$ Lüroth terms from $N = 10^6$ digits of $\mathcal{C}$ in seconds (`paper/reproduce_joss_table.py --verify`), halting at the exact cylinder-boundary ambiguity (Figure 1).

![Silent floating-point divergence of `float64`, `Decimal(1000)`, and `mpmath(1000)` versus exact certified halting prefixes of `ceexp` on $\mathcal{C}$ (Panel A), and exponential residual interval-width growth $\log_{10}(U_k - L_k)$ up to the exact cylinder-split boundary (Panel B). Generated reproducibly by `paper/make_joss_figure.py`.](figures/silent_divergence.png){ width=98% }

Interval certification also informs engineering and metrology decisions under finite tolerances (`paper/reproduce_applications.py --verify`). For $44.1 \to 48\,\text{kHz}$ polyphase audio resampling ($\max$ denominator $160$, nominal ratio $160/147$), a custom `interval_certifier` (`expansion=None`) shows that at $\pm 20\,\text{ppm}$ a single-ratio tolerance model still certifies `160/147` (threshold $3125/113 \approx 27.66\,\text{ppm}$), whereas an independent two-clock model drops the threshold to $10^6/72{,}321 \approx 13.83\,\text{ppm}$ and returns `()`. Similarly, applying `certify_rational_interval("continued_fraction", lo, hi)` to the **fractional-part** CODATA 2022 $1\sigma$ uncertainty intervals of $1/\alpha - 137$ ($137.035999177 \pm 0.000000021 - 137$) and $m_p/m_e - 1836$ ($1836.152673426 \pm 0.000000032 - 1836$) certifies the fractional-part prefixes `(0, 27, 1, 3, 1, 1)` and `(0, 6, 1, 1, 4, 1, 1)`—5 and 6 certified positive partial quotients after integer parts $a_0 = 137$ and $a_0 = 1836$, respectively—stopping cleanly where measurement uncertainty splits the endpoints.

# State of the field

`ceexp` complements general-purpose arithmetic libraries (`gmpy2`, `mpmath`, FLINT/Arb [@Johansson2017], SymPy, and PARI/GP) by pairing exact base-$b$ cylinder enclosures with balanced-tree affine composition and $2 \times 2$ unimodular half-GCD certification. In live measurements on $\mathcal{C}$ (`paper/benchmark_comparison.py`, Python 3.12), naive iterative interval evaluation in `mpmath.iv` requires `57.93 ms` for $N=1{,}000$ Lüroth digits versus `2.40 ms` (`stdlib`) and `1.96 ms` (`gmpy2`) in `ceexp`; against `python-flint` (`flint.arb`), `ceexp` scales from `3.28 ms` (`stdlib`) / `1.18 ms` (`gmpy2`) vs. `13.49 ms` (`flint.arb`) at $N=10^4$ Pierce digits to `111.72 ms` (`stdlib`) / `17.64 ms` (`gmpy2`) vs. `1072.57 ms` (`flint.arb`) at $N=10^5$ Pierce digits (`9.6x`–`60.8x` faster than iterative `arb` stepping due to $O(N^2)$ loop cost versus `ceexp`'s divide-and-conquer blocks).

| Capability / Benchmark ($\mathcal{C}$) | `ceexp` (`stdlib` / `gmpy2`) | `python-flint` (`arb`) | `mpmath` (`mpf`/`iv`) | `PARI/GP` |
| :--- | :--- | :--- | :--- | :--- |
| Certified Engel / Pierce / Lüroth / Egyptian | Built-in (`10^6+` digits) | Manual outward loop only | Manual `iv` loop only | Not built-in |
| Certified CF from finite base-$b$ prefix | Unimodular half-GCD | Manual ball `contfrac` | No built-in certifier | `contfrac` (float/real) |
| Formal $\mathbb{Q}((t))$ Laurent branching | Built-in (`ceexp.laurent`) | Polynomial/series only | No | `Laurent` series only |
| Tamper-evident JSON & OEIS `verify_bfile` | `schema_version=2` + SHA-256 | No | No | No |
| $N=10^4$ CF / $N=10^5$ Pierce runtime | `20.6 / 111.7 ms` (`11.5 / 17.6 ms` `gmpy2`) | `347.3 / 1072.6 ms` | `O(N^2)` unpractical | Not built-in |

# Core functionality and architecture

Across its core modules under `src/ceexp/`, `ceexp` proves common prefixes for all $x \in [L, U] = [m/b^N, (m+1)/b^N]$ using piecewise strict monotonicity on cylinder branches (or user-supplied exact `interval_certifier` hooks with `expansion=None`). To avoid $O(N^2)$ division bottlenecks, `ceexp.expansions` implements divide-and-conquer recursive affine block certification for Engel, Pierce, and Lüroth and $2 \times 2$ unimodular matrix half-GCD certification for continued fractions, computing full $10^6$-digit $\mathcal{C}$ prefixes in `4.9–18.8 s` (`stdlib`) or `~3.0 s` (`gmpy2`) and $10^7$-digit prefixes in `6.6–31.3 s` (`gmpy2`) with `10–11 ms` 20-term query latency. `ceexp.certificate` exports versioned (`schema_version=2`) JSON certificates (`ExpansionCertificate`) preserving rational bounds, `guarantee_level`, and SHA-256 digests for stateless re-certification (`verify_certificate`), alongside single-parse multi-map certification (`certify_decimal_maps`) and multiprocessing execution (`certify_batch`). Companion modules deliver symbolic $\mathbb{Q}((t))$ branching (`ceexp.laurent`), OEIS b-file verification and integer Horner reconstruction (`ceexp.verify`), Rosser–Schoenfeld prime sieving and digit conversion (`ceexp.constant`), certified block-wise series (`ceexp.series`), primality-guarded residue arithmetic using deterministic 12-base Miller–Rabin [@SorensonWebster2017] and Baillie–PSW [@BaillieWagstaff1980; @PomeranceSelfridgeWagstaff1980] (`ceexp.residue`), and CLI/benchmarking tools (`ceexp.cli`, `ceexp.benchmark`), while the `ceexp.experimental` subpackage isolates research-stage operators from the certified core and `force_stdlib()` enables differential parity testing against `gmpy2`. Full mathematical invariants, architecture details, and reproducible 1M/10M-digit benchmark tables appear in [`docs/benchmarks_and_guarantees.md`](../docs/benchmarks_and_guarantees.md).

# Research impact and validation

`ceexp` underpins six companion manuscripts (`paper/`–`paper4/`, `paper6/`–`paper7/`) and supports reproducible OEIS b-file auditing (`ceexp.verify.verify_bfile`). As a concrete external validation use-case (`paper/benchmark_comparison.py`), `ceexp` independently verifies all published terms of A030168 (93/93, CF of $\mathcal{C}$), A006275 (10/10, Pierce of $\sqrt{2}-1$), A118323 (8/8, greedy Egyptian of Catalan's constant), A262597 (80/80, Lüroth of $e-2$), and A028254 (Engel of $\sqrt{2}$), while immediately flagging a simulated `float64` corruption in A030168 at term $n=15$ (`status=MISMATCH`: `1` vs. certified `2`) or reporting `PARTIAL` when supplied digits are insufficient. In addition to `unittest` and OEIS checks in `tests/test_reference.py`, correctness is enforced by four independent layers: (i) standalone `fractions.Fraction` and `math.isqrt` differential oracles across the companion manuscripts and `ceexp.experimental.rootchains`, (ii) bit-for-bit `stdlib` vs. `gmpy2` parity across all `243+` CI tests (`92%` coverage, `ruff`, `mypy --strict`) via `force_stdlib()`, (iii) non-skippable `hypothesis` property-based differential tests under `CI=true` plus a Liouville-number regression gate testing halting at arbitrarily tiny cylinder gaps, and (iv) deterministic SHA-256 verification (`verify_certificate`). Beyond certifying 2,136 Engel, 2,155 Pierce, and 20 greedy Egyptian terms of $\mathcal{C}$, `ceexp` enabled the three-regime Pierce–Engel perturbation classification, conditional non-convergence of prime-concatenation quadratic-residue proportions under a uniform consecutive-prime-pair hypothesis motivated by [@Maynard2016], the general Lüroth perturbation theorem, the $\mathbb{Q}((t))$ quasipolynomial–jump/run dichotomy, and doubly-exponential Lüroth trap manifolds. Both `v1.6.0` releases and the certified $\mathcal{C}$ prefix JSON certificates are archived on Zenodo (`10.5281/zenodo.24693622`) as reusable datasets.

# AI usage disclosure

The Gemini-family / Antigravity AI assistant assisted with module refactoring, `unittest` scaffolding, JSON certificate and CLI plumbing, benchmark drafting, and manuscript copy-editing. All mathematical theorems, certification invariants, benchmark methodology, and verification suites were designed, reviewed, and independently verified by the author against exact rational oracles, OEIS sequences, `ruff`/`mypy`, and deterministic SHA-256 checks, and the author takes full responsibility for all code and text.

# Acknowledgements

The author thanks the maintainers of the OEIS and the Python, GMP, and `gmpy2` communities for foundational tools and reference datasets.

# References
