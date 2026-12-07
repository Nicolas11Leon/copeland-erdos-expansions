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

Classical series representations—Engel, Pierce, and Lüroth expansions [@Galambos1976; @Shallit1986; @ErdosShallit1991]—apply expanding piecewise-affine or Möbius maps that amplify rounding errors exponentially. For concatenation-normal constants such as Champernowne's constant $C_b$ [@Champernowne1933] and the Copeland–Erdős constant $\mathcal{C} = 0.235711131719\dots$ [@Copeland1946], standard floating-point and fixed-precision workflows fail **silently**, emitting plausible but wrong denominators. On $\mathcal{C}$, IEEE-754 `float64` diverges at term $k = 7$ (Pierce), $9$ (Engel), $16$ (continued fraction), and $21$ (Lüroth); even at $1{,}000$ decimal digits, `decimal.Decimal` and `mpmath.mpf` fail silently at $k = 73$ (Pierce), $74$ (Engel), $947/948$ (continued fraction), and $1{,}186$ (Lüroth). Conversely, `ceexp` certifies $2{,}155$ Pierce, $2{,}136$ Engel, $969{,}344$ continued-fraction, and $1{,}125{,}611$ Lüroth terms from $N = 10^6$ digits of $\mathcal{C}$ in seconds (`paper/reproduce_joss_table.py --verify`), halting at the exact cylinder-boundary ambiguity.

Interval certification also informs engineering and metrology decisions under finite tolerances (`paper/reproduce_applications.py --verify`). For $44.1 \to 48\,\text{kHz}$ polyphase audio resampling ($\max$ denominator $160$, nominal ratio $160/147$), a custom `interval_certifier` (`expansion=None`) shows that at $\pm 20\,\text{ppm}$ a single-ratio tolerance model still certifies `160/147` (threshold $3125/113 \approx 27.66\,\text{ppm}$), whereas an independent two-clock model drops the threshold to $10^6/72{,}321 \approx 13.83\,\text{ppm}$ and returns `()`. Similarly, applying `certify_rational_interval("continued_fraction", lo, hi)` to the **fractional-part** CODATA 2022 $1\sigma$ uncertainty intervals of $1/\alpha - 137$ ($137.035999177 \pm 0.000000021 - 137$) and $m_p/m_e - 1836$ ($1836.152673426 \pm 0.000000032 - 1836$) certifies the fractional-part prefixes `(0, 27, 1, 3, 1, 1)` and `(0, 6, 1, 1, 4, 1, 1)`—5 and 6 certified positive partial quotients after integer parts $a_0 = 137$ and $a_0 = 1836$, respectively—stopping cleanly where measurement uncertainty splits the endpoints.

# State of the field

`ceexp` complements general-purpose arithmetic libraries:

- **`gmpy2` and `mpmath`**: Provide fast GMP/MPFR arithmetic and arbitrary-precision floats/intervals, but no certified Engel, Pierce, Lüroth, or greedy Egyptian engines or recursive block certifiers. `ceexp` optionally delegates big integers to `gmpy2.mpz`.
- **FLINT / Arb**: Arb sets the standard for midpoint-radius ball arithmetic [@Johansson2017], but $10^6$-digit unit-fraction certification requires domain-specific outward-rounded cylinder maps, closed-endpoint Lüroth handling ($x = 1 \in I_2$), and balanced-tree affine composition.
- **SymPy and PARI/GP**: Offer symbolic algebra and continued fractions, but lack interval-certified unit-fraction expansions, OEIS b-file certification (`verify_bfile`), and formal Laurent branching in $\mathbb{Q}((t))$.

# Core functionality and architecture

Across its core modules under `src/ceexp/`, `ceexp` proves common prefixes for all $x \in [L, U] = [m/b^N, (m+1)/b^N]$ using piecewise strict monotonicity on cylinder branches (or user-supplied exact `interval_certifier` hooks with `expansion=None`). To avoid $O(N^2)$ division bottlenecks, `ceexp.expansions` implements divide-and-conquer recursive affine block certification for Engel, Pierce, and Lüroth and $2 \times 2$ unimodular matrix half-GCD certification for continued fractions, computing full $10^6$-digit $\mathcal{C}$ prefixes in `4.9–18.8 s` (`stdlib`) or `~3.0 s` (`gmpy2`) and $10^7$-digit prefixes in `6.6–31.3 s` (`gmpy2`) with `10–11 ms` 20-term query latency. `ceexp.certificate` exports versioned (`schema_version=2`) JSON certificates (`ExpansionCertificate`) preserving rational bounds, `guarantee_level`, and SHA-256 digests for stateless re-certification (`verify_certificate`), alongside single-parse multi-map certification (`certify_decimal_maps`) and multiprocessing execution (`certify_batch`). Companion modules deliver symbolic $\mathbb{Q}((t))$ branching (`ceexp.laurent`), OEIS b-file verification and integer Horner reconstruction (`ceexp.verify`), Rosser–Schoenfeld prime sieving and digit conversion (`ceexp.constant`), certified block-wise series (`ceexp.series`), primality-guarded residue arithmetic using deterministic 12-base Miller–Rabin [@SorensonWebster2017] and Baillie–PSW [@BaillieWagstaff1980; @PomeranceSelfridgeWagstaff1980] (`ceexp.residue`), and CLI/benchmarking tools (`ceexp.cli`, `ceexp.benchmark`), while the `ceexp.experimental` subpackage isolates research-stage operators from the certified core and `force_stdlib()` enables differential parity testing against `gmpy2`. Full mathematical invariants, architecture details, and reproducible 1M/10M-digit benchmark tables appear in [`docs/benchmarks_and_guarantees.md`](../docs/benchmarks_and_guarantees.md).

# Research impact

`ceexp` underpins six companion manuscripts (`paper/`–`paper4/`, `paper6/`–`paper7/`) and enables reproducible OEIS b-file generation and verification. Its suite of `224+` tests (combining `unittest`, `hypothesis` property-based differential checks, `ruff`, and `mypy --strict`) validates eight OEIS reference sequences in `tests/test_reference.py`—Engel of $\pi$ (A006784) and $\sqrt{2}$ (A028254), Pierce of $\sqrt{2}-1$ (A006275), greedy Egyptian of Catalan's constant (A118323), Lüroth of $e-2$ (A262597), continued fraction of $\mathcal{C}$ (A030168), digits of $\mathcal{C}$ (A033308), and prime digit counts (A068670). Beyond certifying 2,136 Engel, 2,155 Pierce, and 20 greedy Egyptian terms of $\mathcal{C}$, `ceexp` enabled the three-regime Pierce–Engel perturbation classification, conditional non-convergence of prime-concatenation quadratic-residue proportions under a uniform consecutive-prime-pair hypothesis motivated by [@Maynard2016], the general Lüroth perturbation theorem, the $\mathbb{Q}((t))$ quasipolynomial–jump/run dichotomy, and doubly-exponential Lüroth trap manifolds. Releases are archived on Zenodo (`10.5281/zenodo.24693622`).

# AI usage disclosure

The Gemini-family / Antigravity AI assistant assisted with module refactoring, `unittest` scaffolding, JSON certificate and CLI plumbing, benchmark drafting, and manuscript copy-editing. All mathematical theorems, certification invariants, benchmark methodology, and verification suites were designed, reviewed, and independently verified by the author against exact rational oracles, OEIS sequences, `ruff`/`mypy`, and deterministic SHA-256 checks, and the author takes full responsibility for all code and text.

# Acknowledgements

The author thanks the maintainers of the OEIS and the Python, GMP, and `gmpy2` communities for foundational tools and reference datasets.

# References
