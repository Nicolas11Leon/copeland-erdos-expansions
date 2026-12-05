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

Given only $N$ decimal digits of a real constant, how many terms of its expansion can be published with mathematical certainty? `ceexp` is a zero-dependency, MIT-licensed Python 3.11+ package that answers this question rigorously for classical unit-fraction and continued-fraction expansions—Engel, Pierce [@Pierce1929], Lüroth [@Luroth1883], greedy Egyptian, and regular continued fractions. From any finite base-$b$ prefix, `ceexp` forms the exact rational enclosure $[L, U]$ and returns only terms proved valid for every $x \in [L, U]$. The published PyPI/Zenodo baseline (`v1.4.8`) [@LeonParra2026ceexp] provides the core certified expansion kernels, symbolic $\mathbb{Q}((t))$ Laurent branching (`ceexp.laurent`), OEIS b-file verification, prime-concatenation residue arithmetic, and precision-failure benchmarks. Building on that baseline, the upcoming `v1.5.0` development tree (`v1.5.0.dev0` on `qa`) adds tamper-evident JSON certificates (`ceexp.certificate`: `ExpansionCertificate`, `certify_expansion`, `verify_certificate`), custom `interval_certifier` hooks, `assume_interval_cylinders`, and `guarantee_level` provenance tracking. *(Editorial note: the final JOSS submission will cite the released `v1.5.0+` tag on PyPI and Zenodo.)* `ceexp` ships PEP 561 typing metadata (`py.typed`), runs purely on the Python standard library, and accelerates big-integer kernels when optional `gmpy2` (`pip install "ceexp[fast]"`) is installed.

# Statement of need

Classical series representations of real numbers—such as Engel, Pierce, and Lüroth expansions [@Galambos1976; @Shallit1986; @ErdosShallit1991]—apply expanding piecewise-affine or Möbius maps at each step, amplifying rounding and truncation errors exponentially. For concatenation-normal constants such as Champernowne's constant $C_b$ [@Champernowne1933] and the Copeland–Erdős constant $\mathcal{C} = 0.235711131719\dots$ [@Copeland1946], standard floating-point and fixed-precision arbitrary-precision workflows fail **silently**, emitting plausible but wrong denominators without warning.

On $\mathcal{C}$, IEEE-754 `float64` diverges at term $k = 7$ (Pierce), $k = 9$ (Engel), $k = 16$ (continued fraction), and $k = 21$ (Lüroth). Even at 1,000 decimal digits, both `decimal.Decimal` and `mpmath.mpf` silently emit wrong terms at $k = 73$ (Pierce) and $k = 74$ (Engel), and by $k = 947/948$ (continued fraction) and $k = 1{,}186$ (Lüroth). Conversely, `ceexp` certifies 2,155 Pierce, 2,136 Engel, 969,344 continued-fraction, and 1,125,611 Lüroth terms from $N = 1{,}000{,}000$ decimal digits of $\mathcal{C}$, halting at the exact boundary where $[L, U]$ straddles two cylinders. Researchers publishing integer sequences to the OEIS or testing conjectures across bases $b \ge 2$ need lightweight software that proves every emitted term over an exact enclosure, scales to $10^6$-digit inputs in seconds rather than $O(N^2)$ hours, and symbolically analyzes base-$b$ concatenations in $\mathbb{Q}((t))$ ($t = 1/b$).

Interval certification also changes concrete engineering and metrology decisions when inputs carry finite tolerances (reproducible via `paper/reproduce_applications.py --verify`). In polyphase audio resampling ($44.1 \to 48\,\text{kHz}$, maximum denominator $160$, nominal ratio $r = 48000/44100 = 160/147$), passing a custom rational-approximation `interval_certifier` (with `expansion=None`) to `certify_rational_interval` distinguishes whether the ppm tolerance applies to the single effective ratio $[r(1-\varepsilon),\, r(1+\varepsilon)]$ or independently to each oscillator $[r(1-p)/(1+p),\, r(1+p)/(1-p)]$: under the single-ratio model, $160/147$ remains the unique optimal fraction up to the exact symmetric threshold $3125/113 \approx 27.655\,\text{ppm}$ (certifying `(160, 147)` at $\pm 5\,\text{ppm}$ and $\pm 20\,\text{ppm}$, while diverging between `160/147` and `123/113` at $\pm 50\,\text{ppm}$); under the independent two-clock model, the first-tie threshold drops to $10^6/72{,}321 \approx 13.83\,\text{ppm}$ per clock, so at $\pm 20\,\text{ppm}$ the two-clock model returns an empty prefix `()` (`160/147` vs. `123/113`) where the single-ratio model still certifies `160/147`—demonstrating how interval modeling directly changes the engineering decision for the same nominal frequencies. Conversely, on the fractional-part CODATA 2022 $1\sigma$ uncertainty intervals for $1/\alpha$ ($137.035999177 \pm 0.000000021$) and $m_p/m_e$ ($1836.152673426 \pm 0.000000032$), calling the built-in `continued_fraction` rational-interval certifier directly (`certify_rational_interval("continued_fraction", lo, hi)`) certifies 6 and 7 total continued-fraction terms including $a_0$ (5 and 6 partial quotients after the integer part)—`(0, 27, 1, 3, 1, 1)` and `(0, 6, 1, 1, 4, 1, 1)`—guaranteeing those terms for every real value inside the adopted $1\sigma$ uncertainty interval and stopping cleanly where endpoint divergence reflects measurement uncertainty rather than emitting spurious higher-order quotients.

# State of the field

`ceexp` complements rather than replaces general-purpose arithmetic and computer-algebra libraries:

- **`gmpy2` and `mpmath`**: `gmpy2` exposes GMP/MPFR/MPC arithmetic and `mpmath` provides arbitrary-precision floating-point and interval (`iv`) arithmetic, but neither ships certified Engel, Pierce, Lüroth, or greedy Egyptian algorithms or recursive block certifiers. `ceexp` uses `gmpy2.mpz` as an optional backend (`ceexp[fast]`) and benchmarks against `mpmath` (`ceexp[benchmark]`).
- **FLINT / Arb**: Johansson's Arb library (now in FLINT) sets the gold standard for midpoint-radius ball arithmetic [@Johansson2017]. However, certifying $10^6$-digit Engel, Pierce, and Lüroth expansions requires domain-specific outward-rounded cylinder maps, closed-endpoint handling ($x = 1 \in I_2 = [1/2, 1]$ for Lüroth), and balanced-tree affine composition not built into FLINT/Arb.
- **SymPy and PARI/GP**: Both provide symbolic algebra and continued fractions, but neither offers interval-certified unit-fraction expansion engines, OEIS b-file certification (`verify_bfile`), or a formal Laurent branching engine (`formal_pierce_tree`, `formal_engel_tree`, `formal_luroth_tree`, `formal_rational_tree`) in $\mathbb{Q}((t))$.

# Mathematical guarantees and software architecture

An $N$-digit base-$b$ prefix defines the exact rational enclosure $[L, U] = [m/b^N, (m+1)/b^N]$. Comparing the expansions of $L$ and $U$ certifies a common prefix $w$ for **all** $x \in [L, U]$ whenever every prefix cylinder $\{x : \operatorname{prefix}(x) \supseteq w\}$ is an interval; piecewise strict monotonicity on cylinder branches is a sufficient condition guaranteeing this interval-cylinder property inductively (preserving connectedness) and is satisfied by all five built-in maps (Engel, Pierce, Lüroth, regular continued fractions, and greedy Egyptian fractions). For arbitrary custom maps (`v1.5.0.dev0`), callers pass `expansion=None` with an exact `interval_certifier(lo, hi, max_terms)` callable; passing a custom `expansion` directly emits a `UserWarning` unless `assume_interval_cylinders=True` is set.

`ceexp` organizes nine modules under `src/ceexp/`:

1. **`ceexp.expansions`**: Implements `engel`, `pierce`, `luroth`, `continued_fraction`, and `greedy_egyptian`, wrapped by `certified_interval` and `certified_base_interval`, plus `detect_constant_runs` and `detect_periodic_echoes`. To eliminate $O(N^2)$ division bottlenecks, `certified_interval` uses divide-and-conquer recursive affine block certification (with upward map reuse and exact width propagation $T(\mathrm{hi}) = T(\mathrm{lo}) + \alpha(\mathrm{hi} - \mathrm{lo})$) for Engel, Pierce, and Lüroth, and recursive $2 \times 2$ unimodular matrix half-GCD certification for continued fractions, retaining single-pass kernels as differential-testing oracles. Bounded queries (`max_terms=K`) apply adaptive prefix-doubling ($32 \to 64 \to \dots$) preserving strict outward containment.
2. **`ceexp.certificate`** (`v1.5.0.dev0`): Exports frozen, JSON-serializable `ExpansionCertificate` artifacts (`certify_expansion`, `certify_rational_interval`, `verify_certificate`) using a versioned schema (`schema_version=2`) that carries exact rational interval bounds and preserves effective `max_terms`, `guard`, and explicit `guarantee_level` provenance alongside engine-independent SHA-256 digests (`terms_sha256`, `interval_sha256`) across `stdlib` and `gmpy2` for stateless re-certification—distinguishing strict maximal verification under `strict_maximal=True` (`NON_MAXIMAL_PREFIX`) from the historical prefix-certified compatibility contract (`OK_PREFIX_CERTIFIED`).
3. **`ceexp.laurent`**: Exact rational series arithmetic in $\mathbb{Q}((t))$ (`fractions.Fraction`) with automatic precision doubling for $N(t)/D(t)$ and strict indeterminacy checks for truncated prefixes.
4. **`ceexp.verify`**: OEIS b-file verification (`verify_bfile`) returning explicit statuses (`OK`, `PARTIAL`, `MISMATCH`, `INDEX_ERROR`, `EMPTY`) and outward-rounded integer Horner reconstruction (`reconstruct`, `reconstruct_luroth`).
5. **`ceexp.constant`**: Prime-concatenation and Champernowne digit generators, Rosser–Schoenfeld prime sieving, and thread-safe divide-and-conquer digit conversions respecting `sys.get_int_max_str_digits()`.
6. **`ceexp.series` & `ceexp.residue`**: Block-wise unit-fraction series with certified accumulators and prime-concatenation residue arithmetic guarded by deterministic 12-base Miller–Rabin below $2^{64}$ and Baillie–PSW above $2^{64}$ (tested against the 79-bit pseudoprime of @SorensonWebster2017).
7. **`ceexp.benchmark` & `ceexp.cli`**: Exposes `ceexp certify`, `ceexp verify`, `ceexp bench`, and `ceexp order`.

Portable certificates round-trip cleanly via JSON (`certify_expansion` $\to$ `to_json()` $\to$ `from_json()` $\to$ `verify_certificate()`), preserving `schema_version=2`, effective `max_terms`, `guard`, and `guarantee_level` while `verify_certificate` re-certifies strictly against the stored rational interval bounds (`lo_num/den`, `hi_num/den`) and SHA-256 digests:

```python
from ceexp import ExpansionCertificate, certify_expansion, verify_certificate
cert = certify_expansion("engel", "235711131719")
payload = cert.to_json()
restored = ExpansionCertificate.from_json(payload)
res = verify_certificate(restored)
assert res.ok and restored.guarantee_level
```

# Performance and reproducible benchmarks

Running `paper/reproduce_joss_table.py --verify` (alongside `paper/reproduce_applications.py --verify` for the resampling and CODATA 2022 examples) measures local wall-clock timings on the host machine for comparison and deterministically verifies only hardware-independent outputs—input/term SHA-256 digests, certified term counts, and `float64`/`Decimal`/`mpmath` divergence indices—against `paper/expected_joss_results.json` (timings are not asserted across hardware). Baseline 1M-digit `stdlib` runs were executed single-threaded on an Intel Core i5-10300H @ 2.50 GHz (Linux x86_64), Python 3.12.3, `ceexp` core `v1.4.8` (`qa` tree `v1.5.0.dev0`), pure `stdlib` engine (no `gmpy2`), and `mpmath 1.2.1` on $N = 1{,}000{,}000$ decimal digits of $\mathcal{C}$ (`copeland_erdos_digits(1_000_000)` takes **0.140 s**; SHA-256 `d8ac8e89303c4476`), reporting **(a)** $K = 20$ pre-loaded terms, **(b)** full pre-loaded prefixes, and **(c)** end-to-end generation plus certification:

| Expansion | `float64` fails ($k$) | `Decimal(1000)` / `mpmath(1000)` ($k$) | (a) Top-20 pre-loaded (ms) | (b) Full pre-loaded (s) | (c) End-to-end top-20 / full | Certified (1M) | Full SHA-256 (prefix) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| Pierce | 7 | 73 / 73 | 0.71 | 4.903 | 145.66 ms / 5.044 s | 2,155 | `7b1a05b4bfb7b5c3` |
| Engel | 9 | 74 / 74 | 0.82 | 4.958 | 150.90 ms / 5.099 s | 2,136 | `ef6ac93dc5af850b` |
| Continued fraction | 16 | 947 / 948 | 0.79 | 18.798 | 158.48 ms / 18.939 s | 969,344 | `a44cc91f249e1515` |
| Lüroth | 21 | 1,186 / 1,186 | 0.74 | 6.720 | 148.65 ms / 6.861 s | 1,125,611 | `d9813403e4b8ad3d` |

Optional `gmpy2` (`ceexp[fast]`) produces bit-identical certified terms and SHA-256 digests (`2.994 s` for 1M-digit Lüroth; `3.000 s` for CF). On the `v1.5.0.dev0` (`qa` commit `3259532`, with 16-step continued-fraction block composition; Intel Core i5-10300H, Python 3.12.3, `gmpy2 2.3.2`), $N = 10^7$-digit stress runs certify all four expansions with `10–11 ms` 20-term query latency; counts, SHA-256 digests, and built-wheel hash parity are reproducible via `benchmarks/stress_10m_and_wheel.py --full-all`. To isolate peak resident set size (RSS) cleanly per algorithm without cross-run memory retention, each row below was measured in an independent subprocess on pre-loaded $10^7$-digit input:

| Expansion ($N = 10^7$, `gmpy2 2.3.2`) | Certified terms | Pre-loaded wall time | Peak RSS |
| :--- | ---: | ---: | ---: |
| Engel | 6,799 | 6.65 s | 107.2 MiB |
| Pierce | 6,787 | 6.55 s | 106.1 MiB |
| Continued fraction | 9,701,394 | 31.29 s | 259.6 MiB |
| Lüroth | 11,254,679 | 31.12 s | 207.6 MiB |

# Research impact and verification

`ceexp` underpins four companion manuscripts (`paper/`–`paper4/`). Its suite of over 155 standard-library `unittest` tests (unit, property, differential, and cross-discovery tests, plus `ruff`, strict `mypy`, and CI research-verification gates) checks eight OEIS reference sequences in `tests/test_reference.py`: **six expansion-term checks**—Engel of $\pi$ (A006784) and $\sqrt{2}$ (A028254), Pierce of $\sqrt{2}-1$ (A006275), greedy Egyptian of Catalan's constant (A118323), Lüroth of $e-2$ (A262597), and continued fraction of $\mathcal{C}$ (A030168)—and **two prime-concatenation digit/count checks**—decimal digits of $\mathcal{C}$ (A033308) and cumulative prime digit counts (A068670). Beyond certifying 2,136 Engel, 2,155 Pierce, and 20 greedy Egyptian terms of $\mathcal{C}$ (the 20th exceeding 411,255 digits), `ceexp` enabled the three-regime Pierce–Engel perturbation classification, unconditional non-convergence of prime-concatenation quadratic-residue proportions via prime-cluster estimates [@Maynard2016], the general Lüroth perturbation theorem predicting all nine Champernowne anomalies with zero error, the $\mathbb{Q}((t))$ quasipolynomial–jump/run dichotomy, doubly-exponential Lüroth trap manifolds, and $\mathcal{P}_b$-adic residue extinction laws. Releases are archived on Zenodo (`10.5281/zenodo.24693622`) with PyPI provenance attestations.

# AI usage disclosure

The Gemini-family / Antigravity AI coding assistant was used during `ceexp` development for boilerplate module refactoring, `unittest` and property-test scaffolding, JSON certificate and CLI plumbing, benchmark script drafting, and editorial copy-editing of this manuscript. All mathematical theorems, interval-certification invariants, formal $\mathbb{Q}((t))$ proofs, benchmark methodology, and verification suites were designed, reviewed, and independently verified by the author—who takes full responsibility for all code and text—against exact rational oracles, OEIS reference sequences, `ruff`/`mypy` checks, and deterministic SHA-256 reproduction tests.

# Acknowledgements

The author thanks the maintainers of the On-Line Encyclopedia of Integer Sequences (OEIS) and the open-source Python, GMP, and `gmpy2` communities for foundational tools and reference datasets.

# References
