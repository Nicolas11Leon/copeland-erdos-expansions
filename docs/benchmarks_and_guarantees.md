# Mathematical Guarantees, Software Architecture, and Benchmarks

This document preserves the complete mathematical guarantees, module-level architecture, JSON certificate round-trip example, and reproducible 1M-digit and 10M-digit benchmark tables supporting the JOSS manuscript ([`paper/paper.md`](../paper/paper.md)).

## Mathematical guarantees and interval-cylinder invariants

An $N$-digit base-$b$ prefix defines the exact rational enclosure $[L, U] = [m/b^N, (m+1)/b^N]$. Comparing the expansions of $L$ and $U$ certifies a common prefix $w$ for **all** $x \in [L, U]$ whenever every prefix cylinder $\{x : \operatorname{prefix}(x) \supseteq w\}$ is an interval. Piecewise strict monotonicity on cylinder branches is a sufficient condition guaranteeing this interval-cylinder property inductively (preserving connectedness) and is satisfied by all five built-in maps (Engel, Pierce, Lüroth, regular continued fractions, and greedy Egyptian fractions). For arbitrary custom maps (`v1.5.0+`), callers pass `expansion=None` with an exact `interval_certifier(lo, hi, max_terms)` callable; passing a custom `expansion` directly emits a `UserWarning` unless `assume_interval_cylinders=True` is set.

## Software architecture

`ceexp` organizes nine modules under `src/ceexp/`:

1. **`ceexp.expansions`**: Implements `engel`, `pierce`, `luroth`, `continued_fraction`, and `greedy_egyptian`, wrapped by `certified_interval` and `certified_base_interval`, plus `detect_constant_runs` and `detect_periodic_echoes`. To eliminate $O(N^2)$ division bottlenecks, `certified_interval` uses divide-and-conquer recursive affine block certification (with upward map reuse and exact width propagation $T(\mathrm{hi}) = T(\mathrm{lo}) + \alpha(\mathrm{hi} - \mathrm{lo})$) for Engel, Pierce, and Lüroth, and recursive $2 \times 2$ unimodular matrix half-GCD certification for continued fractions, retaining single-pass kernels as differential-testing oracles. Bounded queries (`max_terms=K`) apply adaptive prefix-doubling ($32 \to 64 \to \dots$) preserving strict outward containment.
2. **`ceexp.certificate`**: Exports frozen, JSON-serializable `ExpansionCertificate` artifacts (`certify_expansion`, `certify_rational_interval`, `verify_certificate`) using a versioned schema (`schema_version=2`) that carries exact rational interval bounds and preserves effective `max_terms`, `guard`, and explicit `guarantee_level` provenance alongside engine-independent SHA-256 digests (`terms_sha256`, `interval_sha256`) across `stdlib` and `gmpy2` for stateless re-certification—distinguishing strict maximal verification under `strict_maximal=True` (`NON_MAXIMAL_PREFIX`) from the historical prefix-certified compatibility contract (`OK_PREFIX_CERTIFIED`).
3. **`ceexp.laurent`**: Exact rational series arithmetic in $\mathbb{Q}((t))$ (`fractions.Fraction`) with automatic precision doubling for $N(t)/D(t)$ and strict indeterminacy checks for truncated prefixes (`formal_pierce_tree`, `formal_engel_tree`, `formal_luroth_tree`, `formal_rational_tree`).
4. **`ceexp.verify`**: OEIS b-file verification (`verify_bfile`) returning explicit statuses (`OK`, `PARTIAL`, `MISMATCH`, `INDEX_ERROR`, `EMPTY`) and outward-rounded integer Horner reconstruction (`reconstruct`, `reconstruct_luroth`).
5. **`ceexp.constant`**: Prime-concatenation and Champernowne digit generators, Rosser–Schoenfeld prime sieving, and thread-safe divide-and-conquer digit conversions respecting `sys.get_int_max_str_digits()`.
6. **`ceexp.series` & `ceexp.residue`**: Block-wise unit-fraction series with certified accumulators and prime-concatenation residue arithmetic guarded by deterministic 12-base Miller–Rabin below $2^{64}$ and Baillie–PSW above $2^{64}$ (tested against the 79-bit pseudoprime of Sorenson and Webster, 2017).
7. **`ceexp.benchmark` & `ceexp.cli`**: Exposes `ceexp certify`, `ceexp verify`, `ceexp bench`, and `ceexp order`.

### Portable certificate round-trip

```python
from ceexp import ExpansionCertificate, certify_expansion, verify_certificate

cert = certify_expansion("engel", "235711131719")
payload = cert.to_json()
restored = ExpansionCertificate.from_json(payload)
res = verify_certificate(restored)
assert res.ok and restored.guarantee_level
```

## Applied interval-certification examples (`paper/reproduce_applications.py --verify`)

- **Polyphase audio resampling ($44.1 \to 48\,\text{kHz}$, max denominator $160$, nominal ratio $r = 160/147$):** Using a custom `interval_certifier` (with `expansion=None`) inside `certify_rational_interval`, the single-ratio tolerance model $[r(1-\varepsilon),\, r(1+\varepsilon)]$ preserves `160/147` up to the symmetric Farey-midpoint threshold $3125/113 \approx 27.655\,\text{ppm}$ (certifying `(160, 147)` at $\pm 5$ and $\pm 20\,\text{ppm}$, and returning `()` at $\pm 50\,\text{ppm}$ due to divergence between `160/147` and `123/113`). Under an independent two-clock model $[r(1-p)/(1+p),\, r(1+p)/(1-p)]$, the tie threshold drops to $10^6/72{,}321 \approx 13.83\,\text{ppm}$ per clock, so at $\pm 20\,\text{ppm}$ the two-clock model already returns `()`.
- **CODATA 2022 $1\sigma$ uncertainty intervals:** Applying `certify_rational_interval("continued_fraction", lo, hi)` to the **fractional-part** $1\sigma$ intervals of $1/\alpha - 137$ ($137.035999177 \pm 0.000000021 - 137$) and $m_p/m_e - 1836$ ($1836.152673426 \pm 0.000000032 - 1836$) certifies `(0, 27, 1, 3, 1, 1)` and `(0, 6, 1, 1, 4, 1, 1)` on the fractional parts—corresponding to 5 and 6 certified positive partial quotients after the integer parts $a_0 = 137$ and $a_0 = 1836$, respectively—and stops where endpoint divergence reflects measurement uncertainty.

## Performance and reproducible benchmarks

Running `PYTHONPATH=src python3 paper/reproduce_joss_table.py --verify` (alongside `PYTHONPATH=src python3 paper/reproduce_applications.py --verify`) measures local wall-clock timings on the host machine and deterministically verifies all hardware-independent outputs—input/term SHA-256 digests, certified term counts, and `float64`/`Decimal`/`mpmath` divergence indices—against `paper/expected_joss_results.json`.

Baseline 1M-digit `stdlib` runs were executed single-threaded on an Intel Core i5-10300H @ 2.50 GHz (Linux x86_64), Python 3.12.3, pure `stdlib` engine (no `gmpy2`), and `mpmath 1.2.1` on $N = 1{,}000{,}000$ decimal digits of $\mathcal{C}$ (`copeland_erdos_digits(1_000_000)` takes **0.140 s**; SHA-256 `d8ac8e89303c4476`), reporting **(a)** $K = 20$ pre-loaded terms, **(b)** full pre-loaded prefixes, and **(c)** end-to-end generation plus certification:

| Expansion | `float64` fails ($k$) | `Decimal(1000)` / `mpmath(1000)` ($k$) | (a) Top-20 pre-loaded (ms) | (b) Full pre-loaded (s) | (c) End-to-end top-20 / full | Certified (1M) | Full SHA-256 (prefix) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| Pierce | 7 | 73 / 73 | 0.71 | 4.903 | 145.66 ms / 5.044 s | 2,155 | `7b1a05b4bfb7b5c3` |
| Engel | 9 | 74 / 74 | 0.82 | 4.958 | 150.90 ms / 5.099 s | 2,136 | `ef6ac93dc5af850b` |
| Continued fraction | 16 | 947 / 948 | 0.79 | 18.798 | 158.48 ms / 18.939 s | 969,344 | `a44cc91f249e1515` |
| Lüroth | 21 | 1,186 / 1,186 | 0.74 | 6.720 | 148.65 ms / 6.861 s | 1,125,611 | `d9813403e4b8ad3d` |

Head-to-head `v2.0.0` (v8 audit) `10^6`-digit $\mathcal{C}$ comparison (`stdlib` vs. `gmpy2 2.3.2`, Python `3.12.3`, Linux x86_64) confirms bit-identical term counts and SHA-256 digests across both backends with `2.4x`–`12.9x` acceleration:

| Expansion ($\mathcal{C}$, $10^6$ digits) | `stdlib` wall time | `gmpy2 2.3.2` wall time | Speedup | Certified terms |
| :--- | ---: | ---: | ---: | ---: |
| Engel | `4.63 s` | `0.36 s` | `12.9x` | 2,136 |
| Continued fraction | `17.15 s` | `2.25 s` | `7.6x` | 969,344 |
| Lüroth | `6.58 s` | `2.79 s` | `2.4x` | 1,125,611 |

Optional `gmpy2` (`ceexp[fast]`) produces bit-identical certified terms and SHA-256 digests. On $N = 10^7$-digit stress runs (`gmpy2 2.3.2`, Intel Core i5-10300H, Python 3.12.3), all four expansions achieve `10–11 ms` 20-term query latency; counts, SHA-256 digests, and built-wheel hash parity are reproducible via `benchmarks/stress_10m_and_wheel.py --full-all`. Each row below was measured in an independent subprocess on pre-loaded $10^7$-digit input to isolate peak RSS:

| Expansion ($N = 10^7$, `gmpy2 2.3.2`) | Certified terms | Pre-loaded wall time | Peak RSS |
| :--- | ---: | ---: | ---: |
| Engel | 6,799 | 6.65 s | 107.2 MiB |
| Pierce | 6,787 | 6.55 s | 106.1 MiB |
| Continued fraction | 9,701,394 | 31.29 s | 259.6 MiB |
| Lüroth | 11,254,679 | 31.12 s | 207.6 MiB |

Release `4.0.0` against `3.0.1`, each with its own `ceexp-core` (`benchmarks/bench_release.py --baseline v3.0.1`: 16 public calls, each in a fresh process, median of 15, Intel Core i5-10300H, Python 3.12.3): from 1.00× to 2.61× less time (`compute.pi.digits(100_000)` 107 ms → 48.1 ms, `zeta_interval(3, digits=1_000)` 65.4 ms → 30.6 ms, `analyze_modular_thermometer(range(1, 200_001), base=10)` 119 ms → 45.6 ms), with the same SHA-256 digest of every result under all eight configurations; the kernels alone take from 2.20× to 69.0× less (`benchmarks/results/telemetry_v4.0.0.md`). The full tables, peak memory included, are in the section "Release 4.0 Against `v3.0.1`" of [`docs/native/contract.md`](native/contract.md), and the calibrated thresholds of the integer engine in `benchmarks/results/calibration_x86_64.md` and `calibration_aarch64.md`.

Release `4.1.0` against `4.0.0`, each with its own `ceexp-core`, in a final run at rest (`benchmarks/ab_release.py` and `benchmarks/ab_telemetry.py`, protocol A5.2: 11 rounds, one fresh process per run, an A/A control; Intel Core i5-10300H, Python 3.12.3; [`release_4.1.0_vs_4.0.0.md`](../benchmarks/results/release_4.1.0_vs_4.0.0.md)): the same SHA-256 digest of every result of the 16 public calls under all eight configurations, and the same fingerprint at every point of `telemetry.rs`. With `ceexp-core`, `expansions` takes 0.831 of the time of `4.0.0` (0.879 with gmpy2 as well); the other cells take from 0.975 to 1.008, except `records` (1.023 to 1.033 in three configurations). Among the kernels, `rad_batch` takes 0.620 and `certify_rec_cf` 0.923 of their `4.0.0` time, and three points of `telemetry.rs` stay above 1.01 at both the best and the median (`from_dec` at 1,000 digits, `zeta_em_cold`, `pi_interval`). The peaks rise by at most 0.32 MiB, mostly from the import of the larger package.

Release `4.2.0` against `4.1.0`, each with its own `ceexp-core`, in a final run at rest under the same protocol and on the same machine ([`release_4.2.0_vs_4.1.0.md`](../benchmarks/results/release_4.2.0_vs_4.1.0.md)): the same SHA-256 digest of every result of the 16 public calls under all eight configurations, against `4.1.0` and against `4.0.0`, and the same fingerprint at every point of `telemetry.rs`. On one CPU, 62 of the 64 cells take at most 1.01 of the time of `4.1.0`, and with 8 threads 57: `records` takes 0.014 to 0.118 of it, `algebraic` 0.016 to 0.035, `ln` 0.12 and `digits` 0.68 to 0.69 with `ceexp-core`, `expansions` 0.72 with both backends, and `pi` 0.87 to 0.91. Two cells stay above 1.01 in every run, `concatenation` (1.037) and `padding` (1.027) in pure Python, with unchanged code: the report shows that they follow the memory layout of the process. No point of `telemetry.rs` stays above 1.01 at both the best and the median once repeated, besides one step of a nanosecond clock; `zeta_em_cold` and `pi_interval` are back at the time of `4.0.0`, and `from_dec` at 1,000 digits stays 1 % above it. The peaks are 0.29 MiB higher at the median, as the import of a larger package, and 9.8 to 12.5 MiB lower for `records`. A block query on a certificate of `10^7` terms takes 24.5 ms on `stdlib` and 6.5 ms on `rust` at the median (blocks of 100,000 terms), as in `4.1.0`; the slowest of the run took 48.6 and 9.2 ms. `NLPReal.digits` from 10,000 to 100,000 places is 13× to 18× faster on elementary functions and 1.67× to 1.84× on roots, and takes as long on sums and products of `pi`, `e` and `ln2`. On the aarch64 runners of GitHub, three runs of the same comparison are in the report too.

Release `4.2.1` against `4.2.0`, each with its own `ceexp-core`, under the same protocol and on the same machine, with other programs in use and every disturbed round repeated ([`release_4.2.1_vs_4.2.0.md`](../benchmarks/results/release_4.2.1_vs_4.2.0.md)): the same SHA-256 digest of every result of the 16 public calls under the four configurations of `3.0.1`, `4.0.0`, `4.1.0`, `4.2.0` and `4.2.1`, and the same fingerprint at every point of `telemetry.rs`. With 8 threads and on one CPU, 63 of the 64 cells take at most 1.01 of the time of `4.2.0`: without `ceexp-core`, `padding` takes 0.34 to 0.35 of it, `concatenation` 0.41 to 0.42 and `pi` 0.69 to 0.70; with it, `radical_embedding` takes 0.91 to 0.92 and `algebraic` 0.93 to 0.94. The other is `primes` with both backends, 1.014 with 8 threads and 1.012 on one CPU: its code is that of `4.2.0`, and in a process that imports only `ceexp.generators` the same comparison reads 0.975. In `telemetry.rs` the gcd takes 0.64, 0.76 and 0.92 of the time at 1,000, 10,000 and 100,000 digits, and the bytes of an integer 0.39 to 0.58; one point stays above 1.01 at both the best and the median, `rad_batch` (1.033), which follows the place of the same instructions in the binary. No row of the integer engine is slower than `dashu-int`, the engine of `3.0.1`, by more than 1 % on this machine ([`engine_bench_v4.2.1.md`](../benchmarks/results/engine_bench_v4.2.1.md)). The modular thermometer without `ceexp-core` needs 41 MiB less, and the other peaks are 0.1 to 0.4 MiB higher, by the import. The report also has Linux aarch64, two more x86_64 processors, the latencies of the block queries and the machines with little memory.

## Comparison with general-purpose interval libraries (`paper/benchmark_comparison.py`)

`ceexp` complements `gmpy2`, `mpmath`, FLINT/Arb, SymPy, and PARI/GP by pairing exact base-$b$ cylinder enclosures with balanced-tree affine composition and $2 \times 2$ unimodular half-GCD certification. In live measurements on $\mathcal{C}$ (`paper/benchmark_comparison.py`, Python 3.12), naive iterative interval evaluation in `mpmath.iv` requires `57.93 ms` for $N=1{,}000$ Lüroth digits versus `2.40 ms` (`stdlib`) and `1.96 ms` (`gmpy2`) in `ceexp`. Against `python-flint` (`flint.arb`), `ceexp` scales from `3.28 ms` (`stdlib`) / `1.18 ms` (`gmpy2`) vs. `13.49 ms` (`flint.arb`) at $N=10^4$ Pierce digits to `111.72 ms` (`stdlib`) / `17.64 ms` (`gmpy2`) vs. `1072.57 ms` (`flint.arb`) at $N=10^5$ Pierce digits (`9.6x`–`60.8x` faster than iterative `arb` stepping due to $O(N^2)$ loop cost versus `ceexp`'s divide-and-conquer blocks):

| Capability / Benchmark ($\mathcal{C}$) | `ceexp` (`stdlib` / `gmpy2`) | `python-flint` (`arb`) | `mpmath` (`mpf`/`iv`) | `PARI/GP` |
| :--- | :--- | :--- | :--- | :--- |
| Certified Engel / Pierce / Lüroth / Egyptian | Built-in (`10^6+` digits) | Manual outward loop only | Manual `iv` loop only | Not built-in |
| Certified CF from finite base-$b$ prefix | Unimodular half-GCD | Manual ball `contfrac` | No built-in certifier | `contfrac` (float/real) |
| Formal $\mathbb{Q}((t))$ Laurent branching | Built-in (`ceexp.laurent`) | Polynomial/series only | No | `Laurent` series only |
| Tamper-evident JSON & OEIS `verify_bfile` | `schema_version=2` + SHA-256 | No | No | No |
| $N=10^4$ CF / $N=10^5$ Pierce runtime | `20.6 / 111.7 ms` (`11.5 / 17.6 ms` `gmpy2`) | `347.3 / 1072.6 ms` | `O(N^2)` unpractical | Not built-in |
