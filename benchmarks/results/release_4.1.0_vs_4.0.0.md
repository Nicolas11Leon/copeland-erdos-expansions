# Release 4.1.0 against 4.0.0 (x86_64)

The final run at rest before the tag of `v4.1.0` (B5.3 part 3, #365). It compares the release tree at `2190545` (PR #409, which carries #407 and #408) with the tag `v4.0.0` (`38ee982`), on 21 December 2026 from 09:06 to 09:39 (UTC−5). It measures again the points that earlier runs left open:

- `isqrt` at `10^5` digits and `mul` at `10^6` digits, from #400;
- `from_dec` at 1,000 digits, from #408;
- the tails of the block latency of B3.2 at `10^7` terms, from #403.

It is also the last comparison of the cycle against 4.0.0 (rule 3 of `docs/plans/BACKLOG_V4_1.md`, protocol A5.2).

## Verdict

| Check | Result |
| :--- | :--- |
| Same results | **Met.** All 40 points of `telemetry.rs` keep their fingerprint in every run. Each of the 16 public calls returns one SHA-256 across its 8 configurations: 4 backends × 2 versions (§2, §3.1). |
| No regression in `telemetry.rs` (A5.2, threshold 1.01) | **Met at 32 of 40 points.** The A/A of the best runs from 0.985 to 1.025. `isqrt` at `10^5` (1.000) and `mul` at `10^6` (0.994) are settled. The other eight points are above 1.01 at the best: apparent regressions, which this run did not repeat. Five of them are at or below 1.01 at the median. Three are above at both: `from_dec` at 1,000 digits (1.012, 1.019), `zeta_em_cold` (1.010, 1.027) and `pi_interval` (1.013, 1.014) (§2.2). |
| No regression in the time of the public calls | **Met in 61 of 64 cells**, from 0.831 (`expansions` with `ceexp-core`) to 1.008. `records` is above 1.01 in three configurations, from 1.023 to 1.033 (§3.2). |
| No regression in the peak of the public calls | **Met in 60 of 64 cells.** The four cells above 1.01 are 0.23 to 0.32 MiB higher. Most of it comes from the import of the package, which takes 0.18 MiB more at the median over the 64 cells. The growth during the call is the same in three of them, and 0.125 MiB larger in the fourth (§3.3). |
| DoD of B3.2: a block of a `10^7`-term certificate verified in under 50 ms on `stdlib` and `rust` | **Met.** The slowest of 768 queries per backend took 40.6 ms on `stdlib` (one-shot, blocks of 100,000 terms) and 7.0 ms on `rust` (§4). |

Four deviations remain, each recorded here as measured:

- `from_dec` at 1,000 digits is 11 ns slower per call (0.899 → 0.910 µs). This is its third run above 1.01: both A5.2 runs of #408 measured 1.022 against `qa`, with equivalent machine code at other offsets.
- `zeta_em_cold` and `pi_interval` are 1.0–1.3 % slower at the best, and 1.4–2.7 % at the median. G-E1 measured them at 1.005 and 0.999 against 4.0.0, and #408 at 1.000 and 0.981 against `qa`.
- `records` is 2.3–3.3 % slower in three configurations, as in the second run of #408 against `qa`. A check under load suggests that part of it follows the length of the path the package is imported from, and that another part stays with `ceexp-core` alone. Its noise is too wide to settle either (§3.2).

Protocol A5.2 confirms an apparent regression by a repetition. No point was repeated after this run. `from_dec` at 1,000 digits was also above 1.01 in both A5.2 runs of #408 against `qa`, and `records` in the second.

## 1. Method

**Machine and software.**
- Intel Core i5-10300H (Comet Lake, 4 cores, 8 threads): BMI2, ADX, AVX2 and FMA, no AVX-512, so the kernels run at level `avx2`. Linux 7.0, a pool of 8 threads.
- Python 3.12.3 with gmpy2 2.3.2, rustc and cargo 1.100.0.

**At rest.** The author closed Antigravity and the browser, and the load average was 0.70 at the start. No build or test ran during the measurements.

**Builds.** Each tree is built with the settings of the `release` profile (`codegen-units = 1`, `lto = "thin"`), with `--locked`, into a profile of its own: `fr400` for `v4.0.0` (from a `git archive` of the tag) and `b53` for 4.1.0. Two artifacts per tree:
- the example `telemetry` of `ceexp_core`;
- `ceexp_py` with `--features pyo3/extension-module`. Its library goes, as `_native.abi3.so`, into a folder `ceexp_core/` next to the Python files of the package, the layout of maturin. The two packages report `4.0.0` with contract 10 and `4.1.0` with contract 13.

**Protocol A5.2.**
- 11 rounds, seed 20261222. Each round runs every build in a fresh process, in a new random order.
- Each point takes the best of its rounds. A ratio 4.1.0 / 4.0.0 above 1.01 is an apparent regression, to be confirmed by a repetition.
- Every round also runs 4.0.0 a second time. The ratio of that run to the first, the A/A control, shows how far the noise reaches at each point.

**Public calls.** `benchmarks/ab_release.py` runs the 16 workloads of `benchmarks/bench_release.py`. Each version runs under four configurations: pure Python, `+gmpy2`, `+rust` and `+rust+gmpy2`. `MALLOC_MMAP_THRESHOLD_=131072` is set on both sides, so that the dynamic threshold of glibc does not move the peaks (#396).

**Block latency (B3.2).** The input is the 10,000,000 continued-fraction terms of 10.5 million digits of Copeland–Erdős, certified once with gmpy2 (49 s) and kept in a pickle. The loop is that of `benchmarks/bench_ceexp_block_latency.py`, which certifies on the backend it measures and would take over 12 minutes on `stdlib`. Each run does the following at blocks of 50,000 and of 100,000 terms:
- write the container;
- open a reader five times;
- verify 64 random blocks (seed 20261219) twice: on the open reader, and one-shot through `verify_ceexp_block` with the Merkle root pinned;
- at 100,000 only, read the whole container back with `from_ceexp`.

There are three runs per backend.

## 2. Telemetry (`rust/ceexp_core/examples/telemetry.rs`)

### 2.1 Every point

Times are the best of 11 rounds. Bold marks a ratio above 1.01.

| group | point | size | 4.0.0 best (µs) | 4.1.0 best (µs) | best ratio | A/A | median ratio | A/A |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| int | `conv` | 1,000 | 0.075 | 0.071 | 0.947 | 1.000 | 0.948 | 1.000 |
| int | `mul` | 1,000 | 1.262 | 1.251 | 0.991 | 0.988 | 0.999 | 0.995 |
| int | `sqr` | 1,000 | 0.831 | 0.824 | 0.992 | 0.999 | 1.001 | 0.999 |
| int | `divrem` | 1,000 | 2.228 | 2.239 | 1.005 | 1.018 | 1.002 | 0.994 |
| int | `gcd` | 1,000 | 20.6 | 20.5 | 0.995 | 0.993 | 1.003 | 0.999 |
| int | `isqrt` | 1,000 | 2.030 | 2.013 | 0.992 | 1.002 | 0.994 | 1.000 |
| int | `from_dec` | 1,000 | 0.899 | 0.910 | **1.012** | 0.993 | **1.019** | 0.997 |
| int | `to_dec` | 1,000 | 5.198 | 5.127 | 0.986 | 0.997 | 1.000 | 1.000 |
| int | `conv` | 10,000 | 0.481 | 0.459 | 0.954 | 1.000 | 0.931 | 0.998 |
| int | `mul` | 10,000 | 44.1 | 44.3 | 1.005 | 1.005 | 0.998 | 0.997 |
| int | `sqr` | 10,000 | 29.1 | 29.3 | 1.008 | 1.001 | 1.005 | 1.001 |
| int | `divrem` | 10,000 | 90.7 | 92.2 | **1.015** | 1.009 | 0.998 | 0.995 |
| int | `gcd` | 10,000 | 735.4 | 729.6 | 0.992 | 0.985 | 0.992 | 0.998 |
| int | `isqrt` | 10,000 | 63.1 | 64.1 | **1.015** | 1.001 | 1.002 | 0.999 |
| int | `from_dec` | 10,000 | 64.1 | 63.2 | 0.986 | 0.985 | 1.002 | 1.000 |
| int | `to_dec` | 10,000 | 131.6 | 134.0 | **1.019** | 0.996 | 1.001 | 1.001 |
| int | `conv` | 100,000 | 5.215 | 5.093 | 0.977 | 0.996 | 0.988 | 1.012 |
| int | `mul` | 100,000 | 572.4 | 571.4 | 0.998 | 0.990 | **1.023** | 0.993 |
| int | `sqr` | 100,000 | 438.4 | 436.2 | 0.995 | 0.997 | 0.999 | 0.996 |
| int | `divrem` | 100,000 | 3,196 | 3,237 | **1.013** | 1.025 | 1.000 | 1.001 |
| int | `gcd` | 100,000 | 20,386 | 20,205 | 0.991 | 1.010 | 0.994 | 1.000 |
| int | `isqrt` | 100,000 | 2,405 | 2,404 | 1.000 | 1.002 | 1.004 | 1.006 |
| int | `from_dec` | 100,000 | 2,266 | 2,243 | 0.990 | 1.001 | 0.997 | 1.003 |
| int | `to_dec` | 100,000 | 4,028 | 4,063 | 1.009 | 1.013 | 1.002 | 1.000 |
| int | `conv` | 1,000,000 | 58.2 | 57.0 | 0.979 | 0.997 | 0.978 | 0.990 |
| int | `mul` | 1,000,000 | 5,085 | 5,055 | 0.994 | 0.986 | 0.971 | 1.003 |
| int | `sqr` | 1,000,000 | 3,747 | 3,727 | 0.995 | 1.003 | 0.967 | 0.984 |
| int | `divrem` | 1,000,000 | 51,950 | 51,379 | 0.989 | 1.005 | **1.011** | 1.001 |
| int | `gcd` | 1,000,000 | 444,569 | 438,243 | 0.986 | 0.997 | 1.003 | 0.998 |
| int | `isqrt` | 1,000,000 | 46,057 | 44,272 | 0.961 | 0.988 | 1.002 | 1.006 |
| int | `from_dec` | 1,000,000 | 28,747 | 28,710 | 0.999 | 1.023 | **1.014** | 1.011 |
| int | `to_dec` | 1,000,000 | 100,506 | 101,831 | **1.013** | 1.004 | 1.010 | 0.998 |
| kernel | `zeta_em_cold` | 3,000 | 624,572 | 630,849 | **1.010** | 1.001 | **1.027** | 1.000 |
| kernel | `zeta_em_warm` | 3,000 | 389,974 | 392,787 | 1.007 | 0.987 | 1.002 | 1.002 |
| kernel | `rad_batch` | 2,000,000 | 7,367 | 4,571 | 0.620 | 1.003 | 0.620 | 1.002 |
| kernel | `modular_thermometer` | 200,000 | 68,341 | 67,926 | 0.994 | 1.006 | 1.005 | 0.990 |
| kernel | `primes_up_to` | 100,000,000 | 33,060 | 32,717 | 0.990 | 1.000 | 0.986 | 0.999 |
| kernel | `pi_interval` | 1,000,000 | 123,413 | 124,988 | **1.013** | 1.000 | **1.014** | 0.991 |
| kernel | `certify_rec_cf` | 100,000 | 33,406 | 30,819 | 0.923 | 1.003 | 0.916 | 1.000 |
| kernel | `power_residue_batch` | 500,000 | 3,490 | 3,502 | 1.003 | 0.999 | 1.001 | 1.000 |

### 2.2 The points above 1.01

**The two points of #400 are settled.** `isqrt` at `10^5` digits: 0.9996 (A/A 1.0025). `mul` at `10^6`: 0.9940 (A/A 0.9855).

**Five points are above 1.01 at the best, and back at or below it at the median:** `divrem` at `10^4` (1.016, then 0.998), `isqrt` at `10^4` (1.015, then 1.002), `to_dec` at `10^4` (1.019, then 1.001), `divrem` at `10^5` (1.013, then 1.000, with an A/A of 1.025) and `to_dec` at `10^6` (1.013, then 1.010).

**Three points are above 1.01 at the median only:** `mul` at `10^5` (0.998 at the best, 1.022 at the median), `divrem` at `10^6` (0.989, 1.011) and `from_dec` at `10^6` (0.999, 1.014, with a median A/A of 1.011).

**Three points are above 1.01 at both:**

- **`from_dec` at 1,000 digits:** 0.899 → 0.910 µs, 1.012 at the best and 1.019 at the median (A/A 0.993 and 0.997). Both A5.2 runs of #408 measured it at 1.022 against `qa`, so it came with #408, which moved the integer engine to `ceexp-bigint`. Its path compiles to equivalent machine code, laid out at other offsets: 267 instructions in `parse_chunks` against 275 in `qa`, with the same indirect calls (#408). From `10^4` to `10^6` digits, `from_dec` is at 0.986 to 0.999 at the best.
- **`zeta_em_cold` at 3,000:** 624.6 → 630.8 ms, 1.010 at the best and 1.027 at the median (A/A 1.001 and 1.000). `zeta_em_warm`, which repeats the same sums after the first call, is at 1.007 and 1.002.
- **`pi_interval` at `10^6`:** 123.4 → 125.0 ms, 1.013 at the best and 1.014 at the median (A/A 1.000 and 0.991).

Their own code is that of 4.0.0. `zeta.rs` is unchanged, and `constants.rs` and `bin_interval.rs` each gain one error conversion at the new crate boundary (`map_err(KernelError::from)`). They run on the integer engine, which 4.1.0 changed (B1.2, B1.3) and moved to `ceexp-bigint` (#408). Earlier runs did not put them above 1.01:

| kernel | G-E1, `qa` against 4.0.0 (#396) | B5.3, against `qa` (#408) |
| :--- | ---: | ---: |
| `zeta_em_cold` | 1.005 | 1.000 |
| `pi_interval` | 0.999 | 0.981 |

G-E1 ran on a loaded machine, where 4.0.0 took 632.9 and 126.2 ms against 624.6 and 123.4 ms here. The same source took up to 2.2 % longer in that run.

## 3. Public calls (`benchmarks/ab_release.py`)

### 3.1 Results

Each of the 16 workloads returned one SHA-256 in all its runs: 11 rounds of 12 runs, the two versions and the A/A run of 4.0.0, each under its four configurations.

### 3.2 Time

Times are the best of 11 rounds, in seconds. Peaks are the lowest of the rounds, in MiB.

| workload | configuration | 4.0.0 best (s) | 4.1.0 best (s) | 4.1.0 / 4.0.0 best | A/A best | 4.1.0 / 4.0.0 median | peak 4.0.0 (MiB) | peak 4.1.0 (MiB) | peak 4.1.0 / 4.0.0 | A/A peak | runs |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `digits` | pure Python | 0.1240 | 0.1231 | 0.993 | 0.997 | 1.001 | 25.9 | 26.0 | 1.006 | 0.999 | 11 |
| `digits` | +gmpy2 | 0.1248 | 0.1226 | 0.983 | 0.987 | 1.008 | 30.3 | 30.5 | 1.004 | 1.001 | 11 |
| `digits` | +rust | 0.0051 | 0.0051 | 0.998 | 0.996 | 1.000 | 24.9 | 24.9 | 1.000 | 0.998 | 11 |
| `digits` | +rust+gmpy2 | 0.0051 | 0.0051 | 1.002 | 1.001 | 1.007 | 29.4 | 29.6 | 1.009 | 1.002 | 11 |
| `expansions` | pure Python | 0.7395 | 0.7389 | 0.999 | 1.003 | 1.000 | 24.6 | 24.7 | 1.004 | 0.995 | 11 |
| `expansions` | +gmpy2 | 0.2408 | 0.2399 | 0.996 | 1.004 | 0.993 | 29.5 | 29.7 | 1.006 | 1.001 | 11 |
| `expansions` | +rust | 0.1731 | 0.1438 | 0.831 | 1.004 | 0.827 | 28.4 | 28.2 | 0.993 | 0.999 | 11 |
| `expansions` | +rust+gmpy2 | 0.1977 | 0.1738 | 0.879 | 1.000 | 0.880 | 33.2 | 33.2 | 1.000 | 1.001 | 11 |
| `pi` | pure Python | 0.6933 | 0.6943 | 1.001 | 1.002 | 0.998 | 24.0 | 24.0 | 1.002 | 1.000 | 11 |
| `pi` | +gmpy2 | 0.6967 | 0.6965 | 1.000 | 1.000 | 0.990 | 28.5 | 28.5 | 1.000 | 1.000 | 11 |
| `pi` | +rust | 0.0510 | 0.0503 | 0.988 | 0.967 | 1.009 | 23.5 | 23.6 | 1.007 | 0.999 | 11 |
| `pi` | +rust+gmpy2 | 0.0513 | 0.0502 | 0.978 | 1.004 | 0.992 | 28.1 | 28.3 | 1.008 | 0.988 | 11 |
| `ln` | pure Python | 0.6718 | 0.6738 | 1.003 | 1.001 | 0.996 | 20.5 | 20.8 | 1.015 **>1 %** | 0.999 | 11 |
| `ln` | +gmpy2 | 0.6718 | 0.6688 | 0.996 | 1.005 | 1.003 | 25.0 | 25.1 | 1.006 | 1.002 | 11 |
| `ln` | +rust | 0.0475 | 0.0477 | 1.005 | 1.000 | 1.003 | 21.4 | 21.7 | 1.011 **>1 %** | 1.000 | 11 |
| `ln` | +rust+gmpy2 | 0.0471 | 0.0473 | 1.004 | 1.000 | 1.000 | 26.0 | 26.2 | 1.006 | 0.999 | 11 |
| `zeta` | pure Python | 0.3364 | 0.3331 | 0.990 | 1.004 | 0.997 | 22.3 | 22.5 | 1.011 **>1 %** | 1.005 | 11 |
| `zeta` | +gmpy2 | 0.2822 | 0.2803 | 0.993 | 1.002 | 0.999 | 27.3 | 27.3 | 1.000 | 0.992 | 11 |
| `zeta` | +rust | 0.0285 | 0.0286 | 1.005 | 0.989 | 1.005 | 23.5 | 23.4 | 0.999 | 0.999 | 11 |
| `zeta` | +rust+gmpy2 | 0.0285 | 0.0287 | 1.008 | 1.001 | 1.012 | 27.9 | 28.0 | 1.005 | 0.999 | 11 |
| `algebraic` | pure Python | 1.1388 | 1.1352 | 0.997 | 0.998 | 1.001 | 20.3 | 20.4 | 1.007 | 1.001 | 11 |
| `algebraic` | +gmpy2 | 0.4666 | 0.4671 | 1.001 | 1.000 | 1.001 | 25.4 | 25.6 | 1.007 | 0.999 | 11 |
| `algebraic` | +rust | 0.2120 | 0.2096 | 0.989 | 1.006 | 0.985 | 22.0 | 22.2 | 1.009 | 0.991 | 11 |
| `algebraic` | +rust+gmpy2 | 0.4568 | 0.4544 | 0.995 | 0.999 | 0.994 | 27.1 | 27.2 | 1.002 | 0.995 | 11 |
| `primes` | pure Python | 0.2511 | 0.2515 | 1.002 | 1.005 | 1.000 | 45.1 | 45.4 | 1.007 | 1.004 | 11 |
| `primes` | +gmpy2 | 0.2505 | 0.2508 | 1.001 | 0.998 | 0.998 | 49.9 | 50.0 | 1.002 | 1.000 | 11 |
| `primes` | +rust | 0.0424 | 0.0424 | 0.999 | 1.000 | 1.000 | 47.2 | 47.4 | 1.005 | 1.000 | 11 |
| `primes` | +rust+gmpy2 | 0.0430 | 0.0423 | 0.984 | 1.002 | 0.999 | 51.8 | 52.0 | 1.004 | 0.997 | 11 |
| `semiprimes` | pure Python | 0.2172 | 0.2178 | 1.003 | 0.998 | 1.003 | 40.3 | 40.5 | 1.004 | 1.000 | 11 |
| `semiprimes` | +gmpy2 | 0.2163 | 0.2164 | 1.000 | 0.998 | 1.001 | 44.9 | 45.0 | 1.002 | 0.998 | 11 |
| `semiprimes` | +rust | 0.0447 | 0.0447 | 1.002 | 1.002 | 0.997 | 37.3 | 37.5 | 1.004 | 0.998 | 11 |
| `semiprimes` | +rust+gmpy2 | 0.0448 | 0.0446 | 0.997 | 1.005 | 1.012 | 41.9 | 42.2 | 1.005 | 1.000 | 11 |
| `records` | pure Python | 0.2932 | 0.2999 | 1.023 **>1 %** | 1.000 | 1.033 | 32.5 | 32.7 | 1.005 | 0.999 | 11 |
| `records` | +gmpy2 | 0.2949 | 0.2948 | 1.000 | 1.001 | 1.004 | 36.9 | 37.2 | 1.007 | 1.004 | 11 |
| `records` | +rust | 0.0384 | 0.0397 | 1.033 **>1 %** | 1.002 | 1.035 | 35.9 | 36.2 | 1.008 | 1.000 | 11 |
| `records` | +rust+gmpy2 | 0.0385 | 0.0395 | 1.027 **>1 %** | 1.005 | 1.018 | 40.5 | 40.7 | 1.006 | 1.001 | 11 |
| `z_inv_b_primes` | pure Python | 0.1585 | 0.1587 | 1.001 | 1.004 | 0.996 | 33.2 | 33.2 | 0.999 | 1.001 | 11 |
| `z_inv_b_primes` | +gmpy2 | 0.1590 | 0.1583 | 0.996 | 0.994 | 1.005 | 37.7 | 37.9 | 1.004 | 1.000 | 11 |
| `z_inv_b_primes` | +rust | 0.0228 | 0.0228 | 1.002 | 0.999 | 1.010 | 35.0 | 35.3 | 1.009 | 1.001 | 11 |
| `z_inv_b_primes` | +rust+gmpy2 | 0.0228 | 0.0229 | 1.003 | 0.999 | 1.002 | 39.7 | 39.8 | 1.003 | 1.001 | 11 |
| `radicals` | pure Python | 1.0487 | 1.0439 | 0.995 | 1.004 | 1.003 | 31.2 | 31.4 | 1.007 | 1.000 | 11 |
| `radicals` | +gmpy2 | 1.0480 | 1.0484 | 1.000 | 0.999 | 1.003 | 35.8 | 35.9 | 1.004 | 1.000 | 11 |
| `radicals` | +rust | 0.0232 | 0.0227 | 0.978 | 0.998 | 0.981 | 33.6 | 33.6 | 1.000 | 0.997 | 11 |
| `radicals` | +rust+gmpy2 | 0.0235 | 0.0230 | 0.981 | 1.005 | 0.976 | 38.2 | 38.3 | 1.004 | 1.002 | 11 |
| `concatenation` | pure Python | 0.0992 | 0.0991 | 0.999 | 1.000 | 1.002 | 37.5 | 37.8 | 1.006 | 0.999 | 11 |
| `concatenation` | +gmpy2 | 0.0985 | 0.0984 | 1.000 | 1.001 | 1.006 | 42.2 | 42.0 | 0.995 | 0.997 | 11 |
| `concatenation` | +rust | 0.0076 | 0.0076 | 0.999 | 0.999 | 0.992 | 24.8 | 25.1 | 1.009 | 0.999 | 11 |
| `concatenation` | +rust+gmpy2 | 0.0076 | 0.0076 | 0.999 | 1.001 | 1.000 | 29.5 | 29.5 | 1.001 | 1.002 | 11 |
| `padding` | pure Python | 0.1226 | 0.1225 | 1.000 | 0.999 | 1.000 | 40.2 | 40.3 | 1.003 | 0.999 | 11 |
| `padding` | +gmpy2 | 0.1215 | 0.1214 | 1.000 | 1.000 | 0.992 | 44.6 | 44.8 | 1.005 | 1.001 | 11 |
| `padding` | +rust | 0.0084 | 0.0084 | 0.999 | 0.999 | 0.996 | 25.2 | 25.3 | 1.003 | 0.996 | 11 |
| `padding` | +rust+gmpy2 | 0.0084 | 0.0083 | 0.997 | 1.001 | 0.999 | 29.7 | 29.9 | 1.006 | 0.995 | 11 |
| `radical_embedding` | pure Python | 0.6184 | 0.6212 | 1.004 | 1.007 | 1.001 | 21.5 | 21.7 | 1.006 | 1.003 | 11 |
| `radical_embedding` | +gmpy2 | 0.6141 | 0.6173 | 1.005 | 1.010 | 1.004 | 26.1 | 26.4 | 1.009 | 1.000 | 11 |
| `radical_embedding` | +rust | 0.0142 | 0.0140 | 0.983 | 1.004 | 0.983 | 22.5 | 22.8 | 1.013 **>1 %** | 1.004 | 11 |
| `radical_embedding` | +rust+gmpy2 | 0.0141 | 0.0139 | 0.981 | 0.997 | 0.987 | 27.2 | 27.4 | 1.006 | 1.001 | 11 |
| `thermometer` | pure Python | 2.3125 | 2.3044 | 0.997 | 0.999 | 0.999 | 67.2 | 67.3 | 1.002 | 1.000 | 11 |
| `thermometer` | +gmpy2 | 2.3044 | 2.3132 | 1.004 | 1.002 | 0.997 | 71.4 | 71.6 | 1.002 | 1.001 | 11 |
| `thermometer` | +rust | 0.0402 | 0.0402 | 0.999 | 1.042 | 1.031 | 38.3 | 38.6 | 1.009 | 1.003 | 11 |
| `thermometer` | +rust+gmpy2 | 0.0402 | 0.0393 | 0.975 | 1.075 | 0.972 | 43.0 | 43.3 | 1.007 | 1.010 | 11 |
| `patterns` | pure Python | 0.5939 | 0.5985 | 1.008 | 1.006 | 1.009 | 36.6 | 36.7 | 1.002 | 1.000 | 11 |
| `patterns` | +gmpy2 | 0.5986 | 0.5957 | 0.995 | 1.003 | 0.983 | 41.2 | 41.3 | 1.003 | 0.998 | 11 |
| `patterns` | +rust | 0.0239 | 0.0236 | 0.989 | 1.001 | 0.988 | 38.1 | 38.3 | 1.004 | 1.000 | 11 |
| `patterns` | +rust+gmpy2 | 0.0239 | 0.0236 | 0.985 | 0.998 | 0.982 | 42.7 | 42.8 | 1.002 | 0.999 | 11 |

**`expansions` with `ceexp-core`.** It takes 0.831 of the time of 4.0.0, and 0.879 with gmpy2 as well. G-E2 measured 0.803–0.809 and 0.864–0.877 (`gates_v4.1_e1_e2_x86_64.md`, §4.3).

**`records`** (`list(generators.iter_tau_r_records(2, limit=10**800))`) is the one workload above 1.01. It is at 1.023 in pure Python, 1.033 with `ceexp-core` and 1.027 with both, all outside their A/A (1.000 to 1.005), and at 1.000 with gmpy2 alone.
- **History.** The second A5.2 run of #408, against `qa` at `70b82a0`, measured the same pattern: 1.019 in pure Python, 1.001 with gmpy2, 1.022 with `ceexp-core` and 1.022 with both. There too, the candidate was imported from the worktree and the base from `/dev/shm`. From `70b82a0` to 4.1.0, the Python code on the path of `records` (`generators/composite.py`, `generators/primes.py`, `_backend.py`) changes only in comments and in the version of the contract (`NATIVE_CONTRACT`, 12 to 13).
- **A check after the run.** Under load, with an A/A from 0.977 to 1.049, four more runs of `records` alone (`ab_release.py run --only records`, 11 rounds each) compared the two layouts. Twice, 4.1.0 was imported from the worktree, as in the run. Twice, it was imported from `/dev/shm/fr/src-410/src`, the same files at a path as long as that of 4.0.0. The ratios 4.1.0 / 4.0.0 at the best:

| configuration | from the worktree | from `/dev/shm` |
| :--- | :--- | :--- |
| pure Python | 1.065, 1.019 | 1.003, 0.987 |
| +gmpy2 | 0.967, 1.034 | 1.004, 0.973 |
| +rust | 1.022, 1.064 | 1.049, 1.046 |
| +rust+gmpy2 | 1.042, 1.033 | 1.014, 0.989 |

- **Reading.**
  - From the shorter path, pure Python and `+rust+gmpy2` come back to 1.014 or less, and `+rust` stays at 1.046–1.049.
  - `bench_release.py` passes both folders to each process in `PYTHONPATH`, so the path also changes the size of the environment. That moves the memory layout of the process, a known bias of such comparisons (Mytkowicz et al., *Producing Wrong Data Without Doing Anything Obviously Wrong!*, ASPLOS 2009).
  - The check suggests that this bias accounts for part of the difference and that `+rust` keeps another part, but its noise is too wide to settle either. A repetition at rest, with both trees at paths of the same length, would settle it.

### 3.3 Peak

The four cells above 1.01, split into the memory after the imports and the growth during the call. Each value is the median of 11 rounds, in MiB, except the peaks, which are the lowest.

| workload | configuration | imports 4.0.0 | imports 4.1.0 | growth 4.0.0 | growth 4.1.0 | peak 4.0.0 | peak 4.1.0 |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `ln` | pure Python | 19.85 | 20.05 | 0.75 | 0.88 | 20.48 | 20.80 |
| `ln` | +rust | 20.74 | 21.00 | 0.75 | 0.75 | 21.44 | 21.68 |
| `zeta` | pure Python | 19.80 | 20.04 | 2.62 | 2.62 | 22.29 | 22.52 |
| `radical_embedding` | +rust | 20.74 | 20.98 | 1.88 | 1.88 | 22.49 | 22.79 |

Over the 64 cells, the imports of 4.1.0 take from −0.09 to +0.28 MiB more than those of 4.0.0, 0.18 MiB at the median. That is consistent with the larger package:
- `import ceexp` loads 1,401 more lines of Python, 1,322 of them added to `certificate.py` (the `.ceexp` v3 container and its readers);
- the native module is 75 KiB larger.

The growth during the call does not change at the median over the 64 cells (from −0.49 to +0.30 MiB). In these four cells it is the same in three, and 0.125 MiB larger for `ln` in pure Python. The difference of the imports is 1 % of a peak of about 22 MiB, and less of larger ones.

In G-E2, `radical_embedding` with `ceexp-core` alone grew 0.24 MiB more during the call in `qa` than in 4.0.0, with the threshold fixed as here (`gates_v4.1_e1_e2_x86_64.md`, §4.5). This run does not reproduce that growth: 1.88 MiB in both versions. Its higher peak comes from the import, 0.24 MiB larger.

## 4. Block latency of `.ceexp` v3 at `10^7` terms (B3.2)

Three runs per backend. Each p50 is the median of the three runs. Each p95 and max is the largest of the three.

| backend | block size | blocks | container (MB) | header (KB) | open (ms) | open reader: p50 / p95 / max (ms) | one-shot: p50 / p95 / max (ms) | `to_ceexp` (s) | `from_ceexp` (s) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| stdlib | 50,000 | 200 | 8.84 | 37.6 | 1.40–1.43 | 11.6 / 12.8 / 20.7 | 13.2 / 13.8 / 19.5 | 2.67 | – |
| stdlib | 100,000 | 100 | 8.82 | 19.2 | 0.74 | 23.0 / 26.3 / 29.5 | 23.8 / 25.0 / 40.6 | 2.62 | 4.99 |
| rust | 50,000 | 200 | 8.84 | 37.6 | 1.39–1.40 | 2.9 / 3.0 / 3.8 | 4.3 / 4.6 / 5.3 | 1.14 | – |
| rust | 100,000 | 100 | 8.82 | 19.2 | 0.74 | 5.7 / 6.0 / 6.2 | 6.5 / 6.8 / 7.0 | 1.14 | 2.15 |

- **The DoD is met on both backends.** The slowest query took 40.6 ms on `stdlib` (one-shot, blocks of 100,000) and 7.0 ms on `rust`.
  - The 54.83 ms of #403 was measured under a load average of 4.
  - `rust` decodes the blocks with the native codecs of #407. With them, `to_ceexp` takes 1.14 s and `from_ceexp` 2.15 s, against 2.62–2.67 s and 4.99 s on `stdlib`.
- **Opening a reader** takes 1.40–1.43 ms at blocks of 50,000 and 0.74 ms at 100,000, roughly in proportion to the size of the header. #403 measured 1.18–1.22 ms at 50,000, under load. #404 then made every reader also check the header for duplicate keys, and measured the check at +0.11 ms on the header at 50,000 (0.39 ms of parsing instead of 0.28 ms). That would account for about half of the difference; this run did not time the check on its own.

## 5. Reproduce

**Interpreter.** Python 3.12 with gmpy2 and without `ceexp-core` installed: each version's package is given as a folder.

**Builds.** From `rust/` of each tree (for 4.0.0, a `git archive` of the tag `v4.0.0`), each tree in a profile of its own (§1). The package is `ceexp_py/python/ceexp_core/`, with `target/PROFILE/lib_native.so` copied into it as `_native.abi3.so`.

```bash
cargo build --locked --config 'profile.fr.inherits="release"' --profile fr -p ceexp_core --example telemetry
cargo build --locked --config 'profile.fr.inherits="release"' --profile fr -p ceexp_py --features pyo3/extension-module
```

**Telemetry.** About 14 minutes.

```bash
python3 benchmarks/ab_telemetry.py --build 4.0.0=/path/telemetry-4.0.0 --build 4.1.0=/path/telemetry-4.1.0 \
    --rounds 11 --seed 20261222 --out /tmp/final-telemetry
```

**Public calls.** About 17 minutes. The check of §3.2 adds `--only records`, and `--src /path/4.1.0/src` for a copy of `src/` at a path as long as that of 4.0.0.

```bash
MALLOC_MMAP_THRESHOLD_=131072 python3 benchmarks/ab_release.py run --base-src /path/4.0.0/src \
    --base-native /path/core-4.0.0 --native /path/core-4.1.0 --base 4.0.0 --label 4.1.0 \
    --rounds 11 --seed 20261222 --json /tmp/final-release.json
```

**Block latency.** `bench_ceexp_block_latency.py` certifies the terms on the backend it measures, which takes over 12 minutes on `stdlib`. This run certified them once with gmpy2, kept them, and timed the same loop: its six runs took 73 s. For `rust`, the folder `ceexp_core` of 4.1.0 must be importable, for example through a `.pth` file of the environment.

```bash
CEEXP_BACKEND=stdlib PYTHONPATH=src python3 benchmarks/bench_ceexp_block_latency.py
CEEXP_BACKEND=rust PYTHONPATH=src python3 benchmarks/bench_ceexp_block_latency.py
```
