# Release 4.2.0 against 4.1.0 (x86_64 and aarch64)

The final run at rest before the tag of `v4.2.0` (D03 of the backlog of 4.2.0, #451, epic E6 #422). It compares the release tree with the tags `v4.1.0` (`6d3ad65`) and `v4.0.0` (`38ee982`) under protocol A5.2. The release tree is `qa` at `d59fa73`, with the pull requests #476 to #484 and #488 merged; its `src/`, `rust/` and `benchmarks/` are the trees `07a668b`, `2b113fd` and `5248444`. The run at rest (§2 to §5 and §6.2), the memory caps (§6.1) and the last run on aarch64 (§7) measured that tree. The rehearsal, the controls of §2.3, §3.5 and §7, the table of §3.4 and the alternated processes of §6.2 came before #488, on the same `src/` and `benchmarks/` and on `rust/` `577affa`. #488 scales the radius of `Ball::atan`, which no public call of the benchmark and no point of the telemetry reaches, but it changes the binary. The run took place on 24 December 2026 from 17:13 to 18:50 (UTC−5), with two repetitions the same evening (§1).

It settles the four deviations that 4.1.0 shipped with (`benchmarks/results/release_4.1.0_vs_4.0.0.md`, Verdict):

- `from_dec` at 1,000 digits, 1.012 at the best and 1.019 at the median against 4.0.0;
- `zeta_em_cold`, 1.010 and 1.027;
- `pi_interval`, 1.013 and 1.014;
- `records`, 1.023 to 1.033 in three configurations, 1.046 to 1.049 with `+rust` alone.

It also takes the measurement of `NLPReal.digits` on balls that #443 left to it (`benchmarks/bench_nlpreal_digits.py` against 4.1.0 and 4.0.0, §5), and adds two things that the run of 4.1.0 did not have: the public calls on modest machines, under memory caps and on one CPU (§6), and a second architecture, Linux aarch64 on a hosted runner of GitHub (§7).

## Verdict

| Check | Result |
| :--- | :--- |
| Same results | **Met, on two architectures.** All 40 points of `telemetry.rs` keep their fingerprint in every run, and each of the 16 public calls returns one SHA-256 under the four configurations of the three versions (§2, §3.1). Linux aarch64 gives the same 40 fingerprints and the same 16 digests (§7). |
| No regression in `telemetry.rs` (A5.2, threshold 1.01) | **Met.** 35 of the 40 points are at or below 1.01 at the best, with an A/A from 0.958 to 1.036. Two are above it at both the best and the median: `conv` at 1,000 digits, by the 1 ns step of its clock, and `from_dec` at `10^6`, which its repetition puts at 0.973 and 0.993 (§2.2). |
| No regression in the time of the public calls | **Met in 62 of 64 cells on one CPU.** The other two, `concatenation` (1.036) and `padding` (1.027) in pure Python, run unchanged code, and controls that change only the layout of the process move them as much (§3.5). With 8 threads, 57 cells are at or below 1.01, and besides those two none stays above it at both the best and the median once repeated (§3.2). |
| No regression in the peak of the public calls | **Not met in 25 of 64 cells, by 0.24 to 0.64 MiB.** The import of the package takes 0.32 MiB more at the median. The call itself takes at most 0.13 MiB more than in 4.1.0 in every cell but one, `expansions` with both backends (0.33 MiB more, for 0.72 of the time, §3.4). `records` needs 9.8 to 12.5 MiB less (§3.3). |
| DoD of B3.2: a block of a `10^7`-term certificate verified in under 50 ms on `stdlib` and `rust` | **Met, but for isolated pauses of the machine.** The slowest of 768 queries per backend took 48.6 ms on `stdlib` and 9.2 ms on `rust`. Side by side the two versions take the same time, and one query in 1,792 of each passed 50 ms on `stdlib` (50.4 ms in 4.1.0, 52.2 ms in the release) (§4). |
| `NLPReal.digits` on balls (#443), for a goal of 2 to 4 times | **Met for elementary functions**, 12.7 to 17.7 times faster from 10,000 to 100,000 places. **Not met for the rest**: roots gain 1.67 to 1.84 times, and sums and products of `pi`, `e` and `ln2` nothing (§5). |
| Modest machines | **Every public call runs in 128 MiB on one CPU**, and all but three cells in 40 MiB, the same ones as in 4.1.0 and 4.0.0 (§6.1). |
| Linux aarch64, against 4.1.0 | **No point of the telemetry above 1.01 at both the best and the median in any of three runs.** The same two cells of pure Python read 1.03 (§7). |

Of the four deviations of 4.1.0, three are closed and one is explained:

- `records` takes 0.014 to 0.124 of the time of 4.0.0, by the direct enumeration of #428 (§3.2).
- `zeta_em_cold` takes 1.003 of the time of 4.0.0 at the best and 0.991 at the median, and `pi_interval` 0.987 and 1.001 (§2.2).
- `from_dec` at 1,000 digits stays about 10 ns slower per call than in 4.0.0 (1.009 at the best, 1.012 at the median). It is the register allocation of the same source since the engine became a crate of its own (#408), not its placement (§2.3). #486, for 4.3.0, removes it (§9).

Against 4.0.0 on aarch64, where 4.1.0 was never measured, eight points of the telemetry are 1.0 to 7.2 % slower since 4.1.0, and 4.2.0 neither adds to them nor removes them (§7).

## 1. Method

**Machine and software.**
- Intel Core i5-10300H (Comet Lake, 4 cores, 8 threads): BMI2, ADX, AVX2 and FMA, no AVX-512, so the kernels run at level `avx2`. Linux 7.0, a pool of 8 threads.
- Python 3.12.3 with gmpy2 2.3.2, rustc and cargo 1.100.0.

**At rest.** The author closed Antigravity, and the load average was 0.68 at the start, after three readings below 1 taken a minute apart. A reading every 30 seconds, 194 in all, gives a median 1-minute load of 2.17, the run itself included, and never found Antigravity. Two disturbances are on record: at 17:19 three sessions of another program were opened, during the telemetry (3.9 for one reading), and at 18:32 a browser started (5.8), when only the last step was left, the longest call of §5, which was repeated for that reason. No build or test ran during the measurements.

**Builds.** Each tree comes from a `git archive` of its commit and is laid out at a path of the same length (`/dev/shm/rr/s400`, `s410`, `s420`), so that the length of `PYTHONPATH`, and with it the layout of each process, is the same for every tree (#409, §3.2 of the report of 4.1.0). Each is built with the settings of the `release` profile, with `--locked` and without network from the crates of its own lockfile, into a profile of its own (`rr400`, `rr410`, `rr420`). Two artifacts per tree:
- the example `telemetry` of `ceexp_core`;
- `ceexp_py` with `--features pyo3/extension-module`. Its library goes, as `_native.abi3.so`, into a folder `ceexp_core/` next to the Python files of the package (`/dev/shm/rr/c400`, `c410`, `c420`). The packages report `4.0.0` with contract 10, `4.1.0` with contract 13 and, for the release tree, whose version is set by the release commit, `4.1.0` with contract 14.

The Python sources of every tree and package are compiled to bytecode before any measurement, as an installed package has them. A process that compiles the sources on import counts the compiler's memory in its peak, and more of it for a larger tree: in a check with no bytecode, `digits` read 1.1 MiB higher in the release tree than in 4.1.0, against 0.1 to 0.5 MiB with it.

**Rehearsal.** All the steps of this run were rehearsed on the same day (03:48 to 05:24) on the tree `7d1e46d`, before #488, with Antigravity open (load 1.2 to 2.6, the run itself included): 2,112 runs per comparison of §3 without a digest that differs, and one fingerprint at each of the 40 points of the telemetry. It is the first run of A5.2 for the points that this one repeats, and it is quoted as «the rehearsal».

**Repetitions.** Protocol A5.2 asks for a repetition of what reads as a regression. Two followed the same evening, each at rest from its start, with Antigravity never seen, seed 20261225:
- from 18:53 to 19:41 (load 0.59 at the start, 2.20 at the median and 3.70 at the highest, the run itself included): the integer points of the telemetry, 15 rounds; `thermometer` under the four configurations, 21 rounds; and the longest call of §5 once more;
- from 19:49 to 19:55 (load 0.24 at the start): the block queries of 4.1.0 and of the release side by side, 7 rounds (§4).

**Protocol A5.2.**
- 11 rounds, seed 20261224. Each round runs every build in a fresh process, in a new random order.
- Each point takes the best of its rounds. A ratio of the release to 4.1.0 above 1.01 is an apparent regression, to be confirmed by a repetition.
- Every round also runs 4.1.0 a second time. The ratio of that run to the first, the A/A control, shows how far the noise reaches at each point.

**Public calls.** `benchmarks/ab_release.py` runs the 16 workloads of `benchmarks/bench_release.py`. Each version runs under four configurations: pure Python, `+gmpy2`, `+rust` and `+rust+gmpy2`. `MALLOC_MMAP_THRESHOLD_=131072` is set on both sides, so that the dynamic threshold of glibc does not move the peaks (#396). They run twice against 4.1.0, on the pool of 8 threads and on one CPU (CPU 3, `RAYON_NUM_THREADS=1`), and once against 4.0.0.

**Block latency (B3.2).** As in 4.1.0: the 10,000,000 continued-fraction terms of 10.5 million digits of Copeland–Erdős, certified once with gmpy2 (54 s) and kept in a pickle, then the loop of `benchmarks/bench_ceexp_block_latency.py` at blocks of 50,000 and of 100,000 terms, three runs per backend.

## 2. Telemetry (`rust/ceexp_core/examples/telemetry.rs`)

### 2.1 Every point

Times are the best of 11 rounds. Bold marks a ratio above 1.01.

| group | point | size | 4.1.0 best (µs) | 4.2.0 best (µs) | best ratio | A/A | median ratio | A/A | p95 ratio | best / 4.0.0 | median / 4.0.0 |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| int | `conv` | 1,000 | 0.071 | 0.072 | **1.014** | 1.000 | **1.014** | 1.000 | 0.927 | 0.960 | 0.961 |
| int | `mul` | 1,000 | 1.278 | 1.277 | 0.999 | 0.991 | 0.999 | 0.997 | 1.000 | 1.000 | 1.001 |
| int | `sqr` | 1,000 | 0.832 | 0.831 | 0.999 | 1.002 | 1.005 | 1.001 | 1.004 | 0.990 | 0.998 |
| int | `divrem` | 1,000 | 2.288 | 2.295 | 1.003 | 0.999 | 0.995 | 1.001 | 0.970 | 1.010 | 1.000 |
| int | `gcd` | 1,000 | 20.7 | 20.5 | 0.993 | 1.001 | 1.003 | 1.000 | 1.006 | 0.998 | 1.008 |
| int | `isqrt` | 1,000 | 2.033 | 2.033 | 1.000 | 1.001 | 1.004 | 1.001 | 0.957 | 0.999 | 1.001 |
| int | `from_dec` | 1,000 | 0.915 | 0.914 | 0.999 | 1.004 | 1.000 | 1.003 | 1.049 | 1.009 | **1.012** |
| int | `to_dec` | 1,000 | 5.239 | 5.228 | 0.998 | 0.998 | 1.002 | 1.001 | 1.001 | 0.999 | 1.000 |
| int | `conv` | 10,000 | 0.459 | 0.460 | 1.002 | 1.004 | 1.004 | 1.000 | 0.994 | 0.937 | 0.935 |
| int | `mul` | 10,000 | 45.1 | 44.8 | 0.993 | 0.998 | 0.999 | 1.002 | 1.004 | 0.993 | 0.998 |
| int | `sqr` | 10,000 | 29.5 | 29.5 | 1.000 | 1.001 | 0.996 | 0.997 | 0.868 | 1.002 | 1.001 |
| int | `divrem` | 10,000 | 92.3 | 92.4 | 1.001 | 1.007 | 0.997 | 0.998 | 0.974 | 0.999 | 0.997 |
| int | `gcd` | 10,000 | 731.5 | 732.3 | 1.001 | 1.001 | 1.000 | 0.999 | 1.012 | 0.996 | 0.996 |
| int | `isqrt` | 10,000 | 64.3 | 64.7 | 1.005 | 1.004 | 0.998 | 0.997 | 1.002 | 1.007 | 0.995 |
| int | `from_dec` | 10,000 | 64.8 | 64.9 | 1.002 | 0.999 | 0.991 | 0.989 | 0.983 | 1.007 | 1.004 |
| int | `to_dec` | 10,000 | 134.2 | 134.5 | 1.002 | 0.997 | 0.998 | 0.997 | 0.993 | 0.999 | 0.997 |
| int | `conv` | 100,000 | 5.140 | 5.176 | 1.007 | 1.005 | 1.006 | 1.011 | 0.963 | 0.984 | 0.989 |
| int | `mul` | 100,000 | 577.8 | 580.8 | 1.005 | 1.002 | 1.003 | 1.081 | 1.111 | 0.994 | 0.976 |
| int | `sqr` | 100,000 | 458.3 | 454.2 | 0.991 | 1.025 | 0.980 | 1.008 | 1.123 | **1.014** | 0.960 |
| int | `divrem` | 100,000 | 3,190 | 3,191 | 1.000 | 1.012 | 0.988 | 0.991 | 1.024 | 0.986 | 0.997 |
| int | `gcd` | 100,000 | 20,542 | 20,541 | 1.000 | 0.998 | 0.999 | 1.000 | 0.951 | 0.997 | 0.997 |
| int | `isqrt` | 100,000 | 2,381 | 2,362 | 0.992 | 0.993 | 0.999 | 1.000 | 0.918 | 0.985 | 0.996 |
| int | `from_dec` | 100,000 | 2,286 | 2,274 | 0.995 | 1.001 | 0.994 | 0.998 | 0.998 | 0.998 | 1.000 |
| int | `to_dec` | 100,000 | 4,090 | 4,100 | 1.002 | 1.004 | 0.999 | 0.999 | 0.922 | 1.002 | 1.004 |
| int | `conv` | 1,000,000 | 57.3 | 58.0 | **1.011** | 1.009 | 0.990 | 0.994 | 0.995 | 0.991 | 0.976 |
| int | `mul` | 1,000,000 | 5,621 | 5,222 | 0.929 | 1.036 | 0.979 | 1.013 | 0.943 | **1.034** | 0.970 |
| int | `sqr` | 1,000,000 | 4,252 | 3,817 | 0.898 | 0.958 | **1.047** | 1.015 | 0.853 | 0.991 | **1.075** |
| int | `divrem` | 1,000,000 | 52,120 | 51,505 | 0.988 | 0.983 | 0.995 | 1.013 | 1.011 | 1.001 | 0.987 |
| int | `gcd` | 1,000,000 | 445,834 | 442,370 | 0.992 | 0.995 | 0.989 | 1.004 | 1.064 | 0.994 | 0.995 |
| int | `isqrt` | 1,000,000 | 45,673 | 46,159 | **1.011** | 0.984 | 1.007 | 0.989 | 0.979 | **1.020** | **1.016** |
| int | `from_dec` | 1,000,000 | 29,024 | 29,705 | **1.023** | 0.987 | **1.019** | 1.009 | 0.965 | **1.016** | 0.993 |
| int | `to_dec` | 1,000,000 | 101,066 | 100,997 | 0.999 | 0.997 | 0.992 | 0.992 | 0.989 | 0.995 | 1.005 |
| kernel | `zeta_em_cold` | 3,000 | 638,197 | 636,096 | 0.997 | 0.999 | 0.993 | 0.987 | 0.916 | 1.003 | 0.991 |
| kernel | `zeta_em_warm` | 3,000 | 396,025 | 394,785 | 0.997 | 1.000 | 1.002 | 1.003 | 0.986 | 1.000 | 1.005 |
| kernel | `rad_batch` | 2,000,000 | 4,675 | 4,632 | 0.991 | 0.994 | 1.000 | 0.998 | 0.957 | 0.629 | 0.627 |
| kernel | `modular_thermometer` | 200,000 | 70,668 | 68,192 | 0.965 | 0.973 | 0.978 | 0.997 | 0.796 | 0.981 | 0.964 |
| kernel | `primes_up_to` | 100,000,000 | 32,318 | 32,366 | 1.001 | 1.003 | 1.004 | 1.004 | 0.666 | 0.985 | 0.982 |
| kernel | `pi_interval` | 1,000,000 | 123,513 | 124,991 | **1.012** | 1.012 | 1.008 | 1.002 | 0.807 | 0.987 | 1.001 |
| kernel | `certify_rec_cf` | 100,000 | 30,934 | 31,028 | 1.003 | 1.005 | 1.008 | 0.997 | 0.878 | 0.909 | 0.924 |
| kernel | `power_residue_batch` | 500,000 | 3,556 | 3,541 | 0.996 | 0.997 | 0.999 | 1.001 | 0.778 | 0.994 | 0.992 |

### 2.2 The points above 1.01

35 of the 40 points are at or below 1.01 against 4.1.0 at the best. The A/A of the best runs from 0.958 to 1.036, and that of the median from 0.987 to 1.081. The products and squares of 100,000 digits and more, which run on the pool, are the noisy ones. All 40 fingerprints are the same in every run.

**Two points are above 1.01 at both the best and the median:**
- **`conv` at 1,000 digits** (1.014 and 1.014) is one step of its clock: the example records whole nanoseconds, and the point takes 71 ns in 4.1.0 and 72 ns here. The rehearsal read 1.000 and 0.986, and the repetition 1.000 and 1.015.
- **`from_dec` at 1,000,000 digits** (1.023 and 1.019, with an A/A of 0.987 and 1.009; the rehearsal read 1.026 and 1.001). Repeated the same evening in 15 rounds (§1), it reads 0.973 and 0.993, with an A/A of 0.979 and 0.991: the regression is not confirmed. Over the 26 rounds of both runs it is 0.996 and 1.001. In that repetition no integer point is above 1.01 at both.

**Three are above it at the best only**, and back at the median: `conv` at 1,000,000 digits (1.011, then 0.990), `isqrt` at 1,000,000 (1.011, then 1.007) and `pi_interval` at 1,000,000 (1.012, then 1.008, with an A/A of 1.012). **One is above it at the median only**, `sqr` at 1,000,000 (0.898 at the best, 1.047 at the median). The rehearsal read 1.002, 0.996, 0.989 and 0.957 at the best for these four.

**The points that 4.1.0 left above 1.01 against 4.0.0:**

| point | 4.0.0 | 4.1.0 | 4.2.0 | 4.2.0 / 4.1.0 best, median | 4.2.0 / 4.0.0 best, median | A/A |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `from_dec` at 1,000 | 0.906 µs | 0.915 µs | 0.914 µs | 0.999, 1.000 | 1.009, 1.012 | 1.004 |
| `zeta_em_cold` at 3,000 | 634.0 ms | 638.2 ms | 636.1 ms | 0.997, 0.993 | 1.003, 0.991 | 0.999 |
| `pi_interval` at 1,000,000 | 126.6 ms | 123.5 ms | 125.0 ms | 1.012, 1.008 | 0.987, 1.001 | 1.012 |

`zeta_em_cold` and `pi_interval` are closed: the release takes 1.003 and 0.987 of the time of 4.0.0 at the best, 0.991 and 1.001 at the median. `from_dec` at 1,000 digits stays where 4.1.0 left it (§2.3), and `records` is closed in §3.2.

Against 4.0.0 one point is above 1.01 at both, `isqrt` at 1,000,000 digits (1.020 and 1.016), half of it from 4.1.0 (1.010). The rehearsal read 0.990 and 0.980 for it. Three more are above at the best only (`sqr` at 100,000 digits, 1.014, `mul` at 1,000,000, 1.034, and `from_dec` at 1,000,000, 1.016, with medians from 0.960 to 0.993), and two at the median only (`from_dec` at 1,000 digits, §2.3, and `sqr` at 1,000,000).

### 2.3 `from_dec` at 1,000 digits, the micro-deviation of 4.1.0

4.1.0 parsed 1,000 decimal digits 11 ns slower than 4.0.0 (0.899 → 0.910 µs, 1.012 at the best, 1.019 at the median), and its report found equivalent machine code at other offsets (§2.2 of `release_4.1.0_vs_4.0.0.md`). The release tree reads 0.999 to 1.001 against 4.1.0 and 1.009 to 1.017 against 4.0.0 (this run 1.009, with a median of 1.012; its repetition 1.010 and 1.013; the rehearsal 1.013 and 1.014; the controls below 1.016 and 1.017): it neither adds to the difference nor removes it. Two controls on this machine settle where it comes from:
- **Not the layout.** The example of 4.0.0, 4.1.0 and 4.2.0 built again with every function aligned to 64 bytes, with loops aligned to 64 bytes, and with functions, loops and the blocks that no fallthrough reaches aligned, under A5.2 (11 rounds, 4.0.0 as the baseline, A/A 0.989–1.010). With the same alignment on both, 4.1.0 / 4.0.0 reads 1.007 (median 1.018), 1.014 (1.013) and 1.028 (1.024), against 1.016–1.017 unaligned. An alignment moves one build by up to 0.9 %, and never removes the difference.
- **The machine code.** The source of `radix::parse_chunks` is the same in 4.0.0 and 4.1.0, except that the kernels it calls come from the module `crate::asm` of `ceexp-bigint` instead of the crate `ceexp_asm` (#408). Its machine code makes the same calls (the indirect dispatches of `decimal_chunks` and `mul_1_in`, `malloc`, `memset`, `free`), in 267 instructions against 275. In its Horner loop, one iteration for each chunk of 19 digits, 4.1.0 keeps the pointer and the length of the limbs on the stack and reloads them after each indirect call of `mul_1_in`, the pointer just before the addition that uses it; 4.0.0 keeps the pointer in a register that the call preserves. At 1,000 digits the loop runs 53 times over at most 53 limbs, so the reloads come to about 14 ns per call. At 10,000 digits each call of `mul_1_in` works on up to 192 limbs, and the difference drops to 1.002–1.006.

It is the register allocation of the same source since the engine became a crate of its own, not its placement, about 1.5 % of one call at 1,000 digits and none from 10,000 on. Removing it means changing `parse_chunks` in `ceexp-bigint`, outside the tree measured here (§9).

The same controls show that `conv`, the byte round trip of every big integer, is where its loop sits on this machine too: 4.1.0 converts 5–7 % faster than 4.0.0 (0.929–0.947); 4.0.0 with its loops aligned converts as fast (0.937–0.960), and 4.1.0 and 4.2.0 with their functions aligned as slowly as 4.0.0 (0.998–1.000). On aarch64 the same loop of 4.1.0 is 3–7 % slower, and aligned it converts as fast as 4.0.0 (§7).

## 3. Public calls (`benchmarks/ab_release.py`)

### 3.1 Results

Each of the 16 public calls returned one SHA-256 in all its runs: 2,112 runs against 4.1.0, 2,112 against 4.0.0 and 2,112 on one CPU, which are the two versions and the A/A run under four configurations, 11 rounds each. The digest of a call is the same in the three comparisons, and on aarch64 (§7).

### 3.2 Time

Ratios of the best of 11 rounds, with the median ratio in brackets and the A/A of 4.1.0 at the best. Bold marks a ratio above 1.01.

| workload | configuration | 4.2.0 best (ms) | / 4.1.0 | A/A | p95 / 4.1.0 | / 4.1.0 on one CPU | A/A | / 4.0.0 |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `digits` | pure Python | 127.5 | 1.006 (1.009) | 1.001 | 0.991 | 1.003 (1.004) | 1.001 | **1.020** (1.019) |
| `digits` | `+gmpy2` | 123.9 | 0.994 (0.992) | 0.990 | 1.036 | 1.006 (1.019) | 1.004 | 1.002 (1.007) |
| `digits` | `+rust` | 3.56 | 0.681 (0.693) | 0.996 | 0.692 | 0.686 (0.676) | 0.995 | 0.701 (0.702) |
| `digits` | `+rust+gmpy2` | 3.60 | 0.687 (0.682) | 0.999 | 0.691 | 0.686 (0.680) | 1.001 | 0.697 (0.692) |
| `expansions` | pure Python | 744.4 | 1.000 (1.013) | 1.001 | 0.785 | 1.002 (1.006) | 1.000 | 1.001 (0.998) |
| `expansions` | `+gmpy2` | 239.2 | 0.990 (0.978) | 0.999 | 0.882 | 1.004 (1.010) | 1.005 | 0.994 (0.997) |
| `expansions` | `+rust` | 144.6 | 1.001 (0.988) | 1.003 | 0.885 | 0.997 (0.997) | 0.999 | 0.822 (0.826) |
| `expansions` | `+rust+gmpy2` | 125.4 | 0.723 (0.696) | 1.015 | 0.564 | 0.729 (0.728) | 0.996 | 0.638 (0.644) |
| `pi` | pure Python | 635.7 | 0.912 (0.916) | 1.000 | 0.927 | 0.909 (0.920) | 1.001 | 0.909 (0.909) |
| `pi` | `+gmpy2` | 636.5 | 0.910 (0.910) | 0.998 | 0.900 | 0.922 (0.916) | 1.002 | 0.913 (0.908) |
| `pi` | `+rust` | 44.7 | 0.871 (0.896) | 0.983 | 0.962 | 0.886 (0.872) | 0.999 | 0.880 (0.892) |
| `pi` | `+rust+gmpy2` | 44.9 | 0.898 (0.875) | 1.016 | 0.858 | 0.884 (0.883) | 1.001 | 0.911 (0.905) |
| `ln` | pure Python | 676.3 | 0.998 (0.994) | 0.998 | 0.997 | 1.001 (0.980) | 1.000 | 0.997 (1.002) |
| `ln` | `+gmpy2` | 672.5 | 0.994 (0.999) | 0.999 | 0.989 | 1.001 (1.002) | 1.002 | 0.992 (0.998) |
| `ln` | `+rust` | 5.82 | 0.122 (0.122) | 0.998 | 0.149 | 0.122 (0.123) | 1.009 | 0.121 (0.121) |
| `ln` | `+rust+gmpy2` | 5.82 | 0.121 (0.121) | 1.003 | 0.132 | 0.122 (0.123) | 1.008 | 0.121 (0.122) |
| `zeta` | pure Python | 339.4 | 1.001 (0.998) | 0.997 | 1.008 | 1.000 (0.998) | 1.002 | 0.997 (1.009) |
| `zeta` | `+gmpy2` | 284.7 | 1.007 (0.997) | 0.998 | 0.908 | 0.997 (0.992) | 1.002 | 0.989 (1.005) |
| `zeta` | `+rust` | 28.8 | 1.001 (1.004) | 1.001 | 0.923 | 1.007 (1.005) | 0.995 | 1.004 (1.015) |
| `zeta` | `+rust+gmpy2` | 28.9 | 1.000 (1.002) | 1.009 | 1.003 | 1.002 (0.998) | 1.000 | 0.998 (0.977) |
| `algebraic` | pure Python | 20.8 | 0.018 (0.018) | 1.001 | 0.017 | 0.018 (0.018) | 0.999 | 0.018 (0.019) |
| `algebraic` | `+gmpy2` | 8.27 | 0.018 (0.018) | 1.001 | 0.018 | 0.018 (0.018) | 1.001 | 0.018 (0.018) |
| `algebraic` | `+rust` | 7.44 | 0.035 (0.035) | 0.996 | 0.038 | 0.035 (0.035) | 1.000 | 0.034 (0.034) |
| `algebraic` | `+rust+gmpy2` | 7.42 | 0.016 (0.016) | 1.003 | 0.023 | 0.016 (0.016) | 0.999 | 0.016 (0.016) |
| `primes` | pure Python | 257.1 | 0.996 (0.996) | 0.999 | 0.977 | 1.003 (1.014) | 1.001 | 0.989 (0.999) |
| `primes` | `+gmpy2` | 260.0 | 1.009 (1.002) | 0.996 | 1.035 | 1.005 (1.006) | 1.005 | 0.997 (1.026) |
| `primes` | `+rust` | 42.6 | 0.991 (1.006) | 0.998 | 0.969 | 0.995 (0.993) | 1.000 | 1.007 (1.017) |
| `primes` | `+rust+gmpy2` | 42.9 | 1.003 (0.995) | 1.001 | 0.848 | 0.997 (1.000) | 1.004 | 1.007 (1.002) |
| `semiprimes` | pure Python | 220.0 | 1.003 (1.006) | 0.999 | 1.023 | 0.997 (0.991) | 0.996 | 1.009 (1.012) |
| `semiprimes` | `+gmpy2` | 218.0 | 0.996 (1.013) | 1.005 | 1.039 | 1.001 (1.000) | 1.000 | 1.005 (1.016) |
| `semiprimes` | `+rust` | 45.3 | 0.979 (0.974) | 1.005 | 0.970 | 0.971 (0.978) | 1.004 | 1.008 (1.005) |
| `semiprimes` | `+rust+gmpy2` | 45.0 | 0.971 (0.968) | 0.996 | 1.067 | 0.964 (0.969) | 0.995 | 0.988 (1.002) |
| `records` | pure Python | 3.98 | 0.014 (0.013) | 0.999 | 0.014 | 0.013 (0.013) | 0.999 | 0.014 (0.014) |
| `records` | `+gmpy2` | 4.89 | 0.016 (0.016) | 1.003 | 0.026 | 0.016 (0.016) | 1.002 | 0.016 (0.016) |
| `records` | `+rust` | 3.97 | 0.098 (0.097) | 1.001 | 0.102 | 0.098 (0.099) | 0.998 | 0.101 (0.100) |
| `records` | `+rust+gmpy2` | 4.86 | 0.118 (0.118) | 1.001 | 0.108 | 0.118 (0.116) | 0.998 | 0.124 (0.124) |
| `z_inv_b_primes` | pure Python | 163.9 | 1.004 (1.006) | 1.002 | 1.014 | 1.003 (0.998) | 0.998 | 1.010 (1.007) |
| `z_inv_b_primes` | `+gmpy2` | 162.8 | 0.999 (1.009) | 1.002 | 1.011 | 1.006 (1.019) | 1.003 | 0.995 (0.995) |
| `z_inv_b_primes` | `+rust` | 23.0 | 0.996 (0.996) | 0.996 | 1.040 | 0.994 (0.994) | 1.000 | 1.002 (1.006) |
| `z_inv_b_primes` | `+rust+gmpy2` | 23.0 | 0.995 (0.991) | 0.995 | 1.099 | 0.995 (0.998) | 0.998 | 0.999 (1.006) |
| `radicals` | pure Python | 1,051.7 | 1.002 (1.003) | 1.002 | 0.999 | 0.997 (0.989) | 0.997 | 1.000 (1.008) |
| `radicals` | `+gmpy2` | 1,043.7 | 0.994 (0.997) | 0.996 | 1.006 | 0.998 (0.995) | 1.001 | 0.995 (1.004) |
| `radicals` | `+rust` | 23.2 | **1.010** (1.000) | 0.999 | 0.973 | 1.000 (0.997) | 1.005 | 0.996 (0.989) |
| `radicals` | `+rust+gmpy2` | 23.0 | **1.011** (1.005) | 1.010 | 0.965 | 1.002 (1.001) | 0.998 | 0.985 (0.957) |
| `concatenation` | pure Python | 103.3 | **1.037** (1.032) | 1.000 | 1.094 | **1.036** (1.038) | 1.000 | **1.036** (1.036) |
| `concatenation` | `+gmpy2` | 99.3 | 1.004 (1.004) | 0.999 | 0.998 | 1.002 (1.001) | 1.008 | 1.006 (0.994) |
| `concatenation` | `+rust` | 7.68 | 0.998 (0.996) | 1.000 | 1.050 | 0.996 (0.997) | 1.000 | 1.002 (1.010) |
| `concatenation` | `+rust+gmpy2` | 7.69 | 1.001 (1.000) | 1.002 | 1.035 | 0.995 (0.998) | 1.000 | 1.001 (1.005) |
| `padding` | pure Python | 126.2 | **1.027** (1.023) | 1.000 | 0.710 | **1.027** (1.033) | 0.999 | **1.021** (1.016) |
| `padding` | `+gmpy2` | 123.5 | **1.012** (1.000) | 1.009 | 1.256 | 0.999 (1.007) | 1.000 | 0.994 (0.998) |
| `padding` | `+rust` | 8.40 | 0.988 (0.974) | 0.982 | 0.923 | 0.995 (0.997) | 1.000 | 1.002 (1.000) |
| `padding` | `+rust+gmpy2` | 8.39 | 1.002 (1.018) | 1.007 | 1.100 | 1.000 (1.007) | 1.000 | 0.990 (0.997) |
| `radical_embedding` | pure Python | 615.2 | 0.993 (1.009) | 0.995 | 0.951 | 0.999 (0.996) | 1.002 | 0.998 (0.998) |
| `radical_embedding` | `+gmpy2` | 616.4 | 1.001 (1.006) | 0.999 | 1.101 | 1.000 (1.001) | 0.999 | 1.006 (1.013) |
| `radical_embedding` | `+rust` | 14.1 | 0.991 (1.008) | 1.008 | 1.047 | 0.990 (0.987) | 1.005 | 0.981 (0.982) |
| `radical_embedding` | `+rust+gmpy2` | 14.0 | 0.984 (1.000) | 0.990 | 0.574 | 0.982 (0.982) | 0.995 | 0.985 (0.964) |
| `thermometer` | pure Python | 2,316.7 | 1.000 (1.005) | 1.003 | 1.013 | 1.003 (1.002) | 1.001 | 1.002 (0.998) |
| `thermometer` | `+gmpy2` | 2,315.3 | 0.999 (0.998) | 0.998 | 0.995 | 1.003 (1.004) | 1.002 | 0.997 (1.007) |
| `thermometer` | `+rust` | 44.3 | **1.079** (1.027) | 1.124 | 0.972 | 0.997 (1.001) | 0.999 | 0.955 (0.973) |
| `thermometer` | `+rust+gmpy2` | 45.3 | **1.097** (1.005) | 0.994 | 1.050 | 1.002 (1.002) | 1.005 | 0.945 (0.978) |
| `patterns` | pure Python | 597.1 | 1.002 (1.002) | 1.000 | 1.006 | 1.003 (1.001) | 1.003 | 0.998 (0.992) |
| `patterns` | `+gmpy2` | 597.4 | 1.001 (0.996) | 1.001 | 0.996 | 0.998 (1.001) | 0.997 | 0.996 (1.014) |
| `patterns` | `+rust` | 24.5 | 0.992 (1.000) | 0.993 | 1.330 | 0.998 (0.996) | 0.999 | 0.993 (1.003) |
| `patterns` | `+rust+gmpy2` | 24.6 | 1.004 (0.998) | 1.003 | 1.013 | 0.999 (0.988) | 1.000 | 0.982 (0.989) |

**Faster than 4.1.0**, with 8 threads:
- `records`, 0.014 of its time in pure Python and 0.098 with `ceexp-core`, by the direct enumeration of #428;
- `algebraic`, 0.016 to 0.035 (#431);
- `ln` with `ceexp-core`, 0.121 and 0.122 (#442, #443);
- `digits` with `ceexp-core`, 0.681 and 0.687 (#432);
- `expansions` with both backends, 0.723 (#426, §3.4);
- `pi`, 0.871 to 0.912 in the four configurations.

**`records`, the deviation of 4.1.0 among the public calls, is closed.** 4.1.0 took 1.023 to 1.049 of the time of 4.0.0 for it. The release takes 0.014 to 0.124 of that time, and its peak is 9.8 to 12.5 MiB lower than that of 4.1.0.

**On one CPU, 62 of 64 cells are at or below 1.01.** The two above it, at both the best and the median, are `concatenation` (1.036) and `padding` (1.027) in pure Python, whose code did not change: §3.5 shows that the layout of the process accounts for them. This is the quietest of the three comparisons, with an A/A from 0.995 to 1.009.

**With 8 threads, 57 of 64 cells are.** The same two cells read 1.037 and 1.027, as in the rehearsal. Three of the other five are above at the best only, and at or below 1.01 in the rehearsal and on one CPU: `radicals` with `+rust` (1.010, median 1.000) and with both backends (1.011, median 1.005), and `padding` with `+gmpy2` (1.012, median 1.000). The last two are `thermometer`, which runs on the pool: with `+rust` (1.079, median 1.027, with an A/A of 1.124; the rehearsal read 1.016 and 0.977) and with both backends (1.097, median 1.005; the rehearsal 0.994). On one CPU it reads 0.997 and 1.002. Repeated in 21 rounds, `+rust` reads 0.999 (median 1.011) and both backends 1.057 (median 0.993). The best of this call is not a steady figure: a few runs of either version take 39 to 41 ms, and the middle half take 43 to 48. Over the 43 rounds of the three runs, the median of the release is 0.992 of that of 4.1.0 with `+rust` and 0.983 with both backends: no regression.

**Against 4.0.0**, 61 of 64 cells are at or below 1.01. The three above are `digits` (1.020), `concatenation` (1.036) and `padding` (1.021) in pure Python (§3.5).

### 3.3 Peak

The lowest of 11 rounds, in MiB. The growth of the call is the peak minus the resident set after the imports, at the median.

| workload | configuration | 4.1.0 | 4.2.0 | difference | of the import | of the call | ratio | A/A |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `digits` | pure Python | 26.1 | 26.3 | +0.27 | +0.34 | +0.01 | **1.010** | 1.004 |
| `digits` | `+gmpy2` | 30.7 | 30.9 | +0.29 | +0.30 | -0.01 | 1.009 | 1.000 |
| `digits` | `+rust` | 25.0 | 25.4 | +0.31 | +0.34 | +0.05 | **1.012** | 0.999 |
| `digits` | `+rust+gmpy2` | 29.8 | 30.0 | +0.21 | +0.34 | -0.11 | 1.007 | 1.000 |
| `expansions` | pure Python | 24.9 | 25.1 | +0.27 | +0.32 | -0.09 | **1.011** | 1.001 |
| `expansions` | `+gmpy2` | 29.8 | 30.2 | +0.41 | +0.30 | +0.07 | **1.014** | 1.001 |
| `expansions` | `+rust` | 28.0 | 28.6 | +0.55 | +0.33 | +0.04 | **1.020** | 1.005 |
| `expansions` | `+rust+gmpy2` | 33.3 | 33.9 | +0.64 | +0.28 | +0.33 | **1.019** | 1.002 |
| `pi` | pure Python | 24.3 | 24.6 | +0.25 | +0.32 | -0.09 | **1.010** | 0.998 |
| `pi` | `+gmpy2` | 28.8 | 27.9 | -0.94 | +0.33 | -1.33 | 0.967 | 1.001 |
| `pi` | `+rust` | 23.8 | 24.1 | +0.25 | +0.31 | -0.06 | **1.011** | 0.999 |
| `pi` | `+rust+gmpy2` | 28.5 | 28.8 | +0.30 | +0.33 | +0.02 | **1.011** | 0.997 |
| `ln` | pure Python | 21.0 | 21.3 | +0.29 | +0.32 | -0.04 | **1.014** | 1.000 |
| `ln` | `+gmpy2` | 25.5 | 25.8 | +0.24 | +0.31 | -0.07 | 1.009 | 1.000 |
| `ln` | `+rust` | 21.8 | 22.3 | +0.44 | +0.31 | +0.10 | **1.020** | 1.001 |
| `ln` | `+rust+gmpy2` | 26.5 | 26.9 | +0.45 | +0.34 | +0.06 | **1.017** | 0.997 |
| `zeta` | pure Python | 22.8 | 23.1 | +0.30 | +0.33 | -0.02 | **1.013** | 1.000 |
| `zeta` | `+gmpy2` | 27.7 | 28.0 | +0.25 | +0.31 | +0.01 | 1.009 | 1.000 |
| `zeta` | `+rust` | 23.7 | 24.0 | +0.35 | +0.30 | +0.04 | **1.015** | 0.998 |
| `zeta` | `+rust+gmpy2` | 28.2 | 28.6 | +0.41 | +0.37 | -0.04 | **1.015** | 0.998 |
| `algebraic` | pure Python | 20.7 | 20.9 | +0.17 | +0.27 | -0.11 | 1.008 | 0.996 |
| `algebraic` | `+gmpy2` | 25.8 | 26.0 | +0.14 | +0.33 | -0.22 | 1.005 | 1.001 |
| `algebraic` | `+rust` | 22.3 | 22.5 | +0.16 | +0.33 | -0.26 | 1.007 | 0.999 |
| `algebraic` | `+rust+gmpy2` | 27.4 | 27.4 | -0.02 | +0.36 | -0.27 | 0.999 | 1.002 |
| `primes` | pure Python | 45.7 | 46.0 | +0.28 | +0.30 | -0.05 | 1.006 | 1.000 |
| `primes` | `+gmpy2` | 50.3 | 50.8 | +0.42 | +0.25 | +0.12 | 1.008 | 1.001 |
| `primes` | `+rust` | 47.5 | 47.7 | +0.18 | +0.33 | +0.03 | 1.004 | 0.998 |
| `primes` | `+rust+gmpy2` | 52.2 | 52.5 | +0.30 | +0.38 | -0.05 | 1.006 | 0.999 |
| `semiprimes` | pure Python | 40.6 | 40.9 | +0.29 | +0.31 | -0.01 | 1.007 | 1.001 |
| `semiprimes` | `+gmpy2` | 45.1 | 45.4 | +0.30 | +0.32 | -0.02 | 1.007 | 1.001 |
| `semiprimes` | `+rust` | 37.6 | 38.0 | +0.36 | +0.29 | -0.04 | 1.009 | 1.001 |
| `semiprimes` | `+rust+gmpy2` | 42.1 | 42.6 | +0.49 | +0.38 | +0.00 | **1.012** | 1.003 |
| `records` | pure Python | 32.9 | 22.9 | -9.99 | +0.32 | -10.34 | 0.696 | 1.000 |
| `records` | `+gmpy2` | 37.3 | 27.5 | -9.81 | +0.36 | -10.19 | 0.737 | 1.001 |
| `records` | `+rust` | 36.0 | 23.9 | -12.15 | +0.32 | -12.57 | 0.663 | 1.001 |
| `records` | `+rust+gmpy2` | 40.9 | 28.4 | -12.46 | +0.32 | -12.77 | 0.695 | 1.000 |
| `z_inv_b_primes` | pure Python | 33.6 | 34.0 | +0.33 | +0.32 | +0.01 | 1.010 | 0.999 |
| `z_inv_b_primes` | `+gmpy2` | 38.3 | 38.7 | +0.44 | +0.30 | +0.13 | **1.011** | 1.000 |
| `z_inv_b_primes` | `+rust` | 35.3 | 35.6 | +0.31 | +0.33 | -0.05 | 1.009 | 0.998 |
| `z_inv_b_primes` | `+rust+gmpy2` | 40.0 | 40.3 | +0.29 | +0.35 | -0.14 | 1.007 | 0.999 |
| `radicals` | pure Python | 31.6 | 31.9 | +0.30 | +0.28 | +0.00 | 1.010 | 1.000 |
| `radicals` | `+gmpy2` | 36.2 | 36.5 | +0.39 | +0.32 | -0.02 | **1.011** | 1.003 |
| `radicals` | `+rust` | 33.8 | 34.2 | +0.41 | +0.42 | +0.08 | **1.012** | 1.002 |
| `radicals` | `+rust+gmpy2` | 38.3 | 38.7 | +0.45 | +0.30 | +0.07 | **1.012** | 1.003 |
| `concatenation` | pure Python | 37.9 | 38.2 | +0.26 | +0.34 | -0.07 | 1.007 | 1.000 |
| `concatenation` | `+gmpy2` | 42.3 | 42.6 | +0.30 | +0.32 | +0.03 | 1.007 | 1.000 |
| `concatenation` | `+rust` | 25.1 | 25.5 | +0.37 | +0.32 | -0.12 | **1.015** | 1.003 |
| `concatenation` | `+rust+gmpy2` | 29.7 | 30.0 | +0.30 | +0.32 | +0.01 | **1.010** | 1.001 |
| `padding` | pure Python | 40.4 | 40.7 | +0.35 | +0.34 | +0.00 | 1.009 | 1.000 |
| `padding` | `+gmpy2` | 45.0 | 45.2 | +0.21 | +0.33 | +0.09 | 1.005 | 0.999 |
| `padding` | `+rust` | 25.4 | 25.7 | +0.24 | +0.34 | -0.13 | 1.010 | 0.998 |
| `padding` | `+rust+gmpy2` | 30.0 | 30.2 | +0.20 | +0.37 | -0.06 | 1.007 | 1.000 |
| `radical_embedding` | pure Python | 22.1 | 22.3 | +0.24 | +0.30 | -0.05 | **1.011** | 0.999 |
| `radical_embedding` | `+gmpy2` | 26.7 | 27.0 | +0.31 | +0.28 | -0.02 | **1.012** | 1.000 |
| `radical_embedding` | `+rust` | 23.1 | 23.3 | +0.26 | +0.38 | -0.03 | **1.011** | 1.000 |
| `radical_embedding` | `+rust+gmpy2` | 27.6 | 27.9 | +0.27 | +0.40 | -0.11 | 1.010 | 1.000 |
| `thermometer` | pure Python | 67.4 | 67.6 | +0.25 | +0.30 | -0.12 | 1.004 | 0.999 |
| `thermometer` | `+gmpy2` | 71.8 | 72.0 | +0.22 | +0.31 | +0.07 | 1.003 | 0.998 |
| `thermometer` | `+rust` | 38.5 | 38.9 | +0.36 | +0.32 | -0.22 | 1.009 | 0.997 |
| `thermometer` | `+rust+gmpy2` | 43.4 | 43.6 | +0.22 | +0.35 | -0.03 | 1.005 | 0.998 |
| `patterns` | pure Python | 36.8 | 37.1 | +0.31 | +0.33 | +0.05 | 1.008 | 1.002 |
| `patterns` | `+gmpy2` | 41.4 | 41.5 | +0.18 | +0.30 | -0.09 | 1.004 | 1.000 |
| `patterns` | `+rust` | 38.4 | 38.5 | +0.17 | +0.30 | -0.00 | 1.004 | 0.996 |
| `patterns` | `+rust+gmpy2` | 42.9 | 43.2 | +0.25 | +0.37 | -0.05 | 1.006 | 0.999 |

- **`records` needs 9.8 to 12.5 MiB less** (32.9 → 22.9 MiB in pure Python).
- **The other 60 cells are 0.29 MiB higher at the median**, about the growth of the import (0.32 MiB at the median, from 0.25 to 0.42): 4.2.0 is a larger package. The growth of the call itself stays within 0.13 MiB of 4.1.0 or below it, but for one cell.
- **That cell is `expansions` with both backends**, 0.64 MiB higher, 0.33 MiB of them in the call (§3.4).
- 25 of the 64 cells are above 1.01, by 0.24 to 0.64 MiB each. The A/A of the peak runs from 0.996 to 1.005. Against 4.0.0 the import takes 0.48 MiB more at the median, and the largest rise is 0.88 MiB, of the same cell.

### 3.4 The peak of `expansions` with both backends

With `gmpy2` and `ceexp-core` both installed, #426 measured again the size thresholds above which `auto` keeps the `gmpy2` path. It removed the threshold of the continued-fraction kernel (`2^18` bits in 4.1.0) and raised those of Engel and Pierce from `2^16` to `2^21`. The interval of `expansions`, 100,000 digits, has about 332,000 bits. With both backends, 4.1.0 ran these three maps on the `gmpy2` path, and the release runs them on the kernels: `+rust+gmpy2` now behaves as `+rust` alone, faster and with the memory of the kernels. #426 records the trade-off: its thresholds weigh time only, and during a call the kernels hold two to four times as much memory as the `gmpy2` path.

One map per fresh process, the growth of the call alone (`VmHWM` after the call over `VmRSS` before it), with `MALLOC_MMAP_THRESHOLD_` fixed, on one thread:

| map | 4.1.0 | release |
| :--- | ---: | ---: |
| continued fraction | 93.0 ms, 3.83 MiB | 50.6 ms, 5.63 MiB |
| Engel | 21.1 ms, 2.07 MiB | 17.9 ms, 2.50 MiB |
| Pierce | 20.8 ms, 2.14 MiB | 17.5 ms, 2.71 MiB |
| Lüroth | 39.9 ms, 6.86 MiB | 40.6 ms, 6.89 MiB |
| greedy Egyptian | 15.4 ms, 1.90 MiB | 14.7 ms, 1.89 MiB |

In the other three configurations the maps keep their path, and their growth moves by at most 0.22 MiB. The whole call grows by about 0.4 MiB (7.8 → 8.2 MiB), since its peak is that of the Lüroth map, the same in both, plus the results it keeps. Under the default of glibc, which §6.1 keeps, the `mmap` threshold follows what the process has allocated and freed before the call, so the same call reads from no difference to 3.6 MiB more: a single process of each version gave 34.3 → 37.2 MiB resident, and the three runs of the matrix of §6.1 gave +2.8 to +3.2, −1.5 to +0.4 and, on the release tree, +3.2 to +3.6 MiB charged. In this run, with the threshold fixed, the cell goes from 173.3 to 125.4 ms and from 33.3 to 33.9 MiB, 0.28 MiB of them in the import and 0.33 in the call.

### 3.5 Pure Python cells above 1.01: the layout of the process

Five cells of pure Python read above 1.01 against 4.1.0 in this run or in the rehearsal: `concatenation` (1.037 in both), `padding` (1.027 in both), `primes` (0.996 here, 1.016 in the rehearsal), `z_inv_b_primes` on one CPU (1.003 and 1.016) and `digits` (1.006 and 1.012). Their code is the same in 4.1.0 and 4.2.0 on the whole path, except the sieve of `primes` and `z_inv_b_primes` (#430):
- `concatenation` and `padding` run `pad_func` and `format_in_base`, which returns `str(n)` in base 10; their module differs in one comment.
- `digits` runs `copeland_erdos_digits` and `constant._iter_primes`, byte for byte the same in 4.0.0, 4.1.0 and 4.2.0.
- `iter_z_inv_b_primes` is unchanged; it filters `iter_primes`.

Two controls tell the code from the layout.

**`+gmpy2`, a natural control.** In these five calls `+gmpy2` runs the same Python code as pure Python: gmpy2 is imported, which moves where the objects of the process sit, and never called. With it, `concatenation` and `padding` read 0.999 to 1.012 (the highest, with a median of 1.000 and an A/A of 1.009) against 4.1.0 on x86_64 and 0.987–1.002 in the three runs on aarch64, and `primes` 1.001 to 1.009 on x86_64.

**A/A′ with unused functions.** As on aarch64 (§7), and with the same modules imported by the release tree as well: `benchmarks/ab_release.py` on the five calls, run on the machine of this report with Antigravity open (load 1.3–1.8 with the run itself), 11 rounds, 3,300 runs with one digest per call, A/A of the time 0.988–1.017. Best ratio to 4.1.0 unchanged (median):

| tree | `concatenation` | `padding` | `digits` | `primes` | `z_inv_b_primes` |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 4.2.0 | 1.037 (1.042) | 1.030 (1.022) | 1.012 (1.004) | 1.009 (1.031) | 1.015 (1.015) |
| 4.1.0 with 450 functions that nothing calls | 1.034 (1.043) | 1.005 (1.012) | 0.992 (0.978) | 0.998 (1.007) | 1.000 (0.994) |
| 4.1.0 with 900 | 1.000 (1.012) | 1.003 (0.998) | 0.993 (0.985) | 0.997 (0.980) | 1.007 (1.007) |
| 4.2.0 with 450 | 1.034 (1.035) | 1.010 (1.016) | 0.996 (1.005) | 1.010 (1.013) | 1.002 (1.001) |
| 4.2.0 with 900 | 1.002 (0.995) | 1.001 (1.006) | 1.001 (0.994) | 1.016 (1.008) | 1.013 (1.004) |

The import of the 450 functions adds 236 KiB to the resident set and that of the 900 616 KiB; 4.2.0 adds 368 KiB to 4.1.0's (§3.3). The code of 4.1.0 reads 3.4 % slower at `concatenation` with 450 unused functions, and the code of 4.2.0 as fast as 4.1.0 with 900: the 3.7 % comes and goes with the layout alone. So do the differences at `padding`, `digits` and `z_inv_b_primes`, and with gmpy2 imported the same code of `digits` reads from 1.007 to 1.032 across these trees.

**`primes`.** The pads do not move it, so its sieve takes three more checks:
- The sieve of #430 does the same work at `10^7`: 84 segments against 77 (the first eight of 256 to 32,768 bytes), 0.03 % more bytes scanned, 0.7 % more slice assignments, and three recomputations of the base primes up to 4,096. That is at most about 0.15 % of the time.
- In one process, alternating the two functions over 15 rounds, 4.2.0 / 4.1.0 reads from 0.988 to 1.018, depending on the order in which they were loaded.
- In fresh processes started as `ab_release.py` starts them, with one line more in the child, which holds a buffer of k bytes before the call (k from 0 to 3,584 in steps of 512), 4.2.0 / 4.1.0 reads from 0.991 to 1.010 at the best for every k, and 0.993 at k = 0; 4.1.0's own best moves by 1.6 % with k.

The 1.01–1.02 of `primes` belongs to the layout of that process, not to the sieve.

## 4. Block latency of `.ceexp` v3 at `10^7` terms (B3.2)

| backend | block size | blocks | container (MB) | open (ms) | open reader: p50 / p95 / max (ms) | one-shot: p50 / p95 / max (ms) | `to_ceexp` (s) | `from_ceexp` (s) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| stdlib | 50,000 | 200 | 8.84 | 1.42–1.45 | 11.9 / 14.3 / 21.3 | 13.4 / 15.2 / 19.5 | 2.42 | – |
| stdlib | 100,000 | 100 | 8.82 | 0.74–0.75 | 23.6 / 36.0 / 48.5 | 24.5 / 36.2 / 48.6 | 2.41 | 4.05 |
| rust | 50,000 | 200 | 8.84 | 1.40–1.44 | 2.9 / 3.5 / 5.3 | 4.3 / 5.3 / 6.2 | 0.86 | – |
| rust | 100,000 | 100 | 8.82 | 0.75–0.75 | 5.7 / 6.4 / 6.9 | 6.5 / 7.3 / 9.2 | 0.86 | 1.12 |

**The definition of done of B3.2 is met, but for isolated pauses of the machine**: a block of a `10^7`-term certificate verified in under 50 ms on `stdlib` and on `rust`. In this run the slowest of 768 queries per backend took 48.6 ms on `stdlib` (one-shot, blocks of 100,000 terms) and 9.2 ms on `rust`. The three runs on `stdlib` do not agree at the tail: the first one gave that maximum and a 95th percentile of 36.2 ms, the other two maxima of 30.2 and 31.6 ms and a 95th percentile of 26.7 ms. The rehearsal's maximum was 30.2 ms, and that of the run of 4.1.0 40.6 ms. The medians on `rust` are those of the run of 4.1.0 (2.9, 4.3, 5.7 and 6.5 ms), and those on `stdlib` are 1.5 to 2.9 % above them (11.6, 13.2, 23.0 and 23.8 ms), a difference between the two days, as the comparison below shows.

**Side by side.** The run times the release alone, as that of 4.1.0 timed 4.1.0 alone. Both versions ran the same loop once more the same evening (§1), in fresh processes and in a random order, 7 rounds: the 50th and 95th percentiles at the median of the rounds, and the slowest query of all of them.

| backend | query | block size | 4.1.0: p50 / p95 / max (ms) | 4.2.0: p50 / p95 / max (ms) | p50, 4.2.0 / 4.1.0 |
| :--- | :--- | ---: | ---: | ---: | ---: |
| stdlib | open reader | 50,000 | 11.9 / 12.5 / 21.9 | 11.9 / 12.5 / 25.0 | 0.997 |
| stdlib | one-shot | 50,000 | 13.4 / 14.1 / 26.4 | 13.4 / 14.2 / 27.4 | 1.006 |
| stdlib | open reader | 100,000 | 23.8 / 26.3 / 36.4 | 23.8 / 26.3 / 48.6 | 0.999 |
| stdlib | one-shot | 100,000 | 24.7 / 26.7 / 50.4 | 24.6 / 27.4 / 52.2 | 0.996 |
| rust | open reader | 50,000 | 2.9 / 3.1 / 5.6 | 2.9 / 3.1 / 5.1 | 1.000 |
| rust | one-shot | 50,000 | 4.3 / 4.6 / 8.2 | 4.3 / 4.6 / 7.5 | 0.994 |
| rust | open reader | 100,000 | 5.8 / 6.4 / 8.5 | 5.8 / 6.0 / 9.5 | 0.998 |
| rust | one-shot | 100,000 | 6.6 / 7.0 / 8.7 | 6.5 / 6.9 / 9.7 | 0.996 |

The medians of the two versions agree within 0.6 %. On `stdlib` one query in 1,792 of each version passed 50 ms, 50.4 ms in 4.1.0 and 52.2 ms in the release, both in the fifth round. Every round asks for the same blocks, and in other rounds the slowest query took 28.2 and 28.1 ms: the excess is a pause of the machine, not work of the block.

## 5. `NLPReal.digits` on balls (#443)

`benchmarks/bench_nlpreal_digits.py` against 4.1.0 and 4.0.0, in fresh processes: 5 rounds at 10,000 and 30,000 places, 11 at 100,000 for the three cheap calls, and one for the last call, which takes over six minutes on the intervals of 4.1.0. Every column returned the same digits.

| call | places | rounds | 4.1.0 | 4.2.0 | 4.1.0 / 4.2.0 best | median | A/A | 4.0.0 / 4.2.0 | growth 4.1.0 → 4.2.0 (MiB) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `sqrt(2) + 3^(1/3) / 7` | 10,000 | 5 | 2.25 ms | 1.35 ms | 1.67× | 1.67× | 0.993 | 1.68× | 0.7 → 0.8 |
| `sqrt(2) + 3^(1/3) / 7` | 30,000 | 5 | 11.25 ms | 6.71 ms | 1.68× | 1.68× | 1.001 | 1.66× | 0.9 → 1.0 |
| `(sqrt(2) sqrt(3) - 1/3)^3 / 5^(1/5)` | 10,000 | 5 | 3.96 ms | 2.36 ms | 1.68× | 1.68× | 1.000 | 1.71× | 0.8 → 0.8 |
| `(sqrt(2) sqrt(3) - 1/3)^3 / 5^(1/5)` | 30,000 | 5 | 21.03 ms | 12.37 ms | 1.70× | 1.70× | 0.996 | 1.68× | 1.4 → 1.3 |
| `pi e - ln2` | 10,000 | 5 | 13.54 ms | 13.58 ms | 1.00× | 1.02× | 1.013 | 1.00× | 1.4 → 1.5 |
| `pi e - ln2` | 30,000 | 5 | 72.68 ms | 72.72 ms | 1.00× | 1.01× | 0.994 | 0.98× | 4.1 → 3.7 |
| `exp(sin(1/3)) atan(7/5)` | 10,000 | 5 | 1.5 s | 119 ms | 12.72× | 12.74× | 0.997 | 12.66× | 1.9 → 1.7 |
| `exp(sin(1/3)) atan(7/5)` | 30,000 | 5 | 22.3 s | 1.4 s | 15.57× | 15.59× | 1.001 | 15.57× | 4.2 → 4.2 |
| `sqrt(2) + 3^(1/3) / 7` | 100,000 | 11 | 63.49 ms | 34.44 ms | 1.84× | 1.78× | 0.999 | 1.84× | 2.5 → 2.2 |
| `(sqrt(2) sqrt(3) - 1/3)^3 / 5^(1/5)` | 100,000 | 11 | 97.41 ms | 53.72 ms | 1.81× | 1.76× | 0.974 | 1.83× | 3.2 → 2.8 |
| `pi e - ln2` | 100,000 | 11 | 350 ms | 353 ms | 0.99× | 1.00× | 1.008 | 1.00× | 12.9 → 12.8 |
| `exp(sin(1/3)) atan(7/5)` | 100,000 | 1 | 376.2 s | 19.4 s | 19.37× | 19.37× | 1.073 | 17.52× | 13.2 → 13.2 |
| `exp(sin(1/3)) atan(7/5)`, repeated | 100,000 | 1 | 371.9 s | 21.7 s | 17.16× | 17.16× | 0.927 | 17.06× | 13.2 → 13.0 |

- **Elementary functions**: 12.7 times faster at 10,000 places and 15.6 times at 30,000. At 100,000 places one call of the intervals takes about six minutes, and single calls do not repeat well: from 340 to 403 s on the intervals of 4.0.0 and 4.1.0, and 19.4 and 21.7 s on balls, over this run and its repetition. From the best of four calls of 4.1.0 (344.6 s) to the best of two of the release, the gain is 17.7 times. The rehearsal, whose A/A was 1.002, read 17.4.
- **Roots**: 1.67 to 1.84 times faster.
- **Sums and products of `pi`, `e` and `ln2`: no gain**, 0.99 to 1.02 times. Their constants come from the same kernels.

#443 measured 13.2, 15.9 and 20.3 times for the elementary functions, 1.67 to 1.82 for the roots and 1.02 to 1.10 for the constants, on a machine that a CI runner shared. The figures of this section replace them. The 2 to 4 times that the backlog asked of `NLPReal.digits` hold for the elementary functions only.

## 6. Modest machines

### 6.1 Memory caps

Each of the 16 public calls runs in a fresh process under a cap of 256, 128, 56 and 40 MiB on one logical CPU (`taskset -c 3`, `RAYON_NUM_THREADS=1`), under the four configurations of each of the three versions: 768 cells. The cap is `MemoryMax` of a transient scope of systemd (`systemd-run --user --scope -p MemoryMax=… -p MemorySwapMax=0`), so it bounds the memory charged to the process's cgroup: its anonymous memory and the file pages it brings in. It stands for a process limited to its own memory, as a container's memory limit does, not for a whole machine with that much RAM. glibc keeps its defaults here, as a user's process has them.

A call fits under a cap when it returns under it. The caps run from the largest down, and a call that does not fit under one cap is not run under the smaller ones. Right after the call, before any digest, the child reads the peak charged to the cgroup (`memory.peak`), the one the cap bounds, and the resident peak (`VmHWM`, which also counts the pages of shared libraries already cached, about 10 MiB, so it can exceed the cap). It then hashes the canonical text of `bench_release.py` piece by piece where that text is a string or a list, which gives the same SHA-256 without building it at once: built at once, the text of `primes` raised the peak from 37 to 76 MiB. The digest phase added at most 5.0 MiB to the charged peak of a run that computed it. The times are indicative only: one run per cap, under load.

| version | 40 MiB | 56 MiB | 128 MiB | 256 MiB |
| :--- | ---: | ---: | ---: | ---: |
| 4.0.0 | 61 of 64 | 62 of 64 | 64 of 64 | 64 of 64 |
| 4.1.0 | 61 of 64 | 62 of 64 | 64 of 64 | 64 of 64 |
| release | 61 of 64 | 62 of 64 | 64 of 64 | 64 of 64 |

- **Every call fits in 128 MiB on one CPU, in every version and configuration.** In 40 MiB, all but three: `thermometer` in pure Python and with `gmpy2`, which needs 128 MiB in every version (57.9 to 58.4 MiB charged, and 60.9 to 61.7), and `primes` with both backends, which needs 56 MiB in every version (40.4 to 41.0 MiB charged). No version fits a call that another does not.
- **Same results.** The 753 runs that computed a digest gave one digest per call, across the three versions, the four configurations and the caps. On 20 cells the streamed digest was checked against that of `bench_release.py`.
- **Peaks.** `records` falls from 23.3–28.6 to 13.2–16.3 MiB charged, by the direct enumeration of #428. With no cap in reach (256 MiB), the other cells of the release are 0.27 MiB higher than those of 4.1.0 at the median, about the growth of the import (0.32 MiB at the median). The one cell above 0.9 MiB is `expansions` with both backends, 3.2 to 3.6 MiB higher, which depends on the history of the process under the default of glibc and is 0.4 MiB with its threshold fixed (§3.4).

### 6.2 Time on one CPU

The matrix ran under load, one run per cap, and always in the order 4.0.0, 4.1.0, release within each call, so its times compare nothing. Its first run, on the tree of the rehearsal, put the release behind 4.1.0 in seven cells: `primes` `+rust+gmpy2` 1.19 and `+rust` 1.09, `patterns` `+rust+gmpy2` 1.16 and `+gmpy2` 1.11, `thermometer` pure 1.13, `padding` pure 1.07 and `expansions` pure 1.04 (the least time over the caps). Fresh processes of both versions in alternation, in a random order, on the same CPU, gave none of it:

| call | alternations × calls | first call, least | first call, median | later calls, least | later calls, median |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `primes` `+rust` | 16 × 7 | 0.996 (42.68 → 42.51 ms) | 0.994 | 0.999 | 1.001 |
| `primes` `+rust+gmpy2` | 16 × 7 | 0.991 (43.00 → 42.60 ms) | 0.991 | 1.002 | 1.001 |
| `patterns` `+rust+gmpy2` | 30 × 9 | 1.001 (23.44 → 23.47 ms) | 1.003 | 1.003 | 1.004 |
| `patterns` `+gmpy2` | 10 × 4 | 0.998 (601.8 → 600.5 ms) | 0.993 | 1.004 | 1.003 |
| `thermometer` pure | 6 × 2 | 1.001 (2,329.7 → 2,332.6 ms) | 1.001 | 1.000 | 1.000 |
| `padding` pure | 12 × 5 | 1.000 (123.89 → 123.91 ms) | 1.002 | 1.002 | 1.010 |
| `expansions` pure | 8 × 3 | 1.004 (747.2 → 750.4 ms) | 1.000 | 0.996 | 0.996 |

Under A5.2 on one CPU, with the 16 calls under the four configurations and 11 rounds (§3.2), 62 of the 64 cells are at or below 1.01 at the best, with an A/A from 0.995 to 1.009. The cells of `primes`, `patterns`, `thermometer` and `expansions` read from 0.995 to 1.005 there, and 0.729 for `expansions` with both backends. The two cells above are `concatenation` (1.036) and `padding` (1.027) in pure Python, explained in §3.5.

## 7. Second architecture: Linux aarch64

**Runs.** The workflow `.github/workflows/release-aarch64.yml` runs §2 and §3 on the `ubuntu-24.04-arm` runner of GitHub: the release tree, `v4.1.0` and `v4.0.0` from `git archive`, built with the pinned toolchain (rustc 1.100.0) in the release profile at paths of the same length, bytecode compiled, Python 3.12 with gmpy2, 11 rounds, seed 20261224. It ran three times, each on a Neoverse-N2 with 4 vCPU and for 48 minutes: twice before #488 (runs 51469756162 and 51479204903), and once on the release tree (51670565736). Three figures in a row are those of the three runs, in that order. A hosted runner is a shared virtual machine, and the pool behind its label mixes processors (`powmod_neon_aarch64.md`), so each ratio is read within its run and with its A/A control.

**Same results.** In every run each of the 16 public calls returned one SHA-256 under its four configurations of the three versions, and the 40 points of the telemetry kept their fingerprints. All of them, the 16 digests and the 40 fingerprints, are those of x86_64 (§2, §3.1).

**Telemetry against 4.1.0.** The A/A of the best spans 0.996–1.024, 0.998–1.013 and 0.984–1.010. No point is above 1.01 at both the best and the median in any run. One is above it at the best in the three, `rad_batch` at 2,000,000 (1.017, 1.013 and 1.013, with medians of 0.984, 0.993 and 1.004). One is above it at the median in the three, `conv` at 1,000 digits, by one step of its clock: the example records whole nanoseconds, and the medians are 71 and 72 ns. The three points of 4.1.0 that §2 watches read 1.000 in the three runs (`from_dec` at 1,000 digits), 1.004, 1.000 and 0.998 (`zeta_em_cold`), and 0.998, 1.000 and 1.002 (`pi_interval`).

**Public calls against 4.1.0.** A/A of the time 0.979–1.018, 0.978–1.017 and 0.989–1.023.
- *Faster in the three runs*: `records` (0.013 of the time of 4.1.0 in pure Python, 0.090–0.097 with `+rust`), `algebraic` (0.018–0.030), `ln` with `ceexp-core` (0.113–0.114), `digits` with `ceexp-core` (0.754–0.768), `expansions` with both backends (0.821–0.830) and `pi` (0.889–0.910), the same cells as on x86_64.
- *Above 1.01 at both the best and the median in the three runs*: two cells, `concatenation` in pure Python (1.029, 1.030 and 1.027, medians of 1.031) and `padding` in pure Python (1.028, 1.032 and 1.031, medians of 1.032 to 1.034). Three more stay near the threshold: `digits` in pure Python (1.009, 1.015, 1.011) and `concatenation` with `+rust` (1.017, 1.006, 1.019) and with `+rust+gmpy2` (1.009, 1.011, 1.016). No other cell is above 1.01 at both in more than one run.
- *Peaks*: 0.28 MiB higher at the median, about the growth of the import (0.25 MiB). `records` needs 9.9 to 12.5 MiB less. The largest rise is that of `expansions` with both backends (0.69 to 0.80 MiB, §3.4), then 0.50 MiB.

**Against 4.0.0.** The telemetry points slower than 4.0.0 at both the best and the median are slower in 4.1.0 already: the release tree reads from 0.998 to 1.005 against 4.1.0 at each of them, in the three runs. 4.1.0 was measured on x86_64 only (`release_4.1.0_vs_4.0.0.md`).

| point | 4.1.0 / 4.0.0, run 1 | run 2 | run 3 |
| :--- | ---: | ---: | ---: |
| `conv` at 1,000 / 10,000 / 100,000 / 1,000,000 digits | 1.029 / 1.066 / 1.071 / 1.072 | 1.044 / 1.066 / 1.071 / 1.072 | 1.044 / 1.066 / 1.071 / 1.070 |
| `mul` at 1,000 | 1.012 | 1.012 | 1.012 |
| `sqr` at 1,000 | 1.019 | 1.018 | 1.018 |
| `from_dec` at 10,000 | 1.011 | 1.010 | 1.010 |
| `pi_interval` at 1,000,000 | 1.015 | 1.012 | 1.013 |

Among the public calls, five cells are above 1.01 against 4.0.0 at both the best and the median in the three runs: `digits` in pure Python (1.022, 1.018, 1.020), `concatenation` in pure Python (1.030, 1.026, 1.034), with `+rust` (1.021, 1.026, 1.030) and with `+rust+gmpy2` (1.022, 1.034, 1.025), and `padding` in pure Python (1.038, 1.044, 1.042). They are the cells near or above the threshold against 4.1.0, whose code is that of 4.0.0 too: the controls below read their layout, not their code.

**Controls that change only where the code sits.** For each of these points the source on its whole path is the same in the versions compared. `concatenation` and `padding` run `pad_func` and `format_in_base` in Python, whose module differs in one comment, and `pad_const_digits`, `padded` and `pad_digits` in Rust, the same since 4.0.0. `conv` is the byte round trip `from_sign_magnitude_le` and `to_sign_magnitude_le`, with `large`, `limbs` and `word_le`, the same in 4.0.0 and 4.1.0, and the same closure in `telemetry.rs`. All three versions are built with pyo3 0.30.1, rayon 1.12.0 and `codegen-units = 1`, `lto = "thin"`. Three runs on the same runner (Neoverse-N2) build controls that move only the layout, under A5.2 with 11 rounds:

| control | point | ratio to the unchanged build |
| :--- | :--- | ---: |
| 4.1.0 with 450 functions that nothing calls, imported by `ceexp/__init__.py` | `concatenation` / `padding`, pure | 1.021 / 1.015 (medians 1.026 / 1.011) |
| 4.1.0 with 900 such functions | `concatenation` / `padding`, pure | 1.000 / 1.004 |
| 4.1.0 built with every function aligned to 64 bytes | `concatenation` / `padding`, `+rust` and `+rust+gmpy2` | 0.981–0.997 |
| same | `conv` at 10,000 / 100,000 / 1,000,000 | 0.936 / 0.934 / 0.935 |
| 4.1.0 built with loops aligned to 64 bytes, or functions and blocks | `conv` at 10,000 | 0.938 |
| same | `mul` / `sqr` at 1,000, `from_dec` at 10,000, `pi_interval` | 0.992–1.000 |

The same code of 4.1.0 runs 1.1–2.6 % slower with an import of unused functions of about the size of the growth of 4.2.0's import (§3.3), and as fast as before with twice as many: the 1.03 of `concatenation` and `padding` is the layout of the process, not their code. Aligned to 64 bytes, the code of 4.1.0 converts as fast as 4.0.0: at `conv` the aligned build reads 0.934–0.936 of 4.1.0's time, and 4.0.0 reads 0.933–0.936 of it in the same run. The 7 % comes from where the loop of the conversion sits since the engine became the crate `ceexp-bigint` (#408), not from its source. `mul` and `sqr` at 1,000 digits, `from_dec` at 10,000 and `pi_interval` do not move with any alignment, though their source is the same too: the cutoffs (Karatsuba from 24 limbs for products on aarch64 and 48 for squares, Toom-3 from 128 and 160), the product kernels of aarch64 and the `#[inline]` wrappers of the dispatch are unchanged since 4.0.0, and the dispatch differs only by the NEON `powmod` of 4.1.0. Their 1.0–1.9 % against 4.0.0, which 4.2.0 neither adds to nor removes, is recorded as measured. Hardware counters on three ARM runners have found its cause since (#487, §9): the same instructions within 0.09 %, with more backend stalls.

## 8. Reproduce

**Interpreter.** Python 3.12 with gmpy2 and without `ceexp-core` installed: each version's package is given as a folder.

**Builds.** From `rust/` of each tree (a `git archive` of each tag), each tree in a profile of its own (§1). The package is `ceexp_py/python/ceexp_core/`, with `target/PROFILE/lib_native.so` copied into it as `_native.abi3.so`. Then `python -m compileall -q src ceexp_core`.

```bash
cargo build --locked --config 'profile.rr.inherits="release"' --profile rr -p ceexp_core --example telemetry
cargo build --locked --config 'profile.rr.inherits="release"' --profile rr -p ceexp_py --features pyo3/extension-module
```

**Telemetry.**

```bash
python3 benchmarks/ab_telemetry.py --build 4.1.0=/path/telemetry-4.1.0 --build 4.0.0=/path/telemetry-4.0.0 \
    --build 4.2.0=/path/telemetry-4.2.0 --rounds 11 --seed 20261224 --out /tmp/telemetry
```

**Public calls.** Against each release; on one CPU, with `RAYON_NUM_THREADS=1 taskset -c 3` in front.

```bash
MALLOC_MMAP_THRESHOLD_=131072 python3 benchmarks/ab_release.py run --base-src /path/4.1.0/src \
    --base-native /path/core-4.1.0 --src /path/4.2.0/src --native /path/core-4.2.0 --base 4.1.0 --label 4.2.0 \
    --rounds 11 --seed 20261224 --json /tmp/release.json
```

**aarch64.** The workflow `Release A/B on aarch64` does all of the above on `ubuntu-24.04-arm`, on demand: `gh workflow run release-aarch64.yml -f bases="v4.1.0 v4.0.0"`. A later release passes its own tags.

## 9. Left for later

None of these changes a result of 4.2.0, and none is a regression of it.
- **`parse_chunks` (§2.3).** Keeping the pointer of the limbs in a register across the calls of `mul_1_in` would give back the 14 ns of `from_dec` at 1,000 digits that 4.1.0 lost. It is a change of `ceexp-bigint`, to be measured on both architectures, since a change that helps the allocation of one compiler version can hurt the next. #486, for 4.3.0, reads the table of the kernels once per call and asserts the capacity before each `push`, which leaves the vector no path that grows it: the compiler then keeps the pointer and the length in registers, and `from_dec` at 1,000 digits takes 0.956 of the time of 4.2.0 on x86_64 and 0.974 on aarch64 (`benchmarks/results/parse_chunks_x86_64_aarch64.md` there).
- **Alignment of the aarch64 wheels (§7).** Functions aligned to 64 bytes give `conv` back its 3–7 % on aarch64, and loops aligned give it to 4.0.0 on x86_64 (§2.3). #487, for 4.3.0, measured both flags on every point of the telemetry and on the 16 public calls (`benchmarks/results/code_alignment_and_counters_aarch64_x86_64.md` there). Each flag alone slows something on some processor: functions, `conv` by up to 7.5 % on the i5-10300H; loops, `gcd` at 10,000 digits by 4.0 % on Neoverse-V3. Both together make `conv` 6.2–6.6 % faster on Neoverse-N2 from 10,000 digits up, move nothing by 1 % in every series on Neoverse-V3, gain nothing on x86_64, and grow the library file by 4–6 %. It recommends both for the Linux aarch64 wheel alone; the change waits for a decision and a pull request of its own.
- **The stalls behind the 1.0–1.9 % on ARM (§7)** of `mul` and `sqr` at 1,000 digits, `from_dec` at 10,000 and `pi_interval`, slower than 4.0.0 since 4.1.0, with no alignment that moves them. The counters of #487 read 0.01–0.09 % more instructions and up to 12 % more backend stalls. Since #408 the checked operations of `ceexp-bigint` return a one-byte `Error`, and the copies of their result move it in pieces that store-to-load forwarding cannot serve. With the error in a whole word (`#[repr(u64)]`, one line) the gaps of `mul`, `sqr` and `pi_interval` fall from 1.011–1.019 to 1.004–1.010 there. It is a change of `ceexp-bigint`, to be measured on x86_64 before it is made.
- **Pure Python and the layout (§3.5).** The same Python code moves by up to 3–4 % with the layout of the process, in either direction. A comparison of two versions of the package in pure Python needs an A/A′ control of that kind, besides its A/A, before a difference of that size is read as a regression.

