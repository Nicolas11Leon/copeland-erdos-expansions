# Gates G-E1 and G-E2 of v4.1.0 on `qa` (x86_64)

The phase gates of the first two epics of `v4.1.0` (`docs/plans/BACKLOG_V4_1.md`, `G-E1` and `G-E2`), measured on `qa` at `fa9cd49` (the merge of #384) against `v4.0.0`. That commit holds:

- E1 (#347): B1.1 (#348, PR #375), B1.2 (#349, PR #378) and parts (a) and (b) of B1.3 (#350, PRs #379 and #380);
- E2 (#351): B2.1 (#352, PR #382) and B2.2 (#353, PR #384).

Two pieces were still open at that commit, and neither changes what is measured here. Both have been merged since:

- **Part (c) of B1.3**, the time of `powmod_batch` with AVX-512 IFMA, needs a CPU with IFMA, which this machine lacks. It was timed on GitHub runners with IFMA (PR #397, `benchmarks/results/powmod_ifma_x86_64.md`).
- **B2.3** (#354): its first part (PR #385) adds a benchmark, its report and a test, with no change to the library.

## Verdict

| Gate | Condition | Result |
| :--- | :--- | :--- |
| G-E1 | No regression (A5.2) against 4.0.0 in the 8 kernels of `telemetry.rs` | **Met.** Ratios from 0.621 to 1.007; none above 1.01 (§2.1). |
| G-E1 | Memory O(1) of `rad_batch` on sparse batches | **Met.** `rust/ceexp_core/tests/rad_sieve_memory.rs`, run by the CI (§3). |
| G-E1 | Memory ceiling of B1.2 documented | **Met.** `25 N + 4` limbs, below `100 max(a, l) + 4` (§3). |
| G-E1 | 100 % CI green | **Met.** 31 of 31 check runs passed on `fa9cd49`. |
| G-E2 | Public API of 4.0.0 fully backward compatible | **Met.** 512 of 512 names keep their signature; 471 of 471 golden cases keep their value (§5). |
| G-E2 | Reduction measured at the boundary of `bench_release.py` | **Met.** With `ceexp-core`, `expansions` takes 0.803 and then 0.809 of the time of 4.0.0 (A/A 0.992); with gmpy2 as well, 0.864 and 0.877 (§4.3). |
| G-E2 | 0 external C dependencies | **Met.** `rust/Cargo.lock` is identical to that of 4.0.0, and none of its crates builds or links C (§6). |
| G-E2 | 4 identical backends | **Met.** Each of the 16 workloads returned one digest across its 8 configurations: 4 backends × 2 versions (§4.1). |

Both gates are met. The backlog also forbids any PR to be slower than 4.0.0, or to take a higher peak, at any measured size (rule 3, protocol A5.2). Three points outside the conditions of the gates were above the threshold of 1 % in more than one run:

1. **`copeland_erdos_digits(2_000_000)` with `ceexp-core`**, 6 % slower (5.2 ms → 5.5 ms) in four runs. B2.2 (#353) gave the private `push_decimal_ascii` a second caller, `push_decimal_i64`, and the compiler stopped inlining it into the loop over the primes (§4.4). With `#[inline(always)]` on that function, `qa` takes the time of 4.0.0 again (0.989, A/A 1.004). **Fixed** by PR #399, which makes that change: on its own build, 0.985 (A/A 0.997).
2. **`Int` squaring at `10^6` digits** in `telemetry.rs`, 9.4 % slower (A/A 0.987) in the quieter run of G-E1, and 7.3 % in the run before it. The two builds run the same instructions for it, placed at other offsets modulo 64 (§2.3). Two later runs, as noisy as the effect, neither reproduced it beyond their noise nor told the placement from the code. **Closed** by a run at rest (§2.3): there `qa` takes 0.936 of the time of 4.0.0 (A/A 1.025), and `isqrt` at `10^6`, which squares inside its square root, takes 0.990 (A/A 1.001). Two other points of that run are just above 1.01, not confirmed (§2.2).
3. **Peak of `radical_embedding` with `ceexp-core` alone**: +0.24 MiB on 22.4 MiB (1.1 %), in three runs, with no growth when gmpy2 is also loaded (§4.5). It is anonymous memory, released before the call returns; its cause is not established.

The other cells above the threshold were not confirmed by the repetition, or were held by the allocator rather than by live memory (§4.2, §4.5).

## 1. Method

**Machine and software.**
- Intel Core i5-10300H (Comet Lake, 4 cores, 8 threads), Linux, a pool of 8 threads.
- Python 3.12.3 with gmpy2 2.3.2.
- rustc and cargo 1.100.0 (the pinned toolchain of the CI).

**Builds.** Each tree is built with the settings of the `release` profile (`codegen-units = 1`, `lto = "thin"`), with `--locked`, into a profile of its own:
- the example `telemetry` of `ceexp_core`;
- `ceexp_py` with `--features pyo3/extension-module`. Its library goes, as `_native.abi3.so`, into a folder `ceexp_core/` next to the Python files of the package, the layout of maturin.

**One profile per tree.** Built one after the other into the same profile and target folder, the second tree came out in 0 s with the outputs of the first: Cargo took them as fresh. Each tree therefore has its own profile (`--config 'profile.NAME.inherits="release"' --profile NAME`), and the packages report contract version 10 for 4.0.0 and 12 for `qa`.

**Protocol A5.2.**
- Runs alternate in a new random order each round, one fresh process each.
- Each point takes the best of its rounds, and a ratio qa / 4.0.0 above 1.01 is an apparent regression, to be confirmed by a repetition.
- Every round also runs 4.0.0 a second time. The ratio of that run to the first, the A/A control, shows how far the noise reaches at each point.

No build or test ran during the measurements. The machine was not idle, though: checked at 02:22, other programs kept about 1.5 of its 8 logical CPUs busy, and its swap was full. The A/A control of each run shows how far that noise reached.

**Scripts.**
- `benchmarks/ab_telemetry.py`: the example `telemetry`, for G-E1.
- `benchmarks/bench_release.py`, then `benchmarks/ab_release.py`: the public calls, for G-E2.
- `benchmarks/api_compat.py`: the public API.

`tests/test_ab_harness.py` tests the three new scripts. §7 gives the commands.

## 2. G-E1: kernels and integer operations

`ab_telemetry.py`, 11 rounds, seed 20261220, on 2026-12-20 from 01:24 to 01:38:
- 33 runs;
- the A/A control between 0.924 and 1.039 over the 40 points;
- every fingerprint identical.

### 2.1 The 8 kernels

| kernel | size | 4.0.0 (ms) | qa (ms) | qa / 4.0.0 | A/A |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `zeta_em_cold` | 3,000 | 632.94 | 635.88 | 1.005 | 0.994 |
| `zeta_em_warm` | 3,000 | 393.81 | 395.57 | 1.004 | 1.001 |
| `rad_batch` | 2,000,000 | 7.384 | 4.585 | 0.621 | 1.005 |
| `modular_thermometer` | 200,000 | 70.22 | 69.88 | 0.995 | 0.987 |
| `primes_up_to` | 100,000,000 | 32.51 | 32.73 | 1.007 | 0.997 |
| `pi_interval` | 1,000,000 | 126.20 | 126.06 | 0.999 | 1.004 |
| `certify_rec_cf` | 100,000 | 33.95 | 31.20 | 0.919 | 0.986 |
| `power_residue_batch` | 500,000 | 3.602 | 3.504 | 0.973 | 0.976 |

None is above 1.01. Two kernels gain:
- `rad_batch` (B1.1): 0.621.
- `certify_rec_cf` (B1.2): 0.919.

### 2.2 `Int` operations

The ratio qa / 4.0.0 at `10^3` to `10^6` digits, with the A/A control in brackets:

| operation | `10^3` | `10^4` | `10^5` | `10^6` |
| :--- | ---: | ---: | ---: | ---: |
| `conv` | 0.960 (1.000) | 0.931 (1.002) | 0.974 (0.989) | 1.000 (0.999) |
| `mul` | 0.998 (0.998) | 1.008 (1.007) | 0.989 (1.001) | 0.919 (0.924) |
| `sqr` | 1.001 (0.999) | 1.002 (0.998) | **1.022** (1.039) | **1.094** (0.987) |
| `divrem` | 0.999 (1.001) | 1.003 (1.001) | 0.988 (1.017) | 1.010 (0.983) |
| `gcd` | 1.006 (1.002) | 0.996 (0.998) | 0.994 (0.998) | 1.005 (0.981) |
| `isqrt` | 0.997 (1.001) | 1.007 (1.005) | **1.022** (1.017) | **1.015** (0.993) |
| `from_dec` | 0.997 (1.001) | 0.997 (0.994) | 1.001 (1.002) | 0.997 (0.981) |
| `to_dec` | 0.996 (1.002) | 0.993 (1.000) | 0.999 (1.002) | 1.000 (1.001) |

Four points are above 1.01:
- **`sqr` and `isqrt` at `10^5`.** Their A/A control (1.039 and 1.017) reaches as far as their ratio.
- **`isqrt` at `10^6`:** 1.015, with an A/A of 0.993.
- **`sqr` at `10^6`:** 1.094 (3.807 ms → 4.164 ms), with an A/A of 0.987.

`mul` at `10^6` gives 0.919, but against the second run of 4.0.0 it gives 0.995: no gain.

**Repetitions.**
- **An earlier run** of 5 rounds, on a more loaded machine (A/A from 0.907 to 1.121, 18 of 40 points above 1.01): `sqr` at `10^6` 1.073 (A/A 1.048), `isqrt` at `10^6` 1.041 (A/A 1.003), `sqr` at `10^5` 1.113 (A/A 1.077), `isqrt` at `10^5` 0.960.
- **Two later runs** with `--only int` (§2.3):
  - 7 rounds on 8 threads, with the A/A between 0.861 and 1.159: `sqr` at `10^6` 1.005 (A/A 0.904), `isqrt` at `10^6` 0.990 (A/A 1.007), `sqr` at `10^5` 0.902 (A/A 0.861);
  - 5 rounds on one thread, with the A/A between 0.956 and 1.065: `sqr` at `10^6` 1.052 (A/A 1.065), `isqrt` at `10^6` 1.016 (A/A 1.005), `sqr` at `10^5` 0.986 (A/A 1.014).
- **A run at rest** with `--only int` (§2.3), 11 rounds on 8 threads, with the A/A between 0.970 and 1.025: `sqr` at `10^6` 0.936 (A/A 1.025), `isqrt` at `10^6` 0.990 (A/A 1.001), `sqr` at `10^5` 0.994 (A/A 1.007), `isqrt` at `10^5` 1.015 (A/A 1.005).

The ratio qa / 4.0.0 at these points, in the five runs in order:

| point | earlier run | G-E1 | 8 threads (§2.3) | one thread (§2.3) | at rest (§2.3) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `sqr` at `10^6` | 1.073 | 1.094 | 1.005 | 1.052 | 0.936 |
| `isqrt` at `10^6` | 1.041 | 1.015 | 0.990 | 1.016 | 0.990 |
| `sqr` at `10^5` | 1.113 | 1.022 | 0.902 | 0.986 | 0.994 |
| `isqrt` at `10^5` | 0.960 | 1.022 | 0.999 | 1.001 | 1.015 |
| `mul` at `10^6` | 0.882 | 0.919 | 0.983 | 1.011 | 1.012 |
| A/A over the points of the run | 0.907–1.121 | 0.924–1.039 | 0.861–1.159 | 0.956–1.065 | 0.970–1.025 |

- **`isqrt` at `10^6`** squares inside its square root (`mul::sqr` at `rust/ceexp_core/src/bigint/root.rs:253`). It was above 1.01 in three runs of five. At rest it is not slower, and neither is the squaring (§2.3).
- **`isqrt` at `10^5` and `mul` at `10^6`** were each above 1.01 in two runs of five, by at most 2.2 % and 1.2 %, and below it in the other three. At rest they give 1.015 (A/A 1.005) and 1.012 (A/A 0.990). Neither is confirmed: a second run at rest would settle them.

### 2.3 Squaring at `10^6` digits: the placement of the code

**The same instructions.** The functions on the path of `Int::sqr` at `10^6` digits compile to the same instructions in both builds. They were disassembled with `objdump -d` and compared after replacing the addresses of calls, jumps and data by their offset in the function or a mark:

| function | bytes | 4.0.0, offset mod 64 | qa, offset mod 64 | instructions | differing |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `bigint::mul::sqr` | 2,672 | 0 | 48 | 585 | 0 |
| `bigint::ntt::sqr::{closure#0}` | 458 | 32 | 16 | 124 | 0 |
| `Prime::forward_block` | 782 | 16 | 0 | 180 | 0 |
| `Prime::backward_block` | 775 | 32 | 16 | 175 | 0 |
| `Prime::load_forward` | 564 | 16 | 0 | 154 | 0 |
| `Prime::roots` | 683 | 48 | 32 | 176 | 0 |
| `ntt_forward_level_avx2` (`ceexp_asm`) | 421 | 32 | 0 | 101 | 0 |
| `ntt_backward_level_avx2` (`ceexp_asm`) | 421 | 16 | 48 | 101 | 0 |
| `bigint::ntt::garner` | 1,115 | 32 | 0 | 225 | 0 |
| `bigint::ntt::garner::{closure#1}` | 794 | 16 | 0 | 160 | 0 |
| `bigint::ntt::coefficients_from` | 3,361 | 32 | 32 | 744 | 0 |

**What changed.** The only change on that path is a name:
- B1.2 (#349) made `coefficients_from` generic over the sign of the coefficients;
- `garner` now calls its instance `coefficients_from::<false>`, which compiles to the same 744 instructions.

The code added since 4.0.0 moves the other functions, so most start at another offset modulo 64.

**Why placement can matter.** Skylake-derived cores, Comet Lake among them, are known to be sensitive to where a hot loop falls relative to 32-byte boundaries:
- their cache of decoded instructions works by windows of 32 bytes;
- the microcode for the JCC erratum keeps out of it the jumps that cross or end on such a boundary.

**Two runs to tell placement from code.** Both ran `ab_telemetry.py --only int` on the two builds as they are, and on both rebuilt with every function aligned to 64 bytes (`RUSTFLAGS="-C llvm-args=-align-all-functions=6"`). `nm` confirmed the alignment: in `ceexp_core`, all 521 functions of `qa` and all 435 of 4.0.0 start at 0 modulo 64.

| run | 4.0.0 (ms) | A/A | qa / 4.0.0 | 4.0.0-a64 / 4.0.0 | qa-a64 / 4.0.0 | qa-a64 / 4.0.0-a64 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 threads, 7 rounds, at 02:08 | 5.014 | 0.904 | 1.005 | 0.935 | 1.092 | 1.168 |
| 1 thread (`RAYON_NUM_THREADS=1`), 5 rounds, at 02:25 | 9.915 | 1.065 | 1.052 | 1.070 | 1.037 | 0.969 |

With one thread, 4.0.0 takes 9.9 ms at that point instead of 5.0 ms: the pool of `ceexp_core` reads `RAYON_NUM_THREADS` (`rust/ceexp_core/src/threads.rs:17`). The field `threads` of the JSON of `telemetry` reports the logical CPUs, 8, in both runs.

In both, the A/A control at that point (0.904 and 1.065) is as wide as the effect sought. Over the 32 points it spread from 0.861 to 1.159 and from 0.956 to 1.065: the machine was more loaded than during G-E1, when the same point took 3.8 ms on 8 threads. Neither run reproduced the 9.4 % beyond its noise, and neither tells the placement from the code.

**At rest.** The four builds ran again on 2026-12-20 from 12:46 to 13:03, with Antigravity closed: it had been running during the runs before. The run used `ab_telemetry.py --only int`, 11 rounds, seed 20261221, and the pool of 8 threads. The A/A control spread from 0.970 to 1.025 over the 32 points, narrower than in any run before it, and every fingerprint was identical.

| point | 4.0.0 (ms) | A/A | qa / 4.0.0 | 4.0.0-a64 / 4.0.0 | qa-a64 / 4.0.0 | qa-a64 / 4.0.0-a64 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `sqr` at `10^6` | 3.974 | 1.025 | 0.936 | 1.003 | 0.936 | 0.933 |
| `isqrt` at `10^6` | 45.23 | 1.001 | 0.990 | 1.005 | 1.003 | 0.998 |

At rest, `qa` is not slower at either point, and aligning the functions moves neither build beyond the noise.

The times themselves move from one run to the next by more than the A/A control of each run shows. At `sqr` at `10^6`, 4.0.0 took 3.807 ms in G-E1 and 3.974 ms at rest, and `qa` took 4.164 and 3.720 ms.

**Status: closed.** Two runs put `qa` behind: the quiet run of G-E1 (9.4 %, A/A 0.987) and the loaded run before it (7.3 %, A/A 1.048). The two runs after them, as noisy as the effect, did not reproduce it beyond their noise, and the run at rest puts `qa` 6.4 % ahead. The instructions of the squaring are the same in both builds, so the point is not charged to a change of the code.

## 3. G-E1: memory

**`rad_batch` on sparse batches (B1.1).** The test `a_sparse_batch_takes_memory_bounded_by_its_windows` (`rust/ceexp_core/tests/rad_sieve_memory.rs`) counts the bytes allocated besides the radicals, with a counting allocator:
- **The batches.** A million values, 8 and 32 numbers apart, from `10^9` and from `10^12`, in increasing order: spans of 8 and 32 million numbers.
- **The bound.** It requires less than `4 + T` MiB, `T` being the threads of the pool, whatever the span.
- **Four times the span.** It allows no more than 1 MiB above the batch 8 numbers apart.
- **Decreasing order.** The same million values 32 apart, in decreasing order, add 12 bytes per value: the counting sort that groups them by window.

The CI runs it with `cargo test -p ceexp_asm -p ceexp_core --release --locked`, in the job `rust-native` and on the six entries of `platforms`, and it passed on `fa9cd49`.

**Ceiling of the shared transforms (B1.2).** It is declared twice:
- in the code, `mat2_scratch_len(n) = 25 n + 4` limbs for transforms of `n` points (`rust/ceexp_core/src/bigint/ntt.rs:756`);
- in `CHANGELOG.md` (4.1.0, #349, **Memory.**).

The points stay below `4 max(a, l)`, for entries of `a` limbs and a longest vector of `l`, so the scratch stays below `100 max(a, l) + 4` limbs. The same entry measures the peak heap of `certify_rec_cf`: up 0.3 % to 1.6 %, that is 0.07 MiB at `10^5` digits, 0.69 MiB at `10^6` and 1.19 MiB at `3·10^6`.

## 4. G-E2: the public calls

### 4.1 `bench_release.py`

`bench_release.py --baseline v4.0.0 --runs 5`, on 2026-12-20 from 01:40 to 01:45:
- 16 workloads, 8 configurations each (4.0.0 and `qa`, each on pure Python, `+gmpy2`, `+rust` and `+rust+gmpy2`), 5 fresh processes per cell;
- every workload returned the same digest in its 8 configurations. The script stops at the first that does not, so the four backends of `qa` return what those of 4.0.0 return.

`bench_release.py` has no A/A control, and its tables compare medians. Read under A5.2 (`ab_release.py read`), 16 of its 64 cells of time and 5 of peak are above 1.01. Among them are cells whose code is the same in both versions, such as `zeta` (1.051) and `semiprimes` (1.032) on pure Python: between 4.0.0 and `qa` their Python files differ only in comments. Five runs per cell let the noise past the threshold.

### 4.2 Repetition with an A/A control

`ab_release.py run`, 11 rounds, seed 20261220, on 2026-12-20 from 01:51 to 02:04. It took the 11 workloads with a cell above 1.01, in 44 cells:
- the A/A control of the time between 0.929 and 1.038;
- the A/A control of the peak between 0.957 and 1.007;
- one digest per workload, as in §4.1.

Best of the rounds; a ratio above 1.01 in bold:

| workload | configuration | 4.0.0 (ms) | qa (ms) | qa / 4.0.0 | A/A | peak 4.0.0 (MiB) | peak qa (MiB) | qa / 4.0.0 | A/A |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `digits` | pure Python | 125.3 | 124.5 | 0.994 | 1.000 | 25.8 | 26.2 | **1.015** | 1.001 |
| `digits` | +gmpy2 | 123.9 | 123.7 | 0.998 | 0.990 | 30.4 | 30.7 | **1.010** | 0.995 |
| `digits` | +rust | 5.2 | 5.5 | **1.059** | 1.001 | 24.8 | 24.6 | 0.994 | 1.000 |
| `digits` | +rust+gmpy2 | 5.2 | 5.5 | **1.059** | 1.002 | 29.2 | 29.3 | 1.001 | 1.000 |
| `expansions` | pure Python | 746.5 | 748.1 | 1.002 | 1.001 | 24.5 | 24.5 | 1.002 | 1.000 |
| `expansions` | +gmpy2 | 241.0 | 241.5 | 1.002 | 0.997 | 29.9 | 29.8 | 0.996 | 0.998 |
| `expansions` | +rust | 164.7 | 133.2 | 0.809 | 0.992 | 29.0 | 29.1 | 1.003 | 1.001 |
| `expansions` | +rust+gmpy2 | 194.8 | 170.9 | 0.877 | 0.996 | 34.4 | 34.3 | 0.998 | 1.003 |
| `pi` | pure Python | 711.9 | 707.9 | 0.994 | 0.981 | 23.8 | 23.9 | 1.001 | 1.002 |
| `pi` | +gmpy2 | 701.7 | 701.9 | 1.000 | 1.007 | 28.3 | 28.4 | 1.006 | 1.001 |
| `pi` | +rust | 48.7 | 49.3 | **1.012** | 0.986 | 25.0 | 25.0 | 1.002 | 1.004 |
| `pi` | +rust+gmpy2 | 46.6 | 48.9 | **1.048** | 1.038 | 29.4 | 29.5 | 1.004 | 0.994 |
| `ln` | pure Python | 682.5 | 681.5 | 0.998 | 1.003 | 20.3 | 20.5 | **1.011** | 1.006 |
| `ln` | +gmpy2 | 698.6 | 684.0 | 0.979 | 0.974 | 24.7 | 24.9 | **1.010** | 1.007 |
| `ln` | +rust | 48.3 | 48.0 | 0.993 | 0.997 | 21.3 | 21.2 | 0.996 | 0.999 |
| `ln` | +rust+gmpy2 | 47.8 | 48.1 | 1.006 | 1.009 | 25.9 | 25.9 | 1.001 | 0.996 |
| `zeta` | pure Python | 341.7 | 341.9 | 1.001 | 0.999 | 22.1 | 22.2 | 1.001 | 1.004 |
| `zeta` | +gmpy2 | 284.6 | 286.6 | 1.007 | 1.008 | 27.1 | 27.1 | 1.003 | 1.004 |
| `zeta` | +rust | 28.9 | 29.1 | 1.007 | 0.996 | 23.3 | 23.3 | 1.001 | 0.989 |
| `zeta` | +rust+gmpy2 | 28.8 | 29.1 | **1.011** | 0.999 | 27.7 | 27.9 | 1.008 | 0.996 |
| `semiprimes` | pure Python | 185.7 | 185.3 | 0.998 | 0.995 | 40.7 | 40.8 | 1.002 | 1.002 |
| `semiprimes` | +gmpy2 | 185.0 | 185.4 | 1.002 | 1.004 | 45.3 | 45.4 | 1.000 | 0.996 |
| `semiprimes` | +rust | 39.0 | 39.1 | 1.002 | 0.998 | 38.0 | 38.1 | 1.001 | 1.000 |
| `semiprimes` | +rust+gmpy2 | 38.8 | 39.1 | 1.007 | 1.007 | 42.5 | 42.6 | 1.002 | 1.002 |
| `z_inv_b_primes` | pure Python | 158.8 | 158.9 | 1.001 | 1.017 | 33.1 | 33.3 | 1.004 | 1.000 |
| `z_inv_b_primes` | +gmpy2 | 158.5 | 158.8 | 1.002 | 1.012 | 37.6 | 37.7 | 1.003 | 1.004 |
| `z_inv_b_primes` | +rust | 22.1 | 22.2 | 1.003 | 0.988 | 35.6 | 35.8 | 1.005 | 0.995 |
| `z_inv_b_primes` | +rust+gmpy2 | 22.0 | 21.9 | 0.999 | 0.992 | 40.2 | 40.2 | 0.999 | 1.001 |
| `padding` | pure Python | 123.1 | 122.9 | 0.998 | 0.998 | 40.0 | 39.9 | 0.998 | 0.997 |
| `padding` | +gmpy2 | 122.5 | 121.9 | 0.995 | 0.998 | 44.7 | 44.7 | 1.001 | 1.001 |
| `padding` | +rust | 8.5 | 8.4 | 0.993 | 1.005 | 25.0 | 25.2 | 1.005 | 0.999 |
| `padding` | +rust+gmpy2 | 8.4 | 8.4 | 1.002 | 1.001 | 29.8 | 29.5 | 0.993 | 0.999 |
| `radical_embedding` | pure Python | 623.9 | 628.4 | 1.007 | 1.003 | 21.4 | 21.5 | 1.003 | 1.004 |
| `radical_embedding` | +gmpy2 | 621.2 | 618.6 | 0.996 | 1.000 | 26.1 | 26.0 | 0.999 | 0.994 |
| `radical_embedding` | +rust | 14.4 | 14.1 | 0.975 | 0.989 | 22.4 | 22.6 | **1.011** | 1.002 |
| `radical_embedding` | +rust+gmpy2 | 14.2 | 14.0 | 0.987 | 0.998 | 27.0 | 27.0 | 0.999 | 0.998 |
| `thermometer` | pure Python | 2324.6 | 2322.0 | 0.999 | 0.995 | 66.9 | 67.0 | 1.001 | 0.999 |
| `thermometer` | +gmpy2 | 2326.3 | 2320.4 | 0.997 | 0.997 | 71.4 | 71.4 | 1.000 | 1.001 |
| `thermometer` | +rust | 42.0 | 39.8 | 0.947 | 0.929 | 41.8 | 41.6 | 0.996 | 0.957 |
| `thermometer` | +rust+gmpy2 | 40.4 | 41.7 | **1.031** | 1.023 | 46.4 | 45.5 | 0.980 | 0.993 |
| `patterns` | pure Python | 600.6 | 600.1 | 0.999 | 1.000 | 36.5 | 36.4 | 0.997 | 0.999 |
| `patterns` | +gmpy2 | 603.6 | 603.4 | 1.000 | 0.998 | 41.0 | 41.3 | 1.006 | 1.003 |
| `patterns` | +rust | 23.7 | 23.1 | 0.978 | 1.008 | 38.5 | 40.2 | **1.043** | 0.999 |
| `patterns` | +rust+gmpy2 | 23.5 | 22.6 | 0.960 | 1.001 | 43.1 | 43.0 | 0.998 | 0.998 |

Every cell above 1.01 in the repetition, with its ratio in the first run. A cell is confirmed when it is above 1.01 in both:

| cell | first run | repetition (A/A) | |
| :--- | ---: | ---: | :--- |
| `digits` `+rust`, time | 1.054 | 1.059 (1.001) | confirmed (§4.4) |
| `digits` `+rust+gmpy2`, time | 1.064 | 1.059 (1.002) | confirmed (§4.4) |
| `pi` `+rust`, time | 0.918 | 1.012 (0.986) | not confirmed |
| `pi` `+rust+gmpy2`, time | 0.999 | 1.048 (1.038) | not confirmed |
| `zeta` `+rust+gmpy2`, time | 0.996 | 1.011 (0.999) | not confirmed |
| `thermometer` `+rust+gmpy2`, time | 0.999 | 1.031 (1.023) | not confirmed |
| `digits` pure Python, peak | 1.010 | 1.015 (1.001) | held by the allocator (§4.5) |
| `patterns` `+rust`, peak | 1.043 | 1.043 (0.999) | mostly held by the allocator (§4.5) |
| `digits` `+gmpy2`, peak | 1.009 | 1.010 (0.995) | held by the allocator (§4.5) |
| `ln` pure Python, peak | 1.005 | 1.011 (1.006) | not confirmed |
| `ln` `+gmpy2`, peak | 0.999 | 1.010 (1.007) | not confirmed |
| `radical_embedding` `+rust`, peak | 1.012 | 1.011 (1.002) | confirmed (§4.5) |

The other cells flagged by the first run gave 1.01 or less in the repetition: the time of `digits` `+gmpy2` (1.020 → 0.998), `expansions` on pure Python (1.012 → 1.002), `pi` `+gmpy2` (1.020 → 1.000), `ln` `+rust+gmpy2` (1.019 → 1.006), `zeta` on pure Python, `+gmpy2` and `+rust` (1.051, 1.014 and 1.013 → 1.001, 1.007 and 1.007), `semiprimes` on pure Python, `+gmpy2` and `+rust` (1.032, 1.024 and 1.011 → 0.998, 1.002 and 1.002), `z_inv_b_primes` `+rust` (1.014 → 1.003), `padding` `+rust` (1.010 → 0.993), `radical_embedding` on pure Python (1.016 → 1.007) and `thermometer` `+rust` (1.077 → 0.947); the peak of `ln` `+rust` (1.013 → 0.996) and of `thermometer` `+rust` (1.042 → 0.996).

### 4.3 The boundary

B2.2 (#353) hashes the terms of a certificate from a text that the Rust bridge writes. The workload `expansions`, the certified maps of `10^5` digits of the Copeland–Erdős constant, measures it:

| configuration | first run | repetition | A/A | 4.0.0 → qa (ms), repetition |
| :--- | ---: | ---: | ---: | ---: |
| `+rust` | 0.803 | 0.809 | 0.992 | 164.7 → 133.2 |
| `+rust+gmpy2` | 0.864 | 0.877 | 0.996 | 194.8 → 170.9 |
| pure Python | 1.012 | 1.002 | 1.001 | 746.5 → 748.1 |
| `+gmpy2` | 0.991 | 1.002 | 0.997 | 241.0 → 241.5 |

Without `ceexp-core`, the text is the one of 4.0.0, and the time does not move. B2.1 (#352) adds `primes_up_to_buffer`, which no workload of `bench_release.py` calls: they call the functions that return lists, whose outputs are unchanged. Its own measurement is in `benchmarks/results/primes_buffer_x86_64.md`: 4.17 times faster than `primes_up_to` up to `10^8`, with a peak growth 5.05 times lower.

### 4.4 `copeland_erdos_digits` with `ceexp-core`

`ceexp.copeland_erdos_digits(2_000_000)` with `ceexp-core` takes 6 % longer in `qa`, 0.3 ms on 5.2 ms. Four runs agree:

| run | `+rust` (A/A) | `+rust+gmpy2` (A/A) |
| :--- | ---: | ---: |
| §4.1, 5 rounds | 1.054 | 1.064 |
| §4.2, 11 rounds | 1.059 (1.001) | 1.059 (1.002) |
| fixed threshold of `mmap` (§4.5), 11 rounds | 1.063 (1.013) | 0.993 (0.940) |
| functions aligned to 64 bytes in both builds, 11 rounds | 1.064 (0.981) | 0.958 (0.910) |

In the last two runs, the A/A control of `+rust+gmpy2` (0.940, 0.910) shows a first run of 4.0.0 slowed by the load, against which that column cannot be read. The cause is in the machine code of `ceexp_core::digits` (`nm -S` on the two `_native.abi3.so`):

| function | 4.0.0 (bytes) | qa (bytes) |
| :--- | ---: | ---: |
| `copeland_erdos_ascii` | 1,559 | 634 |
| `push_decimal_ascii` | inlined | 917 |
| `push_decimal_i64` | none | 121 |

`push_decimal_ascii` writes the decimal digits of each prime, and carries `#[inline]` in both versions (`rust/ceexp_core/src/digits.rs:108`). In 4.0.0 its one caller was the loop over the primes of `copeland_erdos_ascii`, which took it inline. B2.2 (#353) gave it a second caller, `push_decimal_i64` (line 103), and the compiler now keeps it apart: the loop calls it once per prime, about 300,000 times for `2·10^6` digits. Aligning every function to 64 bytes in both builds leaves the ratio at 1.064, so the placement of the code does not explain it.

**The check.** In a copy of the tree of `qa` with `#[inline(always)]` in place of `#[inline]` on `push_decimal_ascii`, and nothing else changed:
- `copeland_erdos_ascii` takes 1,559 bytes again;
- `digits` returns to the time of 4.0.0 (`ab_release.py run`, 11 rounds, at 02:25).

| configuration | qa with the change / 4.0.0 | A/A |
| :--- | ---: | ---: |
| `+rust` | 0.989 | 1.004 |
| `+rust+gmpy2` | 0.973 | 0.975 |

The fix is that line, or a writer of its own for `push_decimal_i64`. It changes the library, so it belongs to a PR of its own.

**The fix, PR #399.** It puts `#[inline(always)]` on `push_decimal_ascii`. Its package was built from the head of its branch as in §1, in a profile of its own:
- `copeland_erdos_ascii` takes 1,559 bytes, as in 4.0.0;
- `push_decimal_ascii` has no symbol of its own: both callers take it inline, and `push_decimal_i64` grows from 121 to 996 bytes.

Against 4.0.0, with `ab_release.py run`, 11 rounds, seed 20261220, on 2026-12-20 at 12:04, best of the rounds:

| workload | configuration | fix / 4.0.0 | A/A |
| :--- | :--- | ---: | ---: |
| `digits` | `+rust` | 0.985 | 0.997 |
| `digits` | `+rust+gmpy2` | 0.988 | 0.986 |
| `expansions` | `+rust` | 0.815 | 0.985 |
| `expansions` | `+rust+gmpy2` | 0.877 | 1.010 |

`expansions` writes the terms of its certificates through `push_decimal_i64`, and keeps the gain of B2.2: 0.809 and 0.877 in §4.2.

The cells without `ceexp-core` do not load the library. In that run, `digits` on pure Python and `+gmpy2` gave 1.012 and 1.014, and `expansions` on pure Python gave 1.014, against an A/A of 0.985 to 1.010.

The same run put the peak of `expansions` `+rust` at 1.084, from 29.5 to 32.0 MiB (A/A 0.998). The fix does not cause it. It comes with the Python code that `qa` took in after `fa9cd49` (B3.1 and B3.2), and the allocator holds it, as in §4.5:
- with the Python sources of the branch in both, the libraries of `qa` at `fa9cd49` and of the fix give 32.2 and 32.0 MiB (7 rounds);
- with `MALLOC_MMAP_THRESHOLD_=131072` for both versions, against 4.0.0, the peak is 28.2 MiB in both (1.001, A/A 1.002; 11 rounds).

### 4.5 Peaks: live memory and the allocator

The peak resident set of a fresh process depends on how glibc serves the blocks of each size. That depends on what the imports allocated and freed before: past a freed block of `mmap`, glibc raises its threshold for `mmap` up to the size of that block (the dynamic threshold, from 128 KiB up to 32 MiB). `MALLOC_MMAP_THRESHOLD_` fixes the threshold and turns that adjustment off. With it set to 131072 for both versions (`ab_release.py run`, 11 rounds, `digits`, `patterns` and `radical_embedding`, at 02:19), the growth during the call, in MiB (4.0.0 | 4.0.0 again | qa):

| cell | dynamic threshold (§4.2) | fixed threshold | peak qa / 4.0.0, fixed threshold (A/A) |
| :--- | :--- | :--- | ---: |
| `digits` pure Python | 6.19 \| 6.12 \| 6.54 | 6.03 \| 6.07 \| 6.09 | 0.999 (0.998) |
| `digits` `+gmpy2` | 6.15 \| 6.15 \| 6.42 | 6.01 \| 6.01 \| 6.03 | 1.001 (0.999) |
| `patterns` `+rust` | 17.93 \| 17.90 \| 19.57 | 17.31 \| 17.44 \| 17.70 | 1.008 (1.001) |
| `patterns` `+rust+gmpy2` | 17.95 \| 17.98 \| 17.84 | 17.32 \| 17.25 \| 17.35 | 1.000 (0.999) |
| `radical_embedding` `+rust` | 1.88 \| 1.88 \| 2.00 | 1.88 \| 1.88 \| 2.12 | 1.012 (0.999) |

- **`digits` on pure Python and `+gmpy2`** runs the same Python code in both versions (`copeland_erdos_digits` and its segmented sieve are unchanged). Its extra 0.3 MiB is gone with a fixed threshold: it was memory that the allocator held, not memory that the call used.
- **`patterns` `+rust`** falls from +1.64 MiB to +0.39 MiB, which leaves the peak at 1.008, below the threshold. With gmpy2 loaded as well, there is no growth with either threshold.
- **`radical_embedding` `+rust`** keeps its extra memory with a fixed threshold: +0.24 MiB of growth, where the repetition gave +0.24 MiB of peak and +0.12 MiB of growth. That makes three runs above 1.01 (1.012, 1.011 and 1.012). With gmpy2 loaded as well, the growth is the same in both versions (1.75 MiB).

**Where that memory is.** A short script read `/proc/self/status` before and after the call, in 9 fresh processes per version, with `ceexp-core` and without gmpy2:
- **File-backed pages** do not move during the call in either version (10,640 and 10,636 KiB).
- **Anonymous memory** left at the end grows alike: +1,572 KiB in 4.0.0, +1,564 KiB in `qa`.
- **The peak alone** differs (`VmHWM`, 22,496 KiB against 22,616 KiB in that check). It is anonymous memory taken and released during the call.

Its cause is not established.

## 5. G-E2: compatibility of the public API

**Surface.** `api_compat.py dump`, with `CEEXP_BACKEND=stdlib`, lists every name of `__all__` in `ceexp` and in its public submodules, with the signature of each callable and of the public methods of each class. `api_compat.py surface` compares the lists of 4.0.0 and `qa`:
- 512 names in 4.0.0;
- none missing in `qa`, none whose signature changed;
- one added: `ceexp.primes_up_to_buffer(limit: 'int') -> 'memoryview'` (B2.1).

Seven defaults print a memory address (`<function … at 0x…>`), which the comparison leaves out.

**Values.** `api_compat.py golden` compares `tests/fixtures/api_golden.json` of `v4.0.0` and of `fa9cd49`, the corpus of results of the whole public API that `tests/test_api_golden.py` checks on every backend:
- 471 cases in 4.0.0;
- none missing in `qa`, none whose value changed;
- six added: `constant/primes_up_to_buffer/0`, `/1`, `/2`, `/3`, `/100` and `/100000`.

## 6. G-E2: no external C dependency

- **The lock file.** `rust/Cargo.lock` is the same file in `v4.0.0` and in `fa9cd49` (`git diff --quiet v4.0.0 fa9cd49 -- rust/Cargo.lock`).
- **Its 42 packages.** None is `cc`, `cmake`, `bindgen`, `pkg-config`, `openssl-sys` or another `-sys` crate, so none compiles or links C.
  - `pyo3-ffi` declares the C API of the interpreter that loads the module.
  - `libc` declares the C library of the system.
- **SHA-256.** It stays on `hashlib` (ADR-0012, decision 11).

## 7. Reproduce

**Interpreter.** Python 3.12 with gmpy2 and without `ceexp-core` installed: each version's package is given as a folder.

**Builds.** From `rust/` of each tree (for 4.0.0, a checkout of the tag `v4.0.0`), each tree in a profile of its own (§1). The package is `ceexp_py/python/ceexp_core/`, with `target/PROFILE/lib_native.so` copied into it as `_native.abi3.so`.

```bash
cargo build --locked --config 'profile.gate.inherits="release"' --profile gate -p ceexp_core --example telemetry
cargo build --locked --config 'profile.gate.inherits="release"' --profile gate -p ceexp_py --features pyo3/extension-module
```

**G-E1.** About 14 minutes.

```bash
python3 benchmarks/ab_telemetry.py --build 4.0.0=/path/telemetry-4.0.0 --build qa=/path/telemetry-qa \
    --rounds 11 --seed 20261220 --out /tmp/g-e1
```

**§2.3.** The builds with every function aligned to 64 bytes use another profile per tree:

```bash
RUSTFLAGS="-C llvm-args=-align-all-functions=6" cargo build --locked \
    --config 'profile.a64.inherits="release"' --profile a64 -p ceexp_core --example telemetry
python3 benchmarks/ab_telemetry.py --build 4.0.0=/path/telemetry-4.0.0 --build qa=/path/telemetry-qa \
    --build 4.0.0-a64=/path/telemetry-4.0.0-a64 --build qa-a64=/path/telemetry-qa-a64 \
    --rounds 7 --seed 20261220 --out /tmp/align -- --only int
```

The run at rest takes the same four builds, with 11 rounds and another seed:

```bash
python3 benchmarks/ab_telemetry.py --build 4.0.0=/path/telemetry-4.0.0 --build qa=/path/telemetry-qa \
    --build 4.0.0-a64=/path/telemetry-4.0.0-a64 --build qa-a64=/path/telemetry-qa-a64 \
    --rounds 11 --seed 20261221 --out /tmp/rest -- --only int
```

**G-E2.** `bench_release.py`, about 6 minutes, then its reading under A5.2 and the repetition with an A/A control, about 13 minutes. Without `--baseline-src`, `bench_release.py` extracts `src/ceexp` of the tag itself.

```bash
python3 benchmarks/bench_release.py --baseline v4.0.0 --baseline-native /path/core-4.0.0 \
    --current-native /path/core-qa --label qa --runs 5 --json /tmp/release.json
python3 benchmarks/ab_release.py read /tmp/release.json
python3 benchmarks/ab_release.py run --base-src /path/4.0.0/src --base-native /path/core-4.0.0 \
    --native /path/core-qa --rounds 11 --seed 20261220 --json /tmp/ab_release.json \
    --only digits expansions pi ln zeta semiprimes z_inv_b_primes padding radical_embedding thermometer patterns
MALLOC_MMAP_THRESHOLD_=131072 python3 benchmarks/ab_release.py run --base-src /path/4.0.0/src \
    --base-native /path/core-4.0.0 --native /path/core-qa --rounds 11 --seed 20261220 \
    --only digits patterns radical_embedding
```

**§4.4, the fix.** The package of PR #399, built as above in a profile of its own, the sizes of the digit writers in it, then its three runs:

```bash
nm -S -C /path/core-fix/ceexp_core/_native.abi3.so \
    | grep -E 'digits::(copeland_erdos_ascii|push_decimal_ascii|push_decimal_i64)$'
python3 benchmarks/ab_release.py run --base-src /path/4.0.0/src --base-native /path/core-4.0.0 \
    --native /path/core-fix --label fix --rounds 11 --seed 20261220 --only digits expansions
python3 benchmarks/ab_release.py run --base-src src --base-native /path/core-qa-fa9cd49 \
    --base qa-fa9cd49 --native /path/core-fix --label fix --rounds 7 --seed 20261221 --only expansions
MALLOC_MMAP_THRESHOLD_=131072 python3 benchmarks/ab_release.py run --base-src /path/4.0.0/src \
    --base-native /path/core-4.0.0 --native /path/core-fix --label fix --rounds 11 --seed 20261220 \
    --only expansions
```

**The API.**

```bash
CEEXP_BACKEND=stdlib python3 benchmarks/api_compat.py dump --src /path/4.0.0/src > api-4.0.0.json
CEEXP_BACKEND=stdlib python3 benchmarks/api_compat.py dump --src src > api-qa.json
python3 benchmarks/api_compat.py surface api-4.0.0.json api-qa.json
git show v4.0.0:tests/fixtures/api_golden.json > golden-4.0.0.json
python3 benchmarks/api_compat.py golden golden-4.0.0.json tests/fixtures/api_golden.json
```
