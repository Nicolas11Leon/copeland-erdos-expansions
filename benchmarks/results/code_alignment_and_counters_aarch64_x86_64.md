# Code alignment of the release builds, and hardware counters on aarch64 (4.3.0)

> **Decision in 4.2.1.** The wheels keep the default alignment (V421-5.1, #515): that ticket changes a compiler option only if it wins on x86_64 and on aarch64 with no case more than 1 % slower, and the flags (§4) do not. They were measured again there, on more machines and on the public calls: section 7 of `evidence_v4.2.1_x86_64_aarch64.md`. The error takes a whole word, as §6 recommends: #515 had left it out for what it cost at some points of x86_64, and the release run (V421-6.1, #517) put it in, once it had found what the one-byte error cost in the operations of a few limbs (section 4.2 of `release_4.2.1_vs_4.2.0.md`).

Two measurements that the run at rest of 4.2.0 (#451) left for 4.3.0, on the candidate of 4.2.0 (`qa` at `13165f4`), on 24 December 2026:

1. **Alignment flags.** `int/conv` of the telemetry example, the byte round trip that every big integer makes between Python and Rust, moves by 3 to 7 % with where its loop sits. On aarch64 4.1.0 lost that much to 4.0.0 with the same source, and on x86 it gained it. Do the wheels gain from `-C llvm-args=-align-all-functions=6`, `-C llvm-args=-align-loops=64` or both, on every point of the telemetry and on the 16 public calls of `benchmarks/bench_release.py`, and what do they cost in size?
2. **Counters.** On aarch64, `mul` and `sqr` at 1,000 digits, `from_dec` at 10,000 and `pi_interval` at `10^6` bits run 1.0 to 2.0 % slower in 4.1.0 than in 4.0.0, with the same source on their path, and no alignment moves them. Does 4.1.0 execute more instructions there, or stall more on the same ones?

## Verdict

| Question | Answer |
| :--- | :--- |
| Flag for the Linux aarch64 wheel | **Both flags together (`x`), if the author agrees.** On Neoverse-N2 they make `conv` 6.2 to 6.6 % faster from 10,000 digits up (2.8 % at 1,000), `concatenation` with `ceexp-core` 2.5 to 2.7 % and `from_dec` at 10,000 digits 0.7 %, and no point or call reads above 1.01 in every one of 7 series. On Neoverse-V3 no point or call moves by 1 % in every one of 5 and 4 series. Each flag alone costs V3 one point in every series (`conv` +1.8 % with `f`, `gcd` at 10,000 digits +4.0 % with `l`). Cost: `.text` +9.8 %, the library file +5.9 % (two steps of 64 KiB), the wheel under 1 % once compressed (measured on x86-64), 64 KiB more resident after `import` (§2, §3). Apple's cores (the macOS arm64 wheel) were not measured. |
| Flag for the x86_64 wheels | **None.** On the i5-10300H no flag gains anything that the default build does not already have. `f` makes `conv` up to 7.5 % slower and `semiprimes` and `radical_embedding` 1.3 to 2.8 % slower, in both series; `l` and `x` are neutral on the single-threaded points and the public calls, and `x` costs the threaded `rad_batch` 1.1 % and 0.3 MiB at the peak of `expansions` with `ceexp-core` (§4). |
| More instructions or more stalls (aarch64, 4.1.0 against 4.0.0) | **More stalls.** On three Neoverse-N2 runners, 4.1.0 executes 0.01 to 0.09 % more instructions per call than 4.0.0 (10 more in a square at 1,000 digits, of 11,164), and the assembly kernels execute the same instructions: to the unit at 1,000 and 10,000 digits, within 0.005 % in `pi_interval`. The extra cycles are backend stalls: +29 cycles per square at 1,000 digits (+12 %), +2.1 million per `pi_interval` (+2.4 %). Branch mispredictions are fewer in 4.1.0 (§5.2, §5.3). |
| Where the stalls come from | **The copy of `Result<Int, Error>`.** Since 4.1.0 (#408) the checked operations of `ceexp-bigint` return a one-byte `Error`, which sits at byte 8 of the result. The code that receives the result copies byte 8, bytes 9 to 24 and bytes 24 to 31 apart, through slots on the stack, and each later load overlaps two earlier stores of different sizes, which store-to-load forwarding cannot serve. 4.0.0 copies the same value with aligned 16- and 8-byte moves (§5.4). With `#[repr(u64)]` on `ceexp_bigint::Error`, one line, the error fills a whole word: the stalls of `pi_interval` and `mul` return to those of 4.0.0, and in the telemetry binary the gaps of `mul`, `sqr` and `pi_interval` fall from 1.011–1.019 to 1.004–1.010 (§5.5). `from_dec` keeps its 1 %: its call returns an `Option`, and the reloads in `parse_chunks` remain. A follow-up for 4.3.0, outside this report. |

Adverse results, recorded as measured:
- `x` on Neoverse-N2: `primes_up_to` (the threaded sieve up to `10^8`, A/A up to 1.020) read 1.012 to 1.024 at the best in the first four series and 0.994 to 1.009 in the three of round 3.
- `x` on Neoverse-V3: `to_dec` at 1,000 digits reads 1.005 in all five series, below the threshold of the protocol.
- `x` on x86: `rad_batch` 1.1 % slower in both series, and the peak of `expansions` with `ceexp-core` 0.3 MiB higher (1.015).
- `f` costs `conv` up to 7.5 % on x86 and 1.8 % on Neoverse-V3, and `semiprimes` 1.4 to 2.8 % on both; `l` costs `gcd` at 10,000 digits 4.0 % on Neoverse-V3.
- 4.1.0 against 4.0.0 on aarch64: the four points stay 1.0 to 2.0 % slower in 4.1.0 and 4.2.0. The one-line change of §5.5 halves three of them; it is not part of the measured tree.

## 1. Method

**Tree.** `qa` at `13165f4` (the merge of #484), the candidate of 4.2.0: its `src/`, `rust/` and `benchmarks/` are the trees `07a668b`, `577affa` and `5248444` of the candidate measured in #451. The counters compare it with the tags `v4.0.0` (`38ee982`) and `v4.1.0` (`6d3ad65`).

**Builds.** rustc and cargo 1.100.0, the `release` profile of the workspace (`codegen-units = 1`, `lto = "thin"`), `--locked`. Four builds of the same source, each in a target directory or cargo profile of its own:

| Build | `RUSTFLAGS` | What it changes |
| :--- | :--- | :--- |
| `d` | none | The default. On x86-64 functions start on 16-byte boundaries; on aarch64, whose target CPU is `generic`, on 4-byte boundaries, the size of an instruction, so without padding (in the binaries of this study, 471 of 971 functions of the aarch64 driver start on an address that is a multiple of 4 but not of 8). |
| `f` | `-C llvm-args=-align-all-functions=6` | Every function starts on a 64-byte boundary (`2^6`), the cache line of both machines. |
| `l` | `-C llvm-args=-align-loops=64` | Every loop header sits on a 64-byte boundary. LLVM raises the alignment of a function to that of its blocks, so a function with a loop also starts on one: in the x86 telemetry binary, 638 of 1,287 functions start on a 64-byte boundary, against 292 in `d`. |
| `x` | both | Functions and loops on 64-byte boundaries. |

Two artifacts per build: the example `telemetry` of `ceexp_core`, and `ceexp_py` with `--features pyo3/extension-module`, whose library goes, as `_native.abi3.so`, into a folder `ceexp_core/` next to the Python files of the package, the layout of maturin. On x86, `d` is byte for byte the build measured in #451 (the same SHA-256 for the telemetry binary and the extension), and so is the telemetry binary of `f`.

**Machines.**
- aarch64: the `ubuntu-24.04-arm` runner of GitHub, 4 vCPUs, Linux 7.0.0-1020-azure, Python 3.12. The pool behind that label mixes two processors, Neoverse-N2 and Neoverse-V3, as `powmod_neon_aarch64.md` found. Each job records which one it got, and every comparison below runs inside one job, on one machine. The guest's PMU exposes the cycle counter and 6 programmable counters.
- x86_64: the author's Intel Core i5-10300H (Comet Lake, 4 cores, 8 threads, kernels at level `avx2`), Linux 7.0, Python 3.12.3 with gmpy2 2.3.2. Antigravity was closed, and every build and measurement on the machine that day ran under an exclusive lock, which this run held from start to end.

**Protocol A5.2.**
- *Telemetry* (`benchmarks/ab_telemetry.py`): 11 rounds. Each round runs `d` twice (the second run is the A/A control) and `f`, `l` and `x` once, each in a fresh process, in a new random order. A point takes the best of its rounds. A ratio above 1.01 is an apparent regression, to be confirmed by a repetition.
- *Public calls* (`benchmarks/ab_release.py`): the 16 workloads of `benchmarks/bench_release.py`, 11 rounds, `d` twice per round (A/A) and the flagged build once, `MALLOC_MMAP_THRESHOLD_=131072`, bytecode compiled. Both sides import the same `src` tree from the same path, and their native folders sit at paths of the same length (`cd`, `cf`, `cl`, `cx`). Only the configurations that load `ceexp-core` run, `+rust` and `+rust+gmpy2`: a build flag of the extension cannot change the pure-Python and `+gmpy2` ones, which never import it. A wrapper restricts `bench_release.VARIANTS` to those two and calls `ab_release.main` unchanged.
- *Series.* On aarch64 a series is one job, so its A/A control and its ratios come from one machine. Several series give the spread between machines, which a single run's A/A cannot bound.

**Counters.** The telemetry example calibrates its repetitions on time, so two builds do not do the same work, and their counts cannot be compared. A driver (Appendix A), built as a second example of `ceexp_core` in each tree, runs one telemetry point a fixed number of times. It uses the inputs and the calls of the telemetry example (the same splitmix64 seeds, `bits_for`, `rand_int`, `rand_dec` and closures) and checks the result with a fingerprint.
- `perf stat` counts user space only, in groups of at most six events, so that no counter is multiplexed: instructions, cycles, `BR_RETIRED`, `BR_MIS_PRED_RETIRED`, `STALL_FRONTEND`, `STALL_BACKEND`; instructions, cycles, L1d accesses and refills; cycles, `OP_RETIRED`, `OP_SPEC`, `INST_SPEC`. The L1i, TLB and slot events of the PMU read zero in the guest and are left out. Each point runs 5 times per build, the builds in a rotated order. A run with no call gives the cost of the process and the inputs, which is subtracted, and the rest is divided by the number of calls. The tables give the median of the five.
- Valgrind 3.22 (callgrind, cache and branch simulation, one thread) on the same driver gives exact instruction counts by function. Function names are made comparable across the crate move of #408: `ceexp_core::bigint` and `ceexp_asm` in 4.0.0, `ceexp_bigint` and `ceexp_bigint::asm` since 4.1.0.
- `perf record` samples cycles and `STALL_BACKEND` in one group, every 100,003 events, and `perf annotate` attributes them to instructions.

## 2. Size of the builds

The extension `_native.abi3.so`, in bytes, and its growth over `d`:

| Build | aarch64 file | stripped | `.text` | x86-64 file | stripped | `.text` | x86-64 compressed (deflate) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `d` | 2,224,480 | 1,713,480 | 1,279,532 | 2,374,864 | 1,983,248 | 1,574,053 | 932,201 |
| `f` | +2.9 % | +3.8 % | +5.0 % | +2.0 % | +2.4 % | +3.1 % | +0.2 % |
| `l` | +2.9 % | +3.8 % | +6.2 % | +2.7 % | +3.2 % | +4.0 % | +0.7 % |
| `x` | +5.9 % | +7.6 % | +9.8 % | +4.1 % | +5.0 % | +6.2 % | +0.8 % |

- On aarch64 the file grows in steps of 64 KiB, the alignment of its segments: `f` and `l` add one step, `x` two.
- The padding compresses away: a wheel, a zip archive, grows by under 1 % (measured on x86-64, where the padding is multi-byte `nop` instructions; aarch64 pads with the 4-byte `nop`).
- The telemetry binary grows the same way: `.text` +5.2 %, +7.9 % and +11.9 % on aarch64, +3.5 %, +5.7 % and +8.2 % on x86-64.
- Memory on aarch64: with `f` or `x` the resident set after `import ceexp` is 64 KiB larger (median over the 32 cells of each run, every run); with `l` it does not change. The peak of a call is 0.004 to 0.05 MiB higher at the median of the cells, and at most 1.012 times that of `d`.
- Memory on x86-64: the resident set after `import ceexp` does not grow with any flag. The peak of a call is 0.03 to 0.05 MiB higher at the median of the cells; `x` raises that of `expansions` with `ceexp-core` by 0.3 MiB (§4).

## 3. aarch64

### 3.1 Telemetry

Best of 11 rounds per series; a cell gives the geometric mean of the series and, in brackets, their range; `[n]` marks a flag measured in fewer series than `x` (rounds 1 and 2 measured every flag, round 3 only `x`). Bold: above 1.01 in every series; italics: below 0.99 in every series. Every fingerprint is the same in every run.

**N2**, 7 series, best of 11 rounds, ratio to `d`:

| point | `d` | `f` / `d` | `l` / `d` | `x` / `d` | A/A |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `conv` 1,000 | 0.07 µs | *0.972 (0.972–0.972)* [4] | *0.972 (0.972–0.972)* [4] | *0.972 (0.972–0.972)* | 1.000–1.000 |
| `mul` 1,000 | 1.44 µs | 0.999 (0.999–0.999) [4] | 0.997 (0.997–0.997) [4] | 0.999 (0.999–0.999) | 1.000–1.001 |
| `sqr` 1,000 | 0.98 µs | 1.002 (1.001–1.002) [4] | 0.998 (0.998–0.998) [4] | 1.000 (1.000–1.001) | 0.999–1.000 |
| `divrem` 1,000 | 2.31 µs | 1.002 (1.002–1.003) [4] | 0.996 (0.996–0.997) [4] | 0.999 (0.999–1.000) | 1.000–1.001 |
| `gcd` 1,000 | 15.2 µs | 1.000 (0.999–1.001) [4] | 1.002 (1.002–1.003) [4] | 1.001 (1.000–1.002) | 0.999–1.001 |
| `isqrt` 1,000 | 1.95 µs | 0.998 (0.998–0.998) [4] | 1.003 (1.003–1.004) [4] | 1.003 (1.003–1.004) | 0.999–1.001 |
| `from_dec` 1,000 | 1.01 µs | 1.000 (0.999–1.000) [4] | 1.000 (1.000–1.000) [4] | 1.000 (0.999–1.000) | 0.999–1.000 |
| `to_dec` 1,000 | 4.35 µs | 1.001 (1.000–1.001) [4] | 1.002 (1.001–1.002) [4] | 1.004 (1.003–1.004) | 0.999–1.000 |
| `conv` 10,000 | 0.50 µs | *0.936 (0.936–0.938)* [4] | *0.938 (0.938–0.940)* [4] | *0.937 (0.936–0.938)* | 1.000–1.000 |
| `mul` 10,000 | 51.2 µs | 1.001 (1.001–1.002) [4] | 0.999 (0.999–0.999) [4] | 0.999 (0.999–1.000) | 1.000–1.000 |
| `sqr` 10,000 | 34.3 µs | 1.003 (1.003–1.004) [4] | 1.001 (1.001–1.001) [4] | 1.001 (1.001–1.001) | 1.000–1.000 |
| `divrem` 10,000 | 105.6 µs | 0.994 (0.994–0.994) [4] | 1.000 (1.000–1.000) [4] | 1.000 (1.000–1.001) | 1.000–1.000 |
| `gcd` 10,000 | 564.1 µs | 1.000 (1.000–1.001) [4] | 1.000 (1.000–1.001) [4] | 0.999 (0.998–0.999) | 0.999–1.000 |
| `isqrt` 10,000 | 70.8 µs | 0.999 (0.999–0.999) [4] | 1.001 (1.000–1.001) [4] | 1.002 (1.002–1.003) | 1.000–1.000 |
| `from_dec` 10,000 | 73.6 µs | 0.993 (0.992–0.993) [4] | 0.993 (0.992–0.993) [4] | 0.993 (0.993–0.993) | 1.000–1.000 |
| `to_dec` 10,000 | 131.9 µs | 1.000 (1.000–1.000) [4] | 1.000 (1.000–1.000) [4] | 1.002 (1.001–1.002) | 1.000–1.000 |
| `conv` 100,000 | 4.64 µs | *0.934 (0.934–0.935)* [4] | *0.934 (0.934–0.934)* [4] | *0.934 (0.933–0.934)* | 0.999–1.000 |
| `mul` 100,000 | 557.2 µs | 1.000 (0.997–1.004) [4] | 1.004 (1.001–1.008) [4] | 1.003 (0.998–1.008) | 0.994–1.005 |
| `sqr` 100,000 | 418.1 µs | 0.996 (0.988–1.005) [4] | 1.003 (1.001–1.007) [4] | 1.002 (0.998–1.006) | 0.996–1.004 |
| `divrem` 100,000 | 3.15 ms | 0.999 (0.998–1.000) [4] | 1.000 (0.999–1.002) [4] | 1.000 (1.000–1.001) | 0.999–1.001 |
| `gcd` 100,000 | 20.48 ms | 0.999 (0.999–1.000) [4] | 1.000 (1.000–1.001) [4] | 1.001 (1.001–1.001) | 1.000–1.000 |
| `isqrt` 100,000 | 2.42 ms | 0.998 (0.997–0.999) [4] | 1.000 (0.999–1.001) [4] | 1.000 (0.999–1.001) | 0.999–1.002 |
| `from_dec` 100,000 | 2.47 ms | 0.999 (0.999–1.000) [4] | 1.003 (1.002–1.003) [4] | 1.003 (1.002–1.004) | 0.998–1.000 |
| `to_dec` 100,000 | 4.37 ms | 0.998 (0.997–0.998) [4] | 1.000 (1.000–1.000) [4] | 1.001 (1.000–1.001) | 1.000–1.000 |
| `conv` 1,000,000 | 47.1 µs | *0.934 (0.933–0.935)* [4] | *0.934 (0.932–0.937)* [4] | *0.934 (0.932–0.937)* | 0.995–1.001 |
| `mul` 1,000,000 | 5.06 ms | 0.999 (0.997–1.001) [4] | 1.000 (0.999–1.001) [4] | 1.001 (0.998–1.003) | 0.998–1.001 |
| `sqr` 1,000,000 | 3.72 ms | 0.995 (0.993–1.001) [4] | 1.000 (0.997–1.004) [4] | 0.999 (0.996–1.004) | 0.995–1.007 |
| `divrem` 1,000,000 | 47.78 ms | 1.000 (0.996–1.002) [4] | 1.001 (1.000–1.002) [4] | 1.000 (0.996–1.003) | 1.000–1.003 |
| `gcd` 1,000,000 | 417.4 ms | 0.999 (0.998–1.000) [4] | 1.000 (0.999–1.001) [4] | 1.001 (1.000–1.002) | 0.998–1.001 |
| `isqrt` 1,000,000 | 42.03 ms | 0.999 (0.997–1.001) [4] | 1.000 (0.999–1.001) [4] | 1.000 (0.998–1.002) | 0.999–1.001 |
| `from_dec` 1,000,000 | 26.77 ms | 1.002 (1.000–1.005) [4] | 1.004 (1.002–1.005) [4] | 1.004 (0.999–1.008) | 0.999–1.004 |
| `to_dec` 1,000,000 | 101.2 ms | 0.998 (0.998–0.999) [4] | 1.000 (0.999–1.000) [4] | 1.001 (0.999–1.002) | 0.999–1.001 |
| `zeta_em_cold` 3,000 | 723.2 ms | 0.999 (0.995–1.001) [4] | 0.999 (0.996–1.001) [4] | 1.002 (1.001–1.004) | 0.998–1.003 |
| `zeta_em_warm` 3,000 | 425.8 ms | 0.997 (0.996–0.999) [4] | 1.000 (0.999–1.000) [4] | 1.001 (1.001–1.003) | 1.000–1.001 |
| `rad_batch` 2,000,000 | 2.90 ms | 0.984 (0.965–1.001) [4] | 0.984 (0.977–0.999) [4] | 0.983 (0.964–1.019) | 0.995–1.042 |
| `modular_thermometer` 200,000 | 69.67 ms | 0.999 (0.988–1.006) [4] | 1.000 (0.993–1.016) [4] | 1.000 (0.985–1.006) | 0.986–1.009 |
| `primes_up_to` 100,000,000 | 34.79 ms | 1.002 (0.988–1.015) [4] | 1.015 (0.999–1.032) [4] | 1.009 (0.994–1.024) | 0.996–1.020 |
| `pi_interval` 1,000,000 | 123.1 ms | 1.000 (0.999–1.004) [4] | 1.001 (1.000–1.003) [4] | 1.001 (1.000–1.003) | 1.000–1.001 |
| `certify_rec_cf` 100,000 | 31.35 ms | 1.002 (0.998–1.006) [4] | 1.003 (1.000–1.009) [4] | 1.002 (0.994–1.009) | 0.998–1.012 |
| `power_residue_batch` 500,000 | 6.84 ms | 0.998 (0.995–1.000) [4] | 0.997 (0.995–1.000) [4] | 0.998 (0.994–0.999) | 0.998–1.005 |

**V3**, 5 series, best of 11 rounds, ratio to `d`:

| point | `d` | `f` / `d` | `l` / `d` | `x` / `d` | A/A |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `conv` 1,000 | 0.06 µs | 1.000 (1.000–1.000) [2] | 1.000 (1.000–1.000) [2] | 1.000 (1.000–1.000) | 1.000–1.000 |
| `mul` 1,000 | 1.09 µs | 1.000 (1.000–1.000) [2] | 0.993 (0.993–0.994) [2] | 0.993 (0.993–0.994) | 0.999–1.001 |
| `sqr` 1,000 | 0.77 µs | 1.000 (1.000–1.000) [2] | 1.001 (1.001–1.001) [2] | 1.001 (1.001–1.001) | 1.000–1.000 |
| `divrem` 1,000 | 2.07 µs | 1.000 (0.999–1.001) [2] | 1.003 (1.001–1.005) [2] | 1.003 (1.000–1.006) | 1.000–1.001 |
| `gcd` 1,000 | 13.4 µs | 0.999 (0.999–1.000) [2] | 1.000 (1.000–1.000) [2] | 1.000 (1.000–1.000) | 0.999–1.000 |
| `isqrt` 1,000 | 1.71 µs | 1.002 (1.002–1.002) [2] | 1.001 (1.001–1.001) [2] | 1.001 (1.001–1.002) | 1.000–1.000 |
| `from_dec` 1,000 | 0.93 µs | 1.001 (1.001–1.001) [2] | 1.002 (1.001–1.002) [2] | 1.001 (1.000–1.002) | 0.999–1.000 |
| `to_dec` 1,000 | 3.65 µs | 0.998 (0.998–0.998) [2] | 1.005 (1.005–1.005) [2] | 1.005 (1.005–1.005) | 1.000–1.001 |
| `conv` 10,000 | 0.41 µs | **1.018 (1.017–1.019)** [2] | 1.000 (1.000–1.000) [2] | 1.000 (0.998–1.000) | 0.998–1.000 |
| `mul` 10,000 | 41.3 µs | 1.000 (1.000–1.000) [2] | 0.999 (0.999–0.999) [2] | 0.999 (0.999–0.999) | 1.000–1.000 |
| `sqr` 10,000 | 27.8 µs | 1.000 (1.000–1.000) [2] | 1.000 (0.999–1.000) [2] | 1.000 (1.000–1.000) | 1.000–1.000 |
| `divrem` 10,000 | 85.4 µs | 1.001 (1.000–1.001) [2] | 1.000 (1.000–1.001) [2] | 1.001 (1.000–1.001) | 1.000–1.000 |
| `gcd` 10,000 | 410.7 µs | 0.999 (0.999–1.000) [2] | **1.040 (1.039–1.041)** [2] | 0.999 (0.999–1.000) | 1.000–1.000 |
| `isqrt` 10,000 | 58.6 µs | 1.001 (1.000–1.001) [2] | 1.000 (1.000–1.000) [2] | 1.000 (1.000–1.001) | 1.000–1.000 |
| `from_dec` 10,000 | 59.6 µs | 1.000 (1.000–1.000) [2] | 1.001 (1.001–1.001) [2] | 1.001 (1.000–1.001) | 1.000–1.000 |
| `to_dec` 10,000 | 111.1 µs | 0.999 (0.999–0.999) [2] | 1.003 (1.003–1.003) [2] | 1.003 (1.003–1.003) | 1.000–1.000 |
| `conv` 100,000 | 3.75 µs | 1.004 (1.002–1.006) [2] | 0.999 (0.999–1.000) [2] | 0.999 (0.997–1.003) | 0.999–1.003 |
| `mul` 100,000 | 391.0 µs | 0.992 (0.992–0.993) [2] | 1.004 (1.002–1.005) [2] | 1.003 (0.999–1.006) | 1.000–1.004 |
| `sqr` 100,000 | 307.9 µs | 0.991 (0.990–0.991) [2] | 0.998 (0.996–1.000) [2] | 0.999 (0.998–1.002) | 0.999–1.006 |
| `divrem` 100,000 | 2.46 ms | 0.998 (0.998–0.999) [2] | 1.000 (1.000–1.000) [2] | 1.001 (1.000–1.001) | 0.999–1.000 |
| `gcd` 100,000 | 16.32 ms | 1.000 (1.000–1.000) [2] | 1.000 (1.000–1.001) [2] | 1.001 (1.000–1.001) | 0.999–1.000 |
| `isqrt` 100,000 | 1.92 ms | 0.999 (0.998–0.999) [2] | 1.000 (1.000–1.000) [2] | 1.000 (1.000–1.001) | 1.000–1.000 |
| `from_dec` 100,000 | 1.93 ms | 0.997 (0.997–0.997) [2] | 0.999 (0.999–0.999) [2] | 0.999 (0.998–0.999) | 1.000–1.000 |
| `to_dec` 100,000 | 3.54 ms | 0.999 (0.999–0.999) [2] | 1.001 (1.001–1.001) [2] | 1.001 (1.001–1.001) | 1.000–1.000 |
| `conv` 1,000,000 | 37.8 µs | 1.000 (1.000–1.001) [2] | 1.000 (1.000–1.000) [2] | 1.000 (0.999–1.000) | 0.999–1.000 |
| `mul` 1,000,000 | 3.52 ms | 0.999 (0.989–1.010) [2] | 1.005 (1.001–1.009) [2] | 1.001 (0.999–1.003) | 0.995–1.023 |
| `sqr` 1,000,000 | 2.67 ms | 0.999 (0.990–1.007) [2] | 1.000 (0.996–1.005) [2] | 0.998 (0.996–1.002) | 0.998–1.005 |
| `divrem` 1,000,000 | 36.38 ms | 0.997 (0.996–0.998) [2] | 1.001 (1.000–1.002) [2] | 1.000 (1.000–1.001) | 0.999–1.003 |
| `gcd` 1,000,000 | 318.6 ms | 0.997 (0.997–0.998) [2] | 1.001 (1.000–1.001) [2] | 1.001 (1.000–1.002) | 0.999–1.001 |
| `isqrt` 1,000,000 | 32.49 ms | 0.998 (0.998–0.998) [2] | 1.000 (1.000–1.000) [2] | 0.999 (0.999–1.000) | 0.998–1.001 |
| `from_dec` 1,000,000 | 20.03 ms | 0.996 (0.994–0.997) [2] | 1.001 (0.999–1.003) [2] | 1.001 (1.000–1.002) | 0.998–1.002 |
| `to_dec` 1,000,000 | 79.23 ms | 0.997 (0.997–0.997) [2] | 1.000 (1.000–1.001) [2] | 1.001 (1.000–1.002) | 0.999–1.000 |
| `zeta_em_cold` 3,000 | 546.2 ms | 0.999 (0.999–0.999) [2] | 1.001 (1.000–1.002) [2] | 1.002 (1.001–1.005) | 0.999–1.001 |
| `zeta_em_warm` 3,000 | 347.1 ms | 1.001 (0.999–1.003) [2] | 1.000 (1.000–1.000) [2] | 1.001 (1.000–1.001) | 0.999–1.002 |
| `rad_batch` 2,000,000 | 2.44 ms | 0.995 (0.983–1.007) [2] | 1.005 (0.998–1.013) [2] | 0.989 (0.968–1.012) | 0.991–1.078 |
| `modular_thermometer` 200,000 | 51.79 ms | 1.008 (1.007–1.010) [2] | 1.008 (1.008–1.009) [2] | 0.998 (0.989–1.006) | 0.991–1.014 |
| `primes_up_to` 100,000,000 | 28.13 ms | **1.036 (1.012–1.061)** [2] | 0.990 (0.987–0.993) [2] | 0.990 (0.978–1.000) | 0.997–1.030 |
| `pi_interval` 1,000,000 | 92.70 ms | 0.998 (0.997–0.999) [2] | 1.001 (1.000–1.002) [2] | 1.001 (1.000–1.003) | 1.000–1.002 |
| `certify_rec_cf` 100,000 | 23.03 ms | 0.999 (0.997–1.001) [2] | 1.001 (0.998–1.004) [2] | 1.005 (1.001–1.009) | 0.997–1.005 |
| `power_residue_batch` 500,000 | 6.74 ms | 1.001 (1.000–1.002) [2] | 1.002 (1.001–1.002) [2] | 1.001 (0.999–1.002) | 0.999–1.002 |

### 3.2 Public calls

Same reading, for the time of the call; the peak column is that of `x`. Every configuration of a workload returns the same SHA-256 in every run.

**N2**, series per flag: `f` 3, `l` 3, `x` 7; best of 11 rounds, ratio to `d` (time, then peak):

| workload | configuration | `f` / `d` | `l` / `d` | `x` / `d` | A/A | peak `x` / `d` |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| `digits` | +rust | 1.005 (0.997–1.011) | 0.993 (0.985–1.006) | 0.986 (0.968–0.997) | 0.970–1.021 | 0.999 |
| `digits` | +rust+gmpy2 | 1.008 (0.997–1.029) | 0.995 (0.991–0.997) | 0.995 (0.989–1.004) | 0.989–1.038 | 1.000 |
| `expansions` | +rust | 1.002 (0.999–1.005) | 0.998 (0.995–1.001) | 1.001 (0.998–1.002) | 0.995–1.007 | 1.004 |
| `expansions` | +rust+gmpy2 | 1.000 (0.995–1.004) | 1.001 (1.000–1.001) | 1.003 (0.998–1.010) | 0.990–1.004 | 1.001 |
| `pi` | +rust | 0.996 (0.993–0.999) | 1.001 (1.000–1.002) | 1.002 (0.998–1.005) | 0.995–1.004 | 1.003 |
| `pi` | +rust+gmpy2 | 0.997 (0.996–0.998) | 0.998 (0.997–0.999) | 1.003 (1.000–1.006) | 0.994–1.004 | 1.001 |
| `ln` | +rust | 0.997 (0.996–0.998) | 0.999 (0.997–1.001) | 1.001 (0.998–1.004) | 0.998–1.003 | 1.009 |
| `ln` | +rust+gmpy2 | 0.994 (0.994–0.995) | 0.998 (0.995–1.001) | 0.999 (0.993–1.003) | 0.997–1.003 | 1.007 |
| `zeta` | +rust | 0.996 (0.988–1.004) | 1.002 (0.997–1.005) | 0.998 (0.992–1.003) | 0.990–1.006 | 1.005 |
| `zeta` | +rust+gmpy2 | 0.994 (0.992–0.997) | 0.998 (0.995–1.001) | 1.000 (0.994–1.005) | 0.995–1.009 | 1.004 |
| `algebraic` | +rust | 0.999 (0.993–1.005) | 0.998 (0.989–1.005) | 1.000 (0.990–1.013) | 0.987–1.012 | 1.012 |
| `algebraic` | +rust+gmpy2 | 0.997 (0.994–0.999) | 1.009 (1.004–1.017) | 1.005 (0.998–1.011) | 0.991–1.008 | 1.005 |
| `primes` | +rust | 0.997 (0.991–1.006) | 1.000 (0.997–1.003) | 1.002 (0.993–1.018) | 0.994–1.011 | 1.000 |
| `primes` | +rust+gmpy2 | 0.998 (0.994–1.001) | 0.997 (0.982–1.013) | 0.995 (0.981–1.004) | 0.981–1.017 | 1.000 |
| `semiprimes` | +rust | 1.001 (1.000–1.002) | 1.001 (0.994–1.016) | 1.004 (0.993–1.015) | 0.989–1.016 | 1.000 |
| `semiprimes` | +rust+gmpy2 | 1.009 (1.002–1.014) | 1.000 (1.000–1.001) | 1.000 (0.981–1.011) | 0.991–1.015 | 1.000 |
| `records` | +rust | 1.001 (0.993–1.007) | 0.999 (0.995–1.009) | 1.000 (0.983–1.010) | 0.982–1.022 | 1.003 |
| `records` | +rust+gmpy2 | 1.006 (0.995–1.013) | 1.009 (0.998–1.016) | 1.003 (0.993–1.020) | 0.987–1.019 | 1.002 |
| `z_inv_b_primes` | +rust | 1.001 (0.994–1.005) | 0.999 (0.994–1.007) | 0.996 (0.986–1.004) | 0.982–1.013 | 1.000 |
| `z_inv_b_primes` | +rust+gmpy2 | 1.008 (1.000–1.016) | 1.002 (0.996–1.007) | 1.005 (1.001–1.012) | 0.998–1.016 | 1.000 |
| `radicals` | +rust | 0.998 (0.989–1.010) | 0.994 (0.985–1.004) | 1.000 (0.980–1.025) | 0.994–1.021 | 1.000 |
| `radicals` | +rust+gmpy2 | 1.000 (0.990–1.012) | 0.997 (0.991–1.004) | 0.995 (0.972–1.003) | 0.990–1.012 | 1.000 |
| `concatenation` | +rust | *0.981 (0.974–0.989)* | *0.971 (0.967–0.977)* | *0.975 (0.964–0.985)* | 0.985–1.016 | 1.000 |
| `concatenation` | +rust+gmpy2 | *0.968 (0.958–0.974)* | *0.974 (0.970–0.977)* | *0.973 (0.966–0.990)* | 0.996–1.013 | 1.000 |
| `padding` | +rust | *0.982 (0.981–0.984)* | 1.003 (1.003–1.003) | 0.991 (0.975–1.002) | 0.988–1.007 | 0.999 |
| `padding` | +rust+gmpy2 | 0.986 (0.978–0.994) | 0.997 (0.997–0.998) | 0.999 (0.993–1.009) | 0.991–1.010 | 1.000 |
| `radical_embedding` | +rust | 1.004 (1.002–1.008) | 1.001 (0.999–1.005) | 1.002 (0.997–1.007) | 0.994–1.003 | 1.006 |
| `radical_embedding` | +rust+gmpy2 | 1.003 (1.002–1.004) | 0.999 (0.997–1.003) | 1.000 (0.996–1.005) | 0.991–1.003 | 1.005 |
| `thermometer` | +rust | 1.000 (0.994–1.006) | 1.011 (0.997–1.021) | 1.002 (0.984–1.020) | 0.970–1.024 | 1.003 |
| `thermometer` | +rust+gmpy2 | 1.006 (0.998–1.012) | 0.993 (0.988–0.997) | 0.990 (0.965–1.018) | 0.983–1.013 | 1.004 |
| `patterns` | +rust | 0.998 (0.988–1.008) | 0.995 (0.986–1.003) | 1.011 (0.995–1.017) | 0.979–1.020 | 1.000 |
| `patterns` | +rust+gmpy2 | 1.001 (0.990–1.015) | 1.004 (0.986–1.015) | 0.993 (0.981–1.007) | 0.973–1.034 | 1.001 |

**V3**, series per flag: `f` 2, `l` 2, `x` 4; best of 11 rounds, ratio to `d` (time, then peak):

| workload | configuration | `f` / `d` | `l` / `d` | `x` / `d` | A/A | peak `x` / `d` |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| `digits` | +rust | *0.989 (0.988–0.989)* | 0.992 (0.988–0.995) | 1.008 (0.988–1.040) | 0.995–1.049 | 1.001 |
| `digits` | +rust+gmpy2 | 0.996 (0.989–1.002) | 0.994 (0.992–0.996) | 0.995 (0.986–1.002) | 0.992–1.009 | 1.000 |
| `expansions` | +rust | 0.999 (0.999–1.000) | 1.002 (0.999–1.005) | 1.000 (0.997–1.001) | 0.997–1.002 | 1.004 |
| `expansions` | +rust+gmpy2 | 0.998 (0.997–0.999) | 1.002 (1.001–1.002) | 1.002 (0.999–1.009) | 0.998–1.005 | 1.000 |
| `pi` | +rust | 1.000 (0.999–1.002) | 1.001 (1.001–1.002) | 1.005 (1.002–1.009) | 0.997–1.004 | 1.001 |
| `pi` | +rust+gmpy2 | 1.001 (0.999–1.002) | 1.000 (0.999–1.001) | 1.003 (1.002–1.005) | 0.998–1.004 | 1.002 |
| `ln` | +rust | 1.001 (1.001–1.001) | 1.001 (1.000–1.001) | 1.000 (0.998–1.001) | 0.998–1.002 | 1.008 |
| `ln` | +rust+gmpy2 | 1.001 (1.001–1.001) | 0.999 (0.999–0.999) | 0.999 (0.998–1.000) | 0.998–1.004 | 1.007 |
| `zeta` | +rust | 0.999 (0.999–0.999) | 1.000 (1.000–1.000) | 1.000 (0.998–1.001) | 0.998–1.002 | 1.005 |
| `zeta` | +rust+gmpy2 | 1.001 (1.000–1.001) | 1.001 (1.001–1.002) | 1.000 (0.999–1.002) | 0.998–1.002 | 1.005 |
| `algebraic` | +rust | 0.998 (0.998–0.999) | 1.001 (0.996–1.007) | 1.000 (0.997–1.003) | 0.994–1.004 | 1.012 |
| `algebraic` | +rust+gmpy2 | 0.999 (0.998–1.000) | 0.997 (0.991–1.002) | 1.002 (0.999–1.007) | 0.982–1.010 | 1.006 |
| `primes` | +rust | 1.007 (1.002–1.013) | 1.003 (1.003–1.004) | 0.994 (0.992–0.996) | 0.996–1.005 | 0.999 |
| `primes` | +rust+gmpy2 | 1.006 (1.004–1.007) | 1.003 (1.001–1.005) | 0.999 (0.995–1.002) | 0.991–1.006 | 1.000 |
| `semiprimes` | +rust | **1.014 (1.010–1.018)** | 0.990 (0.986–0.994) | 0.998 (0.993–1.007) | 0.993–1.007 | 1.000 |
| `semiprimes` | +rust+gmpy2 | 1.012 (1.009–1.016) | 1.001 (0.997–1.005) | 1.000 (0.995–1.004) | 0.995–1.005 | 1.000 |
| `records` | +rust | 0.997 (0.994–0.999) | 0.997 (0.996–0.998) | 1.002 (0.999–1.007) | 0.998–1.005 | 1.003 |
| `records` | +rust+gmpy2 | 0.999 (0.992–1.006) | 0.998 (0.998–0.999) | 1.000 (0.996–1.005) | 0.993–1.014 | 1.002 |
| `z_inv_b_primes` | +rust | 1.000 (0.995–1.005) | 1.008 (1.002–1.014) | 0.994 (0.984–1.003) | 0.994–1.005 | 1.000 |
| `z_inv_b_primes` | +rust+gmpy2 | 0.994 (0.993–0.994) | 0.999 (0.996–1.002) | 1.002 (0.996–1.011) | 0.982–1.012 | 1.000 |
| `radicals` | +rust | 0.998 (0.998–0.998) | 1.001 (1.000–1.002) | 1.000 (0.995–1.007) | 0.993–1.005 | 1.001 |
| `radicals` | +rust+gmpy2 | 1.003 (1.002–1.004) | 1.006 (1.006–1.006) | 1.005 (0.999–1.010) | 0.992–1.025 | 1.000 |
| `concatenation` | +rust | 0.988 (0.979–0.997) | 0.987 (0.980–0.995) | 0.999 (0.995–1.010) | 0.992–1.003 | 1.000 |
| `concatenation` | +rust+gmpy2 | 0.994 (0.988–1.001) | 0.997 (0.990–1.004) | 0.994 (0.988–1.003) | 0.991–1.007 | 1.000 |
| `padding` | +rust | 0.996 (0.994–0.998) | 1.013 (1.005–1.020) | 0.994 (0.991–1.002) | 0.990–1.009 | 1.000 |
| `padding` | +rust+gmpy2 | 1.000 (0.997–1.003) | 1.006 (1.003–1.009) | 1.005 (0.999–1.014) | 0.989–1.008 | 1.000 |
| `radical_embedding` | +rust | 1.003 (0.999–1.006) | 0.993 (0.991–0.995) | 0.995 (0.989–1.000) | 0.992–1.004 | 1.006 |
| `radical_embedding` | +rust+gmpy2 | 1.002 (0.999–1.005) | *0.989 (0.988–0.990)* | 0.999 (0.996–1.002) | 0.997–1.004 | 1.005 |
| `thermometer` | +rust | 0.996 (0.991–1.001) | 0.993 (0.980–1.007) | 1.001 (1.000–1.004) | 0.984–1.023 | 0.999 |
| `thermometer` | +rust+gmpy2 | 1.001 (0.997–1.006) | 1.008 (1.000–1.017) | 1.005 (0.993–1.014) | 0.994–1.035 | 1.001 |
| `patterns` | +rust | 1.001 (0.997–1.004) | 1.002 (1.002–1.003) | 1.009 (1.007–1.013) | 0.993–1.012 | 1.000 |
| `patterns` | +rust+gmpy2 | 1.005 (1.003–1.006) | 1.002 (0.992–1.013) | 1.000 (0.998–1.004) | 0.985–1.005 | 1.000 |

### 3.3 Reading

- **Neoverse-N2.** Every flag makes `conv` 2.8 % faster at 1,000 digits and 6.2 to 6.6 % faster from 10,000 to `10^6`, in every series: as much as 4.1.0 lost to 4.0.0 in #451 (1.03 to 1.07). Aligned, `qa` converts as fast as 4.0.0, which it trails by 6.6 % unaligned (§5.5). `from_dec` at 10,000 digits gains 0.7 % with each flag, `concatenation` with `ceexp-core`, whose call converts 300,000 integers, 1.9 to 3.2 %, and `padding` with `ceexp-core` 1.8 % with `f`. No other point or cell moves by 1 % in every series. `primes_up_to` (the sieve up to `10^8` on 4 threads, the noisiest point, A/A up to 1.020) read 1.012 to 1.024 with `x` in the first four series and 0.994 to 1.009 in the three of round 3.
- **Neoverse-V3.** The default build already converts at full speed: no flag moves `conv` at `10^5` and `10^6`. Each flag alone costs somewhere, in both series: `f` makes `conv` at 10,000 digits 1.7 to 1.9 % slower and the call `semiprimes` with `ceexp-core` 1.0 to 1.8 %; `l` makes `gcd` at 10,000 digits 3.9 to 4.1 % slower. With `x`, in five series of the telemetry and four of the public calls, no point and no cell reads above 1.01 in every series. Its largest geometric means are 1.005 (`to_dec` at 1,000 digits, in every series) and 1.003 (`divrem` at 1,000 digits, `mul` at `10^5`), and `mul` at 1,000 digits gains 0.7 %. Over the 32 cells of the public calls its geometric mean is 1.000. In the first series `padding` with `ceexp-core` and `gmpy2` read 1.014, which the three later series did not repeat.
- **Why both flags together.** With `l` every loop header starts a cache line, and so does every function that holds a loop (§1); functions without loops keep the default alignment. With `f` every function starts a cache line, but a loop keeps its offset from the start of its function. `x` does both. The data do not say which part matters where: on V3 each flag alone moved one point by 2 to 4 % in every series (`conv` with `f`, `gcd` with `l`), and both together moved none.

## 4. x86_64

Run at rest from 08:56 to 10:02 on 24 December 2026 (load at the start 1.74, falling from the gates that had just ended; the highest one-minute load during the run, 3.28, came from the threaded points of the run itself; Antigravity closed throughout). The telemetry series of 11 rounds had an A/A control as wide as 0.928 (`mul` at `10^6`, on 8 threads), outside ±1.5 %, so it ran a second time with the next seed; so did the series of the public calls whose A/A left ±1.5 %.

### 4.1 Telemetry

**i5-10300H**, 2 series, best of 11 rounds, ratio to `d`:

| point | `d` | `f` / `d` | `l` / `d` | `x` / `d` | A/A |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `conv` 1,000 | 0.07 µs | **1.049 (1.042–1.056)** | 1.014 (1.000–1.028) | 1.000 (1.000–1.000) | 1.000–1.000 |
| `mul` 1,000 | 1.27 µs | 0.991 (0.990–0.993) | 1.001 (0.994–1.008) | 1.004 (1.002–1.006) | 1.003–1.005 |
| `sqr` 1,000 | 0.84 µs | 0.998 (0.995–1.000) | 0.995 (0.993–0.996) | 1.001 (0.998–1.004) | 0.995–1.004 |
| `divrem` 1,000 | 2.29 µs | 0.993 (0.989–0.996) | 0.997 (0.996–0.999) | 1.001 (1.001–1.002) | 0.991–1.004 |
| `gcd` 1,000 | 20.7 µs | 1.003 (1.000–1.006) | 0.991 (0.989–0.994) | 0.990 (0.988–0.992) | 1.001–1.003 |
| `isqrt` 1,000 | 2.03 µs | 0.997 (0.997–0.998) | 1.001 (0.997–1.006) | 0.999 (0.998–1.000) | 0.997–1.000 |
| `from_dec` 1,000 | 0.92 µs | 1.001 (0.999–1.002) | 0.999 (0.996–1.002) | 1.006 (1.001–1.011) | 0.990–1.005 |
| `to_dec` 1,000 | 5.23 µs | 0.996 (0.995–0.998) | 0.999 (0.998–0.999) | 0.998 (0.998–0.999) | 0.998–1.001 |
| `conv` 10,000 | 0.46 µs | **1.075 (1.074–1.076)** | 1.004 (1.002–1.007) | 1.001 (1.000–1.002) | 1.002–1.002 |
| `mul` 10,000 | 44.9 µs | 1.003 (0.998–1.008) | 0.999 (0.996–1.001) | 1.003 (1.001–1.005) | 1.000–1.006 |
| `sqr` 10,000 | 29.3 µs | 1.001 (1.000–1.001) | 1.004 (1.003–1.005) | 1.004 (1.004–1.004) | 1.006–1.008 |
| `divrem` 10,000 | 92.5 µs | 1.002 (1.001–1.003) | 1.000 (1.000–1.001) | 1.006 (1.005–1.008) | 0.998–0.998 |
| `gcd` 10,000 | 731.1 µs | 1.000 (0.999–1.000) | 1.003 (1.002–1.004) | 1.001 (1.000–1.002) | 1.000–1.001 |
| `isqrt` 10,000 | 64.4 µs | 1.001 (1.001–1.002) | 0.998 (0.995–1.000) | 1.002 (1.002–1.003) | 0.999–1.000 |
| `from_dec` 10,000 | 64.5 µs | 1.002 (0.998–1.005) | 0.999 (0.999–1.000) | 1.004 (0.999–1.009) | 0.998–1.006 |
| `to_dec` 10,000 | 134.1 µs | 1.000 (1.000–1.001) | 1.003 (1.002–1.004) | 1.001 (0.999–1.002) | 1.002–1.002 |
| `conv` 100,000 | 5.13 µs | **1.016 (1.013–1.020)** | 1.011 (1.007–1.014) | 0.996 (0.994–0.999) | 0.994–1.001 |
| `mul` 100,000 | 573.7 µs | 1.002 (1.001–1.003) | 1.008 (1.004–1.011) | 1.003 (0.999–1.007) | 0.994–0.998 |
| `sqr` 100,000 | 446.6 µs | 0.992 (0.986–0.997) | 0.990 (0.985–0.995) | 0.990 (0.985–0.995) | 0.989–1.008 |
| `divrem` 100,000 | 3.23 ms | 0.988 (0.975–1.002) | 0.996 (0.991–1.001) | 1.007 (1.002–1.011) | 0.978–0.999 |
| `gcd` 100,000 | 20.50 ms | 1.004 (1.003–1.005) | 1.005 (1.003–1.007) | 1.002 (1.000–1.003) | 0.999–1.000 |
| `isqrt` 100,000 | 2.37 ms | 1.010 (1.002–1.018) | 1.009 (1.002–1.015) | 1.010 (1.002–1.018) | 0.995–1.010 |
| `from_dec` 100,000 | 2.27 ms | 1.000 (0.994–1.005) | 1.007 (1.003–1.011) | 1.006 (1.001–1.011) | 0.999–1.007 |
| `to_dec` 100,000 | 4.10 ms | 0.999 (0.997–1.001) | 0.997 (0.995–0.999) | 0.997 (0.996–0.998) | 0.998–1.000 |
| `conv` 1,000,000 | 57.9 µs | 1.000 (0.992–1.008) | 0.994 (0.983–1.006) | 0.998 (0.985–1.012) | 0.982–1.002 |
| `mul` 1,000,000 | 5.26 ms | 0.955 (0.910–1.001) | 1.000 (0.981–1.019) | 1.001 (0.980–1.023) | 0.928–1.048 |
| `sqr` 1,000,000 | 3.83 ms | 1.004 (0.959–1.050) | 0.977 (0.959–0.994) | *0.972 (0.969–0.975)* | 0.969–1.040 |
| `divrem` 1,000,000 | 51.81 ms | 1.016 (1.009–1.023) | 0.985 (0.976–0.995) | 0.995 (0.978–1.012) | 0.961–0.987 |
| `gcd` 1,000,000 | 444.0 ms | 0.991 (0.975–1.006) | 1.004 (0.997–1.011) | 0.991 (0.987–0.994) | 0.977–1.000 |
| `isqrt` 1,000,000 | 45.28 ms | 0.996 (0.993–0.998) | 1.004 (0.993–1.014) | 1.001 (0.998–1.004) | 0.987–1.008 |
| `from_dec` 1,000,000 | 28.98 ms | 0.994 (0.987–1.002) | 0.988 (0.986–0.991) | 0.994 (0.988–1.000) | 0.997–1.001 |
| `to_dec` 1,000,000 | 100.8 ms | 1.009 (1.006–1.013) | 1.012 (1.009–1.016) | 0.995 (0.993–0.998) | 1.001–1.003 |
| `zeta_em_cold` 3,000 | 630.0 ms | 1.000 (0.995–1.005) | 1.002 (0.998–1.007) | 1.000 (0.999–1.000) | 0.995–0.999 |
| `zeta_em_warm` 3,000 | 394.5 ms | 1.001 (0.997–1.004) | 1.002 (1.000–1.004) | 1.004 (1.003–1.005) | 0.999–1.001 |
| `rad_batch` 2,000,000 | 4.55 ms | **1.035 (1.032–1.038)** | 0.998 (0.998–0.999) | **1.011 (1.011–1.011)** | 0.997–1.006 |
| `modular_thermometer` 200,000 | 68.42 ms | **1.033 (1.027–1.040)** | **1.028 (1.024–1.032)** | 1.022 (0.994–1.050) | 0.993–1.023 |
| `primes_up_to` 100,000,000 | 32.23 ms | 1.004 (1.001–1.008) | 1.007 (1.003–1.010) | 1.012 (1.003–1.020) | 0.999–1.006 |
| `pi_interval` 1,000,000 | 124.0 ms | 1.008 (0.993–1.024) | **1.017 (1.011–1.022)** | 0.998 (0.988–1.007) | 0.999–1.018 |
| `certify_rec_cf` 100,000 | 30.84 ms | 1.000 (0.998–1.001) | 1.000 (1.000–1.000) | 1.001 (0.999–1.004) | 1.000–1.005 |
| `power_residue_batch` 500,000 | 3.53 ms | 0.993 (0.990–0.996) | 0.991 (0.990–0.992) | 0.992 (0.986–0.997) | 0.994–0.999 |

### 4.2 Public calls

Best of 11 rounds; the series of `f` and `x` ran twice (their first A/A left ±1.5 %), that of `l` once. Every configuration of a workload returns the same SHA-256 in every run.

**i5-10300H**, series per flag: `f` 2, `l` 1, `x` 2; best of 11 rounds, ratio to `d` (time, then peak):

| workload | configuration | `f` / `d` | `l` / `d` | `x` / `d` | A/A | peak `x` / `d` |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| `digits` | +rust | 1.002 (0.996–1.007) | 0.998 | 1.008 (1.006–1.011) | 0.998–1.003 | 1.002 |
| `digits` | +rust+gmpy2 | 0.996 (0.995–0.996) | 1.008 | 1.005 (1.000–1.009) | 0.993–1.004 | 1.000 |
| `expansions` | +rust | 0.997 (0.991–1.003) | 1.000 | 1.000 (0.994–1.007) | 0.990–1.006 | 1.015 |
| `expansions` | +rust+gmpy2 | 0.995 (0.995–0.995) | 0.992 | 1.003 (0.999–1.008) | 0.996–1.003 | 0.996 |
| `pi` | +rust | 0.992 (0.984–0.999) | **1.010** | 1.016 (1.005–1.027) | 0.960–1.013 | 1.003 |
| `pi` | +rust+gmpy2 | 0.995 (0.989–1.002) | *0.960* | 1.003 (1.002–1.004) | 0.971–1.006 | 1.002 |
| `ln` | +rust | 1.002 (1.001–1.002) | 1.002 | 1.004 (1.001–1.006) | 1.000–1.008 | 1.002 |
| `ln` | +rust+gmpy2 | 1.000 (0.999–1.002) | 0.994 | 1.000 (0.997–1.003) | 0.993–1.003 | 1.003 |
| `zeta` | +rust | 0.997 (0.997–0.998) | 0.995 | 1.000 (0.999–1.001) | 0.999–1.005 | 1.004 |
| `zeta` | +rust+gmpy2 | 1.000 (0.999–1.000) | 0.996 | 0.999 (0.999–1.000) | 0.997–1.003 | 1.002 |
| `algebraic` | +rust | 0.996 (0.991–1.001) | 0.995 | 0.998 (0.996–0.999) | 0.993–1.001 | 0.999 |
| `algebraic` | +rust+gmpy2 | 0.999 (0.998–0.999) | 1.002 | 0.999 (0.999–1.000) | 0.996–1.000 | 1.000 |
| `primes` | +rust | 0.996 (0.995–0.996) | 1.003 | 1.001 (1.001–1.001) | 0.998–1.001 | 1.000 |
| `primes` | +rust+gmpy2 | 0.999 (0.998–1.001) | 0.993 | 0.997 (0.994–1.000) | 0.994–1.002 | 1.001 |
| `semiprimes` | +rust | **1.028 (1.027–1.028)** | 1.003 | 1.008 (1.008–1.009) | 0.998–1.012 | 1.001 |
| `semiprimes` | +rust+gmpy2 | **1.025 (1.019–1.030)** | 1.004 | 1.011 (1.010–1.011) | 0.998–1.003 | 1.001 |
| `records` | +rust | 1.000 (1.000–1.001) | 0.998 | 1.001 (1.001–1.001) | 0.998–1.002 | 0.999 |
| `records` | +rust+gmpy2 | 1.002 (1.000–1.003) | 0.995 | 1.005 (1.005–1.005) | 0.993–1.010 | 1.002 |
| `z_inv_b_primes` | +rust | 1.001 (1.000–1.002) | 1.002 | 1.002 (1.002–1.003) | 0.998–1.004 | 1.001 |
| `z_inv_b_primes` | +rust+gmpy2 | 1.004 (1.003–1.004) | 1.003 | 1.003 (1.002–1.004) | 0.996–1.003 | 1.001 |
| `radicals` | +rust | 1.006 (1.005–1.007) | 0.998 | 1.006 (1.001–1.011) | 0.993–1.011 | 1.001 |
| `radicals` | +rust+gmpy2 | 0.995 (0.995–0.995) | 1.002 | 0.999 (0.999–0.999) | 0.996–1.006 | 1.000 |
| `concatenation` | +rust | 1.000 (0.998–1.002) | 0.995 | 0.998 (0.997–1.000) | 0.998–1.002 | 1.003 |
| `concatenation` | +rust+gmpy2 | 1.000 (1.000–1.000) | 1.000 | 0.997 (0.996–0.997) | 0.999–1.002 | 1.000 |
| `padding` | +rust | 0.999 (0.998–0.999) | 1.002 | 1.000 (0.999–1.001) | 0.999–1.002 | 1.004 |
| `padding` | +rust+gmpy2 | 0.999 (0.998–0.999) | 1.000 | 0.999 (0.998–0.999) | 0.997–0.999 | 1.003 |
| `radical_embedding` | +rust | **1.025 (1.023–1.026)** | 0.997 | 0.999 (0.998–1.000) | 0.996–1.005 | 1.000 |
| `radical_embedding` | +rust+gmpy2 | **1.013 (1.013–1.013)** | 1.006 | 1.002 (0.996–1.008) | 0.997–1.010 | 1.004 |
| `thermometer` | +rust | *0.953 (0.942–0.964)* | 1.003 | *0.937 (0.911–0.963)* | 0.932–1.004 | 1.003 |
| `thermometer` | +rust+gmpy2 | 0.974 (0.955–0.993) | 0.994 | 0.999 (0.984–1.014) | 0.970–1.022 | 1.000 |
| `patterns` | +rust | 0.998 (0.997–1.000) | 0.994 | 0.993 (0.986–1.000) | 0.992–1.004 | 1.002 |
| `patterns` | +rust+gmpy2 | *0.986 (0.985–0.988)* | 0.993 | 1.000 (1.000–1.001) | 0.994–1.006 | 1.000 |

### 4.3 Reading

- **`f` is harmful here.** `conv` runs 4.9 % slower at 1,000 digits, 7.5 % at 10,000 and 1.6 % at `10^5`, in both series. On this machine the default build happens to place the loop of `conv` well: #451 found 4.1.0 and 4.2.0 5 to 7 % faster than 4.0.0 there, and as slow as 4.0.0 once every function was aligned. `f` also makes `semiprimes` 2.5 to 2.8 % slower and `radical_embedding` 1.3 to 2.5 %, in both configurations and both series, and the threaded `rad_batch` and `modular_thermometer` 3.3 to 3.5 %.
- **`l` gains nothing.** `conv` reads 1.004 to 1.014 at the geometric mean (one series 1.028 at 1,000 digits), no other single-threaded point reads above 1.01 in both series, and the threaded `pi_interval` and `modular_thermometer` read 1.017 and 1.028 in both (A/A up to 1.018 and 1.023). Its one series of public calls is neutral (geometric mean 0.998).
- **`x` gains nothing either.** `conv` keeps its speed (0.996 to 1.001), no single-threaded point reads above 1.01 or below 0.99 in both series, and the public calls have a geometric mean of 1.000. It costs `rad_batch` 1.1 % in both series (A/A 0.997 to 1.006) and `semiprimes` 0.8 to 1.1 %, and raises the peak of `expansions` with `ceexp-core` by 0.3 MiB (28.7 to 29.0 MiB at the median of the rounds, in both series; not with `gmpy2`, and not on aarch64).
- The threaded points at `10^6` digits keep an A/A of 0.93 to 1.05 on this machine even at rest; their ratios carry no signal, in either direction.

## 5. Hardware counters on aarch64: 4.1.0 against 4.0.0

### 5.1 The gaps on these runners

Three jobs on Neoverse-N2 (runs 51586466153 and 51593890062, two jobs) timed the telemetry example of 4.0.0 and 4.1.0 under A5.2 before counting. The four points reproduce in all three, with the A/A at 1.000 ± 0.002:

| point | 4.1.0 / 4.0.0, telemetry |
| :--- | ---: |
| `mul` 1,000 | 1.012–1.013 |
| `sqr` 1,000 | 1.018–1.020 |
| `from_dec` 10,000 | 1.010 |
| `pi_interval` 1,000,000 | 1.010–1.013 |
| `conv` 10,000 (control: placement) | 1.066 |
| `mul` 10,000 (control) | 1.006–1.007 |
| `from_dec` 1,000 (control) | 1.004–1.006 |

### 5.2 Counts per call

The fixed-work driver (Appendix A) on the same three runners: per call, the median of five repetitions on each runner, and the range over the runners (one runner for the rows marked 1). The driver is another binary than the telemetry example, with the same code of the library.

| point (calls per run) | instructions | cycles | `STALL_BACKEND` | `STALL_FRONTEND` | mispredicted branches | driver time, 4.1.0 / 4.0.0 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `sqr` 1,000 (2,000,000) | 11,164 → +10 | 3,266 → +45 to +49 | 239 → +28 to +29 | 12 → +5 | 0 → 0 | 1.014–1.015 |
| `mul` 1,000 (1,400,000) | 16,434 → +13 | 4,865 → −36 to −28 | 294 → +19 to +21 | 31 → −17 | 2 → 1 | 0.993–0.994 |
| `from_dec` 10,000 (27,000) | 785,808 → +121 | 246,853 → +241 to +380 | 26,620 → +263 to +320 | 860 → −36 to −26 | 104 → −13 to −10 | 1.001–1.002 |
| `pi_interval` 10^6, 4 threads (16) | 2,062.4 M → +1.4 to +1.6 M | 599.9 M → +3.0 to +3.5 M | 90.0 M → +2.1 to +2.2 M | 6.9 M → +0.1 to +0.6 M | 573 k → −33 to −28 k | 1.005–1.009 |
| `pi_interval` 10^6, 1 thread (6), 1 | 2,254.7 M → +1.6 M | 648.3 M → +3.4 M | 93.9 M → +2.2 M | 5.5 M → +0.3 M | 571 k → −38 k | 1.006 |
| `conv` 10,000 (4,000,000), control | 7,665 → −5 | 1,542 → −6 to −4 | 50 → +1 to +7 | 12 → −4 to 0 | 1 → 1 | 0.997 |
| `mul` 10,000 (40,000), control, 1 | 578,484 → +182 | 173,100 → −68 | 13,007 → +167 | 627 → −72 | 109 → −9 | 1.000 |
| `from_dec` 1,000 (2,000,000), control, 1 | 11,101 → +1 | 3,413 → +17 | 470 → −12 | 8 → +7 | 0 → 0 | 1.005 |

- 4.1.0 executes 0.01 to 0.09 % more instructions than 4.0.0 at every point: 10 per square at 1,000 digits, 13 per product, 121 per `from_dec` at 10,000 digits, 0.07 % of `pi_interval`. That cannot make 1 to 2 %.
- Its extra cycles go with more backend stalls: +12 % at `sqr` 1,000 (29 of the 45 to 49 extra cycles), +1 to +1.2 % at `from_dec` 10,000, +2.4 % at `pi_interval`. Mispredicted branches are fewer in 4.1.0, by 5 to 50 %.
- L1d accesses grow by 0.4 % per square and by 1.9 % per `from_dec` at 1,000 digits (60 loads for one more instruction): values reloaded from the stack.
- In this binary, `sqr` at 1,000 digits (+1.4 to +1.5 %) and `pi_interval` (+0.5 to +0.9 %) keep their gap, while `mul` at 1,000 digits runs 0.6 to 0.7 % faster in 4.1.0 and `from_dec` at 10,000 nearly ties (+0.1 to +0.2 %). `conv`, 6.6 % slower in the telemetry binary of 4.1.0, ties here. Part of each gap therefore follows the binary, as placement does (§5.4).

### 5.3 Instructions by function

Callgrind on the driver, one thread (one runner, Neoverse-N2), self instructions per call:

- **The kernels execute the same instructions.** `mul_basecase` 11,889 per product at 1,000 digits in both versions; `sqr_basecase` 9,135 plus 168 per square; `mul_1_in` 7,364 and `decimal_chunks_neon` 1,682 against 1,683 per `from_dec` at 1,000 digits; in `pi_interval`, `ntt_forward_level` 1,247,048,976 and `ntt_backward_level` 639,407,952 in both, `mul_basecase` 970,568,938 against 970,617,702.
- **The differences sit in the Rust code around them.** Per product at 1,000 digits: `mul_large` +6, `mul::mul` +6. Per square: `mul_large` +6, `mul::sqr` +3, `free` +2. Per `from_dec` at 10,000 digits: `mul::mul` +56, `mul::sqr` +19, `parse_chunks` +8, `toom::interpolate` +10.
- **In `pi_interval` inlining moved work.** `chudnovsky_bs` executes 2.41 million more instructions (+22 %), `mul_wide` 0.79 million fewer, and `Add::add`, `mul_large` and `mul::mul` 0.23 to 0.40 million more each: +2.69 million of 3,867 million in all (+0.07 %).
- Data reads: +53 per `from_dec` at 1,000 digits (+2.5 %) for one more instruction, the reloads that #451 found on x86 in `parse_chunks`.
- The simulated caches of callgrind (16 KiB and 4-way, smaller than the 64 KiB of the real ones) give 4.1.0 at most 3 % more misses per call, and its simulated branch predictor fewer mispredictions: nothing of the size of the gaps.

### 5.4 Where the stalls are

`perf record` of the driver for `sqr` at 1,000 digits (2,000,000 calls) and `mul` at 1,000 digits (1,400,000 calls), one Neoverse-N2 runner, cycles and backend stalls per call by function (from samples every 100,003 events):

| function | `sqr` 1,000: cycles 4.0.0 → 4.1.0 | backend stalls | `mul` 1,000: cycles 4.0.0 → 4.1.0 | backend stalls |
| :--- | ---: | ---: | ---: | ---: |
| the caller (`perf_points::main`) | 11.5 → 49.1 | 0.0 → 0.2 | under 14 → 54.1 | 0.0 → 0.8 |
| `sqr_basecase` / `mul_basecase` (same instructions) | 2,756.6 → 2,769.0 | 224.0 → 236.9 | 3,558.5 → 3,442.2 | 229.2 → 230.1 |
| `mul_large` | 40.5 → 35.2 | 0.2 → 2.2 | 58.8 → 46.1 | 0.4 → 1.5 |
| all functions | 3,274 → 3,320 | | 4,874 → 4,844 | |

**The caller.** In 4.1.0 the caller spends 38 more cycles per square and 40 or more per product. `perf annotate` puts them on the copy of the value that `checked_mul` returns, a `Result<Int, Error>` of 32 bytes. `Int` is an enum of four variants with a tag of 64 bits whose spare values encode `Err`, so the error sits right after the tag, at byte 8.
- 4.0.0 (`Result<Int, KernelError>`, an error of 24 bytes) reads the tag, then copies bytes 8 to 23 with one 16-byte load and bytes 24 to 31 with one 8-byte load, and stores them the same way. Each later load reads within a single earlier store, which the store buffer forwards.
- 4.1.0 (`Result<Int, Error>`, an error of one byte since #408) reads the tag and the byte at offset 8, then copies bytes 9 to 24 and 24 to 31, through two slots of the stack. Each 16-byte reload overlaps both a 16-byte store and the last byte of an 8-byte store, and the 8-byte load that follows the drop check overlaps a one-byte store. Store-to-load forwarding cannot serve a load from two stores, so each of them waits for the stores to reach the cache. The cycle samples fall on the instructions that consume those loads. The core keeps dispatching meanwhile, so `STALL_BACKEND` records few of them in the caller.

**The kernels.** `sqr_basecase` and `mul_basecase` execute the same instructions in both versions and run 0.4 % slower and 3.3 % faster in 4.1.0's driver: where a kernel sits moves it by a few percent, in either direction, and differently in each binary. That is why `mul` at 1,000 digits, which pays its 40 cycles in the caller in both binaries, runs faster in 4.1.0's driver and slower in its telemetry binary.

The samples of the telemetry binary itself (all eight integer points at 1,000 digits in one process) do not resolve 1 % at a function: its repetitions are calibrated on time, so each function's share follows the mix of the points.

### 5.5 The error on a word

`qa` as it is, and `qa` with one line more in `rust/ceexp_bigint/src/lib.rs`: `#[repr(u64)]` on `pub enum Error`, which makes the error a 64-bit word. `Result<Int, Error>` keeps its 32 bytes and the error its offset 8, and the error now fills bytes 8 to 15, so the copies move aligned pieces. Two Neoverse-N2 runners (run 51602714880), with 4.0.0 alongside:

| point | telemetry, `qa` / 4.0.0 | telemetry, `qa` with the error on a word / 4.0.0 | driver cycles per call: 4.0.0 → `qa` → error on a word | driver `STALL_BACKEND` per call |
| :--- | ---: | ---: | ---: | ---: |
| `sqr` 1,000 | 1.019 | 1.010 | 3,266 → 3,315 → 3,278 | 239 → 268 → 257 |
| `mul` 1,000 | 1.011–1.012 | 1.006–1.008 | 4,864 → 4,830 → 4,808 | 294 → 314 → 296 |
| `pi_interval` 10^6 | 1.012–1.013 | 1.004–1.005 | 600.4 to 602.8 M → 603.6 to 605.8 M → 599.5 to 601.4 M | 90.6 to 90.8 M → 92.7 to 92.9 M → 90.5 to 90.6 M |
| `from_dec` 10,000 | 1.011 | 1.011 | 246,852 to 246,894 → 247,163 to 247,209 → 246,911 to 246,995 | 26,575 to 26,621 → 26,888 to 26,899 → 26,762 to 26,785 |
| `from_dec` 1,000 | 1.005 | 1.005–1.006 | 3,413 → 3,432 → 3,430 | 469 → 455 to 457 → 463 to 464 |
| `conv` 10,000 | 1.066 | 1.002 | 1,543 → 1,538 → 1,538 | 50 → 58 → 58 |

- The extra instructions go with the split copies: with the error on a word a square at 1,000 digits takes 11,161 instructions (4.0.0: 11,164; `qa`: 11,174), a product 16,437 (16,434; 16,447), and `pi_interval` 2,062.0 to 2,062.3 million (2,062.2 to 2,062.4; 2,063.6 to 2,063.9).
- In the driver the backend stalls of `pi_interval` and `mul` return to those of 4.0.0, and `pi_interval` runs as fast as 4.0.0 (0.998 to 0.999); a square keeps about a quarter of its gap (1.004 against 1.015).
- In the telemetry binary the change halves or more the gaps of `mul`, `sqr` and `pi_interval`, to 1.004–1.010; every other point stays within 0.4 % of `qa`, except `rad_batch` (1.012 and 1.023, with A/A controls of 1.013 and 1.022).
- `from_dec`, whose call returns an `Option<Int>`, does not move: its 1.1 % at 10,000 digits and 0.5 % at 1,000 come from the other change of #408 on its path, the reloads in `parse_chunks` that #451 found on x86 (+60 L1d accesses per call at 1,000 digits, §5.2).
- `conv` reached the speed of 4.0.0 at 10,000 digits and above with that one line: placement again (§3), not the error.

### 5.6 Reading

- 4.1.0 does not execute more instructions on these points: 0.01 to 0.09 % more, all of them in the Rust code around the kernels, none in the kernels. It loses its cycles to stalls.
- Most of those stalls come from one change of #408 that every checked operation shares: the error of `ceexp-bigint` became one byte, and the copies of `Result<Int, Error>` that the compiler emits around each call defeat store-to-load forwarding. Giving the error a full word removes the extra backend stalls of `pi_interval` and `mul`, and three quarters of the extra cycles of `sqr`, in a fixed-work binary, and half or more of the three gaps in the telemetry binary.
- What remains, 0.4 to 1.1 %, follows the binary: the same kernels run a few percent faster or slower depending on where they sit (§5.4), and `from_dec` keeps the reloads of `parse_chunks`.
- The change is one line in a public enum of `ceexp-bigint`, `#[repr(u64)]` on `Error`, a minor change by the SemVer rules of Cargo; `size_of::<Error>()` goes from 1 to 8 bytes. It was measured here on aarch64 only, on the telemetry example and the driver: before a pull request it needs the x86 measurement and the gates. It changes the candidate tree, so it is a follow-up for 4.3.0, outside this report.

## 6. Recommendation

1. **Linux aarch64 wheel: carry both flags, if the author agrees.** They gain up to 6.6 % on the conversion of every big integer and 2.5 to 2.7 % on a public call on Neoverse-N2, cost nothing measurable on Neoverse-V3 over 5 and 4 series, and take under 1 % of the wheel. In the default build the speed of `conv` follows where its loop lands, so that changes elsewhere move it by 6 %: 4.1.0 against 4.0.0 in #451, and the one line of §5.5 here. Every aligned build of this study converts at the speed of 4.0.0. The kernels still move with placement by a few percent (§5.4). One entry in `rust/.cargo/config.toml`, which already holds the flags of the Windows target, is enough:

   ```toml
   [target.aarch64-unknown-linux-gnu]
   rustflags = ["-C", "llvm-args=-align-all-functions=6", "-C", "llvm-args=-align-loops=64"]
   ```

   - It reaches the wheel that maturin builds in the manylinux container, where the workspace is mounted, and every cargo command on that target, so the Rust tests of the CI job `platforms` on `ubuntu-24.04-arm` run the same code as the wheel. A `RUSTFLAGS` variable replaces it: no step that builds the wheel sets one, and `cargo fuzz` sets its own.
   - `-C llvm-args` passes options of LLVM, not stable options of rustc. The pinned toolchain (1.100.0) keeps them, and a toolchain without them would fail the build rather than change it silently.
   - The macOS arm64 wheel (Apple's cores) and other aarch64 cores (Neoverse-N1 and V1, Cortex-A72 and A76) were not measured: the entry names the Linux target only.
   - That change goes in a pull request of its own, after the author's decision; this report does not make it.
2. **x86_64 wheels: no flag.** None gains anything on the i5-10300H, and `f` costs up to 7.5 %. Other x86 cores were not measured; the default build stays as it is.
3. **`ceexp-bigint`: put the error on a word.** `#[repr(u64)]` on `Error` removes most of the stalls that 4.1.0 added on aarch64 (§5.5). Before a pull request for 4.3.0 it needs the same measurement on x86 and the gates.

## 7. Reproduce

**Builds** (one cargo profile or target directory per build, `--locked`, from the root of `rust/`):

```bash
RUSTFLAGS="-C llvm-args=-align-all-functions=6 -C llvm-args=-align-loops=64" \
  cargo build --release --locked -p ceexp_core --example telemetry
RUSTFLAGS="-C llvm-args=-align-all-functions=6 -C llvm-args=-align-loops=64" \
  cargo build --release --locked -p ceexp_py --features pyo3/extension-module
```

**Telemetry**, from a tree of `qa` (`cd` and `cx` hold the package `ceexp_core` with each build's library as `_native.abi3.so`):

```bash
python3 benchmarks/ab_telemetry.py --build d=bin/telemetry-d --build f=bin/telemetry-f \
  --build l=bin/telemetry-l --build x=bin/telemetry-x --rounds 11 --seed 20261224 --out tel
```

**Public calls**, on the configurations that load `ceexp-core`: `ab_release.main` unchanged, with `bench_release.VARIANTS` restricted first.

```python
import sys
sys.path.insert(0, "benchmarks")
import ab_release, bench_release
bench_release.VARIANTS = tuple(v for v in bench_release.VARIANTS if v[0] in ("+rust", "+rust+gmpy2"))
ab_release.VARIANTS = [suffix for suffix, _ in bench_release.VARIANTS]
sys.exit(ab_release.main(["run", "--base-src", "src", "--base-native", "cd", "--src", "src", "--native", "cx",
                          "--base", "d", "--label", "x", "--rounds", "11", "--seed", "20261224", "--json", "x.json"]))
```

Run it with `MALLOC_MMAP_THRESHOLD_=131072`, the bytecode compiled.

**Counters** (Linux, `kernel.perf_event_paranoid` at most 1; the driver of Appendix A; `r21`, `r22` and `r24` are the raw events `BR_RETIRED`, `BR_MIS_PRED_RETIRED` and `STALL_BACKEND` of the Arm PMU):

```bash
perf stat -x, -e instructions:u,cycles:u,r21:u,r22:u,stalled-cycles-frontend:u,stalled-cycles-backend:u \
  -- target/release/examples/perf_points sqr:1000 2000000
perf record -e '{cycles:u,r24:u}' -c 100003 -- target/release/examples/perf_points sqr:1000 2000000
valgrind --tool=callgrind --cache-sim=yes --branch-sim=yes target/release/examples/perf_points sqr:1000 40000
```

**The aarch64 runs** used temporary workflows on throwaway branches, deleted after each run. Their logs and artifacts (every JSON of the runs, the perf and callgrind outputs, the disassembly of the drivers) stay on GitHub for 30 days:

| run | what |
| :--- | :--- |
| [51586461024](https://github.com/Nicolas11Leon/copeland-erdos-expansions/actions/runs/51586461024) | flags, round 1: telemetry (2 series) and the public calls (one flag per job) |
| [51593885410](https://github.com/Nicolas11Leon/copeland-erdos-expansions/actions/runs/51593885410) | flags, round 2: every flag and comparison in each of 4 jobs |
| [51604041166](https://github.com/Nicolas11Leon/copeland-erdos-expansions/actions/runs/51604041166) | flags, round 3: `d` against `x` in each of 6 jobs |
| [51586466153](https://github.com/Nicolas11Leon/copeland-erdos-expansions/actions/runs/51586466153) | counters, round 1: timing, `perf stat`, callgrind, disassembly |
| [51593890062](https://github.com/Nicolas11Leon/copeland-erdos-expansions/actions/runs/51593890062) | counters, round 2 (2 jobs): timing, `perf stat`, `perf record` |
| [51602714880](https://github.com/Nicolas11Leon/copeland-erdos-expansions/actions/runs/51602714880) | the error on a word (2 jobs): timing, `perf stat`, `perf record` |

## Appendix A. The fixed-work driver

`perf_points.rs`, built as an example of `ceexp_core` next to `telemetry.rs` in each tree. In 4.1.0 and `qa` the comment `// LEND_TO_ENGINE` is replaced by `ceexp_core::threads::lend_to_engine();`, as `telemetry.rs` does since 4.1.0; 4.0.0 has no such call.

```rust
//! Fixed-work driver for hardware counters (4.3.0 follow-up of #451).
//!
//! Runs ONE point of `examples/telemetry.rs` a fixed number of times, so that two builds
//! do the same work and `perf stat` or Valgrind can divide their counts by the number of
//! calls. The inputs and the calls are those of the telemetry example: the same
//! splitmix64 seeds, `bits_for`, `rand_int` and `rand_dec`, and the same closures. The
//! telemetry example calibrates its repetitions on time, so its counts are not
//! comparable between builds; this driver is.
//!
//! ```text
//! perf_points POINT:SIZE ITERATIONS
//! perf_points mul:1000 1400000
//! perf_points pi_interval:1000000 16
//! ```
//!
//! Prints on stderr the point, the iterations, the seconds per call and a 64-bit FNV-1a
//! fingerprint of the result of one more call outside the timed loop. With 0 iterations
//! it only builds the inputs, so its counts are the cost of the process and the inputs.

use std::hint::black_box;
use std::time::Instant;

use ceexp_core::bigint::Int;
use ceexp_core::constants;

struct SplitMix64(u64);

impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}

fn bits_for(digits: u64) -> u64 {
    (digits as f64 * 10f64.log2()).ceil() as u64
}

fn rand_int(bits: u64, seed: u64) -> Int {
    let mut rng = SplitMix64(seed);
    let words = bits.div_ceil(64) as usize;
    let mut w: Vec<u64> = (0..words).map(|_| rng.next()).collect();
    let top = bits % 64;
    if top != 0 {
        w[words - 1] &= (1u64 << top) - 1;
    }
    w[((bits - 1) / 64) as usize] |= 1u64 << ((bits - 1) % 64);
    let bytes: Vec<u8> = w.iter().flat_map(|x| x.to_le_bytes()).collect();
    Int::from_sign_magnitude_le(false, &bytes)
}

fn rand_dec(digits: u64, seed: u64) -> String {
    let mut rng = SplitMix64(seed);
    let len = digits as usize;
    let mut s = String::with_capacity(len + 19);
    while s.len() < len {
        s.push_str(&format!("{:019}", rng.next() % 10_000_000_000_000_000_000));
    }
    s.truncate(len);
    if s.starts_with('0') {
        s.replace_range(0..1, "7");
    }
    s
}

fn fnv(acc: &mut u64, data: &[u8]) {
    for &b in data {
        *acc ^= u64::from(b);
        *acc = acc.wrapping_mul(0x0000_0100_0000_01B3);
    }
    *acc ^= 0xFF;
    *acc = acc.wrapping_mul(0x0000_0100_0000_01B3);
}

fn of_int(v: &Int) -> u64 {
    let (negative, magnitude) = v.to_sign_magnitude_le();
    let mut acc = 0xCBF2_9CE4_8422_2325;
    fnv(&mut acc, &[u8::from(negative)]);
    fnv(&mut acc, &magnitude);
    acc
}

/// Runs `f` `iters` times as the telemetry example does (`black_box(f())`), then once more
/// for the fingerprint. Returns the seconds per call (0 when `iters` is 0).
fn run<R>(iters: u64, mut f: impl FnMut() -> R, print: impl Fn(&R) -> u64) -> (f64, u64) {
    let t0 = Instant::now();
    for _ in 0..iters {
        black_box(f());
    }
    let per_call = if iters == 0 {
        0.0
    } else {
        t0.elapsed().as_secs_f64() / iters as f64
    };
    let fingerprint = if iters == 0 { 0 } else { print(&f()) };
    (per_call, fingerprint)
}

fn main() {
    // LEND_TO_ENGINE
    let mut args = std::env::args().skip(1);
    let usage = "usage: perf_points NAME:SIZE ITERATIONS";
    let point = args.next().expect(usage);
    let iters: u64 = args.next().and_then(|v| v.parse().ok()).expect(usage);
    let (name, size) = point.split_once(':').expect(usage);
    let size: u64 = size.parse().expect(usage);
    let bits = bits_for(size);
    let (seconds, fingerprint) = match name {
        "conv" => {
            let a = rand_int(bits, 1);
            let (_, a_bytes) = a.to_sign_magnitude_le();
            run(
                iters,
                || Int::from_sign_magnitude_le(false, &a_bytes).to_sign_magnitude_le(),
                |(_, bytes)| {
                    let mut acc = 0xCBF2_9CE4_8422_2325;
                    fnv(&mut acc, bytes);
                    acc
                },
            )
        }
        "mul" => {
            let (a, b) = (rand_int(bits, 1), rand_int(bits, 2));
            run(iters, || a.checked_mul(&b).expect("product"), of_int)
        }
        "sqr" => {
            let a = rand_int(bits, 1);
            run(iters, || a.checked_mul(&a).expect("square"), of_int)
        }
        "from_dec" => {
            let s = rand_dec(size, 4);
            run(
                iters,
                || Int::from_decimal_digits(&s).expect("decimal digits"),
                of_int,
            )
        }
        "pi_interval" => run(
            iters,
            || constants::pi_interval(size as i64).expect("pi"),
            |iv| of_int(iv.lo()) ^ of_int(iv.hi()).rotate_left(1) ^ iv.bits(),
        ),
        other => panic!("unknown point {other:?}"),
    };
    eprintln!("{point} iterations {iters} seconds_per_call {seconds:.9e} fingerprint {fingerprint:016x}");
}
```
