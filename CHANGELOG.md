# Changelog

## 4.2.0 (unreleased)

### Shielded contracts (E1: #417)
- **Frozen boundary corpus of 4.1.0 (#423):** `tests/fixtures/frozen_v4_1_0.json` records what the sources of tag `v4.1.0` (native contract 13) return on fixed grids of boundary inputs, the baseline of every change of 4.2.0. `tests/test_frozen_v4_1_0.py` checks each outcome on the three backends against an oracle of its own and against the counts and SHA-256 digests of 4.1.0:
  - 2,080 decimal places of exact rationals on and around decimal boundaries and ties in the four rounding modes, with the 327 calls that 4.1.0 cannot certify (106 in `"floor"`, 106 in `"ceil"`, 115 in `"nearest"`, which raise `PrecisionLimitError`) listed apart; 80 decimal places of `±sqrt(2)` and `±pi`; the errors of invalid arguments and of the active context;
  - 7,168 decimal bounds of dyadic intervals of both signs, across zero, degenerate and wide, around the native threshold of 600 places, against exact `Fraction` arithmetic;
  - the enclosures of three chains of square roots, 128 and 256 nodes deep, two of them on a leaf shared by every node, at 128 and 512 bits, on the same object and on a fresh one, against bounds from `isqrt`; at 512 and 1,024 nodes 4.1.0 raises `RecursionError`, frozen as such;
  - 274 certificates of `certify_rational_interval`, each verified strictly: the 64 inputs of the audit around `2^32768` (seed 424242), whose continued fractions are checked against the Euclidean algorithm, and a sweep of dyadic denominators from `2^128` to `2^65536` with 0 to 129 requested terms; then invalid intervals and the calls made to user callbacks;
  - the `.ceexp` containers of the seven certificates of `certificates_v4_0_0.json` under each admissible codec, with and without checkpoints, checked by `scripts/verify_ceexp.py`, and the errors raised on damaged copies;
  - the records of `iter_tau_r_records` for `r = 1, 2, 3`, bounded up to `10^800` and as prefixes, against a count of divisors up to 20,000; the 1,389 records of `τ_2` below `10^800` keep the digest `ec723371…` of the `records` workload of `benchmarks/bench_release.py`.
  - `--write` takes the package from an export of the tag and refuses when any of its files differs from the tag. A change of 4.2.0 that answers a call 4.1.0 could not answer updates the test with the answer and its oracle; every other outcome must stay byte for byte that of 4.1.0.
- **Exact rounding of known rationals (#424):** `NLPReal.digits` rounds a real known to be an exact rational (built from an `int`, a `Fraction` or a decimal `str`, or exact arithmetic on those) with `divmod` in every rounding mode, as 4.1.0 did for `"truncate"` only.
  - A decimal boundary such as `NLPReal(Fraction(1, 10)).digits(1, rounding="ceil")`, or a tie such as `Fraction(3, 20)` in `"nearest"`, lies strictly inside every dyadic enclosure: 4.1.0 refined it up to `max_digits` and raised `PrecisionLimitError`. In the frozen grid of #423 that was 327 of 2,080 calls (106 in `"floor"`, 106 in `"ceil"`, 115 in `"nearest"`), the same on the three backends. They now return the exact digits without refining any interval, and every other call returns what 4.1.0 returned, `"-0"` never among them.
  - Reals not known to be rational keep the bounded refinement and still raise `PrecisionLimitError` exactly on a boundary of the mode (on a tie, for `"nearest"`).
- **Decimal enclosures and the truncation contract (#425):** the docstrings of `iv_to_decimal_bounds` and `iv_to_decimal_rounded`, of their Rust kernels and of `docs/native/contract.md` called the decimal texts outward bounds.
  - They are the endpoints truncated toward zero when the interval does not hold zero inside, so `[1/8, 1/8]` at two places gives `"0.12"` twice; with zero inside they are the floor of the lower endpoint and the ceiling of the upper one, which never agree. The documentation now states it per sign. The behaviour is unchanged: the 7,168 decimal bounds of the frozen grid of #423 stay those of 4.1.0.
  - The new `interval_ops.iv_to_decimal_enclosure(iv, digits)` returns the smallest interval of decimals with `digits` places that holds `iv`, the floor of `iv.lo` and the ceiling of `iv.hi`: `("0.12", "0.13")` for `[1/8, 1/8]`, `("-0.13", "-0.12")` for `[-1/8, -1/8]`. It stays in Python on every backend. Its Rust kernel, `bin_interval::iv_to_decimal_enclosure` in `ceexp_core`, has no twin in contract 13, which is unchanged.
  - Tests: `tests/test_decimal_enclosure.py` checks 2,016 intervals of both signs, across zero, degenerate and wide, from 0 to 601 places, by exact `Fraction` arithmetic (each text bounds the interval and cannot move one unit inward) and against the `"floor"` and `"ceil"` texts of `iv_to_decimal_rounded`, native from 600 places on; `decimal_enclosures` in `bin_interval.rs` checks 960 intervals the same way with exact integer arithmetic.
- **Thresholds of the `auto` backend measured again (#426):** with `gmpy2` and `ceexp-core` both installed, `auto` keeps the `gmpy2` path above a size threshold per kernel. Those thresholds came from 3.0, measured on `dashu-int`, which the integer engine of 4.0 and 4.1 outruns: in `benchmarks/bench_release.py`, `auto` in 4.1.0 took 455 ms in `algebraic` against 210 ms for `rust` alone, and 175 ms in `expansions` against 144 ms.
  - Every threshold is measured again on the engine of 4.1.0 (`docs/native/contract.md`, contract versions 5 and 6), each chosen to keep `auto` closest to the faster path over every size measured. Where the kernel was faster at every size measured, `auto` keeps `gmpy2` above the largest size, unless the lead of the kernel held steady up to it.
  - Engel and Pierce: `2^21` bits (`2^16` in 3.0). Greedy Egyptian fractions: `2^18` (`2^6`). Oppenheim points with `g` other than 1: `2^12` (`2^10`). The evaluation loops of `ceexp.algebraic`: `2^17` (`2^14`). Chains of square roots: `2^16` (`2^13`).
  - Lüroth and continued fractions, still 1.47 and 1.78 times faster than `gmpy2` at 2,525,223 digits, and the Oppenheim intervals, 1.06 to 1.21 times faster at 1,262,612 digits, have no threshold any more (`2^21`, `2^18` and `2^14`).
  - Root chains of other orders, which `auto` never forwarded with `gmpy2` installed, forward while `m · P̄` is at most `2^10` bits, the size up to which Newton's iteration in the kernels keeps up with `gmpy2.iroot`.
  - Over the 396 measurements, the largest loss of `auto` against the faster path is 1.10 (Engel at 2,097,154 bits, the Oppenheim points at 262,144), against 2.97 with the thresholds of 4.1.0 (`refine_root` at a size estimate of 32,768 bits).
  - In `benchmarks/bench_release.py`, `auto` now stays within 1 % of the faster of `rust` and `gmpy2` in all 16 workloads, with the same digests: 210 ms in `algebraic`, and 125 ms in `expansions`, below both (144 and 242 ms), since it pairs the kernels with `gmpy2` (`benchmarks/ab_release.py`, best of 11 rounds). `pi` and `zeta`, which no threshold reaches, read 1.014 and 1.012 there, within the A/A spread of 1.024, and 0.993 and 1.005 over 21 more rounds.
  - **Memory.** The thresholds weigh time only. During a call the kernels hold two to four times as much memory as the `gmpy2` path: at 2,525,223 digits the peak resident set rose by 140 MiB against 39 MiB for Lüroth.
  - `benchmarks/bench_native_expansions.py` gains `--expansions`, `--schemes` and `--kinds`, which restrict its rows, and its docstring lists the commands of the new measurement. `benchmarks/bench_native_algebraic.py` measures square roots up to `2^16`, Newton's iteration up to `2^14` and root isolation up to `2^17`, and prints the table of root isolation once instead of twice.
  - Tests: `tests/test_native_dispatch.py` checks each threshold on both sides, both thresholds of the root chains in both models, and that `auto` forwards at `2^22` bits where there is no threshold.
- **Closing hygiene of 4.1.0 (#427):**
  - `cargo doc` of the workspace runs with `RUSTDOCFLAGS="-D warnings"` in the `rust-native` job of CI. Its only warnings were the two links of the public documentation of `power_residue_batch` to private constants, `POW_SMALL_END` and `RESIDUE_CHUNK`, which became plain names with their values.
  - The benchmarks read the resident set from `VmHWM` and `VmRSS` of `/proc/self/status` (`benchmarks/rss.py`) instead of `ru_maxrss`, which a child started by `subprocess` inherits from the process image before its `exec`: from a parent holding 300 MiB, a child that never held more than 10 MiB read 318,916 KiB in `ru_maxrss` and 10,516 KiB in `VmHWM`. `bench_release.py` (and so `ab_release.py`), `bench_primes_buffer.py`, `profile_luroth_cf.py` and `stress_10m_and_wheel.py` take it, the last with the JSON key `peak_rss_mib` in place of `ru_maxrss_mib`; `bench_ceexp_codec.py` already read `/proc`. On macOS the peak falls back to `ru_maxrss`.
  - The probe of `tests/test_backend_selector.py` keeps the parent's `PYTHONPATH` entries after `src` and the stand-in extension, so the test also passes when `ceexp-core` is reachable only through `PYTHONPATH`.
  - Item (b), the plans board and `BACKLOG_V4_1.md`, is brought up to date by the backlog of 4.2.0 (#453).

### Algorithmic leap (E2: #418)
- **Records of τ_1 and τ_2 by direct enumeration (#428):** `iter_tau_r_records(r)` for `r = 1, 2`, with any `coprime_to`, enumerates the records from the Double-Primorial Theorem instead of searching for them: the records of τ_2 are the products `P_k P_j` of two primorials of the allowed primes, with `0 ≤ j ≤ k` and `P_j < q_{k+1}`, of score `C(k, 2) + j`, and those of τ_1 are the primorials `P_k`. It runs in Python on every backend and returns the same `value`, `score`, `exponents` and `primes` as 4.1.0; other scores, and `record_stream` called directly, keep their paths.
  - The allowed primes come from two tables, each sieved once per process when a call first needs it: the 18 primes below 64 and the 309 primes below 2,048. Past them, the Python sieve of `iter_primes` takes over. The 1,389 records of τ_2 below `10^800` hold at most 290 primes.
  - Against 4.1.0, in fresh processes that alternate both versions over 15 rounds, with the same digests: in `stdlib` the 1,389 records below `10^800` take 4.12 ms against 291.9 ms (71×), and 4.44 ms against 332 ms in the first call of a process (75×); the 581 below `10^300` take 0.92 ms against 33.5 ms (36×), and 1.26 ms against 37.9 ms in a first call (30×); the first record takes 32 µs against 1.95 ms in a first call. With `gmpy2`, which the direct path does not use, these times are the same within 3 %. Under `rust`, which used the record stream of `ceexp-core`, the records below `10^800` take 0.11 times as long (0.10 in a first call), and the first record in a new process 0.62 times.
  - **Memory.** The peak of `tracemalloc` for the 1,389 records below `10^800` falls from 12.5 MB to 2.57 MB (−79 %). Under a cap of 40 MiB on the virtual memory (`RLIMIT_AS`, set after the imports), they come out as a list and through the iterator, where 4.1.0 raises `MemoryError` in both forms.
  - Tests: `tests/test_generators_core.py` compares, with the heap of `iter_multiplicative_records` under the same score, 32 unbounded prefixes of 80 records (`r = 1, 2` and 16 values of `coprime_to`) and 2,844 limits (empty, small, just before, on and just after each of the first 25 records, and up to `10^75`). It checks the records of `r = 1, 2` for the 16 values against a count of divisors over the multiples up to 20,000, the prefixes that cross from one prime table to the next and into the sieve, and that other arguments keep their paths. The 1,389 records below `10^800` keep the digest `ec723371…` of the frozen corpus of #423.

## 4.1.0 (2026-12-21)

### Bounded-memory engine (E1: #347)
- **Radical sieve by windows (#348):**
  - `rad_batch`, behind `rad_window` (`rad_sequence`) and the radicals of `detect_patterns`, sieves a sparse batch one window of at most 65,536 numbers at a time, and only the windows that hold values, instead of a table of 8 bytes per number of the whole span. Besides its radicals, the sieve takes the memory of the windows in progress, one per thread and at most 1 MiB each, and of their bounds, whatever the span; a batch in any order other than increasing first groups its values by window with a counting sort, 12 bytes per value.
  - A batch now takes the sieve with up to 32 numbers per value (`RAD_SIEVE_SPREAD`, 8 in 4.0.0) when its greatest value is at least `2^16` times the mean gap between consecutive values (`RAD_SPREAD_SHIFT`). Smaller values, whose trial division by the primes below 256 leaves no large part to test, factor faster one at a time: past 8 numbers per value, the sieve made batches of 4 to 256 values below `10^6` up to 2.65 times slower. A batch whose greatest value is below `257^2`, which trial division by the primes below 256 factors alone, takes the sieve only from 64 values on (`RAD_SMALL_MIN`): with the trial division below, factoring 4 to 63 such values one at a time measured 2 to 14 times faster than the sieve of 4.0.0, and faster than the new one. The other conditions of 4.0.0 are unchanged.
  - The windows of a sparse batch sieve only up to the cube root of its greatest value. What is left of an odd part is then 1, a prime, the square of a prime or the product of two primes, since three would exceed the value; a square test tells the square apart, with an integer square root that starts from the square root in `f64` and is corrected by exact products. A power of a small prime takes a pass of its own while the power before it has at least 16 multiples in the window; the last pass of each prime divides out its higher powers.
  - A batch of consecutive numbers in increasing order, and a batch in any other order with at most 8 numbers per value, keep the paths of 4.0.0, the radicals of the whole span (the latter its table of 8 bytes per number: grouping its values by window cost it up to 1.7 times more), with the cheaper passes.
  - **One value at a time.** `rad`, and the batches of `rad_batch` that factor one value at a time, multiply the primes that trial division finds instead of collecting them in a vector allocated for every value: a vector is allocated only when the part left by trial division is composite and at least `257^2`, and that part is tested for primality once instead of twice. Trial division, in `rad` and `distinct_prime_factors`, tests each odd prime below 256 with a product by its inverse modulo `2^64` and a comparison, which also give the exact quotient (Granlund and Montgomery, 1994), instead of a division.
  - Kernel time against 4.0.0 on the i5-10300H, as the ratio of the two times, best of 7 rounds in which both builds alternate in a new random order, over 560 shapes of batch from 1 to `2^47`, with the same fingerprints everywhere (geometric means):
    - sparse batches, 9 to 32 numbers apart, that take the sieve: 0.055 from `10^6`, 0.083 from `10^7`, 0.032 from `10^9`, 0.023 from `10^12` and 0.012 from `2^46`, between 0.005 and 0.24 for each batch of at least 16 values;
    - sparse batches whose values factor one at a time: 0.19 to 0.24 below `10^6`, 0.37 to 0.42 from `10^6` on; batches 64 to 256 numbers apart: 0.63;
    - consecutive numbers: 0.45, from 0.04 to 0.96; the radicals of 1 to 2,000,000 take 4.93 ms instead of 7.80 ms;
    - other orders: 0.31 for shuffled batches, 0.46 reversed, 0.44 scrambled, 0.63 for shuffled batches of 400,000 to 4,000,000 values.
    An A/A control, 4.0.0 against itself in the same rounds, spread from 0.71 to 1.51 on a machine loaded by other programs; the 12 batches above 1.01 in that run, measured again over 11 rounds with the build before the last change as a witness, all came out below 1 (0.84 to 0.996).
  - Tests: `tests/rad_sieve_memory.rs` measures the memory of the sieve with a counting allocator (the second `unsafe impl` among the tests of `ceexp_core`, after `engine_allocations.rs`), on a million values 8 and 32 numbers apart from `10^9` and `10^12`, increasing and decreasing; the property of the radicals adds sequences up to 40 numbers apart; the fuzz target `fuzz_rad_sieve` compares the sieve with one factorization per value on batches in every order; unit tests check the inverses of the trial primes and the radical against the distinct prime factors.
  - `benchmarks/calibrate_thresholds.py` gains thresholds that keep their value whatever their scores (*kept*), with the reason in its report, in place of those marked *memory*: `RAD_SIEVE_SPREAD` keeps 32, measured against 4.0.0 on every shape of batch above, while the workload of its step holds 4,096 values from `10^9` alone, where 128 and 256 score 0.80 (`benchmarks/results/calibration_rad_sieve_spread_x86_64.md`). Contract version 10 is unchanged.
- **Continued fractions with shared transforms (#349):**
  - `certify_rec_cf`, behind every certified continued fraction (`certify_decimal_maps` among them), applies the matrix of each block of its half-gcd to the lower endpoint, to the difference of the endpoints and, inside the recursion, to the two columns of the product of the matrices before it, all in one call (`Int::mat2_images`). The four entries are transformed once per prime for all those vectors, and each block of a vector takes two forward transforms and two backward ones per prime, where its four products took twelve: in 4.0.0 each product went by blocks of the length of the entries, and transformed its entry again in each block.
  - The points of a block combine as `(m0 x + m1 y, m2 x + m3 y)`, with the signs of the entries and of the vector folded in. Each coefficient, a sum of two products of either sign below `2^154` in magnitude, is rebuilt by Garner's method with `2^155` added to its residues, as a natural number below `2^156`. The blocks add up as natural numbers; at the end the bias of every coefficient of every block is taken away, and the final borrow gives the sign.
  - Entries and vectors take the shared transforms from 512 limbs on (`CEEXP_TUNE_NTT_MAT2`, a new threshold of `benchmarks/calibrate_thresholds.py`, with the group `cf` of the example `calibrate`: over random fractions of 512 to 12,288 limbs, in 7 rounds of alternation on the i5-10300H, 256 and 512 scored 1.000, 128 1.028 and 2,048 1.041, `benchmarks/results/calibration_ntt_mat2_x86_64.md`); below, the four products of 4.0.0. For entries of `a` limbs, the transforms take between `2a` and four times as many points, the power of 2 whose cost, counted as `N log N` per transform, is least over the vectors of the call.
  - **Memory.** The shared transforms take a scratch of 25 limbs per point for the length of one call: for each prime its table, the four entries and a block of the two components, then Garner's method and the two results of a block. A product by transforms takes 9. The points stay below `4 max(a, l)` for a longest vector of `l` limbs, so the scratch stays below `100 max(a, l) + 4` limbs. At `10^6` digits the first matrix takes `2^15` points, 6.25 MiB, no longer held when the certifier reaches its peak: the peak heap of `certify_rec_cf` grows by 0.3 % to 1.6 %, 0.07 MiB at `10^5` digits, 0.69 MiB at `10^6` and 1.19 MiB at `3·10^6`.
  - Kernel time against 4.0.0 on the i5-10300H, best of 11 rounds in which both builds alternate in a new random order, with the same fingerprints everywhere (4.0.0 against itself in the same rounds: 0.967 to 1.006):
    - `10^6` digits of the Copeland–Erdős constant: 740 ms → 507 ms (0.684, 1.46×);
    - `10^5` digits: 34.4 ms → 31.4 ms (0.914); an interval `10^(d/2)` times wider, 0.910; random digits, 0.929;
    - `10^4` and `3·10^4` digits, whose matrices stay below the threshold: 0.987 and 0.982 (A/A 0.989 and 0.985);
    - over 5 rounds, `3·10^5` digits 0.76 to 0.86 and random digits at `10^6` 0.67; in one run, `3·10^6` digits 2.99 s → 1.96 s.
- **Modular powers with NEON on aarch64 (#350):**
  - `powmod_batch` of `ceexp_asm` has a NEON version on aarch64, `aarch64-neon`, in the table of level `baseline`. It is behind the power residues of `power_residue_batch` from `2^16` on.
  - It ports the x86_64 version with AVX2 and FMA to sixteen `v` registers of two lanes, 32 moduli side by side. A group of 32 takes it when every modulus is below `2^50` and so is its product by the residue of the base. Other groups, and the last lanes, take the scalar version.
  - Each bit of the exponent takes the power `r` to `a r - q n`:
    - `a = r f`, with `f` the residue of the base or 1;
    - `q` is the integer nearest to `fl(h n')`, rounded by `frintn`;
    - both `fmls` are exact, so the powers stay in `(-n, n)` and are brought into `[0, n)` once, at the end.
  - FPCR is set to round to nearest only when the caller's is not 0 already, since writes of FPCR can drain the pipeline. FPSR is written back only when the run changed its flags.
  - Kernel time against the scalar version on the `ubuntu-24.04-arm` runner, measured on two of its CPUs (Neoverse-V3 and Neoverse-N2, `benchmarks/results/powmod_neon_aarch64.md`). The lanes are those that `power_residue_batch` makes: consecutive `n`, with their odd parts as moduli. Best of 11 rounds in alternation, run twice per measurement, every result checked against the scalar version (the scalar version against itself: 0.999 to 1.001):
    - base 2: 3.95× to 4.18× faster on the V3, 3.96× to 4.07× on the N2;
    - base 10: 1.75× to 1.81× faster on the V3, 1.89× to 2.05× on the N2;
    - base 10 from `n = 2^47`, where every group takes the scalar version: 0.996 to 0.997 of the scalar speed. That is below the noise threshold (1 %), and only for positions beyond practical lengths.
  - New example `powmod_bench` of `ceexp_asm`: it times `powmod_batch` at each level that the CPU has against the scalar version, in alternation.
  - The edge test of `tests/parity.rs` also covers the bound `2^50 / b` of the NEON version.
- **Modular powers on AVX-512 IFMA, timed (#350):**
  - The AVX-512 IFMA version of `powmod_batch` (`x86_64-ifma`, #306) is removed. On processors with IFMA, level `avx512` takes the version with AVX2 and FMA, as level `avx2` does; `mul_basecase` keeps its IFMA version.
  - That version had run only under Intel SDE, which gives no times. Five of eight jobs on GitHub's `ubuntu-latest` runners got a processor with IFMA (Xeon 6975P-C, Xeon Platinum 8573C twice, EPYC 9V45 and EPYC 9V74). On each, `powmod_bench` timed both versions on the lanes of `power_residue_batch`, best of 11 rounds in alternation, run twice (`benchmarks/results/powmod_ifma_x86_64.md`):
    - the IFMA version took 2.22 to 4.61 times as long as the FMA version, at every position from `2^20` to `2^48`;
    - 2.22 to 3.15 times as long for the base 2, 3.36 to 4.61 for the base 10;
    - the scalar version against itself gave 0.980 to 1.011.
  - Two tests of `tests/parity.rs` aimed at its groups of eight below `2^52` go with it, `powmod_batch_agrees_below_2_52` and `powmod_batch_agrees_at_the_edges`; the tests of the FMA and NEON versions stay.
- **Products with AVX-512 IFMA from 64 limbs (#350):**
  - `mul_basecase` at level `avx512` takes its IFMA version for two operands of 64 to 128 limbs, instead of 32 to 128. Shorter products take the rows of `adx`, as at level `avx2`.
  - The same five runners with IFMA ran `limb_bench` once (`benchmarks/results/powmod_ifma_x86_64.md`). Against the rows of `adx`, the IFMA version took:
    - 1.17 to 1.42 times as long at 32 limbs, on all five;
    - 1.06 times as long on the EPYC 9V74 at 48 limbs, and 0.89 to 0.94 times on the other four;
    - 0.48 to 0.89 times as long from 64 limbs on, on all five.

    Levels `adx` and `avx2`, which run the same version, agreed within 0.997 to 1.004 from 24 limbs on.
  - The tests of `tests/parity.rs` cover the new edge: every product up to 72 limbs in a debug build (40 before), and the extreme products at 63, 65 and 129 limbs.

### Zero-copy Python boundary (E2: #351)
- **Primes as a buffer (#352):**
  - New `ceexp.primes_up_to_buffer(limit)`, the primes of `primes_up_to` as a read-only `memoryview` of format `"Q"`: 8 bytes per prime and no `int` per prime. `primes_up_to` itself is unchanged.
  - With `ceexp-core` the view is over a `bytearray` that the Rust sieve fills with no copy (contract version 11, `primes_up_to_bytes`; `sieve::primes_up_to_ne_bytes` in `ceexp_core`). Without it, the pure-Python sieve fills an `array("Q")` without building a list.
  - Up to `10^8` on the i5-10300H, best of 5 rounds in alternation, each call in a fresh process, run twice: 0.0387 s against 0.1615 s for `primes_up_to` (4.17× faster), and a peak growth of 52.4 MiB against 264.6 MiB (5.05× lower). On the pure-Python path, up to `10^7`: 1.63× faster, with a 2.39× lower peak (`benchmarks/results/primes_buffer_x86_64.md`, `benchmarks/bench_primes_buffer.py`).
- **Decimal text of certificate terms (#353):**
  - `_compute_terms_sha256`, the digest `terms_sha256` of every certificate, now hashes a text that the Rust bridge writes (contract version 12, `terms_ascii`; `digits::push_decimal_i64` in `ceexp_core`), with no Python string per term.
  - SHA-256 stays on `hashlib` (ADR-0012, decision 11), and the digest is the same on every backend.
  - Which part writes each term:
    - terms of up to 2,100 bits (633 digits) past `i64`: Python's `str`;
    - larger ones: the integer engine;
    - with gmpy2 under the `auto` backend, those past 4,096 bits: GMP, through `_canonical_int_str`.
  - Each term is read as the one before it was, so a run of large terms costs no Python exception.
  - The terms of the continued fraction of the Copeland–Erdős constant, best of 11 rounds in alternation, run twice:
    - at `10^5` digits: 2.05 ms against 12.89 ms (6.28× faster);
    - at `10^6` digits: 20.2 ms against 129.5 ms (6.41×).
  - Other expansions at `10^5` digits: Lüroth 6.39×, greedy Egyptian 5.89×, and Engel and Pierce 1.02× to 1.03×. With gmpy2, `auto` matches or beats the join of 4.0.0 on every size of term (`benchmarks/results/terms_sha256_x86_64.md`, `benchmarks/bench_terms_sha256.py`).
  - `copeland_erdos_digits` keeps the time of 4.0.0. Its digit writer, `push_decimal_ascii`, now carries `#[inline(always)]`. With `push_decimal_i64` as a second caller, `#[inline]` had stopped bringing it into the loop over the primes of `copeland_erdos_ascii`, and `copeland_erdos_digits(2_000_000)` with `ceexp-core` took 6 % longer, in four runs. With the fix, best of 11 rounds in alternation, it takes 0.985 of the time of 4.0.0 (A/A 0.997), and 0.988 with gmpy2 as well (`benchmarks/results/gates_v4.1_e1_e2_x86_64.md`, §4.4).
- **`Int <-> PyLong` boundary evaluation (#354):**
  - Measured the multi-word `Int <-> PyLong` crossing (`BigInt::extract` and `BigInt::into_pyobject`) under `abi3-py311` across `pi_interval` (100k–2M digits: 0.10 %–0.18 %), `zeta_interval(3)` (1k–5k digits end-to-end: 0.0005 %–0.011 %; isolated 4-integer endpoints at 1M digits: 1.32 ms), and `certify_rec_cf` inputs (0.156 ms / 0.38 % at 100k digits, 1.403 ms / 0.20 % at 1M digits via direct PyO3 instrumentation in `benchmarks/bench_pylong_crossing.py --probe-only`, valid A/A controls).
  - Because multi-word `Int <-> PyLong` conversion stays well below 1 % on every workload and `_PyLong_AsByteArray` / `_PyLong_FromByteArray` are outside `abi3-py311`, `rust/ceexp_py/src/lib.rs` keeps its stable `abi3-py311` conversion path unchanged (`benchmarks/results/evaluation_pylong_crossing_x86_64.md`, `benchmarks/bench_pylong_crossing.py`).

### Binary certificate container (E3: #355)
- **Hybrid binary entropic `.ceexp` v3 container (#356, [ADR-0014](docs/adrs/0014-contenedor-binario-entropico-ceexp-v3.md)):**
  - Added `ceexp.to_ceexp(cert, *, codec=None)`, `ceexp.from_ceexp(payload)`, `ExpansionCertificate.to_ceexp()`, `ExpansionCertificate.from_ceexp()`, `BINARY_SCHEMA_VERSION = 3`, and `CEEXP_CODECS` (`"elias_gamma_luroth"`, `"elias_gamma_cf"`, `"varlen_zigzag"`), plus a matching `#![forbid(unsafe_code)]` Rust codec module (`rust/ceexp_core/src/codec.rs`).
  - Preserves exact round-trip equality and bit-identical `terms_sha256` / `interval_sha256` with JSON `schema_version = 2` across all backends. The interval (`digits`, `base_digits`, `lo_num`, `hi_num`, `den`) travels in a binary interval section after the JSON header, 19 decimal digits in 8 bytes, with only the digits written when they generate the endpoints (G-E3, below).
  - Measured compression on 5,000-digit Copeland–Erdős certificates: **2.90 bits/term** (Lüroth, **5.84×** body / **6.93×** full container vs. compact JSON; **14.11×** / **13.10×** vs. 2-space indented JSON) and **3.51 bits/term** (CF, **4.91×** body / **6.50×** full container vs. compact JSON; **11.75×** / **11.62×** vs. indented JSON). Updated the B3.1 DoD in `docs/plans/BACKLOG_V4_1.md` to reflect the theoretical entropy ceiling (~5.75× for Lüroth vs. compact JSON).
- **Checkpointed `.ceexp` v3 Merkle integrity and `CeexpReader` (#357):**
  - Extended `to_ceexp(cert, *, block_size=...)` to partition payloads into independently encoded blocks with position-bound leaf digests (`start_index`, `term_count`, `min_term`, `max_term`, payload bytes) and a domain-separated `merkle_root_sha256`.
  - Added `ceexp.CeexpReader`, `ceexp.verify_ceexp_block`, and `ceexp.BlockVerification`, with optional external Merkle-root pinning (`expected_merkle_root`) across `CeexpReader`, `verify_ceexp_block`, and `from_ceexp` to reject self-consistent forged containers, plus a 12-bit prefix table Elias-gamma decoder (`_decode_elias_gamma_stream`).
  - On a 10,000,000-term Copeland–Erdős CF certificate (8.84 MB since G-E3, 14.9 MB before), all 384 random-access block verifications (64 per route in each of three runs on `stdlib`) completed below 50 ms at `block_size = 50,000` (`p50 = 12.91–13.47 ms` reused / `14.50–14.89 ms` one-shot, `p95 = 14.91–25.22 ms` / `15.54–25.90 ms`, max `29.39 ms`). At `block_size = 100,000` the p50 was `25.90–28.46 ms` / `26.60–29.85 ms`, and the slowest queries reached `54.83 ms` on a machine under load (load average 4 on 4 cores; `74.83 ms` in the same runs with the layout before G-E3). In the final run at rest of 4.1.0, three runs per backend, the slowest query took `40.6 ms` on `stdlib` (one-shot at `block_size = 100,000`; `29.5 ms` on an open reader) and `7.0 ms` on `rust`, which decodes the blocks with the native codecs of Part 2 below ([report](benchmarks/results/release_4.1.0_vs_4.0.0.md)).
- **Container integrity for phase gate G-E3 (#355, [ADR-0014](docs/adrs/0014-contenedor-binario-entropico-ceexp-v3.md) amended):**
  - Every reader checks a domain-separated SHA-256 of the envelope (magic, header, section lengths and the SHA-256 of the interval section) before it parses the header, which covers the provenance fields `ceexp_version` and `engine` and the checkpoint index. `from_ceexp` used to accept 527 of the 4,536 single-bit flips of a 40-digit Lüroth container, all in the header: 71 changed `ceexp_version` or `engine`, and 456 the name of a key whose field then took its default value.
  - `digits`, `base_digits`, `lo_num`, `hi_num` and `den` move from the JSON header to a binary interval section with its own SHA-256, in place of `interval_encoding`: digits in groups of 8 bytes (19 in base 10, 40 in base 3), each group below `b^k` so that no padding bit goes unchecked, canonical LEB128 counts and endpoints, no trailing byte, and the endpoints left out when the digits generate them. The header keeps exactly its thirteen fields, plus `checkpoints`, whose object and block entries also have fixed keys; it takes about 0.4 KB plus 0.19 KB per checkpoint block, 37.6 KB instead of 10.54 MB on the 10,000,000-term CF certificate.
  - `CeexpReader` and `verify_ceexp_block` never read the interval section. In three alternated runs against `qa` on the same 10,000,000-term certificate (`stdlib`, i5-10300H), opening a reader took 1.18–1.22 ms instead of 16.98–17.73 ms (1.40–1.43 ms in the final run at rest of 4.1.0, once readers also rejected duplicate header keys), and a one-shot `verify_ceexp_block` 14.50–14.89 ms at p50 instead of 34.96–36.05 ms (`block_size = 50,000`; 26.60–29.85 ms instead of 39.94–40.68 ms at 100,000). `from_ceexp` of the whole certificate took 5.70–6.17 s instead of 5.51–5.98 s: the 10.5 million digits take about 100 ms to read from the section and 180 ms to write, against 10 ms and 20 ms as JSON text.
  - `to_ceexp` raises `ValueError` for endpoints that are not canonical decimal integer strings. Containers in the previous layout, written by `qa` since #386 and by no release, no longer decode.
  - Tests: each bit of ten containers is flipped in turn (the three codecs, flat and checkpointed bodies, every layout of the interval section, negative, empty and multi-limb terms). `from_ceexp` rejects every flip; `CeexpReader` and `verify_ceexp_block` reject it or fail a block, except in the interval section, where the blocks they return stay as they were. Non-canonical interval sections behind valid digests (padding bits in full and last groups, in base 10 and in base 3, reserved flags, non-canonical counts and endpoints, trailing bytes) and missing or unknown keys at every level of the header are rejected, and each of these checks, disabled on its own, fails a test.
  - **Independent verifier (`scripts/verify_ceexp.py`).** Checks `.ceexp` v3 containers and JSON certificates with the Python standard library alone, without importing `ceexp`, on Python 3.11 or later with nothing installed: every check of `from_ceexp` or `ExpansionCertificate.from_json`, then those of `verify_certificate(cert, recompute=False)`. `python3 scripts/verify_ceexp.py FILE...` exits with status 0 only if every file verifies; `--expected-merkle-root HEX` pins a root obtained from a trusted channel, and `--json` prints each certificate as `to_json()` writes it, which turns a container back into its JSON certificate. It does not certify the terms again from the interval, which `verify_certificate` does with `recompute=True`. On the 10,000,000-term CF certificate, a run of the script took 6.06–6.21 s on the flat container and 6.39–6.60 s at `block_size = 50,000`, with a peak of 261 MB, against 5.18–5.28 s and 5.42–5.48 s, and 331–341 MB, for a process that reads the same container with `from_ceexp` (three alternated runs, `stdlib`, i5-10300H, load average 3 on 4 cores).
  - `tests/test_verify_ceexp.py` crosses it with `ceexp` on every CI job (the three backends, Python 3.11 to 3.14, Linux, macOS and Windows): both must accept the same files, read the same certificates and report the same status on a corpus covering the three codecs and every layout of the interval section at five block sizes, every single-bit flip of twelve containers, 3,000 random changes to containers sealed again with their digests recomputed, 3,000 random changes to JSON certificates, inputs that each break one rule of the format, and the JSON certificates written by `ceexp` 4.0.0 (`tests/fixtures/certificates_v4_0_0.json`), which both still read and write byte for byte. The script runs under `python -I` with every import of `ceexp` blocked. Of 76 copies of the script with one check removed or changed, the tests fail 71; in the other 5, a later check rejects the same inputs.
  - Specifying the format for the verifier closed two gaps in the readers: `from_ceexp`, `CeexpReader` and `verify_ceexp_block` reject a header with a duplicate key, which `json.loads` resolved by keeping the last one, and a block whose `min_term` or `max_term` is not a canonical decimal string; they parsed both with `int()`, which accepts `+5`, `5_0` and non-ASCII digits. The check of duplicate keys takes a Python call per object of the header: the 37.6 KB header of the 10,000,000-term certificate at `block_size = 50,000` parses in 0.39 ms instead of 0.28 ms, out of about 1.2 ms to open a `CeexpReader`. A header nested deeper than the JSON parser goes raises `ValueError` instead of `RecursionError`. ADR-0014 now states the checkpoint rules (partition, contiguity, per-block encoding with the first term of every `elias_gamma_cf` block in ZigZag form, digests and Merkle tree) and the rules of the header JSON.
- **Native codecs of `.ceexp` v3 bodies, contract version 13 (#356, Part 2):**
  - `ceexp-core` adds `encode_ceexp_terms` and `decode_ceexp_terms`, over `ceexp_core::codec`. `to_ceexp`, `from_ceexp`, `CeexpReader` and `verify_ceexp_block` use them on the `auto` and `rust` backends, for every body and block, with no size threshold. They write and read the bytes and terms of the pure-Python codecs, which stay the reference: they run whenever the bridge refuses (a term that is not exactly an `int`, a malformed body, an unknown codec), with their own exceptions and messages.
  - `ceexp_core::codec` gains `TermEncoder` and `TermDecoder`, which encode one term at a time and decode a run of terms at a time; `encode_terms` and `decode_terms` now run on them. The bridge keeps no `Vec<Int>` of the terms: it encodes each term as it reads it from the tuple or list, and decodes 65,536 terms at a time with the GIL released, at most 2 MiB of `Int`, before it appends them to its list.
  - The bridge interns the name `to_bytes` and the byte order in the conversion of an `int` past `i64` (`large_int`), which every such term crosses on its way into the engine, in every kernel. Nearly every term of the `varlen_zigzag` bodies of Engel and Pierce expansions crosses it: without the interning the bridge encoded them at 0.93× to 1.04× the speed of the Python codec, with it at 1.10× to 1.31×.
  - At 10,000,000 continued-fraction terms (i5-10300H), against the Rust backend of `qa`, which ran the codecs in Python: `to_ceexp` is 2.73× faster (2.48 → 0.91 s), `from_ceexp` 1.98× (3.93 → 1.98 s), and `CeexpReader.verify_block` 4.0× on blocks of 100,000 terms (23.5 → 5.9 ms at the median). The codecs alone are 5.0–5.6× faster for encoding and 6.8–6.9× for decoding on continued fractions, 3.8–4.0× and 5.4–5.5× on Lüroth expansions, and 1.02–1.34× and 1.09–1.67× on `varlen_zigzag` ([report](benchmarks/results/ceexp_codec_x86_64.md), `benchmarks/bench_ceexp_codec.py`).
  - Memory at 10,000,000 terms: encoding through the bridge raises the peak resident set by 2.7 MiB, against 76 MiB in Python, which lists the values first. Decoding is dominated on both sides by the list of terms it returns (91 MiB through the bridge, 95 MiB in Python). `_select_ceexp_codec` read the continued-fraction terms through `terms[1:]`, a copy of the tuple (76 MiB). It now reads them through `itertools.islice`, and the peak of `to_ceexp` with the bridge falls from 76 to 43 MiB.
  - Tests: the bytes and terms of both sides on the three codecs (empty bodies, terms on both sides of the `i64` limit and of the 15- and 16-byte lengths, a term past `10**5000`, bodies of more than one run of the decoder), the exceptions and messages of refused terms and malformed bodies, the terms that fall back to the Python encoder, and Hypothesis properties in `tests/test_native_kernels.py`. Differential fuzzing in `tests/test_differential_fuzz.py` encodes drawn terms and decodes bodies with a bit flipped, bytes cut or a term count off by one, and arbitrary bytes. `tests/test_native_dispatch.py` checks that `to_ceexp`, `from_ceexp` and `CeexpReader` call the codecs once per body or block, and fall back to Python when they refuse. `NATIVE_CONTRACT` is now 13.

### Ball arithmetic (E4: #358)
- **Outward-rounded `Ball` & `Mag` arithmetic engine in `ceexp_core` (#359, Part 1):**
  - Added `ceexp_core::ball` (`#![forbid(unsafe_code)]`, zero external crates, zero `f64`, `wasm32`-clean) implementing 30-bit outward-rounded error bounds (`Mag`) and arbitrary-precision midpoint-radius balls (`Ball`: `add`, `sub`, `mul`, `sqr`, `div`, `sqrt`, `pow_u64`, `round`, `abs_lower_mag`, exact `BinInterval`/`ExactInterval`/`Rational` conversions).
  - Verified exact rational containment across `Mag` rounding bounds, near-zero families $[2^{-j}, 2 + 2^{-j}]$, property tests (`rust/ceexp_core/tests/properties.rs`), and added `ball` to the CI `miri` test filter.
  - Measured `~1.96×–2.03×` speedup over `BinInterval` on valid A/A rows for multiplication and division at 10k–1M bits (meeting the `≈2×` lower edge of the B4.1 speed target; `rust/ceexp_core/examples/bench_ball_vs_bin_interval.rs`, `benchmarks/results/ball_vs_bin_interval_x86_64.md`). Persistent operand storage is halved (`−50.0 %`); isolated-operation peak heap savings (`8.8 %–36.3 %`, measured separately with a `GlobalAlloc` peak harness) are bounded by shared NTT/division scratch buffers; Phase 2 measures sequences of operations (below).
- **Memory of `Ball` sequences (#359, Part 2):**
  - `rust/ceexp_core/tests/ball_memory.rs` keeps the bytes in use, and their peak, with a global allocator that hands every call to the system allocator (the third such test binary of `ceexp_core`). It runs the same sequences of products and quotients on `Ball` and on `BinInterval`, from the enclosures of $\pi$ and $e$ at 10k, 100k and 1M bits: tables that keep their 8 or 64 values, and chains of 64 operations that keep only the last one.
  - What a sequence keeps takes 48.9 %–50.0 % less memory on `Ball`. The peak of a table of 64 values is 43.7 %–48.5 % lower (24.4 %–42.9 % for 8 values), since the scratch of one operation (2.2–2.6 MiB at 1M bits) is the same for both representations. The peak of a chain, mostly that scratch, is 12.1 %–38.0 % lower. The B4.1 RAM target (`~50 %`) is therefore met for stored values and approached by the peak of tables, but not by one operation or a chain, whose scratch belongs to the integer engine (`benchmarks/results/ball_vs_bin_interval_x86_64.md`).
  - The test asserts, on every CI job that runs `cargo test -p ceexp_core --release`, that a `Ball` sequence keeps at most 52 % of the bytes, never needs more scratch, and that a table of 64 values peaks at no more than 60 %. The counts are the same with 1 to 16 threads in the pool, and without the `parallel` feature they differ by 2 KB at most.
- **Certified elementary functions on `Ball` (#360, Part 1):**
  - Added `Ball::pi`, `Ball::e`, `Ball::ln2`, `Ball::exp`, `Ball::ln` (fast 30-bit midpoint filter with adaptive-precision monotonic endpoint fallback near zero), `Ball::atan`, `Ball::sin_cos`, `Ball::sin`, and `Ball::cos` in `ceexp_core::ball`, backed by unit mutation tests, domain/branch-boundary checks, and `proptest` enclosure properties.
  - Phase 2 architectural decision recorded: Phase 2 of #360, moved to 4.2.0, will implement native `Ball`-based transcendental kernels (rather than wrapping v4.0 `BinInterval` kernels) and expose them via the PyO3 bridge for `NLPReal.digits` at $10^4$ and $10^5$ digits.
- **Certified integration & Kronecker-QMC spike (#361, Part 1):**
  - Added `ceexp_core::ball::certified_neg_log10_tenths` (pure-integer outward-certified decimal exponent bound, tested in CI `cargo test` on tenth boundaries and the $T = 3, 4$ `tanh-sinh` continuous tail integrals) and the deterministic multi-threaded 1D `tanh-sinh` `Ball` spike (`rust/ceexp_core/examples/bench_quadrature_spike.rs`, exploratory `~3.1×–3.9×` range across repeated runs on 8 logical threads with bit-identical reduction and A/A control).
  - Added the deterministic QMC spike (`benchmarks/bench_qmc_rootchains.py`, `tests/test_qmc_spike.py`, `benchmarks/results/spike_certified_integration_x86_64.md`) evaluating the classical Kronecker sequence $\{k \sqrt{p_j}\}$ (Weyl–Besicovitch equidistribution) via Paper 9's exact integer root remainder-and-carry quantization ($b = 1$) with `math.fsum` and an independent exact `Fraction` oracle (max diff `6.319e-17`). Phase 2 measures both directions against established tools and decides their graduation (below).
- **Integration harness and graduation decision (#361, Part 2; phase gate G-E4):**
  - Added `benchmarks/bench_integration_harness.py`. Its `quad` part times the four integrals of the `tanh-sinh` spike at 128 and 256 bits with mpmath (`tanh-sinh`), Arb (python-flint `acb.integral`, rigorous) and SciPy (`quad`, float64). Its `qmc` part runs the six integrand families of Genz (1984), in dimensions 2 to 32 with 2^10 to 2^16 points, through the Kronecker sequence quantized by root remainder-and-carry chains (deterministic and randomly shifted), Halton (unscrambled and scrambled), scrambled Sobol' and Monte Carlo. `tests/test_integration_harness.py` checks the exact integrals against a tensor Gauss–Legendre rule and, for the corner peak, inclusion–exclusion (with mpmath), as well as the Kronecker points and the vectorized integrands (with numpy).
  - **`tanh-sinh` on `Ball`.** At 256 bits, Arb returns 75.2–75.6 certified digits in 73–257 µs on the analytic integrals. The spike returns 34.9–38.2 digits, not certified, in 18.6–24.5 ms on one thread and 5.0–6.4 ms on eight. On the endpoint singularities, Arb needs a manual split (then 74.3 certified digits in 20–31 ms), mpmath reaches 40.2 digits on $1/\sqrt{x}$, and the spike 19.0, limited by its cutoff and by nodes computed as $(1 + \tanh u)/2$.
  - **Kronecker QMC.** Scrambled Sobol' has the lowest error in 91 of the 120 cells. The Kronecker error is a median 9.2 times that of scrambled Sobol' (11.5 times over random shifts), and below Monte Carlo in 110 cells. Root chains take 52–75 times as long to generate as the same points in float64, which differ from them by at most 1.2e-10 at 65,536 points.
  - **Decision.** Neither direction graduates to a public API in 4.1.0; both stay spikes. The spike's quadrature has no certified discretization bound, which would need complex `Ball` arithmetic. The Kronecker sequence shows no advantage and carries no error bound. The report records what graduation would need (`benchmarks/results/spike_certified_integration_x86_64.md` §3, full grid in `spike_integration_genz_grid_x86_64.md`).

### Research campaign and release preparation (E5: #362)
- **Exact-rational two-phase FDR sieve and Campaign §6 fast-verifier consolidation (#363, Part 1):**
  - Added `scripts/fdr_sieve.py` (exact `Fraction` Benjamini–Hochberg FDR + Bonferroni holdout separation across `PROVED_THEOREM`, `CONFIRMED_SIGNAL`, `PENDING_HOLDOUT`, and `STATISTICAL_NOISE` with deterministic SHA-256 verification against serialized verdicts and external hypothesis registries).
  - Added `scripts/consolidate_campaign_s6.py` (with `--check` staleness guard verified in CI), regenerating `docs/auditorias/campaign_s6_certificate.json` and `docs/auditorias/campaign_s6_report.md` bit-identically across `stdlib` and `rust`, and wired both scripts into the CI `ruff` lint target. Phase 2 of #363, the full partitioned $10^{10}+$ semiprime census, moved to 4.2.0.
- **Papers 18–21 deterministic verifier bundle and OEIS package tracking (#364, Part 1):**
  - Added `scripts/consolidate_papers_18_21_bundle.py` (with `--check` staleness guard and CI `ruff` coverage), generating `docs/auditorias/papers_18_21_bundle_certificate.json` and `docs/auditorias/papers_18_21_bundle_report.md` with timing-masked deterministic SHA-256 digests (`bundle_sha256` and `manifest_sha256`) and synchronized `docs/oeis/README.md` tracking (`A403095` approved, `A403818` allocated/proposed with 500 locally reproduced terms). Phase 2 of #364, the full $10^9$ sweeps (§7–§8), moved to 4.2.0.
- **Standalone `ceexp-bigint` extraction policy (#365, Part 1, [ADR-0015](docs/adrs/0015-extraccion-crate-ceexp-bigint-y-versionado.md)):**
  - Authored and accepted `ADR-0015` (`Accepted`, `2026-12-20`) specifying the self-contained extraction of `ceexp_core::bigint` (integrating the internal `asm` kernels behind the `asm` feature so no unpublished `publish = false` crate dependency blocks `cargo publish`, amending [ADR-0012](docs/adrs/0012-crate-ceexp-asm-dispatch-runtime.md) Decision 1), explicit `MIT OR Apache-2.0` dual licensing with bundled license texts, independent `crates.io` SemVer vs. coupled `ceexp`/`ceexp-core` PyPI versioning, and the Phase 2 extraction & verification sequence; synchronized `docs/adrs/README.md`, annotated `ADR-0012`, and updated `AGENTS.md §2.1` accordingly.
- **Extraction of the integer engine to the crate `ceexp-bigint` (#365, Part 2, [ADR-0015](docs/adrs/0015-extraccion-crate-ceexp-bigint-y-versionado.md) amended):**
  - `ceexp_core::bigint` (the engine of ADR-0011) and the crate `ceexp_asm` (the limb kernels of ADR-0012) become one crate, `rust/ceexp_bigint`: package `ceexp-bigint` 0.1.0, `MIT OR Apache-2.0` with both license texts, no dependency, with the limb kernels in its internal module `asm` behind the default feature `asm`. It forbids unsafe code without that feature and on targets other than x86_64 and aarch64; elsewhere it denies it outside `asm::arch` and `asm::dispatch`. `ceexp_core` keeps `#![forbid(unsafe_code)]` and re-exports the crate as `ceexp_core::bigint`, so no path of `ceexp_core`, `ceexp_py` or the fuzz targets changes. The crate is packaged for crates.io and built from its package (`cargo publish --dry-run`, a new step of the CI job `rust-native`), but not published.
  - **Threads.** The engine has no thread pool of its own: a host lends it one at run time, once per process, through `ceexp_bigint::threads::set_parallelism` (a trait object kept in a `OnceLock`; a join allocates nothing). `ceexp_core::threads::lend_to_engine()` lends it the `rayon` pool of `ceexp_core`. The bindings call it when Python imports `ceexp_core._native`, and so do the examples that time the engine and the fuzz targets. The three primes of the long transforms and the products of the fraction joins run on that pool as before, and the crossover table between Toom-3 and the transforms still follows its width. A Rust program that uses `ceexp_core` without the call gets the same values, on the calling thread.
  - **Refusals and thresholds.** The engine refuses with `ceexp_bigint::Error` (`Alloc`, `TooLarge`), which `ceexp_core` maps one for one onto `KernelError`, so the bindings raise `MemoryError` as before. The thresholds (`tune`, `CEEXP_TUNE_*`) move with the engine, unchanged, and `benchmarks/calibrate_thresholds.py` checks their bounds with the unit tests of both crates.
  - **Tests.** `rust/ceexp_bigint/tests/threads.rs` lends a pool of scoped threads of width 4, and checks long products, squares and fraction joins on it against the schoolbook product. The unit test of `ntt::faster` checks both crossover tables at fixed widths, and the unit tests of the hook (order of the values, panics, a pool that skips a closure) join the Miri job. The examples of the crate's README run as doctests. The CI also lints `ceexp-bigint` for `wasm32-unknown-unknown` with its default features. Three doc links of the scalar mirror to private items (`eight_digits`, `pow_lanes`, `WINDOW`) became plain code, so that `cargo doc` of the crate passes with `-D warnings`. The limit of the Miri job rises from 30 to 45 minutes: the job took 14 to 30 minutes on its last 29 runs, and was cancelled at 30 on #407.
  - **Parity (A5.2).** Against `qa` at `70b82a0`, on an i5-10300H at rest, 11 rounds with an A/A control:
    - The telemetry of the engine and of the eight kernels gives the same fingerprints at its 40 points, with an A/A spread of 0.954 to 1.038.
    - The 16 public calls give one SHA-256 each across the trees and their four configurations, and no memory peak moves by 1 % (A/A 0.993 to 1.005).
    - The points above 1.01 fall back at the median, among them `mul` at 10^6 digits (1.101 at the best, 0.901 at the median). The exception is `from_dec` at 1,000 digits, 1.022 in two runs (0.917 µs against 0.897 µs; 1.006 at 10,000 digits), although its parser compiles to the same calls in both builds; the final run at rest of 4.1.0 measures it again.
    - `fraction_join`, `fraction_sum_words` and `add_mul_limbs`, which `ceexp_core` calls in its loops across the new crate boundary, are `#[inline]`.

### Release (E5: #362)
- **Version 4.1.0** for `ceexp` and `ceexp-core`, which keep sharing their number: `ceexp.__version__`, the workspace of `rust/Cargo.toml` and its three lock files, `CITATION.cff`, `README.md` and `docs/api.md`; the extra `ceexp[rust]` requires `ceexp-core~=4.1.0`. The contract is at version 13, and JSON `schema_version = 2` stays as in 4.0.0.
- **`ceexp-bigint` 0.1.0**, versioned on its own ([ADR-0015](docs/adrs/0015-extraccion-crate-ceexp-bigint-y-versionado.md)): `ceexp_core` 4.1.0 builds on it.
- **Release against 4.0.0** ([`release_4.1.0_vs_4.0.0.md`](benchmarks/results/release_4.1.0_vs_4.0.0.md)), in a final run at rest (protocol A5.2, 11 rounds with an A/A control, Intel Core i5-10300H):
  - each of the 16 public calls returns one SHA-256 under the four configurations of both releases, and the 40 points of `telemetry.rs` keep their fingerprints;
  - the public calls take from 0.831 (`expansions` with `ceexp-core`) to 1.008 of their 4.0.0 time, except `records`, at 1.023 to 1.033 in three configurations; peaks are at most 0.32 MiB higher, mostly from the import of the larger package;
  - in `telemetry.rs` (A/A 0.985–1.025), the two points left open by #400 settle: `isqrt` at 10^5 digits at 1.000 and `mul` at 10^6 at 0.994. Three points stay above 1.01 at both the best and the median: `from_dec` at 1,000 digits (1.012 and 1.019, 11 ns per call), `zeta_em_cold` (1.010 and 1.027) and `pi_interval` (1.013 and 1.014);
  - B3.2 at 10^7 terms: the slowest query takes 40.6 ms on `stdlib` and 7.0 ms on `rust`, below the 50 ms of its DoD.
- **Certificates of the papers:** the manifests of Papers 8, 11, 13 and 14 are regenerated: only their 34 fields `ceexp_version` change, and the README of each paper pins the new SHA-256 of its manifest.
- **Audit artifacts:** the certificates and reports of campaign S6 and of the bundle of Papers 18–21 in `docs/auditorias` are regenerated by their scripts, whose tests check them against fresh output. Besides the version, only the digests of the verifier outputs that print it change: with `4.1.0` written back as `4.0.0`, every output gives its committed digest.
- **Plans:** `docs/plans/README.md` records the state of the cycle and what waits for 4.2.0 and 4.3.0, and `docs/plans/BACKLOG_V4_1.md` records the moves in its frozen decisions.
- **Moved out of 4.1.0:** to 4.2.0, `NLPReal` on `Ball` (part 2 of B4.2, #360), phase 2 of B5.1 and of B5.2 (the partitioned census of semiprimes beyond 10^10, #363, and the sweeps of §7–§8 at 10^9, #364), and two costs measured in #407 at 10^7 continued-fraction terms: `from_ceexp` re-checks each decoded term with `_parse_int_term` (1.08 s of 1.98 s), and `_select_ceexp_codec` scans every term in Python (0.30 s of the 0.91 s of `to_ceexp`); to 4.3.0, the certified `tanh-sinh` quadrature (item (1) of B4.3, #361), which needs `ComplexBall`.

## 4.0.0 (2026-12-18)

Release 4.0 replaces `dashu-int` with an in-house big-integer engine and moves the innermost limb loops to assembly, with results identical bit for bit on every backend ([ADR-0011](docs/adrs/0011-motor-bigint-propio-cero-dependencias.md), [ADR-0012](docs/adrs/0012-crate-ceexp-asm-dispatch-runtime.md), backlog in [`docs/plans/BACKLOG_V4_0_MOTOR_PROPIO_ASM.md`](docs/plans/BACKLOG_V4_0_MOTOR_PROPIO_ASM.md)).

### Foundation (E0: #290, #291, #292)
- **Telemetry (#290):** `rust/ceexp_core/examples/telemetry.rs` times the kernels and the operations of `ceexp_core::bigint::Int` in Rust alone, and `benchmarks/bench_v4_telemetry.py` times the same work through the public calls, so that every figure splits into kernel time and the cost of the Python boundary. The baseline of 3.0.1 is in `benchmarks/results/telemetry_v3.0.1.md`.
- **Crate `ceexp_asm` (#291):** a new internal crate of the workspace, with no dependency, holds the limb kernels (`add_n`, `sub_n`, `mul_1`, `addmul_1`, `submul_1` and their in-place forms) as a safe scalar mirror, in tables of versions per CPU level. The first kernel call reads the CPU with the detection macros of the standard library and keeps the result; `CEEXP_ASM_MODE=auto|scalar|baseline|adx|avx2|avx512` can lower the level, never raise it. `ceexp_core` keeps `#![forbid(unsafe_code)]` and gains the default feature `asm`; without it, as on WebAssembly, `ceexp_asm` has no `unsafe` code. `ceexp_core.cpu_features()` reports the detected features, the level and the version of each kernel: a diagnostic outside the contract tables, which `ceexp` never calls (contract version 10 unchanged).
- **CI for the limb kernels (#292):** four new jobs, 17 in all.
  - `asm-levels` runs the tests of `ceexp_asm` and `ceexp_core` at each level of `CEEXP_ASM_MODE`, then on CPUs emulated by QEMU without the extensions (`qemu64`, Haswell without ADX, Broadwell), so that a stray instruction raises `SIGILL`. The emulated binaries link musl statically, built for the x86-64 baseline: the runner's glibc, from Ubuntu's `amd64v3` archive, needs x86-64-v3.
  - `sde` runs them on CPUs with AVX-512 IFMA emulated by Intel SDE 10.17 (Ice Lake server, Sapphire Rapids), whose download is checked against Intel's SHA-512.
  - `miri` runs `ceexp_asm` without the feature `asm` under Miri, and `msrv` builds `ceexp_asm` and `ceexp_core` with Rust 1.85.
  - `rust/ceexp_asm/tests/parity.rs` checks every version of every kernel against the scalar mirror with `proptest`, at every level that the CPU has; the job `rigor` runs it with 4096 cases.

### Algorithmic wins without assembly (E0.5: #305, #312, #313, #314)
- **Radical sieve (#305):**
  - `rad_batch`, behind `rad_window` (`rad_sequence`) and the radicals of `detect_patterns`, now sieves a dense batch instead of factoring each value. A batch is dense when:
    - it has at least 4 values (64 until the calibration of #309);
    - the span from its least to its greatest value is at most 8 numbers per value;
    - the square root of its greatest value is at most 512 times its length, and at most `2^24`.
  - Each odd prime up to that root multiplies the radicals of its multiples and divides their odd parts exactly, through its inverse modulo `2^64`, once per power that divides them. What is left is 1 or the one prime factor above the root.
  - The small primes and their powers sieve segments of 8,192 numbers, which stay in the level-2 cache; the larger primes go over each part at once. Parts of the span run on the thread pool from 1,024 numbers on, as the batches do. Contract version 10 is unchanged.
  - Kernel time of the radicals of 1 to 2,000,000 on the i5-10300H: 0.538 s → 0.0092 s (58.7×), with the same fingerprint.
  - The thresholds were measured on batches of 64 to 262,144 values between 1 and `2^48`. On every batch that they send to the sieve, it was at least 1.24 times faster than one factorization per value on 8 threads, and 1.30 times on one. The other batches keep the per-value path of 3.0.1.
- **Power residues (#312):**
  - `power_residue` and `power_residue_batch` serve `modular_power_residue`, `power_residue_window` (`iter_modular_residue`, `extinction_mask`) and `analyze_modular_thermometer`. Their paths are now:
    - A modulus below `2^16` takes square and multiply with Lemire's remainder: two products by `⌈2^64/n⌉` instead of a division.
    - From `2^16` on, an even modulus `n = 2^v m`, with `m` odd, is split by the Chinese remainder theorem. Modulo `2^v` the power is 0 for an even base and 1 for an odd one; modulo `m` it takes Montgomery products. In 3.0.1, every step for an even modulus above `2^32` paid a 128-bit remainder.
    - The Montgomery setup divides once in 64 bits, for `R mod n`. Base 2 needs nothing more, and a modulus below `2^32` one more 64-bit division. Above that, the one 128-bit remainder left (`R² mod n`) also reduces a base larger than the modulus.
    - The moduli 2 and 3 return `base mod n`, by Fermat's little theorem.
  - Kernel time of `power_residue_batch` over `10^12 + 1 ..= 10^12 + 500,000` in base 2 on the i5-10300H: 0.0851 s → 0.0257 s (3.31×), with the same fingerprint. In `modular_thermometer` over 200,000 moduli, the residues take 10.0 ms instead of 32.8 ms. The exact sum of the fractions (about 0.31 s) is unchanged.
  - Per call, against a copy of the 3.0.1 code in the same process: 29 bit sizes from 2 to 64 bits; odd, even and `2 mod 4` moduli; bases 2, 3, 10, 65,537 and `2^63 + 3`. Below `2^16` every case is 1.13 to 8.3 times faster. Above, even moduli are 1.50 to 6.4 times faster and odd ones 1.01 to 1.14 times. Contract version 10 is unchanged.
- **Prime sieve on the wheel of 30 (#313):**
  - `primes_up_to` and the prime streams behind `iter_primes`, `iter_z_inv_b_primes`, `iter_hcns`, `iter_coprime_hcns` and `iter_tau_r_records` share one segmented sieve of Eratosthenes on the wheel of 30, in place of the odd-only sieve of 3.0.1. A byte holds the 8 integers prime to 30 among 30 consecutive ones: 8 bits for 30 integers instead of 15.
  - Each segment of 32 KiB starts as the integers prime to 7, 11, ..., 31, copied from three periods computed at compile time. Each prime from 37 on crosses off 8 multiples per turn of the wheel, at offsets fixed for that prime, with masks known at compile time and no bounds checks. The primes come out through `trailing_zeros` and a table of 64 offsets, and the primes up to 31 from a table: a stream allocates no segment until it passes 31.
  - Kernel time of `primes_up_to(10^8)` on the i5-10300H: 0.145 s → 0.034 s (4.23×), with the same fingerprint. About 0.021 s of it is writing the 46 MB of the list to new pages, as before.
  - Against a copy of the 3.0.1 code in the same process, `primes_up_to` is 3.8 to 12.7 times faster at every limit measured, from 2 to `3·10^8`, and a stream of 1 to `10^7` primes 1.8 to 6,870 times faster at every segment size measured. The primes and their order are unchanged; contract version 10 is unchanged.
- **Bernoulli numbers (#314):**
  - The table of `B_{2k}` behind `zeta_interval`, `decimal_zeta_interval` and the exact values `zeta(-n)` keeps the column of the tangent-number recurrence divided by factorials, `U(j, k) = T(j, k)/(j − k)!`. Its recurrence, `U(j, k) = U(j − 1, k) + (j − k + 1)(j − k + 2) U(j, k − 1)`, takes one product by a word per limb instead of two, and 29% fewer limbs up to `k = 1,800`; `U(j, j)` is the tangent number `T_j` itself.
  - `B_{2j} = ±2j T_j / (4^j (4^j − 1))` loses its powers of 2 by a shift and the rest by a gcd with `4^j − 1`, half the size of the old divisor. The tangent number passes to `Int` from its limbs, without the detour through bytes.
  - Kernel time of `zeta_em_cold` (`zeta_interval(3, digits=3000)` from an empty table) on the i5-10300H: 1.846 s → 1.442 s (1.28×), with the same fingerprint. The table alone, up to `k = 1,800`: 0.882 s → 0.495 s (1.78×). `zeta_em_warm` keeps its time.
  - The Bernoulli numbers are those of 3.0.1 up to `B_8192`, and those of `_ensure_bernoulli_even` up to `k = 4,096`. Contract version 10 is unchanged.

### Limb kernels in assembly (E1: #293, #294, #295)
- **Linear limb kernels (#293):** `add_n`, `sub_n`, `mul_1`, `addmul_1`, `submul_1` and the in-place forms have versions in inline assembly for x86_64 and aarch64, in `rust/ceexp_asm/src/arch/`. Each version is one `asm!` block that keeps the carry in the flags or in a register from the first limb to the last, and saves no register.
  - x86_64, level `baseline` (`adc`, `sbb`, `mul`): loops of four limbs. `mul_1` multiplies two limbs before it adds, so that three additions per two limbs wait for the carry.
  - x86_64, level `adx` (BMI2 and ADX): `mulx` and two carry chains, CF through `adcx` and OF through `adox`, in loops of eight limbs, followed by a block of four and then the last `n mod 4` limbs one by one.
  - aarch64, level `baseline`: blocks of four limbs with paired loads and stores, and `adcs`/`sbcs` chains.
  - On x86_64, a single limb of a product is computed in Rust. Below four limbs, the BMI2 versions leave a product to the baseline ones, whose setup is shorter, and `mul_1_in` runs the mirror's own code, inlined.
  - On aarch64, every kernel runs the mirror's own code below four limbs. In the benchmark's run on each aarch64 runner of the CI (`linux-aarch64`, `macos-arm64`), the blocks took up to 29% longer than the mirror at one to three limbs (`sub_n` of one limb on `linux-aarch64`: 4.0 ns against 3.1), and were 1.66× to 4.06× faster at 512 limbs.
  - Time per call on the i5-10300H, scalar mirror → level in use (`adx`), at 64 limbs:
    - `add_n` 44.1 → 23.3 ns (1.89×), `add_n_in` 55.6 → 22.9 ns (2.43×);
    - `sub_n` 42.8 → 22.7 ns (1.89×), `sub_n_in` 55.4 → 22.6 ns (2.45×);
    - `mul_1` 49.9 → 31.3 ns (1.59×), `mul_1_in` 41.6 → 30.5 ns (1.36×);
    - `addmul_1` 66.5 → 36.1 ns (1.84×, against an objective of 2.2×), `submul_1` 67.8 → 41.9 ns (1.62×).
  - At 512 limbs, `addmul_1` is 2.09× faster and `submul_1` 1.73×.
  - No level is slower than the scalar mirror at any of the 15 lengths from 1 to 8,192 limbs. The level in use is at least 1.04× faster at every length. The closest cell of any level is `mul_1_in` at 4 limbs on `baseline`, level with the mirror at 4.8 ns.
  - Each figure is the fastest of three runs of `rust/ceexp_asm/examples/limb_bench.rs`, which times every level against the mirror on the same buffers. The buffers start 1,344 bytes apart modulo 4 KiB.
  - The benchmark takes kernel names and `--rounds`. The CI job `platforms` prints its table on each runner, and the job `asm-levels` runs the parity tests with 100,000 cases per property.
  - The tests with extreme operands cover the in-place forms, and every remainder after the eight-limb loops with none, one or more iterations before it.
- **Basecase products (#294):** `mul_basecase`, `sqr_basecase` and `sqr_diag_addlsh1` join the kernels. The scalar mirror defines each result, and the dispatch chooses a version per level.
  - The products run by rows of the linear kernels, inlined into one loop. `mul_basecase` runs its rows along the longer operand. `sqr_basecase` computes each `a_i a_j` with `i < j` once, in a triangle of rows; `sqr_diag_addlsh1` then doubles the triangle and adds the squares. A single limb is squared in Rust.
  - x86_64, level `adx`: rows of `mulx`, `adcx` and `adox`. The diagonal step makes one pass with both carry chains: it adds each limb of the triangle twice, straight from memory, through OF to the square and through CF to that sum.
  - x86_64, level `baseline`: rows of `mul`, and the mirror's diagonal step.
  - aarch64, level `baseline`: rows of `mul` and `umulh` from four limbs on, and the mirror's code below, as in the linear kernels; a diagonal step that doubles with `extr` and adds with `adcs`.
  - x86_64, level `avx512` (AVX-512 F, VL and IFMA): `mul_basecase` of two operands of 32 to 128 limbs in digits of 52 bits, with `vpmadd52luq` and `vpmadd52huq` on `ymm` registers and 16 columns per pass; other lengths take the rows of `adx`.
    - It runs under Intel SDE (CI job `sde`), and is never chosen on the CPUs without IFMA that QEMU emulates.
    - It has not been timed: no machine at hand has IFMA. ADR-0012 now names it as the one version admitted on a count of its instructions (decision 9).
  - Time per call on the i5-10300H, scalar mirror → level in use (`adx`):
    - `mul_basecase`, two operands of 16 limbs: 281.4 → 141.9 ns (1.98×); of 64 limbs: 4,353 → 2,094 ns (2.08×);
    - `sqr_basecase` of 16 limbs: 151.9 → 102.0 ns (1.49×); of 64 limbs: 2,060 → 1,141 ns (1.81×);
    - `sqr_diag_addlsh1` of 64 limbs: 95.7 → 55.0 ns (1.74×).
  - No level is slower than the mirror at any of the 14 lengths from 1 to 128 limbs, and the level in use is at least 1.22× faster.
  - `sqr_basecase` against `mul_basecase`, at the level in use: 1.39× at 16 limbs, 1.55× at 24, 1.62× at 32, 1.77× at 48 and 1.84× at 64.
    - The objective of 1.6× from 16 to 64 limbs is met from 32 limbs on.
    - Below 32, the rows weigh too much. A fit of the times of `mul_basecase` gives about 1.3 ns per row besides 0.48 ns per product, and the triangle has nearly as many rows as the full product.
  - An `addmul_2` row on ADX, two rows per pass, was left out. With `mulx`, each limb of the result takes five terms, and the two carry chains of ADX add two per limb. By count, folding the other two costs about 6.75 µops per product against 6 for a row of `addmul_1`, more than the 1.3 ns it would save per row from 16 limbs on. This count is not measured.
  - The parity tests compare every level with the mirror at all operand lengths from 1 to 128 limbs, at every offset from a 64-byte boundary, and with extreme operands.
- **Shifts, division by a limb and exact division by 3 (#295):** `shl_bits`, `shr_bits`, `divrem_1` and `divexact_by3` join the kernels, and the scalar mirror gains `invert_limb`. The mirror defines each result: `divrem_1` divides two limbs at a time in `u128`, `invert_limb(d)` is `floor((2^128 - 1) / d) - 2^64`, and `divexact_by3` multiplies by `0xaaaa_aaaa_aaaa_aaab`, the inverse of 3 modulo `2^64`, and returns `ap mod 3`.
  - The shifts move the limbs by 1 to 63 bits in one pass and return the bits shifted out. On x86_64 they use vector shifts rather than the `shld` and `shrd` of the ticket: SSE2 at level `baseline`, in blocks of four limbs, and AVX2 (`vpsllvq`, `vpsrlvq`) in blocks of eight, which leaves up to four limbs to SSE2.
    - The SSE2 loop takes about 0.35 ns per limb at 512 limbs. A `shld` with its count in `cl` decodes to four µops on these Intel cores, so a loop of them was not written. This comparison is a count, not a measurement.
  - aarch64: NEON `ushl` on blocks of four limbs with paired stores, and the mirror's code below eight limbs.
  - `divrem_1` follows algorithm 4 of Möller and Granlund (*Improved division by invariant integers*, IEEE Trans. Computers 60(2), 2011).
    - The divisor is normalized and its reciprocal is computed once, with one `div` on x86_64 and a `u128` division on aarch64.
    - Each limb then costs one widening multiplication by the reciprocal, one product by the divisor and two conditional corrections, the second of them rare.
    - On x86_64 the whole division, the reciprocal included, is one `asm!` block with `mul` at level `baseline`. A `mulx` version was left out: the loop waits on its chain of dependent instructions, not on the multiplier.
    - aarch64 uses `mul`, `umulh` and `csel`, and the mirror's code below four limbs.
  - `divexact_by3` gives the mirror's quotient in another way: it multiplies each limb by `(2^64 - 1) / 3` and subtracts the products in one borrow chain. The step carried from one limb to the next is then a subtraction with borrow, not a multiplication, and the final borrow word gives `ap mod 3`. x86_64 runs a loop of four limbs of `mul`, `sub` and `sbb`; aarch64 runs blocks of four with `mul`, `umulh` and `subs`/`sbc` pairs.
  - Time per call on the i5-10300H, scalar mirror → level in use (`avx2`; the divisions have no AVX2 version and run the `baseline` one):
    - `shl_bits` of 64 limbs: 62.5 → 13.4 ns (4.66×); of 512: 476.6 → 75.2 ns (6.34×);
    - `shr_bits` of 64 limbs: 73.7 → 13.8 ns (5.34×); of 512: 492.7 → 71.9 ns (6.85×);
    - `divrem_1` by 10^19, whose top bit is set, of 16 limbs: 390.1 → 75.4 ns (5.17×); of 64: 1,576 → 227.6 ns (6.92×); of 8,192: 202,884 → 26,152 ns (7.76×). By 10^18, which has to be normalized first, the times of the level in use stay within 3% of these;
    - `divexact_by3` of 64 limbs: 152.6 → 45.2 ns (3.38×); of 8,192: 20,577 → 5,721 ns (3.60×).
  - The objective of `divrem_1`, at least 4× faster than the mirror's `u128` division from 16 limbs on, is met: 5.17× at 16 limbs and more than 6× from 32 on.
  - No level is slower than the mirror at any of the 15 lengths from 1 to 8,192 limbs.
    - At one limb, the x86_64 shifts and `divrem_1` (a single `div`, with no reciprocal) run the mirror's own code, inlined into each level's version. They measured 1.08× to 1.10× faster there, which comes from the call, not from the method.
    - Where the assembly runs, the closest cell is `divrem_1` of two limbs, only 1.14× faster, because the reciprocal costs a `div` of its own.
    - From two to four limbs, the AVX2 shifts hand over to the SSE2 ones and take 0.1 to 0.3 ns longer than level `baseline`, which is still faster than the mirror.
  - aarch64 has not been timed, because no aarch64 machine was at hand. The CI job `platforms` prints its table on each aarch64 runner.
  - The unit tests check each mirror kernel against its definition (`q d + r = a`, `3 q = a + c 2^(64 n)`) and its panics.
  - The parity tests compare every level with the mirror:
    - properties of 100,000 cases with every shift from 1 to 63, and divisors among 1, 2, 3, 2^63, 2^64 - 1, 10^18, 10^19, the powers of two, `(2^64 - 1) >> k` and random divisors of every bit length;
    - every length up to 70 limbs, with every shift and nine edge divisors, the operand and the result at each offset of a limb from a 64-byte boundary;
    - all-ones operands and operands with only the top bit set, up to 512 limbs.
- **`vzeroupper` and the target feature `avx` (fix to #294 and #295):** the AVX-512 IFMA pass of `mul_basecase` and the two AVX2 shifts ended with `vzeroupper`, which clears the upper halves of all 16 `ymm` registers, but declared only the registers they use: `ymm0` to `ymm7` and `ymm15` for the pass, `ymm0` to `ymm5` for the shifts.
  - Built with `avx` (`-C target-cpu=native`, `-C target-feature=+avx2`), the compiler may keep vectors of 256 bits in the other registers across the inlined blocks, and `vzeroupper` would have cleared their upper halves behind its back.
  - The blocks now end with `vzeroupper` only without `avx`, through the macro `vzeroupper!` of `rust/ceexp_asm/src/arch/x86_64/mod.rs`. Without `avx` the compiler's code touches no upper half, and runs in the encodings of SSE, whose transition from a dirty upper state `vzeroupper` still avoids. With `avx` all of its code is in the encodings of VEX, and the compiler inserts `vzeroupper` itself where it calls or returns to other code.
  - No build of the project sets `avx`: the wheels, the CI and the default `cargo` builds are compiled without it, and the assembly of their kernels is the same as before.

### Own integer engine (E2: #296, #297, #298, #299)
- **The engine starts (#296):** `ceexp_core::bigint::raw::Integer` is the signed integer of ADR-0011, on the limb kernels of `ceexp_asm`. It adds, subtracts, compares and shifts (`checked_shl`, `shr_floor`, `shr_ceil`). It answers the bit queries of `Int` (`bit_length`, `is_odd`, `test_bit` in two's complement, `trailing_zeros`) and converts from and to limbs, bytes and the primitive integers.
  - It grows beside `Int`, which still runs on `dashu-int`, and becomes its body in #303. The module is `#[doc(hidden)]` and public only for the integration tests: the public API and contract version 10 are unchanged.
  - **Representation.** One enum whose tag, a whole word, holds the sign and the place of the magnitude. Its four variants are declared in the order of the numbers they hold: large negative, small negative, small, large.
    - A magnitude below `2^128` is inline in two limbs, as in `dashu-int`.
    - A larger one is a vector of at least three limbs whose top limb is not zero.
    - Zero is never negative, so equal numbers have equal representations, from which `Eq` and `Hash` follow.
  - **Why one tag.** With a `bool` sign beside an enum of two places, comparing two small numbers read four words for the signs and the places, against two in `dashu-int`. That comparison was 0.81 to 0.87 times as fast as `Int`. With one tag, the tags alone order two integers of different kinds, and the comparison is faster than `Int` at every size.
  - **Why a whole word.** With a one-byte tag, the compiler moved a result as bytes 1 to 31, and the 8-byte loads that read its limbs back straddled that copy. `checked_shl` of two limbs was 0.95 to 0.99 times as fast as `Int`; with a word-sized tag, 1.13 times.
  - **Memory.**
    - `try_add`, `try_sub` and `checked_shl` reserve their limbs with `try_reserve` and report `KernelError::Alloc`.
    - `checked_shl` refuses a result beyond `MAX_BITS` with `KernelError::TooLarge`, as `Int` does.
    - The operators and the methods without a `Result` allocate like the standard collections, as `Int` does through `dashu-int`.
    - `try_reserve_exact` was left out: on an empty vector it takes a slower path of the standard library, 22.6 ns against 20.6 to allocate, fill and free three limbs.
  - **Owned operands lend their limbs.** When `a` is on the heap and has at least as many limbs as `b`, `a + &b` and `a - &b` compute in `a`'s vector. `&a + b` uses `b`'s vector, and owned + owned uses the longer one.
  - **Code layout.** The heap paths are `#[inline(never)]` and the carry out of two limbs is a `#[cold]` function, so the paths of small numbers stay short where they are inlined. The dispatch of the owned operators is `#[inline(always)]`. As a call, it returned its result through the stack, and `acc + y - y` on an owned accumulator of one limb took 42 ns, against 16.8 for `Int`; inlined, it takes 5.8 ns.
  - **Deviations from the ticket.**
    - Two inline limbs, not the one (`|x| < 2^64`) of the ticket and of ADR-0011: with one, every sum of numbers between `2^64` and `2^128` would allocate where `dashu-int` does not. ADR-0011's representation clause now says two limbs.
    - `from_limbs_raw` is named `from_limbs_le`, like `Int::from_limbs_le`, which takes the same `&[u64]`.
    - `dashu-int` stays a normal dependency rather than a dev-dependency, as the author's revision of 2026-12-15 decided: `Int` is the oracle until #303.
  - **Tests.**
    - Four properties of 1,024 cases compare the engine with `Int`, on operands biased toward the edges of the representations: limbs of 0, 1, `2^63` and `2^64 - 1`, and lengths around two limbs. They cover every form of `+` and `-` with owned and borrowed operands, the comparisons, the shifts and bits, and the conversions. The job `rigor` runs 4,096 cases.
    - A fixed test takes all pairs of the integers at the edges of the representations: 0, ±1, ±(2^(64k) − 1), ±2^(64k) and ±(2^(64k) + 1) for k = 1, 2, 3, and the extremes of `i64` and `i128`. It also shifts across each limb boundary and checks the refusal at `MAX_BITS`.
    - `rust/ceexp_core/tests/engine_allocations.rs` counts the allocations of each thread, with a global allocator that hands every call to the system's. Over more than 100,000 operations on operands below `2^128`, the engine makes none when the result stays below `2^128`, and exactly one when the result needs a third limb. Its `unsafe impl GlobalAlloc` is the only `unsafe` code among the tests of `ceexp_core`; the library keeps `#![forbid(unsafe_code)]`.
    - Seventeen faults were planted in the engine one at a time. They include a dropped borrow, a negative zero, a reversed comparison of negatives, a carry limb of 0, an owned operand that lends limbs it does not have, an exact quotient rounded away from zero, and an off-by-one at the three-limb shift. The unit tests, the properties or the allocation test caught each of them.
    - The CI job `miri` also runs the engine's unit tests, over the scalar mirror of `ceexp_asm`.
  - **Time per call on the i5-10300H, `Int` → engine** (`rust/ceexp_core/examples/engine_bench.rs`, sizes from 1 to 16,384 limbs). Each cell takes the fastest of 15 rounds per side, alternating which side goes first, and the ratio is the median of the paired ratios. Times are from the second of two full runs; ranges cover both:
    - `+`: 10.0 → 3.1 ns (3.28×) at one limb, 1.21× to 1.32× from 3 to 16 limbs, and 1,067 → 403 ns (2.62×) at 1,024 limbs;
    - `-`: 2.35× to 2.36× at one and two limbs, 1.29× to 1.39× from 3 to 16 limbs, 1.44× to 2.63× from 64 on;
    - `acc + y - y` on an owned accumulator: 16.8 → 5.8 ns (2.91×) at one limb, 2.91× to 2.92× at two, 1.68× to 2.82× from 3 limbs on;
    - `cmp`: 1.02× to 1.12× at one and two limbs, 1.21× to 1.25× above;
    - `shr_floor` by 13 bits: 9.5 → 2.6 ns (3.57× to 3.58×) at one and two limbs, 1.07× to 1.41× from 3 to 16 limbs, 2.36× to 4.91× from 64 on;
    - `checked_shl` by 13 bits: 1.42× to 1.45× at one limb, 1.13× at two, 1.18× to 3.02× from 16 limbs on;
    - `from_limbs_le`: 6.5× at one and two limbs, 1.01× to 1.65× above (from 4,096 limbs both copy at the speed of memory);
    - `from_sign_magnitude_le` 1.19× to 1.88×, and `to_sign_magnitude_le` 1.13× to 1.96×.
  - **The thinnest cells.** `checked_shl` from 3 to 8 limbs, which an allocation dominates, measured 1.02× to 1.09× in the two full runs, except once: 0.93× at 4 limbs, where the fastest rounds still favour the engine (35.6 against 36.2 ns). Three more runs of that cell measured 1.01× to 1.07×. Two variants that shift short magnitudes without the kernel were slower at 8 limbs (0.92× to 0.98×) and were not kept.
- **Products and powers (#297):** the engine multiplies (`Integer::checked_mul`) and raises to powers (`Integer::checked_pow`), and refuses a result beyond `MAX_BITS` with `KernelError::TooLarge`, as `Int` does. The products live in the new module `bigint::mul`.
  - **The ladder of products.**
    - Both factors below `2^128`: inline, in `u128` arithmetic. A product of three or four limbs takes four 64×64 products and allocates only its result.
    - A factor of one limb: one pass of `ceexp_asm::mul_1`.
    - A shorter factor below `KARATSUBA_MUL_THRESHOLD` = 32 limbs: the schoolbook basecase of `ceexp_asm`.
    - Squares, detected by equal magnitudes as `dashu-int` detects them: the square basecase below `KARATSUBA_SQR_THRESHOLD` = 48 limbs, and inline at one and two limbs.
    - Above the thresholds: Karatsuba's method, which splits at `h = ceil(n / 2)` limbs.
    - A shorter factor of at most `ceil(n / 2)` limbs: the longer one is cut into blocks of that length, and each block is a balanced product added into the result.
  - **One scratch, no allocation in the recursion.**
    - `v0 = a0 b0` and `vinf = a1 b1` are computed in their places in the result, and the middle term is added over them in blocks of `h` limbs. With `B = 2^(64 h)` and `W = V0H + VIL`: `a b = V0L + (V0L + W) B + (W + VIH) B^2 + VIH B^3 - σ vm1 B`. Here `vm1 = |a0 - a1| |b0 - b1|`, and `σ` is the sign of `(a0 - a1)(b0 - b1)`.
    - A level needs `2h` limbs of scratch, for `vm1`. The two differences wait in the room of `v0` until it is computed.
    - Each product takes one slice of `mul_scratch_len(an, bn)` limbs (`sqr_scratch_len(n)` for a square), which the recursion divides among its levels.
    - The combination follows from the identity above. No GMP code was used.
  - **Powers.**
    - With `a = odd 2^zeros`, `a^exp = odd^exp 2^(zeros exp)`, so the powers of 2 cost one shift at the end.
    - `odd^exp` runs from the top bit of `exp` down, by squares and products by `odd`. Two buffers take turns as source and destination, with one scratch; up to 16 limbs, both buffers are on the stack.
    - As in `dashu-int`, a one-limb `odd` is first lifted to `odd^k`, the largest power below `2^64` (from a table below 256). The products by an `odd` of one or two limbs run in place, one pass each.
    - A power of at most 128 bits is computed in `u128`, and `exp = 2` is a square.
  - **Allocations** (`tests/engine_allocations.rs`):
    - A product of numbers below `2^128` allocates only when it needs a third limb.
    - A larger product allocates its result, plus one scratch once the shorter factor reaches the threshold. That makes exactly one allocation for 3×3, 3×1, 5×2, 20×20, 300×1 and 300×2 limbs, and exactly two from 64×64 to 4,000×4,000 limbs, squares included.
    - A power allocates at most three times (the result, the second buffer and the scratch) for every exponent from 100 to 100,000. It allocates four times when the base is even and its odd part has three limbs or more, since that odd part is copied.
  - **Deviations from the ticket.**
    - **Entry names.** The ticket names `mul_karatsuba` and `sqr_karatsuba`. The module's entries are `mul` and `sqr`, which run the whole ladder down to the basecase. Karatsuba's product is the function `karatsuba` inside it, and the square's is the body of `sqr`.
    - **Three additions.** The inline squares of one and two limbs, the in-place products by a two-limb base and the table of lifted bases are not in the ticket. They are what made powers of 10^2 digits faster than `dashu-int`: the cube of a two-limb base went from 0.81× to 1.28×.
    - **Thresholds.** 32 and 48 are the measured best (see below), against 24 and 30 in `dashu-int`.
  - **Tests.**
    - **Unit tests of `bigint::mul`.** They compare with the schoolbook product of the scalar mirror of `ceexp_asm`, and a guard limb after the scratch catches any write past it. They cover:
      - lengths around both thresholds, their doubles and quadruples;
      - limbs of all ones, a single top bit, and zero halves;
      - factors whose upper halves are zero, as the differences inside the recursion can be;
      - unbalanced products by blocks;
      - products by two limbs.
    - **Properties against `Int`.** Three properties: products (1,024 cases); long products of 1 to 300 limbs (128 cases); and powers with results of up to `2^16` bits, among them small bases shifted by up to 200 bits (1,024 cases).
    - **Every length from 1 to 4,000 limbs**, as the ticket asks. Each length runs random × random, random × a third, squares, all ones squared, all ones × half, a single top bit squared, and the top bit × random, with alternating signs. The job `rigor` (4,096 cases) runs every length. Other runs take 1 to 160, every 37th length above, and the lengths around each power of 2 from 2^5 to 2^11.
    - **Powers at the edges.**
      - Bases: ±3, 2, 5, ±10, 12, 3^40, `u64::MAX`, 2^64 + 1, 3·2^64, 3·2^200, `i128::MAX`, 2^127, 2^127 + 1 and a three-limb base. Also 31, 1023, 2^26 − 1 and 2^43 − 1, whose powers pass `2^128` at `bits exp` = 129 or 130.
      - Exponents around the lifted base and around `128 / bits`, and the refusal at `MAX_BITS`.
      - 10^100,000, and a 40-limb base to the 100th.
    - **Planted faults.** 31 faults were planted one at a time in the products and powers. They include:
      - a lost carry or borrow in the middle term;
      - a wrong sign of `vm1`;
      - a short scratch;
      - a lost carry between blocks;
      - a wrong lifted exponent;
      - a wrong odd part;
      - a lost shift.

      The tests caught all 30 faults that change a result. The 31st inverts the signs of both differences, which leaves their comparison, the only use made of them, unchanged. Two faults survived the first round: a borrow out of the middle term, and powers of 129 or 130 bits. The tests of factors with zero upper halves and of bases near `2^128` were added for them.
    - **Miri.** The CI job `miri` also runs the six unit tests of `bigint::mul`, on shorter lists of lengths under Miri. With those of `bigint::raw`, that makes 13 tests in 104 s of Miri's clock.
  - **Thresholds.** A sweep of eight pairs of thresholds timed products and squares from 16 to 16,384 limbs. 32 for products and 48 for squares scored best: on geometric mean, their times were 1.3% and 1.0% above the best of the eight at each size, and never more than 9% and 4% above it.
  - **Time per call on the i5-10300H, `Int` → engine.** From `rust/ceexp_core/examples/engine_bench.rs`, measured as for #296, in two full runs; the ranges cover both.
    - **Products:** 3.61× to 5.08× at one limb and 1.48× to 1.67× at two. From 3 to 28 limbs, 1.14× to 1.81×; from 32 to 4,096 limbs, 1.58× to 1.99×.
    - **Squares:** 9.2× to 9.7× at one limb and 1.67× to 1.75× at two. From 3 to 28 limbs, 1.05× to 1.55×; from 32 to 4,096 limbs, 1.69× to 2.18×.
    - **Products by a factor of `n / 4 + 1` limbs:** 1.36× to 2.01× from 8 to 4,096 limbs, and 1.33× to 1.36× at 16,384.
    - **Powers of 3, of 10 and of a two-limb base:**
      - 1.16× to 1.37× at 100 digits;
      - 1.31× to 1.50× at 1,000;
      - 1.81× to 2.04× at 10,000;
      - 1.64× to 1.83× at 100,000.
  - **The cell that fails the gate.** At 16,384 limbs, products and squares are 0.92× to 0.97× as fast as `Int`. There `dashu-int` 0.6.3 multiplies by NTT, which it uses from 4,000 limbs, and Karatsuba alone does not keep up. Nothing runs on the engine until #303, and Toom-3 (#298) is meant to close this cell.
- **Toom-3 (#298):** products whose shorter factor has 128 limbs or more, and squares from 160 limbs, run Toom-Cook in three parts, in the new module `bigint::toom`. That closes the cell that failed the gate in #297: at 16,384 limbs, products and squares are now 1.52× to 1.63× as fast as `Int`, up from 0.92× to 0.97×.
  - **Three methods.**
    - `toom33` cuts both factors in three parts of `k = ceil(an / 3)` limbs and evaluates their polynomials at 0, 1, -1, 2 and infinity: five products of about `k` limbs instead of the nine products of the parts.
    - `toom32` takes a longer factor of 1.5 to 2 times as many limbs as the shorter one. It cuts the longer one in three parts and the shorter in two, and takes four products, at 0, 1, -1 and infinity.
    - `sqr_toom3` takes five squares.
  - **Interpolation.** Bodrato's sequence of seven steps, derived from the definitions. No GMP code was used.
    - Every value it computes is a sum of coefficients of the product with positive weights, so no step goes below zero.
    - Every division is exact: by 3 with `ceexp_asm::divexact_by3`, and by 2 with a shift.
    - Only the values at -1 can be negative. They are kept as a magnitude and a sign.
    - Debug builds assert at every step that no division by 3 leaves a remainder, no halving loses a bit and no subtraction borrows.
  - **The ladder.**
    - Below 32 limbs in the shorter factor (48 for squares), the basecase.
    - Below `TOOM3_MUL_THRESHOLD` = 128 limbs (`TOOM3_SQR_THRESHOLD` = 160 for squares), Karatsuba.
    - From there, `toom33` when the shorter factor has more than `2 ceil(an / 3)` limbs, and `toom32` from `ceil(an / 2) + 1` limbs up to that.
    - Below `ceil(an / 2) + 1` limbs, by blocks.
  - **Memory.**
    - Each level takes four buffers of `2k + 2` limbs at the head of the scratch. They first hold the values of the factors, two to a buffer, then the products, each in a buffer whose factors are spent. `v0` and `vinf` are computed in their places in the result.
    - That makes about `4n` limbs of scratch for factors of `n` limbs, against `2n` for Karatsuba.
    - It is still one allocation per product: `tests/engine_allocations.rs` still counts exactly two allocations, the result and the scratch, from 64×64 to 4,000×4,000 limbs.
    - The powers size one scratch for their largest step, so the scratch length must not fall when the longer factor grows. `toom32` reports the scratch of `toom33`, and a product by blocks reports at least that of `2 bn - 2` by `bn` limbs. The unit test of the lengths checks this for every pair of lengths below 700.
  - **Tests.**
    - **Unit tests of `bigint::toom`.** They compare with the schoolbook product of the scalar mirror of `ceexp_asm`, and a guard limb after the scratch catches any write past it. They cover:
      - every longer factor from 3 to 60 limbs, with every shorter length that each method takes, and its square;
      - lengths through the recursion: around both thresholds, and where the parts of `k + 1` limbs cross them one level down;
      - all nine pairs of signs of `a(-1)` and `b(-1)` (negative, zero and positive), at `k` = 5, 40 and 120;
      - limbs of all ones, a single top bit, a part of zeros in the middle, at the bottom, and below a single top limb.
    - **Against `Int` from 100 to 20,000 limbs** (`tests/properties.rs`), as the ticket asks.
      - For each length: shorter factors at the lengths where the methods change, squares, all ones, a single top bit, and a factor whose value at -1 is negative.
      - The job `rigor` takes every length to 600 and every 97th to 20,000, in 26.6 s here. Other runs take 24 lengths around the thresholds, and a few up to 20,000.
    - **Planted faults.** 31 faults were planted one at a time:
      - in the values: a lost carry, a wrong sign, a wrong shift;
      - in each step of the interpolation;
      - in the lengths of the additions at the end;
      - in the choice of method and in the scratch lengths.

      The tests caught all 30 faults that change a result. The 31st inverts the sign at -1 of both factors, which leaves the sign of their product, the only use made of them, unchanged.
    - **Miri.** The CI job `miri` also runs the four unit tests of `bigint::toom`, on shorter lists of lengths, in 136 s of Miri's clock.
  - **Thresholds.**
    - A sweep of eight pairs of thresholds timed products, squares and 3:2 products from 64 to 16,384 limbs. 128 for products and 160 for squares scored best: on geometric mean, their times were 1.6% above the best of the eight at each size, for both.
    - A second sweep of the product threshold, at 128, 136, 144, 152 and 160, kept 128: 1.1% above the best on balanced products and 0.8% on 3:2 products. The others were 1.7% to 3.6% and 5% to 12% above it.
    - At 128 limbs, its first size, Toom-3 is 1% to 6% slower than Karatsuba was in #297. That is the cost of one threshold for `toom33` and `toom32`: without `toom32`, a product of 192 by 128 limbs takes 16% to 20% longer.
  - **Time per call on the i5-10300H, `Int` → engine.** From `rust/ceexp_core/examples/engine_bench.rs`, in two full runs; the ranges cover both. The benchmark now also times products by a factor of `2n / 3 + 1` limbs, the shape of `toom32`, and sizes of 160, 384, 2,048 and 5,192 limbs.
    - **Products:** 1.72× to 1.90× from 32 to 96 limbs, 1.90× to 2.56× from 128 to 5,192 limbs, and 1.52× to 1.63× at 16,384.
    - **Squares:** 1.73× to 2.14× from 32 to 128 limbs, 1.95× to 2.56× from 160 to 5,192 limbs, and 1.57× to 1.62× at 16,384.
    - **Products by `2n / 3 + 1` limbs:** 2.11× to 2.42× from 192 to 5,192 limbs, and 1.86× to 1.91× at 16,384.
    - **Products by `n / 4 + 1` limbs:** 1.44× to 2.13× from 8 to 5,192 limbs, and 1.79× to 1.86× at 16,384.
    - **Powers of 3, of 10 and of a two-limb base:** 2.02× to 2.08× at 10,000 digits, and 2.17× to 2.24× at 100,000 (1.64× to 1.83× in #297).
    - **The ticket's objective.** From 10^4 to 10^5 digits (520 to 5,192 limbs), products are 1.91× to 2.56× and squares 2.00× to 2.56× as fast as `Int`, past the 1.5× the ticket aims at.
    - **Below 128 limbs nothing changed.** Timed alternately, this engine and the one of #297 are within 3.4% of each other there, the noise of these runs.
  - **Where the operands land.** Timed by a first version of the new benchmark, products at 32 and 56 limbs looked 6% to 10% slower than in #297. The same engine, timed by the benchmark of #297, showed no gap: the new factor had moved the others in memory. The new cells now run in a loop of their own, after those of #297.
- **Products by number-theoretic transforms (#299):** large products and squares run by number-theoretic transforms modulo three primes, rebuilt by Garner's method, in the new module `bigint::ntt`. Their butterflies are two new kernels of `ceexp_asm`, with AVX2 versions. A product of 10^6 decimal digits (51,906 by 51,906 limbs) takes 15.0 ms on one thread and 5.8 to 8.4 ms on the pool, against 63.5 to 64.2 ms for `Int`: the ticket aims at 25 ms.
  - **The transforms.**
    - The primes are `27 2^56 + 1`, `69 2^55 + 1` and `177 2^54 + 1`, of 61, 62 and 62 bits. Their product exceeds `2^183`. A product below `MAX_BITS` has at most `2^26` limbs, so each coefficient of the convolution of its limbs is below `2^154`, and Garner's method rebuilds it exactly from its three residues: three limbs, added into the product with their carries.
    - A transform has `N` points, the least power of 2 that holds the `an + bn - 1` coefficients. The forward transforms take Cooley and Tukey's butterflies, from natural to bit-reversed order, and the backward one Gentleman and Sande's, back to natural order: no step reorders the points.
    - Each prime fills one table: the roots `w^bitrev(i)`, each beside its factor for Shoup's product, doubled from 1 by products that do not wait on each other. The backward transform takes the same table and reads coefficient `i` at `-i mod N`.
    - The reductions are lazy (Harvey, 2014): the forward butterflies keep their values below `4p` and the backward ones below `2p`. The points multiply by Montgomery's product. The factor `N 2^-64` that it and the backward transform leave is taken out in advance, at no cost: the limbs of one operand reduce modulo `p` by a product of Shoup's with `2^64 / N mod p` instead of 1, and the points of a square are multiplied by it before they are squared.
    - Blocks of more than 1,024 points split in halves, so that each half runs all its levels while it is in cache.
  - **The butterflies in `ceexp_asm`.** `ntt_forward_level` and `ntt_backward_level` run one level of butterflies over blocks of `2 half` points, with one root and its factor per block. The scalar mirror defines them for every input and every modulus, and the safe wrappers check that the points fill whole blocks with one root each.
    - The AVX2 versions are inline assembly, as the shifts of #295, and take four butterflies at a time. AVX2 has no product of 64-bit lanes: `vpmuludq` multiplies their low 32-bit halves, so the high limb of a product takes four of them and the product modulo `2^64` three. For `p = c 2^k + 1` with `k >= 32`, `q p = q + (q c) 2^k` modulo `2^64` takes one, and four butterflies take eight. `vpcmpgtq` compares signed lanes, so the comparisons between unsigned limbs flip their top bits first.
    - They take the levels whose half blocks are whole vectors of four points, modulo such primes. The levels of one and two points, the last two of a forward transform and the first two of a backward one, and the other moduli run the mirror.
    - They write all sixteen vector registers and declare them clobbered, so the `vzeroupper` at their end loses nothing of the compiler's.
    - On a level of 4,096 points modulo `69 2^55 + 1` (`limb_bench`), with half blocks of 4 to 2,048 points, the forward butterflies are 1.41× to 1.60× as fast as the mirror's, and the backward ones 1.44× to 1.81×. Whole products of `2^13` to `2^18` points took 14% to 30% less time than with the mirror's butterflies (`CEEXP_ASM_MODE=adx`).
  - **Where the transforms take over.** Transforms of `N` points cost about the same for every product that takes them, while Toom-3 grows within that band of sizes, so the crossing falls at a different place in each band. `ntt::faster` reads it from two tables measured on the i5-10300H, in limbs of both operands together:
    - with the primes one after the other: from 3,900 for products at `2^12` points, never for squares; 6,000 for products and 6,600 for squares at `2^13`; 10,300 and 10,700 at `2^14`; 17,200 and 18,000 at `2^15`; and always from `2^16` points, where the transforms were 1.11× to 1.34× as fast as Toom-3 at the least sizes timed;
    - with the primes on three threads or more, which happens from `2^13` points: from 4,600 for both at `2^13`, and always from `2^14`, where they were 1.16× to 1.59× as fast.

    Each crossing comes from two runs, which agreed within a few percent; the threads made the second table noisier, and its crossings fell between 4,200 and 4,600. Products may thus go by transforms from 3,900 limbs in all, and squares from 4,600 (2,300 limbs each).
  - **Threads.** From 8,192 points on, with the feature `parallel`, the three primes run on three threads of the pool of `crate::threads`, and Garner's method splits its coefficients in three parts. The result does not depend on the threads.
  - **Memory.** Each prime takes `3N` limbs of the scratch, for its table and two transforms, so a product takes `9N` and a square `6N`, and Garner's method writes its second and third limbs into the spent tables. The scratch still grows with the operands: where the transforms may run, it holds that of either method. A product still allocates twice, its result and its scratch. `tests/engine_allocations.rs` first runs a square on the pool, which builds the pool before the counts. A power now sizes its scratch by its largest square and its largest product by the base, not by the room of its result, which also holds the shift by the powers of 2 at the end: that bound could ask for the scratch of transforms that never run, as it did for 10^100,000, whose largest square has 1,814 limbs.
  - **Tests.**
    - **Unit tests of `bigint::ntt`:**
      - the primes, their roots of unity and the constants of Garner's method;
      - the tables, and Shoup's and Montgomery's products;
      - products and squares against the schoolbook at every pair of lengths up to 40 limbs, and across the leaves of the recursion, up to 4,097 by 4,096 limbs;
      - all-ones operands, whose coefficients are the largest the convolution reaches, up to 3,001 limbs;
      - Garner's method up to the bound `2^26 (2^64 - 1)^2`;
      - the crossings in their bands, and the choice of `faster` at each of them.
    - **The butterflies.** The unit tests check both kernels of the mirror against products in `u128` for the three primes, with their bounds, and their panics. The parity tests compare every level with the mirror:
      - properties over eleven moduli: the three primes; other moduli `c 2^k + 1` with `k >= 32`, up to `2^64 - 2^32 + 1`, where `2p` wraps around; `3 2^31 + 1`, just outside that form; the prime 998,244,353, of the form with `k = 23`; 1 and 0;
      - every half up to 1,024 points at the edges of their bounds: all points equal to 0, `p`, `2p - 1`, `4p - 1` or `2^64 - 1`, with the root `p - 1` and with roots of all ones.
    - **Against `Int` at 10^5, 10^6 and 10^7 digits** (`tests/properties.rs`). Products, products one limb shorter, squares, all ones, all ones one limb shorter, and products by a third of the length, which go by blocks, around the first sizes and the crossings, where the transforms double, and at 5,191, 51,906 and, in the job `rigor`, 519,052 limbs.
    - **Powers** (`tests/properties.rs`): 3^209,590, of 10^5 digits, whose last square goes by transforms on the pool, and a base of 40 limbs to the exponents 2, 3, 5, 7 and 100, whose products by the base run by blocks.
    - **Against CPython.** gmpy2 is not a dependency of the project; CPython's `int`, which shares no code with `dashu-int`, stands in for it. `scripts/engine_product_fingerprints.py` printed fingerprints of `a b`, `a^2` and the square of all ones at 10^5, 10^6 and 10^7 digits, and `products_by_transforms_match_cpython` checks them, at 10^7 digits in the job `rigor` alone.
    - **Planted faults.** 33 faults were planted one at a time: in the tables, the loads, the recursion of the blocks, the products of the points and their scale, Garner's method and its constants, the threads, the scratch lengths and the choice of method; in the mirror's butterflies; in the blends, comparisons, shifts and form of the primes of the AVX2 versions; and in the bounds of the scratch of powers.
      - The tests catch 31. Two of them went through until tests were added: a shifted band in `faster`, which slows products without changing them, until the unit test `faster_follows_its_tables`; and a halved bound on the scratch of the products by the base in a power, until the powers of a base of 40 limbs to small exponents.
      - The other two change no result. A point of one operand left below `4p` in the product of the points still gives a value below `2p`, which the backward transform takes. And Garner's sum `r1 + p1 y2 mod p3` never reaches `2 p3`, because Shoup's product of `y2 < p2` exceeds `p3` by less than `0.14 p3`: its reduction by `2 p3` never subtracts.
    - **Miri.** The CI job `miri` also runs the nine unit tests of `bigint::ntt`, with leaves of 16 points and shorter lists of lengths, in 45 s of Miri's clock.
  - **Time per call on the i5-10300H, `Int` → engine.** From `rust/ceexp_core/examples/engine_bench.rs`, in Rust alone, so kernel time without the Python boundary: two full runs with the default features, whose ranges the figures give, and one run of products and squares on one thread. The benchmark now also times products and squares by transforms, in a loop of their own after the other cells, from 1,950 limbs to 10^7 digits.
    - **No cell is slower than `Int`.** The thinnest, 1.01× to 1.04×, are copies this ticket does not touch (`from_limbs` at 4,096 and 16,384 limbs).
    - **Products, with the pool:** 1.71× to 2.46× from 1,950 to 2,300 limbs, 2.70× to 5.76× from 3,000 to 9,000, 7.59× to 9.24× at 16,384 (1.52× to 1.63× in #298), 7.59× to 8.22× at 10^6 digits and 8.37× to 8.55× at 10^7.
    - **Squares, with the pool:** 1.98× to 2.06× at 2,300 limbs, 2.29× to 5.15× from 3,000 to 9,000, 6.00× to 6.19× at 16,384 (1.57× to 1.62× in #298), 6.94× to 7.41× at 10^6 digits and 7.57× to 7.66× at 10^7.
    - **On one thread** (`--no-default-features --features asm`, one run of products and squares): products 1.70× to 3.44× from 1,950 to 9,000 limbs, 3.88× at 16,384, 4.23× at 10^6 digits and 5.04× at 10^7; squares 1.95× to 3.21×, 3.26×, 4.00× and 4.73×.
    - **The ticket's objective.** A product of 10^6 digits takes 15.0 ms on one thread and 5.8 to 8.4 ms with the pool, against 63.5 to 64.2 ms for `Int`. At 10^7 digits: 206 ms on one thread and 99 to 104 ms with the pool, against 827 to 911 ms.
    - **Against #298**, timed alternately in two runs each, by the engine's best time: up to 1,024 limbs nothing changed (geometric mean of the ratios 1.001, every cell from 0.91 to 1.06, the noise of these runs); products of 2,048 limbs are 5% faster; from 4,096 limbs on, products take 0.33 to 0.46 of the time and squares 0.40 to 0.60, and at 16,384 limbs 0.15 and 0.17.
    - **Powers**, in one process, alternating with the engine of #298 (median of the paired ratios over 400 rounds, three runs): 10^100,000 takes 0.96 of its time, and 3^209,590, whose last square goes by transforms on the pool, 0.95 to 0.98; 10^10,000 does not change (0.995 to 0.998). Two copies of the engine of #298 in one process differ by up to 3% over 40 rounds.
    - **Up to 10^8 digits.** Outside the tests, once: the squares of all ones, and their products by one limb fewer, matched their closed forms up to 10^8 digits (5,190,520 limbs), in 1.2 s and 1.7 s.
  - **What differs from the ticket.**
    - **No NEON butterflies.** NEON also multiplies 32-bit lanes, two 64-bit products to a register, while aarch64 has `mul` and `umulh` for a full product of two limbs. Whether a NEON version could beat the mirror there could not be timed without an aarch64 machine. aarch64 runs the mirror, which the job `platforms` tests there.
    - **No AVX-512 version.** It would take eight butterflies at a time, but this machine has no AVX-512 to time it on; Intel SDE checks results, not speed. CPUs with AVX-512 run the AVX2 versions.
    - **Threads from 8,192 points, not 16,384.** Measured: on three threads, the transforms beat Toom-3 from 4,600 limbs in all, at 8,192 points. Below that, the transforms of one prime take some 100 µs or less, and waking the pool would take too large a share.
    - The loads, the products of the points and Garner's method stay in Rust, in `ceexp_core`.

### Division, gcd, roots and radix conversion in the integer engine, and `Int` on it (E3: #300, #301, #302, #303)
- **Division (#300):** the engine divides. `Integer::div_floor`, `div_ceil`, `div_floor_ceil` and `divmod_floor` follow Python's floor division and return `None` for a zero divisor, as those of `Int` do, and `div_exact` divides by a divisor known to divide. They run in the new module `bigint::div`. A division of 2 × 10^6 by 10^6 decimal digits (103,812 by 51,906 limbs), the shape of the telemetry's `divrem`, takes 49.7 to 51.6 ms against 196.2 to 198.5 ms for `Int`: the ticket aims at 70 ms.
  - **Methods.**
    - A divisor of one limb runs `divrem_1` of `ceexp_asm` (#295).
    - A longer divisor is shifted up to its top bit, and the numerator with it; the remainder is shifted back at the end. Both sit one after the other in the work, shifted or copied, so the rows of the schoolbook read the divisor at a fixed distance from the limbs they write. Reading the divisor in place, or from the buffer of the remainder, made some divisions by 512 and 1,024 limbs with quotients of 4 to 16 limbs up to 30% slower in a sweep, by amounts that changed from run to run with the addresses of the operands.
    - **A numerator as long as the divisor,** when the divisor needs a shift, takes no shift: the top three limbs of the numerator and the top two of the divisor, shifted on their own, give the quotient, of one limb, or one more, as a short proof in the code shows. One row of `submul_1` on a copy of the numerator then leaves the remainder, or the remainder less the divisor, which one addition of the divisor puts right. Against the shifts, such divisions ran 1.1 to 2.5 times faster, from 4 limbs to 4,096. They are the steps of a gcd. For longer quotients the same estimate from the top limbs was not kept: with quotients of 2 and 3 limbs it gained 6% and 4.6% on the shifts in the geometric mean of a sweep, but fell to 0.84 of them in some cells, and from 4 limbs of quotient up it lost up to 26%.
    - **Schoolbook.** Knuth's algorithm D, each limb of the quotient from Möller and Granlund's division of three limbs by two (algorithms 5 and 6 of *Improved division by invariant integers*, 2011). That estimate is exact for the top two limbs of the divisor, so the rest of the divisor, subtracted by `submul_1`, leaves it at most one too large, and one addition of the divisor puts it right. When the top two limbs of the partial remainder equal those of the divisor, the division of three limbs by two would overflow: the limb is `B - 1`, as a short proof in the code shows. A divisor of two limbs runs the division of three limbs by two alone.
    - **Burnikel and Ziegler**, from 48 limbs in the divisor and in the quotient, for lengths of any parity. A quotient of `n` limbs by a divisor of `n` splits into its top `ceil(n / 2)` limbs and its bottom `floor(n / 2)`. Each part of `k` limbs divides the top `2k` limbs of its partial remainder by the top `k` limbs of the divisor, recursively, and subtracts that estimate times the rest of the divisor, a product of `mul::mul` (Toom-3, or transforms at the largest sizes). The estimate is never below the quotient and exceeds it by 2 at most; each excess costs one addition of the divisor. A quotient longer than the divisor runs in blocks of the divisor's length from the top, after a first block of the remaining length.
    - **Exact division,** Jebelean's (*An algorithm for exact division*, 1993). The trailing zeros of the divisor, which the numerator shares, are shifted out of both. Then each limb of the quotient, from the bottom up, is the low limb of the partial remainder times the inverse of the divisor modulo `2^64`, and that multiple of the divisor comes off. Only the low limbs of each operand enter, as many as the quotient has, and no remainder is computed. From 320 limbs the quotient splits into a bottom half and a top half.
  - **The reciprocal of a limb.** `ceexp_asm::scalar::invert_limb`, where the division of three limbs by two starts, is now Möller and Granlund's algorithm 3, which divides nothing: a table of 256 entries of 11 bits, built at compile time, two steps of Newton's iteration on the top 40 bits of the divisor, a third on the whole limb, and a correction by one product. It takes 13.5–13.6 ns a call, against 33.4 ns for the definition's division of 128 bits by 128 that it replaces, and 27.2 ns for one division of 128 bits by 64. With checks of overflow on, it matched the definition at every limb within `2^22` of each end of each entry of its table, some 2.1 × 10^9 limbs, and at 2 × 10^8 random ones (outside the tests, once); a unit test checks the ends of every entry and 4,096 limbs inside each. The x86_64 and aarch64 versions of `divrem_1` keep their own reciprocals.
  - **Memory.** Up to 32 limbs together, the quotient, the remainder and the work of a division live in one buffer on the stack; up to 256 limbs, in a larger one; and up to 512, for a division with a remainder, in a third. Longer divisions take three vectors, and those of the quotient and of the remainder become the results; an exact division takes two, the quotient's and the work. A division whose results fit in two limbs allocates nothing. With vectors at every size, divisions of a few limbs were slower than `Int`: 0.90 at 4 limbs by 2, 0.95 for the exact division of 4 limbs by 2, and 0.90 for 50 limbs by 48. The buffer of 512 limbs came after the first full benchmark, where 98 limbs by 96 took three vectors and 438 ns, against 402 ns for `Int`.
  - **Thresholds.** A sweep timed divisions of `2n`, `1.5n` and `4n` limbs by `n`, and exact divisions with quotients of `n`, `2n` and `n / 2` limbs by `n`, from 32 to 2,048 limbs, against `Int` in the same process.
    - For Burnikel and Ziegler's method, 32, 40 and 48 limbs gave the same geometric mean of the ratios to `Int` within 0.4%: 1.864, 1.866 and 1.858. 64, 80 and 96 lost 0.8% to 3.6%, since the recursion then starts too late. 48 stays.
    - For the halves of the exact division, the schoolbook was faster than the halves at every size up to 256 limbs, by 3% to 27%: each half's product by the divisor is a whole product, of which the division needs only the low limbs. From 320 limbs the halves won: by 1.5% at 320 limbs, 7% at 384, 10% at 512 and 25% at 768. Without them, the exact division of `2n` limbs by `n` fell below `Int` from 1,536 limbs.
  - **Tests.**
    - **Unit tests of `bigint::div`:**
      - the reciprocal of two limbs against its definition `(B + v) d <= B^3 - 1 < (B + v + 1) d`, and the division of three limbs by two by `q d + r` with `r < d`, at the extremes of the top limbs, at random ones, and at six pairs of top limbs whose second correction meets its equality, found by solving that case's equation for the low limb;
      - the two rare corrections of the schoolbook, each from a numerator built to reach it, with a counter of each path in test builds: the addition of the divisor (`B^3` by `2^63 B^2 + 1`), and the limb `B - 1` when the top limbs match (`2^63 B^3 + 5 B^2` by `2^63 B^2 + 5 B + 1`);
      - the corrections of Burnikel and Ziegler, also built to reach them: an estimate two too large, from a divisor whose top half is `B^k / 2` over a bottom half of ones, one too large, and one with a top limb, from numerators whose top limbs are the divisor less one;
      - numerators as long as the divisor, by divisors that need shifts of 1 to 63 bits and by normalized ones, with `(q + 1) d - 1`, which makes the estimate one too large;
      - divisions at divisor lengths from 1 to 195 limbs and quotient lengths from 1 to 600, of random limbs and of runs of ones and zeros, normalized or not, with numerators `q d` and `q d + d - 1`: each result proves itself, `a = q d + r` with `r < d`, through the products of the engine;
      - every quotient length up to three times the divisor's for divisors of 48, 49, 96 and 97 limbs, each with a guard limb after the exact work;
      - exact divisions at the same shapes, with odd and even divisors and divisors with zero limbs at the bottom, around the threshold of the halves, and where the shift empties the top limb of the divisor.
    - **Against `Int`** (`tests/properties.rs`): properties of 1,024 cases on operands at the edges of the representations and of 128 cases on long operands, up to 450 limbs, numerators `q d + r` with the remainders 0 and `d - 1`; all pairs, of both signs, of 40 integers at the edges of the representations; and divisor lengths from 1 to 2,000 limbs with quotients of one limb, half, as many, twice and three times as many, every length to 300 and every 97th to 3,000 in the job `rigor`. Each case checks the five methods, `div_exact` on `a b / b`.
    - **Against CPython.** `scripts/engine_division_fingerprints.py` printed the fingerprints of the quotients and remainders of `divmod(a, d)`, `divmod(-a, d)` and of `a` by the low seventh of `d`, at 2 × 10^5 by 10^5, 2 × 10^6 by 10^6 and 2 × 10^7 by 10^7 digits, in 0.1 s, 3.5 s and 136 s. `divisions_match_cpython` checks them, at 10^7 digits in the job `rigor` alone, and divides each quotient times its divisor exactly. The fingerprints are of magnitudes, so the other two signs give the same.
    - **Allocations** (`tests/engine_allocations.rs`): no division of numbers below `2^128` allocates; divisions of 3 to 120 limbs, in each buffer on the stack and without work, allocate only the results that need the heap; and longer divisions, to 2,000 by 1,000 limbs, allocate three vectors, or two for an exact division, whatever the depth of the recursion.
    - **Planted faults.** 40 faults planted by hand, one at a time, in the reciprocals, the schoolbook, Burnikel and Ziegler's method, the exact division and the shapes of its work: the tests caught 36. Two new tests caught two more: the six pairs above, for the equality of the second correction of the reciprocal of two limbs, and the test of an estimate with a top limb. The last two change nothing. One takes `B - 1` for the limb also when the top limb of the partial remainder equals the divisor's and the second exceeds it, which cannot happen: that remainder is below `B d`, so its top two limbs never exceed the divisor's. The other keeps an emptied top limb in the shape of an exact division, where the clamp of the quotient's length that follows suffices alone. Five more faults, in the division of a numerator as long as its divisor, were all caught: 43 of 45 in all.
    - **Miri.** The CI job `miri` also runs the thirteen unit tests of `bigint::div`, on shorter lists of lengths and with the halves of the exact division from 16 limbs, in 103 s of Miri's clock.
  - **Time per call on the i5-10300H, `Int` → engine.** From `rust/ceexp_core/examples/engine_bench.rs`, in Rust alone, so kernel time without the Python boundary, in two full runs; the ranges cover both. The benchmark now also times divisions, in a loop of their own after the other cells, at divisor lengths from 1 to 51,906 limbs: `2n` limbs by `n` (`divrem`), `n` by `n / 4 + 1` (`divrem_quarter`), `n + 2` by `n` (`divrem_few`), and the exact division of a product of two operands of `n` limbs by one of them (`div_exact`).
    - **`divrem`:** 1.09× to 1.18× at 1 and 2 limbs, 1.54× to 2.04× from 3 to 4,096 limbs, 3.00× to 3.12× at 16,384, and 3.51× to 3.71× at 10^6 digits.
    - **`divrem_quarter`:** 1.13× to 1.53× from 4 to 32 limbs, 1.56× to 1.99× from 47 to 4,096, 2.03× at 16,384, and 2.44× to 2.47× at 10^6 digits.
    - **`divrem_few`:** 1.12× to 3.12× at every length, and 1.27× to 1.32× at 10^6 digits, where both take about 0.14 to 0.18 ms. 98 limbs by 96 are now 1.32× to 1.54× (0.92× before the buffer of 512 limbs).
    - **`div_exact`:** 1.22× to 1.62× at 1 and 2 limbs, 2.13× to 4.02× from 3 to 16,384 limbs, and 3.68× to 3.74× at 10^6 digits.
    - **The ticket's objective.** A division of 2 × 10^6 by 10^6 digits takes 49.7 to 51.6 ms, against 196.2 to 198.5 ms for `Int`, and its exact division 49.5 to 50.3 ms, against 195.5 to 198.5 ms. 10^6 digits by a quarter of them take 29.7 to 29.8 ms, against 76.5 to 76.7 ms.
    - **The other cells.** Of the 233 cells of the other operations, one in each run came out below 1×, a different one each time, both a shift or a copy that this ticket does not touch: `shl` at 4 limbs, 0.99× in one run and 1.02× in the other, and `from_limbs` at 16,384 limbs, 1.00× rounded, a copy of 128 KB in both. Three more runs of those two operations alone gave `shl` 1.03× to 1.12× at 4 limbs, and `from_limbs` 1.00× to 1.01× at 4,096 and 16,384 limbs (below 1 unrounded once, at 4,096), with the engine's fastest time below `Int`'s every time.
  - **What differs from the ticket.**
    - **No bidirectional exact division.** Jebelean's paper also splits the quotient between a division from the top and one from the bottom, each of half the length. The exact division here runs from the bottom alone, and at 10^6 digits takes as long as the general division.
    - **The reciprocal of a limb in the mirror.** The ticket names `invert_limb`; it is now algorithm 3 of the same paper, faster than the division it replaces, with no change to its results.
    - **`div_exact` of a non-multiple** has no meaning, as with `Int`, whose division by `dashu-int` says nothing of it either; a debug build checks each quotient by a product.
- **gcd, roots and modular powers (#301):** the engine takes gcds, roots and modular powers, in the new modules `bigint::gcd`, `bigint::root` and `bigint::modpow`. `Integer::gcd` returns the gcd of zero or more, as `math.gcd` does; `isqrt` and `iroot_floor` return the floor of the root, and `None` for a negative number or an order of zero; `pow_mod` follows Python's three-argument `pow` for an exponent of zero or more and a positive modulus, and returns `None` otherwise, as those of `Int` do. The gcd runs a binary gcd below `2^128`, Lehmer's method with windows of two limbs, whose quotients `lehmer_step` of `ceexp_asm` finds without a division in almost every step, and Möller's half-gcd from 400 limbs; square roots run Zimmermann's Karatsuba square root; higher roots run Newton's iteration from above, from a seed that a recursion on the top bits gives; modular powers run Montgomery's multiplication with a sliding window, and the Chinese remainder theorem for even moduli. The gcd of two numbers of 10^5 decimal digits takes 21.6 ms against 45.8 ms for `Int`: the ticket aims at 30 ms. A square root of 10^6 decimal digits takes 47.8 ms against 144.0 ms, where the ticket aims at 55 ms, and a gcd of two numbers of 2 × 10^6 digits takes 1.20 s against 16.3 s. Every cell measured, from 1 to 16,384 limbs, is at least as fast as `Int`.
- **Radix conversion (#302):** the engine writes and reads digits, in the new module `bigint::radix`. `Integer::to_decimal` and `to_radix_upper` write the digits of a radix from 2 to 36, letters in upper case, after a `-` for a negative number, and `to_radix_upper` returns `None` for any other radix; `from_decimal_digits` reads a non-empty string of ASCII decimal digits, leading zeros included, and returns `None` for any other text, as those of `Int` do. The values of chunks of 19 ASCII digits come from `decimal_chunks`, a new kernel of `ceexp_asm` with AVX2 and NEON versions. 10^6 decimal digits (51,906 limbs) take 100.8 to 119.4 ms to write, against 259.4 to 277.6 ms for `Int`, where the ticket aims at 120 ms, and 29.4 to 33.3 ms to read, against 118.1 to 125.3 ms, where it aims at 55 ms. Every cell measured, from 1 to 51,906 limbs, is at least 1.45 times as fast as `Int`.
  - **Methods.**
    - **Powers of 2.** The radix `2^s` takes `s` bits per digit and divides nothing. With `g = gcd(s, 64)`, each `s / g` limbs hold `64 / g` digits whole: one limb in bases 2, 4 and 16, three in base 8 and five in base 32. Such a group is copied to a window with a zero limb above it, so every digit, even one that takes its top bits from the next limb, is one shift of two limbs, without a branch; below `2^128` the number is one `u128`. Digit by digit, with a branch where a digit crosses limbs, bases 8 and 32 fell below `Int` at most lengths from 256 limbs, down to 0.85 of its speed.
    - **Other radixes.** The radix `b` packs `k` digits in a limb, the largest `k` with `b^k < 2^64`, and each division of the whole number by `b^k` gives `k` digits. Up to 16 limbs these divisions take Möller and Granlund's reciprocal of `b^k` (algorithm 4 of *Improved division by invariant integers*, 2011), from a table built at compile time for every radix, with no division instruction; longer numbers run `divrem_1` of `ceexp_asm`, whose loop is faster per limb but finds its own reciprocal with a division. Below `2^128` the number and its quotients are `u128` values, and up to 8 limbs the work lives on the stack. The digits of a chunk come from divisions by the radix as a constant, which compile to products; in base 10, by 100, two at a time, from a table of the pairs `00` to `99`.
    - **By halves.** Above 24 limbs, with `P_0 = b^k` and `P_(j+1) = P_j^2`, a number below `P_j^2` is `q P_j + r`, by the division of the engine (#300): `r` gives exactly `k 2^j` digits, zeros included, and `q` the ones above, each again by halves down to parts of at most 12 limbs.
    - **Reading.** The first 1 to 19 digits are the top limb, and each next chunk of 19 is one product of the number by `10^19` and one sum, in blocks of 64 chunks whose values `decimal_chunks` reads into a buffer on the stack. Above 9,728 digits, after one pass that checks every byte, the value is `high 10^(19 2^j) + low`, where the low part takes `19 2^j` digits, the largest such below the length, down to parts of at most 3,648 digits; the products are the engine's (#297 to #299).
    - **`decimal_chunks`.** Its mirror reads the top three digits of a chunk one by one, and the other sixteen as two words of eight bytes, by products within the word as `parse_eight_digits_unrolled` of fast_float does; one addition and one subtraction of the word check its bytes. The AVX2 version takes two chunks at a time, one in each half of a `ymm` register: less `'0'` in each byte, `vpmaddubsw`, `vpmaddwd`, `vpackusdw` and `vpmaddwd` gather the sixteen low digits of each chunk into two 32-bit lanes of eight digits, and `vpmuludq` by `10^8` and a sum into a limb; `vpsubusb` by 9 leaves zero in a byte exactly when it was a digit. The NEON version takes one chunk per `q` register: products by the weights 10, 100 and 10,000, each followed by `uaddlp`, which adds pairs of lanes into lanes twice as wide, and `madd` by `10^8`; `cmhi` against 9 marks the bytes that are not digits. Both return the mirror's values and verdict on every input; when a byte is not a digit, every value is zero.
  - **Thresholds.** From sweeps against `Int` in the same process, in bases 10 and 36 for the writing and in base 10 for the reading:
    - **Writing by halves** above 24 limbs, in parts of at most 12: from 16 to 24 limbs the two ways are within a few percent, and from 28 limbs the halves win by 10% or more. Parts of at most 12 limbs beat those of at most 6, 8 and 16 at most sizes from 28 to 4,096 limbs.
    - **`divrem_1` of `ceexp_asm` above 16 limbs:** the table's reciprocal wins up to 16 limbs, and the loop of `divrem_1` from 24.
    - **Reading by halves** above 9,728 digits, in parts of at most 3,648. Right above a lower entry the halves pay for their powers: with one threshold of 2,432 digits for both, 128 limbs ran at 1.47 times the speed of `Int`, against 2.2 times for the base case, which stays twice as fast as `Int` up to 512 limbs. With two thresholds, entries of 7,296 to 14,592 digits and parts of 2,432 and 3,648 digits gave within 7% of each other from 384 to 16,384 limbs; this pair had the best of their slowest sizes, 1.91 times.
  - **Tests.**
    - **Unit tests of `bigint::radix`:** the digits of every radix from 0 to 40 against `Int`, at lengths from 0 to 70 limbs, of both signs and of all ones; the powers `b^e` of every radix with `b^e - 1` and `b^e + 1`, at `e` around one, two and three chunks; the divisions by each chunk against `u128` arithmetic, at random values, shifted ones and the neighbours of multiples; long numbers from 65 to 1,500 limbs in bases 3, 7, 10, 12 and 36, and `10^e - 1`, `10^e` and `10^e + 1` up to `e = 20,000`; parsing at every length around the chunks and the thresholds up to 50,000 digits, long runs of zeros and invalid texts; and the reading by halves on short texts in parts of 19, 38 and 57 digits, against the base case.
    - **Against `Int`** (`tests/properties.rs`): properties of 256 cases on numbers at the edges of the representations in every radix from 0 to 40, whose decimal digits read back, and on texts of up to 120 digits after up to 30 zeros, with a character that is not a digit inserted anywhere; and of 24 cases on numbers of up to 300 limbs in every radix and texts of 9,400 to 10,100 digits, around the threshold of the reading by halves.
    - **Against CPython.** `scripts/engine_radix_fingerprints.py` printed, in 3.7 s, the fingerprints of the digits of a number of 300 limbs in every radix, of 5,191 limbs (10^5 digits) in bases 7, 10 and 36 and of 51,906 limbs (10^6 digits) in base 10, each also negative in base 10, and of the values of texts of 3,000, 10^5 and 10^6 digits after two zeros. `radix_conversions_match_cpython` checks them, at 10^6 digits in the job `rigor` alone.
    - **`decimal_chunks`** against digits read one by one, with every byte that is not a digit at every place of one to five chunks, and every version of the dispatch against the mirror (`tests/parity.rs`, properties of 1,024 cases on valid and invalid texts); the job `platforms` runs the NEON version on Linux aarch64 and macOS arm64.
    - **Planted faults.** 20 faults planted by hand, one at a time, in the divisions by a chunk, the work by halves, the digits of the powers of 2, the reading, and the mirror of `decimal_chunks` and its AVX2 version: the tests caught 19. One of them, a division by a chunk without its first correction, leaves a quotient that never shrinks, and its test pushed digits until it filled the memory of the machine; the script now caps the address space of each test binary at 6 GB. The twentieth changes nothing: the first correction taken also when `r = q0`, where Möller and Granlund's test is `r > q0`. Then `u - q d = q0` is not negative and, by their bound, below `2^64 - d`, so the second correction takes the extra step back. A first round also dropped the condition on the width before the high part in the writing by halves, and that changed nothing either: the zeros that the width asks for come after, in any case. The condition is gone.
    - **Miri.** The CI job `miri` already runs the whole suite of `ceexp_asm` and the unit tests of `bigint::radix`, so it also runs the new ones. Locally, `ceexp_asm` passed (40 unit tests and 15 of parity, in 593 s and 121 s of Miri's clock), and so did the six tests of `bigint::radix` (56 s), on shorter lists and with the reading by halves in parts of 19 to 57 digits.
  - **Time per call on the i5-10300H, `Int` → engine.** From `engine_bench`, in three runs: two of the radix cells, the second with Miri on another core, and one of every cell. The ranges cover the three. The radix cells now also time base 8, whose digits cross limbs.
    - **`to_decimal`:** 1.66× to 2.44× from 1 to 4 limbs, 1.49× to 1.96× from 8 to 4,096, 2.03× to 2.22× at 16,384, and 2.32× to 2.53× at 10^6 digits.
    - **`to_radix36`:** 2.03× to 2.72× at 1 and 2 limbs, 3.03× to 5.50× from 3 to 16, 1.95× to 2.41× from 32 to 4,096, and 2.16× to 2.36× at 16,384 limbs and 10^6 digits (102.4 to 115.4 ms, against 249.9 to 274.6 ms).
    - **`to_radix16`:** 1.82× to 2.73× at every length, 1.95× to 1.98× at 51,906 limbs.
    - **`to_radix8`:** 1.45× to 3.18× at every length, 1.53× to 1.60× at 51,906 limbs.
    - **`from_decimal`:** 1.50× to 3.07× from 1 to 16,384 limbs, and 3.55× to 3.82× at 10^6 digits.
    - **`decimal_chunks`** (`ceexp_asm/examples/limb_bench.rs`, one run): the AVX2 version is 1.05× to 1.31× as fast as the mirror from 1 to 5 chunks, 1.41× and 1.51× at 8 and 16, and 1.65× to 1.73× from 32 to 2,048 chunks; the reading takes them 64 at a time.
    - **The other cells.** In the full run, none of the 381 cells of the other operations came out below 1×. The closest were `from_limbs` at 16,384 and 4,096 limbs (1.01× and 1.02×), a copy that this ticket does not touch, the gcd of one limb (1.02×) and `shl` at 4 limbs (1.03×), the same ties as in earlier runs.
  - **What differs from the ticket.**
    - **Chunks of 19 digits,** not values of 10^9 or 10^18: a limb holds 19 decimal digits whole, so each product by `10^19` takes 19 digits, and the powers of the reading by halves are `10^(19 2^j)`.
    - **Other instructions.** AVX2 checks the bytes with `vpsubusb` on the digits less `'0'`, which the values need anyway, instead of `vpaddb` and `vpcmpgtb`; NEON gathers the digits by products by the weights and `uaddlp`, the unsigned form of `vpaddl`, and checks them with `cmhi`, that of `vcgt`.
    - **No table of pairs outside base 10.** The digits of the other radixes come from divisions by the radix as a constant, which compile to products; base 36 already runs 1.95 to 5.50 times as fast as `Int`.
    - **NEON not timed:** this machine has no aarch64; the job `platforms` checks the version against the mirror. **No AVX-512 version:** CPUs with AVX-512 run the AVX2 one.
- **`Int` on the engine (#303):** `ceexp_core::bigint::Int` is now a wrapper of the engine, `Int(Integer)`. Its methods, constants, operators and conversions keep every public signature of 3.0.1 and delegate to the engine, and `dashu-int` leaves `ceexp_core`. With `--no-default-features` its only dependency is `ceexp_asm` (`cargo tree -e normal`), and `rust/Cargo.lock` loses `dashu-int`, `dashu-base`, `num-modular` and `static_assertions`. `Integer::cmp_products` is new: it compares two products by the bit lengths of their factors, and multiplies them only when those lengths do not decide. `Int` writes its digits through `Formatter::pad_integral`, with the width, fill, alignment, `+` and zero padding of the primitive integers, as it did on `dashu-int`. Every cell of `engine_bench`, from one limb to 10^6 decimal digits, with products and squares to 10^7, is at least as fast as the `Int` of 3.0.1 on `dashu-int`, once the noise ties of `from_limbs`, a copy, are rerun alone. Each kernel of the telemetry is faster than in 3.0.1, with the fingerprints of 3.0.1.
  - **Oracles after `dashu-int`.** The tests that compared the engine with `Int`, while `Int` ran on `dashu-int`, now compare it with their own schoolbook arithmetic in `rust/ceexp_core/tests/schoolbook`:
    - sums, products, shifts and bits;
    - gcds by Stein's method;
    - digits by short divisions;
    - parsing by Horner's rule.

    That arithmetic is checked in turn against `i128`. Operands too long for it are checked as before, by identities of the engine and by the fingerprints of CPython, and now also by residues modulo the primes `2^61 - 1`, `2^62 - 57`, `2^63 - 25` and `2^64 - 59` and modulo `2^64`. The unit tests of `bigint::radix` keep their own short division.
  - **New properties.** 1,024 cases each, 4,096 in the job `rigor`:
    - `int_matches_schoolbook_through_its_api` runs every public operation of `Int` against the schoolbook, including the four forms of ownership of `+` and `-`. It checks the writing under fifteen combinations of sign, width, fill, alignment, zero padding and the alternate form, against the schoolbook digits and against `i64`.
    - `int_converts_machine_integers_as_schoolbook` checks the conversions from `i32`, `i64`, `u32`, `u64` and `i128`.
    - `the_engine_compares_products_as_schoolbook` checks `cmp_products` on products of every sign, on zero, and on products whose bit lengths are equal or one apart.
  - **`engine_bench` moved** to `benchmarks/engine_bench`, a crate of its own outside the workspace, which CI does not build and nothing ships. It times `Int` against the `Int` of 3.0.1 on `dashu-int`, kept in `src/dashu.rs` as the library target `int301`, its only use of `dashu-int`. Both sides are called across a crate boundary, as in #296 to #302. Compiled into the timing loop's own crate, the old `Int`, whose methods are not `#[inline]`, inlined into the loop. There its operations of one or two limbs (`shl`, `from_bytes`, `to_bytes`) ran 1.2 to 3.5 times as fast as they ever did as part of `ceexp_core`, That run showed the engine slower than `dashu-int` in 18 cells. Eleven were operations of one to eight limbs in `shl`, `from_bytes` and `to_bytes`. The other seven were ties at 0.95 to 1.00: `from_limbs` at 1,024 to 16,384 limbs, `divrem` at one and two limbs, `divrem_few` at two and the gcd at one. Run it with `cargo run --release --manifest-path benchmarks/engine_bench/Cargo.toml`.
  - **Same results.**
    - The eight kernels of the telemetry print the fingerprints of 3.0.1. So do its 32 operations of `Int` from 10^3 to 10^6 digits, on the inputs of ADR-0005, which in 3.0.1 ran on `dashu-int`.
    - The Python suite passes with `CEEXP_BACKEND=rust`: 573 tests. The seven suites of Hypothesis, which is not installed here, were skipped.
    - The 18 scripts of `scripts/cross_validate_verifiers.py` print the same output on `stdlib` and `rust`.
    - Miri passed the filter of the job `miri`: 60 unit tests of the engine, in 1,072 s of its clock.
  - **Planted faults.** 27 faults were planted, one at a time, and the properties caught all 27:
    - 13 in the delegations of `Int`: its writing, divisions, shifts, conversions, operators, negation, roots and digits;
    - 3 in `cmp_products`;
    - 11 in the engine (Karatsuba, differences, divisions, gcd, roots, modular powers, digits), all of a kind that the tests caught against `dashu-int` before.
  - **Time on the i5-10300H.**
    - **Kernels of the telemetry.** Two runs of each pair, each interleaving both versions in one process.
      - The first column covers the whole cycle so far, 3.0.1 to this commit. There, the radicals, power residues, primes and the cold Bernoulli table owe most of their gain to E0.5.
      - The second column isolates this commit, against `afef1ba`, whose `Int` still ran on `dashu-int`. The kernels that compute with big integers are 1.51 to 3.02 times as fast. The three that do not, whose code is unchanged, tie at 0.97 to 1.01.

      | Kernel | 3.0.1 / now | `afef1ba` / now |
      | --- | --- | --- |
      | `zeta_em_cold` | 1.84–1.87 | 1.51 |
      | `zeta_em_warm` | 1.91–1.93 | 1.90–1.91 |
      | `rad_batch` | 47.8–51.0 | 1.01 |
      | `modular_thermometer` | 2.90–3.04 | 2.90–2.91 |
      | `primes_up_to` | 4.36–4.41 | 0.97–0.99 |
      | `pi_interval` | 2.75–2.94 | 2.94–3.02 |
      | `certify_rec_cf` | 1.71–1.74 | 1.75–1.76 |
      | `power_residue_batch` | 3.07–3.17 | 1.00–1.01 |
    - **`engine_bench`, `dashu-int` → engine.** Three runs of all 456 cells.
      - **Closest cells.** `from_limbs` at 4,096 and 16,384 limbs came out at 0.96–1.01 and 0.99–1.01. It is a copy that this commit does not touch, and five runs of that cell alone put it at 1.01–1.08 and 1.00–1.01. Next come `shl` at four limbs (1.01–1.05), the gcd of one limb (1.02) and `divrem_few` at two limbs (1.03–1.04).
      - **At 10^6 digits:**
        - `mul` takes 5.3–8.7 ms against 63.1–66.0 ms, and `sqr` 3.9–4.3 ms against 42.6–49.8 ms; at 10^7 digits `mul` takes 85.8–112.4 ms against 862.9–1,027.5 ms;
        - a division of 2 × 10^6 by 10^6 digits takes 51.4–56.1 ms against 195.4–218.5 ms;
        - `isqrt` takes 44.7–48.9 ms against 145.2–152.1 ms;
        - writing takes 99.9–112.2 ms against 259.7–280.8 ms, and reading 32.0–34.0 ms against 126.3–128.4 ms.
      - **gcd.** At 16,384 limbs it takes 102.0–110.6 ms against 404.2–427.7 ms.
  - **What differs from the ticket.**
    - **Oracles.** The ticket names `dashu-int` as the parity reference during E2 and E3. After it, the Rust tests compare with the schoolbook arithmetic, residues, identities and CPython, as above. `gmpy2` remains an oracle through the Python suites in CI.
    - **Papers.** The ticket counts 16 suites of papers. `cross_validate_verifiers.py` runs 18 scripts: the 16 verifiers and the two JOSS scripts.
    - **`rust/ceexp_py`** had no third-party licence notice to remove: its wheels carry only its own `LICENSE`.

### Telemetry hotspots (E4: #304, #306, #307)
- **The Euler–Maclaurin kernel of `zeta` (#304):** `zeta::euler_maclaurin`, behind `ceexp.zeta_interval`, keeps the enclosures of 3.0.1 bit for bit. Cold, it runs 2.53 to 2.54 times as fast as in 3.0.1; the ticket aims at twice. Warm, with the Bernoulli table already filled, it runs 2.20 to 2.22 times as fast.
  - **Tangent numbers on `addmul_1`.** The recurrence of the tangent numbers, behind the Bernoulli table, adds a multiple of each entry of its column to the next, `x += c y`. That sum runs on `addmul_1` of `ceexp_asm`, through the new crate function `bigint::add_mul_limbs`, instead of a loop on `u128`.
  - **One division per interval.** The interval of each coefficient `B_{2j} / (2j)!`, and those of fractions, took `Decimals::div_int` twice, rounded down and then up. Both results come from the same quotient: `Decimals::div_int_bounds` computes it once and rounds it both ways.
  - **Verification.**
    - **Fingerprints.** The eight kernels of the telemetry print the fingerprints of 3.0.1.
    - **New tests.**
      - `bigint::add_mul_limbs` is checked against the operators of `Int`, with carries that run to the top limb and past it.
      - `Decimals::div_int_bounds` must equal `div` rounded down and up. Its two bounds must also enclose the exact fraction `num / den`, and be neighbours of `prec` digits unless they are equal.
    - **Oracle at 1,000 digits.** For k = 1 to 12, `zeta_interval(2k, digits=1000)` is no wider than 10^-1000. It overlaps the interval of `(-1)^(k+1) B_{2k} (2π)^{2k} / (2 (2k)!)` built on `pi_interval` at 1,040 digits. Those 12 intervals, and those of s = 3, 1/2, -3/2 and 7/3, are identical on `stdlib` and `rust`.
    - **Python and verifiers.**
      - The Python suite passes with `CEEXP_BACKEND=rust`: 573 tests. The seven suites of Hypothesis, which is not installed here, were skipped.
      - The 18 scripts of `scripts/cross_validate_verifiers.py` print the same output on `stdlib` and `rust`, `verify_geom_borwein.py` and `verify_root_carry_locking.py` among them.
  - **Planted faults.** Six faults were planted, one at a time, and the tests caught all six:
    - three in `div_int_bounds`: both bounds rounded up, both rounded down, and the upper bound of a zero quotient moved up;
    - three in `add_mul_limbs`: the top carry lost, the product written over `x` instead of added to it, and a carry stopped after one limb.

    The fingerprints of the telemetry caught only two of them. A bound one unit off in its last digit does not reach the 3,000 digits that the kernel certifies, so the faults of `div_int_bounds` are caught by its new test.
  - **Time on the i5-10300H.** Two harnesses outside the repository each hold two copies of `ceexp_core`, the old one from `git archive`. Each runs both copies in one process, interleaving them round by round and alternating which goes first. Each pair ran twice; a ratio is the median of the paired ratios, old / new.
    - **Kernels of the telemetry.** The other six kernels tie with #336 at 1.00 to 1.04: their code is unchanged.

      | Kernel | 3.0.1 / now | #336 (`ed91ea2`) / now |
      | --- | --- | --- |
      | `zeta_em_cold` | 2.53–2.54 | 1.30–1.31 |
      | `zeta_em_warm` | 2.20–2.22 | 1.16 |
      | `rad_batch` | 55.5–55.9 | 1.01–1.03 |
      | `modular_thermometer` | 2.97–3.07 | 1.01–1.04 |
      | `primes_up_to` | 4.25–4.26 | 1.00 |
      | `pi_interval` | 2.94–3.00 | 1.00–1.03 |
      | `certify_rec_cf` | 1.74–1.79 | 1.00 |
      | `power_residue_batch` | 3.12–3.13 | 1.00–1.02 |
    - **Other sizes.** `zeta::euler_maclaurin` ran at the parameters that `ceexp.zeta_interval` passes to it for s = 3, 1/2, -3/2 and 7/3, at 30, 100, 300, 1,000 and 3,000 digits. In 19 of the 20 cases it is 1.02 to 1.31 times as fast as on #336 cold, and 1.00 to 1.21 times warm. All 20 print the same output as on #336.
      - **The 20th case, s = 7/3 at 3,000 digits, ties:** 0.94 to 1.01 cold and 0.98 to 1.01 warm, over four runs.
      - **Why it ties.** Each call lasts 15 s, almost all of it in the `exp` and `ln` of the direct sum. There q (prec + 2) passes the 4,096 digits up to which the powers take integer roots, as in Python, and this commit leaves that code alone. The parts that it speeds up take about a second of those 15 s, as the whole call at s = 3 shows.
  - **What differs from the ticket.**
    - **Its points 2 and 3 came with #303.** Since `Int` runs on the engine, the decimal arithmetic of `decimal.rs` takes the engine's products and divisions for each size, with its cache of powers of 10 as before. The reduction of `B_{2j}` takes the engine's gcd and its exact division.
    - **No combined `x a + y b`.** Each step of the recurrence adds one multiple, `U(j, k) += c U(j, k - 1)`, so `addmul_1` is the whole kernel there.
    - **`mpmath`** is not installed here. The oracle above stands in for it, and CI runs the suites that use it.
- **The modular thermometer and the power residues (#306):** `analyzers::modular_thermometer`, behind `analyze_modular_thermometer`, and `operators::power_residue_batch`, behind `power_residue_window` (`iter_modular_residue`, `extinction_mask`), keep their values bit for bit. Kernel time of the thermometer over `10^12 + 1 ..= 10^12 + 200,000` in base 2 on the i5-10300H: 0.301 to 0.317 s in 3.0.1 → 0.078 to 0.080 s (3.87 to 4.08×; the ticket aims at 0.09 s), and 1.24 to 1.33 times as fast as on #337. `power_residue_batch` over `10^12 + 1 ..= 10^12 + 500,000` takes 0.0037 to 0.0040 s instead of 0.070 to 0.075 s in 3.0.1 (15.5 to 17.1×).
  - **Powers in batches: `ceexp_asm::powmod_batch`, a new kernel.** It computes `out[i] = (base mod n_i)^(e_i) mod n_i` for odd moduli `n_i ≥ 3`, with a table of versions like the limb kernels:
    - **Scalar mirror.** Montgomery's powering with `R = 2^64`, on four moduli side by side. The base 2 goes one bit at a time, with a branch-free doubling in place of the product by the base. Any other base goes by windows of 3 bits: 58 products for exponents of 40 bits and 86 for 62, against 80 and 124 one bit at a time.
    - **AVX2 and FMA, level `avx2`.** That level now also requires FMA, as x86-64-v3 does; a CPU that reports AVX2 without FMA runs at the level `adx`. The version takes 32 moduli below `2^50` side by side, using the floating-point unit as an exact multiplier of integers.
      - Each bit of the exponent takes one product `a r mod n`, with `a = r f` and `f` either 1 or the residue `b` of the base. The lane needs `b n < 2^51`.
      - `h = fl(a r)`, and `vfmsub` gives the exact error `l = a r − h`.
      - The quotient `q` is `h · fl(1/n)`, rounded with the constant `1.5 · 2^52`.
      - `a r − q n = fl(h − q n) + l` is exact and lies in `(−n, n)`; `n` is added where it is negative.
      - The block sets MXCSR to round to nearest, with every exception masked, for its run, and restores the caller's at the end. It also converts between integers and doubles itself. Its results therefore do not depend on the caller's floating-point environment.
      - On the i5-10300H, on one thread, it runs 5.0 to 8.3 times as fast as the scalar mirror.
    - **AVX-512 IFMA, level `avx512`.** 8 moduli below `2^52`, Montgomery with `R = 2^52` on `vpmadd52luq` and `vpmadd52huq`. It was checked under Intel SDE (Ice Lake server, Sapphire Rapids), which does not model timing, so its speed is unmeasured.
    - **NEON.** No version: there is no aarch64 machine here to time one, and a version enters the tables only when it is measured faster.
    - **Fallback.** A group with a modulus out of range, and the last lanes, take the scalar mirror.
  - **Residues on the kernel.** `power_residue_batch` sends the moduli from `2^16` on to `powmod_batch`, in chunks of 256, on the thread pool from 1,024 moduli as before. An even modulus `2^v m` goes as its odd part `m`, and the Chinese remainder theorem lifts the power back. Below `2^16`, the path of #312 stays.
  - **Leaves of the exact sum on machine words.** The leaves of up to 8 pairs (`num ← num · n + den · r`, `den ← den · n`) run on stack arrays of words, `bigint::fraction_sum_words`, instead of on `Int`, and allocate nothing.
  - **Joins that share their transforms.** A join `(n1 · d2 + n2 · d1, d1 · d2)` shares the transforms of its products when two conditions hold: the products would go by the number-theoretic transform, and its longest operand is less than twice as long as its shortest. It then transforms `n1`, `d1`, `n2` and `d2` once per prime, forms `n1 d2 + n2 d1` and `d1 d2` point by point, and transforms two results back: 6 transforms per prime instead of 9 (`ntt::join`). In a subtree of `SPLIT_MIN_PAIRS` pairs or more, where the three products ran on threads, the three primes now do.
  - **Verification.**
    - **Fingerprints.** The eight kernels of the telemetry print the fingerprints of 3.0.1.
    - **New tests.**
      - `ceexp_asm`: every version of `powmod_batch` against the scalar mirror, in the test of every table and in `tests/parity.rs`. That file draws any moduli, moduli below `2^52` (IFMA) and below `2^50` with small bases (FMA), and has groups of 8 and of 32 at the edges of each version.
      - `the_product_is_exact_at_the_edges` checks the product of the FMA version, in the same IEEE operations of `f64`, against exact integers where `b n` is just below `2^51` and `n` just below `2^50`.
      - `the_block_keeps_the_callers_mxcsr` runs that version under the four rounding modes, with flush to zero, and with the precision exception unmasked.
      - `ceexp_core`: the leaves against `Int` (`fraction_sum_words_matches_int`); `ntt::join` against three products, at lengths of up to 4,097 limbs; `Int::fraction_join` against its three products; and `power_residue_batch` against an exact oracle on every path, now with whole chunks of large moduli.
    - **Emulated CPUs.** Under Intel SDE 10.17 (Ice Lake server, Sapphire Rapids), the tests of `ceexp_asm` pass at the levels `avx512` (IFMA), `avx2` (FMA) and `adx`, and those of `ceexp_core` pass too.
    - **Miri** passes on `ceexp_asm` without the feature `asm`, and on the CI's filters of `ceexp_core`, whose `bigint::ntt` and `bigint::raw` hold the tests of the joins.
    - **Python and verifiers.**
      - The Python suite passes with `CEEXP_BACKEND=rust`: 573 tests, with the seven suites of Hypothesis, which is not installed here, skipped.
      - The 18 scripts of `scripts/cross_validate_verifiers.py` print the same output on `stdlib` and `rust`.
  - **Planted faults.** 29 faults were planted, one at a time, and all 29 were caught:
    - six in the scalar powering: a doubling left at the modulus or past it, a window digit that drops its low bit, a table of squares, the form of a base above `2^32` without `R^2`, four Newton steps for the inverse, and crossed lanes;
    - three in the residues: the CRT with `-m^-1`, 1 for a power of two as a modulus, and the lanes past 200 of a chunk dropped;
    - one in the leaves: the carry of their sum lost;
    - five in the joins: the denominator's scale dropped, `n2 d2` taken for `n2 d1`, the numerator one limb short, `d1` and `d2` swapped, and the second product dropped;
    - five in the IFMA version, under SDE: the wrong operand selected, a doubling not reduced, the carry of the low half lost, 1 as `2^52 - 1 mod n`, and lanes 4 to 7 reading the moduli of lanes 0 to 3;
    - nine in the FMA version: the negative remainder not corrected, the error term `l` dropped, exponents shifted by two bits a step, the factor always 1, the caller's MXCSR not restored, its own not set, the base read from the moduli, zero exponents giving 0, and steps counted from the shortest exponent.

    The dropped lanes of a chunk were caught first by the fingerprints alone; the test of `power_residue_batch` now covers whole chunks of large moduli and catches them.
  - **Time on the i5-10300H.** The two harnesses of #304 each hold two copies of `ceexp_core`, the old one from `git archive`, and run them in one process, interleaved round by round. Each pair ran twice; a ratio is the median of the paired ratios, old / new.
    - **Kernels of the telemetry.** The other six kernels tie with #337 at 0.97 to 1.02: their code is unchanged.

      | Kernel | 3.0.1 / now | #337 (`84a6372`) / now |
      | --- | --- | --- |
      | `zeta_em_cold` | 2.40–2.45 | 0.98–0.99 |
      | `zeta_em_warm` | 2.22 | 1.00–1.01 |
      | `rad_batch` | 52.2–56.6 | 0.97–1.02 |
      | `modular_thermometer` | 3.87–4.08 | 1.24–1.33 |
      | `primes_up_to` | 3.94–4.20 | 0.99–1.01 |
      | `pi_interval` | 3.06–3.09 | 1.00–1.02 |
      | `certify_rec_cf` | 1.67–1.78 | 1.00 |
      | `power_residue_batch` | 15.5–17.1 | 4.31–5.33 |
    - **Other residues, against #337.** Batches of 500,000 moduli from `10^12` in bases 3 and 10 run 5.50 to 6.11 times as fast. The moduli 1 to 500,000, in base 2, run 3.64 to 3.85 times as fast. Batches of 2,000 moduli run 5.24 to 6.22 times as fast. Moduli above `2^62`, which the vector versions do not take, run 1.17 to 1.35 times as fast. With `CEEXP_ASM_MODE=adx`, as on a CPU without AVX2 or FMA, every case ran 1.13 to 2.05 times as fast as on #337, and the thermometer 1.19 to 1.22 times.
    - **Exact sums, against #337.** From 1,000 to 50,000 pairs from `10^12`, and 2,000 to 10,000 near `2^63`, they run 1.04 to 1.30 times as fast.
- **The continued-fraction certifier (#307):** `expansions::certify_rec_cf`, behind `certified_interval` for continued fractions and `certify_expansion`, returns the same quotients as before. Kernel time on the Copeland–Erdős digits on the i5-10300H:
  - at 10^5 digits, 73.5 ms in 3.0.1 → 33.5 ms (2.16–2.17×; the ticket aims at 0.06 s), 1.22–1.24 times as fast as on #339;
  - at 10^6 digits, 1.91 s in 3.0.1 → 0.73 s (2.57–2.58×), 1.09–1.11 times as fast as on #339.
  - **Leaves on limbs.** The recursion of 2x2 half-gcd blocks ends in leaves of at most `DEFAULT_BASE_BITS` bits, where batches of quotients run on machine words and an exact division steps in when a batch certifies nothing. The leaves now keep the four endpoint values as limbs, and work on them as the half-gcd of `bigint::gcd` does:
    - **Remainders in one pass.** A batch of `k` quotients has the continuant `[[p_k, p_(k-1)], [q_k, q_(k-1)]]`, of single limbs and determinant `(-1)^k`. Its inverse takes each endpoint to its remainders in one pass of `mat2_apply` of `ceexp_asm`; for odd `k` the numerator and the denominator trade places, so that the matrix has determinant 1. The leaves took four products and two sums of `Int` per endpoint.
    - **The matrix of the leaf as a continuant.** The product of the step matrices that a leaf returns is kept as the continuant of its quotients, non-negative. Each batch updates its rows in one pass of `mul_1` and `addmul_1` per entry, instead of eight products of `Int`. On return it becomes the signed product of the step matrices, so the recursion above the leaves is unchanged.
  - **Profile at 10^6 digits.** The blocks of the recursion now take most of the time: the instrumented run spends 459 of its 794 ms applying their matrices to the endpoints, mostly in products by transforms. Sharing the transforms of those products, as the joins of #306 do, would need Garner's method for coefficients of either sign. That is left for later.
  - **SHA-256 (point 2 of the ticket): measured, and left to `hashlib`.** In a certificate of the Copeland–Erdős digits at 10^5 digits (96,709 terms), `_compute_terms_sha256` takes 12.74 ms of the 77.7 ms of `certify_expansion` (16.4 %). Hashing its 208,451 bytes takes 0.460 ms (0.59 %); the rest builds the decimal strings of the terms. `hashlib` runs on OpenSSL, which takes SHA-NI on x86_64 and the cryptographic extensions of ARMv8 where the processor has them. A kernel of `ceexp_asm` could at most match that, and none of its paths can be timed here: the i5-10300H has no SHA-NI, SDE does not model timing, and there is no aarch64 machine. As the ticket decided for a marginal hash, `ceexp_asm` gains no SHA-256 kernel and `terms_sha256` stays on `hashlib`, unchanged.
  - **Verification.**
    - **Fingerprints.** The eight kernels of the telemetry print the fingerprints of 3.0.1.
    - **New test.** `leaves_on_limbs_match_the_int_version` runs the leaves against the leaves on `Int` of #339, kept in the tests as its oracle. It draws 750 intervals and checks each with five caps on the terms, with and without the matrix; quotients and matrices must be equal. The intervals cover:
      - endpoints with denominators of their own;
      - close endpoints with a long shared prefix;
      - equal endpoints, the whole expansion of a rational;
      - a zero numerator;
      - a first quotient of more than one limb.
    - **Existing tests.** The certifier still matches its oracles from 8 to 9,000 bits at three cutoffs of the recursion, and still rejects negative endpoints and reversed intervals.
    - **Emulated CPUs.** Under Intel SDE 10.17 (Ice Lake server, Sapphire Rapids), the tests of `ceexp_core` pass.
    - **Python and verifiers.**
      - The Python suite passes with `CEEXP_BACKEND=rust`: 573 tests, with the seven suites of Hypothesis, which is not installed here, skipped.
      - The 18 scripts of `scripts/cross_validate_verifiers.py` print the same output on `stdlib` and `rust`.
  - **Planted faults.** 14 faults were planted in the leaves, one at a time, and the tests caught all 14: parity of the remainders exchanged; odd remainders left in exchanged buffers; continuant read from u in place; endpoints not exchanged after an odd batch; lower denominator not rounded up; upper numerator rounded down; continuant columns exchanged; even inverse with the wrong signs; long quotient keeps y in the second column; remainders not trimmed; continuant size not updated; batch limit one past the cap; exact quotients left out of the continuant; word batches left out of the continuant.
  - **Time on the i5-10300H.** The harnesses of #304 and #306 each hold two copies of `ceexp_core`, the old one from `git archive` (3.0.1 with the `dashu-int` of its lock, 0.6.3), and run them in one process, interleaved round by round. On a quiet machine, the harness against 3.0.1 ran twice and the one against #339 four times; a ratio is the median of a run's paired ratios, old / new, given as its range over the runs, and a time the lower of the medians of the two runs against 3.0.1.
    - **Kernels of the telemetry.** Over the four runs against #339, the seven kernels that this PR leaves alone have medians of 0.99 to 1.02; single runs of the two shortest, `power_residue_batch` at 3.5 ms on the thread pool and `modular_thermometer` at 70 ms, wander from 0.88 to 1.10.

      | Kernel | 3.0.1 / now | #339 (`f057d6e`) / now |
      | --- | --- | --- |
      | `zeta_em_cold` | 2.49–2.52 | 1.00 |
      | `zeta_em_warm` | 2.20–2.21 | 1.00 |
      | `rad_batch` | 54.07–54.63 | 1.01–1.02 |
      | `modular_thermometer` | 3.85–3.93 | 0.99–1.10 |
      | `primes_up_to` | 4.16–4.17 | 1.00 |
      | `pi_interval` | 2.96–2.98 | 0.99–1.03 |
      | `certify_rec_cf` | 2.17–2.18 | 1.22–1.25 |
      | `power_residue_batch` | 17.81–18.20 | 0.88–1.01 |
    - **The certifier at other sizes,** on the first `N` digits of the Copeland–Erdős constant:

      | Digits | 3.0.1 (ms) | now (ms) | 3.0.1 / now | #339 / now |
      | --- | --- | --- | --- | --- |
      | 10,000 | 2.8 | 1.2 | 2.22–2.28 | 1.63–1.66 |
      | 30,000 | 12.8 | 5.9 | 2.15–2.16 | 1.40–1.41 |
      | 100,000 | 73.5 | 33.5 | 2.16–2.17 | 1.22–1.24 |
      | 300,000 | 348.2 | 149.2 | 2.31 | 1.14–1.17 |
      | 1,000,000 | 1,910.9 | 726.1 | 2.57–2.58 | 1.09–1.11 |

### Rigor campaign (E5: #308)
- **Fuzzing (#308):** `rust/fuzz`, a cargo-fuzz crate of its own (its own workspace and lock, never part of a distribution), with six targets:
  - `fuzz_bigint_ops`: the arithmetic of `Int` on operands of up to 512 limbs, by identities and by residues modulo four primes computed without the engine, and every limb kernel of `ceexp_asm` at each level the CPU has against the scalar mirror;
  - `fuzz_ntt_mul`: products of 2,000 to 40,000 limbs, by residues;
  - `fuzz_bz_div`: divisions built from a known quotient and remainder;
  - `fuzz_lehmer_gcd`: gcds built from a known common factor and coprime cofactors, against Euclid's algorithm up to 400 limbs;
  - `fuzz_pow_mod_simd`: `powmod_batch` at each level against the mirror and against powers on `u128`, `power_residue_batch` on any moduli, and `Int::pow_mod`;
  - `fuzz_wheel30_sieve`: `primes_up_to` and `Primes::with_segment` against a plain sieve of booleans.
  - **Guard pages.** AddressSanitizer checks only the loads and stores that the compiler emits, not those of `asm!` blocks, so the buffers of each level's kernels sit against a page that can be neither read nor written, after them or before them: a kernel that touches one limb past either end faults at once.
  - **Campaign.** Locally, 10,500,001 inputs over the six targets, built with `cargo fuzz build --careful` (AddressSanitizer, debug assertions, and the standard library rebuilt with both), half on the kernels of the CPU and half on the scalar mirror: no panic, discrepancy or sanitizer report. The one failure found was in a target, not in the engine (a remainder of 1 with a divisor of 1), and is fixed. A read one limb past the end of an asm kernel, planted on purpose, faults on the guard page at once.
- **Sanitizers and Miri.** The tests of `ceexp_asm` and `ceexp_core` pass under AddressSanitizer, with the standard library rebuilt with it, at each level of the CPU (scalar, baseline, adx, avx2). Besides the CI's `miri` job, which runs all of `ceexp_asm` and the integer engine, Miri ran 72 of the 133 other unit tests of `ceexp_core` one by one without undefined behaviour (31 take more than ten minutes each under it; they reach the same kernels with larger inputs). Rust has no UndefinedBehaviorSanitizer: the checks it would add come from Miri, from the overflow checks and debug assertions of the fuzz builds, and from careful mode, which rebuilds the standard library with the checks of the preconditions of its unsafe functions.
- **Boundary gate.** `tests/test_boundary_gate.py` certifies, with the five expansions and on every backend installed, intervals at the edges where a heuristic would certify a wrong cylinder: partial sums of Liouville's constant with their tails, `1 - 10^-N` and `1/2 ± 2^-N`, quadratic units, and quotients of two limbs, of 300 digits and, for the continued fraction, of more than `10^5` digits. The backends must agree term for term and hash for hash, every certificate must verify with `strict_maximal=True`, and the quotients must be those of both endpoints by Euclid's algorithm. A Hypothesis property draws more quotients of up to 4,096 bits.
- **Four backends in CI.** `assert_agree` of the differential fuzzing also runs gmpy2 when it is installed, and the `rigor` job runs the whole suite again on `rust` with `CEEXP_ASM_MODE=scalar`: rust on the runner's kernels, rust on the scalar mirror, gmpy2 and stdlib must all agree.
- **CPUs.** The `asm-levels` job adds Skylake-Client (`Skylake-Client-noTSX-IBRS`) to the CPUs that QEMU emulates. aarch64 runs natively on GitHub's ARM runners (`platforms`, and the new `fuzz` job), which is stronger than emulation; AVX-512 IFMA stays under Intel SDE (`sde`).
- **CI.** A new `fuzz` job runs each target for two minutes in careful mode under AddressSanitizer, on x86_64 and on aarch64.
- **Report.** `docs/auditorias/2026-12-17-b5a11e4-campana-de-rigor-v4.md`, in Spanish, with the tables of the campaign.

### Thresholds, tables and cleanup (E5: #309)
- **Thresholds of the engine, calibrated (#309):** each size at which the integer engine changes method, and the length of a batch of `rad_batch` from which the sieve runs, can be overridden when `ceexp_core` is compiled, by a variable `CEEXP_TUNE_<NAME>` within bounds that its tests cover (`rust/ceexp_core/src/tune.rs`); no build of the distributed packages sets one. `benchmarks/calibrate_thresholds.py` builds the new example `calibrate` once per candidate value, times the builds in alternation, and requires every build to give the same fingerprints of the results.
  - On x86_64 (Intel Core i5-10300H, on a quiet machine, 5 rounds), the eight thresholds of the products, divisions and gcds keep their values: each curve of scores has its least at the current value or within 1 % of it. `RAD_SIEVE_MIN` goes from 64 to 4 values: batches of 4 to 48 consecutive values near `10^6` take 0.07 to 0.68 of the time (48 values in a fourteenth of the time that factoring each one took), and the conditions on the span and on the square root, unchanged, still keep the sieve from batches of large values. On aarch64 (the new CI job `calibrate (aarch64)`, on a Neoverse V3 of GitHub's ARM runners) `KARATSUBA_MUL` goes to 24 limbs and `GCD_DC` to 800, for 1.9 % and 2.4 % less time over the sizes they affect, `RAD_SIEVE_MIN` to 4 as on x86_64, and the other six keep their values; the build takes them from `cfg!(target_arch = "aarch64")`. The tables are in `benchmarks/results/calibration_x86_64.md` and `calibration_aarch64.md`.
  - The crossings of the transforms with Toom-3 move by 1 to 11 %, near which both methods take about the same time: on x86_64 the sequential table becomes 6,200/7,100, 11,100/10,900 and 16,800/18,100 limbs (products/squares) for `2^13`, `2^14` and `2^15` points, and the threaded one 4,100/4,200; at `2^12` points products still take the transforms from 3,900 limbs, and squares never do. On aarch64 the transforms cross earlier: at 3,500/3,700, 5,800/6,300 and 9,200/9,900 limbs for `2^12`, `2^13` and `2^14` points, from 16,400 at `2^15`, and at 4,100 for both with threads.
  - `RAD_SIEVE_SPREAD` stays at 8: it also bounds the memory of the sieve, whose table takes 8 bytes per number of the span. Raised, it would speed up the batches of 4,096 values whose spread lies between 8 and the new bound: at 32, those of 16 and 32 numbers per value take 0.12 and 0.21 of the time; at 128, those of 64 and 128 take 0.41 and 0.82, for a table 4 or 16 times larger. It waits for a sieve by windows, whose table would not grow with the span.
  - The unit tests of `ceexp_core` pass at the lowest value of every bound, with the ordered pairs as close as they may be, with the two thresholds of the gcd in either order, and with every threshold at its highest. The test of the paths of the gcd now counts them only with the distributed thresholds, and its last draw exceeds the half-gcd's threshold too: at a gcd threshold of 24 limbs its draws reached no long division in the half-gcd, though every gcd came out right.
- **Release 4.0 against 3.0.1 (#309):** `benchmarks/bench_release.py` compares this checkout with any release, its `ceexp-core` included (`--baseline-native`), in fresh processes. With `ceexp-core`, the 16 public calls of the contract take from 1.00× to 2.61× less time than under 3.0.1 (`compute.pi.digits` 2.22×, `zeta_interval` 2.14×, `rad_sequence` 2.32×, `analyze_modular_thermometer` 2.61×), with the same SHA-256 digests under all eight configurations, and the kernels alone from 2.20× (`certify_cf_ce100k`) to 69.0× (`rad_window`) less (`benchmarks/results/telemetry_v4.0.0.md`). Peak memory changes by −12.1 to +2.0 MiB: the scratch of the transforms adds 2.0 and 1.6 MiB to `certify_decimal_maps` and `compute.pi.digits`. With `gmpy2` too, the calls whose time goes to its paths in Python stay level. The engine is not slower than `dashu-int` in any cell of `benchmarks/engine_bench`.
- **Each emulated CPU must get its level (#309, from the review of #308):** `cpu_report --expect LEVEL` fails when the dispatch chooses another level. `asm-levels` expects `baseline` on qemu64 and Haswell, `avx2` on Broadwell and Skylake-Client, and `adx` on a Broadwell without FMA (`-cpu Broadwell-noTSX,fma=off`), the one CPU of the loop with AVX2 but not the level avx2; `sde` expects `avx512` on its Ice Lake server and Sapphire Rapids.
- **The butterflies of the transforms in the fuzzing (#309):** `fuzz_bigint_ops` also compares `ntt_forward_level` and `ntt_backward_level` at each level with the mirror, on buffers against guard pages: modulo the three primes of `bigint::ntt`, other moduli that the AVX2 versions take or leave to the mirror, or any limb, with points and roots in the bounds of the transforms or as they come. 609,314 inputs in 900 s, careful mode, under AddressSanitizer, at the levels scalar, baseline, adx and avx2 of the i5-10300H: no failure.
- **No SHA features in the dispatch (#309):** `ceexp_asm` no longer reads SHA-NI or the SHA-2 extension of ARMv8, which no kernel uses: the SHA-256 of the certificates stays on `hashlib`, as #307 measured and decided, and ADR-0012 now records it. `ceexp_core.cpu_features()` no longer lists `sha` or `sha2`; on aarch64 its `detected` is empty.
- **Short quotients of the exact division (#309):** `div_exact` keeps its quotient and its work on the stack up to 512 limbs, as the division does, instead of two vectors: short quotients, such as those of a fraction reduced by a large gcd, spent most of their time allocating, zeroing and copying. Timed against the previous code in alternation on a quiet machine (best of 7 rounds, on one core), the 62 sizes that the new buffer takes, divisors of 64 to 250 limbs with quotients of 1 to 64 limbs, take 0.45 to 0.99 of the time (geometric mean 0.69), the shortest quotients gaining the most, and none is slower; the 50 sizes outside it, which run the same code, differ by at most 1.4 %.
- **The auditor's notes on the power residues (#339):** the AVX2+FMA kernel loses a redundant broadcast after its loop; its proof now bounds `a r / n` by `max(b, 1) n - 1 <= 2^51 - 2`, which covers `b = 1`; and the offsets that the assembly reads in `Block` are checked at compile time.
- **Static cleanup (#309):** `cargo clippy --workspace --all-targets -- -D dead_code -D warnings`, `ruff` and `mypy --strict` report nothing, and no tracked file names an external tool.

### Release (E5: #310)
- **Version 4.0.0** for `ceexp` and `ceexp-core`, which keep sharing their number: `ceexp.__version__`, the workspace of `rust/Cargo.toml` and its three lock files, `CITATION.cff`, `README.md` and `docs/api.md`; the extra `ceexp[rust]` requires `ceexp-core~=4.0.0`. The contract stays at version 10.
- **ADR-0013** records the release: the engine of ADR-0011 and the kernels of ADR-0012, no external mathematical dependency in `ceexp_core`, the kernels chosen at run time, the no-regression gate as a condition of the release, and thresholds calibrated per architecture. ADR-0004 and ADR-0006 to ADR-0012, which releases 3.0 and 4.0 implemented, are now Accepted.
- **Certificates of the papers:** the manifests of Papers 8, 11, 13 and 14 are regenerated: only their 34 fields `ceexp_version` change, and the README of each paper pins the new SHA-256 of its manifest.
- **Plans:** `docs/plans/README.md` records the state of the cycle and what waits for 4.1.0.

## 3.0.1 (2026-12-14)

### Native Rust Hot-Kernel Optimizations (`ceexp_core`, `#![forbid(unsafe_code)]`, 0 new dependencies)
- **Montgomery modular exponentiation (`rust/ceexp_core/src/operators.rs`):** `power_residue` uses division-free 64-bit Montgomery multiplication (`mont_neg_inv` + `mont_mul`) for all odd moduli $n \ge 3$ (measured `3.67×` faster on 200k odd moduli at $10^{12}$: `0.0708 s → 0.0193 s`, identical checksum).
- **Division-free base-$2^k$ & two-digit base-10 formatting (`rust/ceexp_core/src/digits.rs`):** Power-of-two bases use bit-shifts/masks (`concatenation_digits` 20M base-16: `0.2088 s → 0.1194 s`, `1.75×`) and base 10 uses 2-digit lookup tables (`00..99`) dividing by `100` (`champernowne_digits` 20M base-10: `0.1084 s → 0.0407 s`, `2.66×`).
- **L1 bit-packed prime sieve (`rust/ceexp_core/src/sieve.rs`):** Replaced `Vec<bool>` with bit-packed `Vec<u64>` (`32 KiB` per 262,144-candidate segment) and `trailing_zeros()` extraction (`primes_up_to(50M)`: `0.1128 s → 0.0845 s`, `1.33×`).
- **Certificates:** Refreshed P8, P11, P13, and P14 certificate manifests and README SHA-256 digests for `ceexp v3.0.1` (`118/118` Rust unit tests + `51/51` `proptest` properties passing).

## 3.0.0 (2026-12-14)

Release 3.0 adds optional Rust kernels for the computational core of `ceexp`: the separate package `ceexp-core`, installed with `pip install "ceexp[rust]"` from wheels for Linux, macOS and Windows. The public Python API is unchanged, and every backend returns the results of the pure-Python reference bit for bit. The issues of epic #240 call this release `v4.0.0`; 4.0 is reserved for the assembly kernels planned for later.

### Release (R5.3: #264)
- **Versions:** `ceexp` and `ceexp-core` are both 3.0.0, and from now on they are released together under one number. The new extra `ceexp[rust]` requires `ceexp-core~=3.0.0`. `tests/test_docs_sync.py` checks the two versions and the extra against each other, and the publish workflow checks the versions against the release tag ([ADR-0010](docs/adrs/0010-version-3-0-ruedas-multiplataforma-reproducibles.md)). The classifiers of `ceexp` add Python 3.14 and `Operating System :: OS Independent`.
- **Wheels:** on a published release, `publish.yml` builds an abi3 wheel of `ceexp-core` for CPython 3.11 and later on each of Linux x86_64 and aarch64 (manylinux2014), macOS arm64 and x86_64, and Windows x86_64, plus an sdist. It runs the whole suite on each wheel with `CEEXP_BACKEND=rust`, then publishes `ceexp-core` with Trusted Publishing and attestations, and `ceexp` after it.
- **Reproducible builds:** the wheels carry the date of the last commit (`SOURCE_DATE_EPOCH`), `rust/.cargo/config.toml` passes `/Brepro` to the MSVC linker, and the `ceexp-core` wheel leaves out the bytecode of a development install. `scripts/check_reproducible.py` compares two builds and names the archive members that differ.
- **CI:** two new jobs, 13 in all.
  - `platforms` runs on Linux (x86_64, aarch64), macOS (arm64, x86_64) and Windows (x86_64), with Python 3.11 and 3.14. Each entry runs the Rust tests, builds the wheel twice from a clean build directory (the two wheels must be identical), and runs the whole suite on pure Python, then again on the installed wheel with `CEEXP_BACKEND=rust`.
  - `wasm` runs the Rust tests without the feature `parallel`, then builds and lints `ceexp_core` for `wasm32-unknown-unknown`.
  - `build-package` also builds the `ceexp` wheel twice and compares the two.
  - `.gitattributes` keeps LF line endings in every checkout, Windows included.
- **Pure-Python speed:** without `ceexp-core`, the functions that run once per term (`rad`, `rad_sequence`, `modular_power_residue`, `iter_modular_residue`, `extinction_mask`, `mobius_teichmuller_antiseq`, `normalized_residue_fraction`, `format_in_base` and `detect_patterns`) no longer ask for a kernel. The dispatch added by R4.2 and R5.1 had made them 9 to 38 % slower than in 2.5.0 (measured on 100,000 to 200,000 terms). `iter_z_inv_b_primes` and `iter_z_inv_b_semiprimes` filter in their own loop again, without the second generator that R4.1 had put between each term and the caller (about 2 % of their time). Without `ceexp-core`, the four generators of the benchmark below (primes, semiprimes, records of τ_2 and primes of Z[1/10]) remain 1 to 5 % slower than in 2.5.0: each term still passes through the generator that chooses between the native stream and the Python code. Outputs are unchanged, and `tests/test_backend_selector.py` checks that no kernel is asked for.
- **Against 2.5.0:** `benchmarks/bench_release.py` times 16 calls of the public API, each in a fresh process, under 2.5.0 and 3.0, with and without `gmpy2` and `ceexp-core`. Every result must have the same SHA-256 digest under all six configurations. With `ceexp-core`, the calls run 2.7 to 33 times faster than under 2.5.0, and 1.02 to 32 times faster with `gmpy2` in both. Without it, 3.0 takes 99 to 102 % of the time of 2.5.0 in 12 of the 16 calls; its imports hold 20.3 MiB instead of 23.0 MiB, and no call peaks higher. All figures: Intel Core i5-10300H, tables in the [contract](docs/native/contract.md#release-30-against-v250).
- **Certificates:** the manifests of papers 8, 11, 13 and 14 (`paper8_certificates.json`, `paper11_certificates.json`, `paper13_certificates.json`, `paper14_certificates.json`) record `ceexp_version` 3.0.0. Regenerated on 3.0, they differ from those of 2.5.0 in that field alone, and the README of each paper gives the new SHA-256 digest.

### Native Kernels (R5.2: #263)
- **Property tests, differential fuzzing and cross-validation** (no new kernel; contract version 10 unchanged):
  - `rust/ceexp_core/tests/properties.rs` holds 50 `proptest` properties. They call the kernels of contract versions 1 to 10 directly and compare them with oracles written in the test file: trial division, digits by repeated division, long division, exact rational arithmetic, the definitions of the expansions, of their cylinders and of the Oppenheim expansions under every scheme, polynomials with planted rational roots, naive series convolutions, records and decimal levels by brute force, root chains at one precision that doubles until every carry is certain, and the inequalities that define each enclosure (ζ(2k) from the Bernoulli numbers included). Where a kernel refuses arguments of its own domain (a quotient by an interval that holds 0, an Oppenheim ratio above `a − 1`, a periodic orbit, an ambiguous carry), they draw them too and require the refusal. `cargo test` runs 24 to 1,024 cases of each property; `PROPTEST_CASES` sets another number.
  - `tests/test_differential_fuzz.py` holds 19 Hypothesis properties. They run the public functions of `ceexp.generators`, `ceexp.operators` and `ceexp.analyzers` under the `rust` backend and under `force_stdlib()`, which must agree exactly, exceptions and their messages included. The draws straddle every threshold of the dispatch, the 64-bit limit of the kernels and the length at which batches go to the thread pool, and mix in the elements that the kernels refuse. `CEEXP_FUZZ_EXAMPLES` sets the examples of each property (40 by default).
  - `scripts/cross_validate_verifiers.py` runs the 16 `verify_*.py` scripts (P1–P4 and P6–P17) and the two JOSS scripts with `--verify` (P5) under `stdlib`, `gmpy2` and `rust`. It requires every run to pass and the three outputs to agree line by line, once durations, sizes, ratios, timestamps, worker counts, package versions and backend names are masked, with the padding of their fixed-width fields. All 18 scripts agree.
  - `tests/test_api_golden.py` passes on the three backends with its fixture unchanged.
  - `proptest` 1.11 (MIT OR Apache-2.0) is a dev-dependency of `ceexp_core`, built without its default features. It is not compiled into the extension or the wheels.
- **CI:** the new job `rigor`, the eleventh, runs the properties with 4,096 cases each, the fuzzing with 400 examples of each property, and the cross-validation on the three backends. [ADR-0009](docs/adrs/0009-rigor-nativo-propiedades-fuzzing-y-validacion-cruzada.md) records the decision, which brings this fuzzing forward from the audit before a release (level 3 of ADR-0003) to every pull request. `README.md`, `AGENTS.md`, `CONTRIBUTING.md`, the pull request template and the [contract](docs/native/contract.md) describe the three layers.

### Native Kernels (R5.1: #262)
- **Analyzers in Rust (contract version 10, `NATIVE_CONTRACT = 10`):**
  - `analyze_modular_thermometer` forwards an exact `list`, `tuple` or `range` of at least 8 terms, with an `int` base up to `2^64 − 1`, to `ceexp-core`, which computes the power residues, the extinction and Fermat counts and the exact sum of `(b^n mod n) / n` in one call. The sum is the unreduced pair `(num, den)` of the Python product tree: without reduction the pair does not depend on the order in which the fractions are joined, so the report is the same field by field, `_sum_num` and `_sum_den` included, although the kernel splits the terms in halves.
  - `detect_patterns` takes the radicals of an exact `list`, `tuple` or `range` of at least 8 elements from `ceexp-core`, in windows of up to 65,536 elements that skip the integers below 1. A window stops before an element that is not an `int`, or an `int` past `2^64 − 1`; Python computes that element, or raises its exception, and the next window reads the list from there, with its current length. Over other iterables and shorter sequences, each `int` from `2^7` to `2^64 − 1` goes to the scalar `rad` of version 9.
  - The new Rust module `analyzers.rs`, and `threads.rs`, which now holds the thread pool of version 9: besides the long batches, it sums the two halves of every subtree of 256 pairs or more of an exact sum on two threads. The values are the same on any number of threads, in a forked child and without the Cargo feature `parallel`.
  - The seismograph and `ExperimentMatrix` need no new kernel: their certified expansions already forward to the kernels of contract version 5. Their float64 divergence, JSON payloads, SHA-256 digests and cache, Markdown and LaTeX exports, and the process pool of `workers > 1` stay in Python, unchanged.
  - Against pure Python, on 8 threads, the thermometer is 4.0 to 22 times faster over 1,000 to 100,000 terms (3.6 to 6.1 times on one thread), and `detect_patterns` 5.4 to 25 times over ranges of 1,000 to 100,000 integers and 125 to 470 times over integers near 2^34 and 10^12, where the Python loop divides up to the square root. From the kernels of version 5, the seismograph is 1.3 to 2.4 times faster and a 2 × 2 `ExperimentMatrix` 1.9 times.
  - There is no `gmpy2` threshold: the analyzers do not use `gmpy2`, so `auto` forwards wherever the explicit `rust` backend does. Under 8 elements `ceexp` keeps the Python loops: on small terms they return sooner than the kernels or less than a microsecond later, although on terms near 2^40 the thermometer kernel is faster from 2 terms on (3.93 against 7.18 µs); one threshold per analyzer keeps the dispatch simple. A window over elements that are all below 1 costs 0.6 to 0.9 µs more than the Python loop that skips them.
  - Unlike the lazy operators of version 9, the analyzers run no code of the caller between reading a sequence and computing its values: they return exactly what `v2.5.0` returns, with no difference to document.
  - The kernels refuse, and `ceexp` runs the Python code instead, sequences other than exact lists, tuples and ranges, a thermometer sample with an element that is not an `int` from 1 to `2^64 − 1`, a base beyond `2^64 − 1`, and sums that do not fit in memory.
  - `ceexp.analyzers.dynamics`, `ceexp.analyzers.analytic`, the argument checks, the error messages and the reports stay in Python.
  - All figures: Intel Core i5-10300H, harness `benchmarks/bench_native_analyzers.py`, tables in the [contract](docs/native/contract.md).
  - A `ceexp-core` built for contract version 9 is now ignored, and `RUST_UNAVAILABLE_REASON` says so; rebuild it from `rust/ceexp_py`.
- **Tests:**
  - `tests/test_native_analyzers.py` calls both kernels directly and compares them with the Python analyzers under `force_stdlib()`: the thermometer over ranges, tuples, Carmichael numbers, powers of 2 and 10, random samples up to 64 bits and integers near `2^64`, in eight bases; long sums on the thread pool against `_pairwise_rational_sum`; windows of radicals over lists, tuples and ranges (decreasing, negative and near `2^64` included), where they stop and what they skip; long batches in a forked child; the exception type of every refused argument; and that the package `ceexp_core` exports every function of its type stubs.
  - `tests/test_native_dispatch.py` checks which calls are forwarded and which kernels they reach, that both analyzers start exactly at their thresholds, that `auto` forwards while the `gmpy2` backend never does, that arguments outside the native domain (subclasses, iterators, `bool`s, floats, strings, zeros and elements past 64 bits) run the Python code with its errors, that refused kernels give the Python result, that a list changed by the Python code of one of its elements is read as the Python loop reads it, and that the digest and the JSON, Markdown and LaTeX exports of an `ExperimentMatrix` are the same on every backend.
  - Rust unit tests compare the exact sum with the product tree of the Python code and with the definition, around the leaves and the splits and on the thread pool, the counts and the sum with square and multiply in 128-bit arithmetic, and the batches and `join` of `threads.rs` with and without the `parallel` feature.

### Native Kernels (R4.2: #261)
- **Operators in Rust (contract version 9, `NATIVE_CONTRACT = 9`):**
  - `ceexp.operators` forwards `rad`, `modular_power_residue` (and so `normalized_residue_fraction` and `mobius_teichmuller_antiseq`) and `format_in_base` to `ceexp-core` from measured thresholds (`n ≥ 2^7`, `n ≥ 2^12`, five digits in a base other than 10), and builds the digit strings of `concat_digits`, `pad_const`, `pad_linear`, `cross_pad`, `hex_combine`, `staircase_digits` and `radical_embed_digits` there in one call.
  - The lazy operators `rad_sequence`, `diag_rad`, `iter_modular_residue` and `extinction_mask` remain Python generator functions. Over an exact `list`, `tuple` or `range` of at least 16 elements they read ahead, a window at a time (64 elements, doubling up to 65,536), which runs no Python code and consumes nothing; every other iterable is read one term at a time, as before. A window stops before an element its kernel does not take, and Python computes that term or raises its exception. [ADR-0008](docs/adrs/0008-operadores-con-ventanas-nativas-y-rayon-opcional.md) records the design and its one difference: an element of a list changed by the caller while a lazy operator runs over it, ahead of the terms received, keeps its old value.
  - Windows of 1,024 terms or more run on a `rayon` thread pool of `ceexp-core` (`RAYON_NUM_THREADS` threads, or one per logical CPU), behind the default Cargo feature `parallel`; a build with `--no-default-features` starts no thread, for WebAssembly. A child forked after the pool was built, and a process where the pool cannot be built, compute the windows on the calling thread.
  - The new Rust module `operators.rs` returns the same values as the Python code: radicals by trial division and Pollard–Brent with deterministic Miller–Rabin, `rad(a * b)` as `lcm(rad(a), rad(b))` past 64 bits, power residues by square and multiply, digits in a base (by divide and conquer past 64 bits), the zero-padded concatenations with the reads and cuts of the Python loop, and the radical embedding over the segmented sieve.
  - Against pure Python, the scalars are 1.2 to 109 times faster on 200 calls (`rad` on 8 to 32 bits, most at 32 bits, where the Python loop divides up to the square root; the power residue on 13 to 64 bits; `format_in_base` on 64 bits), the digits past 64 bits 10.6 to 7,169 times, the lazy operators 4.0 to 86 times over ranges and lists and 1.8 to 3.5 times over iterators, and the digit builders 5.5 to 280 times. On 8 threads, the lazy operators over 5,000 to 100,000 elements run 1.4 to 4.1 times faster than on one.
  - There is no `gmpy2` threshold: the operators do not use `gmpy2`, so `auto` forwards wherever the explicit `rust` backend does. Below the thresholds, and over sequences of up to 15 elements, `ceexp` keeps the Python code, which there returns sooner or within a few microseconds of the kernels; a digit builder with one term, or `radical_embed_digits(1)`, costs up to 0.4 µs more than before.
  - The kernels refuse, and `ceexp` runs the Python code instead, arguments outside their domain (not an `int`, beyond `2^64 − 1`, a base outside 2 to 36), sequences other than exact lists, tuples and ranges, a builder whose loop reaches an element they do not take, and strings that do not fit in memory.
  - `pad_func` with an arbitrary gap function, `interleave`, `diag_add`, `diag_mul`, `engel_dual_fraction`, `engel_dual_digits`, the argument checks and the error messages stay in Python.
  - All figures: Intel Core i5-10300H, harness `benchmarks/bench_native_operators.py`, tables in the [contract](docs/native/contract.md).
  - A `ceexp-core` built for contract version 8 is now ignored, and `RUST_UNAVAILABLE_REASON` says so; rebuild it from `rust/ceexp_py`.
- **Tests:**
  - `tests/test_native_operators.py` calls every new kernel directly and compares it with the Python operators under `force_stdlib()`: radicals up to 2^32 and of known factorizations up to `2^64 − 1`, radicals of products, power residues in eight bases up to 64 bits, digits in every base from 2 to 36 up to 3,000 bits, windows over lists, tuples and ranges (decreasing and near `2^64` included) and where they stop, long windows on the thread pool and in a forked child, the padded concatenations over five value lists, five zero sequences, eight cuts and five bases, elements that fail only when reached, the staircase, the radical embedding, and the exception type of every refused argument.
  - `tests/test_native_dispatch.py` checks which calls are forwarded and which kernels they reach, that the scalars and windows start exactly at their thresholds, that `auto` forwards while the `gmpy2` backend never does, that arguments outside the native domain (subclasses, iterators, ranges of more than `sys.maxsize` elements, elements past 64 bits, `bool`s and floats) run the Python code with its errors, that terms that raise midway keep the Python exception, that refused kernels give the Python result, that iterators are read one term at a time and lists in growing windows, that the operators check nothing before the first term, and that `send`, `close` and `throw` act on a forwarded generator as on its Python twin.
  - Rust unit tests compare the kernels with independent oracles: trial division for the radicals, square and multiply in 128-bit arithmetic for the residues, repeated division for the digits (and for the big-integer radix conversion), direct transcriptions of the Python loops of the padded concatenations and of the radical embedding, the definition of the staircase, and batches of 5,000 terms against the scalar kernels, with and without the `parallel` feature.

### Native Kernels (R4.1: #260)
- **Streaming generators in Rust (contract version 8, `NATIVE_CONTRACT = 8`):**
  - `ceexp.generators` takes the terms of `iter_primes`, `iter_k_almost_primes`, `iter_semiprimes`, `iter_z_inv_b_primes`, `iter_z_inv_b_semiprimes`, `iter_hcns`, `iter_coprime_hcns` and `iter_tau_r_records` from native streams of `ceexp-core`, and computes `decimal_level_irreducibles` and `decimal_cross_level_uncovered` there. `iter_primorials`, `iter_k_almost_primes(1)` and `iter_multiplicative_records` with a custom score reach the prime stream through `iter_primes`.
  - The generators remain Python generator functions with the same signatures: nothing runs before the first term is requested, and the terms come from the stream a batch at a time (64 terms, doubling up to 65,536; one record per call). The streams `PrimeStream`, `AlmostPrimeStream`, `RecordStream` and `RecurrenceStream` are the first native objects of `ceexp-core`; [ADR-0007](docs/adrs/0007-generadores-python-sobre-streams-nativos.md) records the design.
  - The new Rust module `generators.rs` yields the same terms in the same order: the segmented sieve of `sieve.rs` for the primes, a segmented sieve that counts prime powers for the k-almost primes, the heap walk of `iter_multiplicative_records` for the records, and the marking loops of the decimal levels.
  - Against pure Python, the streams are 3.1 to 4.9 times faster on runs of primes, 3.8 to 24 times on the semiprimes, 16 to 21 times on the 3-almost primes, 4.0 to 19 times on the primes and semiprimes of Z[1/10], 3.6 to 71 times on runs of 10 to 200 records of τ and τ_r, and 4.0 to 22 times on the decimal levels. The shortest calls that reach a stream (the smallest limits, one term or one record) are 1.05 to 586 times faster; the largest gains are on records, whose Python walk starts an unbounded prime sieve (about 1.8 ms).
  - There is no `gmpy2` threshold: the generators do not use `gmpy2`, so `auto` takes a stream wherever the explicit `rust` backend does. A stream starts at limit 3 for the primes, 6 for the semiprimes (those of Z[1/b] included) and `2^k` for the other k-almost primes: below these limits the Python generators return in 0.8 to 2.1 µs, and a stream took 1.1 to 2.4 times as long.
  - Linear recurrences (`iter_linear_recurrence`, `iter_kbonacci`) stay in Python: converting each term into a Python `int` costs more than the Python sum, and the stream took 1.7 to 8.3 times as long as the Python generator. Their kernel stays in the contract, tested but not forwarded.
  - The streams refuse, and `ceexp` runs the Python code instead, arguments outside their domain (`k` outside 2 to 63, limits and bases beyond `2^64 − 1`, arguments that are not `int`; Python raises its own errors). A stream that cannot go on (past `2^64 − 1`, or after a failed allocation) hands over to the Python generator, which skips the terms already yielded, and refuses every later call.
  - The argument checks, the error messages, `MultiplicativeRecord`, the score functions, records of a custom score, the other pattern generators and the irrational expansions stay in Python.
  - All figures: Intel Core i5-10300H, harness `benchmarks/bench_native_generators.py`, tables in the [contract](docs/native/contract.md).
  - A `ceexp-core` built for contract version 7 is now ignored, and `RUST_UNAVAILABLE_REASON` says so; rebuild it from `rust/ceexp_py`.
- **Tests:**
  - `tests/test_native_generators.py` drains every stream directly and compares it with the Python generator under `force_stdlib()`: bounded primes around the segment sizes of both sieves in batches of 1 to 100,000 terms, 150,000 unbounded primes, primes coprime to nine bases up to `2^64 − 1` and semiprimes coprime to five, k-almost primes for `k = 2` to 6 across several segments, semiprimes on both Python paths (products up to 2,000,000, a sieve above), records of τ with and without 1, with exponent caps, coprime to six bases and up to `10^30`, records of τ_r for `r = 1` to 6, eleven linear recurrences (negative and 31-digit coefficients included), the decimal levels in five bases, ended streams, and the exception type of every refused argument.
  - `tests/test_native_dispatch.py` checks which calls are forwarded (recurrences, and limits below the smallest limits of the streams, are not), that each generator takes a stream exactly from its smallest limit on, that `auto` forwards while the `gmpy2` backend never does, that arguments outside the native domain run the Python code with its errors, that refused factories and streams that fail midway (at their first, second, third or seventh call) give the Python result with no term lost or repeated, that the generators check nothing before the first term is requested, and that `send`, `close` and `throw` act on a forwarded generator as on its Python twin.
  - Rust unit tests compare the streams with independent oracles: trial division for the primes and for Ω(n) (also in a window around 2^40), brute-force records of τ and τ_r up to 60,000, the highly composite numbers of OEIS A002182, divisor enumeration for τ_r, direct evaluation of the recurrences, the definitions of the decimal levels in five bases, and a stream that refuses every call after its first failure.

### Native Kernels (R3.3: #259)
- **Riemann zeta enclosures in Rust (contract version 7, `NATIVE_CONTRACT = 7`):**
  - `ceexp.zeta` forwards each Euler–Maclaurin attempt (`_euler_maclaurin_zeta_once`, with the direct sum and the powers it needs), the direct path of `decimal_zeta_interval` for moderately large `s`, and the Bernoulli numbers behind the exact values `zeta(-n)` (`_bernoulli_even`) to `ceexp-core`. `decimal_zeta_interval`, `zeta_interval` and `zeta_bin_interval` of `ceexp.compute.constants` go through them.
  - The new Rust modules `decimal.rs` and `zeta.rs` return the same enclosures as the Python code, coefficient and exponent alike. `decimal.rs` reproduces the arithmetic of CPython's `decimal` module (libmpdec) on the operations `ceexp.zeta` uses: directed rounding, the exponents and signed zeros of sums, exact quotients, neighbours, and the correctly rounded `ln` and `exp` of libmpdec, found by Ziv's strategy over the binary-interval `ln` and `exp` of contract version 4. `zeta.rs` takes the steps of the Python attempt in the same order, with the same case analysis on signs.
  - The Bernoulli numbers come from the tangent-number recurrence of the Python code, which the kernel updates in place on 64-bit limbs. Python keeps each value the kernel returns, so a repeated lookup costs a dictionary access instead of a conversion of the numerator.
  - `decimal_zeta_interval` is 1.30 to 6.53 times faster than `gmpy2` and 1.25 to 6.55 times faster than pure Python from 50 to 1,000 digits, warm or cold: the Python code computes with `decimal` either way. The Bernoulli numbers from empty tables are 2.8 to 6.4 times faster than `gmpy2` and 4.7 to 6.3 times faster than pure Python up to `k = 2,000`, and a repeated lookup of `zeta(-n)` costs the same on every path.
  - There is no `gmpy2` threshold: the Python path computes with `decimal` whether `gmpy2` is installed or not, and the kernels were faster on every call measured, so `auto` forwards at every size.
  - The kernels refuse, and `ceexp` runs the Python code instead, arguments outside their domain (the public functions never pass them), an argument of `exp` of magnitude `10^16` or more, decimal exponents beyond `±10^17`, an `ln` or `exp` whose correct rounding the retries do not decide, and numbers above `MAX_BITS`. When the caller gave `n_cut` or `m_terms`, a failed attempt raises the Python error, message included.
  - The argument checks, the error messages, the choice of the number of terms and of the working precision, the first fast path (very large `s`) and `DecimalInterval` stay in Python.
  - All figures: Intel Core i5-10300H, `gmpy2` 2.3.2, harness `benchmarks/bench_native_zeta.py`, tables in the [contract](docs/native/contract.md).
  - A `ceexp-core` built for contract version 6 is now ignored, and `RUST_UNAVAILABLE_REASON` says so; rebuild it from `rust/ceexp_py`.
- **Tests:**
  - `tests/test_native_zeta.py` compares every new kernel with its Python twin under `force_stdlib()`: 4,000 random decimal operations against `decimal` in the three rounding modes, the correct rounding of `ln` and `exp`, powers on the exact, integer-root and `exp`/`ln` paths, Bernoulli numbers, Euler–Maclaurin attempts with each of their five outcomes and the Python error messages, the direct path, Hypothesis inputs, and the exception type of every refused argument.
  - `tests/test_native_dispatch.py` checks which calls are forwarded (very large `s` needs none), that a repeated Bernoulli lookup stays in Python, that `auto` forwards at every size while the `gmpy2` backend never does, that a failed attempt with `n_cut` or `m_terms` keeps the Python error, that refused kernels run the Python code, and parity on larger inputs.
  - Rust unit tests compare the kernels with independent oracles: Bernoulli numbers from the binomial recurrence in exact rationals, the in-place limb steps against big-integer arithmetic, decimal sums, products, quotients and neighbours against values from libmpdec, `ln` and `exp` against the correctly rounded digits of `ln 2`, `ln 10`, `e`, `1/e` and `e^-100`, powers on every path, and an enclosure of `zeta(2)` against `π^2/6`.

### Native Kernels (R3.2: #258)
- **Residues, root chains, Laurent series and polynomials in Rust (contract version 6, `NATIVE_CONTRACT = 6`):**
  - `ceexp.residue` forwards its primality test (`_is_prime_mr`: Miller–Rabin below 2^64, Baillie–PSW above), its prime factorization, `multiplicative_order`, `legendre` and the prime-concatenation residues of `residues` to `ceexp-core`.
  - `ceexp.experimental.rootchains` forwards the carry loops of `certified_root_chain` (Models A and B, every root order; `nth_root_chain` included) and the five expansion maps behind `quadratic_unit_expansions`.
  - `ceexp.laurent` forwards the inverse and the truncated product of its series and the Taylor coefficients of a rational function. Every formal tree and `trace_formal_branch` go through them; the trees themselves stay in Python.
  - `ceexp.algebraic` forwards polynomial gcds, square-free parts, Sturm sequences, root isolation, and the bisection loop behind `refine_root` and `certify_algebraic`. A single pseudo-remainder, exact division or count of sign variations stays in Python: converting its operands costs about as much as the step.
  - The new Rust modules `residue.rs`, `rootchains.rs`, `laurent.rs` and `algebraic.rs` return the same values as the Python code: same primality answers (the strong Lucas test follows Python step by step), same factor sets, same carries and float remainders, same normalized rationals, same polynomials, isolating intervals and bisection steps.
  - Without `gmpy2`, the kernels are 2.5 to 6.4 times faster than pure Python on the residue functions, 1.8 to 21 times on root chains, 1.9 to 4.1 times on the quadratic-unit maps, 2.1 to 6.2 times on the Laurent series and trees, and 2.2 to 9.6 times on root refinement, isolation and Sturm sequences. Against `gmpy2` they are 2.5 to 6.1 times faster on the residue functions, 2.2 to 6.2 times on the Laurent series and trees, 1.8 to 3.9 times on the quadratic-unit maps and 2.1 to 3.4 times on Sturm sequences.
  - With `gmpy2` installed, the `auto` backend keeps the `gmpy2` path where GMP is faster: root chains whose order is not a power of two (the kernels take them by Newton's iteration), root chains of repeated square roots above 2^13 bits of root order times mean working precision, and the evaluation loops of `isolate_roots` and `refine_root` above a size estimate of 2^14 bits. The residue functions, the Laurent series, the gcds, square-free parts and Sturm sequences, and the quadratic-unit maps have no threshold. The explicit `rust` backend always uses the kernels.
  - The kernels refuse, and `ceexp` runs the Python code instead, every argument outside their domain (the public functions check most of them first), an ambiguous root-chain carry, and numbers above `MAX_BITS`.
  - All figures: Intel Core i5-10300H, `gmpy2` 2.3.2, harness `benchmarks/bench_native_algebraic.py`, tables in the [contract](docs/native/contract.md).
  - A `ceexp-core` built for contract version 5 is now ignored, and `RUST_UNAVAILABLE_REASON` says so; rebuild it from `rust/ceexp_py`.
- **Tests:**
  - `tests/test_native_algebraic.py` compares every new kernel with its Python twin under `force_stdlib()`: strong pseudoprimes, Carmichael numbers and primes around 2^64, Pollard's rho factorizations, orders and Legendre symbols of composite and prime moduli, residues in several bases, root chains of every model with perfect powers and random guards, quadratic-unit maps, series with zero coefficients, polynomials with repeated rational roots, Hypothesis inputs, and the exception type of every refused argument.
  - `tests/test_native_dispatch.py` checks which calls are forwarded and which single steps are not, the `gmpy2` thresholds on both sides, that rejected arguments keep the Python exception and message, and that refused kernels run the Python code.
  - Rust unit tests compare the kernels with independent oracles: trial division, brute-force orders, closed forms of the quadratic-unit expansions, fixed-precision root chains, exact rational recomputation of the series, and golden pseudo-remainders checked by division over `Q`.

### Native Kernels (R3.1: #257)
- **Certified expansions in Rust (contract version 5, `NATIVE_CONTRACT = 5`):**
  - `ceexp.expansions` forwards its certified Engel, Pierce and Lüroth prefixes (`_certify_rec`), continued fractions (`_certify_rec_cf`) and greedy Egyptian fractions (`_certify_greedy_interval`) to `ceexp-core`, and `ceexp.oppenheim` forwards the loops of `oppenheim_expansion` and `oppenheim_interval_certifier` for the schemes built from 1, a, a − 1 and a + 1, the four presets included. Every public certification function goes through them, among others `certified_interval`, `certified_base_interval`, `certify_expansion`, `certify_rational_interval` and `verify_certificate`.
  - The new Rust modules `expansions.rs` and `oppenheim.rs` return the same terms as the Python code. Engel, Pierce and the Oppenheim interval certifier round their endpoints at the same points as Python. Lüroth and continued fractions never round the exact endpoints, so their Lehmer-style batches run on 62-bit machine words instead of Python's 240 and 200 bits; that changes only speed.
  - Without `gmpy2`, the certified expansions are 2.0 to 5.7 times faster than pure Python from 2,000 to 200,000 digits (1.2 to 4.8 times at 200 digits). From 20 to 20,000 digits the Oppenheim intervals and the points with `g` other than 1 are 1.5 to 3.7 times faster, and the Engel and Lüroth Oppenheim points 5.5 to 750 times: when `g = 1` the denominator never changes, and the kernel keeps it unreduced.
  - With `gmpy2` installed, the `auto` backend keeps the `gmpy2` path above measured sizes of the denominator, where GMP is faster: 2^16 bits (about 19,700 digits) for Engel and Pierce, 2^21 for Lüroth, 2^18 for continued fractions, 2^6 for greedy Egyptian fractions, 2^14 for Oppenheim intervals and 2^10 for Oppenheim points with `g` other than 1. Below them the kernels are up to 5.4 times faster than `gmpy2`; the Oppenheim points with `g = 1` have no threshold and are 5 to 150 times faster. The explicit `rust` backend always uses the kernels.
  - The kernels refuse, and `ceexp` runs the Python code instead, outside the domain on which they were checked against it: continued fractions with a negative endpoint, Lüroth intervals beyond 1, Pierce intervals that reach 1, recursion cutoffs below 64 bits, invalid Oppenheim schemes, and periodic orbits without `max_terms`. The public functions never pass the first four.
  - The certificate digests stay in Python: `hashlib` already computes SHA-256 in C.
  - All figures: Intel Core i5-10300H, `gmpy2` 2.3.2, harness `benchmarks/bench_native_expansions.py`, tables in the [contract](docs/native/contract.md).
  - A `ceexp-core` built for contract version 4 is now ignored, and `RUST_UNAVAILABLE_REASON` says so; rebuild it from `rust/ceexp_py`.
- **Tests:**
  - `tests/test_native_expansions.py` compares every new kernel with its Python twin under `force_stdlib()`: digit intervals up to 60,000 digits, cylinder edges and long runs of Lüroth 2s, rational intervals with different denominators, every pair of Oppenheim factors, Hypothesis inputs, and the exception type of every refused argument.
  - `tests/test_native_dispatch.py` checks which calls are forwarded, the `gmpy2` thresholds on both sides, that refused arguments and custom schemes run the Python code, and that `certify_expansion` and `certify_rational_interval` give the same terms and digests with and without the kernels.
  - Rust unit tests compare the kernels with independent oracles that step both endpoints exactly, one term at a time; where Engel and Pierce round their endpoints, their prefixes must be prefixes of the oracle's.

### Native Kernels (R2.3: #256)
- **Constants and transcendental functions in Rust (contract version 4, `NATIVE_CONTRACT = 4`):**
  - `ceexp.compute.constants` forwards `pi_interval`, `e_interval`, `ln2_interval` and `exp_interval` to `ceexp-core`, and `ceexp.compute.transcendentals` forwards `ln_interval`, `atan_interval`, `sin_cos_interval` (and through it `sin_interval`, `cos_interval` and `tan_interval`) and `pow_real_interval`. There is no size threshold: from 0 to 4,096 bits every one of them is 1.9 to 11.3 times faster with `ceexp-core` loaded, the Python wrapper included.
  - The new Rust modules `constants.rs` and `transcendentals.rs` follow the Python code step by step and return the same enclosures. π (Chudnovsky series), e and ln 2 are summed by binary splitting: at a million digits π takes 2.2 s instead of 24 s, e 0.74 s instead of 26 s, and ln 2 17 s instead of 4 min. For e, the kernel also finds the number of terms with a galloping search instead of the factor-by-factor loop of the Python code, which takes most of its time; both give the same number.
  - exp, ln, atan, sin, cos and real powers keep the term-by-term Taylor series of the Python code, so their cost still grows faster than the square of the number of digits; natively they are 6.9 to 9.0 times faster at 1,000 to 10,000 digits. A faster algorithm would change the enclosures, so it must land in Python first.
  - On some wide intervals the Python range reductions of `ln` and `atan` repeat the same step for ever. The kernels refuse those intervals, and `ceexp` then runs the Python code, which behaves as it always has.
  - The interval kernels `iv_mul` and `iv_div` now form only the endpoint products and quotients that can be extreme, instead of all four; every result is unchanged.
  - When a kernel refuses a call, the Python code runs instead, so every exception and its message stay those of Python. All figures: Intel Core i5-10300H, harness `benchmarks/bench_native_transcendentals.py`, tables in the [contract](docs/native/contract.md).
  - A `ceexp-core` built for contract version 3 is now ignored, and `RUST_UNAVAILABLE_REASON` says so; rebuild it from `rust/ceexp_py`.
- **Tests:**
  - `tests/test_native_transcendentals.py` compares every new kernel with its Python twin under `force_stdlib()`: fixed and Hypothesis inputs, precisions up to about 100,000 digits, and the exception type of every rejected argument.
  - `tests/test_native_dispatch.py` checks that every constant and function is forwarded at every precision, the fallback after a refused call, and `NLPReal` digits of transcendental expressions, with SHA-256 digests.
  - Rust unit tests compare the kernels with independent series written only for the tests (`series_oracle.rs`), and the sign-aware products and quotients with the four-endpoint definition.

### Native Kernels (R2.2: #255)
- **`ceexp` now uses the interval kernels of `ceexp-core` (contract version 3, `NATIVE_CONTRACT = 3`):**
  - `ceexp.compute.interval_ops` forwards products, quotients, roots, integer powers, rational enclosures, integer quotients and roots, and decimal output to Rust once the operands reach measured sizes: 1,024 or 2,048 bits, 256 bits for roots of degree 3 or more and for powers, 600 digits for decimal output. At each threshold Rust is 1.6 to 2.6 times faster. Additions, subtractions, shifts and rescaling stay in Python, because crossing to Rust costs more than they do.
  - `NLPReal` keeps its expression graph, caches and adaptive precision loop in Python, and `PrecisionContext` stays a `ContextVar` ([ADR-0006](docs/adrs/0006-reales-perezosos-en-python-sobre-nucleos-nativos.md)). With the arithmetic in Rust, `NLPReal.digits(n)` returns the same digits about 3 times faster at 300 digits, 13 times at 3,000, 18 to 22 times at 30,000 and 34 to 36 times at 300,000; at 30 digits the speed is unchanged. From 3,000 digits on, at least 96 % of the time is spent inside the kernels.
  - The cylinders and frozen-digit predictions of `ceexp.compute.decimal_predict` have Rust twins (`decimal_predict.rs`), used whenever `ceexp-core` is loaded: predictions run 1.2 to 18 times faster.
  - When a kernel refuses a call, the Python code runs instead, so every exception and its message stay those of Python.
  - All figures: Intel Core i5-10300H, harness `benchmarks/bench_native_dispatch.py`, tables in the [contract](docs/native/contract.md).
  - A `ceexp-core` built for contract version 2 is now ignored, and `RUST_UNAVAILABLE_REASON` says so; rebuild it from `rust/ceexp_py`.
- **Python reference:** `iroot_floor(n, k)` and `iroot_ceil(n, k)` return at once when `k` reaches the bit length of `n`, instead of forming `x**(k - 1)`. Huge degrees no longer exhaust memory, and every value is unchanged.
- **Tests:** `tests/test_native_dispatch.py` checks which calls are forwarded on both sides of every threshold, the fallback after a refused call, exception types and messages, and `NLPReal` digits on random expression trees, with SHA-256 digests of 30,000-digit outputs.

### Native Kernels (R2.1: #254)
- **Big integers in Rust:**
  - `ceexp_core` now depends on `dashu-int` 0.6.3 (MIT OR Apache-2.0). The library was chosen by measurement: the harness is in `benchmarks/rust_bigint/` and the decision in [ADR-0005](docs/adrs/0005-aritmetica-de-enteros-grandes-dashu.md).
  - The new module `ceexp_core::bigint` is the only one that names the library, so it can be replaced, by another library or by an in-house engine, without touching the kernels.
  - Rust dependencies compiled into `ceexp-core` must be MIT or Apache-2.0 licensed, or more permissive (`AGENTS.md` §2.1).
- **Contract version 2 (`NATIVE_CONTRACT = 2`):**
  - Rust twins of every function of `ceexp.compute.interval_ops` and of the `ExactInterval` arithmetic: same values and same exception types as the Python code, which stays the reference.
  - `ceexp` does not call them in this step, so no public function changes behaviour or speed; R2.2 (#255, above) wires them in.
  - Intervals and rationals cross the boundary as tuples. Results above `2**32` bits are refused with `MemoryError`, because the big-integer library aborts instead of reporting a failed allocation ([contract](docs/native/contract.md)).
  - A `ceexp-core` built for contract version 1 is now ignored, and `RUST_UNAVAILABLE_REASON` says so; rebuild it from `rust/ceexp_py`.
  - Measured on an Intel Core i5-10300H: enclosing $\sqrt{2}/3$ and printing it to $10^6$ certified digits (`iv_sqrt`, `iv_div`, `iv_mul`, `iv_to_decimal_bounds`) takes 10.9 s in pure Python and 1.19 s in Rust, with identical output.
- **Tests:** `tests/test_native_intervals.py` compares every contract-version-2 function with its Python twin under `force_stdlib()`. It covers edge values around the word boundaries, Hypothesis inputs, random chains of operations run in lockstep, the exception type of each rejected argument, and SHA-256 digests of a million-digit enclosure.

### Native Kernels (epic R1: #239, #253)
- **Optional Rust kernels (`ceexp-core`):**
  - New Cargo workspace in `rust/`, built by maturin into the separate, optional `ceexp-core` package (abi3 wheels for CPython 3.11+):
    - `ceexp_core` is the pure library crate, with `#![forbid(unsafe_code)]` and no Python dependency;
    - `ceexp_py` holds the PyO3 bindings.
  - `ceexp` itself stays pure Python with zero dependencies ([ADR-0004](docs/adrs/0004-nucleo-rust-opcional-ceexp-core.md); contract in [`docs/native/contract.md`](docs/native/contract.md)).
  - Contract version 1 ports `primes_up_to` (and with it `first_primes`), `concatenation_digits`, `copeland_erdos_digits` and `champernowne_digits`. Results are identical bit for bit. Measured on an Intel Core i5-10300H, pure Python → Rust:

    | Call | Pure Python | Rust |
    | :--- | ---: | ---: |
    | `copeland_erdos_digits(10**7)` | 0.628 s | 0.064 s |
    | `concatenation_digits(10**6, 10)` | 0.173 s | 0.012 s |
    | `champernowne_digits(10**6, 10)` | 0.144 s | 0.007 s |
    | `primes_up_to(10**7)` | 0.392 s | 0.037 s |
    | `first_primes(10**6)` | 0.677 s | 0.068 s |
- **Backend selector (`ceexp._backend`):**
  - `CEEXP_BACKEND=auto|rust|gmpy2|stdlib` sets the process default, and `force_backend(name)` overrides it for a block. The Rust-or-Python choice is stored in a `ContextVar`, so it is local to each thread and asyncio task.
  - Asking for an unavailable backend raises instead of falling back. A missing, broken or incompatible `ceexp-core` never breaks `auto`.
  - `force_stdlib()` now also turns the Rust kernels off.

### Tests & CI
- `tests/test_backend_selector.py`: selection rules, thread and task isolation, and import-time behaviour with missing, broken or incompatible extensions.
- `tests/test_native_kernels.py`: the Rust kernels against the pure-Python reference on fixed inputs, Hypothesis inputs and million-digit SHA-256 digests.
- Both golden corpora now also run under `force_backend("gmpy2")` and `force_backend("rust")` when those backends are installed.
- New `rust-native` CI job on Python 3.11 and 3.14: `cargo fmt`, `clippy -D warnings` and `cargo test`, then the whole suite and the research verifiers with `CEEXP_BACKEND=rust`.
- Paper 14 verifier (`verify_geom_borwein.py`): the $E^{tr}$/MSSD identity is now checked on correctly rounded sums (`math.fsum`). The plain float `sum()` of Python 3.11 is not compensated and drifted past the `1e-14` tolerance at $N = 100{,}000$; `rust-native` is the first job to run the verifiers on 3.11. No committed artifact changes.

## 2.5.0 (2026-12-11)

### Core Engine & New Modules (`ceexp`)
- **Computable Real Engine (`ceexp.compute`):** Added `NLPReal`, `BinInterval`, `PrecisionContext` (`ROUND_OUT`, `ROUND_HALF_EVEN`, `ROUND_FLOOR`, `ROUND_CEIL`), binary-splitting constants (`pi`, `e`, `ln2`, `exp`, `sqrt`, `zeta`), full transcendentals (`ln`, `sin`, `cos`, `atan`, `pow`), and inverse decimal prediction.
- **Exact & Lazy Generators (`ceexp.generators`):** Segmented prime sieves, semiprimes, constructive HCN and $\tau_r$-records, $\mathbb{Z}[1/b]$ decimal-ring irreducibles, $k$-bonacci/factorial recurrences, and streaming irrationals.
- **Positional & Modular Operators (`ceexp.operators`):** Generalized zero-gap stretching $M_g$ (`M0`, `M1`, `M2`, `pad_func`), radical embedding $\Phi_b$, universal $\mathcal{L}_b^{\mathcal{A}}$, combinatorial crosses (`interleave`, `diag_*`, `cross_pad`, `hex_combine`), and the modular power-residue thermometer $f_b(n) = (b^n \bmod n)/n$.
- **Analyzers & Matrix Runner (`ceexp.analyzers`, `ceexp.engine`):** Parallel `ExperimentMatrix` orchestrator with SHA-256 caching, Markdown/LaTeX/JSON exporters, CLI integration, and Python optimization pass (`3.3×–6×` on `ceexp.compute`, `6.9×` on `iter_semiprimes`, `5.9× × 2.9×` on `modular_thermometer`).
- **Lüroth and continued-fraction certification (`ceexp.expansions`):** digits are now found in batches on the 240-bit (Lüroth) or 200-bit (continued fraction) leading words of the interval endpoints, with outward rounding; the exact batch map is recovered from the word endpoints and applied to the full-precision interval. Lüroth runs through its own exact top level, which never prunes, so the certified prefix stays maximal. Outputs are unchanged bit for bit. Measured at $10^6$ digits: Lüroth 2.03 → 1.11 s (`gmpy2`) and 7.29 → 5.62 s (`stdlib`); continued fraction 2.36 → 1.47 s and 16.68 → 10.32 s. Engel, Pierce and greedy Egyptian are unchanged.
- **Riemann zeta (`ceexp.zeta`):** even Bernoulli numbers come from an incremental tangent-number recurrence that extends the cached table instead of recomputing it, and integers above 2048 bits reach `Decimal` through their decimal string (CPython's `Decimal(int)` is quadratic). Outputs are unchanged. Cold `zeta_interval(3, 2000)`: 6.0 → 2.5 s (`gmpy2`) and 3.1 s (`stdlib`); `zeta_interval(3, 3000)`: 22 → 8.1 s and 10.4 s.

### Research Manuscripts (P15–P17)
- **P15 (`LP26o`):** Radical Copeland–Erdős embeddings, Cantor geometry, Borwein integral, universalized $\mathcal{L}_b^{\mathcal{A}}$ Engel/Borwein laws (Prop. 5.5), and HCN primorial collapse (Prop. 5.6).
- **P16 (`LP26p`):** $\tau_r$-records, $(r+1)$-free rigidity, $\mathbb{Z}[1/b]$ decimal-ring arithmetic, and root carry-locking transitions.
- **P17 (`LP26q`):** Positional zero-padding operators $M_g$, exact multiplicative Engel cascades, Roth/Liouville Diophantine transitions, and modular power-residue thermometry.

### Tests
- **`tests/test_api_golden.py`:** golden regression corpus for every public function, method and operator (471 cases over 212 public names, both backends, about 3.5 s), with inputs on both sides of each internal size threshold. A coverage check fails when a public name has no case. Fixture generated from the pre-optimisation commit `0eeb3aa`. Of 15 bugs planted one at a time across 10 modules it caught 13; the other two are a change with identical outputs and an exact fallback branch of `reconstruct_luroth` that no tested input reaches.
- **`tests/test_parity_golden.py`:** golden bit-parity corpus for the certified kernels on inputs of up to 60,000 digits.
- **`tests/test_word_batch_kernels.py`:** differential tests of the new word-batch kernels against independent exact-integer oracles, including endpoints exactly on cylinder edges $1/k$.

## 2.0.0 (2026-12-10)

### Core Library (`ceexp`)
- **Lüroth maximal-prefix bugfix & optimization (`ceexp.expansions`):** Preserve the affine composition from the fast path, apply it to the exact rational input interval, and resume exact steps when additional certified digits remain (resolving a dropped-digit edge case near $1/3$).
- **Performance:** Binary-shift digit-2 emission without division, bulk emission of long runs of `2`s, and up to 8-term leaf batching in Lüroth (~23–27% CPU speedup on `gmpy2` and `stdlib`).
- **Certificate verification compatibility:** Support `OK_PREFIX_CERTIFIED` vs `NON_MAXIMAL_PREFIX` under `strict_maximal=True`.
- **Tests & CI:** Expanded suite to 334 tests (independent Lüroth oracle, interval edge cases, informative wall-clock timing budgets job, and `--strict-no-id` in CI `bibcheck`).

### Research Manuscripts (P1–P14)
- **P1:** Proved unique crossing of normalized excess $6/25$ between bases $1279$ and $1280$, with standalone verifier `paper/verify_eta_crossing.py`.
- **P2, P5, P6, P7, P8, P10, P13, P14:** Added 9-prime worked example (P2), explicit 44.1→48 kHz denominator-160 certification (P5/JOSS), corrected slope/sign proofs (P6), unified $(2,1,3005)$ counterexample cycle (P7), manual $(b=2,p=5)$ Teichmüller example (P8), TeX-independent verifier (P10), $10^8$ census / $Z=48$ construction (P13), and optimal $n_1=7$ polygon-slip corollary (P14).

## 1.8.0 (2026-12-10)
- **New public API `ceexp.zeta` (re-exported at top level): `DecimalInterval`, `decimal_zeta_interval`, `zeta_interval`.** Certified outward-rounded enclosures of the Riemann zeta function $\zeta(s)$ for any rational $s \neq 1$ (exact Bernoulli values for $s \le 0$, direct truncation with integral tail bounds or a $[1, 1 + 10^{-d}]$ short-circuit for large $s$, Euler--Maclaurin otherwise).
  - Large rational denominators use a certified `Decimal` exp/ln path instead of giant integer roots (e.g. $s = 2 + 10^{-5}$ at 30 digits: 39.6 s → 0.05 s).
  - Exact `Fraction`-based pole guard (no `float` conversion), so $s = 1 \pm 10^{-400}$ and $s = 10^{400}$ no longer raise.
  - New keyword `max_digits` (default `50_000`, `None` disables) rejects inputs with an estimated multi-million-digit cost instead of hanging.
- **Packaging:** PEP 639 license metadata (`license = "MIT"`, `license-files`) with `setuptools>=77`.
- **Tooling:** `scripts/bibcheck.py` accepts a cited year within drift of any Crossref date field (`issued`, `published-print`, `published-online`, `published`); CI collects verifier/LaTeX failures instead of aborting on the first one and also fails on undefined references or citations.

## 1.7.0 (2026-12-07)
Phase 1 core engines, unified governance/audit tooling, and final P1/P2/P7/JOSS release polish:
- **`ceexp.intervals` (`ExactInterval`, `certify_constant`, and Möbius–Teichmüller helpers)**:
  - Added composable outward-rounded `ExactInterval(lo, hi)` rational enclosures (`+`, `-`, `*`, `/`, tight integer powers, `shift`, `reciprocal`, `.certify(...)`) and adaptive precision-doubling `certify_constant()` for `"e"`, `"pi"`, `"ln2"`, `"leonian_primes_base2"` ($\Lambda_2(\mathcal{P})$), `"teichmuller_real"` ($\Theta_{b,p}$), and arbitrary user-supplied series brackets, plus exact Möbius–Teichmüller $p$-adic helpers (`mobius`, `mobius_residue_antisequence`, `teichmuller_lift`, `teichmuller_digits`, `is_wieferich_prime`).
- **`ceexp.algebraic` (`IntPolynomial`, `AlgebraicCertification`, `certify_algebraic`)**:
  - Added exact minimal-polynomial real-root isolation and certification over $\mathbb{Z}[x]$ (Horner evaluation, content/primitive part, sign-preserving pseudo-remainder, GCD, square-free reduction, Sturm sequence root counting/isolation, rational sign-bisection refinement, and direct `ExpansionCertificate` generation), re-exporting `AlgebraicCertification`, `IntPolynomial`, and `certify_algebraic` at top-level `ceexp`.
- **`ceexp.oppenheim` (`OppenheimScheme`, `certify_oppenheim`, presets)**:
  - Added a unified exact and interval-certified Oppenheim expansion engine covering `ENGEL`, `LUROTH`, `SYLVESTER`, `CANTOR_PRODUCT`, and arbitrary user-defined positive rational schemes $(h(a), g(a))$ with $0 < h(a)/g(a) \le a - 1$, `make_oppenheim_certifier`, `reconstruct_oppenheim`, and `certify_oppenheim` (re-exporting `OppenheimScheme` and `certify_oppenheim` at top-level `ceexp`) with bit-for-bit `stdlib`/`gmpy2` parity.
- **Reproducible paper audit & governance (`scripts/audit_all_papers.py`, `AGENTS.md`, `docs/terminology.md`)**:
  - Added `scripts/audit_all_papers.py` (with `tests/test_audit_all_papers.py`) automating `latexmk -pdf -halt-on-error` compilation checks (`0 Overfull`, `0` undefined references), colloquial author-nickname leakage scanning, and paper verifier execution across all `paper*/` directories.
  - Formalized project governance and phase-gate criteria in `AGENTS.md` and the bilingual author nomenclature registry in `docs/terminology.md`.
- **Manuscript audit & JOSS polish (Papers 1, 2, 7 & JOSS)**:
  - **Paper 1:** Unified structural classification and ERS58/CF typicality updates.
  - **Paper 2 (`Version 1.1.0`):** Explicitly recorded five-block Bonferroni significance for Block 2 ($p = 0.002$, $p_{\mathrm{Bonf}} = 0.010$) and exact decimal-position alignment (Block 2 `199,466`–`399,503` inside 6-digit primes; Block 3 `399,503`–`599,971` crossing the 6-to-7-digit prime transition at `459,970`), trimmed the abstract strictly below `200` words, and synced `ceexp v1.7.0`.
  - **Paper 7:** Resolved `Underfull \hbox` warnings in `modular-residue-operators.tex` down to `0` while maintaining `0 Overfull` and `0` undefined references.
  - **JOSS (`paper/paper.md`, `paper/paper.bib`):** Updated to `ceexp 1.7.0`, added Phase 1 engines (`ExactInterval`/`certify_constant`, `ceexp.algebraic`, `ceexp.oppenheim`) and the $C_{10}$ continued-fraction certification example (`1,707` certified terms from $10^6$ digits due to a $\approx 411{,}100$-digit partial quotient), keeping `paper/paper.md` under `1,000` words.

## 1.6.0 (2026-12-07)
- **Packaging & API cleanup (`src/ceexp/nicolian.py` removed, `ceexp.experimental.modular_residues`)**:
  - Removed the unpublished pre-release `ceexp.nicolian` compatibility shim (`src/ceexp/nicolian.py`) and all `*_nicolian` lazy aliases / `__getattr__` handling from `ceexp.__init__` prior to tagging `v1.6.0`, and renamed `DiscriminantBridgeResult.half_nicolian_value` to `half_modular_residue_value` in `ceexp.experimental.modular_residues`.
  - Renamed `tests/test_nicolian.py` to `tests/test_modular_residues.py`, replacing shim-warning tests with explicit assertions that `hasattr(ceexp, "nicolian")` is `False` and `ceexp.__all__` contains zero `nicolian` entries, and added Paper 7 verification tests checking $|K_k(d)|/\varphi(d)$, composite $k$-torsion bias $\rho/2$, and divisibility-chain monotonicity ($k \mid \ell$) across $2 \le b \le 7$, $1 \le m \le 30$, and five $k$ values (`1, 2, 3, 4, 6`), alongside the exact $\mu_2^{(-1)}(5) = 33/64$ and $\mu_3^{(-1)}(7) = 4375/8748$ optimality exceptions.
- **`tests/test_rootchains_oracle.py` (Pure-`Fraction` differential oracle for `ceexp.experimental.rootchains`)**:
  - Added an independent pure-Python oracle (using only `fractions.Fraction`, `math.isqrt`, and integer arithmetic with zero internal `rootchains` helpers) verifying Model A and Model B root-remainder chains ($\sqrt{p_n}$ and $\sqrt[3]{p_n}$) and quadratic-unit expansions ($U_C$) across all five maps (`continued_fraction`, `engel`, `pierce`, `luroth`, `greedy_egyptian`) under both the default (`gmpy2`) backend and `ceexp._backend.force_stdlib()` with bit-for-bit parity.
- **Documentation (`docs/api.md`, `docs/tutorial.md`)**:
  - Added an explicit **API Stability Contract (Stable vs. Experimental)** separating the SemVer-stable `ceexp.*` core from `ceexp.experimental.*` and internal `ceexp._backend`, plus a **Guarantee Levels Diagram** (exact rational bounds $\to$ interval-certified `strict_maximal=True` $\to$ dual-backend bit parity $\to$ independent pure-`Fraction` oracle) in `docs/api.md`, and removed all references to the deleted `ceexp.nicolian` shim.
  - Added a runnable 3-case tutorial in `docs/tutorial.md` covering constant certification (`certify_decimal_maps` / `certify_rational_interval`), strict JSON certificate verification (`verify_certificate(..., strict_maximal=True)`), and implementing a custom `interval_certifier` (exact rational bracket for $\sqrt{2} - 1$).
- **`ceexp._backend` (`force_stdlib()` context manager & documentation)**:
  - Added and documented `ceexp._backend.force_stdlib()` in `docs/api.md` (`**Guarantee:** Testing/benchmarking utility`) to temporarily disable the optional `gmpy2` backend (`_backend.gmpy2 = None`, `_backend.HAS_GMPY2 = False`, `ceexp.expansions.gmpy2 = None`) and restore it on exit for deterministic `stdlib` vs. `gmpy2` differential testing and benchmarking.
  - **Thread-safety warning:** `force_stdlib()` is **not thread-safe** because it mutates module-level global variables (`_backend.gmpy2`, `_backend.HAS_GMPY2`, `ceexp.expansions.gmpy2`); restrict usage to single-threaded test and benchmark contexts.
- **`tests/test_properties.py` (Hypothesis backend-invariance properties)**:
  - Added Hypothesis property tests (`test_property_backend_invariance_decimal_intervals_five_maps`, `test_property_backend_invariance_rational_intervals_five_maps`) verifying that all five built-in maps (`continued_fraction`, `engel`, `pierce`, `luroth`, `greedy_egyptian`) produce bit-for-bit identical certified terms, `terms_sha256`, and `interval_sha256` digests on decimal and rational intervals outside vs. inside `with ceexp._backend.force_stdlib():`.
- **`benchmarks/bench_batch.py` & `docs/api.md` (`certify_batch` scaling at $10^5$ digits)**:
  - Added `benchmarks/bench_batch.py` comparing serial (`max_workers=1`) vs. parallel (`max_workers=min(4, os.cpu_count())`) `certify_batch()` execution over 8 constants of `100,000` digits (`442,285` total terms), observing hardware- and system-load-dependent speedups of typically ~2–3× on 8-CPU machines (measured `3.14x` in `stdlib`: `2.3179 s -> 0.7390 s` and `3.17x` in `gmpy2`: `1.2137 s -> 0.3823 s` on an idle Intel Core i5-10300H; `~2.2x–2.3x` under concurrent load on independent 8-CPU runs) alongside a `1,000`-digit control (`0.80x` / `0.74x` due to process-pool spawn/IPC overhead), and documented the measured timings and parallelism break-even criterion in `docs/api.md`.

## 1.5.0 (2026-12-05)
Addresses the independent audit findings on cross-environment JSON certificate portability, segmented odd-only prime generation, Paper 4 small-lag blind certification, Paper 3 constructive all-$k$ equality, historical certificate compatibility, guarantee-aware prefix diagnostics, zero-copy certificate comparison, greedy Egyptian cylinder documentation and single-division optimization, base-`b` prefix-doubling, custom-expander certification, certificate schema versioning, `guard` fidelity, boundary consistency, input validation, greedy Egyptian interval certification, verification/hashing memory, and CF block composition, alongside Paper 3/4/5 pre-release polish:
- **`ceexp.certificate` (Cross-environment portable JSON certificates & GMP fast decimal formatting)**:
  - Set a fixed portable JSON emission threshold (`_PORTABLE_JSON_INT_DIGITS = 600`, strictly below Python's minimum `640` limit) in `ExpansionCertificate.to_dict()` / `to_json()`: whenever any term has `abs(t) >= 10**600`, all `terms` are emitted as canonical decimal strings regardless of the emitter's `sys.get_int_max_str_digits()`, ensuring every newly emitted certificate is readable under any Python configuration (`640` to `∞`).
  - Added an exact `ExpansionCertificate.from_json()` fallback using `json.loads(..., parse_int=..., parse_constant=...)` when `json.loads()` hits `int_max_str_digits`, parsing bare legacy JSON integer tokens exceeding the reader's limit via `int_from_digits` (or `gmpy2.mpz` when available) without mutating `sys.set_int_max_str_digits()`, while preserving strict RFC 8259 syntax, constant (`NaN`/`Infinity`), float, and metadata-type validation (`test_portable_json_int_max_str_digits_640_and_legacy_reader`, `167` unit tests total).
  - Used `str(gmpy2.mpz(t))` in `_canonical_int_str()` and `_compute_terms_sha256()` for huge integers when `gmpy2` is available (`3.9x` faster `to_json()` on 200k-digit greedy Egyptian certificates with byte-for-byte identical JSON and SHA-256 digests).
- **`ceexp.constant` (Segmented odd-only incremental prime sieve in `copeland_erdos_digits`)**:
  - Replaced the full-array sieve + `list[int]` materialization in `copeland_erdos_digits()` (and `concatenation_digits()`) with `_iter_primes()`, a segmented odd-only `bytearray` sieve yielding primes incrementally and stopping as soon as `n_digits` digits are produced (`2.3x` faster and `21.3 MiB` RSS at 1M digits; `2.2x` faster and `46.9 MiB` RSS at 10M digits, with bit-identical SHA-256).
- **Papers 3 & 4 (Small-lag blind certifier & constructive all-$k$ equality corollary)**:
  - **Paper 4**: Fixed `certify_threshold_blind(h)` in `paper4/verify_paper4.py` to support **all** $h \ge 1$ by relaxing `s_hi_m >= s_hi_m - s_h > 0` (covering $h \in \{1, 2\}$ where $S_h = 0$) and adding an exact finite-prefix + uniform tail lower bound branch whenever $N_+(h) \le h + m_{\mathrm{pos}}$, with permanent regression assertions for $h \in \{1, 2, 8, 16, 24\}$ (`13, 13, 36, 124, 340`).
  - **Paper 3**: Added `Corollary~\ref{cor:k-menu-all-k}` right after `Theorem~\ref{thm:k-menu-bound}`, explicitly constructing an infinite family attaining equality $2^{k-1}$ for **every** $k \ge 1$ via $v_i = 2$, $P_0 = 1$, $u_i = 2 P_{i-1} - 1$, $P_i = P_{i-1} u_i (u_i + 2)$ (first ratios $1/3, 5/7, 209/211, 9{,}260{,}789/9{,}260{,}791$), verified for $k = 1..4$ in `paper3/verify_paper3.py`.
- **`benchmarks/profile_verify_breakdown.py` & `docs/api.md` (End-to-end verification profiler & `schema_version=2` archival self-interpretability docs)**:
  - Added `benchmarks/profile_verify_breakdown.py` to separately profile all five verification phases (`from_json`, `_compute_interval_sha256`, `_compute_terms_sha256`, re-certification via `certified_interval` / `_certify_builtin_rational_interval`, and zero-copy `len` + `zip` comparison) alongside full `verify_certificate()` wall time and percentage share on 100,000- and 200,000-digit Copeland–Erdős certificates (`engel`, `pierce`, `luroth`, `continued_fraction`) across `stdlib` and `gmpy2`.
  - Documented `schema_version = 2` long-term archival self-interpretability in `docs/api.md` (`guarantee_level`, `guard`, `max_terms`, `ceexp_version`, `engine`, `OK` vs. `OK_PREFIX_CERTIFIED` vs. `NON_MAXIMAL_PREFIX`, and unified guarantee phrasing across all verification states).
- **`ceexp.certificate` (Guarantee-aware `OK_PREFIX_CERTIFIED` & zero-copy comparison)**:
  - Made `OK_PREFIX_CERTIFIED` (and `NON_MAXIMAL_PREFIX`) detail messages guarantee-aware in `verify_certificate()`: certificates with `guarantee_level="user_assumed_interval_cylinders"` now explicitly state that the archived prefix matches under the user-assumed interval-cylinder hypothesis (not independently proved for custom expanders), reserving unconditional `"mathematically certified"` wording for `"builtin_interval_cylinder"` and `"custom_interval_certifier"`.
  - Replaced `list(cert.terms)` / `[int(t) for t in recomputed]` / slice copies in `verify_certificate()` with zero-copy length and `zip(cert.terms, recomputed)` comparison so `OK`, `OK_PREFIX_CERTIFIED`, `NON_MAXIMAL_PREFIX`, and `TERMS_MISMATCH` stay $O(1)$ in comparison memory (`test_user_assumed_prefix_detail_and_zero_copy_comparison`, `166` unit tests total).
- **Papers 3, 4 & 5 / JOSS (Pre-release audit & polish)**:
  - **Paper 3**: Added `Remark~\ref{rem:no-independence}` proving that no two positive-density simultaneous $3$-digit termination ratios are independent (either mutually exclusive or positively dependent with factor $\gcd(A_1, A_2)g/R(g) \ge 2$, equality attained by $(1/2, 1/6)$), verified across all `50` positive-density pairs among the first `24` coprime ratios in `paper3/verify_paper3.py`.
  - **Paper 4**: Removed the overstrong $A_h \asymp (2/e)^h$ parenthetical in `Corollary~\ref{cor:permanent-positivity}` (retaining the proved $A_h = (2/e)^{h + o(h)}$ bound), clarified the Table~\ref{tab:permanent-positivity} caption so $N_+(h)^{1/h} \to \sqrt{e/2}$ while $S\sqrt{h/A_h}$ grows unboundedly, and added certified rows for $h = 41$ ($N_+(41) = 7{,}494$) and $h = 256$ ($N_+(256) = 1{,}589{,}097{,}205{,}322{,}085{,}199$) to both the paper and `paper4/verify_paper4.py`.
  - **Paper 5 / JOSS**: Moved `strict_maximal` and `OK_PREFIX_CERTIFIED` attribution in `paper/paper.md` from `ceexp.verify` (`verify_bfile`) to `ceexp.certificate` (`verify_certificate`), and replaced the linear-scan Farey neighbor lookup in `paper/reproduce_applications.py` with an $O(\log b)$ modular-inverse (`pow(a, -1, b)`) implementation.
- **`ceexp.certificate` (Archive-safe historical prefix compatibility & `strict_maximal`)**:
  - Added `strict_maximal: bool = False` to `verify_certificate()`: after verifying `interval_sha256` and `terms_sha256` strictly, when all archived `cert.terms` match a strict prefix of the current engine's re-certified `expected_terms`, `verify_certificate()` returns `ok=True, status="OK_PREFIX_CERTIFIED"` by default (preserving compatibility with historical `schema_version=2` certificates from earlier engines such as `3259532` whose 5-term `greedy_egyptian` certificates remain 100% mathematically certified under the 6-term `fcdcfd6` engine) or `ok=False, status="NON_MAXIMAL_PREFIX"` when `strict_maximal=True`. Any differing or excess term continues to fail with `TERMS_MISMATCH`.
- **`ceexp.expansions` (Greedy Egyptian cylinder docstring, single-division endpoint check, & `certified_base_interval` prefix-doubling)**:
  - Fixed the unit-fraction cylinder interval notation in `_certify_greedy_interval()`'s docstring to `[1/a, 1/(a - 1))` (for `a > 1`).
  - Eliminated the second big-integer division `_ceil_div_rem(d, hi)` inside `_certify_greedy_interval()` using the exact algebraic equivalence $\lceil d/\mathrm{hi}\rceil = a_{\mathrm{lo}} \iff (a_{\mathrm{lo}} - 1)\mathrm{hi} < d \iff (a_{\mathrm{lo}} - 1)(\mathrm{hi} - \mathrm{lo}) < \mathrm{lo} - \mathrm{lo}_{\mathrm{next}}$ (verified across `1,810` rational intervals and 20k/100k-digit runs).
  - Added adaptive prefix-doubling to `certified_base_interval()` for built-in fast maps when `max_terms > 0` and `len(base_digits) > 64` after validating every element of `base_digits` up front (`5.0x`/`24.3x` faster stdlib and `4.1x`/`4.9x` faster `gmpy2` on 200k-digit base-2/base-16 3-term `greedy_egyptian` queries while preserving invalid tail-digit rejection).
- **`ceexp.certificate`, `ceexp.expansions`, & `ceexp.constant` (Strict `base_digits` / `max_terms` validation & exact greedy Egyptian interval recurrence)**:
  - Strictly validated every `base_digits` element in `certify_expansion()`, `certified_base_interval()`, `int_from_base_digits()`, `ExpansionCertificate.from_dict()`, and `verify_certificate()` to reject `bool` and non-`int` inputs (such as floats) before conversion instead of silently truncating via `int()`.
  - Hardened `_validate_max_terms()` to reject `bool` and non-`int` values (`TypeError` on certification/expansion entrypoints, `ValueError` in `from_dict()`, `INTERVAL_MISMATCH` in `verify_certificate()`) and applied it uniformly across `certify_expansion()`, `certify_rational_interval()`, `_resolve_expander()`, `_resolve_fast_mode()`, `ExpansionCertificate.from_dict()`, `verify_certificate()`, `certified_interval()`, and `certified_base_interval()`.
  - Added exact rational interval recurrence (`_certify_greedy_interval()`) for `greedy_egyptian` across `certified_interval()`, `certified_base_interval()`, `certify_rational_interval()`, and `verify_certificate()`, advancing while `lo > 0` and $\lceil 1/\text{lo} \rceil = \lceil 1/\text{hi} \rceil$ and eliminating conservative `guard=40` truncation on intervals such as `[Fraction(2, 5), Fraction(41, 100)]`.
- **`ceexp.certificate` (Identity conflict rejection, Pierce boundary consistency, and chunked SHA-256)**:
  - Rejected built-in algorithm identity conflicts in `_resolve_expander()`: passing an explicit `algorithm=...` that differs from a built-in map's canonical identifier (`"engel"`, `"pierce"`, `"luroth"`, `"continued_fraction"`, `"greedy_egyptian"`) now raises `ValueError` in both `certify_expansion()` and `certify_rational_interval()`.
  - Unified Pierce (and built-in) domain-boundary handling across all `guard` settings (`None`, `0`, `40`, `45`, …) in `certify_rational_interval()`, `verify_certificate()`, `certified_interval()`, and `certified_base_interval()`: intervals reaching outside Pierce's open domain `(0, 1)` (e.g., `[Fraction(1, 2), Fraction(1, 1)]`) consistently return an empty certified prefix `()` and verify cleanly instead of raising `ValueError` at non-default `guard`.
  - Streamed `_compute_terms_sha256()` in 4,096-term chunks instead of materializing one giant joined string/bytes buffer, producing bit-for-bit identical SHA-256 digests while cutting 1M-digit CF certificate peak `ru_maxrss` to `55.4 MiB` (`_compute_terms_sha256` `tracemalloc` peak `0.27 MiB`).
- **`ceexp.expansions` (16-step CF block composition)**:
  - Composed leaf blocks of up to 16 continued-fraction steps iteratively via `M(q) * A = [[a2, a3], [a0 - q*a2, a1 - q*a3]]` inside `_compose_cf_matrices()`, cutting 1,000,000-digit `gmpy2` CF certification time from `2.936 s` to `2.260 s` (`~23%` faster) with bit-identical `969,344` terms (`a44cc91f249e1515...`).
- **`benchmarks/stress_10m_and_wheel.py` (Isolated per-algorithm RSS measurement)**:
  - Executed each algorithm benchmark (`copeland_erdos_digits` and every `certified_interval` configuration, including `--full-all`) in its own isolated subprocess measuring `ru_maxrss` on a single unprofiled pass (removing the duplicate `tracemalloc` pass and cumulative single-process RSS skew).
- **`ceexp.certificate` (Schema `v2`, `guard` fidelity, legacy v1 diagnosis, and 3× faster verification)**:
  - Bumped emitted certificate `SCHEMA_VERSION` to `2` (`schema_version = 2`), adding `guard: int | None = None` to `ExpansionCertificate`, `to_dict()` / `from_dict()`, and `interval_sha256` (`b"ceexp:interval:v2:"` alongside `guarantee_level`).
  - Explicitly recognized legacy `schema_version = 1` payloads (pre-release `b3cdb92` format without `guarantee_level` / `guard` in `interval_sha256`) in `from_dict()` and `verify_certificate()`, returning a clear `ok=False, status="LEGACY_SCHEMA_V1"` diagnostic instead of a confusing `HASH_MISMATCH`.
  - Preserved effective `guard` across `functools.partial` chains and explicit `guard=...` kwargs in `certify_expansion()` and `certify_rational_interval()` (raising `ValueError` on conflicting partial vs. explicit `guard`, invalid `guard < 0`, or `guard` with `interval_certifier`), and passed `cert.guard` back during `verify_certificate()` re-certification.
  - Eliminated redundant big-integer conversions (`int_from_digits`) in `verify_certificate()` when `digits` or `base_digits` already match canonical string endpoints (and used `_digits_to_mpz_or_int` / fast ASCII string increments), cutting 100,000-digit `gmpy2` Engel verification from `~70–76 ms` to `~24 ms` (`~3×` faster, matching emission latency).
- **`benchmarks/stress_10m_and_wheel.py` (`--full-all` 10M reproduction)**:
  - Added `--full-all` flag to reproduce and verify all four full-prefix columns at $10^7$ digits (`engel=6799`, `pierce=6787`, `continued_fraction=9701394`, `luroth=11254679`) with deterministic SHA-256 verification in a single command.
- **`ceexp.expansions` (Interval-cylinder guarantee & custom `interval_certifier` in `certified_interval` / `certified_base_interval`)**:
  - Formalized the **Interval-Cylinder Property** in docstrings and `docs/api.md`: endpoint agreement $\operatorname{prefix}(L) \supseteq w$ and $\operatorname{prefix}(U) \supseteq w$ certifies $\operatorname{prefix}(x) \supseteq w$ for all $x \in [L, U]$ if and only if every prefix cylinder $\{x \in (0, 1) : \operatorname{prefix}(x) \supseteq w\}$ is an interval (verified for all five built-in maps: `engel`, `pierce`, `luroth`, `continued_fraction`, and `greedy_egyptian`).
  - Added optional keyword arguments `interval_certifier: Callable[[Fraction, Fraction, int | None], list[int]] | None = None` (mutually exclusive with `expansion`, raising `ValueError` if both or neither are given) and `assume_interval_cylinders: bool = False` to both `certified_interval` and `certified_base_interval`.
  - Passing a custom `expansion` callable without `interval_certifier` now emits a `UserWarning` unless `assume_interval_cylinders=True` is explicitly set, preventing silent uncertified guarantees while remaining 100% backward-compatible.
- **`ceexp.certificate` (Exportable & independently verifiable certificates, `guarantee_level`, and exact rational intervals)**:
  - Added pure-stdlib `ExpansionCertificate`, `CertificateVerification`, `certify_expansion`, `certify_rational_interval`, and `verify_certificate` (re-exported from `ceexp`), providing deterministic SHA-256 digests (`terms_sha256`, `interval_sha256`) with 100% `stdlib`/`gmpy2` hash parity, JSON round-trip serialization (`to_dict`/`from_dict`/`to_json`/`from_json`), and stateless independent re-certification.
  - Added `guarantee_level` (`"builtin_interval_cylinder"`, `"custom_interval_certifier"`, `"user_assumed_interval_cylinders"`) to `ExpansionCertificate`, `to_dict()`/`from_dict()`, `interval_sha256` hashing, and `verify_certificate()` validation.
  - Fixed `functools.partial` parameter fidelity in `certify_expansion` (and `certify_rational_interval`) to extract the effective `max_terms` from `functools.partial` chains, reject conflicting explicit `max_terms` with `ValueError`, and store the effective `max_terms` faithfully.
  - Added `certify_rational_interval(expansion, lo, hi, ...)` for portable certification directly over exact rational intervals `[lo, hi]` (including point intervals `lo == hi`), verified statelessly by `verify_certificate` from the stored JSON bounds.
  - Bumped QA development package version to `1.5.0.dev0` (PEP 440) to avoid wheel collision with PyPI `1.4.8`.
- **`ceexp.expansions` (`_ceil_div_rem` / `_floor_div_rem` GMP guard micro-optimization)**:
  - Checked `type(d) is int` before computing `bit_length()` and `max()` in `_ceil_div_rem()` and `_floor_div_rem()`, cutting 1,000,000-digit `gmpy2` Lüroth certification time from `3.881 s` to `2.994 s` (`1.30x` faster, eliminating 2.25M `mpz.bit_length()` and 1.13M `max()` calls) with 100% bit-identical outputs.
- **Cross-discovery QA suite, $10^7$-digit stress benchmark, and CI research gate**:
  - Added `tests/test_cross_discovery_qa.py` connecting `ExpansionCertificate`, `certify_expansion`, `certify_rational_interval`, `verify_certificate`, and `ceexp.residue` to Paper 3 (Lüroth traps, Pierce reflection, Theorem 7 obstruction family, and the Cross-Paper 3×4 divisor-termination regression on $f_h(t) = t + t^3/(1 + h t^4)$ for $2 \le b \le 30$), Paper 4 ($\rho_1(2)$ exact rational enclosure certifying 16 CF terms strictly from JSON bounds, Fermat–CRT, Jacobsthal primes), and Paper 5 JOSS 50k divergence points.
  - Added `benchmarks/stress_10m_and_wheel.py` exercising $10^7$ digits of Copeland–Erdős with explicit `tracemalloc` + `ru_maxrss` tracking (full $10^7$-digit GMP Engel `6,799` terms in `7.393 s` and Pierce `6,787` terms in `7.333 s`; 20-term queries in `7–8 ms`) plus end-to-end built-wheel hash parity checks across all 5 built-ins (`stdlib` vs `gmpy2`).
  - Added CI `verify-research` job in `.github/workflows/ci.yml` running `paper3/verify_paper3.py`, `paper4/verify_paper4.py`, and `paper/reproduce_joss_table.py --verify`, and expanded `ruff check` to cover `benchmarks/` and `paper/reproduce_joss_table.py`.

## v1.4.8 (2026-12-03)
Closes both proof-exposition findings from the external audit of `v1.4.7` and adds the exact $O(\sqrt{t})$ block-sum corollary to Paper 2:
- **Paper 2 (`Version 1.0.17`)**:
  - Corrected the rounding equivalence in `Theorem~\ref{thm:luroth-exact-formula}` to $-\{X\} < R \le 1 - \{X\}$ (noting $0 < R \le 1 - \{X\}$ as the sufficient condition proved).
  - Replaced the $O(h^2 b)$ term in the odd branch of `Theorem~\ref{thm:luroth-exact-formula}` with the exact integer polynomial $(125h^2 + 954h + 1750)b - (132h^2 + 990h + 1848)$, verified at both tail endpoints $\varepsilon = 13/b$ and $14/b$ for all $b \ge 325$.
  - Added **Corollary (`cor:luroth-exact-sum`)**: proves the exact $O(\sqrt{t})$ block-sum formula $\sum_{b \in \mathcal{B}_m} A(b) = t + D(t) - D(t/2) - E_c(m)$ with explicit periodic corrections $E_3(m) = 7 + \mathbf{1}_{m \equiv 1 \pmod 4}$ (period $4$) and $E_5(m) = 16 + \mathbf{1}_{m \equiv 1 \pmod 2} + \sum_{h \in \{7,9,11,13\}} \mathbf{1}_{t \equiv 1 \pmod h}$ (period $60$), yielding exact sum $52{,}235{,}727{,}089{,}961$ for the $m = 40$ even block of $1{,}649{,}267{,}441{,}664$ bases.
  - Synced `ceexp v1.4.8` citations, `docs/api.md`, and `paper2/README.md`.
- **Tests (`137` unit tests total)**:
  - Added `test_luroth_post_run_exact_block_sum` verifying $E_3(m)$, $E_5(m)$, and the $m = 40$ exact sum.

## v1.4.7 (2026-12-03)
Eliminates redundant recursive tree recomposition (up to 2.75× faster CF and 2.1× faster Lüroth at 1,000,000 digits) and proves the unifying exact closed-form post-run Lüroth formula in Paper 2:
- **`ceexp.expansions` (Upward composed-map reuse in `_certify_rec_map` & `_certify_rec_cf_map`)**:
  - Each recursive level now returns `(terms, composed_map)` upward to its parent (skipping composition at the root level via `need_map=False`), eliminating redundant leaf-to-root tree recompositions across recursion depths. Accelerates 1,000,000-digit continued fractions by ~2.75× and Lüroth by ~2.1× with bit-identical outputs while preserving `_certify_rec` and `_certify_rec_cf` signatures.
- **Paper 2 (`Version 1.0.16`)**:
  - Proved **Theorem (`thm:luroth-exact-formula`)**: exact closed-form post-run Lüroth denominator $A(b_k) = 2 + \lfloor t/h - \kappa_c/h^2 \rfloor$ ($\kappa_3 = 6$ for all even blocks $m \ge 5$, $\kappa_5 = 14$ for all odd blocks $m \ge 6$, $h = 2k - 1$) for **every** base $b_k \in \mathcal{B}_m$, with fully explicit polynomial bounds (`91/100 < 1` and `324/325 < 1`), unifying the density, oscillation, moment, and block-maximum corollaries and explaining the $\operatorname{ord}_h(2)$ exception periods.
  - Added the exact odd-subsequence Dirichlet subtraction proof ($\sum_{k=1}^{t/2}\{t/(2k-1)\} = \sum_{n=1}^t\{t/n\} - \sum_{j=1}^{t/2}\{(t/2)/j\} = \frac{t}{2}(1-\gamma)+o(t)$) in `Corollary~\ref{cor:luroth-moments}`.
  - Synced `ceexp v1.4.7` citations, `docs/api.md`, and `paper2/README.md`.
- **Tests (`136` unit tests total)**:
  - Added `test_luroth_post_run_exact_closed_formula` verifying `A(b_k) = 2 + floor(t/h - kappa_c/h^2)` across all bases of full blocks $m = 5..8$ (even) and $m = 6..8$ (odd).

## v1.4.6 (2026-12-03)
Closes every finding from the external audit of `v1.4.5`, delivers three more exact performance optimizations (~32–38 % end-to-end speedup at 1M digits, 63 % less RAM in `copeland_erdos_digits`, and sub-millisecond short queries), and proves sharp unique block maxima in Paper 2:
- **`ceexp.expansions` (Interval-width reuse, final-jump prefix margin, and fast ASCII validation)**:
  - Reuses the narrow interval width in `_certify_rec()` via the exact identity $T(\mathrm{hi}) = T(\mathrm{lo}) + \alpha(\mathrm{hi} - \mathrm{lo})$, cutting large-integer multiplications nearly in half with algebraic exactness.
  - Skips the final prefix-doubling step when within $1/16$ of `len(digits)` (`while k * 16 < n_len * 15`), eliminating duplicate work on `PARTIAL` queries at lengths $2^m + 1$.
  - Uses fast `bytes.isdigit()` ASCII validation for strings longer than 4,096 characters (cutting 20-term queries on 1M digits from ~2.3 ms to ~0.85 ms).
- **`ceexp.constant` (`bytearray`-backed `copeland_erdos_digits`)**:
  - Writes decimal prime representations directly into a `bytearray` and slices once, halving generation time and cutting peak RAM from ~82 MiB to ~30 MiB at 1,000,000 digits.
- **Paper 2 (`Version 1.0.15`)**:
  - Corrected the domain qualification of the $3/(b - 3)$ inequality in `Theorem~\ref{thm:ce-luroth}` (`for all real b > 3`).
  - Added the explicit divisibility/rounding justification ($h = 2k - 1$, $h \nmid t \implies \operatorname{dist}(t/h, \mathbb{Z}) \ge 1/h$; $h \mid t \implies h \mid c \in \{3, 5\}$) in `Corollary~\ref{cor:luroth-moments}`.
  - Added **Corollary (`cor:luroth-block-max`)**: proves the sharp unique block maximum $t - 4$ at $b_1 = t + 4$ for all even $m \ge 5$ (sharp at $m = 4$) and $t - 12$ at $b_1 = t + 5$ for all odd $m \ge 6$ (sharp at $m = 5$).
  - Synced `ceexp v1.4.6` citations, `docs/api.md`, and `paper2/README.md`.
- **Tests (`135` unit tests total)**:
  - Added `test_power_of_two_boundary_lengths_and_fast_ce_generator` and `test_luroth_post_run_unique_block_maximum`.

## v1.4.5 (2026-12-03)
Closes every finding from the external audit of `v1.4.4`, delivers major GMP & prefix-doubling speedups, and completes the Paper 2 oscillation & moments theory:
- **`ceexp.expansions` & `ceexp.verify` (2.2× GMP ingestion + ~370× prefix-doubling fast-paths)**:
  - Direct `gmpy2.mpz(digits, 10)` parsing (`_digits_to_mpz_or_int`) after strict ASCII validation when `gmpy2` is installed (keeping `int_from_digits` for stdlib-only installs), cutting 1,000,000-digit certification time by ~56 %.
  - Adaptive prefix-doubling (`32 -> 64 -> 128 -> ...`) in `certified_interval(..., max_terms=K)` when `max_terms > 0` and `len(digits) > 64`, preserving exact outward containment ($[L, U] \subseteq [L_k, U_k]$) and accelerating short `max_terms` queries on 1M-digit inputs from ~680 ms to ~2 ms.
  - `verify_bfile()` passes `max_terms=total` automatically for fast expansion modes, accelerating short b-file verification over large digit files.
- **`ceexp.cli` & `ceexp.verify` (Invalid UTF-8 exit code `3`)**:
  - Catch `UnicodeDecodeError` in `_load_digits_file()`, `parse_bfile()`, and `cli.main()` so unreadable files return exit code `3` (input error) instead of `1` (mathematical mismatch).
- **Paper 2 (`Version 1.0.14`)**:
  - Completed the four-endpoint comparison in `Corollary~\ref{cor:luroth-densities}` (including even entry $\frac{4}{3a(a-2)}$ and odd exit $\frac{8}{5(a-1)^2}$ for $a \ge 4$, and all four values $\frac{11}{30} < \frac{7}{18} < \frac{9}{20} < \frac{11}{24}$ for $a = 3$).
  - Added **Corollary (`cor:luroth-moments`)**: proves divergent block moments $\overline{A} = \ln t + 1 + \ln 2 + 2\gamma + o(1)$ and $\overline{A^2} = \frac{\pi^2}{4}\,t + O(\ln t)$ ($t = c \cdot 2^m$).
  - Synced `ceexp v1.4.5` citations, `docs/api.md`, and `paper2/README.md`.
- **Tests (`133` unit tests total)**:
  - Added `test_cli_invalid_utf8_returns_exit_code_3`, `test_certified_interval_prefix_doubling_exact_match`, and `test_luroth_post_run_moments`.

## v1.4.4 (2026-12-03)
Closes every finding from the external audit of `v1.4.3` and adds the exact cumulative oscillation interval for all post-run Lüroth denominators to Paper 2:
- **`ceexp.cli` (Strict `--digits-file` format validation)**:
  - Replaced `re.sub(r"\D", "", raw)` in `_load_digits_file()` with strict validation (`[0-9\s.]+`, at most one decimal point). `ceexp verify` now rejects scientific notation (`0.235711e-2`), signs (`-0.235711`), and stray characters (`0.23x5711`) with a non-zero exit code instead of silently stripping characters and returning `OK`.
- **Paper 2 (`Version 1.0.13`)**:
  - Upgraded **Corollary (`cor:luroth-densities`)** to prove the **exact cumulative oscillation interval** $[\liminf P_a(B),\, \limsup P_a(B)] = [\frac{11}{10a(a-2)},\; \frac{11}{6(a-1)^2}]$ for every $a \ge 3$ (e.g. $[11/30, 11/24]$ for $a = 3$ and $[11/80, 11/54]$ for $a = 4$), with all intermediate values attained as subsequential limits, and explicitly noted the simultaneous both-parity $a = 3$ band $4.6 \cdot 2^m \le b \le 4.9 \cdot 2^m$.
  - Synced `ceexp v1.4.4` citations and `paper2/README.md`.
- **Documentation & Tests (`130` unit tests total)**:
  - Synced `docs/api.md` (`v1.4.4`) and `paper2/README.md` (`Version 1.0.13`).
  - Added `test_cli_verify_rejects_malformed_digits_file` (verifying non-zero exit code and no `OK` on scientific notation, signs, letters, and double dots).
  - Extended `test_prime_block_exact_common_prefix_formula` with base `210` to exercise and assert all three branches (`E_k = 0`, `p_k = b`, ordinary).
  - Extended `test_luroth_post_run_cumulative_and_log_density` to verify both `[11/30, 11/24]` ($a = 3$) and `[11/80, 11/54]` ($a = 4$).

## v1.4.3 (2026-12-03)
Closes every finding from the external audit of `v1.4.2` and adds exact common-prefix and logarithmic-density theorems across both papers:
- **`ceexp.constant` & `ceexp.expansions` (Strict ASCII decimal digit validation + dynamic `int_max_str_digits` chunking)**:
  - `int_from_digits()`, `certified_interval()`, `engel_decimal()`, and `pierce_decimal()` now strictly validate that decimal digit strings contain only ASCII `'0'-'9'` (rejecting trailing newlines, whitespace, underscores, and signs with `ValueError` instead of silently shifting the interval scale, e.g. `"235711\n"`).
  - `_active_str_limits()` dynamically scales divide-and-conquer chunk sizes below `sys.get_int_max_str_digits()`, ensuring `int_from_digits("9"*641)`, `int_to_digits(10**640)`, and `certified_interval(luroth, "2"*641)` work cleanly even under Python's minimum `-X int_max_str_digits=640`.
- **`ceexp.residue` (Accurate primality-guarantee docstrings)**:
  - Updated `_is_prime_mr()`, `legendre()`, and `multiplicative_order()` docstrings to state accurately: deterministic below $2^{64}$ (12-base Miller–Rabin) and Baillie–PSW strong probable prime for integers $\ge 2^{64}$.
- **Paper 1 (`Version 1.0.11`)**:
  - Added **Proposition (`prop:common-prefix`)**: exact common-prefix formula for prime blocks with `ceil` carry for all $b \ge 2$ and $k \ge 4$: $D_k$ if $E_k = 0$, $D_k - 2$ if $E_k > 0$ and $p_k = b$, and $D_k - 1$ otherwise.
- **Paper 2 (`Version 1.0.12`)**:
  - Corrected cylinder endpoints ($I_a = [1/a, 1/(a-1))$) and block scaling range ($1 + O(2^{-m}) \le s \le 2 + O(2^{-m})$) in `Corollary~\ref{cor:luroth-post-run}`.
  - Added **Corollary (`cor:luroth-densities`)**: proves that the cumulative natural proportion of bases with post-run denominator $a \ge 3$ has no limit (giving exact cut-point limits $11/24$ at $B = 3 \cdot 2^m$ and $7/18$ at $B = 9 \cdot 2^{m-1}$ for $a = 3$), whereas the logarithmic density exists and equals $\log_2\!\left(\frac{(a-1)^2}{a(a-2)}\right)$ ($\log_2(4/3) \approx 0.4150375$ for $a = 3$).
  - Synced `ceexp v1.4.3` citations.
- **Tests (`129` unit tests total)**:
  - Added `test_digit_validation_and_int_max_str_digits_640` (including subprocess `-X int_max_str_digits=640`).
  - Added `test_prime_block_exact_common_prefix_formula` (bases $b = 2\dots 16$, including prime-base $p_k = b$ exceptions).
  - Added `test_luroth_post_run_cumulative_and_log_density` ($11/24$, $7/18$, and $\log_2(4/3)$).

## v1.4.2 (2026-12-03)
Closes every finding from the external audit of `v1.4.1` and adds the post-run Lüroth denominator frequency law to Paper 2:
- **`ceexp.residue` (Baillie–PSW primality test beyond $2^{64}$)**:
  - Upgraded `_is_prime_mr()` with the Strong Lucas probable prime test (Selfridge Method A) alongside the 12-base deterministic Miller–Rabin test for $n \ge 2^{64}$. Rejects the 79-bit Sorenson–Webster 12-base pseudoprime `318665857834031151167461`, fixing both `multiplicative_order(18313114726912660933513424, 34415912646075364326085789)` (now returning the exact order `399165290221`) and `legendre(41, 318665857834031151167461)` (now raising `ValueError`).
- **`ceexp.verify` (Graceful termination in decimal helpers)**:
  - Fixed `engel_decimal()` and `pierce_decimal()` to stop and return accumulated terms whenever the remainder reaches zero, preventing `DivisionByZero` on terminating decimals such as `"5"` (`[2]`) and `"01"`..`"99"`.
- **Paper 1 (`Version 1.0.10`)**:
  - Refined `Corollary~\ref{cor:precision}` to distinguish absolute-error precision $-\log_b E_k$ (for $E_k > 0$, noting $E_k = 0$ as exact equality) from matching leading base-$b$ prefix digits at carry boundaries (illustrating $k = 5$: $5$ matching digits vs $-\log_{10} E_5 \approx 11.20$).
- **Paper 2 (`Version 1.0.11`)**:
  - Added **Corollary (`cor:luroth-post-run`)**: proves that on each parity block $\mathcal{B}_m$ of bases whose Lüroth run of $2$'s in $\mathrm{CE}_b$ has exact length $m$, the first denominator immediately following the run equals $a \ge 3$ with exact asymptotic frequency $\frac{1}{(a-1)(a-2)}$ ($1/2$, $1/6$, $1/12$ for $a = 3, 4, 5$).
  - Synced `ceexp v1.4.2` citations.
- **Tests (`126` unit tests total)**:
  - Added `test_multiplicative_order_and_decimal_helpers_regressions` (79-bit Sorenson–Webster pseudoprime, exact order `399165290221`, `legendre` rejection, and `engel_decimal`/`pierce_decimal` across `"5"` and `"01"`..`"99"`).
  - Added `test_luroth_post_run_frequency_law` verifying the $1/((a-1)(a-2))$ law on the $m = 8$ even and odd base blocks.

## v1.4.1 (2026-12-03)
Closes every finding from the external audit of `v1.4.0` and adds two new corollaries completing both papers:
- **`ceexp.verify` (Exact outward integer Horner reconstruction for Pierce, Engel, and Lüroth)**:
  - Replaced truncated single-pass Horner division in `reconstruct()` and `reconstruct_luroth()` with strict-endpoint outward integer interval propagation (`_div_interval`, adaptive guard escalation `30 -> 120 -> 480`, and exact `Fraction` fallback). Fixes decimal-boundary rounding bugs such as `reconstruct([2, 10**40], True, 4)` (now returning `"4999"` instead of `"5000"`).
- **Paper 1 (`Version 1.0.9`)**:
  - Added **Corollary (`cor:qr-all-bases`)**: complete classification across all integer bases $b \ge 2$ — $(Q_b(N))$ converges *if and only if* $b$ is a perfect square (with limit $1$), and for every non-square base $b$ its limit-point set is the non-degenerate closed interval $[\liminf Q_b, \limsup Q_b]$.
  - Tightened the abstract wording on $\ln(a_k)/k$ to report the measured value $\ln(a_{2000})/2000 = 1.010$ as compatible with the metric limit $1$ while keeping the asymptotic limit explicitly open.
- **Paper 2 (`Version 1.0.10`)**:
  - Added **Corollary (`cor:mbonacci-onset`)**: proves the periodic regime of the $m$-bonacci Pierce length starts **exactly** at $b = m + D_m(m) + 1$ (`18`, `176`, `2,350` for $m = 3, 4, 5$).
  - Fixed the concluding sentence of `Corollary~\ref{cor:mbonacci-period}` (`L` is an eventual period and `L | T` for every eventual period `T`, removing the erroneous `T | L` slip).
  - Clarified in `Theorem~\ref{thm:dichotomy}` (item 2, Engel) that strict inequality $x_b < F(1/b)$ relies on the standing hypothesis $u_{L(b)} \ge b$ (contrasted with $u_n \equiv 1$, $b \ge 3$).
  - Synced `ceexp v1.4.1` citations.
- **`experiments/series_exp.py`**:
  - Relabeled zero Pearson correlation output from `0 = independientes` to `0 = correlacion lineal nula`.
- **Tests (`124` unit tests total)**:
  - Added `test_reconstruct_decimal_boundary_exactness` (`[2, 10**40]`, `[2, 10**1000]`, plus 300+ seeded decimal-boundary Pierce/Engel/Lüroth tests vs exact `Fraction`).
  - Added `test_exact_periodicity_onset_m3_4_5` verifying exact onset bases `18, 176, 2350`.

## v1.4.0 (2026-12-03)
Closes all three findings from the external audit of `v1.3.8` and adds two major unconditional theorems across Paper 1 and Paper 2:
- **Paper 1 (`Version 1.0.8`) — Unconditional non-convergence theorem (`thm:qr-nonconvergence`)**:
  - Upgrades the quadratic-residue non-convergence conjecture into an **unconditional theorem** on the observed cumulative proportion $Q(N)$ without assuming independence between $\left(\frac{10}{p_n}\right)$ and the parity of $d(n)$, applying James Maynard's local prime-cluster estimate (*Compos. Math.* 152, 2016, Theorem 3.3 & eq. (6.24)) inside each sufficiently large odd-digit block $[B, 10B)$ ($x = B/20$) to rule out both even-block limit points $\{1/2, 1\}$.
  - *(Historical note — v1.6 series: `thm:qr-nonconvergence` in Paper 1 was subsequently reformulated as a conditional proposition under a uniform consecutive-prime-pair hypothesis motivated by Maynard 2016; `paper/paper.md` and `README.md` reflect this conditional statement.)*
- **Paper 2 (`Version 1.0.9`) — Exact minimal eventual period for all $m \ge 3$ (`cor:mbonacci-period`)**:
  - Proves that the minimal eventual period of the canonical Pierce length of $b^{m-1}/D_m(b)$ ($b > m + D_m(m)$) is **exactly** $L = \operatorname{lcm}(1, \dots, D_m(m))$ for every $m \ge 3$, using local translation non-invariance of $F(b) = b\,D_{m-1}(b) \equiv 0 \pmod{p^e}$ across every prime power $p^e \parallel L$.
  - Documents the reproducible meet-in-the-middle CRT minimality certificate for $b_4^{\min}$ and syncs `ceexp v1.4.0` citations.
- **`ceexp.expansions` (Exact integer fast-path for Lüroth intervals ending at $x = 1$)**:
  - Added `_luroth_unit_endpoint_count(lo, d)` to compute the exact maximal run of leading `2`s on $[lo/d, 1]$ directly via integer shifts (`2^k * (d - lo) <= d`), eliminating conservative 1-term loss from outward bit-pruning on long intervals such as $[1 - 2^{-256}, 1]$ (now returning all 256 twos instead of 255).
- **`experiments/series_exp.py` (Strictly outward `Decimal.log10()` bounds)**:
  - Fixed `dec_log10_bounds()` to apply `ctx.next_minus()` and `ctx.next_plus()` immediately after `Decimal.log10()` (which ignores `ROUND_FLOOR`/`ROUND_CEILING` and always uses `ROUND_HALF_EVEN`) before directed addition.
- **Tests (`122` unit tests total)**:
  - Added `test_luroth_long_unit_endpoint_intervals` (base-2 `[1]*256`, `[1]*512`, base-10 `"9"*100`, `"9"*300`).
  - Added `test_tetranacci_minimality_certificate` (reproducible CRT meet-in-the-middle proof over all $536{,}870{,}912$ admissible classes via $32{,}768 \times 16{,}384$ split, certifying $b_4^{\min}$ in ~0.2 s).
  - Added `test_minimal_eventual_period_m3_4_5` verifying local non-invariance across every $p^e \parallel L$ for $m \in \{3, 4, 5\}$.

## v1.3.8 (2026-12-03)
Closes all three findings from the external audit of `v1.3.7` and adds two new proved results:
- **`ceexp.expansions` (Lüroth interval certifier at upper endpoint $x = 1$)**:
  - Updated `_interval_step`, `_certified_single_pass_reference`, and outward bit-pruning clamping in `_certify_rec` so that the closed right endpoint $x = 1 \in I_2 = [1/2, 1]$ is handled consistently everywhere: `certified_interval(luroth, "99")` now returns `[2, 2, 2, 2, 2, 2]` (instead of `[]`) and passes `verify_bfile` with `status == "OK"`.
- **Paper 1 (`Version 1.0.7`) & `experiments/series_exp.py`**:
  - Added **Proposition (`prop:qr-oscillation`)**: proves via the Prime Number Theorem and Proposition 21 that the heuristic quadratic-residue curve $H_j = (1 + f_j)/2$ jumps by $|H_{j+1} - H_j| \ge 0.2025 - o(1)$ for every odd $j \to \infty$ (hence has no limit), and corrected the empirical odd-block description to note movement *toward* $3/4$ (falling on 3- and 7-digit blocks, rising on 5-digit blocks from `0.540` to `0.728`).
  - Refined Lemma 14 wording (`already holds from k = 3` in base 10).
  - Upgraded `experiments/series_exp.py` to assert every denominator $a_k$ on both integer endpoints and compute all logarithms/ratios via 60-digit `Decimal` directed rounding (`ROUND_FLOOR` / `ROUND_CEILING`), eliminating float-subtraction cancellation at arbitrary $K$.
- **Paper 2 (`Version 1.0.8`)**:
  - Added the explicit 66-digit minimal extremal tetranacci base $b_4^{\min}$ attaining $L_{\max}(4) = 176$ (among $536{,}870{,}912$ admissible classes modulo $\operatorname{lcm}(1, \dots, 171)$) to Corollary 3, verified in `tests/test_paper2_theorems.py`.
  - Synced `ceexp v1.3.8` citations.

## v1.3.7 (2026-12-03)
Closes all three findings from the external audit of `v1.3.6` and strengthens both newly added theorems:
- **`ceexp.expansions` (`luroth` endpoint $x = 1$)**:
  - Fixed `luroth(d, d, ...)` returning invalid digit `[1]` (which caused `ZeroDivisionError` in `reconstruct_luroth`): now enforces the standard endpoint convention $a(1) = 2$ on $I_2 = [1/2, 1]$, so `luroth(10**60, 10**60, max_terms=4)` returns `[2, 2, 2, 2]` and reconstructs cleanly.
- **Paper 2 (`Version 1.0.7`)**:
  - Explicitly stated the endpoint convention $a(1) = 2$ ($1 = [2, 2, 2, \dots]$) in Section 2.
  - Upgraded **Corollary 3 (`cor:mbonacci-max`)** to the complete *if and only if* classification of extremal $m$-bonacci bases: $\operatorname{length}(m, b) = M + 5 \iff b > m + M$ and $D_m(b) \equiv -1 \pmod L$ ($L = \operatorname{lcm}(1, \dots, M)$), establishing the exact six residue classes modulo $360{,}360$ for tribonacci (`0, 58968, 65520, 131040, 288288, 353808`), exact natural density $1/60{,}060$, and minimal extremal base $b = 58{,}968$.
  - Synced `ceexp v1.3.7` citations.
- **Paper 1 (`Version 1.0.6`) & `experiments/series_exp.py`**:
  - Extended **Lemma 14 (`lem:prime-nonsparsity`)** from base $10$ to **all integer bases $b \ge 2$**: $E_k / h_{k+1} < 4b\,p_k^2 b^{-D_k} \le \frac{49}{128}(1/3)^{k-4}$ for all $k \ge 4$.
  - Refined Section 6 (Quadratic residues) to distinguish the observed oscillation up to $N = 10^6$ from the conjectured non-existence of a limit.
  - Hardened `experiments/series_exp.py` so the $k = 80, 1000$ ratio intervals propagate certified integer bounds for both $\mathrm{CE}_{10} - S_k = (\mathrm{CE}_{10} - T_k) + E_k$ and $E_k$ before outward rounding.
- **Tests (`119` unit tests total)**: Added `test_luroth_endpoint_one_and_reconstruction` (including all-base Lemma 14 base cases $b = 2\dots 15$) and verified all 6 extremal tribonacci residue classes modulo $360{,}360$ in `tests/test_paper2_theorems.py`.

## v1.3.6 (2026-12-03)
Closes all three findings from the external audit of `v1.3.5` and adds two new proved results to Paper 1 and Paper 2:
- **Paper 1 (`Version 1.0.5`)**:
  - Added **Lemma (`lem:prime-nonsparsity`)**: proves unconditionally via Bertrand's postulate that $E_k / (p_{k+1} 10^{-D_{k+1}}) < 40\,p_k^2 10^{-D_k} \le (2/5)^{k-3}$ for all $k \ge 3$, closing the open non-sparsity condition of Corollary `cor:precision` for decimal prime blocks with `ceil` carry.
  - Corrected the cross-reference to Paper 2 Theorem 2 to distinguish $b \ge m$ (universal 4-term prefix, length 4 iff $b = m$) from $b > m$ ($r_5 = D_m(m) \bmod (b - m)$).
- **Paper 2 (`Version 1.0.6`)**:
  - Added **Corollary (`cor:mbonacci-max`)**: proves that for every $m \ge 3$, the exact global maximum Pierce length across all bases $b \ge m$ is $L_{\max}(m) = D_m(m) + 5$ (`19` for tribonacci, first attained at $b = 58{,}968$ within eventual period `360,360`; `176` for tetranacci; `2,349` for pentanacci), attained at every $b > m + D_m(m)$ divisible by $\operatorname{lcm}(1, \dots, D_m(m))$.
  - Synced `ceexp v1.3.6` citations.
- **`ceexp.series` & `experiments/series_exp.py`**:
  - Added `base >= 2` validation at entry to `blocks()` so `prime_blockwise_series(..., rule="mod_base", base=0)` and `nico_leon_series` consistently raise `ValueError` instead of `ZeroDivisionError`.
  - Fixed `experiments/series_exp.py 1000 1` (`IndexError` on `ps[1000]`) by generating `K + 1` primes and rounding the printed ratio interval outward so it strictly encloses `0.50050028955`.
- **Tests (`118` unit tests total)**: Added `blocks`/`prime_blockwise_series`/`nico_leon_series` invalid-base checks in `tests/test_properties.py` and `test_m_bonacci_exact_global_max_length_corollary` in `tests/test_paper2_theorems.py`.

## v1.3.5 (2026-12-02)
Hardening and hygiene release closing all remaining items from the deep audit of `v1.3.4`:
- **`ceexp.series` (strict block-domain validation & differential oracle testing)**:
  - `blockwise_series` now validates `base >= 2`, `ndig >= 1`, and `0 <= value < base**ndig` for every block, raising `ValueError` on invalid inputs instead of `ZeroDivisionError` (in `signed`) or silent nonsense (in `ceil`).
  - Added `test_blockwise_series_input_validation` and `test_blockwise_series_differential_exact_oracle` (seeded randomized differential test against an exact `Fraction` oracle across 6 bases and all 3 carry modes) in `tests/test_properties.py` (`117` unit tests total).
- **`ceexp.laurent` & code hygiene**:
  - Explicitly documented in `src/ceexp/laurent.py` that the symbolic branching engine operates algebraically in general $\mathbb{Q}((t))$ while Paper 2 Theorem 3's asymptotic concatenation guarantees apply to nonnegative integer sequences $(u_n)$.
  - Resolved strict `ruff` (`B023` closures in `src/ceexp/benchmark.py`, `UP035` `collections.abc` imports across `src/ceexp/`) and added `[[tool.mypy.overrides]]` for optional `gmpy2` and `mpmath` in `pyproject.toml`.
- **Paper 1 (`Version 1.0.4`) & Paper 2 (`Version 1.0.5`)**:
  - Added explicit cross-reference in Paper 1 noting that the $m$-bonacci numerical observation is completely resolved by Paper 2 Theorem 2.
  - Synced `ceexp v1.3.5` references in Paper 2 (`Version 1.0.5`).

## v1.3.4 (2026-12-02)
Closes all findings from the external audit of `v1.3.3` and upgrades Paper 2's Proposition 5 to a complete classification across all bases $b \ge 2$:
- **`ceexp.series` (certified interval accumulator + exact rational boundary fallback)**:
  - Fixed a spurious-term bug in `blockwise_series(..., carry="signed")` when the exact residual vanishes (e.g., `blockwise_series([(3, 1), (437, 3), (5, 1)], base=10, carry="signed")` now returns `[3, 96]` instead of `[3, 96, 10**70]`). Both `ceil` and `signed` modes now maintain certified integer bounds `[acc_lo, acc_hi]` on the scaled partial sum and automatically fall back to exact rational arithmetic (`_ExactSeriesState.prefix_sum`) whenever the interval straddles zero or a rounding/`ceil` threshold.
- **Paper 2 (`paper2/luroth-mbonacci-concatenations.tex` & `.pdf`, Version 1.0.4)**:
  - Upgraded **Proposition 5 (`prop:ce-engel-222`)** to the complete *if and only if* classification across all integer bases $b \ge 2$: $a_3^{\mathrm{Eng}}(\mathrm{CE}_b) = a_4^{\mathrm{Eng}}(\mathrm{CE}_b) \iff b \in \{10, 20\}$ or $(6 \mid b \text{ and } b \ge 222)$, with exact run length $2$ ($a_5 > a_4$) in every case and exact natural density $1/6$. Proved via exhaustive interval certification for $2 \le b \le 221$, the 7-prime polynomial certificate in $b = 222 + 6t$ for $6 \mid b$, and 35 exact 7-prime polynomial certificates modulo $42$ for $6 \nmid b, b \ge 222$.
  - Tightened the Champernowne Engel run-length derivation to distinguish the $b - 3 + O(1)$ asymptotic from Theorem 3 and the exact equality $b - 3$ from Paper 1's boundary inequality, and synced `ceexp v1.3.4` citations.
- **Paper 1 (`paper/expansions-copeland-erdos.tex` & `.pdf`, Version 1.0.3) & `experiments/series_exp.py`**:
  - Made **Corollary `cor:precision`** explicitly conditional on $E_{k-1} = o(B_k b^{-D_k})$ (removing the claim that Proposition `prop:bounds` guarantees it for arbitrary sparse block sequences, citing the sparse $3^m$ counterexample, and noting that proving it unconditionally for prime blocks remains open).
  - Adjusted Appendix A.2 wording (`approaching 1/2` rather than `empirically decreasing`, since $R_{81} > R_{80}$) and extended `experiments/series_exp.py` to reproduce the $k = 1{,}000$ ratio directly.
- **Docs & Tests (`115` unit tests total)**: Clarified the `--digits 10000` vs `--digits 250000` scope in `README.md`, added `test_signed_carry_exact_zero_residual_omits_spurious_term` in `tests/test_properties.py`, and upgraded `test_ce_b_engel_universal_repetition_b222` in `tests/test_paper2_theorems.py` to verify the full iff classification across $2 \le b \le 221$ and all 35 non-$6\mid b$ classes modulo $42$.

## v1.3.3 (2026-12-02)
- **Paper 2 (`paper2/luroth-mbonacci-concatenations.tex` & `.pdf`, Version 1.0.3)**:
  - Precisely scoped Corollary 4 to exclude terminal-anomaly jumps and diverging runs driven by formal termination (Case (2) of Theorem 3).
  - Added **Proposition 5 (`prop:ce-engel-222`)**: proves via a 7-prime, 9-inequality polynomial certificate in $b = 222 + 6t$ ($t \ge 0$) that for every $6 \mid b$ with $b \ge 222$ (sharp; fails at $b = 216$), the Engel expansion of $\mathrm{CE}_b$ satisfies $(a_1, a_2, a_3, a_4) = (b/2, 2b/3 - 1, 6b + 7, 6b + 7)$ with $a_5 > 6b + 7$.
- **Paper 1 (`paper/expansions-copeland-erdos.tex` & `.pdf`, Version 1.0.2)**:
  - Qualified the `none`-mode permanent-offset statement in Corollary `cor:precision` to require a nonzero sum of per-block rounding errors (explicitly noting the exact-power case $B_k = 1$ in base $10$, where $a_k = 10^k$ and $S_N = T_N \to 1/9$).
  - Added the conditional $\frac{1}{2}$-ratio observation in Appendix A.2 (`Rational approximation`): $\log Q_k$ cancels in the ratio of constant vs. truncation exponents, yielding limit $1/2$ whenever $T_k - S_k = 10^{-2D_k + o(D_k)}$ (empirically $0.5064 \to 0.5005$ from $k = 80$ to $1{,}000$).
- **Tests (`114` unit tests total)**: Added `test_ce_b_engel_universal_repetition_b222` in `tests/test_paper2_theorems.py` and the exact-power $B_k = 1$ regression check in `tests/test_properties.py`.

## v1.3.2 (2026-12-02)
Closes the two remaining findings from the follow-up external audit of `v1.3.1`:
- **`ceexp.laurent` (algebraically certified `exact=True`)**:
  - `formal_pierce_tree`, `formal_engel_tree`, `formal_luroth_tree`, and `trace_formal_branch` with `exact=True` now delegate directly to the exact rational verification engine (`num=[0, *coeffs], den=[1]`), eliminating false truncation-based termination on finite polynomials (e.g. $P(t) = t + 2t^2 + \dots + 12t^{12}$ now produces `[98, 9800, 9801]` in Pierce and `[99, 100, 100]` in Engel at $b = 100$, matching `formal_rational_tree` identically and invariant under trailing zeros).
- **Paper 2 (`paper2/luroth-mbonacci-concatenations.tex` & `.pdf`, Version 1.0.2)**:
  - Formulated the cycle-exit clause of Theorem 1(3) in terms of the first differing digit $i < q$ (covering both proper-prefix termination $x = 17/24 \mapsto [2, 3, 2]$ and differ-then-terminate $x = 25/36 \mapsto [2, 3, 3]$ for $r = 8/11, C = [2, 3]$).
- **Metadata alignment**: Synced Paper 1 (`v1.0.1`), Paper 2 (`v1.0.2`), and `ceexp v1.3.2` references in `README.md`, `paper2/README.md`, `docs/api.md`, and `CITATION.cff`.

## v1.3.1 (2026-12-02)
Hardening release closing all four findings from the independent external audit of `v1.3.0`:
- **`ceexp.laurent` (strict truncated-prefix contract & `formal_rational_tree`)**:
  - `formal_pierce_tree`, `formal_engel_tree`, `formal_luroth_tree`, and `trace_formal_branch` now default to `exact=False` (truncated prefix) and raise `ValueError` on indeterminate vanishing boundaries (e.g. `formal_pierce_tree([1, 0, 0, 0], 1)`) rather than guessing a denominator or `terminated=True`.
  - Added `formal_rational_tree(num, den, expansion, steps, *, max_branches=4096)` to algebraically certify formal termination in $\mathbb{Q}(t)$ for exact rational generating functions $N(t)/D(t)$ with automatic precision doubling, plus `exact=True` for exact finite polynomials.
- **`ceexp.series` (truly exact lazy `SeriesTerm.u_exact`)**:
  - Eliminated the $O(b^{-W})$ fixed-point drift in `SeriesTerm.u_exact` (e.g. `blockwise_series([(4, 1)])[0].u_exact` now equals `Fraction(3, 5)` identically with zero error), via exact integer arithmetic for `carry="none"` and a zero-overhead lazy exact prefix-sum cache for `carry in ("ceil", "signed")`.
- **Paper 2 (`paper2/luroth-mbonacci-concatenations.tex` & `.pdf`, Version 1.0.1)**:
  - Refined the cycle-exit description in Theorem 1(3) to allow partial-block early termination on cylinder endpoints (explicitly documenting $r = 8/11$, $C = [2, 3]$, $x = 17/24 \mapsto [2, 3, 2]$).
- **Paper 1 (`paper/expansions-copeland-erdos.tex` & `.pdf`, Version 1.0.1) & `experiments/series_exp.py`**:
  - Clarified Appendix A.2 (`Rational approximation`) by reporting both the truncation exponent $\log(1/(T_k - S_k))/\log Q_k$ (`0.935, 0.466, 0.224, 0.119, 0.056`) and the true constant exponent $\log(1/(\mathcal{C} - S_k))/\log Q_k$ (`0.574, 0.262, 0.117, 0.061, 0.028`, certified via a 500-digit decimal interval).
- **Tests (`113` unit tests total)**: Added regression tests for indeterminate truncated prefixes, `formal_rational_tree`, partial-block cycle exit `[2, 3, 2]`, and exact `u_exact == Fraction(3, 5)`.

## v1.3.0 (2026-12-02)
- **New symbolic research module (`ceexp.laurent`)**:
  - Added exact formal Laurent-series branching engine in $\mathbb{Q}((t))$ ($t = 1/b$) using only Python's standard library (`fractions.Fraction`), exported publicly as `formal_pierce_tree`, `formal_engel_tree`, `formal_luroth_tree`, `trace_formal_branch`, `eval_poly`, `LaurentBranch`, and `FormalStep`.
  - Automatically computes congruence-branch quasipolynomials, degree lifts, boundary hits, formal termination (up to supplied series precision), and Lüroth order-$0$ collapse for arbitrary nonnegative integer concatenations $(u_n)$, with $O(d)$-memory finite-difference period bounds and pre-allocation `max_branches` enforcement.
- **Paper 2 — Version 1.0 (Publication-Ready, `paper2/luroth-mbonacci-concatenations.tex` & `.pdf`)**:
  - **Unified Formal Laurent Theory across all three expansions (Pierce, Engel, and Lüroth)**:
    - Extended **Theorem 3** (Quasipolynomial–Jump/Run Dichotomy) and **Corollary 4** to **both Pierce and Engel**, proving universal quasipolynomiality of $b_k(\mathrm{CE}_b)$ and $a_k^{\mathrm{Eng}}(\mathrm{CE}_b)$ for every fixed $k \ge 1$ and recovering Champernowne's exact $b - 3$ Engel run in one line; updated Table 2 with Engel branch counts (`2, 4, 10, 109`) and Remark 1 with the exact 82-branch decomposition of $b_4(\mathrm{CE}_b)$ on $b \equiv 1 \pmod 6$.
    - Proved **Theorem 5** (Lüroth Order-$0$ Collapse and Exact Initial Run of $\mathrm{CE}_b$): for every even $b \ge 8$ (sharp; fails at $b = 6$), $\mathrm{CE}_b = [b/2, 2, 3, 2^{M_{\mathrm{even}}(b)}, \ge 3, \dots]$ with $M_{\mathrm{even}}(b) = \lfloor \log_2((b-3)/3) \rfloor$; for every odd $b \ge 9$ (sharp; fails at $b = 7$), $\mathrm{CE}_b = [(b-1)/2, 5, 2^{M_{\mathrm{odd}}(b)}, \ge 3, \dots]$ with $M_{\mathrm{odd}}(b) = \lfloor \log_2((b-4)/5) \rfloor$ — proved unconditionally for all $b \ge 12$ via the 5-prime bracket. Consequently $a_k^{\mathrm{L\ddot{u}r}}(\mathrm{CE}_b) = 2$ for every fixed $k \ge 4$ and all sufficiently large $b$.
    - Retained **Theorem 1** (General Lüroth Perturbation), **Theorem 2** ($m$-bonacci Remainder Chain), and **Proposition 6** (universal 9-prime polynomial-interval thresholds for $\mathrm{CE}_b$).
  - Added publication-ready author affiliation, `Code and data availability`, `Disclosure statement`, and `Declaration of Generative AI Use`.
- **Tests (`112` unit tests total)**:
  - Added `tests/test_laurent.py` (`6` tests covering Pierce, Engel, Lüroth formal trees, $k=3$ metallic-mean branch split, `trace_formal_branch`, $O(d)$-memory huge-period abort, and error validation) and `test_ce_b_universal_luroth_initial_run_theorem` in `tests/test_paper2_theorems.py`.

## v1.2.0 (2026-12-02)
- **Paper 2 (`paper2/luroth-mbonacci-concatenations.tex` & `.pdf`, Draft v0.4)**:
  - **Quasipolynomial–Jump Dichotomy Theorem (Theorem 4 & Corollary 5, Section 5)**: Proved per congruence branch in $\mathbb{Q}((t))$ ($t = 1/b$) that for any nonnegative integer concatenation $(u_n)$, every fixed Pierce index $k$ is either eventually quasipolynomial in $b$ (with non-decreasing degree increasing iff a branch hits an upper boundary $\gamma_j = 0$, effective threshold $b_0(k, r)$) or terminates formally on that branch ($r_j(t) \equiv 0$, iff $F(t) \in \mathbb{Q}(t)$ coincides with a finite branch-specific formal Pierce expansion), triggering a super-polynomial jump $\Theta(b^{L(b) - 1 - D_j})$ (stable side) or $\Theta(b^{L(b) - 1 - D_j - \deg q_j})$ (drop side). Proved as an immediate corollary (via Cauchy–Hadamard + Vandermonde on $p_n \sim n \ln n$) that $b_k(\mathrm{CE}_b)$ is eventually quasipolynomial for **every** fixed $k \ge 1$ with no fixed-index super-polynomial jump, and added Table 2 (full $k \le 4$ branching tree with `2, 4, 10, 90` branches + $b \equiv 0 \pmod{M_k}$ trajectory up to $k = 8$, proving the exact $b_6$ leading coefficients `9/13, 9/22, 9/4`).
  - Defined the closed-form Champernowne rational approximant $R_{b,k}$ (Eq. 1), corrected Table 1 labels for $C_4$ ($R_{4,3}$) and $C_9$ ($R_{9,3}$), and added exact integer-arithmetic verification of all nine Table 1 predictions.
  - Generalized Theorem 1(3) and its proof to arbitrary $q$-cycles ($q \ge 1$, not all `2`), upgrading the $C_{12}$ ($R_{12,2}$, `[2, 9]`, $\Lambda = 144$) prediction from $\ge 120$ to exact **`127`** (0 integer error across all 9 rows).
  - Upgraded Proposition 3 to a universal algebraic proof for **all** $b \ge b_0$ ($6 \mid b, b \ge 30$; $b \equiv 3 \pmod 6, b \ge 81$; $b \equiv 5 \pmod 6, b \ge 245$) via 9-prime polynomial interval brackets in $\mathbb{Q}[k]$.
  - Corrected the 59-base $\mathrm{CE}_b$ Lüroth run-length statistic to exact observed values (`10`–`19`, median `13`, matching the i.i.d. expectation $\approx 13.1$; 2-cycle echo max `5` at $b = 2$), added Jager–de Vroedt (1969) and Dajani–Kraaikamp (2002) references, and clarified Engel's left/right asymmetry.
- **Tests (`tests/test_paper2_theorems.py`)**: Expanded to 7 tests (`105` unit tests total), adding `test_dichotomy_formal_laurent_tree_ce_b_and_champernowne` (verifying Champernowne Regime (b) termination, the full $k = 1..4$ $\mathrm{CE}_b$ tree against `certified_base_interval`, and the exact $b_6$ slopes `9/13, 9/22, 9/4`).

## v1.1.1 (2026-12-02)
- **Paper 2 foundation (`paper2/luroth-mbonacci-concatenations.tex` & `.pdf`, Draft v0.1)**:
  - Proved the **General Lüroth Left/Right Perturbation Theorem** (finite rationals: left $+1$ jump + exact run of $M_2 = \lfloor -\log_2 \delta \rfloor$ consecutive `2`s vs. right exact prefix + single giant denominator; fixed-point rationals $y_*(a_*) = (a_*-1)/(a_*^2-a_*-1)$ and $q$-cycles with asymmetric exit directions), matching certified Champernowne $C_b$ anomalies (`C_4: 223`, `C_6: 115`, `C_8: 321`, `C_9: 5,046`, `C_{10}: 85` eights, `C_{12}: 127` repeats of `[2, 9]`, `C_{16}: 1,866`) with zero integer error.
  - Proved the **Complete $m$-bonacci Pierce Remainder-Chain Theorem** for all $m \ge 3$ and all $b \ge m$ (universal 4-term prefix, fifth remainder bottleneck $r_5 = D_m(m) \bmod (b-m)$ with $D_m(m) = ((m-2)m^m + 1)/(m-1)$, exact length 4/5 criteria, and eventual periodicity for $b > m + D_m(m)$), resolving the numerical observation left open in Paper 1.
  - Documented deeper Pierce prefixes of $\mathrm{CE}_b$ for $6 \mid b$ ($b_5$ for $b \ge 30$, mod-$18$ structure of $b_6$) and odd bases ($b \equiv 1, 3, 5 \pmod 6$, sharp thresholds $b = 81$ and $b = 245$).
- **Tests (`tests/test_paper2_theorems.py`)**: Added 5 theorem-verification tests (`103` unit tests total) checking exact rational boundaries, native base-$b$ certified Lüroth anomalies, $m$-bonacci chains, and deep $\mathrm{CE}_b$ thresholds.

## v1.1.0 (2026-12-02)
- **Recursive 2×2 matrix half-GCD engine for `continued_fraction` (`ceexp.expansions`)**:
  - Added `_certify_rec_cf` + balanced-tree `_compose_cf_matrices` to `certified_interval(continued_fraction, ...)`, eliminating the last $O(N^2)$ path in `certified_interval` while preserving `_cf_single_pass_reference` untouched as a differential-test oracle.
  - At $N = 200{,}000$ digits of $\mathcal{C}$, runtime drops from `27.8 s` (`147,181` terms) to **`~3.2 s`** in pure Python (~8–9× faster) and **`2.1 s`** with `gmpy2` (~13× faster), certifying all **`193,667`** interval-valid terms (the previous `147,181`-term output was a correct but shorter prefix constrained by the conservative `guard=40` heuristic budget; no previously reported term changes).
- **Native base-$b$ certification (`certified_base_interval`)**:
  - Added `certified_base_interval(expansion, base_digits, base=10, **kw)` and `int_from_base_digits(digits, base)` to certify base-$b$ concatenations directly over $[L_b, L_b + b^{-M}]$ without decimal conversion overhead or guard-digit loss.
  - Promoted `champernowne_digits(n_digits, base=10)` to the public `ceexp` API (reused by `ceexp.benchmark`).
- **Run & periodic-echo detectors (`ceexp.expansions`)**:
  - Added `detect_constant_runs(terms, min_length=2)` and `detect_periodic_echoes(terms, min_repeats=3, max_period=12)` to identify Champernowne-type Lüroth/Engel constant runs and periodic cycle echoes (e.g. `[2, 9]` in $C_{12}$).
- **Tests**: Added `tests/test_v11_features.py` (98 unit tests total).

## v1.0.0 (2026-12-02)
First stable release (camera-ready paper + production Python package + verified OEIS/arXiv bundle).

- **Camera-ready paper (`paper/expansions-copeland-erdos.pdf`, Version 1.0)**:
  - Fixed half-open cylinder domain intervals in Section 3 (`[1/a, 1/(a-1))` for Engel and `[1/g, 1/(g-1))` for Greedy, matching the exact proofs and code).
  - Rewrote the Abstract and Section 1 Contributions to reflect all `v1.0.0` results (removed asymptotic `O(...)` inside floor notation; eliminated forward theorem references; ordered all Pierce theorems, then all Engel theorems, then the dual 3-regime table).
  - Eliminated **all** LaTeX warnings and layout overflows: **0 `Overfull \hbox`** (fixed `tab:champernowne`, `tab:regimes`, `tab:benchmark`, and long test identifiers), **0 `Underfull \hbox (badness 10000)`**, **0 float warnings**, **0 uncited bibliography entries** (removed unused `\bibitem{Am91}`), and populated PDF `Title`/`Author`/`Keywords` metadata.
  - Updated Table 1 (`tab:validation`) to all **eight** OEIS validation entries (adding `A262597`, Lüroth expansion of $e - 2$) and Section `sec:data` to `93` unit tests, recursive affine block certification, optional `gmpy2`, and both $1{,}000$-term Engel and Pierce b-files.
- **CLI, verification & large-integer safety (`src/ceexp/`)**:
  - Fixed a real >4300-digit `ValueError` crash in `ceexp certify --expansion greedy --digits 20000 --limit 0` (and in `verify_bfile` mismatch messages and `ceexp.benchmark` truncation/reporting) by routing all large-integer conversions through `int_from_digits`/`int_to_digits`.
  - Standardized `greedy_egyptian` to validate negative `max_terms` (and accept `max_terms=None`) like the other four expansions, guarded empty input in `reconstruct`, and updated `expansions.py` docstrings to reflect recursive block certification.
- **Packaging, sdist self-testing & data**:
  - Upgraded PyPI classifier to `Development Status :: 5 - Production/Stable`, added `MANIFEST.in` shipping `tests/fixtures/*` (including `A262597` in `oeis_reference.json`), `CHANGELOG.md`, and `CITATION.cff` in the PyPI `sdist`, guarded repo-only checkout tests cleanly with `skipUnless`, and added an extracted-`sdist` `unittest` gate in `.github/workflows/publish.yml`.
  - Updated `tests/test_reference.py::test_continued_fraction_A030168` to validate `ceexp.continued_fraction` via `certified_interval` directly, and added 3 regression tests (`93` unit tests total).
  - Added OEIS-ready `data/b_pierce_copeland_erdos_1000.txt` (~221 KB, verified 1,000/1,000), updated `.zenodo.json`, `docs/api.md` (covering 100% of `ceexp.__all__`), `data/README.md`, `experiments/README.md`, `CONTRIBUTING.md`, and cleaned/consolidated `docs/submission/`.

## v0.9.3 (2026-12-02)
- **Recursive divide-and-conquer affine block certification (`ceexp.expansions`)**:
  - Replaced the single-pass kernel in `certified_interval` (for `engel`, `pierce`, and `luroth`) with half-GCD-style recursive affine block certification (`_certified_block_recursive` + balanced-tree `_compose_affine`), while retaining the original `_certified_single_pass_reference` untouched as ground-truth oracle.
  - Pure-Python Lüroth at `N = 200,000` digits (`225,690` certified terms) drops from ~19 s to **1.39 s** (~14× speedup) with exact term-by-term agreement against the reference kernel; scales cleanly to `N = 10^6` digits without truncation.
  - Added `tests/test_block_certification.py` (90 unit tests total): differential checks (`recursive == reference`) across all 3 expansions, 3 constant families (`C`, Champernowne, random digits), `N = 300..15,000`, `max_terms` caps, boundary digits, and full OEIS b-file verification.
- **Optional `gmpy2` visibility**:
  - Highlighted `pip install "ceexp[fast]"` in `README.md`, `ceexp --help`, and `ceexp bench` output when running on pure Python `int`.

## v0.9.2 (2026-12-02)
- **Bug fix (unlimited default `max_terms`)**:
  - Changed the default `max_terms` in `engel`, `pierce`, `luroth`, `continued_fraction`, and `certified_interval` from `10**6` to `None` (unlimited), fixing silent truncation of Lüroth at $10^6$ digits (which stopped at 1,000,000 instead of all 1,125,611 certifiable terms).
  - Added strict validation rejecting negative `max_terms` and regression test `test_max_terms_none_default_no_silent_truncation` (87 unit tests total).

## v0.9.1 (2026-12-02)
- **Engel theorem & contrast hardening (`paper/expansions-copeland-erdos.pdf`, `tests/test_theorems_v09.py`)**:
  - Reformulated `thm:engel-general` with $(a_m + 1)^R Q_m \delta \le 1 < (a_m + 1)^{R+1} Q_m \delta$, removing the unproved irrationality hypothesis completely (valid for every real $x = r - \delta$, including exact rational termination at equality) and added boundary-equality tests.
  - Proved **$a_1(\mathrm{CE}_b) < a_2(\mathrm{CE}_b) < a_3(\mathrm{CE}_b)$** for every $b \ge 7$ (sharp: fails at $b = 6$ where $\mathrm{CE}_6 = \langle 3, 4, 4, 7, \dots \rangle$), with exact formulas $a_2(\mathrm{CE}_b) = 2b - 3$ (odd $b \ge 11$) and $a_2(\mathrm{CE}_b) = \lceil 2b/3 \rceil - 1$ (even $b \ge 10$), making the `tab:regimes` contrast at $a_2$ exact.
  - Noted explicitly that $b > u_6^{(k)}$ in `cor:engel-families` is sufficient (not sharp) and why Chebyshev is omitted from the Engel column.

## v0.9.0 (2026-12-02)
- **Dual Engel Classification (`paper/expansions-copeland-erdos.pdf`, `tests/test_theorems_v09.py`)**:
  - **General Engel Left-Perturbation Run-Length Theorem (`thm:engel-general`)**: Proved that for any finite Engel rational $r = \langle a_1, \dots, a_m \rangle$ and any irrational left-perturbation $x = r - \delta$, the Engel expansion of $x$ begins with $a_1, \dots, a_{m-1}$ followed by a constant run at $a_m + 1$ of exact length $R = \lfloor -\ln(Q_m \delta) / \ln(a_m + 1) \rfloor \ge 1$ (*if and only if*).
  - **Dual 3-Regime Engel Corollary (`cor:engel-families`)**: Proved logarithmic Engel constant runs for geometric powers $G_b^{(c)}$ ($b \ge c^2 + 1$, $R = \log_c b + O(1)$), the complete $k$-Fibonacci family $F_b^{(k)}$ (all $k \ge 1$, all $b > u_6^{(k)}$, exact 2-term rational $\langle b-k, b^2-kb-1 \rangle$, $R = \frac{1}{2}\log_{\mu_k} b + O(1)$), and Jacobsthal $J_b$ (sharp $b \ge 12$, $R = \frac{1}{2}\log_2 b + O(1)$), contrasting against linear runs in $C_b$ ($R = b - 3$) and no initial run in $\mathrm{CE}_b$ ($a_1(\mathrm{CE}_b) = \lfloor b/2 \rfloor < a_2(\mathrm{CE}_b)$ for all $b \ge 6$).
  - Upgraded `tab:regimes` to the complete **Dual Pierce–Engel 3-Regime Table**, updated `\bibitem{ES91}` to `J. Théor. Nombres Bordeaux`, and added `tests/test_theorems_v09.py` (86 unit tests total).

## v0.8.1 (2026-12-02)
- **Attribution & sharpness refinements (`paper/expansions-copeland-erdos.pdf`, `tests/test_theorems_v07.py`)**:
  - Cited **Erdős and Shallit (1991)** (*Séminaire de Théorie des Nombres de Bordeaux*, 3, 43–53) for the classical remainder-chain algorithm on finite Pierce rationals in `thm:pierce-kfib`.
  - Proved and declared sharpness of **$b \ge 2k + 2$** for every $k \ge 1$ (at $b = 2k + 1$, $D = k(2k + 3)$ collapses the expansion to $[k, k + 1, 2k + 3]$) and added regression test `test_k_fibonacci_2k_plus_2_sharpness` (82 tests total).
- **Citation maintenance (`README.md`, `CITATION.cff`)**:
  - Simplified Zenodo citation to the **Concept DOI** (`10.5281/zenodo.24693622`, which always resolves to the latest release) so version snapshot links never lag behind by one release.

## v0.8.0 (2026-12-02)
- **Complete $k$-Fibonacci / Metallic-Mean Classification (`paper/expansions-copeland-erdos.pdf`, `tests/test_theorems_v07.py`)**:
  - Closed the remaining $k \nmid (b^2 - 1)$ gap in `thm:pierce-kfib` completely: for **every $k \ge 1$ and every base $b \ge 2k + 2$**, setting $g = \gcd(k, b^2 - 1)$, $k' = k/g$, $D' = (b^2 - kb - 1)/g$, and defining the remainder chain $r_0 = k'$, $r_{j+1} = D' \bmod r_j$ ($r_m = 0$, $1 \le m \le k'$), $\frac{b}{D}$ has exact canonical Pierce expansion $[b - k - 1, b - k, b + 1, \lfloor D'/r_0 \rfloor, \dots, \lfloor D'/r_{m-1} \rfloor]$ with gap $\ge 2$ between consecutive tail terms.
  - Proved the **universal remainder-chain parity switch**: $F_b^{(k)}$ switches between Part 1 (even $m$, $b > u_{2m+6}^{(k)}$) and Part 2 (odd $m$, $b > u_{2m+8}^{(k)}$) of `thm:pierce-general`, with super-polynomial jump $b^{\log_{\mu_k} b + O(1)}$ in **every** base class (no excluded bases).
  - Added `test_k_fibonacci_universal_remainder_chain_all_classes` and `test_k_fibonacci_non_divisible_concatenation_parity_switch` (81 tests total).
- **README & citation precision fixes**:
  - Aligned `README.md` NIST STS wording exactly with the paper (`2/188` marginal `95/100` on first range, `0/188` on disjoint range; `0/188` on base 9).
  - Corrected `A262597` label in `README.md` to `Lüroth of e − 2`.
  - Updated Zenodo version snapshot DOI in `README.md` and `CITATION.cff` to `v0.7.2` (`10.5281/zenodo.24739440`).

## v0.7.2 (2026-12-02)
- **Paper & sharpness refinements (`paper/expansions-copeland-erdos.pdf`, `tests/test_theorems_v07.py`)**:
  - Removed the unverified `length >= 6` parenthetical for $k \nmid (b^2 - 1)$ in `thm:pierce-kfib`, stating strictly that those bases are not covered by Part 1.
  - Declared and regression-tested sharpness of **$b > u_9^{(k)}$** for $k \in \{2, 3, 4, 5, 6\}$ (`test_k_fibonacci_u9_sharpness`, 79 tests total), verifying both failure at $b = u_9^{(k)}$ and success at the first covered base above $u_9^{(k)}$.
- **Documentation & CI maintenance**:
  - Updated `README.md` to reflect all `v0.4`–`v0.7.2` theorems, the 3 Pierce growth regimes, 8 OEIS validations, 79 unit tests, and removed the duplicate Quickstart section.
  - Updated all GitHub Actions SHAs across `ci.yml` and `publish.yml` to Node 24 native releases (`checkout v7.0.1`, `setup-python v7.1.0`, `upload-artifact v7.0.2`, `download-artifact v8.0.2`).

## v0.7.1 (2026-12-02)
- **Theorem statement & bound refinements (`paper/expansions-copeland-erdos.pdf`, `tests/test_theorems_v07.py`)**:
  - Tightened the $k$-Fibonacci threshold in `thm:pierce-kfib` from $b > u_{10}^{(k)}$ down to **$b > u_9^{(k)}$** for all $k \ge 2$ (matching the empirical threshold $u_9^{(3)} + 1 = 12{,}971$ for $k = 3$).
  - Scoped `thm:pierce-kfib` and `tab:regimes` accurately to bases with $k \mid (b^2 - 1)$ (plus all bases for $k \in \{1, 2\}$), noting explicitly that $k \nmid (b^2 - 1)$ for $k \ge 3$ has length $\ge 6$.
  - Corrected the geometric powers statement for $c = 2$: $b_1(G_b^{(2)}) = b - 2$ holds for **every valid base $b \ge 3$** (no failing base; $b = 4$ fails for $c = 3$, so $b \ge 5$ is sharp for $c = 3$).
  - Marked the $m$-bonacci ($m \in \{3, 4, 5\}$) `[b-2, b-1, b]` prefix and varying Pierce length explicitly as a numerical observation verified in `tests/test_theorems_v07.py::test_m_bonacci_numerical_observation` (78 tests total), and replaced heuristic "inverse law" wording with precise exponent comparison.
- **CI supply-chain consistency**:
  - Pinned `actions/checkout` and `actions/setup-python` in `.github/workflows/ci.yml` to the same verified 40-character commit SHAs used in `.github/workflows/publish.yml`.

## v0.7.0 (2026-12-02)
- **Infinite linear-recurrence Pierce theorems (`paper/expansions-copeland-erdos.pdf`, `tests/test_theorems_v07.py`)**:
  - **Infinite $k$-Fibonacci / Metallic-Mean Theorem (`thm:pierce-kfib`)**: Proved the universal algebraic identity for $\frac{b}{b^2 - kb - 1}$ for all $k \ge 1$, giving an exact 4-term Pierce expansion whenever $k \mid (b^2 - 1)$ and a 5-term prefix + super-polynomial jump $b_6(F_b^{(k)}) = b^{\log_{\mu_k} b + O(1)}$ ($\mu_k = \frac{k + \sqrt{k^2 + 4}}{2}$), unifying Fibonacci ($k = 1$), odd-base Pell ($k = 2$), and bronze ($k = 3$).
  - **Pell parity switch ($k = 2$)**: Proved that Pell concatenations switch between Part 2 (opposite sign, sharp $b \ge 987$, fails at $b = 985 = P_9$) and Part 1 (compatible sign, sharp $b \ge 1182$, fails at $b = 1180$) of `thm:pierce-general` depending on base parity.
  - **Three additional recurrence corollaries (`cor:pierce-geom-cheb-jac`)**: Geometric powers $G_b^{(c)}$ ($b \ge c^2 + 1$, jump at $b_2 = b^{\log_c b + O(1)}$), Jacobsthal $J_b$ (sharp $b \ge 12$, jump at $b_4 = b^{\log_2 b + O(1)}$), and Chebyshev $T_b^{(k)}$ ($k \ge 3$, including $F_{2n}$, jump at $b_4 = b^{\log_{\lambda_k} b + O(1)}$), plus the 3-regime classification table (`tab:regimes`) contrasting polynomial ($b^{\Theta(b)}$), exponential ($b^{\log_\alpha b + O(1)}$), and non-rational ($\mathrm{CE}_b$, $\Theta(b^2)$) concatenations.
  - Added `tests/test_theorems_v07.py` (77 unit tests total).
- **Release & supply-chain maintenance**:
  - Added `.github/dependabot.yml` for weekly `github-actions` SHA updates.
  - Added a release tag vs. `ceexp.__version__` verification step in `.github/workflows/publish.yml`.

## v0.6.2 (2026-12-01)
- **Hardened & live automated PyPI Trusted Publishing**:
  - Pinned all GitHub Actions in `.github/workflows/publish.yml` to immutable 40-character commit SHAs (with tag comments) for supply-chain safety.
  - Added a mandatory unit test gate (`unittest` with strict `ceexp` deprecation warnings) before `python -m build` in the release pipeline.
  - First release published automatically via PyPI Trusted Publishing (OIDC) with verified provenance attestations.

## v0.6.1 (2026-12-01)
- **Packaging & automated release pipeline**:
  - Added `.github/workflows/publish.yml` to build both **sdist (`.tar.gz`)** and **wheel (`.whl`)** via `python -m build`, verify with `twine check`, and publish via Trusted Publishing (OIDC); `v0.6.1` itself was uploaded manually while the PyPI Trusted Publisher was being registered.
  - Published both `sdist` and `wheel` for `v0.6.1` so `pip download --no-binary ceexp` and source packagers work out of the box.
- **Paper & proof refinements (`paper/expansions-copeland-erdos.pdf`)**:
  - Explicitly attributed Part 1 of `thm:pierce-general` to the standard Pierce cylinder lemma in Shallit (1986).
  - Relaxed the 4-term Fibonacci generating rational identity $\frac{b}{b^2 - b - 1} = [b - 2, b - 1, b + 1, b^2 - b - 1]$ from $b \ge 6$ to its sharp threshold **$b \ge 4$** (noting collapse to $[1, 2, 5]$ at $b = 3$) and added regression test `test_corollary_fibonacci_rational_identity_from_b4` (73 tests total).
  - Added the explicit proof of super-polynomial growth $b_6(F_b) = \Theta(b^{L(b) - 8}) = b^{\log_\phi b + O(1)}$ in `cor:pierce-fib`.

## v0.6.0 (2026-12-01)
- **General Pierce Rational-Perturbation Theorem (`paper/expansions-copeland-erdos.pdf`)**:
  - Proved the exact *if and only if* stability-and-jump theorem for perturbations $x = r + \varepsilon$ of any finite Pierce rational $r = [b_1, \dots, b_k]$, covering both compatible sign ($b_{k+1} = \lfloor 1/(Q_k \delta) \rfloor$) and opposite sign ($[b_1, \dots, b_{k-1}, b_k - 1, b_k]$ with $b_{k+2} = \lfloor 1/(Q_k(b_k - 1)\delta) \rfloor$).
  - Unified Champernowne $C_b$ ($b \ge 8$, Part 1) and proved a new sharp-threshold **Fibonacci concatenation corollary** for $F_b$ ($b \ge 51$, Part 2, exact prefix $[b-2, b-1, b+1, b^2-b-2, b^2-b-1]$ and exact $b_6(F_b)$ formula; fails at $b = 50$), contrasting both against the non-rational polynomial regime of Copeland–Erdős $\mathrm{CE}_b$.
  - Added `tests/test_theorems_v06.py` verifying both halves of the general theorem, the exact rational check for $b = 51 \dots 55$, and certified interval tests for $F_b$ up to $b = 150$.
- **CLI & docs polish**:
  - Emits a `WARNING:` to `stderr` when `--digits` exceeds the digits available in `--digits-file`.
  - Documented `_default_offset` behavior for custom `@functools.wraps` decorators in `docs/api.md`.

## v0.5.5 (2026-12-01)
- **Full-file default for `--digits-file`**: `--digits` now defaults to `None` in `certify` and `verify`; when `--digits-file` is passed without `--digits`, the entire file is used instead of silently truncating at `5000` digits (built-in constants still default to `5000`).
- **Clean `parser.error` in `ceexp.benchmark.main`**: Running `python -m ceexp.benchmark 0` (or `-1`) now exits cleanly with status `2` and an argparse error message instead of a `ValueError` traceback.
- **Docs**: Documented `ceexp bench 50000 --output experiments/results/precision_benchmark.json` in `README.md` and `docs/api.md`.

## v0.5.4 (2026-12-01)
- **Safe default output for `ceexp bench`**: `ceexp.benchmark.main` now always defaults to `./precision_benchmark.json` in the current working directory and never silently overwrites the tracked `experiments/results/precision_benchmark.json`.
- **`argparse` in `ceexp.benchmark.main`**: Replaced manual flag loop with `argparse.ArgumentParser`, properly rejecting misspelled flags (e.g. `--outptu`).
- **Strict positive-integer validation**: `bench 0`/`-1`, `certify --digits 0`/`-5`, `certify --limit -1`, and `verify --digits 0` now return clean `ERROR:` messages on `stderr` with exit code `3`.

## v0.5.3 (2026-12-01)
- **CLI fix (`ceexp order`)**: Wrapped `multiplicative_order` domain errors in `_cmd_order` as `CLIInputError` so invalid inputs (`order 10 4`, `order 10 5`, `order 0 7`) print a clean `ERROR:` message to `stderr` with exit code `3`; added regression test `test_order_subcommand_invalid_inputs_exit_3`.
- **Theorem 3 completed for all odd classes mod 6**:
  - Proved **$b_3(\mathrm{CE}_b) = 6b + 24$** for every $b \ge 81$ with $b \equiv 3 \pmod 6$ (sharp threshold from $1 - 76/b - 116/b^2 - 900/b^3 > 0$ at $b = 81$).
  - Tightened the $b \equiv 1 \pmod 6$ upper-bound coefficient to its exact value `58/(21b^2)`.

## v0.5.2 (2026-12-01)
- **Theorem 3 extended (three new analytical proofs)**:
  - Proved **$b_5(\mathrm{CE}_b) = (b - 1)(b - 3)$** for every even base $b \ge 44$ with $6 \nmid b$ (sharp threshold $b - 43 > 0$).
  - Proved **$b_3(\mathrm{CE}_b) = (3b - 1)/2$** for every $b \ge 11$ with $b \equiv 5 \pmod 6$ and **$b_3(\mathrm{CE}_b) = \lfloor (6b - 4)/7 \rfloor$** for every $b \ge 7$ with $b \equiv 1 \pmod 6$.
  - Quantified the rational-approximation contrast explicitly ($|C_b - P_3/Q_3| < 2b^{-(b-1)}$ vs. $|\mathrm{CE}_b - P_3/Q_3| = 3b^{-5}(1 + O(b^{-1}))$) and cited `tests/test_theorems_v05.py::test_theorem_pierce_ce_step3_exact_rational_check` directly in Step 3.
- **Dedicated CLI/parser exceptions**: Added `BFileFormatError` (`ceexp.verify`) and `CLIInputError` (`ceexp.cli`) so `cli.main()` only catches expected user-input/format/I/O errors (exit code `3`) without masking internal `ValueError` bugs.

## v0.5.1 (2026-12-01)
- **Parser & CLI fixes**:
  - `parse_bfile` now uses `int_from_digits` (supporting arbitrary-size integers >4300 digits such as greedy Egyptian b-files) and strictly requires exactly 2 integer columns per data line (rejecting extra columns like `1 5 999`).
  - `verify_bfile` and `ceexp verify` now default to `offset=0` for `continued_fraction` (`cf`) and `offset=1` for all other expansions.
  - CLI input/format errors (`ValueError`, `OSError`) now print a clean `ERROR:` message to `stderr` and return exit code `3` (distinct from `1` = `MISMATCH`/`INDEX_ERROR` and `2` = `PARTIAL`).
- **Paper & theorem proofs**:
  - Fixed Step 2 algebraic identity in Theorem 3 (`1 + (18m - 10)/(8m^3)` with direct bound `4m > 22`), switched notation from $\mathbb{C}_b$ to $\mathrm{CE}_b$, and cleanly separated Theorem (analytically proved) from Proposition (computationally verified).
  - Upgraded Theorem 3 with complete analytical proofs of **$b_4(\mathrm{CE}_b) = \lceil b^2/6 \rceil - 1$** for all even $b \ge 18$ (quadratic vs. super-exponential in $C_b$) and **$b_2(\mathrm{CE}_b) = \lfloor 2b/3 \rfloor - 1$** for all odd $b \ge 7$.
  - Corrected the exact `signed` carry residue bound to $u_k \le a_k / (2a_k - 1)$ (attained at $u_1 = 4/7$ in base $7$).

## v0.5.0 (2026-12-01)
- *(No `src/` API changes relative to v0.4.3; release added the paper theorem and test suite.)*
- **New theorem for Copeland–Erdős $\mathbb{C}_b$**: Proved and interval-verified the exact linear Pierce prefix `[b/2 - 1, 2b - 3, 2b + 6]` for every even base $b \ge 16$ (and `[b/2 - 1, 2b - 3]` for $b \in \{8, 10, 12, 14\}$, `[2, 8, 19]` at $b = 6$), plus $b_1 = (b - 3)/2$ for every odd base $b \ge 7$ (with $b_2 = \lfloor 2b/3 \rfloor - 1$ verified for $b = 7 \dots 101$ and $b_3 = (3b - 1)/2$ for $b \equiv 5 \pmod 6$), contrasting directly with the super-polynomial jump of Champernowne $C_b$.
- **Block-wise series characterization**: Added verified tests and documentation for `carry="signed"` (exact convergence with half-band residues $u_k \in [0, 1/2]$ and positive denominators), the exact modular formula $u_k = \min(r_k, p_k - r_k)/p_k + O(p_k/10^{D_k})$ for `carry="none"`, and the early zero-return counterexample in $2^k + 1$.
- **Documentation**: README and `CITATION.cff` list the Zenodo concept DOI (`10.5281/zenodo.24693622`) and the v0.4.3 version DOI (`10.5281/zenodo.24705826`).

## v0.4.3 (2026-11-30)
- **Correctness fix**: Removed `__wrapped__` unwrapping in `certified_interval` so semantic decorators using `@functools.wraps` (e.g. computing the expansion of `2x`) are never silently bypassed to the raw single-pass kernel; added regression test.
- **Strict default offset**: `verify_bfile` and `ceexp verify` now default to `offset=1`, rejecting shifted OEIS b-files by default without requiring `--offset`.
- **Paper rigor**: Added explicit two-sided tail bounds on $\Delta_b$, explicit step-by-step inequalities for $b \ge 8$ (Pierce) and $b \ge 5$ (Engel, exact run length $b - 3$), and renamed "step irrationality exponent" ($\mu_3$) to "stepwise approximation exponent" ($\eta_3$).

## v0.4.2 (2026-11-30)
- Fixed `verify_bfile` and `ceexp verify` so partial b-files (more terms than `digits` can certify) return `PARTIAL` (exit code 2) instead of false `OK`, and strictly validate consecutive OEIS indices (`INDEX_ERROR`, exit code 1).
- Added external OEIS `A262597` (80-term Lüroth expansion of `e - 2`) to `test_reference.py`.
- Extended `certified_interval` fast single-pass detection to `functools.partial` and `__wrapped__` wrappers with default `guard=40`.
- Single-source `__version__ = "0.4.2"` in `ceexp/__init__.py` read dynamically by `pyproject.toml`.
- `ceexp bench` passes arguments directly to `benchmark.main(argv)` without mutating `sys.argv`; `--digits-file` rejects non-zero integer parts unless `--strip-integer-part` is passed.
- Unified CI into `.github/workflows/ci.yml` (removed duplicate `tests.yml`) with Python 3.11–3.13, `--fail-under=88` coverage gate, expanded `ruff`, and stricter `mypy`.

## v0.4.0 (2026-11-30)
- Extended single-pass outward bit-pruning certification to `luroth` (`N=50,000`: `1,925 ms` -> `1,344 ms` and `56,459` certified terms, +39% more terms from the same digits).
- Added OEIS b-file verification API (`verify_bfile`, `parse_bfile`, `reconstruct_luroth`) and `ceexp verify` CLI subcommand.
- Added PEP 561 `py.typed` marker for downstream static type checking.

## v0.3.7 (2026-11-30)
- Single-pass outward bit-pruning interval certification for `engel` and `pierce` (~6.1x faster pure Python at `N = 200,000`: `2,557 ms` -> `421 ms`).

## v0.3.6 (2026-11-30)
- Exact top-bit quotient estimation + multiplication verification (`_ceil_div_rem`, `_floor_div_rem`) avoiding $O(N^2)$ Python division (~2.2x faster pure Python).

## v0.3.5 (2026-11-30)
- Strict domain validation in `digits_in_base`, `multiplicative_order`, and `legendre`; real Pollard's rho coverage (`95%` in `residue.py`); `ceexp bench --output`.

## v0.3.4 (2026-11-30)
- Full `ceexp` multi-command CLI (`certify`, `bench`, `order`), `ceexp[fast]` (`gmpy2`), GitHub Actions CI (`coverage`, `ruff`, `mypy`, `gmpy2 + mpmath`), README badges.

## v0.3.0 – v0.3.3 (2026-11-30)
- Reoriented paper to Version 0.3 (Copeland–Erdős vs. Champernowne $C_b$, exact 3-term Pierce identity for $b/(b-1)^2$, precision-failure benchmark `ceexp.benchmark`, Luroth & continued fractions, thread-safe `localcontext()` and divide-and-conquer `int_from_digits`/`int_to_digits`, lazy `u_exact`, Pollard's rho, PyPI publication).
