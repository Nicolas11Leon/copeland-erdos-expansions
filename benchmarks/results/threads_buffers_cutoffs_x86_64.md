# Threads, buffers and cutoffs of the integer engine (#444)

C04, C06 and C07 of the audit of 4.1.0, measured on the Intel Core i5-10300H (4 cores, 8 logical CPUs), Linux, `rustc 1.100.0`, the `rust` backend of this tree. Each asks for a change only where the measures show a real gain; none does, so the engine keeps its buffers, its threads and its cutoffs, and these measures stay as the reference.

## Threads (C06)

`benchmarks/bench_threads.py --rounds 5`, then with `--cpus 0,1`: each workload in a fresh process whose pool has `RAYON_NUM_THREADS` threads, set for the child only (the library reads the variable and changes no global), in rounds whose order rotates and turns around, with one thread twice (`1` and `1'`) as the control. The best and median of 15 timed calls, the CPU time of the process over its wall time, and the peak of resident memory of the first call, cold. Every configuration gave the same digest of its results.

All 8 logical CPUs:

| Workload | Threads | Best | Median | CPU / wall | Speed-up (best) | Peak of a call |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| rad_dense | 1 | 88.9 ms | 100.0 ms | 0.99 | 1.00× | 32.0 MiB |
| rad_dense | 1' | 88.9 ms | 99.1 ms | 0.98 | 1.00× | 32.0 MiB |
| rad_dense | 2 | 87.3 ms | 94.7 ms | 1.05 | 1.02× | 32.0 MiB |
| rad_dense | 4 | 84.4 ms | 92.3 ms | 1.13 | 1.05× | 31.9 MiB |
| rad_sparse | 1 | 248.2 ms | 248.7 ms | 1.00 | 1.00× | 1.4 MiB |
| rad_sparse | 1' | 248.5 ms | 249.9 ms | 1.00 | 1.00× | 1.4 MiB |
| rad_sparse | 2 | 127.0 ms | 127.3 ms | 1.95 | 1.95× | 1.5 MiB |
| rad_sparse | 4 | 63.8 ms | 64.9 ms | 3.86 | 3.89× | 1.5 MiB |
| residues | 1 | 85.7 ms | 86.3 ms | 0.99 | 1.00× | 18.2 MiB |
| residues | 1' | 85.2 ms | 86.6 ms | 0.99 | 1.01× | 18.1 MiB |
| residues | 2 | 80.1 ms | 81.0 ms | 1.06 | 1.07× | 18.2 MiB |
| residues | 4 | 76.6 ms | 78.2 ms | 1.13 | 1.12× | 18.2 MiB |
| pi_digits | 1 | 182.2 ms | 194.9 ms | 0.98 | 1.00× | 6.2 MiB |
| pi_digits | 1' | 185.2 ms | 195.6 ms | 0.98 | 0.98× | 6.2 MiB |
| pi_digits | 2 | 168.7 ms | 173.8 ms | 1.14 | 1.08× | 6.2 MiB |
| pi_digits | 4 | 147.3 ms | 156.0 ms | 1.40 | 1.24× | 5.9 MiB |

Pinned to 2 CPUs, as a modest machine:

| Workload | Threads | Best | Median | CPU / wall | Speed-up (best) | Peak of a call |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| rad_dense | 1 | 91.7 ms | 97.4 ms | 0.99 | 1.00× | 32.0 MiB |
| rad_dense | 1' | 92.5 ms | 98.4 ms | 0.98 | 0.99× | 32.0 MiB |
| rad_dense | 2 | 84.1 ms | 92.2 ms | 1.06 | 1.09× | 32.1 MiB |
| rad_dense | 4 | 84.2 ms | 91.2 ms | 1.08 | 1.09× | 32.2 MiB |
| rad_sparse | 1 | 248.4 ms | 249.1 ms | 1.00 | 1.00× | 1.4 MiB |
| rad_sparse | 1' | 248.5 ms | 249.0 ms | 1.00 | 1.00× | 1.4 MiB |
| rad_sparse | 2 | 126.7 ms | 126.8 ms | 1.96 | 1.96× | 1.5 MiB |
| rad_sparse | 4 | 125.6 ms | 126.3 ms | 1.97 | 1.98× | 1.5 MiB |
| residues | 1 | 85.5 ms | 86.9 ms | 0.99 | 1.00× | 18.1 MiB |
| residues | 1' | 85.2 ms | 86.7 ms | 0.99 | 1.00× | 18.2 MiB |
| residues | 2 | 78.8 ms | 79.9 ms | 1.07 | 1.08× | 18.2 MiB |
| residues | 4 | 79.1 ms | 80.0 ms | 1.08 | 1.08× | 18.2 MiB |
| pi_digits | 1 | 192.3 ms | 194.9 ms | 0.97 | 1.00× | 6.2 MiB |
| pi_digits | 1' | 191.5 ms | 194.8 ms | 0.97 | 1.00× | 6.2 MiB |
| pi_digits | 2 | 162.2 ms | 164.1 ms | 1.16 | 1.19× | 6.2 MiB |
| pi_digits | 4 | 164.1 ms | 166.2 ms | 1.21 | 1.17× | 6.2 MiB |

- **More threads never cost time.** No workload is slower with 2 or 4 threads than with one, even with 4 threads on 2 CPUs; the control stays within 2 % of one thread.
- **Memory does not depend on them.** The peak of a call stays within 0.3 MiB between 1 and 4 threads, and the largest move, in the digits of pi, is down.
- **They help where the native work dominates.** The radicals of random 40-bit integers, one factorization each, run 1.95 times faster on 2 threads and 3.89 times on 4 (1.96 to 1.98 times on 2 CPUs); the digits of pi at 300,000 places, whose products of transforms run their three primes on threads from 3 threads on, 1.08 to 1.24 times. The radicals of consecutive integers and the residues `2^n mod n` gain 1.02 to 1.12 times: most of their time is outside the parallel sections (the buffer of 2,000,000 radicals, the 500,000 Python integers that the residues yield), and their tasks are already short (256 residues each).
- **Verdict.** Lending the pool of `ceexp-core` to the engine stays the default, with as many threads as `RAYON_NUM_THREADS` or the logical CPUs. One thread by default on a modest machine, as the backlog suggested, would make a machine of 2 CPUs up to 1.96 times slower on batches and save no memory; a user who wants one thread sets `RAYON_NUM_THREADS=1`, and the library sets no variable. The segments (`PARALLEL_MIN = 1024` elements per batch, 256 residues per task, the windows of the radical sieve) stay: the time they leave is outside them.

## Buffers (C04)

`tests/ball_memory.rs` measures the tables and chains of products and quotients at `10^4`, `10^5` and `10^6` bits apart (`benchmarks/results/ball_vs_bin_interval_x86_64.md`), and now also the blocks that one operation allocates and the memory that the first operations of each size leave in use, which it asserts bounded (at most 8 MiB) and not growing on a second call:

| Operation | Bits | `BinInterval` blocks / KiB per operation | `Ball` blocks / KiB per operation |
| :--- | ---: | ---: | ---: |
| product | 10000 | 6.0 / 15.0 | 5.0 / 9.9 |
| quotient | 10000 | 10.0 / 23.9 | 7.0 / 14.4 |
| product | 100000 | 6.0 / 169.4 | 5.0 / 109.0 |
| quotient | 100000 | 10.0 / 266.2 | 7.0 / 157.5 |
| product | 1000000 | 6.0 / 5320.0 | 5.0 / 2904.1 |
| quotient | 1000000 | 10.0 / 4505.2 | 7.0 / 2496.8 |

| Bits | Retained after the first product and quotient (KiB) | After the second (KiB) |
| ---: | ---: | ---: |
| 10000 | 0.0 | 0.0 |
| 100000 | 0.0 | 0.0 |
| 1000000 | 0.0 | 0.0 |

The engine already lends the scratch of one call down its recursion (Karatsuba, Toom-Cook and the division take one buffer from the caller), and the transforms keep no table: nothing stays in use after a large input. Reusing the scratch of one call in the next could save at most the time of its blocks, less the block of the result, which every operation allocates. `cargo run -p ceexp_core --release --example bench_alloc_share` times an operation against allocating and freeing, zeroed, as many blocks of the same bytes:

| Bits | Product | Its 5 blocks | Share | Quotient | Its 7 blocks | Share |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10000 | 7.7 µs | 0.29 µs | 3.8 % | 14.2 µs | 0.55 µs | 3.8 % |
| 100000 | 238.1 µs | 2.38 µs | 1.0 % | 530.7 µs | 3.26 µs | 0.6 % |
| 1000000 | 3084.8 µs | 61.75 µs | 2.0 % | 14195.3 µs | 54.98 µs | 0.4 % |

- **Verdict.** At most 3.8 % of an isolated operation at `10^4` bits, 1 % at `10^5` and 2 % at `10^6`, before the block of the result, and less in an application, whose time is not all products and quotients: below the noise of a real workload, for a cache of scratch that would keep memory between calls. The buffers stay as they are.

## Cutoffs (C07)

`benchmarks/calibrate_thresholds.py` calibrated every cutoff of the engine on 2026-12-18 with this compiler, on this machine with the assembly kernels (`benchmarks/results/calibration_x86_64.md`) and on an `aarch64` Neoverse-V3 (`benchmarks/results/calibration_aarch64.md`): every cutoff of the multiplication, the square, the division and the gcd scored at its current value within the noise of 1 % (Karatsuba 32 and 48 limbs, Toom-3 128 and 160, the transforms by bands of points), and only the radical sieve moved. Neither the kernels nor the compiler have changed since, so a new calibration would measure the same build.

- **Verdict.** The cutoffs and the dispatch of `radix.rs` stay. The scalar mirror (`--no-default-features`, the build of WebAssembly) shares the cutoffs of the assembly kernels and ships in no wheel; it is not calibrated apart. The official run at rest (#451) measures the applications again.
