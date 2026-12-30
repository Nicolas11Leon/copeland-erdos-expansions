# Release 4.2.1 against 4.2.0 and 4.1.0 (x86_64 and aarch64)

The official run of 4.2.1 before its tag (V421-6.1, #517), under protocol A5.2. The candidate is `3b91e81`: the pull requests #536 to #542 and the changes that this run itself asked for. It is compared with the tags `v4.2.0` (`6d7df02`), `v4.1.0` (`6d3ad65`), `v4.0.0` (`38ee982`) and `v3.0.1` (`d37fbc7`), and the integer engine with `dashu-int` 0.6.3, the one of 3.0.1. The candidate still calls itself 4.2.0: the release commit sets the number.

**It ran more than once**, because each run found something that the pull requests had not seen:
- the first, on `94b8ab5`: `certify_algebraic` was 1 to 3 % slower than in 4.2.0 on every backend and processor (section 2.4), and on EPYC and Neoverse the gcd of a few limbs and the division by two limbs were slower than `dashu-int` (section 4.1);
- the second, on `c246a84`, whose engine was compared with that of 4.0.0 row by row: each product, square and shift of a few limbs took 4 to 11 ns more than in 4.0.0 (section 4.2);
- the third, on `e674d6e`: the bytes of a big integer, which every one takes on its way to Python, were written limb by limb, by a loop whose speed followed its place in the binary: 12 to 24 % slower than in 4.2.0 on an EPYC 9V45 (section 3).

All of it is fixed in the candidate, and every table below comes from its own run unless it says otherwise.

It also answers the two alerts that the audit of 2026-12-25 left open on its prototype: the time of the radicals with `ceexp-core` and the peak of the expansions with both backends (section 6).

## Verdict

| Check | Result |
| :--- | :--- |
| Same results | **Met.** Each of the 16 public calls returns one SHA-256 digest in 3.0.1, 4.0.0, 4.1.0, 4.2.0 and 4.2.1, under the four configurations, in 7,040 runs on the laptop. The 40 points of `telemetry.rs` keep their fingerprint. The same holds within each run on GitHub (sections 2, 3 and 8). |
| Time of the public calls against 4.2.0 | **Met, with one cell above.** 63 of 64 cells take at most 1.01 of the time of 4.2.0 with 8 threads, and 63 on one CPU. The other is `primes` with both backends, above at both the best and the median: 1.014 and 1.017 with 8 threads, 1.012 and 1.011 on one CPU. Its functions are those of 4.2.0 and do the same work, and the sign follows what the process imported before the call: 0.975 and 0.979 when it imports only `ceexp.generators` (section 2.2). |
| Against 4.1.0 | 62 of 64 with 8 threads, and 63 on one CPU. One is above at both with 8 threads, the thermometer with both backends (1.015 and 1.046). It is the noise of the pool of threads: 0.996 and 0.997 on one CPU, and 0.986 and 0.997 in 38 rounds more (section 2.2). |
| Against 4.0.0 and 3.0.1 | 59 and 63 of 64. Four cells and one are above at both, by 1.0 to 1.9 %, on calls whose Python functions are those of 3.0.1 (section 2.2). |
| `telemetry.rs` against 4.2.0 | 35 of 40 points at or below 1.01 at the best. One is above at both the best and the median, `rad_batch` (1.033 and 1.037): it follows the place of the same instructions, and reads 0.998 and 0.996 with both builds aligned (section 3). On six processors of GitHub ten points were above at both in some run, and none with both builds aligned (section 8.1). |
| Never slower than `dashu-int` | **Met on the laptop:** no row of 488 is below 0.99. On six processors of GitHub 4 to 19 rows are: gcds that repeat one pair of operands, copies whose speed depends on two addresses, and shifts and roots that lose 1 to 5 ns (section 4.3). |
| Peaks | The import takes 0.14 MiB more than in 4.2.0, and the calls at most 0.13 MiB more. Three cells pass 1.01 with 8 threads, by 0.24 to 0.32 MiB, and two on one CPU (section 2.3). |
| Modest machines | All the calls run in 96 MiB of address space, and 62 of 64 in 64 MiB, where 4.1.0 and 4.2.0 run 60 (section 7). |
| Queries of a block, `NLPReal.digits` | As in 4.2.0: the median of the queries is 0.996 to 1.003 of its time (section 5). |
| Linux aarch64 and two more x86_64 processors | 59 cells of 64 at or below 1.01 of 4.2.0 on Neoverse-N2, 62 on EPYC 7763, 62 and 60 in two runs on EPYC 9V74. Three are above at both in one run (section 8). |

**What this run changed in 4.2.1:**
- `certify_algebraic` was 1 to 3 % slower than in 4.2.0, since #502. It now takes 0.93 to 0.98 of its time (section 2.4).
- The gcd of 3 to 64 limbs was slower than `dashu-int` on EPYC and Neoverse. It is now faster at every length, on the seven processors measured, once the operands change from one call to the next (section 4.1). A gcd of 1,000 digits takes 0.64 of the time of 4.2.0.
- So was the division of a number by one of two limbs, and the shifts and products of one or two limbs (sections 4.1 and 4.2).
- The bytes of an integer, on its way from Rust to Python, take 0.39 to 0.58 of the time of 4.2.0 (section 3).

## 1. Method

**Builds.** Each tree comes from a `git archive` of its commit and lies at a path of the same length, so that the layout of the processes does not differ by it (#409). All are built with rustc 1.100.0 in the `release` profile of the workspace, with `--locked` and offline, and their packages `ceexp_core` are given as folders. The Python sources are compiled to bytecode before any measurement.

**Machines.**
- **The laptop:** Intel Core i5-10300H (Comet Lake, 4 cores, 8 threads, kernels at level `avx2`), Linux 7.0, Python 3.12.3 with gmpy2 2.3.2, on mains. Sections 2 to 7.
- **GitHub**, 4 vCPUs, Python 3.12, `ubuntu-24.04` and `ubuntu-24.04-arm`: AMD EPYC 7763 (Zen 3), 9V74 (Zen 4) and 9V45 (Zen 5); Intel Xeon 8370C, 8573C, 6973P-C and 6975P-C; Arm Neoverse-N2 and V3. The processor changes from one run to the next, so a ratio always comes from one run.

**Protocol A5.2.** 11 rounds. In each one, every version runs once and 4.2.0 twice, each in a fresh process and in a new random order; the second run of 4.2.0 is the A/A control. All the versions share the rounds, so the ratios to 4.2.0, 4.1.0, 4.0.0 and 3.0.1 come from the same runs of the candidate. A ratio is that of the best times, with that of the medians beside it. Above 1.01 at both it reads as a regression, to be repeated and explained. `MALLOC_MMAP_THRESHOLD_=131072` is set for every version, so that the dynamic threshold of glibc does not move the peaks (#396).

**The load of other programs.** The laptop was in use while it measured. `--max-foreign 0.08` reads the CPU time of every other program during each piece of the run (a configuration of a call in a round, a run of the telemetry) and repeats the piece when it passes 8 % of the CPUs. The decision never looks at the times measured, so it favours no version.

**What reads as a regression.** A cell above 1.01 at both the best and the median is repeated with controls. Each one changes only where the code or the data lie: the versions with 450 or 900 functions that nothing calls (`--pad`), each version on the native library of the other (`--cross`), and native builds with every function and loop at the start of a line of 64 bytes. Three more say whether there is work to look for: `benchmarks/python_work.py` counts Python instructions, `benchmarks/code_diff.py` compares the machine code, and qemu counts the instructions that one call executes.

## 2. Public calls

### 2.1 Results

7,040 runs: 11 rounds of the 16 calls under four configurations, with six versions on the pool of 8 threads (4.2.0 twice) and four on one CPU (CPU 3, `RAYON_NUM_THREADS=1`). Each call returned one digest in all of them.

### 2.2 Time

Best of 11 rounds. In brackets, the ratio of the medians. Bold marks a ratio above 1.01.

| workload | configuration | 4.2.1 best (ms) | / 4.2.0 | A/A | p95 / 4.2.0 | / 4.2.0 on one CPU | A/A | / 4.1.0 | / 4.0.0 | / 3.0.1 |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `digits` | pure Python | 127.3 | 0.999 (0.999) | 1.000 | 1.067 | 0.997 (0.997) | 0.998 | 1.006 (1.004) | **1.019** (1.013) | **1.018** (1.015) |
| `digits` | `+gmpy2` | 123.2 | 1.003 (1.012) | 0.999 | 1.026 | 0.985 (0.998) | 0.989 | 1.002 (1.018) | 0.997 (1.008) | 0.998 (1.011) |
| `digits` | `+rust` | 3.58 | 0.999 (0.996) | 1.002 | 0.989 | 0.997 (1.001) | 0.999 | 0.689 (0.688) | 0.695 (0.688) | 0.404 (0.402) |
| `digits` | `+rust+gmpy2` | 3.59 | 1.000 (0.996) | 0.999 | 1.167 | 0.999 (1.007) | 0.997 | 0.690 (0.678) | 0.696 (0.694) | 0.404 (0.401) |
| `expansions` | pure Python | 742.8 | 1.001 (1.006) | 0.999 | 1.003 | 1.002 (1.001) | 1.000 | 1.001 (1.007) | 0.997 (0.999) | 0.997 (0.996) |
| `expansions` | `+gmpy2` | 239.1 | 0.998 (0.999) | 0.999 | 1.040 | 0.987 (0.994) | 1.004 | 0.996 (0.999) | 0.997 (0.983) | 0.996 (0.999) |
| `expansions` | `+rust` | 143.4 | 1.001 (1.001) | 0.997 | 1.393 | 0.996 (0.995) | 0.995 | 1.000 (1.007) | 0.822 (0.819) | 0.574 (0.578) |
| `expansions` | `+rust+gmpy2` | 125.2 | 0.995 (0.999) | 0.997 | 0.964 | 0.998 (0.998) | 1.001 | 0.724 (0.720) | 0.638 (0.639) | 0.600 (0.601) |
| `pi` | pure Python | 440.2 | 0.695 (0.695) | 1.001 | 0.701 | 0.695 (0.693) | 1.001 | 0.632 (0.630) | 0.632 (0.627) | 0.632 (0.632) |
| `pi` | `+gmpy2` | 440.1 | 0.693 (0.696) | 1.000 | 0.692 | 0.692 (0.688) | 1.000 | 0.632 (0.634) | 0.631 (0.634) | 0.630 (0.630) |
| `pi` | `+rust` | 45.0 | 1.007 (0.993) | 1.027 | 1.037 | 0.996 (0.996) | 1.001 | 0.889 (0.893) | 0.908 (0.890) | 0.412 (0.428) |
| `pi` | `+rust+gmpy2` | 45.0 | 1.005 (1.013) | 1.041 | 1.020 | 0.992 (0.992) | 0.998 | 0.891 (0.900) | 0.905 (0.917) | 0.412 (0.434) |
| `ln` | pure Python | 673.5 | 0.997 (0.991) | 0.998 | 0.938 | 1.001 (1.004) | 1.000 | 0.999 (0.999) | 0.998 (0.994) | 0.998 (0.997) |
| `ln` | `+gmpy2` | 675.2 | 1.002 (0.998) | 0.986 | 1.067 | 1.000 (0.996) | 0.997 | 1.001 (1.007) | 0.995 (0.997) | 0.997 (0.994) |
| `ln` | `+rust` | 5.69 | 0.996 (0.993) | 1.001 | 1.016 | 0.994 (0.993) | 1.001 | 0.119 (0.119) | 0.120 (0.119) | 0.061 (0.061) |
| `ln` | `+rust+gmpy2` | 5.63 | 0.971 (0.971) | 1.002 | 1.112 | 0.978 (0.974) | 1.001 | 0.118 (0.118) | 0.118 (0.119) | 0.060 (0.060) |
| `zeta` | pure Python | 337.6 | 0.998 (0.994) | 0.998 | 1.010 | 1.001 (1.006) | 1.005 | 0.999 (1.002) | 0.997 (0.999) | 0.998 (0.996) |
| `zeta` | `+gmpy2` | 283.9 | 1.004 (0.998) | 1.000 | 1.007 | 1.000 (0.997) | 1.000 | 1.003 (1.001) | 1.004 (1.000) | 1.005 (1.001) |
| `zeta` | `+rust` | 28.6 | 0.996 (0.996) | 0.997 | 1.025 | 0.995 (0.995) | 1.002 | 0.997 (0.997) | 1.002 (1.003) | 0.459 (0.459) |
| `zeta` | `+rust+gmpy2` | 28.7 | 1.001 (0.997) | 1.005 | 0.971 | 0.994 (0.998) | 0.994 | 1.001 (0.995) | 1.002 (1.001) | 0.460 (0.459) |
| `algebraic` | pure Python | 20.4 | 0.983 (0.979) | 1.001 | 0.972 | 0.983 (0.983) | 1.002 | 0.018 (0.018) | 0.018 (0.018) | 0.018 (0.018) |
| `algebraic` | `+gmpy2` | 7.82 | 0.952 (0.950) | 1.002 | 0.797 | 0.950 (0.945) | 1.002 | 0.017 (0.017) | 0.017 (0.017) | 0.017 (0.017) |
| `algebraic` | `+rust` | 6.84 | 0.935 (0.936) | 0.997 | 0.850 | 0.935 (0.936) | 1.000 | 0.033 (0.033) | 0.032 (0.032) | 0.016 (0.016) |
| `algebraic` | `+rust+gmpy2` | 6.85 | 0.930 (0.925) | 0.998 | 0.779 | 0.938 (0.937) | 1.000 | 0.015 (0.015) | 0.015 (0.015) | 0.015 (0.015) |
| `primes` | pure Python | 257.7 | 1.002 (1.001) | 1.002 | 0.894 | 1.000 (0.993) | 1.004 | 1.002 (1.001) | 1.004 (0.999) | 1.000 (0.998) |
| `primes` | `+gmpy2` | 256.9 | 0.996 (0.988) | 0.997 | 1.090 | 1.003 (0.993) | 0.998 | 0.998 (1.002) | 1.000 (1.006) | 1.005 (1.006) |
| `primes` | `+rust` | 42.7 | 1.009 (0.983) | 1.003 | 1.222 | 0.998 (0.982) | 1.000 | 1.003 (1.012) | **1.010** (1.019) | 0.833 (0.841) |
| `primes` | `+rust+gmpy2` | 43.0 | **1.014** (1.017) | 1.002 | 0.990 | **1.012** (1.011) | 1.002 | 1.009 (1.006) | **1.018** (1.012) | 0.837 (0.838) |
| `semiprimes` | pure Python | 219.1 | 1.001 (0.966) | 0.999 | 0.972 | 0.994 (0.992) | 0.995 | 1.009 (1.003) | **1.011** (1.015) | 1.007 (1.014) |
| `semiprimes` | `+gmpy2` | 217.0 | 1.003 (1.002) | 1.001 | 1.028 | 0.998 (0.995) | 0.997 | 0.999 (1.000) | 1.000 (1.001) | 1.001 (1.001) |
| `semiprimes` | `+rust` | 45.0 | 1.005 (1.003) | 1.003 | 1.092 | 1.001 (1.012) | 0.999 | 1.000 (1.004) | 0.996 (0.993) | 1.008 (1.012) |
| `semiprimes` | `+rust+gmpy2` | 45.1 | 1.001 (0.995) | 0.998 | 0.963 | 1.009 (1.009) | 1.000 | 1.007 (1.010) | 0.994 (1.002) | 1.006 (1.009) |
| `records` | pure Python | 3.87 | 0.972 (0.974) | 1.001 | 0.839 | 0.972 (0.974) | 1.000 | 0.013 (0.013) | 0.013 (0.013) | 0.013 (0.013) |
| `records` | `+gmpy2` | 4.68 | 0.968 (0.965) | 1.001 | 1.012 | 0.971 (0.976) | 0.999 | 0.016 (0.016) | 0.016 (0.016) | 0.016 (0.016) |
| `records` | `+rust` | 3.87 | 0.978 (0.974) | 1.000 | 0.898 | 0.981 (0.982) | 1.001 | 0.096 (0.096) | 0.100 (0.099) | 0.095 (0.095) |
| `records` | `+rust+gmpy2` | 4.68 | 0.967 (0.976) | 1.002 | 0.992 | 0.973 (0.968) | 0.998 | 0.115 (0.116) | 0.121 (0.121) | 0.115 (0.116) |
| `z_inv_b_primes` | pure Python | 163.8 | 1.006 (0.997) | 1.001 | 0.928 | 1.004 (1.011) | 1.000 | 1.008 (1.003) | 1.004 (0.999) | 1.002 (0.997) |
| `z_inv_b_primes` | `+gmpy2` | 163.2 | 1.001 (0.984) | 1.000 | 0.968 | 1.000 (1.001) | 1.000 | 1.004 (1.011) | 1.004 (1.015) | 1.008 (1.019) |
| `z_inv_b_primes` | `+rust` | 22.9 | 1.002 (1.002) | 1.003 | 0.911 | 0.997 (0.984) | 0.998 | 0.992 (0.970) | 1.007 (0.998) | 0.842 (0.844) |
| `z_inv_b_primes` | `+rust+gmpy2` | 23.0 | 1.002 (1.002) | 0.997 | 0.975 | 1.009 (1.027) | 1.003 | 1.004 (1.005) | 1.009 (1.011) | 0.847 (0.849) |
| `radicals` | pure Python | 1,043.1 | 0.998 (0.989) | 0.997 | 0.959 | 1.000 (0.996) | 0.999 | 1.000 (1.000) | 0.999 (0.995) | 1.001 (0.998) |
| `radicals` | `+gmpy2` | 1,041.8 | 1.001 (0.997) | 1.000 | 1.015 | 0.998 (0.998) | 0.999 | 0.999 (0.998) | 0.997 (1.000) | 1.000 (0.996) |
| `radicals` | `+rust` | 21.7 | 0.952 (0.951) | 0.998 | 0.935 | 0.947 (0.972) | 0.997 | 0.958 (0.946) | 0.939 (0.935) | 0.426 (0.420) |
| `radicals` | `+rust+gmpy2` | 21.6 | 0.953 (0.953) | 1.011 | 1.077 | 0.955 (0.971) | 0.999 | 0.946 (0.949) | 0.930 (0.932) | 0.422 (0.424) |
| `concatenation` | pure Python | 42.0 | 0.407 (0.402) | 1.000 | 0.357 | 0.408 (0.409) | 1.004 | 0.423 (0.422) | 0.422 (0.422) | 0.423 (0.421) |
| `concatenation` | `+gmpy2` | 41.6 | 0.421 (0.425) | 1.000 | 0.531 | 0.421 (0.425) | 0.999 | 0.421 (0.423) | 0.421 (0.424) | 0.422 (0.423) |
| `concatenation` | `+rust` | 7.67 | 0.998 (0.999) | 0.999 | 0.961 | 0.997 (0.997) | 0.998 | 0.999 (1.000) | 1.000 (0.997) | 1.003 (1.000) |
| `concatenation` | `+rust+gmpy2` | 7.67 | 1.006 (0.998) | 1.001 | 0.985 | 1.003 (1.001) | 0.999 | 1.001 (0.998) | 1.001 (1.000) | 0.998 (0.989) |
| `padding` | pure Python | 42.6 | 0.338 (0.339) | 1.001 | 0.335 | 0.338 (0.338) | 1.002 | 0.348 (0.348) | 0.347 (0.349) | 0.347 (0.348) |
| `padding` | `+gmpy2` | 42.3 | 0.347 (0.347) | 0.999 | 0.386 | 0.346 (0.347) | 0.997 | 0.348 (0.350) | 0.347 (0.346) | 0.347 (0.349) |
| `padding` | `+rust` | 8.38 | 1.000 (0.999) | 1.002 | 0.832 | 1.002 (1.002) | 1.000 | 1.002 (1.001) | 0.999 (1.001) | 0.998 (1.000) |
| `padding` | `+rust+gmpy2` | 8.37 | 0.996 (0.993) | 0.993 | 1.008 | 1.000 (1.000) | 1.001 | 0.999 (0.996) | 0.998 (0.999) | 0.998 (0.997) |
| `radical_embedding` | pure Python | 609.5 | 0.998 (0.996) | 1.003 | 1.069 | 0.998 (0.998) | 1.001 | 0.991 (0.993) | 0.992 (0.988) | 0.992 (0.991) |
| `radical_embedding` | `+gmpy2` | 611.5 | 0.998 (1.006) | 1.004 | 0.987 | 0.997 (1.004) | 0.998 | 0.997 (0.994) | 0.997 (0.993) | 0.998 (1.004) |
| `radical_embedding` | `+rust` | 12.8 | 0.906 (0.896) | 0.999 | 0.892 | 0.905 (0.897) | 0.998 | 0.906 (0.910) | 0.904 (0.919) | 0.691 (0.695) |
| `radical_embedding` | `+rust+gmpy2` | 12.9 | 0.923 (0.920) | 1.000 | 0.872 | 0.925 (0.929) | 1.003 | 0.925 (0.922) | 0.909 (0.903) | 0.693 (0.698) |
| `thermometer` | pure Python | 2,195.5 | 0.956 (0.958) | 1.000 | 0.939 | 0.956 (0.956) | 1.001 | 0.953 (0.958) | 0.957 (0.959) | 0.953 (0.959) |
| `thermometer` | `+gmpy2` | 2,199.1 | 0.955 (0.956) | 0.999 | 0.963 | 0.954 (0.949) | 1.001 | 0.955 (0.956) | 0.957 (0.954) | 0.954 (0.954) |
| `thermometer` | `+rust` | 40.4 | 0.980 (1.006) | 0.983 | 0.979 | 0.997 (0.995) | 0.999 | **1.017** (0.968) | 0.995 (0.984) | 0.384 (0.366) |
| `thermometer` | `+rust+gmpy2` | 40.3 | 1.006 (1.047) | 1.075 | 1.123 | 0.997 (1.000) | 1.001 | **1.015** (1.046) | **1.029** (0.998) | 0.377 (0.381) |
| `patterns` | pure Python | 593.3 | 0.998 (0.994) | 1.001 | 0.973 | 1.001 (1.009) | 1.002 | 0.999 (0.997) | 0.996 (0.997) | 1.000 (0.987) |
| `patterns` | `+gmpy2` | 594.7 | 1.000 (1.005) | 0.999 | 1.004 | 0.999 (0.997) | 0.998 | 1.002 (1.013) | 1.003 (1.010) | 1.001 (1.006) |
| `patterns` | `+rust` | 23.9 | 0.993 (1.009) | 0.992 | 0.975 | 0.994 (0.992) | 0.995 | 1.003 (1.005) | 0.981 (0.987) | 0.622 (0.631) |
| `patterns` | `+rust+gmpy2` | 23.8 | 0.984 (0.983) | 0.993 | 0.897 | 0.990 (0.984) | 1.001 | 0.994 (1.004) | 0.989 (0.991) | 0.622 (0.628) |

**Faster than 4.2.0 by 3 % or more, with 8 threads:** `padding` (0.34 to 0.35) and `concatenation` (0.41 to 0.42) without `ceexp-core`, `pi` without it (0.69 to 0.70), `radical_embedding` with it (0.91 to 0.92), `algebraic` with any accelerator (0.93 to 0.95), `radicals` with `ceexp-core` (0.95), the thermometer without it (0.96), `records` with gmpy2 (0.97), and `ln` with both backends (0.97).

**Above 1.01 of 4.2.0:** `primes` with both backends, at both the best and the median: 1.014 (1.017) with 8 threads and 1.012 (1.011) on one CPU. Repeated with the controls of section 1, 21 rounds, best and, in brackets, median, over 4.2.0:

| call | A/A | 4.2.1 | 4.2.0 on the library of 4.2.1 | 4.2.1 on that of 4.2.0 | 4.2.0 with 450 and 900 unused functions | 4.2.1 with them |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `primes`, both backends | 0.999 (1.008) | 1.009 (1.030) | 0.998 (1.001) | 1.010 (1.017) | 1.003 (1.024), 0.998 (1.001) | 1.008 (1.017), 1.009 (1.018) |
| `primes`, `ceexp-core` | 1.000 (0.982) | 1.001 (1.008) | 1.001 (0.995) | 1.003 (0.989) | 1.001 (0.994), 0.998 (0.987) | 1.000 (1.009), 1.001 (0.996) |

- The repetition reads 0.9 % more at the best, 0.4 ms in 43. It goes with the Python tree, not with the library.
- **The code of the call does not explain it.** Its functions are those of 4.2.0, character for character. A call runs the same 5,981,898 Python instructions and 86 calls into C in both versions, takes the same page faults within one, maps the same 21 arenas of the allocator and collects no garbage.
- **It depends on what the process imported before.** The process of this comparison imports five modules of `ceexp`: with them, 31 rounds more read 1.009 (1.009) again. When the same process imports only `ceexp.generators`, the same two trees read 0.975 (0.979), and 0.96 to 1.00 at the best with 0 to 700 unused functions and from six other folders. What differs between the two processes is where the interpreter keeps its objects. This report traces it no further.

The calls that run on the pool of threads were repeated as well with the controls, 21 rounds, best and, in brackets, median, over 4.2.0:

| call | A/A | 4.2.1 | 4.2.0 on the library of 4.2.1 | 4.2.1 on that of 4.2.0 | 4.2.0 with 450 and 900 unused functions | 4.2.1 with them |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| thermometer, both backends | 0.992 (0.994) | 0.989 (1.015) | 1.003 (0.999) | 0.992 (1.002) | 0.995 (0.989), 1.000 (0.993) | 1.012 (0.999), 1.015 (1.008) |
| thermometer, `ceexp-core` | 0.963 (1.024) | 1.024 (1.017) | 0.998 (1.011) | 0.988 (1.001) | 0.983 (0.986), 1.004 (0.996) | 0.968 (0.997), 0.972 (0.990) |
| `pi`, `ceexp-core` | 0.988 (0.985) | 1.003 (0.989) | 0.989 (0.993) | 1.003 (1.000) | 1.000 (0.998), 1.008 (1.000) | 0.999 (0.982), 1.006 (0.994) |
| `pi`, both backends | 1.006 (1.004) | 1.016 (0.999) | 0.991 (0.994) | 1.001 (1.010) | 1.026 (1.002), 1.017 (1.005) | 1.005 (1.003), 0.985 (1.003) |
| `ln`, `ceexp-core` | 0.998 (0.999) | 0.991 (0.989) | 0.981 (0.977) | 1.011 (1.015) | 1.000 (0.994), 0.994 (0.997) | 0.987 (0.985), 0.988 (0.985) |
| `ln`, both backends | 1.000 (1.001) | 0.976 (0.977) | 0.980 (0.981) | 0.992 (0.997) | 0.987 (0.987), 0.987 (0.990) | 0.980 (0.979), 0.974 (0.977) |

- **The thermometer** moves by up to 4 % at either figure whatever is changed, 4.2.0 against itself included. 4.2.1 adds nine Python instructions to a call of 40 ms (202 against 193, `benchmarks/python_work.py`).
- **`ln`** gains 1 to 2 % with the library of 4.2.1, on either Python.

**Against the older versions**, above 1.01 at both:
- the thermometer with both backends, 1.015 (1.046) of 4.1.0 with 8 threads, and 0.996 (0.997) on one CPU. Repeated against 4.1.0 in 38 rounds of fresh processes, it takes 0.986 (0.997) with both backends and 1.004 (0.983) with `ceexp-core`, where 4.1.0 against itself reads 0.977 (1.006) and 1.002 (0.988). The CPU time of all its threads is 0.973 (1.003) and 1.003 (0.999) of that of 4.1.0: the call does no more work;
- `digits` in pure Python, 1.019 (1.013) of 4.0.0 and 1.018 (1.015) of 3.0.1. Its two functions, `copeland_erdos_digits` and `_iter_primes`, are the ones of 3.0.1, character for character;
- `semiprimes` in pure Python, 1.011 (1.015) of 4.0.0, and 1.007 (1.014) of 3.0.1: `iter_semiprimes` and the functions it calls are those of 3.0.1;
- `primes` with `ceexp-core`, 1.010 (1.019) of 4.0.0, and with both backends, 1.018 (1.012); it takes 0.83 to 0.84 of the time of 3.0.1.

### 2.3 Peak

Resident peaks in MiB, the lowest of the rounds with 8 threads. The import is what the process holds before the call.

| workload | configuration | 4.2.0 | 4.2.1 | difference | of the import | of the call | ratio | A/A |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `digits` | pure Python | 26.4 | 26.5 | +0.05 | +0.14 | -0.02 | 1.002 | 1.000 |
| `digits` | `+gmpy2` | 30.9 | 31.1 | +0.16 | +0.14 | -0.02 | 1.005 | 1.002 |
| `digits` | `+rust` | 25.6 | 25.8 | +0.17 | +0.14 | +0.01 | 1.007 | 1.000 |
| `digits` | `+rust+gmpy2` | 30.0 | 30.3 | +0.24 | +0.12 | +0.03 | 1.008 | 1.000 |
| `expansions` | pure Python | 25.0 | 25.3 | +0.32 | +0.12 | +0.08 | **1.013** | 1.005 |
| `expansions` | `+gmpy2` | 30.2 | 30.3 | +0.07 | +0.10 | +0.00 | 1.002 | 0.997 |
| `expansions` | `+rust` | 28.7 | 28.9 | +0.21 | +0.14 | +0.13 | 1.007 | 0.996 |
| `expansions` | `+rust+gmpy2` | 33.9 | 34.1 | +0.21 | +0.09 | +0.01 | 1.006 | 1.004 |
| `pi` | pure Python | 24.6 | 23.4 | -1.23 | +0.14 | -1.48 | 0.950 | 1.000 |
| `pi` | `+gmpy2` | 28.1 | 28.1 | -0.06 | +0.15 | -0.28 | 0.998 | 1.001 |
| `pi` | `+rust` | 24.1 | 24.2 | +0.12 | +0.14 | -0.06 | 1.005 | 0.996 |
| `pi` | `+rust+gmpy2` | 28.8 | 28.7 | -0.07 | +0.16 | -0.14 | 0.998 | 0.999 |
| `ln` | pure Python | 21.3 | 21.4 | +0.08 | +0.14 | -0.05 | 1.004 | 0.998 |
| `ln` | `+gmpy2` | 25.8 | 26.0 | +0.18 | +0.12 | +0.05 | 1.007 | 1.000 |
| `ln` | `+rust` | 22.3 | 22.5 | +0.24 | +0.16 | +0.09 | **1.011** | 1.002 |
| `ln` | `+rust+gmpy2` | 26.8 | 27.1 | +0.27 | +0.17 | -0.07 | 1.010 | 1.005 |
| `zeta` | pure Python | 23.1 | 23.2 | +0.11 | +0.13 | -0.03 | 1.005 | 0.998 |
| `zeta` | `+gmpy2` | 28.0 | 28.1 | +0.14 | +0.12 | +0.04 | 1.005 | 1.001 |
| `zeta` | `+rust` | 24.0 | 24.3 | +0.25 | +0.11 | +0.11 | **1.010** | 1.003 |
| `zeta` | `+rust+gmpy2` | 28.6 | 28.7 | +0.05 | +0.15 | -0.01 | 1.002 | 1.002 |
| `algebraic` | pure Python | 20.9 | 21.0 | +0.09 | +0.14 | -0.02 | 1.004 | 1.000 |
| `algebraic` | `+gmpy2` | 26.0 | 26.0 | +0.04 | +0.11 | -0.02 | 1.001 | 0.999 |
| `algebraic` | `+rust` | 22.5 | 22.6 | +0.15 | +0.14 | -0.02 | 1.007 | 1.000 |
| `algebraic` | `+rust+gmpy2` | 27.4 | 27.6 | +0.16 | +0.13 | -0.00 | 1.006 | 0.997 |
| `primes` | pure Python | 46.0 | 46.2 | +0.11 | +0.10 | +0.00 | 1.002 | 1.000 |
| `primes` | `+gmpy2` | 50.7 | 50.7 | +0.08 | +0.11 | -0.03 | 1.002 | 1.001 |
| `primes` | `+rust` | 47.9 | 47.9 | +0.09 | +0.16 | -0.05 | 1.002 | 1.000 |
| `primes` | `+rust+gmpy2` | 52.5 | 52.6 | +0.11 | +0.09 | +0.02 | 1.002 | 0.998 |
| `semiprimes` | pure Python | 40.8 | 41.0 | +0.12 | +0.14 | +0.04 | 1.003 | 1.003 |
| `semiprimes` | `+gmpy2` | 45.5 | 45.5 | +0.03 | +0.16 | +0.00 | 1.001 | 0.999 |
| `semiprimes` | `+rust` | 38.1 | 38.3 | +0.11 | +0.16 | -0.05 | 1.003 | 0.999 |
| `semiprimes` | `+rust+gmpy2` | 42.6 | 42.8 | +0.12 | +0.11 | +0.00 | 1.003 | 0.998 |
| `records` | pure Python | 22.9 | 23.0 | +0.13 | +0.15 | -0.00 | 1.006 | 1.000 |
| `records` | `+gmpy2` | 27.5 | 27.6 | +0.15 | +0.12 | -0.01 | 1.005 | 1.000 |
| `records` | `+rust` | 23.9 | 24.1 | +0.19 | +0.17 | +0.01 | 1.008 | 1.001 |
| `records` | `+rust+gmpy2` | 28.4 | 28.5 | +0.10 | +0.14 | +0.00 | 1.003 | 1.001 |
| `z_inv_b_primes` | pure Python | 34.0 | 34.1 | +0.09 | +0.11 | -0.05 | 1.003 | 1.001 |
| `z_inv_b_primes` | `+gmpy2` | 38.5 | 38.6 | +0.12 | +0.06 | -0.02 | 1.003 | 1.002 |
| `z_inv_b_primes` | `+rust` | 35.7 | 35.9 | +0.19 | +0.16 | +0.07 | 1.005 | 0.996 |
| `z_inv_b_primes` | `+rust+gmpy2` | 40.3 | 40.4 | +0.04 | +0.16 | +0.02 | 1.001 | 0.999 |
| `radicals` | pure Python | 32.0 | 32.1 | +0.16 | +0.12 | +0.00 | 1.005 | 1.000 |
| `radicals` | `+gmpy2` | 36.6 | 36.7 | +0.14 | +0.12 | -0.03 | 1.004 | 0.999 |
| `radicals` | `+rust` | 34.1 | 34.4 | +0.30 | +0.16 | +0.09 | 1.009 | 1.003 |
| `radicals` | `+rust+gmpy2` | 38.7 | 38.8 | +0.09 | +0.12 | -0.20 | 1.002 | 0.999 |
| `concatenation` | pure Python | 38.1 | 38.3 | +0.19 | +0.14 | +0.00 | 1.005 | 1.000 |
| `concatenation` | `+gmpy2` | 42.7 | 42.7 | -0.00 | +0.12 | -0.02 | 1.000 | 0.997 |
| `concatenation` | `+rust` | 25.5 | 25.6 | +0.11 | +0.16 | -0.09 | 1.004 | 1.000 |
| `concatenation` | `+rust+gmpy2` | 30.0 | 30.2 | +0.17 | +0.17 | +0.06 | 1.006 | 1.001 |
| `padding` | pure Python | 40.6 | 38.5 | -2.14 | +0.12 | -2.28 | 0.947 | 1.000 |
| `padding` | `+gmpy2` | 45.2 | 42.9 | -2.31 | +0.10 | -2.39 | 0.949 | 1.000 |
| `padding` | `+rust` | 25.9 | 26.0 | +0.17 | +0.16 | +0.07 | 1.006 | 0.999 |
| `padding` | `+rust+gmpy2` | 30.2 | 30.3 | +0.11 | +0.11 | -0.03 | 1.003 | 1.000 |
| `radical_embedding` | pure Python | 22.3 | 22.5 | +0.18 | +0.15 | +0.02 | 1.008 | 1.001 |
| `radical_embedding` | `+gmpy2` | 26.9 | 27.0 | +0.12 | +0.12 | +0.00 | 1.004 | 1.002 |
| `radical_embedding` | `+rust` | 23.4 | 23.6 | +0.15 | +0.14 | -0.01 | 1.007 | 0.998 |
| `radical_embedding` | `+rust+gmpy2` | 27.9 | 28.1 | +0.19 | +0.14 | -0.05 | 1.007 | 1.001 |
| `thermometer` | pure Python | 67.6 | 26.6 | -41.03 | +0.17 | -41.31 | 0.393 | 1.002 |
| `thermometer` | `+gmpy2` | 72.0 | 31.2 | -40.82 | +0.16 | -40.92 | 0.433 | 1.000 |
| `thermometer` | `+rust` | 39.3 | 39.2 | -0.16 | +0.16 | -0.13 | 0.996 | 0.992 |
| `thermometer` | `+rust+gmpy2` | 43.6 | 43.8 | +0.16 | +0.11 | +0.11 | 1.004 | 0.994 |
| `patterns` | pure Python | 37.1 | 37.3 | +0.18 | +0.14 | +0.00 | 1.005 | 0.999 |
| `patterns` | `+gmpy2` | 41.7 | 41.8 | +0.14 | +0.10 | +0.04 | 1.003 | 1.000 |
| `patterns` | `+rust` | 38.6 | 38.8 | +0.19 | +0.15 | -0.01 | 1.005 | 1.000 |
| `patterns` | `+rust+gmpy2` | 43.2 | 43.3 | +0.11 | +0.16 | -0.04 | 1.003 | 0.999 |

The import of the larger package takes 0.14 MiB more at the median, 0.45 more than 4.1.0 and 0.59 more than 3.0.1. The calls themselves take at most 0.13 MiB more than in 4.2.0. Three cells pass 1.01 with 8 threads, by 0.24 to 0.32 MiB, and two on one CPU, by 0.25 and 0.36. The thermometer without `ceexp-core` needs 41 MiB less, since its sum no longer keeps a fraction for each term (#512). Against 3.0.1 the largest rise is that of the expansions with both backends, 32.1 to 34.1 MiB, for 0.60 of the time.

### 2.4 `certify_algebraic`, slower in the first run

The first run found the cube root of two to 3,000 terms slower than in 4.2.0: by 1.1 to 1.9 % on the laptop, with gmpy2 and with `ceexp-core`, and by 0.5 to 3.6 % on GitHub. Since #502 the certificate of a rational interval compared its two ends as fractions, which multiplies each numerator by the other denominator: about 40 µs on ends of 10,000 bits. It now brings both ends to a common denominator first, by a shift when they are dyadic, and compares two integers. The call takes 0.98 of the time of 4.2.0 in pure Python and 0.93 to 0.95 with any accelerator, and 0.94 to 0.99 on GitHub.

## 3. The engine and the kernels (`telemetry.rs`)

The 40 points of `telemetry.rs`, 11 rounds, with 4.2.0, 4.1.0 and 4.0.0 in the same rounds. Every point keeps one fingerprint in all the versions.

- **Faster than 4.2.0:** the gcd takes 0.64, 0.76 and 0.92 of its time at 1,000, 10,000 and 100,000 digits, the bytes of an integer (`conv`) 0.39 to 0.58, and the parser of 1,000 decimal digits 0.95.
- **At or below 1.01 of 4.2.0 at the best: 35 of 40.** Four of the others are not above it at the median: `divrem` of 1,000 and 100,000 digits (1.014 and 1.016), `from_dec` of 10,000 (1.013), and `mul` of 1,000,000 (1.042, with 0.973 for 4.2.0 against itself). Repeated, 11 rounds with the controls, they read 0.999, 0.998, 1.018 (1.006 at the median) and 1.012 (0.995).
- **One is above at both the best and the median, `rad_batch`:** 1.033 and 1.037, and 1.031 and 1.032 when repeated. The sieve has the same instructions in both builds, at another place. With every function and every loop of both at the start of a line of 64 bytes it reads 0.998 and 0.996. On six processors of GitHub, in thirteen runs, it reads 0.987 to 1.019 at the best, and is above at both on none.

| group | point | size | 4.2.0 best (µs) | 4.2.1 best (µs) | best ratio | A/A | median ratio | A/A | p95 ratio | / 4.1.0 | / 4.0.0 |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| int | `conv` | 1,000 | 0.071 | 0.041 | 0.577 | 1.000 | 0.569 | 1.014 | 2.040 | 0.577 (0.569) | 0.569 (0.569) |
| int | `mul` | 1,000 | 1.275 | 1.270 | 0.996 | 1.002 | 1.002 | 1.006 | 0.972 | 0.995 (1.000) | 0.995 (1.002) |
| int | `sqr` | 1,000 | 0.834 | 0.817 | 0.980 | 1.005 | 0.977 | 1.000 | 0.945 | 0.980 (0.980) | 0.977 (0.983) |
| int | `divrem` | 1,000 | 2.270 | 2.302 | **1.014** | 1.008 | 1.006 | 1.003 | 0.969 | 1.004 (1.001) | 1.002 (0.996) |
| int | `gcd` | 1,000 | 20.6 | 13.1 | 0.636 | 1.002 | 0.631 | 0.999 | 0.621 | 0.635 (0.633) | 0.638 (0.635) |
| int | `isqrt` | 1,000 | 2.015 | 2.026 | 1.005 | 0.999 | 1.005 | 1.002 | 0.975 | 1.006 (1.006) | 1.004 (1.003) |
| int | `from_dec` | 1,000 | 0.919 | 0.875 | 0.952 | 1.001 | 0.955 | 0.999 | 0.920 | 0.954 (0.954) | 0.971 (0.964) |
| int | `to_dec` | 1,000 | 5.235 | 5.226 | 0.998 | 1.000 | 1.000 | 1.001 | 0.958 | 0.997 (0.997) | 0.998 (0.999) |
| int | `conv` | 10,000 | 0.490 | 0.190 | 0.388 | 1.004 | 0.387 | 1.002 | 0.373 | 0.386 (0.387) | 0.386 (0.386) |
| int | `mul` | 10,000 | 45.0 | 44.5 | 0.988 | 0.997 | 1.002 | 1.002 | 0.962 | 0.989 (1.003) | 0.993 (1.001) |
| int | `sqr` | 10,000 | 29.2 | 28.9 | 0.988 | 1.002 | 0.998 | 1.000 | 0.950 | 0.985 (0.998) | 0.986 (0.997) |
| int | `divrem` | 10,000 | 92.2 | 92.6 | 1.004 | 1.006 | 0.999 | 0.996 | 0.955 | 0.997 (1.000) | 1.002 (1.002) |
| int | `gcd` | 10,000 | 733.6 | 557.1 | 0.759 | 1.000 | 0.759 | 0.998 | 0.719 | 0.759 (0.760) | 0.759 (0.759) |
| int | `isqrt` | 10,000 | 64.1 | 64.2 | 1.000 | 1.002 | 0.999 | 0.999 | 1.001 | 1.001 (1.002) | 1.002 (1.002) |
| int | `from_dec` | 10,000 | 64.0 | 64.9 | **1.013** | 1.005 | 1.006 | 0.998 | 1.058 | 1.007 (1.003) | **1.016** (1.008) |
| int | `to_dec` | 10,000 | 133.5 | 134.5 | 1.007 | 1.006 | 1.001 | 1.000 | 1.059 | 1.000 (1.001) | 1.003 (0.996) |
| int | `conv` | 100,000 | 5.211 | 2.092 | 0.401 | 0.999 | 0.395 | 0.987 | 0.418 | 0.403 (0.397) | 0.402 (0.394) |
| int | `mul` | 100,000 | 545.9 | 542.9 | 0.995 | 1.004 | **1.026** | 1.039 | 1.228 | 0.995 (1.017) | 1.001 (0.993) |
| int | `sqr` | 100,000 | 426.9 | 425.2 | 0.996 | 1.014 | 0.994 | 1.050 | 0.965 | 0.995 (0.969) | 1.007 (0.948) |
| int | `divrem` | 100,000 | 3,214 | 3,264 | **1.016** | 1.006 | 1.000 | 1.004 | 1.005 | **1.059** (1.007) | **1.049** (0.993) |
| int | `gcd` | 100,000 | 20,439 | 18,868 | 0.923 | 1.005 | 0.920 | 1.000 | 0.912 | 0.919 (0.915) | 0.916 (0.915) |
| int | `isqrt` | 100,000 | 2,400 | 2,363 | 0.984 | 0.998 | 1.001 | 0.997 | 1.006 | 0.986 (0.995) | 1.001 (0.999) |
| int | `from_dec` | 100,000 | 2,276 | 2,270 | 0.997 | 1.000 | 0.990 | 0.991 | 0.964 | 0.997 (0.996) | 0.993 (0.991) |
| int | `to_dec` | 100,000 | 4,106 | 4,094 | 0.997 | 0.994 | 0.997 | 0.997 | 0.962 | 1.001 (1.003) | 0.998 (1.000) |
| int | `conv` | 1,000,000 | 57.9 | 30.6 | 0.528 | 1.012 | 0.535 | 1.002 | 0.495 | 0.526 (0.533) | 0.527 (0.532) |
| int | `mul` | 1,000,000 | 5,249 | 5,470 | **1.042** | 0.973 | 0.985 | 0.875 | 0.999 | **1.059** (1.090) | **1.077** (1.037) |
| int | `sqr` | 1,000,000 | 3,919 | 3,939 | 1.005 | 0.991 | 0.952 | 0.946 | 1.001 | **1.072** (1.005) | 1.003 (0.977) |
| int | `divrem` | 1,000,000 | 52,270 | 50,597 | 0.968 | 0.995 | 0.997 | 1.024 | 0.968 | 0.993 (0.970) | 0.968 (0.964) |
| int | `gcd` | 1,000,000 | 440,232 | 430,171 | 0.977 | 1.002 | 0.950 | 0.977 | 0.920 | 0.978 (0.965) | 0.962 (0.949) |
| int | `isqrt` | 1,000,000 | 45,274 | 44,859 | 0.991 | 0.995 | **1.016** | 1.009 | 1.012 | **1.021** (0.999) | 1.004 (0.998) |
| int | `from_dec` | 1,000,000 | 28,864 | 28,660 | 0.993 | 1.000 | 1.000 | 1.018 | 1.039 | 0.963 (0.983) | **1.025** (0.987) |
| int | `to_dec` | 1,000,000 | 100,570 | 100,943 | 1.004 | 0.994 | 1.007 | 1.002 | 1.016 | 0.990 (1.001) | 0.990 (0.999) |
| kernel | `zeta_em_cold` | 3,000 | 633,321 | 632,683 | 0.999 | 0.996 | **1.011** | 1.004 | 0.995 | 1.000 (1.014) | 1.003 (0.998) |
| kernel | `zeta_em_warm` | 3,000 | 391,686 | 390,581 | 0.997 | 1.000 | 0.997 | 0.998 | 0.993 | 0.996 (0.997) | 0.997 (0.997) |
| kernel | `rad_batch` | 2,000,000 | 4,570 | 4,721 | **1.033** | 1.005 | **1.037** | 0.998 | 1.093 | **1.033** (1.035) | 0.642 (0.649) |
| kernel | `modular_thermometer` | 200,000 | 69,310 | 68,818 | 0.993 | 0.992 | 0.998 | 0.990 | 0.901 | 0.999 (1.022) | **1.012** (1.027) |
| kernel | `primes_up_to` | 100,000,000 | 32,726 | 32,035 | 0.979 | 0.999 | 0.984 | 0.999 | 0.990 | 0.980 (0.992) | 0.981 (0.992) |
| kernel | `pi_interval` | 1,000,000 | 123,880 | 124,495 | 1.005 | 1.004 | 1.005 | 1.011 | 1.021 | 0.988 (0.983) | 0.993 (0.999) |
| kernel | `certify_rec_cf` | 100,000 | 30,706 | 30,810 | 1.003 | 1.003 | 1.003 | 1.003 | 0.992 | 1.002 (1.002) | 0.913 (0.916) |
| kernel | `power_residue_batch` | 500,000 | 3,505 | 3,509 | 1.001 | 0.998 | 1.001 | 1.000 | 1.006 | 1.001 (1.001) | 1.000 (0.999) |


**What changed in the native code.** `benchmarks/code_diff.py` compares the machine code of 4.2.0 and of the candidate function by function, without addresses, displacements to data and padding, on x86_64:

| build | functions in both | same instructions | of those, at another place of their 64-byte line |
| :--- | ---: | ---: | ---: |
| library | 1,995 | 1,829 | 1,227 |
| telemetry | 1,279 | 1,193 | 370 |

The others are the gcd, the divisions, the short shifts and products and the bytes of an integer (section 4), with the functions that take or return a `Result<_, Error>`, whose error is now a word (`bin_interval`, the constants, the zeta kernel); `ln` (#504); and the parser of decimal text (#511).

## 4. The integer engine against `dashu-int`, the one of 3.0.1

`benchmarks/engine_bench` runs each operation of the integer engine and of the `Int` of 3.0.1 on `dashu-int` 0.6.3 on the same operands, from 1 to 16,384 limbs and to 10^7 decimal digits, back to back in 15 rounds. The ratio is the median of the paired ones, `dashu-int / engine`: above 1 the engine is faster.

| processor | rows | median | lowest | highest | below 0.99 | below 0.97 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| i5 | 488 | 1.88 | 0.99 | 10.47 | 0 | 0 |
| N2 | 488 | 1.60 | 0.92 | 7.89 | 6 | 2 |
| V3 | 488 | 1.67 | 0.80 | 8.50 | 5 | 5 |
| 7763 | 488 | 1.74 | 0.05 | 7.31 | 7 | 6 |
| 9V74 | 488 | 1.77 | 0.70 | 6.94 | 12 | 9 |
| 9V45 | 488 | 1.83 | 0.70 | 8.24 | 19 | 15 |
| 6975P-C | 488 | 1.92 | 0.81 | 10.80 | 9 | 7 |

The runs on V3, 9V45 and 6975P-C took the short way of the shifts up to 16 limbs, where the candidate takes it up to 8. That is the only difference between their engine and the candidate's, and it leaves their row `shl` of 16 limbs out of this section.

### 4.1 What the first run found: the gcd of a few limbs and the division by two

The reports up to 4.2.0 made this comparison on the i5 alone. On the processors of GitHub the engine of 4.2.0 took the gcd of 3 to 64 limbs, and the division of a number by one of two limbs, more slowly than `dashu-int`:

| operation | processor | engine | 2 | 3 | 4 | 5 | 8 | 16 | 32 | 64 | 128 |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `gcd` | N2 | before | 1.80 | **0.93** | **0.80** | **0.74** | **0.69** | **0.72** | **0.78** | **0.89** | 1.00 |
| `gcd` | N2 | 4.2.1 | 1.80 | 1.50 | 1.29 | 1.14 | 1.12 | 1.13 | 1.18 | 1.33 | 1.49 |
| `gcd` | 7763 | before | 1.12 | **0.71** | **0.60** | **0.57** | **0.57** | **0.60** | **0.69** | **0.82** | 1.00 |
| `gcd` | 7763 | 4.2.1 | 1.11 | 1.11 | 1.00 | **0.94** | **0.97** | 1.03 | 1.07 | 1.27 | 1.42 |
| `gcd_common` | N2 | before | **0.96** | **0.81** | **0.63** | **0.62** | **0.66** | **0.72** | **0.85** | **0.97** | 1.11 |
| `gcd_common` | N2 | 4.2.1 | 1.61 | 1.19 | 1.07 | **0.94** | 0.99 | 1.07 | 1.25 | 1.41 | 1.59 |
| `gcd_common` | 7763 | before | **0.70** | **0.73** | **0.54** | **0.55** | **0.57** | **0.63** | **0.77** | **0.93** | 1.12 |
| `gcd_common` | 7763 | 4.2.1 | 1.12 | 0.99 | 1.01 | **0.91** | **0.93** | 1.00 | 1.15 | 1.37 | 1.52 |
| `divrem` | N2 | before | **0.92** | 1.68 | 1.56 |  | 1.46 | 1.73 | 1.94 | 2.09 | 1.83 |
| `divrem` | N2 | 4.2.1 | 1.18 | 1.70 | 1.53 |  | 1.42 | 1.72 | 1.92 | 2.09 | 1.83 |
| `divrem` | 7763 | before | **0.88** | 1.26 | 1.38 |  | 1.40 | 1.65 | 1.83 | 1.89 | 1.87 |
| `divrem` | 7763 | 4.2.1 | 1.10 | 1.35 | 1.47 |  | 1.45 | 1.69 | 1.78 | 1.82 | 1.82 |
| `divrem_quarter` | 7763 | before |  |  | **0.93** |  | 1.09 | 1.24 | 1.47 | 1.53 | 1.71 |
| `divrem_quarter` | 7763 | 4.2.1 |  |  | 1.26 |  | 1.16 | 1.20 | 1.45 | 1.56 | 1.68 |

The i5 had hidden it for two reasons. Its divider is slow, which costs `dashu-int` more than the engine. And every row repeats one pair of operands, whose branches the processor learns: the gcd of four limbs reads 694 or 965 ns from one run to another on the same operands. The new rows `gcd_many`, `divrem_many` and `divrem_quarter_many` take 4,096 / n pairs of n limbs in turn:

| `gcd_many` | 1 | 2 | 3 | 4 | 5 | 6 | 8 | 16 | 32 | 64 | 128 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| i5 | 2.30 | 2.03 | 1.67 | 1.57 | 1.43 | 1.37 | 1.33 | 1.32 | 1.35 | 1.43 | 1.55 |
| N2 | 1.36 | 1.76 | 1.46 | 1.30 | 1.25 | 1.23 | 1.23 | 1.17 | 1.22 | 1.33 | 1.49 |
| V3 | 1.48 | 1.68 | 1.52 | 1.39 | 1.34 | 1.31 | 1.30 | 1.25 | 1.27 | 1.34 | 1.43 |
| 7763 | 2.51 | 2.17 | 1.49 | 1.30 | 1.28 | 1.18 | 1.12 | 1.07 | 1.11 | 1.23 | 1.37 |
| 9V74 | 2.90 | 2.15 | 1.51 | 1.34 | 1.25 | 1.20 | 1.15 | 1.07 | 1.14 | 1.25 | 1.40 |
| 9V45 | 3.50 | 2.64 | 1.56 | 1.41 | 1.29 | 1.25 | 1.20 | 1.06 | 1.04 | 1.11 | 1.25 |
| 6975P-C | 2.49 | 2.19 | 1.54 | 1.35 | 1.29 | 1.22 | 1.16 | 1.11 | 1.13 | 1.21 | 1.35 |

| `divrem_many` | 1 | 2 | 3 | 4 | 5 | 6 | 8 | 16 | 32 | 64 | 128 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| i5 | 1.54 | 1.28 | 1.42 | 1.59 | 1.59 | 1.63 | 1.51 | 1.66 | 1.88 | 1.96 | 1.91 |
| N2 | 1.57 | 1.33 | 1.38 | 1.53 | 1.51 | 1.54 | 1.44 | 1.70 | 1.85 | 2.09 | 1.82 |
| V3 | 1.81 | 1.42 | 1.52 | 1.71 | 1.54 | 1.58 | 1.45 | 1.59 | 1.82 | 2.19 | 1.95 |
| 7763 | 1.18 | 1.13 | 1.23 | 1.38 | 1.40 | 1.43 | 1.37 | 1.63 | 1.68 | 1.84 | 1.79 |
| 9V74 | 1.17 | 1.20 | 1.29 | 1.44 | 1.45 | 1.49 | 1.36 | 1.68 | 1.66 | 1.83 | 1.79 |
| 9V45 | 1.30 | 1.20 | 1.34 | 1.54 | 1.57 | 1.55 | 1.48 | 1.79 | 1.93 | 2.29 | 2.07 |
| 6975P-C | 1.01 | 1.17 | 1.29 | 1.42 | 1.45 | 1.45 | 1.45 | 1.65 | 1.71 | 2.16 | 2.02 |

| `divrem_quarter_many` | 2 | 3 | 4 | 5 | 6 | 8 | 16 | 32 | 64 | 128 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| i5 | 1.55 | 1.32 | 1.28 | 1.19 | 1.18 | 1.37 | 1.44 | 1.51 | 1.63 | 1.81 |
| N2 | 1.57 | 1.44 | 1.32 | 1.23 | 1.23 | 1.35 | 1.35 | 1.55 | 1.69 | 1.94 |
| V3 | 1.67 | 1.56 | 1.42 | 1.24 | 1.23 | 1.47 | 1.33 | 1.53 | 1.55 | 1.87 |
| 7763 | 1.18 | 1.09 | 1.14 | 1.04 | 1.05 | 1.26 | 1.27 | 1.51 | 1.63 | 1.71 |
| 9V74 | 1.17 | 1.08 | 1.21 | 1.15 | 1.15 | 1.26 | 1.26 | 1.51 | 1.64 | 1.72 |
| 9V45 | 1.32 | 1.24 | 1.21 | 1.15 | 1.16 | 1.37 | 1.50 | 1.59 | 1.71 | 2.02 |
| 6975P-C | 1.00 | 1.15 | 1.17 | 1.07 | 1.09 | 1.30 | 1.37 | 1.48 | 1.55 | 1.73 |

- **The gcd.** Each step of Lehmer's method divided values of two limbs. Two passes on their top 63 bits now take nearly every step on one limb: by the processor's division on aarch64 and on x86_64 since Ice Lake and Zen 3, where it takes 10 to 20 cycles, and by comparisons on older ones. The matrix of a step is the same, bit for bit. From 12 limbs on the kernels apply it, and numbers a few bits past two limbs end by Stein's steps.
- **The division.** A divisor of two limbs no longer goes to a buffer with a shifted copy of the numerator, and aarch64 takes its reciprocals from a table.

**The thresholds of the gcd.** Faster single steps move the sizes from which the half-gcd pays. `benchmarks/calibrate_thresholds.py --only HGCD GCD_DC`, with wider candidates, on four processors (scores against the old values, 120 and 400 limbs, 800 on aarch64; the mean of the runs):

| processor | runs | `HGCD` 160 | **192** | 256 | `GCD_DC` 512 | **640** | 800 | 1,024 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Core i5-10300H | 1 | 0.987 | 0.979 | 0.978 | 0.971 | 0.953 | 0.936 | 0.928 |
| EPYC 9V45 (Zen 5) | 3 | 0.990 | 0.988 | 0.993 | 0.996 | 0.988 | 0.997 | 1.013 |
| EPYC 9V74 (Zen 4) | 3 | 0.991 | 0.990 | 0.997 | 0.995 | 1.000 | 1.010 | 1.030 |
| Neoverse-N2 | 1 | 0.995 | 0.988 | 0.988 | 1.024 | 1.010 | 1.000 | 0.999 |

`HGCD` goes to 192 everywhere, and `GCD_DC` to 640 on x86_64, the largest value that costs no processor anything; aarch64 keeps 800. The half-gcd of the continued fractions shares `HGCD`: with 192, `certify_rec_cf` from 1,024 to 6,144 limbs takes 0.984 to 1.008 of its time with 120 on the i5, under three settings of the allocator.

### 4.2 What the second run found: the operations of a few limbs, slower since 4.1.0

The second run compared the engine with that of 4.0.0 row by row, and not only with `dashu-int`. Since 4.1.0, where the engine became a crate of its own, each checked product, square and shift of a few limbs had lost 4 to 11 ns. The reports of 4.1.0 and 4.2.0 did not see it, because their telemetry starts at 1,000 digits, some 52 limbs. Best times on the i5, in ns, of three alternated rounds:

| operation | limbs | 4.0.0 | 4.2.0 | 4.2.1 | `dashu-int` | `dashu-int` / 4.2.1 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `shl` | 1 | 9.8 | 13.9 | 7.5 | 15.0 | 2.00 |
| `shl` | 2 | 23.4 | 34.5 | 23.8 | 30.8 | 1.29 |
| `shl` | 3 | 32.2 | 40.2 | 31.7 | 34.5 | 1.09 |
| `shl` | 4 | 33.4 | 41.5 | 32.2 | 34.6 | 1.07 |
| `shl` | 8 | 33.4 | 41.4 | 35.9 | 37.3 | 1.04 |
| `shl` | 16 | 35.2 | 42.9 | 37.0 | 43.0 | 1.16 |
| `mul` | 1 | 7.3 | 11.7 | 8.9 | 18.0 | 2.02 |
| `mul` | 2 | 23.8 | 31.2 | 23.8 | 31.2 | 1.31 |
| `mul` | 3 | 51.2 | 57.9 | 51.8 | 58.9 | 1.14 |
| `mul` | 4 | 53.0 | 59.9 | 54.5 | 64.6 | 1.19 |
| `mul` | 8 | 78.2 | 85.3 | 79.5 | 105.0 | 1.32 |
| `sqr` | 1 | 5.8 | 10.3 | 7.2 | 18.4 | 2.56 |
| `sqr` | 2 | 22.8 | 30.5 | 22.5 | 31.2 | 1.39 |
| `sqr` | 3 | 49.5 | 56.5 | 49.6 | 52.5 | 1.06 |
| `sqr` | 4 | 54.6 | 61.3 | 54.7 | 57.4 | 1.05 |
| `sqr` | 8 | 76.2 | 81.2 | 75.1 | 88.8 | 1.18 |
| `divrem_many` | 1 |  | 46.5 | 31.1 | 46.9 | 1.51 |
| `divrem_many` | 2 |  | 94.2 | 81.0 | 101.5 | 1.25 |
| `divrem_quarter_many` | 2 |  | 46.6 | 31.0 | 47.2 | 1.52 |
| `div_exact` | 2 | 65.9 | 65.9 | 63.9 | 87.7 | 1.37 |

In 4.2.1 the first sixteen rows are within 2.5 ns of 4.0.0, on either side.

- **The cause is the error of the crate, of one byte.** `Result<Int, Error>` kept that byte in a word of the limbs, so the compiler copied that word in pieces, and the next read of the whole word had to wait for all of them to reach the cache. In 4.0.0 the error took whole words. `Error` now takes 64 bits, and the result moves word by word: in the library, the moves in pieces go from 1,701 in 224 functions to 534 in 116, and none is left in the products of `bin_interval`, where there were 70.
- **This reverses a conclusion of this cycle.** The engine of 4.0.0 had given its integers a tag of a whole word for this very reason. Its error could hold a text, so it took whole words too; the one that replaced it in the crate (#408) did not. #487 found the stalls on aarch64, at `mul` and `sqr` of 1,000 digits, and recommended the whole word. #515 tried it on x86_64, read 1 to 6 % more at eight points of the telemetry, and left it out (`evidence_v4.2.1_x86_64_aarch64.md`, section 8). Those losses were the placement of that build: in the official run the same eight points read 0.53 to 1.01 of the time of 4.2.0 at the best, and none is above 1.01 at both the best and the median. The highest, `divrem` of 1,000 digits, reads 1.014 (1.006 at the median), and 0.999 (1.006) in the repetition.
- **The divisions below 2^128** ran the routine of the runtime for `u128`, which `dashu-int` runs too, so they only tied with it. They now take what each processor does faster: a division of 64 bits when one is enough; by a divisor of one limb, the processor's own division since Ice Lake and Zen 3, and the products of a reciprocal from a table on older ones; on aarch64, which has no such division, the reciprocal for quotients of more than 36 bits and the routine for the shorter ones.

### 4.3 What stays below `dashu-int`

On the i5 no row of 488 is below 0.99. On the processors of GitHub 4 to 19 are:

| operation | limbs | i5 | N2 | V3 | 7763 | 9V74 | 9V45 | 6975P-C |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `shl` | 3 | 1.11 (-4 ns) | **0.97** (+0 ns) | **0.89** (+2 ns) | 1.03 (-1 ns) | 1.07 (-2 ns) | 1.02 (-0 ns) | 1.03 (-1 ns) |
| `shl` | 4 | 1.06 (-2 ns) | **0.97** (+1 ns) | **0.89** (+2 ns) | 1.06 (-2 ns) | 1.13 (-4 ns) | 1.00 (+0 ns) | 1.04 (-1 ns) |
| `shl` | 8 | 1.03 (-1 ns) | **0.97** (+0 ns) | **0.91** (+2 ns) | 1.09 (-3 ns) | 1.19 (-6 ns) | 1.27 (-6 ns) | 1.23 (-6 ns) |
| `shl` | 16 | 1.16 (-6 ns) | **0.92** (+2 ns) | – | 1.13 (-5 ns) | 1.34 (-10 ns) | – | – |
| `from_limbs` | 1,024 | 1.31 (-31 ns) | 1.13 (-20 ns) | 1.06 (-6 ns) | **0.05** (+2,572 ns) | **0.70** (+56 ns) | 1.02 (-2 ns) | 1.40 (-22 ns) |
| `from_limbs` | 4,096 | 0.99 (-14 ns) | 1.08 (-27 ns) | 1.03 (-11 ns) | **0.07** (+10,066 ns) | 1.23 (-148 ns) | **0.70** (+104 ns) | 1.04 (-32 ns) |
| `from_bytes` | 4,096 | 1.36 (-257 ns) | 1.21 (-88 ns) | 1.04 (-15 ns) | **0.94** (+48 ns) | **0.89** (+73 ns) | 1.85 (-180 ns) | 1.04 (-27 ns) |
| `div_exact` | 2 | 1.30 (-21 ns) | 1.51 (-21 ns) | 1.66 (-22 ns) | 1.08 (-5 ns) | **0.89** (+5 ns) | 1.27 (-9 ns) | 1.03 (-1 ns) |
| `gcd` | 1 | 1.08 (-6 ns) | 1.40 (-23 ns) | 1.58 (-32 ns) | 1.12 (-7 ns) | 1.02 (-1 ns) | 1.06 (-2 ns) | **0.81** (+14 ns) |
| `isqrt` | 1 | 1.19 (-4 ns) | 1.19 (-2 ns) | 1.23 (-3 ns) | 1.01 (-0 ns) | 1.09 (-1 ns) | **0.89** (+1 ns) | 1.04 (-0 ns) |
| `gcd_common` | 3 | 2.39 (-824 ns) | 1.19 (-86 ns) | 1.28 (-125 ns) | 0.99 (+4 ns) | **0.94** (+28 ns) | **0.98** (+10 ns) | 0.99 (+10 ns) |
| `gcd_common` | 4 | 2.38 (-1,157 ns) | 1.07 (-44 ns) | 1.20 (-115 ns) | 1.01 (-8 ns) | **0.96** (+26 ns) | **0.97** (+17 ns) | **0.96** (+39 ns) |
| `gcd` | 5 | 2.10 (-967 ns) | 1.14 (-90 ns) | 1.22 (-136 ns) | **0.94** (+48 ns) | **0.90** (+68 ns) | **0.90** (+60 ns) | **0.91** (+82 ns) |
| `gcd_common` | 5 | 2.21 (-1,353 ns) | **0.94** (+50 ns) | 1.05 (-42 ns) | **0.91** (+98 ns) | **0.91** (+79 ns) | **0.84** (+123 ns) | **0.86** (+176 ns) |
| `isqrt` | 5 | 1.18 (-45 ns) | 1.15 (-31 ns) | 1.18 (-31 ns) | 1.02 (-4 ns) | 1.05 (-9 ns) | 1.06 (-8 ns) | **0.96** (+7 ns) |
| `gcd` | 8 | 2.13 (-1,709 ns) | 1.12 (-129 ns) | 1.23 (-234 ns) | **0.97** (+49 ns) | **0.96** (+55 ns) | **0.94** (+75 ns) | **0.95** (+97 ns) |
| `gcd_common` | 8 | 2.00 (-1,940 ns) | 0.99 (+14 ns) | 1.09 (-109 ns) | **0.93** (+133 ns) | **0.94** (+81 ns) | **0.90** (+129 ns) | **0.90** (+191 ns) |
| `gcd` | 16 | 2.20 (-3,928 ns) | 1.13 (-301 ns) | 1.21 (-473 ns) | 1.03 (-103 ns) | **0.98** (+45 ns) | **0.96** (+82 ns) | **0.98** (+81 ns) |
| `gcd_common` | 16 | 2.12 (-4,412 ns) | 1.07 (-212 ns) | 1.13 (-353 ns) | 1.00 (+10 ns) | 0.99 (+53 ns) | **0.94** (+156 ns) | **0.97** (+121 ns) |

- **The gcd of 5 to 16 limbs on EPYC and Xeon**, and that of one limb on the Xeon: these rows repeat one pair of operands, whose branches the processor learns. With operands that change, `gcd_many` above, the engine leads at every length on every processor.
- **Shifts of 3 to 16 limbs on Neoverse**, by up to 2 ns: the engine reserves the memory of a result with `Vec::try_reserve`, so that `ceexp` raises `MemoryError` where `dashu-int` ends the process. A build that ends the process too takes 3 to 4 ns less in each product, square and shift of 3 to 16 limbs on the i5; its effect on aarch64 was not measured apart.
- **Copies of 1,024 and 4,096 limbs** (`from_limbs`, `from_bytes`): both sides call the `memcpy` of glibc on 8 and 32 KiB, which is up to 20 times slower on Zen 3 and Zen 4 for some distances between source and destination (`rep movsb`, [glibc bug 30994](https://sourceware.org/bugzilla/show_bug.cgi?id=30994)). The ratio is that of two addresses.
- **An exact division by two limbs on Zen 4**, by 3 to 5 ns, and the root of one limb on Zen 5, by 1 ns: nothing measured points to one cause.
- The table leaves out the comparisons (`cmp`) on Zen 5 and on V3, at 0.80 to 0.95: they take about 1 ns on either side, and differ by a tenth of one.

## 5. Queries of a block and `NLPReal.digits`

The block queries of B3.2: a certificate of 10,000,000 continued-fraction terms, 4.2.0 and 4.2.1 side by side, seven rounds of fresh processes. The percentiles are the medians of the rounds, and the maximum is that of all the queries.

| backend | query | block size | 4.2.0: p50 / p95 / max (ms) | 4.2.1: p50 / p95 / max (ms) | p50, 4.2.1 / 4.2.0 | p95 |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| stdlib | open reader | 50,000 | 11.7 / 12.7 / 20.5 | 11.7 / 12.2 / 38.8 | 0.996 | 0.968 |
| stdlib | one-shot | 50,000 | 13.1 / 13.6 / 22.9 | 13.1 / 13.8 / 47.4 | 0.998 | 1.016 |
| stdlib | open reader | 100,000 | 23.4 / 24.5 / 34.0 | 23.3 / 24.1 / 34.5 | 0.997 | 0.982 |
| stdlib | one-shot | 100,000 | 24.1 / 25.1 / 33.3 | 24.1 / 25.6 / 54.1 | 1.000 | 1.017 |
| rust | open reader | 50,000 | 2.8 / 2.9 / 4.4 | 2.8 / 2.9 / 4.8 | 1.002 | 0.982 |
| rust | one-shot | 50,000 | 4.3 / 4.4 / 6.2 | 4.3 / 4.3 / 7.1 | 1.003 | 0.980 |
| rust | open reader | 100,000 | 5.7 / 6.0 / 11.1 | 5.7 / 5.8 / 8.7 | 0.998 | 0.978 |
| rust | one-shot | 100,000 | 6.5 / 6.9 / 9.8 | 6.4 / 6.7 / 9.2 | 0.999 | 0.978 |

The medians are 0.996 to 1.003 of those of 4.2.0, and the 95th percentiles 0.968 to 1.017. The maxima are single pauses of the machine, on both sides.

`NLPReal.digits` takes the time of 4.2.0, with `benchmarks/bench_nlpreal_digits.py` (best times, medians in brackets; 11 rounds, 3 at 100,000 places of the elementary functions):

| expression | places | 4.2.0 | 4.2.1 | A/A | 4.1.0 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `sqrt(2) + 3^(1/3) / 7` | 10,000 | 1.3 ms (1.4 ms) | 1.4 ms (1.4 ms) | 1.007 | 2.3 ms |
| `sqrt(2) + 3^(1/3) / 7` | 30,000 | 6.7 ms (6.7 ms) | 6.7 ms (6.7 ms) | 1.000 | 11.2 ms |
| `sqrt(2) + 3^(1/3) / 7` | 100,000 | 35.1 ms (37.2 ms) | 34.7 ms (37.0 ms) | 0.977 | 63.2 ms |
| `(sqrt(2) sqrt(3) - 1/3)^3 / 5^(1/5)` | 10,000 | 2.3 ms (2.4 ms) | 2.4 ms (2.4 ms) | 1.001 | 3.9 ms |
| `(sqrt(2) sqrt(3) - 1/3)^3 / 5^(1/5)` | 30,000 | 12.3 ms (12.6 ms) | 12.2 ms (12.5 ms) | 0.985 | 20.8 ms |
| `(sqrt(2) sqrt(3) - 1/3)^3 / 5^(1/5)` | 100,000 | 53.8 ms (56.1 ms) | 54.3 ms (56.3 ms) | 1.008 | 97.3 ms |
| `pi e - ln2` | 10,000 | 13.4 ms (13.8 ms) | 13.2 ms (13.5 ms) | 0.995 | 13.6 ms |
| `pi e - ln2` | 30,000 | 71.2 ms (74.3 ms) | 70.8 ms (73.6 ms) | 1.003 | 72.6 ms |
| `pi e - ln2` | 100,000 | 353.1 ms (361.1 ms) | 339.6 ms (363.7 ms) | 1.010 | 348.9 ms |
| `exp(sin(1/3)) atan(7/5)` | 10,000 | 118.7 ms (119.6 ms) | 118.5 ms (118.9 ms) | 1.003 |  |
| `exp(sin(1/3)) atan(7/5)` | 30,000 | 1.431 s (1.442 s) | 1.426 s (1.437 s) | 0.998 |  |
| `exp(sin(1/3)) atan(7/5)` | 100,000 | 20.021 s (20.242 s) | 19.840 s (20.009 s) | 0.982 |  |

## 6. The two alerts of the audit

**The radicals with `ceexp-core` (1.048 in 31 rounds on the prototype).** That figure is of the prototype of the audit, which left the code of this path as it was. The candidate changes it: since #515 `rad_sequence` hands the values of each block over with `yield from`, and the call runs 2,701,357 Python instructions instead of 3,601,343 (`benchmarks/python_work.py`). In 31 rounds against 4.2.0, with `ceexp-core` alone and with both backends, it takes 0.950 and 0.951 of the time at the best and 0.953 and 0.949 at the median (A/A 0.992 to 1.005); with the default allocator settings of glibc, 0.954 and 0.952, and 0.952 and 0.945. With the native library of 4.2.0 the figures are the same, 0.947 to 0.958: the gain is of the Python side.

**The peak of the expansions with both backends (34.99 → 37.82 MiB on the prototype).** It is the state of the allocator, not memory of the call. The call takes the same path in 4.2.0 and in 4.2.1, 5,901 and 5,907 Python instructions. Under the defaults of glibc its peak has two levels, some 3 MiB apart, and what the process freed before the call decides between them: freeing one block of 128 KiB or more raises the size from which glibc asks the kernel for each block (its `mmap` threshold). Here the processes differ only in one block of `k` bytes, allocated and freed after the imports. Peaks in MiB, medians of five processes:

| block freed before | 4.1.0 | 4.2.0 | 4.2.1 | 4.2.0, fixed threshold | 4.2.1, fixed threshold |
| ---: | ---: | ---: | ---: | ---: | ---: |
| none | 35.0 | 35.5 | 38.4 | 34.4 | 34.5 |
| 64 KiB | 35.0 | 35.5 | 38.2 | 34.3 | 34.5 |
| 128 KiB | 35.1 | 38.2 | 37.7 | 34.3 | 34.6 |
| 1 MiB | 35.1 | 38.1 | 38.4 | 34.4 | 34.5 |
| 4 MiB | 38.7 | 38.8 | 38.7 | 34.1 | 34.5 |

The same call reads 2.9 MiB more than in 4.2.0 after one history and 0.5 MiB less after another. The levels are not even fixed for one build: the day before, in the same test, that of 4.2.0 read 38.0 MiB with no block, where it reads 35.5 here. With the threshold fixed, as in every comparison of this report, the difference is 0.1 to 0.4 MiB. With `ceexp-core` alone, 4.1.0 reads 29.7 or 32.2 MiB after the same histories, 4.2.0 between 32.3 and 32.6 and 4.2.1 between 32.8 and 33.0; with the threshold fixed, 28.8 or 28.9 for 4.2.0 and 29.0 or 29.1 for 4.2.1.

## 7. Modest machines

**Address space.** Each public call under its four configurations, in a fresh process with one thread and `RLIMIT_AS` set after the imports, which map 42 MiB by themselves:

| version | 64 MiB | 96 MiB |
| :--- | ---: | ---: |
| 4.1.0 | 60 of 64 | 64 of 64 |
| 4.2.0 | 60 of 64 | 64 of 64 |
| 4.2.1 | 62 of 64 | 64 of 64 |

At 64 MiB the modular thermometer now fits in pure Python and with `gmpy2`, because its sum no longer keeps a fraction for each term (#512). `primes` with `gmpy2`, alone or with `ceexp-core`, does not fit in any version: its result is a list of 664,579 integers. A call that does not fit raises `MemoryError`; none ends the process.

**Memory charged to a control group**, as in the report of 4.2.0: `MemoryMax` without swap, one CPU, one thread.

| version | 40 MiB | 56 MiB | 128 MiB |
| :--- | ---: | ---: | ---: |
| 4.1.0 | 61 of 64 | 62 of 64 | 64 of 64 |
| 4.2.0 | 61 of 64 | 62 of 64 | 64 of 64 |
| 4.2.1 | 63 of 64 | 64 of 64 | 64 of 64 |

The thermometer needs 40.7 MiB less, and now runs in 40 MiB. The other calls are charged 0.13 MiB more at the median. The largest rise is that of the expansions with `ceexp-core`, 1.8 MiB, and belongs to the allocator (section 6). Every call returned one digest under all the limits.

## 8. Linux aarch64 and other x86_64 processors

The workflow `Release A/B on aarch64` ran the whole comparison on three processors of GitHub on 29 December, 11 rounds each: Neoverse-N2 (run 52540242808), EPYC 9V74 twice (52540248000 and 52540259159) and EPYC 7763 (52540253661). The telemetry ran with its controls on these and on three more: Neoverse-V3, EPYC 9V45 and Xeon 6975P-C (section 8.1). In each run every version returned the same digest for each call and the same fingerprint for each point; the workflow fails otherwise. In a pair `a; b`, `b` is the largest rise in MiB.

| | Neoverse-N2 (aarch64) | EPYC 9V74 (Zen 4) | EPYC 9V74, again | EPYC 7763 (Zen 3) |
| :--- | ---: | ---: | ---: | ---: |
| A/A of the calls, best | 0.977 to 1.014 | 0.971 to 1.012 | 0.984 to 1.027 | 0.980 to 1.023 |
| calls at or below 1.01 of 4.2.0 at the best | 59 of 64 | 62 of 64 | 60 of 64 | 62 of 64 |
| calls above 1.01 at both the best and the median: of 4.2.0 | 2 | 0 | 1 | 0 |
| of 4.1.0 | 2 | 1 | 2 | 3 |
| of 4.0.0 | 4 | 0 | 0 | 1 |
| of 3.0.1 | 1 | 0 | 0 | 2 |
| peaks against 4.2.0, median of the cells | 1.003; 0.5 | 1.002; 0.3 | 1.003; 0.3 | 1.003; 0.2 |
| peaks against 3.0.1, median of the cells | 1.018; 2.2 | 1.019; 2.3 | 1.016; 2.2 | 1.016; 2.3 |
| points of the telemetry at or below 1.01 of 4.2.0 at the best | 40 of 40 | 40 of 40 | 40 of 40 | 35 of 40 |
| points above 1.01 at both | 0 | 0 | 0 | 4 |

**The gains are those of the laptop.** Against 4.2.0, on all three: `padding` takes 0.39 to 0.44 of the time and `concatenation` 0.48 to 0.53 without `ceexp-core`, `pi` 0.69 to 0.70 without it, `radical_embedding` 0.88 to 0.93 with it, `algebraic` 0.94 to 0.96 on every backend but pure Python, where it takes 0.98 to 0.99, `radicals` with `ceexp-core` 0.94 to 0.97, and the thermometer in pure Python and with gmpy2 0.95 to 0.96. On the six processors of the telemetry, in thirteen runs, the gcd of the telemetry takes 0.62 to 0.81, 0.66 to 0.87, 0.86 to 0.91 and 0.95 to 0.96 at 1,000, 10,000, 100,000 and 1,000,000 digits, and the bytes of an integer (`conv`) 0.26 to 0.58.

**The calls above 4.2.0 at both** are `padding` with `ceexp-core` on Neoverse-N2, 1.020 and 1.020, and with both backends, 1.030 and 1.013; and `primes` with gmpy2 in one of the two runs on 9V74, 1.012 and 1.011. Section 8.2 repeats them with the controls.

**The calls above 4.1.0, 4.0.0 or 3.0.1 at both** are `digits`, `primes`, `z_inv_b_primes`, `padding`, `concatenation` and the thermometer, by 1.2 to 3.6 % at the best, each on one or two processors. `iter_z_inv_b_primes` and `copeland_erdos_digits` are, function by function, the source of 3.0.1. The Python stream of the primes last changed in 4.2.0 (#430): it doubles its window from 512 integers up to the full segment, which adds eight segments to a sweep of `10^7`. The other three are the subject of section 8.2.

### 8.1 The points of the telemetry above 1.01: where the code lies

The controls build both versions with every function and every loop at the start of a line of 64 bytes (`-C llvm-args=-align-all-functions=6 -C llvm-args=-align-loops=64`) and compare them again. Nine runs on six processors: Neoverse-N2 (52545811889) and V3 (52540263394), EPYC 7763 (52545789317), 9V74 (52545801420) and 9V45 (52545796203 and 52545806817), and Xeon 6975P-C (52540268447, 52540274298 and 52540279470). Six of them have no point above 1.01 at both the best and the median. The points of the other three, best and, in brackets, median, over 4.2.0:

| processor | point | A/A | 4.2.1 | both aligned |
| :--- | :--- | ---: | ---: | ---: |
| Intel Xeon 6975P-C | `primes_up_to` 100,000,000 | 0.984 (1.002) | 1.015 (1.015) | 1.000 (0.991) |
| EPYC 7763 | `divrem` 1,000 | 1.000 (1.002) | 1.037 (1.038) | 0.995 (0.993) |
| EPYC 7763 | `isqrt` 1,000 | 0.999 (1.003) | 1.011 (1.015) | 1.001 (1.000) |
| EPYC 7763 | `isqrt` 10,000 | 1.001 (0.999) | 1.013 (1.012) | 0.995 (0.994) |
| EPYC 7763 | `zeta_em_cold` 3,000 | 0.999 (1.001) | 1.020 (1.021) | 0.999 (0.999) |
| EPYC 7763 | `zeta_em_warm` 3,000 | 0.999 (0.999) | 1.017 (1.016) | 0.999 (0.999) |
| EPYC 9V45 | `mul` 100,000 | 1.002 (0.999) | 1.017 (1.032) | 1.006 (1.003) |
| EPYC 9V45 | `sqr` 100,000 | 0.999 (1.007) | 1.017 (1.021) | 0.996 (1.006) |
| EPYC 9V45 | `mul` 1,000,000 | 1.002 (1.006) | 1.011 (1.015) | 0.992 (0.985) |
| EPYC 9V45 | `sqr` 1,000,000 | 1.010 (1.006) | 1.021 (1.018) | 0.977 (0.997) |

With both aligned nothing is left above 1.01 at both, in any of the nine. Shipping the aligned build is no gain: on the six processors its telemetry takes 0.998 to 1.002 of the time of the plain one (geometric mean). It stays a control.

### 8.2 The calls: the same with Python

The calls above 1.01 at both in some run were repeated in runs of their own, 21 rounds each, with the controls of section 1 and both libraries aligned as in section 8.1. Best and, in brackets, median.

**`padding` with `ceexp-core` on Neoverse-N2**, over 4.2.0, in two runs (52591270803 and 52591289380):

| `padding` | A/A | 4.2.1 | 4.2.0 on the library of 4.2.1 | 4.2.1 on that of 4.2.0 | both libraries aligned |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `ceexp-core` | 0.996 (1.000) | 1.028 (1.013) | 1.027 (1.012) | 0.994 (1.002) | 1.008 (1.002) |
| `ceexp-core`, again | 0.996 (1.001) | 1.000 (1.013) | 1.010 (1.012) | 1.000 (1.001) | 1.006 (1.001) |
| both backends | 0.978 (0.998) | 1.015 (1.011) | 1.007 (1.012) | 0.990 (1.000) | 0.996 (0.998) |
| both backends, again | 1.053 (0.998) | 1.062 (1.015) | 1.068 (1.012) | 1.058 (1.003) | 0.954 (0.995) |

The median is the steadier figure there, with the A/A within 0.998 and 1.001. By it 4.2.1 takes 1.1 to 1.5 % more, which goes with its library under either Python and is gone with both libraries aligned. The function that writes the digits, `padded`, has the same 625 instructions in both builds for aarch64 (compiled on the laptop), at byte 0 of its line in 4.2.0 and at byte 52 in 4.2.1. `concatenation`, whose kernel has not changed either, behaves alike in these two runs: 1.008 to 1.015 at the median, and 0.997 to 1.005 aligned.

**`primes` and the thermometer**, over 4.2.0, on EPYC 9V74 again (run 52591328784) and on Xeon 8573C (52591314726):

- `primes` with gmpy2, above at both in one of the two complete runs on that processor, takes 1.004 (1.008) on it now, with an A/A of 0.996 (1.004), and 0.999 (1.003) on Xeon. None of its four configurations is above at both on either.
- The thermometer with `ceexp-core` reads 1.020 (1.011) on EPYC 9V74, with an A/A of 1.009 (1.003), and 1.014 (1.015) with both libraries aligned; the two complete runs on the same processor read 0.980 (1.030) and 0.996 (0.983). The call shares its work among the threads of the pool. On one CPU of the laptop, where there is nothing to share, it takes 0.997 (0.995) of the time of 4.2.0, and 0.997 (1.000) with both backends. On Xeon it reads 1.005 (0.976).

**Against 4.1.0**, on Xeon 8573C (run 52545692498), EPYC 9V45 (52545697239) and Xeon 6975P-C (52545685709 and 52545701875):

- `padding` with `ceexp-core` takes 1.031 (1.029) of the time of 4.1.0 on Xeon 8573C, and 1.020 (1.030) with both backends, with an A/A of 0.996 (0.993) and 0.999 (0.994). With both libraries aligned it takes 1.001 (1.002) and 1.000 (1.000). `concatenation` gains by the same effect: 0.968 (0.964) and 0.972 (0.966) there, and 1.000 (0.999) and 0.998 (1.003) aligned.
- On EPYC 9V45 neither is above at both. On Xeon 6975P-C `padding` with `ceexp-core` is, in one of the two runs, 1.014 (1.028) with an A/A of 1.004 (1.012), and not when aligned, 1.021 (1.009).
- `digits` in pure Python, which has no library to align, takes 1.013 to 1.015 (1.014 to 1.016) on Xeon 6975P-C, and 1.006 (1.004) on the laptop: its functions are those of 3.0.1.
- In the complete runs, the thermometer with both backends is above 4.1.0 at both on Neoverse-N2, 1.013 (1.024), and in one of the two on EPYC 9V74, 1.015 (1.011), as on the laptop (section 2.2). 4.2.0 against itself reads 1.007 (1.022) in the first of these runs, and 0.985 (0.985) and 1.018 (1.011) in the two on 9V74. The 38 rounds more on the laptop find no difference.
- `primes` without `ceexp-core` takes 0.998 to 1.005 of the time of 4.1.0 at the best on the laptop and on Xeon, and more on EPYC: 1.012 to 1.036 where it is above at both on 9V74 and 7763, and 1.018 and 1.032 on 9V45, where 4.1.0 against itself reads 1.014 (1.013). Its sieve has not changed since 4.2.0, which lets the segments grow from 512 integers (#430): eight segments more in this sweep, for a much earlier first prime.

## 9. Reproduce

**Interpreter.** Python 3.12 with gmpy2 and without `ceexp-core` installed: each version's package is given as a folder.

**Builds.** From `rust/` of a `git archive` of each commit. The package is `ceexp_py/python/ceexp_core/` with `target/release/lib_native.so` copied into it as `_native.abi3.so`; then `python -m compileall -q src ceexp_core`. The example came with 4.0.0.

```bash
cargo build --release --locked -p ceexp_core --example telemetry
cargo build --release --locked -p ceexp_py --features pyo3/extension-module
```

**Public calls.** All the versions share the rounds, and `read` prints the table of any two of them. On one CPU, with `RAYON_NUM_THREADS=1 taskset -c 3` in front.

```bash
MALLOC_MMAP_THRESHOLD_=131072 python3 benchmarks/ab_release.py run --base 4.2.0 --base-src /path/4.2.0/src \
    --base-native /path/core-4.2.0 --also 4.1.0=/path/4.1.0/src:/path/core-4.1.0 \
    --also 4.0.0=/path/4.0.0/src:/path/core-4.0.0 --also 3.0.1=/path/3.0.1/src:/path/core-3.0.1 \
    --src /path/4.2.1/src --native /path/core-4.2.1 --label 4.2.1 --rounds 11 --max-foreign 0.08 --json /tmp/release.json
python3 benchmarks/ab_release.py read /tmp/release.json --base 3.0.1 --label 4.2.1
```

**Telemetry.**

```bash
python3 benchmarks/ab_telemetry.py --build 4.2.0=/path/telemetry-4.2.0 --build 4.1.0=/path/telemetry-4.1.0 \
    --build 4.2.1=/path/telemetry-4.2.1 --rounds 11 --max-foreign 0.08 --out /tmp/telemetry
```

**An apparent regression.** Repeat its calls with the controls of the layout, count their work in Python, and compare the machine code:

```bash
MALLOC_MMAP_THRESHOLD_=131072 python3 benchmarks/ab_release.py run ... --only algebraic concatenation --rounds 21 --cross --pad 450 --pad 900
python3 benchmarks/python_work.py --tree 4.2.0=/path/4.2.0/src:/path/core-4.2.0 --tree 4.2.1=/path/4.2.1/src:/path/core-4.2.1 --only algebraic
python3 benchmarks/code_diff.py /path/telemetry-4.2.0 /path/telemetry-4.2.1 --labels 4.2.0 4.2.1 --show '^ceexp_core::operators::rad'
```

The other process of section 2.2 is a copy of `benchmarks/bench_release.py` whose `CHILD` imports only `generators` from `ceexp`.

**dashu-int.** `cargo run --release --locked > table.md` in `benchmarks/engine_bench`, whose build needs the network once.

**GitHub runners.** The workflow `Release A/B on aarch64` does all of the above on demand, and also on x86_64:

```bash
gh workflow run release-aarch64.yml -f bases="v4.2.0 v4.1.0 v4.0.0 v3.0.1" -f runner=ubuntu-24.04-arm
gh workflow run release-aarch64.yml -f bases=v4.2.0 -f runner=ubuntu-24.04-arm -f parts=calls -f only="algebraic concatenation" \
    -f controls=true -f rounds=21
```

## 10. Left for later

- **The rows still below `dashu-int`** (section 4.3): shifts of 3 to 16 limbs on Neoverse, by up to 2 ns, and an exact division by two limbs on Zen 4, by 3 to 5 ns.
- **`NTT_MAT2` on aarch64**: 256 instead of 512 would take 3 % less there (`benchmarks/results/calibration_ntt_mat2_x86_64.md`); it stays at 512 on every architecture until it is decided.
- **The checked allocation of short results.** A result of 3 to 16 limbs reserves its memory with `Vec::try_reserve`, so that `ceexp` raises `MemoryError` where `dashu-int` ends the process. It takes the general path that grows a vector: 3 to 4 ns more than a direct call to the allocator on the i5. `Vec::try_with_capacity` is not stable in Rust, and the same call in unsafe code is outside what ADR-0015 allows, which is the assembly and SIMD.
- **For 4.3.0**, since they add functions or change defaults: reading buffers in the bridge, `certify_batch` choosing by the size of each task, the scratch of the half-gcd, a kernel for the decimal text and the deferred load of the package.
