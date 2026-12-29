# Evidence before touching thresholds (4.2.1)

Ticket V421-5.1 (#515) asks what the engine does on the public calls before anybody moves a threshold or a compiler option: which algorithm each product and square takes (audit S18), where greatest common divisors repeat above the kernels and what deferring them gains (S17), what a list, an `array` and a view cost at the bridge (S20), and what processes and threads cost in time, memory and waiting (S21), on x86_64 and aarch64. It also settles the alignment options of the wheels, from the report of #487, and the points where 4.1.0 is slower than 4.0.0 on aarch64.

A threshold or an option changes only if it wins on both architectures with no case more than 1 % slower. The scalar mirror stays (S19).

> **Two answers changed after this report, in the release run (V421-6.1, #517).** The gcd has another algorithm for the steps of Lehmer's method, and its two thresholds moved with it: `HGCD` from 120 to 192 limbs, and `GCD_DC` from 400 to 640 on x86_64. And the error of `ceexp-bigint` takes a whole word, against the end of section 8. Sections 4.1 and 4.2 of `release_4.2.1_vs_4.2.0.md` say why. The tables below stay as they were measured.

## Outcome

| Question | Answer |
| :--- | :--- |
| Thresholds | **None changes.** On both architectures every value is within 1 % of its best candidate, but for `NTT_MAT2`: 256 instead of 512 is 3 % faster on aarch64, and on x86_64 it gains 1 % at most and loses more than that at 1,024 limbs (section 3). |
| Alignment of the wheels | **The default stays.** On the code of this version, functions and loops on 64-byte boundaries gain up to 2 % at some points of aarch64 and lose 1.5 % at another. The 6 % that #487 measured was the placement of that build (section 7). |
| 4.1.0 against 4.0.0 on aarch64 | **Explained.** The extra time of `mul` and `sqr` at 1,000 digits and of `pi_interval` is stalls on the copies of a one-byte error. An error of one word takes back part of it, but costs more than 1 % at other points of x86_64. `from_dec` is solved since #486 (section 8). |
| gcds of rationals | **Reduced once at the end** in six functions. On long inputs without `ceexp-core` five of them take a half to a fiftieth of the time (section 4). |
| Arrays and views | **They reach the kernels**, as lists of their elements (section 5). |
| Decimal text | **Left for 4.3.0.** Without `gmpy2`, Python reads the digits of a certificate even with `ceexp-core`: 27 to 47 % of the time at 100,000 digits (section 5). |
| Processes and threads | **No change.** A pool of processes pays from certificates of tens of thousands of digits, and threads inside each process add nothing (section 6). |
| Memory of the process | **No change here.** Blocks that glibc returns to the kernel and asks for again cost some calls 5 to 9 % and the continued fractions 4 to 14 % (section 6). Asking for fewer blocks is left for 4.3.0. |

One threshold wins on aarch64 alone with no size slower: `NTT_MAT2` at 256. By the rule of the ticket it does not enter 4.2.1. It could be set for that architecture alone, as `KARATSUBA_MUL` and `GCD_DC` are since 4.0.0; that is the author's decision, with the figures of section 3.

## 1. Method

- **Trees.** The code of 4.2.1 at `f8aa56a` (#540) and the commits of this ticket on top of it. rustc and cargo 1.100.0, the `release` profile of the workspace, offline.
- **x86_64.** Intel Core i5-10300H (4 cores, 8 threads), Linux 7.0, glibc 2.39, CPython 3.12.3, at rest.
- **aarch64.** The `ubuntu-24.04-arm` runners of GitHub, 4 CPUs, Linux 7.0, CPython 3.12.16. Their pool mixes two processors: the first run had five Neoverse-N2 and one Neoverse-V3 for the measurements and twelve Neoverse-N2 for the calibration, and the second four Neoverse-N2 and four Neoverse-V3. Every comparison runs inside one job, on one machine.
- **Times.** Protocol A5.2 unless a table says otherwise: 11 alternated rounds of fresh processes in a new random order, the baseline twice in each round (A/A), the best over the rounds; trees of equal path length, compiled with `compileall`. Every comparison checks one digest of the results.
- **Counters.** A build of the engine with a counter of cycles around each product, square, shared transform and gcd, by method and size, for the calling thread (`RAYON_NUM_THREADS=1`). It is not part of the tree. The time of the counters themselves, measured in each run, is taken off.

## 2. Which algorithm each product takes (S18)

Ten of the 16 public calls of `benchmarks/bench_release.py` (digits, primes, semiprimes, records, the primes of Z[1/b], radicals, concatenation, padding, radical embedding, patterns) make no product of three limbs or more, and no gcd in the engine. The other six, and π at a million digits, on one thread, on the i5-10300H and on a Neoverse-N2:

| Call | Time, x86_64 | In outermost products | Main methods, share of the call | Time, aarch64 | In outermost products | Main methods |
| :--- | ---: | ---: | :--- | ---: | ---: | :--- |
| expansions | 141.8 ms | 45.9 % | unbalanced by blocks 32.4, Toom-3 6.8, shared transforms 2.1 | 129.6 ms | 56.2 % | blocks 41.0, Toom-3 5.8, transforms 2.2, shared transforms 2.2 |
| π, 100,000 digits | 47.8 ms | 82.5 % | Toom-3 65.4, blocks 7.3, Karatsuba 5.0 | 52.6 ms | 84.7 % | Toom-3 50.5, transforms 16.9, blocks 7.5, Karatsuba 5.1 |
| logarithms | 5.9 ms | 56.2 % | Toom-3 44.0, blocks 8.0 | 6.0 ms | 64.1 % | Toom-3 50.6, blocks 9.1 |
| ζ | 28.9 ms | 18.3 % | Karatsuba 13.4, schoolbook 2.9 | 30.1 ms | 21.1 % | Karatsuba 16.1, schoolbook 2.4 |
| algebraic numbers | 7.1 ms | 31.8 % | blocks 15.3, squares by Karatsuba 6.5 | 6.6 ms | 38.4 % | blocks 20.4, squares by Karatsuba 7.5 |
| thermometer | 118.9 ms | 74.7 % | sums of fractions by transforms 35.1, Toom-3 33.5 | 118.4 ms | 77.6 % | sums by transforms 39.2, Toom-3 31.3 |
| π, 1,000,000 digits | 1,158 ms | 91.6 % | transforms 52.5, Toom-3 23.5 | 1,038 ms | 91.8 % | transforms 51.6, Toom-3 24.6 |

A threshold decides only the products near it. The next table gives the share of each call in products, at any depth, whose method would change if the threshold moved down, or up, by a quarter to a half of its value; the last column, the products by Toom-3 or by transforms whose factors have 2,050 to 32,768 limbs together, the range of the crossings between the two:

| Call | `KARATSUBA_MUL` | `TOOM3_MUL` | `KARATSUBA_SQR` | `TOOM3_SQR` | Transforms |
| :--- | ---: | ---: | ---: | ---: | ---: |
| expansions, x86_64 | 20.2 / 7.1 % | 12.0 / 11.6 % | under 0.1 % | under 0.1 % | 16.3 % |
| expansions, aarch64 | 11.6 / 23.9 % | 15.6 / 14.6 % | under 0.1 % | under 0.1 % | 17.6 % |
| π, 100,000 digits, x86_64 | 26.4 / 22.9 % | 15.4 / 22.5 % | 1.2 / 1.5 % | 0.7 / 0.6 % | 65.5 % |
| π, 100,000 digits, aarch64 | 15.0 / 27.0 % | 17.0 / 18.4 % | 1.0 / 1.5 % | 0.7 / 0.6 % | 49.9 % |
| logarithms, x86_64 | 35.0 / 1.6 % | 2.6 / 42.2 % | 0.2 / 0.0 % | 0.2 / 0 % | 0 % |
| logarithms, aarch64 | 8.0 / 40.6 % | 2.8 / 48.9 % | 0.2 / 0.0 % | 0.2 / 0 % | 0 % |
| ζ, x86_64 | 9.4 / 2.0 % | 1.1 / 0 % | 0.4 / 0.0 % | 0 / 0 % | 0 % |
| ζ, aarch64 | 3.5 / 11.5 % | 1.3 / 0 % | 0.4 / 0.0 % | 0 / 0 % | 0 % |
| algebraic numbers, x86_64 | 13.5 / 2.1 % | 0 / 17.2 % | 5.5 / 0 % | 5.9 / 0 % | 0 % |
| algebraic numbers, aarch64 | 6.3 / 17.3 % | 0 / 21.5 % | 6.6 / 0 % | 6.9 / 0 % | 0 % |
| thermometer, x86_64 | 15.1 / 6.3 % | 6.6 / 13.2 % | 0 / 0 % | 0 / 0 % | 21.2 % |
| thermometer, aarch64 | 7.2 / 12.9 % | 6.1 / 15.0 % | 0 / 0 % | 0 / 0 % | 13.1 % |
| π, 1,000,000 digits, x86_64 | 12.5 / 5.0 % | 5.6 / 12.1 % | 0.1 / 0.2 % | 0.1 / 0.1 % | 47.7 % |
| π, 1,000,000 digits, aarch64 | 7.6 / 9.4 % | 6.4 / 12.8 % | 0.1 / 0.1 % | 0.0 / 0.1 % | 45.5 % |

On the Neoverse-V3 every share is within 5 points of that of the N2. The neighbours of a threshold score within 1 or 2 % of it (section 3), so moving one is worth a few tenths of a percent of a public call. The largest share on x86_64, 42 % of the logarithms, lies in products of 128 to 192 limbs, where the candidates of `TOOM3_MUL` from 96 to 192 score within 1.1 % of one another: 0.5 % of the call.

## 3. The thresholds, measured again

`benchmarks/calibrate_thresholds.py` compared its candidates with values that were not the engine's: 32 instead of 24 for `KARATSUBA_MUL` and 400 instead of 800 for `GCD_DC` on aarch64, and 64 instead of 4 for `RAD_SIEVE_MIN` on both. It now knows the defaults of each architecture, and `tests/test_calibration_defaults.py` reads them from the Rust sources.

Both architectures again: three rounds on the i5-10300H, and five on twelve aarch64 jobs, four for each group of thresholds, all on Neoverse-N2. A score is the geometric mean, over the sizes that a threshold affects, of the time with the candidate over the time with the current value, and a value changes only for one more than 1 % faster. The range is that of the four jobs:

| Threshold | x86_64 | Its neighbours | Best | aarch64 | Its neighbours | Best |
| :--- | ---: | :--- | :--- | ---: | :--- | :--- |
| `DIV_DC` | 48 | 32: 1.004, 40: 1.001, 64: 1.008, 80: 1.027 | 48: 1.000 | 48 | 32: 1.005, 40: 1.001 to 1.002, 64: 1.006, 80: 1.023 to 1.024 | 48: 1.000 |
| `BDIV_DC` | 320 | 192: 1.030, 256: 1.009, 384: 1.009, 512: 1.021 | 320: 1.000 | 320 | 192: 1.038, 256: 1.016, 384: 0.996 to 0.997, 512: 1.000 | 384: 0.996 to 0.997 |
| `HGCD` | 120 | 64: 1.005, 96: 0.998, 160: 1.013, 192: 1.019 | 96: 0.998 | 120 | 64: 1.007 to 1.008, 96: 1.000 to 1.001, 160: 0.998 to 0.999, 192: 1.002 to 1.003 | 160: 0.998 to 0.999 |
| `GCD_DC` | 400 | 256: 1.035, 320: 1.017, 512: 0.991, 640: 0.994 | 512: 0.991 | 800 | 512: 1.008 to 1.010, 640: 1.000 to 1.003 | 800: 1.000 |
| `KARATSUBA_MUL` | 32 | 24: 1.014, 28: 1.008, 40: 1.007, 48: 1.034 | 32: 1.000 | 24 | 16: 1.051, 20: 1.019 to 1.020, 28: 1.007, 32: 1.014 to 1.015 | 24: 1.000 |
| `KARATSUBA_SQR` | 48 | 32: 1.055, 40: 1.011, 56: 1.001, 64: 1.006 | 48: 1.000 | 48 | 32: 1.012, 40: 0.997 to 0.998, 56: 1.008, 64: 1.022 to 1.023 | 40: 0.997 to 0.998 |
| `TOOM3_MUL` | 128 | 96: 0.990, 112: 0.996, 160: 0.998, 192: 1.001 | 96: 0.990 | 128 | 96: 1.000 to 1.001, 112: 0.998 to 0.999, 160: 0.995, 192: 1.002 | 160: 0.995 |
| `TOOM3_SQR` | 160 | 112: 1.005, 128: 0.999, 192: 1.005, 224: 1.005 | 128: 0.999 | 160 | 112: 1.004 to 1.005, 128: 1.001, 192: 1.011 to 1.012, 224: 1.013 | 160: 1.000 |
| `NTT_MAT2` | 512 | 256: 0.983, 384: 0.994, 768: 1.003, 1024: 1.015 | 256: 0.983 | 512 | 256: 0.973 to 0.985, 384: 0.988 to 1.002, 768: 1.006 to 1.019, 1024: 1.030 to 1.040 | 192: 0.958 to 0.974 |

- **Every threshold keeps its value.** Eight of the nine are within 1 % of their best candidate on both architectures. The ninth, `NTT_MAT2`, is the length from which the half-gcd of the continued fractions shares the transforms of a matrix among its vectors. Its 512 comes from the i5-10300H, and it had never been measured on aarch64. It was measured again size by size: on x86_64 with 11 rounds and a control, 5 above 12,288 limbs, and on aarch64 with 7 in the second run. Time with 256 over time with 512:

  | Limbs | x86_64, 11 rounds | A/A | x86_64, heap held | A/A | Neoverse-N2, 4 jobs | Neoverse-V3, 4 jobs |
  | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | 512 | 1.001 | 0.999 | 1.003 | 1.003 | 0.999 (0.997 to 1.003) | 1.000 (0.999 to 1.001) |
  | 768 | 0.998 | 1.000 | 1.004 | 0.999 | 1.000 (0.995 to 1.004) | 1.000 (0.999 to 1.002) |
  | 1,024 | 1.046 | 1.000 | 1.011 | 1.002 | 0.953 (0.907 to 1.000) | 0.968 (0.922 to 0.984) |
  | 1,280 | 1.014 | 1.002 | 0.993 | 1.000 |  |  |
  | 1,536 | 0.998 | 0.994 | 0.986 | 1.007 | 0.978 (0.973 to 0.981) | 0.965 (0.963 to 0.968) |
  | 1,792 | 0.989 | 0.997 | 0.984 | 1.003 |  |  |
  | 2,048 | 0.996 | 0.960 | 0.995 | 0.997 | 0.981 (0.967 to 0.997) | 0.964 (0.958 to 0.967) |
  | 2,560 | 0.990 | 0.992 | 0.992 | 1.007 |  |  |
  | 3,072 | 1.007 | 1.000 | 1.007 | 1.007 | 0.987 (0.984 to 0.988) | 0.980 (0.979 to 0.980) |
  | 4,096 | 0.979 | 1.003 | 0.987 | 0.999 | 0.954 (0.951 to 0.957) | 0.943 (0.942 to 0.945) |
  | 5,190 | 0.967 | 1.003 | 0.977 | 1.011 |  |  |
  | 6,144 | 0.965 | 0.994 | 0.971 | 0.999 | 0.969 (0.953 to 0.988) | 0.950 (0.936 to 0.971) |
  | 8,192 | 0.991 | 0.989 | 0.980 | 1.004 | 0.924 (0.919 to 0.928) | 0.958 (0.956 to 0.959) |
  | 12,288 | 0.994 | 1.009 | 0.972 | 0.998 | 0.954 (0.922 to 0.993) | 0.945 (0.932 to 0.976) |
  | 16,384 | 0.960 | 0.981 |  |  |  |  |
  | 24,576 | 1.000 | 1.017 |  |  |  |  |
  | 51,900 | 0.984 | 1.000 |  |  |  |  |

  - On aarch64 256 takes 3 % less on average on both processors (0.970 and 0.967), and no size loses. 192 gains as much, but takes 2 to 8 % longer at 768 and 1,024 limbs.
  - On x86_64 256 gains 0.5 % on average and takes 4.6 % longer at 1,024 limbs. That size depends on the memory of the process more than on the threshold: the same binary takes 3.2 to 3.9 ms there, according to what glibc has kept of earlier blocks. With all of it held (section 6) the average gain is 1.0 % and the loss 1.1 %. The three rounds of the calibration, which gave it 0.983, do not hold.
  - So 512 stays, by the rule of the ticket.
- **The crossings of the transforms with Toom-3** (the least sum of the lengths of both factors that goes by transforms, in limbs):

  | Points | Products, x86_64: table | measured | Squares: table | measured | Products, aarch64: table | measured | Squares: table | measured |
  | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | 4,096 | 3,900 | 3,848 | never | never | 3,500 | 3,662 | 3,700 | 3,826 to 3,848 |
  | 8,192 | 6,200 | 6,370 | 7,100 | 6,784 | 5,800 | 6,082 | 6,300 | 6,618 to 6,660 |
  | 16,384 | 11,100 | 10,426 | 10,900 | 11,254 | 9,200 | 10,426 | 9,900 | 10,674 to 10,756 |
  | 32,768 | 16,800 | 16,386 | 18,100 | 18,536 | 16,400 | 16,716 to 16,882 | 16,400 | 17,378 to 17,542 |
  | 8,192, threads | 4,100 | 4,098 | 4,200 | 4,180 | 4,100 | 4,098 | 4,100 | 4,098 |

  On x86_64 the crossings fall within 6 % of the table, on either side of it. On aarch64 those of the Neoverse-N2 come 2 to 13 % later than those of the Neoverse-V3 that set the table, so no value suits both processors. The table stays: the audit rules out changing one with the measurements of a single machine.
- The two thresholds of the radical sieve were not repeated: `RAD_SIEVE_MIN` won by far when it was set (#309), and the workload of `RAD_SIEVE_SPREAD` does not stand for every batch (#348).

## 4. Where gcds repeat (S17)

In the engine a gcd of two integers of 100,000 digits takes 20.8 ms, and a division with remainder of that size 3.2 ms (x86_64). A counter around `math.gcd`, `gmpy2.gcd` and `Fraction` on 23 calls, by the line of `ceexp` that asks for them, on x86_64. Six places spent 15 to 81 % of a call in gcds of intermediate fractions that nobody reads, all in Python code; the kernels of `ceexp-core` already worked without them:

| Call, without `ceexp-core` | gcds | Share of the time |
| :--- | ---: | ---: |
| `cylinder_from_luroth`, 9,300 terms | 37,307 | 80 % |
| `cylinder_from_pierce`, 142 terms | 429 | 81 % |
| `cylinder_from_engel`, 144 terms | 4 | 63 % |
| `oppenheim_expansion`, Engel, 60 terms of a rational of 300 digits | 120 | 50 % |
| `analyze_borwein_staircase`, 400 terms | 1,201 | 26 % |
| `reconstruct_oppenheim`, Engel, 73 terms (every backend) | 510 | 15 % |

They now add the terms in integers over a common denominator and reduce once, at the end; `oppenheim_expansion` reduces only the schemes whose step multiplies the denominator, since for Engel and Lüroth it never grows. The time against the tree before, on x86_64 and as the geometric mean of the six aarch64 machines (median of 11 rounds, each the best batch of a process; one digest of the results on the three backends and both architectures):

| Call | Python, x86_64 | aarch64 | `gmpy2`, x86_64 | aarch64 | Rust, x86_64 | aarch64 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `cylinder_from_luroth`, 1,183 terms | 0.018 | 0.029 | 0.018 | 0.029 | 0.996 | 0.998 |
| `cylinder_from_pierce`, 72 terms | 0.108 | 0.114 | 0.106 | 0.114 | 1.004 | 1.000 |
| `cylinder_from_engel`, 73 terms | 0.987 | 0.940 | 0.964 | 0.940 | 0.995 | 1.001 |
| `reconstruct_oppenheim`, Engel, 73 terms | 0.218 | 0.233 | 0.220 | 0.233 | 0.218 | 0.232 |
| `reconstruct_oppenheim`, Lüroth, 200 terms | 0.307 | 0.309 | 0.303 | 0.309 | 0.304 | 0.309 |
| `oppenheim_expansion`, Engel, 1,000 digits, 200 terms | 0.061 | 0.112 | 0.097 | 0.122 | 0.980 | 0.992 |
| `oppenheim_expansion`, Lüroth, 1,000 digits, 200 terms | 0.046 | 0.093 | 0.093 | 0.116 | 1.001 | 0.994 |
| `oppenheim_expansion`, Sylvester, 1,000 digits, 6 terms | 1.002 | 0.996 | 1.004 | 0.989 | 1.006 | 0.998 |
| `analyze_borwein_staircase`, 400 terms | 0.459 | 0.530 | 0.438 | 0.531 | 0.439 | 0.530 |

The control reads 0.98 to 1.04 on x86_64 and 0.98 to 1.01 on aarch64. With one to ten terms the cylinders and `reconstruct_oppenheim` take 0.09 to 0.76 of the time without `ceexp-core`. With it the cylinders return the kernel's result as before, and read 0.98 to 1.00 on x86_64 and 1.00 to 1.01 on aarch64, a few tens of ns of their 2 to 5 µs. The row of Sylvester on x86_64 is a repetition of 15 rounds: its scheme still reduces at every step, and the first series had read 1.02 to 1.04.

Left as they are:

- **`SeriesTerm.u_exact`.** It returns every partial sum in lowest terms, so each one needs its gcd: without the intermediate ones it took half the time at 20 blocks, twice at 60 and 9 to 11 times at 300.
- **Below 12 % of the call:** the sum of 2,000 rational `NLPReal` (10.8 %) and of a batch of 2,000 exceptions (11.9 %), whose partial sums stay small only because they are reduced; the mean of the thermometer (one gcd, that of its result); the formal trees (7.4 % in 54,363 gcds of a few digits); sums of intervals (4.6 %).
- **In the kernels:** `zeta` takes one gcd for each Bernoulli number, 4.3 % of a cold call, because the table keeps them in lowest terms; `algebraic` 0.8 %. The other public calls take none.

## 5. A list, an `array` and a view at the bridge (S20)

The kernels take lists, tuples and ranges. Time per value on x86_64 (median of 11 rounds, each the best batch of a process), and at 100,000 values on aarch64 (geometric mean of four machines each):

| Step | 64 values | 4,096 | 100,000 | 100,000, N2 | V3 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| the bridge reads a list | 12.8 ns | 8.7 ns | 8.7 ns | 6.9 ns | 6.0 ns |
| a tuple | 13.2 ns | 9.2 ns | 9.2 ns | 6.7 ns | 6.3 ns |
| a range | 9.5 ns | 3.3 ns | 3.2 ns | 1.7 ns | 1.6 ns |
| `array.tolist()` | 13.6 ns | 12.5 ns | 19.5 ns | 21.0 ns | 14.6 ns |
| `array(list)` | 11.7 ns | 8.7 ns | 8.7 ns | 7.2 ns | 5.6 ns |
| `bytes(view)`, a copy without `int` objects | 2.3 ns | 0.2 ns | 0.3 ns | 0.2 ns | 0.1 ns |
| `primes_up_to_buffer`, for each prime | 14.8 ns | 2.5 ns | 2.7 ns | 2.9 ns | 2.3 ns |
| `primes_up_to`, a list | 18.5 ns | 16.1 ns | 28.7 ns | 28.3 ns | 20.4 ns |

An `array` or a view never reached a kernel: the operators read it one element at a time in Python, at 1,760 ns per term of `rad_sequence_buffer` where a list took 62. Since `tolist` costs 12 to 20 ns per value, `ceexp` now hands the kernels lists of its elements, a window at a time; neither the bridge nor its contract changes.

Time per term of a list and of an `array` on x86_64, and the ratio on each architecture (11 rounds, one digest of all the results):

| Call, 50,000 terms | List | `array`, before | `array`, now | Now / before | At 4,096 terms | N2 | V3 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `rad_sequence` | 534 ns | 3,181 ns | 608 ns | 0.191 | 0.322 | 0.274 | 0.271 |
| `iter_modular_residue` | 58 ns | 746 ns | 127 ns | 0.170 | 0.224 | 0.215 | 0.214 |
| `diag_rad` | 1,013 ns | 4,844 ns | 1,190 ns | 0.246 | 0.094 | 0.362 | 0.352 |
| `rad_sequence_buffer` | 520 ns | 3,224 ns | 540 ns | 0.167 | 0.147 | 0.223 | 0.233 |
| `detect_patterns` | 534 ns | 3,197 ns | 546 ns | 0.171 | 0.173 | 0.232 | 0.240 |
| `analyze_modular_thermometer` | 158 ns | 6,440 ns | 158 ns | 0.024 | 0.059 | 0.034 | 0.032 |
| `concat_digits` | 27 ns | 315 ns | 46 ns | 0.146 | 0.132 | 0.121 | 0.141 |
| `pad_const` | 30 ns | 432 ns | 49 ns | 0.114 | 0.107 | 0.096 | 0.111 |
| `pad_linear` | 27 ns | 357 ns | 46 ns | 0.130 | 0.116 | 0.108 | 0.128 |
| `cross_pad` | 43 ns | 446 ns | 82 ns | 0.184 | 0.165 | 0.174 | 0.196 |
| `hex_combine` | 49 ns | 509 ns | 118 ns | 0.231 | 0.184 | 0.226 | 0.253 |

- An `array` took 4.7 to 41 times as long as the same list on x86_64, and 3.3 to 31 on aarch64; it now takes 1.0 to 2.4 times as long, and 1.0 to 2.7. A `memoryview` reads the same as its `array`, within 4 %.
- Lists do not pay for it: 0.96 to 1.02 of their time on x86_64 and 0.94 to 1.02 on aarch64, with controls of 0.97 to 1.04 and 0.96 to 1.04.
- Neither do short calls, of 1 to 64 elements (x86_64, 9 rounds). With `ceexp-core` a list takes 0.83 to 1.02 of its time before and an `array` up to 8 elements 0.97 to 1.01; from 16 on some operators already gain, down to 0.19 at 64. On pure Python a list takes 0.92 to 1.00 and an `array` 0.98 to 1.04, with a control of 0.98 to 1.03.
- The six public calls of `benchmarks/bench_release.py` whose code changes, on ranges and lists, in the four configurations (11 rounds, `MALLOC_MMAP_THRESHOLD_=131072`): with `ceexp-core`, `radicals` takes 0.96 and 0.95 of its time and `radical_embedding` 0.92, for one Python layer less. The other twenty rows read 0.95 to 1.01, with a control of 0.94 to 1.03, and the peaks 0.996 to 1.003. The noisy one is the thermometer: an earlier series read 1.04 and 1.05 for it with `ceexp-core`, and one of 25 rounds 1.01 and 1.00.

Reading the buffer in the kernel itself would save the 20 to 30 ns per value of the list. It changes the contract of the bridge, so it stays in the plan of 4.3.0.

**The decimal text of a certificate.** The kernels take the digits of an expansion as an integer, so `ceexp` reads the text first: with `gmpy2` where it is installed, and otherwise in Python, even with `ceexp-core`. `certify_expansion` with `ceexp-core` on x86_64, one thread, 5 rounds of fresh processes; each range is that of the four maps:

| Digits | Text read in Python | Its share of the call | Without `gmpy2` / with it | A/A |
| ---: | ---: | ---: | ---: | ---: |
| 500 | 0.003 ms | 3 to 4 % | 0.95 to 0.99 | 1.00 to 1.03 |
| 4,300 | 0.11 ms | 10 to 20 % | 1.09 to 1.24 | 1.00 to 1.01 |
| 12,000 | 0.54 ms | 16 to 32 % | 1.18 to 1.50 | 1.00 |
| 30,000 | 2.42 ms | 21 to 41 % | 1.30 to 1.82 | 1.00 |
| 100,000 | 16.3 ms | 27 to 47 % | 1.43 to 2.16 | 1.00 to 1.01 |

The public call `expansions` reads its 100,000 digits once for the four maps: 17 of its 138 ms. In Python there is nothing cheap left to gain: shorter leaves and shared powers take 0.95 to 1.43 of the time, from 3,000 to 300,000 digits. The engine reads 100,000 digits in 2.3 ms, but no function of contract 14 returns the integer, so that kernel is left for 4.3.0. Until then, long certificates run faster with `gmpy2` beside `ceexp-core`.

## 6. Processes and threads (S21)

Eight certificates, two of each map, over blocks of the Copeland–Erdős constant, in a pool of `multiprocessing` with the `fork` method, with `ceexp-core` and `gmpy2`; medians of 7 rounds in random order, the time of starting and stopping the pool included. The memory is the sum of the proportional set sizes (PSS) of all the processes; the wait is the time that the threads were ready and had no CPU.

| Digits | Processes × threads | Wall | Against 1 × 1 | CPU | Wait | Memory |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: |
| 500 | 1 × 1 | 1.17 ms | 1 | 2.6 ms | 0 | 16.0 MiB |
| 500 | 2 × 1 | 8.41 ms | 7.2 | 15.7 ms | 0 | 22.8 MiB |
| 500 | 4 × 1 | 9.58 ms | 8.2 | 22.7 ms | 0 | 27.9 MiB |
| 12,000 | 1 × 1 | 17.5 ms | 1 | 19.2 ms | 0 | 17.4 MiB |
| 12,000 | 2 × 1 | 18.3 ms | 1.04 | 35.2 ms | 0 | 25.9 MiB |
| 12,000 | 4 × 1 | 16.4 ms | 0.93 | 47.5 ms | 0.1 ms | 32.1 MiB |
| 100,000 | 1 × 1 | 233 ms | 1 | 235 ms | 0 | 24.7 MiB |
| 100,000 | 1 × 4 | 231 ms | 0.99 | 261 ms | 0.4 ms | 26.2 MiB |
| 100,000 | 2 × 1 | 132 ms | 0.57 | 260 ms | 0 | 31.0 MiB |
| 100,000 | 4 × 1 | 99 ms | 0.43 | 321 ms | 0.6 ms | 46.3 MiB |
| 100,000 | 4 × 4 | 101 ms | 0.43 | 349 ms | 18.9 ms | 50.0 MiB |

The same on aarch64, a Neoverse-N2 with 4 CPUs:

| Digits | Processes × threads | Wall | Against 1 × 1 | CPU | Wait | Memory |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: |
| 500 | 1 × 1 | 0.91 ms | 1 | 2.5 ms | 0 | 18.7 MiB |
| 500 | 2 × 1 | 10.3 ms | 11.4 | 19.2 ms | 0 | 25.7 MiB |
| 12,000 | 1 × 1 | 16.0 ms | 1 | 17.7 ms | 0 | 20.4 MiB |
| 12,000 | 2 × 1 | 18.7 ms | 1.17 | 36.2 ms | 0.1 ms | 28.7 MiB |
| 12,000 | 4 × 1 | 19.3 ms | 1.21 | 47.0 ms | 10.8 ms | 34.2 MiB |
| 100,000 | 1 × 1 | 224 ms | 1 | 226 ms | 0 | 27.1 MiB |
| 100,000 | 1 × 4 | 212 ms | 0.95 | 239 ms | 18.2 ms | 27.3 MiB |
| 100,000 | 2 × 1 | 128 ms | 0.57 | 252 ms | 3.6 ms | 36.2 MiB |
| 100,000 | 4 × 1 | 94.9 ms | 0.42 | 271 ms | 107 ms | 51.0 MiB |
| 100,000 | 4 × 4 | 97.1 ms | 0.43 | 283 ms | 390 ms | 47.3 MiB |

The control (1 × 1 twice) reads 1.007 to 1.015 on x86_64 and 0.998 to 1.024 on aarch64.

- **A pool pays from certificates of tens of thousands of digits.** Starting it costs 5 to 12 ms with `fork`, more than eight certificates of 500 digits take (1 ms) and about as much as it saves on eight of 12,000 (11 to 18 ms).
- With `spawn`, the default of Windows and macOS, it costs about 110 ms on x86_64: at 12,000 digits two processes take 6.8 times as long as one.
- Without `gmpy2` each certificate takes longer (section 5), so the pool pays a little sooner: on x86_64, eight of 12,000 digits take 22.2 ms in one process, two take 0.95 of that and four 0.83.
- **One layer of parallelism is enough.** Four threads in one process gain 1 to 6 % at 100,000 digits; four in each of four processes wait 4 to 30 times longer for a CPU than one in each, for the same time.
- Each worker adds 3 to 6 MiB with `fork`, and 15 with `spawn`.

`certify_batch` starts a pool whenever it has two tasks or more and `max_workers` is not 1. Its default does not change here; the guide of V421-5.2 (#516) will say from which size it pays.

**The memory that goes back to the kernel.** glibc returns freed blocks to the kernel once they reach 128 KiB, or the top of the heap does, and the next call faults their pages in again. Both limits grow as a process frees larger blocks, so the time of a call depends on what ran before it. With all of it held (`MALLOC_MMAP_THRESHOLD_` at 32 MiB, `MALLOC_TRIM_THRESHOLD_` at 1 GiB) the continued fraction of a rational takes 4 to 14 % less on x86_64. The last three columns: the blocks of 64 KiB or more that one call asks for, their total, and the most that the call has in use at once, blocks of any size.

| Limbs | Default | Held / default | Page faults, default | Held | Blocks | In all | In use at once |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 256 | 0.495 ms | 0.862 | 20,097 | 268 | 5 | 0.5 MiB | 0.2 MiB |
| 512 | 1.351 ms | 0.859 | 14,440 | 409 | 9 | 1.3 MiB | 0.5 MiB |
| 1,024 | 3.575 ms | 0.883 | 15,929 | 772 | 20 | 3.5 MiB | 1.0 MiB |
| 2,048 | 8.821 ms | 0.964 | 8,568 | 1,280 | 47 | 10.7 MiB | 2.2 MiB |
| 4,096 | 22.977 ms | 0.930 | 10,541 | 2,375 | 104 | 28.3 MiB | 4.4 MiB |
| 8,192 | 54.197 ms | 0.963 | 17,280 | 4,753 | 223 | 74.3 MiB | 10.4 MiB |
| 16,384 | 128.140 ms | 0.946 | 41,122 | 9,341 | 493 | 174 MiB | 20.7 MiB |

The same on the 16 public calls, with `ceexp-core`, and with the limit of `mmap` fixed at 128 KiB as the official comparisons do so that the peaks do not move (#396); 7 rounds:

| Call | Default | Held / default | Fixed / default | Peak, default | Held (MiB) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `digits` | 3.6 ms | 0.966 | 1.002 | 25.6 | 26.1 |
| `expansions` | 132.2 ms | 0.987 | 1.086 | 30.2 | 34.9 |
| `pi` | 41.9 ms | 0.990 | 1.103 | 26.2 | 25.7 |
| `ln` | 5.8 ms | 0.994 | 1.005 | 22.6 | 22.7 |
| `zeta` | 28.6 ms | 1.001 | 1.000 | 24.2 | 24.6 |
| `algebraic` | 7.1 ms | 0.948 | 1.048 | 22.7 | 23.0 |
| `primes` | 40.0 ms | 1.021 | 1.065 | 49.0 | 52.5 |
| `semiprimes` | 38.4 ms | 1.006 | 1.169 | 39.1 | 40.1 |
| `records` | 3.8 ms | 0.996 | 0.999 | 24.1 | 24.3 |
| `z_inv_b_primes` | 22.2 ms | 0.980 | 1.038 | 36.8 | 38.2 |
| `radicals` | 20.3 ms | 0.950 | 1.069 | 34.7 | 35.4 |
| `concatenation` | 7.7 ms | 0.913 | 1.001 | 25.8 | 26.0 |
| `padding` | 8.4 ms | 0.914 | 1.003 | 26.1 | 26.2 |
| `radical_embedding` | 13.0 ms | 0.998 | 1.002 | 23.6 | 23.8 |
| `thermometer` | 39.7 ms | 0.908 | 1.017 | 43.7 | 54.9 |
| `patterns` | 23.2 ms | 0.966 | 1.024 | 39.5 | 40.4 |

- **In a single call it costs up to 9 %** (thermometer, concatenation, padding), 5 % for the algebraic numbers and the radicals, and under 4 % for the rest. Holding the memory adds up to 11 MiB to the peak.
- **The official comparisons overstate it.** With the limit fixed, every block of 128 KiB goes to the kernel and back, and six calls take 5 to 17 % longer than in a normal process. Both sides of a comparison pay the same, but a change that asks for fewer large blocks reads better there than in use.
- **Nothing changes here.** The allocator belongs to the process, not to a library. What `ceexp-core` can do is ask for fewer blocks: a continued fraction of 16,384 limbs asks for 174 MiB in 493 blocks and never has more than 21 MiB in use.

## 7. Alignment of the code in the wheels

The report of #487 (`code_alignment_and_counters_aarch64_x86_64.md`) measured the candidate of 4.2.0 with functions (`-align-all-functions=6`) and loops (`-align-loops=64`) on 64-byte boundaries. Both flags together won on the Neoverse-N2 (`conv`, the byte round trip of every big integer, 6.2 to 6.6 % faster from 10,000 digits; the concatenation of digits 2.5 to 2.7 %), moved nothing by 1 % in every series on the Neoverse-V3, and gained nothing on x86_64, where the threaded `rad_batch` took 1.1 % longer.

The second aarch64 run repeated them on the tree of this ticket. `conv` and `mul` at every size, and the other points and calls whose mean moves by 1 % on either processor and leaves the range of the control:

| Point | Neoverse-N2, 4 jobs | A/A | Neoverse-V3, 4 jobs | A/A |
| :--- | ---: | ---: | ---: | ---: |
| `conv`, 1,000 | 1.015 | 1.000 | 1.000 | 1.000 |
| `conv`, 10,000 | 0.989 | 1.000 | 1.000 | 0.999 (0.998 to 1.000) |
| `conv`, 100,000 | 1.000 | 1.000 | 0.999 (0.998 to 1.003) | 1.001 (1.000 to 1.003) |
| `conv`, 1,000,000 | 0.998 (0.995 to 0.999) | 0.998 (0.993 to 1.001) | 0.999 (0.999 to 1.000) | 1.000 (0.999 to 1.000) |
| `mul`, 1,000 | 1.001 (1.001 to 1.002) | 1.000 (1.000 to 1.001) | 0.990 (0.990 to 0.991) | 1.000 |
| `mul`, 10,000 | 0.984 (0.984 to 0.985) | 1.000 (0.999 to 1.001) | 0.999 (0.998 to 0.999) | 1.000 |
| `mul`, 100,000 | 1.003 (1.001 to 1.006) | 1.005 (1.000 to 1.010) | 1.008 (1.007 to 1.012) | 1.000 (0.997 to 1.005) |
| `mul`, 1,000,000 | 1.002 (1.000 to 1.004) | 1.000 (0.996 to 1.004) | 1.006 (1.004 to 1.009) | 1.000 (0.999 to 1.003) |
| `primes_up_to`, 100,000,000 | 0.998 (0.994 to 1.005) | 0.994 (0.990 to 0.997) | 0.977 (0.970 to 0.986) | 1.002 (0.999 to 1.003) |
| concatenation, +rust | 0.987 (0.982 to 0.990) | 1.003 (1.001 to 1.005) | 0.995 (0.988 to 1.000) | 1.004 (0.993 to 1.016) |
| concatenation, +rust+gmpy2 | 0.989 (0.985 to 0.995) | 0.999 (0.989 to 1.006) | 0.990 (0.973 to 1.001) | 1.006 (0.995 to 1.014) |
| padding, +rust | 0.989 (0.983 to 0.993) | 0.996 (0.992 to 0.999) | 0.990 (0.972 to 1.011) | 1.004 (0.992 to 1.025) |

- **The 6 % of `conv` was the placement of that build.** Here the flags give it 1.1 % at 10,000 digits on the N2 and nothing from 100,000 on, and take 1.5 % at 1,000.
- Over the 32 public calls (16, with and without `gmpy2`) the geometric mean reads 1.001 on the N2 and 0.999 on the V3, like the control (1.000 and 1.001).
- The extension grows by 5.9 %, from 2.22 to 2.36 MB, and the peak of a call by up to 0.9 %.

The wheels keep the default alignment on every platform. The flags do not win on x86_64, as the rule asks, and on aarch64 what they give one version the next one can lose.

## 8. aarch64: 4.1.0 against 4.0.0

The report of #487 also counted instructions and stalls. 4.1.0 executes the same instructions in its kernels and 0.01 to 0.09 % more around them. Its extra cycles are stalls on the copies of `Result<Int, Error>`: since #408 the error of `ceexp-bigint` takes one byte, and the copies that the compiler emits read bytes that two earlier stores of different sizes wrote, which the core cannot forward. `from_dec` had another cause, the reloads of `parse_chunks`, which #486 closed in this version.

Time against 4.0.0, the branch and the branch with the error on a word (`#[repr(u64)]` on `Error`), telemetry under A5.2; geometric mean of five Neoverse-N2, whose replicas differ by at most 0.3 %, and one Neoverse-V3:

| Point | Branch, N2 | Error on a word, N2 | Branch, V3 | Error on a word, V3 |
| :--- | ---: | ---: | ---: | ---: |
| `mul`, 1,000 digits | 1.008 | 1.006 | 1.010 | 1.002 |
| `sqr`, 1,000 digits | 1.021 | 1.012 | 1.005 | 0.995 |
| `from_dec`, 10,000 digits | 1.005 | 1.012 | 0.996 | 0.996 |
| `pi_interval`, 10^6 bits | 1.013 | 1.005 | 1.014 | 1.001 |
| `mul`, 10,000 digits | 1.022 | 1.025 | 1.000 | 0.999 |
| `gcd`, 10,000 digits | 0.999 | 0.999 | 1.033 | 0.999 |
| `conv`, 10,000 digits | 1.011 | 1.005 | 1.000 | 1.000 |

The error on a word takes back a quarter to all of the gaps that it explains; #487 read about half. The 2.2 % of `mul` at 10,000 digits on the N2 is placement: the aligned build of section 7 takes 0.984 of the time of the branch there.

This ticket left it out of 4.2.1. The release run (#517) put it in: compared with 4.0.0 operation by operation, every checked product, square and shift of up to 16 limbs had lost 4 to 11 ns since 4.1.0, which the telemetry cannot show because it starts at 1,000 digits. In the official run the same eight points read 0.53 to 1.01 of the time of 4.2.0 at the best, and none is above 1.01 at both the best and the median. The highest, `divrem` of 1,000 digits, reads 1.014 (1.006 at the median), and 0.999 (1.006) in the repetition. The losses below were the placement of that build.

Against the branch, the points where it gains or loses 1 % outside the range of the control; the last two columns are a build with both flags of section 7 and `NTT_MAT2` at 192 as well, in the second run:

| Point | x86_64 | A/A | N2, 5 jobs | V3, 1 job | with the alignment too: N2, 4 jobs | V3, 4 jobs |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `conv`, 1,000 | 1.015 | 0.985 | 1.009 (1.000 to 1.015) | 1.000 | 1.015 | 0.988 (0.984 to 1.000) |
| `sqr`, 1,000 | 1.012 | 0.999 | 0.991 (0.991 to 0.992) | 0.990 | 0.991 | 0.990 |
| `divrem`, 1,000 | 1.024 | 1.007 | 1.005 (1.005 to 1.006) | 1.000 | 1.000 | 0.999 (0.998 to 1.000) |
| `from_dec`, 1,000 | 1.015 | 0.994 | 1.001 (1.001 to 1.002) | 0.999 | 1.002 (1.001 to 1.002) | 1.001 (1.001 to 1.002) |
| `sqr`, 10,000 | 1.018 | 1.000 | 1.000 (0.999 to 1.000) | 1.000 | 1.000 | 0.999 (0.999 to 1.000) |
| `gcd`, 10,000 | 1.006 | 1.003 | 1.000 (0.999 to 1.000) | 0.967 | 1.000 (1.000 to 1.001) | 0.963 (0.961 to 0.965) |
| `mul`, 100,000 | 1.059 | 1.001 | 0.997 (0.994 to 1.001) | 0.996 | 1.003 (1.001 to 1.006) | 1.008 (1.007 to 1.010) |
| `divrem`, 100,000 | 0.976 | 1.000 | 1.002 (1.000 to 1.003) | 1.000 | 1.002 (1.001 to 1.003) | 1.001 (1.001 to 1.002) |
| `conv`, 1,000,000 | 1.013 | 1.003 | 1.000 (0.997 to 1.002) | 0.999 | 0.998 (0.995 to 1.001) | 1.000 (0.999 to 1.000) |
| `modular_thermometer`, 200,000 | 1.021 | 0.993 | 0.998 (0.987 to 1.009) | 0.996 | 1.003 (0.992 to 1.014) | 1.000 (0.991 to 1.005) |
| `pi_interval`, 1,000,000 | 0.966 | 0.981 | 0.992 (0.991 to 0.993) | 0.987 | 0.991 (0.988 to 0.993) | 0.989 (0.989 to 0.990) |
| digits, +rust | | | 0.996 (0.992 to 1.000) | 1.017 | 1.000 (0.996 to 1.002) | 0.981 (0.963 to 0.999) |
| pi, +rust | | | 0.991 (0.986 to 0.997) | 0.985 | 0.997 (0.995 to 0.999) | 0.990 (0.989 to 0.991) |
| ln, +rust | | | 0.969 (0.965 to 0.970) | 0.963 | 0.971 (0.969 to 0.974) | 0.958 (0.956 to 0.961) |
| concatenation, +rust | | | 0.989 (0.984 to 0.993) | 1.001 | 0.986 (0.981 to 0.993) | 0.991 (0.983 to 1.002) |
| radical_embedding, +rust | | | 1.007 (1.005 to 1.009) | 1.044 | 1.005 (1.003 to 1.008) | 0.997 (0.994 to 1.001) |
| patterns, +rust | | | 0.998 (0.986 to 1.011) | 1.015 | 0.998 (0.990 to 1.003) | 1.005 (0.999 to 1.012) |

- **x86_64** loses 1 to 6 % at eight points and gains 2 % at one, the division of 100,000 digits; `pi_interval` reads 0.966 with a control of 0.981.
- **aarch64** gains 3 to 4 % on the logarithms and up to 1.5 % on π, in both runs. The radical embedding took 4.4 % longer on the V3 of the first run, and nothing longer in the aligned build: that was placement too.

## 9. Left for 4.3.0

- The bridge reads arrays and views itself (section 5).
- `certify_batch` decides by the size of its tasks whether to start processes (section 6), a new default.
- The half-gcd of the continued fractions keeps its scratch from one step to the next (section 6).
- A kernel reads the decimal text of an expansion, so that `ceexp-core` does not need `gmpy2` beside it (section 5).

## 10. Reproduce

rustc 1.100.0, offline. The thresholds and the crossings, on a quiet machine (`calibration.md` holds the first table of section 3 and the crossings), and `NTT_MAT2` size by size:

```bash
python3 benchmarks/calibrate_thresholds.py --rounds 3 --offline --no-tests --out calibration
python3 benchmarks/calibrate_thresholds.py --only NTT_MAT2 --rounds 7 --offline --no-tests --out mat2
```

Sections 4 to 6, with two trees `OLD` and `NEW` of equal path length, their bytecode compiled, and the folder `NATIVE` of the package `ceexp_core`. The tables of processes were measured with `gmpy2` installed:

```bash
python3 benchmarks/bench_rational_sums.py --base-src OLD/src --src NEW/src --native NATIVE
PYTHONPATH=NEW/src:NATIVE python3 benchmarks/bench_arrays.py bridge
python3 benchmarks/bench_arrays.py calls --base-src OLD/src --src NEW/src --native NATIVE
PYTHONPATH=NEW/src:NATIVE python3 benchmarks/bench_processes_and_heap.py processes
python3 benchmarks/bench_processes_and_heap.py heap --src NEW/src --native NATIVE
```

Sections 7 and 8 use `benchmarks/ab_telemetry.py` and `benchmarks/ab_release.py`, as section 7 of the report of #487 describes, with these builds: `CARGO_TARGET_AARCH64_UNKNOWN_LINUX_GNU_RUSTFLAGS="-C llvm-args=-align-all-functions=6 -C llvm-args=-align-loops=64"`, `CEEXP_TUNE_NTT_MAT2` and `#[repr(u64)]` on `ceexp_bigint::Error`. The counters of section 2 and the count of gcds of section 4 were temporary code, not kept in the tree. The aarch64 runs (52356214215 and 52361747605) used a temporary workflow on a throwaway branch; their logs stay on GitHub for its retention period.
