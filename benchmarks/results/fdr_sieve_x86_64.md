# The FDR sieve and its verifier against 4.1.0 (#447)

Intel Core i5-10300H, Linux, CPython 3.12.3, pinned to one CPU (`taskset -c 5`); other work of the machine ran on the other CPUs (load average 0.63 at the start, 1.86 at the end), which the control column bounds. `benchmarks/bench_fdr_sieve.py --base <scripts/fdr_sieve.py of v4.1.0> --memory`; the three columns give the same digest and verdict at every size, which the script checks.

## Time

The base is `scripts/fdr_sieve.py` of 4.1.0, the control is the same file loaded a second time, and this tree is #447. The records are seeded (`records` in the script): a tenth of the p-values from a pool of 0 and 1, subnormals, non-dyadic fractions and fractions below `2^-1074`, a tenth repeating an earlier p-value, a tenth fractions of a million, and the rest `x`, `x^3` or `x^8` of a uniform `x`; 30 % without a holdout and 3 % theorems. `run` is `run_two_phase_sieve` at `fdr_alpha = 1/20` and `holdout_alpha = 1/100`; `verify` is `verify_serialized_verdicts` of its serialized verdicts, with the expected digest. Times are per call, the best (median) of 15 rounds whose order turns around every round; below 2,000 records each round repeats the call `2000 // n` times.

| records | call | base | control / base | this tree | speed-up |
| ---: | :--- | ---: | ---: | ---: | ---: |
| 1 | run | 54.4 (54.9) µs | 0.995 (0.990) | 42.7 (43.3) µs | 1.27× (1.27×) |
| 1 | verify | 71.8 (72.7) µs | 0.994 (0.989) | 56.3 (56.6) µs | 1.27× (1.28×) |
| 10 | run | 297.5 (301.0) µs | 0.993 (0.995) | 221.3 (223.7) µs | 1.34× (1.35×) |
| 10 | verify | 403.7 (406.9) µs | 0.996 (0.998) | 296.0 (299.8) µs | 1.36× (1.36×) |
| 100 | run | 2.5 (2.6) ms | 0.995 (0.993) | 1.7 (1.7) ms | 1.48× (1.48×) |
| 100 | verify | 3.3 (3.3) ms | 0.998 (0.995) | 2.2 (2.2) ms | 1.50× (1.50×) |
| 1,000 | run | 26.6 (27.0) ms | 0.997 (0.998) | 17.2 (17.4) ms | 1.55× (1.56×) |
| 1,000 | verify | 34.3 (34.7) ms | 0.999 (0.999) | 22.1 (22.3) ms | 1.55× (1.55×) |
| 4,000 | run | 111.8 (113.3) ms | 0.996 (1.000) | 70.2 (70.8) ms | 1.59× (1.60×) |
| 4,000 | verify | 144.1 (145.9) ms | 0.996 (0.993) | 91.3 (92.2) ms | 1.58× (1.58×) |
| 40,000 | run | 1291.2 (1343.3) ms | 0.990 (0.961) | 823.0 (854.9) ms | 1.57× (1.57×) |
| 40,000 | verify | 1633.2 (1655.8) ms | 0.988 (0.986) | 1029.6 (1066.5) ms | 1.59× (1.55×) |

The sieve and the verifier take 1.27 to 1.59 times less time than 4.1.0 at every size in the best rounds (1.27 to 1.60 in the medians), 1.59 and 1.58 times at 4,000 records, where #447 asked for 1.25. The control stays within 1.2 % of the base in the best rounds (0.988 to 0.999), and within 4 % in the medians (0.961 for the sieve at 40,000 records).

## Memory

The peak of the Python heap is that of a second call, the first one warm, under `tracemalloc`; the peak RSS is the lifetime `VmHWM` of a fresh process that draws the records, or reads the serialized verdicts, and makes one call, the median of three processes per column in alternation, with `MALLOC_MMAP_THRESHOLD_` and `MALLOC_TRIM_THRESHOLD_` at 128 KiB.

| records | call | tracemalloc, base | tracemalloc, this tree | VmHWM, base | VmHWM, control | VmHWM, this tree |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: |
| 1 | run | 4,114 B | 3,970 B | 22,012 KiB | 22,072 KiB | 21,932 KiB |
| 1 | verify | 4,762 B | 4,618 B | 22,012 KiB | 22,008 KiB | 21,936 KiB |
| 10 | run | 26,564 B | 25,144 B | 21,940 KiB | 21,984 KiB | 21,932 KiB |
| 10 | verify | 29,720 B | 28,300 B | 22,016 KiB | 22,020 KiB | 22,008 KiB |
| 100 | run | 227,116 B | 213,176 B | 21,984 KiB | 21,984 KiB | 21,940 KiB |
| 100 | verify | 249,980 B | 236,040 B | 22,084 KiB | 22,104 KiB | 21,988 KiB |
| 1,000 | run | 2,265,624 B | 2,131,828 B | 24,112 KiB | 24,120 KiB | 23,900 KiB |
| 1,000 | verify | 2,310,200 B | 2,311,452 B | 24,920 KiB | 24,940 KiB | 24,688 KiB |
| 4,000 | run | 8,613,341 B | 8,611,017 B | 31,572 KiB | 31,512 KiB | 31,268 KiB |
| 4,000 | verify | 9,335,457 B | 9,333,133 B | 34,976 KiB | 34,880 KiB | 34,740 KiB |
| 40,000 | run | 87,290,406 B | 87,001,254 B | 121,904 KiB | 121,904 KiB | 121,512 KiB |
| 40,000 | verify | 95,250,850 B | 94,961,834 B | 156,360 KiB | 156,416 KiB | 156,048 KiB |

- **Peak RSS.** At or below 4.1.0 at every size: from 1 to 100 records, where the interpreter makes the 22 MiB, within the spread of the control, and from 1,000 records on 0.2 to 1.0 % lower.
- **Python heap.** Lower at every size but one, by 3 to 6 % up to 1,000 records and by 0.02 to 0.3 % from 4,000 on, where the JSON text of the digest dominates. The one cell above 4.1.0 is the verifier at 1,000 records, by 1,252 B (0.05 %): CPython's float freelist keeps 100 of the floats of the sort key (2,400 B, at most 100 floats in the whole process), which `tracemalloc` counts as live, while the q-values take 1,004 B less than in 4.1.0. The peak RSS of that cell is 0.9 % lower.
- **Tried and left out.** `Fraction(value)` in place of `Fraction(*value.as_integer_ratio())` takes one gcd less per float, but it raised the lifetime peak RSS of the sieve at 40,000 records 0.6 % above 4.1.0 on another seeded batch (121,356 against 120,640 KiB, three processes each, where the control moved by 50 KiB; reverting the other changes one at a time left the rise, reverting this one removed it), so the conversion of 4.1.0 stays. `dict(zip(fields, operator.attrgetter(*fields)(v)))` builds the payload in 5.1 ms per 4,000 verdicts, against 3.45 ms for a comprehension of `getattr` and 13.9 ms for `dataclasses.asdict`, and `dict()` allocates every dict where a comprehension takes some from the dict freelist (4,928 B more of traced peak at 4,000 records). `vars(v)` would attach a materialized `__dict__` to every verdict that the caller keeps. The delta of `VmHWM` around one call after `clear_refs` depends on the memory that earlier calls left held, which this script lowers, so the table gives the lifetime peak of fresh processes instead.

## Parity

`TestFdrSieveParity` in `tests/test_fdr_sieve.py` holds the outcomes of the script of 4.1.0: the SHA-256 digests of 20 seeded batches (five sizes up to 4,000 records, four pairs of thresholds), drawn by `Random.random()` alone with products in place of powers, so that every platform draws the same batch, with ties, 0 and 1, subnormals, ints, pairs of fractions that round to one float, theorems and missing holdouts, each also verified by `verify_serialized_verdicts` against its records; its answers to 31 edge values (25 rejections with their messages, 6 acceptances with their digests); the q-values against the step-up rule computed with no order of ties; and the rejection, by the verifier, of every field of every row of a batch of 40 records holding the four classifications, tampered one at a time. The script of 4.1.0 passes these tests. Of 9 mutants of the new code (the order of ties, the bounds of a float and of a fraction, the conversion, the running minimum, the rank, the payload, the fields that the verifier compares), 8 fail them; the ninth skips the comparison of `hypothesis_id` at the end of the verifier, which copies it from the row, and is equivalent.
