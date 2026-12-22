# `ScaledRationalBatch` against a list of `Fraction` and a list of numerators (#445)

Intel Core i5-10300H, Linux, CPython 3.12.3, pure Python (the batch has no native traversal in 4.2.0), pinned to one CPU (`taskset -c 2`); other work of the machine ran on the other CPUs, which a second batch, measured as a control, bounds. `benchmarks/bench_scaled_rational_batch.py --rows 1000000 --width 1000 --rounds 3` and `benchmarks/demo_million_measurements.py --rows 1000000 --width 1000`; every way gives the same values, which both scripts check.

## Three ways to keep the same exact rationals

A million rationals at the scale `10^6` (measurements with six decimal places), with 0, 1 and 10 % of exceptions: half of them thirds, half values whose numerators pass 64 bits. `batch` is a `ScaledRationalBatch`, and `batch, control` a second one built the same way (A/A'); `numerators`, the serious rival that the audit of 4.1.0 asked for, is a `list` of the numerators of the scale with the same rules done by hand (a marker for each exception, a `dict` of them, the same algorithms); `fractions` is a `list` of `Fraction`. Times are the best and the median of 3 rounds whose order rotates and turns around; the bytes are those that each way keeps (`tracemalloc`, the values made inside the traced window); the build of `fractions` is the copy of a list that already holds them.

| Exceptions | Way | Bytes kept per row | Build | Sum | Window sums | Maximum and its indices |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: |
| 0% | batch | 8.00 | 371.9 ms / 373.1 ms | 22.9 ms / 23.0 ms | 230.2 ms / 233.5 ms | 51.5 ms / 51.5 ms |
| 0% | batch, control | — | 370.9 ms / 375.2 ms | 23.0 ms / 23.0 ms | 232.5 ms / 245.1 ms | 51.1 ms / 52.1 ms |
| 0% | numerators | 40.45 | 292.3 ms / 294.7 ms | 7.8 ms / 7.9 ms | 116.0 ms / 120.8 ms | 30.9 ms / 30.9 ms |
| 0% | fractions | 119.98 | 5.8 ms / 6.0 ms | 942.6 ms / 965.2 ms | 2.35 s / 2.41 s | 826.7 ms / 830.4 ms |
| 1% | batch | 8.97 | 373.6 ms / 375.3 ms | 49.7 ms / 49.8 ms | 2.83 s / 2.87 s | 59.9 ms / 59.9 ms |
| 1% | batch, control | — | 374.7 ms / 375.2 ms | 49.9 ms / 50.2 ms | 2.89 s / 2.97 s | 59.7 ms / 59.9 ms |
| 1% | numerators | 41.55 | 292.8 ms / 294.3 ms | 39.1 ms / 39.8 ms | 2.60 s / 2.60 s | 39.4 ms / 40.0 ms |
| 1% | fractions | 119.84 | 4.1 ms / 4.3 ms | 997.3 ms / 1.02 s | 2.63 s / 2.72 s | 826.0 ms / 826.5 ms |
| 10% | batch | 17.90 | 377.4 ms / 379.7 ms | 128.0 ms / 130.6 ms | 3.18 s / 3.19 s | 131.9 ms / 134.0 ms |
| 10% | batch, control | — | 373.1 ms / 392.9 ms | 127.5 ms / 128.1 ms | 3.21 s / 3.23 s | 131.8 ms / 132.1 ms |
| 10% | numerators | 51.24 | 299.6 ms / 300.1 ms | 119.7 ms / 120.4 ms | 2.88 s / 2.91 s | 116.0 ms / 117.3 ms |
| 10% | fractions | 118.59 | 4.4 ms / 4.6 ms | 985.4 ms / 1.00 s | 2.65 s / 2.77 s | 817.4 ms / 825.0 ms |

The control batch over the batch, best rounds:

| Exceptions | Build | Sum | Window sums | Maximum and its indices |
| ---: | ---: | ---: | ---: | ---: |
| 0% | 0.997 | 1.003 | 1.010 | 0.993 |
| 1% | 1.003 | 1.004 | 1.020 | 0.998 |
| 10% | 0.989 | 0.996 | 1.011 | 1.000 |

The peak of the Python heap per row during each step, its result included (`tracemalloc`, apart from the timed rounds; the list of input values exists before):

| Exceptions | Way | Build | Sum | Window sums | Maximum and its indices |
| ---: | :--- | ---: | ---: | ---: | ---: |
| 0% | batch | 8.00 | 0.00 | 8.19 | 0.00 |
| 0% | numerators | 40.45 | 0.00 | 40.48 | 0.00 |
| 0% | fractions | 8.00 | 0.00 | 121.41 | 0.00 |
| 1% | batch | 8.14 | 0.00 | 149.80 | 0.00 |
| 1% | numerators | 40.71 | 0.00 | 239.41 | 0.00 |
| 1% | fractions | 8.00 | 0.00 | 125.41 | 0.00 |
| 10% | batch | 9.39 | 0.00 | 149.76 | 0.00 |
| 10% | numerators | 42.74 | 0.00 | 239.98 | 0.00 |
| 10% | fractions | 8.00 | 0.00 | 125.41 | 0.00 |

- **Memory.** 8.00 bytes a row at a common scale (the 8.0048 of the audit), 8.97 with 1 % of exceptions and 17.90 with 10 %: each exception keeps its `Fraction`, a slot of a list and its row in a second `array('q')`, about 100 bytes in this mix, where a `dict` from row to value took 70 to 90 more. That is 3 to 5 times less than the list of numerators and 7 to 15 times less than the list of `Fraction`. Building the batch peaks at what it keeps, and sums and extremes allocate nothing per row.
- **Against the list of numerators.** The list is faster on every reduction, 1.7 to 2.9 times without exceptions and 1.07 to 1.5 times with them, and builds 1.3 times faster: reading an `array('q')` makes a Python `int` of each item, which the list already holds. The audit measured the same (0.40 to 0.49 times). A native traversal of the buffer would remove that cost; it is not in 4.2.0.
- **Against the list of `Fraction`.** Without exceptions the batch is 41 times faster on the sum, 10 times on the window sums and 16 times on the maximum; with exceptions, 7.7 to 20 times on the sum and 6.2 to 14 times on the maximum.
- **Windows with exceptions.** On the windows of 1,000 rows every window holds an exception, and those with a value past 64 bits stay exact `Fraction` objects: the batch is then not faster than the list of `Fraction` (0.93 times at 1 %, 0.83 times at 10 %), and its peak is 1.2 times that of the list, 150 against 125 bytes a row (the `Fraction` of every window, with its row and its marker), where the list of numerators, with a `dict` of those windows, peaks at 239. Without exceptions the window sums peak at 8.2 bytes a row, against 121 for the list of `Fraction`. When the exceptions have small denominators, as the thirds of the demo below, the windows are numerators of the least common multiple of the scale and of those denominators, and the batch keeps them packed.
- **Control.** The second batch is within 2 % of the first in every cell (0.989 to 1.020).

## A million readings

`benchmarks/demo_million_measurements.py`: readings of six decimal places, one exact correction (a third) every 10,000, the block of the first window planted again, reversed, at the middle.

- 1,000,000 readings at the scale 10^6, 100 exact corrections (thirds)
- batch: 8.002 bytes a reading, 999,001 windows of 1,000
- exact mean: 75042058000267/3000000000000
- continued fraction (23 terms) in a 549-byte .ceexp container, verified twice
- largest window mean: 15033405343/500000000 at windows [0, 500000] (exact tie of the planted block)
- float64 sees the largest at windows [0]: 30.066810686
- window means rounded to 6 places: 867 exact ties, decided to even
- float64 rounds 447 window means otherwise, 447 of them at an exact tie

| Stage | Time |
| :--- | ---: |
| read: batch | 3.26 s |
| total: batch | 36.9 ms |
| total: Fraction | 920.0 ms |
| window means: batch | 342.2 ms |
| largest window mean: batch | 44.3 ms |
| window means: Fraction | 3.64 s |
| rounding to 6 places, ties to even: batch | 2.55 s |
| export: certificate and .ceexp | 0.2 ms |
| verify: from_ceexp | 26.4 ms |
| verify: scripts/verify_ceexp.py | 49.4 ms |

The batch takes the total 25 times faster than the list of `Fraction`, and the means of the 999,001 windows 11 times faster, all at the scale `3 * 10^9`, with no exception. The rounding of each window mean to six places goes through a `Fraction` per window. The `float64` running means see one of the two largest windows, and round 447 means otherwise than the exact rule, every one of them at an exact tie.
