# Calibration of the engine's thresholds (x86_64)

Intel(R) Core(TM) i5-10300H CPU @ 2.50GHz, 8 logical CPUs, Linux-7.0.0-44-generic-x86_64-with-glibc2.39, rustc 1.100.0 (0ef1bc386 2026-11-09); 5 rounds in alternation, 2026-12-18T20:47:18+00:00. Produced by `benchmarks/calibrate_thresholds.py`.

A score is the geometric mean, over the sizes of the threshold, of the time with the candidate divided by the time with the value before the step; the chosen value is in bold. A threshold marked *kept* keeps its value whatever its scores, for the reason given below the table.

| Threshold | Before | Chosen | Scores |
| :--- | ---: | ---: | :--- |
| `RAD_SIEVE_SPREAD` (*kept*) | 32 | 32 | 8: 1.660, 16: 1.239, **32: 1.000**, 64: 0.876, 128: 0.803, 256: 0.800, 512: 0.840, 1024: 0.867 |

- `RAD_SIEVE_SPREAD` keeps its value: 32 was measured against 4.0.0 on every shape of batch of #348, in every order and from 1 to 2^47, while the workload of this step holds 4,096 values from 10^9 alone, which stand neither for short batches nor for other magnitudes.
