# Calibration of the thresholds (x86_64)

Intel(R) Core(TM) i5-10300H CPU @ 2.50GHz, 8 logical CPUs, Linux-7.0.0-56-generic-x86_64-with-glibc2.39, rustc 1.100.0 (0ef1bc386 2026-11-09); 5 rounds in alternation, 2026-12-31T19:52:57+00:00. Produced by `benchmarks/calibrate_thresholds.py`.

A score is the geometric mean, over the sizes of the threshold, of the time with the candidate divided by the time with the value before the step; the chosen value is in bold. A threshold marked *kept* keeps its value whatever its scores, for the reason given below the table.

| Threshold | Before | Chosen | Scores |
| :--- | ---: | ---: | :--- |
| `EXP_HALVINGS` | 8 | 8 | 4: 1.026, 5: 1.013, 6: 1.005, 7: 1.001, **8: 1.000**, 9: 1.002, 10: 1.006, 12: 1.025, 16: 1.058 |
| `COS_HALVINGS` | 6 | 6 | 2: 1.016, 3: 1.008, 4: 1.004, 5: 1.002, **6: 1.000**, 7: 0.994, 8: 1.003, 10: 1.019, 14: 1.068 |
| `EXP_SINH` | 24 | 24 | 12: 1.028, 16: 1.013, 20: 1.002, **24: 1.000**, 28: 1.002, 32: 0.998, 40: 1.004, 48: 1.011 |
| `LN_TABLE` | 12 | 12 | 4: 1.063, 6: 1.025, 8: 1.006, 10: 0.999, **12: 1.000**, 14: 1.008, 16: 1.020, 20: 1.046, 24: 1.083 |
| `ATAN_TABLE` | 20 | 20 | 8: 1.081, 12: 1.032, 16: 1.015, 18: 1.007, **20: 1.000**, 22: 1.001, 24: 1.002, 28: 1.009, 32: 1.020 |
