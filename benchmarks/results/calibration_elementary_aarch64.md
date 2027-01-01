# Calibration of the thresholds (aarch64)

Neoverse-N2, 4 logical CPUs, Linux-7.0.0-1020-azure-aarch64-with-glibc2.39, rustc 1.100.0 (0ef1bc386 2026-11-09); 5 rounds in alternation, 2026-12-31T21:10:47+00:00. Produced by `benchmarks/calibrate_thresholds.py`.

A score is the geometric mean, over the sizes of the threshold, of the time with the candidate divided by the time with the value before the step; the chosen value is in bold. A threshold marked *kept* keeps its value whatever its scores, for the reason given below the table.

| Threshold | Before | Chosen | Scores |
| :--- | ---: | ---: | :--- |
| `EXP_HALVINGS` | 8 | 8 | 4: 1.018, 5: 1.008, 6: 1.002, 7: 0.998, **8: 1.000**, 9: 1.004, 10: 1.012, 12: 1.035, 16: 1.080 |
| `COS_HALVINGS` | 6 | 6 | 2: 1.006, 3: 1.001, 4: 1.000, 5: 1.002, **6: 1.000**, 7: 1.004, 8: 1.016, 10: 1.040, 14: 1.101 |
| `EXP_SINH` | 24 | 24 | 12: 1.013, 16: 1.005, 20: 0.999, **24: 1.000**, 28: 1.003, 32: 1.009, 40: 1.017, 48: 1.027 |
| `LN_TABLE` | 12 | 12 | 4: 1.036, 6: 1.008, 8: 0.996, 10: 0.994, **12: 1.000**, 14: 1.013, 16: 1.032, 20: 1.061, 24: 1.100 |
| `ATAN_TABLE` | 20 | 20 | 8: 1.054, 12: 1.015, 16: 1.005, 18: 1.000, **20: 1.000**, 22: 1.003, 24: 1.010, 28: 1.021, 32: 1.037 |
