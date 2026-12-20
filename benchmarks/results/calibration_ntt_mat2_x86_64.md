# Calibration of the engine's thresholds (x86_64)

Intel(R) Core(TM) i5-10300H CPU @ 2.50GHz, 8 logical CPUs, Linux-7.0.0-44-generic-x86_64-with-glibc2.39, rustc 1.100.0 (0ef1bc386 2026-11-09); 7 rounds in alternation, 2026-12-18T23:13:51+00:00. Produced by `benchmarks/calibrate_thresholds.py`.

A score is the geometric mean, over the sizes of the threshold, of the time with the candidate divided by the time with the value before the step; the chosen value is in bold. A threshold marked *memory* also bounds the memory of its method: its scores are reported and it keeps its value.

| Threshold | Before | Chosen | Scores |
| :--- | ---: | ---: | :--- |
| `NTT_MAT2` | 512 | 512 | 128: 1.028, 192: 1.005, 256: 1.000, 384: 1.004, **512: 1.000**, 768: 1.013, 1024: 1.022, 2048: 1.041 |
