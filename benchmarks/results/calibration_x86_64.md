# Calibration of the engine's thresholds (x86_64)

Intel(R) Core(TM) i5-10300H CPU @ 2.50GHz, 8 logical CPUs, Linux-7.0.0-44-generic-x86_64-with-glibc2.39, rustc 1.100.0 (0ef1bc386 2026-11-09); 5 rounds in alternation, 2026-12-18T03:33:29+00:00. Produced by `benchmarks/calibrate_thresholds.py`.

A score is the geometric mean, over the sizes of the threshold, of the time with the candidate divided by the time with the value before the step; the chosen value is in bold. A threshold marked *memory* also bounds the memory of its method: its scores are reported and it keeps its value.

| Threshold | Before | Chosen | Scores |
| :--- | ---: | ---: | :--- |
| `KARATSUBA_MUL` | 32 | 32 | 16: 1.117, 20: 1.061, 24: 1.010, 28: 1.008, **32: 1.000**, 40: 1.006, 48: 1.038, 64: 1.078 |
| `KARATSUBA_SQR` | 48 | 48 | 24: 1.135, 32: 1.050, 40: 1.013, **48: 1.000**, 56: 1.002, 64: 1.009, 80: 1.024, 96: 1.035 |
| `TOOM3_MUL` | 128 | 128 | 64: 1.027, 80: 1.010, 96: 0.996, 112: 0.999, **128: 1.000**, 160: 0.998, 192: 1.003, 256: 1.008 |
| `TOOM3_SQR` | 160 | 160 | 96: 1.010, 112: 1.008, 128: 1.004, **160: 1.000**, 192: 1.006, 224: 1.013, 256: 1.013, 320: 1.020 |
| `DIV_DC` | 48 | 48 | 16: 1.035, 24: 1.015, 32: 1.005, 40: 1.009, **48: 1.000**, 64: 1.007, 80: 1.025, 96: 1.021, 128: 1.052 |
| `BDIV_DC` | 320 | 320 | 64: 1.163, 128: 1.060, 192: 1.026, 256: 1.015, **320: 1.000**, 384: 1.015, 512: 1.019, 768: 1.025 |
| `HGCD` | 120 | 120 | 32: 1.041, 48: 1.013, 64: 1.006, 96: 1.000, **120: 1.000**, 160: 1.009, 192: 1.022, 256: 1.028 |
| `GCD_DC` | 400 | 400 | 128: 1.125, 192: 1.063, 256: 1.048, 320: 1.037, **400: 1.000**, 512: 0.998, 640: 0.996, 800: 0.995 |
| `RAD_SIEVE_MIN` | 64 | 4 | 2: 0.505, **4: 0.396**, 8: 0.422, 16: 0.494, 24: 0.573, 32: 0.673, 48: 0.808, 64: 1.000 |
| `RAD_SIEVE_SPREAD` (*memory*) | 8 | 8 | **8: 1.000**, 16: 0.834, 32: 0.734, 64: 0.683, 128: 0.668, 256: 0.700, 512: 0.789, 1024: 0.921 |

Least `an + bn` from which the transforms are faster than Toom-3 at every size measured, per band of points (none: never in the band):

| Table | Points | Products | Squares |
| :--- | ---: | ---: | ---: |
| sequential | 4,096 | 3888 | 4096 |
| sequential | 8,192 | 6122 | 7074 |
| sequential | 16,384 | 11006 | 10840 |
| sequential | 32,768 | 16716 | 18038 |
| sequential | 65,536 | 32770 | 32770 |
| threaded | 8,192 | 4098 | 4180 |
| threaded | 16,384 | 8194 | 8194 |
