# Calibration of the engine's thresholds (aarch64)

Neoverse-V3, 4 logical CPUs, Linux-7.0.0-1020-azure-aarch64-with-glibc2.39, rustc 1.100.0 (0ef1bc386 2026-11-09); 5 rounds in alternation, 2026-12-18T04:08:11+00:00. Produced by `benchmarks/calibrate_thresholds.py`.

A score is the geometric mean, over the sizes of the threshold, of the time with the candidate divided by the time with the value before the step; the chosen value is in bold. A threshold marked *memory* also bounds the memory of its method: its scores are reported and it keeps its value.

| Threshold | Before | Chosen | Scores |
| :--- | ---: | ---: | :--- |
| `KARATSUBA_MUL` | 32 | 24 | 16: 1.019, 20: 0.998, **24: 0.981**, 28: 0.991, 32: 1.000, 40: 1.022, 48: 1.067, 64: 1.129 |
| `KARATSUBA_SQR` | 48 | 48 | 24: 1.057, 32: 1.012, 40: 0.998, **48: 1.000**, 56: 1.011, 64: 1.026, 80: 1.052, 96: 1.070 |
| `TOOM3_MUL` | 128 | 128 | 64: 1.019, 80: 1.004, 96: 1.001, 112: 0.998, **128: 1.000**, 160: 0.994, 192: 1.001, 256: 1.001 |
| `TOOM3_SQR` | 160 | 160 | 96: 1.009, 112: 1.006, 128: 1.003, **160: 1.000**, 192: 1.012, 224: 1.015, 256: 1.016, 320: 1.019 |
| `DIV_DC` | 48 | 48 | 16: 1.022, 24: 1.004, 32: 0.997, 40: 0.999, **48: 1.000**, 64: 1.009, 80: 1.027, 96: 1.027, 128: 1.048 |
| `BDIV_DC` | 320 | 320 | 64: 1.181, 128: 1.071, 192: 1.031, 256: 1.014, **320: 1.000**, 384: 0.998, 512: 1.003, 768: 1.015 |
| `HGCD` | 120 | 120 | 32: 1.053, 48: 1.020, 64: 1.016, 96: 1.003, **120: 1.000**, 160: 1.002, 192: 1.004, 256: 1.008 |
| `GCD_DC` | 400 | 800 | 128: 1.118, 192: 1.067, 256: 1.040, 320: 1.018, 400: 1.000, 512: 0.986, 640: 0.980, **800: 0.976** |
| `RAD_SIEVE_MIN` | 64 | 4 | 2: 0.592, **4: 0.458**, 8: 0.472, 16: 0.537, 24: 0.608, 32: 0.704, 48: 0.829, 64: 1.000 |
| `RAD_SIEVE_SPREAD` (*memory*) | 8 | 8 | **8: 1.000**, 16: 0.822, 32: 0.709, 64: 0.644, 128: 0.615, 256: 0.630, 512: 0.693, 1024: 0.794 |

Least `an + bn` from which the transforms are faster than Toom-3 at every size measured, per band of points (none: never in the band):

| Table | Points | Products | Squares |
| :--- | ---: | ---: | ---: |
| sequential | 4,096 | 3454 | 3640 |
| sequential | 8,192 | 5710 | 6206 |
| sequential | 16,384 | 9186 | 9846 |
| sequential | 32,768 | 16386 | 16386 |
| sequential | 65,536 | 32770 | 32770 |
| threaded | 8,192 | 4098 | 4098 |
| threaded | 16,384 | 8194 | 8194 |
