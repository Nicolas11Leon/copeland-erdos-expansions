# Calibration of the thresholds (x86_64)

Intel(R) Core(TM) i5-10300H CPU @ 2.50GHz, 8 logical CPUs, Linux-7.0.0-56-generic-x86_64-with-glibc2.39, rustc 1.100.0 (0ef1bc386 2026-11-09); 5 rounds in alternation, 2027-01-01T18:43:17+00:00. Produced by `benchmarks/calibrate_thresholds.py`.

A score is the geometric mean, over the sizes of the threshold, of the time with the candidate divided by the time with the value before the step; the chosen value is in bold. A threshold marked *kept* keeps its value whatever its scores, for the reason given below the table.

| Threshold | Before | Chosen | Scores |
| :--- | ---: | ---: | :--- |
| `NTT_WRAP` | 4 | 4 | 0: 1.305, 1: 1.174, 2: 1.059, 3: 1.021, **4: 1.000** |
| `SPLIT_REST` | 512 | 512 | 64: 1.095, 128: 1.055, 256: 1.014, **512: 1.000**, 1024: 1.017, 2048: 1.036, 4096: 1.058 |
| `SPLIT_EXP` | 320 | 320 | 192: 1.029, 224: 1.017, 256: 1.008, 288: 1.001, **320: 1.000**, 352: 1.003, 384: 1.009, 448: 1.018, 512: 1.036 |
| `SPLIT_COS` | 576 | 576 | 320: 1.032, 384: 1.016, 448: 1.006, 512: 1.002, **576: 1.000**, 640: 1.001, 704: 1.005, 832: 1.011, 1024: 1.023 |

Least `an + bn` from which the transforms are faster than Toom-3 at every size measured, per band of points (none: never in the band). Where it is the first sum of the band, the transforms are faster throughout:

| Table | Points | Sums of the band | Products | Squares |
| :--- | ---: | ---: | ---: | ---: |
| sequential | 4,096 | 3,072 to 5,120 | 3816 | none |
| sequential | 8,192 | 5,121 to 10,240 | 6154 | 6774 |
| sequential | 16,384 | 10,241 to 20,480 | 10242 | 11482 |
| sequential | 32,768 | 20,481 to 40,960 | 20482 | 20482 |
| threaded | 8,192 | 4,609 to 10,240 | 4610 | 4610 |
| threaded | 16,384 | 10,241 to 20,480 | 10242 | 10242 |
