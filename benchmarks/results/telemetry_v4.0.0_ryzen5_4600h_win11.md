# Windows 11 / AMD Ryzen 5 4600H (Zen 2) Telemetry — `ceexp v4.0.0`

Empirical cross-platform telemetry for `ceexp v4.0.0` / `ceexp-core v4.0.0` (native contract `10`) on Windows 11 Home Single Language, AMD Ryzen 5 4600H (Zen 2, 6 cores / 12 logical threads, 3 MB L2 / 8 MB L3, 7.37 GiB RAM).

All results match the reference SHA-256 and FNV-1a fingerprints from `benchmarks/results/telemetry_v4.0.0.md` and `benchmarks/stress_10m_and_wheel.py` bit for bit.

## 1. Environment

| Component | Details |
| :--- | :--- |
| CPU | AMD Ryzen 5 4600H (Zen 2, `6C/12T`, `bmi2`, `adx`, `avx2`, `fma`) |
| OS | Windows 11 Home Single Language (`x86_64-windows`) |
| Python | `3.12.10` (`ceexp-core==4.0.0` official `win_amd64` wheel, `gmpy2==2.3.2`) |
| Pure Rust toolchain | `rustc 1.100.1` (`stable-x86_64-pc-windows-gnu`), WinLibs GCC `16.2.0` MinGW-w64 UCRT |
| Native build flags | `RUSTFLAGS="-C target-cpu=znver2"`, `CARGO_PROFILE_RELEASE_LTO=fat`, `codegen-units=1`, `panic=abort` |
| Active ASM level | `avx2` (`max_level=avx2`, `mode=auto`; `avx=true avx2=true fma=true bmi2=true adx=true parallel=true`) |

Machine-readable output of `telemetry --json --max-digits 10000000 --cap 5.0` is stored in [`telemetry_v4.0.0_ryzen5_4600h_win11.json`](telemetry_v4.0.0_ryzen5_4600h_win11.json) (48 points, schema 2).

## 2. Native Rust Kernels (`telemetry.exe --max-digits 10000000 --cap 5.0`)

Values below are taken directly from `telemetry_v4.0.0_ryzen5_4600h_win11.json`, alongside the official Python-wheel kernel boundary comparison on the same host and the Linux `i5-10300H` reference from [`telemetry_v4.0.0.md`](telemetry_v4.0.0.md).

| Kernel | Size | Pure Rust `znver2` (ms) | FNV-1a fingerprint | Python wheel `ceexp_core` (ms) | Linux `i5-10300H` kernel (ms) | Python boundary overhead |
| :--- | ---: | ---: | :--- | ---: | ---: | ---: |
| `zeta_em_cold` | `3,000` | `754.11` | `7615a59d461aea49` | `782.0` | — | `1.04×` |
| `zeta_em_warm` | `3,000` | `382.13` | `7615a59d461aea49` | — | `401.6` | — |
| `rad_batch` | `2,000,000` | `8.38` | `c54c406b8e481321` | `50.2` | `7.8` | `5.99×` |
| `modular_thermometer` | `200,000` | `61.43` | `fa120a92c9cece09` | `69.7` | `73.6` | `1.13×` |
| `primes_up_to` | `100,000,000` | `23.97` | `fbfb65f130306c51` | `115.4` | `35.1` | `4.81×` |
| `pi_interval` | `1,000,000` bits | `140.96` | `006f9f77c0856c1c` | `150.0` (warm) | `131.3` | `1.06×` |
| `certify_rec_cf` | `100,000` | `36.33` | `6f582fd3ff81b4a9` | `194.0` | `34.6` | `5.34×` |
| `power_residue_batch` | `500,000` | `3.02` | `8593c1fd58ab885d` | `15.0` | `4.0` | `4.96×` |

> Note: Exact millisecond figures in the table above are from the first standalone `telemetry.exe` run; the companion JSON file records a subsequent `--json` invocation on the same machine (all 48 FNV-1a fingerprints are identical across both runs and match `telemetry_v4.0.0.md` up to `10^6` digits).

## 3. `ceexp_core::bigint::Int` Scaling (`10^3` to `10^7` digits, Pure Rust `znver2`)

Empirical scaling exponents $\alpha$ ($T \propto D^\alpha$) reveal the transition from Karatsuba / Toom-3 to parallel 3-prime NTT, the monotonic rise in `sqr / mul` (`0.640 → 0.786`), and an L3 cache cliff (`8 MB`) in `conv` between `1M` and `10M` digits:

| Operation | `1,000` (ms) | `10,000` (ms) | `100,000` (ms) | `1,000,000` (ms) | `10,000,000` (ms) | $\alpha$ (`1k→10k` / `10k→100k` / `100k→1M` / `1M→10M`) |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| `conv` | `0.0001` | `0.0004` | `0.0040` | `0.0518` | `2.0318` | `0.56 / 1.00 / 1.11 / 1.59` |
| `mul` | `0.0013` | `0.0438` | `0.8313` | `7.4641` | `65.5633` | `1.53 / 1.28 / 0.95 / 0.94` |
| `sqr` | `0.0009` | `0.0280` | `0.6009` | `5.7002` | `51.5025` | `1.52 / 1.33 / 0.98 / 0.96` |
| `divrem` | `0.0023` | `0.0915` | `3.0492` | `54.7796` | `681.2291` | `1.60 / 1.52 / 1.25 / 1.09` |
| `gcd` | `0.0160` | `0.6014` | `19.5571` | `462.7006` | `6,990.3760` | `1.58 / 1.51 / 1.37 / 1.18` |
| `isqrt` | `0.0022` | `0.0625` | `2.6808` | `48.3282` | `642.7722` | `1.46 / 1.63 / 1.26 / 1.12` |
| `from_dec` | `0.0009` | `0.0611` | `2.1506` | `33.1642` | `520.4183` | `1.86 / 1.55 / 1.19 / 1.20` |
| `to_dec` | `0.0054` | `0.1313` | `4.1351` | `104.1764` | `2,140.0422` | `1.39 / 1.50 / 1.40 / 1.31` |

`sqr / mul` ratio: `0.666` (`1k`), `0.640` (`10k`), `0.723` (`100k`), `0.764` (`1M`), `0.786` (`10M`).

## 4. `ceexp-core` Wheel Benchmarks & Parity (Windows 11, Python `3.12.10`)

### 4.1 Verified 10M-digit Copeland–Erdős full-prefix certification (`CEEXP_ASM_MODE=avx2`)

| Workload | Wall (s) | Terms | Peak RSS (MiB) | SHA-256 prefix | Status |
| :--- | ---: | ---: | ---: | :--- | :--- |
| `copeland_erdos_digits(10M)` | `0.040` | `10,000,000` digits | `49.1` | `41ab39b5073a` | Verified |
| `engel` (10M full-prefix) | `4.739` | `6,799` | `96.4` | `464c409c1207` | Verified |
| `pierce` (10M full-prefix) | `4.752` | `6,787` | `96.2` | `16a877e29231` | Verified |
| `continued_fraction` (10M full-prefix) | `15.502` | `9,701,394` | `227.7` | `8a789c05e641` | Verified |
| `luroth` (10M full-prefix) | `11.039` | `11,254,679` | `205.8` | `198f36130a81` | Verified |

### 4.2 Extended-scale certified runs & streaming (`out-of-core` to SSD)

| Workload | Wall (s) | Result | Peak RSS (MiB) | Notes |
| :--- | ---: | :--- | ---: | :--- |
| `engel` (25M full-prefix) | `14.681` | `10,749` terms | `190.0` | `terms / √D = 2.1498` (theory `2.14597`) |
| `pierce` (25M full-prefix) | `14.673` | `10,713` terms | `193.3` | `terms / √D = 2.1426` (theory `2.14597`) |
| `continued_fraction` (40M full-prefix) | `77.00` | `38,800,446` terms | `822.6` | `terms / D = 0.97001` (Gauss–Kuzmin `0.97027`) |
| `luroth` (55M full-prefix) | `75.36` | `61,887,923` terms | `973.0` | `terms / D = 1.12523` (`ln 10 / H_L = 1.12525`) |
| `PrimeStream(10^9)` → SSD | `2.47` | `50,847,534` primes (`last = 999,999,937`) | `54.8` | `194.0 MiB` binary, `0 MiB` swap |
| Copeland–Erdős `10^9` digits → SSD | `20.60` | `1,000,000,000` digits (`sha=4fe7998bb3d6dc19`) | `83.8` | `953.7 MiB` (`57` flushes), `0 MiB` swap |
| `pi_interval(256M bits)` | `91.81` | `77,063,678` decimal digits | `2,266.5` | `29.7 MiB` Windows pagefile spill |
| `zeta_interval(3, 15,000)` | `84.294` | `15,000` digits | `360.4` | Empirical scaling $\alpha \approx 2.81\text{–}3.11$ |

### 4.3 Multi-process `rayon` oversubscription finding (`pi_interval(1M bits)`, 4 rounds/proc)

| Configuration | Total threads | Wall (s) | Sum CPU (s) | Aggregate throughput |
| :--- | ---: | ---: | ---: | ---: |
| `1 × rayon=1` | `1` | `0.661` | `0.66` (`0.99×`) | `6.05 Mbits/s` |
| `6 × rayon=1` | `6` | `0.783` | `4.55` (`5.81×`) | `30.65 Mbits/s` |
| `12 × rayon=1` | `12` | `1.281` | `13.78` (`10.76×`) | **`37.46 Mbits/s`** (`+13.7%` vs `rayon=12`) |
| `12 × rayon=12` | `144` | `1.457` | `15.75` (`10.81×`) | `32.94 Mbits/s` |

When running parallel Python worker processes against `ceexp-core`, setting `RAYON_NUM_THREADS=1` prevents per-process thread-pool oversubscription, raising aggregate throughput by `+13.7%` while reducing total CPU time by `−12.5%`.

### 4.4 180.75 s sustained 12-thread pure-Rust mix (`RAYON_NUM_THREADS=1`, `znver2`)

With 6 threads running `power_residue_batch(10^15, 500k)`, 3 threads streaming `sieve::Primes` (`≤ 10^8`), and 3 threads alternating `pi_interval(2M bits)` and `rad_batch(1M)`:

- `sieve::Primes` (`≤ 10^8`): **`94,147,936,155` primes** (`520.88 Mprimes/s`, `-3.6%` thermal drift from `540.4 → 520.9 Mprimes/s`) — zero heap allocation inside the wheel-30 loop keeps it resident in L1/L2 cache.
- `power_residue_batch(10^15)`: **`6,202,000,000` ops** (`34.31 Mops/s`, `-3.1%` drift from `35.4 → 34.3 Mops/s`) — drops from `140.08 Mops/s` (single call) due to repeated 4 MiB `Vec<u64>` allocations contending on the Windows UCRT allocator + dual-channel DDR4 bandwidth.
- `pi_interval`: **`60,000,000` bits** (`18.06M` decimal digits) + **`27,000,000`** radicals.

### 4.5 Empirical modular-thermometer observation (`[emp]`)

On `[10^12 + 1, 10^12 + 200,000]` with `base = 2` (`power_residue_window`):

- `2^n ≡ 2 (mod n)` yields `7,243` hits: all `7,243` pass `is_probable_prime` (`0` base-2 Fermat pseudoprimes), closely matching the PNT estimate `200,000 / ln(10^12) ≈ 7,238`.
- Mean normalized residue `avg((2^n mod n) / n)` is `0.4376` (even) and `0.4309` (odd), showing the expected downward bias below `0.5000` (`−13.2%`).
