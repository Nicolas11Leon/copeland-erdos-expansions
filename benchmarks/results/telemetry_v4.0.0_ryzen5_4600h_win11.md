# Windows 11 / AMD Ryzen 5 4600H (Zen 2) Telemetry — `ceexp v4.0.0`

Empirical cross-platform telemetry for `ceexp v4.0.0` / `ceexp-core v4.0.0` (native contract `10`) on Windows 11 Home Single Language, AMD Ryzen 5 4600H (Zen 2, 6 cores / 12 logical threads, 3 MB L2 / 8 MB L3, 7.37 GiB RAM).

All **48/48 FNV-1a fingerprints** and **10M-digit SHA-256 checksums** match `benchmarks/results/telemetry_v4.0.0.json`, an independent Linux `i5-10300H` `telemetry --max-digits 10000000` run, and `benchmarks/stress_10m_and_wheel.py` bit for bit (`40/40` overlapping points verified against `telemetry_v4.0.0.json`, `8/8` `10^7`-digit points verified on Linux).

## 1. Environment

| Component | Details |
| :--- | :--- |
| CPU | AMD Ryzen 5 4600H (Zen 2, `6C/12T`, `bmi2`, `adx`, `avx2`, `fma`) |
| OS | Windows 11 Home Single Language (`x86_64-windows`) |
| Python | `3.12.10` (`ceexp-core==4.0.0` official `win_amd64` wheel, `gmpy2==2.3.2`) |
| Pure Rust toolchain | `rustc 1.100.1` (`stable-x86_64-pc-windows-gnu`), WinLibs GCC `16.2.0` MinGW-w64 UCRT |
| Native build flags | `RUSTFLAGS="-C target-cpu=znver2"`, `CARGO_PROFILE_RELEASE_LTO=fat`, `codegen-units=1`, `panic=abort` |
| Active ASM level | `avx2` (`max_level=avx2`, `mode=auto`; `parallel=true`) |

Machine-readable output of `telemetry.exe --json --max-digits 10000000 --cap 5.0` is stored in [`telemetry_v4.0.0_ryzen5_4600h_win11.json`](telemetry_v4.0.0_ryzen5_4600h_win11.json) (48 points, schema 2). Tables 2 and 3 below are rendered directly from that JSON file with no manual transcription.

## 2. Native Rust Kernels (`telemetry.exe --json --max-digits 10000000 --cap 5.0`)

Single-run descriptive Python-wheel timings (Windows 11, `CEEXP_ASM_MODE=avx2`, calling `ceexp_core` directly for `rad_batch`, `modular_thermometer`, `primes_up_to`, `pi_interval`, and `power_residue_batch`, and `ceexp` for `zeta_em_cold` and `certify_rec_cf`) are shown alongside the pure-Rust kernel values from `telemetry_v4.0.0_ryzen5_4600h_win11.json` and the Linux `i5-10300H` reference from `telemetry_v4.0.0.json`:

| Kernel | Size | Pure Rust `znver2` (ms) | FNV-1a fingerprint | Python wheel (ms) | Linux `i5-10300H` kernel (ms) | Wheel / Pure Rust |
| :--- | ---: | ---: | :--- | ---: | ---: | ---: |
| `zeta_em_cold` | `3,000` | `792.44` | `7615a59d461aea49` | `782.0` (cold) | `712.38` | `0.99×` |
| `zeta_em_warm` | `3,000` | `381.29` | `7615a59d461aea49` | — | `401.63` | — |
| `rad_batch` | `2,000,000` | `8.54` | `c54c406b8e481321` | `50.2` | `7.85` | `5.88×` |
| `modular_thermometer` | `200,000` | `59.95` | `fa120a92c9cece09` | `69.7` | `73.60` | `1.16×` |
| `primes_up_to` | `100,000,000` | `24.77` | `fbfb65f130306c51` | `115.4` | `35.12` | `4.66×` |
| `pi_interval` | `1,000,000 bits` | `144.20` | `006f9f77c0856c1c` | `150.0` (warm) | `131.28` | `1.04×` |
| `certify_rec_cf` | `100,000` | `35.30` | `6f582fd3ff81b4a9` | `194.0` | `34.57` | `5.50×` |
| `power_residue_batch` | `500,000` | `3.06` | `8593c1fd58ab885d` | `15.0` | `3.96` | `4.90×` |

## 3. `ceexp_core::bigint::Int` Scaling (`10^3` to `10^7` digits, Pure Rust `znver2`)

Generated directly from `telemetry_v4.0.0_ryzen5_4600h_win11.json`. Empirical exponents $\alpha$ are computed as $\alpha = \ln(T_{i+1}/T_i) / \ln(D_{i+1}/D_i)$:

| Operation | `1,000` (ms) | `10,000` (ms) | `100,000` (ms) | `1,000,000` (ms) | `10,000,000` (ms) | $\alpha$ (`1k→10k` / `10k→100k` / `100k→1M` / `1M→10M`) |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| `conv` | `0.0001` | `0.0004` | `0.0041` | `0.0460` | `2.1445` | `0.57 / 1.00 / 1.05 / 1.67` |
| `mul` | `0.0013` | `0.0438` | `0.8358` | `7.5440` | `65.02` | `1.53 / 1.28 / 0.96 / 0.94` |
| `sqr` | `0.0009` | `0.0280` | `0.5627` | `5.6902` | `50.08` | `1.52 / 1.30 / 1.00 / 0.94` |
| `divrem` | `0.0023` | `0.0915` | `3.0475` | `54.03` | `691.01` | `1.60 / 1.52 / 1.25 / 1.11` |
| `gcd` | `0.0159` | `0.6246` | `19.39` | `463.63` | `6,816.59` | `1.59 / 1.49 / 1.38 / 1.17` |
| `isqrt` | `0.0022` | `0.0647` | `2.6002` | `49.37` | `649.21` | `1.48 / 1.60 / 1.28 / 1.12` |
| `from_dec` | `0.0008` | `0.0609` | `2.1711` | `34.35` | `568.58` | `1.86 / 1.55 / 1.20 / 1.22` |
| `to_dec` | `0.0055` | `0.1320` | `4.0981` | `105.03` | `2,193.30` | `1.38 / 1.49 / 1.41 / 1.32` |

`sqr / mul` ratio (derived directly from JSON): `0.667` (`1k`), `0.639` (`10k`), `0.673` (`100k`), `0.754` (`1M`), `0.770` (`10M`).

## 4. Python-Wheel & Extended-Scale Measurements (Windows 11, Python `3.12.10`)

> **Methodology note:** All timings in Sections 4.1–4.4 are **single-run descriptive measurements** (no A/A control or multi-round median) on a laptop host with background desktop applications present. Each workload ran in an isolated subprocess with `CEEXP_ASM_MODE=avx2`.

### 4.1 Explicit `CEEXP_BACKEND=rust` vs. `CEEXP_BACKEND=gmpy2` at `10,000,000` digits

To avoid the `CEEXP_BACKEND=auto` dispatch threshold in `src/ceexp/expansions.py` (`_NATIVE_GMPY2_MAX_BITS`), each row below sets `CEEXP_BACKEND` explicitly on pre-generated `10,000,000`-digit Copeland–Erdős input (`copeland_erdos_digits(10_000_000)`, `SHA-256 = 41ab39b5073a…`). All 8 runs match `benchmarks/stress_10m_and_wheel.py` bit for bit:

| Expansion (10M digits) | Terms | `rust` wall (s) | `rust` RSS (MiB) | `gmpy2` wall (s) | `gmpy2` RSS (MiB) | `gmpy2 / rust` | SHA-256 prefix |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `engel` | `6,799` | `5.110` | `177.2` | `4.790` | `93.8` | `0.94×` | `464c409c1207` |
| `pierce` | `6,787` | `5.042` | `177.6` | `4.729` | `93.6` | `0.94×` | `16a877e29231` |
| `continued_fraction` | `9,701,394` | `12.267` | `519.6` | `15.512` | `226.2` | `1.26×` | `8a789c05e641` |
| `luroth` | `11,254,679` | `7.359` | `602.1` | `11.075` | `203.9` | `1.50×` | `198f36130a81` |

On Windows 11 / Zen 2, explicit `CEEXP_BACKEND=rust` outperforms `gmpy2 2.3.2` by **`1.26×` on `continued_fraction`** and **`1.50×` on `luroth`** at `10M` digits (trading higher peak RSS: `519.6` vs. `226.2 MiB` and `602.1` vs. `203.9 MiB`), while `gmpy2` remains slightly faster and lighter in memory on `engel` and `pierce`.

### 4.2 Extended-scale runs & streaming (`out-of-core` to SSD)

> **Backend clarification:** The `engel`, `pierce`, `continued_fraction`, and `luroth` rows below were executed with **`CEEXP_BACKEND=auto`** while `gmpy2 2.3.2` was installed; because inputs exceed `_NATIVE_GMPY2_MAX_BITS` (`2^16` / `2^18` / `2^21` bits), those four runs dispatched to **`gmpy2`** (whereas `PrimeStream`, `pi_interval`, and `zeta_interval` ran on `ceexp-core` Rust kernels).

| Workload | Backend executed | Wall (s) | Result | Peak RSS (MiB) | Notes |
| :--- | :--- | ---: | :--- | ---: | :--- |
| `engel` (25M full-prefix) | `gmpy2` (`auto`) | `14.681` | `10,749` terms | `190.0` | `terms / √D = 2.1498` (theory `2.14597`) |
| `pierce` (25M full-prefix) | `gmpy2` (`auto`) | `14.673` | `10,713` terms | `193.3` | `terms / √D = 2.1426` (theory `2.14597`) |
| `continued_fraction` (40M full-prefix) | `gmpy2` (`auto`) | `77.00` | `38,800,446` terms | `822.6` | `terms / D = 0.97001` (Gauss–Kuzmin `0.97027`) |
| `luroth` (55M full-prefix) | `gmpy2` (`auto`) | `75.36` | `61,887,923` terms | `973.0` | `terms / D = 1.12523` (`ln 10 / H_L = 1.12525`) |
| `PrimeStream(10^9)` → SSD | `rust` (`ceexp_core`) | `2.47` | `50,847,534` primes (`last = 999,999,937`) | `54.8` | `194.0 MiB` binary, `0 MiB` swap |
| Copeland–Erdős `10^9` digits → SSD | `rust` (`PrimeStream`) | `20.60` | `1,000,000,000` digits (`sha=4fe7998bb3d6dc19`) | `83.8` | `953.7 MiB` (`57` flushes), `0 MiB` swap |
| `pi_interval(256M bits)` | `rust` (`ceexp_core`) | `91.81` | `77,063,678` decimal digits | `2,266.5` | `29.7 MiB` Windows pagefile spill |
| `zeta_interval(3, 15,000)` | `rust` (`ceexp_core`) | `84.294` | `15,000` digits | `360.4` | Empirical scaling $\alpha \approx 2.81\text{–}3.11$ |

### 4.3 Multi-process `rayon` oversubscription (`ceexp_core.pi_interval(1_000_000)`, 4 rounds/proc)

Reproduced via `ProcessPoolExecutor` with `CEEXP_ASM_MODE=avx2` and `RAYON_NUM_THREADS` set per worker before importing `ceexp_core`:

| Configuration | Total threads | Wall (s) | Sum CPU (s) | Aggregate throughput |
| :--- | ---: | ---: | ---: | ---: |
| `1 × rayon=1` | `1` | `0.661` | `0.66` (`0.99×`) | `6.05 Mbits/s` |
| `6 × rayon=1` | `6` | `0.783` | `4.55` (`5.81×`) | `30.65 Mbits/s` |
| `12 × rayon=1` | `12` | `1.281` | `13.78` (`10.76×`) | **`37.46 Mbits/s`** (`+13.7%` vs. `rayon=12`) |
| `12 × rayon=12` | `144` | `1.457` | `15.75` (`10.81×`) | `32.94 Mbits/s` |

Setting `RAYON_NUM_THREADS=1` per worker prevents per-process thread-pool oversubscription, raising aggregate throughput by `+13.7%` while reducing total CPU time by `−12.5%`.

### 4.4 180.75 s sustained 12-thread pure-Rust mix (`RAYON_NUM_THREADS=1`, `znver2`)

Compiled with `RUSTFLAGS="-C target-cpu=znver2"`, `CARGO_PROFILE_RELEASE_LTO=fat`, `panic=abort`, and invoked with `RAYON_NUM_THREADS=1` using 6 threads running `operators::power_residue_batch(10^15, 500k)`, 3 threads streaming `sieve::Primes` (`≤ 10^8`), and 3 threads alternating `constants::pi_interval(2M bits)` and `operators::rad_batch(1M)`:

- `sieve::Primes` (`≤ 10^8`): **`94,147,936,155` primes** (`520.88 Mprimes/s`, `−3.6%` drift from `540.4 → 520.9 Mprimes/s`).
- `operators::power_residue_batch(10^15)`: **`6,202,000,000` ops** (`34.31 Mops/s`, `−3.1%` drift from `35.4 → 34.3 Mops/s`) — drops from `140.08 Mops/s` (single call) under repeated 4 MiB `Vec<u64>` allocations across 6 threads on Windows UCRT.
- `constants::pi_interval`: **`60,000,000` bits** (`18.06M` decimal digits) + **`27,000,000`** radicals.

### 4.5 Empirical modular-thermometer observation (`[emp]`)

On `[10^12 + 1, 10^12 + 200,000]` with `base = 2` via `ceexp_core.power_residue_window(range(10**12 + 1, 10**12 + 200_001), 0, 200_000, 2)`:

- `2^n ≡ 2 (mod n)` yields `7,243` hits: all `7,243` pass `ceexp_core.is_probable_prime` (`0` base-2 Fermat pseudoprimes), closely matching the PNT estimate `200,000 / ln(10^12) ≈ 7,238`.
- Mean normalized residue `avg((2^n mod n) / n)` is `0.4376` (even) and `0.4309` (odd), showing the expected downward bias below `0.5000` (`−13.2%`).

## 5. Reproduction commands

```powershell
# Pure-Rust native telemetry JSON (Windows, MinGW-w64 GNU toolchain)
$env:RUSTFLAGS = "-C target-cpu=znver2"
$env:CARGO_PROFILE_RELEASE_LTO = "fat"
$env:CARGO_PROFILE_RELEASE_PANIC = "abort"
cargo build --manifest-path rust/Cargo.toml --release -p ceexp_core --example telemetry
.\rust\target\release\examples\telemetry.exe --json --max-digits 10000000 --cap 5.0 > benchmarks\results\telemetry_v4.0.0_ryzen5_4600h_win11.json

# Explicit backend comparison (10M digits, isolated subprocesses)
$env:CEEXP_BACKEND = "rust";  $env:CEEXP_ASM_MODE = "avx2"
python -c "import ceexp; d=ceexp.copeland_erdos_digits(10_000_000); print(len(ceexp.certified_interval(ceexp.luroth, d)))"
$env:CEEXP_BACKEND = "gmpy2"
python -c "import ceexp; d=ceexp.copeland_erdos_digits(10_000_000); print(len(ceexp.certified_interval(ceexp.luroth, d)))"
```
