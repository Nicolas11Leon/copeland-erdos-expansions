# Backlog Maestro `ceexp v4.0.0`: Motor Matemático 100 % Propio + Ensamblador Quirúrgico

- **Estado:** Aprobado por el autor (2026-12-14)
- **Milestone GitHub:** `v4.0.0` (#3) · **Label:** `v4.0-asm`
- **Épicas GitHub:** `#284`–`#289` · **Tickets atómicos:** `#290`–`#310`
- **Línea base real:** `ceexp 3.0.1` + `ceexp-core 3.0.1` publicados en PyPI (commit `d37fbc7` en `main`, 5 ruedas reproducibles + `wasm32`).

### Decisiones Arquitectónicas Aprobadas
1. **Cero dependencias matemáticas externas en `ceexp_core`:** eliminar `dashu-int` (y sus 4 sub-crates `dashu-base`, `num-modular`, `cfg-if`, `static_assertions`) reemplazando toda la capa inferior de [`rust/ceexp_core/src/bigint.rs`](../../rust/ceexp_core/src/bigint.rs) por un motor multi-limb 100 % propio. Con `--no-default-features` (`wasm32`), `ceexp_core` tendrá **0 dependencias externas**.
2. **Aislamiento total de `unsafe` en `rust/ceexp_asm`:** todo `core::arch::asm!` e intrínsecos SIMD viven en un crate interno de workspace con **0 dependencias** (`#![deny(unsafe_op_in_unsafe_fn)]`, `#![warn(clippy::undocumented_unsafe_blocks)]`), dispatch en runtime mediante `OnceLock` + CPUID / `getauxval` (nunca `-C target-cpu=native`) y espejo escalar seguro en Rust, preservando `#![forbid(unsafe_code)]` en los 22 módulos de [`ceexp_core`](../../rust/ceexp_core/src/lib.rs).
3. **Alcance SIMD completo desde `v4.0.0`:** `x86_64` (`ADX`/`BMI2`, `AVX2`, **`AVX-512IFMA`**, `SHA-NI`) + `aarch64` (`mul`/`umulh`/`adds`/`adcs`, `NEON`, `ARMv8 Crypto`) + espejo `scalar` portable (`wasm32` / Miri / CPUs antiguas).
4. **Paridad bit-a-bit inquebrantable:** 0 discrepancias contra Python `stdlib` y `gmpy2`, las 16 suites de verificación de los Papers 1–17 idénticas en SHA-256, ruedas reproducibles en las 5 plataformas y `wasm32` en verde.

---

## 0. Telemetría Real de Línea Base (`v3.0.1`) y Objetivos `v4.0.0`

Mediciones obtenidas sobre las ruedas PyPI `ceexp 3.0.1` + `ceexp-core 3.0.1` (Linux `x86_64`, Python 3.12.3):

| Prioridad | Carga de trabajo (Telemetría `v3.0.1`) | Medido `v3.0.1` | Causa raíz verificada en código | Meta `v4.0.0` | Ganancia objetivo |
| :--- | :--- | ---: | :--- | ---: | ---: |
| **#1** | `zeta_interval(3, digits=3000)` | **`1.9824 s`** | `dashu-int` + Euler–Maclaurin $O(D^3)$ + copia byte-a-byte en [`zeta.rs`](../../rust/ceexp_core/src/zeta.rs) | **`<= 0.08 s`** | **~25×** |
| **#2** | `rad_window(1..2_000_000)` | **`0.7387 s`** | Factorización individual (trial + Pollard-Brent) por término en [`operators.rs`](../../rust/ceexp_core/src/operators.rs) | **`<= 0.04 s`** | **~18×** |
| **#3** | `modular_thermometer(10^12+1..+200k)` | **`0.4735 s`** | Árbol de productos exactos sobre `dashu-int` en [`analyzers.rs`](../../rust/ceexp_core/src/analyzers.rs) + modexp escalar | **`<= 0.09 s`** | **~5×** |
| **#4** | `primes_up_to(100_000_000)` | **`0.4912 s`** | Criba impar (2× ancho de banda vs wheel-30) sin estampado SIMD en [`sieve.rs`](../../rust/ceexp_core/src/sieve.rs) | **`<= 0.14 s`** | **~3.5×** |
| **#5** | `pi_interval(1_000_000 bits)` (~301k díg.) | **`0.4248 s`** | Multiplicación y división grande en `dashu-int` (2–6× detrás de GMP a $10^6$ díg.) | **`<= 0.12 s`** | **~3.5×** |
| **#6** | `certify_rational_interval(CE_100k, cf)` | **`0.2189 s`** | División/GCD grande en `dashu-int` + pasos Lehmer escalares | **`<= 0.06 s`** | **~3.6×** |
| **#7** | `power_residue_window(10^12+1..+500k)` | **`0.1196 s`** | Montgomery 64-bit escalar (1 carril por núcleo) | **`<= 0.035 s`** | **~3.4×** |

---

## 1. Arquitectura de `v4.0.0`

```mermaid
flowchart TD
    PY["Python API (ceexp 4.0)\nValidacion, dataclasses, JSON, oraculo stdlib"] --> PYO3["rust/ceexp_py (PyO3 abi3-py311)\nLiberacion del GIL (py.detach)"]
    PYO3 --> CORE["rust/ceexp_core (#![forbid(unsafe_code)])\n22 modulos matematicos + 0 deps matematicas externas"]

    CORE --> BIGINT["bigint.rs + bigint/* (Motor Int 100 % Propio)\nSSO 1-limb -> Basecase -> Karatsuba -> Toom-3 -> NTT-3p\nBurnikel-Ziegler div -> Lehmer/Half-GCD -> Zimmermann isqrt"]
    CORE --> HOT["Kernels calientes de dominio\nsieve (wheel-30), operators (SPF/Mont), zeta, expansions, sha256"]

    BIGINT --> ASM["rust/ceexp_asm (Crate interno aislado, 0 deps)\nOnceLock CPUID / getauxval runtime dispatch"]
    HOT --> ASM

    ASM -->|"x86_64: adx + bmi2 + avx2 (+ avx512ifma / sha)"| X86["arch/x86_64/*.rs\nmulx/adcx/adox, AVX-512IFMA, AVX2 4-lane Mont,\nAVX2 wheel-30 & ASCII, SHA-NI"]
    ASM -->|"aarch64: neon (+ sha2)"| ARM["arch/aarch64/*.rs\nmul/umulh/adds/adcs, NEON 2-lane Mont,\nNEON wheel-30 & ASCII, ARMv8 Crypto"]
    ASM -->|"wasm32 / CPU antigua / CEEXP_ASM_MODE=scalar"| SCALAR["scalar.rs (100 % Safe Rust)\nReferencia canonica para Miri y proptest"]
```

---

## 2. Mapa de Épicas y Tickets en GitHub (`#284`–`#310`)

```mermaid
flowchart LR
    E0["#284 E0: Fundacion,\nSync qa y ceexp_asm\n(#290 - #292)"] --> E1["#285 E1: Kernels ASM\nBase Multi-Limb\n(#293 - #295)"]
    E1 --> E2["#286 E2: BigInt Propio\nCore + Subcuadratico\n(#296 - #299)"]
    E2 --> E3["#287 E3: Div, GCD, Raices,\nRadix y Retiro dashu\n(#300 - #303)"]
    E1 --> E4["#288 E4: Aceleracion de los\n4 Hotspots + SHA/SIMD\n(#304 - #307)"]
    E3 --> E4
    E4 --> E5["#289 E5: Rigor Extremo,\nQEMU/Miri y Release 4.0\n(#308 - #310)"]
```

### Épica 0 — Fundación Arquitectónica, Sync `qa` y Crate Aislado `ceexp_asm` (`#284`)
| Ticket | Issue | Título | Dependencias |
| :--- | :---: | :--- | :--- |
| **`A0.1`** | `#290` | Sync `qa` con `main` (`v3.0.1`), harness de telemetría `v4.0` y ADRs `0011`/`0012` | — |
| **`A0.2`** | `#291` | Crear crate interno `rust/ceexp_asm` (0 deps) con dispatch `OnceLock` y feature `asm` | `#290` |
| **`A0.3`** | `#292` | Puerta CI para `ceexp_asm`: Miri, QEMU CPU-downgrade y `proptest` diferencial | `#291` |

### Épica 1 — Kernels Base Multi-Limb en Ensamblador Quirúrgico (`#285`)
| Ticket | Issue | Título | Dependencias |
| :--- | :---: | :--- | :--- |
| **`A1.1`** | `#293` | Kernels ASM lineales multi-limb: `add_n`, `sub_n`, `addmul_1`, `submul_1` y `mul_1` (`mulx`/`adcx`/`adox` + `aarch64`) | `#291`, `#292` |
| **`A1.2`** | `#294` | Basecase de multiplicación y cuadrado (`mul_basecase`, `sqr_basecase`) + ruta `AVX-512IFMA` | `#293` |
| **`A1.3`** | `#295` | Shifts multi-limb en ASM (`shl_bits`/`shr_bits`), `divrem_1` de Granlund–Montgomery y `divexact_by3` | `#293` |

### Épica 2 — Motor `BigInt` 100 % Propio: SSO y Multiplicación Subcuadrática (`#286`)
| Ticket | Issue | Título | Dependencias |
| :--- | :---: | :--- | :--- |
| **`A2.1`** | `#296` | Estructura `BigInt` propia con SSO (1-limb sin heap), suma/resta/bits y guarda `MAX_BITS` | `#293`, `#295` |
| **`A2.2`** | `#297` | Multiplicación y cuadrado Karatsuba con *scratch workspace* único (0 allocs en recursión) | `#294`, `#296` |
| **`A2.3`** | `#298` | Multiplicación Toom-Cook 3-way (`toom33`, `toom32` y `sqr_toom3`) | `#295`, `#297` |
| **`A2.4`** | `#299` | Multiplicación NTT 3-primos de 64 bits (butterflies SIMD) + CRT de Garner ($10^5 \dots 10^8$ dígitos) | `#298` |

### Épica 3 — División, GCD, Raíces, Radix SIMD y Retiro Definitivo de `dashu-int` (`#287`)
| Ticket | Issue | Título | Dependencias |
| :--- | :---: | :--- | :--- |
| **`A3.1`** | `#300` | División completa: Knuth D, Burnikel–Ziegler subcuadrática y `div_exact` de Jebelean | `#295`, `#299` |
| **`A3.2`** | `#301` | GCD (Stein + Lehmer $2\times 2$ + Half-GCD), `isqrt` Karatsuba, `iroot_floor` y `pow_mod` Montgomery | `#300` |
| **`A3.3`** | `#302` | Conversión radix subcuadrática + parsing/formatting ASCII en AVX2/NEON | `#300` |
| **`A3.4`** | `#303` | Switch completo de `bigint.rs` al motor propio y eliminación definitiva de `dashu-int` | `#300`, `#301`, `#302` |

### Épica 4 — Aceleración Quirúrgica de los 4 Hotspots + Half-GCD y SHA Hardware (`#288`)
| Ticket | Issue | Título | Dependencias |
| :--- | :---: | :--- | :--- |
| **`A4.1`** | `#304` | Hotspot #1 (`zeta.rs`): `mul_add_limbs` en ASM, cero copias y aceleración de `zeta_interval` (`<= 0.08 s`) | `#293`, `#303` |
| **`A4.2`** | `#305` | Hotspot #2 (`operators.rs`): Criba SPF/radical segmentada en L1 para `rad_window` y `rad_batch` (`<= 0.04 s`) | `#303` |
| **`A4.3`** | `#306` | Hotspot #3 (`operators.rs` + `analyzers.rs`): Montgomery SIMD 4-lane AVX2 / 2-lane NEON y hojas `u128` (`<= 0.09 s`) | `#293`, `#303` |
| **`A4.4`** | `#307` | Hotspot #4 (`sieve.rs` wheel-30 + SIMD `<= 0.14 s`), Half-GCD $2\times 2$ en `expansions.rs` y SHA-256 Hardware | `#301`, `#303` |

### Épica 5 — Rigor Extremo, Calibración, Poda y Release `v4.0.0` en PyPI (`#289`)
| Ticket | Issue | Título | Dependencias |
| :--- | :---: | :--- | :--- |
| **`A5.1`** | `#308` | Campaña de rigor extremo: Miri, ASan/UBSan, `cargo-fuzz` ($10^7$ iter.) y matriz QEMU | `#304`–`#307` |
| **`A5.2`** | `#309` | Calibración empírica de umbrales (`x86_64`/`aarch64`), tablas oficiales y poda total de código muerto | `#308` |
| **`A5.3`** | `#310` | Release `v4.0.0`: `ADR-0013`, sync versiones/certificados, ruedas reproducibles y publicación en PyPI | `#309` |

---

## 3. Phase-Gates de Salida (Modelo Estricto)

| Gate | Cierre | Condición obligatoria de aprobación |
| :--- | :---: | :--- |
| **G-E0** | `#284` | `ceexp_asm` creado, `#![forbid(unsafe_code)]` intacto en `ceexp_core`, `wasm32` compila con `-D warnings`, Miri + QEMU activos en CI. |
| **G-E1** | `#285` | `addmul_1` (`mulx`/`adcx`/`adox` + `aarch64`), `mul_basecase`/`sqr_basecase` (+ `AVX-512IFMA`) y `divrem_1` pasan 100k casos `proptest` bit-a-bit y superan $\ge 2.2\times$ al escalar. |
| **G-E2** | `#286` | Motor `Int` propio con SSO + Karatsuba + Toom-3 + NTT 3-primos iguala bit-a-bit a `dashu-int`/`gmpy2` hasta $10^7$ dígitos y baja `mul(10^6)` a $\le 25\text{ ms}$. |
| **G-E3** | `#287` | **`dashu-int` eliminado al 100 %** de `Cargo.toml` y `Cargo.lock`; `ceexp_core --no-default-features` tiene **0 dependencias externas**; 16/16 papers pasan bit-a-bit. |
| **G-E4** | `#288` | Los 4 hotspots cumplen meta (`zeta(3,3000) <= 0.08 s`, `rad_window(2M) <= 0.04 s`, `thermometer(200k) <= 0.09 s`, `primes(100M) <= 0.14 s`) con 0 regresiones. |
| **G-E5** | `#289` | Fuzzing $10^7$ iter., Miri, ASan, QEMU, ruedas reproducibles en 5 plataformas y `ceexp 4.0.0` + `ceexp-core 4.0.0` en vivo en PyPI. |
