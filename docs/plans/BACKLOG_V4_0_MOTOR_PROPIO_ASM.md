# Backlog Maestro `ceexp v4.0.0`: Motor Matemático 100 % Propio + Ensamblador Quirúrgico

- **Estado:** Aprobado por el autor (2026-12-14); **revisado el 2026-12-15** tras la telemetría medida de 3.0.1 (decisiones del autor en la sección 0.1).
- **Milestone GitHub:** `v4.0.0` (#3) · **Label:** `v4.0-asm`
- **Épicas GitHub:** `#284`–`#289` y `#315` (E0.5) · **Tickets atómicos:** `#290`–`#310` y `#312`–`#314`
- **Línea base real:** `ceexp 3.0.1` + `ceexp-core 3.0.1` (commit `d37fbc7` en `main`, 5 ruedas reproducibles + `wasm32`); telemetría en [`benchmarks/results/telemetry_v3.0.1.md`](../../benchmarks/results/telemetry_v3.0.1.md).
- **ADRs:** [ADR-0011](../adrs/0011-motor-bigint-propio-cero-dependencias.md) (motor `BigInt` propio) y [ADR-0012](../adrs/0012-crate-ceexp-asm-dispatch-runtime.md) (crate `ceexp_asm` y despacho en runtime).

### Decisiones Arquitectónicas Aprobadas
1. **Cero dependencias matemáticas externas en `ceexp_core`:** eliminar `dashu-int` (y sus 4 sub-crates `dashu-base`, `num-modular`, `cfg-if`, `static_assertions`) reemplazando toda la capa inferior de [`rust/ceexp_core/src/bigint.rs`](../../rust/ceexp_core/src/bigint.rs) por un motor multi-limb 100 % propio. Con `--no-default-features` (`wasm32`), `ceexp_core` dependerá solo del crate interno `ceexp_asm`.
2. **Aislamiento total de `unsafe` en `rust/ceexp_asm`:** todo `core::arch::asm!` e intrínsecos SIMD viven en un crate interno de workspace sin dependencias (`#![deny(unsafe_op_in_unsafe_fn)]`, `#![warn(clippy::undocumented_unsafe_blocks)]`), con despacho en runtime (`OnceLock` + `is_x86_feature_detected!` / `is_aarch64_feature_detected!` de `std`; nunca `-C target-cpu=native`) y espejo escalar seguro en Rust, preservando `#![forbid(unsafe_code)]` en `ceexp_core`.
3. **Alcance SIMD completo desde `v4.0.0`:** `x86_64` (`ADX`/`BMI2`, `AVX2`, **`AVX-512IFMA`**, `SHA-NI`) + `aarch64` (`mul`/`umulh`/`adds`/`adcs`, `NEON`, `ARMv8 Crypto`) + espejo `scalar` portable (`wasm32` / Miri / CPUs antiguas).
4. **Paridad bit a bit inquebrantable:** 0 discrepancias contra Python `stdlib` y `gmpy2`, las 16 suites de verificación de los Papers 1–17 idénticas en SHA-256, ruedas reproducibles en las 5 plataformas y `wasm32` en verde.

### 0.1 Revisión del 2026-12-15 (decisiones del autor)
1. **Épica nueva E0.5 (#315)** justo después de E0: las ganancias algorítmicas que no necesitan ensamblador ni el motor propio van primero (radicales #305, `power_residue` #312, rueda 30 #313, Bernoulli #314).
2. **Gate de no regresión obligatorio:** ningún PR deja nada más lento que `dashu-int` ni que 3.0.1 en ningún tamaño medido. Las metas numéricas de este documento son **objetivos**: cada PR documenta las cifras reales.
3. **Metas sobre el tiempo de kernel.** Las llamadas que devuelven listas mantienen su API; el coste de crear los `int` de Python (frontera) se mide aparte con `benchmarks/bench_v4_telemetry.py` y no cuenta para la meta.
4. **zeta solo con paridad:** no se cambia el algoritmo de `zeta_interval` (cambiaría los encierros y los certificados).
5. **AVX-512 IFMA y SHA-NI se quedan en 4.0.0**, probados con **Intel SDE** (no existen en la CPU de desarrollo, i5-10300H, ni los emula QEMU).
6. **Un PR por ticket**, apilados rama sobre rama, todos hacia `qa` y abiertos; el autor hace los merge. Las correcciones se propagan hacia arriba por merge, sin `force-push`.

---

## 0. Telemetría Real de Línea Base (`v3.0.1`) y Objetivos `v4.0.0`

Medido el 2026-12-15 con el arnés de #290 sobre `ceexp-core 3.0.1` compilado desde el árbol (Intel i5-10300H, 8 hilos, CPython 3.12.3). *Público* = llamada desde Python (`CEEXP_BACKEND=rust`); *kernel* = el mismo trabajo en Rust solo; *frontera* = público − kernel. En un portátil, diferencias menores a ~20 % son ruido.

| Prioridad | Carga de trabajo | Tabla original | Público | Kernel | Frontera | Causa medida | Objetivo `v4.0.0` (kernel) | Ticket |
| :--- | :--- | ---: | ---: | ---: | ---: | :--- | ---: | :---: |
| **#1** | `zeta_interval(3, digits=3000)` | 1,98 s | 1,97 s frío / 0,94 s caliente | 0,95 s (caliente) | ~0 | ~1,0 s tabla de Bernoulli (exacta) + ~0,94 s `Decimal` a 3000 díg. (fijado por paridad con libmpdec) | ≥ 2× en frío | #314, #304 |
| **#2** | `rad_window(1..2_000_000)` | 0,74 s | 0,52–0,63 s | 0,54 s | 0,05–0,09 s | factorización individual (Pollard–Brent) por término | ≤ 0,04 s | #305 |
| **#3** | `modular_thermometer(10^12+1..+200k)` | 0,47 s | 0,33 s | 0,33 s | ~0 | árbol de productos exactos de ~8·10^6 bits sobre `dashu-int` | ≤ 0,09 s | #306 |
| **#4** | `primes_up_to(100_000_000)` | 0,49 s | 0,35 s | 0,148 s | **0,20 s** | criba impar; la frontera (5,76 M de `int`) es el 57 % | ≤ 0,07 s | #313 |
| **#5** | `pi_interval(1_000_000 bits)` | 0,42 s | 0,41 s | 0,43 s | ~0 | multiplicación y división grandes de `dashu-int` | ≤ 0,12 s | E2–E3 |
| **#6** | `certify_rational_interval(CE_100k, cf)` | 0,22 s | 0,20 s | 0,076 s | **0,13 s** | Lehmer de un cociente por vez; el 63 % es Python | ≤ 0,06 s | #307 |
| **#7** | `power_residue_window(10^12+1..+500k)` | 0,12 s | 0,084 s | 0,078 s | 0,005 s | módulos **pares** por `u128 %` (3,2× más lentos que Montgomery) | ≤ 0,035 s | #312, #306 |

Operaciones de `Int` (`dashu-int` 0.6 a través de `ceexp_core::bigint::Int`, mismas entradas que ADR-0005) a 10^6 dígitos: `mul` 68 ms, `sqr` 41 ms, `divrem` 212 ms, **`gcd` 4,21 s** (cuadrático), `isqrt` 148 ms, `from_dec` 126 ms, `to_dec` 268 ms. Las cifras de GMP (ADR-0005) son objetivos, no gates (ADR-0011).

---

## 1. Arquitectura de `v4.0.0`

```mermaid
flowchart TD
    PY["Python API (ceexp 4.0)\nValidacion, dataclasses, JSON, oraculo stdlib"] --> PYO3["rust/ceexp_py (PyO3 abi3-py311)\nLiberacion del GIL (py.detach)"]
    PYO3 --> CORE["rust/ceexp_core (#![forbid(unsafe_code)])\nmodulos matematicos + 0 deps matematicas externas"]

    CORE --> BIGINT["bigint.rs + bigint/* (Motor Int 100 % Propio)\nSSO 1-limb -> Basecase -> Karatsuba -> Toom-3 -> NTT-3p\nKnuth D / Burnikel-Ziegler -> Lehmer/Half-GCD -> Zimmermann isqrt"]
    CORE --> HOT["Kernels calientes de dominio\nsieve (rueda 30), operators (criba de radicales, CRT/Montgomery), zeta, expansions, sha256"]

    BIGINT --> ASM["rust/ceexp_asm (Crate interno aislado, 0 deps)\nOnceLock + deteccion std en runtime"]
    HOT --> ASM

    ASM -->|"x86_64: adx + bmi2 + avx2 (+ avx512ifma / sha bajo SDE)"| X86["x86_64\nmulx/adcx/adox, AVX-512IFMA, SHA-NI"]
    ASM -->|"aarch64: neon (+ sha2)"| ARM["aarch64\nmul/umulh/adds/adcs, NEON, ARMv8 Crypto"]
    ASM -->|"wasm32 / CPU antigua / CEEXP_ASM_MODE=scalar"| SCALAR["scalar.rs (100 % Safe Rust)\nReferencia canonica para Miri y proptest"]
```

---

## 2. Mapa de Épicas y Tickets en GitHub

```mermaid
flowchart LR
    E0["#284 E0: Fundacion,\ntelemetria y ceexp_asm\n(#290 - #292)"] --> E05["#315 E0.5: Victorias\nalgoritmicas sin ASM\n(#305, #312 - #314)"]
    E05 --> E1["#285 E1: Kernels ASM\nBase Multi-Limb\n(#293 - #295)"]
    E1 --> E2["#286 E2: BigInt Propio\nCore + Subcuadratico\n(#296 - #299)"]
    E2 --> E3["#287 E3: Div, GCD, Raices,\nRadix y Retiro dashu\n(#300 - #303)"]
    E3 --> E4["#288 E4: Hotspots con\nmotor propio + SIMD\n(#304, #306, #307)"]
    E4 --> E5["#289 E5: Rigor Extremo,\nQEMU/SDE/Miri y Release 4.0\n(#308 - #310)"]
```

Orden de la pila de PRs (cada rama sobre la anterior, todos hacia `qa`): `A0.1 → A0.2 → A0.3 → A0.5.1 → A0.5.2 → A0.5.3 → A0.5.4 → A1.1 → A1.2 → A1.3 → A2.1 → A2.2 → A2.3 → A2.4 → A3.1 → A3.2 → A3.3 → A3.4 → A4.1 → A4.3 → A4.4 → A5.1 → A5.2 → A5.3`.

### Épica 0 — Fundación Arquitectónica, Telemetría y Crate Aislado `ceexp_asm` (`#284`)
| Ticket | Issue | Título | Dependencias |
| :--- | :---: | :--- | :--- |
| **`A0.1`** | `#290` | Arnés de telemetría (kernel vs frontera), línea base 3.0.1, ADRs `0011`/`0012` y backlog revisado | #311 |
| **`A0.2`** | `#291` | Crate interno `rust/ceexp_asm` (0 deps) con despacho `OnceLock`, detección `std` y feature `asm` | `#290` |
| **`A0.3`** | `#292` | Puerta CI para `ceexp_asm`: Miri, modos de CPU, QEMU `qemu64`, Intel SDE y `proptest` diferencial | `#291` |

### Épica 0.5 — Victorias Algorítmicas en Rust Seguro, sin Ensamblador (`#315`)
| Ticket | Issue | Título | Dependencias |
| :--- | :---: | :--- | :--- |
| **`A0.5.1`** | `#305` | Criba segmentada de radicales para `rad_window` y `rad_batch` (antes A4.2) | `#290` |
| **`A0.5.2`** | `#312` | `power_residue`: CRT para módulos pares y preparación Montgomery sin divisiones de 128 bits | `#290` |
| **`A0.5.3`** | `#313` | Criba de primos con rueda 30 (antes parte de A4.4) | `#290` |
| **`A0.5.4`** | `#314` | Tabla de Bernoulli sin copias y bucle de limbs ajustado (antes parte de A4.1) | `#290` |

### Épica 1 — Kernels Base Multi-Limb en Ensamblador Quirúrgico (`#285`)
| Ticket | Issue | Título | Dependencias |
| :--- | :---: | :--- | :--- |
| **`A1.1`** | `#293` | Kernels ASM lineales multi-limb: `add_n`, `sub_n`, `addmul_1`, `submul_1`, `mul_1` (+ variantes *in situ*) | `#291`, `#292` |
| **`A1.2`** | `#294` | Basecase de multiplicación y cuadrado (`mul_basecase`, `sqr_basecase`) + ruta `AVX-512IFMA` (SDE) | `#293` |
| **`A1.3`** | `#295` | Shifts multi-limb (`shl_bits`/`shr_bits`), `divrem_1` de Möller–Granlund y `divexact_by3` | `#293` |

### Épica 2 — Motor `BigInt` 100 % Propio: SSO y Multiplicación Subcuadrática (`#286`)
| Ticket | Issue | Título | Dependencias |
| :--- | :---: | :--- | :--- |
| **`A2.1`** | `#296` | Estructura `BigInt` propia con SSO (1-limb sin heap), suma/resta/bits y guarda `MAX_BITS` | `#293`, `#295` |
| **`A2.2`** | `#297` | Multiplicación y cuadrado Karatsuba con *scratch* único (0 allocs en recursión) | `#294`, `#296` |
| **`A2.3`** | `#298` | Multiplicación Toom-Cook 3-way (`toom33`, `toom32` y `sqr_toom3`) | `#295`, `#297` |
| **`A2.4`** | `#299` | Multiplicación NTT 3-primos de 64 bits + CRT de Garner ($10^5 \dots 10^8$ dígitos) | `#298` |

### Épica 3 — División, GCD, Raíces, Radix y Retiro Definitivo de `dashu-int` (`#287`)
| Ticket | Issue | Título | Dependencias |
| :--- | :---: | :--- | :--- |
| **`A3.1`** | `#300` | División completa: Knuth D, Burnikel–Ziegler subcuadrática y `div_exact` de Jebelean | `#295`, `#299` |
| **`A3.2`** | `#301` | GCD (Stein + Lehmer $2\times 2$ + Half-GCD), `isqrt` de Zimmermann, `iroot_floor` y `pow_mod` Montgomery | `#300` |
| **`A3.3`** | `#302` | Conversión radix subcuadrática + parsing/formatting ASCII | `#300` |
| **`A3.4`** | `#303` | Switch completo de `bigint.rs` al motor propio y eliminación de `dashu-int` (gate de ADR-0011) | `#300`, `#301`, `#302` |

### Épica 4 — Hotspots con el Motor Propio + SIMD (`#288`)
| Ticket | Issue | Título | Dependencias |
| :--- | :---: | :--- | :--- |
| **`A4.1`** | `#304` | Hotspot #1 (`zeta.rs`): tangentes y `Decimal` sobre el motor propio y `ceexp_asm`, con paridad exacta | `#293`, `#303`, `#314` |
| ~~`A4.2`~~ | `#305` | *Movido a E0.5 como `A0.5.1`* | — |
| **`A4.3`** | `#306` | Hotspot #3: Montgomery por lotes con AVX-512 IFMA (AVX2/NEON solo si ganan) y hojas `u128` del termómetro | `#293`, `#303`, `#312` |
| **`A4.4`** | `#307` | Half-GCD $2\times 2$ en el certificador CF y SHA-256 por hardware (SHA-NI bajo SDE, ARMv8 Crypto) | `#301`, `#303` |

### Épica 5 — Rigor Extremo, Calibración, Poda y Release `v4.0.0` (`#289`)
| Ticket | Issue | Título | Dependencias |
| :--- | :---: | :--- | :--- |
| **`A5.1`** | `#308` | Campaña de rigor extremo: Miri, ASan/UBSan, `cargo-fuzz` ($10^7$ iter.), matriz QEMU + Intel SDE | `#304`, `#306`, `#307` |
| **`A5.2`** | `#309` | Calibración empírica de umbrales (`x86_64`/`aarch64`), tablas oficiales (kernel y frontera) y poda de código muerto | `#308` |
| **`A5.3`** | `#310` | Release `v4.0.0`: `ADR-0013`, versiones/certificados y ruedas reproducibles; el autor publica | `#309` |

---

## 3. Phase-Gates de Salida (Modelo Estricto)

Todos los gates incluyen el **gate de no regresión** (sección 0.1, punto 2) y la paridad bit a bit; las cifras son tiempo de kernel salvo que se diga otra cosa.

| Gate | Cierre | Condición obligatoria de aprobación |
| :--- | :---: | :--- |
| **G-E0** | `#284` | Línea base de telemetría registrada; `ceexp_asm` creado; `#![forbid(unsafe_code)]` intacto en `ceexp_core`; `wasm32` compila con `-D warnings`; Miri, modos de CPU, QEMU y Intel SDE activos en CI. |
| **G-E0.5** | `#315` | Radicales, `power_residue`, primos y tabla de Bernoulli más rápidos que en 3.0.1, con paridad bit a bit en `stdlib`, `gmpy2` y `rust` y los verificadores de los papers idénticos. |
| **G-E1** | `#285` | `addmul_1` (`mulx`/`adcx`/`adox` + `aarch64`), `mul_basecase`/`sqr_basecase` (+ `AVX-512IFMA` bajo SDE) y `divrem_1` pasan 100k casos `proptest` bit a bit; nunca más lentos que el escalar (objetivo `≥ 2,2×`). |
| **G-E2** | `#286` | Motor `Int` propio con SSO + Karatsuba + Toom-3 + NTT 3-primos idéntico a `dashu-int` hasta $10^7$ dígitos y nunca más lento que él (objetivo `mul(10^6) ≤ 25 ms`). |
| **G-E3** | `#287` | **`dashu-int` eliminado** de `Cargo.toml` y `Cargo.lock` con el gate de ADR-0011 cumplido; `ceexp_core --no-default-features` sin dependencias externas; 16/16 papers bit a bit. |
| **G-E4** | `#288` | `zeta`, termómetro, CF y SHA-256 más rápidos que en 3.0.1 y que tras E0.5, con 0 regresiones (objetivos de la tabla de la sección 0). |
| **G-E5** | `#289` | Fuzzing $10^7$ iter., Miri, ASan, QEMU, Intel SDE, ruedas reproducibles en 5 plataformas; release preparada para que el autor publique `ceexp 4.0.0` + `ceexp-core 4.0.0`. |
