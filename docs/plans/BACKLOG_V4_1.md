# Backlog Maestro `ceexp v4.1.0`: Memoria Acotada, Frontera *Zero-Copy*, `.ceexp` Entrópico, Bolas en Rust y Campaña Científica

- **Estado:** Alcance y orden aprobados por el autor (2026-12-17): **las 5 épicas (`E1`–`E5`, 14 tickets `B1.1`–`B5.3`) en una sola `v4.1.0`**, ejecutadas en orden **`E1 → E2 → E3 → E4 → E5`**.
- **Milestone GitHub:** `v4.1.0` (Milestone `#4`, issues **`#347`–`#365`**, etiqueta `v4.1-engine`).
- **Línea base:** `ceexp 4.0.0` + `ceexp-core 4.0.0` publicados en `main` y PyPI (motor `BigInt` 100 % propio sin dependencias externas, `ceexp_asm` en `x86_64` y `aarch64`, 31 checks de CI en verde incluyendo Miri, ASan/Fuzz con páginas de guarda, QEMU, Intel SDE y `wasm32`).
- **Documentos relacionados:** [`README.md`](README.md), [`BACKLOG_V4_0_MOTOR_PROPIO_ASM.md`](BACKLOG_V4_0_MOTOR_PROPIO_ASM.md), [`HORIZONTE_V4_A_V8.md`](HORIZONTE_V4_A_V8.md), [`RAMAS_ESTUDIO_FUTURO.md`](RAMAS_ESTUDIO_FUTURO.md) (§6–§9).

---

## 0. Principios y Reglas Transversales Heredadas de `v4.0.0`

Todo ticket de `v4.1.0` respeta los mismos candados que blindaron `v4.0.0`:
1. **Aislamiento de `unsafe`:** `rust/ceexp_core` mantiene `#![forbid(unsafe_code)]`; cualquier nuevo kernel ASM/SIMD vive exclusivamente en `rust/ceexp_asm` con espejo `scalar`, comentarios `// SAFETY:`, páginas de guarda en `rust/fuzz` y pruebas en Miri / QEMU / Intel SDE.
2. **Paridad bit a bit inquebrantable:** la API pública existente (`list[int]`, certificados JSON `schema_version = 2`, suites de verificación de Papers 1–17) mantiene compatibilidad total e idénticos digests `SHA-256` en los cuatro backends (`rust+asm`, `rust+scalar`, `gmpy2`, `stdlib`).
3. **Gate de no regresión (tiempo y pico de RAM):** ningún PR puede ser más lento ni consumir más RAM pico que `v4.0.0` en ningún tamaño medido con el arnés alternado (`benchmarks/bench_release.py` + `rust/ceexp_core/examples/telemetry.rs`).
4. **Portabilidad total:** cero `-C target-cpu=native`, compilación limpia en `wasm32-unknown-unknown --no-default-features` con `-D warnings`, y 0 dependencias C externas.

---

## 1. Mapa de Épicas `v4.1.0`

```mermaid
flowchart LR
    E1["E1 (#347): Motor Extra\n(Criba ventanas, CF NTT\ncon signo, bdiv/SIMD)"] --> E2["E2 (#351): Frontera Python\nZero-Copy y SHA-256\nnativo"]
    E2 --> E3["E3 (#355): Contenedor .ceexp\n(Entropia + Merkle)\nschema_version = 3"]
    E1 --> E4["E4 (#358): Bolas en Rust\n(Ball + NLPReal +\nSpike Integracion)"]
    E2 --> E5["E5 (#362): Campana Cientifica\n(Ramas 6 a 9) +\nCrate BigInt + Release"]
    E3 --> E5
    E4 --> E5
```

---

## 2. Desglose Detallado por Épica y Tickets Atómicos

### Épica 1 (`E1` — `#347`) — El «% Extra» del Motor `v4.0` con Memoria Acotada
Recoge las optimizaciones exactas descubiertas y diferidas limpiamente durante `A3.1`, `A4.3`, `A4.4` y `A5.2`.

| Ticket | Issue | Título | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :--- | :--- | :--- | :--- |
| **`B1.1`** | `#348` | **Criba de radicales por ventanas (`RAD_SIEVE_SPREAD`)** | Reescribir `rad_sieve` en `rust/ceexp_core/src/operators.rs` para procesar `[lo, hi]` por **ventanas deslizantes de tamaño fijo** (1–2 MB en L2/L3) en lugar de reservar `8 bytes × span` de golpe. Subir `RAD_SIEVE_SPREAD` de `8` a `32` (o el valor calibrado) con memoria $O(1)$. | **5×–8×** más rápido en lotes dispersos (separación media 9–32), **≤ 16 MB** de memoria de criba incluso en `span = 3.2×10^7`, 0 regresión en lotes densos (`span = 1`) y paridad bit a bit en `fuzz_bigint_ops` / `rad_batch`. |
| **`B1.2`** | `#349` | **NTT compartida con Garner con signo en `certify_rec_cf`** | Implementar Garner para coeficientes con signo y transformadas compartidas (`ntt::apply_mat2`) reutilizando las 4 transformadas por bloque en `certify_rec_cf`. | `certify_rec_cf` a $10^6$ dígitos **≤ 0,55 s** (vs. `0,73 s` en `v4.0.0`, $\ge 1.3\times$ extra), 0 regresión a $10^5$ dígitos, 100 % paridad con `test_boundary_gate.py`. |
| **`B1.3`** | `#350` | **Afinado `bdiv` bidireccional + evaluación `powmod_batch` (IFMA / NEON)** | Evaluar con el arnés alternado de `A5.2`: (a) división exacta bidireccional de Jebelean / producto corto de Mulders en `bigint/div.rs`; (b) `powmod_batch` en `aarch64` (NEON / scalar 4-lane) despachando **solo si vence al escalar**; (c) medición `powmod_batch_ifma` vs. `powmod_batch_fma` en hardware real con IFMA si está disponible. | Toda nueva ruta despacha únicamente si gana en arnés alternado y pasa `parity.rs` + `fuzz` con páginas de guarda + SDE/ARM. |

**Phase-Gate `G-E1`:** Cero regresiones vs. `v4.0.0` en los 8 kernels de `telemetry.rs`, memoria acotada validada en `rad_batch` disperso, y 100 % CI verde.

---

### Épica 2 (`E2` — `#351`) — Frontera Python *Zero-Copy* y `terms_sha256` Nativo
Elimina el coste de instanciar millones de `PyLong` y `str` en Python (57 %–70 % del tiempo público en `v4.0.0`).

| Ticket | Issue | Título | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :--- | :--- | :--- | :--- |
| **`B2.1`** | `#352` | **Salidas *zero-copy* (`array('Q')` / `memoryview`) en `ceexp_py`** | Exponer en `rust/ceexp_py` y `ceexp` APIs opt-in de buffer contiguo `u64` (`PyBuffer`) manteniendo intactas las funciones existentes que devuelven `list[int]`. | `primes_up_to(10^8)` público baja de `~0,25 s` a **≤ 0,08 s**; pico de RAM baja **~4×–5×** (`8 bytes/u64` vs. `~36 bytes/PyLong`); paridad exacta `list(buf) == legacy_list`. |
| **`B2.2`** | `#353` | **Formateo decimal + `terms_sha256` nativo en `ceexp_core`/`ceexp_py`** | Añadir emisor de stream canónico decimal / SHA-256 por bloques desde Rust evitando instanciar millones de `str` en Python en `_compute_terms_sha256`. | `certify_expansion("continued_fraction", CE_100k)` y `CE_1M` reducen `_compute_terms_sha256` en **≥ 3×–5×** con digest `SHA-256` idéntico byte a byte a `stdlib`. |
| **`B2.3`** | `#354` | **Conversión rápida `Int <-> PyLong` en `ceexp_py`** | Optimizar el cruce de enteros gigantes en `rust/ceexp_py` compatible con `abi3-py311` para `pi_interval`, `zeta_interval` y `certify_rec_cf` en $10^6+$ dígitos. | Reducción medida en la columna *frontera* de `benchmarks/bench_v4_telemetry.py` con `abi3-py311` preservado en Linux, macOS y Windows. |

**Phase-Gate `G-E2`:** Compatibilidad retroactiva al 100 % en la API pública de `v4.0.0`, reducción medida en la frontera de `bench_release.py`, y 4 backends idénticos.

---

### Épica 3 (`E3` — `#355`) — Formato Binario Entrópico `.ceexp` (`schema_version = 3`) y Árbol de Merkle

| Ticket | Issue | Título | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :--- | :--- | :--- | :--- |
| **`B3.1`** | `#356` | **ADR-0014 + Contenedor binario `.ceexp` (`schema_version = 3`)** | Redactar `ADR-0014`: cabecera JSON auto-descriptiva (~1 KB) + cuerpo binario entrópico sin dependencias (`Elias-γ` / `Golomb-Rice` para CF/Lüroth y longitud variable para Engel/Pierce/Greedy). Codificador/decodificador en `stdlib` puro + aceleración en `ceexp_core`. | Compresión **≥ 15×–25×** frente a JSON en Lüroth (`~2,0–2,3 bits/término`) y CF (`~3,4–3,8 bits/término`); ida y vuelta exacta y `terms_sha256` idéntico a JSON `v2`. |
| **`B3.2`** | `#357` | **Checkpoints + Árbol de Merkle por bloques (`merkle_root_sha256`)** | Extender `.ceexp` con checkpoints por bloques (ej. cada `100,000` términos), estado racional de frontera, `SHA-256` del bloque y `merkle_root_sha256`. | Certificado de $10^7$ términos sellado en pocos KB/MB y verificación de bloque individual en **< 50 ms** en `stdlib` y `rust`. |

**Phase-Gate `G-E3`:** Verificador independiente en Python `stdlib` puro sin dependencias, compatibilidad intacta con `schema_version = 2`, corrupción de bits atrapada al 100 %.

---

### Épica 4 (`E4` — `#358`) — Aritmética de Bolas Real en Rust (`Ball`) + `NLPReal` Rápido + Spike de Integración Certificada

| Ticket | Issue | Título | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :--- | :--- | :--- | :--- |
| **`B4.1`** | `#359` | **Módulo `ball.rs` en `ceexp_core` (`Ball { mid: Int, exp: i64, rad: Mag }`)** | Implementar `Mag { mant: u32, exp: i64 }` (redondeado hacia arriba `ceil`) y `Ball` (`+`, `-`, `*`, `/`, `sqr`, `sqrt`, `pow_u64`) sobre `bigint::Int`, más conversión certificada a `BinInterval`. | **~50 % menos RAM** y **2×–3,5× más rápido** que `BinInterval` en $10^4$–$10^6$ bits; `proptest` + Miri garantizando `0` escapes del encierro. |
| **`B4.2`** | `#360` | **Funciones elementales certificadas en `Ball` + aceleración de `NLPReal`** | Implementar `exp`, `ln`, `atan`/`pi`, `sin`, `cos` certificados en `Ball` (reducción de argumento + *binary splitting* sobre `Int`/NTT) y conectar `NLPReal` a `Ball`. | `NLPReal.digits(n)` a $10^4$–$10^5$ dígitos **≥ 2×–4×** más rápido que `v4.0.0` con menor pico de RAM y 100 % de tests en verde. |
| **`B4.3`** | `#361` | **Spike + Arnés de Integración Certificada (1D `tanh–sinh` paralelo + QMC Hiperuniforme Leoniano)** | (1) Cuadratura `tanh–sinh` certificada sobre `Ball` con evaluación paralela en `crate::threads` + arnés frente a `mpmath`, `scipy` y `python-flint`/Arb sobre curvas con asíntotas; (2) cuadratura hiperuniforme determinista $d = 2\dots 32$ con Cadenas Leonianas $b = 1$ (Paper 9) vs. Monte Carlo, Sobol y Halton. | Informe reproducible en `docs/auditorias/` o `benchmarks/results/` con tablas reales (sin humo) para decidir graduación a API pública. |

**Phase-Gate `G-E4`:** Cero escapes de encierro en `proptest` (4,096+ casos) + Miri en `ball.rs`, y decisión documentada basada en datos reales del arnés de integración.

---

### Épica 5 (`E5` — `#362`) — Campaña Científica (§6–§9 + Papers 18–21), Extracción a `crates.io` y Release `v4.1.0`

| Ticket | Issue | Título | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :--- | :--- | :--- | :--- |
| **`B5.1`** | `#363` | **Tamiz Anti-Espejismo (2 fases FDR) + Consolidación Campaña §6** | Protocolo reproducible en 2 fases (descubrimiento + confirmación con corrección FDR/Bonferroni) + consolidación de verificadores y certificados de torres $S_{\mathcal{A}} = \sum n^{-n}$, Teichmüller, Wieferich/súper-Wieferich y ceros semiprimos $g_b(pq)=0$ hasta $10^{10}+$. | Resultados reproducibles con certificados SHA-256 y separación estricta entre teoremas demostrados, conjeturas y ruido estadístico. |
| **`B5.2`** | `#364` | **Consolidación Campaña §7–§9 + Integración Papers 18–21 y OEIS (`#204`)** | Integrar y verificar en CI los manuscritos y verificadores de Papers 18–21 ($D_k^{(b)}$ y coalescencia, ceros $g_b(pq)=0$, empaquetados Apolonio/Soddy + $\mathbb{R}^{2,1}$, torres de potencias + ley Möbius), ejecutar barridos §7 ($\Omega_{L,T}$) y §8 ($\mathbb{R}^{p,q}$ a $10^9$), y finalizar el paquete OEIS (`#204`). | Datasets reproducibles, manuscritos compilando con 0 Overfull en `compile-papers` + `bibcheck`, y secuencias OEIS listas para envío. |
| **`B5.3`** | `#365` | **Extracción del motor BigInt/ASM a crate independiente (`crates.io`) + Release `v4.1.0`** | Separar `ceexp_asm` + `bigint/*` en un crate publicable en `crates.io` (`MIT OR Apache-2.0`, 0 dependencias) consumido por `ceexp_core`; actualizar `CHANGELOG.md`, `docs/native/contract.md`, `README.md`, landing y publicar **`ceexp 4.1.0` + `ceexp-core 4.1.0`** en PyPI. | Crate verde en `cargo publish --dry-run` (y publicado en `crates.io`), CI 100 % verde en 5 plataformas + `wasm32`, y release `v4.1.0` en vivo. |

---

## 3. Decisiones Congeladas y Nombres Verificados en `crates.io`

1. **Alcance único (`v4.1.0`):** Se incluyen las **5 épicas completas** (`E1`–`E5`, issues `#347`–`#365`) dentro del Milestone `v4.1.0`.
2. **Orden de ejecución aprobado:** `E1` (`B1.1` → `B1.2` → `B1.3`) → `E2` → `E3` → `E4` → `E5`.
3. **Disponibilidad verificada en `crates.io` (2026-12-17, todos `HTTP 404` = libres):**
   - `nlp-int` / `nlp-asm` / `nlp-bigint` (firma personal `NLP` consistente con `NLPReal`; aclarar en descripción que no es *Natural Language Processing*).
   - `ceexp-int` / `ceexp-bigint` (unifica marca directa con `ceexp` en PyPI, Zenodo y JOSS).
   - `leonian-int` / `nicol-int` / `parra-int` (marca personal sin ambigüedad con *Natural Language Processing*).
