# Backlog Maestro `ceexp v4.1.0`: Memoria Acotada, Frontera *Zero-Copy*, `.ceexp` Entrópico, Bolas en Rust y Campaña Científica

- **Estado:** **Ciclo cerrado y publicado en producción (`2026-12-21`)** — `ceexp 4.1.0` + `ceexp-core 4.1.0` en PyPI (5 ruedas `abi3` + `wasm32`, contrato `13`), `ceexp-bigint 0.1.0` en `crates.io` (`MIT OR Apache-2.0`, 0 dependencias) y GitHub Release `v4.1.0` (`6d3ad65`, portada `main` en `ef3fa3b`). Los diferidos formales (`#360` parte 2, `#363`/`#364` fase 2 y los dos costes de `#407`) pasan a [`BACKLOG_V4_2.md`](BACKLOG_V4_2.md), y la cuadratura `tanh-sinh` certificada (`#361`) a `v4.3.0`.
- **Milestone GitHub:** `v4.1.0` (Milestone `#4`, issues **`#347`–`#365`**, etiqueta `v4.1-engine`).
- **Línea base:** `ceexp 4.0.0` + `ceexp-core 4.0.0` publicados en `main` y PyPI (motor `BigInt` 100 % propio sin dependencias externas, `ceexp_asm` en `x86_64` y `aarch64`, 31 checks de CI en verde incluyendo Miri, ASan/Fuzz con páginas de guarda, QEMU, Intel SDE y `wasm32`).
- **Documentos relacionados:** [`README.md`](README.md), [`BACKLOG_V4_0_MOTOR_PROPIO_ASM.md`](BACKLOG_V4_0_MOTOR_PROPIO_ASM.md), [`HORIZONTE_V4_A_V8.md`](HORIZONTE_V4_A_V8.md), [`RAMAS_ESTUDIO_FUTURO.md`](RAMAS_ESTUDIO_FUTURO.md) (§6–§9), [`../terminology.md`](../terminology.md).

---

## 0. Principios y Reglas Transversales Heredadas de `v4.0.0`

Todo ticket de `v4.1.0` respeta los mismos candados que blindaron `v4.0.0`:
1. **Aislamiento de `unsafe`:** `rust/ceexp_core` mantiene `#![forbid(unsafe_code)]`; cualquier nuevo kernel ASM/SIMD vive exclusivamente en el módulo interno `asm` de `rust/ceexp_bigint` (`rust/ceexp_asm` hasta `B5.3`, ADR-0015) con espejo `scalar`, comentarios `// SAFETY:`, páginas de guarda en `rust/fuzz` y pruebas en Miri / QEMU / Intel SDE.
2. **Paridad bit a bit inquebrantable:** la API pública existente (`list[int]`, certificados JSON `schema_version = 2`, las **16 suites de verificación** de Papers 1–17) mantiene compatibilidad total e idénticos digests `SHA-256` en los cuatro backends (`rust+asm`, `rust+scalar`, `gmpy2`, `stdlib`).
3. **Gate de no regresión con tolerancia al ruido (`A5.2`) y presupuesto de RAM acotada:**
   - **Tiempo:** ningún PR puede ser más lento que `v4.0.0` en ningún tamaño medido siguiendo el protocolo de `A5.2` (`benchmarks/bench_release.py` + `rust/ceexp_core/examples/telemetry.rs`, mediciones alternadas, mejor de 5, umbral de ruido del **1 %** y repetición para confirmar cualquier regresión aparente).
   - **Memoria pico:** se mide bajo el mismo protocolo (`A5.2`, umbral del 1 % + confirmación). Las operaciones con criba acotada (`B1.1`) deben mantener memoria $O(1)$ independiente del *span*; cuando un algoritmo intercambie explícitamente memoria de trabajo acotada por velocidad (como almacenar transformadas NTT compartidas en `B1.2`, donde en `4.0.0` las NTT ya elevaron el pico hasta `2,0 MiB` en dos llamadas), el ticket declara y acota el techo de memoria en su PR y se valida que no haya crecimiento descontrolado ni regresiones fuera del presupuesto declarado.
4. **Portabilidad y nomenclatura:** cero `-C target-cpu=native`, compilación limpia en `wasm32-unknown-unknown --no-default-features` con `-D warnings`, **0 dependencias C externas** (incluyendo prohibición de enlazar OpenSSL, preservando ADR-0012 decisión 11), y estricto apego a `AGENTS.md §1` y `docs/terminology.md` en todos los identificadores y documentación técnica.

---

## 1. Mapa de Épicas `v4.1.0`

```mermaid
flowchart LR
    E1["E1 (#347): Motor Extra\n(Criba ventanas, CF NTT\ncon signo, bdiv/SIMD)"] --> E2["E2 (#351): Frontera Python\nZero-Copy y formateo\ndecimal nativo"]
    E2 --> E3["E3 (#355): Contenedor .ceexp\n(Entropia + Merkle)\nschema_version = 3"]
    E1 --> E4["E4 (#358): Bolas en Rust\n(Ball + NLPReal +\nSpike Integracion)"]
    E2 --> E5["E5 (#362): Campana Cientifica\n(Ramas 6 a 9) +\nCrate BigInt + Release"]
    E3 --> E5
    E4 --> E5
```

| Épica | Issue | Enfoque principal | Tickets | Dependencia |
| :--- | :--- | :--- | :--- | :--- |
| **`E1`** | `#347` | Motor extra con memoria acotada (`rad_sieve` por ventanas, CF NTT con signo, `bdiv`/SIMD) | `B1.1` (`#348`), `B1.2` (`#349`), `B1.3` (`#350`) | `v4.0.0` |
| **`E2`** | `#351` | Frontera Python *zero-copy* (`PyBuffer`), formateo decimal nativo para `hashlib` y medición `Int <-> PyLong` | `B2.1` (`#352`), `B2.2` (`#353`), `B2.3` (`#354`) | `E1` |
| **`E3`** | `#355` | Contenedor binario entrópico `.ceexp` (`schema_version = 3`) y checkpoints con Árbol de Merkle | `B3.1` (`#356`), `B3.2` (`#357`) | `E2` |
| **`E4`** | `#358` | Aritmética de bolas en Rust (`ball.rs`), `NLPReal` rápido y spike de integración certificada (`tanh–sinh` + QMC de cadenas de restos y acarreos de raíces certificadas) | `B4.1` (`#359`), `B4.2` (`#360`), `B4.3` (`#361`) | `E1` |
| **`E5`** | `#362` | Campaña científica (§6–§9 + Papers 18–21 + OEIS `#204`), ADR + actualización `AGENTS.md` para extracción a crate en `crates.io` y release `v4.1.0` | `B5.1` (`#363`), `B5.2` (`#364`), `B5.3` (`#365`) | `E1`–`E4` |

---

## 2. Desglose Detallado por Épica y Tickets Atómicos

### Épica 1 (`E1` — `#347`) — El «% Extra» del Motor `v4.0` con Memoria Acotada
Recoge las optimizaciones exactas descubiertas y diferidas limpiamente durante `A3.1`, `A4.3`, `A4.4` y `A5.2`.

| Ticket | Issue | Título | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :--- | :--- | :--- | :--- |
| **`B1.1`** | `#348` | **Criba de radicales por ventanas (`RAD_SIEVE_SPREAD`)** | Reescribir `rad_sieve` en `rust/ceexp_core/src/operators.rs` para procesar `[lo, hi]` por **ventanas deslizantes de tamaño fijo** (1–2 MB en L2/L3) en lugar de reservar `8 bytes × span` de golpe. Subir `RAD_SIEVE_SPREAD` de `8` a `32` (o el valor calibrado) con memoria $O(1)$. | **5×–8×** más rápido en lotes dispersos (separación media 9–32), **≤ 16 MB** de memoria de criba incluso en `span = 3.2×10^7`, sin regresión (> 1 %, protocolo `A5.2`) en lotes densos (`span = 1`) y paridad bit a bit en `fuzz_bigint_ops` / `rad_batch`. |
| **`B1.2`** | `#349` | **NTT compartida con Garner con signo en `certify_rec_cf`** | Implementar Garner para coeficientes con signo y transformadas compartidas (`ntt::apply_mat2`) reutilizando las 4 transformadas por bloque en `certify_rec_cf` (presupuesto de memoria acotado y documentado en el PR para las transformadas en caché). | `certify_rec_cf` a $10^6$ dígitos **≤ 0,55 s** (vs. `0,73 s` en `v4.0.0`, $\ge 1.3\times$ extra), sin regresión (> 1 %, `A5.2`) a $10^5$ dígitos, techo de memoria extra explícitamente medido y documentado, y 100 % paridad con `test_boundary_gate.py`. |
| **`B1.3`** | `#350` | **Afinado `bdiv` bidireccional + evaluación `powmod_batch` (IFMA / NEON)** | Evaluar con el arnés alternado de `A5.2`: (a) división exacta bidireccional de Jebelean / producto corto de Mulders en `bigint/div.rs`; (b) `powmod_batch` en `aarch64` (NEON / scalar 4-lane) despachando **solo si vence al escalar**; (c) medición `powmod_batch_ifma` vs. `powmod_batch_fma` en hardware real con IFMA si está disponible. | Toda nueva ruta despacha únicamente si gana en arnés alternado (`A5.2`, > 1 % confirmado) y pasa `parity.rs` + `fuzz` con páginas de guarda + SDE/ARM. |

**Phase-Gate `G-E1`:** Cero regresiones (protocolo `A5.2`) vs. `v4.0.0` en los 8 kernels de `telemetry.rs`, memoria $O(1)$ validada en `rad_batch` disperso y techo de memoria de `B1.2` documentado, y 100 % CI verde.

---

### Épica 2 (`E2` — `#351`) — Frontera Python *Zero-Copy* y Formateo Decimal Nativo
En la telemetría oficial de `v4.0.0`, la conversión a objetos de Python ya representa el **80 %–90 % del tiempo público** (`rad_window` **90 %**, `primes_up_to` **84 %**, `power_residue_window` **81 %**, `certify_cf_ce100k` **80 %**), por lo que atacar la frontera entrega el mayor salto de velocidad percibida por el usuario.

| Ticket | Issue | Título | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :--- | :--- | :--- | :--- |
| **`B2.1`** | `#352` | **Salidas *zero-copy* (`array('Q')` / `memoryview`) en `ceexp_py`** | Exponer en `rust/ceexp_py` y `ceexp` APIs opt-in de buffer contiguo `u64` (`PyBuffer`) manteniendo intactas las funciones existentes que devuelven `list[int]`. | `primes_up_to(10^8)` público baja de `~0,25 s` a **≤ 0,08 s**; pico de RAM baja **~4×–5×** (`8 bytes/u64` vs. `~36 bytes/PyLong`); paridad exacta `list(buf) == legacy_list`. |
| **`B2.2`** | `#353` | **Emisor decimal nativo para `_compute_terms_sha256` (manteniendo `hashlib`)** | `#307` midió que el cálculo de SHA-256 en `hashlib` cuesta solo **0,46 ms** de los **12,74 ms** de `_compute_terms_sha256` (a $10^5$ dígitos); el > 96 % restante es formar los textos decimales en Python. Añadir en `ceexp_core`/`ceexp_py` un emisor de stream/bloques ASCII decimales canónicos directo sobre el motor propio (0 dependencias C, **sin OpenSSL**, preservando ADR-0012 decisión 11) para alimentar directamente a `hashlib.sha256`. | `certify_expansion("continued_fraction", CE_100k)` y `CE_1M` reducen `_compute_terms_sha256` en **≥ 3×–5×** con digest `SHA-256` idéntico byte a byte a `stdlib` en las 16 suites P1–P17. |
| **`B2.3`** | `#354` | **Medición y optimización `abi3-py311` del cruce `Int <-> PyLong` en `ceexp_py`** | `ceexp_py` ya convierte mediante `int.to_bytes` / `int.from_bytes` (lineal), y `_PyLong_FromByteArray`/`_PyLong_AsByteArray` son símbolos privados fuera de `abi3-py311` (las APIs públicas `PyLong_AsNativeBytes`/`PyLong_FromUnsignedNativeBytes` llegaron en Python 3.13). El ticket **empieza midiendo** el coste exacto del cruce en `pi_interval`, `zeta_interval` y `certify_rec_cf` a $10^6+$ dígitos bajo `abi3-py311`, y solo cambia la conversión si existe una ruta compatible con `abi3-py311` que demuestre ganancia real (> 1 %, `A5.2`). | Informe de telemetría de frontera en el PR; si se implementa mejora, reducción verificada con protocolo `A5.2` y compatibilidad `abi3-py311` intacta en Linux, macOS y Windows (si `to_bytes`/`from_bytes` ya está en el piso de `abi3-py311`, documentar el hallazgo y cerrar limpiamente sin código innecesario). |

**Phase-Gate `G-E2`:** Compatibilidad retroactiva al 100 % en la API pública de `v4.0.0`, reducción medida en la frontera de `bench_release.py`, 0 dependencias C externas, y 4 backends idénticos.

---

### Épica 3 (`E3` — `#355`) — Formato Binario Entrópico `.ceexp` (`schema_version = 3`) y Árbol de Merkle

| Ticket | Issue | Título | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :--- | :--- | :--- | :--- |
| **`B3.1`** | `#356` | **ADR-0014 + Contenedor binario `.ceexp` (`schema_version = 3`)** | Redactar `ADR-0014`: cabecera JSON auto-descriptiva (~1 KB) + cuerpo binario entrópico sin dependencias (`Elias-γ` / `Golomb-Rice` para CF/Lüroth y longitud variable para Engel/Pierce/Greedy). Codificador/decodificador en `stdlib` puro + aceleración en `ceexp_core`. Nota de entropía exacta: para un número típico, Lüroth tiene entropía $h_L \approx 2,05\text{ nats} \approx \mathbf{2,95\text{ bits/término}}$ y CF $\approx \mathbf{3,43\text{ bits/término}}$. | Compresión de cuerpo binario **≥ 5,5× en Lüroth** (techo de Shannon ~5,75× frente a JSON compacto; `~2,9–3,1 bits/término`) y **≥ 4,5× en CF** (techo de Shannon ~5,02× frente a JSON compacto; `~3,5 bits/término`); frente a listas de términos indentadas a 5.000 dígitos: **≥ 13,5× en Lüroth** y **≥ 11,5× en CF**; contenedor completo a 5.000 dígitos, con el intervalo en la sección binaria de `ADR-0014` (enmendado por `G-E3`): **≥ 4,0×** (compacto) y **≥ 7,0×** (indentado); ida y vuelta exacta y `terms_sha256` idéntico a JSON `v2`. |
| **`B3.2`** | `#357` | **Checkpoints + Árbol de Merkle por bloques (`merkle_root_sha256`)** | Extender `.ceexp` con checkpoints por bloques (ej. cada `100,000` términos), estado racional de frontera, `SHA-256` del bloque (vía `hashlib`) y `merkle_root_sha256`. | Certificado de $10^7$ términos sellado en pocos KB/MB y verificación de bloque individual en **< 50 ms** en `stdlib` y `rust`. |

**Phase-Gate `G-E3`:** Verificador independiente en Python `stdlib` puro sin dependencias, compatibilidad intacta con `schema_version = 2`, corrupción de bits atrapada al 100 %.

---

### Épica 4 (`E4` — `#358`) — Aritmética de Bolas Real en Rust (`Ball`) + `NLPReal` Rápido + Spike de Integración Certificada

| Ticket | Issue | Título | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :--- | :--- | :--- | :--- |
| **`B4.1`** | `#359` | **Módulo `ball.rs` en `ceexp_core` (`Ball { mid: Int, exp: i64, rad: Mag }`)** | Implementar `Mag { mant: u32, exp: i64 }` (redondeado hacia arriba `ceil`) y `Ball` (`+`, `-`, `*`, `/`, `sqr`, `sqrt`, `pow_u64`) sobre `bigint::Int`, más conversión certificada a `BinInterval`. | **~50 % menos RAM** y **2×–3,5× más rápido** que `BinInterval` en $10^4$–$10^6$ bits; `proptest` + Miri garantizando `0` escapes del encierro. |
| **`B4.2`** | `#360` | **Funciones elementales certificadas en `Ball` + aceleración de `NLPReal`** | Implementar `exp`, `ln`, `atan`/`pi`, `sin`, `cos` certificados en `Ball` (reducción de argumento + *binary splitting* sobre `Int`/NTT) y conectar `NLPReal` a `Ball`. **Parte 1 (funciones en `Ball`, PR `#389`) entregada en `4.1.0`; parte 2 (`NLPReal` sobre `Ball`) movida a `4.2.0` (decisión 4, 2026-12-20).** | `NLPReal.digits(n)` a $10^4$–$10^5$ dígitos **≥ 2×–4×** más rápido que `v4.0.0` (protocolo `A5.2`) con menor pico de RAM y 100 % de tests en verde (criterio de la parte 2, en `4.2.0`). |
| **`B4.3`** | `#361` | **Spike + Arnés de Integración Certificada (1D `tanh–sinh` paralelo + QMC de cadenas de restos y acarreos de raíces certificadas)** | (1) Cuadratura `tanh–sinh` certificada sobre `Ball` con evaluación paralela en `crate::threads` + arnés frente a `mpmath`, `scipy` y `python-flint`/Arb sobre curvas con asíntotas **(la versión certificada, movida a `4.3.0` porque necesita `ComplexBall`; en `4.1.0` quedan el spike y el arnés, PR `#390`)**; (2) experimento de **cuadratura QMC hiperuniforme determinista** en dimensión $d = 2\dots 32$ usando **cadenas de restos y acarreos de raíces certificadas con $b = 1$ (Paper 9)** vs. Monte Carlo, Sobol y Halton **(hecho en `4.1.0`; sin graduación a API pública)**. | Informe reproducible en `docs/auditorias/` o `benchmarks/results/` con tablas reales (sin humo) para decidir graduación a API pública. |

**Phase-Gate `G-E4`:** Cero escapes de encierro en `proptest` (4,096+ casos) + Miri en `ball.rs`, y decisión documentada basada en datos reales del arnés de integración.

---

### Épica 5 (`E5` — `#362`) — Campaña Científica (§6–§9 + Papers 18–21), Extracción a `crates.io` y Release `v4.1.0`

| Ticket | Issue | Título | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :--- | :--- | :--- | :--- |
| **`B5.1`** | `#363` | **Tamiz Anti-Espejismo (2 fases FDR) + Consolidación Campaña §6** | Protocolo reproducible en 2 fases (descubrimiento + confirmación con corrección FDR/Bonferroni) + consolidación de verificadores y certificados de torres $S_{\mathcal{A}} = \sum n^{-n}$, Teichmüller, Wieferich/súper-Wieferich y ceros semiprimos $g_b(pq)=0$ hasta $10^{10}+$. **Parte 1 (PR `#391`) entregada en `4.1.0`; parte 2 (censo particionado de semiprimos a $10^{10}+$) movida a `4.2.0` (decisión 5, 2026-12-21).** | Resultados reproducibles con certificados SHA-256 y separación estricta entre teoremas demostrados, conjeturas y ruido estadístico. |
| **`B5.2`** | `#364` | **Consolidación Campaña §7–§9 + Integración Papers 18–21 y OEIS (`#204`)** | Integrar y verificar en CI los manuscritos y verificadores de Papers 18–21 ($D_k^{(b)}$ y coalescencia, ceros $g_b(pq)=0$, empaquetados Apolonio/Soddy + $\mathbb{R}^{2,1}$, torres de potencias + ley Möbius), ejecutar barridos §7 ($\Omega_{L,T}$) y §8 ($\mathbb{R}^{p,q}$ a $10^9$), y finalizar el paquete OEIS (`#204`). **Parte 1 (PR `#392`) entregada en `4.1.0`; parte 2 (barridos completos §7–§8 a $10^9$) movida a `4.2.0` (decisión 5, 2026-12-21).** | Datasets reproducibles, manuscritos compilando con 0 Overfull en `compile-papers` + `bibcheck`, y secuencias OEIS listas para envío. |
| **`B5.3`** | `#365` | **ADR + actualización `AGENTS.md` + extracción del motor BigInt/ASM a crate (`crates.io`) + Release `v4.1.0`** | Extraer `ceexp_asm` + `bigint/*` a un crate publicable en `crates.io` cambia dos reglas actuales de `AGENTS.md §2.1` (enteros grandes solo dentro de `ceexp_core::bigint` sin crates externos, y acoplamiento de versión única entre `ceexp` y `ceexp-core` según ADR-0010). Requiere primero **redactar `ADR-0015`** y **actualizar `AGENTS.md §2.1`** definiendo la política de dependencia interna/externa y versionado; luego extraer y publicar el crate (`ceexp-int` o `ceexp-bigint`, `MIT OR Apache-2.0`, 0 dependencias externas) consumido por `ceexp_core`, actualizar `CHANGELOG.md`, `docs/native/contract.md`, `README.md`, landing y publicar **`ceexp 4.1.0` + `ceexp-core 4.1.0`** en PyPI. | `ADR-0015` aceptado y `AGENTS.md §2.1` actualizado; crate verde en `cargo publish --dry-run` (y publicado en `crates.io`), CI 100 % verde en 5 plataformas + `wasm32`, y release `v4.1.0` en vivo. |

---

## 3. Decisiones Congeladas y Nombres Conformes con `AGENTS.md §1`

1. **Alcance único (`v4.1.0`):** Se incluyen las **5 épicas completas** (`E1`–`E5`, issues `#347`–`#365`) dentro del Milestone `v4.1.0`.
2. **Orden de ejecución aprobado:** `E1` (`B1.1` → `B1.2` → `B1.3`) → `E2` → `E3` → `E4` → `E5`.
3. **Nombres de crate conformes con `AGENTS.md §1` (verificados libres en `crates.io` con `HTTP 404` el 2026-12-17):**
   - **`ceexp-int`** o **`ceexp-bigint`** (cumplen sin discusión con `AGENTS.md §1`: sin nombres personales/coloquiales en identificadores públicos sobre algoritmos clásicos, y unifican marca directamente con `ceexp` y `ceexp-core` en PyPI, Zenodo y JOSS).
4. **Tres movimientos fuera de `4.1.0` (2026-12-20):** el autor mueve (i) `B4.2` parte 2 (`NLPReal` sobre `Ball`, fila del ticket `#360`) a `4.2.0`; (ii) la cuadratura `tanh–sinh` certificada (punto (1) de `B4.3`, `#361`) a `4.3.0`, porque necesita `ComplexBall`: el spike no tiene cota certificada de discretización (a 256 bits devuelve 34,9–38,2 dígitos sin certificar, frente a 75,2–75,6 certificados de Arb); y (iii) dos costos medidos en el PR `#407` a $10^7$ términos de fracción continua, a `4.2.0`: `from_ceexp` revisa cada término decodificado con `_parse_int_term` (1,08 s de 1,98 s) y `_select_ceexp_codec` recorre cada término en Python (0,30 s de los 0,91 s de `to_ceexp`). Ninguna de las dos direcciones de `G-E4` pasa a API pública en `4.1.0`: el QMC de Kronecker queda documentado con su resultado (pierde frente a Sobol' con aleatorización en 91 de las 120 celdas) y el JSON `schema_version = 2` sigue congelado como en `4.0.0`. La decisión 1 (cinco épicas completas) se entiende con estas excepciones.
5. **Fase 2 de `B5.1` y de `B5.2` fuera de `4.1.0` (2026-12-21):** el autor mueve a `4.2.0` la fase 2 de `B5.1` (`#363`: el censo particionado de semiprimos a $10^{10}+$) y la de `B5.2` (`#364`: los barridos completos §7–§8 a $10^9$). Sus partes 1 (PRs `#391` y `#392`) quedan en `4.1.0`, y la decisión 1 se entiende también con esta excepción.
6. **Fase 2 de `B3.2` descartada (2026-12-30):** el autor descarta lo que el PR `#387` dejó para después en `#357`: (i) el estado racional de frontera en cada bloque, que en forma exacta ocuparía unos 850 MB en un certificado de $10^7$ términos con bloques de 50.000 (estimación por el tamaño de los continuantes), frente a los 8,84 MB del archivo entero; y (ii) el índice binario, porque el índice en JSON ya cabe en los 37,6 KB de la cabecera de ese certificado. El criterio de aceptación del ticket se cumple sin ellos. `#361` sale del Milestone `v4.1.0` y queda abierto para la `4.3.0`, según la decisión 4.
