# Backlog Maestro `ceexp v4.2.0` — «El Súper Salto»

- **Estado:** **Ciclo cerrado y publicado en producción (`2026-12-25`)** — `ceexp 4.2.0` (rueda y sdist) y `ceexp-core 4.2.0` (5 ruedas `abi3` y sdist, contrato `14`) en PyPI, con atestaciones de *Trusted Publishing*, y GitHub Release `v4.2.0` sobre `6d7df02`; `ceexp-bigint` sigue en `0.1.0`. 6 épicas (`E1`–`E6`), 30 tickets atómicos (`V42-1.1`–`V42-6.2`); plan aprobado y congelado el `2026-12-21`, resultados en la [sección 5](#5-cierre-del-ciclo-resultado-medido-de-cada-ticket).
- **Milestone GitHub:** `v4.2.0` (Milestone `#5`, issues **`#417`–`#452`**, etiqueta `v4.2-engine`).
- **Línea base en producción:** `ceexp 4.1.0` + `ceexp-core 4.1.0` en PyPI (contrato nativo `13`, 5 ruedas `abi3` + `wasm32`, 716 tests) y `ceexp-bigint 0.1.0` en `crates.io` (`MIT OR Apache-2.0`, 0 dependencias externas).
- **Destino de contrato nativo:** `13 → 14`.
- **Documentos relacionados:** [`README.md`](README.md), [`BACKLOG_V4_1.md`](BACKLOG_V4_1.md), [`HORIZONTE_V4_A_V8.md`](HORIZONTE_V4_A_V8.md), [`RAMAS_ESTUDIO_FUTURO.md`](RAMAS_ESTUDIO_FUTURO.md), [`../native/contract.md`](../native/contract.md), [`../terminology.md`](../terminology.md), [`../../benchmarks/results/release_4.1.0_vs_4.0.0.md`](../../benchmarks/results/release_4.1.0_vs_4.0.0.md).
- **Fuentes técnicas consolidadas:** superauditoría local `v4.1.0` (`2026-12-21`, tareas `A01`–`D04`), perfil local (`2026-12-19`), diferidos formales de `v4.1.0` (`#360`, `#363`, `#364`, `#407`) y resultados de Papers 22–23 (`LP26v`, `LP26w`).

---

## 0. Propósito de `v4.2.0` y Frontera Exacta con `v4.3.0`

**`v4.2.0` es el gran salto de madurez, velocidad real, memoria acotada y rigor absoluto sobre toda la aritmética real, entera, de certificados y de investigación.** Al cerrar `v4.2.0`, la biblioteca queda sin fallos silenciosos conocidos, sin penalizaciones en `auto`, con teoremas-algoritmo activos en `stdlib` y Rust (`iter_tau_r_records` ~`76×`, `algebraic` ~`28×`), con `Ball` realmente maduro (redondeo conjunto + trascendentes nativas sin delegar a `BinInterval`) impulsando `NLPReal` sin límite práctico de recursión, con *streaming* por bloques `.ceexp` v3 para escalar a `100M+` dígitos en equipos modestos, con lotes compactos exactos (`≤ 8–16 B/fila`) y con las campañas científicas `10^9` / `10^{10}+` cerradas.

**Frontera estricta con `v4.3.0`:** en `v4.3.0` queda **únicamente**:
1. **Análisis Complejo y Fourier Certificado:** `ComplexBall` ($\mathbb{C}$), FFT certificada $O(N \log N)$ (Cooley–Tukey / Bluestein) + exposición pública de la NTT de `ceexp_bigint`, series de Fourier certificadas, graduación rigurosa de cuadratura `tanh–sinh` certificada (`#361`, con cota de discretización en $\mathbb{C}$), cuadratura oscilatoria y fracciones continuas complejas de Hurwitz sobre $\mathbb{Z}[i]$.
2. **Correcciones menores** que aparezcan en uso tras desplegar `v4.2.0`.

### Principios y Candados No Negociables (`AGENTS.md` + `ADR-0001`–`0015`)
1. **Cero dependencias obligatorias:** el núcleo Python (`pyproject.toml`), `ceexp-bigint` y `ceexp_core --no-default-features` mantienen **0 dependencias externas** (prohibido enlazar OpenSSL o librerías C externas).
2. **Aislamiento de `unsafe`:** `rust/ceexp_core` conserva `#![forbid(unsafe_code)]`; todo `unsafe` vive únicamente en `rust/ceexp_bigint/src/asm` con espejo `scalar`, comentarios `// SAFETY:`, páginas de guarda ASan, Miri, QEMU y SDE.
3. **Paridad bit a bit inquebrantable:** ninguna optimización se activa si altera términos, acarreos, extremos canónicos o huellas SHA-256 en ninguno de los cuatro backends (`stdlib`, `gmpy2`, `rust+scalar`, `rust+asm`). Cuando se corrige un error real (como `V42-1.2`), primero se fija el ejemplo mínimo, el oráculo exacto y la política de compatibilidad.
4. **Protocolo `A5.2` + telemetría real:** controles A/A′, alternancia, umbral de ruido del `1 %`, reporte de series estables y descartadas, mediana + p95 + memoria medida vía `VmHWM`/`VmRSS` (nunca `ru_maxrss` tras `fork()`), y publicación honesta de resultados adversos.

---

## 1. Mapa de Épicas `v4.2.0` (`#417`–`#452`)

```mermaid
flowchart LR
    E1["E1 (#417): Contratos Blindados,\nCero Bugs Silenciosos,\nDespacho auto e Higiene"] --> E2["E2 (#418): Super Salto Algoritmico\n(tau_r 76x, algebraic 28x,\ndigitos, redondeo)"]
    E1 --> E3["E3 (#419): Certificados sin\nConversiones + .ceexp v3\n2x + Streaming 100M+"]
    E1 --> E4["E4 (#420): Ball Nativo + NLPReal\nIterativo + Lotes 8-16 B\n+ Demo 1M Fuera de Nicho"]
    E2 --> E5["E5 (#421): Primitivas Papers 22-23,\nFDR Rapido y Campanas\n10^9 / 10^10+ + OEIS"]
    E3 --> E5
    E4 --> E5
    E5 --> E6["E6 (#422): Corrida A5.2, Equipos\nModestos, ADR-0016 y\nRelease v4.2.0"]
```

| Épica | Issue | Enfoque principal | Tickets (`Issues`) | Puerta |
| :--- | :---: | :--- | :--- | :---: |
| **`E1`** | `#417` | Contratos blindados, bugs silenciosos `P0`, despacho `auto` e higiene total | `V42-1.1`–`V42-1.5` (`#423`–`#427`) | `G-E1` |
| **`E2`** | `#418` | Súper salto algorítmico (`tau_r` $76\times$, `algebraic` $28\times$, dígitos, criba adaptativa, salida decimal) | `V42-2.1`–`V42-2.6` (`#428`–`#433`) | `G-E2` |
| **`E3`** | `#419` | Certificados sin conversiones triples, `.ceexp` v3 rápido (`#407`), *streaming* `100M+` y *zero-copy* | `V42-3.1`–`V42-3.6` (`#434`–`#439`) | `G-E3` |
| **`E4`** | `#420` | `NLPReal` iterativo, `Ball` nativo (redondeo conjunto + trascendentes nativas + `#360`), buffers y lotes `8–16 B` | `V42-4.1`–`V42-4.6` (`#440`–`#445`) | `G-E4` |
| **`E5`** | `#421` | Primitivas Papers 22–23 en `ceexp.generators.rings`, `fdr_sieve`, campañas `#363`/`#364`, OEIS `#204` y Paper 23 | `V42-5.1`–`V42-5.5` (`#446`–`#450`) | `G-E5` |
| **`E6`** | `#422` | Corrida oficial `A5.2` (cierre micro-desvíos `4.1.0`), equipos modestos, `ADR-0016` y release `v4.2.0` | `V42-6.1`–`V42-6.2` (`#451`–`#452`) | `G-E6` |

---

## 2. Desglose Detallado por Épica y Tickets Atómicos

### Épica 1 (`E1` — `#417`) — Contratos Blindados, Cero Errores Silenciosos, Despacho `auto` e Higiene Total

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V42-1.1`** | `#423` | `A01` | `P0` · S · Bajo | **Congelar corpus frontera `v4.1.0`:** suite dorada en `tests/` con semillas, tamaños, casos frontera (`±1/8`, `1/10`, `3/20`, profundidades `512`/`1024`, denominadores $2^{32768}$), contrato `13`, excepciones y SHA-256. | Suite determinista en `stdlib`, `gmpy2` y `rust` sirviendo de línea base inmutable. |
| **`V42-1.2`** | `#424` | `A02` | `P0` · S · Medio | **Redondeo exacto de racional conocido en `NLPReal.digits`:** corregir `src/ceexp/compute/real.py:201–252` usando `divmod(a * 10**d, b)` para `floor`, `ceil`, `truncate` y `nearest` (empates hacia $+\infty$), preservando contexto, validaciones, `-0.0` y vía diádica para no racionales. | **`2.080/2.080` casos frontera en verde** en los 3 motores (0 `PrecisionLimitError` en `1/10`, `3/20`, etc.) + test que garantiza no entrar al refinamiento diádico. |
| **`V42-1.3`** | `#425` | `A03` | `P0` · S · Medio | **Desambiguar truncamiento vs. recinto exterior:** documentar por signo la semántica de truncamiento en `src/ceexp/compute/interval_ops.py:459–559` y `rust/ceexp_core/src/bin_interval.rs:553` (conservando la API actual en `±1/8`) y añadir una operación explícita de cotas exteriores certificadas (`floor` inferior / `ceil` superior). | `7.168/7.168` comparaciones de truncamiento idénticas a `4.1.0` + pruebas por desigualdad exacta `lo_dec <= x <= hi_dec` en ambos signos y cruce por cero en Python y Rust. |
| **`V42-1.4`** | `#426` | Perfil 19-dic | `P0` · M · Medio | **Recalibración del despacho `auto` (`rust` vs. `gmpy2`) en CF y `algebraic`:** eliminar la penalización silenciosa donde `auto` con ambos aceleradores rinde `2×` peor que `rust` solo en `algebraic` (`484 ms` vs `237 ms`) y ~`40 %` peor en `expansions` (`190 ms` vs `135 ms`). | `auto <= min(rust, gmpy2)` dentro del `1 %` (`A5.2`) en las 16 cargas de `bench_release.py` con paridad SHA-256. |
| **`V42-1.5`** | `#427` | Cierre 4.1 | `P0` · S · Bajo | **Higiene cierre `v4.1.0`:** (a) arreglar los 2 enlaces `rustdoc` rotos en `rust/ceexp_core/src/operators.rs` y activar `RUSTDOCFLAGS="-D warnings"` en CI; (b) sincronizar `docs/plans/README.md` y `BACKLOG_V4_1.md`; (c) estandarizar en `benchmarks/` lectura de RAM vía `VmHWM`/`VmRSS`; (d) limpiar `PYTHONPATH` en `tests/test_backend_selector.py:31–40`. | `cargo doc` con 0 avisos en CI, planes al día y `test_backend_selector.py` verde tanto en venv como por `PYTHONPATH`. |

**Puerta `G-E1`:** Cero bugs silenciosos conocidos en fronteras racionales, `auto <= min(rust, gmpy2)` dentro del `1 %`, `rustdoc -D warnings` verde y 31/31 checks de CI en verde.

---

### Épica 2 (`E2` — `#418`) — Súper Salto Algorítmico: Teoremas-Algoritmo y Cero Trabajo Repetido

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V42-2.1`** | `#428` | `A05` | `P1` · M · Medio | **Enumeración directa por bloques $P_k P_j$ para `iter_tau_r_records(1, 2)` en Python:** aplicar la caracterización de Papers 16 y 21 ($\tau_2(P_k P_j) = \binom{k}{2} + j$, $0 \le j \le k$, $P_j < q_{k+1}$) en `src/ceexp/generators/composite.py:90–228,264` con cualquier `coprime_to`, conservando `value`, `score`, `exponents` y `primes`. | Oráculo por múltiplos hasta `20.000`, `1.122` combinaciones de límites, `22` prefijos sin cota, `1.389` registros a $10^{800}$ con digest `ec723371...`, **≥ 30×–70× en `stdlib`**, `-75 %` RAM y ejecución limpia bajo tope `40 MiB`. |
| **`V42-2.2`** | `#429` | `B06` + 19-dic | `P1` · M · Medio | **Especialización Rust de `iter_tau_r_records(1, 2)` + árbol sin `visited` para $r \ge 3$:** (a) llevar $r=1,2$ directo a `rust/ceexp_core/src/generators.rs:362–448` (con despacho por umbral en prefijos cortos); (b) sustituir el conjunto `visited` del montículo general ($r \ge 3$) por recorrido canónico del árbol de exponentes en Python y Rust. | **≥ 5×–8× en Rust** a $10^{300}$–$10^{800}$ (cerrando el desvío `+4,9 %` de `records +rust` de `4.1.0`), **≥ 1,8×** en $r \ge 3$, paridad bit a bit y 0 regresión en prefijos pequeños. |
| **`V42-2.3`** | `#430` | `A06` | `P1` · M · Medio | **Primera ventana de primos acotada y crecimiento adaptativo en `iter_primes`:** arrancar con ventana pequeña (`256`/`1.024`) y crecer adaptativamente al agotar el segmento para evitar el sobrecoste de pre-cribar `65.536` posiciones en flujos cortos. | Comparativa `64 / 256 / 1.024 / 65.536` en Python y Rust para `1, 10, 100, 10.000` primos y consumo completo; ganancia en prefijos cortos y 0 regresión en barridos largos. |
| **`V42-2.4`** | `#431` | Perfil 19-dic | `P1` · M · Medio | **Bisección especializada por lotes para raíces enteras irracionales (`algebraic`):** acelerar $x^n - k = 0$ irracional en `src/ceexp/algebraic.py` y núcleo nativo (`460 ms → 16 ms` en $\sqrt[3]{2}$ a `3.000` términos), protegiendo casos racionales, dominios, presupuestos de bits y dejando intacto el camino general de Sturm. | **≥ 20× en `algebraic` ($\sqrt[3]{2}$, 3.000 términos)** con extremos, términos, pasos y SHA-256 idénticos en `stdlib`, `gmpy2` y `rust`. |
| **`V42-2.5`** | `#432` | Perfil 19-dic | `P1` · S · Bajo | **Formateo de primos de 5–8 cifras por pares en `copeland_erdos_digits`:** tabla/emisión por pares en `rust/ceexp_core/src/sieve.rs`, validando todas las transiciones de anchura ($10^4 \to 10^8$) en `x86_64` y `aarch64`. | **≥ 1,30× sobre `4.0.0`/`4.1.0`** a `2.000.000` dígitos con salida idéntica byte a byte. |
| **`V42-2.6`** | `#433` | `A07` | `P1` · S · Medio | **Cancelación de potencias de dos y formateo único en salida decimal de reales:** cancelar $t = \min(p, d)$ antes de multiplicar $a/2^p \cdot 10^d$, decidir el signo una sola vez y formatear una sola cadena cuando ambos extremos coinciden (Python y Rust). | **≥ 1,20× frío y ≥ 1,65× tibio** a `30.000` cifras de $\sqrt{2}$, pasando `7.168` casos de redondeo, cruce por cero y extremos idénticos. |

**Puerta `G-E2`:** `records` y `algebraic` acelerados en un orden de magnitud, `digits` por encima de `4.0.0`/`4.1.0`, y 0 diferencias de SHA-256.

---

### Épica 3 (`E3` — `#419`) — Certificados Sin Conversiones Redundantes, `.ceexp` v3 Ultra-Rápido y Streaming `100M+`

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V42-3.1`** | `#434` | `B01` | `P1` · M · Medio | **Unificación de `_canonical_base_endpoints` y validación única en `certificate.py`:** refactorizar `src/ceexp/certificate.py:1151,1955–1959` para validar y materializar secuencias una vez, usar sucesor decimal en base 10 y conversiones rápidas en bases $2,4,8,16,32,256$ sin modificar `sys.set_int_max_str_digits`. | `1.365` certificados + `25` inválidos + `76` ida-y-vuelta hasta `100.001` posiciones con `OK` estricto y huellas idénticas; **≥ 2×–4,8×** en tuplas de `32.768` dígitos y `-25 %+` RAM trazada. |
| **`V42-3.2`** | `#435` | `B02` + `B03` | `P1` · M · Medio/Alto | **Alineación diádica + sucesor textual + intento corto CF en `certify_rational_interval`:** (a) alinear denominadores potencias de dos con desplazamientos y reutilizar texto en extremos iguales o consecutivos (`1,34×–1,57×`); (b) en CF de intervalo ($n \le 128$, alta precisión) ensayar recinto exterior de $6n+64$ bits aceptándolo solo si certifica los $n$ términos pedidos y cayendo al cálculo exacto si no (nunca en callbacks de usuario). | Las `64` semillas (`adjacent`, `equal`, `width20`, no diádicos) con dictámenes `OK` y huellas idénticas; barrido $n \in \{0,1,24,128,129\}$ y fronteras racionales. |
| **`V42-3.3`** | `#436` | `B04` · `#407` | `P1` · M · Alto | **Constructor interno validado en `from_ceexp` (sin re-parseo `_parse_int_term`):** en `src/ceexp/certificate.py:521,1833`, introducir entrada interna para términos ya decodificados como `int` exactos por los códecs `.ceexp` v3 (eliminando `1,08 s / 1,98 s` a $10^7$ términos), con una única validación común de invariantes y conservando `bytes(payload)` en `L1582` y validación íntegra en JSON/`from_dict`. | **≥ 1,5×–2,0× en lectura nativa** ($10^5, 10^6, 10^7$ términos); `14/14` pruebas binarias, `150` mutaciones de 1 bit y mutaciones coherentes de campos rechazadas igual en 3 backends; `scripts/verify_ceexp.py` 100 % compatible. |
| **`V42-3.4`** | `#437` | `B05` · `#407` | `P2` · M · Medio | **Fusión de `_select_ceexp_codec` en pasada obligatoria de escritura:** en `src/ceexp/certificate.py:614`, determinar la admisibilidad del códec durante un recorrido ya obligatorio sin segunda pasada Python. | Integrar **solo** si mejora el tiempo total de `to_ceexp` (`> 1 %`, `A5.2`) con bytes 100 % idénticos hasta $10^7$ términos y todos los bordes. |
| **`V42-3.5`** | `#438` | Streaming `100M+` | `P1` · L · Medio | **Streaming nativo por bloques en `.ceexp` v3 (`CeexpBlockWriter` / `iter_blocks`):** escribir y leer/verificar archivos `.ceexp` v3 bloque a bloque desde un iterador sin materializar `100M` `PyLong` en una tupla Python (atacando el pico `4,59 GiB → < 500 MiB`), con formato en disco 100 % idéntico a `ADR-0014` (`schema_version = 3`). | Identidad byte a byte con `to_ceexp`, `scripts/verify_ceexp.py` `OK` y pico RAM `< 256–512 MiB` en pruebas de `10M–100M` términos. |
| **`V42-3.6`** | `#439` | `A04` + `B07` | `P1` · M · Bajo | **Guía ejecutable y API *zero-copy* para `CeexpReader` y buffers nativos:** documentar y probar la reutilización de `CeexpReader` (`3,15×` Rust / `2,16×` stdlib) y el consumo directo de `primes_up_to_buffer`/`rad_window` sin `.tolist()` (`6,77×`), añadiendo helpers de agregación/ventanas con recuperación limpia en `stdlib`. | Ejemplos ejecutables verificados en CI con y sin extensión Rust. |

**Puerta `G-E3`:** Lectura `.ceexp` v3 ~`2×` más rápida, tuplas ~`4,8×`, *streaming* byte-a-byte idéntico a `ADR-0014` con memoria acotada, y cero cambios de formato en `schema_version = 2` ni `3`.

---

### Épica 4 (`E4` — `#420`) — `Ball` Nativo (Trascendentes + Redondeo Conjunto), `NLPReal` Iterativo y Lotes Compactos `8–16 B`

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V42-4.1`** | `#440` | `C01` | `P1` · L · Alto | **Evaluación iterativa en postorden con pila explícita en `NLPReal`:** eliminar la recursión de Python en `src/ceexp/compute/real.py`, preservando el orden exacto de operaciones, DAGs con hojas compartidas y cachés, liberación de referencias y excepciones de callbacks sin elevar `sys.setrecursionlimit`. | Profundidades `128` hasta `10.000` (y `65.536` local) sin `RecursionError` en 3 backends, con huellas idénticas a `4.1.0` en `≤ 256`. |
| **`V42-4.2`** | `#441` | `C02` · `#360` | `P1` · M · Alto | **Redondeo conjunto en `Ball::to_bin_interval`:** corregir `rust/ceexp_core/src/ball.rs:883–895` alineando centro $m$ y radio $r$ una vez, sumando/restando exactamente y redondeando una sola vez por extremo ($[\lfloor m-r \rfloor, \lceil m+r \rceil]$), con desplazamientos comprobados, límite `MAX_BITS`, retorno conservador ante separaciones extremas y 0 `unwrap`. | `18.590+` combinaciones contra `Fraction` con 0 escapes; `53/53` parejas iguales a `BinInterval` con guarda 12 (vs. `0/53`); `PROPTEST_CASES=4096` + Miri en verde. |
| **`V42-4.3`** | `#442` | `#360` *(clave)* | `P1` · L · Alto | **Trascendentes nativas en `ball.rs` (`exp`, `ln`, `atan`, `sin_cos`) sin delegar a `BinInterval`:** hoy `rust/ceexp_core/src/ball.rs:958–1061` delega el punto medio a `exp_interval`/`ln_interval`/`atan_interval`/`sin_cos_interval` (`0,99×`). Implementar la evaluación del punto medio directamente sobre aritmética de punto único/`Ball` + reducción de argumento + *binary splitting* sobre `Int`/NTT (conservando la vía monótona adaptativa de `ln` cerca de cero). | **≥ 1,7×–3,0× más rápido que `BinInterval`** a `4.096–65.536` bits, 0 escapes en `4.096` casos `proptest`, oráculos independientes y Miri en verde. Deja el cimiento exacto de `ComplexBall` (`v4.3.0`). |
| **`V42-4.4`** | `#443` | `C03` · `#360` | `P1` · L · Alto | **Despacho selectivo de `NLPReal` sobre `Ball` (contrato `14`):** activar `Ball` solo donde gana mediblemente (`≥ 4.096` bits o cadenas largas `≥ 16` ops; nunca en `128–1.024` bits aislados donde pierde `0,50×–0,79×`), con verificación de paridad y retorno automático a `BinInterval` en fronteras o salidas que exigen extremos canónicos (`interval_sha256`). | **`NLPReal.digits(10^4–10^5)` ≥ 2×–4× más rápido que `4.0.0` y `4.1.0`** (`A5.2`), menor pico RAM (`-40 %` en tablas), 0 discrepancias en las `360` fronteras ni en `terms`/`carries`/huellas. |
| **`V42-4.5`** | `#444` | `C04`+`C06`+`C07` | `P2` · L · Alto | **Buffers temporales por llamada, política de hilos y calibración `ceexp-bigint`:** (a) reutilizar buffers propiedad de la llamada con tope de retención en `mul`/`div` de `Ball` e `Int`; (b) política conservadora de hilos prestados sin mutar globales (1 hilo por defecto en equipos modestos); (c) revisar cortes Karatsuba/Toom/NTT en `x86_64` y `aarch64` manteniendo intacto el despacho ASM de `radix.rs`. | Medición separada de picos de tablas/cadenas a `10^4–10^6` bits en `ball_memory.rs` con retención acotada; ensayos rotados `1/2/4` hilos; solo cambiar cortes si ganan en cargas reales. |
| **`V42-4.6`** | `#445` | `C05` + fuera nicho | `P1` · M · Medio | **Lote compacto exacto (`ScaledRationalBatch`, `8–16 B/fila`) + demo 1M mediciones:** contenedor opt-in sobre `array('q')`/`array('Q')` (y recorrido nativo opcional con promoción a `Int`) con escala común y excepciones exactas (`≤ 8,01 B/fila` en escala común, `≤ 16–18 B/fila` con excepciones, reducciones `sum`/`mean`/ventanas a ~`6,78×`), más caso demostrador reproducible de **1.000.000 de mediciones racionales exactas** (ventanas, empates exactos y exportación `.ceexp`) contrastado honestamente contra `Fraction` y listas Python. | Recuperación exacta 1-a-1, sumas verificadas contra fórmula cerrada y `Fraction`, bytes vivos y pico medidos en `0 / 1 / 10 %` excepciones y reporte honesto de ganancias frente a lista Python. |

**Puerta `G-E4`:** `NLPReal` iterativo sin `RecursionError`, `Ball` nativo ganando en aritmética y trascendentes (`0` escapes en `proptest` + Miri), `NLPReal.digits(10^4–10^5)` en `≥ 2×–4×` con paridad total, y `ScaledRationalBatch` + demo de 1M mediciones verificados.

---

### Épica 5 (`E5` — `#421`) — Primitivas Papers 22–23, Tamiz FDR Rápido, Campañas `10^9` / `10^{10}+` y Paquete OEIS

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V42-5.1`** | `#446` | Papers 22–23 | `P1` · M · Bajo | **Nuevas primitivas en `ceexp.generators.rings` (Python + Rust opcional):** añadir `decimal_super_unit_irreducibles` ($M_k^{(b)}$ / $\mathcal{N}_k^{(b)}$ vía SPF + predecesor $b$-suave), `certify_prime_purity_thresholds(base)` (ventana de escala $[L, p_1 L]$ hasta $P_7\# = 510{,}510$) y `hereditary_irreducible_tree` ($T_k^{(b)}$). Sincronizar `docs/api.md` y `docs/terminology.md`. | Paridad 100 % en `stdlib`, `gmpy2` y `rust`; valida tablas completas de Papers 22 y 23 con cobertura `≥ 90 %`. |
| **`V42-5.2`** | `#447` | Perfil 19-dic | `P2` · S · Bajo | **Optimización de `fdr_sieve` y verificador:** reducir objetos intermedios en el tamiz FDR de dos fases (`~1,33×–1,36×` sobre `4.000` hipótesis) conservando dictámenes y SHA-256 intactos. | Paridad exacta en `test_fdr_sieve.py` y ganancia medida `≥ 1,25×` en `4.000` registros. |
| **`V42-5.3`** | `#448` | `D01` · `#363` F2 | `P1` · L · Medio | **Censo particionado reanudable de semiprimos $g_b(pq) = 0$ a $10^{10}+$:** arnés particionado con manifiesto ordenado sin huecos ni solapes, reanudación tras interrupción, consumo directo de `primes_up_to_buffer` (`6,77×`) y presupuesto de RAM acotado; ejecutar censo $10^{10}+$ con tamiz FDR. | Cotejo exacto con tramo independiente, invariancia entre `1` y `N` particiones y manifiesto SHA-256 archivado. |
| **`V42-5.4`** | `#449` | `D02` · `#364` F2 + `#204` | `P1` · L · Medio | **Barridos particionados §7–§8 a $10^9$ y paquete OEIS (`#204`):** reutilizar el arnés de `#448` para §7 ($\Omega_{L,T}$) y §8 ($\mathbb{R}^{p,q}$ / ladrillos de Euler) a $10^9$ registrando coste por millón; preparar y validar *b-files* OEIS ($|D_k^{(10)}|$, $|D_k^{(2)}|$, $m_{\mathrm{imp}}(2, k)$, $M_{\max}(2, k)$, $\theta^*(P_m\#)$, $\Theta^*(P_m\#)$). | Invariancia por particiones, datasets SHA-256 y *b-files* verificados con `ceexp.verify.verify_bfile`. |
| **`V42-5.5`** | `#450` | Paper 23 (+24) | `P1` · S · Bajo | **Integración completa de Paper 23 (`LP26w`, PR `#416`)** —y Paper 24 si se concluye en el ciclo— en `papers/INDEX.yaml`, `refs/self.bib`, `README.md`, `docs/terminology.md` y CI. | `0` Overfull boxes en `compile-papers`, `bibcheck --online` `0` errores y `cross_validate_verifiers.py` idéntico en los 3 backends. |

**Puerta `G-E5`:** Campañas diferidas `#363`/`#364` cerradas con manifiestos reproducibles, primitivas de Papers 22–23 en la API pública y paquete OEIS validado.

---

### Épica 6 (`E6` — `#422`) — Validación Oficial `A5.2`, Equipos Modestos, `ADR-0016` y Release `v4.2.0`

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V42-6.1`** | `#451` | `D03` | `P0` · M · Bajo | **Corrida oficial `A5.2` en reposo + equipos modestos + segunda arquitectura:** correr `bench_release.py` y `telemetry.rs` frente a `4.1.0` y `4.0.0` cerrando explícitamente `records +rust`, `from_dec 1.000`, `zeta_em_cold` y `pi_interval`; perfil en procesos limpios con `40 / 56 / 128 / 256 MiB` (1 hilo) y repetición en `aarch64`. Publicar `benchmarks/results/release_4.2.0_vs_4.1.0.md` (incluidos resultados adversos). | `0` regresiones no justificadas (`> 1 %` `A5.2`) frente a `4.1.0` y `4.0.0`, y huellas SHA-256 idénticas en 4 backends. |
| **`V42-6.2`** | `#452` | `D04` | `P0` · M · Medio | **Auditoría final de compatibilidad, `ADR-0016`, contrato `14` y Release `v4.2.0`:** redactar `ADR-0016` si aplica, actualizar `docs/native/contract.md` (contrato `14`), `docs/api.md`, `CHANGELOG.md`, `README.md`, `docs/plans/README.md` y landing; pasar los 31+ checks de CI (`rustdoc -D warnings`, `PROPTEST_CASES=4096`, `CEEXP_FUZZ_EXAMPLES=400`, Miri, ASan, QEMU, SDE, MSRV, `wasm32`, 5 ruedas `abi3`, `bibcheck`, `compile-papers`, `verify-research`); publicar `ceexp-bigint` (solo si cambió), `ceexp-core 4.2.0` y `ceexp 4.2.0` en PyPI, GitHub Release `v4.2.0` y Zenodo. | `v4.2.0` publicada y verificada en `main`, PyPI (5 plataformas) y Zenodo con `0` dependencias externas. |

---

## 3. Decisiones Descartadas por Evidencia (No Rehacer)

| Propuesta descartada | Razón medida |
| :--- | :--- |
| **Migrar toda `NLPReal` a `Ball` sin filtro de tamaño** | A `128–1.024` bits aislados `Ball` es `0,50×–0,79×` (2× más lento) y en fronteras genera `144/360` diferencias válidas frente a `BinInterval`. Solo activar con despacho selectivo + *fallback* (`#443`). |
| **Cambiar el despacho ASM / poda inicial en `radix.rs`** | Gana `+2,9 %` en densos a costa de `-6,2 %` a `-9,4 %` en ceros iniciales y `-2,9 %` en `9.728` dígitos. Conservar despacho actual. |
| **Tabla textual Python para `_compute_terms_sha256`** | Gana `2,26×` en `stdlib` pero hunde Rust a `0,265×` (`3,8×` más lento). |
| **Quitar copia defensiva `bytes(payload)` en `certificate.py:1582`** | Permite mutación externa sobre `memoryview`/`bytearray` y duplicó el pico trazado (`95 KiB → 197 KiB`). |
| **Prometer `NLPReal` autónomo de 16 B** | En Rust `size_of` ya es `32 B Int`, `56 B Ball`, `72 B BinInterval` y `64 B` en Python. La meta `≤ 8–16 B/fila` aplica únicamente al lote compacto `ScaledRationalBatch` (`#445`). |

---

## 4. Orden de Ejecución y Plan de Contingencia

1. **Bloque 1 (Cimientos `P0` y victorias rápidas):** `#423` → `#424` → `#425` → `#426` → `#427` → `#428` → `#430` → `#431` → `#432` → `#433`.
2. **Bloque 2 (Certificados, `.ceexp` v3 y *streaming*):** `#434` → `#435` → `#436` → `#437` → `#438` → `#439` + `#429`.
3. **Bloque 3 (`NLPReal` iterativo, `Ball` nativo y lotes `8–16 B`):** `#440` → `#441` → `#442` → `#443` → `#444` → `#445`.
4. **Bloque 4 (Papers 22–23, campañas `10^9`/`10^{10}+`, `A5.2` y release):** `#446` → `#447` → `#448` → `#449` → `#450` → `#451` → `#452`.

> **Regla de contingencia:** cada ticket se fusiona en su propio PR hacia `qa` con prueba A/A′ y verificación en los 3 backends. Si `#443` (`NLPReal` sobre `Ball`) presenta una sola discrepancia no explicada en las `360` fronteras, permanece tras bandera opt-in hasta cerrar el `100 %` de paridad sin bloquear el resto de `v4.2.0`.

---

## 5. Cierre del Ciclo: Resultado Medido de Cada Ticket

Tiempos frente a `4.1.0` con el protocolo `A5.2` en el i5-10300H, salvo donde se indica. El detalle, los controles A/A y los casos adversos están en [`CHANGELOG.md`](../../CHANGELOG.md), sección `4.2.0`.

| Ticket | Issue | PR | Resultado | Meta |
| :--- | :---: | :---: | :--- | :---: |
| `V42-1.1` | `#423` | `#456` | Corpus congelado de `4.1.0`: 2.080 redondeos, 7.168 cotas decimales, 274 certificados, cadenas de raíces, contenedores `.ceexp` y registros, con oráculos propios y en los 3 motores | Cumplida |
| `V42-1.2` | `#424` | `#457` | 2.080 de 2.080 redondeos exactos; las 327 llamadas que `4.1.0` no podía certificar ya responden | Cumplida |
| `V42-1.3` | `#425` | `#458` | 7.168 de 7.168 textos de `4.1.0`; nueva `iv_to_decimal_enclosure`, comprobada en 2.016 intervalos | Cumplida |
| `V42-1.4` | `#426` | `#459` | `auto` a menos de un 1 % del más rápido en las 16 cargas, con las mismas huellas | Cumplida |
| `V42-1.5` | `#427` | `#460`, `#453` | `rustdoc` con `-D warnings` en CI, memoria leída de `VmHWM`, sonda del selector y planes al día | Cumplida |
| `V42-2.1` | `#428` | `#461` | $\tau_2$ hasta $10^{800}$: 71× en `stdlib` y −79 % de memoria; termina bajo un tope de 40 MiB | Cumplida |
| `V42-2.2` | `#429` | `#461`, `#474` | $r = 1, 2$ con `rust`: 0,11 del tiempo; $r = 3$ a $5$: 2,7× a 3,3× con `rust` y 4,6× a 9,6× sin él. La vía directa de `#428` sirve a todos los motores, sin gemela en Rust | Cumplida |
| `V42-2.3` | `#430` | `#464` | Primeros 1 a 100 primos en 0,010 a 0,018 del tiempo (`stdlib`) y 0,062 a 0,165 (`rust`); barridos largos sin cambio | Cumplida |
| `V42-2.4` | `#431` | `#465` | $\sqrt[3]{2}$ a 3.000 términos: 54× en `stdlib`, 53× con `gmpy2`, 28× con `rust` y 56× con ambos | Cumplida |
| `V42-2.5` | `#432` | `#466` | 1,44× a 2.000.000 de dígitos (1,46× frente a `4.0.0`), con una caché de cifras altas en vez de la tabla de pares | Cumplida |
| `V42-2.6` | `#433` | `#467` | $\sqrt{2}$ a 30.000 cifras: 1,43× a 1,51× en frío y 1,99× a 2,27× en tibio | Cumplida |
| `V42-3.1` | `#434` | `#468` | Tuplas de 32.768 dígitos: 15,8× a 16,8× al certificar y 9,6× a 10,0× al verificar | Cumplida |
| `V42-3.2` | `#435` | `#469` | Las 64 semillas idénticas; 1,57× a 1,67× sin `gmpy2` y 6,1× a 7,2× con él | Cumplida |
| `V42-3.3` | `#436` | `#470` | `from_ceexp` con `rust`: 2,04× a 2,73×; los 129 errores y 150 cambios de un bit, como en `4.1.0` | Cumplida |
| `V42-3.4` | `#437` | `#471` | `to_ceexp` con `rust`: 1,42× a 1,85× en fracciones continuas, con los mismos bytes | Cumplida |
| `V42-3.5` | `#438` | `#472` | 100.000.000 de términos escritos con un pico de 77 a 79 MiB, frente a 933 MiB, byte a byte iguales | Cumplida |
| `V42-3.6` | `#439` | `#473` | [`docs/readers_and_buffers.md`](../readers_and_buffers.md), 52 ejemplos ejecutados en CI con y sin `ceexp-core`; `read_terms` y `rad_sequence_buffer` | Cumplida |
| `V42-4.1` | `#440` | `#475` | Cadenas de 10.000 nodos en las pruebas y de 65.536 en local; intervalos y peticiones de `4.1.0` | Cumplida |
| `V42-4.2` | `#441` | `#476` | Extremos exactos en 706.563 bolas; 53 de 53 casos iguales a `BinInterval` | Cumplida |
| `V42-4.3` | `#442` | `#477` | De 4.096 a 65.536 bits: `exp` 3,2× a 9,4×, `ln` 4,9× a 15,0×, `atan` 7,8× a 17,1×, `sin` 5,4× a 12,5× | Cumplida |
| `V42-4.4` | `#443` | `#478`, `#488` | De 10.000 a 100.000 cifras, en reposo: funciones elementales 13× a 18×; raíces 1,67× a 1,84×; constantes, sin ganancia (0,99× a 1,00×). Las mismas cifras y errores en las 1.440 llamadas de frontera | En parte: el 2× a 4× no se alcanza en raíces ni en constantes |
| `V42-4.5` | `#444` | `#483` | Hilos, buffers y cortes medidos; ningún cambio gana en cargas reales, así que se conservan ([informe](../../benchmarks/results/threads_buffers_cutoffs_x86_64.md)) | Cumplida |
| `V42-4.6` | `#445` | `#479` | 8,00 bytes por fila, 8,97 y 17,90 con 1 y 10 % de excepciones; la lista de numeradores enteros sigue siendo 1,07× a 2,9× más rápida, con 3 a 5 veces la memoria ([informe](../../benchmarks/results/scaled_rational_batch_x86_64.md)) | Cumplida |
| `V42-5.1` | `#446` | `#481` | Primitivas de los Papers 22 a 24, con las tablas de los manuscritos reproducidas y 98 % de cobertura | Cumplida |
| `V42-5.2` | `#447` | `#480` | 1,59× a 4.000 registros, con las mismas huellas | Cumplida |
| `V42-5.3` | `#448` | `#482` | Censo hasta $10^{14}$: 7 ceros, los 3 primeros de Paper 19 | Cumplida |
| `V42-5.4` | `#449` | `#484` | $0{,}0764924 < \Omega_\lambda < 0{,}0785567$; 13.645 ladrillos primitivos hasta $10^9$, ningún cuboide perfecto; 6 borradores OEIS con *b-files* | Cumplida |
| `V42-5.5` | `#450` | `#416`, `#454`, `#455`, `#462` | Papers 23, 24 y 25, publicados en Zenodo, y las demostraciones reforzadas de los Papers 19 a 22, en cuatro PR apilados | En curso |
| `V42-6.1` | `#451` | `#491` | Un SHA-256 por llamada y 40 de 40 huellas en las tres versiones, en x86_64 y en aarch64. Contra `4.1.0`, 62 de 64 celdas en 1,01 o menos en una CPU; las otras dos (`concatenation` y `padding` en Python puro) siguen la colocación en memoria del proceso. De las 4 desviaciones de `4.1.0`, 3 cerradas; `from_dec` a 1.000 cifras (1,009), explicada y con arreglo en `#486` para `4.3.0`. Consulta de bloque más lenta: 48,6 ms en `stdlib` y 9,2 ms en `rust` ([informe](../../benchmarks/results/release_4.2.0_vs_4.1.0.md)) | Cumplida |
| `V42-6.2` | `#452` | `#491` | API pública de `4.1.0` intacta (ningún nombre quitado ni firma cambiada; 10 nombres nuevos y 4 miembros nuevos de `CeexpReader`), contrato `14`, contenedores `.ceexp` legibles en ambos sentidos. Sin `ADR-0016`: las decisiones del ciclo están en las ampliaciones de [ADR-0006](../adrs/0006-reales-perezosos-en-python-sobre-nucleos-nativos.md) y [ADR-0014](../adrs/0014-contenedor-binario-entropico-ceexp-v3.md) | Cumplida |
