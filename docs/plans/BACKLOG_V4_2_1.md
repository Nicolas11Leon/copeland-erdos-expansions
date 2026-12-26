# Backlog Maestro `ceexp v4.2.1` — «Afinado sin Pérdidas»

- **Estado:** **Plan aprobado y congelado el `2026-12-26`; ciclo en curso.** 6 épicas (`E1`–`E6`) y 23 tickets atómicos (`V421-1.1`–`V421-6.2`, issues `#497`–`#518` y `#531`). **Ampliación del `2026-12-26`** (decisión del usuario): `V421-1.6` (`#531`), el fallo intermitente de QEMU en `asm-levels` que volvió a aparecer en el CI de `#490`.
- **Regla de secuencia (decisión del usuario, `2026-12-26`):** la `4.3.0` no sale hasta que la línea `4.2` quede perfecta, según el criterio de cierre del §0. Lo que no llegue a la `4.2.1` sale en una `4.2.2` (o siguiente), no en la `4.3.0`.
- **Milestone GitHub:** `v4.2.1` (Milestone `#6`, issues **`#497`–`#518`** y **`#531`**, etiquetas `libreria` y `v4.2.1-fix`).
- **Línea base en producción:** `ceexp 4.2.0` + `ceexp-core 4.2.0` en PyPI (contrato nativo `14`, 5 ruedas `abi3` y sdist, con atestaciones de *Trusted Publishing*), GitHub Release `v4.2.0` sobre `6d7df02`, versión de software en Zenodo `10.5281/zenodo.25637999`, y `ceexp-bigint 0.1.0` en `crates.io`.
- **Destino de contrato nativo:** `14` (sin cambio; ver la regla del contrato en el §0).
- **Documentos relacionados:** [`README.md`](README.md), [`BACKLOG_V4_2.md`](BACKLOG_V4_2.md), [`HORIZONTE_V4_A_V8.md`](HORIZONTE_V4_A_V8.md), [`../native/contract.md`](../native/contract.md), [`../readers_and_buffers.md`](../readers_and_buffers.md), [`../adrs/0004-nucleo-rust-opcional-ceexp-core.md`](../adrs/0004-nucleo-rust-opcional-ceexp-core.md), [`../adrs/0010-version-3-0-ruedas-multiplataforma-reproducibles.md`](../adrs/0010-version-3-0-ruedas-multiplataforma-reproducibles.md).
- **Fuentes técnicas consolidadas:** auditoría local de rendimiento y corrección de `4.2.0` (`2026-12-25`: áreas `S00`–`S21`, recorridos `G01`–`G10` y prototipos `B`, `C` y `D`), reproducción independiente de sus casos `P0` sobre `v4.2.0` (`2026-12-25`), puntos abiertos y diagnósticos de *layout* de la corrida oficial de `#451`, la prueba intermitente de `pow_real` que apareció en el CI de `#489` y el fallo intermitente de QEMU en `asm-levels` que volvió a aparecer en el CI de `#490`.

---

## 0. Propósito de `v4.2.1` y Frontera Exacta con `v4.3.0`

**`v4.2.1` es una versión de corrección y optimización sin pérdida de funcionalidad.** Cierra los fallos que encontró la auditoría (escrituras incompletas que se informan como completas, claves de caché ambiguas, lotes que se recorren a sí mismos sin fin, iteradores del usuario que pierden un elemento, respuestas que dependen de una consulta anterior y racionales simples que hoy agotan la precisión) e incorpora, una por una, las optimizaciones medidas (las de velocidad ganaron en 11 de 11 parejas): división de intervalos `3,57×` (pi a 100.000 cifras `1,45×`), punto racional `6,19×`, ventanas con denominadores incompatibles `4,55×`, concatenación y relleno `2,4×`–`2,9×` y lotes de un millón de filas con pico de `46` → `8 MiB`. La API pública, el formato `.ceexp`, los resultados y el contrato nativo no cambian.

**Qué significa «sin perder funcionalidad»:**
1. **API:** los 560 nombres públicos (`benchmarks/api_compat.py` frente a `tests/fixtures/api_golden.json`), sus firmas y sus valores por defecto quedan iguales. Ningún valor por defecto cambia en silencio (tampoco el tamaño de bloque `.ceexp`).
2. **Resultados:** `terms`, `carries`, extremos canónicos, `terms_sha256`, `interval_sha256` y los bytes `.ceexp` son idénticos a `4.2.0` en todo lo que `4.2.0` ya respondía bien, en los cuatro motores (`stdlib`, `gmpy2`, `rust`, `auto`) y en los dos niveles de `ceexp-bigint` (`scalar` y `asm`).
3. **Cambios observables permitidos:** solo donde `4.2.0` da una respuesta demostrablemente errónea o un error evitable: un recuento de bytes falso (`S07`), un recorrido que no termina (`S08`), un elemento de más leído de un iterador ajeno (`S12`), una entrada de caché de otra consulta (`S16`), un `PrecisionLimitError`, `ValueError` o `ZeroDivisionError` donde el valor exacto existe (`S03`, `S04`, `S05`) y un verificador que acepta tipos inválidos o lanza en vez de responder `False` (`S11`). Cada uno va con su prueba y su línea en el `CHANGELOG`.
4. **Excepciones:** se conservan las clases y los mensajes del contrato probado. El prototipo `C` cambió una clase, un mensaje y el orden de las peticiones de precisión, y por eso la suite lo rechazó.
5. **Velocidad:** ningún caso queda más lento que en `4.2.0`, `4.1.0`, `3.0.1` o `dashu` por encima del umbral de ruido del `1 %` (protocolo `A5.2`).

**Frontera estricta con `v4.3.0`:** en `v4.3.0` queda **únicamente**:
1. **Análisis complejo y Fourier certificado**, sin cambios respecto de [`BACKLOG_V4_2.md`](BACKLOG_V4_2.md): `ComplexBall`, FFT certificada, series de Fourier, `tanh–sinh` (`#361`) y fracciones continuas complejas de Hurwitz.
2. **Toda función, parámetro o valor por defecto nuevo que propone la auditoría:** lectura de primos por ventanas (`S11`), estimador optativo de escala para lotes (`S08`: pasar de escala 100 a 300 da hasta `42,8×` en sumas mixtas), destino por bloques para la concatenación (`S12`), accesos nuevos por `array` o búfer en el puente (`S20`), conversión decimal sin el límite del intérprete (`S09`) y una estrategia propia de seno y coseno para extremos interiores (`S03`).

**Los PR abiertos con la etiqueta `4.3.0` no son funciones nuevas, así que pasan a la línea `4.2`:** `#490` (cotas mínimas sin vulnerabilidades conocidas) y `#486` (aceleración de `from_dec` en `ceexp_bigint`) cambian lo que se publica y son los tickets `V421-1.5` y `V421-3.6`; `#487` (informe de alineación y de aarch64) alimenta `V421-5.1`; `#485`, `#489` y `#463` solo tocan el CI, informes o documentación interna, y el usuario puede fusionarlos cuando quiera (`#489` sí toca el `README.md`, que es la portada en PyPI). Al entrar en `qa`, la línea del `CHANGELOG` de cada uno pasa a la versión `4.2.x` en que salga.

### Criterio de Cierre de la Línea `4.2` (condición para publicar la `4.3.0`)

Decisión del usuario (`2026-12-26`): la `4.3.0` no sale hasta que la línea `4.2` quede perfecta. Ningún trabajo de la `4.3.0` entra en `qa` antes, porque con dos ramas permanentes todo lo que está en `qa` sale en la siguiente versión. «Perfecta» se mide así:
1. **Los 23 tickets cerrados** con su meta cumplida, `P2` incluidos. Lo que no llegue a la `4.2.1` sale en una `4.2.2` (o siguiente) con este mismo plan.
2. **Cero fallos conocidos:** todas las reproducciones de la auditoría (`S00`–`S21`) son pruebas normales en verde, o tienen una decisión documentada en el §3.
3. **Cero regresiones sin explicar** (por encima del `1 %`, protocolo `A5.2`) frente a `4.2.0`, `4.1.0`, `4.0.0`, `3.0.1` y `dashu`, en x86_64 y aarch64.
4. **Cero fallos intermitentes conocidos** en el CI y en `proptest`.
5. **Solo pasa a la `4.3.0`** lo que exige una función, un parámetro, un valor por defecto o un formato nuevos (punto 2 de la frontera).

### Principios y Candados No Negociables (`AGENTS.md` + `ADR-0001`–`0015`)
1. **Cambios pequeños y reversibles:** un ticket, un PR a `qa`, que se puede revertir solo. Ningún prototipo de la auditoría (`B`, `C`, `D`) se incorpora en bloque: `B` dio `0,992×` en el recorrido conjunto (4 victorias de 11) y aún tiene casos abiertos.
2. **Prueba antes que arreglo:** cada fallo entra primero como prueba que falla sobre `4.2.0` (corpus congelado de `V421-1.1`), con su ejemplo mínimo y un oráculo exacto independiente (`Fraction` o enteros, sin atajos internos; `AGENTS.md` §2.2).
3. **Python primero, Rust después:** un cambio de semántica entra en Python con sus pruebas y luego en Rust, con paridad bit a bit. **Regla del contrato:** el contrato sigue en `14` mientras ningún ticket cambie la semántica de un kernel nativo. Si alguno la cambia, el contrato pasa a `15` en ese PR (un `ceexp-core 4.2.0` instalado se rechaza y se usa Python con resultados idénticos, `ADR-0004`) y el extra pasa a `rust = ["ceexp-core~=4.2.1"]`.
4. **Protocolo `A5.2`:** controles A/A′, alternancia, umbral de ruido del `1 %`, mediana y p95, memoria por `VmHWM`/`VmRSS` (nunca `ru_maxrss` tras `fork()`), series estables y descartadas, y resultados adversos publicados. Las cifras de la auditoría se midieron en Linux x86_64 (Intel Core i5-10300H), CPython 3.12.3 y Rust 1.100; cada PR las vuelve a medir y la corrida oficial añade aarch64.
5. **Cero dependencias, `unsafe` aislado y sin estado global:** el núcleo sigue en la biblioteca estándar, `ceexp_core` conserva `#![forbid(unsafe_code)]` y la biblioteca nunca toca `sys.set_int_max_str_digits()` ni la precisión global de `decimal`.

---

## 1. Mapa de Épicas `v4.2.1`

```mermaid
flowchart LR
    E1["E1: Contratos de E/S,\nconsumo y caché\n(S00, S07, S08, S12, S16)"] --> E2["E2: Progreso, signo\ny puntos exactos\n(S03, S04, S05)"]
    E1 --> E3["E3: Velocidad sin cambio\nde resultados\n(S02, S06, S08, S11, S12)"]
    E1 --> E4["E4: Memoria acotada\ny arranque\n(S01, S04, S08, S13)"]
    E2 --> E3
    E3 --> E6["E6: Corrida A5.2\ny release v4.2.1"]
    E4 --> E6
    E5["E5: Evidencia por\narquitectura y guías\n(S07, S09, S17-S21)"] --> E6
```

| Épica | Issue | Enfoque principal | Tickets | Puerta |
| :--- | :---: | :--- | :--- | :---: |
| **`E1`** | — | Corpus congelado de `4.2.0`, escrituras completas, contrato de consumo de iteradores, caché sin ambigüedad, cotas de dependencias sin vulnerabilidades conocidas y un CI sin fallos intermitentes | `V421-1.1`–`V421-1.6` (`#497`–`#501` y `#531`) | `G-E1` |
| **`E2`** | — | Respuestas independientes de la historia: progreso y signo en `NLPReal` y funciones elementales, ruta racional exacta en las expansiones | `V421-2.1`–`V421-2.4` (`#502`–`#505`) | `G-E2` |
| **`E3`** | — | Aceleraciones con los mismos resultados: intervalos, ventanas, rango decimal, verificación, testigos y `from_dec` del motor | `V421-3.1`–`V421-3.6` (`#506`–`#511`) | `G-E3` |
| **`E4`** | — | Memoria acotada en lotes, análisis y nodos de `NLPReal`, y arranque corto | `V421-4.1`–`V421-4.3` (`#512`–`#514`) | `G-E4` |
| **`E5`** | — | Evidencia por arquitectura antes de tocar umbrales y guías de uso sin cambiar valores por defecto | `V421-5.1`–`V421-5.2` (`#515`–`#516`) | `G-E5` |
| **`E6`** | — | Corrida oficial `A5.2` y publicación conjunta de `ceexp 4.2.1` y `ceexp-core 4.2.1` | `V421-6.1`–`V421-6.2` (`#517`–`#518`) | `G-E6` |

---

## 2. Desglose Detallado por Épica y Tickets Atómicos

### Épica 1 (`E1`) — Contratos de E/S, Consumo de Iteradores y Caché

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V421-1.1`** | `#497` | `S00` + CI de `#489` | `P0` · S · Bajo | **Congelar `4.2.0` como referencia:** `tests/fixtures/frozen_v4_2_0.json` con la API (560 nombres), resultados (`terms`, `carries`, `terms_sha256`, `interval_sha256`), clases y mensajes de excepción, bytes `.ceexp` con metadatos fijados y entradas irregulares que hoy pasan inadvertidas al probar solo firmas y casos regulares; las reproducciones de la auditoría (`S03`, `S04`, `S05`, `S07`, `S08`, `S11`, `S12`, `S16`) entran como `expectedFailure`, que cada ticket convierte en prueba normal. Corregir también la prueba intermitente `transcendental_enclosures_satisfy_their_identities` (`rust/ceexp_core/tests/properties.rs`): debe condicionar a `x.lo().is_positive()` y no a `num > 0`, porque con 8 bits `1/257` se encierra como `[0, 1/256]` y la biblioteca hace bien en rechazarlo; va aquí para que todos los PR del ciclo corran sobre un CI estable. | Suite determinista en `stdlib`, `gmpy2`, `rust` y `auto`; `proptest` sin fallos con 4.096 casos y 40 semillas. Cada PR posterior solo puede cambiar entradas marcadas como fallo conocido. |
| **`V421-1.2`** | `#498` | `S07` (`P0.1`) | `P0` · S · Medio | **Escrituras completas en `CeexpBlockWriter.finish_into`** (`certificate.py:1734`, el único `fp.write` del paquete): escribir cada parte hasta agotarla sobre vistas `memoryview` sin copia; un retorno parcial continúa con el resto; `None` de un flujo crudo (`io.RawIOBase`) significa «bloquearía» y lanza `BlockingIOError` con los bytes ya entregados; `None` de un destino que no es crudo se sigue tratando como escritura completa, porque muchos objetos de usuario no devuelven nada (`def write(self, b): self.parts.append(bytes(b))`) y el prototipo `B`, que los rechaza, los rompería; `0` o un valor fuera de `[0, len]` lanzan `OSError` sin reintentar en bucle; el escritor se cierra una sola vez y devuelve los bytes realmente entregados; el docstring advierte que un destino externo puede quedar parcial ante un error. | Hoy, con un destino de 7 bytes por llamada, informa 975 bytes y entrega 16. Tras el arreglo: mismo archivo byte a byte con cuotas de 1 a 7 bytes y con destinos normales; error verificable en `0`, `None` crudo, negativo, exceso y excepción en la segunda llamada; los destinos que hoy funcionan siguen igual, también los que devuelven `None`; `s07write` sin regresión. |
| **`V421-1.3`** | `#499` | `S08` + `S12` (`P0.3`) | `P0` · S · Medio | **Contrato de consumo de iteradores.** (a) `ScaledRationalBatch.__iter__` y `extend` (`experimental/batch.py:161,201`): el recorrido ve las filas que existían al empezar, sin copia completa en el caso normal y con la misma correspondencia de excepciones; decisión documentada en el docstring y el `CHANGELOG` (el módulo es `experimental`). (b) `pad_func` (`operators/positional.py:56–79`, ruta de concatenación y relleno para iteradores): `islice` antes de enumerar para no leer un elemento de más, cero lecturas con `max_digits=0`, `sys.maxsize` por portabilidad y el trato actual de los límites booleanos, ahora documentado. | `b.extend(b)` y `b.extend(iter(b))` terminan con el doble exacto de filas (hoy ninguno de los dos termina); los 24 casos de alias del prototipo `D`, un iterador ya empezado y un generador que envuelve al lote; con `iter([1, 2, 3, 4])`, `max_terms=0` deja `[1, 2, 3, 4]` y `max_terms=2` deja `[3, 4]`; listas y rangos dan la salida de `4.2.0` en los 4 motores. |
| **`V421-1.4`** | `#500` | `S16` (`P0.2`, baja a `P1`) | `P1` · S · Bajo | **Clave e integridad de la caché de `ExperimentMatrix`** (`engine/runner.py:39–100`): clave versionada sobre una serialización sin ambigüedad (JSON canónico de la tupla), comprobar al leer que familia, operador, ventana y huella coinciden con la petición, validar el esquema sin coerciones (`max_cf_term` entero no negativo, tipos exactos), tratar un JSON truncado o alterado como fallo de caché (recalcular sin excepción), y escribir con archivo temporal más `os.replace`, limpiando el temporal si falla. Baja a `P1` porque la colisión exige nombres con el carácter nulo y la caché es local. | Resueltas las tres reproducciones (`("A\0B", "C")` frente a `("A", "B\0C")`, `max_cf_term=-7` y JSON truncado); dos escritores simultáneos y recuperación tras un corte; las entradas de `4.2.0` se recalculan sin error; mismos resultados con caché fría y caliente. |
| **`V421-1.5`** | `#501` | `#490` | `P1` · S · Bajo | **Cotas mínimas sin vulnerabilidades conocidas** (el PR `#490`, ya en verde, pasa a este ticket): `setuptools>=84.1` para construir (PEP 639 pide 77; 84.1 es la primera sin las vulnerabilidades conocidas de las anteriores) y `mpmath>=1.3` en el extra `benchmark` (CVE-2021-29063); el crate de banco `rust_bigint_bench` deja de poder publicarse. | El núcleo sigue sin dependencias; el sdist y las ruedas se construyen igual y de forma reproducible; la línea del `CHANGELOG` pasa a la `4.2.1`. |
| **`V421-1.6`** | `#531` | `asm-levels` (CI de `#490`) | `P1` · S · Bajo | **Fallo intermitente del paso de QEMU en `asm-levels`** (`.github/workflows/ci.yml`: binarios musl estáticos que se ejecutan con `qemu-x86_64 -cpu …`): las pruebas de la biblioteca `ceexp_core` fallaron tres veces (`2026-12-18`, `2026-12-19` y `2026-12-26`, la última en el CI de `#490`) con el mismo error del arnés de pruebas, `io error when listing tests: … "Bad address"` (`EFAULT`), siempre en el primer segundo, con pruebas en curso distintas y en tres CPU emuladas distintas; con la compilación glibc bajo QEMU no se reprodujo en 30 corridas. Reproducirlo con el target musl, encontrar la causa (código propio, `libtest`, musl o el emulador de usuario) y corregirla en su origen; si está en el emulador, mitigarla solo para las CPU emuladas (un hilo de pruebas o del *pool*, o un reintento limitado a ese error exacto). Lo añadió el usuario el `2026-12-26` (criterio de cierre del §0, punto 4). | Causa documentada con su reproducción (tasa de fallo antes y después, con el número de corridas); el paso de QEMU completo pasa en local y en el CI sin ese error; ninguna prueba, CPU ni nivel deja de ejecutarse y cualquier otro fallo sigue rompiendo el job; la biblioteca publicada no cambia, salvo que la causa esté en código propio. |

**Puerta `G-E1`:** las reproducciones de `S07`, `S08`, `S12` y `S16` son pruebas normales en verde en los 4 motores, el corpus de `4.2.0` sigue intacto salvo los fallos conocidos, ni `proptest` ni el paso de QEMU de `asm-levels` fallan al azar y los 31 checks del CI están en verde.

---

### Épica 2 (`E2`) — Progreso, Signo y Puntos Exactos: Respuestas Independientes de la Historia

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V421-2.1`** | `#502` | `S05` (`P1.2`, sube a `P0`) | `P0` · M · Medio | **Ruta racional exacta en las expansiones de `NLPReal`** (`compute/real.py:761`, `_certify_map`): si el valor es un racional conocido, obtener los términos de Engel, Pierce, fracción continua y Lüroth con su recurrencia entera exacta en lugar de volver a encerrarlo en intervalos diádicos, que no deciden el término en un extremo de cilindro como `1/3`; conservar la prueba de prefijo común para recintos genuinos y la ruta de expansiones personalizadas; extraer antes la validación de dominio compartida (`_rational_interval_terms` la presupone); construir el certificado completo solo cuando se pide, sin omitir la verificación final. Sube a `P0` porque hoy fallan peticiones válidas sobre racionales simples (`NLPReal(Fraction(1, 3)).engel(1, max_digits=200)` lanza `PrecisionLimitError`). | `6.328/6.328` peticiones (los 489 racionales reducidos de $(0,1)$ con denominador $\le 40$, todos los prefijos de hasta 4 términos) contra una recurrencia entera independiente y el certificado puntual: hoy 1.183 lanzan excepción; fuera de dominio y tras la terminación, la excepción de hoy; egipcia voraz en los mismos 489 puntos hasta 8 términos; mismos términos y huellas en todo lo que `4.2.0` ya respondía; `1234/7919` con 4 términos $\ge 6\times$ y $\sqrt 2$ con 10 términos $\ge 1{,}8\times$ en Python puro. |
| **`V421-2.2`** | `#503` | `S04` (`P0.4`) | `P0` · M · Alto | **Progreso y signo en la división y la potencia real de `NLPReal`** (`compute/real.py:263–313`): un criterio común en `bound` y `steps`; si el valor exacto prueba el signo, usarlo; con un intervalo ambiguo, refinar hasta el presupuesto y distinguir `PrecisionLimitError` de una violación de dominio demostrada; respetar el presupuesto por llamada también en nodos interiores (hoy `cf(1000, max_digits=16)` arranca a 12.000 bits); decidir y documentar el ajuste `cap < d` → `d + 64`; la potencia real pide hoy solo 32 bits de guarda. Parte de la pista del prototipo `D` (protocolo antiguo para oráculos generales, búsqueda ampliada cuando el divisor racional no nulo es conocido, base exacta positiva refinada) sin cambiar excepciones, mensajes ni el orden de las peticiones de precisión. Si la ruta nativa (`pow_real_interval`) repite el patrón, se corrige después en Rust con la regla del contrato del §0. | La respuesta no depende de consultas anteriores (frío = caliente en el corpus dirigido): `(NLPReal(Fraction(1, 1 << 128)) ** NLPReal(2)).digits(10, rounding="nearest")` sin `ValueError` y `1 / 2^-5000` sin `ZeroDivisionError`; los 36 casos de signo y precisión y los 4 de excepciones del prototipo `D` en los 4 motores; la suite actual intacta. |
| **`V421-2.3`** | `#504` | `S03` (`P0.4`) | `P0` · M · Medio | **Progreso en funciones elementales con recintos anchos** (`compute/transcendentals.py:49`, `ln_interval`, y `:181`, `atan_interval`): detectar la falta de progreso (en `ln`, el extremo pequeño reescalado ya es cero y sacar raíces lo deja en cero; en `atan`, la reducción reproduce el mismo intervalo) y devolver una señal específica para que la capa superior pida más bits usando la monotonía en cada extremo; nada de capturas amplias de `ValueError`; justificar el tope de 128 reducciones. Seno y coseno quedan fuera (necesitan otra estrategia; `4.3.0`). Si la ruta nativa repite el patrón, se corrige después en Rust con la regla del contrato del §0. | Las 8 consultas frías terminan con el redondeo esperado (hoy superan un segundo); `200/200` casos $\log(2^{-j})$ terminan (hoy 113 en frío); 24 extremos a 64, 128 y 256 bits contra sumas racionales con resto acotado; mismos resultados en los 4 motores. |
| **`V421-2.4`** | `#505` | `S04` (`sqrt`) | `P1` · S · Bajo | **Raíz cuadrada exacta de racionales que son cuadrados** (`compute/real.py:1024`, `sqrt`): reconocer con dos `isqrt` y dos cuadrados que $\sqrt{n/d}$ es racional para una fracción irreducible no negativa y devolver el valor exacto. El atributo interno `_exact_rational` se conoce antes; no es API. | `400/400` redondeos de $\sqrt{(i/100)^2}$, $1 \le i \le 100$, en los 4 modos (hoy 112/400); `sqrt(2)` a 1.280 dígitos sin regresión; coste medido con cuadrados de $10^5$ y $10^6$ bits. |

**Puerta `G-E2`:** ninguna respuesta del corpus dirigido depende de consultas anteriores, `6.328/6.328` y `200/200` en verde y las excepciones del contrato intactas.

---

### Épica 3 (`E3`) — Velocidad sin Cambio de Resultados

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V421-3.1`** | `#506` | `S02` (`P1.1`) | `P1` · S · Medio | **División de intervalos y conversión racional con dos divisiones** (`compute/interval_ops.py:220`, `iv_from_rational`: `divmod` y sumar uno al cociente superior si el resto no es cero; `:298`, `iv_div`: conservar el rechazo si el divisor toca cero, absorber su signo negando e invirtiendo, y redondear hacia fuera solo los dos extremos que fija la monotonía). Pasa de 8 divisiones enteras a 2. | Oráculo de las cuatro esquinas: 12.000 divisiones y 12.000 conversiones por motor, escalas de 0 a 2.048 bits, ambos signos y ceros, con extremos idénticos a `4.2.0`; división grande `43,1` → `~12,3 µs`; pi a 100.000 cifras $\ge 1{,}4\times$ en Python puro y con `gmpy2` (banco: `651` → `454 ms`); `G02`, `G04` y `G09` con las mismas huellas; paridad con `bin_interval.rs`. |
| **`V421-3.2`** | `#507` | `S08` (`_common_scale`) | `P1` · S · Bajo | **Salida temprana del mínimo común múltiplo** (`experimental/batch.py:272`): dejar de acumular en cuanto el mcm parcial supera `scale << 20`, punto en que la regla actual ya descarta la ruta compacta. No cambia el umbral. | 4.000 denominadores difíciles con ancho 8: `87,5` → `~19,3 ms` ($\ge 4\times$); 100.000 filas casi regulares sin regresión; misma representación y exactitud. |
| **`V421-3.3`** | `#508` | `S12` (`P1.4`) + `#451` (puntos 8 y 16) | `P1` · S · Bajo | **Concatenación y relleno de `range` en Python puro** (`operators/positional.py`): especializar el `range` decimal no negativo, sin recortes y con hueco constante corto con `"".join(map(str, ...))`; el resto de casos sigue por la ruta general y la ruta Rust no cambia. Cierra con margen el `+3 %` por *layout* que quedó anotado en `#451`. | 3.200 salidas idénticas (tamaños, orden y límites variados, negativos, tipos y ceros); 300.000 términos $\ge 2{,}3\times$ en concatenación y $\ge 2{,}8\times$ en relleno en Python puro y con `gmpy2` (auditoría: `2,40×` y `2,94×`); el límite de `str(int)` se comporta igual. |
| **`V421-3.4`** | `#509` | `S06` | `P2` · M · Medio | **Verificación sin viajes JSON innecesarios** (`certificate.py`, medido con `benchmarks/profile_verify_breakdown.py`): primero optimizar la reconstrucción matemática en Python (recertificar es el 72–93 % del tiempo a 20.000 dígitos); después, si el consumidor ya tiene un objeto validable, verificarlo sin serializarlo y volver a leerlo (en Rust, leer el JSON es el 35,1 % del tiempo en Lüroth y el 29,9 % en fracción continua). Se mantienen el recálculo independiente y todos los campos de integridad. | Mismo veredicto y mismos campos comprobados; la detección de alteraciones sigue igual (260 certificados con 1.560 cortes aleatorios por configuración); verificación de 20.000 dígitos más rápida en los 4 mapas y sin regresión en ninguno. |
| **`V421-3.5`** | `#510` | `S11` (`P1.5`) | `P1` · S · Bajo | **Verificador de testigos robusto** (`generators/rings.py:399`, `PrimePurityCertificate.verify`): rechazar el denominador cero y los tipos inválidos, incluidos flotantes numéricamente equivalentes, antes de factorizar o indexar, y responder `False` en vez de propagar excepciones. | `False` en las 7 alteraciones de la auditoría (hoy acepta 3 y propaga 4) y en un corpus de datos mal formados; el corpus válido se acepta igual; contrato documentado en `docs/api.md`. |
| **`V421-3.6`** | `#511` | `#486` + `#451` (punto 20′) | `P1` · S · Bajo | **El vector de `parse_chunks` en registros entre llamadas al kernel** (el PR `#486`, ya en verde, pasa a este ticket; `rust/ceexp_bigint/src/radix.rs`): la tabla de kernels se lee una vez por llamada y la capacidad se comprueba antes de cada `push`, así el bucle de Horner deja de recargar el puntero y la longitud desde la pila. Cierra la diferencia de `from_dec` a $10^3$ dígitos que `4.1.0` trajo frente a `4.0.0` (+1,6–1,7 %). Es el primer cambio de `ceexp-bigint` desde `0.1.0`. | `from_dec` a $10^3$ dígitos en `0,956` de `qa` en x86_64 y `0,974` en aarch64, con A/A′; mismas huellas en `scalar` y `asm`; ningún punto de la telemetría más de un `1 %` más lento; `ceexp-bigint` pasa a `0.1.1`. |

**Puerta `G-E3`:** cada aceleración se repite en 11/11 parejas A/B con control A/A′ y 0 diferencias de huella, y ningún caso queda más de un `1 %` más lento.

---

### Épica 4 (`E4`) — Memoria Acotada y Arranque Corto

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V421-4.1`** | `#512` | `S08` + `S13` (`P1.3`) | `P1` · M · Medio | **Construcción y análisis por trozos:** `ScaledRationalBatch.from_numerators` (`experimental/batch.py:108`) comprueba los dos extremos de un `range` sin materializarlo y empaqueta los generadores en trozos de 1.024; `analyze_modular_thermometer` (`analyzers/modular_stats.py:78`) reduce cada 1.024 parejas con productos enteros exactos y combina los parciales en árbol. | Un millón de filas desde rango o generador por debajo de 10 MiB de pico trazado (hoy `45,8` y `46,2 MiB`); los cuatro escenarios de memoria terminan con `RLIMIT_AS` de 64 MiB (hoy tres dan `MemoryError`); termómetro de 200.000 valores de `67,5` a `~25 MiB`; excepciones exactas (marcadores y desbordamientos a ambos lados de 1.024 y 2.048, tres tipos de `array`, 45 autoextensiones); 39 medias contra `Fraction`; memoria retenida por fila como mucho `0,3 B` por encima de `4.2.0`, o compactar al final si el lote se conserva mucho tiempo; velocidad sin regresión. |
| **`V421-4.2`** | `#513` | `S04` (objetos) | `P2` · S · Medio | **Operaciones de `NLPReal` como objetos con `__slots__` en lugar de cierres** (`compute/real.py`; la clase ya tiene `__slots__`, pero cada nodo guarda cierres). | Pico de 10.000 escalares de `4,39` a `~2,0 MB`; `s04obj` $\ge 1{,}1\times$; `pickle`, `copy`, `repr`, subclases y referencias débiles se comportan igual; el grafo de 10.000 sumas y la profundidad 1.024 sin regresión. |
| **`V421-4.3`** | `#514` | `S01` | `P2` · M · Medio | **Carga diferida del paquete** (`src/ceexp/__init__.py`, PEP 562): construir el mapa de nombres desde el módulo público y resolver cada nombre en su primer acceso. | Importar de `83` a `~20 ms` en Python puro (procesos cortos); `__all__`, `dir(ceexp)`, `from ceexp import *`, importaciones relativas, `pickle`, `mypy --strict` de un consumidor, la documentación y la primera llamada idénticos en los 4 motores; primer acceso concurrente seguro. Si algo difiere y no se puede igualar, el ticket pasa a `4.3.0`, porque cambiaría el comportamiento. |

**Puerta `G-E4`:** un millón de filas por debajo de 10 MiB de pico, los cuatro escenarios bajo 64 MiB virtuales y la API idéntica (560 nombres).

---

### Épica 5 (`E5`) — Evidencia por Arquitectura y Guías de Uso

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V421-5.1`** | `#515` | `S17`–`S21` + `#487` | `P2` · M · Bajo | **Evidencia antes de tocar umbrales:** instrumentar el algoritmo despachado en cada producto y cuadrado (`S18`), localizar dónde se repite el MCD en el nivel superior y medir la normalización diferida de racionales acumulados (`S17`; a 100.000 cifras el MCD cuesta 21,9 ms frente a 3,6 ms de la división con resto), medir por separado lista, `array` y vista de búfer en el puente (`S20`), y CPU, memoria proporcional y espera por proceso e hilo (`S21`), en x86_64 y aarch64. Con el informe de `#487`, decidir las opciones de alineación de código de las ruedas y explicar o corregir las diferencias que `4.1.0` trajo frente a `4.0.0` en aarch64 (`mul` y `sqr` a $10^3$, `from_dec` a $10^4$ y `pi_interval` a $10^6$: de 1,1 % a 1,8 %). El espejo escalar se mantiene (`S19`: escalar frente a automático de `1,57×` a `1,84×` a 100.000 cifras). | Informe en `benchmarks/results/` con A/A′. Un umbral o una opción de compilación solo cambia si gana en las dos arquitecturas sin ningún caso más de un `1 %` más lento; si no, se queda como está y la diferencia queda explicada en el informe. |
| **`V421-5.2`** | `#516` | `S07`, `S09`, `S21` y radicales | `P2` · S · Bajo | **Guías de uso sin cambiar valores por defecto:** elegir el tamaño de bloque `.ceexp` según la carga (32, 256 o 2.048 términos: 132.077, 38.744 o 26.738 bytes frente a lecturas p50 de 18, 78 o 520 µs en Python), la diferencia de `operators/positional.py` (`str(int)` con el límite del intérprete) frente a `int_to_digits`, un proceso y una sola capa de paralelismo como punto de partida, y el caso medido de `rad_sequence_buffer` (17,6 ms y 29,8 MiB frente a 23,3 ms y 34,4 MiB con lista) en [`../readers_and_buffers.md`](../readers_and_buffers.md). | `docs/tutorial.md`, `docs/api.md` y `docs/readers_and_buffers.md` con fragmentos ejecutables que pasan la puerta 5 de `AGENTS.md`; sin cambios de API ni de valores por defecto. |

**Puerta `G-E5`:** informe por arquitectura y guías ejecutables publicados, ningún umbral ni opción de compilación cambiados sin evidencia en las dos arquitecturas, y las diferencias de aarch64 frente a `4.0.0` explicadas.

---

### Épica 6 (`E6`) — Corrida Oficial `A5.2` y Release `v4.2.1`

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V421-6.1`** | `#517` | `A5.2` | `P0` · M · Bajo | **Corrida oficial del candidato:** `qa` frente a `4.2.0` y `4.1.0`, con la tabla de `3.0.1` y `dashu`; 16 cargas × 4 configuraciones × 11 rondas con A/A′, en x86_64 en reposo y en el runner aarch64; matriz de equipos modestos (`RLIMIT_AS` de 64 y 96 MiB) y latencias p50/p95. Cada alerta por encima del `1 %` se explica con un diagnóstico A/A′ o de *layout* como en `#451`, incluidas las dos que la auditoría dejó abiertas: `radicals +rust` (`1,048` en 31 rondas sin cambio de código en esa ruta) y el pico de `expansions +rust+gmpy2` (`34,99` → `37,82 MiB`, que depende del estado del proceso). | 0 regresiones sin explicar frente a `4.2.0` y `4.1.0`; huellas idénticas en los 4 motores; informe `benchmarks/results/release_4.2.1_vs_4.2.0.md` con los resultados adversos publicados. |
| **`V421-6.2`** | `#518` | `ADR-0010` | `P0` · S · Bajo | **Release `v4.2.1`:** versión `4.2.1` en `ceexp.__version__` y en `rust/Cargo.toml`, `CHANGELOG`, contrato `14` salvo la regla del §0; PR `qa` → `main` con los 13 checks obligatorios; el usuario publica el GitHub Release `v4.2.1`, que lanza `publish.yml` (*Trusted Publishing*: `ceexp` rueda y sdist, `ceexp-core` 5 ruedas `abi3` y sdist) y la versión de software en Zenodo. `ceexp-bigint` pasa a `0.1.1` por `V421-3.6` (`ADR-0015`) y el usuario lo publica en `crates.io`. | Las 9 puertas de `AGENTS.md` en verde (con `bibcheck --online`), ruedas reproducibles, los 31 checks del CI, PyPI con atestaciones y la tabla del §5 completa. |

**Puerta `G-E6`:** corrida `A5.2` sin regresiones sin explicar y `4.2.1` publicada en PyPI con atestaciones.

---

## 3. Decisiones Descartadas por Evidencia (No Rehacer)

| Propuesta descartada | Razón medida |
| :--- | :--- |
| **Incorporar el prototipo `B` en bloque** | El recorrido conjunto dio `0,992×` (4 victorias de 11), siguen abiertos el iterador sobre el propio lote y dos casos de refinamiento, y `radicals +rust` subió `1,048` sin cambio de código en esa ruta. Se integra por piezas, un ticket cada vez. |
| **Prototipo `C`** (refinamiento extendido y longitud inicial del lote) | Pasó los casos dirigidos, pero la suite detectó dos fallos y un error en cada entorno: cambió la excepción al dividir por una diferencia nula, un mensaje y el orden de las peticiones de precisión. |
| **Capturar `ValueError` de forma amplia en las funciones elementales** | Oculta violaciones de dominio reales; `V421-2.3` usa una señal específica de falta de progreso. |
| **Caché global de nodos de `NLPReal`** | En el grafo de 10.000 sumas el oráculo compartido se llamó una sola vez, también a profundidades 1, 128 y 1.024: no hay trabajo repetido que ahorrar. |
| **Cambiar umbrales, despacho o el espejo escalar de `ceexp_bigint` con medidas de una sola máquina** | Las 24 huellas coinciden y el espejo escalar sigue siendo la referencia; faltan aarch64 y máquinas antiguas (`V421-5.1`). |
| **Cambiar el tamaño de bloque `.ceexp` por defecto** | Es una decisión de la carga: 32 términos pagan casi cinco veces el tamaño de 2.048 a cambio de lecturas unas 29 veces más rápidas en Python. Se documenta (`V421-5.2`). |
| **Prometer 16 B por escalar general** | La lista de 30.000 `NLPReal(i)` baja de 439.671 a 199.947 B por posición; la meta de 8–16 B solo aplica a la fila regular del lote (8,18 B). |
| **Un búfer artificial para mover el pico de RSS de `expansions`** | Crear y liberar un `bytearray` en el proceso observador invierte las medianas: el efecto depende del estado del proceso, no del código medido. |
| **Sustituir la lista pública de `rad_sequence` por la vista de 64 bits** | Cambia el contrato de la función; la vista ya existe (`rad_sequence_buffer`) para quien la acepte. |
| **Relajar el límite de `str(int)` desde la biblioteca** | Prohibido por `AGENTS.md` §2.2; una conversión sin límite sería una función nueva, explícita y con presupuesto (`4.3.0`). |
| **Publicar una cifra única de aceleración para `ceexp 4.2.1`** | Las ganancias son por carga: el recorrido conjunto es inconcluso (`0,992×`). |

---

## 4. Orden de Ejecución y Plan de Contingencia

1. **Bloque 0 (referencia y CI estable):** `V421-1.1` → `V421-1.5`; `V421-1.6` entra en cuanto se añade (`2026-12-26`), porque un CI intermitente afecta a todos los PR del ciclo.
2. **Bloque 1 (`P0`, corrección):** `V421-1.2` (`S07`) → `V421-2.1` (`S05`) → `V421-2.2` (`S04`) → `V421-2.3` (`S03`) → `V421-1.3` (consumo).
3. **Bloque 2 (`P1`, velocidad y memoria):** `V421-3.1` → `V421-3.2` → `V421-3.3` → `V421-3.6` → `V421-2.4` → `V421-3.5` → `V421-1.4` → `V421-4.1`.
4. **Bloque 3 (`P2`: pueden quedar para una `4.2.2`, pero la `4.3.0` los espera):** `V421-4.2` → `V421-3.4` → `V421-4.3` → `V421-5.1` → `V421-5.2`.
5. **Bloque 4 (publicación):** `V421-6.1` → `V421-6.2`.

> **Regla de contingencia:** cada ticket se fusiona en su propio PR hacia `qa`, con la prueba que fallaba, su oráculo exacto, A/A′ sobre las cargas que toca y verificación en los 4 motores. Un ticket con una sola diferencia de huella sin explicar o una regresión sin explicar por encima del `1 %` sale de la `4.2.1` y se reintenta en una `4.2.2`, sin bloquear al resto; solo pasa a la `4.3.0` si exige cambiar la API, un valor por defecto o el formato. Los tickets `P2` no frenan la `4.2.1`: si no están listos cuando cierran los `P0` y `P1`, salen en una `4.2.2`, y la `4.3.0` los espera (criterio de cierre del §0). Si `V421-2.2` no logra cerrar los oráculos sin signo demostrable, esos casos conservan la excepción de `4.2.0` (documentada) y se arreglan solo los demostrados.

---

## 5. Cierre del Ciclo: Resultado Medido de Cada Ticket

Se completa al cerrar cada ticket (PR, fecha y resultado medido frente a su meta).

| Ticket | PR | Resultado medido |
| :--- | :---: | :--- |
| — | — | Plan aprobado el `2026-12-26`; se completa al cerrar cada ticket. |
