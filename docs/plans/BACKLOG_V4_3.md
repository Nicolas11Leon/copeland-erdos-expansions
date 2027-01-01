# Backlog Maestro `ceexp v4.3.0` — «El Plano Complejo»

- **Estado:** **Plan aprobado el `2026-12-30` y ampliado el `2026-12-31`; ciclo en curso.** 9 épicas (`E1`–`E9`) y 44 tickets atómicos (`V43-1.1`–`V43-9.8`, issues `#550`–`#583` y `#590`–`#597`, más `#361` y `#514`, que ya existían). El usuario lo aprobó con los ajustes de la auditoría de velocidad de ese mismo día (metas más altas en las funciones elementales y las integrales, y `V43-2.5` y `V43-2.6`) y con una regla nueva: que todo quede preparado para crecer sin arrastrar deuda (principio 8). La ampliación trae la meta de mercado del §0 y la épica `E9`. El §5 reúne las decisiones aprobadas.
- **Regla de secuencia:** la `4.3.0` esperaba a que la línea `4.2` quedara cerrada (decisión del usuario, `2026-12-26`). La `4.2.1` se publicó el `2026-12-30` con sus 24 tickets cerrados, así que el ciclo puede empezar.
- **Milestone GitHub:** `v4.3.0` (Milestone `#7`), etiquetas `libreria` y `v4.3-engine`.
- **Línea base en producción:** `ceexp 4.2.1` + `ceexp-core 4.2.1` en PyPI (contrato nativo `14`, 5 ruedas `abi3` y sdist, con atestaciones de *Trusted Publishing*, 1.070 pruebas), GitHub Release `v4.2.1` sobre `4a9aceb`, versión de software en Zenodo `10.5281/zenodo.25782146` y `ceexp-bigint 0.1.1` en `crates.io`.
- **Destino de contrato nativo:** de `15` en adelante. Cada PR que añade un kernel o cambia su semántica lo sube en uno, como pide [`../native/contract.md`](../native/contract.md); hay una docena prevista.
- **Documentos relacionados:** [`README.md`](README.md), [`BACKLOG_V4_2_1.md`](BACKLOG_V4_2_1.md), [`HORIZONTE_V4_A_V8.md`](HORIZONTE_V4_A_V8.md), [`RAMAS_ESTUDIO_FUTURO.md`](RAMAS_ESTUDIO_FUTURO.md), [`../native/contract.md`](../native/contract.md), [`../adrs/0004-nucleo-rust-opcional-ceexp-core.md`](../adrs/0004-nucleo-rust-opcional-ceexp-core.md), [`../adrs/0006-reales-perezosos-en-python-sobre-nucleos-nativos.md`](../adrs/0006-reales-perezosos-en-python-sobre-nucleos-nativos.md).
- **Fuentes técnicas consolidadas:** lo que reservaron para esta versión [`BACKLOG_V4_2.md`](BACKLOG_V4_2.md) y [`BACKLOG_V4_2_1.md`](BACKLOG_V4_2_1.md); la auditoría local del `2026-12-25` (áreas `S01`, `S03`, `S08`, `S09`, `S11`, `S12` y `S20`); los puntos abiertos de [`release_4.2.1_vs_4.2.0.md`](../../benchmarks/results/release_4.2.1_vs_4.2.0.md) (§10) y [`evidence_v4.2.1_x86_64_aarch64.md`](../../benchmarks/results/evidence_v4.2.1_x86_64_aarch64.md) (§9); y los prototipos del `2026-12-30` con la bibliografía del §6. Los de Python se midieron en el i5-10300H con otra carga y el procesador limitado por el equipo a 800 MHz (llega a 4.500); los de Rust (las cuatro funciones elementales, `tanh–sinh` y las precisiones enormes), a su velocidad normal y con otros programas abiertos. Por eso cada ticket vuelve a medir.

---

## 0. Propósito de `v4.3.0` y Frontera con `v5.0.0`

**`v4.3.0` lleva la garantía de `ceexp` al plano complejo.** Hasta hoy la biblioteca demuestra cada cifra y cada término de un número real. Esta versión hace lo mismo con números complejos, transformadas de Fourier, integrales y las fracciones continuas de Hurwitz sobre $\mathbb{Z}[i]$. Antes rehace la base en la que se apoya todo eso: las funciones elementales.

**Meta frente al mercado** (usuario, `2026-12-31`). En todo lo que hace, `ceexp` tiene que ser la mejor biblioteca disponible o empatar con la mejor, a la mayor velocidad posible, y seguir siendo una sola biblioteca sin dependencias. Lo mide `V43-9.1` frente a GMP, MPFR, MPC, Arb/FLINT, `mpmath`, PARI, primesieve, NumPy, SciPy y pandas, no solo frente a la versión anterior.

### Qué se podrá hacer (interfaz propuesta; los nombres se fijan en cada ticket)

```python
from ceexp.compute import NLPComplex, exp, pi, sqrt
from ceexp.experimental import hurwitz_cf, integrate

integrate(lambda x: 4 / (1 + x * x), 0, 1).digits(50)   # 50 cifras demostradas de pi
hurwitz_cf(NLPComplex(sqrt(2), sqrt(5)), 5)             # 1+2i, 2-i, -5+i, -2-i, -4
exp(NLPComplex(0, pi) / 5).re.digits(20)                # 0.80901699437494742410, el coseno de 36 grados
```

### El hallazgo que ordena el ciclo: las funciones elementales son la parte lenta

Por debajo de 4.096 bits (unas 1.200 cifras) `NLPReal` evalúa `exp`, `ln`, `sin`, `cos` y `atan` con una serie de Horner en intervalos. Al comparar esa ruta con `mpmath`, que no certifica nada, aparece una distancia que ninguna corrida oficial había mostrado, porque solo se comparaba `ceexp` con sus versiones anteriores. Tiempo de `exp`, en veces lo que tarda `mpmath` con enteros de Python (las dos primeras columnas) o con `gmpy2` (las dos de Rust):

| Bits | Python puro, `4.2.1` | Python puro, prototipo | Rust, intervalos | Rust, bolas |
| ---: | ---: | ---: | ---: | ---: |
| 64 | 52 | 1,5 | 5,5 | 4,3 |
| 256 | 45 | 2,1 | 7,0 | 4,5 |
| 1.024 | 40 | 2,1 | 11,5 | 9,0 |
| 4.096 | 44 | 2,6 | 11,7 | 3,8 |
| 16.384 | — | — | — | 4,7 |
| 65.536 | — | — | — | 4,8 |

- En Python puro, `exp`, `ln`, `sin` y `atan` tardan entre 26 y 261 veces lo que `mpmath`, de 64 a 4.096 bits. En Rust, las bolas de la `4.2.0` tardan entre 1,6 y 27 veces lo que `mpmath` con `gmpy2`, de 64 a 65.536 bits: tampoco basta con mandar todo a las bolas.
- El prototipo de `exp` en Python puro es de 16,6 a 35,6 veces más rápido que la `4.2.1` y además devuelve el **recinto óptimo**: el intervalo más estrecho que existe a esa escala. En 1.200 casos al azar coincidió siempre con el redondeo exacto (calculado con 200 bits más) y nunca se salió del recinto de hoy.
- Todo lo nuevo se apoya en ellas. En el prototipo de `tanh–sinh`, evaluar `exp` y `ln` en cada nodo es casi todo el coste. Por eso la épica `E2` va antes que la aritmética compleja.

**Por qué tardan.** El motor de enteros no es la causa: un producto cuesta lo mismo que en GMP. Cada llamada vuelve a calcular $\ln 2$ o $\pi$ (del 20 al 31 % de `exp` con intervalos y del 40 al 64 % con bolas, de 64 a 4.096 bits), hace un producto completo por término (813 en `ln` y 1.019 en `atan` a 4.096 bits, donde bastan unos 40) y lleva por separado los dos extremos del intervalo. Un prototipo en Rust sin esos tres costes dio los mismos enteros que la `4.2.1` en 32.318 puntos. La tabla dice cuántas veces lo que el prototipo tardan MPFR 4.2.2 y, tras la barra, los intervalos de la `4.2.1`, en un punto y dentro de Rust:

| Bits | `exp` | `ln` | `sin` y `cos` | `atan` |
| ---: | ---: | ---: | ---: | ---: |
| 64 | 1,8 / 24 | 1,7 / 7 | 2,1 / 18 | 2,2 / 6 |
| 256 | 2,3 / 31 | 2,1 / 13 | 2,1 / 24 | 3,3 / 11 |
| 1.024 | 2,4 / 30 | 1,8 / 25 | 2,6 / 34 | 3,5 / 23 |
| 4.096 | 2,1 / 29 | 1,1 / 62 | 2,1 / 37 | 3,1 / 72 |
| 65.536 | 1,4 / 101 | 0,8 / 421 | 1,9 / 154 | 1,8 / 489 |

**Dónde deja de crecer bien.** De 65.536 a 262.144 bits, ese método tarda entre 14 y 21 veces más, y MPFR, entre 7 y 9. Con división binaria por trozos, `exp` vuelve a crecer casi en proporción al tamaño: 63 ms a 262.144 bits (MPFR, 102) y 477 a 1.048.576 (MPFR, 646; `mpmath` con `gmpy2`, 2.301). De ahí sale `V43-2.6`.

### Qué puede cambiar de lo que ya existe

1. **API:** los 560 nombres públicos conservan su firma y sus valores por defecto. Solo se añaden nombres. Las funciones nuevas de integración, Fourier y Hurwitz nacen en `ceexp.experimental`, como `ScaledRationalBatch` en la `4.2.0`: sus resultados están certificados, pero su firma puede ajustarse en la siguiente versión menor. `NLPComplex` y `atan2` van junto a `NLPReal`.
2. **Resultados:** cifras, términos, `terms_sha256`, `interval_sha256` y bytes `.ceexp` son idénticos a los de `4.2.1`.
3. **Recintos de las funciones elementales:** las funciones `*_interval` devuelven el recinto óptimo del intervalo que reciben, y `NLPReal.interval` se estrecha con ellas. El recinto nuevo está siempre contenido en el de hoy. Es el único resultado que cambia.
4. **Comportamiento:** antes del primer uso, `vars(ceexp)` y `sys.modules` muestran menos nombres (`#514`); y `certify_batch` decide por el tamaño de sus tareas si abre procesos, con los mismos certificados.
5. **Velocidad:** ningún caso queda más lento que en `4.2.1` por encima del umbral de ruido del `1 %` (protocolo `A5.2`).

### Frontera con las versiones siguientes

- **La `v4.4.0` se queda sin nada reservado:** las tablas de valores, la reducción con varios primos, el producto de la mitad alta y Gauss–Legendre, que eran suyos, entran en esta versión (`E9`). No cambian ningún resultado, porque el recinto óptimo no depende del algoritmo.
- **Se queda en `v5.0.0`:** todo lo que use GPU.
- **Se quedan en `v7.0.0` y `v8.0.0`:** la localización de ceros complejos de $\zeta(s)$ y $F_b(s)$, las funciones $L$ de Dirichlet, `PSLQ`/`LLL`, las integrales en dos o más dimensiones y los cuerpos numéricos más allá de $\mathbb{Q}(i)$.
- **Aparte, con su propio calendario:** los manuscritos `P26`–`P33` y su formalización. No frenan la `4.3.0` ni entran en su milestone.

### Principios y Candados No Negociables (`AGENTS.md` + `ADR-0001`–`0015`)

1. **Un ticket, un PR a `qa`,** que se puede revertir solo. Los prototipos orientan y no se copian: cada ticket escribe su código con su demostración y sus pruebas.
2. **Python primero, Rust después,** con paridad bit a bit en los cuatro motores (`stdlib`, `gmpy2`, `rust`, `auto`). Los algoritmos nuevos trabajan con enteros en coma fija y redondeos definidos, de modo que los dos lenguajes hacen las mismas operaciones y la paridad no depende de afinar tolerancias.
3. **Ningún flotante en un resultado certificado,** tampoco para elegir parámetros que cambien el recinto (`d`, `h` o el número de nodos): se eligen con enteros y de forma reproducible.
4. **Cada método aproximado lleva su cota escrita y demostrada** en la documentación (truncamiento, discretización, solapamiento, redondeo), con una prueba que la ponga en aprietos: pasos gruesos donde el error se ve y se compara con la cota.
5. **Oráculos independientes y exactos** (`Fraction`, enteros o series racionales con resto acotado). `mpmath` y Arb sirven para comparar velocidad, no como prueba.
6. **Cero dependencias y `unsafe` aislado:** `ceexp_core` conserva `#![forbid(unsafe_code)]` y la biblioteca no toca estado global.
7. **Documentación en el mismo PR:** etiqueta de garantía en `docs/api.md`, ejemplo ejecutable en el tutorial y línea en el `CHANGELOG`.
8. **Crecer sin deuda** (regla del usuario al aprobar el plan, `2026-12-30`):
   - Cada resultado se define por las matemáticas y no por el algoritmo, de modo que un método se cambia por otro más rápido sin tocar nada más.
   - Una sola implementación de cada función en cada lenguaje: el PR que trae la nueva borra la que sustituye.
   - Los tamaños en los que se pasa de un método a otro están juntos, salen de una medida en x86_64 y aarch64, y esa medida se repite con un solo comando.
   - Cada ticket mide cómo crecen su tiempo y su memoria con el tamaño, y con los hilos si los usa, no un solo punto.
   - Lo que se guarda entre llamadas tiene un tope de memoria.

---

## 1. Mapa de Épicas `v4.3.0`

```mermaid
flowchart LR
    E1["E1: Cimientos\n(corpus, CI, Python 3.15,\ncarga diferida)"] --> E2["E2: Funciones elementales\nóptimas y rápidas"]
    E2 --> E3["E3: Números complejos"]
    E3 --> E4["E4: Fourier y\nconvolución exacta"]
    E3 --> E5["E5: Integración\ncertificada (#361)"]
    E3 --> E6["E6: Fracciones continuas\nde Hurwitz"]
    E5 --> E4
    E1 --> E7["E7: Funciones de la\nauditoría y motor"]
    E2 --> E9["E9: Frente al\nmercado"]
    E3 --> E9
    E5 --> E9
    E7 --> E9
    E4 --> E8["E8: Corrida A5.2\ny release v4.3.0"]
    E5 --> E8
    E6 --> E8
    E7 --> E8
    E9 --> E8
```

| Épica | Issue | Enfoque principal | Tickets | Puerta |
| :--- | :---: | :--- | :--- | :---: |
| **`E1`** | — | Referencia congelada de `4.2.1`, CI más corto, Python 3.15 y carga diferida sin bloqueos | `V43-1.1`–`V43-1.4` (`#550`–`#552`, `#514`) | `G-E1` |
| **`E2`** | — | Recintos óptimos de `exp`, `ln`, `sin`, `cos`, `tan`, `atan` y potencias, en Python y en Rust, hasta un millón de bits | `V43-2.1`–`V43-2.6` (`#553`–`#558`) | `G-E2` |
| **`E3`** | — | Aritmética compleja: rectángulos, `NLPComplex`, evaluación nativa por lotes y constantes complejas | `V43-3.1`–`V43-3.4` (`#559`–`#562`) | `G-E3` |
| **`E4`** | — | DFT certificada, convolución exacta y coeficientes de Fourier con cota de solapamiento | `V43-4.1`–`V43-4.4` (`#563`–`#566`) | `G-E4` |
| **`E5`** | — | `tanh–sinh` certificado que devuelve un `NLPReal`, con singularidades en los extremos | `V43-5.1`–`V43-5.5` (`#567`–`#570`, `#361`) | `G-E5` |
| **`E6`** | — | Hurwitz exacto en $\mathbb{Q}(i)$, certificado en $\mathbb{C}$, con certificado verificable | `V43-6.1`–`V43-6.4` (`#571`–`#574`) | `G-E6` |
| **`E7`** | — | Funciones nuevas que pidió la auditoría y lo que la `4.2.1` dejó del motor | `V43-7.1`–`V43-7.7` (`#575`–`#581`) | `G-E7` |
| **`E8`** | — | Corrida oficial, guías y publicación | `V43-8.1`–`V43-8.2` (`#582`–`#583`) | `G-E8` |
| **`E9`** | — | Comparación pública con las bibliotecas más fuertes de cada área, y lo que falta para ganarles o empatar | `V43-9.1`–`V43-9.8` (`#590`–`#597`) | `G-E9` |

---

## 2. Desglose Detallado por Épica y Tickets Atómicos

### Épica 1 (`E1`) — Cimientos

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V43-1.1`** | `#550` | §0 | `P0` · S · Bajo | **Congelar `4.2.1` como referencia:** `tests/fixtures/frozen_v4_2_1.json` y su prueba, con la API (560 nombres), las cifras y los términos de una rejilla de expresiones elementales en frío (de 20 a 2.000 cifras), los recintos de cada función elemental de 0 a 8.192 bits, los certificados de `certify_batch`, las listas de primos y la concatenación. | Determinista en los 4 motores. Un PR posterior solo puede cambiar un recinto elemental, y solo por otro contenido en él; cualquier otra diferencia es un fallo. |
| **`V43-1.2`** | `#551` | CI de `4.2.1` | `P0` · S · Bajo | **Rondas de CI más cortas sin quitar nada** (PR `#547` y su continuación, la rama `ci/v4-3-parallel-tests`; abiertos): las cinco CPU de QEMU de `asm-levels` y las partes de `miri` corren a la vez, y una publicación que no encuentra máquina macOS se relanza sola. La continuación da a cada CPU de QEMU su propio job y corre varios archivos de pruebas a la vez en `platforms`, `rust-native` y `rigor` (`scripts/run_tests.py`). En 36 rondas del 26 al 30 de diciembre, `asm-levels` tardó 41 min de mediana y dos veces llegó a su límite de 60; `miri`, 29 de mediana y 43 como máximo, con límite de 45. Las dos primeras rondas con las partes a la vez bajaron a 23 y 31 min en `asm-levels` y a 21 y 13 en `miri`. | Los mismos trabajos y las mismas pruebas; ningún job por encima de 35 min en cinco rondas seguidas de `qa`. |
| **`V43-1.3`** | `#552` | Python 3.15 | `P1` · S · Bajo | **Soporte de Python 3.15** (publicado en octubre de 2026): clasificador, `test-stdlib` con 3.15 y un trabajo más en `platforms`, sin quitar ninguna versión. La rueda `abi3` no cambia. | Suite completa en 3.15 en Python puro y con Rust; 3.11 a 3.14 igual que hoy. Amplía la matriz, con el visto bueno del §5. |
| **`V43-1.4`** | `#514` | `S01` | `P1` · M · Alto | **Carga diferida del paquete, `ADR-0016`.** `import ceexp` tarda 48,3 ms en Python puro y 11,4 con el prototipo de la `4.2.1`, que se bloqueaba cuando cuatro hilos usaban el paquete por primera vez a la vez. La causa es un candado propio que se cruza con el de importación. En Python 3.15 se usa `__lazy_modules__` (PEP 810), que difiere las importaciones normales sin candado propio y que las versiones anteriores ignoran; de 3.11 a 3.14, PEP 562 resolviendo cada nombre sin candados. | `import ceexp` en 15 ms o menos; 160 de 160 procesos terminan con cuatro hilos en primer uso simultáneo; `__all__`, `dir(ceexp)`, `from ceexp import *`, `pickle` y `mypy --strict` de un consumidor, iguales. Si en 3.11–3.14 no se puede sin riesgo de bloqueo, la carga diferida queda solo para 3.15. |

**Puerta `G-E1`:** corpus de `4.2.1` en verde en los 4 motores, CI estable por debajo de 35 min por job y ningún bloqueo en 160 procesos concurrentes.

---

### Épica 2 (`E2`) — Funciones Elementales Óptimas y Rápidas

**Definición (`ADR-0017`).** A escala $2^{-p}$, el recinto óptimo de una función $f$ sobre $[a, b]$ es $[\lfloor 2^p \min f \rfloor, \lceil 2^p \max f \rceil]\,2^{-p}$. Solo depende de $f$, $a$, $b$ y $p$, no del algoritmo, así que Python y Rust coinciden aunque calculen de formas distintas. Se obtiene aproximando con bits de más hasta que las dos cotas dan el mismo entero (bucle de Ziv). El bucle siempre termina: por el teorema de Lindemann–Weierstrass, $e^x$, $\sin x$, $\cos x$, $\tan x$, $\operatorname{atan} x$ y $\ln x$ son trascendentes en todo diádico admisible salvo en $e^0$, $\sin 0$, $\cos 0$, $\tan 0$, $\operatorname{atan} 0$ y $\ln 1$, que se responden aparte. Dos reglas completan la definición:

- **Resultados enormes de $e^x$ y $x^y$:** un extremo mayor que $2^{128}$ se redondea a $p + 128$ bits significativos, no a la escala $2^{-p}$. La `4.2.1` hace algo parecido con menos bits: a $p = 64$, de `exp(30)` a `exp(300000)` salen correctos entre 91 y 77. Sin esta regla, `exp(300000)` a 64 bits obligaría a calcular 433.000. La rejilla nueva es mucho más fina que el error de hoy, y `V43-1.1` comprueba que el recinto queda dentro del de `4.2.1`.
- **Argumentos pegados a un valor exacto,** como $\ln(1 + 2^{-1000})$ o $\sin(2^{-1000})$: el lado se decide comparando el argumento con 0 o con 1, o con las desigualdades $x - x^3/6 < \sin x < x$ y sus análogas, sin pedir miles de bits de más.

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V43-2.1`** | `#553` | §0 | `P0` · M · Medio | **`exp` y `ln` óptimas en Python** (`compute/_elementary.py`): reducción por $\ln 2$ y por potencias de dos, serie de Taylor par e impar en enteros de coma fija con un recuento de error demostrado ([`docs/elementary_functions.md`](../elementary_functions.md)), y bucle de Ziv en cada extremo, con las dos reglas de arriba. `ln` parte de una tabla de 64 valores hasta 640 bits, y de ahí en adelante corrige una aproximación con una sola `exp`. La división binaria queda en `V43-2.6`. | 100.000 casos (al azar, extremos de dominio, anchos, enormes y minúsculos) iguales al redondeo exacto de un oráculo racional con resto acotado, y 0 fuera del recinto de `4.2.1`; `exp` $\ge 15\times$ de 64 a 4.096 bits en Python puro (prototipo: 16,6× a 35,6×) y `ln` $\ge 10\times$; ningún tamaño más lento, de 1 a 131.072 bits. |
| **`V43-2.2`** | `#554` | `S03` | `P0` · M · Medio | **`sin`, `cos`, `tan`, `atan` y potencias reales óptimas en Python.** Es la estrategia propia que la auditoría pidió para los extremos interiores: el recinto es la envolvente de los dos extremos más $\pm 1$ si un múltiplo de $\pi/2$ cae dentro, y eso siempre se decide, porque $k\pi/2$ es irracional para $k \ne 0$. En las potencias reales se reconocen antes las raíces exactas. | Los mismos criterios que `V43-2.1`, con $\ge 10\times$ de 64 a 4.096 bits; `[0, 10]` da exactamente `[-1, 1]`; la respuesta de los casos de `S03` no depende de una consulta anterior. |
| **`V43-2.3`** | `#555` | §0 | `P0` · L · Alto | **Kernels nativos (contrato `15`).** Un solo núcleo en coma fija sobre `ceexp-bigint` para intervalos y bolas, que sustituye a las dos versiones de hoy. Calcula en un punto y saca de él los dos extremos. $\ln 2$ y $\pi$ se guardan entre llamadas; la reducción del argumento crece con la precisión; la serie se suma por bloques con coeficientes de una palabra (Johansson 2014); y `ln` y `atan` parten de una aproximación con un cuarto de los bits y la corrigen con una sola `exp` o un solo seno y coseno. `V43-2.1` y `V43-2.2` entraron antes en `qa` (PR `#585`): hasta este ticket, estas funciones se calculan siempre en Python, también con `ceexp-core`. | Mismos bits que Python en $10^6$ casos. Dentro de Rust, ninguna función más lenta que MPFR de 64 a 4.096 bits ni que `mpmath` con `gmpy2` hasta 65.536 (hoy, la ruta nativa más rápida tarda entre 1,6 y 27 veces lo que `mpmath`); frente a `4.2.1`, $\ge 5\times$ a 64 bits y $\ge 10\times$ de 128 a 4.096. |
| **`V43-2.4`** | `#556` | `#443` | `P1` · S · Bajo | **`NLPReal` sobre la base nueva:** volver a medir `_BALL_MIN_BITS` (4.096) y los bits de guarda, que se eligieron con las funciones de antes, y evitar evaluar dos veces lo que comparten seno y coseno. `tan` pide más bits cuando su primer recinto contiene un polo, como ya hace el cociente: hoy `tan(pi/2 - 2^-200)` da `ZeroDivisionError`. Una consulta en frío de 20 a 100 cifras tarda hoy de 3 a 9 veces más en Python puro que con Rust. | Mismas cifras que el corpus y ningún recinto de `NLPReal.interval` más ancho; en frío, de 20 a 100 cifras, $\ge 5\times$ en Python puro y $\ge 2\times$ con Rust. |
| **`V43-2.5`** | `#557` | §0 | `P1` · M · Medio | **Cruce entre Python y Rust.** Una llamada a 64 bits gasta unos 5 µs en cruzar, diez veces lo que tarda `exp` en el prototipo: cada entero que no cabe en 64 bits pasa por `bit_length`, `to_bytes` y `from_bytes`, y el resultado, por una tupla y un `BinInterval`. Una función nativa que solo cambia el signo tarda 2. Se acortan la lectura y la escritura de enteros y las comprobaciones, para todos los kernels y no solo para las elementales. | 2,5 µs o menos por llamada a 64 bits, sin contar el cálculo; ningún kernel ni tamaño más lento; mismas excepciones y mensajes; los tamaños desde los que compensa pasar a Rust (`interval_ops.py`), medidos de nuevo. |
| **`V43-2.6`** | `#558` | §0 | `P1` · M · Medio | **Precisiones enormes.** Por encima del cruce medido (unos 65.536 bits), `exp`, seno y coseno por división binaria por trozos del argumento; `ln` por la media aritmético-geométrica o por Newton, lo que gane; `atan` por Newton. $\ln 2$ sale de tres series de $\operatorname{artanh}$ en lugar de una: a 1.048.576 bits cuesta hoy 1,5 s, ocho veces lo que $\pi$. Solo cambia el algoritmo: los recintos son los mismos. | Al cuadruplicar los bits, hasta 1.048.576, el tiempo crece 8 veces o menos (prototipo: 7,5 en `exp` y 7,7 en `ln`). A ese tamaño, `exp` no más lenta que MPFR (prototipo: 477 ms frente a 646), `ln` en 1,25 veces su tiempo o menos (676 frente a 542) y las demás no más lentas que `mpmath` con `gmpy2`. |

**Puerta `G-E2`:** los recintos son los óptimos en los 4 motores, contenidos en los de `4.2.1`, y las cuatro funciones ganan en todos los tamaños, de 64 a 1.048.576 bits.

---

### Épica 3 (`E3`) — Números Complejos

**Diseño (`ADR-0018`).** Un complejo es una pareja de reales perezosos, no un tipo nativo aparte. Así `NLPComplex` hereda las cifras certificadas de `NLPReal`, y la velocidad de Rust le llega sin código nuevo, porque cada parte es una expresión que el evaluador de bolas ya entiende. Sustituye al tipo `ComplexBall` que nombraban los planes anteriores.

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V43-3.1`** | `#559` | `HORIZONTE` §v7.0 | `P0` · M · Bajo | **`ComplexInterval` y aritmética exacta en $\mathbb{Q}(i)$:** rectángulos con dos `BinInterval` a la misma escala; suma, producto, cuadrado, cociente, conjugado, $\lvert z \rvert^2$, $\lvert z \rvert$, raíz y potencias enteras. Enteros y racionales de Gauss exactos, que sirven de oráculo. | 100.000 operaciones contienen el valor exacto calculado con parejas de `Fraction`; dividir por un rectángulo que contiene el 0 da un error documentado. |
| **`V43-3.2`** | `#560` | `RAMAS` §4.2 | `P0` · L · Medio | **`NLPComplex` y `atan2`:** aritmética, `abs`, `arg`, `conj`, `exp`, `log`, `sqrt`, potencias, `sin`, `cos`, `tan` y `atan`, con cifras certificadas de cada parte. Rama principal con el convenio de `cmath` cuando la parte imaginaria es un cero conocido; si un recinto toca el corte y no se decide, `PrecisionLimitError`, como los signos en los reales. | $e^{i\pi} + 1$ encierra el 0, y $\log(e^z) = z$ y $(\sqrt{z})^2 = z$ coinciden a 1.000 cifras; mismas ramas que `cmath` en una rejilla de 10.000 puntos, cortes incluidos; mismas cifras en los 4 motores. |
| **`V43-3.3`** | `#561` | `E4`, `E5` | `P1` · L · Medio | **Evaluación nativa por lotes:** un programa de intervalos se evalúa en muchos puntos o cajas en una sola llamada, con los mismos bits que Python y en varios hilos. Un programa complejo se traduce a uno real (parte real e imaginaria), y el evaluador de bolas admite varias salidas para no repetir lo compartido. | Paridad en $10^5$ programas al azar; $\ge 30\times$ sobre Python puro a 64 y 256 bits con 1.000 puntos; el pico de memoria no crece con el número de puntos más que la salida. |
| **`V43-3.4`** | `#562` | `RAMAS` §4.2 | `P1` · M · Bajo | **Constantes y generadores complejos:** la serie $\sum i^n n\,10^{-S_n}$, el módulo acoplado de impares y pares, los primos de Gauss ordenados por norma con un representante por clase de asociados, y las constantes que resultan de concatenarlos. | Cifras iguales a las sumas parciales exactas (parte real $\approx -0{,}019605920100$ e imaginaria $\approx 0{,}097049308999$); primos de Gauss iguales a los de la definición hasta norma $10^6$. |

**Puerta `G-E3`:** `NLPComplex` responde con cifras certificadas en los 4 motores y ningún resultado de `NLPReal` cambia.

---

### Épica 4 (`E4`) — Fourier y Convolución Exacta

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V43-4.1`** | `#563` | `BACKLOG_V4_2` | `P1` · L · Medio | **DFT certificada, directa e inversa,** para cualquier longitud (base 2 y Bluestein), en enteros de coma fija. Las raíces de la unidad son las redondeadas al más cercano, que son únicas, y una sola cota a priori cubre todo el vector. En el prototipo ($N = 1.024$) el error real fue de 59 a 78 unidades y la cota, 6.162: unos 13 bits de guarda. Las raíces cuestan tanto como la transformada, así que se guardan. | La cota no se incumple en 10.000 vectores frente a la DFT directa con más precisión; paridad bit a bit; en Rust, $N = 1.024$ a 256 bits $\ge 30\times$ más rápida y $N = 65.536$ en 0,5 s o menos. |
| **`V43-4.2`** | `#564` | `BACKLOG_V4_2` | `P1` · M · Bajo | **Convolución exacta de enteros** (lineal y cíclica), pública: en Python con un solo producto de enteros grandes (sustitución de Kronecker) y en Rust con la NTT de tres primos de `ceexp-bigint`. Sirve para autocorrelaciones de cifras, polinomios y series. | Igual a la definición en 10.000 casos con signo y tamaños dispares; en Python puro, $\ge 10\times$ sobre el doble bucle con 4.096 elementos; en Rust, $\ge 5\times$ sobre Python con $10^5$. |
| **`V43-4.3`** | `#565` | `BACKLOG_V4_2` | `P1` · M · Medio | **Coeficientes y series de Fourier certificados** de una función periódica y analítica en $\lvert \operatorname{Im} \theta \rvert < d$ con $\lvert f \rvert \le M$. Con $N$ puntos, el error de solapamiento de $c_k$ es a lo sumo $M\,(e^{-d(N-k)} + e^{-d(N+k)})/(1 - e^{-dN})$, y la cola de la suma parcial, $2M e^{-dK}/(e^d - 1)$. $M$ sale de `V43-5.1`. | 64 coeficientes a 1.000 cifras de $1/(5 - 4\cos\theta)$, que son $2^{-\lvert k \rvert}/3$, y de $e^{\cos\theta}$, frente a su serie racional; la cota se cumple con $N$ pequeño, donde el solapamiento se ve. |
| **`V43-4.4`** | `#566` | `PAPERS_V3_0`, teoremas 9 y 11 | `P2` · S · Bajo | **Espectro del mapa radical $\Phi_b(n)$ como aplicación:** truncado a los primos hasta 11 y sobre su período completo (2.310), la DFT certificada debe dar la media en la frecuencia 0, un pico de altura $b^{-S_j}$ en cada $r/p_j$ y cero en las demás; la convolución exacta da su autocovarianza. | Todos los picos y ceros dentro de su recinto a 100 cifras; ejemplo ejecutable en el tutorial. |

**Puerta `G-E4`:** ninguna cota incumplida, paridad en los 4 motores y los dos oráculos exactos de `V43-4.3` a 1.000 cifras.

---

### Épica 5 (`E5`) — Integración Certificada

`tanh–sinh` es el método en el que `ceexp` puede destacar. Según Johansson (2018), Arb necesita $O(p^2)$ evaluaciones cuando el integrando es singular en un extremo, frente a $O(p)$ de la doble exponencial: a 3.333 bits (1.000 cifras) y en su máquina, publica 27 s para $\int_0^\infty dx/(1+x^2)$ y 106 s para $\int_0^1 \ln x/(1+x)\,dx$, y `mpmath`, sin certificar, 0,24 y 1,08 s.

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V43-5.1`** | `#567` | `#361` | `P0` · L · Alto | **Acotar el integrando sin preguntar nada al usuario.** La función se recorre una vez con una variable simbólica y queda como un programa; después se acota en la imagen de la franja $\lvert \operatorname{Im} t \rvert < d$ con rectángulos que se subdividen si tocan un polo o un corte, y se elige $d$ en una rejilla fija. En el prototipo, $e^x$ necesitó de 91 a 1.557 cajas para $d$ de 0,2 a 1,0, y con $4/(1+x^2)$ la búsqueda aceptó $d = 0{,}8$ y rechazó $d = 1{,}0$. Con las funciones nuevas, la cota será la parte más lenta a 256 bits o menos: unos 5 µs por caja, estimados, frente a 0,6 ms de toda la suma. Por eso se calcula con aritmética de una sola palabra y $d$ se elige contando cajas y nodos. | La cota contiene 1.000 puntos al azar de la franja en 20 integrandos; la misma $d$ y la misma cota en los 4 motores; a 256 bits, menos del 25 % del tiempo total; un integrando que no se puede analizar (`float`, comparaciones) da un error claro. |
| **`V43-5.2`** | `#361` | `#361` | `P0` · L · Alto | **`tanh–sinh` en un intervalo finito** con pesos $(x-a)^{\alpha-1}(b-x)^{\beta-1}$, $\alpha, \beta > 0$ racionales. Los nodos se guardan como distancia a cada extremo, sin cancelación; cada pareja simétrica sale de una sola exponencial, se conserva por precisión para la integral siguiente y las parejas se reparten entre hilos. Si $M$ acota al resto del integrando en la imagen de la franja (`V43-5.1`), el error de discretización es a lo sumo $N_1/(e^{2\pi d/h} - 1)$, con $N_1 = 2M(b-a)^{\alpha+\beta-1} B(\alpha,\beta)/(\cos d\,\cos^{\alpha+\beta}(\tfrac{\pi}{2}\sin d))$; se le suman el corte y el redondeo. Devuelve un `NLPReal`, así que las cifras y los términos de sus expansiones quedan demostrados. Los polinomios con extremos racionales se integran exactos. | En diez integrales con valor conocido, el recinto lo contiene con la anchura pedida a 128, 256, 1.024 y 3.333 bits; entre ellas, $\pi$, $\int_0^1 x^{-1/2}dx = 2$ y $B(\tfrac13,\tfrac23) = 2\pi/\sqrt3$; 0 cotas incumplidas con pasos gruesos (comprobación previa: 0 de 256); 1.000 cifras en 0,5 s o menos con Rust y un hilo (prototipo sin la cota: de 0,14 a 0,39), y al menos 3 veces más rápido con cuatro (prototipo: 3,7 y 3,9). |
| **`V43-5.3`** | `#568` | `#361` | `P1` · M · Medio | **Pesos logarítmicos e intervalos infinitos.** Los factores $\ln^m(x-a)$ y $\ln^n(b-x)$ llevan su propio término en la cota y en el corte: sin él, el prototipo se quedó corto (error $2^{-242}$ con objetivo $2^{-256}$). Para $[a, \infty)$ y $(-\infty, \infty)$, los otros dos cambios de variable con las constantes de Okayama. | $\int_0^1 \ln x/(1+x)\,dx = -\pi^2/12$, $\int_0^\infty dx/(1+x^2) = \pi/2$, $\int_0^\infty e^{-x^2}dx = \sqrt\pi/2$ e $\int_0^1 x^{-x}dx = \sum n^{-n}$ a 1.000 cifras; con Rust y un hilo, la primera en 0,5 s o menos y la segunda en 1 s o menos. |
| **`V43-5.4`** | `#569` | `#361` | `P1` · M · Medio | **Partición automática** cuando un polo cercano obliga a una $d$ pequeña: se divide el intervalo mientras baje el número total de nodos, con decisiones enteras y reproducibles y un presupuesto que, si se agota, da `PrecisionLimitError`. | $\int_{-1}^{1} dx/(1+25x^2) = \tfrac25 \operatorname{atan} 5$ y $\int_{-1}^{1} dx/(10^{-6} + x^2)$ a 200 cifras, con menos nodos que sin partir. |
| **`V43-5.5`** | `#570` | `P14` | `P2` · M · Alto | **Integrales oscilatorias** $\int_a^\infty g(x)\,e^{i\omega x}dx$ girando el camino en el plano complejo, donde el integrando decae; se rechaza si el sector contiene un polo. | $\int_0^\infty \cos(\omega x)/(1+x^2)\,dx = \tfrac{\pi}{2}e^{-\omega}$ y $\int_0^\infty \cos(x^2)\,dx = \sqrt{\pi/8}$ a 200 cifras. |

**Puerta `G-E5`:** el recinto de cada integral con valor conocido lo contiene, ninguna cota se incumple y `#361` se cierra.

---

### Épica 6 (`E6`) — Fracciones Continuas de Hurwitz sobre $\mathbb{Z}[i]$

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V43-6.1`** | `#571` | `RAMAS` §4.2 | `P1` · M · Bajo | **Expansión exacta en $\mathbb{Q}(i)$:** entero de Gauss más cercano con una regla de empate fija, convergentes, matrices y evaluación. | 10.000 racionales de Gauss se recuperan exactos; $\lvert a_n \rvert^2 \ge 2$ para $n \ge 1$ y $\lvert q_n \rvert$ estrictamente creciente en todos. |
| **`V43-6.2`** | `#572` | `RAMAS` §4.2 | `P1` · L · Medio | **Expansión certificada de un complejo:** se devuelven los cocientes comunes a todos los puntos del recinto. Trabaja por bloques: los primeros bits deciden varios cocientes y una matriz exacta $2 \times 2$ sobre $\mathbb{Z}[i]$ los aplica de una vez. El prototipo dio los mismos cocientes que el método exacto y con 10.000 cifras fue 22 veces más rápido. Un punto sobre la frontera agota el presupuesto y da `PrecisionLimitError`. | $\sqrt2 + i\sqrt5$ reproduce el ejemplo 5.1 de Bosma y Gruenewald (los diez primeros cocientes, 118 distintos en los primeros 40.000 y norma máxima 40); periodicidad comprobada en cuadráticos sobre $\mathbb{Q}(i)$. |
| **`V43-6.3`** | `#573` | `ADR-0019` | `P1` · M · Medio | **Certificado y verificador:** JSON con versión, rectángulo de extremos exactos, términos y sus SHA-256. El verificador no confía en quien lo produjo: lleva el rectángulo por la transformación de Möbius de los términos y comprueba con enteros que cae dentro del cuadrado fundamental. El contenedor `.ceexp` v3 no cambia. | 10.000 alteraciones rechazadas y ninguna excepción sin documentar; verificar cuesta como mucho la mitad que producir. |
| **`V43-6.4`** | `#574` | `V43-6.2` | `P1` · M · Medio | **Kernel nativo,** con la estructura por bloques de `certify_rec_cf` y aritmética de $\mathbb{Z}[i]$ sobre `ceexp-bigint`. | Mismos términos que Python; $\ge 20\times$ con 10.000 cifras y 100.000 cifras en 3 s o menos. |

**Puerta `G-E6`:** el ejemplo publicado se reproduce entero y todo certificado producido se verifica en los 4 motores.

---

### Épica 7 (`E7`) — Funciones de la Auditoría y Motor

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V43-7.1`** | `#575` | `S11` | `P1` · M · Bajo | **Primos por ventanas:** un iterador de vistas de enteros de 64 bits entre dos límites cualesquiera, sin construir la lista completa. | Mismos primos que `primes_up_to` hasta $10^8$ y que una criba independiente en ventanas a $10^{12}$ y $10^{15}$; pico por debajo de 32 MiB hasta $10^9$. |
| **`V43-7.2`** | `#576` | `S08` | `P2` · S · Bajo | **Estimador optativo de escala** para `ScaledRationalBatch`: propone la escala con menos excepciones, tras comprobar el rango entero y el marcador reservado. La auditoría midió sumas hasta 42,80× más rápidas al pasar de escala 100 a 300. | Los mismos valores exactos con cualquier escala sugerida; documentado desde cuántas reutilizaciones compensa. |
| **`V43-7.3`** | `#577` | `S12` | `P2` · M · Bajo | **Concatenación hacia un destino por bloques,** para quien va a escribir el resultado en un archivo o calcular su huella. | Mismos bytes; con 300.000 entradas, el pico baja de 18,28 MB a 1 MB o menos. |
| **`V43-7.4`** | `#578` | `S20` | `P1` · M · Medio | **Los kernels leen `array` y vistas de búfer directamente,** en lugar de convertirlas antes en una lista (20 a 30 ns por valor). | Mismos resultados y mismos errores para tipos no admitidos; ahorro medido por kernel en x86_64 y aarch64; las listas, sin cambio. |
| **`V43-7.5`** | `#579` | `S09` + `V421-5.1` | `P1` · M · Medio | **Texto decimal.** (a) Un kernel lee las cifras de una expansión: sin `gmpy2`, leerlas en Python es del 27 al 47 % de `certify_expansion` a 100.000 cifras (16,3 ms, frente a 2,3 del motor). (b) Conversión explícita entre entero y texto, por bloques y con presupuesto, que no usa ni cambia el límite del intérprete. | A 100.000 cifras, `ceexp-core` sin `gmpy2` en 1,10 o menos del tiempo con `gmpy2` (hoy, 1,43 a 2,16); `sys.get_int_max_str_digits()` intacto. |
| **`V43-7.6`** | `#580` | `V421-5.1`, `V421-4.2` | `P1` · S · Bajo | **`certify_batch` decide por el tamaño de sus tareas** si abre procesos. Hoy los abre desde dos tareas: con ocho certificados de 500 cifras, dos procesos tardan 7,2 veces lo que uno, y con ocho de 100.000, cuatro procesos tardan 0,43. Además, `pickle` para los `NLPReal` construidos desde racionales. | Nunca más lento que un proceso ni que `4.2.1`, a 500, 12.000 y 100.000 cifras; mismos certificados y `max_workers` explícito igual que hoy. |
| **`V43-7.7`** | `#581` | `V421-5.1`, `V421-6.1` | `P1` · M · Medio | **`ceexp-bigint 0.1.2`:** el half-gcd conserva su memoria de trabajo entre pasos (con 16.384 limbs pide 174 MiB en 493 bloques y usa 20,7 a la vez), y `NTT_MAT2` pasa a 256 solo en aarch64, donde es un 3 % más rápido. | Memoria pedida a lo sumo el doble de la que usa; mismas huellas en `scalar` y `asm`; ningún tamaño más lento en ninguna de las dos arquitecturas. |

**Puerta `G-E7`:** cada función nueva con su oráculo, su medida en las dos arquitecturas y los mismos resultados que la ruta que ya existía.

---

### Épica 8 (`E8`) — Corrida Oficial y Release `v4.3.0`

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V43-8.1`** | `#582` | `A5.2` | `P0` · M · Bajo | **Corrida oficial del candidato** frente a `4.2.1`, `4.2.0` y `dashu-int`, en x86_64 en reposo y en el runner aarch64, con un informe nuevo que faltaba: la comparación completa de `V43-9.1`, en todos los tamaños. Guías ejecutables de complejos, Fourier, integrales y Hurwitz. | 0 regresiones sin explicar por encima del `1 %`; huellas idénticas en los 4 motores; la tabla del §0 repetida con las cifras oficiales. |
| **`V43-8.2`** | `#583` | `ADR-0010` | `P0` · S · Bajo | **Release `v4.3.0`:** versión y extra `rust = ["ceexp-core~=4.3.0"]`, certificados, ruedas reproducibles y PR `qa` → `main`. Cada publicación (etiqueta, PyPI, `crates.io` y Zenodo) la autoriza el usuario. | Las 9 puertas de `AGENTS.md`, el CI completo en verde y los paquetes en PyPI con atestaciones. |

**Puerta `G-E8`:** corrida sin regresiones sin explicar y `4.3.0` publicada.

---

### Épica 9 (`E9`) — Frente al Mercado

El usuario fijó la meta el `2026-12-31`: en todo lo que hace, `ceexp` tiene que ser la mejor biblioteca disponible o empatar con la mejor, y seguir siendo una sola, sin dependencias. La comparación va primero, porque dice dónde falta; los demás tickets cierran esas distancias. Dos medidas empatan cuando se diferencian en un 5 % o menos, en reposo y con el mismo número de hilos. Una fila en la que `ceexp` pierde se publica igual, con su razón.

| Ticket | Issue | Trazado | Prio / Esf. / Riesgo | Alcance técnico concreto | Meta / Gate (DoD) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **`V43-9.1`** | `#590` | usuario, `2026-12-31` | `P0` · M · Bajo | **Comparación pública con un solo comando.** Cada área de `ceexp` frente a cada biblioteca que esté instalada: enteros (GMP, FLINT), reales y funciones elementales (MPFR, Arb, `mpmath`), complejos (MPC, Arb), integrales (Arb, `mpmath`), convolución y Fourier (FLINT, NumPy, SciPy), primos (primesieve, NumPy), fracciones continuas (PARI, FLINT) y sumas de columnas (NumPy, pandas, `math.fsum`). Las demás bibliotecas solo entran en el extra `benchmark`: `ceexp` no importa ninguna. | La misma pregunta con las mismas cifras en cada fila, y los resultados comparados antes de medir; versiones, máquina e hilos en el informe; dice dónde gana, empata o pierde; repetible en menos de 15 minutos y también en el runner aarch64. |
| **`V43-9.2`** | `#591` | §0 | `P0` · L · Alto | **Tablas de valores hasta unos 1.024 bits y producto de la mitad alta.** `exp`, `ln`, seno, coseno y `atan` parten de una tabla que deja un argumento mucho más pequeño, y los productos en coma fija calculan solo los limbs que quedan. El producto, el cociente y la raíz de un intervalo estrecho hacen una sola operación larga para los dos extremos, también en Python puro. La raíz de grado `n` parte de un `float` y dobla los bits en cada paso, y solo eleva el resultado a `n` cuando no se sabe de qué lado cae. | Los recintos no cambian; dentro de Rust, ninguna función más lenta que Arb de 64 a 1.024 bits; la raíz de cualquier grado, no más lenta que `exp(ln(x) / n)` en Python puro ni que MPFR en Rust; tablas de 256 KiB o menos en total, generadas y comprobadas por un script. |
| **`V43-9.3`** | `#592` | §6 | `P1` · M · Medio | **Reducción con logaritmos de varios primos** (Johansson 2022) para `exp`, `ln`, seno, coseno y `atan`, desde el tamaño en que gane. Sustituye a las 12 mitades y al primer bloque de `V43-2.6`, que son cerca del 30 % de `exp` a 262.144 bits. | Los recintos no cambian; ninguna función más lenta que Arb hasta 1.048.576 bits. |
| **`V43-9.4`** | `#593` | `#361` | `P1` · L · Alto | **Gauss–Legendre certificado** para integrandos suaves, con nodos y pesos demostrados por Newton en intervalos y la cota en la elipse de Bernstein que sale del análisis de `V43-5.1`. `integrate` elige entre los dos métodos por el coste estimado, con enteros y de forma reproducible. | Los mismos diez valores conocidos que `V43-5.2`; 1.000 cifras de una integral suave en el tiempo de Arb o menos; 0 cotas incumplidas con pocos nodos. |
| **`V43-9.5`** | `#594` | `E3` | `P1` · M · Medio | **Funciones complejas frente a MPC y Arb:** `exp`, `log`, raíz, potencias, seno, coseno, tangente y arcotangente de `NLPComplex`, sin evaluar dos veces lo que comparten las dos partes. | Dentro de Rust, ninguna más lenta que MPC de 64 a 65.536 bits, y empate o ventaja frente a Arb. |
| **`V43-9.6`** | `#595` | usuario, `2026-12-31` | `P1` · M · Medio | **Columnas de NumPy y pandas sin importarlas.** Sumas, productos escalares, medias y varianzas exactas de columnas `int64`, `float64` (cada valor es un racional exacto) y decimales con escala, leídas por el protocolo de búfer, en varios hilos. | Igual que `Fraction` en $10^5$ columnas al azar, con infinitos y NaN rechazados; suma exacta de $10^7$ `float64` más rápida que `math.fsum`; sin NumPy instalado, nada cambia. |
| **`V43-9.7`** | `#596` | `V43-7.7` | `P1` · M · Medio | **Motor de enteros frente a GMP y FLINT** en todos los tamaños, de un limb a $10^8$ bits: producto, cuadrado, cociente, raíz, máximo común divisor y paso a texto decimal. Cierra las distancias que encuentre `V43-9.1`. Candidatas, con lo que se estimó en `V43-2.6`: transformadas que comparten los productos de un mismo factor (las potencias de las series, el producto complejo con 6 en vez de 9); los dos últimos niveles de mariposas en AVX2, un 3,5 %; tablas de raíces guardadas con un tope, un 5 %; transformadas de $3 \cdot 2^k$ puntos; primos de 50 bits con FMA, de 2 a 3 veces. | Empate o ventaja frente a GMP en cada tamaño y operación con un hilo, o la razón escrita; mismas huellas en `scalar` y `asm`. |
| **`V43-9.8`** | `#597` | `V43-7.1` | `P2` · M · Medio | **Primos frente a primesieve:** criba segmentada con el tamaño de las cachés medido, en uno y en varios hilos. | Los mismos primos; contar hasta $10^{10}$ en 1,05 veces el tiempo de primesieve o menos. |

**Puerta `G-E9`:** la comparación completa publicada en las dos arquitecturas, y cada fila en la que `ceexp` pierde, con su razón.

---

## 3. Decisiones Descartadas por Evidencia (No Rehacer)

| Propuesta descartada | Razón |
| :--- | :--- |
| **Mandar a las bolas de la `4.2.0` las precisiones bajas** | A 256 bits, la bola de `exp` tarda 4,5 veces lo que `mpmath` con `gmpy2`, y el intervalo, 7. Gana menos de 2× y el algoritmo sigue siendo el lento. |
| **Un tipo nativo `ComplexBall`** | Una pareja de `NLPReal` da lo mismo con el evaluador que ya existe, y las cifras de cada parte son únicas en los 4 motores (`ADR-0018`). Se reconsidera solo si la medida de `V43-3.3` lo pide. |
| **Repartir una sola función elemental entre hilos** | Hasta 4.096 bits dura menos de 0,1 ms, lo que cuesta arrancar un hilo. Se reparten las llamadas (nodos de una integral, lotes), no la función. |
| **La cota de `tanh–sinh` sin tratar los logaritmos aparte** | Con peso logarítmico, el error real superó el objetivo: $2^{-242}$ a 256 bits y $2^{-923}$ a 1.024. |
| **Alinear el código de las ruedas de aarch64** (`#487`) | La `4.2.1` ya lo midió: 1,001 del tiempo en Neoverse-N2 y 0,999 en V3, con un 5,9 % más de binario. Lo que da a una versión, la siguiente puede perderlo. |
| **`#[repr(u64)]` en el error del motor** | Ya entró en la `4.2.1` (`#517`). |
| **Relajar el límite de `str(int)` desde la biblioteca** | Prohibido por `AGENTS.md` §2.2. `V43-7.5` ofrece una función explícita con presupuesto. |
| **Candado propio en la carga diferida** | Se cruza con el de importación: el prototipo de la `4.2.1` se bloqueó en al menos 5 de los 8 primeros procesos con cuatro hilos. |

---

## 4. Orden de Ejecución y Plan de Contingencia

1. **Bloque 0 (cimientos):** `V43-1.2` (PR `#547`) → `V43-1.1` → `V43-1.3` → `V43-1.4`.
2. **Bloque 1 (la base):** `V43-2.1` → `V43-2.2` → `V43-2.3` (el contrato `15`) → `V43-2.5` → `V43-2.4` → `V43-2.6` → `V43-9.1` (la comparación, que dice dónde falta) → `V43-9.2` → `V43-9.3`.
3. **Bloque 2 (complejos):** `V43-3.1` → `V43-3.2` → `V43-3.3` → `V43-9.5`.
4. **Bloque 3 (lo nuevo, tres líneas independientes):** `V43-5.1` → `V43-5.2` → `V43-9.4` → `V43-5.3` → `V43-5.4`; `V43-6.1` → `V43-6.2` → `V43-6.3` → `V43-6.4`; `V43-4.1` → `V43-4.2` → `V43-4.3` (esta última, después de `V43-5.1`); y `V43-3.4`.
5. **Bloque 4 (auditoría y motor, en los huecos):** `V43-7.4` → `V43-9.6` → `V43-7.5` → `V43-7.7` → `V43-9.7` → `V43-7.1` → `V43-7.6`.
6. **Bloque 5 (`P2`):** `V43-4.4`, `V43-5.5`, `V43-7.2`, `V43-7.3` y `V43-9.8`.
7. **Bloque 6 (publicación):** `V43-9.1` otra vez, sobre el candidato → `V43-8.1` → `V43-8.2`.

> **Regla de contingencia:** un ticket con una diferencia de huella sin explicar, una cota incumplida o una regresión sin explicar por encima del `1 %` sale de la `4.3.0` y se reintenta, sin bloquear al resto. Los `P0` no son negociables. Los `P2` pueden pasar a una versión posterior. Una fila de la comparación en la que `ceexp` pierda al cerrar el ciclo se publica con su razón y deja un ticket abierto. Si `V43-5.1` no consigue acotar solo una clase de integrandos, `integrate` acepta para ella una cota que da el usuario, y la respuesta dice que depende de esa cota.

---

## 5. Decisiones Aprobadas con este Plan

El usuario aprobó las seis primeras el `2026-12-30` y la séptima el `2026-12-31`:

1. **Recintos óptimos:** los intervalos de las funciones elementales se estrechan (`V43-2.1` a `V43-2.3`). Las cifras, los términos y los certificados no cambian.
2. **Python 3.15 en el CI:** se añade y no se quita ninguna versión (`V43-1.3`).
3. **`certify_batch`:** decide por el tamaño de las tareas si abre procesos (`V43-7.6`).
4. **`NTT_MAT2 = 256` solo en aarch64** (`V43-7.7`).
5. **Las funciones de integración, Fourier y Hurwitz nacen en `ceexp.experimental`,** y los manuscritos `P26`–`P33` siguen aparte.
6. **Reparto con la `4.4.0`:** en esta versión, las funciones elementales llegan dentro de Rust al nivel de MPFR o mejor. Las tablas, la reducción con varios primos, el producto de la mitad alta y Gauss–Legendre pasan a la siguiente. La decisión 7 sustituye a esta.
7. **Frente al mercado:** la versión sale completa, sin prisa, y en todo lo que hace `ceexp` tiene que ganar a la mejor biblioteca disponible o empatar con ella, también en números complejos, con la mayor velocidad posible y sin dependencias. Lo que la decisión 6 dejaba para la `4.4.0` entra aquí, con la comparación pública, las columnas de NumPy y pandas, el motor de enteros frente a GMP y FLINT y los primos frente a primesieve (`E9`). NumPy y pandas se leen si el usuario ya los tiene; `ceexp` no los instala ni los importa.

---

## 6. Base Matemática y Bibliografía

| Pieza | De dónde sale | Comprobación previa (`2026-12-30`) |
| :--- | :--- | :--- |
| Fin del bucle de Ziv | Teorema de Lindemann–Weierstrass | 1.200 casos de `exp`: 0 diferencias con el redondeo exacto, calculado con 200 bits más |
| Funciones elementales a precisión media y alta | F. Johansson, [arXiv:1410.7176](https://arxiv.org/abs/1410.7176) (hasta unos 4.096 bits) y [arXiv:2207.02501](https://arxiv.org/abs/2207.02501) (reducción con varios primos, `V43-9.3`) | Tablas del §0: 32.318 puntos iguales a la `4.2.1` |
| Precisiones enormes: división binaria por trozos y media aritmético-geométrica | R. P. Brent, *J. ACM* 23 (1976), [doi:10.1145/321941.321944](https://doi.org/10.1145/321941.321944) | $\ln(e^x) = x$ con error menor que $2^{-p}$ a 65.536, 262.144 y 1.048.576 bits |
| Cota en la franja de `tanh–sinh`: $\lvert S(t) \rvert \le 1/((1+e^{-r})\cos(\tfrac{\pi}{2}\sin d))$, con $S(t) = 1/(1+e^{-\pi\sinh t})$, $t = x + iy$, $\lvert y \rvert \le d$ y $r = \pi\sinh x\cos y$ | Deducción propia, que `V43-5.2` escribe entera; marco general en H. Cohen, [arXiv:1809.10904](https://arxiv.org/abs/1809.10904) (teorema 8.9, de P. Molin), y T. Okayama, [arXiv:1302.1314](https://arxiv.org/abs/1302.1314) (teoremas 2.7 a 2.9); el caso finito, en Okayama, Matsuo y Sugihara, *Numer. Math.* 124 (2013), [doi:10.1007/s00211-013-0515-y](https://doi.org/10.1007/s00211-013-0515-y), por leer | 400.000 puntos sin exceder la cota; discretización: 0 de 256 combinaciones de pesos, paso y $d$, con un cociente máximo entre error y cota de 0,21 |
| Gauss–Legendre: nodos y pesos demostrados, y error a lo sumo proporcional a $\rho^{-2n}$ si el integrando es analítico en la elipse de Bernstein de parámetro $\rho$ | F. Johansson y M. Mezzarobba, [arXiv:1802.03948](https://arxiv.org/abs/1802.03948); L. N. Trefethen, *SIAM Rev.* 50 (2008), [doi:10.1137/060659831](https://doi.org/10.1137/060659831) | — |
| Sumas exactas de `float64` con un acumulador de coma fija | R. M. Neal, [arXiv:1505.05571](https://arxiv.org/abs/1505.05571) | — |
| Coste de las singularidades en los extremos | F. Johansson, [arXiv:1802.07942](https://arxiv.org/abs/1802.07942) | — |
| Solapamiento de Fourier | Suma geométrica con $\lvert c_m \rvert \le M e^{-d\lvert m \rvert}$ | — |
| Cocientes de Hurwitz acotados si $\lvert z \rvert^2 = n$ no es suma de dos cuadrados | W. Bosma y D. Gruenewald, *J. Aust. Math. Soc.* 93 (2012), [doi:10.1017/S1446788712000638](https://doi.org/10.1017/S1446788712000638) | $\sqrt2 + i\sqrt5$: diez primeros cocientes iguales y norma máxima 40 con 30.000 cifras |
| Crecimiento de $\lvert q_n \rvert$ y periodicidad | G. González Robert, [arXiv:1805.08007](https://arxiv.org/abs/1805.08007); S. G. Dani y A. Nogueira, [arXiv:1102.3754](https://arxiv.org/abs/1102.3754); Y. Bugeaud, G. González Robert y M. Hussain, [arXiv:2306.08254](https://arxiv.org/abs/2306.08254) | — |
| Carga diferida | [PEP 810](https://peps.python.org/pep-0810/) (`__lazy_modules__`, Python 3.15) y [PEP 562](https://peps.python.org/pep-0562/) | `import ceexp`: de 48,3 a 11,4 ms |

La versión final de cada demostración va en la documentación de su ticket, no aquí.

---

## 7. Cierre del Ciclo: Resultado Medido de Cada Ticket

Se rellena al cerrar cada ticket, con su PR, su cifra y si cumplió la meta.
