# Plan de implementación `ceexp` v3.0: papers v3, núcleo Rust y motor de operaciones

- **Estado:** Propuesto (pendiente de aprobación del autor).
- **Fecha:** 2026-12-10.
- **Línea base revisada:** rama `qa` en `0eeb3aa` = `v2.0.0` (`main`) + PR #216 (Paper 15 y [`PAPERS_V3_0.md`](PAPERS_V3_0.md)) + PR #217 y #218 (optimizaciones en Python puro).
- **Relación con planes previos:** reemplaza la secuencia de versiones de [`PLAN_ENGINE_V2_V3_RUST_ASM.md`](PLAN_ENGINE_V2_V3_RUST_ASM.md), donde Rust llegaba en v4.0. Conserva de ese plan el diseño de `generators`/`operators`, la fase ASM/SIMD (que sigue en v5.0) y las reglas de paridad. Desarrolla las líneas de investigación de [`PAPERS_V3_0.md`](PAPERS_V3_0.md).
- **Normas:** [`AGENTS.md`](../../AGENTS.md) rige sin excepciones. Los cambios de gobernanza que este plan necesita (§3.1) entran por PR propio y requieren aprobación del autor.

---

## 0. Resumen ejecutivo

La versión 3.0 tiene tres pilares:

1. **Papers v3.0.** Convertir la Línea A (mapa radical–Copeland–Erdős $\Phi_b$, Paper 15) en un manuscrito sólido para revista y abrir una cartera de candidatos nuevos. Ningún candidato recibe número de paper sin pruebas completas, revisión bibliográfica y verificador exacto en CI (§2.4).
2. **Núcleo Rust.** Mover el cálculo a un crate Rust expuesto como `ceexp._native` mediante PyO3: dígitos, los cinco mapas, fracción continua con Lehmer/Half-GCD, hashing de certificados, cribas y operadores modulares. La API pública, la validación, los dataclasses, el JSON y el empaquetado siguen en Python. La implementación en Python puro se conserva como oráculo y como respaldo, con paridad bit a bit entre los backends `native`, `gmpy2` y `stdlib`.
3. **Motor de operaciones (`ceexp.engine`).** Planes declarativos en TOML, ejecución paralela sin GIL, almacén direccionado por contenido con procedencia completa e informes (LaTeX, Markdown, CSV) que llevan su etiqueta de garantía. Incluye un explorador de leyes cerradas y un kit para crear papers. Es la herramienta con la que se producirán los resultados de la 4.0.

**Hallazgos de la revisión de qa que condicionan el plan:**

- La 2.0.0 no entregó la Fase 1 del plan maestro anterior. No existen `CertifiedBall`, el selector de backend con `ContextVar`, dataclasses con `slots=True` ni los paquetes `ceexp.generators`/`ceexp.operators`. Esa deuda entra en v3.0, porque el port a Rust la necesita como especificación.
- **P15 no está cubierto por CI.** Los bucles de `ci.yml` recorren `paper*/` y `papers/*/` a un solo nivel, y P15 vive en `papers_v3.0/radical-copeland-erdos-embeddings/`. Tampoco figura en `papers/INDEX.yaml`, en `README.md` ni en `refs/self.bib`.
- El verificador de P15 calcula $\sigma_0(b)$ por bisección en `float`. Para la ley de Lüroth, que el teorema enuncia con "≈", solo comprueba una racha de al menos 2.
- Los 11 teoremas de P15 que revisé son correctos, salvo los puntos de §2.2. Varios son consecuencias inmediatas de la separación de bloques. Para revista conviene reforzar tres resultados (Ridout, constante óptima y fórmula exacta de la escalera) y degradar otros tres a proposiciones u observaciones.
- `PAPERS_V3_0.md` usa un apodo coloquial fuera de `docs/terminology.md`, lo que incumple AGENTS §1.2.
- **El PR #213 quedó obsoleto.** Choca en 6 archivos con qa y la 2.0.0 ya incorpora casi todas sus correcciones. Solo queda pendiente $\kappa(8) = 576/257$ en `docs/auditorias/v9/RESUMEN_v9.md`.
- **Medición (§1.5).** Con gmpy2, Lüroth y CF sobre $10^6$ dígitos tardan 2.06 s y 2.46 s. Entre el 56 % y el 73 % de ese tiempo es trabajo por término en el intérprete, no aritmética grande, y esa es la ganancia real de Rust. Con stdlib domina la aritmética de enteros enormes (CF: 19.2 s). Por eso el núcleo nativo necesita una biblioteca de enteros grandes subcuadrática.

**Fuera del alcance de v3.0:**

- Kernels ASM/SIMD (siguen en v5.0).
- Una biblioteca de enteros grandes propia con FFT (se evalúa en v4.0).
- Las consolidaciones de P1–P14 (issues #201–#203), que esperan decisión del autor.
- Buscar récords $abc$ como entregable: queda como experimento del motor.

**Alcance mínimo de v3.0, si hay que recortar:**

- Dígitos, los cinco mapas, hashing y lotes en nativo.
- Núcleo del motor, almacén y tablas LaTeX.
- P15 reforzado y listo para envío.

Todo lo demás (operadores modulares nativos, `CertifiedBall` nativo, P16–P18) puede pasar a v3.1 sin bloquear la versión.

---

## 1. Estado real de qa

### 1.1 Inventario

| Elemento | Estado en `qa` (`0eeb3aa`) |
| :--- | :--- |
| Versión | `__version__ = "2.0.0"`. El tag `v2.0.0` está en `main`; qa lleva 6 commits más (P15, perf). |
| Librería | 19 archivos `.py` en `src/ceexp/` (≈ 9 970 líneas), solo stdlib. Extras: `fast` (gmpy2), `benchmark` (mpmath), `dev` (hypothesis) y `experiments` (numpy/scipy). |
| Módulos más grandes | `certificate.py` 1 433 · `expansions.py` 1 257 · `algebraic.py` 1 148 · `zeta.py` 1 073 · `intervals.py` 815 · `experimental/modular_residues.py` 751 · `laurent.py` 684 |
| Pruebas | 336 funciones de prueba en `tests/` |
| CI | 9 jobs: `test-stdlib`, `test-optional-backends`, `timing-budgets`, `typecheck`, `verify-research` (stdlib/gmpy2), `verify-from-wheel`, `bibcheck`, `build-package`, `compile-papers` |
| ADRs | 0001–0003 aceptados. Los ADR 0004–0008 anunciados en el plan maestro no existen. |
| Papers | P1–P14 (`paper/`, `paper2/`–`paper7/`, `papers/*/`); P15 en `papers_v3.0/` |
| Código nativo previo | `experiments/native/{bench.c, gen.c, tu.c}`: prototipos en C sin integrar |
| PRs abiertos | Solo el #213 (obsoleto, §1.4) |

### 1.2 Deuda respecto del plan maestro anterior

| Prometido para 2.0 | Estado en qa | Tratamiento en v3.0 |
| :--- | :--- | :--- |
| `CertifiedBall` (bola diádica entera) | No existe | Primero en Python como especificación (ola 9), luego en Rust |
| `force_stdlib()` seguro entre hilos (`ContextVar`) | Sigue mutando globales (`_backend.py`) | V3-11: selector con `ContextVar` y `force_backend()`; es requisito del motor multihilo |
| Dataclasses con `slots=True` | Ninguna | Se hace al tocar cada módulo; no bloquea |
| `ceexp.generators` / `ceexp.operators` | No existen | Cribas y operadores entran como API nueva con su núcleo nativo (olas 7 y 8) |
| Job de wheel reproducible | No existe | Pasa a la matriz de wheels (V3-13) |
| `zeta_interval` compartido | Hecho en 1.8.0 (`ceexp.zeta`) | Se reutiliza para $\sigma_0(b)$ y P13/P14 |
| `bibcheck` recursivo y `allowlist.d` | Hecho (commit `546a8b4`) | — |

### 1.3 Integración de P15

1. **Ubicación.** El CI no ve `papers_v3.0/*/`. Recomendación: mover P15 a `papers/radical-copeland-erdos-embeddings/` y registrar la serie en `papers/INDEX.yaml` (campo `series: v3.0`). La alternativa es ampliar los globs del CI a `papers*/*/`, pero mantener una sola convención es más simple.
2. **Registro.** Faltan la entrada en `INDEX.yaml`, la fila en `README.md`, la clave `LP26*` en `refs/self.bib` y las pruebas de sincronía de `tests/test_docs_sync.py`.
3. **Verificador.**
   - $\sigma_0(b)$ se calcula con `float` (líneas 278–287 de `verify_radical_ce.py`) y la aserción `hi_s < -1.0` es numérica.
   - La ley de Lüroth solo se comprueba como `run2 >= 2`.
   - El docstring dice "12 theorems" y el `.tex` tiene 11.
   - Los comentarios numeran según `PAPERS_V3_0.md` y no según el `.tex`.
4. **Terminología.** `PAPERS_V3_0.md` (Teorema 12 y Línea B) usa un apodo para $f_a(n) = a^n \bmod n$. Debe decir "operador de residuo modular", y el apodo queda solo en `docs/terminology.md`.

### 1.4 PR #213

`git merge-tree` contra qa da conflicto en 6 archivos: `README.md`, `docs/api.md`, P1 `.tex`, P14 `.tex`, y README y `.tex` de P13. Comparado con qa, el PR **borraría** texto más nuevo: por ejemplo, unas 36 líneas de P1 y 6 líneas de la optimización de `constant.py`. La única corrección que qa no tiene es $\kappa(8) = 576/257$ en `RESUMEN_v9.md`.

**Recomendación:** cerrar #213 y llevar esa línea a un PR pequeño (V3-03).

### 1.5 Medición base

Condiciones: Intel Core i5-10300H, Linux x86_64, Python 3.12.3. Se certifican los dígitos de $\mathcal{C}_{10}$ con `certify_expansion` usando el código de qa. Es una sola corrida por celda, así que el valor es indicativo; la línea base formal, con medianas, es el entregable V3-04.

| Operación sobre $\mathcal{C}_{10}$ | Términos ($10^5$ / $10^6$) | gmpy2 $10^5$ | stdlib $10^5$ | gmpy2 $10^6$ | stdlib $10^6$ |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Generar dígitos | — | 0.007 s | 0.007 s | 0.064 s | 0.075 s |
| Engel | 677 / 2 136 | 0.021 s | 0.120 s | 0.386 s | 5.443 s |
| Pierce | 680 / 2 155 | 0.020 s | 0.114 s | 0.381 s | 5.089 s |
| Lüroth | 112 779 / 1 125 611 | 0.178 s | 0.300 s | 2.058 s | 8.337 s |
| Fracción continua | 96 709 / 969 344 | 0.210 s | 0.532 s | 2.455 s | 19.165 s |
| Egipcia voraz | 16 / 20 | 0.014 s | 0.123 s | 0.337 s | 7.860 s |

Perfil a $10^6$ (cProfile, `tottime`):

- **gmpy2, Lüroth:**
  - `_luroth_iterate` 44 %;
  - composición afín `tree` 13 %;
  - `_merge_affine` 7 %;
  - codificación de términos para el hash (`certificate.py:642`) 6 %;
  - `divmod` 5 %;
  - `mpz.bit_length` 5 %.

  **≈ 73 % es trabajo por término en el intérprete.**
- **gmpy2, CF:**
  - `_certify_rec_cf_map` 30 % (incluye las matrices con `mpz`);
  - `_cf_iterate` 27 %;
  - `divmod` 11 %;
  - `tree` 10 %;
  - hash 5 %.

  **≈ 56 % es trabajo por término.**
- **stdlib:** domina la aritmética de enteros grandes de CPython.
  - CF: `_certify_rec_cf_map` es el 76 % del tiempo.
  - Lüroth: `_certify_rec_map`, `_merge_affine`, `_certify_rec` y el parseo de dígitos suman ≈ 66 %.

**Consecuencias para el diseño:**

1. Rust elimina el trabajo por término, que es la mayor parte del costo de Lüroth y CF con gmpy2.
2. Para superar a gmpy2 en Engel, Pierce y voraz a $10^6$ dígitos, y para no depender de gmpy2, la biblioteca de enteros grandes del núcleo debe ser subcuadrática: multiplicación tipo FFT y división y GCD rápidas (ADR-0005).
3. Mientras eso no esté demostrado, el selector `auto` enruta cada operación y cada tamaño al backend más rápido medido (regla de no regresión, §3.10).

---

## 2. Pilar A — Papers v3.0

### 2.1 Material disponible

- **`PAPERS_V3_0.md`:**
  - Línea A: 12 enunciados sobre $\Phi_b$, $\mathcal{L}_b$, $F_b(s)$ y $R_b(L)$.
  - Línea B: detectores de multiplicidad sobre ternas $abc$.
- **P15** (`radical-copeland-erdos-embeddings.tex`): 11 teoremas, un corolario y dos observaciones, con verificador y manifiesto.

Del plan de papers, quedan fuera de P15 el Teorema 12 (asimetría de paridad), que es empírico, y los apartados 10.2–10.3 (ternas pitagóricas y sucesiones de divisibilidad), que son observaciones inmediatas. Así deben quedar etiquetados.

### 2.2 Revisión matemática de P15, teorema por teorema

| # | Teorema (`label`) | Veredicto | Acción |
| :--- | :--- | :--- | :--- |
| 1 | Valoración sin acarreos e inyectividad (`thm:valuation`) | Correcto; la cota de cola sale por telescopía. | Mantener como lema base. |
| 2 | Brecha de anti-aditividad (`thm:anti-additivity`) | Correcto (argumento de paridad). | Añadir que la constante $4b^{-S_1} - \mathcal{C}_b$ es **óptima**: con $a = \prod_{3 \le p \le y} p$ y $c = 2^k - a$, $k$ grande, la diferencia se acerca a la cota tanto como se quiera. Presentarlo como proposición. |
| 3 | Cantor de dimensión 0 (`thm:cantor`) | Correcto y estándar. | Mantener. |
| 4 | Escalera del diablo (`thm:staircase`) | Correcto. **Choque de notación:** $F_b$ es aquí la función de distribución y en el Teorema 7 la función entera. | Renombrar la distribución (por ejemplo $G$). Añadir la fórmula exacta para $A$ finito: $G(\Phi_b(A)) = \sum_{p_j \in A} (1 - 1/p_j) \prod_{i<j} w_i(A)$, con $w_i = 1/p_i$ si $p_i \in A$ y $1 - 1/p_i$ si no. Esta expresión **no depende de $b$**: $G \circ \Phi_b$ es una "función de Cantor prima" universal. |
| 5 | Irracionalidad, medida y trascendencia (`thm:transcendence`) | (1), (2) y (4) correctos. (3) usa Roth, con umbral $\limsup q_{k+1}/q_k > 2$. | Los aproximantes tienen denominador $b^{S_{j_k}}$, así que el **teorema de Ridout (1957)** da trascendencia ya con $\limsup q_{k+1}/q_k > 1$. Ejemplo incondicional: si $q_k$ es el menor primo $\ge 2^k$, el cociente tiende a 2; Roth no concluye nada y Ridout da trascendencia en toda base. Añadir que $\Phi_b(A) \in \mathbb{Q}$ si y solo si $A$ es finito. Dejar explícita la frontera: si $q_{k+1}/q_k \to 1$ (todos los primos, clases residuales) no se obtiene nada, y la trascendencia de $\mathcal{C}_b$ sigue abierta hasta donde conozco (confirmarlo en la revisión bibliográfica). |
| 6 | Sismógrafo de Engel (`thm:seismograph`) | La hipótesis (que $\delta_k$ sea tan pequeño que coincidan los $m$ primeros dígitos) es casi la conclusión. | Dar una condición explícita y verificable: una cota de $\delta_k$ en función de la distancia de $1/x_i$ al entero inferior a lo largo de la órbita de $r_k$. Si no, degradarlo a lema; el contenido computacional pasa a `ceexp`. |
| 7 | Serie de Dirichlet y franja sin ceros (`thm:dirichlet`) | Correcto. La prueba de (2) vale para todo $b \ge 2$ con la cota de cola del Teorema 1; no hace falta tratar $b = 2, 3$ aparte. | Simplificar la prueba. Certificar $\sigma_0(b)$ con intervalos (la condición de dominancia es real) o etiquetarlo como numérico. Quitar la frase sobre la hipótesis de Riemann de la observación: no aporta y roza AGENTS §2.4.4. |
| 8 | Discrepancia exacta e hiperuniformidad (`thm:hyperuniform`) | Identidad correcta. "Clase I" no está definida para sucesiones con pesos. | Definir la noción usada (varianza acotada de sumas en ventanas) citando a Torquato (2018). Escribir la media y la varianza de $R_b$ como límites de Cesàro, con prueba. |
| 9 | Sumas de Ramanujan y autocovarianza (`thm:ramanujan`) | Correcto (identidad de una línea). | Mantener. Señalar que $\Phi_b$ es límite-periódica (espectro puramente puntual) y citarlo. |
| 10 | Expansiones de $\mathcal{L}_b$ (`thm:Lb-expansions`) | (1) Engel: correcto y completo para todo $b$. (2) Pierce, CF y Lüroth: un enunciado con "≈" y "verificado para $3 \le b \le 15$" no es un teorema. | Opción preferida: probar para todo $b$ los tres primeros términos de Pierce y la longitud **exacta** de la racha de 2 en Lüroth, a partir de la descomposición geométrica que ya está en la prueba. Si no: proposición finita certificada (tabla exacta para $3 \le b \le 15$) más una conjetura. |
| 11 | Integral de Borwein–Copeland–Erdős (`thm:borwein`) | Correcto: condición de Borwein con $a_1 = 2b^{-S_1}$ y convergencia dominada. | Citar el resultado para productos infinitos (Borwein–Borwein–Mares, 2002) y fijar la definición de sinc. |
| O | Dualidad paramétrica (observación) | Numérica. | Certificar $\alpha_c(b) = 1 - \sigma_0(b)$ con intervalos o etiquetarlo como numérico. |

Referencias para la revisión bibliográfica: Ridout (1957); Bugeaud, *Approximation by Algebraic Numbers* (2004); Galambos (1976) y Erdős–Rényi–Szüsz (1958) para Engel; Borwein–Borwein (2001) y Borwein–Borwein–Mares (2002); Torquato (2018). Todas deben pasar `bibcheck --online` antes de citarse.

### 2.3 Posicionamiento

Con los refuerzos de §2.2 (sobre todo Ridout, la función de Cantor prima universal y las leyes de $\mathcal{L}_b$ para todo $b$), P15 es un artículo de teoría de números elemental-analítica para una revista de nivel medio. Antes del envío se decide si dividirlo en dos:

- **(i)** valoración, Cantor y trascendencia;
- **(ii)** distribución, Dirichlet, Ramanujan y Borwein.

Solo se divide si cada mitad queda con un resultado central propio; si no, va en un único artículo. Las revistas candidatas se eligen en la puerta G4 (§2.4) según la versión final.

### 2.4 Cartera de papers v3.0 y puertas de calidad

**Puertas** (cada paso es un estado del issue del paper):

| Puerta | Criterio de salida |
| :--- | :--- |
| G0 Idea | Issue con enunciados candidatos y evidencia inicial |
| G1 Novedad | Búsqueda en zbMATH, MathSciNet, arXiv y OEIS documentada en el issue; resultados conocidos citados o descartados |
| G2 Pruebas | Pruebas completas de todo lo que se llama teorema, más una revisión adversarial interna que intenta romper cada enunciado |
| G3 Verificador | Verificador exacto (sin `float` en aserciones) en ambos backends, manifiesto SHA-256 y registro en CI, `INDEX.yaml`, README y `self.bib` |
| G4 Manuscrito | `bibcheck --online` limpio; `latexmk` con 0 overfull y 0 referencias indefinidas; terminología estándar; afirmaciones etiquetadas (teorema, condicional, `[emp]`) |
| G5 Envío | Revista elegida, carta de presentación, versión en arXiv si procede |

Solo los candidatos que pasan G2 reciben número de paper.

**Candidatos:**

| ID | Tema | Base | Puerta actual | Dependencias |
| :--- | :--- | :--- | :--- | :--- |
| P15 | Inmersiones radicales en la escala de Copeland–Erdős (refuerzos §2.2) | P15 actual | G2 parcial | V3-02, V3-40 |
| P16 | Leyes exactas de Engel, Pierce, Lüroth y CF de $\mathcal{L}_b$ y de constantes de "fronteras de bloque" | Teorema 10 de P15 | G0 | Si la prueba general resulta corta, se integra en P15 |
| P17 | Estadística certificada de constantes enmascaradas $\Phi_b(A)$ (clases residuales, primos gemelos, Sophie Germain) a $10^6$–$10^7$ dígitos | Preguntas abiertas de `PAPERS_V3_0.md` | G0 | Motor (F4) y núcleo nativo (F3). Paper computacional con etiquetas `[emp]`, $N$ y pruebas estadísticas |
| P18 | Ceros de $F_b(s)$ certificados (principio del argumento con intervalos) y $\sigma_0(b)$ exacto | Teorema 7 de P15 | G0 | Aritmética de intervalos complejos (ola 9) |
| — | Línea B: detectores de multiplicidad sobre ternas $abc$ | `PAPERS_V3_0.md` | Exploratoria | Solo se numera si aparece un enunciado demostrable; mientras tanto es un informe del motor |

### 2.5 Checklist técnico por paper

Se aplica a P15 en V3-02 y a cada paper nuevo:

1. Directorio `papers/<slug>/` con `.tex`, `verify_*.py`, manifiesto JSON y `README.md` con sumas SHA-256.
2. Entradas en `papers/INDEX.yaml`, `README.md` y `refs/self.bib`. El título de `LP26*` debe coincidir con `\title{...}` (AGENTS §2.3.4).
3. Verificador con bloque oráculo independiente (solo `Fraction`, `int` e `isqrt`) y sin `float` en ninguna aserción certificada. Cada afirmación finita del texto debe tener su comprobación exacta.
4. Corre en `verify-research` (stdlib y gmpy2) y compila en `compile-papers`.
5. Declaración de uso de IA coherente con la política del autor. Terminología estándar en todo el `.tex`.

### 2.6 P1–P14

En v3.0 solo reciben mantenimiento. Los envíos siguen los issues #197–#206, fuera de este plan. Se lleva a qa la corrección de $\kappa(8)$ pendiente del #213. Las consolidaciones #201–#203 esperan decisión del autor.

---

## 3. Pilar B — Núcleo Rust con API y empaquetado en Python

### 3.1 Principios

1. **API pública intacta.** Mismas firmas, mismos tipos de retorno, mismas excepciones y mensajes. Los usuarios no cambian nada.
2. **Python puro como referencia.** Toda función nativa tiene su gemela en Python que sigue siendo oráculo y respaldo. Se prueba la paridad bit a bit entre `native`, `gmpy2` y `stdlib` de `terms`, `carries`, `terms_sha256`, `interval_sha256`, estados de verificación y errores.
3. **Cero dependencias en tiempo de ejecución.** `pip install ceexp` funciona sin compilador en cualquier plataforma.
4. **Seguridad.** `#![forbid(unsafe_code)]` en `ceexp-core`. El único código con FFI es la capa PyO3. No hay `float` en certificados ni estado global mutable.
5. **Gobernanza.** El PR de ADR-0004 incluye la enmienda de AGENTS §2.1 ("núcleo stdlib" pasa a "núcleo sin dependencias en tiempo de ejecución, con extensión nativa opcional y respaldo puro") y de §2.2 y §2.3 (paridad de tres backends, puertas de Rust).

### 3.2 Arquitectura

```mermaid
flowchart TD
    API["API pública ceexp (Python)<br/>certify_expansion, certify_decimal_maps,<br/>certify_batch, verify_certificate, engine"] --> VAL["Validación, dataclasses,<br/>JSON y errores (Python)"]
    VAL --> DISP["Selector de backend (ContextVar)<br/>auto | native | gmpy2 | stdlib"]
    DISP --> NAT["ceexp._native<br/>(PyO3, abi3-py311, libera el GIL)"]
    DISP --> GMP["gmpy2 (opcional)"]
    DISP --> STD["Python puro<br/>(referencia y oráculo)"]
    NAT --> CORE["crate ceexp-core (Rust, sin unsafe)<br/>dígitos · 5 mapas · CF/Half-GCD · hash<br/>cribas · operadores modulares"]
    CORE --> BIG["trait BigNat<br/>(biblioteca según ADR-0005)"]
    CORE --> PAR["rayon<br/>(lotes y barridos deterministas)"]
```

Estructura del repositorio:

```text
rust/
├── Cargo.toml              # workspace; Cargo.lock versionado
├── rust-toolchain.toml     # toolchain fijado
├── deny.toml               # licencias y avisos (cargo-deny)
├── ceexp-core/             # biblioteca Rust pura, sin PyO3
│   ├── src/
│   │   ├── lib.rs
│   │   ├── bignum/         # trait BigNat + adaptador de la biblioteca elegida
│   │   ├── digits.rs       # parseo y generación de dígitos (C_b, concatenaciones)
│   │   ├── sieve.rs        # criba segmentada; spf, μ, φ, λ, ω, Ω, rad
│   │   ├── expansions/     # affine.rs, engel.rs, pierce.rs, luroth.rs,
│   │   │                   # greedy.rs, cf.rs, lehmer.rs, halfgcd.rs
│   │   ├── certificate/    # encode.rs (codificación canónica), hash.rs
│   │   ├── batch.rs        # lotes con rayon y orden determinista
│   │   ├── modular.rs      # Montgomery/Barrett, a^n mod n, escaleras de Lucas
│   │   └── ball.rs         # CertifiedBall (ola 9)
│   ├── benches/            # criterion
│   ├── tests/              # vectores dorados compartidos con Python
│   └── fuzz/               # objetivos de cargo-fuzz
└── ceexp-py/               # cdylib PyO3 → módulo ceexp._native
src/ceexp/_native.pyi       # stubs de tipos para mypy --strict
src/ceexp/_backend.py       # selector con ContextVar
```

### 3.3 Decisión de empaquetado (ADR-0004)

| Opción | Descripción | Ventajas | Inconvenientes | Veredicto |
| :--- | :--- | :--- | :--- | :--- |
| A | Un paquete con `maturin` como backend de build | Herramienta estándar de PyO3 | El sdist exige Rust para instalarse: rompe `pip install ceexp` sin compilador | Descartada |
| B | Dos paquetes: `ceexp` puro (como hoy) y `ceexp-native` (maturin, abi3) vía `pip install "ceexp[native]"`, igual que `[fast]` con gmpy2 | Máxima continuidad con ADR-0002 | La aceleración no es la opción por defecto; dos pipelines y versiones acopladas | Alternativa |
| **C** | **Un paquete `ceexp` con setuptools + setuptools-rust y extensión opcional `ceexp._native`.** Se publican wheels abi3 por plataforma, una wheel pura `py3-none-any` y un sdist que, sin Rust, instala en modo puro | Rápido por defecto donde hay wheel; universal; sin dependencias en ejecución; el empaquetado sigue siendo setuptools (Python) | Matriz de wheels en CI; hay que enmendar ADR-0002 | **Recomendada** |

Con la opción C, pip elige la wheel de plataforma cuando existe y la pura en el resto. La variable `CEEXP_PURE=1` fuerza el build puro, para generar la wheel `py3-none-any` y para depurar. El spike S1 valida C de punta a punta antes de aceptar el ADR.

### 3.4 Biblioteca de enteros grandes (ADR-0005)

| Opción | Licencia | Código C | Portabilidad de wheels | Observaciones |
| :--- | :--- | :--- | :--- | :--- |
| `rug` (GMP vía `gmp-mpfr-sys`) | LGPL-3.0+ | Sí: compila GMP | Windows exige toolchain GNU, lo que choca con CPython MSVC | Referencia de velocidad; solo si S2 resuelve Windows |
| `malachite` | LGPL-3.0-only | No | Buena (Rust puro) | Algoritmos subcuadráticos. Exige aviso LGPL y permitir el reenlace, viable porque el código es abierto |
| `dashu-int` | MIT / Apache-2.0 | No | Buena | Licencia limpia; rendimiento a $10^6$–$10^8$ dígitos por medir |
| `num-bigint` | MIT / Apache-2.0 | No | Buena | División cuadrática, inadecuada a $10^6$+ dígitos; sirve como oráculo en pruebas Rust |
| Propia | MIT | No | Buena | Control total, pero costo y riesgo altos. En v3.0 solo para rutas `u64`/`u128` y Lehmer; una FFT propia se evalúa en v4.0 |

**Política:**

- Los valores de hasta 128 bits usan aritmética de máquina; el resto pasa por el `trait BigNat`.
- La biblioteca se elige con los números de S2: velocidad a $10^3$–$10^7$ dígitos en multiplicación, `divmod`, GCD/Half-GCD y parseo decimal, compilación en las 6 plataformas, y licencia.
- Si se elige una biblioteca LGPL, `deny.toml` registra la excepción, la wheel incluye el aviso y el ADR lo justifica. La decisión de aceptar LGPL es tuya (§8).

### 3.5 Orden de migración

Cada ola es un PR. El orden sigue el costo medido en §1.5 y las dependencias.

| Ola | Python actual | Componente Rust | Motivo | Paridad exigida |
| :--- | :--- | :--- | :--- | :--- |
| 1 | `certificate.py`: codificación y hash de términos | `certificate/{encode,hash}.rs` | 5–6 % del tiempo a $10^6$ y base de toda la paridad | Vectores dorados + Hypothesis |
| 2 | `constant.py` (270 líneas): dígitos de $\mathcal{C}_b$, `concatenation_digits`, `int_from_digits` | `digits.rs`, `sieve.rs` | Entrada de todas las operaciones; el parseo es el 9 % de Lüroth en stdlib | Cadenas idénticas y SHA-256 |
| 3 | `expansions.py`: Lüroth, Engel, Pierce y voraz (`_luroth_iterate`, `_compose_affine`, `_merge_affine`, `_certify_rec_map`) | `expansions/{affine,luroth,engel,pierce,greedy}.rs` | ≈ 73 % de Lüroth con gmpy2 es trabajo por término | `terms`, `terms_sha256`, `interval_sha256` |
| 4 | `expansions.py`: CF (`_cf_iterate`, matrices, paso Lehmer de 56 bits, Half-GCD) | `expansions/{cf,lehmer,halfgcd}.rs` | ≈ 56 % de CF con gmpy2 es por término; 76 % de CF en stdlib es aritmética grande | Idem, más la puerta Liouville |
| 5 | `certify_batch`, `certify_decimal_maps` | `batch.rs` (rayon) | Elimina el costo fijo de `ProcessPoolExecutor` (≈ 12–13 ms por lote, según `docs/api.md`) | Orden determinista con 1, 2 y 8 hilos |
| 6 | `verify_certificate` | `certificate/verify.rs` | Reverificación masiva en el motor | Mismos estados (`OK`, `OK_PREFIX_CERTIFIED`, `NON_MAXIMAL_PREFIX`) |
| 7 | API nueva `ceexp.generators`: cribas | `sieve.rs` | El motor y los papers la necesitan | Contra cribas puras hasta $10^7$ |
| 8 | `experimental/modular_residues.py` (751 líneas) | `modular.rs` | Barridos de $a^n \bmod n$ y P4/P7/P8/P12 | Contra Python en rangos completos |
| 9 | `intervals.py` (815) + `zeta.py` (1 073): `CertifiedBall` (primero en Python como especificación) y Euler–Maclaurin | `ball.rs`, `zeta.rs` | P13, P14, P15 ($\sigma_0$) y P18 | Oráculos $\pi^{2k} B_{2k}$ y Fraction |
| — | `algebraic`, `oppenheim`, `laurent`, `series`, `residue`, `cli`, `verify`, `benchmark` | Siguen en Python en v3.0 | Costo bajo o sin medir | — |

### 3.6 Interfaz Python–Rust

- **Entrada:**
  - Los dígitos se pasan como `bytes` ASCII validados, leídos sin copia desde Rust.
  - Los enteros Python se convierten con `int.to_bytes`/`int.from_bytes` en binario, en tiempo lineal y sin pasar por cadenas decimales.
- **Salida:**
  - Los términos se devuelven como `int` de Python: los pequeños por la vía rápida de 64 bits y los grandes por bytes.
  - S3 decide si conviene además un búfer compacto con conversión perezosa para millones de términos.
- **GIL:**
  - Todo cálculo largo corre con el GIL liberado (`Python::detach`, llamado `allow_threads` en versiones anteriores de PyO3).
  - Entre bloques se comprueba `check_signals()` para que `Ctrl+C` interrumpa.
- **Errores:** los mismos tipos y mensajes que la ruta pura. Las pruebas comparan las excepciones.
- **Límites:** se conservan las guardas de tamaño (como `max_digits`) y la regla de no tocar `sys.set_int_max_str_digits()`.
- **Versiones de Python:**
  - `abi3-py311`: una wheel por plataforma para 3.11 o superior.
  - Las builds sin GIL (3.13t/3.14t) no admiten abi3 y van como wheels aparte en v3.x.

### 3.7 Paridad, pruebas y fuzzing

1. **Rust:** pruebas unitarias y `proptest` contra una referencia (`num-bigint`, solo en pruebas) y los vectores dorados. `cargo-fuzz` cubre el parseo de dígitos, los cinco mapas, Lehmer/Half-GCD, la codificación de términos y `CertifiedBall`.
2. **Python:** la suite completa corre tres veces (`CEEXP_BACKEND=native|gmpy2|stdlib`). Hypothesis compara los tres backends en intervalos aleatorios, fronteras diádicas y decimales, sumas de Liouville y unidades cuadráticas.
3. **Manifiestos:** los verificadores de P1–P15 deben reproducir sus manifiestos SHA-256 actuales sin cambios con cualquier backend.
4. **Determinismo:** mismos hashes con 1, 2 y 8 hilos, y entre plataformas.
5. **Miri** sobre las rutas puras de `ceexp-core`, en un job programado (es lento).

### 3.8 Empaquetado y CI

| Job nuevo | Cuándo | Contenido |
| :--- | :--- | :--- |
| `rust-checks` | Cada PR | `cargo fmt --check`, `cargo clippy -D warnings`, `cargo test`, `cargo deny check`, `cargo audit` |
| `parity` | Cada PR | Suite Python con los tres backends y vectores dorados |
| `wheels` | PRs que tocan `rust/` o el empaquetado, y merges a qa | manylinux_2_28 x86_64/aarch64, musllinux_1_2 x86_64, macOS arm64 y x86_64, Windows x64, wheel pura y sdist sin Rust; cada wheel se instala y se prueba en un entorno limpio |
| `fuzz` y `miri` | Programado (semanal) | Campañas cortas con corpus versionado |
| `bench` | Merges a qa | Matriz de §3.10 en el runner de CI. Es informativa en runners compartidos; la puerta de release se mide en una máquina fija |
| `release` | Tag | Publicación con *trusted publishing* (OIDC) en PyPI, precedida de TestPyPI |

### 3.9 Riesgos del núcleo

| Riesgo | Mitigación |
| :--- | :--- |
| La biblioteca elegida es más lenta que GMP en números enormes | S2 mide antes de comprometerse; el selector `auto` enruta por tamaño |
| Licencia LGPL | Decisión explícita (§8); alternativa MIT con `dashu` y rendimiento a medir |
| Windows y aarch64 complican los builds | S1 valida la matriz completa antes de portar nada |
| Divergencias sutiles (prefijo máximo, codificación) | Especificación canónica primero (V3-12), vectores dorados y fuzzing diferencial |
| Mantener dos implementaciones | La Python es la especificación ejecutable; cada cambio de semántica se hace primero en Python, con prueba, y luego en Rust |
| Tiempo de CI | Las wheels solo corren donde hacen falta; caché de cargo |

### 3.10 Objetivos de rendimiento

Son hipótesis hasta los resultados de S2 y S4. Si un objetivo cambia, se actualiza aquí en el mismo PR del ADR.

| Operación sobre $\mathcal{C}_{10}$ | Medido gmpy2 | Medido stdlib | Objetivo `native` v3.0 |
| :--- | ---: | ---: | :--- |
| Lüroth $10^5$ | 0.178 s | 0.300 s | ≤ 0.030 s |
| CF $10^5$ | 0.210 s | 0.532 s | ≤ 0.040 s |
| Lüroth $10^6$ | 2.058 s | 8.337 s | ≤ 0.40 s (≥ 5× gmpy2) |
| CF $10^6$ | 2.455 s | 19.165 s | ≤ 0.50 s (≥ 5× gmpy2) |
| Engel / Pierce $10^6$ | 0.386 / 0.381 s | 5.443 / 5.089 s | ≤ 1.1× gmpy2 y ≥ 10× stdlib |
| Voraz $10^6$ | 0.337 s | 7.860 s | ≤ 1.1× gmpy2 y ≥ 10× stdlib |
| Dígitos $10^6$ | 0.064 s | 0.075 s | ≤ 0.020 s |
| Lote de 8 tareas × $10^3$ dígitos | 9.4 ms en serie (`docs/api.md`) | 10.5 ms en serie (`docs/api.md`) | ≤ 1 ms, sin procesos |
| Lüroth / CF $10^7$ | 31.3 s (1.7.0, 260 MiB) | — | ≤ 6 s, con memoria no peor que la línea base |

**Regla de no regresión:** en ninguna celda de la matriz `native` puede ser más de un 10 % más lento que gmpy2. Si lo es, `auto` enruta esa operación y ese rango de tamaños al backend más rápido, y la celda se documenta.

---

## 4. Pilar C — Motor de operaciones (`ceexp.engine`)

### 4.1 Objetivo

Producir resultados certificados en masa, reproducibles y trazables, listos para tablas, informes y papers. Las operaciones de hoy son llamadas sueltas en verificadores. El motor las convierte en planes declarativos que se ejecutan en paralelo, se guardan por contenido y se reutilizan.

### 4.2 Conceptos

| Concepto | Definición |
| :--- | :--- |
| Operación | Función pura registrada con nombre, versión, tipos de entrada y salida, **nivel de garantía** (`Certified`, `Exact`, `Heuristic`), modelo de costo e implementaciones (nativa o Python) |
| Plan | Archivo TOML que describe un grafo acíclico de operaciones (fuentes, transformaciones, análisis, informes) |
| Nodo | Instancia de una operación con parámetros concretos. Su identificador es el SHA-256 de la operación, su versión, sus parámetros, los hashes de sus entradas y la versión del esquema |
| Ejecución | Recorrido del grafo con manifiesto de procedencia: versión de `ceexp`, backend, hash de la build nativa, plataforma, Python y hash del plan |
| Artefacto | Resultado guardado por contenido: dígitos, términos (codificación LEB128), intervalos, tablas |
| Informe | Renderizado de artefactos a LaTeX, Markdown, CSV o JSON, con la etiqueta de garantía de cada dato |

### 4.3 Arquitectura

```mermaid
flowchart LR
    TOML["Plan TOML"] --> PLAN["Planificador<br/>(grafo, deduplicación por hash)"]
    PLAN --> SCHED["Ejecutor<br/>hilos sin GIL para ops nativas;<br/>procesos como respaldo;<br/>presupuesto de memoria; reanudación"]
    SCHED --> OPS["Registro de operaciones<br/>(nativas por lotes + Python)"]
    OPS --> STORE[("Almacén por contenido<br/>.ceexp/store/")]
    STORE --> REP["Informes<br/>LaTeX · Markdown · CSV · manifiesto"]
    STORE --> VER["verify-run<br/>(reverificación independiente)"]
```

Almacén:

```text
.ceexp/store/
├── objects/ab/cdef…          # blobs: dígitos, términos (LEB128), intervalos
└── runs/<id-ejecución>.json  # plan, hashes de nodos, procedencia
```

### 4.4 Ejemplo de plan

```toml
[plan]
name = "mascaras-clases-residuales"
requires = "ceexp>=3.0"

[[source]]
id = "phi_1mod4"
op = "masked_copeland_erdos"
base = 10
primes = { residue = 1, modulus = 4 }
digits = 1_000_000

[[transform]]
id = "cf"
input = "phi_1mod4"
op = "certify_expansion"
map = "continued_fraction"

[[analysis]]
id = "estadistica_cf"
input = "cf"
op = "cf_statistics"   # Khinchin, Lévy, Gauss–Kuzmin: Heuristic → [emp] con N y prueba

[[report]]
op = "latex_table"
inputs = ["estadistica_cf"]
output = "tables/phi_1mod4.tex"
```

```python
from ceexp.engine import Plan, run

plan = Plan.from_toml("planes/mascaras.toml")
result = run(plan, workers=8, store=".ceexp/store")
result.report("latex_table", "tables/phi_1mod4.tex")
```

Comandos de consola: `ceexp run plan.toml`, `ceexp report <ejecución>`, `ceexp verify-run <ejecución>` y `ceexp store gc`. Los nombres usan terminología estándar (AGENTS §1.1).

### 4.5 Catálogo inicial de operaciones

| Familia | Operaciones |
| :--- | :--- |
| Fuentes | `copeland_erdos` ($\mathcal{C}_b$), `masked_copeland_erdos` ($\Phi_b(A)$ con predicados: clase residual, lista explícita, gemelos, Sophie Germain, Mersenne y Fermat conocidos), `radical_copeland_erdos` ($\Phi_b(n)$), `boundary_indicator` ($\mathcal{L}_b$), concatenaciones, racionales y algebraicos (`certify_algebraic`) |
| Transformaciones | Los cinco mapas y esquemas de Oppenheim con prefijo certificado; Engel por intervalos para sismografía |
| Análisis exactos | Rachas y ecos (`detect_constant_runs`, `detect_periodic_echoes`), saltos de sismógrafo, sumas parciales y $R_b(L)$ exactos, autocovarianzas exactas por la fórmula de Ramanujan |
| Análisis estadísticos (`Heuristic`) | Khinchin, Lévy, Gauss–Kuzmin, frecuencias de Lüroth contra la medida de Lüroth, crecimiento de Engel. Siempre con $N$, la prueba usada y el valor $p$ |
| Barridos aritméticos | Cribas ($\mathrm{spf}$, $\mu$, $\varphi$, $\lambda$, $\omega$, $\Omega$, $\mathrm{rad}$), $a^n \bmod n$, Teichmüller, Carmichael, filtros para ternas $abc$ |
| Analíticas | `zeta_interval`, cota certificada de $\sigma_0(b)$ y, después, ceros de $F_b(s)$ |
| Explorador de leyes cerradas | Para una familia indexada por $b$ (o por otro parámetro), calcula prefijos certificados en un rango, ajusta cada término por interpolación exacta (polinomios y racionales en $b$ y en cantidades como $\pi(b-1)$) con bases de entrenamiento, y verifica en bases reservadas. Produce **candidatos a conjetura** con su evidencia; nunca teoremas. Las leyes de Pierce y CF de $\mathcal{L}_b$ (Teorema 10) son el caso de prueba |

### 4.6 Higiene de afirmaciones integrada

- Cada artefacto lleva su nivel de garantía. El renderizador marca `[emp]` todo resultado `Heuristic` e incluye $N$ y la prueba estadística.
- Un informe no puede titular "Teorema" ni "certificado" algo que no sea `Certified` o `Exact`. Hay una prueba que lo impide.
- Ningún análisis certificado acepta `float`. Las operaciones con `float` (FFT, estadística) se declaran `Heuristic`.

### 4.7 Escala

- Los trabajos pequeños se agrupan en una sola llamada nativa para amortizar la frontera Python–Rust.
- Hay paralelismo entre núcleos con resultados en orden determinista.
- Para $10^8$ dígitos hay *streaming* de dígitos y elevación de precisión incremental: se guarda el mapa compuesto y se refina sin recalcular el prefijo, según el diseño de §4.1 del plan maestro anterior.
- Las ejecuciones son reanudables por nodo.

### 4.8 Kit de paper

`scripts/new_paper.py <slug>` crea el esqueleto completo de §2.5:

- `.tex` con la estructura de etiquetas de garantía;
- `verify_*.py` con su bloque oráculo independiente;
- manifiesto y README con sumas;
- entradas en `INDEX.yaml` y `self.bib`.

Las tablas del paper se generan desde una ejecución del motor (`tables_generated.tex`), y el verificador comprueba el manifiesto de esa ejecución.

### 4.9 Pruebas del motor

- Determinismo: mismo plan, mismos hashes, con los tres backends y con distinto número de hilos.
- Caché: cambiar un parámetro invalida solo los nodos dependientes.
- Recuperación: matar el proceso a mitad y reanudar da el mismo resultado.
- Propiedades del planificador (grafos aleatorios).
- `verify-run` detecta cualquier alteración del almacén.

---

## 5. Hoja de ruta

### 5.1 Fases

```mermaid
flowchart LR
    F0["F0 Preparación"] --> F1["F1 Spikes y ADRs"]
    F1 --> F2["F2 Cimientos nativos"]
    F2 --> F3["F3 Migración por olas"]
    F2 --> F4["F4 Motor de operaciones"]
    F0 --> F5["F5 Papers v3.0"]
    F3 -. kernels nativos .-> F4
    F4 -. datos certificados .-> F5
    F3 --> F6["F6 Endurecimiento y release"]
    F4 --> F6
    F5 --> F6
```

### 5.2 Backlog por fase

Cada fila es un issue del milestone `v3.0.0` y, salvo que se indique otra cosa, un PR a `qa`. Tamaños: S < 300 líneas, M < 800, L con división obligatoria en varios PRs.

| ID | Fase | Entregable | Tamaño | Depende de | Criterio de aceptación |
| :--- | :--- | :--- | :--- | :--- | :--- |
| V3-01 | F0 | Este plan y ADR-0004…0009 en estado Propuesto | S | — | Revisado y aprobado por el autor |
| V3-02 | F0 | Integrar P15: mover a `papers/`, registrar en INDEX, README y `self.bib`, verificar y compilar en CI, verificador sin `float`, comprobaciones exactas de cada afirmación finita | M | — | CI verde con P15 en `verify-research` y `compile-papers` |
| V3-03 | F0 | Cerrar #213; corregir $\kappa(8) = 576/257$ en `RESUMEN_v9.md` | S | — | PR fusionado y #213 cerrado con referencia |
| V3-04 | F0 | `benchmarks/baseline.py`: matriz $10^4$–$10^7$, cinco mapas, dígitos, lotes y memoria, medianas de 5 corridas, JSON con máquina y versión, en `benchmarks/results/` | M | — | JSON versionado de la línea base 2.0.0 |
| V3-05 | F0 | Milestone `v3.0.0`, épicas y etiquetas (`pilar-papers`, `pilar-rust`, `pilar-motor`) y estos issues en GitHub | S | V3-01 | Backlog visible |
| V3-06 | F0 | Terminología: sustituir el apodo de `PAPERS_V3_0.md` por "operador de residuo modular" | S | — | `audit_all_papers.py` sin avisos |
| S1 | F1 | Spike de empaquetado: extensión mínima `ceexp._native` con la opción C (y maturin como contraste), wheels en las 6 plataformas, wheel pura y sdist sin Rust | M | — | Instalación y `import` en contenedores limpios de cada destino; ADR-0004 aceptado |
| S2 | F1 | Spike de enteros grandes: `rug`, `malachite`, `dashu` y `num-bigint` en multiplicación, `divmod`, GCD/Half-GCD y parseo a $10^3$–$10^7$ dígitos; licencias; build en Windows | M | — | Tabla de resultados y ADR-0005 aceptado |
| S3 | F1 | Spike de interfaz: costo de convertir enteros y de devolver $10^6$ términos | S | S1 | Formato de salida decidido |
| S4 | F1 | Prototipo de Lüroth nativo (bucle por término y composición afín) contra gmpy2 a $10^5$/$10^6$ | M | S2 | Objetivos de §3.10 confirmados o corregidos |
| V3-10 | F2 | Workspace `rust/`, `rust-toolchain.toml`, `deny.toml`, `Cargo.lock` y extensión vacía integrada en el build | M | S1 | `pip install .` funciona con y sin Rust |
| V3-11 | F2 | Selector con `ContextVar`: `force_backend("native"\|"gmpy2"\|"stdlib")`, `force_stdlib()` compatible, variable `CEEXP_BACKEND` | M | — | Prueba multihilo sin contaminación cruzada; AGENTS §2.2 actualizado |
| V3-12 | F2 | Especificación canónica de certificados (`docs/spec/certificados.md`) y vectores dorados extraídos de los manifiestos de P1–P15 (ADR-0006) | M | — | Las pruebas Python validan los vectores |
| V3-13 | F2 | CI: `rust-checks`, `parity`, `wheels`, publicación de prueba en TestPyPI | M | V3-10 | Jobs verdes |
| V3-14 | F2 | `src/ceexp/_native.pyi` y `mypy --strict` con la extensión | S | V3-10 | 0 errores |
| V3-20…V3-28 | F3 | Olas 1–9 de §3.5, un PR cada una | M/L | V3-11/12/13 | Paridad de tres backends, manifiestos de P1–P15 intactos, celda de rendimiento cumplida o enrutada |
| V3-30 | F4 | Núcleo del motor: `Plan`, grafo y registro de operaciones (ADR-0008) | M | V3-11 | Pruebas de planificador |
| V3-31 | F4 | Almacén por contenido y procedencia | M | V3-30 | `verify-run` detecta alteraciones |
| V3-32 | F4 | Ejecutor: hilos y procesos, memoria y reanudación | M | V3-30 | Pruebas de recuperación |
| V3-33 | F4 | Informes: LaTeX, Markdown, CSV y manifiesto, con higiene de afirmaciones | M | V3-31 | Prueba que impide "certificado" sobre `Heuristic` |
| V3-34 | F4 | Operaciones nativas por lotes | M | V3-24, V3-30 | Escala lineal en núcleos en la matriz de §3.10 |
| V3-35 | F4 | Comandos `ceexp run`, `report`, `verify-run` y `store gc` | S | V3-31 | Tutorial ejecutable |
| V3-36 | F4 | Explorador de leyes cerradas | M | V3-34 | Reencuentra las leyes de Pierce y CF de $\mathcal{L}_b$ |
| V3-37 | F4 | Kit de paper (`scripts/new_paper.py`) | S | V3-33 | Un paper de prueba pasa CI de punta a punta |
| V3-38 | F4 | Documentación del motor (`docs/engine.md`, tutorial, garantías en `docs/api.md`) | S | V3-35 | Fragmentos del tutorial ejecutados en CI |
| V3-40 | F5 | P15: Ridout, constante óptima, función de Cantor prima, condición explícita del sismógrafo, $\sigma_0$ certificado, definición de hiperuniformidad, notación y bibliografía | L | V3-02 | Puertas G2–G4 |
| V3-41 | F5 | Decisión de división de P15 | S | V3-40 | Registrada en el issue |
| V3-42 | F5 | P16: leyes de $\mathcal{L}_b$ para todo $b$ (o integración en P15) | M | V3-36 | G2 |
| V3-43 | F5 | P17: estadística certificada de $\Phi_b(A)$ con el motor | L | F3, F4 | G3 |
| V3-44 | F5 | P18: ceros certificados de $F_b(s)$ (opcional para 3.0) | L | V3-28 | G2 |
| V3-45 | F5 | Línea B como informe del motor | M | F4 | Informe con etiquetas `[emp]` |
| V3-50 | F6 | `docs/api.md` con garantías, tutorial, CHANGELOG, `CITATION.cff` y JOSS (`paper/paper.md`) si procede | M | F3, F4 | `test_docs_sync` verde |
| V3-51 | F6 | Auditoría completa de código y matemáticas sobre qa congelado | M | Todo | Sin defectos abiertos de solidez |
| V3-52 | F6 | Revisión del autor en qa, `release/v3.0.0`, PR a `main` y tag | S | V3-51 | Aprobación del autor |

### 5.3 Proceso por PR

- Ramas `feat/v3-<id>-<slug>` o `fix/v3-<id>-<slug>` desde `qa`, y PR a `qa` con la plantilla de puertas (§6.1). Revisión independiente del autor del cambio. Fusión solo con CI verde.
- Un PR no mezcla un port nativo con cambios de API o de semántica. Si la semántica cambia, primero se cambia en Python (con prueba) y después en Rust.
- Cada ola de F3 adjunta en el PR la tabla antes/después de §3.10 generada por `benchmarks/baseline.py`.

---

## 6. Puertas de calidad

### 6.1 En cada PR a qa

1. Las seis puertas de AGENTS §2.3, sin cambios: mypy, ruff, suite en ambos backends, bibcheck, verificadores y tutorial, LaTeX.
2. Si el PR toca `rust/`: `cargo fmt`, `clippy -D warnings`, `cargo test`, `cargo deny` y `cargo audit`.
3. Paridad de tres backends y vectores dorados.
4. Manifiestos de P1–P15 sin cambios, salvo PRs de papers que los regeneran a propósito y lo declaran.
5. Ninguna celda de rendimiento empeora más de un 10 % (informativo en runners compartidos).

### 6.2 Release v3.0.0

- [ ] Wheels nativas en las 6 plataformas, más wheel pura y sdist, instaladas y probadas en limpio.
- [ ] Paridad de tres backends con 0 discrepancias en la suite completa, Hypothesis y fuzzing (al menos $10^7$ iteraciones por objetivo sin fallos).
- [ ] Objetivos de §3.10 cumplidos o celdas enrutadas y documentadas.
- [ ] Motor con almacén, informes, comandos y tutorial; un plan de ejemplo reproduce sus hashes en las tres plataformas principales.
- [ ] P15 en G4 o superior; resto de candidatos en el estado que declare el CHANGELOG.
- [ ] AGENTS.md, ADRs y `docs/api.md` actualizados; `CITATION.cff` y CHANGELOG con la versión.
- [ ] Revisión del autor en qa antes del PR a `main`.

---

## 7. Riesgos generales

| Riesgo | Impacto | Mitigación |
| :--- | :--- | :--- |
| Tres pilares a la vez | Retrasos y PRs enormes | Fases con dependencias explícitas, alcance mínimo (§0) y olas pequeñas |
| Papers numerosos pero poco profundos | Rechazos y daño a la reputación | Puertas G0–G5; nada se numera sin G2 |
| Divergencia entre backends | Certificados distintos según la máquina | Especificación primero, vectores dorados, paridad en cada PR, fuzzing |
| Licencias (LGPL) | Restricciones de distribución | Decisión explícita y documentada antes de S2 → ADR-0005 |
| Rendimiento por debajo de lo esperado | Promesas incumplidas | Objetivos atados a S2/S4 y regla de no regresión con enrutado |
| Instalación rota en alguna plataforma | Usuarios bloqueados | Wheel pura y sdist sin Rust siempre disponibles; job `wheels` |
| Seguridad de la cadena de suministro | Dependencias comprometidas | `Cargo.lock`, `cargo deny` y `cargo audit`, *trusted publishing*, dependencias mínimas |

---

## 8. Decisiones que necesito del autor

1. **Empaquetado:** opción C (un solo paquete, rápido por defecto) u opción B (`ceexp[native]` opcional).
2. **Licencias:** ¿se admite una biblioteca LGPL (`malachite` o `rug`) en las wheels, o solo MIT/Apache?
3. **Teoremas nuevos:** en qa hay 12 enunciados en `PAPERS_V3_0.md` y 11 teoremas en P15. Si los "8 teoremas nuevos" son otros, hay que añadirlos a §2.1 y pasarlos por la revisión de §2.2.
4. **P15:** aceptar los refuerzos de §2.2 y decidir, tras G2, si se divide.
5. **Consolidaciones de P1–P14** (#201–#203): se mantienen fuera de v3.0 hasta tu decisión.
6. **Ubicación de P15:** mover a `papers/` (recomendado) o ampliar los globs del CI a `papers_v3.0/`.

---

## Apéndice A — Detalle de la medición base

Comando: `certify_expansion(<mapa>, copeland_erdos_digits(n))` con el código de qa en `0eeb3aa`. gmpy2 en un entorno virtual con `gmpy2` y stdlib en uno sin él. Para cada mapa se hizo una corrida y otra con `cProfile`. Bajo cProfile, Lüroth y CF a $10^6$ tardaron 3.36 s y 3.37 s con gmpy2, y 10.81 s y 19.67 s con stdlib. Los porcentajes de §1.5 son `tottime` sobre esos totales. A $10^4$ dígitos la primera llamada incluye calentamiento (Engel con gmpy2: 0.122 s), por eso la tabla empieza en $10^5$.

## Apéndice B — Glosario

| Término | Significado en este plan |
| :--- | :--- |
| PyO3 | Biblioteca Rust para escribir módulos de extensión de CPython |
| abi3 | ABI estable de CPython: una sola wheel sirve para 3.11 o superior |
| GIL | Bloqueo global del intérprete; liberarlo permite paralelismo real en hilos |
| rayon | Biblioteca Rust de paralelismo de datos |
| Wheel pura | Wheel `py3-none-any`, sin código compilado |
| Vectores dorados | Entradas y salidas de referencia fijas (términos y hashes) que todo backend debe reproducir |
| Almacén por contenido | Almacén donde cada objeto se identifica por el SHA-256 de su contenido |
| LEB128 | Codificación de enteros de longitud variable, compacta para listas de términos |
