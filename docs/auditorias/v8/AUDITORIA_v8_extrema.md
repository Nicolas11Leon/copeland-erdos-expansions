# Auditoría v8 (extrema) del estado pre-QA de `ceexp` y de sus 14 manuscritos

**Fecha:** 2026-12-09
**Commit auditado:** `qa` = `origin/pre-qa` = `6655622`. Además se revisan los archivos sin seguimiento `experimentos/`, `site/` y `docs/roadmap_applications.md`.
**Máquina:** Linux, Python 3.12.3, gmpy2 2.3.2, TeX Live con `latexmk`.
**Método:** copia limpia con `git archive`, dos entornos virtuales (`stdlib` y `gmpy2`) y oráculos independientes escritos para esta auditoría, que no importan código del repositorio. Están en el scratchpad de la sesión: `oracles.py`, `o1.py`, `o10.py`, `o13.py`, `zeta_edge.py` y `perf.py`.

> **Cómo leer las notas.** Las auditorías v3–v7 midieron corrección, rigor y reproducibilidad, que son los puntos fuertes del proyecto, y por eso daban 9,1–9,4. Esta auditoría usa las categorías que pediste: **calidad**, **documentación**, **potencial real** y **potencial de nicho**. Mide cada paper con el criterio de un árbitro de revista, incluyendo novedad e impacto. Por eso las notas son más bajas. Que bajen no significa que los papers hayan empeorado: el listón es otro.
>
> Escala: 10 = referencia en su área; 8 = publicable en una buena revista con revisiones menores; 6 = publicable en una revista especializada tras una revisión seria; 4 = interés muy local; ≤ 3 = no defendible.
> La nota de cada categoría es la media de sus subcategorías. La global es la media de las cuatro categorías.

---

## 0. Resultado de los gates (todos ejecutados en esta auditoría)

| Gate | Resultado |
|---|---|
| Tests (`-W error::DeprecationWarning:ceexp`) | **326/326 OK** en stdlib (66 s) y en gmpy2 (40 s). Desde el sdist descomprimido: 295 OK y 14 skips (pruebas que dependen del repo, protegidas) |
| `mypy --strict` | 0 errores (19 archivos) |
| `ruff` (configuración del repo y la de AGENTS §2.3) | 0 errores, incluidos todos los `paper*/*.py` y `papers/*/*.py` |
| `bibcheck --offline --strict-no-id` | PASSED (17 archivos, 183 identificadores). No ejecuté `--online` |
| `python -m build` y `twine check` | OK con `setuptools>=77`; wheel y sdist PASSED |
| 11 verificadores y 2 scripts de JOSS | **13/13 rc = 0 en los dos backends**. P6 baja de 70,8 s a 15,6 s con gmpy2 y JOSS de 41,4 s a 12,5 s |
| LaTeX (13 manuscritos) | **0 overfull, 0 referencias o citas indefinidas**. Quedan underfull en P1 (3), P3 (5), P4 (3) y P6 (3) |
| Paridad bit a bit stdlib/gmpy2 | Mismo sha256 de términos para Engel, CF y Lüroth sobre 10⁵ y 10⁶ cifras de 𝒞 |

**Bloqueantes de la v7: todos cerrados y comprobados.**
- Assert de tiempos de P12: eliminado.
- Du18: bibcheck acepta ahora cualquiera de `issued`, `published-print`, `published-online` y `published`.
- CI: recoge los fallos sin abortar.
- `setuptools>=77`.
- `zeta_interval`: tiene ruta exp/log, `pole_guard` exacto, atajo para s grande y `max_digits`.
- P9: cadenas exactas para b ≥ 2. La tabla ya muestra los valores exactos −0,1807 y −0,1950.
- P13: C_slip ≈ 0,279015.
- `.gitignore` cubre `papers/**`.

**Oráculo de `zeta_interval`.** 14 casos límite, todos contenidos y con la anchura pedida:
- s = 1 ± 10⁻²⁰ y s = 1 ± 10⁻⁴⁰⁰ (en la v7 daban `ValueError`);
- s = 10⁴⁰⁰ (en la v7, `OverflowError`);
- s = 2 + 10⁻⁵ en 0,05 s (en la v7 tardaba 39,6 s);
- s = −1001/2 con d = 100 en 1,7 s;
- s = −10⁶/3 se rechaza al instante con un mensaje claro.

Es un trabajo de remediación excelente.

---

## 1. Hallazgos nuevos que se te pasaron (por gravedad)

1. **Proceso: otra vez un commit directo a `qa`.** `6655622` es un único commit de 41 archivos y +8079 líneas que toca el núcleo, la CI, bibcheck y los 7 papers a la vez, sin PR.
   - Es exactamente lo que la v7 pedía evitar.
   - Mezcla cambios de API pública (`zeta_interval(max_digits=…)`) con correcciones de texto. Eso hace imposible revisar o revertir por partes.
   - **Mejora:** proteger `qa` en GitHub (PR obligatorio con la CI en verde) y dividir en un PR por paper más uno para el núcleo.
2. **API nueva publicada con la versión de una release ya cerrada.** `zeta.py` (+1073 líneas, ahora re-exportado en `ceexp`) **no está en el tag `v1.7.0`**, pero `__version__` sigue siendo `1.7.0`.
   - El CHANGELOG no tiene sección "Unreleased" ni entrada de `zeta_interval`.
   - En `docs/api.md` falta el parámetro `max_digits` (líneas 168 y 170).
   - **Mejora:** pasar a `1.8.0.dev0`, añadir "## Unreleased" con `zeta_interval` y actualizar las firmas.
3. **P10: el resumen dice más que el teorema.** El resumen (línea 55) y el "Summary of Main Results" (línea 93) afirman la cascada de Engel lineal (a₅ = 2b+37 para b ≥ 521, a₆ = 2b+1049 para b ≥ 544 477, …) sin restringirla a una clase de congruencia. En el cuerpo (líneas 458–537) solo vale para **b ≡ 1 (mod 4)**.
   - Mi oráculo con `Fraction` confirma el umbral: a₆ = 2b+1050 en 544 473 y 2b+1049 en 544 477 y 544 481.
   - También confirma que la ley **falla** fuera de esa clase. Con b = 600 000 sale a₃ = 2b−800 000. Con b = 1000, a₃ = 2b.
   - **Mejora:** escribir "for b ≡ 1 (mod 4)" en el resumen y en el resumen de resultados. Lo mismo para b₄ = 2b+28, que exige b ≡ 2 (mod 4).
4. **P9: "We prove" sin la hipótesis.** El resumen dice "We prove Var(W_L) = (b−1)²L/12 + b/6, isolating b = 1 as uniquely Class-I hyperuniform". La propia Remark `rem:epistemic-sd` reconoce que son identidades válidas "under the stated second-order hypotheses on (u_k) and (r_k)", y esas hipótesis no están probadas para {√p_k}. Esto choca con AGENTS §2.4.
   - **Mejora:** "Under a second-order stationarity hypothesis (H), we prove…" en el resumen. Añadir además una frase sobre qué secuencias deterministas cumplen (H) de forma demostrada, por ejemplo Weyl {kα}.
5. **P3 y nomenclatura: la "involución de reflexión de Pierce" es el primer paso del algoritmo.** El Lemma `lem:pierce-reflect` dice que Pierce(1−x) = [1] + Pierce(x) si x < 1/2, y su recíproco. Se obtiene en una línea de b₁(1−x) = 1 y T(1−x) = x.
   - Venderlo como contribución ("complete canonical Pierce reflection involution", resumen e introducción, punto 2) resta credibilidad ante un árbitro.
   - Además el registro de nombres le pone apodo ("León duality / Nicolean traps", fila 8). Es folclore y roza la regla de originalidad de AGENTS §1.3.
   - **Mejora:** pasarlo a "Remark (elementary)" y quitarlo de la fila 8 de `docs/terminology.md` y del README.
6. **P8: una "caracterización" que es una reformulación.** Para p, q > b, g_b(pq) = (b^{pq} mod pq) − 2b, así que g_b(pq) = −b ⇔ b^{pq} ≡ b (mod pq). Es el test de Fermat reescrito.
   - Mi oráculo lo confirma en 20 710 semiprimos sin un solo fallo.
   - Es correcto, pero el texto lo presenta como un teorema que "characterizes base-b Fermat pseudoprimes".
   - **Mejora:** presentarlo como observación inmediata y dejar el peso en la taxonomía p ≤ b y en el criterio de Chernick, que sí aportan.
7. **README y registro de nomenclatura desfasados.**
   - P8 figura "In qa review (PR #169)".
   - P9 apunta a `paper9/sigmadelta-…`, una ruta que no existe; el registro de nombres (fila 7) apunta a `paper9/verify_paper9.py`, que tampoco existe.
   - **P10–P14 no aparecen** en la tabla de manuscritos.
   - `docs/terminology.md` sigue diciendo "Papers 1–9".
   - **Mejora:** regenerar la tabla desde un índice único, por ejemplo `papers/INDEX.yaml`, y comprobarla en la CI.
8. **Declaraciones de uso de IA heterogéneas y posiblemente incompletas.**
   - P1 dice "AI coding and writing assistants".
   - Los otros 12 dicen "Google Gemini (via Antigravity) for English language editing, LaTeX typesetting and software engineering".
   - Pero el propio repositorio documenta auditorías hechas con otro asistente (`docs/auditorias/`) y correcciones de contenido matemático derivadas de ellas: C_slip, pseudo-órbitas de P9, frases de P14.
   - Las revistas (Elsevier, Springer, AMS) piden que se declaren **todas** las herramientas y **todos** los usos sustantivos.
   - **Mejora:** una sola declaración uniforme y exacta que nombre cada herramienta y diga para qué se usó: redacción, código, búsqueda de errores, verificación. Mantener la responsabilidad del autor sobre el contenido.
9. **`site/` contiene errores de hecho y código que no funciona** (detalle en §5.2).
   - Dice "Python ≥ 3.10" (el paquete exige ≥ 3.11).
   - Dice "308/308 pruebas" (son 326).
   - Dice que 𝒞 diverge en float64 en el "término 7 (CF)". El README dice término 7 en Pierce y 16 en CF.
   - Los fragmentos de ejemplo importan `certify_cf`, `ceexp.residues`, `fermat_quotient` y `OppenheimScheme.luroth().expand`. **Ninguno existe.**
10. **Volumen frente a densidad.** Son 14 manuscritos fechados en dos o tres semanas, varios con 10–29 resultados numerados y resúmenes de más de 200 palabras cargados de fórmulas.
    - Un editor lo leerá como *salami slicing*. Que haya muchas solapas entre P4/P7/P8/P12 (operadores modulares) y P6/P9/P13 (cadenas de acarreo) lo empeora.
    - **Esta es la principal amenaza para el potencial real de toda la serie** (ver §6).
11. **`experimentos/` (3,9 MB) no está en `.gitignore`.** Basta un `git add .` para que entre en `qa`. Su README cita los hashes `f53b163` y `bbb26f7`, ya obsoletos.
12. **PDF versionados de forma desigual.** P1 y P2 tienen el PDF commiteado; los otros 11, no. Hoy coinciden con el `.tex` (31 y 21 páginas), pero quedarán desfasados en cuanto alguien edite sin recompilar.
    - **Mejora:** quitarlos del repo y publicarlos como artefactos de la release, o hacerlos reproducibles (`SOURCE_DATE_EPOCH`, `\pdftrailerid{}`) y comprobarlos en la CI.

---

## 2. Librería `ceexp` — **7,7 / 10**

| Categoría | Nota |
|---|---|
| Empaquetado | **8,0** |
| Rendimiento | **8,3** |
| Potencial | **7,5** |
| Documentación | **6,9** |

### 2.1 Empaquetado (8,0)

| Subcategoría | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| Build y metadatos | 9,0 | Nada grave. PEP 639, `py.typed`, classifiers, wheel y sdist pasan `twine`. El sdist ejecuta 295 tests sin el repo. | Para llegar a 10: probar la wheel en la CI en un entorno sin `src/` (`pip install dist/*.whl && python -m unittest`) y publicar con Trusted Publishing y attestations. |
| Versionado y CHANGELOG | 6,0 | Entra API pública (`zeta_interval`, `max_digits`) bajo una versión ya publicada; no hay "Unreleased". El classifier "Production/Stable" convive con `ceexp.experimental`. | Usar `1.8.0.dev0` en `qa`; añadir "## Unreleased" a cada PR; dejar claro en `docs/api.md` que `experimental` queda fuera de SemVer (ya está casi). |
| Dependencias y compatibilidad | 9,0 | El núcleo no tiene dependencias y gmpy2 degrada con paridad bit a bit (comprobado). | Añadir Python 3.14 a la matriz y un job con `gmpy2` en 3.11. |

### 2.2 Rendimiento (8,3), medido en esta máquina

| 𝒞, 10⁶ cifras | stdlib | gmpy2 | Términos certificados |
|---|---|---|---|
| Engel | 4,63 s | **0,36 s** (12,9×) | 2 136 |
| Fracción continua | 17,15 s | **2,25 s** (7,6×) | 969 344 |
| Lüroth | 6,58 s | **2,79 s** (2,4×) | 1 125 611 |

| Subcategoría | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| Núcleo certificado | 9,0 | Escala casi lineal en CF y Lüroth. | Publicar en `docs/benchmarks_and_guarantees.md` esta tabla con la máquina y los backends, y fijar un gate de regresión en la CI: fallar si algo va más de 1,5× por encima de la referencia. |
| Aceleración con gmpy2 | 9,0 | El README promete "up to 8×", pero Engel llega a 12,9× y Lüroth solo a 2,4×. | Corregir la cifra ("2–13× según el mapa"). Perfilar Lüroth: el 2,4× sugiere que domina el bucle Python y no la aritmética. Una implementación por bloques afines, como la de Engel, podría dar 5×. |
| `zeta_interval` y casos extremos | 7,0 | Ahora es correcto y rápido, pero `_estimate_neg_zeta_mag_digits` y `est_cancel` usan `math.log10` en float para el presupuesto. No compromete la certificación (solo decide si se rechaza), pero no está documentado. | Documentar que el presupuesto es heurístico o calcularlo con cotas enteras, como ya se hace con `_LOG10_2_NUM`. Añadir a `tests/test_zeta.py` límites de tiempo explícitos para s = −1001/2, d = 100 (< 5 s) y s = 2 + 10⁻⁵ (< 1 s). |

### 2.3 Potencial (7,5)

| Subcategoría | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| Usuarios reales | 7,0 | El caso de uso "¿cuántos términos puedo publicar con certeza?" es nítido y raro de encontrar en otras librerías. Pero no hay dependientes conocidos, ni descargas que lo demuestren, ni integración con SageMath, OEIS o FLINT. | Enviar a OEIS b-files certificados con `ceexp`, citando el certificado. Hacer un notebook con Sage. Proponer un `ceexp` *adapter* para `python-flint`/Arb (entrada `arb` → intervalo → términos). |
| Diferenciación frente a Arb, mpmath y FLINT | 7,5 | Arb ya da bolas certificadas y CF con control de error. El valor de `ceexp` está en los mapas de Engel/Pierce/Lüroth/Oppenheim y en los certificados JSON, y eso no se cuenta con suficiente claridad. | Escribir en el README una tabla "qué hace ceexp que Arb no hace", con un ejemplo reproducible por fila. |
| Extensibilidad | 8,0 | `interval_certifier`, `OppenheimScheme` y `certify_constant` son buenos puntos de extensión. | Documentar un tutorial "añade tu propio mapa en 30 líneas" con prueba de cilindros de intervalo. |

### 2.4 Documentación (6,9)

| Subcategoría | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| `docs/api.md` | 8,0 | Hay 86 etiquetas **Guarantee** y las entradas que revisé la llevan (bien). Faltan `max_digits` y la diferencia entre `decimal_zeta_interval` y `zeta_interval`. | Generar las firmas desde el código con `inspect.signature` y un test que compare. |
| README | 6,0 | Ver §1.7: P8 y P9 desfasados, P10–P14 ausentes, "up to 8×". | Tabla generada desde un índice; una frase por paper; quitar las referencias a PR. |
| Tutorial | 8,5 | Se ejecuta en la CI (bien). | Añadir una sección sobre `zeta_interval` y otra sobre certificados JSON con `verify_certificate` fuera de línea. |
| Sitio web (`site/`) | 5,0 | Ver §5.2. | Corregir las cifras, generar los fragmentos desde `docs/tutorial.md` (ejecutados en la CI) y quitar lo que todavía es hoja de ruta (Lean 4, Rust/WASM) de los titulares. |

**Para aplaudir.** Paridad bit a bit entre backends, `mypy --strict` limpio, 326 tests, certificados JSON verificables sin estado y una remediación de `zeta_interval` hecha en un solo ciclo y bien hecha. Muy pocos paquetes académicos de una sola persona tienen esta disciplina.

---

## 3. Resumen de notas de los papers

| # | Manuscrito | Calidad | Documentación | Pot. real | Pot. nicho | **Global** |
|---|---|---|---|---|---|---|
| P1 | Engel and Pierce expansions of concatenation-normal constants | 8,13 | 8,67 | 6,25 | 8,00 | **7,8** |
| P2 | Formal Laurent dichotomies, Lüroth perturbations, m-bonacci | 7,50 | 7,50 | 4,75 | 7,50 | **6,8** |
| P3 | Lüroth traps, Pierce reflection, Laurent duality, menu densities | 7,25 | 7,83 | 4,50 | 7,00 | **6,6** |
| P4 | Residues, Resonances, and 𝒫_b-adic Extinction | 6,88 | 7,17 | 5,00 | 7,00 | **6,5** |
| P5 | JOSS: `ceexp` | 8,38 | 8,50 | 7,50 | 7,75 | **8,0** |
| P6 | Prime-square-root rationalizations, multi-sequence chains | 7,00 | 7,83 | 4,50 | 6,75 | **6,5** |
| P7 | Inverse, higher-order, fractional, vectorial residue operators | 7,63 | 8,00 | 5,50 | 7,25 | **7,1** |
| P8 | Möbius–Teichmüller anti-sequences | 7,88 | 8,67 | 5,25 | 7,50 | **7,3** |
| P9 | Sigma–Delta duality, hyperuniformity, d-th root stars | 7,25 | 7,83 | 5,50 | 7,00 | **6,9** |
| P10 | Almost-prime expansions and LCM extinction | 7,50 | 8,67 | 4,25 | 7,00 | **6,9** |
| P11 | Multiplicative Fibonacci concatenations | 8,50 | 8,67 | 6,50 | 8,25 | **8,0** |
| P12 | Prime-power residue invariance, matrix Fermat quotients | 7,63 | 8,33 | 5,25 | 7,25 | **7,1** |
| P13 | Prime-gap root carry-locking | 8,25 | 8,67 | 6,25 | 7,75 | **7,7** |
| P14 | Polytope volumes, Borwein integrals, polygon locking | 7,13 | 8,50 | 5,00 | 6,75 | **6,8** |

**Subcategorías comunes** (la nota de cada categoría es su media):
- **Calidad.** C1 corrección y rigor · C2 novedad · C3 claridad y estructura · C4 higiene de afirmaciones.
- **Documentación.** D1 verificador y reproducibilidad · D2 README y artefactos · D3 bibliografía y contexto.
- **Potencial real.** R1 impacto fuera del nicho · R2 publicabilidad en una revista concreta.
- **Potencial de nicho.** N1 interés para especialistas · N2 preguntas abiertas y datos reutilizables (OEIS, tablas).

**Mejoras que valen para casi todos los papers** (no se repiten en cada ficha):
- **D1 → 10.** Ejecutar el verificador también desde la wheel instalada, no solo con `PYTHONPATH=src`. Guardar el hash de su salida canónica (JSON) en el README.
- **D2 → 10.** PDF reproducibles o fuera del repo (§1.12). Una sola declaración de IA uniforme (§1.8).
- **R2.** Elegir ya una revista concreta por paper y adaptarse a su formato y extensión. Las sugerencias están en cada ficha.
- **C3.** Resúmenes de ≤ 150 palabras con 2–3 resultados, no 8–10. Una lista de "Main results" con como mucho 4 teoremas. El resto, a secciones posteriores.

---

## 4. Fichas por paper

### P1 — Engel and Pierce expansions of concatenation-normal constants · **7,8**

| Sub | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| C1 | 9,0 | Mi oráculo independiente confirma la racha de Engel R = b−3 para b = 8…14 y log_b b₄ ≈ b − 5,8 (coherente con Θ(b^{b−6})). Los 2 136 términos de Engel desde 10⁶ cifras coinciden con mi ejecución. | Para 10: demostrar la constante implícita de Θ(b^{b−6}) (los datos dicen que b₄/b^{b−6} ≈ b^{0,2} y decrece), o enunciar el teorema con constantes explícitas. |
| C2 | 7,5 | Los teoremas de perturbación "iff" son genuinos. La clasificación en tres regímenes es una buena idea organizadora. El cálculo masivo es nuevo, pero de interés limitado por sí solo. | Destacar los teoremas de perturbación como contribución central y presentar la parte computacional como aplicación. |
| C3 | 7,5 | 31 páginas, 29 resultados y seis apéndices (residuo, aleatoriedad, bloques…): demasiados frentes. | Pasar "block-wise expansions", "prime-concatenation residue" y "randomness experiments" a un suplemento o a un artículo corto aparte. Objetivo: unas 20 páginas. |
| C4 | 8,5 | Hay etiquetas `[emp]` (5), pero 16 apariciones de "heuristic" mezcladas con resultados. | Añadir una tabla al principio que diga "probado / condicional / empírico" para cada resultado del resumen. |
| D1 | 9,5 | `reproduce_joss_table.py` y `make_numbers.py` generan las cifras. | — |
| D2 | 8,5 | El PDF commiteado puede quedar desfasado (§1.12). | Ver §3. |
| D3 | 8,0 | 21 referencias, correctas. Faltan trabajos recientes sobre expansiones de Engel y Pierce de constantes concretas. | Añadir 3–5 trabajos de 2015–2025 sobre Pierce y Engel métricos (por ejemplo, la línea de Fang, Wu y Shang sobre teoremas límite). Eso sitúa el paper en la conversación actual. |
| R1 | 5,5 | Interesa a quien hace expansiones y aritmética computacional; fuera de ahí, poco. | El ángulo "precision-failure benchmark" (float64 falla en el término 7) es el más transferible. Escribirlo como nota corta para la comunidad de análisis numérico. |
| R2 | 7,0 | Encaja en *Experimental Mathematics*, *Integers* o *J. Integer Sequences*. | Elegir *Experimental Mathematics* y recortar al formato. |
| N1 | 8,0 | Copeland–Erdős y Champernowne tienen público fijo. | — |
| N2 | 8,0 | Genera secuencias. | Enviar a OEIS Engel y Pierce de 𝒞 (si no están) y las rachas R = b−3 como secuencia indexada por b. |

**Para aplaudir:** que la intuición "Champernowne no es típico en Engel y Pierce" quede explicada por un teorema "iff", y no solo observada.

### P2 — Formal Laurent dichotomies, Lüroth perturbations, and m-bonacci remainder chains · **6,8**

| Sub | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| C1 | 8,5 | Los teoremas de dicotomía en ℚ((t)) son sólidos. Los umbrales efectivos B₀(k) están certificados. | Dar la cota B₀(k) como función explícita de k, no solo tabulada. |
| C2 | 7,0 | El marco de Laurent formal es la idea más reutilizable de toda la serie. La parte de m-bonacci es más rutinaria. | Escribir el marco de Laurent como método general, con un teorema para cualquier sucesión polinómica o recurrente, y ponerlo en primer plano. |
| C3 | 7,0 | El resumen arranca con "resolving the open questions of [LP26]": es autorreferencial, y el lector no sabe qué preguntas eran. | Enunciar las preguntas en una frase autónoma. |
| C4 | 7,5 | "confirmed on 1 125 611 certified digits of 𝒞" se lee como cifras decimales, pero son **términos de Lüroth** obtenidos de 10⁶ cifras. | Escribir "1 125 611 certified Lüroth digits (from 10⁶ decimal digits)" en el resumen. |
| D1 | 9,0 | Se verifica a través de los tests (`test_paper2_theorems.py`). | Dar a P2 un `verify_paper2.py` propio, como los demás, para que la CI lo recorra por el bucle común. |
| D2 | 7,5 | La carpeta no tiene `verify_*.py` (su README tiene 19 líneas); el PDF está commiteado (§1.12). | Ídem, y ver §3. |
| D3 | 6,0 | **Solo 10 referencias.** Faltan Jager y de Vroedt (original), Barrionuevo–Burton–Dajani–Kraaikamp (ya citado en la hoja de ruta) y trabajos sobre normalidad de Lüroth. | Llegar a 18–25 referencias que cubran la teoría ergódica de Lüroth. |
| R1 | 4,0 | Muy especializado. | Conectar con la normalidad de constantes de concatenación (Copeland–Erdős, Nakai–Shiokawa), que tiene más público. |
| R2 | 5,5 | Por sí solo, difícil en una revista general. | Fusionarlo con P3 y P10 (ver §6) para un artículo fuerte en *Acta Arithmetica* o *J. Number Theory*. |
| N1 | 7,5 | Interesa a quien trabaja con expansiones de Oppenheim. | — |
| N2 | 7,5 | Umbrales tabulados. | Enviar la secuencia de periodos L = lcm(1, …, D_m(m)) a OEIS. |

### P3 — Doubly-exponential Lüroth traps, Pierce reflection, Laurent duality, menu densities · **6,6**

| Sub | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| C1 | 8,5 | La variedad trampa y la semiconjugación con Chebyshev T_{2^k} están bien demostradas. | — |
| C2 | 6,5 | La trampa de Lüroth es original y bonita. La reflexión de Pierce es trivial (§1.5) y la prueba de Shallit es una reprueba. La Parte II (densidades de menús) es teoría de números elemental desconectada. | Quitar la reflexión de los resultados principales; poner Shallit en un apartado de contexto; **separar la Parte II** en una nota aparte o eliminarla. |
| C3 | 6,5 | 29 páginas con dos partes "conectadas solo por" dos fórmulas (lo dice el propio texto). | Paper de unas 15 páginas: la trampa, la obstrucción 2-ádica y la dualidad t ↦ −t. |
| C4 | 7,5 | Presentar como logro un lema trivial resta credibilidad al resto. | Ver C2. |
| D1 | 9,0 | `verify_paper3.py` se ejecuta en unos 5 s en los dos backends. | — |
| D2 | 8,0 | No hay README en `paper3/` (sí lo tienen P2 y `papers/*`). | Añadir un README con resultados, tiempos y hashes. |
| D3 | 6,5 | 10 referencias. | Añadir literatura sobre dinámica de Chebyshev y semiconjugaciones (por ejemplo, Milnor sobre mapas de Chebyshev) y trabajos recientes sobre Lüroth. |
| R1 | 3,5 | Muy específico. | La semiconjugación con duplicación de ángulo tiene un ángulo de sistemas dinámicos. Escribir el paper para ese público. |
| R2 | 5,5 | *Integers* o *Fibonacci Quarterly* tal como está. | Recortado y centrado en la trampa: *J. Number Theory* o *Monatshefte*. |
| N1 | 7,0 | — | — |
| N2 | 7,0 | — | Añadir a OEIS la familia m = 2^r + 1 de entrada directa con su trayectoria. |

### P4 — Residues, Resonances, and 𝒫_b-adic Extinction · **6,5**

| Sub | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| C1 | 7,5 | Las identidades de Fermat–CRT son correctas. La ley O(1/ln N) completa queda como **conjetura** y solo se prueba el régimen cubierto con K finito. | Probar la cota del complemento con un exponente explícito, o reducir el resumen a lo probado. |
| C2 | 6,5 | b^n mod n tiene literatura (A015910, Guy F10, Kurlberg–Pomerance). Lo nuevo es la normalización y el modo acumulativo. | Decir explícitamente qué no se sabía. Comparar con la distribución de ord_n(b) de Kurlberg–Pomerance. |
| C3 | 6,5 | Tres temas en el resumen (CRT, autocorrelación en lcm(1..n), extinción); 240 palabras. | Separar "extinción 𝒫_b-ádica" o fusionarla con P10, donde hay extinción de LCM. |
| C4 | 7,0 | 38 etiquetas `[emp]` y 15 menciones de conjetura: es el paper más empírico. Está bien etiquetado, pero el resumen mezcla lo probado con lo conjeturado. | En el resumen, una frase solo para lo conjetural. |
| D1 | 8,5 | Unos 30 s; pasa en los dos backends. | — |
| D2 | 7,5 | No hay README en la carpeta. | Añadir un README con los resultados, los tiempos y los hashes. |
| D3 | 5,5 | **Solo 9 referencias, la bibliografía más pobre de la serie.** | Añadir Kurlberg–Pomerance (más trabajos), Shparlinski sobre b^n mod n, Luca y la literatura sobre pseudoprimos. Objetivo: 20 o más. |
| R1 | 4,5 | — | La conexión con generadores pseudoaleatorios (desarrollada en P7) sería el ángulo aplicado. |
| R2 | 5,5 | — | Fusionarlo con P7, P8 y P12 (§6). |
| N1 | 7,0 | — | — |
| N2 | 7,0 | Buen banco de conjeturas. | Formularlas en una sección "Open problems" numerada y citable. |

### P5 — JOSS: `ceexp` · **8,0**

| Sub | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| C1 | 9,0 | Las cifras de `paper.md` coinciden con mi ejecución (2 136 términos de Engel). | — |
| C2 | 7,5 | JOSS exige "substantial scholarly effort", y lo hay. La diferencia con Arb y mpmath está poco argumentada. | Añadir un párrafo "State of the field" con la comparación concreta (Arb/FLINT, mpmath, SageMath). JOSS lo exige. |
| C3 | 8,5 | Menos de 1000 palabras. | — |
| C4 | 8,5 | "300+ CI tests" (hay 326) y "92% coverage" no se comprobaron en esta auditoría. | Generar esas cifras automáticamente desde la CI. |
| D1 | 9,5 | `reproduce_joss_table.py --verify` pasa en los dos backends. | — |
| D2 | 8,0 | La versión del paper (1.7.0) ya no es el código de `qa`. | Congelar el paper en el tag que se envíe y no tocarlo más. |
| D3 | 8,0 | — | Citar Arb (Johansson 2017) y python-flint. |
| R1 | 7,0 | Es la pieza con más impacto real de todo el proyecto. | Añadir 2 o 3 casos de uso de terceros (OEIS, metrología CODATA ya está). |
| R2 | 8,0 | Listo para JOSS. Revisar los requisitos de historial y de uso de IA vigentes en JOSS. | **Enviarlo cuanto antes**: un DOI de JOSS da credibilidad a los 13 papers. |
| N1 | 8,0 | — | — |
| N2 | 7,5 | — | — |

### P6 — Prime-square-root rationalizations, Richaud–Degert collapse, multi-sequence chains · **6,5**

| Sub | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| C1 | 8,0 | Las leyes cerradas (a₄…a₉) en clases módulo 3 y 24 están verificadas. | — |
| C2 | 6,5 | La clasificación de unidades cuadráticas en cinco mapas completa la de Shallit, aunque de forma incremental. La Parte II (Model A/B) se solapa con P9 y P13. | Mover la Parte II a P9 y P13 (§6). |
| C3 | 6,0 | Son 24 páginas con **dos papers en uno**. | P6 = Parte I sola, unas 14 páginas. |
| C4 | 7,5 | 17 "heuristic" y 18 `[emp]`, bien separados. | — |
| D1 | 9,0 | 70,8 s en stdlib, el verificador más lento. | Paralelizar o cachear para quedar por debajo de 30 s en stdlib. |
| D2 | 8,0 | — | Añadir un README en la carpeta. |
| D3 | 6,5 | 12 referencias. | Añadir literatura sobre Richaud–Degert y sobre fracciones continuas de √D. |
| R1 | 4,0 | — | — |
| R2 | 5,0 | — | Parte I sola: *Fibonacci Quarterly* o *Integers*. |
| N1 | 6,5 | — | — |
| N2 | 7,0 | — | — |

### P7 — Inverse, higher-order, fractional, and vectorial modular residue operators · **7,1**

| Sub | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| C1 | 8,5 | Los valores exactos 33/64 y 4375/8748 y el criterio CRT gcd ∈ {1, 2} son correctos (auditorías previas). Las tasas de Chebotarev bajo GRH están bien etiquetadas. | — |
| C2 | 7,0 | El ángulo de Kummer y 𝔽₂-rango es la parte más interesante. Los demás operadores son variaciones del mismo esquema. | Centrar el paper en la ley de esquinas 𝔽₂ y la geometría de Kummer. |
| C3 | 7,0 | Resumen de 240 palabras con 4 bloques. | Ver §3. |
| C4 | 8,0 | Buena separación entre lo incondicional, lo que depende de GRH y Siegel–Walfisz. | — |
| D1 | 9,0 | — | — |
| D2 | 7,5 | Sin README en la carpeta. | Añadirlo. |
| D3 | 7,5 | 14 referencias, con Damgård y Friedlander–Pomerance–Shparlinski. | Añadir Kummer theory (Lenstra, Moree sobre Artin). |
| R1 | 5,0 | La conexión con PRNG existe, pero es superficial. | Hacer un experimento concreto: un PRNG de Legendre que filtra 2^δ bits por déficit de rango, con un ataque reproducible. |
| R2 | 6,0 | — | Fusionado (§6), *J. Number Theory*. |
| N1 | 7,0 | — | — |
| N2 | 7,5 | — | — |

### P8 — Möbius–Teichmüller anti-sequences · **7,3**

| Sub | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| C1 | 9,0 | **Oráculo independiente:** g_b(p^r) = d_{r−1}p^{r−1} en 689/689 casos (p ≤ 23, b < 30). Equivalencia con pseudoprimos de Fermat en 20 710/20 710 casos. Los recuentos de Carmichael de 3 primos (7, 12, 23, …, 1000 hasta 10¹²) coinciden con la tabla publicada de Pinch. | — |
| C2 | 6,5 | La extracción de dígitos de Teichmüller es bonita, pero es una observación elemental: f(p^r) − f(p^{r−1}) es la diferencia de dos truncaciones de ω_p(b). La equivalencia con pseudoprimos es una reformulación (§1.6). Lo nuevo de verdad son el criterio de Chernick con residuo cúbico y la irracionalidad de Θ_{b,p}. | Presentar como teorema principal el criterio de Chernick y Θ_{b,p}, y como lemas la extracción y la equivalencia. |
| C3 | 8,0 | Claro y bien estructurado (18 páginas). | — |
| C4 | 8,0 | La ley de Dirichlet–Cesàro está correctamente marcada como condicional. | Ver C2: no llamar "characterization" a la reformulación. |
| D1 | 9,5 | 360 certificados canónicos y enumeración exhaustiva hasta 10¹² en unos 3 s. | — |
| D2 | 8,0 | El README cita un SHA-256 del PDF que no es reproducible (señalado en la v7). | Ver §3. |
| D3 | 8,5 | 23 referencias. | — |
| R1 | 4,5 | — | — |
| R2 | 6,0 | *Integers*, *J. Integer Sequences* o *Fibonacci Quarterly*. | Fusionado (§6), una revista de mayor nivel. |
| N1 | 7,0 | — | — |
| N2 | 8,0 | — | Enviar a OEIS g_2(n) y los números de Chernick con g = +2. |

### P9 — Sigma–Delta duality, Class-I hyperuniformity, d-th root stars · **6,9**

| Sub | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| C1 | 8,0 | La dualidad retrospectiva y el espectro S_e(ω) son correctos. Las cadenas ya son exactas. Las escalas Θ(N^{(d±1)/2d}) son heurísticas (bien dicho en el texto). | Probar al menos una de las dos escalas (la de d par parece tratable con Euler–Maclaurin). |
| C2 | 7,0 | La vista Σ-Δ es original. El criterio de Korselt para estrellas C_{2(d+1)} es lo más llamativo. | Ponerlo en primer plano. |
| C3 | 7,5 | Dos partes poco relacionadas (Σ-Δ y estrellas d-ésimas). | Separarlas, o unir la Parte I con P13 y la Parte II quedarse como P9. |
| C4 | 6,5 | **El resumen dice "We prove" sin la hipótesis de segundo orden** (§1.4). El término "Class-I hyperuniform", de física estadística, se aplica a una secuencia 1D sin justificar la equivalencia de definiciones. | Corregir el resumen y añadir la definición de Torquato con una cita. |
| D1 | 9,5 | Cadenas exactas en punto fijo y manifiesto de datos. | — |
| D2 | 7,5 | El README tiene hashes de PDF no reproducibles. | Ver §3. |
| D3 | 6,5 | 11 referencias. Falta literatura de Σ-Δ (Gray, Daubechies–DeVore) e hiperuniformidad (Torquato 2018). | Añadirlas. |
| R1 | 5,5 | El puente con el procesamiento de señal es real. | Publicar en una revista de matemática aplicada o de física y no solo de teoría de números. |
| R2 | 5,5 | — | — |
| N1 | 7,0 | — | — |
| N2 | 7,0 | — | — |

### P10 — Universal mod-2^k expansions of k-almost primes and LCM extinction · **6,9**

| Sub | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| C1 | 9,0 | **Oráculo independiente:** B* = 544 477 confirmado (a₆ = 2b+1050 en 544 473 y 2b+1049 en 544 477 y 544 481). La prueba con desplazamiento de Taylor es rigurosa. | — |
| C2 | 7,0 | El prefijo universal (a₁…a₄) es inmediato (son los cuatro primeros k-casi primos). Lo valioso es la cascada y el valle de Landau. | No llamar "Universal Prefix Theorem" a una observación inmediata. |
| C3 | 7,0 | Umbrales con más de 24 cifras en el resumen. | Dejar en el resumen solo B* y el fenómeno; los demás, a la tabla. |
| C4 | 7,0 | **Omite la clase b ≡ 1 (mod 4)** en el resumen y en el resumen de resultados (§1.3). | Corregirlo. |
| D1 | 9,5 | 3,8 s; certificados JSON. | — |
| D2 | 8,5 | El README decía 21 páginas (son 24); ya corregido. | — |
| D3 | 8,0 | 21 referencias. | — |
| R1 | 3,5 | Umbrales concretos: interés muy local. | — |
| R2 | 5,0 | — | Fusionar con P2 y P3 (§6). |
| N1 | 6,5 | — | — |
| N2 | 7,5 | — | Enviar a OEIS la secuencia de umbrales B_j. |

### P11 — Transcendence, irrationality measures, and giant partial quotients of multiplicative Fibonacci concatenations · **8,0** (el mejor junto con JOSS)

| Sub | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| C1 | 9,0 | El uso de Ridout para la trascendencia y la cota μ ≥ 3/(√5·c_D) > 2 son correctos y estándar. El recuento de cocientes parciales mayores que 10⁴ (K = 20) está verificado. | — |
| C2 | 8,5 | Es el paper más original y el más cercano a la teoría de números "de corriente principal" (aproximación diofántica). | Calcular la medida de irracionalidad exacta, no solo la cota inferior, al menos en el régimen más simple. |
| C3 | 8,0 | — | Un diagrama de los cinco regímenes. |
| C4 | 8,5 | — | — |
| D1 | 9,5 | — | — |
| D2 | 8,5 | — | — |
| D3 | 8,0 | 19 referencias. | Añadir Bugeaud, *Distribution modulo one and Diophantine approximation*, y trabajos sobre trascendencia de números de Champernowne generalizados (Mahler y Nishioka). |
| R1 | 6,0 | — | — |
| R2 | 7,0 | *Acta Arithmetica*, *J. Number Theory* o *Mathematika*. | **Es el primero que enviaría a una revista generalista de teoría de números.** |
| N1 | 8,5 | — | — |
| N2 | 8,0 | — | — |

**Para aplaudir:** la clasificación exhaustiva de los regímenes con trascendencia de Roth y el recuento exacto de cada cociente parcial gigante. Es un paper que un especialista en aproximación diofántica leería con interés.

### P12 — Prime-power residue invariance, Vandermonde conservation, matrix Fermat quotients · **7,1**

| Sub | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| C1 | 9,0 | **Oráculo independiente:** 0 violaciones de b^{p^{kr}} ≡ b^{p^r} (mod p^{r+1}) para p ≤ 11, b ∈ [−12, 30), r, k ≤ 3. El contraejemplo mínimo 392 está confirmado para b ∈ {2, 3, 5, 10}. | — |
| C2 | 6,0 | La primera parte es esencialmente clásica: la estabilización p-ádica de b^{p^r} y LTE. Lo nuevo es el colapso unidimensional del cociente de Fermat matricial y su relación con Lucas–Wieferich y Wall–Sun–Sun. | Presentar el colapso matricial como resultado principal y las secciones 2–3 como preliminares con citas (LTE, Teichmüller). |
| C3 | 7,5 | — | — |
| C4 | 8,0 | — | Decir explícitamente "classical; we include a proof for completeness" en la invariancia en potencias de primos. |
| D1 | 9,0 | El assert de tiempos está corregido. | — |
| D2 | 8,0 | — | — |
| D3 | 8,0 | 20 referencias. | — |
| R1 | 4,5 | — | — |
| R2 | 6,0 | — | Fusionado (§6). |
| N1 | 7,0 | — | — |
| N2 | 7,5 | Pendiente desde la v7: comprobar en OEIS la búsqueda de S = {n : λ(n) ∣ n(n−1)}. | Hacerla y enviar las secuencias. |

### P13 — Carry phase-locking in consecutive prime-product root chains · **7,7**

| Sub | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| C1 | 9,0 | **Oráculo independiente:** Z(N) = ⌈Σε_k⌉ = 15 para N = 17 000, con aritmética decimal de 60 cifras. (1−δ_□)/2 = 0,269930 y C_slip = 0,279015 corregidos. La irracionalidad vía Besicovitch es impecable. | — |
| C2 | 7,5 | Z(N) como observable de W₂(N) que no necesita conocer los huecos es una idea elegante. Pero es equivalente a Σg²/(8p), que ya está estudiado (Selberg, Heath-Brown). | Decir qué ofrece Z(N) que no ofrezca D₂(x): por ejemplo, que es calculable sin factorizar y con aritmética entera. |
| C3 | 8,0 | — | — |
| C4 | 8,5 | Lo condicional (RH, Cramér) está bien separado. | — |
| D1 | 9,5 | — | — |
| D2 | 8,5 | — | — |
| D3 | 8,0 | — | — |
| R1 | 5,5 | Los huecos entre primos tienen mucho público. | Hacer el cálculo de Z(10⁹) y Z(10¹⁰) (la v7 llegó a 10⁸) y medir la convergencia hacia 1/8. Ese dato interesaría fuera del nicho. |
| R2 | 7,0 | *Experimental Mathematics* o *Integers*. | — |
| N1 | 8,0 | — | — |
| N2 | 7,5 | — | Enviar Z(10^k) a OEIS. |

### P14 — Polytope volumes, arithmetic Borwein integrals, geometric anti-randomness, polygon locking · **6,8**

| Sub | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| C1 | 8,5 | Comprobado: el volumen del demihipercubo es 1 − 2^{s−1}/s!. Para los números potentes, Σ_{n>1} 1/n = ζ(2)ζ(3)/ζ(6) − 1 = 0,943596 < 1, de donde se sigue la no ruptura "eterna", con la misma lógica que en Borwein. | — |
| C2 | 6,5 | La ruptura de Borwein para familias aritméticas es una aplicación directa del criterio Σ 1/n < 1. Los politopos de corte sí son una conexión nueva. | Destacar los politopos de corte y presentar Borwein como corolario. |
| C3 | 6,0 | **Cuatro temas sin hilo común** (politopos, Borwein, antialeatoriedad, bloqueo poligonal). Es el paper menos cohesionado. | Separarlo: (a) politopos de corte; (b) Borwein aritmético como nota corta; (c) antialeatoriedad y bloqueo, a P13 o P9. |
| C4 | 7,5 | Las dos frases inexactas de la v7 están corregidas. | — |
| D1 | 9,0 | 15 s. | — |
| D2 | 8,5 | Ya marca el PDF como artefacto no reproducible (la buena práctica). | — |
| D3 | 8,0 | 22 referencias. | — |
| R1 | 4,5 | — | Borwein tiene público divulgativo. Una nota en el *American Mathematical Monthly* sobre "Borwein integrals over arithmetic sets" sería muy viable. |
| R2 | 5,5 | Tal como está, ¿a qué revista? | Ver C3. |
| N1 | 6,5 | — | — |
| N2 | 7,0 | — | — |

---

## 5. Archivos sin seguimiento (pre-QA)

### 5.1 `experimentos/` · **6,0 / 10**

| Sub | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| Calidad científica | 6,0 | Hay mucha exploración (22 experimentos y una NIST SP 800-22 propia). La "Jerarquía de Complejidad 𝓛₀…𝓛₅" es una taxonomía empírica sin definición formal. `nist_suite.py` no está validado contra los vectores de prueba oficiales de NIST. | Validar `nist_suite.py` con los ejemplos de SP 800-22 rev1a (las secciones 2.x traen entradas y p-valores esperados). Definir cada nivel 𝓛_i con un criterio decidible. |
| Higiene | 5,0 | No está en `.gitignore` (§1.11). Cita hashes obsoletos. `exp14`/`exp15` ("RSA fuerza bruta", "caza de factores") pueden generar titulares exagerados si se publican. | Añadirlo a `.gitignore` o moverlo fuera del repo. Si un resultado de factorización es negativo, documentarlo como tal ("ningún operador acelera la factorización frente a Pollard rho"). |
| Potencial | 7,0 | Es la cantera de los papers 8–14. Es valioso. | Convertir cada hallazgo que se quiera conservar en un test o en un verificador; el resto, archivarlo. |

### 5.2 `site/` · **5,0 / 10**

| Sub | Nota | Qué falla | Cómo subirla |
|---|---|---|---|
| Exactitud | 3,5 | Ver §1.9. También: "Verificado para d impar < 200" (la auditoría v7 lo comprobó hasta d ≤ 30 001); "P10–P13: Umbral B* = 544,477, GL₂ y Stephens KS" mezcla papers. | Generar las cifras del sitio desde un JSON producido por la CI. |
| Código de ejemplo | 2,0 | Los dos fragmentos de código **fallan al importar**. | Copiarlos de `docs/tutorial.md`, que se ejecuta en la CI. |
| Diseño y claridad | 7,5 | Se ve cuidado. El widget en vivo es buena idea. | — |
| Riesgos | 6,0 | Hay botón de donaciones (Wompi) y aparecen tres "maintainers" externos (Rogedevs, Rogerlabs, Samoenterprises). La afiliación a la Javeriana aparece como "Matemático, investigador…". | Confirmar por escrito que esas entidades aceptan aparecer. Asegurarse de que la afiliación descrita es exacta, porque los papers la usan como `\address`. Separar con claridad lo hecho (v1.7.0) de la hoja de ruta (Lean 4, Rust/WASM). |

### 5.3 `docs/roadmap_applications.md` · **7,0 / 10**

Es un buen plan. Lo mejor es la idea de usar `ceexp` como generador de casos frontera certificados para ML e ingeniería numérica: es su aplicación más transferible.
- **Falla:** está desfasado. Habla de "Ramas reservadas para el Paper 3", que ya existe, y de "Proposición 5 en b ≥ 222".
- **Mejora:** actualizarlo al estado P1–P14 y fijar un único experimento bandera con fecha y criterio de éxito medible.

---

## 6. Recomendación estratégica (la que más sube el potencial real)

Hoy hay 14 manuscritos con notas globales entre 6,5 y 8,0. **Consolidados, habría 5–6 papers por encima de 8 de potencial real.** Esta es mi propuesta:

| Paper consolidado | Fuentes | Revista objetivo |
|---|---|---|
| A. Software | JOSS (P5) | JOSS: **enviar ya** |
| B. Expansiones de constantes de concatenación | P1 (núcleo) | *Experimental Mathematics* |
| C. Laurent formal y umbrales | P2, P3 (trampa) y P10 | *J. Number Theory* o *Acta Arith.* |
| D. Operadores de residuo modular | P4, P7, P8 y P12 (Kummer/𝔽₂, Chernick, Fermat matricial) | *J. Number Theory* o *Int. J. Number Theory* |
| E. Cadenas de acarreo de raíces | P6 (Parte II), P9 (Parte I) y P13 | *Experimental Mathematics* o *Ramanujan J.* |
| F. Trascendencia | P11 | *Acta Arithmetica* o *Mathematika* |
| (Notas cortas) | Estrellas d-ésimas (P9, Parte II); Borwein aritmético (P14) | *Amer. Math. Monthly*, *Integers* |

**Orden de envío sugerido:** JOSS, P11, P13 y P1. Esos cuatro ya pasan el listón de un árbitro, con las correcciones de esta auditoría.

---

## 7. Lista de acciones antes de `qa → main`

**Bloqueantes de release** (librería):
- [ ] `__version__ = "1.8.0.dev0"` y "## Unreleased" en el CHANGELOG con `zeta_interval` y `max_digits`.
- [ ] `docs/api.md`: firmas de zeta con `max_digits`.
- [ ] README: tabla de P1–P14 con rutas correctas; quitar "PR #169" y "paper9/…"; poner "2–13×" en lugar de "up to 8×".
- [ ] `docs/terminology.md`: ruta de la fila 7; "Papers 1–14"; quitar la reflexión de Pierce de la fila 8.
- [ ] `.gitignore`: `experimentos/` y `site/` hasta que se decida si se versionan.
- [ ] Proteger `qa` (ajuste de GitHub; no lo he tocado).

**Antes de enviar papers:**
- [ ] P10: añadir "b ≡ 1 (mod 4)" y "b ≡ 2 (mod 4)" en el resumen y en el resumen de resultados.
- [ ] P9: añadir la hipótesis de segundo orden en el resumen.
- [ ] P3: rebajar la reflexión de Pierce a "Remark".
- [ ] P8: presentar g_b(pq) = −b como reformulación.
- [ ] P2: precisar "Lüroth digits".
- [ ] Una declaración de IA uniforme y completa en los 13 manuscritos.
- [ ] Bibliografía: P2, P3 y P4 con al menos 18 referencias cada uno.
