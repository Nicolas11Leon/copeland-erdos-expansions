# Operación v9: subir las notas de la auditoría v8 (sin commits)

**Fecha:** 2026-12-09
**Dónde:** rama local `v9/elevar-95`, creada desde `qa` (6655622).

**Cómo está el árbol:**
- **Staged** (`git diff --cached`): tus tres ramas v8 aplicadas tal cual (`feat/v8-core-ci-tests`, `docs/v8-index-api-readme` y `papers/v8-rigor-ai-disclosure`).
- **Sin stage** (`git diff`, más los archivos nuevos): el trabajo de esta operación.
- No hay ningún commit: decides tú qué entra.

## 1. Qué se hizo

| Área | Cambio | Sube |
|---|---|---|
| 13 manuscritos | Resumen de ≤ 152 palabras; los resúmenes medían 184–290 | C3 |
| 13 manuscritos | "Main results" con como mucho 4 resultados y un párrafo "Further results" con el resto. Nada borrado: lo que sale del resumen se mueve. | C3 |
| 13 manuscritos | Tabla "Status of results": probado / condicional / cómputo certificado / [emp] con N | C4 |
| 13 manuscritos | Cada afirmación del resumen se contrastó con su teorema. Se corrigieron las sobreafirmaciones (lista en §3). | C1, C4 |
| P2, P3, P4 | Bibliografía de 10/11/17 a 22/21/19 referencias reales, todas con DOI y verificadas online con Crossref (`bibcheck --online`) | D3 |
| P1 | **Resultado matemático nuevo** (ver §2): forma cerrada exacta de b₄(C_b), constantes explícitas del Θ, corolario sobre η₃ y término exacto de salida de la racha de Engel | C1 |
| P1 | Tabla: el prefijo de Pierce falla para **todo** 3 ≤ b ≤ 7, no solo para b = 3, 5, 7 (comprobado de forma exacta) | C1 |
| P10 | Filas k = 4…8 de `tab:trough-anatomy`: "Proved" pasa a "Proved†" (asistida por ordenador), con nota en la leyenda | C4 |
| paper3/4/6/7 | README nuevos: qué verifica cada script, cómo ejecutarlo y tiempos medidos en stdlib y en gmpy2 | D2 |
| paper2 | `verify_paper2.py` propio (21 checks, ambos backends); la CI lo recoge sola | D1 |
| CI | `scripts/verify_from_wheel.sh` y job `verify-from-wheel`: instalan la wheel en un venv limpio y ejecutan los 12 verificadores sin `PYTHONPATH` | D1 |
| OEIS | Borradores en `docs/oeis/`: 4 grupos de secuencias nuevas; para Champernowne/Engel (A096166) y D_m(m) (A191690) solo se propone un comentario. **No se envió nada.** | N2 |

## 2. Resultado nuevo en P1 (verificado dos veces)

Para todo b ≥ 8:

  b₄(C_b) = ⌊ b^{b−3}(b+1)² / ((b−2)²(b³+2)) ⌋

La constante del Θ(b^{b−6}) es κ(b) = 1 + 6/b + 21/b² + …, que decrece hacia 1 desde κ(8) = 576/257; el cociente del dígito ya redondeado, b₄(C_b)/b^{b−6}, alcanza su máximo 143/64 en b = 8. Además, a_{b−1}(C_b) = ⌊(4b²+2b+7)/8⌋ para b ≥ 5; el paper solo decía "≥ b+1".

- **Prueba:** elemental y completa. La idea clave es que el bloque de dos dígitos es una serie geométrica exacta y el error es doblemente exponencial. La revisé línea a línea.
- **Primer oráculo (subagente):** b = 8…300, exacto.
- **Segundo oráculo (mío, independiente):** b = 8…22; Engel b = 5…22.
- **Identidades polinómicas:** comprobadas con `Fraction`.
- **Detalle:** `investigacion/P1_forma_cerrada_b4.md`.

## 3. Hallazgos: cosas que se pasaron por alto (ya corregidas en los resúmenes, salvo que se indique)

- **P1.** El resumen afirmaba b₄(CE_b) = Θ(b²) en general; solo está probado para b par ≥ 18. Ahora lo dice así.
  - Pendiente: extender a b impar usando las clases mod 6.
- **P2.**
  - "Error uniforme de Jager–de Vroedt" no corresponde a ningún teorema.
  - El "iff" depende de una hipótesis de crecimiento.
  - "b ≥ 81,245" era ambiguo: significa b ≡ 3 (mod 6) con b ≥ 81, y b ≡ 5 (mod 6) con b ≥ 245.
  - El χ² del Bloque 2 da p = 0,002, que pasa Bonferroni; no se menciona.
- **P3.** El **título, las keywords y el título de la Parte I siguen destacando la "Pierce reflection"**, que es un lema elemental. **Decisión tuya:** el título está ligado a las citas `LP26*`.
- **P4.** La parte (4) del lema `thm:3` es trivial: no usa (⋆). Lo que sostiene el ratchet son las partes 1–3.
- **P6.**
  - k-bonacci era una Remark heurística presentada como resultado.
  - Las autocorrelaciones de `lucas-boundary-locked` (2)–(3) y `bernoulli` están probadas solo bajo modelos aleatorios.
  - "Para todo C ≥ 667" (Cor. `uc-a8-a9`) se apoya en un chequeo hasta C ≤ 5000, sin calcular C₀(k,r).
  - La ley de Sylvester de `reflected(2)` es condicional.
- **P7.**
  - La varianza cerrada solo vale para m primo con d = m−1.
  - Los límites para x ≥ 3 dependen de la equidistribución de raíces de Frobenius ([emp], p ≤ 200 000).
  - 1699/20480 y similares son sumas exactas, no demostraciones simbólicas.
  - Las constantes c₁, c₂ de `effective-chebotarev` no son explícitas.
- **P8.** El censo de Wieferich mezcla verificación exacta con diagnósticos [emp]. La notación ω₂^{μ₂}(b) no está definida.
- **P9.** Se llamaba "acotadas" a las estrellas antipodales cuando escalan como Θ(N^{(d−1)/(2d)}). Solo Z_cyc = 0 es acotado.
- **P10.** "Desbordamiento continuo para n ≥ 7 454" solo está verificado hasta n ≤ 198 062; la reextinción en ≈ e^73 es heurística.
- **P11.** μ ≥ 3/(2c_D) es condicional a que δ_{n−1} = δ_n = 0 ocurra infinitas veces. Los conteos 66/43/994 son enumeraciones finitas.
- **P12.** La valuación exacta es v₀ + m·ω_p(b), no m·ω_p(b). La minimalidad de 392 es una verificación finita. La infinitud de la clase (iv) no está probada.
- **P13.**
  - "O(N^{-1/3})" era la densidad de cuadrados, no la tasa de acarreo.
  - El modelo "freeze-bridge" es probabilístico.
  - Se revisó la cita de Peck (Proc. LMS 76, 1998, x^{5/4+ε}): **es correcta**.
- **P14.** `thm:polygon` depende de valores certificados de D_poly; queda como "Proved given the certified values".
- **Infraestructura.**
  - El verificador de P3 reescribe `tables_generated.tex` en cada ejecución.
  - 4 verificadores (almost_primes, mult_fib, geom_borwein, root_carry_locking) imprimen salida distinta según el backend; para fijar un hash canónico hay que normalizarla.
  - Persiste lo de la versión dentro de los manifiestos (v8 §1).

## 4. P2 · B₀(k): lo que salió y lo que **no** metí (decisión tuya)

**Conclusión honesta:** B₀(k) **no puede** expresarse como función solo de k con la prueba actual, porque depende de datos aritméticos de los primos.

**Demostrado (detalle en `investigacion/P2_umbral_B0k.md`, con LaTeX listo):**
- una cota cerrada por rama;
- un corolario explícito en k bajo hipótesis uniformes;
- una proposición: para F racional, los órdenes están acotados a priori;
- un modelo exacto (concatenación de impares, Engel) cuyo umbral es **exactamente s_k + 1, con s_k la sucesión de Sylvester**. Es doblemente exponencial, y el b₀ del paper resulta óptimo salvo una constante (≈ 4,75). Elemental; puede ser conocido; revisar la constante 50.

**Calculado por primera vez:**
- B₀(5) ≈ 2,6·10¹⁰ (Pierce) y 2,4·10⁹ (Engel), **solo como cotas superiores**;
- [emp]: log B₀(k) ≍ 2^k.

No lo integré porque añade teoremas nuevos a P2 y cambia su alcance.

## 5. Ideas para investigaciones futuras (de los experimentos)

1. **Principio general de colas racionales (P1).** En concatenaciones de sucesiones polinómicas, la cola de cada bloque de dígitos es una función racional exacta de b con error doblemente exponencial. Convertiría todos los Θ de esa familia en fórmulas ⌊racional⌋, empezando por b₅(C_b).
2. **Umbrales doblemente exponenciales (P2).** Probar una cota inferior doblemente exponencial para 1/λ en CE_b. Los coeficientes son cocientes de primoriales, igual que en el modelo de Sylvester.
3. **P11.** Probar que δ_{n−1} = δ_n = 0 ocurre infinitas veces para casi todo par (log_b m₁, log_b m₂), vía equidistribución toral. Daría 3/(2c_D) como teorema métrico.
4. **P13.** Un resultado condicional a la correlación de pares de Montgomery, en lugar de Cramér–Gallagher.
5. **P9.** Equidistribución de {√n} en base b como camino hacia la hipótesis (H).
6. **P7.** Usar Duke–Friedlander–Iwaniec para quitar la hipótesis de equidistribución en x = 4.
7. **P4.** Atacar la conjetura O(1/ln N) con K creciente lento mediante Bombieri–Vinogradov.
8. **P3.** Trampas de Lüroth para T_n con n par no potencia de 2 (n = 6).
9. **P12.** Densidad e infinitud de {n : λ(n) | n(n−1)}.
10. **P10.** Cotas de Dusart para cerrar N_last^{(3)}(2) sin cómputo.
11. **P2.** Repetir la Lüroth-normalidad con 10⁷ dígitos para decidir si el Bloque 2 es fluctuación o efecto de la transición de 6 a 7 dígitos.

## 6. Gates (ejecutados tras todos los cambios)

| Gate | Resultado |
|---|---|
| ruff | limpio |
| mypy `--strict` | limpio |
| unittest | 324 OK en stdlib y 328 OK en gmpy2 |
| bibcheck | offline `--strict-no-id` y online: PASSED, 216 identificadores |
| verificadores + JOSS | 12 verificadores + 2 scripts JOSS: PASS en stdlib y en gmpy2 |
| desde la wheel | 12/12 PASS |
| latexmk | 13/13 con rc = 0, 0 Overfull, 0 undefined. P1 y P10 se recompilaron tras mis últimos cambios. |

## 7. Notas estimadas tras v9 (autoevaluación: pide una auditoría independiente)

| Categoría | Antes | Ahora (estimada) | Qué falta para 9,5 |
|---|---|---|---|
| Documentación (D1–D3) | 7,2–8,7 | **9,0–9,6** | Hash canónico de salida en cada README (normalizar backend) |
| Calidad C3 (claridad) y C4 (higiene) | 6,5–8,5 | **8,5–9,3** | Partir P1 y P3 en paper + suplemento (decisión tuya) |
| Calidad C1 (rigor) | 7,5–9,0 | P1 → **9,5**; resto +0,2–0,5 | Cerrar los "para todo C ≥ 667" / N_last con cotas teóricas |
| Calidad C2 (novedad) | 6,5–8,5 | sin cambio, salvo P1 (+0,3) | Teoremas nuevos (ideas de §5) |
| Potencial real (R1/R2) | 4,25–7,5 | **sin cambio** | Envío y aceptación; la consolidación de v8 §6 |
| Nicho N2 | 7–8,25 | +0,5 en P1–P3 si envías los borradores OEIS | Enviar a OEIS |

**Decisiones pendientes tuyas:**
1. Título y keywords de P3.
2. Integrar o no los resultados de §4 en P2.
3. Consolidación de los 14 papers (v8 §6).
4. Enviar los borradores OEIS.
5. Revisar el diff y commitear.
