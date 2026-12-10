# Auditoría P8–P14 (PRs abiertos hacia qa) — resumen ejecutivo, versión 2

**Fecha:** 2026-12-07.

**Qué cambia en la versión 2.** Incorpora la verificación cruzada del equipo. Cada punto de su respuesta lo comprobé contra los mismos commits; los PRs no se han movido desde la auditoría (heads `0046c8b`, `2299c02`, `4e3549e`, `c29bcd2`, `efc9ec3`, `76cb5b3`, `56c526a`).
- Las falsas alarmas mías quedan retiradas.
- Las notas se recalcularon.
- Los hallazgos extra del equipo están verificados e integrados.

El detalle por paper (4 secciones, con por qué, cómo y nota esperada en cada categoría) está en `P08_…md` a `P14_…md`.

---

## Correcciones a mi auditoría (falsas alarmas reconocidas)

| Paper | Lo que dije | Realidad (verificada en el tex o el verifier) |
|---|---|---|
| P8 | Ley (6) presentada como exacta | thm:dirichlet-theta(2), tex:537–540, ya dice "Conditional Cesàro limit". Sólo hay que ajustar una palabra del abstract |
| P8 | LTE para p = 2 y finitud de falsos positivos sin probar | Probadas en tex:199 (inducción) y tex:444 (CRT) |
| P8 | Ejemplo 14.302% → 16.034% al crecer X | Mal leído: es la mitad derecha de una tabla dual (varía b, con X = 50k fijo). El error de overshoot sí existe; ver P8, punto 3 |
| P9 | Teorema Σ∆ condicional sin decirlo | tex:134 explicita todas las hipótesis de segundo orden |
| P9 | Fórmula de M_d incompleta o ausente para d impar | eq:Md (tex:322–328) da 2R, R/2 y R. Sólo falta una línea en la prueba (tex:343) |
| P9 | Falta Torquato 2018 | `\bibitem{To18}` en tex:454 |
| P10 | 4×B023 podrían ser un bug | Benignos: captura por valor (`tv=t5`), r5 constante, llamada inmediata |
| P10 | Fase III heurística | Probada incondicionalmente (tex:734–737). Sólo los valores numéricos de tex:789–791 son asintóticos |
| P10 | Faltan Na82, RS62, Sh86 y Ga76 | Presentes. Siguen faltando Sathe–Selberg, Hanson 1972 y Dusart 2018 |
| P10 | "Escribe el desarrollo de 1/e_5 con c_0 ∈ (1048, 1049)" | El desarrollo ya está en tex:454 con c_0 = 1048 exacto. El error es la conclusión sobre a_6 |
| P11 | Patrón 27·a y PQ de n = 18 "en base 10" | Son de x_60(2,3) |
| P12 | Falta p ∤ QΔ en los teoremas GL2 | Está en tex:656 y tex:737 |
| P13 | Fuentes de 23/18, Peck, BG58 y Be40 | Todas presentes y correctas (HB79, Pe98 verificado en Crossref). Sólo falta `\bibitem` de Selberg 1943 |
| P14 | ρ1(c) = −ArcTV explicaría 11 de 12 filas | No es identidad general (contraejemplo X_{k+1} = 1 − X_k: −1 frente a −1/2). La coincidencia es empírica |

**Ajuste de método para próximas rondas:** toda afirmación de ausencia (cita, hipótesis, prueba) irá acompañada de la evidencia del grep y del número de línea.

## Hallazgos extra del equipo, verificados por mí

- **P10:** umbral nítido **B* = 544,477**. a_6 − 2b vale 1050 en b = 544,469 y 544,473, y 1049 en b = 544,477, 544,481 y 600,001. Coincide con la raíz de b² − 543958b − 282313074 = 0.
- **P8:**
  - **g_3(512,461) = +3**, con 512,461 = 31·61·271 Carmichael;
  - Chernick con k < 1000: g_2 > 0 exactamente en k ∈ {6, 100, 216, 370, 506, 930}, siempre +2;
  - f_b(pq) ≠ 1 para b < p < q, porque gcd(q, p−1) = 1.
- **P9:** **|Z_cyc| = √q si d+1 = 2q** (q primo impar) y **|Z_cyc| = 2 sin(π/2^a) si d+1 = 2^a**. Lo comprobé en 30 casos con d < 200, sin ceros.
- **P12:** la diferencia de p_KS se debe a la corrección de Stephens (1970) en verify:110 frente a mi cálculo exacto con SciPy. Ambos son válidos; falta declararlo en el tex.

---

## Estado (los PRs no se han movido desde la auditoría)

| Paper | PR → qa | Commit | Págs | Compila | Verifier | Ruff | Bloqueantes reales |
|---|---|---|---|---|---|---|---|
| P8 | #169 | 0046c8b | 15 | 0 warnings | PASS / PASS | 6 + formato | q = 24883 compuesto (tex:458 y verifier:737); frase de overshoot (tex:646); filtro p > b no declarado |
| P9 | #170 | 2299c02 | 9 | 0 warnings | PASS / PASS | 10 + formato | 4 valores ζ(−1/d) desincronizados; "≥" en tex:335; una línea en tex:343; `exp22b` |
| P10 | #186 | 4e3549e | 20 | 0 warnings | PASS / PASS | 7 + formato | x_5^*, x_6^* (y redondeo de x_4^*); a_6 = 2b+1049 para b ≥ 544,477 |
| P11 | #185 | c29bcd2 | 19 | 0 warnings | PASS / PASS | 4 + formato | 72 dígitos; etiquetas b = 12 y 90; N_0; régimen espejo |
| P12 | #184 | efc9ec3 | 18 | 0 warnings | PASS / PASS | 9 + formato | U_84 → U_82; declarar Stephens |
| P13 | #183 | 76cb5b3 | 18 | 0 warnings | PASS / PASS | 9 + formato | Besicovitch en el abstract; [Model] en tex:52, 681, 683; Selberg; convención 95,313 |
| P14 | #182 | 56c526a | 12 | 0 warnings | PASS / PASS | 7 + formato | Hipótesis hub; 4 constantes truncadas; tex:493; 5/12 condicional y 11/36 empírico; tabla anti-aleatoriedad fuera del verifier |

---

## Calificaciones (actual → esperada tras aplicar todo)

| Paper | Corr. | Rig. | Nov./Atr. | Rel. | Pres. | Repr. | **Global** |
|---|---|---|---|---|---|---|---|
| P8 | 8.0 → 9.5 | 8.5 → 9.5 | 8.0 → 9.0 | 7.0 → 8.0 | 8.0 → 9.0 | 8.5 → 9.5 | **8.0 → 9.1** |
| P9 | 7.0 → 9.5 | 7.5 → 9.5 | 8.5 → 9.0 | 7.5 → 8.0 | 8.0 → 9.0 | 6.5 → 9.5 | **7.5 → 9.1** |
| P10 | 7.5 → 9.5 | 8.0 → 9.5 | 8.5 → 9.0 | 7.5 → 8.0 | 7.5 → 8.5 | 8.5 → 9.5 | **7.9 → 9.0** |
| P11 | 8.5 → 9.5 | 8.0 → 9.5 | 9.0 → 9.5 | 8.0 → 8.5 | 8.0 → 9.0 | 9.0 → 9.5 | **8.4 → 9.3** |
| P12 | 9.0 → 9.8 | 9.0 → 9.5 | 8.0 → 8.5 | 8.0 → 8.5 | 8.0 → 9.0 | 9.0 → 9.5 | **8.5 → 9.1** |
| P13 | 9.0 → 9.8 | 8.5 → 9.5 | 8.5 → 9.0 | 8.0 → 8.5 | 8.5 → 9.0 | 9.0 → 9.5 | **8.6 → 9.2** |
| P14 | 6.5 → 9.5 | 7.0 → 9.0 | 7.5 → 8.5 | 7.5 → 8.5 | 7.5 → 9.0 | 6.5 → 9.5 | **7.1 → 9.0** |

---

## Readiness

- **Merge a qa, en este orden:**
  1. P13 y P12: menos de medio día cada uno.
  2. P11.
  3. P8 y P10: medio día cada uno.
  4. P9: un día.
  5. **P14 no se mergea** hasta cerrar sus bloqueantes.
- **main:** ninguno todavía. Candidatos a v1.8.0 tras qa y CI: P13, P12, P11.
- **arXiv:** mismo orden; todos en math.NT.
- **Revistas:**

  | Paper | Revista |
  |---|---|
  | P8 | *Research in Number Theory* (con el teorema Carmichael) |
  | P9 | *Experimental Mathematics* |
  | P10 | *Integers* o *J. Integer Sequences* |
  | P11 | *JTNB*, o *Acta Arithmetica* con la clasificación exhaustiva |
  | P12 | *Research in Number Theory* o *Integers* |
  | P13 | *Experimental Mathematics* o *Integers* |
  | P14 | *Experimental Mathematics* |

- **JOSS:** no aplica a los papers. Mover a ceexp las utilidades reutilizables: déficit exacto de Borwein, certificador de slips, iteradores Pierce/Engel/Lüroth con intervalos.
- **PR #191:** revisar si sigue vigente tras v1.7.0.

## Problemas transversales

1. **Layout:** `paper8/` y `paper9/` deben pasar a `papers/<slug>/`.
2. **README:** faltan en P10–P14.
3. **CI** (sólo Linux): añadir los 7 a `compile-papers` y `verify-research`.
4. **Ruff:** los 7 verifiers fallan `ruff check` y `ruff format`. En P10, silenciar los B023 benignos con `noqa` y un comentario.
5. **Bibliografía:**
   - [LP26] mezcla el DOI del software con el título de P1;
   - las autocitas no tienen identificador;
   - P14 debe citar P13.
6. **Toda cifra de tabla debe generarla el verifier y llevar assert.** La causa raíz de los errores de P9 (ζ desincronizados), P10 (x_k^*), P11, P12 y P14 es la misma: tablas tecleadas o copiadas a mano.
7. **Regla para "≈":** cada valor es un límite con cota rigurosa o una suma parcial con el corte escrito.
8. **Etiquetas** Teorema / Condicional / [Model] / Empírico en los enunciados, como en P13 (tex:112).

## Certificados, OEIS y datos a investigar

El detalle está en cada archivo. Lo más importante:
- **P8:** teorema g_2(pqr) ≤ 2 (igualdad sii los pares son psp base 2) más el corolario de Chernick. Pregunta abierta: ¿g_b ≤ b para b > 2?
- **P10:** B* = 544,477. El siguiente umbral de profundidad (a_7) queda abierto.
- **P9:** formas cerradas de |Z_cyc| (Gauss y 2 sin(π/2^a)) y el caso general por CRT.
- **P14:**
  - teorema de Weyl ρ1(c) → −2α(1−α);
  - límites i.i.d. exactos para {k²α};
  - identificación con CUT(G);
  - sesgo de Lemke Oliver–Soundararajan en (2/p_n);
  - forma cerrada de Achilles.
- **P11:** régimen espejo (b = 666) y patrón 27·a en x_60(2,3).
- **P12:** secuencia {n : λ(n) | n(n−1)}.
