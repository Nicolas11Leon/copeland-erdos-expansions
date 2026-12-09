# Auditoría P8–P14 — versión 5 (re-auditoría de los heads nuevos)

**Fecha:** 2026-12-08.

**Alcance.** Los 7 PRs abiertos hacia qa. qa sigue en `94c1bbe` y no se ha mergeado nada desde la v4. Cuatro PRs tienen un commit nuevo que responde a la v4; P8, P9 y P13 no cambiaron. Los heads los comprobé con `gh pr view` justo antes de cerrar este informe.

| Paper | PR | Head v4 → v5 |
|---|---|---|
| P8 | #169 | `353e699` (sin cambios) |
| P9 | #170 | `188b1ed` (sin cambios) |
| P10 | #186 | `43adeb9` → `38d772b` |
| P11 | #185 | `479509f` → `168bb71` |
| P12 | #184 | `3ad7019` → `4a51a3d` |
| P13 | #183 | `da964c9` (sin cambios) |
| P14 | #182 | `73c9e58` → `b2428eb` |

El detalle por paper está en `P08_v5.md` a `P14_v5.md`. Cada uno tiene:
- una sección 0 con el estado de cada punto de la v4 y su evidencia;
- las 4 secciones habituales, con el por qué, el cómo y la nota esperada de cada categoría.

Los tres papers sin cambios conservan sus notas y pendientes. Los volví a ejecutar sobre el mismo head para confirmar que nada externo los rompió.

---

## Método

- Un worktree limpio por head.
- Cada script del paper se ejecutó con stdlib y con gmpy2. Ninguno deja archivos modificados.
- Compilación con latexmk.
- Ruff con las reglas de la CI (`--select E,F,W --ignore E501`) y con las reglas por defecto de ruff 0.17.6. Además, `ruff format --check`.
- Diff de cada commit nuevo frente al head v4, y comprobación de cada punto de la v4 con grep y número de línea.
- **Merge simulado** de los 7 heads sobre `94c1bbe` en cinco órdenes distintos.
- **Oráculos nuevos de esta ronda**, todos para P10, en `/tmp/claude-1000/s/259406231782/scratchpad/audit4/`. Ninguno reutiliza código del paper:

  | Oráculo | Resultado |
  |---|---|
  | `p10_a7_sympy.py`: prueba Taylor-shift de B\*\* rehecha con SymPy | Reproducida: coeficientes ≥ 0 en θ ∈ {0, 1}; fallo en 592 916 394 093 |
  | `p10_valid.py`: órdenes válidos de u_4 | M coeficientes exactos fijan u_4 hasta el orden M − 6; los 143 del paper son válidos |
  | `p10_ratio.py`: monotonía exacta de u_{4,m+1}/u_{4,m} | Estrictamente decreciente en los 142 cocientes |
  | `p10_zeros.py`, `p10_u143.py`: ceros de e_4, ajuste de polo y crecimiento de γ_j | Polo simple dominante en x_1 = 0.0814946225773562626; error del ajuste de 1.2·10^−48 en m = 143; log10 γ_j se duplica en cada paso |

---

## Resultado global

- **Todos los puntos obligatorios de la v4 están corregidos** en los cuatro papers que cambiaron, y verifiqué cada corrección con evidencia de línea.
  - P10: el remark falso.
  - P11: "largest" y el overfull.
  - P12: el README, el bibitem de OEIS y los dos pasos de la prueba.
  - P14: el abstract, el README, el hash y el recuento de certificados.
- **No hay errores nuevos en esta ronda.** El único aviso nuevo es un RUF059 de ruff en P10 (verify:906), una variable sin usar.
- **El resultado más importante: P10 incorporó el teorema de persistencia de la cascada lineal de Engel, y es correcto.**
  - Lo reproduje por tres vías independientes.
  - Le faltan dos hipótesis de enunciado en el lema (integralidad y versión truncada), que se arreglan con dos frases.
  - **La pregunta abierta que queda (persistencia a toda profundidad) está al alcance:** una cota de Cauchy con margen de 38 órdenes de magnitud bastaría. El esquema y los números están en P10_v5.md, sección 2, punto 3.
- **Comprobación negativa que dejo anotada.** Revisé las condiciones b > S_N de las representaciones truncadas de P10 (tex:441, 477, 479, 546 y 587). Son correctas, porque SE_b es una constante de concatenación y su cola es siempre un número 0.d_1 d_2 …₍b₎ en (0, 1).
- **P9 empeora en tiempo sin cambiar de código:** 8.65 / 8.24 s en esta ejecución, frente al "under 8 s" del texto. Ahora falla con ambos motores.
- **Merge:** igual que en la v4. El único conflicto es P11 ↔ P13 en `scripts/bibcheck_allowlist.json`.

---

## Correcciones a mi auditoría v4

Vuestro agente contrasta cada afirmación, así que dejo explícitas dos imprecisiones mías:

1. **P10, assert de a_4 = 3b − 11.** Lo pedí en la v4, pero ya existía en el head `43adeb9`: un bucle sobre 18 bases b ≡ 4 (mod 12), en verify:885–886 de la v4 (hoy verify:987–988). Retiro la recomendación.
2. **P12, redacción del README que propuse.** Escribí "primes ∪ prime powers ∪ Carmichael numbers ∪ …". El conjunto es el mismo, pero el tex define clases disjuntas y la (ii) es "proper prime powers" (tex:579). Conviene añadir "proper".

---

## Estado v5

| Paper | Págs | Compilación | Verifier (stdlib / gmpy2) | Ruff, reglas CI | Ruff 0.17.6 | Certificados | Bloqueantes |
|---|---|---|---|---|---|---|---|
| P8 | 16 | 0 undef, 0 overfull, 3 underfull | PASS / PASS (2.2 / 2.4 s) | OK | 3 RUF100 | 16/16 OK (sin cambios) | Ninguno |
| P9 | 11 | 1 underfull | PASS / PASS (8.65 / 8.24 s) | OK | 2 RUF100 | Sin cambios, OK | Ninguno |
| P10 | 22 | limpio | PASS / PASS (2.41 / 2.27 s) | OK | **1 RUF059 (nuevo)** | 28/28 OK; par B\*\* solo en el oráculo propio | Ninguno |
| P11 | 21 | **limpio** (overfull corregido) | PASS / PASS (1.1 / 1.2 s) | OK | OK | 15/15 OK | Ninguno; rebase del allowlist tras P13 |
| P12 | 20 | limpio | PASS / PASS (1.89 / 1.87 s) | OK | OK | — (manifiesto de tablas) | Ninguno |
| P13 | 19 | 2 underfull | PASS / PASS (3.22 / 3.37 s) | OK | 2 RUF100 | 10/10 OK | Ninguno |
| P14 | 14 | 3 underfull | PASS / PASS (12.7 / 13.4 s) | OK | OK | 16/16 OK + Borwein 4/4 | Ninguno |

Los RUF100 son el mismo desajuste de configuración de siempre (punto transversal 2). El RUF059 de P10 sí es código real: una variable desempaquetada que no se usa.

---

## Calificaciones (v4 → v5 → esperada tras aplicar todo)

| Paper | Corr. | Rig. | Nov./Atr. | Rel. | Pres. | Repr. | **Global** |
|---|---|---|---|---|---|---|---|
| P8 | 9.6 → 9.6 → 9.7 | 9.5 → 9.5 → 9.6 | 8.9 → 8.9 → 9.2 | 7.8 → 7.8 → 8.2 | 9.0 → 9.0 → 9.2 | 9.4 → 9.4 → 9.6 | **9.0 → 9.0 → 9.3** |
| P9 | 9.4 → 9.4 → 9.6 | 9.1 → 9.1 → 9.4 | 9.0 → 9.0 → 9.2 | 7.8 → 7.8 → 8.2 | 8.9 → 8.9 → 9.2 | 9.2 → 9.2 → 9.6 | **8.9 → 8.9 → 9.2** |
| P10 | 9.4 → 9.7 → 9.8 | 9.5 → 9.6 → 9.7 | 8.8 → 9.3 → 9.5 | 7.8 → 7.8 → 8.2 | 8.8 → 8.9 → 9.1 | 9.5 → 9.6 → 9.7 | **9.0 → 9.2 → 9.3** |
| P11 | 9.5 → 9.7 → 9.8 | 9.5 → 9.5 → 9.6 | 9.4 → 9.4 → 9.5 | 8.4 → 8.4 → 8.5 | 8.7 → 9.0 → 9.1 | 9.4 → 9.4 → 9.6 | **9.2 → 9.2 → 9.4** |
| P12 | 9.7 → 9.8 → 9.9 | 9.5 → 9.6 → 9.7 | 8.5 → 8.5 → 8.7 | 8.4 → 8.4 → 8.5 | 9.0 → 9.2 → 9.3 | 9.5 → 9.5 → 9.6 | **9.1 → 9.2 → 9.3** |
| P13 | 9.8 → 9.8 → 9.9 | 9.4 → 9.4 → 9.5 | 8.8 → 8.8 → 9.0 | 8.2 → 8.2 → 8.5 | 8.7 → 8.7 → 9.2 | 9.6 → 9.6 → 9.7 | **9.1 → 9.1 → 9.3** |
| P14 | 9.4 → 9.7 → 9.8 | 9.2 → 9.2 → 9.5 | 9.0 → 9.0 → 9.2 | 8.3 → 8.3 → 8.5 | 8.9 → 9.0 → 9.2 | 8.8 → 9.2 → 9.6 | **8.9 → 9.1 → 9.3** |

Global = media de las seis categorías, redondeada a una cifra decimal (mitad hacia arriba).

- **P11 mantiene el 9.2:** su media sube de 9.15 a 9.23 y ambas redondean igual. Sus pendientes (a_1212, cita a P12, CI y allowlist) están en las categorías que no se movieron.
- **El mayor salto es el de P10 en Novedad** (8.8 → 9.3), por el teorema de persistencia.

---

## Readiness y orden de merge a qa

Merge simulado sobre `94c1bbe` en cinco órdenes: **el único conflicto sigue siendo P11 ↔ P13** en `scripts/bibcheck_allowlist.json` (Ma37 frente a Se43, mismo hunk), en cualquier orden. Todo lo demás entra limpio.

1. **P13, P12, P8, P9, P10 y P14: listos ya.** Ninguno tiene bloqueantes. Sus pendientes son de pulido o de mejora y pueden ir después.
2. **P11:** después de P13, con rebase sobre qa conservando las dos entradas del allowlist.

- **arXiv:**
  - P14, tras arreglar `pow_int`, porque el texto dice "rigorous".
  - P10 puede salir ya, pero gana mucho si antes cierra la persistencia a toda profundidad (P10_v5.md, sección 2, punto 3).
- **Revistas:** sin cambios respecto a la v4.

---

## Problemas transversales

1. **CI.** P8–P14 siguen fuera: ci.yml:61 (ruff), 80–83 (verifiers) y 134–138 (compilación) llegan hasta paper7. Un bucle `for d in papers/*/` en los tres pasos lo resuelve para siempre. P14 tarda unos 13 s y P9 unos 8.5 s, así que conviene un `timeout` holgado.
2. **Reglas de ruff sin fuente única.** pyproject.toml sigue sin `[tool.ruff]`. Con sus reglas por defecto, ruff 0.17.6 activa RUF100 pero no E402. Por eso P8, P9 y P13 reciben en local avisos que contradicen a la CI.
   - **Solución:** `[tool.ruff.lint]` con `select = ["E", "F", "W"]` e `ignore = ["E501"]`, ruff fijado en la CI y `ruff check` sin `--select`.
   - Si además se quiere detectar casos como el RUF059 de P10, añadir `"RUF"` a la selección y quitar los `noqa` que sobren.
3. **Allowlist de bibcheck.** El conflicto P11 ↔ P13 se repetirá con cada paper nuevo. **Solución estructural:** un archivo por entrada (`scripts/bibcheck_allowlist.d/<clave>.json`) que el script fusione al cargar.
4. **Underfull por rutas largas** en P8 (tex:717), P9 (tex:372), P13 (tex:793) y P14 (3 párrafos). Mismo patrón: rutas o identificadores largos sin puntos de corte. `\usepackage{xurl}` en la plantilla común lo resuelve.
5. **Rutinas de ζ.** P13 y P14 tienen encierros rigurosos de ζ, pero los dos se validan solo contra sí mismos con otros parámetros:
   - P13, en verify:986–991;
   - P14, con `independent_reference`, en verify:1398–1409.

   **Propuesta:** un `zeta_interval(s, digits)` genérico en ceexp, en aritmética exacta, con tests contra π^{2k}|B_{2k}| y contra valores publicados de ζ(3) y ζ(3/2).
6. **Redondeo dirigido con `decimal`.** El `**` de CPython (libmpdec) no garantiza el redondeo dirigido: medí 47 violaciones en 60 000 potencias aleatorias. Afecta a P14 (`pow_int`, verify:253–279), aunque en su ejecución real no hubo ninguna. **Regla para todos los papers:** nada de `**` en cotas rigurosas; usar potencias enteras exactas con división correctamente redondeada, o multiplicación de intervalos.
7. **Textos derivados escritos a mano.** En dos rondas seguidas se desincronizaron del dato real: P12 (lista λ del README) y P14 (hash y "120-digit"). **Regla:** el verifier comprueba todo número o lista que aparezca en el README (hash del JSON, prefijos de secuencias). Son unas 5 líneas por paper.
8. **Abstracts** (`wc -w` del bloque `abstract`): P8 214, P9 224, P10 235, P11 231, P12 231, **P13 262** y P14 182. Solo P13 sigue por encima de 250.

---

## Certificados, OEIS y datos a investigar (lo más importante)

- **P10, persistencia a toda profundidad: a una cota de Cauchy de distancia.**
  - e_4(x) tiene en |x| < 0.17 solo los ceros x = 0 y x_1 = 0.0814946225773562626, con 1/x_1 = 12.27074828…; x_1 es simple y e_4'(x_1) = −0.2674.
  - El siguiente cero es x_2 = 0.17438. El ajuste de un solo polo reproduce u_{4,143} con error relativo 1.2·10^−48.
  - Con R = 0.15, la cota de Cauchy deja en m = 144 un margen de 10^38.
  - Faltan solo encierros por intervalos y una desigualdad. Con eso, la cascada lineal de Engel persiste a toda profundidad y el teorema deja de ser condicional.
- **P10, umbrales.** log10 γ_j ≥ 12.074·2^{j−6} − 0.301, una cota que sale del propio lema y es casi exacta. El patrón empírico es B_{j+1} ≈ γ_j + B_j. Conviene un remark para que "persistence through a_147" no se lea de más: a_147 exige b ≳ 10^{1.7·10^43}. Certificados pendientes: el par B\*\* (592 916 394 093 / 097) en el cruce ceexp y en el JSON.
- **P14:** columna de tasa de Lévy en `tab:hyperballs`. Es la que explica las longitudes CF, no la media de Khinchin; D_poly(□) es el contraejemplo dentro de la propia tabla.
- **P11:** a_1212 (62 dígitos) de x_60(2,3) sigue sin explicar. Su q_1211 tiene la firma 2^207·3^3·5^148 de las R_n.
- **P12:** S = {n : λ(n) | n(n−1)} y su clase (iv) no están en OEIS (búsqueda del 2026-12-08). Merecen dos envíos, con la descomposición frente a A124240.
- **P8:** rejilla de certificados Θ_{b,p}; con la complementariedad probada, basta certificar b < p/2.
- **P13:** figura de Z(N)/(log p_N)² frente a 1/8 y 1/16; δ_□ a 300 dígitos.
- **P9:** teorema Z_cyc ≠ 0 para todo d impar (vía CRT) y figura de Welch.
