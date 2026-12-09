# Auditoría P8–P14 — versión 6 (re-auditoría de los heads nuevos)

**Fecha:** 2026-12-09.

**Alcance.** Los 7 PRs abiertos hacia qa. qa sigue en `94c1bbe`. **Los siete tienen commits nuevos que responden a la v5.** Comprobé los heads con `gh pr view` justo antes de cerrar este informe.

| Paper | PR | Head v5 → v6 | Commits nuevos | Diff |
|---|---|---|---|---|
| P8 | #169 | `353e699` → `6e41f41` | 1 | 3 archivos, +1239/−15 |
| P9 | #170 | `188b1ed` → `fa83c45` | 2 | 4 archivos, +390/−20 |
| P10 | #186 | `38d772b` → `d8e047f` | 2 | 4 archivos, +1557/−15 |
| P11 | #185 | `168bb71` → `7cd2553` | 1 | 3 archivos, +288/−6 |
| P12 | #184 | `4a51a3d` → `2e88963` | 2 | 4 archivos, +379/−22 |
| P13 | #183 | `da964c9` → `99975c5` | 1 | 2 archivos, +82/−5 |
| P14 | #182 | `b2428eb` → `1fd542f` | 2 | 5 archivos, +290/−93 |

El detalle por paper está en `P08_v6.md` a `P14_v6.md`. Cada uno tiene:
- una sección 0 con el estado de cada punto de la v5 y su evidencia;
- las 4 secciones habituales, con el por qué, el cómo y la nota esperada de cada categoría.

---

## Método

- Un worktree limpio por head.
- Cada script del paper se ejecutó con stdlib y con gmpy2. Ninguno deja archivos modificados.
- Compilación con latexmk.
- Ruff con las reglas de la CI (`--select E,F,W --ignore E501`) y con las reglas por defecto de ruff 0.17.6. Además, `ruff format --check`.
- `scripts/bibcheck.py --offline --strict-no-id` **sobre cada paper**. Es nuevo en esta ronda; ver el punto transversal 2.
- Diff de cada head frente al de la v5, y comprobación de cada punto de la v5 con grep y número de línea.
- **Merge simulado** de los 7 heads sobre `94c1bbe` en 4 órdenes, y bibcheck sobre el árbol fusionado.
- Tiempos medidos en un portátil Intel i5-10300H.
- **Oráculos de esta ronda**, en `/tmp/claude-1000/s/259406231782/scratchpad/audit4/`. Ninguno reutiliza código del paper:

  | Paper | Oráculo | Resultado |
  |---|---|---|
  | P8 | `p8_grid_v6.py`: rejilla Θ_{b,p}, con ω_p(b) como límite de b^{p^k} | 180 certificados canónicos y 60 complementarios: 0 discrepancias |
  | P8 | `p8_census_v6.py` y recomputación del histograma de u_1 | Conteos, D_KS = 0.02615 y diagnósticos del censo: coinciden |
  | P9 | `p9_welch_v6.py`: Welch con entradas exactas | 40/40 puntos, R² y α idénticos |
  | P9 | `p9_zcyc_v6.py`: \|Z_cyc\| a 40 dígitos con período por fuerza bruta | 1000 valores de d impar ≤ 2001, 0 ceros, mínimo 2 sin(π/1024) en d = 1023 |
  | P9 | `p9_local_factors.py`: factorización CRT y forma 1 + kη de los factores locales | 1629 factores, 0 fallos (base de la prueba propuesta en P9) |
  | P10 | `p10_formula_check.py` (SymPy) y `p10_cauchy_v6.py` (exacto + mpmath) | Prueba de Cauchy reproducida. **Dos cotas mal escritas** y una justificación insuficiente |
  | P11 | `p11_wrap1m.py`, `p11_a1212.py`, `p11_mutable(_big).py` | Tabla de wrap 5/5, μ 15/15, a_1212 correcto pero no reducido |
  | P12 | `p12_classiv_1e6.py` | Conteos, figura y ajuste coinciden (1.81 % ≤ 1.9 %) |
  | P14 | `p14_powint_v6.py` (60 000 casos) y `p14_inside_v6.py` | 0 violaciones; 8/8 encierros contienen el valor verdadero |

  Reutilicé además `audit3/p8_theta.py` (16/16), `audit3/p10_certs.py` (36/36) y `audit3/p11_certs.py` (15/15).

---

## Resultado global

- **La respuesta a la v5 es muy completa.** De los puntos que pedí en la v5, la gran mayoría están hechos y los verifiqué con evidencia de línea. Destacan:
  - **P10:** el teorema de persistencia a toda profundidad es ahora incondicional (cota de Cauchy por intervalos). Mis números coinciden con los suyos.
  - **P11:** a_1212 explicado como mediante con signo.
  - **P9:** figura de Welch exactamente reproducible.
  - **P13:** anclas de ζ externas; P13, P8 y P14: 0 underfull.
- **El hallazgo positivo más importante de esta ronda es para P9: hay una prueba corta de Z_cyc^{(d)} ≠ 0 para todo d impar.**
  - Los factores locales impares valen q^{e−1}(1 + kη), con k = gcd(n, q−1) ≥ 2 y η un entero algebraico, así que no pueden anularse.
  - Con eso, thm:trichotomy(3) deja de ser condicional. El esquema, en P09_v6.md, sección 2, punto 1, está comprobado numéricamente en 1629 factores.
- **Errores nuevos.** Ninguno cambia un número publicado del paper, pero varios están en componentes "rigurosos" o son afirmaciones falsas del texto:
  1. **P10:** dos cotas superiores del encierro de e_4'(x_1) no lo son: N'(x) con −8x en vez de −28x (verify:975), y a la cola le falta el término 3n·r/(1−r)³ (verify:816–818). Además, la frase de integralidad (tex:554) cita una condición que no basta. Impacto numérico ≈ 10^−155 frente a un margen de 0.27, pero hay que corregirlo: son 5 líneas.
  2. **P11:** el criterio de certificación de la tabla de wrap ("margin > 2^50", caption tex:894 y assert en verify:1040) no certifica. Haría falta ≈ 2^695.5 ulps locales (≈ 2^−104.5 en valor absoluto). La tabla es correcta, porque el margen real es ≈ 2^−20.
  3. **P14:** el hash del CSV en README:37 es una copia del hash del PDF, y el assert del README solo cubre la fila del JSON.
  4. **P12:** la fecha de consulta del bibitem de OEIS (que propuse yo) rompió el `entry_sha256` del allowlist. La CI no lo ve (punto transversal 2).
  5. **P8:** el barrido de Carmichael para b > 2 incluye n con gcd(b, n) > 1. Para b = 7, el máximo −110 viene de n = 2821 = 7·13·31; restringido a coprimos es −144.
  6. **P13:** el párrafo nuevo (tex:589) afirma una aproximación a 1/8 "at rate O(1/log p_N)". Es condicional (Gallagher/Hardy–Littlewood) y heurística, y la tabla es plana en ≈ 0.10 entre N = 100 y 10^5.
  7. **P9:** el enunciado del teorema (tex:385) sigue diciendo d ≤ 999; el resto del texto dice 2001.
- **Problema transversal nuevo:** el job de bibcheck de la CI **no escanea `papers/`**, así que las bibliografías de P8–P14 nunca se han validado automáticamente (punto transversal 2).
- **Cifras de tiempo:** 6 de los 7 papers tienen al menos una cifra que no coincide con lo medido (punto transversal 4). Solo P9 es coherente.
- **Merge:** igual que en la v5. El único conflicto es P11 ↔ P13 en `scripts/bibcheck_allowlist.json`.

---

## Correcciones a mi auditoría v5

Vuestro agente contrasta cada afirmación, así que dejo explícitas cuatro cosas de la v5:

1. **P14, tiempos.** En la v5 medí 12.7 s y no señalé que README:20 dice "~4.3s", ni que README:17 dice "~1.5s" para `antirandom_table.py` (mide 2.8 s). Ya entonces eran incorrectos.
2. **P14, bibcheck.** El error de LP26h ya existía en el head de la v5 (`b2428eb`). No lo vi porque no pasé bibcheck sobre `papers/`.
3. **P12, fecha de OEIS.** La propuse sin advertir que el allowlist guarda un sha256 del bibitem completo. Al cambiar el bibitem, el hash quedó obsoleto.
4. **P14, columna de Lévy.** La propuse para explicar las longitudes CF. Calculada como (1/n)·ln q_n sobre todos los términos certificados es circular (n·tasa ≈ ½ ln(1/anchura) por construcción). Debí especificar que la tasa se estime sobre un prefijo; la corrección está en P14_v6.md, punto 5.

---

## Estado v6

| Paper | Págs | Compilación | Verifier (stdlib / gmpy2) | Ruff, reglas CI | Ruff 0.17.6 | Comprobaciones | Antes de qa |
|---|---|---|---|---|---|---|---|
| P8 | 17 | limpio | PASS / PASS (2.3 / 2.8 s) | OK | 3 RUF100 | 16/16 + 180 + 60 OK; censo e histograma OK | Nada |
| P9 | 11 | limpio | PASS / PASS (9.0 / 8.6 s) | OK | 2 RUF100 | Welch 40/40; Z_cyc 1000/1000 | 999 → 2001 en tex:385 (1 línea) |
| P10 | 23 | limpio | PASS / PASS (3.97 / 4.04 s) | OK | 3 avisos | 36/36; Cauchy reproducida | 2 cotas + frase de integralidad (5 líneas) |
| P11 | 22 | limpio | PASS / PASS (6.0 / 6.5 s) | OK | 1 PLR1730 | 15/15; wrap 5/5; μ 15/15 | Criterio de certificación (2 líneas); allowlist |
| P12 | 21 | limpio | PASS / PASS (6.80 / 6.71 s) | OK | OK | Conteos y figura OK | Hash de OEIS en el allowlist (1 línea) |
| P13 | 19 | limpio | PASS / PASS (3.61 / 4.47 s) | OK | 2 avisos | Anclas ζ OK; figura 11/11 | Allowlist (con P11) |
| P14 | 14 | limpio | PASS / PASS (27.4 / 28.3 s) | OK | OK | pow_int 0/60 000; 8/8 encierros | Hash del CSV en README:37 (1 línea) |

"Limpio" = 0 referencias indefinidas, 0 overfull y 0 underfull. Por primera vez, los 7 compilan sin ningún aviso de caja.

---

## Calificaciones (v5 → v6 → esperada tras aplicar todo)

| Paper | Corr. | Rig. | Nov./Atr. | Rel. | Pres. | Repr. | **Global** |
|---|---|---|---|---|---|---|---|
| P8 | 9.6 → 9.7 → 9.8 | 9.5 → 9.6 → 9.7 | 8.9 → 9.1 → 9.3 | 7.8 → 8.0 → 8.3 | 9.0 → 9.3 → 9.4 | 9.4 → 9.5 → 9.7 | **9.0 → 9.2 → 9.4** |
| P9 | 9.4 → 9.5 → 9.6 | 9.1 → 9.2 → 9.5 | 9.0 → 9.1 → 9.4 | 7.8 → 8.1 → 8.4 | 8.9 → 9.2 → 9.4 | 9.2 → 9.3 → 9.5 | **8.9 → 9.1 → 9.3** |
| P10 | 9.7 → 9.6 → 9.8 | 9.6 → 9.6 → 9.8 | 9.3 → 9.6 → 9.7 | 7.8 → 8.1 → 8.4 | 8.9 → 9.3 → 9.4 | 9.6 → 9.6 → 9.8 | **9.2 → 9.3 → 9.5** |
| P11 | 9.7 → 9.6 → 9.8 | 9.5 → 9.6 → 9.8 | 9.4 → 9.5 → 9.6 | 8.4 → 8.5 → 8.7 | 9.0 → 9.1 → 9.3 | 9.4 → 9.4 → 9.6 | **9.2 → 9.3 → 9.5** |
| P12 | 9.8 → 9.7 → 9.8 | 9.6 → 9.6 → 9.7 | 8.5 → 8.8 → 9.0 | 8.4 → 8.6 → 8.8 | 9.2 → 9.4 → 9.5 | 9.5 → 9.5 → 9.7 | **9.2 → 9.3 → 9.4** |
| P13 | 9.8 → 9.8 → 9.9 | 9.4 → 9.5 → 9.7 | 8.8 → 8.9 → 9.1 | 8.2 → 8.3 → 8.5 | 8.7 → 9.3 → 9.4 | 9.6 → 9.7 → 9.8 | **9.1 → 9.3 → 9.4** |
| P14 | 9.7 → 9.7 → 9.8 | 9.2 → 9.5 → 9.6 | 9.0 → 9.0 → 9.2 | 8.3 → 8.3 → 8.5 | 9.0 → 9.2 → 9.4 | 9.2 → 9.2 → 9.6 | **9.1 → 9.2 → 9.4** |

Global = media de las seis categorías, redondeada a una cifra decimal (mitad hacia arriba). Medias exactas de la v6: 9.20, 9.07, 9.30, 9.28, 9.27, 9.25 y 9.15.

- **Corrección baja una décima en P10, P11 y P12.** Cada uno introduce una afirmación nueva que no se sostiene tal como está escrita: las cotas de P10, el criterio 2^50 y "under 1 s" de P11, y "under 2 s" y el hash de OEIS de P12. Todo se arregla con pocas líneas.
- **Los mayores saltos:** Presentación de P13 (8.7 → 9.3) y Novedad de P10 (9.3 → 9.6).
- **La mayor nota esperada es la de P10 y P11 (9.5).** Para P9, el salto potencial más grande es la prueba de Z_cyc ≠ 0.

---

## Readiness y orden de merge a qa

**Merge simulado** sobre `94c1bbe` en 4 órdenes (ascendente, descendente y dos mezclados). **El único conflicto sigue siendo P11 ↔ P13** en `scripts/bibcheck_allowlist.json`: Ma37 frente a Se43, mismo hunk. La unión de las dos entradas lo resuelve.

Con los 7 fusionados, `bibcheck.py --offline` (el comando de la CI) pasa. Pero `bibcheck.py --offline papers/` da 3 errores (punto transversal 2).

Orden que propongo:
1. **P8 y P9** (con el "999" corregido): ya.
2. **P12**, con el hash de OEIS del allowlist actualizado en el mismo PR. **P14**, con el hash del CSV corregido.
3. **P13**, y después **P11** resolviendo el allowlist en su rama (unión de entradas) y con el criterio de certificación corregido.
4. **P10**, en cuanto lleguen las 5 líneas de las cotas y la frase de integralidad.

Si se arregla bibcheck para que escanee `papers/` (punto transversal 2), conviene que P12 entre antes que P11 y P13 antes que P14. Las autocitas LP26e y LP26h solo se resuelven cuando el paper citado ya está en la rama.

- **arXiv:**
  - P10 tras las 5 líneas;
  - P9 gana mucho si antes incorpora la prueba de Z_cyc ≠ 0;
  - P13 tras marcar la frase de tex:589 como condicional y heurística;
  - los demás, cuando se quiera.
- **Revistas:** sin cambios respecto a la v5, salvo P9: con la prueba, *Journal de Théorie des Nombres de Bordeaux* o *Experimental Mathematics*.

---

## Problemas transversales

1. **CI (sin cambios).** P8–P14 siguen fuera: ci.yml:61 (ruff) y 80–83 (verifiers) llegan hasta paper7, y el paso de compilación igual. `grep` de nombres de P8–P14 en ci.yml: 0 en los 7 heads.
   - Un bucle `for d in papers/*/` en los tres pasos lo resuelve.
   - Con P14 en 27 s y P9 en 9 s, conviene un `timeout` holgado, o arreglar antes el tiempo de P14 (P14_v6.md, punto 2).
2. **Nuevo: bibcheck no escanea `papers/`.**
   - **Causa:** `discover_files` (bibcheck.py:677–684) recorre `Path(".").glob("paper*")` y dentro de cada directorio usa `paper_dir.glob(ext)`, que no es recursivo. `papers/` encaja en `paper*`, pero sus `.tex` están un nivel más abajo y no se ven. Por defecto, la CI escanea 10 archivos, todos de paper/ … paper7/.
   - **El lector de títulos de autocitas** (bibcheck.py:1324–1332) tiene el mismo patrón, así que tampoco conoce los títulos de P8–P14.
   - **Resultado a mano** (`--offline papers/`, árbol con los 7 fusionados), 3 errores:
     - P11 [LP26e] y P14 [LP26h]: "self-citation title mismatch". Es la herramienta: los títulos de P12 y P13 existen en el árbol, pero el lector no los ve.
     - P12 [OEIS]: `entry_sha256` obsoleto. Es real: hay que poner `496d12356bf3d2821fea2f0a59c3c6f610afd8571ef125dd221f14ded7f011f3`.
   - **Corrección:** `rglob` (o un `papers/*/` explícito) en las dos funciones, y un test de bibcheck que falle si el número de archivos escaneados baja.
3. **Allowlist de bibcheck (sin cambios).** El conflicto P11 ↔ P13 se repetirá con cada paper nuevo. **Solución estructural:** un archivo por entrada (`scripts/bibcheck_allowlist.d/<clave>.json`) que el script fusione al cargar.
4. **Cifras de tiempo desincronizadas.** Comparación de lo que dice cada paper con lo medido:

   | Paper | Cifra en el paper | Medido (stdlib / gmpy2) | Estado |
   |---|---|---|---|
   | P8 | README:10 "~1.7 s"; tex:793 "under 3 s" | 2.3 / 2.8 s | README mal |
   | P9 | README:12 "~9.2 s"; tex:77 y 517 "≈ 9–10 s" | 9.0 / 8.6 s | OK |
   | P10 | README:17 "~2.0s"; tex:946 "under 4 s" | 3.97 / 4.04 s | Los dos mal |
   | P11 | README:20 "≈ 1.2 s"; tex:911 "under 1 s" | 6.0 / 6.5 s | Los dos mal |
   | P12 | tex:958 "under 2 s" | 6.80 / 6.71 s | Mal |
   | P13 | README:20 "≈ 2.95 s" | 3.61 / 4.47 s | Mal |
   | P14 | README:20 "~4.3s"; README:17 "~1.5s" | 27.4 / 28.3 s (CSV: 2.8 s) | Los dos mal |

   **Regla propuesta:** una sola cifra por paper, redondeada hacia arriba con margen ("under 10 s"), copiada de la salida del propio verifier, que ya imprime su tiempo, e indicando la máquina. Alternativa más robusta: no dar cifras en el tex y dejarlas solo en el README.
5. **Reglas de ruff (sin cambios).** pyproject.toml sigue sin `[tool.ruff]`. Avisos con las reglas por defecto de ruff 0.17.6: P8 3, P9 2, P10 3, P11 1, P12 0, P13 2, P14 0. **Solución:** `[tool.ruff.lint]` con `select = ["E", "F", "W"]` e `ignore = ["E501"]`, y ruff fijado en la CI.
6. **Rutina de ζ compartida (sin cambios, y ahora más urgente).** P14 pasa 19.5 s de sus 27 s en `decimal_zeta_interval`, por la conversión de potencias enteras exactas enormes a `Decimal`. Un `zeta_interval(s, digits)` en ceexp, con aritmética de punto fijo dirigida y tests contra π^{2k}|B_{2k}|, resolvería a la vez la duplicación P13/P14 y el tiempo de P14.
7. **Textos derivados escritos a mano.** Esta ronda hay casos nuevos: el hash del CSV de P14, el "999" de P9 y las cifras de tiempo. P12 ya tiene el patrón correcto: su verifier parsea README:12 y lo compara con el tex. **Regla:** todo número del README (hashes de todos los archivos del repo, cotas, tiempos) lo comprueba el verifier.

---

## Certificados, OEIS y datos a investigar (lo más importante)

- **P9: prueba de Z_cyc^{(d)} ≠ 0 para todo d impar.**
  - Factorización CRT S_n = S_even(2^a)·Π L_q.
  - Por LTE, L_q = q^{e−1}(1 + kη), con k = gcd(n, q−1) ≥ 2 y η una suma de raíces de la unidad.
  - 1 + kη = 0 obligaría a η = −1/k, que no es entero algebraico.
  - Cierra la trichotomía.
- **P10:**
  - la desigualdad de Cauchy ya vale desde m = 2 (6909 frente a 4758), así que el ítem 2 solo necesita u_{4,1} = 506 y no los 143 coeficientes;
  - certificado del umbral B_8;
  - las 5 líneas de corrección.
- **P11:** CF de x_60(2,3) con K = 20 y clasificación de todos los PQ > 10^30 (R_n, R_n^\*, mediante o genérico). Una frase que identifique θ_n con una órbita del automorfismo de Fibonacci del toro.
- **P12:** S y la clase (iv) no estaban en OEIS en mi búsqueda del 2026-12-08. Merecen dos envíos, con la descomposición frente a A124240. Conteo hasta 10^7.
- **P13:** el segundo momento E[g²]/(log p)² hasta 10^9 como evidencia principal del 1/8. Z(N) solo llega a ~70 eventos en N = 10^9 y no puede discriminar.
- **P14:**
  - `zeta_interval` en ceexp;
  - tasa de Lévy sobre prefijos, la versión no circular de la columna;
  - documentar o quitar la curva de potencia LCG, cuyo resultado contra el LCG pequeño es un artefacto de discretización (KS = 3/128 exacto).
- **P8:** Carmichael de 3 primos coprimos con b hasta 10^12, y rejilla Θ_{b,p} hasta p ≤ 50 con sha256 completos.
