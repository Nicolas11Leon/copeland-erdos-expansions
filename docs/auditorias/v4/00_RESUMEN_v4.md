# Auditoría P8–P14 — versión 4 (re-auditoría de los heads nuevos)

**Fecha:** 2026-12-08.

**Alcance.** Los 7 PRs hacia qa tras el segundo commit de correcciones. Cada head fusiona `origin/qa` (`94c1bbe`) y añade un único commit que responde a la v3.

| Paper | PR | Head v3 → v4 |
|---|---|---|
| P8 | #169 | `66de726` → `353e699` |
| P9 | #170 | `bdba91e` → `188b1ed` |
| P10 | #186 | `585f560` → `43adeb9` |
| P11 | #185 | `adf4700` → `479509f` |
| P12 | #184 | `1f73724` → `3ad7019` |
| P13 | #183 | `d2fe996` → `da964c9` |
| P14 | #182 | `48454b0` → `73c9e58` |

El detalle por paper está en `P08_v4.md` a `P14_v4.md`. Cada uno tiene una sección 0 con el estado de cada punto de la v3 y su evidencia, y las 4 secciones habituales: por qué, cómo y nota esperada en cada categoría.

---

## Método

- Un worktree limpio por head.
- Cada script del paper se ejecutó con stdlib y con gmpy2. Ninguno deja archivos modificados.
- Compilación con latexmk.
- Ruff con las reglas de la CI (ci.yml:61, `--select E,F,W --ignore E501`) y con las reglas por defecto de ruff 0.17.6. Además, `ruff format --check`.
- **Diff semántico** (`astdiff.py`, AST normalizado) entre los heads v3 y v4 de cada verifier, para separar lógica de formato:

  | Paper | Líneas de cambio semántico |
  |---|---|
  | P8 | 24 (rejilla de complementariedad) |
  | P9 | 0 (solo formato) |
  | P10 | 4 (sin tope de términos) |
  | P12 | 58 (benchmark y clases λ) |

- **Merge simulado** de los 7 PRs sobre `94c1bbe`, en todos los órdenes relevantes.
- **Oráculos independientes de esta ronda** (en `/tmp/claude-1000/s/259406231782/scratchpad/audit4/`; ninguno reutiliza código del paper):

  | Paper | Método | Resultado |
  |---|---|---|
  | P14 | Referencias mpmath de 300 dígitos (zeta primo por Möbius–log, contrastado con `mp.primezeta`); contención; envoltorio exacto de `pow_int` con `Fraction` | **16/16 certificados correctos**; valor real dentro de cada corchete; 118 248 potencias sin violación |
  | P10 | Corchetes exactos con 120 semiprimos, recursión formal de Laurent en `Fraction` y bisección de umbrales | 28/28 certificados; **remark nuevo falso**; **respuesta a la pregunta abierta 2** |
  | P11 | mpmath a 50 dígitos sobre las 67 desigualdades de cola de N_0; μ empírico sobre 3355 términos; Gauss–Kuzmin | 67/67 positivas (margen mínimo 2164); "largest" falso; a_1212 sin explicar |
  | P12 | λ de Carmichael de SymPy hasta 500; 24 ejecuciones del benchmark | Lista correcta; speedup mediano 2.05–2.07×, rango 1.17–2.58× |

---

## Resultado global

- **El bloqueante de P14 está resuelto, y bien.** Aritmética de intervalos con redondeo dirigido, ζ con resto acotado y excepción si no converge, tests contra π²/6, π⁴/90 y π⁶/945, y certificados regenerados a ≥ 186 dígitos. Mis referencias independientes confirman los 16 certificados término a término, con el valor real dentro de cada corchete.
- **Todos los puntos obligatorios de la v3 están corregidos en los 7 papers**, y verifiqué cada corrección.
- **Hay un error nuevo**, introducido en esta ronda: el remark sobre b mod 4 de **P10** (tex:489–491) afirma a_2 = 2 y a_2 = 3 para b ≡ 2, 3 (mod 4). Lo contradicen su propio Theorem `thm:universal-mod2k`(2) y su propio verifier (verify:597 y 647).
- **Quedan textos desfasados:**
  - P14: el abstract y el README dicen "120-digit", y el README publica el hash del JSON inválido de la v3;
  - P12: el README conserva la lista λ antigua;
  - P11: la palabra "largest" (error heredado de mi v3) y una caja overfull nueva en la página 1.
- **Hallazgo positivo grande en P10:** su pregunta abierta 2 (¿persiste la cascada lineal de Engel?) tiene respuesta con un lema de cinco líneas y un cálculo exacto. Ver la última sección.

---

## Correcciones a mi auditoría v3

Reconozco cuatro imprecisiones mías. Vuestro agente contrasta cada afirmación, así que las dejo explícitas:

1. **P11, μ empírico.** Llamé "récords" a μ_508 ≈ 2.3804 y μ_642 ≈ 2.3853 sin decir que excluía los índices bajos. El paper lo copió como "the largest … across all 3,355 certified terms" (tex:805). Es falso: μ_1 ≈ 2.41169 y μ_2 ≈ 2.46139 son mayores. La redacción correcta es "among k ≥ 3".
2. **P9, assert de la tabla ζ(−1/d).** Pedí un assert que ya existía en el head v3: `zeta_neg_inv_d_stdlib` en verify:1044 y la tabla de 6 decimales en verify:1096 de `bdba91e`. Retiro la recomendación.
3. **P13, "probar la misma rutina cambiando s".** Las rutinas rigurosas de ζ están especializadas en s = 3 y s = 3/2 (verify:824–887), así que esa propuesta no encaja. La sustituyo por un assert de contención con valores publicados de alta precisión. Además, verify:589–590 ya prueba la ruta flotante contra π²/6, cosa que no mencioné.
4. **P8, complementariedad.** La formulé para b ≢ 0, ±1 (mod p). El paper la enuncia para todo p ∤ b y tiene razón: también vale para b ≡ ±1.

---

## Estado v4

| Paper | Págs | Compilación | Verifier (stdlib / gmpy2) | Ruff, reglas CI | Ruff 0.17.6 | Certificados | Bloqueantes |
|---|---|---|---|---|---|---|---|
| P8 | 16 | 0 undef, 0 overfull, 3 underfull | PASS / PASS (1.9 / 2.0 s) | OK | 3 RUF100 | 16/16 OK | Ninguno |
| P9 | 11 | 1 underfull | PASS / PASS (8.10 / 7.90 s) | OK | 2 RUF100 | Sin cambios, OK | Ninguno |
| P10 | 21 | limpio | PASS / PASS (2.1 s) | OK | OK | 28/28 OK, prefijos maximales | **Remark falso** (tex:489–491); 10 min |
| P11 | 21 | **1 overfull** (p. 1) | PASS / PASS (1.0 s) | OK | OK | 15/15 OK; cola N_0 67/67 | Ninguno; rebase del allowlist tras P13 |
| P12 | 20 | limpio | PASS / PASS (1.8 / 1.9 s) | OK | OK | — (manifiesto de tablas) | Ninguno |
| P13 | 19 | 2 underfull | PASS / PASS (3.3 / 3.2 s) | OK | 2 RUF100 | 10/10 OK (JSON sin cambios) | Ninguno |
| P14 | 14 | 3 underfull | PASS / PASS (11.8 / 12.0 s) | OK | OK | **16/16 OK** + Borwein 4/4 | Ninguno; textos y hash, 5 min |

Los avisos RUF100 no son defectos del código. Son el mismo desajuste de configuración que en la v3: ver "Problemas transversales", punto 2.

---

## Calificaciones (v3 → v4 → esperada tras aplicar todo)

| Paper | Corr. | Rig. | Nov./Atr. | Rel. | Pres. | Repr. | **Global** |
|---|---|---|---|---|---|---|---|
| P8 | 9.3 → 9.6 → 9.7 | 9.3 → 9.5 → 9.6 | 8.8 → 8.9 → 9.2 | 7.8 → 7.8 → 8.2 | 8.8 → 9.0 → 9.2 | 9.3 → 9.4 → 9.6 | **8.9 → 9.0 → 9.3** |
| P9 | 9.3 → 9.4 → 9.6 | 9.0 → 9.1 → 9.4 | 9.0 → 9.0 → 9.2 | 7.8 → 7.8 → 8.2 | 8.0 → 8.9 → 9.2 | 9.0 → 9.2 → 9.6 | **8.7 → 8.9 → 9.2** |
| P10 | 9.4 → 9.4 → 9.7 | 9.3 → 9.5 → 9.6 | 8.8 → 8.8 → 9.3 | 7.8 → 7.8 → 8.2 | 8.4 → 8.8 → 9.0 | 9.3 → 9.5 → 9.6 | **8.8 → 9.0 → 9.2** |
| P11 | 9.3 → 9.5 → 9.7 | 9.0 → 9.5 → 9.6 | 9.3 → 9.4 → 9.5 | 8.3 → 8.4 → 8.5 | 8.3 → 8.7 → 9.1 | 9.4 → 9.4 → 9.6 | **8.9 → 9.2 → 9.3** |
| P12 | 9.6 → 9.7 → 9.8 | 9.3 → 9.5 → 9.6 | 8.4 → 8.5 → 8.7 | 8.3 → 8.4 → 8.5 | 8.6 → 9.0 → 9.2 | 9.4 → 9.5 → 9.6 | **8.9 → 9.1 → 9.2** |
| P13 | 9.8 → 9.8 → 9.9 | 9.4 → 9.4 → 9.5 | 8.8 → 8.8 → 9.0 | 8.2 → 8.2 → 8.5 | 8.7 → 8.7 → 9.2 | 9.3 → 9.6 → 9.7 | **9.0 → 9.1 → 9.3** |
| P14 | 8.0 → 9.4 → 9.7 | 8.5 → 9.2 → 9.5 | 9.0 → 9.0 → 9.2 | 8.3 → 8.3 → 8.5 | 8.5 → 8.9 → 9.2 | 7.0 → 8.8 → 9.6 | **8.2 → 8.9 → 9.3** |

Global = media de las seis categorías, redondeada a una cifra decimal (mitad hacia arriba).

La Corrección de P10 no sube pese a los arreglos de la v3, por el remark nuevo. La Novedad esperada de P10 sube a 9.3 si se incorpora el teorema de persistencia.

---

## Readiness y orden de merge a qa

Merge simulado sobre `94c1bbe`: **el único conflicto es P11 ↔ P13** en `scripts/bibcheck_allowlist.json`. Añaden Ma37 y Se43 en el mismo hunk, y chocan en cualquier orden. Todos los demás pares entran limpios.

1. **P13, P12, P8 y P9: listos ya.** Sus pendientes son de pulido y pueden ir después.
2. **P11:** tras P13, rebase sobre qa conservando las dos entradas del allowlist, más tres cambios de minutos: "among k ≥ 3", keywords más cortas (probado: 0 overfull, 21 pp) y la cita a P12.
3. **P14:** las tres correcciones de texto. Hay que cambiar "120-digit" en tex:56 y README.md:10, el hash de README.md:38 (`730af28…` es el del JSON inválido de la v3; el actual es `becd89e4…`) y "12 certificates" por "20 certificates in 12 entries". Son 5 minutos.
4. **P10:** corregir el remark de tex:489–491 (texto propuesto en P10_v4.md). Son 10 minutos.

- **arXiv:** el mismo orden. P10 gana mucho si espera al teorema de persistencia.
- **Revistas:** sin cambios. P10 puede apuntar también a *Experimental Mathematics* con el teorema de persistencia.

---

## Problemas transversales

1. **CI.** P8–P14 siguen fuera: ci.yml:61 (ruff), 80–83 (verifiers) y 134–138 (compilación) llegan hasta paper7. Un bucle `for d in papers/*/` en los tres pasos lo resuelve para siempre. P14 tarda unos 12 s y P9 unos 8 s: conviene un `timeout` holgado.
2. **Reglas de ruff sin fuente única.**
   - pyproject.toml sigue sin `[tool.ruff]`. ruff 0.17.6, con sus reglas por defecto, activa RUF100 pero no E402 ("Unused `noqa` directive (non-enabled: `E402`)").
   - Por eso P8 (verify:30–32), P9 (verify:34 y 44) y P13 (verify:31–32) reciben avisos en local que contradicen a la CI.
   - **Solución:** `[tool.ruff.lint]` en pyproject.toml con al menos `select = ["E", "F", "W"]` e `ignore = ["E501"]`, ruff fijado en la CI y `ruff check` sin `--select`.
3. **Allowlist de bibcheck.** El conflicto P11 ↔ P13 se repetirá con cada paper nuevo. **Solución estructural:** un archivo por entrada (`scripts/bibcheck_allowlist.d/<clave>.json`) que el script fusione al cargar.
4. **Underfull por rutas largas.** P8 (tex:717), P9 (tex:372) y P13 (tex:793) tienen el mismo patrón: rutas o identificadores largos en `\texttt`/`\nolinkurl` sin puntos de corte. `\usepackage{xurl}` en la plantilla común lo resuelve en los tres.
5. **Rutinas de ζ.** P13 y P14 tienen encierros rigurosos de ζ, pero los dos se validan solo contra sí mismos con otros parámetros: P13 en verify:986–991 y P14 con `independent_reference` en verify:1398–1409. **Propuesta:** un `zeta_interval(s, digits)` genérico en ceexp, en aritmética exacta, con tests contra π^{2k}|B_{2k}| y contra valores publicados de ζ(3) y ζ(3/2).
6. **Redondeo dirigido con `decimal`.** El `**` de CPython (libmpdec) no garantiza el redondeo dirigido; la documentación lo describe como "almost always correctly rounded". Medí 47 violaciones en 60 000 potencias aleatorias, y 0 en multiplicación, división y suma. Afecta a P14 (`pow_int`, verify:253–279), aunque en su ejecución real no hubo ninguna. **Regla para todos los papers:** nada de `**` en cotas rigurosas; usar potencias enteras exactas más división correctamente redondeada, o multiplicación de intervalos.
7. **Declaración de IA:** resuelto. Los 7 papers la tienen.
8. **Abstracts** (`wc -w` del bloque `abstract`): P8 214, P9 224, P10 235, P11 231, P12 231, **P13 262**, P14 174. Solo P13 sigue por encima de 250.

---

## Certificados, OEIS y datos a investigar (lo más importante)

- **P10, pregunta abierta 2 (tex:846): la cascada lineal de Engel persiste.**
  - **Lema:** si 1/e_j = 2b + c_j + u_j(1/b) con todos los coeficientes de u_j ≥ 0, entonces lo mismo vale en j + 1, con c_{j+1} = c_j + 2γ_j y γ_{j+1} = 2γ_j² + (c_j + 1)γ_j + 2δ_j ≥ 2γ_j². Reproduce el γ_5 = 543 958 del paper a partir de (36, 506, 6582).
  - **Cálculo exacto:** los 143 primeros coeficientes de u_4 son enteros positivos. Por tanto, γ_j > 0 para 4 ≤ j ≤ 146: la cascada es lineal hasta a_147.
  - **Umbrales nuevos**, verificados con corchetes exactos:
    - a_7 = 2b + 1 088 965 para b ≥ **592 916 394 097** (sharp);
    - a_8 = 2b + 1 185 832 788 201 para b ≳ 7.031·10^23.
  - **Para todas las profundidades** basta probar que u_4 ≥ 0 coeficiente a coeficiente. Hay un polo dominante en b ≈ 12.2707 que lo hace muy probable.
- **P14:** columna de constante de Lévy empírica en `tab:hyperballs`. Es la que explica las longitudes CF (V_3: 0.888 veces la constante de Lévy, por eso llega a 205 términos), no la media de Khinchin.
- **P11:** a_1212 (62 dígitos) de x_60(2,3) no está explicado. Su q_1211 tiene la firma 2^207·3^3·5^148 de las R_n. Fuera de las R_n solo hay un PQ > 10^3 (a_3291 = 1228).
- **P12:** S = {n : λ(n) | n(n−1)} y su clase (iv) no están en OEIS (búsqueda del 2026-12-08). Contienen A124240 (λ(n) | n) y los primos y Carmichael, pero además los términos "mixtos" 21, 28, 45, 52, 63, 66, … Merecen dos envíos.
- **P8:** rejilla de certificados Θ_{b,p}. Con la complementariedad ya probada, basta certificar b < p/2.
- **P13:** figura de Z(N)/(log p_N)² frente a 1/8 y 1/16; δ_□ a 300 dígitos.
- **P9:** teorema Z_cyc ≠ 0 para todo d impar (vía CRT) y figura de Welch.
