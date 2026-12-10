# Auditoría P8–P14 — versión 3 (re-auditoría de los heads nuevos)

**Fecha:** 2026-12-08.

**Alcance.** Los 7 PRs hacia qa tras el commit de correcciones del equipo. Cada head fusiona `origin/qa` (`94c1bbe`) y añade un único commit de fixes.

| Paper | PR | Head v2 → v3 | Ruta en v3 |
|---|---|---|---|
| P8 | #169 | `0046c8b` → `66de726` | `papers/mobius-teichmuller-anti-sequences/` (antes `paper8/`) |
| P9 | #170 | `2299c02` → `bdba91e` | `papers/sigmadelta-hyperuniformity-droot-stars/` (antes `paper9/`) |
| P10 | #186 | `4e3549e` → `585f560` | `papers/almost-prime-expansions-and-lcm-extinction/` |
| P11 | #185 | `c29bcd2` → `adf4700` | `papers/multiplicative-fibonacci-concatenations/` |
| P12 | #184 | `efc9ec3` → `1f73724` | `papers/prime-power-residue-conservation/` |
| P13 | #183 | `76cb5b3` → `d2fe996` | `papers/prime-gap-root-carry-locking/` |
| P14 | #182 | `56c526a` → `48454b0` | `papers/polytope-volumes-borwein-integrals-and-polygon-locking/` |

El detalle por paper (4 secciones, con por qué, cómo y nota esperada en cada categoría) está en `P08_v3.md` a `P14_v3.md`.

---

## Método

- Un worktree limpio por head.
- Cada script del paper se ejecutó con stdlib y con gmpy2. Ninguno deja archivos sucios en el árbol.
- Compilación con `compile.sh`.
- Ruff con dos conjuntos de reglas:
  - el de la CI, `--select E,F,W --ignore E501` (ci.yml:61);
  - las reglas por defecto de ruff 0.17.6.

  pyproject.toml no tiene sección `[tool.ruff]` (grep `ruff` en pyproject.toml: 0 resultados).
- **Oráculos independientes nuevos en esta ronda.** Ninguno reutiliza el código del paper.

  | Paper | Método independiente | Resultado |
  |---|---|---|
  | P8 | Dígitos de Teichmüller vía b^{p^{N−1}} mod p^N; el paper usa Newton–Hensel | 16/16 certificados idénticos: longitud, términos iniciales y `terms_sha256`. Θ_{2,5} + Θ_{3,5} = 6/5 exacto a profundidad 500 |
  | P10 | Corchetes exactos construidos desde los 15 primeros semiprimos | 28/28 correctos: dígitos, corchete, términos y hash |
  | P11 | N_K y S_K desde la recurrencia m_{k+1} = m_k·m_{k−1} | 15/15 correctos: S_K, nº de términos, hash, y posición y tamaño del PQ máximo. a_863 tiene 72 dígitos y q_862 tiene 828 |
  | P13 | 8 CF algebraicas periódicas exactas, más δ_□ (130 términos) y tasa de carries (117 términos) contra ζ de 300 dígitos | 10/10 correctos |
  | P14 | Referencias de 300 dígitos. El zeta primo se calculó por la fórmula de Möbius–log y se contrastó con `mp.primezeta` a 1e−300 | **16/16 certificados de las 8 constantes con términos finales erróneos.** Los 4 de Borwein son correctos |

---

## Resultado global

- **Todos los bloqueantes de la v2 en P8–P13 están corregidos, y verifiqué cada corrección.**
- **P14 corrigió todos sus bloqueantes matemáticos de la v2**: hipótesis F2 del hub, forma cerrada de Achilles, valores límite, prosa de tex:493, 5/12 condicional, CUT(G), simplex de esquinas de Borwein y teoremas de Weyl. Pero **tiene un bloqueante nuevo en los certificados** (siguiente sección).
- Quedan pendientes menores (redacción, una cifra en P11, una cita en P10) y tres problemas transversales: CI, reglas de ruff y conflictos en el allowlist.

---

## Bloqueante nuevo: P14, certificados de constantes inválidos

**Síntoma.** Los 8 valores reales están entre 1e−114 y 7e−113 fuera de sus corchetes. Cada corchete tiene semiancho 1e−120, porque se construye con 120 decimales (verify_geom_borwein.py:977–993). Por eso, los últimos términos "certificados" de CF y de Lüroth son falsos.

| Constante | CF certificados | 1.er índice erróneo (CF) | Lüroth certificados | 1.er índice erróneo (Lüroth) |
|---|---|---|---|---|
| D_poly(Z≥3) | 113 | 107 (8 frente a 17211) | 146 | 142 |
| D_poly(primos impares) | 112 | 107 (5 frente a 6) | 156 | 152 |
| D_poly(cuadrados ≥ 4) | 109 | 105 (29 frente a 112) | 125 | 117 |
| V_2(P) | 115 | 108 (19 frente a 12) | 116 | 108 |
| V_3(P) | 138 | 129 (8 frente a 9) | 137 | 132 |
| V_4(P) | 127 | 122 (11 frente a 1) | 135 | 132 |
| V_5(P) | 110 | 103 (7 frente a 20) | 128 | 119 |
| Σ_Ach 1/n | 127 | 120 (3 frente a 34) | 134 | 125 |

Los índices empiezan en 0, con a_0 en el índice 0.

**Causa raíz, medida directamente.** `decimal_zeta(s, prec=155)` (verify_geom_borwein.py:212) usa Euler–Maclaurin con `n_cut = 90` y `m_terms = 45` (líneas 218–219).
- Con esos parámetros el resto ronda 1e−113, no 1e−155.
- El criterio de corte `abs(term) < eps`, con `eps = 10^−(prec+12)` (línea 222), nunca se alcanza, y la función devuelve el valor sin avisar.
- Errores medidos frente a mpmath:

  | s | decimal_zeta(s) − ζ(s) |
  |---|---|
  | 2 | 1.6e−113 |
  | 3 | 8.3e−114 |
  | 4 | 2.9e−114 |
  | 6 | 1.6e−115 |

**Por qué el verifier no lo detecta.** Sólo comprueba que cada certificado es coherente con su propio corchete. Nunca compara el corchete con una referencia independiente.

**Corrección** (detalle en `P14_v3.md`):
1. Subir `m_terms` a unos 100 con N = 90, o usar N = 200 con unos 60 términos.
2. Lanzar una excepción si el resto no baja del umbral, en vez de devolver en silencio. P13 ya encierra ζ(3) y ζ(3/2) con el primer término omitido como cota (verify_root_carry_locking.py:825–880): reutilizad ese patrón.
3. Construir el corchete con la cota rigurosa del resto, no con ±1 en el decimal 120.
4. Tests unitarios contra π²/6, π⁴/90 y π⁶/945 a 150 dígitos.
5. Regenerar los 16 certificados y la tabla `tab:hyperballs` (tex:544), que depende de ellos: cf_len, lu_len, #Lu/#CF y media de Khinchin.

---

## Correcciones a mi auditoría v2

- **Reglas de ruff.** Mis conteos de la v2 usaban las reglas por defecto de ruff 0.17.6, no las de la CI. No lo dije, y eso tuvo una consecuencia:
  - P13 retiró los `# noqa: E402`. Ahora pasa las reglas de 0.17.6, pero **falla las de la CI en verify_root_carry_locking.py:31–32 (E402)**.
  - P8 y P9 conservaron los `# noqa: E402`. Pasan la CI, pero 0.17.6 los marca como RUF100 ("unused noqa") porque E402 no está activa en sus reglas por defecto.

  La solución es transversal (punto 3 de la sección siguiente). No es un defecto de los papers.
- **Ruff format** no lo exige la CI hoy (ci.yml no contiene `ruff format`). Lo trato como recomendación, no como fallo.

---

## Estado v3

| Paper | Págs | Compila | Verifier (stdlib / gmpy2) | Ruff, reglas CI | Ruff 0.17.6 | Certificados (verificación independiente) | Bloqueantes |
|---|---|---|---|---|---|---|---|
| P8 | 16 | 0 undef, 0 overfull, 3 underfull | PASS / PASS | OK | 3 RUF100 (noqa E402) y formato | 16/16 OK | Ninguno. Renombrar la "Quadratic-Reciprocity Dichotomy" |
| P9 | 11 | 1 underfull | PASS / PASS | OK | 2 RUF100 y formato | Z_cyc OK (verificado en esta ronda) | Falta la declaración de IA |
| P10 | 21 | limpio | PASS / PASS | OK | formato | 28/28 OK | Ninguno. Año de Du18 |
| P11 | 21 | limpio | PASS / PASS | OK | 1 UP031 | 15/15 OK | Ninguno. 361.40 → 361.46; cola de N_0 para k > 40 |
| P12 | 20 | limpio | PASS / PASS | OK | OK | (no tiene; usa manifiesto de tablas) | Ninguno |
| P13 | 19 | 2 underfull | PASS / PASS | **2 E402** | OK | 10/10 OK | Restaurar `# noqa: E402` antes de entrar en la CI |
| P14 | 14 | 3 underfull | PASS / PASS | OK | formato en 2 archivos | **16/16 inválidos**; Borwein 4/4 OK | **Certificados**; declaración de IA; citar P13 |

Los README que citan número de páginas (P8: 16, P9: 11, P11: 21, P13: 19) coinciden con la compilación actual.

---

## Calificaciones (v2 → v3 actual → esperada tras aplicar todo)

| Paper | Corr. | Rig. | Nov./Atr. | Rel. | Pres. | Repr. | **Global** |
|---|---|---|---|---|---|---|---|
| P8 | 8.0 → 9.3 → 9.6 | 8.5 → 9.3 → 9.5 | 8.0 → 8.8 → 9.2 | 7.0 → 7.8 → 8.2 | 8.0 → 8.8 → 9.2 | 8.5 → 9.3 → 9.6 | **8.0 → 8.9 → 9.2** |
| P9 | 7.0 → 9.3 → 9.6 | 7.5 → 9.0 → 9.4 | 8.5 → 9.0 → 9.2 | 7.5 → 7.8 → 8.2 | 8.0 → 8.0 → 9.2 | 6.5 → 9.0 → 9.6 | **7.5 → 8.7 → 9.2** |
| P10 | 7.5 → 9.4 → 9.7 | 8.0 → 9.3 → 9.5 | 8.5 → 8.8 → 9.0 | 7.5 → 7.8 → 8.2 | 7.5 → 8.4 → 9.0 | 8.5 → 9.3 → 9.6 | **7.9 → 8.8 → 9.2** |
| P11 | 8.5 → 9.3 → 9.7 | 8.0 → 9.0 → 9.5 | 9.0 → 9.3 → 9.5 | 8.0 → 8.3 → 8.5 | 8.0 → 8.3 → 9.1 | 9.0 → 9.4 → 9.6 | **8.4 → 8.9 → 9.3** |
| P12 | 9.0 → 9.6 → 9.8 | 9.0 → 9.3 → 9.5 | 8.0 → 8.4 → 8.6 | 8.0 → 8.3 → 8.5 | 8.0 → 8.6 → 9.1 | 9.0 → 9.4 → 9.6 | **8.5 → 8.9 → 9.2** |
| P13 | 9.0 → 9.8 → 9.9 | 8.5 → 9.4 → 9.5 | 8.5 → 8.8 → 9.0 | 8.0 → 8.2 → 8.5 | 8.5 → 8.7 → 9.2 | 9.0 → 9.3 → 9.7 | **8.6 → 9.0 → 9.3** |
| P14 | 6.5 → 8.0 → 9.6 | 7.0 → 8.5 → 9.4 | 7.5 → 9.0 → 9.2 | 7.5 → 8.3 → 8.5 | 7.5 → 8.5 → 9.0 | 6.5 → 7.0 → 9.6 | **7.1 → 8.2 → 9.2** |

Global = media de las seis categorías.

---

## Readiness y orden de merge a qa

1. **P13**: restaurar `# noqa: E402` en verify:31–32. Entra limpio sobre qa. Menos de una hora.
2. **P12**: listo. Los dos matices (lista λ y baseline del remark algorítmico) se pueden hacer en el mismo PR o después.
3. **P11**: rebasar el allowlist (choca tras P13 y P12), corregir 361.46 y añadir el argumento de cola de N_0.
4. **P10** (año de Du18) y **P8** (renombrar la dicotomía): menos de una hora cada uno. Rebasar el allowlist si choca tras P11.
5. **P9**: declaración de IA y abstract de 404 palabras.
6. **P14: no se mergea** hasta regenerar los certificados con un ζ correcto y verificado.

- **main / v1.8.0:** P13 y P12 en cuanto la CI los cubra.
- **arXiv:** mismo orden; math.NT, y P14 en math.MG o math.CA con cross-list a math.NT.
- **Revistas:** sin cambios respecto a la v2.

  | Paper | Revista |
  |---|---|
  | P8 | *Research in Number Theory* |
  | P9 | *Experimental Mathematics* |
  | P10 | *Integers* o *J. Integer Sequences* |
  | P11 | *JTNB* o *Acta Arithmetica* |
  | P12 | *Research in Number Theory* o *Integers* |
  | P13 | *Experimental Mathematics* o *Integers* |
  | P14 | *Experimental Mathematics* |

---

## Problemas transversales

1. **Conflictos en `scripts/bibcheck_allowlist.json`.**
   - Lo tocan P8, P10, P11, P12 y P13; P9 y P14 no.
   - Simulé los merges sobre `94c1bbe` en el orden P13 → P12 → P11 → P10 → P8:
     - P13 y P12 entran limpios;
     - **P11 da conflicto**;
     - P10 y P8 entran limpios sin P11.
   - **Solución:**
     - inmediata: merge secuencial y rebase de cada PR siguiente;
     - estructural: un archivo por entrada o por paper (`scripts/bibcheck_allowlist.d/<clave>.json`) que el script fusione al cargar. Así las inserciones vecinas no chocan.
2. **CI.** P8–P14 siguen fuera de la CI:
   - ci.yml:61 (ruff) sólo cubre `paper/`… `paper7/`;
   - ci.yml:80–83 (verifiers) llega hasta paper7;
   - ci.yml:134–138 (compilación) llega hasta paper7.

   Añadir los 7 `papers/<slug>/` a los tres pasos. Con un bucle `for d in papers/*/` no habrá que tocar el workflow por cada paper nuevo.
3. **Reglas de ruff sin fuente única.**
   - pyproject.toml no tiene `[tool.ruff]`, y ruff no está fijado en ci.yml:58 (`pip install mypy ruff`).
   - **Propuesta:**
     - `[tool.ruff.lint]` en pyproject.toml con las reglas que queráis, por ejemplo E, F, W, I, UP, B, RUF y PLR, ignorando E501;
     - fijar `ruff==0.17.6` en la CI;
     - ejecutar `ruff check` y `ruff format --check` sin `--select`, para que manden las del pyproject.

     Con E402 activada, los `noqa` de P8 y P9 dejan de ser RUF100, y P13 debe volver a ponerlos.
4. **Declaración de IA.**
   - P8 y P10–P13 tienen "Declaration of Generative AI Use" (p. ej. P8 tex:724–725). P9 y P14 no tienen ninguna (grep `gemini|generative|AI use|antigravity` en tex y README: 0 resultados).
   - Recomendación neutral:
     - el mismo párrafo en los 7 papers;
     - declarar toda herramienta de IA que haya aportado texto, código o resultados verificados (incluidas las auditorías asistidas), como exigen la mayoría de revistas;
     - nunca como coautoría.
5. **PDF no versionados.** Los README citan el número de páginas. Hoy coinciden, pero cambiará con cada edición. Que lo genere la CI o eliminad la cifra.
6. **Abstracts largos.** Recuento con `wc -w` sobre el bloque `abstract`, objetivo ≤ 250:

   | Paper | Palabras |
   |---|---|
   | P9 | 404 |
   | P11 | 375 |
   | P12 | 295 |
   | P10 | 292 |
   | P13 | 262 |
   | P8 | 214 |
   | P14 | 174 |

## Certificados, OEIS y datos a investigar (lo más importante)

- **P14:** regenerar los 16 certificados. Propongo llevar a ceexp un `zeta_interval(s, digits)` con cota rigurosa del resto y tests contra π^{2k} B_{2k}: así ningún paper repite el error.
- **P12:** la subfamilia nueva de {n : λ(n) | n(n−1)} (sin potencias de primo ni Carmichael) empieza en 6, 12, 18, 20, 21, 24, 28, 36, 40, 42, 45, 48, … y contiene la familia infinita n = 3·2^a. Buscarla en OEIS.
- **P10:** los certificados están limitados a `max_terms = 6`, aunque el corchete admite entre 7 y 112 términos. Archivar el prefijo máximo completo.
- **P13:** figura de Z(N)/(log p_N)² frente a 1/8 y 1/16 (grep `includegraphics|tikzpicture|pgfplots`: 0 resultados).
- **P8:**
  - Generalización inmediata que verifiqué con aritmética exacta: Θ_{b,p} + Θ_{p−b,p} = 1 + 1/p para todo p impar, porque ω_p(−b) = −ω_p(b). El verifier sólo comprueba el caso p = 5.
  - Pregunta abierta: ¿g_b(pqr) ≤ b para todo Carmichael de 3 primos y b > 2? (g_3(512,461) = 3 alcanza la cota).
- **P11:** los récords empíricos del exponente de aproximación de x_60(2,3) son μ_508 ≈ 2.3804 y μ_642 ≈ 2.3853. Están en la rama μ_0 = 2.40185 del propio paper, muy por encima de la cota incondicional 2.14828. Falta probar que δ_{n−1} = δ_n = 0 ocurre infinitas veces.
