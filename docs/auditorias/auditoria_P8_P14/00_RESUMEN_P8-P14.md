# Auditoría P8–P14 (PRs abiertos hacia qa) — resumen ejecutivo

**Fecha:** 2026-12-07.

**Método.** Para cada paper:
- worktree del commit del PR;
- compilación (latexmk);
- verifier en dos entornos: stdlib, y gmpy2 + sympy + mpmath + flint;
- oráculos independientes propios (Fraction exacta, mpmath, scipy, cribas);
- ruff con la configuración del repo.

El detalle por paper (4 secciones, con por qué, cómo y nota esperada en cada categoría) está en los archivos `P08_…md` a `P14_…md` de esta misma carpeta.

---

## Estado

| Paper | PR → qa | Commit | Págs | Compila | Verifier stdlib / gmpy2 | Ruff | Hallazgo principal |
|---|---|---|---|---|---|---|---|
| P8 Möbius–Teichmüller | #169 abierto | 0046c8b | 15 | 0 warnings | PASS / PASS | 6 + formato | q = 24883 compuesto en el contraejemplo |
| P9 Sigma–Delta / d-root stars | #170 abierto | 2299c02 | 9 | 0 warnings | PASS / PASS | 10 + formato | 4 valores de ζ(−1/d) erróneos; datos sin versionar |
| P10 almost primes / LCM | #186 abierto | 4e3549e | 20 | 0 warnings | PASS / PASS | 7 (4×B023) + formato | x_5^* erróneo; a_6 = 2b+1049 (no ∼1048) |
| P11 mult. Fibonacci | #185 abierto | c29bcd2 | 19 | 0 warnings | PASS / PASS | 4 + formato | PQ n=18 de 72 dígitos; falta régimen espejo |
| P12 prime-power residues | #184 abierto | efc9ec3 | 18 | 0 warnings | PASS / PASS | 9 + formato | U_84 → U_82; método KS no declarado |
| P13 prime-gap carry-locking | #183 abierto | 76cb5b3 | 18 | 0 warnings | PASS / PASS | 9 + formato | Todo reproduce; sólo encuadre y citas |
| P14 polytopes / Borwein / polygon | #182 abierto | 56c526a | 12 | 0 warnings | PASS / PASS | 7 + formato | Hipótesis hub falsa; 4 constantes truncadas; 5/12 condicional |

Todos los verifiers terminan en menos de 3 s.

---

## Calificaciones (actual → esperada tras aplicar todo)

| Paper | Corr. | Rig. | Nov./Atr. | Rel. | Pres. | Repr. | **Global** |
|---|---|---|---|---|---|---|---|
| P8 | 7.5 → 9.5 | 7.5 → 9.0 | 8.0 → 8.5 | 7.0 → 8.0 | 8.0 → 9.0 | 8.5 → 9.5 | **7.8 → 8.9** |
| P9 | 7.0 → 9.5 | 7.0 → 9.0 | 8.5 → 9.0 | 7.5 → 8.0 | 8.0 → 9.0 | 6.5 → 9.5 | **7.4 → 9.0** |
| P10 | 7.5 → 9.5 | 7.5 → 9.0 | 8.5 → 8.5 | 7.5 → 8.0 | 7.5 → 8.5 | 8.0 → 9.5 | **7.8 → 8.8** |
| P11 | 8.5 → 9.5 | 8.0 → 9.5 | 9.0 → 9.5 | 8.0 → 8.5 | 8.0 → 9.0 | 9.0 → 9.5 | **8.4 → 9.3** |
| P12 | 9.0 → 9.8 | 8.5 → 9.5 | 8.0 → 8.5 | 8.0 → 8.5 | 8.0 → 9.0 | 9.0 → 9.5 | **8.4 → 9.1** |
| P13 | 9.0 → 9.8 | 8.5 → 9.5 | 8.5 → 9.0 | 8.0 → 8.5 | 8.5 → 9.0 | 9.0 → 9.5 | **8.6 → 9.2** |
| P14 | 6.5 → 9.5 | 7.0 → 9.0 | 7.5 → 8.5 | 7.5 → 8.5 | 7.5 → 9.0 | 6.5 → 9.5 | **7.1 → 9.0** |

---

## Readiness

- **Merge a qa, en este orden:**
  1. **P13** y **P12**: correcciones menores, menos de medio día cada uno.
  2. **P11**: 72 dígitos, etiquetas y N_0 explícito; el régimen espejo, idealmente en la misma ronda.
  3. **P8**: q = 167, etiqueta condicional de la ley (6), y añadir el teorema Carmichael/Chernick.
  4. **P10**: x_k^*, a_6, conteos y revisión de los B023.
  5. **P9**: ζ(−1/d), "≥" en tex:335 y versionar `exp22a/b`.
  6. **P14**: no se mergea hasta corregir la hipótesis del hub, las 4 constantes y la prosa de tex:493, y declarar 5/12 como condicional.
- **main:** ninguno todavía (main = release). Candidatos a v1.8.0 tras qa y CI: P13, P12, P11.
- **arXiv:** mismo orden; todos en math.NT. Cross-lists: P9 math.DS; P14 math.MG y math.CA.
- **Revistas sugeridas:**

  | Paper | Revista |
  |---|---|
  | P8 | *Integers* o *Research in Number Theory* (con el teorema Chernick) |
  | P9 | *Experimental Mathematics* |
  | P10 | *Integers* o *J. Integer Sequences* |
  | P11 | *JTNB* o *Integers*; *Acta Arithmetica* si la clasificación queda exhaustiva |
  | P12 | *Research in Number Theory* o *Integers* |
  | P13 | *Experimental Mathematics* o *Integers* |
  | P14 | *Experimental Mathematics* |

- **JOSS:** no aplica a los papers. Lo que conviene es mover a ceexp las utilidades reutilizables: déficit exacto de Borwein, certificador de slips, iteradores Pierce/Engel/Lüroth con intervalos. Así los papers pasan a ser casos de uso documentados que refuerzan la candidatura JOSS de la librería.
- **PR #191** (docs/backlog, abierto): revisar si sigue vigente tras v1.7.0, y cerrarlo o actualizarlo.

---

## Problemas transversales (aplican a los 7)

1. **Layout:** `paper8/` y `paper9/` deben moverse a `papers/<slug>/`, como P10–P14.
2. **README** por paper (faltan en P10–P14): objetivo, compilación, verificación, tiempos, versiones y sha256 del PDF.
3. **CI (sólo Linux):** añadir los 7 a `compile-papers` (latexmk -halt-on-error más el gate de overfull) y a `verify-research` (matriz stdlib/gmpy2).
4. **Ruff:** ningún verifier pasa `ruff check` ni `ruff format --check`.
   - **P10 tiene 4×B023** (closures en bucle con late binding): puede ser un bug real.
   - **P14 tiene PLR0133:** un assert compara dos constantes.
5. **Bibliografía:**
   - [LP26] lleva el DOI del software (10.5281/zenodo.24693622) con el título de P1. Hay que separar LP26 (P1) y LP26e (software).
   - Las autocitas LP26d/f/g/h/i no tienen identificador: añadir arXiv, DOI de Zenodo o tag + commit.
   - P14 debe citar P13 (identidad de slips).
6. **Datos experimentales fuera del repo:** `exp22a`/`exp22b` (P9) y la tabla anti-aleatoriedad de P14. Hay que versionar script, semilla y CSV con sha256.
7. **Regla editorial para "≈":** todo valor aproximado debe ser un límite con cota de error rigurosa o una suma parcial con el corte escrito. P14 viola esto 4 veces.
8. **Etiquetas epistemológicas** (Teorema / Condicional / Heurístico / Empírico) en los enunciados. P13 lo hace bien (tex:112); copiarlo en P8, P9, P10 y P14.
9. **Asserts de cada cifra de tabla en el verifier.** Los errores de P9 (ζ), P10 (x_5^*), P11 (dígitos), P12 (U_82) y P14 (constantes) habrían sido detectados así.
10. **Declaración de uso de IA:** presente en todos; uniformar la redacción.

---

## Certificados a producir (resumen; detalle en cada archivo)

| Paper | Certificados |
|---|---|
| P8 | Manifiesto JSON del censo con sha256; g_2(294409) = +2 y extremos de g_2(n)/n exactos |
| P9 | Λ_2(P) (ya existen; commitear JSON); \|Z_cyc\| con el certificador algebraico (#188): x²−2, x²−3, x⁴−4x²+2 |
| P10 | Expansiones de SE_b en los testigos de nitidez 462/466, 517/521 y en b = 10^6+1 (a_6) |
| P11 | CF de x_10(2,3) incluyendo el PQ de 72 dígitos; ejemplo espejo b = 666 |
| P12 | Manifiestos JSON de tablas; CF de constantes límite si se publican |
| P13 | CF periódicas de √(p(p+2)) y √(p(p+4)) con el certificador algebraico; CF de δ_□ y (1−δ_□)/2 |
| P14 | CF de D_poly(Z≥3), D_poly(cuadrados) y Σ_Achilles 1/n vía forma cerrada; déficits de Borwein exactos; mantener V_d(P) y D_poly(P≥3) |

Todos con `verify_certificate(strict_maximal=True)` en el motor por defecto y con `force_stdlib()`, y los JSON commiteados junto al paper.

---

## OEIS: candidatos (comprobar existencia antes de enviar)

- **P14:**
  - Σ_Achilles 1/n = 0.06913206841581433836…;
  - D_poly(P≥3) = 1.15914256051465448527…;
  - D_poly(Z≥3) = 2.36097130234127516362…;
  - Σ_{m≥2} ε(m²) = 0.49161317055905920160…;
  - índice de ruptura de Borwein para k-casi-primos: 3, 13, 96, … (calcular k = 4, 5).
- **P12 / P11:** {n : λ(n) | n(n−1)}.
- **P10:** N_last^{(2)}(b) para b = 2..10 = 0, 7, 44, 251, 1100, …
- **P9:** sucesión M_d (periodo mínimo del ciclo de fases).
- **P8:** valores k de Chernick con g_2 > 0: 6, 100, 216, 370, … Equivale a "k par, 6k+1, 12k+1, 18k+1 primos y 2 cubo mod 18k+1".
- **P13:** ζ(3)/ζ(3/2) = 0.460139… y (1 − δ_□)/2 = 0.269930…

---

## Datos importantes que no estaban en los papers (para que los investigues)

1. **P8 — teorema nuevo y probado:** para todo Carmichael de 3 primos, g_2(pqr) = 8 − Σ f(pares) ≤ 2, con igualdad sii los tres pares son pseudoprimos base 2.
   - Para Chernick (6k+1)(12k+1)(18k+1): g_2 = 2 ⟺ k par y 2 cubo mod 18k+1.
   - Verificado: los 31 Carmichael de 3 primos < 3·10^6 cumplen la cota, y la igualdad sólo se da en 294,409. Entre los Chernick con k < 400, los positivos son exactamente k = 6, 100, 216 y 370.
2. **P14 — teorema nuevo (Weyl):** para X_k = {kα}, se cumple ρ1(c) → −2α(1−α) = −lim ArcTV y V_disk/π → 1/3 − α(1−α)/6. Para {k²α}, los límites son exactamente los i.i.d. (11/36, 1/3, −1/3). Esto prueba rigurosamente la "stealth order".
3. **P14:** los politopos del Teorema 1 son **politopos de cortes**: el hub-join es CUT(K_{1,1,k}) y el demihipercubo es CUT(C_s). El déficit de Borwein es un volumen de esquinas de simplex, el mismo mecanismo que el demihipercubo. La batería anti-aleatoriedad es von Neumann 1941 más Levene–Wolfowitz 1944: hay que citarlos.
4. **P14:** sesgo de Lemke Oliver–Soundararajan en (2/p_n): ρ1 = −0.146, −0.103 y −0.095 en N = 2·10³, 10⁵ y 10⁶. Por eso V_disk/π se queda en 0.409 y no llega a 5/12.
5. **P14:** forma cerrada de Achilles: Σ = (ζ(2)ζ(3)/ζ(6) − 1) + Σ_{k≥2} μ(k)(ζ(k) − 1).
6. **P11:** régimen espejo (b = 666, μ ≥ 2.16892; 43 + 994 bases) y patrón 27·a = 2^i 5^j − c en los PQ gigantes.
7. **P10:** a_6 − 2b ≈ 1049 + 5.5×10^5/b. Falta el umbral exacto B* (entre 10^5 y 10^6) y N_last^{(3)}(3) ≈ 2×10^8 exacto.
8. **P9:** fórmula de M_d (d par: 2·rad(d+1); d = 560 da 1122 = 2·561, con 561 Carmichael) y forma cerrada de Z_cyc para d impar.
9. **P12:** secuencia {n : λ(n) | n(n−1)} y búsqueda Lucas–Wieferich para M_{3,−2} hasta 10^9.
