# P9 — Retrospective Sigma–Delta Duality, Class-I Hyperuniformity of Root Carry Chains, and Zeta-Locked d-th Root Polygonal Stars

- PR #170 (`feat/paper9-sigmadelta-droot-stars` → qa, abierto), commit `2299c02`.
- Archivos: `paper9/sigmadelta-hyperuniformity-droot-stars.tex` (9 pp), `paper9/verify_paper9.py` y `paper9/README.md`.
- Compila sin warnings. El verifier da PASS en ambos motores.
- **Versión 2:** incorpora la verificación cruzada del equipo. Retiré tres falsas alarmas mías:
  - el teorema Σ∆ "condicional sin decirlo": thm:sigmadelta en tex:134 explicita todas sus hipótesis;
  - la fórmula de M_d "ausente para d impar": eq:Md en tex:322–328 da los tres casos 2R, R/2 y R;
  - Torquato 2018 "ausente": `\bibitem{To18}` está en tex:454.

---

## 1. Qué merece reconocimiento

- **Dualidad retrospectiva contractiva**, verificada en Fraction con residuo cero en 192 configuraciones (tex:125). Da inyectividad en r_0 y exponente de Lyapunov ln b.
- **Teorema Σ∆ con hipótesis de segundo orden explícitas** (tex:134):
  - S_e(ω) = (b² + 1 − 2b cos ω)/12;
  - ρ1(c) = (ρ1(u) − b)/(b² + 2).

  Unifica y generaliza P6.
- **Identidad de varianza** Var(W_L^{(b)}) = (b−1)²L/12 + b/6, exacta, con b = 1 como único punto hiperuniforme de Clase I.
- **Colapso IEEE-754 de 53 bits** en {kφ^{−1}} con b = 2: buen argumento a favor de la aritmética exacta.
- **Parte II:**
  - polinomios de bloque P_d(k) exactos (tex:277–297);
  - congruencia Φ_d(m);
  - fórmula completa del periodo mínimo M_d (eq:Md, tex:322–328), sin fallos para 2 ≤ d ≤ 200;
  - tricotomía de estrellas.

---

## 2. Detalles que pasaron desapercibidos / qué añadir o experimentar

1. **ζ(−1/d) está mal en la tabla (tex:362–366) para d = 6, 7, 8 y 560.**

   | d | Paper | Correcto |
   |---|---|---|
   | 6 | −0.370953 | −0.3707376572 |
   | 7 | −0.387143 | −0.3866427318 |
   | 8 | −0.399850 | −0.3990696689 |
   | 560 | −0.498186 | −0.4983622316 |

   - Causa exacta, según el equipo: `verify_paper9.py:831–833` ya tenía los valores correctos a 20 dígitos, pero la tabla del tex conservó aproximaciones antiguas. El caso d = 560 no tenía assert.
   - **Corrección:** generar la columna desde el verifier y añadir assert también para d = 560.
2. **tex:335 debe decir "≥", no "=".**
   - Se omitió el término + v_q(C(n−1, j−1)) ≥ 0.
   - Contraejemplo del equipo: n = 12, q = 3, j = 4 da v_3 = 6 ≠ 5.
3. **Hueco en la prueba de M_d para d ≡ 3 (mod 4)** (tex:343). Sólo se comprueba a = 2.
   - El argumento general cabe en una línea: n | 2M_n ⇒ 2^{a−1} | M_n ⇒ 2 | M.
   - Añádelo. La fórmula eq:Md en sí está completa.
4. **Columna Var(W_1000^{(2)}).**
   - No contradice el teorema: 83.67 es exacto. Pero con N = 10^4 y L = 1000 sólo hay R = 10 ventanas disjuntas, y el error estándar teórico es ≈ 39.4.
   - Medida del equipo: 79.32 ± 37.39 con N = 10^4, frente a 82.39 ± 3.69 con N = 10^6.
   - **Corrección:** reportar media ± EE y usar N = 10^6 (o más ventanas).
5. **Z_cyc ≠ 0 para d impar: hoy sólo es numérico, pero hay formas cerradas.**
   - Las encontró el equipo y las verifiqué en 30 casos con d < 200, sin ningún cero:
     - **|Z_cyc| = √q si d+1 = 2q, con q primo impar** (suma de Gauss cuadrática);
     - **|Z_cyc| = 2 sin(π/2^a) si d+1 = 2^a** (d = 3, 7, 15, …).
   - Z_cyc ≠ 0 está comprobado para todo d impar ≤ 999.
   - **Corrección:** convertirlo en proposición con prueba para esos dos casos y enunciar el caso general como observación verificada hasta 999, o probarlo factorizando en CRT.
6. **La prueba del escalado Θ(N^{(d−1)/(2d)})** de las estrellas es heurística. Etiquétala, o pruébala con suma por partes más una cota de van der Corput.
7. **Datos de las tablas desde `exp22b`, no versionado.** Mover script, semilla y salida al repo.
8. **Literatura** (comprobar con grep antes de añadir):
   - curlicues: Dekking–Mendès France 1981, Berry–Goldberg 1988, Sinai 2008, Cellarosi 2011;
   - Torquato–Stillinger 2003;
   - Sigma–Delta: Gray 1987 y Daubechies–DeVore 2003.
9. **Experimento:** espectro empírico de e_k por el método de Welch para u = {√p_k} y {kφ}, superpuesto a S_e(ω).
10. **Ruff:** 10 hallazgos más formato.

---

## 3. Calificaciones

| Corr. | Rig. | Nov./Atr. | Rel. | Pres. | Repr. | Global |
|---|---|---|---|---|---|---|
| 7.0 | 7.5 | 8.5 | 7.5 | 8.0 | 6.5 | **7.5** |

---

## 4. Qué mejorar en cada categoría

### Corrección — 7.0 → 9.5
**Por qué:** 4 valores de ζ(−1/d) desincronizados del verifier (tex:362–366) y una igualdad de valuación falsa (tex:335).

**Cómo:** columna generada por el verifier con assert para d = 560; "≥" más el término binomial.

**Nota esperada:** 9.5.

### Rigor — 7.5 → 9.5
**Por qué:**
- hueco en a ≥ 2 para d ≡ 3 (mod 4) (tex:343);
- Z_cyc ≠ 0 sólo numérico;
- escalado heurístico.

**Cómo:**
1. La línea n | 2M_n ⇒ 2 | M.
2. Proposición con las formas cerradas √q y 2 sin(π/2^a).
3. Etiquetar o probar el escalado.

**Nota esperada:** 9.5.

### Novedad / Atractivo — 8.5 → 9.0
**Por qué:** la dualidad y la hiperuniformidad de Clase I en carries son nuevas. Las estrellas caen en el área de curlicues sin que se delimite la novedad.

**Cómo:**
1. Comparar con Berry–Goldberg y Sinai.
2. Añadir las formas cerradas de |Z_cyc| (suma de Gauss), que son vistosas.

**Dirección:** raíces racionales m^{a/d}.

**Nota esperada:** 9.0.

### Relevancia — 7.5 → 8.0
**Por qué:** la hiperuniformidad y el noise shaping interesan fuera de la teoría de números, pero el paper no les habla.

**Cómo:** un párrafo con moduladores Σ∆ de primer orden reales y con el factor de estructura S(k) ~ k².

**Nota esperada:** 8.0.

### Presentación — 8.0 → 9.0
**Por qué:** dos partes casi independientes en 9 pp densas.

**Cómo:** mapa de resultados (o partir el paper en dos) y figuras de estrellas y haces.

**Nota esperada:** 9.0.

### Reproducibilidad — 6.5 → 9.5
**Por qué:**
- la tabla del tex no se genera desde el verifier (de ahí los ζ desincronizados);
- `exp22b` fuera del repo;
- varianza sin EE;
- ruff no pasa.

**Cómo:**
1. Tabla generada por script.
2. Versionar `exp22a/b`.
3. EE en la varianza.
4. Ruff.
5. Mover a `papers/sigmadelta-hyperuniformity-droot-stars/`.

**Nota esperada:** 9.5.

### Global — 7.5 → 9.1

---

## Readiness

- **qa:** tras ζ, "≥", la línea de tex:343 y versionar datos (1 día).
- **main:** después de P11–P13.
- **arXiv:** math.NT con cross-list math.DS.
- **Revista:** *Experimental Mathematics*.
- **OEIS** (comprobar existencia): M_d; expansión decimal de Λ_2(P).
- **JOSS:** no aplica.

## Certificados a producir (ceexp)

- Λ_2(P): ya existe; commitear los JSON.
- |Z_cyc| con el certificador algebraico (#188): x² − 2 (d = 3), x² − 3 (d = 5), x⁴ − 4x² + 2 (d = 7). En general, √q y 2 sin(π/2^a) son algebraicos con polinomio mínimo conocido.

## Datos importantes para investigar

1. Forma cerrada general de |Z_cyc| para d+1 = 2^a·u (combinación por CRT de los dos casos conocidos).
2. Colapso de 53 bits: ¿N_crit ≈ 53·ln 2/ln b para la divergencia en Model B? Es demostrable con el exponente de Lyapunov ln b ya probado.
