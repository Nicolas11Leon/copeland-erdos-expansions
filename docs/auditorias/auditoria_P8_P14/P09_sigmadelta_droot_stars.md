# P9 — Retrospective Sigma–Delta Duality, Class-I Hyperuniformity of Root Carry Chains, and Zeta-Locked d-th Root Polygonal Stars

- PR #170 (`feat/paper9-sigmadelta-droot-stars` → qa, abierto), commit `2299c02`.
- Archivos: `paper9/sigmadelta-hyperuniformity-droot-stars.tex` (9 pp), `paper9/verify_paper9.py` y `paper9/README.md`.
- Compila sin warnings. El verifier da PASS en ambos motores.

---

## 1. Qué merece reconocimiento

- **Dualidad retrospectiva contractiva** r_k = Σ_{j=1}^M (c_{k+j} − u_{k+j}) b^{−j} + r_{k+M} b^{−M}, verificada en Fraction con residuo cero en 192 configuraciones (tex:125). Da inyectividad en r_0, exponente de Lyapunov ln b y unicidad dinámica pese al alfabeto redundante {0..b}. Es limpia y exacta.
- **Lectura Sigma–Delta:** e_k = c_k − u_k = b r_{k−1} − r_k es un modulador de ganancia b, con espectro S_e(ω) = (b² + 1 − 2b cos ω)/12 y ρ1(c) = (ρ1(u) − b)/(b² + 2). Unifica y generaliza P6.
- **Identidad de varianza de ventana** Var(W_L^{(b)}) = (b−1)²L/12 + b/6. Caracteriza b = 1 como único punto hiperuniforme de Clase I: resultado nítido y citable fuera de la teoría de números.
- **Colapso IEEE-754 de 53 bits** en {kφ^{−1}} con b = 2. Es un hallazgo metodológico valioso: justifica en un ejemplo concreto por qué hace falta aritmética exacta (ceexp).
- **Parte II:**
  - polinomios de bloque P_d(k) ∈ Q[k] exactos con prueba algebraica completa (tex:277–297);
  - congruencia Φ_d(m) ≡ −m^{d+1}/(d+1) − m/2 (mod 1);
  - tricotomía de estrellas (d par: estrellas antipodales; d impar: haces balísticos).

---

## 2. Detalles que pasaron desapercibidos / qué añadir o experimentar

1. **ζ(−1/d) está mal en la tabla (tex:362–366) para d = 6, 7, 8 y 560.**

   | d | Paper | Correcto (mpmath) |
   |---|---|---|
   | 6 | −0.370953 | **−0.3707376572** |
   | 7 | −0.387143 | **−0.3866427318** |
   | 8 | −0.399850 | **−0.3990696689** |
   | 560 | −0.498186 | **−0.4983622316** |

   - d = 2..5 son correctos.
   - Los errores van de 2×10^−4 a 8×10^−4 y crecen con d: típico de un Euler–Maclaurin de bajo orden o de una suma truncada.
   - Genera la columna con `mpmath.zeta(-mpf(1)/d)` y añade un assert de 6 decimales.
2. **La columna de varianza para b = 2 es ruido.**
   - La teoría da Var(W_L^{(2)}) = L/12 + 1/3 = **83.67** para L = 1000.
   - La columna empírica fluctúa porque hay pocas ventanas independientes.
   - Reporta media ± error estándar (o IC 95%) con R ventanas no solapadas, y elige R tal que el error relativo sea < 2%.
3. **Los datos de las tablas vienen de `exp22b`, que no está versionado.** Hay que mover script, semilla y salida al repo, en la carpeta del paper o en `experiments/` con README.
4. **El teorema Σ∆ es condicional sin decirlo.**
   - ρ1(c) = (ρ1(u) − b)/(b² + 2) y ρ_h(c) = ρ_h(u)/(b²+2) requieren estacionariedad débil de (u_k) y que r_{k−1} sea uniforme e independiente de (u_k, u_{k+1}). Hazlo hipótesis (H) explícita en el enunciado.
   - La prueba del escalado Θ(N^{(d−1)/(2d)}) es heurística: etiquétala, o pruébala con suma por partes más una cota de van der Corput.
5. **Z_cyc ≠ 0 para d impar es demostrable**, no sólo numérico.
   - Z_cyc es una suma de raíces de la unidad: un entero algebraico en Q(ζ_N).
   - Para d = 3, 5, 7, |Z| = √2, √3, √(2−√2) sugiere una forma cerrada tipo suma de Gauss. Calcúlala.
   - Alternativa: probar Z ≠ 0 por su norma o reduciendo módulo un primo de Q(ζ_N). Ver Lam–Leung 2000 sobre sumas nulas de raíces de la unidad.
6. **tex:335:** "v_q((m+q)^n − m^n) = …" debe ser **"≥"**. La valuación de una suma es ≥ al mínimo, y la igualdad requiere probar que el mínimo es único.
7. **La prueba del periodo mínimo M_d está incompleta en el caso de exponente a ≥ 2** (primos al cuadrado o más en d+1; por ejemplo d+1 = 8 o 9). Complétala.
   - Patrón observado: para d par, M_d = 2·rad(d+1): 6, 10, 14, 6 y 1122 = 2·561 para d = 2, 4, 6, 8, 560.
   - Para d impar el patrón difiere (M_3 = 2, M_5 = 3, M_7 = 2).
   - Enuncia la fórmula completa y pruébala.
8. **Literatura ausente:**
   - curlicues: Dekking–Mendès France 1981 (*J. reine angew. Math.* 329); Berry–Goldberg 1988 (*Nonlinearity* 1); Sinai 2008 (*Russian Math. Surveys* 63); Cellarosi 2011 (*Ann. IHP*);
   - hiperuniformidad: Torquato–Stillinger 2003 (*Phys. Rev. E* 68); Torquato 2018 (*Phys. Rep.* 745);
   - Sigma–Delta: Gray 1987 (*IEEE Trans. Commun.*); Daubechies–DeVore 2003 (*Ann. of Math.* 158).
9. **Experimento:** espectro empírico de e_k con el método de Welch para u = {√p_k} y {kφ}, superpuesto a S_e(ω). Si sale bien, es la figura más convincente del paper.
10. **Ruff:** 10 hallazgos (3 RUF046, 2 I001, 2 RUF059, PLR1730, EXE001, RUF100) más formato.

---

## 3. Calificaciones

| Corr. | Rig. | Nov./Atr. | Rel. | Pres. | Repr. | Global |
|---|---|---|---|---|---|---|
| 7.0 | 7.0 | 8.5 | 7.5 | 8.0 | 6.5 | **7.4** |

---

## 4. Qué mejorar en cada categoría

### Corrección — 7.0 → 9.5
**Por qué:** 4 valores de ζ(−1/d) erróneos (tex:362–366); una igualdad de valuación que debe ser desigualdad (tex:335).

**Cómo:** regenerar la columna con mpmath más assert; cambiar "=" por "≥" o probar el mínimo único; revisar toda cifra derivada de esos ζ (orientaciones 2πζ(−1/d) en figuras y texto).

**Nota esperada:** 9.5.

### Rigor — 7.0 → 9.0
**Por qué:** teorema Σ∆ con hipótesis implícitas; escalado heurístico; periodo con caso a ≥ 2 incompleto; Z_cyc ≠ 0 sólo numérico.

**Cómo:**
1. Hipótesis (H) explícitas.
2. Probar o etiquetar el escalado.
3. Completar M_d.
4. Prueba algebraica de Z_cyc ≠ 0.

**Nota esperada:** 9.0.

### Novedad / Atractivo — 8.5 → 9.0
**Por qué:** la dualidad retrospectiva y la hiperuniformidad de Clase I en cadenas de carries son nuevas. Las estrellas d-root caen en el área de curlicues, que tiene literatura, y la novedad (la fase global ζ(−1/d)) no está delimitada.

**Cómo:** comparar con Berry–Goldberg y Sinai y decir qué no se sabía.

**Dirección:** raíces racionales {m^{a/d}}. ¿La tricotomía depende de la paridad de d o de la de d/gcd(a, d)?

**Nota esperada:** 9.0.

### Relevancia — 7.5 → 8.0
**Por qué:** la hiperuniformidad y el noise shaping interesan a física y señales, pero el paper no les habla.

**Cómo:** un párrafo que compare con moduladores Σ∆ de primer orden reales (ganancia, dither) y con el factor de estructura S(k) ~ k² de la hiperuniformidad.

**Nota esperada:** 8.0.

### Presentación — 8.0 → 9.0
**Por qué:** dos partes casi independientes en 9 pp densas.

**Cómo:**
1. Valorar partir el paper en Parte I (Σ∆ e hiperuniformidad) y Parte II (estrellas). Si no, añadir un mapa de resultados.
2. Figuras de las estrellas d = 2, 4, 6 y los haces d = 3, 5, 7.

**Nota esperada:** 9.0.

### Reproducibilidad — 6.5 → 9.5
**Por qué:** datos de `exp22b` fuera del repo; varianzas sin barras de error; cifras de tabla sin assert; ruff no pasa.

**Cómo:**
1. Versionar `exp22a` y `exp22b` (script, semilla, CSV con sha256).
2. Barras de error.
3. Asserts de cada columna.
4. `ruff check --fix && ruff format`.
5. Mover `paper9/` → `papers/sigmadelta-hyperuniformity-droot-stars/`.

**Nota esperada:** 9.5.

### Global — 7.4 → 9.0

---

## Readiness

- **qa:** tras corregir ζ, la desigualdad de tex:335 y versionar los datos (1–2 días).
- **main:** después de P11–P13.
- **arXiv:** math.NT con cross-list math.DS.
- **Revista:** *Experimental Mathematics*. Si se parte, la Parte I podría ir a una revista de dinámica o física matemática (*Nonlinearity*), por la hiperuniformidad.
- **OEIS** (comprobar existencia):
  - sucesión M_d (periodo mínimo del ciclo de fases): 6, 2, 10, 3, 14, 2, 6, … para d = 2, 3, …;
  - expansión decimal de Λ_2(P) = Σ {√p_j} 2^{−j}.
- **JOSS:** no aplica.

## Certificados a producir (ceexp)

- Mantener las certificaciones de Λ_2(P) en las cinco expansiones (ya existen). Commitear los JSON.
- **Usar el certificador algebraico de ceexp v1.7.0 (#188)** para |Z_cyc| con d = 3, 5, 7, a partir de sus polinomios mínimos: x² − 2, x² − 3 y x⁴ − 4x² + 2 (este último para |Z| = √(2−√2)). Así se certifican exactamente los valores de la tabla.
- CF certificadas de ζ(−1/d) para los d tabulados, si se mantiene la columna.

## Datos importantes para investigar

1. La fórmula general de M_d (d par: 2·rad(d+1); d impar: ¿?) y por qué d = 560 (d+1 = 561 = 3·11·17, número de Carmichael) da M = 1122.
2. La forma cerrada de Z_cyc para d impar (¿suma de Gauss?).
3. El colapso de 53 bits: ¿a qué N exactamente empieza la divergencia para b = 2, 3, 4? Daría una "ley de pérdida de precisión" (N_crit ≈ 53 log 2/log b) que se puede probar.
