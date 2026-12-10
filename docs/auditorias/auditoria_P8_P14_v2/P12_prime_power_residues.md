# P12 — Prime-Power Residue Conservation and GL2 Matrix Fermat Quotients

- PR #184 (`feat/us09-prime-power-paper` → qa), commit `efc9ec3`.
- Archivos: `papers/prime-power-residue-conservation/prime-power-residue-conservation.tex` (928 líneas, 18 pp) y `verify_prime_power_residues.py` (855 líneas).
- Compila sin warnings. El verifier da PASS en ambos motores.
- Oráculo independiente: `p12_check.py`. **Todas las tablas reprodujeron**, salvo U_84 y pequeñas diferencias de p_KS.

---

## 1. Qué merece reconocimiento

- **Organización de LTE y cocientes de Fermat como leyes de conservación** (Vandermonde/Lagrange) para N_b(p^r) y sus variantes. Material clásico reordenado en enunciados exactos y verificables.
- **Criterio CRT radical** y la transición de fase de N_b^{(1/2)}(p^r) en r = 2 (tex:328): se explica por qué la distribución cambia de golpe.
- **Extensión a GL2:**
  - matrices compañeras M_{P,Q};
  - descomposición del cociente de Fermat matricial en caso split/inert;
  - primos Lucas–Wieferich y Wall–Sun–Sun (ninguno ≤ 10,000 para Fibonacci, consistente con MR07).

  Es la parte más original del paper.
- **Tablas KS completas** (tex:339, 617, 795) con media, varianza, D_KS y p_KS por r y por familia. Reproduje media, varianza y D_KS.

---

## 2. Detalles que pasaron desapercibidos / qué añadir o experimentar

1. **tex:784: U_{84} debe ser U_{82}** (p = 83, M_{3,−2}).
   - Δ = P² − 4Q = 9 + 8 = 17 y (17/83) = (83/17) = (15/17) = (3/17)(5/17) = (−1)(−1) = +1, así que es caso split.
   - El rango de aparición divide p − (Δ/p) = 82; el índice correcto es 82.
2. **No se declara en el tex el método de p_KS.**
   - Mis p-values difieren sistemáticamente entre 0.002 y 0.008, aunque D_KS coincide.
   - Causa confirmada: verify_prime_power_residues.py:110 usa la serie asintótica de Kolmogorov con la corrección de Stephens (1970), z = (√n + 0.12 + 0.11/√n)·D_KS. Yo usé la distribución exacta de SciPy.
   - Ambos son válidos. Declara el método y cita Stephens 1970 en el caption de las tablas KS (tex:339, 617, 795).
3. **Referencias ausentes:**
   - Arnold 2006, "On the matricial version of Fermat–Euler congruences", *Japan. J. Math.* 1, 1–24. Es el antecedente directo de la parte GL2.
   - Zarelua 2008, *Proc. Steklov Inst. Math.* 263, 78–98: congruencias de trazas de potencias de matrices.
   - Heath-Brown 1996, "An estimate for Heilbronn's exponential sum": distribución de cocientes de Fermat.
   - Shparlinski 2011, "Character sums with Fermat quotients", *Q. J. Math.* 62.
   - OEIS A001220 (Wieferich) y A014127 (Mirimanoff base 3).
4. **Secuencia candidata nueva:** {n : λ(n) | n(n−1)}, con λ la función de Carmichael.
   - Es la condición de invariancia universal que también aparece en P11.
   - Contiene a todos los primos y números de Carmichael, y más.
   - Calcular los primeros 100 términos, separar los "no triviales" (ni primos ni Carmichael) y comprobar en OEIS.
5. **Experimento:** frecuencia de c_p(M_{P,Q}) = 0 frente a la heurística Σ 1/p ~ log log x para varias (P,Q). Extender la búsqueda Lucas–Wieferich a 10^9 usando la descomposición split/inert, que es más barata que la exponenciación matricial directa.
6. **Experimento:** distribución conjunta (c_p/p, q_p(b)/p) para comprobar la independencia asintótica que sugieren las tablas KS. Con un test 2D (Fasano–Franceschini o binning χ²) se mide la correlación real.
7. **Ruff:** 9 hallazgos (4 RUF059, 2 PLR1730, EXE001, RUF046, I001) más formato.

---

## 3. Calificaciones

| Corr. | Rig. | Nov./Atr. | Rel. | Pres. | Repr. | Global |
|---|---|---|---|---|---|---|
| 9.0 | 9.0 | 8.0 | 8.0 | 8.0 | 9.0 | **8.5** |

---

## 4. Qué mejorar en cada categoría

### Corrección — 9.0 → 9.8
**Por qué:** un índice erróneo (U_84 en lugar de U_82, tex:784). No hay más errores numéricos.

**Cómo:** corregirlo y añadir un assert en el verifier: rango de aparición de p = 83 en M_{3,−2} divide 82, con (17/83) = +1.

**Nota esperada:** 9.8.

### Rigor — 9.0 → 9.5
**Por qué:** las afirmaciones de uniformidad se basan en KS sin declarar el método en el tex. La hipótesis p ∤ QΔ ya figura en ambos teoremas GL2 (tex:656 y tex:737); en la versión 1 de esta auditoría dije lo contrario, y era una falsa alarma.

**Cómo:**
1. Declarar el método de Stephens en el tex.
2. Separar con etiquetas lo demostrado (las leyes exactas) de lo observado (uniformidad KS).

**Nota esperada:** 9.5.

### Novedad / Atractivo — 8.0 → 8.5
**Por qué:** la parte p-ádica escalar es clásica en el fondo (LTE, cocientes de Fermat). La parte GL2 es más nueva, pero existe la línea de Arnold y Zarelua, que no se cita.

**Cómo:** citar Arnold y Zarelua y decir con precisión qué añade P12: la descomposición split/inert del cociente matricial y las leyes de conservación.

**Dirección:** generalizar a GL_n con polinomio característico de grado n. El factor de Frobenius en p da la partición de casos según la factorización mod p.

**Nota esperada:** 8.5.

### Relevancia — 8.0 → 8.5
**Por qué:** las búsquedas de Wieferich, Wall–Sun–Sun y Lucas–Wieferich tienen comunidad activa, pero el paper no da una herramienta para ellas.

**Cómo:** convertir la descomposición en un algoritmo de búsqueda con complejidad explícita y un benchmark contra la exponenciación matricial directa.

**Nota esperada:** 8.5.

### Presentación — 8.0 → 9.0
**Por qué:** 18 pp con mucha tabla. La notación N_b, N_b^{(1/2)}, c_p y Q_p se acumula.

**Cómo:** tabla de notación, mover tablas secundarias a un apéndice y añadir un diagrama de flujo "escalar → matricial".

**Nota esperada:** 9.0.

### Reproducibilidad — 9.0 → 9.5
**Por qué:** todo reproduce, pero el p_KS depende de un método no fijado. Falta README, CI y ruff.

**Cómo:** fijar el método, README, CI (compile-papers y verify-research), ruff y manifiesto JSON de tablas.

**Nota esperada:** 9.5.

### Global — 8.5 → 9.1

---

## Readiness

- **qa:** SÍ, tras U_82, el método KS y las referencias (menos de medio día).
- **main:** candidato a v1.8.0 junto con P13.
- **arXiv:** math.NT, segundo de la tanda.
- **Revista:** *Research in Number Theory* o *Integers*. Con la generalización GL_n, *Journal of Number Theory*.
- **OEIS:** {n : λ(n) | n(n−1)} (comprobar). Primos p ≤ 10^4 con c_p(M_{P,Q}) = 0 para (P,Q) = (3,−2) y (1,−1), si no existen.
- **JOSS:** no aplica.

## Certificados a producir (ceexp)

- Manifiesto JSON con sha256 de cada tabla (tex:339, 617, 795) generado por el verifier.
- Si se reportan constantes límite (medias o varianzas teóricas irracionales), certificar su CF con `certify_rational_interval` y `strict_maximal=True` en ambos motores.

## Datos importantes para investigar

1. La secuencia {n : λ(n) | n(n−1)}: densidad, estructura de los términos no triviales y relación con los números de Carmichael (Korselt).
2. ¿Existe un análogo de Wall–Sun–Sun para M_{3,−2}? Es decir, primos con c_p = 0 en el caso inert hasta 10^9.
