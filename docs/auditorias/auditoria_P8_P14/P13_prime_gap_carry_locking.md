# P13 — Prime-Gap Root Carry-Locking and Square-Freezing Dichotomies

- PR #183 (`feat/us10-prime-gap-paper` → qa), commit `76cb5b3`.
- Archivos: `papers/prime-gap-root-carry-locking/prime-gap-root-carry-locking.tex` (894 líneas, 18 pp) y `verify_root_carry_locking.py` (726 líneas).
- Compila sin warnings. El verifier da PASS en ambos motores.
- Oráculo independiente: `p13_check.py`. **Todos los números del paper reprodujeron exactamente.**

---

## 1. Qué merece reconocimiento

- **Disciplina epistemológica explícita (tex:112):** separa teoremas incondicionales, condicionales (RH, Cramér–Gallagher) y heurísticos. Es el modelo que deberían copiar P8, P9, P10 y P14.
- **Análisis exacto de √(ab) con gap par:**
  - δ(m,h) = h²/(2m) + R(m,h) con cotas bilaterales;
  - umbrales exactos para ⌊√(ab)⌋ = m−1 y para a_1 = 1;
  - a_2 = ⌈2m/h²⌉ − 2 en forma cerrada.
- **Richaud–Degert selecciona primos gemelos de forma única:** √(p(p+2)) = [p; 1, 2p]. Para primos cousin, el periodo de longitud 6 queda explícito. Es elegante y fácil de comunicar.
- **Identidad de deslizamiento Z(N) = ⌈Σ ε_k⌉,** acoplada al segundo momento de gaps. Muestra una escalera de resultados honesta:
  - Peck, incondicional (tex:391);
  - Selberg, bajo RH (tex:373);
  - Cramér–Gallagher, conjetural (tex:375).

  La discusión de la razón 2 entre 1/8 y 1/16 (tex:451) es fina.
- **Ley límite de {√a^pow}:** δ_□ δ_0 + (1−δ_□)λ con δ_□ = ζ(3)/ζ(3/2) ≈ 0.460139, probada incondicionalmente vía n = a²b³ y Weyl. Además:
  - Achilles se equidistribuye;
  - la tasa de carries es (1 − δ_□)/2 ≈ 0.269930 con velocidad O(N^{−1/3});
  - la racha máxima de cuadrados entre potentes es 3 (2√2 < 3).

---

## 2. Detalles que pasaron desapercibidos / qué añadir o experimentar

1. **Atribución a Besicovitch en el abstract (tex:50).**
   - El texto dice "Besicovitch's theorem yields the exact phase-slip identity". La identidad Z(N) = ⌈Σε⌉ es telescópica y elemental, porque Σc_k = Σx_k − r_N.
   - Besicovitch (independencia lineal de √ de libres de cuadrados) sólo garantiza que Σε no es entero, para que el techo sea exacto y no haya empate.
   - **Reescribir:** "the phase-slip identity holds exactly; Besicovitch's theorem guarantees that Σε_k is never an integer". El nombre del ítem en tex:307 y su uso en tex:328 están bien.
2. **Límite de ρ̂ y cortes de lag que sólo valen en el modelo.** Cualquier valor límite o corte de lag que provenga del modelo aleatorio (Cramér) y no de un teorema debe llevar la etiqueta "modelo" o "conjetura" en el enunciado, no sólo en el texto.
3. **El conteo 95,313 incluye n = 1.**
   - 1 = 1²·1³ es potente por convención (OEIS A001694).
   - Decide la convención (a_1^pow = 1 o 4) y úsala igual en tablas, conteos y en la tasa de carries.
4. **Citas que hay que comprobar:**
   - exponente 23/18: creo que su fuente es Heath-Brown, "The differences between consecutive primes III", *J. London Math. Soc.* (2) 20 (1979) 177–178, no HB82 (que es pair correlation, *Acta Arith.* 1982);
   - Peck: tesis de Oxford (1996) y versión publicada; pon la referencia exacta;
   - Selberg 1943 (*Arch. Math. Naturvid.* 47, 87–105) necesita entrada bibliográfica propia: tex:373 lo cita sólo como "cf. HB82";
   - añadir Bateman–Grosswald 1958 (*Illinois J. Math.* 2, 88–98) para el conteo de potentes;
   - añadir Besicovitch 1940 (*J. London Math. Soc.* 15, 3–6) si no está.
5. **Experimento:** graficar Z(N)/(log p_N)² hasta N = 10^9 frente a 1/8 (Cramér–Gallagher) y la cota 1/16 (Cauchy–Schwarz). La razón 2 de tex:451 merece una figura.
6. **Experimento:** la velocidad O(N^{−1/3}) de la tasa de carries en potentes. Ajustar la constante ζ(2/3)/ζ(2) contra datos hasta 10^12 en log-log.
7. **Ruff:** 9 hallazgos (4 PLR1730, 2 RUF046, EXE001, I001) más formato.

---

## 3. Calificaciones

| Corr. | Rig. | Nov./Atr. | Rel. | Pres. | Repr. | Global |
|---|---|---|---|---|---|---|
| 9.0 | 8.5 | 8.5 | 8.0 | 8.5 | 9.0 | **8.6** |

---

## 4. Qué mejorar en cada categoría

### Corrección — 9.0 → 9.8
**Por qué:** no encontré números erróneos. Lo que resta es la atribución a Besicovitch (tex:50) y la ambigüedad del conteo 95,313.

**Cómo:** reescribir la frase del abstract y fijar la convención de n = 1 en todo el paper. Añade un assert en el verifier: `count_powerful(X) == 95313` con la convención declarada.

**Nota esperada:** 9.8.

### Rigor — 8.5 → 9.5
**Por qué:** algunos límites y cortes de lag que provienen del modelo aparecen sin etiqueta en los enunciados. La prueba de la velocidad O(N^{−1/3}) usa la asintótica de Bateman–Grosswald, pero no cita el término de error que necesita.

**Cómo:**
1. Etiqueta [Modelo] o [Conjetura] en cada enunciado afectado.
2. Citar Bateman–Grosswald con el término secundario: #pow(x) = (ζ(3/2)/ζ(3))x^{1/2} + (ζ(2/3)/ζ(2))x^{1/3} + o(x^{1/6}), donde ζ(2/3) < 0. Indicar qué error se usa en la prueba de O(N^{−1/3}).
3. En la identidad de slips, escribir la prueba telescópica en 3 líneas y aislar el papel de Besicovitch.

**Nota esperada:** 9.5.

### Novedad / Atractivo — 8.5 → 9.0
**Por qué:** la dicotomía "carry-locking / square-freezing" es original. Las fracciones continuas de √(p(p+2)) son clásicas (Richaud–Degert) y la novedad está en el uso.

**Cómo:** declarar qué es clásico (las CF de Richaud–Degert) y qué es nuevo (selección única de gemelos, acoplamiento con el segundo momento).

**Dirección:** extender a productos de k primos consecutivos (√ de p_k p_{k+1} p_{k+2} p_{k+3}) y a raíces cúbicas de p_k p_{k+1} p_{k+2}. ¿Aparece la misma dicotomía con el tercer momento de gaps?

**Nota esperada:** 9.0.

### Relevancia — 8.0 → 8.5
**Por qué:** conecta con un problema central (momentos de gaps de primos), pero no lo vende.

**Cómo:** un párrafo que diga que Z(N) es un observable del segundo momento de gaps calculable sin conocer los gaps. Puede servir como test numérico de Cramér–Gallagher a escalas grandes, porque basta una suma de raíces.

**Nota esperada:** 8.5.

### Presentación — 8.5 → 9.0
**Por qué:** el abstract es largo (dos párrafos densos) y el título no deja ver las dos mitades.

**Cómo:** abstract ≤ 250 palabras. Una figura con Z(N) frente a log² p_N y las tres curvas (Peck, RH, Cramér–Gallagher).

**Nota esperada:** 9.0.

### Reproducibilidad — 9.0 → 9.5
**Por qué:** todo reproduce, pero falta README, CI y ruff.

**Cómo:** README, entrada en compile-papers y verify-research, `ruff check --fix && ruff format`, y manifiesto JSON con hashes de las tablas.

**Nota esperada:** 9.5.

### Global — 8.6 → 9.2

---

## Readiness

- **qa:** SÍ, tras los fixes de redacción (Besicovitch, etiquetas, conteo y citas). Es menos de medio día.
- **main:** candidato a la próxima release (v1.8.0) junto con P12.
- **arXiv:** el primero de la tanda; math.NT.
- **Revista:** *Experimental Mathematics* o *Integers*.
- **OEIS** (comprobar existencia):
  - δ_□ = ζ(3)/ζ(3/2) = 0.460139…;
  - tasa (1 − δ_□)/2 = 0.269930…;
  - Z(N) para la cadena Model A sobre p_k p_{k+1}, como secuencia de índices de slip.
- **JOSS:** no aplica.

## Certificados a producir (ceexp)

- Certificados de CF exactas periódicas de √(p(p+2)) y √(p(p+4)) para una muestra de primos. Usar el certificador algebraico de ceexp (#188): polinomio mínimo x² − p(p+2).
- CF certificadas de δ_□ y (1 − δ_□)/2 a ≥ 100 dígitos, con intervalo mpmath, `certify_rational_interval` y `strict_maximal=True` en ambos motores.

## Datos importantes para investigar

1. ¿Cuál es la tasa real de convergencia de Z(N)/(log p_N)² hacia 1/8? Mídela con N hasta 10^9–10^10.
2. La relación entre los índices de slip de Model A sobre p_k p_{k+1} y los gaps máximos (récords). ¿Cada slip ocurre cerca de un gap récord?
