# P10 — Universal Modulo-2^k Expansions of k-Almost Prime Concatenation Constants and Non-Monotonic LCM Extinction

- PR #186 (`feat/us07-almost-prime-paper` → qa), commit `4e3549e`.
- Archivos: `papers/almost-prime-expansions-and-lcm-extinction/almost-prime-expansions-and-lcm-extinction.tex` (20 pp) y `verify_almost_primes.py`.
- Compila sin warnings. El verifier da PASS en ambos motores.
- Oráculo independiente: Engel, Pierce y CF con Fraction e intervalo [truncado, truncado + b^{−K}].

---

## 1. Qué merece reconocimiento

- **Universal Prefix Theorem:** (a_1..a_4) = (2^k, 3·2^{k−1}, 9·2^{k−2}, 5·2^{k−1}) para todo k ≥ 2. De esa observación simple salen formas cerradas mod 2^k para Pierce, Engel, Lüroth y CF. Es el tipo de resultado que un referee recuerda.
- **Floor–Ceiling Cascade Bifurcation Lemma** con umbrales nítidos y sus testigos de nitidez:
  - Pierce: b_4 = 2b+28 para b ≥ 466, y falla en b = 462 (tex:421);
  - Engel: a_5 = 2b+37 para b ≥ 521, y falla en b = 517 (tex:453).

  Confirmé a_5 − 2b = 37 para b ∈ {521, 1001, 2001, 5001, 10001, 20001, 10^5+1, 10^6+1, 10^7+1, 10^8+1}.
- **Prueba por esquinas** de polinomios afines en (m, θ) ∈ [0, M−1]×[0,1] (tex:228–232). Es una técnica rigurosa, mecánica y reutilizable.
- **Fórmula exacta de valuaciones:** v_p(L_n^{(k)}) = #{1 ≤ e ≤ k : p^e 2^{k−e} ≤ a_n} y log L_n^{(k)} = Σ_e ϑ((a_n/2^{k−e})^{1/e}). De ahí salen la extinción superlineal y el colapso de la dicotomía 2 < e < 3 para todo k.
- **Valores exactos e incondicionales de N_last^{(k)}(b)** con cotas efectivas (tex:609–616); por ejemplo N_last^{(2)} = 0, 7, 44, 251, 1100, …
- **Valle de Landau:** x_k^* = exp(e^{k−1}) y f_k^min con razón ≤ e/4 (tex:706–722). Los valores de f_k^min son correctos.

---

## 2. Detalles que pasaron desapercibidos / qué añadir o experimentar

1. **x_5^* está mal en la tabla (tex:806).**
   - Dice 3.46×10^23. El valor correcto es x_5^* = exp(e^4) = **5.148×10^23** (log10 = 23.7117).
   - Revisa la fila k = 6 (tex:807): x_6^* = exp(e^5) = **2.851×10^64** (log10 = 64.4550).
   - Valores de control: x_2^* = 15.154, x_3^* = 1618.2, x_4^* = 5.2849×10^8.
   - f_k^min (0.319911 para k = 5, 0.178096 para k = 6) es correcto.
   - Genera la columna desde el verifier con `math.exp(math.e**(k-1))` y añade un assert de 4 cifras.
2. **"a_6 ∼ 2b + 1048" (abstract tex:53 y tabla tex:108) es impreciso.**
   - El dígito exacto se estabiliza en **a_6 = 2b + 1049**: lo verifiqué en b = 10^6+1, 10^7+1 y 10^8+1.
   - Para b finito la corrección es grande y decrece como ≈ 5.5×10^5/b:

     | b | a_6 − 2b |
     |---|---|
     | 1001 | 2177 |
     | 2001 | 1416 |
     | 5001 | 1170 |
     | 10001 | 1106 |
     | 20001 | 1076 |
     | 100001 | 1054 |
     | ≥ 10^6+1 | 1049 |

   - Esto explica el valor "raro" en b = 10001.
   - **Escribe:** 1/ξ_6 = 2b + c_0 + c_1/b + O(b^{−2}) con c_0 ∈ (1048, 1049) y c_1 explícitos, obtenidos de la expansión con 7–8 dígitos en base b. Da también el umbral exacto B* a partir del cual a_6 = 2b + 1049 (está entre 10^5 y 10^6), con el mismo método de esquinas que usas para a_5.
3. **Dos conteos de intervalos difieren en uno** respecto al recuento (28 vs 29 y 9 vs 10). Fija la convención (extremos inclusivos o no) en el texto, recuenta con el verifier y añade un assert.
4. **θ = O(1/b) falta en las pruebas.**
   - El ansatz tex:168 sólo usa 0 < θ < 1. Los argumentos de profundidad ≥ 3–5 necesitan de hecho θ = a_5^{(k)}/b + O(b^{−2}); para semiprimos, θ ≈ 14/b.
   - Enúncialo como lema, θ ∈ (a_5/b, (a_5+1)/b) para b > a_6, y úsalo explícitamente donde se acotan los términos de orden b^{−4}.
5. **Los puntos de re-extinción (Fase III) son heurísticos:** se apoyan en la asintótica f_k. Hazlos efectivos con cotas explícitas de ϑ (Rosser–Schoenfeld 1962; Dusart 2018) o etiquétalos "heurístico" en el enunciado.
6. **Experimento: N_last^{(3)}(3) exacto.**
   - El valor ronda 2×10^8. Calcúlalo con criba segmentada de Ω(n) = 3 hasta ~3×10^8.
   - Con la fórmula de valuaciones, log L_n sólo cambia en los a_n de la forma p^e 2^{k−e}. Basta evaluar log L_n − n ln b en float con cota de error rigurosa, sin big-int completo.
   - Demostrar también N_last^{(3)}(2) = 0 con la cota de Abel extendida.
7. **Ruff:** 4×B023 en el verifier (funciones definidas dentro de un bucle que capturan la variable del bucle por referencia). **Revisa que no sea un bug real:** si esas closures se invocan después del bucle, todas ven el último valor. Además UP035, EXE001, I001 y formato.
8. **Referencias ausentes:**
   - Landau 1909, *Handbuch*: asintótica de k-casi-primos;
   - Sathe 1953–54 y Selberg 1954, *J. Indian Math. Soc.* 18: uniformidad en k;
   - Hanson 1972, *Canad. Math. Bull.* 15: lcm(1..n) < 3^n;
   - Nair 1982, *Amer. Math. Monthly* 89: lcm(1..n) ≥ 2^n;
   - Rosser–Schoenfeld 1962, *Illinois J. Math.* 6;
   - Dusart 2018, *Ramanujan J.* 45;
   - Shallit 1986, *Fibonacci Quart.* 24: teoría métrica de Pierce;
   - Galambos 1976, LNM 502.

---

## 3. Calificaciones

| Corr. | Rig. | Nov./Atr. | Rel. | Pres. | Repr. | Global |
|---|---|---|---|---|---|---|
| 7.5 | 7.5 | 8.5 | 7.5 | 7.5 | 8.0 | **7.8** |

---

## 4. Qué mejorar en cada categoría

### Corrección — 7.5 → 9.5
**Por qué:**
- x_5^* erróneo (y probablemente x_6^*);
- a_6 enunciado como "∼ 2b+1048" cuando el valor estabilizado es 2b+1049;
- dos conteos con error por uno.

**Cómo:** generar todas las cifras de tablas desde el verifier con asserts, enunciar a_6 = 2b + 1049 para b ≥ B* y fijar la convención de conteo.

**Nota esperada:** 9.5.

### Rigor — 7.5 → 9.0
**Por qué:** θ se usa con más precisión de la que se prueba; la Fase III es heurística sin etiqueta; a_6 no tiene umbral demostrado.

**Cómo:**
1. Lema de θ.
2. Umbral B* para a_6 por el método de esquinas.
3. Fase III efectiva con Dusart, o etiquetada.
4. Revisar B023.

**Nota esperada:** 9.0.

### Novedad / Atractivo — 8.5 → 8.5 (+ direcciones)
**Por qué:** el prefijo universal y la cascada son genuinamente nuevos. La parte LCM generaliza bien el resultado clásico.

**Cómo mantener el 8.5 y abrir camino al 9:**
1. Generalizar el prefijo universal a la familia ω(n) = k (primos distintos), donde el prefijo lo controlan los primoriales.
2. Estudiar la familia "Ω(n) = k y n impar", donde el primo mínimo es 3. ¿Aparece un prefijo universal mod 3^k?

**Nota esperada:** 8.5 (9.0 con una de las dos direcciones).

### Relevancia — 7.5 → 8.0
**Por qué:** las expansiones de Pierce, Engel y Lüroth de constantes de concatenación interesan a un nicho.

**Cómo:** conectar con la teoría métrica (Shallit; Erdős–Rényi–Szüsz). Los dígitos de estas constantes son atípicos respecto a la ley métrica, y cuantificar esa atipicidad (crecimiento de a_n frente a e^n típico) atrae a la comunidad de expansiones.

**Nota esperada:** 8.0.

### Presentación — 7.5 → 8.5
**Por qué:** son 20 pp con dos papers en uno (expansiones y LCM), y el abstract supera las 25 líneas.

**Cómo:**
1. Considerar partir en P10a (expansiones) y P10b (LCM extinción). Si no, abstract ≤ 250 palabras y un mapa de resultados.
2. Las pruebas por esquinas, a un apéndice con la tabla de polinomios.

**Nota esperada:** 8.5.

### Reproducibilidad — 8.0 → 9.5
**Por qué:** el verifier pasa, pero hay cifras de tabla que no comprueba (x_k^*) y un posible bug latente (B023). Falta README.

**Cómo:** asserts para cada cifra de tabla, README, CI, `ruff check --fix && ruff format` y manifiesto JSON.

**Nota esperada:** 9.5.

### Global — 7.8 → 8.8

---

## Readiness

- **qa:** tras los fixes de Corrección y la revisión de B023 (un día).
- **main:** después de P11–P13.
- **arXiv:** math.NT.
- **Revista:** *Integers* o *Journal of Integer Sequences*. Si se parte, la mitad LCM encaja en *Experimental Mathematics*.
- **OEIS** (comprobar existencia):
  - N_last^{(2)}(b) para b = 2..10 (0, 7, 44, 251, 1100, …);
  - umbrales nítidos de Pierce y Engel para SE_b;
  - n_re^{(k)} de la tabla tex:796–807 como secuencia en k.
- **JOSS:** no aplica. Si los iteradores de Pierce, Engel y Lüroth con intervalos viven en ceexp, el paper sirve como ejemplo de uso en la documentación de la librería.

## Certificados a producir (ceexp)

- Expansiones certificadas (Pierce, Engel, Lüroth, CF) de SE_b en los testigos de nitidez b = 462/466 (Pierce) y 517/521 (Engel), y en b = 10^6+1 para a_6. Usar `strict_maximal=True` en ambos motores.
- AP_b^{(k)} para k = 2..4 en una base representativa.

## Datos importantes para investigar

1. El umbral exacto B* de a_6 = 2b + 1049 y la constante c_1 ≈ 5.5×10^5 de la corrección 1/b.
2. N_last^{(3)}(3) exacto (≈ 2×10^8).
3. ¿Los B023 del verifier están enmascarando alguna verificación que en realidad no se ejecuta con los valores esperados?
