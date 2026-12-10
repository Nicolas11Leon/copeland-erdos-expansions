# P10 — Universal Modulo-2^k Expansions of k-Almost Prime Concatenation Constants and Non-Monotonic LCM Extinction

- PR #186 (`feat/us07-almost-prime-paper` → qa), commit `4e3549e`.
- Archivos: `papers/almost-prime-expansions-and-lcm-extinction/almost-prime-expansions-and-lcm-extinction.tex` (20 pp) y `verify_almost_primes.py`.
- Compila sin warnings. El verifier da PASS en ambos motores.
- **Versión 2:** incorpora la verificación cruzada del equipo. Retiré tres falsas alarmas mías:
  - los 4×B023 son benignos: en verify_almost_primes.py:362–381 las lambdas capturan `tv=t5` por valor, r5 es constante y se ejecutan dentro del bucle;
  - "Fase III heurística": la existencia está probada incondicionalmente en thm:three-phase (tex:734–737); sólo los valores numéricos de x en tex:789–791 son asintóticos;
  - Na82, RS62, Sh86 y Ga76 ya están en la bibliografía.

  También corregí mi recomendación sobre a_6: el paper ya tenía el desarrollo en tex:454, y el error está en la conclusión.

---

## 1. Qué merece reconocimiento

- **Universal Prefix Theorem** (2^k, 3·2^{k−1}, 9·2^{k−2}, 5·2^{k−1}) para todo k ≥ 2, con formas cerradas mod 2^k para Pierce, Engel, Lüroth y CF.
- **Floor–Ceiling Cascade Bifurcation Lemma** con umbrales nítidos y testigos:
  - Pierce b_4 = 2b+28 para b ≥ 466, falla en 462 (tex:421);
  - Engel a_5 = 2b+37 para b ≥ 521, falla en 517 (tex:453). Confirmado hasta b = 10^8+1.
- **Prueba por esquinas** de polinomios afines en (m, θ) (tex:228–232), con asserts bivariados en el verifier.
- **Valuaciones exactas** v_p(L_n^{(k)}) y log L_n^{(k)} = Σ ϑ(…). De ahí salen la extinción superlineal y el colapso de 2 < e < 3.
- **Teorema de tres fases incondicional** (tex:734–737), con N_last exactos (tex:609–616).
- **Desarrollo asintótico explícito** de 1/e_5(SE_b) = 2b + 1048 + 543958/b + O(b^{−2}) (tex:454): permite calcular el umbral exacto de a_6.

---

## 2. Detalles que pasaron desapercibidos / qué añadir o experimentar

1. **Tabla del valle de Landau (tex:796–807).**

   | Fila | Dice | Correcto |
   |---|---|---|
   | x_4^* | 5.29×10^8 | 5.2849×10^8 (debe redondear a 5.28) |
   | **x_5^*** | 3.46×10^23 | **5.148×10^23** |
   | **x_6^*** | 1.96×10^64 | **2.851×10^64** |

   Los f_k^min son todos correctos. **Corrección:** generar la columna con `math.exp(math.e**(k-1))` desde el verifier más un assert.
2. **La conclusión sobre a_6 es incorrecta** (tex:53, 108, 454).
   - El desarrollo de tex:454 es correcto: 1/e_5 = 2b + 1048 + 543958/b + 282313074/b² + O(b^{−3}); el segundo orden lo calculó el equipo.
   - La conclusión "a_6 = 2b + 1048 + O(b^{−1})" está mal, porque Engel toma techo y el residuo es positivo.
   - **Para b ≥ B* = 544,477 se tiene a_6 = 2b + 1049 exactamente.** El umbral es nítido: b = 544,473 da 2b + 1050.
   - Verifiqué b = 544,469, 544,473, 544,477, 544,481 y 600,001. B* coincide con la raíz de b² − 543958b − 282313074 = 0 (≈ 544,476.9).
   - **Corrección:** enunciar "a_6(SE_b) = 2b + 1049 para todo b ≡ 1 (mod 4) con b ≥ 544,477, y esta cota es nítida", probado con el mismo método de esquinas. En el abstract y la tabla, sustituir "∼ 2b + 1048" por esa afirmación.
3. **Conteo de intervalos: 28 vs 29 y 9 vs 10.**
   - Causa exacta: verify_almost_primes.py:966–969 cuenta como 29.º el intervalo final abierto (7454, ∞). Dentro de [6100, 7453] hay 28 finitos. Para k = 3, b = 3: 9 finitos en [17, 86] más el 10.º abierto desde 87.
   - **Corrección:** escribir siempre "28 intervalos finitos más el intervalo final no acotado" (y lo análogo para 9 + 1).
4. **θ = O(1/b) no se enuncia.**
   - El ansatz tex:168 usa 0 < θ < 1. Las cotas de profundidad ≥ 3–5 usan de hecho θ ≈ a_5^{(k)}/b (≈ 14/b para semiprimos).
   - Enúncialo como lema, θ ∈ (a_5/b, (a_5+1)/b) para b > a_6, o muestra que basta 0 < θ < 1 en cada desigualdad.
5. **Valores numéricos de la Fase III (tex:789–791):** son aproximaciones asintóticas y deben marcarse así. La existencia de la Fase III está probada.
6. **Experimento:** N_last^{(3)}(3) exacto (≈ 2×10^8) con criba segmentada y la fórmula de valuaciones. Basta log L_n − n ln b con cota de error rigurosa.
7. **Referencias que siguen faltando** (comprobado con grep):
   - Sathe 1953–54 y Selberg 1954 (uniformidad en k);
   - Hanson 1972 (lcm < 3^n);
   - Dusart 2018 (cotas explícitas de ϑ).

   Landau 1909 puede quedar cubierto por Te15 (Tenenbaum).
8. **Ruff:** UP035, EXE001, I001 y formato. Los B023 son falsos positivos de ruff: silenciarlos con `# noqa: B023` y un comentario, o refactorizar con `functools.partial`.

---

## 3. Calificaciones

| Corr. | Rig. | Nov./Atr. | Rel. | Pres. | Repr. | Global |
|---|---|---|---|---|---|---|
| 7.5 | 8.0 | 8.5 | 7.5 | 7.5 | 8.5 | **7.9** |

---

## 4. Qué mejorar en cada categoría

### Corrección — 7.5 → 9.5
**Por qué:** x_5^* y x_6^* erróneos, x_4^* mal redondeado y la conclusión sobre a_6 falsa en tres lugares (tex:53, 108, 454).

**Cómo:** columna generada con assert; a_6 = 2b + 1049 para b ≥ 544,477 (nítido).

**Nota esperada:** 9.5.

### Rigor — 8.0 → 9.5
**Por qué:** el umbral de a_6 no está demostrado y θ se usa con más precisión de la enunciada.

**Cómo:** lema de θ y prueba por esquinas del umbral B*, que es el mismo patrón que el de a_5. Marcar como asintóticos los valores de tex:789–791.

**Nota esperada:** 9.5.

### Novedad / Atractivo — 8.5 → 9.0
**Por qué:** el prefijo universal y la cascada son nuevos.

**Cómo:** el umbral exacto B* = 544,477 es un dato muy citable, al estilo de 466 y 521; destacarlo.

**Direcciones:** la familia ω(n) = k (primoriales como prefijo) y "Ω(n) = k impar" (¿prefijo universal mod 3^k?).

**Nota esperada:** 9.0.

### Relevancia — 7.5 → 8.0
**Por qué:** las expansiones de Pierce, Engel y Lüroth de constantes de concatenación interesan a un nicho.

**Cómo:** cuantificar la atipicidad métrica de los dígitos (crecimiento de a_n frente a la ley típica de Erdős–Rényi–Szüsz y Shallit).

**Nota esperada:** 8.0.

### Presentación — 7.5 → 8.5
**Por qué:** 20 pp con dos papers en uno y un abstract de más de 25 líneas.

**Cómo:** abstract ≤ 250 palabras y mapa de resultados (o partir el paper); pruebas por esquinas a un apéndice; convención "finitos más no acotado" en los conteos.

**Nota esperada:** 8.5.

### Reproducibilidad — 8.5 → 9.5
**Por qué:** el verifier es sólido, pero no comprueba la columna x_k^* ni la afirmación sobre a_6. Ruff no pasa y falta README.

**Cómo:** asserts de x_k^* y de a_6 en b = 544,473 / 544,477; README; CI; ruff (con noqa en los B023).

**Nota esperada:** 9.5.

### Global — 7.9 → 9.0

---

## Readiness

- **qa:** tras x_k^*, a_6 y los conteos (medio día).
- **main:** después de P11–P13.
- **arXiv:** math.NT.
- **Revista:** *Integers* o *Journal of Integer Sequences*.
- **OEIS** (comprobar existencia):
  - N_last^{(2)}(b) = 0, 7, 44, 251, 1100, …;
  - umbrales 466, 521 y 544,477 como "umbral nítido de estabilización" por profundidad.
- **JOSS:** no aplica.

## Certificados a producir (ceexp)

- Expansiones certificadas de SE_b en los testigos de nitidez:
  - 462/466 (Pierce);
  - 517/521 (Engel a_5);
  - **544,473/544,477 (Engel a_6).**
- Usar `strict_maximal=True` en ambos motores.

## Datos importantes para investigar

1. ¿Hay un patrón en los umbrales nítidos por profundidad (466, 521, 544,477, …)? Calcular el siguiente (a_7 de Engel o b_6 de Pierce) con el mismo desarrollo asintótico y el método de esquinas.
2. N_last^{(3)}(3) exacto.
