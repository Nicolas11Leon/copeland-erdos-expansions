# P11 — Transcendence and Giant Partial Quotients of Multiplicative Fibonacci Concatenations

- PR #185 (`feat/us08-mult-fib-paper` → qa), commit `c29bcd2`.
- Archivos: `papers/multiplicative-fibonacci-concatenations/multiplicative-fibonacci-concatenations.tex` (911 líneas, 19 pp) y `verify_mult_fib.py`.
- Compila sin warnings. El verifier da PASS en ambos motores.
- Oráculos independientes: `p11_check.py` a `p11_check4.py`. **Todos los números verificados**, salvo los listados abajo.

---

## 1. Qué merece reconocimiento

- **Denominador reducido exacto:** la telescopización de R_n da el denominador reducido de las aproximaciones. Es raro en constantes de concatenación y es la base de todo lo demás.
- **Clasificación por regímenes** mediante c_D, λ_r y ρ, con:
  - Roth/Ridout para trascendencia;
  - Gelfond–Schneider donde corresponde;
  - el criterio de Legendre para certificar que los R_n son convergentes.

  La cadena de razonamiento es correcta y verificable.
- **Cocientes parciales gigantes certificados.** Mis CF certificadas (Euclides paralelo con intervalo) coinciden en todos los casos tabulados.
- **Resultados nítidos y comunicables:**
  - asimetría decimal 2-vs-5;
  - umbral "prime base b = q con m_1 = 2 es Roth-trascendente para q ≥ 17" (2^{3φ−1} ≈ 14.4611, falla q = 13; tex:174).
- **Mediante anidado R*_n y familia complementaria:** buena idea para producir más convergentes certificables.

---

## 2. Detalles que pasaron desapercibidos / qué añadir o experimentar

1. **El PQ de n = 18 tiene 72 dígitos, no 71.** Es a_863 de x_60(2,3), confirmado por el equipo. Corrígelo en texto y tabla, y añade en el verifier `assert len(str(a)) == 72`.
2. **Falta el régimen espejo (m_1-extinto).**
   - El paper cubre la extinción de un primo, λ_q < 0 < λ_p (tex:164, 561). No cubre el caso espejo, en el que se extingue el lado asociado a m_1.
   - Fórmula: **c_D = 1 − α ln p/ln b − ln q/(φ ln p + φ² ln q)**.
   - Ejemplo b = 666 = 2·3²·37, con (p, q, α) = (2, 3, 1): c_D = 1 − 0.106617 − 0.274808 = **0.618575**. Da μ ≥ **2.16892** > 2, así que es trascendente por Roth.
   - Familia b = 18M (37 ≤ M ≤ 163, gcd(M, 6) = 1): **43 bases, todas Roth**.
   - Con (α, β) = (1, 3), es decir b = 54M: **994 bases**.
   - Añádelo como régimen (5) con la misma maquinaria de λ_r: la prueba es simétrica.
3. **Las etiquetas b = 12 y b = 90 no encajan en la familia (1).** 12 = 2²·3 y 90 = 2·3²·5. Generaliza la familia (1) a b = p^α q^β M con gcd(M, pq) = 1 y reetiqueta la tabla.
4. **El remark de invariancia mod-inverso queda subsumido por P12:** invariancia universal ⟺ λ(n) | n(n−1). Cita P12 y reduce el remark a una línea.
5. **Etiquetas inconsistentes:** "Prime base b" en una tabla y "Single-prime" en el teorema (tex:164, 170–174). Unifica la nomenclatura en tabla, teorema y prueba (tex:561, 571).
6. **N_0 no es explícito** (tex:392: "Fix n ≥ N_0").
   - Hazlo efectivo: una cota explícita en términos de λ_r y de las constantes O(1) de v_r(w_k) = λ_r L_k + O(1), o al menos su valor para cada base tabulada.
   - Así "para todo n ≥ N_0" se completa con una verificación finita del resto.
7. **Patrón en los cocientes parciales:**
   - a_59 = (2^9·5^8 − 11)/27;
   - a_77 = (2^19·5^15 − 70)/27;
   - es decir, 27·a = 2^i·5^j − c.

   Ambos son cocientes de **x_60(2,3)** (base 60 = 2²·3·5), no de base 10. Probablemente vienen de la interacción entre la base 60 y el bloque 3³ de la telescopización. Investigar si todos los PQ gigantes de x_60(2,3) tienen esta forma.
8. **Experimento:** exponente de irracionalidad empírico. A partir de las CF certificadas, tabular log q_{n+1}/log q_n en los PQ gigantes y compararlo con la cota inferior μ ≥ … del teorema. Diría cuán cerca de la verdad está la cota de Roth/Ridout.
9. **Referencias ausentes:**
   - Mahler 1937, "Arithmetische Eigenschaften einer Klasse von Dezimalbrüchen", *Proc. Akad. Amsterdam* 40. Es la trascendencia de concatenaciones: antecedente directo.
   - Amou 1991, *J. Number Theory* 37, 231–241.
   - Bugeaud–Kim 2019, *Trans. AMS* 371, 3281–3308: exponentes de irracionalidad de números sturmianos, relevante por la estructura de Fibonacci.
   - Nishioka 1996, *Mahler Functions and Transcendence*, LNM 1631.
10. **Ruff:** 4 hallazgos (2 RUF100, PLR1730, EXE001) más formato.

---

## 3. Calificaciones

| Corr. | Rig. | Nov./Atr. | Rel. | Pres. | Repr. | Global |
|---|---|---|---|---|---|---|
| 8.5 | 8.0 | 9.0 | 8.0 | 8.0 | 9.0 | **8.4** |

---

## 4. Qué mejorar en cada categoría

### Corrección — 8.5 → 9.5
**Por qué:** el conteo de dígitos de n = 18 está mal (72 y no 71), y las etiquetas de b = 12 y b = 90 no corresponden a la familia que dicen.

**Cómo:** corregir ambas cosas y añadir asserts de número de dígitos y de pertenencia a la familia en el verifier.

**Nota esperada:** 9.5.

### Rigor — 8.0 → 9.5
**Por qué:** N_0 no es efectivo, así que el resultado "para todo n" depende de una constante no calculada. Además, el régimen espejo falta en la clasificación, que por tanto no es exhaustiva aunque se presenta como tal.

**Cómo:**
1. N_0 explícito.
2. Añadir el régimen (5).
3. Probar que los regímenes (1)–(5) cubren todo (m_1, m_2, b) salvo un conjunto explícito de casos frontera (λ_r = 0).

**Nota esperada:** 9.5.

### Novedad / Atractivo — 9.0 → 9.5
**Por qué:** el denominador exacto y los PQ gigantes certificados son lo mejor de la tanda en novedad.

**Cómo:** añadir el régimen espejo (b = 666 es un ejemplo muy vistoso) y el patrón 27·a = 2^i 5^j − c.

**Dirección:** concatenaciones de sucesiones de Lucas multiplicativas generales (m_1^{U_n} m_2^{U_{n+1}}). ¿El exponente de irracionalidad depende sólo del número de Pisot dominante?

**Nota esperada:** 9.5.

### Relevancia — 8.0 → 8.5
**Por qué:** dialoga con la línea Mahler–Amou–Bugeaud sin citarla, y un referee de trascendencia lo notará de inmediato.

**Cómo:** citar las 4 referencias y situar el resultado: "primer cálculo exacto de denominadores para concatenaciones de crecimiento doble-exponencial".

**Nota esperada:** 8.5.

### Presentación — 8.0 → 9.0
**Por qué:** 19 pp, con 4 regímenes y etiquetas inconsistentes.

**Cómo:**
1. Una tabla resumen "régimen → condición → conclusión → ejemplo".
2. Nomenclatura única.
3. Figura de c_D en función de ln b, con las regiones Roth / no Roth.

**Nota esperada:** 9.0.

### Reproducibilidad — 9.0 → 9.5
**Por qué:** todo reproduce. Faltan README, CI y ruff.

**Cómo:**
1. README.
2. CI.
3. Ruff.
4. JSON de certificados de las CF de x_10(2,3) y de los PQ gigantes, commiteados.

**Nota esperada:** 9.5.

### Global — 8.4 → 9.3

---

## Readiness

- **qa:** sí, tras los puntos 1, 3, 5 y 6 (un día). El régimen espejo (punto 2) puede ir en la misma ronda o como sección añadida antes de arXiv.
- **main:** candidato a v1.8.0 después de P12 y P13.
- **arXiv:** math.NT, tercero de la tanda.
- **Revista:** *Journal de Théorie des Nombres de Bordeaux* o *Integers*. Con el régimen (5) y la clasificación exhaustiva, *Acta Arithmetica* es alcanzable.
- **OEIS** (comprobar existencia):
  - dígitos y CF de x_10(2,3);
  - sucesión de los índices n donde aparece un PQ gigante;
  - número de dígitos de los PQ gigantes.
- **JOSS:** no aplica.

## Certificados a producir (ceexp)

- CF certificada de x_60(2,3) hasta incluir a_863 (el PQ de n = 18, 72 dígitos) y de las demás constantes tabuladas, con `strict_maximal=True` en ambos motores. Hash `ceexp:terms:v1` en el JSON.
- Certificado del ejemplo espejo b = 666: CF hasta el primer PQ gigante.

## Datos importantes para investigar

1. El régimen espejo (b = 666; 43 + 994 bases): verificar la fórmula de c_D en varias familias (p, q, α, β).
2. El patrón 27·a = 2^i 5^j − c en los PQ gigantes de x_60(2,3).
3. Exponente de irracionalidad empírico frente a la cota del teorema.
