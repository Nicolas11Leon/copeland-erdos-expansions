# P8 — Möbius–Teichmüller Anti-Sequences of Modular Residue Operators

- PR #169 (`feat/paper8-mobius-teichmuller` → qa, abierto), commit `0046c8b`.
- Archivos: `paper8/mobius-teichmuller-anti-sequences.tex` (15 pp), `paper8/verify_paper8.py` y `paper8/README.md`.
- Compila sin warnings. El verifier da PASS en ambos motores.

---

## 1. Qué merece reconocimiento

- **Extracción exacta de dígitos p-ádicos:** g_b(p^r) = d_{r−1} p^{r−1} da los dígitos del representante de Teichmüller ω_p(b) ∈ Z_p^×, probado con la identidad LTE v_p(b^{p^r} − ω_p(b)) = v_p(b^{p−1} − 1) + r. Conecta un operador elemental (b^n mod n más Möbius) con la estructura de Z_p^×. Publicable por sí sola.
- **Casos frontera tratados explícitamente**, sin esconderlos: p = 2 (colapso de ω_2^{μ_2}(b) = −1 a +1) y p | b.
- **Detector de Wieferich incondicional** a_1 ≡ 2^{−1} q_p(b) (mod p), sin exigir p > b, y la identidad de desplazamiento d_1 ≡ b_1 + b_0 q_p(b), que explica todas las señales falsas con p < b. Es buena matemática y buena didáctica a la vez.
- **Censo exhaustivo:** 1,228 primos impares ≤ 10,000 × 5 bases, 6,136/6,136 comprobaciones exactas (tex:371, 390).
- **Pseudoprimos:** caracterización g_b(pq) = −b de pseudoprimos de Fermat para p > b, con taxonomía finita de falsos positivos para p ≤ b. Además, el Carmichael 294,409 = 37·73·109 tiene g_2 = +2 tras valores negativos hasta 50,000: un dato llamativo.
- **Identidad Dirichlet–Cesàro exacta a X finito,** verificada con Fraction, con extremos exactos de g_2(n)/n (tex:636–642).

---

## 2. Detalles que pasaron desapercibidos / qué añadir o experimentar

1. **q = 24883 no es primo: 24883 = 149·167.**
   - `verify_paper8.py:737–740` lo usa como contraejemplo de nitidez de "ord_p(b) | (q−1)" con b = 12 y p = 5 ("q divides 12^5 − 2"). Pero 12^5 − 2 = 248830 = 2·5·149·167.
   - Usa **q = 167** (n = 835 = 5·167, semiprimo genuino).
   - Añade un assert de primalidad (Miller–Rabin determinista propio o `sympy.isprime`) para toda constante declarada prima. Revisa también si el tex menciona 24883.
2. **745 = 5·149 es un falso positivo genuino para b = 12** (g_12(745) = −12, régimen p ≤ b). Inclúyelo en la taxonomía de falsos positivos si ésta pretende cubrir b = 12, o úsalo como ejemplo explícito de nitidez.
3. **μ_b = 1/2 es una conjetura de P4,** pero la ley (6) (promedio Dirichlet–Cesàro → (6/π²)μ_b) se presenta como ley exacta. La identidad a X finito sí es exacta; el límite depende de la conjetura. Etiquétalo "condicional a la Conjetura μ_b = 1/2 de P4".
4. **El censo (tab:wieferich-census, tex:371) omite p = 3 en las columnas.** Explica la exclusión por base en el caption (p | b sólo vale para b = 3) o incluye p = 3 donde corresponda.
5. **Frase de "overshoot" en §Cesàro.** En la ronda anterior marqué que una frase cualitativa sobre el sobrepaso de los promedios de Cesàro no cuadra con tab:cesaro. No la re-verifiqué en esta pasada.
   - Contrasta cada frase cualitativa de §Cesàro (tex:644–646) con las filas tex:657–661.
   - Ejemplo: el porcentaje de negativos pasa de 14.302% en X = 10^3 a 16.034% en X = 10^5, es decir, crece. Si el texto dice que decrece o se estabiliza, corrígelo.
6. **Por qué 294,409 da g_2 = +2: teorema demostrable que falta en el paper.** Lo derivé y lo verifiqué.
   - Para todo Carmichael de 3 primos n = pqr, como 2^n ≡ 2 (mod n) y 2^p ≡ 2 (mod p), la inversión de Möbius da exactamente **g_2(pqr) = 8 − [f(pq) + f(pr) + f(qr)]**, con f(m) = 2^m mod m.
   - Además **f(pq) ≥ 2 siempre**, con igualdad sii pq es pseudoprimo base 2:
     - f(pq) ≠ 0 porque pq es impar;
     - f(pq) = 1 es imposible: forzaría 2^q ≡ 1 (mod p) y 2^p ≡ 1 (mod q), es decir q | p−1 y p | q−1, lo cual es contradictorio.
   - Corolario limpio: **g_2(pqr) ≤ 2 para todo Carmichael de 3 primos, con igualdad sii los tres productos de pares son psp base 2.**
   - Para 294,409 = 37·73·109, los pares 2701, 4033 y 7957 son los tres psp base 2.
   - 294,409 es un **número de Chernick** (6k+1)(12k+1)(18k+1) con k = 6; el de k = 1 es 1729. Para Chernick se prueba con órdenes multiplicativos que:
     - (6k+1)(12k+1) es psp ⟺ k par, porque (2/(12k+1)) = 1;
     - (6k+1)(18k+1) es psp ⟺ 2 es residuo cúbico mod 18k+1;
     - (12k+1)(18k+1) es psp ⟺ ambas condiciones.
   - **Resultado: g_2 = +2 ⟺ k par y 2 cubo mod 18k+1.** En los demás casos g_2 es muy negativo.
   - Comprobación con k < 400: 16 números de Chernick; g_2 > 0 exactamente para k ∈ {6, 100, 216, 370}, siempre con valor +2, que son justo los predichos. Ejemplos negativos: g_2 = −350 para k = 1 y −270,756 para k = 35.
   - Comprobación exhaustiva: los 31 Carmichael de 3 primos menores que 3·10^6 tienen todos g_2 ≤ 2, y la igualdad se da sólo en 294,409. En los 93 pares, f(par) ≥ 2.
   - Esto convierte la observación "positivo en 294,409" en un teorema con prueba de 10 líneas.
7. **Experimento:** distribución de d_1/p (primer dígito de Teichmüller normalizado). La heurística predice uniformidad: haz un KS sobre 1,228 primos × 5 bases. Compara también #{p ≤ x : d_1 = 0} con Σ_{p ≤ x} 1/p ~ log log x, que es la heurística de densidad Wieferich.
8. **Referencias ausentes:**
   - Lerch 1905, *Math. Ann.* 60: cocientes de Fermat;
   - Ernvall–Metsänkylä 1997, *Math. Comp.* 66;
   - Montgomery 1993, *Math. Comp.* 61;
   - Keller–Richstein 2005, *Math. Comp.* 74;
   - Dorais–Klyve 2011, *J. Integer Seq.* 14: búsqueda Wieferich hasta 6.7×10^15;
   - Pomerance–Selfridge–Wagstaff 1980, *Math. Comp.* 35;
   - Alford–Granville–Pomerance 1994, *Ann. of Math.* 139;
   - Washington, *Introduction to Cyclotomic Fields*: carácter de Teichmüller.
9. **Ruff:** 6 hallazgos (2 PLR1730, 2 I001, EXE001, RUF100) más formato.

---

## 3. Calificaciones

| Corr. | Rig. | Nov./Atr. | Rel. | Pres. | Repr. | Global |
|---|---|---|---|---|---|---|
| 7.5 | 7.5 | 8.0 | 7.0 | 8.0 | 8.5 | **7.8** |

---

## 4. Qué mejorar en cada categoría

### Corrección — 7.5 → 9.5
**Por qué:** el contraejemplo usa un q compuesto (verify_paper8.py:737–740); el límite de la ley (6) se presenta como exacto pero depende de una conjetura; la columna de p = 3 falta en el censo.

**Cómo:**
1. q = 167 más assert de primalidad.
2. Barrido automático: extraer todos los enteros ≥ 1000 del tex y del verifier y comprobar los que se declaran primos.
3. Documentar 745.
4. Etiquetar (6).
5. Corregir el censo.

**Nota esperada:** 9.5.

### Rigor — 7.5 → 9.0
**Por qué:**
- la ley (6) mezcla identidad exacta con límite conjetural;
- la taxonomía "completa" de falsos positivos para p ≤ b no muestra el argumento de finitud;
- el LTE para p = 2 se usa sin escribirlo.

**Cómo:**
1. Separar en Teorema (identidad a X finito) y Corolario condicional (límite).
2. Probar la finitud con una cota explícita sobre q, porque q divide una cantidad fija dependiente de (b, p), y describir la enumeración.
3. Escribir en 3 líneas la prueba de v_2(b^{2^r} − 1) = v_2(b² − 1) + r − 1.

**Nota esperada:** 9.0.

### Novedad / Atractivo — 8.0 → 8.5
**Por qué:** la lectura Möbius → dígitos de Teichmüller es nueva en este formato. El detector Wieferich es, en esencia, el cociente de Fermat (conocido).

**Cómo:** delimitar frente a Lerch 1905 y Ernvall–Metsänkylä 1997 qué es nuevo, y poner el resultado de Teichmüller primero en el abstract.

**Dirección:** el fenómeno Chernick (punto 6) y la generalización a n = p^r q^s.

**Nota esperada:** 8.5.

### Relevancia — 7.0 → 8.0
**Por qué:** la comunidad de búsquedas Wieferich y pseudoprimos no ve todavía un uso práctico.

**Cómo:**
1. Mostrar que g_b(p²) da un test de Wieferich con una exponenciación mod p², y comparar coste con los métodos de Dorais–Klyve.
2. Proponer la búsqueda de primos con d_1 = d_2 = 0 (Wieferich mod p³) en bases pequeñas con el censo extendido a 10^9.

**Nota esperada:** 8.0.

### Presentación — 8.0 → 9.0
**Por qué:** el abstract encadena 6 leyes en un solo párrafo (más de 20 líneas). La notación f_b^{(−1)}, f_b^{[k]}, f_b^{(1/2)} viene de P7 sin tabla de notación.

**Cómo:** abstract ≤ 250 palabras con 3 resultados; tabla de notación; las variantes (inversa, k-ésima, medio exponente) en una sección propia.

**Nota esperada:** 9.0.

### Reproducibilidad — 8.5 → 9.5
**Por qué:** el verifier pasa, pero aceptó un "primo" compuesto. Ruff no pasa y la carpeta `paper8/` no sigue el layout `papers/<slug>/`.

**Cómo:** asserts de primalidad; manifiesto JSON del censo con sha256; `ruff check --fix && ruff format`; mover a `papers/mobius-teichmuller-anti-sequences/`.

**Nota esperada:** 9.5.

### Global — 7.8 → 8.9

---

## Readiness

- **qa:** tras los fixes de Corrección (medio día).
- **main:** después de P11–P13.
- **arXiv:** math.NT.
- **Revista:** *Integers* o *Journal of Integer Sequences*. Con la parte p-ádica pulida y el resultado Chernick, *Research in Number Theory*.
- **OEIS** (comprobar existencia):
  - primos p con d_1(ω_p(b)) = 0 para b = 2, 3, 5;
  - números de Carmichael (o de Chernick) con g_2(n) > 0.
- **JOSS:** no aplica.

## Certificados a producir

- Manifiesto JSON del censo (b, p, d_1, d_2, d_3, Wieferich sí/no) con sha256, generado por el verifier.
- Certificado exacto de g_2(294409) = +2 y de los extremos de g_2(n)/n en tex:636–642 (Fraction y factorizaciones).
- Si se publican constantes (6/π²)μ_b numéricas: certificados ceexp de su CF con `strict_maximal=True` en ambos motores.

## Datos importantes para investigar

1. El teorema g_2(pqr) = 8 − Σ f(pares) ≤ 2, con igualdad sii los tres pares son psp base 2, y la caracterización Chernick (k par y 2 cubo mod 18k+1). Inclúyelo como Teorema/Corolario en la sección de Carmichael.
2. Generalización a base b < min(p, q, r): g_b(pqr) = 4b − Σ f_b(pares). Para b > 2 ya no es obvio que f_b(par) ≥ b. ¿Existen Carmichael con g_b > b?
3. Para Carmichael con 4 o más primos, la inversión de Möbius da una fórmula análoga con signos alternados sobre subproductos. ¿El primer positivo también requiere que todos los subproductos sean psp?
4. Distribución de d_1/p y la densidad de d_1 = 0 frente a Σ 1/p.
