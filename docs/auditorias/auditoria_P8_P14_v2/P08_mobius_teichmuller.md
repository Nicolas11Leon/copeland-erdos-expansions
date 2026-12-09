# P8 — Möbius–Teichmüller Anti-Sequences of Modular Residue Operators

- PR #169 (`feat/paper8-mobius-teichmuller` → qa, abierto), commit `0046c8b`.
- Archivos: `paper8/mobius-teichmuller-anti-sequences.tex` (15 pp), `paper8/verify_paper8.py` y `paper8/README.md`.
- Compila sin warnings. El verifier da PASS en ambos motores.
- **Versión 2:** incorpora la verificación cruzada del equipo. Retiré tres falsas alarmas mías: la ley (6) "sin etiquetar", la LTE para p = 2 "sin probar" y la finitud de falsos positivos "sin probar". También corregí mi lectura de tab:cesaro.

---

## 1. Qué merece reconocimiento

- **Extracción exacta de dígitos p-ádicos:** g_b(p^r) = d_{r−1} p^{r−1} da los dígitos del representante de Teichmüller ω_p(b) ∈ Z_p^×, probado con la identidad LTE v_p(b^{p^r} − ω_p(b)) = v_p(b^{p−1} − 1) + r. Conecta b^n mod n y Möbius con la estructura de Z_p^×; publicable por sí sola.
- **Casos frontera completos y demostrados:**
  - p = 2, con la LTE probada por inducción en tex:199;
  - p | b;
  - finitud de la taxonomía de falsos positivos para p ≤ b, probada por CRT en tex:444.
- **Detector de Wieferich incondicional** a_1 ≡ 2^{−1} q_p(b) (mod p), sin exigir p > b, y la identidad de desplazamiento d_1 ≡ b_1 + b_0 q_p(b), que explica todas las señales falsas con p < b.
- **Censo exhaustivo:** 1,228 primos impares ≤ 10,000 × 5 bases, 6,136/6,136 comprobaciones exactas (tex:371, 390).
- **Pseudoprimos:** caracterización g_b(pq) = −b de pseudoprimos de Fermat para p > b. El Carmichael 294,409 = 37·73·109 con g_2 = +2 es el punto de entrada al teorema nuevo descrito abajo.
- **Ley de Cesàro correctamente marcada como condicional** en el teorema: thm:dirichlet-theta(2), tex:537–540, dice "Conditional Cesàro limit … if μ_b = 1/2". Además la identidad a X finito está verificada con Fraction.

---

## 2. Detalles que pasaron desapercibidos / qué añadir o experimentar

1. **q = 24883 no es primo: 24883 = 149·167.**
   - Aparece en **tex:458** ("q is a prime > b") y en **verify_paper8.py:737–740**, como contraejemplo de nitidez de ord_p(b) | (q−1) con (b, p) = (12, 5).
   - Se cumple 12^5 − 2 = 2·5·149·167.
   - **Corrección:**
     - usar **q = 167**: n = 835, g_12(835) = 489 ≠ −12, así que el contraejemplo es válido;
     - documentar **q = 149** aparte: n = 745 da g_12 = −12, un falso positivo genuino para b = 12, que ilustra la nitidez;
     - añadir un assert de primalidad.

   El equipo ya barrió los demás enteros ≥ 1000 declarados primos y ninguno falla.
2. **p = 3 omitido en las columnas d_2 = 0 y d_3 = 0 para b = 7 y 10** (tab:wieferich-census, tex:371).
   - Causa: b ≡ 1 (mod 3) implica ω_3(b) = 1 y por tanto d_1 = d_2 = d_3 = 0. Las columnas d_2 y d_3 filtran p > b sin decirlo.
   - **Corrección:** declarar el filtro en el caption o incluir p = 3 con nota.
3. **La frase de "overshoot" (tex:646) es falsa según su propia tabla.**
   - Dice "systematically overshoots 6/π² ≈ 0.6079271 by roughly 0.004–0.015". La mitad izquierda de tab:cesaro (b = 2) da:

     | X | Razón | Diferencia con 6/π² | ¿Dentro del rango declarado? |
     |---|---|---|---|
     | 10³ | 0.5987 | −0.0092 | No: es *undershoot* |
     | 10⁴ | 0.6282 | +0.0202 | No: supera 0.015 |
     | 10⁵ | 0.6232 | +0.0153 | No: supera 0.015 |

   - Reescribe la frase con el rango real y la excepción de X pequeño. Si se quiere un rango, que el verifier lo calcule y lo compruebe.
   - *Corrección de mi auditoría:* el ejemplo 14.302% → 16.034% que di antes estaba mal leído. Esa columna está en la mitad derecha de la tabla dual: varía con b ∈ {2, 3, 5, 7, 10} a X = 50k fijo, no con X.
4. **Abstract (ley 6):** ajustar una palabra para que el límite (6/π²)μ_b se lea como condicional, igual que en el teorema.
5. **Teorema nuevo, verificado por ambos lados, que debería entrar al paper: carmichaeles de 3 primos.**
   - Para todo Carmichael n = pqr con p < q < r, como 2^n ≡ 2 (mod n) y 2^p ≡ 2 (mod p), Möbius da exactamente **g_2(pqr) = 8 − [f(pq) + f(pr) + f(qr)]**, con f(m) = 2^m mod m.
   - **f(pq) ≥ 2 siempre:**
     - f(pq) ≠ 0 porque pq es impar;
     - f(pq) = 1 forzaría 2^q ≡ 1 (mod p), es decir q | p − 1, imposible porque q > p (gcd(q, p−1) = 1).
   - Por tanto **g_2(pqr) ≤ 2, con igualdad sii los tres productos de pares son pseudoprimos base 2.**
   - **Números de Chernick (6k+1)(12k+1)(18k+1):** con órdenes multiplicativos se prueba g_2 = +2 ⟺ k par y 2 es cubo mod 18k+1.
   - Verificación:
     - los 31 Carmichael de 3 primos < 3·10^6 cumplen g_2 ≤ 2, con igualdad sólo en 294,409;
     - Chernick con k < 1000: g_2 > 0 exactamente para k ∈ {6, 100, 216, 370, 506, 930}, siempre +2.
   - Generalización hallada por el equipo, y comprobada por mí: para b < p < q también f_b(pq) ≠ 1. Ejemplo: g_3(512,461) = +3 = b, con 512,461 = 31·61·271 Carmichael.
6. **Experimento:** distribución de d_1/p. Hacer un KS sobre 1,228 primos × 5 bases y comparar #{p ≤ x : d_1 = 0} con Σ 1/p ~ log log x, que es la heurística de densidad Wieferich.
7. **Referencias** (verificar cuáles faltan con grep antes de añadir):
   - Lerch 1905;
   - Ernvall–Metsänkylä 1997;
   - Montgomery 1993;
   - Keller–Richstein 2005;
   - Dorais–Klyve 2011;
   - Pomerance–Selfridge–Wagstaff 1980;
   - Alford–Granville–Pomerance 1994;
   - Washington (carácter de Teichmüller);
   - Chernick 1939, para la forma (6k+1)(12k+1)(18k+1).
8. **Ruff:** 6 hallazgos (2 PLR1730, 2 I001, EXE001, RUF100) más formato.

---

## 3. Calificaciones

| Corr. | Rig. | Nov./Atr. | Rel. | Pres. | Repr. | Global |
|---|---|---|---|---|---|---|
| 8.0 | 8.5 | 8.0 | 7.0 | 8.0 | 8.5 | **8.0** |

---

## 4. Qué mejorar en cada categoría

### Corrección — 8.0 → 9.5
**Por qué:**
- q = 24883 compuesto declarado primo (tex:458, verifier:737–740);
- la frase de overshoot (tex:646) contradice la tabla en 3 de 6 filas;
- filtro p > b no declarado en el censo.

**Cómo:**
1. q = 167 más el caso 745 documentado.
2. Reescribir tex:646 con valores generados por el verifier.
3. Caption del censo.
4. Assert de primalidad para toda constante "prima".

**Nota esperada:** 9.5.

### Rigor — 8.5 → 9.5
**Por qué:** las pruebas están completas (LTE p = 2 en tex:199, finitud en tex:444, ley condicional en tex:537–540). Lo que falta es formalizar el fenómeno Carmichael, que hoy es sólo una observación numérica ("strictly negative through 50,000 yet positive at 294,409").

**Cómo:** convertir esa observación en el teorema g_2(pqr) ≤ 2 (con igualdad sii los pares son psp) más el corolario de Chernick. La prueba ocupa unas 10 líneas.

**Nota esperada:** 9.5.

### Novedad / Atractivo — 8.0 → 9.0
**Por qué:** la lectura Möbius → dígitos de Teichmüller es nueva en este formato. El detector Wieferich es, en esencia, el cociente de Fermat (Lerch).

**Cómo:**
1. Añadir el teorema Carmichael/Chernick, que es un resultado nuevo y limpio.
2. Delimitar frente a Lerch y Ernvall–Metsänkylä qué es nuevo.
3. Poner Teichmüller primero en el abstract.

**Nota esperada:** 9.0.

### Relevancia — 7.0 → 8.0
**Por qué:** la comunidad de búsquedas Wieferich y pseudoprimos no ve aún un uso práctico.

**Cómo:**
1. Test de Wieferich con una exponenciación mod p², con coste comparado con Dorais–Klyve.
2. La caracterización de g_2 > 0 da un criterio para Carmichael "con pares psp": conéctalo con la construcción de Chernick y con Alford–Granville–Pomerance.

**Nota esperada:** 8.0.

### Presentación — 8.0 → 9.0
**Por qué:** el abstract encadena 6 leyes en un párrafo de más de 20 líneas, y la notación heredada de P7 no tiene tabla.

**Cómo:** abstract ≤ 250 palabras con 3 resultados, tabla de notación y una sección de variantes.

**Nota esperada:** 9.0.

### Reproducibilidad — 8.5 → 9.5
**Por qué:** el verifier aceptó un "primo" compuesto y la frase de overshoot no se genera desde el verifier. Ruff no pasa y la carpeta no sigue el layout `papers/<slug>/`.

**Cómo:**
1. Asserts de primalidad y del rango de la razón de Cesàro.
2. Manifiesto JSON del censo con sha256.
3. `ruff check --fix && ruff format`.
4. Mover a `papers/mobius-teichmuller-anti-sequences/`.

**Nota esperada:** 9.5.

### Global — 8.0 → 9.1

---

## Readiness

- **qa:** tras los fixes de Corrección (medio día). El teorema Carmichael puede entrar en la misma ronda.
- **main:** después de P11–P13.
- **arXiv:** math.NT.
- **Revista:** *Integers*. Con el teorema Carmichael/Chernick, *Research in Number Theory*.
- **OEIS** (comprobar existencia):
  - k de Chernick con g_2 > 0: 6, 100, 216, 370, 506, 930, …;
  - primos con d_1(ω_p(2)) = 0.
- **JOSS:** no aplica.

## Certificados a producir

- Manifiesto JSON del censo (b, p, d_1, d_2, d_3, Wieferich) con sha256.
- Certificado exacto de g_2(294409) = +2 y g_3(512461) = +3, con factorización y comprobación de Korselt, y de los extremos de g_2(n)/n en tex:636–642.

## Datos importantes para investigar

1. ¿Vale g_b(pqr) ≤ b para todo Carmichael de 3 primos y b < p? Para b = 2 está probado. Para b > 2 sólo se sabe f_b(par) ∉ {0, 1}, lo que da g_b ≤ 4b − 6. El caso 512,461 alcanza g_3 = b.
2. Carmichael con 4 o más primos: fórmula de Möbius con signos alternados sobre subproductos. ¿El máximo de g_2 se alcanza cuando todos los subproductos son psp?
3. Distribución de d_1/p y densidad de d_1 = 0.
