# P14 — F2 Polytope Volumes, Arithmetic Borwein Integrals and Polygon Locking

- PR #182 (`feat/us11-polytope-borwein-paper` → qa), commit `56c526a`.
- Archivos: `papers/polytope-volumes-borwein-integrals-and-polygon-locking/polytope-volumes-borwein-integrals-and-polygon-locking.tex` (592 líneas, 12 pp) y `verify_geom_borwein.py` (618 líneas).
- Compila sin warnings. El verifier da PASS en stdlib y en gmpy2/flint (0.31 s).
- Oráculo independiente: `p14_check.py` y `p14_check2.py`, con Fraction exacta, mpmath `primezeta`, scipy `ConvexHull` y criba propia.

---

## 1. Qué merece reconocimiento

- **Volúmenes exactos de politopos, confirmados con qhull:**
  - demihipercubo 1 − 2^{s−1}/s! para s = 3..6 (1/3, 2/3, 13/15, 43/45);
  - hub-join k!/(2k+1)!! para k = 1..4 (1/3, 2/15, 2/35, 8/315).

  Coinciden con 6 decimales en las 8 instancias. La idea de separar tuplas con el mismo F2-rango por volumen euclídeo (tabla, tex:250–270) es original y muy visual.
- **Borwein aritmético exacto, reproducido al dígito:**
  - benchmark de Borwein–Borwein B(3,…,15) idéntico como fracción;
  - primos: 1/21600;
  - primos impares: déficit de 70/82 dígitos, 1.82013483e−12, CF [0; 549409847639, 4, 2, 1, 2, …];
  - semiprimos: 73/92 dígitos, 4.46213690e−19;
  - 3-casi-primos: rompe en a_96 = 402 tras 0.9994343 en a_95 = 399;
  - Fibonacci multiplicativo: 1/31104 = 2^−7·3^−5.

  Es el bloque más sólido del paper.
- **D_poly(P≥3) = 1.159142560514654485…** coincide con mi evaluación vía la serie de la función zeta prima en los 19 dígitos publicados, y la prueba de "exactamente 2 slips" está bien hecha en el verifier (`rem_def_ub < r_at_4`, verify_geom_borwein.py:530–533).
- **V_d(P) para d = 2..5:** los 16 dígitos de la tabla coinciden con mpmath.
- **Batería anti-aleatoriedad:** reproduje exactamente V_disk/π, ArcTV, ρ1(c) y H_perm de 5 filas: {kφ}, {k√2}, {k²φ}, {√p_k} y Van der Corput. Las relaciones de plano de RANDU y de {k²φ} son correctas y están bien explicadas (tex:428–429).
- **Triángulos pitagóricos:** gcd = 24 en 399 pares e invariancia 5/399, confirmados.
- **Slips:** enteros {3, 5, 18}; semiprimos y cuadrados con 1 slip en n = 4. Confirmado.

---

## 2. Detalles que pasaron desapercibidos / qué añadir o experimentar

### Errores matemáticos y numéricos (bloqueantes)

1. **La hipótesis del teorema hub-join es falsa tal como está escrita (tex:94).**
   - Pide "multiplicatively independent squarefree integers p_0..p_k".
   - Contraejemplo con k = 2: (p_0, p_1, p_2) = (6, 10, 15). Son multiplicativamente independientes sobre Z, porque 2^{a+b}3^{a+c}5^{b+c} = 1 obliga a = b = c = 0. Pero 6·10·15 = 900 = 30².
   - La tupla b = (6, 10, 15, 60, 90) tiene F2-rango 2 (mi cálculo: span de tamaño 4). Da 4 vértices, no 8, y el volumen 5-dimensional es 0, no 2/15.
   - **Corrección:** exigir que las clases de cuadrados de p_0..p_k sean linealmente independientes en Q^×/(Q^×)². Equivale a "ningún subproducto no vacío es un cuadrado perfecto". Para primos distintos se cumple automáticamente.

2. **La suma de Achilles 0.067277 es una suma truncada, no el límite.** Aparece en tex:126, en la tabla tex:364 y en tex:336 ("≈ 0.0673").
   - Es exactamente la suma hasta 3·10^5 (verify_geom_borwein.py:311).
   - El valor verdadero tiene forma cerrada:
     - Σ_Ach 1/n = (ζ(2)ζ(3)/ζ(6) − 1) − Σ_{potencias perfectas ≥4} 1/n;
     - Σ_pp 1/n = −Σ_{k≥2} μ(k)(ζ(k) − 1) = 0.8744643684049448667…;
     - resultado: **Σ_Ach 1/n = 0.0691320684158143383…**
   - Lo confirmé enumerando n = a²b³ hasta 10^12: sumas parciales 0.069021 (10^8), 0.069121 (10^10) y 0.069131 (10^12).
   - Usa la forma cerrada: es más elegante que la cota 0.2987 y permite certificar 100+ dígitos.

3. **Σ 1/(p_n p_{n+1}) ≈ 0.301089 (tex:126, 363) no es el límite.**
   - La suma con p < 3·10^6 vale 0.30109316, con cola < 3.3·10^−7. El límite es **≈ 0.3010932**.
   - Los 2000 términos del verifier (verify_geom_borwein.py:306) dan 0.3010878.

4. **D_poly(Z≥3) ≈ 2.360906 (tex:169) es la suma parcial hasta 10^5.**
   - El valor exacto es **2.3609713023412751636…**
   - Forma cerrada: Σ_{m≥1} (−1)^{m+1} (2π)^{2m}/(2m+1)! · (ζ(2m) − 1 − 2^{−2m}).
   - Comparación: hasta 25,000 da 2.360708; hasta 10^5 da 2.360906; hasta 10^6 da 2.360965.

5. **D_poly(semiprimos) ≈ 0.8643 (tex:170) es la suma parcial hasta 10^4** (0.8643161).
   - El valor real es **≈ 0.864473**: suma hasta 10^7 = 0.8644725, más una cola ≈ 10^−7.
   - Para cuadrados, 0.4916 es correcto. Su forma cerrada es Σ_m (−1)^{m+1}(2π)^{2m}/(2m+1)!·(ζ(4m) − 1) = 0.4916131705590592016…

6. **La prosa de la prueba de locking (tex:493) tiene 4 números mal; uno es una desigualdad falsa.**

   | Dato en tex:493 | Dice | Valor correcto |
   |---|---|---|
   | Déficit acumulado tras p = 7 | 0.96009 | 0.958650 |
   | Déficit acumulado tras p = 11 | 1.01434 | 1.012148 |
   | r_4 | ≈ 0.98566 | 0.987852 |
   | Cola restante | "acotada por 0.146" | 0.146995 |

   - La cota de cola es falsa: con el propio intervalo del paper [1.159107, 1.159486], la cola está en [0.146959, 0.147338].
   - La conclusión sigue en pie (0.1474 < 0.9879), y el verifier lo hace bien. Sólo el texto está mal: copia los números del verifier en lugar de teclearlos.

7. **El valor 5/12 para N_2^{(1/2)}(p) es condicional, no un teorema (tex:145, tex:395).**
   - La prueba asume una correlación lag-1 asintótica ρ1 = 0 para la sucesión binaria (2/p_n). Eso equivale a la equidistribución de pares de primos consecutivos mod 8, que es abierta (Hardy–Littlewood; Lemke Oliver–Soundararajan 2016).
   - Medido:

     | N | ρ1 | V_disk/π |
     |---|---|---|
     | 2·10³ | −0.146 | 0.4070 |
     | 10⁵ | −0.103 | 0.4087 |
     | 10⁶ | −0.095 | 0.4088 |

   - Lejos de 0.41667 en todo rango accesible. El verifier lo oculta con tolerancia 0.02 (verify_geom_borwein.py:367–368).
   - **Corrección:** enunciar V_disk/π → 1/2 − (1 − ρ1)/12 de forma incondicional, declarar 5/12 "condicional a la equidistribución de pares consecutivos mod 8 (H-L)", y reportar la tabla medida.

8. **El ítem 11/36 para {√a_k^Ach} (tex:145) no está probado.**
   - P13 prueba la equidistribución de {√a^Ach}, pero V_disk también requiere ρ1 → 0 entre Achilles consecutivos, y eso no está probado.
   - Etiquétalo "empírico" (tolerancia del verifier: 0.015).

### Hechos de mayor alcance que no se notaron (suben novedad y rigor)

9. **Los politopos son politopos de cortes.**
   - V(b) es exactamente el código binario lineal C(b), la imagen de s ↦ (⟨v_j, s⟩)_j. Por tanto P(b) es el politopo de palabras código de C(b).
   - Si cada b_j tiene a lo sumo 2 primos en su parte libre de cuadrados, C(b) es el espacio de cortes de un grafo G_b: b_j = p_u p_v da la arista uv, y b_j = p_u da la arista u–raíz. Entonces **P(b) = CUT(G_b)**.
   - En particular:
     - demihipercubo hγ_s = CUT(C_s), el ciclo, cuyo espacio de cortes es el código de peso par;
     - **hub-join = CUT(K_{1,1,k})**, con vértices raíz y p_0 más k hojas;
     - hγ_3 = CUT(K_3).
   - Esto conecta el Teorema 1 con Barahona–Mahjoub 1986 y Deza–Laurent 1997 (*Geometry of Cuts and Metrics*). La hipótesis correcta del punto 1 sale sola: C(b) debe ser exactamente ese espacio de cortes.
   - Propón como teorema general: vol CUT(G) para familias de grafos (ciclos, K_{1,1,k}, abanicos), con la fórmula Beta como caso particular.

10. **El déficit de Borwein es un volumen de esquinas de simplex: el mismo fenómeno que el demihipercubo.**
    - Por Parseval, B(a) = P(|Σ U_k/a_k| < 1) con U_k ~ U(−1,1) i.i.d. (Schmuland 2003; Baillie–Borwein–Borwein 2008).
    - En el régimen de primer cruce, 1 − B es el volumen normalizado de las 2 esquinas de la caja cortadas por Σx = ±1. Eso da justamente Π a_k (s−1)^n/(2^{n−1} n!).
    - Así se unifican las secciones 1 y 2, que hoy parecen inconexas: es un argumento de "corner simplices" en ambos casos.

11. **La batería anti-aleatoriedad reinterpreta tests clásicos.** Hay que citarlos y bajar el claim de novedad.
    - V_disk/π = E^{tr}[X²] − MSSD/6 exactamente, donde MSSD es la mean square successive difference. Es una función afín del **cociente de von Neumann (1941)**.
    - La forma exacta, sin el O(N^{−1}) de tex:142, se obtiene con E^{tr}_N[X²] := (Σ_{k=1}^N X_k² − (X_1² + X_N²)/2)/(N−1).
    - ρ1(c) = −1/3 con c_k = 1{r_k < r_{k−1}} es el resultado de **rachas arriba/abajo de Levene–Wolfowitz (1944)**.
    - La identificación carries ↔ descensos está en **Holte 1997** y **Diaconis–Fulman 2009**.

12. **Teorema nuevo y demostrable que eleva dos filas de empíricas a exactas (rotaciones de Weyl).** Lo derivé y lo verifiqué numéricamente.
    - Para X_k = {kα}, α irracional, se tiene r_{k−1} = {α k(k−1)/2}.
    - El par ({αk(k−1)/2}, {kα}) se equidistribuye en T² por el criterio de Weyl: el coeficiente de k² es irracional para h1 ≠ 0.
    - Integrando P(c_k = c_{k+1} = 1) = ((1−α)² + α²)/4 se obtiene:
      - **ρ1(c) → −2α(1−α) = −lim ArcTV**;
      - **V_disk/π → 1/3 − α(1−α)/6**.
    - Comprobación numérica con N = 2·10^5:

      | α | V_disk/π medido | V_disk/π teórico | ρ1(c) medido | ρ1(c) teórico |
      |---|---|---|---|---|
      | φ − 1 | 0.29399 | 0.29399 | −0.4717 | −0.4721 |
      | √2 − 1 | 0.29289 | 0.29289 | −0.4873 | −0.4853 |

    - Fórmula general, bajo la hipótesis "r_{k−1} uniforme e independiente de (X_k, X_{k+1})": **ρ1(c) = (E[(X_k + X_{k+1} − 1)^+] − μ²)/(μ(1−μ))**. Con μ = 1/2 queda ρ1(c) = 2E|X_k + X_{k+1} − 1| − 1.
    - Enuncia el teorema con α ∈ (0,1) irracional explícito (o con {α}). Matiz señalado por el equipo.
    - **ρ1(c) = −ArcTV no es una identidad general.** Coincide en el caso i.i.d. y en el de Weyl, pero falla, por ejemplo, para X_{k+1} = 1 − X_k: ahí ρ1(c) = −1 y ArcTV = 1/2. La cercanía observada en 11 de 12 filas de la tabla es un hecho empírico, no una consecuencia de la fórmula.
    - El equipo verificó todo esto de forma analítica y numérica: N = 2·10^5, aritmética exacta de 100 bits para {k²α}, y CUT(K_{1,1,k}) idéntico vértice a vértice al hub-join para k = 1, 2, 3.

### Reproducibilidad y presentación

13. **La tabla anti-aleatoriedad (tex:446–465) no la genera el verifier.**
    - Faltan en el repo: KS, FFT 3D 32³, H_perm, PCG64, bloques de π, logístico, Collatz, N_2(p²), N_2^{1/2}(p³) y RANDU con su semilla.
    - La fila "PCG64 control" no corresponde a nada del verifier: éste sólo usa `random.Random(20261207)`, que es MT19937, para la Monte Carlo de carries (línea 380).
    - Falta especificar: semilla de PCG64, x_0 de RANDU y del logístico, desde qué dígito de π se toman los bloques, y la definición exacta de "Collatz rank-uniformized".
14. **Volumen empírico 0.0233 para (2,3,4) (tex:260).**
    - Proviene de que N_4^{(1/2)}(p) = 1/p exactamente: los primos pequeños levantan la "cara" x_3 = 0.
    - Explícalo en el caption y da el volumen del hull con p ≥ p_0 (→ 0 como O(1/p_0)).
15. **La columna "#Lu/#CF" de tab:hyperballs (tex:516) no está definida.** El caption dice "110–120 dígitos", pero V_3 tiene 134 términos de CF. Es compatible si la media de Khinchin es baja (2.23); dilo.
16. **El enunciado de thm:antirandom(1) es ambiguo.** Dice "para todo N ≥ 2 … satisface" y termina con "+O(N^{−1})". Separa la identidad exacta (primera igualdad) de la aproximación, o usa la forma exacta del punto 11.
17. **Cita P13 para la identidad de slips Z = ⌈Σε⌉.** Hoy se usa sin referencia a su origen.
18. **Ruff:** 7 hallazgos (2 RUF046, PLR0133, PLR1730, EXE001, I001, RUF059) más formato. PLR0133 es `... < 0.303 < 1.0`: compara dos constantes dentro de un assert.

---

## 3. Calificaciones

| Corr. | Rig. | Nov./Atr. | Rel. | Pres. | Repr. | Global |
|---|---|---|---|---|---|---|
| 6.5 | 7.0 | 7.5 | 7.5 | 7.5 | 6.5 | **7.1** |

---

## 4. Qué mejorar en cada categoría

### Corrección — 6.5 → 9.5
**Por qué:**
- teorema hub-join falso con la hipótesis actual (contraejemplo (6, 10, 15));
- 4 constantes truncadas presentadas como límites (Achilles, Σ1/(p p'), D_poly(Z≥3), D_poly(semiprimos));
- 4 números erróneos y una desigualdad falsa en tex:493;
- 5/12 y 11/36 presentados como hechos.

**Cómo:**
1. Hipótesis: independencia F2 de las clases de cuadrados.
2. Sustituir las constantes por sus valores verdaderos, con forma cerrada donde exista (Achilles, D_poly(Z≥3), D_poly(cuadrados)) o con cota de cola rigurosa (Σ1/(p p'), semiprimos).
3. Regla editorial: todo "≈" es un límite con cota de error, o una suma parcial con el corte escrito.
4. Copiar los números de tex:493 desde la salida del verifier.
5. Etiquetar 5/12 y 11/36 como condicional y empírico.

**Nota esperada:** 9.5.

### Rigor — 7.0 → 9.0
**Por qué:**
- la parte (1) de thm:antirandom mezcla igualdad exacta con O(N^{−1});
- la parte (3) del límite 5/12 se apoya en una conjetura sin decirlo;
- la prueba del hub no deriva el F2-rango de la hipótesis (por eso falla).

**Cómo:**
1. Reescribir el Teorema 1 como "P(b) = conv(C(b))" y, para tuplas gráficas, "P(b) = CUT(G_b)". La prueba del volumen del hub queda entonces como un cálculo sobre CUT(K_{1,1,k}).
2. Forma exacta del disk-volume con E^{tr} y MSSD.
3. Añadir el teorema de Weyl del punto 12 con su prueba (Weyl 2D más una integral de 2 líneas).
4. Explicitar en el teorema de Borwein el régimen de primer cruce: ningún vector de signos distinto del trivial supera 1. Mi chequeo: al voltear el menor término se resta 2/b_max, más que el exceso s − 1.

**Nota esperada:** 9.0.

### Novedad / Atractivo — 7.5 → 8.5
**Por qué:**
- los cálculos aritméticos de Borwein y la separación por volumen son nuevos;
- la batería anti-aleatoriedad es en buena parte von Neumann 1941 más Levene–Wolfowitz 1944;
- el "teorema de descensos" es Holte/Diaconis–Fulman.

Presentarlo como nuevo resta credibilidad ante un referee.

**Cómo:**
1. Reconocer los orígenes clásicos.
2. Poner el peso en lo genuinamente nuevo: los volúmenes de CUT(G) aritméticos, la ley de Weyl ρ1(c) = −2α(1−α) y la fórmula general de ρ1(c).
3. La unificación por esquinas de simplex (demihipercubo ↔ déficit de Borwein).

**Direcciones de investigación:**
- volumen de CUT(G) para familias de grafos aritméticos (ciclos, K_{1,1,k}, abanicos);
- índice de ruptura n_break(k) de k-casi-primos para k = 4, 5 (secuencia nueva);
- **teorema "stealth" riguroso para {k²α}.** Se tiene r_{k−1} = {α(k−1)k(2k−1)/6}, que es cúbico, y X_{k+1} = {X_k + (2k+1)α}. Por Weyl, la terna (r_{k−1}, X_k, (2k+1)α) se equidistribuye en T³: el término líder siempre es irracional para (h1, h2, h3) ≠ 0. Por tanto V_disk/π → 11/36, ArcTV → 1/3 y ρ1(c) → −1/3 exactamente, los valores i.i.d. La tabla da 0.3049, 0.3270 y −0.328. Que la secuencia pase las pruebas 1D/2D y de carries y falle sólo la de planos 3D quedaría así demostrado, no sólo medido.

**Nota esperada:** 8.5.

### Relevancia — 7.5 → 8.5
**Por qué:** el público objetivo (geometría de polítopos, aleatoriedad numérica) no ve aún el puente con su literatura.

**Cómo:**
1. Conectar con politopos de cortes (optimización combinatoria) y con tests de aleatoriedad estándar (von Neumann, runs).
2. Añadir el dato del sesgo de Lemke Oliver–Soundararajan medido en (2/p_n): ρ1·log p_N ≈ −1.42, −1.45 y −1.57 en N = 2·10³, 10⁵ y 10⁶. Es un resultado cuantitativo citable por quien estudia sesgos de primos consecutivos.

**Nota esperada:** 8.5.

### Presentación — 7.5 → 9.0
**Por qué:**
- cuatro temas débilmente conectados en 12 pp;
- abstract de un párrafo enorme;
- columna #Lu/#CF sin definir;
- caption de 0.0233 sin explicación.

**Cómo:**
1. Abstract de 4 frases.
2. Una figura-puente con las "esquinas de simplex" (cubo menos esquinas ↔ caja menos esquinas).
3. Definir todas las columnas.
4. Tabla de estatus epistemológico (Teorema / Condicional / Empírico), como hace P13 en tex:112.

**Nota esperada:** 9.0.

### Reproducibilidad — 6.5 → 9.5
**Por qué:**
- la tabla anti-aleatoriedad no es reproducible desde el repo;
- las constantes salen de truncaciones no documentadas;
- tolerancias laxas (0.02) que ocultan sesgos;
- ruff no pasa.

**Cómo:**
1. Script `antirandom_table.py` con semillas fijas (`numpy.random.Generator(PCG64(seed))`, RANDU x_0, logístico x_0, offset de π) que escriba un CSV con sha256 y que el verifier compare.
2. Asserts con tolerancia de 1e−6 contra las formas cerradas.
3. Assert que haga fallar 5/12 a N = 10^5, para documentar el sesgo.
4. `ruff check --fix && ruff format`.
5. README del paper.

**Nota esperada:** 9.5.

### Global — 7.1 → 9.0

---

## Readiness

- **qa:** NO todavía. Bloqueantes: puntos 1–7.
- **main:** no aplica hasta qa y CI.
- **arXiv:** math.NT con cross-list math.MG y math.CA, tras los fixes.
- **Revista:** *Experimental Mathematics*. Si se separa, la parte Borwein + polygon podría ir como nota a *American Mathematical Monthly*.
- **OEIS** (comprobar existencia antes de enviar):
  - expansión decimal de Σ_Achilles 1/n = 0.06913206841581433836…;
  - D_poly(P≥3) = 1.15914256051465448527…;
  - D_poly(Z≥3) = 2.36097130234127516362…;
  - Σ_m ε(m²) = 0.49161317055905920160…;
  - Σ 1/(p_n p_{n+1}) ≈ 0.3010932 (probablemente ya exista);
  - secuencia n_break(k) = 3, 13, 96, … (calcular k = 4, 5).
- **JOSS:** no aplica al paper. Si el cálculo exacto de déficits de Borwein y el certificador de slips pasan a `ceexp`, refuerzan la candidatura JOSS de la librería.

## Certificados a producir (ceexp)

- CF de D_poly(Z≥3), D_poly(cuadrados) y Σ_Achilles 1/n a ≥ 100 dígitos: forma cerrada en mpmath, luego intervalo racional, `certify_rational_interval` y `verify_certificate(strict_maximal=True)` con los dos motores.
- Los déficits racionales exactos de Borwein (CF exacta, trivialmente certificable) con el hash de términos `ceexp:terms:v1`.
- Mantener los certificados de V_d(P) y D_poly(P≥3) que ya produce el verifier. Commitear los JSON en la carpeta del paper.
- Σ 1/(p p'): sólo con un intervalo riguroso [S_N, S_N + cola explícita].

## Datos importantes para investigar

1. El teorema de Weyl ρ1(c) = −2α(1−α) y la fórmula general (punto 12). ¿Cuándo vale ρ1(c) = −ArcTV exactamente?
2. El sesgo de Lemke Oliver–Soundararajan en (2/p_n): ρ1 ≈ −1.5/log p_N empírico. Compararlo con el término de segundo orden predicho por LO-S.
3. La identificación con politopos de cortes. ¿Hay una fórmula de volumen para CUT(K_{1,1,k}) en la literatura? Si no, el resultado del hub es nuevo y citable por la comunidad de cortes.
4. La forma cerrada de Achilles vía potencias perfectas (tipo Goldbach–Euler). Merece un remark propio.
