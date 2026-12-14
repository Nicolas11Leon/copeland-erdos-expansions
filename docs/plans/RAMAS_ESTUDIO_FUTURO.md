# Ramas de Estudio a Futuro (`ceexp` — Post-v2.5.0 / Rust v4.0)

Registro de familias matemáticas, geométricas y de sucesiones que **aún no han sido exploradas** ni certificadas en los Papers 1–17 ni en `ExperimentMatrix`, seleccionadas como candidatas para futuras campañas experimentales una vez consolidado `ceexp_core` en Rust.

---

## 1. Geometría de Rectángulos, Diagonales y Ternas Pitagóricas

### 1.1 Árbol ternario de Berggren–Barning desde $(3, 4, 5)$
- **Objeto:** Todas las ternas pitagóricas primitivas $(a, b, c)$ generadas multiplicando $(3, 4, 5)$ por las tres matrices enteras de Berggren–Barning–Hall.
- **Líneas a probar en `ceexp`:**
  - Concatenaciones y estiramientos posicionales $M_g$ sobre la sucesión de hipotenusas por niveles BFS ($5, 13, 17, 29, 25, 37, 41, \dots$) y ordenada creciente.
  - Operador $\mathcal{L}_b^{\mathcal{A}}$ e integral infinita de Borwein sobre las hipotenusas primitivas.
  - Termómetro modular $f_b(c) = (b^c \bmod c)/c$ sobre las hipotenusas del árbol vs. primos pitagóricos.

### 1.2 Escisión de Primos Pitagóricos vs. Primos Inertes en $\Phi_b$
- **Objeto:** Partición exacta de $\mathbb{P}$ según $p \bmod 4$:
  - $\mathbb{P}_{1\bmod 4} = \{5, 13, 17, 29, 37, 41, \dots\}$ (primos que factorizan en $\mathbb{Z}[i]$ y son hipotenusas primitivas).
  - $\mathbb{P}_{3\bmod 4} = \{3, 7, 11, 19, 23, 31, \dots\}$ (primos inertes en $\mathbb{Z}[i]$).
- **Líneas a probar:**
  - Descomposición aditiva exacta en el conjunto de Cantor $K_{\mathcal{C},b}$ (Paper 15):
    $$\mathcal{C}_b \;=\; 2b^{-S_1} + \Phi_b(\mathbb{P}_{1\bmod 4}) + \Phi_b(\mathbb{P}_{3\bmod 4})$$
  - Contraste de medida de irracionalidad, espectro de Ramanujan, Engel/CF y sesgo de Chebyshov $\bmod\,4$ bajo $M_g$ y $\mathcal{L}_b^{\mathcal{A}}$.

### 1.3 Sumas de dos cuadrados (`A001481`) y Diagonales Casi Cuadradas (`A001653`)
- **Objeto:**
  - `A001481`: $n = a^2 + b^2$ ($1, 2, 4, 5, 8, 9, 10, 13, 16, 17, 18, 20, 25, \dots$), cuya densidad decae como $K / \sqrt{\ln x}$ (constante de Landau–Ramanujan).
  - `A001653`: diagonales enteras de rectángulos casi cuadrados $a^2 + (a+1)^2 = c^2$ ($5, 29, 169, 985, 5741, \dots$).
  - Familia de rectángulos $(x-y) \times (x+y)$ con diagonal $\sqrt{2}\sqrt{x^2+y^2}$ (e.g., $(4,3) \mapsto 1\times 7$ con diagonal $5\sqrt{2}$).
- **Líneas a probar:**
  - Comparativa de $\mathcal{L}_b^{\mathcal{A}}$, Engel y CF entre secuencias de densidad $x/\sqrt{\ln x}$ (`A001481`), secuencias log-lineales ($\mathbb{P}$) y crecimientos exponenciales (`A001653`).

---

## 2. Números Metálicos y Espiral de Teodoro

### 2.1 Familia completa de Números Metálicos ($[k; k, k, \dots]$, $k \ge 1$)
- **Objeto:** $\sigma_k = \frac{k + \sqrt{k^2 + 4}}{2}$ (áureo $k=1$, plateado $k=2$, bronce $k=3$, etc.).
- **Líneas a probar:**
  - Estiramiento posicional $M_g$ sobre los dígitos base-$b$ de $\sigma_k$ (análogo a la transición de Roth/Liouville probada en Paper 17 para $\sqrt{2}-1$).
  - Cadenas de residuo de raíz y convergencia de $f_b$ sobre los numeradores/denominadores convergentes de $\sigma_k$.

### 2.2 Espiral de Teodoro ($\sqrt{1}, \sqrt{2}, \sqrt{3}, \dots$)
- **Objeto:** Encadenamiento de triángulos rectángulos $(1, \sqrt{n-1}, \sqrt{n})$ y ángulos acumulados $\theta_n = \sum_{k=1}^n \arctan(1/\sqrt{k})$.
- **Líneas a probar:**
  - Evaluación certificada de $\theta_n$ en alta precisión con `NLPReal` (aritmética propia en Rust) y estadística de distribución $\theta_n \bmod 2\pi$.

---

## 3. Razones de Crecimiento de Impares vs. Pares, Derivadas y Anti-Nicolianas

- **Objeto:** Comparativa sistemática entre:
  - Impares $o_n = 2n - 1$ (razón $r_n^{\text{odd}} = \frac{2n+1}{2n-1} = [1;\; n-1,\; 2]$ para $n \ge 2$; exceso $\frac{2}{2n-1}$ con Engel $[n,\; 2n-1]$).
  - Pares $e_n = 2n$ (razón $r_n^{\text{even}} = \frac{n+1}{n}$).
  - Derivadas discretas $|\Delta r_n^{\text{odd}}| = \frac{4}{4n^2-1}$, $|\Delta r_n^{\text{even}}| = \frac{1}{n(n+1)}$ y derivadas continuas $|r'_{\text{odd}}(n)| = \frac{4}{(2n-1)^2}$, $|r'_{\text{even}}(n)| = \frac{1}{n^2}$.

### 3.1 Hallazgos preliminares ya verificados en `ceexp`
1. **Explosión polinomial en CF y ley de escala $\div 10$ (`M01` vs. `M1`):**
   - `delta_odd(4n^2-1)`: $a_{38}(\text{M01}) = 108{,}664{,}705{,}477$ vs. $a_{58}(\text{M1}) = 10{,}866{,}470{,}547$.
   - `deriv_odd((2n-1)^2)`: $a_{32}(\text{M01}) = 10{,}207{,}901{,}232{,}237{,}769$ vs. $a_{38}(\text{M1}) = 1{,}020{,}790{,}123{,}223{,}776$.
   - `delta_even(n(n+1))`: $a_{40}(\text{M0})$ (38 dígitos), $a_{46}(\text{M01}) = 67{,}372\dots 479{,}9111$ (50 dígitos) vs. $a_{54}(\text{M1}) = 6{,}737\dots 479{,}910$ (49 dígitos, $\lfloor a_{46}(\text{M01})/10 \rfloor$).
2. **Integrales de Borwein eternas y umbral crítico $\alpha_c$:**
   - $(2n-1)^{-\alpha}$: $\alpha_c \approx 1.364205$ (rompe en $15$ para $\alpha = 1$).
   - $(2n)^{-\alpha}$: $\alpha_c \approx 1.727104$ (idéntico a $\zeta(\alpha) = 2$).
   - Derivadas $|\Delta r_n|$ y $|r'(n)|$: $\alpha_c < 1$ (integrales de Borwein **eternas** con valor exacto $3/4$ y $1/4$).
3. **Root Carry-Locking y Anti-Nicoliana $g_2(n)$:**
   - `delta_even` / `deriv_even`: balístico exacto paso $1$ (`step1 = 499/499`).
   - `delta_odd` / `deriv_odd`: balístico exacto salto $2$ (`jump = 499/499`).
   - En $g_2(n) = (\mu * f_2)(n)$: `evens(2n)` y `delta_even(n(n+1))` se anulan en el 100% de sus términos, mientras `odds`, `delta_odd` y `deriv_odd` tienen `0` ceros.
   - En operadores Nicolianos $N_2, N_2^{(-1)}, N_2^{[2]}, N_2^{(1/2)}$ sobre impares: colapso exacto en $1/2$ con complementariedad $500/500$.

---

## 4. Naturales ($\mathbb{N}$), Imaginarios ($ni$, fase $i^n$) y Enteros Gaussianos ($\mathbb{Z}[i]$)

### 4.1 Naturales bajo `M0`, `M01`, `M1`, `M2`
- **`M0` (Champernowne):** CF `(0, 8, 9, 1, 149083, ...)`, Engel `(9, 10, 10, 10, 10, 10, ...)`.
- **`M01` (`0.120304...`) vs. `M1` (`0.1020304...`):** en $a_8$ pasa de `11,427,086` (8 dígitos) a `11,427,086,323` (11 dígitos, $\times 10^3$), y `M1` presenta triple meseta en Engel `(10, 50, 66, 298, 298, 298, ...)`.
- **`M2` (`0.10020003...`):** comparte los términos `(500, 6667, 15790)` de Engel con `M2(evens)` en el prefijo sin acarreos.

### 4.2 Imaginarios, fase $i^n$ y extensión a $\mathbb{Z}[i]$
- **Serie compleja con fase $i^n$:** $z = \sum_{n=1}^{\infty} i^n\, n\, 10^{-S_n}$ separa pares alternados en $\operatorname{Re}(z) \approx -0.019605920100$ e impares alternados en $\operatorname{Im}(z) \approx +0.097049308999$, destruyendo las resonancias gigantes de Champernowne.
- **Módulo complejo acoplado:** $|M_0(\text{impares}) + i\, M_0(\text{pares})| = 0.28169924111444376083506849977667093\dots$, `CF = [0, 3, 1, 1, 4, 1, 1, 21, 4, 92, 1, 1, ...]`.
- **Líneas futuras en $\mathbb{Z}[i]$:**
  - **Fracciones Continuas de Hurwitz** certificadas sobre $\mathbb{Z}[i]$ en `ceexp_core`.
  - **Constantes de Copeland–Erdős complejas** concatenando primos gaussianos ordenados por norma $N(a+bi) = a^2 + b^2$.
  - **Integrales iteradas** $\int_1^N r(x)\,dx = (N-1) + \ln(2N-1)$ y derivadas de orden $m$ bajo `NLPReal`.

---

## 5. Teoremas de Primos Nicolianos ($D_k^{(b)}$) y Coalescencia Exacta de Engel

Resultados demostrados y verificados computacionalmente en `ceexp`, candidatos directos a un futuro **Paper 18** (o ampliación de la línea de anillos decimales de Paper 16):

### 5.1 Teorema de Caracterización Exacta de Irreducibles en $D_k^{(b)}$ (Regla A)
- **Enunciado:** Un decimal $c/b^k \in D_k^{(b)}$ ($1 \le c < b^k$) es irreducible bajo multiplicación interna en $D_k^{(b)}$ **si y solo si** el entero $b^k \cdot c$ no posee ningún divisor $a$ en el intervalo abierto $(c,\; b^k)$.
- **Corolario 1 (Barrera $1/p_{\min}(b)$):** Sea $p_{\min}(b)$ el menor divisor primo de $b$. Todo $c/b^k < 1/p_{\min}(b)$ es automáticamente compuesto en $D_k^{(b)}$ (para todo $k \ge 2$, y desde $k = 1$ en bases compuestas), porque $a = p_{\min}(b)\cdot c \in (c, b^k)$ divide a $b^k c$.
- **Corolario 2 (Supervivencia total de primos sobre la barrera):** Todo número primo $q$ en $[b^k / p_{\min}(b),\; b^k)$ es **100% irreducible** en $D_k^{(b)}$.
- **Verificación:** Comprobado sin excepciones en $b \in \{2, 3, 4, 5, 6, 8, 9, 10, 12\}$ ($k \le 3$).
- **Preguntas abiertas a estudiar:**
  - Densidad asintótica exacta de irreducibles en $D_k^{(b)}$ cuando $k \to \infty$ (en bases primas vs. bases compuestas).
  - Caracterización de los compuestos supervivientes en Regla A y Regla B ($i+j=k$ sin reducción de ceros) y ley de resonancia $e_2 = d_2 = p_3 + 1 \approx 2 a_3$ en las concatenaciones de $D_k^{(10)}$.

### 5.2 Teorema de Coalescencia Exacta de Engel para Bases $b = 4^r$ ($r \ge 2$)
- **Enunciado:** Para toda potencia de cuatro $b = 4^r$ ($r \ge 2$: $16, 64, 256, 1024, \dots$), la expansión de Engel de la constante de Copeland–Erdős $\mathcal{C}_b$ y la de la constante de Primos Nicolianos $\mathcal{C}_b^{\mathbb{Z}[1/2]}$ (omitiendo $p = 2$) **coalescen exactamente al infinito**:
  $$\operatorname{Engel}(\mathcal{C}_{4^r}) = \Bigl(2^{2r-1},\; \tfrac{2(4^r-1)}{3},\; a_2, a_3, \dots\Bigr), \qquad \operatorname{Engel}(\mathcal{C}_{4^r}^{\mathbb{Z}[1/2]}) = \Bigl(\tfrac{4^r-1}{3},\; a_2, a_3, \dots\Bigr)$$
- **Prueba clave:** $q_1 = (4^r - 1)/3 \in \mathbb{Z}$ y $y = \mathcal{C}_{4^r}^{\mathbb{Z}[1/2]} = \frac{3}{b} + \frac{5}{b^2} + \cdots$ satisface $\frac{1}{q_1} < y < \frac{2}{2q_1 - 1}$ (pues $3 < 5 < 7.5$), lo que fuerza $e_1 = b/2$, $u_1 = y/2$, $e_2 = 2q_1$ y $u_2 = q_1 y - 1 = v_1$.
- **Dicotomía de paridad:** Para toda potencia impar de dos $b = 2^{2r+1}$ ($8, 32, 128, 512, \dots$), $e_2 = 2q_1 - 1$ resulta impar y la coalescencia en paso 2 **nunca** ocurre.

### 5.3 Coalescencia Esporádica en Base Decimal $b = 10$ y Tríada (Pierce / Lüroth / Engel)
- Barrido completo en $b \in [3, 100]$ (Engel) y $b \in [3, 64]$ (Pierce y Lüroth) entre $\mathcal{C}_b$ y $\mathcal{C}_b^{\mathbb{Z}[1/b]}$:
  - **Engel ($b \in [3, 100]$):** exactamente **3 bases** coalescen: **$b = 16, 64$** (familia infinita $4^r$) y **$b = 10$** (**única base esporádica en $[3, 100]$**, `C_10[5:] == Z[1/10][3:]` desde `(360, 644, 807, 1508, 3651, ...)` con $P_5\cdot 10^{-4} = Q_3\cdot 10^{-2} = 13.5$ y resto $0.5$).
  - **Pierce ($b \in [3, 64]$):** única base esporádica **$b = 4$** (`C_4[5:] == Z[1/4][3:]` desde `(75, 78, 4830, 7173, ...)`, 13/13 términos).
  - **Lüroth ($b \in [3, 64]$):** única base esporádica no trivial **$b = 6$** (`C_6[3:] == Z[1/6][2:]` desde `(3, 2, 2, 4, ...)`, 15/15 términos).

### 5.4 Teorema de Supervivencia de Semiprimos $2q$, Densidad y Resonancia en $D_k^{(10)}$
- **Supervivencia 100% de semiprimos $2q$:** Todo $c = 2q$ con $q$ primo en $(10^k/4,\; 10^k/2)$ es irreducible en $D_k^{(10)}$ (verificado `6/6` en $D_2$, `42/42` en $D_3$, `302/302` en $D_4$), pues el único entero en $(2, 10^k/q) \subset (2, 4)$ es $3 \nmid 10^k$.
- **Densidad empírica $\delta_A(b, k)$:**
  - Base $b = 2$ ($k = 1 \dots 12$, $N \le 4096$): `1.000 → 0.667 → 0.571 → 0.467 → 0.452 → 0.397 → 0.378 → 0.353 → 0.339 → 0.320 → 0.307 → 0.295`.
  - Base $b = 10$ ($k = 1 \dots 4$, $N \le 10{,}000$): `0.556 → 0.364 → 0.268 → 0.211` (fracción de primos dentro de irreducibles estable en `27.8% → 27.2% → 26.6%`).
- **Ley de resonancia de la barrera $1/2$ en concatenaciones de $D_k^{(10)}$:**
  - $D_2^{(10)}$ (`50`): $e_2 = d_2 = 94$, $p_3 = 93$, $a_3 = 46$.
  - $D_3^{(10)}$ (`502`): $e_2 = d_2 = 200$, $p_3 = 199$, $a_3 = 99$.
  - $D_4^{(10)}$ (`5003`): $e_2 = d_2 = 1429$, $p_3 = 1428$, $a_3 = 713$.
  - Se verifica exactamente $e_2 = d_2 = p_3 + 1$ y $a_3 \approx e_2/2$.

### 5.5 Conexiones Interdisciplinarias para Motivación del Paper 18
1. **DSP / Aritmética de punto fijo (`Q0.k`):** $D_k^{(2)}$ es literalmente el conjunto de ganancias de punto fijo sin signo de $k$ bits en $(0, 1)$; los irreducibles en $D_k^{(2)}$ son las ganancias que no admiten factorización exacta en cascada de dos etapas de $k$ bits sin error de cuantización.
2. **Teoría Analítica de Números (Erdős–Ford–Tenenbaum):** La condición de divisores en $(c, b^k)$ se enlaza directamente con $H(x, y, z)$ y la constante de Erdős–Ford $\delta = 1 - \frac{1 + \ln\ln 2}{\ln 2} \approx 0.08607$.
3. **Sistemas Dinámicos y Cadenas de Markov (*Exact Coupling* / Propp–Wilson):** La coalescencia exacta de Engel/Pierce/Lüroth es un acoplamiento exacto determinista de dos órbitas expansivas.
4. **Física No Lineal / Acústica (Lenguas de Arnold):** La ley $e_2 = d_2 = p_3 + 1 \approx 2 a_3 \sim (2\varepsilon)^{-1}$ en $1/2 + \varepsilon$ reproduce el escalado de atrapamiento cerca de la resonancia racional $1:2$.
