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
   - En $g_2(n) = (\mu * f_2)(n)$: *(nota corregida 2026-12-18)* los pares generales **no** se anulan idénticamente ($g_2(6)=2, g_2(10)=2, g_2(14)=2, g_2(20)=12, g_2(30)=-8$); los ceros sistemáticos en pares provienen de las potencias puras $g_2(2^k) = 0$ ($k \ge 2$, Paper 8 / Paper 19) y casos puntuales como $g_2(12) = g_2(18) = 0$. Para $n$ impar, $g_2(1) = 0$ y los ceros coprimos raros están clasificados en Paper 19.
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

---

## 6. Familia de Potencias ($x^k, x^x, p^p, \sum n^{-n}$), Levantamientos de Teichmüller y Primos de Wieferich *(Prioridad 1 — Primeros Experimentos `v4.1.0`)*

Línea inaugural prevista para estrenar el motor propio de `v4.0.0` + frontera Python *zero-copy* de `v4.1.0` mediante barridos masivos en `ExperimentMatrix`, buscando subsucesiones compartidas, coalescencias, invariantes numéricos y primos inéditos.

### 6.1 Familias de Potencias y Constantes Asociadas
- **Línea base:** potencias polinomiales $x^k$ (cuya $k$-ésima diferencia finita colapsa a $k!$) y exponenciales $c^x$ (razón constante $c$).
- **Torre diagonal superexponencial $x^x$ (`OEIS A000312`:** $1, 1, 4, 27, 256, 3125, \dots$**)** restringida a subfamilias aritméticas de `ceexp`:
  - **Primos:** $p_n^{p_n}$ (`OEIS A051674`: $4, 27, 3125, 823543, \dots$).
  - **Semiprimos** $s_n^{s_n}$ ($s_n = pq$), **antiprimos / HCN** $h_n^{h_n}$, primos pitagóricos ($\mathbb{P}_{1\bmod 4}$) vs. inertes ($\mathbb{P}_{3\bmod 4}$).
  - **Irreducibles decimales de precisión acotada $D_k^{(b)}$:** tanto potencias enteras $(m/b^k)^r \in \mathbb{Z}[1/b]$ como auto-potencias decimales $x^x = (m/b^k)^{m/b^k}$ (irracionales algebraicos certificables mediante `iroot_floor` del motor propio).
- **Constantes objetivo:**
  1. **Series recíprocas intrínsecas (independientes de base, familia *Sophomore's dream*):**
     $$S_{\mathcal{A}} = \sum_{n \in \mathcal{A}} n^{-n}, \qquad \mathcal{A} \in \{\mathbb{N},\; \mathbb{P}\;(\text{OEIS A085724}),\; \text{semiprimos},\; \text{HCN},\; D_k^{(b)}\}$$
     Convergencia superexponencial ($p^{-p} \sim 10^{-p\log_{10} p}$; ~30,000 primos certifican $10^6$ dígitos exactos); la irracionalidad de $S_{\mathbb{N}}$ y $S_{\mathbb{P}}$ sigue siendo un problema abierto.
  2. **Concatenaciones posicionales** ($M_0, M_{01}, M_1, M_2$ sobre $x^k, x^x, p_n^{p_n}, D_k^{(b)}$) como contraste explícito frente a $S_{\mathcal{A}}$ (controlando el efecto de borde de $d_b(p_n^{p_n}) \sim p_n \log_b p_n$).

### 6.2 Teorema de Colapso $p$-ádico de $f_b(p^k)$ y $f_b(p^p)$ al Levantamiento de Teichmüller
- **Enunciado:** Sea $f_b(n) = b^n \bmod n$ el Operador Nicoliano. Para todo primo impar $p \nmid b$ y todo entero $k \ge 1$ (en particular $k = p$, esto es, $n = p^p$):
  $$f_b(p^k) = b^{p^k} \bmod p^k = b^{p^{k-1}} \bmod p^k = \omega_p(b) \bmod p^k$$
  (y de hecho $b^{p^k} \equiv \omega_p(b) \pmod{p^{k+1}}$ por *Lifting The Exponent*), donde $\omega_p(b) \in \mathbb{Z}_p^{\times}$ es el **levantamiento/carácter de Teichmüller $p$-ádico** (la única raíz $(p-1)$-ésima de la unidad en $\mathbb{Z}_p$ congruente con $b \bmod p$).
  - Si $p \mid b$ (con $p^k \ge k$), entonces $f_b(p^k) = 0$.
  - Para $p = 2$ y $k \ge 2$: $f_b(2^k) = 1$ si $b$ es impar y $0$ si $b$ es par.
- **Contraste estructural entre familias bajo $f_b$:**
  - **Primos $p$:** trivial ($f_b(p) = b \bmod p$, Pequeño Teorema de Fermat).
  - **Potencias $p^k$ y $p^p$:** proyección exacta sobre $\omega_p(b) \bmod p^k$ (estructura algebraica pura en $\mathbb{Z}_p$).
  - **Semiprimos $pq$ ($p \neq q$):** por CRT se acopla de forma cruzada como $(b^q \bmod p,\; b^p \bmod q)$.
  - **Antiprimos (HCN) $n = \prod p_i^{e_i}$:** se anula en los factores primos de $b$ y colapsa en $\omega_{p_i}(b)^{n/p_i^{e_i} \bmod (p_i - 1)} \bmod p_i^{e_i}$ en el resto.

### 6.3 Caracterización Exacta de Primos de Wieferich y Súper-Wieferich vía $f_b(p^k)$
- **Equivalencia exacta:** Para todo primo $p > b \ge 2$ y todo entero $k \ge 2$:
  $$f_b(p^k) = b \iff b^{p-1} \equiv 1 \pmod{p^k}$$
- **Caso $k = 2$ (Primos de Wieferich en base $b$):** $f_b(p^2) = b$ caracteriza exactamente los primos de Wieferich en base $b$ (ligados a la conjetura `abc` vía Silverman 1988; para $b = 2$ solo se conocen $1093$ y $3511$). Más aún, el residuo de primer orden codifica exactamente el **cociente de Fermat** $q_p(b) = \frac{b^{p-1}-1}{p} \bmod p$:
  $$\frac{f_b(p^2) - b}{p} \equiv b \cdot q_p(b) \pmod{p}$$
- **Caso $k \ge 3$:** $f_b(p^k) = b$ detecta primos súper-Wieferich de orden $k$.
- **Experimento `v4.1.0`:** barrido masivo multi-base ($b = 2 \dots 1000$) de puntos fijos $f_b(p^2) = b$, súper-Wieferich ($k \ge 3$) y espectro comparado de $q_p(b)$ frente a semiprimos, $p^p$ y HCN.

### 6.4 Puentes Certificados hacia la Hipótesis de Riemann (RH)
- **Criterio de Robin (1984) sobre antiprimos / HCN:** $\text{RH} \iff \sigma(n) < e^\gamma n \ln\ln n$ para todo $n > 5040$. Evaluación certificada sin error de punto flotante de la razón $\sigma(n)/(e^\gamma n \ln\ln n)$ sobre los generadores HCN / superabundantes de `ceexp`.
- **Criterio de Nicolas (1983) sobre primoriales $N_k = \prod_{i=1}^k p_i$:** $\text{RH} \iff \frac{N_k}{\varphi(N_k)} > e^\gamma \ln\ln N_k$ para todo $k \ge 1$. Medición certificada de la brecha con el motor propio (NTT + `ln`/`e` de alta precisión).

### 6.5 Campaña Inaugural de Fuerza Bruta (`v4.1.0`) y Tamiz Anti-Espejismo en 2 Fases
- **Matriz cruzada completa:** cruzar toda la familia de potencias ($x^k, x^x, p_n^{p_n}, S_{\mathcal{A}}$, potencias de $D_k^{(b)}$) contra todo el catálogo de `ceexp` (Engel, Pierce, Lüroth, CF, egipcias; operadores $f_b, r_b, M_g, \Phi_b, \mathcal{L}_b^{\mathcal{A}}$; analizadores `seismograph`, `modular_thermometer`, `root_chains`; búsqueda de subsucesiones compartidas, coalescencias y prefijos primos inéditos).
- **Tamiz científico en 2 fases (para explorar sin freno y filtrar con rigor):**
  1. **Fase 1 (Exploración masiva):** usar estadísticos robustos frente a colas pesadas (media geométrica / $\ln a_k$, cuantiles, entropía empírica, test KS — nunca promedios aritméticos crudos sobre CF/Lüroth) y corrección por comparaciones múltiples (Bonferroni / FDR) según el total $M$ de celdas evaluadas.
  2. **Fase 2 (Confirmación fuera de muestra a $10\times$–$100\times$):** extender únicamente las anomalías sobrevivientes a un orden de magnitud superior. Descartar inmediatamente lo que derive o se diluya; promover a demostración algebraica, detección de relaciones (PSLQ) y envío a OEIS las cifras o subsucesiones que se estabilicen.

### 6.6 Potencias Perfectas ($g(n) \ge 2$) y Matriz Prima–Prima $M_{i,j} = p_i^{p_j}$
- **Clasificación por multiplicidad de raíces enteras exactas:** Para $n = \prod p_i^{e_i}$, sea $g(n) = \gcd(e_1, \dots, e_r)$. El número de raíces enteras no triviales ($k \ge 2$) de $n$ es $d(g(n)) - 1$:
  - **Ceros de la función ($g(n) = 1$, sin raíces enteras puras):** todos los primos ($2, 3, 5, 7, 11, \dots$) y los compuestos libres de potencias perfectas (como $6, 10, 21$).
  - **Potencias perfectas (`OEIS A001597`, $g(n) \ge 2$):** $4, 8, 9, 16, 25, 27, 32, 36, 49, 64, \dots$, donde $g(16) = 4$ tiene 2 raíces exactas ($\sqrt{16}=4, \sqrt[4]{16}=2$) y $g(64) = 6$ tiene 3 ($\sqrt{64}=8, \sqrt[3]{64}=4, \sqrt[6]{64}=2$). Coinciden exactamente con los ceros de acarreo de `root_chains` y satisfacen la identidad exacta de Goldbach–Euler $\sum_{n \in \text{A001597},\, n \ge 4} (n - 1)^{-1} = 1$.
  - **Contraste a probar:** `A001597` estratificada por $g(n)$ vs. primos y compuestos con $g(n) = 1$ bajo expansiones, `root_chains` y $f_b$.
- **Matriz prima–prima $M_{i,j} = p_i^{p_j}$ y triángulo superior ($p_j \ge p_i$, diagonal = $p_n^{p_n}$):**
  - **Fila $p_i = 2$ (`OEIS A034785`:** $4, 8, 32, 128, 2048, \dots$**):** números de Mersenne $+ 1$; bajo $f_b(2^{p_j})$ colapsa exactamente a $1$ (si $b$ es impar) o $0$ (si $b$ es par).
  - **Estabilidad $p_i$-ádica exacta en cada fila impar ($p_i \nmid b$):** por §6.2,
    $$f_b(p_i^{p_{j+1}}) \equiv f_b(p_i^{p_j}) \equiv \omega_{p_i}(b) \pmod{p_i^{p_j}}$$
    de modo que cada fila $i$ revela progresivamente los dígitos base-$p_i$ de un único irracional/raíz de la unidad $p_i$-ádica (p. ej. para $p_i = 5, b = 2$, $f_2(5^2)=7=12_5$, $f_2(5^3)=57=212_5$, revelando $\sqrt{-1} \in \mathbb{Z}_5$).
  - **Constantes características de primos por fila:** $\Theta_{p_i} = \sum_{q \in \mathbb{P}} p_i^{-q}$ (para $p_i = 2$, constante prima binaria `OEIS A051006`, irracional probada) y sus colas triangulares $\sum_{q \ge p_i} p_i^{-q}$, además de potencias $2^x$ con $x \in D_k^{(b)}$ ($2^{c/b^k}$ algebraicos en $(1, 2)$).
- **Pruebas de estrés y barrido de fuerza bruta sobre dimensiones de hipercubo con radio racional/entero ($k^2$ y $4m^2$: `1, 4, 16, 36, 64, ...`, `OEIS A016742`):**
  - Extender la constante $C = 0.14163664100144\dots$ (y variante sin el `1` inicial) a $10^5$–$10^6$ dígitos para someter a prueba de estrés la CF (resonancias polinomiales crecientes: ya verificado pico de 80 dígitos en $a_{82}$ y ley exacta $\times 10$), Engel, Pierce y Lüroth, además del pipeline completo `constante -> Engel/Pierce y convergentes q_k -> f_b`.
  - Cruce masivo en `ExperimentMatrix` con todos los demás datos y operadores nicolianos ($f_b$, $r_b$, $N_b$, $g_b$, $M_g$, $\Phi_b$, $\mathcal{L}_b^{\mathcal{A}}$, prefijos decimales $P_k$ y bloques $B_m$, detección automática de prefijos semiprimos $3q$ vía $f_b(P_k) = b^3$ y familias $D_k^{(b)}$, $\mathbb{P}$, semiprimos y HCN) bajo el tamiz en 2 fases de §6.5.
- **Variante pseudo-euclidiana $\mathbb{R}^{p,1}$ / 4.º Problema de Landau ($4m^2 + 1$: `5, 17, 37, 65, 101, 145, 197, 257, ...`) y ceros semiprimos de la Anti-Nicoliana $g_b(pq) = 0$:**
  - Todos sus factores primos son pitagóricos ($p \equiv 1 \pmod 4$) y su constante $0.5173765101\dots$ reproduce resonancias polinomiales de 80 dígitos en CF (`a_78`) con bloques $B_m \equiv 1 \pmod 4$.
  - En los primeros 200 términos ($57$ primos), $f_b(4m^2 + 1) = b$ atrapa como único impostor común en $b \in \{2, 3, 5, 10\}$ al **número de Carmichael $46{,}657 = 6^6 + 1 = 13 \times 37 \times 97$**, y todos los semiprimos $5q$ fijan $f_2(5q) = 32$, $g_2(5q) = 28$.
  - **Ceros semiprimos no-Wieferich de $g_2 = \mu * f_2$:** el único cero en $m \le 200$ es **$20{,}737 = 12^4 + 1 = 89 \times 233$** ($f_2(20737) = 4$ porque $\operatorname{ord}_{89}(2) = 11$ y $\operatorname{ord}_{233}(2) = 29$ dividen ambos a $20737 - 2$, dando $g_2(pq) = 4 - 2 - 2 = 0$). Barrer en `v4.1.0` todos los ceros semiprimos $g_b(pq) = 0$ (donde $f_b(pq) = 2b$) en $4m^2 + 1$ y en semiprimos generales hasta $10^7$+.

---

## 7. Frontera Computable de Constantes Incomputables ($\Omega_U$ de Chaitin y Sismógrafo *Busy Beaver*)

- **Objeto:** Para una máquina universal de prefijo libre $U$ minimalista implementada en Rust, las aproximaciones racionales/diádicas exactas por la izquierda (*left-c.e.*):
  $$\Omega_{L,T} = \sum_{\substack{|p| \le L \\ U(p)\text{ para en }\le T\text{ pasos}}} 2^{-|p|} \;\nearrow\; \Omega_U$$
- **Líneas a probar en `ceexp` (ideal para CPU paralela en `v4.1` y GPU masiva en `v5.0`):**
  1. **Certificación del prefijo exacto de $\Omega_U$:** combinar la simulación masiva hasta $T$ pasos (cota inferior exacta $L_T$) con un demostrador/filtro estático de no-parada para programas cortos (cota superior exacta $U_T$ dada por el peso de los programas aún no decididos), y alimentar el intervalo riguroso $[L_T, U_T]$ al certificador de `ceexp` para emitir los primeros términos certificados de Engel, Pierce, Lüroth y CF de $\Omega_U$ hasta chocar con el horizonte de indecidibilidad (estilo Calude–Dinneen–Shu 2002 / $BB(5)$).
  2. **Sismógrafo de la incomputabilidad:** registrar las expansiones de $\Omega_{L,T}$ conforme crece $T$ ($10, 10^2, 10^4, 10^6, \dots$) y medir con `seismograph` los saltos en cascada que producen las paradas tardías de programas estilo *Busy Beaver*.

---

## 8. Hipercubos Pseudo-Euclidianos $\mathbb{R}^{p,q}$ Guiados por Aritmética y Cuboides en $\mathbb{R}^{2,1}$

Extensión geométrico-aritmética del experimento de cajas con ejes reales ($+1$) e imaginarios ($i$, aporte $-1$), separando la combinatoria trivial ($p - q$) de las dos familias profundas:

### 8.1 Camino A — Hipercubos $\mathbb{R}^{p,q}$ guiados por funciones aritméticas ($d_N^2 = \sum_{k=1}^N s_k^2$)
- **Hipercubo de Mertens ($\mu(k)$):** eje $k$ real ($1$) si $\mu(k)=+1$, imaginario ($i$) si $\mu(k)=-1$, omitido ($0$) si $\mu(k)=0$.
  - $d_N^2 = M(N) = \sum_{k=1}^N \mu(k)$: cada cancelación $d_N = 0$ es un cero exacto de Mertens (en $N \le 200{,}000$: $2{,}179$ ceros, primeros: $2, 39, 40, 58, 65, 93, 101, 145, \dots$), y la cota $|d_N| = O(N^{1/4+\varepsilon})$ es equivalente a la Hipótesis de Riemann.
  - Línea `ceexp`: certificar la envolvente $|d_N|/N^{1/4}$, los ceros consecutivos y los cambios de régimen real $\leftrightarrow$ imaginario en escalas grandes ($10^8$–$10^{10}$ con las cribas propias), además de pasar la sucesión de ceros por expansiones y $f_b$.
- **Hipercubo de Chebyshov ($p_k \bmod 4$):** eje $k$ real ($1$) si $p_k \equiv 1 \pmod 4$ e imaginario ($i$) si $p_k \equiv 3 \pmod 4$.
  - $d_N^2 = \#\{p \equiv 1\} - \#\{p \equiv 3\}$: en $p \le 200{,}000$ ($17{,}983$ primos impares), la diagonal es imaginaria el **$99.94\,\%$** del tiempo, empata en $d_N = 0$ solo $10$ veces (empezando en $p = 5, 17, 41, 461, 26{,}833$) y cruza por primera vez a real puro en **$p = 26{,}861$** ($d^2 = +1$).
  - Línea `ceexp`: barrido paralelo de cruces real/imaginario hasta $10^9$+ y comparación con caracteres $\chi_q(p_k)$ en otros módulos ($q = 3, 5, 8, 12$).

### 8.2 Camino B — Ladrillos de Euler y Cuboides Perfectos en $\mathbb{R}^{2,1}$ (aristas $(a, b, ci)$)
- **Familia nula exacta ($d = 0$):** toda terna pitagórica $(a, b, c)$ forma automáticamente un **cuboide perfecto nulo en $\mathbb{R}^{2,1}$** con aristas $(a, b, ci)$, caras exactas $(c,\; bi,\; ai)$ y diagonal espacial $0$ (p. ej. $(3, 4, 5i)$).
- **Imposibilidad con 1 sola cara nula ($c = a$):** equivale a que $b^2 + a^2$ y $b^2 - a^2$ sean ambos cuadrados — imposible por el teorema de Fermat (1640) sobre números congruentes.
- **Equivalencia con el problema abierto de Euler (1719):** un cuboide perfecto no nulo en $\mathbb{R}^{2,1}$ con $c > \sqrt{a^2+b^2}$ equivale biyectivamente a un cuboide perfecto euclidiano clásico $(a, b, g)$ con diagonal espacial $c$.
- **Línea `ceexp`:** barrido masivo de **ladrillos de Euler en $\mathbb{R}^{2,1}$** (las 3 diagonales de cara exactas) y de los regímenes no nulos $c < a < b$ y $a < c < b$ (sistemas $u^2+c^2=a^2, v^2+c^2=b^2, u^2+v^2+c^2=g^2, u^2+v^2+2c^2=f^2$) con el motor `v4.0` / GPU `v5.0`.

---

## 9. Áreas con Asíntotas, Empaquetamientos Enteros de Bolas (2D Apolonio / $\mathbb{Z}[i]$ y 3D Soddy) e Integración Certificada

Origen de la rama: pregunta sobre áreas bajo curvas con asíntotas en $x = 0$ y $y = 0$, si el llenado con bolas infinitesimales sirve para integrar rápido, cómo aparecen patrones aritméticos en la sucesión de curvaturas (reales, imaginarias y en $\mathbb{R}^n$), qué ocurre con las «trampas de llenado» / dinámica de monedas, y cómo diseñar un motor de integración certificada nativo en `ceexp`.

### 9.1 Curvas con asíntotas en $x = 0$ y $y = 0$ bajo la teoría nicoliana
- **Divisoria exacta $y = 1/x$:** tender a $0$ en ambos ejes no garantiza área finita ($\int_0^1 \frac{dx}{x} = \int_1^\infty \frac{dx}{x} = \infty$, porque cada duplicación de $x$ contiene un bloque de área $\ge 1/2$). El área total en $(0, \infty)$ es finita si la curva diverge más lento que $1/x$ en $0^+$ y decae más rápido que $1/x$ en $\infty$ (p. ej. $\int_0^\infty \frac{dx}{\sqrt{x}(1+x)} = \pi$, la simétrica $xy(x+y)=2$, o $e^{-x}|\ln x|$ ligada a $\gamma$).
- **Esqueleto nicoliano en $y = b/x$:** sobre primos $p > b$ (y pseudoprimos de Fermat / Carmichael), $N_b(p) = \frac{b^p \bmod p}{p} = \frac{b}{p}$ yace exactamente sobre la hipérbola $y = b/x$ (suma prima divergente $\sum N_b(p) \sim b \ln\ln X$; cuadrado convergente $b^2 P(2)$).
- **Detector de convergencia por Cadenas Leonianas (Paper 9):**
  - **Modelo A ($b = 1$):** sobre $u_j = \{1/j\}$ dispara infinitos acarreos espaciados exponencialmente ($j \approx e^m$), mientras que sobre curvas de área finita ($1/j^2$) los acarreos se congelan tras un número finito de pasos.
  - **Modelo B ($b \ge 2$, dualidad retrospectiva):** comprime incluso la hipérbola divergente $1/j$ en la constante exacta $\Lambda_b = \sum_{j=1}^\infty \{1/j\} b^{-j} = \ln\bigl(\frac{b}{b-1}\bigr) - \frac{1}{b}$ (para $b = 2$: $\ln 2 - \frac{1}{2}$).
  - **Polígono de Parra:** $1/j$ genera una espiral logarítmica expansiva de radio $\sim N/\sqrt{1 + 4\pi^2}$; una cola integrable congela el ángulo en un rayo recto.

### 9.2 Relleno físico con bolas (Vitali / Descartes) vs. Integración Certificada en Bolas `[m ± r]`
- **Prueba empírica en vivo ($\text{Área} = \frac{1}{2} - \frac{\pi}{8} \approx 0.107300918301276$):**
  - El relleno literal *greedy* con bolas disjuntas cubre el $100\,\%$ en el límite (Teorema de Vitali), pero tras $200{,}000$ bolas exactas de Apolonio el error sigue en $1.14 \times 10^{-4}$ (pendiente log-log $-0.5316 \implies D_2 \approx 1.3058$, frente al teórico $1.305688\dots$).
  - Sobre la exacta misma integral con singularidad de derivada infinita, la cuadratura **`tanh–sinh`** alcanza error $1.39 \times 10^{-17}$ en solo **$51$ nodos** (y ya supera a $200{,}000$ bolas con $13$ nodos).
- **Círculos de Ford y conexión `A4.1` + `A4.4`:** las tangencias $|p_1 q_2 - p_2 q_1| = 1$ son exactamente las matrices $2\times 2$ de `certify_rec_cf`, y el área total en $[0, 1]$ satisface
  $$\frac{\pi}{4}\sum_{q=1}^{\infty}\frac{\varphi(q)}{q^4} = \frac{45\,\zeta(3)}{2\,\pi^3} = 0.87228404106562797617519753217122587\dots$$
  (certificado a $35$+ dígitos por `ceexp.zeta_interval` + `pi_interval`; cola asintótica exacta $\frac{3}{4\pi Q^2} \approx 0.238732/Q^2$).
- **Hoja de ruta para un motor nativo de integración certificada en `ceexp` (`v4.1`–`v5.0+`):**
  1. **Aritmética de bolas en Rust (`Ball { mid: Int, exp: i64, rad: Mag }`):** un solo `Int` + radio redondeado hacia arriba en ~12 bytes (~2× menos RAM y ~2–4× menos productos que `[lo, hi]` a alta precisión).
  2. **Integración 1D certificada paralela:** `tanh–sinh` / Gauss–Legendre multi-hilo sobre `ceexp-bigint` + `rayon` + descomposición por bloques exactos de Euler–Maclaurin (Paper 9) para singularidades/asíntotas, validada con *harness* alternado frente a `mpmath`, `scipy` y `python-flint`/Arb + certificados SHA-256 portables.
  3. **Integración en alta dimensión con Hiperuniformidad Clase-I (candidato a paper):** usar **Cadenas Leonianas deterministas ($b = 1$, $S(\omega) \sim \omega^2$)** como generador de cuadratura hiperuniforme en dimensión $d = 2\dots 50$ y compararlo con Monte Carlo, Sobol y Halton.

### 9.3 Sucesiones enteras de curvaturas: Apolonio 2D ($\mathbb{Z}$ y $\mathbb{Z}[i]$), Soddy 3D ($\mathbb{Z}[\omega]$) y límite dimensional $\mathbb{R}^n$
- **Teorema de Soddy–Gosset en $\mathbb{R}^n$:** $(\sum_{j=1}^{n+2} k_j)^2 = n\sum_{j=1}^{n+2} k_j^2 \implies k_{\text{nueva}} = \frac{2}{n-1}\sum_{j=1}^{n+1} k_j - k_{\text{vieja}}$. El factor $\frac{2}{n-1}$ es entero **únicamente para $n = 2$ (factor $2$) y $n = 3$ (factor $1$)**; para $n \ge 4$ aparecen denominadores y solapamientos.
- **Trilogía aritmética verificada en vivo para cruzar con `ceexp` en `v4.1.0`:**
  1. **Apolonio 2D real $(0, 1, 1, 4)$:** solo residuos $\{0, 1, 4, 9, 12, 16\} \pmod{24}$; todos los primos cumplen $p \equiv 1 \pmod{24}$ (`73, 97, 193, 313, ...`), $D_2 \approx 1.3057$, grupo en $\mathrm{SO}(3,1)$ (enlazado con §8 y con la refutación de 2023 de la Conjetura Local–Global).
  2. **Apolonio 2D complejo en enteros gaussianos $\mathbb{Z}[i]$ (`(0, 1, 2i, 3+4i)` — mezcla de bola real e imaginaria):**
     - En el borde ($k_1 = 0$) genera **todas las ternas pitagóricas** $k = (u + vi)^2$: `3+4i`, `8+6i`, `5+12i`, `15+8i`, `7+24i`, `21+20i`, `35+12i`, `9+40i`…
     - Ninguna bola hija vuelve a ser puramente real ni puramente imaginaria; sus normas $|k|^2 = a^2 + b^2$ preservan las mismas $6$ clases $\{0, 1, 4, 9, 12, 16\} \pmod{24}$ y $D_{\text{eff}} \approx 1.310$, con primera norma prima en **`63 + 80i`** ($|k|^2 = 10{,}369 \equiv 1 \pmod{24}$).
     - En $\mathbb{R}^{p,q}$, las bolas reales ($r^2 > 0$), imaginarias ($r^2 < 0$) y el cono nulo ($r = 0$) particionan conjuntamente el $100\,\%$ del espacio.
  3. **Esferas de Soddy 3D `(0, 0, 1, 1, 1)` ($k_{\text{nueva}} = a + b + c + d - k_{\text{vieja}}$):**
     - Excluye el $100\,\%$ de $k \equiv 2 \pmod 3$ (solo aparecen $k \equiv 0, 1 \pmod 3$); todos los primos $> 3$ son **primos de Eisenstein** $p \equiv 1 \pmod 3$ (`7, 13, 19, 31, 37, ...`), $D_3 \approx 2.4739$ (`2.437` en $50{,}000$ esferas).
     - **Efecto medido bajo `ceexp` (`analyze_modular_thermometer` en `3..259`):** en $b = 2$ elimina exactamente todas las potencias impares de $2$ ($2^{2m+1} \equiv 2 \pmod 3$: `4` extinciones vs. `7` en $\mathbb{Z}$; media $N_2$: `0.3348` vs. `0.2917`), mientras que en $b = 3$ preserva el $100\,\%$ de las extinciones (`5` de `5`).
  4. **Cuadrado unitario $a \times a$ (invariante de escala):** la bola central tiene $r_1 = a/2$ y las $4$ bolas de las esquinas $r_2 = a\frac{3 - 2\sqrt{2}}{2}$, de curvatura $k_2 = 6 + 4\sqrt{2} \in \mathbb{Z}[\sqrt{2}]$ (unidad fundamental de Pell, Paper 6); en hipercubos $1^n$, $r_2(n) = \frac{\sqrt{n}-1}{2(\sqrt{n}+1)} \to \frac{1}{2}$.
- **Experimentos `v4.1.0`:** barrido masivo de curvaturas 2D (Apolonio real + $\mathbb{Z}[i]$), 3D (Soddy) y cuadrado $\mathbb{Z}[\sqrt{2}]$ bajo `power_residue_batch`, `modular_thermometer`, $g_b = \mu * f_b$ y función zeta de Apolonio/Soddy $\zeta_{\mathcal{P}}(s) = \sum k^{-s}$.

### 9.4 Leyes de escala, equilibrio $\varepsilon^*$ y física de llenado (trampas y alcancía móvil)
- **Leyes de potencia acopladas por $D$:** al bajar la escala $\varepsilon \to 0$, $N(\varepsilon) \sim c_1 \varepsilon^{-D}$, $V_{\text{vacío}}(\varepsilon) \sim c_2 \varepsilon^{d-D} \to 0$, y $S(\varepsilon) \sim c_3 \varepsilon^{-(D-d+1)} \to \infty$ (en 3D, $V_{\text{vacío}} \sim \varepsilon^{0.526}$ y $S \sim \varepsilon^{-0.474}$, casi espejo exacto en torno a $D = 2.5$).
- **Equilibrio matemático único:** minimizando $J(\varepsilon) = V_{\text{vacío}}(\varepsilon) + \lambda S(\varepsilon)$ da $\varepsilon^* = \lambda \frac{(D-d+1)c_3}{(d-D)c_2}$ (lineal en $\lambda$ para cualquier $d$).
- **Clasificación de reducciones, movimiento y trampas:**
  - *Trampas topológicas:* moldes con interior vacío y área positiva (p. ej. $[0,1]^2 \setminus \mathbb{Q}^2$ o Cantor gordo) tienen área $> 0$ y capacidad de bolas $= 0$.
  - *Reducción parcial ($k < n$ ejes) o vibración interna de amplitud fija $A > 0$ en $m$ ejes:* toda dirección no reducida o con amplitud fija impone un tamaño efectivo $\varepsilon_{\text{ef}} \approx \varepsilon + A$ y bloquea el llenado en un techo fijo ($90.69\,\%$ en 2D hexagonal; *jamming* $\sim 64\text{–}74\,\%$ en 3D).
  - *Alcancía móvil:* velocidad constante no altera nada (relatividad galileana); agitación suave controlada (*tapping* / recocido mecánico) rompe trampas de *jamming* y eleva la densidad hacia el óptimo cristalino ($74.05\,\%$) o segrega por tamaño; agitación violenta ($a > g$) fluidiza y reduce la densidad (existe intensidad óptima de agitación).
  - *Frontera deformable $M(t)$ (globo, función suave o caos):* un globo al vacío alcanza $100\,\%$ de llenado sin aire solo si las piezas forman un bloque convexo sin huecos internos (p. ej. una única pila cilíndrica de monedas; en cuadrícula $2\times 2$ o hexagonal quedan túneles internos sellados del $21.46\,\%$ / $9.31\,\%$); las deformaciones conformes de Möbius en 2D preservan círculos y tangencias de Apolonio, mientras que las no conformes generan histéresis; una deformación pseudoaleatoria rápida ($\tau_{\text{deform}} \ll \tau_{\text{relleno}}$) impone una **escala límite dinámica $\varepsilon_{\text{din}}$** con vacío irreducible $\sim \varepsilon_{\text{din}}^{d-D} > 0$ (y guiada por Modelo A $b=1$ hiperuniforme mantiene fluctuaciones acotadas $O(1)$ frente al $\sqrt{t}$ difusivo).
