# Papers y Líneas de Investigación para `ceexp` v3.0

Este documento centraliza las nuevas líneas de investigación matemática proyectadas para el ciclo **v3.0** de `ceexp` (en paralelo al motor generador/operador descrito en `docs/plans/PLAN_ENGINE_V2_V3_RUST_ASM.md`).

---

## Línea A — El Mapa Radical–Copeland–Erdős ($\Phi_b$), Conjuntos de Cantor Aritméticos y Sismografía de Engel

**Título de trabajo (candidato Paper 15 / Serie v3.0):**  
*Carry-Free Radical Embeddings into the Copeland–Erdős Scale: Arithmetic Cantor Sets, Prime-Ratio Transcendence, and Engel Gap Seismography*

### 1. Definición Formal

Fijemos una base entera $b \ge 2$ y sea $p_1 < p_2 < p_3 < \cdots$ la sucesión de números primos. Para cada $j \ge 1$, definimos la longitud en base $b$ del $j$-ésimo primo y los desplazamientos acumulados:

$$L_j := \lfloor \log_b p_j \rfloor + 1, \qquad S_0 := 0, \qquad S_j := \sum_{i=1}^{j} L_i.$$

Dado que $b^{L_j - 1} \le p_j < b^{L_j}$, el bloque $p_j b^{-S_j}$ ocupa exclusivamente las posiciones de dígitos $\{S_{j-1}+1, \dots, S_j\}$ de la constante de Copeland–Erdős:

$$\mathcal{C}_b = \sum_{j=1}^{\infty} p_j \, b^{-S_j}.$$

Para cualquier subconjunto de primos $A \subseteq \mathbb{P}$, definimos la **constante de Copeland–Erdős enmascarada**:

$$\Phi_b(A) := \sum_{p_j \in A} p_j \, b^{-S_j} \in [0, \mathcal{C}_b].$$

Para todo entero positivo $n \in \mathbb{N}$, definimos el **mapa radical–Copeland–Erdős** evaluando $\Phi_b$ sobre el soporte primo de su radical $\operatorname{rad}(n) = \prod_{p \mid n} p$:

$$\Phi_b(n) := \Phi_b\bigl(\{p \in \mathbb{P} : p \mid n\}\bigr) = \sum_{p_j \mid n} p_j \, b^{-S_j}.$$

**Ejemplos en base $b = 10$:**
- $\Phi_{10}(2) = 0.2$, $\Phi_{10}(3) = 0.03$, $\Phi_{10}(5) = 0.005$
- $\Phi_{10}(6) = \Phi_{10}(12) = 0.2 + 0.03 = 0.23$
- $\Phi_{10}(10) = 0.2 + 0.005 = 0.205$
- $\Phi_{10}(P_k\#) \xrightarrow{k \to \infty} \mathcal{C}_{10} = 0.235711131719\dots$

---

### 2. Teoremas Formalizados

#### Teorema 1 (Valuación sin acarreos e inyectividad sobre radicales)
Para toda base $b \ge 2$:
1. **Ausencia estricta de acarreos de cola:** Para todo $k \ge 0$,
   $$\sum_{j > k} p_j \, b^{-S_j} < b^{-S_k}.$$
   En consecuencia, $\Phi_b : \mathcal{P}(\mathbb{P}) \to [0, \mathcal{C}_b]$ es **estrictamente inyectiva** sobre todos los subconjuntos (finitos e infinitos) de primos y preserva el orden lexicográfico de sus secuencias indicadoras.
2. **Inyectividad sobre radicales:** Para cualesquiera $a, c \in \mathbb{N}$,
   $$\Phi_b(a) = \Phi_b(c) \iff \operatorname{rad}(a) = \operatorname{rad}(c).$$
3. **Homomorfismo aditivo en coprimos y valuación reticular:** Para cualesquiera $a, c \in \mathbb{N}$,
   $$\Phi_b(\operatorname{lcm}(a, c)) + \Phi_b(\gcd(a, c)) = \Phi_b(a) + \Phi_b(c).$$
   En particular, $\gcd(a, c) = 1 \implies \Phi_b(ac) = \Phi_b(a) + \Phi_b(c)$ sin acarreos en base $b$.

*Esquema de prueba:* La desigualdad estricta en (1) se cumple porque el único modo de alcanzar $b^{-S_k}$ sería que todos los dígitos desde $S_k + 1$ fueran $b - 1$, lo que exigiría $p_j = b^{L_j} - 1$ para todo $j > k$, imposible (para $b > 2$ son divisibles por $b-1$ cuando $L_j \ge 2$; para $b = 2$ existen infinitos primos $\equiv 1 \pmod 4$ que terminan en `01` en binario). Las partes (2) y (3) se siguen de la disyunción de soportes decimales y de que $A(\operatorname{lcm}(a,c)) = A(a) \cup A(c)$ y $A(\gcd(a,c)) = A(a) \cap A(c)$.

*Observación sobre multiplicidades:* Si se suman factores repetidos $\sum_{p_j \mid n} v_{p_j}(n)\, p_j b^{-S_j}$ sin colapsar a $\operatorname{rad}(n)$, aparecen acarreos entre bandas (ej. en $b=10$: $32 = 2^5 \mapsto 1.0$, $243 = 3^5 \mapsto 0.15$, invadiendo la banda de $p_1 = 2$). Colapsar a $\operatorname{rad}(n)$ es la condición necesaria y suficiente para preservar la independencia de bandas.

---

#### Teorema 2 (Conjunto de Cantor aritmético de dimensión de Hausdorff cero)
Sea $K_{\mathcal{C}, b} := \Phi_b(\mathcal{P}(\mathbb{P})) = \overline{\{\Phi_b(n) : n \in \mathbb{N}\}} \subset [0, \mathcal{C}_b]$. Entonces:
1. $K_{\mathcal{C}, b}$ es compacto, totalmente disconexo y perfecto (homeomorfo al espacio de Cantor $\{0, 1\}^{\mathbb{N}}$), con $\min K_{\mathcal{C}, b} = 0$ y $\max K_{\mathcal{C}, b} = \mathcal{C}_b$.
2. Su dimensión de Hausdorff es nula:
   $$\dim_H(K_{\mathcal{C}, b}) = 0$$
   (y en particular tiene medida de Lebesgue cero).

*Esquema de prueba:* Para cada $k \ge 1$, $K_{\mathcal{C}, b}$ queda cubierto por $2^k$ intervalos cerrados de diámetro a lo sumo $b^{-S_k}$. Por el Teorema de los Números Primos, $S_k \sim k \log_b k$. Luego, para todo $s > 0$,
$$\mathcal{H}^s(K_{\mathcal{C}, b}) \le \liminf_{k \to \infty} 2^k b^{-s S_k} = \liminf_{k \to \infty} \exp\bigl(k \ln 2 - s S_k \ln b\bigr) = 0.$$

---

#### Teorema 3 (Criterio de irracionalidad, medida diofántica y trascendencia por razón de primos)
Sea $A = \{q_1 < q_2 < \cdots\} \subseteq \mathbb{P}$ cualquier subconjunto **infinito** de primos (con $q_k = p_{j_k}$) y sea $b \ge 2$. Entonces:
1. **Irracionalidad incondicional:** $\Phi_b(A) \notin \mathbb{Q}$.
2. **Cota inferior de la medida de irracionalidad:**
   $$\mu\bigl(\Phi_b(A)\bigr) \ge \limsup_{k \to \infty} \frac{S_{j_{k+1} - 1}}{S_{j_k}} = \limsup_{k \to \infty} \frac{q_{k+1}}{q_k}.$$
3. **Criterio de trascendencia (vía Teorema de Roth):** Si $\limsup_{k \to \infty} \frac{q_{k+1}}{q_k} > 2$, entonces $\Phi_b(A)$ es **trascendente**.
4. **Criterio de Liouville:** Si $\limsup_{k \to \infty} \frac{q_{k+1}}{q_k} = \infty$, entonces $\Phi_b(A)$ es un **número de Liouville** (trascendente elementalmente).

*Esquema de prueba:*
- *(1)* Si $\Phi_b(A) \in \mathbb{Q}$, su expansión en base $b$ es eventualmente periódica de período $T$. Si existen infinitos huecos con $S_{j_{k+1}-1} - S_{j_k} \ge T$, el bloque periódico sería nulo, contradiciendo que $A$ sea infinito. En caso contrario, como $L_j \to \infty$, para todo $k$ suficientemente grande se cumple $j_{k+1} = j_k + 1$, por lo que $\Phi_b(A) - \mathcal{C}_b \in \mathbb{Q}$, contradiciendo la irracionalidad de $\mathcal{C}_b$.
- *(2)* Con $r_k = N_k / b^{S_{j_k}} = \Phi_b(\{q_1, \dots, q_k\})$, se tiene $0 < \Phi_b(A) - r_k < b^{-S_{j_{k+1}-1}} = (b^{S_{j_k}})^{-S_{j_{k+1}-1}/S_{j_k}}$. Además, por el Teorema de los Números Primos aplicado a la función de Chebyshev $\vartheta(x) = \sum_{p \le x} \ln p \sim x$, se obtiene $S_{\pi(x)} \sim \frac{x}{\ln b}$, de donde $\frac{S_{j_{k+1}-1}}{S_{j_k}} \sim \frac{q_{k+1}}{q_k}$.
- *(3) y (4)* Se siguen directamente de (2) por los teoremas de Roth (1955) y Liouville (1844).

**Corolario (Primos de Mersenne y Fermat):** Si existen infinitos primos de Mersenne, como dos exponentes primos impares consecutivos satisfacen $e_{k+1} - e_k \ge 2$, se tiene $q_{k+1}/q_k \gtrsim 4 > 2$, luego $\Phi_b(\mathbb{P}_{\text{Mersenne}})$ es trascendente en toda base $b \ge 2$. Análogamente, cualquier subconjunto infinito lacunario de primos con $q_{k+1}/q_k > 2 + \varepsilon$ produce números trascendentes explícitos en $K_{\mathcal{C}, b}$.

---

#### Teorema 4 (Fórmula exacta del sismógrafo de Engel en huecos de ceros)
Sea $r_k = \Phi_b(\{q_1, \dots, q_k\})$ con expansión de Engel finita exacta $[a_1, \dots, a_m]$ y producto acumulado $P_m = \prod_{i=1}^{m} a_i$. Sea $\delta_k := \Phi_b(A) - r_k \in \bigl[b^{-S_{j_{k+1}-1}-1},\; b^{-S_{j_{k+1}-1}}\bigr)$. Si la cola $\delta_k$ es suficientemente pequeña para no alterar los primeros $m$ pasos del algoritmo de Engel sobre $r_k$, entonces el residuo exacto tras $m$ pasos sobre $\Phi_b(A)$ es $x_m = P_m \delta_k$, y el $(m+1)$-ésimo término de Engel queda fijado exactamente por:

$$a_{m+1} = \left\lceil \frac{1}{P_m \, \delta_k} \right\rceil \asymp \frac{b^{S_{j_{k+1}-1}}}{P_m}.$$

---

#### Teorema 5 (Serie de Dirichlet, continuación meromorfa y momentos exactos de $\Phi_b$ y $\Delta_b$)
Para toda base $b \ge 2$ y todo $s \in \mathbb{C}$ con $\operatorname{Re}(s) > 1$, la serie de Dirichlet generada por el mapa radical $\Phi_b(n)$ factoriza exactamente como:

$$D_{\Phi, b}(s) := \sum_{n=1}^{\infty} \frac{\Phi_b(n)}{n^s} = \zeta(s) \cdot F_b(s), \qquad F_b(s) := \sum_{j=1}^{\infty} p_j^{1 - s} \, b^{-S_j}.$$

Como $b^{-S_j}$ decae más rápido que cualquier exponencial ($S_j \sim j \log_b j$), $F_b(s)$ es una **función entera** en todo $\mathbb{C}$. En consecuencia:
1. **Continuación meromorfa y evaluación en $s = 0$:** $D_{\Phi, b}(s)$ se extiende meromórficamente a todo $\mathbb{C}$ con un único polo simple en $s = 1$, contiene todos los ceros de $\zeta(s)$, y en $s = 0$ recupera exactamente la constante de Copeland–Erdős:
   $$D_{\Phi, b}(0) = \zeta(0)\, F_b(0) = -\frac{1}{2}\, \mathcal{C}_b.$$
2. **Media exacta de Cesàro (cancelación exacta de $p_j$):** El residuo en $s = 1$ da la media asintótica sobre todos los enteros, donde el factor $p_j$ se cancela exactamente con la densidad $1/p_j$:
   $$\mathbb{E}[\Phi_b] := \lim_{N \to \infty} \frac{1}{N} \sum_{n=1}^{N} \Phi_b(n) = \operatorname{Res}_{s=1} D_{\Phi, b}(s) = \sum_{j=1}^{\infty} b^{-S_j} =: \mathcal{L}_b.$$
   En base $10$, $\mathcal{L}_{10} = 0.111101010101010\dots$ (la constante indicadora de las fronteras de dígitos primos; verificada con $N = 200\,000$ a error $1.02 \times 10^{-7}$).
3. **Varianza exacta:** Por independencia asintótica de $\{p_j \mid n\}$ (CRT),
   $$\operatorname{Var}(\Phi_b) = \sum_{j=1}^{\infty} (p_j - 1)\, b^{-2 S_j}$$
   (en base $10$: $0.010204060010001\dots$, que concatena $p_j - 1$ en las posiciones dobles $2 S_j$).
4. **Media exacta del defecto de radical $\Delta_b(n) = \widetilde{\Phi}_b(n) - \Phi_b(n)$:**
   $$\lim_{N \to \infty} \frac{1}{N} \sum_{n=1}^{N} \Delta_b(n) = \sum_{j=1}^{\infty} \frac{1}{p_j - 1}\, b^{-S_j}$$
   (en base $10$: $0.1052667675\dots$; verificada con $N = 200\,000$ a error $6.56 \times 10^{-6}$).

---

#### Teorema 6 (Leyes cerradas exactas de Engel, Pierce y Fracciones Continuas para $\mathcal{L}_b$ — Conexión P1/P2/P3)
Para toda base entera $b \ge 2$, la constante media $\mathcal{L}_b = \sum_{j=1}^{\infty} b^{-S_j}$ satisface leyes cerradas explícitas gobernadas por la función contadora de primos $\pi(x)$:
1. **Expansión de Engel completa (exacta para todo $j \ge 1$):** Como $S_j = \sum_{i=1}^j L_i$ con $L_1 \le L_2 \le \cdots$, la representación $\mathcal{L}_b = \sum_{j=1}^{\infty} \frac{1}{b^{L_1} b^{L_2} \cdots b^{L_j}}$ ya está en forma canónica de Engel, luego por unicidad:
   $$a_j(\mathcal{L}_b) = b^{L_j} = b^{\lfloor \log_b p_j \rfloor + 1} \qquad (\forall j \ge 1).$$
   Es decir, la expansión de Engel de $\mathcal{L}_b$ es exactamente $b$ repetido $\pi(b-1)$ veces, seguido de $b^2$ repetido $\pi(b^2-1) - \pi(b-1)$ veces, seguido de $b^d$ repetido $\pi(b^d-1) - \pi(b^{d-1}-1)$ veces.
2. **Ley cerrada de Pierce (verificada para todo $3 \le b \le 15$):**
   $$\operatorname{Pierce}(\mathcal{L}_b) = \bigl[\, b - 1,\;\; (b+1)\, b^{\pi(b-1)-1} - 1,\;\; (b+1)\, b^{\pi(b-1)-1},\;\; \dots \,\bigr].$$
3. **Estructura de Fracción Continua (verificada para $b \ge 8$):**
   $$\operatorname{CF}(\mathcal{L}_b) = \left[0,\; b-1,\; \left\lfloor \frac{(b+1)\, b^{\pi(b-1)-1}}{b-1} \right\rfloor,\; b-1,\; a_4(b),\; b^2 - 2,\; 1,\; b-1,\; \dots\right],$$
   donde $a_4(b)$ captura el bloque de longitud $\pi(b^2 - 1) - \pi(b - 1)$ (en base $10$: $a_4(10) = 112121212121212121212121212121212121212$).

---

#### Teorema 7 (Identidad exacta de discrepancia e hiperuniformidad Clase I — Conexión P9)
Para todo entero $L \ge 1$ y toda base $b \ge 2$, la suma acumulada de $\Phi_b(n)$ satisface la **identidad exacta**:

$$\sum_{n=1}^{L} \Phi_b(n) = L \cdot \mathcal{L}_b - R_b(L), \qquad R_b(L) := \sum_{j=1}^{\infty} (L \bmod p_j)\, b^{-S_j} \in [0, \mathcal{C}_b).$$

En consecuencia:
1. La discrepancia $\sum_{n=1}^{L} (\Phi_b(n) - \mathcal{L}_b) = -R_b(L)$ permanece **uniformemente acotada** en $(-\mathcal{C}_b, 0]$ para todo $L \ge 1$, lo que convierte a $(\Phi_b(n))_{n \ge 1}$ en una sucesión estrictamente **hiperuniforme de Clase I**.
2. El residuo $R_b(L)$ es una codificación decimal sin acarreos del vector de residuos CRT $(L \bmod p_1, L \bmod p_2, \dots)$, con media y varianza exactas:
   $$\mathbb{E}[R_b] = \frac{\mathcal{C}_b - \mathcal{L}_b}{2}, \qquad \operatorname{Var}(R_b) = \sum_{j=1}^{\infty} \frac{p_j^2 - 1}{12}\, b^{-2 S_j}.$$
3. $R_b(L)$ alcanza sus mínimos locales extremos en múltiplos de primoriales $L = m \cdot P_k\#$ ($R_b(L) < b^{-S_k}$) y sus máximos en $L = m \cdot P_k\# - 1$.

---

#### Teorema 8 (Semiplano libre de ceros de $F_b(s)$ y equivalencia en la franja crítica — Conexión P13/P14)
Para toda base $b \ge 2$, el término dominante $2^{1-s} b^{-S_1}$ supera estrictamente a $\sum_{j \ge 2} p_j^{1-\operatorname{Re}(s)} b^{-S_j}$ en todo el semiplano $\operatorname{Re}(s) > \sigma_0(b)$ con $\sigma_0(b) < 0$ (calculado numéricamente: $\sigma_0(2) \approx -1.34$, $\sigma_0(3) \approx -2.65$, $\sigma_0(10) \approx -2.92$, $\sigma_0(16) \approx -3.91$). Por tanto, $F_b(s)$ **no se anula en la franja crítica $0 \le \operatorname{Re}(s) \le 1$**, y los ceros de $D_{\Phi, b}(s) = \zeta(s) F_b(s)$ en $\operatorname{Re}(s) > 0$ coinciden **exactamente** con los ceros no triviales de la función zeta de Riemann $\zeta(s)$. Además, sobre el eje real $F_b(\sigma) > 0$ para todo $\sigma \in \mathbb{R}$, por lo que todos los ceros de $F_b(s)$ son estrictamente complejos con $\operatorname{Re}(s) \le \sigma_0(b) < 0$ (ej. en $b = 10$: $s \approx -3.124801 + 23.478342\,i$, $s \approx -3.001269 + 37.983022\,i$, $s \approx -3.490351 + 85.807757\,i$, verificados a $|F_{10}(s)| < 10^{-14}$).

---

#### Teorema 9 (Expansión exacta en sumas de Ramanujan y espectro puro de Bragg)
Para todo entero $n \ge 1$ y toda base $b \ge 2$, el mapa radical admite la expansión exacta en sumas de Ramanujan $c_{p_j}(n) = \sum_{r=1}^{p_j-1} e^{2\pi i r n / p_j}$:

$$\Phi_b(n) = \mathcal{L}_b + \sum_{j=1}^{\infty} b^{-S_j}\, c_{p_j}(n) = \mathcal{L}_b + \sum_{j=1}^{\infty} b^{-S_j} \sum_{r=1}^{p_j - 1} e^{2\pi i r n / p_j}.$$

(Verificada numéricamente para $n = 1 \dots 499$ en $b = 10$ con error máximo $2.78 \times 10^{-17}$.) En consecuencia:
1. El espectro discreto de Fourier de $\Phi_b(n)$ es un **peine puro de Bragg** soportado exclusivamente en frecuencias racionales $r/p_j$ ($1 \le r < p_j$), donde cada pico tiene altura exacta $b^{-S_j}$ (independiente de $r$ y sin el factor $p_j$).
2. Por ortogonalidad de las sumas de Ramanujan ($\mathbb{E}[c_{p_j}^2] = \varphi(p_j) = p_j - 1$), se recupera en una línea la varianza exacta $\operatorname{Var}(\Phi_b) = \sum_{j=1}^{\infty} (p_j - 1)\, b^{-2 S_j}$.

---

#### Teorema 10 (Trampa de Lüroth de $\mathcal{L}_b$ y monotonía en sucesiones de divisibilidad — Conexión P3/P11)
1. **Trampa de `2`s en Lüroth para $\mathcal{L}_b$:** Para toda base $b \ge 4$, tras el primer término $d_1 = b$, la expansión de Lüroth de $\mathcal{L}_b$ entra en una racha exacta de `2`s de longitud $r(b) \approx (\pi(b-1) - 1)\log_2 b$ (verificada: $r(4)=r(5)=2$, $r(6)=r(7)=5$, $r(8\dots 11) \ge 7$).
2. **Enclaustramiento pitagórico:** Para toda terna pitagórica primitiva $x^2 + y^2 = z^2$, como $60 \mid xyz$, se cumple $\Phi_{10}(x^2 y^2 z^2) = \Phi_{10}(xyz) \in [0.235, \mathcal{C}_{10}]$ y $\Delta_{10}(x^2 y^2 z^2) / \Phi_{10}(x^2 y^2 z^2) \ge 1$.
3. **Monotonía de divisibilidad (Fibonacci y Lucas):** Para toda sucesión de divisibilidad fuerte ($n \mid m \implies u_n \mid u_m$, como Fibonacci $F_n$), el mapa $\Phi_b(u_n)$ es monótono por inclusión de bits primos: $n \mid m \implies \Phi_b(u_n) \le \Phi_b(u_m)$.

---

#### Teorema 11 (Derivada discreta, autocovarianza exacta en doble escala e Integral infinita de Borwein — Conexión P14)
1. **Autocovarianza exacta en todo desfase $h \ge 1$:** Para toda base $b \ge 2$ y todo $h \ge 1$,
   $$\operatorname{Cov}\bigl(\Phi_b(n), \Phi_b(n+h)\bigr) = \sum_{j=1}^{\infty} c_{p_j}(h)\, b^{-2 S_j}$$
   (verificada para $h \in \{1,2,3,4,5,6,10,30\}$ en $b=10$ con error $\le 1.38 \times 10^{-8}$). En particular, la derivada discreta $\nabla \Phi_b(n) = \Phi_b(n) - \Phi_b(n-1)$ exhibe anti-correlación extrema $\rho_1(\Phi_{10}) \approx -0.98990$ (por coprimalidad de $n$ y $n-1$), mientras que en primoriales la correlación tiende a $+1$ ($\rho_{30} \approx +0.99999$).
2. **Integral infinita de Borwein–Copeland–Erdős (sin ruptura):** Para toda base entera $b \ge 2$ (incluyendo $b = 2$ y $b = 3$), se cumple estrictamente la condición de Borwein $\sum_{j=2}^{\infty} p_j b^{-S_j} < 2 b^{-S_1}$. Por tanto, el producto infinito de funciones $\operatorname{sinc}$ no se rompe jamás:
   $$\frac{2}{\pi} \int_{0}^{\infty} \prod_{j=1}^{\infty} \operatorname{sinc}\bigl(p_j b^{-S_j}\, x\bigr)\, dx = \frac{b^{S_1}}{2} = \begin{cases} 2 & \text{si } b = 2, \\ b/2 & \text{si } b \ge 3. \end{cases}$$

---

#### Teorema 12 (Asimetría de paridad bajo composición con operadores nicolianos $f_a(n) = a^n \bmod n$)
Al componer el mapa radical $\Phi_b$ con el operador de residuo modular $f_a(n) = a^n \bmod n$:
- Si $a$ es **par** ($a = 2, 10$), $2 \mid f_a(n)$ ocurre para todo $n$ par y aproximadamente la mitad de los impares (densidad $\approx 3/4$), disparando la media en base $10$ a $\mathbb{E}[\Phi_{10}(f_2(n))] \approx 0.1746 \approx 1.57\,\mathcal{L}_{10}$.
- Si $a$ es **impar** ($a = 3, 5$), $f_a(n)$ es siempre impar para todo $n$ par (densidad de pares $\approx 1/4$), desplomando la media a $\mathbb{E}[\Phi_{10}(f_3(n))] \approx 0.0543 \approx 0.49\,\mathcal{L}_{10}$ y $\mathbb{E}[\Phi_{10}(f_5(n))] \approx 0.0398 \approx 0.36\,\mathcal{L}_{10}$.
- Bajo la derivada aritmética clásica $n'$, $\Phi_b(\gcd(n, n'))$ aísla exactamente los factores primos repetidos de $n$ sin acarreos (ej. $\Phi_{10}(\gcd(12, 12')) = \Phi_{10}(4) = 0.2$; $\Phi_{10}(\gcd(36, 36')) = \Phi_{10}(12) = 0.23$).

---

### 3. Evidencia Numérica Inicial (Base $b = 10$, 200 primos, 603 dígitos certificados)

1. **Primoriales $\Phi_{10}(P_k\#)$ vs $\text{Engel}(\mathcal{C}_{10})$:**
   - El número de términos exactos de $\text{Engel}(\mathcal{C}_{10})$ capturados por $\Phi_{10}(P_k\#)$ escala como $\sqrt{2\ln(10)\,S_k} \approx 2.146\sqrt{S_k}$ (ej. $k=20$, $p_{20}=71$, $S_{20}=36$: $13$ términos exactos vs predicción $12.88$).
   - La longitud total $\text{len}(\text{Engel}(\Phi_{10}(P_k\#)))$ **no es monótona** ($30 \to 25$ de $k=13$ a $k=14$; $35 \to 32$ de $k=17$ a $k=19$; $49$ en $k=20$).
2. **Knockout de un solo primo ($\mathcal{C}_{10} - p_r 10^{-S_r}$):**
   - Todos los saltos en el primer término divergente son estrictamente positivos ($\Delta \ge +1$), con índice de divergencia $m(r) \approx 2.15\sqrt{S_r}$ y amplitud altamente sensible a la fase del residuo (desde $\Delta = +1$ en $p_{23}=83$ hasta $\Delta = +19\,799$ en $p_{21}=73$).
3. **Sismógrafo en subconjuntos dispersos:**
   - **Primos de Mersenne:** $[33, 77, 115, \mathbf{2000}, \mathbf{55\,195\,772}, \dots]$ al cruzar el hueco entre $p=7$ y $p=31$.
   - **Primos de Fermat:** $[29, 67, 200, \dots, \mathbf{3\,125\,000}, \mathbf{2.8299 \times 10^{88}}]$ (explosión de $89$ dígitos en $a_{12}$ al cruzar el hueco de ceros entre $p=17$ y $p=257$).

---

### 4. Preguntas Abiertas y Extensiones para v3.0
- **Dualidad Engel–Copeland–Erdős:** Comparar $\Phi_b(A)$ con el mapa en escala Engel pura $\Psi(A) = \sum_{k \ge 1} \frac{1}{q_1 \cdots q_k}$ (cuyo límite sobre $\mathbb{P}$ es la constante de recíprocos de primoriales relacionada con OEIS A064648).
- **Aritmética de conjuntos suma:** ¿Qué estructura tienen $K_{\mathcal{C}, b} + K_{\mathcal{C}, b}$ y los cocientes $\Phi_b(a)/\Phi_b(c)$?
- **Certificación de subconjuntos densos:** Calcular con `ceexp` v2.0/v3.0 las distribuciones estadísticas de Engel, CF y Lüroth para $\Phi_b(p \equiv 1 \pmod 4)$, $\Phi_b(p \equiv 3 \pmod 4)$ y $\Phi_b(\text{primos gemelos})$ hasta $10^6$ dígitos.
- **No-monotonicidad de $\text{len}(\text{Engel}(\Phi_b(P_k\#)))$:** Caracterizar las caídas de longitud y su relación con la factorización de $P_k\#$ o del numerador entero de $\Phi_b(P_k\#)$.

---

## Línea B — Detección de Multiplicidades ("Nicolianas" y Defecto de Radical $\Delta_b$) sobre Ternas $abc$

**Motivación:** En polinomios, el teorema de Mason–Stothers (la versión polinómica de la conjetura $abc$) se demuestra con la derivada formal $f'(x)$ porque esta cumple dos propiedades simultáneas: detecta factores repetidos (regla de Leibniz: $(x-r)^e \mid f \implies (x-r)^{e-1} \mid f'$) y respeta la suma ($a + b = c \implies a' + b' = c'$). En $\mathbb{Z}$, la obstrucción fundamental es que los detectores de multiplicidad existentes no respetan la suma entera globalmente.

### 1. Dos detectores de multiplicidad en el ecosistema `ceexp`
1. **Defecto de radical en la escala de Copeland–Erdős ($\Delta_b$):**
   Definiendo la versión con multiplicidades $\widetilde{\Phi}_b(n) := \sum_{p_j \mid n} v_{p_j}(n)\, p_j b^{-S_j}$, el defecto
   $$\Delta_b(n) := \widetilde{\Phi}_b(n) - \Phi_b(n) = \sum_{p_j^2 \mid n} \bigl(v_{p_j}(n) - 1\bigr)\, p_j b^{-S_j}$$
   cumple $\Delta_b(n) = 0 \iff n$ es libre de cuadrados (sin factores repetidos). Además, para toda terna coprima $a + b = c$, $\Phi_b(abc) = \Phi_b(a) + \Phi_b(b) + \Phi_b(c)$ sin acarreos.
2. **Operadores de residuo modular ("nicolianas", Papers 4, 8 y 12):**
   $f_b(n) = b^n \bmod n$ y $g_b(n)$ detectan potencias de primo $p^r$ ($r \ge 2$) vía dígitos de Teichmüller ($g_b(p^r) = d_{r-1} p^{r-1}$) e invarianza de residuos. Sobre $a + b = c$, la suma pasa al exponente ($b^a b^b \equiv b^c \pmod c$), acoplando los residuos vía CRT en $\mathbb{Z}/abc\mathbb{Z}$.

### 2. Experimento inicial sobre récords mundiales $abc$ (incluyendo Reyssat, 1987)
Comparación de los principales récords $abc$ frente a $200$ ternas coprimas aleatorias del mismo tamaño que Reyssat ($c \approx 6.4 \times 10^6$):

| Terna | $q(a,b,c)$ | $\#\text{primos}$ | $\sum e_i$ | $\Phi_{10}(abc)$ | $\Delta_{10}(abc)$ | $\Delta_{10}/\Phi_{10}$ |
|---|---:|---:|---:|---:|---:|---:|
| **Reyssat (1987) #1:** $2 + 3^{10}\cdot 109 = 23^5$ | **1.6299** | 4 | 17 | $0.23000000\dots$ | $0.27000000\dots$ | 1.174 |
| **de Weger #2:** $11^2 + 3^2\cdot 5^6\cdot 7^3 = 2^{21}\cdot 23$ | 1.6260 | 6 | 35 | $0.23571100\dots$ | $4.05641100\dots$ | **17.209** |
| **de Weger #3:** $19\cdot 1307 + 7\cdot 29^2\cdot 31^8 = 2^8\cdot 3^{22}\cdot 5^4$ | 1.6235 | 8 | 47 | $0.23570000\dots$ | $2.04500000\dots$ | **8.676** |
| **Nitaj #4:** $283 + 5^{11}\cdot 13^2 = 2^8\cdot 3^8\cdot 17^3$ | 1.5808 | 6 | 33 | $0.23500013\dots$ | $1.66000013\dots$ | **7.064** |
| **de Weger #7:** $13\cdot 19^6 + 2^{30}\cdot 5 = 3^{13}\cdot 11^2\cdot 31$ | 1.5270 | 7 | 54 | $0.23501113\dots$ | $6.16001100\dots$ | **26.212** |
| *Media 200 ternas aleatorias ($c \approx 6.4\times 10^6$)* | *0.3627* | *8.22* | *9.89* | — | — | *0.969* |

- **Sismografía de Engel en Reyssat:** $\Phi_{10}(2\cdot 3\cdot 23\cdot 109)$ tiene longitud exacta de Engel $20$, con dos saltos explosivos que marcan exactamente sus dos huecos primos ($S=2 \to 14 \to 58$):
  $$[5,\; 7,\; 20,\; \mathbf{6.21\times 10^9},\; 8\times 10^9,\; \mathbf{2.63\times 10^{33}},\; \dots]$$
  alcanzando un término máximo de $39$ dígitos.

### 3. Viabilidad real de buscar ternas que superen a Reyssat ($q > 1.62991$)
- **Restricción conocida:** El proyecto ABC@Home agotó todas las ternas hasta $c < 2^{63} \approx 9.22 \times 10^{18}$ sin superar a Reyssat. Cualquier nuevo récord debe vivir en $c > 2^{63}$ con $\operatorname{rad}(abc) < c^{0.6135}$.
- **Rol realista en `ceexp` v3.0 (Rust/ASM):** Ni $\Phi_b$ ni $f_b/g_b$ eliminan la barrera teórica de $abc$, pero sí pueden combinarse en un motor de búsqueda dirigido para $c > 2^{63}$:
  1. Generación de pares $S$-suaves casi iguales ($a \approx c$) vía **fracciones continuas / reducción LLL** sobre formas lineales en logaritmos de conjuntos pequeños de primos (4–7 primos).
  2. Filtros modulares rápidos (criba de potencias de primo e invarianza de residuos del Paper 12) para descartar sumas cuya tercera componente no sea suficientemente suave sin factorización completa.

---

## Línea C — Irreducibles Decimales de Precisión Acotada y Coalescencia Infinita de Engel

*(Alias interno de exploración/glosario del repo: "primos nicolianos"; en manuscritos y envíos OEIS: **bounded-precision decimal irreducibles**.)*

### 1. Definición y criterio exacto
Para una precisión decimal fija $d \ge 1$, definimos el conjunto finito $D_d := \{k / 10^d : 1 \le k < 10^d\} \subset (0, 1)$.
- Un elemento $x = k/10^d \in D_d$ es **factorizable en $D_d$** si y solo si el entero $10^d k$ posee algún divisor $a \in (k, 10^d)$ (entonces $b = 10^d k / a \in (k, 10^d)$ y $x = \frac{a}{10^d}\cdot\frac{b}{10^d}$).
- **Límite sin cota ($d \to \infty$, $\mathbb{Z}[1/10] \cap (0,1)$):** No existe ningún irreducible en $(0,1)$, pues $\{2^a 5^b : a, b \in \mathbb{Z}\}$ es denso en $(0, \infty)$ (por irracionalidad de $\log_2 5$). Los verdaderos primos del anillo $\mathbb{Z}[1/10]$ son exactamente $\mathbb{P} \setminus \{2, 5\}$.

### 2. Resultados verificados y secuencias candidatas a OEIS
1. **Barrera $x < 0.5$ en $D_d$:** Ningún $x < 0.5$ es irreducible en $D_d$ (pues $x = (2x) \cdot 0.5$).
2. **Teorema de inclusión de primos ordinarios:** Todo primo racional $p \in (10^d/2, 10^d)$ es automáticamente irreducible en $D_d$ (comprobado $100\%$ en $d = 2, 3, 4$).
3. **Secuencias exactas de conteo (no registradas en OEIS):**
   - **Exp 1 ($\le d$ cifras, $D_d$):** `5, 36, 268, 2105, ...` (densidad decreciente: $55.56\% \to 36.36\% \to 26.83\% \to 21.05\%$).
   - **Exp 2 (exactos de grado $d$, $10 \nmid a, b, k$):** `5, 57, 607, 6349, ...` (densidad creciente: $55.56\% \to 63.33\% \to 67.44\% \to 70.54\%$).
4. **Separación bajo operadores modulares $f_b(k) = b^k \bmod k$ ($d = 3$, $[500, 999]$):**
   - $f_2(k)/k$ medio: **`0.18803`** en irreducibles de $D_3$ vs **`0.39149`** en compuestos de $D_3$ ($2.08\times$ menor).
   - $f_{10}(k)/k$ medio: **`0.26969`** vs **`0.49664`** ($1.84\times$ menor), debido a que el ~27% de los irreducibles son primos ordinarios ($f_b(p)/p = b/p \approx 0$) frente al $0\%$ en compuestos.
5. **Teorema de Coalescencia Infinita de Engel ($\mathcal{C}_{\mathbb{Z}[1/10]}$ vs $\mathcal{C}_{10}$):**
   Para la constante de Copeland–Erdős sobre los primos de $\mathbb{Z}[1/10]$ ($\mathcal{C}_{\mathbb{Z}[1/10]} = 0.37111317192329\dots$), se cumple exactamente para todo $n \ge 4$:
   $$a_n\bigl(\mathcal{C}_{\mathbb{Z}[1/10]}\bigr) \;=\; a_{n+2}\bigl(\mathcal{C}_{10}\bigr)$$
   porque $\frac{501}{1350} = 0.37\overline{1}$ ($P_3 = 3\cdot 9\cdot 50 = 1\,350$) y $\frac{31821}{135000} = 0.2357\overline{1}$ ($P_5 = 5\cdot 6\cdot 15\cdot 15\cdot 20 = 135\,000 = 100 P_3$) colapsan ambas expansiones al mismo residuo exacto $13.5\cdot(0.11131719\dots - 0.\overline{1})$.

---

## Integración con el Roadmap de `ceexp` v3.0

Cuando el motor generador y operador de `ceexp` v3.0 esté operativo (ver `docs/plans/PLAN_ENGINE_V2_V3_RUST_ASM.md`), esta línea aportará:
- Un operador nativo `radical_copeland_erdos(n, base=10)` y `masked_copeland_erdos(predicate, n_primes, base=10)` con certificación intervalar exacta.
- Verificadores deterministas para las cotas de irracionalidad y saltos de sismografía de Engel.
- Benchmarks de migración Python $\to$ Rust $\to$ ASM usando la generación masiva de máscaras $\Phi_b(A)$ y sus expansiones de Engel/CF/Lüroth.
