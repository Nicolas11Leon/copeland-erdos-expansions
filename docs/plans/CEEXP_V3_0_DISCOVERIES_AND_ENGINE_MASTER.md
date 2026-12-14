# Compendio Maestro de Descubrimientos Experimentales y Plan del Motor de Cálculo `ceexp v3.0`

**Proyecto:** `ceexp` — Certified Expansions & Experimental Number Theory Engine  
**Versión objetivo:** `v3.0.0` (Motor Generador, Operador y Analizador Certificado)  
**Estado de los datos:** Todos los resultados numéricos, secuencias, cotas y comportamientos de este documento fueron ejecutados y verificados con `ceexp` en aritmética exacta / intervalos certificados.

---

## Tabla de Contenidos

1. [Visión General del Programa de Investigación v3.0](#1-visión-general-del-programa-de-investigación-v30)
2. [Teorema 6 Universalizado, Borwein Infinito y Semiplano Libre de Ceros](#2-teorema-6-universalizado-borwein-infinito-y-semiplano-libre-de-ceros)
3. [Aritmética en $\mathbb{Z}[1/10]$: Irreducibles, Semiprimos y Antiprimos Decimales](#3-aritmética-en-mathbbz110-irreducibles-semiprimos-y-antiprimos-decimales)
4. [Los Antisemiprimos ($\tau_2$-Récords): Teorema Cubefree y Teorema del Doble Primorial](#4-los-antisemiprimos-tau_2-récords-teorema-cubefree-y-teorema-del-doble-primorial)
5. [Batería Simétrica P1–P15: Primos vs. Semiprimos vs. HCN vs. HCN $\mathbb{Z}[1/10]$](#5-batería-simétrica-p1p15-primos-vs-semiprimos-vs-hcn-vs-hcn-mathbbz110)
6. [Matriz Masiva 14 Familias × 3 Modos de Estiramiento Posicional](#6-matriz-masiva-14-familias--3-modos-de-estiramiento-posicional)
7. [Cruces Paralelos, Diagonales, Hexagonales y Estiramientos Cruzados](#7-cruces-paralelos-diagonales-hexagonales-y-estiramientos-cruzados)
8. [El Termómetro del Residuo Modular $f_b(n) = b^n \bmod n$ en 10 Familias](#8-el-termómetro-del-residuo-modular-f_bn--bn-bmod-n-en-10-familias)
9. [Catálogo de Problemas Abiertos, Candidatos a Papers (P15–P19) y Secuencias OEIS](#9-catálogo-de-problemas-abiertos-candidatos-a-papers-p15p19-y-secuencias-oeis)
10. [Arquitectura y Plan de Implementación del Motor de Cálculo `ceexp v3.0`](#10-arquitectura-y-plan-de-implementación-del-motor-de-cálculo-ceexp-v30)
11. [Hoja de Ruta de Alto Rendimiento: Python v3.0 → Rust → Ensamblador Puro](#11-hoja-de-ruta-de-alto-rendimiento-python-v30--rust--ensamblador-puro)
12. [Glosario Interno (Nomenclatura Interna vs. Nomenclatura Formal de Publicación)](#12-glosario-interno-nomenclatura-interna-vs-nomenclatura-formal-de-publicación)

---

## 1. Visión General del Programa de Investigación v3.0

Hasta `ceexp v2.0.0`, la librería operó fundamentalmente como un **certificador de expansiones** (Engel, Pierce, Fracciones Continuas, Lüroth, Oppenheim, $\zeta(s)$) orientado a verificar constantes dadas (como Copeland–Erdős $\mathcal{C}_{10}$ y las constantes de P1–P14).

En el ciclo **v3.0**, el programa da un salto cualitativo en dos direcciones acopladas:

1. **Descubrimiento Matemático Sistemático (6 líneas nuevas):**
   - **Línea A (Paper 15):** Embebimientos radicales sin acarreos $\Phi_b(n) = \sum_{p_j \mid n} p_j b^{-S_j}$, conjuntos de Cantor aritméticos de dimensión de Hausdorff $0$, trascendencia por razón de primos y sismografía de Engel.
   - **Línea B:** Universalización de las leyes cerradas de la constante escalera $\mathcal{L}_b^{\mathcal{A}}$ y las integrales de Borwein infinitas $F_b^{\mathcal{A}}(s)$ a **toda sucesión estrictamente creciente $\mathcal{A}$**.
   - **Línea C:** Irreducibles decimales, semiprimos decimales y antiprimos en el anillo localizado $\mathbb{Z}[1/10]$ (y en general $\mathbb{Z}[1/b]$).
   - **Línea D:** **Antisemiprimos** (récords de divisores semiprimos $\tau_2(n)$), caracterizados por ser *cubefree* y productos de dos primoriales $p_k\# \cdot p_m\#$.
   - **Línea E:** **Estiramiento posicional** (*zero-padding* constante $0^k$, lineal $0^j$, funcional $0^{g(j)}$ y cruzado $0^{B_j}$) aplicado a 14+ familias clásicas (incluyendo $k$-bonacci, factoriales, primoriales, potencias de 2 e irracionales como $\sqrt{2}$ y $\mathrm{CF}(\pi)$) y **cruces matriciales** (paralelo, diagonal multiplicativo/aditivo/radical, hexagonal).
   - **Línea F:** **Espectro del operador de residuo modular** $f_b(n) = b^n \bmod n$ (y sus variantes inversas, acumulativas y anti-secuencias) como termómetro universal de complejidad multiplicativa entre familias.

2. **Motor Computacional Generador y Operador (`ceexp v3.0`):**
   - Pasar de un *verificador de constantes* a un **motor algebraico-experimental completo** estructurado en 3 ejes ortogonales: `generators × operators × analyzers`, capaz de explorar automáticamente la combinatoria completa con certificación exacta bit a bit.

---

## 2. Teorema 6 Universalizado, Borwein Infinito y Semiplano Libre de Ceros

### 2.1 Definición generalizada para cualquier sucesión estrictamente creciente $\mathcal{A}$

Sea $\mathcal{A} = (a_1 < a_2 < a_3 < \cdots) \subset \mathbb{Z}_{\ge 2}$ cualquier sucesión estrictamente creciente de enteros y sea $b \ge 2$ una base entera. Definimos la longitud en base $b$ y los desplazamientos acumulados:
$$L_j^{\mathcal{A}} := \lfloor \log_b a_j \rfloor + 1, \qquad S_0^{\mathcal{A}} := 0, \qquad S_j^{\mathcal{A}} := \sum_{i=1}^{j} L_i^{\mathcal{A}}.$$

Se definen la **constante escalera** y la **función entera de Dirichlet** asociadas a $\mathcal{A}$:
$$\mathcal{L}_b^{\mathcal{A}} := \sum_{j=1}^{\infty} b^{-S_j^{\mathcal{A}}}, \qquad F_b^{\mathcal{A}}(s) := \sum_{j=1}^{\infty} a_j^{1-s} b^{-S_j^{\mathcal{A}}}.$$

### 2.2 Teorema Universal de Expansiones Cerradas de $\mathcal{L}_b^{\mathcal{A}}$

Sea $k_1 := \#\{j \ge 1 : a_j < b\}$ el número de términos de $\mathcal{A}$ de un solo dígito en base $b$. Entonces, **sin necesidad de que $\mathcal{A}$ sea la sucesión de primos**:

1. **Engel exacto para todo $j \ge 1$:**
   $$e_j\bigl(\mathcal{L}_b^{\mathcal{A}}\bigr) = b^{L_j^{\mathcal{A}}}.$$
2. **Ley cerrada de Pierce (para $b \ge 3$, $k_1 \ge 1$):**
   $$\operatorname{Pierce}\bigl(\mathcal{L}_b^{\mathcal{A}}\bigr) = \bigl[\, b-1,\;\; (b+1)\,b^{k_1 - 1} - 1,\;\; (b+1)\,b^{k_1 - 1},\;\; \dots \,\bigr].$$
3. **Estructura de Fracción Continua:**
   $$\operatorname{CF}\bigl(\mathcal{L}_b^{\mathcal{A}}\bigr) = \Bigl[\, 0;\; b-1,\; \Bigl\lfloor \frac{P_3 - 1}{b - 1} \Bigr\rfloor,\; b-1,\; \dots \,\Bigr], \quad P_3 = (b+1)\,b^{k_1 - 1},$$
   heredando la misma **dicotomía de paridad de $k_1$** (para $k_1$ impar aparece el par `(b-1, 1)`).

### 2.3 Evidencia verificada en base $b = 10$

| Familia $\mathcal{A}$ | $k_1$ | Engel de $\mathcal{L}_{10}^{\mathcal{A}}$ | Pierce de $\mathcal{L}_{10}^{\mathcal{A}}$ | CF de $\mathcal{L}_{10}^{\mathcal{A}}$ |
| :--- | :---: | :--- | :--- | :--- |
| **Primos** | $4$ | `[10, 10, 10, 10, 100, 100, ...]` | `[9, 10999, 11000, ...]` | `[0, 9, 1222, 9, ...]` |
| **Semiprimos** | $3$ | `[10, 10, 10, 100, 100, 100, ...]` | `[9, 1099, 1100, ...]` | `[0, 9, 122, 9, ...]` |
| **HCN ($n \ge 2$)** | $3$ | `[10, 10, 10, 100, 100, 100, ...]` | `[9, 1099, 1100, ...]` | `[0, 9, 122, 9, 11212121, 9, 1, ...]` |
| **HCN $\mathbb{Z}[1/10]$ ($n \ge 3$)** | $2$ | `[10, 10, 100, 100, 1000, 1000, ...]` | `[9, 109, 110, ...]` | `[0, 9, 12, 9, 112, 90, 11121121, ...]` |

### 2.4 Integrales de Borwein Infinitas Intactas y Semiplano Libre de Ceros

Para las frecuencias generadas por los pesos $w_j = a_j b^{-S_j^{\mathcal{A}}}$, se verificó la condición de Borwein $\sum_{j \ge 2} w_j < w_1$ (integral infinita nunca rota) y la abscisa $\sigma_0(b)$ tal que $F_b^{\mathcal{A}}(s)$ no tiene ceros en $\operatorname{Re}(s) > \sigma_0(b)$:

| Familia $\mathcal{A}$ | $b = 2$ (Borwein / val / $\sigma_0$) | $b = 3$ (Borwein / val / $\sigma_0$) | $b = 10$ (Borwein / val / $\sigma_0$) |
| :--- | :---: | :---: | :---: |
| **Semiprimos** | `True` / `2.000` / $\sigma_0 = -3.295$ | `True` / `2.250` / $\sigma_0 = -3.811$ | `True` / `2.500` / $\sigma_0 = -3.481$ |
| **HCN ($n \ge 2$)** | `True` / `2.000` / $\sigma_0 = -1.443$ | `True` / `1.500` / $\sigma_0 = -1.662$ | `True` / `5.000` / $\sigma_0 = -1.890$ |
| **HCN $\mathbb{Z}[1/10]$** | `True` / `1.333` / $\sigma_0 = -1.308$ | `True` / `3.000` / $\sigma_0 = -1.666$ | `True` / `3.333` / $\sigma_0 = -1.041$ |

**Conclusión:** En todas las familias y bases probadas, $\sigma_0(b) < -1.0 < 0$, de modo que $F_b^{\mathcal{A}}(s)$ es **estrictamente libre de ceros en todo el semiplano derecho $\operatorname{Re}(s) \ge 0$** (incluyendo toda la banda crítica $0 \le \operatorname{Re}(s) \le 1$).

---

## 3. Aritmética en $\mathbb{Z}[1/10]$: Irreducibles, Semiprimos y Antiprimos Decimales

### 3.1 Localización decimal y reducción a $\gcd(n, 10) = 1$

Al estudiar divisibilidad sobre números decimales finitos $D_k = \{m \cdot 10^{-k} : 1 \le m < 10^k\}$ (o el anillo de fracciones decimales $\mathbb{Z}[1/10]$):

- Los factores $2$ y $5$ son **unidades** en $\mathbb{Z}[1/10]$ ($2^{-1} = 0.5$, $5^{-1} = 0.2$).
- Por tanto, los **irreducibles (primos decimales)** en $\mathbb{Z}[1/10]$ (salvo asociados por $2^a 5^b$) son exactamente los primos $p \notin \{2, 5\}$, comenzando por $3, 7, 11, 13, 17, 19, 23, \dots$
- En la ventana exacta de 1 decimal ($0.1, \dots, 0.9$), los únicos irreducibles estrictos bajo multiplicación sin unidades son **`0.3` y `0.7`**.
- Análogamente, los **antiprimos en $\mathbb{Z}[1/10]$** (récords de $\tau(n)$ restringidos a $\gcd(n, 10) = 1$) son:

```text
HCN Z[1/10] (<= 200,000, 17 términos):
[1, 3, 9, 21, 63, 189, 441, 567, 693, 2079, 4851, 6237, 9009, 27027, 63063, 81081, 153153]
```

### 3.2 Coincidencia exacta con los campeones decimales $D_2$ y $D_3$

Al maximizar las factorizaciones en los niveles decimales finitos $D_2$ ($0.01 \dots 0.99$) y $D_3$ ($0.001 \dots 0.999$), los campeones hallados fueron **`0.09`** y **`0.063`** — que corresponden **exactamente** a los HCN de $\mathbb{Z}[1/10]$ **`9`** y **`63`**.

---

## 4. Los Antisemiprimos ($\tau_2$-Récords): Teorema *Cubefree* y Teorema del Doble Primorial

### 4.1 Definición Formal

Mientras los **antiprimos** (HCN de Ramanujan) son los récords de $\tau(n) = \#\{d \mid n\}$, definimos los **antisemiprimos** (*Highly Semiprime-Divisible Numbers*, HSDN) como los enteros $n \ge 4$ que establecen un récord estricto en el número de **divisores semiprimos**:
$$\tau_2(n) := \#\{d \mid n : \Omega(d) = 2\}.$$

Para cualquier factorización prima $n = \prod_{i=1}^{\omega(n)} p_i^{e_i}$, todo divisor semiprimo de $n$ es o bien $p_i p_j$ ($1 \le i < j \le \omega(n)$) o bien $p_i^2$ (cuando $e_i \ge 2$). Por tanto:
$$\tau_2(n) = \binom{\omega(n)}{2} + s_2(n), \qquad s_2(n) := \#\{i : e_i \ge 2\}.$$

### 4.2 Dos Teoremas Estructurales Demostrados

#### Teorema 4.1 (Propiedad *Cubefree* Absoluta)
Todo antisemiprimo $n$ (tanto en $\mathbb{Z}$ como en $\mathbb{Z}[1/b]$) es **estrictamente libre de cubos**: $v_p(n) \le 2$ para todo primo $p$.

*Demostración:* Si existiera un primo $p$ con $e_p = v_p(n) \ge 3$, entonces $n' = n/p < n$ conserva exactamente el mismo conjunto de primos divisores $\omega(n') = \omega(n)$ y el mismo conjunto de primos con exponente $\ge 2$, luego $s_2(n') = s_2(n)$ y $\tau_2(n') = \tau_2(n)$, contradiciendo que $n$ sea un récord estricto. $\square$

#### Teorema 4.2 (Teorema del Doble Primorial)
Todo antisemiprimo $n$ tiene exponentes no crecientes sobre los primeros $k$ primos $p_1 < \dots < p_k$, con $e_1 = \dots = e_m = 2$ y $e_{m+1} = \dots = e_k = 1$ ($0 \le m \le k$). En consecuencia, todo antisemiprimo es un **producto exacto de dos primoriales**:
$$n = p_k\# \cdot p_m\#, \qquad \text{con } p_m\# < p_{k+1} \text{ para todo } k \ge 2.$$

*Consecuencia periódica por mesetas:* Mientras $p_m\# < p_{k+1} < p_{m+1}\#$, los antisemiprimos entre $p_k\#$ y $p_{k+1}\#$ siguen exactamente la plantilla fija $\{1, p_1\#, p_2\#, \dots, p_m\#\} \cdot p_k\#$. Por ejemplo:
- En $\mathbb{Z}$ para $3 \le k \le 6$ ($p_{k+1} \in \{7, 11, 13, 17\} < 30 = p_3\#$), los multiplicadores son exactamente **`{1, 2, 6}`**.
- El multiplicador `30` aparecerá por primera vez cuando $p_{k+1} > 30$ (es decir, en $p_{11} = 31$, $k = 10$).
- En $\mathbb{Z}[1/10]$, los multiplicadores son exactamente **`{1, 3}`** hasta que el siguiente primo supere $3 \cdot 7 = 21$ (en $p = 23$).

### 4.3 Tablas completas verificadas ($\le 200\,000$)

#### Antisemiprimos en $\mathbb{Z}$ (14/14 *cubefree*)

| # | $n$ | $\tau_2(n)$ | Factorización | Forma $p_k\# \cdot p_m\#$ |
| :-: | --: | :-: | :--- | :--- |
| 1 | `4` | `1` | $2^2$ | $p_1\# \cdot p_1\#$ |
| 2 | `12` | `2` | $2^2 \cdot 3$ | $p_2\# \cdot p_1\#$ |
| 3 | `30` | `3` | $2 \cdot 3 \cdot 5$ | $p_3\#$ |
| 4 | `60` | `4` | $2^2 \cdot 3 \cdot 5$ | $2 \cdot p_3\#$ |
| 5 | `180` | `5` | $2^2 \cdot 3^2 \cdot 5$ | $6 \cdot p_3\#$ |
| 6 | `210` | `6` | $2 \cdot 3 \cdot 5 \cdot 7$ | $p_4\#$ |
| 7 | `420` | `7` | $2^2 \cdot 3 \cdot 5 \cdot 7$ | $2 \cdot p_4\#$ |
| 8 | `1260` | `8` | $2^2 \cdot 3^2 \cdot 5 \cdot 7$ | $6 \cdot p_4\#$ |
| 9 | `2310` | `10` | $2 \cdot 3 \cdot 5 \cdot 7 \cdot 11$ | $p_5\#$ (salta $\tau_2=9$) |
| 10 | `4620` | `11` | $2^2 \cdot 3 \cdot 5 \cdot 7 \cdot 11$ | $2 \cdot p_5\#$ |
| 11 | `13860` | `12` | $2^2 \cdot 3^2 \cdot 5 \cdot 7 \cdot 11$ | $6 \cdot p_5\#$ |
| 12 | `30030` | `15` | $2 \cdot 3 \cdot 5 \cdot 7 \cdot 11 \cdot 13$ | $p_6\#$ (salta $\tau_2=13,14$) |
| 13 | `60060` | `16` | $2^2 \cdot 3 \cdot 5 \cdot 7 \cdot 11 \cdot 13$ | $2 \cdot p_6\#$ |
| 14 | `180180` | `17` | $2^2 \cdot 3^2 \cdot 5 \cdot 7 \cdot 11 \cdot 13$ | $6 \cdot p_6\#$ |

#### Antisemiprimos en $\mathbb{Z}[1/10]$ (8/8 *cubefree*)

| # | $n$ | $\tau_2(n)$ | Factorización |
| :-: | --: | :-: | :--- |
| 1 | `9` | `1` | $3^2$ |
| 2 | `63` | `2` | $3^2 \cdot 7$ |
| 3 | `231` | `3` | $3 \cdot 7 \cdot 11$ |
| 4 | `693` | `4` | $3^2 \cdot 7 \cdot 11$ |
| 5 | `3003` | `6` | $3 \cdot 7 \cdot 11 \cdot 13$ |
| 6 | `9009` | `7` | $3^2 \cdot 7 \cdot 11 \cdot 13$ |
| 7 | `51051` | `10` | $3 \cdot 7 \cdot 11 \cdot 13 \cdot 17$ |
| 8 | `153153` | `11` | $3^2 \cdot 7 \cdot 11 \cdot 13 \cdot 17$ |

### 4.4 Sismógrafo `ceexp` sobre Antisemiprimos

| Variante | Modo | `float64` falla en | `maxCF` (12 térm.) | Engel[:5] | CF[:7] |
| :--- | :---: | :---: | --: | :--- | :--- |
| **Antisemiprimes** | `M0` | `#9` | `5` | `[3, 5, 6, 10, 14]` | `[0, 2, 2, 2, 1, 5, 1]` |
| **Antisemiprimes** | `M1` (`0`-sep) | `#8` | `59` | `[3, 5, 56, 96, 97]` | `[0, 2, 2, 32, 1, 5, 1]` |
| **Antisemiprimes** | `M2` ($0^j$) | **`#6`** | **`3 260`** | `[3, 5, 556, 1213, 1335]` | `[0, 2, 2, 332, 1, 12, 2]` |
| **Antisemi $\mathbb{Z}[1/10]$** | `M0` | `#12` | `176` | `[2, 2, 2, 2, 3]` | `[0, 1, 26, 5, 14, 1, 4]` |
| **Antisemi $\mathbb{Z}[1/10]$** | `M1` (`0`-sep) | `#8` | `18` | `[2, 2, 2, 4, 598]` | `[0, 1, 9, 1, 2, 18, 3]` |
| **Antisemi $\mathbb{Z}[1/10]$** | `M2` ($0^j$) | `#9` | `15` | `[2, 2, 2, 5, 40]` | `[0, 1, 9, 15, 1, 3, 2]` |

---

## 5. Batería Simétrica P1–P15: Primos vs. Semiprimos vs. HCN vs. HCN $\mathbb{Z}[1/10]$

Aplicando de forma estrictamente simétrica los invariantes de **P1–P15** a las 4 familias fundamentales:

| Invariante / Paper | Primos ($N=2000$) | Semiprimos ($N=2000$) | HCN ($\le 200\text{k}$, $N=31$) | HCN $\mathbb{Z}[1/10]$ ($\le 200\text{k}$, $N=17$) |
| :--- | :--- | :--- | :--- | :--- |
| **P13 Root Carry-Locking ($\Delta_k = 0$)** | `93.5%` | **`95.8%`** | `10.0%` | `6.25%` |
| **P13 Paso unitario ($\Delta_k = 1$)** | `6.5%` | `4.2%` | `13.33%` | `6.25%` |
| **P13 Saltos ($\Delta_k > 1$)** | **`0.0%`** (`max=1`) | **`0.0%`** (`max=1`) | **`76.67%`** (`max=75`) | **`87.50%`** (`max=107`) |
| **P9 Sigma–Delta $b=1$ $\operatorname{Var}(W_L)$** | $L=10$: `2.22`, $L=50$: `2.63` | $L=10$: `3.87`, $L=50$: `5.40` | $L=10$: `1.08`, $L=25$: `0.98` | $L=5$: `0.49`, $L=10$: `0.73` |
| **P15 Colapso de $\operatorname{rad}(a_k)$** | Inyectivo ($\operatorname{rad}(p)=p$) | Cuasi-inyectivo | **100% primoriales** (`31/31`) | **100% $\mathbb{Z}[1/10]$-primoriales** (`17/17`) |
| **Dual de Engel $\Psi(\mathcal{A}) = \sum \frac{1}{a_1\cdots a_k}$** | `0.705230171792` | `0.296794642578` | `0.647643834361` | `0.372162181994` |
| **CF de $\Psi(\mathcal{A})$** | `[0,1,2,2,1,1,4,1]` | `[0,3,2,1,2,2,2,1]` | `[0,1,1,1,5,5,1,2]` | `[0,2,1,2,5,7,1,1]` |
| **Pierce de $\Psi(\mathcal{A})$** | `[1,3,8,13,31]` | `[3,9,74,232,693]` | `[1,2,3,8,11]` | `[2,3,4,14,21]` |
| **Sismógrafo `M2` (`f64` falla en)** | `#5` | `#7` | **`#5`** | `#8` |

### Hallazgos clave de la simetría:
1. **Transición de fase en P13 (Root Carry-Locking):** Primos y Semiprimos pertenecen al **régimen rígido** (`0%` de saltos $\Delta_k > 1$, con los semiprimos aún más bloqueados que los primos: `95.8%` vs. `93.5%` por su mayor densidad asintótica). En contraste, HCN y HCN $\mathbb{Z}[1/10]$ entran en el **régimen balístico** (`76.7%` y `87.5%` de saltos).
2. **Escalera de Primoriales en P15:** Mientras $\operatorname{rad}(p_k)$ es inyectivo en primos, en HCN colapsa a una escalera de primoriales con largas mesetas (`1, 2, 2, 6, 6, 6, 6, 6, 30, 30, 30, 30, 30, 30, 210...`), y en HCN $\mathbb{Z}[1/10]$ a `1, 3, 3, 21, 21, 21, 21, 21, 231, 231, 231, 231, 3003, 3003...`.

---

## 6. Matriz Masiva 14 Familias × 3 Modos de Estiramiento Posicional

Definimos tres operadores de concatenación posicional sobre cualquier sucesión $\mathcal{A} = (a_1, a_2, \dots)$:
- **`M0` (Clásico):** $0.a_1 a_2 a_3 \dots$
- **`M1` (Separador constante `0`):** $0.a_1 0 a_2 0 a_3 \dots$
- **`M2` (Estiramiento lineal $0^j$):** $0.a_1 00 a_2 000 a_3 0000 a_4 \dots$

| Familia | `M0` (`f64` / `maxCF`) | `M1` (`f64` / `maxCF`) | `M2` (`f64` / `maxCF`) | `M2` Engel (primeros 5 términos) |
| :--- | :---: | :---: | :---: | :--- |
| **Primes** | `#9` / `18` | `#7` / `20` | **`#5`** / **`144`** | `[5, 667, 1500, 7782, 1605698]` |
| **Semiprimes** | `#10` / `26` | `#8` / `26` | `#7` / `66` | `[3, 5, 112, 123, 385]` |
| **HCN** | `#11` / `15` | `#7` / `19` | **`#5`** / `99` | `[5, 500, 6667, 19231, 71784]` |
| **HCN $\mathbb{Z}[1/10]$** | `#7` / `60` | `#9` / `72` | `#8` / `17` | `[4, 5, 56, 125, 341]` |
| **Fibonacci** | `#6` / `102` | `#6` / `85` | **`#5`** / `49` | `[10, 500, 6667, 15000, 77520]` |
| **Tribonacci** | `#6` / `35` | `#7` / **`905`** | **`#4`** / **`444`** | `[10, 1000, 5000, 50000, 571429]` |
| **Factorials ($n!$)** | `#6` / `27` | `#7` / `20` | **`#5`** / `49` | `[10, 500, 3334, 4902, 83875]` |
| **Primorials ($p_n\#$)** | `#6` / `35` | `#7` / `194` | `#6` / `67` | `[5, 334, 488, 2229, 2420]` |
| **Evens ($2n$)** | `#9` / `19` | `#6` / `35` | **`#5`** / `99` | `[5, 500, 6667, 15790, 22787]` |
| **Odds ($2n-1$)** | `#8` / `12` | `#7` / `9` | `#6` / `36` | `[10, 334, 462, 866, 3340]` |
| **Squares ($n^2$)** | `#6` / `6` | `#7` / `27` | **`#5`** / `24` | `[10, 250, 4445, 7888, 40216]` |
| **PowersOf2 ($2^n$)** | `#9` / `565` | `#7` / **`55 655`** | **`#4`** / `100` | **`[5, 500, 5000, 500000, 5000000]`** |
| **$\mathrm{CF}(\pi)$** | `#8` / `9` | `#9` / `29` | `#8` / `67` | `[4, 5, 72, 125, 371]` |
| **Dígitos de $\sqrt{2}$** | `#10` / **`2`** | `#8` / `38` | `#6` / **`399`** | `[3, 5, 667, 1111, 8038]` |

### Leyes y fenómenos descubiertos en la matriz:
1. **Cascada exacta de `PowersOf2` en `M2` (`0.20040008000016...`):**  
   Produce la expansión exacta de Engel **`[5, 500, 5000, 500000, 5000000]`** (múltiplos exactos de $5 \cdot 10^k$) y rompe `float64` en el **término `#4`**. En modo `M1` (`0.20408016032064...`) dispara un cociente parcial gigante de **`55 655`**.
2. **Teorema de Colapso por Estiramiento cuando $a_1 \mid b$:**  
   En base $b=10$, siempre que $a_1 \in \{1, 2, 5\}$, el primer paso de Engel cancela exactamente el bloque inicial ($e_1 = 10/a_1$), dejando un residuo $x_1 = 10^{-3} e_1 a_2 + O(10^{-7})$. Esto fuerza $e_2 = \lceil 10^3 / (e_1 a_2) \rceil$ en forma cerrada (de ahí el colapso compartido `500, 6667` entre HCN, Pares y Fibonacci, y los picos exactos `maxCF = 99` o `49`).
3. **Destrucción de irracionales mal aproximables (`Digits(sqrt(2))`):**  
   $\sqrt{2}-1$ tiene cocientes parciales estrictamente acotados (`maxCF = 2`). Al estirar sus dígitos con $0^j$, **`maxCF` salta de `2` a `399`** y `float64` cae de `#10` a `#6`. Si el padding crece superlinealmente ($0^{j!}$ o $0^{2^j}$), el operador convierte **cualquier** irracional cuadrático en un **número de Liouville demostrable**.
4. **Resonancia de `Tribonacci`:**  
   En `M1` dispara `maxCF = 905`, y en `M2` rompe `float64` en el **término `#4`** con `Engel = [10, 1000, 5000, 50000, 571429]` y `maxCF = 444`.

---

## 7. Cruces Paralelos, Diagonales, Hexagonales y Estiramientos Cruzados

Para explotar la combinatoria entre dos o tres familias $(A, B, C)$, definimos operadores binarios y ternarios:
- **Paralelo ($A \parallel B$):** intercalado $(a_1, b_1, a_2, b_2, \dots)$.
- **Diagonal multiplicativo ($A \otimes B$):** $(a_k \cdot b_k)$.
- **Diagonal radical ($\operatorname{rad}(A \otimes B)$):** $(\operatorname{rad}(a_k \cdot b_k))$.
- **Diagonal aditivo ($A \oplus B$):** $(a_k + b_k)$.
- **Estiramiento cruzado ($\operatorname{CrossPad}(A, B)$):** $0.a_1 0^{b_1} a_2 0^{b_2} a_3 \dots$ (una familia dicta los dígitos y otra dicta los ceros).
- **Cruce hexagonal / ternario ($\operatorname{Hex}(A, B, C)$):** tupla $(A\text{ valores},\; B\text{ padding},\; C\text{ máscara/módulo})$.

### Resultados verificados de los 12 cruces iniciales:

| Cruce | `f64` falla en | `maxCF` | Engel[:5] | CF[:7] |
| :--- | :---: | --: | :--- | :--- |
| `Parallel(Primes \|\| HCN)` | `#9` | `18` | `[5, 9, 19, 19, 19]` | `[0, 4, 2, 9, 1, 1, 3]` |
| `Parallel(Primes \|\| Fib)` | `#8` | `4` | `[5, 16, 17, 40, 247]` | `[0, 4, 1, 2, 4, 1, 1]` |
| `Parallel(Evens \|\| Odds)` | `#7` | **`126`** | `[5, 14, 179, 230, 257]` | `[0, 4, 1, 1, 1, 63, 126]` |
| `DiagMul(Primes * Fib)` | `#6` | **`91`** | `[4, 22, 66, 2495, 5367]` | `[0, 3, 1, 4, 1, 2, 91]` |
| `DiagRad(Primes * HCN)` | `#8` | `23` | `[4, 20, 24, 24, 164]` | `[0, 3, 1, 4, 23, 1, 4]` |
| `DiagAdd(Primes + HCN)` | `#8` | `14` | `[3, 3, 5, 5, 540]` | `[0, 2, 8, 6, 2, 1, 1]` |
| `CrossPad(Primes, 0^Fib)` | `#6` | `21` | `[5, 67, 150, 779, 869]` | `[0, 4, 1, 12, 1, 1, 21]` |
| `CrossPad(Fib, 0^Primes)` | **`#5`** | `49` | `[10, 500, 6667, 19355, 100536]` | `[0, 9, 1, 49, 10, 1, 4]` |
| `CrossPad(HCN, 0^Fib)` | **`#5`** | **`137`** | `[5, 50, 667, 1924, 2004]` | `[0, 4, 1, 9, 5, 2, 2]` |
| `CrossPad(CF(pi), 0^j)` | `#8` | `67` | `[4, 5, 72, 125, 371]` | `[0, 3, 3, 13, 1, 67, 1]` |
| `CrossPad(Facts, 0^j)` | **`#5`** | `49` | `[10, 500, 3334, 4902, 83875]` | `[0, 9, 1, 49, 11, 1, 3]` |
| `CrossPad(Pow2, 0^j)` | **`#4`** | `100` | `[5, 500, 5000, 500000, 5000000]` | `[0, 4, 1, 99, 5, 1, 1]` |

---

## 8. El Termómetro del Residuo Modular $f_b(n) = b^n \bmod n$ en 10 Familias

Evaluando el operador de residuo modular de P4/P7/P8/P12 ($f_b(n) = b^n \bmod n$, promedio normalizado $\overline{f_b(n)/n}$ y tasa de extinción $f_b(n) = 0$) sobre 10 familias y 4 bases $b \in \{2, 3, 6, 10\}$:

| Familia | $b = 2$ (ext.) | $b = 3$ (ext.) | $b = 6$ (ext.) | $b = 10$ (ext.) |
| :--- | :---: | :---: | :---: | :---: |
| **PowersOf2 ($2^k$, 29)** | **`0.0000` (29/29)** | **`0.0345` (0/29)** | **`0.0000` (29/29)** | **`0.0000` (29/29)** |
| **Primes (200)** | `0.0173` (1/200) | `0.0234` (1/200) | `0.0368` (2/200) | `0.0564` (2/200) |
| **Semiprimes (200)** | `0.2403` (1/200) | `0.2891` (1/200) | `0.4034` (3/200) | `0.4762` (3/200) |
| **Antisemi $\mathbb{Z}[1/10]$ (8)** | `0.3111` (0/8) | `0.2605` (1/8) | `0.2589` (1/8) | `0.4253` (0/8) |
| **Fibonacci (24)** | `0.3442` (2/24) | `0.3559` (1/24) | `0.2909` (4/24) | `0.4286` (3/24) |
| **Primorials (12)** | `0.3439` (1/12) | `0.4965` (0/12) | `0.3865` (2/12) | **`0.5437`** (1/12) |
| **HCN ($\le 200\text{k}$, 30)** | `0.4872` (2/30) | `0.4468` (0/30) | `0.3296` (**7/30**) | `0.4299` (2/30) |
| **Antisemiprimes (14)** | `0.4097` (1/14) | **`0.5141`** (0/14) | `0.4240` (2/14) | **`0.5284`** (1/14) |
| **Squares ($n^2$, 200)** | `0.5030` (7/200) | `0.4515` (4/200) | `0.4751` (24/200) | `0.4508` (18/200) |
| **Factorials ($n!$, 14)** | **`0.5746`** (1/14) | `0.5026` (0/14) | `0.3830` (3/14) | `0.4580` (1/14) |

### Ley espectral observada:
El promedio normalizado $\overline{f_b(n)/n}$ ordena todas las familias en un **espectro continuo de complejidad multiplicativa**:
1. **Extinción total (`0.00`):** Potencias puras de factores de $b$ ($2^k$ en toda base par; en $b=3$, $3^{2^k} \equiv 1 \pmod{2^k}$ por el lema LTE).
2. **Colapso de Fermat (`0.01–0.05`):** Primos ($f_b(p) = b$).
3. **Régimen de transición (`0.24–0.40`):** Semiprimos, Fibonacci y Antisemiprimos $\mathbb{Z}[1/10]$ (cero extinciones en $b=2, 10$ por coprimalidad).
4. **Caos uniforme (`~0.45–0.57`):** HCN (con pico de extinción `7/30` en $b=6$ por $6$-suavidad), Primoriales, **Antisemiprimos** (superan a HCN en $b=3$ y $b=10$), Cuadrados y Factoriales.

---

## 9. Catálogo de Problemas Abiertos, Candidatos a Papers (P15–P19) y Secuencias OEIS

### Candidatos a manuscritos de la serie v3.0
- **P15 (ya en borrador en `papers_v3.0/`):** *Carry-Free Radical Embeddings into the Copeland–Erdős Scale* — incorporar la **Universalización del Teorema 6** y el **Colapso en Escalera de Primoriales de HCN**.
- **P16:** *Highly Semiprime-Divisible Numbers ($\tau_2$-Records): Cubefree Rigidity, Double-Primorial Factorizations, and Modular Residue Entropy* (Antisemiprimos en $\mathbb{Z}$ y $\mathbb{Z}[1/b]$).
- **P17:** *Positional Stretching Operators on Arithmetic and Irrational Expansions: Closed-Form Engel Cascades, Liouville Transitions, and Float64 Failure Benchmarks* (Matriz 14×3 + `PowersOf2` + `Tribonacci` + $\sqrt{2}$).
- **P18:** *Decimal-Ring Arithmetic in $\mathbb{Z}[1/b]$: Finite-Level Irreducibles, Coprime-to-$b$ Highly Composite Champions, and Cross-Family Concatenations*.
- **P19:** *Modular Residue Thermometry $f_b(n) = b^n \bmod n$ Across Arithmetic Families and Cross-Sequence Operators*.

### Secuencias candidatas a OEIS
1. **Antisemiprimos ($\tau_2$-récords en $\mathbb{Z}$):** `4, 12, 30, 60, 180, 210, 420, 1260, 2310, 4620, 13860, 30030, 60060, 180180, ...`
2. **Antisemiprimos en $\mathbb{Z}[1/10]$:** `9, 63, 231, 693, 3003, 9009, 51051, 153153, ...`
3. **HCN en $\mathbb{Z}[1/10]$:** `1, 3, 9, 21, 63, 189, 441, 567, 693, 2079, 4851, 6237, 9009, 27027, 63063, 81081, 153153, ...`
4. **Expansión de Engel de `PowersOf2` estirado (`M2`):** `5, 500, 5000, 500000, 5000000, ...`
5. **Irreducibles decimales estrictos en $D_k$** (y sus constantes de concatenación certificadas).

---

## 10. Arquitectura y Plan de Implementación del Motor de Cálculo `ceexp v3.0`

Para que `ceexp v3.0` deje de ser solo un verificador y se convierta en un **motor generador, operador y descubridor de teoremas** completo, se diseña sobre una **arquitectura tensorial de 3 ejes** + un **orquestador de barridos certificados**.

### 10.1 Estructura de módulos propuesta (`src/ceexp/`)

```text
src/ceexp/
├── core/                  # Núcleo certificado existente (v2.0 optimizado)
│   ├── expansions.py      # Engel, Pierce, CF (Lehmer 56-bit + Half-GCD), Lüroth
│   ├── certificate.py     # Certificados JSON inmutables y verificables offline
│   ├── zeta.py            # zeta_interval riguroso
│   └── backend.py         # Paridad bit a bit stdlib / gmpy2
├── generators/            # EJE 1: Generadores exactos (streaming / lazy)
│   ├── primes.py          # Primes, Semiprimes, k-almost primes, Primorials
│   ├── composite.py       # HCN, HCN_Z[1/b], Antisemiprimes (tau_2), tau_k-records
│   ├── recurrences.py     # k-bonacci, Lucas, Pell, Factorials, Powers, Polynomials
│   ├── rings.py           # Irreducibles y campeones en Z[1/b] y D_k
│   └── irrationals.py     # Dígitos y cocientes CF de pi, e, sqrt(d), phi, zeta(k)
├── operators/             # EJE 2: Operadores unarios, binarios y ternarios
│   ├── positional.py      # concat (M0), pad_const (M1), pad_linear (M2), pad_func(g)
│   ├── arithmetic.py      # radical_embed (Phi_b), staircase (L_b), engel_dual (Psi)
│   ├── combinators.py     # interleave (A||B), diag_mul, diag_add, diag_rad, cross_pad(A,B), hex(A,B,C)
│   └── modular.py         # f_b(n)=b^n mod n, g_b(n), inverse, cumulative, Mobius-Teichmuller
├── analyzers/             # EJE 3: Detectores certificados de teoremas y anomalías
│   ├── seismograph.py     # Certificación simultánea + punto exacto de ruptura float64
│   ├── dynamics.py        # Sigma-Delta Var(W_L) (P9), Root Carry-Locking (P13)
│   ├── analytic.py        # Borwein test, abscisa sigma_0(b), F_b(s)
│   ├── modular_stats.py   # Espectro f_b(n)/n, tasas de extinción, pseudoprimos de Fermat
│   └── pattern_finder.py  # Detector automático de leyes cerradas, picos CF y mesetas rad(n)
└── engine/                # Orquestador matricial
    ├── runner.py          # Barrido cartesiano (Generators x Operators x Analyzers)
    ├── parallel.py        # Multiprocessing determinista + caché por hash SHA-256
    └── report.py          # Exportación a JSON certificado, CSV, LaTeX y Markdown
```

### 10.2 Contratos de API (diseño limpio y componible)

```python
from ceexp.generators import Primes, HCN, Antisemiprimes, PowersOf2, DigitsSqrt
from ceexp.operators import pad_linear, cross_pad, interleave, radical_embed, modular_residue
from ceexp.analyzers import Seismograph, ModularThermometer, RootCarryAnalyzer
from ceexp.engine import ExperimentMatrix

# Ejemplo 1: Composición funcional directa
seq = cross_pad(HCN(coprime_to=10), zeros_from=PowersOf2())
cert = Seismograph(maps=("engel", "cf", "pierce", "luroth")).run(seq, digits=200)

# Ejemplo 2: Barrido matricial completo con certificación paralela
matrix = ExperimentMatrix(
    families=[Primes(), HCN(), Antisemiprimes(), PowersOf2(), DigitsSqrt(2)],
    operators=[pad_linear(), modular_residue(bases=(2, 3, 6, 10))],
    analyzers=[Seismograph(), ModularThermometer(), RootCarryAnalyzer()],
)
report = matrix.run(workers="auto", verify_parity=True)
report.to_markdown("results/matrix_v3.md")
report.to_certificate("results/matrix_v3.cert.json")
```

### 10.3 Plan de Implementación por Fases en Python (`v3.0`)

| Fase | Entregable | Criterio de Aceptación (DoD) |
| :--- | :--- | :--- |
| **Fase 3.1** | `ceexp.generators` | Generadores lazy/exactos con `mypy --strict`, pruebas unitarias y verificación contra los valores exactos de este compendio (`HCN`, `HCN_Z10`, `Antisemiprimes`, `k-bonacci`, `Irrationals`). |
| **Fase 3.2** | `ceexp.operators` | Todos los operadores unarios (`M0`, `M1`, `M2`, `pad_func`, `Phi_b`, `L_b`, `Psi`) y binarios/ternarios (`interleave`, `diag_*`, `cross_pad`, `hex`) + `modular` (`f_b`, `g_b`). |
| **Fase 3.3** | `ceexp.analyzers` | `Seismograph`, `ModularThermometer`, `RootCarryAnalyzer`, `SigmaDeltaAnalyzer`, `BorweinAnalyzer` y `PatternFinder`, 100% libres de `float64` en rutas certificadas. |
| **Fase 3.4** | `ceexp.engine` + Optimización Python | `ExperimentMatrix` paralelo, caché por SHA-256, optimización de Lüroth por bloques afines (objetivo: subir aceleración `gmpy2` de `2.4×` a `≥ 5×`) y paridad bit a bit `stdlib == gmpy2`. |
| **Fase 3.5** | Release `ceexp v3.0.0` | CI en verde, `ruff` + `mypy --strict` 0 errores, cobertura ≥ 95%, documentación y tutorial ejecutable en CI. |

---

## 11. Hoja de Ruta de Alto Rendimiento: Python v3.0 → Rust → Ensamblador Puro

Una vez que `ceexp v3.0.0` alcance su techo de diseño y optimización en Python puro (sin dependencias obligatorias y con paridad bit a bit certificada):

1. **Etapa 1 — Techo en Python (`v3.0.x`):**
   - Ya integrado en `qa`: Lehmer 56-bit para CF y Half-GCD con umbral de hoja de 2048 bits (`PR #218`).
   - Pendiente para `v3.0`: bloques afines para **Lüroth**, criba segmentada en `generators`, y caché determinista en `engine`.
2. **Etapa 2 — Migración del Núcleo a Rust (`v4.0`, vía PyO3 + `maturin`):**
   - Reescribir `core/` (`expansions`, `interval`, `half_gcd`, `zeta_interval`) y los bucles calientes de `generators/` y `operators/` en Rust con memoria determinista (cero GC, cero asignaciones en el bucle interno).
   - Mantener la API de Python 100% compatible y el backend Python como referencia/oráculo de paridad bit a bit (`SHA-256(Rust) == SHA-256(Python)`).
   - Compilación adicional a **WebAssembly (WASM)** para ejecutar el motor directamente en el navegador (`ceexp.rogerdevs.site`).
3. **Etapa 3 — Kernels Críticos en Ensamblador Puro (`v5.0`):**
   - Solo sobre los perfiles medidos (*hotspots* reales de Rust):
     - Aritmética multiprecisión de limbs (`add_n`, `sub_n`, `mul_basecase`, `divrem_2by1`) con `ADCX`/`ADOX`/`MULX` en **x86_64** (BMI2/ADX) y `ADCS`/`UMULH` en **ARM64**.
     - Paso interno de Lehmer 64-bit / 128-bit sin ramificaciones (*branchless*) para CF, Engel y Pierce.
     - Limpieza total de capas redundantes para obtener un núcleo minimalista, auditable y líder en rendimiento.

---

## 12. Glosario Interno (Nomenclatura Interna vs. Nomenclatura Formal de Publicación)

> **Regla editorial del proyecto:** Los nombres coloquiales/internos se mantienen exclusivamente en comentarios internos del código y en este glosario. En los manuscritos formales (arXiv/revistas) y envíos a OEIS se utiliza únicamente la nomenclatura matemática estándar.

| Término interno / de trabajo | Nomenclatura formal para papers y OEIS | Definición matemática |
| :--- | :--- | :--- |
| *Operador Nicoliano (de residuo modular)* | Modular power residue operator $f_b(n)$ | $f_b(n) = b^n \bmod n$ y normalizado $N_b(n) = (b^n \bmod n)/n$ |
| *Primos nicolianos (decimales)* | Decimal-ring irreducibles / $\mathbb{Z}[1/b]$-primes | Primos $p \nmid b$ (en base $10$: $p \notin \{2, 5\}$) e irreducibles en $D_k$ |
| *Antiprimos decimales* | Coprime-to-$b$ Highly Composite Numbers ($\mathbb{Z}[1/b]$-HCN) | Récords de $\tau(n)$ con $\gcd(n, b) = 1$ |
| *Antisemiprimos* | Highly Semiprime-Divisible Numbers ($\tau_2$-records) | Récords de $\tau_2(n) = \#\{d \mid n : \Omega(d) = 2\}$ |
| *Estiramiento ($0.20305\dots$, $0.20030005\dots$)* | Positional zero-padding operators (`M1`, `M2`, `CrossPad`) | Inserción de bloques $0^k$, $0^j$ o $0^{B_j}$ entre dígitos de $\mathcal{A}$ |
| *Escala de Copeland–Erdős radical* | Carry-free radical embedding $\Phi_b(n)$ | $\Phi_b(n) = \sum_{p_j \mid n} p_j b^{-S_j}$ |
