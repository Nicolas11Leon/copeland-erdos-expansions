# Verificación Independiente de la Auditoría Externa P8–P14

**Fecha:** 2026-12-07  
**Oráculo independiente:** [`experimentos/verify_audit_P8_P14.py`](../../../experimentos/verify_audit_P8_P14.py) (`mpmath` 50 dps, `sympy`, `scipy`, `Fraction`, `ConvexHull`) + `scripts/bibcheck.py --online` (76/76 DOIs PASS) + inspección directa de los commits exactos de cada PR (`0046c8b`, `2299c02`, `4e3549e`, `c29bcd2`, `efc9ec3`, `76cb5b3`, `56c526a`).

---

## Resumen Ejecutivo: Qué es Error Real vs. Falsa Alarma vs. Matiz

| Paper (PR) | Errores confirmados (corregir) | Falsas alarmas / malas lecturas de la auditoría | Resultados nuevos del auditor |
|---|---|---|---|
| **P8** (`#169`) | `q=24883 = 149·167` en `.tex:458` y verifier; `p=3` omitido en columnas $d_2,d_3=0$ para $b=7,10$; frase "overshoot" imprecisa en $X=1000,10000$ | **4 falsas alarmas:** Ley (6) ya es condicional en `thm:dirichlet-theta(2)`; `14.302%→16.034%` varía con $b$ (no $X$); LTE $p=2$ ya probado en `tex:199`; finitud FP ya probada en `tex:444` | **Confirmado 100%:** $g_2(pqr) \le 2$ (31 casos $<3\cdot 10^6$) y criterio Chernick ($k<1000$: `6,100,216,370,506,930`). **Extra nuestro:** $g_3(512461)=+3$ |
| **P9** (`#170`) | 4 valores de $\zeta(-1/d)$ mal en tabla (`d=6,7,8,560`); `tex:335` debe ser `≥`; prueba $M_d$ incompleta en $a\ge 2$; `exp22a/b` sin versionar; `Var(W_{1000}^{(2)})` ruidosa por $N/L=10$ | **3 falsas alarmas:** `thm:sigmadelta` (`tex:134`) ya explicita todas las hipótesis; fórmula completa `eq:Md` ya existe (`tex:322–328`, 0 fallos en $2\le d\le 200$); `To18` ya está citado | **Extra nuestro:** $Z_{\mathrm{cyc}}\neq 0$ para todo $d\le 999$ impar; forma cerrada $|Z_{\mathrm{cyc}}|=\sqrt{q}$ (suma de Gauss, $n=2q$) y $2\sin(\pi/2^a)$ ($n=2^a$) |
| **P10** (`#186`) | $x_5^*=5.148\times 10^{23}$ (no `3.46e23`), $x_6^*=2.851\times 10^{64}$ (no `1.96e64`), $x_4^*=5.28\times 10^8$ (no `5.29e8`); $a_6=2b+1049$ (no `~2b+1048`); conteos `28` vs `29` y `9` vs `10` | **3 falsas alarmas:** 4×`B023` son **benignos** (no son bug: `r5=27/8` constante evaluada in-loop); Fase III ya es incondicional en `thm:three-phase`; `Na82`, `RS62`, `Sh86`, `Ga76` ya están en bib | **Extra nuestro:** umbral nítido exacto **$B^* = 544{,}477$** ($b=544{,}473\Rightarrow 2b+1050$, $b\ge 544{,}477\Rightarrow 2b+1049$) |
| **P11** (`#185`) | PQ de $n=18$ (`a_863`) tiene **72** dígitos (no 71); falta régimen espejo (5); etiquetas `b=12, 90` y "Prime base" vs "Single-prime"; $N_0$ no efectivo | **1 matiz menor:** el patrón `27·a = 2^i·5^j - c` (`a_59`, `a_77`) es de **$x_{60}(2,3)$**, no de base 10 | **Confirmado 100%:** régimen espejo $b=666$ ($\mu\ge 2.16892$), 43 bases $18M$ y 994 bases $54M$ |
| **P12** (`#184`) | `tex:784`: $U_{84}$ debe ser $U_{82}$ ($(17/83)=+1$, $83^2\mid U_{82}$, $83\nmid U_{84}$); declarar método KS de Stephens (1970) | **1 falsa alarma:** $p\nmid Q\Delta$ ya está en los enunciados de ambos teoremas GL2 (`tex:656, 737`) | Secuencia $\{n:\lambda(n)\mid n(n-1)\}$ confirmada (`4,6,8,9,12,...`) |
| **P13** (`#183`) | Reescribir atribución a Besicovitch en abstract (`tex:50`); aclarar `(including n=1)` en `95,313`; etiquetar `[Model]` en `tex:52, 681, 683`; añadir `\bibitem` de Selberg 1943 | **4 falsas alarmas en citas:** `HB79` ya se usa para $23/18$ (no `HB82`); `Pe98` (`Proc. LMS 76, 33–69`) verificado en Crossref; `BG58` y `Be40` ya están en la bibliografía | Todos los números y 76/76 DOIs reproducen al dígito |
| **P14** (`#182`) | **TODOS confirmados (bloqueantes para `qa`):** hub-join falso para `(6,10,15)`; 4 constantes truncadas (Achilles `0.069132`, $\sum 1/(pp')$ `0.3010932`, $D_{\mathrm{poly}}(\mathbb{Z}_{\ge 3})$ `2.360971`, semiprimos `0.864473`); 4 errores y cota falsa `<0.146` en `tex:493`; `5/12` condicional (sesgo LO–S) y `11/36` empírico; tabla anti-random fuera del verifier | **1 matiz importante:** la fórmula general $\rho_1(c)=2\mathbb{E}|X_k+X_{k+1}-1|-1$ es exacta, pero NO implica $\rho_1(c)=-\mathrm{ArcTV}$ en general (contraejemplo $Y=1-X$: $-1 \neq -1/2$); en $\{k\alpha\}$ hay que exigir $\alpha\in(0,1)$ | **Confirmados 100%:** Weyl $\{k\alpha\}$ y $\{k^2\alpha\}$, `CUT(K_{1,1,k})`, forma cerrada de Achilles y sesgo LO–S (`-1.45/log p_N`) |

---

## Detalle de Contradicciones Explicadas

1. **P8 — `Neg. rate` (`14.302% → 16.034%`) y "overshoot":**
   - `tab:cesaro` (`tex:655–663`) pone dos subtablas lado a lado: izquierda ($b=2$, $X \in [10^3, 2\cdot 10^5]$) y derecha ($X=50\text{k}$ fijo, $b \in \{2,3,5,7,10\}$). El auditor leyó `Neg. rate` (derecha) como función de $X$, cuando es función de $b$.
   - Por su parte, el texto del paper (`tex:646`) sí exagera ligeramente: a $X=1000$ hay *undershoot* (`0.5987 < 0.6079`) y a $X=10000$ el *overshoot* es `+0.0202` (no `0.004–0.015`).

2. **P9 — $\zeta(-1/d)$ mal en el `.tex` pero bien en `verify_paper9.py`:**
   - `verify_paper9.py:831–833` **ya contiene** los valores exactos de 20 dígitos para $d=6,7,8$ (`-0.37073765720476201404`, `-0.38664273176530440937`, `-0.39906966894504503551`), pero nunca fueron copiados de vuelta a `tab:stars` (`tex:361–364`), que conservó aproximaciones antiguas, y $d=560$ no tenía `assert`.

3. **P9 — Columna `Var(W_{1000}^{(2)})` "es ruido":**
   - No hay error en el teorema $\operatorname{Var}(W_L^{(2)}) = L/12 + 1/3 = 83.67$. Con $N = 10{,}000$ y $L = 1{,}000$ solo caben $R = 10$ ventanas disjuntas, cuyo error estándar de muestreo es $\approx 39.4$ (por eso incluso i.i.d. $U[0,1)$ arroja `32.21` en la tabla). Con $N = 10^6$ ($R = 1000$), nuestro oráculo da $82.39 \pm 3.69$, completamente consistente con $83.67$.

4. **P10 — `28` vs `29` y `9` vs `10` intervalos:**
   - En `verify_almost_primes.py:966–969`, `ge_intervals` incluye como último elemento el **intervalo continuo final** `(7454, len(seq4))`. Así, dentro de $[6100, 7453]$ hay **28** intervalos finitos (y el 29.º es el continuo desde $7454$). Exactamente igual en $k=3, b=3$: **9** intervalos finitos dentro de $[17, 86]$ y el 10.º continuo desde $87$.

5. **P10 — `a_6 ~ 2b + 1048` vs `a_6 = 2b + 1049`:**
   - Porque $1/e_5(\mathrm{SE}_b) = 2b + 1048 + 543958/b + 282313074/b^2 + O(b^{-3})$ se aproxima a $2b + 1048$ **por arriba**, el techo de Engel $a_6 = \lceil 1/e_5 \rceil$ se estabiliza en **$2b + 1049$**, con umbral nítido exacto en **$B^* = 544{,}477$** ($b \equiv 1 \pmod 4$).

6. **P10 — 4×`B023`:**
   - No es un bug: en `verify_almost_primes.py:362–381`, `t5` sí se captura por valor (`tv=t5`), mientras que la variable señalada por ruff es `r5 = Fraction(27, 8)`, que es constante y además las `lambda` se ejecutan inmediatamente en la misma iteración.

7. **P12 — Diferencia de `0.002–0.008` en $p_{\mathrm{KS}}$:**
   - `verify_prime_power_residues.py:110–112` usa la corrección de Stephens (1970) $z = (\sqrt{n} + 0.12 + 0.11/\sqrt{n}) D_{\mathrm{KS}}$ en la serie de Kolmogorov, mientras que el auditor usó `scipy.stats.kstest(..., method='exact')`. Ambos son válidos; solo faltaba documentar Stephens (1970).

8. **P14 — Por qué $V_{\mathrm{disk}}/\pi \approx 0.409$ en vez de $5/12 \approx 0.4167$ para $N_2^{(1/2)}(p)$:**
   - El sesgo de Lemke Oliver–Soundararajan (2016) en residuos consecutivos de primos módulo $8$ induce $\rho_1 \approx -1.45/\log p_N < 0$ (medido: $-0.1453$ en $N=2000$ y $-0.1031$ en $N=10^5$), bajando $V_{\mathrm{disk}}/\pi = \frac{1}{2} - \frac{1-\rho_1}{12}$ a $\approx 0.4087$. El valor $5/12$ es **condicional** a la equidistribución asintótica de pares de primos consecutivos mod $8$.

---

## Orden Recomendado de Remediación (sin tocar `main`)

1. **P13 (`#183`)** y **P12 (`#184`)** — correcciones menores, listos casi de inmediato.
2. **P11 (`#185`)** — 72 dígitos, etiquetas, $N_0$ explícito + régimen espejo (5).
3. **P8 (`#169`)** — `q=167` + `745`, columna `p=3`, frase overshoot + teorema Carmichael/Chernick + layout `papers/`.
4. **P10 (`#186`)** — $x_4^*, x_5^*, x_6^*$, $a_6 = 2b+1049$ ($B^*=544{,}477$), conteos `28`/`9`, hoist `r5` (`ruff` limpio).
5. **P9 (`#170`)** — 4 valores de $\zeta(-1/d)$, `≥` en `tex:335`, cierre prueba $M_d$ para $a\ge 2$, barras de error en $b=2$, versionar `exp22a/b`, layout `papers/`.
6. **P14 (`#182`)** — bloqueado hasta corregir hipótesis $\mathbb{F}_2$ del hub-join, las 4 constantes (con formas cerradas/colas), los 4 números + cota de `tex:493`, etiquetas condicional/empírica (`5/12`, `11/36`), script reproducible de `tab:antirandom`, teoremas de Weyl y `CUT(K_{1,1,k})`.
