# RES-P2 — Umbral efectivo $B_0(k)$ en P2 (`paper2/luroth-mbonacci-concatenations.tex`)

No edité ningún archivo del repo. Scripts y salidas: `/tmp/claude-1000/s/520583809826/scratchpad/res_p2/`
(`b0.py`, `heur.py`, `spot5.py`, `rational.py`, `odd_engel.py`, `b0_pierce.json`, `b0_engel.json`, `*.log`).
Toda conclusión se apoya en `int`/`Fraction`; los floats solo aparecen en los resúmenes `log10` que se imprimen.

---

## 1. Enunciado actual (dónde está y por qué existe $B_0(k)$)

* **Thm `thm:dichotomy`** (l.~497–590). Para cada rama $b\equiv r \pmod{M_k}$ del caso (1):
  $b_0(k,r)=\max_{j\le k} b_0(j)$, donde
  $b_0(j)=\max\bigl(1+\max_{n\le N}u_n,\ \lfloor C_j/\lambda_j\rfloor+1,\ \lfloor C'_j/\mu_j\rfloor+1\bigr)$.
  Aquí $C_j, C'_j$ son colas $\ell^1$ ponderadas por $2^{-m}$ de los polinomios truncados $\widetilde w_j,\widetilde u_j$,
  más un término de truncación $2^{-(N-D_j-d_j-1)}\prod\|q_\ell\|_1$; $N\ge N_{\min}=\max_j(D_{j-1}+2d_{j-1}+s_j+1)$.
* **Por qué existe** (prueba l.~592–668): con $x_b=F_N(1/b)+\varepsilon_0$, $0<\varepsilon_0\le b^{-N}$, se propaga por los $j$ mapas afines:
  $x^{\rm cand}_j=\lambda_j b^{-d_j}+R_j(b)$, $|R_j|\le C_j b^{-d_j-1}$ para todo $b\ge 2$. Si $b>C_j/\lambda_j$ y $b>C'_j/\mu_j$
  el término principal domina, luego $0<x^{\rm cand}_j<x_{j-1}$ y $q_j(b)$ es el verdadero denominador.
* **Cor `cor:ce-quasipoly`** (l.~667–721): $B_0(k)=\max_{r \bmod M_k} b_0(k,r)$ con $u_n=p_n$; **solo tabulado** para $k\le4$
  (Pierce 11, 49, 710, 130 383; Engel 10, 21, 120, 33 314; entre paréntesis los valores con $N_{\min}+2$).
  También aparece en la tabla maestra `tab:master-thresholds` (Apéndice, l.~1441–1476). Lüroth: `cor:ce-luroth-b0` (l.~947).
* Implementación: `ceexp.trace_formal_branch` / `formal_{pierce,engel}_tree` (`src/ceexp/laurent.py`) y
  `tests/test_paper2_theorems.py::test_dichotomy_effective_thresholds_b0` (l.~1015).

## 2. Datos (recálculo exacto y extensión a $k=5$)

Script `res_p2/b0.py` (reimplementación independiente de $C_j, C'_j$ con `Fraction`; $u=$ los 22 primeros primos, suficiente
porque $N_{\max}+2\le 13$).

| tipo | $k$ | ramas | $\max M_k$ | $B_0(k)$ [$N_{\min}$] | $B_0(k)$ [$N_{\min}+2$] | $F(k)$ (Lema) | $\max d$ | $\max s$ | $\min(\lambda,\mu)$ |
|---|---|---|---|---|---|---|---|---|---|
| Pierce | 1 | 2 | 2 | 11 | 12 | 214 | 1 | 0 | 1/2 |
| Pierce | 2 | 4 | 6 | 49 | 24 | 2 152 | 1 | 1 | 1/6 |
| Pierce | 3 | 10 | 42 | 710 | 352 | 239 759 | 1 | 1 | 1/14 |
| Pierce | 4 | 90 | 1 050 | 130 383 | 63 705 | 62 379 714 | 2 | 1 | 1/231 |
| **Pierce** | **5** | **11 471** | 618 450 | **26 189 032 273** | **13 142 457 230** | 24 675 144 750 791 | 2 | 1 | 1/303 450 |
| Engel | 1 | 2 | 2 | 10 | 12 | 86 | 1 | 0 | 1/2 |
| Engel | 2 | 4 | 6 | 21 | 18 | 1 042 | 1 | 1 | 1/6 |
| Engel | 3 | 10 | 42 | 120 | 90 | 24 516 | 1 | 2 | 1/21 |
| Engel | 4 | 109 | 1 974 | 33 314 | 18 708 | 19 144 528 | 1 | 2 | 1/210 |
| **Engel** | **5** | **24 854** | 4 024 986 | **2 356 571 551** | **1 285 230 146** | 2 946 451 939 154 | 1 | 2 | 1/194 721 |

* $k\le4$: **coinciden exactamente** con el Cor. `cor:ce-quasipoly`, el test y el número de ramas (90 Pierce, 109 Engel).
* $k=5$ (nuevo): umbrales formales, son cotas superiores válidas por el Teorema (no son onsets agudos). Spot-check:
  en la rama argmax y en 20 ramas aleatorias, la expansión certificada (`certified_base_interval`) en el primer $b\ge b_0(5,r)$ de la rama
  coincide con los polinomios de la rama (ver resultado en `res_p2/spot5.log` y nota al final).
* **[emp] crecimiento doblemente exponencial** ($N=5$ valores por tipo, sin test estadístico, solo ajuste):
  $\log_{10}B_0^{\rm P}(k)=1.04,\,1.69,\,2.85,\,5.12,\,10.42$ y $\log_{10}B_0^{\rm E}(k)=1.00,\,1.32,\,2.08,\,4.52,\,9.37$;
  las diferencias se duplican aprox. ($\times 2.0$–$2.3$), es decir $\log B_0(k)\approx c\cdot 2^k$ con
  $c_{\rm P}\approx 0.33\ln 10$, $c_{\rm E}\approx 0.29\ln 10$. Lo mismo para $1/\min(\lambda,\mu)$: el denominador
  aproximadamente se eleva al cuadrado a cada paso. El mecanismo es el mismo que en el modelo exacto de la §4.2 (Sylvester).

## 3. Resultado demostrado: cota explícita en forma cerrada

**Lo que sí se puede y lo que no.** La prueba de `thm:dichotomy` produce una cota en forma cerrada en función de $k$ y de
los *invariantes de rama* $(u_1,\theta_\ell,\theta'_\ell,d_\ell,\|q_\ell\|_1)$. Una función de $k$ *solamente*, incondicional para
$\mathrm{CE}_b$, **no** se puede extraer de la prueba: depende de (i) los órdenes $s_j=\operatorname{ord}_t r_j$, que son datos
aritméticos de la sucesión (un $s_j$ grande significa que $(p_n)$ cumple una recurrencia lineal racional de orden $\le D_j$ en un
tramo largo; no hay cota a priori sin cálculo), y (ii) las alturas de $\lambda_j$ y $q_j$, que según los datos crecen
doblemente exponencialmente. Abajo: Lema (incondicional), Corolario (explícito en $k$ bajo hipótesis uniformes explícitas),
y en la §4 un modelo donde $B_0(k)$ sí sale en forma cerrada y es agudo.

### LaTeX listo para pegar

```latex
\begin{lemma}[Closed-form bound for the effective branch threshold]\label{lem:b0-closed}
Work on a branch $b \equiv r \pmod{M_k}$ in Case~(1) of Theorem~\ref{thm:dichotomy}, with
truncation $N \ge N_{\min}(k,r)$, and put
\[
  S_N := \max\Bigl(1,\ \sum_{n=1}^{N} u_n 2^{-n}\Bigr), \qquad
  \Pi_j := \prod_{\ell=1}^{j}\bigl(1 + 2^{d_{\ell-1}}\|q_\ell\|_1\bigr) \quad (\Pi_0 := 1).
\]
Then for every $1 \le j \le k$,
\[
  C_j \le \bigl(2^{d_j+1}+1\bigr) S_N \Pi_j, \qquad
  C_j' \le \bigl(2^{d_j'+2}+1\bigr) S_N \Pi_j ,
\]
and consequently
\[
  b_0(k,r) \le F_r(k) := \max\!\Bigl(1+\max_{n\le N}u_n,\ \max_{1\le j\le k}
     \Bigl\lfloor \frac{(2^{d_j+1}+1) S_N \Pi_j}{\lambda_j} \Bigr\rfloor + 1,\
     \max_{1\le j\le k}\Bigl\lfloor \frac{(2^{d_j'+2}+1) S_N \Pi_j}{\mu_j} \Bigr\rfloor + 1 \Bigr).
\]
Moreover the leading coefficients are explicit products: $\lambda_j = u_1\prod_{\ell=1}^{j}\theta_\ell$ and
$\mu_j = \theta_j'\,u_1\prod_{\ell=1}^{j-1}\theta_\ell$, where
$(\theta_\ell,\theta_\ell') = (\phi_\ell, 1-\phi_\ell)$ (Pierce, $\phi_\ell>0$),
$(1-\phi_\ell,\phi_\ell)$ (Engel, $\phi_\ell>0$), and, when $\phi_\ell = 0$ with
$r_\ell(t) = \alpha_\ell t^{s_\ell} + \cdots$:
$(\alpha_\ell, 1)$ (Pierce, $\alpha_\ell>0$), $(1,|\alpha_\ell|)$ (Pierce, $\alpha_\ell<0$),
$(1,\alpha_\ell)$ (Engel, $\alpha_\ell>0$), $(|\alpha_\ell|,1)$ (Engel, $\alpha_\ell<0$).
\end{lemma}

\begin{proof}
For a Laurent polynomial $f(t)=\sum_m f_m t^m$ put $|f| := \sum_m |f_m| 2^{-m}$; this is the value at
$t=1/2$ of the polynomial with coefficients $|f_m|$, hence $|f+g|\le|f|+|g|$ and $|fg|\le|f||g|$.
For $q(b)=\sum_{m=0}^{d} q_m b^m$ we have $|q(t^{-1})| = \sum_m |q_m| 2^{m} \le 2^{d}\|q\|_1$.

\emph{Step 1: $|\widetilde w_j| \le S_N\Pi_j$.} For $j=0$, $|\widetilde w_0| = \sum_{n\le N}u_n2^{-n}\le S_N$.
If $|\widetilde w_{j-1}|\le S_N\Pi_{j-1}$, then in both the Pierce recurrence
$\widetilde w_j = 1-q_j(t^{-1})\widetilde w_{j-1}$ and the Engel recurrence
$\widetilde w_j = q_j(t^{-1})\widetilde w_{j-1}-1$,
\[
  |\widetilde w_j| \le 1 + 2^{d_{j-1}}\|q_j\|_1 S_N\Pi_{j-1}
  \le \bigl(1+2^{d_{j-1}}\|q_j\|_1\bigr) S_N\Pi_{j-1} = S_N\Pi_j,
\]
using $S_N\Pi_{j-1}\ge 1$. Since every factor of $\Pi_j$ is $\ge 1$, $\Pi_{j-1}\le\Pi_j$, and therefore
$|\widetilde u_j| \le |\widetilde w_{j-1}|+|\widetilde w_j| \le 2S_N\Pi_j$.

\emph{Step 2: the tail sums.} By the proof of Theorem~\ref{thm:dichotomy}, $\widetilde w_j$ is a polynomial
in $t$ supported on exponents in $[d_j,N]$ with $t^{d_j}$-coefficient $\lambda_j$, and likewise
$\widetilde u_j$ on $[d_j',N]$. Hence
\[
  \sum_{m=d_j+1}^{N}|\widetilde w_{j,m}|\,2^{-(m-d_j-1)}
  = 2^{d_j+1}\sum_{m>d_j}|\widetilde w_{j,m}|\,2^{-m} \le 2^{d_j+1}|\widetilde w_j|
  \le 2^{d_j+1}S_N\Pi_j,
\]
and analogously the first sum in $C_j'$ is at most $2^{d_j'+1}\cdot 2S_N\Pi_j$.

\emph{Step 3: the truncation terms.} Since $N-D_j\ge\max(d_j,d_j')+1$, the exponents
$N-D_j-d_j-1$ and $N-D_j-d_j'-1$ are $\ge 0$, so the corresponding powers of $2^{-1}$ are $\le 1$.
Moreover $\|q_\ell\|_1 \le 1+2^{d_{\ell-1}}\|q_\ell\|_1$ and $1+\|q_j\|_1\le 1+2^{d_{j-1}}\|q_j\|_1$, so
$\prod_{\ell\le j}\|q_\ell\|_1\le\Pi_j\le S_N\Pi_j$ and
$(1+\|q_j\|_1)\prod_{\ell<j}\|q_\ell\|_1\le\Pi_j\le S_N\Pi_j$.
Adding Steps~2 and~3 gives the stated bounds on $C_j$ and $C_j'$; since
$x\mapsto\lfloor x/\lambda\rfloor+1$ is non-decreasing, $b_0(j)$ is bounded by the corresponding term of
$F_r(k)$, and taking the maximum over $j$ gives $b_0(k,r)\le F_r(k)$.

\emph{Step 4: the product formula.} The leading coefficient of $w_0=F$ is $c_0=u_1$, and
$c_j=\lambda_j$. The case analysis in the proof of Theorem~\ref{thm:dichotomy} gives
$w_j=(\gamma_j+r_j)w_{j-1}$, $w_{j-1}-w_j=(1-\gamma_j-r_j)w_{j-1}$ (Pierce) and
$w_j=(\eta_j-r_j)w_{j-1}$, $w_{j-1}-w_j=(1-\eta_j+r_j)w_{j-1}$ (Engel). Reading off the lowest-order
coefficient of each factor in the four cases ($\phi_j>0$; $\phi_j=0$ with $\alpha_j>0$ or $\alpha_j<0$)
gives $\lambda_j=\theta_jc_{j-1}$ and $\mu_j=\theta_j'c_{j-1}$ with the stated $(\theta_j,\theta_j')$.
Induction on $j$ finishes the proof.
\end{proof}

\begin{corollary}[Bound explicit in $k$ under uniform branch data]\label{cor:b0-explicit-k}
Suppose that along a branch in Case~(1), for all $1\le j\le k$:
$d_{j-1}\le\delta$, $\max(d_j,d_j')\le\delta'$, $\|q_j\|_1\le Q$ and $\min(\theta_j,\theta_j')\ge\tau\in(0,1]$.
Then
\[
  b_0(k,r)\ \le\ \max\!\Bigl(1+\max_{n\le N}u_n,\ \Bigl\lfloor
     \frac{(2^{\delta'+2}+1)\,S_N}{u_1}\Bigl(\frac{1+2^{\delta}Q}{\tau}\Bigr)^{k}\Bigr\rfloor+1\Bigr),
  \qquad N = N_{\min}(k,r)\le k\delta+\delta'+1 .
\]
\end{corollary}

\begin{proof}
By Lemma~\ref{lem:b0-closed}, $\Pi_j\le(1+2^\delta Q)^j$ and $\min(\lambda_j,\mu_j)\ge u_1\tau^j$, and both
$(1+2^\delta Q)^j$ and $\tau^{-j}$ are non-decreasing in $j$. The bound on $N_{\min}$ follows from
$D_{j-1}+2d_{j-1}+s_j+1 = D_j + (d_{j-1}+s_j) + 1 \le j\delta + \delta' + 1$, because
$\max(d_j,d_j') = d_{j-1}+s_j$ whenever $s_j\ge1$ and $=d_{j-1}$ when $s_j=0$.
\end{proof}
```

*Nota sobre la prueba del corolario:* $\max(d_j,d'_j)=d_{j-1}+s_j$ se lee directamente del Teorema (los órdenes están en
$\{d_{j-1},d_{j-1}+s_j\}$ y en el caso $\phi_j=0$ siempre uno de los dos es $d_{j-1}+s_j$).

**Comparación $F$ vs $B_0$** (tabla de §2; $F$ comprobado rama a rama: el script hace `assert C <= Cbar` en las
11 471 + 24 854 ramas de $k=5$ y en todas las de $k\le4$):
$F/B_0$ va de $\approx 9$–$20$ ($k=1$) a $\approx 10^{3}$ ($k=5$; máximo por rama hasta $\approx 2\cdot10^3$). La pérdida viene
de acotar las colas por $|\cdot|$ en $t=1/2$ (factor $2^{d_j+1}$) y por la norma producto $\Pi_j$ en vez de la cola real.
Mejora fácil (también válida, misma prueba): sustituir $2^{d}\|q\|_1$ por $\hat q(2)=\sum_m|q_m|2^m$.
El corolario es "explícito en $k$" pero con $(Q,\tau)$ que **en $\mathrm{CE}_b$ dependen de $k$**:
$\max\|q\|_1 = 2, 5, 30, 283, 295\,386$ y $\min(\lambda,\mu)=1/2,1/6,1/14,1/231,1/303\,450$ (Pierce), así que no da
una exponencial simple; el comportamiento observado es doblemente exponencial.

## 4. Marco de Laurent para sucesiones polinómicas / recurrentes lineales (tarea opcional)

### 4.1 Demostrado: grados acotados cuando $F\in\mathbb{Q}(t)$

```latex
\begin{proposition}[Bounded degrees for rational generating functions]\label{prop:rational-degrees}
Let $F(t)=U(t)/V(t)$ with $U,V\in\mathbb{Q}[t]$, $V(0)=1$, $\operatorname{ord}_tU = 1$, and put
$h:=\max(\deg U,\deg V)$. (This covers every integer sequence satisfying a linear recurrence with
constant rational coefficients, in particular $u_n=P(n)$ with $P\in\mathbb{Z}[n]$, where $h=\deg P+1$.)
Along every branch of the formal Pierce or Engel algorithm of Theorem~\ref{thm:dichotomy},
as long as $w_{j}\not\equiv0$:
\[
  d_j\le h,\qquad d_{j-1}+s_j\le h,\qquad\text{hence}\qquad
  \deg q_j\le h \ \text{ and }\ N_{\min}(k,r)\le (k+1)h+1 .
\]
\end{proposition}

\begin{proof}
Put $R_j:=Vw_j$. Then $R_0=U$ and $R_j = V - q_j(t^{-1})R_{j-1}$ (Pierce) or
$R_j = q_j(t^{-1})R_{j-1}-V$ (Engel). By induction $R_{j-1}$ is a polynomial of degree $\le h$; since
$q_j(t^{-1})$ only has exponents $\le0$, $R_j$ is a Laurent polynomial with exponents $\le h$. It is also a
power series, being the product of the power series $w_j$ and $V$. So $R_j\in\mathbb{Q}[t]$ with
$\deg R_j\le h$, and $\operatorname{ord}R_j=\operatorname{ord}w_j=d_j$ because $V(0)=1$. Hence $d_j\le h$ when
$R_j\neq0$. Similarly $r_jR_{j-1} = V - P_j(t^{-1})R_{j-1}$ is both a power series and a Laurent polynomial
with exponents $\le h$, of order $s_j+d_{j-1}$ when $r_j\not\equiv0$. So $s_j+d_{j-1}\le h$. Finally
$D_{j-1}+2d_{j-1}+s_j+1 = D_j+(d_{j-1}+s_j)+1\le jh+h+1$.
\end{proof}
```

So in the rational case every order is bounded **a priori**, and the only open input to Lemma/Corollary 3 is the height of
$(q_j,\theta_j)$.

### 4.2 Demostrado (con cómputo exacto para bases pequeñas): modelo exacto con $B_0(k)$ en forma cerrada

Sea $x_b$ la concatenación en base $b$ de los impares $1,3,5,\dots$ ($u_n=2n-1$, $F=t(1+t)/(1-t)^2$, $h=2$).
Sea $s_0=2$, $s_{j+1}=s_j^2-s_j+1$ (sucesión de Sylvester: $2,3,7,43,1807,3\,263\,443,\dots$).

**Proposición.** Para $k\ge2$ y todo entero $b\ge3$: los $k$ primeros denominadores de Engel de $x_b$ son
$(b-2,\ b+s_1-1,\ \dots,\ b+s_{k-1}-1)$ **si y solo si** $b\ge s_k+1$. Para $k=1$: $a_1=b-2$ si y solo si $b\ge6$.
Por tanto el onset exacto es $B_{\rm on}(k)=s_k+1$, doblemente exponencial ($s_k-1\ge 2^{2^{k-1}}$).

*Prueba (resumen completo).*
(a) Formal/real exacto: con $a_0=-1$, $a_{j}=a_{j-1}^2-a_{j-1}+1$ (así $a_j=s_j$ para $j\ge1$), sea
$y_j^F:=(b-a_j)/(b-1)^2$. Identidad: $(b-1)^2=(b-a)(b+a-2)+(a-1)^2$, luego
$1/y^F_{j-1}=b+a_{j-1}-2+f_j$ con $f_j=(a_{j-1}-1)^2/(b-a_{j-1})$, y
$(b+a-1)\,y^F_{j-1}-1=y_j^F$. Si $b>a_j$ (equivalente a $f_j<1$) el paso de Engel de $y^F_{j-1}$ da $q_j=b+a_{j-1}-1$ y la
fracción $1-f_j=(b-a_j)/(b-a_{j-1})\ge 1/(2b)$. Con $j=0$: $y_0^F=(b+1)/(b-1)^2=F(1/b)$.
(b) Perturbación: $\Delta_b:=F(1/b)-x_b$. Con $L=\lceil (b+1)/2\rceil$ (primer impar $\ge b$), $0<\Delta_b\le\sum_{n\ge L}(2n-1)b^{-n}$
(positividad: la cola de dígitos es $<b^{-(L-1)}\le u_Lb^{-L}$). Como las $q$ son las mismas,
$y_j^x=y_j^F-\bigl(\prod_{\ell\le j}q_\ell\bigr)\Delta_b$. El paso $j$ es correcto si
$\prod_{\ell<j}q_\ell\,\Delta_b\le y^F_{j-1}-1/q_j=(1-f_j)/(q_j(q_j-1+f_j))$, y basta $\Delta_b\le(2b)^{-(j+2)}$
(usando $q_\ell<2b$). Para $b\ge50$ y $b>s_k$: $k<1+\log_2\log_2 b$ y $\sum_{n\ge L}(2n-1)b^{-n}\le 3Lb^{-L}\le b^{2-L}$,
y $L\ge (b+1)/2\ge 2k+6$; luego $\Delta_b\le b^{-2(k+2)}\le(2b)^{-(k+2)}$. Así que todos los pasos $\le k$ son correctos.
(c) Fallo si $50\le b\le s_k$: sea $j$ mínimo con $b\le s_j$; los pasos $<j$ son correctos por (b) y en el paso $j$ se tiene
$f_j\ge1$, así que $y^x_{j-1}<y^F_{j-1}\le 1/q_j$, de donde $\lceil 1/y^x_{j-1}\rceil\ge q_j+1$.
(d) $3\le b<50$: verificación exhaustiva certificada (encierro racional $[lo,hi]$ de $x_b$ y prefijo común de Engel)
para $k\le4$ y $b\le s_k+400$; el conjunto de fallos es exactamente $\{3,\dots,s_k\}$ para $k=2,3,4$ y $\{3,4,5\}$ para $k=1$.
Para $k\ge5$ y $b<50$ el fallo ya ocurre en el paso $\le4$. $\square$

Comparación con el umbral del Teorema en este modelo ($N_{\min}$): $b_0(k)=8,27,198,8\,577,15\,501\,348,50\,587\,770\,516\,327$
frente al onset exacto $6,8,44,1\,808,3\,263\,444,10\,650\,056\,950\,808$: **$b_0(k)/B_{\rm on}(k)\to\approx4.75$**, es decir el
umbral efectivo del paper es *asintóticamente agudo salvo una constante* en este modelo. $F(k)$ (Lema) es $\approx10^3$ veces mayor.
Además el árbol formal tiene **una sola rama** ($M_k=1$), con $\phi_j=0$, $\alpha_j=(a_{j-1}-1)^2>0$ en todos los pasos:
$F\in\mathbb{Q}(t)$ y aun así la expansión formal de Engel **nunca termina**.

### 4.3 Conjeturado / observado (no demostrado)

* $F\in\mathbb{Q}(t)$ **no** implica el caso (2) (terminal). Obs. exactas (`rational.py`, $k\le6$): $u\equiv1$, $u=2^{n-1}$:
  terminan en $k=1$ (Pierce y Engel); $u=n$: termina en $k=2$; Fibonacci: termina ($k=4$ Pierce, $k=2$ Engel); $u=2n-1$ Pierce: todas las ramas
  terminan en $k\le3$; **$u=2n-1$, $n^2$, $n^3$ en Engel: rama única que no termina** (para $2n-1$ probado arriba).
  Para $n^2$ en Engel: $q_j=b+c_j$ con $c=-3,4,24,620,385\,520,\dots$ (recurrencia de 2 parámetros, sin identificar).
  Pierce con $n^2$, $n^3$: el árbol explota (49 y 1 369 ramas en $k=2$; >20 000 en $k=3$).
* Conjetura C2-a: para $F=U/V$ racional, la expansión formal de Engel (o de Pierce) termina en la rama $r$ si y solo si
  hay un paso con $r_j\equiv0$, y el "tipo" de no terminación está controlado por una dinámica polinómica sobre los coeficientes
  de $R_j=Vw_j$ en el espacio de polinomios de grado $\le h$ (Prop. 4.1); en $h=2$ esa dinámica es $a\mapsto a^2-a+1$.
* Conjetura C1-a [emp, $N=5$]: para $\mathrm{CE}_b$, $\log B_0(k)\asymp 2^k$ (Pierce y Engel).

## Confianza

* Recálculo de la tabla ($k\le4$) y valores nuevos $k=5$: **alta** (aritmética exacta, coincide al dígito con paper y test; spot-check
  certificado, ver abajo).
* Lema 3 + Corolario: **alta** (prueba corta, elemental; además comprobado numéricamente $C\le\bar C$ rama a rama).
* Prop. 4.1: **alta**. Prop. 4.2 (Sylvester): **alta** para el álgebra y la parte $b\ge50$; la constante "50" y la cota de la cola
  conviene re-chequearlas al redactar (son desigualdades con holgura amplia); bases $<50$ cubiertas por cómputo exacto.
* Conjeturas 4.3: observación, no prueba.

## HALLAZGOS

1. La auditoría pide "$B_0(k)$ como función explícita de $k$": **no es alcanzable incondicionalmente desde la prueba** para
   $\mathrm{CE}_b$ (dependencia de $s_j$ y de alturas); lo honesto es el Lema (forma cerrada en invariantes de rama) + el
   Corolario condicional + [emp] crecimiento doblemente exponencial. Recomiendo escribir así la respuesta a C1.
2. El Cor. `cor:ce-quasipoly` llama a $B_0(k)$ "computed effective thresholds (upper bounds for the onset)"; correcto. Pero el
   texto "Exhaustively certifying every integer base $2\le b\le B_0(k)$" para $k=5$ ya no sería factible ($B_0^{\rm P}(5)\approx2.6\cdot10^{10}$):
   si se añaden los valores $k=5$, deben ir como cotas superiores, sin onset agudo.
3. El paper dice que en el caso (2) "$w_j\equiv0$ iff $F\in\mathbb{Q}(t)$ coincide con la expansión finita"; es correcto, pero
   un lector podría inferir el recíproco ("$F$ racional ⇒ terminación"). El ejemplo $u_n=2n-1$ (Engel) lo refuta: conviene una
   observación explícita si C2 se aborda.
4. `b0_j` en el Teorema usa $\max_{n\le N}u_n$ (p.ej. $1+p_N$); en $k=5$ el término dominante siempre es $C/\lambda$, nunca $1+p_N$.
5. Lüroth (`cor:ce-luroth-b0`): $B_0^{\rm L}(k)=10,65,129,258,516$ crece **geométricamente** (×2), no doblemente exponencial:
   coherente con el "collapse" $d_j=0$ de `thm:luroth-dichotomy` (los $q_j$ pasan a ser casi constantes). No lo verifiqué aquí.

## IDEAS para investigaciones futuras

* **Cota inferior** doblemente exponencial para $\min(\lambda,\mu)$ en $\mathrm{CE}_b$ (los denominadores de $\phi_j$ se "elevan al
  cuadrado" vía el coeficiente líder $1/\lambda_{j-1}$ de $q_j$): probaría que $\log B_0(k)\gg 2^k$ es inherente al método.
* Medida de irracionalidad formal: acotar $s_j$ para $F_{\rm CE}$ equivale a acotar cuánto tiempo los primos cumplen una
  recurrencia lineal de orden $\le D$; un resultado tipo "aproximantes de Padé de $\sum p_nt^n$" daría el $F(k)$ incondicional.
* Clasificar la dinámica $R_{j-1}\mapsto R_j$ en $\{\deg\le h\}$ para $F$ racional (familia $t(1-at)/(1-t)^2$ ⇒ Sylvester en Engel);
  para $u_n=n^2$ debería salir un mapa polinómico en 2 variables. Puede dar familias infinitas con onset exacto en forma cerrada.
* Afinar el Lema con $\hat q(2)$ y con la cola real de $w_j$ en lugar de $|\cdot|$ global: debería bajar $F/B_0$ de $10^3$ a $O(10)$.
* Probar el factor asintótico $b_0(k)/B_{\rm on}(k)\to c$ en el modelo de impares (observado $\approx4.75$).

## Nota final: spot-check $k=5$ (completado)

`res_p2/spot5.log`: en Pierce y Engel, la rama argmax y 20 ramas aleatorias (21/21 cada una) dan la expansión certificada
(`certified_base_interval`) igual a los polinomios de la rama en el primer $b\ge b_0(5,r)$ de la rama.
Ramas argmax (todas de grado 1):
* Pierce $b\equiv5035\pmod{14322}$, $b_0=26\,189\,032\,273$: $q_j = \tfrac{b-3}{2},\ \tfrac{2b-5}{3},\ \tfrac{6b-5}{7},\ \tfrac{42b+379}{11},\ \tfrac{462b-539\,795}{31}$.
* Engel $b\equiv1064\pmod{3990}$, $b_0=2\,356\,571\,551$: $q_j=\tfrac{b}{2},\ \tfrac{2b-1}{3},\ \tfrac{6b-7}{7},\ \tfrac{42b-223}{5},\ \tfrac{210b+73\,530}{19}$.
Observación: el término constante de $q_5$ explota (≈$5\cdot10^5$) mientras el grado se queda en 1 — exactamente el mecanismo
"Sylvester" del modelo 4.2 (constantes que crecen cuadráticamente), lo que explica $\log B_0(k)\asymp2^k$.
Los coeficientes líderes son cocientes de primoriales ($42=2\cdot3\cdot7$, $462=2\cdot3\cdot7\cdot11$, $210=2\cdot3\cdot5\cdot7$): IDEA, probar la fórmula general
del coeficiente líder de $q_j$ en la rama de grado 1.
