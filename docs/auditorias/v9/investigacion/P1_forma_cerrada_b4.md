# RES-P1 — Constante implícita de $b_4(C_b)=\Theta(b^{b-6})$ (P1, Champernowne)

No se editó ningún archivo del repo. Scripts y datos en
`/tmp/claude-1000/s/520583809826/scratchpad/res_p1/` (`exp1.py`, `exp2.py`, `table.txt`,
`verify_closed_forms.py`, `ceexp_crosscheck.py`, `poly.py`, `mono.py`).

## 1. Enunciado actual (paper/expansions-copeland-erdos.tex)

- **Thm `thm:pierce-cb`** (l. 475–565): para $b\ge 8$, Pierce de $C_b$ empieza
  $[b-2,\ b(b-2),\ (b-1)^2]$ y
  $b_4(C_b)=\lfloor 1/(b(b-2)^2(b-1)^2\Delta_b)\rfloor=\frac{b^{b-2}}{(b-2)^2(b-1)^2}(1+O(b^{-2}))$,
  con $\Delta_b=b/(b-1)^2-C_b$, $b^{-(b-1)}<\Delta_b<b^{-(b-1)}(1+\frac{2b-1}{b(b-1)^2})$, y
  $\eta_3(C_b)=b/5+O(1)$. Prueba: cotas de cola $R_b-T_b$ + traza del mapa de Pierce;
  $x_4=Q_3\Delta_b$, $Q_3=b(b-2)^2(b-1)^2$.
- La forma "$\Theta(b^{b-6})$" aparece en el abstract (l. 51), en l. 993 (Thm `thm:pierce-ce`) y en
  la tabla l. 1187; es una consecuencia (correcta) del enunciado anterior, sin constante explícita.
- **Thm `thm:engel-cb`** (l. 1052): Engel de $C_b$ = $\langle b-1, b,\dots,b, a_{b-1}\ge b+1,\dots\rangle$,
  racha exacta $R=b-3$ para todo $b\ge5$ (ya demostrado vía Thm `thm:engel-general`).

**Nota sobre la auditoría:** "$b_4/b^{b-6}\approx b^{0.2}$" y "$\log_b b_4\approx b-5.8$" son
artefactos de $b$ pequeño: la razón es $1+6/b+21/b^2+\dots\to 1$ (en $b=10$ vale $1.8868=10^{0.276}$).
La constante implícita del $\Theta$ es **1** asintóticamente, y existe **fórmula cerrada exacta**.

## 2. Datos exactos (Fraction/enteros; intervalo certificado $[L, L+b^{-M}]$, $M=4b+30$)

Extracto de `table.txt` (completo b=8..60; las fórmulas se verificaron b=8..300):

| b | $b_4(C_b)$ | $b_4/b^{b-6}$ | $\kappa(b)$ | $(b_4/b^{b-6}-1-6/b)\,b^2$ | racha Engel | $a_{b-1}$ |
|---|---|---|---|---|---|---|
| 8 | 143 | 2.234375 | 2.241245 | 31.000 | 5 | 34 |
| 9 | 1483 | 2.034294 | 2.035233 | 29.778 | 6 | 43 |
| 10 | 18868 | 1.886800 | 1.886851 | 28.680 | 7 | 53 |
| 11 | 285883 | 1.775109 | 1.775110 | 27.788 | 8 | 64 |
| 12 | 5040479 | 1.688046 | 1.688046 | 27.079 | 9 | 75 |
| 13 | 101549781 | 1.618361 | 1.618361 | 26.503 | 10 | 88 |
| 14 | 2304240924 | 1.561362 | 1.561362 | 26.027 | 11 | 102 |
| 16 | 1620427451307 | 1.473770 | 1.473770 | 25.285 | 13 | 132 |
| 20 | 2229487072676275375 | 1.360771 | 1.360771 | 24.308 | 17 | 205 |
| 30 | 3.46e35 | 1.225675 | 1.225675 | 23.107 | 27 | 458 |
| 40 | 3.44e54 | 1.164091 | 1.164091 | 22.546 | 37 | 810 |
| 60 | 1.16e96 | 1.106113 | 1.106113 | 22.008 | 57 | 1815 |

($(\cdot)b^2\to 21+58/b$, coherente con la serie de $\kappa$.) Para $3\le b\le7$ el prefijo falla:
$b=3:[1,2,5]$, $b=4:[2,6,8]$, $b=5:[3,14,19]$, $b=6:[4,24,37]$, $b=7:[5,35,38]$.

Verificaciones:
- `verify_closed_forms.py`: $b_4=\lfloor A_b\rfloor$ para b=8..300 y $a_{b-1}=\lfloor(4b^2+2b+7)/8\rfloor$
  para b=5..300: **0 discrepancias**; $0<D_b-D_b^*<b^{-2b(b-1)}$ comprobado b=4..20 con $M=2b^2+4b+20$
  dígitos (gap normalizado $\approx 0.82\ldots0.95$, i.e. $\approx V_b-\sigma_b$).
- `ceexp_crosscheck.py`: `certified_base_interval(pierce/engel, champernowne_digits(...))` reproduce
  exactamente ambas fórmulas b=8..80, idéntico bajo `force_stdlib()` (ojo: gmpy2 no está instalado en
  este entorno, así que la paridad de backends es trivial aquí).
- `mono.py`: $\kappa'(b)<0$ (numerador $-6b^2(b+1)(b^4-b^2+3b+2)$); cotas de $\eta_3$ comprobadas
  (inferior con enteros exactos) b=8..200; $b_4/b^{b-6}$ estrictamente decreciente b=8..200.

## 3. Resultado demostrado (LaTeX listo para pegar)

Notación del paper: $\Delta_b=\frac{b}{(b-1)^2}-C_b$, $Q_3=b(b-2)^2(b-1)^2$.

```latex
\begin{lemma}[Exact two-digit tail of $C_b$]\label{lem:cb-tail}
For every integer $b \ge 3$, put $D_b := b^{b-1}\Delta_b$ and
\[
  D_b^{*} := \frac{b(b^3+2)}{(b^2-1)^2} = 1 + \frac{2b^2+2b-1}{(b^2-1)^2}.
\]
Then $D_b^{*} < D_b < D_b^{*} + b^{-2b(b-1)}$.
\end{lemma}

\begin{proof}
Let $y := b^{-2}$. The digits of $C_b$ after position $b-1$ are those of the two-digit integers
$b, b+1, \dots, b^2-1$ (occupying $2(b^2-b)$ positions), followed by those of the integers
$\ge b^2$. Hence $C_b = \sum_{k=1}^{b-1} k b^{-k} + b^{-(b-1)}\tau_b$ with
\[
  \tau_b = \sum_{j=b}^{b^2-1} j\,y^{\,j-b+1} + y^{\,b^2-b}\sigma_b,
\]
where $\sigma_b \in (0,1)$ is the base-$b$ number $0.(100)_b(101)_b\ldots$; since its first digit
is $1$ and its second is $0$, $\sigma_b > b^{-1}$. On the other hand
$\frac{b}{(b-1)^2} = \sum_{k\ge1} k b^{-k} = \sum_{k=1}^{b-1} k b^{-k} + b^{-(b-1)}\bigl(1 + \frac{b}{(b-1)^2}\bigr)$,
so $D_b = 1 + \frac{b}{(b-1)^2} - \tau_b$. Define
\[
  \tau_b^{*} := \sum_{j \ge b} j\,y^{\,j-b+1}
  = \frac{b\,y}{1-y} + \frac{y^2}{(1-y)^2}
  = \frac{b}{b^2-1} + \frac{1}{(b^2-1)^2}.
\]
Since $\frac{b}{(b-1)^2} - \frac{b}{b^2-1} = \frac{2b}{(b-1)^2(b+1)}$, we get
$1 + \frac{b}{(b-1)^2} - \tau_b^{*} = 1 + \frac{2b(b+1) - 1}{(b^2-1)^2} = D_b^{*}$, and
$(b^2-1)^2 + 2b^2 + 2b - 1 = b^4 + 2b = b(b^3+2)$. Finally
\[
  D_b - D_b^{*} = \tau_b^{*} - \tau_b = y^{\,b^2-b}\,(V_b - \sigma_b),\qquad
  V_b := \sum_{i \ge 0} (b^2+i)\,y^{\,i+1} = 1 + \frac{1}{b^2-1} + \frac{1}{(b^2-1)^2}.
\]
We have $V_b > 1 > \sigma_b$, and $V_b - \sigma_b < \frac{1}{b^2-1} + \frac{1}{(b^2-1)^2} + 1 - \frac1b < 1$
because $\frac{1}{b^2-1} + \frac{1}{(b^2-1)^2} < \frac1b$ for $b \ge 3$. Since
$y^{\,b^2-b} = b^{-2b(b-1)}$, the claim follows.
\end{proof}

\begin{theorem}[Closed form of the Pierce jump of $C_b$]\label{thm:cb-b4-exact}
For every integer $b \ge 8$,
\[
  b_4(C_b) = \left\lfloor A_b \right\rfloor, \qquad
  A_b := \frac{b^{\,b-3}(b+1)^2}{(b-2)^2(b^3+2)} \notin \mathbb{Z}.
\]
Consequently, with $\kappa(b) := A_b / b^{\,b-6} = \frac{b^3(b+1)^2}{(b-2)^2(b^3+2)}$,
\[
  \kappa(b) - b^{\,6-b} \;<\; \frac{b_4(C_b)}{b^{\,b-6}} \;<\; \kappa(b),
  \qquad
  \kappa(b) = 1 + \frac{6}{b} + \frac{21}{b^2} + \frac{58}{b^3} + O(b^{-4}),
\]
$\kappa$ is strictly decreasing on $[8,\infty)$, and for every $b \ge 8$
\[
  1 + \frac{6}{b} + \frac{21}{b^2} \;<\; \frac{b_4(C_b)}{b^{\,b-6}} \;\le\; 1 + \frac{6}{b} + \frac{31}{b^2},
\]
with equality on the right only at $b = 8$ ($b_4(C_8) = 143$). In particular
$b_4(C_b) \sim b^{\,b-6}$, i.e.\ the implied constant in $b_4(C_b) = \Theta(b^{b-6})$ tends to~$1$,
and $1 < b_4(C_b)/b^{b-6} \le \frac{143}{64}$ for all $b \ge 8$.
\end{theorem}

\begin{proof}
By the proof of Theorem~\ref{thm:pierce-cb}, for $b \ge 8$ we have $x_4 = Q_3\Delta_b$ with
$Q_3 = b(b-2)^2(b-1)^2$ and $b_4(C_b) = \lfloor 1/x_4 \rfloor$, so
$1/x_4 = b^{b-1}/(Q_3 D_b)$. A direct simplification gives
$b^{b-1}/(Q_3 D_b^{*}) = \frac{b^{b-1}(b^2-1)^2}{b^2(b-2)^2(b-1)^2(b^3+2)} = A_b$.
By Lemma~\ref{lem:cb-tail}, using $D_b, D_b^{*} > 1$ and $Q_3 \ge 1$,
\[
  0 < A_b - \frac{1}{x_4} = \frac{b^{b-1}(D_b - D_b^{*})}{Q_3 D_b D_b^{*}} < b^{\,b-1}\,b^{-2b(b-1)} = b^{-(2b^2 - 3b + 1)}.
\]
\emph{Non-integrality.} Since $b^3 + 2 \equiv 1 \pmod{b+1}$, $\gcd(b^3+2, b+1) = 1$. Any common
prime divisor of $b^3+2$ and $b$ divides $2$; if $b$ is even then $b^3 + 2 \equiv 2 \pmod 8$, so
$4 \nmid b^3+2$. Hence $\gcd\bigl(b^3+2,\, b^{b-3}(b+1)^2\bigr) \le 2 < b^3+2$, so $b^3+2$, and
a fortiori $N_b := (b-2)^2(b^3+2)$, does not divide $b^{b-3}(b+1)^2$; thus $A_b \notin \mathbb{Z}$ and
its fractional part is at least $1/N_b$. As $N_b = b^5 - 4b^4 + 4b^3 + 2b^2 - 8b + 8 < b^5$ and
$2b^2 - 3b + 1 > 5$ for $b \ge 3$, we get $A_b - 1/x_4 < b^{-5} < 1/N_b \le A_b - \lfloor A_b \rfloor$,
whence $\lfloor A_b \rfloor < 1/x_4 < A_b$ and $b_4(C_b) = \lfloor A_b \rfloor$.

\emph{Ratio bounds.} From $A_b - 1 < b_4(C_b) < A_b$, dividing by $b^{b-6}$ gives
$\kappa(b) - b^{6-b} < b_4/b^{b-6} < \kappa(b)$. Over the common denominator $b^2(b-2)^2(b^3+2)$,
\[
  \kappa(b) - 1 - \tfrac{6}{b} - \tfrac{21}{b^2} = \frac{2(29b^4 - 44b^3 - b^2 + 60b - 84)}{b^2(b-2)^2(b^3+2)},
  \qquad
  \kappa(b) - 1 - \tfrac{6}{b} - \tfrac{31}{b^2} = \frac{-2(5b^5 - 49b^4 + 64b^3 + 11b^2 - 100b + 124)}{b^2(b-2)^2(b^3+2)}.
\]
For $b \ge 8$, $44b^3 + b^2 < 6b^4$ and $60b > 84$, so the first numerator exceeds $46b^4$, while
the denominator is $< b^4 \cdot b^3(1 + 2/b^3) < 1.004\,b^7$; thus
$\kappa(b) - 1 - 6/b - 21/b^2 > 45 b^{-3} > b^{6-b}$ (as $b^{b-9} \ge 1/8 > 1/45$), proving the lower bound.
For $b \ge 9$, $5b^2 - 49b + 64 > 0$ (its roots are $< 8.3$) and $11b^2 - 100b + 124 > 0$ (roots $< 7.7$),
so the second numerator is negative and $b_4/b^{b-6} < \kappa(b) < 1 + 6/b + 31/b^2$; at $b = 8$,
$b_4(C_8) = 143 = 64(1 + \frac68 + \frac{31}{64})$. Finally
$\kappa'(b) = \frac{-6b^2(b+1)(b^4 - b^2 + 3b + 2)}{(b-2)^3(b^3+2)^2} < 0$ for $b > 2$, and the
expansion of $\kappa$ follows from $(1+\frac1b)^2(1-\frac2b)^{-2}(1+\frac{2}{b^3})^{-1}$.
\end{proof}

\begin{corollary}[Sharp third Pierce approximation exponent]\label{cor:cb-eta3}
For every $b \ge 8$, $\eta_3(C_b) := 1 + \frac{\ln b_4(C_b)}{\ln(b_1 b_2 b_3)}$ satisfies
\[
  \frac{b-1}{5} \;<\; \eta_3(C_b) \;<\; \frac{b-1}{5} + \frac{1}{\ln b}.
\]
\end{corollary}

\begin{proof}
Write $P := b_4 Q_3$, so $\eta_3 = \ln P / \ln Q_3$, and $Q_3 = b^5\theta$ with
$\theta := (1 - \frac2b)^2(1 - \frac1b)^2 \in (0,1)$. By Theorem~\ref{thm:cb-b4-exact},
$P < A_b Q_3 = b^{b-1}/D_b^{*} < b^{b-1}$ and
$P > A_b Q_3 - Q_3 \ge b^{b-1}\bigl(1/D_8^{*} - b^{6-b}\bigr) > \frac{9}{10} b^{b-1}$, because
$D_b^{*}$ is decreasing with $D_8^{*} = 1 + \frac{143}{3969} < 1.04$ and $Q_3 < b^5$.
\emph{Lower bound:} $\eta_3 > \frac{b-1}{5}$ iff $P^5 > Q_3^{\,b-1} = b^{5(b-1)}\theta^{\,b-1}$; since
$\theta \le e^{-6/b}$, $\theta^{b-1} \le e^{-6(b-1)/b} \le e^{-21/4} < (9/10)^5$.
\emph{Upper bound:} since $\ln P < (b-1)\ln b$ and
$\bigl(\frac{b-1}{5} + \frac{1}{\ln b}\bigr)\ln Q_3 = (b-1)\ln b + 5 + \bigl(\frac{b-1}{5} + \frac{1}{\ln b}\bigr)\ln\theta$,
it suffices that $\bigl(\frac{b-1}{5} + \frac{1}{\ln b}\bigr)|\ln\theta| < 5$. Using
$-\ln(1-x) \le \frac{x}{1-x}$, $|\ln\theta| \le \frac{4}{b-2} + \frac{2}{b-1}$, so for $b \ge 8$ the
left side is at most $\frac{4(b-1)}{5(b-2)} + \frac25 + \frac{1}{\ln 8}\bigl(\frac46 + \frac27\bigr) < 1.34 + 0.46 < 5$.
\end{proof}

\begin{corollary}[First Engel term after the constant run of $C_b$]\label{cor:cb-engel-exit}
For every integer $b \ge 5$,
\[
  a_{b-1}(C_b) = \left\lfloor \frac{4b^2 + 2b + 7}{8} \right\rfloor = \frac{b^2}{2} + \frac{b}{4} + O(1).
\]
\end{corollary}

\begin{proof}
In the proof of Theorem~\ref{thm:engel-general} with $m = 2$, $a_1 = a_2 = b-1$, $R = b-3$ and
$\delta = \Delta_b$ (Theorem~\ref{thm:engel-cb}), the remainder after the run is
$x_{b-1} = \frac{1}{b-1} - b^{b-3}(b-1)\Delta_b = \frac{1}{b-1}\bigl(1 - \frac{(b-1)^2}{b^2}D_b\bigr) > 0$,
and $a_{b-1} = \lceil 1/x_{b-1} \rceil$. Replacing $D_b$ by $D_b^{*}$ gives
$\frac{(b-1)^2}{b^2}D_b^{*} = \frac{b^3+2}{b(b+1)^2}$, hence
\[
  x^{*} := \frac{2b^2 + b - 2}{b(b-1)(b+1)^2},\qquad
  E_b := \frac{1}{x^{*}} = \frac{4b^2 + 2b - 1}{8} - \varepsilon_b,\quad
  \varepsilon_b := \frac{3b+2}{8(2b^2 + b - 2)} \in \bigl(0, \tfrac18\bigr).
\]
By Lemma~\ref{lem:cb-tail}, $0 < x^{*} - x_{b-1} = \frac{(b-1)(D_b - D_b^{*})}{b^2} < b^{-2b(b-1)}$;
as $x^{*} > b^{-2}$ this gives $x_{b-1} > x^{*}/2$ and
$0 < \frac{1}{x_{b-1}} - E_b < \frac{2(x^{*} - x_{b-1})}{(x^{*})^2} < 2b^{4 - 2b(b-1)} < \frac18$.
Since $4b^2 + 2b - 1$ is odd, $F := \frac{4b^2+2b-1}{8}$ has fractional part in
$\{\frac18, \frac38, \frac58, \frac78\}$, so $\lfloor F \rfloor < E_b < 1/x_{b-1} < E_b + \frac18 < \lfloor F \rfloor + 1$.
Therefore $a_{b-1} = \lfloor F \rfloor + 1 = \lfloor (4b^2 + 2b + 7)/8 \rfloor$.
\end{proof}
```

(Las tres pruebas dependen solo de la Lemma nueva y de pasos ya probados en el paper: $x_4=Q_3\Delta_b$
de la prueba de `thm:pierce-cb` y la fórmula de $x_{m+R}$ de `thm:engel-general`.)

## 4. Grado de confianza

- Lema, Teorema (fórmula cerrada y cotas), Corolarios: **alta** — prueba elemental completa,
  cada desigualdad polinómica comprobada con sympy (`poly.py`, `mono.py`), y fórmulas verificadas
  sin discrepancias contra el oráculo exacto Fraction b=8..300 (Engel b=5..300) y contra `ceexp`
  certificado b=8..80. Monotonía estricta de $b_4/b^{b-6}$: probada para $\kappa$; para la razón
  misma se sigue de $\kappa(b)-\kappa(b+1)\ge 6/(b+1)^2>b^{6-b}$ (la cota $|\kappa'(t)|\ge 6/t^2$ se
  reduce a un polinomio con todos los coeficientes positivos tras $t\mapsto t+8$) — esbozo, verificado
  exactamente b=8..200.
- Asintótica fina $\eta_3=(b-1)/5+\frac{6}{25\ln b}+O(\frac{1}{b\ln b})$: derivada a mano, solo
  comprobada numéricamente (float, diagnóstico; $(\eta_3-(b-1)/5)\ln b$ = 0.2483, 0.2430, …, 0.2403 en
  b=8,16,…,80). NO certificada; no incluida como teorema.

## 5. HALLAZGOS (errores/incoherencias en P1)

1. **Tabla l. 205:** "$[b-2, b(b-2), (b-1)^2]$ for $b\ge 8$ (fails at $b=3,5,7$)" es incompleta:
   también falla en $b=4$ ($[2,6,8,\dots]$, $b_2=6\ne 8$) y $b=6$ ($[4,24,37,\dots]$, $b_3=37\ne25$).
   Debe decir "fails for every $3\le b\le 7$".
2. **"$b_4=\Theta(b^{b-6})$"** (abstract l. 51, l. 993, tabla l. 1187) es correcto pero débil: la
   constante es asintóticamente 1 y hay forma cerrada exacta $b_4=\lfloor A_b\rfloor$. La lectura de la
   auditoría ("$\approx b^{0.2}$", "$\log_b b_4\approx b-5.8$") es un efecto de $b$ pequeño, no una
   discrepancia exponencial.
3. **$\eta_3=b/5+O(1)$** (l. 494, 564): correcto pero mejorable a $(b-1)/5<\eta_3<(b-1)/5+1/\ln b$.
   Además la prueba del paper sólo dice "yielding the stated asymptotic" sin derivarlo.
4. **Thm `thm:engel-cb`:** "$a_{b-1}\ge b+1$" es muy lejano de lo verdadero ($a_{b-1}\sim b^2/2$);
   la forma exacta del Cor. anterior es un refuerzo natural.
5. Menor: en l. 993 "$\Delta_b<2b^{-(b-1)}$" es correcto pero ya hay la cota más fina (eq. delta-simple).
6. Entorno: gmpy2 no instalado, así que la "paridad dual-backend" de `ceexp` aquí es trivial.

## 6. IDEAS para investigaciones futuras

- **$b_5(C_b)$ y siguientes:** con $D_b=D_b^*+\rho_b$ y $\rho_b=b^{-2b(b-1)}(V_b-\sigma_b)$ conocido
  exactamente hasta $b^{-3b(b^2-...)}$, $x_5=1-b_4x_4$ depende de $\mathrm{frac}(A_b)$; parece factible
  una fórmula $b_5=\lfloor\cdot\rfloor$ en términos de $b^{b-3}(b+1)^2 \bmod (b-2)^2(b^3+2)$ (los datos
  $b_5$: 326, 2167, 36782, … están en `exp1.py`). Esto daría la distribución de $b_5/b_4$.
- **Engel completo tras la racha:** el mismo truco ($D^*$ racional exacto + error doblemente
  exponencial) debería dar $a_b, a_{b+1},\dots$ en forma cerrada hasta que el error $b^{-2b(b-1)}$ se
  amplifique; posible "segunda racha" (Thm `thm:engel-general` aplicado a $x^*$).
- **Principio general:** para cualquier concatenación de una sucesión polinómica $u_n$, la cola del
  bloque de $d$ dígitos es una función racional exacta en $b$ (serie geométrica derivada), con error
  $b^{-\Theta(d\,b^{d})}$; esto convierte todos los "$\Theta$" de la familia polinómica en fórmulas
  $\lfloor$racional$\rfloor$. Aplicable a $u_n=n^2$, $n^k$ (concatenaciones de cuadrados).
- Comparar el fenómeno "fracción $\{A_b\}$ acotada inferiormente por $1/N_b$" con la equidistribución
  de $\{A_b\}$ en $b$ (mod $(b-2)^2(b^3+2)$), empírico [emp].
