# Paper 2 (Draft v0.1)

`luroth-mbonacci-concatenations.tex` is the source of the second technical paper, building on Paper 1
(`../paper/expansions-copeland-erdos.pdf`, `doi:10.5281/zenodo.24693622`) and `ceexp v1.1.1`.

It establishes:
1. The **General Lüroth Left/Right Perturbation Theorem** (finite rationals, fixed points, and periodic $q$-cycles) and its application to base-$b$ Champernowne constants $C_b$ vs. Copeland–Erdős constants $\mathrm{CE}_b$.
2. The **Complete $m$-bonacci Pierce Remainder-Chain Theorem** for all $m \ge 3$ and all $b \ge m$ (resolving the numerical observation left open in Paper 1).
3. **Deep Pierce Laurent-series formulas for $\mathrm{CE}_b$** in bases $6 \mid b$ ($b_5$, $b_6$ mod $18$) and odd bases ($b \equiv 1, 3, 5 \pmod 6$).

Build (pdfLaTeX):

```bash
cd paper2 && pdflatex luroth-mbonacci-concatenations.tex && pdflatex luroth-mbonacci-concatenations.tex
```
