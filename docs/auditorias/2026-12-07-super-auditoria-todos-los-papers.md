# Super-Auditoría Completa del Ecosistema `copeland-erdos-expansions` (18 Manuscritos + Librería `ceexp`)

**Fecha:** 2026-12-07 · **Base `qa`:** `8389700` · **`main`:** sin modificar (esperando última auditoría)
**PRs abiertos contra `qa`:** `#168` (`ceexp` Fase 1 + `AGENTS.md` + `docs/terminology.md`), `#169` (Paper 8), `#170` (Paper 9)

---

## 1. Resumen Ejecutivo

Se inventariaron, compilaron (`latexmk -pdf -halt-on-error`) y auditaron **todos los 18 manuscritos** existentes en el repositorio (los 7 ya en `qa`, los 2 nuevos en PRs contra `qa`, los 5 sin numerar en ramas `paper/*` y los 4 borradores previos en `feat/paper*` / `feat/physics*`):

| Nivel de madurez | Cantidad | Manuscritos | Acción recomendada |
| :--- | :---: | :--- | :--- |
| **🟢 Tier 1 — Listos para lanzar** | **7** | **P1, P2, P3, P4, P5 (JOSS), P6, P7** (en `qa` `8389700`) | Esperar la última auditoría de `qa` y luego liberar `v1.6.0` en `main` / PyPI / Zenodo y subir a arXiv / JOSS. |
| **🟡 Tier 2A — En PRs contra `qa` (calidad alta, falta auditoría externa)** | **2** (+1 lib) | **P8 (PR #169)**, **P9 (PR #170)** + **Librería Fase 1 / `AGENTS.md` / Glosario (PR #168)** | Auditar externamente (0 *overfull*, 0 apodos, `bibcheck --online` PASS, verificadores $<3\text{s}$), mergear a `qa` y añadir P8–P9 a `.github/workflows/ci.yml`. |
| **🟡 Tier 2B — Sin numerar en ramas `paper/*` (técnicamente limpios, sin auditar)** | **5** | `almost-prime`, `multiplicative-fibonacci`, `prime-power-residue`, `prime-gap-root-carry`, `polytope-volumes-borwein` | Todos compilan con **0 Overfull, 0 Underfull, 0 apodos y verificador PASS**, pero necesitan revisión matemática externa y coordinación de citas cruzadas con P6–P9 antes de numerarlos (P10–P14) y llevarlos a `qa`. |
| **🔴 Tier 3 — Verdes / Obsolescencia / Solapados (ramas del 5 dic)** | **4** | `feat/paper8-fractional-matrix`, `feat/paper9-leonian-hierarchy`, `feat/paper10-order-space-geometry`, `feat/physics-paper1` | **NO subir a `qa` ni `main`.** Contienen 11–35 apodos coloquiales en LaTeX, solo 1–2 DOIs cada uno, solapan con P7/P8/P9/`C-PowCons`, y `verify_paper9.py` (antiguo) falla por `ImportError`. |

---

## 2. Tabla Maestra Auditada de los 18 Manuscritos

> **Convenciones:** `Ov` = Overfull, `Un` = Underfull, `Ref` = referencias indefinidas, `Nick` = menciones coloquiales (*Nicolian/Leonian/Nico-León*) dentro del `.tex` (política de `AGENTS.md`: debe ser `0`), `Verif` = ejecución real del script `verify_*.py`.

### 🟢 Grupo A — En `qa` (`8389700`) · Auditados y con Gate Automático en CI

| # | Archivo / Rama | Págs | Teor. | Ov / Ref | Bib (IDs) | Nick | Verif / CI | Estado |
| :-: | :--- | :-: | :-: | :-: | :-: | :-: | :--- | :--- |
| **P1** | `paper/expansions-copeland-erdos.tex` (`qa`) | 30 *(18 cuerpo)* | 29 | `0 / 0` | 18 (32) | `0` | 259+ tests + `numbers.tex` · **CI PASS** | 🟢 **Listo** (pendiente última auditoría) |
| **P2** | `paper2/luroth-mbonacci-concatenations.tex` (`qa`) | 21 | 18 | `0 / 0` | 10 (22) | `0` | `test_paper2_theorems.py` · **CI PASS** | 🟢 **Listo** (bloques $\chi^2$ + Holm cerrados) |
| **P3** | `paper3/luroth-traps-laurent-duality.tex` (`qa`) | 29 | 21 | `0 / 0` | 10 (16) | `0` | `verify_paper3.py` (195 $T_n\to T_2$) · **CI PASS** | 🟢 **Listo** (Shallit + Adler–Rivlin citados) |
| **P4** | `paper4/residues-resonances-extinction.tex` (`qa`) | 16 | 13 | `0 / 0` | 9 (16) | `0` | `verify_paper4.py` · **CI PASS** | 🟢 **Listo** (`rem:comp-gap` + Guy 2004) |
| **P5** | `paper/paper.md` (JOSS, `qa`) | ~742 pal. cuerpo | — | `<1000` pal. | `paper.bib` | `0` | `reproduce_joss_table.py` + OEIS · **CI PASS** | 🟢 **Listo** *(requiere publicar `v1.6.0` en PyPI/Zenodo)* |
| **P6** | `paper6/prime-root-remainder-chains.tex` (`qa`) | 24 | 15 | `0 / 0` | 12 (16) | `0` | `verify_paper6.py` (`<40\text{s}$` stdlib) · **CI PASS** | 🟢 **Listo** ($C_0(k,r)$ efectivo) |
| **P7** | `paper7/modular-residue-operators.tex` (`qa`) | 19 | 16 | `0 / 0` | 14 (19) | `0` | `verify_paper7.py` (13 primos) · **CI PASS** | 🟢 **Listo** (`\Gal`, `\doi`, varianza exacta $-\frac{1-\rho}{6m}$) |

### 🟡 Grupo D — Nuevos Papers en PRs Abiertos contra `qa` (Fruto de `Exp22a/b`)

| # | Archivo / PR | Págs | Teor. | Ov / Ref | Bib (IDs) | Nick | Verif / CI | Estado |
| :-: | :--- | :-: | :-: | :-: | :-: | :-: | :--- | :--- |
| **P8** | `paper8/mobius-teichmuller-anti-sequences.tex` (**PR #169**) | 15 | 6+ | `0 / 0` | `bibcheck --online` PASS (87 total) | `0` | `verify_paper8.py` PASS (`1.83s`) · **10/10 CI** | 🟡 **Falta auditoría externa** (técnicamente impecable) |
| **P9** | `paper9/sigmadelta-hyperuniformity-droot-stars.tex` (**PR #170**) | 9 | 7 | `0 / 0` | `bibcheck --online` PASS (78 total) | `0` | `verify_paper9.py` PASS (`2.40s`) · **10/10 CI** | 🟡 **Falta auditoría externa** (incluye Korselt $d=560$) |

> **PR #168 (`feat/ceexp-terminology-and-phase1-core` — 10/10 CI verde):** añade `src/ceexp/intervals.py` (`ExactInterval` + `certify_constant`), `tests/test_intervals_and_constants.py` (`274/274` tests, `mypy --strict` limpio, `ruff` limpio), `AGENTS.md`, `docs/terminology.md`, `README.md` actualizado a `v1.6.0` (Papers 1–9) y `refs/self.bib` (`LP26h`, `LP26i`).

### 🟡 Grupo C — 5 Papers SIN Numerar en Ramas `paper/*` (Fuera de `qa`)

| Prop. # | Rama (`papers/<slug>/`) | Título abreviado | Págs | Teor. | Ov / Un / Ref | Bib (IDs) | Nick | Verificador | Estado y solapamiento |
| :-: | :--- | :--- | :-: | :-: | :-: | :-: | :-: | :--- | :--- |
| **P10?** | `paper/almost-prime-expansions-and-lcm-extinction` | $k$-Almost Prime Concatenations & Non-Monotonic LCM Extinction | 20 | 14 | `0 / 0 / 0` | 15 (26) | `0` | PASS (`1.96s`) | 🟡 **Falta auditoría externa.** Tema independiente y sólido. |
| **P11?** | `paper/multiplicative-fibonacci-concatenations` | Transcendence & Giant Partial Quotients of Multiplicative Fibonacci | 19 | 10 | `0 / 0 / 0` | 13 (24) | `0` | PASS (`0.80s`) | 🟡 **Falta auditoría externa.** Alto potencial de novedad (Ridout/Roth). |
| **P12?** | `paper/prime-power-residue-conservation` | Prime-Power Residue Invariance, Vandermonde & $\mathrm{GL}_2(\Z/p^2\Z)$ | 18 | 16 | `0 / 0 / 0` | 14 (24) | `0` | PASS (`1.76s`) | 🟡 **Falta auditoría + coordinar con P8.** Comparte el lema LTE $b^{p^{kr}} \equiv b^{p^r} \pmod{p^{r+1}}$ con P8, pero aporta Vandermonde y matrices $\mathrm{GL}_2$. |
| **P13?** | `paper/prime-gap-root-carry-locking` | Prime-Gap Root Carry-Locking & Powerful/Achilles Freezing | 18 | 10 | `0 / 0 / 0` | 14 (26) | `0` | PASS (`2.85s`) | 🟡 **Falta auditoría + cruzar citas con P6/P9.** Extiende P6 a huecos de primos y números poderosos/Aquiles. |
| **P14?** | `paper/polytope-volumes-borwein-integrals-and-polygon-locking` | $\F_2$ Polytope Volumes, Arithmetic Borwein Integrals & Polygon Locking | 12 | 6 | `0 / 0 / 0` | 9 (14) | `0` | PASS (`0.46s`) | 🟡 **Falta auditoría + cruzar citas con P7/P9.** Complementa P9 (estrellas $C_{2(d+1)}$) con volúmenes de politopos y Borwein. |

### 🔴 Grupo B — 4 Ramas Antiguas Numeradas (5 dic, Fuera de `qa`) — VERDES / OBSOLETAS

| Rama | Título abreviado | Págs | Teor. | Ov / Un | Bib (IDs) | Nick | Verificador | Diagnóstico |
| :--- | :--- | :-: | :-: | :-: | :-: | :-: | :--- | :--- |
| `feat/paper8-fractional-matrix-nicolian` | Fractional, Bivariate & Matrix Nicolian Operators | 15 | 7 | `0 / 1` | 10 (**1 ID**) | **34** | PASS (`2.30s`) | 🔴 **ABSORBIDO / ARCHIVAR:** su parte fraccionaria ya está probada con rigor en **P7** y su parte $\mathrm{GL}_2$ fue superada por `prime-power-residue-conservation`. |
| `feat/paper9-leonian-hierarchy` | The Leonian Hierarchy vs. NIST SP 800-22 | 16 | 7 | `0 / 3` | 20 (**2 IDs**) | **35** | **FAIL** (`ImportError`) | 🔴 **VERDE / REESCRIBIR:** importa alias eliminado `nicolian`, sin DOIs, 35 apodos en LaTeX. Si se retoma, reescribir limpio sobre `ceexp` `v1.6+`. |
| `feat/paper10-order-space-geometry` | Order-Space Geometry of Fractional & Arithmetic Derivatives | 13 | 8 | `0 / 0` | 8 (**1 ID**) | **35** | PASS (`2.05s`) | 🔴 **VERDE:** exploratorio; faltan DOIs verificados, limpieza de 35 apodos y pruebas analíticas estrictas de derivadas fraccionarias. |
| `feat/physics-paper1-nicolian-physics` | Kinematic Thresholds, Carry Dynamics & Prime Ising | 7 | 5 | `0 / 3` | 5 (**1 ID**) | **11** | PASS (`4.84s`) | 🔴 **VERDE / PARCIALMENTE ABSORBIDO:** su núcleo riguroso de ruido Sigma–Delta / hiperuniformidad ya está formalizado en el nuevo **Paper 9 (PR #170)**. |

*(Nota: la rama `exp/leonian-complexity-lab` solo contiene 4 scripts experimentales Python sin manuscrito `.tex`.)*

---

## 3. Plan Escalonado Sugerido (de `qa` $\to$ `main`, sin prisa y con auditoría)

1. **Ronda de Auditoría Final sobre `qa` + PRs `#168, #169, #170` (AHORA):**
   - Realizar la última auditoría externa sobre `qa` (`8389700`: P1–P7) y sobre los 3 PRs abiertos (`#168`, `#169`, `#170`).
2. **Ola 1 hacia `main` — Liberación `ceexp v1.6.0` (Python + Papers 1–7 + JOSS):**
   - Subir `qa` (`8389700`, P1–P7 + CI con puerta `Overfull`) a `main`, etiquetar **`v1.6.0`**, publicar automáticamente en **PyPI** y **Zenodo**, y dejar **JOSS (`paper/paper.md`)** y **Papers 1–4, 6, 7** listos para envío.
3. **Ola 2 hacia `qa` $\to$ `main` — `ceexp v2.0.0-alpha` (Fase 1) + Papers 8–9:**
   - Tras aprobar la auditoría de `#168`, `#169`, `#170`, mergearlos en `qa` y añadir `paper8/` y `paper9/` a `.github/workflows/ci.yml` (`compile-papers`, `verify-research`, `ruff`).
   - Continuar **Fase 1 de `ceexp`** (`docs/ROADMAP.md`): binary splitting rápido, certificación de algebraicos por polinomio mínimo y expansión de `ExactInterval`.
4. **Ola 3 (Opcional, bajo demanda) — Promoción de los 5 papers sin numerar (Grupo C: P10–P14):**
   - Promover de uno en uno (`almost-prime` $\to$ `multiplicative-fibonacci` $\to$ `prime-power-residue` coordinado con P8 $\to$ `prime-gap-root-carry` $\to$ `polytope-volumes-borwein`), pasándolos por `bibcheck --online`, auditoría externa y CI antes de asignar número definitivo.
   - Archivar las 4 ramas obsoletas/verdes del Grupo B (`feat/paper8-fractional`, `feat/paper9-leonian`, `feat/paper10-order-space`, `feat/physics-paper1`).
