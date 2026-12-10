# Hoja de Ruta: Aplicaciones Reales e Interdisciplinarias de `ceexp`

> **Estado:** Planificado para ejecución post-JOSS (`ceexp v1.7.0` / `1.8.0.dev0`).  
> **Estado de la base teórica:** Fase 0 teórica **completada** en la serie de 14 manuscritos (`P1–P14` + `P5/JOSS`; índice canónico en [`../papers/INDEX.yaml`](../papers/INDEX.yaml)).  
> **Documento complementario:** Véase [`docs/applications.md`](applications.md) para el inventario vigente de aplicaciones demostradas, posibles y descartadas del Paper 1.

---

## 1. Principio rector: qué hace transferible a `ceexp`

La fortaleza más transferible de la teoría desarrollada en `ceexp` y los **Papers 1–14** no es la generación de números «aleatorios», sino la capacidad de **construir casos límite arbitrariamente difíciles con respuesta matemática certificada**:

- Sabemos **exactamente** cuándo una perturbación diminuta conserva un prefijo, cuándo altera un denominador concreto y cuándo dispara una racha larga o un umbral de congruencia (teoremas de perturbación de Paper 1, dicotomía formal en $\mathbb{Q}((t))$ y perturbaciones de Lüroth en Paper 2, trampas doblemente exponenciales en Paper 3, umbrales por clase de congruencia como $b \equiv 1 \pmod 4$ en Paper 10, e identidades algebraicas de Källén–Cassini en Papers 6–7).
- Esto convierte a `ceexp` en un **generador de verdad de referencia (*ground truth*)** para evaluar dónde falla una implementación numérica o un modelo de razonamiento algorítmico.

---

## 2. Fase 0 (Completada en Papers 1–14) — Cierre del puente teórico

El bloque teórico que conecta el árbol simbólico en $\mathbb{Q}((t))$, las frecuencias límite y la aritmética modular exacta quedó formalizado y verificado en los manuscritos `P1–P14` (todos indexados en [`../papers/INDEX.yaml`](../papers/INDEX.yaml)):

| Área | Resultado cerrado en P1–P14 | Referencia verificable |
| :--- | :--- | :--- |
| **Aritmética y umbrales** | Clasificación de repeticiones $a_k = a_{k+1}$ y umbrales por clase de congruencia (completando la observación inicial $b \ge 222$ del Paper 1 hasta los umbrales cerrados por módulo en P2 y las cascadas $b \equiv 1, 2 \pmod 4$ en P10). | [`paper2/`](../paper2/luroth-mbonacci-concatenations.tex) · [`papers/almost-prime-expansions-and-lcm-extinction/`](../papers/almost-prime-expansions-and-lcm-extinction/verify_almost_primes.py) |
| **Álgebra simbólica** | Árboles formales en $\mathbb{Q}((t))$ (`ceexp.laurent`) para Pierce, Engel y Lüroth, trampas doblemente exponenciales $T_L^3$ y dualidad $t \mapsto it$. | [`paper3/verify_paper3.py`](../paper3/verify_paper3.py) |
| **Probabilidad y estadística** | Leyes de Jager–de Vroedt con auditoría $\chi^2$/Bonferroni/Holm en P2, hiperuniformidad y estrellas $d$-ésimas en P9, y observables $Z(N)$ en P13. | [`papers/sigmadelta-hyperuniformity-droot-stars/verify_paper9.py`](../papers/sigmadelta-hyperuniformity-droot-stars/verify_paper9.py) · [`papers/prime-gap-root-carry-locking/verify_root_carry_locking.py`](../papers/prime-gap-root-carry-locking/verify_root_carry_locking.py) |
| **Operadores modulares y geometría** | Operadores inversos/fraccionarios/vectoriales (P4, P7), anti-sucesiones de Möbius–Teichmüller (P8), invariancia $p$-ádica y $\mathrm{GL}_2$ (P12), y politopos de corte / integrales de Borwein (P14). | [`paper7/verify_paper7.py`](../paper7/verify_paper7.py) · [`papers/polytope-volumes-borwein-integrals-and-polygon-locking/verify_geom_borwein.py`](../papers/polytope-volumes-borwein-integrals-and-polygon-locking/verify_geom_borwein.py) |

**Pendiente menor de archivo (fuera de código):** envío progresivo a la OEIS de las nuevas sucesiones certificadas (rachas $R = b - 3$, periodos $m$-bonacci, anti-sucesiones $g_2(n)$ y umbrales $B_j$).

---

## 3. Primer hito aplicado: Experimento Bandera Único (Ingeniería Numérica + ML)

> **Ventana objetivo:** Q1 2027 (inmediatamente tras el envío y validación de `P5 / JOSS`).  
> **Artefacto objetivo:** un único script reproducible en `experiments/flagship_boundary_benchmark.py` con salida JSON y verificación SHA-256 usando `ceexp` (`ExactInterval`, `certify_rational_interval`, `fibonacci_triple_residual`).

Este experimento único combina **Ingeniería Numérica** y **Aprendizaje Automático** sobre un mismo banco de **300 instancias certificadas** cercanas a fronteras discretas, separando dos fenómenos que suelen confundirse: **perder información por redondeo** vs. **tener información exacta pero aplicar mal la regla**.

### Diseño experimental y criterios medibles de éxito
1. **Banco fijo de 300 instancias certificadas (`seed = 20261209`):**
   - **100 intervalos frontera de expansiones (P1/P2/P10):** ternas *justo dentro*, *en la frontera* y *justo fuera* de umbrales certificados (p. ej. transición $b = 216 \mapsto 222$ en $\mathrm{CE}_b$ y $b \equiv 1 \pmod 4$ alrededor de $B^* = 544{,}477$ en $\mathrm{SE}_b$).
   - **100 tríos de decaimiento Källén–Cassini (P6/P7):** $M^2 = F_{n+4}$, $m_1^2 = F_n$, $m_2^2 = F_{n+2}$ para $1 \le n \le 100$ normalizados a $M = 1$, con signo exacto conocido $4(-1)^n$.
   - **100 intervalos de resonancia / metrología (P5 / §7.3):** intervalos racionales de remuestreo ($44{,}1 \to 48\,\text{kHz}$), constantes CODATA 2022 y pares orbitales tipo Kepler-223 bajo presupuestos variables de denominador $Q$.
2. **Rama A — Ingeniería Numérica (líneas base: `float64`, `Decimal(64)`, `Decimal(128)` vs. `ceexp`):**
   - **Métricas:** tasa de divergencia silenciosa (índice del primer término o signo erróneo), tasa de falsos positivos/negativos en la frontera y tiempo total de ejecución.
   - **Criterio de éxito A:** `ceexp` alcanza **100% de concordancia (300/300)** con el oráculo exacto en tiempo total $< 60\,\text{s}$ en un solo núcleo, detectando el 100% de los colapsos silenciosos de `float64` (como los 81 signos opuestos / 163 ceros falsos de §7.1) sin emitir falsas divergencias.
3. **Rama B — Aprendizaje Automático (Razonamiento Algorítmico sobre `Fraction` exacto vs. `float64`):**
   - **Métricas:** exactitud de prefijo y clasificación de frontera en partición fuera de distribución (*OOD*, reservando clases de congruencia no vistas en entrenamiento).
   - **Criterio de éxito B:** cuantificar de forma reproducible una brecha medible ($\ge 15$ puntos porcentuales en exactitud OOD o calibración de incertidumbre) entre entradas exactas `Fraction` y entradas redondeadas en `float64`, o documentar explícitamente la hipótesis como **descartada** si la brecha no supera el umbral de significancia.

---

## 4. Hoja de ruta por áreas aplicadas (por orden de prioridad)

### Prioridad 1 — Ingeniería Numérica
- **Problema:** Detectar cuándo el redondeo en punto flotante o precisión fija altera una **decisión discreta** (dos valores en lados opuestos de una frontera colapsan al mismo número en máquina, aunque sus denominadores siguientes diverjan).
- **Criterio de valor:** Cuantificar la relación coste–exactitud entre doble precisión, precisión fija y precisión adaptativa certificada usando `ceexp` como oráculo exacto.
- **Referencia metodológica:** [Carson & Higham (2018), *SIAM J. Sci. Comput.*](https://epubs.siam.org/doi/abs/10.1137/17M1140819).

### Prioridad 2 — Aprendizaje Automático (*Algorithmic Reasoning*)
- **Problema:** Construir un banco de pruebas reproducible de razonamiento matemático sobre expansiones de series y fronteras algebraicas.
- **Criterio de valor:** Medir si los modelos aprenden la regla estructural subyacente (árbol de congruencias y umbrales) o simplemente memorizan residuos de entrenamiento.
- **Referencia metodológica:** [Veličković et al. (2022), *CLRS Algorithmic Reasoning Benchmark*, ICML](https://proceedings.mlr.press/v162/velickovic22a/velickovic22a.pdf).

### Prioridad 3 — Física (Osciladores acoplados y sincronización)
- **Problema:** Ante una medición experimental con incertidumbre (un intervalo alrededor de una razón racional como $2/3$), determinar qué rasgos de la expansión son **invariantes en todo el intervalo** y cuáles dependen de dígitos no resueltos por el instrumento.
- **Criterio de valor:** Aplicar el análisis de estabilidad por intervalos a datos de sincronización fraccionaria y contrastarlo con fracciones continuas y observables físicos como el bloqueo de fase.
- **Referencia experimental:** [Sincronización fraccionaria en sistemas optomecánicos, *Nature Communications* (2021)](https://www.nature.com/articles/s41467-021-25884-x).

### Prioridad 4 — Computación Cuántica (Post-procesamiento de estimación de fase)
- **Problema:** En algoritmos de búsqueda de órdenes (tipo Shor), la estimación de fase produce una aproximación con incertidumbre acotada de un racional $s/r$; determinar cuándo esa incertidumbre permite distinguir candidatos racionales con garantía formal.
- **Criterio de valor:** Simular fases de orden conocido variando los bits de precisión y comparar la reconstrucción estándar por fracciones continuas frente a certificados de intervalo en tasa de aciertos, casos inconclusos y falsos candidatos.
- **Referencia práctica:** [Ejemplo documentado de búsqueda de órdenes (CUDA-Q)](https://nvidia.github.io/cuda-quantum/latest/applications/python/shors.html).

### Prioridad 5 — Economía Computacional *(exploratoria)*
- **Problema:** Auditar simulaciones económicas con políticas sensibles a umbrales discretos para distinguir cambios reales del modelo frente a artefactos de redondeo numérico.
- **Criterio de valor:** Seleccionar primero un modelo económico concreto que exhiba inestabilidad de umbral y comparar la certificación de `ceexp` frente a aritmética de intervalos convencional; solo avanzar si aporta una ventaja medible.
- **Referencia metodológica:** [Taylor & Uhlig / *Accuracy in Simulations*, *Review of Economic Studies* (1994)](https://academic.oup.com/restud/article-abstract/61/1/3/1547058).

---

## 5. Disciplina de validación

Cada línea aplicada seguirá la misma regla de honestidad científica establecida en [`docs/applications.md`](applications.md):
1. Ninguna aplicación se promueve a «demostrada» sin un **experimento reproducible** bajo `experiments/` y métricas comparativas frente a la línea base estándar del dominio.
2. Si una hipótesis aplicada no muestra ventaja medible (en exactitud, coste o capacidad diagnóstica), se documenta explícitamente como **descartada** con sus datos.

---

## 6. Agenda exploratoria y extensiones futuras (estado post-P14)

> **Estado:** La línea de operadores modulares $\mathcal{N}_b$ fue desarrollada en los **Papers 4, 7, 8 y 12** (`ceexp v1.7.0` / `1.8.0.dev0`); permanecen abiertas las campañas sistemáticas de la sección 6.B sobre nuevas constantes clásicas.

### A. Línea de operadores $\mathcal{N}_b$ (ya formalizada en P4, P7, P8 y P12)
- Los resultados exploratorios iniciales ($b^n \bmod n$, Jacobsthal, mapa de Bernoulli puntuado en $\mathrm{lcm}(1\dots n)$) quedaron formalizados y verificados en [`paper4/`](../paper4/residues-resonances-extinction.tex), [`paper7/`](../paper7/modular-residue-operators.tex), [`papers/mobius-teichmuller-anti-sequences/`](../papers/mobius-teichmuller-anti-sequences/mobius-teichmuller-anti-sequences.tex) y [`papers/prime-power-residue-conservation/`](../papers/prime-power-residue-conservation/prime-power-residue-conservation.tex). Queda como línea futura el análogo continuo $\mathcal{R}(f)$.

### B. Experimentos sistemáticos con `ceexp` sobre nuevas familias de constantes
1. **Número áureo $\varphi = \frac{1+\sqrt{5}}{2}$ (y $\varphi - 1 = 1/\varphi$):**
   - Comparar su fracción continua minimal $[1; 1, 1, \dots]$ frente a sus expansiones certificadas de **Engel, Pierce, Lüroth**, la serie por bloques y sus residuos.
2. **Familias de raíces cuadradas ($\sqrt{2}, \sqrt{3}, \dots, \sqrt{n}$):**
   - Estudiar patrones en las expansiones certificadas (Engel, Pierce, Lüroth), residuos y comparaciones al adjuntar o combinar $\sqrt{2}$ con $\sqrt{3}$ y constantes de concatenación.
3. **Raíces cúbicas, $n$-ésimas ($\sqrt[3]{k}, \sqrt[n]{k}$) y raíces impares de números negativos ($\sqrt[2m+1]{-k}$):**
   - Evaluar el comportamiento de las expansiones (incluyendo la simetría de signo para $-x$ en Pierce/Engel/Lüroth y el modo `signed` de la serie por bloques).
4. **Logaritmos en base $n$ ($\log_n(k)$, $\ln 2$, etc.):**
   - Certificar sus expansiones con `ceexp` y contrastar su comportamiento estadístico/estructural frente a constantes algebraicas ($\sqrt{k}, \varphi$) y constantes de concatenación ($C_b, \mathrm{CE}_b$).

---

## 7. Nuevas líneas aplicadas derivadas de los Papers 6 y 7 (Corte 2026-12-05)

> **Estado:** Guardado en reserva (no se implementa código aplicado todavía; se activa cuando concluya el ciclo teórico de papers o al abrir la fase aplicada).  
> **Cuaderno completo con derivaciones y código reproducible:** [`docs/auditorias/2026-12-05-agenda-investigacion-aplicada.md`](auditorias/2026-12-05-agenda-investigacion-aplicada.md).  
> **Principio transversal:** `ceexp` y los teoremas de los Papers 6–7 tienen máximo valor cuando una **cantidad continua determina una decisión discreta** (abrir/cerrar un canal físico, emitir un pulso digital, asignar una resonancia orbital o declarar una infracción económica), permitiendo construir casos límite con respuesta exacta conocida de antemano y diagnosticar exactamente *dónde* se pierde la información.

### 7.1 Prioridad #1 — Física computacional: umbrales de decaimiento de dos cuerpos (Källén–Cassini)
- **Conexión matemática (Paper 6 + Paper 7):**
  - En un decaimiento $M \to m_1 + m_2$, la decisión física depende del signo de $M - m_1 - m_2$ (véase [Particle Data Group, *Kinematics* (2025)](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf)).
  - Elegir $M^2 = F_{n+4}$, $m_1^2 = F_n$, $m_2^2 = F_{n+2}$ (Proposición `prop:fib-triple-relation`, Paper 6) reduce la función de Källén por identidad de Cassini a:
    $$\lambda(M^2, m_1^2, m_2^2) = (F_{n+4} - F_n - F_{n+2})^2 - 4 F_n F_{n+2} = 4(-1)^n.$$
    Para $n$ par el canal está abierto con momento exacto $p^* = 1/\sqrt{F_{n+4}}$; para $n$ impar está cerrado. Normalizando $M = 1$, el discriminante vale $\pm 4/F_{n+4}^2$ (acercamiento arbitrario al umbral a escala física fija, siempre estrictamente distinto de cero para $n$ finito).
  - **Generalización biparamétrica (Puente Paper 7):** con $U_{n+1} = C U_n - d U_{n-1}$, se obtiene $\lambda = 4 d^{n-1}$ ($C$ controla la asimetría de masas; $n$ controla la cercanía al umbral; $d = 1$ recupera $T^2 - CT + 1$ del Paper 7; verificado en 3.582 configuraciones).
- **Resultados del piloto en Python ($1 \le n \le 200$, masas cuadradas normalizadas):**

| Evaluación en `float` | Signo correcto vs. original | Ceros falsos | Signo opuesto | Discrepancias vs. bits recibidos |
| :--- | ---: | ---: | ---: | ---: |
| Discriminante polinómico | 119 | 0 | 81 | 0 |
| Resta directa de masas | 37 | 163 | 0 | 163 |

  - **Hallazgo diagnóstico clave (dos mecanismos distintos de fallo):** en los 81 casos de signo opuesto del discriminante, la pérdida ocurrió *al convertir la entrada a `float`* (subir precisión después no los corrige); en los 163 ceros de la resta directa, la pérdida ocurre *dentro del cálculo* respecto de los propios bits recibidos. `ceexp.fibonacci_triple_residual` certificó el signo original en 200/200 casos.
- **Experimento para demostrar impacto:** evaluar rutinas externas de producción como [`TGenPhaseSpace` de ROOT](https://root.cern/doc/v624/TGenPhaseSpace_8cxx_source.html) respetando sus tipos nativos, midiendo falsos cierres, falsas aperturas, error en momento y coste de corrección de precisión acotada.

### 7.2 Prioridad #2 — Ingeniería electrónica: garantía de pulsos post-reinicio en acumuladores de 1.er orden
- **Conexión matemática (Paper 6, Modelo A):** el acumulador aditivo de acarreos coincide con un acumulador digital / modulador $\Sigma\Delta$ de primer orden ([Analog Devices, MT-023](https://www.analog.com/media/en/training-seminars/tutorials/mt-023.pdf)). Para entrada reducida $p/q$, la fase ideal visita $q$ puntos equiespaciados; fijar la fase de reinicio a mitad de camino entre dos puntos crea un margen mínimo de $1/(2q)$ incluso ante variaciones ciclo a ciclo dentro de la banda de tolerancia.
- **Piloto (entrada nominal $3/8$, tolerancia $\pm 10^{-5}$ de escala completa en cada ciclo):**

| Fase de reinicio | Ciclos iniciales garantizados | Primer ciclo de posible divergencia |
| :--- | ---: | ---: |
| $0$ | 7 | 8 |
| $1/16$ | 6.252 | 6.253 |

- **Uso operativo y siguiente paso:** autopruebas de hardware (*built-in self-test*) tras reinicio comparando el tren de bits con una referencia; validar en hardware con registro de fase programable (separando la secuencia digital certificada del análisis espectral/ruido).

### 7.3 Prioridad #3 — Astronomía: certificación racional de resonancias orbitales (Kepler-223)
- **Conexión matemática (`ceexp.certify_rational_interval` / denominadores acotados):** mide de forma reproducible cuánto depende la etiqueta racional de un par de períodos orbitales del límite de denominador permitido, usando datos públicos ([NASA Exoplanet Archive — Kepler-223](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-223); [Mills et al., *Nature* 2016](https://doi.org/10.1038/nature17445)).
- **Piloto sobre Kepler-223:**

| Par de planetas | Fracción certificada ($q \le 10$) | ¿Cociente exacto dentro del intervalo? | Primer límite $Q$ donde se pierde la garantía |
| :--- | :--- | :--- | ---: |
| `c/b` | $4/3$ | Sí | 1.072 |
| `d/c` | $3/2$ | No | 117 |
| `e/d` | $4/3$ | No | 299 |

- **Criterio de validación:** fijar de antemano las resonancias de interés, incorporar distribuciones conjuntas de parámetros orbitales y medir cuántos sistemas dinámicamente confirmados se recuperan bajo un presupuesto fijo de integraciones orbitales frente a la línea base (distancia a la razón central), incluyendo controles negativos.

### 7.4 Prioridad #4 — Economía: sensibilidad al redondeo en preferencia revelada
- **Conexión matemática:** cuantificar el radio crítico de perturbación por redondeo bajo el cual una infracción de preferencia revelada sigue siendo forzosa ([Varian, *J. Econometrics* 1985](https://doi.org/10.1016/0304-4076(85)90150-2)).
- **Piloto sintético (2 bienes, 2 compras, márgenes presupuestarios $0{,}01$):** con error por cantidad $< 1/600$ la infracción es forzosa; con error $0{,}002$ existen dos realizaciones admisibles de los mismos datos publicados con veredictos opuestos.
- **Condición para avanzar:** menor prioridad hasta contar con datos empíricos con precisión original recuperable y extender el certificador a restricciones acopladas multicompras comparando frente a optimización convencional.
