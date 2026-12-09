# Auditoría P8–P14 — versión 7 (qa tras el merge)

**Fecha:** 2026-12-09.

**Alcance.** Los 7 PRs de la v6 ya están fusionados en qa. Esta ronda audita qa en `074374c` tal como queda tras el merge. Con `git fetch` comprobé, justo antes de cerrar este informe, que qa sigue en `074374c`.

| Paper | Head v6 → rama fusionada | Commits nuevos | Diff | Merge en qa |
|---|---|---|---|---|
| P8 | `6e41f41` → `e2b165d` | 1 | 4 archivos, +1276/−472 | `64ad380` |
| P9 | `fa83c45` → `05d3a88` | 1 | 4 archivos, +424/−44 | `f0ee4c6` |
| P10 | `d8e047f` → `a293a69` | 1 | 3 archivos, +130/−53 | `9565c4d` |
| P11 | `7cd2553` → `638ed0c` | 1 | 4 archivos, +81/−36 | `39f462d` |
| P12 | `2e88963` → `3b8cfd0` | 1 | 5 archivos, +301/−89 | `78257a4` |
| P13 | `99975c5` → `17baedc` | 1 | 2 archivos, +23/−20 | `379421c` |
| P14 | `1fd542f` → `e35ad48` | 1 | 4 archivos, +131/−43 | `657d2f4` |

Entran además dos commits que no son de los papers:
- **`546a8b4`** (core y CI): `zeta_interval` compartido en `src/ceexp/zeta.py`, bibcheck recursivo sobre `papers/*/`, `scripts/bibcheck_allowlist.d/`, configuración `[tool.ruff]`, bucles de CI sobre `papers/*/`, y mis informes de auditoría copiados en `docs/auditorias/`. Son 73 archivos, +11184/−50.
- **`074374c`**: metadatos de licencia PEP 639 en `pyproject.toml`.

El detalle por paper está en `P08_v7.md` a `P14_v7.md`. Cada uno tiene una sección 0 con el estado de cada punto de la v6 y su evidencia, más las 4 secciones habituales.

---

## Método

- Worktree limpio de `origin/qa` en `074374c`.
- Cada script de cada paper se ejecutó con stdlib y con gmpy2. Se midieron los tiempos y se comprobó que ninguno deja archivos versionados modificados.
- Además:
  - `ruff check` con la configuración `[tool.ruff]` del repo;
  - `ruff format --check papers/`;
  - `scripts/bibcheck.py --offline` sobre el árbol completo;
  - compilación de los 7 tex con `compile.sh`.
- Tests `tests/test_zeta.py` y `tests/test_bibcheck.py` con `unittest`, el mismo runner que la CI, en los dos backends.
- Build del paquete con setuptools 76.1.0 sobre una copia de `git archive`. No se tocó ningún árbol del repo.
- Logs de la CI de qa descargados con `gh api .../actions/jobs/<id>/logs`.
- Diff de cada rama frente al head de la v6, y comprobación de cada punto de la v6 con grep y número de línea.
- Máquina: portátil Intel i5-10300H, Python 3.13, TeX Live 2026 (pdfTeX 1.40.29).
- **Oráculos de esta ronda**, en `/tmp/claude-1000/s/259406231782/scratchpad/audit5/`. Ninguno reutiliza código del paper. Los de la v6 están en `/tmp/claude-1000/s/259406231782/scratchpad/audit4/`.

  | Paper | Oráculo | Resultado |
  |---|---|---|
  | P8 | `p8_v7.py` y `p8_v7_carm.py` | 252/252 certificados con sha256 completo y `certified_len`; 81/81 celdas de tab:theta-grid; el barrido de Carmichael restringido a gcd(b, n) = 1 coincide |
  | P9 | `p9_local_v7.py` (d impar ≤ 30 001) | 0 violaciones de \|Z\| ≥ 2 sin(π/2^⌊log2(d+1)⌋); 1629 factores locales para d ≤ 2001, con mínimo \|1 + kη\| = 0.059222 |
  | P9 | `p9_exact_chain_v7.py`: cadena exacta en punto fijo de W = ⌈N log2 b⌉ + 128 bits | **Las filas con b ≥ 2 de la tabla 1 y la curva Welch b = 2 son pseudo-órbitas de float64** (ver P9) |
  | P10 | `audit4/p10_cauchy_v6.py`, reejecutado | Prueba de Cauchy desde m = 2 reproducida |
  | P11 | `audit4/p11_mutable_big.py` y `audit4/p11_a1212.py` | Columna q_k ≥ 10^50: 15/15 en valor e índice. a_1212: gcd de 664 dígitos coprimo con 30 y valuaciones 207/3/148 |
  | P12 | `p12_fig_v7.py`: recuento con λ como lcm | 20/20 puntos de cada serie de fig:class-iv-count; pendientes por década y error del 4.14 % en 5·10^4 coinciden |
  | P13 | `p13_Z_v7.py` (Z(N) = ⌈Σ ε_k⌉, criba segmentada hasta 10^8) y `p13_moment_v7b.py` | 11/11 puntos de la figura; W_2/Σ = 1.59965. **El límite de C_slip es 0.279015, no 0.27906.** Z(10^6), Z(10^7), Z(10^8) = 28, 37, 48 |
  | P14 | `audit4/p14_powint_v6.py` y `audit4/p14_inside_v6.py`, sobre el `pow_int` nuevo | 47 879 encierros con 0 violaciones; los 20 brackets contienen la referencia mpmath |
  | P14 | Recálculo de tab:hyperballs desde el JSON | 8/8 filas (n, n̂, γ̂_{1/2}); a_107 = 17 211 |
  | P14 | `p14_lcg_v7.py` (numpy) | 10/10 celdas de tab:lcg-power. Primer N con p_KS < 0.05 en el LCG pequeño: 3206 |
  | P14 | `p14_levy_null_v7.py` (20 000 reales aleatorios) | Banda nula de γ̂ en k = 102: media 1.1834, sd 0.093. V_3 (1.011) queda en z ≈ −1.86 |
  | core | `zeta_oracle_v7b.py` y `zeta_edge_v7.py` (mpmath): 108 casos de rejilla + bordes | Los 102 casos que terminaron están contenidos y tienen anchura ≤ 10^−d. 6 timeouts (> 60 s) en la rejilla. En los bordes, 3 excepciones y 2 timeouts; en uno de ellos, s = −10^6/3, la alarma de 60 s no pudo saltar hasta los 268 s porque había una única operación entera no interrumpible |
  | core | Build con setuptools 76.1.0 | **Falla:** `project.license` inválido |

  Una advertencia de método sobre el oráculo de ζ:
  - Mi primera pasada marcó s = −1001/2 con d = 100 como "no contenido". Era un artefacto de mi oráculo: comparaba a 160 cifras significativas un número de tamaño 10^736.
  - Repetido con precisión suficiente (`zeta_edge_v7.py`), está contenido, con anchura 10^−114.3.

---

## Resultado global

1. **La CI de qa está en rojo** (run 48267967541 sobre `074374c`). Es la primera vez que la CI nueva corre, y lo hace sobre el resultado ya fusionado. Hay dos fallos reales y un efecto de arrastre.
   - **Job verify con gmpy2 (148178135324).** Da `AssertionError` en `verify_prime_power_residues.py:1265`, llamado desde la línea 1290. Es el assert de tiempos del benchmark de P12: `assert t_mat >= 0.2 and t_luc >= 0.2`. La calibración (verify:1238–1246) solo garantiza que *una* pasada de Lucas llegó a 0.2 s, así que las 5 repeticiones siguientes pueden quedar por debajo. El fallo es intermitente: el job stdlib pasó.
   - **Efecto de arrastre.** El paso usa `set -euo pipefail` (ci.yml:93) y bucles anidados (ci.yml:95–98). Al fallar P12, que es el penúltimo directorio en orden alfabético, **P9 y los dos scripts de JOSS no se ejecutaron en el job gmpy2.**
   - **Job bibcheck (148178135736).** El error es `[Du18] (doi:10.1007/s11139-016-9839-4): year mismatch: cited 2018 vs Crossref 2016`.
     - Es un falso positivo de la herramienta. `_extract_crossref_year` (bibcheck.py:961–971) devuelve `issued` (2016, la publicación online) antes que `published-print` (2018, vol. 45, pp. 227–251), y la deriva permitida es 1 (bibcheck.py:231).
     - La cita del paper es correcta.
     - El fallo estaba latente: P10 nunca se había escaneado en línea.
2. **Proceso.**
   - `546a8b4` (la CI nueva) se commiteó directamente en qa.
   - Los 7 merges son merges locales ("Merge remote-tracking branch … into qa") empujados directamente. Ver `git log --first-parent 94c1bbe..074374c`.
   - La CI de cada PR pasó, pero con el `ci.yml` antiguo. Nadie vio la combinación hasta que ya estaba en qa.
3. **Hallazgo nuevo de contenido en P9.** Las cadenas con b ≥ 2 se calculan en float64 (verify:334), y para b ≥ 2 eso no es la cadena de los números del paper.
   - Un error de 2^−53 se multiplica por b en cada paso, así que tras unos 53/log2 b pasos la secuencia de carries ya es otra: la de una pseudo-órbita.
   - Con la cadena exacta, el primer carry distinto aparece en k = 51 para √p_k con b = 2, y en k = 34 con b = 3.
   - Los valores exactos difieren de los publicados:

     | Cantidad | Publicado | Exacto |
     |---|---|---|
     | ρ1(c), √p_k, b = 2 | −0.1762 | −0.1807 |
     | ρ1(c), √p_k, b = 3 | −0.1881 | −0.1950 |
     | R² de la PSD, √p_k, b = 3 | 0.9944 | 0.9908 |
     | Var(W_100^(2)), √n | 8.58 | 8.44 |
     | Var(W_100^(2)), ∛p_k | 8.32 | 8.86 |
     | Welch b = 2: R²_log / α | 0.991506 / 0.0358 | 0.976836 / 0.0132 |

   - Las conclusiones cualitativas se mantienen.
   - El propio verifier ya usa una cadena entera exacta para Weyl lineal con b = 2 (verify:615–619), precisamente porque float64 colapsa. No aplica el mismo cuidado a √p_k, √n y ∛p_k.
4. **`zeta_interval` (nuevo en `546a8b4`) es correcto donde termina, pero no es robusto.**
   - Los 102 casos completados están contenidos y tienen la anchura pedida.
   - **Cuello de botella.** Con denominadores grandes en s, `_int_iroot_decimal` (zeta.py:149–168) construye el entero n·10^{q·scale_exp}, de unas q·(prec + 2) cifras, y le saca la raíz q-ésima.
     - s = 2 + 10^−5 a 30 dígitos tarda 39.6 s; el 99.9 % del tiempo está en esa función.
     - Con q ≥ 10^6 pasa de 60 s, lejos o cerca del polo.
     - Con q = 10^15 el entero intermedio tendría más de 10^16 cifras.
     - Con |s| muy grande y s < 0, el coste también se dispara. s = −10^6/3 con d = 10 exige unos 1.43 millones de cifras, porque |ζ(−10^6/3)| ≈ 10^{1 430 137} y la anchura pedida es absoluta. Bloqueó el proceso más de 200 s en una sola operación entera.
   - **Conversión a float.** `float(s_frac)` y `math.log10(abs(s_float - 1.0))` (zeta.py:726–729) dan:
     - `ValueError` para |s − 1| < 2^−53, por ejemplo s = 1 ± 10^−400;
     - `OverflowError` para s > 1.8·10^308.
   - Ninguno de estos casos está en `tests/test_zeta.py`.
   - Los papers no usan todavía `zeta_interval`: P14 sigue con su propio `decimal_zeta_interval` (verify:456). El impacto es sobre la API pública de un paquete marcado "Production/Stable".
5. **Empaquetado.** `074374c` declara `license = "MIT"` y `license-files` (PEP 639), pero el suelo sigue siendo `requires = ["setuptools>=68"]` (pyproject:2). Con setuptools 76.1.0 el build falla con `project.license must be valid exactly by one definition`. Hace falta `setuptools>=77`.
6. **Los papers, por lo demás, mejoran en todo lo que pedía la v6.**
   - P10, P11 y P14 cierran todos los puntos. P12 cierra los 4.
   - P8 cierra 4 de 5; quedan dos experimentos del punto 5.
   - P13 cierra 3 de 5. Los otros dos: el conflicto del allowlist, que resolvió el merge, y el segundo momento como figura principal, que está a medias.
   - Mis oráculos reproducen todas las tablas y figuras nuevas.

---

## Correcciones a mi auditoría v6

1. **P9, pseudo-órbitas de float64.** No lo detecté en v3–v6.
   - En la v6, mi oráculo `p9_welch_v6.py` usaba entradas u_k exactas pero la misma recursión en float64. Por eso reprodujo R² y α "idénticos": validé la pseudo-órbita, no la cadena.
   - Esta ronda la cadena es exacta y está certificada. La distancia mínima de r_k a {0, 1} es 3.79·10^−6, frente a un error propagado ≤ 2^−128.
2. **P12, hash desfasado en README:43.**
   - El `file sha256` del manifest de tablas (`f41c11356138…`) corresponde al commit `1f73724` (2026-12-07).
   - El archivo cambió en `3ad7019` (2026-12-08), y su hash actual es `91281791c096…`.
   - El desfase ya estaba en el head de la v6 (`2e88963`). No lo vi.
3. **Oráculo de ζ.** El "no contenido" de s = −1001/2 en mi primera pasada era de mi oráculo, no de ceexp (ver Método).

---

## Estado v7 de los puntos de la v6

| Paper | Puntos v6 | Hechos | Pendientes | Nuevo en v7 |
|---|---|---|---|---|
| P8 | 5 | 4 + parte del 5 | Rejilla hasta p ≤ 50 (verify:1315 sigue en p ≤ 29); barrido de Carmichael hasta 10^12 | Hash del PDF de README:24 no reproducible |
| P9 | 6 | 6 | — | **Pseudo-órbitas b ≥ 2**; ∛p_k con `p ** (1.0 / 3.0)` (verify:610) |
| P10 | 7 | 7 | — | README:35 "21 pp." (son 24); Du18 en CI (problema de la herramienta) |
| P11 | 5 | 5 | K = 20 (experimento) | "2^{-104}" es 2^{-103.5} (tex:900); paréntesis ambiguo en tex:813 |
| P12 | 4 | 4 | — | **Assert de tiempos (CI roja)**; hash de README:43 (ya estaba en v6); "20 pp." (son 21) |
| P13 | 5 | 3 + 1 (merge) | Segundo momento extendido | **C_slip ≈ 0.279015, no 0.27906** (tex:378, 592); "averaged" es una media ponderada |
| P14 | 6 | 6 | — | Dos frases de tex:503 inexactas ("N ≳ 2,000", "scales linearly") |

---

## Calificaciones (v6 → v7 → esperada tras aplicar todo)

| Paper | Corr. | Rig. | Nov./Atr. | Rel. | Pres. | Repr. | **Global** |
|---|---|---|---|---|---|---|---|
| P8 | 9.7 → 9.8 → 9.8 | 9.6 → 9.7 → 9.8 | 9.1 → 9.2 → 9.3 | 8.0 → 8.0 → 8.3 | 9.3 → 9.4 → 9.5 | 9.5 → 9.6 → 9.7 | **9.2 → 9.3 → 9.4** |
| P9 | 9.5 → 9.3 → 9.7 | 9.2 → 9.4 → 9.6 | 9.1 → 9.3 → 9.4 | 8.1 → 8.2 → 8.4 | 9.2 → 9.3 → 9.4 | 9.3 → 9.3 → 9.6 | **9.1 → 9.1 → 9.4** |
| P10 | 9.6 → 9.8 → 9.8 | 9.6 → 9.8 → 9.8 | 9.6 → 9.6 → 9.7 | 8.1 → 8.2 → 8.4 | 9.3 → 9.4 → 9.5 | 9.6 → 9.6 → 9.8 | **9.3 → 9.4 → 9.5** |
| P11 | 9.6 → 9.8 → 9.9 | 9.6 → 9.7 → 9.8 | 9.5 → 9.6 → 9.7 | 8.5 → 8.5 → 8.7 | 9.1 → 9.3 → 9.4 | 9.4 → 9.5 → 9.6 | **9.3 → 9.4 → 9.5** |
| P12 | 9.7 → 9.7 → 9.8 | 9.6 → 9.7 → 9.7 | 8.8 → 8.8 → 9.0 | 8.6 → 8.6 → 8.8 | 9.4 → 9.6 → 9.6 | 9.5 → 9.3 → 9.7 | **9.3 → 9.3 → 9.4** |
| P13 | 9.8 → 9.7 → 9.9 | 9.5 → 9.7 → 9.8 | 8.9 → 8.9 → 9.2 | 8.3 → 8.3 → 8.5 | 9.3 → 9.4 → 9.5 | 9.7 → 9.7 → 9.8 | **9.3 → 9.3 → 9.5** |
| P14 | 9.7 → 9.7 → 9.8 | 9.5 → 9.7 → 9.8 | 9.0 → 9.1 → 9.2 | 8.3 → 8.3 → 8.5 | 9.2 → 9.4 → 9.5 | 9.2 → 9.6 → 9.7 | **9.2 → 9.3 → 9.4** |

Global = media de las seis categorías, redondeada a una cifra decimal (mitad hacia arriba). Medias exactas de la v7:

| P8 | P9 | P10 | P11 | P12 | P13 | P14 |
|---|---|---|---|---|---|---|
| 9.283 | 9.133 | 9.400 | 9.400 | 9.283 | 9.283 | 9.300 |

- **Bajadas.**
  - Corrección de P9 (9.5 → 9.3), por las pseudo-órbitas.
  - Reproducibilidad de P12 (9.5 → 9.3): el verifier puede fallar sobre un árbol correcto, y de hecho tiene la CI en rojo.
  - Corrección de P13 (9.8 → 9.7), por las cifras de C_slip.
- **Subidas más claras.**
  - Reproducibilidad de P14 (9.2 → 9.6).
  - Corrección y Rigor de P10 (9.6 → 9.8).
  - Rigor de P13 (9.5 → 9.7).
- **Mejor nota esperada:** P10, P11 y P13 (9.5).

---

## Readiness para qa → main (release)

Bloqueantes, en este orden:
1. **P12:** quitar el assert de tiempos (verify:1265) o calibrar con margen. Es una línea.
2. **bibcheck y Du18.** Dos opciones:
   - aceptar el año citado si está dentro de la deriva de *cualquiera* de los años de Crossref (`issued`, `published-print`, `published-online`, `journal-issue`);
   - o, como parche, `scripts/bibcheck_allowlist.d/Du18.json`.

   Lo primero arregla la clase de error, no solo este caso.
3. **CI:** recoger fallos en lugar de abortar (`… || failed=1` y `exit $failed` al final), para que un fallo no oculte los demás.
4. **`pyproject.toml`:** `requires = ["setuptools>=77"]`.
5. **`zeta_interval`:** como mínimo,
   - rechazar con un error claro los denominadores fuera de rango;
   - calcular `pole_guard` con aritmética exacta;
   - añadir los tests.

   Mejor aún, implementar la ruta exp/log (ver más abajo).

No bloqueantes para la release del paquete, pero sí antes de enviar los papers:
- P9: cadenas exactas para b ≥ 2.
- P13: cifras de C_slip.
- P12: hash y páginas del README.
- P10: páginas del README.
- P14: dos frases.
- P11: dos detalles de redacción.

**Recomendación de proceso.** Proteger qa: exigir un PR con la CI en verde antes del merge. Así la CI nueva corre sobre la combinación antes de que llegue a qa. Esto se cambia en los ajustes de GitHub; no lo he tocado.

---

## Problemas transversales

1. **CI roja** (ver Resultado global, punto 1).
2. **Paso de compilación** (ci.yml:150–168).
   - Solo falla con "Overfull".
   - Conviene fallar también con "LaTeX Warning: Reference … undefined", "Citation … undefined" y "There were undefined references". Son errores de contenido que hoy pasan en silencio.
   - Esta ronda los 7 papers compilan con 0 overfull, 0 underfull, 0 referencias y 0 citas indefinidas.
3. **Hashes de PDF en los README** (P8:24, P9:26, P10:36, P11:50, P12:41, P13:44).
   - No son verificables: los PDF no están versionados, y compilando con la misma TeX Live 2026 que declara P8 obtengo otros 7 hashes, por las fechas y el ID del trailer.
   - P14 ya hace lo correcto: "build artifact (not committed; hash depends on TeX distribution)".
   - Dos opciones:
     - copiar ese texto en los demás;
     - o hacer los PDF reproducibles con `\pdfinfoomitdate=1`, `\pdftrailerid{}`, `\pdfsuppressptexinfo=-1` y `SOURCE_DATE_EPOCH`.
4. **`.gitignore`** solo cubre `paper/*.aux|log|out|toc`, del JOSS. Compilar en `papers/*/` deja `.aux`, `.log`, `.fls`, `.fdb_latexmk`, `.out` y `.pdf` sin ignorar, con riesgo de commitearlos. Añadir `papers/**/*.{aux,log,fls,fdb_latexmk,out,pdf}`.
5. **ζ propia en P14** (verify:456). Ahora que existe `ceexp.zeta_interval`, un cross-check de una línea para s entero (rápido) uniría las dos implementaciones.
6. **Mis informes en `docs/auditorias/`.** Citan rutas de mi scratchpad (9 apariciones) que un lector no puede ejecutar. Si quieres, te paso los oráculos de `audit3/`, `audit4/` y `audit5/` en un solo directorio para versionarlos junto a los informes. No los he añadido al repo.
7. **Mejoras para `zeta_interval`**, sin perder rigor:
   - **Ruta exp/log.** Para q grande, calcular n^−s como exp(−s·ln n) con `Decimal.ln` y `Decimal.exp`. Están documentados como correctamente redondeados en ROUND_HALF_EVEN, así que basta ensanchar 1 ulp en cada paso y propagar el error del argumento, que es relativo |s ln n|·10^−prec.
   - **`pole_guard` exacto.** Calcularlo desde `Fraction`: número de cifras del denominador de |s − 1| menos las del numerador, más 1.
   - **s grande.** Si s ≥ d·log2(10) + 2, devolver directamente [1, 1 + 10^−d]. Para s ≥ 3 se tiene ζ(s) − 1 ≤ 2^−s + 2^{1−s}/(s − 1) ≤ 2^{1−s}.
   - **Tests nuevos**, con tiempo máximo:
     - s = 1 ± 10^−20, donde ζ ≈ ±10^20;
     - s = 10^400;
     - s = 2 + 10^−6, que debe tardar menos de 1 s;
     - s = −1001/2 a d = 100.

---

## Certificados, OEIS y datos a investigar (lo más importante)

- **P9.** Rehacer la tabla 1 (filas con b ≥ 2) y la figura Welch con la cadena exacta. Mi implementación cabe en 10 líneas con enteros:
  - `W = ⌈N log2 b⌉ + 128`;
  - `u = isqrt(p << 2W) & mask`;
  - `s = b·r + u`, `c = s >> W`, `r = s & mask`.

  Para b ≥ 2 la cadena exacta se desvía de la predicción (gen-rho) más que la float64: en b = 3, |Δ| = 0.0072 frente a 0.0003. Eso son unos 2.3 errores estándar, y merece un N = 10^6 exacto.
- **P13.** Z(10^6) = 28, Z(10^7) = 37 y Z(10^8) = 48. El cociente Z/(log p_N)² pasa de 0.1009 a 0.1045, y W_2/Σ de 1.600 a 1.673. Es la primera señal visible de la subida lenta hacia 1/8 y 2, y cuesta 30 s con numpy.
- **P12.** Repetir la búsqueda en OEIS de S = {n : λ(n) | n(n−1)} y de la clase (iv), y enviarlas si siguen sin estar.
- **P8.** Barrido de Carmichael de 3 primos hasta 10^12 y rejilla hasta p ≤ 50.
- **P14.** Banda nula de γ̂_{1/2} en la caption de tab:hyperballs: ninguna constante es anómala.
