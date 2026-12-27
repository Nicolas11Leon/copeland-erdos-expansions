# Tablero Maestro de `ceexp` — Qué está Hecho, Qué está en Curso y Qué Queda en Pausa

**Última actualización:** 2026-12-26  
Este archivo es el **único índice central** del proyecto. Siempre que termines una versión o quieras saber qué dejamos pendiente en el camino (software, matemáticas, papers o publicaciones), abre **solo este archivo**.

---

## 1. Mapa de `docs/plans/` (Activos vs. Históricos)

### Documentos ACTIVOS (los únicos 7 que necesitas consultar)
| Archivo | Para qué sirve |
| :--- | :--- |
| **[`README.md`](README.md)** *(este archivo)* | **Tablero maestro**: estado actual, agenda de publicaciones y lista única de cosas en pausa. |
| **[`BACKLOG_V4_2_1.md`](BACKLOG_V4_2_1.md)** | **Ciclo en curso (`v4.2.1` — «Afinado sin Pérdidas»)**: plan aprobado y congelado el `2026-12-26` (Milestone `#6`, issues `#497`–`#518`, `#531`, `#535` y `#537`, etiqueta `v4.2.1-fix`), de corrección y optimización sin pérdida de funcionalidad (misma API, mismos resultados, contrato `14`): 6 épicas (`E1`–`E6`) y 25 tickets (`V421-1.1`–`V421-6.2`; `V421-1.6` y `V421-2.5` se añadieron el mismo día, y `V421-2.6` el `2026-12-27`) a partir de la auditoría local del `2026-12-25` (`S00`–`S21`). |
| **[`BACKLOG_V4_2.md`](BACKLOG_V4_2.md)** | **Ciclo cerrado y publicado (`v4.2.0` — «El Súper Salto»)**: 6 épicas (`E1`–`E6`), 30 tickets atómicos (`V42-1.1`–`V42-6.2`, Milestone `#5`, etiqueta `v4.2-engine`) y el resultado medido de cada uno (PyPI `ceexp 4.2.0` + `ceexp-core 4.2.0`). Deja solo `ComplexBall`/FFT/Fourier/`tanh-sinh` certificado para `v4.3.0`. |
| **[`BACKLOG_V4_1.md`](BACKLOG_V4_1.md)** | **Ciclo cerrado y publicado (`v4.1.0`)**: épicas `E1`–`E5` e issues `#347`–`#365` (PyPI `ceexp 4.1.0` + `ceexp-core 4.1.0`, `crates.io` `ceexp-bigint 0.1.0`). |
| **[`BACKLOG_V4_0_MOTOR_PROPIO_ASM.md`](BACKLOG_V4_0_MOTOR_PROPIO_ASM.md)** | **Ciclo cerrado (`v4.0.0`)**: referencia completa de `E0`, `E0.5`, `E1`–`E5` e issues `#284`–`#315` (todos cerrados). |
| **[`RAMAS_ESTUDIO_FUTURO.md`](RAMAS_ESTUDIO_FUTURO.md)** | **Bandeja de matemáticas futuras**: Paper 18–23+ y ramas experimentales. |
| **[`HORIZONTE_V4_A_V8.md`](HORIZONTE_V4_A_V8.md)** | **Visión de motores futuros (`v4.2`–`v8.0+`)**: `ComplexBall`/Fourier (`v4.3`), GPU (`v5.0`), microarquitecturas (`v6.0`), `PSLQ`/Meissel–Lehmer (`v7.0`), Lean 4 (`v8.0+`). |

### Documentos HISTÓRICOS (referencia cerrada de `v2.0`–`v3.0`, ya cumplidos)
- [`PLAN_ENGINE_V2_V3_RUST_ASM.md`](PLAN_ENGINE_V2_V3_RUST_ASM.md) — plan arquitectónico inicial desde `v1.7.0`.
- [`PLAN_IMPLEMENTACION_V3_0.md`](PLAN_IMPLEMENTACION_V3_0.md) — plan ejecutado en `v3.0.0`.
- [`CEEXP_V3_0_DISCOVERIES_AND_ENGINE_MASTER.md`](CEEXP_V3_0_DISCOVERIES_AND_ENGINE_MASTER.md) — registro de hallazgos `v3.0` y glosario interno.
- [`PAPERS_V3_0.md`](PAPERS_V3_0.md) — Línea A se convirtió en **Paper 15**; Línea B (`abc`) y Línea C ($D_k^{(b)}$) viven ahora resumidas abajo y en [`RAMAS_ESTUDIO_FUTURO.md`](RAMAS_ESTUDIO_FUTURO.md).

---

## 2. Estado Actual del Proyecto (Hecho vs. En Curso)

### Ya cerrado y en producción
- **PyPI y `crates.io` en vivo (`v4.1.0`):** `ceexp 4.1.0` + `ceexp-core 4.1.0` en PyPI (contrato `13`, 5 ruedas `abi3` reproducibles + `wasm32`, 716 tests, 31/31 checks de CI en verde, PR `#410` + portada `main` en `ef3fa3b` y GitHub Release `v4.1.0`) + **`ceexp-bigint 0.1.0`** en [`crates.io`](https://crates.io/crates/ceexp-bigint) (`MIT OR Apache-2.0`, 0 dependencias).
- **Identidad académica conectada:** ORCID [`0009-0004-0498-426X`](https://orcid.org/0009-0004-0498-426X) · Zenodo [`10.5281/zenodo.24693622`](https://doi.org/10.5281/zenodo.24693622) · OEIS aprobado **[`A403095`](https://oeis.org/A403095)**.
- **Corpus de manuscritos (`P1`–`P22` publicados + `P23` en PR `#416`):** indexados en [`papers/INDEX.yaml`](../../papers/INDEX.yaml), con Paper 22 (`LP26v`, DOI `10.5281/zenodo.25462442`) ya en producción y verificadores bit a bit idénticos en `stdlib`, `gmpy2` y `rust`.

### Ciclo `v4.0.0` (CERRADO — Milestone `v4.0.0` cerrado 34/34, publicado en `main` y PyPI)
- **Milestone GitHub:** `v4.0.0` (`#284`–`#315`).
- **PRs del ciclo:** `#316`–`#317`, `#319`–`#334`, `#336`–`#337` y `#339`–`#340` (en `qa` desde `b5ab2c0`), y `#341`, `#343` y `#344` para E5:
  - **E0 (`#284`):** telemetría + ADRs `0011`/`0012` (`#290`), crate `rust/ceexp_asm` (`#291`), CI Miri/QEMU/Intel SDE/MSRV (`#292`).
  - **E0.5 (`#315`):** criba de radicales `58.7×` (`#305`), `power_residue` CRT+Lemire `3.31×` (`#312`), rueda-30 `4.23×` (`#313`), Bernoulli por factoriales `1.78×` (`#314`).
  - **E1 (`#285`):** kernels ASM `x86_64` (`mulx`/`adcx`/`adox` + `AVX-512 IFMA` vía Intel SDE + fix `vzeroupper!`) y `aarch64` (`#293`, `#294`, `#295`, `#330`).
  - **E2 cerrada al 100 % (`#286`):** motor `Integer` inline $< 2^{128}$ (`#296`), Karatsuba (`#297`), Bodrato Toom-3 (`#298`), y **NTT 3-primos + AVX2 Shoup (`#299`, PR `#331`, $10^6$ dígitos en `5.3–8.7 ms` pool / `15.0 ms` 1 hilo)**.
  - **E3 cerrada al 100 % (`#287`):** División completa (`#300`, PR `#332`, `51.4–56.1 ms` a $2\times 10^6 / 10^6$ dígitos), Half-GCD + raíces + `pow_mod` (`#301`, PR `#333`, `gcd` $2\times 10^6$ dígitos `13.5×`, `isqrt` $10^6$ dígitos `44.7–48.9 ms`), radix subcuadrático + SIMD AVX2/NEON (`#302`, PR `#334`, `from_decimal` `3.7×–4.0×`, `to_decimal` `2.5×`), y **switch definitivo + eliminación total de `dashu-int` (`#303`, PR `#336`, `ceexp_core --no-default-features` con 0 dependencias externas)**.
  - **E4 cerrada al 100 % (`#288`):** `zeta_em` sobre `addmul_1` + una división por intervalo (`#304`, PR `#337`, `2.5×` frío / `2.2×` tibio), `powmod_batch` AVX2+FMA / AVX-512 IFMA + hojas en palabras y NTT compartida en el termómetro (`#306`, PR `#339`, `modular_thermometer` `0.078–0.080 s`, `3.9–4.1×`; `power_residue_batch` `15.5–18×`), y hojas en limbs + `mat2_apply` en `certify_rec_cf` (`#307`, PR `#340`, `33.5 ms` a $10^5$ dígitos `2.2×`, `0.73 s` a $10^6$ dígitos `2.6×`; SHA-256 se queda en `hashlib`, ADR-0012 decisión 11). Al cierre de E4, los 8 kernels de telemetría superaban a `3.0.1` (`2.2×` a `54×`) con paridad bit a bit.
  - **E5 (`#289`):** campaña de rigor (`#308`, PR `#341`: más de 10^7 entradas de fuzzing, Miri, ASan por nivel, puerta de fronteras), umbrales calibrados en x86_64 y aarch64 y tablas oficiales frente a `3.0.1` (`#309`, PR `#343`: con `ceexp-core`, las 16 llamadas públicas de 1,00× a 2,61× más rápidas y los kernels de 2,20× a 69,0×, con los mismos SHA-256), release `4.0.0` y ADR-0013 (`#310`, PR `#344`).
- **Ciclo `v4.1.0` (CERRADO Y PUBLICADO — Milestone `#4`, issues `#347`–`#365`, ver [`BACKLOG_V4_1.md`](BACKLOG_V4_1.md)):** fusión a `main` vía PR `#410` (`6d3ad65`), corrida final en reposo ([`release_4.1.0_vs_4.0.0.md`](../../benchmarks/results/release_4.1.0_vs_4.0.0.md)), `ceexp-bigint 0.1.0` publicado en `crates.io` (`MIT OR Apache-2.0`), `ceexp 4.1.0` + `ceexp-core 4.1.0` publicados en PyPI (5 ruedas `abi3` + `wasm32`) y portada `main` actualizada (`ef3fa3b`). `E1` (`#347`: criba de radicales por ventanas, CF NTT con signo, `bdiv`/SIMD; `B1.1` (`#348`, PR `#375`), `B1.2` (`#349`, PR `#378`) y `B1.3` (`#350`): (a) evaluada y no adoptada (PR `#379`), (b) (PR `#380`) y (c) (PR `#397`), con el ajuste de `mul_basecase` en el PR `#398`) → `E2` (`#351`: frontera Python *zero-copy* + `terms_sha256` nativo; `B2.1` (`#352`, PR `#382`), `B2.2` (`#353`, PR `#384`; el PR `#399` devuelve `copeland_erdos_digits` al tiempo de `4.0.0`) y `B2.3` (`#354`, PR `#385`)) → `E3` (`#355`: `.ceexp` v3 entrópico + Merkle; `B3.1` (`#356`, PR `#386`: ADR-0014 y contenedor; parte 2 en el PR `#407`: códecs de términos nativos, versión de contrato 13) y `B3.2` (`#357`, PR `#387`: checkpoints, árbol de Merkle y `CeexpReader`)) → `E4` (`#358`: `Ball` en Rust y spike de integración; `B4.1` (`#359`, PR `#388`), `B4.2` (`#360`, PR `#389`: funciones elementales en `Ball`; la parte 2, `NLPReal` sobre `Ball`, pasa a `4.2.0`) y `B4.3` (`#361`, PR `#390`: spike y arnés; ninguna de las dos direcciones pasa a API pública en `4.1.0`, el QMC de Kronecker pierde frente a Sobol' con aleatorización en 91 de 120 celdas) → `E5` (`#362`: campaña científica §6–§9 + Papers 18–21 + crate + release; `B5.1` (`#363`, PR `#391`), `B5.2` (`#364`, PR `#392`) y `B5.3` (`#365`): parte 1 en el PR `#393` (ADR-0015 en `Accepted`), parte 2 en el PR `#408` (`ceexp-bigint` 0.1.0) y parte 3, PR `#409` / `#410`, release `v4.1.0`).
  - **Puertas `G-E1` y `G-E2` cumplidas** (PR `#396`) sobre `qa` (`fa9cd49`) frente a `v4.0.0`, con el protocolo A5.2 y un control A/A ([informe](../../benchmarks/results/gates_v4.1_e1_e2_x86_64.md)): ningún kernel de `telemetry.rs` por encima de 1,01 (`rad_batch` 0,621, `certify_rec_cf` 0,919); la API pública de `4.0.0` intacta (512 de 512 nombres con su firma, 471 de 471 casos *golden* con su valor); `expansions` con `ceexp-core` en 0,809 del tiempo de `4.0.0`; 0 dependencias C; los 4 backends con el mismo SHA-256 en las 16 llamadas de `bench_release.py`.
- **Ciclo `v4.2.0` (CERRADO Y PUBLICADO — Milestone `#5`, etiqueta `v4.2-engine`, resultados de cada ticket en la sección 5 de [`BACKLOG_V4_2.md`](BACKLOG_V4_2.md)):** 6 épicas (`E1`–`E6`, `#417`–`#422`) y 30 tickets (`#423`–`#452`), en los PR `#456`–`#484` y `#488`: redondeo exacto de los racionales conocidos y despacho `auto` recalibrado; $\tau_2$ hasta $10^{800}$ 71× y `algebraic` 28× a 56× más rápidos; `from_ceexp` 2,0× a 2,7×, y 100.000.000 de términos escritos y verificados por bloques en menos de 80 MiB; `NLPReal` sin recursión y sus cifras sobre `Ball` (contrato `14`), 13× a 18× en funciones elementales y 1,7× a 1,8× en raíces; `ScaledRationalBatch` a 8 bytes por fila; primitivas de los Papers 22 a 24; censo de ceros semiprimos a $10^{14}$, cotas de $\Omega_\lambda$ y ladrillos de Euler a $10^9$. Corrida oficial en reposo: [`release_4.2.0_vs_4.1.0.md`](../../benchmarks/results/release_4.2.0_vs_4.1.0.md). Fusión a `qa` vía los PR `#491` (Papers 1–25 auditados, `lean_formalizacion/` y la corrida final) y `#493` (fechas), y a `main` vía el PR `#492` (`6d7df02`); etiqueta y GitHub Release `v4.2.0`, y `ceexp 4.2.0` + `ceexp-core 4.2.0` publicados en PyPI (5 ruedas `abi3`).
- **Ciclo `v4.2.1` (EN CURSO — plan aprobado el `2026-12-26`, Milestone `#6`, issues `#497`–`#518`, `#531`, `#535` y `#537`, ver [`BACKLOG_V4_2_1.md`](BACKLOG_V4_2_1.md)):** corrige los fallos que encontró la auditoría local del `2026-12-25` (escrituras `.ceexp` incompletas, caché ambigua, lotes e iteradores, respuestas que dependen de una consulta anterior, racionales simples que agotan la precisión) e incorpora por piezas sus optimizaciones medidas (división de intervalos `3,57×`, punto racional `6,19×`, ventanas `4,55×`, concatenación y relleno `2,4×`–`2,9×`, lotes de un millón de filas con pico de `46` → `8 MiB`), sin cambiar la API, los resultados ni el contrato `14`. Regla del usuario (`2026-12-26`): la `4.3.0` no sale hasta que la línea `4.2` quede perfecta (criterio de cierre en el plan); los PR abiertos que no son funciones nuevas (`#485`–`#490` y `#463`) pasan a la línea `4.2`.
- **Reservado exclusivamente para `v4.3.0`:** `ComplexBall` ($\mathbb{C}$), FFT certificada $O(N \log N)$, series de Fourier certificadas, cuadratura `tanh–sinh` certificada (`#361`), fracciones continuas complejas de Hurwitz y las funciones nuevas que propone la auditoría del `2026-12-25` (lectura de primos por ventanas, estimador de escala para lotes, destino por bloques); las correcciones y optimizaciones sin cambio de API van en la línea `4.2` (`v4.2.1` y siguientes), y la `4.3.0` no sale hasta cerrarla.

---

## 3. Lista Única de Pendientes al Terminar `v4.0.0` (Para No Olvidar Nada)

### A. Agenda Académica y de Publicaciones (Fechas Clave)
| Ventana | Acción concreta | Estado / Issue |
| :--- | :--- | :--- |
| **Disponible HOY** | Enviar a OEIS las **6 secuencias nuevas** ya redactadas y con *b-file* en [`docs/oeis/`](../oeis/README.md): $\lvert D_k^{(10)} \rvert$, $\lvert D_k^{(2)} \rvert$, $m_{\mathrm{imp}}(2, k)$, $M_{\max}(2, k)$ y los numeradores y denominadores de $\theta^*(P_m\#)$. | Listas para envío (`#204`, `#449`) |
| **Disponible HOY** | Recortar **1 solo paper corto (8–12 p.)** con prosa 100 % humana y enviarlo a ***Integers*** (`integersjournal@gmail.com`, `$0` APC). | Pendiente |
| **Disponible HOY** | Conseguir **1 *endorser* para arXiv (`math.NT`)** (ej. profesor universitario) para fijar prioridad de preprints. | Pendiente |
| **Mayo–Junio 2027** | Enviar **`ceexp v4.0.0`** a ***JOSS*** (`paper/paper.md`, `P5`, al cumplirse el requisito de 6 meses de historial público). | Esperando fecha (`paper/JOSS_READINESS_CHECKLIST.md`) |
| **Mayo 2027** | Reapertura de ***NNTDM*** (pausada dic 2026 – abr 2027). | Esperando fecha |
| **2027 (al reabrir)** | Reapertura de ***JIS* (*Journal of Integer Sequences*)** $\to$ enviar **Paper 1** apoyado en `OEIS A403095` + nuevas secuencias. | Moratoria temporal de *JIS* |
| **Post-`v4.0.0`** | Revisar y decidir los issues heredados de consolidación de papers `P1`–`P14` (`#197`–`#206`, `#174`–`#190`). | En pausa consciente |

### B. Matemáticas e Ideas Experimentales en Pausa (para ejecutar apenas vuele `v4.0.0` / `v4.1.0`)
1. **Primeros experimentos `v4.1.0` — Familia de Potencias ($x^k, x^x, p^p, \sum n^{-n}$), Teichmüller y Primos de Wieferich (`RAMAS_ESTUDIO_FUTURO.md` §6):** Barrido cruzado completo en `ExperimentMatrix` (con tamiz anti-espejismo en 2 fases) de $x^k$, $x^x$, $p_n^{p_n}$, series recíprocas $S_{\mathcal{A}} = \sum_{n \in \mathcal{A}} n^{-n}$ y potencias de $D_k^{(b)}$ contra todos los operadores/expansiones de `ceexp`; teoremas exactos $f_b(p^k) = \omega_p(b) \bmod p^k$ (Teichmüller $p$-ádico) y $f_b(p^k) = b \iff b^{p-1} \equiv 1 \pmod{p^k}$ (Wieferich / súper-Wieferich multi-base + cociente de Fermat $q_p(b)$); criterios certificados de Robin (HCN) y Nicolas (primoriales) ligados a RH.
2. **Candidato directo a Paper 18 (más avanzado):** Irreducibles decimales de precisión acotada $D_k^{(b)}$ ($D_6^{(10)} = 149{,}348$ y $D_{20}^{(2)} = 244{,}533$ ya medidos; empujar $D_7^{(10)}$ a $10^7$) + Teorema de Coalescencia Exacta de Engel ($b = 4^r$ y esporádica única $b = 10$; Pierce $b = 4$; Lüroth $b = 6$, barrido ya hecho hasta $b = 256$, extender a $b = 1024$).
3. **Geometría Pitagórica (`RAMAS_ESTUDIO_FUTURO.md` §1):** Árbol de Berggren–Barning, escisión $\Phi_b(\mathbb{P}_{1\bmod 4})$ vs. $\Phi_b(\mathbb{P}_{3\bmod 4})$ a $10^5$ dígitos, sumas de dos cuadrados (`A001481`) y diagonales casi cuadradas (`A001653`).
4. **Números Metálicos y Espiral de Teodoro (§2):** $\sigma_k$ bajo $M_g$ a alta precisión y ángulos $\theta_n = \sum_{k=1}^n \arctan(1/\sqrt{k}) \bmod 2\pi$.
5. **Razones Impares vs. Pares, Derivadas y $\mathbb{Z}[i]$ (§3–§4):** Ley de escala $\div 10$ en CF, integrales de Borwein eternas, fase compleja $i^n$ y primos gaussianos.
6. **Contraste de Áreas, Campanas de Gauss vs. Lévy e Hiperuniformidad:** Barrido sobre miles de sucesiones midiendo desviación respecto a Gauss ($O(\sqrt{N})$), colas pesadas (Lévy) e hiperuniformidad Clase I ($O(1)$).
7. **Frontera Computable de $\Omega_U$ de Chaitin y Sismógrafo *Busy Beaver* (`RAMAS_ESTUDIO_FUTURO.md` §7):** Aproximaciones diádicas $\Omega_{L,T} \nearrow \Omega_U$, certificación del prefijo exacto de Engel/Pierce/Lüroth/CF hasta el muro de indecidibilidad y detección de saltos tardíos estilo *Busy Beaver* (ideal para `v4.1` / GPU `v5.0`).
8. **Hipercubos $\mathbb{R}^{p,q}$ Guiados por Aritmética y Cuboides en $\mathbb{R}^{2,1}$ (`RAMAS_ESTUDIO_FUTURO.md` §8):** Camino A: hipercubo de Mertens ($\mu(k)$, $d_N^2 = M(N)$ y RH) + hipercubo de Chebyshov ($p_k \bmod 4$, cruces imaginario $\to$ real). Camino B: familia nula exacta $(a,b,ci)$ y barrido de ladrillos/cuboides de Euler en $\mathbb{R}^{2,1}$.
9. **Áreas con Asíntotas, Bolas de Apolonio ($\mathbb{Z}$ y $\mathbb{Z}[i]$) / Soddy 3D ($\mathbb{Z}[\omega]$) e Integración Certificada (`RAMAS_ESTUDIO_FUTURO.md` §9):** Curvas con asíntotas en $x=0, y=0$ bajo $N_b$ y cadenas de restos y acarreos de raíces certificadas ($b = 1$); Círculos de Ford ($\frac{45\zeta(3)}{2\pi^3}$); curvaturas enteras en 2D ($\equiv 1 \pmod{24}$), $\mathbb{Z}[i]$ (ternas pitagóricas + primera norma prima $63+80i \to 10{,}369$) y Soddy 3D ($p \equiv 1 \pmod 3$, corte de potencias impares de $2$); equilibrio de escala $\varepsilon^*$ y ruta de aritmética de bolas `[m ± r]` + `tanh–sinh` paralelo + cuadratura hiperuniforme basada en cadenas de restos y acarreos de raíces certificadas ($b = 1$, Paper 9).
10. **Búsqueda dirigida de ternas `abc` ($c > 2^{63}$, `PAPERS_V3_0.md` Línea B):** Pospuesta hasta contar con filtros rápidos GPU (`v5.0`) + `LLL` (`v7.0`).

### C. Motores y Versiones Futuras (en [`HORIZONTE_V4_A_V8.md`](HORIZONTE_V4_A_V8.md))
- **`v4.1.0`:** Formato binario entrópico `.ceexp` (`schema_version = 3`, ~2,95 bits / 2,05 nats Lüroth y ~3,43 bits CF; 6×–8× vs. JSON compacto) + Checkpoints Merkle + cruce Python *zero-copy*.
- **`v5.0.0`:** `ceexp[gpu]` portable (`wgpu`) para barridos independientes $10^{10}$–$10^{12}$.
- **`v6.0.0`:** Módulos ASM por microarquitectura (`AVX-512IFMA`+SDE, `Zen 4/5`, Apple M-series, `SVE2`, `RVV 1.0`) + autotuner + ABI C multi-lenguaje (`libceexp_core`).
- **`v7.0.0`:** `PSLQ`/`LLL` certificado, Bolas en $\mathbb{C}$ y $\mathbb{Z}[i]$, contador de primos Meissel–Lehmer (acceso al dígito $10^{15}$), NTT *out-of-core* en NVMe.
- **`v8.0.0+`:** Puente de certificados a Lean 4 (*computational reflection*), $\mathbb{Q}_p$/polinomios, `ECM`/`SIQS`/`ECPP`, integración `Tanh–Sinh`, DSL compilado y **Motor Inverso de Entropía y Modelos Nulos** (con corrección FDR anti-*p-hacking*).

---

## 4. Regla de Higiene para No Perder el Orden
Cuando surja una idea nueva mientras trabajas en un release:
1. Si es un **experimento o teorema futuro** $\to$ agrégala como 1 viñeta en [`RAMAS_ESTUDIO_FUTURO.md`](RAMAS_ESTUDIO_FUTURO.md) y su resumen en §3.B de este tablero.
2. Si es un **motor o cambio de arquitectura futura** $\to$ agrégala en [`HORIZONTE_V4_A_V8.md`](HORIZONTE_V4_A_V8.md) y su línea en §3.C de este tablero.
3. **Nunca** interrumpas el ticket activo del release en curso: al cerrar `v4.0.0`, vuelves a §3 de este archivo y eliges el siguiente bloque con total claridad.
