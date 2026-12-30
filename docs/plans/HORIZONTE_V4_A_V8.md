# Horizonte Arquitectónico y Matemático de Largo Plazo (`ceexp v4.0` $\to$ `v8.0+`)

- **Estado:** Documento vivo de visión y ruta (sujeto a revisión empírica en cada Phase-Gate).
- **Fecha:** 2026-12-30.
- **Línea base en producción:** `ceexp 4.2.1` + `ceexp-core 4.2.1` en PyPI (5 ruedas `abi3` y sdist, contrato `14`, 1.070 pruebas) + `ceexp-bigint 0.1.1` en `crates.io` (`MIT OR Apache-2.0`, 0 dependencias) + 25 manuscritos (`P1`–`P25`; 24 publicados como *preprint* y `P5` en preparación para JOSS).
- **Relación con otros planes:** Complementa el plan en curso [`BACKLOG_V4_3.md`](BACKLOG_V4_3.md), los ciclos cerrados [`BACKLOG_V4_2_1.md`](BACKLOG_V4_2_1.md), [`BACKLOG_V4_2.md`](BACKLOG_V4_2.md), [`BACKLOG_V4_1.md`](BACKLOG_V4_1.md) y [`BACKLOG_V4_0_MOTOR_PROPIO_ASM.md`](BACKLOG_V4_0_MOTOR_PROPIO_ASM.md), y el registro de problemas abiertos en [`RAMAS_ESTUDIO_FUTURO.md`](RAMAS_ESTUDIO_FUTURO.md).

> **Principio rector:** Ninguna versión futura se inicia sin cerrar la anterior con paridad bit-a-bit contra Python `stdlib`, pruebas en hardware real/CI y cero regresiones en la telemetría. Cada generación construye sobre los cimientos exactos de la anterior sin reescribir ni desperdiciar trabajo.

---

## Mapa Generacional Completo (`v3` $\to$ `v8+`)

```mermaid
flowchart LR
    V3["v3.0.1 (PyPI)\nRust puro + 5 ruedas\nreproducibles + wasm32"] --> V4["v4.0.0 (Publicado)\nBigInt 100% propio +\nASM quirurgico CPU"]
    V4 --> V41["v4.1.0 (Publicado)\n.ceexp v3 + Merkle +\nceexp-bigint + Ball"]
    V41 --> V42["v4.2.0 (Cerrado)\nContratos + tau_2 71x +\nBall nativo + Streaming +\nLotes 8 B + censo 10^14"]
    V42 --> V43["v4.3.0 (En curso)\nElementales optimas +\nNLPComplex + Fourier +\ntanh-sinh + Hurwitz CF"]
    V43 --> V44["v4.4.0\nElementales con tablas +\nvarios primos +\nGauss-Legendre"]
    V44 --> V5["v5.0.0\nceexp[gpu] (wgpu)\nBarridos masivos\n10^10 - 10^12"]
    V5 --> V6["v6.0.0\nASM por microarquitectura\n(AVX-512/SDE, Zen, M-series,\nSVE2, RVV) + ABI C"]
    V6 --> V7["v7.0.0\nPSLQ/LLL + ceros complejos\n+ Meissel-Lehmer +\nNTT out-of-core NVMe"]
    V7 --> V8["v8.0.0+\nPuente certificado Lean 4,\nQ_p / Q(alpha), ECM/ECPP,\ncubatura certificada y DSL JIT"]
```

---

## `v4.0.0` — Motor Propio (Cero Dependencias Matemáticas Externas) + ASM Quirúrgico CPU

- **Backlog ejecutable:** [`BACKLOG_V4_0_MOTOR_PROPIO_ASM.md`](BACKLOG_V4_0_MOTOR_PROPIO_ASM.md) (Milestone `v4.0.0`, issues `#284`–`#310`).
- **Pilares:**
  1. **Épica `E0.5` (algoritmia en Rust seguro sin `unsafe`):** CRT para módulos pares en `power_residue`, criba segmentada SPF/radical para `rad_window`, rueda mod-30 en `sieve.rs` y aceleración exacta de la tabla de Bernoulli en `zeta.rs`.
  2. **Crate interno `rust/ceexp_asm` (0 dependencias):** aislamiento total de `unsafe` preservando `#![forbid(unsafe_code)]` en `ceexp_core`, detección en runtime vía `std::is_x86_feature_detected!` (nunca `-C target-cpu=native`), `CEEXP_ASM_MODE` solo de degradación y espejo `scalar` portable (`wasm32` / Miri / QEMU).
  3. **~10 primitivas multi-limb en `core::arch::asm!`** (`add_n`, `sub_n`, `addmul_1`, `submul_1`, `mul_1`, `mul_basecase`, `sqr_basecase`, `shl_bits`/`shr_bits`, `divrem_1` Granlund–Montgomery, `divexact_by3`) en `x86_64` (`mulx`/`adcx`/`adox`) y `aarch64` (`mul`/`umulh`/`adds`/`adcs`), más SIMD vía intrínsecos (`AVX2` / `NEON`).
  4. **Motor `BigInt` 100 % propio:** SSO 1-limb sin heap, Karatsuba, Toom-3 (`toom33`/`toom32`), NTT 3-primos de 64 bits + CRT de Garner, Knuth D + Burnikel–Ziegler + `div_exact` de Jebelean, Stein/Lehmer/**Half-GCD** (atacando `gcd(10^6)` = `4.2 s`), `isqrt` de Zimmermann y conversión radix subcuadrática. Retiro definitivo de `dashu-int`.
  5. **Criterio obligatorio de rendimiento:** nunca más lento que `dashu-int` en ningún tamaño ($10^3 \dots 10^6$ dígitos) en `telemetry.rs`, con separación explícita entre tiempo de kernel Rust y coste de frontera Python.

---

## `v4.1.0` — Certificados Binarios Entrópicos (`.ceexp`) + Checkpoints Merkle + Frontera Python Zero-Copy

- **Motivación:** Los términos de **Lüroth** ($P(d) = \frac{1}{d(d-1)}$, entropía $\approx 2,05\text{ nats} \approx 2,95\text{ bits/término}$) y **Fracciones Continuas** (Gauss–Kuzmin, entropía $\approx 3,43\text{ bits/término}$) son ~6×–8× más compactos que JSON compacto (~15×–25× frente a JSON indentado) y ~3×–5× más compactos que BSON/CBOR.
- **Entregables:**
  1. **Contenedor híbrido `.ceexp` (`schema_version = 3`):** cabecera JSON pequeña (~1 KB, legible y auto-descriptiva) + cuerpo binario puro con codificación entrópica (`Elias-γ` / `Golomb-Rice` / `tANS`) sin dependencias externas y verificable en ~30 líneas de Python `stdlib`.
  2. **Certificados de Checkpoints + Árbol de Merkle por bloques:** permite sellar y auditar cientos de millones o miles de millones de términos en pocos kilobytes (guardando estado de entrada/salida, `SHA-256` por bloque, estadísticas exactas y `merkle_root_sha256`).
  3. **Cruce Python de bajo coste (`PyBuffer` / `array('Q')` / *streaming*):** elimina el coste dominante de instanciar millones de `int` de Python en `primes_up_to`, `rad_window` y expansiones largas.

---

## `v4.4.0` — Funciones Elementales e Integrales a la Altura de Arb/FLINT

- **Motivación:** la `4.3.0` ([`BACKLOG_V4_3.md`](BACKLOG_V4_3.md)) lleva las funciones elementales al nivel de MPFR o mejor. Arb/FLINT sigue por delante: con datos publicados y en otra máquina, entre 1,4 y 1,9 veces a 1.000 cifras y unas 3 a 10.000. En integrales suaves, sus nodos de Gauss–Legendre piden varias veces menos puntos que la doble exponencial.
- **Entregables:**
  1. **Tablas de valores** hasta unos 1.024 bits, con un tamaño fijo y pequeño, que ahorran la mayor parte de la serie (Johansson 2014).
  2. **Reducción del argumento con logaritmos de varios primos** desde unos 3.000 bits (Johansson 2022).
  3. **Producto que calcula solo la mitad alta** en `ceexp-bigint`, porque en coma fija la otra mitad se descarta.
  4. **Gauss–Legendre certificado,** con nodos demostrados y guardados por precisión, para integrandos analíticos también en los extremos.
- **Regla:** ningún resultado cambia. El recinto óptimo de la `4.3.0` no depende del algoritmo, así que cada pieza se comprueba contra la anterior bit a bit.

---

## `v5.0.0` — `ceexp[gpu]`: Radar de Descubrimiento Masivo Portable (`wgpu`)

- **Principio de diseño:** La GPU **no reemplaza** a la CPU en series secuenciales (`Engel`, `Pierce`, `Lüroth`, `CF`), donde la CPU a 4 GHz domina. La GPU actúa como **radar de descubrimiento masivo** sobre $10^{10}$–$10^{12}$ candidatos independientes en paralelo, mientras `ceexp_core` (CPU) certifica bit-a-bit cada hallazgo.
- **Stack portable:** Shaders de cómputo en **`wgpu`** (Vulkan / Metal / DX12 — corre en NVIDIA, AMD, Intel y Apple Silicon, sin amarrarse a un solo fabricante), manteniendo `ceexp[gpu]` 100 % opcional.
- **Cargas objetivo:**
  1. Barridos masivos de operadores modulares ($b^n \bmod n$, Carmichael, Wieferich, pseudoprimos de Fermat) a escala $10^{10}$–$10^{12}$.
  2. Cribas segmentadas gigantes y filtros modulares rápidos para búsqueda dirigida de ternas `abc` ($c > 2^{63}$).
  3. Barridos simultáneos de miles de bases $b$ o familias de parámetros (ej. coalescencias, $D_k^{(b)}$).
  4. *Butterflies* NTT en GPU para multiplicaciones extremas cuando el tamaño compense el bus PCIe.

---

## `v6.0.0` — Módulos ASM por Microarquitectura + Autotuner + ABI C Multi-Lenguaje (`libceexp_core`)

- **Principio realista (estilo GMP / FLINT):** Se mantiene ~85–90 % de la orquestación en Rust seguro y se afinan las ~15 primitivas críticas por microarquitectura real — **siempre** con pruebas obligatorias en CI (hardware real o emulación oficial Intel SDE).
- **Entregables:**
  1. **Perfiles por microarquitectura en el módulo `asm` de `rust/ceexp_bigint` (`rust/ceexp_asm` hasta 4.0):**
     - `x86_64` Intel moderno: **`AVX-512IFMA`** (`vpmadd52luq`/`huq`) + **`SHA-NI`** verificados en CI con **Intel SDE**.
     - `x86_64` AMD **`Zen 4` / `Zen 5`**: scheduling afinado para su pipeline `AVX-512` y latencias de `mulx`/`adcx`.
     - `aarch64`: perfiles separados para **Apple Silicon (M1–M4)** y servidores **ARM Neoverse / `SVE2`**.
     - **`riscv64` + extensión vectorial `RVV 1.0`**: soporte nativo para hardware abierto.
  2. **Autocalibrador por caché (`tuneup`):** herramienta que mide L1/L2/L3 de cada máquina y calibra umbrales de Karatsuba, Toom, NTT y Half-GCD.
  3. **ABI C nativa (`libceexp_core.so/.dll/.dylib` + `ceexp.h`):** convierte a `ceexp` en un motor de aritmética certificada enlazable directamente desde **C, C++, Rust, Julia y Zig**, no solo Python.

---

## `v7.0.0` — Motor Analítico y Algebraico de Frontera (Nivel FLINT / Arb / `y-cruncher`)

- **Entregables:**
  1. **Detector automático de relaciones (`PSLQ` + reducción de retículos `LLL` certificados):** búsqueda rigurosa de dependencias lineales/algebraicas entre constantes de concatenación ($\mathcal{C}_b$, $\Phi_b$, $\mathcal{L}_b$), $\pi$, $\zeta(k)$ y $\ln 2$, y generación de candidatos `abc` de alta calidad.
  2. **Análisis complejo certificado:** localización certificada de ceros complejos de $\zeta(s)$ y de $F_b(s)$ (Paper 15), y funciones $L$ de Dirichlet con encierros rigurosos. La aritmética compleja, los enteros de Gauss y las fracciones continuas de Hurwitz, que estaban aquí, pasan a la `v4.3.0` ([`BACKLOG_V4_3.md`](BACKLOG_V4_3.md)).
  3. **Contador analítico de primos (`Meissel–Lehmer` / `Deleglise–Rivat`) + extracción aleatoria de dígitos:** evaluación de $\pi(x)$ hasta $10^{16}$–$10^{18}$ en segundos para saltar directo a la ventana del dígito $10^{15}$ de Copeland–Erdős con pocos megabytes de RAM.
  4. **NTT *out-of-core* sobre NVMe (`io_uring`) + cómputo distribuido verificado por Merkle:** rompe el techo de RAM física ($10^{10}$–$10^{12}$ dígitos en SSD NVMe) y permite distribuir barridos verificables entre varios nodos (estilo GIMPS / ABC@Home).

---

## `v8.0.0+` — Puente Formal Certificado, Álgebra $p$-ádica, Factorización Moderna y DSL Compilado

1. **Puente de Certificados Formales (`ceexp` $\to$ Lean 4 / Coq — *Computational Reflection*):**
   - `ceexp` calcula a velocidad ASM/GPU y exporta **certificados ligeros verificables mecánicamente** (certificados de primalidad **ECPP/Pratt**, raíces por Sturm, cotas de Euler–Maclaurin, cilindros de Engel/CF y teoremas sobre $D_k^{(b)}$) que un kernel diminuto en Lean 4 comprueba en milisegundos con `0 sorry`.
2. **Álgebra Polinomial Subcuadrática, Números $p$-ádicos ($\mathbb{Q}_p$) y Cuerpos Numéricos ($\mathbb{Q}(\alpha)$):**
   - Multiplicación polinomial NTT/Kronecker sobre $\mathbb{Z}[x]$ y $\mathbb{F}_p[x]$, factorización Zassenhaus/LLL, y aritmética **$p$-ádica certificada con dígitos de Teichmüller** (conectando directamente con Papers 8 y 12).
3. **Factorización Moderna y Primalidad Certificada 100 % Propias (`ECM` + `SIQS` + `ECPP`):**
   - Extiende el motor de enteros de 64 bits (Pollard-Brent) a enteros de **100–300 dígitos** con curvas elípticas (`ECM`), criba cuadrática (`SIQS`) y certificados de primalidad verificables (`ECPP`).
4. **Integración certificada en varias dimensiones y transformadas integrales:**
   - Cubatura con cotas rigurosas, transformadas de Mellin y constantes espectrales. La integración en una dimensión con `tanh–sinh`, que estaba aquí, pasa a la `v4.3.0` ([`BACKLOG_V4_3.md`](BACKLOG_V4_3.md)).
5. **DSL Simbólico-Numérico Compilado (Grafo de Expresiones sobre Bolas y Limbs):**
   - Permite definir nuevas series, recurrencias y operadores en alto nivel (Python/TOML) y compilarlos en vuelo a un grafo optimizado de operaciones nativas sin cruzar el intérprete de Python por término.
6. **Motor Inverso de Entropía, Perturbación y Modelos Nulos (etiqueta `Heuristic`):**
   - Aplica operadores inversos ($\mu *$, diferencias $\Delta^k$, inversión temporal, *knockouts*) y perturbaciones con PRNG determinista, midiendo entropía por bloques $H_k$, complejidad de Lempel–Ziv, entropía de permutación y desviaciones frente a campanas de Gauss vs. colas de Lévy con corrección estadística por pruebas múltiples (Bonferroni/FDR) para cazar leyes ocultas sin *p-hacking*.
