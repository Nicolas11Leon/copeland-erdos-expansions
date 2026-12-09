# Implementation Planning Maestro: Evolución del Motor `ceexp` (`v2.0.0` $\to$ `v3.0.0` $\to$ `v4.0` Rust $\to$ `v5.0` ASM/SIMD)

- **Estado:** Propuesto (Planificación Maestra de Arquitectura e Implementación)
- **Línea base auditada:** Rama `qa` (`v1.7.0`, commit `94c1bbe` + worktrees `P8`–`P14` auditados en ronda `v6`)
- **Documentos rectores vinculados:** [`AGENTS.md`](../../AGENTS.md), [`docs/ROADMAP.md`](../ROADMAP.md), [`docs/terminology.md`](../terminology.md), [`docs/adrs/`](../adrs/README.md), [`docs/auditorias/v6/00_RESUMEN_v6.md`](../auditorias/v6/00_RESUMEN_v6.md)
- **Alcance:** Arquitectura, diseño de módulos, contratos de API, criterios de paridad diferencial bit-a-bit, plan de pruebas, limpieza de código muerto, benchmarks y Phase-Gates medibles desde Python puro optimizado hasta kernels en Ensamblador (`x86_64` AVX2/AVX-512 y `aarch64` NEON).

---

## 0. Diagnóstico Técnico de la Línea Base (`v1.7.0`) y Reconciliación del Roadmap

### 0.1 Inventario Actual de `src/ceexp/`, `benchmarks/`, `tests/` y los 14 Manuscritos

La inspección directa del código fuente (`15` módulos en `src/ceexp/`, más `src/ceexp/experimental/`), los scripts de profiling en [`benchmarks/`](../../benchmarks/stress_10m_and_wheel.py), la suite de pruebas en `tests/` y los scripts verificadores de los 14 manuscritos (`paper/`–`paper7/` y los 7 PRs de `papers/*/` en `P8`–`P14`) revela cinco cuellos de botella estructurales que motivan este plan:

1. **Sobrecarga de objetos y asignaciones en Python puro (`v1.7.0`):**
   - Ninguna de las dataclasses calientes (`ExactInterval` en [`intervals.py`](../../src/ceexp/intervals.py#L96-L109), `ExpansionCertificate` y `CertificateVerification` en [`certificate.py`](../../src/ceexp/certificate.py#L349-L556), `IntPolynomial` y `AlgebraicCertification` en [`algebraic.py`](../../src/ceexp/algebraic.py#L151-L900), `LaurentBranch` y `FormalStep` en [`laurent.py`](../../src/ceexp/laurent.py#L25-L73), `OppenheimScheme` en [`oppenheim.py`](../../src/ceexp/oppenheim.py#L50-L67), `SeriesTerm` en [`series.py`](../../src/ceexp/series.py#L70-L78), `RootChainResult` y `FibonacciTripleResidual` en [`experimental/rootchains.py`](../../src/ceexp/experimental/rootchains.py#L274-L502)) declara `slots=True` / `__slots__`, excepto `_ExactSeriesState` en [`series.py`](../../src/ceexp/series.py#L42-L45).
   - `ExactInterval.__post_init__` ejecuta `_to_fraction()` y `object.__setattr__()` en cada operador (`+`, `-`, `*`, `/`, `**`). `_coerce_interval_operand()` instancia un `ExactInterval(f, f)` temporal incluso al operar contra un entero o `Fraction`, y `ExactInterval.__mul__` calcula los 4 productos cruzados `p1..p4` + `min`/`max` sin explotar cuadrantes de signo homogéneos.
   - En aritmética de alta precisión (e.g. series de Euler–Maclaurin en P13/P14), construir `Fraction(num, den)` en cada paso obliga a ejecutar `math.gcd(num, den)` sobre enteros crecientes.
2. **El cuello de botella crítico de `zeta` y `DecimalInterval` (hallazgo `v6` en P14 y P13):**
   - El profiling independiente de la auditoría `v6` ([`P14_v6.md`](../auditorias/v6/P14_v6.md#L21)) muestra que `verify_geom_borwein.py` tarda **27.4 s** (`stdlib`) / **28.3 s** (`gmpy2`), consumiendo **19.5 s** en `decimal_zeta_interval` y **14.2 s** en `from_fraction` (272,967 llamadas desde `DecimalInterval.pow_int` al convertir enteros exactos enormes `m**n` a `Decimal`). Además, P9 (`zeta_neg_inv_d_stdlib`), P13 (`_zeta3_euler_maclaurin_interval`, `_zeta32_euler_maclaurin_interval`, `_bernoulli_numbers`) y P14 (`decimal_zeta_interval`, `build_bernoulli`, `prime_zeta_interval`) duplican lógica de Euler–Maclaurin y números de Bernoulli sin una primitiva compartida en `ceexp`.
3. **Ausencia de cacheo seguro entre llamadas y en prefix-doubling:**
   - [`constant.py`](../../src/ceexp/constant.py#L52-L105) crea diccionarios efímeros `pow10_cache: {}` por cada invocación de `int_from_digits()`, `int_to_digits()` e `int_from_base_digits()`.
   - [`expansions.py`](../../src/ceexp/expansions.py#L844-L864) re-parsea prefijos y recomputa `10**k` / `base**k` en cada iteración de `prefix-doubling` (`32 -> 64 -> ...`), y en [`profile_luroth_cf.py`](../../benchmarks/profile_luroth_cf.py#L144-L166) se documenta la presión de conversión `int(mpz)` + `list.append`/`extend` sobre $1.125 \times 10^6$ términos.
   - [`_backend.py`](../../src/ceexp/_backend.py#L22-L46) implementa `force_stdlib()` mutando variables globales de módulo (explícitamente documentado como **no thread-safe**).
4. **Duplicación de generadores y operadores en los 14 papers (verificador-only $\to$ ecosistema fragmentado):**
   - Cada paper nuevo reimplementa cribas (`sieve_primes`, `sieve_spf_and_omega`, `sieve_mobius`, `sieve_squarefree`), polinomios en `Fraction`, escaleras `mat2_pow` y `lucas_uv_binary` (P7 y P12), `radix2_fft` / `welch_psd_binned` / `fft3d_peak_to_mean` (P9 y P14), cálculo de $D_{KS}$, autocorrelación, Borwein `exact_borwein_ratio`, números de Carmichael/Chernick (P8), Fibonacci multiplicativo (P11) y casi-primos (P10).
   - Además, faltan cierres de tooling señalados en `00_RESUMEN_v6.md`: `[tool.ruff.lint]` ausente en [`pyproject.toml`](../../pyproject.toml), [`scripts/bibcheck.py`](../../scripts/bibcheck.py#L677-L685) no escanea recursivamente `papers/*/`, `scripts/bibcheck_allowlist.json` sufre colisiones entre PRs (`P11` $\leftrightarrow$ `P13`), y [`.github/workflows/ci.yml`](../../.github/workflows/ci.yml#L61-L149) solo llega hasta `paper7/`.
5. **Techo del GIL y overhead de `ProcessPoolExecutor`:**
   - [`bench_batch.py`](../../benchmarks/bench_batch.py) y [`docs/api.md`](../api.md#L110) demuestran que `certify_batch()` sufre `~12–13 ms` de costo fijo por spawn/IPC/pickle (empeorando lotes $\le 10^4$ dígitos: `0.80x` `stdlib` y `0.74x` `gmpy2`), mientras que las cargas de $10^7$–$10^8+$ dígitos y barridos $10^9$–$10^{12}$ (Carmichael en P8, segundo momento en P13, conteo de clase (iv) en P12, 11.25M términos de Lüroth en `stress_10m_and_wheel.py`) requieren multi-limb nativo sin GIL y kernels vectorizados.

### 0.2 Alineación de Versiones entre [`docs/ROADMAP.md`](../ROADMAP.md) y este Plan Maestro

Este plan consolida y actualiza la numeración histórica de [`docs/ROADMAP.md`](../ROADMAP.md) para incorporar la segunda oleada real de los 14 manuscritos (`P1`–`P14`) y la transformación de `ceexp` de librería de verificación a motor completo:

| Fase en este Plan | Versión objetivo | Equivalencia en `ROADMAP.md` actual | Núcleo de entrega |
| :--- | :--- | :--- | :--- |
| **Línea Base** | `v1.7.0` | Phase 0 (`v1.6.0` + Phase 1 parcial `intervals`/`algebraic`/`oppenheim`) | Base certificada actual en `qa` (`schema_version=2`, 5 mapas, P1–P7 + P8–P14 en PRs) |
| **Fase 1** | **`v2.0.0`** | Phase 1–2 (refinado Python + empaquetado) | `__slots__`, zero-alloc en `ExactInterval`, `CertifiedBall` punto fijo, caches seguros, `zeta_interval` + `EulerMaclaurin`, PEP 621 / `[tool.ruff.lint]` / wheel reproducible, cierre CI/bibcheck `papers/*/` |
| **Fase 2** | **`v3.0.0`** | Phase 3 (ampliación de motor y papers) | `ceexp.generators` + `ceexp.operators` completos e integración de los **14 papers** como verificadores ligeros con oráculos independientes preservados |
| **Fase 3** | **`v3.x -> v4.0`** | Phase 2 (Half-GCD/streaming) + Phase 4 (`v3.5.0` Rust) | Streaming perezoso + precision lifting (`v3.x`), crate `ceexp_core` + bindings `PyO3`/`maturin` + paralelismo `rayon` sin GIL + fuzzing diferencial bit-a-bit (`v4.0`) |
| **Fase 4** | **`v5.0`** | Phase 5 (`v4.0.0` SIMD/ASM) | Kernels aislados en ensamblador puro (`x86_64` AVX2/AVX-512/ADX/BMI2 + `aarch64` NEON), dispatch runtime, fallback multinivel y eliminación total de código muerto |

> **Nota de gobernanza ([`AGENTS.md`](../../AGENTS.md)):** Toda nueva API pública introducida en `v2.0.0` y `v3.0.0` debe respetar estrictamente la política de nomenclatura estándar de revista (cero apodos coloquiales del autor en identificadores públicos; véase [`docs/terminology.md`](../terminology.md)), etiquetar explícitamente su nivel de garantía (`Certified`, `Exact`, `Heuristic`) en [`docs/api.md`](../api.md) y respaldarse mediante ADRs formales en [`docs/adrs/`](../adrs/README.md) (`ADR-0004` a `ADR-0008`).

---

## 1. Arquitectura Evolutiva de Extremo a Extremo

El siguiente diagrama traza la convergencia arquitectónica desde `v2.0.0` hasta `v5.0`, manteniendo la regla cardinal de **cero dependencias obligatorias** en el paquete base `ceexp` y **paridad bit-a-bit** contra el oráculo puro en Python `stdlib`.

```mermaid
flowchart TD
    subgraph L1["Capa 1: Consumidores, CLI y 14 Verifiers Ligeros"]
        P1_14["14 Papers P1..P14\n(verifiers ligeros + manifests)"]
        CLI["ceexp CLI / ceexp-bench\ncertify_constant / verify_certificate"]
        ORACLE["Oraculos Independientes\n(pure Fraction + isqrt, sin internos ceexp)"]
    end

    subgraph L2["Capa 2: Dominio Matematico Modular (v2.0 - v3.0)"]
        GEN["ceexp.generators (v3.0)\nPrimes, k-Almost, MultFib, Chernick,\nCyclotomic, Dirichlet/Borwein"]
        OP["ceexp.operators (v3.0)\nN_b^[k], Mobius-Teichmuller, GL2(Z/p^2Z),\nZ_cyc^(d), Carry/Sigma-Delta, Welch/FFT"]
        CORE["Nucleo Certificado (v2.0)\nExactInterval, CertifiedBall, zeta_interval,\nEulerMaclaurin, expansions, algebraic, oppenheim, laurent"]
        CERT["ceexp.certificate\nschema_version=2, streaming SHA-256"]
    end

    subgraph L3["Capa 3: Despacho de Backend Thread-Safe (ContextVar)"]
        DISP["ceexp._backend\nselector jerarquico: auto | asm | rust | gmpy2 | stdlib"]
    end

    subgraph L4["Capa 4: Motores de Ejecucion y Aislamiento Nativo"]
        STD["Pure Python stdlib (v2.0)\nZero deps, __slots__, caches acotados\nReferencia Canonica de Paridad"]
        GMP["Opcional gmpy2 (ceexp[fast])\nmpz / isqrt / iroot"]
        RUST["ceexp_core + PyO3/maturin + rayon (v4.0)\nMulti-limb sin GIL, zero-copy PyBuffer"]
        ASM["Kernels ASM Puros + SIMD (v5.0)\nx86_64: mulx/adox/adcx, AVX2, AVX-512IFMA\naarch64: NEON, umulh, SHA-NI / Crypto"]
    end

    P1_14 --> GEN
    P1_14 --> OP
    P1_14 --> CORE
    CLI --> CORE
    GEN --> CORE
    OP --> CORE
    CORE --> CERT
    CORE --> DISP
    OP --> DISP
    GEN --> DISP
    DISP --> STD
    DISP --> GMP
    DISP --> RUST
    RUST -->|"Dispatch CPUID runtime\nwrappers unsafe minimos"| ASM
    RUST -.->|"Fallback escalar automatico"| STD
    ORACLE -.->|"Fuzzing diferencial bit-a-bit\nterms, carries, SHA-256"| DISP
```

---

## 2. Fase `v2.0.0`: Optimización Máxima en Python Puro y Empaquetado

### 2.1 Objetivos y Alcance
Maximizar el rendimiento y la eficiencia de memoria de `ceexp` dentro de Python 3.11+ puro (`ZERO` dependencias obligatorias), resolver de raíz el cuello de botella de `zeta` / `DecimalInterval` detectado en P13–P14, blindar el empaquetado reproducible PEP 621 y cerrar las brechas de CI (`ruff`, `bibcheck` sobre `papers/*/`).

### 2.2 Diseño Técnico Detallado

#### A. `__slots__` y Eliminación de Asignaciones Intermedias en `ExactInterval` y `CertifiedBall`

1. **Migración universal a `slots=True`:**
   - Todas las dataclasses del núcleo (`ExactInterval`, `ExpansionCertificate`, `CertificateVerification`, `IntPolynomial`, `LaurentBranch`, `FormalStep`, `OppenheimScheme`, `SeriesTerm`, `BFileVerification`, `AlgebraicCertification`, `QuadraticUnitExpansions`, `RootChainResult`, `FibonacciTripleResidual`, `DiscriminantBridgeResult`) pasan a `@dataclass(frozen=True, slots=True)` (con excepción de `SeriesTerm` si conserva mutabilidad mínima o congelamiento explícito; mantener compatibilidad de campos).
   - Impacto: eliminación de `__dict__` por instancia (~104 bytes ahorrados por objeto en CPython 3.12 x86_64) y acceso directo a offsets de slot en bucles de intervalos y árboles de Laurent.

2. **Optimización quirúrgica de [`ExactInterval`](../../src/ceexp/intervals.py#L96-L311):**
   - **Constructor rápido interno `_from_fractions(cls, lo: Fraction, hi: Fraction)`:** usa `object.__new__(cls)` y asignación directa a slots `lo` y `hi` sin invocar `_to_fraction()` ni re-comprobar `lo > hi` dentro de operadores aritméticos internos donde el invariante ya está probado.
   - **Operaciones sin instancias temporales:** en `__add__`, `__radd__`, `__sub__`, `__rsub__`, `__mul__`, `__truediv__`, `__rtruediv__`, manejar `int` y `Fraction` directamente por rama escalar sin llamar a `_coerce_interval_operand()` (que actualmente construye un `ExactInterval(f, f)` desechable en cada operación mixta).
   - **Multiplicación por cuadrantes de signo (`__mul__`):** clasificar `self.lo >= 0`, `self.hi <= 0`, `rhs.lo >= 0`, `rhs.hi <= 0`. Cuando ambos intervalos tienen signo definido (caso dominante en series positivas como `e`, `pi`, `ln2`, `zeta`), solo se ejecutan **2** multiplicaciones de `Fraction` en lugar de **4** + `min`/`max`, reduciendo a la mitad las reducciones `math.gcd` internas de `Fraction`.

3. **Nuevo tipo `CertifiedBall` (aritmética de bola diádica/punto fijo en enteros puros):**
   - **Motivación:** `Fraction` reduce por `gcd` tras cada suma/multiplicación; en series de $M \ge 70$ términos de Euler–Maclaurin o potencias `pow_int`, los denominadores crecen y `DecimalInterval.pow_int` en P14 mostró que convertir enteros grandes vía `Fraction -> Decimal` cuesta ~52 µs por llamada (14.2 s acumulados).
   - **Representación exacta:**
     ```python
     @dataclass(frozen=True, slots=True)
     class CertifiedBall:
         """Bola cerrada exacta [center - radius, center + radius] * 2**(-prec_bits)
         con center: int, radius: int >= 0, prec_bits: int >= 0.
         Alternativamente representada internamente con enteros puros sin float64 ni gcd."""
         center: int
         radius: int
         prec_bits: int
     ```
   - **Aritmética dirigida hacia fuera (100% entera, bit-a-bit idéntica entre `stdlib` y `gmpy2`):**
     - **Suma / Resta:** alineación por desplazamiento `>>` / `<<` al `prec_bits` común (`max` o `target_prec`), redondeando la pérdida de bits bajos directamente dentro de `radius` (`radius += lost_ulp_bound`, cero pérdida de contención).
     - **Multiplicación:** `(c1 * c2) >> p` con propagación exacta del error:
       $$r_{\text{out}} = \left\lceil \frac{|c_1| r_2 + |c_2| r_1 + r_1 r_2}{2^p} \right\rceil + 1_{\text{trunc}}$$
       usando desplazamientos enteros y sin ninguna llamada a `math.gcd` ni `Decimal`.
     - **Recíproco y División:** comprobación estricta $|c| > r$ (si $|c| \le r$, `ZeroDivisionError`); división entera `num << (p + guard)` con cota de intervalo outward sobre `(lo, hi)` y re-empaquetado en `(center, radius, prec_bits)`.
     - **`pow_int(n)`:** exponenciación binaria en punto fijo `prec_bits + ceil(log2(|n| + 1)) + guard` con redondeo outward en cada cuadrado/producto (eliminando el cálculo de $m^{|n|}$ exacto para exponentes grandes, la causa exacta de los 14.2 s en P14).
     - **`sqrt()` y `iroot(m)`:** usando `_isqrt` / `_iroot` entero escalado a `m * prec_bits` con `+1` outward.
     - **Interoperabilidad:** `to_exact_interval() -> ExactInterval` (construye `Fraction(center - radius, 1 << prec_bits)` y `Fraction(center + radius, 1 << prec_bits)` **una sola vez** al final del algoritmo) y `to_decimal_bounds(digits: int) -> tuple[Decimal, Decimal]` usando aritmética entera escalada por $10^D$ sin pasar por `Fraction`.

#### B. Caching Seguro de Potencias, Dígitos, Primos y Factorizaciones

Para mantener 100% de seguridad bajo concurrencia y bajo `force_stdlib()`:
1. **Invariante de pureza de caché:** todos los caches compartidos almacenan **exclusivamente** tipos inmutables de Python (`int`, `Fraction`, `tuple[int, ...]`, `bytes`), **nunca** objetos `gmpy2.mpz` ni listas mutables expuestas al usuario.
2. **Thread-safe backend selector (`ceexp._backend`):**
   - Sustituir la mutación global de `gmpy2` / `HAS_GMPY2` en [`_backend.py`](../../src/ceexp/_backend.py#L22-L46) por un `contextvars.ContextVar[str]` (`"auto"` por defecto, `"stdlib"` dentro de `with force_stdlib():`), manteniendo atributos de módulo sincronizados solo como propiedad de compatibilidad legacy de lectura en un único hilo o con lectura dinámica vía `_get_active_backend()`. Así `force_stdlib()` pasa a ser **thread-safe** y compatible con pruebas paralelas.
3. **Caches específicos y acotados (`functools.lru_cache` / límites de bits):**
   - **`_cached_pow_int(base: int, exp: int) -> int` (`constant.py`):** cachea potencias `base**exp` cuando `exp * base.bit_length() <= 524_288` bits (~64 KiB por entrada, `maxsize=256`). Elimina la reconstrucción repetida de `10**k` y `2**k` entre llamadas y dentro de `int_from_digits` / `int_to_digits` / `int_from_base_digits`. Para exponentes gigantes ($> 512$ Kibits, ej. $10^7$ dígitos), se evita cachear para proteger RSS.
   - **Reutilización incremental en prefix-doubling (`expansions.py`, `certificate.py`):** en `certified_interval` y `certified_base_interval` con `max_terms` finito, almacenar `(lo_full, d_full)` o construir las potencias paso a paso mediante elevación `pow_k * pow_k` dentro de una estructura local de contexto, evitando re-parsear dígitos previos.
   - **Bernoulli y factores primos pequeños:**
     - `_bernoulli_even(k: int) -> Fraction`: cálculo incremental en bloque con `@lru_cache(maxsize=512)` para $B_{2k}$ exactos (compartido por `zeta_interval`, P9, P13, P14).
     - `primes_up_to` / `first_primes`: caché acotado para límites pequeños (`limit <= 1_000_000`, devolviendo `tuple` interno y copiando a `list` al devolver si la API pide `list[int]`, o tabla estática segmentada).
     - `_factorize_small_cached(n: int) -> tuple[tuple[int, int], ...]` (`lru_cache(maxsize=8192)` para $n \le 10^8$) acelerando `mobius`, `mobius_residue_antisequence` y `_squarefree_prime_factors` en llamadas repetidas sin consumir memoria apreciable.
   - **Optimización de [`_compute_terms_sha256`](../../src/ceexp/certificate.py#L154-L183) y `to_dict()`:**
     - Fast-path sin `bit_length()` por elemento cuando los términos caben en enteros máquina pequeños (batch checking o `abs(t) < _SMALL_INT_LIMIT`), manteniendo byte-a-byte el mismo stream `b"ceexp:terms:v1:"`.

#### C. Rutina Compartida `zeta_interval(s, digits)` y `EulerMaclaurin`

Se introduce en `ceexp.intervals` (o submódulo `ceexp._euler_maclaurin` re-exportado en `ceexp.intervals` y `ceexp`) la infraestructura unificada de sumación de Euler–Maclaurin con aritmética exacta `CertifiedBall` + `ExactInterval`:

1. **`EulerMaclaurinConfig` y `euler_maclaurin_sum(...)`:**
   - Implementación genérica de:
     $$\sum_{k=1}^{N-1} f(k) + \int_N^\infty f(t)\,dt + \frac{1}{2} f(N) + \sum_{j=1}^{M} \frac{B_{2j}}{(2j)!} f^{(2j-1)}(N) + R_M(N)$$
     donde el caller provee evaluadores en `CertifiedBall` para $f(k)$, $\int_N^\infty f$, $f^{(2j-1)}(N)$ y una cota certificada de resto $R_M(N)$ (cuando $f^{(2M+2)}$ tiene signo constante en $[N, \infty)$, $R_M$ queda estrictamente acotado entre $0$ y el primer término omitido $T_{M+1}$).
2. **`zeta_interval(s: int | Fraction, digits: int = 64, *, cutoff: int | None = None, em_terms: int | None = None) -> ExactInterval`:**
   - **Garantía:** `Certified` (encierro racional exacto).
   - **Régimen 1 — Enteros grandes ($s \in \mathbb{Z}_{\ge 2}$ con $s \log_{10} 2 > \text{digits} + 12$):** evaluación directa de $1 + 2^{-s}$ + cota de cola $3^{-s} + \frac{3^{1-s}}{s-1}$ en `CertifiedBall` (O(1) términos).
   - **Régimen 2 — Enteros y racionales $s > 1$ (incluyendo $s = 3/2$ de P13 y $s \ge 2$ de P14):**
     - Selección automática de $(N_{\text{cut}}, M_{\text{terms}})$ para garantizar $|R_M| < 10^{-(\text{digits}+6)}$ en precisión interna `work_bits = ceil((digits + 16) * log2(10))`.
     - Para $s = p/q$ no entero: extracción exacta de raíces $q$-ésimas enteras para las potencias perfectas $k = m^q$ y `_iroot` escalado en `CertifiedBall` para el resto (unificando y acelerando `_zeta32_euler_maclaurin_interval` de P13).
   - **Régimen 3 — Eje real negativo $s = -1/d$ ($d \in \mathbb{Z}_{\ge 2}$ de P9):**
     - Función dedicada `zeta_neg_reciprocal_interval(d: int, digits: int = 32) -> ExactInterval` (o parámetro en `zeta_interval` si `s < 0` y `s != -1, -2, ...` con advertencia documental obligatoria per [`AGENTS.md`](../../AGENTS.md#L63): regularización analítica de Euler–Maclaurin en el eje real negativo, completamente distinta de los ceros no triviales de la banda crítica).
   - **Oráculo obligatorio contra identidades clásicas $\pi^{2k} |B_{2k}|$:**
     - Test permanente verificando que para $k \in \{1, 2, \dots, 12\}$ y `digits` hasta `300`, `zeta_interval(2 * k, digits)` contiene exactamente a $(-1)^{k+1} \frac{(2\pi)^{2k} B_{2k}}{2(2k)!}$ calculado vía `pi_interval` y `_bernoulli_even(k)` en `ExactInterval` / `CertifiedBall`.
3. **`prime_zeta_interval(s: int, digits: int = 64) -> ExactInterval`:**
   - Implementa $P(s) = \sum_{k=1}^{K_{\max}} \frac{\mu(k)}{k} \ln \zeta(ks)$ + cola rigurosa $\frac{3}{(K_{\max}+1)(1-2^{-s})} 2^{-(K_{\max}+1)s}$ usando `zeta_interval`, logaritmo exacto en `CertifiedBall` (`2 * artanh((x-1)/(x+1))`) y `mobius`, reemplazando la rutina ad-hoc de P14.

#### D. Empaquetado PEP 621 / `pyproject.toml`, Tooling y CI

1. **Actualizaciones en [`pyproject.toml`](../../pyproject.toml):**
   - Declarar explícitamente `dependencies = []` (refuerzo documental de **ZERO dependencias obligatorias**).
   - Añadir `[tool.ruff]` y `[tool.ruff.lint]` resolviendo el punto transversal 5 de `00_RESUMEN_v6.md`:
     ```toml
     [tool.ruff]
     target-version = "py311"
     line-length = 100

     [tool.ruff.lint]
     select = ["E", "F", "W"]
     ignore = ["E501"]

     [tool.mypy]
     python_version = "3.11"
     strict = true
     ```
   - Verificar `MANIFEST.in` y añadir configuración reproducible de wheel (`SOURCE_DATE_EPOCH`, exclusión explícita de caches y artefactos locales).
2. **Correcciones estructurales en scripts y CI (derivadas de `00_RESUMEN_v6.md`):**
   - [`scripts/bibcheck.py`](../../scripts/bibcheck.py):
     - En `discover_files` (líneas 677–685) y `discover_manuscript_titles` (líneas 1323–1339), reemplazar `paper_dir.glob(ext)` por descubrimiento explícito recursivo sobre `paper*/` y `papers/*/` (`rglob` controlado), añadiendo un test de aserción en `tests/test_bibcheck.py` que falle si el conteo mínimo de manuscritos descubiertos decrece.
     - Migrar `scripts/bibcheck_allowlist.json` a un directorio particionado `scripts/bibcheck_allowlist.d/<bibkey>.json` fusionado dinámicamente por `bibcheck.py`, eliminando para siempre los conflictos de merge entre PRs de papers distintos (e.g. `Ma37` de P11 vs `Se43` de P13).
   - [`.github/workflows/ci.yml`](../../.github/workflows/ci.yml):
     - Fijar versiones reproducibles de `ruff` y `mypy`.
     - Extender los jobs `typecheck`, `verify-research`, `bibcheck` y `compile-papers` para descubrir dinámicamente `papers/*/` junto a `paper*/`.
     - Añadir job `reproducible-wheel` que construye la wheel dos veces con `SOURCE_DATE_EPOCH` fijado, verifica igualdad exacta de `sha256sum` de `.whl`, e instala en entorno virtual limpio sin extras verificando `import ceexp` y tests sin `gmpy2`/`numpy`/`mpmath`.

### 2.3 Contratos de API Públicos Nuevos/Actualizados (`v2.0.0`)

| Símbolo / Módulo | Firma resumida | Garantía |
| :--- | :--- | :--- |
| `ceexp.intervals.CertifiedBall` | `CertifiedBall(center: int, radius: int, prec_bits: int)` + `.from_fraction()`, `.from_exact_interval()`, `.pow_int()`, `.sqrt()`, `.iroot()`, `.to_exact_interval()` | `Exact` / `Certified` |
| `ceexp.intervals.zeta_interval` | `zeta_interval(s: int \| Fraction, digits: int = 64, *, cutoff: int \| None = None, em_terms: int \| None = None) -> ExactInterval` | `Certified` |
| `ceexp.intervals.prime_zeta_interval` | `prime_zeta_interval(s: int, digits: int = 64) -> ExactInterval` | `Certified` |
| `ceexp.intervals.zeta_neg_reciprocal_interval` | `zeta_neg_reciprocal_interval(d: int, digits: int = 32) -> ExactInterval` *(regularización eje real)* | `Certified` |
| `ceexp.intervals.EulerMaclaurinConfig` / `euler_maclaurin_sum` | Sumación certificada con cota de resto de orden $2M+2$ | `Certified` |
| `ceexp._backend.force_stdlib` | Basado en `contextvars.ContextVar` (thread-safe, retrocompatible) | `Testing utility` |

### 2.4 Plan de Tests y Benchmarks (`v2.0.0`)
- **Tests unitarios y propiedad (`tests/test_certified_ball.py`, `tests/test_zeta_interval.py`):**
  - `CertifiedBall`: 60,000+ casos adversariales aleatorios y de frontera (intervalos que cruzan $0$, bases negativas, exponentes $\pm$, raíces exactas e irracionales) comparados contra `ExactInterval` y `Fraction` pura.
  - `zeta_interval`: verificación contra $\zeta(2k)$ exacto en términos de $\pi^{2k}|B_{2k}|$ para $k=1\dots 12$ a 300 dígitos, contra $\zeta(3), \zeta(3/2), \zeta(-1/d)$ con `mpmath` opcional a 100+ dígitos, y paridad bit-a-bit `gmpy2` $\leftrightarrow$ `force_stdlib()`.
  - `slots=True` & memory test: aserción `not hasattr(obj, "__dict__")` en todas las clases con slots y verificación de `sys.getsizeof` + `tracemalloc` en bucles de $10^5$ instancias.
  - Thread-safety test: ejecución concurrente en `ThreadPoolExecutor` mezclando hilos con `force_stdlib()` y hilos por defecto comprobando cero contaminación cruzada.
  - Packaging test: verificación en CI de wheel reproducible (`sha256` idéntico entre builds) y 0 dependencias (`Requires-Dist` vacío).
- **Benchmarks objetivo `v2.0.0` (Intel i5-10300H o equivalente):**
  - `verify_geom_borwein.py` (usando `zeta_interval` en `CertifiedBall`): de **27.4 s** $\to$ **$\le 2.5$ s** ($\ge 10\times$ aceleración).
  - Aritmética intensiva `ExactInterval` (100k operaciones de serie): reducción de $\ge 40\%$ en tiempo y $\ge 50\%$ en pico `tracemalloc`.
  - `certify_interval` en `stdlib` ($N = 10^6$ dígitos de $\mathcal{C}$): $\ge 15\%$ mejora en CF/Lüroth y reducción de $\ge 20\%$ en picos de memoria en `profile_verify_breakdown.py`.

---

## 3. Fase `v3.0.0`: Motor Completo de Generadores y Operadores Matemáticos + Integración de los 14 Papers

### 3.1 Evolución Arquitectónica
`ceexp v3.0.0` transforma el paquete desde un conjunto de verificadores de expansiones y utilidades experimentales dispersas hacia un **motor matemático unificado de tres pilares**:

1. **Generación exacta (`ceexp.generators`)**: secuencias aritméticas, polinomiales y series convergentes parametrizadas sin aproximaciones `float64`.
2. **Transformación y análisis (`ceexp.operators`)**: operadores modulares normalizados, extractores $p$-ádicos, escaleras en $\mathrm{GL}_2$, sumas ciclotómicas, dinámicas de acarreo/$\Sigma\Delta$ y diagnósticos espectrales.
3. **Certificación y verificación (`ceexp.intervals`, `ceexp.expansions`, `ceexp.certificate`, `ceexp.verify`)**: consumo transparente por parte de los 14 manuscritos.

```mermaid
flowchart LR
    subgraph G["ceexp.generators"]
        G1["primes.py\nWheel sieve, SPF/Omega/mu/phi/lambda"]
        G2["almost_primes.py\nk-almost primes, LCM prefixes"]
        G3["recurrences.py\nMultFib, m-bonacci, Lucas, Chebyshev"]
        G4["carmichael.py\nChernick, Korselt 3-prime coprime"]
        G5["cyclotomic.py\nPhi_n(x) in Z[x], concat params"]
        G6["series_special.py\nDirichlet, Borwein sinc, concat brackets"]
    end

    subgraph O["ceexp.operators"]
        O1["modular.py\nN_b, N_b^(-1), N_b^[k], N_b^(1/2),\nN_b^(1/x), vectorial, F2 rank & polytopes"]
        O2["teichmuller.py\ng_b(n), Dirichlet sieve, Hensel lift,\nWieferich, discriminant bridge"]
        O3["gl2_ladder.py\nGL2(Z/p^2Z), Lucas (U_n, V_n) ladder,\nDickson D_n(x,1) mod m"]
        O4["cyclotomic_sums.py\nZ_cyc^(d), period M_d, CRT local L_q,\n1 + k*eta non-vanishing, star walks"]
        O5["carry_sigmadelta.py\nModel A/B m-root, phase-slips,\ncarry-locking, D* & KS"]
        O6["spectral.py\nRadix-2 FFT, 3D FFT, Welch (global mean),\nLevy prefix rate, Khinchin, GK chi2"]
    end

    subgraph V["14 Papers como Verifiers Ligeros"]
        P1_7["Papers 1..7\n(paper/ .. paper7/)"]
        P8_14["Papers 8..14\n(papers/*/)"]
    end

    G --> O
    G --> V
    O --> V
    G -->|"ExactInterval / CertifiedBall"| C["ceexp.expansions +\nceexp.certificate (schema v2)"]
    O -->|"ExactInterval / CertifiedBall"| C
    C --> V
```

### 3.2 Diseño del Paquete `ceexp.generators`

Estructura propuesta en `src/ceexp/generators/` (con `__init__.py` re-exportando la API estable y `__all__` estricto):

| Submódulo | Primitivas y Firmas Principales | Fuente / Paper(s) | Garantía |
| :--- | :--- | :--- | :--- |
| `primes.py` | `iter_primes(start=2)`, `primes_up_to(limit)`, `first_primes(count)`, `arithmetic_sieve(limit) -> ArithmeticSieve` (arrays `spf`, `omega`, `big_omega`, `mobius`, `phi`, `carmichael_lambda`, `radical`), `powerful_numbers_up_to(limit)`, `achilles_numbers_up_to(limit)`, `prime_gaps(limit)` | P1, P4, P6–P10, P12–P14 | `Exact` |
| `almost_primes.py` | `iter_k_almost_primes(k: int, *, start: int = 2)`, `first_k_almost_primes(k: int, count: int)`, `k_almost_primes_up_to(k: int, limit: int)`, `lcm_prefix_profile(seq: Sequence[int]) -> tuple[int, ...]` | P10, P14 | `Exact` |
| `recurrences.py` | `multiplicative_fibonacci(m1: int, m2: int, count: int, base: int = 10) -> MultFibResult` (retorna `m_k`, `lengths`, `cum_lengths`, `deltas`), `mbonacci_sequence(m: int, count: int)`, `lucas_sequence(count: int)`, `fibonacci_pair(n: int)`, `chebyshev_sequence(k: int, count: int)`, `order2_recurrence(k: int, sigma: int, count: int)` | P1, P2, P3, P6, P11, P14 | `Exact` |
| `carmichael.py` | `is_carmichael(n: int, factors: Sequence[tuple[int, int]] \| None = None) -> bool`, `chernick_number(k: int, order: int = 3) -> int`, `chernick_carmichael_candidates(k_max: int)`, `carmichael_3prime_up_to(limit: int, *, coprime_to: int \| None = None) -> list[tuple[int, int, int, int]]` | P8 (y corrección `gcd(b,n)=1` de v6) | `Exact` |
| `cyclotomic.py` | `cyclotomic_poly(n: int) -> IntPolynomial`, `cyclotomic_eval(n: int, b: int) -> int`, `cyclotomic_sequence(d_fn, count: int)`, `cyclotomic_residue_parameters(b: int, n_max: int)` | P2, P4, P9, P12 | `Exact` |
| `series_special.py` | `concatenation_interval(seq: Iterable[int], base: int, n_digits: int) -> ExactInterval`, `dirichlet_series_interval(coeff_fn, s: int \| Fraction, n_terms: int, tail_bound_fn, digits: int)`, `borwein_sinc_ratio(a_list: Sequence[int]) -> Fraction` *(branch-and-bound en sufijos)*, `borwein_corner_deficit(a_list: Sequence[int]) -> Fraction`, `borwein_first_crossing(seq: Iterable[int])` | P1, P2, P10, P11, P13, P14 | `Exact` / `Certified` |

**Detalles clave de diseño en `ceexp.generators`:**
- **`ArithmeticSieve` (`primes.py`):** utiliza `array('I')` / `bytearray` compacto en Python puro para calcular en una única pasada lineal/criba $O(N \log \log N)$ las funciones `spf(n)`, `mu(n)`, `omega(n)` ($\omega$), `big_omega(n)` ($\Omega$), `phi(n)` ($\varphi$) y `carmichael_lambda(n)` ($\lambda$) sin objetos `dict` por entero.
- **`carmichael_3prime_up_to(..., coprime_to=b)` (`carmichael.py`):** aplica de fábrica el filtro estricto $\gcd(b, n) = 1$ (resolviendo el hallazgo `v6` en P8 donde `b=7, n=2821` violaba la hipótesis del teorema).
- **`borwein_sinc_ratio` (`series_special.py`):** usa `ExactInterval` / `Fraction` puro con poda por suma de sufijos (como en `verify_geom_borwein.py`), verificando exactamente la condición de cruce de esquina $\sum a_k^{-1} > 1 \ge \sum a_k^{-1} - 2 a_{\max}^{-1}$.

### 3.3 Diseño del Paquete `ceexp.operators`

Promoción y unificación de `ceexp.experimental.{modular_residues, rootchains}` y de los operadores distribuidos en P7–P14 en `src/ceexp/operators/`:

1. **`ceexp.operators.modular`** (promoción desde `ceexp.experimental.modular_residues`):
   - Mantiene y optimiza `modular_residue_operator` ($N_b(n)$), `inverse_modular_residue` ($N_b^{(-1)}(n)$), `kth_power_modular_residue` ($N_b^{[k]}(n)$), `half_modular_residue` ($N_b^{(1/2)}(n)$), `fractional_modular_residue` ($N_b^{(1/x)}(n)$), `partial_modular_residue` ($\mathbf{N}_{\mathbf{b}}^{(\star)}(n)$), `fractional_linear_residue`, `power_residue`, `bivariate_residue`, `iterated_inverse_residue`, `is_full_product_lattice`, `hypercube_corner_rank`.
   - **Nuevo:** `cut_polytope_corner_volume(bases: Sequence[int]) -> Fraction` y `hypercube_corner_law(rank, dim)` (P14), conectando el rango $\mathbb{F}_2$ con los volúmenes exactos de politopos de corte y semihipercubos.
   - **Nuevo:** `ord_mod_prime_power(b: int, p: int, e: int) -> int` y evaluador de conservación de residuos en potencias primas $N_b^{[k]}(p^r)$ / $v_p$ (P12).

2. **`ceexp.operators.teichmuller`** (unificación de P8 + `intervals.py`):
   - `mobius_residue_antisequence(b: int, n: int) -> int` (puntual, vía factorización cacheada) y **`mobius_residue_antisequence_range(b: int, limit: int) -> list[int]`** (convolución de Dirichlet cribada en $O(N \log N)$ para barridos hasta $N = 10^6+$ en milisegundos, en lugar de $O(N\sqrt{N})$).
   - `teichmuller_lift(b: int, p: int, precision: int) -> int` (elevación cuadrática de Hensel), `teichmuller_digits(b: int, p: int, count: int)`, `teichmuller_real_interval`, `is_wieferich_prime`, `discriminant_bridge(C: int, p: int)`.
   - **Nuevo:** `wieferich_quotient(b: int, p: int) -> int` ($q_p(b) = (b^{p-1} - 1)/p \bmod p$, equivalente a $d_1(b, p)$ vía $g_b(p^2)$) y `teichmuller_complementarity_pair(b: int, p: int)` (P8).

3. **`ceexp.operators.gl2_ladder`** (unificación de P7 y P12):
   - `mat2_mul_mod(a, b, mod)`, `mat2_pow_mod(matrix, exp, mod)` en $\mathrm{GL}_2(\mathbb{Z}/m\mathbb{Z})$ incluyendo explícitamente $m = p$ y $m = p^2$.
   - **`lucas_doubling_ladder(P: int, Q: int, n: int, mod: int) -> tuple[int, int]`**: escalera binaria escalar $O(\log n)$ para $(U_n(P, Q), V_n(P, Q)) \bmod m$ (generalizando `_dickson_first_kind_mod` de P7 y `lucas_uv_binary` de P12).
   - `matrix_residue_gl2(matrix, p, alpha=..., *, power_modulus: int = 1, use_p_plus_1=False)`: soporta módulo $p^e$ ($e=1$ P7, $e=2$ P12) con **clasificación de cocientes de Fermat–Lucas matriciales** (`matrix_fermat_quotient(matrix, p)` devolviendo $(M^{p-(\Delta/p)} - I)/p \bmod p$ y su rango/traza en $\mathfrak{gl}_2(\mathbb{F}_p)$).
   - `dickson_first_kind_mod(n: int, x: int, mod: int) -> int`.

4. **`ceexp.operators.cyclotomic_sums`** (absorción exacta de P9):
   - `polygonal_phase(d: int, m: int) -> Fraction`: $\Phi_d(m) \pmod 1$.
   - `cyclotomic_minimal_period(d: int) -> int`: cálculo exacto de $M_d$ ($2R$ para $d$ par; $R/2$ o $R$ para $d$ impar).
   - `cyclotomic_local_factors(d: int) -> CyclotomicCRTDecomposition`: factorización CRT exacta $S_n = S_{\mathrm{even}}(2^a) \prod_{q^e \parallel u} L_q$ con extracción de $(k_q, \eta_q)$ por LTE verificando $L_q = q^{e-1}(1 + k_q \eta_q) \neq 0$ (cierre incondicional de `thm:trichotomy(3)` de P9).
   - `cyclotomic_sum_interval(d: int, *, prec_bits: int = 128) -> tuple[CertifiedBall, CertifiedBall]` (y versión compleja float opcional para visualización) evaluando $Z_{\mathrm{cyc}}^{(d)} = \sum_{m=0}^{M_d - 1} e^{2\pi i \Phi_d(m)}$ con cotas certificadas, más `droot_star_walk(d: int, n_steps: int)`.

5. **`ceexp.operators.carry_sigmadelta`** (unificación de P6, P9 y P13 + `experimental/rootchains.py`):
   - `certified_root_chain` (Model A y Model B, $m$-th roots `nth_root_chain`), `quadratic_unit_expansions`, `quad_rational_interval`, `fibonacci_triple_residual`.
   - **Nuevo:** `sigmadelta_exact_chain(u_balls: Sequence[CertifiedBall], base: int = 1, r0: Fraction = Fraction(0)) -> SigmaDeltaResult` (simulación exacta en punto fijo entero con guarda certificada en bits, evitando la deriva de `run_carry_chain_float` de P9).
   - **Nuevo:** `detect_phase_slips(primes_or_values, base: int = 2, *, guard_bits: int = 96)` y `carry_locking_spectrum(...)` (P13: detección certificada de *phase-slips* en huecos de primos y contraste entre números poderosos y de Aquiles).

6. **`ceexp.operators.spectral`** (unificación de P9 y P14 `antirandom_table.py`):
   - `radix2_fft(x: Sequence[complex]) -> list[complex]` (Cooley–Tukey iterativo puro-stdlib; dispatch opcional a `numpy.fft` cuando `numpy` está instalado si `exact_stdlib=False`, con paridad $\le 10^{-11}$).
   - `welch_psd_binned(signal, *, seg_len: int = 4096, hop: int = 2048, n_bins: int = 20, detrend: str = "global_mean", window: str = "hann") -> WelchResult`:
     - **Contrato crítico (lección `P09_v6.md` §2.3):** el valor por defecto `detrend="global_mean"` resta la media global de toda la señal **antes** del ventaneo Hann (evitando el término de fuga $O(1)$ por telescopaje de $\sum e_k$ que destruye la pendiente $\omega^2$ en los primeros bines). Se documenta explícitamente frente a `detrend="segment_mean"`.
   - `fft3d_peak_to_mean(samples: Sequence[float], grid: int = 32) -> float` (detector de hiperplanos tipo RANDU de P14).
   - `star_discrepancy(xs)`, `ks_uniform(xs)`, `sample_autocorrelation(xs, max_lag)`, `nonoverlapping_window_variance(xs, window_size)` (P9).
   - `levy_prefix_rate(terms: Sequence[int], q_denoms: Sequence[int] | None = None, prefix_fraction: float = 0.5)` (tasa **no circular** sobre prefijo $k \le n/2$, lección `P14_v6.md` §2.5), `khinchin_geometric_mean(terms)`, `gauss_kuzmin_chi2(terms)`.
   - **Etiqueta de garantía uniforme en `spectral.py`:** `Heuristic` para transformadas `float64` / `complex128`, `Exact` para histogramas y estadísticos racionales puros.

### 3.4 Plan de Integración de los 14 Papers como Verificadores Ligeros

> **Principio de Integridad de Oráculos ([`AGENTS.md`](../../AGENTS.md#L42-L44) & [`ADR-0003`](../adrs/0003-puertas-de-calidad-ci-cd-y-oraculos-exactos.md)):**
> Convertir los 14 papers en consumidores ligeros **no** significa destruir la verificación independiente. Cada `verify_*.py` separa limpiamente:
> 1. **Cuerpo de Verificación de Teoremas y Manifiestos:** consume directamente `ceexp.generators`, `ceexp.operators`, `ceexp.intervals` (`zeta_interval`, `ExactInterval`, `CertifiedBall`), `ceexp.expansions` y `ceexp.certificate`.
> 2. **Bloque Oráculo Independiente (`oracle_*`):** un bloque autocontenido de $\sim 40$–$100$ líneas usando únicamente `Fraction`, `int` y `math.isqrt` sin importar internos de `ceexp`, que valida diferencialmente las tablas críticas y certificados del paper en ambos backends (`default` y `force_stdlib()`).
> 3. **Aserción de Sincronización Documental (`README` $\leftrightarrow$ `.tex` $\leftrightarrow$ `manifest.json`):** helper compartido `ceexp.verify.verify_manifest_and_readme(...)` verificando hashes SHA-256 reales de todos los archivos comprometidos y cifras derivadas (cerrando el punto transversal 7 de `00_RESUMEN_v6.md`).

| Paper | Directorio / Script Verifier | Código Duplicado Actual a Eliminar | APIs de `ceexp v3.0.0` que Consumirá | Reducción Estimada de Verifier |
| :--- | :--- | :--- | :--- | :--- |
| **P1** | [`paper/`](../../paper/make_numbers.py) (`make_numbers.py`, `make_figures.py`) | Cribas locales, `_ks_exp1`, helpers de dígitos base-$b$ y residuos | `ceexp.generators.primes`, `ceexp.operators.modular`, `ceexp.operators.spectral.ks_uniform` | ~35% |
| **P2** | [`paper2/`](../../paper2/make_figures.py) (`make_figures.py` + `tests/test_paper2_theorems.py`) | Generadores $m$-bonacci, cálculo local $\chi^2$ de bloques y concatenaciones | `ceexp.generators.recurrences.mbonacci_sequence`, `ceexp.laurent`, `ceexp.generators.series_special.concatenation_interval` | ~40% |
| **P3** | [`paper3/verify_paper3.py`](../../paper3/verify_paper3.py) (~2,930 LOC) | Aritmética cuadrática (`_quad_inv_params`, `quad_ceil_inv`, `luroth_quad_exact`), `_tau`, `_divisors`, series `sin`/`sinh`/`arctan`/`tanh` en `Fraction`, polinomios | `ceexp.operators.carry_sigmadelta.quadratic_unit_expansions`, `ceexp.algebraic.IntPolynomial`, `ceexp.generators.primes`, `ceexp.intervals.CertifiedBall` *(mantiene `_ora_*` como oráculo)* | ~45% |
| **P4** | [`paper4/verify_paper4.py`](../../paper4/verify_paper4.py) (~1,945 LOC) | `sieve_primes`, `sieve_lpf`, `split_b_smooth`, `euler_phi`, `mult_order`, `ks_uniform`, `sample_autocorr`, `prime_concat_residues` | `ceexp.generators.primes.arithmetic_sieve`, `ceexp.generators.cyclotomic`, `ceexp.residue`, `ceexp.operators.spectral` | ~50% |
| **P5 (JOSS)** | [`paper/reproduce_joss_table.py`](../../paper/reproduce_joss_table.py), [`reproduce_applications.py`](../../paper/reproduce_applications.py), [`benchmark_comparison.py`](../../paper/benchmark_comparison.py) | `sha256_terms` ad-hoc, helpers de dígitos/tablas repetidos | `ceexp.certificate._compute_terms_sha256` (o helper público `terms_sha256`), `ceexp.verify`, `ceexp.benchmark` | ~20% |
| **P6** | [`paper6/verify_paper6.py`](../../paper6/verify_paper6.py) (~1,975 LOC) | `_zimm_sqrtrem`, `_iroot3`, `floor_quad`/`ceil_quad`, `run_certified_model_a/b`, `discrepancy`, `autocorr`, `fibonacci_full`, `kbonacci_positive` | `ceexp.operators.carry_sigmadelta`, `ceexp.generators.recurrences`, `ceexp.operators.spectral` *(mantiene `verify_independent_model_ab_oracle`)* | ~55% |
| **P7** | [`paper7/verify_paper7.py`](../../paper7/verify_paper7.py) (~1,200 LOC) | `sieve_primes`, `sieve_lpf`, `euler_phi`, `mult_order`, `_dickson_d1_mod`, `_fp2_pow_t`, `f2_rank_and_allowed_corners`, operadores modulares locales | `ceexp.generators.primes.arithmetic_sieve`, `ceexp.operators.modular`, `ceexp.operators.gl2_ladder`, `ceexp.operators.teichmuller.discriminant_bridge` | ~60% |
| **P8** | `papers/mobius-teichmuller-anti-sequences/verify_paper8.py` (~1,460 LOC) | `sieve_primes_mu_spf`, `hensel_teichmuller`, `compute_g_all`, `is_carmichael`, `uniform_ks_stat`, `f_std`/`f_inv`/`f_kth`/`f_half` | `ceexp.operators.teichmuller` (`mobius_residue_antisequence_range`, `teichmuller_lift`), `ceexp.generators.carmichael` (`carmichael_3prime_up_to`, `chernick_number`), `ceexp.operators.modular`, `ceexp.operators.spectral` | ~55% |
| **P9** | `papers/sigmadelta-hyperuniformity-droot-stars/verify_paper9.py` (~1,580 LOC) | `iroot`, `radical`, `radix2_fft`, `welch_psd_binned`, `nonoverlapping_window_var`, `poly_P_d_coeffs`, `zeta_neg_inv_d_stdlib`, simulación `carry_chain` | `ceexp.operators.spectral.welch_psd_binned`, `ceexp.operators.cyclotomic_sums` (`cyclotomic_local_factors`, `droot_star_walk`), `ceexp.intervals.zeta_neg_reciprocal_interval`, `ceexp.operators.carry_sigmadelta.sigmadelta_exact_chain` | ~60% |
| **P10** | `papers/almost-prime-expansions-and-lcm-extinction/verify_almost_primes.py` (~1,985 LOC) | `_sieve_spf_and_omega`, `_first_k_almost_primes`, `_DI`/`_CI` intervalo decimal, `_poly_*`, `_concat_interval` | `ceexp.generators.almost_primes`, `ceexp.intervals.CertifiedBall`, `ceexp.algebraic.IntPolynomial`, `ceexp.generators.series_special.concatenation_interval` *(mantiene `oracle_*` puro)* | ~55% |
| **P11** | `papers/multiplicative-fibonacci-concatenations/verify_mult_fib.py` (~1,250 LOC) | `fib`, `prime_factors`, `exact_base_length`, `compute_sequence_data`, `oracle_cf_interval` duplicado para tablas de producción | `ceexp.generators.recurrences.multiplicative_fibonacci`, `ceexp.generators.series_special.concatenation_interval`, `ceexp.operators.modular`, `ceexp.operators.carry_sigmadelta` *(certificación de wrap en `CertifiedBall`)* | ~45% |
| **P12** | `papers/prime-power-residue-conservation/verify_prime_power_residues.py` (~1,625 LOC) | `primes_up_to`, `factorize`, `carmichael_lambda`, `ord_mod_pe`, `mat2_mul`/`mat2_pow`, `lucas_uv_binary`, `gen_powerful`, `n_std`/`n_inv`/`n_kth`/`n_half` | `ceexp.generators.primes.arithmetic_sieve`, `ceexp.operators.gl2_ladder` (`mat2_pow_mod`, `lucas_doubling_ladder`), `ceexp.operators.modular` (`ord_mod_prime_power`), `ceexp.verify.verify_manifest_and_readme` | ~60% |
| **P13** | `papers/prime-gap-root-carry-locking/verify_root_carry_locking.py` (~1,080 LOC) | `sieve_primes`, `sieve_squarefree`, `gen_powerful_up_to`, `_bernoulli_numbers`, `_zeta3_euler_maclaurin_interval`, `_zeta32_euler_maclaurin_interval`, `run_model_a/b_exact` | `ceexp.intervals.zeta_interval`, `ceexp.generators.primes`, `ceexp.operators.carry_sigmadelta` (`certified_root_chain`, `detect_phase_slips`), `ceexp.operators.spectral` | ~65% |
| **P14** | `papers/polytope-volumes-borwein-integrals-and-polygon-locking/` (`verify_geom_borwein.py` ~1,735 LOC + `antirandom_table.py` ~480 LOC) | `DecimalInterval`, `decimal_pi_interval`, `decimal_ln_interval`, `build_bernoulli`, `decimal_zeta_interval`, `prime_zeta_interval`, `exact_borwein_ratio`, `_fft_1d_radix2`, `fft3d_peak_to_mean`, `generate_powerful_and_achilles` | `ceexp.intervals` (`CertifiedBall`, `zeta_interval`, `prime_zeta_interval`, `pi_interval`), `ceexp.generators.series_special.borwein_sinc_ratio`, `ceexp.operators.modular.cut_polytope_corner_volume`, `ceexp.operators.spectral` (`fft3d_peak_to_mean`, `levy_prefix_rate`, `khinchin_geometric_mean`, `gauss_kuzmin_chi2`) | ~70% |

### 3.5 Plan de Tests y Benchmarks (`v3.0.0`)
- **Tests de integración cruzada (`tests/test_v3_cross_papers.py`):**
  - Validar que cada uno de los 14 `verify_*.py` pasa bit-a-bit contra los hashes SHA-256 de sus JSONs/manifests archivados (`paper*_certificates.json`) antes y después de la refactorización a `ceexp v3.0.0`, en **ambos** backends (`default` y `force_stdlib()`).
  - Validar las propiedades algebro-aritméticas de cada módulo nuevo:
    - $\Phi_n(x)$ (`cyclotomic_poly`): identidad $x^n - 1 = \prod_{d \mid n} \Phi_d(x)$ e irreducibilidad/grado $\varphi(n)$.
    - `lucas_doubling_ladder` vs `mat2_pow_mod` sobre $10^4$ primos $p$ y módulos $p^2$.
    - `cyclotomic_local_factors(d)`: verificación CRT y $|1 + k_q \eta_q| > 0$ para todo $d$ impar $3 \le d \le 2001$.
    - `welch_psd_binned`: paridad de los 40 puntos, $R^2_{\log}$ y pendiente $\alpha$ de P9 contra el oráculo independiente de punto fijo $2^{-96}$.
- **Benchmarks objetivo `v3.0.0`:**
  - Tiempo total de ejecución de los **14 verifiers combinados** en CI (stdlib): $\le 35\text{ s}$ (con P14 $\le 2.5\text{ s}$, P9 $\le 4.5\text{ s}$, P8 $\le 1.5\text{ s}$, P11/P12 $\le 3.5\text{ s}$).
  - Barrido Carmichael $3$-primo coprimo (`carmichael_3prime_up_to`) hasta $10^9$ en $< 3\text{ s}$ en Python puro; `mobius_residue_antisequence_range(2, 1_000_000)` en $< 1.5\text{ s}$.

---

## 4. Fase `v3.x -> v4.0`: Optimización Post-3.0 y Migración a Rust (`PyO3` / `maturin` + `rayon`)

### 4.1 Subfase `v3.x` — Optimización Algorítmica Pre-Rust (Streaming & Precision Lifting)
Antes de cruzar la frontera FFI hacia Rust, se completan tres optimizaciones algorítmicas en Python que definen el protocolo binario/streaming que heredará `ceexp_core`:
1. **Streaming perezoso de dígitos (`DigitStream` / chunked buffer):** evitar materializar strings completos de $10^7$–$10^8$ dígitos en memoria para `copeland_erdos_digits` / `concatenation_digits` cuando `max_terms` está acotado o cuando el motor consume bloques binarios.
2. **Precision Lifting incremental (`IntervalCheckpoint`):** guardar el estado reducido de composición afín `(lo, hi, d, composed_map)` o matriz unimodular $2\times 2$ tras agotar un presupuesto de $N_1$ dígitos, permitiendo refinar hasta $N_2 > N_1$ dígitos aplicando directamente la matriz acumulada al intervalo refinado sin recalcular el prefijo ya certificado.
3. **Calibración de Half-GCD unificado y buffer de salida compacto (`array('q')` / chunked bytes):** reducir el costo `int(mpz)` + `list[int]` observado en [`profile_luroth_cf.py`](../../benchmarks/profile_luroth_cf.py#L145-L166) emitiendo bloques de términos pequeños directamente en `array('Q')` cuando todos quepan en 64 bits antes de materializar tuplas Python si se solicita streaming.

### 4.2 Arquitectura del Workspace Rust (`rust/ceexp_core` + `rust/ceexp_py`)

Se añade un workspace Cargo opcional bajo `rust/` que NO rompe `pip install ceexp` puro:

```text
copeland-erdos-expansions/
├── pyproject.toml                  # paquete principal ceexp (pure Python, ZERO deps obligatorias)
├── src/ceexp/                      # implementación canónica Python + selector _backend
└── rust/
    ├── Cargo.toml                  # workspace Cargo
    ├── ceexp_core/                 # crate puro Rust (ZERO dependencia de Python)
    │   ├── Cargo.toml
    │   ├── benches/                # criterion benchmarks
    │   ├── fuzz/                   # cargo-fuzz (libFuzzer targets)
    │   └── src/
    │       ├── lib.rs
    │       ├── bigint.rs           # abstracción BigInt + pool de limbs
    │       ├── ball.rs             # CertifiedBall en limbs nativos
    │       ├── expansions.rs       # Engel, Pierce, Luroth, CF Half-GCD, Greedy
    │       ├── certificate.rs      # streaming terms_sha256 & interval_sha256
    │       ├── sieve.rs            # wheel-210 segmented sieve + ArithmeticSieve (rayon)
    │       ├── modular.rs          # Montgomery/Barrett, N_b^[k], GL2(Z/p^2Z), Lucas ladder
    │       ├── teichmuller.rs      # g_b(n) Dirichlet sieve, Hensel quadratic lift
    │       ├── rootchains.rs       # Model A/B exact carry chains, iroot
    │       └── zeta.rs             # Euler-Maclaurin en CertifiedBall multi-limb
    └── ceexp_py/                   # crate PyO3 + maturin -> wheel `ceexp_core` (abi3-py311)
        ├── pyproject.toml          # [build-system] maturin
        └── src/
            ├── lib.rs              # #[pymodule] _ceexp_core
            ├── batch.rs            # py.detach + rayon::par_iter() sobre buffers zero-copy
            └── conversions.rs      # PyBytes / PyBuffer -> &[u8] sin copia; Limb <-> PyLong
```

#### Decisión Arquitectónica sobre Aritmética Multi-Limb (`ADR-0006` propuesto)

| Opción de Crate | Licencia | Dependencia C externa | Rendimiento Asintótico | Compatibilidad con ASM `v5.0` | Veredicto |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`rug`** (`gmp-mpfr-sys`) | LGPL-3.0 | Sí (`libgmp`, complejo en Windows/macOS arm64) | Máximo (GMP ASM) | Baja (opaco tras C FFI) | Solo benchmark de referencia en `dev` |
| **`malachite`** | LGPL-3.0 | No (100% Rust puro) | Muy alto (Toom-Cook + Schönhage–Strassen) | Media (requiere envolver/bifurcar si es estático MIT) | Candidato fuerte si `ceexp-native` publica notice LGPL-3.0 |
| **`dashu-int` / `ibig`** | MIT / Apache-2.0 | No (100% Rust puro) | Alto (Karatsuba + Burnikel–Ziegler) | Alta | Bueno como bootstrap MIT en `v4.0-alpha` |
| **`ceexp_limb` (propio MIT) + puente a `malachite` tras `trait`** | **MIT** | **No (100% Rust puro)** | **Control total Karatsuba/Toom-3/Lehmer** | **Máxima (acceso directo a `Vec<u64>` en `asm!`)** | **Recomendado** tras `trait LimbOps`: permite evaluar `malachite` en `v4.0` y conectar kernels `asm!` propios en `v5.0` manteniendo licencia MIT pura |

### 4.3 Eliminación del GIL, Paralelismo `rayon` y Zero-Copy

1. **Liberación del GIL (`py.detach` / `allow_threads`):**
   - Toda llamada pesada en `ceexp_py` copia o toma vista inmutable (`PyBuffer` / `&[u8]` sobre `bytes`/`bytearray`/`str` ASCII validado) y entra inmediatamente en `py.detach(|| ...)`, permitiendo que múltiples hilos Python o el runtime de `rayon` ejecuten en todos los núcleos físicos sin contención del GIL ni spawning de procesos.
2. **Reemplazo interno de `ProcessPoolExecutor` en `certify_batch`:**
   - Cuando el backend `rust` está activo, `certify_batch(tasks, max_workers=...)` despacha directamente al pool `rayon::ThreadPoolBuilder::new().num_threads(w)` compartiendo referencias `&[u8]` de solo lectura.
   - **Impacto:** el overhead fijo de `~12–13 ms` de `ProcessPoolExecutor` desaparece (`< 50 µs` de dispatch), haciendo rentable el paralelismo incluso en lotes medianos de $10^3$–$10^4$ dígitos y escalando linealmente con el número de núcleos en $10^5$–$10^7$ dígitos.
3. **Paralelismo intra-algoritmo determinista:**
   - Criba segmentada paralela (segmentos de 256 KiB independientes recolectados en orden estricto de índice).
   - Barridos de operadores modulares (`mobius_residue_antisequence_range`, búsqueda de Carmichael hasta $10^{12}$, evaluación $\mathrm{GL}_2(\mathbb{Z}/p^2\mathbb{Z})$ hasta $10^9$).
   - Composición paralela por árbol binario de matrices $2\times 2$ en Half-GCD y cálculo paralelo de `certify_decimal_maps` sobre los 5 mapas simultáneamente compartiendo el `BigInt` parseado una sola vez (zero-copy `Arc<BigInt>`).

### 4.4 Empaquetado Dual y Fallback Sin Fricción
- El paquete principal `ceexp` mantiene `dependencies = []` (wheel `py3-none-any.whl`).
- El paquete nativo `ceexp-core` (instalable vía `pip install "ceexp[native]"`) compila ruedas `abi3-py311` mediante `maturin` para:
  - `manylinux_2_28_x86_64`, `manylinux_2_28_aarch64`, `musllinux_1_2_x86_64`
  - `macosx_11_0_arm64`, `macosx_10_12_x86_64`
  - `win_amd64`
- [`ceexp._backend`](../../src/ceexp/_backend.py) añade `HAS_RUST`, `force_backend(name: Literal["auto", "rust", "gmpy2", "stdlib"])` (además de mantener `force_stdlib()`). Si `ceexp-core` no está instalado o falla la carga binaria, degrada silenciosamente a `gmpy2` o `stdlib`.

### 4.5 Fuzzing Diferencial Bit-a-Bit contra `force_stdlib()`
Toda función portada a Rust debe superar **tres niveles de fuzzing diferencial** antes de pasar a `qa`:
1. **`proptest` + `cargo-fuzz` en `ceexp_core`:**
   - Targets de fuzzing: `fuzz_parse_digits`, `fuzz_halfgcd_cf`, `fuzz_affine_engel_pierce_luroth`, `fuzz_greedy_interval`, `fuzz_certified_ball`, `fuzz_terms_sha256`, `fuzz_gl2_lucas_ladder`.
   - Oráculo cruzado en Rust (`dev-dependency` `rug`) + invariantes algebraicos (ej. reconstrucción Horner de términos siempre contenida o consistente con el cilindro $[L, U]$).
2. **Fuzzing diferencial Python (`Hypothesis` + `atheris`):**
   - Comparación obligatoria **triple backend** (`rust` == `gmpy2` == `force_stdlib()`) verificando igualdad exacta de:
     - `cert.terms` (tupla entera completa),
     - `chain.carries` (cadenas de acarreo `Model A`/`B`),
     - `cert.terms_sha256` e `interval_sha256`,
     - `verify_certificate(cert, strict_maximal=True).status == "OK"`,
     - `ceexp.generators` y `ceexp.operators` (`g_b(n)`, `teichmuller_lift`, `gl2`, `zeta_interval`).
3. **Liouville & Boundary Fuzz Gate:**
   - Inyección permanente de sumas parciales de Liouville ($\sum 10^{-k!}$), fronteras diádicas/decimales ($1 - 10^{-N}$, $1/2 \pm \varepsilon$), unidades cuadráticas $t^2 - C t + 1 = 0$ y cocientes parciales gigantes ($> 10^5$ dígitos).

---

## 5. Fase `v5.0`: Kernels Críticos en Ensamblador Puro (`x86_64` AVX2/AVX-512 + `aarch64` NEON)

### 5.1 Arquitectura de Aislamiento Seguro, Dispatch Runtime y Verificación

```mermaid
flowchart TD
    CALL["ceexp_core (Safe Rust API)"] --> GATE{"Tamano >= umbral\n(ej. limbs >= 4)?"}
    GATE -->|"No"| SCALAR["Rust Escalar Seguro\n(100% safe, portable)"]
    GATE -->|"Si"| DISPATCH["Tabla de Despacho OnceLock\n(CPUID / getauxval al inicio)"]

    DISPATCH -->|"x86_64: avx512ifma + bmi2 + adx"| K512["Kernel x86_64 AVX-512IFMA\n+ mulx/adox/adcx (asm!)"]
    DISPATCH -->|"x86_64: avx2 + bmi2 + adx"| K256["Kernel x86_64 AVX2\n+ mulx/adox/adcx (asm!)"]
    DISPATCH -->|"aarch64: neon (+ sha2)"| KNEON["Kernel aarch64 NEON\n+ mul/umulh/adds/adcs (asm!)"]
    DISPATCH -->|"Hardware antiguo / QEMU fallback"| SCALAR

    K512 --> WRAP["Wrapper unsafe minimo (< 80 LOC)\nInvariantes: len, alineacion, no-aliasing"]
    K256 --> WRAP
    KNEON --> WRAP
    WRAP -->|"Precondicion no cumplida o test parity"| SCALAR
```

**Reglas inquebrantables de seguridad para `v5.0`:**
1. **Dispatch en tiempo de ejecución obligatorio:** compilación con target base portable (`x86_64`, `aarch64`) y detección dinámica vía `std::is_x86_feature_detected!` (`"bmi2"`, `"adx"`, `"avx2"`, `"avx512ifma"`, `"avx512vl"`, `"sha"`) y `std::arch::is_aarch64_feature_detected!` (`"neon"`, `"sha2"`). Nunca depender de `-C target-cpu=native` en ruedas distribuibles.
2. **Envoltorio mínimo `unsafe` con pruebas exhaustivas de bordes:** cada archivo en `rust/ceexp_core/src/arch/{x86_64,aarch64}/` contiene exclusivamente el bucle caliente en `core::arch::asm!` junto a una versión espejo de referencia en Rust seguro en el mismo módulo, ejecutando `debug_assert!` en builds de prueba para verificar equivalencia bit-a-bit contra el modelo escalar.
3. **Verificación de memoria y multi-arquitectura:** `cargo miri test` sobre toda la ruta escalar y lógica de punteros/slices; `AddressSanitizer` + pruebas en `QEMU` (`qemu-aarch64` y `qemu-x86_64` con máscaras `-cpu` degradando `avx512ifma`/`adx`/`bmi2` para ejercitar todas las ramas de fallback).

### 5.2 Kernels Críticos Seleccionados por Perfilado

| Kernel | Operaciones Aceleradas | Implementación `x86_64` | Implementación `aarch64` | Módulo Rust / Impacto |
| :--- | :--- | :--- | :--- | :--- |
| **1. Multi-Limb `addmul_1` / `mul_basecase`** | Multiplicación y resta escalada en Karatsuba/Toom-3, `CertifiedBall`, conversión base-$b$ | Bucle desenrollado 4x con **`mulx`** + cadena dual **`adcx`** / **`adox`** (zero flag stall); variante **AVX-512IFMA** (`vpmadd52luq` / `vpmadd52huq`) en base $2^{52}$ para basecase medio | Bucle `mul` + `umulh` + `adds`/`adcs` con desenrollado 4x y prefetch L1; NEON `vmull`/`umlal` para ventanas de 32/64 bits | `arch/*/mul_limbs.rs` (acelera CF, Lüroth, Engel, Pierce, `CertifiedBall` y `zeta_interval`) |
| **2. Paso Matricial $2\times 2$ Half-GCD (Lehmer)** | Cocientes de Lehmer sobre los 2 limbs superiores de `[lo_n/lo_d, hi_n/hi_d]` y aplicación simultánea `mat2 * vec` | `lehmer_step_2x2` en registros `u64` con actualización branchless (`cmov`); aplicación vectorizada **AVX2/AVX-512** de $(a X + b Y,\; c X + d Y)$ en una sola pasada de caché | `lehmer_step_2x2` con `csel` sin saltos; aplicación **NEON** sobre pares de limbs contiguos | `arch/*/halfgcd.rs` (acelera CF a $10^7$–$10^8+$ dígitos y `simplest_rational_between`) |
| **3. Reducción Montgomery / Barrett Modular** | $N_b^{[k]}(n)$, pruebas Wieferich $b^{p-1} \bmod p^2$, $\mathrm{GL}_2(\mathbb{Z}/p^2\mathbb{Z})$, escalera de Lucas, `legendre_bitstream` | CIOS Montgomery 1-limb (`u64`) y 2-limb (`u128` para $p^2$) con `mulx`/`adox`/`adcx`; **Batch Barrett SIMD** (4x `u64` en AVX2, 8x `u64` en AVX-512) | CIOS Montgomery `mul`/`umulh`/`adds`/`adcs`; **Batch Barrett NEON** (2x `u64` en paralelo + vectorización de residuos mod 8/12/40) | `arch/*/mod_arith.rs` (acelera barridos Carmichael $10^{12}$ y P7/P8/P12) |
| **4. Parseo Decimal SIMD y SHA-256 Hardware** | Validación ASCII `'0'..'9'`, empaquetado a limbs $10^{9}/10^{18}$ y `_compute_terms_sha256` | Validación `'0'..'9'` + packing SIMD en **AVX2** (`vpaddb`, `vpcmpgtb`, `vpmaddubsw`, `vpmaddwd`); **SHA-NI** (`sha256rnds2`, `sha256msg1/2`) | Validación y packing **NEON** (`vcgt`, `vand`, `vpaddl`); **ARMv8 Crypto** (`sha256h`, `sha256h2`, `sha256su0/1`) | `arch/*/radix_sha.rs` (elimina el cuello de parsing y hashing en certificados $10^7$–$10^8$ dígitos) |

### 5.3 Plan de Limpieza Total de Código Muerto (Dead-Code Elimination `v3.0 -> v5.0`)

Para evitar deuda técnica y divergencia entre backends durante la transición hacia `v5.0`, se aplica una política de poda en tres oleadas:

1. **En `v2.0.0` (Deprecación formal con advertencias activas en CI `-W error::DeprecationWarning:ceexp`):**
   - Mantener temporalmente `ceexp.expansions.certified()` (ya deprecada) y `ceexp.constant.unlimited_int_digits()` (ya deprecada), marcando fecha de retiro en `v3.0.0`.
   - Deprecar `ceexp.rootchains` como shim redundante y `ceexp.experimental.{modular_residues, rootchains}` como rutas legacy una vez estabilizado `ceexp.operators`.
2. **En `v3.0.0` (Consolidación de los 14 papers y retiro de duplicados):**
   - Retirar `certified()`, `unlimited_int_digits()` y el alias legacy `nico_leon_series` (previa confirmación con el autor según [`AGENTS.md`](../../AGENTS.md#L11) o manteniendo alias mínimo documentado si se requiere compatibilidad bibliográfica).
   - Eliminar cientos/miles de líneas de funciones matemáticas reimplementadas dentro de los 14 `verify_*.py` (conservando exclusivamente el bloque mínimo de oráculo independiente puro-`Fraction` requerido por `ADR-0003`).
   - Archivar/eliminar en Git las 4 ramas obsoletas Tier 3 identificadas en [`2026-12-07-super-auditoria-todos-los-papers.md`](../auditorias/2026-12-07-super-auditoria-todos-los-papers.md#L56-L63) (`feat/paper8-fractional-matrix`, `feat/paper9-leonian-hierarchy`, `feat/paper10-order-space-geometry`, `feat/physics-paper1`).
3. **En `v4.0 -> v5.0` (Limpieza de puentes intermedios y auditoría estática cero-residuos):**
   - Retirar rutas Python auxiliares obsoletas reemplazadas por `CertifiedBall` / `ExactInterval` unificado, verificando mediante `ruff` + `vulture` (detección de símbolos Python inalcanzables, 0 falsos positivos en `__all__`) y `cargo clippy --all-targets -- -D dead_code -D warnings` (0 código muerto en Rust/ASM).
   - Eliminar el fallback C experimental de [`experiments/native/`](../../experiments/native/bench.c) si queda superado por `rust/ceexp_core` (o archivarlo documentado como material histórico de diseño).

---

## 6. Matriz de Benchmarks y Objetivos Cuantitativos por Fase

Valores medidos de línea base (`v1.7.0`) en Intel Core i5-10300H @ 2.50 GHz (Linux `x86_64`, Python 3.12.3, `gmpy2 2.3.2`) extraídos de [`docs/benchmarks_and_guarantees.md`](../benchmarks_and_guarantees.md#L42-L59), [`docs/api.md`](../api.md#L110) y [`00_RESUMEN_v6.md`](../auditorias/v6/00_RESUMEN_v6.md#L160-L168), frente a los objetivos de cada fase:

| Benchmark / Carga de Trabajo | Línea Base `v1.7.0` (`stdlib` / `gmpy2`) | Objetivo `v2.0.0` (Python Puro) | Objetivo `v3.0.0` (+ Gen/Op) | Objetivo `v4.0` (Rust + `rayon`) | Objetivo `v5.0` (Rust + ASM/SIMD) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **$\mathcal{C}$, $N = 10^6$ dígitos — CF completo** (`969,344` térm.) | `18.80 s` / `3.00 s` | `<= 14.5 s` / `<= 2.7 s` | `<= 14.0 s` / `<= 2.5 s` | `<= 0.90 s` | `<= 0.35 s` |
| **$\mathcal{C}$, $N = 10^6$ dígitos — Lüroth completo** (`1,125,611` térm.) | `6.72 s` / `2.99 s` | `<= 5.2 s` / `<= 2.4 s` | `<= 4.8 s` / `<= 2.2 s` | `<= 0.70 s` | `<= 0.30 s` |
| **$\mathcal{C}$, $N = 10^7$ dígitos — CF / Lüroth completo** | `N/A` / `31.29 s` (`259.6 MiB`) | `<= 26.0 s` (`gmpy2`, `< 210 MiB`) | `<= 24.0 s` (`gmpy2`, `< 190 MiB`) | `<= 7.5 s` (`< 120 MiB`) | `<= 3.0 s` (`< 100 MiB`) |
| **$\mathcal{C}$, $N = 10^8$ dígitos — CF / Lüroth completo** *(Phase 3 Roadmap)* | No viable en tiempo interactivo | Prototipo streaming | Streaming validado | `<= 95 s` (`< 900 MiB`) | `<= 40 s` (`< 750 MiB`) |
| **`certify_batch` (8 tareas $\times 10^3$ dígitos)** | `10.5 ms` serial vs `13.2 ms` par (`0.80x`) | `<= 7.5 ms` serial | `<= 7.0 ms` serial | `<= 0.8 ms` (`rayon`, `>= 3x` speedup sin IPC) | `<= 0.4 ms` (`>= 4x` speedup) |
| **`certify_batch` (8 tareas $\times 10^5$ dígitos)** | `2.32 s -> 0.74 s` (`stdlib`) / `1.21 s -> 0.38 s` (`gmpy2`) | `<= 1.7 s -> 0.55 s` (`stdlib`) | `<= 1.6 s -> 0.50 s` (`stdlib`) | `<= 0.08 s` (`rayon`) | `<= 0.035 s` |
| **Verifier P14 (`verify_geom_borwein.py`)** | `27.4 s` / `28.3 s` | `<= 2.5 s` (via `zeta_interval` + `CertifiedBall`) | `<= 1.8 s` | `<= 0.35 s` | `<= 0.20 s` |
| **`mobius_residue_antisequence_range(2, 10^6)`** (P8) | N/A (bucle puntual en verifier) | N/A | `<= 1.5 s` (criba Dirichlet) | `<= 0.08 s` (`rayon`) | `<= 0.03 s` (Batch Barrett SIMD) |
| **Escalera $\mathrm{GL}_2(\mathbb{Z}/p^2\mathbb{Z})$ vs Lucas ($20$ primos $\in [10^6,10^7]$, P12)** | Ref. base `benchmark_lucas_vs_mat2` | ~20% mejora | Unificado en `gl2_ladder` | `>= 15x` vs Python | `>= 35x` vs Python (Montgomery 2-limb `mulx`/`adox`/`adcx`) |
| **Validación `verify_certificate()` end-to-end ($10^5$ dígitos CF)** | Perfilado en `profile_verify_breakdown.py` | `-25%` en `from_json` + hashing | `-30%` en E2E | `<= 8 ms` (JSON + SHA-256 SIMD + Half-GCD) | `<= 3 ms` (SIMD ASCII + SHA-NI/Crypto) |

---

## 7. Plan Transversal de Pruebas y Puertas de Fase (Phase-Gates Medibles)

### 7.1 Pirámide de Verificación Obligatoria

1. **Puerta Estática y Documental (en cada PR a `qa`):**
   - `uvx ruff check --select E,F,W --ignore E501 src/ceexp tests benchmarks scripts paper* papers/*/` (0 errores, con reglas fijadas en `pyproject.toml`).
   - `uvx mypy --strict --ignore-missing-imports src/ceexp` (0 errores).
   - `python3 scripts/bibcheck.py --offline --strict-no-id` (escaneando **todos** los `paper*/` y `papers/*/`).
   - `python3 scripts/audit_all_papers.py` (0 apodos coloquiales en `.tex`, 0 `Overfull \hbox`/`\vbox`, 0 referencias indefinidas, todos los `verify_*.py` PASS en `stdlib` y `gmpy2`).
2. **Puerta de Paridad Multi-Backend e Invariantes (en cada PR):**
   - Ejecución completa de `unittest` + `Hypothesis` bajo `stdlib`, `gmpy2`, `rust_scalar`, y `rust_asm` (`PYTHONPATH=src python3 -W error::DeprecationWarning:ceexp -m unittest discover -s tests`), exigiendo cobertura $\ge 90\%$ en `src/ceexp/`.
   - Subproceso estricto `-X int_max_str_digits=640` comprobando portabilidad de certificados JSON.
   - **Liouville Trap Gate** (`tests/test_liouville_interval_trap.py`) + **Oráculos Independientes** (`tests/test_independent_oracle.py`, `tests/test_rootchains_oracle.py`) + **Oráculo $\pi^{2k}|B_{2k}|$** para `zeta_interval`.
3. **Puerta de Empaquetado y Multi-Arquitectura (`v2.0+` / `v4.0+`):**
   - Doble build de wheel con `SOURCE_DATE_EPOCH` verificando SHA-256 determinista, `twine check dist/*`, y ejecución completa de tests desde el `sdist` extraído.
   - En `v4.0+`: `cargo test`, `cargo miri test` (rutas seguras/escalares), `cargo clippy -- -D warnings`, campañas `cargo-fuzz` ($\ge 10^7$ iteraciones por target sin pánicos ni discrepancias), y en `v5.0` ejecución automatizada bajo `QEMU` (`aarch64` y `x86_64` con máscaras CPU degradadas).

### 7.2 Phase-Gates Formales de Avance

Ninguna fase puede etiquetarse en `main` ni iniciar la siguiente sin aprobar **el 100% de sus criterios medibles**:

| Phase-Gate | Condición de Aprobación Obligatoria (Salida) | Criterio de Bloqueo / Rollback |
| :--- | :--- | :--- |
| **G1 (`v2.0.0`)** | 1) Todas las dataclasses calientes con `slots=True` y `not hasattr(..., "__dict__")`.<br>2) `CertifiedBall` + `zeta_interval` + `EulerMaclaurin` pasan $\pi^{2k}|B_{2k}|$ (300 dígitos) y `mpmath` (100+ dígitos).<br>3) `verify_geom_borwein.py` $\le 2.5\text{ s}$ (`>= 10x` speedup).<br>4) `force_stdlib()` thread-safe en `ThreadPoolExecutor`.<br>5) `[tool.ruff.lint]` en `pyproject.toml`, `bibcheck` cubriendo `papers/*/`, `allowlist.d/` sin conflictos, wheel reproducible (`sha256` idéntico), `dependencies = []`.<br>6) Auditoría externa $\ge 9.5/10$. | Cualquier discrepancia en un dígito/término contra `ExactInterval` o `Fraction`, fuga de memoria en caches, o falla de reproducibilidad de wheel. |
| **G2 (`v3.0.0`)** | 1) `ceexp.generators` y `ceexp.operators` completos, tipados (`mypy --strict`) y etiquetados (`Certified`/`Exact`/`Heuristic`) en `docs/api.md`.<br>2) **Todos los 14 papers (`P1`–`P14`)** refactorizados como consumidores ligeros con sus certificados/manifiestos SHA-256 archivados 100% bit-idénticos y verificadores de `README` automatizados.<br>3) Cada paper mantiene su bloque oráculo independiente de cero internos `ceexp`.<br>4) Cero apodos coloquiales en API pública y `.tex` (`audit_all_papers.py` PASS).<br>5) Suite combinada de 14 verifiers $\le 35\text{ s}$ en CI `stdlib` + Auditoría externa $\ge 9.5/10$. | Rotura de reproducibilidad en cualquier JSON de `P1`–`P14`, regresión en velocidad, o violación de nomenclatura de `AGENTS.md`. |
| **G3 (`v4.0`)** | 1) Crate `ceexp_core` + `ceexp_py` (`PyO3`/`maturin` + `rayon`) compilando wheels `abi3-py311` para Linux/macOS/Windows; `pip install ceexp` sigue funcionando con 0 dependencias en fallback puro-Python.<br>2) Fuzzing diferencial continuo (`rust` == `gmpy2` == `stdlib`) con **0 discrepancias** en $\ge 10^6$ casos generados + Liouville + Hypothesis.<br>3) Eliminación del overhead IPC en `certify_batch` (`speedup >= 3x` incluso en $10^3$–$10^4$ dígitos) y CF/Lüroth $10^6$ dígitos $< 1\text{ s}$.<br>4) `cargo miri test` y `cargo clippy -D warnings` en 0 errores + Auditoría $\ge 9.5/10$. | Cualquier mismatch de hash `terms_sha256`/`interval_sha256`, race condition en `rayon`, pánico en `PyO3`, o regresión en instalaciones sin compilador Rust. |
| **G4 (`v5.0`)** | 1) Kernels ASM (`mul_limbs`, `halfgcd`, `mod_arith`, `radix_sha`) en `x86_64` (AVX2/AVX-512IFMA/ADX/BMI2/SHA-NI) y `aarch64` (NEON/Crypto) aislados tras wrappers `unsafe` mínimos y `OnceLock` runtime dispatch.<br>2) Paridad diferencial bit-a-bit probada en hardware nativo y bajo `QEMU` con degradación forzada de flags CPU.<br>3) CF/Lüroth $10^6$ dígitos $\le 0.35\text{ s}$ y $10^7$ dígitos $\le 3.0\text{ s}$; $10^8$ dígitos viable $< 45\text{ s}$.<br>4) Limpieza total de código muerto aprobada (`vulture`/`ruff` + `cargo clippy -D dead_code` = 0 avisos) + Auditoría final $\ge 9.5/10$. | Cualquier `SIGILL` por falta de chequeo CPUID, UB detectado por sanitizers/Miri, discrepancia bit-a-bit en casos frontera, o código muerto remanente. |

---

## 8. Hoja de Ruta Operativa de Ejecución (Sprints Atómicos hacia `qa -> main`)

Siguiendo [`ADR-0001`](../adrs/0001-gitflow-qa-main-y-discovery-prs.md) (1 hito = 1 rama `feat/*` o `fix/*` atómica hacia `qa`, auditoría externa, y promoción limpia `qa -> main`):

1. **Sprint 2.0-A (Tooling & CI Foundation):** `[tool.ruff.lint]` en `pyproject.toml`, `bibcheck.py` recursivo sobre `papers/*/`, `scripts/bibcheck_allowlist.d/`, expansión de `ci.yml` y merge limpio de `P8`–`P14` a `qa`.
2. **Sprint 2.0-B (`__slots__`, `ExactInterval`, `CertifiedBall` & Caches):** `slots=True` global, fast-paths de signo/escalar, `CertifiedBall`, caches acotados puros y `force_stdlib()` thread-safe vía `contextvars`.
3. **Sprint 2.0-C (`zeta_interval` & Empaquetado Reproducible):** `EulerMaclaurin` + `zeta_interval` + `prime_zeta_interval` + `zeta_neg_reciprocal_interval` con oráculo $\pi^{2k}|B_{2k}|$, resolución de P14 (`<= 2.5 s`) y test de wheel reproducible en CI $\to$ Tag **`v2.0.0`**.
4. **Sprint 3.0-A (`ceexp.generators`):** implementación y pruebas diferenciales de los 6 submódulos generadores + promoción de `carmichael_3prime_up_to(..., coprime_to=...)` y `borwein_sinc_ratio`.
5. **Sprint 3.0-B (`ceexp.operators`):** promoción de `modular_residues`/`rootchains`, adición de `gl2_ladder`, `teichmuller` cribado, `cyclotomic_sums` (cierre $Z_{\mathrm{cyc}}^{(d)} \neq 0$), `carry_sigmadelta` exacto y `spectral` (Welch con media global, FFT 3D, Lévy no circular).
6. **Sprint 3.0-C (Unificación de los 14 Papers & Deprecation Cleanup):** migración secuencial de `P1`–`P14` a verifiers ligeros con oráculos preservados y validación automática de `README`/manifiestos $\to$ Tag **`v3.0.0`**.
7. **Sprint 3.x–4.0 (`Streaming/Lifting` + Rust `ceexp_core`/`PyO3`/`rayon`):** optimización `v3.x` en Python + workspace Cargo, pool `rayon`, `maturin` `abi3`, y suite de fuzzing diferencial bit-a-bit $\to$ Tag **`v4.0.0`**.
8. **Sprint 5.0 (ASM/SIMD `x86_64` + `aarch64` & Poda Final):** implementación kernel a kernel con dispatch runtime, pruebas QEMU/sanitizers, y limpieza total de código muerto $\to$ Tag **`v5.0.0`**.
