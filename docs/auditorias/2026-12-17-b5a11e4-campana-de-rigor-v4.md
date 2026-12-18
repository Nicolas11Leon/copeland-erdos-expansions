# Campaña de rigor del motor v4.0 (A5.1, #308)

**Fecha:** 17 de diciembre de 2026 · **Código:** rama `feat/v4-a5-1`, motor de `b5a11e4` (A4.4, #340) más el crate de fuzzing · **Máquina:** Intel Core i5-10300H (8 hilos; BMI2, ADX, AVX2 y FMA, sin AVX-512), Linux 7.0 · **Herramientas:** `nightly-2026-12-15` (rustc 1.102.0-nightly) con Miri y `rust-src`, cargo-fuzz 0.13.2.

## Alcance y criterio de aceptación

El ticket pide cero comportamiento indefinido en Miri, AddressSanitizer y UndefinedBehaviorSanitizer; cero `SIGILL` en CPU antiguas; y cero pánicos o discrepancias en al menos 10^7 iteraciones de fuzzing sobre seis objetivos. También pide la matriz de CPU, la suite de cuatro backends y la compuerta de fronteras. La revisión del 15 de diciembre añadió Intel SDE para AVX-512 IFMA y SHA-NI. También pidió que el fuzzing compare cada ruta asm y SIMD con el espejo escalar bajo AddressSanitizer.

| Criterio | Resultado |
|---|---|
| Miri | CI: `ceexp_asm` entero y el motor de enteros, en cada push. Local: 72 de las 133 pruebas restantes de `ceexp_core` pasan sin comportamiento indefinido; 31 superan los 10 minutos por prueba y 29 quedaron fuera del plazo de 2,5 h. Una prueba no es ejecutable bajo Miri (ver sección 1). |
| AddressSanitizer | Las pruebas de `ceexp_asm` y `ceexp_core` pasan con la biblioteca estándar recompilada con ASan en los cuatro niveles de esta CPU: `scalar`, `baseline`, `adx` y `avx2`. No hubo ningún informe de ASan. |
| UndefinedBehaviorSanitizer | Rust no lo tiene (ver más abajo). Lo sustituyen Miri, las comprobaciones de desbordamiento y de `debug_assert` de los builds de fuzzing, y el modo `--careful`. |
| Fuzzing (≥ 10^7) | 10.500.001 entradas en los seis objetivos, sin pánicos, discrepancias ni informes de ASan. |
| Páginas de guarda | Un fallo plantado, una lectura de un limb de más en un núcleo asm cuyo resultado sigue siendo correcto, produce `SEGV` en la primera página de guarda. |
| Matriz de CPU | CI: QEMU `qemu64`, Haswell, Broadwell y Skylake-Client (job `asm-levels`); Intel SDE para AVX-512 IFMA y SHA-NI (job `sde`); aarch64 nativo (jobs `platforms` y `fuzz`). |
| Cuatro backends y fronteras | CI (`rigor`): rust con núcleos, rust con espejo escalar, gmpy2 y stdlib. Aquí, `tests/test_boundary_gate.py` pasa con los mismos cuatro. |

## 1. Miri

El job `miri` de la CI ya ejecuta, en cada push, todas las pruebas de `ceexp_asm` sin la feature `asm`, es decir, su espejo escalar y su dispatch. También ejecuta las pruebas del motor de enteros de `ceexp_core` (`bigint::raw` a `bigint::radix`). En esta campaña, Miri corrió además, una por una, las 133 pruebas unitarias de `ceexp_core` que esos filtros no toman. Fueron primero las de los módulos que llaman directamente a `ceexp_asm`: las propias de `bigint`, `expansions` y `operators`.

| Módulo | Pasan | Más de 10 min | No ejecutable | Sin correr (plazo) |
|---|---:|---:|---:|---:|
| `bigint` | 9 | 1 | 0 | 0 |
| `expansions` | 5 | 3 | 0 | 0 |
| `operators` | 8 | 6 | 0 | 0 |
| `algebraic` | 5 | 1 | 0 | 0 |
| `analyzers` | 1 | 3 | 0 | 0 |
| `bin_interval` | 7 | 0 | 0 | 0 |
| `constants` | 4 | 2 | 0 | 0 |
| `decimal` | 7 | 1 | 0 | 0 |
| `decimal_predict` | 6 | 0 | 0 | 0 |
| `digits` | 4 | 3 | 0 | 0 |
| `exact_interval` | 2 | 0 | 0 | 0 |
| `laurent` | 3 | 0 | 0 | 0 |
| `oppenheim` | 2 | 2 | 0 | 0 |
| `generators` | 4 | 4 | 0 | 0 |
| `rootchains` | 3 | 1 | 0 | 2 |
| `residue` | 2 | 2 | 0 | 2 |
| `sieve` | 0 | 2 | 1 | 7 |
| `threads` | 0 | 0 | 0 | 4 |
| `transcendentals` | 0 | 0 | 0 | 7 |
| `zeta` | 0 | 0 | 0 | 6 |
| `series_oracle` | 0 | 0 | 0 | 1 |
| **Total** | **72** | **31** | **1** | **29** |

No ejecutable bajo Miri (no simula el fallo de una reserva): `sieve::tests::absurd_limit_fails_with_alloc_error`. Pide a propósito una reserva imposible para obtener `Err(Alloc)`; Miri aborta con «resource exhaustion» (12 s, salida 1). Es la misma clase que el aborto de ASan de la sección 2, y no es un defecto del código.

`ceexp_core` declara `#![forbid(unsafe_code)]`. Todo el código `unsafe` que alcanza está en `ceexp_asm` (dispatch y núcleos) y en la biblioteca estándar. Las pruebas que superan el límite de tiempo de Miri pasan por los mismos núcleos que las demás, solo que con entradas más grandes.

## 2. AddressSanitizer

`RUSTFLAGS=-Zsanitizer=address cargo +nightly-2026-12-15 test -Zbuild-std --target x86_64-unknown-linux-gnu -p ceexp_asm -p ceexp_core --release --lib --tests`, una vez por cada `CEEXP_ASM_MODE`.

| Nivel | `ceexp_asm` | Paridad asm/escalar | `ceexp_core` (lib) | Integración |
|---|---|---|---|---|
| scalar | 47 | 20 | 197 | 5 + 87 |
| baseline | 47 | 20 | 197 | 5 + 87 |
| adx | 47 | 20 | 197 | 5 + 87 |
| avx2 | 47 | 20 | 197 | 5 + 87 |

La primera pasada abortó en los cuatro niveles por una sola prueba, `sieve::tests::absurd_limit_fails_with_alloc_error`. Esa prueba pide a propósito una reserva imposible y espera el error del asignador. ASan aborta en vez de devolver `null`, así que se repitió con `ASAN_OPTIONS=allocator_may_return_null=1`. No es un fallo del código.

**Límite conocido:** ASan solo instrumenta las cargas y los almacenamientos que emite el compilador, no los de los bloques `asm!`. Para esas rutas, el fuzzing usa páginas de guarda (sección 5).

## 3. UndefinedBehaviorSanitizer

`rustc` no ofrece `-Zsanitizer=undefined`: el comportamiento indefinido que UBSan detecta en C es, en Rust seguro, un error de compilación o un pánico. Lo que queda se cubre así:

- **Miri:** valida el código `unsafe`, incluidos alias, alineación, memoria sin inicializar y procedencia de punteros.
- **Builds de fuzzing:** los de cargo-fuzz llevan `debug-assertions` y, con ellas, comprobaciones de desbordamiento aritmético.
- **Modo `--careful`:** recompila la biblioteca estándar con las comprobaciones de las precondiciones de sus funciones `unsafe` (`ub_checks`). Por ejemplo, `slice::from_raw_parts`, `copy_nonoverlapping` o `get_unchecked`.

## 4. Fuzzing

`rust/fuzz` es un crate de cargo-fuzz con workspace y lock propios; no forma parte de ninguna distribución. Cada objetivo comprueba identidades exactas y residuos módulo cuatro primos calculados sin el motor. Además, `fuzz_bigint_ops` y `fuzz_pow_mod_simd` comparan cada núcleo de `ceexp_asm`, en cada nivel de la CPU, contra el espejo escalar.

La campaña local usó los binarios del commit `4b057f8` construidos con `cargo fuzz build --careful` (AddressSanitizer, `debug-assertions` y la biblioteca estándar instrumentada). Corrieron como servicios de systemd con un tope de memoria de 2 GB cada uno, con dos a cinco trabajos a la vez. La mitad de los trabajos usó los núcleos que esta CPU despacha (`auto`) y la otra mitad el espejo escalar (`CEEXP_ASM_MODE=scalar`). Opciones: `-max_len=4096 -rss_limit_mb=800 -malloc_limit_mb=800`, con `ASAN_OPTIONS=quarantine_size_mb=64`.

| Objetivo | Modo | Entradas | Entradas/s | RSS pico | Resultado |
|---|---|---:|---:|---:|---|
| `fuzz_bigint_ops` | auto | 1.330.633 | 246 | 328 MB | sin fallos |
| `fuzz_bigint_ops` | scalar | 1.087.308 | 201 | 315 MB | sin fallos |
| `fuzz_pow_mod_simd` | auto | 3.961.472 | 1.725 | 190 MB | sin fallos |
| `fuzz_pow_mod_simd` | scalar | 4.023.050 | 1.745 | 211 MB | sin fallos |
| `fuzz_lehmer_gcd` | auto | 21.357 | 24 | 292 MB | sin fallos |
| `fuzz_lehmer_gcd` | scalar | 7.850 | 8 | 252 MB | sin fallos |
| `fuzz_bz_div` | auto | 20.355 | 23 | 210 MB | sin fallos |
| `fuzz_bz_div` | scalar | 5.211 | 6 | 186 MB | sin fallos |
| `fuzz_ntt_mul` | auto | 3.486 | 6 | 192 MB | sin fallos |
| `fuzz_ntt_mul` | scalar | 1.166 | 2 | 179 MB | sin fallos |
| `fuzz_wheel30_sieve` | auto | 21.246 | 35 | 141 MB | sin fallos |
| `fuzz_wheel30_sieve` | scalar | 16.867 | 28 | 135 MB | sin fallos |
| **Total** | | **10.500.001** | | | |

**Hallazgos.** Hubo un solo hallazgo y fue del arnés, no del motor. En `fuzz_bz_div`, con divisor `b = 1`, el resto elegido 1 no era menor que `b`; el motor devolvía, con razón, el cociente `q0 + 1`. El objetivo ahora toma `1 mod b`. La entrada que falló quedó como prueba de regresión y pasa. La campaña repetida no encontró ningún fallo. libFuzzer guardó además 2 entradas lentas, de más de 10 s bajo AddressSanitizer con la máquina cargada (`fuzz_lehmer_gcd` scalar: 15 s, `fuzz_pow_mod_simd` scalar: 12 s); son avisos de rendimiento, no fallos.

En la CI, el job nuevo `fuzz` corre cada objetivo dos minutos en modo `--careful`, en x86_64 y en aarch64.

## 5. Páginas de guarda: fallo plantado

`Guarded` reserva cada búfer con `mmap`, entre dos páginas sin permisos (`PROT_NONE`), y pega el slice a una de ellas: al final o al principio, según un bit de la entrada. Para probarlo, `a51/planted.sh` añadió a `add_raw`, el `add_n` x86_64 de nivel baseline, la instrucción `mov {t0}, qword ptr [{a} + {n}*8]`. Esa instrucción lee el limb `a[n]`, uno después del final, y lo descarta. Los resultados siguen siendo correctos, así que ninguna comparación de valores puede notarlo, y ASan no lo ve.

```
==90621==ERROR: AddressSanitizer: SEGV on unknown address 0x7cfb892a1000 (pc 0x64790dcffb9d ...)
==90621==The signal is caused by a READ memory access.
addr2line: ceexp_asm::arch::x86_64::limbs::add_n (limbs.rs:56, add_raw en línea, desde limbs.rs:857)
```

La dirección está alineada a página: es el primer byte de la página de guarda. La entrada que lo encontró mide 2 bytes. El script exige un árbol limpio y lo restaura al salir.

## 6. Matriz de CPU

- **QEMU** (job `asm-levels`, en cada push):
  - corre las pruebas de `ceexp_asm` y `ceexp_core`, enlazadas con musl para la base x86-64, en CPU emuladas sin las extensiones:
    - `qemu64`, sin BMI2, ADX ni AVX2;
    - Haswell, con BMI2 y AVX2 pero sin ADX;
    - Broadwell, con ADX;
    - desde este PR, Skylake-Client (`Skylake-Client-noTSX-IBRS`), con AVX2 y sin AVX-512, como los núcleos de cliente hasta Comet Lake;
  - antes, en el runner, corre cada nivel de `CEEXP_ASM_MODE` y la paridad de cada nivel con el espejo escalar, con 100.000 casos por propiedad.

  Un `SIGILL` o una diferencia con el espejo haría fallar el job, y no ocurrió ninguno.
- **Intel SDE** (job `sde`): Ice Lake server y Sapphire Rapids para AVX-512 IFMA y SHA-NI.
- **aarch64:** corre de forma nativa en los runners ARM de GitHub (`platforms` con la suite entera y el job nuevo `fuzz`). Es una prueba más fuerte que la emulación con QEMU, que aquí no está instalado.

## 7. Cuatro backends y compuerta de fronteras

- **Cuatro backends:** `assert_agree` del fuzzing diferencial también compara gmpy2 cuando está instalado. El job `rigor` corre la suite entera otra vez con `CEEXP_BACKEND=rust CEEXP_ASM_MODE=scalar`. Así, rust con núcleos, rust con espejo escalar, gmpy2 y stdlib deben coincidir.
- **`tests/test_boundary_gate.py`:** certifica, con las cinco expansiones y en todos los backends instalados, intervalos en los bordes donde una heurística certificaría un cilindro equivocado:
  - sumas parciales de la constante de Liouville con sus colas;
  - `1 - 10^-N` y `1/2 ± 2^-N`;
  - unidades cuadráticas;
  - cocientes de dos limbs y de 300 dígitos;
  - para la fracción continua, cocientes de más de 10^5 dígitos.

  Exige los mismos términos y hashes, `verify_certificate(strict_maximal=True)` y que los cocientes coincidan con los de Euclides para ambos extremos. Aquí pasa con los cuatro backends: rust con los núcleos de esta CPU, rust con `CEEXP_ASM_MODE=scalar`, gmpy2 2.3.2 (GMP 6.3.0, instalado solo en un entorno temporal) y stdlib. Tarda 19–21 s con la campaña corriendo y 9,6 s sin gmpy2 en la máquina quieta. Su propiedad de Hypothesis (25 ejemplos, cocientes de hasta 4.096 bits) corre en la CI; aquí se probó su cuerpo con 25 sorteos fijos.

## Incidencias

La campaña local se repitió dos veces por causas ajenas al código:

- **Reinicio por presión de memoria.** La primera, iniciada a las 14:56, se perdió en un reinicio de la máquina a las 16:27. Corrían seis fuzzers, dos carriles de Miri y builds en `/dev/shm`, junto a otras aplicaciones de unos 14 GB. Antes del reinicio habían terminado las pruebas con ASan de la sección 2 y 100.000 entradas de `fuzz_wheel30_sieve` por modo, sin fallos; esas entradas no se suman.
- **Disco lleno.** La segunda, iniciada a las 17:09 en disco y como servicios de systemd con tope de memoria, se quedó sin disco a las 17:52 por actividad ajena a la campaña.
  - Los dos trabajos de `fuzz_bigint_ops` siguieron corriendo y escribieron sus estadísticas finales cuando volvió el espacio; se cuentan.
  - Los de `fuzz_pow_mod_simd` iban por 7.357.184 y 6.885.822 entradas sin fallos cuando se perdió su registro final; no se cuentan.
  - Los demás trabajos y las pruebas de Miri que cargo no pudo correr se repitieron desde las 18:15.

## Cómo reproducir

```bash
cd rust && cargo +nightly-2026-12-15 fuzz build --careful
CEEXP_ASM_MODE=scalar fuzz/target/x86_64-unknown-linux-gnu/release/fuzz_bigint_ops -max_total_time=600 -max_len=4096 fuzz/corpus/fuzz_bigint_ops
cargo +nightly-2026-12-15 miri test -p ceexp_core --locked --no-default-features --lib -- --exact <prueba>
```

Los scripts de la campaña (`campaign2.sh`, `miri2.sh`, `planted.sh`, `asan_rerun.sh`) y sus resúmenes están en la carpeta de trabajo del ciclo v4.0, fuera del repositorio. Las cifras de este informe vienen de esos resúmenes.
