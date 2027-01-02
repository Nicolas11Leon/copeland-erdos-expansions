# Native Kernels Contract (`ceexp-core`), Version 17

This document specifies how `ceexp` uses the optional Rust kernels of `ceexp-core`, and what each kernel must guarantee to be accepted. It covers issues #239, #253, #254, #255, #256, #257, #258, #259, #260, #261, #262, #263 and #264 of the migration for release 3.0 (epic #240, whose issues call the release `v4.0`). The packaging decision is recorded in [ADR-0004](../adrs/0004-nucleo-rust-opcional-ceexp-core.md), its wheels and release in [ADR-0010](../adrs/0010-version-3-0-ruedas-multiplataforma-reproducibles.md), the big-integer library in [ADR-0005](../adrs/0005-aritmetica-de-enteros-grandes-dashu.md), and the split between the lazy reals, which stay in Python, and the native arithmetic in [ADR-0006](../adrs/0006-reales-perezosos-en-python-sobre-nucleos-nativos.md).

## Components

| Path | Role |
| :--- | :--- |
| `rust/ceexp_core` | Pure Rust library: no Python dependency, `#![forbid(unsafe_code)]`, one module per kernel family, unit tests against independent oracles. |
| `rust/ceexp_bigint` | The crate `ceexp-bigint` (release 4.1, [ADR-0015](../adrs/0015-extraccion-crate-ceexp-bigint-y-versionado.md)), which `ceexp_core` re-exports as `ceexp_core::bigint`. It has no dependency and holds: the integer type `Int` and the engine below it ([ADR-0011](../adrs/0011-motor-bigint-propio-cero-dependencias.md); `dashu-int` up to 3.0.1), which every module of `ceexp_core`, the bindings included, uses; and, in its internal module `asm`, the limb kernels ([ADR-0012](../adrs/0012-crate-ceexp-asm-dispatch-runtime.md)): a safe scalar mirror of each kernel, and versions in assembly or SIMD chosen at run time from the CPU features. Those versions hold all the `unsafe` code of the workspace. Up to 4.0 the engine was `rust/ceexp_core/src/bigint.rs`, and the limb kernels were the crate `rust/ceexp_asm`. |
| `rust/ceexp_py` | PyO3 bindings, built by maturin into the `ceexp-core` package: Python package `ceexp_core`, native module `ceexp_core._native`, abi3 for CPython ≥ 3.11. |
| `src/ceexp/_backend.py` | Discovery, contract check and backend selection. |
| `src/ceexp/<module>.py` | Public API: validates arguments and dispatches to the native kernel or to its own pure-Python code. |

## Loading and Selection

1. At import, `ceexp._backend` tries `import ceexp_core`. It uses the module only if `ceexp_core.CONTRACT_VERSION == ceexp._backend.NATIVE_CONTRACT`. When the package is missing, fails to load or implements another contract, `HAS_RUST` is `False` and `RUST_UNAVAILABLE_REASON` says why.
2. `CEEXP_BACKEND` (`auto`, `rust`, `gmpy2` or `stdlib`; default `auto`; case and surrounding spaces ignored) sets the process default once, at import. An unknown value, or a backend that is not available, makes the import fail with `ImportError`, so a parity run can never fall back to Python unnoticed.
3. `force_backend(name)` overrides the default for one block. The Rust-or-Python choice lives in a `ContextVar`: it is local to the thread or asyncio task that makes it. `force_backend("stdlib")` and `force_stdlib()` also disable `gmpy2` by replacing module globals. That part is process-wide and not thread-safe, but it can change only speed, because every backend returns the same results.
4. `native()` returns the `ceexp_core` module when the current context is `auto` or `rust` and the module is loaded; otherwise `None`. Public functions call it once per call, never per term.
5. `call_native(name, *args)` runs one kernel and returns its result. It returns `None` instead when `native()` is `None`, when the module has no function `name`, or when the kernel raises `ArithmeticError`, `MemoryError`, `TypeError` or `ValueError`; the caller then runs its Python code. Any other exception propagates, because it would be a bug.
6. The functions that run once per term (`rad`, the radicals of `detect_patterns`, the modular power residues and `format_in_base`) first test whether `ceexp-core` is loaded, and call nothing when it is not: in a pure-Python install the call to `call_native()` cost up to a third of their time (#264).

## Calling Convention

1. **Python validates.** The public function keeps its argument checks, its results and its exception messages. It forwards to Rust only arguments inside the native domain: exact `int` values (not `bool`), plus the bounds that each version lists (for version 1, bases from 2 to 256 and sizes up to `2**40`). From version 3 on, the interval functions also forward only above measured operand sizes. Everything else takes the unchanged Python path.
2. **Python decides the errors.** From version 3 on, a forwarded call whose kernel raises runs the Python path instead (`call_native`). An argument that Python rejects therefore raises the exception of the Python code, with its message, whatever the kernel raised.
3. **The GIL is released** while a kernel runs (`Python::detach`), except by the kernels on a few short integers, which end in microseconds ([Crossing between Python and Rust](#crossing-between-python-and-rust)).
4. **Never abort.**
   - The digit kernels reserve their output buffers with `try_reserve`. An allocation failure becomes `MemoryError`, and an argument outside the domain becomes `ValueError`.
   - The big-integer library cannot report a failed allocation: it aborts. So `ceexp_core::bigint` checks every operation that can grow a number by more than one bit (shifts, products, powers). It refuses, with `MemoryError`, any result that could exceed `MAX_BITS = 2**32` bits (512 MiB, about 1.29 billion decimal digits). Below that bound, a real out-of-memory still aborts the process.
5. **Same objects.** A kernel returns the Python type and value of the pure-Python path: `list[int]` directly, or `bytes` that the wrapper turns into a list of digit values with `list(...)`, or `str`. The interval functions of versions 2 to 4 exchange tuples instead of objects (see below), and the wrappers rebuild the `BinInterval`, `Fraction` and `DecimalPrediction` objects. The streams of version 8 are native objects whose methods return lists or tuples of these types, and the wrappers yield their items.
6. **Exactness.**
   - No floating-point value ever reaches a result. A float may only size a buffer, as the `primes_up_to` capacity hint does; such code must say so in a comment.
   - Kernels keep no global state that a result depends on. The one global object, the thread pool of version 9, only decides where a batch or a sum runs.

### Crossing Between Python and Rust

A call costs more than its kernel: the binding turns each Python `int` into an `Int` of Rust and back, and the wrapper builds the object of the result. Since 4.3.0 (#557) the crossing of an elementary function costs 1.5 to 2.1 µs at 64 bits instead of 3.2 to 5.4, on the i5-10300H of the measurements below. The code is the same for every kernel (`rust/ceexp_py/src/lib.rs`), and changes no value, exception or message.

- **Reading an integer** (`read_int`). Up to 63 bits it goes through `i64`, up to 127 through `i128`, and past them as the bytes of `int.to_bytes`. The safe interface of PyO3 has no function that says whether an integer fits in `i64` without raising an exception, which costs more than all the rest. So the binding asks for `int.bit_length` first where a long integer is likely: after another long one in the same argument, in an interval at a scale of 64 bits or more, in the radicand of `iroot_*`, and in the dividend of `div_*`, which also decides how its divisor is read.
- **Reading an interval.** Two ends that are one object are read once. From 129 bits on, the upper end is the lower one plus `hi - lo` when that difference has fewer than 64 bits. Only exact `int` take this way: a subclass may define another subtraction.
- **Writing.** The limbs go straight into the `bytes` that `int.from_bytes` reads, and the upper end of an interval is the lower one plus the width, unless the width needs 64 bits or more.
- **The object.** `BinInterval` writes its own `__init__`, with the checks and the signature of the one that `@dataclass(frozen=True)` generates, in two thirds of its time. Pure Python gains too: an operation on short intervals takes from 8 % (`iv_sqrt`) to 35 % (`iv_from_int`) less time.
- **The GIL.** A kernel on a few integers (`rshift_*`, `div_*`, `iroot_*`, `iv_*`, the constants, the elementary functions, `is_probable_prime`, `legendre_symbol`, `rad`, `rad_lcm`, `power_residue` and `format_in_base`) keeps the GIL when no number has 1,024 bits or more, those of the result included, and releases it from there on (`run` and `RELEASE_BITS`). The slowest of those calls, ln 2 at 1,023 bits, takes 46 µs, and a thread that has given the GIL up may wait the switch interval of Python, 5 ms, to have it back: beside a thread that runs Python code, a call of `exp_interval` at 64 bits takes 5 µs, and took from 25 to 190 when it released the GIL, or 3 ms on a loaded machine. The kernels on sequences, and the streams, always release it.

`tests/test_native_crossing.py` checks that integers, sequences and intervals cross unchanged next to every size where the reading or the writing changes, that subclasses of `int` cross by their value, the order of the errors, `BinInterval` as a dataclass, and which calls keep the GIL.

Time of a public call after the change divided by its time before it, the computation included, on the i5-10300H. In a loop, `exp_interval` at 64 bits takes 2.2 µs a call, of which 0.6 are the computation. No kernel takes longer than before at any size from 16 to 65,536 bits, but for a division of integers of one word made on the native module itself, which takes 3 to 10 ns more, of 140: `ceexp` never forwards it.

| Function | 16 bits | 64 | 256 | 1,024 | 4,096 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `exp_interval` | 0.70 | 0.45 | 0.55 | 0.72 | 0.93 |
| `ln_interval` | 0.75 | 0.56 | 0.60 | 0.76 | 0.94 |
| `sin_cos_interval` | 0.80 | 0.51 | 0.61 | 0.75 | 0.93 |
| `tan_interval` | 0.76 | 0.50 | 0.58 | 0.76 | 0.94 |
| `atan_interval` | 0.79 | 0.54 | 0.65 | 0.80 | 0.96 |
| `pow_real_interval` | 0.80 | 0.50 | 0.63 | 0.80 | 0.96 |
| `pi_interval` | 0.69 | 0.64 | 0.74 | 0.87 | 0.96 |
| `iv_mul` | 0.87 | 0.85 | 0.87 | 0.57 | 0.81 |
| `iv_div` | 0.82 | 0.84 | 0.86 | 0.62 | 0.83 |
| `iv_sqrt` | 0.83 | 0.89 | 0.63 | 0.73 | 0.84 |
| `iv_nth_root`, `n = 3` | 0.45 | 0.45 | 0.73 | 0.88 | 0.97 |
| `iv_pow_int`, `exp = 7` | 0.16 | 0.21 | 0.74 | 0.80 | 0.91 |
| `iv_from_rational` | 0.78 | 0.78 | 0.75 | 0.83 | 0.71 |
| `iv_add` | 0.76 | 0.76 | 0.72 | 0.76 | 0.81 |
| `div_floor`, `2n` by `n` bits | 0.74 | 0.80 | 0.80 | 0.95 | 0.87 |
| `iroot_floor`, `k = 2` | 0.95 | 0.97 | 0.86 | 0.69 | 0.88 |
| `iv_to_decimal_rounded` | 1.01 | 0.99 | 0.96 | 0.68 | 0.92 |

## Diagnostics

`ceexp_core.cpu_features()` (`ceexp_core::cpu_features()` in Rust, added by #291 for release 4.0) returns a `dict`: the architecture of the build (`arch`), the CPU features that `ceexp-bigint` detected (`detected`), what the environment variable `CEEXP_ASM_MODE` asks for (`mode`, and `ignored_mode` when its value names no level), the highest level that the CPU and the build have (`max_level`), the level in use (`level`) and the version of each limb kernel (`kernels`). `CEEXP_ASM_MODE` (`auto`, `scalar`, `baseline`, `adx`, `avx2` or `avx512`; read once, at the first kernel call) can only lower the level: a level above what the CPU has gives the highest level it has ([ADR-0012](../adrs/0012-crate-ceexp-asm-dispatch-runtime.md)).

The function is outside the tables below and carries no contract version: `ceexp` never calls it, and no result depends on it, since every version of a limb kernel returns the bits of its scalar mirror. Benchmarks and bug reports read it, after checking that the installed `ceexp-core` has it.

## Contract Version 1

| Native function (positional only) | Serves | Native domain | Returns |
| :--- | :--- | :--- | :--- |
| `primes_up_to(limit)` | `constant.primes_up_to`, and through it `constant.first_primes` | `2 <= limit <= 2**40` | `list[int]` |
| `concatenation_digits(n_digits, base)` | `constant.concatenation_digits` | `1 <= n_digits <= 2**40`, `2 <= base <= 256` | `bytes`, one digit value per byte |
| `copeland_erdos_digits(n_digits)` | `constant.copeland_erdos_digits` | `1 <= n_digits <= 2**40` | `str` |
| `champernowne_digits(n_digits, base)` | `constant.champernowne_digits` | `1 <= n_digits <= 2**40`, `2 <= base <= 256` | `bytes`, one digit value per byte |

`CONTRACT_VERSION`, `MAX_BITS` and `__version__` are module attributes. Any change to these tables, whether a new function or a change of semantics, raises the contract version on both sides in the same pull request.

### Algorithms

- **Primes.** Since 4.0.0, `primes_up_to` and the prime streams of version 8 share one segmented sieve of Eratosthenes on the wheel of 30 (`sieve.rs`), in place of an odd-only sieve: a byte stands for 30 integers, and its bits for the 8 of them prime to 30. Each segment of 32 KiB starts as the pattern of the integers prime to every prime from 7 to 31, copied from three periods computed at compile time, and each prime from 37 to the square root of the end of the segment crosses off its multiples a turn of the wheel at a time: 8 multiples at fixed offsets. The primes up to 31 come from a table. The list is the same, in the same order. Since 4.2.0 a prime stream starts with a segment of 1,024 odd candidates, 72 bytes for 2,160 integers, and each later segment is twice as long, up to 32 KiB or the length of a bounded range (`FIRST_SEGMENT`, #430); `primes_up_to` and the other users of the sieve keep segments of a fixed length.
- **Decimal digits.** `copeland_erdos_digits` writes the primes in decimal ASCII as the sieve yields them, two digits at a time. Since 4.2.0 the primes from `10^4` to `10^8`, of 5 to 8 digits, go through a cache of their four leading digits instead (`Block` in `digits.rs`, #432). Those digits and the width change once every `10^4` integers, so each prime costs the four digits of its remainder modulo `10^4`, computed with SWAR arithmetic in one `u32`, and a copy of 8 bytes. The string is the same.

## Contract Version 2

Version 2 adds Rust twins of every function of `ceexp.compute.interval_ops` and of the arithmetic of `ceexp.intervals.ExactInterval`. They are the foundation of the next steps (lazy reals in #255, binary splitting in #256). In version 2 `ceexp` did not call them; version 3 forwards the multiplicative interval functions (below). They check their own arguments, in the order of their Python twins, so `tests/test_native_intervals.py` can call them directly on any argument.

Arguments and results cross as tuples:

- a dyadic interval `BinInterval(lo, hi, bits)` is `(lo, hi, bits)`;
- a rational `Fraction(num, den)` is `(num, den)`, normalized on the way in as `Fraction` does (positive denominator, coprime terms);
- an exact interval `ExactInterval(lo, hi)` is `(lo_num, lo_den, hi_num, hi_den)`.

| Native functions (positional only) | Python twins | Returns |
| :--- | :--- | :--- |
| `rshift_floor(n, shift)`, `rshift_ceil(n, shift)` | `interval_ops.rshift_floor`, `rshift_ceil` | `int` |
| `div_floor(num, den)`, `div_ceil(num, den)` | `interval_ops.div_floor`, `div_ceil` | `int` |
| `iroot_floor(n, k)`, `iroot_ceil(n, k)` | `interval_ops.iroot_floor`, `iroot_ceil` | `int` |
| `iv_from_int(n, bits)`, `iv_from_rational(num, den, bits)` | `interval_ops.iv_from_int`, `iv_from_rational` | dyadic interval |
| `iv_rescale(iv, bits)`, `iv_neg(iv)`, `iv_abs(iv)` | `interval_ops.iv_rescale`, `iv_neg`, `iv_abs` | dyadic interval |
| `iv_add`, `iv_sub`, `iv_mul`, `iv_div`, each `(a, b, bits)` | `interval_ops.iv_add`, `iv_sub`, `iv_mul`, `iv_div` | dyadic interval |
| `iv_div_pos_int(a, d)` | `interval_ops.iv_div_pos_int` | dyadic interval |
| `iv_sqrt(a, bits)`, `iv_nth_root(a, n, bits)`, `iv_pow_int(a, exp, bits)` | `interval_ops.iv_sqrt`, `iv_nth_root`, `iv_pow_int` | dyadic interval |
| `iv_to_decimal_bounds(iv, digits)`, `iv_to_decimal_rounded(iv, digits, rounding)` | `interval_ops.iv_to_decimal_bounds`, `iv_to_decimal_rounded` (the native `rounding` has no default) | `(str, str, bool)` |
| `exact_from_decimal_digits(digits)` | `ExactInterval.from_decimal_digits` | exact interval |
| `exact_width(a)`, `exact_midpoint(a)` | `a.width`, `a.midpoint` | rational |
| `exact_contains(a, x)`, `exact_contains_interval(a, b)`, `exact_overlaps(a, b)` | `a.contains(x)`, `a.contains(b)`, `a.overlaps(b)` | `bool` |
| `exact_intersect(a, b)`, `exact_hull(a, b)`, `exact_shift(a, delta)` | `a.intersect(b)`, `a.hull(b)`, `a.shift(delta)` | exact interval |
| `exact_reciprocal(a)`, `exact_neg(a)`, `exact_abs(a)` | `a.reciprocal()`, `-a`, `abs(a)` | exact interval |
| `exact_add`, `exact_sub`, `exact_mul`, `exact_div`, each `(a, b)` | `a + b`, `a - b`, `a * b`, `a / b` | exact interval |
| `exact_pow(a, exponent)` | `a ** exponent` | exact interval |

**Native domain.**

- *Values* (`n`, `num`, `den`, `d`, interval endpoints) are Python `int` of any size up to `MAX_BITS` bits; a larger one raises `MemoryError`. The bindings also accept `bool`, but the wrappers forward exact `int` only, as in version 1.
- *Parameters* (`bits`, `shift`, `k`, `n`, `exp`, `exponent`, `digits`) must fit in a signed 64-bit integer. A larger one raises `OverflowError`.
- *Tuples* must have the shape above. An invalid one raises what the Python constructor raises: `ValueError` for `bits < 0` or `lo > hi`, `ZeroDivisionError` for a zero denominator.

**Guarantees.** Inside the domain, every function returns exactly the value of its Python twin; the shared semantics, outward rounding included, are those of the Python code. Every argument the Python twin rejects is rejected with the same exception type, though the message may differ. The Rust code follows the Python one step by step, so both choose the same enclosure, not merely two valid ones.

**Differences outside the domain.** These only concern resources, far beyond the sizes `ceexp` uses:

- the native side refuses results above `MAX_BITS` with `MemoryError`, while Python continues until memory runs out;
- Python shifts right by any amount (`n >> 2**70` is `0` or `-1`), while the native parameter must fit in 64 bits.

Until version 3, Python's `iroot_floor` also formed `x**(k - 1)` and ran out of memory for degrees in the billions. It now returns `1` as soon as `k` reaches the bit length of `n`, as the native one always did.

## Contract Version 3

Version 3 makes `ceexp` call the interval kernels of version 2 and adds the decimal prediction of `ceexp.compute.decimal_predict`. The lazy reals stay in Python ([ADR-0006](../adrs/0006-reales-perezosos-en-python-sobre-nucleos-nativos.md)): `NLPReal` keeps its expression graph, the cached interval of each node and its adaptive precision loop, and `PrecisionContext` stays a `ContextVar`. Each arithmetic step of a node goes through `ceexp.compute.interval_ops`, which forwards it to Rust when the operands are large enough.

All measurements below come from `benchmarks/bench_native_dispatch.py` on an Intel Core i5-10300H (Linux, CPython 3.12.3, Rust 1.100.0, release profile). Each point is the best of three runs, and a speed-up is the pure-Python time divided by the time with the Rust kernels, conversions included.

### Dispatch of `interval_ops`

A public function of `ceexp.compute.interval_ops` forwards a call when the native module is active, every interval argument is a `BinInterval` whose three fields are exact `int`, every parameter is an exact `int` that fits in a signed 64-bit integer, and the operands reach the size below. Under that size, crossing to Rust and back costs more than the kernel saves. The sizes are those of 4.3.0, measured again after the crossing became cheaper (#557) and the products in Python too (#556).

| Python function | Native kernel | Forwarded when | Speed-up at that size |
| :--- | :--- | :--- | ---: |
| `iv_mul(a, b, bits)` | `iv_mul` | `bits` ≥ 1,024 and both operands have ≥ 1,024 fractional bits | 1.2× |
| `iv_div(a, b, bits)` | `iv_div` | `bits` ≥ 768 and the divisor has ≥ 768 fractional bits | 1.1× |
| `iv_sqrt(a, bits)` | `iv_sqrt` | `bits` ≥ 192 | 1.2× |
| `iv_nth_root(a, n, bits)` | `iv_nth_root` | `n` ≥ 3, at every size (`n = 2` goes through `iv_sqrt`) | 2.4× (`n = 3`, 16 bits) |
| `iv_pow_int(a, exp, bits)` | `iv_pow_int` | `exp` other than −1, 0 and 1, at every size; `exp` = −1, `bits` ≥ 768 | 1.7× (`exp = 2`) and 3.0× (`exp = 7`), 16 bits; 1.4× (`exp = −1`) |
| `iv_from_rational(num, den, bits)` | `iv_from_rational` | `bits` ≥ 2,048 | 1.1× (40-bit terms), 2.7× (4,096 by 2,048 bits) |
| `div_floor(num, den)`, `div_ceil(num, den)` | `div_floor`, `div_ceil` | the divisor has over 30 bits and the division takes at least the work of 2,048 bits by 1,024 | 1.2× |
| `iroot_floor(n, k)`, `iroot_ceil(n, k)` | `iroot_floor`, `iroot_ceil` | `n` has ≥ 512 bits (`k = 2`), and at every size from `k = 3` on | 1.2× (`k = 2`), 1.3× (`k = 3`, 16 bits) |
| `iv_to_decimal_bounds(iv, digits)` | `iv_to_decimal_bounds` | `digits` ≥ 115 | 1.2× |
| `iv_to_decimal_rounded(iv, digits, rounding)` | `iv_to_decimal_rounded` | `digits` ≥ 115 and `rounding` is a `str` | 1.2× (`"nearest"`) |

One command measures the sizes: `benchmarks/bench_native_dispatch.py --part crossovers` times each public function with every call forwarded and with none, from 16 to 8,192 bits, the conversions, the `BinInterval` and the test of dispatch included. A size is the smallest one from which forwarding takes at most 0.9 of the time in Python in every case that it decides, there and at every larger size; what goes at every size takes at most 1.1 at each. The results are in `benchmarks/results/dispatch_x86_64.md` and `dispatch_aarch64.md`, which the CI job `calibrate (aarch64)` measured. The sizes are those of x86_64, which lose the least on the two machines together. On ARM the rule asks for 1,536 bits in `iv_mul`, and there a forwarded product of 1,024 bits takes 1.17 of its time in Python; from 1,536 on, x86_64 would take up to 1.7 times longer. It asks for a little more in `iv_sqrt`, `iv_from_rational` and `iroot_floor` with `k = 2`, where a call at the sizes of x86_64 takes 0.94, 0.98 and 0.90 of the time in Python, and for 1,536 bits in the integer quotients, which take 1.09 of it there on x86_64. At 65,536 bits the kernels are between 3.5 and 53 times faster (`--part kernels`). Forwarding a little earlier or later changes only speed, never a result.

The integer quotients go by the work of the division. Python takes a step for each digit of 30 bits of the quotient, and a step costs as much as 512 bits of divisor plus the divisor itself. So `m` by `n` bits take a time proportional to `(n + 512) (m − n)`, and a call crosses when that is at least the one of 2,048 bits by 1,024. A divisor of a single digit has a faster loop, and stays in Python.

The decimal conversions, in Python and in Rust, scale the endpoints by `5^digits` and shift them by `bits − digits` instead of multiplying them by `10^digits` and shifting by `bits`, and write one text when the endpoints agree (#433).

**Linear operations stay in Python.** `iv_add`, `iv_sub`, `iv_neg`, `iv_abs`, `iv_rescale`, `iv_from_int`, `iv_div_pos_int`, `rshift_floor` and `rshift_ceil` never forward. Through Rust, `iv_add` is 2.6 to 6.7 times slower than in Python from 256 to 65,536 bits, and `iv_rescale` 1.6 to 3.2 times slower, because converting the integers costs more than the operation. A product or quotient whose interval operand has few fractional bits (an exact integer, for instance) is linear too, and stays in Python, and so does a first power, which is a rescaling.

**Nested calls.** Inside the Python code of one function, the other public functions forward on their own terms, such as the square root behind `iv_nth_root(a, 2, bits)`.

**Cost of the test.** Below the sizes the test is a few type checks and integer comparisons. On 128-bit operands the public functions take the same time with and without `ceexp-core` loaded, within the noise of the measurement (`--part overhead`).

**`gmpy2`.** `interval_ops` does not use `gmpy2`: it computes with CPython `int` whether it is installed or not. The thresholds therefore compare Rust with CPython `int`, and there is no `gmpy2` path to keep above a size ([ADR-0005](../adrs/0005-aritmetica-de-enteros-grandes-dashu.md) §4).

### Decimal Prediction

| Native functions (positional only) | Python twins | Returns |
| :--- | :--- | :--- |
| `cylinder_engel(terms)`, `cylinder_pierce(terms)`, `cylinder_cf(terms)`, `cylinder_luroth(terms)` | `decimal_predict.cylinder_from_engel`, `cylinder_from_pierce`, `cylinder_from_cf`, `cylinder_from_luroth` | exact interval `(lo_num, lo_den, hi_num, hi_den)` |
| `predict_decimal(lo, hi, max_digits)` | `decimal_predict.predict_decimal_from_rational_interval` | `(frozen, negative, integer_part, digits, next_digit_range)` |

`ceexp` forwards every cylinder whose `terms` is a `list` or `tuple` of exact `int`, and every prediction whose `lo` and `hi` are `Fraction` and whose `max_digits` is an exact `int` from 0 to `2**63 - 1`. The four `predict_decimal_from_*` functions combine a cylinder and a prediction, so each makes two native calls.

There is no size threshold. The shortest Engel and continued-fraction cylinders (3 terms) take the same time on both sides, within noise, and every other case measured is faster natively: predictions by 1.2 to 18 times, and cylinders of 1,000 terms by 1.2 (continued fractions) to about 160 times (Pierce). The Python code adds fractions term by term, with a gcd at each step; the kernels evaluate each cylinder by Horner's scheme on integers (Engel, Pierce, Lüroth) or by convergents (continued fractions), and normalize once at the end. The values are the same.

`predict_decimal` returns `frozen = False` when not even the integer part is fixed, and the wrapper then returns the empty prediction, as Python does. Otherwise the wrapper builds the `DecimalPrediction` from the sign, the integer part and the frozen fractional digits. The returned fractions are already normalized: the wrapper builds them with `Fraction._from_coprime_ints` when CPython provides it (3.12 and later), which skips a second gcd, and with `Fraction(num, den)` elsewhere, which gives the same value.

### Rounding Modes

`PrecisionContext` offers four rounding modes for `NLPReal.digits`: `"truncate"` (toward zero), `"floor"` (toward −∞), `"ceil"` (toward +∞) and `"nearest"` (ties toward +∞). Each is the `rounding` argument of `iv_to_decimal_rounded`, so from 115 digits on the rounding runs natively. A real known to be an exact rational skips the intervals: since 4.2.0, `NLPReal.digits` rounds it with `divmod` in Python in every mode, as 4.1.0 did for `"truncate"` only, so a decimal boundary such as `1/10` in `"ceil"`, which lies inside every dyadic enclosure, no longer raises `PrecisionLimitError` (#424). The outward rounding of the enclosures is the semantics of every interval kernel. The two texts of `iv_to_decimal_bounds`, and of `iv_to_decimal_rounded` in `"truncate"`, are the endpoints truncated toward zero, digits rather than an enclosure: `[1/8, 1/8]` at two places gives `"0.12"` twice. The `"floor"` text of the lower endpoint and the `"ceil"` text of the upper one enclose the interval, and so do the two truncated texts of an interval with zero inside, which never agree. Since 4.2.0, `iv_to_decimal_enclosure(iv, digits)` returns that floor and that ceiling, the smallest interval of decimals with `digits` places that holds `iv`: `("0.12", "0.13")` for `[1/8, 1/8]` (#425). It stays in Python on every backend; its Rust kernel, `bin_interval::iv_to_decimal_enclosure`, has no twin in contract 14. Issue #255 calls the modes `ROUND_OUT`, `ROUND_HALF_EVEN`, `ROUND_FLOOR` and `ROUND_CEIL`, but `ceexp` has never defined those names and has no ties-to-even mode; version 3 changes neither.

### What Stays in Python

`NLPReal` (its graph, caches and adaptive loop) and `PrecisionContext`. With the arithmetic in Rust, `NLPReal.digits(n)` returns the same digits, with equal SHA-256 digests, in a fraction of the time. From about 1,220 digits on, a whole expression goes to Rust in one call ([ADR-0006](../adrs/0006-reales-perezosos-en-python-sobre-nucleos-nativos.md), digits on balls), and from 30,000 digits on, 99 % of each run is spent inside the kernels:

| Expression | Digits | Pure Python | With the Rust kernels | Speed-up | Time inside the kernels |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `sqrt(2) + 3^(1/3)/7` | 30 | 40 µs | 34 µs | 1.2× | 45 % |
| | 300 | 215 µs | 60 µs | 3.6× | 64 % |
| | 3,000 | 8.6 ms | 0.29 ms | 30× | 86 % |
| | 30,000 | 0.374 s | 6.2 ms | 61× | 99 % |
| | 300,000 | 17.8 s | 0.125 s | 143× | > 99.5 % |
| `(sqrt(2) sqrt(3) - 1/3)^3 / 5^(1/5)` | 30 | 78 µs | 58 µs | 1.3× | 32 % |
| | 300 | 466 µs | 99 µs | 4.7× | 58 % |
| | 3,000 | 18.7 ms | 0.46 ms | 41× | 92 % |
| | 30,000 | 0.840 s | 11.3 ms | 74× | 99 % |
| | 300,000 | 42.5 s | 0.168 s | 253× | > 99.5 % |

The runs at 300,000 digits are single runs. The last column comes from separate runs that time every native call. Measured again in 4.3.0, after the cheaper crossing (#557).

## Contract Version 4

Version 4 adds Rust twins of the constants of `ceexp.compute.constants` and of the transcendental functions of `ceexp.compute.constants` and `ceexp.compute.transcendentals`, and `ceexp` calls them at every precision. The measurements below come from `benchmarks/bench_native_transcendentals.py`, on the machine of version 3.

| Native functions (positional only) | Python twins | Returns |
| :--- | :--- | :--- |
| `pi_interval(bits)`, `e_interval(bits)`, `ln2_interval(bits)` | `constants.pi_interval`, `e_interval`, `ln2_interval` | dyadic interval |
| `exp_interval(x, bits)` | `constants.exp_interval` | dyadic interval |
| `ln_interval(x, bits)`, `atan_interval(x, bits)` | `transcendentals.ln_interval`, `atan_interval` | dyadic interval |
| `sin_cos_interval(x, bits)` | `transcendentals.sin_cos_interval` | pair of dyadic intervals `(sin, cos)` |
| `pow_real_interval(x, y, bits)` | `transcendentals.pow_real_interval` | dyadic interval |

**Since [version 15](#contract-version-15)** the elementary functions return the optimal enclosure, with other algorithms. What follows on `exp`, `ln`, `atan`, `sin_cos` and `pow_real` describes versions 4 to 14. Since 4.3.0 (#558) ln 2 is a sum of three other series, and π and e keep theirs; the three enclosures are the same as before ([sections 4.7 and 7](../elementary_functions.md#47-long-sums)).

### Dispatch

A public function forwards a call when the native module is active, `bits` is an exact `int` from 0 to `2**63 - 1`, and every interval argument is a `BinInterval` whose three fields are exact `int` and whose `bits` fits in a signed 64-bit integer (for `pow_real_interval`, both `x` and `y`). A negative `bits` stays in Python, which rejects it at once. `sin_interval`, `cos_interval` and `tan_interval` stay Python wrappers over `sin_cos_interval`; the quotient in `tan_interval` forwards on the terms of `iv_div`.

There is no size threshold. Each public function is faster with `ceexp-core` loaded at every precision measured, from 0 bits on, the Python wrapper and the conversions included. Pure-Python time / time with `ceexp-core` (best of three batches):

| Function | 0 bits | 64 | 256 | 1,024 | 4,096 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `pi_interval` | 4.2× | 2.9× | 2.9× | 4.2× | 6.1× |
| `e_interval` | 1.9× | 2.3× | 3.0× | 3.9× | 5.3× |
| `ln2_interval` | 1.9× | 2.0× | 2.5× | 3.3× | 4.1× |
| `exp_interval`, `exp(1/3)` | 7.9× | 5.7× | 4.7× | 6.1× | 7.2× |
| `ln_interval`, `ln(3)` | 5.9× | 6.0× | 5.2× | 7.5× | 8.7× |
| `atan_interval`, `atan(1/3)` | 11.3× | 7.8× | 6.0× | 8.2× | 9.0× |
| `sin_cos_interval`, `1/3` | 11.0× | 7.8× | 6.0× | 6.5× | 8.0× |
| `pow_real_interval`, `3^(1/3)` | 8.7× | 6.3× | 5.3× | 7.3× | 8.5× |

At 0 bits a call takes 4 to 181 µs in pure Python and 2 to 21 µs with `ceexp-core`; at 4,096 bits, 0.37 to 112 ms and 0.07 to 13 ms.

### Algorithms

Each kernel follows its Python twin step by step, so both return the same enclosure:

- π: the Chudnovsky series, summed by binary splitting and closed with the bound of its alternating remainder;
- e: `sum 1/k!`, summed by binary splitting. The Python code finds the number of terms by multiplying a factorial one factor at a time, which takes most of its time at a million digits. The kernel finds the same number with a galloping search over products of consecutive integers; its doc comment proves that both agree, and a unit test compares them;
- ln 2: `2 artanh(1/3) = (2/3) sum 1/((2k + 1) 9^k)`, summed by binary splitting;
- `exp(x)`: reduction modulo ln 2, halvings, the Taylor series, squarings, and an exact scaling by a power of two;
- `ln(x)`: reduction by a power of two, square roots while needed, then the series of `2 artanh((m - 1)/(m + 1))`;
- `atan(x)`: half-angle reductions `u -> u / (1 + sqrt(1 + u^2))`, then the alternating Taylor series;
- `(sin x, cos x)`: reduction modulo π/2, halvings, the Taylor series, then double-angle formulas;
- `x^y`: `exp(y ln x)`.

Binary splitting makes the constants fast up to a million digits and beyond:

| Constant | Digits | Rust | Pure Python | Speed-up |
| :--- | ---: | ---: | ---: | ---: |
| π | 10,000 | 2.5 ms | 17 ms | 6.7× |
| e | 10,000 | 1.1 ms | 7.8 ms | 7.4× |
| ln 2 | 10,000 | 21 ms | 92 ms | 4.4× |
| π | 100,000 | 84 ms | 0.59 s | 7.1× |
| e | 100,000 | 28 ms | 0.38 s | 13.5× |
| ln 2 | 100,000 | 0.78 s | 4.7 s | 6.1× |
| π | 1,000,000 | 2.2 s | 24 s | 11.3× |
| e | 1,000,000 | 0.74 s | 26 s | 34.9× |
| ln 2 | 1,000,000 | 17 s | 243 s | 14.3× |

These are single runs, and the enclosures are identical at every size, a million digits included. ln 2 is the slowest: its series gains about 3.17 bits per term, against more than 47 for π, so its binary splitting multiplies more and larger numbers. A faster series for ln 2, such as a combination of several artanh values, would change the enclosure, so it too would have to land in Python first.

The functions sum their Taylor series term by term at full precision, as the Python code does, so their cost grows faster than the square of the number of digits:

| Function | Digits | Rust | Pure Python | Speed-up |
| :--- | ---: | ---: | ---: | ---: |
| `exp(1/3)` | 1,000 | 2.3 ms | 16 ms | 6.9× |
| `ln(3)` | 1,000 | 5.9 ms | 48 ms | 8.2× |
| `atan(1/3)` | 1,000 | 4.8 ms | 43 ms | 9.0× |
| `sin`, `cos` of 1/3 | 1,000 | 2.4 ms | 18 ms | 7.7× |
| `3^(1/3)` | 1,000 | 8.2 ms | 65 ms | 8.0× |
| `exp(1/3)` | 3,000 | 25 ms | 0.18 s | 7.1× |
| `ln(3)` | 3,000 | 93 ms | 0.67 s | 7.2× |
| `atan(1/3)` | 3,000 | 80 ms | 0.64 s | 8.1× |
| `sin`, `cos` of 1/3 | 3,000 | 32 ms | 0.26 s | 7.9× |
| `3^(1/3)` | 3,000 | 0.12 s | 0.85 s | 7.2× |
| `exp(1/3)` | 10,000 | 0.37 s | 3.2 s | 8.7× |
| `ln(3)` | 10,000 | 1.9 s | 15 s | 8.1× |
| `atan(1/3)` | 10,000 | 1.7 s | 14 s | 8.6× |
| `sin`, `cos` of 1/3 | 10,000 | 0.61 s | 5.4 s | 8.9× |
| `3^(1/3)` | 10,000 | 2.3 s | 17 s | 7.6× |
| `exp(1/3)` | 30,000 | 4.8 s | — | — |
| `ln(3)` | 30,000 | 28 s | — | — |
| `atan(1/3)` | 30,000 | 25 s | — | — |
| `sin`, `cos` of 1/3 | 30,000 | 8.7 s | — | — |
| `3^(1/3)` | 30,000 | 33 s | — | — |

Single runs; at 30,000 digits only the kernels ran. In a separate native run at 100,000 digits, `exp(1/3)` took about 105 s and `ln(3)` about 11 minutes.

A faster method, such as binary splitting over the bits of the argument or the arithmetic–geometric mean, would return different enclosures, equally valid. It must therefore land in Python first, with its tests, and only then in Rust (`AGENTS.md` §2.2).

### Interval Products and Quotients

Version 4 changes how the kernels `iv_mul` and `iv_div` find their endpoints, and no result. Python took the least and the greatest of the four endpoint products, or of the four quotients rounded down and up. The kernels read the signs of the endpoints and form only the two products or quotients that can be extreme; for a product of two intervals that both straddle zero they still form all four. Python does the same since 4.2.1 for a quotient (#506) and since 4.3.0 for a product (#556), which forms all four when either factor straddles zero. A product always includes the one of the two largest magnitudes, so the size limit refuses the same calls as before. A unit test compares both definitions on every pair of intervals with endpoints from −5 to 5, at several scales. The thresholds of version 3 were measured before this change and stay as they are.

### Refusals

Besides the arguments that Python rejects, a kernel raises, and `ceexp` runs the Python code instead, in these cases:

1. **Size.** A working precision or a number above `MAX_BITS` (`MemoryError`). The precision is checked before any series is summed. The exponent of a power of two must also fit in a signed 64-bit integer: in `exp(x)` this fails only for `|x|` above about `6.4 × 10^18`.
2. **Wide arguments.** `exp` and `sin_cos` halve a wide argument and then square it, or apply the double-angle formulas, once per halving, so their numbers grow doubly exponentially with the width. In `exp` a huge `|x|` has the same effect, because the reduction by `k ln 2` uses ln 2 at a precision that does not grow with `|x|` and leaves a wide remainder. The kernels refuse once a number passes `MAX_BITS`.

In each case the Python code then behaves exactly as it does without `ceexp-core`. In the second case it does not finish in practice: it runs out of memory.

Up to 4.2.0 the kernels also refused the reductions that cannot progress, on which the Python loop never ended: `ln` when the reduced argument's lower end rounds to 0, so that its square roots stay 0, and `atan` when `1 + u^2` reaches down to 0, as for `[-1, 1]`, so that the quotient keeps `u` (past `-1` the square root of `1 + u^2` raised in Python). Since 4.2.1 (#504), there, and after `MAX_REDUCTION_STEPS = 1024` steps, both the kernels and Python take the value at each end of the interval, a point on which the reductions always end, since both functions increase: `[f(lo).lo, f(hi).hi]`, bit for bit on every backend. A `ceexp-core` 4.2.0 still refuses them and leaves them to this Python code, which gives the same enclosure, so the contract version stays 14.

### What Stays in Python

`zeta_bin_interval`, which bridges `ceexp.zeta` (ported in #259), the wrappers `sin_interval`, `cos_interval` and `tan_interval` (native since version 15), and the transcendental nodes of `NLPReal` (`exp`, `ln`, `log`, `sin`, `cos`, `tan`, `atan`, real powers and the constants `pi`, `e`, `ln2`), whose intervals now come from the kernels.

## Contract Version 5

Version 5 adds Rust twins of the certified expansions of `ceexp.expansions` and of the two loops of `ceexp.oppenheim`. Each kernel returns, as a `list[int]`, the terms shared by every point of an exact rational interval, or the terms of one exact rational. The measurements below come from `benchmarks/bench_native_expansions.py`, on the machine of version 3, with `gmpy2` 2.3.2.

| Native functions (positional only) | Python twins | Returns |
| :--- | :--- | :--- |
| `certify_rec(mode, lo, hi, d, max_terms, base_bits)`, `mode` one of `"engel"`, `"pierce"`, `"luroth"` | `expansions._certify_rec` | `list[int]` |
| `certify_rec_cf(lo_n, lo_d, hi_n, hi_d, max_terms, base_bits)` | `expansions._certify_rec_cf` | `list[int]` |
| `certify_greedy_interval(lo, hi, d, max_terms)` | `expansions._certify_greedy_interval` | `list[int]` |
| `oppenheim_expansion(num, den, max_terms, h, g, unit_term)` | the loop of `oppenheim.oppenheim_expansion` | `list[int]` |
| `oppenheim_interval_certifier(lo, hi, den, max_terms, h, g, unit_term)` | the loop of `oppenheim.oppenheim_interval_certifier` | `list[int]` |

The interval is `[lo/d, hi/d]`, or `[lo_n/lo_d, hi_n/hi_d]` for continued fractions. `max_terms` is `None` or a non-negative `int`, and `base_bits` is the recursion cutoff of the Python twin (`None` for continued fractions selects its default of 4,096 bits). `h` and `g` name the parameters of an Oppenheim scheme, each one of `"1"`, `"a"`, `"a-1"` and `"a+1"`, and `unit_term` is the scheme's term at `x = 1` (1 or 2). `oppenheim_expansion` takes `x = num/den` in lowest terms, and `oppenheim_interval_certifier` the endpoints over their least common denominator, as the Python loops build them.

### Dispatch

Every public function that certifies one of these expansions reaches the kernels through the private functions above, among others `certified_interval`, `certified_base_interval`, `certify_expansion`, `certify_rational_interval` and `verify_certificate`; `oppenheim_expansion` and `oppenheim_interval_certifier` call theirs directly. `ceexp.expansions` forwards a call when the native module is active and every integer argument is an exact `int` or a `gmpy2` integer, which it converts to `int`; a subclass of `int` stays in Python. `ceexp.oppenheim` forwards only the schemes whose `h` and `g` are the module's own functions for 1, a, a − 1 and a + 1, as in the presets `ENGEL`, `LUROTH`, `SYLVESTER` and `CANTOR_PRODUCT`; any other callable, even an equivalent one, stays in Python.

Without `gmpy2`, the `auto` backend forwards at every size. The kernels were faster than pure Python at every size measured: 2.0 to 5.7 times on the certified expansions from 2,000 to 200,000 digits (1.2 to 4.8 times at 200 digits), 1.5 to 3.7 times on the Oppenheim intervals and on the points with `g` other than 1, and 5.5 to 750 times on the Engel and Lüroth Oppenheim points. At 20 digits a certified expansion takes 5 to 15 µs on every path.

With `gmpy2` installed, GMP's arithmetic overtakes the kernels' big integers on large numbers (ADR-0005 §4), so `auto` keeps the `gmpy2` path above a size of the denominator; the explicit `rust` backend always forwards. The thresholds of 3.0 were measured on `dashu-int`. Version 4.2.0 measured them again on the integer engine of 4.1.0 (#426), with both paths in alternation (best of seven rounds, of three from 240,000 digits on, and of fifteen in a second run from 100 to 1,233 digits; the commands of the benchmark's docstring after the first). Each threshold is the power of two that keeps `auto` closest to the faster path: over every input measured, the largest ratio of the time of `auto` to that of the faster path is the smallest. Where the kernel was faster at every size measured, `auto` keeps `gmpy2` above the largest size measured, as in 3.0, unless the lead of the kernel held steady up to it: Lüroth and continued fractions, still 1.47 and 1.78 times faster than `gmpy2` at 8,388,610 bits (2,525,223 digits), and the Oppenheim intervals, 1.06 to 1.21 times faster at 4,194,307 bits (1,262,612 digits), have no threshold:

| Function | Size compared | `auto` keeps `gmpy2` above (in 3.0) | `gmpy2` time / Rust time |
| :--- | :--- | :--- | :--- |
| Engel (`certify_rec`) | bits of `d` | 2^21 bits, 631,305 digits (2^16) | 1.04 to 2.56 up to 1,048,577 bits; 0.96 to 1.10 from 1,162,675 to 2,097,154; 0.89 to 0.96 from 2,325,350 to 3,321,929; 1.03 at 4,194,307 and 8,388,610 |
| Pierce (`certify_rec`) | bits of `d` | 2^21 bits (2^16) | 1.04 to 2.44 up to 1,048,577 bits; 0.96 to 1.08 from 1,162,675 to 2,097,154; 0.89 to 0.96 from 2,325,350 to 3,321,929; 1.01 at 4,194,307 and 8,388,610 |
| Lüroth (`certify_rec`) | bits of `d` | none (2^21) | 1.47 to 7.48 at every size measured, 1.47 at 8,388,610 bits |
| continued fractions (`certify_rec_cf`) | bits of the larger denominator | none (2^18) | 1.75 to 8.65 at every size measured, 1.78 at 8,388,610 bits |
| greedy Egyptian fractions (`certify_greedy_interval`) | bits of `d` | 2^18 bits, 78,913 digits (2^6) | 1.00 to 1.48 up to 333 bits; 0.95 to 0.99 from 512 to 2,658; 1.04 to 1.47 from 4,096 to 262,144; 0.70 to 0.96 from 398,632 on |
| Oppenheim intervals, four presets | bits of the common denominator | none (2^14) | 1.03 to 4.08 at every size measured, up to 4,194,307 bits; 1.03 to 1.29 from 1,048,577 bits on |
| Oppenheim points, Sylvester and Cantor product (`g` other than 1) | bits of the denominator of `x` | 2^12 bits, 1,233 digits (2^10) | 1.05 to 1.39 up to 4,096 bits; 0.99 to 1.02 at 8,192; 0.90 to 0.97 from 16,384 to 65,535; 0.98 to 1.10 from 131,074 to 1,048,577 |
| Oppenheim points, Engel and Lüroth (`g = 1`) | — | none (none) | 6.4 to 1,311 from 308 to 315,653 digits |

A range covers the presets, or the runs at that size. Engel and Pierce were measured again from 996,579 to 3,321,929 bits, best of seven rounds, and three Oppenheim intervals at 1,494,868, 2,097,154 and 4,194,307 bits, best of three. The largest loss of `auto` against the faster path is 10 %, above their thresholds, on Engel at 2,097,154 bits and on the Oppenheim points at 262,144; below theirs, Engel and Pierce lose up to 4 % between 1,162,675 and 1,660,965 bits, and the greedy Egyptian fractions up to 5 % between 512 and 2,658. With the thresholds of 4.1.0, `auto` lost up to 2.07 times on the expansions (continued fractions at 398,632 bits) and up to 2.43 times on the Oppenheim intervals (Lüroth at 32,768 bits). Below their thresholds the kernels of the expansions are up to 8.7 times faster than `gmpy2` (continued fractions at 616 digits). The thresholds weigh time only. During a call the kernels hold two to four times as much memory as the `gmpy2` path: the peak resident set rose by 140 MiB against 39 MiB for Lüroth at 2,525,223 digits, and by 114 MiB against 38 MiB for continued fractions (`VmHWM`, one fresh process per call).

### Speed

The certified prefixes of the Copeland–Erdős interval `[L_n, L_n + 10^-n]` (`n` digits), through the private functions, with the argument types that the public functions pass them (best of three rounds up to 20,000 digits, then one; pure Python only up to 200,000 digits). Pure-Python time / Rust time:

| Expansion | 20 digits | 200 | 2,000 | 20,000 | 200,000 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Engel | 1.62× | 2.02× | 2.05× | 3.82× | 4.86× |
| Pierce | 1.15× | 1.96× | 2.03× | 3.54× | 5.68× |
| Lüroth | 2.15× | 4.76× | 4.25× | 3.56× | 3.99× |
| continued fraction | 1.74× | 4.04× | 2.92× | 2.92× | 5.05× |
| greedy Egyptian | 1.01× | 1.16× | 4.19× | 4.29× | 4.69× |

`gmpy2` time / Rust time, in the same runs:

| Expansion | 20 digits | 200 | 2,000 | 20,000 | 200,000 | 1,000,000 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Engel | 1.62× | 1.84× | 1.44× | 1.13× | 0.66× | 0.49× |
| Pierce | 1.07× | 1.44× | 1.28× | 1.02× | 0.76× | 0.64× |
| Lüroth | 2.47× | 5.38× | 3.92× | 2.42× | 1.33× | 0.95× |
| continued fraction | 1.77× | 4.11× | 2.54× | 1.55× | 0.98× | 0.64× |
| greedy Egyptian | 1.02× | 0.84× | 0.84× | 0.61× | 0.74× | 0.35× |

At a million digits the kernels take 0.66 to 2.1 s per expansion, and `gmpy2` 0.24 to 1.4 s.

The Oppenheim loops, on the same interval and at its lower end, with a cap of 400 terms on the points when `g` is 1 and of 12 otherwise (when `g` is not 1 the denominator grows at every step). Pure-Python time / Rust time:

| Scheme | 20 digits | 200 | 1,000 | 2,000 | 6,000 | 20,000 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Engel, interval | 1.85× | 2.40× | 2.01× | 2.19× | 1.66× | 1.60× |
| Engel, point | 5.55× | 7.75× | 29.90× | 53.83× | 144.33× | 442.91× |
| Lüroth, interval | 2.84× | 3.20× | 2.74× | 2.30× | 1.84× | 1.51× |
| Lüroth, point | 7.98× | 15.68× | 59.82× | 101.97× | 236.01× | 747.55× |
| Sylvester, interval | 1.58× | 1.87× | 1.87× | 1.98× | 2.11× | 2.05× |
| Sylvester, point | 3.66× | 2.41× | 1.76× | 1.79× | 1.68× | 2.07× |
| Cantor product, interval | 1.60× | 1.84× | 1.82× | 1.98× | 2.15× | 2.40× |
| Cantor product, point | 3.42× | 2.42× | 1.89× | 1.54× | 1.64× | 2.12× |

`gmpy2` time / Rust time, in the same runs:

| Scheme | 20 digits | 200 | 1,000 | 2,000 | 6,000 | 20,000 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Engel, interval | 1.94× | 2.25× | 1.77× | 1.59× | 1.13× | 0.91× |
| Engel, point | 5.50× | 5.08× | 13.83× | 20.14× | 40.57× | 93.94× |
| Lüroth, interval | 3.11× | 3.03× | 2.41× | 2.14× | 1.40× | 0.89× |
| Lüroth, point | 8.96× | 9.79× | 24.14× | 35.93× | 65.91× | 153.18× |
| Sylvester, interval | 1.68× | 1.50× | 1.32× | 1.31× | 1.04× | 0.92× |
| Sylvester, point | 2.32× | 1.35× | 0.77× | 0.68× | 0.50× | 0.43× |
| Cantor product, interval | 1.68× | 1.49× | 1.30× | 1.34× | 1.02× | 0.95× |
| Cantor product, point | 2.25× | 1.34× | 0.83× | 0.56× | 0.51× | 0.49× |

Every path returned the same terms at every size.

### Algorithms

Each kernel takes the steps of its Python twin that decide the result:

- **Engel and Pierce.** As `_certify_rec_map`: half-precision blocks are certified recursively on rounded copies, their composed affine maps are applied to the exact endpoints, and the endpoints are rounded outward when they grow wide. Rounding can end a prefix early, so the kernels round at the same points as Python and return the same, sometimes shorter, prefix.
- **Lüroth and continued fractions.** The exact endpoints are never rounded: both return the longest prefix shared by the whole interval, whichever blocks and batches find it. Their Lehmer-style batches therefore run on 62-bit machine words, with products in `i128`, where Python uses 240 and 200 bits (`_LUROTH_WORD_BITS`, `_CF_WORD_BITS`). That changes only speed, and the word-batch oracles of `tests/test_word_batch_kernels.py` check the prefixes independently.
- **Greedy Egyptian fractions.** Both endpoints are stepped exactly; a point gets at most 64 terms when `max_terms` is `None`, as in Python.
- **Oppenheim.** Both loops follow Python step by step, the outward rounding of the interval certifier included. The Python point loop divides each state by its greatest common divisor. When `g = 1`, `h(a)/g(a)` is an integer, the denominator never changes, and the kernel keeps it unreduced: `ceil(den/num)`, the test `num == den` and a zero remainder do not depend on a common factor, and with a fixed denominator the numerator alone identifies the state, so the terms and the detection of a periodic orbit are Python's. This is what makes the Engel and Lüroth points so much faster.

### Refusals

Besides the arguments that Python rejects, a kernel raises `ValueError`, and `ceexp` runs the Python code instead, in these cases:

1. **Outside the domain checked against Python.** Continued fractions with a negative endpoint or with `lo > hi`, Lüroth intervals beyond 1, Pierce intervals that reach 1, a non-positive denominator, an unknown `mode`, and recursion cutoffs below `MIN_BASE_BITS = 64` bits, below which the tests do not compare the kernels with Python. The public functions never pass any of these: they reject negative intervals, return no terms first, or use the default cutoff of 4,096 bits.
2. **Oppenheim schemes and orbits.** A value of `x` or an interval outside `(0, 1]`, an interval whose ends are equal or reversed (the public function sends a point to the point loop), an unknown factor, a unit term other than 1 or 2, a ratio `h(a)/g(a)` outside `(0, a − 1]`, and the periodic orbit of an exact rational without `max_terms`.
3. **Size.** A number above `MAX_BITS` (`MemoryError`).

In each case the Python code then behaves exactly as it does without `ceexp-core`, its exception messages included.

### What Stays in Python

- Argument checks, the digit parsing of the public functions, and every exception message.
- The Engel, Pierce and Lüroth expansions of a single rational point (`lo == hi`) in `ceexp.certificate`, a short loop over exact integers.
- The one-point functions `engel`, `pierce`, `luroth`, `continued_fraction` and `greedy_egyptian`, which `certified_interval` also uses for an expansion bound to a `guard` other than the default 40.
- Oppenheim schemes with other parameter functions.
- The certificate digests `terms_sha256` and `interval_sha256`: `hashlib` already computes SHA-256 in C, and at a million digits hashing the terms takes about a tenth of the certification (0.13 s of 1.34 s for the continued fraction).

## Contract Version 6

Version 6 adds Rust twins of the number-theoretic functions of `ceexp.residue`, of the root carry chains and quadratic-unit maps of `ceexp.experimental.rootchains`, of the series arithmetic behind the formal trees of `ceexp.laurent`, and of the polynomial arithmetic, Sturm sequences, root isolation and bisection of `ceexp.algebraic`. Polynomials travel as lists of `int` coefficients in ascending order with no trailing zero (the zero polynomial is the empty list), and rationals as `(numerator, denominator)` pairs in lowest terms with a positive denominator; the wrappers turn them back into `IntPolynomial` and `Fraction`. The measurements below come from `benchmarks/bench_native_algebraic.py`, on the machine of version 3, with `gmpy2` 2.3.2.

| Native functions (positional only) | Python twins | Returns |
| :--- | :--- | :--- |
| `is_probable_prime(n)` | `residue._is_prime_mr` | `bool` |
| `prime_factors(n)` | `residue._prime_factors` | sorted `list[int]` (the twin returns a `set`) |
| `multiplicative_order(a, p)`, `legendre_symbol(a, p)` | `residue.multiplicative_order`, `residue.legendre` | `int` |
| `concatenation_residues(primes, base)` | the loop of `residue.residues` | `(counts, residues)`, two `list[int]` |
| `root_chain(values, base, model, guard_bits, root_order)`, `model` `"A"` or `"B"` | the carry loops of `rootchains.certified_root_chain` | `(carries, remainders)`, a `list[int]` and a `list[float]` |
| `quad_unit_map(mode, a, b, c, d, steps)`, `mode` one of `"continued_fraction"`, `"engel"`, `"pierce"`, `"luroth"`, `"greedy_egyptian"` | `rootchains._run_quad_map` | `list[int]` |
| `series_inverse(coeffs, max_len)` | `laurent._ls_inv` | coefficients |
| `series_product(c1, c2, max_len)` | `laurent._ls_mul` | `(leading zeros, coefficients)` |
| `rational_series(num, den, n_terms)` | the loop of `laurent._rational_series_coeffs` | coefficients |
| `poly_gcd(a, b)`, `poly_square_free_part(p)` | `IntPolynomial.gcd`, `IntPolynomial.square_free_part` | a polynomial |
| `sturm_sequence(p, square_free)` | `algebraic.sturm_sequence` | a list of polynomials |
| `isolate_roots(p_sf, a, b)` | the bisection of `algebraic.isolate_roots` | a list of `(lo, hi)` |
| `root_bisect(p_sf, lo, hi, width_target, max_steps, check_simplest)` | `algebraic._bisect_loop` | `(lo, hi, steps)` |
| `poly_pseudo_rem(a, b, preserve_sign)`, `poly_exact_div(a, b)` | `IntPolynomial.pseudo_rem`, `IntPolynomial.exact_div` (not forwarded) | a polynomial |
| `sturm_variations(sequence, x)` | `algebraic.sturm_variations_at` (not forwarded) | `int` |
| `simplest_rational_between(lo, hi)` | `algebraic._simplest_rational_between` (not forwarded) | a rational |

In `root_bisect`, `width_target` is `None` or a rational and `max_steps` is `None` or an `int`, and at least one of them must be given. Since 4.2.0 (#431) both twins solve a binomial `c_0 + c_n x^n` with an irrational real root in closed form, whatever the number of steps: one integer `n`-th root gives the cell where the loop would stop, and the signs of the polynomial at its two ends confirm it. Any other polynomial, a rational root, and a binomial whose integers would pass the size limit of the native domain keep the loop; the cell and the number of steps are those of the loop. The last three rows are single steps that the other kernels take internally: `ceexp` does not forward them on their own (see What Stays in Python), and the differential tests compare them with their twins directly.

### Dispatch

- `ceexp.residue` forwards a call when every argument is an exact `int`. `residues` forwards the digit counts and residues of the primes that `first_primes` returns (version 1).
- `ceexp.experimental.rootchains` forwards `_run_quad_map`, behind `quadratic_unit_expansions`, and the carry loop of `certified_root_chain` (and so of `nth_root_chain`) after the public checks; the summary statistics stay in Python.
- `ceexp.laurent` forwards `_ls_inv`, `_ls_mul` and the coefficient loop of `_rational_series_coeffs` when every coefficient is exactly a `Fraction` or an `int` and the length is an exact `int`. The formal trees (`formal_pierce_tree`, `formal_engel_tree`, `formal_luroth_tree`, `formal_rational_tree`) and `trace_formal_branch` reach the kernels through them.
- `ceexp.algebraic` forwards `IntPolynomial.gcd`, `IntPolynomial.square_free_part` and `sturm_sequence` (and through them `poly_gcd`, `poly_square_free_part` and the Sturm sequences of `count_real_roots`), and two evaluation loops: the bisection of `isolate_roots`, and `_bisect_loop` behind `refine_root`, `certify_algebraic` and the other refinements. Trivial cases keep their Python shortcuts: a zero operand of `gcd`, a constant for `square_free_part`, a square-free part of degree below 2 in `isolate_roots`, and a point interval in `_bisect_loop`.

`ceexp.residue`, `ceexp.laurent`, and the gcd, square-free parts and Sturm sequences of `ceexp.algebraic` compute with CPython `int` whether `gmpy2` is installed or not, so they forward at every size. The quadratic-unit maps use `gmpy2.isqrt`, but the kernels were 1.8 to 3.9 times faster than `gmpy2` on every map measured, with states of up to 740,000 bits, so they forward at every size too.

The root chains and the evaluation loops use `gmpy2.isqrt`, `gmpy2.iroot` and `gmpy2` integers when `gmpy2` is installed, and `auto` then keeps the `gmpy2` path where GMP is faster (ADR-0005 §4); the explicit `rust` backend always forwards. Version 4.2.0 measured the thresholds again on the integer engine of 4.1.0 (#426), with both paths in alternation (best of seven rounds; second command in the benchmark's docstring), and chose them as for the expansions: each keeps `auto` closest to the faster path over every input measured, and where the kernels were faster at every size measured, `auto` keeps `gmpy2` above the largest:

| Function | Size compared | `auto` keeps `gmpy2` above (in 3.0) | `gmpy2` time / Rust time |
| :--- | :--- | :--- | :--- |
| `certified_root_chain`, root order `m` a power of two | `m · P̄`, with `P̄` the mean working precision: `max(128, guard_bits)` in Model A, and `(P_0 + guard_bits) / 2` in Model B, whose precision falls linearly from `P_0`, about `(N − 1) log₂ b + guard_bits` for `N` values in base `b`, to `guard_bits` | 2^16 bits (2^13) | 1.13 to 1.86 at every size measured, from 4,084 to 65,536 bits; 1.13 to 1.33 at 65,534 to 65,536 |
| `certified_root_chain`, other root orders | the same | 2^10 bits (every size) | 1.06 to 1.28 at 505 to 511.5 bits; 0.97 to 1.12 at 1,020 to 1,023; 0.84 to 0.96 at 2,044 to 2,047.5; 0.40 to 0.85 from 4,088 to 16,383.5 |
| `isolate_roots`, `_bisect_loop` | `d · k + c`, for a square-free part of degree `d` whose largest coefficient has `c` bits: `k` is the bits of the larger endpoint denominator plus the bisection steps the loop may take (to its width target or its step limit) in `_bisect_loop`, and the larger of 64 and the bits of the endpoint denominators in `isolate_roots` | 2^17 bits (2^14) | 1.28 to 4.92 at every size measured, from 1,025 to 131,072 bits; 1.28 to 2.32 from 128,366 to 131,072 |

A range covers the root orders 2, 4 and 8 (or 3, 5 and 7) in both models and in bases 2 and 10, and, for the evaluation loops, `refine_root` on `x^d − 2` for `d` = 2, 5 and 12 together with `isolate_roots` on eight roots `k/a`, `k = 1, …, 8`. The kernels take a root whose order is a power of two as repeated square roots, and any other order by Newton's iteration, where GMP's `mpz_root` is faster from about 2,000 bits on: the largest loss of `auto` against the faster path is 3 %, on a chain of cube roots in Model A at 1,023 bits. The lead of the kernels shrinks at each doubling of the size, for the square roots and for the evaluation loops alike, which is why `gmpy2` is kept above the largest size measured.

### Speed

Best of three rounds, the paths in alternation (first command in the benchmark's docstring). The Rust column uses the explicit `rust` backend, so it includes the sizes at which `auto` keeps `gmpy2`.

**Residues** (`ceexp.residue`):

| Call | Size | Rust | `gmpy2` / Rust | Python / Rust |
| :--- | :--- | ---: | ---: | ---: |
| `residues(n, 10)` | n = 1,000 | 272 µs | 5.37× | 5.41× |
| `residues(n, 10)` | n = 10,000 | 3.3 ms | 5.78× | 5.83× |
| `residues(n, 10)` | n = 100,000 | 40.4 ms | 6.08× | 6.42× |
| `multiplicative_order(10, p)` | p < 10,000 | 5.2 ms | 4.87× | 4.72× |
| `legendre(10, p)` | p < 10,000 | 3.26 ms | 3.83× | 3.82× |
| `multiplicative_order(10, p)` | p < 200,000 | 102 ms | 5.45× | 5.53× |
| `legendre(10, p)` | p < 200,000 | 60.8 ms | 4.13× | 4.11× |
| `_is_prime_mr` | 10,000 odd n from 30 bits | 9.91 ms | 3.64× | 3.64× |
| `_is_prime_mr` | 10,000 odd n from 62 bits | 17.7 ms | 4.66× | 4.59× |
| `_is_prime_mr` | 10,000 odd n from 65 bits | 32.2 ms | 3.29× | 3.32× |
| `_is_prime_mr` | 10,000 odd n from 201 bits | 131 ms | 2.52× | 2.51× |

**Root chains and quadratic units** (`ceexp.experimental.rootchains`):

| Call | Size | Rust | `gmpy2` / Rust | Python / Rust |
| :--- | :--- | ---: | ---: | ---: |
| `certified_root_chain(B, b = 2, m = 2)` | 100 primes | 198 µs | 1.76× | 1.91× |
| `certified_root_chain(B, b = 2, m = 3)` | 100 primes | 378 µs | 1.12× | 2.12× |
| `certified_root_chain(B, b = 10, m = 2)` | 100 primes | 223 µs | 1.73× | 2.14× |
| `certified_root_chain(B, b = 10, m = 3)` | 100 primes | 473 µs | 0.98× | 2.59× |
| `certified_root_chain(B, b = 2, m = 2)` | 1,000 primes | 2.55 ms | 1.73× | 2.55× |
| `certified_root_chain(B, b = 2, m = 3)` | 1,000 primes | 6.9 ms | 0.74× | 4.62× |
| `certified_root_chain(B, b = 10, m = 2)` | 1,000 primes | 3.7 ms | 1.62× | 4.50× |
| `certified_root_chain(B, b = 10, m = 3)` | 1,000 primes | 17 ms | 0.51× | 12.36× |
| `certified_root_chain(B, b = 2, m = 2)` | 4,096 primes | 17.1 ms | 1.54× | 5.09× |
| `certified_root_chain(B, b = 2, m = 3)` | 4,096 primes | 86.2 ms | 0.43× | 14.59× |
| `certified_root_chain(B, b = 10, m = 2)` | 4,096 primes | 64 ms | 1.04× | 8.55× |
| `certified_root_chain(B, b = 10, m = 3)` | 4,096 primes | 444 ms | 0.25× | 21.00× |
| `certified_root_chain(A, m = 2)` | 2,000 primes | 4.19 ms | 1.56× | 1.75× |
| `certified_root_chain(A, m = 3)` | 2,000 primes | 7.18 ms | 1.00× | 2.05× |
| `_run_quad_map(continued_fraction)` | C = 3, 1,000 steps | 370 µs | 2.61× | 2.39× |
| `_run_quad_map(continued_fraction)` | C = 3, 10,000 steps | 3.67 ms | 2.71× | 2.47× |
| `_run_quad_map(engel)` | C = 3, 12 steps | 168 µs | 1.80× | 1.93× |
| `_run_quad_map(engel)` | C = 3, 16 steps | 10.3 ms | 2.26× | 2.46× |
| `_run_quad_map(engel)` | C = 3, 18 steps | 102 ms | 2.97× | 3.30× |
| `_run_quad_map(pierce)` | C = 3, 16 steps | 404 µs | 1.89× | 2.12× |
| `_run_quad_map(pierce)` | C = 3, 20 steps | 11.8 ms | 2.42× | 2.57× |
| `_run_quad_map(pierce)` | C = 3, 24 steps | 499 ms | 3.47× | 3.60× |
| `_run_quad_map(luroth)` | C = 3, 16 steps | 16.8 µs | 3.30× | 3.31× |
| `_run_quad_map(greedy_egyptian)` | C = 3, 12 steps | 308 µs | 2.04× | 2.29× |
| `_run_quad_map(greedy_egyptian)` | C = 3, 16 steps | 22.9 ms | 3.24× | 3.47× |
| `_run_quad_map(greedy_egyptian)` | C = 3, 18 steps | 243 ms | 3.87× | 4.07× |

**Laurent series** (`ceexp.laurent`):

| Call | Size | Rust | `gmpy2` / Rust | Python / Rust |
| :--- | :--- | ---: | ---: | ---: |
| `_ls_mul(primes, 1/primes)` | 50 terms | 417 µs | 5.28× | 5.23× |
| `_ls_inv(primes)` | 50 terms | 355 µs | 6.18× | 6.15× |
| `_ls_mul(primes, 1/primes)` | 200 terms | 12 ms | 4.50× | 4.57× |
| `_ls_inv(primes)` | 200 terms | 11.9 ms | 4.66× | 4.71× |
| `_ls_mul(primes, 1/primes)` | 800 terms | 888 ms | 2.16× | 2.12× |
| `_ls_inv(primes)` | 800 terms | 915 ms | 2.30× | 2.34× |
| `formal_pierce_tree(primes)` | 80 terms, 4 steps | 413 ms | 2.67× | 2.58× |
| `formal_engel_tree(primes)` | 80 terms, 4 steps | 554 ms | 2.42× | 2.43× |
| `formal_luroth_tree(primes)` | 80 terms, 6 steps | 23.6 ms | 4.98× | 4.95× |

**Polynomials** (`ceexp.algebraic`):

| Call | Size | Rust | `gmpy2` / Rust | Python / Rust |
| :--- | :--- | ---: | ---: | ---: |
| `refine_root(x^2 - 2, [1, 2])` | 128 bits | 118 µs | 3.74× | 2.92× |
| `refine_root(x^2 - 2, [1, 2])` | 1,024 bits | 1.29 ms | 2.97× | 2.53× |
| `refine_root(x^2 - 2, [1, 2])` | 4,096 bits | 13.5 ms | 2.53× | 4.08× |
| `refine_root(x^2 - 2, [1, 2])` | 16,384 bits | 343 ms | 1.78× | 4.31× |
| `refine_root(x^5 - 2, [1, 2])` | 128 bits | 173 µs | 3.76× | 2.82× |
| `refine_root(x^5 - 2, [1, 2])` | 1,024 bits | 3.32 ms | 1.86× | 3.66× |
| `refine_root(x^5 - 2, [1, 2])` | 4,096 bits | 105 ms | 1.03× | 3.30× |
| `refine_root(x^5 - 2, [1, 2])` | 16,384 bits | 4.06 s | 0.72× | 2.60× |
| `refine_root(x^12 - 2, [1, 2])` | 128 bits | 284 µs | 2.87× | 2.70× |
| `refine_root(x^12 - 2, [1, 2])` | 1,024 bits | 14 ms | 1.26× | 4.29× |
| `refine_root(x^12 - 2, [1, 2])` | 4,096 bits | 657 ms | 0.91× | 3.05× |
| `isolate_roots(prod (7x - k))` | degree 8 | 75.7 µs | 10.89× | 9.60× |
| `isolate_roots(prod (7x - k))` | degree 16 | 1.17 ms | 4.74× | 4.74× |
| `isolate_roots(prod (7x - k))` | degree 24 | 5.3 ms | 3.34× | 2.89× |
| `sturm_sequence(dense)` | degree 10, 64-bit | 682 µs | 2.08× | 2.15× |
| `sturm_sequence(dense)` | degree 20, 64-bit | 4.22 ms | 3.04× | 2.39× |
| `sturm_sequence(dense)` | degree 20, 512-bit | 74.9 ms | 3.42× | 3.53× |
| `sturm_sequence(dense)` | degree 40, 64-bit | 31.4 ms | 3.42× | 3.28× |

**Single operations that stay in Python** (`ceexp.algebraic`), with the Rust column calling the kernel directly, conversions included:

| Call | Size | Rust | `gmpy2` / Rust | Python / Rust |
| :--- | :--- | ---: | ---: | ---: |
| `IntPolynomial.pseudo_rem` | degrees 12 and 11, 64-bit | 11.5 µs | 1.05× | 1.18× |
| `IntPolynomial.exact_div` | degrees 12 and 11, 64-bit | 12.5 µs | 0.52× | 0.51× |
| `IntPolynomial.pseudo_rem` | degrees 40 and 39, 64-bit | 35.9 µs | 0.76× | 0.76× |
| `IntPolynomial.exact_div` | degrees 40 and 39, 64-bit | 30.9 µs | 0.46× | 0.45× |
| `IntPolynomial.pseudo_rem` | degrees 12 and 11, 512-bit | 63.8 µs | 1.10× | 0.81× |
| `IntPolynomial.exact_div` | degrees 12 and 11, 512-bit | 28.4 µs | 0.68× | 0.74× |
| `IntPolynomial.pseudo_rem` | degrees 40 and 20, 512-bit | 1.23 ms | 3.25× | 3.26× |
| `IntPolynomial.exact_div` | degrees 40 and 20, 512-bit | 165 µs | 1.75× | 1.74× |
| `IntPolynomial.pseudo_rem` | degrees 12 and 11, 4,096-bit | 413 µs | 4.67× | 5.83× |
| `IntPolynomial.exact_div` | degrees 12 and 11, 4,096-bit | 158 µs | 3.52× | 3.04× |
| `sturm_variations_at` | degree 5 (64-bit), 64-bit point | 15.9 µs | 1.32× | 0.81× |
| `sturm_variations_at` | degree 12 (64-bit), 64-bit point | 76.5 µs | 0.76× | 0.73× |
| `sturm_variations_at` | degree 12 (64-bit), 4,096-bit point | 2.07 ms | 0.73× | 4.56× |
| `sturm_variations_at` | degree 20 (64-bit), 512-bit point | 511 µs | 0.89× | 3.15× |

Every path returned the same value at every size.

### Algorithms

Each kernel takes the steps of its Python twin that decide the result:

- **Primality.** Below `2^64`: trial division by the twelve primes up to 37, then Miller–Rabin to the same twelve bases, in machine words with 128-bit products (deterministic below `3.3 · 10^24`). From `2^64` on: the same, then the strong Lucas test with Selfridge's parameters (Baillie–PSW), step by step as `_strong_lucas_prp`, so both paths would give the same answer even on a Baillie–PSW pseudoprime.
- **Factors and orders.** Trial division up to 10,000, then Brent's variant of Pollard's rho with batched gcds. The random walks differ from Python's, but the set of prime factors is unique. The order of `a` divides `p − 1` and is found by dividing out its prime factors, as in Python.
- **Residues.** `r_b(n) = b^{d_b(n)} mod p_n` over the cumulative digit counts, in machine words.
- **Root chains.** As Python: the integer roots of `x` and of `x · 2^{mP}` bracket each fractional root to `2^{-P}`, Model B lowers the precision at each step with the lower bound shifted down and the upper bound shifted up, and a carry whose bounds disagree is refused. Each remainder is converted to a float as Python's correctly rounded integer division converts it.
- **Quadratic units.** Exact arithmetic on `(a + b√d) / c` in lowest terms, with floors from integer square roots, as `_run_quad_map`.
- **Laurent series.** The coefficient recurrences of the inverse, the truncated product and the Taylor series of `N(t)/D(t)`, on exact normalized rationals, skipping zero factors as Python does.
- **Polynomials.** Pseudo-remainders with Python's multipliers (sign-preserving or not), gcd by primitive pseudo-remainder sequences, square-free part `p / gcd(p, p')`, Sturm sequences of negated pseudo-remainders, signs by homogeneous evaluation at the numerator and denominator of a rational, and bisection with Python's stack order and its snaps to the simplest rational of an interval. Since 4.2.0 (#431) a binomial `c_0 + c_n x^n` with an irrational real root skips the loop: after `s` steps from `[lo, hi]` over a common denominator `d`, the loop keeps the cell `[(A + j w) / C, (A + (j + 1) w) / C]`, with `C = d · 2^s`, `A = 2^s · d · lo` and `w = d · (hi − lo)`, and `j = ⌊(⌊x C⌋ − A) / w⌋`, where `⌊|x| C⌋` is the integer `n`-th root of `⌊|c_0| C^n / |c_n|⌋`. The number of steps is the least that meets the width target, capped by the step limit, as in the loop. The loop snaps only to a rational root, the simplest rational of the interval or a midpoint, and the real roots of such a binomial are all irrational, so the closed form skips no snap.

### Refusals

Besides the arguments that Python rejects, a kernel raises `ValueError` or `ZeroDivisionError`, and `ceexp` runs the Python code instead, in these cases:

1. **Outside the domain.** A non-positive integer to factor, a modulus that is not prime (or not an odd prime, for the Legendre symbol), an `a` divisible by `p`, a base below 2, an empty or negative chain, a guard below 16 bits, a root order below 2, a base other than 1 in Model A or below 2 in Model B, an unknown map or model, an empty series or one whose constant term is zero, a zero divisor, a division that is not exact in `Z[x]`, the zero polynomial for a Sturm sequence, a reversed interval, an empty interval for the simplest rational, a bisection with neither a width target nor a step limit, and a polynomial whose coefficients end with a zero. The public functions check most of these first.
2. **Ambiguity.** A root-chain carry whose two bounds disagree. The precision schedules make this impossible; the Python loop would raise its own `RuntimeError`.
3. **Size.** A number above `MAX_BITS` (`MemoryError`).

In each case the Python code then behaves exactly as it does without `ceexp-core`, its exception messages included.

### What Stays in Python

- Argument checks and every exception message.
- The summary statistics of `certified_root_chain` (means, autocorrelations and discrepancies of the carries and remainders), on floats.
- The Engel and Pierce trace recurrences of `quadratic_unit_expansions`, two products per step on CPython `int`. Beyond about 12 steps they take most of its time on every path: the `k`-th Pierce trace has about `1.6 · 3^k` bits.
- `fibonacci_triple_residual`, `quad_rational_interval` and `lucas_sequence`.
- The formal Laurent trees: their branching, residues and certificates run in Python, and only the coefficient loops forward.
- In `ceexp.algebraic`, a single pseudo-remainder, exact division or count of sign variations (`IntPolynomial.pseudo_rem`, `IntPolynomial.exact_div`, `poly_pseudo_rem`, `sturm_variations_at`, and so the two counts of `count_real_roots`). Converting the operands costs about as much as the step itself: called directly, the kernels ran at 0.46 to 1.32 times the speed of `gmpy2` on the single steps measured with 64-bit and 512-bit coefficients (degrees 12 and 11, 40 and 39) and on the sign variations, and at 1.75 to 4.67 times on the longer divisions (degrees 40 and 20) and at 4,096 bits (last table above). The forwarded kernels take these steps internally.
- The other operations on one polynomial or one point (`eval`, `sign_at`, `derivative`, `content`, `primitive_part` and the arithmetic operators), the orchestration of `certify_algebraic`, and single calls of `_simplest_rational_between`.

## Contract Version 7

Version 7 adds Rust twins of the Riemann zeta enclosures of `ceexp.zeta`: one Euler–Maclaurin attempt (`_euler_maclaurin_zeta_once`, with the direct sum and the powers it needs), the direct path of `decimal_zeta_interval` for moderately large `s`, and the Bernoulli numbers `B_{2k}`. The Python code computes with `decimal.Decimal` endpoints, so the kernels reproduce the arithmetic of CPython's `decimal` module (libmpdec) on the operations `ceexp.zeta` uses, and return the same endpoints, coefficient and exponent alike. Decimals travel as strings `[-]<coefficient>E<exponent>`, the fields of `Decimal.as_tuple()`, which `Decimal(str)` reads back exactly; rationals travel as `(numerator, denominator)` pairs. The measurements below come from `benchmarks/bench_native_zeta.py`, on the machine of version 3, with `gmpy2` 2.3.2.

| Native functions (positional only) | Python twins | Returns |
| :--- | :--- | :--- |
| `zeta_euler_maclaurin(s, digits, n_cut, m_limit, prec)` | `zeta._euler_maclaurin_zeta_once` | `(status, a, b)`: `(0, lo, hi)` for the enclosure; `(1, remainder, "")` or `(2, width, "")` when that value exceeds `10^-digits`; `(3, "", "")` when the asymptotic series turns first; `(4, "", "")` when no term up to `m_limit + 1` brackets the remainder |
| `zeta_direct_path(s, digits, n_dir, prec)` | the second fast path of `decimal_zeta_interval` | `(True, lo, hi)`, or `(False, "", "")` when the tail or the width exceeds its target |
| `zeta_bernoulli_even(k)` | `zeta._bernoulli_even` | `(numerator, denominator)` in lowest terms |
| `zeta_power_endpoints(n, e, prec)` | `zeta._int_pow_rational_endpoints` (not forwarded) | `(lo, hi)` |
| `decimal_operation(op, a, b, prec, rounding)` | `decimal.Context(prec=prec, rounding=rounding, Emin=MIN_EMIN, Emax=MAX_EMAX).<op>` (not forwarded) | a decimal |
| `zeta_clear_cache()` | — | `None` |

`decimal_operation` takes `add`, `subtract`, `multiply`, `divide`, `plus`, `scaleb` (with an integer `b`), `next_minus`, `next_plus`, `compare`, `exp`, and `ln` of an integer `≥ 2`, under `ROUND_FLOOR`, `ROUND_CEILING` and `ROUND_HALF_EVEN` (`exp` and `ln` always round half-even, as in Python). The last three rows serve the tests and the benchmark: the differential tests compare `decimal_operation` and `zeta_power_endpoints` with libmpdec and with their Python twin, and `zeta_clear_cache` empties the Bernoulli table that the kernels share, for cold-start measurements.

### Dispatch

- `_euler_maclaurin_zeta_once` forwards every attempt. A failed attempt returns `None` in automatic mode; when the caller gave `n_cut` or `m_terms`, Python raises its own error from the status and the reported value (`_em_failure`), message included.
- `decimal_zeta_interval` forwards its direct path (`s > 1`, neither `n_cut` nor `m_terms` given) once Python has chosen the number of terms `n_dir`, in floating point as before.
- `_bernoulli_even` forwards, and with it the exact values `zeta(-n)` of `zeta_interval` and `decimal_zeta_interval`. Python keeps each value the kernel returns (`_NATIVE_BERNOULLI`): converting a numerator again takes longer than a lookup in the Python table, so a repeated lookup does not reach the kernel. The Python attempt keeps its own table for the quotients `B_{2k}/(2k)!`.

There is no threshold. `ceexp.zeta` computes with `decimal` whether `gmpy2` is installed or not; `gmpy2` carries only the integers of the tangent-number recurrence and the conversion of large integers to `Decimal`. The kernels were faster than `gmpy2` on every call measured (Speed below): 1.30 to 6.53 times on `decimal_zeta_interval` from 50 to 1,000 digits, warm or cold, and 2.78 to 6.42 times on the Bernoulli numbers from empty tables up to `k = 2,000`. Converting a numerator again would make a repeated lookup slower than the list lookup of the Python path, so Python keeps each value the kernel returns (Dispatch above); the lookups of `zeta(-n)` then run at 1.00 to 1.23 times the speed of `gmpy2`. Under the rule of ADR-0005 §4, `auto` therefore forwards at every size, as the explicit `rust` backend does.

### Speed

Best of three rounds, the paths in alternation (first command in the benchmark's docstring); the Bernoulli rows are the best of seven (second command). The Rust column uses the explicit `rust` backend, which is also what `auto` runs here. Every path returned the same endpoints, exponents included.

**`decimal_zeta_interval(s, digits)`, warm caches** (the Bernoulli numbers, and the decimal `B_{2k}/(2k)!` of the Python path, kept from earlier calls):

| `s` | Digits | Rust | `gmpy2` / Rust | Python / Rust |
| :--- | ---: | ---: | ---: | ---: |
| 2 | 50 | 403 µs | 3.94× | 3.96× |
| 3/2 | 50 | 517 µs | 3.67× | 4.13× |
| 9/4 | 50 | 654 µs | 3.37× | 3.83× |
| 1 + 10^−6 | 50 | 5.04 ms | 1.30× | 1.28× |
| 1/2 | 50 | 557 µs | 3.64× | 3.48× |
| 2/3 | 50 | 682 µs | 3.05× | 3.06× |
| −7/2 | 50 | 585 µs | 3.23× | 3.12× |
| 2/31 | 50 | 4.53 ms | 1.31× | 1.25× |
| 2 | 200 | 1.96 ms | 3.30× | 3.38× |
| 3/2 | 200 | 2.6 ms | 3.06× | 3.14× |
| 9/4 | 200 | 3.05 ms | 2.92× | 3.39× |
| 1 + 10^−6 | 200 | 25.3 ms | 2.77× | 2.70× |
| 1/2 | 200 | 3.12 ms | 2.70× | 3.22× |
| 2/3 | 200 | 3.84 ms | 2.84× | 2.96× |
| −7/2 | 200 | 2.92 ms | 2.88× | 2.97× |
| 2/31 | 200 | 25.2 ms | 2.69× | 2.91× |
| 2 | 1,000 | 43.9 ms | 2.09× | 2.06× |
| 3/2 | 1,000 | 61.1 ms | 3.30× | 3.29× |
| 9/4 | 1,000 | 987 ms | 6.48× | 6.42× |
| 1 + 10^−6 | 1,000 | 1.04 s | 6.20× | 6.19× |
| 1/2 | 1,000 | 53.4 ms | 3.11× | 3.14× |
| 2/3 | 1,000 | 74.5 ms | 3.34× | 4.02× |
| −7/2 | 1,000 | 66.2 ms | 3.38× | 3.42× |
| 2/31 | 1,000 | 1.03 s | 6.23× | 6.25× |

**`decimal_zeta_interval(s, digits)`, cold caches** (both emptied before each call, as for the first call of a process):

| `s` | Digits | Rust | `gmpy2` / Rust | Python / Rust |
| :--- | ---: | ---: | ---: | ---: |
| 2 | 50 | 390 µs | 5.04× | 4.89× |
| 3/2 | 50 | 484 µs | 4.78× | 4.49× |
| 9/4 | 50 | 590 µs | 4.48× | 4.23× |
| 1 + 10^−6 | 50 | 4.8 ms | 1.34× | 1.32× |
| 1/2 | 50 | 546 µs | 4.45× | 4.61× |
| 2/3 | 50 | 589 µs | 3.98× | 4.45× |
| −7/2 | 50 | 613 µs | 3.89× | 3.72× |
| 2/31 | 50 | 4.39 ms | 1.38× | 1.48× |
| 2 | 200 | 2.5 ms | 4.88× | 4.25× |
| 3/2 | 200 | 3.05 ms | 4.50× | 4.35× |
| 9/4 | 200 | 3.5 ms | 4.12× | 4.50× |
| 1 + 10^−6 | 200 | 26.7 ms | 2.81× | 2.73× |
| 1/2 | 200 | 3.25 ms | 4.16× | 3.99× |
| 2/3 | 200 | 3.73 ms | 4.18× | 4.37× |
| −7/2 | 200 | 3.31 ms | 3.93× | 4.16× |
| 2/31 | 200 | 26.2 ms | 2.79× | 2.79× |
| 2 | 1,000 | 64.6 ms | 4.64× | 5.32× |
| 3/2 | 1,000 | 76.9 ms | 4.90× | 5.65× |
| 9/4 | 1,000 | 1 s | 6.53× | 6.55× |
| 1 + 10^−6 | 1,000 | 1.08 s | 6.24× | 6.30× |
| 1/2 | 1,000 | 77.9 ms | 5.03× | 5.85× |
| 2/3 | 1,000 | 99.8 ms | 4.62× | 5.72× |
| −7/2 | 1,000 | 90.9 ms | 4.74× | 5.37× |
| 2/31 | 1,000 | 1.05 s | 6.36× | 6.43× |

**Bernoulli numbers** (`ceexp.zeta`): `B_{2k}` from empty tables, then the exact values `zeta(-n)`, `n = 2k − 1`, once both tables hold `B_{2k}`:

| Call | Size | Rust | `gmpy2` / Rust | Python / Rust |
| :--- | :--- | ---: | ---: | ---: |
| `_bernoulli_even(k)`, empty tables | k = 100 | 223 µs | 6.42× | 6.28× |
| `_bernoulli_even(k)`, empty tables | k = 500 | 15.1 ms | 4.26× | 5.47× |
| `_bernoulli_even(k)`, empty tables | k = 2,000 | 1.12 s | 2.78× | 4.65× |
| `zeta_interval(-n, 30)`, warm tables | n = 199 | 13.1 µs | 1.16× | 1.12× |
| `zeta_interval(-n, 30)`, warm tables | n = 999 | 16.5 µs | 1.00× | 1.02× |
| `zeta_interval(-n, 30)`, warm tables | n = 3,999 | 32 µs | 1.23× | 1.16× |

The narrowest margins, 1.3 times at 50 digits, belong to the two arguments whose powers `k^(−s)` go through `exp(e · ln k)`: `s = 1 + 10^−6` and `s = 2/31`. The same path is 2.7 to 2.9 times faster at 200 digits, and 6.2 to 6.6 times at 1,000 digits, where `s = 9/4` takes it too.

### Algorithms

Each kernel takes the steps of its Python twin that decide the result:

- **Decimal arithmetic.** `decimal.rs` holds a decimal as a sign, an integer coefficient and an exponent, and applies the rules of libmpdec that fix each result: rounding a coefficient to `prec` digits in the three modes; the exponent and the sign of zero in sums (including the sticky digit that stands for a far smaller operand, and `−0` under `ROUND_FLOOR`); products; quotients, whose exact results take the ideal exponent; `plus`, `scaleb`, `next_minus` and `next_plus`; comparisons; and Python's `min` and `max`, which keep the first of equal values. The exponent range is that of the contexts `ceexp.zeta` builds (`Emin = MIN_EMIN`, `Emax = MAX_EMAX`).
- **`ln` and `exp`.** libmpdec rounds both correctly, half to even. The kernels enclose the value with the binary-interval `ln` and `exp` of version 4, round both ends to `prec` digits, and return the result once both ends round alike; otherwise they retry with more bits (Ziv's strategy).
- **Powers.** As `_int_pow_rational_endpoints`: exact integer powers within a bit budget; binary exponentiation with outward rounding; integer roots `⌊(n · 10^{q·k})^{1/q}⌋` for `q = 2` and for small `q` at moderate precision; otherwise `exp(e · ln n)` at a guarded precision, widened by two units in the last place on each side.
- **Bernoulli numbers.** The tangent-number recurrence of Brent and Harvey, `T(j, 1) = (j − 1)!` and `T(j, k) = (j − k) T(j − 1, k) + (j − k + 2) T(j, k − 1)`, one column at a time, as `_ensure_bernoulli_even`. The kernel updates the column in place, on 64-bit limbs and in one pass per entry, where Python and `gmpy2` build a new integer for every product and sum. The column stays in one table shared by every call, which an Euler–Maclaurin attempt extends 16 indices at a time; then `B_{2k} = (−1)^{k−1} 2k T_k / (4^k (4^k − 1))` in lowest terms. Since 4.0.0 the column is kept divided by factorials, `U(j, k) = T(j, k) / (j − k)!`. Dividing the recurrence by `(j − k)!` gives `U(j, 1) = 1` and `U(j, k) = U(j − 1, k) + (j − k + 1)(j − k + 2) U(j, k − 1)`, and `U(j, j)` is `T_j` itself: one product by a word per limb instead of two, and 29% fewer limbs up to `k = 1,800`. The powers of 2 of `4^k (4^k − 1)` leave by a shift and its odd factor `4^k − 1` by a gcd. The tangent numbers, and so the Bernoulli numbers, are the same.
- **Euler–Maclaurin.** The direct sum `Σ_{k<N} k^{−s}`, where the power of a composite `k` is the product of those of its smallest prime factor and cofactor, the head `N^{1−s}/(s−1) + N^{−s}/2`, and the terms `B_{2j}/(2j)! · s(s+1)⋯(s+2j−2) · N^{−s−2j+1}` until one brackets the remainder, with every interval operation in Python's order and with its case analysis on the signs.

### Refusals

A kernel raises `ValueError`, `ZeroDivisionError` or `MemoryError`, and `ceexp` runs the Python code instead, in these cases:

1. **Outside the domain.** `n < 1`, a zero exponent, `s = 1`, `s ≤ 1` on the direct path, `n_cut` or `n_dir` below 1, or a zero precision. The public functions never pass these.
2. **Range.** An argument of `exp` whose magnitude reaches `10^16`, a decimal exponent beyond `±10^17`, or a precision beyond `2^32` digits.
3. **Rounding.** An `ln` or `exp` whose correct rounding is not decided within the precision limit of the retries; no input has reached it.
4. **Size.** A number above `MAX_BITS`, or a Bernoulli index beyond `2^32 − 1` (`MemoryError`).

In each case the Python code then behaves exactly as it does without `ceexp-core`, its exception messages included.

### What Stays in Python

- Argument checks, the pole guard, the `max_digits` estimates, and every exception message.
- The first fast path (`s` so large that `[1, 1 + 10^-digits]` encloses `zeta(s)`), and the choice of `n_dir`, `n_cut`, `m_terms` and the working precision of each retry, partly in floating point.
- `DecimalInterval` and its public arithmetic, and the conversion of an enclosure to `ExactInterval`. `zeta_bin_interval` of `ceexp.compute.constants` reaches the kernels through `zeta_interval`.
- The decimal cache of `B_{2k}/(2k)!` of the Python attempt (`_bernoulli_over_fact_decimal`): the kernel computes these quotients again in each attempt.

## Contract Version 8

Version 8 adds Rust twins of the generators of `ceexp.generators`: the primes, the k-almost primes, the primes and semiprimes of Z[1/b], the strict records of τ and τ_r, the terms of linear recurrences, and the decimal levels `D_k` of `ceexp.generators.rings`. A generator yields its terms one at a time, so version 8 brings the first native objects: a stream holds the state of one sequence (its sieve segment, or its heap of exponent vectors) behind a lock and hands out its terms a batch at a time. [ADR-0007](../adrs/0007-generadores-python-sobre-streams-nativos.md) records why the public generators stay Python generator functions over these streams. The measurements below come from `benchmarks/bench_native_generators.py`, on the machine of version 3.

| Native functions and methods (positional only) | Python twins | Returns |
| :--- | :--- | :--- |
| `prime_stream(limit, coprime_to)` | `iter_primes`; `iter_z_inv_b_primes` with `coprime_to = base` | a `PrimeStream` |
| `almost_prime_stream(k, limit, coprime_to)` | `iter_k_almost_primes` for `2 ≤ k ≤ 63`; `iter_semiprimes` and `iter_z_inv_b_semiprimes` with `k = 2` | an `AlmostPrimeStream` |
| `PrimeStream.next_batch(count)`, `AlmostPrimeStream.next_batch(count)` | the next `count` terms | `list[int]`, shorter than `count` only once the stream has ended |
| `record_stream(r, limit, max_exp, coprime_to, include_one)` | `iter_multiplicative_records` with `divisor_count_from_exponents` (`r` None: `iter_hcns`, `iter_coprime_hcns`) or with `tau_r_from_exponents` (`iter_tau_r_records` for `r ≥ 3`; since 4.2.0 the records of τ_1 and τ_2 are enumerated directly in Python, without a stream); since 4.2.0 the walk of `_tau_tree_records`, on the canonical tree with each score from the parent (#429) | a `RecordStream` |
| `RecordStream.next_record()` | the next `MultiplicativeRecord` | `(value, score, exponents, primes)`, or `None` once the stream has ended |
| `recurrence_stream(coeffs, init)`, `RecurrenceStream.next_batch(count)` | the terms of `iter_linear_recurrence` and `iter_kbonacci` after their initial values (not forwarded) | a `RecurrenceStream`; `list[int]` |
| `decimal_level_irreducibles(k, base)` | `decimal_level_irreducibles` | `list[int]` |
| `decimal_cross_level_uncovered(k, base)` | `decimal_cross_level_uncovered` | `list[int]` |

A limit, `coprime_to` or base is an unsigned 64-bit integer or `None`, except the limit of a record stream, an integer of any size up to `MAX_BITS`; `r` and `max_exp` are unsigned 32-bit integers. A method releases the GIL as a function does. A stream whose method raised may have advanced past terms it never returned, so it refuses every later call with `ValueError` (`Fused` in `generators.rs`); `ceexp` never calls it again.

### Dispatch

- The public generators remain Python generator functions: nothing runs, and no argument is checked, before the first term is requested. They are still generator objects, and a value sent into one is ignored (with a limit up to `2 · segment_size` the Python `iter_primes` delegates to a list, which rejects a value other than `None`; the stream path ignores it). The generator then forwards when the Rust backend is active and its arguments lie in the native domain: a limit that is `None` or an `int` up to `2^64 − 1` and at least the smallest limit of the stream (3 for the primes, 6 for the semiprimes, those of Z[1/b] included, and the first term `2^k` for the other k-almost primes; `PRIME_STREAM_MIN_LIMIT` and `SEMIPRIME_STREAM_MIN_LIMIT` in `ceexp.generators._streams`); a base or `coprime_to` from 1 to `2^64 − 1`; and a `segment_size` that Python accepts (`≥ 64` for the primes, `≥ 1` for the k-almost primes), which changes only the speed of the Python sieves. Below the smallest limits no stream is built: Python returns sooner (below).
- `ceexp.generators._streams.native_terms` asks a stream for 64 terms, then doubles each batch up to 65,536 terms, and stops at the first short batch. A caller that takes a few terms pays for a few, and the fixed cost of a call, about 0.2 µs, falls below a nanosecond per term. A record stream returns one record per call: its heap grows with every record, so it computes none in advance.
- If a stream refuses a batch (a prime or integer past `2^64 − 1`, a score past `2^64 − 1`, a failed allocation), the generator yields the rest of the sequence from its Python code, after skipping the terms already yielded, so the caller sees one sequence. Arguments outside the native domain take the Python path from the start, which raises its own exceptions.
- `iter_primorials` reaches the prime stream through `iter_primes`, and so does `iter_multiplicative_records` with a custom score; `iter_k_almost_primes` with `k = 1` is `iter_primes`.
- `decimal_level_irreducibles` and `decimal_cross_level_uncovered` forward every call. A refused call (`k` below its minimum, `base < 2`, a level of `base^k` flags that does not fit in memory) runs the Python code, which raises its own error.

There is no `gmpy2` threshold: the generators do not use `gmpy2`, so `auto` takes a stream wherever the explicit `rust` backend does. The smallest limits play the part of the size thresholds of version 3: below them, crossing to Rust and back costs more than the stream saves (Speed below). With limit 2 for the primes and 4 or 5 for the semiprimes, those of Z[1/10] included, the Python generators return in 0.8 to 2.1 µs, and a stream, built and drained by the public generator, took 1.1 to 2.4 times as long (Python / Rust from 0.41 to 0.89). From those limits on, the streams were faster than Python on every forwarded call in the tables, and the gap grows with the length of the sequence: 1.05 to 2.4 times on the shortest calls of the primes and semiprimes (limits from 3 or 6 to 100), 3.1 to 4.9 times on longer runs of primes, 3.8 to 24 times on the semiprimes, 16 to 21 times on the 3-almost primes, 4.0 to 19 times on the primes and semiprimes of Z[1/10], 3.6 to 71 times on runs of 10 to 200 records, and 4.0 to 22 times on the decimal levels. Short runs of records gain most: the Python walk takes its primes from an unbounded `iter_primes()`, whose first segment cost about 1.8 ms until 4.2.0 (below), and the record stream from a sieve of 2^12 odd numbers.

**Linear recurrences stay in Python.** `iter_linear_recurrence` and `iter_kbonacci` never forward. A term costs Python one or a few big-integer additions, and converting it into a Python `int` costs more: the native stream, drained as `ceexp` would drain it, took 1.7 to 8.3 times as long as the Python generator (Python / Rust from 0.12 to 0.60, last table below). The kernel stays in the contract for the differential tests and for a later function that needs only selected terms.

### Speed

Best of three rounds, the paths in alternation (first command in the benchmark's docstring); the two tables of the shortest calls are the best of seven (second command), since those calls take microseconds. Each row consumes a public generator as a program would, with `take` or `list`, conversions included. The Rust column uses the explicit `rust` backend, which is also what `auto` runs here. The generators do not use `gmpy2`, so the `gmpy2` backend runs the Python code and has no column. Every path returned the same terms.

**Primes and k-almost primes** (`ceexp.generators.primes`, `ceexp.generators.rings`): the first `n` terms, or every term up to a limit `L`. The rows of the primes, here and among the shortest calls below, measured the sieves as they were before 4.2.0. Since 4.2.0 both sieves start with a short segment and double it (#430): the first 1 to 100 primes take 0.062 to 0.165 times as long through the stream and 0.010 to 0.018 times as long in Python, best of each process against 4.1.0, and the long runs keep their times on both paths:

| Call | Size | Rust | Python / Rust |
| :--- | :--- | ---: | ---: |
| `take(iter_primes(), n)` | n = 1,000 | 397 µs | 4.60× |
| `take(iter_primes(), n)` | n = 100,000 | 11.2 ms | 3.20× |
| `take(iter_primes(), n)` | n = 1,000,000 | 100 ms | 4.89× |
| `list(iter_primes(limit=L))` | L = 1,000 | 13.2 µs | 3.10× |
| `list(iter_primes(limit=L))` | L = 100,000 | 812 µs | 4.16× |
| `list(iter_primes(limit=L))` | L = 10,000,000 | 69.2 ms | 4.34× |
| `take(iter_semiprimes(), n)` | n = 1,000 | 685 µs | 16.18× |
| `take(iter_semiprimes(), n)` | n = 100,000 | 13.4 ms | 17.91× |
| `list(iter_semiprimes(limit=L))` | L = 1,000 | 24.6 µs | 3.84× |
| `list(iter_semiprimes(limit=L))` | L = 2,000,000 | 53.3 ms | 4.19× |
| `list(iter_semiprimes(limit=L))` | L = 10,000,000 | 217 ms | 24.44× |
| `take(iter_k_almost_primes(3), n)` | n = 1,000 | 870 µs | 15.76× |
| `take(iter_k_almost_primes(3), n)` | n = 100,000 | 12.1 ms | 17.24× |
| `list(iter_k_almost_primes(3, limit=L))` | L = 10,000 | 222 µs | 19.87× |
| `list(iter_k_almost_primes(3, limit=L))` | L = 1,000,000 | 25.7 ms | 20.67× |
| `take(iter_z_inv_b_primes(10), n)` | n = 1,000 | 471 µs | 5.44× |
| `take(iter_z_inv_b_semiprimes(10), n)` | n = 1,000 | 938 µs | 13.84× |
| `take(iter_z_inv_b_primes(10), n)` | n = 100,000 | 12.5 ms | 3.96× |
| `take(iter_z_inv_b_semiprimes(10), n)` | n = 100,000 | 23.2 ms | 18.69× |

**Records of τ and τ_r** (`ceexp.generators.composite`). The rows of `iter_tau_r_records(2)`, here and among the shortest calls below, measured the record stream of this version. Since 4.2.0 the public function enumerates the records of τ_1 and τ_2 directly in Python on every backend (#428), from the products of primorials of the Double-Primorial Theorem. Under the `rust` backend it takes 0.11 times the time of the stream for the records below `10^800`, and 0.62 times for the first record in a new process; `record_stream` still serves those scores when called directly. Since 4.2.0 the stream also walks the canonical tree of the exponent vectors, with each score from that of the parent (#429): against the stream of 4.1.0 it gives the records of τ_3 to τ_5 2.73 to 3.28 times faster, and those of τ 2.23 to 2.66 times, so the Rust times below, measured before, are upper bounds:

| Call | Size | Rust | Python / Rust |
| :--- | :--- | ---: | ---: |
| `take(iter_hcns(), n)` | n = 10 | 26.7 µs | 68.59× |
| `take(iter_hcns(), n)` | n = 100 | 3.16 ms | 4.07× |
| `take(iter_hcns(), n)` | n = 200 | 129 ms | 3.65× |
| `list(iter_hcns(limit=L))` | L = 10^6 | 193 µs | 12.10× |
| `list(iter_hcns(limit=L))` | L = 10^18 | 21.1 ms | 4.73× |
| `take(iter_coprime_hcns(10), n)` | n = 10 | 27.7 µs | 70.29× |
| `take(iter_coprime_hcns(10), n)` | n = 100 | 14.4 ms | 3.63× |
| `take(iter_tau_r_records(2), n)` | n = 10 | 27.7 µs | 71.08× |
| `take(iter_tau_r_records(2), n)` | n = 40 | 101 µs | 20.84× |
| `take(iter_tau_r_records(3), n)` | n = 40 | 146 µs | 17.94× |

**Decimal levels `D_k`, base 10** (`ceexp.generators.rings`):

| Call | Size | Rust | Python / Rust |
| :--- | :--- | ---: | ---: |
| `decimal_level_irreducibles(k)` | k = 1 | 0.908 µs | 3.98× |
| `decimal_level_irreducibles(k)` | k = 2 | 6.77 µs | 8.32× |
| `decimal_level_irreducibles(k)` | k = 3 | 128 µs | 8.23× |
| `decimal_level_irreducibles(k)` | k = 4 | 2.08 ms | 8.18× |
| `decimal_level_irreducibles(k)` | k = 5 | 24.7 ms | 10.62× |
| `decimal_cross_level_uncovered(k)` | k = 2 | 1.39 µs | 6.61× |
| `decimal_cross_level_uncovered(k)` | k = 3 | 11.1 µs | 8.15× |
| `decimal_cross_level_uncovered(k)` | k = 4 | 115 µs | 14.21× |
| `decimal_cross_level_uncovered(k)` | k = 5 | 1.06 ms | 16.11× |
| `decimal_cross_level_uncovered(k)` | k = 6 | 11.7 ms | 21.94× |

**Shortest calls that reach a stream** (best of seven rounds): the smallest limits, one term or one record:

| Call | Size | Rust | Python / Rust |
| :--- | :--- | ---: | ---: |
| `list(iter_primes(limit=L))` | L = 3 | 1.76 µs | 1.05× |
| `list(iter_primes(limit=L))` | L = 10 | 1.86 µs | 1.46× |
| `list(iter_primes(limit=L))` | L = 100 | 3.03 µs | 2.28× |
| `list(iter_semiprimes(limit=L))` | L = 6 | 2.32 µs | 1.17× |
| `list(iter_semiprimes(limit=L))` | L = 10 | 2.46 µs | 1.21× |
| `list(iter_semiprimes(limit=L))` | L = 100 | 4.5 µs | 2.41× |
| `list(iter_k_almost_primes(3, limit=L))` | L = 8 | 2.39 µs | 4.51× |
| `list(iter_k_almost_primes(3, limit=L))` | L = 100 | 3.94 µs | 8.60× |
| `list(iter_z_inv_b_primes(10, limit=L))` | L = 3 | 2 µs | 1.44× |
| `list(iter_z_inv_b_primes(10, limit=L))` | L = 100 | 3.1 µs | 3.04× |
| `list(iter_z_inv_b_semiprimes(10, limit=L))` | L = 6 | 2.29 µs | 1.44× |
| `list(iter_z_inv_b_semiprimes(10, limit=L))` | L = 300 | 6.84 µs | 5.15× |
| `list(iter_hcns(limit=L))` | L = 1 | 2.91 µs | 585.54× |
| `list(iter_hcns(limit=L))` | L = 2 | 6.65 µs | 257.34× |
| `list(iter_hcns(limit=L))` | L = 10 | 10.7 µs | 168.28× |
| `take(iter_primes(), 1)` | 1 term | 278 µs | 6.43× |
| `take(iter_semiprimes(), 1)` | 1 term | 563 µs | 19.09× |
| `take(iter_hcns(), 1)` | 1 record | 2.86 µs | 1.10× |
| `take(iter_hcns(include_one=False), 1)` | 1 record | 5.62 µs | 303.25× |
| `take(iter_tau_r_records(2), 1)` | 1 record | 6.76 µs | 253.86× |

**Below the smallest limits, not forwarded** (best of seven rounds). `ceexp` runs these calls in Python; the Rust column lowers the smallest limits to the first terms, 2 and 4, so that the public generator takes its terms from a stream:

| Call | Size | Rust | Python / Rust |
| :--- | :--- | ---: | ---: |
| `list(iter_primes(limit=L))` | L = 2 | 2.03 µs | 0.41× |
| `list(iter_z_inv_b_primes(10, limit=L))` | L = 2 | 1.75 µs | 0.89× |
| `list(iter_semiprimes(limit=L))` | L = 4 | 3.89 µs | 0.55× |
| `list(iter_z_inv_b_semiprimes(10, limit=L))` | L = 4 | 2.35 µs | 0.79× |
| `list(iter_semiprimes(limit=L))` | L = 5 | 2.26 µs | 0.56× |
| `list(iter_z_inv_b_semiprimes(10, limit=L))` | L = 5 | 2.31 µs | 0.81× |

**Linear recurrences, not forwarded** (`ceexp.generators.patterns`). The Rust column drains the native stream as `ceexp` would if it forwarded them:

| Call | Size | Rust | Python / Rust |
| :--- | :--- | ---: | ---: |
| `take(iter_kbonacci(2), n)` | n = 100 | 56.7 µs | 0.25× |
| `take(iter_kbonacci(2), n)` | n = 10,000 | 31.2 ms | 0.12× |
| `take(iter_kbonacci(5), n)` | n = 10,000 | 38.9 ms | 0.12× |
| Pell numbers, `a_n = 2 a_(n-1) + a_(n-2)` | n = 1,000 | 1.73 ms | 0.57× |
| Pell numbers, `a_n = 2 a_(n-1) + a_(n-2)` | n = 10,000 | 46.3 ms | 0.37× |
| `a_n = 3 a_(n-1) - 2 a_(n-2) + 5 a_(n-3)` | n = 1,000 | 1.92 ms | 0.60× |

### Algorithms

Each stream takes the steps of its Python twin that decide the sequence:

- **Primes.** The segmented sieve of `sieve.rs` (version 1), on the wheel of 30 since 4.0.0. A bounded stream sizes its segments to its range, as `primes_up_to` does, and `coprime_to = b` drops the primes that divide `b`. Since 4.2.0 (#430) every stream starts with a segment of 1,024 odd candidates and doubles each later one up to that size, or up to 491,520 odd candidates for an unbounded stream: a caller that takes a few primes of an unbounded stream sieves 2,160 integers instead of 983,040, and a long stream reaches full segments after nine doublings.
- **k-almost primes.** A segmented sieve over all integers. For each integer of a segment `[low, high]`, the stream counts the prime powers `p^e ≤ high` with `p ≤ ⌊√high⌋` that divide it and multiplies the primes of those powers. If the product falls short of the integer, the quotient is one more prime, above `√high`. The integer has `Ω(n) = k` when the count, with that prime, equals `k`. A segment spans about `2√low` integers, at least 2^16 and at most 2^22: up to `low` near 2^42, every base prime then divides at least two integers of each segment. Python divides a copy of each integer by its small prime factors instead, and checks whether the cofactor exceeds 1; the stream multiplies, which spares a division per prime factor.
- **Records.** The walk of `iter_multiplicative_records`: a binary min-heap of exponent vectors `e_0 ≥ e_1 ≥ … ≥ 1` on the smallest allowed primes, ordered by `n`, with the same two children per vector and the same set of values seen. Scores are 64-bit: τ as the product of the `e_i + 1`, τ_r by the closed forms for `r ≤ 2` and otherwise as the coefficient `[x^r] Π (1 + x + … + x^{e_i})`, which is 0 when `r` exceeds `Ω(n)`.
- **Recurrences.** The running sum of the k-bonacci fast path when every coefficient is 1, and the sum of the products of the coefficients and the window otherwise.
- **Decimal levels.** The marking loops of the Python functions, with one flag per numerator and the products `a · c` in 128-bit integers.

### Refusals

A factory or a method raises `ValueError`, `OverflowError`, `TypeError` or `MemoryError`, and `ceexp` runs the Python code instead, in these cases:

1. **Outside the domain.** `k` outside 2 to 63, a zero `coprime_to` or `max_exp`, empty `coeffs` or `init` of another length, a level `k` below 1 (below 2 for the uncovered numerators), or `base < 2`. The public generators pass these only when Python rejects them too, and Python then raises its own error.
2. **Range.** A limit, base or `coprime_to` outside 0 to `2^64 − 1`, `r` or `max_exp` outside 0 to `2^32 − 1`, an `include_one` that is not a `bool`, or an argument that is not an `int` (`OverflowError`, `TypeError`).
3. **End of the machine integers.** A prime or k-almost-prime stream with no limit that would pass `2^64 − 1`, or a record stream whose score or next prime would (`MemoryError`). No run can reach these.
4. **Size.** A record value or recurrence term above `MAX_BITS`, or a failed allocation (`MemoryError`).
5. **A failed stream.** Every call after a refusal (`ValueError`).

In each case the Python code then behaves exactly as it does without `ceexp-core`, its exception messages included.

### What Stays in Python

- The generator functions, their argument checks and error messages, the batch sizes, and the hand-over to Python after a refusal (`ceexp.generators._streams`).
- `iter_multiplicative_records` with a custom score, `MultiplicativeRecord`, and the scores `divisor_count_from_exponents` and `tau_r_from_exponents`; `iter_primorials` takes its primes from the prime stream.
- The linear recurrences and the calls below the smallest limits of the streams (Dispatch above), the polynomial, geometric, power, factorial and pattern generators, the filtering and mapping combinators, and the irrational expansions of `ceexp.generators.irrationals`.

## Contract Version 9

Version 9 adds Rust twins of the operators of `ceexp.operators`: the radical, the modular power residue `b^n mod n` and the digits of an integer in a base; windows of radicals and residues over a list, tuple or range, for the lazy operators; and the digit builders, that is, the zero-padded concatenations, the staircase and the radical embedding. Long windows run on a thread pool of `ceexp-core` (Threads below). [ADR-0008](../adrs/0008-operadores-con-ventanas-nativas-y-rayon-opcional.md) records why the lazy operators read only lists, tuples and ranges ahead. The measurements below come from `benchmarks/bench_native_operators.py`, on the machine of version 3.

| Native functions (positional only) | Python twins | Returns |
| :--- | :--- | :--- |
| `rad(n)` | `rad`; the terms of `rad_sequence`, and those of `diag_rad` whose product is at most `2^64 − 1` | `int` |
| `rad_lcm(a, b)` | the terms `rad(a * b)` of `diag_rad` whose product passes `2^64 − 1`, as `lcm(rad(a), rad(b))` | `int`, below `2^128` |
| `power_residue(n, base)` | `pow(base, n, n)` in `modular_power_residue` (and so in `normalized_residue_fraction` and `mobius_teichmuller_antiseq`) and in the terms of `iter_modular_residue` and `extinction_mask` | `int` |
| `format_in_base(n, base)` | `format_in_base` | `str`, letters in upper case |
| `rad_window(seq, start, count)`, `rad_lcm_window(seq_a, seq_b, start, count)`, `power_residue_window(seq, start, count, base)` | up to `count` terms of `rad_sequence`, `diag_rad` and `iter_modular_residue`, from the element at index `start` on | `list[int]`, which stops before the first element the kernel does not take |
| `pad_const_digits(seq, zeros, max_terms, max_digits, base)` | `concat_digits` (`zeros = 0`) and `pad_const` | `str` |
| `pad_linear_digits(seq, start_zeros, step, max_terms, max_digits, base)` | `pad_linear` | `str` |
| `cross_pad_digits(values, zeros_seq, max_terms, max_digits, cap_zeros, base)` | `cross_pad` | `str` |
| `hex_combine_digits(values, zeros_seq, mod_seq, max_terms, max_digits, cap_zeros, base)` | `hex_combine` | `str` |
| `staircase_digits(seq, terms, base)` | `staircase_digits` | `str` |
| `radical_embed_digits(n, base, min_primes)` | `radical_embed_digits`, with `min_primes = None` passed as 0 | `str` |

A sequence argument is exactly a `list`, `tuple` or `range`, not a subclass. A function reads the elements it needs while it holds the GIL, which runs no Python code, and then releases the GIL for its kernel. It refuses a range whose start or step passes 128 bits, or whose length passes `isize::MAX`. The radicals and residues take the elements that are exactly `int`s from 1 to `2^64 − 1`; the concatenations take terms and zero counts from 0 to `2^64 − 1`, and any `int` as a modulus of `hex_combine`; the staircase takes terms from 1. The other arguments (`n`, `base`, `zeros`, `start_zeros`, `step`, `terms`, `min_primes`, and `max_terms`, `max_digits` and `cap_zeros` unless `None`) are unsigned 64-bit integers, the bases of the digits run from 2 to 36, and `format_in_base` takes an `int` of any size up to `MAX_BITS`.

### Dispatch

- **Scalars.** `rad` forwards an `int` from `RAD_NATIVE_MIN = 2^7` to `2^64 − 1`; the power residue an `int` `n` from `POW_NATIVE_MIN = 2^12` to `2^64 − 1`, with an `int` base from 0 to `2^64 − 1`; and `format_in_base` an `int` of at least `FORMAT_NATIVE_MIN_DIGITS = 5` digits (`n ≥ base^4`) in a base other than 10, which keeps `str()`. Below these thresholds Python returns sooner (Speed below). `diag_rad` takes the radical of a product past `2^64 − 1` of two factors up to `2^64 − 1` from `rad_lcm`.
- **Lazy operators** (`rad_sequence`, `diag_rad` and `iter_modular_residue`, and `extinction_mask` through it). They remain Python generator functions: nothing runs, and no argument is checked, before the first term is requested. When their sequence is an exact `list`, `tuple` or `range` of at least `WINDOW_MIN_LENGTH = 16` elements (both sequences for `diag_rad`), and the base of `iter_modular_residue` is an `int` from 0 to `2^64 − 1`, `ceexp.operators._batches.native_windows` reads it ahead: a window of 64 elements, then twice as many each time, up to 65,536. A window stops before the first element its kernel does not take. Python computes that term, or raises its exception, which ends the generator as before, and the next window starts after it. Each window reads up to the length of the sequence when the window starts, so elements appended while the generator runs are read, as by the Python loop. Every other iterable, and a shorter sequence, is read one term at a time, as before, with the scalar dispatch above for each term.
- **One difference.** A window holds the elements of a list as they were when it was read. An element that the caller changes, while a lazy operator runs over the list and ahead of the terms it has received, keeps its old value in the terms; the Python loop of `v2.5.0` would read the new one.
- **Arrays and views** (since 4.2.1, #515). Reading an exact `array.array`, or a `memoryview` of one dimension, of integers (the formats `b`, `B`, `h`, `H`, `i`, `I`, `l`, `L`, `q` and `Q`) runs no Python code either. The kernels still take lists, tuples and ranges only, so `ceexp` gives them the elements as lists: a window at a time for the lazy operators and `rad_sequence_buffer`, and as far as `max_terms`, `max_digits` or `terms` let a digit builder read. It does so from 16 elements on, and for the lazy operators from 64, the first window; under these lengths the Python loop returns sooner. The difference above does not reach them: a lazy operator reads the elements of each term again when the caller asks for it, as the Python loop does, and computes the term again if they have changed.
- **Digit builders.** `concat_digits`, `pad_const`, `pad_linear`, `cross_pad`, `hex_combine` and `staircase_digits` forward when every sequence is an exact `list`, `tuple` or `range`, of any length, and every other argument lies in the native domain; `radical_embed_digits` forwards after its own checks when `n` and `min_primes` do. One call reads only the elements that the Python loop would reach (at most `max_terms + 1` and `max_digits + 1` terms) and returns the whole string. An element that the kernel does not take fails the call only when the loop reaches it; `hex_combine` fails as soon as its loop reads one, since Python computes `a % m` as it reads a term. A refused call runs the Python function from the start: reading a list, tuple or range again has no side effects.
- `pad_func` with an arbitrary gap function, `interleave`, `diag_add`, `diag_mul`, `engel_dual_fraction` and `engel_dual_digits` never forward (What Stays in Python).

There is no `gmpy2` threshold: the operators do not use `gmpy2`, so `auto` forwards wherever the explicit `rust` backend does. The thresholds come from one-off timings of the Python code of `v2.5.0` against the kernels, both called as `ceexp` calls them (best of nine, the paths in alternation). The radical of an integer below 2^7 took Python 0.16 to 0.62 µs and the kernel 0.52 to 0.99 µs; at 8 bits, 0.71 against 0.60 µs. A power residue below 2^12 took Python 0.13 to 0.81 µs, and the kernel 0.53 to 0.99 µs; at 16 bits, 1.42 to 1.70 against 1.13 to 1.18 µs. With fewer than five digits, in bases 2, 3, 16 and 36, Python formatted an integer in 0.31 to 1.13 µs and the kernel in 0.54 to 1.11 µs, each path faster on some of them; at 32 bits the kernel was 1.5 to 6.7 times faster. Over 2 to 12 elements, the Python loops of the lazy operators took 0.85 to 7.3 µs, and a window 2.6 to 5.6 µs; at 16 elements the windows were about as fast (4.31 against 4.67 µs for `rad_sequence`, 4.48 against 4.38 µs for `iter_modular_residue`, 6.42 against 11.47 µs for `diag_rad`), and faster beyond. The digit builders always forward: with one term, or `n = 1`, the call costs up to 0.4 µs more than the Python loop (1.34 against 0.93 µs for `concat_digits`, 0.92 against 0.87 µs for `radical_embed_digits`; Speed below), and from three terms, or `n = 10`, it is faster.

### Threads

With the Cargo feature `parallel`, on by default, a batch of at least `PARALLEL_MIN = 1024` terms runs on a `rayon` thread pool of `ceexp-core`: from the fifth window on, when the sequence is long enough. The pool is built at the first such batch, with `RAYON_NUM_THREADS` threads or one per logical CPU, and is the only global object of `ceexp-core`. The terms are the same, in the same order, on any number of threads. `PARALLEL_MIN` comes from one-off timings of single windows on 8 threads and on one, in two runs: at 1,024 terms the pool computed the radicals of 33-bit integers 4.4 to 5.2 times faster, and on the residues and radicals of the integers up to 1,024 it took from 7 µs longer to 6 µs less, on windows of about 100 µs; at 4,096 terms and more it was faster on both (1.7 to 5.7 times). In a child forked after the pool was built, which has none of its threads, and when the pool cannot be built, the batches run on the calling thread. Python 3.12 and later warn (`DeprecationWarning`) when a process with threads calls `os.fork()`. Built with `--no-default-features`, `ceexp_core` starts no thread, as `wasm32` (#264) needs.

### Speed

Best of three rounds, the paths in alternation (first command in the benchmark's docstring); the two tables of the shortest calls are the best of seven (third command), and the last table repeats the windows on one thread (second command). Each row calls a public operator as a program would, conversions included, and drains the lazy ones with `list`. The Rust column uses the explicit `rust` backend, which is also what `auto` runs here, with the thread pool on the 8 threads of the machine. The operators do not use `gmpy2`, so the `gmpy2` backend runs the Python code and has no column. Every path returned the same values.

**Scalars** (`ceexp.operators`): 200 calls per row, on odd integers of the given size spread over its range:

| Call | Size | Rust | Python / Rust |
| :--- | :--- | ---: | ---: |
| `[rad(n) for n in xs]` | 8-bit n | 96.3 µs | 1.23× |
| `[rad(n) for n in xs]` | 16-bit n | 113 µs | 5.24× |
| `[rad(n) for n in xs]` | 24-bit n | 648 µs | 9.76× |
| `[rad(n) for n in xs]` | 32-bit n | 1.28 ms | 108.60× |
| `[modular_power_residue(n, base=10) for n in xs]` | 13-bit n | 141 µs | 1.51× |
| `[modular_power_residue(n, base=10) for n in xs]` | 16-bit n | 142 µs | 1.93× |
| `[modular_power_residue(n, base=10) for n in xs]` | 32-bit n | 199 µs | 5.37× |
| `[modular_power_residue(n, base=10) for n in xs]` | 48-bit n | 493 µs | 3.38× |
| `[modular_power_residue(n, base=10) for n in xs]` | 64-bit n | 623 µs | 4.25× |
| `[format_in_base(n, 2) for n in xs]` | 64-bit n | 268 µs | 7.04× |
| `[format_in_base(n, 16) for n in xs]` | 64-bit n | 259 µs | 2.12× |
| `[format_in_base(n, 36) for n in xs]` | 64-bit n | 271 µs | 1.72× |

**Digits past 64 bits** (`ceexp.operators.positional`), one call:

| Call | Size | Rust | Python / Rust |
| :--- | :--- | ---: | ---: |
| `format_in_base(n, 2)` | 1,000-bit n | 4.05 µs | 67.11× |
| `format_in_base(n, 7)` | 1,000-bit n | 6.1 µs | 16.81× |
| `format_in_base(n, 36)` | 1,000-bit n | 5.42 µs | 10.55× |
| `format_in_base(n, 2)` | 100,000-bit n | 215 µs | 7169.40× |
| `format_in_base(n, 7)` | 100,000-bit n | 1.44 ms | 404.38× |
| `format_in_base(n, 36)` | 100,000-bit n | 1.37 ms | 230.26× |

**Lazy operators over ranges and lists**, read in windows, with the thread pool on 8 threads:

| Call | Size | Rust | Python / Rust |
| :--- | :--- | ---: | ---: |
| `list(rad_sequence(range(1, N)))` | N = 1,000 | 151 µs | 4.85× |
| `list(rad_sequence(range(1, N)))` | N = 100,000 | 11.8 ms | 21.38× |
| `list(rad_sequence(range(2**32, 2**32 + N)))` | N = 1,000 | 5.42 ms | 86.24× |
| `list(diag_rad(xs, ys))` | 5,000 pairs | 1.54 ms | 33.62× |
| `list(iter_modular_residue(range(1, N), base=10))` | N = 1,000 | 142 µs | 4.00× |
| `list(iter_modular_residue(range(1, N), base=10))` | N = 100,000 | 10.4 ms | 12.44× |
| `list(iter_modular_residue(range(2**50, 2**50 + N), base=3))` | N = 20,000 | 7.42 ms | 17.28× |
| `list(extinction_mask(range(1, N)))` | N = 100,000 | 12.3 ms | 10.08× |

**Lazy operators over iterators**, read one term at a time; each term reaches the scalar kernels above their thresholds:

| Call | Size | Rust | Python / Rust |
| :--- | :--- | ---: | ---: |
| `list(rad_sequence(iter(range(1, N))))` | N = 100,000 | 71.7 ms | 3.53× |
| `list(iter_modular_residue(iter(range(1, N)), base=10))` | N = 100,000 | 73.4 ms | 1.81× |

**Digit builders** (`ceexp.operators`):

| Call | Size | Rust | Python / Rust |
| :--- | :--- | ---: | ---: |
| `concat_digits(range(1, 10**7), max_digits=D)` | D = 1,000 | 11.9 µs | 10.64× |
| `concat_digits(range(1, 10**7), max_digits=D)` | D = 1,000,000 | 7.72 ms | 9.07× |
| `concat_digits(range(1, N), base=2)` | N = 100,000 | 2.7 ms | 96.65× |
| `pad_const(range(1, N), 3)` | N = 100,000 | 2.36 ms | 19.62× |
| `pad_linear(range(1, N))` | N = 1,000 | 99.6 µs | 5.52× |
| `cross_pad(range(1, N), zeros)` | N = 100,000 | 3.91 ms | 11.37× |
| `hex_combine(range(1, N), zeros, mods)` | N = 100,000 | 4.26 ms | 12.07× |
| `staircase_digits(range(1, N), terms=N)` | N = 100,000 | 2.28 ms | 16.88× |
| `radical_embed_digits(n)` | n = 9,973 | 39.1 µs | 74.77× |
| `radical_embed_digits(n)` | n = 999,983 | 2.89 ms | 280.18× |
| `radical_embed_digits(n)` | n = 614,889,782,588,491,410 | 1.97 µs | 6.75× |

**Shortest calls** (best of seven rounds): the scalars at their thresholds, windows of 16 elements, and builders with one to ten terms:

| Call | Size | Rust | Python / Rust |
| :--- | :--- | ---: | ---: |
| `rad(n)` | n = 128 | 0.516 µs | 1.23× |
| `modular_power_residue(n)` | n = 4097 | 0.724 µs | 1.15× |
| `format_in_base(n, 16)` | n = 16**4 | 0.544 µs | 1.87× |
| `list(rad_sequence(xs))` | 16 terms | 4.09 µs | 1.08× |
| `list(iter_modular_residue(xs))` | 16 terms | 4.06 µs | 0.99× |
| `list(diag_rad(xs, xs))` | 16 pairs | 5.98 µs | 1.68× |
| `concat_digits(range(1, N + 1))` | N = 1 | 1.34 µs | 0.69× |
| `concat_digits(range(1, N + 1))` | N = 3 | 1.39 µs | 1.09× |
| `concat_digits(range(1, N + 1))` | N = 10 | 1.51 µs | 2.22× |
| `staircase_digits([1, 10, 100])` | 3 terms | 1.27 µs | 1.13× |
| `radical_embed_digits(n)` | n = 1 | 0.924 µs | 0.94× |
| `radical_embed_digits(n)` | n = 10 | 1.27 µs | 1.81× |
| `radical_embed_digits(n)` | n = 210 | 1.31 µs | 2.23× |

**Under the thresholds, not forwarded** (best of seven rounds). `ceexp` runs these calls in Python; the Rust column lowers the thresholds to zero, so that the operators call the kernels:

| Call | Size | Rust | Python / Rust |
| :--- | :--- | ---: | ---: |
| `rad(n)` | n = 127 | 0.485 µs | 0.84× |
| `rad(n)` | n = 12 | 0.479 µs | 0.55× |
| `modular_power_residue(n)` | n = 4095 | 0.682 µs | 0.87× |
| `modular_power_residue(n)` | n = 100 | 0.624 µs | 0.55× |
| `format_in_base(n, 16)` | n = 16**4 - 1 | 0.543 µs | 1.35× |
| `format_in_base(n, 36)` | n = 35 | 0.51 µs | 0.66× |
| `list(rad_sequence(xs))` | 3 terms | 2.59 µs | 0.38× |
| `list(iter_modular_residue(xs))` | 3 terms | 2.88 µs | 0.35× |
| `list(diag_rad(xs, xs))` | 3 pairs | 3.31 µs | 0.54× |
| `list(rad_sequence(xs))` | 15 terms | 3.94 µs | 1.01× |
| `list(iter_modular_residue(xs))` | 15 terms | 3.97 µs | 0.97× |
| `list(diag_rad(xs, xs))` | 15 pairs | 5.77 µs | 1.62× |

**Threads**: the windows above on one thread (`RAYON_NUM_THREADS=1`, second command) and on 8. The windows of the calls of 1,000 elements stay below `PARALLEL_MIN`:

| Call | Size | 1 thread | 8 threads | 1 thread / 8 threads |
| :--- | :--- | ---: | ---: | ---: |
| `list(rad_sequence(range(1, N)))` | N = 1,000 | 160 µs | 151 µs | 1.06× |
| `list(rad_sequence(range(1, N)))` | N = 100,000 | 30.4 ms | 11.8 ms | 2.58× |
| `list(rad_sequence(range(2**32, 2**32 + N)))` | N = 1,000 | 5.45 ms | 5.42 ms | 1.01× |
| `list(diag_rad(xs, ys))` | 5,000 pairs | 2.22 ms | 1.54 ms | 1.44× |
| `list(iter_modular_residue(range(1, N), base=10))` | N = 1,000 | 142 µs | 142 µs | 1.00× |
| `list(iter_modular_residue(range(1, N), base=10))` | N = 100,000 | 22.4 ms | 10.4 ms | 2.15× |
| `list(iter_modular_residue(range(2**50, 2**50 + N), base=3))` | N = 20,000 | 30.4 ms | 7.42 ms | 4.10× |
| `list(extinction_mask(range(1, N)))` | N = 100,000 | 24.4 ms | 12.3 ms | 1.98× |

### Algorithms

- **Radicals.** Trial division by the primes below 256 (since 4.1.0, #348, each odd one through a product by its inverse modulo `2^64` and a comparison, which also give the exact quotient), then, for the cofactor, the Miller–Rabin test of version 6 and Pollard's rho with Brent's cycle detection (products in batches of 128, with backtracking), and a square-root test for perfect squares. The radical is the product of the distinct prime factors; `rad_lcm(a, b) = rad(a) · rad(b) / gcd(rad(a), rad(b))`, in 128 bits. Python divides by every odd number up to the square root: for the same `n` the values agree, and the time of the Python loop grows with the square root of the largest prime factor. Since 4.0.0, a dense batch of `rad_batch` takes a sieve of the span from its least to its greatest value instead (at least 4 values, a span of at most 8 numbers per value, and a square root of the greatest value at most 512 times the length and at most `2^24`: `RAD_SIEVE_MIN`, `RAD_BASE_SPREAD`, `RAD_SIEVE_ROOT` and `RAD_SIEVE_ROOT_MAX` in `operators.rs`). Since 4.1.0 (#348) the span may hold up to 32 numbers per value (`RAD_SIEVE_SPREAD`) when the greatest value is at least `2^16` times the mean gap between consecutive values (`RAD_SPREAD_SHIFT`): smaller values, whose trial division by the primes below 256 leaves no large part to test, factor faster one at a time. Since 4.1.0 too, a batch whose greatest value is below `257^2`, which that trial division factors alone, takes the sieve only from 64 values on (`RAD_SMALL_MIN`): shorter, it factors each value faster than any sieve pays its fixed costs. In a window of the span, each odd prime up to a bound multiplies the radicals of its multiples and divides their odd parts exactly once per power of it that divides them, through its inverse modulo `2^64`. A batch of consecutive numbers in increasing order, or a batch in any other order whose span holds at most 8 numbers per value, takes the radicals of the whole span as in 4.0.0: the bound is the square root of the last number of each window when the windows hold at least 8 numbers per prime up to the square root of the greatest value, so that what is left of an odd part is 1 or a prime, and the cube root otherwise. Since 4.1.0 (#348) any other batch is sieved one window at a time, of at most 65,536 numbers, up to the cube root, and only over the windows that hold values: besides its radicals, it takes the memory of the windows in progress, one per thread, and of their bounds, whatever the span, and a batch in any order other than increasing 12 bytes per value more, to group its values by window with a counting sort. In 4.0.0 every batch held a table of 8 bytes per number of the span, and a span of at most 8 numbers per value bounded that table; a batch in any order other than increasing within that bound keeps it, since grouping its values costs it more than the table. Above the cube root, what is left of an odd part is 1, a prime, the square of a prime or the product of two distinct primes, since three would exceed the last number: its radical is itself, except for a square, whose radical is its square root. The integer square root starts from the square root in `f64` of the odd part, which converts exactly (it is below `2^49`), as a guess that exact products of integers then correct, whatever its rounding. The radicals are the same on either path.
- **Power residues.** Square and multiply, with a 64-bit product for moduli below 2^32 and a 128-bit product above. Since 4.0.0, a modulus below `2^16` (`POW_SMALL_END` in `operators.rs`) takes square and multiply with Lemire's remainder, two products by `⌈2^64/n⌉` instead of a division. Above, an odd modulus takes Montgomery products, and an even one, `n = 2^v m` with `m` odd, is split by the Chinese remainder theorem: modulo `2^v` the power is 0 for an even base and 1 for an odd one, and modulo `m` it takes Montgomery products. The moduli 2 and 3 return `base mod n` (Fermat's little theorem). The residues are the same on every path.
- **Digits in a base.** Up to `2^64 − 1`, the number of digits, then the digits from the right, with the bases 2, 8, 10 and 16 compiled apart. Past 64 bits, the radix conversion of `Int` (that of `dashu-int` in 3.0, that of the engine since #302 and #303): a 4,096-bit integer in base 2 took 12.0 µs in 3.0, against 3.38 ms for the Python loop, which divides the whole number once per digit.
- **Zero-padded concatenations.** The loop of `pad_func` and `cross_pad`, with its reads in the same order: a term, then the check of `max_terms`, then the zeros before the term, then the cut at `max_digits`, within the zeros or within the digits of the term. `pad_linear` computes `start_zeros + (j − 2) · step` with checked arithmetic.
- **Staircase.** The number of digits of each term in the base.
- **Radical embedding.** The prime factors, as for `rad`, then the primes up to the largest of them, or the first `min_primes` primes, from the segmented sieve of version 1, with segments sized by Rosser's bound `p_k < k (ln k + ln ln k)` (for `k ≥ 6`).

### Refusals

A function raises `ValueError`, `OverflowError`, `TypeError` or `MemoryError`, and `ceexp` runs the Python code instead, in these cases:

1. **Outside the domain.** `n = 0` for the radicals and residues, a base outside 2 to 36 for the digits, or a sequence that is not exactly a `list`, `tuple` or `range`. The public operators pass these only when Python rejects them too, and Python then raises its own error.
2. **Range.** An argument that is not an `int`, or lies outside 0 to `2^64 − 1` (`OverflowError`, `TypeError`), or a range whose start or step passes 128 bits, or whose length passes `isize::MAX` (`OverflowError`).
3. **Elements.** A builder whose loop reaches an element that the kernel does not take, or, for `hex_combine`, reads one (`ValueError`). The windows do not refuse: they stop before such an element.
4. **Size.** A string or a run of zeros that does not fit in memory, `start_zeros + (j − 2) · step` past `2^64 − 1`, an integer above `MAX_BITS`, or a radical embedding with a prime factor of `2^32` or more, or with more than `2^28` primes (`MemoryError`).

In each case the Python code then behaves exactly as it does without `ceexp-core`, its exception messages included.

### What Stays in Python

- The operator functions, their argument checks and error messages, the window sizes and the hand-over to Python (`ceexp.operators._batches`).
- `pad_func` with an arbitrary gap function, which calls Python before every term; `interleave`, `diag_add` and `diag_mul`, whose one Python operation per term costs less than a call; and `engel_dual_fraction` and `engel_dual_digits`, which add `Fraction`s.
- The `Fraction` of `normalized_residue_fraction`, the subtraction of `mobius_teichmuller_antiseq`, the iterables other than exact lists, tuples and ranges (and, since 4.2.1, arrays and views of integers), which are read one term at a time, and the terms at which a window stops.

## Contract Version 10

Version 10 adds Rust twins of the loops of `ceexp.analyzers`: the power residues, the two counts and the exact sum of fractions of `analyze_modular_thermometer`, and the radicals of `detect_patterns`. Long samples and windows run on the thread pool of version 9, which also sums the halves of long sums (Threads below). The seismograph and `ExperimentMatrix` need no new kernel. The measurements below come from `benchmarks/bench_native_analyzers.py`, on the machine of version 3.

| Native functions (positional only) | Python twins | Returns |
| :--- | :--- | :--- |
| `modular_thermometer(seq, base)` | the loop of `analyze_modular_thermometer` and its product tree `_pairwise_rational_sum` | `(extinctions, fermat_fixed, num, den)`: the number of terms `n` with `base^n mod n = 0`, the number with `base^n mod n = base mod n`, and the unreduced numerator and denominator of the sum of `(base^n mod n) / n` over the terms with a nonzero residue, `(0, 1)` when there is none |
| `pattern_radicals(seq, start, count)` | `[_rad(a) for a in seq if a >= 1]` in `detect_patterns`, from the element at index `start` on, at most `count` elements | `(radicals, read)`: a `list[int]` of radicals, none for the `int`s below 1, and the number of elements read, which stops before the first element that is not an `int`, or is an `int` past `2^64 − 1` |

The sequences are exactly a `list`, `tuple` or `range`, read as in version 9: under the GIL, which runs no Python code, before the kernel releases it. `modular_thermometer` reads every element and takes the `int`s from 1 to `2^64 − 1`, with a base from 0 to `2^64 − 1`; `pattern_radicals` takes every `int` up to `2^64 − 1`, skipping those below 1, with `start` and `count` from 0 to `2^64 − 1`.

### Dispatch

- **Thermometer.** After its own checks, which still come first (`base ≥ 1`, then a non-empty `seq`), `analyze_modular_thermometer` forwards an exact `list`, `tuple` or `range` of at least `THERMOMETER_NATIVE_MIN = 8` elements with an `int` base up to `2^64 − 1`. The kernel reads the whole sequence before it computes anything, and refuses the call if an element lies outside 1 to `2^64 − 1`: the Python loop then runs from the start, and raises its error at that element or computes the residues past 64 bits.
- **Exact sum.** Without reduction, `a/b + c/d = (ad + cb)/(bd)` gives every product tree over the fractions `r_i / n_i` the same pair `(Σ_i r_i Π_{j≠i} n_j, Π_i n_i)`, whatever its shape. `_pairwise_rational_sum` joins adjacent pairs level by level, since 4.2.1 (#512) over blocks of 4,096 to 8,191 pairs, whose sums the Python loop joins by halves; the kernel sums runs of up to 8 pairs one after the other and joins halves, and returns the same pair. The report is therefore equal field by field, `_sum_num` and `_sum_den` included, and so are `mean_normalized_exact`, `mean_normalized` and `extinction_rate`.
- **Radicals.** `detect_patterns` reads an exact `list`, `tuple` or `range` of at least `RADICALS_NATIVE_MIN = 8` elements in windows of up to 65,536 elements. A window stops before an element that is not an `int`, or an `int` past `2^64 − 1`: Python computes its radical, or raises the exception of `a >= 1` or of the division, as the loop does, and the next window starts after it, with the length of the list read again. The Python code that runs for such an element (a comparison defined by the caller) may change the list; the next window reads it as the Python loop would. Every other iterable, and a shorter sequence, is read one element at a time, and each `int` from `RAD_NATIVE_MIN = 2^7` to `2^64 − 1` goes to the scalar `rad` of version 9.
- **Arrays and views** (since 4.2.1, #515). As in version 9, both analyzers also take an `array.array` or a one-dimensional `memoryview` of at least 16 integers: `detect_patterns` gives the kernel a list of each window, and the thermometer one list of all the elements.
- **Seismograph and matrix.** Unchanged in Python: `analyze_digits_seismograph` (by default the Engel, continued-fraction and Pierce expansions) and the cells of `ExperimentMatrix` (Engel and continued fraction) certify their expansions with the kernels of version 5, through `certify_decimal_maps`. The float64 Engel divergence, the JSON payloads, their SHA-256 digests and the cache keyed by them, the Markdown and LaTeX exports, and the process pool of `workers > 1` stay in Python, and give the same bytes on every backend.

No code of the caller runs between the reading of a sequence and the computation of its values, so the analyzers return exactly what the Python code of `v2.5.0` returns: unlike the lazy operators of version 9, they have no difference.

There is no `gmpy2` threshold: the analyzers do not use `gmpy2`, so `auto` forwards wherever the explicit `rust` backend does. The thresholds come from one-off timings of the Python code of `v2.5.0` against the kernels, both called as `ceexp` calls them (best of nine, the paths in alternation), on 1 to 64 elements. Over 1 to 4 small terms, the Python thermometer took 1.83 to 2.29 µs and the kernel 2.23 to 2.38 µs; at 8 terms the kernel was faster (2.82 against 3.65 µs), and on terms near 2^40 from 2 terms on (3.93 against 7.18 µs). The Python loop of `detect_patterns` took 1.55 to 2.27 µs over 1 to 4 small integers, and a window 2.39 to 2.71 µs; at 8 elements the window was about as fast (3.14 against 3.26 µs), at 16 faster (3.88 against 5.65 µs), and near 2^20 faster at every length (2.86 against 10.22 µs at 2 elements). A window over elements that are all below 1, which the loop only skips, costs 0.8 to 0.9 µs more at every length measured (2.11 to 2.75 µs against 1.24 to 1.99 µs over 1 to 64 zeros).

### Threads

The pool of version 9 moves to `threads.rs` and serves both kernels: the residues of a sample and the radicals of a window of at least `PARALLEL_MIN = 1024` elements are spread over it, as in version 9. The exact sum splits its pairs in halves: a subtree of at least `SPLIT_MIN_PAIRS = 256` pairs sums its two halves on two threads of the pool, and then joins them in parallel: its three products, or, when they share their transforms (Algorithms below), the work of the three primes of the transform; smaller subtrees, down to leaves of `LEAF_PAIRS = 8` pairs summed one after the other, run on one thread. The values are the same on any number of threads. In a forked child, where the pool has no threads, and without the feature `parallel`, everything runs on the calling thread. From 4.1 (B5.3) the joins run in the crate `ceexp-bigint`, which has no pool of its own: the bindings lend it this one when Python imports them (`ceexp_core::threads::lend_to_engine`, amendment of [ADR-0015](../adrs/0015-extraccion-crate-ceexp-bigint-y-versionado.md)), and its products and primes run on it as before.

The two constants come from one-off timings of the kernel alone (best of seven batches of about 0.1 s) on 1,000 to 100,000 small terms and on 2,000 and 10,000 terms near 2^63. On one thread, leaves of 4 to 128 pairs took from 0.194 ms (8 pairs) to 0.260 ms (128 pairs) on 1,000 small terms, and 4.50 ms (8 pairs) against 4.82 ms (32 pairs) on 10,000; near 2^63 the leaf size changed the time by less than 5 %. On 8 threads, splitting from 256 pairs took 1.65 to 1.68 ms on 2,000 terms near 2^63, against 2.03 to 2.07 ms from 1,024 pairs and 3.3 ms from 4,096 (with leaves of 32 pairs), and 0.288 to 0.289 ms on 2,000 small terms, against 0.337 to 0.342 ms from 1,024 pairs; on 10,000 and 100,000 terms the split changed nothing beyond the noise of the timings, which varied by up to 9 % between two runs of the same settings. Splitting from 128 pairs took about 8 % less time on 1,000 small terms (0.167 to 0.168 against 0.180 to 0.182 ms) and gained nothing elsewhere, while each split costs a few microseconds on one thread: from 256 pairs, one thread took at most 6 % longer than from 1,024 (0.206 against 0.194 ms on 1,000 small terms).

### Speed

Best of three rounds, the paths in alternation (first command in the benchmark's docstring); the two tables of the shortest calls are the best of seven (third command), and the last table repeats the rows on one thread (second command). Each row calls a public function as a program would, conversions included. The Rust column uses the explicit `rust` backend, which is also what `auto` runs here, with the thread pool on the 8 threads of the machine. The analyzers do not use `gmpy2`, so the `gmpy2` backend runs the Python code and has no column. Every path returned the same values.

**Modular thermometer** (`ceexp.analyzers.modular_stats`), with the thread pool on 8 threads:

| Call | Size | Rust | Python / Rust |
| :--- | :--- | ---: | ---: |
| `analyze_modular_thermometer(range(1, N + 1))` | N = 1,000 | 195 µs | 3.97× |
| `analyze_modular_thermometer(range(1, N + 1))` | N = 10,000 | 1.61 ms | 11.92× |
| `analyze_modular_thermometer(range(1, N + 1))` | N = 100,000 | 33.2 ms | 22.35× |
| `analyze_modular_thermometer(primes)` | 20,000 primes | 5.8 ms | 13.54× |
| `analyze_modular_thermometer(xs, base=10)` | 10,000 terms near 2**40 | 7.26 ms | 17.37× |
| `analyze_modular_thermometer(xs, base=10)` | 2,000 terms near 2**63 | 1.69 ms | 19.57× |

**Radical plateaus** (`ceexp.analyzers.pattern_finder`), with the thread pool on 8 threads:

| Call | Size | Rust | Python / Rust |
| :--- | :--- | ---: | ---: |
| `detect_patterns(range(1, N + 1))` | N = 1,000 | 141 µs | 5.38× |
| `detect_patterns(range(1, N + 1))` | N = 10,000 | 982 µs | 13.03× |
| `detect_patterns(range(1, N + 1))` | N = 100,000 | 10.1 ms | 24.86× |
| `detect_patterns(xs)` | 1,000 terms near 2**34 | 6.9 ms | 125.34× |
| `detect_patterns(xs)` | 200 terms near 10**12 | 2.66 ms | 470.35× |

**Seismograph and experiment matrix** (`ceexp.analyzers.seismograph`, `ceexp.engine`), whose certified expansions forward to the kernels of version 5: the first digits of the Champernowne constant, and a matrix of two families (2,000 primes and the integers up to 2,000) and two operators (`concat_digits` and `pad_const`, cut at 3,000 digits):

| Call | Size | Rust | Python / Rust |
| :--- | :--- | ---: | ---: |
| `analyze_digits_seismograph(digits)` | 1,000 digits | 490 µs | 1.28× |
| `analyze_digits_seismograph(digits)` | 10,000 digits | 3.31 ms | 2.43× |
| `ExperimentMatrix(...).run(workers=1)` | 2 × 2 cells, 3,000 digits | 5.24 ms | 1.90× |

**Shortest calls** (best of seven rounds): the analyzers at their thresholds, and a window over elements that are all below 1:

| Call | Size | Rust | Python / Rust |
| :--- | :--- | ---: | ---: |
| `analyze_modular_thermometer(xs)` | 8 terms | 2.91 µs | 1.30× |
| `analyze_modular_thermometer(xs)` | 8 terms near 2**40 | 11.4 µs | 2.86× |
| `detect_patterns(xs)` | 8 terms | 2.97 µs | 1.14× |
| `detect_patterns(xs)` | 8 zeros | 1.98 µs | 0.70× |

**Under the thresholds, not forwarded** (best of seven rounds). `ceexp` runs these calls in Python; the Rust column lowers the thresholds to zero, so that the analyzers call the kernels:

| Call | Size | Rust | Python / Rust |
| :--- | :--- | ---: | ---: |
| `analyze_modular_thermometer(xs)` | 1 term | 2.31 µs | 0.83× |
| `analyze_modular_thermometer(xs)` | 7 terms | 2.86 µs | 1.27× |
| `detect_patterns(xs)` | 1 term | 2.21 µs | 0.71× |
| `detect_patterns(xs)` | 7 terms | 2.84 µs | 1.06× |
| `detect_patterns(xs)` | 7 zeros | 1.95 µs | 0.71× |

**Threads**: the rows above on one thread (`RAYON_NUM_THREADS=1`, second command, with `--part patterns` for the radicals) and on 8. The residues and windows of 1,000 terms stay below `PARALLEL_MIN`, while the sum of 1,000 residues already splits its halves:

| Call | Size | 1 thread | 8 threads | 1 thread / 8 threads |
| :--- | :--- | ---: | ---: | ---: |
| `analyze_modular_thermometer(range(1, N + 1))` | N = 1,000 | 221 µs | 195 µs | 1.13× |
| `analyze_modular_thermometer(range(1, N + 1))` | N = 10,000 | 4.49 ms | 1.61 ms | 2.79× |
| `analyze_modular_thermometer(range(1, N + 1))` | N = 100,000 | 122 ms | 33.2 ms | 3.67× |
| `analyze_modular_thermometer(primes)` | 20,000 primes | 17.6 ms | 5.8 ms | 3.03× |
| `analyze_modular_thermometer(xs, base=10)` | 10,000 terms near 2**40 | 26.7 ms | 7.26 ms | 3.68× |
| `analyze_modular_thermometer(xs, base=10)` | 2,000 terms near 2**63 | 6.4 ms | 1.69 ms | 3.79× |
| `detect_patterns(range(1, N + 1))` | N = 1,000 | 139 µs | 141 µs | 0.99× |
| `detect_patterns(range(1, N + 1))` | N = 10,000 | 1.7 ms | 982 µs | 1.73× |
| `detect_patterns(range(1, N + 1))` | N = 100,000 | 30.2 ms | 10.1 ms | 2.99× |
| `detect_patterns(xs)` | 1,000 terms near 2**34 | 6.85 ms | 6.9 ms | 0.99× |
| `detect_patterns(xs)` | 200 terms near 10**12 | 2.65 ms | 2.66 ms | 1.00× |

### Algorithms

- **Power residues.** Those of version 9 (`power_residue_batch`), by chunks of 256 moduli (4.0, #312 and #306). Below 2^16, square and multiply with Lemire's remainder. From 2^16 on, an even modulus `2^v m` is split by the Chinese remainder theorem, and the odd parts take `powmod_batch` of the limb kernels of `ceexp-bigint`: Montgomery powering of four moduli side by side in its scalar version, by doublings for the base 2 and by windows of 3 bits for any other; with AVX2 and FMA, 32 moduli below 2^50 side by side, on the floating-point unit used as an exact multiplier of integers, also on processors with AVX-512 IFMA (4.1, #350: the IFMA version of 4.0, 8 moduli below 2^52, took 2.2 to 4.6 times as long, and was removed); with NEON on aarch64 (4.1, #350), 32 moduli below 2^50 whose products by the residue of the base are below 2^50 too, as with FMA.
- **Exact sum.** A product tree over `Int`: leaves of up to 8 pairs summed one after the other (`num ← num · n + den · r`, `den ← den · n`), on machine words with no allocation from 4.0 (#306), and joins `(n1 · d2 + n2 · d1, d1 · d2)`. The products of `Int` use schoolbook, Karatsuba and Toom-3 multiplication and, from about 3,900 limbs in all, a number-theoretic transform modulo three primes (#297 to #299; in 3.0, those of `dashu-int`, with Toom-4 and a transform past 4,000 words); CPython multiplies with Karatsuba at most. From 4.0 (#306), a join whose longest operand is less than twice as long as its shortest, and whose product of the two would go by the transform, shares the transforms of its products: per prime, those of `n1`, `d1`, `n2` and `d2`, two products and a sum at each point, and two inverse transforms, where three products take nine transforms.
- **Radicals.** Those of version 9 (`rad_batch`): trial division by the primes below 256, then Miller–Rabin and Pollard's rho with Brent's cycle detection for the cofactor. Python divides by every odd number up to the square root, so the gain grows with the size of the terms.

### Refusals

A function raises `ValueError`, `OverflowError`, `TypeError` or `MemoryError`, and `ceexp` runs the Python code instead, in these cases:

1. **Outside the domain.** A sequence that is not exactly a `list`, `tuple` or `range`, or, for `modular_thermometer`, an element that is not an `int` from 1 to `2^64 − 1` (`ValueError` in both cases). `pattern_radicals` refuses no element: its windows stop before those it does not take.
2. **Range.** A base, `start` or `count` that is not an `int` or lies outside 0 to `2^64 − 1` (`OverflowError`, `TypeError`), or a range whose start or step passes 128 bits, or whose length passes `isize::MAX` (`OverflowError`).
3. **Size.** An exact sum of more than `MAX_BITS` bits, or a sample that does not fit in memory (`MemoryError`).

In each case the Python code then behaves exactly as it does without `ceexp-core`, its exception messages included.

### What Stays in Python

- The argument checks and error messages of both analyzers, their reports (`ModularThermometerReport`, `PatternFindings`) and the lazy reduction of `mean_normalized_exact`; the giant continued-fraction quotients and constant Engel runs of `detect_patterns`, and `_find_runs`.
- The terms past 64 bits, the elements at which a radical window stops, and the iterables other than exact lists, tuples and ranges (and, since 4.2.1, arrays and views of integers).
- `analyze_digits_seismograph` and `ExperimentMatrix`, whose certified expansions run on the kernels of version 5: the float64 Engel divergence, the JSON payloads, the SHA-256 digests and cache, the Markdown and LaTeX exports and the process pool.
- `ceexp.analyzers.dynamics` and `ceexp.analyzers.analytic`, which #262 does not list: `root_carry_locking_stats` spends its time in `math.isqrt`, which CPython already runs in C, while `sigma_delta_variance` and the bisection of `analyze_borwein_staircase` compute in float64, with the `sum` of CPython, compensated from 3.12 on and plain in 3.11, and the `exp` and `log` of the C library, which a kernel would have to reproduce bit for bit on each version.

## Contract Version 11

Version 11 (4.1, #352) adds the first output of the native kernels that is not a Python list: the primes of `primes_up_to` as a buffer.

| Native functions (positional only) | Python twins | Arguments | Returns |
| :--- | :--- | :--- | :--- |
| `primes_up_to_bytes(limit)` | `constant.primes_up_to_buffer`, whose pure-Python path fills an `array("Q")` from the sieve of `primes_up_to` | `2 <= limit <= 2**40` | `bytearray`: the primes up to `limit`, in increasing order, as `u64` in the native byte order, 8 bytes each |

`ceexp` returns `memoryview(primes_up_to_bytes(limit)).cast("Q").toreadonly()`, a view of the `bytearray` with no copy. The kernel (`sieve::primes_up_to_ne_bytes`) is the sieve of `primes_up_to`, writing each prime into the bytes instead of a `Vec<u64>`. Before it runs:
- the `bytearray` takes 8 bytes per prime of the Rosser–Schoenfeld bound `pi(x) < 1.25506 x / ln x`, plus 64 primes, as `primes_up_to` reserves its `Vec`;
- the binding fills that `bytearray` with the GIL released. Python code cannot reach it until it returns, so nothing else can read or write it meanwhile.

The `bytearray` then shrinks to the primes. There is no `int` per prime and no intermediate `Vec`, and the bridge keeps `#![deny(unsafe_code)]`: the buffer comes from `PyByteArray::new_with`, a safe constructor of `pyo3`, not from an implementation of the buffer protocol. A bound short by rounding would make the kernel fail with `InvalidArgument`, never write past the buffer. The comment of `prime_count_bound` shows that the 64 extra primes cover the rounding of `f64` for every bound below `2^50`.

## Contract Version 12

Version 12 (4.1, #353) adds the decimal text of the terms of a certificate, the bytes that `ceexp.certificate._compute_terms_sha256` hashes for `terms_sha256`.

| Native functions (positional only) | Python twins | Arguments | Returns |
| :--- | :--- | :--- | :--- |
| `terms_ascii(terms, start, stop, max_bits, large)` | the join of `_compute_terms_sha256`: `",".join(map(str, chunk))`, and `_canonical_int_str` for the terms past `sys.get_int_max_str_digits()` | `terms` a tuple or list; `start >= 0`; `stop` clipped to `len(terms)`; `max_bits >= 0`, at most `2**32` in effect; `large`, a callable that returns the decimal `str` of an `int` (`ceexp` passes `_canonical_int_str`) | `bytes`: `terms[start:stop]` in decimal ASCII joined by commas, each as `str(int)` writes it, those with more than 2,100 bits and more than `max_bits` by `large`; `None` when a term is not exactly an `int` |

SHA-256 itself stays on `hashlib` (ADR-0012, decision 11): only the text moves to Rust, where the decimal form of the terms took over 96 % of the time of `_compute_terms_sha256`. How the text is written:
- **Blocks.** `ceexp` hands the terms over in blocks of 65,536 and joins the blocks with commas, so `hashlib` reads the same bytes as on the pure-Python path. `terms_sha256` is therefore identical on every backend.
- **Terms that fit in `i64`.** A loop writes them two digits at a time (`digits::push_decimal_i64` in `ceexp_core`).
- **Terms past `i64` with up to 2,100 bits (633 digits).** Python's own `str` writes them; it costs less than crossing them into the engine. The digit limit of `int` is never below 640, so `str` always takes them.
- **Larger terms.** They cross as their bytes (`int.to_bytes`), and the decimal conversion of the integer engine writes them (`Int::to_decimal`). It has no limit on the number of digits, matching `_canonical_int_str` past `sys.get_int_max_str_digits()`.
- **gmpy2 under the auto backend.** With gmpy2 installed and the auto backend, `ceexp` passes `max_bits = 4096`, and the bridge hands each term past 4,096 bits (1,233 digits) to `large`, `_canonical_int_str`, which writes it through GMP, without leaving the loop. Around 1,000 digits the engine and GMP with that call cost about the same; past it GMP is faster. Otherwise `max_bits` is `2**64 - 1`, and `large` writes only the terms past `2**32` bits, beyond the engine. The explicit `rust` backend passes no limit, and the engine writes every term, as with the other kernels (ADR-0005 §4). GMP's conversion, with the crossing of the `int` into `gmpy2`, against the engine's, with its own crossing (`terms_ascii` on 16 terms of each size, i5-10300H, gmpy2 2.2):

  | digits | 600 | 1,000 | 2,000 | 4,300 | 10,000 | 20,000 |
  | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
  | engine (µs per term) | 4.42 | 6.85 | 14.87 | 40.76 | 145.08 | 413.50 |
  | GMP (µs per term) | 3.40 | 5.36 | 12.18 | 35.47 | 121.42 | 352.51 |

  The Python join of 4.0.0 wrote the terms up to `sys.get_int_max_str_digits()` (4,300 digits by default) with `str`, which is slower than both from about 1,000 digits, and only the larger ones through GMP.
- **No exceptions in runs of large terms.** Each term is read as the one before it was, since runs of terms keep their size, and a failed conversion costs a Python exception:
  - after a term inside `i64`, an `i64` extraction;
  - after one with at most 300 digits, the float value, rounded to nearest: below `9e18` the term is inside `i64`, below `1e300` it has at most 300 digits, and past `2**1024` the conversion fails;
  - after a larger one, the bit length, with no conversion that can fail.

  Without this, every term past `i64` would cost an exception, as in the Engel and Pierce expansions, where nearly every term is past `i64`, and so would every term past `2**1024` on the float value.
- **Fallback.** A `bool`, or a subclass of `int`, can have a `str` that differs from that of its value; a term past `2**32` bits is past the engine's limit. Either makes the call return `None`, and `ceexp` then joins the terms in Python. It does the same when the call raises, as with every kernel that it reaches through `_backend.call_native`.

## Contract Version 13

Version 13 (4.1, #356, B3.1 part 2) adds the codecs of the body of a `.ceexp` v3 container ([ADR-0014](../adrs/0014-contenedor-binario-entropico-ceexp-v3.md)): the bridge to `ceexp_core::codec`, which writes and reads the bytes of the pure-Python codecs of `ceexp.certificate` bit for bit.

| Native functions (positional only) | Python twins | Arguments | Returns |
| :--- | :--- | :--- | :--- |
| `encode_ceexp_terms(terms, codec)` | `certificate._encode_ceexp_terms` | `terms` a tuple or list; `codec` one of `CEEXP_CODECS`: `elias_gamma_luroth`, `elias_gamma_cf` or `varlen_zigzag` | `bytes`: the body; `None` when a term is not exactly an `int` |
| `decode_ceexp_terms(body, count, codec)` | `certificate._decode_ceexp_terms` | `body` a `bytes`; `count >= 0`; `codec` as above | `list[int]`: the `count` terms of the body |

### Dispatch

- **Callers.** `to_ceexp` encodes the body with `encode_ceexp_terms`, or each block of a checkpointed container. `from_ceexp`, `CeexpReader.verify_block` and `verify_ceexp_block` decode with `decode_ceexp_terms`. They hand over the body, or the block, as a `memoryview` of the container, which `_decode_ceexp_terms` copies into `bytes` before the call, as the Python decoder of the Elias-gamma codecs does.
- **No threshold.** The bridge was faster on every body measured, down to 13 terms (Speed, below), so every body goes to it.
- **Python decides the errors.** The bridge refuses with `ValueError`:
  - an unknown codec;
  - a term outside the domain of its codec: a Lüroth term below 2, or a continued-fraction term after the first below 1;
  - a body that does not hold exactly `count` terms in canonical form: one cut short, with a padding bit set or a byte left over, or with a non-canonical length or payload of `varlen_zigzag`.

  It refuses a term past `MAX_BITS` with `MemoryError`, and a negative `count` with `OverflowError`. `ceexp` then runs its Python codec, which raises its own exception and message; `CeexpReader` reports them in `BlockVerification.detail`, as before.

  Without a codec, `to_ceexp` takes the `ValueError` of `encode_ceexp_terms` on an Elias-gamma codec for a term outside its domain, the only one it raises there, after every earlier term was read as an exact `int`, and writes the terms in `varlen_zigzag` without scanning them (#437).
- **Not exactly an `int`.** A `bool` or a subclass of `int` makes `encode_ceexp_terms` return `None`, and `ceexp` encodes the terms in Python, where a subclass can redefine the comparisons and methods that the codec calls. Other sequences than a tuple or a list (a `range`, a subclass of `list`) never reach the bridge.

### Memory and the GIL

- **Encoder.** `encode_ceexp_terms` reads one term at a time and writes it at once (`codec::TermEncoder`), so it keeps no `Vec<Int>` of the terms. It reads them with the GIL held, as `terms_ascii` does: a term inside `i64` by one conversion; after a larger term, the next one by its bit length first, so that runs of large terms (Engel, Pierce) cost no failed conversion, which raises a Python exception.
- **Decoder.** `decode_ceexp_terms` decodes 65,536 terms at a time with the GIL released (`codec::TermDecoder`), then appends them to its list with the GIL held. It keeps at most 2 MiB of `Int` (32 bytes each), whatever the length of the body. The body is a `bytes` object, which no other thread can change while the GIL is released.
- **Peak memory.** At 10,000,000 continued-fraction terms, `encode_ceexp_terms` raises the peak resident set by 2.7 MiB, the body, against 76 MiB for the Python codec, which lists the values first. Decoding is dominated on both sides by the list of the terms: 91 MiB through the bridge, 95 MiB in Python.

### Tests

- `tests/test_native_kernels.py` compares the bytes and the terms of the bridge with those of the Python codecs on the three codecs: empty bodies, terms on both sides of the `i64` limit and of the 15- and 16-byte lengths of `varlen_zigzag`, a term past `10**5000`, bodies longer than one run of the decoder, tuples and lists, `bytes` and `memoryview` bodies. It checks the exception and the message of each refused term and malformed body against the Python codec, the terms that make the encoder return `None`, and a Hypothesis property of both directions.
- `tests/test_differential_fuzz.py` runs `_encode_ceexp_terms` and `_decode_ceexp_terms` under `force_backend("rust")` and under `force_stdlib()`, and with `gmpy2` where it is installed: drawn terms of every size, with the values each codec refuses and `bool`; bodies with a bit flipped, bytes cut or a term count off by one; and arbitrary bytes. Both paths must return the same value or raise the same exception with the same message.
- `tests/test_native_dispatch.py` checks that `to_ceexp`, `from_ceexp` and `CeexpReader.verify_block` call the codecs once per body or block on the three codecs, that a refused call falls back to the Python codec with the same result, and that malformed bodies raise the errors of the Python codec.
- `tests/test_verify_ceexp.py` runs in the `rust` job of CI as in the others, so `scripts/verify_ceexp.py`, which implements ADR-0014 with the standard library alone and never imports `ceexp`, reads and checks the containers that the bridge writes, and `ceexp` reads with the bridge the containers that the verifier accepts.
- `streaming_matches_one_shot_in_every_run_length` in `codec.rs` decodes with `TermDecoder` in runs of 1, 2, 3, 7 and more terms than the body holds, and checks the refusals of `TermEncoder`, of `TermDecoder::new` and of `TermDecoder::finish`.

### Speed

`benchmarks/bench_ceexp_codec.py`, on the i5-10300H with Python 3.12.3, protocol A5.2 ([report](../../benchmarks/results/ceexp_codec_x86_64.md)). The codecs alone, at 10,000 to 1,000,000 digits of the Copeland–Erdős constant and at 10,000,000 continued-fraction terms, against the Python codecs:

| Codec | Expansions | Encoding | Decoding |
| :--- | :--- | ---: | ---: |
| `elias_gamma_cf` | continued fraction | 5.0–5.6× | 6.8–6.9× |
| `elias_gamma_luroth` | Lüroth | 3.8–4.0× | 5.4–5.5× |
| `varlen_zigzag` | Engel, Pierce, greedy Egyptian | 1.02–1.34× | 1.09–1.67× |

The terms of `varlen_zigzag` bodies are few and mostly past `i64`: both sides spend their time on the bytes of those terms. At 10,000,000 continued-fraction terms, against the Rust backend of version 12 (the codecs in Python, the other kernels native): `to_ceexp` takes 0.91 s instead of 2.48 s, `from_ceexp` 1.98 s instead of 3.93 s, and `CeexpReader.verify_block` 5.9 ms instead of 23.5 ms on a block of 100,000 terms (median).

## Contract Version 14

Version 14 (4.2, #443, C03 of the audit of 4.1.0) added `ball_program_interval`, the evaluation of a straight-line program of balls on which `NLPReal.digits` evaluated an expression from 4,096 bits on. [Version 16](#contract-version-16) replaces it. Against 4.1.0 it was 12.7 to 17.7 times faster on `exp(sin(1/3)) atan(7/5)`, from 10,000 to 100,000 places, and 1.7 to 1.8 times on roots ([report](../../benchmarks/results/release_4.2.0_vs_4.1.0.md)).

## Contract Version 15

Version 15 (4.3, #555) makes the elementary functions of version 4 return the optimal enclosure ([ADR-0017](../adrs/0017-recintos-optimos-de-las-funciones-elementales.md)), bit for bit as `ceexp.compute._elementary` does since 4.3.0 (#553, #554), and adds a kernel for the tangent.

| Native functions (positional only) | Python twins | Returns |
| :--- | :--- | :--- |
| `exp_interval(x, bits)` | `constants.exp_interval` | the narrowest dyadic interval at scale `2^bits` that holds the function on all of `x` |
| `ln_interval(x, bits)`, `atan_interval(x, bits)`, `tan_interval(x, bits)` | those of `transcendentals` | the same |
| `sin_cos_interval(x, bits)` | `transcendentals.sin_cos_interval` | a pair of them, `(sin, cos)` |
| `pow_real_interval(x, y, bits)` | `transcendentals.pow_real_interval` | the same, for `x^y` on the box |

An end of absolute value `2^128` or more keeps `bits + 128` significant bits. The functions of π, e and ln 2 do not change.

### Kernels

The enclosure depends on the function and its argument alone, so the kernels no longer follow the Python code step by step. `rust/ceexp_core/src/elementary.rs` evaluates each function at one point, in fixed point on the limbs of `ceexp-bigint` and with a proved bound of the error, takes the second end of a narrow interval from the derivative, and asks for more bits until the bound decides both ends. [`docs/elementary_functions.md`](../elementary_functions.md#8-the-native-kernels) describes the algorithms and proves the bounds.

It is the only implementation of these functions in the library. It serves the intervals and the balls, and replaces the interval arithmetic of `transcendentals.rs` and the evaluation of points of `point.rs`.

### Dispatch

A public function forwards a call on the terms of version 4, `tan_interval` included; `sin_interval` and `cos_interval` stay Python wrappers over `sin_cos_interval`. There is no size threshold: from 0 to 65,536 bits every function is faster with `ceexp-core`, `atan` at 127 bits by the least, 1.9 times. Pure-Python time / time with `ceexp-core`, at a point, on the eight threads of an i5-10300H (`benchmarks/bench_elementary.py --backend`), since #558 brought [binary splitting](../elementary_functions.md#47-long-sums) to both:

| Function | 16 bits | 64 | 256 | 1,024 | 4,096 | 16,384 | 65,536 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `exp_interval` | 2.8× | 2.9× | 3.5× | 8.2× | 11.0× | 8.2× | 13.4× |
| `ln_interval` | 2.4× | 2.3× | 2.5× | 7.8× | 10.5× | 7.4× | 11.8× |
| `sin_cos_interval` | 3.0× | 3.0× | 3.2× | 6.8× | 14.2× | 12.6× | 20.4× |
| `tan_interval` | 3.3× | 3.3× | 3.8× | 7.6× | 14.3× | 12.6× | 19.8× |
| `atan_interval` | 1.9× | 2.0× | 2.3× | 7.3× | 13.2× | 11.7× | 16.7× |
| `pow_real_interval` | 4.3× | 4.1× | 4.2× | 9.3× | 11.0× | 8.0× | 12.5× |

### Refusals

- **Domain.** The logarithm of an interval that reaches 0, a power whose base does, and the tangent of an interval that holds an odd multiple of π/2. The Python code then raises its own exception and message.
- **Size.** A number above `MAX_BITS`, as in version 4.
- **Wide and huge arguments,** which version 4 refused, have an answer: the values at both ends, and 1 or −1 where the sine or the cosine reach it inside. A short number at a scale of up to `2^63 − 1` bits has one too, in microseconds.

### Memory

A call for `64 n` bits below 65,536 takes at its peak less than `32 + √n` numbers of `n + 4` limbs. From there on the products go by transforms and two threads share them, and it takes less than 160 such numbers, or 80 on one thread. `rust/ceexp_core/tests/elementary_memory.rs` checks it from 64 to 262,144 bits: up to 17 kB at 4,096 bits, 88 at 16,384, about 600 at 65,536 and 3.7 MB at 262,144, where the peak depends on how the threads meet. Beside 4.2.1, `exp` takes about a quarter (60 kB there at 4,096 bits), and so does `ln` but for arguments next to 1, where 4.2.1 had a short series and this one takes up to 1.6 times as much; the sine and the cosine take between 0.7 and 1.4 times as much, and the arctangent between 1.2 and 2.3 times (38 to 57 kB there at 16,384 bits), because it keeps the powers of a block of its series. ln 2 and π/4 stay between calls, 1.3 MB each at most.

### Tests

- `tests/test_elementary_mpfr.py` compares the kernels, and Python, with MPFR from 1,000 to 215,000 bits, where gmpy2 is installed.
- `tests/test_native_transcendentals.py` compares the kernels with Python bit for bit on points, narrow and wide intervals, tiny and huge arguments, arguments whose first limb has few bits, the poles of the tangent and random intervals. With `CEEXP_FUZZ_EXAMPLES=8000` it takes 1,183,930 random cases of up to 40,000 bits, and none differs.
- `tests/test_elementary.py` compares the public functions, which call the kernels where `ceexp-core` is installed, with an exact oracle: also on exact powers, next to the values that a series starts from, on short numbers at huge scales and past the cap of large ends.
- `rust/ceexp_core/src/elementary/fixed.rs` and `elementary.rs` check each bound, and the values against an oracle that shares no code with the kernels; the properties of `tests/properties.rs` check the identities between functions, and the balls.
- `tests/test_native_dispatch.py` checks which calls are forwarded, and the exceptions of the ones that are refused.

### Speed

The kernels without Python around them, on one thread of the i5-10300H, and in brackets how many times longer MPFR 4.2.2 (through gmpy2) and `mpmath` 1.4.1 (on numbers of gmpy2) take at the same precision, each one with its constants already computed (`benchmarks/bench_elementary.py --peers`). The last three rows are those of #558:

| Bits | `exp` | `ln` | `sin_cos` | `tan` | `atan` | `pow_real` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 0.64 µs (1.6 / 5.1) | 0.70 µs (1.7 / 3.8) | 0.73 µs (1.8 / 5.2) | 0.81 µs (1.8 / 6.2) | 1.13 µs (2.2 / 2.7) | 1.34 µs (2.0 / 4.7) |
| 128 | 0.93 µs (1.9 / 4.6) | 0.99 µs (2.7 / 3.5) | 1.07 µs (1.8 / 4.4) | 1.22 µs (2.0 / 5.0) | 1.71 µs (2.8 / 2.2) | 1.96 µs (2.6 / 4.2) |
| 256 | 1.28 µs (2.2 / 4.7) | 1.52 µs (3.0 / 3.1) | 1.60 µs (1.9 / 4.4) | 1.69 µs (2.1 / 5.1) | 2.33 µs (4.6 / 2.3) | 2.87 µs (2.7 / 3.7) |
| 512 | 2.07 µs (2.6 / 4.4) | 2.75 µs (2.7 / 2.8) | 2.51 µs (2.4 / 4.0) | 2.71 µs (2.3 / 4.3) | 3.70 µs (5.6 / 2.4) | 4.94 µs (2.8 / 3.4) |
| 1,024 | 4.80 µs (2.7 / 3.4) | 6.42 µs (2.1 / 2.6) | 5.35 µs (2.5 / 3.3) | 5.68 µs (2.5 / 3.4) | 8.05 µs (4.5 / 2.5) | 11 µs (2.5 / 3.0) |
| 2,048 | 15 µs (2.7 / 3.1) | 18 µs (1.6 / 2.8) | 15 µs (2.3 / 3.4) | 16 µs (2.4 / 3.4) | 22 µs (3.7 / 3.0) | 34 µs (2.1 / 3.0) |
| 4,096 | 50 µs (2.8 / 2.9) | 59 µs (1.4 / 2.3) | 50 µs (2.5 / 3.1) | 54 µs (2.4 / 3.1) | 70 µs (3.3 / 4.6) | 114 µs (2.0 / 2.7) |
| 16,384 | 669 µs (2.2 / 2.7) | 765 µs (1.0 / 1.6) | 671 µs (3.0 / 2.7) | 703 µs (2.9 / 2.7) | 841 µs (2.6 / 3.4) | 1.4 ms (1.5 / 2.1) |
| 65,536 | 6.0 ms (2.1 / 3.7) | 7.2 ms (1.2 / 1.5) | 7.5 ms (2.6 / 3.0) | 7.8 ms (2.6 / 2.9) | 9.1 ms (2.2 / 3.5) | 13.2 ms (1.6 / 2.5) |
| 262,144 | 48 ms (2.1 / 5.3) | 58 ms (1.3 / 1.5) | 61 ms (2.5 / 4.2) | 64 ms (2.4 / 4.0) | 76 ms (2.2 / 5.0) | 102 ms (1.8 / 3.3) |
| 1,048,576 | 317 ms (1.9 / 6.7) | 383 ms (1.2 / 1.3) | 407 ms (2.1 / 5.1) | 423 ms (2.2 / 4.9) | 506 ms (2.1 / 6.4) | 683 ms (1.6 / 3.8) |

No kernel is behind any of them at any of these sizes; `ln` at 16,384 bits takes the time of MPFR. Four times the bits take 9 to 11 times as long from 1,024 to 4,096 bits, 12 to 13 from there to 16,384, 9 to 11 to 65,536, about 8 to 262,144, and 6.5 to 6.9 to 1,048,576. On eight threads `exp` takes 3.9, 21 and 112 ms in the last three rows, and `ln` 5.0, 26 and 137.

Against 4.2.1 with its own `ceexp-core`, a public call is 1.6 to 5.8 times faster at 16 bits, 3.1 to 9.8 at 64, 17 to 25 at 1,024, 34 to 60 at 4,096 and 53 to 207 at 16,384 (`--against`). Without the [crossing](#crossing-between-python-and-rust), the kernels are 6 to 22 times faster than those of 4.2.1 at 64 bits, and 13 to 83 times from 128 to 4,096.

## Contract Version 16

Version 16 (4.3, #556) gives the digits of a lazy real in one native call, at every size. `lazy_digits` replaces `ball_program_interval`: it reads the graph of the real from its Python objects, evaluates it once on balls and returns the text ([ADR-0006](../adrs/0006-reales-perezosos-en-python-sobre-nucleos-nativos.md#digits-in-one-native-call-430-556)).

| Native function (positional only) | Python twin | Arguments | Returns |
| :--- | :--- | :--- | :--- |
| `lazy_digits(node, bits, limit, places, rounding)` | the intervals of `NLPReal.digits` | `node` an `NLPReal`; `bits` the bits that the digits take; `limit` those at which the intervals stop; `places` the decimals; `rounding` one of the four modes | the text, or `None` when `digits` has to evaluate the intervals |

`LazyValue` is the type of the value that it leaves on a node. Python only keeps it: a copy shares it, and a pickle drops it.

### What It Reads

| Object | Attributes |
| :--- | :--- |
| A node, `NLPReal` | `_op`, its operation or `None`; `_bound`, which gives the interval of a leaf; `_ball`, where the value stays |
| An operation | `_opcode`; `x`, a node; `y`, a node, an integer or `None` |
| The `_bound` of a leaf | `_opcode`, and for a rational `num` and `den`, coprime, with `den > 0` |

The codes: 0 a rational; 1 to 3 π, e and ln 2; 4 and 5 `-x` and `|x|`; 6 to 9 `x + y`, `x - y`, `x y` and `x / y`; 10 `x^y` for an integer `y`; 11 and 12 the square root and the `y`-th root of `x`; 13 to 18 `exp`, `ln`, `sin`, `cos`, `tan` and `atan` of `x`; 19 `x^y` for a real `y`. [Version 17](#contract-version-17) adds 20 to 22. A leaf without a code (`zeta`, a custom bound) leaves the expression to the intervals. Each operation is read once, with no recursion.

### Dispatch

- **Caller.** `NLPReal.digits(n)`, at every size, unless the real is a known rational or has an interval that is fine enough. `interval` never calls it, and never reads what it leaves.
- **Precision.** The next whole number of limbs past `bits + 40`. A result that lost bits (a cancellation, a large magnitude) is evaluated up to twice more with them, up to `2 limit + 65,536`, which is what the intervals may ask of the operands of a sum.
- **What the intervals would answer.** Every interval of `NLPReal` is at most four units of its scale wide, or has at least 128 significant bits more than its scale past `2^128`. So that of the whole expression at `limit` bits is less than one unit of `2^-s` wide when `s + lost + 3 <= limit`, where `lost` is 0 below `2^128` and `k` below `2^(128 + k)`. The balls certify at no finer a scale, widened by their own width and one unit: then the intervals certify the same digits. Two cases leave the expression to the intervals, which may not resolve them: an operand nearer than `2^-4000` to a point where its operation is not defined, and an operation on a value past `2^65,568` that may have left out bits.
- **A second call.** The value of the root stays on it, and a call with as many places or fewer reads it, whatever its `max_digits`. From 1,024 bits on every elementary function keeps its value too, for other expressions that hold the node.

### Refusals

`None`, always: after a domain error, for an oracle leaf, an exponent past 64 bits or an operation without a code, for a value past `MAX_BITS`, when a boundary of the rounding is within reach of the balls, and in the cases above. `digits` then runs the intervals, which decide, or raise their own exception and message.

### Memory and the GIL

The graph is read with the GIL, and evaluated without it from 1,024 bits or 1,000 operations on. Each value is dropped after the last operation that reads it, so a chain keeps a few. What stays on the nodes is one ball for the root and, from 1,024 bits on, one for each elementary function.

### Tests

- `tests/test_nlpreal_ball_dispatch.py` compares `digits` with the intervals alone, on fresh nodes: every operation in the four modes, the 360 reals of the audit near a decimal boundary, reals near boundaries that are not dyadic, operands next to the points where an operation is not defined, every kind of error with its message, the limit of `max_digits`, random expressions and chains past the recursion limit. It also checks which calls the module answers, what a second call, a copy, a pickle and another thread find, and that `interval` and its caches never see the balls.
- `tests/test_nlpreal_guards.py` checks the rule of the intervals, on every backend: their width, against exact rationals, next to zeros and poles, for numbers past `2^128` and for what is left when two of them cancel; the limits of what an operation asks; that the answers do not depend on earlier calls; and how many times each operand is asked.
- `rust/ceexp_core/src/ball_program.rs` tests the programs, the distances to singular points, the bits lost and the digits; a property of `tests/properties.rs` checks that every value of a random program holds its `BinInterval` twin at 192 more bits, and that the digits that it certifies are those of the twin.

### Speed

`benchmarks/bench_nlpreal_digits.py --short` on the i5-10300H, the first call on new objects (best of 6 rounds of 0.04 s in fresh processes). With `ceexp-core`, and in brackets how many times longer pure Python and 4.2.1, with its own `ceexp-core`, take:

| `digits` of | 20 places | 50 places | 100 places | 1,000 places |
| :--- | ---: | ---: | ---: | ---: |
| `exp(3/2)` | 3.7 µs (3.7 / 9.8) | 4.3 µs (3.8 / 11.4) | 5.3 µs (4.4 / 12.6) | 47.9 µs (13.4 / 29.1) |
| `ln(7/5)` | 4.0 µs (3.5 / 7.2) | 5.2 µs (3.2 / 7.6) | 6.6 µs (3.5 / 9.5) | 55.9 µs (13.2 / 52.8) |
| `sin(3/2)` | 3.9 µs (4.8 / 10.5) | 4.9 µs (4.5 / 11.3) | 5.6 µs (5.1 / 13.7) | 45.0 µs (13.5 / 34.6) |
| `tan(3/2)` | 4.7 µs (5.2 / 9.8) | 5.4 µs (5.8 / 11.1) | 6.4 µs (6.8 / 13.4) | 48.0 µs (25.0 / 33.1) |
| `atan(3/2)` | 4.8 µs (2.8 / 6.8) | 6.2 µs (2.6 / 7.0) | 7.4 µs (3.2 / 8.4) | 62.7 µs (12.8 / 40.8) |
| `(3/2)^sqrt(2)` | 6.0 µs (5.2 / 11.4) | 7.8 µs (4.6 / 12.2) | 10.3 µs (4.3 / 13.5) | 99.9 µs (14.9 / 47.3) |
| `ln(1 + sqrt(2))` | 5.3 µs (4.2 / 8.6) | 6.8 µs (3.8 / 8.3) | 8.4 µs (4.0 / 9.8) | 60.3 µs (13.1 / 42.5) |
| `exp(3/2) / ln(7/5)` | 6.7 µs (4.8 / 10.8) | 8.3 µs (4.8 / 11.4) | 10.3 µs (5.1 / 13.1) | 96.0 µs (15.0 / 45.3) |
| `sin(3/2) cos(3/2)` | 5.1 µs (7.6 / 23.4) | 6.4 µs (7.5 / 23.1) | 7.4 µs (8.2 / 27.9) | 48.8 µs (25.7 / 65.5) |
| `sqrt(2)` | 2.8 µs (2.0 / 2.3) | 3.2 µs (2.1 / 2.4) | 3.7 µs (2.4 / 2.5) | 14.0 µs (6.1 / 2.0) |
| `3^(1/3)` | 5.2 µs (2.8 / 2.9) | 6.5 µs (3.1 / 3.2) | 7.5 µs (4.4 / 2.2) | 38.6 µs (30.9 / 1.7) |
| `sqrt(2) + sqrt(3)` | 4.1 µs (2.9 / 3.6) | 4.7 µs (3.0 / 3.5) | 5.6 µs (3.1 / 3.6) | 17.8 µs (8.3 / 2.5) |
| `sqrt(2) sqrt(3)` | 4.0 µs (3.3 / 5.6) | 4.8 µs (3.3 / 5.2) | 5.6 µs (3.3 / 5.0) | 19.3 µs (9.0 / 3.2) |
| `pi e` | 2.7 µs (1.6 / 2.8) | 3.1 µs (1.5 / 2.6) | 3.5 µs (1.5 / 2.7) | 12.6 µs (4.1 / 2.3) |
| `chain of 16 sums and products` | 26.9 µs (8.3 / 96.2) | 32.4 µs (7.5 / 79.6) | 35.5 µs (7.7 / 75.8) | 92.0 µs (17.0 / 31.9) |

In pure Python, and in brackets how many times longer 4.2.1 takes:

| `digits` of | 20 places | 50 places | 100 places | 1,000 places |
| :--- | ---: | ---: | ---: | ---: |
| `exp(3/2)` | 13.8 µs (12.5) | 16.5 µs (16.3) | 23.2 µs (18.0) | 641 µs (25.9) |
| `ln(7/5)` | 14.2 µs (8.3) | 16.4 µs (13.1) | 23.1 µs (18.0) | 735 µs (61.2) |
| `sin(3/2)` | 18.7 µs (11.9) | 22.2 µs (14.4) | 28.8 µs (17.0) | 610 µs (31.7) |
| `tan(3/2)` | 24.3 µs (9.9) | 31.2 µs (10.9) | 43.4 µs (11.9) | 1,201 µs (16.1) |
| `atan(3/2)` | 13.4 µs (10.8) | 16.3 µs (14.2) | 23.5 µs (18.5) | 802 µs (47.7) |
| `(3/2)^sqrt(2)` | 31.2 µs (11.1) | 35.5 µs (15.8) | 44.3 µs (21.5) | 1,490 µs (45.1) |
| `ln(1 + sqrt(2))` | 22.5 µs (6.1) | 25.8 µs (9.0) | 33.2 µs (12.9) | 792 µs (44.7) |
| `exp(3/2) / ln(7/5)` | 32.2 µs (11.0) | 40.1 µs (13.3) | 52.7 µs (17.6) | 1,439 µs (43.4) |
| `sin(3/2) cos(3/2)` | 39.0 µs (19.7) | 47.7 µs (20.7) | 60.6 µs (22.0) | 1,253 µs (32.7) |
| `sqrt(2)` | 5.7 µs (1.1) | 6.8 µs (1.1) | 8.8 µs (1.1) | 85.6 µs (1.0) |
| `3^(1/3)` | 14.3 µs (1.0) | 20.2 µs (1.0) | 33.3 µs (1.0) | 1,193 µs (1.0) |
| `sqrt(2) + sqrt(3)` | 11.9 µs (1.2) | 14.2 µs (1.1) | 17.5 µs (1.1) | 148.0 µs (1.0) |
| `sqrt(2) sqrt(3)` | 13.3 µs (1.6) | 16.0 µs (1.5) | 18.7 µs (1.5) | 172.8 µs (1.2) |
| `pi e` | 4.3 µs (1.7) | 4.7 µs (1.7) | 5.4 µs (1.7) | 51.9 µs (1.5) |
| `chain of 16 sums and products` | 223 µs (11.4) | 242 µs (10.6) | 274 µs (9.5) | 1,564 µs (2.8) |

The roots have the kernels of 4.2.1 in pure Python, and take about the same time there. The table of pure Python is that of an installation without `ceexp-core`.

## Contract Version 17

Version 17 (4.3, #560) adds what the complex numbers need of the native module ([ADR-0018](../adrs/0018-complejos-como-parejas-de-reales-perezosos.md)): the angle of a point, and the two parts of a square root. Nothing else changes.

| Native function (positional only) | Python twin | Returns |
| :--- | :--- | :--- |
| `atan2_interval(y, x, bits)` | `transcendentals.atan2_interval` | the narrowest dyadic interval at scale `2^bits` that holds the angle in `(-π, π]` of every point `(x, y)` of the box |

- The sides `y` and `x` may come at two scales. `ceexp` calls it at every size, like the other elementary functions.
- `ValueError`, with the message of Python, when the box holds 0, or points below the negative real axis together with points on it or above. On that axis the angle is π.
- `elementary::atan2` follows the same sections of [`docs/elementary_functions.md`](../elementary_functions.md) as the arctangent, with the same kernel in fixed point.

### New Operations of `lazy_digits`

| Code | `x` | `y` | Value |
| :--- | :--- | :--- | :--- |
| 20 | the ordinate | the abscissa | the angle `atan2(x, y)` |
| 21 | the real part of `z` | the imaginary part of `z` | the real part of the principal square root of `z` |
| 22 | the real part of `z` | the imaginary part of `z` | its imaginary part |

- **On balls.** The angle is evaluated once at the midpoints, and its radius is $(X r_y + Y r_x)/L^2$: $X$ and $Y$ bound both coordinates, and $L$ is the greater of their lower bounds. The root takes first the part without cancellation, $r = \sqrt{(|z| + |x|)/2}$, and then the other one, $|y|/2r$.
- **One evaluation for both parts.** Operations 21 and 22 on the same operands are evaluated together, as a sine and its cosine are since version 16.
- **Next to the cut.** The program answers when one of the coordinates is known to be away from 0 and on the right side: `y` at $2^{-4000}$ or more, or `x` positive at that distance, or a rational that tells. Otherwise the intervals decide, or raise `PrecisionLimitError`.

### Tests

- `tests/test_native_transcendentals.py` compares `atan2_interval` with its twin on random boxes, with the refused ones. `elementary.rs` turns each point back by its angle with an independent sine and cosine and looks at the side on which it falls, and compares a box with its four corners.
- `ball.rs` compares both functions on balls with the optimal enclosure and with exact squares; `ball_program.rs`, the limits next to the cut and the pairs; the property of `tests/properties.rs` has the three operations.
- `tests/test_complex.py` runs on the four backends, and so does the log of operations of `tests/test_nlpreal_depth.py`.

### Speed

`atan2_interval` on an i5-10300H, in µs, for two coordinates and a scale of the same number of bits. The sides of a box are 8 units of the last place. Python is the kernel without gmpy2.

| Bits | Python, a point | Python, a box | Rust, a point | Rust, a box | Rust, `atan` of a point |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 6.5 | 8.8 | 3.5 | 4.0 | 2.8 |
| 256 | 11.1 | 13.8 | 5.4 | 6.3 | 4.5 |
| 1,024 | 83 | 90 | 12.4 | 13.9 | 10.9 |
| 4,096 | 981 | 1,015 | 74 | 79 | 72 |
| 16,384 | 10,315 | 10,533 | 849 | 884 | 852 |
| 65,536 | 108,283 | 110,424 | 8,931 | 9,118 | 8,880 |

## Property Tests, Differential Fuzzing and Cross-Validation

Issue #263 adds no kernel and leaves the contract at version 10. It checks the kernels of versions 1 to 10 in three layers, which the CI job `rigor` runs on Linux with Python 3.12 and Rust 1.100. [ADR-0009](../adrs/0009-rigor-nativo-propiedades-fuzzing-y-validacion-cruzada.md) records the decision.

1. **Properties of the kernels.** `rust/ceexp_core/tests/properties.rs` holds 50 `proptest` properties and one fixed test. They call the kernels of `ceexp_core` directly and compare them with oracles written in the test file, which share no code with the kernels: trial division and the primes up to 40,000, digits by repeated division, long division, exact rational arithmetic, the definitions of the five expansions and of their cylinders, the Oppenheim expansions under every pair of factors `h`, `g` and both unit terms, square and multiply in 128-bit arithmetic, polynomials built from planted rational roots, the naive convolution of two series, records and decimal levels by brute force, root chains at one precision that doubles until every carry is certain, and the inequalities that define a result: the enclosures of π, e and ln 2, of powers, quotients and transcendental functions, and of `ζ(2k) = |B_2k| (2π)^(2k) / (2 (2k)!)`. Where a kernel refuses arguments of its own domain, the properties draw them too and require the refusal: a quotient by an interval that holds 0, the logarithm of an enclosure that reaches 0, an Oppenheim ratio `h(a)/g(a)` above `a − 1`, the periodic orbit of a rational, and an ambiguous root-chain carry. With `cargo test`, each property runs from 24 to 1,024 cases, as many as the cost of a case allows; `PROPTEST_CASES` sets another number, and `rigor` runs 4,096 cases of each. `proptest` 1.11 (MIT OR Apache-2.0) is a dev-dependency of `ceexp_core` built without its default features, so it forks no process; the properties also turn off its files of failing cases, so a failing case is printed, shrunk, with its inputs, and is not saved. It is not compiled into the extension or the wheels.
2. **Differential fuzzing of the public functions.** `tests/test_differential_fuzz.py` holds 19 Hypothesis properties over the public functions of `ceexp.generators`, `ceexp.operators` and `ceexp.analyzers`, which call the kernels of versions 8 to 10. Each example runs under `force_backend("rust")` and under `force_stdlib()`, which must agree exactly: the same items with the same types, floats bit for bit, every field and property of the reports, and, when a call raises, the same items before the same exception with the same message. The draws straddle every threshold of the dispatch, the 64-bit limit of the kernels, the length at which batches go to the thread pool and the ends of the streams; they mix in the elements that the kernels refuse, and pass lists, tuples, list subclasses, ranges and iterators. `CEEXP_FUZZ_EXAMPLES` sets the examples of each property: 40 by default, 400 in `rigor`. The kernels of versions 1 to 7 already have Hypothesis properties against Python in `tests/test_native_*.py`; those of versions 8 to 10 had fixed and seeded random inputs only.
3. **Cross-validation of the research verifiers.** `scripts/cross_validate_verifiers.py` runs the research verifiers once with `CEEXP_BACKEND` set to each of `stdlib`, `gmpy2` and `rust`: the 16 `verify_*.py` scripts of `paper*/` and `papers/*/` (`paper/verify_eta_crossing.py` for P1, and those of P2 to P4 and P6 to P17) and the two JOSS scripts with `--verify` (P5). Every run must pass, and the three outputs must be the same line by line once what changes from one run or machine to the next is masked: durations (with the cells of the Markdown table columns whose header gives a unit of time), memory sizes, speedup ratios, timestamps, worker counts, the versions of the optional packages and the name of the backend that a script reports. A fixed-width field pads a value by its width, so the spaces around each masked value are reduced to one. Certified values, tables, term counts and SHA-256 digests are compared as printed. `paper/make_numbers.py`, which writes the numbers of P1 from stored results, does not import `ceexp` and is not run.

`tests/test_api_golden.py` passes on the three backends with its fixture unchanged. On the machine of version 3, the 4,096 cases of every property took 3.7 minutes on 8 threads, the 400 examples of every fuzzing property 77 s, and the cross-validation 10.5 minutes (263 s under `stdlib`, 191 s under `gmpy2` and 172 s under `rust`). All 18 scripts printed the same output on the three backends, and in two full runs, which also checks that the masks absorb what changes from one run to the next.

## Release 3.0 Against `v2.5.0`

Issue #264 adds no kernel and leaves the contract at version 10. It publishes `ceexp-core` as abi3 wheels for Linux, macOS and Windows, makes their builds reproducible, checks that the kernels compile for WebAssembly, and compares release 3.0 with `v2.5.0`. [ADR-0010](../adrs/0010-version-3-0-ruedas-multiplataforma-reproducibles.md) records the decision.

1. **Platforms.** The CI job `platforms` builds the `ceexp-core` wheel as the release does, on Linux x86_64 and aarch64 (manylinux2014), macOS arm64 and x86_64, and Windows x86_64, with Python 3.11 and 3.14. Each entry runs the Rust tests and builds the wheel twice from an empty build directory; `scripts/check_reproducible.py` requires the same bytes. It then runs the whole Python suite on pure Python, and again on the installed wheel with `CEEXP_BACKEND=rust`.
2. **WebAssembly.** The CI job `wasm` runs the Rust tests without `parallel` on Linux, then builds and lints `ceexp_core` without `parallel` for `wasm32-unknown-unknown`. Nothing runs the WebAssembly build.
3. **Versions.** `ceexp` loads `ceexp-core` only when both implement the same contract version (rule 1 of Loading and Selection). The two packages therefore share their version number, and the extra `ceexp[rust]` requires `ceexp-core~=3.0.0`.

### Speed and Memory

`benchmarks/bench_release.py` times 16 calls of the public API, each in a fresh process, under six configurations:

- the sources of `v2.5.0` and of 3.0, each on pure Python and with `gmpy2`;
- 3.0 with `ceexp-core`, alone and with `gmpy2`.

The generators are consumed with `list`. Under all six configurations, each call returned the same SHA-256 digest of its result; for certificates, the digest leaves out their `ceexp_version` and `engine` fields. Conditions: Intel Core i5-10300H (8 logical CPUs), Linux, CPython 3.12.3, `gmpy2` 2.3.2, Rust 1.100.0, release profile, the thread pool on 8 threads. Each cell is the median of five processes, run in rounds of one process per configuration.

**Time of the call.** The column 3.0 runs without `ceexp-core`. Each speed-up compares 3.0 with `ceexp-core` against `v2.5.0` with the same arithmetic.

| Call | `v2.5.0` | 3.0 | 3.0 with `ceexp-core` | Speed-up | `v2.5.0` with `gmpy2` | 3.0 with both | Speed-up |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `copeland_erdos_digits(2_000_000)` | 128 ms | 127 ms | 13 ms | 9.98× | 127 ms | 13 ms | 10.00× |
| `certify_decimal_maps(copeland_erdos_digits(100_000))` | 761 ms | 762 ms | 247 ms | 3.08× | 244 ms | 212 ms | 1.16× |
| `compute.pi.digits(100_000)` | 704 ms | 706 ms | 107 ms | 6.61× | 702 ms | 107 ms | 6.58× |
| `compute.ln(3).digits(3_000)` | 687 ms | 687 ms | 95 ms | 7.24× | 687 ms | 94 ms | 7.29× |
| `zeta_interval(3, digits=1_000)` | 345 ms | 344 ms | 63 ms | 5.49× | 288 ms | 63 ms | 4.56× |
| `certify_algebraic([-2, 0, 0, 1], target_terms=3_000)` | 1.16 s | 1.15 s | 428 ms | 2.72× | 479 ms | 469 ms | 1.02× |
| `iter_primes(limit=10**7)` | 250 ms | 259 ms | 55 ms | 4.53× | 249 ms | 56 ms | 4.42× |
| `iter_semiprimes(limit=2 * 10**6)` | 181 ms | 186 ms | 40 ms | 4.58× | 183 ms | 40 ms | 4.63× |
| `iter_tau_r_records(2, limit=10**800)` | 294 ms | 302 ms | 43 ms | 6.87× | 296 ms | 42 ms | 7.04× |
| `iter_z_inv_b_primes(10, limit=5 * 10**6)` | 156 ms | 164 ms | 30 ms | 5.20× | 156 ms | 30 ms | 5.18× |
| `rad_sequence(range(1, 300_001))` | 1.07 s | 1.07 s | 52 ms | 20.63× | 1.05 s | 53 ms | 19.98× |
| `concat_digits(range(1, 300_001))` | 101 ms | 101 ms | 8 ms | 12.90× | 100 ms | 8 ms | 12.66× |
| `pad_const(range(1, 300_001))` | 125 ms | 126 ms | 8 ms | 14.78× | 126 ms | 9 ms | 14.79× |
| `radical_embed_digits(n)` for n = 2 … 5,000 | 630 ms | 636 ms | 19 ms | 32.54× | 623 ms | 19 ms | 31.98× |
| `analyze_modular_thermometer(range(1, 200_001), base=10)` | 2.34 s | 2.34 s | 108 ms | 21.72× | 2.32 s | 109 ms | 21.36× |
| `detect_patterns(list(range(1, 200_001)))` | 595 ms | 608 ms | 39 ms | 15.44× | 598 ms | 38 ms | 15.53× |

Without `ceexp-core`, 3.0 takes between 99 % and 102 % of the time of `v2.5.0` in 12 of the 16 calls, with and without `gmpy2`. The four generators take 1 to 5 % more: each of their terms passes through one generator more than in `v2.5.0`, the one that chooses between the native stream and the Python code (contract version 8). Before #264, the functions that run once per term were up to 38 % slower without `ceexp-core`, because they asked for a kernel on every term (rule 6 of Loading and Selection).

With `ceexp-core`, every call is faster than under `v2.5.0` with the same arithmetic: from 2.7 times (the algebraic certificate) to 33 times (the radical embedding) without `gmpy2`. With `gmpy2` installed in both, the certified expansions and the algebraic certificate gain only 1.16 and 1.02 times, because `v2.5.0` already runs their big-integer arithmetic on `gmpy2`.

**Memory.** The peak resident set of the process, imports included, in MiB, without `gmpy2`:

| Call | `v2.5.0` | 3.0 | 3.0 with `ceexp-core` |
| :--- | ---: | ---: | ---: |
| `copeland_erdos_digits(2_000_000)` | 28.9 | 26.4 | 25.3 |
| `certify_decimal_maps(copeland_erdos_digits(100_000))` | 25.9 | 25.2 | 30.6 |
| `compute.pi.digits(100_000)` | 25.2 | 24.3 | 24.0 |
| `compute.ln(3).digits(3_000)` | 22.9 | 20.7 | 21.8 |
| `zeta_interval(3, digits=1_000)` | 23.1 | 22.6 | 23.9 |
| `certify_algebraic([-2, 0, 0, 1], target_terms=3_000)` | 23.1 | 20.5 | 22.1 |
| `iter_primes(limit=10**7)` | 47.9 | 45.7 | 48.4 |
| `iter_semiprimes(limit=2 * 10**6)` | 43.4 | 41.3 | 38.6 |
| `iter_tau_r_records(2, limit=10**800)` | 32.7 | 32.6 | 37.4 |
| `iter_z_inv_b_primes(10, limit=5 * 10**6)` | 35.7 | 33.6 | 36.4 |
| `rad_sequence(range(1, 300_001))` | 33.8 | 31.6 | 35.6 |
| `concat_digits(range(1, 300_001))` | 39.8 | 37.9 | 25.4 |
| `pad_const(range(1, 300_001))` | 42.6 | 40.6 | 25.8 |
| `radical_embed_digits(n)` for n = 2 … 5,000 | 23.0 | 21.8 | 22.8 |
| `analyze_modular_thermometer(range(1, 200_001), base=10)` | 69.4 | 67.6 | 57.3 |
| `detect_patterns(list(range(1, 200_001)))` | 39.2 | 37.0 | 40.3 |

Without `ceexp-core`, no call of 3.0 peaks higher than under `v2.5.0`: after the imports, 3.0 holds 20.3 MiB and `v2.5.0` 23.0 MiB. `ceexp-core` adds 0.9 MiB to the imports. Compared with `v2.5.0`, the peak with `ceexp-core` falls by 12 to 17 MiB in the concatenation, the zero padding and the thermometer, and by 5 MiB in the semiprimes. It rises by 4.7 MiB in the certified expansions and the records of τ_2, and by 0.5 to 1.8 MiB in five other calls; it falls in the remaining five. Between two runs of the benchmark, the peak after the imports moved by up to 1.6 MiB, so smaller differences are noise.

## Release 4.0 Against `v3.0.1`

Release 4.0 keeps the public API and the results of 3.0.1 and replaces what runs under the kernels: the crate's own integer engine in place of `dashu-int` ([ADR-0011](../adrs/0011-motor-bigint-propio-cero-dependencias.md)), limb kernels in assembly and SIMD chosen at run time ([ADR-0012](../adrs/0012-crate-ceexp-asm-dispatch-runtime.md)), and thresholds calibrated by #309. The figures come from `benchmarks/bench_release.py --baseline v3.0.1`, with `--baseline-native` and `--current-native` naming the `ceexp-core` of each release, `benchmarks/bench_v4_telemetry.py` and `benchmarks/engine_bench`, on an Intel Core i5-10300H with Python 3.12.3 and `gmpy2` 2.3.2, on a quiet machine.

### Speed and Memory

`bench_release.py` times the 16 calls of the section on release 3.0, each in a fresh process, under eight configurations: 3.0.1 and 4.0, each on pure Python, with `gmpy2`, with its own `ceexp-core`, and with both. Each cell is the median of 15 processes (`benchmarks/results/release_4.0.0_vs_3.0.1.md`). Under all eight configurations each call returned the same SHA-256 digest of its result. Without `ceexp-core` both releases run the same Python code, and their ratios, from 0.98 to 1.03, measure the noise of the method.

**Time of the call.**

| Call | 3.0.1 with `ceexp-core` | 4.0 with `ceexp-core` | Speed-up | 3.0.1 with both | 4.0 with both | Speed-up |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `copeland_erdos_digits(2_000_000)` | 9.06 ms | 5.34 ms | 1.70× | 9.02 ms | 5.35 ms | 1.69× |
| `certify_decimal_maps(copeland_erdos_digits(100_000))` | 252 ms | 171 ms | 1.48× | 210 ms | 202 ms | 1.04× |
| `compute.pi.digits(100_000)` | 107 ms | 48.1 ms | 2.22× | 106 ms | 49.7 ms | 2.13× |
| `compute.ln(3).digits(3_000)` | 94.4 ms | 48.1 ms | 1.96× | 93.8 ms | 48.1 ms | 1.95× |
| `zeta_interval(3, digits=1_000)` | 65.4 ms | 30.6 ms | 2.14× | 65.9 ms | 30.7 ms | 2.14× |
| `certify_algebraic([-2, 0, 0, 1], target_terms=3_000)` | 441 ms | 223 ms | 1.98× | 489 ms | 478 ms | 1.03× |
| `iter_primes(limit=10**7)` | 52.2 ms | 43.6 ms | 1.20× | 53.0 ms | 47.1 ms | 1.12× |
| `iter_semiprimes(limit=2 * 10**6)` | 42.7 ms | 40.8 ms | 1.05× | 42.3 ms | 43.8 ms | 0.97× |
| `iter_tau_r_records(2, limit=10**800)` | 46.2 ms | 42.6 ms | 1.08× | 45.0 ms | 43.0 ms | 1.05× |
| `iter_z_inv_b_primes(10, limit=5 * 10**6)` | 28.9 ms | 23.8 ms | 1.22× | 28.3 ms | 23.4 ms | 1.21× |
| `rad_sequence(range(1, 300_001))` | 52.8 ms | 22.7 ms | 2.32× | 52.8 ms | 23.6 ms | 2.23× |
| `concat_digits(range(1, 300_001))` | 8.15 ms | 8.17 ms | 1.00× | 8.09 ms | 8.24 ms | 0.98× |
| `pad_const(range(1, 300_001))` | 8.46 ms | 8.41 ms | 1.01× | 8.48 ms | 8.43 ms | 1.01× |
| `radical_embed_digits(n)` for n = 2 … 5,000 | 19.1 ms | 15.0 ms | 1.27× | 18.7 ms | 14.3 ms | 1.31× |
| `analyze_modular_thermometer(range(1, 200_001), base=10)` | 119 ms | 45.6 ms | 2.61× | 113 ms | 43.7 ms | 2.59× |
| `detect_patterns(list(range(1, 200_001)))` | 38.0 ms | 23.8 ms | 1.60× | 37.9 ms | 23.7 ms | 1.60× |

With `ceexp-core` alone, 4.0 is faster on 14 of the 16 calls and level on the two whose time goes to Python, `concat_digits` and `pad_const`. With `gmpy2` too, `certify_decimal_maps` and `certify_algebraic` spend their time in the `gmpy2` paths of Python, which did not change. `iter_semiprimes` and `concat_digits` came out at 0.97× and 0.98× with both; run again with 41 processes per cell, they gave 1.05× and 1.00× with both and 1.02× and 0.99× with `ceexp-core` alone, within the noise.

**Peak memory.** The resident set at its peak, in MiB, with `ceexp-core`; the imports alone take 20.8 MiB under both releases.

| Call | 3.0.1 with `ceexp-core` (MiB) | 4.0 with `ceexp-core` (MiB) | Change (MiB) |
| :--- | ---: | ---: | ---: |
| `copeland_erdos_digits(2_000_000)` | 24.9 | 25.0 | +0.1 |
| `certify_decimal_maps(copeland_erdos_digits(100_000))` | 30.2 | 32.2 | +2.0 |
| `compute.pi.digits(100_000)` | 23.8 | 25.4 | +1.6 |
| `compute.ln(3).digits(3_000)` | 21.7 | 21.6 | 0.0 |
| `zeta_interval(3, digits=1_000)` | 23.8 | 23.5 | -0.4 |
| `certify_algebraic([-2, 0, 0, 1], target_terms=3_000)` | 21.9 | 22.1 | +0.1 |
| `iter_primes(limit=10**7)` | 47.9 | 48.0 | +0.2 |
| `iter_semiprimes(limit=2 * 10**6)` | 38.3 | 38.3 | 0.0 |
| `iter_tau_r_records(2, limit=10**800)` | 37.3 | 36.0 | -1.3 |
| `iter_z_inv_b_primes(10, limit=5 * 10**6)` | 35.9 | 35.9 | +0.1 |
| `rad_sequence(range(1, 300_001))` | 35.1 | 34.0 | -1.1 |
| `concat_digits(range(1, 300_001))` | 25.2 | 25.1 | -0.1 |
| `pad_const(range(1, 300_001))` | 25.4 | 25.3 | -0.1 |
| `radical_embed_digits(n)` for n = 2 … 5,000 | 22.6 | 22.6 | +0.1 |
| `analyze_modular_thermometer(range(1, 200_001), base=10)` | 56.4 | 44.3 | -12.1 |
| `detect_patterns(list(range(1, 200_001)))` | 39.9 | 38.9 | -1.0 |

The two calls that grow, `certify_decimal_maps` and `compute.pi`, multiply operands large enough for the number-theoretic transforms, whose scratch takes nine limbs per point (#299): 2.0 and 1.6 MiB more, for 1.48× and 2.22× less time. `analyze_modular_thermometer` takes 12.1 MiB less, since #306 raises its powers by batches.

**Kernel time.** `bench_v4_telemetry.py` times each kernel apart from its public call (`benchmarks/results/telemetry_v4.0.0.md`, against `telemetry_v3.0.1.md`):

| Kernel | 3.0.1 | 4.0 | Speed-up |
| :--- | ---: | ---: | ---: |
| `zeta_interval` | 948 ms | 402 ms | 2.36× |
| `rad_window` | 538 ms | 7.8 ms | 69.0× |
| `modular_thermometer` | 327 ms | 73.6 ms | 4.44× |
| `primes_up_to` | 148 ms | 35.1 ms | 4.21× |
| `pi_interval` | 431 ms | 131 ms | 3.28× |
| `certify_cf_ce100k` | 76.1 ms | 34.6 ms | 2.20× |
| `power_residue_window` | 78.4 ms | 4.0 ms | 19.6× |

Every kernel returns the SHA-256 digest of 3.0.1. In `rad_window`, `primes_up_to`, `certify_cf_ce100k` and `power_residue_window` most of the public call now goes to turning the results into Python objects.

**Engine against `dashu-int`.** In `benchmarks/engine_bench` (`benchmarks/results/engine_bench_v4.0.0.md`) the engine is not slower than `dashu-int` in any cell. In the whole run one cell, `from_limbs` at 16,384 limbs, a copy of the limbs, came out at a median ratio just below 1; three runs of that operation alone gave 1.00 to 1.01.

### Thresholds of the Engine and Their Calibration (#309)

The integer engine changes method at measured sizes: Karatsuba's method for products and
squares, Toom-Cook in three parts, number-theoretic transforms, the transforms that the
products of a 2x2 matrix by its vectors share, Burnikel and Ziegler's division, exact
division by halves, the half-gcd and the gcd that uses it. A batch of `rad_batch` takes the
sieve from a length and up to a spread of its values. The elementary functions halve their
argument more times the longer it is, and all but the tangent, which is a quotient, change method at
lengths of their own ([algorithms](../elementary_functions.md#8-the-native-kernels)). Each of these thresholds can be
overridden when its crate (`ceexp-bigint` for the engine, `ceexp_core` for the rest) is
compiled, by a variable `CEEXP_TUNE_<NAME>` (`rust/ceexp_bigint/src/tune.rs`), within
bounds that its tests cover; a value outside them stops the build. No build of the
distributed packages sets one. The thresholds change the time, never a result: the unit
tests of `ceexp-bigint` and `ceexp_core`, whose sizes follow the thresholds, pass at the
lowest value of each bound, with the ordered pairs as close as they may be, with the two
thresholds of the gcd in either order, and with every threshold at its highest. Toom-3
stays above Karatsuba, a check at compile time. The test of the paths of the gcd counts
them only with the distributed thresholds: its draws sit around the thresholds, and at a
gcd threshold of 24 limbs they reach no long division in the half-gcd, though every gcd
they draw comes out right.

| Variable | Default | Bounds | Method from that size on |
| :--- | ---: | :--- | :--- |
| `CEEXP_TUNE_KARATSUBA_MUL` | 32 (24 on aarch64) | 8 to 512 limbs | Karatsuba's product |
| `CEEXP_TUNE_KARATSUBA_SQR` | 48 | 8 to 512 limbs | Karatsuba's square |
| `CEEXP_TUNE_TOOM3_MUL` | 128 | 16 to 1,024 limbs, above Karatsuba's | Toom-3 product |
| `CEEXP_TUNE_TOOM3_SQR` | 160 | 16 to 1,024 limbs, above Karatsuba's | Toom-3 square |
| `CEEXP_TUNE_DIV_DC` | 48 | 8 to 2,048 limbs | Burnikel and Ziegler's division |
| `CEEXP_TUNE_BDIV_DC` | 320 | 16 to 8,192 limbs | exact division by halves |
| `CEEXP_TUNE_HGCD` | 192 | 12 to 8,192 limbs | half-gcd by halves |
| `CEEXP_TUNE_GCD_DC` | 640 (800 on aarch64) | 24 to 16,384 limbs | gcd by half-gcds |
| `CEEXP_TUNE_NTT_WRAP` | 4 | 0 to 4 | not a size: the sixteenths of the points of a transform by which a product may be longer |
| `CEEXP_TUNE_NTT_MAT2` | 512 | 8 to 65,536 limbs, in the entries and in a vector | shared transforms of a 2x2 matrix and its vectors (continued fractions) |
| `CEEXP_TUNE_RAD_SIEVE_MIN` | 4 | 1 to 16,384 values | sieve of radicals |
| `CEEXP_TUNE_RAD_SIEVE_SPREAD` | 32 | 1 to 4,096 numbers per value | sieve of radicals, up to that spread (past 8, for values at least `2^16` times the mean gap) |
| `CEEXP_TUNE_EXP_HALVINGS` | 8 | 4 to 32 | not a size: the exponential of `n` limbs halves its argument until it is below `2^-(this + √n)` |
| `CEEXP_TUNE_COS_HALVINGS` | 6 | 2 to 32 | the same for the sine and the cosine |
| `CEEXP_TUNE_EXP_SINH` | 24 | 2 to 1,024 limbs | the exponential through `sinh` |
| `CEEXP_TUNE_LN_TABLE` | 12 | 4 to 64 limbs | the guess of `ln` comes from its table up to that size, and from `ln` itself past it |
| `CEEXP_TUNE_ATAN_TABLE` | 20 | 4 to 64 limbs | the same for `atan` |
| `CEEXP_TUNE_SPLIT_EXP` | 320 | 128 to 65,536 limbs | the exponential takes the first bits of its argument by binary splitting |
| `CEEXP_TUNE_SPLIT_COS` | 576 | 128 to 65,536 limbs | the same for the sine and the cosine |
| `CEEXP_TUNE_SPLIT_REST` | 512 | 16 to 8,192 | not a size: those first bits are one in this many, past the halvings of the series |

`CEEXP_TUNE_NTT_MAT2` sets where the continued fractions (`certify_rec_cf`) apply each
matrix of their half-gcd by transforms that its products share (#349): the entries are
transformed once for all the vectors of a step, and each block of a vector takes four
transforms per prime where its four products took twelve. That scratch takes 25 limbs per
point while one step lasts, for fewer than `4 max(a, l)` points with entries of `a` limbs
and a longest vector of `l`, where a product by transforms takes 9 limbs per point; the
peak heap of `certify_rec_cf` grows by 0.3 % to 1.6 % on the i5-10300H (1.19 MiB at
`3·10^6` digits), as the scratch is no longer held when the certifier reaches its peak.
The calibration is in `benchmarks/results/calibration_ntt_mat2_x86_64.md`.

A product of `N + e` limbs takes transforms of `N` points, a power of 2, when `e` is at
most a quarter of `N` (#558): its last limbs wrap onto the first ones, and the product of
the `e` low limbs of the operands tells them apart
([ADR-0011](../adrs/0011-motor-bigint-propio-cero-dependencias.md#amendment-2027-01-01-products-whose-last-limbs-wrap)).
So the products that take `N` points, a *band*, have from `5N/8 + 1` to `5N/4` limbs. In
each band up to `2^14` points, the transforms are faster than Toom-3 from one crossing on
(`CROSSINGS` in `rust/ceexp_bigint/src/ntt.rs`). In the longer bands they are faster
throughout, and with three threads or more so they are from `2^13` points on.

`CEEXP_TUNE_NTT_MODE` serves the calibration of that table: 0, the default, chooses by it;
1 never multiplies by transforms; 2 always does from a sum of 3,072 limbs on, with 4,096
points or more.

`benchmarks/calibrate_thresholds.py` builds the example `calibrate` of `ceexp_core` once per
candidate value of a threshold, with the values already chosen for those before it, and
runs the builds in alternation, in a new random order each round; each cell is the best of
the rounds. Every build must give the same fingerprints of the results. A candidate's score
is the geometric mean, over the sizes the threshold affects, of its time divided by that of
the current value; the lowest wins unless it is within 1 % of the current value. The
thresholds of the splitting are timed on one thread and on all of them, and both count
alike: the splitting shares its work among threads, and a batch gives each call one. The
transforms are timed against Toom-3 in each band: with one thread for the table of
crossings, and with all of them to confirm that no longer band has one. A threshold marked *kept* keeps its
value whatever its scores, for the reason that the report gives. `RAD_SIEVE_SPREAD` is one
since #348: its value of 32 was measured against 4.0.0 on every shape of batch of that
ticket, in every order and from 1 to `2^47`, while the workload of its step holds
4,096 values from `10^9` alone, which stand neither for short batches nor for other
magnitudes. On the i5-10300H that workload scores 0.80 at 128 and at 256 against 32
(`benchmarks/results/calibration_rad_sieve_spread_x86_64.md`). In 4.0.0 it also bounded
the memory of the sieve, whose table took 8 bytes per number of the span; the sieve by
windows of #348 no longer depends on it.

Results on x86_64 (Intel Core i5-10300H, `benchmarks/results/calibration_x86_64.md`): the
eight thresholds of the products, divisions and gcds keep the values they had, each within
1 % of its best candidate; `RAD_SIEVE_MIN` goes from 64 to 4 (batches of 4 to 48 values take
0.07 to 0.68 of the time); the crossings of the transforms move by 1 to 11 %
(two tables then, with one thread and with three or more). On aarch64 (the CI job
`calibrate (aarch64)` on a Neoverse V3 of GitHub's ARM runners,
`benchmarks/results/calibration_aarch64.md`): `KARATSUBA_MUL` goes to 24 and `GCD_DC` to 800,
`RAD_SIEVE_MIN` to 4 as on x86_64, and the transforms cross Toom-3 earlier; the build takes
these values from `cfg!(target_arch = "aarch64")`. Both calibrations were repeated for
4.2.1 (#515), on the i5-10300H and on Neoverse N2 and V3, with `NTT_MAT2` for the first time
on aarch64: no value changes (`benchmarks/results/evidence_v4.2.1_x86_64_aarch64.md`). The
two of the gcd changed afterwards, when its steps came to run on one limb (#517): `HGCD` goes
from 120 to 192, and `GCD_DC` from 400 to 640 on x86_64, measured on the i5-10300H, on EPYC
9V45 and 9V74 and on Neoverse N2 (`benchmarks/results/release_4.2.1_vs_4.2.0.md`).

The five of the elementary functions (#555) keep the values with which they were written, on
the i5-10300H and on a Neoverse N2
(`benchmarks/results/calibration_elementary_x86_64.md` and `_aarch64.md`), each within 1 % of
its best candidate. The curves are flat near them: from 6 to 10 halvings of the exponential,
or from 16 to 28 limbs in the table of `atan`, the time moves by about 2 % at most on both.

The four of the long arguments (#558) keep theirs too, on the i5-10300H
(`benchmarks/results/calibration_long_x86_64.md`), and each is the best of its candidates.
`SPLIT_EXP` may go from 256 to 384 limbs and `SPLIT_COS` from 448 to 704 with the time within
1 %. With `NTT_WRAP` at 0, the products that may wrap take 1.3 times as long. The bands of
`CROSSINGS` were measured again as well, since each one now reaches further.

With `--new` the script measures only the thresholds without a result for the kind of
processor at hand in `benchmarks/results/calibration_*.json`: the CI job `calibrate (aarch64)`
runs it.

## Acceptance of a Port

A kernel is merged only when all of the following hold:

1. **Rust unit tests and properties** compare it with an independent oracle written in Rust: trial division, naive digit conversion, exact rational recomputation, brute force over small integers, or the defining inequalities of a result (`q·d ≤ n < (q+1)·d`, `r^k ≤ n < (r+1)^k`). The properties of `rust/ceexp_core/tests/properties.rs` hold on 4,096 cases each.
2. **Differential tests** in `tests/test_native_kernels.py`, `tests/test_native_intervals.py`, `tests/test_native_transcendentals.py`, `tests/test_native_expansions.py`, `tests/test_native_algebraic.py`, `tests/test_native_zeta.py`, `tests/test_native_generators.py`, `tests/test_native_operators.py` and `tests/test_native_analyzers.py` compare the Rust kernel with the pure-Python reference under `force_stdlib()`, on fixed inputs, on Hypothesis or seeded pseudo-random inputs, and on SHA-256 digests of outputs with a million digits or more. The interval tests also run random chains of operations in lockstep and compare the exception type of every rejected argument. `tests/test_differential_fuzz.py` fuzzes the public functions of versions 8 to 10 on both paths, with 400 examples of each property.
3. **Dispatch tests** in `tests/test_native_dispatch.py` check which calls `ceexp` forwards, on both sides of every threshold, and that a refused call runs the Python code. Every forwarded call must return what Python returns and raise what Python raises, message included. They also compare `NLPReal` digits on random expression trees, and the terms and digests of expansion certificates.
4. **Golden corpora:** `tests/test_api_golden.py` (every public name) and `tests/test_parity_golden.py` (large kernels) pass on every available backend.
5. **Research verifiers** of P1–P17 and the JOSS scripts reproduce their manifests with `CEEXP_BACKEND=rust`, and `scripts/cross_validate_verifiers.py` finds the same output under `stdlib`, `gmpy2` and `rust`.
6. **Rust gates:** `cargo fmt --check`, `cargo clippy -D warnings` and `cargo test` report nothing.
7. **Platforms:** the CI job `platforms` passes on Linux, macOS and Windows, and `wasm` builds the kernels for `wasm32-unknown-unknown` without warnings.

## Port Order (3.0 Backlog)

| Issue | Python modules | Planned Rust modules |
| :--- | :--- | :--- |
| #254 (R2.1) | `intervals.py` (`ExactInterval`), `compute/interval_ops.py` (`BinInterval`) | `bigint.rs` over `dashu-int` ([ADR-0005](../adrs/0005-aritmetica-de-enteros-grandes-dashu.md)), `bin_interval.rs`, `exact_interval.rs`: contract version 2 |
| #255 (R2.2) | `compute/real.py` (`NLPReal`), `compute/context.py`, `compute/decimal_predict.py` | `decimal_predict.rs` and the dispatch of `interval_ops`; the lazy-real graph and the precision context stay in Python ([ADR-0006](../adrs/0006-reales-perezosos-en-python-sobre-nucleos-nativos.md)): contract version 3 |
| #256 (R2.3) | `compute/constants.py`, `compute/transcendentals.py` | `constants.rs` (π, e and ln 2 by binary splitting, and `exp`) and `transcendentals.rs` (`ln`, `atan`, `sin` and `cos`, real powers): contract version 4 |
| #257 (R3.1) | `expansions.py` (Engel, Pierce, Lüroth and CF word batches, Lehmer, Half-GCD), `oppenheim.py` | `expansions.rs` (the five certified expansions) and `oppenheim.rs` (both Oppenheim loops): contract version 5. The certificate digests of `certificate.py` stay in Python |
| #258 (R3.2) | `algebraic.py`, `rootchains.py`, `experimental/rootchains.py`, `residue.py`, `laurent.py` | `residue.rs` (primality, factors, orders, Legendre symbols, concatenation residues), `rootchains.rs` (root carry chains, quadratic-unit maps), `laurent.rs` (series inverse and product, rational series) and `algebraic.rs` (pseudo-remainders, gcd, square-free parts, Sturm sequences, root isolation and bisection): contract version 6. The formal Laurent trees stay in Python |
| #259 (R3.3) | `zeta.py` | `decimal.rs` (the `decimal` arithmetic that `ceexp.zeta` uses, with correctly rounded `ln` and `exp`) and `zeta.rs` (Bernoulli numbers by tangent numbers, powers, direct sums, Euler–Maclaurin attempts and the direct path): contract version 7 |
| #260 (R4.1) | `generators/` | `generators.rs`: streams of primes (over `sieve.rs`), k-almost primes, records of τ and τ_r and linear recurrences, and the decimal levels: contract version 8. Recurrences are not forwarded |
| #261 (R4.2) | `operators/` | `operators.rs`: radicals, modular power residues, digits in a base and their windows over lists, tuples and ranges (on a `rayon` thread pool when long), and the digit builders: contract version 9. `pad_func` with an arbitrary gap function, `interleave`, `diag_add`, `diag_mul` and the Engel duals are not forwarded |
| #262 (R5.1) | `analyzers/` | `analyzers.rs`: the residues, counts and exact sum of the modular thermometer, and the radical windows of `detect_patterns`, with the thread pool of version 9 moved to `threads.rs`: contract version 10. The seismograph and `ExperimentMatrix` certify with the kernels of version 5; `dynamics.py` and `analytic.py` are not forwarded |
| #263 (R5.2) | all ported kernels | no new module: the `proptest` properties of `tests/properties.rs`, the Hypothesis fuzzing of `tests/test_differential_fuzz.py` and `scripts/cross_validate_verifiers.py`; contract version 10 unchanged |
| #264 (R5.3) | packaging | no new module: abi3 wheels for Linux, macOS and Windows on PyPI, reproducible builds, a WebAssembly build check, the comparison with `v2.5.0` and release 3.0.0; contract version 10 unchanged |

Built without default features, `ceexp_core` uses no operating-system services (no threads, files or clocks), so it compiles for `wasm32-unknown-unknown`: the CI job `wasm` builds and lints it for that target and runs its tests without `parallel` on Linux. The default feature `parallel` adds the thread pool of version 9 and nothing else. Nothing runs the WebAssembly build yet.

## Naming

Code follows the standard mathematical terminology of `AGENTS.md` §1. When a kernel implements one of the author's own discoveries, a `//` comment next to it gives the colloquial name in the registry format of [`docs/terminology.md`](../terminology.md). The name never appears in identifiers, in Rust doc comments (`///`, `//!`) or in generated documentation. Contract versions 1 to 5 contain only classical objects (the sieve of Eratosthenes, the Copeland–Erdős and Champernowne constants, exact rational arithmetic, outward-rounded interval arithmetic, the cylinders and certified prefixes of the Engel, Pierce, Lüroth, continued-fraction and greedy Egyptian expansions, Oppenheim expansions, the Chudnovsky series for π, the series of e and of artanh, and the Taylor series of exp, ln, atan, sin and cos), so they carry no such comments.

Version 6 implements two of the author's objects, and each kernel carries the registry name of [`docs/terminology.md`](../terminology.md) in a `//` comment: `concatenation_residues` in `residue.rs` (#2, prime-concatenation residue) and `root_chain` in `rootchains.rs` (#5, interval-certified root remainder and carry chains, Models A and B). The rest of version 6 is classical: primality tests (Miller–Rabin, the strong Lucas test of Baillie–PSW), Pollard's rho, multiplicative orders and Legendre symbols, the five expansion maps applied to quadratic units, the inverse and product of formal power series, pseudo-remainders, polynomial gcd and square-free parts, Sturm sequences, bisection, and the simplest rational in an interval. The formal Laurent trees of `ceexp.laurent`, which certify the author's traps and duality (#8), stay in Python; the kernels run only their series arithmetic, so `laurent.rs` carries no name.

Version 7 is classical: tangent and Bernoulli numbers, the Euler–Maclaurin formula for the Riemann zeta function, decimal arithmetic with directed and correct rounding, and Ziv's strategy for `ln` and `exp`. `decimal.rs` and `zeta.rs` carry no names.

Version 8 implements no object of the registry. Three of its sequences carry a colloquial name of the author that the registry does not list, only the internal glossary (§12 of [`docs/plans/CEEXP_V3_0_DISCOVERIES_AND_ENGINE_MASTER.md`](../plans/CEEXP_V3_0_DISCOVERIES_AND_ENGINE_MASTER.md)) and, for the first, the internal note of `ceexp.generators.rings`: the irreducibles of Z[1/b] and of the bounded decimal levels `D_k`, the highly composite numbers coprime to `b`, and the records of τ_2. At the author's request, their kernels (`PrimeStream` and `prime_stream`, `decimal_level_irreducibles`, `RecordStream` and `record_stream`) and their Python functions carry that name in a source comment (`//` and `#`), in the registry format. The rest is classical: segmented sieves, almost primes, the highly composite numbers themselves, and linear recurrences.

Version 9 computes three objects of the author. `power_residue` and `power_residue_batch` in `operators.rs` compute `f_b(n) = b^n mod n`, the numerator of `N_b(n)` in the modular residue operator family (#3), and carry its registry name in a `//` comment, as the Python helper of `ceexp.operators.modular` does in a `#` comment. The positional zero-padding operators M1, M2 and CrossPad, and the carry-free radical embedding Φ_b, carry a colloquial name of the author that the registry does not list, only the internal glossary (§12 of [`docs/plans/CEEXP_V3_0_DISCOVERIES_AND_ENGINE_MASTER.md`](../plans/CEEXP_V3_0_DISCOVERIES_AND_ENGINE_MASTER.md)). At the author's request, their kernels (`pad_digits` and `radical_embed_digits` in `operators.rs`), their bindings and their Python functions carry that name in a source comment (`//` and `#`), in the registry format. The rest is classical: radicals, Pollard's rho with Brent's cycle detection, the Miller–Rabin test, modular exponentiation, radix conversion and the sieve. The staircase digits and `hex_combine` carry no name.

Version 10 computes one object of the author. `modular_thermometer` in `analyzers.rs` computes `f_b(n) = b^n mod n` over a sample, the numerator of `N_b(n)` in the modular residue operator family (#3), with its extinctions and Fermat fixed points, and carries its registry name in a `//` comment, as its binding and `analyze_modular_thermometer` in `ceexp.analyzers.modular_stats` (in a `#` comment) do. The rest is classical: radicals and the exact sum of fractions over a product tree. `pattern_radicals` and `threads.rs` carry no name.

The tests of #263 for these objects carry the same names: the properties of `rust/ceexp_core/tests/properties.rs` in `//` comments (the concatenation residues, the power residues and the modular thermometer, the root chains, the prime streams coprime to `b`, the decimal levels, the records of τ and τ_2, the zero-padding operators and the radical embedding), and the properties of `tests/test_differential_fuzz.py` in `#` comments (the same objects, except the concatenation residues and the root chains, whose public functions it does not call).

The benchmark of #264, `benchmarks/bench_release.py`, carries them in `#` comments next to the workloads of these objects: the primes coprime to `b`, the records of τ_2, the zero-padding operator `pad_const`, the radical embedding and the modular thermometer.
