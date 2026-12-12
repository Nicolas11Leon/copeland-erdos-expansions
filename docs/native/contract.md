# Native Kernels Contract (`ceexp-core`), Version 4

This document specifies how `ceexp` uses the optional Rust kernels of `ceexp-core`, and what each kernel must guarantee to be accepted. It covers issues #239, #253, #254, #255 and #256 of the `v4.0` migration (epic #240). The packaging decision is recorded in [ADR-0004](../adrs/0004-nucleo-rust-opcional-ceexp-core.md), the big-integer library in [ADR-0005](../adrs/0005-aritmetica-de-enteros-grandes-dashu.md), and the split between the lazy reals, which stay in Python, and the native arithmetic in [ADR-0006](../adrs/0006-reales-perezosos-en-python-sobre-nucleos-nativos.md).

## Components

| Path | Role |
| :--- | :--- |
| `rust/ceexp_core` | Pure Rust library: no Python dependency, `#![forbid(unsafe_code)]`, one module per kernel family, unit tests against independent oracles. |
| `rust/ceexp_core/src/bigint.rs` | The only module that names the big-integer library (`dashu-int`). Every other module, the bindings included, uses its type `Int`. |
| `rust/ceexp_py` | PyO3 bindings, built by maturin into the `ceexp-core` package: Python package `ceexp_core`, native module `ceexp_core._native`, abi3 for CPython ≥ 3.11. |
| `src/ceexp/_backend.py` | Discovery, contract check and backend selection. |
| `src/ceexp/<module>.py` | Public API: validates arguments and dispatches to the native kernel or to its own pure-Python code. |

## Loading and Selection

1. At import, `ceexp._backend` tries `import ceexp_core`. It uses the module only if `ceexp_core.CONTRACT_VERSION == ceexp._backend.NATIVE_CONTRACT`. When the package is missing, fails to load or implements another contract, `HAS_RUST` is `False` and `RUST_UNAVAILABLE_REASON` says why.
2. `CEEXP_BACKEND` (`auto`, `rust`, `gmpy2` or `stdlib`; default `auto`; case and surrounding spaces ignored) sets the process default once, at import. An unknown value, or a backend that is not available, makes the import fail with `ImportError`, so a parity run can never fall back to Python unnoticed.
3. `force_backend(name)` overrides the default for one block. The Rust-or-Python choice lives in a `ContextVar`: it is local to the thread or asyncio task that makes it. `force_backend("stdlib")` and `force_stdlib()` also disable `gmpy2` by replacing module globals. That part is process-wide and not thread-safe, but it can change only speed, because every backend returns the same results.
4. `native()` returns the `ceexp_core` module when the current context is `auto` or `rust` and the module is loaded; otherwise `None`. Public functions call it once per call, never per term.
5. `call_native(name, *args)` runs one kernel and returns its result. It returns `None` instead when `native()` is `None`, when the module has no function `name`, or when the kernel raises `ArithmeticError`, `MemoryError`, `TypeError` or `ValueError`; the caller then runs its Python code. Any other exception propagates, because it would be a bug.

## Calling Convention

1. **Python validates.** The public function keeps its argument checks, its results and its exception messages. It forwards to Rust only arguments inside the native domain: exact `int` values (not `bool`), plus the bounds that each version lists (for version 1, bases from 2 to 256 and sizes up to `2**40`). From version 3 on, the interval functions also forward only above measured operand sizes. Everything else takes the unchanged Python path.
2. **Python decides the errors.** From version 3 on, a forwarded call whose kernel raises runs the Python path instead (`call_native`). An argument that Python rejects therefore raises the exception of the Python code, with its message, whatever the kernel raised.
3. **The GIL is released** while a kernel runs (`Python::detach`).
4. **Never abort.**
   - The digit kernels reserve their output buffers with `try_reserve`. An allocation failure becomes `MemoryError`, and an argument outside the domain becomes `ValueError`.
   - The big-integer library cannot report a failed allocation: it aborts. So `ceexp_core::bigint` checks every operation that can grow a number by more than one bit (shifts, products, powers). It refuses, with `MemoryError`, any result that could exceed `MAX_BITS = 2**32` bits (512 MiB, about 1.29 billion decimal digits). Below that bound, a real out-of-memory still aborts the process.
5. **Same objects.** A kernel returns the Python type and value of the pure-Python path: `list[int]` directly, or `bytes` that the wrapper turns into a list of digit values with `list(...)`, or `str`. The interval functions of versions 2 to 4 exchange tuples instead of objects (see below), and the wrappers rebuild the `BinInterval`, `Fraction` and `DecimalPrediction` objects.
6. **Exactness.**
   - No floating-point value ever reaches a result. A float may only size a buffer, as the `primes_up_to` capacity hint does; such code must say so in a comment.
   - Kernels keep no global state.

## Contract Version 1

| Native function (positional only) | Serves | Native domain | Returns |
| :--- | :--- | :--- | :--- |
| `primes_up_to(limit)` | `constant.primes_up_to`, and through it `constant.first_primes` | `2 <= limit <= 2**40` | `list[int]` |
| `concatenation_digits(n_digits, base)` | `constant.concatenation_digits` | `1 <= n_digits <= 2**40`, `2 <= base <= 256` | `bytes`, one digit value per byte |
| `copeland_erdos_digits(n_digits)` | `constant.copeland_erdos_digits` | `1 <= n_digits <= 2**40` | `str` |
| `champernowne_digits(n_digits, base)` | `constant.champernowne_digits` | `1 <= n_digits <= 2**40`, `2 <= base <= 256` | `bytes`, one digit value per byte |

`CONTRACT_VERSION`, `MAX_BITS` and `__version__` are module attributes. Any change to these tables, whether a new function or a change of semantics, raises the contract version on both sides in the same pull request.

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

A public function of `ceexp.compute.interval_ops` forwards a call when the native module is active, every interval argument is a `BinInterval` whose three fields are exact `int`, every parameter is an exact `int` that fits in a signed 64-bit integer, and the operands reach the size below. Under that size, crossing to Rust and back costs more than the kernel saves.

| Python function | Native kernel | Forwarded when | Speed-up at that size |
| :--- | :--- | :--- | ---: |
| `iv_mul(a, b, bits)` | `iv_mul` | `bits` ≥ 2,048 and both operands have ≥ 2,048 fractional bits | 2.1× |
| `iv_div(a, b, bits)` | `iv_div` | `bits` ≥ 1,024 and the divisor has ≥ 1,024 fractional bits | 2.5× |
| `iv_sqrt(a, bits)` | `iv_sqrt` | `bits` ≥ 1,024 | 2.2× |
| `iv_nth_root(a, n, bits)` | `iv_nth_root` | `bits` ≥ 256 and `n` ≥ 3 (`n = 2` goes through `iv_sqrt`) | 2.3× (`n = 3`) |
| `iv_pow_int(a, exp, bits)` | `iv_pow_int` | `bits` ≥ 256 and `exp` ≠ 0 | 2.6× (`exp = 7`) |
| `iv_from_rational(num, den, bits)` | `iv_from_rational` | `bits` ≥ 2,048 | 1.6× (40-bit terms) |
| `div_floor(num, den)`, `div_ceil(num, den)` | `div_floor`, `div_ceil` | both operands have ≥ 2,048 bits | 1.7× |
| `iroot_floor(n, k)`, `iroot_ceil(n, k)` | `iroot_floor`, `iroot_ceil` | `n` has ≥ 2,048 bits (`k = 2`) or ≥ 256 bits (`k` ≥ 3) | 2.1× (`k = 2`), 1.9× (`k = 3`) |
| `iv_to_decimal_bounds(iv, digits)` | `iv_to_decimal_bounds` | `digits` ≥ 600 | 2.1× |
| `iv_to_decimal_rounded(iv, digits, rounding)` | `iv_to_decimal_rounded` | `digits` ≥ 600 and `rounding` is a `str` | 1.7× (`"nearest"`) |

One measured size below each threshold the speed-up is between 0.8× and 1.4×, except for roots of degree 3 or more and integer powers, where 256 bits is the smallest size measured. At 65,536 bits the kernels are between 3.7 and 29 times faster. Forwarding a little earlier or later changes only speed, never a result.

**Linear operations stay in Python.** `iv_add`, `iv_sub`, `iv_neg`, `iv_abs`, `iv_rescale`, `iv_from_int`, `iv_div_pos_int`, `rshift_floor` and `rshift_ceil` never forward. Through Rust, `iv_add` is 5 to 11 times slower than in Python at every size from 256 to 65,536 bits, and `iv_rescale` 3 to 5 times slower, because converting the integers costs more than the operation. A product or quotient whose interval operand has few fractional bits (an exact integer, for instance) is linear too, and stays in Python.

**Nested calls.** Inside the Python code of one function, the other public functions forward on their own terms: the positive power behind a negative exponent, which works at `bits + 16`, or the square root behind `iv_nth_root(a, 2, bits)`.

**Cost of the test.** Below the thresholds the test is a few type checks and integer comparisons. On 128-bit operands the public functions take the same time with and without `ceexp-core` loaded, within the 5 % noise of the measurement.

**`gmpy2`.** No module of `ceexp.compute` uses `gmpy2`: they compute with CPython `int` whether it is installed or not. The thresholds therefore compare Rust with CPython `int`, and there is no `gmpy2` path to keep above a size ([ADR-0005](../adrs/0005-aritmetica-de-enteros-grandes-dashu.md) §4).

### Decimal Prediction

| Native functions (positional only) | Python twins | Returns |
| :--- | :--- | :--- |
| `cylinder_engel(terms)`, `cylinder_pierce(terms)`, `cylinder_cf(terms)`, `cylinder_luroth(terms)` | `decimal_predict.cylinder_from_engel`, `cylinder_from_pierce`, `cylinder_from_cf`, `cylinder_from_luroth` | exact interval `(lo_num, lo_den, hi_num, hi_den)` |
| `predict_decimal(lo, hi, max_digits)` | `decimal_predict.predict_decimal_from_rational_interval` | `(frozen, negative, integer_part, digits, next_digit_range)` |

`ceexp` forwards every cylinder whose `terms` is a `list` or `tuple` of exact `int`, and every prediction whose `lo` and `hi` are `Fraction` and whose `max_digits` is an exact `int` from 0 to `2**63 - 1`. The four `predict_decimal_from_*` functions combine a cylinder and a prediction, so each makes two native calls.

There is no size threshold. The shortest Engel and continued-fraction cylinders (3 terms) take the same time on both sides, within noise, and every other case measured is faster natively: predictions by 1.2 to 18 times, and cylinders of 1,000 terms by 1.2 (continued fractions) to about 160 times (Pierce). The Python code adds fractions term by term, with a gcd at each step; the kernels evaluate each cylinder by Horner's scheme on integers (Engel, Pierce, Lüroth) or by convergents (continued fractions), and normalize once at the end. The values are the same.

`predict_decimal` returns `frozen = False` when not even the integer part is fixed, and the wrapper then returns the empty prediction, as Python does. Otherwise the wrapper builds the `DecimalPrediction` from the sign, the integer part and the frozen fractional digits. The returned fractions are already normalized: the wrapper builds them with `Fraction._from_coprime_ints` when CPython provides it (3.12 and later), which skips a second gcd, and with `Fraction(num, den)` elsewhere, which gives the same value.

### Rounding Modes

`PrecisionContext` offers four rounding modes for `NLPReal.digits`: `"truncate"` (toward zero), `"floor"` (toward −∞), `"ceil"` (toward +∞) and `"nearest"` (ties toward +∞). Each is the `rounding` argument of `iv_to_decimal_rounded`, so from 600 digits on the rounding runs natively. The outward rounding of the enclosures is the semantics of every interval kernel. Issue #255 calls the modes `ROUND_OUT`, `ROUND_HALF_EVEN`, `ROUND_FLOOR` and `ROUND_CEIL`, but `ceexp` has never defined those names and has no ties-to-even mode; version 3 changes neither.

### What Stays in Python

`NLPReal` (its graph, caches and adaptive loop) and `PrecisionContext`. With the arithmetic in Rust, `NLPReal.digits(n)` returns the same digits, with equal SHA-256 digests, in a fraction of the time. From 3,000 digits on, at least 96 % of each run is spent inside the kernels, so porting the graph could save at most the remaining 4 %:

| Expression | Digits | Pure Python | With the Rust kernels | Speed-up | Time inside the kernels |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `sqrt(2) + 3^(1/3)/7` | 30 | 52 µs | 51 µs | 1.0× | 0 % |
| | 300 | 303 µs | 110 µs | 2.8× | 63 % |
| | 3,000 | 12.3 ms | 0.92 ms | 13.4× | 96 % |
| | 30,000 | 0.518 s | 29.1 ms | 17.8× | > 99.5 % |
| | 300,000 | 25.5 s | 0.702 s | 36.2× | > 99.5 % |
| `(sqrt(2) sqrt(3) - 1/3)^3 / 5^(1/5)` | 30 | 90 µs | 88 µs | 1.0× | 0 % |
| | 300 | 589 µs | 174 µs | 3.4× | 60 % |
| | 3,000 | 23.5 ms | 1.82 ms | 12.9× | 96 % |
| | 30,000 | 1.08 s | 50.1 ms | 21.5× | > 99.5 % |
| | 300,000 | 42.7 s | 1.26 s | 34.0× | > 99.5 % |

The runs at 300,000 digits are single runs. The last column comes from separate runs that time every native call; at 30 digits nothing is forwarded.

## Contract Version 4

Version 4 adds Rust twins of the constants of `ceexp.compute.constants` and of the transcendental functions of `ceexp.compute.constants` and `ceexp.compute.transcendentals`, and `ceexp` calls them at every precision. The measurements below come from `benchmarks/bench_native_transcendentals.py`, on the machine of version 3.

| Native functions (positional only) | Python twins | Returns |
| :--- | :--- | :--- |
| `pi_interval(bits)`, `e_interval(bits)`, `ln2_interval(bits)` | `constants.pi_interval`, `e_interval`, `ln2_interval` | dyadic interval |
| `exp_interval(x, bits)` | `constants.exp_interval` | dyadic interval |
| `ln_interval(x, bits)`, `atan_interval(x, bits)` | `transcendentals.ln_interval`, `atan_interval` | dyadic interval |
| `sin_cos_interval(x, bits)` | `transcendentals.sin_cos_interval` | pair of dyadic intervals `(sin, cos)` |
| `pow_real_interval(x, y, bits)` | `transcendentals.pow_real_interval` | dyadic interval |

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

Version 4 changes how the kernels `iv_mul` and `iv_div` find their endpoints, and no result. Python takes the least and the greatest of the four endpoint products, or of the four quotients rounded down and up. The kernels read the signs of the endpoints and form only the two products or quotients that can be extreme; for a product of two intervals that both straddle zero they still form all four. A product always includes the one of the two largest magnitudes, so the size limit refuses the same calls as before. A unit test compares both definitions on every pair of intervals with endpoints from −5 to 5, at several scales. The thresholds of version 3 were measured before this change and stay as they are.

### Refusals

Besides the arguments that Python rejects, a kernel raises, and `ceexp` runs the Python code instead, in these cases:

1. **Size.** A working precision or a number above `MAX_BITS` (`MemoryError`). The precision is checked before any series is summed. The exponent of a power of two must also fit in a signed 64-bit integer: in `exp(x)` this fails only for `|x|` above about `6.4 × 10^18`.
2. **Reductions that never end.** On some wide intervals the Python loop repeats the same state for ever: `ln` when the reduced argument's lower end rounds to 0, so that its square roots stay 0, and `atan` when `1 + u^2` reaches down to 0, as for `[-1, 1]`, so that the quotient keeps `u`. The kernels refuse both, and any reduction that has not ended after `MAX_REDUCTION_STEPS = 1024` steps.
3. **Wide arguments.** `exp` and `sin_cos` halve a wide argument and then square it, or apply the double-angle formulas, once per halving, so their numbers grow doubly exponentially with the width. In `exp` a huge `|x|` has the same effect, because the reduction by `k ln 2` uses ln 2 at a precision that does not grow with `|x|` and leaves a wide remainder. The kernels refuse once a number passes `MAX_BITS`.

In each case the Python code then behaves exactly as it does without `ceexp-core`. In the second and third cases it does not finish in practice: it repeats the same step, or runs out of memory.

### What Stays in Python

`zeta_bin_interval`, which bridges `ceexp.zeta` (ported in #259), the wrappers `sin_interval`, `cos_interval` and `tan_interval`, and the transcendental nodes of `NLPReal` (`exp`, `ln`, `log`, `sin`, `cos`, `tan`, `atan`, real powers and the constants `pi`, `e`, `ln2`), whose intervals now come from the kernels.

## Acceptance of a Port

A kernel is merged only when all of the following hold:

1. **Rust unit tests** compare it with an independent oracle written in Rust: trial division, naive digit conversion, exact rational recomputation, brute force over small integers, or the defining inequalities of a result (`q·d ≤ n < (q+1)·d`, `r^k ≤ n < (r+1)^k`).
2. **Differential tests** in `tests/test_native_kernels.py`, `tests/test_native_intervals.py` and `tests/test_native_transcendentals.py` compare the Rust kernel with the pure-Python reference under `force_stdlib()`, on fixed inputs, on Hypothesis inputs, and on SHA-256 digests of outputs with a million digits or more. The interval tests also run random chains of operations in lockstep and compare the exception type of every rejected argument.
3. **Dispatch tests** in `tests/test_native_dispatch.py` check which calls `ceexp` forwards, on both sides of every threshold, and that a refused call runs the Python code. Every forwarded call must return what Python returns and raise what Python raises, message included. They also compare `NLPReal` digits on random expression trees.
4. **Golden corpora:** `tests/test_api_golden.py` (every public name) and `tests/test_parity_golden.py` (large kernels) pass on every available backend.
5. **Research verifiers** of P1–P17 and the JOSS scripts reproduce their manifests with `CEEXP_BACKEND=rust`.
6. **Rust gates:** `cargo fmt --check`, `cargo clippy -D warnings` and `cargo test` report nothing.

## Port Order (`v4.0` Backlog)

| Issue | Python modules | Planned Rust modules |
| :--- | :--- | :--- |
| #254 (R2.1) | `intervals.py` (`ExactInterval`), `compute/interval_ops.py` (`BinInterval`) | `bigint.rs` over `dashu-int` ([ADR-0005](../adrs/0005-aritmetica-de-enteros-grandes-dashu.md)), `bin_interval.rs`, `exact_interval.rs`: contract version 2 |
| #255 (R2.2) | `compute/real.py` (`NLPReal`), `compute/context.py`, `compute/decimal_predict.py` | `decimal_predict.rs` and the dispatch of `interval_ops`; the lazy-real graph and the precision context stay in Python ([ADR-0006](../adrs/0006-reales-perezosos-en-python-sobre-nucleos-nativos.md)): contract version 3 |
| #256 (R2.3) | `compute/constants.py`, `compute/transcendentals.py` | `constants.rs` (π, e and ln 2 by binary splitting, and `exp`) and `transcendentals.rs` (`ln`, `atan`, `sin` and `cos`, real powers): contract version 4 |
| #257 (R3.1) | `expansions.py` (Engel, Pierce, Lüroth and CF word batches, Lehmer, Half-GCD), `oppenheim.py`, hashing in `certificate.py` | the five maps and certificate digests |
| #258 (R3.2) | `algebraic.py`, `rootchains.py`, `experimental/rootchains.py`, `residue.py`, `laurent.py` | algebraic kernels, root chains, residues, `Q((t))` |
| #259 (R3.3) | `zeta.py` | Euler–Maclaurin with the tangent-number Bernoulli table |
| #260 (R4.1) | `generators/` | streaming generators (reusing `sieve.rs`) |
| #261 (R4.2) | `operators/` | positional and modular operators with `rayon` |
| #262 (R5.1) | `analyzers/` | heavy analyzer kernels behind `ExperimentMatrix` |
| #263 (R5.2) | all ported kernels | `proptest`, Hypothesis and differential fuzzing |
| #264 (R5.3) | packaging | wheels for Linux, macOS, Windows and WASM; PyPI; release gate `v4.0.0` |

`ceexp_core` uses no operating-system services (no threads, files or clocks), which keeps the `wasm32` target of #264 open. That build is not tested yet.

## Naming

Code follows the standard mathematical terminology of `AGENTS.md` §1. When a kernel implements one of the author's own discoveries, a `//` comment next to it gives the colloquial name in the registry format of [`docs/terminology.md`](../terminology.md). The name never appears in identifiers, in Rust doc comments (`///`, `//!`) or in generated documentation. Contract versions 1 to 4 contain only classical objects (the sieve of Eratosthenes, the Copeland–Erdős and Champernowne constants, exact rational arithmetic, outward-rounded interval arithmetic, the cylinders of the Engel, Pierce, Lüroth and continued-fraction expansions, the Chudnovsky series for π, the series of e and of artanh, and the Taylor series of exp, ln, atan, sin and cos), so they carry no such comments.
