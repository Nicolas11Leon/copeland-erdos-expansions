# Native Kernels Contract (`ceexp-core`), Version 2

This document specifies how `ceexp` uses the optional Rust kernels of `ceexp-core`, and what each kernel must guarantee to be accepted. It covers issues #239, #253 and #254 of the `v4.0` migration (epic #240). The packaging decision is recorded in [ADR-0004](../adrs/0004-nucleo-rust-opcional-ceexp-core.md), and the big-integer library in [ADR-0005](../adrs/0005-aritmetica-de-enteros-grandes-dashu.md).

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

## Calling Convention

1. **Python validates.** The public function keeps its argument checks, its results and its exception messages. It forwards to Rust only arguments inside the native domain: exact `int` values (not `bool`), bases from 2 to 256, and sizes up to `2**40` (contract version 1). Everything else takes the unchanged Python path.
2. **The GIL is released** while a kernel runs (`Python::detach`).
3. **Never abort.**
   - The digit kernels reserve their output buffers with `try_reserve`. An allocation failure becomes `MemoryError`, and an argument outside the domain becomes `ValueError`.
   - The big-integer library cannot report a failed allocation: it aborts. So `ceexp_core::bigint` checks every operation that can grow a number by more than one bit (shifts, products, powers). It refuses, with `MemoryError`, any result that could exceed `MAX_BITS = 2**32` bits (512 MiB, about 1.29 billion decimal digits). Below that bound, a real out-of-memory still aborts the process.
4. **Same objects.** A kernel returns the Python type and value of the pure-Python path: `list[int]` directly, or `bytes` that the wrapper turns into a list of digit values with `list(...)`, or `str`. The interval functions of version 2 exchange tuples instead of objects (see below); the wrapper that will call them rebuilds `BinInterval`, `Fraction` and `ExactInterval` objects.
5. **Exactness.**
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

Version 2 adds Rust twins of every function of `ceexp.compute.interval_ops` and of the arithmetic of `ceexp.intervals.ExactInterval`. They are the foundation of the next steps (lazy reals in #255, binary splitting in #256), and **`ceexp` does not call them yet**: no public function changes speed or behaviour in this version. Until a wrapper forwards to them, they check their own arguments, in the order of their Python twins, so `tests/test_native_intervals.py` can call them directly.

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

- *Values* (`n`, `num`, `den`, `d`, interval endpoints) are Python `int` of any size up to `MAX_BITS` bits; a larger one raises `MemoryError`. The bindings also accept `bool`, but the wrapper will forward exact `int` only, as in version 1.
- *Parameters* (`bits`, `shift`, `k`, `n`, `exp`, `exponent`, `digits`) must fit in a signed 64-bit integer. A larger one raises `OverflowError`.
- *Tuples* must have the shape above. An invalid one raises what the Python constructor raises: `ValueError` for `bits < 0` or `lo > hi`, `ZeroDivisionError` for a zero denominator.

**Guarantees.** Inside the domain, every function returns exactly the value of its Python twin; the shared semantics, outward rounding included, are those of the Python code. Every argument the Python twin rejects is rejected with the same exception type, though the message may differ. The Rust code follows the Python one step by step, so both choose the same enclosure, not merely two valid ones.

**Differences outside the domain.** These only concern resources, far beyond the sizes `ceexp` uses:

- the native side refuses results above `MAX_BITS` with `MemoryError`, while Python continues until memory runs out;
- Python's `iroot_floor` forms `x**(k - 1)` and runs out of memory for degrees in the billions, while the native one returns the root (it is `1` once `k` reaches the bit length of `n`);
- Python shifts right by any amount (`n >> 2**70` is `0` or `-1`), while the native parameter must fit in 64 bits.

## Acceptance of a Port

A kernel is merged only when all of the following hold:

1. **Rust unit tests** compare it with an independent oracle written in Rust: trial division, naive digit conversion, exact rational recomputation, brute force over small integers, or the defining inequalities of a result (`q·d ≤ n < (q+1)·d`, `r^k ≤ n < (r+1)^k`).
2. **Differential tests** in `tests/test_native_kernels.py` and `tests/test_native_intervals.py` compare the Rust kernel with the pure-Python reference under `force_stdlib()`, on fixed inputs, on Hypothesis inputs, and on SHA-256 digests of outputs with a million digits or more. The interval tests also run random chains of operations in lockstep and compare the exception type of every rejected argument.
3. **Golden corpora:** `tests/test_api_golden.py` (every public name) and `tests/test_parity_golden.py` (large kernels) pass on every available backend.
4. **Research verifiers** of P1–P17 and the JOSS scripts reproduce their manifests with `CEEXP_BACKEND=rust`.
5. **Rust gates:** `cargo fmt --check`, `cargo clippy -D warnings` and `cargo test` report nothing.

## Port Order (`v4.0` Backlog)

| Issue | Python modules | Planned Rust modules |
| :--- | :--- | :--- |
| #254 (R2.1) | `intervals.py` (`ExactInterval`), `compute/interval_ops.py` (`BinInterval`) | `bigint.rs` over `dashu-int` ([ADR-0005](../adrs/0005-aritmetica-de-enteros-grandes-dashu.md)), `bin_interval.rs`, `exact_interval.rs`: contract version 2 |
| #255 (R2.2) | `compute/real.py` (`NLPReal`), `compute/context.py`, `compute/decimal_predict.py` | lazy reals and precision contexts |
| #256 (R2.3) | `compute/constants.py`, `compute/transcendentals.py` | binary splitting and transcendental functions |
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

Code follows the standard mathematical terminology of `AGENTS.md` §1. When a kernel implements one of the author's own discoveries, a `//` comment next to it gives the colloquial name in the registry format of [`docs/terminology.md`](../terminology.md). The name never appears in identifiers, in Rust doc comments (`///`, `//!`) or in generated documentation. Contract versions 1 and 2 contain only classical objects (the sieve of Eratosthenes, the Copeland–Erdős and Champernowne constants, exact rational arithmetic and outward-rounded interval arithmetic), so they carry no such comments.
