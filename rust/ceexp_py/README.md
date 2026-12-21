# ceexp-core

Optional Rust kernels for [`ceexp`](https://github.com/Nicolas11Leon/copeland-erdos-expansions), the certified Copeland–Erdős expansions library.

`ceexp` is pure Python and has no runtime dependencies. When `ceexp-core` is installed, `ceexp` loads it and runs the ported kernels natively. Results do not change: the pure-Python code is the reference implementation, and the test suite checks every backend against it bit for bit. You never need to import `ceexp_core` yourself.

As of **v4.0.0**, `ceexp_core` (`#![forbid(unsafe_code)]`) runs on an in-house big-integer engine with **zero external mathematical dependencies** (inline `< 2^128`, Karatsuba, Bodrato Toom-3, 3-prime NTT + Garner, Burnikel–Ziegler division, Möller Half-GCD, subquadratic radix), backed by runtime-dispatched x86_64 (`BMI2/ADX`, `AVX2+FMA`, `AVX-512 IFMA`) and `aarch64` assembly/SIMD limb kernels (or their bit-identical scalar mirror on WebAssembly / `--no-default-features`). Since **v4.1.0** the engine and its limb kernels form the first-party crate [`ceexp-bigint`](https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/main/rust/ceexp_bigint/README.md) (`MIT OR Apache-2.0`, no dependencies, ADR-0015), to which `ceexp_core` lends its thread pool when Python imports the bindings. Set `CEEXP_ASM_MODE` (`auto`, `scalar`, `baseline`, `adx`, `avx2`, `avx512`) to cap the kernel level.

Contract version 1 covers the prime sieve and the digits of the Copeland–Erdős and Champernowne constants. Contract version 2 adds exact big-integer arithmetic and the outward-rounded intervals of `ceexp.intervals` and `ceexp.compute.interval_ops`. Contract version 3 adds the decimal predictions of `ceexp.compute.decimal_predict`, and `ceexp` now runs the large interval operations of its lazy reals (`NLPReal`) on these kernels. Contract version 4 adds the constants π, e and ln 2, by binary splitting, and the functions exp, ln, atan, sin, cos and real powers. Contract version 5 adds the certified Engel, Pierce, Lüroth, continued-fraction and greedy Egyptian expansions of `ceexp.expansions` and the Oppenheim expansions of `ceexp.oppenheim`. Contract version 6 adds the primality tests, factorizations, multiplicative orders, Legendre symbols and concatenation residues of `ceexp.residue`, the root carry chains and quadratic-unit expansions of `ceexp.experimental.rootchains`, the series arithmetic of `ceexp.laurent`, and the polynomial gcds, square-free parts, Sturm sequences, root isolation and bisection of `ceexp.algebraic`. Contract version 7 adds the certified Riemann zeta enclosures of `ceexp.zeta`: one Euler–Maclaurin attempt with its direct sum and powers, the direct path for moderately large `s`, and the Bernoulli numbers. Contract version 8 adds the streams of `ceexp.generators`: primes, k-almost primes, the primes and semiprimes of Z[1/b], the records of τ and τ_r (highly composite numbers among them) and the terms of linear recurrences, handed out a batch at a time, together with the decimal levels of `ceexp.generators.rings`. Contract version 9 adds the operators of `ceexp.operators`: radicals, modular power residues and digits in a base, computed for whole windows of a list, tuple or range (on all cores for long windows), and the zero-padded concatenations, staircase and radical-embedding digit strings. Contract version 10 adds kernels of `ceexp.analyzers`: the statistics of the modular power residue thermometer, with their exact sum of fractions, and windows of the radicals of `detect_patterns`. Contract version 11 adds the primes of `primes_up_to` as a buffer of `u64`, which `ceexp.primes_up_to_buffer` hands out as a `memoryview` with no copy and no `int` per prime. Contract version 12 adds the decimal text of the terms of a certificate, which `ceexp` hashes with `hashlib` for `terms_sha256`, with no Python string per term. Contract version 13 adds the codecs of the body of a `.ceexp` v3 container, which `ceexp.to_ceexp` writes and `ceexp.from_ceexp` and `ceexp.CeexpReader` read, decoding with the GIL released. The contract and the migration plan are in [`docs/native/contract.md`](https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/main/docs/native/contract.md).

## Installing

Install it with `ceexp`:

```bash
pip install "ceexp[rust]"
```

The wheels are abi3 wheels for CPython 3.11 and later: Linux x86_64 and aarch64 (manylinux2014), macOS arm64 and x86_64, and Windows x86_64. `ceexp` uses `ceexp-core` only when both implement the same contract version, so the two packages share their version number, and the extra `rust` of `ceexp` accepts the patch releases of the same minor line. On other platforms `pip` builds the source distribution, which needs Rust 1.85 or later.

## Building from source

You need Rust 1.85 or later. From the repository root:

```bash
pip install ./rust/ceexp_py
```

For development inside a virtual environment, `maturin develop --release -m rust/ceexp_py/Cargo.toml` rebuilds the module in place.

Long windows of the operator and analyzer kernels, and the long sums of the thermometer, run on a [rayon](https://crates.io/crates/rayon) thread pool, through the default Cargo feature `parallel`, with `RAYON_NUM_THREADS` threads or one per logical CPU. A build with `--no-default-features` (for targets without threads, such as WebAssembly) computes them on the calling thread, with the same results.

## Choosing a backend

`ceexp` uses the Rust kernels whenever they are installed. To choose explicitly, set `CEEXP_BACKEND` to `auto`, `rust`, `gmpy2` or `stdlib` before importing `ceexp`, or use `ceexp._backend.force_backend(...)` for one block of code.
