# ceexp-bigint

Arbitrary-precision signed integers in Rust, on an engine of their own with no
dependency. It is the integer engine of
[`ceexp`](https://github.com/Nicolas11Leon/copeland-erdos-expansions), the certified
Copeland-Erdős expansions, and of its Rust kernels, `ceexp-core`.

- **No dependency.** The crate depends on no other crate, optional or not, and calls no C
  library. Only its own tests use another crate, `proptest`.
- **Classical algorithms**, each chosen by size:
  - Products: schoolbook, Karatsuba, Toom-Cook in three parts, and number-theoretic
    transforms modulo three primes.
  - Division: Möller and Granlund's division by invariant integers, then Burnikel and
    Ziegler's recursive division.
  - The gcd: Lehmer's method, then Möller's half-gcd.
  - Square roots: Zimmermann's Karatsuba square root.
  - Modular powers: Montgomery's.
  - Radix conversions: subquadratic, by halves.
- **Python's rounding.** `div_floor` is `//`, `divmod_floor` is `divmod`, `shr_floor` is
  `>>`, and `isqrt` is `math.isqrt`.
- **Checked growth.** Products, powers and left shifts return a `Result`. They refuse any
  result that could exceed `MAX_BITS` (`2**32` bits), and report a failed allocation
  instead of ending the process.

```rust
use ceexp_bigint::{Error, Int};

fn main() -> Result<(), Error> {
    let a = Int::from_decimal_digits("123456789012345678901234567890").expect("digits");
    let b = Int::from(10u64).checked_pow(40)?;
    let product = a.checked_mul(&b)?;
    assert_eq!(product.div_floor(&b), Some(a));

    // divmod(-7, 2) == (-4, 1), as in Python.
    let (q, r) = Int::from(-7).divmod_floor(&Int::from(2)).expect("nonzero divisor");
    assert_eq!((q.to_i64(), r.to_i64()), (Some(-4), Some(1)));

    let root = Int::from(2u64).checked_pow(64)?.isqrt().expect("not negative");
    assert_eq!(root.to_u64(), Some(1 << 32));
    println!("{product}");
    Ok(())
}
```

## Limb kernels and the feature `asm`

Every limb kernel has a safe scalar version, which defines its result. With the default
feature `asm`, on x86_64 and aarch64, a kernel may also have versions in assembly or SIMD:
- x86_64: `mulx`, ADX, AVX2 and AVX-512 IFMA;
- aarch64: the base instructions and NEON.

The crate reads the CPU once and gives each kernel the fastest version that the CPU can run.
Every version returns the bits of the scalar one.

The environment variable `CEEXP_ASM_MODE` can lower the level of the versions in use, for
tests and benchmarks, but never raise it: `auto` (the default), `scalar`, `baseline`, `adx`,
`avx2` or `avx512`.

Those versions hold all the `unsafe` code of the crate. The crate forbids unsafe code
(`#![forbid(unsafe_code)]`) in two cases:
- without the feature `asm` (`default-features = false`);
- on any other architecture, as on `wasm32-unknown-unknown`.

## Threads

The engine has no thread pool of its own. A host may lend it one at run time, once per
process, through `threads::set_parallelism`. The three primes of a long number-theoretic
transform then run on the host's threads, and the transforms take over from Toom-Cook
earlier when three threads or more can share them.

Without a pool, everything runs on the calling thread. The results are the same either way.
A host on `rayon` can lend its pool like this:

```rust,ignore
use ceexp_bigint::threads::{Parallelism, set_parallelism};

struct Rayon;

impl Parallelism for Rayon {
    fn width(&self) -> usize {
        rayon::current_num_threads()
    }

    fn join(&self, a: &mut (dyn FnMut() + Send), b: &mut (dyn FnMut() + Send)) {
        rayon::join(a, b);
    }
}

static POOL: Rayon = Rayon;

fn main() {
    set_parallelism(&POOL).expect("no pool lent yet");
    // ...
}
```

## Thresholds

The sizes at which the engine changes method are measured constants. For their
calibration, a variable `CEEXP_TUNE_<NAME>` can set each one when the crate is compiled.
No published build sets them, and without them every threshold keeps its default. The
results never depend on the thresholds.

## Stability

The crate follows semantic versioning on its own, apart from the versions of `ceexp` and
`ceexp-core` on PyPI. Some items are left out of the documentation and of semantic
versioning, because they serve the other crates of the `ceexp` workspace and the tests of
this one:
- the modules `limb`, `raw` and `tune`;
- the methods and functions hidden from the documentation.

The minimum supported Rust version is 1.85.

The design records are in the repository:
- [ADR-0011](https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/main/docs/adrs/0011-motor-bigint-propio-cero-dependencias.md): the engine;
- [ADR-0012](https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/main/docs/adrs/0012-crate-ceexp-asm-dispatch-runtime.md): the limb kernels and their dispatch;
- [ADR-0015](https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/main/docs/adrs/0015-extraccion-crate-ceexp-bigint-y-versionado.md): this crate and its versions.

## License

Licensed under either of the [Apache License, Version 2.0](LICENSE-APACHE) or the
[MIT license](LICENSE-MIT), at your option.

Unless you explicitly state otherwise, any contribution intentionally submitted for
inclusion in this crate by you, as defined in the Apache-2.0 license, shall be dual
licensed as above, without any additional terms or conditions.
