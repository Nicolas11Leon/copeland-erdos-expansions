//! The integer engine of `ceexp_core` (ADR-0011), the body of `Int` since #303, against
//! `Int` of 3.0.1 on `dashu-int` (`src/dashu.rs`, the library target `int301`), operation
//! by operation (#296 to #303).
//!
//! Each operation runs on the same operands in both, at sizes from one limb to 16,384
//! limbs, and the powers at results from 100 to 100,000 decimal digits. Products and
//! squares by number-theoretic transforms run last, from 1,950 limbs to 10^7 decimal
//! digits. A round times a batch of each, back to back, and alternates which goes first,
//! because the clock of a laptop drifts between rounds. A cell is the fastest round of
//! each side; the last column is the median of the paired ratios `dashu-int / engine`, so
//! a ratio below 1 marks the engine slower, which the gate of ADR-0011 forbids. Every row
//! repeats one pair of operands, whose branches the processor learns, but the last ones,
//! `gcd_many`, `divrem_many` and `divrem_quarter_many`, which take many in turn. Up to
//! A3.3 (#302) this was the example `engine_bench` of `ceexp_core`, which timed the engine
//! against `Int` while `Int` still ran on `dashu-int`; it moved here when #303 removed
//! `dashu-int` from the dependencies of `ceexp_core`.
//!
//! ```text
//! cargo run --release --manifest-path benchmarks/engine_bench/Cargo.toml
//! cargo run --release --manifest-path benchmarks/engine_bench/Cargo.toml -- add shl
//! cargo run --release --manifest-path benchmarks/engine_bench/Cargo.toml -- mul sqr mul_two_thirds mul_quarter pow
//! cargo run --release --manifest-path benchmarks/engine_bench/Cargo.toml -- divrem divrem_quarter divrem_few div_exact
//! cargo run --release --manifest-path benchmarks/engine_bench/Cargo.toml -- gcd_many divrem_many divrem_quarter_many
//! cargo run --release --manifest-path benchmarks/engine_bench/Cargo.toml -- to_decimal to_radix36 to_radix16 to_radix8 from_decimal
//! ```

use std::hint::black_box;
use std::time::Instant;

use ceexp_core::bigint::Int as Integer;
use int301::Int;

/// Operand sizes, in limbs.
const SIZES: [usize; 11] = [1, 2, 3, 4, 8, 16, 64, 256, 1024, 4096, 16384];
/// Operand sizes of the products, in limbs: closer around the thresholds of the methods
/// of both, and through the range of 10^2 to 10^5 digits (5 to 5,192 limbs).
const PRODUCT_SIZES: [usize; 29] = [
    1, 2, 3, 4, 6, 8, 12, 16, 20, 24, 28, 32, 40, 48, 56, 64, 80, 96, 128, 160, 192, 256, 384, 520,
    1024, 2048, 4096, 5192, 16384,
];
/// Operand sizes of the products and squares by transforms, in limbs, in a loop of their
/// own: around the first sizes that take them (1,950 limbs for products, 2,300 for
/// squares) and their crossings with Toom-3, and at 10^5, 10^6 and 10^7 decimal digits.
const TRANSFORM_SIZES: [usize; 8] = [1_950, 2_300, 3_000, 3_300, 9_000, 5_191, 51_906, 519_052];
/// The decimal digits of the powers.
const POWER_DIGITS: [u64; 4] = [100, 1_000, 10_000, 100_000];
/// Divisor sizes of the divisions, in limbs: around the threshold of Burnikel and
/// Ziegler's method (48 limbs) and up to 10^6 decimal digits (51,906 limbs).
const DIVISION_SIZES: [usize; 19] = [
    1, 2, 3, 4, 8, 16, 32, 47, 48, 64, 96, 128, 256, 512, 1024, 2048, 4096, 16384, 51_906,
];
/// Sizes of the gcds, roots and modular powers, in limbs: through the base cases of the
/// roots (1 to 5 limbs) and the threshold of the half-gcd (640 limbs), and up to a square
/// root of 10^6 decimal digits (51,906 limbs), the only cell at that size.
const ROOT_SIZES: [usize; 15] = [
    1, 2, 3, 4, 5, 8, 16, 32, 64, 128, 400, 1024, 4096, 16384, 51_906,
];

/// The rows named `_many` take `MANY_LIMBS / n` pairs of operands of `n` limbs in turn, too
/// many for a processor to learn how their branches go, as it learns those of the one pair
/// that every other row repeats (#517). With 256 pairs of one limb, Zen 5 still did.
const MANY_LIMBS: usize = 4096;
/// Sizes of the gcds of many pairs, in limbs.
const MANY_SIZES: [usize; 11] = [1, 2, 3, 4, 5, 6, 8, 16, 32, 64, 128];

/// Sizes of the radix conversions, in limbs, up to 10^6 decimal digits (51,906 limbs).
const RADIX_SIZES: [usize; 15] = [
    1, 2, 3, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 4096, 16384, 51_906,
];
/// Rounds per cell.
const ROUNDS: usize = 15;
/// Target duration of one batch, in seconds.
const BATCH: f64 = 0.002;
/// The shift of `shl` and `shr`.
const SHIFT: u64 = 13;

struct SplitMix64(u64);

impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// `n` limbs whose top limb is not zero.
    fn limbs(&mut self, n: usize) -> Vec<u64> {
        let mut limbs: Vec<u64> = (0..n).map(|_| self.next()).collect();
        if let Some(top) = limbs.last_mut() {
            *top |= 1 << 40;
        }
        limbs
    }
}

/// Seconds per call of `f`, over `iterations` calls.
fn batch<R>(f: &mut impl FnMut() -> R, iterations: u64) -> f64 {
    let start = Instant::now();
    for _ in 0..iterations {
        black_box(f());
    }
    start.elapsed().as_secs_f64() / iterations as f64
}

/// The number of calls of `f` that last about [`BATCH`].
fn calibrate<R>(f: &mut impl FnMut() -> R) -> u64 {
    let mut iterations = 1;
    loop {
        let start = Instant::now();
        for _ in 0..iterations {
            black_box(f());
        }
        let elapsed = start.elapsed().as_secs_f64();
        if elapsed >= BATCH / 4.0 || iterations >= 1 << 30 {
            let per_call = elapsed / iterations as f64;
            return ((BATCH / per_call.max(1e-12)) as u64).max(1);
        }
        iterations *= 4;
    }
}

/// `(fastest ns of int, fastest ns of engine, median ratio int / engine)`.
fn compare<R, S>(mut int: impl FnMut() -> R, mut engine: impl FnMut() -> S) -> (f64, f64, f64) {
    let iterations = calibrate(&mut int).min(calibrate(&mut engine));
    let (mut best_int, mut best_engine) = (f64::INFINITY, f64::INFINITY);
    let mut ratios = Vec::with_capacity(ROUNDS);
    for round in 0..ROUNDS {
        let (t_int, t_engine) = if round % 2 == 0 {
            let t = batch(&mut int, iterations);
            (t, batch(&mut engine, iterations))
        } else {
            let t = batch(&mut engine, iterations);
            (batch(&mut int, iterations), t)
        };
        best_int = best_int.min(t_int);
        best_engine = best_engine.min(t_engine);
        ratios.push(t_int / t_engine);
    }
    ratios.sort_by(f64::total_cmp);
    (best_int * 1e9, best_engine * 1e9, ratios[ROUNDS / 2])
}

/// The operands of one size, on `dashu-int` and in the engine.
struct Operands {
    x: (Int, Integer),
    y: (Int, Integer),
    limbs: Vec<u64>,
    bytes: Vec<u8>,
}

impl Operands {
    fn new(n: usize, rng: &mut SplitMix64) -> Operands {
        let (a, mut b) = (rng.limbs(n), rng.limbs(n));
        // `y < x`, by its top limb.
        b[n - 1] = a[n - 1] >> 1;
        let pair = |limbs: &[u64]| (Int::from_limbs_le(limbs), Integer::from_limbs_le(limbs));
        let bytes = a.iter().flat_map(|limb| limb.to_le_bytes()).collect();
        Operands {
            x: pair(&a),
            y: pair(&b),
            limbs: a,
            bytes,
        }
    }
}

fn main() {
    // The integer engine runs on the thread pool of ceexp_core, as in the bindings.
    ceexp_core::threads::lend_to_engine();
    let only: Vec<String> = std::env::args().skip(1).collect();
    let wanted = |name: &str| only.is_empty() || only.iter().any(|o| o == name);
    let mut rng = SplitMix64(0x5eed);
    let operands: Vec<(usize, Operands)> = SIZES
        .iter()
        .map(|&n| (n, Operands::new(n, &mut rng)))
        .collect();
    println!("| operation | limbs | `dashu-int` (ns) | engine (ns) | `dashu-int` / engine |");
    println!("| :--- | ---: | ---: | ---: | ---: |");
    let mut slower = Vec::new();
    let mut row = |name: &str, n: usize, (int, engine, ratio): (f64, f64, f64)| {
        println!("| `{name}` | {n} | {int:.1} | {engine:.1} | {ratio:.2} |");
        if ratio < 1.0 {
            slower.push(format!("{name} at {n} limbs: {ratio:.2}"));
        }
    };
    for (n, o) in &operands {
        let n = *n;
        let ((x, a), (y, b)) = (&o.x, &o.y);
        if wanted("add") {
            row("add", n, compare(|| x + y, || a + b));
        }
        if wanted("sub") {
            row("sub", n, compare(|| x - y, || a - b));
        }
        if wanted("add_sub_owned") {
            // `acc + y - y` on an owned accumulator, which lends its limbs.
            let (mut s, mut t) = (Some(x.clone()), Some(a.clone()));
            let ratio = compare(
                || {
                    let acc = s.take().unwrap() + y;
                    s = Some(acc - y);
                },
                || {
                    let acc = t.take().unwrap() + b;
                    t = Some(acc - b);
                },
            );
            row("add_sub_owned", n, ratio);
        }
        if wanted("cmp") {
            row("cmp", n, compare(|| x.cmp(y), || a.cmp(b)));
        }
        if wanted("shl") {
            row(
                "shl",
                n,
                compare(|| x.checked_shl(SHIFT), || a.checked_shl(SHIFT)),
            );
        }
        if wanted("shr") {
            row(
                "shr",
                n,
                compare(|| x.shr_floor(SHIFT), || a.shr_floor(SHIFT)),
            );
        }
        if wanted("from_limbs") {
            row(
                "from_limbs",
                n,
                compare(
                    || Int::from_limbs_le(&o.limbs),
                    || Integer::from_limbs_le(&o.limbs),
                ),
            );
        }
        if wanted("from_bytes") {
            row(
                "from_bytes",
                n,
                compare(
                    || Int::from_sign_magnitude_le(true, &o.bytes),
                    || Integer::from_sign_magnitude_le(true, &o.bytes),
                ),
            );
        }
        if wanted("to_bytes") {
            row(
                "to_bytes",
                n,
                compare(|| x.to_sign_magnitude_le(), || a.to_sign_magnitude_le()),
            );
        }
    }
    for &n in &PRODUCT_SIZES {
        let (a, b, c) = (rng.limbs(n), rng.limbs(n), rng.limbs(n / 4 + 1));
        let (x, e) = (Int::from_limbs_le(&a), Integer::from_limbs_le(&a));
        let (y, f) = (Int::from_limbs_le(&b), Integer::from_limbs_le(&b));
        let (z, g) = (Int::from_limbs_le(&c), Integer::from_limbs_le(&c));
        if wanted("mul") {
            row(
                "mul",
                n,
                compare(|| x.checked_mul(&y), || e.checked_mul(&f)),
            );
        }
        if wanted("sqr") {
            row(
                "sqr",
                n,
                compare(|| x.checked_mul(&x), || e.checked_mul(&e)),
            );
        }
        if wanted("mul_quarter") && n >= 8 {
            // By `n / 4 + 1` limbs: by blocks in the engine, once both pass the threshold.
            row(
                "mul_quarter",
                n,
                compare(|| x.checked_mul(&z), || e.checked_mul(&g)),
            );
        }
    }
    // By `2n / 3 + 1` limbs: `toom32` in the engine, once the shorter operand passes the
    // threshold of Toom-3. In a loop of its own, so that the loop above allocates as it did
    // for #297: where the operands land in memory moves some cells by up to 10%.
    if wanted("mul_two_thirds") {
        for &n in PRODUCT_SIZES.iter().filter(|&&n| n >= 8) {
            let (a, d) = (rng.limbs(n), rng.limbs(2 * n / 3 + 1));
            let (x, e) = (Int::from_limbs_le(&a), Integer::from_limbs_le(&a));
            let (w, h) = (Int::from_limbs_le(&d), Integer::from_limbs_le(&d));
            row(
                "mul_two_thirds",
                n,
                compare(|| x.checked_mul(&w), || e.checked_mul(&h)),
            );
        }
    }
    // Powers of 3 (one odd limb, lifted to 3^40), of 10 (a factor 2 and the odd 5), and
    // of a base of two limbs, with results of about `digits` decimal digits; the second
    // column gives the limbs of the result.
    let wide = rng.limbs(2);
    let bases: [(&str, Int, Integer, f64); 3] = [
        ("pow_3", Int::from(3), Integer::from(3), 3f64.log10()),
        ("pow_10", Int::from(10), Integer::from(10), 1.0),
        (
            "pow_2_limbs",
            Int::from_limbs_le(&wide),
            Integer::from_limbs_le(&wide),
            Int::from_limbs_le(&wide).bit_length() as f64 * 2f64.log10(),
        ),
    ];
    for &digits in &POWER_DIGITS {
        for (name, x, e, digits_per_power) in &bases {
            if wanted("pow") || wanted(name) {
                let exp = (digits as f64 / digits_per_power).ceil() as u64;
                let limbs = (x.bit_length() * exp).div_ceil(64) as usize;
                row(
                    name,
                    limbs,
                    compare(|| x.checked_pow(exp), || e.checked_pow(exp)),
                );
            }
        }
    }
    // Products and squares by transforms (#299), after every other cell, so that the cells
    // above allocate as they did before.
    for &n in &TRANSFORM_SIZES {
        let (a, b) = (rng.limbs(n), rng.limbs(n));
        let (x, e) = (Int::from_limbs_le(&a), Integer::from_limbs_le(&a));
        let (y, f) = (Int::from_limbs_le(&b), Integer::from_limbs_le(&b));
        if wanted("mul") {
            row(
                "mul",
                n,
                compare(|| x.checked_mul(&y), || e.checked_mul(&f)),
            );
        }
        if wanted("sqr") {
            row(
                "sqr",
                n,
                compare(|| x.checked_mul(&x), || e.checked_mul(&e)),
            );
        }
    }
    // Divisions (#300), after every other cell: `2n` limbs by `n`, as the telemetry's
    // `divrem`; `n` limbs by `n / 4 + 1`, a quotient three times as long as its divisor;
    // `n + 2` limbs by `n`, a quotient of a few limbs; and the exact division of a product
    // of two operands of `n` limbs by one of them.
    for &n in &DIVISION_SIZES {
        let (a, b, c) = (rng.limbs(2 * n), rng.limbs(n), rng.limbs(n));
        let few = rng.limbs(n + 2);
        let (x, e) = (Int::from_limbs_le(&a), Integer::from_limbs_le(&a));
        let (y, f) = (Int::from_limbs_le(&b), Integer::from_limbs_le(&b));
        if wanted("divrem") {
            row(
                "divrem",
                n,
                compare(|| x.divmod_floor(&y), || e.divmod_floor(&f)),
            );
        }
        if wanted("divrem_quarter") && n >= 4 {
            let (z, g) = (
                Int::from_limbs_le(&b[..n / 4 + 1]),
                Integer::from_limbs_le(&b[..n / 4 + 1]),
            );
            let (w, h) = (Int::from_limbs_le(&a[..n]), Integer::from_limbs_le(&a[..n]));
            row(
                "divrem_quarter",
                n,
                compare(|| w.divmod_floor(&z), || h.divmod_floor(&g)),
            );
        }
        if wanted("divrem_few") {
            let (w, h) = (Int::from_limbs_le(&few), Integer::from_limbs_le(&few));
            row(
                "divrem_few",
                n,
                compare(|| w.divmod_floor(&y), || h.divmod_floor(&f)),
            );
        }
        if wanted("div_exact") {
            let (z, g) = (Int::from_limbs_le(&c), Integer::from_limbs_le(&c));
            let (p, q) = (z.checked_mul(&y).unwrap(), g.checked_mul(&f).unwrap());
            row(
                "div_exact",
                n,
                compare(|| p.div_exact(&y), || q.div_exact(&f)),
            );
        }
    }
    // gcds, roots and modular powers (#301), after every other cell: the gcd of two operands
    // of `n` limbs, and of two with a common factor of `n / 4 + 1` limbs; the square root of
    // `2n` limbs and the cube root of `3n`, roots of `n`; and up to 64 limbs, `pow_mod` with a
    // base, an exponent and a modulus of `n` limbs, the modulus odd and then even.
    for &n in &ROOT_SIZES {
        let (a, b, c) = (rng.limbs(n), rng.limbs(n), rng.limbs(n / 4 + 1));
        let (square, cube) = (rng.limbs(2 * n), rng.limbs(3 * n));
        let (base, exponent, mut modulus) = (rng.limbs(n), rng.limbs(n), rng.limbs(n));
        let (x, e) = (Int::from_limbs_le(&a), Integer::from_limbs_le(&a));
        let (y, f) = (Int::from_limbs_le(&b), Integer::from_limbs_le(&b));
        let small = n <= ROOT_SIZES[ROOT_SIZES.len() - 2];
        if wanted("gcd") && small {
            row("gcd", n, compare(|| x.gcd(&y), || e.gcd(&f)));
        }
        if wanted("gcd_common") && small {
            let (z, g) = (Int::from_limbs_le(&c), Integer::from_limbs_le(&c));
            let (p, q) = (x.checked_mul(&z).unwrap(), e.checked_mul(&g).unwrap());
            let (r, t) = (y.checked_mul(&z).unwrap(), f.checked_mul(&g).unwrap());
            row("gcd_common", n, compare(|| p.gcd(&r), || q.gcd(&t)));
        }
        if wanted("isqrt") {
            let (z, g) = (Int::from_limbs_le(&square), Integer::from_limbs_le(&square));
            row("isqrt", n, compare(|| z.isqrt(), || g.isqrt()));
        }
        if wanted("iroot3") && small {
            let (z, g) = (Int::from_limbs_le(&cube), Integer::from_limbs_le(&cube));
            row(
                "iroot3",
                n,
                compare(|| z.iroot_floor(3), || g.iroot_floor(3)),
            );
        }
        if n <= 64 {
            let (z, g) = (Int::from_limbs_le(&base), Integer::from_limbs_le(&base));
            let (w, h) = (
                Int::from_limbs_le(&exponent),
                Integer::from_limbs_le(&exponent),
            );
            for (name, low) in [("pow_mod", 1), ("pow_mod_even", 0)] {
                if wanted(name) {
                    modulus[0] = modulus[0] & !1 | low;
                    let (m, k) = (
                        Int::from_limbs_le(&modulus),
                        Integer::from_limbs_le(&modulus),
                    );
                    row(name, n, compare(|| z.pow_mod(&w, &m), || g.pow_mod(&h, &k)));
                }
            }
        }
    }

    // Radix conversions (#302), after every other cell: the decimal digits, the digits in
    // base 36, in base 16 and in base 8, whose digits cross limbs, of a number of `n`
    // limbs, and the parsing of its decimal digits.
    for &n in &RADIX_SIZES {
        let a = rng.limbs(n);
        let (x, e) = (Int::from_limbs_le(&a), Integer::from_limbs_le(&a));
        if wanted("to_decimal") {
            row(
                "to_decimal",
                n,
                compare(|| x.to_decimal(), || e.to_decimal()),
            );
        }
        for (name, radix) in [("to_radix36", 36), ("to_radix16", 16), ("to_radix8", 8)] {
            if wanted(name) {
                row(
                    name,
                    n,
                    compare(|| x.to_radix_upper(radix), || e.to_radix_upper(radix)),
                );
            }
        }
        if wanted("from_decimal") {
            let text = x.to_decimal();
            row(
                "from_decimal",
                n,
                compare(
                    || Int::from_decimal_digits(&text),
                    || Integer::from_decimal_digits(&text),
                ),
            );
        }
    }
    // The same operations on many pairs of operands in turn, from a generator of their own,
    // which leaves the operands of the other rows as they were: the gcd of two operands of
    // `n` limbs, `2n` limbs by `n`, and `n` limbs by `n / 4 + 1`. A cell is the time of one.
    let mut rng = SplitMix64(0x517);
    for &n in &MANY_SIZES {
        let pairs = MANY_LIMBS / n;
        let mut draw = |xs: usize, ys: usize| -> (Vec<(Int, Int)>, Vec<(Integer, Integer)>) {
            (0..pairs)
                .map(|_| {
                    let (a, b) = (rng.limbs(xs), rng.limbs(ys));
                    (
                        (Int::from_limbs_le(&a), Int::from_limbs_le(&b)),
                        (Integer::from_limbs_le(&a), Integer::from_limbs_le(&b)),
                    )
                })
                .unzip()
        };
        let each = |(int, engine, ratio): (f64, f64, f64)| {
            (int / pairs as f64, engine / pairs as f64, ratio)
        };
        let (int, engine) = draw(n, n);
        if wanted("gcd_many") {
            let t = compare(
                || int.iter().for_each(|(x, y)| drop(black_box(x.gcd(y)))),
                || engine.iter().for_each(|(e, f)| drop(black_box(e.gcd(f)))),
            );
            row("gcd_many", n, each(t));
        }
        for (name, xs, ys) in [
            ("divrem_many", 2 * n, n),
            ("divrem_quarter_many", n, n / 4 + 1),
        ] {
            let (int, engine) = draw(xs, ys);
            if wanted(name) && xs > ys {
                let t = compare(
                    || {
                        int.iter()
                            .for_each(|(x, y)| drop(black_box(x.divmod_floor(y))))
                    },
                    || {
                        engine
                            .iter()
                            .for_each(|(e, f)| drop(black_box(e.divmod_floor(f))))
                    },
                );
                row(name, n, each(t));
            }
        }
    }
    if slower.is_empty() {
        println!("\nThe engine is not slower than `dashu-int` in any cell.");
    } else {
        println!("\nCells where the engine is slower: {}.", slower.join("; "));
    }
}
