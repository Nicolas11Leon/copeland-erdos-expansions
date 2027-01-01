//! Timings for the calibration of the engine's thresholds (#309).
//!
//! `benchmarks/calibrate_thresholds.py` builds this example once per candidate value of a
//! threshold, through the variables `CEEXP_TUNE_*` that `ceexp-bigint` and `ceexp_core`
//! read when they are compiled (the module `tune` of `ceexp-bigint`), and runs the builds
//! in alternation. A run times one group of operations at the sizes it is given and prints
//! one line of JSON per size, with the seconds that a number of `calls` takes. Each line also
//! carries a 64-bit FNV-1a fingerprint of the results, which is not cryptographic and must be
//! the same in every build: a threshold changes the time, never a value.
//! `benchmarks/bench_elementary.py --peers` reads the times of the elementary functions here.
//!
//! ```text
//! cargo run --release -p ceexp_core --example calibrate -- mul 16,24,32,48
//! CEEXP_TUNE_KARATSUBA_MUL=24 cargo run --release -p ceexp_core --example calibrate -- mul 16,24,32,48
//! ```
//!
//! The groups, with their sizes in limbs unless noted: `mul`, the product of two operands
//! of the size; `sqr`, a square; `div`, a numerator of twice the size by a divisor of the
//! size, with its remainder; `bdiv`, the exact division of a product of two operands of the
//! size by one of them; `gcd`, two operands of the size; `cf`, the continued fraction shared
//! by `[x/d, (x + 1)/d]` for `x` and `d` of the size (`certify_rec_cf`); `rad`, the radicals
//! of that many consecutive values from [`RAD_FROM`]; `rad_spread`, the radicals of
//! [`SPREAD_LEN`] values from [`SPREAD_FROM`], the size apart; and the functions of
//! [`ELEMENTARY`], their enclosures at [`ARGUMENTS`] points between 1/2 and 1, at the greatest
//! multiple of 64 bits whose evaluation takes the size. The operands of a size come from the
//! same seed in every build. A point is the fastest of [`ROUNDS`] batches, each repeating the
//! operation for at least [`BATCH`] seconds.

use std::hint::black_box;
use std::time::Instant;

use ceexp_core::bigint::Int;
use ceexp_core::bin_interval::BinInterval;
use ceexp_core::{constants, expansions, operators, transcendentals};

/// Minimum duration of one batch, in seconds.
const BATCH: f64 = 0.02;

/// Batches per point; the point is the fastest.
const ROUNDS: usize = 5;

/// The first value of the batches of `rad`: its square root, 1,000, leaves the length of
/// the batch as the only condition of the sieve that these sizes meet or miss.
const RAD_FROM: u64 = 1_000_000;

/// The length of the batches of `rad_spread`.
const SPREAD_LEN: usize = 4_096;

/// The first value of the batches of `rad_spread`.
const SPREAD_FROM: u64 = 1_000_000_000;

const ELEMENTARY: [&str; 6] = ["exp", "ln", "sin_cos", "tan", "atan", "pow_real"];

/// The arguments of each elementary function: its time depends on them a little.
const ARGUMENTS: usize = 8;

struct SplitMix64(u64);

impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// An integer of `n` limbs whose top bit is set.
    fn int(&mut self, n: usize) -> Int {
        let mut limbs: Vec<u64> = (0..n).map(|_| self.next()).collect();
        if let Some(top) = limbs.last_mut() {
            *top |= 1 << 63;
        }
        Int::from_limbs_le(&limbs)
    }
}

/// 64-bit FNV-1a, folded over every piece of a result.
struct Fingerprint(u64);

impl Fingerprint {
    fn new() -> Fingerprint {
        Fingerprint(0xCBF2_9CE4_8422_2325)
    }

    fn bytes(&mut self, data: &[u8]) {
        for &byte in data {
            self.0 ^= u64::from(byte);
            self.0 = self.0.wrapping_mul(0x0000_0100_0000_01B3);
        }
    }

    fn int(&mut self, v: &Int) {
        let (negative, magnitude) = v.to_sign_magnitude_le();
        self.bytes(&[u8::from(negative)]);
        self.bytes(&(magnitude.len() as u64).to_le_bytes());
        self.bytes(&magnitude);
    }

    fn word(&mut self, v: u64) {
        self.bytes(&v.to_le_bytes());
    }
}

/// The time of one call of `op`, in seconds: the fastest of [`ROUNDS`] batches of as many
/// calls as last at least [`BATCH`] seconds.
fn time<T>(mut op: impl FnMut() -> T) -> f64 {
    let mut calls: u32 = 1;
    loop {
        let start = Instant::now();
        for _ in 0..calls {
            black_box(op());
        }
        let elapsed = start.elapsed().as_secs_f64();
        if elapsed >= BATCH {
            break;
        }
        let factor = if elapsed > 0.0 {
            (BATCH / elapsed * 1.1).ceil().clamp(2.0, 64.0) as u32
        } else {
            64
        };
        calls = calls.saturating_mul(factor);
    }
    let mut best = f64::INFINITY;
    for _ in 0..ROUNDS {
        let start = Instant::now();
        for _ in 0..calls {
            black_box(op());
        }
        best = best.min(start.elapsed().as_secs_f64() / f64::from(calls));
    }
    best
}

/// The seed of the operands of `group` at `size`.
fn seed(group: &str, size: usize) -> u64 {
    let mut fingerprint = Fingerprint::new();
    fingerprint.bytes(group.as_bytes());
    fingerprint.word(size as u64);
    fingerprint.0
}

/// The time of one operation of `group` at `size`, and the fingerprint of its results;
/// `None` for a group that does not exist.
fn point(group: &str, size: usize) -> Option<(f64, u64)> {
    let mut rng = SplitMix64(seed(group, size));
    let mut fingerprint = Fingerprint::new();
    let seconds = match group {
        "mul" => {
            let (a, b) = (rng.int(size), rng.int(size));
            fingerprint.int(&a.checked_mul(&b).expect("a product"));
            time(|| a.checked_mul(black_box(&b)))
        }
        "sqr" => {
            let a = rng.int(size);
            fingerprint.int(&a.checked_mul(&a).expect("a square"));
            time(|| a.checked_mul(black_box(&a)))
        }
        "div" => {
            let (n, d) = (rng.int(2 * size), rng.int(size));
            let (q, r) = n.divmod_floor(&d).expect("a division");
            fingerprint.int(&q);
            fingerprint.int(&r);
            time(|| n.divmod_floor(black_box(&d)))
        }
        "bdiv" => {
            let (q, d) = (rng.int(size), rng.int(size));
            let n = q.checked_mul(&d).expect("a product");
            let exact = n.div_exact(&d).expect("an exact division");
            assert!(exact == q, "an exact division that missed its quotient");
            fingerprint.int(&exact);
            time(|| n.div_exact(black_box(&d)))
        }
        "gcd" => {
            let (a, b) = (rng.int(size), rng.int(size));
            fingerprint.int(&a.gcd(&b));
            time(|| a.gcd(black_box(&b)))
        }
        "cf" => {
            let (lo, den) = (rng.int(size), rng.int(size));
            let hi = &lo + &Int::ONE;
            let terms = expansions::certify_rec_cf(&lo, &den, &hi, &den, None, None)
                .expect("a continued fraction");
            fingerprint.word(terms.len() as u64);
            for term in &terms {
                fingerprint.int(term);
            }
            time(|| expansions::certify_rec_cf(black_box(&lo), &den, &hi, &den, None, None))
        }
        "rad" => {
            let ns: Vec<u64> = (RAD_FROM..).take(size).collect();
            for r in operators::rad_batch(&ns).expect("the radicals") {
                fingerprint.word(r);
            }
            time(|| operators::rad_batch(black_box(&ns)))
        }
        "rad_spread" => {
            let step = size as u64;
            let ns: Vec<u64> = (0..SPREAD_LEN as u64)
                .map(|i| SPREAD_FROM + i * step)
                .collect();
            for r in operators::rad_batch(&ns).expect("the radicals") {
                fingerprint.word(r);
            }
            time(|| operators::rad_batch(black_box(&ns)))
        }
        _ if ELEMENTARY.contains(&group) => {
            // 48 of the bits of the limbs are left for the guard bits and the errors.
            let bits = 64 * (size as i64 - 1);
            let point = |x: Int| BinInterval::new(x.clone(), x, 64 * size as i64);
            let xs: Vec<_> = (0..ARGUMENTS)
                .map(|_| point(rng.int(size)).expect("a point"))
                .collect();
            let call = |x: &BinInterval| match group {
                "exp" => constants::exp_interval(x, bits),
                "ln" => transcendentals::ln_interval(x, bits),
                "atan" => transcendentals::atan_interval(x, bits),
                "tan" => transcendentals::tan_interval(x, bits),
                "pow_real" => transcendentals::pow_real_interval(x, x, bits),
                _ => transcendentals::sin_cos_interval(x, bits).map(|(sin, _)| sin),
            };
            for x in &xs {
                let y = call(x).expect("an enclosure");
                fingerprint.int(y.lo());
                fingerprint.int(y.hi());
            }
            time(|| xs.iter().for_each(|x| drop(black_box(call(black_box(x))))))
        }
        _ => return None,
    };
    Some((seconds, fingerprint.0))
}

fn main() {
    // The integer engine runs on the thread pool of ceexp_core, as in the bindings.
    ceexp_core::threads::lend_to_engine();
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [group, sizes] = &args[..] else {
        eprintln!("usage: calibrate GROUP SIZE[,SIZE...]");
        std::process::exit(2);
    };
    for size in sizes.split(',') {
        let Ok(size) = size.parse::<usize>() else {
            eprintln!("not a size: {size}");
            std::process::exit(2);
        };
        if size == 0 {
            eprintln!("sizes start at 1");
            std::process::exit(2);
        }
        let Some((seconds, fingerprint)) = point(group, size) else {
            eprintln!(
                "no group {group}: mul, sqr, div, bdiv, gcd, cf, rad, rad_spread, {}",
                ELEMENTARY.join(", ")
            );
            std::process::exit(2);
        };
        let calls = if ELEMENTARY.contains(&group.as_str()) {
            ARGUMENTS
        } else {
            1
        };
        println!(
            "{{\"group\":\"{group}\",\"size\":{size},\"calls\":{calls},\"seconds\":{seconds:e},\"fingerprint\":\"{fingerprint:016x}\"}}"
        );
    }
}
