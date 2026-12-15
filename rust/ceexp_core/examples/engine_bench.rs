//! The integer engine of ADR-0011 (`bigint::raw`) against `Int`, which runs on
//! `dashu-int`, operation by operation (#296).
//!
//! Each operation runs on the same operands in both, at sizes from one limb to 16,384
//! limbs. A round times a batch of each, back to back, and alternates which goes first,
//! because the clock of a laptop drifts between rounds. A cell is the fastest round of
//! each side; the last column is the median of the paired ratios `Int / engine`, so a
//! ratio below 1 marks the engine slower, which the gate of ADR-0011 forbids. The tickets
//! of E2 and E3 add their operations here.
//!
//! ```text
//! cargo run --release -p ceexp_core --example engine_bench
//! cargo run --release -p ceexp_core --example engine_bench -- add shl
//! ```

use std::hint::black_box;
use std::time::Instant;

use ceexp_core::bigint::Int;
use ceexp_core::bigint::raw::Integer;

/// Operand sizes, in limbs.
const SIZES: [usize; 11] = [1, 2, 3, 4, 8, 16, 64, 256, 1024, 4096, 16384];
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

/// The operands of one size, as `Int` and in the engine.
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
    let only: Vec<String> = std::env::args().skip(1).collect();
    let wanted = |name: &str| only.is_empty() || only.iter().any(|o| o == name);
    let mut rng = SplitMix64(0x5eed);
    let operands: Vec<(usize, Operands)> = SIZES
        .iter()
        .map(|&n| (n, Operands::new(n, &mut rng)))
        .collect();
    println!("| operation | limbs | `Int` (ns) | engine (ns) | `Int` / engine |");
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
    if slower.is_empty() {
        println!("\nThe engine is not slower than `Int` in any cell.");
    } else {
        println!("\nCells where the engine is slower: {}.", slower.join("; "));
    }
}
