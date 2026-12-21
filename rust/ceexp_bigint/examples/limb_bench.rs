//! Times each limb kernel at each level of kernels that the CPU has, against the scalar
//! mirror.
//!
//! ```text
//! cargo run --release -p ceexp-bigint --example limb_bench [-- [--rounds N] [KERNEL ...]]
//! ```
//!
//! With kernel names, only those kernels run; `--rounds` sets the number of batches per
//! time (21 by default).
//!
//! Each level runs through its own table ([`dispatch::kernels_for`]), so that every call
//! pays the same dispatch; a level whose table holds the same versions as the level
//! below it is left out. All levels work on the same buffers: the result and the two
//! operands start 1,344 bytes apart modulo 4 KiB, so that no load waits on an earlier
//! store whose address agrees with its own in the low 12 bits ("4K aliasing"). The levels
//! run interleaved, in batches of about half a millisecond; a time is the fastest batch
//! of the rounds, in nanoseconds per call, and the last column is the time of the scalar
//! mirror over that of the level in use. The products (`mul_basecase` of two operands of
//! `n` limbs, `sqr_basecase` and `sqr_diag_addlsh1`) run at the lengths of a basecase,
//! up to 128 limbs, and a last table gives the time of `mul_basecase` over that of
//! `sqr_basecase` at the level in use. `divrem_1` runs twice: by `10^19`, whose top bit is
//! set, and by `10^18`, whose top bit is clear, so that the division also shifts the
//! dividend. The levels of butterflies of the number-theoretic transforms
//! (`ntt_forward_level` and `ntt_backward_level`) run on 4,096 points modulo
//! `69 2^55 + 1`, and their column `n` is the half of their blocks. `decimal_chunks` reads
//! `n` chunks of 19 random decimal digits. The CI prints these tables on each platform.

use ceexp_bigint::limb::dispatch::{self, Kernels, Level};
use std::hint::black_box;
use std::time::Instant;

const LENGTHS: [usize; 15] = [1, 2, 3, 4, 5, 6, 7, 8, 16, 32, 64, 128, 512, 2048, 8192];
/// The lengths of the operands of the products.
const PRODUCT_LENGTHS: [usize; 14] = [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128];
/// The batches per time, by default.
const ROUNDS: usize = 21;
/// The multiplier of `mul_1`, `addmul_1` and `submul_1`.
const LIMB: u64 = 0x9e37_79b9_7f4a_7c15;
/// The shift of `shl_bits` and `shr_bits`.
const SHIFT: u32 = 13;
/// The divisors of `divrem_1`: 10^19, whose top bit is set, and 10^18, whose top bit is
/// not, so that the division shifts the dividend as it goes.
const DIVISORS: [(&str, u64); 2] = [
    ("divrem_1", 10_000_000_000_000_000_000),
    ("divrem_1 by 10^18", 1_000_000_000_000_000_000),
];

/// The counts of chunks of 19 digits of `decimal_chunks`.
const CHUNK_COUNTS: [usize; 12] = [1, 2, 3, 4, 5, 8, 16, 32, 64, 128, 512, 2048];

/// The prime of the butterflies, `69 2^55 + 1`, below `2^62`.
const NTT_PRIME: u64 = (69 << 55) + 1;
/// The points of a level of butterflies.
const NTT_POINTS: usize = 4_096;
/// The halves of the blocks of the levels of butterflies.
const NTT_HALVES: [usize; 8] = [1, 2, 4, 8, 16, 64, 256, 2_048];

/// The result, of `len` limbs, and the two operands of a call, of `n` limbs each, in one
/// allocation.
struct Buffers {
    arena: Vec<u64>,
    r: usize,
    a: usize,
    b: usize,
    n: usize,
    len: usize,
}

impl Buffers {
    /// Limbs in 4 KiB.
    const PAGE: usize = 512;
    /// The distance in limbs between the starts of two buffers, modulo 4 KiB.
    const STEP: usize = 168;

    fn new(n: usize, len: usize) -> Buffers {
        let span = n.max(len).div_ceil(Self::PAGE) * Self::PAGE + Self::STEP;
        let mut arena = vec![0u64; 3 * span + Self::PAGE];
        // The first limb of the arena that starts a page; the address of a `u64` is a
        // multiple of 8.
        let skip = (4096 - arena.as_ptr() as usize % 4096) % 4096 / 8;
        let (r, a, b) = (skip, skip + span, skip + 2 * span);
        for (start, seed, count) in [(r, 3u64, len), (a, 1, n), (b, 2, n)] {
            let mut x = seed;
            for limb in &mut arena[start..start + count] {
                x = x
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                *limb = x ^ (x >> 29);
            }
        }
        Buffers {
            arena,
            r,
            a,
            b,
            n,
            len,
        }
    }

    fn parts(&mut self) -> (&mut [u64], &[u64], &[u64]) {
        let n = self.n;
        let (low, high) = self.arena.split_at_mut(self.a);
        let b = self.b - self.a;
        (
            &mut low[self.r..self.r + self.len],
            &high[..n],
            &high[b..b + n],
        )
    }
}

/// Nanoseconds per call of `run` with each table, on operands of `n` limbs and a result
/// of `len`: the fastest of `rounds` batches.
fn time<F>(tables: &[&'static Kernels], n: usize, len: usize, rounds: usize, run: F) -> Vec<f64>
where
    F: Fn(&Kernels, &mut [u64], &[u64], &[u64]) -> u64,
{
    let mut bufs = Buffers::new(n, len);
    let (r, a, b) = bufs.parts();
    let mut batch = |table: &Kernels, reps: u64| {
        let start = Instant::now();
        for _ in 0..reps {
            black_box(run(table, black_box(&mut *r), black_box(a), black_box(b)));
        }
        start.elapsed().as_secs_f64()
    };
    let mut reps = 1u64;
    while batch(tables[0], reps) < 5e-4 && reps < 1 << 30 {
        reps *= 2;
    }
    let mut best = vec![f64::INFINITY; tables.len()];
    for _ in 0..rounds {
        for (table, best) in tables.iter().zip(&mut best) {
            *best = best.min(batch(table, reps) * 1e9 / reps as f64);
        }
    }
    best
}

/// What to time: the tables, the index of the table in use, the kernels (all if empty)
/// and the batches per time.
struct Plan {
    tables: Vec<&'static Kernels>,
    current: usize,
    only: Vec<String>,
    rounds: usize,
}

/// Prints the rows of one kernel, unless the plan leaves it out: a time per table and
/// length, and the speed-up of the table in use over the scalar mirror (`tables[0]`).
/// The result has `n` limbs, or `2n` for a product. Returns the times of the table in
/// use, by length.
fn rows<F>(plan: &Plan, name: &str, product: bool, run: F) -> Option<Vec<f64>>
where
    F: Fn(&Kernels, &mut [u64], &[u64], &[u64]) -> u64 + Copy,
{
    let kernel = name.split(' ').next().unwrap_or(name);
    if !plan.only.is_empty() && !plan.only.iter().any(|k| k == kernel) {
        return None;
    }
    let (tables, current) = (&plan.tables, plan.current);
    let lengths: &[usize] = if product { &PRODUCT_LENGTHS } else { &LENGTHS };
    let mut in_use = Vec::new();
    for &n in lengths {
        let len = if product { 2 * n } else { n };
        let times = time(tables, n, len, plan.rounds, run);
        let mut row = format!("| `{name}` | {n} |");
        for ns in &times {
            row.push_str(&format!(" {ns:.1} |"));
        }
        println!("{row} {:.2} |", times[0] / times[current]);
        in_use.push(times[current]);
    }
    Some(in_use)
}

/// Prints the rows of a level of butterflies, as [`rows`] does, at each half of the blocks
/// of [`NTT_HALVES`]: points below `2p`, which both levels keep below `4p`, and roots
/// below `p` with their factors of Shoup's.
fn ntt_rows<F>(plan: &Plan, name: &str, run: F)
where
    F: Fn(&Kernels, &mut [u64], &[u64], usize, u64) + Copy,
{
    if !plan.only.is_empty() && !plan.only.iter().any(|k| k == name) {
        return;
    }
    let mut x = 1u64;
    let mut next = move || {
        x = x
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        x ^ (x >> 29)
    };
    for half in NTT_HALVES {
        let mut points: Vec<u64> = (0..NTT_POINTS).map(|_| next() % (2 * NTT_PRIME)).collect();
        let roots: Vec<u64> = (0..NTT_POINTS / (2 * half))
            .flat_map(|_| {
                let w = next() % NTT_PRIME;
                [w, ((u128::from(w) << 64) / u128::from(NTT_PRIME)) as u64]
            })
            .collect();
        let mut batch = |table: &Kernels, reps: u64| {
            let start = Instant::now();
            for _ in 0..reps {
                run(
                    table,
                    black_box(&mut points),
                    black_box(&roots),
                    half,
                    NTT_PRIME,
                );
            }
            start.elapsed().as_secs_f64()
        };
        let mut reps = 1u64;
        while batch(plan.tables[0], reps) < 5e-4 && reps < 1 << 30 {
            reps *= 2;
        }
        let mut best = vec![f64::INFINITY; plan.tables.len()];
        for _ in 0..plan.rounds {
            for (table, best) in plan.tables.iter().zip(&mut best) {
                *best = best.min(batch(table, reps) * 1e9 / reps as f64);
            }
        }
        let mut row = format!("| `{name}` | {half} |");
        for ns in &best {
            row.push_str(&format!(" {ns:.1} |"));
        }
        println!("{row} {:.2} |", best[0] / best[plan.current]);
    }
}

/// Prints the rows of `decimal_chunks`, as [`rows`] does, at each count of chunks of
/// [`CHUNK_COUNTS`], on random digits.
fn chunk_rows(plan: &Plan) {
    let name = "decimal_chunks";
    if !plan.only.is_empty() && !plan.only.iter().any(|k| k == name) {
        return;
    }
    let mut x = 1u64;
    for n in CHUNK_COUNTS {
        let digits: Vec<u8> = (0..19 * n)
            .map(|_| {
                x = x
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                b'0' + ((x >> 33) % 10) as u8
            })
            .collect();
        let mut values = vec![0u64; n];
        let mut batch = |table: &Kernels, reps: u64| {
            let start = Instant::now();
            for _ in 0..reps {
                black_box(table.decimal_chunks(black_box(&mut values), black_box(&digits)));
            }
            start.elapsed().as_secs_f64()
        };
        let mut reps = 1u64;
        while batch(plan.tables[0], reps) < 5e-4 && reps < 1 << 30 {
            reps *= 2;
        }
        let mut best = vec![f64::INFINITY; plan.tables.len()];
        for _ in 0..plan.rounds {
            for (table, best) in plan.tables.iter().zip(&mut best) {
                *best = best.min(batch(table, reps) * 1e9 / reps as f64);
            }
        }
        let mut row = format!("| `{name}` | {n} |");
        for ns in &best {
            row.push_str(&format!(" {ns:.1} |"));
        }
        println!("{row} {:.2} |", best[0] / best[plan.current]);
    }
}

fn main() {
    let mut only = Vec::new();
    let mut rounds = ROUNDS;
    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        if arg == "--rounds" {
            rounds = args
                .next()
                .and_then(|count| count.parse().ok())
                .filter(|&count| count > 0)
                .expect("--rounds takes a positive count");
        } else {
            only.push(arg);
        }
    }
    // The tables of the levels that the CPU has, without repeats.
    let mut tables: Vec<&'static Kernels> = Vec::new();
    for table in Level::ALL.into_iter().filter_map(dispatch::kernels_for) {
        if tables
            .last()
            .is_none_or(|last| last.versions() != table.versions())
        {
            tables.push(table);
        }
    }
    let in_use = dispatch::kernels().versions();
    let current = tables
        .iter()
        .rposition(|t| t.versions() == in_use)
        .expect("the table in use holds the versions of some level");
    let report = ceexp_bigint::limb::report();
    println!(
        "{} with {}; level in use: {} (the versions of level {})",
        report.arch,
        if report.detected.is_empty() {
            "no extension".to_owned()
        } else {
            report.detected.join(", ")
        },
        report.level,
        tables[current].level().name(),
    );
    let mut header = String::from("| kernel | n |");
    let mut rule = String::from("| :--- | ---: |");
    for table in &tables {
        header.push_str(&format!(" {} (ns) |", table.level().name()));
        rule.push_str(" ---: |");
    }
    println!("\n{header} scalar / in use |\n{rule} ---: |");

    let plan = Plan {
        tables,
        current,
        only,
        rounds,
    };
    rows(&plan, "add_n", false, |k, r, a, b| k.add_n(r, a, b));
    rows(&plan, "add_n_in", false, |k, r, _, b| k.add_n_in(r, b));
    rows(&plan, "sub_n", false, |k, r, a, b| k.sub_n(r, a, b));
    rows(&plan, "sub_n_in", false, |k, r, _, b| k.sub_n_in(r, b));
    rows(&plan, "mul_1", false, |k, r, a, _| {
        k.mul_1(r, a, black_box(LIMB))
    });
    rows(&plan, "mul_1_in", false, |k, r, _, _| {
        k.mul_1_in(r, black_box(LIMB))
    });
    rows(&plan, "addmul_1", false, |k, r, a, _| {
        k.addmul_1(r, a, black_box(LIMB))
    });
    rows(&plan, "submul_1", false, |k, r, a, _| {
        k.submul_1(r, a, black_box(LIMB))
    });
    let mul = rows(&plan, "mul_basecase", true, |k, r, a, b| {
        k.mul_basecase(r, a, b);
        r[0]
    });
    let sqr = rows(&plan, "sqr_basecase", true, |k, r, a, _| {
        k.sqr_basecase(r, a);
        r[0]
    });
    rows(&plan, "sqr_diag_addlsh1", true, |k, r, a, _| {
        k.sqr_diag_addlsh1(r, a)
    });
    rows(&plan, "shl_bits", false, |k, r, a, _| {
        k.shl_bits(r, a, black_box(SHIFT))
    });
    rows(&plan, "shr_bits", false, |k, r, a, _| {
        k.shr_bits(r, a, black_box(SHIFT))
    });
    for (name, d) in DIVISORS {
        rows(&plan, name, false, |k, r, a, _| {
            k.divrem_1(r, a, black_box(d))
        });
    }
    rows(&plan, "divexact_by3", false, |k, r, a, _| {
        k.divexact_by3(r, a)
    });
    ntt_rows(&plan, "ntt_forward_level", |k, a, roots, half, p| {
        k.ntt_forward_level(a, roots, half, p)
    });
    ntt_rows(&plan, "ntt_backward_level", |k, a, roots, half, p| {
        k.ntt_backward_level(a, roots, half, p)
    });
    chunk_rows(&plan);
    if let (Some(mul), Some(sqr)) = (mul, sqr) {
        println!("\n| n | `mul_basecase` / `sqr_basecase`, level in use |\n| ---: | ---: |");
        for ((n, mul), sqr) in PRODUCT_LENGTHS.iter().zip(mul).zip(sqr) {
            println!("| {n} | {:.2} |", mul / sqr);
        }
    }
}
