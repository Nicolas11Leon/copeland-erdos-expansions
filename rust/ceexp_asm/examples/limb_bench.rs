//! Times each limb kernel at each level of kernels that the CPU has, against the scalar
//! mirror.
//!
//! ```text
//! cargo run --release -p ceexp_asm --example limb_bench [-- [--rounds N] [KERNEL ...]]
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
//! mirror over that of the level in use. The CI prints this table on each platform.

use ceexp_asm::dispatch::{self, Kernels, Level};
use std::hint::black_box;
use std::time::Instant;

const LENGTHS: [usize; 15] = [1, 2, 3, 4, 5, 6, 7, 8, 16, 32, 64, 128, 512, 2048, 8192];
/// The batches per time, by default.
const ROUNDS: usize = 21;
/// The multiplier of `mul_1`, `addmul_1` and `submul_1`.
const LIMB: u64 = 0x9e37_79b9_7f4a_7c15;

/// The result and the two operands of a call, `n` limbs each, in one allocation.
struct Buffers {
    arena: Vec<u64>,
    r: usize,
    a: usize,
    b: usize,
    n: usize,
}

impl Buffers {
    /// Limbs in 4 KiB.
    const PAGE: usize = 512;
    /// The distance in limbs between the starts of two buffers, modulo 4 KiB.
    const STEP: usize = 168;

    fn new(n: usize) -> Buffers {
        let span = n.div_ceil(Self::PAGE) * Self::PAGE + Self::STEP;
        let mut arena = vec![0u64; 3 * span + Self::PAGE];
        // The first limb of the arena that starts a page; the address of a `u64` is a
        // multiple of 8.
        let skip = (4096 - arena.as_ptr() as usize % 4096) % 4096 / 8;
        let (r, a, b) = (skip, skip + span, skip + 2 * span);
        for (start, seed) in [(r, 3u64), (a, 1), (b, 2)] {
            let mut x = seed;
            for limb in &mut arena[start..start + n] {
                x = x
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                *limb = x ^ (x >> 29);
            }
        }
        Buffers { arena, r, a, b, n }
    }

    fn parts(&mut self) -> (&mut [u64], &[u64], &[u64]) {
        let n = self.n;
        let (low, high) = self.arena.split_at_mut(self.a);
        let b = self.b - self.a;
        (&mut low[self.r..self.r + n], &high[..n], &high[b..b + n])
    }
}

/// Nanoseconds per call of `run` with each table, on buffers of `n` limbs: the fastest
/// of `rounds` batches.
fn time<F>(tables: &[&'static Kernels], n: usize, rounds: usize, run: F) -> Vec<f64>
where
    F: Fn(&Kernels, &mut [u64], &[u64], &[u64]) -> u64,
{
    let mut bufs = Buffers::new(n);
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
fn rows<F>(plan: &Plan, name: &str, run: F)
where
    F: Fn(&Kernels, &mut [u64], &[u64], &[u64]) -> u64 + Copy,
{
    if !plan.only.is_empty() && !plan.only.iter().any(|k| k == name) {
        return;
    }
    let (tables, current) = (&plan.tables, plan.current);
    for n in LENGTHS {
        let times = time(tables, n, plan.rounds, run);
        let mut row = format!("| `{name}` | {n} |");
        for ns in &times {
            row.push_str(&format!(" {ns:.1} |"));
        }
        println!("{row} {:.2} |", times[0] / times[current]);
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
    let report = ceexp_asm::report();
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
    rows(&plan, "add_n", |k, r, a, b| k.add_n(r, a, b));
    rows(&plan, "add_n_in", |k, r, _, b| k.add_n_in(r, b));
    rows(&plan, "sub_n", |k, r, a, b| k.sub_n(r, a, b));
    rows(&plan, "sub_n_in", |k, r, _, b| k.sub_n_in(r, b));
    rows(&plan, "mul_1", |k, r, a, _| k.mul_1(r, a, black_box(LIMB)));
    rows(&plan, "mul_1_in", |k, r, _, _| {
        k.mul_1_in(r, black_box(LIMB))
    });
    rows(&plan, "addmul_1", |k, r, a, _| {
        k.addmul_1(r, a, black_box(LIMB))
    });
    rows(&plan, "submul_1", |k, r, a, _| {
        k.submul_1(r, a, black_box(LIMB))
    });
}
