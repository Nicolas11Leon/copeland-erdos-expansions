//! Times `powmod_batch` at each level of kernels that the CPU has, against the scalar
//! mirror, in alternation (#350).
//!
//! The lanes are those that `power_residue_batch` of `ceexp_core` makes: `base^n mod m`
//! for consecutive `n`, `m` the odd part of `n` when it is not 1, in calls of 256 lanes.
//! Each level runs through its own table ([`dispatch::kernels_for`]), so that every call
//! pays the same dispatch; a level whose version of `powmod_batch` is that of the level
//! below it is left out. The scalar table runs twice, the second time as a control
//! (A/A), whose ratio to the first shows the noise of the machine. Each round times every
//! entry once, in one order and then in the other; each entry keeps the best of
//! [`ROUNDS`] rounds. Every result is checked against the scalar mirror.
//!
//! ```text
//! cargo run --release -p ceexp-bigint --example powmod_bench
//! ```
use ceexp_bigint::limb::dispatch::{self, Kernels, Level};
use ceexp_bigint::limb::scalar;
use std::time::Instant;

/// The lanes of one call, as `power_residue_batch` makes them.
const CHUNK: usize = 256;
/// The lanes of one timing.
const LANES: usize = CHUNK * 256;
/// The rounds; each entry keeps its best.
const ROUNDS: usize = 11;

/// The moduli and exponents of `count` lanes: the odd parts `m > 1` of the `n` from
/// `start` on, and those `n`.
fn workload(start: u64, count: usize) -> (Vec<u64>, Vec<u64>) {
    let (mut moduli, mut exps) = (Vec::with_capacity(count), Vec::with_capacity(count));
    let mut n = start;
    while moduli.len() < count {
        let m = n >> n.trailing_zeros();
        if m > 1 {
            moduli.push(m);
            exps.push(n);
        }
        n += 1;
    }
    (moduli, exps)
}

/// The version of `powmod_batch` in `table`.
fn version(table: &Kernels) -> &'static str {
    table
        .versions()
        .into_iter()
        .find(|&(name, _)| name == "powmod_batch")
        .map_or("?", |(_, version)| version)
}

fn main() {
    let mut tables: Vec<&'static Kernels> = Vec::new();
    for level in Level::ALL {
        if let Some(table) = dispatch::kernels_for(level) {
            if tables
                .last()
                .is_none_or(|last| version(last) != version(table))
            {
                tables.push(table);
            }
        }
    }
    let mut entries: Vec<(&'static str, &'static Kernels)> =
        vec![("scalar", tables[0]), ("scalar (A/A)", tables[0])];
    entries.extend(tables[1..].iter().map(|&table| (version(table), table)));
    let report = dispatch::report();
    println!(
        "`powmod_batch`, {CHUNK} lanes a call, {LANES} lanes a timing, best of {ROUNDS} \
         rounds in alternation; {}, CPU features {:?}, level in use {}.\n",
        report.arch, report.detected, report.level
    );
    let mut header = String::from("| base, `n` from | ");
    let mut rule = String::from("| :--- | ");
    for (name, _) in &entries {
        header.push_str(&format!("{name} (ns/lane) | "));
        rule.push_str("---: | ");
    }
    header.push_str("A/A ratio |");
    rule.push_str("---: |");
    for (name, _) in &entries[2..] {
        header.push_str(&format!(" scalar / {name} |"));
        rule.push_str(" ---: |");
    }
    println!("{header}\n{rule}");
    let shapes: [(u64, u32); 8] = [
        (2, 20),
        (2, 30),
        (2, 40),
        (2, 48),
        (10, 20),
        (10, 30),
        (10, 40),
        (10, 47),
    ];
    let mut out = vec![0u64; LANES];
    for (base, log) in shapes {
        let (moduli, exps) = workload(1 << log, LANES);
        let mut want = vec![0u64; LANES];
        scalar::powmod_batch(&mut want, base, &exps, &moduli);
        let mut best = vec![f64::INFINITY; entries.len()];
        for round in 0..ROUNDS {
            let mut order: Vec<usize> = (0..entries.len()).collect();
            if round % 2 == 1 {
                order.reverse();
            }
            for i in order {
                let table = entries[i].1;
                out.fill(0);
                let start = Instant::now();
                for ((o, e), m) in out
                    .chunks_mut(CHUNK)
                    .zip(exps.chunks(CHUNK))
                    .zip(moduli.chunks(CHUNK))
                {
                    table.powmod_batch(o, base, e, m);
                }
                let ns = start.elapsed().as_nanos() as f64 / LANES as f64;
                best[i] = best[i].min(ns);
                assert!(
                    out == want,
                    "{} at base {base}, n from 2^{log}",
                    entries[i].0
                );
            }
        }
        let mut row = format!("| {base}, 2^{log} | ");
        for ns in &best {
            row.push_str(&format!("{ns:.1} | "));
        }
        row.push_str(&format!("{:.3} |", best[0] / best[1]));
        for ns in &best[2..] {
            row.push_str(&format!(" {:.3} |", best[0] / ns));
        }
        println!("{row}");
    }
}
