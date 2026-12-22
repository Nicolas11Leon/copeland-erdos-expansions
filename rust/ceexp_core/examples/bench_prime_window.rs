//! A5.2 alternated benchmark of the first segment of the prime stream (#430).
//!
//! Compares first segments of 64, 256, 1,024 and 65,536 odd candidates, each doubling up
//! to `DEFAULT_SEGMENT`, with the fixed segments of 4.1.0, `DEFAULT_SEGMENT` from the
//! start. The calls take the first 1, 10, 100 and 10,000 primes, and every prime below
//! 10^7 and below 10^8. Each round runs the columns in an order that rotates and reverses.
//! The table gives the best time per call over the rounds and the ratio to 4.1.0. The
//! 4.1.0 column runs twice, the second time as an A/A control.
//!
//! Run with:
//!   cargo run --release -p ceexp_core --example bench_prime_window [rounds]

use std::hint::black_box;
use std::time::Instant;

use ceexp_core::sieve::{DEFAULT_SEGMENT, Primes};

/// First segments, in odd candidates: 4.1.0 twice, then the candidates of #430.
const FIRSTS: [usize; 6] = [DEFAULT_SEGMENT, DEFAULT_SEGMENT, 64, 256, 1_024, 65_536];

#[derive(Clone, Copy)]
enum Work {
    Take(usize),
    Below(u64),
}

impl Work {
    fn label(self) -> String {
        match self {
            Work::Take(n) => format!("first {n}"),
            Work::Below(limit) => format!("below 10^{}", limit.ilog10()),
        }
    }
}

/// The sum of the primes of one call, so that the work cannot be skipped.
fn call(first: usize, work: Work) -> u64 {
    let primes = Primes::with_segments(first, DEFAULT_SEGMENT);
    match work {
        Work::Take(n) => primes.take(n).fold(0, u64::wrapping_add),
        Work::Below(limit) => primes.take_while(|&p| p < limit).fold(0, u64::wrapping_add),
    }
}

/// Seconds per call, over a batch of `reps` calls.
fn time(first: usize, work: Work, reps: usize, sum: u64) -> f64 {
    let start = Instant::now();
    for _ in 0..reps {
        assert_eq!(black_box(call(black_box(first), work)), sum);
    }
    start.elapsed().as_secs_f64() / reps as f64
}

fn main() {
    let rounds: usize = std::env::args()
        .nth(1)
        .map_or(11, |arg| arg.parse().expect("rounds"));
    let works = [
        Work::Take(1),
        Work::Take(10),
        Work::Take(100),
        Work::Take(10_000),
        Work::Below(10_000_000),
        Work::Below(100_000_000),
    ];
    println!("| call | 491,520 (4.1.0) | A/A | 64 | 256 | 1,024 | 65,536 |");
    println!("| :--- | ---: | ---: | ---: | ---: | ---: | ---: |");
    for work in works {
        let sum = call(DEFAULT_SEGMENT, work);
        // Batches of at least 20 ms for the short calls, as measured on the slowest column.
        let once = time(DEFAULT_SEGMENT, work, 1, sum);
        let reps = ((0.02 / once) as usize).clamp(1, 100_000);
        let mut best = [f64::INFINITY; FIRSTS.len()];
        for round in 0..rounds {
            let mut order: Vec<usize> = (0..FIRSTS.len()).collect();
            order.rotate_left(round % FIRSTS.len());
            if round % 2 == 1 {
                order.reverse();
            }
            for column in order {
                best[column] = best[column].min(time(FIRSTS[column], work, reps, sum));
            }
        }
        let cells: Vec<String> = (1..FIRSTS.len())
            .map(|column| format!("{:.3}", best[column] / best[0]))
            .collect();
        println!(
            "| {} | {} | {} |",
            work.label(),
            format_seconds(best[0]),
            cells.join(" | ")
        );
    }
}

fn format_seconds(seconds: f64) -> String {
    if seconds < 1e-3 {
        format!("{:.2} µs", seconds * 1e6)
    } else {
        format!("{:.3} ms", seconds * 1e3)
    }
}
