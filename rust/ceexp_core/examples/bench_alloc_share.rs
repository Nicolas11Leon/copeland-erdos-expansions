//! The share of allocation in a product and a quotient of balls (#444, C04 of the audit of
//! 4.1.0): the time of one operation against the time of allocating and freeing as many
//! blocks of the same bytes as it allocates (`tests/ball_memory.rs` counts them: 5 blocks for a
//! product, 7 for a quotient). Reusing the scratch of a call could save at most that share,
//! less the block of the result, which every operation must allocate.
//!
//! `cargo run -p ceexp_core --release --example bench_alloc_share`
use ceexp_core::ball::Ball;
use ceexp_core::constants::{e_interval, pi_interval};
use std::hint::black_box;
use std::time::Instant;

/// The best time per call of `f` over 7 batches of `reps` calls.
fn best<F: FnMut()>(reps: usize, mut f: F) -> f64 {
    let mut best = f64::INFINITY;
    for _ in 0..7 {
        let started = Instant::now();
        for _ in 0..reps {
            f();
        }
        best = best.min(started.elapsed().as_secs_f64() / reps as f64);
    }
    best
}

/// The best time to allocate `blocks` blocks of `kib` KiB in all, zeroed, and free them.
fn blocks(reps: usize, blocks: usize, kib: f64) -> f64 {
    let each = ((kib * 1024.0) as usize / blocks / 8).max(1);
    best(reps, || {
        let v: Vec<Vec<u64>> = (0..blocks).map(|_| vec![0u64; each]).collect();
        black_box(&v);
    })
}

fn main() {
    println!("| Bits | Product | Its 5 blocks | Share | Quotient | Its 7 blocks | Share |");
    println!("| ---: | ---: | ---: | ---: | ---: | ---: | ---: |");
    // The bytes per operation measured by `tests/ball_memory.rs` on balls.
    for (bits, reps, kib_mul, kib_div) in [
        (10_000i64, 2_000usize, 9.9f64, 14.4f64),
        (100_000, 200, 109.0, 157.5),
        (1_000_000, 10, 2904.1, 2496.8),
    ] {
        let x = Ball::from_bin_interval(&pi_interval(bits).unwrap()).unwrap();
        let y = Ball::from_bin_interval(&e_interval(bits).unwrap()).unwrap();
        let prec = bits as u64;
        let t_mul = best(reps, || {
            black_box(x.mul(&y, prec).unwrap());
        });
        let t_div = best(reps, || {
            black_box(x.div(&y, prec).unwrap());
        });
        let (a_mul, a_div) = (blocks(reps, 5, kib_mul), blocks(reps, 7, kib_div));
        println!(
            "| {bits} | {:.1} µs | {:.2} µs | {:.1} % | {:.1} µs | {:.2} µs | {:.1} % |",
            t_mul * 1e6,
            a_mul * 1e6,
            100.0 * a_mul / t_mul,
            t_div * 1e6,
            a_div * 1e6,
            100.0 * a_div / t_div
        );
    }
}
