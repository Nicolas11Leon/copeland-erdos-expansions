//! A5.2 alternated benchmark: `Ball` vs `BinInterval` for mul/sqr/div at 10^4..10^6 bits (B4.1, #359).
//!
//! Runs 7 alternated rounds (reversing order on odd rounds) in a single process with an A/A
//! control column (`BinInterval` vs `BinInterval`), reporting best-of-7 timings.
//!
//! Run with:
//!   cargo run --release -p ceexp_core --example bench_ball_vs_bin_interval

use std::hint::black_box;
use std::time::Instant;

use ceexp_core::ball::Ball;
use ceexp_core::bin_interval::{iv_div, iv_mul};
use ceexp_core::constants::{e_interval, pi_interval};

fn best_alternated<FA, FB>(rounds: usize, mut fa: FA, mut fb: FB) -> (f64, f64)
where
    FA: FnMut(),
    FB: FnMut(),
{
    let mut best_a = f64::INFINITY;
    let mut best_b = f64::INFINITY;
    for r in 0..rounds {
        if r % 2 == 0 {
            let t0 = Instant::now();
            fa();
            best_a = best_a.min(t0.elapsed().as_secs_f64() * 1e3);
            let t1 = Instant::now();
            fb();
            best_b = best_b.min(t1.elapsed().as_secs_f64() * 1e3);
        } else {
            let t1 = Instant::now();
            fb();
            best_b = best_b.min(t1.elapsed().as_secs_f64() * 1e3);
            let t0 = Instant::now();
            fa();
            best_a = best_a.min(t0.elapsed().as_secs_f64() * 1e3);
        }
    }
    (best_a, best_b)
}

fn main() {
    // The integer engine runs on the thread pool of ceexp_core, as in the bindings.
    ceexp_core::threads::lend_to_engine();
    println!("| Operation | Bits | BinInterval (ms) | Ball (ms) | Speedup | A/A control |");
    println!("| :--- | ---: | ---: | ---: | ---: | ---: |");
    for &bits in &[10_000i64, 100_000, 1_000_000] {
        let p_iv = pi_interval(bits).unwrap();
        let e_iv = e_interval(bits).unwrap();
        let p_b = Ball::from_bin_interval(&p_iv).unwrap();
        let e_b = Ball::from_bin_interval(&e_iv).unwrap();
        let u_bits = bits as u64;
        let rounds = if bits >= 1_000_000 { 5 } else { 7 };

        let (t_iv, t_b) = best_alternated(
            rounds,
            || {
                black_box(iv_mul(&p_iv, &e_iv, bits).unwrap());
            },
            || {
                black_box(p_b.mul(&e_b, u_bits).unwrap());
            },
        );
        let (c1, c2) = best_alternated(
            rounds,
            || {
                black_box(iv_mul(&p_iv, &e_iv, bits).unwrap());
            },
            || {
                black_box(iv_mul(&p_iv, &e_iv, bits).unwrap());
            },
        );
        println!(
            "| `mul` | {bits:>9} | {t_iv:>16.3} | {t_b:>9.3} | {:>6.2}x | {:>10.3}x |",
            t_iv / t_b,
            c1 / c2
        );

        let (t_iv, t_b) = best_alternated(
            rounds,
            || {
                black_box(iv_div(&p_iv, &e_iv, bits).unwrap());
            },
            || {
                black_box(p_b.div(&e_b, u_bits).unwrap());
            },
        );
        let (c1, c2) = best_alternated(
            rounds,
            || {
                black_box(iv_div(&p_iv, &e_iv, bits).unwrap());
            },
            || {
                black_box(iv_div(&p_iv, &e_iv, bits).unwrap());
            },
        );
        println!(
            "| `div` | {bits:>9} | {t_iv:>16.3} | {t_b:>9.3} | {:>6.2}x | {:>10.3}x |",
            t_iv / t_b,
            c1 / c2
        );
    }
}
