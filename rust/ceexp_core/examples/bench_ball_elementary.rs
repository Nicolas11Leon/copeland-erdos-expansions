//! A5.2 alternated benchmark: the elementary functions of `Ball` against their `BinInterval`
//! twins at 4,096 to 65,536 bits (#442).
//!
//! Each row evaluates one function on `x = 7/11` (and `atan` also on `1/5`, which takes no
//! bisection), given at `bits + 32` bits, as a `BinInterval` and as the `Ball` of that interval, in rounds that alternate the two (reversing the order on
//! odd rounds) in one process, with an A/A control (`BinInterval` against `BinInterval`). It
//! reports the best, the median and the slowest (p95 of 7) round of each, the speed-up of the
//! best and of the medians, and checks that the two results overlap.
//!
//! `--memory FUNCTION BITS ball|interval` evaluates one function once and prints the resident
//! memory before the call (`VmRSS`) and its peak during the call (`VmHWM`, reset by writing 5 to
//! `/proc/self/clear_refs` just before it), in KiB: run each case in a fresh process (Linux).
//!
//! Run with:
//!   cargo run --release -p ceexp_core --example bench_ball_elementary
//!   cargo run --release -p ceexp_core --example bench_ball_elementary -- --memory ln 65536 ball

use std::hint::black_box;
use std::time::Instant;

use ceexp_core::ball::Ball;
use ceexp_core::bigint::Int;
use ceexp_core::bin_interval::{BinInterval, iv_from_rational};
use ceexp_core::constants::exp_interval;
use ceexp_core::transcendentals::{atan_interval, ln_interval, sin_cos_interval};

/// The times in ms of `rounds` alternated rounds of `fa` and `fb`, each sorted.
fn alternated<FA, FB>(rounds: usize, mut fa: FA, mut fb: FB) -> (Vec<f64>, Vec<f64>)
where
    FA: FnMut(),
    FB: FnMut(),
{
    let (mut a, mut b) = (Vec::with_capacity(rounds), Vec::with_capacity(rounds));
    let time = |f: &mut dyn FnMut(), out: &mut Vec<f64>| {
        let t0 = Instant::now();
        f();
        out.push(t0.elapsed().as_secs_f64() * 1e3);
    };
    for r in 0..rounds {
        if r % 2 == 0 {
            time(&mut fa, &mut a);
            time(&mut fb, &mut b);
        } else {
            time(&mut fb, &mut b);
            time(&mut fa, &mut a);
        }
    }
    a.sort_by(f64::total_cmp);
    b.sort_by(f64::total_cmp);
    (a, b)
}

/// Best, median and slowest of sorted times.
fn stats(t: &[f64]) -> (f64, f64, f64) {
    (t[0], t[t.len() / 2], t[t.len() - 1])
}

/// Whether a ball and an interval at `bits` bits overlap.
fn overlap(b: &Ball, iv: &BinInterval, bits: i64) -> bool {
    let bb = b.to_bin_interval(bits as u64).unwrap();
    bb.lo() <= iv.hi() && iv.lo() <= bb.hi()
}

type IntervalFn = fn(&BinInterval, i64) -> BinInterval;
type BallFn = fn(&Ball, u64) -> Ball;

const FUNCTIONS: [(&str, IntervalFn, BallFn); 4] = [
    (
        "exp",
        |x, b| exp_interval(x, b).unwrap(),
        |x, b| x.exp(b).unwrap(),
    ),
    (
        "ln",
        |x, b| ln_interval(x, b).unwrap(),
        |x, b| x.ln(b).unwrap(),
    ),
    (
        "atan",
        |x, b| atan_interval(x, b).unwrap(),
        |x, b| x.atan(b).unwrap(),
    ),
    (
        "sin of sin_cos",
        |x, b| sin_cos_interval(x, b).unwrap().0,
        |x, b| x.sin_cos(b).unwrap().0,
    ),
];

/// `x = num/den` at `bits + 32` bits, as an interval and as its ball.
fn argument(num: i64, den: i64, bits: i64) -> (BinInterval, Ball) {
    let x_iv = iv_from_rational(&Int::from(num), &Int::from(den), bits + 32).unwrap();
    let x_b = Ball::from_bin_interval(&x_iv).unwrap();
    (x_iv, x_b)
}

/// A field of `/proc/self/status`, in KiB.
fn status_kib(field: &str) -> u64 {
    let status = std::fs::read_to_string("/proc/self/status").unwrap();
    let line = status
        .lines()
        .find(|l| l.starts_with(field))
        .unwrap_or_else(|| panic!("no {field} in /proc/self/status"));
    line.split_whitespace().nth(1).unwrap().parse().unwrap()
}

/// The peak of one evaluation of `name` at `bits` bits, in a process that runs nothing else.
fn memory(name: &str, bits: i64, variant: &str) {
    let &(_, interval_fn, ball_fn) = FUNCTIONS
        .iter()
        .find(|f| f.0.starts_with(name))
        .unwrap_or_else(|| panic!("unknown function {name}"));
    let (x_iv, x_b) = argument(7, 11, bits);
    let before = status_kib("VmRSS:");
    std::fs::write("/proc/self/clear_refs", "5").unwrap();
    match variant {
        "ball" => {
            black_box(ball_fn(&x_b, bits as u64));
        }
        "interval" => {
            black_box(interval_fn(&x_iv, bits));
        }
        _ => panic!("the variant is ball or interval"),
    }
    let peak = status_kib("VmHWM:");
    println!(
        "{name} {bits} {variant} rss_before_kib={before} hwm_kib={peak} delta_kib={}",
        peak.saturating_sub(before)
    );
}

fn main() {
    // The integer engine runs on the thread pool of ceexp_core, as in the bindings.
    ceexp_core::threads::lend_to_engine();
    let args: Vec<String> = std::env::args().collect();
    if args.len() == 5 && args[1] == "--memory" {
        memory(&args[2], args[3].parse().unwrap(), &args[4]);
        return;
    }
    println!(
        "| Function | x | Bits | BinInterval best / median / p95 (ms) \
         | Ball best / median / p95 (ms) | Speed-up (best) | Speed-up (median) | A/A (best) |"
    );
    println!("| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |");
    let mut rows: Vec<(&str, IntervalFn, BallFn, i64, i64)> = FUNCTIONS
        .iter()
        .map(|&(name, i, b)| (name, i, b, 7, 11))
        .collect();
    rows.insert(3, (FUNCTIONS[2].0, FUNCTIONS[2].1, FUNCTIONS[2].2, 1, 5));
    for &(name, interval_fn, ball_fn, num, den) in &rows {
        for &bits in &[4_096i64, 16_384, 65_536] {
            let (x_iv, x_b) = argument(num, den, bits);
            let u = bits as u64;
            let rounds = 7;
            let (t_iv, t_b) = alternated(
                rounds,
                || {
                    black_box(interval_fn(&x_iv, bits));
                },
                || {
                    black_box(ball_fn(&x_b, u));
                },
            );
            let (t_a, t_a2) = alternated(
                rounds,
                || {
                    black_box(interval_fn(&x_iv, bits));
                },
                || {
                    black_box(interval_fn(&x_iv, bits));
                },
            );
            assert!(overlap(&ball_fn(&x_b, u), &interval_fn(&x_iv, bits), bits));
            let (iv_best, iv_med, iv_p95) = stats(&t_iv);
            let (b_best, b_med, b_p95) = stats(&t_b);
            println!(
                "| {name} | {num}/{den} | {bits} | {iv_best:.3} / {iv_med:.3} / {iv_p95:.3} \
                 | {b_best:.3} / {b_med:.3} / {b_p95:.3} | {:.2}× | {:.2}× | {:.3} |",
                iv_best / b_best,
                iv_med / b_med,
                t_a2[0] / t_a[0]
            );
        }
    }
}
