//! Alternated benchmark of the decimal digits of the Copeland–Erdős constant (#432).
//!
//! Compares `digits::copeland_erdos_ascii`, which writes the primes of 5 to 8 digits through
//! a cache of their four leading digits, with the digit writer of 4.1.0, copied here: one
//! division loop per prime and a copy of variable length. Both run on the same sieve. A third
//! column counts the digits of the primes without writing them, the time of the sieve and the
//! loop alone. The prefixes run from 10^4 to 2·10^7 digits. Each round runs the columns in an
//! order that rotates and reverses. The table gives the best time per call over the rounds
//! and the ratio to 4.1.0, whose column runs twice, the second time as an A/A control.
//!
//! Run with:
//!   cargo run --release -p ceexp_core --example bench_prime_digits [rounds]

use std::hint::black_box;
use std::time::Instant;

use ceexp_core::digits::copeland_erdos_ascii;
use ceexp_core::sieve::{DEFAULT_SEGMENT, Primes};

/// Two-digit lookup table of 4.1.0 (`00`..`99`).
const PAIRS: &[u8; 200] = b"\
0001020304050607080910111213141516171819\
2021222324252627282930313233343536373839\
4041424344454647484950515253545556575859\
6061626364656667686970717273747576777879\
8081828384858687888990919293949596979899";

/// Segment size of `copeland_erdos_ascii` for `n_digits` digits.
fn segment_for(n_digits: usize) -> usize {
    n_digits.saturating_mul(2).clamp(64, DEFAULT_SEGMENT)
}

/// The digit writer of 4.1.0, `push_decimal_ascii`.
#[inline(always)]
fn push_decimal_ascii_4_1_0(out: &mut Vec<u8>, mut n: u64) {
    let mut buf = [0u8; 20];
    let mut start = buf.len();
    while n >= 100 {
        let idx = ((n % 100) as usize) * 2;
        n /= 100;
        start -= 2;
        buf[start] = PAIRS[idx];
        buf[start + 1] = PAIRS[idx + 1];
    }
    if n >= 10 {
        let idx = (n as usize) * 2;
        start -= 2;
        buf[start] = PAIRS[idx];
        buf[start + 1] = PAIRS[idx + 1];
    } else {
        start -= 1;
        buf[start] = b'0' + n as u8;
    }
    out.extend_from_slice(&buf[start..]);
}

/// `copeland_erdos_ascii` of 4.1.0.
fn copeland_erdos_ascii_4_1_0(n_digits: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(n_digits + 64);
    for p in Primes::with_segment(segment_for(n_digits)) {
        push_decimal_ascii_4_1_0(&mut out, p);
        if out.len() >= n_digits {
            out.truncate(n_digits);
            return out;
        }
    }
    unreachable!("the primes do not run out")
}

/// This crate.
fn copeland_erdos_ascii_now(n_digits: usize) -> Vec<u8> {
    copeland_erdos_ascii(n_digits).expect("digits")
}

/// The same primes, counted digit by digit without writing them.
fn sieve_only(n_digits: usize) -> Vec<u8> {
    let mut len = 0usize;
    for p in Primes::with_segment(segment_for(n_digits)) {
        len += p.ilog10() as usize + 1;
        if len >= n_digits {
            return len.to_le_bytes().to_vec();
        }
    }
    unreachable!("the primes do not run out")
}

type Column = fn(usize) -> Vec<u8>;

/// 4.1.0 twice, then this crate and the sieve alone.
const COLUMNS: [Column; 4] = [
    copeland_erdos_ascii_4_1_0,
    copeland_erdos_ascii_4_1_0,
    copeland_erdos_ascii_now,
    sieve_only,
];

/// Seconds per call, over a batch of `reps` calls.
fn time(column: Column, n_digits: usize, reps: usize) -> f64 {
    let start = Instant::now();
    for _ in 0..reps {
        black_box(column(black_box(n_digits)));
    }
    start.elapsed().as_secs_f64() / reps as f64
}

fn main() {
    let rounds: usize = std::env::args()
        .nth(1)
        .map_or(11, |arg| arg.parse().expect("rounds"));
    let lengths = [
        10_000usize,
        100_000,
        1_000_000,
        2_000_000,
        10_000_000,
        20_000_000,
    ];
    println!("| digits | 4.1.0 | A/A | this crate | sieve only |");
    println!("| ---: | ---: | ---: | ---: | ---: |");
    for n_digits in lengths {
        assert_eq!(
            copeland_erdos_ascii_now(n_digits),
            copeland_erdos_ascii_4_1_0(n_digits),
            "{n_digits} digits"
        );
        // Batches of at least 20 ms, as measured on 4.1.0.
        let once = time(COLUMNS[0], n_digits, 1);
        let reps = ((0.02 / once) as usize).clamp(1, 10_000);
        let mut best = [f64::INFINITY; COLUMNS.len()];
        for round in 0..rounds {
            let mut order: Vec<usize> = (0..COLUMNS.len()).collect();
            order.rotate_left(round % COLUMNS.len());
            if round % 2 == 1 {
                order.reverse();
            }
            for column in order {
                best[column] = best[column].min(time(COLUMNS[column], n_digits, reps));
            }
        }
        let cells: Vec<String> = (1..COLUMNS.len())
            .map(|column| format!("{:.3}", best[column] / best[0]))
            .collect();
        println!(
            "| {} | {:.3} ms | {} |",
            group_thousands(n_digits),
            best[0] * 1e3,
            cells.join(" | ")
        );
    }
}

/// `n` with commas between groups of three digits.
fn group_thousands(n: usize) -> String {
    let text = n.to_string();
    let mut out = String::new();
    for (i, c) in text.chars().enumerate() {
        if i > 0 && (text.len() - i) % 3 == 0 {
            out.push(',');
        }
        out.push(c);
    }
    out
}
