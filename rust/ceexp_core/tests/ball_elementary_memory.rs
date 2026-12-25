//! The elementary functions of balls take no more memory than their interval twins (#442).
//!
//! This test binary keeps the bytes in use, and their peak, with a global allocator that
//! hands every call to the system allocator unchanged, as `ball_memory.rs` does. Its
//! `unsafe impl` lives here, outside the library, because the library forbids `unsafe`
//! code; it is the only test in this binary, so that no other test allocates while it
//! measures.
//!
//! `Ball::exp`, `Ball::ln`, `Ball::atan` and `Ball::sin_cos` evaluate their midpoint as one
//! point by rectangular splitting, which keeps the first powers of the reduced argument, at
//! most 8 of them (2 for `atan` of an argument of 1/4 or less), each of the working precision.
//! Their `BinInterval` twins keep two endpoints through Horner's scheme. For each function, on
//! arguments that take each path of the range reductions, at 4,096 and 16,384 bits (and at
//! 65,536 bits on two of them), the peak of the bytes in use while the ball is evaluated is at
//! most that of its twin. With the `sqrt(n)` powers of plain rectangular splitting, `atan` took
//! up to 4.3 times the peak of its twin, and `sin_cos` up to 2.0 times.
//!
//! `cargo test -p ceexp_core --release --test ball_elementary_memory -- --nocapture` prints the
//! peaks.

use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicUsize, Ordering};

use ceexp_core::ball::Ball;
use ceexp_core::bigint::Int;
use ceexp_core::bin_interval::{BinInterval, iv_from_rational};
use ceexp_core::constants::exp_interval;
use ceexp_core::transcendentals::{atan_interval, ln_interval, sin_cos_interval};

/// The bytes in use, and the most in use since the last reset.
static IN_USE: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);

fn grew(bytes: usize) {
    let now = IN_USE.fetch_add(bytes, Ordering::Relaxed) + bytes;
    PEAK.fetch_max(now, Ordering::Relaxed);
}

/// The system allocator, keeping the bytes in use.
struct Measuring;

// SAFETY: every method passes its arguments unchanged to `System`, which meets the
// contract of `GlobalAlloc`. Keeping the bytes touches only two atomics, which allocate
// nothing.
unsafe impl GlobalAlloc for Measuring {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        // SAFETY: the caller's contract is that of `System.alloc`.
        let ptr = unsafe { System.alloc(layout) };
        if !ptr.is_null() {
            grew(layout.size());
        }
        ptr
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        // SAFETY: as in `alloc`.
        let ptr = unsafe { System.alloc_zeroed(layout) };
        if !ptr.is_null() {
            grew(layout.size());
        }
        ptr
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        // SAFETY: `ptr` and `layout` come from this allocator, that is from `System`.
        let moved = unsafe { System.realloc(ptr, layout, new_size) };
        if !moved.is_null() {
            if new_size >= layout.size() {
                grew(new_size - layout.size());
            } else {
                IN_USE.fetch_sub(layout.size() - new_size, Ordering::Relaxed);
            }
        }
        moved
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        // SAFETY: as in `realloc`.
        unsafe { System.dealloc(ptr, layout) };
        IN_USE.fetch_sub(layout.size(), Ordering::Relaxed);
    }
}

#[global_allocator]
static ALLOCATOR: Measuring = Measuring;

/// The peak of the bytes in use while `f` runs, above those in use before it.
fn peak_of<R>(f: impl FnOnce() -> R) -> usize {
    let before = IN_USE.load(Ordering::Relaxed);
    PEAK.store(before, Ordering::Relaxed);
    drop(std::hint::black_box(f()));
    PEAK.load(Ordering::Relaxed) - before
}

type IntervalFn = fn(&BinInterval, i64) -> BinInterval;
type BallFn = fn(&Ball, u64) -> Ball;

#[test]
fn ball_elementary_functions_peak_at_most_as_their_twins() {
    let functions: [(&str, IntervalFn, BallFn); 4] = [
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
            "sin_cos",
            |x, b| sin_cos_interval(x, b).unwrap().0,
            |x, b| x.sin_cos(b).unwrap().0,
        ),
    ];
    // 7/11; 13/4 and -13/4, past ln 2, past 1 (the bisections of atan) and past pi/2; 1/1000,
    // tiny; 1/5, 1/4 and 13/50 on both sides of the first bisection of atan; 999/1000, near the
    // zero of ln.
    let arguments: [(i64, i64); 8] = [
        (7, 11),
        (13, 4),
        (-13, 4),
        (1, 1000),
        (1, 5),
        (1, 4),
        (13, 50),
        (999, 1000),
    ];
    let mut cases: Vec<(i64, i64, i64)> = Vec::new();
    for bits in [4_096i64, 16_384] {
        for &(num, den) in &arguments {
            cases.push((num, den, bits));
        }
    }
    cases.push((7, 11, 65_536));
    cases.push((1, 5, 65_536));
    println!("| Function | x | Bits | BinInterval peak (B) | Ball peak (B) | Ratio |");
    println!("| :--- | :--- | ---: | ---: | ---: | ---: |");
    let mut higher = Vec::new();
    for &(name, interval_fn, ball_fn) in &functions {
        for &(num, den, bits) in &cases {
            if name == "ln" && num < 0 {
                continue;
            }
            let x_iv = iv_from_rational(&Int::from(num), &Int::from(den), bits + 32).unwrap();
            let x_b = Ball::from_bin_interval(&x_iv).unwrap();
            let twin = peak_of(|| interval_fn(&x_iv, bits));
            let ball = peak_of(|| ball_fn(&x_b, bits as u64));
            println!(
                "| {name} | {num}/{den} | {bits} | {twin} | {ball} | {:.2} |",
                ball as f64 / twin as f64
            );
            if ball > twin {
                higher.push(format!("{name}({num}/{den}) at {bits}: {ball} > {twin}"));
            }
        }
    }
    assert!(higher.is_empty(), "peaks above the twins: {higher:?}");
}
