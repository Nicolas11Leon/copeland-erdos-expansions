//! Sequences of balls take half the memory of sequences of intervals (#359, part 2).
//!
//! This test binary keeps the bytes in use, and their peak, with a global allocator that
//! hands every call to the system allocator unchanged, as `rad_sieve_memory.rs` does. Its
//! `unsafe impl` lives here, outside the library, because the library forbids `unsafe`
//! code; it is the only test in this binary, so that no other test allocates while it
//! measures.
//!
//! A [`Ball`] keeps one midpoint of `prec` bits and a radius of 16 bytes in place, where a
//! [`BinInterval`] keeps two endpoints of `bits` bits. Each sequence below runs the same
//! operations on both, from enclosures of pi and e at 10^4, 10^5 and 10^6 bits:
//!
//! - a **table** keeps its `K` values: `x, x^2, ..., x^K` by products, or
//!   `x, x/y, ..., x/y^(K-1)` by quotients;
//! - a **chain** keeps only its last value: `x^K`, or `x/y^(K-1)`.
//!
//! The kept bytes of a sequence are half. Its peak adds the scratch of one operation, which
//! both representations share (at 10^6 bits, 2.2 to 2.6 MiB for the transforms of a product
//! or the steps of a quotient), so the peak of a table approaches half as `K` grows. A
//! chain keeps one value, so its peak is mostly that scratch, and `Ball` saves less. The
//! counts do not depend on the threads of the pool.
//!
//! It also counts the blocks that one product or quotient allocates, and the memory that the
//! first operations of each size leave in use once their results are dropped (#444, C04 of the
//! audit of 4.1.0): none, as the transforms keep no table, and a second call adds nothing.
//!
//! `cargo test -p ceexp_core --release --test ball_memory -- --nocapture` prints the
//! table of `benchmarks/results/ball_vs_bin_interval_x86_64.md`, and those of the blocks and
//! of the retained memory in `benchmarks/results/threads_buffers_cutoffs_x86_64.md`.

use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicUsize, Ordering};

use ceexp_core::KernelError;
use ceexp_core::ball::Ball;
use ceexp_core::bin_interval::{BinInterval, iv_div, iv_mul};
use ceexp_core::constants::{e_interval, pi_interval};

/// The bytes in use, and the most in use since the last reset.
static IN_USE: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);
/// The calls that allocated or grew a block, and the bytes they asked for (#444).
static ALLOCATIONS: AtomicUsize = AtomicUsize::new(0);
static ALLOCATED: AtomicUsize = AtomicUsize::new(0);

fn grew(bytes: usize) {
    let now = IN_USE.fetch_add(bytes, Ordering::Relaxed) + bytes;
    PEAK.fetch_max(now, Ordering::Relaxed);
    ALLOCATIONS.fetch_add(1, Ordering::Relaxed);
    ALLOCATED.fetch_add(bytes, Ordering::Relaxed);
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

/// What a sequence took: the peak of the bytes in use while it ran, and the bytes that
/// its result keeps, both above those in use before; and the blocks it allocated or grew,
/// with their bytes (#444).
#[derive(Clone, Copy, Debug)]
struct Taken {
    peak: usize,
    kept: usize,
    allocations: usize,
    allocated: usize,
}

/// The result of `f()` and what it took.
fn measured<R>(f: impl FnOnce() -> R) -> (R, Taken) {
    let before = IN_USE.load(Ordering::Relaxed);
    let (calls, bytes) = (
        ALLOCATIONS.load(Ordering::Relaxed),
        ALLOCATED.load(Ordering::Relaxed),
    );
    PEAK.store(before, Ordering::Relaxed);
    let value = f();
    let peak = PEAK.load(Ordering::Relaxed) - before;
    let kept = IN_USE.load(Ordering::Relaxed).saturating_sub(before);
    let allocations = ALLOCATIONS.load(Ordering::Relaxed) - calls;
    let allocated = ALLOCATED.load(Ordering::Relaxed) - bytes;
    (
        value,
        Taken {
            peak,
            kept,
            allocations,
            allocated,
        },
    )
}

/// The operations that a sequence repeats, on intervals and on balls.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Op {
    Mul,
    Div,
}

/// The values of a table of `k` intervals (all of them) or of a chain (the last one).
fn intervals(
    op: Op,
    x: &BinInterval,
    y: &BinInterval,
    bits: i64,
    k: usize,
    table: bool,
) -> Result<Vec<BinInterval>, KernelError> {
    let mut values = Vec::with_capacity(if table { k } else { 1 });
    values.push(x.clone());
    for _ in 1..k {
        let last = values.last().expect("a sequence has a first value");
        let next = match op {
            Op::Mul => iv_mul(last, x, bits)?,
            Op::Div => iv_div(last, y, bits)?,
        };
        if !table {
            values.clear();
        }
        values.push(next);
    }
    Ok(values)
}

/// [`intervals`] on balls.
fn balls(
    op: Op,
    x: &Ball,
    y: &Ball,
    prec: u64,
    k: usize,
    table: bool,
) -> Result<Vec<Ball>, KernelError> {
    let mut values = Vec::with_capacity(if table { k } else { 1 });
    values.push(x.clone());
    for _ in 1..k {
        let last = values.last().expect("a sequence has a first value");
        let next = match op {
            Op::Mul => last.mul(x, prec)?,
            Op::Div => last.div(y, prec)?,
        };
        if !table {
            values.clear();
        }
        values.push(next);
    }
    Ok(values)
}

/// One measured sequence.
struct Row {
    op: Op,
    bits: i64,
    k: usize,
    table: bool,
    interval: Taken,
    ball: Taken,
}

impl Row {
    fn peak_ratio(&self) -> f64 {
        self.ball.peak as f64 / self.interval.peak as f64
    }

    fn kept_ratio(&self) -> f64 {
        self.ball.kept as f64 / self.interval.kept as f64
    }
}

fn measure(op: Op, bits: i64, k: usize, table: bool) -> Row {
    let x = pi_interval(bits).unwrap();
    let y = e_interval(bits).unwrap();
    let xb = Ball::from_bin_interval(&x).unwrap();
    let yb = Ball::from_bin_interval(&y).unwrap();
    let prec = bits as u64;
    let (iv, interval) = measured(|| intervals(op, &x, &y, bits, k, table).unwrap());
    let (b, ball) = measured(|| balls(op, &xb, &yb, prec, k, table).unwrap());
    // The two sequences compute the same numbers: the last ball meets the last interval.
    let last_iv = iv.last().unwrap();
    let last_b = b.last().unwrap().to_bin_interval(prec).unwrap();
    assert!(
        last_b.lo() <= last_iv.hi() && last_iv.lo() <= last_b.hi(),
        "the last {op:?} ball and interval are disjoint at {bits} bits"
    );
    assert_eq!(iv.len(), if table { k } else { 1 });
    assert_eq!(b.len(), iv.len());
    Row {
        op,
        bits,
        k,
        table,
        interval,
        ball,
    }
}

fn mib(bytes: usize) -> f64 {
    bytes as f64 / f64::from(1u32 << 20)
}

#[test]
fn ball_sequences_take_half_the_memory_of_interval_sequences() {
    // Builds the thread pool and runs a product and a quotient of every size once, outside
    // the measures: the pool, the tables of the transforms and the kernels' choices
    // allocate at their first use. What stays in use once their results are dropped is
    // the memory that a large input leaves retained (#444); a second time retains nothing.
    let mut retained = Vec::new();
    for bits in [10_000i64, 100_000, 1_000_000] {
        let before = IN_USE.load(Ordering::Relaxed);
        measure(Op::Mul, bits, 2, true);
        measure(Op::Div, bits, 2, true);
        let first = IN_USE.load(Ordering::Relaxed).saturating_sub(before);
        let again = IN_USE.load(Ordering::Relaxed);
        measure(Op::Mul, bits, 2, true);
        measure(Op::Div, bits, 2, true);
        let second = IN_USE.load(Ordering::Relaxed).saturating_sub(again);
        retained.push((bits, first, second));
    }

    let mut rows = Vec::new();
    for bits in [10_000i64, 100_000, 1_000_000] {
        for op in [Op::Mul, Op::Div] {
            for (k, table) in [(8, true), (64, true), (64, false)] {
                rows.push(measure(op, bits, k, table));
            }
        }
    }

    println!(
        "| Sequence | Bits | `BinInterval` peak / kept (MiB) | `Ball` peak / kept (MiB) | Peak | Kept |"
    );
    println!("| :--- | ---: | ---: | ---: | ---: | ---: |");
    for r in &rows {
        let what = match (r.op, r.table) {
            (Op::Mul, true) => format!("table of {} products", r.k),
            (Op::Div, true) => format!("table of {} quotients", r.k),
            (Op::Mul, false) => format!("chain of {} products", r.k),
            (Op::Div, false) => format!("chain of {} quotients", r.k),
        };
        println!(
            "| {what} | {} | {:.3} / {:.3} | {:.3} / {:.3} | {:+.1} % | {:+.1} % |",
            r.bits,
            mib(r.interval.peak),
            mib(r.interval.kept),
            mib(r.ball.peak),
            mib(r.ball.kept),
            100.0 * (r.peak_ratio() - 1.0),
            100.0 * (r.kept_ratio() - 1.0),
        );
    }

    // The blocks of one operation (a chain of 64 makes 63 of them), and what the first
    // calls of each size left retained (#444).
    println!();
    println!(
        "| Operation | Bits | `BinInterval` blocks / KiB per operation | `Ball` blocks / KiB per operation |"
    );
    println!("| :--- | ---: | ---: | ---: |");
    for r in rows.iter().filter(|r| !r.table) {
        let ops = (r.k - 1) as f64;
        println!(
            "| {} | {} | {:.1} / {:.1} | {:.1} / {:.1} |",
            if r.op == Op::Mul {
                "product"
            } else {
                "quotient"
            },
            r.bits,
            r.interval.allocations as f64 / ops,
            r.interval.allocated as f64 / ops / 1024.0,
            r.ball.allocations as f64 / ops,
            r.ball.allocated as f64 / ops / 1024.0,
        );
    }
    println!();
    println!(
        "| Bits | Retained after the first product and quotient (KiB) | After the second (KiB) |"
    );
    println!("| ---: | ---: | ---: |");
    for (bits, first, second) in &retained {
        println!(
            "| {bits} | {:.1} | {:.1} |",
            *first as f64 / 1024.0,
            *second as f64 / 1024.0
        );
    }
    for (bits, first, second) in &retained {
        // The transforms keep tables for the sizes they met, at most a few MiB; nothing else
        // stays, and a size met again adds nothing.
        assert!(*first <= 8 << 20, "{bits} bits: {first} bytes retained");
        assert_eq!(
            *second, 0,
            "{bits} bits: a second call retained {second} bytes"
        );
    }

    for r in &rows {
        let at = format!(
            "{:?}, {} bits, k = {}, table = {}",
            r.op, r.bits, r.k, r.table
        );
        // What a sequence keeps: one midpoint per value against two endpoints, besides a
        // few bytes of the vector (49.0 % to 50.0 % less on this machine).
        assert!(
            r.kept_ratio() <= 0.52,
            "{at}: kept {:?} / {:?}",
            r.ball,
            r.interval
        );
        // The scratch above what it keeps is never larger on balls: one product or quotient
        // where an interval of constant sign takes one per endpoint.
        assert!(
            r.ball.peak - r.ball.kept <= r.interval.peak - r.interval.kept,
            "{at}: scratch {:?} / {:?}",
            r.ball,
            r.interval
        );
        // So a table of 64 values peaks near half (43.7 % to 48.5 % less on this machine).
        if r.table && r.k == 64 {
            assert!(
                r.peak_ratio() <= 0.6,
                "{at}: peak {:?} / {:?}",
                r.ball,
                r.interval
            );
        }
    }
}
