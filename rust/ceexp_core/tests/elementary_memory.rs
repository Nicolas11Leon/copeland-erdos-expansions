//! The elementary functions take memory for a few dozen values of the precision asked, more as its
//! square root grows, and keep only their constants (#442, #555).
//!
//! This test binary keeps the bytes in use, and their peak, with a global allocator that
//! hands every call to the system allocator unchanged, as `ball_memory.rs` does. Its
//! `unsafe impl` lives here, outside the library, because the library forbids `unsafe`
//! code; it is the only test in this binary, so that no other test allocates while it
//! measures.
//!
//! Below 1,024 limbs a series keeps the powers of one block of its terms, whose number grows as the
//! square root of the precision. From there on binary splitting takes most of each argument, its
//! products go by transforms and two threads share them: the peak is then that of the longest
//! products, which grows as the precision, and depends on how the threads meet. For `n` limbs of
//! precision, on arguments that take each path of the reductions, as a point and as an interval a
//! few units wide, and for the balls, the peak of the bytes in use during a call stays below
//! `32 + sqrt(n)` values of `n + 4` limbs, and below 160 from 1,024 limbs on, or 80 on one thread;
//! and the call leaves nothing in use. `ln 2` and `pi / 4` stay in use, at lengths each of twice the
//! limbs of the one before.
//!
//! `cargo test -p ceexp_core --release --test elementary_memory -- --nocapture` prints the
//! peaks.

use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicUsize, Ordering};

use ceexp_core::ball::Ball;
use ceexp_core::bigint::Int;
use ceexp_core::bin_interval::{BinInterval, iv_from_rational};
use ceexp_core::constants::exp_interval;
use ceexp_core::transcendentals::{
    atan_interval, ln_interval, pow_real_interval, sin_cos_interval, tan_interval,
};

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

/// The peak of the bytes in use while `f` runs, above those in use before it, and what it leaves.
fn peak_of<R>(f: impl FnOnce() -> R) -> (usize, usize) {
    let before = IN_USE.load(Ordering::Relaxed);
    PEAK.store(before, Ordering::Relaxed);
    drop(std::hint::black_box(f()));
    let after = IN_USE.load(Ordering::Relaxed);
    (PEAK.load(Ordering::Relaxed) - before, after - before)
}

/// A function of an interval and of its ball at `bits`, for its allocations alone.
type Call = fn(&BinInterval, &Ball, i64);

#[test]
fn elementary_functions_peak_below_a_few_dozen_values() {
    let functions: [(&str, Call); 10] = [
        ("exp", |x, _, p| drop(exp_interval(x, p).unwrap())),
        ("ln", |x, _, p| drop(ln_interval(x, p).unwrap())),
        ("atan", |x, _, p| drop(atan_interval(x, p).unwrap())),
        ("sin_cos", |x, _, p| drop(sin_cos_interval(x, p).unwrap())),
        ("tan", |x, _, p| drop(tan_interval(x, p).unwrap())),
        ("pow", |x, _, p| drop(pow_real_interval(x, x, p).unwrap())),
        ("Ball::exp", |_, x, p| drop(x.exp(p as u64).unwrap())),
        ("Ball::ln", |_, x, p| drop(x.ln(p as u64).unwrap())),
        ("Ball::atan", |_, x, p| drop(x.atan(p as u64).unwrap())),
        ("Ball::sin_cos", |_, x, p| {
            drop(x.sin_cos(p as u64).unwrap())
        }),
    ];
    // Past ln 2, past 1 and past pi / 2, tiny, and next to the zero of ln.
    let arguments: [(i64, i64); 6] = [(7, 11), (13, 4), (-13, 4), (1, 1000), (1, 4), (999, 1000)];
    println!("| Function | x | Bits | Peak (B) | Values |");
    println!("| :--- | :--- | ---: | ---: | ---: |");
    let (mut above, mut kept) = (Vec::new(), 0);
    for bits in [64i64, 256, 1_024, 4_096, 16_384, 65_536, 262_144] {
        let n = bits as usize / 64;
        // Fewer arguments at the longest ones, for the runs under emulation.
        let count = [arguments.len(), 2, 1][(n >= 1_024) as usize + (n >= 4_096) as usize];
        let most = if n < 1_024 { 32 + n.isqrt() } else { 160 };
        for &(num, den) in &arguments[..count] {
            for width in [0, 3] {
                let at = bits + 32;
                let lo = iv_from_rational(&Int::from(num), &Int::from(den), at).unwrap();
                let hi = lo.lo() + &Int::from(width);
                let x = BinInterval::new(lo.lo().clone(), hi, at).unwrap();
                let ball = Ball::from_bin_interval(&x).unwrap();
                for &(name, call) in &functions {
                    if num < 0 && (name.contains("ln") || name == "pow") {
                        continue;
                    }
                    // The first call may compute the constants.
                    kept += peak_of(|| call(&x, &ball, bits)).1;
                    let (peak, left) = peak_of(|| call(&x, &ball, bits));
                    let values = peak as f64 / (8 * n) as f64;
                    println!("| {name} | {num}/{den} + {width} | {bits} | {peak} | {values:.1} |");
                    if left != 0 || peak > most * 8 * (n + 4) {
                        above.push(format!(
                            "{name}({num}/{den}) at {bits}: {peak}, {left} left"
                        ));
                    }
                }
            }
        }
    }
    assert!(above.is_empty(), "{above:?}");
    // The two constants up to the length that holds 262,144 bits and their guard bits.
    println!("kept: {kept} B");
    assert!(kept <= 2 * 2 * 8 * 5_120, "{kept} B kept");
}
