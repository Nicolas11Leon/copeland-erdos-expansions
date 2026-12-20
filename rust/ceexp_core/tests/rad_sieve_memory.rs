//! The sieve of radicals by windows takes memory bounded by its windows, whatever the
//! span (#348).
//!
//! This test binary keeps the bytes in use, and their peak, with a global allocator that
//! hands every call to the system allocator unchanged. Its `unsafe impl` lives here,
//! outside the library, because the library forbids `unsafe` code; it is the only test in
//! this binary, so that no other test allocates while it measures.
//!
//! In 4.0.0 the sieve held a table of 8 bytes per number of the span: for a million values
//! 8 numbers apart, 64 MB, and 32 apart, 256 MB. Now each thread sieves one window at a
//! time, of at most 1 MiB, whatever the span; a batch in any order other than increasing
//! first groups its values by window, 12 bytes per value.

use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicUsize, Ordering};

use ceexp_core::operators::rad_batch;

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

/// The radicals of `ns` and the peak of the bytes in use while computing them, above
/// those in use before and besides the radicals themselves.
fn peak_besides_result(ns: &[u64]) -> (Vec<u64>, usize) {
    let before = IN_USE.load(Ordering::Relaxed);
    PEAK.store(before, Ordering::Relaxed);
    let radicals = rad_batch(ns).unwrap();
    let extra = (PEAK.load(Ordering::Relaxed) - before).saturating_sub(8 * radicals.len());
    (radicals, extra)
}

/// The threads of the pool, as `ceexp_core` builds it: `RAYON_NUM_THREADS`, or the
/// logical CPUs.
fn threads() -> usize {
    std::env::var("RAYON_NUM_THREADS")
        .ok()
        .and_then(|v| v.parse().ok())
        .filter(|&n: &usize| n > 0)
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |n| n.get()))
}

#[test]
fn a_sparse_batch_takes_memory_bounded_by_its_windows() {
    // Builds the thread pool, outside the measures.
    let warm: Vec<u64> = (1..=100_000).collect();
    assert_eq!(rad_batch(&warm).unwrap()[99_999], 10);
    // One window in progress per thread, of at most 1 MiB, and some room for the bounds of
    // the windows and the primes.
    let bound = (4 + threads()) << 20;
    // A million values 8 and 32 numbers apart, from 10^9 and from 10^12, in increasing
    // order. The radicals themselves are tested elsewhere; here only the first, that of
    // a power of 10.
    for lo in [1_000_000_000u64, 1_000_000_000_000] {
        let mut extras = Vec::new();
        for step in [8u64, 32] {
            let ns: Vec<u64> = (0..1_000_000).map(|i| lo + step * i).collect();
            let (radicals, extra) = peak_besides_result(&ns);
            assert_eq!(radicals.len(), ns.len());
            assert_eq!(radicals[0], 10);
            assert!(
                extra < bound,
                "{extra} bytes besides the radicals, from {lo} by {step}"
            );
            extras.push(extra);
        }
        // Four times the span, and no more memory than the bounds of four times as many
        // windows.
        assert!(
            extras[1] <= extras[0] + (1 << 20),
            "{extras:?} bytes besides the radicals, from {lo} by 8 and by 32"
        );
    }
    // The million values 32 numbers apart from 10^9, in decreasing order: grouping them by
    // window takes a value and its position in 32 bits, 12 bytes per value, and no more
    // whatever the span.
    let ns: Vec<u64> = (0..1_000_000u64)
        .rev()
        .map(|i| 1_000_000_000 + 32 * i)
        .collect();
    let (radicals, extra) = peak_besides_result(&ns);
    assert_eq!(radicals[999_999], 10);
    assert!(
        extra < bound + 12 * ns.len(),
        "{extra} bytes besides the radicals, from 10^9 by 32 in decreasing order"
    );
}
