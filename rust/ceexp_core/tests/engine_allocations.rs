//! The integer engine of #296 allocates nothing while its numbers stay below `2^128`.
//!
//! This test binary counts the allocations of each thread with a global allocator that
//! hands every call to the system allocator unchanged. Its `unsafe impl` is the only
//! `unsafe` code among the tests of `ceexp_core`. It lives here, outside the library,
//! because the library forbids `unsafe` code.
//!
//! Every operation of the engine on operands below `2^128` must make no allocation when
//! its result is also below `2^128`, and exactly one when the result needs a third limb.
//! The numbers below `2^64` that the ticket names are a subset.

use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;
use std::hash::{BuildHasher, RandomState};

use ceexp_core::bigint::raw::Integer;

thread_local! {
    /// The allocations that this thread has made.
    static ALLOCATIONS: Cell<u64> = const { Cell::new(0) };
}

/// The system allocator, counting the allocations of each thread.
struct Counting;

fn count() {
    // While a thread ends, its cell may already be gone: that allocation goes uncounted.
    let _ = ALLOCATIONS.try_with(|n| n.set(n.get() + 1));
}

// SAFETY: every method passes its arguments unchanged to `System`, which meets the
// contract of `GlobalAlloc`. Counting touches only a thread-local `Cell` with a constant
// initializer and no destructor, which allocates nothing.
unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        count();
        // SAFETY: the caller's contract is that of `System.alloc`.
        unsafe { System.alloc(layout) }
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        count();
        // SAFETY: as in `alloc`.
        unsafe { System.alloc_zeroed(layout) }
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        count();
        // SAFETY: `ptr` and `layout` come from this allocator, that is from `System`.
        unsafe { System.realloc(ptr, layout, new_size) }
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        // SAFETY: as in `realloc`.
        unsafe { System.dealloc(ptr, layout) }
    }
}

#[global_allocator]
static ALLOCATOR: Counting = Counting;

/// The value of `f()` and the number of allocations that this thread made to compute it.
fn counted<R>(f: impl FnOnce() -> R) -> (R, u64) {
    let before = ALLOCATIONS.with(Cell::get);
    let value = f();
    (value, ALLOCATIONS.with(Cell::get) - before)
}

/// Runs the limb kernels once, outside any count: the first call chooses their versions
/// and may allocate while it reads `CEEXP_ASM_MODE`.
fn warm_up() {
    let shifted = Integer::ONE.checked_shl(200).unwrap();
    assert_eq!((shifted + &Integer::ONE).shr_floor(70).bit_length(), 131);
}

/// The allocations expected for a result: one when it needs a third limb.
fn expected(result: &Integer) -> u64 {
    u64::from(result.bit_length() > 128)
}

/// Magnitudes up to `2^128 - 1` with both signs: the edges of one and two limbs, and
/// pseudo-random values of every bit length (xorshift64*, so the test needs no crate).
fn operands() -> Vec<Integer> {
    let mut magnitudes: Vec<u128> = vec![0, 1, 2, 3];
    for k in [63u32, 64, 65, 127] {
        magnitudes.extend([(1 << k) - 1, 1 << k, (1 << k) + 1]);
    }
    magnitudes.push(u128::MAX);
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = || {
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        state.wrapping_mul(0x2545_f491_4f6c_dd1d)
    };
    for bits in 1..=128u32 {
        let value = u128::from(next()) << 64 | u128::from(next());
        magnitudes.push(value >> (128 - bits) | 1 << (bits - 1));
    }
    let mut values = Vec::new();
    for m in magnitudes {
        let limbs = [m as u64, (m >> 64) as u64];
        let x = Integer::from_limbs_le(&limbs);
        values.push(-x.clone());
        values.push(x);
    }
    values
}

#[test]
fn numbers_below_two_limbs_never_allocate() {
    warm_up();
    let values = operands();
    let state = RandomState::new();
    let mut checked = 0u64;
    for a in &values {
        for b in values.iter().step_by(7) {
            let (sum, n) = counted(|| a + b);
            assert_eq!(n, expected(&sum), "{a:?} + {b:?}");
            let (difference, n) = counted(|| a - b);
            assert_eq!(n, expected(&difference), "{a:?} - {b:?}");
            let (sum, n) = counted(|| a.clone() + b.clone());
            assert_eq!(n, expected(&sum), "owned {a:?} + {b:?}");
            let (difference, n) = counted(|| a.clone() - b.clone());
            assert_eq!(n, expected(&difference), "owned {a:?} - {b:?}");
            let (results, n) = counted(|| (a.try_add(b), a.try_sub(b)));
            let (sum, difference) = (results.0.unwrap(), results.1.unwrap());
            assert_eq!(n, expected(&sum) + expected(&difference));
            let (_, n) = counted(|| (a.cmp(b), a == b, a < b));
            assert_eq!(n, 0);
            checked += 6;
        }
        let (_, n) = counted(|| {
            let facts = (
                a.is_zero(),
                a.is_negative(),
                a.is_positive(),
                a.bit_length(),
                a.is_odd(),
                a.trailing_zeros(),
                a.to_u64(),
                a.to_i64(),
                state.hash_one(a),
            );
            let mut set = 0;
            for i in 0..140 {
                set += u32::from(a.test_bit(i));
            }
            (facts, set, -a, -a.clone(), a.abs())
        });
        assert_eq!(n, 0, "queries, negation and abs of {a:?}");
        for k in 0..=130 {
            let (_, n) = counted(|| (a.shr_floor(k), a.shr_ceil(k)));
            assert_eq!(n, 0, "{a:?} >> {k}");
            let (shifted, n) = counted(|| a.checked_shl(k).unwrap());
            assert_eq!(n, expected(&shifted), "{a:?} << {k}");
            checked += 3;
        }
        checked += 1;
    }
    // The constructors of small numbers.
    let (_, n) = counted(|| {
        (
            Integer::from(i128::MIN),
            Integer::from(i128::MAX),
            Integer::from(i64::MIN),
            Integer::from(u64::MAX),
            Integer::from(-7_i32),
            Integer::from(7_u32),
            Integer::from_limbs_le(&[u64::MAX, u64::MAX, 0, 0, 0]),
            Integer::from_sign_magnitude_le(true, &[0xff; 16]),
            Integer::from_sign_magnitude_le(
                false,
                &[1, 2, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            ),
        )
    });
    assert_eq!(n, 0, "constructors");
    assert!(checked > 100_000, "{checked} operations checked");
}

/// The control: the count sees an allocation, and a third limb costs exactly one.
#[test]
fn the_first_number_on_the_heap_allocates_once() {
    warm_up();
    let top = Integer::from_limbs_le(&[u64::MAX, u64::MAX]);
    let (sum, n) = counted(|| &top + &Integer::ONE);
    assert_eq!((sum.bit_length(), n), (129, 1));
    let (_, n) = counted(|| vec![0u8; 1]);
    assert_eq!(n, 1);
    // Bytes out are a vector, and so allocate unless the number is zero.
    let (_, n) = counted(|| top.to_sign_magnitude_le());
    assert_eq!(n, 1);
    let (_, n) = counted(|| Integer::ZERO.to_sign_magnitude_le());
    assert_eq!(n, 0);
}
