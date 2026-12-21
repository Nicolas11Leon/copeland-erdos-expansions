//! The integer engine of #296 allocates nothing while its numbers stay below `2^128`.
//!
//! This test binary counts the allocations of each thread with a global allocator that
//! hands every call to the system allocator unchanged. Its `unsafe impl` and those of
//! `rad_sieve_memory.rs` and `ball_memory.rs`, which keep the bytes in use, are the only
//! `unsafe` code among the tests of `ceexp_core`. They live there, outside the library,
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
    // A square by transforms of 32,768 points, which run on the thread pool with the
    // `parallel` feature (#299): the pool is built at its first use, and this thread first
    // enters it, before the counts. Its queue of jobs takes a new block every 63 jobs, so
    // the counts hold while the tests hand the pool fewer than that.
    let wide = Integer::from_limbs_le(&[u64::MAX; 9_000]);
    assert_eq!(
        wide.checked_mul(&wide).unwrap().bit_length(),
        2 * 9_000 * 64
    );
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

/// Products (#297) allocate their result and one scratch for Karatsuba's method, whatever
/// the depth of its recursion: nothing is allocated inside it. Below `2^128`, a product
/// allocates only a result of three limbs or more.
#[test]
fn products_allocate_the_result_and_one_scratch() {
    warm_up();
    let small = operands();
    for a in &small {
        for b in &small {
            let (product, n) = counted(|| a.checked_mul(b).unwrap());
            assert_eq!(n, expected(&product), "{a:?} * {b:?}");
        }
    }
    let mut state = 0x297_u64;
    let mut limbs = |n: usize| -> Integer {
        let limbs: Vec<u64> = (0..n)
            .map(|_| {
                state ^= state >> 12;
                state ^= state << 25;
                state ^= state >> 27;
                state.wrapping_mul(0x2545_f491_4f6c_dd1d) | 1
            })
            .collect();
        Integer::from_limbs_le(&limbs)
    };
    // The basecase and one limb by many: the result alone.
    for (an, bn) in [(3, 3), (3, 1), (5, 2), (20, 20), (300, 1), (300, 2)] {
        let (a, b) = (limbs(an), limbs(bn));
        let (_, n) = counted(|| a.checked_mul(&b).unwrap());
        assert_eq!(n, 1, "{an} x {bn} limbs");
    }
    // Karatsuba's method, from one level to seven, by blocks, and squares: the result
    // and one scratch.
    for (an, bn) in [
        (64, 64),
        (200, 150),
        (1_000, 1_000),
        (4_000, 4_000),
        (4_000, 100),
    ] {
        let (a, b) = (limbs(an), limbs(bn));
        let (_, n) = counted(|| a.checked_mul(&b).unwrap());
        assert_eq!(n, 2, "{an} x {bn} limbs");
        let (_, n) = counted(|| a.checked_mul(&a).unwrap());
        assert_eq!(n, 2, "square of {an} limbs");
    }
}

/// A power (#297) allocates two buffers and at most one scratch, whatever its exponent,
/// and one copy of the odd part of a base whose odd part needs two limbs or more.
#[test]
fn powers_allocate_the_same_whatever_the_exponent() {
    warm_up();
    let wide = Integer::from_limbs_le(&[0x9e37_79b9_7f4a_7c15; 3]);
    let wide_even = wide.checked_shl(70).unwrap();
    let cases = [
        (Integer::from(3), 3, 100_000),
        (Integer::from(10), 3, 100_000),
        (Integer::from(-12), 3, 100_000),
        (wide, 3, 10_000),
        (wide_even, 4, 10_000),
    ];
    for (base, most, largest) in cases {
        for e in [100, 1_000, 10_000, 100_000] {
            if e > largest {
                continue;
            }
            let ((), n) = counted(|| {
                base.checked_pow(e).unwrap();
            });
            assert!(n <= most, "{base:?} ** {e}: {n} allocations");
        }
    }
}

/// Divisions (#300) allocate only the limbs of a result that needs the heap while their
/// quotient, remainder and work fit the buffers on the stack, 256 limbs together, as they
/// do for every pair of numbers below `2^128`. A longer division allocates its quotient,
/// its remainder and one work, whatever the depth of its recursion, and an exact division
/// its quotient and one work. A debug build also checks each exact quotient by a product,
/// which allocates as products do.
#[test]
fn divisions_allocate_their_results_and_one_work() {
    warm_up();
    let check = |product: &Integer, large: u64| {
        if cfg!(debug_assertions) {
            large.max(expected(product))
        } else {
            0
        }
    };
    let small = operands();
    for a in &small {
        for b in small.iter().step_by(3).filter(|b| !b.is_zero()) {
            let (_, n) = counted(|| {
                (
                    a.div_floor(b),
                    a.div_ceil(b),
                    a.div_floor_ceil(b),
                    a.divmod_floor(b),
                )
            });
            assert_eq!(n, 0, "{a:?} / {b:?}");
            let product = a.checked_mul(b).unwrap();
            let (quotient, n) = counted(|| product.div_exact(b).unwrap());
            assert_eq!(&quotient, a, "{a:?} * {b:?} / {b:?}");
            assert_eq!(n, check(&product, 0), "{a:?} * {b:?} / {b:?}");
        }
    }
    let mut state = 0x300_u64;
    let mut limbs = |n: usize| -> Integer {
        let limbs: Vec<u64> = (0..n)
            .map(|_| {
                state ^= state >> 12;
                state ^= state << 25;
                state ^= state >> 27;
                state.wrapping_mul(0x2545_f491_4f6c_dd1d) | 1
            })
            .collect();
        Integer::from_limbs_le(&limbs)
    };
    // On the stack, in each of its buffers, and without work for numerators as long as
    // their divisor: the results alone, when they need the heap.
    let shapes = [
        (3, 2),
        (4, 2),
        (3, 3),
        (8, 7),
        (20, 19),
        (40, 39),
        (30, 1),
        (50, 50),
        (98, 96),
        (120, 100),
    ];
    for (an, bn) in shapes {
        let (a, b) = (limbs(an), limbs(bn));
        let ((q, r), n) = counted(|| a.divmod_floor(&b).unwrap());
        assert_eq!(n, expected(&q) + expected(&r), "{an} by {bn} limbs");
    }
    // On the heap: the schoolbook, Burnikel and Ziegler's method to a few levels, by blocks,
    // and the exact division by halves.
    for (an, bn) in [(300, 200), (600, 300), (1_000, 100), (2_000, 1_000)] {
        let (a, b) = (limbs(an), limbs(bn));
        let (_, n) = counted(|| a.divmod_floor(&b).unwrap());
        assert_eq!(n, 3, "{an} by {bn} limbs");
        let (_, n) = counted(|| a.div_floor(&b).unwrap());
        assert_eq!(n, 3, "{an} by {bn} limbs, the quotient alone");
        let product = a.checked_mul(&b).unwrap();
        let (_, n) = counted(|| product.div_exact(&b).unwrap());
        assert_eq!(
            n,
            2 + check(&product, 2),
            "{an} + {bn} by {bn} limbs, exactly"
        );
    }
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
