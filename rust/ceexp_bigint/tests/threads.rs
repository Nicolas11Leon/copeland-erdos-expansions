//! The engine on a thread pool lent through its hook (amendment of ADR-0015).
//!
//! The unit tests of the crate run with no pool lent: everything there runs on the calling
//! thread. This test binary lends one, made of scoped threads of the standard library, and
//! checks that the work the engine hands to it (the primes of long transforms, the products
//! of a fraction join) returns the values of a schoolbook product, which shares no code with
//! the transforms. Its width of 4 makes the engine take the crossover table of the threaded
//! transforms.

use std::sync::atomic::{AtomicUsize, Ordering};

use ceexp_bigint::Int;
use ceexp_bigint::limb::scalar;
use ceexp_bigint::threads::{self, AlreadySet, Parallelism};

/// The joins that the pool has run, in every test of this binary.
static JOINS: AtomicUsize = AtomicUsize::new(0);

/// A pool that runs `a` on a scoped thread of its own and `b` on the calling one.
struct Scoped;

impl Parallelism for Scoped {
    fn width(&self) -> usize {
        4
    }

    fn join(&self, a: &mut (dyn FnMut() + Send), b: &mut (dyn FnMut() + Send)) {
        JOINS.fetch_add(1, Ordering::Relaxed);
        std::thread::scope(|s| {
            let a = s.spawn(a);
            b();
            if let Err(panic) = a.join() {
                std::panic::resume_unwind(panic);
            }
        });
    }
}

/// Lends [`Scoped`] to the engine, once for the whole binary.
fn lend() {
    static POOL: Scoped = Scoped;
    let _ = threads::set_parallelism(&POOL);
}

/// `n` limbs from a xorshift generator seeded with `seed`, with a nonzero top limb.
fn limbs(seed: u64, n: usize) -> Vec<u64> {
    let mut state = seed | 1;
    let mut out: Vec<u64> = (0..n)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        })
        .collect();
    if let Some(top) = out.last_mut() {
        *top |= 1 << 63;
    }
    out
}

/// `a b` by the schoolbook product of the scalar mirror.
fn schoolbook(a: &[u64], b: &[u64]) -> Int {
    let mut product = vec![0; a.len() + b.len()];
    scalar::mul_basecase(&mut product, a, b);
    Int::from_limbs_le(&product)
}

#[test]
fn the_pool_is_lent_once_and_its_width_read() {
    lend();
    static OTHER: Scoped = Scoped;
    assert_eq!(threads::set_parallelism(&OTHER), Err(AlreadySet));
    assert_eq!(threads::width(), 4);
}

#[test]
fn long_products_on_the_pool_match_the_schoolbook() {
    lend();
    let before = JOINS.load(Ordering::Relaxed);
    // Sums of 8,193 limbs and more, whose transforms have 16,384 points: from 8,192 on
    // (`PARALLEL_LEN`), the three primes go to the pool.
    for (an, bn) in [(4_097, 4_096), (8_192, 4_100), (6_000, 5_000)] {
        let (a, b) = (limbs(an as u64, an), limbs(bn as u64 + 7, bn));
        let (x, y) = (Int::from_limbs_le(&a), Int::from_limbs_le(&b));
        assert_eq!(x.checked_mul(&y), Ok(schoolbook(&a, &b)), "{an} x {bn}");
        assert_eq!(x.checked_mul(&x), Ok(schoolbook(&a, &a)), "{an}^2");
    }
    assert!(JOINS.load(Ordering::Relaxed) > before);
}

#[test]
fn fraction_joins_on_the_pool_match_the_schoolbook() {
    lend();
    let before = JOINS.load(Ordering::Relaxed);
    // Operands of 2,000 and 4,100 limbs share their transforms; 9 and 100 limbs take the
    // three products, which go to the pool with `parallel`.
    for (len, parallel) in [
        (2_000, true),
        (4_100, true),
        (4_100, false),
        (100, true),
        (9, true),
    ] {
        let [n1, d1, n2, d2] = [1, 2, 3, 4].map(|k| limbs(len as u64 * 31 + k, len + k as usize));
        let ints = [&n1, &d1, &n2, &d2].map(|x| Int::from_limbs_le(x));
        let (num, den) = Int::fraction_join([&ints[0], &ints[1], &ints[2], &ints[3]], parallel)
            .expect("well within MAX_BITS");
        assert_eq!(num, &schoolbook(&n1, &d2) + &schoolbook(&n2, &d1), "{len}");
        assert_eq!(den, schoolbook(&d1, &d2), "{len}");
    }
    assert!(JOINS.load(Ordering::Relaxed) > before);
}
