//! The threads of the engine: a hook through which a host lends its thread pool at run time
//! ([amendment of ADR-0015][ADR-0015]).
//!
//! The engine has no thread pool of its own, and no dependency to build one. Where its work
//! splits into parts that can run side by side (the three primes of a long number-theoretic
//! transform, the products of a join of a product tree), it hands them to the pool that a host
//! lent with [`set_parallelism`]; without one, the parts run one after the other on the
//! calling thread. The values never depend on the threads that compute them, nor on whether a
//! pool is lent. Only the time does, and the method of some products: the transforms take
//! over from Toom-Cook earlier when three threads or more can share their primes.
//!
//! The pool is lent once for the whole process, as a logger is set once in the `log` crate,
//! and the engine reads it with one atomic load. Handing two parts to the pool allocates
//! nothing: they go as references to closures on the caller's stack.
//!
//! [ADR-0015]: https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/main/docs/adrs/0015-extraccion-crate-ceexp-bigint-y-versionado.md#amendment-2026-12-20-phase-2-threads-thresholds-and-refusals

use core::fmt;
use std::sync::OnceLock;

/// A thread pool that a host lends to the engine with [`set_parallelism`].
///
/// [`join`](Parallelism::join) must run each of its two closures exactly once and return
/// when both have returned. It may run them on two threads at once, as `rayon::join` does,
/// and must let a panic in either reach its own caller.
pub trait Parallelism: Sync {
    /// The number of threads that [`join`](Parallelism::join) can run on, at least 1. The
    /// engine reads it to choose between methods whose speed depends on it.
    fn width(&self) -> usize;

    /// Runs `a` and `b`, each exactly once, and returns when both have returned.
    fn join(&self, a: &mut (dyn FnMut() + Send), b: &mut (dyn FnMut() + Send));
}

/// The refusal of [`set_parallelism`] when a pool is already lent.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct AlreadySet;

impl fmt::Display for AlreadySet {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("a thread pool is already lent to the engine")
    }
}

impl std::error::Error for AlreadySet {}

/// The pool that a host lent, if any.
static POOL: OnceLock<&'static dyn Parallelism> = OnceLock::new();

/// Lends `pool` to the engine for the rest of the process. Only the first call lends one:
/// any later call returns [`AlreadySet`] and changes nothing.
pub fn set_parallelism(pool: &'static dyn Parallelism) -> Result<(), AlreadySet> {
    POOL.set(pool).map_err(|_| AlreadySet)
}

/// The number of threads the engine can run on: the width of the lent pool, at least 1, or
/// 1 when no pool is lent.
pub fn width() -> usize {
    POOL.get().map_or(1, |pool| pool.width().max(1))
}

/// Runs `a` and `b` and returns both values: on the lent pool when there is one, one after
/// the other on the calling thread otherwise.
pub(crate) fn join<A, B, RA, RB>(a: A, b: B) -> (RA, RB)
where
    A: FnOnce() -> RA + Send,
    B: FnOnce() -> RB + Send,
    RA: Send,
    RB: Send,
{
    join_on(POOL.get().copied(), a, b)
}

/// [`join`] on `pool`, or on the calling thread for `None`.
fn join_on<A, B, RA, RB>(pool: Option<&dyn Parallelism>, a: A, b: B) -> (RA, RB)
where
    A: FnOnce() -> RA + Send,
    B: FnOnce() -> RB + Send,
    RA: Send,
    RB: Send,
{
    let Some(pool) = pool else {
        return (a(), b());
    };
    // Each closure takes its function out of an `Option`, so that the pool can call it
    // through `FnMut`, and leaves the value beside it.
    let (mut a, mut b) = (Some(a), Some(b));
    let (mut ra, mut rb) = (None, None);
    pool.join(
        &mut || {
            if let Some(a) = a.take() {
                ra = Some(a());
            }
        },
        &mut || {
            if let Some(b) = b.take() {
                rb = Some(b());
            }
        },
    );
    // A pool that skipped a closure broke its contract: the closure runs here instead. One
    // that called it and kept its panic leaves neither the function nor its value.
    let ra = ra.unwrap_or_else(|| a.take().map(|a| a()).expect(SWALLOWED));
    let rb = rb.unwrap_or_else(|| b.take().map(|b| b()).expect(SWALLOWED));
    (ra, rb)
}

const SWALLOWED: &str = "the thread pool lent to the engine kept a panic of a closure";

#[cfg(test)]
mod tests {
    use super::*;

    /// A pool that runs `a` on a thread of its own and `b` on the calling one.
    struct Scoped;

    impl Parallelism for Scoped {
        fn width(&self) -> usize {
            2
        }

        fn join(&self, a: &mut (dyn FnMut() + Send), b: &mut (dyn FnMut() + Send)) {
            std::thread::scope(|s| {
                let a = s.spawn(a);
                b();
                if let Err(panic) = a.join() {
                    std::panic::resume_unwind(panic);
                }
            });
        }
    }

    /// A pool that breaks its contract: it runs only `b`.
    struct Skipping;

    impl Parallelism for Skipping {
        fn width(&self) -> usize {
            0
        }

        fn join(&self, _: &mut (dyn FnMut() + Send), b: &mut (dyn FnMut() + Send)) {
            b();
        }
    }

    #[test]
    fn join_returns_both_values_in_order_on_any_pool() {
        for pool in [None, Some(&Scoped as &dyn Parallelism), Some(&Skipping)] {
            assert_eq!(join_on(pool, || 1, || "two"), (1, "two"));
            let ((one, two), three) = join_on(pool, || join_on(pool, || 1u64, || 2u64), || 3u64);
            assert_eq!((one, two, three), (1, 2, 3));
        }
    }

    #[test]
    fn the_closures_run_on_the_threads_of_the_pool() {
        let here = std::thread::current().id();
        let (a, b) = join_on(
            Some(&Scoped),
            || std::thread::current().id(),
            || std::thread::current().id(),
        );
        assert_ne!(a, here);
        assert_eq!(b, here);
    }

    #[test]
    fn a_panic_in_a_closure_reaches_the_caller() {
        let caught = std::panic::catch_unwind(|| {
            join_on(Some(&Scoped), || panic!("in a"), || 2);
        });
        assert!(caught.is_err());
    }

    #[test]
    fn the_refusal_reads_as_a_sentence() {
        assert_eq!(
            AlreadySet.to_string(),
            "a thread pool is already lent to the engine"
        );
    }
}
