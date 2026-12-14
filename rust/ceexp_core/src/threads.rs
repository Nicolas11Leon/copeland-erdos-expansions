//! The thread pool of the long batches and sums (contract versions 9 and 10, Threads).
//!
//! With the default feature `parallel`, a long batch, or the two halves of a long sum,
//! run on one `rayon` thread pool of `ceexp-core`. Without that feature, and wherever
//! the pool is not usable, they run on the calling thread. The values never depend on
//! the thread that computes them. Every kernel reaches the pool through this module,
//! never through the global pool of `rayon`, which a forked child cannot use.

use crate::KernelError;

type Res<T> = Result<T, KernelError>;

/// Batches at least this long run on the thread pool when the `parallel` feature is on.
/// Shorter batches cost less than handing them to the pool (contract version 9,
/// Threads).
pub const PARALLEL_MIN: usize = 1 << 10;

/// The thread pool of the long batches, built at the first one with as many threads as
/// `RAYON_NUM_THREADS` or the number of logical CPUs. None when the pool could not be
/// built, and in a child forked from the process that built it: the child has none of
/// the pool's threads, so a batch handed to the pool would never finish. The batches
/// then run on the calling thread.
#[cfg(feature = "parallel")]
fn pool() -> Option<&'static rayon::ThreadPool> {
    use std::sync::OnceLock;
    static POOL: OnceLock<Option<(rayon::ThreadPool, u32)>> = OnceLock::new();
    let (pool, owner) = POOL
        .get_or_init(|| {
            rayon::ThreadPoolBuilder::new()
                .thread_name(|i| format!("ceexp-core-{i}"))
                .build()
                .ok()
                .map(|pool| (pool, std::process::id()))
        })
        .as_ref()?;
    (*owner == std::process::id()).then_some(pool)
}

/// Applies `f` to every element of `xs`, in order, on the thread pool when the batch is
/// long enough and the `parallel` feature is on.
pub(crate) fn map_batch<X, T, F>(xs: &[X], f: F) -> Res<Vec<T>>
where
    X: Copy + Sync,
    T: Send,
    F: Fn(X) -> Res<T> + Sync + Send,
{
    #[cfg(feature = "parallel")]
    if xs.len() >= PARALLEL_MIN {
        // No let chain: the crate builds with Rust 1.85.
        if let Some(pool) = pool() {
            use rayon::prelude::*;
            return pool.install(|| xs.par_iter().map(|&x| f(x)).collect());
        }
    }
    xs.iter().map(|&x| f(x)).collect()
}

/// Runs `a` and `b` and returns both values: on two threads of the pool when the
/// `parallel` feature is on and the pool is usable, one after the other on the calling
/// thread otherwise. Nested calls from the pool's own threads stay on the pool.
pub(crate) fn join<A, B, RA, RB>(a: A, b: B) -> (RA, RB)
where
    A: FnOnce() -> RA + Send,
    B: FnOnce() -> RB + Send,
    RA: Send,
    RB: Send,
{
    #[cfg(feature = "parallel")]
    if let Some(pool) = pool() {
        return pool.install(|| rayon::join(a, b));
    }
    (a(), b())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn batches_keep_their_order_on_any_thread() {
        let xs: Vec<u64> = (0..5 * PARALLEL_MIN as u64).collect();
        let doubled = map_batch(&xs, |x| Ok(2 * x)).unwrap();
        assert_eq!(doubled, xs.iter().map(|x| 2 * x).collect::<Vec<_>>());
        let short = map_batch(&xs[..3], |x| Ok(x + 1)).unwrap();
        assert_eq!(short, vec![1, 2, 3]);
    }

    #[test]
    fn a_failing_element_fails_the_batch() {
        let xs: Vec<u64> = (0..2 * PARALLEL_MIN as u64).collect();
        let failed = map_batch(&xs, |x| {
            if x == 1_500 {
                Err(KernelError::InvalidArgument("x"))
            } else {
                Ok(x)
            }
        });
        assert_eq!(failed, Err(KernelError::InvalidArgument("x")));
    }

    #[test]
    fn join_returns_both_values_in_order() {
        assert_eq!(join(|| 1, || "two"), (1, "two"));
        let (left, right) = join(|| join(|| 1u64, || 2u64), || 3u64);
        assert_eq!((left, right), ((1, 2), 3));
    }
}
