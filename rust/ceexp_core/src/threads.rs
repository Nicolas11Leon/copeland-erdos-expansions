//! The thread pool of the long batches and sums (contract versions 9 and 10, Threads).
//!
//! With the default feature `parallel`, a long batch, or the two halves of a long sum,
//! run on one `rayon` thread pool of `ceexp-core`. Without that feature, and wherever
//! the pool is not usable, they run on the calling thread. The values never depend on
//! the thread that computes them. Every kernel reaches the pool through this module,
//! never through the global pool of `rayon`, which a forked child cannot use.
//!
//! The integer engine, in the crate `ceexp-bigint`, has no pool of its own: [`lend_to_engine`]
//! lends it this one, through the hook of that crate (amendment of ADR-0015). The bindings
//! lend it when Python imports them; a Rust program that uses this crate lends it once, at
//! its start. Without it, the engine runs on the calling thread, with the same values.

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

/// Calls `f(k, chunk)` on the `k`-th chunk of `chunk` elements of `out` (the last one may
/// be shorter), on the thread pool when `out` holds at least [`PARALLEL_MIN`] elements,
/// more than one chunk, and the `parallel` feature is on. `f` must fill each chunk from
/// its index alone, so that the values do not depend on the thread.
pub(crate) fn fill_chunks<T, F>(out: &mut [T], chunk: usize, f: F)
where
    T: Send,
    F: Fn(usize, &mut [T]) + Sync + Send,
{
    let chunk = chunk.max(1);
    #[cfg(feature = "parallel")]
    if out.len() >= PARALLEL_MIN && out.len() > chunk {
        if let Some(pool) = pool() {
            use rayon::prelude::*;
            pool.install(|| {
                out.par_chunks_mut(chunk)
                    .enumerate()
                    .for_each(|(k, part)| f(k, part))
            });
            return;
        }
    }
    for (k, part) in out.chunks_mut(chunk).enumerate() {
        f(k, part);
    }
}

/// Calls `f(k, part)` on the `k`-th part of `out`, the one that ends at `ends[k]` and
/// starts where the previous one ends (or at 0), on the thread pool when the parts hold
/// at least [`PARALLEL_MIN`] elements in all, there are more than one, and the `parallel`
/// feature is on. `ends` does not decrease and stays within `out`, so that a part may be
/// empty. `f` must fill each part from its index alone, so that the values do not depend
/// on the thread.
pub(crate) fn fill_parts<T, F>(out: &mut [T], ends: &[usize], f: F)
where
    T: Send,
    F: Fn(usize, &mut [T]) + Sync + Send,
{
    let mut parts = Vec::with_capacity(ends.len());
    let mut tail = out;
    let mut start = 0;
    for &end in ends {
        let (part, rest) = tail.split_at_mut(end - start);
        parts.push(part);
        tail = rest;
        start = end;
    }
    #[cfg(feature = "parallel")]
    if start >= PARALLEL_MIN && parts.len() > 1 {
        if let Some(pool) = pool() {
            use rayon::prelude::*;
            pool.install(|| {
                parts
                    .into_par_iter()
                    .enumerate()
                    .for_each(|(k, part)| f(k, part))
            });
            return;
        }
    }
    for (k, part) in parts.into_iter().enumerate() {
        f(k, part);
    }
}

/// The number of threads that [`join`] can run on: those of the pool when it is usable,
/// and 1 otherwise. The first call builds the pool. Only the integer engine reads it,
/// through [`lend_to_engine`].
#[cfg(feature = "parallel")]
fn width() -> usize {
    pool().map_or(1, |pool| pool.current_num_threads())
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

/// The pool, as the integer engine of `ceexp-bigint` sees it: [`width`] and [`join`].
#[cfg(feature = "parallel")]
struct Lent;

#[cfg(feature = "parallel")]
impl ceexp_bigint::threads::Parallelism for Lent {
    fn width(&self) -> usize {
        width()
    }

    fn join(&self, a: &mut (dyn FnMut() + Send), b: &mut (dyn FnMut() + Send)) {
        join(a, b);
    }
}

/// Lends the thread pool of this crate to the integer engine of `ceexp-bigint`, for the rest
/// of the process (amendment of ADR-0015): the three primes of a long number-theoretic
/// transform, and the products of the joins of the product trees, then run on its threads,
/// and the transforms take over from Toom-Cook at the sizes measured with three threads or
/// more. Later calls change nothing, and so does the call without the `parallel` feature.
///
/// The engine builds no pool of its own: without this call it runs on the calling thread,
/// with the same values, more slowly.
pub fn lend_to_engine() {
    #[cfg(feature = "parallel")]
    {
        static LENT: Lent = Lent;
        // Refused only when a pool is already lent: by an earlier call, or by the program.
        let _ = ceexp_bigint::threads::set_parallelism(&LENT);
    }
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
    fn chunks_are_filled_from_their_index_on_any_thread() {
        for len in [0, 1, 7, PARALLEL_MIN, 5 * PARALLEL_MIN + 3] {
            let mut out = vec![0usize; len];
            fill_chunks(&mut out, 100, |k, part| {
                for (i, x) in part.iter_mut().enumerate() {
                    *x = 100 * k + i;
                }
            });
            assert_eq!(out, (0..len).collect::<Vec<_>>());
        }
    }

    #[test]
    fn parts_are_filled_from_their_index_on_any_thread() {
        for len in [0, 1, 7, PARALLEL_MIN, 5 * PARALLEL_MIN + 3] {
            // Parts of 0, 300, 600, 900 and 1,200 elements in turn, the last one cut at len.
            let mut ends = Vec::new();
            let mut end = 0;
            while end < len {
                end = (end + 300 * (ends.len() % 5)).min(len);
                ends.push(end);
            }
            let mut out = vec![(0usize, 0usize); len];
            fill_parts(&mut out, &ends, |k, part| {
                for (i, x) in part.iter_mut().enumerate() {
                    *x = (k, i);
                }
            });
            let mut expected = Vec::new();
            let mut start = 0;
            for (k, &end) in ends.iter().enumerate() {
                expected.extend((0..end - start).map(|i| (k, i)));
                start = end;
            }
            assert_eq!(out, expected);
        }
    }

    #[test]
    fn join_returns_both_values_in_order() {
        assert_eq!(join(|| 1, || "two"), (1, "two"));
        let (left, right) = join(|| join(|| 1u64, || 2u64), || 3u64);
        assert_eq!((left, right), ((1, 2), 3));
    }

    #[test]
    fn the_pool_is_lent_to_the_engine_once() {
        lend_to_engine();
        lend_to_engine();
        #[cfg(feature = "parallel")]
        {
            struct Other;
            impl ceexp_bigint::threads::Parallelism for Other {
                fn width(&self) -> usize {
                    1
                }
                fn join(&self, a: &mut (dyn FnMut() + Send), b: &mut (dyn FnMut() + Send)) {
                    a();
                    b();
                }
            }
            assert_eq!(
                ceexp_bigint::threads::set_parallelism(&Other),
                Err(ceexp_bigint::threads::AlreadySet)
            );
        }
        #[cfg(feature = "parallel")]
        assert_eq!(ceexp_bigint::threads::width(), width());
        #[cfg(not(feature = "parallel"))]
        assert_eq!(ceexp_bigint::threads::width(), 1);
    }
}
