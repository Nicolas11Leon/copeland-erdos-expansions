//! Kernels of `ceexp.analyzers` (contract version 10): the statistics of the modular
//! power residue thermometer, `analyze_modular_thermometer`.
//!
//! The radicals of `detect_patterns` come from the radical batches of contract version
//! 9 ([`crate::operators::rad_batch`]); the certified expansions of the seismograph from
//! those of contract version 5.

use crate::KernelError;
use crate::bigint::Int;
use crate::operators::power_residue_batch;
use crate::threads::join;

type Res<T> = Result<T, KernelError>;

/// Pairs summed one after the other, at the leaves of the product tree (contract
/// version 10, Threads).
const LEAF_PAIRS: usize = 8;

/// Subtrees of at least this many pairs sum their two halves, and form the three
/// products that join them, on two threads of the pool (contract version 10, Threads).
const SPLIT_MIN_PAIRS: usize = 1 << 8;

/// The statistics of `f_b(n) = b^n mod n` over a sample, as `analyze_modular_thermometer`
/// computes them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Thermometer {
    /// The terms with `b^n mod n = 0`.
    pub extinctions: u64,
    /// The terms with `b^n mod n = b mod n`.
    pub fermat_fixed: u64,
    /// The numerator of `sum (b^n mod n) / n` over the other terms, unreduced.
    pub num: Int,
    /// The denominator of that sum, the product of their `n`.
    pub den: Int,
}

// The modular power residue operator f_b(n) = b^n mod n (Operador Nicoliano (de
// residuo modular)).

/// The statistics of `f_b(n) = base^n mod n` over the terms `ns`, each at least 1, in
/// the order of the Python loop. The residues come from
/// [`power_residue_batch`], on the thread pool for long samples.
pub fn modular_thermometer(ns: &[u64], base: u64) -> Res<Thermometer> {
    let residues = power_residue_batch(ns, base)?;
    let mut extinctions = 0;
    let mut fermat_fixed = 0;
    let mut pairs = Vec::new();
    pairs
        .try_reserve(ns.len())
        .map_err(|_| KernelError::Alloc)?;
    for (&n, &r) in ns.iter().zip(&residues) {
        if r == 0 {
            extinctions += 1;
        } else {
            pairs.push((r, n));
        }
        if r == base % n {
            fermat_fixed += 1;
        }
    }
    let (num, den) = residue_sum(&pairs)?;
    Ok(Thermometer {
        extinctions,
        fermat_fixed,
        num,
        den,
    })
}

/// `sum r / n` over the `pairs` `(r, n)`, unreduced: the numerator
/// `sum_i r_i prod_{j != i} n_j` and the denominator `prod_i n_i`, or `(0, 1)` for no
/// pairs.
///
/// Without reduction, `a / b + c / d = (a d + c b) / (b d)` gives that same pair
/// whatever order joins the terms, so it is the pair of the product tree of the Python
/// code, `_pairwise_rational_sum`, although this tree splits the pairs differently.
pub fn residue_sum(pairs: &[(u64, u64)]) -> Res<(Int, Int)> {
    if pairs.is_empty() {
        return Ok((Int::ZERO, Int::ONE));
    }
    sum_tree(pairs)
}

fn sum_tree(pairs: &[(u64, u64)]) -> Res<(Int, Int)> {
    if pairs.len() <= LEAF_PAIRS {
        let mut num = Int::ZERO;
        let mut den = Int::ONE;
        for &(r, n) in pairs {
            let n = Int::from(n);
            num = num.checked_mul(&n)? + den.checked_mul(&Int::from(r))?;
            den = den.checked_mul(&n)?;
        }
        return Ok((num, den));
    }
    let (left, right) = pairs.split_at(pairs.len() / 2);
    let parallel = pairs.len() >= SPLIT_MIN_PAIRS;
    let (left, right) = if parallel {
        join(|| sum_tree(left), || sum_tree(right))
    } else {
        (sum_tree(left), sum_tree(right))
    };
    let ((n1, d1), (n2, d2)) = (left?, right?);
    // The three products are independent; the largest are those at the root.
    let ((a, b), den) = if parallel {
        join(
            || join(|| n1.checked_mul(&d2), || n2.checked_mul(&d1)),
            || d1.checked_mul(&d2),
        )
    } else {
        (
            (n1.checked_mul(&d2), n2.checked_mul(&d1)),
            d1.checked_mul(&d2),
        )
    };
    Ok((a? + b?, den?))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The product tree of `_pairwise_rational_sum` in `ceexp.analyzers.modular_stats`:
    /// adjacent pairs joined level by level, an odd last pair carried up.
    fn python_tree(pairs: &[(u64, u64)]) -> (Int, Int) {
        if pairs.is_empty() {
            return (Int::ZERO, Int::ONE);
        }
        let mut level: Vec<(Int, Int)> = pairs
            .iter()
            .map(|&(r, n)| (Int::from(r), Int::from(n)))
            .collect();
        while level.len() > 1 {
            let mut next = Vec::new();
            let mut it = level.into_iter();
            while let Some((a_num, a_den)) = it.next() {
                match it.next() {
                    None => next.push((a_num, a_den)),
                    Some((b_num, b_den)) => {
                        let num =
                            a_num.checked_mul(&b_den).unwrap() + b_num.checked_mul(&a_den).unwrap();
                        next.push((num, a_den.checked_mul(&b_den).unwrap()));
                    }
                }
            }
            level = next;
        }
        level.pop().unwrap()
    }

    /// `sum_i r_i prod_{j != i} n_j` and `prod_i n_i`, term by term.
    fn by_definition(pairs: &[(u64, u64)]) -> (Int, Int) {
        let mut num = Int::ZERO;
        for i in 0..pairs.len() {
            let mut term = Int::from(pairs[i].0);
            for (j, &(_, n)) in pairs.iter().enumerate() {
                if j != i {
                    term = term.checked_mul(&Int::from(n)).unwrap();
                }
            }
            num = num + term;
        }
        let den = pairs
            .iter()
            .fold(Int::ONE, |d, &(_, n)| d.checked_mul(&Int::from(n)).unwrap());
        (num, den)
    }

    /// `count` pairs `(r, n)` with `1 <= r < n`, from a small linear congruential
    /// generator; one `n` in three is below 1,002.
    fn pairs_of(count: u64, seed: u64) -> Vec<(u64, u64)> {
        let mut state = seed;
        (1..=count)
            .map(|k| {
                state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                let n = ((state >> 1) | 1).max(3);
                let n = if k % 3 == 0 { n % 1_000 + 2 } else { n };
                (state % (n - 1) + 1, n)
            })
            .collect()
    }

    #[test]
    fn the_sum_is_the_python_tree_and_the_definition() {
        // Around the leaves of LEAF_PAIRS and their first joins.
        for count in [0, 1, 2, 3, 7, 8, 9, 15, 16, 17, 31, 32, 33, 100, 255] {
            let pairs = pairs_of(count, count + 7);
            assert_eq!(pairs.len() as u64, count);
            let ours = residue_sum(&pairs).unwrap();
            assert_eq!(ours, python_tree(&pairs), "{count} pairs");
            assert_eq!(ours, by_definition(&pairs), "{count} pairs");
        }
    }

    #[test]
    fn long_sums_on_the_pool_match_the_python_tree() {
        let split = SPLIT_MIN_PAIRS as u64;
        for count in [split - 1, split, split + 1, 2 * split + 1, 5_000, 20_011] {
            let pairs = pairs_of(count, 3);
            assert_eq!(residue_sum(&pairs).unwrap(), python_tree(&pairs), "{count}");
        }
    }

    #[test]
    fn statistics_by_definition() {
        for base in [1u64, 2, 3, 10, 12, 1 << 40, u64::MAX] {
            let ns: Vec<u64> = (1..=3_000)
                .chain([u64::MAX, u64::MAX - 58, 1 << 63])
                .collect();
            let got = modular_thermometer(&ns, base).unwrap();
            let mut extinctions = 0;
            let mut fermat_fixed = 0;
            let mut pairs = Vec::new();
            for &n in &ns {
                // Square and multiply in 128-bit arithmetic.
                let (m, mut b, mut e, mut r) = (
                    u128::from(n),
                    u128::from(base) % u128::from(n),
                    n,
                    1 % u128::from(n),
                );
                while e > 0 {
                    if e & 1 == 1 {
                        r = r * b % m;
                    }
                    b = b * b % m;
                    e >>= 1;
                }
                let r = r as u64;
                if r == 0 {
                    extinctions += 1;
                } else {
                    pairs.push((r, n));
                }
                if r == base % n {
                    fermat_fixed += 1;
                }
            }
            let (num, den) = python_tree(&pairs);
            assert_eq!(
                got,
                Thermometer {
                    extinctions,
                    fermat_fixed,
                    num,
                    den
                },
                "base {base}"
            );
        }
    }

    #[test]
    fn edge_samples() {
        // n = 1 is an extinction and a Fermat fixed point: 0 = b mod 1.
        let one = modular_thermometer(&[1], 7).unwrap();
        assert_eq!((one.extinctions, one.fermat_fixed), (1, 1));
        assert_eq!((one.num, one.den), (Int::ZERO, Int::ONE));
        assert!(modular_thermometer(&[], 2).unwrap().den == Int::ONE);
        assert_eq!(
            modular_thermometer(&[3, 0, 5], 2),
            Err(KernelError::InvalidArgument("n must be >= 1"))
        );
    }
}
