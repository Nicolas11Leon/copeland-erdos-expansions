//! Kernels of `ceexp.operators` (contract version 9): radicals, modular power residues,
//! digits in a base, the zero-padded concatenations and the radical embedding.
//!
//! Every function returns what the Python code of `ceexp.operators` returns for the same
//! arguments. The batches return the same values with and without the `parallel`
//! feature, which only spreads them over the thread pool of [`crate::threads`].

use crate::KernelError;
use crate::bigint::limb;
use crate::residue::{gcd, is_prime_u64};
use crate::sieve::{DEFAULT_SEGMENT, Primes};
use crate::threads::{fill_chunks, map_batch};
use crate::tune::tuned;

type Res<T> = Result<T, KernelError>;

/// An element that the kernels do not take (a value outside `u64`, a negative count,
/// an object that is not an `int`). The bindings raise `ValueError`, and the Python
/// code then computes the whole call, raising its own error where it has one.
pub const UNSUPPORTED: KernelError = KernelError::InvalidArgument("unsupported element");

const N_BELOW_ONE: KernelError = KernelError::InvalidArgument("n must be >= 1");

// ---------------------------------------------------------------------------
// Machine-word arithmetic
// ---------------------------------------------------------------------------

/// `a * b mod m` for `a, b < m`: one 64-bit product when `m < 2^32`, else a 128-bit one.
#[inline]
fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    if m >> 32 == 0 {
        a * b % m
    } else {
        // The remainder is below m, so the narrowing cast is exact.
        (u128::from(a) * u128::from(b) % u128::from(m)) as u64
    }
}

/// `a + b mod m` for `a, b < m`, without overflow.
#[inline]
fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let (sum, carry) = a.overflowing_add(b);
    if carry || sum >= m {
        sum.wrapping_sub(m)
    } else {
        sum
    }
}

// The modular power residue operator f_b(n) = b^n mod n (Operador Nicoliano (de
// residuo modular)).

/// `-n^(-1) mod 2^64` for odd `n`, via five Newton steps (zero divisions).
#[inline]
fn mont_neg_inv(n: u64) -> u64 {
    inverse_mod_2_64(n).wrapping_neg()
}

/// Montgomery product `a * b * 2^(-64) mod n` for odd `n >= 3` and `a, b < n`.
#[inline]
fn mont_mul(a: u64, b: u64, n: u64, n_neg_inv: u64) -> u64 {
    let t = u128::from(a) * u128::from(b);
    let m = (t as u64).wrapping_mul(n_neg_inv);
    let (sum, carry) = t.overflowing_add(u128::from(m) * u128::from(n));
    let res = (sum >> 64) as u64;
    if carry || res >= n {
        res.wrapping_sub(n)
    } else {
        res
    }
}

/// Montgomery arithmetic modulo an odd `n >= 3`, with `R = 2^64`: the form of `x` is
/// `x R mod n`.
#[derive(Clone, Copy)]
struct Montgomery {
    n: u64,
    neg_inv: u64,
}

impl Montgomery {
    #[inline]
    fn new(n: u64) -> Self {
        Montgomery {
            n,
            neg_inv: mont_neg_inv(n),
        }
    }

    #[inline]
    fn mul(self, a: u64, b: u64) -> u64 {
        mont_mul(a, b, self.n, self.neg_inv)
    }

    /// The form of `b mod n`, for `b < n` when `n < 2^32` and for any `b` above, from
    /// `R mod n` (one 64-bit division). For 2, the base of the thermometer, it is `R + R`
    /// reduced. Below `2^32` the product `b (R mod n)` fits in 64 bits and takes one more
    /// 64-bit division. Above, it is a Montgomery product by `R^2 mod n`, the only 128-bit
    /// remainder left (six Montgomery squarings of the form of 2 also reach `R^2`, but
    /// measured slower); since `b R^2 mod n < R n` for any `b < 2^64`, that product also
    /// reduces `b` modulo `n`.
    #[inline]
    fn form(self, b: u64) -> u64 {
        let n = self.n;
        let one = n.wrapping_neg() % n;
        if b == 2 {
            add_mod(one, one, n)
        } else if n >> 32 == 0 {
            b * one % n
        } else {
            let r2 = (u128::from(one) * u128::from(one) % u128::from(n)) as u64;
            self.mul(b, r2)
        }
    }

    /// `b^e mod n` for `e >= 1` and `b` as in [`Montgomery::form`], by right-to-left
    /// binary powering. The lowest set bit of `e` starts the product, so the form of 1 is
    /// never needed, and no squaring is spent past the top bit.
    #[inline]
    fn pow(self, b: u64, e: u64) -> u64 {
        let mut power = self.form(b);
        let zeros = e.trailing_zeros();
        for _ in 0..zeros {
            power = self.mul(power, power);
        }
        let mut result = power;
        let mut e = (e >> zeros) >> 1;
        while e > 0 {
            power = self.mul(power, power);
            if e & 1 == 1 {
                result = self.mul(result, power);
            }
            e >>= 1;
        }
        // Out of the form: a product by 1.
        self.mul(result, 1)
    }
}

/// Moduli below this, of either parity, take square-and-multiply with Lemire's
/// remainder ([`small_pow`]): it needs no Montgomery form and no Chinese remainder
/// theorem, whose setup costs more than it saves on so few bits.
const POW_SMALL_END: u64 = 1 << 16;

/// `base^n mod n` for `n >= 1`, as Python's `pow(base, n, n)` (zero for `n = 1`).
///
/// A modulus below `POW_SMALL_END` takes `small_pow`. Above, write `n = 2^v m` with
/// `m` odd. An odd modulus (`v = 0`) takes Montgomery powering. An even one is split by
/// the Chinese remainder theorem. Modulo `2^v` the power is 0 for an even base
/// (`n >= v` factors of 2) and 1 for an odd one (`2^v` divides `n`, a multiple of the
/// exponent of the units modulo `2^v`); modulo `m` it takes Montgomery powering. Without
/// the split, an even modulus above `2^32` paid a 128-bit remainder at every step.
pub fn power_residue(n: u64, base: u64) -> Res<u64> {
    if n == 0 {
        return Err(N_BELOW_ONE);
    }
    if n < POW_SMALL_END {
        return Ok(small_residue(n, base));
    }
    let v = n.trailing_zeros();
    let m = n >> v;
    // The base of the Montgomery powering modulo m: base itself for an odd n, base mod m
    // for an even one, where base mod 2^v needs only the parity of base. The powering
    // reduces it when m >= 2^32 (`Montgomery::form`); below, a base past the modulus
    // takes one division.
    let (bm, low) = if v == 0 {
        let b = if base < n || n >> 32 != 0 {
            base
        } else {
            base % n
        };
        if b <= 1 {
            return Ok(b);
        }
        (b, 0)
    } else {
        let low = base & 1;
        if m == 1 {
            return Ok(low);
        }
        let b = if base < m || m >> 32 != 0 {
            base
        } else {
            base % m
        };
        (b, low)
    };
    // The odd modulus, or the odd part of an even one, takes Montgomery powering.
    let mont = Montgomery::new(m);
    let high = if bm <= 1 { bm } else { mont.pow(bm, n) };
    if v == 0 {
        return Ok(high);
    }
    // x = high + m t with t = (low - high) m^(-1) mod 2^v: x = high mod m, x = low mod
    // 2^v, and x <= m - 1 + m (2^v - 1) = n - 1. Here 1 <= v <= 63.
    let mask = (1u64 << v) - 1;
    let t = low
        .wrapping_sub(high)
        .wrapping_mul(mont.neg_inv.wrapping_neg())
        & mask;
    Ok(high + m * t)
}

/// `base^n mod n` for `1 <= n <` [`POW_SMALL_END`], the paths of [`power_residue`] below
/// Montgomery's.
fn small_residue(n: u64, base: u64) -> u64 {
    debug_assert!((1..POW_SMALL_END).contains(&n));
    match n {
        1 => 0,
        // Fermat's little theorem: base^2 = base mod 2.
        2 => base & 1,
        // Fermat's little theorem again, base^3 = base mod 3: the remainder by the
        // constant 3 is a product, with no division instruction.
        3 => base % 3,
        _ => {
            let b = if base < n { base } else { base % n };
            if b <= 1 { b } else { small_pow(b, n, n) }
        }
    }
}

/// `b^e mod n` for `2 <= n < 2^16` and `b < n`, by right-to-left square-and-multiply.
/// Each product is below `2^32`, and its remainder is Lemire's: with
/// `M = ceil(2^64 / n)`, any `x < 2^32` has `x mod n = ((M x mod 2^64) n) >> 64`, two
/// products instead of a division (Lemire, Kaser and Kurz, "Faster remainder by direct
/// computation", 2019).
fn small_pow(b: u64, mut e: u64, n: u64) -> u64 {
    debug_assert!((2..1 << 16).contains(&n) && b < n);
    let magic = u64::MAX / n + 1;
    let reduce = |x: u64| ((u128::from(magic.wrapping_mul(x)) * u128::from(n)) >> 64) as u64;
    let mut power = b;
    let mut result = 1u64;
    while e > 0 {
        if e & 1 == 1 {
            result = reduce(result * power);
        }
        power = reduce(power * power);
        e >>= 1;
    }
    result
}

/// The elements of [`power_residue_batch`] per call of `limb::powmod_batch`, of
/// `ceexp-bigint`, and per task of the pool.
const RESIDUE_CHUNK: usize = 256;

/// `power_residue(n, base)` for every `n` of `ns`, in order.
///
/// The moduli from `POW_SMALL_END` (`2^16`) on take their powers together. An odd one, or
/// the odd part of an even one, goes to `limb::powmod_batch` of `ceexp-bigint`, by chunks of
/// `RESIDUE_CHUNK` (256), whose versions compute several powers at a time; an even one then
/// joins its two residues by the Chinese remainder theorem, as in [`power_residue`]. The
/// other moduli take the paths of [`power_residue`]. The chunks run on the thread pool
/// from `PARALLEL_MIN` elements.
pub fn power_residue_batch(ns: &[u64], base: u64) -> Res<Vec<u64>> {
    if ns.contains(&0) {
        return Err(N_BELOW_ONE);
    }
    let mut out = Vec::new();
    out.try_reserve_exact(ns.len())
        .map_err(|_| KernelError::Alloc)?;
    out.resize(ns.len(), 0);
    fill_chunks(&mut out, RESIDUE_CHUNK, |k, part| {
        let start = k * RESIDUE_CHUNK;
        residues_into(&ns[start..start + part.len()], base, part);
    });
    Ok(out)
}

/// The power residues of `ns`, at most [`RESIDUE_CHUNK`] moduli of at least 1, into `out`,
/// of the same length.
fn residues_into(ns: &[u64], base: u64, out: &mut [u64]) {
    debug_assert!(ns.len() == out.len() && ns.len() <= RESIDUE_CHUNK);
    // The lanes of `powmod_batch`: the place of each modulus in `ns`, its odd part and
    // the exponent, the modulus itself.
    let mut at = [0usize; RESIDUE_CHUNK];
    let mut moduli = [0u64; RESIDUE_CHUNK];
    let mut exps = [0u64; RESIDUE_CHUNK];
    let mut lanes = 0;
    for (i, (&n, slot)) in ns.iter().zip(out.iter_mut()).enumerate() {
        if n < POW_SMALL_END {
            *slot = small_residue(n, base);
            continue;
        }
        let m = n >> n.trailing_zeros();
        if m == 1 {
            // n = 2^v: base^n mod 2^v needs only the parity of base, as in power_residue.
            *slot = base & 1;
            continue;
        }
        at[lanes] = i;
        moduli[lanes] = m;
        exps[lanes] = n;
        lanes += 1;
    }
    let mut highs = [0u64; RESIDUE_CHUNK];
    limb::powmod_batch(&mut highs[..lanes], base, &exps[..lanes], &moduli[..lanes]);
    for ((&i, &m), &high) in at[..lanes]
        .iter()
        .zip(&moduli[..lanes])
        .zip(&highs[..lanes])
    {
        let v = ns[i].trailing_zeros();
        out[i] = if v == 0 {
            high
        } else {
            // x = high + m t with t = (low - high) m^(-1) mod 2^v, as in power_residue.
            let mask = (1u64 << v) - 1;
            let t = (base & 1)
                .wrapping_sub(high)
                .wrapping_mul(inverse_mod_2_64(m))
                & mask;
            high + m * t
        };
    }
}

// ---------------------------------------------------------------------------
// Radicals
// ---------------------------------------------------------------------------

/// The primes below 2^8, tried by division before Miller-Rabin and Pollard-Brent.
const TRIAL_PRIMES: [u64; 54] = [
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
    101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193,
    197, 199, 211, 223, 227, 229, 233, 239, 241, 251,
];

/// The odd primes of [`TRIAL_PRIMES`], each with its inverse modulo `2^64` and the greatest
/// quotient `(2^64 - 1) / p`: `p` divides `m` exactly when `m` times the inverse, modulo
/// `2^64`, is at most that quotient, and the product is then `m / p` (Granlund and
/// Montgomery, 1994). A product and a comparison stand for a division (#348).
const TRIAL_ODD_PRIMES: [(u64, u64, u64); 53] = {
    let mut table = [(0, 0, 0); 53];
    let mut i = 0;
    while i < 53 {
        let p = TRIAL_PRIMES[i + 1];
        table[i] = (p, inverse_mod_2_64(p), u64::MAX / p);
        i += 1;
    }
    table
};

/// Divides the primes below 256 out of `m >= 1`, in increasing order, while the square of
/// the next one is at most what is left, and calls `found` with each one that divides `m`.
/// Returns what is left: 1, a prime, or a number with no prime factor below 257.
fn divide_out_trial_primes(mut m: u64, mut found: impl FnMut(u64)) -> u64 {
    if m & 1 == 0 {
        found(2);
        m >>= m.trailing_zeros();
    }
    for &(p, inverse, most) in &TRIAL_ODD_PRIMES {
        if p * p > m {
            break;
        }
        let mut quotient = m.wrapping_mul(inverse);
        if quotient <= most {
            found(p);
            while quotient <= most {
                m = quotient;
                quotient = m.wrapping_mul(inverse);
            }
        }
    }
    m
}

/// A factor `1 < d < n` of the composite `n` by Pollard's rho with Brent's cycle search
/// and the polynomial `x^2 + c`, or None when this `c` fails.
fn brent(n: u64, c: u64) -> Option<u64> {
    const STEP: u64 = 128;
    let f = |x: u64| add_mod(mul_mod(x, x, n), c, n);
    let (mut x, mut y, mut ys) = (0, 2 % n, 0);
    let (mut q, mut g, mut r) = (1, 1, 1u64);
    while g == 1 {
        x = y;
        for _ in 0..r {
            y = f(y);
        }
        let mut k = 0;
        while k < r && g == 1 {
            ys = y;
            for _ in 0..STEP.min(r - k) {
                y = f(y);
                q = mul_mod(q, x.abs_diff(y), n);
            }
            g = gcd(q, n);
            k += STEP;
        }
        r <<= 1;
    }
    if g == n {
        // The batch overshot the collision: retrace it one step at a time.
        loop {
            ys = f(ys);
            g = gcd(x.abs_diff(ys), n);
            if g > 1 {
                break;
            }
        }
    }
    (g != n).then_some(g)
}

/// Pushes the prime factors of `n >= 1` (with repetitions, in no order) to `out`. The
/// factors of `n` are all above the trial primes.
fn push_large_prime_factors(n: u64, out: &mut Vec<u64>) {
    if n == 1 {
        return;
    }
    if is_prime_u64(n) {
        out.push(n);
        return;
    }
    push_composite_prime_factors(n, out);
}

/// [`push_large_prime_factors`] for an `n` already known to be composite, which it does not
/// test again (#348).
fn push_composite_prime_factors(n: u64, out: &mut Vec<u64>) {
    let root = n.isqrt();
    if root * root == n {
        push_large_prime_factors(root, out);
        push_large_prime_factors(root, out);
        return;
    }
    // A composite n has a factor for some c; the radical does not depend on which.
    let d = (1..).find_map(|c| brent(n, c)).unwrap_or(n);
    push_large_prime_factors(d, out);
    push_large_prime_factors(n / d, out);
}

/// The distinct prime factors of `n >= 1`, in increasing order.
pub fn distinct_prime_factors(n: u64) -> Res<Vec<u64>> {
    if n == 0 {
        return Err(N_BELOW_ONE);
    }
    let mut primes = Vec::new();
    let m = divide_out_trial_primes(n, |p| primes.push(p));
    if m > 1 {
        if m < 257 * 257 {
            // No prime factor below 257, and below 257^2: m is prime.
            primes.push(m);
        } else {
            let mut large = Vec::new();
            push_large_prime_factors(m, &mut large);
            large.sort_unstable();
            large.dedup();
            primes.extend(large);
        }
    }
    Ok(primes)
}

/// The radical of `n >= 1`, the product of its distinct prime factors, as `rad(n)`.
///
/// The trial division of [`distinct_prime_factors`], multiplying the primes as it finds
/// them: no vector is allocated unless a part of at least `257^2` is composite, and that
/// part is tested for primality once (#348).
pub fn rad(n: u64) -> Res<u64> {
    if n == 0 {
        return Err(KernelError::InvalidArgument("rad(n) requires n >= 1"));
    }
    // A product of distinct prime factors of n is at most n.
    let mut radical = 1;
    let m = divide_out_trial_primes(n, |p| radical *= p);
    if m > 1 {
        if m < 257 * 257 || is_prime_u64(m) {
            // No prime factor below 257, and below 257^2 or prime: m is prime.
            radical *= m;
        } else {
            let mut large = Vec::new();
            push_composite_prime_factors(m, &mut large);
            large.sort_unstable();
            large.dedup();
            radical *= large.into_iter().product::<u64>();
        }
    }
    Ok(radical)
}

/// `rad(a * b)` for `a, b >= 1`, as `lcm(rad(a), rad(b))`: the product of the primes
/// that divide `a` or `b`. It exceeds `u64` only when `a * b` does.
pub fn rad_lcm(a: u64, b: u64) -> Res<u128> {
    let (ra, rb) = (rad(a)?, rad(b)?);
    Ok(u128::from(ra / gcd(ra, rb)) * u128::from(rb))
}

/// `rad(n)` for every `n` of `ns`, in order.
///
/// A dense batch (its values close together, as in a window of a range or a sequence a
/// few dozen numbers apart) takes a sieve of the span from its least to its greatest
/// value, by windows; any other batch factors each value. Both give the same radicals.
pub fn rad_batch(ns: &[u64]) -> Res<Vec<u64>> {
    match rad_sieve_span(ns) {
        Some(span) => rad_sieve(ns, span),
        None => map_batch(ns, rad),
    }
}

/// `rad_lcm(a, b)` for the pairs of `a` and `b`, in order; the slices have one length.
pub fn rad_lcm_batch(a: &[u64], b: &[u64]) -> Res<Vec<u128>> {
    if a.len() != b.len() {
        return Err(KernelError::InvalidArgument(
            "the two batches differ in length",
        ));
    }
    let pairs: Vec<(u64, u64)> = a.iter().copied().zip(b.iter().copied()).collect();
    map_batch(&pairs, |(x, y)| rad_lcm(x, y))
}

// ---------------------------------------------------------------------------
// The radicals of a dense batch: a sieve by windows
// ---------------------------------------------------------------------------

/// Batches shorter than this factor each value.
const RAD_SIEVE_MIN: usize = tuned(option_env!("CEEXP_TUNE_RAD_SIEVE_MIN"), 4, 1, 16_384);

/// The sieve runs only when the span from the least to the greatest value of the batch
/// holds at most this many numbers per value of the batch. The sieve goes over the span
/// of a sparse batch one window at a time, so that its memory does not grow with the
/// span.
// Range radical sieve threshold (non-personal workshop alias: "Criba deslizante").
const RAD_SIEVE_SPREAD: u64 = tuned(option_env!("CEEXP_TUNE_RAD_SIEVE_SPREAD"), 32, 1, 4096) as u64;
/// A batch whose greatest value is below `257^2`, which trial division by the primes below
/// 256 factors alone, takes the sieve only from this many values on: shorter, it factors
/// its values one at a time faster than any sieve pays its fixed costs (#348).
const RAD_SMALL_MIN: usize = 64;

/// ... and, past [`RAD_BASE_SPREAD`] numbers per value, a mean gap between consecutive
/// values at most the greatest value shifted right by this many bits: smaller values,
/// whose trial division by the primes below 256 leaves no large part to test, factor
/// faster one at a time than the sieve goes over so many numbers per value (#348).
const RAD_SPREAD_SHIFT: u32 = 16;

/// ... and when the square root of the greatest value is at most this many times the
/// length of the batch. This is the bound of `4.0.0`, calibrated when every batch was
/// sieved up to that root (#309); since #348 a sparse batch is sieved only up to the cube
/// root.
const RAD_SIEVE_ROOT: u64 = 512;

/// ... and at most this bound. The greatest value then lies below `2^49`, and its cube
/// root is at most `2^16`, so that a window of [`RAD_WINDOW_PER_PRIME`] numbers per prime
/// up to it stays within [`RAD_WINDOW`].
const RAD_SIEVE_ROOT_MAX: u64 = 1 << 24;

/// Numbers per window of the sieve, at most: the radicals of a window and the parts of
/// its numbers still to factor, 16 bytes per number, take at most 1 MiB, whatever the
/// span. A batch on the calling thread takes windows this long, or as long as its span.
const RAD_WINDOW: usize = 1 << 16;

/// Numbers per segment of a window: the radicals and the parts still to factor of a
/// segment, 16 bytes per number, stay in the level-2 cache. The odd primes up to this
/// bound, and their powers, sieve one segment at a time.
const RAD_SEGMENT: usize = 1 << 13;

/// A batch on the thread pool is sieved in windows of at least this many numbers ...
const RAD_WINDOW_MIN: usize = 1 << 11;

/// ... and of at least this many numbers per sieving prime: each window pays one
/// division per prime, and per power of a small prime, to find its first multiple. A run
/// of consecutive numbers sieves up to the square root of its greatest number only when
/// its windows can hold this many numbers per prime up to that root ([`rad_runs`]).
const RAD_WINDOW_PER_PRIME: usize = 8;

/// A power of a small prime takes a pass of its own over a window while the power before
/// it is at most the length of the window over this: each pass pays one division to find
/// its first multiple, and a power with fewer multiples than that leaves its division to
/// the last pass of the prime ([`rad_part`]).
const RAD_POWER_PASS: u64 = 16;

/// The spread of `4.0.0`: a batch whose span holds at most this many numbers per value
/// takes the sieve whatever the size of its values. In any order other than increasing,
/// such a batch takes the radicals of its whole span as `4.0.0` did, at most this many
/// times the memory of its own radicals: grouping its values by windows costs it more
/// than that table.
const RAD_BASE_SPREAD: u64 = 8;

/// The span of a batch that the sieve takes: its least and greatest values, and whether
/// the batch is in strictly increasing order, as a range or a sequence is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct SieveSpan {
    lo: u64,
    hi: u64,
    increasing: bool,
}

/// The span of `ns` when the sieve computes its radicals faster than one factorization
/// per value: `ns` holds at least [`RAD_SIEVE_MIN`] values ([`RAD_SMALL_MIN`] if they are
/// all below `257^2`), none of them zero, and its span and the square root of its greatest
/// value are small next to its length. The span
/// may hold [`RAD_BASE_SPREAD`] numbers per value, and up to [`RAD_SIEVE_SPREAD`] when the
/// greatest value is at least `2^16` times the mean gap between consecutive values.
fn rad_sieve_span(ns: &[u64]) -> Option<SieveSpan> {
    if ns.len() < RAD_SIEVE_MIN {
        return None;
    }
    // A batch in increasing order has its least and greatest values at its ends: the pass
    // that tells the order stands for the one that would look for them.
    let increasing = ns.is_sorted_by(|a, b| a < b);
    let (lo, hi) = match (ns.first(), ns.last()) {
        (Some(&lo), Some(&hi)) if increasing => (lo, hi),
        _ => ns
            .iter()
            .fold((u64::MAX, 0), |(lo, hi), &n| (lo.min(n), hi.max(n))),
    };
    // A zero fails the batch on the path of one factorization per value. A batch in any
    // other order than increasing keeps the position of each value in 32 bits: a longer
    // one (of 32 GiB) factors each value, from `rad_batch`, whose only call of that path
    // the compiler then inlines.
    if !increasing && u32::try_from(ns.len()).is_err() {
        return None;
    }
    if hi < 257 * 257 && ns.len() < RAD_SMALL_MIN {
        return None;
    }
    let len = u64::try_from(ns.len()).ok()?;
    // Within the spread of 4.0.0; or within RAD_SIEVE_SPREAD, with values at least 2^16
    // times the mean gap between them, len - 1 gaps over the span.
    let base = (hi - lo) / RAD_BASE_SPREAD.min(RAD_SIEVE_SPREAD) < len;
    let wide = (hi - lo) / RAD_SIEVE_SPREAD < len
        && hi - lo <= (len - 1).saturating_mul(hi >> RAD_SPREAD_SHIFT);
    let root = hi.isqrt();
    (lo >= 1 && (base || wide) && root / RAD_SIEVE_ROOT < len && root <= RAD_SIEVE_ROOT_MAX)
        .then_some(SieveSpan { lo, hi, increasing })
}

/// `rad(n)` for the values `n` of `ns`, whose span `span` the sieve takes
/// ([`rad_sieve_span`]).
///
/// A batch of consecutive numbers in increasing order takes the radicals of its span in
/// place ([`rad_runs`]), and so does a batch in any other order whose span holds at most
/// [`RAD_BASE_SPREAD`] numbers per value, which then reads the radicals of its values
/// from those of the span: the two paths of `4.0.0`.
///
/// Any other batch is sieved one window of numbers at a time, up to the cube root of its
/// greatest value. A batch in increasing order is cut where its values reach a window
/// above the first value of the current window, without a pass over them; one in any
/// other order is first grouped by windows of numbers from its least value, with a
/// counting sort that keeps the position of each value. Each window then sieves the
/// numbers from its least value to its greatest and replaces each value by its radical
/// ([`rad_in_window`]), and a window that holds no value is skipped. Besides the radicals,
/// the sieve then takes the memory of the windows in progress, one per thread, and of
/// their bounds, whatever the span; grouping a batch in any other order takes 12 bytes
/// per value more, for its values and their positions.
fn rad_sieve(ns: &[u64], span: SieveSpan) -> Res<Vec<u64>> {
    let SieveSpan { lo, hi, increasing } = span;
    // lo >= 1, so the count of numbers of the span fits in u64; it is below
    // RAD_SIEVE_SPREAD times the length of the batch, so it fits in usize.
    let numbers = usize::try_from(hi - lo)
        .ok()
        .and_then(|d| d.checked_add(1))
        .ok_or(KernelError::Alloc)?;
    let len = ns.len();
    // A batch shorter than PARALLEL_MIN stays on the calling thread, as on the path of one
    // factorization per value (contract version 9, Threads).
    let parallel = len >= crate::threads::PARALLEL_MIN;
    if increasing && numbers == len {
        let mut radicals = filled(len, 0u64)?;
        rad_runs(lo, &mut radicals, parallel)?;
        return Ok(radicals);
    }
    if !increasing && (hi - lo) / RAD_BASE_SPREAD < len as u64 {
        let mut table = filled(numbers, 0u64)?;
        rad_runs(lo, &mut table, parallel)?;
        let mut radicals = Vec::new();
        radicals
            .try_reserve_exact(len)
            .map_err(|_| KernelError::Alloc)?;
        // Every n lies in [lo, hi], so n - lo < numbers and the 0 never comes. Read so, the
        // loop has no branch to a panic, and it reads the table as a slice taken by value:
        // through the vector, with a bounds check, it ran up to 40 % slower (#348).
        let table = table.as_slice();
        radicals.extend(ns.iter().map(move |&n| {
            debug_assert!(n >= lo && n - lo < table.len() as u64);
            table.get((n - lo) as usize).copied().unwrap_or(0)
        }));
        return Ok(radicals);
    }
    let primes = odd_primes_up_to(icbrt(hi))?;
    let window = if parallel {
        RAD_WINDOW_MIN
            .max(primes.len().saturating_mul(RAD_WINDOW_PER_PRIME))
            .min(RAD_WINDOW)
    } else {
        RAD_WINDOW
    };
    if increasing {
        let ends = increasing_windows(ns, numbers, window)?;
        let mut radicals = filled(len, 0u64)?;
        crate::threads::fill_parts(&mut radicals, &ends, |k, out| {
            let start = k.checked_sub(1).map_or(0, |j| ends[j]);
            out.copy_from_slice(&ns[start..start + out.len()]);
            rad_in_window(out, true, &primes);
        });
        return Ok(radicals);
    }
    // The positions of the values take 32 bits ([`rad_sieve_span`]).
    debug_assert!(u32::try_from(len).is_ok());
    let window = window.next_power_of_two();
    let shift = window.trailing_zeros();
    // (hi - lo) >> shift < numbers, which fits in usize.
    let windows = ((hi - lo) >> shift) as usize + 1;
    // The count of values in each window, then where the values of each window start in
    // the order of the sieve, and once they are placed, where they end.
    let mut ends = filled(windows, 0usize)?;
    let mut values = filled(len, 0u64)?;
    let mut positions = filled(len, 0u32)?;
    // The loops below go through slices, which the compiler keeps in registers, rather
    // than through the vectors.
    let (counts, placed, at) = (&mut ends[..], &mut values[..], &mut positions[..]);
    for &n in ns {
        counts[((n - lo) >> shift) as usize] += 1;
    }
    let mut total = 0;
    for end in counts.iter_mut() {
        let count = *end;
        *end = total;
        total += count;
    }
    for (position, &n) in ns.iter().enumerate() {
        let next = &mut counts[((n - lo) >> shift) as usize];
        placed[*next] = n;
        // position < len <= u32::MAX.
        at[*next] = position as u32;
        *next += 1;
    }
    crate::threads::fill_parts(&mut values, &ends, |_, values| {
        rad_in_window(values, false, &primes)
    });
    let mut radicals = filled(len, 0u64)?;
    let out = &mut radicals[..];
    for (&position, &r) in positions.iter().zip(&values) {
        out[position as usize] = r;
    }
    Ok(radicals)
}

/// Where each window of `ns`, in strictly increasing order and with `numbers` numbers in
/// its span, ends: a window takes the values less than `window` numbers above its first
/// value, at most `window` of them, so a search among those finds its end. Each window
/// starts at least `window` numbers above the previous one, hence their count.
fn increasing_windows(ns: &[u64], numbers: usize, window: usize) -> Res<Vec<usize>> {
    let mut ends = Vec::new();
    ends.try_reserve_exact(ns.len().min((numbers - 1) / window + 1))
        .map_err(|_| KernelError::Alloc)?;
    let mut start = 0;
    while let Some(&first) = ns.get(start) {
        let reach = ns.len().min(start + window);
        // The first value passes the test, so every window holds at least one.
        start += ns[start..reach].partition_point(|&n| n - first < window as u64);
        ends.push(start);
    }
    Ok(ends)
}

/// The odd primes up to `bound`, each with its inverse modulo `2^64`; the prime 2 goes by
/// trailing zeros.
fn odd_primes_up_to(bound: u64) -> Res<Vec<(u64, u64)>> {
    Ok(crate::sieve::primes_up_to(bound)?
        .into_iter()
        .skip(1)
        .map(|p| (p, inverse_mod_2_64(p)))
        .collect())
}

/// `len` copies of `value`, or [`KernelError::Alloc`].
fn filled<T: Clone>(len: usize, value: T) -> Res<Vec<T>> {
    let mut v = Vec::new();
    v.try_reserve_exact(len).map_err(|_| KernelError::Alloc)?;
    v.resize(len, value);
    Ok(v)
}

/// The integer cube root of `n`: the greatest `b` with `b^3 <= n`, found bit by bit from
/// the top. For `2^k <= n < 2^(k+1)`, `b < 2^((k+1)/3)`, so its highest bit is at most
/// `floor(k/3)`.
fn icbrt(n: u64) -> u64 {
    let Some(k) = n.checked_ilog2() else {
        return 0;
    };
    let mut b = 0u64;
    for bit in (0..=k / 3).rev() {
        let c = b | 1 << bit;
        if u128::from(c).pow(3) <= u128::from(n) {
            b = c;
        }
    }
    b
}

/// An upper bound on the number of primes up to `x`: `2 x / floor(log2(x))`, rounded
/// down, stays above the `1.25506 x / ln x` of Rosser and Schoenfeld (1962), since
/// `ln x >= ln 2 floor(log2(x))` and `1.25506 / ln 2 < 2`. It decides only how far a sieve
/// goes, never a radical.
fn prime_count_upper(x: u64) -> u64 {
    2 * x / u64::from(x.max(2).ilog2())
}

/// How far the primes that sieve a window go, from its greatest number: up to its square
/// root, past which a number has at most one prime factor, or up to its cube root, past
/// which it has at most two.
#[derive(Clone, Copy)]
enum Root {
    Square,
    Cube,
}

impl Root {
    fn of(self, hi: u64) -> u64 {
        match self {
            // hi < 2^49 within the bounds of the sieve.
            Root::Square => isqrt_below_2_52(hi),
            Root::Cube => icbrt(hi),
        }
    }
}

/// Writes `rad(lo + i)` to `radicals[i]` for every index of `radicals`, which is not
/// empty, where `lo >= 1` and the last number `hi` lies within the bounds of the sieve
/// ([`rad_sieve_span`]), in windows of consecutive numbers; on the thread pool when
/// `parallel`.
///
/// The windows sieve up to the square root of their greatest number when the windows can
/// hold [`RAD_WINDOW_PER_PRIME`] numbers per prime up to the square root of `hi`, as in
/// `4.0.0`: each window pays one division per prime, and the sieve then leaves of each
/// number 1 or a prime. Otherwise they sieve up to the cube root, with fewer primes, and
/// [`rad_of_rest`] finishes the radical of each number.
fn rad_runs(lo: u64, radicals: &mut [u64], parallel: bool) -> Res<()> {
    let numbers = radicals.len();
    let hi = lo + (numbers - 1) as u64;
    // hi < 2^49, and its square root is at most RAD_SIEVE_ROOT_MAX, so the bound fits in
    // usize.
    let square_primes = prime_count_upper(isqrt_below_2_52(hi)) as usize;
    let root = if square_primes.saturating_mul(RAD_WINDOW_PER_PRIME) <= numbers.min(RAD_WINDOW) {
        Root::Square
    } else {
        Root::Cube
    };
    let primes = odd_primes_up_to(root.of(hi))?;
    // Up to the square root, the windows hold that many numbers per prime by the test
    // above; up to the cube root, the bound on the root keeps them within RAD_WINDOW.
    let window = if parallel {
        RAD_WINDOW_MIN
            .max(primes.len().saturating_mul(RAD_WINDOW_PER_PRIME))
            .min(RAD_WINDOW)
    } else {
        numbers
    };
    crate::threads::fill_chunks(radicals, window, |k, out| {
        // k * window < numbers, so the start lies in [lo, hi].
        rad_run(lo + (k * window) as u64, out, root, &primes);
    });
    Ok(())
}

/// Writes `rad(lo + i)` to `rad[i]` for every index of `rad`, where `lo >= 1`, the last
/// number `hi` lies within the bounds of the sieve, and `primes` holds the odd primes up
/// to at least the `root` of `hi`, in increasing order, each with its inverse modulo
/// `2^64`.
fn rad_run(lo: u64, rad: &mut [u64], root: Root, primes: &[(u64, u64)]) {
    let Some(last) = rad.len().checked_sub(1) else {
        return;
    };
    let hi = lo + last as u64;
    let bound = root.of(hi);
    let mut rest = vec![0u64; rad.len()];
    rad_part(lo, rad, &mut rest, primes, bound);
    // bound <= sqrt(hi) < 2^25, so the square fits in u64.
    let square_from = (bound + 1) * (bound + 1);
    if square_from > hi {
        // Up to the square root, what is left of each number is 1 or a prime.
        for (r, &x) in rad.iter_mut().zip(&rest) {
            *r *= x;
        }
    } else {
        for (r, &x) in rad.iter_mut().zip(&rest) {
            *r *= rad_of_rest(x, square_from);
        }
    }
}

/// Replaces each value of `values`, all of them in one window of the sieve and in strictly
/// increasing order if `increasing`, by its radical: [`rad_part`] sieves the numbers from
/// the least value to the greatest up to the cube root of the greatest, and
/// [`rad_of_rest`] finishes the radical of each value from what that sieve leaves of it.
/// Values in increasing order that make a run of consecutive numbers take their radicals
/// in place.
fn rad_in_window(values: &mut [u64], increasing: bool, primes: &[(u64, u64)]) {
    let (Some(&first), Some(&last)) = (values.first(), values.last()) else {
        return;
    };
    let (lo, hi) = if increasing {
        (first, last)
    } else {
        values
            .iter()
            .fold((first, first), |(lo, hi), &n| (lo.min(n), hi.max(n)))
    };
    // hi - lo < RAD_WINDOW, so the count fits in usize.
    let numbers = (hi - lo) as usize + 1;
    if increasing && numbers == values.len() {
        rad_run(lo, values, Root::Cube, primes);
        return;
    }
    let root = icbrt(hi);
    let mut table = vec![0u64; 2 * numbers];
    let (rad, rest) = table.split_at_mut(numbers);
    rad_part(lo, rad, rest, primes, root);
    // root < 2^17, so the square fits in u64.
    let square_from = (root + 1) * (root + 1);
    for n in values.iter_mut() {
        // n - lo < numbers.
        let i = (*n - lo) as usize;
        *n = rad[i] * rad_of_rest(rest[i], square_from);
    }
}

/// The radical of what [`rad_part`] leaves of a number when it sieves up to a bound at
/// least the cube root of the number: 1, a prime, the square of a prime or the product of
/// two distinct primes, all above the bound, where `square_from` is the square of the
/// next integer. Below that square, it is 1 or a prime. From it on, only the square of a
/// prime has a radical other than itself, and that square is odd, so 1 modulo 8.
#[inline]
fn rad_of_rest(x: u64, square_from: u64) -> u64 {
    if x < square_from || x & 7 != 1 {
        return x;
    }
    // x is at most the greatest value, below 2^49 within the bounds of the sieve.
    let root = isqrt_below_2_52(x);
    if root * root == x { root } else { x }
}

/// The integer square root of `x < 2^52`, as [`u64::isqrt`] gives it but faster (#348):
/// the square root in `f64` of `x`, which converts to `f64` exactly, is only a first
/// guess, which the two loops correct to the exact root with products of integers,
/// whatever its rounding. The guess is below `2^27`, so the products stay below `2^64`.
#[inline]
fn isqrt_below_2_52(x: u64) -> u64 {
    debug_assert!(x < 1 << 52);
    let mut root = (x as f64).sqrt() as u64;
    while root * root > x {
        root -= 1;
    }
    while (root + 1) * (root + 1) <= x {
        root += 1;
    }
    root
}

/// The inverse of an odd `p` modulo `2^64`: Newton's iteration doubles the correct low
/// bits of `x p = 1` at each step, from the three that `x = p` already has (`p^2 = 1`
/// modulo 8), so five steps give all 64.
#[inline]
const fn inverse_mod_2_64(p: u64) -> u64 {
    let mut x = p;
    let mut step = 0;
    while step < 5 {
        x = x.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(x)));
        step += 1;
    }
    x
}

/// Sieves the numbers `lo + i` for the indices `i` of `rad` and `rest`, which have one
/// length, where `lo >= 1`, the last number `hi = lo + rad.len() - 1` fits in `u64`,
/// `bound` is at least the cube root of `hi` and at most its square root, and `primes`
/// holds the odd primes up to at least `bound`, in increasing order, each with its inverse
/// modulo `2^64`. Writes to `rad[i]` the product of the primes up to `bound` that divide
/// `lo + i`, and to `rest[i]` what is left of `lo + i` once they are all divided out.
///
/// Every number starts as its odd part (`rest[i]`) and with radical 2 or 1. Each odd prime
/// `p` up to `bound` multiplies the radical of its multiples by `p`, and divides `rest[i]`
/// by `p` once for each power of `p` that divides the number: a product by the inverse of
/// `p` modulo `2^64`, exact because `p` divides `rest[i]` at that point. What is left in
/// `rest[i]` is then 1, a prime, the square of a prime or the product of two distinct
/// primes, all above `bound`: three would exceed `hi`. Above the square root of `hi`, it
/// is 1 or a prime.
///
/// The primes up to [`RAD_SEGMENT`] and their powers go over the window one segment at a
/// time, each pass carrying its next multiple from segment to segment. Each pass pays one
/// division to find its first multiple: a power of a prime takes a pass of its own while
/// the power before it is at most the length of the window over [`RAD_POWER_PASS`], and
/// the last pass of the prime divides out the higher powers, whose multiples are too few
/// in a window to pay for that division. A larger prime has at most a few multiples in a
/// segment: it goes over the whole window at once, and divides each multiple by itself as
/// long as the division is exact ([`divided_out`]).
fn rad_part(lo: u64, rad: &mut [u64], rest: &mut [u64], primes: &[(u64, u64)], bound: u64) {
    let len = rad.len();
    let Some(last) = len.checked_sub(1) else {
        return;
    };
    let hi = lo + last as u64;
    let primes = &primes[..primes.partition_point(|&(p, _)| p <= bound)];
    let small = primes.partition_point(|&(p, _)| p <= RAD_SEGMENT as u64);
    for ((r, x), n) in rad.iter_mut().zip(rest.iter_mut()).zip(lo..=hi) {
        let twos = n.trailing_zeros();
        *x = n >> twos;
        *r = if twos == 0 { 1 } else { 2 };
    }
    // The passes of the small primes: (q, p, inverse of p, first multiple of q at or after
    // the start of the current segment, as an offset from it, whether the pass divides out
    // the higher powers of p), for p and its powers q = p^k up to hi while the previous
    // power is at most the length of the window over RAD_POWER_PASS.
    let dense = len as u64 / RAD_POWER_PASS;
    let mut passes: Vec<(u64, u64, u64, u64, bool)> = Vec::with_capacity(2 * small);
    for &(p, inverse) in &primes[..small] {
        let mut q = p;
        loop {
            let higher = q.checked_mul(p).filter(|&h| h <= hi);
            passes.push((
                q,
                p,
                inverse,
                first_multiple(lo, q),
                higher.is_some() && q > dense,
            ));
            match higher {
                Some(h) if q <= dense => q = h,
                _ => break,
            }
        }
    }
    for (rad, rest) in rad
        .chunks_mut(RAD_SEGMENT)
        .zip(rest.chunks_mut(RAD_SEGMENT))
    {
        let end = rad.len() as u64;
        for &mut (q, p, inverse, ref mut next, divide_out) in passes.iter_mut() {
            // q is p, at most RAD_SEGMENT, or p times a power at most 2^12, so i + q stays
            // far below 2^64.
            let mut i = *next;
            match (q == p, divide_out) {
                (true, false) => {
                    while i < end {
                        rad[i as usize] *= p;
                        rest[i as usize] = rest[i as usize].wrapping_mul(inverse);
                        i += q;
                    }
                }
                (false, false) => {
                    while i < end {
                        rest[i as usize] = rest[i as usize].wrapping_mul(inverse);
                        i += q;
                    }
                }
                (true, true) => {
                    while i < end {
                        let k = i as usize;
                        rad[k] *= p;
                        rest[k] = divided_out(rest[k].wrapping_mul(inverse), p, inverse);
                        i += q;
                    }
                }
                (false, true) => {
                    while i < end {
                        let k = i as usize;
                        rest[k] = divided_out(rest[k].wrapping_mul(inverse), p, inverse);
                        i += q;
                    }
                }
            }
            *next = i - end;
        }
    }
    for &(p, inverse) in &primes[small..] {
        // p <= bound <= sqrt(hi) < 2^32 and i <= last + p, so i never wraps.
        let mut i = first_multiple(lo, p);
        while i <= last as u64 {
            let k = i as usize;
            rad[k] *= p;
            rest[k] = divided_out(rest[k].wrapping_mul(inverse), p, inverse);
            i += p;
        }
    }
}

/// The offset from `lo` of the first multiple of `q` at or after it: one division.
#[inline]
fn first_multiple(lo: u64, q: u64) -> u64 {
    match lo % q {
        0 => 0,
        r => q - r,
    }
}

/// What is left of `x` once every factor `p` of it is divided out, by products with the
/// `inverse` of the odd `p` modulo `2^64`: `x p^(-1) mod 2^64` times `p` stays below
/// `2^64` exactly when `p` divides `x`.
#[inline]
fn divided_out(mut x: u64, p: u64, inverse: u64) -> u64 {
    loop {
        let y = x.wrapping_mul(inverse);
        if y.overflowing_mul(p).1 {
            return x;
        }
        x = y;
    }
}

// ---------------------------------------------------------------------------
// Digits in a base
// ---------------------------------------------------------------------------

/// The digits of `format_in_base`, in upper case.
const DIGITS: &[u8; 36] = b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ";

fn check_base(base: u64) -> Res<()> {
    if (2..=36).contains(&base) {
        Ok(())
    } else {
        Err(KernelError::InvalidArgument(
            "base must be between 2 and 36",
        ))
    }
}

/// The number of base-`base` digits of `n` (one for zero).
pub fn digit_count(mut n: u64, base: u64) -> u64 {
    let mut count = 1;
    while n >= base {
        n /= base;
        count += 1;
    }
    count
}

/// Writes the base-`base` digits of `n` at the end of `buf` and returns where they
/// start. Division by a constant base compiles to a multiplication.
fn write_digits(n: u64, base: u64, buf: &mut [u8; 64]) -> usize {
    fn fill<const B: u64>(mut n: u64, buf: &mut [u8; 64]) -> usize {
        let mut i = buf.len();
        loop {
            i -= 1;
            buf[i] = DIGITS[(n % B) as usize];
            n /= B;
            if n == 0 {
                return i;
            }
        }
    }
    match base {
        2 => fill::<2>(n, buf),
        8 => fill::<8>(n, buf),
        10 => fill::<10>(n, buf),
        16 => fill::<16>(n, buf),
        _ => {
            let mut i = buf.len();
            let mut m = n;
            loop {
                i -= 1;
                buf[i] = DIGITS[(m % base) as usize];
                m /= base;
                if m == 0 {
                    return i;
                }
            }
        }
    }
}

/// The base-`base` digits of `n`, as `format_in_base(n, base)`.
pub fn format_in_base(n: u64, base: u64) -> Res<String> {
    check_base(base)?;
    let mut buf = [0u8; 64];
    let start = write_digits(n, base, &mut buf);
    Ok(buf[start..].iter().map(|&d| char::from(d)).collect())
}

/// Reserves room for `extra` more bytes, refusing what cannot be allocated.
fn reserve(out: &mut Vec<u8>, extra: u64) -> Res<()> {
    let extra = usize::try_from(extra).map_err(|_| KernelError::Alloc)?;
    out.try_reserve(extra).map_err(|_| KernelError::Alloc)
}

fn push_zeros(out: &mut Vec<u8>, count: u64) -> Res<()> {
    reserve(out, count)?;
    // `reserve` checked that count fits in usize.
    out.resize(out.len() + count as usize, b'0');
    Ok(())
}

fn into_string(out: Vec<u8>) -> Res<String> {
    // Every byte is an ASCII digit or letter.
    String::from_utf8(out).map_err(|_| UNSUPPORTED)
}

// Positional zero-padding operators M1, M2, CrossPad & determinant-b padded Mobius scaling
// (Parra positional stretching & Leon scaling law / Estiramiento Posicional de Parra y Ley de Escala de Leon).

/// The digits of `pad_func` (so also of `concat_digits`, `pad_const` and `pad_linear`)
/// and of `cross_pad`: the terms of `values` in base `base`, with `zeros(j)` zeros
/// before term `j >= 2`, cut after `max_terms` terms and at `max_digits` digits.
///
/// `zeros(j)` returns None when its source has run out, which ends the digits as
/// `cross_pad` does. An element of `values` that is an error, and the error of
/// `zeros`, are returned only if the Python loop would reach them.
pub fn pad_digits<V, Z>(
    values: V,
    mut zeros: Z,
    max_terms: Option<u64>,
    max_digits: Option<u64>,
    base: u64,
) -> Res<String>
where
    V: IntoIterator<Item = Res<u64>>,
    Z: FnMut(u64) -> Res<Option<u64>>,
{
    check_base(base)?;
    let mut out: Vec<u8> = Vec::new();
    let mut total: u64 = 0;
    let mut buf = [0u8; 64];
    for (j, value) in (1u64..).zip(values) {
        if max_terms.is_some_and(|m| j > m) {
            break;
        }
        if j >= 2 {
            let Some(count) = zeros(j)? else { break };
            if count > 0 {
                if let Some(limit) = max_digits {
                    if total.saturating_add(count) >= limit {
                        push_zeros(&mut out, limit - total)?;
                        return into_string(out);
                    }
                }
                push_zeros(&mut out, count)?;
                total += count;
            }
        }
        let start = write_digits(value?, base, &mut buf);
        let chunk = &buf[start..];
        let len = chunk.len() as u64;
        if let Some(limit) = max_digits {
            if total + len >= limit {
                // limit - total < len, so the cut lies inside the chunk.
                out.extend_from_slice(&chunk[..(limit - total) as usize]);
                return into_string(out);
            }
        }
        reserve(&mut out, len)?;
        out.extend_from_slice(chunk);
        total += len;
    }
    into_string(out)
}

/// The zeros before term `j >= 2` of `pad_linear`: `start + (j - 2) * step`.
pub fn linear_zeros(start: u64, step: u64, j: u64) -> Res<u64> {
    (j - 2)
        .checked_mul(step)
        .and_then(|z| z.checked_add(start))
        .ok_or(KernelError::Alloc)
}

/// The digits of `staircase_digits(values, terms=terms, base=base)`: `0^(L-1) 1` for each
/// of the first `terms` values, where `L` is the number of digits of the value.
pub fn staircase_digits<V>(values: V, terms: u64, base: u64) -> Res<String>
where
    V: IntoIterator<Item = Res<u64>>,
{
    check_base(base)?;
    let mut out: Vec<u8> = Vec::new();
    for (index, value) in (0u64..).zip(values) {
        if index >= terms {
            break;
        }
        let value = value?;
        if value < 1 {
            // Python raises ValueError here; the bindings hand the call back to it.
            return Err(UNSUPPORTED);
        }
        push_zeros(&mut out, digit_count(value, base) - 1)?;
        out.push(b'1');
    }
    if out.is_empty() {
        return Ok("0".to_owned());
    }
    into_string(out)
}

// Carry-free radical embedding Phi_b(n) & Cantor-set prime splitting (Leon splitting / Escision de Leon).

/// The largest prime factor, and the largest `min_primes`, of `radical_embed_digits`.
/// Beyond them the digits would not fit in memory.
pub const RADICAL_MAX_PRIME: u64 = 1 << 32;
pub const RADICAL_MAX_COUNT: u64 = 1 << 28;

/// The digits of `radical_embed_digits(n, base=base, min_primes=min_primes)`: for the
/// primes `p_1, p_2, ...` up to the largest prime factor of `n` and at least
/// `min_primes` of them, the digits of `p_j` when it divides `n` and as many zeros when
/// it does not.
pub fn radical_embed_digits(n: u64, base: u64, min_primes: u64) -> Res<String> {
    check_base(base)?;
    let support = distinct_prime_factors(n)?;
    let max_p = support.last().copied().unwrap_or(0);
    if max_p > RADICAL_MAX_PRIME || min_primes > RADICAL_MAX_COUNT {
        return Err(KernelError::TooLarge);
    }
    // Size the sieve segments by the last prime needed, so that a small n does not
    // pay for a full segment: p_k < k (ln k + ln ln k) for k >= 6 (Rosser), and
    // p_k <= 11 for k <= 5. The bound only sizes the segments.
    let k = min_primes as f64;
    let p_k = if min_primes >= 6 {
        k * (k.ln() + k.ln().ln())
    } else {
        11.0
    };
    let last_needed = (max_p as f64).max(p_k);
    let segment = ((last_needed / 2.0) as usize).clamp(1, DEFAULT_SEGMENT);
    let mut out: Vec<u8> = Vec::new();
    let mut buf = [0u8; 64];
    let mut divisors = support.iter().copied().peekable();
    let (mut count, mut last) = (0u64, 0u64);
    for p in Primes::with_segment(segment + 1) {
        if last >= max_p && count >= min_primes {
            break;
        }
        let start = write_digits(p, base, &mut buf);
        if divisors.peek() == Some(&p) {
            divisors.next();
            reserve(&mut out, (buf.len() - start) as u64)?;
            out.extend_from_slice(&buf[start..]);
        } else {
            push_zeros(&mut out, (buf.len() - start) as u64)?;
        }
        count += 1;
        last = p;
    }
    if out.is_empty() {
        return Ok("0".to_owned());
    }
    into_string(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Trial division, the algorithm of the Python `rad`.
    fn rad_oracle(n: u64) -> u64 {
        let (mut result, mut m, mut d) = (1u64, n, 2u64);
        while d * d <= m {
            if m % d == 0 {
                result *= d;
                while m % d == 0 {
                    m /= d;
                }
            }
            d += 1;
        }
        if m > 1 { result * m } else { result }
    }

    fn pow_oracle(n: u64, base: u64) -> u64 {
        let m = u128::from(n);
        let (mut result, mut b, mut e) = (1 % m, u128::from(base) % m, n);
        while e > 0 {
            if e & 1 == 1 {
                result = result * b % m;
            }
            b = b * b % m;
            e >>= 1;
        }
        result as u64
    }

    /// A deterministic sequence of u64 values spread over every size.
    fn samples(count: usize) -> Vec<u64> {
        let mut x: u64 = 0x9E37_79B9_7F4A_7C15;
        (0..count)
            .map(|i| {
                x = x
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                let bits = 1 + (i as u32 % 64);
                (x >> (64 - bits)).max(1)
            })
            .collect()
    }

    #[test]
    fn rad_matches_trial_division() {
        for n in 1..=50_000 {
            assert_eq!(rad(n).unwrap(), rad_oracle(n), "rad({n})");
        }
        for n in samples(2_000).into_iter().filter(|&n| n < 1 << 32) {
            assert_eq!(rad(n).unwrap(), rad_oracle(n), "rad({n})");
        }
    }

    /// `rad_batch`, and the sieve forced on the span of `ns`, against one factorization
    /// per value. The paths of a batch in any order also run on a batch in increasing
    /// order.
    fn assert_sieve_matches(ns: &[u64]) {
        let expected: Vec<u64> = ns.iter().map(|&n| rad(n).unwrap()).collect();
        assert_eq!(rad_batch(ns).unwrap(), expected);
        if let (Some(&lo), Some(&hi)) = (ns.iter().min(), ns.iter().max()) {
            let increasing = ns.is_sorted_by(|a, b| a < b);
            for increasing in [false, increasing] {
                let span = SieveSpan { lo, hi, increasing };
                assert_eq!(rad_sieve(ns, span).unwrap(), expected, "{span:?}");
            }
        }
    }

    /// `len` values of `[lo, lo + len)` in a scrambled order, with repetitions.
    fn scrambled(lo: u64, len: u64) -> Vec<u64> {
        let mut x = 0x2545_F491_4F6C_DD1Du64;
        (0..len)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                lo + x % len
            })
            .collect()
    }

    #[test]
    fn the_radical_sieve_matches_one_factorization_per_value() {
        // From 1 across several segments, then shifted windows, one near 2^40.
        let from_one: Vec<u64> = (1..=3 * RAD_SEGMENT as u64 + 5).collect();
        assert_sieve_matches(&from_one);
        assert_sieve_matches(&from_one.iter().rev().copied().collect::<Vec<_>>());
        for (lo, len) in [
            (2u64, 1_000u64),
            (999_999_999_989, 300),
            (1_000_000_000_000, 20_000),
            ((1 << 40) - 5_000, 10_000),
        ] {
            let window: Vec<u64> = (lo..lo + len).collect();
            assert_sieve_matches(&window);
            assert_sieve_matches(&window.iter().rev().copied().collect::<Vec<_>>());
            assert_sieve_matches(&window.iter().step_by(3).copied().collect::<Vec<_>>());
            assert_sieve_matches(&scrambled(lo, len));
        }
        // Batches too short, too sparse, or too high for the sieve.
        assert_eq!(rad_sieve_span(&from_one[..RAD_SIEVE_MIN - 1]), None);
        let sparse: Vec<u64> = (1..=1_000).map(|n| n * (RAD_SIEVE_SPREAD + 1)).collect();
        assert_eq!(rad_sieve_span(&sparse), None);
        // Past RAD_BASE_SPREAD numbers per value, the values must reach 2^16 times the
        // spread: near 10^6, 9 numbers apart but not 16.
        let step = RAD_BASE_SPREAD + 1;
        let small: Vec<u64> = (1..=1_000).map(|n| n * step).collect();
        assert_eq!(rad_sieve_span(&small), None);
        let near: Vec<u64> = (0..1_000).map(|i| 1_000_000 + i * step).collect();
        let long_enough = near.len() >= RAD_SIEVE_MIN;
        assert_eq!(
            rad_sieve_span(&near).is_some(),
            long_enough && step <= RAD_SIEVE_SPREAD
        );
        let wider: Vec<u64> = (0..1_000).map(|i| 1_000_000 + i * 16).collect();
        assert_eq!(rad_sieve_span(&wider), None);
        let within: Vec<u64> = (0..1_000)
            .map(|i| 1_000_000 + i * RAD_BASE_SPREAD)
            .collect();
        assert_eq!(
            rad_sieve_span(&within).is_some(),
            long_enough && RAD_BASE_SPREAD <= RAD_SIEVE_SPREAD
        );
        for ns in [&small, &near, &wider, &within] {
            assert_sieve_matches(ns);
        }
        let top: Vec<u64> = (u64::MAX - 999..=u64::MAX).collect();
        assert_eq!(rad_sieve_span(&top), None);
        assert_eq!(
            rad_batch(&top).unwrap(),
            top.iter().map(|&n| rad(n).unwrap()).collect::<Vec<_>>()
        );
        // Values below 257^2 take the sieve only from RAD_SMALL_MIN values on; from 257^2
        // on, the other conditions decide.
        let below: Vec<u64> = (65_900..65_900 + RAD_SMALL_MIN as u64).collect();
        assert!(below[RAD_SMALL_MIN - 1] < 257 * 257);
        assert_eq!(rad_sieve_span(&below[..RAD_SMALL_MIN - 1]), None);
        assert_eq!(
            rad_sieve_span(&below).is_some(),
            RAD_SMALL_MIN >= RAD_SIEVE_MIN
        );
        let above: Vec<u64> = (257 * 257..257 * 257 + RAD_SMALL_MIN as u64 - 1).collect();
        let root = above[above.len() - 1].isqrt();
        assert_eq!(
            rad_sieve_span(&above).is_some(),
            above.len() >= RAD_SIEVE_MIN && root / RAD_SIEVE_ROOT < above.len() as u64
        );
        for ns in [&below, &above] {
            assert_sieve_matches(ns);
        }
        // A zero fails the batch.
        let mut with_zero = from_one.clone();
        with_zero[100] = 0;
        assert_eq!(rad_sieve_span(&with_zero), None);
        assert!(rad_batch(&with_zero).is_err());
    }

    #[test]
    fn the_inverses_of_the_trial_primes_test_divisibility() {
        for &(p, inverse, most) in &TRIAL_ODD_PRIMES {
            assert_eq!(p.wrapping_mul(inverse), 1, "{p}");
            assert_eq!(most, u64::MAX / p);
            let edges = [
                u64::MAX,
                u64::MAX - 1,
                most * p,
                most * p - 1,
                (most * p).wrapping_add(1),
            ];
            for m in (1..5_000u64).chain(edges) {
                let quotient = m.wrapping_mul(inverse);
                assert_eq!(quotient <= most, m % p == 0, "{m} by {p}");
                if m % p == 0 {
                    assert_eq!(quotient, m / p, "{m} by {p}");
                }
            }
        }
    }

    #[test]
    fn rad_is_the_product_of_the_distinct_prime_factors() {
        let p = 4_294_967_291u64; // largest prime below 2^32
        let q = 65_537u64;
        let mut ns: Vec<u64> = (1..=70_000).collect();
        ns.extend([
            257 * 257,
            257 * 263,
            q * q,
            q * q * q,
            p * q,
            p * p,
            p * 3 * 3,
            (1 << 61) - 1,
            u64::MAX,
            u64::MAX - 58,
            3_215_031_751,
            1 << 63,
            2 * 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29 * 31 * 37 * 41 * 43 * 47,
        ]);
        ns.extend((0..2_000).map(|i| 1_000_000_007 + 2 * i));
        for n in ns {
            let expected: u64 = distinct_prime_factors(n).unwrap().into_iter().product();
            assert_eq!(rad(n).unwrap(), expected, "rad({n})");
        }
        assert!(rad(0).is_err());
    }

    #[test]
    fn the_integer_cube_root_is_exact() {
        for b in (0u64..=1 << 12).chain(2_642_000..=2_642_245) {
            let cube = b * b * b;
            assert_eq!(icbrt(cube), b, "icbrt({cube})");
            if b > 0 {
                assert_eq!(icbrt(cube - 1), b - 1, "icbrt({cube} - 1)");
            }
            if let Some(next) = (b + 1).checked_pow(3) {
                assert_eq!(icbrt(next - 1), b, "icbrt({next} - 1)");
            }
        }
        assert_eq!(icbrt(u64::MAX), 2_642_245);
    }

    #[test]
    fn the_integer_square_root_from_a_guess_is_exact() {
        // Squares, their neighbours and the powers of 2 up to 2^52, where a square root
        // in f64 rounds closest to the next integer.
        for r in (0u64..=1 << 12).chain((1 << 26) - 4_096..1 << 26) {
            for x in [r * r, (r * r).saturating_sub(1), r * r + 1, r * r + 2 * r] {
                assert_eq!(isqrt_below_2_52(x), x.isqrt(), "isqrt({x})");
            }
        }
        for bits in 0..52 {
            let x = 1u64 << bits;
            for x in [x - 1, x, x + 1] {
                assert_eq!(isqrt_below_2_52(x), x.isqrt(), "isqrt({x})");
            }
        }
        for x in samples(20_000).into_iter().map(|x| x >> 12) {
            assert_eq!(isqrt_below_2_52(x), x.isqrt(), "isqrt({x})");
        }
    }

    #[test]
    fn the_sieve_finishes_squares_and_products_of_primes_above_the_cube_root() {
        // For each last number hi, up to the greatest that the sieve meets (its square
        // root at RAD_SIEVE_ROOT_MAX), the primes p < q < r just above its cube root and
        // the greatest multiples of p^2, p q, q^2, p r, r^2 and p up to hi, with their
        // neighbours: the sieve leaves of them a square, a product of two distinct primes
        // or a prime.
        for hi in [
            999_999_999_989u64,
            1_000_000_000_000,
            (1 << 40) + 12_345,
            (1 << 48) + (1 << 25),
        ] {
            let root = icbrt(hi);
            let above: Vec<u64> = (root + 1..).filter(|&p| is_prime_u64(p)).take(3).collect();
            let (p, q, r) = (above[0], above[1], above[2]);
            let mut ns = vec![hi];
            for c in [p * p, p * q, q * q, p * r, r * r, p] {
                let m = hi / c * c;
                ns.extend(
                    [m - 2 * c, m - c, m - 1, m, m + 1]
                        .into_iter()
                        .filter(|&n| n <= hi),
                );
                // A run of consecutive numbers around m, sieved up to the cube root.
                let run: Vec<u64> = (m - 60..=m + 60).filter(|&n| n <= hi).collect();
                assert_sieve_matches(&run);
                assert_sieve_matches(&run.iter().rev().copied().collect::<Vec<_>>());
            }
            assert_sieve_matches(&ns);
            ns.sort_unstable();
            assert_sieve_matches(&ns);
        }
    }

    #[test]
    fn sparse_and_clustered_batches_take_the_sieve() {
        // Sequences up to RAD_SIEVE_SPREAD numbers apart, on the calling thread and on the
        // pool, in increasing, decreasing and mixed order.
        for (lo, len) in [
            (1_000_000_000u64, 700u64),
            (1_000_000_000, 5_000),
            (1_000_000_000_000, 3_000),
            (1 << 40, 10_000),
        ] {
            for step in [2, 9, 17, RAD_SIEVE_SPREAD] {
                let ns: Vec<u64> = (0..len).map(|i| lo + i * step).collect();
                // With the distributed thresholds, every one of them takes the sieve.
                if step <= RAD_SIEVE_SPREAD && ns.len() >= RAD_SIEVE_MIN {
                    assert!(rad_sieve_span(&ns).is_some(), "[{lo}; {len} by {step}]");
                }
                let expected: Vec<u64> = ns.iter().map(|&n| rad(n).unwrap()).collect();
                assert_eq!(rad_batch(&ns).unwrap(), expected, "[{lo}; {len} by {step}]");
                let reversed: Vec<u64> = ns.iter().rev().copied().collect();
                let expected_reversed: Vec<u64> = expected.iter().rev().copied().collect();
                assert_eq!(rad_batch(&reversed).unwrap(), expected_reversed);
                // 7,919 is a prime that divides none of the lengths: a permutation.
                let order: Vec<usize> = (0..len).map(|i| (i * 7_919 % len) as usize).collect();
                let mixed: Vec<u64> = order.iter().map(|&i| ns[i]).collect();
                let expected_mixed: Vec<u64> = order.iter().map(|&i| expected[i]).collect();
                assert_eq!(rad_batch(&mixed).unwrap(), expected_mixed);
            }
        }
        // Two clusters, with the windows between them empty.
        let lo = 1_000_000_000u64;
        let clusters: Vec<u64> = (lo..lo + 2_000).chain(lo + 60_000..lo + 62_000).collect();
        // 4,000 values over 62,000 numbers: 15.5 per value.
        if RAD_SIEVE_SPREAD >= 16 && clusters.len() >= RAD_SIEVE_MIN {
            assert!(rad_sieve_span(&clusters).is_some());
        }
        assert_sieve_matches(&clusters);
        assert_sieve_matches(&clusters.iter().rev().copied().collect::<Vec<_>>());
    }

    #[test]
    fn rad_of_large_factorizations() {
        let p = 4_294_967_291u64; // largest prime below 2^32
        let q = 4_294_967_279u64;
        let cases = [
            (p * q, p * q),
            (65_521 * 65_521 * 65_519, 65_521 * 65_519),
            (18_446_744_073_709_551_557, 18_446_744_073_709_551_557), // largest u64 prime
            (u64::MAX, u64::MAX), // 3 * 5 * 17 * 257 * 641 * 65537 * 6700417
            (1 << 63, 2),
            (3u64.pow(40), 3),
            (1_000_003u64.pow(3), 1_000_003),
            (999_983 * 1_000_003, 999_983 * 1_000_003),
            (561, 561),
            (41_041 * 41_041, 41_041),
            (4_294_967_291 * 4_294_967_291, 4_294_967_291),
        ];
        for (n, expected) in cases {
            assert_eq!(rad(n).unwrap(), expected, "rad({n})");
        }
        assert!(rad(0).is_err());
    }

    #[test]
    fn rad_lcm_is_the_radical_of_the_product() {
        let values = samples(300);
        for pair in values.windows(2) {
            let (a, b) = (pair[0] % 100_000 + 1, pair[1] % 100_000 + 1);
            assert_eq!(rad_lcm(a, b).unwrap(), u128::from(rad_oracle(a * b)));
        }
        assert_eq!(rad_lcm(u64::MAX, u64::MAX).unwrap(), u128::from(u64::MAX));
        assert_eq!(rad_lcm(1 << 40, 3u64.pow(30)).unwrap(), 6);
        // u64::MAX is odd and squarefree, and the largest u64 prime is coprime to 2^32 - 5.
        assert_eq!(rad_lcm(u64::MAX, 2).unwrap(), 2 * u128::from(u64::MAX));
        let (p, q) = (18_446_744_073_709_551_557u64, 4_294_967_291u64);
        assert_eq!(rad_lcm(p, q * q).unwrap(), u128::from(p) * u128::from(q));
    }

    #[test]
    fn power_residues_of_even_moduli_match_pow() {
        // n = 2^v m for every v from 1 to 63, with m = 1 (a power of two) and odd m of every
        // size, against even, odd and large bases, and bases at and past n.
        for v in 1..64u32 {
            for m in [1u64, 3, 5, 7, 255, 65_537, 4_294_967_291, u64::MAX >> 1] {
                let Some(n) = m.checked_mul(1u64 << v) else {
                    continue;
                };
                for base in [
                    2,
                    3,
                    4,
                    6,
                    7,
                    10,
                    m,
                    m + 1,
                    n - 1,
                    n,
                    n + 1,
                    u64::MAX - 1,
                    u64::MAX,
                ] {
                    assert_eq!(
                        power_residue(n, base).unwrap(),
                        pow_oracle(n, base),
                        "{base}^{n} mod {n}"
                    );
                }
            }
        }
    }

    #[test]
    fn power_residues_match_pow_around_the_small_moduli() {
        // Both sides of POW_SMALL_END, both parities, bases below, at and past n.
        for n in POW_SMALL_END - 700..=POW_SMALL_END + 700 {
            for base in [2, 3, 10, 65_535, n - 1, n, n + 1, 2 * n + 3, u64::MAX] {
                assert_eq!(
                    power_residue(n, base).unwrap(),
                    pow_oracle(n, base),
                    "{base}^{n} mod {n}"
                );
            }
        }
    }

    #[test]
    fn power_residue_matches_pow() {
        for n in 1..=3_000 {
            for base in [1, 2, 3, 10, 255, n, n + 1, u64::MAX] {
                assert_eq!(
                    power_residue(n, base).unwrap(),
                    pow_oracle(n, base),
                    "{base}^{n} mod {n}"
                );
            }
        }
        let values = samples(3_000);
        for pair in values.windows(2) {
            assert_eq!(
                power_residue(pair[0], pair[1]).unwrap(),
                pow_oracle(pair[0], pair[1])
            );
        }
        assert_eq!(power_residue(1, 7).unwrap(), 0);
        assert!(power_residue(0, 2).is_err());
    }

    /// The batch path against the oracle: moduli on both sides of `POW_SMALL_END` and of
    /// `2^52`; powers of 2 times odd parts from 1 to `2^52 - 1`, whose Montgomery modulus
    /// may be 3; moduli up to `u64::MAX`; over batches of a few chunks, and bases below, at
    /// and above the moduli.
    #[test]
    fn batches_match_the_oracle_on_every_path() {
        let mut ns: Vec<u64> = Vec::new();
        for v in 0..64 {
            for m in [1u64, 3, 5, 7, 65_537, (1 << 52) - 1] {
                let n = m << v;
                if n >> v == m {
                    ns.push(n);
                }
            }
        }
        ns.extend(POW_SMALL_END - 40..POW_SMALL_END + 40);
        ns.extend((1u64 << 52) - 40..(1 << 52) + 40);
        ns.extend(u64::MAX - 80..=u64::MAX);
        ns.extend(1..40);
        ns.extend(samples(700));
        // Whole chunks of large moduli, odd and even, every one a lane of `powmod_batch`:
        // the groups of its vector versions, and lanes past the last of them.
        ns.extend((1u64 << 40) + 1..=(1 << 40) + 600);
        assert!(ns.len() > 3 * RESIDUE_CHUNK);
        for base in [0, 1, 2, 3, 10, 65_535, 1 << 52, u64::MAX - 1, u64::MAX] {
            let residues = power_residue_batch(&ns, base).unwrap();
            for (&n, &r) in ns.iter().zip(&residues) {
                assert_eq!(r, pow_oracle(n, base), "{base}^{n} mod {n}");
            }
        }
        for n in [
            65_537,
            (1 << 40) + 1,
            (1 << 52) - 1,
            (1 << 52) + 1,
            u64::MAX - 1,
            u64::MAX,
        ] {
            for base in [n - 1, n, n.wrapping_add(1)] {
                let residues = power_residue_batch(&[n; 9], base).unwrap();
                assert!(
                    residues.iter().all(|&r| r == pow_oracle(n, base)),
                    "{base}^{n} mod {n}"
                );
            }
        }
    }

    #[test]
    fn batches_match_the_scalars() {
        let ns = samples(5_000);
        let rads = rad_batch(&ns).unwrap();
        let residues = power_residue_batch(&ns, 10).unwrap();
        for (i, &n) in ns.iter().enumerate() {
            assert_eq!(rads[i], rad(n).unwrap());
            assert_eq!(residues[i], power_residue(n, 10).unwrap());
        }
        let half = ns.len() / 2;
        let lcms = rad_lcm_batch(&ns[..half], &ns[half..2 * half]).unwrap();
        for i in 0..half {
            assert_eq!(lcms[i], rad_lcm(ns[i], ns[half + i]).unwrap());
        }
        assert!(rad_batch(&[3, 0, 5]).is_err());
        assert!(rad_lcm_batch(&[1], &[]).is_err());
    }

    fn format_oracle(mut n: u64, base: u64) -> String {
        if n == 0 {
            return "0".to_owned();
        }
        let mut digits = Vec::new();
        while n > 0 {
            digits.push(char::from(DIGITS[(n % base) as usize]));
            n /= base;
        }
        digits.iter().rev().collect()
    }

    #[test]
    fn digits_in_every_base() {
        let mut values = samples(500);
        values.extend([0, 1, 9, 10, 35, 36, u64::MAX]);
        for base in 2..=36 {
            for &n in &values {
                let expected = format_oracle(n, base);
                assert_eq!(format_in_base(n, base).unwrap(), expected);
                assert_eq!(digit_count(n, base), expected.len() as u64);
            }
        }
        assert!(format_in_base(5, 1).is_err());
        assert!(format_in_base(5, 37).is_err());
    }

    /// A rule for the zeros before term `j`, None once the zeros run out.
    type Gap<'a> = &'a dyn Fn(u64) -> Option<u64>;

    /// The Python loop of pad_func and cross_pad, on strings.
    fn pad_oracle(
        values: &[u64],
        zeros: Gap,
        max_terms: Option<u64>,
        max_digits: Option<u64>,
        base: u64,
    ) -> String {
        let mut parts = String::new();
        for (j, &v) in (1u64..).zip(values) {
            if max_terms.is_some_and(|m| j > m) {
                break;
            }
            if j >= 2 {
                let Some(z) = zeros(j) else { break };
                if z > 0 {
                    if let Some(limit) = max_digits {
                        if parts.len() as u64 + z >= limit {
                            let n = (limit - parts.len() as u64) as usize;
                            parts.push_str(&"0".repeat(n));
                            return parts;
                        }
                    }
                    parts.push_str(&"0".repeat(z as usize));
                }
            }
            let chunk = format_oracle(v, base);
            if let Some(limit) = max_digits {
                if parts.len() as u64 + chunk.len() as u64 >= limit {
                    let n = (limit - parts.len() as u64) as usize;
                    parts.push_str(&chunk[..n]);
                    return parts;
                }
            }
            parts.push_str(&chunk);
        }
        parts
    }

    #[test]
    fn padded_concatenations_match_the_python_loop() {
        let values: Vec<u64> = (1..=40).chain([255, 4096, u64::MAX]).collect();
        let gaps: [(&str, Gap); 4] = [
            ("M0", &|_| Some(0)),
            ("M1", &|_| Some(2)),
            ("M2", &|j| Some(j)),
            ("cross", &|j| (j < 30).then_some(j % 4)),
        ];
        for (name, gap) in gaps {
            for base in [2, 10, 16, 36] {
                for max_terms in [None, Some(0), Some(1), Some(7), Some(100)] {
                    for max_digits in [None, Some(0), Some(1), Some(5), Some(37), Some(10_000)] {
                        let got = pad_digits(
                            values.iter().map(|&v| Ok(v)),
                            |j| Ok(gap(j)),
                            max_terms,
                            max_digits,
                            base,
                        )
                        .unwrap();
                        let expected = pad_oracle(&values, gap, max_terms, max_digits, base);
                        assert_eq!(
                            got, expected,
                            "{name} base {base} {max_terms:?} {max_digits:?}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn unsupported_elements_matter_only_when_reached() {
        let values = [Ok(1), Ok(2), Err(UNSUPPORTED)];
        let cut = pad_digits(values, |_| Ok(Some(0)), Some(2), None, 10).unwrap();
        assert_eq!(cut, "12");
        assert!(pad_digits(values, |_| Ok(Some(0)), None, None, 10).is_err());
        // The zeros before the third term reach the digit limit first.
        let zeros_first = pad_digits(values, |_| Ok(Some(5)), None, Some(8), 10).unwrap();
        assert_eq!(zeros_first, "10000020");
        assert_eq!(linear_zeros(2, 1, 5).unwrap(), 5);
        assert!(linear_zeros(1, u64::MAX, 4).is_err());
    }

    #[test]
    fn staircase_matches_its_definition() {
        let values: Vec<Res<u64>> = [1u64, 9, 10, 99, 100, 12_345]
            .iter()
            .map(|&v| Ok(v))
            .collect();
        assert_eq!(
            staircase_digits(values.clone(), 32, 10).unwrap(),
            "11010100100001"
        );
        assert_eq!(staircase_digits(values.clone(), 2, 10).unwrap(), "11");
        assert_eq!(staircase_digits(values.clone(), 0, 10).unwrap(), "0");
        assert_eq!(staircase_digits(values, 3, 2).unwrap(), "100010001");
        assert!(staircase_digits([Ok(0)], 3, 10).is_err());
        assert_eq!(staircase_digits([Ok(0)], 0, 10).unwrap(), "0");
    }

    /// The Python loop of radical_embed_digits.
    fn radical_oracle(n: u64, base: u64, min_primes: u64) -> String {
        let support: Vec<u64> = (2..=n).filter(|&p| n % p == 0 && is_prime_u64(p)).collect();
        let max_p = support.last().copied().unwrap_or(0);
        let mut primes: Vec<u64> = Vec::new();
        let mut cand = 2;
        while primes.last().copied().unwrap_or(0) < max_p || (primes.len() as u64) < min_primes {
            if is_prime_u64(cand) {
                primes.push(cand);
            }
            cand += 1;
        }
        let parts: String = primes
            .iter()
            .map(|&p| {
                let s = format_oracle(p, base);
                if support.contains(&p) {
                    s
                } else {
                    "0".repeat(s.len())
                }
            })
            .collect();
        if parts.is_empty() {
            "0".to_owned()
        } else {
            parts
        }
    }

    #[test]
    fn radical_embedding_matches_the_python_loop() {
        for n in 1..=400 {
            for base in [2, 10, 16] {
                for min_primes in [0, 1, 5, 30] {
                    assert_eq!(
                        radical_embed_digits(n, base, min_primes).unwrap(),
                        radical_oracle(n, base, min_primes),
                        "Phi_{base}({n}), min_primes {min_primes}"
                    );
                }
            }
        }
        assert_eq!(radical_embed_digits(1, 10, 0).unwrap(), "0");
        assert_eq!(radical_embed_digits(10, 10, 0).unwrap(), "205");
        assert!(radical_embed_digits(0, 10, 0).is_err());
        assert!(radical_embed_digits(4_294_967_311, 10, 0).is_err()); // prime above 2^32
    }
}
