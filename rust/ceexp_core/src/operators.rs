//! Kernels of `ceexp.operators` (contract version 9): radicals, modular power residues,
//! digits in a base, the zero-padded concatenations and the radical embedding.
//!
//! Every function returns what the Python code of `ceexp.operators` returns for the same
//! arguments. The batches return the same values with and without the `parallel`
//! feature, which only spreads them over the thread pool of [`crate::threads`].

use crate::KernelError;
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

/// The elements of [`power_residue_batch`] per call of `ceexp_asm::powmod_batch`, and per
/// task of the pool.
const RESIDUE_CHUNK: usize = 256;

/// `power_residue(n, base)` for every `n` of `ns`, in order.
///
/// The moduli from [`POW_SMALL_END`] on take their powers together. An odd one, or the
/// odd part of an even one, goes to `ceexp_asm::powmod_batch`, by chunks of
/// [`RESIDUE_CHUNK`], whose versions compute several powers at a time; an even one then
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
    ceexp_asm::powmod_batch(&mut highs[..lanes], base, &exps[..lanes], &moduli[..lanes]);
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
    let mut m = n;
    for p in TRIAL_PRIMES {
        if p * p > m {
            break;
        }
        if m % p == 0 {
            primes.push(p);
            while m % p == 0 {
                m /= p;
            }
        }
    }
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
pub fn rad(n: u64) -> Res<u64> {
    if n == 0 {
        return Err(KernelError::InvalidArgument("rad(n) requires n >= 1"));
    }
    // A product of distinct factors of n is at most n.
    Ok(distinct_prime_factors(n)?.into_iter().product())
}

/// `rad(a * b)` for `a, b >= 1`, as `lcm(rad(a), rad(b))`: the product of the primes
/// that divide `a` or `b`. It exceeds `u64` only when `a * b` does.
pub fn rad_lcm(a: u64, b: u64) -> Res<u128> {
    let (ra, rb) = (rad(a)?, rad(b)?);
    Ok(u128::from(ra / gcd(ra, rb)) * u128::from(rb))
}

/// `rad(n)` for every `n` of `ns`, in order.
///
/// A dense batch (its values close together, as in a window of a range) takes a
/// segmented sieve of the span from its least to its greatest value; any other batch
/// factors each value. Both give the same radicals.
pub fn rad_batch(ns: &[u64]) -> Res<Vec<u64>> {
    match rad_sieve_span(ns) {
        Some((lo, hi)) => rad_sieve(ns, lo, hi),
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
// The radicals of a dense batch: a segmented sieve
// ---------------------------------------------------------------------------

/// Batches shorter than this factor each value.
const RAD_SIEVE_MIN: usize = tuned(option_env!("CEEXP_TUNE_RAD_SIEVE_MIN"), 4, 1, 16_384);

/// The sieve runs only when the span from the least to the greatest value of the batch
/// holds at most this many numbers per value of the batch.
// Range radical sieve threshold (non-personal workshop alias: "Criba deslizante").
const RAD_SIEVE_SPREAD: u64 = tuned(option_env!("CEEXP_TUNE_RAD_SIEVE_SPREAD"), 8, 1, 4096) as u64;

/// ... and when the square root of the greatest value is at most this many times the
/// length of the batch: the sieve first lists the primes up to that root, and each part of
/// the span pays one division per prime.
const RAD_SIEVE_ROOT: u64 = 512;

/// ... and at most this bound, which keeps the list of primes under about 26 MB (the
/// 1,077,870 odd primes below `2^24`, with their inverses).
const RAD_SIEVE_ROOT_MAX: u64 = 1 << 24;

/// Numbers per segment of the sieve: the radicals and the odd parts still to factor of a
/// segment, 16 bytes per number, stay in the level-2 cache. The odd primes up to this
/// bound, and their powers, sieve one segment at a time.
const RAD_SEGMENT: usize = 1 << 13;

/// The span is cut into parts that the thread pool sieves in parallel, each of at least
/// this many numbers ...
const RAD_PART_MIN: usize = 1 << 11;

/// ... and of at least this many numbers per sieving prime: each part pays one division
/// per prime to find its first multiple.
const RAD_PART_PER_PRIME: usize = 8;

/// The span `[min, max]` of `ns` when the sieve computes its radicals faster than one
/// factorization per value: `ns` holds at least [`RAD_SIEVE_MIN`] values, none of them
/// zero, and its span and the square root of its greatest value are small next to its
/// length.
fn rad_sieve_span(ns: &[u64]) -> Option<(u64, u64)> {
    if ns.len() < RAD_SIEVE_MIN {
        return None;
    }
    let (lo, hi) = ns
        .iter()
        .fold((u64::MAX, 0), |(lo, hi), &n| (lo.min(n), hi.max(n)));
    // A zero fails the batch on the path of one factorization per value.
    let len = u64::try_from(ns.len()).ok()?;
    let root = hi.isqrt();
    (lo >= 1
        && (hi - lo) / RAD_SIEVE_SPREAD < len
        && root / RAD_SIEVE_ROOT < len
        && root <= RAD_SIEVE_ROOT_MAX)
        .then_some((lo, hi))
}

/// `rad(n)` for the values `n` of `ns`, which lie in `[lo, hi]` with `lo >= 1`, from a
/// sieve of that span.
fn rad_sieve(ns: &[u64], lo: u64, hi: u64) -> Res<Vec<u64>> {
    let span = usize::try_from(hi - lo)
        .ok()
        .and_then(|d| d.checked_add(1))
        .ok_or(KernelError::Alloc)?;
    // The odd primes up to the square root of hi, with their inverses modulo 2^64; the
    // prime 2 goes by trailing zeros.
    let primes: Vec<(u64, u64)> = crate::sieve::primes_up_to(hi.isqrt())?
        .into_iter()
        .skip(1)
        .map(|p| (p, inverse_mod_2_64(p)))
        .collect();
    // A batch shorter than PARALLEL_MIN stays on the calling thread, as on the path of
    // one factorization per value (contract version 9, Threads): one part.
    let part = if ns.len() < crate::threads::PARALLEL_MIN {
        span
    } else {
        RAD_PART_MIN.max(primes.len().saturating_mul(RAD_PART_PER_PRIME))
    };
    let mut table = Vec::new();
    table
        .try_reserve_exact(span)
        .map_err(|_| KernelError::Alloc)?;
    table.resize(span, 0u64);
    crate::threads::fill_chunks(&mut table, part, |k, out| {
        // k * part < span, so the start lies in [lo, hi].
        rad_part(lo + (k * part) as u64, out, &primes);
    });
    if ns.len() == span && ns.iter().zip(lo..=hi).all(|(&n, m)| n == m) {
        return Ok(table);
    }
    // n - lo < span, which fits in usize.
    Ok(ns.iter().map(|&n| table[(n - lo) as usize]).collect())
}

/// The inverse of an odd `p` modulo `2^64`: Newton's iteration doubles the correct low
/// bits of `x p = 1` at each step, from the three that `x = p` already has (`p^2 = 1`
/// modulo 8), so five steps give all 64.
#[inline]
fn inverse_mod_2_64(p: u64) -> u64 {
    let mut x = p;
    for _ in 0..5 {
        x = x.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(x)));
    }
    x
}

/// Writes `rad(lo + i)` to `rad[i]` for every index of `rad`, where `lo >= 1`, the last
/// number `lo + rad.len() - 1` fits in `u64`, and `primes` holds the odd primes up to at
/// least its square root, in increasing order, each with its inverse modulo `2^64`.
///
/// Every number starts as its odd part (`rest[i]`) and with radical 2 or 1. Each odd prime
/// `p` up to the square root of the last number multiplies the radical of its multiples
/// by `p`, and divides `rest[i]` by `p` once for each power of `p` that divides the
/// number: a product by the inverse of `p` modulo `2^64`, exact because `p` divides
/// `rest[i]` at that point. What is left in `rest[i]` is then 1 or a prime, the one prime
/// factor above the square root that a number of the part can have (two would exceed the
/// last number), and it multiplies the radical.
///
/// The primes up to [`RAD_SEGMENT`] and their powers go over the part one segment at a
/// time, each pass carrying its next multiple from segment to segment. A larger prime has
/// at most a few multiples in a segment: it goes over the whole part at once, and divides
/// each multiple by itself as long as the division is exact, which a product by its
/// inverse tells: `x p^(-1) mod 2^64` times `p` stays below `2^64` exactly when `p`
/// divides `x`.
fn rad_part(lo: u64, rad: &mut [u64], primes: &[(u64, u64)]) {
    let len = rad.len();
    let Some(last) = len.checked_sub(1) else {
        return;
    };
    let hi = lo + last as u64;
    let primes = &primes[..primes.partition_point(|&(p, _)| p <= hi.isqrt())];
    let small = primes.partition_point(|&(p, _)| p <= RAD_SEGMENT as u64);
    let mut rest = vec![0u64; len];
    for ((r, x), n) in rad.iter_mut().zip(rest.iter_mut()).zip(lo..=hi) {
        let twos = n.trailing_zeros();
        *x = n >> twos;
        *r = if twos == 0 { 1 } else { 2 };
    }
    // The passes of the small primes: (q, p, inverse of p, first multiple of q at or after
    // the start of the current segment, as an offset from it), for every power q = p^k up
    // to hi.
    let mut passes: Vec<(u64, u64, u64, u64)> = Vec::new();
    for &(p, inverse) in &primes[..small] {
        let mut q = p;
        loop {
            passes.push((q, p, inverse, (q - lo % q) % q));
            match q.checked_mul(p) {
                Some(next) if next <= hi => q = next,
                _ => break,
            }
        }
    }
    for (rad, rest) in rad
        .chunks_mut(RAD_SEGMENT)
        .zip(rest.chunks_mut(RAD_SEGMENT))
    {
        let end = rad.len() as u64;
        for (q, p, inverse, next) in passes.iter_mut() {
            let mut i = *next;
            if q == p {
                while i < end {
                    rad[i as usize] *= *p;
                    rest[i as usize] = rest[i as usize].wrapping_mul(*inverse);
                    i += *q;
                }
            } else {
                while i < end {
                    rest[i as usize] = rest[i as usize].wrapping_mul(*inverse);
                    i = i.saturating_add(*q);
                }
            }
            // A saturated offset lies past hi, which this part never reaches.
            *next = i - end;
        }
    }
    for &(p, inverse) in &primes[small..] {
        // p <= sqrt(hi) < 2^32 and i <= last + p, so i never wraps.
        let mut i = (p - lo % p) % p;
        while i <= last as u64 {
            let k = i as usize;
            rad[k] *= p;
            let mut x = rest[k].wrapping_mul(inverse);
            loop {
                let y = x.wrapping_mul(inverse);
                if y.overflowing_mul(p).1 {
                    break;
                }
                x = y;
            }
            rest[k] = x;
            i += p;
        }
    }
    for (r, &x) in rad.iter_mut().zip(&rest) {
        *r *= x;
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
    /// per value.
    fn assert_sieve_matches(ns: &[u64]) {
        let expected: Vec<u64> = ns.iter().map(|&n| rad(n).unwrap()).collect();
        assert_eq!(rad_batch(ns).unwrap(), expected);
        if let (Some(&lo), Some(&hi)) = (ns.iter().min(), ns.iter().max()) {
            assert_eq!(rad_sieve(ns, lo, hi).unwrap(), expected, "[{lo}, {hi}]");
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
        let top: Vec<u64> = (u64::MAX - 999..=u64::MAX).collect();
        assert_eq!(rad_sieve_span(&top), None);
        assert_eq!(
            rad_batch(&top).unwrap(),
            top.iter().map(|&n| rad(n).unwrap()).collect::<Vec<_>>()
        );
        // A zero fails the batch.
        let mut with_zero = from_one.clone();
        with_zero[100] = 0;
        assert_eq!(rad_sieve_span(&with_zero), None);
        assert!(rad_batch(&with_zero).is_err());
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
    /// `2^52`, where the IFMA lanes end; powers of 2 times odd parts from 1 to `2^52 - 1`,
    /// whose Montgomery modulus may be 3; moduli up to `u64::MAX`; over batches of a few
    /// chunks, and bases below, at and above the moduli.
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
