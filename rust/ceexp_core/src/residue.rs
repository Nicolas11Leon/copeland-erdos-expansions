//! Primality, prime factors, multiplicative orders and prime-concatenation residues, as
//! `ceexp.residue`.
//!
//! [`is_probable_prime`] is `_is_prime_mr`: trial division by the twelve primes up to
//! 37, then the Miller–Rabin test to those twelve bases, which decides primality below
//! `2^64`, and from `2^64` on also the strong Lucas test with Selfridge's parameters
//! (together, the Baillie–PSW test). [`prime_factors`] is `_prime_factors`,
//! [`multiplicative_order`] the loop of `multiplicative_order`, [`legendre`] the symbol
//! of `legendre`, and [`concatenation_residues`] the loop of `residues`. Numbers below
//! `2^64` run on machine words.
//!
//! Pollard's rho splits composites here with its own pseudo-random sequence, not with
//! Python's `random.Random(0xC0FFEE)`. The set of prime factors does not depend on how a
//! number is split while the primality test is exact, as it is below `2^64`. Above, the
//! two sets could differ only if the Baillie–PSW test accepted a composite factor; no
//! such number is known.

use std::collections::BTreeSet;

use crate::KernelError;
use crate::bigint::Int;

type Res<T> = Result<T, KernelError>;

/// The trial divisors and Miller–Rabin bases of `_is_prime_mr`.
const SMALL_PRIMES: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
/// `_prime_factors` divides by every odd `q` from 41 up to this bound before Pollard's rho.
const TRIAL_LIMIT: u64 = 10_000;
/// Selfridge's search for `D` stops here; it finds `D` within a few steps unless `n` is a
/// perfect square, which is excluded first.
const MAX_SELFRIDGE_D: i64 = 1 << 40;

const NOT_POSITIVE: KernelError = KernelError::InvalidArgument("n must be positive");
const NOT_PRIME: KernelError = KernelError::InvalidArgument("p must be prime");
const NOT_ODD_PRIME: KernelError = KernelError::InvalidArgument("p must be an odd prime");
const DIVISIBLE: KernelError = KernelError::InvalidArgument("a is divisible by p");
const BASE: KernelError = KernelError::InvalidArgument("base must be >= 2");
const SELFRIDGE: KernelError =
    KernelError::InvalidArgument("no Selfridge parameter below the search limit");
const DIV_ZERO: KernelError = KernelError::DivisionByZero("integer division or modulo by zero");

// ---------------------------------------------------------------------------
// Machine words
// ---------------------------------------------------------------------------

fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    // The remainder is below m, so the narrowing cast is exact.
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

fn pow_mod(base: u64, mut exp: u64, m: u64) -> u64 {
    let mut result = 1 % m;
    let mut b = base % m;
    while exp > 0 {
        if exp & 1 == 1 {
            result = mul_mod(result, b, m);
        }
        b = mul_mod(b, b, m);
        exp >>= 1;
    }
    result
}

pub(crate) fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

pub(crate) fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in SMALL_PRIMES {
        if n == p {
            return true;
        }
        if n % p == 0 {
            return false;
        }
    }
    // n > 37 is odd, so n - 1 > 0 has a lowest set bit.
    let s = (n - 1).trailing_zeros();
    let d = (n - 1) >> s;
    'bases: for a in SMALL_PRIMES {
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                continue 'bases;
            }
        }
        return false;
    }
    true
}

/// A splitmix64 stream: the pseudo-random starting points of Pollard's rho.
struct Stream(u64);

impl Stream {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
}

/// A proper factor of the odd composite `n`, by Brent's variant of Pollard's rho with
/// the products of 128 differences checked at a time.
fn rho_u64(n: u64, stream: &mut Stream) -> u64 {
    if n % 2 == 0 {
        return 2;
    }
    let step = |x: u64, c: u64| -> u64 {
        // x^2 mod n + c < 2n fits in u128; the remainder is below n.
        ((u128::from(mul_mod(x, x, n)) + u128::from(c)) % u128::from(n)) as u64
    };
    loop {
        let c = 1 + stream.next() % (n - 1);
        let mut y = stream.next() % n;
        let (mut x, mut ys) = (y, y);
        let (mut g, mut r, mut q) = (1, 1u64, 1);
        while g == 1 {
            x = y;
            for _ in 0..r {
                y = step(y, c);
            }
            let mut k = 0;
            while k < r && g == 1 {
                ys = y;
                for _ in 0..128.min(r - k) {
                    y = step(y, c);
                    q = mul_mod(q, x.abs_diff(y), n);
                }
                g = gcd(q, n);
                k += 128;
            }
            r = r.saturating_mul(2);
        }
        if g == n {
            // The batch overshot: step one difference at a time from its start.
            loop {
                ys = step(ys, c);
                g = gcd(x.abs_diff(ys), n);
                if g > 1 {
                    break;
                }
            }
        }
        if g != n {
            return g;
        }
    }
}

fn prime_factors_u64(mut n: u64) -> BTreeSet<u64> {
    let mut factors = BTreeSet::new();
    for p in SMALL_PRIMES {
        while n % p == 0 {
            factors.insert(p);
            n /= p;
        }
    }
    let mut q = 41;
    while q * q <= n && q <= TRIAL_LIMIT {
        while n % q == 0 {
            factors.insert(q);
            n /= q;
        }
        q += 2;
    }
    let mut stream = Stream(0xC0FF_EE00_C0FF_EE00);
    let mut stack = vec![n];
    while let Some(x) = stack.pop() {
        if x == 1 {
            continue;
        }
        if is_prime_u64(x) {
            factors.insert(x);
            continue;
        }
        let d = rho_u64(x, &mut stream);
        stack.push(d);
        stack.push(x / d);
    }
    factors
}

// ---------------------------------------------------------------------------
// Big integers (2^64 and above)
// ---------------------------------------------------------------------------

/// `a mod m` with the sign of `m > 0`, as Python's `a % m`.
fn modulo(a: &Int, m: &Int) -> Res<Int> {
    a.divmod_floor(m).map(|(_, r)| r).ok_or(DIV_ZERO)
}

fn mul_mod_big(a: &Int, b: &Int, m: &Int) -> Res<Int> {
    modulo(&a.checked_mul(b)?, m)
}

fn pow_mod_big(a: &Int, e: &Int, m: &Int) -> Res<Int> {
    a.pow_mod(e, m).ok_or(DIV_ZERO)
}

fn divisible(n: &Int, p: u64) -> Res<bool> {
    Ok(modulo(n, &Int::from(p))?.is_zero())
}

/// The Jacobi symbol `(a / n)` for odd `n >= 3`, as `_jacobi`.
fn jacobi(a: &Int, n: &Int) -> Res<i8> {
    let mut a = modulo(a, n)?;
    let mut n = n.clone();
    let mut result = 1i8;
    let three = Int::from(3u64);
    let five = Int::from(5u64);
    while !a.is_zero() {
        while !a.is_odd() {
            a = a.shr_floor(1);
            let r8 = modulo(&n, &Int::from(8u64))?;
            if r8 == three || r8 == five {
                result = -result;
            }
        }
        (a, n) = (n, a);
        let four = Int::from(4u64);
        if modulo(&a, &four)? == three && modulo(&n, &four)? == three {
            result = -result;
        }
        a = modulo(&a, &n)?;
    }
    Ok(if n == Int::ONE { result } else { 0 })
}

/// The strong Lucas probable-prime test with Selfridge's parameters, as
/// `_strong_lucas_prp` (for odd `n` with no prime factor up to 37).
fn strong_lucas_prp(n: &Int) -> Res<bool> {
    let root = n.isqrt().ok_or(NOT_POSITIVE)?;
    if root.checked_mul(&root)? == *n {
        return Ok(false);
    }
    let mut d_param: i64 = 5;
    loop {
        let j = jacobi(&Int::from(d_param), n)?;
        if j == -1 {
            break;
        }
        if j == 0 {
            return Ok(Int::from(d_param).gcd(n) == *n);
        }
        d_param = if d_param > 0 {
            -(d_param + 2)
        } else {
            -(d_param - 2)
        };
        if d_param.abs() > MAX_SELFRIDGE_D {
            return Err(SELFRIDGE);
        }
    }
    let d_big = Int::from(d_param);
    // D = 1 (mod 4) for every Selfridge D, so 1 - D is divisible by 4.
    let q_param = Int::from((1 - d_param).div_euclid(4));
    let n_plus_1 = n + &Int::ONE;
    let s = n_plus_1.trailing_zeros().ok_or(NOT_POSITIVE)?;
    let d_odd = n_plus_1.shr_floor(s);
    let two = Int::from(2u64);
    let (mut u, mut v) = (Int::ONE, Int::ONE);
    let mut qk = modulo(&q_param, n)?;
    // The bits of d_odd after the leading one, as bin(d_odd)[3:].
    for i in (0..d_odd.bit_length().saturating_sub(1)).rev() {
        u = mul_mod_big(&u, &v, n)?;
        v = modulo(&(v.checked_mul(&v)? - two.checked_mul(&qk)?), n)?;
        qk = mul_mod_big(&qk, &qk, n)?;
        if d_odd.test_bit(i) {
            let mut u_next = &u + &v;
            if u_next.is_odd() {
                u_next = u_next + n;
            }
            let mut v_next = d_big.checked_mul(&u)? + &v;
            if v_next.is_odd() {
                v_next = v_next + n;
            }
            u = modulo(&u_next.shr_floor(1), n)?;
            v = modulo(&v_next.shr_floor(1), n)?;
            qk = mul_mod_big(&qk, &q_param, n)?;
        }
    }
    if u.is_zero() || v.is_zero() {
        return Ok(true);
    }
    for _ in 1..s {
        v = modulo(&(v.checked_mul(&v)? - two.checked_mul(&qk)?), n)?;
        qk = mul_mod_big(&qk, &qk, n)?;
        if v.is_zero() {
            return Ok(true);
        }
    }
    Ok(false)
}

/// `_is_prime_mr` for `n >= 2^64`.
fn is_prime_big(n: &Int) -> Res<bool> {
    for p in SMALL_PRIMES {
        if divisible(n, p)? {
            return Ok(false);
        }
    }
    let n_minus_1 = n - &Int::ONE;
    let s = n_minus_1.trailing_zeros().ok_or(NOT_POSITIVE)?;
    let d = n_minus_1.shr_floor(s);
    'bases: for a in SMALL_PRIMES {
        let mut x = pow_mod_big(&Int::from(a), &d, n)?;
        if x == Int::ONE || x == n_minus_1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod_big(&x, &x, n)?;
            if x == n_minus_1 {
                continue 'bases;
            }
        }
        return Ok(false);
    }
    strong_lucas_prp(n)
}

/// A proper factor of the odd composite `n >= 2^64`, by Brent's rho as [`rho_u64`].
fn rho_big(n: &Int, stream: &mut Stream) -> Res<Int> {
    if !n.is_odd() {
        return Ok(Int::from(2u64));
    }
    let step = |x: &Int, c: &Int| -> Res<Int> { modulo(&(x.checked_mul(x)? + c), n) };
    let n_minus_1 = n - &Int::ONE;
    loop {
        let c = Int::ONE + modulo(&Int::from(stream.next()), &n_minus_1)?;
        let mut y = modulo(&Int::from(stream.next()), n)?;
        let (mut x, mut ys) = (y.clone(), y.clone());
        let (mut g, mut r, mut q) = (Int::ONE, 1u64, Int::ONE);
        while g == Int::ONE {
            x = y.clone();
            for _ in 0..r {
                y = step(&y, &c)?;
            }
            let mut k = 0;
            while k < r && g == Int::ONE {
                ys = y.clone();
                for _ in 0..128.min(r - k) {
                    y = step(&y, &c)?;
                    q = mul_mod_big(&q, &(&x - &y).abs(), n)?;
                }
                g = q.gcd(n);
                k += 128;
            }
            r = r.saturating_mul(2);
        }
        if g == *n {
            loop {
                ys = step(&ys, &c)?;
                g = (&x - &ys).abs().gcd(n);
                if g > Int::ONE {
                    break;
                }
            }
        }
        if g != *n {
            return Ok(g);
        }
    }
}

// ---------------------------------------------------------------------------
// Public kernels
// ---------------------------------------------------------------------------

/// `_is_prime_mr(n)`: deterministic below `2^64`, Baillie–PSW from `2^64` on.
pub fn is_probable_prime(n: &Int) -> Res<bool> {
    if n.is_negative() {
        return Ok(false);
    }
    match n.to_u64() {
        Some(small) => Ok(is_prime_u64(small)),
        None => is_prime_big(n),
    }
}

/// The distinct prime factors of `n >= 1` in increasing order, as the set of
/// `_prime_factors(n)`.
pub fn prime_factors(n: &Int) -> Res<Vec<Int>> {
    if !n.is_positive() {
        return Err(NOT_POSITIVE);
    }
    if let Some(small) = n.to_u64() {
        return Ok(prime_factors_u64(small)
            .into_iter()
            .map(Int::from)
            .collect());
    }
    let mut n = n.clone();
    let mut factors: BTreeSet<Int> = BTreeSet::new();
    for p in SMALL_PRIMES {
        let p_big = Int::from(p);
        while divisible(&n, p)? {
            factors.insert(p_big.clone());
            n = n.div_exact(&p_big).ok_or(DIV_ZERO)?;
        }
    }
    let mut q = 41u64;
    while q <= TRIAL_LIMIT && Int::from(q * q) <= n {
        let q_big = Int::from(q);
        while divisible(&n, q)? {
            factors.insert(q_big.clone());
            n = n.div_exact(&q_big).ok_or(DIV_ZERO)?;
        }
        q += 2;
    }
    let mut stream = Stream(0xC0FF_EE00_C0FF_EE00);
    let mut stack = vec![n];
    while let Some(x) = stack.pop() {
        if x == Int::ONE {
            continue;
        }
        if let Some(small) = x.to_u64() {
            factors.extend(prime_factors_u64(small).into_iter().map(Int::from));
            continue;
        }
        if is_prime_big(&x)? {
            factors.insert(x);
            continue;
        }
        let d = rho_big(&x, &mut stream)?;
        let rest = x.div_exact(&d).ok_or(DIV_ZERO)?;
        stack.push(d);
        stack.push(rest);
    }
    Ok(factors.into_iter().collect())
}

/// The order of `a` modulo the prime `p`, as `multiplicative_order(a, p)` after its
/// argument checks (which this kernel repeats, refusing what Python rejects).
pub fn multiplicative_order(a: &Int, p: &Int) -> Res<Int> {
    if *p < Int::from(2u64) || !is_probable_prime(p)? {
        return Err(NOT_PRIME);
    }
    let a_mod = modulo(a, p)?;
    if a_mod.is_zero() {
        return Err(DIVISIBLE);
    }
    if let (Some(a64), Some(p64)) = (a_mod.to_u64(), p.to_u64()) {
        let mut m = p64 - 1;
        for f in prime_factors_u64(m) {
            while m % f == 0 && pow_mod(a64, m / f, p64) == 1 {
                m /= f;
            }
        }
        return Ok(Int::from(m));
    }
    let mut m = p - &Int::ONE;
    for f in prime_factors(&m)? {
        loop {
            let (quot, rem) = m.divmod_floor(&f).ok_or(DIV_ZERO)?;
            if !rem.is_zero() || pow_mod_big(&a_mod, &quot, p)? != Int::ONE {
                break;
            }
            m = quot;
        }
    }
    Ok(m)
}

/// The Legendre symbol `(a / p)` for an odd prime `p` by Euler's criterion, as
/// `legendre(a, p)`: `pow(a % p, (p - 1) // 2, p)`, with `p - 1` reported as `-1`.
pub fn legendre(a: &Int, p: &Int) -> Res<Int> {
    if *p < Int::from(3u64) || !p.is_odd() || !is_probable_prime(p)? {
        return Err(NOT_ODD_PRIME);
    }
    let p_minus_1 = p - &Int::ONE;
    let t = pow_mod_big(&modulo(a, p)?, &p_minus_1.shr_floor(1), p)?;
    Ok(if t == p_minus_1 { -Int::ONE } else { t })
}

fn digit_count(mut n: u64, base: u64) -> u64 {
    let mut count = 0;
    while n > 0 {
        n /= base;
        count += 1;
    }
    count
}

// Prime-concatenation residue (Nicolian residue).
/// The cumulative digit counts `d_b(n)` of the base-`base` concatenation of `primes` and
/// the residues `r_b(n) = base^d_b(n) mod p_n`, as the loop of `residues` with
/// `cumulative_digit_counts`. Every prime must be at least 1.
pub fn concatenation_residues(primes: &[u64], base: u64) -> Res<(Vec<u64>, Vec<u64>)> {
    if base < 2 {
        return Err(BASE);
    }
    let mut counts = Vec::new();
    let mut residues = Vec::new();
    counts
        .try_reserve_exact(primes.len())
        .map_err(|_| KernelError::Alloc)?;
    residues
        .try_reserve_exact(primes.len())
        .map_err(|_| KernelError::Alloc)?;
    let mut d: u64 = 0;
    for &p in primes {
        if p == 0 {
            return Err(NOT_POSITIVE);
        }
        d = d
            .checked_add(digit_count(p, base))
            .ok_or(KernelError::TooLarge)?;
        counts.push(d);
        residues.push(pow_mod(base, d, p));
    }
    Ok((counts, residues))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn int(v: u64) -> Int {
        Int::from(v)
    }

    fn trial_is_prime(n: u64) -> bool {
        n >= 2 && (2..).take_while(|d| d * d <= n).all(|d| n % d != 0)
    }

    fn trial_factors(mut n: u64) -> Vec<u64> {
        let mut out = Vec::new();
        let mut d = 2;
        while d * d <= n {
            if n % d == 0 {
                out.push(d);
                while n % d == 0 {
                    n /= d;
                }
            }
            d += 1;
        }
        if n > 1 {
            out.push(n);
        }
        out
    }

    fn big(text: &str) -> Int {
        Int::from_decimal_digits(text).unwrap()
    }

    #[test]
    fn primality_matches_trial_division_and_known_pseudoprimes() {
        for n in 0..20_000u64 {
            assert_eq!(
                is_probable_prime(&int(n)).unwrap(),
                trial_is_prime(n),
                "{n}"
            );
        }
        // Strong pseudoprimes to several of the bases, and Carmichael numbers.
        for n in [
            2_047u64,
            1_373_653,
            25_326_001,
            3_215_031_751,
            2_152_302_898_747,
            3_474_749_660_383,
            341_550_071_728_321,
            3_825_123_056_546_413_051,
            561,
            41_041,
            825_265,
        ] {
            assert!(!is_probable_prime(&int(n)).unwrap(), "{n}");
        }
        // The largest prime below 2^64 and its odd neighbours.
        assert!(is_probable_prime(&int(18_446_744_073_709_551_557)).unwrap());
        assert!(!is_probable_prime(&int(18_446_744_073_709_551_559)).unwrap());
        assert!(!is_probable_prime(&int(u64::MAX)).unwrap());
        assert!(!is_probable_prime(&Int::from(-7i64)).unwrap());
    }

    #[test]
    fn baillie_psw_on_numbers_above_two_to_the_64() {
        // Mersenne primes, the smallest prime above 2^64, and composites: 2^67 - 1 and a
        // product of two primes near 2^40 (no factor up to 37, so Miller–Rabin decides),
        // the square of a prime (excluded by the square test of the Lucas step).
        let two = int(2);
        let mersenne = |e: u64| two.checked_pow(e).unwrap() - Int::ONE;
        for e in [89u64, 107, 127, 521] {
            assert!(is_probable_prime(&mersenne(e)).unwrap(), "2^{e} - 1");
        }
        for e in [67u64, 101, 103, 109] {
            assert!(!is_probable_prime(&mersenne(e)).unwrap(), "2^{e} - 1");
        }
        assert!(is_probable_prime(&big("18446744073709551629")).unwrap());
        assert!(!is_probable_prime(&big("18446744073709551631")).unwrap());
        let p = int(1_099_511_627_791); // 2^40 + 15 and 2^40 + 27, both prime
        let q = int(1_099_511_627_803);
        assert!(!is_probable_prime(&p.checked_mul(&q).unwrap()).unwrap());
        assert!(!is_probable_prime(&p.checked_mul(&p).unwrap()).unwrap());
        // The Lucas step alone, on primes and on a strong pseudoprime to base 2.
        assert!(strong_lucas_prp(&mersenne(127)).unwrap());
        assert!(!strong_lucas_prp(&big("3825123056546413051")).unwrap());
    }

    #[test]
    fn prime_factors_match_trial_division() {
        let mut stream = Stream(7);
        for n in 1..5_000u64 {
            let got: Vec<u64> = prime_factors(&int(n))
                .unwrap()
                .into_iter()
                .map(|f| f.to_u64().unwrap())
                .collect();
            assert_eq!(got, trial_factors(n), "{n}");
        }
        for _ in 0..300 {
            let n = 1 + stream.next() % 100_000_000_000;
            let got: Vec<u64> = prime_factors(&int(n))
                .unwrap()
                .into_iter()
                .map(|f| f.to_u64().unwrap())
                .collect();
            assert_eq!(got, trial_factors(n), "{n}");
        }
        // Semiprimes of two primes above the trial bound, and squares, go through rho.
        for (p, q) in [
            (10_007u64, 10_009u64),
            (4_294_967_291, 4_294_967_279),
            (65_537, 65_537),
        ] {
            let n = p * q;
            let want: Vec<Int> = if p == q {
                vec![int(p)]
            } else {
                vec![int(p.min(q)), int(p.max(q))]
            };
            assert_eq!(prime_factors(&int(n)).unwrap(), want, "{n}");
        }
        // Above 2^64: 2^67 - 1 = 193707721 * 761838257287, and 3 * 2^70.
        let two = int(2);
        let m67 = two.checked_pow(67).unwrap() - Int::ONE;
        assert_eq!(
            prime_factors(&m67).unwrap(),
            vec![int(193_707_721), int(761_838_257_287)]
        );
        let n = int(3).checked_mul(&two.checked_pow(70).unwrap()).unwrap();
        assert_eq!(prime_factors(&n).unwrap(), vec![int(2), int(3)]);
        assert!(prime_factors(&Int::ZERO).is_err());
    }

    #[test]
    fn multiplicative_orders_match_brute_force() {
        for p in (2..400u64).filter(|&p| trial_is_prime(p)) {
            for a in 1..p {
                let mut order = 1;
                let mut x = a % p;
                while x != 1 {
                    x = x * a % p;
                    order += 1;
                }
                assert_eq!(
                    multiplicative_order(&int(a), &int(p)).unwrap(),
                    int(order),
                    "ord_{p}({a})"
                );
                // A negative representative of the same class has the same order.
                let neg = Int::from(a as i64 - p as i64);
                assert_eq!(multiplicative_order(&neg, &int(p)).unwrap(), int(order));
            }
            assert!(multiplicative_order(&int(p), &int(p)).is_err());
        }
        assert!(multiplicative_order(&int(2), &int(15)).is_err());
        // 2 has order 61 modulo the Mersenne prime 2^61 - 1.
        let m61 = int((1u64 << 61) - 1);
        assert_eq!(multiplicative_order(&int(2), &m61).unwrap(), int(61));
        // Above 2^64, on the Mersenne prime 2^89 - 1, where 2 has order 89.
        let m89 = int(2).checked_pow(89).unwrap() - Int::ONE;
        assert_eq!(multiplicative_order(&int(2), &m89).unwrap(), int(89));
        assert_eq!(
            multiplicative_order(&(m89.clone() + int(2)), &m89).unwrap(),
            int(89)
        );
    }

    #[test]
    fn legendre_symbols_match_euler_criterion() {
        for p in (3..300u64).filter(|&p| trial_is_prime(p)) {
            let squares: BTreeSet<u64> = (1..p).map(|x| x * x % p).collect();
            for a in -300i64..300 {
                let r = a.rem_euclid(p as i64) as u64;
                let want: i64 = if r == 0 {
                    0
                } else if squares.contains(&r) {
                    1
                } else {
                    -1
                };
                assert_eq!(
                    legendre(&Int::from(a), &int(p)).unwrap(),
                    Int::from(want),
                    "({a}/{p})"
                );
            }
        }
        for p in [0u64, 1, 2, 9, 15] {
            assert!(legendre(&int(3), &int(p)).is_err(), "p = {p}");
        }
    }

    #[test]
    fn concatenation_residues_match_the_definition() {
        let primes: Vec<u64> = (2..2_000u64).filter(|&p| trial_is_prime(p)).collect();
        for base in [2u64, 3, 10, 16, 97] {
            let (counts, residues) = concatenation_residues(&primes, base).unwrap();
            let mut d = 0u64;
            for (k, &p) in primes.iter().enumerate() {
                d += trial_digits(p, base);
                assert_eq!(counts[k], d);
                let mut r = 1 % p;
                for _ in 0..d {
                    r = r * base % p;
                }
                assert_eq!(residues[k], r, "base {base}, p = {p}");
            }
        }
        assert!(concatenation_residues(&[2, 3], 1).is_err());
        assert!(concatenation_residues(&[0], 10).is_err());
    }

    fn trial_digits(n: u64, base: u64) -> u64 {
        // The length of the base representation, by repeated multiplication.
        let mut count = 1;
        let mut power = base as u128;
        while power <= u128::from(n) {
            power *= base as u128;
            count += 1;
        }
        count
    }
}
