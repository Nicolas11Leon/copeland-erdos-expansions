//! Property-based tests of the kernels of `ceexp_core` (#263).
//!
//! Each property checks a kernel against an oracle that the kernel does not use: machine
//! arithmetic in `i128` and `u128`, trial division, the textbook definition of a map, a
//! series or a rounding, or an identity of the mathematics (`sin^2 + cos^2 = 1`, the
//! recurrence of the Bernoulli numbers, Sturm's theorem). The batches that run on the
//! thread pool are checked against the scalar kernels, and the exact sums against the
//! same pairs in another order. The integer engine behind `Int` is checked against the
//! schoolbook arithmetic of `tests/schoolbook`, against identities on its own operations
//! and residues modulo four primes where operands are too long for the schoolbook, and
//! against fingerprints computed by CPython. The unit tests of each module compare the
//! kernels with transcriptions of their Python twins, and the Python suites compare them
//! with the Python code itself; these properties check that the results are right
//! independently of both.
//!
//! The environment variable `PROPTEST_CASES` replaces the number of cases of every
//! property; a deep run is
//!
//! ```text
//! PROPTEST_CASES=10000 cargo test -p ceexp_core --release --test properties
//! ```

use std::collections::HashSet;
use std::sync::OnceLock;

use ceexp_core::ball::{Ball, Mag};
use ceexp_core::bigint::raw::Integer;
use ceexp_core::bigint::{self, Int, MAX_BITS};
use ceexp_core::bin_interval::{self as bi, BinInterval};
use ceexp_core::decimal::{Dec, Decimals, Round};
use ceexp_core::exact_interval::{ExactInterval, Rational};
use ceexp_core::expansions::{self, Expansion};
use ceexp_core::generators::Score;
use ceexp_core::oppenheim::{Factor, Scheme};
use ceexp_core::rootchains::{Model, QuadMode};
use ceexp_core::{
    KernelError, algebraic, analyzers, constants, decimal_predict, digits, generators, laurent,
    operators, oppenheim, residue, rootchains, sieve, transcendentals, zeta,
};
use proptest::prelude::*;

mod schoolbook;
use schoolbook::Number;

// ---------------------------------------------------------------------------
// Configuration and oracles
// ---------------------------------------------------------------------------

/// `cases` cases per property, or `PROPTEST_CASES` when it is set. Failing cases are
/// reported, not written to disk.
fn config(cases: u32) -> ProptestConfig {
    let cases = std::env::var("PROPTEST_CASES")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(cases);
    ProptestConfig {
        cases,
        failure_persistence: None,
        ..ProptestConfig::default()
    }
}

fn int(value: i128) -> Int {
    Int::from(value)
}

fn mul(a: &Int, b: &Int) -> Int {
    a.checked_mul(b).expect("product below the size limit")
}

fn pow(a: &Int, exp: u64) -> Int {
    a.checked_pow(exp).expect("power below the size limit")
}

fn pow2(k: u64) -> Int {
    Int::ONE
        .checked_shl(k)
        .expect("power of two below the size limit")
}

fn ten_pow(k: u64) -> Int {
    pow(&Int::from(10u64), k)
}

/// Python's `divmod(a, b)` in `i128`: the remainder has the sign of `b`.
fn py_divmod(a: i128, b: i128) -> (i128, i128) {
    let (q, r) = (a / b, a % b);
    if r != 0 && ((r < 0) != (b < 0)) {
        (q - 1, r + b)
    } else {
        (q, r)
    }
}

fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

/// `base^exp mod m` by square and multiply in `u128`, for `1 <= m <= 2^64`.
fn pow_mod_u128(base: u128, mut exp: u128, m: u128) -> u128 {
    if m == 1 {
        return 0;
    }
    let mut result = 1u128;
    let mut square = base % m;
    while exp > 0 {
        if exp & 1 == 1 {
            result = result * square % m;
        }
        square = square * square % m;
        exp >>= 1;
    }
    result
}

fn is_prime_td(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2u64;
    while d * d <= n {
        if n % d == 0 {
            return false;
        }
        d += 1;
    }
    true
}

/// The prime factorization of `n >= 1` by trial division.
fn factor_td(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n % d == 0 {
            let mut e = 0;
            while n % d == 0 {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d += 1;
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

fn rad_td(n: u64) -> u64 {
    factor_td(n).iter().map(|&(p, _)| p).product()
}

/// The primes the oracles of the sieve and the streams know.
const ORACLE_LIMIT: u64 = 40_000;

fn oracle_primes() -> &'static [u64] {
    static PRIMES: OnceLock<Vec<u64>> = OnceLock::new();
    PRIMES.get_or_init(|| (2..=ORACLE_LIMIT).filter(|&n| is_prime_td(n)).collect())
}

/// Limit of [`wide_oracle_primes`], past the end of the first segment of the default
/// size, at 983,040.
const WIDE_ORACLE_LIMIT: u64 = 1 << 20;

/// The primes up to `WIDE_ORACLE_LIMIT`, by trial division.
fn wide_oracle_primes() -> &'static [u64] {
    static PRIMES: OnceLock<Vec<u64>> = OnceLock::new();
    PRIMES.get_or_init(|| {
        (2..=WIDE_ORACLE_LIMIT)
            .filter(|&n| is_prime_td(n))
            .collect()
    })
}

/// `Omega(n)`, the number of prime factors of `n` counted with multiplicity, for
/// `n <= OMEGA_LIMIT`.
const OMEGA_LIMIT: u64 = 30_000;

fn big_omega() -> &'static [u32] {
    static TABLE: OnceLock<Vec<u32>> = OnceLock::new();
    TABLE.get_or_init(|| {
        (0..=OMEGA_LIMIT)
            .map(|n| {
                if n < 2 {
                    0
                } else {
                    factor_td(n).iter().map(|&(_, e)| e).sum()
                }
            })
            .collect()
    })
}

/// The base-`base` digits of `n >= 1`, most significant first.
fn digits_of(mut n: u64, base: u64) -> Vec<u8> {
    let mut out = Vec::new();
    while n > 0 {
        out.push((n % base) as u8);
        n /= base;
    }
    out.reverse();
    out
}

/// Integers of up to `max_bytes` bytes, of either sign.
fn ints(max_bytes: usize) -> impl Strategy<Value = Int> {
    (
        any::<bool>(),
        prop::collection::vec(any::<u8>(), 0..=max_bytes),
    )
        .prop_map(|(negative, magnitude)| Int::from_sign_magnitude_le(negative, &magnitude))
}

/// Non-negative integers of up to `max_bytes` bytes.
fn naturals(max_bytes: usize) -> impl Strategy<Value = Int> {
    prop::collection::vec(any::<u8>(), 0..=max_bytes)
        .prop_map(|magnitude| Int::from_sign_magnitude_le(false, &magnitude))
}

fn rational(num: i128, den: i128) -> Rational {
    Rational::new(int(num), int(den)).expect("non-zero denominator")
}

/// Whether the rational `r` equals `num / den`.
fn equals(r: &Rational, num: &Int, den: &Int) -> bool {
    mul(r.numer(), den) == mul(num, r.denom())
}

// ---------------------------------------------------------------------------
// Big integers
// ---------------------------------------------------------------------------

proptest! {
    #![proptest_config(config(1024))]

    #[test]
    fn machine_integers_match_i128(a in any::<i64>(), b in any::<i64>()) {
        let (x, y) = (Int::from(a), Int::from(b));
        let (a, b) = (i128::from(a), i128::from(b));
        prop_assert_eq!(&x + &y, int(a + b));
        prop_assert_eq!(&x - &y, int(a - b));
        prop_assert_eq!(-&x, int(-a));
        prop_assert_eq!(mul(&x, &y), int(a * b));
        prop_assert_eq!(x.cmp(&y), a.cmp(&b));
        prop_assert_eq!(x.to_i64().map(i128::from), Some(a));
        prop_assert_eq!(x.to_u64().map(i128::from), u64::try_from(a).ok().map(i128::from));
        let gcd = gcd_u128(a.unsigned_abs(), b.unsigned_abs());
        prop_assert_eq!(x.gcd(&y), int(i128::try_from(gcd).unwrap()));
        if b == 0 {
            prop_assert!(x.divmod_floor(&y).is_none());
            prop_assert!(x.div_floor_ceil(&y).is_none());
        } else {
            let (q, r) = py_divmod(a, b);
            prop_assert_eq!(x.divmod_floor(&y), Some((int(q), int(r))));
            prop_assert_eq!(x.div_floor(&y), Some(int(q)));
            prop_assert_eq!(x.div_ceil(&y), Some(int(-py_divmod(-a, b).0)));
        }
    }

    #[test]
    fn large_integers_divide_shift_and_convert(
        a in ints(48),
        b in ints(24),
        c in ints(24),
        k in 0u64..400,
    ) {
        prop_assert_eq!(&(&a + &b) - &b, a.clone());
        prop_assert_eq!(mul(&a, &b), mul(&b, &a));
        prop_assert_eq!(mul(&a, &(&b + &c)), &mul(&a, &b) + &mul(&a, &c));
        prop_assert_eq!(Int::cmp_products(&a, &b, &c, &a), mul(&a, &b).cmp(&mul(&c, &a)));
        if !b.is_zero() {
            prop_assert_eq!(mul(&a, &b).div_exact(&b), Some(a.clone()));
            let (q, r) = a.divmod_floor(&b).unwrap();
            prop_assert_eq!(&mul(&q, &b) + &r, a.clone());
            if b.is_positive() {
                prop_assert!(!r.is_negative() && r < b);
            } else {
                prop_assert!(!r.is_positive() && r > b);
            }
            let (floor, ceil) = a.div_floor_ceil(&b).unwrap();
            prop_assert_eq!(&floor, &q);
            prop_assert_eq!(ceil, if r.is_zero() { q } else { &q + &Int::ONE });
        }
        let scale = pow2(k);
        prop_assert_eq!(a.shr_floor(k), a.div_floor(&scale).unwrap());
        prop_assert_eq!(a.shr_ceil(k), a.div_ceil(&scale).unwrap());
        prop_assert_eq!(a.checked_shl(k).unwrap(), mul(&a, &scale));
        let (negative, magnitude) = a.to_sign_magnitude_le();
        prop_assert_eq!(Int::from_sign_magnitude_le(negative, &magnitude), a.clone());
        if !a.is_zero() {
            let bits = a.bit_length();
            let size = a.abs();
            prop_assert!(pow2(bits - 1) <= size && size < pow2(bits));
        }
        let text = a.to_decimal();
        let digits = text.strip_prefix('-').unwrap_or(&text);
        prop_assert_eq!(text.starts_with('-'), a.is_negative());
        prop_assert!(digits == "0" || !digits.starts_with('0'));
        prop_assert_eq!(Int::from_decimal_digits(digits), Some(a.abs()));
    }

    #[test]
    fn roots_bracket_their_radicand(n in naturals(40), k in 2u64..9) {
        let s = n.isqrt().unwrap();
        prop_assert!(mul(&s, &s) <= n && n < pow(&(&s + &Int::ONE), 2));
        let r = n.iroot_floor(k).unwrap();
        prop_assert!(pow(&r, k) <= n && n < pow(&(&r + &Int::ONE), k));
        let k_i64 = i64::try_from(k).unwrap();
        prop_assert_eq!(bi::iroot_floor(&n, k_i64).unwrap(), r);
        let up = bi::iroot_ceil(&n, k_i64).unwrap();
        prop_assert!(pow(&up, k) >= n);
        prop_assert!(up.is_zero() || pow(&(&up - &Int::ONE), k) < n);
    }

    #[test]
    fn modular_powers_match_square_and_multiply(
        base in any::<u64>(),
        exp in any::<u64>(),
        m in 1u64..=u64::MAX,
    ) {
        let expected = pow_mod_u128(base.into(), exp.into(), m.into());
        let got = Int::from(base).pow_mod(&Int::from(exp), &Int::from(m));
        prop_assert_eq!(got, Some(int(i128::try_from(expected).unwrap())));
    }
}

// ---------------------------------------------------------------------------
// `Int` against schoolbook arithmetic, through its public API (#303)
// ---------------------------------------------------------------------------

/// `Int`'s copy of the schoolbook `x`, through its bytes.
fn as_int(x: &Number) -> Int {
    let (negative, magnitude) = x.to_sign_magnitude_le();
    Int::from_sign_magnitude_le(negative, &magnitude)
}

/// The schoolbook copy of `a`, through its bytes.
fn as_number(a: &Int) -> Number {
    let (negative, magnitude) = a.to_sign_magnitude_le();
    Number::from_sign_magnitude_le(negative, &magnitude)
}

/// An integer of either sign from [`edge_limbs`], in schoolbook arithmetic and as an
/// `Int`, each built from the limbs by its own code.
fn int_pairs() -> impl Strategy<Value = (Number, Int)> {
    (any::<bool>(), edge_limbs()).prop_map(|(negative, limbs)| {
        let (x, a) = (Number::from_limbs_le(&limbs), Int::from_limbs_le(&limbs));
        if negative { (-x, -a) } else { (x, a) }
    })
}

/// Checks the operators of `Int`, in the four forms of ownership, and its checked
/// operations, comparisons, bits, divisions, roots and conversions, against `x` and `y`.
fn check_int(x: &Number, y: &Number, a: &Int, b: &Int, k: u64) -> Result<(), TestCaseError> {
    let is = |c: &Int, z: &Number| as_number(c) == *z;
    prop_assert!(is(a, x) && is(&as_int(x), x), "{}", x);
    let (sum, difference) = (x + y, x - y);
    prop_assert!(
        is(&(a + b), &sum) && is(&(a.clone() + b), &sum),
        "{} + {}",
        x,
        y
    );
    prop_assert!(is(&(a + b.clone()), &sum), "{} + owned {}", x, y);
    prop_assert!(
        is(&(a.clone() + b.clone()), &sum),
        "owned {} + owned {}",
        x,
        y
    );
    prop_assert!(is(&(a - b), &difference), "{} - {}", x, y);
    prop_assert!(is(&(a.clone() - b), &difference), "owned {} - {}", x, y);
    prop_assert!(is(&(a - b.clone()), &difference), "{} - owned {}", x, y);
    prop_assert!(
        is(&(a.clone() - b.clone()), &difference),
        "owned {} - owned {}",
        x,
        y
    );
    prop_assert!(is(&-a, &-x) && is(&-a.clone(), &-x), "-{}", x);
    prop_assert_eq!(a.cmp(b), x.cmp(y));
    prop_assert_eq!(a == b, x == y);
    prop_assert_eq!(
        (a.is_zero(), a.is_negative(), a.is_positive()),
        (x.is_zero(), x.is_negative(), x.is_positive())
    );
    prop_assert!(is(&a.abs(), &x.abs()));
    prop_assert_eq!(a.bit_length(), x.bit_length());
    prop_assert_eq!(a.trailing_zeros(), x.trailing_zeros());
    prop_assert_eq!(a.is_odd(), x.is_odd());
    for i in [0, k, k + 64, x.bit_length(), x.bit_length() + 1] {
        prop_assert_eq!(a.test_bit(i), x.test_bit(i), "bit {} of {}", i, x);
    }
    prop_assert_eq!(a.to_u64(), x.to_u64());
    prop_assert_eq!(a.to_i64(), x.to_i64());
    prop_assert!(is(&a.shr_floor(k), &x.shr_floor(k)), "{} >> {}", x, k);
    prop_assert!(is(&a.shr_ceil(k), &x.shr_ceil(k)), "ceil {} >> {}", x, k);
    match (a.checked_shl(k), x.checked_shl(k)) {
        (Ok(shifted), Ok(want)) => prop_assert!(is(&shifted, &want), "{} << {}", x, k),
        (got, want) => prop_assert_eq!(got.err(), want.err()),
    }
    let product = x.checked_mul(y).unwrap();
    prop_assert!(is(&a.checked_mul(b).unwrap(), &product), "{} * {}", x, y);
    let e = k % 5;
    let power = x.checked_pow(e).unwrap();
    prop_assert!(is(&a.checked_pow(e).unwrap(), &power), "{} ** {}", x, e);
    prop_assert_eq!(Int::cmp_products(a, b, b, a), std::cmp::Ordering::Equal);
    let square = x.checked_mul(x).unwrap();
    prop_assert_eq!(Int::cmp_products(a, b, a, a), product.cmp(&square));
    prop_assert!(is(&a.gcd(b), &x.gcd(y)), "gcd({}, {})", x, y);
    if y.is_zero() {
        prop_assert!(a.div_floor(b).is_none() && a.div_ceil(b).is_none());
        prop_assert!(a.div_floor_ceil(b).is_none() && a.divmod_floor(b).is_none());
        prop_assert!(a.div_exact(b).is_none());
    } else {
        let (q, r) = a.divmod_floor(b).unwrap();
        let (qx, rx) = (as_number(&q), as_number(&r));
        prop_assert_eq!(
            &qx.checked_mul(y).unwrap() + &rx,
            x.clone(),
            "{} divmod {}",
            x,
            y
        );
        prop_assert!(rx.is_zero() || rx.is_negative() == y.is_negative());
        prop_assert!(rx.abs() < y.abs(), "{} % {}", x, y);
        let ceil = if r.is_zero() {
            q.clone()
        } else {
            &q + &Int::ONE
        };
        prop_assert_eq!(a.div_floor(b), Some(q.clone()));
        prop_assert_eq!(a.div_ceil(b), Some(ceil.clone()));
        prop_assert_eq!(a.div_floor_ceil(b), Some((q, ceil)));
        prop_assert_eq!(as_int(&product).div_exact(b), Some(a.clone()));
    }
    let order = k % 7 + 2;
    for (order, root) in [(2, a.isqrt()), (order, a.iroot_floor(order))] {
        let Some(r) = root else {
            prop_assert!(x.is_negative(), "root {} of {}", order, x);
            continue;
        };
        let (r, above) = (as_number(&r), &as_number(&r) + &Number::from(1));
        prop_assert!(
            !x.is_negative() && !r.is_negative(),
            "root {} of {}",
            order,
            x
        );
        prop_assert!(
            r.checked_pow(order).unwrap() <= *x,
            "root {} of {}",
            order,
            x
        );
        prop_assert!(
            above.checked_pow(order).unwrap() > *x,
            "root {} of {}",
            order,
            x
        );
    }
    prop_assert!(a.iroot_floor(0).is_none());
    let radix = u8::try_from(k % 40).unwrap();
    prop_assert_eq!(a.to_radix_upper(radix), x.to_radix_upper(radix));
    prop_assert_eq!(a.to_decimal(), x.to_decimal());
    let digits = x.abs().to_decimal();
    prop_assert_eq!(Int::from_decimal_digits(&digits), Some(a.abs()));
    Ok(())
}

/// `$v` written under each flag of the formatter: sign, width, fill, alignment, `0`
/// padding and the alternate form, which writes decimal digits as the plain form does.
macro_rules! formats {
    ($v:expr, $width:expr) => {{
        let (v, width) = (&$v, $width);
        vec![
            format!("{v}"),
            format!("{v:?}"),
            format!("{v:#}"),
            format!("{v:+}"),
            format!("{v:width$}"),
            format!("{v:+width$}"),
            format!("{v:0width$}"),
            format!("{v:+0width$}"),
            format!("{v:<0width$}"),
            format!("{v:*<width$}"),
            format!("{v:*<+width$}"),
            format!("{v:*^width$}"),
            format!("{v:*^+width$}"),
            format!("{v:*>width$}"),
            format!("{v:*>+width$}"),
        ]
    }};
}

/// What [`formats!`] writes for `x`, as the formatter writes the primitive integers: the
/// sign before the zeros of `0` padding, whatever the alignment, and the fill around the
/// sign and the digits otherwise, to the right by default.
fn expected_formats(x: &Number, width: usize) -> Vec<String> {
    let digits = x.abs().to_decimal();
    let pad = |width: usize, plus: bool, fill: char, align: char| -> String {
        let sign = if x.is_negative() {
            "-"
        } else if plus {
            "+"
        } else {
            ""
        };
        let n = width.saturating_sub(sign.len() + digits.len());
        let fills = |count: usize| fill.to_string().repeat(count);
        match align {
            '0' => format!("{sign}{}{digits}", "0".repeat(n)),
            '<' => format!("{sign}{digits}{}", fills(n)),
            '^' => format!("{}{sign}{digits}{}", fills(n / 2), fills(n - n / 2)),
            _ => format!("{}{sign}{digits}", fills(n)),
        }
    };
    let text = x.to_decimal();
    vec![
        text.clone(),
        text.clone(),
        text,
        pad(0, true, ' ', '>'),
        pad(width, false, ' ', '>'),
        pad(width, true, ' ', '>'),
        pad(width, false, '0', '0'),
        pad(width, true, '0', '0'),
        pad(width, false, '0', '0'),
        pad(width, false, '*', '<'),
        pad(width, true, '*', '<'),
        pad(width, false, '*', '^'),
        pad(width, true, '*', '^'),
        pad(width, false, '*', '>'),
        pad(width, true, '*', '>'),
    ]
}

proptest! {
    #![proptest_config(config(1024))]

    /// Every public operation of `Int`, which delegates to the engine since #303, against
    /// schoolbook arithmetic, on integers of up to 40 limbs biased toward the edges of the
    /// representations; its writing under every flag of the formatter, against the
    /// schoolbook digits and against `i64`; and equal values built from limbs and from
    /// bytes, which must hash alike.
    #[test]
    fn int_matches_schoolbook_through_its_api(
        (x, a) in int_pairs(),
        (y, b) in int_pairs(),
        k in 0u64..200,
        width in 0usize..120,
    ) {
        check_int(&x, &y, &a, &b, k)?;
        check_int(&x, &x, &a, &a, k)?;
        check_int(&x, &Number::ZERO, &a, &Int::ZERO, k)?;
        let written = formats!(a, width);
        prop_assert_eq!(&written, &expected_formats(&x, width));
        if let Some(v) = x.to_i64() {
            prop_assert_eq!(&written, &formats!(v, width));
        }
        let set: HashSet<Int> = [a.clone(), as_int(&x)].into_iter().collect();
        prop_assert_eq!(set.len(), 1);
    }

    #[test]
    fn int_converts_machine_integers_as_schoolbook(v in any::<i128>()) {
        prop_assert!(as_number(&Int::from(v)) == Number::from(v));
        prop_assert!(as_number(&Int::from(v as i64)) == Number::from(v as i64));
        prop_assert!(as_number(&Int::from(v as u64)) == Number::from(v as u64));
        prop_assert!(as_number(&Int::from(v as i32)) == Number::from(v as i32));
        prop_assert!(as_number(&Int::from(v as u32)) == Number::from(v as u32));
        prop_assert!(as_number(&Int::ZERO) == Number::ZERO);
        prop_assert!(as_number(&Int::ONE) == Number::from(1));
    }
}

// ---------------------------------------------------------------------------
// The integer engine (#296) against schoolbook arithmetic
// ---------------------------------------------------------------------------

/// The engine's copy of the schoolbook `x`, through its bytes.
fn engine(x: &Number) -> Integer {
    let (negative, magnitude) = x.to_sign_magnitude_le();
    Integer::from_sign_magnitude_le(negative, &magnitude)
}

/// The schoolbook copy of the engine's `a`, through its bytes.
fn number(a: &Integer) -> Number {
    let (negative, magnitude) = a.to_sign_magnitude_le();
    Number::from_sign_magnitude_le(negative, &magnitude)
}

/// Whether the engine's `a` and the schoolbook `x` are the same integer.
fn same(a: &Integer, x: &Number) -> bool {
    a.to_sign_magnitude_le() == x.to_sign_magnitude_le()
}

/// Little-endian limbs biased toward the edges of the representations: limbs of 0, 1,
/// `2^63` and `2^64 - 1`, and lengths around the two limbs that the engine keeps inline.
fn edge_limbs() -> impl Strategy<Value = Vec<u64>> {
    let limb = prop_oneof![
        3 => any::<u64>(),
        1 => Just(0u64),
        1 => Just(1u64),
        1 => Just(1u64 << 63),
        1 => Just(u64::MAX),
    ];
    prop_oneof![
        4 => prop::collection::vec(limb.clone(), 0..=5),
        1 => prop::collection::vec(limb, 6..=40),
    ]
}

/// An integer of either sign from [`edge_limbs`], in schoolbook arithmetic and in the
/// engine, each built from the limbs by its own code.
fn engine_pairs() -> impl Strategy<Value = (Number, Integer)> {
    (any::<bool>(), edge_limbs()).prop_map(|(negative, limbs)| {
        let (x, a) = (
            Number::from_limbs_le(&limbs),
            Integer::from_limbs_le(&limbs),
        );
        if negative { (-x, -a) } else { (x, a) }
    })
}

/// Checks every form of `a + b` and `a - b`, and the comparisons, against `x` and `y`.
fn check_additive(x: &Number, y: &Number, a: &Integer, b: &Integer) -> Result<(), TestCaseError> {
    let (sum, difference) = (x + y, x - y);
    prop_assert!(same(&(a + b), &sum), "{} + {}", x, y);
    prop_assert!(same(&(a.clone() + b), &sum), "owned {} + {}", x, y);
    prop_assert!(same(&(a + b.clone()), &sum), "{} + owned {}", x, y);
    prop_assert!(
        same(&(a.clone() + b.clone()), &sum),
        "owned {} + owned {}",
        x,
        y
    );
    prop_assert!(same(&a.try_add(b).unwrap(), &sum));
    prop_assert!(same(&(a - b), &difference), "{} - {}", x, y);
    prop_assert!(same(&(a.clone() - b), &difference), "owned {} - {}", x, y);
    prop_assert!(same(&(a - b.clone()), &difference), "{} - owned {}", x, y);
    prop_assert!(
        same(&(a.clone() - b.clone()), &difference),
        "owned {} - owned {}",
        x,
        y
    );
    prop_assert!(same(&a.try_sub(b).unwrap(), &difference));
    prop_assert_eq!(a.cmp(b), x.cmp(y));
    prop_assert_eq!(a == b, x == y);
    Ok(())
}

/// Checks the shifts by `k`, and the bits, signs and conversions of `a`, against `x`.
fn check_bits(x: &Number, a: &Integer, k: u64, i: u64) -> Result<(), TestCaseError> {
    prop_assert!(same(&a.shr_floor(k), &x.shr_floor(k)), "{} >> {}", x, k);
    prop_assert!(same(&a.shr_ceil(k), &x.shr_ceil(k)), "ceil {} >> {}", x, k);
    match (a.checked_shl(k), x.checked_shl(k)) {
        (Ok(shifted), Ok(want)) => prop_assert!(same(&shifted, &want), "{} << {}", x, k),
        (got, want) => prop_assert_eq!(got.err(), want.err()),
    }
    prop_assert_eq!(a.bit_length(), x.bit_length());
    prop_assert_eq!(a.trailing_zeros(), x.trailing_zeros());
    prop_assert_eq!(a.is_odd(), x.is_odd());
    let lowest = x.trailing_zeros().unwrap_or(0);
    for bit in [
        0,
        1,
        63,
        64,
        65,
        127,
        128,
        129,
        i,
        x.bit_length(),
        lowest,
        lowest + 1,
    ] {
        prop_assert_eq!(a.test_bit(bit), x.test_bit(bit), "bit {} of {}", bit, x);
    }
    let signs = (a.is_zero(), a.is_negative(), a.is_positive());
    prop_assert_eq!(signs, (x.is_zero(), x.is_negative(), x.is_positive()));
    prop_assert!(same(&-a, &-x) && same(&-a.clone(), &-x) && same(&a.abs(), &x.abs()));
    prop_assert_eq!(a.to_u64(), x.to_u64());
    prop_assert_eq!(a.to_i64(), x.to_i64());
    prop_assert_eq!(a.to_sign_magnitude_le(), x.to_sign_magnitude_le());
    Ok(())
}

proptest! {
    #![proptest_config(config(1024))]

    #[test]
    fn the_engine_adds_and_compares_as_schoolbook(
        (x, a) in engine_pairs(),
        (y, b) in engine_pairs(),
    ) {
        check_additive(&x, &y, &a, &b)?;
    }

    /// Operands that share their top limbs, whose difference cancels them.
    #[test]
    fn the_engine_subtracts_near_operands_as_schoolbook(
        (x, a) in engine_pairs(),
        (d, _) in engine_pairs(),
        low in 0usize..=3,
    ) {
        // `d` cut to its `low` lowest limbs, so that `x + d` keeps the top limbs of `x`.
        let (negative, bytes) = d.to_sign_magnitude_le();
        let d = Number::from_sign_magnitude_le(negative, &bytes[..bytes.len().min(8 * low)]);
        let y = &x + &d;
        check_additive(&x, &y, &a, &engine(&y))?;
        check_additive(&y, &x, &engine(&y), &a)?;
        check_additive(&x, &x, &a, &a.clone())?;
    }

    #[test]
    fn the_engine_shifts_and_reads_bits_as_schoolbook(
        (x, a) in engine_pairs(),
        k in prop_oneof![4 => 0u64..300, 1 => 300u64..3_000],
        i in 0u64..3_000,
    ) {
        check_bits(&x, &a, k, i)?;
    }

    #[test]
    fn the_engine_converts_as_schoolbook(
        v in any::<i128>(),
        w in any::<i64>(),
        u in any::<u64>(),
        negative in any::<bool>(),
        bytes in prop::collection::vec(any::<u8>(), 0..=40),
    ) {
        prop_assert!(same(&Integer::from(v), &Number::from(v)));
        prop_assert!(same(&Integer::from(w), &Number::from(w)));
        prop_assert!(same(&Integer::from(u), &Number::from(u)));
        prop_assert!(same(
            &Integer::from_sign_magnitude_le(negative, &bytes),
            &Number::from_sign_magnitude_le(negative, &bytes),
        ));
        let limbs: Vec<u64> = bytes
            .chunks(8)
            .map(|chunk| {
                let mut word = [0; 8];
                word[..chunk.len()].copy_from_slice(chunk);
                u64::from_le_bytes(word)
            })
            .collect();
        prop_assert!(same(&Integer::from_limbs_le(&limbs), &Number::from_limbs_le(&limbs)));
    }
}

/// The integers at the edges of the representations, all pairs: 0, ±1, ±(2^(64 k) - 1),
/// ±2^(64 k) and ±(2^(64 k) + 1) for k = 1, 2, 3, and the extremes of `i64` and `i128`.
/// It also checks [`MAX_BITS`]: the engine refuses a shift exactly where `Int` of 3.0.1
/// did, as the schoolbook does.
#[test]
fn the_engine_matches_schoolbook_at_the_limb_boundaries() {
    let one = Number::from(1);
    let mut values = vec![
        Number::ZERO,
        one.clone(),
        Number::from(i64::MIN),
        Number::from(i64::MAX),
        Number::from(i128::MIN),
        Number::from(i128::MAX),
    ];
    for k in [64, 128, 192] {
        let p = Number::pow2(k);
        values.extend([&p - &one, p.clone(), &p + &one]);
    }
    let values: Vec<Number> = values.iter().flat_map(|v| [v.clone(), -v]).collect();
    for x in &values {
        let a = engine(x);
        for y in &values {
            check_additive(x, y, &a, &engine(y)).unwrap();
        }
        for k in [
            0,
            1,
            63,
            64,
            65,
            127,
            128,
            129,
            191,
            192,
            193,
            1_000,
            u64::MAX,
        ] {
            check_bits(x, &a, k, k).unwrap();
        }
        if !x.is_zero() {
            let past = MAX_BITS - x.bit_length() + 1;
            assert_eq!(a.checked_shl(past), Err(bigint::Error::TooLarge));
            assert_eq!(x.checked_shl(past), Err(bigint::Error::TooLarge));
        }
    }
    for (a, x) in [
        (Integer::from(i32::MIN), Number::from(i32::MIN)),
        (Integer::from(u32::MAX), Number::from(u32::MAX)),
        (Integer::from(i64::MIN), Number::from(i64::MIN)),
        (Integer::from(u64::MAX), Number::from(u64::MAX)),
        (Integer::from(i128::MIN), Number::from(i128::MIN)),
        (Integer::from(i128::MAX), Number::from(i128::MAX)),
    ] {
        assert!(same(&a, &x), "{x}");
    }
}

// ---------------------------------------------------------------------------
// Products and powers of the engine (#297) against schoolbook arithmetic and residues
// ---------------------------------------------------------------------------

/// Checks `a b` and `a^2`, through `checked_mul`, against `x y` and `x^2`.
fn check_mul(x: &Number, y: &Number, a: &Integer, b: &Integer) -> Result<(), TestCaseError> {
    match (a.checked_mul(b), x.checked_mul(y)) {
        (Ok(product), Ok(want)) => prop_assert!(same(&product, &want), "{} * {}", x, y),
        (got, want) => prop_assert_eq!(got.err(), want.err()),
    }
    let square = a.checked_mul(a).unwrap();
    prop_assert!(same(&square, &x.checked_mul(x).unwrap()), "{}^2", x);
    Ok(())
}

/// Checks `a^e` against `x^e`, refusals included.
fn check_pow(x: &Number, a: &Integer, e: u64) -> Result<(), TestCaseError> {
    match (a.checked_pow(e), x.checked_pow(e)) {
        (Ok(power), Ok(want)) => prop_assert!(same(&power, &want), "{} ** {}", x, e),
        (got, want) => prop_assert_eq!(got.err(), want.err(), "{} ** {}", x, e),
    }
    Ok(())
}

/// Limbs as [`edge_limbs`] draws them, from 1 to 300: past the thresholds of Karatsuba's
/// method and one or two levels of its recursion.
fn long_engine_pairs() -> impl Strategy<Value = (Number, Integer)> {
    let limb = prop_oneof![
        3 => any::<u64>(),
        1 => Just(0u64),
        1 => Just(u64::MAX),
    ];
    let limbs = prop_oneof![
        1 => prop::collection::vec(limb.clone(), 1..=40),
        2 => prop::collection::vec(limb, 41..=300),
    ];
    (any::<bool>(), limbs).prop_map(|(negative, limbs)| {
        let (x, a) = (
            Number::from_limbs_le(&limbs),
            Integer::from_limbs_le(&limbs),
        );
        if negative { (-x, -a) } else { (x, a) }
    })
}

proptest! {
    #![proptest_config(config(1024))]

    #[test]
    fn the_engine_multiplies_as_schoolbook(
        (x, a) in engine_pairs(),
        (y, b) in engine_pairs(),
    ) {
        check_mul(&x, &y, &a, &b)?;
    }

    /// Bases at the edges of the representations, and small bases times powers of 2, as
    /// those of `10^k` and `6^k`, with powers of up to `2^16` bits.
    #[test]
    fn the_engine_raises_to_powers_as_schoolbook(
        (x, a) in engine_pairs(),
        small in -50i64..=50,
        shift in prop_oneof![3 => Just(0u64), 1 => 0u64..200],
        e in 0u64..=4_000,
    ) {
        check_pow(&x, &a, e.min(65_536 / x.bit_length().max(1)))?;
        let base = Number::from(small).checked_shl(shift).unwrap();
        check_pow(&base, &engine(&base), e.min(65_536 / base.bit_length().max(1)))?;
    }
}

/// Checks `Integer::cmp_products(a, b, c, d)` against the order of the schoolbook products
/// `x y` and `z w`.
fn check_cmp_products(x: &Number, y: &Number, z: &Number, w: &Number) -> Result<(), TestCaseError> {
    let want = x.checked_mul(y).unwrap().cmp(&z.checked_mul(w).unwrap());
    let got = Integer::cmp_products(&engine(x), &engine(y), &engine(z), &engine(w));
    prop_assert_eq!(got, want, "{} {} against {} {}", x, y, z, w);
    Ok(())
}

proptest! {
    #![proptest_config(config(1024))]

    /// Products of every sign and of zero, and products whose bit lengths are equal or one
    /// apart, which the bit lengths of the factors alone do not order: `x 2^s y` against
    /// `x y 2^s`, and its neighbours.
    #[test]
    fn the_engine_compares_products_as_schoolbook(
        (x, _) in engine_pairs(),
        (y, _) in engine_pairs(),
        (z, _) in engine_pairs(),
        (w, _) in engine_pairs(),
        shift in 0u64..130,
    ) {
        check_cmp_products(&x, &y, &z, &w)?;
        check_cmp_products(&x, &y, &y, &x)?;
        let one = Number::from(1);
        let scaled = x.checked_shl(shift).unwrap();
        let wide = y.checked_shl(shift).unwrap();
        for v in [&scaled - &one, scaled.clone(), &scaled + &one] {
            check_cmp_products(&v, &y, &x, &wide)?;
            check_cmp_products(&x, &wide, &v, &y)?;
            check_cmp_products(&v, &y, &z, &w)?;
        }
    }
}

proptest! {
    #![proptest_config(config(128))]

    #[test]
    fn the_engine_multiplies_long_operands_as_schoolbook(
        (x, a) in long_engine_pairs(),
        (y, b) in long_engine_pairs(),
    ) {
        check_mul(&x, &y, &a, &b)?;
    }
}

/// Whether `PROPTEST_CASES` asks for 4,096 cases or more, as the CI job `rigor` does.
fn rigorous() -> bool {
    std::env::var("PROPTEST_CASES")
        .ok()
        .and_then(|value| value.parse::<u32>().ok())
        .is_some_and(|cases| cases >= 4_096)
}

/// The products and squares of the engine, by [`check_limbs_product`], at the lengths of
/// the ticket, from 1 to 4,000 limbs: balanced and unbalanced operands of random limbs, all
/// ones, and powers of 2. Every length runs in the CI job `rigor`; other runs, under
/// emulated CPUs among them, take every length to 160, every 37th above, and the lengths
/// around each power of 2.
#[test]
fn the_engine_multiplies_at_every_length_to_4000() {
    let lengths: Vec<usize> = if rigorous() {
        (1..=4_000).collect()
    } else {
        let mut lengths: Vec<usize> = (1..=160).chain((161..=4_000).step_by(37)).collect();
        for k in 5..=11 {
            lengths.extend([(1 << k) - 1, 1 << k, (1 << k) + 1, 3 << (k - 1)]);
        }
        lengths.push(4_000);
        lengths.sort_unstable();
        lengths.dedup();
        lengths
    };
    let mut state = 0x297u64;
    let mut random = |n: usize| splitmix_limbs(&mut state, n);
    let check = check_limbs_product;
    for n in lengths {
        let (a, b) = (random(n), random(n));
        let short = random(n / 3 + 1);
        let ones = vec![u64::MAX; n];
        let mut top = vec![0; n];
        top[n - 1] = 1 << 63;
        let negative = n % 2 == 1;
        check(&a, &b, negative);
        check(&a, &short, !negative);
        check(&a, &a, negative);
        check(&ones, &ones, false);
        check(&ones, &ones[..n / 2 + 1], true);
        check(&top, &top, false);
        check(&top, &a, negative);
    }
}

/// `n` limbs of SplitMix64 from `state`.
fn splitmix_limbs(state: &mut u64, n: usize) -> Vec<u64> {
    (0..n)
        .map(|_| {
            *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = *state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        })
        .collect()
}

/// The moduli of the residue checks: four primes below `2^64`, the largest of them the
/// largest prime below `2^64`, and then `2^64` itself.
const PRIMES: [u64; 4] = [(1 << 61) - 1, (1 << 62) - 57, (1 << 63) - 25, u64::MAX - 58];

/// `x` modulo each prime of [`PRIMES`], and then modulo `2^64`, from the bytes of `x`
/// alone: Horner's rule over its limbs from the top, one `u128` remainder per limb. Two
/// integers whose difference is below the product of the moduli, about `2^311`, are equal
/// when their residues are; for a wrong result to pass, its error would have to be a
/// multiple of that product.
fn residues(x: &Integer) -> [u64; 5] {
    let (negative, bytes) = x.to_sign_magnitude_le();
    let limbs: Vec<u64> = bytes
        .chunks(8)
        .map(|chunk| {
            let mut word = [0; 8];
            word[..chunk.len()].copy_from_slice(chunk);
            u64::from_le_bytes(word)
        })
        .collect();
    let mut out = [0; 5];
    for (slot, &p) in out.iter_mut().zip(&PRIMES) {
        let p = u128::from(p);
        let r = limbs
            .iter()
            .rev()
            .fold(0, |h, &limb| ((h << 64) | u128::from(limb)) % p);
        *slot = if negative && r != 0 { p - r } else { r } as u64;
    }
    let low = limbs.first().copied().unwrap_or(0);
    out[4] = if negative { low.wrapping_neg() } else { low };
    out
}

/// The residues of a sum, from those of its terms.
fn residue_sum(a: [u64; 5], b: [u64; 5]) -> [u64; 5] {
    let mut out = [0; 5];
    for i in 0..4 {
        let p = u128::from(PRIMES[i]);
        out[i] = ((u128::from(a[i]) + u128::from(b[i])) % p) as u64;
    }
    out[4] = a[4].wrapping_add(b[4]);
    out
}

/// The residues of a product, from those of its factors.
fn residue_product(a: [u64; 5], b: [u64; 5]) -> [u64; 5] {
    let mut out = [0; 5];
    for i in 0..4 {
        let p = u128::from(PRIMES[i]);
        out[i] = (u128::from(a[i]) * u128::from(b[i]) % p) as u64;
    }
    out[4] = a[4].wrapping_mul(b[4]);
    out
}

/// The product of the engine for the magnitudes `a` and `b`, `a` negated when `negative`,
/// against what the factors fix of it, for operands too long for the schoolbook: its
/// residues, its sign and its bit length, which is `bits(x) + bits(y) - 1` or
/// `bits(x) + bits(y)`.
fn check_limbs_product(a: &[u64], b: &[u64], negative: bool) {
    let (mut x, y) = (Integer::from_limbs_le(a), Integer::from_limbs_le(b));
    if negative {
        x = -x;
    }
    let product = x.checked_mul(&y).unwrap();
    let shape = format!("{} x {} limbs", a.len(), b.len());
    assert_eq!(
        residues(&product),
        residue_product(residues(&x), residues(&y)),
        "{shape}"
    );
    if x.is_zero() || y.is_zero() {
        assert!(product.is_zero(), "{shape}");
        return;
    }
    assert_eq!(product.is_negative(), negative, "{shape}");
    let bits = x.bit_length() + y.bit_length();
    assert!(
        product.bit_length() == bits || product.bit_length() == bits - 1,
        "{shape}"
    );
}

/// The products and squares of Toom-3, by [`check_limbs_product`], from 100 to 20,000
/// limbs (#298). For
/// `a` of `n` limbs and `k = ceil(n / 3)`, `b` takes the lengths where the methods change:
/// `n`, `2k + 1` (`toom33` with a top part of one limb), `2k` and `ceil(n / 2) + 1` (the
/// two ends of `toom32`), and `ceil(n / 2)` (by blocks). Then squares, all ones, a single
/// top bit, and an operand whose value at -1 is negative: a middle part of ones between
/// parts of ones in their lowest bit only. The job `rigor` takes every length to 600 and
/// every 97th above. Other runs, under emulated CPUs among them, take the lengths around
/// the thresholds of Toom-3 (128 limbs for products, 160 for squares), around those where
/// its products of `k + 1` limbs run Toom-3 again (379 and 475) and a level deeper (1,135
/// and 1,423), and a few up to 20,000.
#[test]
fn the_engine_multiplies_from_100_to_20000_limbs() {
    let lengths: Vec<usize> = if rigorous() {
        (100..=600)
            .chain((601..20_000).step_by(97))
            .chain([20_000])
            .collect()
    } else {
        vec![
            100, 127, 128, 129, 159, 160, 161, 255, 256, 257, 378, 379, 380, 474, 475, 476, 1_135,
            1_136, 1_423, 1_424, 3_001, 8_191, 16_384, 20_000,
        ]
    };
    let mut state = 0x298u64;
    let mut random = |n: usize| splitmix_limbs(&mut state, n);
    let check = check_limbs_product;
    for n in lengths {
        let k = n.div_ceil(3);
        let a = random(n);
        let negative = n % 2 == 1;
        for bn in [n, 2 * k + 1, 2 * k, n.div_ceil(2) + 1, n.div_ceil(2)] {
            check(&a, &random(bn), negative);
        }
        check(&a, &a, !negative);
        let ones = vec![u64::MAX; n];
        check(&ones, &ones, false);
        check(&ones, &ones[..2 * k], true);
        let mut top = vec![0; n];
        top[n - 1] = 1 << 63;
        check(&top, &top, false);
        let mut dip = vec![1; n];
        dip[k..2 * k].fill(u64::MAX);
        check(&dip, &a, negative);
        check(&dip, &dip, false);
    }
}

/// The products and squares of the engine by number-theoretic transforms, by
/// [`check_limbs_product`] (#299). The lengths lie around the first sums that may take them (3,900 limbs in
/// all for products, 4,600 for squares), around their crossings with Toom-3 and where the
/// transforms double, and at 10^5 and 10^6 decimal digits, 5,191 and 51,906 limbs; the job
/// `rigor` adds 10^7 digits, 519,052 limbs. Each length takes random limbs, a product one
/// limb shorter, a square, the product and square of all ones, whose coefficients are the
/// largest the convolution can reach and so press on the bound of Garner's method, and a
/// product by a third of the length, which goes by blocks.
#[test]
fn the_engine_multiplies_by_transforms() {
    let mut lengths = vec![
        1_949, 1_950, 2_048, 2_049, 2_299, 2_300, 3_000, 3_300, 4_097, 5_150, 5_350, 8_600, 9_000,
        16_385, 5_191, 51_906,
    ];
    if rigorous() {
        lengths.push(519_052);
    }
    let mut state = 0x299u64;
    let check = check_limbs_product;
    for n in lengths {
        let a = splitmix_limbs(&mut state, n);
        let b = splitmix_limbs(&mut state, n);
        check(&a, &b, n % 2 == 1);
        check(&a, &b[..n - 1], false);
        check(&a, &a, false);
        let ones = vec![u64::MAX; n];
        check(&ones, &ones, true);
        check(&ones, &ones[..n - 1], false);
        check(&a, &ones[..n.div_ceil(3)], false);
    }
}

/// The fingerprint of the magnitude of `x`, as `scripts/engine_product_fingerprints.py`
/// computes it: its little-endian limbs, up to the top nonzero one, folded from the lowest
/// by `h = h K + limb` modulo `2^64`, with `K = 0x9e37_79b9_7f4a_7c15`.
fn fingerprint(x: &Integer) -> u64 {
    let (_, bytes) = x.to_sign_magnitude_le();
    bytes.chunks(8).fold(0, |h: u64, chunk| {
        let mut limb = [0; 8];
        limb[..chunk.len()].copy_from_slice(chunk);
        h.wrapping_mul(0x9e37_79b9_7f4a_7c15)
            .wrapping_add(u64::from_le_bytes(limb))
    })
}

/// The products by transforms against CPython's `int`, an oracle independent of the
/// engine, exact where the residues are not (#299): `scripts/engine_product_fingerprints.py` multiplied the operands of
/// 10^5, 10^6 and 10^7 decimal digits that `splitmix_limbs` gives from the seed `0x299`,
/// `a` and then `b`, and printed the fingerprints of `a b`, `a^2` and the square of all
/// ones. 10^7 digits run in the job `rigor` alone.
#[test]
fn products_by_transforms_match_cpython() {
    const FINGERPRINTS: [(usize, [u64; 3]); 3] = [
        (
            5_191,
            [
                0x389c_de7e_fe67_8765,
                0x0e23_7cae_e181_8b2c,
                0xbc2c_3395_dd64_44a1,
            ],
        ),
        (
            51_906,
            [
                0xba9b_0329_ba02_ff06,
                0x50c5_b5b7_a0e0_10ec,
                0x4424_6d17_cd75_17c2,
            ],
        ),
        (
            519_052,
            [
                0x2abb_f800_16fb_e225,
                0x162c_367d_e147_182c,
                0x96ac_3465_16c6_229c,
            ],
        ),
    ];
    for (n, want) in FINGERPRINTS {
        if n > 100_000 && !rigorous() {
            continue;
        }
        let mut state = 0x299u64;
        let a = Integer::from_limbs_le(&splitmix_limbs(&mut state, n));
        let b = Integer::from_limbs_le(&splitmix_limbs(&mut state, n));
        let ones = Integer::from_limbs_le(&vec![u64::MAX; n]);
        let got = [
            fingerprint(&a.checked_mul(&b).unwrap()),
            fingerprint(&a.checked_mul(&a).unwrap()),
            fingerprint(&ones.checked_mul(&ones).unwrap()),
        ];
        assert_eq!(got, want, "{n} limbs");
    }
}

/// Powers at the edges of the lifted base of one limb, `w^k < 2^64`, and of the refusal
/// at [`MAX_BITS`], against schoolbook powers.
#[test]
fn the_engine_raises_to_powers_as_schoolbook_at_the_edges() {
    let three_40 = 3u64.pow(40);
    let one = Number::from(1);
    let bases: Vec<Number> = [
        Number::from(2),
        Number::from(3),
        Number::from(-3),
        Number::from(5),
        Number::from(10),
        Number::from(-10),
        Number::from(12),
        Number::from(three_40),
        Number::from(u64::MAX),
        &Number::pow2(64) + &one,
        Number::from(3).checked_shl(64).unwrap(),
        Number::from(3).checked_shl(200).unwrap(),
        Number::from(i128::MAX),
        Number::pow2(127),
        &Number::pow2(127) + &one,
        Number::from_limbs_le(&[0x1234_5678_9abc_def1, 0xfedc_ba98_7654_3211, 7]),
        // Bases whose powers just past `bits * exp = 128` pass 2^128: 31^26, 1023^13,
        // (2^26 - 1)^5 and (2^43 - 1)^3 have 129 or 130 bits.
        Number::from(31),
        Number::from(1023),
        &Number::pow2(26) - &one,
        &Number::pow2(43) - &one,
    ]
    .into_iter()
    .collect();
    for x in &bases {
        let a = engine(x);
        for e in [
            0, 1, 2, 3, 4, 5, 6, 7, 8, 15, 16, 17, 27, 39, 40, 41, 63, 64, 65, 79, 80, 81, 127,
            128, 129, 1_000, 4_097,
        ] {
            check_pow(x, &a, e).unwrap();
        }
        // Around the powers of at most 128 bits, which stay in `u128`.
        let edge = 128 / x.bit_length();
        for e in edge.saturating_sub(1)..=edge + 2 {
            check_pow(x, &a, e).unwrap();
        }
        // The largest exponent that `Int` accepts, and the next one; only the refusal runs.
        let past = MAX_BITS / x.bit_length() + 1;
        assert_eq!(a.checked_pow(past).err(), x.checked_pow(past).err(), "{x}");
        assert_eq!(a.checked_pow(past), Err(bigint::Error::TooLarge));
        assert_eq!(a.checked_pow(u64::MAX), Err(bigint::Error::TooLarge));
    }
    for e in [0, 1, 2, 3, u64::MAX] {
        for x in [Number::ZERO, one.clone(), -&one] {
            check_pow(&x, &engine(&x), e).unwrap();
        }
    }
    // 10^100,000, as the telemetry has it; 3^209,590, of as many digits, whose last square
    // goes by transforms on the pool, from a scratch sized by the largest square; and a
    // base of 40 limbs, whose products by the base run by blocks of Karatsuba's method.
    check_pow(&Number::from(10), &Integer::from(10), 100_000).unwrap();
    check_pow(&Number::from(3), &Integer::from(3), 209_590).unwrap();
    let wide = Number::from_limbs_le(&[0x9e37_79b9_7f4a_7c15; 40]);
    for e in [2, 3, 5, 7, 100] {
        check_pow(&wide, &engine(&wide), e).unwrap();
    }
}

// ---------------------------------------------------------------------------
// Division of the engine (#300) against its definition
// ---------------------------------------------------------------------------

/// Checks the divisions of `a` by `b`, whose schoolbook values are `x` and `y`, by what
/// defines them, in schoolbook arithmetic: `divmod_floor` gives `q` and `r` with
/// `q y + r = x`, `r` zero or of the sign of `y`, and `|r| < |y|`. `div_floor`, `div_ceil`
/// and `div_floor_ceil` must then give `q` and `q + 1` or `q`, and `div_exact` of the
/// schoolbook `x y` by `b` must give `a`. A zero divisor gives `None` everywhere.
fn check_div(x: &Number, y: &Number, a: &Integer, b: &Integer) -> Result<(), TestCaseError> {
    if y.is_zero() {
        prop_assert!(a.div_floor(b).is_none() && a.div_ceil(b).is_none());
        prop_assert!(a.div_floor_ceil(b).is_none() && a.divmod_floor(b).is_none());
        prop_assert!(a.div_exact(b).is_none());
        return Ok(());
    }
    let (q, r) = a.divmod_floor(b).unwrap();
    let (qx, rx) = (number(&q), number(&r));
    prop_assert_eq!(
        &qx.checked_mul(y).unwrap() + &rx,
        x.clone(),
        "{} divmod {}",
        x,
        y
    );
    prop_assert!(
        rx.is_zero() || rx.is_negative() == y.is_negative(),
        "{} % {}",
        x,
        y
    );
    prop_assert!(rx.abs() < y.abs(), "{} % {}", x, y);
    let ceil = if r.is_zero() {
        q.clone()
    } else {
        &q + &Integer::ONE
    };
    prop_assert_eq!(a.div_floor(b), Some(q.clone()), "{} // {}", x, y);
    prop_assert_eq!(a.div_ceil(b), Some(ceil.clone()), "{} ceil/ {}", x, y);
    prop_assert_eq!(
        a.div_floor_ceil(b),
        Some((q, ceil)),
        "{} floor_ceil {}",
        x,
        y
    );
    let product = engine(&x.checked_mul(y).unwrap());
    prop_assert_eq!(
        product.div_exact(b),
        Some(a.clone()),
        "{} * {} / {}",
        x,
        y,
        y
    );
    Ok(())
}

/// A numerator and a divisor of either sign for the long divisions: a divisor of 1 to 200
/// limbs, as [`long_engine_pairs`] draws them and with top limbs of `2^63`, and a quotient
/// of 1 to 250 limbs, which pass the threshold of Burnikel and Ziegler's method (48 limbs)
/// and a level of its recursion. The numerator is `q d + r` for the remainder 0, the
/// largest remainder `d - 1`, or limbs of up to 200, below `d` or not.
fn division_pairs() -> impl Strategy<Value = (Number, Number)> {
    let limb = prop_oneof![
        3 => any::<u64>(),
        1 => Just(0u64),
        1 => Just(u64::MAX),
        1 => Just(1u64 << 63),
    ];
    let limbs = |len: std::ops::RangeInclusive<usize>| prop::collection::vec(limb.clone(), len);
    (
        (any::<bool>(), any::<bool>(), 0u8..3),
        limbs(1..=200),
        limbs(1..=250),
        limbs(0..=200),
    )
        .prop_map(|((negative_a, negative_d, kind), d, q, r)| {
            let one = Number::from(1);
            let d = Number::from_limbs_le(&d);
            let d = if d.is_zero() { one.clone() } else { d };
            let r = match kind {
                0 => Number::ZERO,
                1 => &d - &one,
                _ => Number::from_limbs_le(&r),
            };
            let a = &Number::from_limbs_le(&q).checked_mul(&d).unwrap() + &r;
            (
                if negative_a { -a } else { a },
                if negative_d { -d } else { d },
            )
        })
}

proptest! {
    #![proptest_config(config(1024))]

    #[test]
    fn the_engine_divides_as_schoolbook(
        (x, a) in engine_pairs(),
        (y, b) in engine_pairs(),
    ) {
        check_div(&x, &y, &a, &b)?;
    }
}

proptest! {
    #![proptest_config(config(128))]

    #[test]
    fn the_engine_divides_long_operands_as_schoolbook((x, y) in division_pairs()) {
        check_div(&x, &y, &engine(&x), &engine(&y))?;
    }
}

/// The divisions of the engine, by [`check_div`], between the integers at the edges of its
/// representations, of both signs: zero, one limb, the two limbs kept inline and the three
/// of the heap, and the cases of the schoolbook whose estimate is one too large (`B^3` by
/// `2^63 B^2 + 1`) and whose top limbs match the divisor's (`2^63 B^3 + 5 B^2` by
/// `2^63 B^2 + 5 B + 1`).
#[test]
fn the_engine_divides_at_the_edges() {
    let mut naturals: Vec<Number> = [
        &[][..],
        &[1],
        &[2],
        &[3],
        &[7],
        &[1 << 63],
        &[u64::MAX],
        &[0, 1],
        &[1, 1],
        &[0, 1 << 63],
        &[u64::MAX, u64::MAX],
        &[0, 0, 1],
        &[1, 0, 1],
        &[u64::MAX, u64::MAX, u64::MAX],
        &[0, 0, 0, 1],
        &[1, 0, 1 << 63],
        &[0, 0, 5, 1 << 63],
        &[1, 5, 1 << 63],
        &[2, 1],
        &[0, 5],
    ]
    .iter()
    .map(|limbs| Number::from_limbs_le(limbs))
    .collect();
    naturals.push(Number::from(10).checked_pow(40).unwrap());
    naturals.push(Number::from(3).checked_pow(100).unwrap());
    let integers: Vec<Number> = naturals
        .iter()
        .flat_map(|x| [x.clone(), -x.clone()])
        .collect();
    for x in &integers {
        for y in &integers {
            check_div(x, y, &engine(x), &engine(y)).unwrap();
        }
    }
}

/// Checks `divmod_floor` of `a` by `b != 0`, for operands too long for the schoolbook: by
/// the engine's own products, `q b + r = a` with `0 <= r < b` for `b > 0` and `b < r <= 0`
/// for `b < 0`, and by the residues of `a`, `q`, `b` and `r`, which need no product of the
/// engine. `div_floor`, `div_ceil` and `div_floor_ceil` must then agree with `q` and `r`,
/// and `q b` must divide exactly by `b`.
fn check_div_by_identity(a: &Integer, b: &Integer) {
    let shape = format!("{} by {} bits", a.bit_length(), b.bit_length());
    let (q, r) = a.divmod_floor(b).unwrap();
    let qb = q.checked_mul(b).unwrap();
    assert_eq!(&qb + &r, *a, "{shape}");
    if b.is_positive() {
        assert!(!r.is_negative() && r < *b, "{shape}");
    } else {
        assert!(!r.is_positive() && r > *b, "{shape}");
    }
    assert_eq!(
        residues(a),
        residue_sum(residue_product(residues(&q), residues(b)), residues(&r)),
        "{shape}"
    );
    let ceil = if r.is_zero() {
        q.clone()
    } else {
        &q + &Integer::ONE
    };
    assert_eq!(a.div_floor(b), Some(q.clone()), "{shape}");
    assert_eq!(a.div_ceil(b), Some(ceil.clone()), "{shape}");
    assert_eq!(a.div_floor_ceil(b), Some((q.clone(), ceil)), "{shape}");
    assert_eq!(qb.div_exact(b), Some(q), "{shape}");
}

/// The divisions of the engine, by [`check_div_by_identity`], at divisor lengths around the
/// thresholds of the products (32, 128) and of Burnikel and Ziegler's method (48 and its
/// halvings), each with quotients of one limb, half, as many, twice and three times as many
/// as the divisor: random limbs, numerators `q d + d - 1`, and divisors with all their low
/// limbs at ones under a top limb of `2^63`. The job `rigor` takes every divisor length to
/// 300 and every 97th to 3,000.
#[test]
fn the_engine_divides_at_every_shape_to_3000_limbs() {
    let lengths: Vec<usize> = if rigorous() {
        (1..=300).chain((301..=3_000).step_by(97)).collect()
    } else {
        vec![
            1, 2, 3, 4, 5, 8, 16, 31, 32, 33, 47, 48, 49, 50, 63, 64, 65, 95, 96, 97, 127, 128,
            129, 191, 192, 193, 255, 256, 257, 500, 1_000, 2_000,
        ]
    };
    let mut state = 0x300u64;
    for dn in lengths {
        let mut quotients = vec![
            1,
            dn / 2,
            dn.saturating_sub(1),
            dn,
            dn + 1,
            2 * dn,
            3 * dn + 5,
        ];
        quotients.retain(|&qn| qn >= 1);
        quotients.sort_unstable();
        quotients.dedup();
        let d = splitmix_limbs(&mut state, dn);
        let mut steep = vec![u64::MAX; dn];
        steep[dn - 1] = 1 << 63;
        for divisor in [d, steep] {
            let y = Integer::from_limbs_le(&divisor);
            if y.is_zero() {
                continue;
            }
            for &qn in &quotients {
                let x = Integer::from_limbs_le(&splitmix_limbs(&mut state, dn + qn - 1));
                let q = Integer::from_limbs_le(&splitmix_limbs(&mut state, qn));
                let near = &(&q.checked_mul(&y).unwrap() + &y) - &Integer::ONE;
                for x in [x, near] {
                    check_div_by_identity(&x, &y);
                    check_div_by_identity(&-&x, &y);
                    check_div_by_identity(&x, &-&y);
                }
            }
        }
    }
}

/// The divisions of the engine against CPython's `int`, an oracle independent of the
/// engine (#300): `scripts/engine_division_fingerprints.py` divided the operands of
/// 2 x 10^5 by 10^5, 2 x 10^6 by 10^6 and 2 x 10^7 by 10^7 decimal digits that
/// `splitmix_limbs` gives from the seed `0x300`, the numerator of `2n` limbs and then the
/// divisor of `n`, and printed the fingerprints of the quotients and remainders of
/// `divmod(a, d)`, `divmod(-a, d)` and `divmod(a, s)`, `s` the low `ceil(n / 7)` limbs of
/// `d`. Each quotient times its divisor is then divided exactly. 10^7 digits run in the job
/// `rigor` alone.
#[test]
fn divisions_match_cpython() {
    const FINGERPRINTS: [(usize, [u64; 6]); 3] = [
        (
            5_191,
            [
                0x887f_986c_03ba_5af9,
                0x6314_cd8a_66ec_022c,
                0x10b0_511b_979d_c416,
                0x6c4d_52bc_c362_bd9f,
                0x5970_f531_e378_facc,
                0x522e_8b9c_1a89_6820,
            ],
        ),
        (
            51_906,
            [
                0xc110_b6e0_3c51_17fb,
                0x1dbb_79ae_7740_4e89,
                0xc9fa_1ea7_73c0_7910,
                0xeff0_ae02_173f_ce39,
                0x65fe_7b33_8ca2_1c65,
                0xb5f3_1152_1c8e_dc05,
            ],
        ),
        (
            519_052,
            [
                0xd919_69da_2cea_15ef,
                0x843e_23d4_9092_fc3b,
                0x05a2_ee47_40d6_08fc,
                0xa3ba_854c_8587_7d68,
                0x4146_ed16_3111_df1c,
                0x2fe9_9786_8abb_c854,
            ],
        ),
    ];
    for (n, want) in FINGERPRINTS {
        if n > 100_000 && !rigorous() {
            continue;
        }
        let mut state = 0x300u64;
        let a_limbs = splitmix_limbs(&mut state, 2 * n);
        let d_limbs = splitmix_limbs(&mut state, n);
        let a = Integer::from_limbs_le(&a_limbs);
        let d = Integer::from_limbs_le(&d_limbs);
        let short = Integer::from_limbs_le(&d_limbs[..n.div_ceil(7)]);
        let mut got = [0; 6];
        for (i, (num, den)) in [(a.clone(), &d), (-a.clone(), &d), (a, &short)]
            .into_iter()
            .enumerate()
        {
            let (q, r) = num.divmod_floor(den).unwrap();
            got[2 * i] = fingerprint(&q);
            got[2 * i + 1] = fingerprint(&r);
            let product = q.checked_mul(den).unwrap();
            assert!(
                product.div_exact(den).unwrap() == q,
                "{n} limbs: exact quotient {i}"
            );
        }
        assert_eq!(got, want, "{n} limbs");
    }
}

// ---------------------------------------------------------------------------
// Primes and digits
// ---------------------------------------------------------------------------

/// `primes_up_to` at every limit up to 10^5, against trial division (every 97th limit,
/// and those up to 3,000, in a debug build).
#[test]
fn primes_up_to_matches_trial_division_at_every_limit_to_10_5() {
    let oracle = wide_oracle_primes();
    let step = if cfg!(debug_assertions) { 97 } else { 1 };
    let limits = (0..=3_000u64).chain((3_001..=100_000).step_by(step));
    for limit in limits {
        let count = oracle.partition_point(|&p| p <= limit);
        assert!(
            sieve::primes_up_to(limit).unwrap() == oracle[..count],
            "{limit}"
        );
    }
}

/// The stream counts pi(10^k) for k = 1..9 (OEIS A006880), to 10^7 in a debug build.
#[test]
fn prime_stream_counts_match_known_values() {
    let known = [
        (10u64, 4usize),
        (100, 25),
        (1_000, 168),
        (10_000, 1_229),
        (100_000, 9_592),
        (1_000_000, 78_498),
        (10_000_000, 664_579),
        (100_000_000, 5_761_455),
        (1_000_000_000, 50_847_534),
    ];
    let top = if cfg!(debug_assertions) {
        10_000_000
    } else {
        1_000_000_000
    };
    let mut primes = sieve::Primes::new().peekable();
    let mut count = 0usize;
    for (limit, expected) in known.into_iter().filter(|&(limit, _)| limit <= top) {
        while primes.next_if(|&p| p <= limit).is_some() {
            count += 1;
        }
        assert_eq!(count, expected, "pi({limit})");
    }
}

proptest! {
    #![proptest_config(config(256))]

    #[test]
    fn sieves_match_trial_division(
        limit in 0u64..=ORACLE_LIMIT,
        segment in 1usize..400,
        count in 0usize..3_000,
    ) {
        let oracle = oracle_primes();
        let below: Vec<u64> = oracle.iter().copied().take_while(|&p| p <= limit).collect();
        prop_assert_eq!(sieve::primes_up_to(limit).unwrap(), below);
        let streamed: Vec<u64> = sieve::Primes::with_segment(segment).take(count).collect();
        prop_assert_eq!(&streamed[..], &oracle[..count]);
    }
}

proptest! {
    #![proptest_config(config(64))]

    #[test]
    fn wheel_sieves_match_trial_division_across_segments(
        limit in 0u64..=WIDE_ORACLE_LIMIT,
        segment in prop_oneof![1usize..5_000, Just(sieve::DEFAULT_SEGMENT)],
    ) {
        let oracle = wide_oracle_primes();
        let count = oracle.partition_point(|&p| p <= limit);
        prop_assert!(sieve::primes_up_to(limit).unwrap() == oracle[..count]);
        let streamed: Vec<u64> = sieve::Primes::with_segment(segment).take(count).collect();
        prop_assert!(streamed == oracle[..count]);
    }

    #[test]
    fn growing_segments_match_trial_division(
        limit in 0u64..=WIDE_ORACLE_LIMIT,
        first in prop_oneof![1usize..5_000, Just(sieve::FIRST_SEGMENT)],
        segment in prop_oneof![1usize..5_000, Just(sieve::DEFAULT_SEGMENT)],
    ) {
        // #430: the first segment and its doublings change only the speed.
        let oracle = wide_oracle_primes();
        let count = oracle.partition_point(|&p| p <= limit);
        let streamed: Vec<u64> = sieve::Primes::with_segments(first, segment).take(count).collect();
        prop_assert!(streamed == oracle[..count]);
    }

    #[test]
    fn concatenations_are_the_digits_of_their_terms(
        n_digits in 0usize..2_500,
        base in 2u32..=256,
    ) {
        let mut primes = Vec::new();
        for &p in oracle_primes() {
            if primes.len() >= n_digits {
                break;
            }
            primes.extend(digits_of(p, base.into()));
        }
        primes.truncate(n_digits);
        prop_assert_eq!(digits::concatenation_digits(n_digits, base).unwrap(), primes);
        let mut naturals = Vec::new();
        let mut k = 1u64;
        while naturals.len() < n_digits {
            naturals.extend(digits_of(k, base.into()));
            k += 1;
        }
        naturals.truncate(n_digits);
        prop_assert_eq!(digits::champernowne_digits(n_digits, base).unwrap(), naturals);
    }

    #[test]
    fn copeland_erdos_ascii_is_the_decimal_concatenation(n_digits in 0usize..3_000) {
        let mut text = String::new();
        for &p in oracle_primes() {
            if text.len() >= n_digits {
                break;
            }
            text.push_str(&p.to_string());
        }
        text.truncate(n_digits);
        prop_assert_eq!(digits::copeland_erdos_ascii(n_digits).unwrap(), text.into_bytes());
    }
}

// ---------------------------------------------------------------------------
// Exact rationals and intervals
// ---------------------------------------------------------------------------

/// A rational interval `[lo, hi]` and a point of it, `lo + t (hi - lo)` with `t` in
/// `[0, 1]`.
fn rational_intervals() -> impl Strategy<Value = (Rational, Rational, Rational)> {
    (
        -500i128..500,
        1i128..60,
        -500i128..500,
        1i128..60,
        0i128..=12,
    )
        .prop_map(|(a, b, c, d, t)| {
            let (x, y) = (rational(a, b), rational(c, d));
            let (lo, hi) = if x <= y { (x, y) } else { (y, x) };
            let step = hi.sub(&lo).unwrap().mul(&rational(t, 12)).unwrap();
            let point = lo.add(&step).unwrap();
            (lo, hi, point)
        })
}

proptest! {
    #![proptest_config(config(1024))]

    #[test]
    fn rationals_are_normalized_fractions(
        a in any::<i32>(),
        b in any::<i32>().prop_filter("non-zero", |&b| b != 0),
        c in any::<i32>(),
        d in any::<i32>().prop_filter("non-zero", |&d| d != 0),
    ) {
        let (a, b, c, d) = (i128::from(a), i128::from(b), i128::from(c), i128::from(d));
        let (x, y) = (rational(a, b), rational(c, d));
        for r in [&x, &y] {
            prop_assert!(r.denom().is_positive());
            prop_assert_eq!(r.numer().gcd(r.denom()), Int::ONE);
        }
        prop_assert!(equals(&x, &int(a), &int(b)));
        prop_assert!(equals(&x.add(&y).unwrap(), &int(a * d + c * b), &int(b * d)));
        prop_assert!(equals(&x.sub(&y).unwrap(), &int(a * d - c * b), &int(b * d)));
        prop_assert!(equals(&x.mul(&y).unwrap(), &int(a * c), &int(b * d)));
        if c != 0 {
            prop_assert!(equals(&x.div(&y).unwrap(), &int(a * d), &int(b * c)));
        }
        // a/b - c/d has the sign of (a d - c b) b d.
        let expected = if (b < 0) == (d < 0) {
            (a * d).cmp(&(c * b))
        } else {
            (c * b).cmp(&(a * d))
        };
        prop_assert_eq!(x.cmp(&y), expected);
    }

    #[test]
    fn interval_operations_contain_the_operations_of_their_points(
        (xlo, xhi, x) in rational_intervals(),
        (ylo, yhi, y) in rational_intervals(),
        e in -3i64..6,
    ) {
        let a = ExactInterval::new(xlo.clone(), xhi.clone()).unwrap();
        let b = ExactInterval::new(ylo, yhi).unwrap();
        prop_assert!(a.contains(&x) && b.contains(&y));
        prop_assert!(a.add(&b).unwrap().contains(&x.add(&y).unwrap()));
        prop_assert!(a.sub(&b).unwrap().contains(&x.sub(&y).unwrap()));
        prop_assert!(a.mul(&b).unwrap().contains(&x.mul(&y).unwrap()));
        let zero = Rational::from_int(Int::ZERO);
        if b.contains(&zero) {
            prop_assert!(a.div(&b).is_err());
        } else {
            prop_assert!(a.div(&b).unwrap().contains(&x.div(&y).unwrap()));
        }
        if e >= 0 || !a.contains(&zero) {
            let magnitude = x.pow(e.unsigned_abs()).unwrap();
            let power = if e >= 0 { magnitude } else { magnitude.recip().unwrap() };
            prop_assert!(a.pow(e).unwrap().contains(&power));
        }
        let hull = a.hull(&b);
        prop_assert!(hull.contains(&x) && hull.contains(&y));
        prop_assert!(hull.contains(&xlo) && hull.contains(&xhi));
    }
}

// ---------------------------------------------------------------------------
// Dyadic intervals, constants and transcendental functions
// ---------------------------------------------------------------------------

/// Whether `[lo, hi] * 2^-bits` contains `num / den`, for `den > 0`.
fn encloses(iv: &BinInterval, num: &Int, den: &Int) -> bool {
    let scaled = mul(num, &pow2(iv.bits()));
    mul(iv.lo(), den) <= scaled && scaled <= mul(iv.hi(), den)
}

/// Whether two dyadic intervals share a point.
fn overlap(a: &BinInterval, b: &BinInterval) -> bool {
    let (sa, sb) = (pow2(a.bits()), pow2(b.bits()));
    mul(a.lo(), &sb) <= mul(b.hi(), &sa) && mul(b.lo(), &sa) <= mul(a.hi(), &sb)
}

/// The first 50 decimals of three constants, truncated: the constant lies in
/// `[t, t + 1] / 10^50`.
const PI_50: &str = "314159265358979323846264338327950288419716939937510";
const E_50: &str = "271828182845904523536028747135266249775724709369995";
const LN2_50: &str = "69314718055994530941723212145817656807550013436025";

/// Whether `iv` meets `[t, t + 1] / 10^50`, as every enclosure of the constant must.
fn meets_decimals(iv: &BinInterval, truncated: &str) -> bool {
    let t = Int::from_decimal_digits(truncated).unwrap();
    let (scale, unit) = (ten_pow(50), pow2(iv.bits()));
    mul(iv.lo(), &scale) <= mul(&(&t + &Int::ONE), &unit) && mul(&t, &unit) <= mul(iv.hi(), &scale)
}

proptest! {
    #![proptest_config(config(512))]

    #[test]
    fn dyadic_operations_enclose_exact_results(
        a in -100_000i64..100_000,
        da in 1i64..5_000,
        b in -100_000i64..100_000,
        db in 1i64..5_000,
        bits in 0i64..160,
    ) {
        let (an, ad, bn, bd) = (Int::from(a), Int::from(da), Int::from(b), Int::from(db));
        let x = bi::iv_from_rational(&an, &ad, bits).unwrap();
        let y = bi::iv_from_rational(&bn, &bd, bits).unwrap();
        prop_assert!(encloses(&x, &an, &ad) && encloses(&y, &bn, &bd));
        prop_assert!(x.hi() - x.lo() <= Int::ONE);
        let den = mul(&ad, &bd);
        let sum = &mul(&an, &bd) + &mul(&bn, &ad);
        let difference = &mul(&an, &bd) - &mul(&bn, &ad);
        prop_assert!(encloses(&bi::iv_add(&x, &y, bits).unwrap(), &sum, &den));
        prop_assert!(encloses(&bi::iv_sub(&x, &y, bits).unwrap(), &difference, &den));
        prop_assert!(encloses(&bi::iv_mul(&x, &y, bits).unwrap(), &mul(&an, &bn), &den));
        if !y.contains_zero() {
            let (num, den) = (mul(&an, &bd), mul(&ad, &bn));
            let (num, den) = if den.is_negative() { (-num, -den) } else { (num, den) };
            prop_assert!(encloses(&bi::iv_div(&x, &y, bits).unwrap(), &num, &den));
        }
    }

    #[test]
    fn dyadic_roots_and_powers_enclose_exact_values(
        n in any::<u64>(),
        k in 2i64..9,
        num in -2_000i64..2_000,
        den in 1i64..300,
        e in 0i64..9,
        bits in 0i64..128,
    ) {
        let x = bi::iv_from_int(&Int::from(n), bits).unwrap();
        let exact = mul(&Int::from(n), &pow2(u64::try_from(bits).unwrap() * k.unsigned_abs()));
        let root = bi::iv_nth_root(&x, k, bits).unwrap();
        prop_assert!(!root.lo().is_negative());
        prop_assert!(pow(root.lo(), k.unsigned_abs()) <= exact);
        prop_assert!(exact <= pow(root.hi(), k.unsigned_abs()));
        let square = mul(&Int::from(n), &pow2(2 * u64::try_from(bits).unwrap()));
        let sqrt = bi::iv_sqrt(&x, bits).unwrap();
        prop_assert!(mul(sqrt.lo(), sqrt.lo()) <= square && square <= mul(sqrt.hi(), sqrt.hi()));
        let (num, den) = (Int::from(num), Int::from(den));
        let q = bi::iv_from_rational(&num, &den, bits).unwrap();
        let power = bi::iv_pow_int(&q, e, bits).unwrap();
        prop_assert!(encloses(&power, &pow(&num, e.unsigned_abs()), &pow(&den, e.unsigned_abs())));
    }
}

proptest! {
    #![proptest_config(config(128))]

    #[test]
    fn constants_enclose_their_decimals(bits in 1i64..400) {
        let pi = constants::pi_interval(bits).unwrap();
        let e = constants::e_interval(bits).unwrap();
        let ln2 = constants::ln2_interval(bits).unwrap();
        prop_assert!(meets_decimals(&pi, PI_50));
        prop_assert!(meets_decimals(&e, E_50));
        prop_assert!(meets_decimals(&ln2, LN2_50));
        // Both enclosures contain the constant, at any two precisions.
        prop_assert!(overlap(&pi, &constants::pi_interval(bits + 37).unwrap()));
        prop_assert!(overlap(&e, &constants::e_interval(bits + 37).unwrap()));
        prop_assert!(overlap(&ln2, &constants::ln2_interval(bits + 37).unwrap()));
    }

    #[test]
    fn transcendental_enclosures_satisfy_their_identities(
        num in -5_000i64..5_000,
        den in 100i64..1_000,
        bits in 8i64..200,
    ) {
        let (n, d) = (Int::from(num), Int::from(den));
        let x = bi::iv_from_rational(&n, &d, bits).unwrap();
        // ln(exp x) = x, where the enclosure of exp x stays positive at this precision;
        // the logarithm refuses the others.
        let exp_x = constants::exp_interval(&x, bits).unwrap();
        let ln_exp_x = transcendentals::ln_interval(&exp_x, bits);
        if exp_x.lo().is_positive() {
            prop_assert!(encloses(&ln_exp_x.unwrap(), &n, &d));
        } else {
            prop_assert!(ln_exp_x.is_err());
        }
        // exp(ln 2) = 2.
        let ln2 = constants::ln2_interval(bits).unwrap();
        let two = constants::exp_interval(&ln2, bits).unwrap();
        prop_assert!(encloses(&two, &Int::from(2), &Int::ONE));
        // 4 atan(1) = pi.
        let one = bi::iv_from_int(&Int::ONE, bits).unwrap();
        let quarter = transcendentals::atan_interval(&one, bits).unwrap();
        let four = Int::from(4);
        let whole = BinInterval::new(
            mul(quarter.lo(), &four),
            mul(quarter.hi(), &four),
            i64::try_from(quarter.bits()).unwrap(),
        )
        .unwrap();
        prop_assert!(overlap(&whole, &constants::pi_interval(bits).unwrap()));
        // sin^2 x + cos^2 x = 1.
        let (sin, cos) = transcendentals::sin_cos_interval(&x, bits).unwrap();
        let sum = bi::iv_add(
            &bi::iv_mul(&sin, &sin, bits).unwrap(),
            &bi::iv_mul(&cos, &cos, bits).unwrap(),
            bits,
        )
        .unwrap();
        prop_assert!(encloses(&sum, &Int::ONE, &Int::ONE));
        // x^1 = x and x^2 = x * x, where the enclosure of x stays positive at this precision;
        // the real power refuses the others. The sign of num is not enough: at 8 bits 1/257
        // encloses as [0, 1/256], which the power rightly refuses.
        let y1 = bi::iv_from_int(&Int::ONE, bits).unwrap();
        let y2 = bi::iv_from_int(&Int::from(2), bits).unwrap();
        let p1 = transcendentals::pow_real_interval(&x, &y1, bits);
        let p2 = transcendentals::pow_real_interval(&x, &y2, bits);
        if x.lo().is_positive() {
            prop_assert!(encloses(&p1.unwrap(), &n, &d));
            prop_assert!(encloses(&p2.unwrap(), &mul(&n, &n), &mul(&d, &d)));
        } else {
            prop_assert!(p1.is_err() && p2.is_err());
        }
    }
}

/// The case that made `transcendental_enclosures_satisfy_their_identities` fail at random:
/// a positive rational whose enclosure touches zero at a low precision.
#[test]
fn real_power_refuses_a_positive_base_whose_enclosure_touches_zero() {
    let x = bi::iv_from_rational(&Int::ONE, &Int::from(257), 8).unwrap();
    assert!(!x.lo().is_positive());
    let y = bi::iv_from_int(&Int::from(2), 8).unwrap();
    assert!(transcendentals::pow_real_interval(&x, &y, 8).is_err());
    // One more bit of precision is still not enough; at 9 bits the enclosure is positive.
    let x9 = bi::iv_from_rational(&Int::ONE, &Int::from(257), 9).unwrap();
    assert!(x9.lo().is_positive());
    let p = transcendentals::pow_real_interval(&x9, &y, 9).unwrap();
    assert!(encloses(&p, &Int::ONE, &Int::from(257 * 257)));
}

// ---------------------------------------------------------------------------
// Certified expansions and their cylinders
// ---------------------------------------------------------------------------

/// The first `count` Engel digits of `num / den` in `(0, 1]` (fewer when it ends):
/// `a = ceil(1 / x)`, `x <- a x - 1`.
fn engel_digits(num: &Int, den: &Int, count: usize) -> Vec<Int> {
    let mut x = num.clone();
    let mut out = Vec::new();
    while out.len() < count && x.is_positive() {
        let a = den.div_ceil(&x).unwrap();
        x = &mul(&a, &x) - den;
        out.push(a);
    }
    out
}

/// Pierce digits of `num / den` in `(0, 1)`: `b = floor(1 / x)`, `x <- 1 - b x`.
fn pierce_digits(num: &Int, den: &Int, count: usize) -> Vec<Int> {
    let mut x = num.clone();
    let mut out = Vec::new();
    while out.len() < count && x.is_positive() {
        let b = den.div_floor(&x).unwrap();
        x = den - &mul(&b, &x);
        out.push(b);
    }
    out
}

/// Lüroth digits of `num / den` in `(0, 1]`: `a = ceil(1 / x)` (`2` at `x = 1`),
/// `x <- (a - 1)(a x - 1)`.
fn luroth_digits(num: &Int, den: &Int, count: usize) -> Vec<Int> {
    let mut x = num.clone();
    let mut out = Vec::new();
    while out.len() < count && x.is_positive() {
        let a = if &x == den {
            Int::from(2)
        } else {
            den.div_ceil(&x).unwrap()
        };
        x = mul(&(&a - &Int::ONE), &(&mul(&a, &x) - den));
        out.push(a);
    }
    out
}

/// Continued-fraction quotients of `num / den >= 0`, by Euclid's algorithm.
fn cf_digits(num: &Int, den: &Int, count: usize) -> Vec<Int> {
    let (mut n, mut d) = (num.clone(), den.clone());
    let mut out = Vec::new();
    while out.len() < count {
        let (a, r) = n.divmod_floor(&d).unwrap();
        out.push(a);
        if r.is_zero() {
            break;
        }
        (n, d) = (d, r);
    }
    out
}

/// Greedy Egyptian denominators of `num / den` in `(0, 1]`: `g = ceil(1 / x)`,
/// `x <- x - 1 / g`.
fn greedy_digits(num: &Int, den: &Int, count: usize) -> Vec<Int> {
    let (mut n, mut d) = (num.clone(), den.clone());
    let mut out = Vec::new();
    while out.len() < count && n.is_positive() {
        let g = d.div_ceil(&n).unwrap();
        (n, d) = (&mul(&n, &g) - &d, mul(&d, &g));
        out.push(g);
    }
    out
}

/// `[lo / d, hi / d]` inside `(0, 1)`, with a width at every scale below that of a first
/// cylinder about `x = lo / d`, which is near `x^2`: `x` comes from terms of up to
/// `max_bytes` bytes, and `e` random low bits give `lo` and `d` the room for the width
/// `f x^2 / 2^s` (`f` in `(0, 1]`, `s` up to the size of `d`), so that the intervals share
/// from none to many terms. The kernels certify nothing on a single point (`hi = lo`),
/// as their Python twins: an enclosure of an irrational number is never one.
fn unit_intervals(max_bytes: usize) -> impl Strategy<Value = (Int, Int, Int)> {
    (
        (naturals(max_bytes), naturals(max_bytes)),
        (naturals(3 * max_bytes + 2), naturals(3 * max_bytes + 2)),
        1u64..=256,
        0u64..=1_000,
    )
        .prop_map(|((d, lo), (d_low, lo_low), fraction, scale)| {
            let d = &d + &Int::from(3);
            let lo = &lo.divmod_floor(&(&d - &Int::from(2))).unwrap().1 + &Int::ONE;
            let s = d.bit_length() * scale / 1_000;
            let e = 2 * (d.bit_length() - lo.bit_length()) + s + 16;
            // lo < d - 1 before the low bits, so that lo < d - 2^e after them.
            let unit = pow2(e);
            let lo = &mul(&lo, &unit) + &lo_low.divmod_floor(&unit).unwrap().1;
            let d = &mul(&d, &unit) + &d_low.divmod_floor(&unit).unwrap().1;
            // f x^2 as a numerator over d, divided by 2^s.
            let x2 = mul(&lo, &lo).div_floor(&d).unwrap();
            let width = mul(&x2, &Int::from(fraction)).shr_floor(s + 8);
            let width = (&width + &Int::ONE).min(&(&d - &lo) - &Int::ONE);
            let hi = &lo + &width;
            (lo, hi, d)
        })
}

/// `p / q` in lowest terms.
fn reduced(p: Int, q: Int) -> (Int, Int) {
    let g = p.gcd(&q);
    (p.div_exact(&g).unwrap(), q.div_exact(&g).unwrap())
}

/// `[lo_n / lo_d, hi_n / hi_d]` with non-negative endpoints in lowest terms: `lo` of
/// up to 24-byte terms and a width `w / (lo_d 2^s) > 0` at every scale.
fn cf_intervals() -> impl Strategy<Value = (Int, Int, Int, Int)> {
    (naturals(24), naturals(24), naturals(8), 0u64..=256).prop_map(|(lo_n, lo_d, w, s)| {
        let (lo_d, w) = (&lo_d + &Int::ONE, &w + &Int::ONE);
        let scale = pow2(s);
        let (hi_n, hi_d) = reduced(&mul(&lo_n, &scale) + &w, mul(&lo_d, &scale));
        let (lo_n, lo_d) = reduced(lo_n, lo_d);
        (lo_n, lo_d, hi_n, hi_d)
    })
}

/// The endpoints, the midpoint and the point at `t / 1000` of `[lo / d, hi / d]`.
fn sample_points(lo: &Int, hi: &Int, d: &Int, t: u64) -> [(Int, Int); 4] {
    let k = Int::from(1_000u64);
    let t = Int::from(t);
    [
        (lo.clone(), d.clone()),
        (hi.clone(), d.clone()),
        (lo + hi, mul(d, &Int::from(2))),
        (&mul(lo, &(&k - &t)) + &mul(hi, &t), mul(d, &k)),
    ]
}

type Digits = fn(&Int, &Int, usize) -> Vec<Int>;

type Cylinder = fn(&[Int]) -> Result<(Rational, Rational), KernelError>;

proptest! {
    #![proptest_config(config(512))]

    #[test]
    fn certified_terms_hold_at_every_point(
        (lo, hi, d) in unit_intervals(26),
        t in 0u64..=1_000,
        mode in 0u8..3,
        base_bits in prop_oneof![Just(expansions::MIN_BASE_BITS), Just(expansions::DEFAULT_BASE_BITS)],
    ) {
        let (mode, oracle): (Expansion, Digits) = match mode {
            0 => (Expansion::Engel, engel_digits),
            1 => (Expansion::Pierce, pierce_digits),
            _ => (Expansion::Luroth, luroth_digits),
        };
        let terms = expansions::certify_rec(mode, &lo, &hi, &d, Some(48), base_bits).unwrap();
        for (num, den) in sample_points(&lo, &hi, &d, t) {
            prop_assert_eq!(&oracle(&num, &den, terms.len()), &terms, "{:?} at {}/{}", mode, num, den);
        }
    }

    #[test]
    fn certified_egyptian_fractions_hold_at_every_point(
        (lo, hi, d) in unit_intervals(8),
        t in 0u64..=1_000,
    ) {
        let terms = expansions::certify_greedy_interval(&lo, &hi, &d, Some(6)).unwrap();
        for (num, den) in sample_points(&lo, &hi, &d, t) {
            prop_assert_eq!(&greedy_digits(&num, &den, terms.len()), &terms, "at {}/{}", num, den);
        }
    }

    #[test]
    fn certified_continued_fractions_hold_at_every_point(
        (lo_n, lo_d, hi_n, hi_d) in cf_intervals(),
        t in 0u64..=1_000,
        base_bits in prop_oneof![Just(expansions::MIN_BASE_BITS), Just(expansions::DEFAULT_BASE_BITS)],
    ) {
        let terms = expansions::certify_rec_cf(&lo_n, &lo_d, &hi_n, &hi_d, Some(48), Some(base_bits)).unwrap();
        let k = Int::from(1_000u64);
        let t = Int::from(t);
        let common = mul(&lo_d, &hi_d);
        let samples = [
            (lo_n.clone(), lo_d.clone()),
            (hi_n.clone(), hi_d.clone()),
            (&lo_n + &hi_n, &lo_d + &hi_d),
            (
                &mul(&mul(&lo_n, &hi_d), &(&k - &t)) + &mul(&mul(&hi_n, &lo_d), &t),
                mul(&common, &k),
            ),
        ];
        for (num, den) in samples {
            prop_assert_eq!(&cf_digits(&num, &den, terms.len()), &terms, "at {}/{}", num, den);
        }
    }

    #[test]
    fn cylinders_hold_the_points_with_their_prefix(
        first in 0u64..12,
        steps in prop::collection::vec(0u64..12, 0..7),
        which in 0u8..4,
    ) {
        let mut terms = Vec::new();
        let (cylinder, oracle): (Cylinder, Digits) = match which {
            0 => {
                // Engel: 2 <= a_1 <= a_2 <= ...
                let mut a = 2 + first;
                terms.push(Int::from(a));
                for step in &steps {
                    a += step;
                    terms.push(Int::from(a));
                }
                (decimal_predict::cylinder_engel, engel_digits)
            }
            1 => {
                // Pierce: 1 <= b_1 < b_2 < ...
                let mut b = 1 + first;
                terms.push(Int::from(b));
                for step in &steps {
                    b += 1 + step;
                    terms.push(Int::from(b));
                }
                (decimal_predict::cylinder_pierce, pierce_digits)
            }
            2 => {
                // Lüroth: d_i >= 2.
                terms.push(Int::from(2 + first));
                terms.extend(steps.iter().map(|&s| Int::from(2 + s)));
                (decimal_predict::cylinder_luroth, luroth_digits)
            }
            _ => {
                // Continued fraction: a_0 >= 0, a_i >= 1.
                terms.push(Int::from(first));
                terms.extend(steps.iter().map(|&s| Int::from(1 + s)));
                (decimal_predict::cylinder_cf, cf_digits)
            }
        };
        let (lo, hi) = cylinder(&terms).unwrap();
        prop_assert!(lo < hi);
        // Points strictly inside the cylinder: the midpoint and the points at a third.
        for (w_lo, w_hi) in [(1u64, 1u64), (2, 1), (1, 2)] {
            let (w_lo, w_hi) = (Int::from(w_lo), Int::from(w_hi));
            let num = &mul(&w_lo, &mul(lo.numer(), hi.denom())) + &mul(&w_hi, &mul(hi.numer(), lo.denom()));
            let den = mul(&(&w_lo + &w_hi), &mul(lo.denom(), hi.denom()));
            prop_assert_eq!(&oracle(&num, &den, terms.len()), &terms, "at {}/{}", num, den);
        }
    }
}

// ---------------------------------------------------------------------------
// Decimal predictions
// ---------------------------------------------------------------------------

/// The integer part and the first `count` decimals of `num / den >= 0`, by long
/// division, one digit at a time.
fn long_division(num: &Int, den: &Int, count: u64) -> (Int, Vec<u8>) {
    let (integer, mut rem) = num.divmod_floor(den).unwrap();
    let ten = Int::from(10u64);
    let mut digits = Vec::new();
    for _ in 0..count {
        let (digit, next) = mul(&rem, &ten).divmod_floor(den).unwrap();
        digits.push(digit.to_u64().unwrap() as u8);
        rem = next;
    }
    (integer, digits)
}

proptest! {
    #![proptest_config(config(512))]

    #[test]
    fn decimal_predictions_are_the_shared_digits(
        (lo_n, lo_d) in (ints(10), naturals(10)),
        (w, scale) in (naturals(6), 0u64..=200),
        max_digits in 0i64..=120,
    ) {
        // [lo, lo + w / (lo_d 2^scale)], from wider than a unit to narrower than any
        // decimal, on either side of 0.
        let (lo_d, unit) = (&lo_d + &Int::ONE, pow2(scale));
        let lo = Rational::new(mul(&lo_n, &unit), mul(&lo_d, &unit)).unwrap();
        let hi = Rational::new(&mul(&lo_n, &unit) + &w, mul(&lo_d, &unit)).unwrap();
        let got = decimal_predict::predict_decimal(&lo, &hi, max_digits).unwrap();
        if lo.is_negative() && hi.is_positive() {
            prop_assert!(got.is_none());
            return Ok(());
        }
        // An interval in (-inf, 0] has the digits of its mirror image.
        let negative = lo.is_negative();
        let (a, b) = if negative { (hi.neg(), lo.neg()) } else { (lo, hi) };
        let count = max_digits.unsigned_abs();
        let (int_a, digits_a) = long_division(a.numer(), a.denom(), count);
        let (int_b, digits_b) = long_division(b.numer(), b.denom(), count);
        if int_a != int_b {
            prop_assert!(got.is_none());
            return Ok(());
        }
        let got = got.unwrap();
        let shared = digits_a.iter().zip(&digits_b).take_while(|(x, y)| x == y).count();
        let text: String = digits_a[..shared].iter().map(|&d| char::from(b'0' + d)).collect();
        prop_assert_eq!(got.negative, negative);
        prop_assert_eq!(&got.integer_part, &int_a);
        prop_assert_eq!(&got.digits, &text);
        let next = (shared < digits_a.len()).then(|| (digits_a[shared], digits_b[shared]));
        prop_assert_eq!(got.next_digits, next);
    }
}

// ---------------------------------------------------------------------------
// Oppenheim expansions
// ---------------------------------------------------------------------------

const FACTORS: [Factor; 4] = [Factor::One, Factor::A, Factor::AMinusOne, Factor::APlusOne];

/// `h(a)` or `g(a)`.
fn factor_at(factor: Factor, a: &Int) -> Int {
    match factor {
        Factor::One => Int::ONE,
        Factor::A => a.clone(),
        Factor::AMinusOne => a - &Int::ONE,
        Factor::APlusOne => a + &Int::ONE,
    }
}

/// Every scheme the kernels take: `h` and `g` from `1`, `a`, `a - 1` and `a + 1`, and the
/// term 1 or 2 at `x = 1`. Five of the sixteen pairs break `h(a) / g(a) <= a - 1` at
/// `a = 2` or at every `a`, which the kernels refuse when they reach such a term.
fn schemes() -> impl Strategy<Value = Scheme> {
    (0usize..4, 0usize..4, 1u8..=2).prop_map(|(h, g, unit_term)| Scheme {
        h: FACTORS[h],
        g: FACTORS[g],
        unit_term,
    })
}

/// The reason an Oppenheim kernel gave for a refusal.
fn oppenheim_refusal(error: KernelError) -> &'static str {
    match error {
        KernelError::InvalidArgument(reason) if reason.contains("h(a)/g(a)") => "bound",
        KernelError::InvalidArgument(reason) if reason.contains("periodic") => "periodic",
        other => panic!("unexpected refusal: {other:?}"),
    }
}

/// The Oppenheim terms of `num / den` in `(0, 1]` by the definition, on fractions in
/// lowest terms: `a = ceil(1 / x)`, or the unit term at `x = 1` (a term 1 ends the
/// expansion), then `x <- (a x - 1) h(a) / g(a)`. Refuses a ratio `h(a) / g(a)` above
/// `a - 1` and, without `max_terms`, a value of `x` seen before. The flag tells an
/// expansion that ended from one cut at `max_terms`.
fn oppenheim_digits(
    num: &Int,
    den: &Int,
    max_terms: Option<usize>,
    scheme: Scheme,
) -> Result<(Vec<Int>, bool), &'static str> {
    let (mut p, mut q) = reduced(num.clone(), den.clone());
    let mut seen = HashSet::new();
    let mut out = Vec::new();
    while p.is_positive() {
        if max_terms.is_some_and(|m| out.len() >= m) {
            return Ok((out, false));
        }
        if max_terms.is_none() && !seen.insert((p.clone(), q.clone())) {
            return Err("periodic");
        }
        let a = if p == q {
            if scheme.unit_term == 1 {
                out.push(Int::ONE);
                return Ok((out, true));
            }
            Int::from(2)
        } else {
            q.div_ceil(&p).unwrap()
        };
        let (h, g) = (factor_at(scheme.h, &a), factor_at(scheme.g, &a));
        if h > mul(&(&a - &Int::ONE), &g) {
            return Err("bound");
        }
        (p, q) = reduced(mul(&(&mul(&a, &p) - &q), &h), mul(&q, &g));
        out.push(a);
    }
    Ok((out, true))
}

/// `x` from the terms of a finite expansion: `x_k = 1 / a_k + x_(k+1) g(a_k) / (a_k h(a_k))`,
/// from the last term back.
fn oppenheim_value(terms: &[Int], scheme: Scheme) -> (Int, Int) {
    let (mut p, mut q) = (Int::ZERO, Int::ONE);
    for a in terms.iter().rev() {
        (p, q) = if p.is_zero() {
            (Int::ONE, a.clone())
        } else {
            let (h, g) = (factor_at(scheme.h, a), factor_at(scheme.g, a));
            reduced(&mul(&q, &h) + &mul(&p, &g), mul(&mul(a, &h), &q))
        };
    }
    (p, q)
}

proptest! {
    #![proptest_config(config(512))]

    #[test]
    fn oppenheim_expansions_follow_their_definition(
        scheme in schemes(),
        (num, den) in (naturals(12), naturals(12)),
        small in any::<bool>(),
        at_one in 0u8..8,
        cap in prop::option::of(0usize..=40),
    ) {
        // With g = 1 the denominator never changes, so a small one bounds the orbit and
        // the kernel may run without a cap; other schemes multiply it by g(a) at each term.
        let den = if small {
            &den.divmod_floor(&Int::from(4_096)).unwrap().1 + &Int::ONE
        } else {
            &den + &Int::ONE
        };
        let num = if at_one == 0 { den.clone() } else { &num.divmod_floor(&den).unwrap().1 + &Int::ONE };
        let max_terms = match (scheme.g, small) {
            (Factor::One, true) => cap,
            (Factor::One, false) => Some(cap.unwrap_or(40)),
            _ => Some(cap.unwrap_or(8).min(8)),
        };
        let (num, den) = reduced(num, den);
        let want = oppenheim_digits(&num, &den, max_terms, scheme);
        let got = oppenheim::oppenheim_expansion(&num, &den, max_terms, scheme).map_err(oppenheim_refusal);
        prop_assert_eq!(&got, &want.clone().map(|(terms, _)| terms), "{:?} at {}/{}", scheme, num, den);
        // A finite expansion sums back to x.
        if let Ok((terms, true)) = want {
            prop_assert_eq!(oppenheim_value(&terms, scheme), (num, den));
        }
    }

    #[test]
    fn oppenheim_prefixes_hold_at_every_point(
        scheme in schemes(),
        (lo, hi, d) in unit_intervals(12),
        to_one in 0u8..4,
        cap in 0usize..=24,
        t in 0u64..=1_000,
    ) {
        // A quarter of the intervals reach x = 1, where the unit term decides.
        let hi = if to_one == 0 { d.clone() } else { hi };
        let got = oppenheim::oppenheim_interval_certifier(&lo, &hi, &d, Some(cap), scheme);
        for (num, den) in sample_points(&lo, &hi, &d, t) {
            match &got {
                Ok(prefix) => {
                    let want = oppenheim_digits(&num, &den, Some(prefix.len()), scheme).map(|(terms, _)| terms);
                    prop_assert_eq!(want, Ok(prefix.clone()), "{:?} at {}/{}", scheme, num, den);
                }
                // A refused ratio belongs to a term that every point shares.
                Err(error) => {
                    prop_assert_eq!(oppenheim_refusal(*error), "bound");
                    let want = oppenheim_digits(&num, &den, Some(cap), scheme);
                    prop_assert_eq!(want.err(), Some("bound"), "{:?} at {}/{}", scheme, num, den);
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Primality, orders and residues
// ---------------------------------------------------------------------------

proptest! {
    #![proptest_config(config(1024))]

    #[test]
    fn primality_and_factors_match_trial_division(n in 2u64..(1 << 34)) {
        prop_assert_eq!(residue::is_probable_prime(&Int::from(n)).unwrap(), is_prime_td(n));
        let factors = residue::prime_factors(&Int::from(n)).unwrap();
        let expected: Vec<Int> = factor_td(n).into_iter().map(|(p, _)| Int::from(p)).collect();
        prop_assert_eq!(factors, expected);
    }

    #[test]
    fn orders_and_legendre_symbols_follow_their_definitions(
        a in 1u64..=u64::MAX,
        index in 1usize..4_000,
    ) {
        let p = oracle_primes()[index];
        let a = a % p;
        prop_assume!(a != 0);
        let order = residue::multiplicative_order(&Int::from(a), &Int::from(p)).unwrap();
        let order = order.to_u64().unwrap();
        prop_assert_eq!(pow_mod_u128(a.into(), order.into(), p.into()), 1);
        prop_assert_eq!((p - 1) % order, 0);
        for (q, _) in factor_td(order) {
            prop_assert_ne!(pow_mod_u128(a.into(), (order / q).into(), p.into()), 1);
        }
        let euler = pow_mod_u128(a.into(), ((p - 1) / 2).into(), p.into());
        let symbol = residue::legendre(&Int::from(a), &Int::from(p)).unwrap();
        prop_assert_eq!(symbol, Int::from(if euler == 1 { 1 } else { -1 }));
        prop_assert_eq!(residue::legendre(&Int::from(p * 3), &Int::from(p)).unwrap(), Int::ZERO);
    }

    // Prime-concatenation residue (Nicolian residue).
    #[test]
    fn concatenation_residues_follow_their_definition(
        start in 0usize..3_000,
        len in 0usize..200,
        base in 2u64..=36,
    ) {
        let primes = &oracle_primes()[start..start + len];
        let (counts, residues) = residue::concatenation_residues(primes, base).unwrap();
        prop_assert_eq!(counts.len(), primes.len());
        prop_assert_eq!(residues.len(), primes.len());
        let mut digits = 0u64;
        for (i, &p) in primes.iter().enumerate() {
            digits += digits_of(p, base).len() as u64;
            prop_assert_eq!(counts[i], digits);
            prop_assert_eq!(u128::from(residues[i]), pow_mod_u128(base.into(), digits.into(), p.into()));
        }
    }
}

// ---------------------------------------------------------------------------
// Root carry chains and quadratic units
// ---------------------------------------------------------------------------

/// The carries and remainders of a root chain by exact interval arithmetic at one
/// precision `P`, doubled until every carry is certain: `{x^(1/m)}` lies in
/// `[f, f + 1] / 2^P` (and is 0 for a perfect power), `s = b r + f`, the carry is
/// `floor(s)` and `r = s - carry`; Model A is `b = 1`. The integer roots are those that
/// `roots_bracket_their_radicand` checks. Each remainder comes rounded down to 62 bits.
fn root_chain_oracle(values: &[Int], base: u64, m: u64) -> (Vec<Int>, Vec<f64>) {
    let b = Int::from(base);
    let mut prec = 64 + 4 * values.len() as u64;
    'precision: loop {
        assert!(prec <= 1 << 16, "no precision certifies the chain");
        let one = pow2(prec);
        let (mut lo, mut hi) = (Int::ZERO, Int::ZERO);
        let (mut carries, mut remainders) = (Vec::new(), Vec::new());
        for x in values {
            let root = x.iroot_floor(m).unwrap();
            let (f_lo, f_hi) = if pow(&root, m) == *x {
                (Int::ZERO, Int::ZERO)
            } else {
                let scaled = x.checked_shl(m * prec).unwrap().iroot_floor(m).unwrap();
                let f = &scaled - &mul(&root, &one);
                (f.clone(), &f + &Int::ONE)
            };
            let s_lo = &mul(&b, &lo) + &f_lo;
            let s_hi = &mul(&b, &hi) + &f_hi;
            let carry = s_lo.shr_floor(prec);
            if carry != s_hi.shr_floor(prec) {
                prec *= 2;
                continue 'precision;
            }
            let carried = mul(&carry, &one);
            lo = &s_lo - &carried;
            hi = &s_hi - &carried;
            remainders.push(lo.shr_floor(prec - 62).to_u64().unwrap() as f64 / 2f64.powi(62));
            carries.push(carry);
        }
        return (carries, remainders);
    }
}

/// `(lo / den, (lo + 1) / den)` around `(a + b sqrt(d)) / c` with `den = c 2^p`: for `d`
/// not a square, `b sqrt(d) 2^p` lies strictly between consecutive integers.
fn quad_bounds(a: &Int, b: &Int, c: &Int, d: &Int, p: u64) -> (Int, Int) {
    let t = mul(&mul(b, b), d)
        .checked_shl(2 * p)
        .unwrap()
        .isqrt()
        .unwrap();
    let floor = if b.is_negative() { -&t - &Int::ONE } else { t };
    (
        &a.checked_shl(p).unwrap() + &floor,
        c.checked_shl(p).unwrap(),
    )
}

proptest! {
    #![proptest_config(config(256))]

    // Interval-certified root remainder & carry chains, Model A & B (Leonian carry chains).
    #[test]
    fn root_chains_carry_the_exact_fractional_parts(
        raw in prop::collection::vec((any::<u64>(), 0u8..4), 1..=24),
        m in 2u64..=4,
        model_b in any::<bool>(),
        base in 2u64..=12,
        guard in 16u64..=96,
    ) {
        // 64-bit values, small ones and perfect m-th powers, whose roots are exact.
        let values: Vec<Int> = raw
            .iter()
            .map(|&(v, kind)| match kind {
                0 => pow(&Int::from(v >> (64 - 60 / m)), m),
                1 => Int::from(v % 1_000),
                _ => Int::from(v),
            })
            .collect();
        let (model, base) = if model_b { (Model::B, base) } else { (Model::A, 1) };
        match rootchains::root_chain(&values, &Int::from(base), model, guard, m) {
            Ok((carries, remainders)) => {
                let (want, exact) = root_chain_oracle(&values, base, m);
                prop_assert_eq!(&carries, &want);
                // Each remainder is the lower end of an enclosure at most
                // 2 (k + 1) (2 b + 1) units of 2^-p wide, with p >= guard_bits
                // (p >= 128 in Model A).
                let p = if model_b { guard } else { guard.max(128) };
                for (k, (r, e)) in remainders.iter().zip(&exact).enumerate() {
                    let units = 2 * (k as u64 + 1) * (2 * base + 1);
                    let tolerance = units as f64 / 2f64.powi(p as i32) + 2f64.powi(-50);
                    prop_assert!((0.0..1.0).contains(r));
                    prop_assert!((r - e).abs() <= tolerance, "step {}: {} against {}", k, r, e);
                }
            }
            Err(error) => {
                prop_assert_eq!(error, KernelError::InvalidArgument("ambiguous carry; increase guard_bits"));
            }
        }
    }

    #[test]
    fn quadratic_maps_match_rational_enclosures(
        mode in 0u8..5,
        k in 1u64..1_000,
        j in any::<u64>(),
        b in 1i64..=8,
        negative in any::<bool>(),
        c in 1u64..=1_000,
        offset in any::<u64>(),
        whole in 0u64..3,
        steps in 1u64..=40,
    ) {
        // d in [k^2 + 1, k^2 + 2k] is not a square, so x = (a + b sqrt(d)) / c is
        // irrational; a puts x in (0, 1), plus an integer part for the continued fraction.
        let d = Int::from(k * k + 1 + j % (2 * k));
        let b = Int::from(if negative { -b } else { b });
        let t = mul(&mul(&b, &b), &d).isqrt().unwrap();
        let floor_bsd = if negative { -&t - &Int::ONE } else { t };
        let (mode, oracle, max_steps): (QuadMode, Digits, u64) = match mode {
            0 => (QuadMode::ContinuedFraction, cf_digits, 40),
            1 => (QuadMode::Engel, engel_digits, 12),
            2 => (QuadMode::Pierce, pierce_digits, 12),
            3 => (QuadMode::Luroth, luroth_digits, 12),
            _ => (QuadMode::GreedyEgyptian, greedy_digits, 6),
        };
        let whole = if mode == QuadMode::ContinuedFraction { whole } else { 0 };
        let a = &Int::from(offset % c + whole * c) - &floor_bsd;
        let c = Int::from(c);
        let steps = 1 + (steps - 1) % max_steps;
        let terms = rootchains::quad_unit_map(mode, &a, &b, &c, &d, steps).unwrap();
        // The digits that two rational bounds of x share, at a precision that doubles
        // until they share the first `steps`.
        let count = steps as usize;
        let mut p = 64;
        loop {
            let (lo, den) = quad_bounds(&a, &b, &c, &d, p);
            let lo_digits = oracle(&lo, &den, count);
            if lo_digits.len() == count && lo_digits == oracle(&(&lo + &Int::ONE), &den, count) {
                prop_assert_eq!(&terms, &lo_digits);
                break;
            }
            p *= 2;
            prop_assert!(p <= 1 << 20, "no precision separates the first {} digits", count);
        }
    }
}

// ---------------------------------------------------------------------------
// Polynomials, root isolation and power series
// ---------------------------------------------------------------------------

fn trim(mut p: Vec<Int>) -> Vec<Int> {
    while p.last().is_some_and(Int::is_zero) {
        p.pop();
    }
    p
}

fn poly_mul(a: &[Int], b: &[Int]) -> Vec<Int> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![Int::ZERO; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] = &out[i + j] + &mul(x, y);
        }
    }
    trim(out)
}

fn poly_add(a: &[Int], b: &[Int]) -> Vec<Int> {
    let zero = Int::ZERO;
    let n = a.len().max(b.len());
    trim(
        (0..n)
            .map(|i| a.get(i).unwrap_or(&zero) + b.get(i).unwrap_or(&zero))
            .collect(),
    )
}

/// Polynomials of degree below `len`, with small coefficients.
fn polys(len: usize) -> impl Strategy<Value = Vec<Int>> {
    prop::collection::vec(-20i64..20, 0..len)
        .prop_map(|c| trim(c.into_iter().map(Int::from).collect()))
}

/// Power series of up to `len` rational coefficients, the first one non-zero.
fn series(len: usize) -> impl Strategy<Value = Vec<Rational>> {
    (
        (1i128..30, any::<bool>(), 1i128..6),
        prop::collection::vec((-30i128..30, 1i128..6), 0..len),
    )
        .prop_map(|((n0, negative, d0), rest)| {
            let mut out = vec![rational(if negative { -n0 } else { n0 }, d0)];
            out.extend(rest.into_iter().map(|(n, d)| rational(n, d)));
            out
        })
}

fn r_add(a: &Rational, b: &Rational) -> Rational {
    a.add(b).unwrap()
}

fn r_mul(a: &Rational, b: &Rational) -> Rational {
    a.mul(b).unwrap()
}

proptest! {
    #![proptest_config(config(512))]

    #[test]
    fn polynomial_identities(
        p in polys(7),
        q in polys(5),
        r in polys(4),
        num in -50i64..50,
        den in 1i64..50,
    ) {
        let (n, d) = (Int::from(num), Int::from(den));
        // P(n / d) = acc / scale.
        let (acc, scale) = algebraic::eval_homogeneous(&p, &n, &d).unwrap();
        let degree = p.len().saturating_sub(1) as u64;
        let mut exact = Int::ZERO;
        for (i, c) in p.iter().enumerate() {
            let i = i as u64;
            exact = &exact + &mul(c, &mul(&pow(&n, i), &pow(&d, degree - i)));
        }
        prop_assert_eq!(mul(&acc, &pow(&d, degree)), mul(&scale, &exact));
        // Leibniz's rule.
        let pq = poly_mul(&p, &q);
        let dp = algebraic::derivative(&p).unwrap();
        let dq = algebraic::derivative(&q).unwrap();
        prop_assert_eq!(
            algebraic::derivative(&pq).unwrap(),
            poly_add(&poly_mul(&dp, &q), &poly_mul(&p, &dq))
        );
        // Exact division.
        if !q.is_empty() {
            prop_assert_eq!(algebraic::exact_div(&pq, &q).unwrap(), p.clone());
        }
        // The gcd of P R and Q R divides both and keeps the degree of R.
        let (pr, qr) = (poly_mul(&p, &r), poly_mul(&q, &r));
        if !pr.is_empty() && !qr.is_empty() {
            let g = algebraic::poly_gcd(&pr, &qr).unwrap();
            prop_assert!(!g.is_empty());
            prop_assert!(g.len() >= r.len());
            prop_assert!(algebraic::pseudo_rem(&pr, &g, true).unwrap().is_empty());
            prop_assert!(algebraic::pseudo_rem(&qr, &g, true).unwrap().is_empty());
        }
    }

    #[test]
    fn isolated_roots_are_the_planted_roots(
        planted in prop::collection::vec((-30i128..30, 1i128..8), 2..6),
    ) {
        let mut roots: Vec<Rational> = planted.iter().map(|&(n, d)| rational(n, d)).collect();
        roots.sort();
        roots.dedup();
        prop_assume!(roots.len() >= 2);
        // P = prod (d x - n) over the distinct roots n / d: square-free.
        let mut poly = vec![Int::ONE];
        for root in &roots {
            poly = poly_mul(&poly, &[-root.numer().clone(), root.denom().clone()]);
        }
        let (a, b) = (rational(-31, 1), rational(31, 1));
        let isolated = algebraic::isolate_roots(&poly, &a, &b).unwrap();
        prop_assert_eq!(isolated.len(), roots.len());
        // Each root is a point interval or lies strictly inside its interval, and
        // consecutive intervals meet at most at an endpoint that is not a root.
        for (i, ((lo, hi), root)) in isolated.iter().zip(&roots).enumerate() {
            prop_assert!((lo == root && root == hi) || (lo < root && root < hi));
            if let Some((next_lo, _)) = isolated.get(i + 1) {
                prop_assert!(hi <= next_lo);
            }
        }
        // Sturm's theorem counts the roots in (a, b].
        let seq = algebraic::sturm_sequence(&poly, false).unwrap();
        let at_a = algebraic::sturm_variations(&seq, a.numer(), a.denom()).unwrap();
        let at_b = algebraic::sturm_variations(&seq, b.numer(), b.denom()).unwrap();
        prop_assert_eq!(at_a - at_b, roots.len() as u64);
    }

    #[test]
    fn simplest_rationals_have_the_least_denominator(
        a in -200i128..200,
        b in 1i128..60,
        c in -200i128..200,
        d in 1i128..60,
    ) {
        let (x, y) = (rational(a, b), rational(c, d));
        prop_assume!(x != y);
        let (lo, hi) = if x < y { (x, y) } else { (y, x) };
        let r = algebraic::simplest_rational_between(&lo, &hi).unwrap();
        prop_assert!(lo < r && r < hi);
        let q = r.denom().to_u64().unwrap();
        for den in 1..q {
            // The least numerator above lo with this denominator is not below hi.
            let den_i = Int::from(den);
            let n = &mul(lo.numer(), &den_i).div_floor(lo.denom()).unwrap() + &Int::ONE;
            let candidate = Rational::new(n, den_i).unwrap();
            prop_assert!(candidate >= hi, "{}/{} is simpler", candidate.numer(), candidate.denom());
        }
    }

    #[test]
    fn series_inverses_and_quotients_satisfy_their_products(
        c in series(6),
        tail in series(5),
        n in 1usize..12,
    ) {
        let zero = Rational::from_int(Int::ZERO);
        let one = Rational::from_int(Int::ONE);
        let coeff = |s: &[Rational], k: usize| s.get(k).cloned().unwrap_or_else(|| zero.clone());
        // C * (1 / C) = 1 up to t^n.
        let inverse = laurent::series_inverse(&c, n).unwrap();
        prop_assert_eq!(inverse.len(), n);
        for k in 0..n {
            let mut total = zero.clone();
            for j in 0..=k {
                total = r_add(&total, &r_mul(&coeff(&c, j), &inverse[k - j]));
            }
            prop_assert_eq!(total, if k == 0 { one.clone() } else { zero.clone() });
        }
        // D * (N / D) = N up to t^n, for N with N_0 = 0: the kernel returns s_1, ..., s_n
        // of the quotient, whose s_0 is 0.
        let mut numer = vec![zero.clone()];
        numer.extend(tail);
        let terms = laurent::rational_series(&numer, &c, n as i64).unwrap();
        prop_assert_eq!(terms.len(), n);
        let mut s = vec![zero.clone()];
        s.extend(terms);
        for k in 0..=n {
            let mut total = zero.clone();
            for j in 0..=k {
                total = r_add(&total, &r_mul(&coeff(&c, j), &s[k - j]));
            }
            prop_assert_eq!(total, coeff(&numer, k));
        }
    }
}

proptest! {
    #![proptest_config(config(256))]

    #[test]
    fn contents_square_free_parts_signs_and_bisections_follow_the_factors(
        planted in prop::collection::vec((-20i128..20, 1i128..6, 1u32..4), 1..5),
        scale in prop_oneof![-6i128..=-1, 1i128..=6],
        (pn, pd) in (-60i128..60, 1i128..12),
        width_exp in 1u64..80,
        check_simplest in any::<bool>(),
    ) {
        // P = scale prod (d x - n)^e over distinct roots n / d. The product is primitive
        // (Gauss's lemma), so the content of P is |scale|, and its square-free part
        // P / gcd(P, P'), whose gcd has a positive leading coefficient, is
        // sign(scale) prod (d x - n).
        let mut roots: Vec<(Rational, u32)> = Vec::new();
        for &(n, d, e) in &planted {
            let r = rational(n, d);
            if roots.iter().all(|(s, _)| *s != r) {
                roots.push((r, e));
            }
        }
        roots.sort();
        let factor = |r: &Rational| vec![-r.numer().clone(), r.denom().clone()];
        let (mut q, mut q_sf) = (vec![Int::ONE], vec![Int::ONE]);
        for (r, e) in &roots {
            for _ in 0..*e {
                q = poly_mul(&q, &factor(r));
            }
            q_sf = poly_mul(&q_sf, &factor(r));
        }
        let p: Vec<Int> = q.iter().map(|c| mul(c, &int(scale))).collect();
        let with_sign = |p: &[Int]| -> Vec<Int> { p.iter().map(|c| if scale < 0 { -c } else { c.clone() }).collect() };
        prop_assert_eq!(algebraic::content(&p), int(scale.abs()));
        prop_assert_eq!(algebraic::primitive_part(&p, true).unwrap(), q.clone());
        prop_assert_eq!(algebraic::primitive_part(&p, false).unwrap(), with_sign(&q));
        prop_assert_eq!(algebraic::square_free_part(&p).unwrap(), with_sign(&q_sf));
        // The sign of P at pn / pd is that of scale times prod (d pn - n pd)^e.
        let mut sign: i8 = if scale < 0 { -1 } else { 1 };
        for (r, e) in &roots {
            let f = &mul(r.denom(), &int(pn)) - &mul(r.numer(), &int(pd));
            let s: i8 = if f.is_zero() { 0 } else if f.is_negative() { -1 } else { 1 };
            sign *= s.pow(*e);
        }
        prop_assert_eq!(algebraic::sign_at_ratio(&p, &int(pn), &int(pd)).unwrap(), sign);
        // Bisecting each root between the midpoints to its neighbours (one unit beyond
        // the outer roots) keeps the root and reaches the width, or lands on the root.
        let target = Rational::new(Int::ONE, pow2(width_exp)).unwrap();
        let half = rational(1, 2);
        for (i, (r, _)) in roots.iter().enumerate() {
            let lo = match i {
                0 => r_add(r, &rational(-1, 1)),
                _ => r_mul(&r_add(&roots[i - 1].0, r), &half),
            };
            let hi = match roots.get(i + 1) {
                None => r_add(r, &rational(1, 1)),
                Some((next, _)) => r_mul(&r_add(r, next), &half),
            };
            let (b_lo, b_hi, _) = algebraic::bisect(&q_sf, &lo, &hi, Some(&target), None, check_simplest).unwrap();
            prop_assert!(b_lo <= *r && *r <= b_hi, "{:?} outside [{:?}, {:?}]", r, b_lo, b_hi);
            prop_assert!(b_lo == b_hi || r_add(&b_hi, &b_lo.neg()) <= target);
        }
    }

    #[test]
    fn series_products_are_truncated_convolutions(
        c1 in prop::collection::vec((-9i128..10, 1i128..5), 0..8),
        c2 in prop::collection::vec((-9i128..10, 1i128..5), 0..8),
        (zeros1, zeros2) in (0usize..3, 0usize..3),
        max_len in -2i64..20,
    ) {
        let series_of = |zeros: usize, c: &[(i128, i128)]| {
            let mut out = vec![rational(0, 1); zeros];
            out.extend(c.iter().map(|&(n, d)| rational(n, d)));
            out
        };
        let (a, b) = (series_of(zeros1, &c1), series_of(zeros2, &c2));
        // The product cut to n = min(max_len, len(a) + len(b) - 1) terms (none when
        // n <= 0), without its leading zeros, which it counts.
        let full = a.len() + b.len();
        let n = if max_len > 0 && full > 1 { (max_len as usize).min(full - 1) } else { 0 };
        let mut product = vec![rational(0, 1); n];
        for (i, x) in a.iter().enumerate() {
            for (j, y) in b.iter().enumerate() {
                if i + j < n {
                    product[i + j] = r_add(&product[i + j], &r_mul(x, y));
                }
            }
        }
        let want = match product.iter().position(|x| !x.is_zero()) {
            Some(lead) => (lead, product.split_off(lead)),
            None => (0, Vec::new()),
        };
        prop_assert_eq!(laurent::series_product(&a, &b, max_len).unwrap(), want);
    }
}

// ---------------------------------------------------------------------------
// Decimal arithmetic and Bernoulli numbers
// ---------------------------------------------------------------------------

/// Whether `a / d >= 10^t`, for `a, d > 0`.
fn at_least_ten_pow(a: &Int, d: &Int, t: i64) -> bool {
    if t >= 0 {
        a >= &mul(d, &ten_pow(t.unsigned_abs()))
    } else {
        &mul(a, &ten_pow(t.unsigned_abs())) >= d
    }
}

/// `num / den` (`den > 0`) rounded to `prec` significant digits with `round`, as a
/// fraction: the textbook definition of a correctly rounded decimal operation.
fn round_to_prec(num: &Int, den: &Int, prec: u64, round: Round) -> (Int, Int) {
    if num.is_zero() {
        return (Int::ZERO, Int::ONE);
    }
    let negative = num.is_negative();
    let a = num.abs();
    // The exponent t of the leading digit: 10^t <= a / den < 10^(t + 1).
    let mut t = a.to_decimal().len() as i64 - den.to_decimal().len() as i64;
    while at_least_ten_pow(&a, den, t + 1) {
        t += 1;
    }
    while !at_least_ten_pow(&a, den, t) {
        t -= 1;
    }
    let mut e = t - (prec as i64 - 1);
    let (scaled_num, scaled_den) = if e >= 0 {
        (a.clone(), mul(den, &ten_pow(e.unsigned_abs())))
    } else {
        (mul(&a, &ten_pow(e.unsigned_abs())), den.clone())
    };
    let (mut q, r) = scaled_num.divmod_floor(&scaled_den).unwrap();
    let up = match round {
        Round::Floor => negative && !r.is_zero(),
        Round::Ceiling => !negative && !r.is_zero(),
        Round::HalfEven => {
            let twice = &r + &r;
            twice > scaled_den || (twice == scaled_den && q.is_odd())
        }
    };
    if up {
        q = &q + &Int::ONE;
        if q == ten_pow(prec) {
            q = ten_pow(prec - 1);
            e += 1;
        }
    }
    let q = if negative { -q } else { q };
    if e >= 0 {
        (mul(&q, &ten_pow(e.unsigned_abs())), Int::ONE)
    } else {
        (q, ten_pow(e.unsigned_abs()))
    }
}

/// The value of a decimal as a fraction.
fn dec_value(x: &Dec) -> (Int, Int) {
    let coef = if x.is_signed() {
        -x.coefficient().clone()
    } else {
        x.coefficient().clone()
    };
    let e = x.exponent();
    if e >= 0 {
        (mul(&coef, &ten_pow(e.unsigned_abs())), Int::ONE)
    } else {
        (coef, ten_pow(e.unsigned_abs()))
    }
}

fn same_value(a: &(Int, Int), b: &(Int, Int)) -> bool {
    mul(&a.0, &b.1) == mul(&b.0, &a.1)
}

proptest! {
    #![proptest_config(config(1024))]

    #[test]
    fn decimal_operations_are_correctly_rounded(
        ac in any::<i64>(),
        ae in -30i64..30,
        bc in any::<i64>(),
        be in -30i64..30,
        prec in 1u64..40,
        mode in 0u8..3,
    ) {
        let round = [Round::Floor, Round::Ceiling, Round::HalfEven][usize::from(mode)];
        let a = Dec::parse(&format!("{ac}E{ae}")).unwrap();
        let b = Dec::parse(&format!("{bc}E{be}")).unwrap();
        let (an, ad) = dec_value(&a);
        let (bn, bd) = dec_value(&b);
        let mut ctx = Decimals::new();
        let den = mul(&ad, &bd);
        let sum = round_to_prec(&(&mul(&an, &bd) + &mul(&bn, &ad)), &den, prec, round);
        let difference = round_to_prec(&(&mul(&an, &bd) - &mul(&bn, &ad)), &den, prec, round);
        let product = round_to_prec(&mul(&an, &bn), &den, prec, round);
        prop_assert!(same_value(&dec_value(&ctx.add(&a, &b, prec, round).unwrap()), &sum));
        prop_assert!(same_value(&dec_value(&ctx.sub(&a, &b, prec, round).unwrap()), &difference));
        prop_assert!(same_value(&dec_value(&ctx.mul(&a, &b, prec, round).unwrap()), &product));
        if bc != 0 {
            let (qn, qd) = (mul(&an, &bd), mul(&ad, &bn));
            let (qn, qd) = if qd.is_negative() { (-qn, -qd) } else { (qn, qd) };
            let quotient = round_to_prec(&qn, &qd, prec, round);
            prop_assert!(same_value(&dec_value(&ctx.div(&a, &b, prec, round).unwrap()), &quotient));
        }
        let fixed = round_to_prec(&an, &ad, prec, round);
        prop_assert!(same_value(&dec_value(&ctx.fix(a.clone(), prec, round).unwrap()), &fixed));
        for result in [
            ctx.add(&a, &b, prec, round).unwrap(),
            ctx.mul(&a, &b, prec, round).unwrap(),
        ] {
            prop_assert!(result.coefficient().to_decimal().len() as u64 <= prec);
        }
    }
}

/// `B_j` with `B_1 = -1/2`.
fn bernoulli(j: u64) -> Rational {
    match j {
        0 => rational(1, 1),
        1 => rational(-1, 2),
        _ if j % 2 == 1 => rational(0, 1),
        _ => {
            let (num, den) = zeta::bernoulli_even(j / 2).unwrap();
            Rational::new(num, den).unwrap()
        }
    }
}

#[test]
fn bernoulli_numbers_have_their_known_values() {
    for (k, num, den) in [
        (1u64, 1i128, 6i128),
        (2, -1, 30),
        (3, 1, 42),
        (4, -1, 30),
        (5, 5, 66),
        (6, -691, 2_730),
        (7, 7, 6),
        (10, -174_611, 330),
    ] {
        let (n, d) = zeta::bernoulli_even(k).unwrap();
        assert_eq!((n, d), (int(num), int(den)), "B_{}", 2 * k);
    }
}

proptest! {
    #![proptest_config(config(64))]

    #[test]
    fn bernoulli_numbers_satisfy_their_recurrence(m in 1u64..160) {
        // sum_{j=0}^{m} C(m + 1, j) B_j = 0.
        let mut binomial = Int::ONE;
        let mut total = rational(0, 1);
        for j in 0..=m {
            let term = Rational::from_int(binomial.clone()).mul(&bernoulli(j)).unwrap();
            total = total.add(&term).unwrap();
            binomial = mul(&binomial, &Int::from(m + 1 - j)).div_exact(&Int::from(j + 1)).unwrap();
        }
        prop_assert!(total.is_zero(), "m = {}", m);
    }
}

/// `zeta(2k) = |B_2k| (2 pi)^(2k) / (2 (2k)!)` at the ends of `[t, t + 1] / 10^50`, with
/// `t` the first 51 digits of pi, as `(lo, hi, den)`.
fn even_zeta_bounds(k: u64) -> (Int, Int, Int) {
    let (bn, bd) = zeta::bernoulli_even(k).unwrap();
    let t = Int::from_decimal_digits(PI_50).unwrap();
    let factorial = (1..=2 * k).fold(Int::ONE, |acc, i| mul(&acc, &Int::from(i)));
    let two = Int::from(2u64);
    let den = mul(&mul(&mul(&two, &factorial), &bd.abs()), &ten_pow(100 * k));
    let lo = mul(&bn.abs(), &pow(&mul(&two, &t), 2 * k));
    let hi = mul(&bn.abs(), &pow(&mul(&two, &(&t + &Int::ONE)), 2 * k));
    (lo, hi, den)
}

proptest! {
    #![proptest_config(config(64))]

    #[test]
    fn rational_powers_enclose_their_value(
        n in 1u64..=1_000_000,
        p in prop_oneof![-20i64..=-1, 1i64..=20],
        q in 1i64..=6,
        prec in 10u64..=60,
    ) {
        let g = gcd_u128(u128::from(p.unsigned_abs()), u128::from(q.unsigned_abs())) as i64;
        let (p, q) = (p / g, q / g);
        let mut dm = Decimals::new();
        let (lo, hi) = zeta::power_endpoints(&mut dm, &Int::from(n), &Int::from(p), &Int::from(q), prec).unwrap();
        let ((ln, ld), (hn, hd)) = (dec_value(&lo), dec_value(&hi));
        let (q, np) = (q.unsigned_abs(), pow(&Int::from(n), p.unsigned_abs()));
        // lo^q <= n^p <= hi^q, or lo^q n^|p| <= 1 <= hi^q n^|p| when p < 0 ...
        let (lq, lqd, hq, hqd) = (pow(&ln, q), pow(&ld, q), pow(&hn, q), pow(&hd, q));
        if p > 0 {
            prop_assert!(lq <= mul(&np, &lqd) && mul(&np, &hqd) <= hq);
        } else {
            prop_assert!(mul(&lq, &np) <= lqd && hqd <= mul(&hq, &np));
        }
        // ... within a few units of the last of `prec` digits: (hi - lo) 10^(prec - 3) <= hi.
        let width = &mul(&hn, &ld) - &mul(&ln, &hd);
        prop_assert!(mul(&width, &ten_pow(prec - 3)) <= mul(&hn, &ld));
    }

    #[test]
    fn zeta_enclosures_agree_and_hold_the_even_values(
        (sp, sq) in prop::sample::select(vec![
            (2i128, 1i128), (3, 1), (4, 1), (6, 1), (3, 2), (5, 2), (7, 3), (5, 4),
            (12, 1), (20, 1), (41, 2), (30, 1), (40, 1),
        ]),
        digits in 5u64..=30,
        n_dir in 3u64..=64,
    ) {
        let s = rational(sp, sq);
        let mut dm = Decimals::new();
        // The precision and the cut of the first attempt of `decimal_zeta_interval`.
        let prec = digits + 32;
        let n_cut = 20u64.max((48 * (digits + 24)).div_ceil(100) + 8);
        let m_limit = 64u64.max(7 * n_cut / 2 + 16);
        let mut enclosures = Vec::new();
        if let zeta::EmOutcome::Enclosure(iv) = zeta::euler_maclaurin(&mut dm, &s, digits, n_cut, m_limit, prec).unwrap() {
            enclosures.push(iv);
        }
        if let Some(iv) = zeta::direct_path(&mut dm, &s, digits, n_dir, prec).unwrap() {
            enclosures.push(iv);
        }
        let bounds: Vec<_> = enclosures.iter().map(|iv| (dec_value(&iv.lo), dec_value(&iv.hi))).collect();
        for ((ln, ld), (hn, hd)) in &bounds {
            // 0 <= hi - lo <= 10^-digits.
            let width = &mul(hn, ld) - &mul(ln, hd);
            prop_assert!(!width.is_negative());
            prop_assert!(mul(&width, &ten_pow(digits)) <= mul(hd, ld));
            if sq == 1 && sp % 2 == 0 {
                let (z_lo, z_hi, z_den) = even_zeta_bounds(sp as u64 / 2);
                prop_assert!(mul(ln, &z_den) <= mul(&z_hi, ld), "zeta({}) lies below the enclosure", sp);
                prop_assert!(mul(&z_lo, hd) <= mul(hn, &z_den), "zeta({}) lies above the enclosure", sp);
            }
        }
        // Two enclosures of zeta(s) overlap.
        if let [((an, ad), (ahn, ahd)), ((bn, bd), (bhn, bhd))] = &bounds[..] {
            prop_assert!(mul(an, bhd) <= mul(bhn, ad) && mul(bn, ahd) <= mul(ahn, bd));
        }
    }
}

// ---------------------------------------------------------------------------
// Streams
// ---------------------------------------------------------------------------

/// Draws batches of the given sizes in turn until a short batch ends the stream or
/// `enough` terms have come.
fn drain<T, E: std::fmt::Debug>(
    mut next: impl FnMut(usize) -> Result<Vec<T>, E>,
    sizes: &[usize],
    enough: usize,
) -> Vec<T> {
    let mut out = Vec::new();
    for size in sizes.iter().cycle() {
        let batch = next(*size).unwrap();
        let short = batch.len() < *size;
        out.extend(batch);
        if short || out.len() >= enough {
            break;
        }
    }
    out
}

proptest! {
    #![proptest_config(config(128))]

    // The primes coprime to b are the irreducibles of Z[1/b] (primos nicolianos, for b = 10).
    #[test]
    fn prime_streams_are_the_sieve(
        limit in prop::option::of(0u64..30_000),
        coprime_to in prop::option::of(1u64..5_000),
        sizes in prop::collection::vec(1usize..700, 1..6),
    ) {
        let mut stream = generators::PrimeStream::new(limit, coprime_to).unwrap();
        // A bounded stream runs to its end; an unbounded one gives its first 3,000 terms.
        let wanted = 3_000;
        let enough = if limit.is_some() { usize::MAX } else { wanted };
        let mut got = drain(|n| stream.next_batch(n), &sizes, enough);
        let mut expected: Vec<u64> = oracle_primes()
            .iter()
            .copied()
            .filter(|&p| limit.is_none_or(|limit| p <= limit))
            .filter(|&p| coprime_to.is_none_or(|b| b % p != 0))
            .collect();
        if limit.is_none() {
            got.truncate(wanted);
            expected.truncate(wanted);
        }
        prop_assert_eq!(got, expected);
    }

    #[test]
    fn almost_prime_streams_count_prime_factors(
        k in 2u32..7,
        limit in prop::option::of(0u64..=OMEGA_LIMIT),
        coprime_to in prop::option::of(1u64..300),
        sizes in prop::collection::vec(1usize..500, 1..6),
    ) {
        let mut stream = generators::AlmostPrimeStream::new(k, limit, coprime_to).unwrap();
        let mut got = Vec::new();
        for size in sizes.iter().cycle() {
            let batch = stream.next_batch(*size).unwrap();
            let short = batch.len() < *size;
            let past = batch.last().is_some_and(|&n| n > OMEGA_LIMIT);
            got.extend(batch);
            if short || past {
                break;
            }
        }
        got.retain(|&n| n <= OMEGA_LIMIT);
        let omega = big_omega();
        let expected: Vec<u64> = (1..=limit.unwrap_or(OMEGA_LIMIT))
            .filter(|&n| omega[n as usize] == k)
            .filter(|&n| coprime_to.is_none_or(|b| gcd_u128(n.into(), b.into()) == 1))
            .collect();
        prop_assert_eq!(got, expected);
    }

    #[test]
    fn recurrence_streams_follow_their_recurrence(
        coeffs in prop::collection::vec(-6i64..7, 1..5),
        seeds in prop::collection::vec(-20i64..20, 4),
        sizes in prop::collection::vec(1usize..20, 1..6),
    ) {
        let k = coeffs.len();
        let init: Vec<Int> = seeds[..k].iter().copied().map(Int::from).collect();
        let coeffs: Vec<Int> = coeffs.into_iter().map(Int::from).collect();
        let mut stream = generators::RecurrenceStream::new(coeffs.clone(), init.clone()).unwrap();
        let got = drain(|n| stream.next_batch(n), &sizes, 60);
        let mut seq = init;
        while seq.len() < k + got.len() {
            let n = seq.len();
            // a_n = sum_{i=1}^{k} coeffs[i - 1] a_{n - i}.
            let mut next = Int::ZERO;
            for (c, a) in coeffs.iter().zip(seq[n - k..].iter().rev()) {
                next = &next + &mul(c, a);
            }
            seq.push(next);
        }
        prop_assert_eq!(&got[..], &seq[k..]);
    }
}

/// The largest limit of the record oracle.
const RECORD_LIMIT: u64 = 60_000;

/// The divisors `d` of `prod p_i^(e_i)` with `Omega(d) = r`: the exponent vectors
/// `0 <= f_i <= e_i` that sum to `r`, counted one by one.
fn exponent_choices(exponents: &[u32], r: u32) -> u64 {
    match exponents.split_first() {
        None => u64::from(r == 0),
        Some((&e, rest)) => (0..=e.min(r)).map(|f| exponent_choices(rest, r - f)).sum(),
    }
}

/// The strict records of `score` among the integers from 1 to `limit` whose primes do not
/// divide `coprime_to` and whose exponents are at most `max_exp`, each scored from its
/// factorization. 1 is listed only with `include_one`, and the records start above its
/// score.
fn records_by_brute_force(
    score: Score,
    limit: u64,
    max_exp: Option<u32>,
    coprime_to: Option<u64>,
    include_one: bool,
) -> Vec<(u64, u64)> {
    let score_of = |exponents: &[u32]| match score {
        Score::Divisors => exponents.iter().map(|&e| u64::from(e) + 1).product::<u64>(),
        Score::TauR(r) => exponent_choices(exponents, r),
    };
    let mut best = score_of(&[]);
    let mut out = Vec::new();
    if include_one && limit >= 1 {
        out.push((1, best));
    }
    for n in 2..=limit {
        let factors = factor_td(n);
        if coprime_to.is_some_and(|b| factors.iter().any(|&(p, _)| b % p == 0))
            || max_exp.is_some_and(|m| factors.iter().any(|&(_, e)| e > m))
        {
            continue;
        }
        let exponents: Vec<u32> = factors.iter().map(|&(_, e)| e).collect();
        let s = score_of(&exponents);
        if s > best {
            best = s;
            out.push((n, s));
        }
    }
    out
}

proptest! {
    #![proptest_config(config(64))]

    // The records of tau coprime to b are the coprime-to-b highly composite numbers
    // (antiprimos decimales, for b = 10), and the records of tau_2 the highly
    // semiprime-divisible numbers (antisemiprimos).
    #[test]
    fn records_are_the_records_of_their_score(
        score in prop_oneof![Just(Score::Divisors), (0u32..=6).prop_map(Score::TauR)],
        limit in 0u64..=RECORD_LIMIT,
        max_exp in prop::option::of(1u32..=4),
        coprime_to in prop::option::of(1u64..=30),
        include_one in any::<bool>(),
    ) {
        let mut stream =
            generators::RecordStream::new(score, Some(Int::from(limit)), max_exp, coprime_to, include_one).unwrap();
        let mut got = Vec::new();
        while let Some(record) = stream.next_record().unwrap() {
            let value = record
                .primes
                .iter()
                .zip(&record.exponents)
                .fold(Int::ONE, |acc, (&p, &e)| mul(&acc, &pow(&Int::from(p), u64::from(e))));
            prop_assert_eq!(&value, &record.value);
            got.push((record.value.to_u64().unwrap(), record.score));
        }
        prop_assert_eq!(got, records_by_brute_force(score, limit, max_exp, coprime_to, include_one));
    }

    // Irreducibles of the bounded decimal level D_k (primos nicolianos, for base 10).
    #[test]
    fn decimal_levels_follow_their_definitions(k in 1u32..=11, raw_base in any::<u64>()) {
        // Levels of at most 2,048 numerators: the oracles below are quadratic.
        let max_base = (2u64..=2_048).take_while(|b| b.pow(k) <= 2_048).last().unwrap();
        let base = 2 + raw_base % (max_base - 1);
        let bound = base.pow(k);
        // m b^k = a c with 1 <= a, c < b^k: a divisor a of m b^k with m < a < b^k, since
        // c < b^k exactly when a > m.
        let irreducible: Vec<u64> = (1..bound).filter(|&m| !(m + 1..bound).any(|a| m * bound % a == 0)).collect();
        prop_assert_eq!(generators::decimal_level_irreducibles(k, base).unwrap(), irreducible);
        if k >= 2 {
            // m = a c with 1 <= a < b^i and 1 <= c < b^(k - i) for some 1 <= i <= k / 2.
            let covered = |m: u64| (1..=k / 2).any(|i| (1..base.pow(i)).any(|a| m % a == 0 && m / a < base.pow(k - i)));
            let uncovered: Vec<u64> = (1..bound).filter(|&m| !covered(m)).collect();
            prop_assert_eq!(generators::decimal_cross_level_uncovered(k, base).unwrap(), uncovered);
        }
    }
}

// ---------------------------------------------------------------------------
// Operators and analyzers
// ---------------------------------------------------------------------------

/// Products of small prime powers below `2^64`, where radicals differ most from their
/// argument.
fn smooth_numbers() -> impl Strategy<Value = u64> {
    prop::collection::vec((0usize..12, 1u32..12), 1..8).prop_map(|factors| {
        let primes = [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
        let mut n = 1u64;
        for (i, e) in factors {
            match primes[i].checked_pow(e).and_then(|q| n.checked_mul(q)) {
                Some(m) => n = m,
                None => break,
            }
        }
        n
    })
}

proptest! {
    #![proptest_config(config(512))]

    #[test]
    fn radicals_keep_the_primes_of_their_argument(
        n in prop_oneof![1u64..=u64::MAX, 1u64..(1 << 32), smooth_numbers()],
    ) {
        let r = operators::rad(n).unwrap();
        prop_assert_eq!(n % r, 0);
        // n divides r^64 exactly when every prime of n divides r.
        prop_assert_eq!(pow_mod_u128(r.into(), 64, n.into()), 0);
        let factors = operators::distinct_prime_factors(n).unwrap();
        prop_assert!(factors.windows(2).all(|w| w[0] < w[1]));
        prop_assert_eq!(factors.iter().map(|&p| u128::from(p)).product::<u128>(), u128::from(r));
        for &p in &factors {
            prop_assert!(residue::is_probable_prime(&Int::from(p)).unwrap());
        }
        if n < 1 << 32 {
            prop_assert_eq!(r, rad_td(n));
        }
    }

    #[test]
    fn radical_lcms_are_lcms_of_radicals(
        a in prop_oneof![1u64..=u64::MAX, smooth_numbers()],
        b in prop_oneof![1u64..=u64::MAX, smooth_numbers()],
    ) {
        let (ra, rb) = (u128::from(operators::rad(a).unwrap()), u128::from(operators::rad(b).unwrap()));
        prop_assert_eq!(operators::rad_lcm(a, b).unwrap(), ra / gcd_u128(ra, rb) * rb);
    }

    #[test]
    fn radicals_of_dense_batches_match_trial_division(
        lo in prop_oneof![Just(1u64), 1u64..=1 << 12, 1u64..=1 << 24],
        len in 0u64..2_048,
        layout in 0u8..5,
        seed in any::<u64>(),
    ) {
        // Windows of a range, reversed, scrambled with repetitions, every third value, and
        // sequences 1 to 40 numbers apart: batches that the sieve by windows of `rad_batch`
        // takes up to 32 numbers apart, once they are long enough.
        let mut x = seed | 1;
        let ns: Vec<u64> = match layout {
            0 => (lo..lo + len).collect(),
            1 => (lo..lo + len).rev().collect(),
            2 => (0..len)
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    lo + x % len
                })
                .collect(),
            3 => (0..len).map(|i| lo + 3 * i).collect(),
            _ => (0..len).map(|i| lo + (1 + seed % 40) * i).collect(),
        };
        let radicals = operators::rad_batch(&ns).unwrap();
        prop_assert_eq!(radicals.len(), ns.len());
        for (&n, &r) in ns.iter().zip(&radicals) {
            prop_assert_eq!(r, rad_td(n), "rad({})", n);
        }
    }

    // The modular power residue operator f_b(n) = b^n mod n (Operador Nicoliano (de
    // residuo modular)).
    #[test]
    fn power_residues_match_square_and_multiply(n in 1u64..=u64::MAX, base in any::<u64>()) {
        let expected = pow_mod_u128(base.into(), n.into(), n.into());
        prop_assert_eq!(u128::from(operators::power_residue(n, base).unwrap()), expected);
    }

    #[test]
    fn power_residues_of_small_moduli_match_square_and_multiply(
        n in 1u64..1 << 16,
        base in prop_oneof![any::<u64>(), 0u64..=1 << 16],
    ) {
        // Below 2^16 the powering takes Lemire's remainder.
        let expected = pow_mod_u128(base.into(), n.into(), n.into());
        prop_assert_eq!(u128::from(operators::power_residue(n, base).unwrap()), expected);
    }

    #[test]
    fn power_residues_of_even_moduli_match_square_and_multiply(
        m in prop_oneof![Just(1u64), 1u64..=1 << 20, 1u64..=u64::MAX],
        v in 1u32..64,
        base in prop_oneof![any::<u64>(), 0u64..=16],
    ) {
        // n = 2^v m with m odd, below 2^64: the path of the Chinese remainder theorem.
        let m = (m >> v) | 1;
        let n = m << v;
        let expected = pow_mod_u128(base.into(), n.into(), n.into());
        prop_assert_eq!(u128::from(operators::power_residue(n, base).unwrap()), expected);
    }

    #[test]
    fn digits_in_a_base_parse_back(n in any::<u64>(), base in 2u64..=36) {
        let text = operators::format_in_base(n, base).unwrap();
        prop_assert_eq!(u64::from_str_radix(&text, base as u32), Ok(n));
        prop_assert!(n == 0 || !text.starts_with('0'));
        if n > 0 {
            prop_assert_eq!(operators::digit_count(n, base), text.len() as u64);
        }
    }

    // The modular power residue operator f_b(n) = b^n mod n (Operador Nicoliano (de
    // residuo modular)).
    #[test]
    fn thermometer_statistics_follow_their_definition(
        ns in prop::collection::vec(prop_oneof![1u64..=u64::MAX, 1u64..5_000], 0..60),
        base in prop_oneof![1u64..=u64::MAX, 1u64..40],
    ) {
        let stats = analyzers::modular_thermometer(&ns, base).unwrap();
        let residues: Vec<u64> = ns
            .iter()
            .map(|&n| u64::try_from(pow_mod_u128(base.into(), n.into(), n.into())).unwrap())
            .collect();
        let extinctions = residues.iter().filter(|&&r| r == 0).count() as u64;
        let fermat = ns.iter().zip(&residues).filter(|&(&n, &r)| r == base % n).count() as u64;
        prop_assert_eq!(stats.extinctions, extinctions);
        prop_assert_eq!(stats.fermat_fixed, fermat);
        // The unreduced sum: sum_i r_i prod_{j != i} n_j over prod_i n_i, nonzero r only.
        let pairs: Vec<(u64, u64)> = residues.iter().zip(&ns).filter(|&(&r, _)| r != 0).map(|(&r, &n)| (r, n)).collect();
        let mut den = Int::ONE;
        for &(_, n) in &pairs {
            den = mul(&den, &Int::from(n));
        }
        let mut num = Int::ZERO;
        for (i, &(r, _)) in pairs.iter().enumerate() {
            let mut term = Int::from(r);
            for (j, &(_, n)) in pairs.iter().enumerate() {
                if i != j {
                    term = mul(&term, &Int::from(n));
                }
            }
            num = &num + &term;
        }
        prop_assert_eq!(analyzers::residue_sum(&pairs).unwrap(), (num.clone(), den.clone()));
        prop_assert_eq!(stats.num, num);
        prop_assert_eq!(stats.den, den);
    }
}

/// `n` in base `base`, with capital letters past 9, by repeated division.
fn base_text(n: u64, base: u64) -> String {
    if n == 0 {
        return "0".to_owned();
    }
    let alphabet = b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ";
    digits_of(n, base)
        .iter()
        .map(|&d| char::from(alphabet[d as usize]))
        .collect()
}

proptest! {
    #![proptest_config(config(256))]

    // The positional zero-padding operators M1, M2 and CrossPad (estiramiento).
    #[test]
    fn padded_concatenations_follow_their_definition(
        values in prop::collection::vec(prop_oneof![0u64..1_000, any::<u64>()], 0..12),
        listed in prop::collection::vec(0u64..6, 0..12),
        linear in prop::option::of((0u64..5, 0u64..4)),
        max_terms in prop::option::of(0u64..14),
        max_digits in prop::option::of(0u64..200),
        base in 2u64..=36,
    ) {
        // The zeros before term j >= 2: start + (j - 2) step, as in pad_linear, or the
        // (j - 1)-th entry of a finite list, as in cross_pad, whose end ends the digits.
        let zeros = |j: u64| match linear {
            Some((start, step)) => Some(start + (j - 2) * step),
            None => listed.get((j - 2) as usize).copied(),
        };
        let mut text = String::new();
        for (j, &v) in (1u64..).zip(&values) {
            if max_terms.is_some_and(|m| j > m) {
                break;
            }
            if j >= 2 {
                let Some(count) = zeros(j) else { break };
                text.push_str(&"0".repeat(count as usize));
            }
            text.push_str(&base_text(v, base));
        }
        if let Some(limit) = max_digits {
            text.truncate(limit as usize);
        }
        let got = operators::pad_digits(
            values.iter().map(|&v| Ok(v)),
            |j| {
                Ok(match linear {
                    Some((start, step)) => Some(operators::linear_zeros(start, step, j)?),
                    None => listed.get((j - 2) as usize).copied(),
                })
            },
            max_terms,
            max_digits,
            base,
        )
        .unwrap();
        prop_assert_eq!(got, text);
    }

    #[test]
    fn staircases_follow_their_definition(
        values in prop::collection::vec(prop_oneof![1u64..1_000, 1u64..=u64::MAX], 0..20),
        terms in 0u64..25,
        base in 2u64..=36,
    ) {
        // 0^(L - 1) 1 for each of the first `terms` values, L its number of digits; "0"
        // when there is none.
        let mut text: String = values
            .iter()
            .take(terms as usize)
            .map(|&v| format!("{}1", "0".repeat(digits_of(v, base).len() - 1)))
            .collect();
        if text.is_empty() {
            text.push('0');
        }
        let got = operators::staircase_digits(values.iter().map(|&v| Ok(v)), terms, base).unwrap();
        prop_assert_eq!(got, text);
    }

    // The carry-free radical embedding Phi_b(n) (escala de Copeland–Erdős radical).
    #[test]
    fn radical_embeddings_follow_their_definition(
        n in prop_oneof![1u64..5_000, smooth_numbers()],
        base in 2u64..=36,
        min_primes in 0usize..300,
    ) {
        // For the primes up to the largest prime factor of n, and at least `min_primes`
        // of them: the digits of p when p divides n, as many zeros when it does not; "0"
        // when there is no prime.
        let largest = factor_td(n).last().map_or(0, |&(p, _)| p);
        let below = oracle_primes().iter().take_while(|&&p| p <= largest).count();
        let mut text: String = oracle_primes()
            .iter()
            .take(below.max(min_primes))
            .map(|&p| {
                let digits = base_text(p, base);
                if n % p == 0 { digits } else { "0".repeat(digits.len()) }
            })
            .collect();
        if text.is_empty() {
            text.push('0');
        }
        prop_assert_eq!(operators::radical_embed_digits(n, base, min_primes as u64).unwrap(), text);
    }
}

proptest! {
    #![proptest_config(config(24))]

    #[test]
    fn batches_on_the_pool_match_the_scalar_kernels(
        ns in prop::collection::vec(1u64..(1 << 36), 0..2_600),
        base in 2u64..1_000,
    ) {
        let rads: Vec<u64> = ns.iter().map(|&n| operators::rad(n).unwrap()).collect();
        prop_assert_eq!(operators::rad_batch(&ns).unwrap(), rads);
        let residues: Vec<u64> = ns.iter().map(|&n| operators::power_residue(n, base).unwrap()).collect();
        prop_assert_eq!(operators::power_residue_batch(&ns, base).unwrap(), residues);
        let reversed: Vec<u64> = ns.iter().rev().copied().collect();
        let lcms: Vec<u128> = ns.iter().zip(&reversed).map(|(&a, &b)| operators::rad_lcm(a, b).unwrap()).collect();
        prop_assert_eq!(operators::rad_lcm_batch(&ns, &reversed).unwrap(), lcms);
    }

    #[test]
    fn residue_sums_do_not_depend_on_the_order_of_the_pairs(
        pairs in prop::collection::vec(
            (2u64..=u64::MAX).prop_flat_map(|n| (1..n, Just(n))),
            0..2_600,
        )
        .prop_shuffle()
        .prop_flat_map(|pairs| (Just(pairs.clone()), Just(pairs).prop_shuffle())),
    ) {
        let (first, second) = pairs;
        prop_assert_eq!(analyzers::residue_sum(&first).unwrap(), analyzers::residue_sum(&second).unwrap());
    }
}

/// Checks that `root` is `floor(x^(1/k))` by its definition, in schoolbook arithmetic:
/// `r^k <= x < (r + 1)^k`; `None` for `x < 0`.
fn check_root(x: &Number, root: Option<Integer>, k: u64) -> Result<(), TestCaseError> {
    let Some(r) = root else {
        prop_assert!(x.is_negative(), "root {} of {}", k, x);
        return Ok(());
    };
    prop_assert!(!x.is_negative(), "root {} of {}", k, x);
    let r = number(&r);
    let above = &r + &Number::from(1);
    prop_assert!(!r.is_negative(), "root {} of {}", k, x);
    prop_assert!(r.checked_pow(k).unwrap() <= *x, "root {} of {}", k, x);
    prop_assert!(above.checked_pow(k).unwrap() > *x, "root {} of {}", k, x);
    Ok(())
}

/// `pow(a, e, m)` by squares and products from the top bit of `e`, each reduced by
/// `divmod_floor`: the textbook method on the products and divisions of the engine, which
/// the properties above check, against its powers by Montgomery's windows (#301). `None`
/// for `e < 0` or `m <= 0`, as `Int::pow_mod`.
fn pow_mod_by_squares(a: &Integer, e: &Integer, m: &Integer) -> Option<Integer> {
    if e.is_negative() || !m.is_positive() {
        return None;
    }
    let reduce = |x: &Integer| x.divmod_floor(m).unwrap().1;
    let base = reduce(a);
    let mut power = reduce(&Integer::ONE);
    for i in (0..e.bit_length()).rev() {
        power = reduce(&power.checked_mul(&power).unwrap());
        if e.test_bit(i) {
            power = reduce(&power.checked_mul(&base).unwrap());
        }
    }
    Some(power)
}

proptest! {
    #![proptest_config(config(256))]

    #[test]
    fn the_engine_takes_gcds_and_roots_as_schoolbook(
        (x, a) in engine_pairs(),
        (y, b) in engine_pairs(),
        k in 1u64..200,
    ) {
        prop_assert!(same(&a.gcd(&b), &x.gcd(&y)), "gcd({}, {})", x, y);
        prop_assert!(same(&a.gcd(&a), &x.gcd(&x)), "gcd({}, {})", x, x);
        check_root(&x, a.isqrt(), 2)?;
        check_root(&x, a.iroot_floor(k), k)?;
        prop_assert!(a.iroot_floor(0).is_none());
    }

    #[test]
    fn the_engine_raises_modular_powers_by_squares(
        (_, a) in engine_pairs(),
        (_, b) in engine_pairs(),
        (_, c) in engine_pairs(),
    ) {
        prop_assert_eq!(a.pow_mod(&b, &c), pow_mod_by_squares(&a, &b, &c));
        // An even modulus with many factors 2, and a power of 2.
        let shifted = c.abs().checked_shl(70).unwrap();
        prop_assert_eq!(a.pow_mod(&b, &shifted), pow_mod_by_squares(&a, &b, &shifted));
    }
}

/// gcds against identities that need no other gcd: `gcd(F(m), F(n)) = F(gcd(m, n))`, so
/// consecutive Fibonacci numbers are coprime, `gcd(a^k - 1, a^j - 1) = a^gcd(k, j) - 1`, and
/// the gcd of `a^k + 1` and `a^j + 1`.
#[test]
fn the_engine_takes_gcds_of_fibonacci_numbers_and_near_powers() {
    let mut fib = vec![Integer::ZERO, Integer::ONE];
    for i in 2..=6000 {
        let next = &fib[i - 1] + &fib[i - 2];
        fib.push(next);
    }
    let euclid = |mut m: usize, mut n: usize| {
        while n != 0 {
            (m, n) = (n, m % n);
        }
        m
    };
    for (m, n) in [
        (5999, 6000),
        (6000, 4500),
        (5000, 3750),
        (4096, 2048),
        (5987, 4181),
        (3600, 2700),
    ] {
        assert_eq!(fib[m].gcd(&fib[n]), fib[euclid(m, n)], "F({m}), F({n})");
    }
    let one = Integer::ONE;
    for base in [2u64, 3, 10, 0xffff_fffb] {
        let a = Integer::from_limbs_le(&[base]);
        for (k, j) in [(1000, 600), (997, 991), (1200, 1800), (4096, 1536)] {
            let x = &a.checked_pow(k).unwrap() - &one;
            let y = &a.checked_pow(j).unwrap() - &one;
            let g = &a
                .checked_pow(euclid(k as usize, j as usize) as u64)
                .unwrap()
                - &one;
            assert_eq!(x.gcd(&y), g, "{base}^{k} - 1, {base}^{j} - 1");
            // `gcd(a^k + 1, a^j + 1)` is `a^g + 1` when `k / g` and `j / g` are odd, else 1
            // or 2 as `a` is even or odd.
            let (x, y) = (&x + &one + &one, &y + &one + &one);
            let gk = euclid(k as usize, j as usize) as u64;
            let expected = if (k / gk) % 2 == 1 && (j / gk) % 2 == 1 {
                &a.checked_pow(gk).unwrap() + &one
            } else {
                Integer::from_limbs_le(&[1 + base % 2])
            };
            assert_eq!(x.gcd(&y), expected, "{base}^{k} + 1, {base}^{j} + 1");
        }
    }
}

/// The gcds, roots and modular powers of the engine against CPython's `int`, an oracle
/// independent of the engine (#301). `scripts/engine_gcd_root_fingerprints.py` took, from
/// the limbs that `splitmix_limbs` gives from the seed `0x301`, `x` and `y` of `n` limbs and
/// `c` of `ceil(n / 4)`, and printed the fingerprints of `gcd(x, y)`, `gcd(x c, y c)`,
/// `isqrt(x y)` and the floors of the cube and seventh roots of `x y`. From the seed `0x302`,
/// it took the base `b` of `2m` limbs, the exponent `e` and the number `d` of `m`, and printed
/// those of `pow(b, e, d | 1)` and `pow(-b, e, (d & ~1) << 70)`. 10^6 digits run in the job
/// `rigor` alone.
#[test]
fn gcds_roots_and_powers_match_cpython() {
    const ROOTS: [(usize, [u64; 5]); 2] = [
        (
            5_191,
            [
                0x3,
                0x54ef_24b8_2673_9fdb,
                0xe27a_b07a_fcd8_d0be,
                0xe7e0_4dbe_fd73_80af,
                0x4fb6_0727_7cc9_8786,
            ],
        ),
        (
            51_906,
            [
                0x5,
                0xbc7c_fe3e_dbe0_ed2f,
                0x588f_34ba_0081_e817,
                0x4f60_6668_ba65_7181,
                0x1c44_84e2_cd41_3f73,
            ],
        ),
    ];
    const POWERS: [(usize, [u64; 2]); 2] = [
        (64, [0x2e34_ebb3_6838_3cc2, 0x99c6_f041_61f1_fd39]),
        (128, [0x42e7_9e38_5369_cc37, 0xe7d3_4dfb_20da_b812]),
    ];
    for (n, want) in ROOTS {
        if n > 10_000 && !rigorous() {
            continue;
        }
        let mut state = 0x301u64;
        let x = Integer::from_limbs_le(&splitmix_limbs(&mut state, n));
        let y = Integer::from_limbs_le(&splitmix_limbs(&mut state, n));
        let c = Integer::from_limbs_le(&splitmix_limbs(&mut state, n.div_ceil(4)));
        let xy = x.checked_mul(&y).unwrap();
        let common = x.checked_mul(&c).unwrap().gcd(&y.checked_mul(&c).unwrap());
        let got = [
            fingerprint(&x.gcd(&y)),
            fingerprint(&common),
            fingerprint(&xy.isqrt().unwrap()),
            fingerprint(&xy.iroot_floor(3).unwrap()),
            fingerprint(&xy.iroot_floor(7).unwrap()),
        ];
        assert_eq!(got, want, "{n} limbs");
    }
    for (m, want) in POWERS {
        let mut state = 0x302u64;
        let b = Integer::from_limbs_le(&splitmix_limbs(&mut state, 2 * m));
        let e = Integer::from_limbs_le(&splitmix_limbs(&mut state, m));
        let mut d = splitmix_limbs(&mut state, m);
        d[0] |= 1;
        let odd = Integer::from_limbs_le(&d);
        d[0] &= !1;
        let even = Integer::from_limbs_le(&d).checked_shl(70).unwrap();
        let got = [
            fingerprint(&b.pow_mod(&e, &odd).unwrap()),
            fingerprint(&(-&b).pow_mod(&e, &even).unwrap()),
        ];
        assert_eq!(got, want, "{m} limbs");
    }
}

/// Decimal digits as text: each value of `digits`, below 10, is one digit.
fn digit_text(digits: &[u8]) -> String {
    digits.iter().map(|&d| char::from(b'0' + d)).collect()
}

proptest! {
    #![proptest_config(config(256))]

    #[test]
    fn the_engine_writes_digits_as_schoolbook((x, a) in engine_pairs(), radix in 0u8..=40) {
        prop_assert_eq!(a.to_decimal(), x.to_decimal());
        prop_assert_eq!(a.to_radix_upper(radix), x.to_radix_upper(radix));
        // The decimal digits of the magnitude read back as the magnitude.
        let text = a.to_decimal();
        let back = Integer::from_decimal_digits(text.trim_start_matches('-')).unwrap();
        prop_assert_eq!(back.to_sign_magnitude_le(), (false, a.to_sign_magnitude_le().1));
    }

    #[test]
    fn the_engine_parses_digits_as_schoolbook(
        digits in prop::collection::vec(0u8..10, 1..=120),
        zeros in 0usize..=30,
        (at, c) in (any::<prop::sample::Index>(), any::<char>()),
    ) {
        let text = "0".repeat(zeros) + &digit_text(&digits);
        let got = Integer::from_decimal_digits(&text).map(|y| y.to_sign_magnitude_le());
        let want = Number::from_decimal_digits(&text).map(|y| y.to_sign_magnitude_le());
        prop_assert_eq!(got, want);
        // A character that is not an ASCII digit, anywhere, makes the text invalid.
        if !c.is_ascii_digit() {
            let mut text = text;
            text.insert(at.index(text.len() + 1), c);
            prop_assert!(Integer::from_decimal_digits(&text).is_none(), "{:?}", text);
            prop_assert!(Number::from_decimal_digits(&text).is_none(), "{:?}", text);
        }
    }
}

proptest! {
    #![proptest_config(config(24))]

    // Up to 300 limbs: the engine writes the digits of a radix that is not a power of 2 by
    // halves above 24 limbs.
    #[test]
    fn the_engine_writes_and_parses_long_numbers_as_schoolbook(
        (x, a) in long_engine_pairs(),
        radix in 2u8..=36,
        digits in prop::collection::vec(0u8..10, 9_400..=10_100),
    ) {
        prop_assert_eq!(a.to_decimal(), x.to_decimal());
        prop_assert_eq!(a.to_radix_upper(radix), x.to_radix_upper(radix));
        // Around the 9,728 digits from which the engine parses by halves.
        let text = digit_text(&digits);
        let got = Integer::from_decimal_digits(&text).map(|y| y.to_sign_magnitude_le());
        let want = Number::from_decimal_digits(&text).map(|y| y.to_sign_magnitude_le());
        prop_assert_eq!(got, want);
    }
}

/// The fingerprint of an ASCII text: its bytes as little-endian words of 64 bits, the last
/// one padded with zero bytes, folded as [`fingerprint`] folds limbs.
fn text_fingerprint(text: &str) -> u64 {
    text.as_bytes().chunks(8).fold(0, |h: u64, chunk| {
        let mut word = [0; 8];
        word[..chunk.len()].copy_from_slice(chunk);
        h.wrapping_mul(0x9e37_79b9_7f4a_7c15)
            .wrapping_add(u64::from_le_bytes(word))
    })
}

/// The radix conversions of the engine against CPython's `int`, an oracle independent of
/// the engine (#302). `scripts/engine_radix_fingerprints.py` took `x` of `n` limbs from the
/// limbs that `splitmix_limbs` gives from the seed `0x1302`, wrote it in each radix of the
/// list that goes with `n` and `-x` in base 10, and printed the fingerprint of those texts
/// joined by newlines. From the seed `0x2302`, each next value `v` gave the digit `v mod 10`,
/// and it printed the fingerprint of the number that `00` and `d` such digits write. 10^6
/// digits run in the job `rigor` alone.
#[test]
fn radix_conversions_match_cpython() {
    let every: Vec<u8> = (2..=36).collect();
    let written: [(usize, &[u8], u64); 3] = [
        (300, &every, 0xf80c_76bb_a4f4_883a),
        (5_191, &[7, 10, 36], 0xe7d9_1fa2_62d3_6dee),
        (51_906, &[10], 0x0d9e_c815_01fb_d32e),
    ];
    for (n, radixes, want) in written {
        if n > 10_000 && !rigorous() {
            continue;
        }
        let mut state = 0x1302u64;
        let x = Integer::from_limbs_le(&splitmix_limbs(&mut state, n));
        let mut texts: Vec<String> = radixes
            .iter()
            .map(|&radix| x.to_radix_upper(radix).unwrap())
            .collect();
        texts.push((-&x).to_decimal());
        assert_eq!(text_fingerprint(&texts.join("\n")), want, "{n} limbs");
    }
    const PARSED: [(usize, u64); 3] = [
        (3_000, 0x1c33_bc87_4463_fe46),
        (100_000, 0x2e77_7f23_60c7_7944),
        (1_000_000, 0x7ae9_a6db_508e_b2e6),
    ];
    for (d, want) in PARSED {
        if d > 200_000 && !rigorous() {
            continue;
        }
        let mut state = 0x2302u64;
        let digits = splitmix_limbs(&mut state, d);
        let text: String = "00"
            .chars()
            .chain(digits.iter().map(|&v| char::from(b'0' + (v % 10) as u8)))
            .collect();
        let x = Integer::from_decimal_digits(&text).unwrap();
        assert_eq!(fingerprint(&x), want, "{d} digits");
    }
}

// ---------------------------------------------------------------------------
// Outward-rounded Ball arithmetic properties (B4.1, #359)
// ---------------------------------------------------------------------------

fn ball_encloses_rational(b: &Ball, r: &Rational) -> bool {
    let iv = b.to_exact_interval().expect("exact interval");
    iv.lo() <= r && r <= iv.hi()
}

fn arb_ball() -> impl Strategy<Value = Ball> {
    (
        any::<i64>().prop_map(|v| v >> 12),
        -40i64..=40i64,
        0u32..=(1u32 << 20),
        -40i64..=20i64,
    )
        .prop_map(|(mid_i, exp, rad_raw, rad_exp)| {
            let rad = if rad_raw == 0 {
                Mag::ZERO
            } else {
                Mag::from_int_abs_ceil(&Int::from(u64::from(rad_raw)), rad_exp).expect("finite mag")
            };
            Ball {
                mid: Int::from(mid_i),
                exp,
                rad,
            }
        })
}

proptest! {
    #![proptest_config(config(256))]

    #[test]
    fn ball_binary_ops_enclose_rational_endpoints(
        b1 in arb_ball(),
        b2 in arb_ball(),
        prec in prop_oneof![Just(16u64), Just(64u64), Just(128u64)],
        power in 0u64..=5u64,
    ) {
        let iv1 = b1.to_exact_interval().unwrap();
        let iv2 = b2.to_exact_interval().unwrap();
        let pts1 = [iv1.lo(), iv1.hi()];
        let pts2 = [iv2.lo(), iv2.hi()];

        let sum = b1.add(&b2, prec).unwrap();
        let diff = b1.sub(&b2, prec).unwrap();
        let prod = b1.mul(&b2, prec).unwrap();
        let sq = b1.sqr(prec).unwrap();
        let pw = b1.pow_u64(power, prec).unwrap();

        for x in &pts1 {
            prop_assert!(ball_encloses_rational(&sq, &x.mul(x).unwrap()));
            let mut exact_p = Rational::from_int(Int::ONE);
            for _ in 0..power {
                exact_p = exact_p.mul(x).unwrap();
            }
            prop_assert!(ball_encloses_rational(&pw, &exact_p));
            for y in &pts2 {
                prop_assert!(ball_encloses_rational(&sum, &x.add(y).unwrap()));
                prop_assert!(ball_encloses_rational(&diff, &x.sub(y).unwrap()));
                prop_assert!(ball_encloses_rational(&prod, &x.mul(y).unwrap()));
            }
        }

        // Division: must reject iff 0 in iv2; otherwise must enclose all 4 corner quotients.
        let b2_has_zero = !iv2.lo().numer().is_positive() && !iv2.hi().numer().is_negative();
        match b1.div(&b2, prec) {
            Err(KernelError::DivisionByZero(_)) => prop_assert!(b2_has_zero),
            Ok(q) => {
                prop_assert!(!b2_has_zero);
                for x in &pts1 {
                    for y in &pts2 {
                        prop_assert!(ball_encloses_rational(&q, &x.div(y).unwrap()));
                    }
                }
            }
            Err(other) => prop_assert!(false, "unexpected error in Ball::div: {other:?}"),
        }

        // Square root: must reject iff iv1.lo() <= 0; otherwise square of endpoints brackets iv1.
        let b1_strictly_pos = iv1.lo().numer().is_positive();
        match b1.sqrt(prec) {
            Err(KernelError::InvalidArgument(_)) => prop_assert!(!b1_strictly_pos),
            Ok(s) => {
                prop_assert!(b1_strictly_pos);
                let s_iv = s.to_exact_interval().unwrap();
                prop_assert!(!s_iv.hi().numer().is_negative());
                if s_iv.lo().numer().is_positive() {
                    prop_assert!(s_iv.lo().mul(s_iv.lo()).unwrap() <= *iv1.lo());
                }
                prop_assert!(s_iv.hi().mul(s_iv.hi()).unwrap() >= *iv1.hi());
            }
            Err(other) => prop_assert!(false, "unexpected error in Ball::sqrt: {other:?}"),
        }
    }

    #[test]
    fn ball_near_zero_family_div_and_sqrt_enclose_both_endpoints(
        j in 1u64..=320u64,
        prec in prop_oneof![Just(16u64), Just(96u64), Just(256u64)],
        negate in any::<bool>(),
    ) {
        let base = Ball {
            mid: Int::ONE.checked_shl(j).unwrap() + Int::ONE,
            exp: -(j as i64),
            rad: Mag::ONE,
        };
        let b = if negate { base.neg() } else { base };
        let iv = b.to_exact_interval().unwrap();
        let one = Ball::from_int(Int::ONE);
        let one_r = Rational::from_int(Int::ONE);

        let inv = one.div(&b, prec).unwrap();
        prop_assert!(ball_encloses_rational(&inv, &one_r.div(iv.lo()).unwrap()));
        prop_assert!(ball_encloses_rational(&inv, &one_r.div(iv.hi()).unwrap()));

        if !negate {
            let s = b.sqrt(prec).unwrap();
            let s_iv = s.to_exact_interval().unwrap();
            if s_iv.lo().numer().is_positive() {
                prop_assert!(s_iv.lo().mul(s_iv.lo()).unwrap() <= *iv.lo());
            }
            prop_assert!(s_iv.hi().mul(s_iv.hi()).unwrap() >= *iv.hi());
            // Tightness: upper bound of sqrt([2^-j, 2 + 2^-j]) stays below 2.5 for all j >= 1.
            let bound = Rational::new(Int::from(5i64), Int::from(2i64)).unwrap();
            prop_assert!(s_iv.hi() < &bound);
        } else {
            prop_assert!(matches!(b.sqrt(prec), Err(KernelError::InvalidArgument(_))));
        }
    }

    #[test]
    fn ball_elementary_functions_enclose_endpoints_and_identities(
        mid in -64i64..=64i64,
        exp in -4i64..=1i64,
        rad_exp in -12i64..=-1i64,
        prec in prop_oneof![Just(32u64), Just(64u64)],
    ) {
        let b = Ball {
            mid: Int::from(mid),
            exp,
            rad: Mag::two_pow(rad_exp).unwrap(),
        };
        let oracle_prec = prec + 96;
        let iv = b.to_exact_interval().unwrap();
        let lo_pt = Ball::from_rational(iv.lo(), oracle_prec).unwrap();
        let hi_pt = Ball::from_rational(iv.hi(), oracle_prec).unwrap();

        // exp: monotone enclosure of true exp(lo) and exp(hi) (via high-precision endpoint oracles)
        // + exp(x) * exp(-x) encloses 1.
        let exp_b = b.exp(prec).unwrap();
        let exp_iv = exp_b.to_exact_interval().unwrap();
        let exp_lo_oracle = lo_pt.exp(oracle_prec).unwrap().to_exact_interval().unwrap();
        let exp_hi_oracle = hi_pt.exp(oracle_prec).unwrap().to_exact_interval().unwrap();
        prop_assert!(exp_iv.lo() <= exp_lo_oracle.hi());
        prop_assert!(exp_iv.hi() >= exp_hi_oracle.lo());
        let exp_prod = exp_b.mul(&b.neg().exp(prec).unwrap(), prec).unwrap();
        prop_assert!(ball_encloses_rational(&exp_prod, &Rational::from_int(Int::ONE)));

        // atan: monotone endpoint enclosure + odd symmetry atan(x) + atan(-x) encloses 0.
        let atan_b = b.atan(prec).unwrap();
        let atan_iv = atan_b.to_exact_interval().unwrap();
        let atan_lo_oracle = lo_pt.atan(oracle_prec).unwrap().to_exact_interval().unwrap();
        let atan_hi_oracle = hi_pt.atan(oracle_prec).unwrap().to_exact_interval().unwrap();
        prop_assert!(atan_iv.lo() <= atan_lo_oracle.hi());
        prop_assert!(atan_iv.hi() >= atan_hi_oracle.lo());
        let atan_sum = atan_b.add(&b.neg().atan(prec).unwrap(), prec).unwrap();
        prop_assert!(ball_encloses_rational(&atan_sum, &Rational::from_int(Int::ZERO)));

        // sin_cos: Pythagorean identity sin^2 + cos^2 encloses 1 & endpoint enclosure.
        let (sb, cb) = b.sin_cos(prec).unwrap();
        let pyth = sb.sqr(prec).unwrap().add(&cb.sqr(prec).unwrap(), prec).unwrap();
        prop_assert!(ball_encloses_rational(&pyth, &Rational::from_int(Int::ONE)));
        let (s_lo, c_lo) = lo_pt.sin_cos(oracle_prec).unwrap();
        let (s_hi, c_hi) = hi_pt.sin_cos(oracle_prec).unwrap();
        let sb_iv = sb.to_exact_interval().unwrap();
        let cb_iv = cb.to_exact_interval().unwrap();
        let s_lo_iv = s_lo.to_exact_interval().unwrap();
        let s_hi_iv = s_hi.to_exact_interval().unwrap();
        let c_lo_iv = c_lo.to_exact_interval().unwrap();
        let c_hi_iv = c_hi.to_exact_interval().unwrap();
        prop_assert!(sb_iv.lo() <= s_lo_iv.hi() && sb_iv.hi() >= s_lo_iv.lo());
        prop_assert!(sb_iv.lo() <= s_hi_iv.hi() && sb_iv.hi() >= s_hi_iv.lo());
        prop_assert!(cb_iv.lo() <= c_lo_iv.hi() && cb_iv.hi() >= c_lo_iv.lo());
        prop_assert!(cb_iv.lo() <= c_hi_iv.hi() && cb_iv.hi() >= c_hi_iv.lo());

        // ln: rejected iff iv.lo() <= 0; otherwise exp(ln(b)) encloses both exact endpoints of b.
        let strictly_pos = iv.lo().numer().is_positive();
        match b.ln(prec) {
            Err(KernelError::InvalidArgument(_)) => prop_assert!(!strictly_pos),
            Ok(ln_b) => {
                prop_assert!(strictly_pos);
                let rt = ln_b.exp(prec).unwrap();
                prop_assert!(ball_encloses_rational(&rt, iv.lo()));
                prop_assert!(ball_encloses_rational(&rt, iv.hi()));
            }
            Err(other) => prop_assert!(false, "unexpected error in Ball::ln: {other:?}"),
        }
    }
}

fn arb_large_ball() -> impl Strategy<Value = Ball> {
    (
        any::<bool>(),
        proptest::collection::vec(any::<u8>(), 24..=96),
        -300i64..=300i64,
        0u32..=(1u32 << 20),
        -300i64..=100i64,
    )
        .prop_map(|(neg, bytes, exp, rad_raw, rad_exp)| {
            let mid = Int::from_sign_magnitude_le(neg, &bytes);
            let rad = if rad_raw == 0 {
                Mag::ZERO
            } else {
                Mag::from_int_abs_ceil(&Int::from(u64::from(rad_raw)), rad_exp).expect("finite mag")
            };
            Ball { mid, exp, rad }
        })
}

proptest! {
    #![proptest_config(config(64))]

    #[test]
    fn ball_large_midpoint_rounding_encloses_rationals(
        b1 in arb_large_ball(),
        b2 in arb_large_ball(),
        prec in prop_oneof![Just(64u64), Just(256u64), Just(512u64), Just(1024u64)],
    ) {
        let iv1 = b1.to_exact_interval().unwrap();
        let iv2 = b2.to_exact_interval().unwrap();
        let r1 = b1.clone().round(prec).unwrap();
        let sum = b1.add(&b2, prec).unwrap();
        let prod = b1.mul(&b2, prec).unwrap();
        let sq = b1.sqr(prec).unwrap();

        prop_assert!(r1.rad.is_normalized());
        prop_assert!(sum.rad.is_normalized());
        prop_assert!(prod.rad.is_normalized());
        prop_assert!(sq.rad.is_normalized());

        for x in [iv1.lo(), iv1.hi()] {
            prop_assert!(ball_encloses_rational(&r1, x));
            prop_assert!(ball_encloses_rational(&sq, &x.mul(x).unwrap()));
            for y in [iv2.lo(), iv2.hi()] {
                prop_assert!(ball_encloses_rational(&sum, &x.add(y).unwrap()));
                prop_assert!(ball_encloses_rational(&prod, &x.mul(y).unwrap()));
            }
        }
    }
}

proptest! {
    #![proptest_config(config(256))]

    /// `Ball::to_bin_interval` gives the least interval at `bits` fractional bits (#441): its
    /// endpoints are the floor and the ceiling of the endpoints of the exact interval of the
    /// ball, scaled by `2^bits`, which `to_exact_interval` computes with rationals.
    #[test]
    fn ball_to_bin_interval_is_the_least_enclosure(b in arb_large_ball(), bits in 0u64..=400) {
        let iv = b.to_bin_interval(bits).unwrap();
        let exact = b.to_exact_interval().unwrap();
        let scale = Rational::from_int(Int::ONE.checked_shl(bits).unwrap());
        let lo = exact.lo().mul(&scale).unwrap();
        let hi = exact.hi().mul(&scale).unwrap();
        let below = Rational::from_int(iv.lo().clone());
        let above = Rational::from_int(iv.hi().clone());
        prop_assert!(below <= lo && lo < Rational::from_int(iv.lo().clone() + &Int::ONE));
        prop_assert!(hi <= above && Rational::from_int(iv.hi().clone() - &Int::ONE) < hi);
    }
}

/// Whether the exact interval of the ball `r` holds the interval `t`.
fn ball_holds(r: &Ball, t: &BinInterval) -> bool {
    let e = r.to_exact_interval().expect("exact interval");
    let den = Int::ONE.checked_shl(t.bits()).expect("scale");
    let lo = Rational::new(t.lo().clone(), den.clone()).expect("non-zero denominator");
    let hi = Rational::new(t.hi().clone(), den).expect("non-zero denominator");
    e.lo() <= &lo && &hi <= e.hi()
}

/// Whether the ball `r` is at most a few units wide at `bits` bits, relative to the magnitude of
/// its value (absolute below 1), as the tests of `elementary.rs` ask.
fn ball_is_tight(r: &Ball, bits: u64) -> bool {
    let iv = r.to_bin_interval(bits).expect("interval");
    let width = iv.hi() - iv.lo();
    let magnitude = core::cmp::max(core::cmp::max(iv.hi().abs(), iv.lo().abs()), Int::ONE);
    width.bit_length() <= magnitude.bit_length().saturating_sub(bits).max(1) + 3
}

proptest! {
    #![proptest_config(config(64))]

    /// The elementary functions of a point ball (#442): each result holds the enclosure of its
    /// `BinInterval` twin with 192 more bits, far narrower than the ball, and is a few units wide
    /// at the precision asked. Both come from the same kernels at different lengths; the oracle
    /// of `elementary.rs` and the parity with Python check the kernels themselves.
    #[test]
    fn ball_point_elementary_functions_hold_their_finer_interval_twins(
        mid in -(1i64 << 20)..(1i64 << 20),
        exp in -60i64..=-10,
        prec in prop_oneof![Just(32u64), Just(64u64), Just(200u64), Just(1000u64)],
    ) {
        let b = Ball { mid: Int::from(mid), exp, rad: Mag::ZERO };
        let x = BinInterval::new(Int::from(mid), Int::from(mid), -exp).unwrap();
        let fine = prec as i64 + 192;
        // exp of a negative argument is as small as 2^(1.443 x): its twin takes those bits too.
        let tiny = if mid < 0 { 3 * (mid.unsigned_abs() >> -exp) as i64 / 2 + 2 } else { 0 };
        let r = b.exp(prec).unwrap();
        prop_assert!(ball_holds(&r, &constants::exp_interval(&x, fine + tiny).unwrap()) && ball_is_tight(&r, prec));
        let r = b.atan(prec).unwrap();
        prop_assert!(ball_holds(&r, &transcendentals::atan_interval(&x, fine).unwrap()) && ball_is_tight(&r, prec));
        let (s, c) = b.sin_cos(prec).unwrap();
        let (ts, tc) = transcendentals::sin_cos_interval(&x, fine).unwrap();
        prop_assert!(ball_holds(&s, &ts) && ball_is_tight(&s, prec));
        prop_assert!(ball_holds(&c, &tc) && ball_is_tight(&c, prec));
        if mid > 0 {
            let r = b.ln(prec).unwrap();
            prop_assert!(ball_holds(&r, &transcendentals::ln_interval(&x, fine).unwrap()) && ball_is_tight(&r, prec));
        }
    }
}

/// A random program of balls (#443) and its twin on intervals: leaf 0 is 1 and leaf 1 is 1/2,
/// then `leaves` and `steps`, each a function of earlier values whose arguments stay in its
/// domain and bounded (`1 + a^2` under roots, logarithms and quotients, `atan` under `exp`).
fn ball_program_of(
    leaves: &[(i64, i64)],
    steps: &[(u8, usize, usize)],
) -> (Vec<ceexp_core::ball_program::Op>, Vec<Rational>) {
    use ceexp_core::ball_program::Op;
    let mut rationals = vec![rational(1, 1), rational(1, 2)];
    rationals.extend(leaves.iter().map(|&(n, d)| rational(n.into(), d.into())));
    let mut ops: Vec<Op> = (0..rationals.len()).map(Op::Leaf).collect();
    for &(kind, a, b) in steps {
        let n = ops.len();
        let (a, b) = (a % n, b % n);
        let mut push = |op: Op| {
            ops.push(op);
            ops.len() - 1
        };
        // 1 + a^2, built when a step needs it.
        let one_plus_square = |push: &mut dyn FnMut(Op) -> usize, x: usize| {
            let sq = push(Op::Mul(x, x));
            push(Op::Add(sq, 0))
        };
        match kind % 20 {
            0 => {
                push(Op::Add(a, b));
            }
            1 => {
                push(Op::Sub(a, b));
            }
            2 => {
                push(Op::Mul(a, b));
            }
            3 => {
                push(Op::Neg(a));
            }
            4 => {
                push(Op::Abs(a));
            }
            5 => {
                push(Op::Sin(a));
            }
            6 => {
                push(Op::Cos(a));
            }
            7 => {
                push(Op::Atan(a));
            }
            8 => {
                let t = push(Op::Atan(a));
                push(Op::Exp(t));
            }
            9 => {
                let s = one_plus_square(&mut push, a);
                push(Op::Sqrt(s));
            }
            10 => {
                let s = one_plus_square(&mut push, a);
                push(Op::Ln(s));
            }
            11 => {
                let s = one_plus_square(&mut push, b);
                push(Op::Div(a, s));
            }
            12 => {
                let s = one_plus_square(&mut push, a);
                push(Op::Root(s, 3 + (b as u64 % 4)));
            }
            13 => {
                let s = one_plus_square(&mut push, a);
                push(Op::PowInt(s, [-2, 2, 3, -1][b % 4]));
            }
            14 => {
                let t = push(Op::Atan(a));
                let h = push(Op::Mul(t, 1));
                push(Op::Tan(h));
            }
            // Points above the real axis, below it, and on its right.
            15 | 16 => {
                let s = one_plus_square(&mut push, b);
                let y = if kind % 20 == 15 { s } else { push(Op::Neg(s)) };
                push([Op::Atan2(y, a), Op::SqrtRe(a, y), Op::SqrtIm(a, y)][b % 3]);
            }
            17 | 18 => {
                let s = one_plus_square(&mut push, b);
                push([Op::Atan2(a, s), Op::SqrtRe(s, a), Op::SqrtIm(s, a)][a % 3]);
            }
            _ => {
                let s = one_plus_square(&mut push, a);
                let e = push(Op::Sin(b));
                push(Op::PowReal(s, e));
            }
        }
    }
    (ops, rationals)
}

/// How many bits the radius of `r` lies below 1: `-log2(rad)` rounded down, 0 for an exact ball
/// or a radius of 1 or more.
fn radius_bits(r: &Ball) -> i64 {
    if r.rad.mant == 0 {
        return 0;
    }
    (-(r.rad.exp + i64::from(u32::BITS - r.rad.mant.leading_zeros()))).max(0)
}

/// Both parts of the principal square root of `x + i y` on intervals: twice the first one is the root
/// of `2 (|z| + |x|)`, and the other one is `|y|` over that.
fn complex_root(
    x: &BinInterval,
    y: &BinInterval,
    bits: i64,
) -> Result<(BinInterval, BinInterval), ceexp_core::KernelError> {
    let twice = |v: &BinInterval| bi::iv_add(v, v, bits);
    let square = bi::iv_add(&bi::iv_mul(x, x, bits)?, &bi::iv_mul(y, y, bits)?, bits)?;
    let left = x.lo().is_negative();
    let along = if left { bi::iv_neg(x) } else { x.clone() };
    let sum = bi::iv_add(&bi::iv_sqrt(&square, bits)?, &along, bits)?;
    let double = bi::iv_sqrt(&twice(&sum)?, bits)?;
    let half = BinInterval::new(double.lo().clone(), double.hi().clone(), bits + 1)?;
    let first = bi::iv_rescale(&half, bits)?;
    if !left {
        return Ok((first, bi::iv_div(y, &double, bits)?));
    }
    let other = bi::iv_div(&bi::iv_abs(y), &double, bits)?;
    Ok((
        other,
        if y.lo().is_negative() {
            bi::iv_neg(&first)
        } else {
            first
        },
    ))
}

/// The values of `ops` on intervals at `bits`, operation by operation, as `BinInterval` has them.
fn interval_twins(
    ops: &[ceexp_core::ball_program::Op],
    leaves: &[Rational],
    bits: i64,
) -> Result<Vec<BinInterval>, ceexp_core::KernelError> {
    use ceexp_core::ball_program::Op;
    let mut v: Vec<BinInterval> = Vec::with_capacity(ops.len());
    for &op in ops {
        let x = |i: usize| v[i].clone();
        let r = match op {
            Op::Leaf(j) => bi::iv_from_rational(leaves[j].numer(), leaves[j].denom(), bits)?,
            Op::Known(_) => unreachable!("these programs know no value from before"),
            Op::Pi => constants::pi_interval(bits)?,
            Op::E => constants::e_interval(bits)?,
            Op::Ln2 => constants::ln2_interval(bits)?,
            Op::Neg(a) => bi::iv_neg(&x(a)),
            Op::Abs(a) => bi::iv_abs(&x(a)),
            Op::Add(a, b) => bi::iv_add(&x(a), &x(b), bits)?,
            Op::Sub(a, b) => bi::iv_sub(&x(a), &x(b), bits)?,
            Op::Mul(a, b) => bi::iv_mul(&x(a), &x(b), bits)?,
            Op::Div(a, b) => bi::iv_div(&x(a), &x(b), bits)?,
            Op::PowInt(a, n) => bi::iv_pow_int(&x(a), n, bits)?,
            Op::Sqrt(a) => bi::iv_sqrt(&x(a), bits)?,
            Op::Root(a, n) => bi::iv_nth_root(&x(a), n as i64, bits)?,
            Op::Exp(a) => constants::exp_interval(&x(a), bits)?,
            Op::Ln(a) => transcendentals::ln_interval(&x(a), bits)?,
            Op::Sin(a) => transcendentals::sin_cos_interval(&x(a), bits)?.0,
            Op::Cos(a) => transcendentals::sin_cos_interval(&x(a), bits)?.1,
            Op::Tan(a) => {
                let (s, c) = transcendentals::sin_cos_interval(&x(a), bits)?;
                bi::iv_div(&s, &c, bits)?
            }
            Op::Atan(a) => transcendentals::atan_interval(&x(a), bits)?,
            Op::PowReal(a, b) => transcendentals::pow_real_interval(&x(a), &x(b), bits)?,
            Op::Atan2(a, b) => transcendentals::atan2_interval(&x(a), &x(b), bits)?,
            Op::SqrtRe(a, b) => complex_root(&x(a), &x(b), bits)?.0,
            Op::SqrtIm(a, b) => complex_root(&x(a), &x(b), bits)?.1,
        };
        v.push(r);
    }
    Ok(v)
}

/// The program on which `ball_programs_hold_their_finer_interval_twins` failed at 16 bits (#451):
/// `1 / (1 + atan(((-4)^2 + 1)^4)^2)`, 0.28840356773... At 16 bits 83521 = 17^4 rounds to
/// [83518, 83522], whose arctangent is 6e-10 wide; with the radius of its argument added as it
/// was, the ball of the arctangent was 4 wide, its square held negative values, and the quotient
/// by `1 + x x` met zero. With the radius scaled by the derivative it holds its twin.
#[test]
fn ball_program_of_a_large_arctangent_holds_its_twin() {
    use ceexp_core::ball_program::{Op, Program};
    let leaves = vec![rational(1, 1), rational(-4, 1)];
    let ops = vec![
        Op::Leaf(0),
        Op::Leaf(1),
        Op::Mul(1, 1),    // 16
        Op::Add(2, 0),    // 17
        Op::PowInt(3, 2), // 289
        Op::Mul(4, 4),    // 83521
        Op::Atan(5),
        Op::Mul(6, 6),
        Op::Add(7, 0),
        Op::Div(0, 8),
    ];
    let program = Program::new(ops.clone(), leaves.clone(), vec![]).unwrap();
    for prec in [16u64, 17, 64, 256] {
        let ball = program.eval(prec, &[]).unwrap().unwrap().remove(0).ball;
        let twins = interval_twins(&ops, &leaves, prec as i64 + 192).unwrap();
        assert!(
            ball_holds(&ball, &twins[9]),
            "{prec}: {ball:?} misses its twin"
        );
    }
}

proptest! {
    #![proptest_config(config(64))]

    /// Every value of a program of balls (#443) holds the exact interval of its twin on intervals
    /// at 192 more bits, an independent enclosure far narrower than the balls, so the balls
    /// enclose the exact values, through every operation, shared values and dropped ones. The
    /// digits that the last value certifies are those of both ends of its twin.
    #[test]
    fn ball_programs_hold_their_finer_interval_twins(
        leaves in prop::collection::vec((-8i64..=8, 1i64..=7), 0..=3),
        steps in prop::collection::vec((any::<u8>(), any::<usize>(), any::<usize>()), 1..=8),
        prec in prop_oneof![Just(16u64), Just(64u64), Just(256u64), Just(1000u64)],
    ) {
        let (ops, rationals) = ball_program_of(&leaves, &steps);
        let program = ceexp_core::ball_program::Program::new(ops.clone(), rationals.clone(), vec![]).unwrap();
        let last = ops.len() - 1;
        let every: Vec<usize> = (0..last).collect();
        // At a low precision the ball of a large value, or of its sine, may be so wide that the next
        // operation is not defined in all of it: the program gives no value, until it has more bits.
        let (prec, values) = (0..14)
            .map(|doublings| prec << doublings)
            .find_map(|prec| Some((prec, program.eval(prec, &every).ok()??)))
            .expect("a precision that leaves every argument in its domain");
        prop_assert_eq!(values.len(), ops.len());
        // The twins, at 2^-(prec + 192) a unit, are narrower than the balls unless both are exact;
        // a ball far tighter than its precision (a value that only exact steps reach, such as
        // sqrt(1) sqrt(1) + 1, whose radius is the rounding of exact midpoints) takes a twin
        // 192 bits finer than its radius.
        let finest = values.iter().map(|value| radius_bits(&value.ball)).max().unwrap();
        let twins = interval_twins(&ops, &rationals, (prec as i64).max(finest) + 192).unwrap();
        for (i, (value, twin)) in values.iter().zip(&twins).enumerate() {
            let ball = &value.ball;
            prop_assert!(ball_holds(ball, twin), "{ops:?} at {prec}, {i}: {ball:?} misses {twin:?}");
        }
        let alone = program.eval(prec, &[]).unwrap().unwrap();
        prop_assert_eq!(&alone[0].ball, &values[last].ball);
        let places = prec as i64 * 3 / 10 - 2;
        for name in ["truncate", "floor", "ceil", "nearest"] {
            let mode = bi::Rounding::from_name(name).unwrap();
            let digits = values[last].digits(prec, 2 * prec + 200, places, mode).unwrap();
            if let ceexp_core::ball_program::Digits::Certified(text) = digits {
                let (lo, hi, same) = bi::iv_to_decimal_rounded(&twins[last], places, mode).unwrap();
                prop_assert!(same && text == lo && lo == hi, "{ops:?} at {prec}, {name}: {text}, {lo}, {hi}");
            }
        }
    }
}
