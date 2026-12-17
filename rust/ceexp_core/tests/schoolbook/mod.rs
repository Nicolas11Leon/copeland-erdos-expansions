//! Schoolbook arithmetic on signed integers: the oracle of the integer engine in
//! `tests/properties.rs` since #303 made the engine the body of `Int` and removed
//! `dashu-int`.
//!
//! A [`Number`] is a sign and little-endian `u64` limbs, and each operation is the textbook
//! one, quadratic or worse: one `u128` product or sum per pair of limbs, shifts limb by
//! limb, Stein's binary gcd, Horner's rule over chunks of 19 decimal digits, and digits by
//! repeated division by the largest power of the radix below `2^32`. It shares no code with
//! the engine, and it aims at being evidently right, not fast: the tests give it operands of
//! a few hundred limbs at most.

use std::cmp::Ordering;
use std::fmt;
use std::ops::{Add, Neg, Sub};

use ceexp_core::KernelError;
use ceexp_core::bigint::MAX_BITS;

/// A signed integer: `-magnitude` when `negative`, else `magnitude`. The magnitude has no
/// trailing zero limb, so that zero has no limb, and zero is never negative.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct Number {
    negative: bool,
    magnitude: Vec<u64>,
}

/// `limbs` without its trailing zero limbs.
fn trimmed(mut limbs: Vec<u64>) -> Vec<u64> {
    while limbs.last() == Some(&0) {
        limbs.pop();
    }
    limbs
}

/// The order of two magnitudes without trailing zero limbs.
fn cmp_magnitudes(a: &[u64], b: &[u64]) -> Ordering {
    a.len()
        .cmp(&b.len())
        .then_with(|| a.iter().rev().cmp(b.iter().rev()))
}

/// `a + b`.
fn add_magnitudes(a: &[u64], b: &[u64]) -> Vec<u64> {
    let (long, short) = if a.len() >= b.len() { (a, b) } else { (b, a) };
    let mut sum = Vec::with_capacity(long.len() + 1);
    let mut carry = 0u128;
    for (i, &x) in long.iter().enumerate() {
        let t = u128::from(x) + u128::from(short.get(i).copied().unwrap_or(0)) + carry;
        sum.push(t as u64);
        carry = t >> 64;
    }
    sum.push(carry as u64);
    trimmed(sum)
}

/// `a - b`, for `a >= b`.
fn sub_magnitudes(a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut difference = Vec::with_capacity(a.len());
    let mut borrow = 0u128;
    for (i, &x) in a.iter().enumerate() {
        // 2^64 + x - y - borrow lies in [0, 2^65): its bit 64 is clear exactly when the
        // limb borrows.
        let t = (1u128 << 64) + u128::from(x) - u128::from(b.get(i).copied().unwrap_or(0)) - borrow;
        difference.push(t as u64);
        borrow = 1 - (t >> 64);
    }
    assert!(borrow == 0 && b.len() <= a.len(), "a - b with b > a");
    trimmed(difference)
}

/// `a b`, one row of products per limb of `a`.
fn mul_magnitudes(a: &[u64], b: &[u64]) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut product = vec![0u64; a.len() + b.len()];
    for (i, &x) in a.iter().enumerate() {
        let mut carry = 0u128;
        for (j, &y) in b.iter().enumerate() {
            // At most (2^64 - 1)^2 + 2 (2^64 - 1) = 2^128 - 1.
            let t = u128::from(x) * u128::from(y) + u128::from(product[i + j]) + carry;
            product[i + j] = t as u64;
            carry = t >> 64;
        }
        product[i + b.len()] = carry as u64;
    }
    trimmed(product)
}

/// `a 2^k`.
fn shl_magnitude(a: &[u64], k: u64) -> Vec<u64> {
    if a.is_empty() {
        return Vec::new();
    }
    let (words, bits) = (k / 64, (k % 64) as u32);
    let mut shifted = vec![0u64; usize::try_from(words).expect("a shift that fits in memory")];
    if bits == 0 {
        shifted.extend_from_slice(a);
    } else {
        let mut carry = 0;
        for &x in a {
            shifted.push(x << bits | carry);
            carry = x >> (64 - bits);
        }
        shifted.push(carry);
    }
    trimmed(shifted)
}

/// `(floor(a / 2^k), whether a bit that was set fell off)`.
fn shr_magnitude(a: &[u64], k: u64) -> (Vec<u64>, bool) {
    let words = usize::try_from(k / 64).unwrap_or(usize::MAX);
    if words >= a.len() {
        return (Vec::new(), !a.is_empty());
    }
    let bits = (k % 64) as u32;
    let mut inexact = a[..words].iter().any(|&x| x != 0);
    let rest = &a[words..];
    let mut shifted = Vec::with_capacity(rest.len());
    if bits == 0 {
        shifted.extend_from_slice(rest);
    } else {
        inexact |= rest[0] & ((1 << bits) - 1) != 0;
        for (i, &x) in rest.iter().enumerate() {
            let high = rest.get(i + 1).map_or(0, |&y| y << (64 - bits));
            shifted.push(x >> bits | high);
        }
    }
    (trimmed(shifted), inexact)
}

/// The number of bits of `a`.
fn bit_length(a: &[u64]) -> u64 {
    a.last().map_or(0, |&top| {
        64 * (a.len() as u64 - 1) + 64 - u64::from(top.leading_zeros())
    })
}

/// The number of trailing zero bits of `a > 0`.
fn trailing_zeros(a: &[u64]) -> u64 {
    let i = a.iter().position(|&x| x != 0).expect("a nonzero magnitude");
    64 * i as u64 + u64::from(a[i].trailing_zeros())
}

/// `gcd(a, b)` by Stein's binary algorithm: the common factors 2 aside, the larger of two
/// odd numbers gives way to their difference without its factors 2.
fn gcd_magnitudes(a: &[u64], b: &[u64]) -> Vec<u64> {
    if a.is_empty() {
        return b.to_vec();
    }
    if b.is_empty() {
        return a.to_vec();
    }
    let (za, zb) = (trailing_zeros(a), trailing_zeros(b));
    let (mut u, mut v) = (shr_magnitude(a, za).0, shr_magnitude(b, zb).0);
    loop {
        match cmp_magnitudes(&u, &v) {
            Ordering::Equal => break,
            Ordering::Less => std::mem::swap(&mut u, &mut v),
            Ordering::Greater => {}
        }
        let difference = sub_magnitudes(&u, &v);
        u = shr_magnitude(&difference, trailing_zeros(&difference)).0;
    }
    shl_magnitude(&u, za.min(zb))
}

/// `(floor(a / d), a mod d)`, for `0 < d < 2^32`: each limb is divided as two halves of
/// 32 bits, whose partial dividends stay below `d 2^32 <= 2^64`.
fn divrem_small(a: &[u64], d: u64) -> (Vec<u64>, u64) {
    assert!(d > 0 && d < 1 << 32);
    let mut quotient = vec![0u64; a.len()];
    let mut remainder = 0u64;
    for (i, &x) in a.iter().enumerate().rev() {
        let high = remainder << 32 | x >> 32;
        let low = (high % d) << 32 | (x & 0xffff_ffff);
        quotient[i] = ((high / d) << 32) | (low / d);
        remainder = low % d;
    }
    (trimmed(quotient), remainder)
}

/// `a m + c`.
fn mul_add_small(a: &[u64], m: u64, c: u64) -> Vec<u64> {
    let mut result = Vec::with_capacity(a.len() + 1);
    let mut carry = u128::from(c);
    for &x in a {
        let t = u128::from(x) * u128::from(m) + carry;
        result.push(t as u64);
        carry = t >> 64;
    }
    result.push(carry as u64);
    trimmed(result)
}

impl Number {
    /// The integer `0`.
    pub const ZERO: Number = Number {
        negative: false,
        magnitude: Vec::new(),
    };

    /// `-magnitude` when `negative`, else `magnitude`; trailing zero limbs are allowed.
    fn new(negative: bool, magnitude: Vec<u64>) -> Number {
        let magnitude = trimmed(magnitude);
        Number {
            negative: negative && !magnitude.is_empty(),
            magnitude,
        }
    }

    /// The nonnegative integer of little-endian limbs `limbs`.
    pub fn from_limbs_le(limbs: &[u64]) -> Number {
        Number::new(false, limbs.to_vec())
    }

    /// The integer of sign `negative` and little-endian bytes `bytes`.
    pub fn from_sign_magnitude_le(negative: bool, bytes: &[u8]) -> Number {
        let limbs = bytes
            .chunks(8)
            .map(|chunk| {
                let mut word = [0; 8];
                word[..chunk.len()].copy_from_slice(chunk);
                u64::from_le_bytes(word)
            })
            .collect();
        Number::new(negative, limbs)
    }

    /// `(self < 0, little-endian bytes of |self|)`, with no trailing zero byte.
    pub fn to_sign_magnitude_le(&self) -> (bool, Vec<u8>) {
        let mut bytes: Vec<u8> = self
            .magnitude
            .iter()
            .flat_map(|limb| limb.to_le_bytes())
            .collect();
        while bytes.last() == Some(&0) {
            bytes.pop();
        }
        (self.negative, bytes)
    }

    /// `2^k`.
    pub fn pow2(k: u64) -> Number {
        Number::new(false, shl_magnitude(&[1], k))
    }

    pub fn is_zero(&self) -> bool {
        self.magnitude.is_empty()
    }

    pub fn is_negative(&self) -> bool {
        self.negative
    }

    pub fn is_positive(&self) -> bool {
        !self.negative && !self.magnitude.is_empty()
    }

    /// `|self|`.
    pub fn abs(&self) -> Number {
        Number::new(false, self.magnitude.clone())
    }

    /// The number of bits of `|self|`.
    pub fn bit_length(&self) -> u64 {
        bit_length(&self.magnitude)
    }

    /// The number of trailing zero bits; `None` for zero.
    pub fn trailing_zeros(&self) -> Option<u64> {
        (!self.is_zero()).then(|| trailing_zeros(&self.magnitude))
    }

    pub fn is_odd(&self) -> bool {
        self.magnitude.first().is_some_and(|x| x & 1 == 1)
    }

    /// Bit `i` of `self` in two's complement, as Python's `(self >> i) & 1 == 1`: for
    /// `self = -m`, the complement of bit `i` of `m - 1`.
    pub fn test_bit(&self, i: u64) -> bool {
        let bit = |limbs: &[u64]| {
            usize::try_from(i / 64)
                .ok()
                .and_then(|w| limbs.get(w))
                .is_some_and(|x| x >> (i % 64) & 1 == 1)
        };
        if self.negative {
            !bit(&sub_magnitudes(&self.magnitude, &[1]))
        } else {
            bit(&self.magnitude)
        }
    }

    /// `self` as a `u64`, when it is one.
    pub fn to_u64(&self) -> Option<u64> {
        match (self.negative, self.magnitude.as_slice()) {
            (false, []) => Some(0),
            (false, [x]) => Some(*x),
            _ => None,
        }
    }

    /// `self` as an `i64`, when it is one.
    pub fn to_i64(&self) -> Option<i64> {
        let m = match self.magnitude.as_slice() {
            [] => 0,
            [x] => *x,
            _ => return None,
        };
        if self.negative {
            // -2^63 is i64::MIN, whose two's complement is 2^63 itself.
            (m <= 1 << 63).then(|| 0i64.wrapping_sub(m as i64))
        } else {
            i64::try_from(m).ok()
        }
    }

    /// `floor(self / 2^k)`.
    pub fn shr_floor(&self, k: u64) -> Number {
        let (q, inexact) = shr_magnitude(&self.magnitude, k);
        if self.negative && inexact {
            Number::new(true, add_magnitudes(&q, &[1]))
        } else {
            Number::new(self.negative, q)
        }
    }

    /// `ceil(self / 2^k)`.
    pub fn shr_ceil(&self, k: u64) -> Number {
        let (q, inexact) = shr_magnitude(&self.magnitude, k);
        if !self.negative && inexact {
            Number::new(false, add_magnitudes(&q, &[1]))
        } else {
            Number::new(self.negative, q)
        }
    }

    /// `self 2^k`, refused as `Int::checked_shl` refuses it: when the result could have
    /// more than [`MAX_BITS`] bits.
    pub fn checked_shl(&self, k: u64) -> Result<Number, KernelError> {
        if self.is_zero() || k == 0 {
            return Ok(self.clone());
        }
        if self
            .bit_length()
            .checked_add(k)
            .is_none_or(|bits| bits > MAX_BITS)
        {
            return Err(KernelError::TooLarge);
        }
        Ok(Number::new(
            self.negative,
            shl_magnitude(&self.magnitude, k),
        ))
    }

    /// `self other`, refused as `Int::checked_mul` refuses it.
    pub fn checked_mul(&self, other: &Number) -> Result<Number, KernelError> {
        if self.is_zero() || other.is_zero() {
            return Ok(Number::ZERO);
        }
        if self.bit_length() + other.bit_length() > MAX_BITS {
            return Err(KernelError::TooLarge);
        }
        let product = mul_magnitudes(&self.magnitude, &other.magnitude);
        Ok(Number::new(self.negative != other.negative, product))
    }

    /// `self^exp`, refused as `Int::checked_pow` refuses it: by squares and products from
    /// the top bit of `exp`.
    pub fn checked_pow(&self, exp: u64) -> Result<Number, KernelError> {
        if exp == 0 {
            return Ok(Number::from(1));
        }
        let bits = self.bit_length();
        if bits <= 1 {
            // 0, 1 and -1.
            if self.negative && exp % 2 == 0 {
                return Ok(Number::from(1));
            }
            return Ok(self.clone());
        }
        if bits.checked_mul(exp).is_none_or(|b| b > MAX_BITS) {
            return Err(KernelError::TooLarge);
        }
        let mut power = vec![1];
        for i in (0..64 - exp.leading_zeros()).rev() {
            power = mul_magnitudes(&power, &power);
            if exp >> i & 1 == 1 {
                power = mul_magnitudes(&power, &self.magnitude);
            }
        }
        Ok(Number::new(self.negative && exp % 2 == 1, power))
    }

    /// The nonnegative gcd, `gcd(0, 0) = 0`.
    pub fn gcd(&self, other: &Number) -> Number {
        Number::new(false, gcd_magnitudes(&self.magnitude, &other.magnitude))
    }

    /// The digits in `radix`, letters in upper case, after a `-` for a negative number;
    /// `None` unless `2 <= radix <= 36`.
    pub fn to_radix_upper(&self, radix: u8) -> Option<String> {
        if !(2..=36).contains(&radix) {
            return None;
        }
        let radix = u64::from(radix);
        // The largest power `radix^k` below 2^32: each division by it gives `k` digits.
        let (mut chunk, mut k) = (radix, 1);
        while chunk * radix < 1 << 32 {
            chunk *= radix;
            k += 1;
        }
        let mut digits = Vec::new();
        let mut rest = self.magnitude.clone();
        while !rest.is_empty() {
            let (q, mut r) = divrem_small(&rest, chunk);
            for _ in 0..k {
                digits.push(r % radix);
                r /= radix;
            }
            rest = q;
        }
        // The last division may give zeros above the top digit.
        while digits.last() == Some(&0) {
            digits.pop();
        }
        if digits.is_empty() {
            digits.push(0);
        }
        let mut text = String::with_capacity(digits.len() + 1);
        if self.negative {
            text.push('-');
        }
        text.extend(digits.iter().rev().map(|&d| {
            char::from_digit(d as u32, 36)
                .expect("a digit below the radix")
                .to_ascii_uppercase()
        }));
        Some(text)
    }

    /// The decimal digits, after a `-` for a negative number.
    pub fn to_decimal(&self) -> String {
        self.to_radix_upper(10).expect("radix 10")
    }

    /// The value of a non-empty text of ASCII decimal digits, by Horner's rule over chunks
    /// of at most 19 digits; `None` for any other text.
    pub fn from_decimal_digits(text: &str) -> Option<Number> {
        if text.is_empty() || !text.bytes().all(|b| b.is_ascii_digit()) {
            return None;
        }
        let mut magnitude = Vec::new();
        for chunk in text.as_bytes().chunks(19) {
            let value = chunk
                .iter()
                .fold(0u64, |v, &b| v * 10 + u64::from(b - b'0'));
            magnitude = mul_add_small(&magnitude, 10u64.pow(chunk.len() as u32), value);
        }
        Some(Number::new(false, magnitude))
    }
}

impl From<i128> for Number {
    fn from(v: i128) -> Number {
        let m = v.unsigned_abs();
        Number::new(v < 0, vec![m as u64, (m >> 64) as u64])
    }
}

macro_rules! from_primitive {
    ($($t:ty),*) => {$(
        impl From<$t> for Number {
            fn from(v: $t) -> Number {
                Number::from(i128::from(v))
            }
        }
    )*};
}
from_primitive!(i32, i64, u32, u64);

/// `(-1)^a_negative a + (-1)^b_negative b`.
fn signed_sum(a_negative: bool, a: &[u64], b_negative: bool, b: &[u64]) -> Number {
    if a_negative == b_negative {
        return Number::new(a_negative, add_magnitudes(a, b));
    }
    match cmp_magnitudes(a, b) {
        Ordering::Less => Number::new(b_negative, sub_magnitudes(b, a)),
        _ => Number::new(a_negative, sub_magnitudes(a, b)),
    }
}

impl Add<&Number> for &Number {
    type Output = Number;
    fn add(self, rhs: &Number) -> Number {
        signed_sum(self.negative, &self.magnitude, rhs.negative, &rhs.magnitude)
    }
}

impl Sub<&Number> for &Number {
    type Output = Number;
    fn sub(self, rhs: &Number) -> Number {
        signed_sum(
            self.negative,
            &self.magnitude,
            !rhs.negative,
            &rhs.magnitude,
        )
    }
}

impl Neg for &Number {
    type Output = Number;
    fn neg(self) -> Number {
        Number::new(!self.negative, self.magnitude.clone())
    }
}

impl Neg for Number {
    type Output = Number;
    fn neg(self) -> Number {
        Number::new(!self.negative, self.magnitude)
    }
}

impl Ord for Number {
    fn cmp(&self, other: &Number) -> Ordering {
        match (self.negative, other.negative) {
            (false, true) => Ordering::Greater,
            (true, false) => Ordering::Less,
            (false, false) => cmp_magnitudes(&self.magnitude, &other.magnitude),
            (true, true) => cmp_magnitudes(&other.magnitude, &self.magnitude),
        }
    }
}

impl PartialOrd for Number {
    fn partial_cmp(&self, other: &Number) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl fmt::Display for Number {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.to_decimal())
    }
}

#[cfg(test)]
mod tests {
    use super::Number;

    /// The oracle against machine arithmetic, where `i128` and `u128` reach.
    #[test]
    fn schoolbook_matches_machine_integers() {
        let values: Vec<i128> = [
            0,
            1,
            2,
            3,
            7,
            10,
            255,
            256,
            u32::MAX as i128,
            1 << 32,
            i64::MAX as i128,
            1 << 63,
            u64::MAX as i128,
            1 << 64,
            (1 << 64) + 1,
            0x1234_5678_9abc_def0_1234_5678,
            i128::MAX >> 1,
        ]
        .iter()
        .flat_map(|&v| [v, -v])
        .collect();
        for &a in &values {
            let x = Number::from(a);
            assert_eq!(x.to_decimal(), a.to_string());
            assert_eq!(x.to_radix_upper(16), Some(format_radix(a, 16)));
            assert_eq!(x.to_radix_upper(36), Some(format_radix(a, 36)));
            assert_eq!(x.to_i64(), i64::try_from(a).ok());
            assert_eq!(x.to_u64(), u64::try_from(a).ok());
            assert_eq!(
                x.bit_length(),
                u64::from(128 - a.unsigned_abs().leading_zeros())
            );
            for k in [0, 1, 5, 63, 64, 65, 100, 127] {
                assert_eq!(x.shr_floor(k), Number::from(a >> k), "{a} >> {k}");
                assert_eq!(x.shr_ceil(k), Number::from(-((-a) >> k)), "ceil {a} >> {k}");
                assert_eq!(x.test_bit(k), (a >> k) & 1 == 1, "bit {k} of {a}");
            }
            let digits = a.unsigned_abs().to_string();
            assert_eq!(
                Number::from_decimal_digits(&digits),
                Some(Number::from(a).abs())
            );
            for &b in &values {
                let y = Number::from(b);
                if let Some(sum) = a.checked_add(b) {
                    assert_eq!(&x + &y, Number::from(sum), "{a} + {b}");
                }
                if let Some(difference) = a.checked_sub(b) {
                    assert_eq!(&x - &y, Number::from(difference), "{a} - {b}");
                }
                if let Some(product) = a.checked_mul(b) {
                    assert_eq!(x.checked_mul(&y), Ok(Number::from(product)), "{a} * {b}");
                }
                assert_eq!(x.cmp(&y), a.cmp(&b));
                let (mut m, mut n) = (a.unsigned_abs(), b.unsigned_abs());
                while n != 0 {
                    (m, n) = (n, m % n);
                }
                assert_eq!(x.gcd(&y), Number::from(i128::try_from(m).unwrap()));
            }
        }
        assert_eq!(
            Number::from(3).checked_pow(80),
            Ok(Number::from(3i128.pow(80)))
        );
        assert_eq!(
            Number::from(-7).checked_pow(45),
            Ok(Number::from((-7i128).pow(45)))
        );
        assert_eq!(Number::from_decimal_digits(""), None);
        assert_eq!(Number::from_decimal_digits("12a"), None);
    }

    /// `v` in `radix`, letters in upper case, by machine division.
    fn format_radix(v: i128, radix: u32) -> String {
        let mut m = v.unsigned_abs();
        let mut digits = Vec::new();
        loop {
            digits.push(char::from_digit((m % u128::from(radix)) as u32, radix).unwrap());
            m /= u128::from(radix);
            if m == 0 {
                break;
            }
        }
        let sign = if v < 0 { "-" } else { "" };
        sign.to_string() + &digits.iter().rev().collect::<String>().to_ascii_uppercase()
    }
}
