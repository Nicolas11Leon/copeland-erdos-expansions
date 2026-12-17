//! `Int` of `ceexp_core` 3.0.1, on `dashu-int`, as `rust/ceexp_core/src/bigint.rs` had it
//! up to A3.3 (#302): the baseline of the gate of ADR-0011. Only the module documentation,
//! the module declarations and the imports differ; `MAX_BITS` and `KernelError` are those
//! of `ceexp_core`. It is the library target `int301` of this package, so that the timing
//! loop calls it across a crate boundary, as it called it inside `ceexp_core`.

#![allow(dead_code)]

use core::cmp::Ordering;
use core::fmt;
use core::ops::{Add, Neg, Sub};

use dashu_int::fast_div::ConstDivisor;
use dashu_int::ops::{BitTest, DivRem, Gcd, SquareRoot, UnsignedAbs};
use dashu_int::{IBig, Sign, UBig};

use ceexp_core::KernelError;
use ceexp_core::bigint::MAX_BITS;

fn within_limit(bits: Option<u64>) -> Result<(), KernelError> {
    match bits {
        Some(b) if b <= MAX_BITS => Ok(()),
        _ => Err(KernelError::TooLarge),
    }
}

/// An arbitrary-precision signed integer.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Int(IBig);

impl Int {
    /// The integer `0`.
    pub const ZERO: Int = Int(IBig::ZERO);
    /// The integer `1`.
    pub const ONE: Int = Int(IBig::ONE);

    /// Whether `self == 0`.
    pub fn is_zero(&self) -> bool {
        self.0.is_zero()
    }

    /// Whether `self < 0`.
    pub fn is_negative(&self) -> bool {
        self.0 < IBig::ZERO
    }

    /// Whether `self > 0`.
    pub fn is_positive(&self) -> bool {
        self.0 > IBig::ZERO
    }

    /// `|self|`.
    pub fn abs(&self) -> Int {
        Int(IBig::from((&self.0).unsigned_abs()))
    }

    /// Number of bits of `|self|`, as Python's `int.bit_length()` (`0` for zero).
    pub fn bit_length(&self) -> u64 {
        self.0.bit_len() as u64
    }

    /// `self << k`, refused when the result could exceed [`MAX_BITS`].
    pub fn checked_shl(&self, k: u64) -> Result<Int, KernelError> {
        if self.is_zero() || k == 0 {
            return Ok(self.clone());
        }
        within_limit(self.bit_length().checked_add(k))?;
        let k = usize::try_from(k).map_err(|_| KernelError::TooLarge)?;
        Ok(Int(&self.0 << k))
    }

    /// `self * other`, refused when the result could exceed [`MAX_BITS`].
    pub fn checked_mul(&self, other: &Int) -> Result<Int, KernelError> {
        if self.is_zero() || other.is_zero() {
            return Ok(Int::ZERO);
        }
        within_limit(self.bit_length().checked_add(other.bit_length()))?;
        Ok(Int(&self.0 * &other.0))
    }

    /// `self ** exp`, refused when the result could exceed [`MAX_BITS`].
    pub fn checked_pow(&self, exp: u64) -> Result<Int, KernelError> {
        if exp == 0 {
            return Ok(Int::ONE);
        }
        let bits = self.bit_length();
        if bits <= 1 {
            // 0, 1 and -1 for any exponent.
            if self.is_negative() && exp % 2 == 0 {
                return Ok(Int::ONE);
            }
            return Ok(self.clone());
        }
        // |self| < 2^bits, so the power has at most bits * exp bits.
        within_limit(bits.checked_mul(exp))?;
        let exp = usize::try_from(exp).map_err(|_| KernelError::TooLarge)?;
        Ok(Int(self.0.pow(exp)))
    }

    /// Compares `a * b` with `c * d`.
    ///
    /// The two products are formed without the size check. They are transient, and
    /// each is no larger than its two factors together.
    pub fn cmp_products(a: &Int, b: &Int, c: &Int, d: &Int) -> Ordering {
        (&a.0 * &b.0).cmp(&(&c.0 * &d.0))
    }

    /// `floor(self / d)`, as Python's `self // d`. `None` when `d == 0`.
    pub fn div_floor(&self, d: &Int) -> Option<Int> {
        self.div_floor_ceil(d).map(|(floor, _)| floor)
    }

    /// `ceil(self / d)`, as Python's `-((-self) // d)`. `None` when `d == 0`.
    pub fn div_ceil(&self, d: &Int) -> Option<Int> {
        self.div_floor_ceil(d).map(|(_, ceil)| ceil)
    }

    /// `(floor(self / d), ceil(self / d))` from a single division. `None` when `d == 0`.
    pub fn div_floor_ceil(&self, d: &Int) -> Option<(Int, Int)> {
        if d.is_zero() {
            return None;
        }
        // div_rem truncates toward zero and gives the remainder the sign of `self`.
        let (q, r) = (&self.0).div_rem(&d.0);
        if r.is_zero() {
            return Some((Int(q.clone()), Int(q)));
        }
        if (r < IBig::ZERO) != (d.0 < IBig::ZERO) {
            // The exact quotient is negative: truncation rounded it up.
            Some((Int(&q - IBig::ONE), Int(q)))
        } else {
            Some((Int(q.clone()), Int(q + IBig::ONE)))
        }
    }

    /// `(self // d, self % d)`, as Python's `divmod(self, d)`: the remainder has the
    /// sign of `d`. `None` when `d == 0`.
    pub fn divmod_floor(&self, d: &Int) -> Option<(Int, Int)> {
        if d.is_zero() {
            return None;
        }
        let (q, r) = (&self.0).div_rem(&d.0);
        if !r.is_zero() && ((r < IBig::ZERO) != (d.0 < IBig::ZERO)) {
            Some((Int(q - IBig::ONE), Int(r + &d.0)))
        } else {
            Some((Int(q), Int(r)))
        }
    }

    /// `self / d` when `d` divides `self`. `None` when `d == 0`.
    pub fn div_exact(&self, d: &Int) -> Option<Int> {
        if d.is_zero() {
            return None;
        }
        let (q, r) = (&self.0).div_rem(&d.0);
        debug_assert!(r.is_zero(), "div_exact on a non-multiple");
        Some(Int(q))
    }

    /// `floor(self / 2**k)`, as Python's `self >> k`.
    pub fn shr_floor(&self, k: u64) -> Int {
        let bits = self.bit_length();
        if k >= bits {
            // |self| < 2^k: the quotient lies in (-1, 1).
            return if self.is_negative() {
                Int(-IBig::ONE)
            } else {
                Int::ZERO
            };
        }
        // k < bits, and bits came from a usize, so the cast is exact.
        Int(&self.0 >> k as usize)
    }

    /// `ceil(self / 2**k)`, as Python's `-((-self) >> k)`.
    pub fn shr_ceil(&self, k: u64) -> Int {
        -(-self).shr_floor(k)
    }

    /// Whether `self` is odd, as Python's `self & 1 == 1` (parity does not depend on
    /// the sign).
    pub fn is_odd(&self) -> bool {
        self.0.bit(0)
    }

    /// Bit `i` of `self >= 0`, as Python's `(self >> i) & 1 == 1`.
    pub fn test_bit(&self, i: u64) -> bool {
        usize::try_from(i).is_ok_and(|i| self.0.bit(i))
    }

    /// The number of trailing zero bits of `self`; `None` when `self == 0`.
    pub fn trailing_zeros(&self) -> Option<u64> {
        self.0.trailing_zeros().map(|z| z as u64)
    }

    /// `self` as a `u64`; `None` when it is negative or too large.
    pub fn to_u64(&self) -> Option<u64> {
        u64::try_from(&self.0).ok()
    }

    /// `pow(self, exp, modulus)`, as Python's three-argument `pow` with `exp >= 0` and
    /// `modulus > 0`: the result lies in `[0, modulus)`. `None` for a negative `exp` or
    /// a non-positive `modulus`.
    pub fn pow_mod(&self, exp: &Int, modulus: &Int) -> Option<Int> {
        if exp.is_negative() || !modulus.is_positive() {
            return None;
        }
        if *modulus == Int::ONE {
            return Some(Int::ZERO);
        }
        let ring = ConstDivisor::new(UBig::try_from(modulus.0.clone()).ok()?);
        let exp = UBig::try_from(exp.0.clone()).ok()?;
        let residue = ring.reduce(self.0.clone()).pow(&exp).residue();
        Some(Int(IBig::from(residue)))
    }

    /// Non-negative greatest common divisor, as `math.gcd` (`gcd(0, 0) == 0`).
    pub fn gcd(&self, other: &Int) -> Int {
        if self.is_zero() {
            return other.abs();
        }
        if other.is_zero() {
            return self.abs();
        }
        Int(IBig::from((&self.0).gcd(&other.0)))
    }

    /// `floor(sqrt(self))`, as `math.isqrt`. `None` when `self < 0`.
    pub fn isqrt(&self) -> Option<Int> {
        if self.is_negative() {
            return None;
        }
        Some(Int(IBig::from(self.0.sqrt())))
    }

    /// `floor(self ** (1/k))`. `None` when `self < 0` or `k == 0`.
    pub fn iroot_floor(&self, k: u64) -> Option<Int> {
        if self.is_negative() || k == 0 {
            return None;
        }
        let bits = self.bit_length();
        if k == 1 || bits <= 1 {
            return Some(self.clone());
        }
        if k >= bits {
            // 2 <= self < 2^bits <= 2^k, so the root lies in [1, 2).
            return Some(Int::ONE);
        }
        // k < bits, and bits came from a usize, so the cast is exact.
        Some(Int(self.0.nth_root(k as usize)))
    }

    /// Decimal digits, with a leading `-` when negative, as Python's `str(int)`.
    pub fn to_decimal(&self) -> String {
        self.0.to_string()
    }

    /// Digits in `radix` (2 to 36), letters in upper case, with a leading `-` when
    /// negative; None for any other radix.
    pub fn to_radix_upper(&self, radix: u8) -> Option<String> {
        // The alternate form of dashu's radix formatting writes upper-case letters.
        (2..=36)
            .contains(&radix)
            .then(|| format!("{:#}", self.0.in_radix(radix)))
    }

    /// Parses a non-empty string of ASCII decimal digits (no sign, no separators).
    pub fn from_decimal_digits(digits: &str) -> Option<Int> {
        if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
            return None;
        }
        UBig::from_str_radix(digits, 10)
            .ok()
            .map(|m| Int(IBig::from(m)))
    }

    /// `(self < 0, little-endian bytes of |self|)`, with no trailing zero byte.
    pub fn to_sign_magnitude_le(&self) -> (bool, Vec<u8>) {
        let mut bytes = (&self.0).unsigned_abs().to_le_bytes().into_vec();
        while bytes.last() == Some(&0) {
            bytes.pop();
        }
        (self.is_negative(), bytes)
    }

    /// Inverse of [`Int::to_sign_magnitude_le`]. Trailing zero bytes are allowed.
    pub fn from_sign_magnitude_le(negative: bool, magnitude: &[u8]) -> Int {
        let m = UBig::from_le_bytes(magnitude);
        if m.is_zero() {
            return Int::ZERO;
        }
        let sign = if negative {
            Sign::Negative
        } else {
            Sign::Positive
        };
        Int(IBig::from_parts(sign, m))
    }

    /// The nonnegative integer whose little-endian 64-bit limbs are `limbs`. Trailing
    /// zero limbs are allowed.
    pub fn from_limbs_le(limbs: &[u64]) -> Int {
        // dashu-int keeps 64-bit words wherever pointers have 64 bits: the limbs are
        // its words. Elsewhere, as on WebAssembly, they go through bytes.
        #[cfg(target_pointer_width = "64")]
        let magnitude = UBig::from_words(limbs);
        #[cfg(not(target_pointer_width = "64"))]
        let magnitude = {
            let bytes: Vec<u8> = limbs.iter().flat_map(|limb| limb.to_le_bytes()).collect();
            UBig::from_le_bytes(&bytes)
        };
        Int(IBig::from(magnitude))
    }

    /// The value as `i64`, when it fits.
    pub fn to_i64(&self) -> Option<i64> {
        i64::try_from(&self.0).ok()
    }
}

macro_rules! from_primitive {
    ($($t:ty),*) => {$(
        impl From<$t> for Int {
            fn from(v: $t) -> Int {
                Int(IBig::from(v))
            }
        }
    )*};
}
from_primitive!(i32, i64, u32, u64, i128);

macro_rules! additive_operator {
    ($trait:ident, $method:ident) => {
        impl $trait<&Int> for &Int {
            type Output = Int;
            #[inline]
            fn $method(self, rhs: &Int) -> Int {
                Int($trait::$method(&self.0, &rhs.0))
            }
        }
        impl $trait<Int> for Int {
            type Output = Int;
            #[inline]
            fn $method(self, rhs: Int) -> Int {
                Int($trait::$method(self.0, rhs.0))
            }
        }
        impl $trait<&Int> for Int {
            type Output = Int;
            #[inline]
            fn $method(self, rhs: &Int) -> Int {
                Int($trait::$method(self.0, &rhs.0))
            }
        }
        impl $trait<Int> for &Int {
            type Output = Int;
            #[inline]
            fn $method(self, rhs: Int) -> Int {
                Int($trait::$method(&self.0, rhs.0))
            }
        }
    };
}
additive_operator!(Add, add);
additive_operator!(Sub, sub);

impl Neg for Int {
    type Output = Int;
    #[inline]
    fn neg(self) -> Int {
        Int(-self.0)
    }
}

impl Neg for &Int {
    type Output = Int;
    #[inline]
    fn neg(self) -> Int {
        Int(-&self.0)
    }
}

impl fmt::Display for Int {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(&self.0, f)
    }
}

impl fmt::Debug for Int {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(&self.0, f)
    }
}
