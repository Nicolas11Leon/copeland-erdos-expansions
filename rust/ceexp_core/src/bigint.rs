//! Arbitrary-precision integers.
//!
//! This is the only module that names the big-integer library: `dashu-int`, MIT OR
//! Apache-2.0 (ADR-0005). Every other module, the bindings included, uses [`Int`]
//! through the operators and methods below, so replacing the library means rewriting
//! this file alone.
//!
//! Rounding follows Python exactly: [`Int::div_floor`] is `//`, [`Int::shr_floor`] is
//! `>>`, and the ceiling variants are `-((-a) // b)` and `-((-a) >> k)`.
//!
//! The library aborts the process when an allocation fails, so nothing here can report
//! out-of-memory. Instead, every operation that can grow a number by more than one bit
//! is checked: [`Int::checked_shl`], [`Int::checked_mul`] and [`Int::checked_pow`]
//! refuse, with [`KernelError::TooLarge`], any result that could exceed [`MAX_BITS`].
//! Addition and subtraction add at most one bit and are not checked.
//!
//! The submodule `raw` holds the engine that replaces the library (ADR-0011). It grows
//! beside [`Int`], whose results it must reproduce, until #303 makes it the body of
//! `Int`.

use core::cmp::Ordering;
use core::fmt;
use core::ops::{Add, Neg, Sub};

use dashu_int::fast_div::ConstDivisor;
use dashu_int::ops::{BitTest, DivRem, Gcd, SquareRoot, UnsignedAbs};
use dashu_int::{IBig, Sign, UBig};

use crate::KernelError;

mod div;
mod gcd;
mod modpow;
mod mul;
mod ntt;
mod radix;
mod root;
mod toom;
// Public only for the tests of the crate, which compare it with `Int` and count its
// allocations; it is not part of the API.
#[doc(hidden)]
pub mod raw;

/// The largest result, in bits, of a checked operation: `2**32` bits, that is 512 MiB
/// or about 1.29 billion decimal digits.
pub const MAX_BITS: u64 = 1 << 32;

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

#[cfg(test)]
mod tests {
    use super::{Int, MAX_BITS, within_limit};
    use crate::KernelError;

    fn int(v: i64) -> Int {
        Int::from(v)
    }

    fn mul(a: &Int, b: &Int) -> Int {
        a.checked_mul(b).unwrap()
    }

    /// Deterministic pseudo-random integers of up to `max_bits` bits, both signs
    /// (xorshift64*, written out so the tests need no extra crate).
    struct Numbers(u64);

    impl Numbers {
        fn word(&mut self) -> u64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
        }

        fn next(&mut self, max_bits: u64) -> Int {
            let bits = self.word() % (max_bits + 1);
            let mut n = Int::ZERO;
            let mut filled = 0;
            while filled < bits {
                let take = (bits - filled).min(63);
                let chunk = Int::from(self.word() >> (64 - take));
                n = n.checked_shl(take).unwrap() + chunk;
                filled += take;
            }
            if self.word() % 2 == 1 { -n } else { n }
        }
    }

    #[test]
    fn floor_and_ceil_division_match_python() {
        // Oracle: brute force over q. floor(a/b) is the largest q with q <= a/b, and
        // ceil(a/b) the smallest q with q >= a/b (multiplying out by b keeps it exact).
        let le = |q: i64, a: i64, b: i64| if b > 0 { q * b <= a } else { q * b >= a };
        let ge = |q: i64, a: i64, b: i64| if b > 0 { q * b >= a } else { q * b <= a };
        for a in -40i64..=40 {
            for b in (-9i64..=9).filter(|&b| b != 0) {
                let floor = (-50i64..=50).filter(|&q| le(q, a, b)).max().unwrap();
                let ceil = (-50i64..=50).filter(|&q| ge(q, a, b)).min().unwrap();
                assert_eq!(int(a).div_floor(&int(b)), Some(int(floor)), "{a} // {b}");
                assert_eq!(int(a).div_ceil(&int(b)), Some(int(ceil)), "ceil({a} / {b})");
                // Python's divmod: the remainder a - floor * b.
                let rem = a - floor * b;
                assert_eq!(
                    int(a).divmod_floor(&int(b)),
                    Some((int(floor), int(rem))),
                    "divmod({a}, {b})"
                );
            }
            assert_eq!(int(a).div_floor(&Int::ZERO), None);
            assert_eq!(int(a).divmod_floor(&Int::ZERO), None);
        }
    }

    #[test]
    fn big_division_brackets_the_quotient() {
        // Oracle: floor q satisfies q*d <= n < (q+1)*d for d > 0 (reversed for d < 0),
        // and ceil(n/d) - floor(n/d) is 1 exactly when d does not divide n.
        let mut rng = Numbers(0x9e37_79b9_7f4a_7c15);
        for _ in 0..400 {
            let n = rng.next(700);
            let d = rng.next(300);
            if d.is_zero() {
                continue;
            }
            let (f, c) = n.div_floor_ceil(&d).unwrap();
            let (lo, hi) = (mul(&f, &d), mul(&(&f + &Int::ONE), &d));
            if d.is_positive() {
                assert!(lo <= n && n < hi);
            } else {
                assert!(lo >= n && n > hi);
            }
            let exact = lo == n;
            let (q, r) = n.divmod_floor(&d).unwrap();
            assert_eq!(&(&lo + &r), &n, "q * d + r == n");
            assert_eq!(q, f);
            if d.is_positive() {
                assert!(!r.is_negative() && r < d);
            } else {
                assert!(!r.is_positive() && r > d);
            }
            assert_eq!(c, if exact { f } else { &f + &Int::ONE });
        }
    }

    #[test]
    fn shifts_round_like_python() {
        for a in -70i64..=70 {
            for k in 0u64..10 {
                let floor = a.div_euclid(1 << k);
                let ceil = -((-a).div_euclid(1 << k));
                assert_eq!(int(a).shr_floor(k), int(floor), "{a} >> {k}");
                assert_eq!(int(a).shr_ceil(k), int(ceil), "ceil({a} / 2**{k})");
            }
            assert_eq!(int(a).shr_floor(u64::MAX), int(if a < 0 { -1 } else { 0 }));
            assert_eq!(int(a).shr_ceil(u64::MAX), int(if a > 0 { 1 } else { 0 }));
        }
        let mut rng = Numbers(7);
        for _ in 0..300 {
            let n = rng.next(500);
            let k = rng.word() % 600;
            let f = n.shr_floor(k);
            // floor: f * 2^k <= n < (f + 1) * 2^k.
            assert!(f.checked_shl(k).unwrap() <= n);
            assert!((&f + &Int::ONE).checked_shl(k).unwrap() > n);
        }
    }

    #[test]
    fn roots_bracket_the_exact_root() {
        // Oracle: r = floor(n^(1/k)) is the only r >= 0 with r^k <= n < (r + 1)^k.
        for n in 0i64..=3000 {
            for k in 1u64..8 {
                let r = int(n).iroot_floor(k).unwrap();
                let next = &r + &Int::ONE;
                assert!(r.checked_pow(k).unwrap() <= int(n), "{n} {k}");
                assert!(next.checked_pow(k).unwrap() > int(n), "{n} {k}");
            }
            assert_eq!(int(n).isqrt(), int(n).iroot_floor(2));
        }
        let mut rng = Numbers(0x5eed);
        // Composite degrees exercise the library's reduction by small prime factors.
        let degrees = [2u64, 3, 4, 5, 6, 7, 9, 12, 25, 33, 35, 49, 64, 210, 211];
        for _ in 0..60 {
            let n = rng.next(2_000).abs();
            for &k in &degrees {
                let r = n.iroot_floor(k).unwrap();
                assert!(r.checked_pow(k).unwrap() <= n, "{k}");
                assert!((&r + &Int::ONE).checked_pow(k).unwrap() > n, "{k}");
            }
        }
        assert_eq!(int(5).iroot_floor(1u64 << 62), Some(int(1)));
        assert_eq!(int(-5).isqrt(), None);
        assert_eq!(int(-5).iroot_floor(3), None);
        assert_eq!(int(5).iroot_floor(0), None);
    }

    #[test]
    fn gcd_and_bit_length() {
        assert_eq!(int(0).gcd(&int(0)), int(0));
        assert_eq!(int(-12).gcd(&int(18)), int(6));
        assert_eq!(int(0).gcd(&int(-7)), int(7));
        for n in -300i64..=300 {
            assert_eq!(
                int(n).bit_length(),
                u64::from(64 - n.unsigned_abs().leading_zeros())
            );
        }
    }

    #[test]
    fn growth_beyond_the_limit_is_refused() {
        // The limit itself is accepted and one bit more is refused. Only the refusals
        // run here: building a number at the limit would allocate 512 MiB.
        assert_eq!(within_limit(Some(MAX_BITS)), Ok(()));
        assert_eq!(within_limit(Some(MAX_BITS + 1)), Err(KernelError::TooLarge));
        assert_eq!(within_limit(None), Err(KernelError::TooLarge));
        assert_eq!(Int::ONE.checked_shl(MAX_BITS), Err(KernelError::TooLarge));
        assert_eq!(int(-5).checked_shl(u64::MAX), Err(KernelError::TooLarge));
        assert_eq!(Int::ZERO.checked_shl(u64::MAX), Ok(Int::ZERO));
        assert_eq!(int(3).checked_pow(u64::MAX), Err(KernelError::TooLarge));
        assert_eq!(int(3).checked_pow(MAX_BITS), Err(KernelError::TooLarge));
        assert_eq!(int(-1).checked_pow(u64::MAX), Ok(int(-1)));
        assert_eq!(int(-1).checked_pow(1 << 40), Ok(int(1)));
        assert_eq!(int(0).checked_pow(0), Ok(int(1)));
        assert_eq!(int(0).checked_pow(u64::MAX), Ok(int(0)));
        assert_eq!(int(7).checked_mul(&Int::ZERO), Ok(Int::ZERO));
        assert_eq!(int(-7).checked_shl(3), Ok(int(-56)));
        assert_eq!(int(-2).checked_pow(5), Ok(int(-32)));
    }

    #[test]
    fn conversions_round_trip() {
        let big = one_shl(300) - int(12345);
        for v in [
            Int::ZERO,
            int(1),
            int(-1),
            int(255),
            int(-256),
            big.clone(),
            -big,
        ] {
            let (neg, bytes) = v.to_sign_magnitude_le();
            assert_eq!(Int::from_sign_magnitude_le(neg, &bytes), v);
            assert_eq!(
                Int::from_decimal_digits(&v.abs().to_decimal()),
                Some(v.abs())
            );
        }
        assert_eq!(Int::from_sign_magnitude_le(true, &[0, 0]), Int::ZERO);
        let cases: [&[u64]; 6] = [
            &[],
            &[0, 0],
            &[1],
            &[u64::MAX, u64::MAX],
            &[0, 1, 0],
            &[0x0123_4567_89ab_cdef, 0, 0xfedc_ba98_7654_3210, 7],
        ];
        for limbs in cases {
            let bytes: Vec<u8> = limbs.iter().flat_map(|l| l.to_le_bytes()).collect();
            assert_eq!(
                Int::from_limbs_le(limbs),
                Int::from_sign_magnitude_le(false, &bytes),
                "{limbs:?}"
            );
        }
        assert_eq!(Int::from_decimal_digits(""), None);
        assert_eq!(Int::from_decimal_digits("12a"), None);
        assert_eq!(Int::from_decimal_digits("+12"), None);
        assert_eq!(int(-42).to_decimal(), "-42");
        assert_eq!(int(i64::MIN).to_i64(), Some(i64::MIN));
        assert_eq!(one_shl(64).to_i64(), None);
    }

    fn one_shl(k: u64) -> Int {
        Int::ONE.checked_shl(k).unwrap()
    }

    #[test]
    fn radix_digits_match_repeated_division() {
        // Oracle: the digits of Python's format_in_base, by repeated division.
        const DIGITS: &[u8] = b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ";
        let mut rng = Numbers(0x2545_f491_4f6c_dd1d);
        for radix in 2u8..=36 {
            for bits in [1u64, 7, 63, 64, 65, 200, 1000] {
                let n = rng.next(bits).abs();
                let mut digits = Vec::new();
                let mut cur = n.clone();
                let b = Int::from(i64::from(radix));
                loop {
                    let (q, r) = cur.divmod_floor(&b).unwrap();
                    digits.push(DIGITS[r.to_u64().unwrap() as usize]);
                    cur = q;
                    if cur.is_zero() {
                        break;
                    }
                }
                digits.reverse();
                let expected = String::from_utf8(digits).unwrap();
                assert_eq!(n.to_radix_upper(radix), Some(expected.clone()));
                if !n.is_zero() {
                    assert_eq!((-n).to_radix_upper(radix), Some(format!("-{expected}")));
                }
            }
            assert_eq!(Int::ZERO.to_radix_upper(radix).as_deref(), Some("0"));
        }
        assert_eq!(Int::ONE.to_radix_upper(1), None);
        assert_eq!(Int::ONE.to_radix_upper(37), None);
    }
}
