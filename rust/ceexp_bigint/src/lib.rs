//! Arbitrary-precision integers, on an engine of their own with no dependency.
//!
//! [`Int`] is the integer of `ceexp-core`, the Rust kernels of `ceexp` (certified
//! Copeland-Erdős expansions): every kernel there, the Python bindings included, uses it
//! through the operators and methods below. Its body is this crate's own engine, on the limb
//! kernels of its internal `asm` module, and no external crate computes with it ([ADR-0011],
//! [ADR-0015]). Up to 3.0.1 of `ceexp-core` the body was `dashu-int` ([ADR-0005]); #303 kept
//! every signature of that version.
//!
//! Rounding follows Python exactly: [`Int::div_floor`] is `//`, [`Int::shr_floor`] is
//! `>>`, and the ceiling variants are `-((-a) // b)` and `-((-a) >> k)`.
//!
//! Every operation that can grow a number by more than one bit is checked:
//! [`Int::checked_shl`], [`Int::checked_mul`] and [`Int::checked_pow`] refuse, with
//! [`Error::TooLarge`], any result that could exceed [`MAX_BITS`], and report an
//! allocation that fails as [`Error::Alloc`]. Addition and subtraction add at most
//! one bit and are not checked; they and the other operations that return no `Result` end
//! the process when an allocation fails, as the standard collections do.
//!
//! # Limb kernels
//!
//! The limb kernels work on natural numbers stored as little-endian slices of `u64` limbs.
//! Each has a safe version, the scalar mirror, which defines its result. On x86_64 and
//! aarch64, with the default feature `asm`, a kernel may also have versions in assembly or
//! SIMD: the crate reads the CPU once and gives each kernel the fastest version that the CPU
//! can run, and every version returns the bits of the scalar one ([ADR-0012]). The
//! environment variable `CEEXP_ASM_MODE` can lower the level of the versions in use, for
//! tests and benchmarks, but never raise it: `auto` (the default), `scalar`, `baseline`,
//! `adx`, `avx2` or `avx512`.
//!
//! Those versions hold all the `unsafe` code of the crate. Without the feature `asm`, or on
//! another architecture, as on WebAssembly, the crate forbids unsafe code.
//!
//! # Threads
//!
//! The engine has no thread pool of its own. A host may lend it one at run time, through
//! [`threads::set_parallelism`]; the three primes of a long number-theoretic transform then
//! run on the host's threads. Without one, everything runs on the calling thread, with the
//! same results.
//!
//! # Thresholds
//!
//! The sizes at which the engine changes method are measured constants. Each can be set
//! when the crate is compiled, by a variable `CEEXP_TUNE_<NAME>`, for their calibration;
//! without the variables, which no published build sets, they keep their defaults. The
//! results never depend on them.
//!
//! # Hidden items
//!
//! The modules `limb`, `raw` and `tune`, and the methods and functions hidden from this
//! documentation, serve the other crates of the `ceexp` workspace and the tests of this one.
//! They are not part of the API, and semantic versioning does not cover them.
//!
//! [ADR-0005]: https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/main/docs/adrs/0005-aritmetica-de-enteros-grandes-dashu.md
//! [ADR-0011]: https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/main/docs/adrs/0011-motor-bigint-propio-cero-dependencias.md
//! [ADR-0012]: https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/main/docs/adrs/0012-crate-ceexp-asm-dispatch-runtime.md
//! [ADR-0015]: https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/main/docs/adrs/0015-extraccion-crate-ceexp-bigint-y-versionado.md
#![cfg_attr(
    not(all(feature = "asm", any(target_arch = "x86_64", target_arch = "aarch64"))),
    forbid(unsafe_code)
)]
#![cfg_attr(
    all(feature = "asm", any(target_arch = "x86_64", target_arch = "aarch64")),
    deny(unsafe_code)
)]
#![deny(unsafe_op_in_unsafe_fn)]
#![warn(missing_docs, clippy::undocumented_unsafe_blocks)]

// In-house arbitrary-precision integer engine with inline < 2^128 SSO fast path
// (non-personal workshop alias: "Carril corto"); classical algorithms only, zero external deps.
use core::cmp::Ordering;
use core::fmt;
use core::ops::{Add, Neg, Sub};

// The limb kernels. Unsafe code is allowed in its versions in assembly and SIMD only, and
// only with the feature `asm` on x86_64 and aarch64 (ADR-0015).
mod asm;
mod div;
mod gcd;
mod modpow;
mod mul;
mod ntt;
mod radix;
mod root;
pub mod threads;
mod toom;
// Public only for the integration tests, which test the engine itself and count its
// allocations; it is not part of the API.
#[doc(hidden)]
pub mod raw;
// The thresholds of the engine, and the function that reads them, which `ceexp-core`
// uses for its own.
#[doc(hidden)]
pub mod tune;

/// The limb kernels of the internal module `asm`, for the other crates of the `ceexp`
/// workspace (`ceexp-core` and its fuzz targets) and for the tests and examples of this
/// crate. Not part of the API (ADR-0015).
#[doc(hidden)]
pub mod limb {
    pub use crate::asm::*;
}

use raw::Integer;

/// The largest result, in bits, of a checked operation: `2**32` bits, that is 512 MiB
/// or about 1.29 billion decimal digits.
pub const MAX_BITS: u64 = 1 << 32;

/// Why a checked operation was refused.
// A whole word, so that a `Result<Int, Error>` moves word by word. In one byte it shares a
// word with the limbs of the integer, which the compiler then copies in pieces, and the next
// read of that word waits for all of them: 3 to 6 ns in each short product or shift.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u64)]
pub enum Error {
    /// A buffer could not be allocated.
    Alloc,
    /// The result could exceed [`MAX_BITS`].
    TooLarge,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Error::Alloc => "cannot allocate the output buffer",
            Error::TooLarge => "integer result would exceed the limit of 2**32 bits",
        })
    }
}

impl std::error::Error for Error {}

/// An arbitrary-precision signed integer.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Int(Integer);

impl Int {
    /// The integer `0`.
    pub const ZERO: Int = Int(Integer::ZERO);
    /// The integer `1`.
    pub const ONE: Int = Int(Integer::ONE);

    /// Whether `self == 0`.
    #[inline]
    pub fn is_zero(&self) -> bool {
        self.0.is_zero()
    }

    /// Whether `self < 0`.
    #[inline]
    pub fn is_negative(&self) -> bool {
        self.0.is_negative()
    }

    /// Whether `self > 0`.
    #[inline]
    pub fn is_positive(&self) -> bool {
        self.0.is_positive()
    }

    /// `|self|`.
    #[inline]
    pub fn abs(&self) -> Int {
        Int(self.0.abs())
    }

    /// Number of bits of `|self|`, as Python's `int.bit_length()` (`0` for zero).
    #[inline]
    pub fn bit_length(&self) -> u64 {
        self.0.bit_length()
    }

    /// `self << k`, refused when the result could exceed [`MAX_BITS`].
    #[inline]
    pub fn checked_shl(&self, k: u64) -> Result<Int, Error> {
        self.0.checked_shl(k).map(Int)
    }

    /// `self * other`, refused when the result could exceed [`MAX_BITS`].
    #[inline]
    pub fn checked_mul(&self, other: &Int) -> Result<Int, Error> {
        self.0.checked_mul(&other.0).map(Int)
    }

    /// `(n1 d2 + n2 d1, d1 d2)`, the sum of the fractions `n1 / d1` and `n2 / d2`,
    /// unreduced, for the joins of the product trees of the analyzers of `ceexp-core`: the
    /// three products share their transforms where they go by transforms, and run on threads
    /// of the lent pool when `parallel` otherwise. Refused as `checked_mul` refuses any of
    /// the three.
    #[doc(hidden)]
    #[inline]
    pub fn fraction_join([n1, d1, n2, d2]: [&Int; 4], parallel: bool) -> Result<(Int, Int), Error> {
        Integer::fraction_join([&n1.0, &d1.0, &n2.0, &d2.0], parallel)
            .map(|(n, d)| (Int(n), Int(d)))
    }

    /// The images `(m0 x + m1 y, m2 x + m3 y)` of the vectors `(x, y)` under the matrix
    /// `[[m0, m1], [m2, m3]]`, for the continued fractions of the expansions of `ceexp-core`:
    /// where the products are long, the four of a vector share their transforms, and the entries are
    /// transformed once for all the vectors. Refused as `checked_mul` refuses any of the
    /// products.
    #[doc(hidden)]
    pub fn mat2_images<const V: usize>(
        entries: [&Int; 4],
        vectors: [[&Int; 2]; V],
    ) -> Result<[[Int; 2]; V], Error> {
        Integer::mat2_images(entries.map(|e| &e.0), vectors.map(|v| v.map(|x| &x.0)))
            .map(|images| images.map(|pair| pair.map(Int)))
    }

    /// `self ** exp`, refused when the result could exceed [`MAX_BITS`].
    #[inline]
    pub fn checked_pow(&self, exp: u64) -> Result<Int, Error> {
        self.0.checked_pow(exp).map(Int)
    }

    /// Compares `a * b` with `c * d`.
    ///
    /// The two products are formed without the size check. They are transient, and
    /// each is no larger than its two factors together. When the signs or the bit
    /// lengths of the factors decide the order, they are not formed at all.
    #[inline]
    pub fn cmp_products(a: &Int, b: &Int, c: &Int, d: &Int) -> Ordering {
        Integer::cmp_products(&a.0, &b.0, &c.0, &d.0)
    }

    /// `floor(self / d)`, as Python's `self // d`. `None` when `d == 0`.
    #[inline]
    pub fn div_floor(&self, d: &Int) -> Option<Int> {
        self.0.div_floor(&d.0).map(Int)
    }

    /// `ceil(self / d)`, as Python's `-((-self) // d)`. `None` when `d == 0`.
    #[inline]
    pub fn div_ceil(&self, d: &Int) -> Option<Int> {
        self.0.div_ceil(&d.0).map(Int)
    }

    /// `(floor(self / d), ceil(self / d))` from a single division. `None` when `d == 0`.
    #[inline]
    pub fn div_floor_ceil(&self, d: &Int) -> Option<(Int, Int)> {
        self.0
            .div_floor_ceil(&d.0)
            .map(|(floor, ceil)| (Int(floor), Int(ceil)))
    }

    /// `(self // d, self % d)`, as Python's `divmod(self, d)`: the remainder has the
    /// sign of `d`. `None` when `d == 0`.
    #[inline]
    pub fn divmod_floor(&self, d: &Int) -> Option<(Int, Int)> {
        self.0.divmod_floor(&d.0).map(|(q, r)| (Int(q), Int(r)))
    }

    /// `self / d` when `d` divides `self`. `None` when `d == 0`. When `d` does not divide
    /// `self`, the result has no meaning; a debug build checks the division.
    #[inline]
    pub fn div_exact(&self, d: &Int) -> Option<Int> {
        self.0.div_exact(&d.0).map(Int)
    }

    /// `floor(self / 2**k)`, as Python's `self >> k`.
    #[inline]
    pub fn shr_floor(&self, k: u64) -> Int {
        Int(self.0.shr_floor(k))
    }

    /// `ceil(self / 2**k)`, as Python's `-((-self) >> k)`.
    #[inline]
    pub fn shr_ceil(&self, k: u64) -> Int {
        Int(self.0.shr_ceil(k))
    }

    /// Whether `self` is odd, as Python's `self & 1 == 1` (parity does not depend on
    /// the sign).
    #[inline]
    pub fn is_odd(&self) -> bool {
        self.0.is_odd()
    }

    /// Bit `i` of `self >= 0`, as Python's `(self >> i) & 1 == 1`.
    #[inline]
    pub fn test_bit(&self, i: u64) -> bool {
        self.0.test_bit(i)
    }

    /// The number of trailing zero bits of `self`; `None` when `self == 0`.
    #[inline]
    pub fn trailing_zeros(&self) -> Option<u64> {
        self.0.trailing_zeros()
    }

    /// `self` as a `u64`; `None` when it is negative or too large.
    #[inline]
    pub fn to_u64(&self) -> Option<u64> {
        self.0.to_u64()
    }

    /// `pow(self, exp, modulus)`, as Python's three-argument `pow` with `exp >= 0` and
    /// `modulus > 0`: the result lies in `[0, modulus)`. `None` for a negative `exp` or
    /// a non-positive `modulus`.
    #[inline]
    pub fn pow_mod(&self, exp: &Int, modulus: &Int) -> Option<Int> {
        self.0.pow_mod(&exp.0, &modulus.0).map(Int)
    }

    /// Non-negative greatest common divisor, as `math.gcd` (`gcd(0, 0) == 0`).
    #[inline]
    pub fn gcd(&self, other: &Int) -> Int {
        Int(self.0.gcd(&other.0))
    }

    /// `floor(sqrt(self))`, as `math.isqrt`. `None` when `self < 0`.
    #[inline]
    pub fn isqrt(&self) -> Option<Int> {
        self.0.isqrt().map(Int)
    }

    /// `floor(self ** (1/k))`. `None` when `self < 0` or `k == 0`.
    #[inline]
    pub fn iroot_floor(&self, k: u64) -> Option<Int> {
        self.0.iroot_floor(k).map(Int)
    }

    /// Decimal digits, with a leading `-` when negative, as Python's `str(int)`.
    #[inline]
    pub fn to_decimal(&self) -> String {
        self.0.to_decimal()
    }

    /// Digits in `radix` (2 to 36), letters in upper case, with a leading `-` when
    /// negative; None for any other radix.
    #[inline]
    pub fn to_radix_upper(&self, radix: u8) -> Option<String> {
        self.0.to_radix_upper(radix)
    }

    /// Parses a non-empty string of ASCII decimal digits (no sign, no separators).
    #[inline]
    pub fn from_decimal_digits(digits: &str) -> Option<Int> {
        Integer::from_decimal_digits(digits).map(Int)
    }

    /// `(self < 0, little-endian bytes of |self|)`, with no trailing zero byte.
    #[inline]
    pub fn to_sign_magnitude_le(&self) -> (bool, Vec<u8>) {
        self.0.to_sign_magnitude_le()
    }

    /// Inverse of [`Int::to_sign_magnitude_le`]. Trailing zero bytes are allowed.
    #[inline]
    pub fn from_sign_magnitude_le(negative: bool, magnitude: &[u8]) -> Int {
        Int(Integer::from_sign_magnitude_le(negative, magnitude))
    }

    /// The nonnegative integer whose little-endian 64-bit limbs are `limbs`. Trailing
    /// zero limbs are allowed.
    #[inline]
    pub fn from_limbs_le(limbs: &[u64]) -> Int {
        Int(Integer::from_limbs_le(limbs))
    }

    /// The little-endian 64-bit limbs of `|self|`, without trailing zero limbs: none for
    /// zero. For the loops that keep their numbers as limbs, as the leaves of the
    /// continued-fraction certifier do.
    #[inline]
    #[doc(hidden)]
    pub fn magnitude_limbs(&self) -> &[u64] {
        self.0.limbs()
    }

    /// The value as `i64`, when it fits.
    #[inline]
    pub fn to_i64(&self) -> Option<i64> {
        self.0.to_i64()
    }
}

macro_rules! from_primitive {
    ($($t:ty),*) => {$(
        impl From<$t> for Int {
            #[inline]
            fn from(v: $t) -> Int {
                Int(Integer::from(v))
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

/// The decimal digits, with the width, fill, alignment, `+` and zero padding of the
/// formatter, as for the primitive integers and as `dashu-int` wrote them.
impl fmt::Display for Int {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let text = self.0.to_decimal();
        let digits = text.strip_prefix('-').unwrap_or(&text);
        f.pad_integral(!self.is_negative(), "", digits)
    }
}

impl fmt::Debug for Int {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(self, f)
    }
}

/// The most pairs that [`fraction_sum_words`] takes.
#[doc(hidden)]
pub const FRACTION_WORDS_MAX: usize = 32;

/// `sum r / n` over at most [`FRACTION_WORDS_MAX`] pairs `(r, n)` of words, unreduced: the
/// numerator `sum_i r_i prod_{j != i} n_j` and the denominator `prod_i n_i`, `(0, 1)` for
/// no pairs. It joins the pairs one after the other, `num := num n + den r` and
/// `den := den n`, in one pass over limbs on the stack, with no allocation but the two
/// results. For the leaves of the exact sums of the analyzers of `ceexp-core`.
#[doc(hidden)]
#[inline]
pub fn fraction_sum_words(pairs: &[(u64, u64)]) -> (Int, Int) {
    // After k pairs, den < 2^(64 k), and num < k 2^(64 k) < 2^(64 (k + 1)), each of its k
    // terms being below 2^64 2^(64 (k - 1)): both fit in the k + 1 limbs of `len`.
    const LIMBS: usize = FRACTION_WORDS_MAX + 1;
    assert!(pairs.len() <= FRACTION_WORDS_MAX);
    let mut num = [0u64; LIMBS];
    let mut den = [0u64; LIMBS];
    den[0] = 1;
    let mut len = 1;
    for &(r, n) in pairs {
        let (r, n) = (u128::from(r), u128::from(n));
        let (mut carry_num, mut carry_sum, mut carry_den) = (0u64, 0u64, 0u64);
        for i in 0..len {
            // Each sum is at most (2^64 - 1)^2 + 2 (2^64 - 1) = 2^128 - 1.
            let t = u128::from(num[i]) * n + u128::from(carry_num);
            carry_num = (t >> 64) as u64;
            let t = u128::from(den[i]) * r + u128::from(t as u64) + u128::from(carry_sum);
            num[i] = t as u64;
            carry_sum = (t >> 64) as u64;
            let t = u128::from(den[i]) * n + u128::from(carry_den);
            den[i] = t as u64;
            carry_den = (t >> 64) as u64;
        }
        // The carries of the two products of num go to its new top limb; their sum cannot
        // carry out of it, by the bound on num.
        num[len] = carry_num + carry_sum;
        den[len] = carry_den;
        len += 1;
    }
    (
        Int::from_limbs_le(&num[..len]),
        Int::from_limbs_le(&den[..len]),
    )
}

/// `x += c y` on nonnegative integers held as little-endian 64-bit limbs, in place: `x`
/// grows to the length of `y`, and by one limb when the sum carries out of it. The product
/// by `c` and the sum take one pass, with `addmul_1` of `asm`. For the recurrences
/// that keep their numbers as limbs, as the tangent numbers of the zeta values of `ceexp-core` do.
#[doc(hidden)]
#[inline]
pub fn add_mul_limbs(x: &mut Vec<u64>, y: &[u64], c: u64) -> Result<(), Error> {
    if x.len() < y.len() {
        x.try_reserve(y.len() - x.len() + 1)
            .map_err(|_| Error::Alloc)?;
        x.resize(y.len(), 0);
    }
    let (low, high) = x.split_at_mut(y.len());
    let mut carry = crate::asm::addmul_1(low, y, c);
    for limb in high {
        if carry == 0 {
            break;
        }
        let (sum, overflow) = limb.overflowing_add(carry);
        *limb = sum;
        carry = u64::from(overflow);
    }
    if carry > 0 {
        x.try_reserve(1).map_err(|_| Error::Alloc)?;
        x.push(carry);
    }
    Ok(())
}

/// `rp = ap bp` on natural numbers held as little-endian 64-bit limbs, of any two lengths, where
/// `rp` has `ap.len() + bp.len()` limbs. `scratch` grows to what the method for these lengths
/// takes, which is nothing for short operands, and serves the next product. For the kernels
/// that keep their numbers in buffers of their own, as the elementary functions of
/// `ceexp-core` do.
///
/// # Panics
///
/// If `rp` does not have `ap.len() + bp.len()` limbs.
#[doc(hidden)]
#[inline]
pub fn mul_limbs(
    rp: &mut [u64],
    ap: &[u64],
    bp: &[u64],
    scratch: &mut Vec<u64>,
) -> Result<(), Error> {
    assert!(rp.len() == ap.len() + bp.len());
    let (ap, bp) = if ap.len() >= bp.len() {
        (ap, bp)
    } else {
        (bp, ap)
    };
    if bp.is_empty() {
        rp.fill(0);
        return Ok(());
    }
    let len = mul::mul_scratch_len(ap.len(), bp.len());
    mul::mul(rp, ap, bp, room(scratch, len)?);
    Ok(())
}

/// `rp = ap^2`, where `rp` has `2 ap.len()` limbs, as [`mul_limbs`] multiplies.
///
/// # Panics
///
/// If `rp` does not have `2 ap.len()` limbs.
#[doc(hidden)]
#[inline]
pub fn sqr_limbs(rp: &mut [u64], ap: &[u64], scratch: &mut Vec<u64>) -> Result<(), Error> {
    assert!(rp.len() == 2 * ap.len());
    if !ap.is_empty() {
        let len = mul::sqr_scratch_len(ap.len());
        mul::sqr(rp, ap, room(scratch, len)?);
    }
    Ok(())
}

/// The first `len` limbs of `scratch`, which grows to that length.
#[inline]
fn room(scratch: &mut Vec<u64>, len: usize) -> Result<&mut [u64], Error> {
    if scratch.len() < len {
        scratch
            .try_reserve(len - scratch.len())
            .map_err(|_| Error::Alloc)?;
        scratch.resize(len, 0);
    }
    Ok(&mut scratch[..len])
}

#[cfg(test)]
mod tests {
    use super::{Int, MAX_BITS};
    use crate::Error;

    fn int(v: i64) -> Int {
        Int::from(v)
    }

    fn mul(a: &Int, b: &Int) -> Int {
        a.checked_mul(b).unwrap()
    }

    #[test]
    fn a_refusal_fills_whole_words() {
        use core::mem::size_of;
        // See the comment of `Error`: a smaller one splits a word of every checked result.
        assert_eq!(size_of::<Error>(), size_of::<u64>());
        assert_eq!(size_of::<Result<Int, Error>>(), size_of::<Int>());
    }

    #[test]
    fn fraction_sum_words_matches_int() {
        // Every count of pairs, of words that are often the largest, so that every carry
        // of the three chains reaches the top limbs; and all of them the largest.
        let max = u64::MAX;
        let mut state = 0x5eed_u64;
        let mut word = move || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            match (state >> 33) % 4 {
                0 => max,
                1 => max - 1,
                2 => 1,
                _ => state ^ (state >> 29),
            }
        };
        for count in 0..=super::FRACTION_WORDS_MAX {
            let mut cases: Vec<Vec<(u64, u64)>> = (0..8)
                .map(|_| (0..count).map(|_| (word(), word())).collect())
                .collect();
            cases.push(vec![(max, max); count]);
            cases.push(vec![(max - 1, max); count]);
            for pairs in cases {
                let (mut num, mut den) = (Int::ZERO, Int::ONE);
                for &(r, n) in &pairs {
                    num = &mul(&num, &Int::from(n)) + &mul(&den, &Int::from(r));
                    den = mul(&den, &Int::from(n));
                }
                assert_eq!(super::fraction_sum_words(&pairs), (num, den), "{pairs:?}");
            }
        }
    }

    #[test]
    fn mul_limbs_and_sqr_limbs_match_int() {
        // Every method, by lengths on both sides of its thresholds, in both orders, with one
        // scratch that grows; operands of all ones, whose carries go the farthest, and empty ones.
        let mut state = 0x51ce_u64;
        let mut limb = move || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            state ^ (state >> 29)
        };
        let lengths: &[usize] = if cfg!(miri) {
            &[0, 1, 2, 5, 33]
        } else {
            &[0, 1, 2, 3, 5, 24, 33, 49, 130, 170, 400, 1500]
        };
        let mut scratch = Vec::new();
        for &nx in lengths {
            let x: Vec<u64> = (0..nx).map(|_| limb()).collect();
            for (x, ones) in [(x, false), (vec![u64::MAX; nx], true)] {
                let mut square = vec![7; 2 * nx];
                super::sqr_limbs(&mut square, &x, &mut scratch).unwrap();
                let v = Int::from_limbs_le(&x);
                assert_eq!(Int::from_limbs_le(&square), mul(&v, &v), "{nx}^2, {ones}");
                for &ny in lengths {
                    let y: Vec<u64> = (0..ny)
                        .map(|_| if ones { u64::MAX } else { limb() })
                        .collect();
                    let mut got = vec![7; nx + ny];
                    super::mul_limbs(&mut got, &x, &y, &mut scratch).unwrap();
                    let expected = mul(&v, &Int::from_limbs_le(&y));
                    assert_eq!(Int::from_limbs_le(&got), expected, "{nx} by {ny}, {ones}");
                }
            }
        }
    }

    #[test]
    fn add_mul_limbs_matches_int() {
        // Carries through every limb of `x`, out of it, and into limbs above `y`; `x`
        // shorter and longer than `y`, and either of them empty.
        let max = u64::MAX;
        let mut cases: Vec<(Vec<u64>, Vec<u64>, u64)> = vec![
            (vec![], vec![1], 1),
            (vec![], vec![max, max], max),
            (vec![max], vec![max], max),
            (vec![max, max, max, 7], vec![max], max),
            (vec![max; 5], vec![1], 1),
            (vec![1, 2, 3], vec![4, 5, 6, 7, 8], 9),
            (vec![5], vec![], 3),
            (vec![max; 3], vec![max; 3], 0),
        ];
        let mut state = 0x7a6e_u64;
        let mut limb = move || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            state ^ (state >> 29)
        };
        for (nx, ny) in [(0, 4), (4, 0), (3, 7), (7, 3), (40, 40), (41, 2)] {
            let x = (0..nx).map(|_| limb()).collect();
            let y = (0..ny).map(|_| limb()).collect();
            cases.push((x, y, limb()));
        }
        for (x, y, c) in cases {
            let expected = &Int::from_limbs_le(&x) + &mul(&Int::from_limbs_le(&y), &Int::from(c));
            let mut got = x.clone();
            super::add_mul_limbs(&mut got, &y, c).unwrap();
            assert_eq!(Int::from_limbs_le(&got), expected, "{x:?} + {c} {y:?}");
            assert!(got.len() <= x.len().max(y.len()) + 1);
        }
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
        // One bit past the limit is refused. Only the refusals run here: building a
        // number at the limit would allocate 512 MiB.
        assert_eq!(Int::ONE.checked_shl(MAX_BITS), Err(Error::TooLarge));
        assert_eq!(int(-5).checked_shl(u64::MAX), Err(Error::TooLarge));
        assert_eq!(Int::ZERO.checked_shl(u64::MAX), Ok(Int::ZERO));
        assert_eq!(int(3).checked_pow(u64::MAX), Err(Error::TooLarge));
        assert_eq!(int(3).checked_pow(MAX_BITS), Err(Error::TooLarge));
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

    #[test]
    fn the_bytes_of_every_length_are_those_of_the_bits() {
        // Each byte bit by bit: no zero byte at the top, and those below it kept.
        let byte =
            |v: &Int, i: u64| (0..8).fold(0, |x, b| x | u8::from(v.test_bit(8 * i + b)) << b);
        for len in 1..=50_u64 {
            // Below the top byte: zeros, ones, and 1 in every byte.
            let ones = one_shl(8 * (len - 1)) - int(1);
            let each = ones.div_floor(&int(255)).unwrap();
            for top in [1_i64, 0x7f, 0x80, 0xff] {
                for rest in [&Int::ZERO, &ones, &each] {
                    let v = &int(top).checked_shl(8 * (len - 1)).unwrap() + rest;
                    let want: Vec<u8> = (0..len).map(|i| byte(&v, i)).collect();
                    assert_eq!(v.to_sign_magnitude_le(), (false, want.clone()), "{v}");
                    assert_eq!((-&v).to_sign_magnitude_le(), (true, want), "-{v}");
                }
            }
        }
        assert_eq!(Int::ZERO.to_sign_magnitude_le(), (false, Vec::new()));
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

// The examples of the README run with the doctests, so that it stays true to the API.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;
