//! The integer engine of `ceexp-bigint` (ADR-0011, #296; ADR-0015).
//!
//! [`Integer`] is a signed integer on the limb kernels of `asm`. A magnitude below
//! `2^128` lives inline, in two limbs, so that arithmetic on such numbers allocates
//! nothing unless a result outgrows them; `dashu-int` keeps the same two words inline. A
//! larger magnitude is a vector of at least three little-endian limbs whose top limb is
//! not zero. One tag, a whole word, holds the sign and the place of the magnitude, so that
//! a comparison or a sum of small numbers learns both from one word per operand, as
//! `dashu-int` learns them from its word of capacity. Zero is never negative: equal
//! numbers have equal representations, from which `Eq` and `Hash` follow.
//!
//! The engine grew beside [`Int`](super::Int), which ran on `dashu-int`, and the tests
//! compared the two operation by operation until #303 made the engine the body of `Int`.
//! This module is public only for the integration tests, which check it against schoolbook
//! arithmetic and count its allocations with an allocator of their own. Its methods have
//! the names, signatures and rounding of `Int`'s.
//!
//! An operation that returns a `Result` reserves its memory with `try_reserve` and
//! reports a failed allocation as [`Error::Alloc`]; one whose result could exceed
//! [`MAX_BITS`] refuses it with [`Error::TooLarge`], as `Int`'s does. The operators
//! and the methods that return no `Result`, as in `Int`, end the process when an
//! allocation fails, through [`handle_alloc_error`](std::alloc::handle_alloc_error), as
//! the standard collections do, which also spares them the detour of `try_reserve`. An
//! owned operand of `+` or `-` lends its limbs to the result when they are on the heap
//! and at least as many as the other operand's.

use core::cmp::Ordering;
use core::ops::{Add, Neg, Sub};
use std::borrow::Cow;

use super::gcd::Gcd;
use super::{MAX_BITS, div, gcd, modpow, mul, ntt, radix, root};
use crate::Error;

/// How an operation reserves the limbs of its result.
trait Reserve {
    /// An empty vector with room for `len` limbs.
    fn vec(len: usize) -> Result<Vec<u64>, Error>;
    /// Room in `limbs` for `additional` more limbs.
    fn more(limbs: &mut Vec<u64>, additional: usize) -> Result<(), Error>;
}

/// Reserves with `try_reserve`, and reports a failed allocation as [`Error::Alloc`]:
/// for the operations that return a `Result`. An empty vector gets room for exactly `len`
/// limbs, or for 4 when `len` is smaller; `try_reserve_exact` would save that limb at the
/// cost of a slower path through the standard library.
struct Fallible;

impl Reserve for Fallible {
    fn vec(len: usize) -> Result<Vec<u64>, Error> {
        let mut limbs = Vec::new();
        limbs.try_reserve(len).map_err(|_| Error::Alloc)?;
        Ok(limbs)
    }

    fn more(limbs: &mut Vec<u64>, additional: usize) -> Result<(), Error> {
        limbs.try_reserve(additional).map_err(|_| Error::Alloc)
    }
}

/// Allocates as the standard collections do, which end the process when an allocation
/// fails, so it reports no failure: for the operators and the methods that return no
/// `Result`. A small vector costs it a direct call to the allocator, where `try_reserve`
/// goes through the general path that grows a vector.
struct Aborting;

impl Reserve for Aborting {
    #[inline]
    fn vec(len: usize) -> Result<Vec<u64>, Error> {
        Ok(Vec::with_capacity(len))
    }

    #[inline]
    fn more(limbs: &mut Vec<u64>, additional: usize) -> Result<(), Error> {
        limbs.reserve(additional);
        Ok(())
    }
}

/// The value of an operation that reserved its limbs with [`Aborting`], which cannot fail:
/// a failed allocation has already ended the process.
#[inline]
fn done<T>(result: Result<T, Error>) -> T {
    match result {
        Ok(value) => value,
        Err(error) => unreachable!("an operation that aborts reported {error:?}"),
    }
}

/// Up to this many limbs, [`Integer::checked_shl`] shifts limb by limb into the room of the
/// result, for less than filling it with zeros and calling the kernel.
const SHORT_SHIFT: usize = 8;

/// The number of limbs of `limbs` below its trailing zero limbs.
fn significant(limbs: &[u64]) -> usize {
    limbs
        .iter()
        .rposition(|&limb| limb != 0)
        .map_or(0, |top| top + 1)
}

/// The value of at most two little-endian limbs.
fn wide(limbs: &[u64]) -> u128 {
    match *limbs {
        [] => 0,
        [low] => u128::from(low),
        [low, high] => u128::from(high) << 64 | u128::from(low),
        _ => unreachable!("wide: {} limbs", limbs.len()),
    }
}

/// The value of two little-endian limbs.
#[inline]
fn value([low, high]: [u64; 2]) -> u128 {
    u128::from(high) << 64 | u128::from(low)
}

/// The two little-endian limbs of `x`.
#[inline]
fn pair(x: u128) -> [u64; 2] {
    [x as u64, (x >> 64) as u64]
}

/// Two inline limbs without their trailing zero limbs: none for zero.
#[inline]
fn trimmed(pair: &[u64; 2]) -> &[u64] {
    let len = if pair[1] != 0 {
        2
    } else {
        usize::from(pair[0] != 0)
    };
    &pair[..len]
}

/// The little-endian value of at most eight bytes.
#[inline]
fn word_le(bytes: &[u8]) -> u64 {
    match <[u8; 8]>::try_from(bytes) {
        Ok(word) => u64::from_le_bytes(word),
        Err(_) => bytes
            .iter()
            .rev()
            .fold(0, |word, &byte| word << 8 | u64::from(byte)),
    }
}

/// Number of bits of the magnitude of `limbs`, which ends in no zero limb.
fn bit_length_of(limbs: &[u64]) -> u64 {
    limbs.last().map_or(0, |top| {
        64 * limbs.len() as u64 - u64::from(top.leading_zeros())
    })
}

/// Bit `i` of the magnitude of `limbs`, clear above the top.
fn bit_of(limbs: &[u64], i: u64) -> bool {
    usize::try_from(i / 64)
        .ok()
        .and_then(|index| limbs.get(index))
        .is_some_and(|limb| limb >> (i % 64) & 1 == 1)
}

/// The number of trailing zero bits of the magnitude of `limbs`; `None` for zero.
fn trailing_zeros_of(limbs: &[u64]) -> Option<u64> {
    let index = limbs.iter().position(|&limb| limb != 0)?;
    Some(64 * index as u64 + u64::from(limbs[index].trailing_zeros()))
}

/// Compares two magnitudes without trailing zero limbs, and gives the number of low limbs
/// in which they differ: above those, the limbs of `a` and `b` are equal.
fn compare(a: &[u64], b: &[u64]) -> (Ordering, usize) {
    if a.len() != b.len() {
        return (a.len().cmp(&b.len()), a.len().max(b.len()));
    }
    match a.iter().zip(b).rposition(|(x, y)| x != y) {
        Some(top) => (a[top].cmp(&b[top]), top + 1),
        None => (Ordering::Equal, 0),
    }
}

/// Compares two magnitudes without trailing zero limbs.
#[inline]
fn cmp_limbs(a: &[u64], b: &[u64]) -> Ordering {
    if a.len() != b.len() {
        return a.len().cmp(&b.len());
    }
    for (x, y) in a.iter().rev().zip(b.iter().rev()) {
        if x != y {
            return x.cmp(y);
        }
    }
    Ordering::Equal
}

/// Adds one to `limbs`; returns the carry out of the top.
pub(super) fn increment(limbs: &mut [u64]) -> u64 {
    for limb in limbs {
        *limb = limb.wrapping_add(1);
        if *limb != 0 {
            return 0;
        }
    }
    1
}

/// Subtracts one from `limbs`; returns the borrow out of the top.
pub(super) fn decrement(limbs: &mut [u64]) -> u64 {
    for limb in limbs {
        let (difference, borrow) = limb.overflowing_sub(1);
        *limb = difference;
        if !borrow {
            return 0;
        }
    }
    1
}

/// `limbs += b`, where `limbs` has at least as many limbs as `b`; a carry out of the top
/// becomes a new limb.
fn add_in_place<R: Reserve>(limbs: &mut Vec<u64>, b: &[u64]) -> Result<(), Error> {
    let m = b.len();
    if crate::asm::add_n_in(&mut limbs[..m], b) != 0 && increment(&mut limbs[m..]) != 0 {
        R::more(limbs, 1)?;
        limbs.push(1);
    }
    Ok(())
}

/// `limbs -= b`, where `limbs` is at least `b` and has at least as many limbs.
fn sub_in_place(limbs: &mut [u64], b: &[u64]) {
    let m = b.len();
    if crate::asm::sub_n_in(&mut limbs[..m], b) != 0 {
        let borrow = decrement(&mut limbs[m..]);
        debug_assert_eq!(borrow, 0, "sub_in_place: the subtrahend is the larger");
    }
}

/// A magnitude that the engine computes, before it takes its sign (the `SmallLimbs` of
/// #296): inline below `2^128`, on the heap above.
#[derive(Debug)]
enum SmallLimbs {
    /// A magnitude below `2^128`, as two little-endian limbs; zero included.
    Inline([u64; 2]),
    /// Three little-endian limbs or more, the top one not zero.
    Heap(Vec<u64>),
}

use SmallLimbs::{Heap, Inline};

impl SmallLimbs {
    /// The magnitude `x`.
    #[inline]
    fn inline(x: u128) -> SmallLimbs {
        Inline(pair(x))
    }

    /// The magnitude of `limbs`, which may end in zero limbs. It keeps the vector when the
    /// magnitude needs the heap.
    fn from_vec(mut limbs: Vec<u64>) -> SmallLimbs {
        let len = significant(&limbs);
        if len <= 2 {
            return SmallLimbs::inline(wide(&limbs[..len]));
        }
        limbs.truncate(len);
        Heap(limbs)
    }

    /// A copy of the magnitude of `limbs`, which may end in zero limbs.
    fn from_slice<R: Reserve>(limbs: &[u64]) -> Result<SmallLimbs, Error> {
        let limbs = &limbs[..significant(limbs)];
        if limbs.len() <= 2 {
            return Ok(SmallLimbs::inline(wide(limbs)));
        }
        let mut copy = R::vec(limbs.len())?;
        copy.extend_from_slice(limbs);
        Ok(Heap(copy))
    }

    /// `self + 1`, in the vector of `self` when it has one.
    fn incremented<R: Reserve>(self) -> Result<SmallLimbs, Error> {
        match self {
            Inline(x) => match value(x).checked_add(1) {
                Some(x) => Ok(SmallLimbs::inline(x)),
                None => SmallLimbs::from_slice::<R>(&[0, 0, 1]),
            },
            Heap(mut limbs) => {
                if increment(&mut limbs) != 0 {
                    R::more(&mut limbs, 1)?;
                    limbs.push(1);
                }
                Ok(Heap(limbs))
            }
        }
    }
}

/// `(-1)^x_negative x + (-1)^y_negative y`, for magnitudes below `2^128`.
#[inline]
fn add_small<R: Reserve>(
    x_negative: bool,
    x: u128,
    y_negative: bool,
    y: u128,
) -> Result<Integer, Error> {
    if x_negative == y_negative {
        return match x.overflowing_add(y) {
            (sum, false) => Ok(Integer::from_small(x_negative, sum)),
            (sum, true) => carried::<R>(x_negative, sum),
        };
    }
    Ok(match x.overflowing_sub(y) {
        (difference, false) => Integer::from_small(x_negative, difference),
        (difference, true) => Integer::from_small(y_negative, difference.wrapping_neg()),
    })
}

/// `(-1)^negative (2^128 + low)`: a sum of two inline magnitudes that carried out of
/// them. Cold and out of line, so that the path of the sums that stay inline saves no
/// registers for it.
#[cold]
#[inline(never)]
fn carried<R: Reserve>(negative: bool, low: u128) -> Result<Integer, Error> {
    let [low, high] = pair(low);
    let magnitude = SmallLimbs::from_slice::<R>(&[low, high, 1])?;
    Ok(Integer::new(negative, magnitude))
}

/// `a + b`, where `a` or `b` has at least three limbs.
fn add_magnitudes<R: Reserve>(a: &[u64], b: &[u64]) -> Result<SmallLimbs, Error> {
    let (long, short) = if a.len() >= b.len() { (a, b) } else { (b, a) };
    debug_assert!(long.len() >= 3, "add_magnitudes: two small magnitudes");
    let mut sum = R::vec(long.len() + 1)?;
    sum.extend_from_slice(long);
    add_in_place::<R>(&mut sum, short)?;
    Ok(Heap(sum))
}

/// `a - b`, for magnitudes `a > b` that differ only in their low `len` limbs (see
/// [`compare`]).
fn sub_magnitudes<R: Reserve>(a: &[u64], b: &[u64], len: usize) -> Result<SmallLimbs, Error> {
    let (a, b) = (&a[..len], &b[..b.len().min(len)]);
    if len <= 2 {
        return Ok(SmallLimbs::inline(wide(a) - wide(b)));
    }
    let mut difference = R::vec(len)?;
    difference.extend_from_slice(a);
    sub_in_place(&mut difference, b);
    Ok(SmallLimbs::from_vec(difference))
}

/// `(floor(m / 2^k), whether a bit shifted out was set)`, for the magnitude `m` of
/// `limbs`, which ends in no zero limb.
fn shr_magnitude<R: Reserve>(limbs: &[u64], k: u64) -> Result<(SmallLimbs, bool), Error> {
    let bits = bit_length_of(limbs);
    if k >= bits {
        return Ok((SmallLimbs::inline(0), bits > 0));
    }
    // k < bits, so `k / 64` indexes a limb.
    let (whole, part) = ((k / 64) as usize, (k % 64) as u32);
    let source = &limbs[whole..];
    let inexact =
        limbs[..whole].iter().any(|&limb| limb != 0) || (part > 0 && source[0] << (64 - part) != 0);
    if bits - k <= 128 {
        // The quotient fits inline: no allocation.
        let at = |i: usize| u128::from(source.get(i).copied().unwrap_or(0));
        let low = at(1) << 64 | at(0);
        let quotient = if part == 0 {
            low
        } else {
            low >> part | at(2) << (128 - part)
        };
        return Ok((SmallLimbs::inline(quotient), inexact));
    }
    let mut quotient = R::vec(source.len())?;
    if part == 0 {
        quotient.extend_from_slice(source);
    } else {
        quotient.resize(source.len(), 0);
        crate::asm::shr_bits(&mut quotient, source, part);
    }
    Ok((SmallLimbs::from_vec(quotient), inexact))
}

/// The representation of an [`Integer`]: the sign and the place of the magnitude, in one
/// tag. The variants are declared in the order of the numbers they hold, which orders two
/// integers of different kinds. The tag is a whole word: with a byte, the compiler moved
/// the limbs of a result as bytes 1 to 31, and the loads that read them back straddled
/// that copy.
#[repr(u64)]
#[derive(Clone, PartialEq, Eq, Hash, Debug)]
enum Repr {
    /// `-x`, for a magnitude `x >= 2^128`, as at least three little-endian limbs on the
    /// heap, the top one not zero.
    LargeNeg(Vec<u64>),
    /// `-x`, for `0 < x < 2^128`, as two little-endian limbs.
    SmallNeg([u64; 2]),
    /// `x`, for `0 <= x < 2^128`, as two little-endian limbs.
    Small([u64; 2]),
    /// `x`, for `x >= 2^128`, as `LargeNeg` holds it.
    Large(Vec<u64>),
}

use Repr::{Large, LargeNeg, Small, SmallNeg};

/// The magnitude `limbs` with the sign `negative`, for the limbs of [`Repr::Large`].
fn large(negative: bool, limbs: Vec<u64>) -> Repr {
    if negative {
        LargeNeg(limbs)
    } else {
        Large(limbs)
    }
}

/// A copy of `limbs`, or [`Error::Alloc`].
fn cloned(limbs: &[u64]) -> Result<Vec<u64>, Error> {
    let mut copy = Fallible::vec(limbs.len())?;
    copy.extend_from_slice(limbs);
    Ok(copy)
}

/// A signed integer of the engine: see the [module](self) documentation.
#[derive(Clone, PartialEq, Eq, Hash, Debug)]
pub struct Integer(Repr);

impl Integer {
    /// The integer `0`.
    pub const ZERO: Integer = Integer(Small([0, 0]));
    /// The integer `1`.
    pub const ONE: Integer = Integer(Small([1, 0]));

    /// The integer of sign `negative` and magnitude `magnitude`; zero is never negative.
    #[inline]
    fn new(negative: bool, magnitude: SmallLimbs) -> Integer {
        match magnitude {
            Inline(x) => Integer::from_small(negative, value(x)),
            Heap(limbs) => Integer(large(negative, limbs)),
        }
    }

    /// The integer of sign `negative` and magnitude `x < 2^128`; zero is never negative.
    #[inline]
    fn from_small(negative: bool, x: u128) -> Integer {
        Integer(if negative && x != 0 {
            SmallNeg(pair(x))
        } else {
            Small(pair(x))
        })
    }

    /// A copy, or [`Error::Alloc`].
    fn try_clone(&self) -> Result<Integer, Error> {
        Ok(Integer(match &self.0 {
            Small(x) => Small(*x),
            SmallNeg(x) => SmallNeg(*x),
            Large(limbs) => Large(cloned(limbs)?),
            LargeNeg(limbs) => LargeNeg(cloned(limbs)?),
        }))
    }

    /// `|self|`, when it is below `2^128`.
    #[inline]
    fn small(&self) -> Option<u128> {
        match &self.0 {
            Small(x) | SmallNeg(x) => Some(value(*x)),
            Large(_) | LargeNeg(_) => None,
        }
    }

    /// The limbs of `|self|`, without trailing zero limbs: none for zero.
    #[inline]
    pub(super) fn limbs(&self) -> &[u64] {
        match &self.0 {
            Small(x) | SmallNeg(x) => trimmed(x),
            Large(limbs) | LargeNeg(limbs) => limbs,
        }
    }

    /// A bound on the number of limbs of `|self|`, exact on the heap, that costs no scan:
    /// for the choice of the operand that lends its limbs.
    #[inline]
    fn limb_bound(&self) -> usize {
        match &self.0 {
            Small(_) | SmallNeg(_) => 2,
            Large(limbs) | LargeNeg(limbs) => limbs.len(),
        }
    }

    /// The place of the kind of `self` in the order of the integers, as [`Repr`] declares
    /// its variants.
    #[inline]
    fn rank(&self) -> u8 {
        match self.0 {
            LargeNeg(_) => 0,
            SmallNeg(_) => 1,
            Small(_) => 2,
            Large(_) => 3,
        }
    }

    /// Whether `self == 0`.
    #[inline]
    pub fn is_zero(&self) -> bool {
        matches!(self.0, Small([0, 0]))
    }

    /// Whether `self < 0`.
    #[inline]
    pub fn is_negative(&self) -> bool {
        matches!(self.0, LargeNeg(_) | SmallNeg(_))
    }

    /// Whether `self > 0`.
    #[inline]
    pub fn is_positive(&self) -> bool {
        !self.is_negative() && !self.is_zero()
    }

    /// `|self|`.
    pub fn abs(&self) -> Integer {
        Integer(match &self.0 {
            Small(x) | SmallNeg(x) => Small(*x),
            Large(limbs) | LargeNeg(limbs) => Large(limbs.clone()),
        })
    }

    /// Number of bits of `|self|`, as Python's `int.bit_length()` (`0` for zero).
    pub fn bit_length(&self) -> u64 {
        match &self.0 {
            Small(x) | SmallNeg(x) => 128 - u64::from(value(*x).leading_zeros()),
            Large(limbs) | LargeNeg(limbs) => bit_length_of(limbs),
        }
    }

    /// Whether `self` is odd, as Python's `self & 1 == 1`.
    pub fn is_odd(&self) -> bool {
        match &self.0 {
            Small(x) | SmallNeg(x) => x[0] & 1 == 1,
            Large(limbs) | LargeNeg(limbs) => limbs[0] & 1 == 1,
        }
    }

    /// Bit `i` of `self` in two's complement, as Python's `(self >> i) & 1 == 1`. Where a
    /// `usize` cannot hold `i`, as on 32-bit targets, the bit reads as clear, as in `Int`.
    pub fn test_bit(&self, i: u64) -> bool {
        if usize::try_from(i).is_err() {
            return false;
        }
        let limbs = self.limbs();
        if !self.is_negative() {
            return bit_of(limbs, i);
        }
        // -m = !(m - 1): zeros below the lowest set bit of m, a one at it, and the
        // complement of m above it.
        let lowest = trailing_zeros_of(limbs).unwrap_or(0);
        match i.cmp(&lowest) {
            Ordering::Less => false,
            Ordering::Equal => true,
            Ordering::Greater => !bit_of(limbs, i),
        }
    }

    /// The number of trailing zero bits of `self`; `None` when `self == 0`.
    pub fn trailing_zeros(&self) -> Option<u64> {
        trailing_zeros_of(self.limbs())
    }

    /// `self << k`, refused when the result could exceed [`MAX_BITS`].
    #[inline]
    pub fn checked_shl(&self, k: u64) -> Result<Integer, Error> {
        if let Some(x) = self.small() {
            if k < 128 && k <= u64::from(x.leading_zeros()) {
                // `x 2^k < 2^128`: the result stays inline.
                return Ok(Integer::from_small(self.is_negative(), x << k));
            }
        }
        self.shl_wide(k)
    }

    /// [`Integer::checked_shl`] when the result needs the heap or `self` is zero, out of
    /// line as [`Integer::add_large`].
    #[inline(never)]
    fn shl_wide(&self, k: u64) -> Result<Integer, Error> {
        if self.is_zero() || k == 0 {
            return self.try_clone();
        }
        let Some(bits) = self
            .bit_length()
            .checked_add(k)
            .filter(|&bits| bits <= MAX_BITS)
        else {
            return Err(Error::TooLarge);
        };
        let negative = self.is_negative();
        if let Some(x) = self.small() {
            if bits <= 192 {
                // Three limbs, from the two halves of `x 2^k` over 256 bits.
                let (low, high) = if k < 128 {
                    (x << k, x >> (128 - k))
                } else {
                    (0, x << (k - 128))
                };
                let mut shifted = Fallible::vec(3)?;
                shifted.extend_from_slice(&[low as u64, (low >> 64) as u64, high as u64]);
                return Ok(Integer(large(negative, shifted)));
            }
        }
        let limbs = self.limbs();
        // `bits <= MAX_BITS = 2^32`: the counts fit a `usize` on every target. The top limb
        // of the result, limb `len - 1 >= 2`, holds its top bit, so it is not zero.
        let len = usize::try_from(bits.div_ceil(64)).map_err(|_| Error::TooLarge)?;
        let whole = usize::try_from(k / 64).map_err(|_| Error::TooLarge)?;
        let part = (k % 64) as u32;
        let mut shifted = Fallible::vec(len)?;
        shifted.resize(whole, 0);
        if part == 0 {
            shifted.extend_from_slice(limbs);
        } else if limbs.len() <= SHORT_SHIFT {
            // `limb 2^part` over 128 bits: its low half joins the bits that the limb below
            // shifted out, and there is a limb above the top one only when it gets some.
            let mut below = 0;
            shifted.extend(limbs.iter().map(|&limb| {
                let both = u128::from(limb) << part;
                both as u64 | std::mem::replace(&mut below, (both >> 64) as u64)
            }));
            if below != 0 {
                shifted.push(below);
            }
        } else {
            shifted.resize(len, 0);
            let end = whole + limbs.len();
            let out = crate::asm::shl_bits(&mut shifted[whole..end], limbs, part);
            if out != 0 {
                shifted[end] = out;
            }
        }
        debug_assert!(shifted.len() == len && len > 2 && shifted[len - 1] != 0);
        Ok(Integer(large(negative, shifted)))
    }

    /// `floor(self / 2**k)`, as Python's `self >> k`.
    #[inline]
    pub fn shr_floor(&self, k: u64) -> Integer {
        // A negative quotient that was truncated rounds away from zero.
        self.shr_rounded(k, self.is_negative())
    }

    /// `ceil(self / 2**k)`, as Python's `-((-self) >> k)`.
    #[inline]
    pub fn shr_ceil(&self, k: u64) -> Integer {
        // A positive quotient that was truncated rounds away from zero.
        self.shr_rounded(k, !self.is_negative())
    }

    /// `self / 2^k`, rounded toward zero, or away from zero when `away`.
    #[inline]
    fn shr_rounded(&self, k: u64, away: bool) -> Integer {
        if let Some(x) = self.small() {
            let (quotient, inexact) = if k < 128 {
                let q = x >> k;
                (q, q << k != x)
            } else {
                (0, x != 0)
            };
            // An inexact shift has `k >= 1`, so the quotient is below `2^127` and the
            // rounding cannot carry out of two limbs.
            let quotient = quotient + u128::from(away && inexact);
            return Integer::from_small(self.is_negative(), quotient);
        }
        done(self.shr_heap(k, away))
    }

    /// [`Integer::shr_rounded`] of a magnitude on the heap, out of line as
    /// [`Integer::add_large`].
    #[inline(never)]
    fn shr_heap(&self, k: u64, away: bool) -> Result<Integer, Error> {
        let (quotient, inexact) = shr_magnitude::<Aborting>(self.limbs(), k)?;
        let quotient = if away && inexact {
            quotient.incremented::<Aborting>()?
        } else {
            quotient
        };
        Ok(Integer::new(self.is_negative(), quotient))
    }

    /// `self` as a `u64`; `None` when it is negative or too large.
    pub fn to_u64(&self) -> Option<u64> {
        match self.0 {
            Small([low, 0]) => Some(low),
            _ => None,
        }
    }

    /// The value as `i64`, when it fits.
    pub fn to_i64(&self) -> Option<i64> {
        match self.0 {
            Small([low, 0]) => i64::try_from(low).ok(),
            // `-2^63 <= -low`: `2^63` casts to `i64::MIN`, which negates to itself.
            SmallNeg([low, 0]) if low <= 1 << 63 => Some((low as i64).wrapping_neg()),
            _ => None,
        }
    }

    /// `(self < 0, little-endian bytes of |self|)`, with no trailing zero byte.
    pub fn to_sign_magnitude_le(&self) -> (bool, Vec<u8>) {
        let limbs = self.limbs();
        // As arrays of eight bytes, which on a little-endian target makes one copy of them
        // all; a loop that extends a vector of bytes checks its capacity at every limb.
        let words: Vec<[u8; 8]> = limbs.iter().map(|limb| limb.to_le_bytes()).collect();
        let mut bytes = words.into_flattened();
        // The top limb is not zero, so the zero bytes to leave out are all in it.
        let zeros = limbs
            .last()
            .map_or(0, |top| top.leading_zeros() as usize / 8);
        bytes.truncate(bytes.len() - zeros);
        (self.is_negative(), bytes)
    }

    /// Inverse of [`Integer::to_sign_magnitude_le`]. Trailing zero bytes are allowed.
    pub fn from_sign_magnitude_le(negative: bool, magnitude: &[u8]) -> Integer {
        let significant_bytes = magnitude
            .iter()
            .rposition(|&byte| byte != 0)
            .map_or(0, |top| top + 1);
        let bytes = &magnitude[..significant_bytes];
        if bytes.len() <= 16 {
            let (low, high) = bytes.split_at(bytes.len().min(8));
            let x = u128::from(word_le(high)) << 64 | u128::from(word_le(low));
            return Integer::from_small(negative, x);
        }
        // At least three limbs, the top one not zero: whole words, then the last bytes.
        let words = bytes.chunks_exact(8);
        let rest = words.remainder();
        let mut limbs = Vec::with_capacity(bytes.len().div_ceil(8));
        limbs.extend(words.map(word_le));
        if !rest.is_empty() {
            limbs.push(word_le(rest));
        }
        Integer(large(negative, limbs))
    }

    /// The non-negative integer whose little-endian 64-bit limbs are `limbs`, taken as
    /// they are, with no bytes in between on any target (the `from_limbs_raw` of #296).
    /// Trailing zero limbs are allowed.
    pub fn from_limbs_le(limbs: &[u64]) -> Integer {
        Integer::new(false, done(SmallLimbs::from_slice::<Aborting>(limbs)))
    }

    /// `self + other`, or [`Error::Alloc`].
    pub fn try_add(&self, other: &Integer) -> Result<Integer, Error> {
        self.add_signed::<Fallible>(other, false)
    }

    /// `self - other`, or [`Error::Alloc`].
    pub fn try_sub(&self, other: &Integer) -> Result<Integer, Error> {
        self.add_signed::<Fallible>(other, true)
    }

    /// `self + other`, or `self - other` when `subtract`, in new limbs.
    #[inline]
    fn add_signed<R: Reserve>(&self, other: &Integer, subtract: bool) -> Result<Integer, Error> {
        let other_negative = other.is_negative() != subtract;
        if let (Some(x), Some(y)) = (self.small(), other.small()) {
            return add_small::<R>(self.is_negative(), x, other_negative, y);
        }
        self.add_large::<R>(other, other_negative)
    }

    /// [`Integer::add_signed`] when a magnitude is on the heap; `other` counts as negative
    /// when `other_negative`. Kept out of line, so that the path of the small numbers stays
    /// short where it is inlined.
    #[inline(never)]
    fn add_large<R: Reserve>(
        &self,
        other: &Integer,
        other_negative: bool,
    ) -> Result<Integer, Error> {
        let (negative, a, b) = (self.is_negative(), self.limbs(), other.limbs());
        if negative == other_negative {
            return Ok(Integer::new(negative, add_magnitudes::<R>(a, b)?));
        }
        Ok(match compare(a, b) {
            (Ordering::Equal, _) => Integer::ZERO,
            (Ordering::Greater, len) => Integer::new(negative, sub_magnitudes::<R>(a, b, len)?),
            (Ordering::Less, len) => Integer::new(other_negative, sub_magnitudes::<R>(b, a, len)?),
        })
    }

    /// `self + other`, or `self - other` when `subtract`, in the limbs of `self` when they
    /// are on the heap and at least as many as those of `other`, and in new limbs when not.
    /// Always inlined: as a call, its result would cross the stack, and the load that
    /// reads it back would wait for the stores of its tag and its limbs.
    #[inline(always)]
    fn add_signed_into<R: Reserve>(
        self,
        other: &Integer,
        subtract: bool,
    ) -> Result<Integer, Error> {
        let other_negative = other.is_negative() != subtract;
        match self.0 {
            Large(limbs) => add_into::<R>(false, limbs, other, other_negative),
            LargeNeg(limbs) => add_into::<R>(true, limbs, other, other_negative),
            // No limbs to lend.
            Small(x) => add_to_small::<R>(false, value(x), other, other_negative),
            SmallNeg(x) => add_to_small::<R>(true, value(x), other, other_negative),
        }
    }
}

/// `(-1)^negative x + (-1)^other_negative |other|`, for `x < 2^128`. It takes `x` as a
/// value, where a temporary `Integer` would go through the stack.
#[inline]
fn add_to_small<R: Reserve>(
    negative: bool,
    x: u128,
    other: &Integer,
    other_negative: bool,
) -> Result<Integer, Error> {
    match other.small() {
        Some(y) => add_small::<R>(negative, x, other_negative, y),
        None => Integer::from_small(negative, x).add_large::<R>(other, other_negative),
    }
}

/// `(-1)^negative m + (-1)^other_negative |other|`, for the magnitude `m` of `limbs`, on
/// the heap: in `limbs` when they are at least as many as those of `other`, and in new
/// limbs when not, or when `|other|` is the larger.
#[inline(never)]
fn add_into<R: Reserve>(
    negative: bool,
    mut limbs: Vec<u64>,
    other: &Integer,
    other_negative: bool,
) -> Result<Integer, Error> {
    let b = other.limbs();
    if limbs.len() >= b.len() {
        if negative == other_negative {
            add_in_place::<R>(&mut limbs, b)?;
            return Ok(Integer(large(negative, limbs)));
        }
        match compare(&limbs, b) {
            (Ordering::Equal, _) => return Ok(Integer::ZERO),
            (Ordering::Greater, len) => {
                // The limbs above `len` are equal on both sides and cancel.
                limbs.truncate(len);
                sub_in_place(&mut limbs, &b[..b.len().min(len)]);
                return Ok(Integer::new(negative, SmallLimbs::from_vec(limbs)));
            }
            // |m| < |other|: the limbs of `other` would have to hold the result.
            (Ordering::Less, _) => {}
        }
    }
    Integer(large(negative, limbs)).add_large::<R>(other, other_negative)
}

impl Integer {
    /// `self * other`, refused when the product could exceed [`MAX_BITS`], as
    /// `Int::checked_mul` refuses it. Equal magnitudes are squared, as `dashu-int` squares
    /// them.
    #[inline]
    pub fn checked_mul(&self, other: &Integer) -> Result<Integer, Error> {
        if let (Some(x), Some(y)) = (self.small(), other.small()) {
            // Below 2^256, far from `MAX_BITS`; a product by zero is zero.
            let negative = self.is_negative() != other.is_negative();
            return mul_small(negative, x, y);
        }
        self.mul_large(other)
    }

    /// `(n1 d2 + n2 d1, d1 d2)`, the sum of the fractions `n1 / d1` and `n2 / d2`,
    /// unreduced, refused as `checked_mul` refuses any of its three products.
    ///
    /// For nonnegative operands whose products go by transforms ([`joins_by_transforms`]),
    /// the products share them ([`ntt::join`]): the numerator and the denominator come
    /// from four forward transforms and two backward ones per prime, where three products
    /// take nine, and the primes run on threads when `parallel` or the transforms are long.
    /// Otherwise the three products are formed one by one, or on threads of the pool when
    /// `parallel`, and the numerator is their sum.
    pub fn fraction_join(
        [n1, d1, n2, d2]: [&Integer; 4],
        parallel: bool,
    ) -> Result<(Integer, Integer), Error> {
        let operands = [n1, d1, n2, d2];
        if operands
            .iter()
            .any(|x| x.is_negative() || x.small().is_some())
            || !joins_by_transforms(operands.map(|x| x.limbs().len()))
        {
            let ((a, b), den) = if parallel {
                crate::threads::join(
                    || crate::threads::join(|| n1.checked_mul(d2), || n2.checked_mul(d1)),
                    || d1.checked_mul(d2),
                )
            } else {
                ((n1.checked_mul(d2), n2.checked_mul(d1)), d1.checked_mul(d2))
            };
            return Ok((a? + b?, den?));
        }
        for (x, y) in [(n1, d2), (n2, d1), (d1, d2)] {
            if x.bit_length()
                .checked_add(y.bit_length())
                .is_none_or(|bits| bits > MAX_BITS)
            {
                return Err(Error::TooLarge);
            }
        }
        let [a, b, c, d] = operands.map(Integer::limbs);
        let den_len = b.len() + d.len();
        let num_len = (a.len() + d.len()).max(c.len() + b.len()).max(den_len) + 1;
        let mut num = zeroed(num_len)?;
        let mut den = zeroed(den_len)?;
        let n = ntt::join_points(num_len);
        let mut scratch = zeroed(ntt::join_scratch_len(num_len, n))?;
        ntt::join(&mut num, &mut den, [a, b, c, d], n, &mut scratch, parallel);
        Ok((
            Integer::new(false, SmallLimbs::from_vec(num)),
            Integer::new(false, SmallLimbs::from_vec(den)),
        ))
    }

    /// The images `(m0 x + m1 y, m2 x + m3 y)` of the vectors `(x, y)` of `vectors` under
    /// the matrix `[[m0, m1], [m2, m3]]` of `entries`, refused as `checked_mul` refuses any
    /// of their products.
    ///
    /// When the entries and the longer component of a vector both reach
    /// [`ntt::MAT2_FROM`] limbs, the four products of the vector share their transforms
    /// ([`ntt::mat2_vector`]): the entries are transformed once for all such vectors, and
    /// each block of a vector takes two forward transforms and two backward ones per prime,
    /// where its four products would take twelve. The other vectors take their four
    /// products one by one.
    pub fn mat2_images<const V: usize>(
        entries: [&Integer; 4],
        vectors: [[&Integer; 2]; V],
    ) -> Result<[[Integer; 2]; V], Error> {
        const ZERO_PAIR: [Integer; 2] = [Integer::ZERO, Integer::ZERO];
        let [m0, m1, m2, m3] = entries;
        let mut images = [ZERO_PAIR; V];
        let a = entries
            .map(|e| e.limbs().len())
            .into_iter()
            .max()
            .unwrap_or(0);
        let long = |[x, y]: [&Integer; 2]| x.limbs().len().max(y.limbs().len());
        let shared = vectors.map(|v| a >= ntt::MAT2_FROM && long(v) >= ntt::MAT2_FROM);
        for ((image, [x, y]), share) in images.iter_mut().zip(vectors).zip(shared) {
            if share {
                for (e, v) in [(m0, x), (m1, y), (m2, x), (m3, y)] {
                    if e.bit_length()
                        .checked_add(v.bit_length())
                        .is_none_or(|bits| bits > MAX_BITS)
                    {
                        return Err(Error::TooLarge);
                    }
                }
            } else {
                *image = [
                    m0.checked_mul(x)? + m1.checked_mul(y)?,
                    m2.checked_mul(x)? + m3.checked_mul(y)?,
                ];
            }
        }
        if !shared.contains(&true) {
            return Ok(images);
        }
        // The products pass the checks of `checked_mul`: each coefficient of a block is a
        // sum of at most `2^25` products of two limbs on either side, as `ntt::BIAS` asks.
        let lens: [usize; V] =
            core::array::from_fn(|i| if shared[i] { long(vectors[i]) } else { 0 });
        let n = ntt::mat2_len(a, &lens);
        let mut scratch = zeroed(ntt::mat2_scratch_len(n))?;
        ntt::mat2_prepare(
            &mut scratch,
            n,
            entries.map(Integer::limbs),
            entries.map(Integer::is_negative),
            false,
        );
        for ((image, [x, y]), share) in images.iter_mut().zip(vectors).zip(shared) {
            if !share {
                continue;
            }
            let len = long([x, y]) + a + 3;
            let (mut r1, mut r2) = (zeroed(len)?, zeroed(len)?);
            let [s1, s2] = ntt::mat2_vector(
                &mut scratch,
                n,
                a,
                [x.limbs(), y.limbs()],
                [x.is_negative(), y.is_negative()],
                [&mut r1, &mut r2],
                false,
            );
            *image = [
                Integer::new(s1, SmallLimbs::from_vec(r1)),
                Integer::new(s2, SmallLimbs::from_vec(r2)),
            ];
        }
        Ok(images)
    }

    /// [`checked_mul`](Integer::checked_mul) when one operand at least has three limbs.
    #[inline(never)]
    fn mul_large(&self, other: &Integer) -> Result<Integer, Error> {
        if self.is_zero() || other.is_zero() {
            return Ok(Integer::ZERO);
        }
        if self
            .bit_length()
            .checked_add(other.bit_length())
            .is_none_or(|bits| bits > MAX_BITS)
        {
            return Err(Error::TooLarge);
        }
        let negative = self.is_negative() != other.is_negative();
        Ok(Integer::new(
            negative,
            mul_magnitudes(self.limbs(), other.limbs())?,
        ))
    }

    /// `self ** exp`, refused when the result could exceed [`MAX_BITS`], as
    /// `Int::checked_pow` refuses it.
    pub fn checked_pow(&self, exp: u64) -> Result<Integer, Error> {
        if exp == 0 {
            return Ok(Integer::ONE);
        }
        let bits = self.bit_length();
        if bits <= 1 {
            // 0, 1 and -1, for any exponent.
            if self.is_negative() && exp % 2 == 0 {
                return Ok(Integer::ONE);
            }
            return self.try_clone();
        }
        // |self| < 2^bits, so the power has at most `bits * exp` bits.
        let Some(power_bits) = bits.checked_mul(exp).filter(|&b| b <= MAX_BITS) else {
            return Err(Error::TooLarge);
        };
        match exp {
            1 => return self.try_clone(),
            // A square, as `dashu-int` computes it.
            2 => return self.checked_mul(self),
            _ => {}
        }
        let negative = self.is_negative() && exp % 2 == 1;
        if power_bits <= 128 {
            // `exp <= 64`, and the power stays inline.
            let x = self.small().unwrap_or_default();
            return Ok(Integer::from_small(negative, x.pow(exp as u32)));
        }
        Ok(Integer::new(negative, pow_magnitude(self.limbs(), exp)?))
    }
}

impl Integer {
    /// Compares `a b` with `c d`, as `Int::cmp_products`. The signs of the factors, and
    /// then their bit lengths, decide most orders; otherwise the two products are formed,
    /// without the size check of [`checked_mul`](Integer::checked_mul), and compared.
    pub fn cmp_products(a: &Integer, b: &Integer, c: &Integer, d: &Integer) -> Ordering {
        let sign = |x: &Integer, y: &Integer| -> i8 {
            if x.is_zero() || y.is_zero() {
                0
            } else if x.is_negative() == y.is_negative() {
                1
            } else {
                -1
            }
        };
        let (left, right) = (sign(a, b), sign(c, d));
        if left != right || left == 0 {
            return left.cmp(&right);
        }
        // Two nonzero products of one sign. `|x y|` has `bits(x) + bits(y) - 1` or
        // `bits(x) + bits(y)` bits, and each sum is at least 2.
        let p = a.bit_length() + b.bit_length();
        let q = c.bit_length() + d.bit_length();
        let magnitudes = if p < q - 1 {
            Ordering::Less
        } else if q < p - 1 {
            Ordering::Greater
        } else {
            cmp_limbs(
                product_magnitude(a, b).limbs(),
                product_magnitude(c, d).limbs(),
            )
        };
        if left < 0 {
            magnitudes.reverse()
        } else {
            magnitudes
        }
    }
}

/// `|x y|`, for nonzero `x` and `y`, without the size check of
/// [`Integer::checked_mul`]; as for the operators, the process ends when its limbs cannot
/// be allocated.
fn product_magnitude(x: &Integer, y: &Integer) -> Integer {
    let product = match (x.small(), y.small()) {
        (Some(u), Some(v)) => mul_small(false, u, v),
        _ => mul_magnitudes(x.limbs(), y.limbs()).map(|m| Integer::new(false, m)),
    };
    product.unwrap_or_else(|_| {
        let limbs = x.limb_bound() + y.limb_bound();
        let layout =
            std::alloc::Layout::array::<u64>(limbs).unwrap_or(std::alloc::Layout::new::<u64>());
        std::alloc::handle_alloc_error(layout)
    })
}

/// `(-1)^negative x y`, for `x` and `y` below `2^128`.
#[inline]
fn mul_small(negative: bool, x: u128, y: u128) -> Result<Integer, Error> {
    if (x | y) >> 64 == 0 {
        // Below 2^128.
        return Ok(Integer::from_small(negative, x * y));
    }
    mul_wide(negative, x, y)
}

/// [`mul_small`] when `x` or `y` has two limbs; the limbs of a product that needs three or
/// four come from [`Fallible`].
#[inline(never)]
fn mul_wide(negative: bool, x: u128, y: u128) -> Result<Integer, Error> {
    let product = mul::mul_dwords(x, y);
    if product[2] | product[3] == 0 {
        return Ok(Integer::from_small(negative, wide(&product[..2])));
    }
    // All four limbs at once, which costs no call to copy them, and the top one off when it
    // is zero: the room is that of four in both cases.
    let mut limbs = Fallible::vec(4)?;
    limbs.extend_from_slice(&product);
    if product[3] == 0 {
        limbs.truncate(3);
    }
    Ok(Integer(large(negative, limbs)))
}

/// Whether [`Integer::fraction_join`] shares the transforms of its products, for operands
/// of these lengths: when the longest is less than twice the shortest, as in the product
/// trees of sums, and the product of the two would go by transforms.
fn joins_by_transforms(lens: [usize; 4]) -> bool {
    let (shortest, longest) = (lens.into_iter().min(), lens.into_iter().max());
    let (Some(shortest), Some(longest)) = (shortest, longest) else {
        return false;
    };
    longest < 2 * shortest && ntt::points_if_faster(longest, shortest, false).is_some()
}

/// `len` zero limbs from [`Fallible`]; nothing is allocated when `len == 0`.
fn zeroed(len: usize) -> Result<Vec<u64>, Error> {
    let mut limbs = Fallible::vec(len)?;
    limbs.resize(len, 0);
    Ok(limbs)
}

/// The number of limbs that hold `bits` bits; `bits <= MAX_BITS = 2^32`, so it fits a
/// `usize` on every target.
fn limbs_for(bits: u64) -> Result<usize, Error> {
    usize::try_from(bits.div_ceil(64)).map_err(|_| Error::TooLarge)
}

/// `|a| |b|`, for magnitudes of which one at least has three limbs, in [`Fallible`]
/// limbs. Each product takes one scratch of the length that [`mul`] asks for, and
/// nothing more.
fn mul_magnitudes(a: &[u64], b: &[u64]) -> Result<SmallLimbs, Error> {
    let (a, b) = if a.len() >= b.len() { (a, b) } else { (b, a) };
    let (an, bn) = (a.len(), b.len());
    let mut product = zeroed(an + bn)?;
    if bn == 1 {
        product[an] = crate::asm::mul_1(&mut product[..an], a, b[0]);
    } else if core::ptr::eq(a, b) || (a[0] == b[0] && a == b) {
        // Two different numbers most often differ in their low limb already, which costs no
        // call to compare them.
        let mut scratch = zeroed(mul::sqr_scratch_len(an))?;
        mul::sqr(&mut product, a, &mut scratch);
    } else {
        let mut scratch = zeroed(mul::mul_scratch_len(an, bn))?;
        mul::mul(&mut product, a, b, &mut scratch);
    }
    Ok(SmallLimbs::from_vec(product))
}

/// Up to this many limbs, with the room of one limb, a power runs in two buffers on the
/// stack and allocates only its result.
const STACK_POWER: usize = 16;

/// `a^exp`, for a magnitude `a >= 2`, `exp >= 2` and a power of more than 128 and at most
/// [`MAX_BITS`] bits, in [`Fallible`] limbs.
///
/// With `a = odd 2^zeros`, the power is `odd^exp 2^(zeros exp)`: the powers of 2 cost a
/// shift at the end. `odd^exp` runs from the top bit of `exp` down, by squares and products
/// by `odd`, in two buffers that take turns as source and destination, with one scratch:
/// no step allocates, and up to [`STACK_POWER`] limbs the buffers are on the stack. As in
/// `dashu-int`, an `odd` of one limb is first raised to `odd^k`, the largest power below
/// `2^64`, and the products by an `odd` of one or two limbs run in place, in one pass over
/// the limbs each.
fn pow_magnitude(a: &[u64], exp: u64) -> Result<SmallLimbs, Error> {
    let zeros = trailing_zeros_of(a).unwrap_or(0);
    let odd_bits = bit_length_of(a) - zeros;
    // At most `bit_length(a) exp <= MAX_BITS` bits, and one limb of room for the top limb
    // of each product.
    let shift = zeros * exp;
    let len = limbs_for(odd_bits * exp + shift)? + 1;
    if len <= STACK_POWER {
        let mut buffers = [[0u64; STACK_POWER]; 2];
        let [x, y] = &mut buffers;
        let (x, y) = (&mut x[..len], &mut y[..len]);
        let (n, in_y) = odd_power(a, zeros, odd_bits, exp, x, y)?;
        let (power, spare) = if in_y { (y, x) } else { (x, y) };
        if shift == 0 {
            return SmallLimbs::from_slice::<Fallible>(&power[..n]);
        }
        let end = shifted_into(&power[..n], spare, shift)?;
        return SmallLimbs::from_slice::<Fallible>(&spare[..end]);
    }
    let (mut x, mut y) = (zeroed(len)?, zeroed(len)?);
    let (n, in_y) = odd_power(a, zeros, odd_bits, exp, &mut x, &mut y)?;
    let (mut power, mut spare) = if in_y { (y, x) } else { (x, y) };
    if shift == 0 {
        power.truncate(n);
        return Ok(SmallLimbs::from_vec(power));
    }
    let end = shifted_into(&power[..n], &mut spare, shift)?;
    spare.truncate(end);
    Ok(SmallLimbs::from_vec(spare))
}

/// Writes `source 2^shift` to `target`, which has room for it, and returns its length.
fn shifted_into(source: &[u64], target: &mut [u64], shift: u64) -> Result<usize, Error> {
    let whole = usize::try_from(shift / 64).map_err(|_| Error::TooLarge)?;
    let part = (shift % 64) as u32;
    let end = whole + source.len();
    target[..whole].fill(0);
    if part == 0 {
        target[whole..end].copy_from_slice(source);
        return Ok(end);
    }
    target[end] = crate::asm::shl_bits(&mut target[whole..end], source, part);
    Ok(end + 1)
}

/// Writes `odd^exp`, where `odd = a / 2^zeros` has `odd_bits` bits, to `x` or `y`, which
/// take turns; returns its length in limbs and whether it ended in `y`.
fn odd_power(
    a: &[u64],
    zeros: u64,
    odd_bits: u64,
    exp: u64,
    x: &mut [u64],
    y: &mut [u64],
) -> Result<(usize, bool), Error> {
    if odd_bits <= 64 {
        pow_of_limb(odd_small(a, zeros) as u64, exp, x, y)
    } else if odd_bits <= 128 {
        pow_of_dword(odd_small(a, zeros), exp, x, y)
    } else {
        let odd = odd_part(a, zeros, odd_bits)?;
        pow_of_limbs(&odd, exp, x, y)
    }
}

/// The odd part `a / 2^zeros` of a magnitude, when it fits two limbs, read in place.
fn odd_small(a: &[u64], zeros: u64) -> u128 {
    // `zeros < bit_length(a)`, so the counts fit a `usize`.
    let (skip, part) = ((zeros / 64) as usize, (zeros % 64) as u32);
    let limb = |i: usize| u128::from(a.get(skip + i).copied().unwrap_or(0));
    let low = (limb(0) | limb(1) << 64) >> part;
    if part == 0 {
        low
    } else {
        // The bits of the third limb that the shift brings below 2^128.
        low | limb(2) << (128 - part)
    }
}

/// The odd part `a / 2^zeros` of a magnitude, which has `odd_bits` bits: `a` itself when
/// `zeros == 0`, new limbs otherwise.
fn odd_part(a: &[u64], zeros: u64, odd_bits: u64) -> Result<Cow<'_, [u64]>, Error> {
    if zeros == 0 {
        return Ok(Cow::Borrowed(a));
    }
    // `zeros < bit_length(a)`, so the counts fit a `usize`.
    let source = &a[(zeros / 64) as usize..];
    let part = (zeros % 64) as u32;
    let mut odd = zeroed(limbs_for(odd_bits)?)?;
    let n = odd.len();
    if part == 0 {
        odd.copy_from_slice(&source[..n]);
    } else if source.len() > n {
        // The bits shifted in from the limb above the last one.
        crate::asm::shr_bits(&mut odd, &source[..n], part);
        odd[n - 1] |= source[n] << (64 - part);
    } else {
        crate::asm::shr_bits(&mut odd, source, part);
    }
    Ok(Cow::Owned(odd))
}

/// For each odd `w < 256`, at index `w / 2`, the largest power `w^k` below `2^64` and its
/// exponent `k`.
const LIFTED: [(u64, u64); 128] = {
    let mut table = [(1, 0); 128];
    let mut i = 1;
    while i < 128 {
        let w = 2 * i as u64 + 1;
        let (mut power, mut k) = (w, 1);
        while let Some(next) = power.checked_mul(w) {
            power = next;
            k += 1;
        }
        table[i] = (power, k);
        i += 1;
    }
    table
};

/// The largest power `w^k` below `2^64` of an odd `w >= 3`, and its exponent `k`: from
/// [`LIFTED`] below 256, where `k` reaches 40, and by at most eight products above.
fn lifted(w: u64) -> (u64, u64) {
    if w < 256 {
        return LIFTED[(w / 2) as usize];
    }
    let (mut power, mut k) = (w, 1);
    while let Some(next) = power.checked_mul(w) {
        power = next;
        k += 1;
    }
    (power, k)
}

/// Writes `w^exp` to `x` or `y`, which take turns, for an odd `w` and `exp >= 2`; returns
/// its length in limbs and whether it ended in `y`. Both have room for every step (see
/// [`pow_magnitude`]).
fn pow_of_limb<'a>(
    w: u64,
    exp: u64,
    x: &'a mut [u64],
    y: &'a mut [u64],
) -> Result<(usize, bool), Error> {
    let (mut x, mut y, mut in_y) = (x, y, false);
    x[0] = 1;
    if w == 1 {
        return Ok((1, false));
    }
    let (lifted, k) = lifted(w);
    let (q, r) = (exp / k, exp % k);
    let mut n = 1;
    if q > 0 {
        x[0] = lifted;
        // The last square, the largest, is that of `lifted^(q / 2)`, of at most
        // `(q / 2) bit_length(lifted)` bits, and the scratch of a square grows with its
        // length. The room of `x` would be a looser bound: it holds the shift of
        // `pow_magnitude` too, and could ask for the scratch of transforms that never run.
        let largest = limbs_for(u64::from(64 - lifted.leading_zeros()) * (q / 2))?;
        let mut scratch = zeroed(mul::sqr_scratch_len(largest))?;
        for i in (0..63 - q.leading_zeros()).rev() {
            mul::sqr(&mut y[..2 * n], &x[..n], &mut scratch);
            n = 2 * n - usize::from(y[2 * n - 1] == 0);
            core::mem::swap(&mut x, &mut y);
            in_y = !in_y;
            if q >> i & 1 == 1 {
                let top = crate::asm::mul_1_in(&mut x[..n], lifted);
                if top != 0 {
                    x[n] = top;
                    n += 1;
                }
            }
        }
    }
    if r > 0 {
        // `w^r < 2^64`, since `r < k`.
        let top = crate::asm::mul_1_in(&mut x[..n], w.pow(r as u32));
        if top != 0 {
            x[n] = top;
            n += 1;
        }
    }
    Ok((n, in_y))
}

/// Writes `w^exp` to `x` or `y`, which take turns, for `w` of two limbs and `exp >= 2`;
/// returns its length in limbs and whether it ended in `y`. Both have room for every step
/// (see [`pow_magnitude`]).
fn pow_of_dword<'a>(
    w: u128,
    exp: u64,
    x: &'a mut [u64],
    y: &'a mut [u64],
) -> Result<(usize, bool), Error> {
    let (mut x, mut y, mut in_y) = (x, y, false);
    // The last square, the largest, is that of `w^(exp / 2)`, of at most
    // `(exp / 2) bit_length(w)` bits (see `pow_of_limb`).
    let largest = limbs_for(u64::from(128 - w.leading_zeros()) * (exp / 2))?;
    let mut scratch = zeroed(mul::sqr_scratch_len(largest))?;
    x[..2].copy_from_slice(&pair(w));
    let mut n = 2;
    for i in (0..63 - exp.leading_zeros()).rev() {
        mul::sqr(&mut y[..2 * n], &x[..n], &mut scratch);
        n = 2 * n - usize::from(y[2 * n - 1] == 0);
        core::mem::swap(&mut x, &mut y);
        in_y = !in_y;
        if exp >> i & 1 == 1 {
            // `w >= 2^64`, so the product has one limb or two more.
            let top = mul::mul_dword_in(&mut x[..n], w);
            x[n..n + 2].copy_from_slice(&pair(top));
            n += 2 - usize::from(x[n + 1] == 0);
        }
    }
    Ok((n, in_y))
}

/// Writes `odd^exp` to `x` or `y`, which take turns, for `odd` of three limbs or more,
/// the top one not zero, and `exp >= 2`; returns its length in limbs and whether it ended
/// in `y`. Both have room for every step (see [`pow_magnitude`]).
fn pow_of_limbs<'a>(
    odd: &[u64],
    exp: u64,
    x: &'a mut [u64],
    y: &'a mut [u64],
) -> Result<(usize, bool), Error> {
    let (mut x, mut y, mut in_y) = (x, y, false);
    let m = odd.len();
    let bits = bit_length_of(odd);
    // The largest square is that of `odd^(exp / 2)`, and the largest product by `odd` that
    // of `odd^(exp - 1)`, of at most `bits (exp / 2)` and `bits (exp - 1)` bits; both
    // scratches grow with the length of the longer operand (see `pow_of_limb`).
    let need = mul::sqr_scratch_len(limbs_for(bits * (exp / 2))?)
        .max(mul::mul_scratch_len(limbs_for(bits * (exp - 1))?, m));
    let mut scratch = zeroed(need)?;
    x[..m].copy_from_slice(odd);
    let mut n = m;
    for i in (0..63 - exp.leading_zeros()).rev() {
        mul::sqr(&mut y[..2 * n], &x[..n], &mut scratch);
        n = 2 * n - usize::from(y[2 * n - 1] == 0);
        core::mem::swap(&mut x, &mut y);
        in_y = !in_y;
        if exp >> i & 1 == 1 {
            mul::mul(&mut y[..n + m], &x[..n], odd, &mut scratch);
            n = n + m - usize::from(y[n + m - 1] == 0);
            core::mem::swap(&mut x, &mut y);
            in_y = !in_y;
        }
    }
    Ok((n, in_y))
}

// ---------------------------------------------------------------------------
// Division (#300)
// ---------------------------------------------------------------------------

/// Up to this many limbs together, the quotient, the remainder and the work of a division
/// live in one buffer on the stack; up to [`STACK_DIVISION`], [`STACK_DIVISION_LARGE`] and
/// then [`STACK_DIVISION_HUGE`], in larger ones. Past that, each takes a vector of its own,
/// and the vectors of the quotient and of the remainder become the results. Zeroing a larger
/// buffer costs less than the allocations it saves, but more than the division of a few
/// limbs that a smaller one serves.
const STACK_DIVISION_SHORT: usize = 8;
/// See [`STACK_DIVISION_SHORT`].
const STACK_DIVISION: usize = 32;
/// See [`STACK_DIVISION_SHORT`].
const STACK_DIVISION_LARGE: usize = 256;
/// See [`STACK_DIVISION_SHORT`].
const STACK_DIVISION_HUGE: usize = 512;

/// `len` zero limbs, for the work of a division: the operations that use it return no
/// `Result`, and a failed allocation ends the process, as [`Aborting`] does.
fn zeros(len: usize) -> Vec<u64> {
    vec![0; len]
}

/// [`div_magnitudes`] in `buffer`, which holds the quotient, the remainder and the work.
fn div_in(
    buffer: &mut [u64],
    a: &[u64],
    d: &[u64],
    work: usize,
    remainder: bool,
) -> (SmallLimbs, Option<SmallLimbs>, bool) {
    let (q, rest) = buffer.split_at_mut(a.len() - d.len() + 1);
    let (r, rest) = rest.split_at_mut(d.len());
    div::div_qr(q, r, a, d, &mut rest[..work]);
    let exact = r.iter().all(|&limb| limb == 0);
    let rest = remainder.then(|| done(SmallLimbs::from_slice::<Aborting>(r)));
    (done(SmallLimbs::from_slice::<Aborting>(q)), rest, exact)
}

/// The magnitudes of `trunc(a / d)` and `a mod d`, for magnitudes `a` and `d >= 1` without
/// trailing zero limbs, the remainder only when `remainder`; and whether `d` divides `a`.
fn div_magnitudes(a: &[u64], d: &[u64], remainder: bool) -> (SmallLimbs, Option<SmallLimbs>, bool) {
    debug_assert!(!d.is_empty());
    if cmp_limbs(a, d) == Ordering::Less {
        let rest = remainder.then(|| done(SmallLimbs::from_slice::<Aborting>(a)));
        return (SmallLimbs::inline(0), rest, a.is_empty());
    }
    let (nn, dn) = (a.len(), d.len());
    let (qn, wn) = (nn - dn + 1, div::div_qr_work_len(nn, d));
    let total = qn + dn + wn;
    if total <= STACK_DIVISION_SHORT {
        return div_in(&mut [0; STACK_DIVISION_SHORT], a, d, wn, remainder);
    }
    if total <= STACK_DIVISION {
        return div_in(&mut [0; STACK_DIVISION], a, d, wn, remainder);
    }
    if total <= STACK_DIVISION_LARGE {
        return div_in(&mut [0; STACK_DIVISION_LARGE], a, d, wn, remainder);
    }
    if total <= STACK_DIVISION_HUGE {
        return div_in(&mut [0; STACK_DIVISION_HUGE], a, d, wn, remainder);
    }
    let (mut q, mut r, mut work) = (zeros(qn), zeros(dn), zeros(wn));
    div::div_qr(&mut q, &mut r, a, d, &mut work);
    let exact = r.iter().all(|&limb| limb == 0);
    let rest = remainder.then(|| SmallLimbs::from_vec(r));
    (SmallLimbs::from_vec(q), rest, exact)
}

/// The magnitude of `a / d`, for magnitudes `a >= d >= 1` without trailing zero limbs, `d`
/// dividing `a`, in buffers as [`div_magnitudes`] takes them.
fn div_exact_magnitudes(a: &[u64], d: &[u64]) -> SmallLimbs {
    let (qn, wn) = (a.len() - d.len() + 1, div::div_exact_work_len(a, d));
    let exact_in = |buffer: &mut [u64]| {
        let (q, work) = buffer.split_at_mut(qn);
        div::div_exact(q, a, d, &mut work[..wn]);
        done(SmallLimbs::from_slice::<Aborting>(q))
    };
    if qn + wn <= STACK_DIVISION_SHORT {
        return exact_in(&mut [0; STACK_DIVISION_SHORT]);
    }
    if qn + wn <= STACK_DIVISION {
        return exact_in(&mut [0; STACK_DIVISION]);
    }
    if qn + wn <= STACK_DIVISION_LARGE {
        return exact_in(&mut [0; STACK_DIVISION_LARGE]);
    }
    if qn + wn <= STACK_DIVISION_HUGE {
        return exact_in(&mut [0; STACK_DIVISION_HUGE]);
    }
    let (mut q, mut work) = (zeros(qn), zeros(wn));
    div::div_exact(&mut q, a, d, &mut work);
    SmallLimbs::from_vec(q)
}

impl Integer {
    /// The magnitudes of `trunc(self / d)` and of the remainder, for `d != 0`, when both
    /// operands are below `2^128`.
    #[inline]
    fn divide_small(&self, d: &Integer) -> Option<(u128, u128)> {
        match (self.small(), d.small()) {
            (Some(x), Some(y)) => Some(div::divrem_dwords(x, y)),
            _ => None,
        }
    }

    /// `|d| - r`, for the magnitude `r` of a remainder by `d`, `0 < r < |d|`.
    fn complement(d: &Integer, r: &SmallLimbs) -> SmallLimbs {
        let r: &[u64] = match r {
            Inline(x) => trimmed(x),
            Heap(limbs) => limbs,
        };
        let (_, len) = compare(d.limbs(), r);
        done(sub_magnitudes::<Aborting>(d.limbs(), r, len))
    }

    /// `floor(self / d)`, as Python's `self // d`. `None` when `d == 0`.
    pub fn div_floor(&self, d: &Integer) -> Option<Integer> {
        if d.is_zero() {
            return None;
        }
        let negative = self.is_negative() != d.is_negative();
        if let Some((q, r)) = self.divide_small(d) {
            // As below; a quotient with a remainder is below `2^127`.
            let q = q + u128::from(negative && r != 0);
            return Some(Integer::from_small(negative, q));
        }
        let (q, _, exact) = div_magnitudes(self.limbs(), d.limbs(), false);
        // A negative quotient that is not exact rounds away from zero.
        let q = if negative && !exact {
            done(q.incremented::<Aborting>())
        } else {
            q
        };
        Some(Integer::new(negative, q))
    }

    /// `ceil(self / d)`, as Python's `-((-self) // d)`. `None` when `d == 0`.
    pub fn div_ceil(&self, d: &Integer) -> Option<Integer> {
        if d.is_zero() {
            return None;
        }
        let negative = self.is_negative() != d.is_negative();
        if let Some((q, r)) = self.divide_small(d) {
            // As below; a quotient with a remainder is below `2^127`.
            let q = q + u128::from(!negative && r != 0);
            return Some(Integer::from_small(negative, q));
        }
        let (q, _, exact) = div_magnitudes(self.limbs(), d.limbs(), false);
        // A positive quotient that is not exact rounds away from zero.
        let q = if !negative && !exact {
            done(q.incremented::<Aborting>())
        } else {
            q
        };
        Some(Integer::new(negative, q))
    }

    /// `(floor(self / d), ceil(self / d))` from a single division. `None` when `d == 0`.
    pub fn div_floor_ceil(&self, d: &Integer) -> Option<(Integer, Integer)> {
        if d.is_zero() {
            return None;
        }
        let negative = self.is_negative() != d.is_negative();
        let (q, exact) = match self.divide_small(d) {
            Some((q, r)) => (Integer::from_small(negative, q), r == 0),
            None => {
                let (q, _, exact) = div_magnitudes(self.limbs(), d.limbs(), false);
                (Integer::new(negative, q), exact)
            }
        };
        if exact {
            return Some((q.clone(), q));
        }
        // The two differ by one: the truncated quotient is the ceiling of a negative
        // quotient and the floor of a positive one.
        Some(if negative {
            (q.clone() - Integer::ONE, q)
        } else {
            (q.clone(), q + Integer::ONE)
        })
    }

    /// `(self // d, self % d)`, as Python's `divmod(self, d)`: the remainder has the sign
    /// of `d`. `None` when `d == 0`.
    pub fn divmod_floor(&self, d: &Integer) -> Option<(Integer, Integer)> {
        if d.is_zero() {
            return None;
        }
        let negative = self.is_negative() != d.is_negative();
        if let (Some(x), Some(y)) = (self.small(), d.small()) {
            let (mut q, mut r) = div::divrem_dwords(x, y);
            if negative && r != 0 {
                // As below; a quotient with a remainder is below `2^127`.
                (q, r) = (q + 1, y - r);
            }
            return Some((
                Integer::from_small(negative, q),
                Integer::from_small(d.is_negative(), r),
            ));
        }
        let (q, r, exact) = div_magnitudes(self.limbs(), d.limbs(), true);
        let r = r.unwrap_or(SmallLimbs::inline(0));
        if negative && !exact {
            // `self = -(q + 1) d + (d - r)`, in the signs of `d`.
            let q = done(q.incremented::<Aborting>());
            let r = Integer::complement(d, &r);
            return Some((Integer::new(true, q), Integer::new(d.is_negative(), r)));
        }
        Some((Integer::new(negative, q), Integer::new(d.is_negative(), r)))
    }

    /// `self / d` when `d` divides `self`. `None` when `d == 0`. When `d` does not divide
    /// `self`, the result has no meaning, as `Int`'s says nothing of it either; a debug
    /// build checks the division.
    pub fn div_exact(&self, d: &Integer) -> Option<Integer> {
        if d.is_zero() {
            return None;
        }
        let negative = self.is_negative() != d.is_negative();
        let q = if let Some((q, _)) = self.divide_small(d) {
            Integer::from_small(negative, q)
        } else {
            let (a, b) = (self.limbs(), d.limbs());
            if a.len() < b.len() {
                Integer::ZERO
            } else {
                Integer::new(negative, div_exact_magnitudes(a, b))
            }
        };
        debug_assert!(
            q.checked_mul(d).ok().as_ref() == Some(self),
            "div_exact on a non-multiple"
        );
        Some(q)
    }
}

impl Integer {
    /// The non-negative greatest common divisor, as `math.gcd` (`gcd(0, 0) == 0`).
    pub fn gcd(&self, other: &Integer) -> Integer {
        if let (Some(x), Some(y)) = (self.small(), other.small()) {
            return Integer::from_small(false, gcd::gcd_u128(x, y));
        }
        if self.is_zero() {
            return other.abs();
        }
        if other.is_zero() {
            return self.abs();
        }
        match gcd::gcd(self.limbs(), other.limbs()) {
            Gcd::Small(g) => Integer::from_small(false, g),
            Gcd::Large(g) => Integer::new(false, SmallLimbs::from_vec(g)),
        }
    }

    /// `pow(self, exp, modulus)`, as Python's three-argument `pow` with `exp >= 0` and
    /// `modulus > 0`: the result lies in `[0, modulus)`. `None` for a negative `exp` or a
    /// non-positive `modulus`.
    pub fn pow_mod(&self, exp: &Integer, modulus: &Integer) -> Option<Integer> {
        if exp.is_negative() || !modulus.is_positive() {
            return None;
        }
        if *modulus == Integer::ONE {
            return Some(Integer::ZERO);
        }
        if exp.is_zero() {
            return Some(Integer::ONE);
        }
        let (_, base) = self.divmod_floor(modulus)?;
        if base.is_zero() {
            return Some(Integer::ZERO);
        }
        let x = modpow::pow_mod(base.limbs(), exp.limbs(), modulus.limbs());
        Some(Integer::new(false, SmallLimbs::from_vec(x)))
    }

    /// Decimal digits, with a leading `-` when negative, as `Int::to_decimal` and Python's
    /// `str(int)`.
    pub fn to_decimal(&self) -> String {
        radix::to_radix(self.limbs(), self.is_negative(), 10)
    }

    /// Digits in `radix` (2 to 36), letters in upper case, with a leading `-` when
    /// negative, as `Int::to_radix_upper`; `None` for any other radix.
    pub fn to_radix_upper(&self, radix: u8) -> Option<String> {
        (2..=36)
            .contains(&radix)
            .then(|| radix::to_radix(self.limbs(), self.is_negative(), u32::from(radix)))
    }

    /// Parses a non-empty string of ASCII decimal digits (no sign, no separators), as
    /// `Int::from_decimal_digits`.
    pub fn from_decimal_digits(digits: &str) -> Option<Integer> {
        let digits = digits.as_bytes();
        if digits.len() <= radix::DECIMAL_CHUNK {
            return radix::small_decimal(digits).map(|v| Integer::from_limbs_le(&[v]));
        }
        radix::from_decimal_digits(digits)
            .map(|limbs| Integer::new(false, SmallLimbs::from_vec(limbs)))
    }

    /// `floor(sqrt(self))`, as `math.isqrt`. `None` when `self < 0`.
    pub fn isqrt(&self) -> Option<Integer> {
        if self.is_negative() {
            return None;
        }
        if let Some(x) = self.small() {
            return Some(Integer::from_small(false, root::sqrt_u128(x)));
        }
        let limbs = self.limbs();
        if limbs.len() <= 4 {
            return Some(Integer::from_small(false, root::sqrt_4(limbs)));
        }
        let (s, _) = root::sqrt(limbs, false);
        Some(Integer::new(false, SmallLimbs::from_vec(s)))
    }

    /// `floor(self^(1/k))`, as `Int::iroot_floor`. `None` when `self < 0` or `k == 0`.
    ///
    /// # Panics
    ///
    /// When a power of Newton's iteration would exceed [`MAX_BITS`], which takes `self`
    /// within `k` bits of it.
    pub fn iroot_floor(&self, k: u64) -> Option<Integer> {
        if self.is_negative() || k == 0 {
            return None;
        }
        let bits = self.bit_length();
        if k == 1 || bits <= 1 {
            return Some(self.clone());
        }
        if k >= bits {
            // 2 <= self < 2^bits <= 2^k, so the root lies in [1, 2).
            return Some(Integer::ONE);
        }
        if k == 2 {
            return self.isqrt();
        }
        if let Some(x) = self.small() {
            // k < bits <= 128.
            return Some(Integer::from_small(false, root::root_u128(x, k as u32)));
        }
        Some(root::nth_root(self, k))
    }
}

impl Ord for Integer {
    #[inline]
    fn cmp(&self, other: &Integer) -> Ordering {
        match (&self.0, &other.0) {
            (Small(x), Small(y)) => value(*x).cmp(&value(*y)),
            (Large(a), Large(b)) => cmp_limbs(a, b),
            // A larger magnitude is a smaller negative number.
            (SmallNeg(x), SmallNeg(y)) => value(*y).cmp(&value(*x)),
            (LargeNeg(a), LargeNeg(b)) => cmp_limbs(b, a),
            // Integers of different kinds: every negative number is below zero, and every
            // magnitude inline is below every magnitude on the heap.
            _ => self.rank().cmp(&other.rank()),
        }
    }
}

impl PartialOrd for Integer {
    #[inline]
    fn partial_cmp(&self, other: &Integer) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

macro_rules! from_primitive {
    ($($t:ty),*) => {$(
        impl From<$t> for Integer {
            #[inline]
            fn from(v: $t) -> Integer {
                let v = i128::from(v);
                Integer::from_small(v < 0, v.unsigned_abs())
            }
        }
    )*};
}
from_primitive!(i32, i64, u32, u64, i128);

impl Add<&Integer> for &Integer {
    type Output = Integer;
    #[inline]
    fn add(self, rhs: &Integer) -> Integer {
        done(self.add_signed::<Aborting>(rhs, false))
    }
}

impl Add<&Integer> for Integer {
    type Output = Integer;
    #[inline]
    fn add(self, rhs: &Integer) -> Integer {
        done(self.add_signed_into::<Aborting>(rhs, false))
    }
}

impl Add<Integer> for &Integer {
    type Output = Integer;
    #[inline]
    fn add(self, rhs: Integer) -> Integer {
        rhs + self
    }
}

impl Add<Integer> for Integer {
    type Output = Integer;
    #[inline]
    fn add(self, rhs: Integer) -> Integer {
        // The sum goes in the limbs of the longer operand.
        if self.limb_bound() >= rhs.limb_bound() {
            self + &rhs
        } else {
            rhs + &self
        }
    }
}

impl Sub<&Integer> for &Integer {
    type Output = Integer;
    #[inline]
    fn sub(self, rhs: &Integer) -> Integer {
        done(self.add_signed::<Aborting>(rhs, true))
    }
}

impl Sub<&Integer> for Integer {
    type Output = Integer;
    #[inline]
    fn sub(self, rhs: &Integer) -> Integer {
        done(self.add_signed_into::<Aborting>(rhs, true))
    }
}

impl Sub<Integer> for &Integer {
    type Output = Integer;
    #[inline]
    fn sub(self, rhs: Integer) -> Integer {
        // a - b = -(b - a), in the limbs of b.
        -(rhs - self)
    }
}

impl Sub<Integer> for Integer {
    type Output = Integer;
    #[inline]
    fn sub(self, rhs: Integer) -> Integer {
        if self.limb_bound() >= rhs.limb_bound() {
            self - &rhs
        } else {
            -(rhs - &self)
        }
    }
}

impl Neg for Integer {
    type Output = Integer;
    #[inline]
    fn neg(self) -> Integer {
        Integer(match self.0 {
            Small([0, 0]) => Small([0, 0]),
            Small(x) => SmallNeg(x),
            SmallNeg(x) => Small(x),
            Large(limbs) => LargeNeg(limbs),
            LargeNeg(limbs) => Large(limbs),
        })
    }
}

impl Neg for &Integer {
    type Output = Integer;
    #[inline]
    fn neg(self) -> Integer {
        -self.clone()
    }
}

#[cfg(test)]
mod tests {
    use core::cmp::Ordering;
    use std::hash::{BuildHasher, RandomState};

    use super::{
        Fallible, Integer, Large, LargeNeg, MAX_BITS, Reserve, SHORT_SHIFT, Small, SmallNeg,
        compare, decrement, increment,
    };
    use crate::Error;

    /// SplitMix64, for reproducible limbs.
    struct SplitMix64(u64);

    impl SplitMix64 {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        }
    }

    #[test]
    fn fraction_joins_match_their_three_products() {
        // Operands of about 2,000 limbs make products of about 4,000, which go by transforms
        // (#299) and share them; 9 and 100 limbs take Karatsuba and Toom-3; operands of
        // unequal lengths, negative, zero and small ones take the three products. Each on
        // one thread and on the pool. Miri, which interprets each step, takes the short ones.
        let mut state = 0x2994_u64;
        let mut limbs = |n: usize| -> Vec<u64> {
            (0..n)
                .map(|_| {
                    state = state
                        .wrapping_mul(6_364_136_223_846_793_005)
                        .wrapping_add(1_442_695_040_888_963_407);
                    state ^ (state >> 31)
                })
                .collect()
        };
        let shapes: &[[usize; 4]] = if cfg!(miri) {
            &[[9, 9, 8, 10], [3, 40, 4, 41]]
        } else {
            &[
                [9, 9, 8, 10],
                [100, 101, 99, 100],
                [3, 40, 4, 41],
                [2_000, 2_001, 1_999, 2_000],
            ]
        };
        let mut cases: Vec<[Integer; 4]> = shapes
            .iter()
            .map(|lens| lens.map(|n| Integer::from_limbs_le(&limbs(n))))
            .collect();
        let big = Integer::from_limbs_le(&limbs(if cfg!(miri) { 9 } else { 2_000 }));
        cases.push([-big.clone(), big.clone(), big.clone(), big.clone()]);
        cases.push([Integer::ZERO, big.clone(), big.clone(), big.clone()]);
        cases.push([Integer::from(7_i64), big.clone(), big.clone(), big.clone()]);
        let ones = Integer::from_limbs_le(&vec![u64::MAX; if cfg!(miri) { 9 } else { 2_000 }]);
        cases.push([ones.clone(), ones.clone(), ones.clone(), ones]);
        for [n1, d1, n2, d2] in &cases {
            let num = &n1.checked_mul(d2).unwrap() + &n2.checked_mul(d1).unwrap();
            let den = d1.checked_mul(d2).unwrap();
            for parallel in [false, true] {
                let joined = Integer::fraction_join([n1, d1, n2, d2], parallel).unwrap();
                assert_eq!(joined, (num.clone(), den.clone()), "{parallel}");
            }
        }
    }

    #[test]
    fn matrix_images_match_their_products() {
        // Entries and vectors on both sides of MAT2_FROM, every sign, zero and small
        // components and entries, one vector, two and four that share the transforms of the
        // entries; against the four products of each vector. Miri takes the short ones.
        let mut state = 0x349_u64;
        let mut limbs = |n: usize| -> Vec<u64> {
            (0..n)
                .map(|_| {
                    state = state
                        .wrapping_mul(6_364_136_223_846_793_005)
                        .wrapping_add(1_442_695_040_888_963_407);
                    state ^ (state >> 29)
                })
                .collect()
        };
        let by_products = |m: &[Integer; 4], [x, y]: [&Integer; 2]| {
            [
                m[0].checked_mul(x).unwrap() + m[1].checked_mul(y).unwrap(),
                m[2].checked_mul(x).unwrap() + m[3].checked_mul(y).unwrap(),
            ]
        };
        let shapes: &[([usize; 4], [usize; 2])] = if cfg!(miri) {
            &[
                ([9, 8, 9, 3], [20, 9]),
                ([2, 2, 2, 2], [9, 9]),
                ([9, 9, 9, 9], [1, 2]),
            ]
        } else {
            &[
                ([9, 8, 9, 3], [20, 9]),
                ([600, 599, 600, 598], [2_400, 2_399]),
                ([600, 599, 600, 598], [100, 3]),
                ([1_000, 0, 0, 1_000], [700, 5_000]),
                ([2_100, 2_000, 2_099, 2_050], [8_400, 8_399]),
                ([5_000, 4_999, 5_000, 4_998], [5_001, 5_000]),
            ]
        };
        for &(lens, [lx, ly]) in shapes {
            let m = lens.map(|n| Integer::from_limbs_le(&limbs(n)));
            let (x, y) = (
                Integer::from_limbs_le(&limbs(lx)),
                Integer::from_limbs_le(&limbs(ly)),
            );
            for signs in [0_u32, 0b10_0110, 0b01_1001, 0b11_1111, 0b00_0101] {
                let m: [Integer; 4] = core::array::from_fn(|i| {
                    if signs >> i & 1 == 1 {
                        -m[i].clone()
                    } else {
                        m[i].clone()
                    }
                });
                let x = if signs >> 4 & 1 == 1 {
                    -x.clone()
                } else {
                    x.clone()
                };
                let y = if signs >> 5 & 1 == 1 {
                    -y.clone()
                } else {
                    y.clone()
                };
                let entries = [&m[0], &m[1], &m[2], &m[3]];
                let seven = Integer::from(-7_i64);
                let vectors = [
                    [&x, &y],
                    [&y, &x],
                    [&Integer::ZERO, &seven],
                    [&x, &Integer::ZERO],
                ];
                let images = Integer::mat2_images(entries, vectors).unwrap();
                for (image, v) in images.iter().zip(vectors) {
                    assert_eq!(
                        image,
                        &by_products(&m, v),
                        "{lens:?}, {lx}, {ly}, {signs:06b}"
                    );
                }
                let [one] = Integer::mat2_images(entries, [[&x, &y]]).unwrap();
                assert_eq!(one, by_products(&m, [&x, &y]));
            }
        }
    }

    #[test]
    fn small_magnitudes_stay_inline_and_large_ones_are_normalized() {
        assert_eq!(Integer::from_limbs_le(&[]), Integer::ZERO);
        assert_eq!(Integer::from_limbs_le(&[0, 0, 0, 0]).0, Small([0, 0]));
        assert_eq!(Integer::from_limbs_le(&[5, 0, 0]).0, Small([5, 0]));
        assert_eq!(Integer::from_limbs_le(&[1, 2, 0, 0]).0, Small([1, 2]));
        assert_eq!(
            Integer::from_limbs_le(&[1, 2, 3, 0]).0,
            Large(vec![1, 2, 3])
        );
        let ones = vec![0x0101_0101_0101_0101, 0x0101_0101_0101_0101, 1];
        assert_eq!(
            Integer::from_sign_magnitude_le(false, &[1; 17]).0,
            Large(ones.clone())
        );
        assert_eq!(
            Integer::from_sign_magnitude_le(true, &[1; 17]).0,
            LargeNeg(ones)
        );
        assert_eq!(Integer::from(-5_i64).0, SmallNeg([5, 0]));
        let zero = Integer::from_sign_magnitude_le(true, &[0; 20]);
        assert_eq!(zero, Integer::ZERO);
        assert!(!zero.is_negative() && !(-Integer::ZERO).is_negative());
        // A difference of heap numbers comes back inline when it is small, by reference
        // and in place.
        let (big, high) = (
            Integer::from_limbs_le(&[7, 0, 1]),
            Integer::from_limbs_le(&[0, 0, 1]),
        );
        assert_eq!((&big - &high).0, Small([7, 0]));
        assert_eq!((big.clone() - &high).0, Small([7, 0]));
        assert_eq!((&high - &big).0, SmallNeg([7, 0]));
        assert_eq!(big.clone() - big.clone(), Integer::ZERO);
        // 2^192 - (2^128 + 1) = 2^192 - 2^128 - 1 keeps three limbs.
        assert_eq!(
            (Integer::from_limbs_le(&[0, 0, 0, 1]) - Integer::from_limbs_le(&[1, 0, 1])).0,
            Large(vec![u64::MAX, u64::MAX, u64::MAX - 1])
        );
        // Carries out of two inline limbs, and of a full heap vector.
        let top = Integer::from_limbs_le(&[u64::MAX, u64::MAX]);
        assert_eq!((&top + &Integer::ONE).0, Large(vec![0, 0, 1]));
        assert_eq!((-&top - &Integer::ONE).0, LargeNeg(vec![0, 0, 1]));
        let full = Integer::from_limbs_le(&[u64::MAX; 3]);
        assert_eq!((full + &Integer::ONE).0, Large(vec![0, 0, 0, 1]));
    }

    /// `(-1)^negative |x| y`, by a doubling and at most a sum for each bit of `y`.
    fn by_doublings(negative: bool, x: &Integer, y: u128) -> Integer {
        let x = if x.is_negative() { -x } else { x.clone() };
        let mut sum = Integer::ZERO;
        for i in (0..128 - y.leading_zeros()).rev() {
            sum = &sum + &sum;
            if y >> i & 1 == 1 {
                sum = &sum + &x;
            }
        }
        if negative { -sum } else { sum }
    }

    #[test]
    fn shifts_of_every_short_length_match_doublings() {
        let mut rng = SplitMix64(0x521);
        for n in 0..=SHORT_SHIFT + 2 {
            for top in [1, u64::MAX, 1 << 63, rng.next() | 1] {
                let mut limbs: Vec<u64> = (0..n).map(|_| rng.next()).collect();
                if let Some(last) = limbs.last_mut() {
                    *last = top;
                }
                let x = Integer::from_limbs_le(&limbs);
                let mut doubled = x.clone();
                for k in 0..if cfg!(miri) { 3 } else { 260 } {
                    assert_eq!(x.checked_shl(k), Ok(doubled.clone()), "{limbs:x?} by {k}");
                    assert_eq!((-&x).checked_shl(k), Ok(-&doubled), "-{limbs:x?} by {k}");
                    doubled = &doubled + &doubled;
                }
            }
        }
    }

    #[test]
    fn products_of_two_limbs_match_doublings() {
        let mut rng = SplitMix64(0x522);
        let mut lengths = [0; 5];
        for bits in (1..=128_u32).step_by(if cfg!(miri) { 31 } else { 1 }) {
            for other in (1..=128_u32).step_by(if cfg!(miri) { 31 } else { 3 }) {
                let mut draw = |bits: u32| {
                    let x = u128::from(rng.next()) << 64 | u128::from(rng.next());
                    (x | 1 << 127) >> (128 - bits)
                };
                let (x, y) = (draw(bits), draw(other));
                let (a, b) = (Integer::from_small(false, x), Integer::from_small(true, y));
                let product = a.checked_mul(&b).unwrap();
                assert_eq!(product, by_doublings(true, &a, y), "{x:#x} by {y:#x}");
                assert_eq!(
                    b.checked_mul(&b).unwrap(),
                    by_doublings(false, &b, y),
                    "{y:#x}^2"
                );
                lengths[product.limbs().len()] += 1;
            }
        }
        assert!(lengths[1..].iter().all(|&count| count > 0), "{lengths:?}");
        let ones = Integer::from_small(false, u128::MAX);
        assert_eq!(
            ones.checked_mul(&ones).unwrap().0,
            Large(vec![1, 0, u64::MAX - 1, u64::MAX])
        );
        // Every limb of a product of two powers of 2 is zero but one.
        for (i, j) in [(64, 0), (64, 64), (127, 64), (127, 127), (100, 28)] {
            let (x, y) = (1_u128 << i, 1_u128 << j);
            let product = Integer::from_small(false, x)
                .checked_mul(&Integer::from_small(false, y))
                .unwrap();
            assert_eq!(
                product,
                by_doublings(false, &Integer::from_small(false, x), y)
            );
        }
    }

    #[test]
    fn integers_of_different_kinds_are_ordered_by_sign_then_size() {
        let ascending = [
            -Integer::from_limbs_le(&[0, 0, 2]),
            -Integer::from_limbs_le(&[5, 0, 1]),
            Integer::from(-7_i64),
            Integer::from(-1_i64),
            Integer::ZERO,
            Integer::ONE,
            Integer::from_limbs_le(&[u64::MAX, u64::MAX]),
            Integer::from_limbs_le(&[0, 0, 1]),
            Integer::from_limbs_le(&[0, 0, 0, 1]),
        ];
        for (i, x) in ascending.iter().enumerate() {
            for (j, y) in ascending.iter().enumerate() {
                assert_eq!(x.cmp(y), i.cmp(&j), "{x:?} against {y:?}");
            }
        }
    }

    #[test]
    fn equal_values_hash_equally() {
        let state = RandomState::new();
        let minus_five = [
            Integer::from(-5_i64),
            -Integer::from_limbs_le(&[5, 0, 0]),
            Integer::from_sign_magnitude_le(true, &[5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
            &Integer::from_limbs_le(&[2, 0, 1]) - &Integer::from_limbs_le(&[7, 0, 1]),
            Integer::from_limbs_le(&[2, 0, 1]) - Integer::from_limbs_le(&[7, 0, 1]),
            Integer::from(-10_i64).shr_ceil(1),
            Integer::from(-9_i64).shr_floor(1),
        ];
        for x in &minus_five {
            assert_eq!(x, &minus_five[0]);
            assert_eq!(state.hash_one(x), state.hash_one(&minus_five[0]));
        }
        let zeros = [
            Integer::ZERO,
            -Integer::ZERO,
            Integer::from(-1_i64).shr_ceil(5),
            Integer::from_limbs_le(&[0; 5]),
            Integer::from_limbs_le(&[1, 2, 3]) - Integer::from_limbs_le(&[1, 2, 3]),
        ];
        for x in &zeros {
            assert_eq!(x, &Integer::ZERO);
            assert_eq!(state.hash_one(x), state.hash_one(Integer::ZERO));
        }
    }

    #[test]
    fn compare_gives_the_order_and_the_limbs_that_differ() {
        assert_eq!(compare(&[], &[]), (Ordering::Equal, 0));
        assert_eq!(compare(&[1, 2, 3], &[1, 2, 3]), (Ordering::Equal, 0));
        assert_eq!(compare(&[5, 2, 3], &[1, 2, 3]), (Ordering::Greater, 1));
        assert_eq!(compare(&[0, 3, 3], &[9, 2, 3]), (Ordering::Greater, 2));
        assert_eq!(compare(&[9, 2, 3], &[0, 3, 3]), (Ordering::Less, 2));
        assert_eq!(compare(&[1, 2], &[1, 2, 3]), (Ordering::Less, 3));
    }

    #[test]
    fn carries_and_borrows_run_through_the_limbs() {
        let mut ones = [u64::MAX; 3];
        assert_eq!(increment(&mut ones), 1);
        assert_eq!(ones, [0; 3]);
        assert_eq!(decrement(&mut ones), 1);
        assert_eq!(ones, [u64::MAX; 3]);
        let mut x = [0, 5];
        assert_eq!(decrement(&mut x), 0);
        assert_eq!(x, [u64::MAX, 4]);
        assert_eq!(increment(&mut x), 0);
        assert_eq!(x, [0, 5]);
        assert_eq!(increment(&mut []), 1);
        assert_eq!(decrement(&mut []), 1);
    }

    /// Where the heap limbs of `x` start, if it has any.
    fn heap_at(x: &Integer) -> Option<*const u64> {
        match &x.0 {
            Large(limbs) | LargeNeg(limbs) => Some(limbs.as_ptr()),
            Small(_) | SmallNeg(_) => None,
        }
    }

    #[test]
    fn owned_operands_lend_their_limbs() {
        let a = Integer::from_limbs_le(&[1, 2, 3, 4]);
        let at = heap_at(&a);
        assert!(at.is_some());
        let b = a + &Integer::from(-1_i64);
        assert_eq!(heap_at(&b), at);
        let c = &Integer::from(10_i64) + b;
        assert_eq!(heap_at(&c), at);
        let d = Integer::from(10_i64) - c;
        assert_eq!(heap_at(&d), at);
        assert_eq!(d, -Integer::from_limbs_le(&[0, 2, 3, 4]));
        let e = Integer::from(-7_i64) + d;
        assert_eq!(heap_at(&e), at);
        let f = &Integer::from_limbs_le(&[9, 9, 9, 9, 9]) - e;
        assert_ne!(
            heap_at(&f),
            at,
            "the shorter operand cannot hold the result"
        );
        // Cancelling to a small value drops the limbs.
        let g = Integer::from_limbs_le(&[5, 6, 7]) - &Integer::from_limbs_le(&[1, 6, 7]);
        assert_eq!(g.0, Small([4, 0]));
    }

    #[test]
    fn failures_are_reported() {
        assert_eq!(Fallible::vec(usize::MAX), Err(Error::Alloc));
        assert_eq!(Integer::ONE.checked_shl(MAX_BITS), Err(Error::TooLarge));
        assert_eq!(
            Integer::from(-3_i64).checked_shl(MAX_BITS - 1),
            Err(Error::TooLarge)
        );
        assert_eq!(
            Integer::from(1_i64).checked_shl(u64::MAX),
            Err(Error::TooLarge)
        );
        assert_eq!(Integer::ZERO.checked_shl(u64::MAX), Ok(Integer::ZERO));
    }
}
