//! Closed dyadic intervals with outward rounding, bit for bit as
//! `ceexp.compute.interval_ops`.
//!
//! A [`BinInterval`] `{ lo, hi, bits }` encloses every real `x` with
//! `lo * 2^-bits <= x <= hi * 2^-bits`. Lower bounds round toward `-inf` and upper
//! bounds toward `+inf`; every intermediate value is an exact integer, and floating
//! point is never used. Each function follows its Python twin step by step, checks
//! included, so both return the same enclosure (not merely two valid ones) and reject
//! the same arguments with the same kind of error.
//!
//! Integer parameters (`bits`, shifts, root degrees, exponents, digit counts) are
//! `i64`, standing for Python ints that fit in 64 bits. Amounts derived from them are
//! computed in `i128`, where they cannot overflow.

use crate::KernelError;
use crate::bigint::Int;

const NEGATIVE_SHIFT: KernelError = KernelError::InvalidArgument("negative shift count");
const DIVISION_BY_ZERO: KernelError =
    KernelError::DivisionByZero("division by zero in interval arithmetic");

/// The closed interval `[lo * 2^-bits, hi * 2^-bits]`, with `lo <= hi`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BinInterval {
    lo: Int,
    hi: Int,
    bits: u64,
}

impl BinInterval {
    /// Checks `bits >= 0`, then `lo <= hi`, as the Python constructor does.
    pub fn new(lo: Int, hi: Int, bits: i64) -> Result<Self, KernelError> {
        Self::with_bits(lo, hi, bits.into())
    }

    pub(crate) fn with_bits(lo: Int, hi: Int, bits: i128) -> Result<Self, KernelError> {
        if bits < 0 {
            return Err(KernelError::InvalidArgument("bits must be non-negative"));
        }
        if lo > hi {
            return Err(KernelError::InvalidArgument("invalid interval: lo > hi"));
        }
        let bits = u64::try_from(bits).map_err(|_| KernelError::TooLarge)?;
        Ok(Self { lo, hi, bits })
    }

    /// Scaled lower bound.
    pub fn lo(&self) -> &Int {
        &self.lo
    }

    /// Scaled upper bound.
    pub fn hi(&self) -> &Int {
        &self.hi
    }

    /// Number of fractional bits.
    pub fn bits(&self) -> u64 {
        self.bits
    }

    /// `(lo, hi, bits)`.
    pub fn into_parts(self) -> (Int, Int, u64) {
        (self.lo, self.hi, self.bits)
    }

    /// `hi - lo`, in units of `2^-bits`.
    pub fn width_ulps(&self) -> Int {
        &self.hi - &self.lo
    }

    /// Whether `lo <= 0 <= hi`.
    pub fn contains_zero(&self) -> bool {
        !self.lo.is_positive() && !self.hi.is_negative()
    }

    pub(crate) fn own_bits(&self) -> i128 {
        i128::from(self.bits)
    }
}

/// `x << s`, as Python's `<<`: a negative count is an error, and `0 << s` is `0`.
pub(crate) fn shl(x: &Int, s: i128) -> Result<Int, KernelError> {
    if s < 0 {
        return Err(NEGATIVE_SHIFT);
    }
    if x.is_zero() {
        return Ok(Int::ZERO);
    }
    x.checked_shl(u64::try_from(s).map_err(|_| KernelError::TooLarge)?)
        .map_err(KernelError::from)
}

/// A right-shift count. Every count at least as large as the operand's bit length
/// gives the same result, so clamping a huge count is exact.
fn right_count(s: i128) -> Result<u64, KernelError> {
    if s < 0 {
        return Err(NEGATIVE_SHIFT);
    }
    Ok(u64::try_from(s).unwrap_or(u64::MAX))
}

/// `floor(x / 2^s)` for `s >= 0`.
pub(crate) fn shr_floor(x: &Int, s: i128) -> Result<Int, KernelError> {
    Ok(x.shr_floor(right_count(s)?))
}

/// `ceil(x / 2^s)` for `s >= 0`.
pub(crate) fn shr_ceil(x: &Int, s: i128) -> Result<Int, KernelError> {
    Ok(x.shr_ceil(right_count(s)?))
}

/// Where an interval lies with respect to zero.
#[derive(Clone, Copy)]
enum Side {
    /// `lo >= 0`.
    NonNegative,
    /// `hi <= 0 < -lo`.
    NonPositive,
    /// `lo < 0 < hi`.
    Straddling,
}

fn side(iv: &BinInterval) -> Side {
    if !iv.lo.is_negative() {
        Side::NonNegative
    } else if !iv.hi.is_positive() {
        Side::NonPositive
    } else {
        Side::Straddling
    }
}

/// The least and the greatest of the endpoint products `a.lo b.lo`, `a.lo b.hi`,
/// `a.hi b.lo` and `a.hi b.hi`, which Python takes with `min` and `max`.
///
/// The sides of zero on which the intervals lie tell which products can be extreme,
/// so two products are formed, or four when both intervals straddle zero. The product
/// of the two endpoints of largest magnitude is always among them, so a product too
/// large for the native limit is refused exactly when one of the four would be.
fn product_bounds(a: &BinInterval, b: &BinInterval) -> Result<(Int, Int), KernelError> {
    use Side::{NonNegative as Pos, NonPositive as Neg, Straddling as Mix};
    let (al, ah, bl, bh) = (&a.lo, &a.hi, &b.lo, &b.hi);
    Ok(match (side(a), side(b)) {
        (Pos, Pos) => (al.checked_mul(bl)?, ah.checked_mul(bh)?),
        (Pos, Neg) => (ah.checked_mul(bl)?, al.checked_mul(bh)?),
        (Pos, Mix) => (ah.checked_mul(bl)?, ah.checked_mul(bh)?),
        (Neg, Pos) => (al.checked_mul(bh)?, ah.checked_mul(bl)?),
        (Neg, Neg) => (ah.checked_mul(bh)?, al.checked_mul(bl)?),
        (Neg, Mix) => (al.checked_mul(bh)?, al.checked_mul(bl)?),
        (Mix, Pos) => (al.checked_mul(bh)?, ah.checked_mul(bh)?),
        (Mix, Neg) => (ah.checked_mul(bl)?, al.checked_mul(bl)?),
        (Mix, Mix) => (
            core::cmp::min(al.checked_mul(bh)?, ah.checked_mul(bl)?),
            core::cmp::max(al.checked_mul(bl)?, ah.checked_mul(bh)?),
        ),
    })
}

/// `floor(n / 2^shift)` for `shift >= 0`.
pub fn rshift_floor(n: &Int, shift: i64) -> Result<Int, KernelError> {
    if shift < 0 {
        return Err(KernelError::InvalidArgument("shift must be non-negative"));
    }
    shr_floor(n, shift.into())
}

/// `ceil(n / 2^shift)` for `shift >= 0`.
pub fn rshift_ceil(n: &Int, shift: i64) -> Result<Int, KernelError> {
    if shift < 0 {
        return Err(KernelError::InvalidArgument("shift must be non-negative"));
    }
    shr_ceil(n, shift.into())
}

/// `floor(num / den)` for `den != 0`.
pub fn div_floor(num: &Int, den: &Int) -> Result<Int, KernelError> {
    num.div_floor(den).ok_or(DIVISION_BY_ZERO)
}

/// `ceil(num / den)` for `den != 0`.
pub fn div_ceil(num: &Int, den: &Int) -> Result<Int, KernelError> {
    num.div_ceil(den).ok_or(DIVISION_BY_ZERO)
}

fn check_root_arguments(n: &Int, k: i64) -> Result<u64, KernelError> {
    if n.is_negative() {
        return Err(KernelError::InvalidArgument("iroot_floor requires n >= 0"));
    }
    if k < 1 {
        return Err(KernelError::InvalidArgument("root degree k must be >= 1"));
    }
    Ok(k.unsigned_abs())
}

/// `floor(n^(1/k))` for `n >= 0` and `k >= 1`.
pub fn iroot_floor(n: &Int, k: i64) -> Result<Int, KernelError> {
    let k = check_root_arguments(n, k)?;
    n.iroot_floor(k)
        .ok_or(KernelError::InvalidArgument("iroot_floor requires n >= 0"))
}

/// `ceil(n^(1/k))` for `n >= 0` and `k >= 1`.
pub fn iroot_ceil(n: &Int, k: i64) -> Result<Int, KernelError> {
    check_root_arguments(n, k)?;
    if n.is_zero() {
        return Ok(Int::ZERO);
    }
    // For n >= 1, c = ceil(n^(1/k)) satisfies (c - 1)^k < n <= c^k, that is
    // (c - 1)^k <= n - 1 < c^k, so c = floor((n - 1)^(1/k)) + 1. Python computes the
    // same integer as `r if r**k == n else r + 1`, with r = floor(n^(1/k)).
    Ok(iroot_floor(&(n - &Int::ONE), k)? + Int::ONE)
}

pub(crate) fn from_int(n: &Int, bits: i128) -> Result<BinInterval, KernelError> {
    let scaled = shl(n, bits)?;
    BinInterval::with_bits(scaled.clone(), scaled, bits)
}

/// Exact enclosure of the integer `n`.
pub fn iv_from_int(n: &Int, bits: i64) -> Result<BinInterval, KernelError> {
    from_int(n, bits.into())
}

/// Enclosure of `num / den`.
pub fn iv_from_rational(num: &Int, den: &Int, bits: i64) -> Result<BinInterval, KernelError> {
    if den.is_zero() {
        return Err(KernelError::DivisionByZero("denominator must be non-zero"));
    }
    let bits = i128::from(bits);
    let scaled = shl(num, bits)?;
    let (scaled, den) = if den.is_negative() {
        (-scaled, -den)
    } else {
        (scaled, den.clone())
    };
    let (lo, hi) = scaled.div_floor_ceil(&den).ok_or(DIVISION_BY_ZERO)?;
    BinInterval::with_bits(lo, hi, bits)
}

pub(crate) fn rescale(iv: &BinInterval, bits: i128) -> Result<BinInterval, KernelError> {
    let own = iv.own_bits();
    if bits == own {
        return Ok(iv.clone());
    }
    if bits > own {
        let d = bits - own;
        return BinInterval::with_bits(shl(&iv.lo, d)?, shl(&iv.hi, d)?, bits);
    }
    let d = own - bits;
    BinInterval::with_bits(shr_floor(&iv.lo, d)?, shr_ceil(&iv.hi, d)?, bits)
}

/// Outward rescaling to `bits` fractional bits.
pub fn iv_rescale(iv: &BinInterval, bits: i64) -> Result<BinInterval, KernelError> {
    rescale(iv, bits.into())
}

/// `[-hi, -lo]`.
pub fn iv_neg(iv: &BinInterval) -> BinInterval {
    BinInterval {
        lo: -&iv.hi,
        hi: -&iv.lo,
        bits: iv.bits,
    }
}

/// Exact enclosure of `|x|`.
pub fn iv_abs(iv: &BinInterval) -> BinInterval {
    if !iv.lo.is_negative() {
        return iv.clone();
    }
    if !iv.hi.is_positive() {
        return iv_neg(iv);
    }
    BinInterval {
        lo: Int::ZERO,
        hi: core::cmp::max(-&iv.lo, iv.hi.clone()),
        bits: iv.bits,
    }
}

pub(crate) fn add(
    a: &BinInterval,
    b: &BinInterval,
    bits: i128,
) -> Result<BinInterval, KernelError> {
    let a = rescale(a, bits)?;
    let b = rescale(b, bits)?;
    BinInterval::with_bits(a.lo + b.lo, a.hi + b.hi, bits)
}

/// `a + b` at precision `bits`.
pub fn iv_add(a: &BinInterval, b: &BinInterval, bits: i64) -> Result<BinInterval, KernelError> {
    add(a, b, bits.into())
}

pub(crate) fn sub(
    a: &BinInterval,
    b: &BinInterval,
    bits: i128,
) -> Result<BinInterval, KernelError> {
    let a = rescale(a, bits)?;
    let b = rescale(b, bits)?;
    BinInterval::with_bits(a.lo - b.hi, a.hi - b.lo, bits)
}

/// `a - b` at precision `bits`.
pub fn iv_sub(a: &BinInterval, b: &BinInterval, bits: i64) -> Result<BinInterval, KernelError> {
    sub(a, b, bits.into())
}

pub(crate) fn mul(
    a: &BinInterval,
    b: &BinInterval,
    bits: i128,
) -> Result<BinInterval, KernelError> {
    let (p_lo, p_hi) = product_bounds(a, b)?;
    let total = a.own_bits() + b.own_bits();
    if total >= bits {
        let s = total - bits;
        return BinInterval::with_bits(shr_floor(&p_lo, s)?, shr_ceil(&p_hi, s)?, bits);
    }
    let s = bits - total;
    BinInterval::with_bits(shl(&p_lo, s)?, shl(&p_hi, s)?, bits)
}

/// `a * b` at precision `bits`.
pub fn iv_mul(a: &BinInterval, b: &BinInterval, bits: i64) -> Result<BinInterval, KernelError> {
    mul(a, b, bits.into())
}

pub(crate) fn div(
    a: &BinInterval,
    b: &BinInterval,
    bits: i128,
) -> Result<BinInterval, KernelError> {
    if b.contains_zero() {
        return Err(KernelError::DivisionByZero(
            "interval divisor contains zero",
        ));
    }
    // The value is (a_scaled / b_scaled) * 2^(b.bits - a.bits); scale it by 2^bits.
    let net = bits + b.own_bits() - a.own_bits();
    let (a_lo, a_hi, d_lo, d_hi) = if net >= 0 {
        (
            shl(&a.lo, net)?,
            shl(&a.hi, net)?,
            b.lo.clone(),
            b.hi.clone(),
        )
    } else {
        (
            a.lo.clone(),
            a.hi.clone(),
            shl(&b.lo, -net)?,
            shl(&b.hi, -net)?,
        )
    };
    // Python takes the least floor and the greatest ceiling of the four quotients
    // a_x / d_y. Floor and ceiling are monotone, so these are the floor of the least
    // quotient and the ceiling of the greatest, and the signs tell which quotients
    // those are. 0 is not in [d_lo, d_hi], so d_lo and d_hi have one sign. A quotient
    // a / d grows with a when d > 0 and falls with it when d < 0; it grows with d when
    // a < 0 and falls (or stays 0) when a >= 0, since its derivative in d is -a / d^2.
    let ((lo_num, lo_den), (hi_num, hi_den)) = if d_lo.is_positive() {
        (
            (&a_lo, if a_lo.is_negative() { &d_lo } else { &d_hi }),
            (&a_hi, if a_hi.is_negative() { &d_hi } else { &d_lo }),
        )
    } else {
        (
            (&a_hi, if a_hi.is_negative() { &d_lo } else { &d_hi }),
            (&a_lo, if a_lo.is_negative() { &d_hi } else { &d_lo }),
        )
    };
    let lo = lo_num.div_floor(lo_den).ok_or(DIVISION_BY_ZERO)?;
    let hi = hi_num.div_ceil(hi_den).ok_or(DIVISION_BY_ZERO)?;
    BinInterval::with_bits(lo, hi, bits)
}

/// `a / b` at precision `bits`; `b` must not contain zero.
pub fn iv_div(a: &BinInterval, b: &BinInterval, bits: i64) -> Result<BinInterval, KernelError> {
    div(a, b, bits.into())
}

/// `a / d` for a positive integer `d`.
pub fn iv_div_pos_int(a: &BinInterval, d: &Int) -> Result<BinInterval, KernelError> {
    if !d.is_positive() {
        return Err(KernelError::InvalidArgument("d must be positive"));
    }
    BinInterval::with_bits(div_floor(&a.lo, d)?, div_ceil(&a.hi, d)?, a.own_bits())
}

pub(crate) fn sqrt(a: &BinInterval, bits: i128) -> Result<BinInterval, KernelError> {
    if a.lo.is_negative() {
        return Err(KernelError::InvalidArgument(
            "sqrt of interval containing negative values",
        ));
    }
    let s = 2 * bits - a.own_bits();
    let (s_lo, s_hi) = if s >= 0 {
        (shl(&a.lo, s)?, shl(&a.hi, s)?)
    } else {
        (shr_floor(&a.lo, -s)?, shr_ceil(&a.hi, -s)?)
    };
    BinInterval::with_bits(iroot_floor(&s_lo, 2)?, iroot_ceil(&s_hi, 2)?, bits)
}

/// `sqrt(a)` at precision `bits`, for `a >= 0`.
pub fn iv_sqrt(a: &BinInterval, bits: i64) -> Result<BinInterval, KernelError> {
    sqrt(a, bits.into())
}

/// The real `n`-th root of `a` at precision `bits` (`n >= 1`; `a >= 0` when `n` is even).
pub fn iv_nth_root(a: &BinInterval, n: i64, bits: i64) -> Result<BinInterval, KernelError> {
    if n < 1 {
        return Err(KernelError::InvalidArgument("root degree n must be >= 1"));
    }
    let bits = i128::from(bits);
    if n == 1 {
        return rescale(a, bits);
    }
    if n == 2 {
        return sqrt(a, bits);
    }
    if n % 2 == 0 && a.lo.is_negative() {
        return Err(KernelError::InvalidArgument(
            "even root of interval containing negative values",
        ));
    }
    let shift = i128::from(n) * bits - a.own_bits();
    let root_signed = |val: &Int, upper: bool| -> Result<Int, KernelError> {
        if val.is_zero() {
            return Ok(Int::ZERO);
        }
        let neg = val.is_negative();
        let mag = val.abs();
        let scaled = if shift >= 0 {
            shl(&mag, shift)?
        } else {
            // For a negative value, the upper bound has the smaller magnitude.
            let need_ceil = if neg { !upper } else { upper };
            if need_ceil {
                shr_ceil(&mag, -shift)?
            } else {
                shr_floor(&mag, -shift)?
            }
        };
        if neg {
            let r = if upper {
                iroot_floor(&scaled, n)?
            } else {
                iroot_ceil(&scaled, n)?
            };
            return Ok(-r);
        }
        if upper {
            iroot_ceil(&scaled, n)
        } else {
            iroot_floor(&scaled, n)
        }
    };
    BinInterval::with_bits(root_signed(&a.lo, false)?, root_signed(&a.hi, true)?, bits)
}

fn pow_int(a: &BinInterval, exp: i128, bits: i128) -> Result<BinInterval, KernelError> {
    if exp == 0 {
        return from_int(&Int::ONE, bits);
    }
    if exp < 0 {
        let pos = pow_int(a, -exp, bits + 16)?;
        return div(&from_int(&Int::ONE, bits + 16)?, &pos, bits);
    }
    // Work with extra guard bits to avoid intermediate rounding drift.
    let exp_bits = i128::from(128 - exp.leading_zeros());
    let work_bits = bits + exp_bits + 16;
    let base = if exp % 2 == 0 && a.contains_zero() {
        let mag = core::cmp::max(-&a.lo, a.hi.clone());
        BinInterval::with_bits(Int::ZERO, mag, a.own_bits())?
    } else {
        a.clone()
    };
    let mut cur = rescale(&base, work_bits)?;
    for _ in 0..exp.trailing_zeros() {
        cur = mul(&cur, &cur, work_bits)?;
    }
    let mut e = exp >> exp.trailing_zeros();
    let mut acc = cur.clone();
    while e > 1 {
        e >>= 1;
        cur = mul(&cur, &cur, work_bits)?;
        if e & 1 == 1 {
            acc = mul(&acc, &cur, work_bits)?;
        }
    }
    rescale(&acc, bits)
}

/// `a^exp` at precision `bits`, by binary powering with 16 guard bits.
pub fn iv_pow_int(a: &BinInterval, exp: i64, bits: i64) -> Result<BinInterval, KernelError> {
    pow_int(a, exp.into(), bits.into())
}

/// `scaled * 10^-digits` as a decimal string, as `_format_scaled_decimal`.
fn format_scaled_decimal(scaled: &Int, digits: usize) -> String {
    let text = scaled.to_decimal();
    if digits == 0 {
        return text;
    }
    let (sign, s) = text.split_at(usize::from(scaled.is_negative()));
    let mut out = String::with_capacity(sign.len() + s.len().max(digits + 1) + 1);
    out.push_str(sign);
    let (whole, places) = s.split_at(s.len().saturating_sub(digits));
    out.push_str(if whole.is_empty() { "0" } else { whole });
    out.push('.');
    out.extend(std::iter::repeat_n('0', digits - places.len()));
    out.push_str(places);
    out
}

/// The endpoints of an interval times `10^digits`, as `lo / 2^shift` and
/// `hi / 2^shift`, as `_scaled_endpoints` (#433).
///
/// `10^digits / 2^bits` is `5^digits / 2^(bits - digits)`: the power of two of
/// `10^digits` cancels against the denominator, so `5^digits`, of 2.32 bits per
/// place instead of 3.32, is the only factor, and from `bits <= digits` on the
/// scaled endpoints are integers (`shift` 0). `hi` is `lo` plus the width of the
/// interval times `5^digits`, a short product for the narrow intervals of a
/// refinement.
struct Scaled {
    lo: Int,
    hi: Int,
    shift: u64,
    places: usize,
}

impl Scaled {
    fn new(iv: &BinInterval, digits: i64) -> Result<Scaled, KernelError> {
        if digits < 0 {
            return Err(KernelError::InvalidArgument("digits must be non-negative"));
        }
        let places = usize::try_from(digits).map_err(|_| KernelError::TooLarge)?;
        let d = digits.unsigned_abs();
        let five = Int::from(5u32).checked_pow(d)?;
        let lo = iv.lo.checked_mul(&five)?;
        let hi = &lo + &(&iv.hi - &iv.lo).checked_mul(&five)?;
        if let Some(shift) = iv.bits.checked_sub(d) {
            return Ok(Scaled {
                lo,
                hi,
                shift,
                places,
            });
        }
        let up = d - iv.bits;
        Ok(Scaled {
            lo: lo.checked_shl(up)?,
            hi: hi.checked_shl(up)?,
            shift: 0,
            places,
        })
    }

    /// Both endpoints rounded under `rounding`, which agree when every real between them rounds to
    /// the same decimal.
    fn rounded(&self, rounding: Rounding) -> Result<(Int, Int), KernelError> {
        Ok(match rounding {
            Rounding::Truncate => self.truncated(),
            Rounding::Floor => (self.lo.shr_floor(self.shift), self.hi.shr_floor(self.shift)),
            Rounding::Ceil => (self.lo.shr_ceil(self.shift), self.hi.shr_ceil(self.shift)),
            // The scaled endpoints are integers when `shift` is 0.
            Rounding::Nearest if self.shift == 0 => (self.lo.clone(), self.hi.clone()),
            // Half-up: floor(m / 2^shift + 1/2) = floor((m + 2^(shift - 1)) / 2^shift).
            Rounding::Nearest => {
                let half = Int::ONE.checked_shl(self.shift - 1)?;
                let up = |v: &Int| (v + &half).shr_floor(self.shift);
                (up(&self.lo), up(&self.hi))
            }
        })
    }

    /// Both endpoints truncated toward zero, as [`iv_to_decimal_bounds`] returns them.
    fn truncated(&self) -> (Int, Int) {
        if !self.lo.is_negative() {
            (self.lo.shr_floor(self.shift), self.hi.shr_floor(self.shift))
        } else if !self.hi.is_positive() {
            // Negative values truncate toward zero: ceil(x * 10^digits).
            (self.lo.shr_ceil(self.shift), self.hi.shr_ceil(self.shift))
        } else {
            // Across zero: the floor of the negative `lo` and the ceiling of the
            // positive `hi`, which never agree.
            (self.lo.shr_floor(self.shift), self.hi.shr_ceil(self.shift))
        }
    }

    /// The texts of two scaled endpoints and whether they agree, formatted once
    /// when they do.
    fn texts(&self, lo: &Int, hi: &Int) -> (String, String, bool) {
        let lo_text = format_scaled_decimal(lo, self.places);
        if lo == hi {
            return (lo_text.clone(), lo_text, true);
        }
        let hi_text = format_scaled_decimal(hi, self.places);
        (lo_text, hi_text, false)
    }
}

/// The endpoints of `iv` truncated toward zero at `digits` places, and whether
/// they agree (then every real in `iv` has those digits), as
/// `iv_to_decimal_bounds`: the floor of both when `iv.lo >= 0`, the ceiling of
/// both when `iv.hi <= 0`. These texts are digits, not an enclosure: `[1/8, 1/8]`
/// at two places gives `0.12` twice, while `[0.12, 0.13]` holds it (the floor of
/// `iv.lo` and the ceiling of `iv.hi`, from [`iv_to_decimal_enclosure`]). When
/// `iv.lo < 0 < iv.hi`, the texts are that floor and that ceiling, which enclose
/// `iv`, and they never agree.
pub fn iv_to_decimal_bounds(
    iv: &BinInterval,
    digits: i64,
) -> Result<(String, String, bool), KernelError> {
    iv_to_decimal_rounded(iv, digits, Rounding::Truncate)
}

/// The smallest interval of decimals with `digits` places that holds `iv`, as
/// `iv_to_decimal_enclosure`: the floor of `iv.lo` and the ceiling of `iv.hi`, so
/// every real `x` of `iv` satisfies `lo <= x <= hi` whatever the signs, and no
/// closer pair of decimals with `digits` places does. `[1/8, 1/8]` at two places
/// gives `0.12` and `0.13`, `[-1/8, -1/8]` gives `-0.13` and `-0.12`. The texts of
/// [`iv_to_decimal_bounds`], truncated toward zero, are digits, not bounds.
pub fn iv_to_decimal_enclosure(
    iv: &BinInterval,
    digits: i64,
) -> Result<(String, String), KernelError> {
    let s = Scaled::new(iv, digits)?;
    let (lo, hi, _) = s.texts(&s.lo.shr_floor(s.shift), &s.hi.shr_ceil(s.shift));
    Ok((lo, hi))
}

/// Rounding modes of [`iv_to_decimal_rounded`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Rounding {
    /// Toward zero.
    Truncate,
    /// Toward `-inf`.
    Floor,
    /// Toward `+inf`.
    Ceil,
    /// Half-up to the nearest decimal: a tie goes toward `+inf`.
    Nearest,
}

impl Rounding {
    /// The mode named `truncate`, `floor`, `ceil` or `nearest`, as in Python.
    pub fn from_name(name: &str) -> Option<Rounding> {
        match name {
            "truncate" => Some(Rounding::Truncate),
            "floor" => Some(Rounding::Floor),
            "ceil" => Some(Rounding::Ceil),
            "nearest" => Some(Rounding::Nearest),
            _ => None,
        }
    }
}

/// Each endpoint of `iv` rounded at `digits` places under `rounding`, and
/// whether they agree, as `iv_to_decimal_rounded`.
pub fn iv_to_decimal_rounded(
    iv: &BinInterval,
    digits: i64,
    rounding: Rounding,
) -> Result<(String, String, bool), KernelError> {
    let s = Scaled::new(iv, digits)?;
    let (lo, hi) = s.rounded(rounding)?;
    Ok(s.texts(&lo, &hi))
}

/// The text of [`iv_to_decimal_rounded`] when both endpoints round to it, else `None`.
pub fn iv_to_certified_decimal(
    iv: &BinInterval,
    digits: i64,
    rounding: Rounding,
) -> Result<Option<String>, KernelError> {
    let s = Scaled::new(iv, digits)?;
    let (lo, hi) = s.rounded(rounding)?;
    Ok((lo == hi).then(|| format_scaled_decimal(&lo, s.places)))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn int(v: i64) -> Int {
        Int::from(v)
    }

    fn iv(lo: i64, hi: i64, bits: i64) -> BinInterval {
        BinInterval::new(int(lo), int(hi), bits).unwrap()
    }

    fn pow2(k: u64) -> Int {
        Int::ONE.checked_shl(k).unwrap()
    }

    fn mul_int(a: &Int, b: &Int) -> Int {
        a.checked_mul(b).unwrap()
    }

    /// Exact oracle: does the rational `num / den` (with `den > 0`) lie in `iv`?
    /// `lo / 2^bits <= num / den <= hi / 2^bits`, cross-multiplied.
    fn encloses(iv: &BinInterval, num: &Int, den: &Int) -> bool {
        let scaled = num.checked_shl(iv.bits()).unwrap();
        mul_int(iv.lo(), den) <= scaled && scaled <= mul_int(iv.hi(), den)
    }

    #[test]
    fn constructor_and_errors() {
        assert!(BinInterval::new(int(2), int(1), 0).is_err());
        assert_eq!(
            BinInterval::new(int(2), int(1), -1),
            Err(KernelError::InvalidArgument("bits must be non-negative"))
        );
        assert_eq!(
            div_floor(&int(1), &Int::ZERO),
            Err(KernelError::DivisionByZero(
                "division by zero in interval arithmetic"
            ))
        );
        assert!(matches!(
            iv_div(&iv(1, 2, 0), &iv(-1, 1, 0), 8),
            Err(KernelError::DivisionByZero(_))
        ));
        // Python checks the divisor before the precision.
        assert!(matches!(
            iv_div(&iv(1, 2, 0), &iv(-1, 1, 0), -8),
            Err(KernelError::DivisionByZero(_))
        ));
        assert!(matches!(
            iv_from_rational(&int(1), &int(0), -4),
            Err(KernelError::DivisionByZero(_))
        ));
        assert!(iv_sqrt(&iv(-1, 1, 0), 8).is_err());
        assert!(iv_nth_root(&iv(-1, 1, 0), 4, 8).is_err());
        assert!(iv_nth_root(&iv(1, 1, 0), 0, 8).is_err());
        assert!(iv_div_pos_int(&iv(1, 1, 0), &int(0)).is_err());
        assert!(iv_from_int(&int(3), -1).is_err());
        assert!(iv_from_int(&int(0), -1).is_err());
        assert!(iv_rescale(&iv(1, 2, 3), -1).is_err());
        assert!(rshift_floor(&int(5), -1).is_err());
        assert!(iroot_floor(&int(-1), 2).is_err());
        assert!(iroot_ceil(&int(4), 0).is_err());
        assert!(iv_to_decimal_bounds(&iv(1, 1, 0), -1).is_err());
        // 0 << s is 0 for any s, as in Python.
        assert_eq!(
            iv_from_int(&int(0), i64::MAX).unwrap().bits(),
            i64::MAX as u64
        );
        assert_eq!(iv_from_int(&int(1), i64::MAX), Err(KernelError::TooLarge));
        assert_eq!(rshift_floor(&int(-5), i64::MAX), Ok(int(-1)));
        assert_eq!(rshift_ceil(&int(5), i64::MAX), Ok(int(1)));
    }

    #[test]
    fn integer_roots_match_their_definition() {
        for n in 0i64..=600 {
            for k in 1i64..6 {
                let f = iroot_floor(&int(n), k).unwrap();
                let c = iroot_ceil(&int(n), k).unwrap();
                let ku = k as u64;
                // floor: f^k <= n < (f + 1)^k; ceil: (c - 1)^k < n <= c^k.
                assert!(f.checked_pow(ku).unwrap() <= int(n));
                assert!((&f + &int(1)).checked_pow(ku).unwrap() > int(n));
                assert!(c.checked_pow(ku).unwrap() >= int(n));
                if n > 0 {
                    assert!((&c - &int(1)).checked_pow(ku).unwrap() < int(n));
                }
            }
        }
        assert_eq!(iroot_ceil(&int(7), i64::MAX), Ok(int(2)));
        assert_eq!(iroot_ceil(&int(1), i64::MAX), Ok(int(1)));
    }

    #[test]
    fn products_and_quotients_enclose_the_exact_value() {
        // Every pair of endpoint values, at several scales: the exact product and
        // quotient of the endpoints must lie inside the computed enclosure.
        for (alo, ahi) in [(-7, -3), (-5, 4), (2, 9), (0, 0), (-1, 0)] {
            for (blo, bhi) in [(-6, -2), (-3, 3), (1, 8), (5, 5)] {
                for (ab, bb, bits) in [(0i64, 0i64, 0i64), (3, 1, 5), (8, 4, 2), (2, 7, 12)] {
                    let a = iv(alo, ahi, ab);
                    let b = iv(blo, bhi, bb);
                    let p = iv_mul(&a, &b, bits).unwrap();
                    for x in alo..=ahi {
                        for y in blo..=bhi {
                            // x 2^-ab * y 2^-bb = (x y) / 2^(ab + bb).
                            let den = pow2((ab + bb) as u64);
                            assert!(encloses(&p, &mul_int(&int(x), &int(y)), &den));
                        }
                    }
                    if b.contains_zero() {
                        continue;
                    }
                    let q = iv_div(&a, &b, bits).unwrap();
                    for x in alo..=ahi {
                        for y in blo..=bhi {
                            // (x 2^-ab) / (y 2^-bb) = (x 2^bb) / (y 2^ab).
                            let mut num = mul_int(&int(x), &pow2(bb as u64));
                            let mut den = mul_int(&int(y), &pow2(ab as u64));
                            if den.is_negative() {
                                num = -num;
                                den = -den;
                            }
                            assert!(encloses(&q, &num, &den));
                        }
                    }
                }
            }
        }
    }

    fn floor_div(n: i64, d: i64) -> i64 {
        let q = n / d;
        if n % d != 0 && ((n < 0) != (d < 0)) {
            q - 1
        } else {
            q
        }
    }

    #[test]
    fn products_and_quotients_take_the_extreme_endpoints() {
        // Python's definitions: min and max of the four endpoint products, and the least
        // floor and greatest ceiling of the four quotients, on every pair of intervals
        // with endpoints in [-5, 5], at several scales.
        let ends: Vec<(i64, i64)> = (-5i64..=5)
            .flat_map(|lo| (lo..=5).map(move |hi| (lo, hi)))
            .collect();
        for &(alo, ahi) in &ends {
            for &(blo, bhi) in &ends {
                for (ab, bb, bits) in [(0i64, 0i64, 0i64), (1, 2, 4), (3, 0, 1), (0, 3, 2)] {
                    let (a, b) = (iv(alo, ahi, ab), iv(blo, bhi, bb));
                    let products = [alo * blo, alo * bhi, ahi * blo, ahi * bhi];
                    let (p_lo, p_hi) = (
                        *products.iter().min().unwrap(),
                        *products.iter().max().unwrap(),
                    );
                    let s = ab + bb - bits;
                    let expected = if s >= 0 {
                        iv(p_lo >> s, -((-p_hi) >> s), bits)
                    } else {
                        iv(p_lo << -s, p_hi << -s, bits)
                    };
                    assert_eq!(iv_mul(&a, &b, bits).unwrap(), expected);
                    if blo <= 0 && bhi >= 0 {
                        continue;
                    }
                    let net = bits + bb - ab;
                    let (nums, dens) = if net >= 0 {
                        ([alo << net, ahi << net], [blo, bhi])
                    } else {
                        ([alo, ahi], [blo << -net, bhi << -net])
                    };
                    let floors = nums.iter().flat_map(|&n| dens.map(|d| floor_div(n, d)));
                    let ceils = nums.iter().flat_map(|&n| dens.map(|d| -floor_div(-n, d)));
                    let expected = iv(floors.min().unwrap(), ceils.max().unwrap(), bits);
                    assert_eq!(iv_div(&a, &b, bits).unwrap(), expected);
                }
            }
        }
    }

    #[test]
    fn rescale_add_sub_and_from_rational() {
        let a = iv(-13, 29, 5);
        for bits in [0i64, 2, 5, 9] {
            let r = iv_rescale(&a, bits).unwrap();
            // [lo, hi] / 2^5 must lie inside the rescaled enclosure.
            let den = pow2(5);
            assert!(encloses(&r, &int(-13), &den) && encloses(&r, &int(29), &den));
        }
        let s = iv_add(&iv(1, 2, 1), &iv(3, 3, 2), 2).unwrap();
        assert_eq!(s, iv(2 + 3, 4 + 3, 2));
        let d = iv_sub(&iv(1, 2, 1), &iv(3, 3, 2), 2).unwrap();
        assert_eq!(d, iv(2 - 3, 4 - 3, 2));
        for num in -20i64..=20 {
            for den in (-7i64..=7).filter(|&d| d != 0) {
                let r = iv_from_rational(&int(num), &int(den), 6).unwrap();
                let (n, d) = if den < 0 { (-num, -den) } else { (num, den) };
                assert!(encloses(&r, &int(n), &int(d)));
                assert!(r.width_ulps() <= int(1));
            }
        }
    }

    #[test]
    fn roots_and_powers_enclose_the_exact_value() {
        for lo in 0i64..40 {
            let a = iv(lo, lo + 3, 2);
            let s = iv_sqrt(&a, 10).unwrap();
            // (s.lo 2^-10)^2 <= lo 2^-2 and (s.hi 2^-10)^2 >= (lo + 3) 2^-2.
            assert!(mul_int(s.lo(), s.lo()) <= mul_int(&int(lo), &pow2(18)));
            assert!(mul_int(s.hi(), s.hi()) >= mul_int(&int(lo + 3), &pow2(18)));
            let c = iv_nth_root(&iv(-lo - 3, -lo, 1), 3, 8).unwrap();
            // Odd roots of negative values: c.lo^3 <= (-lo - 3) 2^23, c.hi^3 >= -lo 2^23.
            assert!(c.lo().checked_pow(3).unwrap() <= mul_int(&int(-lo - 3), &pow2(23)));
            assert!(c.hi().checked_pow(3).unwrap() >= mul_int(&int(-lo), &pow2(23)));
        }
        let p = iv_pow_int(&iv(-3, 2, 1), 2, 6).unwrap();
        // [-1.5, 1] squared is [0, 2.25].
        assert!(p.lo() <= &int(0) && p.hi() >= &int(144));
        let q = iv_pow_int(&iv(3, 3, 0), -2, 20).unwrap();
        // 1/9 lies inside.
        assert!(encloses(&q, &int(1), &int(9)));
        assert_eq!(iv_pow_int(&iv(5, 7, 3), 0, 4).unwrap(), iv(16, 16, 4));
        // i64::MIN as an exponent is fine for 1: Python computes it in 64 squarings.
        assert_eq!(
            iv_pow_int(&iv(1, 1, 0), i64::MIN, 4).unwrap(),
            iv(16, 16, 4)
        );
    }

    #[test]
    fn decimal_strings() {
        // 1/3 enclosed at 40 bits, printed with 6 places.
        let third = iv_from_rational(&int(1), &int(3), 40).unwrap();
        let pair = |a: &str, b: &str, e: bool| (a.to_string(), b.to_string(), e);
        assert_eq!(
            iv_to_decimal_bounds(&third, 6).unwrap(),
            pair("0.333333", "0.333333", true)
        );
        let neg = iv_neg(&third);
        assert_eq!(
            iv_to_decimal_bounds(&neg, 3).unwrap(),
            pair("-0.333", "-0.333", true)
        );
        let straddle = iv(-1, 1, 4);
        assert_eq!(
            iv_to_decimal_bounds(&straddle, 2).unwrap(),
            pair("-0.07", "0.07", false)
        );
        assert_eq!(
            iv_to_decimal_rounded(&iv(5, 5, 1), 0, Rounding::Nearest).unwrap(),
            pair("3", "3", true)
        );
        assert_eq!(
            iv_to_decimal_rounded(&iv(-5, -5, 1), 0, Rounding::Floor).unwrap(),
            pair("-3", "-3", true)
        );
        assert_eq!(
            iv_to_decimal_rounded(&iv(-5, -5, 1), 0, Rounding::Ceil).unwrap(),
            pair("-2", "-2", true)
        );
        assert_eq!(Rounding::from_name("nearest"), Some(Rounding::Nearest));
        assert_eq!(Rounding::from_name("Nearest"), None);
        assert_eq!(format_scaled_decimal(&int(5), 3), "0.005");
        assert_eq!(format_scaled_decimal(&int(-12345), 2), "-123.45");
        assert_eq!(format_scaled_decimal(&int(7), 0), "7");
        assert_eq!(format_scaled_decimal(&int(-7), 0), "-7");
    }

    /// The text `s` of a decimal with `places` places, as the integer `s * 10^places`.
    fn scaled_text(s: &str, places: usize) -> Int {
        let (neg, body) = s.strip_prefix('-').map_or((false, s), |b| (true, b));
        let point = body.find('.').map_or(0, |i| body.len() - i - 1);
        assert_eq!(point, places, "{s} has {point} places, not {places}");
        let digits: String = body.chars().filter(|c| *c != '.').collect();
        let v = Int::from_decimal_digits(&digits).unwrap();
        if neg { -v } else { v }
    }

    #[test]
    fn decimal_enclosures() {
        let pair = |a: &str, b: &str| (a.to_string(), b.to_string());
        let enclosure = |lo: i64, hi: i64, bits: i64, places: i64| {
            iv_to_decimal_enclosure(&iv(lo, hi, bits), places).unwrap()
        };
        // 1/8 has the digits 0.12 truncated, while [0.12, 0.13] holds it.
        assert_eq!(enclosure(1, 1, 3, 2), pair("0.12", "0.13"));
        assert_eq!(enclosure(-1, -1, 3, 2), pair("-0.13", "-0.12"));
        assert_eq!(
            iv_to_decimal_bounds(&iv(1, 1, 3), 2).unwrap(),
            ("0.12".to_string(), "0.12".to_string(), true)
        );
        assert_eq!(enclosure(-1, 1, 4, 2), pair("-0.07", "0.07"));
        assert_eq!(enclosure(1, 1, 1, 1), pair("0.5", "0.5"));
        assert_eq!(enclosure(0, 0, 9, 3), pair("0.000", "0.000"));
        assert_eq!(enclosure(-5, -5, 1, 0), pair("-3", "-2"));
        assert!(iv_to_decimal_enclosure(&iv(1, 2, 3), -1).is_err());

        // Exact inequalities on intervals of both signs, across zero, degenerate and wide:
        // lo <= iv.lo / 2^bits and iv.hi / 2^bits <= hi, and neither decimal can move
        // one unit inward, so the pair is the smallest that holds iv.
        let mut checked = 0;
        for bits in [0u32, 1, 3, 7, 53, 128] {
            for places in [0usize, 1, 2, 7, 30] {
                let scale10 = Int::from(10u32).checked_pow(places as u64).unwrap();
                let den = pow2(u64::from(bits));
                for lo in [
                    int(-21),
                    int(-2),
                    int(-1),
                    int(0),
                    int(1),
                    int(2),
                    int(17),
                    den.clone(),
                ] {
                    for hi in [lo.clone(), &lo + &int(1), &lo + &int(3), lo.abs() + int(2)] {
                        let interval =
                            BinInterval::new(lo.clone(), hi.clone(), i64::from(bits)).unwrap();
                        let (lo_text, hi_text) =
                            iv_to_decimal_enclosure(&interval, places as i64).unwrap();
                        let (a, b) = (scaled_text(&lo_text, places), scaled_text(&hi_text, places));
                        let (lo10, hi10) = (mul_int(&lo, &scale10), mul_int(&hi, &scale10));
                        assert!(mul_int(&a, &den) <= lo10, "{lo_text} > {lo}/2^{bits}");
                        assert!(
                            mul_int(&(&a + &Int::ONE), &den) > lo10,
                            "{lo_text} is not the floor"
                        );
                        assert!(hi10 <= mul_int(&b, &den), "{hi_text} < {hi}/2^{bits}");
                        assert!(
                            mul_int(&(&b - &Int::ONE), &den) < hi10,
                            "{hi_text} is not the ceiling"
                        );
                        checked += 1;
                    }
                }
            }
        }
        assert_eq!(checked, 960);
    }

    /// The texts of 4.1.0, which #433 computes another way: each endpoint times
    /// `10^places`, shifted right by `bits` in the mode.
    fn decimal_texts_4_1_0(
        interval: &BinInterval,
        places: usize,
        rounding: Rounding,
    ) -> (String, String, bool) {
        let scale10 = Int::from(10u32).checked_pow(places as u64).unwrap();
        let (lo, hi) = (
            mul_int(&interval.lo, &scale10),
            mul_int(&interval.hi, &scale10),
        );
        let k = interval.bits;
        let nearest = |v: &Int| (v + v + pow2(k)).shr_floor(k + 1);
        let (a, b) = match rounding {
            Rounding::Truncate if !lo.is_negative() => (lo.shr_floor(k), hi.shr_floor(k)),
            Rounding::Truncate if !hi.is_positive() => (lo.shr_ceil(k), hi.shr_ceil(k)),
            Rounding::Truncate => (lo.shr_floor(k), hi.shr_ceil(k)),
            Rounding::Floor => (lo.shr_floor(k), hi.shr_floor(k)),
            Rounding::Ceil => (lo.shr_ceil(k), hi.shr_ceil(k)),
            Rounding::Nearest => (nearest(&lo), nearest(&hi)),
        };
        let exact = a == b;
        (
            format_scaled_decimal(&a, places),
            format_scaled_decimal(&b, places),
            exact,
        )
    }

    #[test]
    fn decimal_texts_keep_the_formula_of_4_1_0() {
        // `bits` below, at and above `places`, so the shift of `Scaled` is negative, zero
        // and positive; endpoints of both signs, zero, on decimal boundaries and on ties of
        // nearest; intervals degenerate, narrow, across zero and wider than one unit.
        let mut state = 0x9E37_79B9_7F4A_7C15_u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let modes = [
            Rounding::Truncate,
            Rounding::Floor,
            Rounding::Ceil,
            Rounding::Nearest,
        ];
        let mut checked = 0;
        for bits in [0u64, 1, 2, 3, 4, 7, 10, 33, 64, 65, 129, 700] {
            for places in [0u64, 1, 2, 3, 4, 9, 10, 20, 64, 100, 300, 650] {
                let den = pow2(bits);
                let mut lows = vec![int(0), int(1), int(-1), den.clone(), -&den];
                for _ in 0..2 {
                    // Reals near 2^24 and below 1, of either sign.
                    let large = Int::from(next()).checked_shl(bits).unwrap().shr_floor(40);
                    let unit = Int::from(next().checked_shr(64 - bits.min(64) as u32).unwrap_or(0))
                        .checked_shl(bits.saturating_sub(64))
                        .unwrap();
                    for v in [large, unit] {
                        lows.push(if next() & 1 == 0 { v } else { -v });
                    }
                }
                // A tie of nearest is an odd multiple of 2^-(places + 1), and a decimal
                // boundary a multiple of 2^-places: both are on the grid of `bits` from
                // there on.
                let odd = Int::from(2 * (next() % 1_000) + 1);
                if bits > places {
                    let tie = odd.checked_shl(bits - places - 1).unwrap();
                    lows.extend([-&tie, tie]);
                }
                if bits >= places {
                    let boundary = odd.checked_shl(bits - places).unwrap();
                    lows.extend([-&boundary, boundary]);
                }
                for lo in lows {
                    for width in [
                        int(0),
                        int(1),
                        int(2),
                        Int::from(next() % 1_000),
                        &den + &int(3),
                    ] {
                        let interval =
                            BinInterval::new(lo.clone(), &lo + &width, bits as i64).unwrap();
                        let digits = places as i64;
                        let label = format!("[{lo}, {lo} + {width}] / 2^{bits} at {places}");
                        for mode in modes {
                            let want = decimal_texts_4_1_0(&interval, places as usize, mode);
                            let got = iv_to_decimal_rounded(&interval, digits, mode).unwrap();
                            let certified = iv_to_certified_decimal(&interval, digits, mode);
                            assert_eq!(certified.unwrap(), got.2.then(|| got.0.clone()));
                            assert_eq!(got, want, "{label}, {mode:?}");
                            checked += 1;
                        }
                        let truncated =
                            decimal_texts_4_1_0(&interval, places as usize, Rounding::Truncate);
                        assert_eq!(
                            iv_to_decimal_bounds(&interval, digits).unwrap(),
                            truncated,
                            "{label}"
                        );
                        let floor =
                            decimal_texts_4_1_0(&interval, places as usize, Rounding::Floor);
                        let ceil = decimal_texts_4_1_0(&interval, places as usize, Rounding::Ceil);
                        assert_eq!(
                            iv_to_decimal_enclosure(&interval, digits).unwrap(),
                            (floor.0, ceil.1),
                            "{label}"
                        );
                    }
                }
            }
        }
        assert_eq!(checked, 31_640);
    }
}
