//! Outward-rounded ball arithmetic (`Ball { mid: Int, exp: i64, rad: Mag }`) for `ceexp_core` (B4.1, #359).
//!
//! A [`Ball`] represents the closed real interval
//! $$[\mathrm{mid} \cdot 2^{\mathrm{exp}} - \mathrm{rad},\; \mathrm{mid} \cdot 2^{\mathrm{exp}} + \mathrm{rad}],$$
//! where `mid` is an arbitrary-precision signed integer ([`Int`]), `exp` is a binary exponent,
//! and `rad` is a 30-bit normalized upper-bound magnitude ([`Mag`]) that always rounds up (`ceil`).
//!
//! Storing a single midpoint plus a compact 16-byte radius cuts memory roughly in half
//! compared to two-endpoint [`BinInterval`] representations and reduces high-precision
//! multiplication to a single big-integer product. No floating-point arithmetic is used
//! anywhere, and the module is `#![forbid(unsafe_code)]` and `wasm32`-clean.

use crate::KernelError;
use crate::bigint::Int;
use crate::bin_interval::BinInterval;
use crate::constants;
use crate::elementary;
use crate::exact_interval::{ExactInterval, Rational};
use crate::transcendentals;

/// Number of mantissa bits in [`Mag`].
const MAG_BITS: u32 = 30;
const MAG_ONE: u64 = 1u64 << MAG_BITS;
const MAG_HALF: u64 = 1u64 << (MAG_BITS - 1);

/// Non-negative upper-bound magnitude `mant * 2^(exp - 30)`.
///
/// Canonical invariants:
/// - Either `mant == 0 && exp == 0` (exact zero), or
/// - `2^29 <= mant < 2^30` (so `mant * 2^-30` lies in `[1/2, 1)` and value lies in `[2^(exp-1), 2^exp)`).
///
/// Every arithmetic operation on `Mag` rounds **up** (`ceil`), except [`Mag::from_int_abs_floor`],
/// which is explicitly documented as a lower bound for denominators.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Mag {
    pub mant: u32,
    pub exp: i64,
}

impl Mag {
    /// Exact zero radius.
    pub const ZERO: Mag = Mag { mant: 0, exp: 0 };

    /// Exact one (`1 = 2^29 * 2^(1 - 30)`).
    pub const ONE: Mag = Mag {
        mant: MAG_HALF as u32,
        exp: 1,
    };

    /// Returns `true` if this magnitude is exact zero.
    #[inline]
    pub const fn is_zero(self) -> bool {
        self.mant == 0
    }

    /// Returns `true` iff `self` satisfies the canonical `Mag` normalization invariant.
    #[inline]
    pub const fn is_normalized(self) -> bool {
        (self.mant == 0 && self.exp == 0)
            || (self.mant >= MAG_HALF as u32 && self.mant < MAG_ONE as u32)
    }

    /// Asserts in debug/test builds that `self` satisfies the canonical `Mag` invariant.
    #[inline]
    pub fn debug_check_invariant(self) {
        debug_assert!(
            self.is_normalized(),
            "non-normalized Mag {{ mant: {}, exp: {} }}",
            self.mant,
            self.exp
        );
    }

    /// Normalize a non-zero `u64` mantissa `m` representing `m * 2^bit_exp`, rounding **up** to 30 bits.
    fn from_u64_scaled_ceil(m: u64, bit_exp: i128) -> Result<Self, KernelError> {
        if m == 0 {
            return Ok(Self::ZERO);
        }
        let bl = 64 - m.leading_zeros();
        let (mant, exp128) = if bl <= MAG_BITS {
            let shift = MAG_BITS - bl;
            (m << shift, bit_exp + i128::from(bl))
        } else {
            let shift = bl - MAG_BITS;
            let mask = (1u64 << shift) - 1;
            let mut top = m >> shift;
            let mut e = bit_exp + i128::from(bl);
            if (m & mask) != 0 {
                top += 1;
                if top == MAG_ONE {
                    top = MAG_HALF;
                    e += 1;
                }
            }
            (top, e)
        };
        let exp = i64::try_from(exp128).map_err(|_| KernelError::TooLarge)?;
        Ok(Self {
            mant: mant as u32,
            exp,
        })
    }

    /// Exact upper bound on `2^e`.
    pub fn two_pow(e: i64) -> Result<Self, KernelError> {
        let exp = e.checked_add(1).ok_or(KernelError::TooLarge)?;
        Ok(Self {
            mant: MAG_HALF as u32,
            exp,
        })
    }

    /// Upper bound on `|x| * 2^exp_shift`, rounded up (`ceil`).
    pub fn from_int_abs_ceil(x: &Int, exp_shift: i64) -> Result<Self, KernelError> {
        if x.is_zero() {
            return Ok(Self::ZERO);
        }
        let abs_x = x.abs();
        let bl = abs_x.bit_length();
        if bl <= u64::from(MAG_BITS) {
            let v = abs_x.to_u64().ok_or(KernelError::TooLarge)?;
            return Self::from_u64_scaled_ceil(v, i128::from(exp_shift));
        }
        let shift = bl - u64::from(MAG_BITS);
        let top = abs_x
            .shr_floor(shift)
            .to_u64()
            .ok_or(KernelError::TooLarge)?;
        // Check whether any discarded low bit is non-zero via trailing_zeros.
        let tz = abs_x.trailing_zeros().unwrap_or(bl);
        let has_rem = tz < shift;
        let mut mant = top;
        let mut exp128 = i128::from(exp_shift) + i128::from(bl);
        if has_rem {
            mant += 1;
            if mant == MAG_ONE {
                mant = MAG_HALF;
                exp128 += 1;
            }
        }
        let exp = i64::try_from(exp128).map_err(|_| KernelError::TooLarge)?;
        Ok(Self {
            mant: mant as u32,
            exp,
        })
    }

    /// Lower bound on `|x| * 2^exp_shift`, rounded down (`floor`).
    ///
    /// Used exclusively to bound denominators from below in division and square root.
    pub fn from_int_abs_floor(x: &Int, exp_shift: i64) -> Result<Self, KernelError> {
        if x.is_zero() {
            return Ok(Self::ZERO);
        }
        let abs_x = x.abs();
        let bl = abs_x.bit_length();
        let mant = if bl <= u64::from(MAG_BITS) {
            let v = abs_x.to_u64().ok_or(KernelError::TooLarge)?;
            v << (u64::from(MAG_BITS) - bl)
        } else {
            let shift = bl - u64::from(MAG_BITS);
            abs_x
                .shr_floor(shift)
                .to_u64()
                .ok_or(KernelError::TooLarge)?
        };
        let exp128 = i128::from(exp_shift) + i128::from(bl);
        let exp = i64::try_from(exp128).map_err(|_| KernelError::TooLarge)?;
        Ok(Self {
            mant: mant as u32,
            exp,
        })
    }

    /// Upper bound on `self + other`.
    pub fn add_ceil(self, other: Mag) -> Result<Self, KernelError> {
        if self.is_zero() {
            return Ok(other);
        }
        if other.is_zero() {
            return Ok(self);
        }
        let (big, small) = if self.exp >= other.exp {
            (self, other)
        } else {
            (other, self)
        };
        let diff = i128::from(big.exp) - i128::from(small.exp);
        if diff >= 32 {
            // small < 2^(big.exp - 32) < 1 ulp of big (which is 2^(big.exp - 30)).
            let mut m = u64::from(big.mant) + 1;
            let mut e = i128::from(big.exp);
            if m == MAG_ONE {
                m = MAG_HALF;
                e += 1;
            }
            let exp = i64::try_from(e).map_err(|_| KernelError::TooLarge)?;
            return Ok(Self {
                mant: m as u32,
                exp,
            });
        }
        let shift = diff as u32;
        let sm = u64::from(small.mant);
        let mask = if shift == 0 { 0 } else { (1u64 << shift) - 1 };
        let addend = (sm >> shift) + u64::from((sm & mask) != 0);
        let sum = u64::from(big.mant) + addend;
        // sum represents sum * 2^(big.exp - 30).
        Self::from_u64_scaled_ceil(sum, i128::from(big.exp) - i128::from(MAG_BITS))
    }

    /// Lower bound on `self + other`.
    ///
    /// Assumes both operands are valid lower bounds; shifts and carries round strictly toward zero
    /// and never overflow `i64` exponents.
    pub fn add_lower(self, other: Mag) -> Self {
        self.debug_check_invariant();
        other.debug_check_invariant();
        if self.is_zero() {
            return other;
        }
        if other.is_zero() {
            return self;
        }
        let (big, small) = if self.exp >= other.exp {
            (self, other)
        } else {
            (other, self)
        };
        let diff = i128::from(big.exp) - i128::from(small.exp);
        if diff >= 32 {
            // small > 0, so big < big + small is a valid lower bound.
            return big;
        }
        let b_shifted = u64::from(small.mant) >> (diff as u32);
        let sum = u64::from(big.mant) + b_shifted;
        if sum >= MAG_ONE {
            if let Some(new_exp) = big.exp.checked_add(1) {
                Self {
                    mant: (sum >> 1) as u32,
                    exp: new_exp,
                }
            } else {
                // Saturate below 2^(i64::MAX) <= (sum / 2^30) * 2^(i64::MAX).
                Self {
                    mant: (MAG_ONE - 1) as u32,
                    exp: i64::MAX,
                }
            }
        } else {
            Self {
                mant: sum as u32,
                exp: big.exp,
            }
        }
    }

    /// Lower bound on `self - other` (returns `ZERO` if `self <= other`).
    ///
    /// Assumes `self` is a lower bound and `other` is an upper bound, so the result is a valid lower bound.
    pub fn sub_lower(self, other: Mag) -> Self {
        self.debug_check_invariant();
        other.debug_check_invariant();
        if other.is_zero() {
            return self;
        }
        if self.is_zero() || self.exp < other.exp {
            return Self::ZERO;
        }
        let diff = i128::from(self.exp) - i128::from(other.exp);
        if diff >= 32 {
            // other < 2^(self.exp - 32) < 1 ulp of self.
            let m = u64::from(self.mant).saturating_sub(1);
            if m < MAG_HALF {
                // Borrow from exponent (saturate to ZERO on i64::MIN underflow — valid lower bound).
                let Some(new_exp) = self.exp.checked_sub(1) else {
                    return Self::ZERO;
                };
                let new_m = (m << 1) as u32;
                return Self {
                    mant: new_m,
                    exp: new_exp,
                };
            }
            return Self {
                mant: m as u32,
                exp: self.exp,
            };
        }
        let shift = diff as u32;
        let sm = u64::from(other.mant);
        let mask = if shift == 0 { 0 } else { (1u64 << shift) - 1 };
        let subtrahend = (sm >> shift) + u64::from((sm & mask) != 0);
        if u64::from(self.mant) <= subtrahend {
            return Self::ZERO;
        }
        let rem = u64::from(self.mant) - subtrahend;
        let bl = 64 - rem.leading_zeros();
        let lshift = MAG_BITS - bl;
        let Some(new_exp) = self.exp.checked_sub(i64::from(lshift)) else {
            return Self::ZERO;
        };
        Self {
            mant: (rem << lshift) as u32,
            exp: new_exp,
        }
    }

    /// The larger one.
    fn larger(self, other: Mag) -> Self {
        if self.is_zero() || !other.is_zero() && (other.exp, other.mant) > (self.exp, self.mant) {
            other
        } else {
            self
        }
    }

    /// Upper bound on `self * other`.
    pub fn mul_ceil(self, other: Mag) -> Result<Self, KernelError> {
        if self.is_zero() || other.is_zero() {
            return Ok(Self::ZERO);
        }
        let prod = u64::from(self.mant) * u64::from(other.mant);
        // prod * 2^(self.exp + other.exp - 60)
        Self::from_u64_scaled_ceil(
            prod,
            i128::from(self.exp) + i128::from(other.exp) - 2 * i128::from(MAG_BITS),
        )
    }

    /// Upper bound on `self / denom_lower` (requires `denom_lower > 0`).
    pub fn div_ceil(self, denom_lower: Mag) -> Result<Self, KernelError> {
        self.debug_check_invariant();
        denom_lower.debug_check_invariant();
        if denom_lower.is_zero() {
            return Err(KernelError::DivisionByZero("zero magnitude denominator"));
        }
        if self.is_zero() {
            return Ok(Self::ZERO);
        }
        // (self.mant / denom_lower.mant) * 2^(self.exp - denom_lower.exp)
        // Compute ceil((self.mant << 30) / denom_lower.mant) in u64.
        let num = u64::from(self.mant) << MAG_BITS;
        let den = u64::from(denom_lower.mant);
        let q = num.div_ceil(den);
        Self::from_u64_scaled_ceil(
            q,
            i128::from(self.exp) - i128::from(denom_lower.exp) - i128::from(MAG_BITS),
        )
    }

    /// Lower bound on `self / denom_upper` (requires `denom_upper > 0`).
    ///
    /// Used when converting an exact positive rational `num / den` into a rigorous
    /// lower-bound `Mag` when the fast 30-bit midpoint-radius filter is inconclusive.
    pub fn div_lower(self, denom_upper: Mag) -> Result<Self, KernelError> {
        self.debug_check_invariant();
        denom_upper.debug_check_invariant();
        if denom_upper.is_zero() {
            return Err(KernelError::DivisionByZero("zero magnitude denominator"));
        }
        if self.is_zero() {
            return Ok(Self::ZERO);
        }
        let num = u64::from(self.mant) << MAG_BITS;
        let den = u64::from(denom_upper.mant);
        let q = num / den;
        if q == 0 {
            return Ok(Self::ZERO);
        }
        let bl = 64 - q.leading_zeros();
        let exp128 = i128::from(self.exp) - i128::from(denom_upper.exp) - i128::from(MAG_BITS)
            + i128::from(bl);
        let Ok(exp) = i64::try_from(exp128) else {
            return Ok(Self::ZERO);
        };
        let mant = if bl <= MAG_BITS {
            q << (MAG_BITS - bl)
        } else {
            q >> (bl - MAG_BITS)
        };
        Ok(Self {
            mant: mant as u32,
            exp,
        })
    }

    /// Lower bound on `sqrt(self)` (for denominator bounding in `Ball::sqrt`).
    pub fn sqrt_lower(self) -> Self {
        self.debug_check_invariant();
        if self.is_zero() {
            return Self::ZERO;
        }
        // Compute in i128 so self.exp == i64::MAX or i64::MIN never overflows.
        let e = i128::from(self.exp);
        let (m, half_exp) = if e.rem_euclid(2) == 0 {
            (u64::from(self.mant) << MAG_BITS, e / 2)
        } else {
            (u64::from(self.mant) << (MAG_BITS - 1), (e + 1) / 2)
        };
        let s = m.isqrt();
        if s == 0 {
            return Self::ZERO;
        }
        let bl = 64 - s.leading_zeros();
        let (mant, exp128) = if bl <= MAG_BITS {
            let lshift = MAG_BITS - bl;
            (s << lshift, half_exp - i128::from(lshift))
        } else {
            let rshift = bl - MAG_BITS;
            (s >> rshift, half_exp + i128::from(rshift))
        };
        let Ok(exp) = i64::try_from(exp128) else {
            return Self::ZERO;
        };
        Self {
            mant: mant as u32,
            exp,
        }
    }

    /// Upper bound on `sqrt(self)`.
    pub fn sqrt_ceil(self) -> Result<Self, KernelError> {
        if self.is_zero() {
            return Ok(Self::ZERO);
        }
        let e = i128::from(self.exp);
        let (m, half_exp) = if e.rem_euclid(2) == 0 {
            (u64::from(self.mant) << MAG_BITS, e / 2)
        } else {
            (u64::from(self.mant) << (MAG_BITS - 1), (e + 1) / 2)
        };
        let mut s = m.isqrt();
        if s * s < m {
            s += 1;
        }
        Self::from_u64_scaled_ceil(s, half_exp - i128::from(MAG_BITS))
    }

    /// Exact rational value `mant * 2^(exp - 30)`.
    pub fn to_rational(self) -> Result<Rational, KernelError> {
        if self.is_zero() {
            return Ok(Rational::from_int(Int::ZERO));
        }
        let shift = i128::from(self.exp) - i128::from(MAG_BITS);
        if shift >= 0 {
            let num = Int::from(u64::from(self.mant)).checked_shl(shift as u64)?;
            Ok(Rational::from_int(num))
        } else {
            let den = Int::ONE.checked_shl((-shift) as u64)?;
            Rational::new(Int::from(u64::from(self.mant)), den)
        }
    }
}

/// Closed real ball `[mid * 2^exp - rad, mid * 2^exp + rad]` with rigorous outward rounding.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Ball {
    pub mid: Int,
    pub exp: i64,
    pub rad: Mag,
}

impl Ball {
    /// Exact integer ball `[n, n]`.
    pub fn from_int(n: Int) -> Self {
        Self {
            mid: n,
            exp: 0,
            rad: Mag::ZERO,
        }
    }

    /// Exact dyadic ball `[mid * 2^exp, mid * 2^exp]`.
    pub fn from_dyadic(mid: Int, exp: i64) -> Self {
        Self {
            mid,
            exp,
            rad: Mag::ZERO,
        }
    }

    /// Construct a ball enclosing a [`BinInterval`] `[lo * 2^-bits, hi * 2^-bits]`.
    pub fn from_bin_interval(iv: &BinInterval) -> Result<Self, KernelError> {
        let bits = i64::try_from(iv.bits()).map_err(|_| KernelError::TooLarge)?;
        // mid = (lo + hi) * 2^-(bits + 1), rad = (hi - lo) * 2^-(bits + 1)
        let sum = iv.lo() + iv.hi();
        let diff = iv.hi() - iv.lo();
        let exp = -(bits.checked_add(1).ok_or(KernelError::TooLarge)?);
        let rad = Mag::from_int_abs_ceil(&diff, exp)?;
        Ok(Self { mid: sum, exp, rad })
    }

    /// Construct a ball enclosing a [`Rational`] to at least `prec` bits of precision.
    pub fn from_rational(r: &Rational, prec: u64) -> Result<Self, KernelError> {
        if r.numer().is_zero() {
            return Ok(Self::from_int(Int::ZERO));
        }
        let p = prec.max(2);
        let n_bl = r.numer().bit_length() as i128;
        let d_bl = r.denom().bit_length() as i128;
        if r.denom().trailing_zeros().map(i128::from) == Some(d_bl - 1) {
            // A dyadic keeps its own digits: the operations on it are shorter.
            let exp = i64::try_from(1 - d_bl).map_err(|_| KernelError::TooLarge)?;
            return Self::from_dyadic(r.numer().clone(), exp).round(p);
        }
        // Choose shift so |(num << shift) / den| has ~p bits.
        let shift = (i128::from(p) + d_bl - n_bl + 2).max(0);
        let shift_u64 = u64::try_from(shift).map_err(|_| KernelError::TooLarge)?;
        let scaled = r.numer().checked_shl(shift_u64)?;
        let (q, rem) = scaled
            .divmod_floor(r.denom())
            .ok_or(KernelError::DivisionByZero("zero denominator"))?;
        let exp = i64::try_from(-shift).map_err(|_| KernelError::TooLarge)?;
        let rad = if rem.is_zero() {
            Mag::ZERO
        } else {
            Mag::two_pow(exp)?
        };
        Ok(Self { mid: q, exp, rad })
    }

    /// Round `mid` down to at most `prec` significant bits, folding truncation error into `rad`.
    pub fn round(self, prec: u64) -> Result<Self, KernelError> {
        self.rad.debug_check_invariant();
        let p = prec.max(2);
        if self.mid.is_zero() {
            return Ok(Self {
                mid: Int::ZERO,
                exp: 0,
                rad: self.rad,
            });
        }
        let bl = self.mid.bit_length();
        if bl <= p {
            return Ok(self);
        }
        let shift = bl - p;
        let tz = self.mid.trailing_zeros().unwrap_or(bl);
        let new_mid = self.mid.shr_floor(shift);
        let new_exp = self
            .exp
            .checked_add(i64::try_from(shift).map_err(|_| KernelError::TooLarge)?)
            .ok_or(KernelError::TooLarge)?;
        // |mid - new_mid * 2^shift| < 2^shift, so error in real value < 2^new_exp (0 if exact).
        let new_rad = if tz >= shift {
            self.rad
        } else {
            let err = Mag::two_pow(new_exp)?;
            self.rad.add_ceil(err)?
        };
        Ok(Self {
            mid: new_mid,
            exp: new_exp,
            rad: new_rad,
        })
    }

    /// Exact negation `[-hi, -lo]`.
    pub fn neg(&self) -> Self {
        Self {
            mid: -&self.mid,
            exp: self.exp,
            rad: self.rad,
        }
    }

    /// Outward-rounded addition `self + other` at working precision `prec` bits.
    pub fn add(&self, other: &Ball, prec: u64) -> Result<Self, KernelError> {
        let rad = self.rad.add_ceil(other.rad)?;
        if self.mid.is_zero() {
            return Self {
                mid: other.mid.clone(),
                exp: other.exp,
                rad,
            }
            .round(prec);
        }
        if other.mid.is_zero() {
            return Self {
                mid: self.mid.clone(),
                exp: self.exp,
                rad,
            }
            .round(prec);
        }
        let p = prec.max(2);
        // Align to a common exponent, dropping negligible low bits of the smaller operand
        // into `rad` if exponents are far apart.
        let (big, small) = if self.exp >= other.exp {
            (self, other)
        } else {
            (other, self)
        };
        let diff = i128::from(big.exp) - i128::from(small.exp);
        let small_bl = i128::from(small.mid.bit_length());
        let big_top = i128::from(big.exp) + i128::from(big.mid.bit_length());
        let small_top = i128::from(small.exp) + small_bl;
        if big_top - small_top > i128::from(p) + 64 {
            // `small.mid` is completely below `prec + 64` bits of `big.mid`; absorb into `rad`.
            let small_mag = Mag::from_int_abs_ceil(&small.mid, small.exp)?;
            let new_rad = rad.add_ceil(small_mag)?;
            return Self {
                mid: big.mid.clone(),
                exp: big.exp,
                rad: new_rad,
            }
            .round(p);
        }
        let shift = u64::try_from(diff).map_err(|_| KernelError::TooLarge)?;
        let sum = big.mid.checked_shl(shift)? + &small.mid;
        Self {
            mid: sum,
            exp: small.exp,
            rad,
        }
        .round(p)
    }

    /// Outward-rounded subtraction `self - other` at working precision `prec` bits.
    pub fn sub(&self, other: &Ball, prec: u64) -> Result<Self, KernelError> {
        self.add(&other.neg(), prec)
    }

    /// Outward-rounded multiplication `self * other` at working precision `prec` bits.
    ///
    /// Performs a single big-integer product `self.mid * other.mid` and propagates the
    /// rigorous radius bound `|m1|*r2 + |m2|*r1 + r1*r2`.
    pub fn mul(&self, other: &Ball, prec: u64) -> Result<Self, KernelError> {
        self.rad.debug_check_invariant();
        other.rad.debug_check_invariant();
        let m1_mag = Mag::from_int_abs_ceil(&self.mid, self.exp)?;
        let m2_mag = Mag::from_int_abs_ceil(&other.mid, other.exp)?;
        let t1 = m1_mag.mul_ceil(other.rad)?;
        let t2 = m2_mag.mul_ceil(self.rad)?;
        let t3 = self.rad.mul_ceil(other.rad)?;
        let rad = t1.add_ceil(t2)?.add_ceil(t3)?;
        let mid = self.mid.checked_mul(&other.mid)?;
        let exp = self
            .exp
            .checked_add(other.exp)
            .ok_or(KernelError::TooLarge)?;
        Self { mid, exp, rad }.round(prec)
    }

    /// Outward-rounded squaring `self^2` at working precision `prec` bits.
    pub fn sqr(&self, prec: u64) -> Result<Self, KernelError> {
        self.rad.debug_check_invariant();
        let m_mag = Mag::from_int_abs_ceil(&self.mid, self.exp)?;
        // 2 * |m| * r + r^2
        let two_m_r = Mag {
            mant: m_mag.mant,
            exp: if m_mag.is_zero() {
                0
            } else {
                m_mag.exp.checked_add(1).ok_or(KernelError::TooLarge)?
            },
        }
        .mul_ceil(self.rad)?;
        let r2 = self.rad.mul_ceil(self.rad)?;
        let rad = two_m_r.add_ceil(r2)?;
        let mid = self.mid.checked_mul(&self.mid)?;
        let exp = self.exp.checked_mul(2).ok_or(KernelError::TooLarge)?;
        Self { mid, exp, rad }.round(prec)
    }

    /// Construct a ball enclosing an [`ExactInterval`] `[lo, hi]` with midpoint precision `prec` bits.
    pub fn from_exact_interval(iv: &ExactInterval, prec: u64) -> Result<Self, KernelError> {
        let two = Rational::from_int(Int::from(2i64));
        let mid_r = iv.lo().add(iv.hi())?.div(&two)?;
        let half_w = iv.hi().sub(iv.lo())?.div(&two)?;
        let p = prec.max(2);
        let m_ball = Self::from_rational(&mid_r, p)?;
        let w_mag = if half_w.numer().is_zero() {
            Mag::ZERO
        } else {
            let num_hi = Mag::from_int_abs_ceil(half_w.numer(), 0)?;
            let den_lo = Mag::from_int_abs_floor(half_w.denom(), 0)?;
            num_hi.div_ceil(den_lo)?
        };
        let rad = m_ball.rad.add_ceil(w_mag)?;
        Self {
            mid: m_ball.mid,
            exp: m_ball.exp,
            rad,
        }
        .round(p)
    }

    /// Rigorous lower bound on `inf_{x in self} |x|`, returning `ZERO` iff `0 in self`.
    ///
    /// Uses the fast 30-bit `Mag` filter first and falls back to exact rational endpoint
    /// comparison when `|mid| - rad` is smaller than 30-bit resolution (e.g. `[2^-j, 2 + 2^-j]`
    /// for `j >= 30`).
    pub fn abs_lower_mag(&self) -> Result<Mag, KernelError> {
        let m_lo = Mag::from_int_abs_floor(&self.mid, self.exp)?;
        let fast = m_lo.sub_lower(self.rad);
        if !fast.is_zero() {
            return Ok(fast);
        }
        let exact = self.to_exact_interval()?;
        let lo_pos = exact.lo().numer().is_positive();
        let hi_neg = exact.hi().numer().is_negative();
        if !lo_pos && !hi_neg {
            return Ok(Mag::ZERO);
        }
        let closest = if lo_pos { exact.lo() } else { exact.hi() };
        let num_lo = Mag::from_int_abs_floor(closest.numer(), 0)?;
        let den_hi = Mag::from_int_abs_ceil(closest.denom(), 0)?;
        num_lo.div_lower(den_hi)
    }

    /// Outward-rounded division `self / other` at working precision `prec` bits.
    ///
    /// Returns [`KernelError::DivisionByZero`] if `other` contains `0`.
    /// Uses a single midpoint integer division when `other` is separated from zero at 30-bit
    /// resolution, and falls back to exact rational endpoint quotients re-centered via
    /// [`Ball::from_exact_interval`] when `other` approaches zero more closely.
    pub fn div(&self, other: &Ball, prec: u64) -> Result<Self, KernelError> {
        self.rad.debug_check_invariant();
        other.rad.debug_check_invariant();
        let m2_lo = Mag::from_int_abs_floor(&other.mid, other.exp)?;
        let fast_lo = m2_lo.sub_lower(other.rad);
        if fast_lo.is_zero() {
            let other_iv = other.to_exact_interval()?;
            let lo_pos = other_iv.lo().numer().is_positive();
            let hi_neg = other_iv.hi().numer().is_negative();
            if !lo_pos && !hi_neg {
                return Err(KernelError::DivisionByZero(
                    "division by ball containing zero",
                ));
            }
            let self_iv = self.to_exact_interval()?;
            let corners = [
                self_iv.lo().div(other_iv.lo())?,
                self_iv.lo().div(other_iv.hi())?,
                self_iv.hi().div(other_iv.lo())?,
                self_iv.hi().div(other_iv.hi())?,
            ];
            let mut q_lo = corners[0].clone();
            let mut q_hi = corners[0].clone();
            for q in &corners[1..] {
                if q < &q_lo {
                    q_lo = q.clone();
                }
                if q > &q_hi {
                    q_hi = q.clone();
                }
            }
            return Self::from_exact_interval(&ExactInterval::new(q_lo, q_hi)?, prec);
        }
        if self.mid.is_zero() {
            return Ok(Self {
                mid: Int::ZERO,
                exp: 0,
                rad: self.rad.div_ceil(fast_lo)?,
            });
        }
        let p = prec.max(2);
        let m1_bl = self.mid.bit_length() as i128;
        let m2_bl = other.mid.bit_length() as i128;
        let shift = (i128::from(p) + m2_bl - m1_bl + 4).max(0);
        let shift_u64 = u64::try_from(shift).map_err(|_| KernelError::TooLarge)?;
        let scaled_num = self.mid.checked_shl(shift_u64)?;
        let (q, rem) = scaled_num
            .divmod_floor(&other.mid)
            .ok_or(KernelError::DivisionByZero("zero divisor midpoint"))?;
        let q_exp = i64::try_from(i128::from(self.exp) - i128::from(other.exp) - shift)
            .map_err(|_| KernelError::TooLarge)?;

        // Rigorous error bound:
        // |(m1 + d1)/(m2 + d2) - m1/m2| <= (r1 + r2 * |m1/m2|) / (|m2| - r2).
        let q_mag = Mag::from_int_abs_ceil(&q, q_exp)?;
        let trunc_err = if rem.is_zero() {
            Mag::ZERO
        } else {
            Mag::two_pow(q_exp)?
        };
        let q_exact_upper = q_mag.add_ceil(trunc_err)?;
        let num_err = self.rad.add_ceil(other.rad.mul_ceil(q_exact_upper)?)?;
        let prop_err = num_err.div_ceil(fast_lo)?;
        let rad = prop_err.add_ceil(trunc_err)?;
        Self {
            mid: q,
            exp: q_exp,
            rad,
        }
        .round(p)
    }

    /// Outward-rounded square root `sqrt(self)` at working precision `prec` bits.
    ///
    /// Requires `self` to be strictly positive (`mid * 2^exp - rad > 0`).
    /// On the fast midpoint path, uses the exact difference-of-roots bound
    /// `|sqrt(m + d) - sqrt(m)| <= rad / (sqrt(m - rad) + sqrt(m))`.
    /// When the 30-bit filter `|mid| - rad` is inconclusive (e.g. `[2^-j, 2 + 2^-j]` for `j >= 30`),
    /// evaluates monotonic outward-rounded square-root bounds at both exact endpoints and
    /// re-centers the resulting ball.
    pub fn sqrt(&self, prec: u64) -> Result<Self, KernelError> {
        if !self.mid.is_positive() {
            return Err(KernelError::InvalidArgument(
                "square root of non-positive ball",
            ));
        }
        let p = prec.max(2);
        let target_bits = p.checked_mul(2).ok_or(KernelError::TooLarge)?;

        let m_lo = Mag::from_int_abs_floor(&self.mid, self.exp)?;
        let fast_lo = m_lo.sub_lower(self.rad);
        if fast_lo.is_zero() {
            let iv = self.to_exact_interval()?;
            if !iv.lo().numer().is_positive() {
                return Err(KernelError::InvalidArgument(
                    "square root of ball not strictly positive",
                ));
            }
            let (sq_lo, _) = sqrt_rational_bounds(iv.lo(), p)?;
            let (_, sq_hi) = sqrt_rational_bounds(iv.hi(), p)?;
            return Self::from_exact_interval(&ExactInterval::new(sq_lo, sq_hi)?, p);
        }

        let bl = self.mid.bit_length();
        // The root of 2 p or 2 p - 1 bits has p, and (exp - shift) has to be even.
        let mut shift = target_bits.saturating_sub(bl);
        if (i128::from(self.exp) - i128::from(shift)).rem_euclid(2) != 0 {
            shift = shift.checked_sub(1).unwrap_or(1);
        }
        let scaled = self.mid.checked_shl(shift)?;
        let s = scaled
            .isqrt()
            .ok_or(KernelError::InvalidArgument("negative sqrt input"))?;
        let s_exp = i64::try_from((i128::from(self.exp) - i128::from(shift)) / 2)
            .map_err(|_| KernelError::TooLarge)?;
        // Truncation error of floor(sqrt(scaled)) is < 1 unit at s_exp. The square of the root ends
        // in other bits than `scaled` unless it is equal, almost always.
        let low = |x: &Int| x.magnitude_limbs().first().copied().unwrap_or(0);
        let trunc_err =
            if low(&s).wrapping_mul(low(&s)) == low(&scaled) && s.checked_mul(&s)? == scaled {
                Mag::ZERO
            } else {
                Mag::two_pow(s_exp)?
            };
        let prop_err = if self.rad.is_zero() {
            Mag::ZERO
        } else {
            // Exact algebraic difference-of-roots bound:
            // |sqrt(m + d) - sqrt(m)| = |d| / (sqrt(m + d) + sqrt(m)) <= rad / (sqrt(m - rad) + sqrt(m)).
            let denom_lo = fast_lo.sqrt_lower().add_lower(m_lo.sqrt_lower());
            self.rad.div_ceil(denom_lo)?
        };
        let rad = prop_err.add_ceil(trunc_err)?;
        Self {
            mid: s,
            exp: s_exp,
            rad,
        }
        .round(p)
    }

    /// Outward-rounded non-negative integer power `self^n` at working precision `prec` bits.
    pub fn pow_u64(&self, mut n: u64, prec: u64) -> Result<Self, KernelError> {
        if n == 0 {
            return Ok(Self::from_int(Int::ONE));
        }
        if n == 1 {
            return self.clone().round(prec);
        }
        let work_prec = prec.saturating_add(64);
        let mut base = self.clone();
        let mut acc = Self::from_int(Int::ONE);
        while n > 0 {
            if (n & 1) == 1 {
                acc = acc.mul(&base, work_prec)?;
            }
            n >>= 1;
            if n > 0 {
                base = base.sqr(work_prec)?;
            }
        }
        acc.round(prec)
    }

    /// Outward-rounded integer power `self^n` for any `n`: `1 / self^|n|` below zero, an error
    /// when that power holds zero.
    pub fn pow_int(&self, n: i64, prec: u64) -> Result<Self, KernelError> {
        if n >= 0 {
            return self.pow_u64(n.unsigned_abs(), prec);
        }
        let power = self.pow_u64(n.unsigned_abs(), prec.saturating_add(32))?;
        Self::from_int(Int::ONE).div(&power, prec)
    }

    /// Outward-rounded absolute value (#443): the ball of `|mid|` and the same radius when no
    /// value of the ball has the other sign than its midpoint, and otherwise `[0, h]`, with `h`
    /// an upper bound of `|mid| 2^exp + rad`, as the ball `h/2 ± h/2`.
    pub fn abs(&self) -> Result<Self, KernelError> {
        let low = Mag::from_int_abs_floor(&self.mid, self.exp)?;
        // Normalized magnitudes compare as (exp, mant).
        if self.rad.is_zero()
            || (!low.is_zero() && (self.rad.exp, self.rad.mant) <= (low.exp, low.mant))
        {
            return Ok(Self {
                mid: self.mid.abs(),
                exp: self.exp,
                rad: self.rad,
            });
        }
        let h = Mag::from_int_abs_ceil(&self.mid, self.exp)?.add_ceil(self.rad)?;
        // h = mant 2^(exp - 30), so h/2 = mant 2^(exp - 31), exactly.
        let half_exp = h.exp.checked_sub(1).ok_or(KernelError::TooLarge)?;
        let mid_exp = half_exp
            .checked_sub(i64::from(MAG_BITS))
            .ok_or(KernelError::TooLarge)?;
        Ok(Self {
            mid: Int::from(u64::from(h.mant)),
            exp: mid_exp,
            rad: Mag {
                mant: h.mant,
                exp: half_exp,
            },
        })
    }

    /// Certified enclosure of the `n`-th root, `n >= 2`, of a ball of positive values, to `prec`
    /// bits (#443). The root of the midpoint is `Int::iroot_floor` of the midpoint shifted to at
    /// least `n (prec + 2)` bits, within one unit; the radius propagates as
    /// `rad / (n t^(n - 1))`, with `t` a lower bound of the root of `mid - rad`: the mean value
    /// theorem, since the derivative `x^(1/n - 1) / n` of the root decreases. A ball that reaches
    /// zero is an error, which the `BinInterval` twin of the caller then decides.
    pub fn nth_root(&self, n: u64, prec: u64) -> Result<Self, KernelError> {
        if n < 2 {
            return Err(KernelError::InvalidArgument("root of degree below 2"));
        }
        if n == 2 {
            return self.sqrt(prec);
        }
        if !self.mid.is_positive() {
            return Err(KernelError::InvalidArgument("root of non-positive ball"));
        }
        let p = prec.max(2);
        let fast_lo = Mag::from_int_abs_floor(&self.mid, self.exp)?.sub_lower(self.rad);
        if fast_lo.is_zero() {
            return Err(KernelError::InvalidArgument(
                "root of ball not strictly positive",
            ));
        }
        let degree = i128::from(n);
        // The midpoint shifted to at least n (p + 2) bits, with an exponent that n divides.
        let target = n
            .checked_mul(p.checked_add(2).ok_or(KernelError::TooLarge)?)
            .ok_or(KernelError::TooLarge)?;
        let mut shift = target.saturating_sub(self.mid.bit_length());
        let rem = (i128::from(self.exp) - i128::from(shift)).rem_euclid(degree);
        shift = shift
            .checked_add(u64::try_from(rem).map_err(|_| KernelError::TooLarge)?)
            .ok_or(KernelError::TooLarge)?;
        let scaled = self.mid.checked_shl(shift)?;
        let s = scaled
            .iroot_floor(n)
            .ok_or(KernelError::InvalidArgument("negative root input"))?;
        let s_exp = i64::try_from((i128::from(self.exp) - i128::from(shift)) / degree)
            .map_err(|_| KernelError::TooLarge)?;
        let trunc_err = if s.checked_pow(n)? == scaled {
            Mag::ZERO
        } else {
            Mag::two_pow(s_exp)?
        };
        // t: the root of fast_lo = mant 2^(exp - 30) from below, mant shifted by k >= 29 (n - 1)
        // bits so that the root has 29 bits or more, and k such that n divides exp - 30 - k.
        let base_exp = i128::from(fast_lo.exp) - i128::from(MAG_BITS);
        let mut k = 29 * degree - 29;
        k += (base_exp - k).rem_euclid(degree);
        let t = Int::from(u64::from(fast_lo.mant))
            .checked_shl(u64::try_from(k).map_err(|_| KernelError::TooLarge)?)?
            .iroot_floor(n)
            .ok_or(KernelError::InvalidArgument("negative root input"))?;
        let t_exp = (base_exp - k) / degree;
        // n t^(n - 1), from below.
        let denom = Int::from(n).checked_mul(&t.checked_pow(n - 1)?)?;
        let denom_exp = i64::try_from(t_exp * (degree - 1)).map_err(|_| KernelError::TooLarge)?;
        let denom_lo = Mag::from_int_abs_floor(&denom, denom_exp)?;
        let rad = self.rad.div_ceil(denom_lo)?.add_ceil(trunc_err)?;
        Self {
            mid: s,
            exp: s_exp,
            rad,
        }
        .round(p)
    }

    /// Certified outward-rounded conversion to a [`BinInterval`] with `bits` fractional bits: the
    /// least one, `[floor((m - r) 2^bits), ceil((m + r) 2^bits)]`, each endpoint rounded once (#441).
    /// Rounding the midpoint and the radius apart, as before 4.2.0, could widen each endpoint by one
    /// unit: `[n, n + 1]` came back from its ball as `[n - 1, n + 2]`.
    pub fn to_bin_interval(&self, bits: u64) -> Result<BinInterval, KernelError> {
        // At the scale 2^bits, the midpoint is mid * 2^a and the radius mant * 2^b.
        let a = i128::from(self.exp) + i128::from(bits);
        if self.rad.is_zero() {
            let (lo, hi) = shift_int_floor_ceil(&self.mid, a)?;
            return BinInterval::with_bits(lo, hi, i128::from(bits));
        }
        let b = i128::from(self.rad.exp) - i128::from(MAG_BITS) + i128::from(bits);
        // Both are taken in units of 2^c, c = min(max(a, b), 0). The coarser of the two is a
        // multiple of 2^c and stays exact; the finer one is rounded to a multiple of 2^c, outward
        // for each endpoint. That changes neither endpoint: for c <= 0 and y a multiple of 2^c,
        // floor(y + z) = floor(y + floor_c(z)) and ceil(y + z) = ceil(y + ceil_c(z)), since no
        // integer lies strictly between two consecutive multiples of 2^c. A shift to the right
        // only shrinks an operand, and a shift to the left is one that the endpoints need anyway,
        // so exponents far apart cost no more than close ones.
        let c = a.max(b).min(0);
        let (m_lo, m_hi) = shift_int_floor_ceil(&self.mid, a - c)?;
        let r_up = shift_int_floor_ceil(&Int::from(u64::from(self.rad.mant)), b - c)?.1;
        let unit = u64::try_from(-c).map_err(|_| KernelError::TooLarge)?;
        let lo = (m_lo - &r_up).shr_floor(unit);
        let hi = (m_hi + &r_up).shr_ceil(unit);
        BinInterval::with_bits(lo, hi, i128::from(bits))
    }

    /// Exact conversion to an [`ExactInterval`] `[mid * 2^exp - rad, mid * 2^exp + rad]`.
    pub fn to_exact_interval(&self) -> Result<ExactInterval, KernelError> {
        let mid_r = if self.exp >= 0 {
            Rational::from_int(self.mid.checked_shl(self.exp as u64)?)
        } else {
            let den = Int::ONE.checked_shl((-i128::from(self.exp)) as u64)?;
            Rational::new(self.mid.clone(), den)?
        };
        let rad_r = self.rad.to_rational()?;
        let lo = mid_r.sub(&rad_r)?;
        let hi = mid_r.add(&rad_r)?;
        ExactInterval::new(lo, hi)
    }

    /// Certified enclosure of `pi` to `prec` bits, from the limbs that the elementary functions
    /// keep between calls.
    pub fn pi(prec: u64) -> Result<Self, KernelError> {
        elementary::pi_at(prec)
    }

    /// Certified enclosure of Euler's number `e` to `prec` bits, as [`Ball::pi`].
    pub fn e(prec: u64) -> Result<Self, KernelError> {
        elementary::e_at(prec)
    }

    /// Certified enclosure of `ln(2)` to `prec` bits, as [`Ball::pi`].
    pub fn ln2(prec: u64) -> Result<Self, KernelError> {
        elementary::ln2_at(prec)
    }

    /// Certified enclosure of `exp(self)` to `prec` bits.
    ///
    /// When `self.rad <= 1/2`, evaluates `exp` once at the midpoint and propagates the
    /// radius in $O(1)$ via $|e^x - e^m| \le e^m (e^r - 1) \le 2 e^m r$.
    pub fn exp(&self, prec: u64) -> Result<Self, KernelError> {
        let p = prec.max(2);
        // Check if rad <= 1/2 (i.e. rad == 0 or rad.exp <= -1, since val < 2^exp <= 1/2).
        if !self.rad.is_zero() && self.rad.exp > -1 {
            let out = constants::exp(&self.to_bin_interval(p)?, p.into())?;
            return Self::from_bin_interval(&out);
        }
        let mut res = elementary::exp_at(&self.mid, self.exp, p)?;
        if !self.rad.is_zero() {
            // Upper bound on e^m: |res.mid * 2^res.exp| + res.rad.
            let em_hi = Mag::from_int_abs_ceil(&res.mid, res.exp)?.add_ceil(res.rad)?;
            // 2 * em_hi * self.rad (since e^r - 1 <= 2*r for 0 <= r <= 1/2).
            let two_em = Mag {
                mant: em_hi.mant,
                exp: if em_hi.is_zero() {
                    0
                } else {
                    em_hi.exp.checked_add(1).ok_or(KernelError::TooLarge)?
                },
            };
            let prop = two_em.mul_ceil(self.rad)?;
            res.rad = res.rad.add_ceil(prop)?;
        }
        res.round(p)
    }

    /// Certified enclosure of `ln(self)` to `prec` bits (requires strictly positive ball).
    ///
    /// When the fast 30-bit lower-bound filter `|mid| - rad > 0` succeeds, evaluates `ln` once
    /// at the midpoint and propagates the radius in $O(1)$ via $|\ln(x) - \ln(m)| \le r / (m - r)$.
    /// When the 30-bit filter is inconclusive (e.g. near-zero positive balls `[2^-j, 2 + 2^-j]`
    /// with `j >= 30`), verifies exact positivity `a = mid * 2^exp - rad > 0` and takes the
    /// logarithm of both ends at the precision `work_p = max(prec, lo_shift + 16)`, in which `a`
    /// stays positive, before rounding outward to `prec` bits.
    pub fn ln(&self, prec: u64) -> Result<Self, KernelError> {
        if !self.mid.is_positive() {
            return Err(KernelError::InvalidArgument("ln of non-positive ball"));
        }
        let p = prec.max(2);
        let m_lo = Mag::from_int_abs_floor(&self.mid, self.exp)?;
        let lower = m_lo.sub_lower(self.rad);
        if lower.is_zero() {
            // The 30-bit filter does not decide: the exact lower end does, and the interval keeps
            // enough bits for that end to stay positive in it.
            let exact = self.to_exact_interval()?;
            if !exact.lo().numer().is_positive() {
                return Err(KernelError::InvalidArgument(
                    "ln of ball not strictly positive",
                ));
            }
            let lo_shift = exact
                .lo()
                .denom()
                .bit_length()
                .saturating_sub(exact.lo().numer().bit_length());
            let work_p = p.max(lo_shift.saturating_add(16));
            let ends = transcendentals::ln(&self.to_bin_interval(work_p)?, work_p.into())?;
            return Self::from_bin_interval(&ends)?.round(p);
        }
        let mut res = elementary::ln_at(&self.mid, self.exp, p)?;
        if !self.rad.is_zero() {
            let prop = self.rad.div_ceil(lower)?;
            res.rad = res.rad.add_ceil(prop)?;
        }
        res.round(p)
    }

    /// Certified enclosure of `atan(self)` to `prec` bits.
    ///
    /// Evaluates `atan` once at the midpoint and propagates the radius in $O(1)$ by the mean
    /// value theorem: $|\arctan(x) - \arctan(m)| \le r \max_t (1+t^2)^{-1}$ over the ball, which
    /// is at most $r$, and at most $r / L^2$ when every point of the ball has $|t| \ge L \ge 1$.
    /// The bound $r$ alone made the ball of a large argument as wide as its radius: at 16 bits,
    /// $83521$ rounds to $[83518, 83522]$, whose arctangent is $6 \cdot 10^{-10}$ wide, and $r$
    /// gave it a width of 4, which a later quotient by $1 + x^2$ or a tangent could not survive.
    pub fn atan(&self, prec: u64) -> Result<Self, KernelError> {
        let p = prec.max(2);
        let mut res = elementary::atan_at(&self.mid, self.exp, p)?;
        if !self.rad.is_zero() {
            // A lower bound of |t| on the ball; a Mag at or above 1 has an exponent of 1 or more.
            let lower = Mag::from_int_abs_floor(&self.mid, self.exp)?.sub_lower(self.rad);
            let prop = if lower.exp >= 1 {
                self.rad.div_ceil(lower)?.div_ceil(lower)?
            } else {
                self.rad
            };
            res.rad = res.rad.add_ceil(prop)?;
        }
        res.round(p)
    }

    /// Lower bounds of `|self|` and `|x|` when no point `(x, self)` is on the negative real axis or at
    /// 0, or when `self` is exactly 0, and an error otherwise: a function with its cut there takes two
    /// values over the balls.
    fn off_the_cut(&self, x: &Ball) -> Result<(Mag, Mag), KernelError> {
        let (up, across) = (self.abs_lower_mag()?, x.abs_lower_mag()?);
        let axis = self.mid.is_zero() && self.rad.is_zero();
        if !up.is_zero() || !across.is_zero() && (axis || x.mid.is_positive()) {
            return Ok((up, across));
        }
        Err(KernelError::InvalidArgument(
            "a point of the balls may be on the negative real axis",
        ))
    }

    /// Certified enclosure to `prec` bits of the angle in `(-pi, pi]` of the points `(x, self)`. On the
    /// negative real axis, which only an exact `self` reaches, it is `pi`.
    ///
    /// Evaluates the angle once at the midpoints and propagates the radii in $O(1)$ by the mean value
    /// theorem along the segment to any other point of the box, which does not meet that axis:
    /// $|d\theta| = |x\,dy - y\,dx| / (x^2 + y^2)$ is at most $(X r_y + Y r_x) / L^2$, where $X$ and
    /// $Y$ bound both coordinates and $L$ is the larger of their lower bounds.
    pub fn atan2(&self, x: &Ball, prec: u64) -> Result<Self, KernelError> {
        let p = prec.max(2);
        let (up, across) = self.off_the_cut(x)?;
        let mut res = elementary::atan2_at((&self.mid, self.exp), (&x.mid, x.exp), p)?;
        if !self.rad.is_zero() || !x.rad.is_zero() {
            let most = |v: &Ball| Mag::from_int_abs_ceil(&v.mid, v.exp)?.add_ceil(v.rad);
            let turn = (most(x)?.mul_ceil(self.rad)?).add_ceil(most(self)?.mul_ceil(x.rad)?)?;
            let least = up.larger(across);
            res.rad = (res.rad).add_ceil(turn.div_ceil(least)?.div_ceil(least)?)?;
        }
        res.round(p)
    }

    /// `self 2^k`.
    fn scaled(mut self, k: i64) -> Result<Self, KernelError> {
        let by = |e: i64| e.checked_add(k).ok_or(KernelError::TooLarge);
        self.exp = by(self.exp)?;
        if !self.rad.is_zero() {
            self.rad.exp = by(self.rad.exp)?;
        }
        Ok(self)
    }

    /// Certified enclosures to `prec` bits of both parts of the principal square root of
    /// `self + i y`: the one whose argument is in `(-pi/2, pi/2]`. On the negative real axis, which
    /// only an exact `y` reaches, the root is on the positive imaginary one.
    ///
    /// The part that takes the root of a sum without cancellation, $\sqrt{(|z| + |x|)/2}$, goes
    /// first, and the other one is $|y|$ over its double.
    pub fn sqrt_complex(&self, y: &Ball, prec: u64) -> Result<(Self, Self), KernelError> {
        let p = prec.max(2);
        y.off_the_cut(self)?;
        let work = p.saturating_add(8);
        let square = self.sqr(work)?.add(&y.sqr(work)?, work)?;
        let left = self.mid.is_negative();
        let sum = if left { self.neg() } else { self.clone() };
        let sum = sum.add(&square.sqrt(work)?, work)?;
        let first = sum.scaled(-1)?.sqrt(work)?;
        let (first, double) = (first.clone().round(p)?, first.scaled(1)?);
        if !left {
            return Ok((first, y.div(&double, p)?));
        }
        let other = y.abs()?.div(&double, p)?;
        Ok((
            other,
            if y.mid.is_negative() {
                first.neg()
            } else {
                first
            },
        ))
    }

    /// Certified simultaneous enclosure of `(sin(self), cos(self))` to `prec` bits.
    ///
    /// Evaluates `(sin, cos)` once at the midpoint and propagates `self.rad` in $O(1)$
    /// since $|\sin'(t)| \le 1$ and $|\cos'(t)| \le 1$ everywhere on $\mathbb{R}$.
    pub fn sin_cos(&self, prec: u64) -> Result<(Self, Self), KernelError> {
        let p = prec.max(2);
        let (mut s, mut c) = elementary::sin_cos_at(&self.mid, self.exp, p)?;
        if !self.rad.is_zero() {
            s.rad = s.rad.add_ceil(self.rad)?;
            c.rad = c.rad.add_ceil(self.rad)?;
        }
        Ok((s.round(p)?, c.round(p)?))
    }

    /// Certified enclosure of `sin(self)` to `prec` bits.
    pub fn sin(&self, prec: u64) -> Result<Self, KernelError> {
        Ok(self.sin_cos(prec)?.0)
    }

    /// Certified enclosure of `cos(self)` to `prec` bits.
    pub fn cos(&self, prec: u64) -> Result<Self, KernelError> {
        Ok(self.sin_cos(prec)?.1)
    }

    /// Certified enclosure of `tan(self) = sin(self) / cos(self)` to `prec` bits (#443): an error
    /// when the enclosure of the cosine holds zero.
    pub fn tan(&self, prec: u64) -> Result<Self, KernelError> {
        let (s, c) = self.sin_cos(prec.saturating_add(16))?;
        s.div(&c, prec)
    }
}

/// Pure-integer outward-certified decimal exponent `k` (in tenths) for a non-negative rational
/// upper bound `u = A / B >= 0`.
///
/// Returns:
/// - `Ok(None)` when `u == 0`,
/// - `Ok(Some(k))` for the largest integer `k` such that `u <= 10^(-k / 10)`, certified strictly
///   in exact `Int` arithmetic without floating-point rounding (`A^10 * 10^k <= B^10` for `k >= 0`,
///   and `A^10 <= B^10 * 10^(-k)` for `k < 0`),
/// - `Err(KernelError::InvalidArgument)` when `u < 0`.
pub fn certified_neg_log10_tenths(u: &Rational) -> Result<Option<i64>, KernelError> {
    if u.numer().is_negative() {
        return Err(KernelError::InvalidArgument(
            "certified_neg_log10_tenths requires a non-negative upper bound",
        ));
    }
    if u.numer().is_zero() {
        return Ok(None);
    }
    let ten = Int::from(10u64);
    let a10 = u.numer().checked_pow(10)?;
    let b10 = u.denom().checked_pow(10)?;
    let holds = |k: i64| -> Result<bool, KernelError> {
        if k >= 0 {
            let p10 = ten.checked_pow(k as u64)?;
            Ok(a10.checked_mul(&p10)? <= b10)
        } else {
            let p10 = ten.checked_pow(k.unsigned_abs())?;
            Ok(a10 <= b10.checked_mul(&p10)?)
        }
    };
    let diff_bits = (u.denom().bit_length() as i128) - (u.numer().bit_length() as i128);
    let mut k = i64::try_from((diff_bits * 30_103) / 10_000).map_err(|_| KernelError::TooLarge)?;
    while !holds(k)? {
        k = k.checked_sub(1).ok_or(KernelError::TooLarge)?;
    }
    loop {
        let next = k.checked_add(1).ok_or(KernelError::TooLarge)?;
        if holds(next)? {
            k = next;
        } else {
            break;
        }
    }
    debug_assert!(holds(k).unwrap_or(false));
    Ok(Some(k))
}

/// Rigorous outward-rounded rational bounds `(lo, hi)` with `lo <= sqrt(r) <= hi` for `r > 0`.
fn sqrt_rational_bounds(r: &Rational, prec: u64) -> Result<(Rational, Rational), KernelError> {
    if !r.numer().is_positive() {
        return Err(KernelError::InvalidArgument(
            "square root of non-positive rational",
        ));
    }
    let p = prec.max(2);
    let target_bits = p
        .checked_mul(2)
        .and_then(|v| v.checked_add(4))
        .ok_or(KernelError::TooLarge)?;
    let n_bl = r.numer().bit_length() as i128;
    let d_bl = r.denom().bit_length() as i128;
    let two_shift = (i128::from(target_bits) + d_bl - n_bl).max(0);
    let shift = u64::try_from((two_shift + 1) / 2).map_err(|_| KernelError::TooLarge)?;
    let double_shift = shift.checked_mul(2).ok_or(KernelError::TooLarge)?;
    let scaled_num = r.numer().checked_shl(double_shift)?;
    let (q, rem) = scaled_num
        .divmod_floor(r.denom())
        .ok_or(KernelError::DivisionByZero("zero rational denominator"))?;
    let k = q
        .isqrt()
        .ok_or(KernelError::InvalidArgument("negative sqrt input"))?;
    let den = Int::ONE.checked_shl(shift)?;
    let lo = Rational::new(k.clone(), den.clone())?;
    let hi = if rem.is_zero() && k.checked_mul(&k)? == q {
        lo.clone()
    } else {
        Rational::new(k + Int::ONE, den)?
    };
    Ok((lo, hi))
}

/// Computes `(floor(x * 2^shift), ceil(x * 2^shift))`.
fn shift_int_floor_ceil(x: &Int, shift: i128) -> Result<(Int, Int), KernelError> {
    if shift >= 0 {
        let s = u64::try_from(shift).map_err(|_| KernelError::TooLarge)?;
        let v = x.checked_shl(s)?;
        Ok((v.clone(), v))
    } else {
        let s = u64::try_from(-shift).map_err(|_| KernelError::TooLarge)?;
        Ok((x.shr_floor(s), x.shr_ceil(s)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bin_interval::iv_from_rational;
    use crate::series_oracle::Random;

    fn encloses_rational(b: &Ball, r: &Rational) -> bool {
        let iv = b.to_exact_interval().unwrap();
        iv.lo() <= r && r <= iv.hi()
    }

    #[test]
    fn ball_arithmetic_encloses_exact_rationals() {
        let pairs = [
            (
                Rational::new(Int::from(22i64), Int::from(7i64)).unwrap(),
                Rational::new(Int::from(355i64), Int::from(113i64)).unwrap(),
            ),
            (
                Rational::new(Int::from(-17i64), Int::from(13i64)).unwrap(),
                Rational::new(Int::from(1000003i64), Int::from(999983i64)).unwrap(),
            ),
            (
                Rational::new(Int::from(1i64), Int::from(1_000_000_007i64)).unwrap(),
                Rational::new(Int::from(987654321i64), Int::from(1234567i64)).unwrap(),
            ),
        ];

        for prec in [64u64, 256, 1024] {
            for (r1, r2) in &pairs {
                let b1 = Ball::from_rational(r1, prec).unwrap();
                let b2 = Ball::from_rational(r2, prec).unwrap();
                assert!(encloses_rational(&b1, r1));
                assert!(encloses_rational(&b2, r2));

                assert!(encloses_rational(
                    &b1.add(&b2, prec).unwrap(),
                    &r1.add(r2).unwrap()
                ));
                assert!(encloses_rational(
                    &b1.sub(&b2, prec).unwrap(),
                    &r1.sub(r2).unwrap()
                ));
                assert!(encloses_rational(
                    &b1.mul(&b2, prec).unwrap(),
                    &r1.mul(r2).unwrap()
                ));
                assert!(encloses_rational(
                    &b1.sqr(prec).unwrap(),
                    &r1.mul(r1).unwrap()
                ));
                assert!(encloses_rational(
                    &b1.div(&b2, prec).unwrap(),
                    &r1.div(r2).unwrap()
                ));

                let p3 = r1.mul(r1).unwrap().mul(r1).unwrap();
                assert!(encloses_rational(&b1.pow_u64(3, prec).unwrap(), &p3));
            }
        }
    }

    #[test]
    fn ball_sqrt_and_bin_interval_roundtrip() {
        for n in [2u64, 3, 5, 7, 10, 1_000_003] {
            let b = Ball::from_int(Int::from(n));
            let s = b.sqrt(512).unwrap();
            let s2 = s.sqr(512).unwrap();
            assert!(encloses_rational(&s2, &Rational::from_int(Int::from(n))));

            let bi = s.to_bin_interval(256).unwrap();
            let b_back = Ball::from_bin_interval(&bi).unwrap();
            let back_sq = b_back.sqr(512).unwrap();
            assert!(encloses_rational(
                &back_sq,
                &Rational::from_int(Int::from(n))
            ));
        }
    }

    #[test]
    fn ball_sqrt_of_a_point_is_one_unit_wide() {
        // Midpoints shorter than the precision, as long, and longer than twice as many bits, with
        // exponents of both parities; the root of a square is exact.
        let long = Int::ONE.checked_shl(1_500).unwrap() + Int::from(12_345i64);
        let mids = [2u64, 3, 4, 7, 9, 144, 1_000_003, u64::MAX].map(Int::from);
        for mid in mids.iter().chain([&long]) {
            for exp in [-301i64, -300, -1, 0, 1, 300, 301] {
                for prec in [2u64, 63, 64, 65, 128, 129, 448] {
                    let x = Ball::from_dyadic(mid.clone(), exp);
                    let s = x.sqrt(prec).unwrap();
                    assert!(s.mid.bit_length() <= prec);
                    let value = x.to_exact_interval().unwrap();
                    let iv = s.to_exact_interval().unwrap();
                    let (lo, hi) = (iv.lo(), iv.hi());
                    assert!(
                        lo.mul(lo).unwrap() <= *value.lo() && *value.hi() <= hi.mul(hi).unwrap()
                    );
                    // The square of a dyadic is an odd square times an even power of two.
                    let twos = mid.trailing_zeros().unwrap();
                    let odd = mid.shr_floor(twos);
                    let root = odd.isqrt().unwrap();
                    let even = (exp + twos as i64) % 2 == 0;
                    let square = even && root.checked_mul(&root).unwrap() == odd;
                    if square && root.bit_length() <= prec {
                        assert!(s.rad.is_zero(), "{mid} {exp} {prec}");
                    } else {
                        // One unit of a midpoint of `prec` bits, two when a longer one was rounded.
                        assert_eq!(s.mid.bit_length(), prec);
                        let unit = Mag::two_pow(s.exp).unwrap();
                        let two_units = unit.add_ceil(unit).unwrap().to_rational().unwrap();
                        assert!(s.rad.to_rational().unwrap() <= two_units);
                        if mid.bit_length() < 2 * prec {
                            assert_eq!(s.rad, unit, "{mid} {exp} {prec}");
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn ball_sqrt_tells_a_square_from_a_number_that_ends_as_one() {
        // The root 2^127 + 2^32 has a square whose lowest limb is zero, as that of the square plus
        // 2^64, whose root has the same integer part.
        let root = Int::ONE.checked_shl(127).unwrap() + Int::from(1i64 << 32);
        let square = root.checked_mul(&root).unwrap();
        let exact = Ball::from_int(square.clone()).sqrt(128).unwrap();
        assert!(exact.rad.is_zero() && exact.mid == root);
        let next = Ball::from_int(square + Int::ONE.checked_shl(64).unwrap());
        let inexact = next.sqrt(128).unwrap();
        assert_eq!((inexact.mid, inexact.rad), (root, Mag::two_pow(0).unwrap()));
    }

    #[test]
    fn ball_from_a_dyadic_keeps_its_digits() {
        let dyadic = |n: i64, k: u64| {
            let den = Int::ONE.checked_shl(k).unwrap();
            Rational::new(Int::from(n), den).unwrap()
        };
        for (n, k, mid, exp) in [
            (3, 1, 3, -1),
            (-5, 0, -5, 0),
            (7, 300, 7, -300),
            (6, 2, 3, -1),
        ] {
            let ball = Ball::from_rational(&dyadic(n, k), 128).unwrap();
            assert_eq!(ball, Ball::from_dyadic(Int::from(mid), exp));
        }
        // A numerator longer than the precision is rounded.
        let long = dyadic(0x1234_5678_9ABC_DEF1, 7);
        let ball = Ball::from_rational(&long, 20).unwrap();
        assert!(
            ball.mid.bit_length() == 20 && !ball.rad.is_zero() && encloses_rational(&ball, &long)
        );
    }

    #[test]
    fn division_by_zero_and_negative_sqrt_rejected() {
        let zero_ball = Ball {
            mid: Int::from(1i64),
            exp: -10,
            rad: Mag::ONE,
        };
        let one = Ball::from_int(Int::ONE);
        assert!(matches!(
            one.div(&zero_ball, 64),
            Err(KernelError::DivisionByZero(_))
        ));
        assert!(matches!(
            Ball::from_int(Int::from(-4i64)).sqrt(64),
            Err(KernelError::InvalidArgument(_))
        ));
    }

    #[test]
    fn stress_500_random_enclosures_zero_escapes() {
        let mut state: u64 = 0x5EED_CAFE_BEEF_1234;
        let mut next_u64 = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };

        let iters: usize = if cfg!(miri) { 12 } else { 500 };
        let mut total_checks = 0usize;
        let mut div_checks = 0usize;
        let mut sqrt_checks = 0usize;
        for _ in 0..iters {
            let n1 = (next_u64() as i64) >> 20;
            let d1 = (next_u64() & 0xFFFFF) + 1;
            let n2 = (next_u64() as i64) >> 20;
            let d2 = (next_u64() & 0xFFFFF) + 1;
            let r1 = Rational::new(Int::from(n1), Int::from(d1)).unwrap();
            let r2 = Rational::new(Int::from(n2), Int::from(d2)).unwrap();
            let prec = 64 + (next_u64() % 256);

            let b1 = Ball::from_rational(&r1, prec).unwrap();
            let b2 = Ball::from_rational(&r2, prec).unwrap();

            assert!(encloses_rational(
                &b1.add(&b2, prec).unwrap(),
                &r1.add(&r2).unwrap()
            ));
            assert!(encloses_rational(
                &b1.sub(&b2, prec).unwrap(),
                &r1.sub(&r2).unwrap()
            ));
            assert!(encloses_rational(
                &b1.mul(&b2, prec).unwrap(),
                &r1.mul(&r2).unwrap()
            ));
            assert!(encloses_rational(
                &b1.sqr(prec).unwrap(),
                &r1.mul(&r1).unwrap()
            ));
            total_checks += 4;
            if !r2.numer().is_zero() {
                let q = b1.div(&b2, prec).unwrap();
                assert!(encloses_rational(&q, &r1.div(&r2).unwrap()));
                div_checks += 1;
                total_checks += 1;
            }
            if r1.numer().is_positive() {
                let s = b1.sqrt(prec).unwrap();
                assert!(encloses_rational(&s.sqr(prec).unwrap(), &r1));
                sqrt_checks += 1;
                total_checks += 1;
            }
        }
        // Deterministic seed yields all non-zero divisions and ~50% positive sqrts.
        assert_eq!(div_checks, iters);
        if !cfg!(miri) {
            assert!(sqrt_checks >= 200);
        } else {
            assert!(sqrt_checks >= 1);
        }
        assert_eq!(total_checks, 4 * iters + div_checks + sqrt_checks);
    }

    #[test]
    fn ball_elementary_functions_rigorous_enclosures() {
        let prec = 256u64;
        // 1. pi == 4 * atan(1)
        let pi = Ball::pi(prec).unwrap();
        let four_atan1 = Ball::from_int(Int::from(4u64))
            .mul(&Ball::from_int(Int::ONE).atan(prec).unwrap(), prec)
            .unwrap();
        let diff_pi = pi.sub(&four_atan1, prec).unwrap();
        assert!(encloses_rational(&diff_pi, &Rational::from_int(Int::ZERO)));

        // 2. e == exp(1) and ln(e) == 1
        let e = Ball::e(prec).unwrap();
        let exp1 = Ball::from_int(Int::ONE).exp(prec).unwrap();
        assert!(encloses_rational(
            &e.sub(&exp1, prec).unwrap(),
            &Rational::from_int(Int::ZERO)
        ));
        assert!(encloses_rational(
            &e.ln(prec).unwrap(),
            &Rational::from_int(Int::ONE)
        ));

        // 3. ln(2) == ln2 and exp(ln(x)) encloses x for rational x with non-zero ball radius
        let ln2 = Ball::ln2(prec).unwrap();
        let ln_of_2 = Ball::from_int(Int::from(2u64)).ln(prec).unwrap();
        assert!(encloses_rational(
            &ln2.sub(&ln_of_2, prec).unwrap(),
            &Rational::from_int(Int::ZERO)
        ));

        let r = Rational::new(Int::from(355i64), Int::from(113i64)).unwrap();
        let b = Ball::from_rational(&r, prec).unwrap();
        let back = b.ln(prec).unwrap().exp(prec).unwrap();
        assert!(encloses_rational(&back, &r));

        // 4. sin(x)^2 + cos(x)^2 encloses 1 for negative, zero, and positive balls
        for x_num in [-7i64, 0, 1, 5] {
            let xr = Rational::new(Int::from(x_num), Int::from(3i64)).unwrap();
            let xb = Ball::from_rational(&xr, prec).unwrap();
            let (s, c) = xb.sin_cos(prec).unwrap();
            let sum_sq = s
                .sqr(prec)
                .unwrap()
                .add(&c.sqr(prec).unwrap(), prec)
                .unwrap();
            assert!(encloses_rational(&sum_sq, &Rational::from_int(Int::ONE)));
        }

        // 5. Large-radius exp fallback (rad > 1/2) still encloses exp(m + rad) and exp(m - rad).
        let wide = Ball {
            mid: Int::from(2i64),
            exp: 0,
            rad: Mag::ONE, // [1, 3]
        };
        let exp_wide = wide.exp(128).unwrap();
        let e1 = Ball::from_int(Int::ONE)
            .exp(128)
            .unwrap()
            .to_exact_interval()
            .unwrap();
        let e3 = Ball::from_int(Int::from(3i64))
            .exp(128)
            .unwrap()
            .to_exact_interval()
            .unwrap();
        let ew = exp_wide.to_exact_interval().unwrap();
        assert!(ew.lo() <= e1.lo() && ew.hi() >= e3.hi());
    }

    /// A ball with a midpoint of up to 90 bits, 0 among them, and the radius 0 or one of any size
    /// beside it. Its ends are multiples of `2^-200`.
    fn random_ball(rng: &mut Random) -> Ball {
        let size = 1 + rng.below(90);
        let v = Int::from_limbs_le(&[rng.limb(), rng.limb()]).shr_floor(128 - size);
        let mid = match rng.below(9) {
            0 => Int::ZERO,
            i if i % 2 == 0 => v,
            _ => -v,
        };
        let exp = 10 - rng.below(90) as i64;
        let rad = match rng.below(5) {
            0 => Mag::ZERO,
            i => Mag {
                mant: 1 << 29 | rng.below(1 << 29) as u32,
                exp: exp + size as i64 - [70, 30, 6, 0][i as usize - 1],
            },
        };
        Ball { mid, exp, rad }
    }

    #[test]
    fn ball_atan2_holds_the_angles_of_its_box() {
        let mut rng = Random(560);
        let (mut narrow, mut refused) = (0, 0);
        for _ in 0..if cfg!(miri) { 40 } else { 6_000 } {
            let (y, x) = (random_ball(&mut rng), random_ball(&mut rng));
            let prec = [2, 16, 64, 130][rng.below(4) as usize];
            let (b, a) = (
                y.to_bin_interval(200).unwrap(),
                x.to_bin_interval(200).unwrap(),
            );
            let got = y.atan2(&x, prec);
            let want = match transcendentals::atan2_interval(&b, &a, 200) {
                Ok(want) => want,
                Err(_) => {
                    assert!(got.is_err(), "{y:?}, {x:?}");
                    refused += 1;
                    continue;
                }
            };
            let Ok(got) = got else {
                // Only a box that touches the axis from above.
                assert!(b.lo().is_zero() && !a.lo().is_positive(), "{y:?}, {x:?}");
                continue;
            };
            let got = got.to_bin_interval(200).unwrap();
            assert!(
                got.lo() <= want.lo() && want.hi() <= got.hi(),
                "{y:?}, {x:?}"
            );
            // With short radii, no wider than four times the range, and the precision.
            let far = |v: &Ball, w: &Ball| {
                let (v, w) = (v.abs_lower_mag().unwrap(), w.abs_lower_mag().unwrap());
                let least = v.larger(w).exp;
                y.rad.exp.max(x.rad.exp) < least - 4
            };
            if far(&y, &x) {
                let most = want.width_ulps().checked_mul(&Int::from(4)).unwrap();
                let unit = Int::ONE.checked_shl(204 - prec).unwrap();
                assert!(got.width_ulps() <= most + unit, "{y:?}, {x:?} at {prec}");
                narrow += 1;
            }
        }
        assert!(
            cfg!(miri) || narrow > 1_000 && refused > 500,
            "{narrow}, {refused}"
        );
    }

    #[test]
    fn ball_sqrt_complex_holds_the_root() {
        let mut rng = Random(562);
        let (mut roots, mut refused) = (0, 0);
        for _ in 0..if cfg!(miri) { 40 } else { 6_000 } {
            // (u + i v)^2 = u^2 - v^2 + 2 i u v, for u >= 0, and v >= 0 where u = 0.
            let mut number = || {
                let size = rng.below(45);
                Int::from(rng.below(1 << size))
            };
            let (u, v) = (number(), number());
            let v = if u.is_zero() || rng.below(2) == 0 {
                v
            } else {
                -v
            };
            let (e, prec) = (
                -(rng.below(60) as i64),
                [2, 16, 64, 130][rng.below(4) as usize],
            );
            let times = |a: &Int, b: &Int| a.checked_mul(b).unwrap();
            let (re, im) = (
                times(&u, &u) - times(&v, &v),
                times(&u, &v).checked_shl(1).unwrap(),
            );
            // Balls around it, at up to their radius.
            let exact = rng.below(3) == 0;
            let mut around = |v: Int| {
                let size = rng.below(1 + v.bit_length());
                if exact {
                    return Ball::from_dyadic(v, 2 * e);
                }
                let off = Int::from_limbs_le(&[rng.limb(), rng.limb()]).shr_floor(128 - size);
                let mid = if rng.below(2) == 0 { v + off } else { v - off };
                let rad = Mag::two_pow(2 * e + size as i64).unwrap();
                Ball {
                    mid,
                    exp: 2 * e,
                    rad,
                }
            };
            let (x, y) = (around(re), around(im));
            let Ok((a, b)) = x.sqrt_complex(&y, prec) else {
                assert!(!exact || u.is_zero() && v.is_zero(), "{u} + {v} i");
                refused += 1;
                continue;
            };
            let part = |v: &Int| Ball::from_dyadic(v.clone(), e).to_exact_interval().unwrap();
            assert!(
                encloses_rational(&a, part(&u).lo()),
                "{u} + {v} i: {x:?}, {y:?}"
            );
            assert!(
                encloses_rational(&b, part(&v).lo()),
                "{u} + {v} i: {x:?}, {y:?}"
            );
            roots += 1;
            if exact {
                let size = u.bit_length().max(v.bit_length()) as i64 + e;
                let most = Mag::two_pow(size + 2 - prec as i64).unwrap();
                assert!(
                    a.rad.larger(most) == most && b.rad.larger(most) == most,
                    "{u} + {v} i"
                );
            }
        }
        assert!(
            cfg!(miri) || roots > 3_000 && refused > 100,
            "{roots}, {refused}"
        );
    }

    #[test]
    fn mutation_killers_elementary_radius_and_cos_vs_sin() {
        let prec = 128u64;
        // 1. Kills `cos` returning `sin` (and vice versa): cos(0) == 1, sin(0) == 0.
        let zero = Ball::from_int(Int::ZERO);
        let c0 = zero.cos(prec).unwrap();
        let s0 = zero.sin(prec).unwrap();
        assert!(encloses_rational(&c0, &Rational::from_int(Int::ONE)));
        assert!(!encloses_rational(&c0, &Rational::from_int(Int::ZERO)));
        assert!(encloses_rational(&s0, &Rational::from_int(Int::ZERO)));
        assert!(!encloses_rational(&s0, &Rational::from_int(Int::ONE)));

        // 2. Kills omitting radius propagation in sin, cos, atan, exp, ln:
        //    Take ball x = [1 - 1/16, 1 + 1/16] = [15/16, 17/16].
        //    Its image f(x) MUST enclose both f(15/16) and f(17/16).
        let x = Ball {
            mid: Int::ONE,
            exp: 0,
            rad: Mag::two_pow(-4).unwrap(),
        };
        let lo_pt = Ball::from_dyadic(Int::from(15i64), -4);
        let hi_pt = Ball::from_dyadic(Int::from(17i64), -4);

        let check_encloses_endpoints = |img: &Ball, f_lo: &Ball, f_hi: &Ball| {
            let iv = img.to_exact_interval().unwrap();
            let iv_lo = f_lo.to_exact_interval().unwrap();
            let iv_hi = f_hi.to_exact_interval().unwrap();
            assert!(iv.lo() <= iv_lo.lo() && iv.hi() >= iv_lo.hi());
            assert!(iv.lo() <= iv_hi.lo() && iv.hi() >= iv_hi.hi());
        };

        check_encloses_endpoints(
            &x.sin(prec).unwrap(),
            &lo_pt.sin(prec).unwrap(),
            &hi_pt.sin(prec).unwrap(),
        );
        check_encloses_endpoints(
            &x.cos(prec).unwrap(),
            &lo_pt.cos(prec).unwrap(),
            &hi_pt.cos(prec).unwrap(),
        );
        check_encloses_endpoints(
            &x.atan(prec).unwrap(),
            &lo_pt.atan(prec).unwrap(),
            &hi_pt.atan(prec).unwrap(),
        );
        check_encloses_endpoints(
            &x.exp(prec).unwrap(),
            &lo_pt.exp(prec).unwrap(),
            &hi_pt.exp(prec).unwrap(),
        );
        check_encloses_endpoints(
            &x.ln(prec).unwrap(),
            &lo_pt.ln(prec).unwrap(),
            &hi_pt.ln(prec).unwrap(),
        );

        // 3. Strictly positive balls near zero X_j = [2^-j, 2 + 2^-j] across all 39 (p, j) pairs
        //    (covering j < 30, j = 30, j = p + 32, j = p + 33, up to j = 1024).
        //    Checked against an independent rational oracle derived from `constants::ln2_interval`
        //    (NOT `Ball::ln`):
        //      ln(2^-j) = -j * ln(2) <= -j * ln2_lo
        //      ln(2 + 2^-j) = ln(2) + ln(1 + 2^-(j+1)) > ln2_lo + 2^-(j+1) - 2^-(2j+3).
        let ln2_bits: u64 = if cfg!(miri) { 128 } else { 1280 };
        let ln2_bin = constants::ln2_interval(ln2_bits as i64).unwrap();
        let ln2_den = Int::ONE.checked_shl(ln2_bits).unwrap();
        let ln2_lo_r = Rational::new(ln2_bin.lo().clone(), ln2_den.clone()).unwrap();
        let ln2_hi_r = Rational::new(ln2_bin.hi().clone(), ln2_den).unwrap();
        let p_list: &[u64] = if cfg!(miri) {
            &[16, 64]
        } else {
            &[16, 96, 256]
        };
        let j_list: &[u64] = if cfg!(miri) {
            &[28, 30, 60]
        } else {
            &[28, 29, 30, 48, 49, 60, 128, 129, 255, 288, 289, 512, 1024]
        };
        let mut checked_pairs = 0usize;
        for &p_test in p_list {
            for &j in j_list {
                let xj = Ball {
                    mid: Int::ONE.checked_shl(j).unwrap() + Int::ONE,
                    exp: -(j as i64),
                    rad: Mag::ONE,
                };
                let ln_xj = xj.ln(p_test).unwrap().to_exact_interval().unwrap();
                let target_lo_upper = ln2_lo_r
                    .mul(&Rational::from_int(Int::from(-(j as i64))))
                    .unwrap();
                let t = Rational::new(Int::ONE, Int::ONE.checked_shl(j + 1).unwrap()).unwrap();
                let half_t2 =
                    Rational::new(Int::ONE, Int::ONE.checked_shl(2 * j + 3).unwrap()).unwrap();
                let target_hi_lower = ln2_lo_r.add(&t).unwrap().sub(&half_t2).unwrap();
                let target_hi_upper = ln2_hi_r.add(&t).unwrap();
                // Necessary containment against independent rational oracle:
                assert!(ln_xj.lo() <= &target_lo_upper);
                assert!(ln_xj.hi() >= &target_hi_lower);
                // Sanity: result is strictly wider than a single point and brackets 0.
                assert!(ln_xj.lo() < &target_hi_upper);
                checked_pairs += 1;
            }
        }
        assert_eq!(checked_pairs, p_list.len() * j_list.len());
    }

    #[test]
    fn ball_elementary_domain_rejection_and_branch_boundaries() {
        let prec = 64u64;
        // 1. `Ball::ln` must reject 0, negative midpoints, [0, 2] (lo == 0), and [-1/4, 7/4] (lo < 0).
        let bad_ln_inputs = [
            Ball::from_int(Int::ZERO),
            Ball::from_int(Int::from(-2i64)),
            Ball {
                mid: Int::ONE,
                exp: 0,
                rad: Mag::ONE,
            },
            Ball {
                mid: Int::from(3i64),
                exp: -2,
                rad: Mag::ONE,
            },
        ];
        for b in &bad_ln_inputs {
            assert!(matches!(b.ln(prec), Err(KernelError::InvalidArgument(_))));
        }

        // 2. `Ball::exp` on both sides of the `rad = 1/2` branch boundary plus wide radius `r = 3/2`:
        //    kills E2 (raising the fast-path cutoff to r < 2, where e^r - 1 > 2r fails at r = 3/2).
        let below_half = Ball {
            mid: Int::ONE,
            exp: 0,
            rad: Mag {
                mant: (1 << 30) - 1,
                exp: -1,
            },
        };
        let exact_half = Ball {
            mid: Int::ONE,
            exp: 0,
            rad: Mag::two_pow(-1).unwrap(),
        };
        let wide_three_halves = Ball {
            mid: Int::ONE,
            exp: 0,
            rad: Mag::from_int_abs_ceil(&Int::from(3u64), -1).unwrap(),
        };
        for b in [&below_half, &exact_half, &wide_three_halves] {
            let iv = b.to_exact_interval().unwrap();
            let lo_pt = Ball::from_rational(iv.lo(), prec).unwrap();
            let hi_pt = Ball::from_rational(iv.hi(), prec).unwrap();
            let img = b.exp(prec).unwrap().to_exact_interval().unwrap();
            let e_lo = lo_pt.exp(prec).unwrap().to_exact_interval().unwrap();
            let e_hi = hi_pt.exp(prec).unwrap().to_exact_interval().unwrap();
            assert!(img.lo() <= e_lo.lo() && img.hi() >= e_hi.hi());
        }

        // 3. Negative arguments & parity identities for exp, atan, sin, cos.
        let neg_x = Ball {
            mid: Int::from(-3i64),
            exp: -2,
            rad: Mag::two_pow(-6).unwrap(),
        };
        let pos_x = neg_x.neg();
        let prod_exp = neg_x
            .exp(prec)
            .unwrap()
            .mul(&pos_x.exp(prec).unwrap(), prec)
            .unwrap();
        assert!(encloses_rational(&prod_exp, &Rational::from_int(Int::ONE)));
        let sum_atan = neg_x
            .atan(prec)
            .unwrap()
            .add(&pos_x.atan(prec).unwrap(), prec)
            .unwrap();
        assert!(encloses_rational(&sum_atan, &Rational::from_int(Int::ZERO)));
        let (sn, cn) = neg_x.sin_cos(prec).unwrap();
        let (sp, cp) = pos_x.sin_cos(prec).unwrap();
        assert!(encloses_rational(
            &sn.add(&sp, prec).unwrap(),
            &Rational::from_int(Int::ZERO)
        ));
        assert!(encloses_rational(
            &cn.sub(&cp, prec).unwrap(),
            &Rational::from_int(Int::ZERO)
        ));
        let pyth = sn
            .sqr(prec)
            .unwrap()
            .add(&cn.sqr(prec).unwrap(), prec)
            .unwrap();
        assert!(encloses_rational(&pyth, &Rational::from_int(Int::ONE)));
    }

    #[test]
    fn mutation_killers_r1_r2_pow0_and_extreme_exponents() {
        // 1. Kills removing `r1 * r2` from `Ball::mul`: [-1, 1] * [-1, 1] must enclose +1 and -1.
        let unit_zero = Ball {
            mid: Int::ZERO,
            exp: 0,
            rad: Mag::ONE,
        };
        let prod = unit_zero.mul(&unit_zero, 64).unwrap();
        assert!(!prod.rad.is_zero());
        assert!(encloses_rational(&prod, &Rational::from_int(Int::ONE)));
        assert!(encloses_rational(
            &prod,
            &Rational::from_int(Int::from(-1i64))
        ));

        // 2. Kills returning 0 in `pow_u64(0)`: x^0 == 1 for all x (including 0, negative, positive).
        for x in [-7i64, 0, 1, 42] {
            let p0 = Ball::from_int(Int::from(x)).pow_u64(0, 64).unwrap();
            assert!(encloses_rational(&p0, &Rational::from_int(Int::ONE)));
            assert!(!encloses_rational(&p0, &Rational::from_int(Int::ZERO)));
        }

        // 3. Zero-midpoint division: [-1, 1] / [2, 2] must enclose 1/2 and -1/2.
        let two = Ball::from_int(Int::from(2i64));
        let half_ball = unit_zero.div(&two, 64).unwrap();
        assert!(encloses_rational(
            &half_ball,
            &Rational::new(Int::ONE, Int::from(2i64)).unwrap()
        ));
        assert!(encloses_rational(
            &half_ball,
            &Rational::new(Int::from(-1i64), Int::from(2i64)).unwrap()
        ));

        // 4. Extreme i64 exponent boundaries in Mag must never panic or wrap,
        //    and must return mathematically exact exponents (kills overflow regressions).
        let huge_mag = Mag {
            mant: MAG_HALF as u32,
            exp: i64::MAX,
        };
        let huge_sq_lo = huge_mag.sqrt_lower();
        assert!(!huge_sq_lo.is_zero());
        assert_eq!(huge_sq_lo.exp, 4_611_686_018_427_387_904);
        let huge_sq_hi = huge_mag.sqrt_ceil().unwrap();
        assert_eq!(huge_sq_hi.exp, 4_611_686_018_427_387_904);

        // Distinct mantissas at i64::MIN trigger lshift=29 normalization in sub_lower:
        // must saturate conservatively to ZERO without overflowing `exp - lshift`.
        let tiny_hi = Mag {
            mant: (MAG_HALF + 1) as u32,
            exp: i64::MIN,
        };
        let tiny_lo = Mag {
            mant: MAG_HALF as u32,
            exp: i64::MIN,
        };
        assert_eq!(tiny_hi.sub_lower(tiny_lo), Mag::ZERO);
        assert!(!tiny_lo.sqrt_lower().is_zero());
        assert!(tiny_lo.sqrt_ceil().is_ok());
        // `add_lower` at i64::MAX must saturate cleanly without overflow.
        let max_sum = huge_mag.add_lower(huge_mag);
        assert_eq!(max_sum.exp, i64::MAX);

        // 5. Extreme `prec` in `Ball::sqrt` must return Err(TooLarge), never wrap `2*p + 4`.
        assert!(matches!(
            Ball::from_int(Int::from(2i64)).sqrt(1u64 << 63),
            Err(KernelError::TooLarge)
        ));

        // 6. Full 39-pair matrix for near-zero balls X_j = [2^-j, 2 + 2^-j] and -X_j:
        //    Checks BOTH exact endpoints on sqrt(X_j), 1/X_j, and 1/(-X_j) (117 inclusions),
        //    plus strict width bound on sqrt(X_60) (upper bound < 2, down from > 10^9).
        let one = Ball::from_int(Int::ONE);
        let one_r = Rational::from_int(Int::ONE);
        let precisions: &[u64] = if cfg!(miri) {
            &[16, 96]
        } else {
            &[16, 96, 256]
        };
        let exponents: &[u64] = if cfg!(miri) {
            &[28, 30, 60, 128]
        } else {
            &[28, 29, 30, 48, 49, 60, 128, 129, 255, 288, 289, 512, 1024]
        };
        for &prec in precisions {
            for &j in exponents {
                let xj = Ball {
                    mid: Int::ONE.checked_shl(j).unwrap() + Int::ONE,
                    exp: -(j as i64),
                    rad: Mag::ONE,
                };
                let xj_iv = xj.to_exact_interval().unwrap();
                let lo_r = xj_iv.lo().clone();
                let hi_r = xj_iv.hi().clone();

                // sqrt(X_j) encloses BOTH exact endpoints [sqrt(lo), sqrt(hi)]
                let s = xj.sqrt(prec).unwrap();
                let s_iv = s.to_exact_interval().unwrap();
                assert!(!s_iv.hi().numer().is_negative());
                // Check lo_s <= sqrt(lo) (either lo_s <= 0 or lo_s^2 <= lo) and hi_s^2 >= hi.
                if s_iv.lo().numer().is_positive() {
                    let lo_sq = s_iv.lo().mul(s_iv.lo()).unwrap();
                    assert!(lo_sq <= lo_r);
                }
                let hi_sq = s_iv.hi().mul(s_iv.hi()).unwrap();
                assert!(hi_sq >= hi_r);

                // 1 / X_j encloses BOTH exact endpoints [1/hi, 1/lo]
                let inv_pos = one.div(&xj, prec).unwrap();
                assert!(encloses_rational(&inv_pos, &one_r.div(&hi_r).unwrap()));
                assert!(encloses_rational(&inv_pos, &one_r.div(&lo_r).unwrap()));

                // 1 / (-X_j) encloses BOTH exact endpoints [-1/lo, -1/hi]
                let neg_xj = xj.neg();
                let inv_neg = one.div(&neg_xj, prec).unwrap();
                let neg_lo_inv = one_r.div(&lo_r).unwrap().neg();
                let neg_hi_inv = one_r.div(&hi_r).unwrap().neg();
                assert!(encloses_rational(&inv_neg, &neg_lo_inv));
                assert!(encloses_rational(&inv_neg, &neg_hi_inv));
            }
        }

        // Tightness regression: sqrt(X_60) at 96 bits must have upper endpoint < 2 (in fact < 1.42),
        // eliminating the 10^9 blowup from dividing by sqrt(m - r).
        let x60 = Ball {
            mid: Int::ONE.checked_shl(60).unwrap() + Int::ONE,
            exp: -60,
            rad: Mag::ONE,
        };
        let s60_iv = x60.sqrt(96).unwrap().to_exact_interval().unwrap();
        assert!(s60_iv.hi() < &Rational::from_int(Int::from(2i64)));

        // 7. Kills BOTH surviving `abs_lower_mag` mutants (selecting farthest endpoint OR returning Mag::ONE):
        //    Direct verification on positive & negative near-zero balls AND small (< 1) denominators.
        for &sign in &[1i64, -1i64] {
            let b = if sign > 0 { x60.clone() } else { x60.neg() };
            let low = b.abs_lower_mag().unwrap();
            assert!(!low.is_zero());
            let low_r = low.to_rational().unwrap();
            let closest = Rational::new(Int::ONE, Int::ONE.checked_shl(60).unwrap()).unwrap();
            assert!(low_r <= closest);
            assert!(low_r < Rational::from_int(Int::ONE));
        }
        // Small denominator [1/8, 3/8] (fast path) and [-3/8, -1/8]: 1 / [1/8, 3/8] = [8/3, 8].
        // Replacing lower bound by Mag::ONE underestimates rad by 8x and misses endpoint 8!
        let small_pos = Ball {
            mid: Int::ONE,
            exp: -2,
            rad: Mag::two_pow(-3).unwrap(),
        };
        assert!(
            small_pos.abs_lower_mag().unwrap().to_rational().unwrap()
                <= Rational::new(Int::ONE, Int::from(8i64)).unwrap()
        );
        let inv_small = one.div(&small_pos, 64).unwrap();
        assert!(encloses_rational(
            &inv_small,
            &Rational::from_int(Int::from(8i64))
        ));
        assert!(encloses_rational(
            &inv_small,
            &Rational::new(Int::from(8i64), Int::from(3i64)).unwrap()
        ));
        let inv_small_neg = one.div(&small_pos.neg(), 64).unwrap();
        assert!(encloses_rational(
            &inv_small_neg,
            &Rational::from_int(Int::from(-8i64))
        ));
        assert!(encloses_rational(
            &inv_small_neg,
            &Rational::new(Int::from(-8i64), Int::from(3i64)).unwrap()
        ));
    }

    #[test]
    fn mag_rounding_bounds_verified_against_exact_rationals() {
        let zero_r = Rational::from_int(Int::ZERO);
        let tighten_factor =
            Rational::new(Int::from((1u64 << 28) + 1), Int::from(1u64 << 28)).unwrap();

        // 1. Exact conversion from Int * 2^exp_shift: floor <= |x| * 2^e <= ceil, and tight within 2^-28.
        let sample_ints = [
            Int::ZERO,
            Int::ONE,
            Int::from(-1i64),
            Int::from((1i64 << 29) - 1),
            Int::from(1i64 << 29),
            Int::from((1i64 << 30) - 1),
            Int::from(1i64 << 30),
            Int::from((1i64 << 30) + 1),
            Int::from(i64::MAX),
            Int::from(i64::MIN),
            Int::ONE.checked_shl(100).unwrap() + Int::from(12345i64),
            -(Int::ONE.checked_shl(100).unwrap() + Int::from(1i64)),
        ];
        let shifts: &[i64] = if cfg!(miri) {
            &[-17, 0, 19]
        } else {
            &[-64, -17, -1, 0, 1, 19, 64]
        };
        for x in &sample_ints {
            for &e in shifts {
                let exact = if e >= 0 {
                    Rational::from_int(x.abs().checked_shl(e as u64).unwrap())
                } else {
                    Rational::new(x.abs(), Int::ONE.checked_shl((-e) as u64).unwrap()).unwrap()
                };
                let up = Mag::from_int_abs_ceil(x, e).unwrap();
                let lo = Mag::from_int_abs_floor(x, e).unwrap();
                let up_r = up.to_rational().unwrap();
                let lo_r = lo.to_rational().unwrap();
                assert!(
                    lo_r <= exact,
                    "Mag::from_int_abs_floor exceeded exact value"
                );
                assert!(
                    up_r >= exact,
                    "Mag::from_int_abs_ceil fell below exact value"
                );
                if exact == zero_r {
                    assert!(up.is_zero() && lo.is_zero());
                } else {
                    assert!(up_r <= exact.mul(&tighten_factor).unwrap());
                }
            }
        }

        // 2. Binary and unary Mag arithmetic checked against exact Rational results.
        const MAG_MIN: u32 = 1 << 29;
        const MAG_MAX: u32 = (1 << 30) - 1;
        let mags = [
            Mag::ZERO,
            Mag {
                mant: MAG_MIN,
                exp: -100,
            },
            Mag {
                mant: MAG_MAX,
                exp: -31,
            },
            Mag {
                mant: MAG_MIN,
                exp: -1,
            },
            Mag {
                mant: MAG_MIN + 1,
                exp: 0,
            },
            Mag {
                mant: MAG_MAX,
                exp: 0,
            },
            Mag {
                mant: (MAG_MIN + MAG_MAX) / 2,
                exp: 1,
            },
            Mag {
                mant: MAG_MAX,
                exp: 30,
            },
            Mag {
                mant: MAG_MIN + 7,
                exp: 31,
            },
            Mag {
                mant: MAG_MAX - 1,
                exp: 100,
            },
        ];
        for &a in &mags {
            let ar = a.to_rational().unwrap();
            let sq_hi = a.sqrt_ceil().unwrap().to_rational().unwrap();
            let sq_lo = a.sqrt_lower().to_rational().unwrap();
            assert!(sq_lo.mul(&sq_lo).unwrap() <= ar);
            assert!(sq_hi.mul(&sq_hi).unwrap() >= ar);

            for &b in &mags {
                let br = b.to_rational().unwrap();
                let sum = ar.add(&br).unwrap();
                let add_hi = a.add_ceil(b).unwrap().to_rational().unwrap();
                let add_lo = a.add_lower(b).to_rational().unwrap();
                assert!(add_lo <= sum);
                assert!(add_hi >= sum);

                let sub_lo = a.sub_lower(b).to_rational().unwrap();
                if ar >= br {
                    assert!(sub_lo <= ar.sub(&br).unwrap());
                } else {
                    assert_eq!(sub_lo, zero_r);
                }

                let prod = ar.mul(&br).unwrap();
                let mul_hi = a.mul_ceil(b).unwrap().to_rational().unwrap();
                assert!(mul_hi >= prod);

                if !b.is_zero() {
                    let quot = ar.div(&br).unwrap();
                    let div_hi = a.div_ceil(b).unwrap().to_rational().unwrap();
                    let div_lo = a.div_lower(b).unwrap().to_rational().unwrap();
                    assert!(div_lo <= quot);
                    assert!(div_hi >= quot);
                } else {
                    assert!(matches!(a.div_ceil(b), Err(KernelError::DivisionByZero(_))));
                    assert!(matches!(
                        a.div_lower(b),
                        Err(KernelError::DivisionByZero(_))
                    ));
                }
            }
        }
    }

    #[test]
    fn certified_neg_log10_tenths_boundaries_and_tanh_sinh_tails() {
        let assert_exact_tenths = |u: &Rational, expected: i64| {
            let got = certified_neg_log10_tenths(u).unwrap();
            assert_eq!(got, Some(expected));
            let ten = Int::from(10u64);
            let a10 = u.numer().checked_pow(10).unwrap();
            let b10 = u.denom().checked_pow(10).unwrap();
            let check = |k: i64| -> bool {
                if k >= 0 {
                    a10.checked_mul(&ten.checked_pow(k as u64).unwrap())
                        .unwrap()
                        <= b10
                } else {
                    a10 <= b10
                        .checked_mul(&ten.checked_pow(k.unsigned_abs()).unwrap())
                        .unwrap()
                }
            };
            assert!(check(expected), "outward bound violated for k={expected}");
            assert!(!check(expected + 1), "bound not maximal for k={expected}");
        };

        // Negative upper bounds must be rejected; exact zero returns None.
        assert!(matches!(
            certified_neg_log10_tenths(&Rational::from_int(Int::from(-1i64))),
            Err(KernelError::InvalidArgument(_))
        ));
        assert_eq!(
            certified_neg_log10_tenths(&Rational::from_int(Int::ZERO)).unwrap(),
            None
        );

        // 2^-60 ~ 10^-18.0618 -> certified outward bound MUST be 10^-18.0 (k=180), never 18.1.
        let two_m60 = Rational::new(Int::ONE, Int::ONE.checked_shl(60).unwrap()).unwrap();
        assert_exact_tenths(&two_m60, 180);

        // 0.99 * 2^-60 ~ 10^-18.066 -> still strictly > 10^-18.1, so k=180.
        let almost_two_m60 = Rational::new(
            Int::from(99u64),
            Int::from(100u64)
                .checked_mul(&Int::ONE.checked_shl(60).unwrap())
                .unwrap(),
        )
        .unwrap();
        assert_exact_tenths(&almost_two_m60, 180);

        // Exact 10^-18 and both sides of the tenth boundary.
        let ten18 = Int::from(10u64).checked_pow(18).unwrap();
        let ten25 = Int::from(10u64).checked_pow(25).unwrap();
        let ten7 = Int::from(10u64).checked_pow(7).unwrap();
        assert_exact_tenths(&Rational::new(Int::ONE, ten18).unwrap(), 180);
        assert_exact_tenths(
            &Rational::new(&ten7 + &Int::ONE, ten25.clone()).unwrap(),
            179,
        );
        assert_exact_tenths(&Rational::new(&ten7 - &Int::ONE, ten25).unwrap(), 180);

        // Values >= 1 (negative k): 1 -> 0, 2 -> -4 (10^0.3 < 2 <= 10^0.4),
        // 10 -> -10, 10 + 1/1000 -> -11.
        assert_exact_tenths(&Rational::from_int(Int::ONE), 0);
        assert_exact_tenths(&Rational::from_int(Int::from(2u64)), -4);
        assert_exact_tenths(&Rational::from_int(Int::from(10u64)), -10);
        assert_exact_tenths(
            &Rational::new(Int::from(10_001u64), Int::from(1_000u64)).unwrap(),
            -11,
        );

        // Continuous tanh-sinh tail bounds outside [a, 1 - a], a = 1 / (1 + exp(pi * sinh(T))):
        // certifies the reported T = 3 and T = 4 tail bounds inside CI `cargo test`.
        let upper_rat = |b: &Ball| -> Rational {
            Mag::from_int_abs_ceil(&b.mid, b.exp)
                .unwrap()
                .add_ceil(b.rad)
                .unwrap()
                .to_rational()
                .unwrap()
        };
        let cases: &[(i64, u64, i64, i64, i64)] = if cfg!(miri) {
            &[(3, 96, 136, 65, 121)]
        } else {
            &[(3, 256, 136, 65, 121), (4, 256, 372, 183, 352)]
        };
        let one = Ball::from_int(Int::ONE);
        let two = Ball::from_int(Int::from(2u64));
        let half = Ball::from_dyadic(Int::ONE, -1);
        for &(t_val, prec, exp_a, exp_inv_sqrt, exp_ln) in cases {
            let work_prec = prec + 64;
            let pi = Ball::pi(work_prec).unwrap();
            let t = Ball::from_int(Int::from(t_val));
            let et = t.exp(work_prec).unwrap();
            let emt = t.neg().exp(work_prec).unwrap();
            let sinh_t = et
                .sub(&emt, work_prec)
                .unwrap()
                .mul(&half, work_prec)
                .unwrap();
            let e_neg = pi
                .mul(&sinh_t, work_prec)
                .unwrap()
                .neg()
                .exp(work_prec)
                .unwrap();
            let a = e_neg
                .div(&one.add(&e_neg, work_prec).unwrap(), work_prec)
                .unwrap();
            let one_minus_a = one.sub(&a, work_prec).unwrap();

            let tail_inv_sqrt = two
                .mul(&a.sqrt(work_prec).unwrap(), work_prec)
                .unwrap()
                .add(
                    &two.mul(
                        &one.sub(&one_minus_a.sqrt(work_prec).unwrap(), work_prec)
                            .unwrap(),
                        work_prec,
                    )
                    .unwrap(),
                    work_prec,
                )
                .unwrap();

            let ln_a = a.ln(work_prec).unwrap();
            let ln_1ma = one_minus_a.ln(work_prec).unwrap();
            let tail_abs_ln = a
                .mul(&one.sub(&ln_a, work_prec).unwrap(), work_prec)
                .unwrap()
                .add(&a, work_prec)
                .unwrap()
                .add(&one_minus_a.mul(&ln_1ma, work_prec).unwrap(), work_prec)
                .unwrap();

            assert_exact_tenths(&upper_rat(&a), exp_a);
            assert_exact_tenths(&upper_rat(&tail_inv_sqrt), exp_inv_sqrt);
            assert_exact_tenths(&upper_rat(&tail_abs_ln), exp_ln);
        }
    }

    /// The endpoints of a ball at `bits` fractional bits, `floor((m - r) 2^bits)` and
    /// `ceil((m + r) 2^bits)`, from both on an exponent fine enough to hold them exactly (#441).
    fn exact_endpoints(b: &Ball, bits: u64) -> (Int, Int) {
        let a = i128::from(b.exp) + i128::from(bits);
        let rb = i128::from(b.rad.exp) - i128::from(MAG_BITS) + i128::from(bits);
        let fine = a.min(rb).min(0);
        let m = b.mid.checked_shl(u64::try_from(a - fine).unwrap()).unwrap();
        let r = Int::from(u64::from(b.rad.mant))
            .checked_shl(u64::try_from(rb - fine).unwrap())
            .unwrap();
        let k = u64::try_from(-fine).unwrap();
        ((m.clone() - &r).shr_floor(k), (m + &r).shr_ceil(k))
    }

    #[test]
    fn to_bin_interval_rounds_each_endpoint_once() {
        // Midpoints, exponents and radii on both sides of the scale of the output, against the
        // exact endpoints: 706,563 balls and precisions (a few under Miri). The conversion of
        // 4.1.0, which rounded the midpoint and the radius apart, encloses every result, and is
        // wider in 109,314 of them.
        let mants = [1u32 << 29, (1 << 29) + 1, 3 << 28, (1 << 30) - 1];
        let (mids, exps, rexps, precisions) = if cfg!(miri) {
            (-2i64..=2, -2i64..=1, -2i64..=1, 0u64..=2)
        } else {
            (-40i64..=40, -8i64..=4, -12i64..=2, 0u64..=10)
        };
        let mut cases = 0u64;
        let mut tighter = 0u64;
        for mid in mids {
            for exp in exps.clone() {
                let radii = std::iter::once(Mag::ZERO).chain(
                    mants
                        .iter()
                        .flat_map(|&mant| rexps.clone().map(move |exp| Mag { mant, exp })),
                );
                for rad in radii {
                    let ball = Ball {
                        mid: Int::from(mid),
                        exp,
                        rad,
                    };
                    for bits in precisions.clone() {
                        let iv = ball.to_bin_interval(bits).unwrap();
                        let (lo, hi) = exact_endpoints(&ball, bits);
                        assert_eq!((iv.lo(), iv.hi()), (&lo, &hi), "{ball:?} at {bits} bits");
                        let a = i128::from(exp) + i128::from(bits);
                        let (m_lo, m_hi) = shift_int_floor_ceil(&ball.mid, a).unwrap();
                        let r_up = if rad.is_zero() {
                            Int::ZERO
                        } else {
                            let b = i128::from(rad.exp) - i128::from(MAG_BITS) + i128::from(bits);
                            shift_int_floor_ceil(&Int::from(u64::from(rad.mant)), b)
                                .unwrap()
                                .1
                        };
                        let (old_lo, old_hi) = (m_lo - &r_up, m_hi + &r_up);
                        assert!(old_lo <= lo && hi <= old_hi);
                        tighter += u64::from(old_lo != lo || old_hi != hi);
                        cases += 1;
                    }
                }
            }
        }
        if !cfg!(miri) {
            assert_eq!((cases, tighter), (706_563, 109_314));
        }
    }

    #[test]
    fn an_interval_comes_back_from_its_ball() {
        // [n, n + w] at p bits, as a ball and back at p bits: the conversion of 4.1.0 gave
        // [n - 1, n + w + 1] whenever w was odd.
        for n in [-5i64, -1, 0, 1, 7, 1 << 40] {
            for w in [1i64, 2, 3, 5] {
                for p in [0u64, 1, 8, 31, 64, 200] {
                    let iv = BinInterval::with_bits(Int::from(n), Int::from(n + w), i128::from(p))
                        .unwrap();
                    let back = Ball::from_bin_interval(&iv)
                        .unwrap()
                        .to_bin_interval(p)
                        .unwrap();
                    assert_eq!(
                        (back.lo(), back.hi()),
                        (iv.lo(), iv.hi()),
                        "[{n}, {}] at {p} bits",
                        n + w
                    );
                }
            }
        }
    }

    #[test]
    fn extreme_exponents_cost_nothing_more() {
        // A radius 10^6 bits finer than the midpoint, and a midpoint 10^6 bits finer than the
        // radius: the finer one is rounded to the unit of the coarser one, never shifted up.
        let fine = Mag {
            mant: 1 << 29,
            exp: -1_000_000,
        };
        let ball = Ball {
            mid: Int::from(3i64),
            exp: -1,
            rad: fine,
        };
        let iv = ball.to_bin_interval(0).unwrap();
        assert_eq!((iv.lo(), iv.hi()), (&Int::from(1i64), &Int::from(2i64)));
        let iv = ball.to_bin_interval(1).unwrap();
        assert_eq!((iv.lo(), iv.hi()), (&Int::from(2i64), &Int::from(4i64)));
        let tiny_mid = Ball {
            mid: Int::from(1i64),
            exp: -1_000_000,
            rad: Mag::ONE,
        };
        let iv = tiny_mid.to_bin_interval(4).unwrap();
        assert_eq!((iv.lo(), iv.hi()), (&Int::from(-16i64), &Int::from(17i64)));
    }

    /// One of the seven operations of the matrix of the audit of 4.1.0 (C02) at `p + g` bits, on
    /// balls converted to `p` bits, or on intervals rounded outward to `p` bits.
    fn guard_case(
        x: &BinInterval,
        y: &BinInterval,
        op: &str,
        ball: bool,
        p: i64,
        g: i64,
    ) -> BinInterval {
        let k = p + g;
        let u = k as u64;
        if ball {
            let a = Ball::from_bin_interval(x).unwrap();
            let b = Ball::from_bin_interval(y).unwrap();
            let v = match op {
                "mul" => a.mul(&b, u),
                "div" => a.div(&b, u),
                "sqrt" => a.sqrt(u),
                "ln" => a.ln(u),
                "exp" => a.exp(u),
                "sin" => a.sin(u),
                _ => {
                    let mut s = a;
                    for _ in 0..16 {
                        s = s.mul(&b, u).unwrap().add(&b, u).unwrap();
                    }
                    Ok(s)
                }
            };
            v.unwrap().to_bin_interval(p as u64).unwrap()
        } else {
            let v = match op {
                "mul" => crate::bin_interval::iv_mul(x, y, k),
                "div" => crate::bin_interval::iv_div(x, y, k),
                "sqrt" => crate::bin_interval::iv_sqrt(x, k),
                "ln" => transcendentals::ln_interval(x, k),
                "exp" => constants::exp_interval(x, k),
                "sin" => transcendentals::sin_cos_interval(x, k).map(|z| z.0),
                _ => {
                    let mut s = x.clone();
                    for _ in 0..16 {
                        s = crate::bin_interval::iv_mul(&s, y, k).unwrap();
                        s = crate::bin_interval::iv_add(&s, y, k).unwrap();
                    }
                    Ok(s)
                }
            }
            .unwrap();
            BinInterval::new(v.lo().shr_floor(g as u64), v.hi().shr_ceil(g as u64), p).unwrap()
        }
    }

    #[test]
    #[cfg_attr(miri, ignore)]
    fn balls_and_bin_intervals_agree_with_twelve_guard_bits() {
        // The matrix of C02: x = 7/11 and y = 5/7 at p + 32 bits, seven operations, p from 32 to
        // 16,384 bits (the elementary functions up to 4,096): 53 cases. With 12 guard bits, the
        // ball converted to p bits is the interval computed with the same guard and rounded
        // outward to p bits, in each case; with the conversion of 4.1.0, in none.
        let mut cases = 0;
        for p in [32i64, 64, 128, 256, 512, 1024, 4096, 16384] {
            for op in ["mul", "div", "sqrt", "ln", "exp", "sin", "chain"] {
                if p > 4096 && matches!(op, "exp" | "sin" | "ln") {
                    continue;
                }
                let x = iv_from_rational(&Int::from(7i64), &Int::from(11i64), p + 32).unwrap();
                let y = iv_from_rational(&Int::from(5i64), &Int::from(7i64), p + 32).unwrap();
                let reference = guard_case(&x, &y, op, false, p, 12);
                let ball = guard_case(&x, &y, op, true, p, 12);
                assert_eq!(
                    (ball.lo(), ball.hi()),
                    (reference.lo(), reference.hi()),
                    "{op} at {p} bits"
                );
                cases += 1;
            }
        }
        assert_eq!(cases, 53);
    }

    #[test]
    fn atan_scales_the_radius_of_a_large_ball_by_its_derivative() {
        // 83521 = 17^4 takes 17 bits, so at 16 bits it rounds to a ball of radius 1 or 2 around
        // it, as a program of balls (#443) met it in `ball_programs_hold_their_finer_interval_twins`.
        let x = Ball::from_int(Int::from(83_521i64)).round(16).unwrap();
        assert!(!x.rad.is_zero());
        let y = x.atan(16).unwrap();
        // The arctangent is 6e-10 wide on the ball, so the radius is the rounding to 16 bits near
        // pi/2 (about 2^-15); the bound r alone left it at 2 or more.
        assert!(y.rad.exp <= -12, "radius {:?}", y.rad);
        let iv = y.to_exact_interval().unwrap();
        let ends = x.to_exact_interval().unwrap();
        for end in [ends.lo(), ends.hi()] {
            let at = Ball::from_rational(end, 64)
                .unwrap()
                .atan(64)
                .unwrap()
                .to_exact_interval()
                .unwrap();
            assert!(iv.lo() <= at.lo() && at.hi() <= iv.hi());
        }
        // Below 1 in absolute value the derivative bound stays 1: [-1/2, 3/2] keeps radius r.
        let near = Ball {
            mid: Int::ONE,
            exp: -1,
            rad: Mag::ONE,
        };
        let z = near.atan(64).unwrap();
        assert!(z.rad.exp >= 1, "radius {:?}", z.rad);
    }
}
