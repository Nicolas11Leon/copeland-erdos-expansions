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
use crate::exact_interval::{ExactInterval, Rational};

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

    /// Lower bound on `self - other` (returns `ZERO` if `self <= other`).
    ///
    /// Assumes `self` is a lower bound and `other` is an upper bound, so the result is a valid lower bound.
    pub fn sub_lower(self, other: Mag) -> Self {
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
        let s = isqrt_u64(m);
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
        let mut s = isqrt_u64(m);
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

/// Exact integer floor square root for `u64`.
#[inline]
fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let shift = (64 - n.leading_zeros()).div_ceil(2);
    let mut x = 1u64 << shift;
    loop {
        let next = (x + n / x) >> 1;
        if next >= x {
            return x;
        }
        x = next;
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

    /// Rigorous lower bound on `inf_{x in self} |x|`, returning `ZERO` iff `0 in self`.
    ///
    /// Uses the fast 30-bit `Mag` filter first and falls back to exact rational endpoint
    /// comparison when `|mid| - rad` is smaller than 30-bit resolution (e.g. `[2^-j, 2 + 2^-j]`
    /// for `j >= 30`).
    fn abs_lower_mag(&self) -> Result<Mag, KernelError> {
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
    pub fn div(&self, other: &Ball, prec: u64) -> Result<Self, KernelError> {
        let denom_lo = other.abs_lower_mag()?;
        if denom_lo.is_zero() {
            return Err(KernelError::DivisionByZero(
                "division by ball containing zero",
            ));
        }
        if self.mid.is_zero() {
            return Ok(Self {
                mid: Int::ZERO,
                exp: 0,
                rad: self.rad.div_ceil(denom_lo)?,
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
        let prop_err = num_err.div_ceil(denom_lo)?;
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
    pub fn sqrt(&self, prec: u64) -> Result<Self, KernelError> {
        if !self.mid.is_positive() {
            return Err(KernelError::InvalidArgument(
                "square root of non-positive ball",
            ));
        }
        let lower = self.abs_lower_mag()?;
        if lower.is_zero() {
            return Err(KernelError::InvalidArgument(
                "square root of ball not strictly positive",
            ));
        }
        let p = prec.max(2);
        let target_bits = p
            .checked_mul(2)
            .and_then(|v| v.checked_add(4))
            .ok_or(KernelError::TooLarge)?;
        let bl = self.mid.bit_length();
        // Need scaled_mid to have at least 2*p + 4 bits AND (exp - shift) to be even.
        let mut shift = target_bits.saturating_sub(bl);
        let rem_parity = (i128::from(self.exp) - i128::from(shift)).rem_euclid(2);
        if rem_parity != 0 {
            shift += 1;
        }
        let scaled = self.mid.checked_shl(shift)?;
        let s = scaled
            .isqrt()
            .ok_or(KernelError::InvalidArgument("negative sqrt input"))?;
        let s_exp = i64::try_from((i128::from(self.exp) - i128::from(shift)) / 2)
            .map_err(|_| KernelError::TooLarge)?;
        // Truncation error of floor(sqrt(scaled)) is < 1 unit at s_exp.
        let trunc_err = if s.checked_mul(&s)? == scaled {
            Mag::ZERO
        } else {
            Mag::two_pow(s_exp)?
        };
        // Propagated error: |sqrt(m + d) - sqrt(m)| <= rad / (2 * sqrt(m - rad)) <= rad / sqrt(m - rad).
        let sqrt_lo = lower.sqrt_lower();
        let prop_err = self.rad.div_ceil(sqrt_lo)?;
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

    /// Certified outward-rounded conversion to a [`BinInterval`] with `bits` fractional bits.
    pub fn to_bin_interval(&self, bits: u64) -> Result<BinInterval, KernelError> {
        let (m_lo, m_hi) =
            shift_int_floor_ceil(&self.mid, i128::from(self.exp) + i128::from(bits))?;
        let r_hi = if self.rad.is_zero() {
            Int::ZERO
        } else {
            let r_shift = i128::from(self.rad.exp) - i128::from(MAG_BITS) + i128::from(bits);
            shift_int_floor_ceil(&Int::from(u64::from(self.rad.mant)), r_shift)?.1
        };
        let lo = m_lo - &r_hi;
        let hi = m_hi + &r_hi;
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

        for _ in 0..500 {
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
            if !r2.numer().is_zero() {
                if let Ok(q) = b1.div(&b2, prec) {
                    assert!(encloses_rational(&q, &r1.div(&r2).unwrap()));
                }
            }
            if r1.numer().is_positive() {
                if let Ok(s) = b1.sqrt(prec) {
                    assert!(encloses_rational(&s.sqr(prec).unwrap(), &r1));
                }
            }
        }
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

        // 5. Extreme `prec` in `Ball::sqrt` must return Err(TooLarge), never wrap `2*p + 4`.
        assert!(matches!(
            Ball::from_int(Int::from(2i64)).sqrt(1u64 << 63),
            Err(KernelError::TooLarge)
        ));

        // 6. Strictly positive balls near zero X_j = [2^-j, 2 + 2^-j] for j >= 30
        //    must succeed in BOTH `sqrt` and `1 / x` (exact positivity fallback).
        let one = Ball::from_int(Int::ONE);
        for j in [30u64, 60, 128] {
            let xj = Ball {
                mid: Int::ONE.checked_shl(j).unwrap() + Int::ONE,
                exp: -(j as i64),
                rad: Mag::ONE,
            };
            let s = xj.sqrt(96).unwrap();
            let s2 = s.sqr(96).unwrap();
            assert!(encloses_rational(&s2, &Rational::from_int(Int::ONE)));
            let inv = one.div(&xj, 96).unwrap();
            let prod_inv = inv.mul(&xj, 96).unwrap();
            assert!(encloses_rational(&prod_inv, &Rational::from_int(Int::ONE)));
        }
    }
}
