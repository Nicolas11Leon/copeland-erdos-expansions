//! Exact rational intervals, as `ceexp.intervals.ExactInterval`.
//!
//! A [`Rational`] is always normalized like Python's `fractions.Fraction`: positive
//! denominator and coprime terms. Normalized fractions are unique, so every operation
//! here returns exactly the `Fraction` that Python returns, whatever algorithm each
//! side uses internally. No rounding happens anywhere: the interval operations are the
//! exact endpoint formulas of the Python class.

use core::cmp::Ordering;

use crate::KernelError;
use crate::bigint::Int;

const ZERO_DENOMINATOR: KernelError = KernelError::DivisionByZero("zero denominator");

/// `a / g` for a divisor `g` of `a` (a gcd, so `g >= 1` whenever it is used).
fn quotient(a: &Int, g: &Int) -> Result<Int, KernelError> {
    if *g == Int::ONE {
        return Ok(a.clone());
    }
    a.div_exact(g).ok_or(ZERO_DENOMINATOR)
}

/// An exact rational `num / den` with `den > 0` and `gcd(num, den) == 1`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Rational {
    num: Int,
    den: Int,
}

impl Rational {
    /// `num / den`, normalized. Fails when `den == 0`.
    pub fn new(num: Int, den: Int) -> Result<Self, KernelError> {
        if den.is_zero() {
            return Err(ZERO_DENOMINATOR);
        }
        Self::normalized(num, den)
    }

    /// The integer `n` as `n / 1`.
    pub fn from_int(n: Int) -> Self {
        Self {
            num: n,
            den: Int::ONE,
        }
    }

    /// `num / den` for `num` and `den > 0` without common factors, as `fractions.Fraction` keeps
    /// them: no gcd. Fails when `den <= 0`.
    pub fn from_coprime(num: Int, den: Int) -> Result<Self, KernelError> {
        if !den.is_positive() {
            return Err(ZERO_DENOMINATOR);
        }
        debug_assert!(num.gcd(&den) == Int::ONE);
        Ok(Self { num, den })
    }

    fn normalized(num: Int, den: Int) -> Result<Self, KernelError> {
        let (num, den) = if den.is_negative() {
            (-num, -den)
        } else {
            (num, den)
        };
        let g = num.gcd(&den);
        if g == Int::ONE {
            return Ok(Self { num, den });
        }
        // g >= 1 whenever den != 0, and it divides both terms.
        match (num.div_exact(&g), den.div_exact(&g)) {
            (Some(num), Some(den)) => Ok(Self { num, den }),
            _ => Err(ZERO_DENOMINATOR),
        }
    }

    /// Numerator (carries the sign).
    pub fn numer(&self) -> &Int {
        &self.num
    }

    /// Denominator (always positive).
    pub fn denom(&self) -> &Int {
        &self.den
    }

    /// `(numerator, denominator)`.
    pub fn into_parts(self) -> (Int, Int) {
        (self.num, self.den)
    }

    /// Whether the value is negative.
    pub fn is_negative(&self) -> bool {
        self.num.is_negative()
    }

    /// Whether the value is positive.
    pub fn is_positive(&self) -> bool {
        self.num.is_positive()
    }

    /// `-self`.
    pub fn neg(&self) -> Self {
        Self {
            num: -&self.num,
            den: self.den.clone(),
        }
    }

    /// `self + other`, by the method that `fractions.Fraction` also uses (Knuth, TAOCP
    /// 4.5.1): only the common factor `g` of the denominators is divided out, and the
    /// result is normalized after one more gcd with `g`, so the terms stay small.
    pub fn add(&self, other: &Self) -> Result<Self, KernelError> {
        let g = self.den.gcd(&other.den);
        if g == Int::ONE {
            // Coprime denominators: the sum is already normalized.
            return Ok(Self {
                num: self.num.checked_mul(&other.den)? + other.num.checked_mul(&self.den)?,
                den: self.den.checked_mul(&other.den)?,
            });
        }
        let s = quotient(&self.den, &g)?;
        let t = self.num.checked_mul(&quotient(&other.den, &g)?)? + other.num.checked_mul(&s)?;
        if t.is_zero() {
            return Ok(Self::from_int(Int::ZERO));
        }
        let g2 = t.gcd(&g);
        if g2 == Int::ONE {
            return Ok(Self {
                num: t,
                den: s.checked_mul(&other.den)?,
            });
        }
        Ok(Self {
            num: quotient(&t, &g2)?,
            den: s.checked_mul(&quotient(&other.den, &g2)?)?,
        })
    }

    /// `self - other`.
    pub fn sub(&self, other: &Self) -> Result<Self, KernelError> {
        self.add(&other.neg())
    }

    /// `self * other`, by the method of `fractions.Fraction`: the cross gcds are
    /// divided out first, so the product is normalized as formed.
    pub fn mul(&self, other: &Self) -> Result<Self, KernelError> {
        if self.num.is_zero() || other.num.is_zero() {
            return Ok(Self::from_int(Int::ZERO));
        }
        let g1 = self.num.gcd(&other.den);
        let g2 = other.num.gcd(&self.den);
        let num = quotient(&self.num, &g1)?.checked_mul(&quotient(&other.num, &g2)?)?;
        let den = quotient(&self.den, &g2)?.checked_mul(&quotient(&other.den, &g1)?)?;
        Ok(Self { num, den })
    }

    /// `self / other`. Fails when `other == 0`.
    pub fn div(&self, other: &Self) -> Result<Self, KernelError> {
        self.mul(&other.recip()?)
    }

    /// Whether `self == 0`.
    pub fn is_zero(&self) -> bool {
        self.num.is_zero()
    }

    /// `1 / self`. Fails when `self == 0`.
    pub fn recip(&self) -> Result<Self, KernelError> {
        if self.num.is_zero() {
            return Err(KernelError::DivisionByZero("reciprocal of zero"));
        }
        Self::normalized(self.den.clone(), self.num.clone())
    }

    /// `self / 2`.
    pub fn half(&self) -> Result<Self, KernelError> {
        Self::normalized(self.num.clone(), &self.den + &self.den)
    }

    /// `self ** exp`; coprime terms stay coprime, so no normalization is needed.
    pub fn pow(&self, exp: u64) -> Result<Self, KernelError> {
        Ok(Self {
            num: self.num.checked_pow(exp)?,
            den: self.den.checked_pow(exp)?,
        })
    }
}

impl Ord for Rational {
    fn cmp(&self, other: &Self) -> Ordering {
        // Both denominators are positive, so cross-multiplying keeps the order.
        Int::cmp_products(&self.num, &other.den, &other.num, &self.den)
    }
}

impl PartialOrd for Rational {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// The closed exact interval `[lo, hi]`, with `lo <= hi`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ExactInterval {
    lo: Rational,
    hi: Rational,
}

fn zero() -> Rational {
    Rational::from_int(Int::ZERO)
}

impl ExactInterval {
    /// Checks `lo <= hi`, as the Python constructor does.
    pub fn new(lo: Rational, hi: Rational) -> Result<Self, KernelError> {
        if lo > hi {
            return Err(KernelError::InvalidArgument(
                "ExactInterval requires lo <= hi",
            ));
        }
        Ok(Self { lo, hi })
    }

    /// The point interval `[value, value]`.
    pub fn point(value: Rational) -> Self {
        Self {
            lo: value.clone(),
            hi: value,
        }
    }

    /// `[0.digits, 0.digits + 10^-N]` for `N` ASCII decimal digits; `[0, 1]` when empty.
    pub fn from_decimal_digits(digits: &str) -> Result<Self, KernelError> {
        if digits.is_empty() {
            return Ok(Self {
                lo: zero(),
                hi: Rational::from_int(Int::ONE),
            });
        }
        let lo_int = Int::from_decimal_digits(digits).ok_or(KernelError::InvalidArgument(
            "digits must contain only ASCII decimal digits '0'-'9'",
        ))?;
        let places = u64::try_from(digits.len()).map_err(|_| KernelError::TooLarge)?;
        let den = Int::from(10u32).checked_pow(places)?;
        let hi_int = &lo_int + &Int::ONE;
        Self::new(
            Rational::new(lo_int, den.clone())?,
            Rational::new(hi_int, den)?,
        )
    }

    /// Lower endpoint.
    pub fn lo(&self) -> &Rational {
        &self.lo
    }

    /// Upper endpoint.
    pub fn hi(&self) -> &Rational {
        &self.hi
    }

    /// `(lo, hi)`.
    pub fn into_parts(self) -> (Rational, Rational) {
        (self.lo, self.hi)
    }

    /// `hi - lo`.
    pub fn width(&self) -> Result<Rational, KernelError> {
        self.hi.sub(&self.lo)
    }

    /// `(lo + hi) / 2`.
    pub fn midpoint(&self) -> Result<Rational, KernelError> {
        self.lo.add(&self.hi)?.half()
    }

    /// Whether `lo == hi`.
    pub fn is_point(&self) -> bool {
        self.lo == self.hi
    }

    /// Whether `lo <= x <= hi`.
    pub fn contains(&self, x: &Rational) -> bool {
        &self.lo <= x && x <= &self.hi
    }

    /// Whether `other` lies inside `self`.
    pub fn contains_interval(&self, other: &Self) -> bool {
        self.lo <= other.lo && other.hi <= self.hi
    }

    /// Whether the intersection is non-empty.
    pub fn overlaps(&self, other: &Self) -> bool {
        self.lo <= other.hi && other.lo <= self.hi
    }

    /// `self ∩ other`; fails when they are disjoint.
    pub fn intersect(&self, other: &Self) -> Result<Self, KernelError> {
        let lo = core::cmp::max(&self.lo, &other.lo).clone();
        let hi = core::cmp::min(&self.hi, &other.hi).clone();
        if lo > hi {
            return Err(KernelError::InvalidArgument("intervals are disjoint"));
        }
        Ok(Self { lo, hi })
    }

    /// The tightest interval enclosing `self ∪ other`.
    pub fn hull(&self, other: &Self) -> Self {
        Self {
            lo: core::cmp::min(&self.lo, &other.lo).clone(),
            hi: core::cmp::max(&self.hi, &other.hi).clone(),
        }
    }

    /// `[lo + delta, hi + delta]`.
    pub fn shift(&self, delta: &Rational) -> Result<Self, KernelError> {
        Ok(Self {
            lo: self.lo.add(delta)?,
            hi: self.hi.add(delta)?,
        })
    }

    /// `[1/hi, 1/lo]`; fails when `lo <= 0 <= hi`.
    pub fn reciprocal(&self) -> Result<Self, KernelError> {
        if !self.lo.is_positive() && !self.hi.is_negative() {
            return Err(KernelError::DivisionByZero(
                "cannot take reciprocal of interval containing zero",
            ));
        }
        Self::new(self.hi.recip()?, self.lo.recip()?)
    }

    /// `[-hi, -lo]`.
    pub fn neg(&self) -> Self {
        Self {
            lo: self.hi.neg(),
            hi: self.lo.neg(),
        }
    }

    /// Exact enclosure of `|x|`.
    pub fn abs(&self) -> Self {
        if !self.lo.is_negative() {
            return self.clone();
        }
        if !self.hi.is_positive() {
            return self.neg();
        }
        Self {
            lo: zero(),
            hi: core::cmp::max(self.lo.neg(), self.hi.clone()),
        }
    }

    /// `[lo + o.lo, hi + o.hi]`.
    pub fn add(&self, other: &Self) -> Result<Self, KernelError> {
        Self::new(self.lo.add(&other.lo)?, self.hi.add(&other.hi)?)
    }

    /// `[lo - o.hi, hi - o.lo]`.
    pub fn sub(&self, other: &Self) -> Result<Self, KernelError> {
        Self::new(self.lo.sub(&other.hi)?, self.hi.sub(&other.lo)?)
    }

    /// The minimum and maximum of the four endpoint products.
    pub fn mul(&self, other: &Self) -> Result<Self, KernelError> {
        let [a, b, c, d] = [
            self.lo.mul(&other.lo)?,
            self.lo.mul(&other.hi)?,
            self.hi.mul(&other.lo)?,
            self.hi.mul(&other.hi)?,
        ];
        let (lo1, hi1) = if a <= b { (a, b) } else { (b, a) };
        let (lo2, hi2) = if c <= d { (c, d) } else { (d, c) };
        Self::new(core::cmp::min(lo1, lo2), core::cmp::max(hi1, hi2))
    }

    /// `self * (1 / other)`; fails when `other` contains zero.
    pub fn div(&self, other: &Self) -> Result<Self, KernelError> {
        self.mul(&other.reciprocal()?)
    }

    /// `self ** exponent`, as `ExactInterval.__pow__`.
    pub fn pow(&self, exponent: i64) -> Result<Self, KernelError> {
        if exponent == 0 {
            return Ok(Self::point(Rational::from_int(Int::ONE)));
        }
        if exponent < 0 {
            return self.reciprocal()?.pow_unsigned(exponent.unsigned_abs());
        }
        self.pow_unsigned(exponent.unsigned_abs())
    }

    fn pow_unsigned(&self, e: u64) -> Result<Self, KernelError> {
        if e % 2 == 1 || !self.lo.is_negative() {
            return Self::new(self.lo.pow(e)?, self.hi.pow(e)?);
        }
        if !self.hi.is_positive() {
            return Self::new(self.hi.pow(e)?, self.lo.pow(e)?);
        }
        let mag = core::cmp::max(self.lo.neg(), self.hi.clone());
        Self::new(zero(), mag.pow(e)?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(num: i64, den: i64) -> Rational {
        Rational::new(Int::from(num), Int::from(den)).unwrap()
    }

    fn ivq(lo: (i64, i64), hi: (i64, i64)) -> ExactInterval {
        ExactInterval::new(q(lo.0, lo.1), q(hi.0, hi.1)).unwrap()
    }

    /// Oracle for fractions with small terms: i128 arithmetic and Euclid's algorithm,
    /// written out independently of the big-integer layer.
    fn gcd(mut a: i128, mut b: i128) -> i128 {
        a = a.abs();
        b = b.abs();
        while b != 0 {
            (a, b) = (b, a % b);
        }
        a
    }

    fn reduce(num: i128, den: i128) -> (i128, i128) {
        let s = if den < 0 { -1 } else { 1 };
        let g = gcd(num, den);
        (s * num / g, s * den / g)
    }

    fn parts(r: &Rational) -> (i128, i128) {
        (
            i128::from(r.numer().to_i64().unwrap()),
            i128::from(r.denom().to_i64().unwrap()),
        )
    }

    #[test]
    fn rationals_normalize_like_fraction() {
        for a in -12i64..=12 {
            for b in (-12i64..=12).filter(|&b| b != 0) {
                assert_eq!(parts(&q(a, b)), reduce(a.into(), b.into()), "{a}/{b}");
                for c in [-5i64, -2, 1, 3, 7] {
                    for d in [-4i64, 3, 9] {
                        let (x, y) = (q(a, b), q(c, d));
                        let (an, ad) = (i128::from(a), i128::from(b));
                        let (cn, cd) = (i128::from(c), i128::from(d));
                        let sum = reduce(an * cd + cn * ad, ad * cd);
                        assert_eq!(parts(&x.add(&y).unwrap()), sum);
                        let diff = reduce(an * cd - cn * ad, ad * cd);
                        assert_eq!(parts(&x.sub(&y).unwrap()), diff);
                        assert_eq!(parts(&x.mul(&y).unwrap()), reduce(an * cn, ad * cd));
                        let sign = (an * cd - cn * ad) * (ad * cd).signum();
                        assert_eq!(x.cmp(&y), sign.cmp(&0));
                    }
                }
            }
        }
        assert!(Rational::new(Int::from(1), Int::ZERO).is_err());
        assert!(q(0, 5).recip().is_err());
        assert_eq!(parts(&q(-3, 4).recip().unwrap()), (-4, 3));
        assert_eq!(parts(&q(-3, 4).pow(3).unwrap()), (-27, 64));
        assert_eq!(parts(&q(5, 6).half().unwrap()), (5, 12));
        assert_eq!(parts(&q(4, 6).half().unwrap()), (1, 3));
    }

    #[test]
    fn interval_operations() {
        let a = ivq((-1, 2), (3, 4));
        let b = ivq((1, 3), (2, 1));
        assert_eq!(a.add(&b).unwrap(), ivq((-1, 6), (11, 4)));
        assert_eq!(a.sub(&b).unwrap(), ivq((-5, 2), (5, 12)));
        assert_eq!(a.mul(&b).unwrap(), ivq((-1, 1), (3, 2)));
        assert_eq!(a.div(&b).unwrap(), ivq((-3, 2), (9, 4)));
        assert!(b.div(&a).is_err());
        assert_eq!(a.width().unwrap(), q(5, 4));
        assert_eq!(a.midpoint().unwrap(), q(1, 8));
        assert_eq!(a.abs(), ivq((0, 1), (3, 4)));
        assert_eq!(a.neg(), ivq((-3, 4), (1, 2)));
        assert_eq!(a.pow(2).unwrap(), ivq((0, 1), (9, 16)));
        assert_eq!(a.pow(3).unwrap(), ivq((-1, 8), (27, 64)));
        assert_eq!(b.pow(-2).unwrap(), ivq((1, 4), (9, 1)));
        assert_eq!(a.pow(0).unwrap(), ivq((1, 1), (1, 1)));
        assert_eq!(ivq((-3, 1), (-2, 1)).pow(2).unwrap(), ivq((4, 1), (9, 1)));
        assert!(a.pow(-1).is_err());
        assert_eq!(a.intersect(&b).unwrap(), ivq((1, 3), (3, 4)));
        assert!(ivq((0, 1), (1, 1)).intersect(&ivq((2, 1), (3, 1))).is_err());
        assert_eq!(a.hull(&b), ivq((-1, 2), (2, 1)));
        assert_eq!(a.shift(&q(1, 2)).unwrap(), ivq((0, 1), (5, 4)));
        assert!(a.contains(&q(0, 1)) && !a.contains(&q(1, 1)));
        assert!(a.overlaps(&b) && a.hull(&b).contains_interval(&a));
        assert!(ivq((1, 1), (1, 1)).is_point() && !a.is_point());
        assert!(ExactInterval::new(q(1, 1), q(0, 1)).is_err());
        let d = ExactInterval::from_decimal_digits("125").unwrap();
        assert_eq!(d, ivq((1, 8), (63, 500)));
        assert_eq!(
            ExactInterval::from_decimal_digits("").unwrap(),
            ivq((0, 1), (1, 1))
        );
        assert!(ExactInterval::from_decimal_digits("1x").is_err());
        assert!(ExactInterval::from_decimal_digits("-1").is_err());
    }
}
