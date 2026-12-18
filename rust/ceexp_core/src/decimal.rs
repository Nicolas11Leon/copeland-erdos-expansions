//! Finite decimal floating point with the semantics of CPython's `decimal` module.
//!
//! `ceexp.zeta` computes with `decimal.Context` objects (libmpdec). For the zeta kernels to
//! return the very `Decimal` values of Python, this module reproduces the context operations
//! that `ceexp.zeta` uses (`add`, `subtract`, `multiply`, `divide`, `plus`, `scaleb`,
//! `next_minus`, `next_plus`, `ln`, `exp` and comparisons) on finite operands, following the
//! General Decimal Arithmetic specification as `_pydecimal` writes it. A [`Dec`] keeps the
//! sign, the coefficient and the exponent, so results agree in representation
//! (`Decimal.as_tuple()`), signed zeros included, and not only in value.
//!
//! The contexts are those of `ceexp.zeta`: precision `prec >= 1`, rounding `ROUND_FLOOR`,
//! `ROUND_CEILING` or `ROUND_HALF_EVEN`, `Emin = MIN_EMIN`, `Emax = MAX_EMAX` and `clamp = 0`.
//! Exponents and adjusted exponents stay within `±10^17` ([`EXP_LIMIT`]); in that range such
//! a context never overflows, underflows or clamps. A result outside it is refused, and
//! Python computes it instead.
//!
//! `ln` and `exp` are correctly rounded, as libmpdec's are: the result is the exact value
//! rounded half-even to `prec` digits. They come from enclosures of the binary kernels at
//! increasing precision until both ends of the enclosure round to the same decimal (Ziv's
//! strategy). The exact values are transcendental, never halfway between two decimals, so
//! the loop ends.

use core::cmp::Ordering;
use core::fmt;
use std::collections::HashMap;

use crate::KernelError;
use crate::bigint::Int;
use crate::bin_interval::BinInterval;
use crate::{constants, transcendentals};

/// Largest exponent magnitude, and adjusted exponent magnitude, of a [`Dec`]: `10^17`.
pub const EXP_LIMIT: i64 = 100_000_000_000_000_000;

/// Largest precision accepted: far above any working precision `ceexp.zeta` allows.
pub const MAX_PREC: u64 = 1 << 32;

/// Rounds of Ziv's strategy before `ln` or `exp` gives up (each adds half the bits).
const ZIV_ROUNDS: u32 = 12;

/// Powers of ten kept by [`Decimals`] before the cache is emptied.
const CACHE_LIMIT: usize = 4096;

const OUT_OF_RANGE: KernelError =
    KernelError::InvalidArgument("decimal exponent outside the supported range");
const BAD_PREC: KernelError = KernelError::InvalidArgument("decimal precision out of range");
const DIVISION_BY_ZERO: KernelError = KernelError::DivisionByZero("decimal division by zero");
const NO_DECISION: KernelError =
    KernelError::InvalidArgument("correct rounding not decided within the precision limit");

/// The rounding modes `ceexp.zeta` uses.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Round {
    /// `ROUND_FLOOR`: toward `-inf`.
    Floor,
    /// `ROUND_CEILING`: toward `+inf`.
    Ceiling,
    /// `ROUND_HALF_EVEN`: to nearest, ties to even.
    HalfEven,
}

impl Round {
    /// The mode named as in Python's `decimal` module (`ROUND_FLOOR`, ...).
    pub fn from_name(name: &str) -> Option<Round> {
        match name {
            "ROUND_FLOOR" => Some(Round::Floor),
            "ROUND_CEILING" => Some(Round::Ceiling),
            "ROUND_HALF_EVEN" => Some(Round::HalfEven),
            _ => None,
        }
    }
}

/// A finite `Decimal`: `(-1)^neg * coef * 10^exp`, with `coef >= 0` of `digits` digits.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Dec {
    neg: bool,
    coef: Int,
    exp: i64,
    digits: u64,
}

fn check_exp(exp: i128) -> Result<i64, KernelError> {
    if exp.abs() > i128::from(EXP_LIMIT) {
        return Err(OUT_OF_RANGE);
    }
    Ok(exp as i64)
}

fn check_prec(prec: u64) -> Result<(), KernelError> {
    if prec == 0 || prec > MAX_PREC {
        return Err(BAD_PREC);
    }
    Ok(())
}

impl Dec {
    /// A decimal whose coefficient is known to have `digits` digits (`1` for zero).
    fn with_digits(neg: bool, coef: Int, exp: i128, digits: u64) -> Result<Dec, KernelError> {
        let exp = check_exp(exp)?;
        check_exp(i128::from(exp) + i128::from(digits) - 1)?;
        Ok(Dec {
            neg,
            coef,
            exp,
            digits,
        })
    }

    /// `Decimal(0)`.
    pub fn zero() -> Dec {
        Dec {
            neg: false,
            coef: Int::ZERO,
            exp: 0,
            digits: 1,
        }
    }

    /// `Decimal(1)`.
    pub fn one() -> Dec {
        Dec {
            neg: false,
            coef: Int::ONE,
            exp: 0,
            digits: 1,
        }
    }

    /// `Decimal((0, (1,), exp))`, that is `1E<exp>`.
    pub fn unit(exp: i64) -> Result<Dec, KernelError> {
        Dec::with_digits(false, Int::ONE, exp.into(), 1)
    }

    /// Parses `[-]<digits>E[-]<exponent>`, the form the bindings exchange with Python.
    pub fn parse(text: &str) -> Option<Dec> {
        let (neg, rest) = match text.strip_prefix('-') {
            Some(rest) => (true, rest),
            None => (false, text),
        };
        let (digits, exp) = rest.split_once('E')?;
        let exp: i64 = exp.parse().ok()?;
        let coef = Int::from_decimal_digits(digits)?;
        let significant = digits.trim_start_matches('0').len().max(1) as u64;
        Dec::with_digits(neg, coef, exp.into(), significant).ok()
    }

    /// Whether the value is zero (of either sign).
    pub fn is_zero(&self) -> bool {
        self.coef.is_zero()
    }

    /// The sign bit, set for negative values and for `-0`.
    pub fn is_signed(&self) -> bool {
        self.neg
    }

    /// The coefficient `|coef|`.
    pub fn coefficient(&self) -> &Int {
        &self.coef
    }

    /// The exponent.
    pub fn exponent(&self) -> i64 {
        self.exp
    }

    /// The number of digits of the coefficient (`1` for zero).
    pub fn digits(&self) -> u64 {
        self.digits
    }

    /// `Decimal.adjusted()`: the exponent of the leading digit (`exp` for zero).
    pub fn adjusted(&self) -> i64 {
        if self.is_zero() {
            return self.exp;
        }
        self.exp + self.digits as i64 - 1
    }

    /// `copy_abs()`.
    pub fn copy_abs(&self) -> Dec {
        Dec {
            neg: false,
            ..self.clone()
        }
    }

    /// `copy_negate()`.
    pub fn copy_negate(&self) -> Dec {
        Dec {
            neg: !self.neg,
            ..self.clone()
        }
    }

    /// Whether the value is `> 0`, `< 0` or zero, as `Ordering` against zero.
    pub fn signum(&self) -> Ordering {
        if self.is_zero() {
            Ordering::Equal
        } else if self.neg {
            Ordering::Less
        } else {
            Ordering::Greater
        }
    }
}

impl fmt::Display for Dec {
    /// `[-]<coefficient>E<exponent>`, which `Decimal(str)` reads back exactly.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let sign = if self.neg { "-" } else { "" };
        write!(f, "{sign}{}E{}", self.coef, self.exp)
    }
}

/// Lower and upper rational bounds on `log10(2) = 0.30102999566...`.
const LOG10_2_LO: (u128, u128) = (30_102_999, 100_000_000);
const LOG10_2_HI: (u128, u128) = (30_103, 100_000);

/// Bounds on the number of decimal digits of a positive integer of `bits` bits.
fn digit_bounds(bits: u64) -> (u64, u64) {
    let bits = u128::from(bits);
    let lo = (bits - 1) * LOG10_2_LO.0 / LOG10_2_LO.1 + 1;
    let hi = bits * LOG10_2_HI.0 / LOG10_2_HI.1 + 1;
    (lo as u64, hi as u64)
}

/// `ceil(prec * log2(10))`, an upper bound computed with `log2(10) < 3.3219281`.
fn prec_bits(prec: u64) -> i128 {
    (i128::from(prec) * 33_219_281).div_euclid(10_000_000) + 1
}

/// The decimal engine: the context operations, with a cache of powers of ten.
#[derive(Default)]
pub struct Decimals {
    tens: HashMap<u64, Int>,
}

impl Decimals {
    /// An engine with an empty cache.
    pub fn new() -> Decimals {
        Decimals::default()
    }

    /// Numeric comparison, as `Decimal.compare` (`-0 == 0`).
    pub fn cmp(&mut self, a: &Dec, b: &Dec) -> Result<Ordering, KernelError> {
        let (sa, sb) = (a.signum(), b.signum());
        if sa != sb || sa == Ordering::Equal {
            return Ok(sa.cmp(&sb));
        }
        let magnitude = self.cmp_magnitude(a, b)?;
        Ok(if sa == Ordering::Less {
            magnitude.reverse()
        } else {
            magnitude
        })
    }

    /// Compares `|a|` with `|b|` for non-zero `a` and `b`.
    fn cmp_magnitude(&mut self, a: &Dec, b: &Dec) -> Result<Ordering, KernelError> {
        let order = a.adjusted().cmp(&b.adjusted());
        if order != Ordering::Equal {
            return Ok(order);
        }
        // Same leading exponent: align the coefficients (the shift is below the larger
        // digit count).
        if a.exp > b.exp {
            let ten = self.ten((a.exp - b.exp) as u64)?;
            Ok(Int::cmp_products(&a.coef, ten, &b.coef, &Int::ONE))
        } else {
            let ten = self.ten((b.exp - a.exp) as u64)?;
            Ok(Int::cmp_products(&a.coef, &Int::ONE, &b.coef, ten))
        }
    }

    /// Python's `min(a, b)`: `a` unless `b < a`.
    pub fn min<'a>(&mut self, a: &'a Dec, b: &'a Dec) -> Result<&'a Dec, KernelError> {
        Ok(if self.cmp(b, a)? == Ordering::Less {
            b
        } else {
            a
        })
    }

    /// Python's `max(a, b)`: `a` unless `b > a`.
    pub fn max<'a>(&mut self, a: &'a Dec, b: &'a Dec) -> Result<&'a Dec, KernelError> {
        Ok(if self.cmp(b, a)? == Ordering::Greater {
            b
        } else {
            a
        })
    }

    /// `10^k`, cached.
    fn ten(&mut self, k: u64) -> Result<&Int, KernelError> {
        if !self.tens.contains_key(&k) {
            if self.tens.len() >= CACHE_LIMIT {
                self.tens.clear();
            }
            let value = Int::from(10u32).checked_pow(k)?;
            self.tens.insert(k, value);
        }
        Ok(&self.tens[&k])
    }

    /// The number of decimal digits of `c >= 0` (`1` for zero), as `len(str(c))`.
    pub fn count_digits(&mut self, c: &Int) -> Result<u64, KernelError> {
        if c.is_zero() {
            return Ok(1);
        }
        let (lo, hi) = digit_bounds(c.bit_length());
        let mut d = lo;
        // 10^(d - 1) <= c < 10^d for exactly one d in [lo, hi].
        while d < hi && c >= self.ten(d)? {
            d += 1;
        }
        Ok(d)
    }

    /// `Decimal(n)`: the exact integer, exponent 0.
    pub fn int(&mut self, n: &Int) -> Result<Dec, KernelError> {
        let digits = self.count_digits(&n.abs())?;
        Dec::with_digits(n.is_negative(), n.abs(), 0, digits)
    }

    /// A decimal from its parts, counting the digits of `coef >= 0`.
    fn make(&mut self, neg: bool, coef: Int, exp: i128) -> Result<Dec, KernelError> {
        let digits = self.count_digits(&coef)?;
        Dec::with_digits(neg, coef, exp, digits)
    }

    /// `Decimal._fix`: rounds `x` to `prec` digits.
    pub fn fix(&mut self, x: Dec, prec: u64, round: Round) -> Result<Dec, KernelError> {
        check_prec(prec)?;
        if x.is_zero() || x.digits <= prec {
            return Ok(x);
        }
        let drop = x.digits - prec;
        let exp_min = i128::from(x.exp) + i128::from(drop);
        let ten = self.ten(drop)?;
        let (q, r) = x.coef.divmod_floor(ten).ok_or(DIVISION_BY_ZERO)?;
        let up = match round {
            Round::Floor => x.neg && !r.is_zero(),
            Round::Ceiling => !x.neg && !r.is_zero(),
            Round::HalfEven => match (&r + &r).cmp(ten) {
                Ordering::Greater => true,
                Ordering::Less => false,
                Ordering::Equal => q.is_odd(),
            },
        };
        if !up {
            // q has exactly `prec` digits.
            return Dec::with_digits(x.neg, q, exp_min, prec);
        }
        let q = q + Int::ONE;
        if &q == self.ten(prec)? {
            // 99...9 + 1: one digit more, so drop it.
            let q = self.ten(prec - 1)?.clone();
            return Dec::with_digits(x.neg, q, exp_min + 1, prec);
        }
        Dec::with_digits(x.neg, q, exp_min, prec)
    }

    /// `x` padded with zeros down to the exponent `exp <= x.exp` (`Decimal._rescale`).
    fn pad(&mut self, x: &Dec, exp: i128) -> Result<Dec, KernelError> {
        let shift = i128::from(x.exp) - exp;
        debug_assert!(shift >= 0);
        if x.is_zero() {
            return Dec::with_digits(x.neg, Int::ZERO, exp, 1);
        }
        let shift = u64::try_from(shift).map_err(|_| OUT_OF_RANGE)?;
        let coef = x.coef.checked_mul(self.ten(shift)?)?;
        Dec::with_digits(x.neg, coef, exp, x.digits + shift)
    }

    /// `Context.add(a, b)`.
    pub fn add(&mut self, a: &Dec, b: &Dec, prec: u64, round: Round) -> Result<Dec, KernelError> {
        check_prec(prec)?;
        let exp = i128::from(a.exp.min(b.exp));
        let negative_zero = round == Round::Floor && a.neg != b.neg;
        if a.is_zero() && b.is_zero() {
            let neg = (a.neg && b.neg) || negative_zero;
            return Dec::with_digits(neg, Int::ZERO, exp, 1);
        }
        if a.is_zero() || b.is_zero() {
            let x = if a.is_zero() { b } else { a };
            let exp = exp.max(i128::from(x.exp) - i128::from(prec) - 1);
            let padded = self.pad(x, exp)?;
            return self.fix(padded, prec, round);
        }
        // _normalize: give both the exponent of the operand with the smaller exponent,
        // after replacing that operand by 10^e when it is too small to matter.
        let a_is_tmp = a.exp >= b.exp;
        let (tmp, other) = if a_is_tmp { (a, b) } else { (b, a) };
        let e = i128::from(tmp.exp) + (-1i128).min(i128::from(tmp.digits) - i128::from(prec) - 2);
        let (other_coef, other_exp) = if i128::from(other.digits) + i128::from(other.exp) - 1 < e {
            (Int::ONE, e)
        } else {
            (other.coef.clone(), i128::from(other.exp))
        };
        let shift = u64::try_from(i128::from(tmp.exp) - other_exp).map_err(|_| OUT_OF_RANGE)?;
        let tmp_coef = tmp.coef.checked_mul(self.ten(shift)?)?;
        let (c1, c2) = if a_is_tmp {
            (tmp_coef, other_coef)
        } else {
            (other_coef, tmp_coef)
        };
        let (neg, coef) = if a.neg != b.neg {
            match c1.cmp(&c2) {
                Ordering::Equal => {
                    return Dec::with_digits(negative_zero, Int::ZERO, exp, 1);
                }
                Ordering::Greater => (a.neg, c1 - c2),
                Ordering::Less => (b.neg, c2 - c1),
            }
        } else {
            (a.neg, c1 + c2)
        };
        let sum = self.make(neg, coef, other_exp)?;
        self.fix(sum, prec, round)
    }

    /// `Context.subtract(a, b)`, that is `a + (-b)`.
    pub fn sub(&mut self, a: &Dec, b: &Dec, prec: u64, round: Round) -> Result<Dec, KernelError> {
        self.add(a, &b.copy_negate(), prec, round)
    }

    /// `Context.multiply(a, b)`.
    pub fn mul(&mut self, a: &Dec, b: &Dec, prec: u64, round: Round) -> Result<Dec, KernelError> {
        check_prec(prec)?;
        let neg = a.neg != b.neg;
        let exp = i128::from(a.exp) + i128::from(b.exp);
        if a.is_zero() || b.is_zero() {
            return Dec::with_digits(neg, Int::ZERO, exp, 1);
        }
        let coef = a.coef.checked_mul(&b.coef)?;
        // The product has a.digits + b.digits - 1 or a.digits + b.digits digits.
        let low = a.digits + b.digits - 1;
        let digits = if &coef >= self.ten(low)? {
            low + 1
        } else {
            low
        };
        let product = Dec::with_digits(neg, coef, exp, digits)?;
        self.fix(product, prec, round)
    }

    /// `Context.divide(a, b)`.
    pub fn div(&mut self, a: &Dec, b: &Dec, prec: u64, round: Round) -> Result<Dec, KernelError> {
        check_prec(prec)?;
        if b.is_zero() {
            return Err(DIVISION_BY_ZERO);
        }
        let neg = a.neg != b.neg;
        let ideal = i128::from(a.exp) - i128::from(b.exp);
        if a.is_zero() {
            return Dec::with_digits(neg, Int::ZERO, ideal, 1);
        }
        let shift = i128::from(b.digits) - i128::from(a.digits) + i128::from(prec) + 1;
        self.quotient(neg, &a.coef, &b.coef, shift, ideal, prec, round)
    }

    /// `Context.divide(Decimal(num), Decimal(den))` for integers, without counting the
    /// digits of large operands.
    pub fn div_int(
        &mut self,
        num: &Int,
        den: &Int,
        prec: u64,
        round: Round,
    ) -> Result<Dec, KernelError> {
        let (q, unrounded) = self.int_quotient(num, den, prec)?;
        if unrounded {
            self.fix(q, prec, round)
        } else {
            Ok(q)
        }
    }

    /// [`Decimals::div_int`] rounded with [`Round::Floor`] and with [`Round::Ceiling`],
    /// from one division: the two differ only in the last rounding.
    pub fn div_int_bounds(
        &mut self,
        num: &Int,
        den: &Int,
        prec: u64,
    ) -> Result<(Dec, Dec), KernelError> {
        let (q, unrounded) = self.int_quotient(num, den, prec)?;
        if unrounded {
            Ok((
                self.fix(q.clone(), prec, Round::Floor)?,
                self.fix(q, prec, Round::Ceiling)?,
            ))
        } else {
            Ok((q.clone(), q))
        }
    }

    /// The quotient of [`Decimals::div_int`] before its rounding, and whether it is still
    /// to be rounded: a zero dividend gives the zero that `div_int` returns as it is.
    fn int_quotient(
        &mut self,
        num: &Int,
        den: &Int,
        prec: u64,
    ) -> Result<(Dec, bool), KernelError> {
        check_prec(prec)?;
        if den.is_zero() {
            return Err(DIVISION_BY_ZERO);
        }
        let neg = num.is_negative() != den.is_negative();
        if num.is_zero() {
            return Ok((Dec::with_digits(neg, Int::ZERO, 0, 1)?, false));
        }
        // A shift at least Python's len(den) - len(num) + prec + 1 gives a quotient of at
        // least prec + 1 digits; the rounded result does not depend on the extra digits.
        let (num_lo, _) = digit_bounds(num.bit_length());
        let (_, den_hi) = digit_bounds(den.bit_length());
        let shift = i128::from(den_hi) - i128::from(num_lo) + i128::from(prec) + 1;
        Ok((
            self.unrounded_quotient(neg, &num.abs(), &den.abs(), shift, 0)?,
            true,
        ))
    }

    /// The quotient step of `Decimal.__truediv__` for coefficients `ca, cb > 0`: at least
    /// `prec + 1` digits with a sticky last digit, or the exact quotient moved toward the
    /// ideal exponent, then rounded.
    #[allow(clippy::too_many_arguments)]
    fn quotient(
        &mut self,
        neg: bool,
        ca: &Int,
        cb: &Int,
        shift: i128,
        ideal: i128,
        prec: u64,
        round: Round,
    ) -> Result<Dec, KernelError> {
        let q = self.unrounded_quotient(neg, ca, cb, shift, ideal)?;
        self.fix(q, prec, round)
    }

    /// The quotient of [`Decimals::quotient`] before its rounding.
    fn unrounded_quotient(
        &mut self,
        neg: bool,
        ca: &Int,
        cb: &Int,
        shift: i128,
        ideal: i128,
    ) -> Result<Dec, KernelError> {
        let mut exp = ideal - shift;
        let (mut coeff, rem) = if shift >= 0 {
            let shift = u64::try_from(shift).map_err(|_| OUT_OF_RANGE)?;
            let scaled = ca.checked_mul(self.ten(shift)?)?;
            scaled.divmod_floor(cb).ok_or(DIVISION_BY_ZERO)?
        } else {
            let shift = u64::try_from(-shift).map_err(|_| OUT_OF_RANGE)?;
            let scaled = cb.checked_mul(self.ten(shift)?)?;
            ca.divmod_floor(&scaled).ok_or(DIVISION_BY_ZERO)?
        };
        if !rem.is_zero() {
            // Inexact: make the last digit non-zero and not 5, so that rounding sees the
            // discarded remainder.
            let (_, last) = coeff
                .divmod_floor(&Int::from(5u32))
                .ok_or(DIVISION_BY_ZERO)?;
            if last.is_zero() {
                coeff = coeff + Int::ONE;
            }
        } else if exp < ideal {
            let max = u64::try_from(ideal - exp).unwrap_or(u64::MAX);
            let (stripped, count) = self.strip_zeros(coeff, max)?;
            coeff = stripped;
            exp += i128::from(count);
        }
        self.make(neg, coeff, exp)
    }

    /// Removes up to `max` trailing decimal zeros of `c > 0`; returns the rest and the count.
    fn strip_zeros(&mut self, c: Int, max: u64) -> Result<(Int, u64), KernelError> {
        // 10^k divides c only if 2^k does.
        let limit = max.min(c.trailing_zeros().unwrap_or(0));
        let mut c = c;
        let mut count = 0u64;
        if limit == 0 {
            return Ok((c, 0));
        }
        let mut step = 1u64 << (63 - limit.leading_zeros());
        while step > 0 {
            if count + step <= limit {
                let ten = self.ten(step)?;
                let (q, r) = c.divmod_floor(ten).ok_or(DIVISION_BY_ZERO)?;
                if r.is_zero() {
                    c = q;
                    count += step;
                    continue;
                }
            }
            step /= 2;
        }
        Ok((c, count))
    }

    /// `Context.plus(x)`: `x` rounded; a zero loses its sign unless rounding is `Floor`.
    pub fn plus(&mut self, x: &Dec, prec: u64, round: Round) -> Result<Dec, KernelError> {
        if x.is_zero() && round != Round::Floor {
            return self.fix(x.copy_abs(), prec, round);
        }
        self.fix(x.clone(), prec, round)
    }

    /// `Context.scaleb(x, Decimal(n))`: `x * 10^n`, rounded.
    pub fn scaleb(&mut self, x: &Dec, n: i64, prec: u64, round: Round) -> Result<Dec, KernelError> {
        let exp = i128::from(x.exp) + i128::from(n);
        let scaled = Dec::with_digits(x.neg, x.coef.clone(), exp, x.digits)?;
        self.fix(scaled, prec, round)
    }

    /// `Context.next_minus(x)`.
    pub fn next_minus(&mut self, x: &Dec, prec: u64) -> Result<Dec, KernelError> {
        self.next_toward(x, prec, false)
    }

    /// `Context.next_plus(x)`.
    pub fn next_plus(&mut self, x: &Dec, prec: u64) -> Result<Dec, KernelError> {
        self.next_toward(x, prec, true)
    }

    /// The neighbour of `x` at `prec` digits, above (`up`) or below. Zero is refused: its
    /// neighbours lie at the bottom of the exponent range.
    fn next_toward(&mut self, x: &Dec, prec: u64, up: bool) -> Result<Dec, KernelError> {
        check_prec(prec)?;
        if x.is_zero() {
            return Err(OUT_OF_RANGE);
        }
        let round = if up { Round::Ceiling } else { Round::Floor };
        let fixed = self.fix(x.clone(), prec, round)?;
        if self.cmp(&fixed, x)? != Ordering::Equal {
            return Ok(fixed);
        }
        // x has at most prec significant digits: write it with exactly prec digits.
        let (c, e) = if x.digits <= prec {
            let pad = prec - x.digits;
            (
                x.coef.checked_mul(self.ten(pad)?)?,
                i128::from(x.exp) - i128::from(pad),
            )
        } else {
            (fixed.coef.clone(), i128::from(fixed.exp))
        };
        let away = up != x.neg;
        if away {
            let c = c + Int::ONE;
            if &c == self.ten(prec)? {
                let c = self.ten(prec - 1)?.clone();
                return Dec::with_digits(x.neg, c, e + 1, prec);
            }
            return Dec::with_digits(x.neg, c, e, prec);
        }
        if &c == self.ten(prec - 1)? {
            // From 10^(prec - 1) down to 99...9 one exponent lower.
            let c = self.ten(prec)?.clone() - Int::ONE;
            return Dec::with_digits(x.neg, c, e - 1, prec);
        }
        Dec::with_digits(x.neg, c - Int::ONE, e, prec)
    }

    /// Whether `t / pow2 >= 10^a`.
    fn at_least(&mut self, t: &Int, pow2: &Int, a: i128) -> Result<bool, KernelError> {
        if a >= 0 {
            let k = u64::try_from(a).map_err(|_| OUT_OF_RANGE)?;
            Ok(t >= &self.ten(k)?.checked_mul(pow2)?)
        } else {
            let k = u64::try_from(-a).map_err(|_| OUT_OF_RANGE)?;
            Ok(&t.checked_mul(self.ten(k)?)? >= pow2)
        }
    }

    /// The half-even rounding of `t * 2^-bits > 0` to `prec` digits.
    fn round_dyadic(&mut self, t: &Int, bits: u64, prec: u64) -> Result<Dec, KernelError> {
        // a = floor(log10(v)), with v = t * 2^-bits: estimate, then correct.
        let (d_lo, _) = digit_bounds(t.bit_length());
        let mut a = i128::from(d_lo) - 1 - (i128::from(bits) * 30_103 / 100_000);
        let pow2 = Int::ONE.checked_shl(bits)?;
        while !self.at_least(t, &pow2, a)? {
            a -= 1;
        }
        while self.at_least(t, &pow2, a + 1)? {
            a += 1;
        }
        // w = v * 10^k lies in [10^(prec - 1), 10^prec).
        let k = i128::from(prec) - 1 - a;
        let (q, r, den) = if k >= 0 {
            let k = u64::try_from(k).map_err(|_| OUT_OF_RANGE)?;
            let num = t.checked_mul(self.ten(k)?)?;
            let (q, r) = num.divmod_floor(&pow2).ok_or(DIVISION_BY_ZERO)?;
            (q, r, pow2)
        } else {
            let k = u64::try_from(-k).map_err(|_| OUT_OF_RANGE)?;
            let den = pow2.checked_mul(self.ten(k)?)?;
            let (q, r) = t.divmod_floor(&den).ok_or(DIVISION_BY_ZERO)?;
            (q, r, den)
        };
        let up = match (&r + &r).cmp(&den) {
            Ordering::Greater => true,
            Ordering::Less => false,
            Ordering::Equal => q.is_odd(),
        };
        let exp = a - i128::from(prec) + 1;
        if !up {
            return Dec::with_digits(false, q, exp, prec);
        }
        let q = q + Int::ONE;
        if &q == self.ten(prec)? {
            let q = self.ten(prec - 1)?.clone();
            return Dec::with_digits(false, q, exp + 1, prec);
        }
        Dec::with_digits(false, q, exp, prec)
    }

    /// The common rounding of every value of a positive enclosure, if there is one.
    fn round_enclosure(&mut self, iv: &BinInterval, prec: u64) -> Result<Option<Dec>, KernelError> {
        if !iv.lo().is_positive() {
            return Ok(None);
        }
        let lo = self.round_dyadic(iv.lo(), iv.bits(), prec)?;
        let hi = self.round_dyadic(iv.hi(), iv.bits(), prec)?;
        // Rounding to nearest is monotone: equal ends round every value in between alike.
        Ok(if lo == hi { Some(lo) } else { None })
    }

    /// `Context(prec, ROUND_HALF_EVEN).ln(Decimal(n))` for an integer `n >= 2`: correctly
    /// rounded.
    pub fn ln_int(&mut self, n: &Int, prec: u64) -> Result<Dec, KernelError> {
        check_prec(prec)?;
        if *n <= Int::ONE {
            return Err(KernelError::InvalidArgument("ln_int requires n >= 2"));
        }
        // ln(n) >= ln(2) > 1/2: `bits` fractional bits leave 2 * 2^-bits of relative error.
        let x = BinInterval::new(n.clone(), n.clone(), 0)?;
        let mut bits = prec_bits(prec) + 24;
        for _ in 0..ZIV_ROUNDS {
            let iv = transcendentals::ln(&x, bits)?;
            if let Some(d) = self.round_enclosure(&iv, prec)? {
                return Ok(d);
            }
            bits += bits / 2 + 32;
        }
        Err(NO_DECISION)
    }

    /// `Context(prec, ROUND_HALF_EVEN).exp(x)`: correctly rounded (`1` with exponent 0 for
    /// a zero argument, as libmpdec).
    pub fn exp(&mut self, x: &Dec, prec: u64) -> Result<Dec, KernelError> {
        check_prec(prec)?;
        if x.is_zero() {
            return Ok(Dec::one());
        }
        // |x| < 10^(adjusted + 1); beyond 10^16 the result leaves the exponent range.
        let adj = x.adjusted();
        if adj >= 16 {
            return Err(OUT_OF_RANGE);
        }
        // An integer bound on |x| * log2(e) + log2(|x| + 1), from ceil(|x|).
        let ceil_abs = if adj < 0 {
            Int::ONE
        } else if x.exp >= 0 {
            x.coef.checked_mul(self.ten(x.exp as u64)?)?
        } else {
            let den = self.ten(x.exp.unsigned_abs())?.clone();
            x.coef.div_ceil(&den).ok_or(DIVISION_BY_ZERO)?
        };
        let ceil_abs = i128::from(ceil_abs.to_i64().ok_or(OUT_OF_RANGE)?);
        let scale_bits = i128::from(128 - (ceil_abs as u128).leading_zeros()) + 1;
        // Absolute precision for exp(x): relative prec digits plus the bits that a small
        // result needs below the binary point.
        let tiny_bits = if x.neg { ceil_abs * 1443 / 1000 + 1 } else { 0 };
        let mut guard = 24i128;
        for _ in 0..ZIV_ROUNDS {
            let rel = prec_bits(prec) + guard;
            let bits = rel + tiny_bits + scale_bits;
            let x_iv = self.enclosure(x, rel + scale_bits)?;
            let iv = constants::exp(&x_iv, bits)?;
            if let Some(d) = self.round_enclosure(&iv, prec)? {
                return Ok(d);
            }
            guard += (rel + guard) / 2 + 32;
        }
        Err(NO_DECISION)
    }

    /// A dyadic enclosure of `x` with `bits` fractional bits.
    fn enclosure(&mut self, x: &Dec, bits: i128) -> Result<BinInterval, KernelError> {
        let bits_u = u64::try_from(bits).map_err(|_| OUT_OF_RANGE)?;
        let signed = if x.neg { -&x.coef } else { x.coef.clone() };
        let scaled = signed.checked_shl(bits_u)?;
        let (lo, hi) = if x.exp >= 0 {
            let v = scaled.checked_mul(self.ten(x.exp as u64)?)?;
            (v.clone(), v)
        } else {
            let den = self.ten(x.exp.unsigned_abs())?;
            scaled.div_floor_ceil(den).ok_or(DIVISION_BY_ZERO)?
        };
        BinInterval::new(lo, hi, i64::try_from(bits).map_err(|_| OUT_OF_RANGE)?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn d(text: &str) -> Dec {
        let mut dm = Decimals::new();
        parse_python(text, &mut dm)
    }

    /// Parses Python's `str(Decimal)` forms used below: `123.45`, `-0E-7`, `9.9E+2`.
    fn parse_python(text: &str, dm: &mut Decimals) -> Dec {
        let (mantissa, exp) = match text.split_once('E') {
            Some((m, e)) => (m, e.parse::<i64>().unwrap()),
            None => (text, 0),
        };
        let (neg, mantissa) = match mantissa.strip_prefix('-') {
            Some(m) => (true, m),
            None => (false, mantissa),
        };
        let (int_part, frac) = mantissa.split_once('.').unwrap_or((mantissa, ""));
        let digits = format!("{int_part}{frac}");
        let coef = Int::from_decimal_digits(&digits).unwrap();
        dm.make(neg, coef, i128::from(exp) - frac.len() as i128)
            .unwrap()
    }

    /// `(sign, digits, exponent)` as Python's `Decimal.as_tuple()`.
    fn tuple(x: &Dec) -> (bool, String, i64) {
        (x.neg, x.coef.to_decimal(), x.exp)
    }

    fn check(got: Result<Dec, KernelError>, neg: bool, digits: &str, exp: i64) {
        let got = got.unwrap();
        assert_eq!(tuple(&got), (neg, digits.to_string(), exp), "{got}");
        assert_eq!(got.digits as usize, digits.len());
    }

    use Round::{Ceiling as C, Floor as F, HalfEven as H};

    /// Expected values from CPython 3.12 (libmpdec 2.5.1).
    #[test]
    fn additions_match_libmpdec() {
        let mut dm = Decimals::new();
        check(dm.add(&d("1"), &d("-1"), 5, F), true, "0", 0);
        check(dm.add(&d("1"), &d("-1"), 5, C), false, "0", 0);
        check(dm.add(&d("-0"), &d("0"), 5, F), true, "0", 0);
        check(dm.add(&d("-0"), &d("-0E-3"), 5, C), true, "0", -3);
        check(dm.add(&d("0E-10"), &d("1"), 5, F), false, "10000", -4);
        check(dm.add(&d("1E+10"), &d("1E-10"), 5, F), false, "10000", 6);
        check(dm.add(&d("1E+10"), &d("-1E-10"), 5, F), false, "99999", 5);
        check(dm.add(&d("1E+10"), &d("-1E-10"), 5, C), false, "10000", 6);
        check(dm.add(&d("99999"), &d("1"), 5, C), false, "10000", 1);
        check(dm.add(&d("123.45"), &d("0.00"), 5, F), false, "12345", -2);
        check(dm.add(&d("0E+5"), &d("12"), 3, F), false, "12", 0);
    }

    #[test]
    fn products_and_quotients_match_libmpdec() {
        let mut dm = Decimals::new();
        check(dm.mul(&d("0E-3"), &d("-5"), 5, F), true, "0", -3);
        check(dm.mul(&d("1E-3"), &d("12345678"), 5, F), false, "12345", 0);
        check(dm.mul(&d("-1E-3"), &d("12345678"), 5, F), true, "12346", 0);
        check(dm.mul(&d("99999"), &d("99999"), 5, C), false, "99999", 5);
        check(dm.div(&d("1"), &d("4"), 1, F), false, "2", -1);
        check(dm.div(&d("1"), &d("4"), 1, C), false, "3", -1);
        check(dm.div(&d("1"), &d("1E+400"), 5, F), false, "1", -400);
        check(dm.div(&d("0E-7"), &d("-3"), 5, F), true, "0", -7);
        check(dm.div(&d("100"), &d("4"), 5, F), false, "25", 0);
        check(dm.div(&d("-1"), &d("3"), 5, F), true, "33334", -5);
        check(dm.div(&d("-1"), &d("3"), 5, C), true, "33333", -5);
        check(dm.div(&d("12E2"), &d("4E-3"), 5, F), false, "3", 5);
        check(dm.div(&d("1"), &d("8"), 50, F), false, "125", -3);
        check(dm.div(&d("2.50"), &d("0.5"), 9, C), false, "50", -1);
        // div_int agrees with div on integer operands.
        for (n, m) in [(1i64, 3i64), (-7, 12), (10, 4), (123456789, 1000), (5, -8)] {
            for prec in [1u64, 3, 9, 30] {
                for round in [F, C, H] {
                    let a = dm.int(&Int::from(n)).unwrap();
                    let b = dm.int(&Int::from(m)).unwrap();
                    assert_eq!(
                        dm.div(&a, &b, prec, round).unwrap(),
                        dm.div_int(&Int::from(n), &Int::from(m), prec, round)
                            .unwrap()
                    );
                }
            }
        }
    }

    /// `x` as an exact fraction `(n, d)`, `d` a power of 10.
    fn as_fraction(x: &Dec) -> (Int, Int) {
        let coef = if x.neg {
            -x.coef.clone()
        } else {
            x.coef.clone()
        };
        let ten = Int::from(10i64);
        let scale = ten.checked_pow(x.exp.unsigned_abs()).unwrap();
        if x.exp >= 0 {
            (coef.checked_mul(&scale).unwrap(), Int::from(1i64))
        } else {
            (coef, scale)
        }
    }

    /// `div_int_bounds` gives `div` rounded down and up, and those two bound `num / den`
    /// exactly: equal when it has `prec` digits or fewer, neighbours otherwise.
    #[test]
    fn div_int_bounds_enclose_the_quotient() {
        let mut state = 0x4a1u64;
        let mut next = move || {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        };
        let mut pairs: Vec<(Int, Int)> = [
            (1i64, 3i64),
            (-1, 3),
            (1, -3),
            (-1, -3),
            (0, 7),
            (0, -7),
            (10, 4),
            (-7, 12),
            (1, 8),
            (2, 3),
            (99999, 1),
            (-99999, 1),
            (100000, 1),
            (123456789, 1000),
            (5, -8),
            (i64::MAX, 3),
            (i64::MIN, 7),
        ]
        .into_iter()
        .map(|(n, m)| (Int::from(n), Int::from(m)))
        .collect();
        let mut random = |limbs: u64| {
            let limbs: Vec<u64> = (0..1 + next() % limbs)
                .map(|_| match next() % 4 {
                    0 => u64::MAX,
                    1 => next() % 1000,
                    _ => next(),
                })
                .collect();
            let x = Int::from_limbs_le(&limbs);
            if next() % 2 == 0 { x } else { -x }
        };
        for _ in 0..300 {
            let num = random(4);
            let den = random(3);
            pairs.push((num, if den.is_zero() { Int::from(1i64) } else { den }));
        }
        let mut dm = Decimals::new();
        for (num, den) in &pairs {
            let (pos_num, pos_den) = if den.is_negative() {
                (-num.clone(), -den.clone())
            } else {
                (num.clone(), den.clone())
            };
            let (a, b) = (dm.int(num).unwrap(), dm.int(den).unwrap());
            for prec in [1u64, 2, 4, 5, 19, 20, 40, 100] {
                let (lo, hi) = dm.div_int_bounds(num, den, prec).unwrap();
                assert_eq!(lo, dm.div(&a, &b, prec, F).unwrap(), "{num:?} / {den:?}");
                assert_eq!(hi, dm.div(&a, &b, prec, C).unwrap(), "{num:?} / {den:?}");
                assert!(lo.digits <= prec && hi.digits <= prec);
                let (n, d) = as_fraction(&lo);
                assert_ne!(
                    Int::cmp_products(&n, &pos_den, &pos_num, &d),
                    Ordering::Greater,
                    "{lo} > {num:?} / {den:?}"
                );
                let (n, d) = as_fraction(&hi);
                assert_ne!(
                    Int::cmp_products(&n, &pos_den, &pos_num, &d),
                    Ordering::Less,
                    "{hi} < {num:?} / {den:?}"
                );
                if dm.cmp(&lo, &hi).unwrap() != Ordering::Equal {
                    let up = dm.next_plus(&lo, prec).unwrap();
                    assert_eq!(dm.cmp(&up, &hi).unwrap(), Ordering::Equal, "{lo} {hi}");
                }
            }
        }
    }

    #[test]
    fn neighbours_plus_and_scaleb_match_libmpdec() {
        let mut dm = Decimals::new();
        check(dm.next_minus(&d("1"), 5), false, "99999", -5);
        check(dm.next_plus(&d("1"), 5), false, "10001", -4);
        check(dm.next_minus(&d("-1"), 5), true, "10001", -4);
        check(dm.next_plus(&d("-1"), 5), true, "99999", -5);
        check(dm.next_minus(&d("1000"), 2), false, "99", 1);
        check(dm.next_plus(&d("999"), 2), false, "10", 2);
        check(dm.next_minus(&d("123456"), 3), false, "123", 3);
        check(dm.next_plus(&d("123456"), 3), false, "124", 3);
        check(dm.next_plus(&d("-123456"), 3), true, "123", 3);
        check(dm.next_minus(&d("1.2300"), 3), false, "122", -2);
        check(dm.plus(&d("-0E-3"), 5, F), true, "0", -3);
        check(dm.plus(&d("-0E-3"), 5, C), false, "0", -3);
        check(dm.plus(&d("123456"), 3, C), false, "124", 3);
        check(dm.plus(&d("-123456"), 3, C), true, "123", 3);
        check(dm.scaleb(&d("123456"), -3, 4, F), false, "1234", -1);
        check(dm.scaleb(&d("-123456"), -3, 4, F), true, "1235", -1);
        assert!(dm.next_plus(&Dec::zero(), 5).is_err());
    }

    #[test]
    fn ln_and_exp_are_correctly_rounded() {
        let mut dm = Decimals::new();
        // ln(2) = 0.693147180559945309417232121458176568...
        check(dm.ln_int(&Int::from(2u32), 10), false, "6931471806", -10);
        check(
            dm.ln_int(&Int::from(2u32), 30),
            false,
            "693147180559945309417232121458",
            -30,
        );
        // ln(10) = 2.302585092994045684017991454684...
        check(dm.ln_int(&Int::from(10u32), 12), false, "230258509299", -11);
        // exp(1) = 2.718281828459045235360287471352...
        check(dm.exp(&d("1"), 20), false, "27182818284590452354", -19);
        // exp(-1) = 0.367879441171442321595523770161...
        check(dm.exp(&d("-1"), 15), false, "367879441171442", -15);
        // exp(-100) = 3.720075976020835962959695803863e-44
        check(dm.exp(&d("-100"), 12), false, "372007597602", -55);
        check(dm.exp(&d("0E-5"), 7), false, "1", 0);
        assert!(dm.ln_int(&Int::ONE, 5).is_err());
    }

    #[test]
    fn comparisons_and_python_min_max() {
        let mut dm = Decimals::new();
        let mut cmp = |a: &str, b: &str| dm.cmp(&d(a), &d(b)).unwrap();
        assert_eq!(cmp("1.0", "1"), Ordering::Equal);
        assert_eq!(cmp("-0", "0E-5"), Ordering::Equal);
        assert_eq!(cmp("-2", "1"), Ordering::Less);
        assert_eq!(cmp("-2", "-1.5"), Ordering::Less);
        assert_eq!(cmp("12.5", "1.25E+1"), Ordering::Equal);
        assert_eq!(cmp("9.99", "10"), Ordering::Less);
        assert_eq!(cmp("1.01", "1.1"), Ordering::Less);
        let (a, b) = (d("1.0"), d("1"));
        assert_eq!(tuple(dm.min(&a, &b).unwrap()), tuple(&a));
        assert_eq!(tuple(dm.max(&a, &b).unwrap()), tuple(&a));
        let zero = Dec::zero();
        let neg_zero = d("-0E-3");
        assert_eq!(tuple(dm.max(&zero, &neg_zero).unwrap()), tuple(&zero));
    }

    #[test]
    fn parse_and_display_round_trip() {
        for text in ["0E0", "-0E-7", "123E-5", "-99999E12", "1E-400"] {
            assert_eq!(Dec::parse(text).unwrap().to_string(), text);
        }
        assert!(Dec::parse("12").is_none());
        assert!(Dec::parse("1.5E2").is_none());
        assert_eq!(Dec::parse("00120E1").unwrap().digits(), 3);
    }

    #[test]
    fn digit_counts_are_exact() {
        let mut dm = Decimals::new();
        let ten = Int::from(10u32);
        for k in 0..60u64 {
            let p = ten.checked_pow(k).unwrap();
            assert_eq!(dm.count_digits(&p).unwrap(), k + 1);
            if k > 0 {
                assert_eq!(dm.count_digits(&(p.clone() - Int::ONE)).unwrap(), k);
            }
        }
    }
}
