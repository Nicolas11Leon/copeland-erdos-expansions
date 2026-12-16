//! Certified Riemann zeta enclosures, bit for bit as `ceexp.zeta`.
//!
//! - The Bernoulli numbers `B_{2k}` come from an incremental table of integer tangent
//!   numbers (`_ensure_bernoulli_even`), shared by every call as Python shares its own.
//! - The outward-rounded powers `n^e` of a rational exponent
//!   (`_int_pow_rational_endpoints`) use exact integer powers, integer roots for small
//!   denominators, or the correctly rounded `ln` and `exp` of [`crate::decimal`].
//! - The direct sum `sum_{k < N} k^(-s)` multiplies the powers of the smallest prime
//!   factors (`_direct_zeta_sum`).
//! - One Euler–Maclaurin attempt (`_euler_maclaurin_zeta_once`) and the direct path for
//!   moderately large `s` (the second fast path of `decimal_zeta_interval`) combine them.
//!
//! Every function follows its Python twin step by step on [`Dec`] values, so both return
//! the same `Decimal` endpoints, exponents included. Python keeps the choice of the
//! parameters (`n_cut`, the number of terms and the working precision, some of it in
//! floating point), the guards and the error messages.

use core::cmp::Ordering;
use std::sync::Mutex;

use crate::KernelError;
use crate::bigint::Int;
use crate::decimal::{Dec, Decimals, Round};
use crate::exact_interval::Rational;

/// `_EXACT_POW_MAX_EXP`: largest exponent of the exact-power and integer-root paths.
const EXACT_POW_MAX_EXP: u64 = 10_000;
/// `_EXACT_POW_MAX_BITS`: bit budget of an exact integer power.
const EXACT_POW_MAX_BITS: u64 = 256;
/// `_SMALL_IROOT_MAX_Q` and `_SMALL_IROOT_MAX_DIGITS`: integer roots serve denominators
/// `q <= 24` while `q * (prec + 2) <= 4096`, and `q == 2` always.
const SMALL_IROOT_MAX_Q: u64 = 24;
const SMALL_IROOT_MAX_DIGITS: u64 = 4096;
/// Bernoulli numbers added to the shared table at a time beyond the one requested.
const TABLE_CHUNK: u64 = 16;

const POISONED: KernelError = KernelError::InvalidArgument("Bernoulli table unavailable");
const BAD_ARGUMENT: KernelError =
    KernelError::InvalidArgument("argument outside the kernel domain");
const DIVISION_BY_ZERO: KernelError =
    KernelError::DivisionByZero("Interval division by interval containing zero");

use Round::{Ceiling, Floor};

/// The shared table: `even[k] = (numerator, denominator)` of `B_{2k}`, and the last
/// column of the tangent-number recurrence, scaled, as little-endian 64-bit limbs:
/// `column[i] = U(n, i + 1) = T(n, i + 1) / (n - i - 1)!` for `n = even.len() - 1` (see
/// [`Tangents::step`]).
struct Tangents {
    even: Vec<(Int, Int)>,
    column: Vec<Vec<u64>>,
}

static TABLE: Mutex<Tangents> = Mutex::new(Tangents {
    even: Vec::new(),
    column: Vec::new(),
});

/// Largest index of the table. It keeps the factors `(j - k + 1)(j - k + 2) <= (j - 1) j`
/// of the recurrence below `2^64`, as [`add_mul_limbs`] needs.
const MAX_TABLE_INDEX: u64 = u32::MAX as u64;

fn small(v: u64) -> Int {
    Int::from(v)
}

/// `digits + extra` as an exponent magnitude, refused beyond `i64`.
fn neg_exponent(digits: u64, extra: u64) -> Result<i64, KernelError> {
    digits
        .checked_add(extra)
        .and_then(|v| i64::try_from(v).ok())
        .ok_or(BAD_ARGUMENT)
}

/// `x <- x + c y` on nonnegative integers held as little-endian 64-bit limbs, in one pass
/// and in place. Each step `x_i + c y_i + carry` is below `2^128`, for any `c < 2^64`.
fn add_mul_limbs(x: &mut Vec<u64>, y: &[u64], c: u64) -> Result<(), KernelError> {
    if x.len() < y.len() {
        x.try_reserve(y.len() - x.len() + 1)
            .map_err(|_| KernelError::Alloc)?;
        x.resize(y.len(), 0);
    }
    let c = u128::from(c);
    let mut carry = 0u64;
    // The limbs that y has, then those above it, so that no step tests for a limb of y.
    let (low, high) = x.split_at_mut(y.len());
    for (limb, &other) in low.iter_mut().zip(y) {
        let t = u128::from(other) * c + u128::from(*limb) + u128::from(carry);
        *limb = t as u64;
        carry = (t >> 64) as u64;
    }
    for limb in high {
        if carry == 0 {
            break;
        }
        let (sum, overflow) = limb.overflowing_add(carry);
        *limb = sum;
        carry = u64::from(overflow);
    }
    if carry > 0 {
        x.try_reserve(1).map_err(|_| KernelError::Alloc)?;
        x.push(carry);
    }
    Ok(())
}

impl Tangents {
    /// Extends the table to index `max_k`, as `_ensure_bernoulli_even`.
    fn extend(&mut self, max_k: u64) -> Result<(), KernelError> {
        if self.even.is_empty() {
            self.even.push((Int::ONE, Int::ONE));
            self.column.clear();
        }
        let start = self.even.len() as u64;
        if max_k < start {
            return Ok(());
        }
        if max_k > MAX_TABLE_INDEX {
            return Err(KernelError::TooLarge);
        }
        let grow = usize::try_from(max_k + 1 - start).map_err(|_| KernelError::TooLarge)?;
        self.even
            .try_reserve(grow)
            .map_err(|_| KernelError::Alloc)?;
        self.column
            .try_reserve(grow)
            .map_err(|_| KernelError::Alloc)?;
        for j in start..=max_k {
            match self.step(j) {
                Ok(b) => self.even.push(b),
                Err(err) => {
                    // A column left half updated cannot be extended: rebuild from B_0.
                    self.even.truncate(1);
                    self.column.clear();
                    return Err(err);
                }
            }
        }
        Ok(())
    }

    /// Advances the column from `U(j - 1, .)` to `U(j, .)` in place and returns `B_{2j}`.
    ///
    /// The tangent numbers `T_j = T(j, j)` come from the recurrence of
    /// `_ensure_bernoulli_even`: `T(j, 1) = (j - 1)!`,
    /// `T(j, k) = (j - k) T(j - 1, k) + (j - k + 2) T(j, k - 1)` for `2 <= k <= j`. The
    /// column holds `U(j, k) = T(j, k) / (j - k)!` instead. Dividing the recurrence by
    /// `(j - k)!` gives `U(j, 1) = 1` and
    /// `U(j, k) = U(j - 1, k) + (j - k + 1)(j - k + 2) U(j, k - 1)`, with
    /// `U(j - 1, j) = 0`: one product by a word per limb instead of two, on smaller
    /// integers, and `U(j, j) = T_j`. Then
    /// `B_{2j} = (-1)^(j - 1) 2j T_j / (4^j (4^j - 1))` in lowest terms.
    fn step(&mut self, j: u64) -> Result<(Int, Int), KernelError> {
        let col = &mut self.column;
        if j == 1 {
            col.clear();
            col.push(vec![1]);
        } else {
            // col[0] = U(j, 1) = 1 for every j.
            for k in 2..j {
                let (done, rest) = col.split_at_mut((k - 1) as usize);
                let factor = (j - k + 1) * (j - k + 2);
                add_mul_limbs(&mut rest[0], &done[(k - 2) as usize], factor)?;
            }
            let previous = &col[(j - 2) as usize];
            let mut last = Vec::new();
            last.try_reserve_exact(previous.len() + 1)
                .map_err(|_| KernelError::Alloc)?;
            add_mul_limbs(&mut last, previous, 2)?;
            col.push(last);
        }
        let tangent = Int::from_limbs_le(&col[(j - 1) as usize]);
        // In lowest terms, 4^j (4^j - 1) loses its powers of 2 by a shift and its odd
        // factor 4^j - 1, half its size, by a gcd. The fraction in lowest terms with a
        // positive denominator is unique, so it is the same as by one gcd of both terms.
        let num = small(2 * j).checked_mul(&tangent)?;
        let twos = num.trailing_zeros().unwrap_or(0).min(2 * j);
        let num = num.shr_floor(twos);
        let odd = &Int::ONE.checked_shl(2 * j)? - &Int::ONE;
        let g = num.gcd(&odd);
        let mut num = num.div_exact(&g).ok_or(BAD_ARGUMENT)?;
        let den = odd
            .div_exact(&g)
            .ok_or(BAD_ARGUMENT)?
            .checked_shl(2 * j - twos)?;
        if j % 2 == 0 {
            num = -num;
        }
        Ok((num, den))
    }
}

/// `B_{2k}` for `k` in `from..=to`, extending the shared table as needed.
fn bernoulli_range(from: u64, to: u64) -> Result<Vec<(Int, Int)>, KernelError> {
    let mut table = TABLE.lock().map_err(|_| POISONED)?;
    table.extend(to)?;
    Ok(table.even[from as usize..=to as usize].to_vec())
}

/// `B_{2k}` as a normalized fraction `(numerator, denominator)`, as `_bernoulli_even`.
pub fn bernoulli_even(k: u64) -> Result<(Int, Int), KernelError> {
    Ok(bernoulli_range(k, k)?.swap_remove(0))
}

/// Empties the shared Bernoulli table (for cold-start measurements).
pub fn clear_cache() {
    if let Ok(mut table) = TABLE.lock() {
        table.even = Vec::new();
        table.column = Vec::new();
    }
}

/// An outward-rounded decimal interval, as `ceexp.zeta.DecimalInterval`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DecIv {
    /// Lower end, rounded toward `-inf`.
    pub lo: Dec,
    /// Upper end, rounded toward `+inf`.
    pub hi: Dec,
    /// Working precision.
    pub prec: u64,
}

impl DecIv {
    fn new(lo: Dec, hi: Dec, prec: u64) -> DecIv {
        DecIv { lo, hi, prec }
    }

    fn point(d: Dec, prec: u64) -> DecIv {
        DecIv::new(d.clone(), d, prec)
    }
}

fn is_nonneg(x: &Dec) -> bool {
    x.signum() != Ordering::Less
}

fn is_nonpos(x: &Dec) -> bool {
    x.signum() != Ordering::Greater
}

/// `DecimalInterval.from_int(n, prec)`.
fn iv_from_int(dm: &mut Decimals, n: &Int, prec: u64) -> Result<DecIv, KernelError> {
    Ok(DecIv::point(dm.int(n)?, prec))
}

/// `DecimalInterval.from_fraction(fr, prec)` for a normalized fraction.
fn iv_from_fraction(dm: &mut Decimals, fr: &Rational, prec: u64) -> Result<DecIv, KernelError> {
    if *fr.denom() == Int::ONE {
        return iv_from_int(dm, fr.numer(), prec);
    }
    let lo = dm.div_int(fr.numer(), fr.denom(), prec, Floor)?;
    let hi = dm.div_int(fr.numer(), fr.denom(), prec, Ceiling)?;
    Ok(DecIv::new(lo, hi, prec))
}

/// `DecimalInterval.__add__`.
fn iv_add(dm: &mut Decimals, a: &DecIv, b: &DecIv) -> Result<DecIv, KernelError> {
    let p = a.prec.max(b.prec);
    let lo = dm.add(&a.lo, &b.lo, p, Floor)?;
    let hi = dm.add(&a.hi, &b.hi, p, Ceiling)?;
    Ok(DecIv::new(lo, hi, p))
}

/// `DecimalInterval.__mul__`, with Python's case analysis on the signs.
fn iv_mul(dm: &mut Decimals, a: &DecIv, b: &DecIv) -> Result<DecIv, KernelError> {
    let p = a.prec.max(b.prec);
    let (a0, a1, b0, b1) = (&a.lo, &a.hi, &b.lo, &b.hi);
    let pair =
        |dm: &mut Decimals, l: (&Dec, &Dec), h: (&Dec, &Dec)| -> Result<DecIv, KernelError> {
            let lo = dm.mul(l.0, l.1, p, Floor)?;
            let hi = dm.mul(h.0, h.1, p, Ceiling)?;
            Ok(DecIv::new(lo, hi, p))
        };
    if is_nonneg(a0) && is_nonneg(b0) {
        return pair(dm, (a0, b0), (a1, b1));
    }
    if is_nonpos(a1) && is_nonpos(b1) {
        return pair(dm, (a1, b1), (a0, b0));
    }
    if is_nonneg(a0) && is_nonpos(b1) {
        return pair(dm, (a1, b0), (a0, b1));
    }
    if is_nonpos(a1) && is_nonneg(b0) {
        return pair(dm, (a0, b1), (a1, b0));
    }
    if is_nonneg(a0) {
        return pair(dm, (a1, b0), (a1, b1));
    }
    if is_nonneg(b0) {
        return pair(dm, (a0, b1), (a1, b1));
    }
    if is_nonpos(a1) {
        return pair(dm, (a0, b1), (a0, b0));
    }
    if is_nonpos(b1) {
        return pair(dm, (a1, b0), (a0, b0));
    }
    let l1 = dm.mul(a0, b1, p, Floor)?;
    let l2 = dm.mul(a1, b0, p, Floor)?;
    let lo = dm.min(&l1, &l2)?.clone();
    let h1 = dm.mul(a0, b0, p, Ceiling)?;
    let h2 = dm.mul(a1, b1, p, Ceiling)?;
    let hi = dm.max(&h1, &h2)?.clone();
    Ok(DecIv::new(lo, hi, p))
}

/// `DecimalInterval.__truediv__`.
fn iv_div(dm: &mut Decimals, a: &DecIv, b: &DecIv) -> Result<DecIv, KernelError> {
    if is_nonpos(&b.lo) && is_nonneg(&b.hi) {
        return Err(DIVISION_BY_ZERO);
    }
    let p = a.prec.max(b.prec);
    if is_nonneg(&a.lo) && b.lo.signum() == Ordering::Greater {
        let lo = dm.div(&a.lo, &b.hi, p, Floor)?;
        let hi = dm.div(&a.hi, &b.lo, p, Ceiling)?;
        return Ok(DecIv::new(lo, hi, p));
    }
    let mut ends = Vec::with_capacity(2);
    for round in [Floor, Ceiling] {
        let quotients = [
            dm.div(&a.lo, &b.lo, p, round)?,
            dm.div(&a.lo, &b.hi, p, round)?,
            dm.div(&a.hi, &b.lo, p, round)?,
            dm.div(&a.hi, &b.hi, p, round)?,
        ];
        // Python's min and max keep the first of equal values.
        let mut best = &quotients[0];
        for q in &quotients[1..] {
            let order = dm.cmp(q, best)?;
            if (round == Floor && order == Ordering::Less)
                || (round == Ceiling && order == Ordering::Greater)
            {
                best = q;
            }
        }
        ends.push(best.clone());
    }
    let hi = ends.pop().ok_or(BAD_ARGUMENT)?;
    let lo = ends.pop().ok_or(BAD_ARGUMENT)?;
    Ok(DecIv::new(lo, hi, p))
}

/// `DecimalInterval.width()`: `hi - lo` rounded up.
fn iv_width(dm: &mut Decimals, a: &DecIv) -> Result<Dec, KernelError> {
    dm.sub(&a.hi, &a.lo, a.prec, Ceiling)
}

/// `_iroot(n, q)`: `(floor(n^(1/q)), exact)`.
fn iroot(n: &Int, q: u64) -> Result<(Int, bool), KernelError> {
    let r = n.iroot_floor(q).ok_or(BAD_ARGUMENT)?;
    let exact = r.checked_pow(q)? == *n;
    Ok((r, exact))
}

/// `_pow_nonneg_decimals`: outward binary exponentiation of `[lo, hi]`, `0 <= lo`.
fn pow_nonneg(
    dm: &mut Decimals,
    lo: &Dec,
    hi: &Dec,
    exp: u64,
    prec: u64,
) -> Result<(Dec, Dec), KernelError> {
    let (mut res_lo, mut res_hi) = (Dec::one(), Dec::one());
    let (mut base_lo, mut base_hi) = (lo.clone(), hi.clone());
    let mut e = exp;
    while e > 0 {
        if e & 1 == 1 {
            res_lo = dm.mul(&res_lo, &base_lo, prec, Floor)?;
            res_hi = dm.mul(&res_hi, &base_hi, prec, Ceiling)?;
        }
        e >>= 1;
        if e > 0 {
            base_lo = dm.mul(&base_lo, &base_lo, prec, Floor)?;
            base_hi = dm.mul(&base_hi, &base_hi, prec, Ceiling)?;
        }
    }
    Ok((res_lo, res_hi))
}

/// `_int_iroot_decimal`: a 1-ulp enclosure of `n^(1/q)` for `n >= 1`, `q >= 2`.
fn int_iroot(dm: &mut Decimals, n: &Int, q: u64, prec: u64) -> Result<(Dec, Dec), KernelError> {
    if *n == Int::ONE {
        return Ok((Dec::one(), Dec::one()));
    }
    let (r0, exact0) = iroot(n, q)?;
    if exact0 {
        let d = dm.int(&r0)?;
        return Ok((d.clone(), d));
    }
    let int_digs = dm.count_digits(&r0)?;
    let scale_exp = (i128::from(prec) + 2 - i128::from(int_digs)).max(1);
    let scale_u = u64::try_from(scale_exp).map_err(|_| BAD_ARGUMENT)?;
    let shift = q.checked_mul(scale_u).ok_or(KernelError::TooLarge)?;
    let scaled = n.checked_mul(&small(10).checked_pow(shift)?)?;
    let (rs, exact_s) = iroot(&scaled, q)?;
    let scale = i64::try_from(scale_exp).map_err(|_| BAD_ARGUMENT)?;
    let lo = dm.int(&rs)?;
    let lo = dm.scaleb(&lo, -scale, prec, Floor)?;
    let hi_root = if exact_s { rs } else { rs + Int::ONE };
    let hi = dm.int(&hi_root)?;
    let hi = dm.scaleb(&hi, -scale, prec, Ceiling)?;
    Ok((lo, hi))
}

/// `_int_pow_exp_ln_endpoints`: `n^(p/q)` from `exp(p/q ln n)` at a guarded precision.
fn exp_ln_endpoints(
    dm: &mut Decimals,
    n: &Int,
    p: &Int,
    q: &Int,
    prec: u64,
) -> Result<(Dec, Dec), KernelError> {
    let abs_p = p.abs();
    let alpha_bits = (i128::from(abs_p.bit_length()) - i128::from(q.bit_length()) + 1).max(0);
    let nb = n.bit_length();
    let total_bits = alpha_bits + i128::from(64 - nb.leading_zeros());
    let arg_digits = (total_bits * 30_103 + 99_999) / 100_000;
    let p_int = u64::try_from(i128::from(prec) + arg_digits + 16).map_err(|_| BAD_ARGUMENT)?;

    let l_hat = dm.ln_int(n, p_int)?;
    let l_lo = dm.next_minus(&l_hat, p_int)?;
    let l_lo = dm.next_minus(&l_lo, p_int)?;
    let l_hi = dm.next_plus(&l_hat, p_int)?;
    let l_hi = dm.next_plus(&l_hi, p_int)?;

    let (a_lo, a_hi) = if *q == Int::ONE {
        let d = dm.int(p)?;
        (d.clone(), d)
    } else {
        (
            dm.div_int(p, q, p_int, Floor)?,
            dm.div_int(p, q, p_int, Ceiling)?,
        )
    };
    let (u_lo, u_hi) = if p.is_positive() {
        (
            dm.mul(&a_lo, &l_lo, p_int, Floor)?,
            dm.mul(&a_hi, &l_hi, p_int, Ceiling)?,
        )
    } else {
        (
            dm.mul(&a_lo, &l_hi, p_int, Floor)?,
            dm.mul(&a_hi, &l_lo, p_int, Ceiling)?,
        )
    };
    let e_lo_raw = dm.exp(&u_lo, p_int)?;
    let e_hi_raw = dm.exp(&u_hi, p_int)?;
    let e_lo = dm.next_minus(&e_lo_raw, p_int)?;
    let e_lo = dm.next_minus(&e_lo, p_int)?;
    let zero = Dec::zero();
    let e_lo = dm.max(&zero, &e_lo)?.clone();
    let e_hi = dm.next_plus(&e_hi_raw, p_int)?;
    let e_hi = dm.next_plus(&e_hi, p_int)?;
    Ok((dm.plus(&e_lo, prec, Floor)?, dm.plus(&e_hi, prec, Ceiling)?))
}

/// `_int_pow_rational_endpoints`: outward-rounded `n^(p/q)` for `n >= 1`, `p != 0`,
/// `q >= 1` and `p/q` in lowest terms.
pub fn power_endpoints(
    dm: &mut Decimals,
    n: &Int,
    p: &Int,
    q: &Int,
    prec: u64,
) -> Result<(Dec, Dec), KernelError> {
    if !n.is_positive() || p.is_zero() || !q.is_positive() || prec == 0 {
        return Err(BAD_ARGUMENT);
    }
    if *n == Int::ONE {
        return Ok((Dec::one(), Dec::one()));
    }
    let one = Dec::one();
    let abs_p = p.abs();
    // Since n >= 2 and 2^4 > 10, |exp| >= 4 (prec + 16) gives 0 < n^exp < 10^-(prec + 16).
    let tiny = q.checked_mul(&small(4).checked_mul(&(small(prec) + small(16)))?)?;
    if p.is_negative() && abs_p >= tiny {
        let bound = Dec::unit(-neg_exponent(prec, 16)?)?;
        return Ok((Dec::zero(), dm.plus(&bound, prec, Ceiling)?));
    }
    let abs_p_small = abs_p.to_u64();
    let q_small = q.to_u64();
    if *q == Int::ONE {
        let e = abs_p_small.ok_or(KernelError::TooLarge)?;
        if e <= EXACT_POW_MAX_EXP
            && e.checked_mul(n.bit_length())
                .is_some_and(|b| b <= EXACT_POW_MAX_BITS.min(3 * prec))
        {
            let exact = dm.int(&n.checked_pow(e)?)?;
            if p.is_positive() {
                return Ok((exact.clone(), exact));
            }
            return Ok((
                dm.div(&one, &exact, prec, Floor)?,
                dm.div(&one, &exact, prec, Ceiling)?,
            ));
        }
        let d_n = dm.int(n)?;
        let (pow_lo, pow_hi) = pow_nonneg(dm, &d_n, &d_n, e, prec)?;
        if p.is_positive() {
            return Ok((pow_lo, pow_hi));
        }
        return Ok((
            dm.div(&one, &pow_hi, prec, Floor)?,
            dm.div(&one, &pow_lo, prec, Ceiling)?,
        ));
    }
    let use_iroot = match (abs_p_small, q_small) {
        (Some(e), Some(qv)) => {
            e <= EXACT_POW_MAX_EXP
                && (qv == 2
                    || (qv <= SMALL_IROOT_MAX_Q
                        && qv.saturating_mul(prec.saturating_add(2)) <= SMALL_IROOT_MAX_DIGITS))
        }
        _ => false,
    };
    if !use_iroot {
        return exp_ln_endpoints(dm, n, p, q, prec);
    }
    let (e, qv) = (abs_p_small.unwrap_or(0), q_small.unwrap_or(2));
    let (r_lo, r_hi) = if e <= 4 {
        int_iroot(dm, &n.checked_pow(e)?, qv, prec)?
    } else {
        let (b_lo, b_hi) = int_iroot(dm, n, qv, prec)?;
        pow_nonneg(dm, &b_lo, &b_hi, e, prec)?
    };
    if p.is_positive() {
        return Ok((r_lo, r_hi));
    }
    Ok((
        dm.div(&one, &r_hi, prec, Floor)?,
        dm.div(&one, &r_lo, prec, Ceiling)?,
    ))
}

/// `_direct_zeta_sum`: `sum_{k=1}^{n_cut - 1} k^(-s)`, each power of a composite `k`
/// the product of those of its smallest prime factor and of the cofactor.
fn direct_sum(
    dm: &mut Decimals,
    s: &Rational,
    n_cut: u64,
    prec: u64,
) -> Result<DecIv, KernelError> {
    if n_cut <= 2 {
        return Ok(DecIv::point(Dec::one(), prec));
    }
    let n = usize::try_from(n_cut).map_err(|_| KernelError::TooLarge)?;
    let mut spf: Vec<u64> = Vec::new();
    spf.try_reserve_exact(n).map_err(|_| KernelError::Alloc)?;
    spf.extend(0..n_cut);
    let limit = small(n_cut - 1)
        .isqrt()
        .and_then(|r| r.to_u64())
        .unwrap_or(0);
    for i in 2..=limit {
        if spf[i as usize] == i {
            let mut j = i * i;
            while j < n_cut {
                if spf[j as usize] == j {
                    spf[j as usize] = i;
                }
                j += i;
            }
        }
    }
    let (neg_p, q) = (-s.numer(), s.denom().clone());
    let mut inv: Vec<(Dec, Dec)> = Vec::new();
    inv.try_reserve_exact(n).map_err(|_| KernelError::Alloc)?;
    inv.push((Dec::zero(), Dec::zero()));
    inv.push((Dec::one(), Dec::one()));
    let (mut sum_lo, mut sum_hi) = (Dec::one(), Dec::one());
    for k in 2..n_cut {
        let pk = spf[k as usize];
        let (lo_k, hi_k) = if pk == k {
            power_endpoints(dm, &small(k), &neg_p, &q, prec)?
        } else {
            let (a, b) = (&inv[pk as usize], &inv[(k / pk) as usize]);
            let lo = dm.mul(&a.0, &b.0, prec, Floor)?;
            let hi = dm.mul(&a.1, &b.1, prec, Ceiling)?;
            (lo, hi)
        };
        sum_lo = dm.add(&sum_lo, &lo_k, prec, Floor)?;
        sum_hi = dm.add(&sum_hi, &hi_k, prec, Ceiling)?;
        inv.push((lo_k, hi_k));
    }
    Ok(DecIv::new(sum_lo, sum_hi, prec))
}

/// The second fast path of `decimal_zeta_interval` for `s > 1`: `n_dir - 1` direct terms
/// and the tail bound `n_dir^(-s) (1 + n_dir / (s - 1))`. `None` when the tail or the
/// width exceeds its target, where Python goes on to Euler–Maclaurin.
pub fn direct_path(
    dm: &mut Decimals,
    s: &Rational,
    digits: u64,
    n_dir: u64,
    prec: u64,
) -> Result<Option<DecIv>, KernelError> {
    let one = Rational::from_int(Int::ONE);
    let s_minus_1 = s.sub(&one)?;
    if !s_minus_1.is_positive() || n_dir < 1 || prec == 0 {
        return Err(BAD_ARGUMENT);
    }
    let eps_stop = Dec::unit(-neg_exponent(digits, 14)?)?;
    let eps_req = Dec::unit(-neg_exponent(digits, 0)?)?;
    let tot = direct_sum(dm, s, n_dir, prec)?;
    let (n_lo, n_hi) = power_endpoints(dm, &small(n_dir), &(-s.numer()), s.denom(), prec)?;
    let n_iv = DecIv::new(n_lo, n_hi, prec);
    let factor = one.add(&Rational::from_int(small(n_dir)).div(&s_minus_1)?)?;
    let factor = iv_from_fraction(dm, &factor, prec)?;
    let tail = iv_mul(dm, &n_iv, &factor)?;
    if dm.cmp(&tail.hi, &eps_stop)? == Ordering::Greater {
        return Ok(None);
    }
    let res = iv_add(dm, &tot, &DecIv::new(Dec::zero(), tail.hi, prec))?;
    let width = iv_width(dm, &res)?;
    if dm.cmp(&width, &eps_req)? == Ordering::Greater {
        return Ok(None);
    }
    Ok(Some(res))
}

/// How one Euler–Maclaurin attempt ended (`_euler_maclaurin_zeta_once`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum EmOutcome {
    /// The enclosure.
    Enclosure(DecIv),
    /// The bracketing remainder (its absolute value given) exceeds `10^-digits`.
    RemainderTooLarge(Dec),
    /// The enclosure width (given) exceeds `10^-digits`.
    WidthTooLarge(Dec),
    /// The asymptotic series turned before reaching the target.
    Turned,
    /// No bracketing term within `m_limit + 1` terms.
    NoBracket,
}

/// One Euler–Maclaurin attempt at `(n_cut, m_limit, prec)`, as
/// `_euler_maclaurin_zeta_once`; Python turns each failure into `None` or its error.
pub fn euler_maclaurin(
    dm: &mut Decimals,
    s: &Rational,
    digits: u64,
    n_cut: u64,
    m_limit: u64,
    prec: u64,
) -> Result<EmOutcome, KernelError> {
    let one = Rational::from_int(Int::ONE);
    let s_minus_1 = s.sub(&one)?;
    if s_minus_1.is_zero() || n_cut < 1 || prec == 0 {
        return Err(BAD_ARGUMENT);
    }
    let eps_req = Dec::unit(-neg_exponent(digits, 0)?)?;
    let eps_stop = Dec::unit(-neg_exponent(digits, 14)?)?;

    let mut tot = direct_sum(dm, s, n_cut, prec)?;
    let (a, b) = power_endpoints(dm, &small(n_cut), &(-s.numer()), s.denom(), prec)?;
    let n_neg_s = DecIv::new(a, b, prec);
    let n_iv = iv_from_int(dm, &small(n_cut), prec)?;
    let n_one_minus_s = iv_mul(dm, &n_iv, &n_neg_s)?;
    let s1 = iv_from_fraction(dm, &s_minus_1, prec)?;
    let head = iv_div(dm, &n_one_minus_s, &s1)?;
    tot = iv_add(dm, &tot, &head)?;
    let two = iv_from_int(dm, &small(2), prec)?;
    let half = iv_div(dm, &n_neg_s, &two)?;
    tot = iv_add(dm, &tot, &half)?;

    let mut rising = iv_from_fraction(dm, s, prec)?;
    let mut n_pow = iv_div(dm, &n_neg_s, &n_iv)?;
    let n2 = small(n_cut).checked_mul(&small(n_cut))?;
    let inv_n2 = iv_from_fraction(dm, &Rational::new(Int::ONE, n2)?, prec)?;

    let zero = Dec::zero();
    let mut prev_term_abs: Option<Dec> = None;
    let mut fact = Int::ONE;
    let mut table: Vec<(Int, Int)> = Vec::new();
    let mut table_from = 1u64;
    let last = m_limit.checked_add(1).ok_or(BAD_ARGUMENT)?;
    for j in 1..=last {
        if j >= table_from + table.len() as u64 {
            let to = (j + TABLE_CHUNK - 1).min(last);
            table = bernoulli_range(j, to)?;
            table_from = j;
        }
        let (bn, bd) = &table[(j - table_from) as usize];
        fact = fact
            .checked_mul(&small(2 * j - 1))?
            .checked_mul(&small(2 * j))?;
        let den = bd.checked_mul(&fact)?;
        let c_lo = dm.div_int(bn, &den, prec, Floor)?;
        let c_hi = dm.div_int(bn, &den, prec, Ceiling)?;
        let c_j = DecIv::new(c_lo, c_hi, prec);
        let term = iv_mul(dm, &c_j, &rising)?;
        let term = iv_mul(dm, &term, &n_pow)?;
        let (lo_abs, hi_abs) = (term.lo.copy_abs(), term.hi.copy_abs());
        let term_abs = dm.max(&lo_abs, &hi_abs)?.clone();
        // s + 2j - 1 > 0.
        let can_bracket = (s.numer() + &small(2 * j - 1).checked_mul(s.denom())?).is_positive();

        if can_bracket && (j == last || dm.cmp(&term_abs, &eps_stop)? == Ordering::Less) {
            if dm.cmp(&term_abs, &eps_req)? == Ordering::Greater {
                return Ok(EmOutcome::RemainderTooLarge(term_abs));
            }
            let rem_lo = dm.min(&zero, &term.lo)?.clone();
            let rem_hi = dm.max(&zero, &term.hi)?.clone();
            let res = iv_add(dm, &tot, &DecIv::new(rem_lo, rem_hi, prec))?;
            let width = iv_width(dm, &res)?;
            if dm.cmp(&width, &eps_req)? == Ordering::Greater {
                return Ok(EmOutcome::WidthTooLarge(width));
            }
            return Ok(EmOutcome::Enclosure(res));
        }
        if can_bracket {
            if let Some(prev) = &prev_term_abs {
                if dm.cmp(&term_abs, prev)? == Ordering::Greater {
                    return Ok(EmOutcome::Turned);
                }
            }
        }
        tot = iv_add(dm, &tot, &term)?;
        if can_bracket {
            prev_term_abs = Some(term_abs);
        }
        let f1 = s.add(&Rational::from_int(small(2 * j - 1)))?;
        let f2 = s.add(&Rational::from_int(small(2 * j)))?;
        let f1 = iv_from_fraction(dm, &f1, prec)?;
        rising = iv_mul(dm, &rising, &f1)?;
        let f2 = iv_from_fraction(dm, &f2, prec)?;
        rising = iv_mul(dm, &rising, &f2)?;
        n_pow = iv_mul(dm, &n_pow, &inv_n2)?;
    }
    Ok(EmOutcome::NoBracket)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(n: i64, d: i64) -> Rational {
        Rational::new(Int::from(n), Int::from(d)).unwrap()
    }

    #[test]
    fn bernoulli_numbers() {
        let expect = [
            (1, 1),
            (1, 6),
            (-1, 30),
            (1, 42),
            (-1, 30),
            (5, 66),
            (-691, 2730),
            (7, 6),
        ];
        for (k, (n, d)) in expect.iter().enumerate() {
            assert_eq!(
                bernoulli_even(k as u64).unwrap(),
                (Int::from(*n as i64), Int::from(*d as i64))
            );
        }
        // B_20 = -174611/330.
        assert_eq!(
            bernoulli_even(10).unwrap(),
            (Int::from(-174_611i64), Int::from(330i64))
        );
    }

    fn limbs_int(limbs: &[u64]) -> Int {
        let bytes: Vec<u8> = limbs.iter().flat_map(|l| l.to_le_bytes()).collect();
        Int::from_sign_magnitude_le(false, &bytes)
    }

    #[test]
    fn limb_steps_carry_like_integers() {
        let cases: [(&[u64], &[u64]); 8] = [
            (&[u64::MAX, u64::MAX], &[u64::MAX]),
            (&[1], &[u64::MAX, u64::MAX, 7]),
            (&[0], &[]),
            (&[], &[u64::MAX, 2]),
            (&[u64::MAX], &[u64::MAX]),
            (&[5, 0, 9], &[u64::MAX, 3]),
            (&[u64::MAX, u64::MAX, u64::MAX], &[1]),
            (&[u64::MAX, 5, 7], &[1]),
        ];
        for (x, y) in cases {
            for c in [0, 1, 2, u64::from(u32::MAX), u64::MAX - 1, u64::MAX] {
                let mut got = x.to_vec();
                add_mul_limbs(&mut got, y, c).unwrap();
                let expect = limbs_int(x) + limbs_int(y).checked_mul(&Int::from(c)).unwrap();
                assert_eq!(limbs_int(&got), expect, "{x:?} {y:?} {c}");
            }
        }
    }

    #[test]
    fn scaled_column_matches_the_tangent_recurrence() {
        // T(j, 1) = (j - 1)!, T(j, k) = (j - k) T(j - 1, k) + (j - k + 2) T(j, k - 1), in
        // Int, as _ensure_bernoulli_even; the table keeps U(j, k) = T(j, k) / (j - k)!.
        const LAST: u64 = 120;
        let mut table = Tangents {
            even: Vec::new(),
            column: Vec::new(),
        };
        let mut col: Vec<Int> = Vec::new();
        for j in 1..=LAST {
            if j == 1 {
                col.push(Int::ONE);
            } else {
                col[0] = col[0].checked_mul(&small(j - 1)).unwrap();
                for k in 2..j {
                    let (done, rest) = col.split_at_mut((k - 1) as usize);
                    rest[0] = rest[0].checked_mul(&small(j - k)).unwrap()
                        + done[(k - 2) as usize]
                            .checked_mul(&small(j - k + 2))
                            .unwrap();
                }
                let last = col[(j - 2) as usize].checked_mul(&small(2)).unwrap();
                col.push(last);
            }
            table.extend(j).unwrap();
            let four = Int::ONE.checked_shl(2 * j).unwrap();
            let den = four.checked_mul(&(&four - &Int::ONE)).unwrap();
            let mut num = small(2 * j).checked_mul(&col[(j - 1) as usize]).unwrap();
            if j % 2 == 0 {
                num = -num;
            }
            let b = Rational::new(num, den).unwrap();
            let (bn, bd) = &table.even[j as usize];
            assert_eq!((bn, bd), (b.numer(), b.denom()), "B_{}", 2 * j);
            let mut factorial = Int::ONE;
            for k in (1..=j).rev() {
                let scaled = Int::from_limbs_le(&table.column[(k - 1) as usize]);
                assert_eq!(
                    scaled.checked_mul(&factorial).unwrap(),
                    col[(k - 1) as usize],
                    "T({j}, {k})"
                );
                factorial = factorial.checked_mul(&small(j - k + 1)).unwrap();
            }
        }
    }

    #[test]
    fn bernoulli_numbers_match_the_binomial_recurrence() {
        // B_0 = 1 and B_m = -(1 / (m + 1)) sum_{i < m} C(m + 1, i) B_i, in exact rationals.
        let mut b: Vec<Rational> = vec![Rational::from_int(Int::ONE)];
        for m in 1..=90u64 {
            let mut sum = Rational::from_int(Int::ZERO);
            let mut binom = Int::ONE;
            for (i, bi) in b.iter().enumerate() {
                let i = i as u64;
                sum = sum
                    .add(&bi.mul(&Rational::from_int(binom.clone())).unwrap())
                    .unwrap();
                binom = binom
                    .checked_mul(&Int::from(m + 1 - i))
                    .unwrap()
                    .div_exact(&Int::from(i + 1))
                    .unwrap();
            }
            b.push(
                sum.neg()
                    .div(&Rational::from_int(Int::from(m + 1)))
                    .unwrap(),
            );
        }
        for k in (0..=45u64).rev() {
            let (num, den) = bernoulli_even(k).unwrap();
            let expect = &b[(2 * k) as usize];
            assert_eq!(
                (&num, &den),
                (expect.numer(), expect.denom()),
                "B_{}",
                2 * k
            );
        }
    }

    #[test]
    fn zeta_two_encloses_pi_squared_over_six() {
        let mut dm = Decimals::new();
        // pi^2/6 = 1.6449340668482264364724151666460251892189499012068
        let out = euler_maclaurin(&mut dm, &q(2, 1), 30, 40, 200, 54).unwrap();
        let EmOutcome::Enclosure(iv) = out else {
            panic!("{out:?}")
        };
        let lo = iv.lo.to_string();
        let hi = iv.hi.to_string();
        assert!(lo.starts_with("164493406684822643647241516664"), "{lo}");
        assert!(hi.starts_with("164493406684822643647241516664"), "{hi}");
    }

    #[test]
    fn powers_cover_every_path() {
        let mut dm = Decimals::new();
        let p = |dm: &mut Decimals, n: i64, a: i64, b: i64, prec: u64| {
            let (lo, hi) =
                power_endpoints(dm, &Int::from(n), &Int::from(a), &Int::from(b), prec).unwrap();
            (lo.to_string(), hi.to_string())
        };
        // Exact integer power and its reciprocal.
        assert_eq!(p(&mut dm, 3, 4, 1, 20), ("81E0".into(), "81E0".into()));
        assert_eq!(p(&mut dm, 2, -3, 1, 5), ("125E-3".into(), "125E-3".into()));
        // sqrt(2) = 1.41421356237..., 2^(-1/2) = 0.70710678118...
        assert_eq!(
            p(&mut dm, 2, 1, 2, 6),
            ("141421E-5".into(), "141422E-5".into())
        );
        assert_eq!(
            p(&mut dm, 2, -1, 2, 6),
            ("707103E-6".into(), "707109E-6".into())
        );
        // The tiny shortcut.
        assert_eq!(p(&mut dm, 2, -100, 1, 5), ("0E0".into(), "1E-21".into()));
        // exp/ln path: 3^(5/(10^6 + 1)) = 1.0000054930...
        assert_eq!(
            p(&mut dm, 3, 5, 1_000_001, 12),
            ("100000549307E-11".into(), "100000549308E-11".into())
        );
    }
}
