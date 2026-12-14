//! Decimal prediction from expansion prefixes, as `ceexp.compute.decimal_predict`.
//!
//! A finite prefix of an Engel, Pierce, continued-fraction or Lüroth expansion fixes a
//! rational cylinder: the closed interval that contains every real number whose
//! expansion starts with that prefix. [`predict_decimal`] gives the decimal digits that
//! every number of a rational interval shares.
//!
//! Each cylinder is computed with one recurrence over a common denominator and is
//! normalized once at the end. Normalized fractions are unique, so the result is exactly
//! the pair of `Fraction` values that Python builds step by step.

use crate::KernelError;
use crate::bigint::Int;
use crate::exact_interval::Rational;

const ENGEL_ORDER: KernelError =
    KernelError::InvalidArgument("Engel terms must be non-decreasing >= 2");
const PIERCE_ORDER: KernelError =
    KernelError::InvalidArgument("Pierce terms must be strictly increasing >= 1");
const CF_EMPTY: KernelError =
    KernelError::InvalidArgument("continued fraction prefix must contain at least a_0");
const CF_QUOTIENT: KernelError =
    KernelError::InvalidArgument("continued fraction partial quotients must be >= 1");
const LUROTH_DIGIT: KernelError = KernelError::InvalidArgument("Luroth digits must be >= 2");
const INVALID_INTERVAL: KernelError = KernelError::InvalidArgument("invalid interval: lo > hi");
const NEGATIVE_DIGITS: KernelError =
    KernelError::InvalidArgument("max_digits must be non-negative");

/// Fractional digits produced per division in [`predict_decimal`]; `10^18 < 2^63`.
const CHUNK: u64 = 18;

/// The cylinder `[0, 1]` of an empty Engel, Pierce or Lüroth prefix.
fn unit_cylinder() -> (Rational, Rational) {
    (Rational::from_int(Int::ZERO), Rational::from_int(Int::ONE))
}

/// Cylinder of the Engel prefix `[a_1, ..., a_k]`, with `2 <= a_1 <= ... <= a_k`:
/// `[S_k, S_k + 1 / (a_1 ... a_k (a_k - 1))]`, where `S_k = sum_j 1 / (a_1 ... a_j)`.
pub fn cylinder_engel(terms: &[Int]) -> Result<(Rational, Rational), KernelError> {
    let Some(last) = terms.last() else {
        return Ok(unit_cylinder());
    };
    let two = Int::from(2u32);
    let mut prev = &two;
    // S_j = num / den with den = a_1 ... a_j, so num_j = num_{j-1} a_j + 1.
    let mut num = Int::ZERO;
    let mut den = Int::ONE;
    for a in terms {
        if a < prev {
            return Err(ENGEL_ORDER);
        }
        prev = a;
        den = den.checked_mul(a)?;
        num = num.checked_mul(a)? + Int::ONE;
    }
    // S_k + 1 / (den (a_k - 1)) = (num (a_k - 1) + 1) / (den (a_k - 1)).
    let last_minus_one = last - &Int::ONE;
    let hi_num = num.checked_mul(&last_minus_one)? + Int::ONE;
    let hi_den = den.checked_mul(&last_minus_one)?;
    Ok((Rational::new(num, den)?, Rational::new(hi_num, hi_den)?))
}

/// Cylinder of the Pierce prefix `[b_1, ..., b_k]`, with `1 <= b_1 < ... < b_k`. The
/// series alternates with decreasing terms, so the value lies between `S_k` and
/// `S_k + (-1)^k / (b_1 ... b_k (b_k + 1))`.
pub fn cylinder_pierce(terms: &[Int]) -> Result<(Rational, Rational), KernelError> {
    let Some(last) = terms.last() else {
        return Ok(unit_cylinder());
    };
    let zero = Int::ZERO;
    let mut prev = &zero;
    // S_j = num / den with den = b_1 ... b_j, so num_j = num_{j-1} b_j + (-1)^(j-1).
    let mut num = Int::ZERO;
    let mut den = Int::ONE;
    for (index, b) in terms.iter().enumerate() {
        if b <= prev {
            return Err(PIERCE_ORDER);
        }
        prev = b;
        den = den.checked_mul(b)?;
        let scaled = num.checked_mul(b)?;
        num = if index % 2 == 0 {
            scaled + Int::ONE
        } else {
            scaled - Int::ONE
        };
    }
    // The tail 1 / (den (b_k + 1)), on the common denominator den (b_k + 1).
    let last_plus_one = last + &Int::ONE;
    let tail_den = den.checked_mul(&last_plus_one)?;
    let scaled = num.checked_mul(&last_plus_one)?;
    let sum = Rational::new(num, den)?;
    if terms.len() % 2 == 1 {
        // The next term is subtracted: the value lies in [S_k - tail, S_k].
        Ok((Rational::new(scaled - Int::ONE, tail_den)?, sum))
    } else {
        Ok((sum, Rational::new(scaled + Int::ONE, tail_den)?))
    }
}

/// Cylinder of the continued-fraction prefix `[a_0; a_1, ..., a_k]`, with `a_i >= 1`
/// for `i >= 1`: the convergent `p_k / q_k` and the mediant
/// `(p_k + p_{k-1}) / (q_k + q_{k-1})`, in increasing order.
pub fn cylinder_cf(terms: &[Int]) -> Result<(Rational, Rational), KernelError> {
    let Some((a0, rest)) = terms.split_first() else {
        return Err(CF_EMPTY);
    };
    if rest.is_empty() {
        return Ok((
            Rational::from_int(a0.clone()),
            Rational::from_int(a0 + &Int::ONE),
        ));
    }
    let one = Int::ONE;
    let (mut p_prev, mut p_cur) = (Int::ONE, a0.clone());
    let (mut q_prev, mut q_cur) = (Int::ZERO, Int::ONE);
    for a in rest {
        if a < &one {
            return Err(CF_QUOTIENT);
        }
        let p_next = p_cur.checked_mul(a)? + &p_prev;
        let q_next = q_cur.checked_mul(a)? + &q_prev;
        p_prev = core::mem::replace(&mut p_cur, p_next);
        q_prev = core::mem::replace(&mut q_cur, q_next);
    }
    let mediant = Rational::new(&p_cur + &p_prev, &q_cur + &q_prev)?;
    let convergent = Rational::new(p_cur, q_cur)?;
    if convergent <= mediant {
        Ok((convergent, mediant))
    } else {
        Ok((mediant, convergent))
    }
}

/// Cylinder of the Lüroth prefix `[d_1, ..., d_k]`, with `d_i >= 2`:
/// `[L_k, L_k + prod_i 1 / (d_i (d_i - 1))]`.
pub fn cylinder_luroth(terms: &[Int]) -> Result<(Rational, Rational), KernelError> {
    if terms.is_empty() {
        return Ok(unit_cylinder());
    }
    let two = Int::from(2u32);
    // Invariant: L_j = num / width_den, where 1 / width_den = prod_{i <= j} 1 / (d_i (d_i - 1))
    // is the width of the cylinder after j digits. Each digit adds 1 / (width_den d_j).
    let mut num = Int::ZERO;
    let mut width_den = Int::ONE;
    for d in terms {
        if d < &two {
            return Err(LUROTH_DIGIT);
        }
        let d_minus_one = d - &Int::ONE;
        // L_j = (num d_j + 1) / (width_den d_j), rewritten over width_den d_j (d_j - 1).
        num = (num.checked_mul(d)? + Int::ONE).checked_mul(&d_minus_one)?;
        width_den = width_den.checked_mul(d)?.checked_mul(&d_minus_one)?;
    }
    let hi_num = &num + &Int::ONE;
    Ok((
        Rational::new(num, width_den.clone())?,
        Rational::new(hi_num, width_den)?,
    ))
}

/// Decimal digits shared by every number of a rational interval.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Prediction {
    /// The interval lies in `(-inf, 0]` and contains a negative number.
    pub negative: bool,
    /// Integer part of the absolute values, shared by the whole interval.
    pub integer_part: Int,
    /// Fractional digits shared by the whole interval, as ASCII.
    pub digits: String,
    /// The digits of the two endpoints at the first position where they differ, when
    /// that position comes within `max_digits`.
    pub next_digits: Option<(u8, u8)>,
}

/// The decimal prefix frozen by `[lo, hi]`, as `predict_decimal_from_rational_interval`.
///
/// `None` when no digit is frozen: the interval contains numbers of both signs, or
/// numbers with different integer parts. Otherwise the shared integer part, then up to
/// `max_digits` shared fractional digits.
pub fn predict_decimal(
    lo: &Rational,
    hi: &Rational,
    max_digits: i64,
) -> Result<Option<Prediction>, KernelError> {
    if lo > hi {
        return Err(INVALID_INTERVAL);
    }
    let Ok(max_digits) = u64::try_from(max_digits) else {
        return Err(NEGATIVE_DIGITS);
    };
    if lo.is_negative() && hi.is_positive() {
        return Ok(None);
    }
    let negative = lo.is_negative() && !hi.is_positive();
    let (a, b) = if negative {
        (hi.neg(), lo.neg())
    } else {
        (lo.clone(), hi.clone())
    };
    // Both endpoints are now non-negative over positive denominators.
    let split = |x: &Rational| x.numer().divmod_floor(x.denom()).ok_or(INVALID_INTERVAL);
    let (integer_part, mut rem_lo) = split(&a)?;
    let (int_hi, mut rem_hi) = split(&b)?;
    if integer_part != int_hi {
        return Ok(None);
    }
    let mut digits = String::new();
    let mut next_digits = None;
    let mut left = max_digits;
    while left > 0 {
        let width = left.min(CHUNK);
        let scale = Int::from(10u64.pow(width as u32));
        let (chunk_lo, r_lo) = rem_lo
            .checked_mul(&scale)?
            .divmod_floor(a.denom())
            .ok_or(INVALID_INTERVAL)?;
        let (chunk_hi, r_hi) = rem_hi
            .checked_mul(&scale)?
            .divmod_floor(b.denom())
            .ok_or(INVALID_INTERVAL)?;
        let text_lo = padded(&chunk_lo, width);
        if chunk_lo == chunk_hi {
            digits
                .try_reserve(text_lo.len())
                .map_err(|_| KernelError::Alloc)?;
            digits.push_str(&text_lo);
        } else {
            let text_hi = padded(&chunk_hi, width);
            let (bytes_lo, bytes_hi) = (text_lo.as_bytes(), text_hi.as_bytes());
            let first = (0..bytes_lo.len())
                .find(|&i| bytes_lo[i] != bytes_hi[i])
                .unwrap_or(bytes_lo.len());
            digits.push_str(&text_lo[..first]);
            if first < bytes_lo.len() {
                next_digits = Some((bytes_lo[first] - b'0', bytes_hi[first] - b'0'));
            }
            break;
        }
        rem_lo = r_lo;
        rem_hi = r_hi;
        left -= width;
    }
    Ok(Some(Prediction {
        negative,
        integer_part,
        digits,
        next_digits,
    }))
}

/// `value` (in `[0, 10^width)`) as exactly `width` decimal digits.
fn padded(value: &Int, width: u64) -> String {
    let text = value.to_decimal();
    let mut out = "0".repeat((width as usize).saturating_sub(text.len()));
    out.push_str(&text);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn int(v: i64) -> Int {
        Int::from(v)
    }

    fn q(num: i64, den: i64) -> Rational {
        Rational::new(int(num), int(den)).unwrap()
    }

    fn ints(values: &[i64]) -> Vec<Int> {
        values.iter().map(|&v| int(v)).collect()
    }

    /// Small deterministic generator (xorshift64*).
    struct Words(u64);

    impl Words {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
        }

        fn below(&mut self, n: u64) -> i64 {
            (self.next() % n) as i64
        }
    }

    // Oracles: the Python algorithms, step by step on `Rational`, which normalizes
    // after every operation (as `Fraction` does).

    fn oracle_engel(terms: &[i64]) -> (Rational, Rational) {
        let (mut sum, mut prod) = (q(0, 1), 1i64);
        for &a in terms {
            prod *= a;
            sum = sum.add(&q(1, prod)).unwrap();
        }
        let last = *terms.last().unwrap();
        let hi = sum.add(&q(1, prod * (last - 1))).unwrap();
        (sum, hi)
    }

    fn oracle_pierce(terms: &[i64]) -> (Rational, Rational) {
        let (mut sum, mut prod) = (q(0, 1), 1i64);
        for (index, &b) in terms.iter().enumerate() {
            prod *= b;
            let term = q(1, prod);
            sum = if index % 2 == 0 {
                sum.add(&term).unwrap()
            } else {
                sum.sub(&term).unwrap()
            };
        }
        let tail = q(1, prod * (terms.last().unwrap() + 1));
        if terms.len() % 2 == 1 {
            (sum.sub(&tail).unwrap(), sum)
        } else {
            let hi = sum.add(&tail).unwrap();
            (sum, hi)
        }
    }

    fn oracle_luroth(terms: &[i64]) -> (Rational, Rational) {
        let (mut lo, mut width) = (q(0, 1), q(1, 1));
        for &d in terms {
            lo = lo.add(&width.mul(&q(1, d)).unwrap()).unwrap();
            width = width.mul(&q(1, d * (d - 1))).unwrap();
        }
        let hi = lo.add(&width).unwrap();
        (lo, hi)
    }

    /// The value of `[a_0; a_1, ..., a_k]` evaluated from the right.
    fn cf_value(terms: &[i64]) -> Rational {
        let (last, init) = terms.split_last().unwrap();
        let mut value = q(*last, 1);
        for &a in init.iter().rev() {
            value = q(a, 1).add(&value.recip().unwrap()).unwrap();
        }
        value
    }

    #[test]
    fn empty_prefixes() {
        let unit = (q(0, 1), q(1, 1));
        assert_eq!(cylinder_engel(&[]).unwrap(), unit);
        assert_eq!(cylinder_pierce(&[]).unwrap(), unit);
        assert_eq!(cylinder_luroth(&[]).unwrap(), unit);
        assert_eq!(cylinder_cf(&[]), Err(CF_EMPTY));
    }

    #[test]
    fn cylinders_match_term_by_term_sums() {
        let mut words = Words(0x51ed_270b_27d3_f4a9);
        for _ in 0..300 {
            let k = 1 + words.below(7) as usize;
            let mut engel = vec![2 + words.below(4)];
            let mut pierce = vec![1 + words.below(3)];
            let mut luroth = Vec::new();
            for _ in 1..k {
                engel.push(engel.last().unwrap() + words.below(3));
                pierce.push(pierce.last().unwrap() + 1 + words.below(3));
            }
            for _ in 0..k {
                luroth.push(2 + words.below(6));
            }
            assert_eq!(cylinder_engel(&ints(&engel)).unwrap(), oracle_engel(&engel));
            assert_eq!(
                cylinder_pierce(&ints(&pierce)).unwrap(),
                oracle_pierce(&pierce)
            );
            assert_eq!(
                cylinder_luroth(&ints(&luroth)).unwrap(),
                oracle_luroth(&luroth)
            );
        }
    }

    #[test]
    fn cf_cylinder_has_the_convergent_and_its_mediant() {
        // Oracle: the convergent is the prefix evaluated from the right, and the other
        // endpoint is the prefix with a_k + 1, which equals the mediant.
        let mut words = Words(0x2b99_2ddf_a232_49d6);
        for _ in 0..300 {
            let k = 2 + words.below(7) as usize;
            let mut terms = vec![words.below(9) - 4];
            for _ in 1..k {
                terms.push(1 + words.below(5));
            }
            let convergent = cf_value(&terms);
            let mut bumped = terms.clone();
            *bumped.last_mut().unwrap() += 1;
            let other = cf_value(&bumped);
            let expected = if convergent <= other {
                (convergent, other)
            } else {
                (other, convergent)
            };
            assert_eq!(cylinder_cf(&ints(&terms)).unwrap(), expected, "{terms:?}");
        }
        assert_eq!(cylinder_cf(&ints(&[-3])).unwrap(), (q(-3, 1), q(-2, 1)));
    }

    #[test]
    fn invalid_prefixes() {
        assert_eq!(cylinder_engel(&ints(&[1])), Err(ENGEL_ORDER));
        assert_eq!(cylinder_engel(&ints(&[3, 2])), Err(ENGEL_ORDER));
        assert_eq!(cylinder_pierce(&ints(&[0])), Err(PIERCE_ORDER));
        assert_eq!(cylinder_pierce(&ints(&[2, 2])), Err(PIERCE_ORDER));
        assert_eq!(cylinder_cf(&ints(&[1, 0])), Err(CF_QUOTIENT));
        assert_eq!(cylinder_luroth(&ints(&[2, 1])), Err(LUROTH_DIGIT));
    }

    /// The Python digit loop, one digit at a time, on the absolute values.
    fn oracle_digits(a: &Rational, b: &Rational, max_digits: usize) -> (String, Option<(u8, u8)>) {
        let (_, mut rem_lo) = a.numer().divmod_floor(a.denom()).unwrap();
        let (_, mut rem_hi) = b.numer().divmod_floor(b.denom()).unwrap();
        let ten = int(10);
        let mut digits = String::new();
        for _ in 0..max_digits {
            let (d_lo, r_lo) = rem_lo
                .checked_mul(&ten)
                .unwrap()
                .divmod_floor(a.denom())
                .unwrap();
            let (d_hi, r_hi) = rem_hi
                .checked_mul(&ten)
                .unwrap()
                .divmod_floor(b.denom())
                .unwrap();
            let (d_lo, d_hi) = (d_lo.to_i64().unwrap() as u8, d_hi.to_i64().unwrap() as u8);
            if d_lo != d_hi {
                return (digits, Some((d_lo, d_hi)));
            }
            digits.push(char::from(b'0' + d_lo));
            rem_lo = r_lo;
            rem_hi = r_hi;
        }
        (digits, None)
    }

    #[test]
    fn prediction_matches_the_digit_by_digit_loop() {
        let mut words = Words(0x3c6e_f372_fe94_f82b);
        for _ in 0..2000 {
            // Close endpoints, so that long shared prefixes (across chunks) occur.
            let den_lo = 1 + words.below(1 << 30);
            let den_hi = 1 + words.below(1 << 30);
            let num_lo = words.below(1 << 40);
            let gap = words.below(4);
            let lo = q(num_lo, den_lo);
            let hi = q(num_lo, den_lo).add(&q(gap, den_hi * den_hi)).unwrap();
            let max_digits = words.below(60) as usize;
            let got = predict_decimal(&lo, &hi, max_digits as i64).unwrap();
            let (int_lo, _) = lo.numer().divmod_floor(lo.denom()).unwrap();
            let (int_hi, _) = hi.numer().divmod_floor(hi.denom()).unwrap();
            if int_lo != int_hi {
                assert_eq!(got, None);
                continue;
            }
            let (digits, next) = oracle_digits(&lo, &hi, max_digits);
            let expected = Prediction {
                negative: false,
                integer_part: int_lo,
                digits,
                next_digits: next,
            };
            assert_eq!(got, Some(expected.clone()));
            // The mirrored interval gives the same digits with a minus sign.
            let mirrored = predict_decimal(&hi.neg(), &lo.neg(), max_digits as i64).unwrap();
            let expected_neg = Prediction {
                negative: !(lo.numer().is_zero() && hi.numer().is_zero()),
                ..expected
            };
            assert_eq!(mirrored, Some(expected_neg));
        }
    }

    #[test]
    fn prediction_edge_cases() {
        // A third: every digit is frozen.
        let third = q(1, 3);
        let got = predict_decimal(&third, &third, 40).unwrap().unwrap();
        assert_eq!(got.digits, "3".repeat(40));
        assert_eq!(got.next_digits, None);
        // [0.25, 0.5]: no fractional digit is frozen; the first ones are 2 and 5.
        let got = predict_decimal(&q(1, 4), &q(1, 2), 10).unwrap().unwrap();
        assert_eq!((got.digits.as_str(), got.next_digits), ("", Some((2, 5))));
        // [-1/2, -1/4] mirrors it, with a minus sign.
        let got = predict_decimal(&q(-1, 2), &q(-1, 4), 10).unwrap().unwrap();
        assert!(got.negative);
        assert_eq!(got.integer_part, Int::ZERO);
        // Numbers of both signs, or different integer parts: nothing is frozen.
        assert_eq!(predict_decimal(&q(-1, 2), &q(1, 2), 10).unwrap(), None);
        assert_eq!(predict_decimal(&q(1, 2), &q(3, 2), 10).unwrap(), None);
        // [0, 0] is not negative; [-1, 0] has different integer parts.
        let zero = q(0, 1);
        let got = predict_decimal(&zero, &zero, 3).unwrap().unwrap();
        assert_eq!((got.negative, got.digits.as_str()), (false, "000"));
        assert_eq!(predict_decimal(&q(-1, 1), &zero, 3).unwrap(), None);
        // Zero digits requested.
        let got = predict_decimal(&third, &third, 0).unwrap().unwrap();
        assert_eq!((got.digits.as_str(), got.next_digits), ("", None));
        // Invalid arguments.
        assert_eq!(
            predict_decimal(&q(1, 2), &q(1, 3), 5),
            Err(INVALID_INTERVAL)
        );
        assert_eq!(predict_decimal(&third, &third, -1), Err(NEGATIVE_DIGITS));
    }
}
