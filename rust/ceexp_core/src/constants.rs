//! Certified constants and the exponential, bit for bit as `ceexp.compute.constants`.
//!
//! π comes from the Chudnovsky series, e from `sum 1/k!` and ln 2 from three values of `atanh`, each
//! one summed by binary splitting. Like `exp(x)` (ADR-0017), they return the optimal enclosure, so
//! the algorithm of each language is its own. All reject the same arguments with the same kind of
//! error.
//!
//! Precisions are `i128` inside the module, as in [`crate::bin_interval`]. A
//! precision above the native limit is refused before any series is summed, since its
//! result could not be stored.

use crate::KernelError;
use crate::bigint::{Int, MAX_BITS};
use crate::bin_interval::BinInterval;
use crate::elementary;
use crate::splitting::{self, both};

type Res<T> = Result<T, KernelError>;

pub(crate) const NEGATIVE_BITS: KernelError =
    KernelError::InvalidArgument("bits must be non-negative");

// 1 / pi = 12 sum_{k>=0} (-1)^k (6k)! (A + B k) / ((3k)! (k!)^3 C^(3k + 3/2)), with
// A = 13591409, B = 545140134, C = 640320 and C^3 / 24 = 10939058860032000.
const CHUD_A: u64 = 13_591_409;
const CHUD_B: u64 = 545_140_134;
const CHUD_C3_OVER_24: u64 = 10_939_058_860_032_000;

/// Refuses a precision whose result alone would exceed the native limit.
pub(crate) fn within_limit(bits: i128) -> Res<()> {
    if bits > i128::from(MAX_BITS) {
        return Err(KernelError::TooLarge);
    }
    Ok(())
}

/// The optimal enclosure of an irrational `c` at scale `bits`, from the `lo < 2^w c < hi` of `value(w)`.
fn optimal(bits: i128, value: impl Fn(u64) -> Res<(Int, Int)>) -> Res<BinInterval> {
    if bits < 0 {
        return Err(NEGATIVE_BITS);
    }
    let mut extra = 32;
    loop {
        within_limit(bits + i128::from(extra))?;
        let (lo, hi) = value(bits as u64 + extra)?;
        let floor = lo.shr_floor(extra);
        if floor == hi.shr_floor(extra) {
            let ceil = &floor + &Int::ONE;
            return BinInterval::with_bits(floor, ceil, bits);
        }
        extra *= 2;
    }
}

/// `(P, Q, T)` of the terms `[a, b)` of the Chudnovsky series: their sum is `T / Q` over the term before
/// `a`. `P` is 0 for the `last` ones, which no others follow.
fn chudnovsky(a: u64, b: u64, last: bool) -> Res<(Int, Int, Int)> {
    if b - a == 1 {
        let k = i128::from(a);
        let (p, q) = if a == 0 {
            (Int::ONE, Int::ONE)
        } else {
            let q = Int::from(k * k * k).checked_mul(&Int::from(CHUD_C3_OVER_24))?;
            (Int::from((6 * k - 5) * (2 * k - 1) * (6 * k - 1)), q)
        };
        let factor = Int::from(i128::from(CHUD_A) + i128::from(CHUD_B) * k);
        let t = p.checked_mul(&factor)?;
        return Ok((p, q, if a % 2 == 1 { -t } else { t }));
    }
    let m = (a + b) / 2;
    let ((p1, q1, t1), (p2, q2, t2)) = both(
        47 * (b - a),
        || chudnovsky(a, m, false),
        || chudnovsky(m, b, last),
    )?;
    let p = if last {
        Int::ZERO
    } else {
        p1.checked_mul(&p2)?
    };
    let t = t1.checked_mul(&q2)? + p1.checked_mul(&t2)?;
    Ok((p, q1.checked_mul(&q2)?, t))
}

/// Enclosure of π at precision `bits`.
pub fn pi_interval(bits: i64) -> Res<BinInterval> {
    pi(bits.into())
}

pub(crate) fn pi(bits: i128) -> Res<BinInterval> {
    optimal(bits, pi_bounds)
}

/// `lo < 2^w pi < hi`.
fn pi_bounds(w: u64) -> Res<(Int, Int)> {
    // The signs alternate and the term `n` is below `(A + B n) 2^(-47.11 n)`: with these terms the sum is
    // off by less than `2^(-w - 20)` of its value.
    let (_, q, t) = chudnovsky(0, w / 47 + 2, true)?;
    let cut = q.bit_length().saturating_sub(w + 8);
    // `pi = 426880 sqrt(10005) Q / T`. The bits dropped from `Q`, `T` and the root change it by less than
    // 1/16 of a unit.
    let root = Int::from(10_005u64)
        .checked_shl(2 * w)?
        .isqrt()
        .ok_or(KernelError::TooLarge)?;
    let v = root
        .checked_mul(&Int::from(426_880u64))?
        .checked_mul(&q.shr_floor(cut))?
        .div_floor(&t.shr_floor(cut))
        .ok_or(KernelError::TooLarge)?;
    Ok((&v - &Int::ONE, &v + &Int::from(2u64)))
}

/// Enclosure of Euler's number `e` at precision `bits`.
pub fn e_interval(bits: i64) -> Res<BinInterval> {
    e(bits.into())
}

pub(crate) fn e(bits: i128) -> Res<BinInterval> {
    optimal(bits, e_bounds)
}

/// `lo < 2^w e < hi`.
fn e_bounds(w: u64) -> Res<(Int, Int)> {
    let v = splitting::e(w)?;
    let hi = &v + &Int::from(2u64);
    Ok((v, hi))
}

/// Enclosure of `ln 2` at precision `bits`.
pub fn ln2_interval(bits: i64) -> Res<BinInterval> {
    ln2(bits.into())
}

pub(crate) fn ln2(bits: i128) -> Res<BinInterval> {
    optimal(bits, ln2_bounds)
}

/// `lo < 2^w ln 2 < hi`.
fn ln2_bounds(w: u64) -> Res<(Int, Int)> {
    // `ln 2 = 18 atanh(1/26) - 2 atanh(1/4801) + 8 atanh(1/8749)`, because `(27/25)^9 (2400/2401)
    // (4375/4374)^4 = 2`.
    let (a, (b, c)) = both(
        w,
        || splitting::atanh_inverse(26, w),
        || {
            let b = splitting::atanh_inverse(4801, w)?;
            Ok((b, splitting::atanh_inverse(8749, w)?))
        },
    )?;
    let v = a.checked_mul(&Int::from(18u64))? - b.checked_shl(1)? + c.checked_shl(3)?;
    // Each one is short by less than 3/2.
    Ok((&v - &Int::from(3u64), &v + &Int::from(39u64)))
}

/// Optimal enclosure of `exp(x)` at precision `bits`.
pub fn exp_interval(x: &BinInterval, bits: i64) -> Res<BinInterval> {
    exp(x, bits.into())
}

/// `exp_interval` with an `i128` precision.
pub(crate) fn exp(x: &BinInterval, bits: i128) -> Res<BinInterval> {
    if bits < 0 {
        return Err(NEGATIVE_BITS);
    }
    elementary::exp(x, bits)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::series_oracle::{self as oracle, Fixed};

    fn iv(lo: i64, hi: i64, bits: i64) -> BinInterval {
        BinInterval::new(Int::from(lo), Int::from(hi), bits).unwrap()
    }

    #[test]
    fn constants_enclose_independent_series() {
        // Machin's formula for pi, sum 1/k! for e and sum 1/(k 2^k) for ln 2, each
        // summed at 64 more bits than the enclosure it checks.
        let mut sizes: Vec<i64> = (0..=160).collect();
        sizes.extend([191, 256, 383, 512, 1000, 2048, 3001]);
        for bits in sizes {
            let w = bits as u64 + 64;
            for (name, got, expected) in [
                ("pi", pi_interval(bits).unwrap(), oracle::pi(w)),
                ("e", e_interval(bits).unwrap(), oracle::e(w)),
                ("ln2", ln2_interval(bits).unwrap(), oracle::ln2(w)),
            ] {
                assert_eq!(got.bits(), bits as u64, "{name} at {bits}");
                assert!(oracle::optimal(&got, &expected), "{name} at {bits}");
            }
        }
    }

    #[test]
    fn more_bits_when_the_first_ones_do_not_decide() {
        let calls = std::cell::RefCell::new(Vec::new());
        let value = |w: u64| {
            calls.borrow_mut().push(w);
            // 5 + 7 / 2^w: an interval around it holds a whole number of units until the error is small.
            let v = Int::from(5u64).checked_shl(w)? + Int::from(7u64);
            let low = if w < 200 { 9u64 } else { 0 };
            Ok((&v - &Int::from(low), &v + &Int::ONE))
        };
        assert_eq!(optimal(3, value).unwrap(), iv(40, 41, 3));
        assert_eq!(calls.into_inner(), [35, 67, 131, 259]);
    }

    #[test]
    fn bounds_of_the_sums_of_the_constants() {
        let exact = [oracle::pi(1_100), oracle::e(1_100), oracle::ln2(1_100)];
        for w in (1..160).chain([500, 1_000]) {
            let bounds = [pi_bounds(w), e_bounds(w), ln2_bounds(w)];
            for (bounds, exact) in bounds.into_iter().zip(&exact) {
                let (lo, hi) = bounds.unwrap();
                let bounds = BinInterval::new(lo, hi, w as i64).unwrap();
                assert!(oracle::contains(&bounds, exact), "{bounds:?}");
            }
        }
    }

    #[test]
    fn exp_encloses_its_taylor_series() {
        // x = num / 2^den_bits, point and wide intervals, at several precisions.
        let points: [(i64, i64); 12] = [
            (0, 0),
            (1, 0),
            (-1, 0),
            (1, 1),
            (-3, 2),
            (5, 3),
            (11, 2),
            (-11, 2),
            (7, 0),
            (-9, 0),
            (1, 40),
            (-1, 40),
        ];
        for bits in [0i64, 1, 17, 64, 100, 257] {
            for &(num, den_bits) in &points {
                let x = iv(num, num, den_bits);
                let got = exp_interval(&x, bits).unwrap();
                let expected: Fixed = oracle::exp(num, den_bits as u64, bits as u64 + 64);
                assert!(
                    oracle::optimal(&got, &expected),
                    "exp({num}/2^{den_bits}) at {bits}"
                );
            }
            // exp is increasing: a wide interval must enclose exp of both ends.
            let wide = exp_interval(&iv(-5, 7, 2), bits).unwrap();
            assert!(oracle::contains(
                &wide,
                &oracle::exp(-5, 2, bits as u64 + 64)
            ));
            assert!(oracle::contains(
                &wide,
                &oracle::exp(7, 2, bits as u64 + 64)
            ));
        }
    }

    #[test]
    fn exp_of_large_arguments() {
        let big = exp_interval(&iv(200, 200, 0), 30).unwrap();
        assert!(oracle::contains(&big, &oracle::exp(200, 0, 94)));
        let tiny = exp_interval(&iv(-200, -200, 0), 30).unwrap();
        assert_eq!((tiny.lo(), tiny.hi()), (&Int::ZERO, &Int::ONE));
        // k beyond 64 bits is refused (Python computes it, or runs out of memory).
        let huge = BinInterval::new(
            Int::ONE.checked_shl(70).unwrap(),
            Int::ONE.checked_shl(70).unwrap(),
            0,
        )
        .unwrap();
        assert_eq!(exp_interval(&huge, 8), Err(KernelError::TooLarge));
    }

    #[test]
    fn arguments_rejected_as_in_python() {
        assert_eq!(pi_interval(-1), Err(NEGATIVE_BITS));
        assert_eq!(e_interval(-1), Err(NEGATIVE_BITS));
        assert_eq!(ln2_interval(-1), Err(NEGATIVE_BITS));
        assert_eq!(exp_interval(&iv(1, 1, 0), -1), Err(NEGATIVE_BITS));
        // Beyond the native limit the kernels refuse at once, before summing.
        assert_eq!(pi_interval(i64::MAX), Err(KernelError::TooLarge));
        assert_eq!(e_interval(i64::MAX), Err(KernelError::TooLarge));
        assert_eq!(ln2_interval(1 << 33), Err(KernelError::TooLarge));
        assert_eq!(
            exp_interval(&iv(1, 1, 0), 1 << 33),
            Err(KernelError::TooLarge)
        );
    }
}
