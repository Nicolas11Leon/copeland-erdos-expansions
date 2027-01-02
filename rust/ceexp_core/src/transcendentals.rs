//! The elementary functions of a dyadic interval, bit for bit as
//! `ceexp.compute.transcendentals`: the optimal enclosures (ADR-0017), after the checks of the
//! Python functions, in their order. `exp_interval` is in [`crate::constants`].

use crate::KernelError;
use crate::bin_interval::BinInterval;
use crate::constants::NEGATIVE_BITS;
use crate::elementary;

/// Optimal enclosure of `ln(x)` at precision `bits`, for `x > 0`.
pub fn ln_interval(x: &BinInterval, bits: i64) -> Result<BinInterval, KernelError> {
    ln(x, bits.into())
}

/// `ln_interval` with an `i128` precision.
pub(crate) fn ln(x: &BinInterval, bits: i128) -> Result<BinInterval, KernelError> {
    if bits < 0 {
        return Err(NEGATIVE_BITS);
    }
    if !x.lo().is_positive() {
        return Err(KernelError::InvalidArgument(
            "ln(x) requires strictly positive interval (lo > 0)",
        ));
    }
    elementary::ln(x, bits)
}

/// Optimal enclosure of `atan(x)` at precision `bits`.
pub fn atan_interval(x: &BinInterval, bits: i64) -> Result<BinInterval, KernelError> {
    if bits < 0 {
        return Err(NEGATIVE_BITS);
    }
    elementary::atan(x, bits.into())
}

/// Optimal enclosure at precision `bits` of the angle of `(x, y)` in `(-pi, pi]`, over all `x` and
/// `y`. On the negative real axis the angle is `pi`, from above; a box that reaches that axis from
/// both sides, or holds 0, is refused.
pub fn atan2_interval(
    y: &BinInterval,
    x: &BinInterval,
    bits: i64,
) -> Result<BinInterval, KernelError> {
    if bits < 0 {
        return Err(NEGATIVE_BITS);
    }
    elementary::atan2(y, x, bits.into())
}

/// Optimal enclosures of `(sin x, cos x)` at precision `bits`.
pub fn sin_cos_interval(
    x: &BinInterval,
    bits: i64,
) -> Result<(BinInterval, BinInterval), KernelError> {
    if bits < 0 {
        return Err(NEGATIVE_BITS);
    }
    elementary::sin_cos(x, bits.into())
}

/// Optimal enclosure of `tan(x)` at precision `bits`; a division by zero if `x` holds a pole.
pub fn tan_interval(x: &BinInterval, bits: i64) -> Result<BinInterval, KernelError> {
    if bits < 0 {
        return Err(NEGATIVE_BITS);
    }
    elementary::tan(x, bits.into())
}

/// Optimal enclosure of `x^y` at precision `bits`, for `x > 0`.
pub fn pow_real_interval(
    x: &BinInterval,
    y: &BinInterval,
    bits: i64,
) -> Result<BinInterval, KernelError> {
    if !x.lo().is_positive() {
        return Err(KernelError::InvalidArgument(
            "real power x**y requires x > 0",
        ));
    }
    if bits < 0 {
        return Err(NEGATIVE_BITS);
    }
    elementary::power(x, y, bits.into())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bigint::Int;
    use crate::bin_interval as bi;
    use crate::series_oracle::{self as oracle, Fixed, optimal};

    fn iv(lo: i64, hi: i64, bits: i64) -> BinInterval {
        BinInterval::new(Int::from(lo), Int::from(hi), bits).unwrap()
    }

    const PRECISIONS: [i64; 6] = [0, 1, 19, 64, 130, 300];

    #[test]
    fn ln_encloses_mercator_series() {
        // x = num / 2^d.
        let points: [(i64, u64); 11] = [
            (1, 0),
            (2, 0),
            (3, 0),
            (3, 2),
            (5, 2),
            (1, 3),
            (1000, 0),
            (7, 10),
            (123_456_789, 4),
            (1, 60),
            (99, 1),
        ];
        for bits in PRECISIONS {
            for &(num, d) in &points {
                let got = ln_interval(&iv(num, num, d as i64), bits).unwrap();
                let expected: Fixed = oracle::ln(num, d, bits as u64 + 64);
                assert!(optimal(&got, &expected), "ln({num}/2^{d}) at {bits}");
            }
            // ln is increasing: a wide interval encloses ln of both ends.
            let wide = ln_interval(&iv(1, 40, 3), bits).unwrap();
            assert!(oracle::contains(&wide, &oracle::ln(1, 3, bits as u64 + 64)));
            assert!(oracle::contains(
                &wide,
                &oracle::ln(40, 3, bits as u64 + 64)
            ));
        }
    }

    #[test]
    fn atan_encloses_gregory_series() {
        let points: [(i64, u64); 12] = [
            (0, 0),
            (1, 3),
            (1, 2),
            (1, 1),
            (3, 2),
            (1, 0),
            (5, 2),
            (2, 0),
            (10, 0),
            (1000, 0),
            (-7, 3),
            (-12345, 0),
        ];
        for bits in PRECISIONS {
            for &(num, d) in &points {
                let got = atan_interval(&iv(num, num, d as i64), bits).unwrap();
                let expected = oracle::atan(num, d, bits as u64 + 64);
                assert!(optimal(&got, &expected), "atan({num}/2^{d}) at {bits}");
            }
            // Wide intervals, inside (-1, 1) when they straddle zero.
            let wide = atan_interval(&iv(-3, 7, 3), bits).unwrap();
            assert!(oracle::contains(
                &wide,
                &oracle::atan(-3, 3, bits as u64 + 64)
            ));
            assert!(oracle::contains(
                &wide,
                &oracle::atan(7, 3, bits as u64 + 64)
            ));
            let far = atan_interval(&iv(2, 50, 0), bits).unwrap();
            assert!(oracle::contains(
                &far,
                &oracle::atan(2, 0, bits as u64 + 64)
            ));
            assert!(oracle::contains(
                &far,
                &oracle::atan(50, 0, bits as u64 + 64)
            ));
        }
    }

    #[test]
    fn sin_cos_enclose_their_taylor_series() {
        let points: [(i64, u64); 12] = [
            (0, 0),
            (1, 0),
            (-1, 0),
            (1, 4),
            (3, 1),
            (-5, 1),
            (3, 0),
            (7, 0),
            (-6, 0),
            (25, 2),
            (201, 5),
            (1, 50),
        ];
        for bits in PRECISIONS {
            for &(num, d) in &points {
                let (s, c) = sin_cos_interval(&iv(num, num, d as i64), bits).unwrap();
                // `sin x` is `x^3 / 6` away from `x`.
                let (es, ec) = oracle::sin_cos(num, d, bits as u64 + 64 + 3 * d);
                assert!(optimal(&s, &es), "sin({num}/2^{d}) at {bits}");
                assert!(optimal(&c, &ec), "cos({num}/2^{d}) at {bits}");
            }
        }
    }

    #[test]
    fn large_arguments_satisfy_sin2_plus_cos2() {
        // Far from the series oracle's range: sin^2 + cos^2 must contain 1.
        for (num, d) in [(1_000_000i64, 0i64), (-31_415_926, 3), (i64::MAX, 0)] {
            for bits in [10i64, 64, 200] {
                let (s, c) = sin_cos_interval(&iv(num, num, d), bits).unwrap();
                let sum = bi::iv_add(
                    &bi::iv_mul(&s, &s, bits).unwrap(),
                    &bi::iv_mul(&c, &c, bits).unwrap(),
                    bits,
                )
                .unwrap();
                let one = Int::ONE.checked_shl(bits as u64).unwrap();
                assert!(
                    sum.lo() <= &one && &one <= sum.hi(),
                    "{num}/2^{d} at {bits}"
                );
            }
        }
    }

    #[test]
    fn pow_real_matches_exact_powers() {
        // 2^(1/2) against the integer square root, 10^3 = 1000, (1/4)^(-3/2) = 8.
        for bits in [8i64, 64, 256] {
            let root2 = pow_real_interval(&iv(2, 2, 0), &iv(1, 1, 1), bits).unwrap();
            let two_scaled = Int::from(2).checked_shl(2 * bits as u64).unwrap();
            assert!(root2.lo().checked_mul(root2.lo()).unwrap() <= two_scaled);
            assert!(root2.hi().checked_mul(root2.hi()).unwrap() >= two_scaled);
            let cube = pow_real_interval(&iv(10, 10, 0), &iv(3, 3, 0), bits).unwrap();
            let thousand = Int::from(1000).checked_shl(bits as u64).unwrap();
            assert!(cube.lo() <= &thousand && &thousand <= cube.hi());
            let eight = pow_real_interval(&iv(1, 1, 2), &iv(-3, -3, 1), bits).unwrap();
            let eight_scaled = Int::from(8).checked_shl(bits as u64).unwrap();
            assert!(eight.lo() <= &eight_scaled && &eight_scaled <= eight.hi());
        }
    }

    #[test]
    fn arguments_rejected_as_in_python() {
        let one = iv(1, 1, 0);
        assert_eq!(ln_interval(&one, -1), Err(NEGATIVE_BITS));
        assert_eq!(atan_interval(&one, -1), Err(NEGATIVE_BITS));
        assert_eq!(sin_cos_interval(&one, -1), Err(NEGATIVE_BITS));
        assert_eq!(tan_interval(&one, -1), Err(NEGATIVE_BITS));
        let not_positive =
            KernelError::InvalidArgument("ln(x) requires strictly positive interval (lo > 0)");
        assert_eq!(ln_interval(&iv(0, 1, 0), 8), Err(not_positive));
        // Python checks the precision first.
        assert_eq!(ln_interval(&iv(0, 1, 0), -1), Err(NEGATIVE_BITS));
        let pow_domain = KernelError::InvalidArgument("real power x**y requires x > 0");
        assert_eq!(pow_real_interval(&iv(-1, 1, 0), &one, -5), Err(pow_domain));
        assert_eq!(pow_real_interval(&one, &one, -5), Err(NEGATIVE_BITS));
        assert_eq!(pow_real_interval(&one, &one, -40), Err(NEGATIVE_BITS));
    }

    #[test]
    fn a_wide_interval_takes_the_value_at_each_end() {
        // Around 0 and past -1 and 1, which the reductions of 4.2.0 could not narrow.
        for (lo, hi) in [(-1, 1), (-2, 2), (-2, 3)] {
            let ends = (
                atan_interval(&iv(lo, lo, 0), 16).unwrap(),
                atan_interval(&iv(hi, hi, 0), 16).unwrap(),
            );
            let hull =
                BinInterval::with_bits(ends.0.lo().clone(), ends.1.hi().clone(), 16).unwrap();
            assert_eq!(atan_interval(&iv(lo, hi, 0), 16), Ok(hull));
        }
        // [1, 2^200], whose lower end is 0.
        let top = Int::ONE.checked_shl(200).unwrap();
        let wide = BinInterval::new(Int::ONE, top.clone(), 0).unwrap();
        for bits in [32, 200] {
            let last = ln_interval(
                &BinInterval::new(top.clone(), top.clone(), 0).unwrap(),
                bits,
            );
            let hull = BinInterval::with_bits(Int::ZERO, last.unwrap().hi().clone(), bits.into());
            assert_eq!(ln_interval(&wide, bits), hull);
        }
    }

    #[test]
    fn tangents_between_their_poles() {
        // tan 1 against sin 1 / cos 1; 2 > pi / 2 and 5 > 3 pi / 2 take the sign of their quarter.
        for bits in [8i64, 64, 300] {
            let tan = tan_interval(&iv(1, 1, 0), bits).unwrap();
            let (s, c) = sin_cos_interval(&iv(1, 1, 0), bits + 8).unwrap();
            let quotient = bi::iv_div(&s, &c, bits).unwrap();
            assert!(tan.width_ulps() == Int::ONE);
            assert!(quotient.lo() <= tan.lo() && tan.hi() <= quotient.hi());
            assert!(tan_interval(&iv(2, 2, 0), bits).unwrap().hi().is_negative());
            assert!(tan_interval(&iv(4, 4, 0), bits).unwrap().lo().is_positive());
            assert!(
                tan_interval(&iv(-5, -5, 0), bits)
                    .unwrap()
                    .lo()
                    .is_positive()
            );
            // [2, 4] holds no pole and [1, 2] and [-2, 2] do.
            let across = tan_interval(&iv(2, 4, 0), bits).unwrap();
            assert!(across.lo().is_negative() && across.hi().is_positive());
            for (lo, hi) in [(1, 2), (-2, 2), (-2, -1), (4, 5), (0, 10), (-1_000, 1_000)] {
                let pole = KernelError::DivisionByZero("interval divisor contains zero");
                assert_eq!(
                    tan_interval(&iv(lo, hi, 0), bits),
                    Err(pole),
                    "[{lo}, {hi}]"
                );
            }
        }
    }
}
