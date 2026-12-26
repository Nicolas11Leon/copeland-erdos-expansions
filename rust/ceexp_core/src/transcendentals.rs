//! Transcendental functions over dyadic intervals, bit for bit as
//! `ceexp.compute.transcendentals`.
//!
//! - `ln(x)`: binary range reduction, square roots while needed, then
//!   `2 artanh((m - 1)/(m + 1))` with a geometric bound on the remainder;
//! - `atan(x)`: half-angle reductions `u -> u / (1 + sqrt(1 + u^2))`, then the
//!   alternating Taylor series;
//! - `(sin x, cos x)`: reduction `x = q (pi/2) + r`, halvings while `|r| > 1`, the
//!   Taylor series with a factorial bound on the remainder, then double angles;
//! - `x^y = exp(y ln x)`.
//!
//! Each function follows its Python twin step by step, so both return the same
//! enclosure, and rejects the same arguments with the same kind of error.
//!
//! Two reductions repeat until the argument is small enough. On some wide intervals
//! they cannot progress: `ln` when the reduced argument's lower end rounds to 0 (its
//! square roots stay 0), `atan` when `1 + u^2` reaches down to 0 (the quotient keeps
//! `u`). There, and after [`MAX_REDUCTION_STEPS`] steps, both functions take the value
//! at each end of the interval, a point on which the reductions always end, since
//! both increase: the same enclosure as Python's `_hull_of_ends` (4.2.1, #504).

use crate::KernelError;
use crate::bigint::Int;
use crate::bin_interval::{self as bi, BinInterval};
use crate::constants::{self, NEGATIVE_BITS};

/// Steps after which a range reduction is refused. Point intervals of any size need
/// fewer than 40: each `atan` step brings `|u|` below 1, and each square root halves
/// `ln m`.
pub const MAX_REDUCTION_STEPS: u32 = 1024;

const NO_CONVERGENCE: KernelError =
    KernelError::InvalidArgument("range reduction does not converge");

/// `[f(x.lo).lo, f(x.hi).hi]` for an increasing `f`, the ends taken as points: the
/// enclosure of a wide interval on which a reduction cannot end, as Python's
/// `_hull_of_ends`. A point never gets here; it is refused rather than looped on.
fn hull_of_ends(
    f: fn(&BinInterval, i128) -> Result<BinInterval, KernelError>,
    x: &BinInterval,
    bits: i128,
) -> Result<BinInterval, KernelError> {
    if x.lo() == x.hi() {
        return Err(NO_CONVERGENCE);
    }
    let xb = x.own_bits();
    let low = f(
        &BinInterval::with_bits(x.lo().clone(), x.lo().clone(), xb)?,
        bits,
    )?;
    let high = f(
        &BinInterval::with_bits(x.hi().clone(), x.hi().clone(), xb)?,
        bits,
    )?;
    BinInterval::with_bits(low.lo().clone(), high.hi().clone(), bits)
}

fn int(v: u64) -> Int {
    Int::from(v)
}

/// Enclosure of `ln(x)` at precision `bits`, for `x > 0`.
pub fn ln_interval(x: &BinInterval, bits: i64) -> Result<BinInterval, KernelError> {
    ln(x, bits.into())
}

/// `ln_interval` with an `i128` precision, checked as in Python.
pub(crate) fn ln(x: &BinInterval, bits: i128) -> Result<BinInterval, KernelError> {
    if bits < 0 {
        return Err(NEGATIVE_BITS);
    }
    if !x.lo().is_positive() {
        return Err(KernelError::InvalidArgument(
            "ln(x) requires strictly positive interval (lo > 0)",
        ));
    }
    let work_bits = bits + 32;
    constants::within_limit(work_bits)?;
    // k such that m = x 2^-k lies in [0.75, 1.5], from the midpoint's bit length.
    let xb = x.own_bits();
    let mid = (x.lo() + x.hi()).shr_floor(1);
    let mut k = i128::from(mid.bit_length()) - 1 - xb;
    // One more when mid / 2^(xb + k) > 3/2, as in Python (`k + x.bits - 1 >= 0`).
    if k + xb >= 1 {
        if mid > bi::shl(&int(3), k + xb - 1)? {
            k += 1;
        }
    } else if bi::shl(&mid, 1 - k - xb)? > int(3) {
        k += 1;
    }
    // m = x 2^-k only changes the scale.
    let mut m = if xb + k >= 0 {
        let scaled = BinInterval::with_bits(x.lo().clone(), x.hi().clone(), xb + k)?;
        bi::rescale(&scaled, work_bits)?
    } else {
        let sh = -(xb + k);
        let scaled = BinInterval::with_bits(bi::shl(x.lo(), sh)?, bi::shl(x.hi(), sh)?, 0)?;
        bi::rescale(&scaled, work_bits)?
    };
    if m.lo().is_zero() {
        // The square roots below would keep m.lo at 0 for ever: take the ends.
        return hull_of_ends(ln, x, bits);
    }
    // Square roots while |u| > 1/2, with u = (m - 1) / (m + 1).
    let one = bi::from_int(&Int::ONE, work_bits)?;
    let reduce = |m: &BinInterval| -> Result<BinInterval, KernelError> {
        bi::div(
            &bi::sub(m, &one, work_bits)?,
            &bi::add(m, &one, work_bits)?,
            work_bits,
        )
    };
    let half = bi::shl(&Int::ONE, work_bits - 1)?;
    let mut u = reduce(&m)?;
    let mut sqrt_steps: i128 = 0;
    while u.max_abs() > half {
        if sqrt_steps == i128::from(MAX_REDUCTION_STEPS) {
            return hull_of_ends(ln, x, bits);
        }
        m = bi::sqrt(&m, work_bits)?;
        u = reduce(&m)?;
        sqrt_steps += 1;
    }
    // ln(m) = 2 u sum_{j < N} u^(2j) / (2j + 1) + R_N; N makes the tail < 2^(8 - work_bits).
    let u2 = bi::mul(&u, &u, work_bits)?;
    let u2_max = u2.max_abs();
    let scale = bi::shl(&Int::ONE, work_bits)?;
    let mut pow_num = u.max_abs();
    let mut n_terms: u64 = 1;
    let target_err = int(1 << 8);
    while pow_num > target_err {
        // (pow_num * u2_max + scale - 1) // scale.
        pow_num = bi::shr_ceil(&pow_num.checked_mul(&u2_max)?, work_bits)?;
        n_terms += 1;
    }
    // Horner: S = sum_{j < n_terms} u2^j / (2j + 1).
    let (f, c) = bi::div_floor_ceil(&scale, &int(2 * n_terms - 1))?;
    let mut acc = BinInterval::with_bits(f, c, work_bits)?;
    for j in (0..n_terms - 1).rev() {
        let prod = bi::mul(&u2, &acc, work_bits)?;
        let (f, c) = bi::div_floor_ceil(&scale, &int(2 * j + 1))?;
        acc = BinInterval::with_bits(prod.lo() + &f, prod.hi() + &c, work_bits)?;
    }
    let two = bi::from_int(&int(2), work_bits)?;
    let ln_m = bi::mul(&two, &bi::mul(&u, &acc, work_bits)?, work_bits)?;
    // |R| <= 2 |u|^(2N+1) / ((2N + 1)(1 - u^2)), with 1 - u^2 >= (scale - u2_max) / scale.
    let denom_gap = core::cmp::max(Int::ONE, &scale - &u2_max);
    let tail_ulps = bi::div_ceil(
        &int(2).checked_mul(&pow_num)?.checked_mul(&scale)?,
        &int(2 * n_terms + 1).checked_mul(&denom_gap)?,
    )? + Int::ONE;
    let mut ln_m =
        BinInterval::with_bits(ln_m.lo() - &tail_ulps, ln_m.hi() + &tail_ulps, work_bits)?;
    if sqrt_steps > 0 {
        ln_m = BinInterval::with_bits(
            bi::shl(ln_m.lo(), sqrt_steps)?,
            bi::shl(ln_m.hi(), sqrt_steps)?,
            work_bits,
        )?;
    }
    if k != 0 {
        let ln2 = constants::ln2(work_bits)?;
        let k = Int::from(i64::try_from(k).map_err(|_| KernelError::TooLarge)?);
        let k_ln2 = bi::mul(&bi::from_int(&k, work_bits)?, &ln2, work_bits)?;
        ln_m = bi::add(&ln_m, &k_ln2, work_bits)?;
    }
    bi::rescale(&ln_m, bits)
}

/// `atan(u)` for `|u| <= 1/4` by the alternating Taylor series, as `_atan_small`.
fn atan_small(u: &BinInterval, bits: i128) -> Result<BinInterval, KernelError> {
    let work_bits = bits + 20;
    let u_w = bi::rescale(u, work_bits)?;
    let u2 = bi::mul(&u_w, &u_w, work_bits)?;
    let u2_max = u2.max_abs();
    let scale = bi::shl(&Int::ONE, work_bits)?;
    let mut pow_num = u_w.max_abs();
    let mut n_terms: u64 = 1;
    let target_err = int(1 << 6);
    while pow_num > target_err {
        pow_num = bi::shr_ceil(&pow_num.checked_mul(&u2_max)?, work_bits)?;
        n_terms += 1;
    }
    // Horner: sum_{j < n_terms} (-1)^j u2^j / (2j + 1).
    let (f, c) = bi::div_floor_ceil(&scale, &int(2 * n_terms - 1))?;
    let mut acc = if (n_terms - 1) & 1 == 1 {
        BinInterval::with_bits(-c, -f, work_bits)?
    } else {
        BinInterval::with_bits(f, c, work_bits)?
    };
    for j in (0..n_terms - 1).rev() {
        let prod = bi::mul(&u2, &acc, work_bits)?;
        let (f, c) = bi::div_floor_ceil(&scale, &int(2 * j + 1))?;
        acc = if j & 1 == 1 {
            BinInterval::with_bits(prod.lo() - &c, prod.hi() - &f, work_bits)?
        } else {
            BinInterval::with_bits(prod.lo() + &f, prod.hi() + &c, work_bits)?
        };
    }
    let res = bi::mul(&u_w, &acc, work_bits)?;
    // Alternating series: |R_N| <= |u|^(2N+1) / (2N + 1).
    let tail_ulps = bi::div_ceil(&pow_num, &int(2 * n_terms + 1))? + Int::ONE;
    let encl = BinInterval::with_bits(res.lo() - &tail_ulps, res.hi() + &tail_ulps, work_bits)?;
    bi::rescale(&encl, bits)
}

/// Enclosure of `atan(x)` at precision `bits`.
pub fn atan_interval(x: &BinInterval, bits: i64) -> Result<BinInterval, KernelError> {
    if bits < 0 {
        return Err(NEGATIVE_BITS);
    }
    atan(x, i128::from(bits))
}

/// `atan_interval` with an `i128` precision.
fn atan(x: &BinInterval, bits: i128) -> Result<BinInterval, KernelError> {
    let work_bits = bits + 28;
    constants::within_limit(work_bits)?;
    let mut u = bi::rescale(x, work_bits)?;
    let one = bi::from_int(&Int::ONE, work_bits)?;
    // atan(u) = 2 atan(u / (1 + sqrt(1 + u^2))), while |u| > 1/4.
    let quarter = bi::shl(&Int::ONE, work_bits - 2)?;
    let mut bisections: i128 = 0;
    while u.max_abs() > quarter {
        if bisections == i128::from(MAX_REDUCTION_STEPS) {
            return hull_of_ends(atan, x, bits);
        }
        let u2 = bi::mul(&u, &u, work_bits)?;
        let square = bi::add(&one, &u2, work_bits)?;
        if !square.lo().is_positive() {
            // u * u of an interval across zero reaches -|u.lo u.hi|: when 1 + u^2 reaches 0
            // the denominator's lower end is 1 and u never shrinks. Take the ends.
            return hull_of_ends(atan, x, bits);
        }
        let root = bi::sqrt(&square, work_bits)?;
        let denom = bi::add(&one, &root, work_bits)?;
        u = bi::div(&u, &denom, work_bits)?;
        bisections += 1;
    }
    let mut res = atan_small(&u, work_bits)?;
    if bisections > 0 {
        res = BinInterval::with_bits(
            bi::shl(res.lo(), bisections)?,
            bi::shl(res.hi(), bisections)?,
            work_bits,
        )?;
    }
    bi::rescale(&res, bits)
}

/// `(sin r, cos r)` for `|r| <= 1` by their Taylor series, as `_sin_cos_small`.
fn sin_cos_small(r: &BinInterval, bits: i128) -> Result<(BinInterval, BinInterval), KernelError> {
    let work_bits = bits + 24;
    let r_w = bi::rescale(r, work_bits)?;
    let r2 = bi::mul(&r_w, &r_w, work_bits)?;
    // For |r| <= 1, |R_N| <= 1 / (2N)!; N is the least >= 4 with (2N)! > 2^(work_bits + 4).
    let target = bi::shl(&Int::ONE, work_bits + 4)?;
    let mut n: u64 = 4;
    let mut fact = int(40_320);
    while fact <= target {
        n += 1;
        fact = fact.checked_mul(&int((2 * n - 1) * (2 * n)))?;
    }
    // fact = (2n)!. Python tabulates k! for k <= 2n + 1; the Horner loop needs them
    // from the top down, so each one comes from the next by an exact division.
    let fact_2n1 = fact.checked_mul(&int(2 * n + 1))?;
    let fact_2n = fact;
    let exact = |f: &Int, d: u64| bi::div_exact(f, &int(d));
    let f_sin_last = exact(&fact_2n, 2 * n)?;
    let mut f_even = exact(&f_sin_last, 2 * n - 1)?;
    let scale = bi::shl(&Int::ONE, work_bits)?;
    let (sf, sc) = bi::div_floor_ceil(&scale, &f_sin_last)?;
    let (cf, cc) = bi::div_floor_ceil(&scale, &f_even)?;
    let (mut sin_acc, mut cos_acc) = if (n - 1) & 1 == 1 {
        (
            BinInterval::with_bits(-sc, -sf, work_bits)?,
            BinInterval::with_bits(-cc, -cf, work_bits)?,
        )
    } else {
        (
            BinInterval::with_bits(sf, sc, work_bits)?,
            BinInterval::with_bits(cf, cc, work_bits)?,
        )
    };
    for j in (0..n - 1).rev() {
        // f_even = (2j + 2)!.
        let fs = exact(&f_even, 2 * j + 2)?;
        let fc = exact(&fs, 2 * j + 1)?;
        let (fsf, fsc) = bi::div_floor_ceil(&scale, &fs)?;
        let (fcf, fcc) = bi::div_floor_ceil(&scale, &fc)?;
        let ps = bi::mul(&r2, &sin_acc, work_bits)?;
        let pc = bi::mul(&r2, &cos_acc, work_bits)?;
        if j & 1 == 1 {
            sin_acc = BinInterval::with_bits(ps.lo() - &fsc, ps.hi() - &fsf, work_bits)?;
            cos_acc = BinInterval::with_bits(pc.lo() - &fcc, pc.hi() - &fcf, work_bits)?;
        } else {
            sin_acc = BinInterval::with_bits(ps.lo() + &fsf, ps.hi() + &fsc, work_bits)?;
            cos_acc = BinInterval::with_bits(pc.lo() + &fcf, pc.hi() + &fcc, work_bits)?;
        }
        f_even = fc;
    }
    let sin_iv = bi::mul(&r_w, &sin_acc, work_bits)?;
    // Tails: |R_sin| <= 1 / (2n + 1)!, |R_cos| <= 1 / (2n)!.
    let err_sin = bi::div_ceil(&scale, &fact_2n1)? + Int::ONE;
    let err_cos = bi::div_ceil(&scale, &fact_2n)? + Int::ONE;
    // Clamp to [-1, 1].
    let lo_clamp = -&scale;
    let clamp = |lo: Int, hi: Int| {
        BinInterval::with_bits(
            core::cmp::max(lo_clamp.clone(), lo),
            core::cmp::min(scale.clone(), hi),
            work_bits,
        )
    };
    let sin_out = clamp(sin_iv.lo() - &err_sin, sin_iv.hi() + &err_sin)?;
    let cos_out = clamp(cos_acc.lo() - &err_cos, cos_acc.hi() + &err_cos)?;
    Ok((bi::rescale(&sin_out, bits)?, bi::rescale(&cos_out, bits)?))
}

/// Enclosures of `(sin x, cos x)` at precision `bits`.
pub fn sin_cos_interval(
    x: &BinInterval,
    bits: i64,
) -> Result<(BinInterval, BinInterval), KernelError> {
    if bits < 0 {
        return Err(NEGATIVE_BITS);
    }
    let bits = i128::from(bits);
    // Extra bits for large |x|, against precision loss in the reduction.
    let mag_bits = i128::from(x.max_abs().bit_length()) - x.own_bits();
    let work_bits = bits + core::cmp::max(0, mag_bits) + 40;
    let pi_iv = constants::pi(work_bits)?;
    // pi / 2 is an exact change of scale.
    let half_pi =
        BinInterval::with_bits(pi_iv.lo().clone(), pi_iv.hi().clone(), pi_iv.own_bits() + 1)?;
    let half_pi_w = bi::rescale(&half_pi, work_bits)?;
    // q = nearest integer to midpoint(x) / (pi / 2).
    let mid_num = x.lo() + x.hi();
    let mid_bits = x.own_bits() + 1;
    let hp_mid = (half_pi_w.lo() + half_pi_w.hi()).shr_floor(1);
    let shift = work_bits - mid_bits;
    let q = if shift >= 0 {
        let scaled_mid = bi::shl(&mid_num, shift)?;
        bi::div_floor(&(scaled_mid + hp_mid.shr_floor(1)), &hp_mid)?
    } else {
        let den = bi::shl(&hp_mid, -shift)?;
        bi::div_floor(&(&mid_num + &den.shr_floor(1)), &den)?
    };
    let q_half_pi = bi::mul(&bi::from_int(&q, work_bits)?, &half_pi_w, work_bits)?;
    let mut r = bi::sub(x, &q_half_pi, work_bits)?;
    // Halve while |r| > 1, and undo it with double angles.
    let one_w = bi::shl(&Int::ONE, work_bits)?;
    let mut halvings: u64 = 0;
    while r.max_abs() > one_w {
        r = BinInterval::with_bits(r.lo().shr_floor(1), r.hi().shr_ceil(1), work_bits)?;
        halvings += 1;
    }
    let (mut s_iv, mut c_iv) = sin_cos_small(&r, work_bits)?;
    let two = bi::from_int(&int(2), work_bits)?;
    for _ in 0..halvings {
        // sin 2t = 2 sin t cos t, cos 2t = cos^2 t - sin^2 t.
        let s_new = bi::mul(&two, &bi::mul(&s_iv, &c_iv, work_bits)?, work_bits)?;
        let c_new = bi::sub(
            &bi::mul(&c_iv, &c_iv, work_bits)?,
            &bi::mul(&s_iv, &s_iv, work_bits)?,
            work_bits,
        )?;
        s_iv = s_new;
        c_iv = c_new;
    }
    // Python's q & 3 is q mod 4, in 0..=3.
    let (_, quadrant) = q
        .divmod_floor(&int(4))
        .ok_or(KernelError::DivisionByZero("division by zero"))?;
    let (res_s, res_c) = if quadrant.is_zero() {
        (s_iv, c_iv)
    } else if quadrant == Int::ONE {
        (c_iv, bi::iv_neg(&s_iv))
    } else if quadrant == int(2) {
        (bi::iv_neg(&s_iv), bi::iv_neg(&c_iv))
    } else {
        (bi::iv_neg(&c_iv), s_iv)
    };
    Ok((bi::rescale(&res_s, bits)?, bi::rescale(&res_c, bits)?))
}

/// Enclosure of `x^y = exp(y ln x)` at precision `bits`, for `x > 0`.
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
    let bits = i128::from(bits);
    let work_bits = bits + 32;
    let ln_x = ln(x, work_bits)?;
    let prod = bi::mul(y, &ln_x, work_bits)?;
    constants::exp(&prod, bits)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::series_oracle::{self as oracle, Fixed};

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
                assert!(
                    oracle::contains(&got, &expected),
                    "ln({num}/2^{d}) at {bits}"
                );
                if bits > 0 {
                    assert!(got.width_ulps() <= int(3), "ln({num}/2^{d}) at {bits}");
                }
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
                assert!(
                    oracle::contains(&got, &expected),
                    "atan({num}/2^{d}) at {bits}"
                );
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
                let (es, ec) = oracle::sin_cos(num, d, bits as u64 + 64);
                assert!(oracle::contains(&s, &es), "sin({num}/2^{d}) at {bits}");
                assert!(oracle::contains(&c, &ec), "cos({num}/2^{d}) at {bits}");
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
        let not_positive =
            KernelError::InvalidArgument("ln(x) requires strictly positive interval (lo > 0)");
        assert_eq!(ln_interval(&iv(0, 1, 0), 8), Err(not_positive));
        // Python checks the precision first.
        assert_eq!(ln_interval(&iv(0, 1, 0), -1), Err(NEGATIVE_BITS));
        let pow_domain = KernelError::InvalidArgument("real power x**y requires x > 0");
        assert_eq!(pow_real_interval(&iv(-1, 1, 0), &one, -5), Err(pow_domain));
        assert_eq!(pow_real_interval(&one, &one, -5), Err(NEGATIVE_BITS));
        assert_eq!(pow_real_interval(&one, &one, -40), Err(NEGATIVE_BITS));
        // A wide interval straddling 0 past -1, where 1 + u^2 has a negative lower end, is
        // no longer refused: see reductions_that_cannot_progress_take_the_value_at_each_end.
    }

    #[test]
    fn reductions_that_cannot_progress_take_the_value_at_each_end() {
        // [-1, 1]: 1 + u^2 reaches down to 0 and u stays [-1, 1]; atan increases.
        let (lo, hi) = (
            atan_interval(&iv(-1, -1, 0), 16).unwrap(),
            atan_interval(&iv(1, 1, 0), 16).unwrap(),
        );
        let hull = BinInterval::with_bits(lo.lo().clone(), hi.hi().clone(), 16).unwrap();
        assert_eq!(atan_interval(&iv(-1, 1, 0), 16), Ok(hull));
        // [-2, 2] and [-2, 3]: past -1, 1 + u^2 has a negative lower end, which sqrt refuses.
        for (lo, hi) in [(-2, 2), (-2, 3)] {
            let ends = (
                atan_interval(&iv(lo, lo, 0), 16).unwrap(),
                atan_interval(&iv(hi, hi, 0), 16).unwrap(),
            );
            let hull =
                BinInterval::with_bits(ends.0.lo().clone(), ends.1.hi().clone(), 16).unwrap();
            assert_eq!(atan_interval(&iv(lo, hi, 0), 16), Ok(hull));
        }
        // [1, 2^200] at 32 bits: m.lo rounds to 0 and its square roots stay 0.
        let wide = BinInterval::new(Int::ONE, Int::ONE.checked_shl(200).unwrap(), 0).unwrap();
        let ends = (
            ln_interval(&iv(1, 1, 0), 32).unwrap(),
            ln_interval(
                &BinInterval::new(wide.hi().clone(), wide.hi().clone(), 0).unwrap(),
                32,
            )
            .unwrap(),
        );
        let hull = BinInterval::with_bits(ends.0.lo().clone(), ends.1.hi().clone(), 32).unwrap();
        assert_eq!(ln_interval(&wide, 32), Ok(hull));
        // At 200 bits the same interval keeps its lower end and converges.
        let ok = ln_interval(&wide, 200).unwrap();
        assert!(oracle::contains(&ok, &oracle::ln(1, 0, 264)));
    }
}
