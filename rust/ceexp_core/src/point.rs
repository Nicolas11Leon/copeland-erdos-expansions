//! Elementary functions of a dyadic point with an error bound, for the midpoints of [`Ball`]
//! (#442).
//!
//! Up to 4.1.0, `Ball::exp`, `Ball::ln`, `Ball::atan` and `Ball::sin_cos` evaluated their
//! midpoint with the `BinInterval` functions of `constants` and `transcendentals`, which carry
//! two endpoints through every product and quotient. Each function here takes the range
//! reduction, the number of terms and the squarings of its twin, on one point: each product and
//! each quotient is one integer operation rounded toward minus infinity, and the error of the
//! point is bounded, in units of its last place, at every step. The result encloses the exact
//! value, as a [`Ball`].
//!
//! The series are summed by rectangular splitting (Paterson and Stockmeyer): with the powers
//! `x^0, ..., x^m` of the reduced argument at hand, a block of `m` terms takes one product of two
//! points, so that about `n / m` such products replace the `n` of Horner's scheme. The table of
//! powers is the memory that this costs, so `m` is about `sqrt(n)` but at most `MAX_BLOCK`: the
//! peak of the bytes in use then stays at or below that of the twin, which a test checks.

use crate::KernelError;
use crate::ball::{Ball, Mag};
use crate::bigint::Int;
use crate::bin_interval as bi;
use crate::constants;

/// The point `v 2^-scale`, whose exact value lies within `err 2^-scale` of it.
#[derive(Clone, Debug)]
pub(crate) struct Point {
    pub(crate) v: Int,
    pub(crate) scale: i128,
    pub(crate) err: Int,
}

impl Point {
    /// The ball `[(v - err) 2^-scale, (v + err) 2^-scale]`.
    pub(crate) fn into_ball(self) -> Result<Ball, KernelError> {
        let exp = i64::try_from(-self.scale).map_err(|_| KernelError::TooLarge)?;
        let rad = if self.err.is_zero() {
            Mag::ZERO
        } else {
            Mag::from_int_abs_ceil(&self.err, exp)?
        };
        Ok(Ball {
            mid: self.v,
            exp,
            rad,
        })
    }
}

fn int(v: u64) -> Int {
    Int::from(v)
}

/// `mid 2^exp` at the scale `2^-scale`, rounded down, with the error of that rounding (0 or 1).
fn at_scale(mid: &Int, exp: i64, scale: i128) -> Result<(Int, Int), KernelError> {
    let shift = i128::from(exp) + scale;
    if shift >= 0 {
        Ok((bi::shl(mid, shift)?, Int::ZERO))
    } else {
        // Exact when the shift drops only zeros: 1/4 then stays 1/4, which the bisections of
        // `atan` must see as their twin does.
        let v = bi::shr_floor(mid, -shift)?;
        let exact = bi::shl(&v, -shift)? == *mid;
        Ok((v, if exact { Int::ZERO } else { Int::ONE }))
    }
}

/// `x 2^-s` rounded down, for `s >= 0`.
fn shr(x: &Int, s: i128) -> Result<Int, KernelError> {
    bi::shr_floor(x, s)
}

/// The error of `v^2 / 2^scale`, rounded down, when `v` is within `err` of its exact value:
/// `|(v + e)^2 - v^2| <= 2 |v| e + e^2`, plus one for the rounding.
fn square_error(v: &Int, err: &Int, scale: i128) -> Result<Int, KernelError> {
    let two_v_e = v.abs().checked_mul(err)?.checked_mul(&int(2))?;
    let e2 = err.checked_mul(err)?;
    Ok(bi::shr_ceil(&(two_v_e + e2), scale)? + Int::ONE)
}

/// The powers `x^0, ..., x^m` of a point `x` at the scale `2^-w` with `|x| <= 1`, rounded down,
/// with their errors: `x^0 = 1` and `x^1 = x` are exact, and each product adds at most one
/// unit to the error of the power before it, scaled by `|x| <= 1`.
fn powers(x: &Int, m: usize, w: i128) -> Result<(Vec<Int>, Vec<Int>), KernelError> {
    let mut values = Vec::with_capacity(m + 1);
    let mut errors = Vec::with_capacity(m + 1);
    values.push(bi::shl(&Int::ONE, w)?);
    errors.push(Int::ZERO);
    if m >= 1 {
        values.push(x.clone());
        errors.push(Int::ZERO);
    }
    for j in 2..=m {
        let next = shr(&values[j - 1].checked_mul(x)?, w)?;
        let err = bi::shr_ceil(&errors[j - 1].checked_mul(&x.abs())?, w)? + Int::ONE;
        values.push(next);
        errors.push(err);
    }
    Ok((values, errors))
}

/// `sum_{k <= n} x^k / (d(1) d(2) ... d(k))` for a point `x` at the scale `2^-w` with
/// `|x| <= 1` and integers `d(k) >= 1`, given the powers `x^0, ..., x^m` and their errors: the
/// Taylor series of `exp` (`d(k) = k`), `cos` (`(2k - 1) 2k`, in `-x^2`) and `sin / x`
/// (`2k (2k + 1)`, in `-x^2`). Horner's scheme computes it as `H_1` with `H_{n + 1} = 1` and
/// `H_k = 1 + x H_{k + 1} / d(k)`; rectangular splitting (Paterson and Stockmeyer) makes `m`
/// steps `b, b - 1, ..., a` one, `H_a = (sum_{j < L} x^j D_L / D_j + x^L H_{b + 1}) / D_L`,
/// `L = b - a + 1`, `D_j = d(a) d(a + 1) ... d(a + j - 1)`: one product of two points, and
/// products and one quotient by integers of a few limbs. About `n / m` products of points
/// replace the `n` of Horner's scheme. Returns the sum and the bound on its error.
fn taylor_rect(
    xp: &[Int],
    xe: &[Int],
    n: u64,
    w: i128,
    d: impl Fn(u64) -> u64,
) -> Result<(Int, Int), KernelError> {
    let m = xp.len() - 1;
    let mut acc = bi::shl(&Int::ONE, w)?;
    let mut err = Int::ZERO;
    let mut b = n;
    while b >= 1 {
        let len = (b as usize).min(m);
        let a = b - len as u64 + 1;
        let mut num = Int::ZERO;
        let mut num_err = Int::ZERO;
        let mut cofactor = Int::ONE;
        for j in (0..len).rev() {
            // cofactor = D_len / D_j = d(a + j) d(a + j + 1) ... d(a + len - 1).
            cofactor = cofactor.checked_mul(&int(d(a + j as u64)))?;
            num = num + xp[j].checked_mul(&cofactor)?;
            num_err = num_err + xe[j].checked_mul(&cofactor)?;
        }
        // x^L H_{b + 1}, rounded down, with the errors of both factors.
        let prod = shr(&xp[len].checked_mul(&acc)?, w)?;
        let prod_err = bi::shr_ceil(
            &(xp[len].abs().checked_mul(&err)? + (acc.abs() + &err).checked_mul(&xe[len])?),
            w,
        )? + Int::ONE;
        num = num + prod;
        num_err = num_err + prod_err;
        // The last cofactor is D_len / D_0 = D_len.
        acc = bi::div_floor(&num, &cofactor)?;
        err = bi::div_ceil(&num_err, &cofactor)? + Int::ONE;
        b = a - 1;
    }
    Ok((acc, err))
}

/// The most powers of the argument that rectangular splitting keeps at once, each of the working
/// precision: with more, the peak of the bytes in use would pass that of the `BinInterval` twin,
/// which keeps two endpoints through Horner's scheme (`tests/ball_elementary_memory.rs`). The
/// table of `sqrt(n)` powers would also grow without bound with the precision.
const MAX_BLOCK: u64 = 8;

/// The table of `atan` of an argument of 1/4 or less, which takes no bisection: its twin then
/// takes no square root either, and keeps little more than its two endpoints.
const MAX_BLOCK_UNBISECTED: u64 = 2;

/// The block size of rectangular splitting for `n` terms: about `sqrt(n)`, at most `cap`.
fn block_size(n: u64, cap: u64) -> usize {
    usize::try_from(n.isqrt().clamp(1, cap)).unwrap_or(usize::MAX)
}

/// `exp(mid 2^exp)` at `prec` bits, as `constants::exp` evaluates the point interval of the
/// midpoint: `x = k ln 2 + r`, `r / 2^t` with `|r / 2^t| <= 2^-s`, the Taylor series by
/// Horner's scheme, `t` squarings and the factor `2^k`. `None` when the reduction would leave
/// `r` uncertain by more than 1/4, for an argument too large for `prec`: `Ball::exp` then
/// takes its `BinInterval` twin.
pub(crate) fn exp_mid(mid: &Int, exp: i64, prec: u64) -> Result<Option<Point>, KernelError> {
    let work = i128::from(prec) + 32;
    // ln 2 at `work` bits, as a point and its error.
    let ln2 = constants::ln2(work)?;
    let l = (ln2.lo() + ln2.hi()).shr_floor(1);
    let err_l = ln2.hi() - &l;
    let (x, err_x) = at_scale(mid, exp, work)?;
    // k = floor(x / ln 2) and r = x - k ln 2 at the scale 2^-work, uncertain by err_r.
    let k = bi::div_floor(&x, &l)?;
    let k_shift = i128::from(k.to_i64().ok_or(KernelError::TooLarge)?);
    let r = &x - k.checked_mul(&l)?;
    let err_r = err_x + k.abs().checked_mul(&err_l)?;
    if err_r > bi::shl(&Int::ONE, work - 2)? {
        return Ok(None);
    }
    // r / 2^t, exactly: t halvings (in scale) while |r / 2^t| > 1, then s more.
    let work_len = i128::from(128 - work.leading_zeros());
    let s = (work_len - 6).clamp(0, 10);
    let mut t: i128 = 0;
    while r.abs() > bi::shl(&Int::ONE, work + t)? {
        t += 1;
    }
    t += s;
    let inner = work + t + 12;
    let w = inner + 20;
    let r_w = bi::shl(&r, w - work - t)?;
    // n terms, as exp_small: the least n >= 4 with (n + 1)! 2^(s (n + 1)) > 2^(w + 2).
    let target = bi::shl(&Int::ONE, w + 2)?;
    let mut n: u64 = 4;
    let mut fact = int(24);
    while bi::shl(&fact, s * (i128::from(n) + 1))? <= target {
        n += 1;
        fact = fact.checked_mul(&int(n))?;
    }
    let (xp, xe) = powers(&r_w, block_size(n, MAX_BLOCK), w)?;
    let (acc, horner_err) = taylor_rect(&xp, &xe, n, w, |k| k)?;
    // Tail: |R_n| <= 2 / ((n + 1)! 2^(s (n + 1))).
    let tail_den = bi::shl(&int(n + 1).checked_mul(&fact)?, s * (i128::from(n) + 1))?;
    let tail = bi::div_ceil(&bi::shl(&int(2), w)?, &tail_den)?;
    let err = horner_err + tail;
    // To the scale 2^-inner, as exp_small, then t squarings.
    let mut v = shr(&acc, 20)?;
    let mut err = bi::shr_ceil(&err, 20)? + Int::ONE;
    for _ in 0..t {
        let next_err = square_error(&v, &err, inner)?;
        v = shr(&v.checked_mul(&v)?, inner)?;
        err = next_err;
    }
    // The uncertainty of r: exp(r + d) = exp(r) e^d, with |e^d - 1| <= 2 |d| for |d| <= 1/4.
    let reduction = bi::shr_ceil(
        &(v.abs() + &err).checked_mul(&err_r)?.checked_mul(&int(2))?,
        work,
    )?;
    let err = err + reduction + Int::ONE;
    Ok(Some(Point {
        v,
        scale: inner - k_shift,
        err,
    }))
}

/// Whether the magnitude `a` is at most `b`: a normalized `Mag` lies in `[2^(exp - 1), 2^exp)`,
/// so magnitudes compare as `(exp, mant)`, after zero.
fn mag_le(a: Mag, b: Mag) -> bool {
    if a.is_zero() {
        return true;
    }
    if b.is_zero() {
        return false;
    }
    (a.exp, a.mant) <= (b.exp, b.mant)
}

/// `a 2^scale`, rounded up: the magnitude in units of `2^-scale`.
fn mag_ulps_ceil(a: Mag, scale: i128) -> Result<Int, KernelError> {
    if a.is_zero() {
        return Ok(Int::ZERO);
    }
    let shift = i128::from(a.exp) - 30 + scale;
    let mant = Int::from(u64::from(a.mant));
    if shift >= 0 {
        bi::shl(&mant, shift)
    } else {
        bi::shr_ceil(&mant, -shift)
    }
}

/// `sum_{j < n} (sign y)^j / (2j + 1)` for a point `y` at the scale `2^-w` with `0 <= y <= 1`,
/// where `sign` is 1 (`atanh`) or -1 (`atan`), by rectangular splitting: with `y^0, ..., y^m` at
/// hand, a block of `m` terms is `sum_{j < m} (sign y)^j / (2(i m + j) + 1)`, quotients by small
/// integers, and the blocks are summed by Horner's scheme in `(sign y)^m`, one product of two
/// points per block. Returns the sum and the bound on its error.
fn odd_reciprocal_series(
    y: &Int,
    n: u64,
    w: i128,
    alternating: bool,
    cap: u64,
) -> Result<(Int, Int), KernelError> {
    let m = block_size(n, cap) as u64;
    let (yp, ye) = powers(y, m as usize, w)?;
    let signed = |j: u64, v: Int| if alternating && j % 2 == 1 { -v } else { v };
    let blocks = n.div_ceil(m);
    let mut acc = Int::ZERO;
    let mut err = Int::ZERO;
    for i in (0..blocks).rev() {
        let first = i * m;
        let len = m.min(n - first);
        // The block: each term rounded down, its error that of the power plus one.
        let mut block = Int::ZERO;
        let mut block_err = Int::ZERO;
        for j in 0..len {
            let den = int(2 * (first + j) + 1);
            block = block + signed(j, bi::div_floor(&yp[j as usize], &den)?);
            block_err = block_err + bi::div_ceil(&ye[j as usize], &den)? + Int::ONE;
        }
        // acc = block + (sign y)^m acc, the product rounded down.
        let ym = signed(m, yp[m as usize].clone());
        let prod = shr(&ym.checked_mul(&acc)?, w)?;
        let prod_err = bi::shr_ceil(
            &(ym.abs().checked_mul(&err)? + (acc.abs() + &err).checked_mul(&ye[m as usize])?),
            w,
        )? + Int::ONE;
        acc = block + prod;
        err = block_err + prod_err;
    }
    Ok((acc, err))
}

/// `ln(mid 2^exp)` at `prec` bits for `mid > 0`, as `transcendentals::ln` evaluates the point
/// interval of the midpoint: `x = m 2^k` with `m` in `[3/4, 3/2]`, `u = (m - 1) / (m + 1)` with
/// `|u| <= 1/5`, `ln m = 2 u sum_{j < N} u^(2j) / (2j + 1)`, and `k ln 2`. `None` when `mid` is
/// not positive or `u` would need the square roots of the interval twin, which a point within
/// `[3/4, 3/2]` never does: `Ball::ln` then takes the twin.
pub(crate) fn ln_mid(mid: &Int, exp: i64, prec: u64) -> Result<Option<Point>, KernelError> {
    if !mid.is_positive() {
        return Ok(None);
    }
    let work = i128::from(prec) + 32;
    constants::within_limit(work)?;
    // k with m = x 2^-k in [3/4, 3/2]: x lies in [2^(L - 1), 2^L) for L = bitlen(mid) + exp.
    let mut k = i128::from(mid.bit_length()) - 1 + i128::from(exp);
    // One more when x / 2^k > 3/2, that is mid > 3 2^(k - exp - 1).
    let three_halves = k - i128::from(exp) - 1;
    let above = if three_halves >= 0 {
        *mid > bi::shl(&int(3), three_halves)?
    } else {
        bi::shl(mid, -three_halves)? > int(3)
    };
    if above {
        k += 1;
    }
    // m at the scale 2^-work, rounded down.
    let shift = i128::from(exp) - k + work;
    let (m_w, err_m) = if shift >= 0 {
        (bi::shl(mid, shift)?, Int::ZERO)
    } else {
        (bi::shr_floor(mid, -shift)?, Int::ONE)
    };
    let one = bi::shl(&Int::ONE, work)?;
    // u = (m - 1) / (m + 1), rounded down; |du/dm| = 2 / (m + 1)^2 < 1 on [3/4, 3/2].
    let u = bi::div_floor(&bi::shl(&(&m_w - &one), work)?, &(&m_w + &one))?;
    let err_u = err_m + Int::ONE;
    if u.abs() > bi::shl(&Int::ONE, work - 1)? {
        return Ok(None);
    }
    // y = u^2 and the number of terms of the twin: N grows until |u|^(2N + 1) <= 2^(8 - work).
    let y = shr(&u.checked_mul(&u)?, work)?;
    let err_y = square_error(&u, &err_u, work)?;
    let u_max = u.abs() + &err_u;
    let y_max = &y + &err_y;
    // pow bounds |u|^(2N - 1), hence the first omitted term, from above on 30-bit magnitudes:
    // the twin multiplies integers of `work` bits once per term only to find N.
    let neg_work = i64::try_from(-work).map_err(|_| KernelError::TooLarge)?;
    let y_mag = Mag::from_int_abs_ceil(&y_max, neg_work)?;
    let target = Mag::two_pow(neg_work.checked_add(8).ok_or(KernelError::TooLarge)?)?;
    let mut pow = Mag::from_int_abs_ceil(&u_max, neg_work)?;
    let mut n_terms: u64 = 1;
    while !mag_le(pow, target) {
        pow = pow.mul_ceil(y_mag)?;
        n_terms += 1;
    }
    let pow_num = mag_ulps_ceil(pow, work)?;
    let (s, s_err) = odd_reciprocal_series(&y, n_terms, work, false, MAX_BLOCK)?;
    // The error of y: each power y^j moves by at most j |y|^(j - 1) err_y, and the series of
    // those moves is below 2 err_y for |y| <= 1/25.
    let s_err = s_err + err_y.checked_mul(&int(2))?;
    // ln m = 2 u S.
    let ln_m = shr(&u.checked_mul(&s)?, work)?.checked_mul(&int(2))?;
    let ln_m_err = (bi::shr_ceil(
        &(u.abs().checked_mul(&s_err)? + (s.abs() + &s_err).checked_mul(&err_u)?),
        work,
    )? + Int::ONE)
        .checked_mul(&int(2))?;
    // |R| <= 2 |u|^(2N + 1) / ((2N + 1)(1 - u^2)), as the twin.
    let denom_gap = core::cmp::max(Int::ONE, &one - &y_max);
    let tail = bi::div_ceil(
        &int(2).checked_mul(&pow_num)?.checked_mul(&one)?,
        &int(2 * n_terms + 1).checked_mul(&denom_gap)?,
    )? + Int::ONE;
    let mut v = ln_m;
    let mut err = ln_m_err + tail;
    if k != 0 {
        let ln2 = constants::ln2(work)?;
        let l = (ln2.lo() + ln2.hi()).shr_floor(1);
        let err_l = ln2.hi() - &l;
        let kk = Int::from(i64::try_from(k).map_err(|_| KernelError::TooLarge)?);
        v = v + kk.checked_mul(&l)?;
        err = err + kk.abs().checked_mul(&err_l)?;
    }
    Ok(Some(Point {
        v,
        scale: work,
        err,
    }))
}

/// `atan(mid 2^exp)` at `prec` bits, as `transcendentals::atan_interval` evaluates the point
/// interval of the midpoint: `atan u = 2 atan(u / (1 + sqrt(1 + u^2)))` while `|u| > 1/4`, the
/// alternating series of `atan_small` and the factor `2^b` of the `b` bisections. `None` after
/// as many bisections as the twin allows (which a finite point never needs).
pub(crate) fn atan_mid(mid: &Int, exp: i64, prec: u64) -> Result<Option<Point>, KernelError> {
    let work = i128::from(prec) + 28;
    constants::within_limit(work)?;
    let (mut u, mut err_u) = at_scale(mid, exp, work)?;
    let one = bi::shl(&Int::ONE, work)?;
    let quarter = bi::shl(&Int::ONE, work - 2)?;
    let mut bisections: i128 = 0;
    while u.abs() + &err_u > quarter {
        if bisections == i128::from(crate::transcendentals::MAX_REDUCTION_STEPS) {
            return Ok(None);
        }
        // root = sqrt(1 + u^2) >= 1, rounded down: half the error of 1 + u^2, plus one.
        let s = &one + shr(&u.checked_mul(&u)?, work)?;
        let err_s = square_error(&u, &err_u, work)?;
        let root = bi::shl(&s, work)?.isqrt().ok_or(KernelError::TooLarge)?;
        let err_root = bi::shr_ceil(&err_s, 1)? + Int::ONE;
        // u / (1 + root): the denominator D lies within err_root of den >= 2.
        let den = &one + &root;
        let next = bi::div_floor(&bi::shl(&u, work)?, &den)?;
        let low_den = &den - &err_root;
        let spread = err_u.checked_mul(&den)? + u.abs().checked_mul(&err_root)?;
        let next_err =
            bi::div_ceil(&bi::shl(&spread, work)?, &low_den.checked_mul(&den)?)? + Int::ONE;
        u = next;
        err_u = next_err;
        bisections += 1;
    }
    // atan_small at work + 20 bits.
    let w = work + 20;
    let u_w = bi::shl(&u, 20)?;
    let err_uw = bi::shl(&err_u, 20)?;
    let y = shr(&u_w.checked_mul(&u_w)?, w)?;
    let err_y = square_error(&u_w, &err_uw, w)?;
    let u_max = u_w.abs() + &err_uw;
    let y_max = &y + &err_y;
    let neg_w = i64::try_from(-w).map_err(|_| KernelError::TooLarge)?;
    let y_mag = Mag::from_int_abs_ceil(&y_max, neg_w)?;
    let target = Mag::two_pow(neg_w.checked_add(6).ok_or(KernelError::TooLarge)?)?;
    let mut pow = Mag::from_int_abs_ceil(&u_max, neg_w)?;
    let mut n_terms: u64 = 1;
    while !mag_le(pow, target) {
        pow = pow.mul_ceil(y_mag)?;
        n_terms += 1;
    }
    let pow_num = mag_ulps_ceil(pow, w)?;
    let cap = if bisections == 0 {
        MAX_BLOCK_UNBISECTED
    } else {
        MAX_BLOCK
    };
    let (s, s_err) = odd_reciprocal_series(&y, n_terms, w, true, cap)?;
    // The error of y moves the series by less than err_y for |y| <= 1/16.
    let s_err = s_err + err_y.checked_mul(&int(2))?;
    let res = shr(&u_w.checked_mul(&s)?, w)?;
    let res_err = bi::shr_ceil(
        &(u_w.abs().checked_mul(&s_err)? + (s.abs() + &s_err).checked_mul(&err_uw)?),
        w,
    )? + Int::ONE;
    // Alternating series: |R_N| <= |u|^(2N + 1) / (2N + 1), and pow >= |u|^(2N - 1).
    let tail = bi::div_ceil(&pow_num, &int(2 * n_terms + 1))? + Int::ONE;
    // Back to `work` bits, as atan_small, then the bisections.
    let v = shr(&res, 20)?;
    let err = bi::shr_ceil(&(res_err + tail), 20)? + Int::ONE;
    Ok(Some(Point {
        v: bi::shl(&v, bisections)?,
        scale: work,
        err: bi::shl(&err, bisections)?,
    }))
}

/// `(sin, cos)(mid 2^exp)` at `prec` bits, as `transcendentals::sin_cos_interval` evaluates
/// the point interval of the midpoint: `x = q pi / 2 + r`, the Taylor series of `sin_cos_small`
/// on `|r| <= 1`, and the quadrant `q mod 4`. `None` when `r` is not within 1 (which `|r| <=
/// pi / 4 + ` its error never fails) or too uncertain: `Ball::sin_cos` then takes the twin.
pub(crate) fn sin_cos_mid(
    mid: &Int,
    exp: i64,
    prec: u64,
) -> Result<Option<(Point, Point)>, KernelError> {
    // Extra bits for large |x|, against the cancellation in the reduction, as the twin.
    let mag_bits = i128::from(mid.abs().bit_length()) + i128::from(exp);
    let work = i128::from(prec) + core::cmp::max(0, mag_bits) + 40;
    // pi / 2 at the scale 2^-work: the midpoint of pi there, halved, within a quarter of the
    // width of pi and one unit for the rounding.
    let pi = constants::pi(work)?;
    let half_pi = (pi.lo() + pi.hi()).shr_floor(2);
    let err_half_pi = bi::shr_ceil(&(pi.hi() - pi.lo()), 2)? + Int::ONE;
    let (x, err_x) = at_scale(mid, exp, work)?;
    // q = the nearest integer to x / (pi / 2).
    let q = bi::div_floor(&(&x + half_pi.shr_floor(1)), &half_pi)?;
    let r = &x - q.checked_mul(&half_pi)?;
    let err_r = err_x + q.abs().checked_mul(&err_half_pi)?;
    let one = bi::shl(&Int::ONE, work)?;
    if r.abs() + &err_r > one || err_r > bi::shl(&Int::ONE, work - 2)? {
        return Ok(None);
    }
    // sin_cos_small at work + 24 bits: n is the least >= 4 with (2n)! > 2^(w + 4).
    let w = work + 24;
    let r_w = bi::shl(&r, 24)?;
    let target = bi::shl(&Int::ONE, w + 4)?;
    let mut n: u64 = 4;
    let mut fact = int(40_320);
    while fact <= target {
        n += 1;
        fact = fact.checked_mul(&int((2 * n - 1) * (2 * n)))?;
    }
    // z = -r^2, exactly as a point (rounded down once), and its powers.
    let z = -shr(&r_w.checked_mul(&r_w)?, w)?;
    let err_z = Int::ONE;
    let (zp, ze) = powers(&z, block_size(n - 1, MAX_BLOCK), w)?;
    // cos r = sum_{k < n} z^k / (2k)!, sin r / r = sum_{k < n} z^k / (2k + 1)!: n - 1 steps.
    let (c, c_err) = taylor_rect(&zp, &ze, n - 1, w, |k| (2 * k - 1) * (2 * k))?;
    let (sr, sr_err) = taylor_rect(&zp, &ze, n - 1, w, |k| (2 * k) * (2 * k + 1))?;
    // The error of z moves each series by less than err_z for |z| <= 1.
    let c_err = c_err + &err_z;
    let sr_err = sr_err + &err_z;
    let s = shr(&r_w.checked_mul(&sr)?, w)?;
    let s_err = bi::shr_ceil(&r_w.abs().checked_mul(&sr_err)?, w)? + Int::ONE;
    // Tails, as the twin: |R_sin| <= 1 / (2n + 1)!, |R_cos| <= 1 / (2n)!.
    let scale = bi::shl(&Int::ONE, w)?;
    let tail_sin = bi::div_ceil(&scale, &fact.checked_mul(&int(2 * n + 1))?)? + Int::ONE;
    let tail_cos = bi::div_ceil(&scale, &fact)? + Int::ONE;
    // The uncertainty of r moves sin and cos by at most err_r (both are 1-Lipschitz).
    let reduction = bi::shl(&err_r, 24)?;
    let s_err = s_err + tail_sin + &reduction;
    let c_err = c_err + tail_cos + &reduction;
    let (_, quadrant) = q
        .divmod_floor(&int(4))
        .ok_or(KernelError::DivisionByZero("division by zero"))?;
    let point = |v: Int, err: Int| Point { v, scale: w, err };
    let (sin_p, cos_p) = if quadrant.is_zero() {
        (point(s, s_err), point(c, c_err))
    } else if quadrant == Int::ONE {
        (point(c, c_err), point(-s, s_err))
    } else if quadrant == int(2) {
        (point(-s, s_err), point(-c, c_err))
    } else {
        (point(-c, c_err), point(s, s_err))
    };
    Ok(Some((sin_p, cos_p)))
}

#[cfg(test)]
mod tests {
    // Named `ball_...`: the CI job `miri` runs the tests of ceexp_core whose names hold `ball`.
    use super::*;
    use crate::series_oracle::{self as oracle};

    /// Two points of `all` under Miri, which interprets each operation of the integer engine:
    /// with the oracles and the twins, the points of the full lists would take it past the time of
    /// the CI job.
    fn miri_or<'a>(all: &'a [(i64, u64)], few: &'a [(i64, u64)]) -> &'a [(i64, u64)] {
        if cfg!(miri) { few } else { all }
    }

    /// The precisions of the tests: a few under Miri.
    fn precisions() -> &'static [u64] {
        if cfg!(miri) {
            &[2, 40]
        } else {
            &[2, 17, 64, 100, 257, 1_000, 4_096]
        }
    }

    /// Points `num / 2^d` on both sides of zero, tiny, and large enough for `2^k` to matter.
    const POINTS: [(i64, u64); 14] = [
        (0, 0),
        (1, 0),
        (-1, 0),
        (5, 3),
        (11, 2),
        (-11, 2),
        (7, 0),
        (-9, 0),
        (1, 40),
        (-1, 40),
        (3, 1),
        (-3, 1),
        (200, 0),
        (-200, 0),
    ];

    #[test]
    fn ball_exp_of_a_point_encloses_the_oracle_within_a_few_units() {
        for &bits in precisions() {
            for &(num, d) in miri_or(&POINTS, &[(1, 0), (-11, 2)]) {
                let x = Ball {
                    mid: Int::from(num),
                    exp: -(d as i64),
                    rad: Mag::ZERO,
                };
                let got = x.exp(bits).unwrap();
                let iv = got.to_bin_interval(bits).unwrap();
                // The oracle sums the alternating series of a negative argument with terms up
                // to e^|x|, so it gets the bits that their cancellation takes, about 3 |x|.
                let cancelled = 3 * (num.unsigned_abs() >> d);
                let expected = oracle::exp(num, d, bits + 64 + cancelled);
                assert!(
                    oracle::contains(&iv, &expected),
                    "exp({num}/2^{d}) at {bits}"
                );
                // Tight: a few units at `bits` bits, relative to the magnitude of the result.
                let width = iv.hi() - iv.lo();
                let magnitude = core::cmp::max(iv.hi().abs(), Int::ONE);
                assert!(
                    width.bit_length() <= magnitude.bit_length().saturating_sub(bits).max(1) + 3,
                    "exp({num}/2^{d}) at {bits}: width {width} for magnitude {magnitude}"
                );
                // The same value as the BinInterval twin.
                let twin = constants::exp_interval(
                    &crate::bin_interval::BinInterval::new(
                        Int::from(num),
                        Int::from(num),
                        d as i64,
                    )
                    .unwrap(),
                    bits as i64,
                )
                .unwrap();
                assert!(iv.lo() <= twin.hi() && twin.lo() <= iv.hi());
            }
        }
    }

    #[test]
    fn ball_ln_of_a_point_encloses_the_oracle_within_a_few_units() {
        // Points of [3/4, 3/2] and outside it, by far, so that k ln 2 matters.
        let points: [(i64, u64); 10] = [
            (1, 0),
            (3, 2),
            (5, 2),
            (7, 3),
            (11, 3),
            (2, 0),
            (1, 1),
            (1, 40),
            (12345, 0),
            (9, 0),
        ];
        for &bits in precisions() {
            for &(num, d) in miri_or(&points, &[(3, 2), (12345, 0)]) {
                let x = Ball {
                    mid: Int::from(num),
                    exp: -(d as i64),
                    rad: Mag::ZERO,
                };
                let got = x.ln(bits).unwrap();
                let iv = got.to_bin_interval(bits).unwrap();
                let expected = oracle::ln(num, d, bits + 64);
                assert!(
                    oracle::contains(&iv, &expected),
                    "ln({num}/2^{d}) at {bits}"
                );
                // Tight: `bits` significant bits of the result, as Ball::round keeps them.
                let width = iv.hi() - iv.lo();
                let magnitude =
                    core::cmp::max(core::cmp::max(iv.hi().abs(), iv.lo().abs()), Int::ONE);
                assert!(
                    width.bit_length() <= magnitude.bit_length().saturating_sub(bits).max(1) + 3,
                    "ln({num}/2^{d}) at {bits}: width {width} for magnitude {magnitude}"
                );
                let twin = crate::transcendentals::ln_interval(
                    &crate::bin_interval::BinInterval::new(
                        Int::from(num),
                        Int::from(num),
                        d as i64,
                    )
                    .unwrap(),
                    bits as i64,
                )
                .unwrap();
                assert!(iv.lo() <= twin.hi() && twin.lo() <= iv.hi());
            }
        }
    }

    /// Whether `iv` encloses `expected` and is at most a few units wide at `bits` significant bits.
    fn check(
        iv: &crate::bin_interval::BinInterval,
        expected: &oracle::Fixed,
        bits: u64,
        what: &str,
    ) {
        assert!(oracle::contains(iv, expected), "{what} at {bits}");
        let width = iv.hi() - iv.lo();
        let magnitude = core::cmp::max(core::cmp::max(iv.hi().abs(), iv.lo().abs()), Int::ONE);
        assert!(
            width.bit_length() <= magnitude.bit_length().saturating_sub(bits).max(1) + 3,
            "{what} at {bits}: width {width} for magnitude {magnitude}"
        );
    }

    #[test]
    fn ball_atan_and_sin_cos_of_a_point_enclose_the_oracle_within_a_few_units() {
        // Small arguments, arguments past 1/4 (bisections) and past pi / 2 (quadrants).
        let points: [(i64, u64); 12] = [
            (0, 0),
            (1, 3),
            (-1, 3),
            (1, 0),
            (-1, 0),
            (3, 1),
            (-5, 1),
            (7, 0),
            (11, 2),
            (-13, 0),
            (100, 0),
            (1, 40),
        ];
        for &bits in precisions() {
            for &(num, d) in miri_or(&points, &[(1, 3), (7, 0)]) {
                let x = Ball {
                    mid: Int::from(num),
                    exp: -(d as i64),
                    rad: Mag::ZERO,
                };
                let point =
                    crate::bin_interval::BinInterval::new(Int::from(num), Int::from(num), d as i64)
                        .unwrap();
                let at = x.atan(bits).unwrap().to_bin_interval(bits).unwrap();
                check(
                    &at,
                    &oracle::atan(num, d, bits + 64),
                    bits,
                    &format!("atan({num}/2^{d})"),
                );
                let twin = crate::transcendentals::atan_interval(&point, bits as i64).unwrap();
                assert!(at.lo() <= twin.hi() && twin.lo() <= at.hi());
                let (s, c) = x.sin_cos(bits).unwrap();
                let (s, c) = (
                    s.to_bin_interval(bits).unwrap(),
                    c.to_bin_interval(bits).unwrap(),
                );
                let (es, ec) = oracle::sin_cos(num, d, bits + 64);
                check(&s, &es, bits, &format!("sin({num}/2^{d})"));
                check(&c, &ec, bits, &format!("cos({num}/2^{d})"));
                let (ts, tc) =
                    crate::transcendentals::sin_cos_interval(&point, bits as i64).unwrap();
                assert!(
                    s.lo() <= ts.hi()
                        && ts.lo() <= s.hi()
                        && c.lo() <= tc.hi()
                        && tc.lo() <= c.hi()
                );
            }
        }
    }

    #[test]
    fn ball_exp_of_a_huge_argument_at_low_precision_fails_as_before() {
        // 2^40 at 2 bits: the reduction leaves r too uncertain, the BinInterval twin runs, and
        // its factor 2^k does not fit, as in 4.1.0.
        let x = Ball {
            mid: Int::ONE,
            exp: 40,
            rad: Mag::ZERO,
        };
        assert!(exp_mid(&x.mid, x.exp, 2).unwrap().is_none());
        assert!(x.exp(2).is_err());
    }
}
