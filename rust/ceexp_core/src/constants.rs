//! Certified constants and the exponential, bit for bit as `ceexp.compute.constants`.
//!
//! π comes from the Chudnovsky series, e from `sum 1/k!` and ln 2 from
//! `(2/3) sum 1/((2k + 1) 9^k)`. Each partial sum is formed exactly by binary
//! splitting and closed with an exact bound on its remainder. `exp(x)` reduces `x`
//! modulo ln 2, halves the remainder and sums its Taylor series. Each function
//! follows its Python twin step by step, so both return the same enclosure, and
//! rejects the same arguments with the same kind of error.
//!
//! Precisions are `i128` inside the module, as in [`crate::bin_interval`]. A
//! precision above the native limit is refused before any series is summed, since its
//! result could not be stored.

use crate::KernelError;
use crate::bigint::{Int, MAX_BITS};
use crate::bin_interval::{self as bi, BinInterval};

pub(crate) const NEGATIVE_BITS: KernelError =
    KernelError::InvalidArgument("bits must be non-negative");

// 1 / pi = 12 sum_{k>=0} (-1)^k (6k)! (A + B k) / ((3k)! (k!)^3 C^(3k + 3/2)), with
// A = 13591409, B = 545140134, C = 640320 and C^3 / 24 = 10939058860032000.
const CHUD_A: u64 = 13_591_409;
const CHUD_B: u64 = 545_140_134;
const CHUD_C3_OVER_24: u64 = 10_939_058_860_032_000;
// Each Chudnovsky term contributes more than 47.11 bits (log2(640320^3 / (12^3 * 24))).
const CHUD_BITS_PER_TERM: i128 = 47;

fn int(v: u64) -> Int {
    Int::from(v)
}

/// Refuses a precision whose result alone would exceed the native limit.
pub(crate) fn within_limit(bits: i128) -> Result<(), KernelError> {
    if bits > i128::from(MAX_BITS) {
        return Err(KernelError::TooLarge);
    }
    Ok(())
}

/// The number of terms `n` of a series, which `within_limit` keeps far below `2^64`.
fn term_count(n: i128) -> Result<u64, KernelError> {
    u64::try_from(n).map_err(|_| KernelError::TooLarge)
}

/// `(p_k, q_k, t_k)` of the Chudnovsky term `k`, as the leaves of `_chudnovsky_bs`.
fn chudnovsky_term(k: u64) -> Result<(Int, Int, Int), KernelError> {
    let (p, q) = if k == 0 {
        (Int::ONE, Int::ONE)
    } else {
        let p = int(6 * k - 5)
            .checked_mul(&int(2 * k - 1))?
            .checked_mul(&int(6 * k - 1))?;
        let q = int(k)
            .checked_mul(&int(k))?
            .checked_mul(&int(k))?
            .checked_mul(&int(CHUD_C3_OVER_24))?;
        (p, q)
    };
    let t = p.checked_mul(&(int(CHUD_A) + int(CHUD_B).checked_mul(&int(k))?))?;
    Ok((p, q, if k & 1 == 1 { -t } else { t }))
}

/// Binary splitting of the Chudnovsky series over `[a, b)`, as `_chudnovsky_bs`.
fn chudnovsky_bs(a: u64, b: u64) -> Result<(Int, Int, Int), KernelError> {
    if b - a == 1 {
        return chudnovsky_term(a);
    }
    let m = (a + b) / 2;
    let (p1, q1, t1) = chudnovsky_bs(a, m)?;
    let (p2, q2, t2) = chudnovsky_bs(m, b)?;
    Ok((
        p1.checked_mul(&p2)?,
        q1.checked_mul(&q2)?,
        t1.checked_mul(&q2)? + p1.checked_mul(&t2)?,
    ))
}

/// Enclosure of π at precision `bits`.
pub fn pi_interval(bits: i64) -> Result<BinInterval, KernelError> {
    if bits < 0 {
        return Err(NEGATIVE_BITS);
    }
    pi(bits.into())
}

/// `pi_interval` for `bits >= 0`.
pub(crate) fn pi(bits: i128) -> Result<BinInterval, KernelError> {
    let work_bits = bits + 24;
    within_limit(work_bits)?;
    // Truncate at n terms; the alternating series guarantees |R_n| < |term_n|.
    let n = term_count(core::cmp::max(2, work_bits / CHUD_BITS_PER_TERM + 2))?;
    let (p_all, q_all, t_all) = chudnovsky_bs(0, n)?;
    let p_n = int(6 * n - 5)
        .checked_mul(&int(2 * n - 1))?
        .checked_mul(&int(6 * n - 1))?;
    let q_n = int(n)
        .checked_mul(&int(n))?
        .checked_mul(&int(n))?
        .checked_mul(&int(CHUD_C3_OVER_24))?;
    // 0 < (-1)^n R_n < err_num / sum_den, over the common denominator q_all q_n.
    let err_num = p_all
        .checked_mul(&p_n)?
        .checked_mul(&(int(CHUD_A) + int(CHUD_B).checked_mul(&int(n))?))?;
    let sum_den = q_all.checked_mul(&q_n)?;
    let partial = t_all.checked_mul(&q_n)?;
    let (sum_lo_num, sum_hi_num) = if n & 1 == 1 {
        // The next term is negative: the true sum lies below the partial sum.
        (&partial - &err_num, partial)
    } else {
        (partial.clone(), partial + err_num)
    };
    // pi = 426880 sqrt(10005) / S.
    let sqrt_10005 = bi::sqrt(&bi::from_int(&int(10_005), work_bits)?, work_bits)?;
    let num_iv = bi::mul(
        &bi::from_int(&int(426_880), work_bits)?,
        &sqrt_10005,
        work_bits,
    )?;
    let s_lo = bi::div_floor(&bi::shl(&sum_lo_num, work_bits)?, &sum_den)?;
    let s_hi = bi::div_ceil(&bi::shl(&sum_hi_num, work_bits)?, &sum_den)?;
    let sum_iv = BinInterval::with_bits(s_lo, s_hi, work_bits)?;
    bi::div(&num_iv, &sum_iv, bits)
}

/// Binary splitting of `sum_{k=a}^{b-1} 1/k!` as `(P, Q)`, as `_e_bs`.
fn e_bs(a: u64, b: u64) -> Result<(Int, Int), KernelError> {
    if b - a == 1 {
        return Ok((Int::ONE, if a == 0 { Int::ONE } else { int(a) }));
    }
    let m = (a + b) / 2;
    let (p1, q1) = e_bs(a, m)?;
    let (p2, q2) = e_bs(m, b)?;
    Ok((p1.checked_mul(&q2)? + p2, q1.checked_mul(&q2)?))
}

/// `lo (lo + 1) ... hi`, by a product tree (`1` when `hi < lo`).
fn range_product(lo: u64, hi: u64) -> Result<Int, KernelError> {
    if hi < lo {
        return Ok(Int::ONE);
    }
    if hi - lo < 16 {
        let mut acc = Int::ONE;
        for k in lo..=hi {
            acc = acc.checked_mul(&int(k))?;
        }
        return Ok(acc);
    }
    let mid = lo + (hi - lo) / 2;
    range_product(lo, mid)?
        .checked_mul(&range_product(mid + 1, hi)?)
        .map_err(KernelError::from)
}

/// The `n` at which Python's loop `n, fact = 4, 24; while n * fact <= target: n += 1;
/// fact *= n` stops: the least `n >= 4` with `n * n! > target`, for `target = 2^t`.
///
/// Python multiplies in one factor per step. Here, as long as bit lengths prove that
/// the loop runs `j` more steps, the `j` factors are multiplied in at once, as a
/// product tree; the last steps run one at a time, exactly as in Python. When
/// `bit_length(fact) + j * bit_length(n + j) <= t`, every `m` in `[n, n + j)` has
/// `m * m! < 2^(bit_length(m) + bit_length(m!)) <= 2^t`, because
/// `bit_length(m!) <= bit_length(n!) + sum_{i=n+1}^{m} bit_length(i)`, so Python's
/// test passes at each of those steps.
fn e_terms(target: &Int) -> Result<u64, KernelError> {
    let t = target.bit_length() - 1;
    let mut n: u64 = 4;
    let mut fact = int(24);
    loop {
        let room = t.saturating_sub(fact.bit_length());
        let width = int(n.saturating_add(room)).bit_length();
        let j = room / width;
        if j < 2 {
            break;
        }
        fact = fact.checked_mul(&range_product(n + 1, n + j)?)?;
        n += j;
    }
    while int(n).checked_mul(&fact)? <= *target {
        n += 1;
        fact = fact.checked_mul(&int(n))?;
    }
    Ok(n)
}

/// Enclosure of Euler's number `e` at precision `bits`.
pub fn e_interval(bits: i64) -> Result<BinInterval, KernelError> {
    if bits < 0 {
        return Err(NEGATIVE_BITS);
    }
    let bits = i128::from(bits);
    let work_bits = bits + 16;
    // The least n >= 4 with n * n! > 2^(work_bits + 2).
    let target = bi::shl(&Int::ONE, work_bits + 2)?;
    let n = e_terms(&target)?;
    // sum_{k=0}^{n} 1/k! = num / den with den = n!; the remainder lies in (0, 1/(n n!)).
    let (num, den) = e_bs(0, n + 1)?;
    let lo_num = num.checked_mul(&int(n))?;
    let hi_num = &lo_num + &Int::ONE;
    let tot_den = den.checked_mul(&int(n))?;
    BinInterval::with_bits(
        bi::div_floor(&bi::shl(&lo_num, bits)?, &tot_den)?,
        bi::div_ceil(&bi::shl(&hi_num, bits)?, &tot_den)?,
        bits,
    )
}

/// Binary splitting of `sum_{k=a}^{b-1} 1/((2k + 1) 9^k)` as `(P, Q, 9^(b - a))`, with
/// the partial sum equal to `P / (Q 9^a)`, as `_ln2_bs`.
fn ln2_bs(a: u64, b: u64) -> Result<(Int, Int, Int), KernelError> {
    if b - a == 1 {
        return Ok((Int::ONE, int(2 * a + 1), int(9)));
    }
    let m = (a + b) / 2;
    let (p1, q1, r1) = ln2_bs(a, m)?;
    let (p2, q2, r2) = ln2_bs(m, b)?;
    Ok((
        p1.checked_mul(&q2)?.checked_mul(&r1)? + p2.checked_mul(&q1)?,
        q1.checked_mul(&q2)?.checked_mul(&r1)?,
        r1.checked_mul(&r2)?,
    ))
}

/// Enclosure of `ln 2 = 2 artanh(1/3)` at precision `bits`.
pub fn ln2_interval(bits: i64) -> Result<BinInterval, KernelError> {
    if bits < 0 {
        return Err(NEGATIVE_BITS);
    }
    ln2(bits.into())
}

/// `ln2_interval` for `bits >= 0`.
pub(crate) fn ln2(bits: i128) -> Result<BinInterval, KernelError> {
    within_limit(bits)?;
    let n = term_count(core::cmp::max(4, bits / 3 + 8))?;
    let (p, q, r_pow) = ln2_bs(0, n)?;
    // The sum is 2p / 3q, and the tail below 3 / (4 (2n + 1) 9^n); over the common
    // denominator 3 q c with c = 4 (2n + 1) 9^n.
    let c = int(4 * (2 * n + 1)).checked_mul(&r_pow)?;
    let lo_num = int(2).checked_mul(&p)?.checked_mul(&c)?;
    let hi_num = &lo_num + &int(9).checked_mul(&q)?;
    let den = int(3).checked_mul(&q)?.checked_mul(&c)?;
    BinInterval::with_bits(
        bi::div_floor(&bi::shl(&lo_num, bits)?, &den)?,
        bi::div_ceil(&bi::shl(&hi_num, bits)?, &den)?,
        bits,
    )
}

/// `exp(r)` for `|r| <= 2^-shift_bound` (and `|r| <= 1`) by its Taylor series, as
/// `_exp_small_interval`.
fn exp_small(r: &BinInterval, bits: i128, shift_bound: i128) -> Result<BinInterval, KernelError> {
    let work_bits = bits + 20;
    let r_w = bi::rescale(r, work_bits)?;
    // |R_N| <= 2 * 2^(-s (N + 1)) / (N + 1)!.
    let target = bi::shl(&Int::ONE, work_bits + 2)?;
    let mut n: u64 = 4;
    let mut fact = int(24);
    while bi::shl(&fact, shift_bound * (i128::from(n) + 1))? <= target {
        n += 1;
        fact = fact.checked_mul(&int(n))?;
    }
    // Horner: 1 + r (1/1 + r (1/2 + ...)).
    let one_w = bi::shl(&Int::ONE, work_bits)?;
    let mut acc = BinInterval::with_bits(one_w.clone(), one_w.clone(), work_bits)?;
    for k in (1..=n).rev() {
        let term = bi::iv_div_pos_int(&acc, &int(k))?;
        let prod = bi::mul(&r_w, &term, work_bits)?;
        acc = BinInterval::with_bits(prod.lo() + &one_w, prod.hi() + &one_w, work_bits)?;
    }
    // Tail: 2 / ((n + 1)! 2^(s (n + 1))).
    let tail_den = bi::shl(
        &int(n + 1).checked_mul(&fact)?,
        shift_bound * (i128::from(n) + 1),
    )?;
    let err_ulp = bi::div_ceil(&bi::shl(&int(2), work_bits)?, &tail_den)?;
    let encl = BinInterval::with_bits(acc.lo() - &err_ulp, acc.hi() + &err_ulp, work_bits)?;
    bi::rescale(&encl, bits)
}

/// `rescale(res * 2^k, bits)`, as the end of Python's `exp_interval`.
///
/// Python gives `res` the scale `res.bits - k` (or shifts it left by `k - res.bits`
/// when `k > res.bits`) and then rescales it to `bits`. Two left shifts make one, so
/// both cases are a single shift by `bits - (res.bits - k)`, outward when it is a right
/// shift. A `k` beyond 64 bits is refused (Python handles it).
fn scale_by_power_of_two(
    res: &BinInterval,
    k: &Int,
    bits: i128,
) -> Result<BinInterval, KernelError> {
    let k = i128::from(k.to_i64().ok_or(KernelError::TooLarge)?);
    let d = bits - (res.own_bits() - k);
    if d >= 0 {
        BinInterval::with_bits(bi::shl(res.lo(), d)?, bi::shl(res.hi(), d)?, bits)
    } else {
        BinInterval::with_bits(
            bi::shr_floor(res.lo(), -d)?,
            bi::shr_ceil(res.hi(), -d)?,
            bits,
        )
    }
}

/// Enclosure of `exp(x)` at precision `bits`.
pub fn exp_interval(x: &BinInterval, bits: i64) -> Result<BinInterval, KernelError> {
    exp(x, bits.into())
}

/// `exp_interval` with an `i128` precision, checked as in Python.
pub(crate) fn exp(x: &BinInterval, bits: i128) -> Result<BinInterval, KernelError> {
    if bits < 0 {
        return Err(NEGATIVE_BITS);
    }
    // Range reduction: x = k ln 2 + r.
    let work_bits = bits + 32;
    let ln2 = ln2(work_bits)?;
    // k near midpoint(x) / ln 2, from the integer midpoint of ln 2.
    let mid_num = x.lo() + x.hi();
    let mid_bits = x.own_bits() + 1;
    let ln2_mid = (ln2.lo() + ln2.hi()).shr_floor(1);
    let shift = work_bits - mid_bits;
    let k = if shift >= 0 {
        bi::div_floor(&bi::shl(&mid_num, shift)?, &ln2_mid)?
    } else {
        bi::div_floor(&mid_num, &bi::shl(&ln2_mid, -shift)?)?
    };
    let k_ln2 = bi::mul(&bi::from_int(&k, work_bits)?, &ln2, work_bits)?;
    let mut r = bi::sub(x, &k_ln2, work_bits)?;
    // Halve until |r| <= 1, then s more times so that |r| <= 2^-s.
    let one_w = bi::shl(&Int::ONE, work_bits)?;
    let mut halvings: i128 = 0;
    while r.max_abs() > one_w {
        r = BinInterval::with_bits(r.lo().shr_floor(1), r.hi().shr_ceil(1), work_bits)?;
        halvings += 1;
    }
    let work_bits_length = i128::from(128 - work_bits.leading_zeros());
    let extra_s = (work_bits_length - 6).clamp(0, 10);
    if extra_s > 0 {
        r = BinInterval::with_bits(
            bi::shr_floor(r.lo(), extra_s)?,
            bi::shr_ceil(r.hi(), extra_s)?,
            work_bits,
        )?;
        halvings += extra_s;
    }
    let inner_bits = work_bits + halvings + 12;
    let mut res = exp_small(&r, inner_bits, extra_s)?;
    for _ in 0..halvings {
        res = bi::mul(&res, &res, inner_bits)?;
    }
    scale_by_power_of_two(&res, &k, bits)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::series_oracle::{self as oracle, Fixed};

    fn iv(lo: i64, hi: i64, bits: i64) -> BinInterval {
        BinInterval::new(Int::from(lo), Int::from(hi), bits).unwrap()
    }

    /// Python's loop, one factor per step.
    fn e_terms_stepwise(target: &Int) -> u64 {
        let mut n: u64 = 4;
        let mut fact = int(24);
        while int(n).checked_mul(&fact).unwrap() <= *target {
            n += 1;
            fact = fact.checked_mul(&int(n)).unwrap();
        }
        n
    }

    #[test]
    fn e_terms_matches_the_stepwise_loop() {
        for t in 0..=6000u64 {
            let target = Int::ONE.checked_shl(t).unwrap();
            assert_eq!(
                e_terms(&target).unwrap(),
                e_terms_stepwise(&target),
                "t = {t}"
            );
        }
        for t in [65_536u64, 100_003, 333_333] {
            let target = Int::ONE.checked_shl(t).unwrap();
            assert_eq!(
                e_terms(&target).unwrap(),
                e_terms_stepwise(&target),
                "t = {t}"
            );
        }
    }

    #[test]
    fn range_product_is_the_factorial_quotient() {
        let mut fact = Int::ONE;
        for k in 1..=200u64 {
            fact = fact.checked_mul(&int(k)).unwrap();
            assert_eq!(range_product(1, k).unwrap(), fact);
        }
        assert_eq!(range_product(5, 4).unwrap(), Int::ONE);
        assert_eq!(range_product(7, 7).unwrap(), int(7));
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
                assert!(oracle::contains(&got, &expected), "{name} at {bits}");
                assert!(got.width_ulps() <= int(2), "{name} at {bits}");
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
                    oracle::contains(&got, &expected),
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
    fn exp_scales_by_any_power_of_two() {
        // Large and very negative arguments exercise both branches of the scaling.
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
