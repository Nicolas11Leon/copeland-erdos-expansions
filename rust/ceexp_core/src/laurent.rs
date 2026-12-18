//! Coefficient kernels of the truncated formal Laurent series of `ceexp.laurent`.
//!
//! A series `sum_k c_k t^(d + k)` is its exponent offset `d`, which stays in Python, and
//! its coefficient list `c_0, c_1, ...`. [`series_inverse`] is the coefficient loop of
//! `_ls_inv`, [`series_product`] the truncated Cauchy product of `_ls_mul` with the
//! leading zeros that `_ls_trim` drops counted, and [`rational_series`] the Taylor
//! expansion of `_rational_series_coeffs`. Every operation is exact on normalized
//! rationals, which are unique, so each coefficient is the `Fraction` that the Python
//! loop computes.

// Formal Laurent congruence branching & t -> i*t duality (Nicolean traps & Leon duality);
// dual three-regime perturbation & unified order-2 sharp thresholds (Leon-Parra threshold laws).
use crate::KernelError;
use crate::bigint::Int;
use crate::exact_interval::Rational;

type Res<T> = Result<T, KernelError>;

const EMPTY: KernelError = KernelError::InvalidArgument("the series has no coefficients");
const ZERO_CONSTANT: KernelError =
    KernelError::InvalidArgument("the denominator has a zero constant term");
const NONZERO_CONSTANT: KernelError =
    KernelError::InvalidArgument("the numerator has a nonzero constant term");

fn zero() -> Rational {
    Rational::from_int(Int::ZERO)
}

fn with_capacity<T>(n: usize) -> Res<Vec<T>> {
    let mut v = Vec::new();
    v.try_reserve_exact(n).map_err(|_| KernelError::Alloc)?;
    Ok(v)
}

/// `acc + a * b`, skipping the products with a zero factor.
fn add_product(acc: Rational, a: &Rational, b: &Rational) -> Res<Rational> {
    if a.is_zero() || b.is_zero() {
        return Ok(acc);
    }
    acc.add(&a.mul(b)?)
}

/// The first `max(max_len, 1)` coefficients of `1 / (c_0 + c_1 t + ...)`, as `_ls_inv`:
/// `inv_0 = 1 / c_0` and `inv_k = -(sum_(j=1)^(min(k, n-1)) c_j inv_(k-j)) / c_0`.
/// Fails when `c` is empty or `c_0 == 0`.
pub fn series_inverse(c: &[Rational], max_len: usize) -> Res<Vec<Rational>> {
    let c0 = c.first().ok_or(EMPTY)?;
    let inv_c0 = c0.recip()?;
    let neg_inv_c0 = inv_c0.neg();
    let n = max_len.max(1);
    let mut inv = with_capacity(n)?;
    inv.push(inv_c0);
    for k in 1..n {
        let mut s = zero();
        for j in 1..(k + 1).min(c.len()) {
            s = add_product(s, &c[j], &inv[k - j])?;
        }
        inv.push(s.mul(&neg_inv_c0)?);
    }
    Ok(inv)
}

/// The coefficients of the product of two series truncated to `min(max_len, len(c1) +
/// len(c2) - 1)` terms, as `_ls_mul`, with its leading zeros removed: `(z, tail)` where
/// `z` is the number of zeros removed. `tail` is empty when the truncated product is
/// zero or has no terms (`_ls_mul` then returns `None`).
pub fn series_product(
    c1: &[Rational],
    c2: &[Rational],
    max_len: i64,
) -> Res<(usize, Vec<Rational>)> {
    let full = c1.len() as u128 + c2.len() as u128;
    // n = min(max_len, len(c1) + len(c2) - 1), with no term when n <= 0.
    let n = match u128::try_from(max_len) {
        Ok(limit) if limit > 0 && full > 1 => limit.min(full - 1),
        _ => return Ok((0, Vec::new())),
    };
    let n = usize::try_from(n).map_err(|_| KernelError::TooLarge)?;
    let mut out = with_capacity(n)?;
    out.resize_with(n, zero);
    for (i, a) in c1.iter().enumerate().take(n) {
        if a.is_zero() {
            continue;
        }
        for (j, b) in c2.iter().enumerate().take(n - i) {
            let slot = std::mem::replace(&mut out[i + j], zero());
            out[i + j] = add_product(slot, a, b)?;
        }
    }
    match out.iter().position(|x| !x.is_zero()) {
        Some(lead) => Ok((lead, out.split_off(lead))),
        None => Ok((0, Vec::new())),
    }
}

/// The Taylor coefficients `u_1, ..., u_(n_terms)` of `N(t) / D(t)`, as
/// `_rational_series_coeffs`: `s_k = (N_k - sum_(j=1)^(min(k, len(D)-1)) D_j s_(k-j)) / D_0`
/// for `k = 0, ..., n_terms`, without `s_0`. Refuses an empty `num` or `den`,
/// `D_0 == 0` and `N_0 != 0`, which Python rejects.
pub fn rational_series(num: &[Rational], den: &[Rational], n_terms: i64) -> Res<Vec<Rational>> {
    let (n0, d0) = match (num.first(), den.first()) {
        (Some(n0), Some(d0)) => (n0, d0),
        _ => return Err(EMPTY),
    };
    if d0.is_zero() {
        return Err(ZERO_CONSTANT);
    }
    if !n0.is_zero() {
        return Err(NONZERO_CONSTANT);
    }
    let count = match u64::try_from(n_terms) {
        Ok(n) => usize::try_from(n)
            .ok()
            .and_then(|n| n.checked_add(1))
            .ok_or(KernelError::TooLarge)?,
        Err(_) => return Ok(Vec::new()),
    };
    let inv_d0 = d0.recip()?;
    let mut series: Vec<Rational> = with_capacity(count)?;
    for k in 0..count {
        let mut rhs = num.get(k).cloned().unwrap_or_else(zero);
        for j in 1..(k + 1).min(den.len()) {
            if den[j].is_zero() || series[k - j].is_zero() {
                continue;
            }
            rhs = rhs.sub(&den[j].mul(&series[k - j])?)?;
        }
        series.push(rhs.mul(&inv_d0)?);
    }
    series.remove(0);
    Ok(series)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(num: i64, den: i64) -> Rational {
        Rational::new(Int::from(num), Int::from(den)).unwrap()
    }

    /// Naive truncated product with full products and one final normalization per
    /// coefficient, as an independent oracle.
    fn oracle_product(a: &[Rational], b: &[Rational], n: usize) -> Vec<Rational> {
        let mut out = Vec::new();
        for k in 0..n {
            let (mut num, mut den) = (Int::ZERO, Int::ONE);
            for i in 0..=k {
                if i < a.len() && k - i < b.len() {
                    let (an, ad) = (a[i].numer(), a[i].denom());
                    let (bn, bd) = (b[k - i].numer(), b[k - i].denom());
                    let pn = an.checked_mul(bn).unwrap();
                    let pd = ad.checked_mul(bd).unwrap();
                    num = num.checked_mul(&pd).unwrap() + pn.checked_mul(&den).unwrap();
                    den = den.checked_mul(&pd).unwrap();
                }
            }
            out.push(Rational::new(num, den).unwrap());
        }
        out
    }

    fn sample(seed: u64, len: usize) -> Vec<Rational> {
        let mut x = seed;
        (0..len)
            .map(|_| {
                x = x
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                let num = ((x >> 33) % 41) as i64 - 20;
                let den = ((x >> 13) % 12) as i64 + 1;
                q(num, den)
            })
            .collect()
    }

    #[test]
    fn products_match_the_naive_oracle_and_truncate() {
        for seed in 0..40u64 {
            let a = sample(seed, 1 + (seed as usize % 9));
            let b = sample(seed + 1_000, 1 + (seed as usize * 7 % 11));
            let full = a.len() + b.len() - 1;
            for max_len in [1usize, 3, full, full + 5] {
                let n = max_len.min(full);
                let want = oracle_product(&a, &b, n);
                let (lead, tail) = series_product(&a, &b, max_len as i64).unwrap();
                match want.iter().position(|x| !x.is_zero()) {
                    Some(z) => {
                        assert_eq!(lead, z);
                        assert_eq!(tail, want[z..].to_vec());
                    }
                    None => assert!(tail.is_empty()),
                }
            }
        }
        // No terms: max_len <= 0 or empty factors.
        let a = sample(1, 3);
        assert_eq!(series_product(&a, &a, 0).unwrap(), (0, Vec::new()));
        assert_eq!(series_product(&a, &a, -4).unwrap(), (0, Vec::new()));
        assert_eq!(series_product(&[], &[], 5).unwrap(), (0, Vec::new()));
        assert_eq!(series_product(&[], &a, 5).unwrap(), (0, Vec::new()));
        // Leading zeros are counted: (0 + 0 t + 2 t^2) (3) = 6 t^2.
        let z = [q(0, 1), q(0, 1), q(2, 1)];
        assert_eq!(
            series_product(&z, &[q(3, 1)], 10).unwrap(),
            (2, vec![q(6, 1)])
        );
    }

    #[test]
    fn inverses_multiply_back_to_one() {
        for seed in 0..40u64 {
            let mut c = sample(seed, 1 + (seed as usize % 8));
            if c[0].is_zero() {
                c[0] = q(3, 7);
            }
            let n = 12;
            let inv = series_inverse(&c, n).unwrap();
            assert_eq!(inv.len(), n);
            let prod = oracle_product(&c, &inv, n);
            assert_eq!(prod[0], q(1, 1));
            assert!(prod[1..].iter().all(Rational::is_zero), "seed {seed}");
        }
        // 1 / (1 - t) = 1 + t + t^2 + ...; max_len <= 1 still gives 1 / c_0.
        assert_eq!(
            series_inverse(&[q(1, 1), q(-1, 1)], 4).unwrap(),
            vec![q(1, 1); 4]
        );
        assert_eq!(series_inverse(&[q(2, 1)], 0).unwrap(), vec![q(1, 2)]);
        assert_eq!(series_inverse(&[], 3), Err(EMPTY));
        assert!(matches!(
            series_inverse(&[q(0, 1), q(1, 1)], 3),
            Err(KernelError::DivisionByZero(_))
        ));
    }

    #[test]
    fn rational_series_match_known_expansions() {
        // t / (1 - t - t^2) = sum F_n t^n.
        let fib = rational_series(&[q(0, 1), q(1, 1)], &[q(1, 1), q(-1, 1), q(-1, 1)], 12).unwrap();
        let want: Vec<Rational> = [1, 1, 2, 3, 5, 8, 13, 21, 34, 55, 89, 144]
            .iter()
            .map(|&v| q(v, 1))
            .collect();
        assert_eq!(fib, want);
        // t / (b - t) = sum b^(-n) t^n with b = 10, and its series times the
        // denominator is the numerator.
        let geo = rational_series(&[q(0, 1), q(1, 1)], &[q(10, 1), q(-1, 1)], 6).unwrap();
        let want: Vec<Rational> = (1..=6).map(|k| q(1, 10i64.pow(k))).collect();
        assert_eq!(geo, want);
        for seed in 0..20u64 {
            let mut num = sample(seed, 4);
            num[0] = q(0, 1);
            let mut den = sample(seed + 99, 3);
            if den[0].is_zero() {
                den[0] = q(-5, 3);
            }
            let s = rational_series(&num, &den, 10).unwrap();
            let mut with_s0 = vec![q(0, 1)];
            with_s0.extend(s);
            let back = oracle_product(&den, &with_s0, 11);
            for (k, coeff) in back.iter().enumerate() {
                let want = num.get(k).cloned().unwrap_or_else(zero);
                assert_eq!(*coeff, want, "seed {seed}, k = {k}");
            }
        }
        assert_eq!(
            rational_series(&[q(0, 1)], &[q(1, 1)], 0).unwrap(),
            Vec::new()
        );
        assert_eq!(
            rational_series(&[q(0, 1)], &[q(1, 1)], -3).unwrap(),
            Vec::new()
        );
        assert_eq!(rational_series(&[], &[q(1, 1)], 3), Err(EMPTY));
        assert_eq!(
            rational_series(&[q(0, 1)], &[q(0, 1)], 3),
            Err(ZERO_CONSTANT)
        );
        assert_eq!(
            rational_series(&[q(1, 1)], &[q(1, 1)], 3),
            Err(NONZERO_CONSTANT)
        );
    }
}
