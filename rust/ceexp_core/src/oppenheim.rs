//! Oppenheim expansions, as the integer loops of `ceexp.oppenheim`.
//!
//! An Oppenheim expansion of `x` in `(0, 1]` has terms `a_k = ceil(1 / x_k)` (or the
//! closed-cylinder digit 2 at `x = 1`, when the scheme's unit term is 2) and
//! `x_{k+1} = (a_k x_k - 1) h(a_k) / g(a_k)`. Python accepts any positive `h` and `g`;
//! the kernels here take `h` and `g` built from `1`, `a`, `a - 1` and `a + 1`, which
//! covers the Engel, Lüroth, Sylvester and Cantor-product schemes of
//! `ceexp.oppenheim`. Both loops follow their Python twins step by step, including the
//! outward rounding of the interval certifier, so they return the same terms.
//!
//! A scheme that violates `0 < h(a) / g(a) <= a - 1`, a periodic orbit of an exact
//! rational without `max_terms`, and arguments outside `(0, 1]` give
//! [`KernelError::InvalidArgument`]; `ceexp` then runs its Python code, which raises its
//! own error message.

use std::collections::HashSet;

use crate::KernelError;
use crate::bigint::Int;

type Res<T> = Result<T, KernelError>;

const DIV_ZERO: KernelError = KernelError::DivisionByZero("integer division or modulo by zero");
const NOT_POSITIVE: KernelError =
    KernelError::InvalidArgument("Oppenheim scheme values must be positive");
const BOUND: KernelError =
    KernelError::InvalidArgument("Oppenheim scheme violates h(a)/g(a) <= a - 1");
const PERIODIC: KernelError =
    KernelError::InvalidArgument("the expansion of this exact rational is periodic");
const UNIT_TERM: KernelError = KernelError::InvalidArgument("unit_term must be 1 or 2");
const DOMAIN: KernelError = KernelError::InvalidArgument("Oppenheim kernels need 0 < x <= 1");

/// A parameter function of an Oppenheim scheme.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Factor {
    /// `1`
    One,
    /// `a`
    A,
    /// `a - 1`
    AMinusOne,
    /// `a + 1`
    APlusOne,
}

impl Factor {
    fn at(self, a: &Int) -> Int {
        match self {
            Factor::One => Int::ONE,
            Factor::A => a.clone(),
            Factor::AMinusOne => a - &Int::ONE,
            Factor::APlusOne => a + &Int::ONE,
        }
    }
}

/// The parameters `h` and `g` and the term at `x = 1` (1 or 2) of a scheme.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Scheme {
    /// Numerator multiplier `h(a)`.
    pub h: Factor,
    /// Denominator multiplier `g(a)`.
    pub g: Factor,
    /// Term at `x = 1`: 1 ends the expansion, 2 is the Lüroth closed cylinder.
    pub unit_term: u8,
}

impl Scheme {
    fn check(&self) -> Res<()> {
        if self.unit_term == 1 || self.unit_term == 2 {
            Ok(())
        } else {
            Err(UNIT_TERM)
        }
    }

    /// `h(a) / g(a)` in lowest terms, as `_eval_scheme_ratio`.
    fn ratio(&self, a: &Int) -> Res<(Int, Int)> {
        let num = self.h.at(a);
        let den = self.g.at(a);
        if !num.is_positive() || !den.is_positive() {
            return Err(NOT_POSITIVE);
        }
        if *a >= Int::from(2u64) && num > (a - &Int::ONE).checked_mul(&den)? {
            return Err(BOUND);
        }
        let divisor = num.gcd(&den);
        Ok((
            num.div_exact(&divisor).ok_or(DIV_ZERO)?,
            den.div_exact(&divisor).ok_or(DIV_ZERO)?,
        ))
    }
}

fn mul(a: &Int, b: &Int) -> Res<Int> {
    a.checked_mul(b).map_err(KernelError::from)
}

fn has_room(out: &[Int], max_terms: Option<usize>) -> bool {
    max_terms.is_none_or(|m| out.len() < m)
}

/// `(a, a * n - d)` with `a = ceil(d / n)`, as `_ceil_div_rem` for `n > 0`.
fn ceil_div_rem(d: &Int, n: &Int) -> Res<(Int, Int)> {
    let (q, r) = d.divmod_floor(n).ok_or(DIV_ZERO)?;
    if r.is_zero() {
        Ok((q, Int::ZERO))
    } else {
        Ok((q + Int::ONE, n - &r))
    }
}

/// The largest `k` with `2^k (d - lo) <= d`, as `_luroth_unit_endpoint_count`.
fn unit_endpoint_count(lo: &Int, d: &Int) -> Res<u64> {
    let delta = d - lo;
    let mut k = d
        .bit_length()
        .checked_sub(delta.bit_length())
        .ok_or(KernelError::InvalidArgument("lo must not exceed d"))?;
    if delta.checked_shl(k)? > *d {
        k -= 1;
    }
    Ok(k)
}

/// The exact Oppenheim expansion of `num / den` in `(0, 1]` (in lowest terms, as
/// `Fraction` gives it), as the loop of `oppenheim_expansion`.
///
/// Python divides the next state by its gcd at every step. When `g = 1` the ratio
/// `h(a) / g(a)` is an integer, so the denominator never changes and the kernel keeps
/// it, unreduced: `ceil(den / num)`, `num == den` and a zero remainder do not depend on
/// a common factor, and with a fixed denominator the numerator alone identifies the
/// state, so the terms and the detection of a periodic orbit are those of Python.
pub fn oppenheim_expansion(
    num: &Int,
    den: &Int,
    max_terms: Option<usize>,
    scheme: Scheme,
) -> Res<Vec<Int>> {
    scheme.check()?;
    if !num.is_positive() || !den.is_positive() || num > den {
        return Err(DOMAIN);
    }
    let mut num = num.clone();
    let mut den = den.clone();
    let mut seen: Option<HashSet<(Int, Int)>> = max_terms.is_none().then(HashSet::new);
    let mut out: Vec<Int> = Vec::new();
    while num.is_positive() && has_room(&out, max_terms) {
        if let Some(seen) = seen.as_mut() {
            if !seen.insert((num.clone(), den.clone())) {
                return Err(PERIODIC);
            }
        }
        let (a, rem) = if num == den {
            if scheme.unit_term == 1 {
                out.push(Int::ONE);
                break;
            }
            (Int::from(2u64), den.clone())
        } else {
            ceil_div_rem(&den, &num)?
        };
        let (r_num, r_den) = scheme.ratio(&a)?;
        out.push(a);
        if rem.is_zero() {
            break;
        }
        let num_next = mul(&rem, &r_num)?;
        if scheme.g == Factor::One {
            num = num_next;
            continue;
        }
        let den_next = mul(&den, &r_den)?;
        let g = num_next.gcd(&den_next);
        num = num_next.div_exact(&g).ok_or(DIV_ZERO)?;
        den = den_next.div_exact(&g).ok_or(DIV_ZERO)?;
    }
    Ok(out)
}

/// The longest common Oppenheim prefix of `[lo/den, hi/den]` with `0 < lo < hi <= den`,
/// as the loop of `oppenheim_interval_certifier`.
pub fn oppenheim_interval_certifier(
    lo: &Int,
    hi: &Int,
    den: &Int,
    max_terms: Option<usize>,
    scheme: Scheme,
) -> Res<Vec<Int>> {
    scheme.check()?;
    if !lo.is_positive() || lo >= hi || hi > den {
        return Err(DOMAIN);
    }
    let two = Int::from(2u64);
    let (mut lo_v, mut hi_v, mut den_v) = (lo.clone(), hi.clone(), den.clone());
    let mut out: Vec<Int> = Vec::new();
    while lo_v.is_positive() && hi_v > lo_v && has_room(&out, max_terms) {
        if hi_v == den_v {
            if scheme.unit_term == 1 {
                break;
            }
            if mul(&two, &lo_v)? < den_v {
                break;
            }
            let (r_num, r_den) = scheme.ratio(&two)?;
            if r_num == r_den {
                let mut k = unit_endpoint_count(&lo_v, &den_v)?;
                if let Some(m) = max_terms {
                    k = k.min((m - out.len()) as u64);
                }
                out.extend(std::iter::repeat_n(two.clone(), k as usize));
                break;
            }
            out.push(two.clone());
            lo_v = mul(&(&mul(&two, &lo_v)? - &den_v), &r_num)?;
            hi_v = mul(&den_v, &r_num)?;
            den_v = mul(&den_v, &r_den)?;
        } else {
            let (a, lo_rem) = ceil_div_rem(&den_v, &lo_v)?;
            if mul(&(&a - &Int::ONE), &hi_v)? >= den_v {
                break;
            }
            let (r_num, r_den) = scheme.ratio(&a)?;
            let hi_rem = &lo_rem + &mul(&a, &(&hi_v - &lo_v))?;
            out.push(a);
            if lo_rem.is_zero() {
                break;
            }
            if r_num == Int::ONE && r_den == Int::ONE {
                lo_v = lo_rem;
                hi_v = hi_rem;
            } else {
                lo_v = mul(&lo_rem, &r_num)?;
                hi_v = mul(&hi_rem, &r_num)?;
                den_v = mul(&den_v, &r_den)?;
                if r_den != Int::ONE && den_v.bit_length() <= 2048 {
                    let g = lo_v.gcd(&hi_v).gcd(&den_v);
                    if g > Int::ONE {
                        lo_v = lo_v.div_exact(&g).ok_or(DIV_ZERO)?;
                        hi_v = hi_v.div_exact(&g).ok_or(DIV_ZERO)?;
                        den_v = den_v.div_exact(&g).ok_or(DIV_ZERO)?;
                    }
                }
            }
        }
        let w = (&hi_v - &lo_v).bit_length();
        let d_bits = den_v.bit_length();
        if w > 128 && d_bits > 256 {
            let s = (w - 96).min(d_bits - 128);
            if lo_v.shr_floor(s) > Int::ONE {
                let was_le_one = hi_v <= den_v;
                lo_v = lo_v.shr_floor(s) - Int::ONE;
                hi_v = hi_v.shr_ceil(s);
                den_v = den_v.shr_floor(s);
                if was_le_one && hi_v > den_v {
                    hi_v = den_v.clone();
                }
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn int(v: u64) -> Int {
        Int::from(v)
    }

    const ENGEL: Scheme = Scheme {
        h: Factor::One,
        g: Factor::One,
        unit_term: 1,
    };
    const LUROTH: Scheme = Scheme {
        h: Factor::AMinusOne,
        g: Factor::One,
        unit_term: 2,
    };
    const SYLVESTER: Scheme = Scheme {
        h: Factor::One,
        g: Factor::A,
        unit_term: 1,
    };
    const CANTOR: Scheme = Scheme {
        h: Factor::One,
        g: Factor::APlusOne,
        unit_term: 1,
    };

    /// Independent oracle: the exact Oppenheim map on a rational, with `(n, d)` pairs.
    fn point_oracle(mut n: Int, mut d: Int, max_terms: usize, scheme: Scheme) -> Vec<Int> {
        let mut out = Vec::new();
        while n.is_positive() && out.len() < max_terms {
            let a = if n == d {
                if scheme.unit_term == 1 {
                    out.push(Int::ONE);
                    break;
                }
                int(2)
            } else {
                d.div_ceil(&n).unwrap()
            };
            // x' = (a x - 1) h / g, kept unreduced.
            let h = scheme.h.at(&a);
            let g = scheme.g.at(&a);
            n = mul(&(&mul(&a, &n).unwrap() - &d), &h).unwrap();
            d = mul(&d, &g).unwrap();
            out.push(a);
        }
        out
    }

    #[test]
    fn point_expansions_match_the_oracle() {
        for scheme in [ENGEL, LUROTH, SYLVESTER, CANTOR] {
            for d in 2u64..60 {
                for n in 1..=d {
                    let g = int(n).gcd(&int(d));
                    let (nn, dd) = (int(n).div_exact(&g).unwrap(), int(d).div_exact(&g).unwrap());
                    let got = oppenheim_expansion(&nn, &dd, Some(12), scheme).unwrap();
                    assert_eq!(got, point_oracle(nn, dd, 12, scheme), "{scheme:?} {n}/{d}");
                }
            }
        }
        // 3/7 = 1/3 + 1/11 + 1/231: the Sylvester expansion ends after three terms.
        let got = oppenheim_expansion(&int(3), &int(7), None, SYLVESTER).unwrap();
        assert_eq!(got, vec![int(3), int(11), int(231)]);
    }

    #[test]
    fn a_common_factor_does_not_change_the_terms() {
        // With g = 1 the denominator is kept unreduced; the terms are those of the
        // reduced fraction, and a periodic orbit is still found.
        for scheme in [ENGEL, LUROTH] {
            for d in 2u64..90 {
                for n in 1..=d {
                    let k = int(6);
                    let scaled = oppenheim_expansion(
                        &mul(&int(n), &k).unwrap(),
                        &mul(&int(d), &k).unwrap(),
                        Some(30),
                        scheme,
                    );
                    let g = int(n).gcd(&int(d));
                    let (nn, dd) = (int(n).div_exact(&g).unwrap(), int(d).div_exact(&g).unwrap());
                    assert_eq!(
                        scaled.unwrap(),
                        point_oracle(nn.clone(), dd.clone(), 30, scheme)
                    );
                    let full = oppenheim_expansion(&nn, &dd, None, scheme);
                    let looped = full.as_ref().err() == Some(&PERIODIC);
                    assert!(looped || full.unwrap() == point_oracle(nn, dd, 10_000, scheme));
                }
            }
        }
        // 1/3 under Lüroth: 1/3 -> (3/3 - 1) * 2 = 0, so [3]; 2/5 has digit 3 and
        // 2 (6/5 - 1) = 2/5 again: periodic.
        assert_eq!(
            oppenheim_expansion(&int(1), &int(3), None, LUROTH),
            Ok(vec![int(3)])
        );
        assert_eq!(
            oppenheim_expansion(&int(2), &int(5), None, LUROTH),
            Err(PERIODIC)
        );
    }

    #[test]
    fn periodic_orbits_and_bad_schemes_are_refused() {
        // x = 1 under Lüroth keeps digit 2 for ever.
        assert_eq!(
            oppenheim_expansion(&int(1), &int(1), None, LUROTH),
            Err(PERIODIC)
        );
        let got = oppenheim_expansion(&int(1), &int(1), Some(5), LUROTH).unwrap();
        assert_eq!(got, vec![int(2); 5]);
        let bad = Scheme {
            h: Factor::APlusOne,
            g: Factor::One,
            unit_term: 1,
        };
        assert_eq!(oppenheim_expansion(&int(2), &int(7), None, bad), Err(BOUND));
        let zero = Scheme {
            h: Factor::AMinusOne,
            g: Factor::One,
            unit_term: 1,
        };
        assert_eq!(
            oppenheim_expansion(&int(1), &int(1), None, zero),
            Ok(vec![Int::ONE])
        );
        let wrong = Scheme {
            h: Factor::One,
            g: Factor::One,
            unit_term: 3,
        };
        assert_eq!(
            oppenheim_expansion(&int(1), &int(2), None, wrong),
            Err(UNIT_TERM)
        );
    }

    #[test]
    fn interval_terms_are_shared_by_both_endpoints() {
        for scheme in [ENGEL, LUROTH, SYLVESTER, CANTOR] {
            for d in 3u64..80 {
                for lo in 1..d {
                    for hi in [lo + 1, d.min(lo + 3), d] {
                        if hi <= lo {
                            continue;
                        }
                        let got =
                            oppenheim_interval_certifier(&int(lo), &int(hi), &int(d), None, scheme)
                                .unwrap();
                        let a = point_oracle(int(lo), int(d), 40, scheme);
                        let b = point_oracle(int(hi), int(d), 40, scheme);
                        assert!(
                            a.starts_with(&got) && b.starts_with(&got),
                            "{scheme:?} [{lo}, {hi}]/{d}"
                        );
                    }
                }
            }
        }
    }
}
