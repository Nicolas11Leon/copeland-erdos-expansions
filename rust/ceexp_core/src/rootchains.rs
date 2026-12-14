//! Interval-certified root carry chains and the expansions of quadratic units, as
//! `ceexp.experimental.rootchains`.
//!
//! [`root_chain`] is the loop of `certified_root_chain`: it brackets each fractional
//! root `{x^(1/m)}` between consecutive multiples of `2^-p`, carries the two endpoints
//! of the remainder interval through Model A (`r_k = {r_(k-1) + {x_k^(1/m)}}`) or
//! Model B (`r_k = {b r_(k-1) + {x_k^(1/m)}}`) at the same precisions as Python, and
//! returns the certified carries with the same `float` remainders. A step whose two
//! endpoints give different carries is refused; `ceexp` then runs its Python code,
//! which raises its own error.
//!
//! [`quad_unit_map`] is `_run_quad_map`: the continued-fraction, Engel, Pierce, Lüroth
//! and greedy Egyptian maps on `(a + b sqrt(d)) / c`, with the same exact floors and
//! ceilings of quadratic irrationals.

use crate::KernelError;
use crate::bigint::Int;

type Res<T> = Result<T, KernelError>;

const EMPTY: KernelError = KernelError::InvalidArgument("values must be non-empty");
const NEGATIVE: KernelError = KernelError::InvalidArgument("values must be non-negative");
const GUARD: KernelError = KernelError::InvalidArgument("guard_bits must be >= 16");
const ORDER: KernelError = KernelError::InvalidArgument("root_order must be >= 2");
const MODEL_A_BASE: KernelError = KernelError::InvalidArgument("model 'A' requires base == 1");
const MODEL_B_BASE: KernelError = KernelError::InvalidArgument("model 'B' requires base >= 2");
const AMBIGUOUS: KernelError = KernelError::InvalidArgument("ambiguous carry; increase guard_bits");
const DIV_ZERO: KernelError = KernelError::DivisionByZero("integer division or modulo by zero");
const NEGATIVE_ROOT: KernelError =
    KernelError::InvalidArgument("isqrt() argument must be nonnegative");

/// The carry rule of a root chain.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Model {
    /// `r_k = {r_(k-1) + {x_k^(1/m)}}`, carries in `{0, 1}` (base 1).
    A,
    /// `r_k = {b r_(k-1) + {x_k^(1/m)}}`, carries in `{0, ..., b}` (base `b >= 2`).
    B,
}

/// `(floor(n^(1/m)), exact)`, as `_iroot` for `n >= 0` and `m >= 2`.
fn iroot(n: &Int, m: u64) -> Res<(Int, bool)> {
    let r = n.iroot_floor(m).ok_or(NEGATIVE)?;
    let exact = r.checked_pow(m)? == *n;
    Ok((r, exact))
}

/// `(f_lo, f_hi)` with `f_lo / 2^p <= {x^(1/m)} <= f_hi / 2^p`, as `_root_frac_bounds`.
fn root_frac_bounds(x: &Int, m: u64, prec: u64) -> Res<(Int, Int)> {
    let (floor_root, exact) = iroot(x, m)?;
    if exact {
        return Ok((Int::ZERO, Int::ZERO));
    }
    let scaled = x.checked_shl(m.checked_mul(prec).ok_or(KernelError::TooLarge)?)?;
    let root = scaled.iroot_floor(m).ok_or(NEGATIVE)?;
    let f_lo = root - floor_root.checked_shl(prec)?;
    let f_hi = &f_lo + &Int::ONE;
    Ok((f_lo, f_hi))
}

/// `r / 2^p` as a `float`, as Python's `(r >> (p - 64)) / (1 << 64)` for `p >= 64` and
/// `r / (1 << p)` below, for `0 <= r < 2^p`.
///
/// Both Python divisions are correctly rounded. Here the integer is rounded to the
/// nearest `f64` (ties to even), and the scaling by a power of two is exact, so the
/// results agree.
fn unit_float(r: &Int, p: u64) -> Res<f64> {
    let (top, scale) = if p >= 64 {
        (r.shr_floor(p - 64), 64)
    } else {
        (r.clone(), p)
    };
    let top = top
        .to_u64()
        .ok_or(KernelError::InvalidArgument("remainder out of range"))?;
    // 2^-scale, built from its exponent bits (scale <= 64, far from the subnormals).
    let two_to_minus_scale = f64::from_bits((1023 - scale) << 52);
    Ok(top as f64 * two_to_minus_scale)
}

/// The precision of step `k` of a Model B chain of `n` values, as the list `precs` of
/// `certified_root_chain`.
struct Precisions {
    n: u64,
    guard: u64,
    /// `log2(b)` when `b` is a power of two.
    shift_per_step: Option<u64>,
    /// `(b^64).bit_length()` otherwise.
    b_bits_64: u64,
}

impl Precisions {
    fn new(n: u64, base: &Int, guard: u64) -> Res<Self> {
        let is_power_of_two = base.trailing_zeros() == Some(base.bit_length() - 1);
        Ok(if is_power_of_two {
            Precisions {
                n,
                guard,
                shift_per_step: Some(base.bit_length() - 1),
                b_bits_64: 0,
            }
        } else {
            Precisions {
                n,
                guard,
                shift_per_step: None,
                b_bits_64: base.checked_pow(64)?.bit_length(),
            }
        })
    }

    fn at(&self, k: u64) -> Res<u64> {
        let remaining = self.n - 1 - k;
        let bits = match self.shift_per_step {
            Some(shift) => remaining.checked_mul(shift),
            None => remaining
                .checked_mul(self.b_bits_64)
                .and_then(|v| v.checked_add(63))
                .map(|v| v / 64),
        };
        bits.and_then(|b| b.checked_add(self.guard))
            .ok_or(KernelError::TooLarge)
    }
}

// Interval-certified root remainder & carry chains, Model A & B (Leonian carry chains).
/// The certified carries and the remainder diagnostics of the `m`-th root chain of
/// `values`, as `certified_root_chain(values, base, model=..., guard_bits=...,
/// root_order=m)` before its summary statistics.
pub fn root_chain(
    values: &[Int],
    base: &Int,
    model: Model,
    guard_bits: u64,
    root_order: u64,
) -> Res<(Vec<Int>, Vec<f64>)> {
    if values.is_empty() {
        return Err(EMPTY);
    }
    if values.iter().any(Int::is_negative) {
        return Err(NEGATIVE);
    }
    if guard_bits < 16 {
        return Err(GUARD);
    }
    if root_order < 2 {
        return Err(ORDER);
    }
    let mut carries = Vec::new();
    let mut remainders = Vec::new();
    carries
        .try_reserve_exact(values.len())
        .map_err(|_| KernelError::Alloc)?;
    remainders
        .try_reserve_exact(values.len())
        .map_err(|_| KernelError::Alloc)?;
    let (mut r_lo, mut r_hi) = (Int::ZERO, Int::ZERO);
    match model {
        Model::A => {
            if *base != Int::ONE {
                return Err(MODEL_A_BASE);
            }
            let prec = guard_bits.max(128);
            let shift = Int::ONE.checked_shl(prec)?;
            for x in values {
                let (f_lo, f_hi) = root_frac_bounds(x, root_order, prec)?;
                let s_lo = r_lo + f_lo;
                let s_hi = r_hi + f_hi;
                let carry = s_lo >= shift;
                if carry != (s_hi >= shift) {
                    return Err(AMBIGUOUS);
                }
                (r_lo, r_hi) = if carry {
                    (s_lo - &shift, s_hi - &shift)
                } else {
                    (s_lo, s_hi)
                };
                carries.push(Int::from(u64::from(carry)));
                remainders.push(unit_float(&r_lo, prec)?);
            }
        }
        Model::B => {
            if *base < Int::from(2u64) {
                return Err(MODEL_B_BASE);
            }
            let n = values.len() as u64;
            let precs = Precisions::new(n, base, guard_bits)?;
            let mut prev_p = precs.at(0)?;
            for (k, x) in (0u64..).zip(values) {
                let p = precs.at(k)?;
                if k > 0 && p < prev_p {
                    let dshift = prev_p - p;
                    r_lo = r_lo.shr_floor(dshift);
                    r_hi = r_hi.shr_ceil(dshift);
                }
                prev_p = p;
                let (f_lo, f_hi) = root_frac_bounds(x, root_order, p)?;
                let s_lo = base.checked_mul(&r_lo)? + f_lo;
                let s_hi = base.checked_mul(&r_hi)? + f_hi;
                let carry = s_lo.shr_floor(p);
                if carry != s_hi.shr_floor(p) {
                    return Err(AMBIGUOUS);
                }
                let carried = carry.checked_shl(p)?;
                r_lo = s_lo - &carried;
                r_hi = s_hi - &carried;
                carries.push(carry);
                remainders.push(unit_float(&r_lo, p)?);
            }
        }
    }
    Ok((carries, remainders))
}

/// A map of `quadratic_unit_expansions`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum QuadMode {
    /// Regular continued fraction.
    ContinuedFraction,
    /// Engel expansion.
    Engel,
    /// Pierce expansion.
    Pierce,
    /// Lüroth expansion.
    Luroth,
    /// Greedy Egyptian fractions.
    GreedyEgyptian,
}

/// `(a, b, c) / g` with `c > 0` and `g = gcd(a, b, c)`, as `_reduce_quad`.
fn reduce_quad(a: Int, b: Int, c: Int) -> Res<(Int, Int, Int)> {
    let (a, b, c) = if c.is_negative() {
        (-a, -b, -c)
    } else {
        (a, b, c)
    };
    let g = a.gcd(&b).gcd(&c);
    if g.is_zero() {
        return Err(DIV_ZERO);
    }
    if g == Int::ONE {
        return Ok((a, b, c));
    }
    Ok((
        a.div_exact(&g).ok_or(DIV_ZERO)?,
        b.div_exact(&g).ok_or(DIV_ZERO)?,
        c.div_exact(&g).ok_or(DIV_ZERO)?,
    ))
}

/// `floor((a + b sqrt(d)) / c)`, as `_floor_quad`.
fn floor_quad(a: &Int, b: &Int, c: &Int, d: &Int) -> Res<Int> {
    let bbd = b.checked_mul(b)?.checked_mul(d)?;
    let s = bbd.isqrt().ok_or(NEGATIVE_ROOT)?;
    let num = if !b.is_negative() {
        a + &s
    } else if s.checked_mul(&s)? == bbd {
        a - &s
    } else {
        a - &s - Int::ONE
    };
    num.div_floor(c).ok_or(DIV_ZERO)
}

/// `ceil((a + b sqrt(d)) / c)`, as `_ceil_quad`.
fn ceil_quad(a: &Int, b: &Int, c: &Int, d: &Int) -> Res<Int> {
    let floor = floor_quad(a, b, c, d)?;
    if b.is_zero() {
        let (_, rem) = a.divmod_floor(c).ok_or(DIV_ZERO)?;
        if rem.is_zero() {
            return Ok(floor);
        }
    }
    Ok(floor + Int::ONE)
}

/// `c / (a + b sqrt(d))` as a reduced `(a', b', c')`, as `_inv_quad`.
fn inv_quad(a: &Int, b: &Int, c: &Int, d: &Int) -> Res<(Int, Int, Int)> {
    let den = a.checked_mul(a)? - b.checked_mul(b)?.checked_mul(d)?;
    let na = c.checked_mul(a)?;
    let nb = -c.checked_mul(b)?;
    if den.is_negative() {
        reduce_quad(-na, -nb, -den)
    } else {
        reduce_quad(na, nb, den)
    }
}

/// The first `steps` terms of `mode` on `(a + b sqrt(d)) / c`, as `_run_quad_map`.
pub fn quad_unit_map(
    mode: QuadMode,
    a: &Int,
    b: &Int,
    c: &Int,
    d: &Int,
    steps: u64,
) -> Res<Vec<Int>> {
    let mut terms = Vec::new();
    let (mut a, mut b, mut c) = (a.clone(), b.clone(), c.clone());
    if mode == QuadMode::ContinuedFraction {
        let a0 = floor_quad(&a, &b, &c, d)?;
        (a, b, c) = reduce_quad(a - a0.checked_mul(&c)?, b, c)?;
        terms.push(a0);
        for _ in 1..steps {
            let (na, nb, den) = inv_quad(&a, &b, &c, d)?;
            let t = floor_quad(&na, &nb, &den, d)?;
            (a, b, c) = reduce_quad(na - t.checked_mul(&den)?, nb, den)?;
            terms.push(t);
        }
        return Ok(terms);
    }
    for _ in 0..steps {
        let (na, nb, den) = inv_quad(&a, &b, &c, d)?;
        let t = if mode == QuadMode::Pierce {
            floor_quad(&na, &nb, &den, d)?
        } else {
            ceil_quad(&na, &nb, &den, d)?
        };
        (a, b, c) = match mode {
            QuadMode::Pierce => reduce_quad(&c - t.checked_mul(&a)?, -t.checked_mul(&b)?, c)?,
            QuadMode::Engel => reduce_quad(t.checked_mul(&a)? - &c, t.checked_mul(&b)?, c)?,
            QuadMode::Luroth => {
                let t1 = &t - &Int::ONE;
                reduce_quad(
                    t1.checked_mul(&(t.checked_mul(&a)? - &c))?,
                    t1.checked_mul(&t)?.checked_mul(&b)?,
                    c,
                )?
            }
            QuadMode::GreedyEgyptian => {
                let ct = c.checked_mul(&t)?;
                reduce_quad(t.checked_mul(&a)? - &c, t.checked_mul(&b)?, ct)?
            }
            QuadMode::ContinuedFraction => unreachable!("handled above"),
        };
        terms.push(t);
    }
    Ok(terms)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn int(v: i64) -> Int {
        Int::from(v)
    }

    /// Independent oracle: `floor(x^(1/m))` by bisection on exact powers.
    fn oracle_iroot(n: &Int, m: u64) -> Int {
        let (mut lo, mut hi) = (
            Int::ZERO,
            Int::ONE.checked_shl(n.bit_length() / m + 1).unwrap(),
        );
        while &hi - &lo > Int::ONE {
            let mid = (&lo + &hi).shr_floor(1);
            if mid.checked_pow(m).unwrap() <= *n {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        lo
    }

    /// Independent oracle for a chain: exact interval arithmetic on the scaled fractional
    /// parts, with the carry read off both endpoints (Model B at a fixed precision).
    fn oracle_chain_b(values: &[Int], base: &Int, m: u64, prec: u64) -> Vec<Int> {
        let one = Int::ONE.checked_shl(prec).unwrap();
        let (mut lo, mut hi) = (Int::ZERO, Int::ZERO);
        let mut out = Vec::new();
        for x in values {
            let r = oracle_iroot(x, m);
            let (f_lo, f_hi) = if r.checked_pow(m).unwrap() == *x {
                (Int::ZERO, Int::ZERO)
            } else {
                let s = oracle_iroot(&x.checked_shl(m * prec).unwrap(), m);
                let f = s - r.checked_shl(prec).unwrap();
                let g = &f + &Int::ONE;
                (f, g)
            };
            let s_lo = base.checked_mul(&lo).unwrap() + f_lo;
            let s_hi = base.checked_mul(&hi).unwrap() + f_hi;
            let c = s_lo.div_floor(&one).unwrap();
            assert_eq!(c, s_hi.div_floor(&one).unwrap(), "oracle carry ambiguous");
            lo = s_lo - c.checked_mul(&one).unwrap();
            hi = s_hi - c.checked_mul(&one).unwrap();
            out.push(c);
        }
        out
    }

    fn primes(count: usize) -> Vec<Int> {
        let mut out = Vec::new();
        let mut n = 2i64;
        while out.len() < count {
            if (2..).take_while(|d| d * d <= n).all(|d| n % d != 0) {
                out.push(int(n));
            }
            n += 1;
        }
        out
    }

    #[test]
    fn model_b_carries_match_a_fixed_precision_oracle() {
        let values = primes(120);
        for (base, m) in [(2i64, 2u64), (3, 2), (10, 3), (2, 5)] {
            let base = int(base);
            let (carries, remainders) = root_chain(&values, &base, Model::B, 96, m).unwrap();
            // A fixed precision far above the chain's shrinking schedule.
            let want = oracle_chain_b(&values, &base, m, 1_200);
            assert_eq!(carries, want, "base {base}, m = {m}");
            assert!(remainders.iter().all(|r| (0.0..1.0).contains(r)));
        }
    }

    #[test]
    fn model_a_carries_match_the_oracle_and_perfect_powers_carry_nothing() {
        let mut values = primes(60);
        values.extend([int(0), int(1), int(64), int(81), int(1_000_000)]);
        for m in [2u64, 3] {
            let (carries, _) = root_chain(&values, &Int::ONE, Model::A, 96, m).unwrap();
            // Model A is Model B with b = 1 at one precision.
            let want = oracle_chain_b(&values, &Int::ONE, m, 1_000);
            assert_eq!(carries, want, "m = {m}");
        }
        let (carries, remainders) =
            root_chain(&[int(4), int(9), int(16)], &Int::ONE, Model::A, 96, 2).unwrap();
        assert_eq!(carries, vec![Int::ZERO; 3]);
        assert_eq!(remainders, vec![0.0; 3]);
    }

    #[test]
    fn remainder_floats_round_like_python() {
        // 2^64 - 1 at precision 64 rounds up to 1.0 in Python: (2**64 - 1) / 2**64.
        let r = Int::ONE.checked_shl(64).unwrap() - Int::ONE;
        assert_eq!(unit_float(&r, 64).unwrap(), 1.0);
        // 2^53 + 1 over 2^64: the tie rounds to even, as Python's int / int.
        let r = Int::ONE.checked_shl(53).unwrap() + Int::ONE;
        assert_eq!(
            unit_float(&r, 64).unwrap(),
            (1u64 << 53) as f64 / 18_446_744_073_709_551_616.0
        );
        // Below 64 bits of precision the remainder is divided directly.
        assert_eq!(unit_float(&int(3), 2).unwrap(), 0.75);
        assert_eq!(unit_float(&int(5), 3).unwrap(), 0.625);
    }

    #[test]
    fn invalid_chains_are_refused() {
        let v = [int(2), int(3)];
        assert_eq!(root_chain(&[], &int(2), Model::B, 96, 2), Err(EMPTY));
        assert_eq!(
            root_chain(&[int(-1)], &int(2), Model::B, 96, 2),
            Err(NEGATIVE)
        );
        assert_eq!(root_chain(&v, &int(2), Model::B, 15, 2), Err(GUARD));
        assert_eq!(root_chain(&v, &int(2), Model::B, 96, 1), Err(ORDER));
        assert_eq!(root_chain(&v, &int(2), Model::A, 96, 2), Err(MODEL_A_BASE));
        assert_eq!(root_chain(&v, &int(1), Model::B, 96, 2), Err(MODEL_B_BASE));
    }

    /// The expansions of the quadratic unit t = (C - sqrt(C^2 - 4)) / 2 against their
    /// closed forms: the continued fraction [0; C - 1, 1, C - 2, 1, C - 2, ...], the Engel
    /// terms C_k with C_(k+1) = C_k^2 - 2, the Pierce terms D_k - 1, D_k + 1 with
    /// D_(k+1) = D_k^3 - 3 D_k (Paper 6, Theorem 2.1), and for C = 3 the greedy Egyptian
    /// denominators F_(2^k), k >= 2 (Millin's series).
    #[test]
    fn quadratic_unit_prefixes_match_their_closed_forms() {
        for c_trace in [3i64, 4, 5, 7, 10, 100] {
            let (a, b, c, d) = (int(c_trace), int(-1), int(2), int(c_trace * c_trace - 4));
            let run = |mode, steps| quad_unit_map(mode, &a, &b, &c, &d, steps).unwrap();
            let mut cf = vec![int(0), int(c_trace - 1)];
            while cf.len() < 9 {
                cf.extend([int(1), int(c_trace - 2)]);
            }
            cf.truncate(9);
            assert_eq!(run(QuadMode::ContinuedFraction, 9), cf, "C = {c_trace}");
            let mut engel = vec![int(c_trace)];
            let mut pierce = Vec::new();
            let mut trace = int(c_trace);
            for _ in 0..3 {
                let last = engel.last().unwrap().clone();
                engel.push(last.checked_mul(&last).unwrap() - int(2));
                pierce.extend([&trace - &Int::ONE, &trace + &Int::ONE]);
                trace = trace.checked_pow(3).unwrap() - int(3).checked_mul(&trace).unwrap();
            }
            assert_eq!(run(QuadMode::Engel, 4), engel, "C = {c_trace}");
            assert_eq!(run(QuadMode::Pierce, 6), pierce, "C = {c_trace}");
        }
        let (a, b, c, d) = (int(3), int(-1), int(2), int(5));
        let mut fib = vec![Int::ZERO, Int::ONE];
        while fib.len() <= 128 {
            let next = &fib[fib.len() - 1] + &fib[fib.len() - 2];
            fib.push(next);
        }
        let want: Vec<Int> = [4usize, 8, 16, 32, 64, 128]
            .iter()
            .map(|&i| fib[i].clone())
            .collect();
        assert_eq!(
            quad_unit_map(QuadMode::GreedyEgyptian, &a, &b, &c, &d, 6).unwrap(),
            want
        );
        // The Lüroth digits of 1/phi^2, as ceexp computes them.
        assert_eq!(
            quad_unit_map(QuadMode::Luroth, &a, &b, &c, &d, 6).unwrap(),
            [3, 4, 2, 322, 323, 322].map(int).to_vec()
        );
        assert_eq!(reduce_quad(Int::ZERO, Int::ZERO, Int::ZERO), Err(DIV_ZERO));
    }

    #[test]
    fn floors_of_quadratic_irrationals_match_squaring() {
        // floor((a + b sqrt(d)) / c) = k iff k <= x < k + 1, decided by exact squaring.
        for d in [2i64, 3, 5, 7, 10, 12] {
            for a in -12i64..=12 {
                for b in -5i64..=5 {
                    for c in 1i64..=6 {
                        let k = floor_quad(&int(a), &int(b), &int(c), &int(d)).unwrap();
                        let k = k.to_i64().unwrap();
                        // k c - a <= b sqrt(d) < (k + 1) c - a
                        let le = |lhs: i64| {
                            // lhs <= b sqrt(d)
                            if b >= 0 {
                                lhs <= 0 || lhs * lhs <= b * b * d
                            } else {
                                lhs < 0 && lhs * lhs >= b * b * d
                            }
                        };
                        assert!(le(k * c - a), "floor({a} + {b} sqrt {d}) / {c} = {k}");
                        assert!(
                            !le((k + 1) * c - a),
                            "floor({a} + {b} sqrt {d}) / {c} = {k}"
                        );
                    }
                }
            }
        }
    }
}
