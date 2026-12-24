//! Straight-line programs of balls (#443).
//!
//! `NLPReal.digits` of `ceexp` writes the DAG of an expression as a [`Program`]: its operations in
//! topological order, each on the values of earlier ones, over rational leaves and the constants
//! π, e and ln 2. [`Program::eval`] evaluates them on [`Ball`]s at one working precision, with one
//! midpoint per value instead of the two endpoints of a `BinInterval`, and in one call instead of
//! one per operation; each value is dropped after the last operation that reads it.
//! [`Program::eval_interval`] converts the result to the least `BinInterval` at a given scale that
//! holds it (#441), from which `ceexp` certifies the digits as from its own intervals.
//!
//! Every operation is that of [`Ball`], so the result encloses the exact value of the expression.
//! A domain error (a root or a logarithm of a ball that reaches zero, a quotient by a ball that
//! holds it) is a [`KernelError`], on which `ceexp` evaluates the expression its own way, as before
//! 4.2.0: the errors that a caller sees are always those of that path.
//!
//! [`Program::eval_checked`] also says whether every operation is *conditioned*. The intervals of
//! `ceexp` 4.1.0 ask each operand for `E` bits more than they need: 4 for a sum, 16 for a root, 32
//! for a quotient or an elementary function, `bitlen(n) + 24` for `x^n`, and for a product as many
//! as the magnitudes of its operands. An operation is conditioned when its derivative, bounded
//! from the balls, magnifies the width of an operand by at most `2^(E - 2)`. If every one is, the
//! interval of every node at any precision `b` is at most 4 units of `2^-b` wide (each node adds
//! at most 2 units of rounding to a quarter of what its operands bring), so the last precision of
//! `NLPReal.digits`, 96 bits or more past the first, certifies whatever digits the balls certify
//! with a margin of their own width. A root or a logarithm of a tiny value, a quotient by one, or a
//! large exponential of an inexact value is not conditioned: there the intervals of 4.1.0 lose
//! bits that the balls keep, and `ceexp` takes their path, so that `digits` returns, or raises,
//! what it did. An operand that is an integer leaf is exact in those intervals at every precision,
//! so its derivative magnifies nothing: `exp(100)` is conditioned. (A dyadic leaf such as `2^-40`
//! is exact only at 40 bits or more, so it counts as inexact.)

use crate::KernelError;
use crate::ball::{Ball, Mag};
use crate::bigint::Int;
use crate::bin_interval::BinInterval;
use crate::exact_interval::Rational;

/// An operation of a [`Program`]; its operands are indices of earlier operations.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op {
    /// The rational of this index among the leaves of the program.
    Leaf(usize),
    /// π.
    Pi,
    /// e.
    E,
    /// ln 2.
    Ln2,
    /// `-x`.
    Neg(usize),
    /// `|x|`.
    Abs(usize),
    /// `x + y`.
    Add(usize, usize),
    /// `x - y`.
    Sub(usize, usize),
    /// `x y`.
    Mul(usize, usize),
    /// `x / y`.
    Div(usize, usize),
    /// `x^n` for an integer `n`, `1 / x^|n|` below zero.
    PowInt(usize, i64),
    /// The square root of `x`.
    Sqrt(usize),
    /// The `n`-th root, `n >= 2`, of `x`.
    Root(usize, u64),
    /// `exp(x)`.
    Exp(usize),
    /// `ln(x)`.
    Ln(usize),
    /// `sin(x)`.
    Sin(usize),
    /// `cos(x)`.
    Cos(usize),
    /// `tan(x)`.
    Tan(usize),
    /// `atan(x)`.
    Atan(usize),
    /// `x^y = exp(y ln x)`, for `x > 0`.
    PowReal(usize, usize),
}

impl Op {
    /// The operation of the code `code` on `a` and `b`, as the native module of `ceexp` receives
    /// it: 0 a leaf (`a` its index), 1 to 3 π, e and ln 2, 4 and 5 `-a` and `|a|`, 6 to 9 the four
    /// operations of `a` and `b`, 10 `a^b` for an integer `b`, 11 and 12 the square root and the
    /// `b`-th root of `a`, 13 to 18 `exp`, `ln`, `sin`, `cos`, `tan` and `atan` of `a`, and 19
    /// `a^b` for a real `b`. Unused operands are ignored.
    pub fn from_code(code: u8, a: i64, b: i64) -> Result<Op, KernelError> {
        let index = |v: i64| {
            usize::try_from(v).map_err(|_| KernelError::InvalidArgument("negative operand index"))
        };
        Ok(match code {
            0 => Op::Leaf(index(a)?),
            1 => Op::Pi,
            2 => Op::E,
            3 => Op::Ln2,
            4 => Op::Neg(index(a)?),
            5 => Op::Abs(index(a)?),
            6 => Op::Add(index(a)?, index(b)?),
            7 => Op::Sub(index(a)?, index(b)?),
            8 => Op::Mul(index(a)?, index(b)?),
            9 => Op::Div(index(a)?, index(b)?),
            10 => Op::PowInt(index(a)?, b),
            11 => Op::Sqrt(index(a)?),
            12 => Op::Root(
                index(a)?,
                u64::try_from(b)
                    .map_err(|_| KernelError::InvalidArgument("negative root degree"))?,
            ),
            13 => Op::Exp(index(a)?),
            14 => Op::Ln(index(a)?),
            15 => Op::Sin(index(a)?),
            16 => Op::Cos(index(a)?),
            17 => Op::Tan(index(a)?),
            18 => Op::Atan(index(a)?),
            19 => Op::PowReal(index(a)?, index(b)?),
            _ => return Err(KernelError::InvalidArgument("unknown operation code")),
        })
    }

    /// The operands of the operation, those of a leaf or a constant being none.
    fn operands(self) -> [Option<usize>; 2] {
        match self {
            Op::Leaf(_) | Op::Pi | Op::E | Op::Ln2 => [None, None],
            Op::Neg(x)
            | Op::Abs(x)
            | Op::PowInt(x, _)
            | Op::Sqrt(x)
            | Op::Root(x, _)
            | Op::Exp(x)
            | Op::Ln(x)
            | Op::Sin(x)
            | Op::Cos(x)
            | Op::Tan(x)
            | Op::Atan(x) => [Some(x), None],
            Op::Add(x, y) | Op::Sub(x, y) | Op::Mul(x, y) | Op::Div(x, y) | Op::PowReal(x, y) => {
                [Some(x), Some(y)]
            }
        }
    }
}

/// A straight-line program of balls: operations in topological order over rational leaves.
#[derive(Clone, Debug)]
pub struct Program {
    ops: Vec<Op>,
    leaves: Vec<Rational>,
    /// For each operation, the last operation that reads its value (its own index if none does).
    last_use: Vec<usize>,
}

impl Program {
    /// The program of `ops` over `leaves`: every operand must name an earlier operation, every
    /// leaf one of `leaves`, and every root have a degree of 2 or more.
    pub fn new(ops: Vec<Op>, leaves: Vec<Rational>) -> Result<Self, KernelError> {
        if ops.is_empty() {
            return Err(KernelError::InvalidArgument("empty program"));
        }
        let mut last_use: Vec<usize> = (0..ops.len()).collect();
        for (i, op) in ops.iter().enumerate() {
            match *op {
                Op::Leaf(j) if j >= leaves.len() => {
                    return Err(KernelError::InvalidArgument("leaf index out of range"));
                }
                Op::Root(_, n) if n < 2 => {
                    return Err(KernelError::InvalidArgument("root of degree below 2"));
                }
                _ => {}
            }
            for x in op.operands().into_iter().flatten() {
                if x >= i {
                    return Err(KernelError::InvalidArgument(
                        "operand of an operation not earlier in the program",
                    ));
                }
                last_use[x] = i;
            }
        }
        Ok(Self {
            ops,
            leaves,
            last_use,
        })
    }

    /// The number of operations, leaves and constants included.
    pub fn len(&self) -> usize {
        self.ops.len()
    }

    /// Always false: a program has one operation at least.
    pub fn is_empty(&self) -> bool {
        self.ops.is_empty()
    }

    /// A ball that holds the value of the last operation, every operation evaluated at `prec` bits.
    pub fn eval(&self, prec: u64) -> Result<Ball, KernelError> {
        Ok(self.eval_checked(prec)?.0)
    }

    /// [`Program::eval`], and whether every operation is conditioned (see the module).
    pub fn eval_checked(&self, prec: u64) -> Result<(Ball, bool), KernelError> {
        // The operations that are integer leaves, exact in the intervals at every precision.
        let exact: Vec<bool> = self
            .ops
            .iter()
            .map(|op| matches!(*op, Op::Leaf(j) if self.leaves[j].denom() == &Int::ONE))
            .collect();
        let mut conditioned_all = true;
        let mut values: Vec<Option<Ball>> = vec![None; self.ops.len()];
        for (i, &op) in self.ops.iter().enumerate() {
            let get = |j: usize| -> Result<&Ball, KernelError> {
                values[j].as_ref().ok_or(KernelError::InvalidArgument(
                    "operand read after its last use",
                ))
            };
            let value = match op {
                Op::Leaf(j) => Ball::from_rational(&self.leaves[j], prec)?,
                Op::Pi => Ball::pi(prec)?,
                Op::E => Ball::e(prec)?,
                Op::Ln2 => Ball::ln2(prec)?,
                Op::Neg(x) => get(x)?.neg(),
                Op::Abs(x) => get(x)?.abs()?,
                Op::Add(x, y) => get(x)?.add(get(y)?, prec)?,
                Op::Sub(x, y) => get(x)?.sub(get(y)?, prec)?,
                Op::Mul(x, y) if x == y => get(x)?.sqr(prec)?,
                Op::Mul(x, y) => get(x)?.mul(get(y)?, prec)?,
                Op::Div(x, y) => get(x)?.div(get(y)?, prec)?,
                Op::PowInt(x, n) => get(x)?.pow_int(n, prec)?,
                Op::Sqrt(x) => get(x)?.sqrt(prec)?,
                Op::Root(x, n) => get(x)?.nth_root(n, prec)?,
                Op::Exp(x) => get(x)?.exp(prec)?,
                Op::Ln(x) => get(x)?.ln(prec)?,
                Op::Sin(x) => get(x)?.sin(prec)?,
                Op::Cos(x) => get(x)?.cos(prec)?,
                Op::Tan(x) => get(x)?.tan(prec)?,
                Op::Atan(x) => get(x)?.atan(prec)?,
                Op::PowReal(x, y) => {
                    let work = prec.saturating_add(32);
                    get(y)?.mul(&get(x)?.ln(work)?, work)?.exp(prec)?
                }
            };
            if conditioned_all {
                let [x, y] = op.operands();
                let operand =
                    |j: Option<usize>| j.and_then(|j| values[j].as_ref().map(|v| (v, exact[j])));
                conditioned_all = conditioned(op, operand(x), operand(y), &value);
            }
            values[i] = Some(value);
            for x in op.operands().into_iter().flatten() {
                if self.last_use[x] == i {
                    values[x] = None;
                }
            }
        }
        let value = values
            .pop()
            .flatten()
            .ok_or(KernelError::InvalidArgument("empty program"))?;
        Ok((value, conditioned_all))
    }

    /// The least `BinInterval` at scale `2^bits` that holds [`Program::eval`] at `prec` bits.
    pub fn eval_interval(&self, prec: u64, bits: u64) -> Result<BinInterval, KernelError> {
        self.eval(prec)?.to_bin_interval(bits)
    }

    /// [`Program::eval_interval`], and whether every operation is conditioned (see the module).
    pub fn eval_interval_checked(
        &self,
        prec: u64,
        bits: u64,
    ) -> Result<(BinInterval, bool), KernelError> {
        let (value, conditioned) = self.eval_checked(prec)?;
        Ok((value.to_bin_interval(bits)?, conditioned))
    }
}

/// An upper bound of `|v|` over the ball `v`.
fn mag_hi(v: &Ball) -> Option<Mag> {
    Mag::from_int_abs_ceil(&v.mid, v.exp)
        .ok()?
        .add_ceil(v.rad)
        .ok()
}

/// A lower bound of `|v|` over the ball `v`: 0 when it reaches zero.
fn mag_lo(v: &Ball) -> Option<Mag> {
    Some(
        Mag::from_int_abs_floor(&v.mid, v.exp)
            .ok()?
            .sub_lower(v.rad),
    )
}

/// `a <= b`, normalized magnitudes comparing as `(exp, mant)`.
fn le(a: Mag, b: Mag) -> bool {
    a.is_zero() || (!b.is_zero() && (a.exp, a.mant) <= (b.exp, b.mant))
}

/// `2^e` as a magnitude.
fn two(e: i64) -> Mag {
    Mag::two_pow(e).unwrap_or(Mag::ZERO)
}

/// Whether `op` (on `x` and `y`, each with whether it is exact in the intervals, and with result
/// `r`) is conditioned, as the module says: the factor `A` by which its derivative magnifies the
/// width of an inexact operand is at most `2^(E - 2)`, where `E` is what `ceexp.compute.real` asks
/// more (16 for roots, 32 for quotients, `exp`, `ln`, `tan` and real powers, `bitlen(n) + 24` for
/// `x^n`). Sums (`A = 1`, `E = 4`), products (`E` covers the magnitudes), negations, absolute
/// values, `sin`, `cos` and `atan` (`A <= 1`) always are, and so are leaves and constants. A bound
/// that cannot be formed counts as not conditioned.
fn conditioned(op: Op, x: Option<(&Ball, bool)>, y: Option<(&Ball, bool)>, r: &Ball) -> bool {
    let Some((xv, x_exact)) = x else {
        return true;
    };
    let check = || -> Option<bool> {
        Some(match op {
            // A_x = 1/|y| <= 2^30 and A_y = |x|/y^2 <= 2^30.
            Op::Div(..) => {
                let (yv, y_exact) = y?;
                let yl = mag_lo(yv)?;
                (x_exact || le(two(-30), yl))
                    && (y_exact || le(mag_hi(xv)?.div_ceil(yl).ok()?.div_ceil(yl).ok()?, two(30)))
            }
            // A = |r| |y| / x for the base and |r| |ln x| for the exponent of x^y = exp(y ln x),
            // at most 2^30, with |ln x| < 1 + the larger magnitude of the exponents of the bounds
            // of x.
            Op::PowReal(..) => {
                let (yv, y_exact) = y?;
                let (xl, xh) = (mag_lo(xv)?, mag_hi(xv)?);
                let rh = mag_hi(r)?;
                let e = (i128::from(xl.exp) - 1).abs().max(i128::from(xh.exp).abs()) + 1;
                let ln_hi = Mag::from_int_abs_ceil(&Int::from(i64::try_from(e).ok()?), 0).ok()?;
                (x_exact
                    || (le(two(-30), xl)
                        && le(rh.mul_ceil(mag_hi(yv)?).ok()?.div_ceil(xl).ok()?, two(30))))
                    && (y_exact || le(rh.mul_ceil(ln_hi).ok()?, two(30)))
            }
            // The other operations have one operand: an exact one widens nothing.
            _ if x_exact => true,
            // A = 1/(2 sqrt(x)) <= 2^14.
            Op::Sqrt(_) => le(two(-30), mag_lo(xv)?),
            // A = 1/(n x^(1 - 1/n)) <= 1/(n min(x, 1)) <= 2^14.
            Op::Root(_, n) => {
                let degree = Mag::from_int_abs_floor(&Int::from(n), 0).ok()?;
                le(two(-14).div_ceil(degree).ok()?, mag_lo(xv)?)
            }
            // A = e^x <= 2^30.
            Op::Exp(_) => le(mag_hi(r)?, two(30)),
            // A = 1/x <= 2^30.
            Op::Ln(_) => le(two(-30), mag_lo(xv)?),
            // A = 1 + tan^2 <= 2^30.
            Op::Tan(_) => le(mag_hi(r)?, two(14)),
            // A = |n| |x|^(n - 1) <= 2^(bitlen(n) + 22), or |n| / |x|^(|n| + 1) below zero, with
            // |x| < 2^exp of an upper bound and |x| >= 2^(exp - 1) of a lower one.
            Op::PowInt(_, n) if n >= 2 => {
                let h = mag_hi(xv)?;
                h.exp <= 0 || i128::from(n - 1) * i128::from(h.exp) <= 22
            }
            Op::PowInt(_, n) if n <= -1 => {
                let l = mag_lo(xv)?;
                !l.is_zero()
                    && (l.exp >= 1
                        || (i128::from(n.unsigned_abs()) + 1) * (i128::from(l.exp) - 1) >= -22)
            }
            _ => true,
        })
    };
    check().unwrap_or(false)
}

#[cfg(test)]
mod tests {
    // Named `ball_...`: the CI job `miri` runs the tests of ceexp_core whose names hold `ball`.
    use super::*;
    use crate::bigint::Int;
    use crate::bin_interval::{self as bi};
    use crate::{constants, transcendentals};

    fn rat(num: i64, den: i64) -> Rational {
        Rational::new(Int::from(num), Int::from(den)).unwrap()
    }

    fn program(ops: &[Op], leaves: &[Rational]) -> Program {
        Program::new(ops.to_vec(), leaves.to_vec()).unwrap()
    }

    /// Whether `a` and `b` share a point.
    fn overlap(a: &BinInterval, b: &BinInterval) -> bool {
        assert_eq!(a.bits(), b.bits());
        a.lo() <= b.hi() && b.lo() <= a.hi()
    }

    /// Whether `iv`, at scale `2^bits`, is a few units wide at `bits` significant bits of its
    /// magnitude (absolute below 1), as the precision of a ball is relative.
    fn tight(iv: &BinInterval, bits: u64) -> bool {
        let magnitude = core::cmp::max(core::cmp::max(iv.hi().abs(), iv.lo().abs()), Int::ONE);
        iv.width_ulps().bit_length() <= magnitude.bit_length().saturating_sub(bits).max(1) + 3
    }

    /// Whether `inner` lies in `outer`, both at the same scale.
    fn holds(outer: &BinInterval, inner: &BinInterval) -> bool {
        assert_eq!(outer.bits(), inner.bits());
        outer.lo() <= inner.lo() && inner.hi() <= outer.hi()
    }

    #[test]
    fn ball_programs_reject_malformed_operations() {
        let half = [rat(1, 2)];
        assert!(Program::new(vec![], vec![]).is_err());
        assert!(Program::new(vec![Op::Leaf(1)], half.to_vec()).is_err());
        assert!(Program::new(vec![Op::Leaf(0), Op::Add(0, 1)], half.to_vec()).is_err());
        assert!(Program::new(vec![Op::Leaf(0), Op::Root(0, 1)], half.to_vec()).is_err());
        assert!(Op::from_code(20, 0, 0).is_err());
        assert!(Op::from_code(4, -1, 0).is_err());
        assert!(Op::from_code(12, 0, -3).is_err());
        assert_eq!(Op::from_code(10, 2, -5).unwrap(), Op::PowInt(2, -5));
        assert_eq!(Op::from_code(19, 3, 1).unwrap(), Op::PowReal(3, 1));
    }

    #[test]
    fn ball_programs_hold_the_intervals_of_their_twins() {
        // sqrt(2) + 3^(1/3) / 7 and (sqrt(2) sqrt(3) - 1/3)^3 / 5^(1/5), the expressions of
        // benchmarks/bench_native_dispatch.py, then one of every operation.
        let leaves = [
            rat(2, 1),
            rat(3, 1),
            rat(7, 1),
            rat(1, 3),
            rat(5, 1),
            rat(-5, 4),
        ];
        let first = program(
            &[
                Op::Leaf(0),
                Op::Sqrt(0),
                Op::Leaf(1),
                Op::Root(2, 3),
                Op::Leaf(2),
                Op::Div(3, 4),
                Op::Add(1, 5),
            ],
            &leaves,
        );
        let second = program(
            &[
                Op::Leaf(0),
                Op::Sqrt(0),
                Op::Leaf(1),
                Op::Sqrt(2),
                Op::Mul(1, 3),
                Op::Leaf(3),
                Op::Sub(4, 5),
                Op::PowInt(6, 3),
                Op::Leaf(4),
                Op::Root(8, 5),
                Op::Div(7, 9),
            ],
            &leaves,
        );
        for bits in [8u64, 64, 300, 2_000] {
            let b = bits as i64;
            let fine = b + 64;
            let two = bi::iv_from_int(&Int::from(2), fine).unwrap();
            let three = bi::iv_from_int(&Int::from(3), fine).unwrap();
            let five = bi::iv_from_int(&Int::from(5), fine).unwrap();
            let twin = bi::iv_add(
                &bi::iv_sqrt(&two, fine).unwrap(),
                &bi::iv_div_pos_int(&bi::iv_nth_root(&three, 3, fine).unwrap(), &Int::from(7))
                    .unwrap(),
                fine,
            )
            .unwrap();
            let got = first.eval_interval(bits + 32, b as u64).unwrap();
            assert!(overlap(&got, &bi::iv_rescale(&twin, b).unwrap()));
            let third = bi::iv_from_rational(&Int::ONE, &Int::from(3), fine).unwrap();
            let base = bi::iv_sub(
                &bi::iv_mul(
                    &bi::iv_sqrt(&two, fine).unwrap(),
                    &bi::iv_sqrt(&three, fine).unwrap(),
                    fine,
                )
                .unwrap(),
                &third,
                fine,
            )
            .unwrap();
            let twin = bi::iv_div(
                &bi::iv_pow_int(&base, 3, fine).unwrap(),
                &bi::iv_nth_root(&five, 5, fine).unwrap(),
                fine,
            )
            .unwrap();
            let got = second.eval_interval(bits + 32, b as u64).unwrap();
            assert!(overlap(&got, &bi::iv_rescale(&twin, b).unwrap()));
            // Each finer twin lies in the ball's interval at `bits`, which is a few units wide.
            assert!(holds(&got, &bi::iv_rescale(&twin, b).unwrap()));
            assert!(got.width_ulps().bit_length() <= 3);
        }
        // Every other operation, against its BinInterval twin at 64 more bits.
        let x = rat(-5, 4);
        for bits in [16u64, 100, 1_000] {
            let b = bits as i64;
            let fine = b + 64;
            let xi = bi::iv_from_rational(&Int::from(-5), &Int::from(4), fine).unwrap();
            let pos = bi::iv_abs(&xi);
            let (ts, tc) = transcendentals::sin_cos_interval(&xi, fine).unwrap();
            let cases: [(Vec<Op>, BinInterval); 9] = [
                (vec![Op::Leaf(0), Op::Neg(0)], bi::iv_neg(&xi)),
                (vec![Op::Leaf(0), Op::Abs(0)], pos.clone()),
                (vec![Op::Pi, Op::Leaf(0), Op::Mul(0, 1)], {
                    let pi = constants::pi_interval(fine).unwrap();
                    bi::iv_mul(&pi, &xi, fine).unwrap()
                }),
                (vec![Op::E, Op::Ln2, Op::Sub(0, 1)], {
                    let e = constants::e_interval(fine).unwrap();
                    let l = constants::ln2_interval(fine).unwrap();
                    bi::iv_sub(&e, &l, fine).unwrap()
                }),
                (
                    vec![Op::Leaf(0), Op::PowInt(0, -3)],
                    bi::iv_pow_int(&xi, -3, fine).unwrap(),
                ),
                (
                    vec![Op::Leaf(0), Op::Exp(0)],
                    constants::exp_interval(&xi, fine).unwrap(),
                ),
                (
                    vec![Op::Leaf(0), Op::Abs(0), Op::Ln(1)],
                    transcendentals::ln_interval(&pos, fine).unwrap(),
                ),
                (
                    vec![Op::Leaf(0), Op::Tan(0)],
                    bi::iv_div(&ts, &tc, fine).unwrap(),
                ),
                (
                    vec![Op::Leaf(0), Op::Atan(0)],
                    transcendentals::atan_interval(&xi, fine).unwrap(),
                ),
            ];
            for (ops, twin) in cases {
                let got = program(&ops, std::slice::from_ref(&x))
                    .eval_interval(bits + 32, bits)
                    .unwrap();
                let twin = bi::iv_rescale(&twin, b).unwrap();
                assert!(
                    holds(&got, &twin) || overlap(&got, &twin),
                    "{ops:?} at {bits}"
                );
                assert!(
                    got.width_ulps().bit_length() <= 4,
                    "{ops:?} at {bits}: {got:?}"
                );
            }
            let sin = program(&[Op::Leaf(0), Op::Sin(0)], std::slice::from_ref(&x))
                .eval_interval(bits + 32, bits)
                .unwrap();
            let cos = program(&[Op::Leaf(0), Op::Cos(0)], std::slice::from_ref(&x))
                .eval_interval(bits + 32, bits)
                .unwrap();
            assert!(overlap(&sin, &bi::iv_rescale(&ts, b).unwrap()));
            assert!(overlap(&cos, &bi::iv_rescale(&tc, b).unwrap()));
            // (5/4)^(-5/4) = exp(-5/4 ln 5/4).
            let pow = program(
                &[Op::Leaf(0), Op::Abs(0), Op::PowReal(1, 0)],
                std::slice::from_ref(&x),
            )
            .eval_interval(bits + 32, bits)
            .unwrap();
            let twin = constants::exp_interval(
                &bi::iv_mul(
                    &xi,
                    &transcendentals::ln_interval(&pos, fine + 8).unwrap(),
                    fine + 8,
                )
                .unwrap(),
                fine,
            )
            .unwrap();
            assert!(overlap(&pow, &bi::iv_rescale(&twin, b).unwrap()));
        }
    }

    #[test]
    fn ball_programs_share_values_and_drop_them_after_their_last_use() {
        // x = sqrt(2) read four times: (x + x) (x - x) = 0 exactly is not what balls give, but
        // their interval holds 0, and x x = 2.
        let ops = [
            Op::Leaf(0),
            Op::Sqrt(0),
            Op::Add(1, 1),
            Op::Sub(1, 1),
            Op::Mul(2, 3),
            Op::Mul(1, 1),
        ];
        let p = program(&ops, &[rat(2, 1)]);
        assert_eq!(p.last_use, vec![1, 5, 4, 4, 4, 5]);
        let two = p.eval_interval(80, 64).unwrap();
        assert!(two.lo() <= &Int::from(2).checked_shl(64).unwrap());
        assert!(&Int::from(2).checked_shl(64).unwrap() <= two.hi());
        let zero = program(&ops[..5], &[rat(2, 1)])
            .eval_interval(80, 64)
            .unwrap();
        assert!(zero.contains_zero());
    }

    #[test]
    fn ball_programs_of_any_depth_need_no_recursion() {
        // 1/3 + 1/3 + ... (20,000 additions, 2,000 under Miri) holds n/3 + 1/3.
        let n: usize = if cfg!(miri) { 2_000 } else { 20_000 };
        let mut ops = vec![Op::Leaf(0)];
        for i in 0..n {
            ops.push(Op::Add(i, 0));
        }
        let got = program(&ops, &[rat(1, 3)]).eval_interval(96, 32).unwrap();
        let exact = bi::iv_from_rational(&Int::from(n as i64 + 1), &Int::from(3), 32).unwrap();
        assert!(overlap(&got, &exact));
    }

    #[test]
    fn ball_programs_say_which_operations_the_intervals_resolve() {
        // One operation on a leaf: conditioned or not, at 200 bits.
        let flag = |op: Op, leaf: Rational| {
            program(&[Op::Leaf(0), op], &[leaf])
                .eval_checked(200)
                .unwrap()
                .1
        };
        let tiny = Rational::new(Int::ONE, Int::ONE.checked_shl(40).unwrap()).unwrap();
        let small = Rational::new(Int::ONE, Int::ONE.checked_shl(20).unwrap()).unwrap();
        let big = rat(1 << 20, 1);
        for op in [
            Op::Sqrt(0),
            Op::Ln(0),
            Op::Root(0, 3),
            Op::Exp(0),
            Op::Atan(0),
            Op::Sin(0),
        ] {
            assert!(flag(op, rat(2, 1)), "{op:?} of 2");
        }
        // An integer leaf is exact in the intervals: its derivative magnifies nothing, as for exp
        // of 1000. A dyadic one is not, at precisions below its denominator: 2^-40 under a root or
        // a logarithm is not conditioned.
        assert!(flag(Op::Exp(0), rat(1000, 1)));
        assert!(!flag(Op::Sqrt(0), tiny.clone()));
        assert!(!flag(Op::Ln(0), tiny.clone()));
        // The same values made inexact (times 1/3, then 3): roots and logarithms of 2^-40, exp
        // of 25 (e^25 > 2^30), x^3 of 2^20 (|x|^2 = 2^40 > 2^22), x^-2 of 2^-20.
        let inexact = |op: Op, leaf: Rational| {
            program(
                &[
                    Op::Leaf(0),
                    Op::Leaf(1),
                    Op::Mul(0, 1),
                    Op::Leaf(2),
                    Op::Mul(2, 3),
                    op,
                ],
                &[leaf, rat(1, 3), rat(3, 1)],
            )
            .eval_checked(200)
            .unwrap()
            .1
        };
        assert!(!inexact(Op::Sqrt(4), tiny.clone()));
        assert!(!inexact(Op::Ln(4), tiny.clone()));
        assert!(!inexact(Op::Root(4, 3), tiny.clone()));
        assert!(inexact(Op::Sqrt(4), small.clone()));
        assert!(!inexact(Op::Exp(4), rat(25, 1)));
        assert!(inexact(Op::Exp(4), rat(20, 1)));
        assert!(inexact(Op::Exp(4), rat(-1000, 1)));
        assert!(!inexact(Op::PowInt(4, 3), big.clone()));
        assert!(inexact(Op::PowInt(4, 3), rat(3, 2)));
        assert!(!inexact(Op::PowInt(4, -2), small.clone()));
        assert!(inexact(Op::PowInt(4, -2), rat(2, 1)));
        // 1/3 over a divisor: an exact 2^-40 widens nothing, an inexact one does.
        let quotient = |y: Rational, exact: bool| {
            let mut ops = vec![Op::Leaf(0), Op::Leaf(1), Op::Leaf(2), Op::Mul(1, 2)];
            ops.push(Op::Div(0, if exact { 1 } else { 3 }));
            program(&ops, &[rat(1, 3), y, rat(1, 1)])
                .eval_checked(200)
                .unwrap()
                .1
        };
        assert!(quotient(rat(3, 7), false));
        assert!(!quotient(tiny.clone(), false));
        // tan near pi/2 (355/226, not dyadic, so inexact): its value passes 2^14.
        assert!(!flag(Op::Tan(0), rat(355, 226)));
        assert!(flag(Op::Tan(0), rat(1, 3)));
        // An unconditioned node anywhere makes the program unconditioned.
        let deep = program(
            &[
                Op::Leaf(0),
                Op::Leaf(1),
                Op::Mul(0, 1),
                Op::Sqrt(2),
                Op::Add(3, 1),
                Op::Sin(4),
            ],
            &[tiny, rat(1, 3)],
        );
        assert!(!deep.eval_checked(200).unwrap().1);
    }

    #[test]
    fn ball_programs_report_domain_errors() {
        let minus_one = [rat(-1, 1)];
        for op in [Op::Sqrt(0), Op::Root(0, 3), Op::Ln(0)] {
            assert!(
                program(&[Op::Leaf(0), op], &minus_one).eval(64).is_err(),
                "{op:?}"
            );
        }
        let zero = [rat(0, 1)];
        assert!(
            program(&[Op::Leaf(0), Op::Div(0, 0)], &zero)
                .eval(64)
                .is_err()
        );
        assert!(
            program(&[Op::Leaf(0), Op::PowInt(0, -2)], &zero)
                .eval(64)
                .is_err()
        );
        assert!(
            program(&[Op::Leaf(0), Op::PowReal(0, 0)], &zero)
                .eval(64)
                .is_err()
        );
    }

    #[test]
    fn ball_abs_nth_root_pow_int_and_tan_hold_their_exact_values() {
        // |x| of balls of both signs, of one sign and touching zero.
        for (mid, rad_exp) in [(3i64, -1i64), (-3, -1), (1, 4), (-1, 4), (2, 1), (0, -3)] {
            let b = Ball {
                mid: Int::from(mid),
                exp: 0,
                rad: crate::ball::Mag::two_pow(rad_exp).unwrap(),
            };
            let a = b.abs().unwrap().to_exact_interval().unwrap();
            let iv = b.to_exact_interval().unwrap();
            let zero = Rational::from_int(Int::ZERO);
            for end in [iv.lo(), iv.hi()] {
                let magnitude = if end < &zero { end.neg() } else { end.clone() };
                assert!(
                    a.lo() <= &magnitude && &magnitude <= a.hi(),
                    "|{mid} ± 2^{rad_exp}|"
                );
            }
            assert!(
                a.lo() >= &zero || iv.lo() < &zero,
                "abs below zero for {mid}"
            );
        }
        // Roots of 2, 3/7 and 10^30 + 1, against iv_nth_root at 64 more bits.
        for (num, den) in [(2i64, 1i64), (3, 7), (1_000_000_000_000_000, 1)] {
            for n in [3u64, 4, 5, 7, 12] {
                for bits in [10u64, 64, 500] {
                    let b = Ball::from_rational(&rat(num, den), bits + 64).unwrap();
                    let got = b
                        .nth_root(n, bits + 8)
                        .unwrap()
                        .to_bin_interval(bits)
                        .unwrap();
                    let x =
                        bi::iv_from_rational(&Int::from(num), &Int::from(den), bits as i64 + 64)
                            .unwrap();
                    let twin = bi::iv_nth_root(&x, n as i64, bits as i64 + 64).unwrap();
                    let twin = bi::iv_rescale(&twin, bits as i64).unwrap();
                    assert!(holds(&got, &twin), "{num}/{den}^(1/{n}) at {bits}");
                    assert!(tight(&got, bits), "{num}/{den}^(1/{n}) at {bits}");
                }
            }
        }
        // A ball of radius 1/4 around 2: its cube root holds those of 7/4 and 9/4.
        let wide = Ball {
            mid: Int::from(8),
            exp: -2,
            rad: crate::ball::Mag::two_pow(-2).unwrap(),
        };
        let root = wide.nth_root(3, 40).unwrap().to_bin_interval(40).unwrap();
        let lo = bi::iv_nth_root(
            &bi::iv_from_rational(&Int::from(7), &Int::from(4), 80).unwrap(),
            3,
            80,
        )
        .unwrap();
        let hi = bi::iv_nth_root(
            &bi::iv_from_rational(&Int::from(9), &Int::from(4), 80).unwrap(),
            3,
            80,
        )
        .unwrap();
        assert!(root.lo() <= bi::iv_rescale(&lo, 40).unwrap().lo());
        assert!(bi::iv_rescale(&hi, 40).unwrap().hi() <= root.hi());
        // x^-2 of 3/2 is 4/9; tan(1) against its twin.
        let x = Ball::from_rational(&rat(3, 2), 64).unwrap();
        let inv = x.pow_int(-2, 64).unwrap().to_exact_interval().unwrap();
        assert!(inv.lo() <= &rat(4, 9) && &rat(4, 9) <= inv.hi());
        assert!(Ball::from_int(Int::ZERO).pow_int(-1, 64).is_err());
        let tan = Ball::from_int(Int::ONE)
            .tan(100)
            .unwrap()
            .to_bin_interval(100)
            .unwrap();
        let (s1, c1) =
            transcendentals::sin_cos_interval(&bi::iv_from_int(&Int::ONE, 200).unwrap(), 200)
                .unwrap();
        let twin = bi::iv_div(&s1, &c1, 164).unwrap();
        assert!(holds(&tan, &bi::iv_rescale(&twin, 100).unwrap()));
    }
}
