//! Straight-line programs of balls (#443).
//!
//! `NLPReal.digits` of `ceexp` evaluates the DAG of an expression as a [`Program`]: its operations
//! in topological order, each on the values of earlier ones, over rational leaves, the constants
//! π, e and ln 2, and values that an earlier evaluation left. [`Program::eval`] evaluates them on
//! [`Ball`]s at one working precision, with one midpoint per value instead of the two ends of a
//! `BinInterval`, and in one call instead of one per operation; each value is dropped after the
//! last operation that reads it. [`Value::digits`] rounds the result.
//!
//! Every operation is that of [`Ball`], so the result encloses the exact value of the expression.
//! A domain error (a root or a logarithm of a ball that reaches zero, a quotient by a ball that
//! holds it) is a [`KernelError`], on which `ceexp` evaluates the expression on intervals: the
//! errors that a caller sees are always those of that path.
//!
//! # What the intervals answer
//!
//! Without this module `ceexp` evaluates the same expression on intervals, at precisions that
//! grow up to a limit, so the two must give the same digits and raise the same errors. At scale
//! `2^b` every operation on intervals asks its operands for the bits that it needs, which it
//! measures, and its own interval is at most four units of `2^-b` wide, but in two cases:
//!
//! - **Past `2^128`**, `exp`, the powers and the tangent keep `b + 128` significant bits: the
//!   interval of a value below `2^(128 + k)` leaves out up to `k` of its last bits, and so do those
//!   of the sums, the quotients and the functions that it is in, as long as they are as large. A
//!   product asks for them. [`Value::lost`] is that `k`, or more.
//! - **When an operand would need more bits than an operation asks beyond twice the scale.** Those
//!   are 4,096 to leave a point where the operation is not defined (zero for a divisor, a logarithm,
//!   a root or the base of a real power, and a pole for the tangent), and [`MOST_LOST`] to recover
//!   what such a large value left out when a sum cancels it or a sine, a cosine or a tangent reads
//!   it. Past them the intervals raise, or are wider. So [`Program::eval`] gives no value when an
//!   operand is nearer than `2^-REACH` to such a point, or when an operation reads a value that may
//!   have left out more than [`MOST_LOST`]. An operand that is a rational has no limit in the first
//!   case, and none here.
//!
//! So the interval of the program at the last precision, `limit` bits, is less than one unit of
//! `2^-scale` wide when `scale + lost + 3 <= limit`. It then lies in the ball widened by its own
//! width and one unit, and certifies the digits that this one certifies: [`Value::digits`] takes no
//! finer scale.

use crate::KernelError;
use crate::ball::{Ball, Mag};
use crate::bigint::Int;
use crate::bin_interval::{self, BinInterval, Rounding};
use crate::exact_interval::Rational;

/// An operation of a [`Program`]; its operands are indices of earlier operations.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op {
    /// The rational of this index among the leaves of the program.
    Leaf(usize),
    /// The value of this index among those that the program knows from before.
    Known(usize),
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
    /// The angle in `(-pi, pi]` of the point with the ordinate `x` and the abscissa `y`, as `atan2`
    /// takes them.
    Atan2(usize, usize),
    /// The real part of the principal square root of `x + i y`.
    SqrtRe(usize, usize),
    /// Its imaginary part.
    SqrtIm(usize, usize),
}

impl Op {
    /// The constant of the code `code`: 1 to 3 for π, e and ln 2.
    pub fn constant(code: u8) -> Result<Op, KernelError> {
        match code {
            1 => Ok(Op::Pi),
            2 => Ok(Op::E),
            3 => Ok(Op::Ln2),
            _ => Err(UNKNOWN),
        }
    }

    /// The operation of the code `code` on the operation `x` and on `y`, another one or an
    /// integer: 4 and 5 `-x` and `|x|`, 6 to 9 the four operations of `x` and `y`, 10 `x^y` for an
    /// integer `y`, 11 and 12 the square root and the `y`-th root of `x`, 13 to 18 `exp`, `ln`,
    /// `sin`, `cos`, `tan` and `atan` of `x`, 19 `x^y` for a real `y`, 20 `atan2(x, y)`, and 21 and
    /// 22 the real and the imaginary part of the square root of `x + i y`. The code 0 is that of a
    /// rational. An operation of one operand ignores `y`.
    pub fn from_code(code: u8, x: usize, y: i64) -> Result<Op, KernelError> {
        let other =
            || usize::try_from(y).map_err(|_| KernelError::InvalidArgument("negative operand"));
        Ok(match code {
            4 => Op::Neg(x),
            5 => Op::Abs(x),
            6 => Op::Add(x, other()?),
            7 => Op::Sub(x, other()?),
            8 => Op::Mul(x, other()?),
            9 => Op::Div(x, other()?),
            10 => Op::PowInt(x, y),
            11 => Op::Sqrt(x),
            12 => Op::Root(x, other()? as u64),
            13 => Op::Exp(x),
            14 => Op::Ln(x),
            15 => Op::Sin(x),
            16 => Op::Cos(x),
            17 => Op::Tan(x),
            18 => Op::Atan(x),
            19 => Op::PowReal(x, other()?),
            20 => Op::Atan2(x, other()?),
            21 => Op::SqrtRe(x, other()?),
            22 => Op::SqrtIm(x, other()?),
            _ => return Err(UNKNOWN),
        })
    }

    /// Whether one evaluation costs much more than keeping its value.
    pub fn is_function(self) -> bool {
        matches!(
            self,
            Op::Root(..)
                | Op::Exp(_)
                | Op::Ln(_)
                | Op::Sin(_)
                | Op::Cos(_)
                | Op::Tan(_)
                | Op::Atan(_)
                | Op::PowReal(..)
                | Op::Atan2(..)
        )
    }

    /// The operands of the operation, those of a leaf or a constant being none.
    fn operands(self) -> [Option<usize>; 2] {
        match self {
            Op::Leaf(_) | Op::Known(_) | Op::Pi | Op::E | Op::Ln2 => [None, None],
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
            Op::Add(x, y)
            | Op::Sub(x, y)
            | Op::Mul(x, y)
            | Op::Div(x, y)
            | Op::PowReal(x, y)
            | Op::Atan2(x, y)
            | Op::SqrtRe(x, y)
            | Op::SqrtIm(x, y) => [Some(x), Some(y)],
        }
    }
}

const UNKNOWN: KernelError = KernelError::InvalidArgument("unknown operation code");
const DROPPED: KernelError = KernelError::InvalidArgument("operand read after its last use");

/// What an operation on intervals asks of an operand beyond twice its own scale at most, for the
/// bits that it left out.
pub const MOST_LOST: u64 = 65_536;

/// The difference between what the intervals ask at most and what this module counts on: it pays the
/// width of an interval and the bounds of this module.
const MARGIN: u64 = 96;

/// The intervals always leave a point where an operation is not defined when the operand is
/// `2^-REACH` or farther from it: they try 4,096 bits more than their scale.
const REACH: i64 = 4_096 - MARGIN as i64;

/// The interval of a value below `2^CAP` leaves out none of its bits.
const CAP: i64 = 128;

/// The ball of thousands of operations is up to `2^SLACK` units wide. One that is wider lost bits
/// that another evaluation can take.
const SLACK: u64 = 16;

/// A value of a [`Program`].
#[derive(Clone, Debug)]
pub struct Value {
    /// A ball that holds it.
    pub ball: Ball,
    /// The last bits that its interval leaves out at most (see the module): 0 below `2^128`.
    pub lost: u64,
}

/// What [`Value::digits`] found.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Digits {
    /// The digits, certified.
    Certified(String),
    /// The ball is this many bits wider than its scale asks: another evaluation may certify them.
    Short(u64),
    /// Only the intervals can tell: a boundary of the rounding is within reach, or they stop
    /// before they are as narrow as the ball.
    Undecided,
}

impl Value {
    /// The `places` decimals of the value under `rounding`, when the ball certifies them widened by
    /// its own width and one unit of `2^-scale`. The scale is the one given, or the finest one that
    /// the intervals reach with `limit` bits.
    pub fn digits(
        &self,
        scale: u64,
        limit: u64,
        places: i64,
        rounding: Rounding,
    ) -> Result<Digits, KernelError> {
        let Some(reached) = limit.checked_sub(self.lost.saturating_add(3)) else {
            return Ok(Digits::Undecided);
        };
        let scale = scale.min(reached);
        let (lo, hi, _) = self.ball.to_bin_interval(scale)?.into_parts();
        let width = &hi - &lo;
        let short = width.bit_length();
        // 10^places > 2^(3.321 places): the ends are more than one decimal apart.
        let apart = i128::from(short) + i128::from(places) * 3321 / 1000 > i128::from(scale) + 1;
        if !apart {
            let margin = width + Int::ONE;
            let wide = BinInterval::with_bits(lo - &margin, hi + &margin, scale.into())?;
            if let Some(text) = bin_interval::iv_to_certified_decimal(&wide, places, rounding)? {
                return Ok(Digits::Certified(text));
            }
        }
        Ok(if short > SLACK {
            Digits::Short(short)
        } else {
            Digits::Undecided
        })
    }
}

/// A straight-line program of balls: operations in topological order over rational leaves and
/// known values.
#[derive(Clone, Debug)]
pub struct Program {
    ops: Vec<Op>,
    leaves: Vec<Rational>,
    known: Vec<Value>,
    /// For each operation, the last operation that reads its value (its own index if none does).
    last_use: Vec<usize>,
    /// The pairs of a sine and a cosine of the same operand, and of both parts of the same square root,
    /// the earlier one first: one evaluation gives both.
    waves: Vec<(usize, usize)>,
}

impl Program {
    /// The program of `ops` over `leaves` and `known`: every operand must name an earlier
    /// operation, every leaf and every known value one of theirs, and every root have a degree of
    /// 2 or more.
    pub fn new(
        ops: Vec<Op>,
        leaves: Vec<Rational>,
        known: Vec<Value>,
    ) -> Result<Self, KernelError> {
        if ops.is_empty() {
            return Err(KernelError::InvalidArgument("empty program"));
        }
        let mut last_use: Vec<usize> = (0..ops.len()).collect();
        let (mut trig, mut roots) = (Vec::new(), Vec::new());
        for (i, op) in ops.iter().enumerate() {
            match *op {
                Op::Leaf(j) if j >= leaves.len() => {
                    return Err(KernelError::InvalidArgument("leaf index out of range"));
                }
                Op::Known(j) if j >= known.len() => {
                    return Err(KernelError::InvalidArgument("value index out of range"));
                }
                Op::Root(_, n) if n < 2 => {
                    return Err(KernelError::InvalidArgument("root of degree below 2"));
                }
                Op::Sin(x) | Op::Cos(x) => trig.push((x, i)),
                Op::SqrtRe(x, y) | Op::SqrtIm(x, y) => roots.push(((x, y), i)),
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
        let waves = waves(&ops, &leaves, trig, roots);
        Ok(Self {
            ops,
            leaves,
            known,
            last_use,
            waves,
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

    /// The values of the operations `keep`, in increasing order, and of the last one, every
    /// operation evaluated at `prec` bits. `None` when an operation would need more bits of an
    /// operand than the intervals ask (see the module).
    pub fn eval(&self, prec: u64, keep: &[usize]) -> Result<Option<Vec<Value>>, KernelError> {
        let mut values: Vec<Option<Ball>> = vec![None; self.ops.len()];
        let mut keep = keep.iter().copied().peekable();
        let mut out = Vec::with_capacity(keep.len() + 1);
        let mut lost = 0_u64;
        for (i, &op) in self.ops.iter().enumerate() {
            let value = match values[i].take() {
                Some(value) => value, // the second function of a pair of `waves`
                None => {
                    let (value, other) = self.apply(op, &values, prec)?;
                    if let Some(other) = other {
                        if let Ok(at) = self.waves.binary_search_by_key(&i, |wave| wave.0) {
                            values[self.waves[at].1] = Some(other);
                        }
                    }
                    value
                }
            };
            if !self.resolved(op, &values, &value)? {
                return Ok(None);
            }
            match op {
                Op::Known(j) => lost = lost.max(self.known[j].lost),
                Op::Exp(_) | Op::PowInt(..) | Op::PowReal(..) | Op::Tan(_) => {
                    lost = lost.max(past_cap(&value)?);
                }
                _ => {}
            }
            let last = i + 1 == self.ops.len();
            if lost > MOST_LOST - MARGIN && !last {
                return Ok(None);
            }
            if keep.next_if_eq(&i).is_some() {
                out.push(Value {
                    ball: value.clone(),
                    lost: lost.min(past_cap(&value)?),
                });
            }
            values[i] = Some(value);
            for x in op.operands().into_iter().flatten() {
                if self.last_use[x] == i {
                    values[x] = None;
                }
            }
        }
        let ball = values.pop().flatten().ok_or(DROPPED)?;
        let lost = lost.min(past_cap(&ball)?);
        out.push(Value { ball, lost });
        Ok(Some(out))
    }

    /// The value of `op` at `prec` bits, and that of the cosine with a sine, of the sine with a
    /// cosine, or of the other part of a square root.
    fn apply(
        &self,
        op: Op,
        values: &[Option<Ball>],
        prec: u64,
    ) -> Result<(Ball, Option<Ball>), KernelError> {
        let get = |j: usize| values[j].as_ref().ok_or(DROPPED);
        let value = match op {
            Op::Leaf(j) => Ball::from_rational(&self.leaves[j], prec)?,
            Op::Known(j) => self.known[j].ball.clone(),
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
            Op::Sin(x) => {
                let (sin, cos) = get(x)?.sin_cos(prec)?;
                return Ok((sin, Some(cos)));
            }
            Op::Cos(x) => {
                let (sin, cos) = get(x)?.sin_cos(prec)?;
                return Ok((cos, Some(sin)));
            }
            Op::Tan(x) => get(x)?.tan(prec)?,
            Op::Atan(x) => get(x)?.atan(prec)?,
            Op::PowReal(x, y) => {
                let work = prec.saturating_add(32);
                get(y)?.mul(&get(x)?.ln(work)?, work)?.exp(prec)?
            }
            Op::Atan2(x, y) => get(x)?.atan2(get(y)?, prec)?,
            Op::SqrtRe(x, y) => {
                let (re, im) = get(x)?.sqrt_complex(get(y)?, prec)?;
                return Ok((re, Some(im)));
            }
            Op::SqrtIm(x, y) => {
                let (re, im) = get(x)?.sqrt_complex(get(y)?, prec)?;
                return Ok((im, Some(re)));
            }
        };
        Ok((value, None))
    }

    /// Whether `op`, whose value is `value`, is `2^-REACH` or farther from the points where it is
    /// not defined, or has a rational as the operand that tells.
    fn resolved(&self, op: Op, values: &[Option<Ball>], value: &Ball) -> Result<bool, KernelError> {
        let get = |j: usize| values[j].as_ref().ok_or(DROPPED);
        let rational = |x: usize| matches!(self.ops[x], Op::Leaf(_));
        Ok(match op {
            Op::Div(_, x) | Op::Ln(x) | Op::Sqrt(x) | Op::Root(x, _) | Op::PowReal(x, _) => {
                rational(x) || below(get(x)?)? >= -REACH
            }
            Op::PowInt(x, ..0) => rational(x) || above(value)? <= REACH,
            // What a large operand leaves out counts too.
            Op::Tan(x) => {
                rational(x) || above(value)? <= REACH.saturating_sub_unsigned(past_cap(get(x)?)?)
            }
            // Either coordinate tells that the point is not on the negative real axis.
            Op::Atan2(y, x) | Op::SqrtRe(x, y) | Op::SqrtIm(x, y) => {
                let (a, b) = (get(x)?, get(y)?);
                let axis = b.mid.is_zero() && b.rad.is_zero();
                !axis && (rational(y) || below(b)? >= -REACH)
                    || (axis || a.mid.is_positive()) && (rational(x) || below(a)? >= -REACH)
            }
            _ => true,
        })
    }
}

/// The pairs of a sine and a cosine of the same operand, among `trig`, the operands and the indices of
/// those operations, and of both parts of the same square root, among `roots`, sorted. Two leaves that
/// hold the same rational are the same operand of a sine and a cosine.
fn waves(
    ops: &[Op],
    leaves: &[Rational],
    trig: Vec<(usize, usize)>,
    roots: Vec<((usize, usize), usize)>,
) -> Vec<(usize, usize)> {
    let key = |x: usize| match ops[x] {
        Op::Leaf(j) => (0, Some((leaves[j].denom(), leaves[j].numer()))),
        _ => (x + 1, None),
    };
    let mut waves = Vec::new();
    if trig.len() > 1 {
        pairs(
            ops,
            trig.into_iter().map(|(x, i)| (key(x), i)).collect(),
            &mut waves,
        );
    }
    if roots.len() > 1 {
        pairs(ops, roots, &mut waves);
    }
    waves.sort_unstable();
    waves
}

/// Adds to `waves` the first operation of each key and the first one of the other kind, among the keys
/// and the indices `same` of operations of two kinds.
fn pairs<K: Ord>(ops: &[Op], mut same: Vec<(K, usize)>, waves: &mut Vec<(usize, usize)>) {
    let kind = |i: usize| core::mem::discriminant(&ops[i]);
    same.sort_unstable();
    for same in same.chunk_by(|a, b| a.0 == b.0) {
        let first = same[0].1;
        if let Some(other) = same.iter().find(|wave| kind(wave.1) != kind(first)) {
            waves.push((first, other.1));
        }
    }
}

/// The least `k` that this bound gives with `|v| < 2^k` over the ball `v`; the least `i64` for zero.
fn above(v: &Ball) -> Result<i64, KernelError> {
    let m = Mag::from_int_abs_ceil(&v.mid, v.exp)?.add_ceil(v.rad)?;
    Ok(if m.is_zero() { i64::MIN / 2 } else { m.exp })
}

/// The bits that an interval of `b + CAP` significant ones leaves out of the value in the ball `v`.
fn past_cap(v: &Ball) -> Result<u64, KernelError> {
    Ok((above(v)? - CAP).max(0).unsigned_abs())
}

/// The largest `k` that this bound gives with `|v| >= 2^k` over the ball `v`; the least `i64` when
/// it may reach zero.
fn below(v: &Ball) -> Result<i64, KernelError> {
    let m = Mag::from_int_abs_floor(&v.mid, v.exp)?.sub_lower(v.rad);
    Ok(if m.is_zero() { i64::MIN / 2 } else { m.exp - 1 })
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
        Program::new(ops.to_vec(), leaves.to_vec(), vec![]).unwrap()
    }

    /// The value of the program at `prec` bits; `None` next to a point that the intervals do not
    /// resolve.
    fn value(ops: &[Op], leaves: &[Rational], prec: u64) -> Option<Value> {
        let values = program(ops, leaves).eval(prec, &[]).unwrap();
        values.map(|mut values| {
            assert_eq!(values.len(), 1);
            values.remove(0)
        })
    }

    /// The interval of the program at scale `2^bits`, evaluated at `prec` bits.
    fn interval(ops: &[Op], leaves: &[Rational], prec: u64, bits: u64) -> BinInterval {
        let value = value(ops, leaves, prec).unwrap();
        value.ball.to_bin_interval(bits).unwrap()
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
        let new = |ops: &[Op]| {
            let known = Value {
                ball: Ball::from_int(Int::ONE),
                lost: 0,
            };
            Program::new(ops.to_vec(), vec![rat(1, 2)], vec![known])
        };
        assert!(new(&[]).is_err());
        assert!(new(&[Op::Leaf(0)]).is_ok());
        assert!(new(&[Op::Leaf(1)]).is_err());
        assert!(new(&[Op::Known(0)]).is_ok());
        assert!(new(&[Op::Known(1)]).is_err());
        assert!(new(&[Op::Leaf(0), Op::Add(0, 1)]).is_err());
        assert!(new(&[Op::Leaf(0), Op::Neg(1)]).is_err());
        assert!(new(&[Op::Leaf(0), Op::Root(0, 1)]).is_err());
        assert!(new(&[Op::Leaf(0), Op::Root(0, 2)]).is_ok());
        for code in [0, 1, 3, 23, 255] {
            assert!(Op::from_code(code, 0, 0).is_err(), "{code}");
        }
        for code in [0, 4, 255] {
            assert!(Op::constant(code).is_err(), "{code}");
        }
        for code in [6, 7, 8, 9, 12, 19, 20, 21, 22] {
            assert!(Op::from_code(code, 0, -3).is_err(), "{code}");
        }
        assert_eq!(Op::from_code(10, 2, -5).unwrap(), Op::PowInt(2, -5));
        assert_eq!(Op::from_code(19, 3, 1).unwrap(), Op::PowReal(3, 1));
        assert_eq!(Op::from_code(20, 3, 1).unwrap(), Op::Atan2(3, 1));
        assert_eq!(Op::from_code(21, 3, 1).unwrap(), Op::SqrtRe(3, 1));
        assert_eq!(Op::from_code(22, 3, 1).unwrap(), Op::SqrtIm(3, 1));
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
        let first = [
            Op::Leaf(0),
            Op::Sqrt(0),
            Op::Leaf(1),
            Op::Root(2, 3),
            Op::Leaf(2),
            Op::Div(3, 4),
            Op::Add(1, 5),
        ];
        let second = [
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
        ];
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
            let got = interval(&first, &leaves, bits + 32, bits);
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
            let got = interval(&second, &leaves, bits + 32, bits);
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
                let got = interval(&ops, std::slice::from_ref(&x), bits + 32, bits);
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
            let leaf = std::slice::from_ref(&x);
            let sin = interval(&[Op::Leaf(0), Op::Sin(0)], leaf, bits + 32, bits);
            let cos = interval(&[Op::Leaf(0), Op::Cos(0)], leaf, bits + 32, bits);
            assert!(overlap(&sin, &bi::iv_rescale(&ts, b).unwrap()));
            assert!(overlap(&cos, &bi::iv_rescale(&tc, b).unwrap()));
            // (5/4)^(-5/4) = exp(-5/4 ln 5/4).
            let ops = [Op::Leaf(0), Op::Abs(0), Op::PowReal(1, 0)];
            let pow = interval(&ops, leaf, bits + 32, bits);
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
        let leaves = [rat(2, 1)];
        assert_eq!(program(&ops, &leaves).last_use, vec![1, 5, 4, 4, 4, 5]);
        let two = interval(&ops, &leaves, 80, 64);
        assert!(two.lo() <= &Int::from(2).checked_shl(64).unwrap());
        assert!(&Int::from(2).checked_shl(64).unwrap() <= two.hi());
        assert!(interval(&ops[..5], &leaves, 80, 64).contains_zero());
    }

    #[test]
    fn ball_programs_of_any_depth_need_no_recursion() {
        // 1/3 + 1/3 + ... (20,000 additions, 2,000 under Miri) holds n/3 + 1/3.
        let n: usize = if cfg!(miri) { 2_000 } else { 20_000 };
        let mut ops = vec![Op::Leaf(0)];
        for i in 0..n {
            ops.push(Op::Add(i, 0));
        }
        let got = interval(&ops, &[rat(1, 3)], 96, 32);
        let exact = bi::iv_from_rational(&Int::from(n as i64 + 1), &Int::from(3), 32).unwrap();
        assert!(overlap(&got, &exact));
    }

    #[test]
    fn ball_programs_keep_the_values_asked() {
        // ln(3) + atan(ln(3)) sqrt(2), keeping ln(3) and its arctangent.
        let ops = [
            Op::Leaf(0),
            Op::Ln(0),
            Op::Atan(1),
            Op::Leaf(1),
            Op::Sqrt(3),
            Op::Mul(2, 4),
            Op::Add(1, 5),
        ];
        let leaves = [rat(3, 1), rat(2, 1)];
        let p = program(&ops, &leaves);
        let kept = p.eval(192, &[1, 2]).unwrap().unwrap();
        assert_eq!(kept.len(), 3);
        for (value, end) in kept.iter().zip([2, 3, 7]) {
            let alone = interval(&ops[..end], &leaves, 192, 150);
            assert_eq!(value.ball.to_bin_interval(150).unwrap(), alone, "{end}");
        }
        // The program that starts from them gives the same last value.
        let rest = [Op::Known(0), Op::Known(1), Op::Leaf(0), Op::Sqrt(2)];
        let rest = [&rest[..], &[Op::Mul(1, 3), Op::Add(0, 4)]].concat();
        let p = Program::new(rest, vec![rat(2, 1)], kept[..2].to_vec()).unwrap();
        let last = p.eval(192, &[]).unwrap().unwrap().remove(0);
        assert_eq!(
            last.ball.to_bin_interval(150).unwrap(),
            kept[2].ball.to_bin_interval(150).unwrap()
        );
        // The last value is there once more when it is among those asked.
        assert_eq!(p.eval(192, &[5]).unwrap().unwrap().len(), 2);
    }

    #[test]
    fn ball_programs_evaluate_a_sine_and_its_cosine_once() {
        let waves = |ops: &[Op], leaves: &[Rational]| program(ops, leaves).waves;
        let (one, two) = (rat(1, 3), rat(2, 3));
        let pair = [Op::Leaf(0), Op::Cos(0), Op::Sin(0), Op::Sin(0)];
        assert_eq!(waves(&pair, std::slice::from_ref(&one)), [(1, 2)]);
        assert_eq!(waves(&pair[..2], std::slice::from_ref(&one)), []);
        // Two leaves are the same operand when they hold the same rational, and two other
        // operations never are.
        let apart = [Op::Leaf(0), Op::Leaf(1), Op::Sin(1), Op::Cos(0)];
        assert_eq!(waves(&apart, &[one.clone(), one.clone()]), [(2, 3)]);
        assert_eq!(waves(&apart, &[one.clone(), two.clone()]), []);
        let nodes = [Op::Leaf(0), Op::Exp(0), Op::Exp(0), Op::Sin(1), Op::Cos(2)];
        assert_eq!(waves(&nodes, std::slice::from_ref(&one)), []);
        // Two pairs, each function read by later operations: the same values as alone.
        let ops = [
            Op::Leaf(0),
            Op::Sin(0),
            Op::Leaf(1),
            Op::Cos(2),
            Op::Mul(1, 3),
            Op::Sin(2),
            Op::Cos(0),
            Op::Mul(5, 6),
            Op::Sub(7, 4),
        ];
        let leaves = [one.clone(), two];
        assert_eq!(waves(&ops, &leaves), [(1, 6), (3, 5)]);
        // sin(2/3 - 1/3) = sin(1/3).
        let got = interval(&ops, &leaves, 160, 120);
        let sine = interval(&[Op::Leaf(0), Op::Sin(0)], &[one], 160, 120);
        assert!(overlap(&got, &sine));
        assert!(got.width_ulps().bit_length() <= 3);
    }

    #[test]
    fn ball_programs_evaluate_both_parts_of_a_root_once() {
        let waves = |ops: &[Op]| program(ops, &[rat(-7, 3), rat(5, 11)]).waves;
        let leaves = [Op::Leaf(0), Op::Leaf(1)];
        let with = |ops: &[Op]| [&leaves[..], ops].concat();
        assert_eq!(
            waves(&with(&[
                Op::SqrtIm(0, 1),
                Op::SqrtRe(0, 1),
                Op::SqrtIm(0, 1)
            ])),
            [(2, 3)]
        );
        assert_eq!(
            waves(&with(&[
                Op::SqrtIm(0, 1),
                Op::SqrtRe(1, 0),
                Op::SqrtIm(0, 1)
            ])),
            []
        );
        // One operand in common is not enough.
        assert_eq!(waves(&with(&[Op::SqrtIm(0, 1), Op::SqrtRe(0, 0)])), []);
        // Beside a sine and a cosine, and of two roots: u^2 - v^2 and 2 u v are both parts again.
        let ops = with(&[
            Op::SqrtRe(0, 1),
            Op::Cos(1),
            Op::SqrtRe(1, 0),
            Op::Sin(1),
            Op::SqrtIm(0, 1),
            Op::SqrtIm(1, 0),
            Op::Mul(2, 2),
            Op::Mul(6, 6),
            Op::Sub(8, 9),
            Op::Mul(4, 7),
            Op::Add(11, 11),
            Op::Sub(10, 12),
        ]);
        assert_eq!(waves(&ops), [(2, 6), (3, 5), (4, 7)]);
        // -7/3 from the first root, less -7/3 from the second one.
        let got = interval(&ops, &[rat(-7, 3), rat(5, 11)], 160, 120);
        assert!(got.contains_zero() && got.width_ulps().bit_length() <= 3);
    }

    #[test]
    fn ball_programs_leave_to_the_intervals_what_may_be_on_the_cut() {
        // exp(-2772) = 2^-3999.2 and exp(-2773) = 2^-4000.6, as the coordinate that tells.
        let answers = |op: Op, x: i64| {
            let ops = [
                Op::Leaf(0),
                Op::Exp(0),
                Op::Leaf(1),
                Op::Leaf(2),
                Op::Neg(1),
                op,
            ];
            value(&ops, &[rat(x, 1), rat(1, 3), rat(-1, 3)], 64).is_some()
        };
        let all = |y: usize, x: usize| [Op::Atan2(y, x), Op::SqrtRe(x, y), Op::SqrtIm(x, y)];
        // Above and below the negative axis, and with both coordinates next to 0.
        for (y, x) in [(1, 3), (4, 3), (1, 1), (4, 1), (1, 4), (4, 4)] {
            for op in all(y, x) {
                assert!(answers(op, -2772), "{op:?}");
                assert!(!answers(op, -2773), "{op:?}");
            }
        }
        // On the right, or with a rational that tells, there is no limit.
        for (y, x) in [(1, 2), (4, 2), (2, 1), (3, 1), (2, 4), (3, 4)] {
            for op in all(y, x) {
                assert!(answers(op, -2773), "{op:?}");
            }
        }
        // On the axis: 0, then a negative number and a positive one.
        let axis = |op: Op, x: i64| {
            let ops = [Op::Leaf(0), Op::Leaf(1), Op::Exp(0), Op::Neg(2), op];
            value(&ops, &[rat(x, 1), rat(0, 1)], 64)
                .map(|value| value.ball.to_bin_interval(40).unwrap())
        };
        for op in [all(1, 2), all(1, 3)].concat() {
            assert!(
                axis(op, -2772).is_some() && axis(op, -2773).is_none(),
                "{op:?}"
            );
        }
        let near = |iv: Option<BinInterval>, v: u64| {
            let iv = iv.unwrap();
            let gap = iv.lo() - &Int::from(v);
            assert!(
                gap.abs() <= Int::from(2) && iv.width_ulps() <= Int::from(2),
                "{iv:?}, {v}"
            );
        };
        near(axis(Op::Atan2(1, 2), 0), 0);
        near(axis(Op::Atan2(1, 3), 0), 3_454_217_652_358); // floor(2^40 pi)
        near(axis(Op::SqrtRe(2, 1), 0), 1 << 40);
        near(axis(Op::SqrtIm(2, 1), 0), 0);
        near(axis(Op::SqrtRe(3, 1), 0), 0);
        near(axis(Op::SqrtIm(3, 1), 0), 1 << 40);
        // And at 0 they are not defined here.
        for op in all(1, 1) {
            let p = program(&[Op::Leaf(0), Op::Leaf(1), op], &[rat(1, 1), rat(0, 1)]);
            assert!(p.eval(64, &[]).is_err(), "{op:?}");
        }
    }

    #[test]
    fn ball_programs_count_the_bits_that_the_intervals_lose() {
        // exp(x) is below 2^k: nothing is lost up to 2^128, and k - 128 bits past it.
        let lost = |ops: &[Op], x: Rational| value(ops, &[x], 64).unwrap().lost;
        let exp = [Op::Leaf(0), Op::Exp(0)];
        assert_eq!(lost(&exp, rat(-1000, 1)), 0);
        assert_eq!(lost(&exp, rat(88, 1)), 0); // 2^126.96
        assert_eq!(lost(&exp, rat(89, 1)), 1); // 2^128.40
        assert_eq!(lost(&exp, rat(100, 1)), 17); // 2^144.27
        assert_eq!(lost(&[Op::Leaf(0), Op::PowInt(0, 50)], rat(10, 1)), 39); // 2^166.10
        assert_eq!(lost(&[Op::Leaf(0), Op::PowReal(0, 0)], rat(50, 1)), 155); // 2^282.19
        // A sum and a product are as large, and lose no more: the intervals ask the factors for the
        // bits of each other.
        let plus = [Op::Leaf(0), Op::Exp(0), Op::Add(0, 1)];
        assert_eq!(lost(&plus, rat(100, 1)), 17);
        let square = [Op::Leaf(0), Op::Exp(0), Op::Mul(1, 1)];
        assert_eq!(lost(&square, rat(100, 1)), 17);
        let known = Value {
            ball: Ball::from_int(Int::ONE.checked_shl(200).unwrap()),
            lost: 23,
        };
        let p = Program::new(vec![Op::Known(0), Op::Neg(0)], vec![], vec![known]).unwrap();
        assert_eq!(p.eval(64, &[]).unwrap().unwrap()[0].lost, 23);
        // A value that is small again loses nothing, and neither does a product of exact numbers.
        let back = [Op::Leaf(0), Op::Exp(0), Op::Div(0, 1), Op::Atan(2)];
        assert_eq!(lost(&back, rat(100, 1)), 0);
        let cancel = [Op::Leaf(0), Op::Exp(0), Op::Add(0, 1), Op::Sub(2, 1)];
        assert_eq!(value(&cancel, &[rat(100, 1)], 256).unwrap().lost, 0);
        let exact = [Op::Leaf(0), Op::Mul(0, 0), Op::Mul(1, 1), Op::Mul(2, 2)];
        assert_eq!(lost(&exact, rat(1 << 40, 1)), 0); // 2^320
    }

    #[test]
    fn ball_programs_leave_to_the_intervals_what_they_may_not_resolve() {
        // exp(-2772) = 2^-3999.2 and exp(-2773) = 2^-4000.6, as the operand that tells.
        let answers = |op: Op, x: i64| {
            let ops = [Op::Leaf(0), Op::Exp(0), Op::Leaf(1), op];
            value(&ops, &[rat(x, 1), rat(1, 3)], 64).is_some()
        };
        for op in [
            Op::Div(2, 1),
            Op::Ln(1),
            Op::Sqrt(1),
            Op::Root(1, 3),
            Op::PowReal(1, 2),
            Op::PowInt(1, -1),
        ] {
            assert!(answers(op, -2772), "{op:?}");
            assert!(!answers(op, -2773), "{op:?}");
        }
        for op in [Op::Atan(1), Op::Add(1, 2), Op::Mul(1, 1), Op::Div(1, 2)] {
            assert!(answers(op, -2773), "{op:?}");
        }
        // A rational has no limit.
        let tiny = Rational::new(Int::from(3), Int::ONE.checked_shl(9_000).unwrap()).unwrap();
        for op in [Op::Ln(0), Op::Sqrt(0), Op::Root(0, 7), Op::PowInt(0, -1)] {
            assert!(value(&[Op::Leaf(0), op], std::slice::from_ref(&tiny), 64).is_some());
        }
        // exp(45448) = 2^65567.6 and exp(45449) = 2^65569.0: another operation may need more bits of
        // the second than the intervals ask, but it is a value.
        let exp = [Op::Leaf(0), Op::Exp(0), Op::Atan(1)];
        assert!(value(&exp, &[rat(45_448, 1)], 64).is_some());
        assert!(value(&exp, &[rat(45_449, 1)], 64).is_none());
        assert_eq!(
            value(&exp[..2], &[rat(45_449, 1)], 64).unwrap().lost,
            65_442
        );
        // A power of an exact number too; a product of exact numbers has every bit.
        let power = [Op::Leaf(0), Op::PowInt(0, 2_200), Op::Neg(1)];
        assert!(value(&power, &[rat(1 << 30, 1)], 64).is_none()); // 2^66000
        let product = [Op::Leaf(0), Op::Mul(0, 0), Op::Neg(1)];
        let large = Rational::from_int(Int::ONE.checked_shl(33_000).unwrap());
        assert_eq!(value(&product, &[large], 64).unwrap().lost, 0);
    }

    #[test]
    fn ball_programs_leave_the_poles_of_the_tangent_to_the_intervals() {
        // tan(pi / 2 - 2^-k) = 2^k and a little less, past the reach for k = 4001.
        let near = |k: u64| {
            let tiny = Rational::new(Int::ONE, Int::ONE.checked_shl(k).unwrap()).unwrap();
            let ops = [
                Op::Pi,
                Op::Leaf(0),
                Op::Mul(0, 1),
                Op::Leaf(1),
                Op::Sub(2, 3),
                Op::Tan(4),
            ];
            program(&ops, &[rat(1, 2), tiny]).eval(4_160, &[])
        };
        assert!(near(200).unwrap().is_some());
        assert!(near(4_001).unwrap().is_none());
        // A ball that reaches the pole.
        assert!(near(4_200).is_err());
        // What a large operand may leave out counts: (2^200 + 1/2) pi is past 2^201, 74 bits more
        // than 2^128, so the reach ends 74 bits before.
        let far = |k: u64| {
            let power = |k: u64| Int::ONE.checked_shl(k).unwrap();
            let half = Rational::new(power(201) + Int::ONE, Int::from(2)).unwrap();
            let tiny = Rational::new(Int::ONE, power(k)).unwrap();
            let ops = [
                Op::Pi,
                Op::Leaf(0),
                Op::Mul(0, 1),
                Op::Leaf(1),
                Op::Sub(2, 3),
                Op::Tan(4),
            ];
            program(&ops, &[half, tiny]).eval(4_480, &[]).unwrap()
        };
        assert!(far(3_925).is_some());
        assert!(far(3_927).is_none());
    }

    /// A program, its rationals, its value to 20 places rounded down, and whether the value is
    /// exactly that.
    type Case<'a> = (&'a [Op], &'a [Rational], &'a str);

    #[test]
    fn ball_values_give_their_digits() {
        let modes =
            ["floor", "ceil", "truncate", "nearest"].map(|m| Rounding::from_name(m).unwrap());
        let root = [Op::Leaf(0), Op::Sqrt(0), Op::Neg(1)];
        let cases: [(Case, [&str; 4]); 2] = [
            (
                (&root[..2], &[rat(2, 1)], "sqrt(2)"),
                [
                    "1.41421356237309504880",
                    "1.41421356237309504881",
                    "1.41421356237309504880",
                    "1.41421356237309504880",
                ],
            ),
            (
                (&root, &[rat(3, 1)], "-sqrt(3)"),
                [
                    "-1.73205080756887729353",
                    "-1.73205080756887729352",
                    "-1.73205080756887729352",
                    "-1.73205080756887729353",
                ],
            ),
        ];
        for ((ops, leaves, name), texts) in cases {
            let value = value(ops, leaves, 128).unwrap();
            for (mode, text) in modes.into_iter().zip(texts) {
                // 20 decimals are 66.4 bits, and the intervals give three less than their limit.
                for limit in [75, 131, 1_000] {
                    let digits = value.digits(128, limit, 20, mode).unwrap();
                    assert_eq!(digits, Digits::Certified(text.into()), "{name} {mode:?}");
                }
                for limit in [0, 2, 3, 60] {
                    let digits = value.digits(128, limit, 20, mode).unwrap();
                    assert_eq!(digits, Digits::Undecided, "{name} {mode:?}");
                }
            }
        }
        // sqrt(2)^2 is on a boundary of every mode but the last, and 2^-1 sqrt(2)^2 1/10 on one of
        // the last with no decimals.
        let two = [Op::Leaf(0), Op::Sqrt(0), Op::Mul(1, 1)];
        let value_of_two = value(&two, &[rat(2, 1)], 128).unwrap();
        for mode in &modes[..3] {
            let digits = value_of_two.digits(128, 200, 20, *mode).unwrap();
            assert_eq!(digits, Digits::Undecided);
        }
        let digits = value_of_two.digits(128, 200, 3, modes[3]).unwrap();
        assert_eq!(digits, Digits::Certified("2.000".into()));
        // A ball of 1 + u - 1 to 1 + u + 1 units, all of it past 1. An interval as wide that holds the
        // same value takes up to 3 more on each side: below 1 for u = 3, and not for u = 4.
        let past_one = |units: i64| {
            let ball = Ball {
                mid: Int::from((1 << 20) + units),
                exp: -20,
                rad: Mag::two_pow(-20).unwrap(),
            };
            let value = Value { ball, lost: 0 };
            value.digits(20, 100, 0, modes[0]).unwrap()
        };
        assert_eq!(past_one(3), Digits::Undecided);
        assert_eq!(past_one(4), Digits::Certified("1".into()));
    }

    #[test]
    fn ball_values_say_how_many_bits_they_are_short() {
        // exp(200) = 722597376812574925817747704218932997374 ... is below 2^289: at 64 bits its
        // ball is that many bits wider than the scale, and the intervals lose 161.
        let ops = [Op::Leaf(0), Op::Exp(0)];
        let leaves = [rat(200, 1)];
        let floor = Rounding::from_name("floor").unwrap();
        let first = value(&ops, &leaves, 64).unwrap();
        assert_eq!(first.lost, 161);
        assert_eq!(first.digits(64, 163, 3, floor).unwrap(), Digits::Undecided);
        let Digits::Short(short) = first.digits(64, 228, 3, floor).unwrap() else {
            panic!("the ball has 64 bits of 353");
        };
        assert!((285..300).contains(&short), "{short}");
        let second = value(&ops, &leaves, 64 + short).unwrap();
        let Digits::Certified(text) = second.digits(64, 228, 3, floor).unwrap() else {
            panic!("the ball has the bits that were short");
        };
        let exact = constants::exp_interval(&bi::iv_from_int(&Int::from(200), 600).unwrap(), 600);
        let (twin, _, certified) = bi::iv_to_decimal_rounded(&exact.unwrap(), 3, floor).unwrap();
        assert!(certified);
        assert_eq!(text, twin);
    }

    #[test]
    fn ball_programs_report_domain_errors() {
        let fails = |op: Op, x: Rational| program(&[Op::Leaf(0), op], &[x]).eval(64, &[]).is_err();
        for op in [Op::Sqrt(0), Op::Root(0, 3), Op::Ln(0), Op::PowReal(0, 0)] {
            assert!(fails(op, rat(-1, 1)), "{op:?}");
        }
        for op in [
            Op::Div(0, 0),
            Op::PowInt(0, -2),
            Op::Ln(0),
            Op::PowReal(0, 0),
        ] {
            assert!(fails(op, rat(0, 1)), "{op:?}");
        }
        // A quotient by sqrt(2)^2 - 2, whose ball holds zero.
        let ops = [
            Op::Leaf(0),
            Op::Sqrt(0),
            Op::Mul(1, 1),
            Op::Sub(2, 0),
            Op::Div(0, 3),
        ];
        assert!(program(&ops, &[rat(2, 1)]).eval(64, &[]).is_err());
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
