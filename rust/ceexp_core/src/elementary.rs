//! Optimal enclosures of the elementary functions, bit for bit as `ceexp.compute._elementary`
//! (ADR-0017), and their values at a point for the balls.
//!
//! The optimal enclosure of `f` on `[a, b]` at scale `p` is `[floor(2^p min f), ceil(2^p max
//! f)]`. It depends on `f`, `a`, `b` and `p` alone, so what this module shares with its Python
//! twin is that definition, not the steps. [`fixed`] evaluates `f` at one point with a bound of
//! its error, and this module turns values into ends:
//!
//! - an end is the integer on which the value less and plus its error agree, with more bits
//!   until they do. They come to agree because `f` is transcendental at every dyadic point but
//!   one, by the theorem of Lindemann and Weierstrass, and that point is answered apart. Next to
//!   it `f` can lie within any distance of a multiple of `2^-p`, and its first terms decide;
//! - the second end of a narrow interval comes from the first one and the derivative, without
//!   another evaluation;
//! - an end past `2^CAP` keeps `p + CAP` significant bits: `exp` makes them astronomically long.
//!
//! Exponents and precisions are `i128`, as in [`crate::bin_interval`].

mod fixed;

use crate::KernelError;
use crate::ball::{Ball, Mag};
use crate::bigint::Int;
use crate::bin_interval::{BinInterval, shl, shr_ceil, shr_floor};
use fixed::Turn;
use std::borrow::Cow;
use std::cmp::Ordering;

type Res<T> = Result<T, KernelError>;
type Ends = (Int, Int);

const CAP: i128 = 128;
/// The good bits past the last one of an end, at first; four times as many each time that they
/// do not decide it.
const GUARD: i128 = 16;

/// A value `f` with `|2^w f - v| < 2^err`.
#[derive(Clone, Debug)]
pub(crate) struct Approx {
    pub(crate) v: Int,
    pub(crate) w: i128,
    pub(crate) err: u64,
}

/// `floor(x 2^s)` for `s` of any sign.
fn shift(x: &Int, s: i128) -> Res<Int> {
    if s >= 0 { shl(x, s) } else { shr_floor(x, -s) }
}

fn bits(x: &Int) -> i128 {
    i128::from(x.bit_length())
}

/// `2^k` for `k >= 0`.
fn power_of_two(k: i128) -> Res<Int> {
    shl(&Int::ONE, k)
}

/// Whether the bits of `|x|` from `from` to `to - 1` hold both a 0 and a 1.
fn mixed(x: &Int, from: u64, to: u64) -> bool {
    let limbs = x.magnitude_limbs();
    let limb = |i: u64| limbs.get(i as usize).copied().unwrap_or(0);
    let last = (to - 1) / 64;
    let ones = limb(last) >> ((to - 1) % 64) & 1 == 1;
    (from / 64..=last).rev().any(|i| {
        let mut other = limb(i) ^ if ones { u64::MAX } else { 0 };
        if i == last {
            other &= u64::MAX >> (63 - (to - 1) % 64);
        }
        if i == from / 64 {
            other &= u64::MAX << (from % 64);
        }
        other != 0
    })
}

impl Approx {
    /// The multiples of the unit below and above `f`, which is not one, or `None` if this value
    /// does not decide them. The unit is `2^-p`, and past `2^CAP` the one that leaves `p + CAP`
    /// significant bits.
    fn ends(&self, p: i128) -> Res<Option<Ends>> {
        let z = (bits(&self.v) - self.w - CAP).max(0);
        let Ok(d) = u64::try_from(self.w - p + z) else {
            return Ok(None);
        };
        // Neither all 0 nor all 1 between the error and the unit: no multiple is within reach.
        if d <= self.err || !mixed(&self.v, self.err, d) {
            return Ok(None);
        }
        let below = self.v.shr_floor(d);
        let above = &below + Int::ONE;
        Ok(Some(if z > 0 {
            (shl(&below, z)?, shl(&above, z)?)
        } else {
            (below, above)
        }))
    }
}

// --- Values at a point, and at a second one next to it ----------------------------------------

/// `f(x)` and, when the caller gives a gap `y`, `f(x + y)` by the derivative.
type Values = (Approx, Option<Approx>);

fn exp_values(x: &Int, gap: Option<&Int>, e: i128, want: i128) -> Res<Values> {
    // x < i + 1, so that e^x < 2^(3 i / 2 + 2), and 2^(11 i / 8 + 2) for i < 0.
    let i = shift(x, -e)?.to_i64().ok_or(KernelError::TooLarge)?;
    let i = i128::from(i);
    let above = if i >= 0 { 3 * i / 2 } else { 11 * i / 8 } + 2;
    let first = fixed::exp(x, e, (want + above.min(CAP)).max(8))?;
    let Some(y) = gap else {
        return Ok((first, None));
    };
    // e^(x + y) - e^x lies between y e^x and (y + y^2) e^x.
    let square = bits(&first.v) + 2 * (bits(y) - e);
    let second = Approx {
        v: &first.v + shift(&first.v.checked_mul(y)?, -e)?,
        w: first.w,
        err: err_of_sum(first.err + 1, square),
    };
    Ok((first, Some(second)))
}

/// The bits of `2^a + 2^b` and one unit or two.
fn err_of_sum(a: u64, b: i128) -> u64 {
    a.max(u64::try_from(b).unwrap_or(0)) + 2
}

/// For `x > 0`, and a gap of any sign above `-x / 2`.
fn ln_values(x: &Int, gap: Option<&Int>, e: i128, want: i128) -> Res<Values> {
    let first = fixed::ln(x, e, want)?;
    let Some(y) = gap else {
        return Ok((first, None));
    };
    // ln(x + y) - ln x lies between y / x - (y / x)^2 and y / x.
    let step = shl(y, first.w)?.div_floor(x).ok_or(KernelError::TooLarge)?;
    let square = first.w + 2 * (bits(y) - bits(x) + 1);
    let second = Approx {
        v: &first.v + step,
        w: first.w,
        err: err_of_sum(first.err, square),
    };
    Ok((first, Some(second)))
}

/// For `x > 0`.
fn atan_values(x: &Int, gap: Option<&Int>, e: i128, want: i128) -> Res<Values> {
    let first = fixed::atan(x, e, want)?;
    let Some(y) = gap else {
        return Ok((first, None));
    };
    // The derivative times y, off by less than y^2 / 2.
    let c = (e - first.w).max(0);
    let f = e - c;
    let root = shr_floor(x, c)?;
    let slope = shl(&(power_of_two(2 * f)? + root.checked_mul(&root)?), e)?;
    let step = shl(y, first.w + 2 * f)?
        .div_floor(&slope)
        .ok_or(KernelError::TooLarge)?;
    let second = Approx {
        v: &first.v + step,
        w: first.w,
        err: err_of_sum(first.err, first.w + 2 * (bits(y) - e)),
    };
    Ok((first, Some(second)))
}

/// The angle of the point `(x, y)`, for `y > 0` and any `x`, and with a gap that of `(x + g, y + h)`.
fn angle_values((y, x): (&Int, &Int), gap: Option<(&Int, &Int)>, want: i128) -> Res<Values> {
    let first = fixed::atan2((y, 0), (x, 0), want)?;
    let Some((h, g)) = gap else {
        return Ok((first, None));
    };
    // The step is (x h - y g) / (x^2 + y^2), off by less than the square of |(g, h)| / |(x, y)|.
    let size = bits(x).max(bits(y));
    let c = (size - first.w).max(0);
    let (a, b) = (shr_floor(x, c)?, shr_floor(y, c)?);
    let square = a.checked_mul(&a)? + b.checked_mul(&b)?;
    let turn = a.checked_mul(h)? - b.checked_mul(g)?;
    let step = shl(&turn, first.w)?
        .div_floor(&shl(&square, c)?)
        .ok_or(KernelError::TooLarge)?;
    let far = bits(h).max(bits(g)) - size;
    let second = Approx {
        v: &first.v + step,
        w: first.w,
        err: err_of_sum(first.err, first.w + 2 * far + 3),
    };
    Ok((first, Some(second)))
}

// --- Points next to the one where f takes a dyadic value ---------------------------------------

#[derive(Clone, Copy, PartialEq, Eq)]
enum Function {
    Exp,
    Ln,
    Atan,
    Sin,
    Cos,
    Tan,
}

/// The ends when `f` lies strictly between `base + low` and `base + high` over `2^scale`, if
/// that decides them.
fn near(base: Int, low: &Int, high: &Int, scale: i128, p: i128) -> Res<Option<Ends>> {
    let d = scale - p;
    let (a, b) = (&base + low, base + high);
    let (lo, hi) = if d >= 0 {
        (shr_floor(&a, d)?, shr_ceil(&b, d)?)
    } else {
        (shl(&a, -d)?, shl(&b, -d)?)
    };
    Ok((&hi - &lo == Int::ONE).then_some((lo, hi)))
}

/// The ends at `x = n / 2^e`, or at `1 + x` for `ln`, for `0 < |x| < 1/4`, if the first terms of
/// `f` decide them:
///
/// - `exp x = 1 + x + x^2/2 + r` and `sin x = x - r` with `r` between `x^3/8` and `x^3/4`;
/// - `tan x = x + r`, `atan x = x - r` and `ln(1 + x) = x - x^2/2 + r` with `r` between `x^3/4`
///   and `x^3/2`;
/// - `cos x = 1 - x^2/2 + r` with `r` between `x^4/32` and `x^4/16`.
fn tiny(f: Function, n: &Int, e: i128, p: i128) -> Res<Option<Ends>> {
    let size = bits(n) - e; // |x| < 2^size
    let two = |x: &Int| shl(x, 1);
    if f == Function::Cos {
        if 2 * size <= -p {
            let one = power_of_two(p)?;
            return Ok(Some((&one - &Int::ONE, one)));
        }
        let square = n.checked_mul(n)?;
        let low = square.checked_mul(&square)?;
        let base = shl(&(power_of_two(2 * e + 1)? - square), 2 * e + 4)?;
        let high = two(&low)?;
        return near(base, &low, &high, 4 * e + 5, p);
    }
    if size < -p {
        // f is less than a unit away from its value at x = 0.
        let mut below = if f == Function::Exp {
            power_of_two(p)?
        } else {
            Int::ZERO
        };
        if n.is_negative() {
            below = below - Int::ONE;
        }
        let above = &below + Int::ONE;
        return Ok(Some((below, above)));
    }
    let square = n.checked_mul(n)?;
    let mut rest = square.checked_mul(n)?;
    let base = match f {
        Function::Exp => shl(&(power_of_two(2 * e + 1)? + shl(n, e + 1)? + square), e + 2)?,
        Function::Ln => {
            rest = two(&rest)?;
            shl(&(shl(n, e + 1)? - square), e + 2)?
        }
        _ => {
            if f != Function::Sin {
                rest = two(&rest)?;
            }
            if f != Function::Tan {
                rest = -rest;
            }
            shl(n, 2 * e + 3)?
        }
    };
    let double = two(&rest)?;
    let (low, high) = if rest.is_negative() {
        (&double, &rest)
    } else {
        (&rest, &double)
    };
    near(base, low, high, 3 * e + 3, p)
}

/// Whether [`tiny`] is worth a try for a point below `2^size` away from the dyadic one: at once
/// below `2^-p`, where it needs no arithmetic. A long argument is first tried with as many bits
/// as a short one needs.
fn close(size: i128, e: i128, p: i128, guard: i128) -> bool {
    size < -1 && 3 * size <= -p && (size < -p || guard > GUARD || e <= 4 * p + 256)
}

/// How `n / 2^e > 0` compares with 1.
fn side(n: &Int, e: i128) -> Ordering {
    match (bits(n) - 1).cmp(&e) {
        Ordering::Equal if n.trailing_zeros().map(i128::from) != Some(e) => Ordering::Greater,
        by_length => by_length,
    }
}

/// `n - 2^e` for `n / 2^e` in `[1/2, 2)`, and `None` elsewhere: `2^e` has `e` bits, and `n > 0`
/// may be short.
fn past_one(n: &Int, e: i128) -> Res<Option<Int>> {
    Ok(match bits(n) - e {
        0 | 1 => Some(n - power_of_two(e)?),
        _ => None,
    })
}

/// The gap if `2^-e` times it is so short that its square is far below `2^-p`.
fn narrow(gap: &Int, e: i128, p: i128) -> Option<&Int> {
    (!gap.is_zero() && 2 * (bits(gap) - e) + 8 < -p).then_some(gap)
}

// --- Functions that increase -------------------------------------------------------------------

/// The end below `f(n / 2^e)` and the one above `f((n + gap) / 2^e)`, or `None` where that one
/// takes an evaluation of its own.
fn increasing_at(f: Function, (n, gap): (&Int, &Int), e: i128, p: i128) -> Res<(Int, Option<Int>)> {
    // How far the point lies from the dyadic one, or `None` for `ln` where that is 1/2 or more.
    let away = match f {
        Function::Ln => past_one(n, e)?.map(Cow::Owned),
        _ => Some(Cow::Borrowed(n)),
    };
    let away = away.as_deref();
    let size = away.map_or(0, |away| bits(away) - e);
    // `ln` takes the relative gap.
    let unit = if f == Function::Ln { bits(n) - 1 } else { e };
    let second = narrow(gap, unit, p);
    let point = gap.is_zero();
    let mut guard = GUARD;
    loop {
        if let Some(away) = away.filter(|_| close(size, e, p, guard)) {
            if let Some((low, high)) = tiny(f, away, e, p)? {
                return Ok((low, point.then_some(high)));
            }
        }
        let want = p + guard;
        let (first, other) = match f {
            Function::Exp => exp_values(n, second, e, want)?,
            Function::Ln => ln_values(n, second, e, want)?,
            _ => atan_values(n, second, e, want)?,
        };
        if let Some((low, high)) = first.ends(p)? {
            if point {
                return Ok((low, Some(high)));
            }
            let high = match other {
                Some(other) => other.ends(p)?.map(|ends| ends.1),
                None => None,
            };
            return Ok((low, high));
        }
        guard *= 4;
    }
}

/// The ends for a function that increases. The only dyadic point where it takes a dyadic value is
/// 1 for `ln` and 0 for the others.
fn increasing(f: Function, lo: &Int, hi: &Int, e: i128, p: i128) -> Res<Ends> {
    let dyadic = |n: &Int| match f {
        Function::Ln => side(n, e).is_eq(),
        _ => n.is_zero(),
    };
    let value = || match f {
        Function::Exp => power_of_two(p),
        _ => Ok(Int::ZERO),
    };
    let (low, high) = if dyadic(lo) {
        (value()?, None)
    } else {
        increasing_at(f, (lo, &(hi - lo)), e, p)?
    };
    let high = match high {
        Some(high) => high,
        None if dyadic(hi) => value()?,
        None => increasing_at(f, (hi, &Int::ZERO), e, p)?
            .1
            .ok_or(KernelError::TooLarge)?,
    };
    Ok((low, high))
}

fn into_interval((lo, hi): Ends, p: i128) -> Res<BinInterval> {
    BinInterval::with_bits(lo, hi, p)
}

/// `exp` on `x`, for `p >= 0`.
pub(crate) fn exp(x: &BinInterval, p: i128) -> Res<BinInterval> {
    let e = x.own_bits();
    // Below `-p - 2`, `e^x < 2^-p`.
    let least = int(-p - 2)?;
    let ends = if shr_floor(x.lo(), e)? >= least {
        increasing(Function::Exp, x.lo(), x.hi(), e, p)?
    } else if shr_floor(x.hi(), e)? >= least {
        let high = increasing(Function::Exp, x.hi(), x.hi(), e, p)?.1;
        (Int::ZERO, high)
    } else {
        (Int::ZERO, Int::ONE)
    };
    into_interval(ends, p)
}

/// `ln` on `x > 0`, for `p >= 0`.
pub(crate) fn ln(x: &BinInterval, p: i128) -> Res<BinInterval> {
    into_interval(
        increasing(Function::Ln, x.lo(), x.hi(), x.own_bits(), p)?,
        p,
    )
}

/// `atan` on `x`, for `p >= 0`.
pub(crate) fn atan(x: &BinInterval, p: i128) -> Res<BinInterval> {
    let e = x.own_bits();
    let ends = odd(x.lo(), x.hi(), |a, b| {
        increasing(Function::Atan, a, b, e, p)
    })?;
    into_interval(ends, p)
}

const ACROSS: KernelError =
    KernelError::InvalidArgument("the box reaches the negative real axis from both sides");
const HOLDS_0: KernelError = KernelError::InvalidArgument("the angle of a box that holds 0");

/// The angles in `(-pi, pi]` of the points `(a, b)` with `a` in `x` and `b` in `y`, for `p >= 0`.
pub(crate) fn atan2(y: &BinInterval, x: &BinInterval, p: i128) -> Res<BinInterval> {
    let (e, f) = (y.own_bits(), x.own_bits());
    let (up, across) = (e.max(f) - e, e.max(f) - f);
    let (b0, b1) = (shl(y.lo(), up)?, shl(y.hi(), up)?);
    let x = (shl(x.lo(), across)?, shl(x.hi(), across)?);
    let ends = if b1.is_negative() {
        let (low, high) = angles(&(-b1, -b0), &x, p)?;
        (-high, -low)
    } else if b0.is_negative() {
        if !x.0.is_positive() {
            return Err(ACROSS);
        }
        let low = angles(&(Int::ZERO, -b0), &x, p)?.1;
        (-low, angles(&(Int::ZERO, b1), &x, p)?.1)
    } else {
        angles(&(b0, b1), &x, p)?
    };
    into_interval(ends, p)
}

/// The ends of the angles of a box on the real axis or above it.
fn angles((b0, b1): &Ends, (a0, a1): &Ends, p: i128) -> Res<Ends> {
    if b0.is_zero() && !a0.is_positive() && !a1.is_negative() {
        return Err(HOLDS_0);
    }
    // The angle falls with the abscissa; it grows with the ordinate on the right, and falls on the
    // left.
    let first = (if a1.is_positive() { b0 } else { b1 }, a1);
    let last = (if a0.is_negative() { b0 } else { b1 }, a0);
    let gap = (last.0 - first.0, last.1 - first.1);
    let (low, high) = angle_at(first, &gap, p)?;
    let high = match high {
        Some(high) => high,
        None => angle_at(last, &(Int::ZERO, Int::ZERO), p)?
            .1
            .ok_or(KernelError::TooLarge)?,
    };
    Ok((low, high))
}

/// The end below the angle of the point `(x, y)`, for `y >= 0`, and the one above that of the point a
/// gap away, or `None` where that one takes an evaluation of its own.
fn angle_at((y, x): (&Int, &Int), gap: &Ends, p: i128) -> Res<(Int, Option<Int>)> {
    let point = gap.0.is_zero() && gap.1.is_zero();
    if y.is_zero() || x.is_zero() {
        // The ends of 0, pi/2 or pi.
        let (low, high) = if x.is_positive() {
            (Int::ZERO, Int::ZERO)
        } else {
            let low = fixed::half_turns(if x.is_zero() { 1 } else { 2 }, p)?;
            let high = &low + Int::ONE;
            (low, high)
        };
        return Ok((low, point.then_some(high)));
    }
    let size = bits(y) - bits(x) + 1; // y / |x| < 2^size
    let short = !x.is_negative() && size < -1 && 3 * size <= -p;
    if short && size <= -p {
        return Ok((Int::ZERO, point.then_some(Int::ONE)));
    }
    let far = bits(&gap.0).max(bits(&gap.1)) - bits(x).max(bits(y));
    let second = (!point && 2 * far + 8 < -p).then_some((&gap.0, &gap.1));
    let mut guard = GUARD;
    loop {
        let (first, other) = angle_values((y, x), second, p + guard)?;
        let ends = match first.ends(p)? {
            None if short => tiny_angle(y, x, p)?,
            ends => ends,
        };
        if let Some((low, high)) = ends {
            if point {
                return Ok((low, Some(high)));
            }
            let high = match other {
                Some(other) => other.ends(p)?.map(|ends| ends.1),
                None => None,
            };
            return Ok((low, high));
        }
        guard *= 4;
    }
}

/// The ends of the angle of the point `(x, y)` for `0 < y / x = t < 1/4`, if its first terms decide
/// them: it lies between `t - t^3/2` and `t - t^3/4`.
fn tiny_angle(y: &Int, x: &Int, p: i128) -> Res<Option<Ends>> {
    let (y2, x2) = (y.checked_mul(y)?, x.checked_mul(x)?);
    let cube = x2.checked_mul(x)?;
    let low = shl(&y.checked_mul(&(x2.checked_shl(1)? - &y2))?, p)?;
    let low = low
        .div_floor(&cube.checked_shl(1)?)
        .ok_or(KernelError::TooLarge)?;
    let high = &low + Int::ONE;
    let most = shl(&y.checked_mul(&(x2.checked_shl(2)? - y2))?, p)?;
    let within = most <= high.checked_mul(&cube.checked_shl(2)?)?;
    Ok(within.then_some((low, high)))
}

/// The ends of an odd function that increases, from those on intervals of numbers `>= 0`.
fn odd(lo: &Int, hi: &Int, f: impl Fn(&Int, &Int) -> Res<Ends>) -> Res<Ends> {
    if !lo.is_negative() {
        return f(lo, hi);
    }
    if !hi.is_positive() {
        let (a, b) = f(&-hi, &-lo)?;
        return Ok((-b, -a));
    }
    Ok((-f(&Int::ZERO, &-lo)?.1, f(&Int::ZERO, hi)?.1))
}

// --- Sine, cosine and tangent ------------------------------------------------------------------

/// The quarter turn of a point, and the ends of its sine and cosine.
struct Wave {
    quarter: u64,
    sin: Ends,
    cos: Ends,
}

/// The ends of the sine or the cosine `f`, when `other`, the other one, is below `2^-t` with `2 t >=
/// p`: then `f` lies strictly between `1 - 4^-t` and 1, or between their opposites. The ends of
/// `other` are known, so 0 is not within its error, and its value is below twice `other.v`.
fn by_one(f: &Approx, other: &Approx, p: i128) -> Res<Option<Ends>> {
    if 2 * (other.w - 1 - bits(&other.v)) < p.max(2) {
        return Ok(None);
    }
    let one = power_of_two(p)?;
    let below = &one - Int::ONE;
    Ok(Some(if f.v.is_negative() {
        (-one, -below)
    } else {
        (below, one)
    }))
}

/// The ends of a sine and a cosine, or `None` if their values do not decide them.
fn both_ends(sin: &Approx, cos: &Approx, p: i128) -> Res<Option<(Ends, Ends)>> {
    Ok(match (sin.ends(p)?, cos.ends(p)?) {
        (None, Some(c)) => by_one(sin, cos, p)?.map(|s| (s, c)),
        (Some(s), None) => by_one(cos, sin, p)?.map(|c| (s, c)),
        (s, c) => s.zip(c),
    })
}

/// How many multiples of `pi / 2` lie from one quarter to a later one, a few turns away at most.
fn quarters(from: u64, to: u64) -> u64 {
    to.wrapping_sub(from) & (u64::MAX >> 1)
}

/// The values at `x + gap` from those at `x`, when both lie in the same quarter.
fn turn_on(at: &Turn, gap: &Int, e: i128) -> Res<Option<(Approx, Approx)>> {
    let w = at.sin.w;
    if let Some(left) = &at.left {
        // The angle of the gap, from above, and the errors.
        let reach = shr_ceil(&shl(gap, w)?, e)? + Int::from(4u64);
        if *left <= reach {
            return Ok(None);
        }
    }
    let step = |v: &Int| shift(&v.checked_mul(gap)?, -e);
    let square = w + 2 * (bits(gap) - e);
    let err = err_of_sum(at.sin.err.max(at.cos.err) + 1, square);
    let sin = Approx {
        v: &at.sin.v + step(&at.cos.v)?,
        w,
        err,
    };
    let cos = Approx {
        v: &at.cos.v - step(&at.sin.v)?,
        w,
        err,
    };
    Ok(Some((sin, cos)))
}

/// The wave at `n / 2^e >= 0`, and the ends at `(n + gap) / 2^e` when they take no evaluation of
/// their own and it lies in the same quarter.
fn wave(n: &Int, gap: &Int, e: i128, p: i128) -> Res<(Wave, Option<(Ends, Ends)>)> {
    if n.is_zero() {
        let one = power_of_two(p)?;
        let at = Wave {
            quarter: 0,
            sin: (Int::ZERO, Int::ZERO),
            cos: (one.clone(), one),
        };
        return Ok((at, None));
    }
    let size = bits(n) - e;
    let second = narrow(gap, e, p);
    let mut guard = GUARD;
    loop {
        if close(size, e, p, guard) {
            if let (Some(sin), Some(cos)) =
                (tiny(Function::Sin, n, e, p)?, tiny(Function::Cos, n, e, p)?)
            {
                let quarter = 0;
                return Ok((Wave { quarter, sin, cos }, None));
            }
        }
        if let Some(at) = fixed::sin_cos(n, e, p + guard)? {
            if let Some((sin, cos)) = both_ends(&at.sin, &at.cos, p)? {
                let mut other = None;
                if let Some(gap) = second {
                    if let Some((s, c)) = turn_on(&at, gap, e)? {
                        other = both_ends(&s, &c, p)?;
                    }
                }
                let quarter = at.quarter;
                return Ok((Wave { quarter, sin, cos }, other));
            }
        }
        guard *= 4;
    }
}

/// The ends of the sine and the cosine on `[lo, hi] / 2^e` for `lo >= 0`.
fn waves(lo: &Int, hi: &Int, e: i128, p: i128) -> Res<(Ends, Ends)> {
    let one = power_of_two(p)?;
    let gap = hi - lo;
    if bits(&gap) > e + 3 {
        // 8 or more, and a turn is less.
        let all = (-&one, one);
        return Ok((all.clone(), all));
    }
    let (at, other) = wave(lo, &gap, e, p)?;
    let (mut sin, mut cos) = (at.sin, at.cos);
    if gap.is_zero() {
        return Ok((sin, cos));
    }
    let mut end = at.quarter;
    let (sin2, cos2) = match other {
        Some(other) => other,
        None => {
            let last = wave(hi, &Int::ZERO, e, p)?.0;
            end = last.quarter;
            (last.sin, last.cos)
        }
    };
    let join = |x: &mut Ends, y: Ends| {
        if y.0 < x.0 {
            x.0 = y.0;
        }
        if y.1 > x.1 {
            x.1 = y.1;
        }
    };
    join(&mut sin, sin2);
    join(&mut cos, cos2);
    // At the multiples of pi / 2 inside, one of the two is 1 or -1.
    for k in 1..=quarters(at.quarter, end) {
        match at.quarter.wrapping_add(k) % 4 {
            0 => cos.1 = one.clone(),
            1 => sin.1 = one.clone(),
            2 => cos.0 = -&one,
            _ => sin.0 = -&one,
        }
    }
    Ok((sin, cos))
}

/// `(sin, cos)` on `x`, for `p >= 0`.
pub(crate) fn sin_cos(x: &BinInterval, p: i128) -> Res<(BinInterval, BinInterval)> {
    let (e, lo, hi) = (x.own_bits(), x.lo(), x.hi());
    let negate = |(a, b): Ends| (-b, -a);
    let (sin, cos) = if !lo.is_negative() {
        waves(lo, hi, e, p)?
    } else if !hi.is_positive() {
        let (sin, cos) = waves(&-hi, &-lo, e, p)?;
        (negate(sin), cos)
    } else {
        // The sine is odd and the cosine even.
        let (sin, cos) = waves(&Int::ZERO, &-lo, e, p)?;
        let (sin2, cos2) = waves(&Int::ZERO, hi, e, p)?;
        let sin = negate(sin);
        (
            (sin.0.min(sin2.0), sin.1.max(sin2.1)),
            (cos.0.min(cos2.0), cos.1.max(cos2.1)),
        )
    };
    Ok((into_interval(sin, p)?, into_interval(cos, p)?))
}

/// The tangent from the sine and the cosine; `None` if the cosine may be 0.
fn tangent(sin: &Approx, cos: &Approx) -> Res<Option<Approx>> {
    let left = cos.v.abs() - power_of_two(i128::from(cos.err))?;
    if !left.is_positive() {
        return Ok(None);
    }
    let w = sin.w;
    let v = shl(&sin.v, w)?
        .div_floor(&cos.v)
        .ok_or(KernelError::TooLarge)?;
    // |sin / cos - v| < (2^sin.err + (|v| + 1) 2^cos.err) / left + 1, over the units of each.
    let above = (i128::from(sin.err) + w).max(bits(&v) + 1 + i128::from(cos.err));
    let err = u64::try_from(above + 2 - bits(&left)).unwrap_or(0) + 1;
    Ok(Some(Approx { v, w, err }))
}

/// The quarter of `n / 2^e >= 0`, the end below its tangent and the one above that of `(n + gap) /
/// 2^e`, or `None` where it takes an evaluation of its own.
fn tan_at(n: &Int, gap: &Int, e: i128, p: i128) -> Res<(u64, Int, Option<Int>)> {
    let point = gap.is_zero();
    if n.is_zero() {
        return Ok((0, Int::ZERO, point.then_some(Int::ZERO)));
    }
    let size = bits(n) - e;
    let second = narrow(gap, e, p);
    let (mut guard, mut more) = (GUARD, 0);
    loop {
        if close(size, e, p, guard) {
            if let Some((low, high)) = tiny(Function::Tan, n, e, p)? {
                return Ok((0, low, point.then_some(high)));
            }
        }
        if let Some(at) = fixed::sin_cos(n, e, p + guard + more)? {
            // A cosine of 2^-lost takes 2 lost bits from the quotient.
            let lost = at.cos.w - bits(&at.cos.v);
            let lost = (2 * lost).min(lost + CAP);
            if lost > more + 4 {
                more = lost;
                continue;
            }
            if let Some(value) = tangent(&at.sin, &at.cos)? {
                if let Some((low, high)) = value.ends(p)? {
                    if point {
                        return Ok((at.quarter, low, Some(high)));
                    }
                    let mut other = None;
                    if let Some(gap) = second {
                        if let Some((s, c)) = turn_on(&at, gap, e)? {
                            if let Some(value) = tangent(&s, &c)? {
                                other = value.ends(p)?.map(|ends| ends.1);
                            }
                        }
                    }
                    return Ok((at.quarter, low, other));
                }
            }
        }
        guard *= 4;
    }
}

/// `tan` on `x`, for `p >= 0`: refused as a division by zero if a pole lies in `x`.
pub(crate) fn tan(x: &BinInterval, p: i128) -> Res<BinInterval> {
    const POLE: KernelError = KernelError::DivisionByZero("interval divisor contains zero");
    let e = x.own_bits();
    let ends = odd(x.lo(), x.hi(), |lo, hi| {
        let gap = hi - lo;
        if bits(&gap) > e + 2 {
            // 4 or more, and the poles are pi apart.
            return Err(POLE);
        }
        let (quarter, low, high) = tan_at(lo, &gap, e, p)?;
        if let Some(high) = high {
            return Ok((low, high));
        }
        let (end, _, high) = tan_at(hi, &Int::ZERO, e, p)?;
        // The poles are the odd multiples of pi / 2.
        let between = quarters(quarter, end);
        if between > 1 || between == 1 && end % 2 == 1 {
            return Err(POLE);
        }
        Ok((low, high.ok_or(KernelError::TooLarge)?))
    })?;
    into_interval(ends, p)
}

// --- Powers ------------------------------------------------------------------------------------

/// The ends at `x^(y / 2^f)` for `x = n / 2^e > 0` when that is a dyadic number of at most about
/// `2 (p + CAP)` bits.
fn exact_power(n: &Int, e: i128, y: &Int, f: i128, p: i128) -> Res<Option<Ends>> {
    let zeros = |x: &Int| i128::from(x.trailing_zeros().unwrap_or(0));
    // x = n 2^k with n odd.
    let k = zeros(n);
    let mut n = shr_floor(n, k)?;
    let k = k - e;
    if y.is_zero() || n == Int::ONE && k == 0 {
        let one = power_of_two(p)?;
        return Ok(Some((one.clone(), one)));
    }
    // The exponent is y / 2^f with y odd, or f = 0.
    let r = f.min(zeros(y));
    let (y, f) = (shr_floor(y, r)?, f - r);
    // x has fewer than 2^64 bits, so nothing but 1 has more than 64 square roots.
    if f > 64 || k.rem_euclid(1 << f) != 0 {
        return Ok(None);
    }
    if n != Int::ONE {
        if y.is_negative() {
            return Ok(None);
        }
        for _ in 0..f {
            // An odd square is 1 modulo 8.
            if n.magnitude_limbs()[0] % 8 != 1 {
                return Ok(None);
            }
            let root = n.isqrt().ok_or(KernelError::TooLarge)?;
            if root.checked_mul(&root)? != n {
                return Ok(None);
            }
            n = root;
        }
        if n != Int::ONE {
            // More bits than an end keeps.
            let long = y.checked_mul(&Int::from(n.bit_length() - 1))? >= int(p + CAP)?;
            if long {
                return Ok(None);
            }
            n = n.checked_pow(y.to_u64().ok_or(KernelError::TooLarge)?)?;
        }
    }
    // The value is n 2^k.
    let k = i128::from(y.to_i64().ok_or(KernelError::TooLarge)?) * (k >> f);
    let z = (bits(&n) + k - CAP).max(0);
    let d = k + p - z;
    if d >= 0 {
        let value = shl(&n, d + z)?;
        return Ok(Some((value.clone(), value)));
    }
    Ok(Some((
        shl(&shr_floor(&n, -d)?, z)?,
        shl(&shr_ceil(&n, -d)?, z)?,
    )))
}

fn int(v: i128) -> Res<Int> {
    i64::try_from(v)
        .map(Int::from)
        .map_err(|_| KernelError::TooLarge)
}

/// A point `(x / 2^e, y / 2^f)` of the base and the exponent.
type Corner<'a> = (&'a Int, &'a Int);

/// The end below `x^y` at a corner, and the one above it at a second corner, where it is not
/// less, or `None` where that one takes an evaluation of its own.
fn power_at(
    (x, y): Corner<'_>,
    (x2, y2): Corner<'_>,
    (e, f): (i128, i128),
    p: i128,
) -> Res<(Int, Option<Int>)> {
    let point = x == x2 && y == y2;
    if let Some((low, high)) = exact_power(x, e, y, f, p)? {
        return Ok((low, point.then_some(high)));
    }
    let grows = y.is_positive() == side(x, e).is_gt();
    let size = bits(y) - f;
    // |ln x| < long, and |ln x| < 2^log, as |ln x| <= 2 |x - 1| from 1/2 on.
    let long = (bits(x) - e).abs() + 1;
    let log = match past_one(x, e)? {
        Some(past) => bits(&past) - e + 1,
        None => bits(&int(long)?),
    };
    if log + size < -p {
        // |y ln x| < 2^-(p + 1)
        let one = power_of_two(p)?;
        let below = &one - &Int::ONE;
        return Ok(if grows {
            let above = &one + Int::ONE;
            (one, point.then_some(above))
        } else {
            (below, point.then_some(one))
        });
    }
    // x^y < 2^k, or it is past the cap.
    let k = if grows {
        let above = shift(&y.abs().checked_mul(&int(long)?)?, -f)?;
        above.to_i64().map_or(CAP, |v| CAP.min(i128::from(v) + 1))
    } else {
        0
    };
    let gap = x2 - x;
    // |gap / x| < 2^part, and y2 ln x2 - y ln x < 2^(wide + 2), by the steps in x and in y.
    let part = if gap.is_zero() {
        -p - f - 9
    } else {
        bits(&gap) - bits(x) + 1
    };
    let by_x = part + bits(y).max(bits(y2));
    let by_y = bits(&(y2 - y)) + bits(&int(long)?);
    let wide = by_x.max(by_y) - f;
    let both = !point && part < 0 && 2 * wide + 12 < -p;
    let gap = Some(&gap).filter(|gap| both && !gap.is_zero());
    let mut guard = GUARD;
    loop {
        let (a, b) = ln_values(x, gap, e, p + guard + k + size.max(0) + 4)?;
        let w = a.w + f;
        let t = y.checked_mul(&a.v)?;
        if shift(&t, -w)? < int(-p - 2)? {
            // x^y < 2^-p
            if point {
                return Ok((Int::ZERO, Some(Int::ONE)));
            }
            return Ok((Int::ZERO, None));
        }
        let other = if both {
            let b = b.as_ref().unwrap_or(&a);
            Some((y2.checked_mul(&b.v)? - &t, b.err))
        } else {
            None
        };
        let step = other.as_ref().map(|(step, _)| step);
        let zero = Int::ZERO;
        let step = step.map(|step| if step.is_negative() { &zero } else { step });
        let (first, second) = exp_values(&t, step, w, p + guard)?;
        // e^t grows by less than 2 e^t times the error of t, |y| 2^err over 2^w.
        let spread = |value: Approx, err: u64, y: &Int| {
            let by_t = bits(&value.v) + 2 + bits(y) + i128::from(err) - w;
            Approx {
                err: err_of_sum(value.err, by_t),
                ..value
            }
        };
        let first = spread(first, a.err, y);
        if let Some((low, high)) = first.ends(p)? {
            if point {
                return Ok((low, Some(high)));
            }
            let mut high = None;
            if let (Some(second), Some((_, err))) = (second, other) {
                let y = if y2.abs() > y.abs() { y2 } else { y };
                let second = spread(second, a.err.max(err) + 1, y);
                high = second.ends(p)?.map(|ends| ends.1);
            }
            return Ok((low, high));
        }
        guard *= 4;
    }
}

/// `x^y` for `x > 0` and `p >= 0`.
pub(crate) fn power(x: &BinInterval, y: &BinInterval, p: i128) -> Res<BinInterval> {
    let scales = (x.own_bits(), y.own_bits());
    let (lo, hi, y_lo, y_hi) = (x.lo(), x.hi(), y.lo(), y.hi());
    let (first, last) = (side(lo, scales.0), side(hi, scales.0));
    // y ln x is monotone in x and in y, so its extremes are at corners.
    let (low, high): (Vec<Corner<'_>>, Vec<Corner<'_>>) = if !y_lo.is_negative() {
        (
            vec![(lo, if first.is_ge() { y_lo } else { y_hi })],
            vec![(hi, if last.is_ge() { y_hi } else { y_lo })],
        )
    } else if !y_hi.is_positive() {
        (
            vec![(hi, if last.is_ge() { y_lo } else { y_hi })],
            vec![(lo, if first.is_ge() { y_hi } else { y_lo })],
        )
    } else {
        // A side of 1 that the interval does not reach adds no corner.
        let pick = |above, below| {
            let mut out = Vec::new();
            if last.is_gt() {
                out.push(above);
            }
            if first.is_lt() {
                out.push(below);
            }
            if out.is_empty() {
                out.push((lo, y_lo));
            }
            out
        };
        (pick((hi, y_lo), (lo, y_hi)), pick((hi, y_hi), (lo, y_lo)))
    };
    if let ([a], [b]) = (&low[..], &high[..]) {
        let (below, above) = power_at(*a, *b, scales, p)?;
        let above = match above {
            Some(above) => above,
            None => power_at(*b, *b, scales, p)?
                .1
                .ok_or(KernelError::TooLarge)?,
        };
        return into_interval((below, above), p);
    }
    let mut ends: Option<Ends> = None;
    for &corner in &low {
        let below = power_at(corner, corner, scales, p)?.0;
        ends = Some(match ends {
            Some((a, b)) => (a.min(below), b),
            None => (below, Int::ZERO),
        });
    }
    let (below, mut above) = ends.ok_or(KernelError::TooLarge)?;
    for &corner in &high {
        let value = power_at(corner, corner, scales, p)?.1;
        above = above.max(value.ok_or(KernelError::TooLarge)?);
    }
    into_interval((below, above), p)
}

// --- Points for the balls ----------------------------------------------------------------------

/// The good bits that the value at the midpoint of a ball has past those of the ball.
const SPARE: i128 = 4;

impl Approx {
    fn into_ball(self) -> Res<Ball> {
        let exp = i64::try_from(-self.w).map_err(|_| KernelError::TooLarge)?;
        let rad = Mag::two_pow(exp.saturating_add(self.err as i64))?;
        Ok(Ball {
            mid: self.v,
            exp,
            rad,
        })
    }
}

/// `pi` with `prec` good bits, as a ball, from the limbs that stay between calls.
pub(crate) fn pi_at(prec: u64) -> Res<Ball> {
    fixed::Constant::QuarterPi.ball(prec)
}

/// `e`, as [`pi_at`].
pub(crate) fn e_at(prec: u64) -> Res<Ball> {
    fixed::Constant::QuarterE.ball(prec)
}

/// `ln 2`, as [`pi_at`].
pub(crate) fn ln2_at(prec: u64) -> Res<Ball> {
    fixed::Constant::Ln2.ball(prec)
}

/// `exp(mid 2^exp)` with `prec` good bits, as a ball.
pub(crate) fn exp_at(mid: &Int, exp: i64, prec: u64) -> Res<Ball> {
    if mid.is_zero() {
        return Ok(Ball::from_int(Int::ONE));
    }
    fixed::exp(mid, -i128::from(exp), i128::from(prec) + SPARE)?.into_ball()
}

/// `ln(mid 2^exp)` for `mid > 0` with `prec` good bits after the point, as a ball.
pub(crate) fn ln_at(mid: &Int, exp: i64, prec: u64) -> Res<Ball> {
    fixed::ln(mid, -i128::from(exp), i128::from(prec) + SPARE)?.into_ball()
}

/// `atan(mid 2^exp)` with `prec` good bits after the point, as a ball.
pub(crate) fn atan_at(mid: &Int, exp: i64, prec: u64) -> Res<Ball> {
    if mid.is_zero() {
        return Ok(Ball::from_int(Int::ZERO));
    }
    let at = fixed::atan(&mid.abs(), -i128::from(exp), i128::from(prec) + SPARE)?.into_ball()?;
    Ok(if mid.is_negative() { at.neg() } else { at })
}

/// The angle in `(-pi, pi]` of the point `(x 2^f, y 2^e)`, other than 0, with `prec` good bits after
/// the point, as a ball.
pub(crate) fn atan2_at((y, e): (&Int, i64), (x, f): (&Int, i64), prec: u64) -> Res<Ball> {
    if y.is_zero() {
        return if x.is_negative() {
            pi_at(prec)
        } else {
            Ok(Ball::from_int(Int::ZERO))
        };
    }
    let want = i128::from(prec) + SPARE;
    let at = fixed::atan2((&y.abs(), -i128::from(e)), (x, -i128::from(f)), want)?.into_ball()?;
    Ok(if y.is_negative() { at.neg() } else { at })
}

/// The sine and the cosine of `mid 2^exp` with `prec` good bits after the point, as balls.
pub(crate) fn sin_cos_at(mid: &Int, exp: i64, prec: u64) -> Res<(Ball, Ball)> {
    if mid.is_zero() {
        return Ok((Ball::from_int(Int::ZERO), Ball::from_int(Int::ONE)));
    }
    let mut want = i128::from(prec) + SPARE;
    let at = loop {
        if let Some(at) = fixed::sin_cos(&mid.abs(), -i128::from(exp), want)? {
            break at;
        }
        want *= 2;
    };
    let (sin, cos) = (at.sin.into_ball()?, at.cos.into_ball()?);
    Ok((if mid.is_negative() { sin.neg() } else { sin }, cos))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::series_oracle::{self as oracle, Fixed, Random, optimal};

    fn iv(lo: i64, hi: i64, e: u64) -> BinInterval {
        BinInterval::with_bits(Int::from(lo), Int::from(hi), e.into()).unwrap()
    }

    #[test]
    fn a_value_decides_its_ends_when_its_error_fits_between_them() {
        for (err, d) in (0..6).flat_map(|err| (0..9).map(move |d| (err, d))) {
            let (unit, error) = (1 << d, 1 << err);
            for v in -600i64..=600 {
                // The cell of the unit `2^d` that holds `v`, and whether the error stays inside.
                let below = v.div_euclid(unit);
                let (low, high) = (below * unit, (below + 1) * unit);
                let at = Approx {
                    v: Int::from(v),
                    w: 40 + d,
                    err,
                };
                match at.ends(40).unwrap() {
                    Some(ends) => {
                        assert!(
                            low <= v - error && v + error <= high,
                            "{v}, 2^{err} of 2^{d}"
                        );
                        assert_eq!(ends, (Int::from(below), Int::from(below + 1)));
                    }
                    None => assert!(
                        v - error <= low || high <= v + error,
                        "{v}, 2^{err} of 2^{d}"
                    ),
                }
            }
        }
        // Across limbs: `2^200 + 2^65 + 1` is 1 past a multiple of `2^65`, and `2^64 + 1` past one
        // of `2^66`.
        let v = &(power_of_two(200).unwrap() + power_of_two(65).unwrap()) + &Int::ONE;
        assert!(!mixed(&v, 1, 65) && mixed(&v, 0, 65) && mixed(&v, 1, 66) && mixed(&v, 64, 66));
        assert!(!mixed(&(power_of_two(130).unwrap() - Int::ONE), 3, 130));
    }

    #[test]
    fn a_short_sine_decides_its_cosine() {
        let w = 9;
        let at = |v: i64, err: u64| Approx {
            v: Int::from(v),
            w: w.into(),
            err,
        };
        for (v, err) in (-512i64..=512).flat_map(|v| (0..5).map(move |err| (v, err))) {
            // `f^2 = 1 - o^2` over `4^w`, for the largest `|o|` that its value and error allow.
            let most = v.abs() + (1 << err);
            let (f, other) = (at(500, 3), at(v, err));
            for p in 0..=w {
                let Some(known) = other.ends(p.into()).unwrap() else {
                    continue;
                };
                let below = (1i64 << p) - 1;
                match by_one(&f, &other, p.into()).unwrap() {
                    Some(ends) => {
                        assert!((1 << (2 * w)) - most * most >= (below << (w - p)).pow(2));
                        assert_eq!(ends, (Int::from(below), Int::from(below + 1)));
                        let minus = by_one(&at(-500, 3), &other, p.into()).unwrap();
                        assert_eq!(minus, Some((Int::from(-below - 1), Int::from(-below))));
                        // It does not matter which of the two is the sine.
                        let both = |sin, cos| both_ends(sin, cos, p.into()).unwrap().unwrap();
                        assert_eq!(both(&f, &other), (ends.clone(), known.clone()));
                        assert_eq!(both(&other, &f), (known, ends));
                    }
                    // It refuses a number only if its square is above `2^-(p + 4)`.
                    None => assert!(most * most > 1 << (2 * w - 4 - p.max(2)), "{v}, 2^{err}"),
                }
            }
        }
    }

    /// They take the time of their own bits: `2^e` would not fit in memory.
    #[test]
    fn short_numbers_at_huge_scales() {
        for e in [1 << 20, 1 << 40, i64::MAX as u64] {
            for p in [0u64, 1, 64, 1000] {
                let (bits, one) = (i128::from(p), power_of_two(p.into()).unwrap());
                let around = |base: &Int, x: BinInterval, below: i64, above: i64| {
                    let ends = (base - Int::from(below), base + Int::from(above));
                    assert_eq!((x.lo(), x.hi()), (&ends.0, &ends.1), "2^-{e} at {p}");
                };
                for (lo, hi) in [(1, 1), (3, 5), (-2, -1), (-1, 3)] {
                    let x = iv(lo, hi, e);
                    let (below, above) = (i64::from(lo < 0), i64::from(hi > 0));
                    around(&one, exp(&x, bits).unwrap(), below, above);
                    let (sin, cos) = sin_cos(&x, bits).unwrap();
                    around(&one, cos, 1, 0);
                    for value in [sin, tan(&x, bits).unwrap(), atan(&x, bits).unwrap()] {
                        around(&Int::ZERO, value, below, above);
                    }
                    // A power of 3 / 4, and of numbers far from 1 with a smaller exponent still.
                    around(&one, power(&iv(3, 3, 2), &x, bits).unwrap(), above, below);
                    around(&one, power(&iv(3, 3, 0), &x, bits).unwrap(), below, above);
                    around(
                        &one,
                        power(&iv(3, 3, 1 << 20), &x, bits).unwrap(),
                        above,
                        below,
                    );
                }
                for n in [1, 3] {
                    let value = ln(&iv(n, n, e), bits).unwrap();
                    assert!(
                        optimal(&value, &oracle::ln(n, e, p + 128)),
                        "ln {n}/2^{e} at {p}"
                    );
                }
            }
        }
        // The root of degree 2^38 of 2^-(2^40).
        let root = power(&iv(1, 1, 1 << 40), &iv(1, 1, 38), 64).unwrap();
        assert_eq!(
            (root.lo(), root.hi()),
            (&Int::from(1u64 << 60), &Int::from(1u64 << 60))
        );
    }

    /// A number of up to `size` bits with any sign, 0 and the powers of 2 among them.
    fn coordinate(rng: &mut Random, size: u64) -> i64 {
        let v = match rng.below(5) {
            0 => 0,
            1 => 1 << rng.below(size),
            _ => rng.below(1 << size) as i64,
        };
        if rng.below(2) == 0 { v } else { -v }
    }

    #[test]
    fn the_angle_of_a_point_turns_it_onto_the_axis() {
        let mut rng = Random(560);
        for round in 0..2_000 {
            let size = [2, 5, 20, 40][round % 4];
            let (y, x) = (coordinate(&mut rng, size), coordinate(&mut rng, size));
            let p = [0, 1, 7, 30, 50][rng.below(5) as usize];
            let at = format!("({x}, {y}) at {p}");
            // The coordinates may come at two scales.
            let up = rng.below(4);
            let got = atan2(&iv(y, y, 9), &iv(x << up, x << up, 9 + up), p.into());
            if y == 0 && x == 0 {
                assert_eq!(got.unwrap_err(), HOLDS_0);
                continue;
            }
            let got = got.unwrap();
            let (low, high) = (got.lo().to_i64().unwrap(), got.hi().to_i64().unwrap());
            if y == 0 && x > 0 {
                assert_eq!((low, high), (0, 0), "{at}");
                continue;
            }
            // Turned back by its angle, the point falls on the axis: by the lower end it is left
            // above, and by the upper one below.
            assert_eq!(high - low, 1, "{at}");
            for (end, side) in [(low, 1), (high, -1)] {
                let (sin, cos) = oracle::sin_cos(end, p, 160);
                let ordinate = cos.times(y).add(&sin.times(x).neg());
                assert_eq!(ordinate.sign(), side, "{at}");
                assert!(cos.times(x).add(&sin.times(y)).sign() > 0, "{at}");
            }
        }
    }

    #[test]
    fn the_angles_of_a_box_are_those_of_its_corners() {
        let mut rng = Random(561);
        let (mut across, mut holds_0) = (0, 0);
        for round in 0..4_000 {
            let size = [3, 12, 40][round % 3];
            let mut side = || {
                let low = coordinate(&mut rng, size);
                let most = [1, 2, 4, 1 << (size / 2), 1 << size][rng.below(5) as usize];
                (low, low + rng.below(most) as i64)
            };
            let ((b0, b1), (a0, a1)) = (side(), side());
            let p = [0, 3, 30, 64, 90, 200][rng.below(6) as usize];
            let got = atan2(&iv(b0, b1, 7), &iv(a0, a1, 7), p);
            let at = format!("[{a0}, {a1}] x [{b0}, {b1}] at {p}");
            if b0 < 0 && b1 >= 0 && a0 <= 0 {
                assert_eq!(got.unwrap_err(), ACROSS, "{at}");
                across += 1;
            } else if b0 == 0 && a0 <= 0 && a1 >= 0 {
                assert_eq!(got.unwrap_err(), HOLDS_0, "{at}");
                holds_0 += 1;
            } else {
                let corners: Vec<Ends> = [(b0, a0), (b0, a1), (b1, a0), (b1, a1)]
                    .map(|(b, a)| atan2(&iv(b, b, 7), &iv(a, a, 7), p).unwrap())
                    .map(|corner| (corner.lo().clone(), corner.hi().clone()))
                    .to_vec();
                let low = corners.iter().map(|ends| &ends.0).min().unwrap();
                let high = corners.iter().map(|ends| &ends.1).max().unwrap();
                let got = got.unwrap();
                assert_eq!((got.lo(), got.hi()), (low, high), "{at}");
            }
        }
        assert!(across > 100 && holds_0 > 10, "{across}, {holds_0}");
    }

    #[test]
    fn small_angles_are_decided_by_their_first_terms() {
        for k in [1, 3, 4, 20, 60] {
            for (n, d) in [(1, 1), (1, 3), (3, 1), (5, 7)] {
                for p in [0, 1, 9, 64, 100, 300] {
                    // The angle of (d, n / 2^k), just below the quotient, against more bits of it.
                    let (y, x) = (iv(n, n, k), iv(d, d, 0));
                    let (got, fine) = (atan2(&y, &x, p).unwrap(), atan2(&y, &x, p + 400).unwrap());
                    let at = format!("{n}/{d}/2^{k} at {p}");
                    assert_eq!(got.width_ulps(), Int::ONE, "{at}");
                    assert!(*got.lo() == fine.lo().shr_floor(400), "{at}");
                }
            }
        }
    }

    #[test]
    fn next_to_the_points_with_a_dyadic_value() {
        for k in [3, 4, 9, 16, 17, 21, 22, 23, 31, 32, 33, 48, 60] {
            for num in [1, -1, 3, -3] {
                for p in [0u64, 1, 8, 64, 65, 200] {
                    let at = format!("{num}/2^{k} at {p}");
                    let (x, bits) = (iv(num, num, k), i128::from(p));
                    // The first terms agree with their function to `x^4`.
                    let w = p + 4 * k + 64;
                    let (sin, cos) = sin_cos(&x, bits).unwrap();
                    let (s, c) = oracle::sin_cos(num, k, w);
                    assert!(optimal(&sin, &s) && optimal(&cos, &c), "sin, cos {at}");
                    assert!(
                        optimal(&exp(&x, bits).unwrap(), &oracle::exp(num, k, w)),
                        "exp {at}"
                    );
                    let got = atan(&x, bits).unwrap();
                    assert!(optimal(&got, &oracle::atan(num, k, w)), "atan {at}");
                    let one = (1 << k) + num;
                    let got = ln(&iv(one, one, k), bits).unwrap();
                    assert!(optimal(&got, &oracle::ln(one, k, w)), "ln {at}");
                    // `tan x` is above `x` by between `x^3 / 4` and `x^3 / 2`: `sin x / cos x`.
                    let tan = tan(&x, bits).unwrap();
                    let (s, c) = sin_cos(&x, w.into()).unwrap();
                    let times = |a: &Int, b: &Int| a.checked_mul(b).unwrap();
                    let scaled = |s: &Int| shl(s, bits).unwrap();
                    let (low, high) = if num > 0 {
                        (c.hi(), c.lo())
                    } else {
                        (c.lo(), c.hi())
                    };
                    assert!(times(tan.lo(), low) <= scaled(s.hi()), "tan {at}");
                    assert!(times(tan.hi(), high) >= scaled(s.lo()), "tan {at}");
                    assert_eq!(tan.width_ulps(), Int::ONE, "tan {at}");
                }
            }
        }
    }

    #[test]
    fn next_to_a_multiple_of_a_quarter_turn() {
        // `num / 2^d` lies within `2^-55` of `k pi / 2` for `k` = 1, 2, 3, 6, 7 and 11: one of the
        // two functions is within `2^-111` of 1 or -1.
        for (num, d) in [
            (7_074_237_752_028_440, 52),
            (7_074_237_752_028_440, 51),
            (1_358_253_648_389_460_533, 58),
            (1_358_253_648_389_460_533, 57),
            (49_519_664_264_199_082, 52),
            (77_816_615_272_312_843, 52),
        ] {
            for p in [0u64, 1, 8, 54, 64, 108, 112, 120, 150, 300] {
                let (s, c) = oracle::sin_cos(num, d, p + 200);
                for sign in [1, -1] {
                    let x = iv(sign * num, sign * num, d);
                    let (sin, cos) = sin_cos(&x, p.into()).unwrap();
                    let sin = match sign {
                        1 => sin,
                        _ => BinInterval::with_bits(-sin.hi(), -sin.lo(), p.into()).unwrap(),
                    };
                    assert!(optimal(&sin, &s) && optimal(&cos, &c), "{num}/2^{d} at {p}");
                }
            }
        }
    }

    /// Boxes of every width, from a point on.
    fn boxes() -> impl Iterator<Item = (i64, i64)> {
        let starts = [
            1i64,
            77_777,
            1 << 20,
            1_647_099,
            4_941_297,
            3 << 20,
            20_000_003,
        ];
        let widths = [
            0i64,
            1,
            3,
            1_000,
            1 << 14,
            1 << 19,
            1 << 20,
            3_000_000,
            6 << 20,
            7 << 20,
        ];
        starts
            .into_iter()
            .flat_map(move |lo| widths.map(|width| (lo, lo + width)))
    }

    #[test]
    fn functions_that_increase_take_the_ends_of_an_interval() {
        for (lo, hi) in boxes() {
            for (e, p) in [(20, 0), (20, 16), (20, 64), (44, 32), (20, 300)] {
                let join = |f: fn(&BinInterval, i128) -> Res<BinInterval>, lo: i64, hi: i64| {
                    let (a, b) = (f(&iv(lo, lo, e), p).unwrap(), f(&iv(hi, hi, e), p).unwrap());
                    let hull = BinInterval::with_bits(a.lo().clone(), b.hi().clone(), p).unwrap();
                    assert_eq!(
                        f(&iv(lo, hi, e), p).unwrap(),
                        hull,
                        "[{lo}, {hi}] / 2^{e} at {p}"
                    );
                };
                join(ln, lo, hi);
                for f in [exp, atan] {
                    join(f, lo, hi);
                    join(f, -hi, -lo);
                    join(f, -lo, hi);
                    join(f, 0, hi);
                }
            }
        }
    }

    #[test]
    fn waves_reach_one_where_a_multiple_of_a_quarter_turn_lies_inside() {
        const STEPS: i64 = 64;
        for (lo, hi) in boxes()
            .chain(boxes().map(|(lo, hi)| (-hi, -lo)))
            .chain([(-77_777, 1 << 20)])
        {
            for p in [8i128, 40, 200] {
                let waves = sin_cos(&iv(lo, hi, 20), p).unwrap();
                let at = |x: i64| sin_cos(&iv(x, x, 20), p).unwrap();
                let (first, last) = (at(lo), at(hi));
                let samples: Vec<_> = (0..=STEPS)
                    .map(|i| at(lo + (hi - lo) * i / STEPS))
                    .collect();
                let one = power_of_two(p).unwrap();
                // Near an extreme, some sample is closer to it than half a step, `7 / 128`.
                let close = &one - shr_ceil(&one, 9).unwrap();
                let check =
                    |got: &BinInterval, part: fn(&(BinInterval, BinInterval)) -> &BinInterval| {
                        let low = samples.iter().map(|s| part(s).lo().clone()).min().unwrap();
                        let high = samples.iter().map(|s| part(s).hi().clone()).max().unwrap();
                        let end = |a: &Int, b: &Int, extreme: &Int, near: bool| {
                            *a == *b || *a == *extreme && near
                        };
                        let least = part(&first).lo().min(part(&last).lo());
                        let most = part(&first).hi().max(part(&last).hi());
                        assert!(*got.lo() <= low && high <= *got.hi(), "[{lo}, {hi}] at {p}");
                        assert!(
                            end(got.lo(), least, &-&one, low <= -&close),
                            "[{lo}, {hi}] at {p}"
                        );
                        assert!(
                            end(got.hi(), most, &one, high >= close),
                            "[{lo}, {hi}] at {p}"
                        );
                    };
                check(&waves.0, |s| &s.0);
                check(&waves.1, |s| &s.1);
            }
        }
    }

    #[test]
    fn large_ends_keep_their_first_bits() {
        // `e^200`, between `2^288` and `2^289`, keeps `p + 128` bits, down to `2^(161 - p)`.
        for p in [0i128, 30, 64] {
            let got = exp(&iv(200, 200, 0), p).unwrap();
            let unit = power_of_two(161).unwrap();
            assert!(oracle::contains(&got, &oracle::exp(200, 0, 400)));
            assert_eq!(got.width_ulps(), unit);
            assert!(got.lo().divmod_floor(&unit).unwrap().1.is_zero());
        }
        // `e^88 < 2^127` keeps every bit after the point.
        assert_eq!(exp(&iv(88, 88, 0), 5).unwrap().width_ulps(), Int::ONE);
        // Far below 1, no more than its size: `e^x` for `x = -10^6` in no time.
        let least = exp(&iv(-1_000_000, -999_999, 0), 64).unwrap();
        assert_eq!((least.lo(), least.hi()), (&Int::ZERO, &Int::ONE));
    }

    #[test]
    fn powers_of_boxes_take_their_corners() {
        let point = |x: i64, y: i64, p: i128| power(&iv(x, x, 6), &iv(y, y, 5), p).unwrap();
        for (x, y) in [
            ((3, 5), (1, 9)),
            ((3, 5), (-9, 9)),
            ((40, 200), (-9, 9)),
            ((40, 200), (3, 4)),
            ((64, 65), (-70, 1)),
            ((63, 64), (0, 0)),
            ((100, 1_000), (-300, -299)),
            ((64, 64), (-5, 5)),
        ] {
            for p in [0, 10, 64, 130] {
                let got = power(&iv(x.0, x.1, 6), &iv(y.0, y.1, 5), p).unwrap();
                let corners = [(x.0, y.0), (x.0, y.1), (x.1, y.0), (x.1, y.1)];
                let corners = corners.map(|(x, y)| point(x, y, p));
                let low = corners.iter().map(|c| c.lo()).min().unwrap();
                let high = corners.iter().map(|c| c.hi()).max().unwrap();
                assert_eq!((got.lo(), got.hi()), (low, high), "{x:?}^{y:?} at {p}");
            }
        }
        // `(9 / 4)^(3 / 2) = 27 / 8`, `(1 / 4)^(-3 / 2) = 8`, and roots that are not exact.
        for p in [0u64, 2, 3, 64] {
            let got = power(&iv(9, 9, 2), &iv(3, 3, 1), p.into()).unwrap();
            let value = Int::from(27).checked_shl(p).unwrap();
            assert_eq!(
                (got.lo(), got.hi()),
                (&value.shr_floor(3), &value.shr_ceil(3))
            );
            let got = power(&iv(1, 1, 2), &iv(-3, -3, 1), p.into()).unwrap();
            let value = Int::from(8).checked_shl(p).unwrap();
            assert_eq!((got.lo(), got.hi()), (&value, &value));
            for n in [2i64, 3, 8, 10, 24, 26] {
                let got = power(&iv(n, n, 0), &iv(1, 1, 1), p.into()).unwrap();
                let square = |x: &Int| x.checked_mul(x).unwrap();
                let scaled = Int::from(n).checked_shl(2 * p).unwrap();
                assert!(square(got.lo()) < scaled && scaled < square(got.hi()));
                assert_eq!(got.width_ulps(), Int::ONE, "sqrt {n} at {p}");
            }
        }
    }

    // --- Balls ---------------------------------------------------------------------------------
    //
    // Named `ball_...`: the CI job `miri` runs the tests of ceexp_core whose names hold `ball`.

    /// The precisions of the tests of the balls: a few under Miri, which interprets each operation
    /// of the integer engine.
    fn precisions() -> &'static [u64] {
        if cfg!(miri) {
            &[2, 40]
        } else {
            &[2, 17, 64, 100, 257, 1_000, 4_096]
        }
    }

    fn ball(num: i64, d: u64) -> Ball {
        Ball {
            mid: Int::from(num),
            exp: -(d as i64),
            rad: Mag::ZERO,
        }
    }

    /// The ball holds the value of the oracle and is a few units wide at `bits` significant bits.
    fn check(got: &Ball, expected: &Fixed, bits: u64, what: &str) {
        let iv = got.to_bin_interval(bits).unwrap();
        assert!(oracle::contains(&iv, expected), "{what} at {bits}");
        let magnitude = iv.hi().abs().max(iv.lo().abs()).max(Int::ONE);
        let most = magnitude.bit_length().saturating_sub(bits).max(1) + 3;
        let width = iv.width_ulps();
        assert!(width.bit_length() <= most, "{what} at {bits}: {width}");
    }

    #[test]
    fn ball_functions_of_a_point_hold_the_oracle_within_a_few_units() {
        // Points of both signs, tiny ones, and past `ln 2` and several quarter turns.
        let all = [
            (0, 0),
            (1, 0),
            (-1, 3),
            (5, 3),
            (-11, 2),
            (3, 1),
            (7, 0),
            (-9, 0),
            (1, 40),
            (-1, 40),
            (100, 0),
            (-200, 0),
        ];
        let points = if cfg!(miri) { &all[3..5] } else { &all[..] };
        for &bits in precisions() {
            for &(num, d) in points {
                let x = ball(num, d);
                let of = |f: &str| format!("{f}({num}/2^{d})");
                // The terms of an alternating series grow up to `e^|x|` before they cancel.
                let w = bits + 64 + 3 * (num.unsigned_abs() >> d);
                check(
                    &x.exp(bits).unwrap(),
                    &oracle::exp(num, d, w),
                    bits,
                    &of("exp"),
                );
                check(
                    &x.atan(bits).unwrap(),
                    &oracle::atan(num, d, w),
                    bits,
                    &of("atan"),
                );
                let (sin, cos) = x.sin_cos(bits).unwrap();
                let (s, c) = oracle::sin_cos(num, d, w);
                check(&sin, &s, bits, &of("sin"));
                check(&cos, &c, bits, &of("cos"));
                if num > 0 {
                    check(
                        &x.ln(bits).unwrap(),
                        &oracle::ln(num, d, w),
                        bits,
                        &of("ln"),
                    );
                }
            }
        }
    }

    #[test]
    fn ball_functions_of_huge_and_tiny_arguments() {
        let two = |exp: i64| Ball::from_dyadic(Int::ONE, exp);
        let holds = |b: &Ball, x: &Ball| {
            let (b, x) = (
                b.to_exact_interval().unwrap(),
                x.to_exact_interval().unwrap(),
            );
            b.lo() <= x.lo() && x.hi() <= b.hi()
        };
        for &bits in precisions() {
            // `ln e^x = x`, far past the 128 bits that an interval keeps before the point.
            let x = two(40);
            let back = x.exp(bits + 60).unwrap().ln(bits + 60).unwrap();
            assert!(holds(&back, &x) && back.rad.exp <= 1, "{bits}: {back:?}");
            // `sin^2 x + cos^2 x = 1` for `x = 2^1000`.
            let (sin, cos) = two(1_000).sin_cos(bits).unwrap();
            let sum = sin.sqr(bits).unwrap().add(&cos.sqr(bits).unwrap(), bits);
            assert!(holds(&sum.unwrap(), &two(0)), "{bits}");
            // `e^x`, `cos x` and `atan x` for `x = 2^-1000`.
            let x = two(-1_000);
            assert!(holds(&x.exp(bits).unwrap(), &two(0)) || bits > 1_000);
            assert!(holds(&x.cos(bits).unwrap(), &two(0)) || bits > 2_000);
            let gap = x.atan(bits).unwrap().sub(&x, bits).unwrap();
            assert!(holds(&gap, &Ball::from_int(Int::ZERO)) || bits > 2_000);
        }
        // An exponential whose exponent has no room is refused.
        assert!(matches!(two(62).exp(64), Err(KernelError::TooLarge)));
        assert!(matches!(two(70).neg().exp(64), Err(KernelError::TooLarge)));
    }
}
