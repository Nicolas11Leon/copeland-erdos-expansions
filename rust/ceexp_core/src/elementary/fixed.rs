//! The elementary functions of a dyadic point, in fixed point on limbs.
//!
//! A *fraction* of `n` limbs is a little-endian slice that stands for the number its limbs make
//! over `B^n`, with `B = 2^64`: a number in `[0, 1)`. Its *unit* is `B^-n`, and errors are
//! counted in units. A value is *short by less than `c`* when the exact one exceeds it by less
//! than `c` units and is not below it. `docs/elementary_functions.md` proves every bound.
//!
//! - [`taylor`] sums the series of `e^z`, `sinh z / z`, `sin z / z` and `cos z` with the same
//!   loop: blocks of terms that share one product of two fractions, and divisors of one limb.
//! - The exponential takes `x` modulo `ln 2`, halves the rest and undoes it with squarings. The
//!   sine and the cosine take `x` modulo `pi / 4` and undo the halvings on `1 - cos`, where no
//!   bit is lost to a cancellation.
//! - From [`SPLIT_EXP`] and [`SPLIT_COS`] limbs on, [`splitting::wave`] takes the first bits of `z`.
//! - `ln` and `atan` correct a guess of a quarter of the limbs with one exponential, or one
//!   sine and cosine, of full length. The correction is measured, so any guess below the value
//!   will do; the first one comes from a table of 65 limbs.
//!
//! `ln 2` and `pi / 4` stay between calls ([`Constant`]).

use std::borrow::Cow;
use std::sync::OnceLock;

use super::Approx;
use crate::KernelError;
use crate::ball::{Ball, Mag};
use crate::bigint::{Int, limb, mul_limbs, sqr_limbs};
use crate::constants;
use crate::splitting::{self, both};
use crate::tune::tuned;

type Res<T> = Result<T, KernelError>;

// --- Crossovers ----------------------------------------------------------------------------
//
// They change the time of a result, never its value. `benchmarks/calibrate_thresholds.py`
// measures all of them again.

/// The exponential goes through `sinh`, with half the terms and a square root, from this many
/// limbs on.
const SINH_FROM: usize = tuned(option_env!("CEEXP_TUNE_EXP_SINH"), 24, 2, 1024);
/// `ln` corrects the guess of its table itself up to this many limbs.
const LN_TABLE_TO: usize = tuned(option_env!("CEEXP_TUNE_LN_TABLE"), 12, 4, 64);
/// `atan` does so up to this many.
const ATAN_TABLE_TO: usize = tuned(option_env!("CEEXP_TUNE_ATAN_TABLE"), 20, 4, 64);
/// An argument of `n` limbs is halved until it is below `2^-(this + sqrt n)`, for the
/// exponential and for the sine and the cosine.
const EXP_HALVINGS: usize = tuned(option_env!("CEEXP_TUNE_EXP_HALVINGS"), 8, 4, 32);
const COS_HALVINGS: usize = tuned(option_env!("CEEXP_TUNE_COS_HALVINGS"), 6, 2, 32);
/// From this many limbs on, the exponential, and the sine and the cosine, take the first bits of their
/// argument by binary splitting,
const SPLIT_EXP: usize = tuned(option_env!("CEEXP_TUNE_SPLIT_EXP"), 320, 128, 65_536);
const SPLIT_COS: usize = tuned(option_env!("CEEXP_TUNE_SPLIT_COS"), 576, 128, 65_536);
/// those before the place `64 n / SPLIT_REST`, and the rest goes by a series of few terms.
const SPLIT_REST: usize = tuned(option_env!("CEEXP_TUNE_SPLIT_REST"), 512, 16, 8192);

fn exp_halvings(n: usize) -> u64 {
    (EXP_HALVINGS + n.isqrt()) as u64
}

fn cos_halvings(n: usize) -> u64 {
    (COS_HALVINGS + n.isqrt()) as u64
}

/// The terms of a block of [`taylor`] for a sum of `terms`: an even number, near the one that
/// takes the fewest products.
fn block(terms: usize) -> usize {
    ((terms / 2).isqrt() + 2) & !1
}

/// The values of [`exp`] and [`ln`] at `n` limbs are off by less than `2^exp_loss(n)` units.
fn exp_loss(n: usize) -> u64 {
    exp_halvings(n) + 4
}

/// Those of [`sin_cos`] and [`atan`], by less than `2^cos_loss(n)`.
fn cos_loss(n: usize) -> u64 {
    2 * cos_halvings(n) + 4
}

/// The least length, of 2 limbs or more, whose fractions keep `want` bits past the `loss`.
fn length(want: i128, loss: fn(usize) -> u64) -> Res<usize> {
    constants::within_limit(want)?;
    let mut n = usize::try_from(want / 64 + 1).unwrap_or(0).max(2);
    while 64 * (n as i128) < want + i128::from(loss(n)) {
        n += 1;
    }
    Ok(n)
}

// --- Limbs ---------------------------------------------------------------------------------

/// `n` zero limbs, or the refusal of the allocation.
fn zeros(n: usize) -> Res<Vec<u64>> {
    let mut out = Vec::new();
    out.try_reserve_exact(n).map_err(|_| KernelError::Alloc)?;
    out.resize(n, 0);
    Ok(out)
}

/// The buffers that the steps of an evaluation share.
#[derive(Default)]
struct Work {
    buf: Vec<u64>,
    scratch: Vec<u64>,
}

impl Work {
    /// `len` limbs, with what the last step left in them, and the scratch of the products.
    fn room(&mut self, len: usize) -> Res<(&mut [u64], &mut Vec<u64>)> {
        if self.buf.len() < len {
            let more = len - self.buf.len();
            self.buf
                .try_reserve_exact(more)
                .map_err(|_| KernelError::Alloc)?;
            self.buf.resize(len, 0);
        }
        Ok((&mut self.buf[..len], &mut self.scratch))
    }
}

/// The length of `x` without its zero limbs at the top.
fn significant(x: &[u64]) -> usize {
    x.iter().rposition(|&v| v != 0).map_or(0, |i| i + 1)
}

/// The zero bits at the top of `x`.
fn leading_zeros(x: &[u64]) -> u64 {
    let len = significant(x);
    let top = if len > 0 {
        x[len - 1].leading_zeros()
    } else {
        0
    };
    64 * (x.len() - len) as u64 + u64::from(top)
}

/// Fills `out` with `floor(x 2^s)`, which must fit.
fn place(out: &mut [u64], x: &[u64], s: i128) {
    out.fill(0);
    let words = usize::try_from(s.unsigned_abs() / 64).unwrap_or(usize::MAX);
    let bits = (s.unsigned_abs() % 64) as u32;
    if s >= 0 {
        if x.is_empty() {
            return;
        }
        let (low, high) = out[words..].split_at_mut(x.len());
        if bits == 0 {
            low.copy_from_slice(x);
        } else {
            let above = limb::shl_bits(low, x, bits);
            if above != 0 {
                high[0] = above;
            }
        }
    } else if let Some(x) = x.get(words..) {
        // The top limb of `x` may leave none.
        for (i, v) in out.iter_mut().enumerate().take(x.len()) {
            let above = x.get(i + 1).copied().unwrap_or(0);
            // Two shifts, since `bits` may be 0.
            *v = x[i] >> bits | above << 1 << (63 - bits);
        }
    }
}

/// `x := floor(x / 2^s)`.
fn shift_right(x: &mut [u64], s: u64) {
    let words = usize::try_from(s / 64).unwrap_or(usize::MAX).min(x.len());
    if words > 0 {
        x.copy_within(words.., 0);
        let kept = x.len() - words;
        x[kept..].fill(0);
    }
    let bits = s % 64;
    if bits > 0 {
        let mut above = 0;
        for v in x.iter_mut().rev() {
            (*v, above) = (*v >> bits | above, *v << (64 - bits));
        }
    }
}

/// `x := 1 - x` for a fraction `x > 0`; 0 stays 0.
fn complement(x: &mut [u64]) {
    let mut carry = true;
    for v in x {
        (*v, carry) = (!*v).overflowing_add(u64::from(carry));
    }
}

/// `x := c - x`, for two fractions `x <= c` of the same length.
fn subtract_from(x: &mut [u64], c: &[u64]) {
    // Modulo 1.
    complement(x);
    limb::add_n_in(x, c);
}

/// `x += y`, or `x -= y`, for a `y` no longer than `x` and a result that fits.
fn add_or_sub(x: &mut [u64], y: &[u64], subtract: bool) {
    let (low, high) = x.split_at_mut(y.len());
    let mut carry = if subtract {
        limb::sub_n_in(low, y)
    } else {
        limb::add_n_in(low, y)
    };
    for v in high {
        if carry == 0 {
            break;
        }
        let (next, over) = if subtract {
            v.overflowing_sub(carry)
        } else {
            v.overflowing_add(carry)
        };
        (*v, carry) = (next, u64::from(over));
    }
}

/// `x -= 2^k` units, or 0 when `x` is not above that.
fn lower(x: &mut [u64], k: u64) {
    if 64 * x.len() as u64 - leading_zeros(x) > k {
        let at = (k / 64) as usize;
        add_or_sub(&mut x[at..], &[1 << (k % 64)], true);
    } else {
        x.fill(0);
    }
}

/// `a := floor(a / c)`, with room in `t`.
fn divide(a: &mut [u64], c: u64, t: &mut [u64]) {
    let t = &mut t[..a.len()];
    t.copy_from_slice(a);
    limb::divrem_1(a, t, c);
}

/// `isqrt` of the number that some limbs make.
fn root(x: &[u64]) -> Res<Int> {
    Int::from_limbs_le(x).isqrt().ok_or(KernelError::TooLarge)
}

// --- Constants -----------------------------------------------------------------------------

/// `ln 2`, `pi / 4` and `e / 4`: fractions with the top bit set, rounded down. They stay between
/// calls at the lengths `FIRST 2^k` for `k < LEVELS`: less than a megabyte and a half each, with
/// every level in use.
#[derive(Clone, Copy)]
pub(super) enum Constant {
    Ln2,
    QuarterPi,
    QuarterE,
}

const FIRST: usize = 20;
const LEVELS: usize = 13;
static LN2: [OnceLock<Vec<u64>>; LEVELS] = [const { OnceLock::new() }; LEVELS];
static QUARTER_PI: [OnceLock<Vec<u64>>; LEVELS] = [const { OnceLock::new() }; LEVELS];
static QUARTER_E: [OnceLock<Vec<u64>>; LEVELS] = [const { OnceLock::new() }; LEVELS];

impl Constant {
    /// Its first limb.
    fn top(self) -> u64 {
        match self {
            Constant::Ln2 => 0xb172_17f7_d1cf_79ab,
            Constant::QuarterPi => 0xc90f_daa2_2168_c234,
            Constant::QuarterE => 0xadf8_5458_a2bb_4a9a,
        }
    }

    /// Its first `n >= 1` limbs.
    fn limbs(self, n: usize) -> Res<Cow<'static, [u64]>> {
        let level = n.div_ceil(FIRST).next_power_of_two().trailing_zeros() as usize;
        let kept = match self {
            Constant::Ln2 => &LN2,
            Constant::QuarterPi => &QUARTER_PI,
            Constant::QuarterE => &QUARTER_E,
        };
        let Some(cell) = kept.get(level) else {
            return self.compute(n).map(Cow::Owned);
        };
        let all = match cell.get() {
            Some(all) => all,
            None => {
                let all = self.compute(FIRST << level)?;
                cell.get_or_init(|| all)
            }
        };
        Ok(Cow::Borrowed(&all[all.len() - n..]))
    }

    fn compute(self, n: usize) -> Res<Vec<u64>> {
        let bits = 64 * n as i128;
        let iv = match self {
            Constant::Ln2 => constants::ln2(bits)?,
            Constant::QuarterPi => constants::pi(bits - 2)?,
            Constant::QuarterE => constants::e(bits - 2)?,
        };
        Ok(iv.lo().magnitude_limbs().to_vec())
    }

    /// The constant (`ln 2`, `pi` or `e`) by its first limbs, for `prec` bits, with one unit of the
    /// last one as the radius.
    pub(super) fn ball(self, prec: u64) -> Res<Ball> {
        let n = prec.div_ceil(64).max(1);
        let scale = match self {
            Constant::Ln2 => 0,
            Constant::QuarterPi | Constant::QuarterE => 2,
        };
        let exp = scale - i64::try_from(n * 64).map_err(|_| KernelError::TooLarge)?;
        Ok(Ball {
            mid: Int::from_limbs_le(&self.limbs(n as usize)?),
            exp,
            rad: Mag::two_pow(exp)?,
        })
    }
}

/// `|x| = q c + r` for `x = v / 2^e` and a constant `c`: the low limb of `q`, and `r` as a
/// fraction of `n` limbs, not above that of `c` and off by less than 1.1 units.
fn reduce(v: &Int, e: i128, n: usize, c: Constant) -> Res<(u64, Vec<u64>)> {
    let size = i128::from(v.bit_length()) - e;
    if size > 62 {
        constants::within_limit(size + 64 * n as i128)?;
        // `q` has as many bits as `|x|`, which `c` takes besides those of `r`.
        let extra = size as usize / 64 + 2;
        let c = Int::from_limbs_le(&c.limbs(n + extra)?);
        let x = super::shift(&v.abs(), 64 * (n + extra) as i128 - e)?;
        let (q, r) = x.divmod_floor(&c).ok_or(KernelError::TooLarge)?;
        let mut out = zeros(n)?;
        place(&mut out, r.magnitude_limbs(), -64 * extra as i128);
        return Ok((q.magnitude_limbs().first().copied().unwrap_or(0), out));
    }
    // One limb before the point and `n + 1` after it.
    let mut r = zeros(n + 2)?;
    place(&mut r, v.magnitude_limbs(), 64 * (n as i128 + 1) - e);
    let mut q = 0;
    if r[n + 1] > 0 || r[n] >= c.top() {
        let c = c.limbs(n + 1)?;
        // From the two limbs at the top, the quotient or at most 2 less.
        let head = u128::from(r[n + 1]) << 64 | u128::from(r[n]);
        q = (head / (u128::from(c[n]) + 1)) as u64;
        let (low, high) = r.split_at_mut(n + 1);
        high[0] -= limb::submul_1(low, &c, q);
        while high[0] > 0 || low.iter().rev().ge(c.iter().rev()) {
            high[0] -= limb::sub_n_in(low, &c);
            q += 1;
        }
    }
    r.copy_within(1..=n, 0);
    r.truncate(n);
    Ok((q, r))
}

// --- Series --------------------------------------------------------------------------------

/// The sum of `y^k / (d(1) ... d(k))` for `k >= 0`, or of `(-1)^k` times that.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Series {
    /// `e^z`: `y = z`, `d(k) = k`.
    Exp,
    /// `sinh z / z`: `y = z^2`, `d(k) = 2 k (2 k + 1)`.
    Sinh,
    /// `sin z / z`: the same with alternating signs.
    Sin,
    /// `cos z`: `y = z^2`, `d(k) = 2 k (2 k - 1)`, with alternating signs.
    Cos,
}

impl Series {
    fn alternates(self) -> bool {
        matches!(self, Series::Sin | Series::Cos)
    }

    #[inline]
    fn divisor(self, k: u64) -> u64 {
        match self {
            Series::Exp => k,
            Series::Sinh | Series::Sin => 2 * k * (2 * k + 1),
            Series::Cos => 2 * k * (2 * k - 1),
        }
    }

    /// How many terms after the first one a sum of `n` limbs takes, for `y < 2^-(per / 64)`: the
    /// next one is at most half a unit.
    fn terms(self, n: usize, per: u64) -> usize {
        let goal = 64 * (64 * n as u64 + 1);
        let (mut k, mut sum) = (0, 0);
        loop {
            // `64 log2 d` from below: linear between two powers of 2.
            let d = self.divisor(k + 1);
            let a = u64::from(d.ilog2());
            sum += per + (a << 6) + ((d << 6) >> a) - 64;
            if sum >= goal {
                return k as usize;
            }
            k += 1;
        }
    }
}

/// `p` such that the fraction `x` is below `2^-(p / 64)`, or is 0: within 8 of the largest.
fn smallness(x: &[u64]) -> u64 {
    let len = significant(x);
    if len == 0 {
        return 64 * 64 * x.len() as u64;
    }
    let top = x[len - 1];
    let zeros = u64::from(top.leading_zeros());
    // The 7 leading bits, which the top limb may share with the next one. The rest is below `(h +
    // 1) / 128`, and `log2(1 + u) < u + 0.0861` for `0 <= u <= 1`.
    let next = if len > 1 { x[len - 2] } else { 0 };
    let h = ((u128::from(top) << 64 | u128::from(next)) << zeros >> 121) as u64;
    64 * (64 * (x.len() - len) as u64 + zeros) + 121u64.saturating_sub(h)
}

/// Leaves the sum of `series` at the fraction `z < 1 / 8` (`1 / 32` for `Exp`) in the first `n +
/// 1` limbs of `work`: a fraction and, above it, the limb before the point.
///
/// Horner's scheme by blocks of `m` terms, from the last one. `acc` holds `c (1 + s)`, where `s`
/// is the sum of the terms from `k + 1` on, over the power of `y` that starts the block and
/// times the divisors up to `d(k)`. A term adds a power of `y` times `c`; the first one of a
/// block, the 1 that is there already, takes a product by `y^m`; and `c` gathers the divisors
/// while they fit a limb. The limbs of `acc` below `lo` stand for less than one unit of the sum,
/// and stay 0.
///
/// The sum is short by less than 3 units for `Exp` and 2 for `Sinh`, and off by less than 2 for
/// `Sin` and 2.5 for `Cos`.
fn taylor(series: Series, z: &[u64], work: &mut Work) -> Res<()> {
    let n = z.len();
    let squared = series != Series::Exp;
    let per = smallness(z) << u32::from(squared);
    let last = series.terms(n, per);
    let m = block(last);
    let (buf, scratch) = work.room(3 * n + 3 + m * n)?;
    let (acc, buf) = buf.split_at_mut(n + 1);
    let (t, powers) = buf.split_at_mut(2 * n + 2);
    // `y^j` in the limbs from `(j - 1) n` on.
    if squared {
        sqr_limbs(&mut t[..2 * n], z, scratch)?;
        powers[..n].copy_from_slice(&t[n..2 * n]);
    } else {
        powers[..n].copy_from_slice(z);
    }
    for j in 2..=m.min(last) {
        let (have, next) = powers.split_at_mut((j - 1) * n);
        if j % 2 == 0 {
            sqr_limbs(&mut t[..2 * n], &have[(j / 2 - 1) * n..j / 2 * n], scratch)?;
        } else {
            mul_limbs(&mut t[..2 * n], &have[(j - 2) * n..], &have[..n], scratch)?;
        }
        next[..n].copy_from_slice(&t[n..2 * n]);
    }
    // `y^k < B^-below(k)`.
    let below = |k: usize| (k as u64 * per / (64 * 64)) as usize;
    let mut first = last / m * m;
    let mut lo = below(first).min(n - 1);
    acc.fill(0);
    acc[n] = 1;
    let mut c = 1u64;
    for k in (1..=last).rev() {
        if k == first {
            first -= m;
            let to = below(first).min(n - 1);
            let top = n.saturating_sub(below(m)).max(to + 1);
            let len = (n + 1 - lo) + (top - to);
            let power = &powers[(m - 1) * n + to..(m - 1) * n + top];
            mul_limbs(&mut t[..len], &acc[lo..], power, scratch)?;
            acc[to..=top].copy_from_slice(&t[n - lo..len]);
            acc[top + 1..].fill(0);
            acc[n] += c;
            lo = to;
        } else {
            let j = k - first;
            let power = &powers[(j - 1) * n + lo..j * n];
            if series.alternates() && j % 2 == 1 {
                acc[n] -= limb::submul_1(&mut acc[lo..n], power, c);
            } else {
                acc[n] += limb::addmul_1(&mut acc[lo..n], power, c);
            }
        }
        // The terms, but not the 1, are now over one more divisor.
        let d = series.divisor(k as u64);
        match c.checked_mul(d) {
            Some(more) if more < 1 << 62 => {
                acc[n] += more - c;
                c = more;
            }
            _ => {
                divide(&mut acc[lo..], c, t);
                acc[n] += d - 1;
                c = d;
            }
        }
    }
    if c > 1 {
        divide(acc, c, t);
    }
    Ok(())
}

/// Adds to `sum` the terms after the first one of `x + x v / (1 + step) + x v^2 / (1 + 2 step) +
/// ...`, or of that sum with alternating signs, for two fractions `x` and `v` below `2^-48`. Off
/// by less than `2 n + 4` units.
fn add_powers(
    sum: &mut [u64],
    x: &[u64],
    v: &[u64],
    step: u64,
    alternating: bool,
    work: &mut Work,
) -> Res<()> {
    let n = sum.len();
    debug_assert!(64 * (n - x.len()) as u64 + leading_zeros(x) >= 48);
    let v = &v[..significant(v)];
    let mut len = significant(x);
    let (buf, scratch) = work.room(3 * n)?;
    let (p, t) = buf.split_at_mut(n);
    p[..len].copy_from_slice(&x[..len]);
    let mut k = 1;
    while len + v.len() > n {
        // `h` limbs of the product stay, and `h` limbs of each factor decide them, short by less
        // than 3 units.
        let h = len + v.len() - n;
        mul_limbs(
            &mut t[..2 * h],
            &p[len - h..len],
            &v[v.len() - h..],
            scratch,
        )?;
        p[..h].copy_from_slice(&t[h..2 * h]);
        len = significant(&p[..h]);
        limb::divrem_1(&mut t[..len], &p[..len], 1 + k * step);
        add_or_sub(sum, &t[..len], alternating && k % 2 == 1);
        k += 1;
    }
    Ok(())
}

// --- Exponential ---------------------------------------------------------------------------

/// Halves `z` and takes its first bits off, for binary splitting: their blocks, and how many times it was
/// halved, no more than `halvings`. `None` for a `z` of fewer than `limbs`, or with so many zeros at the top
/// that the series alone is faster.
fn split(z: &mut [u64], limbs: usize, halvings: u64) -> Res<Option<(Vec<splitting::Bits>, u64)>> {
    let (n, zeros) = (z.len(), leading_zeros(z));
    // The rest needs no halvings.
    let end = halvings + (64 * n / SPLIT_REST) as u64;
    if n < limbs || zeros >= end {
        return Ok(None);
    }
    let s = splitting::SHORT.saturating_sub(zeros);
    shift_right(z, s);
    let mut x = Int::from_limbs_le(z);
    let blocks = splitting::blocks(&mut x, 64 * n as u64, end)?;
    fill(z, &x);
    Ok(Some((blocks, s)))
}

/// `z := x` for `0 <= x < B^n`, or the last `n` limbs of a larger one.
fn fill(z: &mut [u64], x: &Int) {
    let x = x.magnitude_limbs();
    let len = x.len().min(z.len());
    z[..len].copy_from_slice(&x[..len]);
    z[len..].fill(0);
}

/// `1 + z`, over `B^n`.
fn one_plus(z: &[u64]) -> Int {
    let mut limbs = z.to_vec();
    limbs.push(1);
    Int::from_limbs_le(&limbs)
}

/// `z := e^z - 1` for a fraction `z < ln 2`, short by less than `10.1 2^exp_halvings(n)` units.
fn exp_m1(z: &mut [u64], work: &mut Work) -> Res<()> {
    let Some((blocks, s)) = split(z, SPLIT_EXP, exp_halvings(z.len()))? else {
        return exp_m1_series(z, work);
    };
    let bits = 64 * z.len() as u64;
    let (wave, ()) = both(
        bits,
        || splitting::wave(&blocks, bits, false),
        || exp_m1_series(z, work),
    )?;
    fill(z, &wave.real(&one_plus(z), &Int::ZERO)?);
    square(z, s, work)
}

/// The same by a series alone.
fn exp_m1_series(z: &mut [u64], work: &mut Work) -> Res<()> {
    let n = z.len();
    let s = exp_halvings(n).saturating_sub(leading_zeros(z));
    shift_right(z, s);
    if n < SINH_FROM {
        taylor(Series::Exp, z, work)?;
        z.copy_from_slice(&work.buf[..n]);
    } else {
        // `S = sinh z`, and `e^z - 1 = S + (sqrt(1 + S^2) - 1)`.
        taylor(Series::Sinh, z, work)?;
        let (buf, scratch) = work.room(3 * n + 3)?;
        let (acc, t) = buf.split_at_mut(n + 1);
        mul_limbs(&mut t[..2 * n], &acc[..n], z, scratch)?;
        limb::add_n_in(z, &t[n..2 * n]);
        sqr_limbs(&mut t[..2 * n], z, scratch)?;
        t[2 * n] = 1;
        let cosh = root(&t[..=2 * n])?;
        limb::add_n_in(z, &cosh.magnitude_limbs()[..n]);
    }
    square(z, s, work)
}

/// `z := (1 + z)^(2^s) - 1`, a fraction too.
fn square(z: &mut [u64], s: u64, work: &mut Work) -> Res<()> {
    let n = z.len();
    let (t, scratch) = work.room(2 * n)?;
    for _ in 0..s {
        // `(1 + f)^2 = 1 + 2 f + f^2`.
        sqr_limbs(t, z, scratch)?;
        let (double, square) = t.split_at_mut(n);
        limb::add_n(double, z, z);
        limb::add_n(z, double, square);
    }
    Ok(())
}

/// `e^x` for `x = v / 2^e`, with `want` good bits in all. Refused from `|x| = 2^62` on.
pub(super) fn exp(v: &Int, e: i128, want: i128) -> Res<Approx> {
    if i128::from(v.bit_length()) - e > 62 {
        return Err(KernelError::TooLarge);
    }
    let n = length(want, exp_loss)?;
    // `x = k ln 2 + z`.
    let (q, mut z) = reduce(v, e, n, Constant::Ln2)?;
    let mut k = i128::from(q);
    if v.is_negative() {
        subtract_from(&mut z, &Constant::Ln2.limbs(n)?);
        k = -k - 1;
    }
    exp_m1(&mut z, &mut Work::default())?;
    z.push(1);
    Ok(Approx {
        v: Int::from_limbs_le(&z),
        w: 64 * n as i128 - k,
        err: exp_loss(n),
    })
}

// --- Sine and cosine -----------------------------------------------------------------------

/// `(sin z, cos z)` over `B^n` for a fraction `z <= pi / 4`, which it overwrites. Both are off by
/// less than `2^cos_loss(n)` units, even when `z` is off by 2, and `(cos, sin)` points `z` away
/// from the axis to within half of that.
fn rotation(z: &mut [u64], work: &mut Work) -> Res<(Int, Int)> {
    let Some((blocks, s)) = split(z, SPLIT_COS, cos_halvings(z.len()))? else {
        return rotation_series(z, work);
    };
    let bits = 64 * z.len() as u64;
    let (wave, (sin, cos)) = both(
        bits,
        || splitting::wave(&blocks, bits, true),
        || rotation_series(z, work),
    )?;
    let real = wave.real(&cos, &sin)?;
    if s == 0 {
        return Ok((wave.imaginary(&cos, &sin)?, real));
    }
    fill(z, &real);
    double(z, s, work)
}

/// The same by a series alone.
fn rotation_series(z: &mut [u64], work: &mut Work) -> Res<(Int, Int)> {
    let n = z.len();
    let s = cos_halvings(n).saturating_sub(leading_zeros(z));
    if s > 0 {
        shift_right(z, s);
        taylor(Series::Cos, z, work)?;
        z.copy_from_slice(&work.buf[..n]);
        return double(z, s, work);
    }
    // `sin z = z (sin z / z)` and `cos z = sqrt(1 - sin^2 z)`: neither loses a bit.
    taylor(Series::Sin, z, work)?;
    let (buf, scratch) = work.room(3 * n + 3)?;
    let (acc, t) = buf.split_at_mut(n + 1);
    if acc[n] == 0 {
        mul_limbs(&mut t[..2 * n], &acc[..n], z, scratch)?;
        z.copy_from_slice(&t[n..2 * n]);
    }
    sqr_limbs(&mut t[..2 * n], z, scratch)?;
    complement(&mut t[..2 * n]);
    t[2 * n] = u64::from(significant(z) == 0);
    Ok((Int::from_limbs_le(z), root(&t[..=2 * n])?))
}

/// The sine and the cosine of `2^s` times the angle in `(0, pi / 4]` whose cosine is the fraction `z`, for
/// `s > 0`.
fn double(z: &mut [u64], s: u64, work: &mut Work) -> Res<(Int, Int)> {
    let n = z.len();
    // `u = 1 - cos`, and then `s` times `1 - cos 2 x = 4 u - 2 u^2`.
    complement(z);
    let (buf, scratch) = work.room(3 * n + 3)?;
    let (acc, t) = buf.split_at_mut(n + 1);
    let t = &mut t[..2 * n];
    for _ in 0..s {
        sqr_limbs(t, z, scratch)?;
        let (double, square) = t.split_at_mut(n);
        limb::add_n(double, z, z);
        limb::sub_n_in(double, square);
        limb::add_n(z, double, double);
    }
    // `sin^2 = 2 u - u^2`, exactly.
    sqr_limbs(t, z, scratch)?;
    let (low, square) = t.split_at_mut(n);
    let borrow = u64::from(significant(low) > 0);
    complement(low);
    let double = &mut acc[..n];
    limb::add_n(double, z, z);
    limb::sub_n_in(double, square);
    add_or_sub(double, &[borrow], true);
    square.copy_from_slice(double);
    let sin = root(t)?;
    acc[n] = u64::from(significant(z) == 0);
    complement(z);
    acc[..n].copy_from_slice(z);
    Ok((sin, Int::from_limbs_le(acc)))
}

/// `(sin z, cos z)` over `B^n` for a fraction `z < 2^-(64 n / 3)`: `z` and `1 - z^2 / 2`, which are
/// off by less than `z^3 / 6` and `z^4 / 24`, both under a unit. Off by less than 4 units, even
/// when `z` is off by 2.
fn next_to_axis(z: &[u64]) -> Res<(Int, Int)> {
    let bits = 64 * z.len() as u64;
    let sin = Int::from_limbs_le(z);
    let versine = sin.checked_mul(&sin)?.shr_floor(bits + 1);
    Ok((sin, Int::ONE.checked_shl(bits)? - versine))
}

/// The sine and the cosine of `x > 0`, and where it lies.
pub(super) struct Turn {
    /// `floor(x / (pi / 2))` modulo `2^63`.
    pub(super) quarter: u64,
    pub(super) sin: Approx,
    pub(super) cos: Approx,
    /// How far the next quarter starts, over the `2^w` of the values and off by less than 2, when
    /// that is less than `pi / 4`.
    pub(super) left: Option<Int>,
}

/// The sine and the cosine of `x = v / 2^e > 0`, with `want` good bits after the point. `None` if
/// `x` is too close to a multiple of `pi / 2` to tell its side.
pub(super) fn sin_cos(v: &Int, e: i128, want: i128) -> Res<Option<Turn>> {
    let n = length(want, cos_loss)?;
    // `x` is an angle `z <= pi / 4` past a multiple of `pi / 2`, or short of one.
    let (q, mut z) = reduce(v, e, n, Constant::QuarterPi)?;
    let short = q % 2 == 1;
    if short {
        subtract_from(&mut z, &Constant::QuarterPi.limbs(n)?);
    }
    if q > 0 && significant(&z) <= 1 && z[0] < 4 {
        return Ok(None);
    }
    let left = short.then(|| Int::from_limbs_le(&z));
    let ((sin, cos), err) = if 3 * leading_zeros(&z) >= 64 * n as u64 {
        (next_to_axis(&z)?, 2)
    } else {
        (rotation(&mut z, &mut Work::default())?, cos_loss(n))
    };
    let sin = if short { -sin } else { sin };
    let (sin, cos) = match (q.wrapping_add(1) >> 1) % 4 {
        0 => (sin, cos),
        1 => (cos, -sin),
        2 => (-sin, -cos),
        _ => (-cos, sin),
    };
    let approx = |v| Approx {
        v,
        w: 64 * n as i128,
        err,
    };
    Ok(Some(Turn {
        quarter: q >> 1,
        sin: approx(sin),
        cos: approx(cos),
        left,
    }))
}

// --- Logarithm and arctangent --------------------------------------------------------------

/// `2^64 ln(128 / (64 + i))`, rounded down.
const LN_TABLE: [u64; 65] = table(false);
/// `2^64 atan(i / 64)`, rounded down.
const ATAN_TABLE: [u64; 65] = table(true);

/// The two tables, as sums of the steps from each entry to the next: `ln((j + 1) / j) = 2
/// atanh(1 / (2 j + 1))` for `j = 64 + i`, and `atan((i + 1) / 64) - atan(i / 64) = atan(64 /
/// (64^2 + i (i + 1)))`.
const fn table(atan: bool) -> [u64; 65] {
    const SCALE: u32 = 96;
    let mut out = [0; 65];
    let mut sum = 0;
    let mut i = 0;
    while i < 64 {
        // From the top down for the logarithm, whose last entry is 0.
        let (num, den) = if atan {
            (64, 64 * 64 + i * (i + 1))
        } else {
            (1, 2 * (64 + 63 - i) + 1)
        };
        // `x -+ x^3 / 3 + x^5 / 5 -+ ...` for `x = num / den <= 1 / 64`.
        let mut power: u128 = (num << SCALE) / den;
        let mut k = 0;
        while power > 0 {
            let term = power / (2 * k + 1);
            if atan {
                sum = if k % 2 == 0 { sum + term } else { sum - term };
            } else {
                sum += 2 * term;
            }
            power = power * (num * num) / (den * den);
            k += 1;
        }
        i += 1;
        out[if atan { i } else { 64 - i } as usize] = (sum >> (SCALE - 64)) as u64;
    }
    out
}

/// The high limb of a product.
fn high(a: u64, b: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) >> 64) as u64
}

/// `2^64 / k`, for `k > 1`.
const fn over(k: u64) -> u64 {
    u64::MAX / k
}

/// What the guesses of the tables take off, so as to stay below the values: they end up below by
/// less than twice this, in units of `2^-64`.
const SLACK: u64 = 1 << 14;

/// `-ln y`, from below, for a fraction with the top limb `y >= 2^63`.
fn ln_guess(y: u64) -> u64 {
    // `y = c (1 + h)` with `c = (64 + i) / 128` and `h < 1 / 64`.
    let i = (y >> 57) - 64;
    let h = (y << 7) / (64 + i);
    // `ln(1 + h)` is below `h - h^2 / 2 + ... + h^7 / 7` by less than `h^8 / 8 < 2^-51`.
    let mut sum = over(7);
    let mut k = 6;
    while k > 1 {
        sum = over(k) - high(h, sum);
        k -= 1;
    }
    let ln = h - high(h, high(h, sum));
    // Next to `y = 1` the value is smaller than the errors.
    LN_TABLE[i as usize].saturating_sub(ln + SLACK)
}

/// `atan(y / x)`, from below, for two fractions with the top limbs `y <= x` and `x >= 2^63`.
fn atan_guess(y: u64, x: u64) -> u64 {
    // `atan(y / x) = atan(i / 64) + atan(r)` with `r = (64 y - i x) / (64 x + i y)`, `|r| <
    // 1 / 127`.
    let i = ((y >> 1) / (x >> 8)).div_ceil(2);
    let num = (i128::from(y) << 6) - i128::from(x) * i128::from(i);
    let den = (u128::from(x) << 6) + u128::from(y) * u128::from(i);
    let r = ((num.unsigned_abs() << 56) / (den >> 8)) as u64;
    // `atan |r| = |r| - |r|^3 / 3 + |r|^5 / 5`, within `|r|^7 / 7 < 2^-51`.
    let r2 = high(r, r);
    let atan = r - high(high(r, r2), over(3) - high(r2, over(5)));
    let base = ATAN_TABLE[i as usize];
    if num < 0 { base - atan } else { base + atan }.saturating_sub(SLACK)
}

/// `t := -ln y` for two fractions of the same length, `y >= 1/2` and `t = 0`, off by less than
/// `2^exp_loss(n)` units less 4.
fn minus_ln(t: &mut [u64], y: &[u64], work: &mut Work) -> Res<()> {
    let n = t.len();
    if n <= LN_TABLE_TO {
        t[n - 1] = ln_guess(y[n - 1]);
    } else {
        let m = n / 4 + 1;
        minus_ln(&mut t[n - m..], &y[n - m..], work)?;
        // Below the value: the limbs left out of `y` add less than 2 units.
        lower(&mut t[n - m..], exp_loss(m));
    }
    // `y e^t = 1 - d` with `d >= 0`, and `-ln y = t - ln(1 - d) = t + d + d^2 / 2 + ...`.
    let mut d = zeros(n)?;
    d.copy_from_slice(t);
    exp_m1(&mut d, work)?;
    let (product, scratch) = work.room(2 * n)?;
    mul_limbs(product, y, &d, scratch)?;
    limb::add_n(&mut d, &product[n..], y);
    complement(&mut d);
    limb::add_n_in(t, &d);
    add_powers(t, &d, &d, 1, false, work)
}

/// `ln x` for `x = v / 2^e > 0`, with `want` good bits after the point.
pub(super) fn ln(v: &Int, e: i128, want: i128) -> Res<Approx> {
    let size = v.bit_length();
    let n = length(want, exp_loss)?;
    // `x = 2^k y` with `1/2 <= y < 1`, or `y = 1` for a power of 2.
    let mut k = i128::from(size) - e;
    let mut t = zeros(n)?;
    if v.trailing_zeros() == Some(size - 1) {
        k -= 1;
    } else {
        let mut y = zeros(n)?;
        place(
            &mut y,
            v.magnitude_limbs(),
            64 * n as i128 - i128::from(size),
        );
        minus_ln(&mut t, &y, &mut Work::default())?;
    }
    let mut value = -Int::from_limbs_le(&t);
    if k != 0 {
        let factor = u64::try_from(k.unsigned_abs()).map_err(|_| KernelError::TooLarge)?;
        let mut product = zeros(n + 2)?;
        let ln2 = Constant::Ln2.limbs(n + 1)?;
        product[n + 1] = limb::mul_1(&mut product[..=n], &ln2, factor);
        let product = Int::from_limbs_le(&product[1..]);
        value = if k > 0 {
            product + value
        } else {
            value - product
        };
    }
    Ok(Approx {
        v: value,
        w: 64 * n as i128,
        err: exp_loss(n),
    })
}

/// `t := atan(y / x)` for three fractions of the same length, `y <= x`, `x >= 1/2` and `t = 0`,
/// off by less than `2^cos_loss(n)` units less 8.
fn angle(t: &mut [u64], y: &[u64], x: &[u64], work: &mut Work) -> Res<()> {
    let n = t.len();
    if n <= ATAN_TABLE_TO {
        t[n - 1] = atan_guess(y[n - 1], x[n - 1]);
    } else {
        let m = n / 4 + 1;
        angle(&mut t[n - m..], &y[n - m..], &x[n - m..], work)?;
        // Below the value: the limbs left out of `y` and `x` turn it by less than 3 units.
        lower(&mut t[n - m..], cos_loss(m));
    }
    // Turning `(x, y)` back by `t` leaves the small angle whose tangent is `num / den`.
    let (y, x) = (Int::from_limbs_le(y), Int::from_limbs_le(x));
    let (num, den) = if significant(t) > 0 {
        let mut z = zeros(n)?;
        z.copy_from_slice(t);
        let (sin, cos) = rotation(&mut z, work)?;
        (
            y.checked_mul(&cos)? - x.checked_mul(&sin)?,
            x.checked_mul(&cos)? + y.checked_mul(&sin)?,
        )
    } else {
        (y, x)
    };
    if !num.is_positive() {
        // The errors of the sine and the cosine hide the angle.
        debug_assert!(num.bit_length() <= 64 * n as u64 + cos_loss(n) + 1);
        return Ok(());
    }
    // `q = num / den`, from as many limbs of both as `q` has, and one more.
    let zero = den.bit_length().saturating_sub(num.bit_length()) as usize / 64;
    let drop = (den.magnitude_limbs().len() + zero).saturating_sub(n + 1);
    let q = super::shift(&num, 64 * (n as i128 - drop as i128))?
        .div_floor(&den.shr_floor(64 * drop as u64))
        .ok_or(KernelError::TooLarge)?;
    let q = q.magnitude_limbs();
    add_or_sub(t, q, false);
    // `atan q = q - q^3 / 3 + q^5 / 5 - ...`.
    let h = (2 * q.len()).saturating_sub(n);
    if h > 0 {
        let mut square = zeros(2 * h)?;
        sqr_limbs(&mut square, &q[q.len() - h..], &mut work.scratch)?;
        add_powers(t, q, &square[h..], 2, true, work)?;
    }
    Ok(())
}

/// `atan x` for `x = v / 2^e > 0`, with `want` good bits after the point.
pub(super) fn atan(v: &Int, e: i128, want: i128) -> Res<Approx> {
    let n = length(want, cos_loss)?;
    // `x = a / b` with the larger of the two in `[1/2, 1)`.
    let s = 64 * n as i128 - i128::from(v.bit_length()).max(e + 1);
    let (mut a, mut b) = (zeros(n)?, zeros(n)?);
    place(&mut a, v.magnitude_limbs(), s);
    place(&mut b, &[1], s + e);
    direction(a, b, false)
}

/// The angle in `(0, pi)` of the point `(x / 2^f, y / 2^e)`, for `y > 0` and any `x`, with `want`
/// good bits after the point.
pub(super) fn atan2((y, e): (&Int, i128), (x, f): (&Int, i128), want: i128) -> Res<Approx> {
    let n = length(want, cos_loss)?;
    // Both over the power of 2 past the larger one.
    let mut size = i128::from(y.bit_length()) - e;
    if !x.is_zero() {
        size = size.max(i128::from(x.bit_length()) - f);
    }
    let s = 64 * n as i128 - size;
    let (mut a, mut b) = (zeros(n)?, zeros(n)?);
    place(&mut a, y.magnitude_limbs(), s - e);
    place(&mut b, x.magnitude_limbs(), s - f);
    direction(a, b, x.is_negative())
}

/// The angle of the point `(b, a)`, or `(-b, a)` if it is on the left, for two fractions of the same
/// length, the larger one `>= 1/2`.
fn direction(mut a: Vec<u64>, mut b: Vec<u64>, left: bool) -> Res<Approx> {
    let n = a.len();
    let steep = a.iter().rev().gt(b.iter().rev());
    if steep {
        std::mem::swap(&mut a, &mut b);
    }
    let mut t = zeros(n)?;
    // The limbs left out of `a` and `b` turn it by less than 3 units, and `pi` takes less than 4.
    angle(&mut t, &a, &b, &mut Work::default())?;
    let mut value = Int::from_limbs_le(&t);
    if steep || left {
        // `pi/2 - t`, `pi/2 + t` or `pi - t`.
        let quarter = Int::from_limbs_le(&Constant::QuarterPi.limbs(n)?);
        let base = quarter.checked_shl(if steep { 1 } else { 2 })?;
        value = if steep && left {
            base + value
        } else {
            base - value
        };
    }
    Ok(Approx {
        v: value,
        w: 64 * n as i128,
        err: cos_loss(n),
    })
}

/// `floor(2^p k pi / 2)`, for `k` 1 or 2.
pub(super) fn half_turns(k: u64, p: i128) -> Res<Int> {
    let n = length(p + 2, |_| 0)?;
    let quarter = Int::from_limbs_le(&Constant::QuarterPi.limbs(n)?);
    super::shift(&quarter, p + i128::from(k) - 64 * n as i128)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bin_interval::BinInterval;
    use crate::series_oracle::{self as oracle, Fixed, Random};
    use std::ops::RangeInclusive;

    impl Random {
        /// Leading zeros for a fraction of `n` limbs: few, about a whole number of limbs (which
        /// leaves few bits in the top one), or any.
        fn zeros(&mut self, n: usize) -> u64 {
            match self.below(5) {
                0 => self.below(2),
                1 => self.below(20),
                2 | 3 => 64 * (1 + self.below(3)) + 2 - self.below(10),
                _ => self.below(64 * n as u64),
            }
        }
    }

    /// Limbs on both sides of every crossover.
    const LENGTHS: [usize; 14] = [2, 3, 4, 5, 8, 12, 13, 17, 20, 21, 23, 24, 33, 60];

    /// The limbs that the evaluations that stand for the exact value have besides.
    const MORE: usize = 4;

    /// And lengths where binary splitting takes the first bits, unless its crossovers are out of reach.
    fn long_lengths() -> impl Iterator<Item = usize> {
        let first = SPLIT_EXP.max(SPLIT_COS);
        [first, first + 31, first + 150]
            .into_iter()
            .filter(|&n| n < 2_000)
    }

    fn longer(x: &[u64]) -> Vec<u64> {
        [&[0; MORE], x].concat()
    }

    fn int(x: &[u64]) -> Int {
        Int::from_limbs_le(x)
    }

    /// `exact - value` in thousandths of `2^loss` units, rounded down, for a value of `MORE`
    /// limbs less.
    fn thousandths(exact: &Int, value: &Int, loss: u64) -> i64 {
        let more = 64 * MORE as u64;
        let d = exact - value.checked_shl(more).unwrap();
        let d = d.checked_mul(&Int::from(1000)).unwrap();
        d.shr_floor(more + loss).to_i64().unwrap()
    }

    /// The errors seen, in thousandths of a unit, and the bounds that each one meets.
    struct Errors {
        name: &'static str,
        bounds: RangeInclusive<i64>,
        seen: (i64, i64),
    }

    impl Errors {
        /// Bounds of `least < error < most` units.
        fn new(name: &'static str, least: f64, most: f64) -> Self {
            let bounds = (least * 1e3) as i64..=(most * 1e3) as i64 - 1;
            let seen = (0, 0);
            Errors { name, bounds, seen }
        }

        fn see(&mut self, error: i64) {
            assert!(self.bounds.contains(&error), "{}: {error}", self.name);
            self.seen = (self.seen.0.min(error), self.seen.1.max(error));
        }
    }

    impl Drop for Errors {
        /// Bounds far from every error seen would say nothing.
        fn drop(&mut self) {
            if !std::thread::panicking() {
                let (least, most) = self.seen;
                println!("{}: {least} to {most}, {:?}", self.name, self.bounds);
                let bound = self.bounds.end().max(&-self.bounds.start()) / 25;
                assert!(most.max(-least) > bound, "{} too wide", self.name);
            }
        }
    }

    #[test]
    fn limbs_move_as_integers() {
        let mut rng = Random(1);
        for round in 0..4_000 {
            let n = 1 + round % 6;
            let x = rng.fraction(n);
            let v = int(&x);
            // `place`, into the limbs that the result takes and no more.
            let s = rng.below(400) as i128 - 200;
            let moved = super::super::shift(&v, s).unwrap();
            let mut out = vec![7; (moved.bit_length() as usize).div_ceil(64)];
            place(&mut out, &x[..significant(&x)], s);
            assert_eq!(int(&out), moved, "{x:?} by {s}");
            let s = rng.below(64 * n as u64 + 70);
            let mut y = x.clone();
            shift_right(&mut y, s);
            assert_eq!(int(&y), v.shr_floor(s));
            assert_eq!(leading_zeros(&x), 64 * n as u64 - v.bit_length());
            let one = Int::ONE.checked_shl(64 * n as u64).unwrap();
            complement(&mut y);
            let rest = &one - v.shr_floor(s);
            assert_eq!(int(&y), if rest == one { Int::ZERO } else { rest });
            let c = rng.fraction(n);
            let (low, high) = if int(&c) < v { (&c, &x) } else { (&x, &c) };
            let mut y = low.clone();
            subtract_from(&mut y, high);
            assert_eq!(int(&y), int(high) - int(low));
            let part = &low[..1 + rng.below(n as u64) as usize];
            let mut y = high.clone();
            add_or_sub(&mut y, part, true);
            assert_eq!(int(&y) + int(part), int(high));
            add_or_sub(&mut y, part, false);
            assert_eq!(&y, high);
            let k = rng.below(64 * n as u64);
            let mut y = x.clone();
            lower(&mut y, k);
            assert_eq!(
                int(&y),
                (&v - &one.shr_floor(64 * n as u64 - k)).max(Int::ZERO)
            );
        }
    }

    #[test]
    fn constants_are_rounded_down_at_every_length() {
        for (c, iv) in [
            (Constant::Ln2, constants::ln2(12_000).unwrap()),
            (Constant::QuarterPi, constants::pi(11_998).unwrap()),
            (Constant::QuarterE, constants::e(11_998).unwrap()),
        ] {
            for n in (1..=45).chain([79, 80, 81, 160, 161]) {
                let limbs = c.limbs(n).unwrap();
                assert_eq!(limbs.len(), n);
                assert_eq!(limbs[n - 1], c.top());
                let drop = 12_000 - 64 * n as u64;
                assert_eq!(int(&limbs), iv.lo().shr_floor(drop), "{n}");
                assert_eq!(int(&limbs), iv.hi().shr_floor(drop), "{n}");
            }
        }
    }

    #[test]
    fn reductions() {
        let mut rng = Random(2);
        for c in [Constant::Ln2, Constant::QuarterPi] {
            let mut errors = Errors::new("reduce", -1.1, 1.1);
            for _ in 0..6_000 {
                let n = 2 + rng.below(4) as usize;
                let limbs = 1 + rng.below(8) as usize;
                let v = int(&rng.fraction(limbs)) + Int::ONE;
                let e = i128::from(v.bit_length()) - 200 + rng.below(330) as i128;
                let (q, r) = reduce(&v, e, n, c).unwrap();
                assert!(int(&r) <= int(&c.limbs(n).unwrap()));
                // `q` may differ by 1 next to a multiple of `c`.
                let (q2, r2) = reduce(&v, e, n + MORE, c).unwrap();
                let turns = Int::from(q2.wrapping_sub(q) as i64);
                let turns = turns.checked_mul(&int(&c.limbs(n + MORE).unwrap()));
                errors.see(thousandths(&(int(&r2) + turns.unwrap()), &int(&r), 0));
            }
        }
    }

    #[test]
    fn sizes_of_fractions() {
        let mut rng = Random(9);
        for round in 0..4_000 {
            let n = 1 + round % 4;
            let mut x = rng.fraction(n);
            shift_right(&mut x, rng.zeros(n));
            let p = smallness(&x);
            let all = 64 * 64 * n as u64;
            if significant(&x) == 0 {
                assert_eq!(p, all);
                continue;
            }
            // `2^-(p / 64 + 1 / 8) <= x < 2^-(p / 64)`, from the powers of 64.
            let mut power = int(&x);
            for _ in 0..6 {
                power = power.checked_mul(&power).unwrap();
            }
            let size = power.bit_length();
            assert!(size <= all - p && all < p + 8 + size, "{x:x?}: {p}");
        }
    }

    #[test]
    fn series() {
        let mut rng = Random(3);
        let (mut work, mut more) = (Work::default(), Work::default());
        for (series, name, least, most, zeros) in [
            (Series::Exp, "exp", 0.0, 3.0, 5),
            (Series::Sinh, "sinh", 0.0, 2.0, 5),
            (Series::Sin, "sin", -2.0, 2.0, 3),
            (Series::Cos, "cos", -2.5, 2.5, 3),
        ] {
            let mut errors = Errors::new(name, least, most);
            for _ in 0..700 {
                for n in LENGTHS {
                    let mut z = rng.fraction(n);
                    let past = rng.zeros(n).max(zeros);
                    shift_right(&mut z, past);
                    taylor(series, &z, &mut work).unwrap();
                    taylor(series, &longer(&z), &mut more).unwrap();
                    let exact = int(&more.buf[..=n + MORE]);
                    errors.see(thousandths(&exact, &int(&work.buf[..=n]), 0));
                }
            }
        }
    }

    #[test]
    fn sums_of_powers() {
        let mut rng = Random(4);
        let (mut work, mut more) = (Work::default(), Work::default());
        for n in LENGTHS {
            let most = (2 * n + 4) as i64 * 1000;
            for round in 0..200 {
                let (mut x, mut v) = (rng.fraction(n), rng.fraction(n));
                shift_right(&mut x, 48 + rng.below(20));
                shift_right(&mut v, 48 + rng.below(20));
                let (step, alternating) = (1 + round % 2, round % 4 < 2);
                let mut sum = vec![1 << 60; n];
                let mut exact = longer(&sum);
                add_powers(&mut sum, &x, &v, step, alternating, &mut work).unwrap();
                let (x, v) = (longer(&x), longer(&v));
                add_powers(&mut exact, &x, &v, step, alternating, &mut more).unwrap();
                let error = thousandths(&int(&exact), &int(&sum), 0);
                assert!(-most < error && error < most, "{n}: {error}");
                assert!(alternating || error >= 0);
            }
        }
    }

    #[test]
    fn exponentials() {
        let mut rng = Random(5);
        let (mut work, mut more) = (Work::default(), Work::default());
        let mut errors = Errors::new("exp_m1", 0.0, 10.1);
        for _ in 0..700 {
            for n in LENGTHS {
                let mut z = rng.fraction(n);
                shift_right(&mut z, rng.zeros(n));
                if int(&z) > int(&Constant::Ln2.limbs(n).unwrap()) {
                    shift_right(&mut z, 1);
                }
                let mut exact = longer(&z);
                exp_m1(&mut z, &mut work).unwrap();
                exp_m1(&mut exact, &mut more).unwrap();
                errors.see(thousandths(&int(&exact), &int(&z), exp_halvings(n)));
            }
        }
        drop(errors);
        // The first bits by binary splitting, against the series alone.
        let mut errors = Errors::new("exp_m1 in two parts", 0.0, 12.1);
        for _ in 0..12 {
            for n in long_lengths() {
                let mut z = rng.fraction(n);
                shift_right(&mut z, 1 + rng.zeros(n).min(12));
                let mut exact = longer(&z);
                let halvings = splitting::SHORT - leading_zeros(&z).min(splitting::SHORT);
                exp_m1(&mut z, &mut work).unwrap();
                exp_m1_series(&mut exact, &mut more).unwrap();
                errors.see(thousandths(&int(&exact), &int(&z), halvings));
            }
        }
        // The greatest argument, whose exponential is next to 2.
        for n in LENGTHS.into_iter().chain(long_lengths()) {
            let mut z = Constant::Ln2.limbs(n).unwrap().to_vec();
            exp_m1(&mut z, &mut work).unwrap();
            assert_eq!(z[n - 1], u64::MAX);
        }
    }

    #[test]
    fn rotations() {
        let mut rng = Random(6);
        let (mut work, mut more) = (Work::default(), Work::default());
        let mut errors = Errors::new("sine and cosine", -14.6, 14.6);
        let mut angles = Errors::new("angle", -7.5, 7.5);
        for _ in 0..500 {
            for n in LENGTHS {
                let mut z = rng.fraction(n);
                shift_right(&mut z, rng.zeros(n));
                if int(&z) > int(&Constant::QuarterPi.limbs(n).unwrap()) {
                    shift_right(&mut z, 1);
                }
                let mut exact = longer(&z);
                let (sin, cos) = rotation(&mut z, &mut work).unwrap();
                let (s, c) = rotation(&mut exact, &mut more).unwrap();
                let loss = 2 * cos_halvings(n);
                errors.see(thousandths(&s, &sin, loss));
                errors.see(thousandths(&c, &cos, loss));
                // `sin (z' - z)` for the angle `z'` of the values.
                let cross = sin.checked_mul(&c).unwrap() - cos.checked_mul(&s).unwrap();
                let cross = cross.shr_floor(64 * n as u64);
                angles.see(thousandths(&cross, &Int::ZERO, loss));
            }
        }
        drop((errors, angles));
        // The first bits by binary splitting, against the series alone: the bound of the sine is that of
        // `1 - cos` over the sine.
        let mut cosines = Errors::new("cosine in two parts", -3.1, 3.1);
        let mut sines = Errors::new("sine in two parts", -3.5, 3.5);
        for _ in 0..12 {
            for n in long_lengths() {
                let mut z = rng.fraction(n);
                shift_right(&mut z, 1 + rng.zeros(n).min(70));
                let zeros = leading_zeros(&z);
                let mut exact = longer(&z);
                let halvings = splitting::SHORT.saturating_sub(zeros);
                let (sin, cos) = rotation(&mut z, &mut work).unwrap();
                let (s, c) = rotation_series(&mut exact, &mut more).unwrap();
                cosines.see(thousandths(&c, &cos, 2 * halvings));
                let over = if halvings > 0 { zeros + 1 } else { 0 };
                sines.see(thousandths(&s, &sin, 2 * halvings + over));
            }
        }
    }

    #[test]
    fn next_to_an_axis() {
        let (mut rng, mut work) = (Random(11), Work::default());
        let mut sines = Errors::new("sine next to an axis", -0.17, 0.01);
        let mut cosines = Errors::new("cosine next to an axis", -1.01, 0.01);
        for _ in 0..200 {
            for n in LENGTHS {
                let mut z = rng.fraction(n);
                let third = (64 * n as u64).div_ceil(3);
                let zeros = (third + rng.zeros(n)).min(64 * n as u64 - 1);
                shift_right(&mut z, zeros);
                z[0] |= 1;
                let (sin, cos) = next_to_axis(&z).unwrap();
                let (s, c) = rotation(&mut longer(&z), &mut work).unwrap();
                sines.see(thousandths(&s, &sin, 0));
                cosines.see(thousandths(&c, &cos, 0));
            }
        }
    }

    #[test]
    fn turns_next_to_an_axis() {
        // No series is summed there, and the bound is a fixed one. Short of a large multiple of
        // `pi / 2`, the errors of the constant and of the reduction add up to more than one unit
        // at 8 limbs, where `pi / 4` leaves out 0.89 units.
        let mut rng = Random(12);
        let pi = constants::pi(1_300).unwrap();
        let mut worst = 0;
        for round in 0..4_000 {
            let n = [2, 3, 5, 8][round % 4];
            let bits = 64 * n as i128;
            let k = (rng.limb() >> [3, 3 + rng.below(61)][rng.below(2) as usize]) | 1;
            let e = bits / 2 + rng.below(3 * bits as u64 / 2) as i128;
            let from_axis = Int::from(rng.limb() >> rng.below(64));
            let v = pi.lo().checked_mul(&Int::from(k)).unwrap();
            let v = v.shr_floor((1_301 - e) as u64);
            // On either side of it.
            let v = if rng.below(2) == 0 {
                v + from_axis
            } else {
                v - from_axis
            };
            let want = bits - i128::from(cos_loss(n));
            let Some(turn) = sin_cos(&v, e, want).unwrap() else {
                continue; // closer than the errors
            };
            if turn.sin.err >= cos_loss(n) {
                continue; // far enough for a series
            }
            let exact = sin_cos(&v, e, want + 512).unwrap().unwrap();
            for (value, exact) in [(turn.sin, exact.sin), (turn.cos, exact.cos)] {
                let more = exact.w - value.w;
                let error = exact.v - super::super::shift(&value.v, more).unwrap();
                let error = error.checked_mul(&Int::from(1_000)).unwrap();
                let error = error.shr_floor(more as u64).to_i64().unwrap().abs();
                assert!(error < 1_000 << value.err, "{k}, {e}: {error}");
                worst = worst.max(error);
            }
        }
        assert!(worst > 1_000, "{worst}");
    }

    #[test]
    fn tables_and_their_guesses() {
        // `floor(x)` and the next integer hold the value of the oracle.
        let holds = |lo: Int, f: &Fixed| {
            let hi = &lo + Int::ONE;
            oracle::contains(&BinInterval::new(lo, hi, 64).unwrap(), f)
        };
        for i in 0..64 {
            let (atan, ln) = (ATAN_TABLE[i + 1], LN_TABLE[i]);
            let i = i as i64;
            assert!(holds(Int::from(atan), &oracle::atan(i + 1, 6, 128)), "{i}");
            let ln = -(Int::from(ln) + Int::ONE);
            assert!(holds(ln, &oracle::ln(64 + i, 7, 128)), "{i}");
        }
        assert_eq!((LN_TABLE[64], ATAN_TABLE[0]), (0, 0));
        let mut rng = Random(7);
        let mut work = Work::default();
        let slack = SLACK as i64;
        let mut seen = [i64::MAX, 0];
        for round in 0..20_000 {
            // Both ends of each step of the tables, and next to 1, among random ones.
            let y = match round % 4 {
                0 => (1 << 63 | rng.below(64) << 57).wrapping_add(rng.below(5)),
                1 => (1 << 63 | rng.below(64) << 57) + ((1 << 57) - 1 - rng.below(5)),
                2 => u64::MAX - (rng.limb() >> (1 + rng.below(63))),
                _ => rng.limb() | 1 << 63,
            };
            let y = [rng.limb(), rng.limb(), rng.limb(), y];
            let mut t = [0; 4];
            minus_ln(&mut t, &y, &mut work).unwrap();
            let guess = ln_guess(y[3]);
            let below = t[3].wrapping_sub(guess) as i64;
            assert!(guess == 0 && below < 2 * slack || 0 < below && below < 2 * slack);
            let x = [rng.limb(), rng.limb(), rng.limb(), rng.limb() | 1 << 63];
            let mut y = rng.fraction(4);
            y[3] = match round % 3 {
                0 => rng.below(x[3]),
                1 => (u128::from(x[3]) * u128::from(rng.below(129)) / 128) as u64,
                _ => x[3] >> rng.below(64),
            };
            y[3] = y[3].min(x[3] - 1);
            let mut t = [0; 4];
            angle(&mut t, &y, &x, &mut work).unwrap();
            let guess = atan_guess(y[3], x[3]);
            let below = t[3].wrapping_sub(guess) as i64;
            assert!(guess == 0 && below < 2 * slack || 0 < below && below < 2 * slack);
            seen = [seen[0].min(below), seen[1].max(below)];
        }
        println!(
            "guesses below by {seen:?}, of {slack} units and up to {}",
            2 * slack
        );
    }

    #[test]
    fn logarithms_and_angles() {
        let mut rng = Random(8);
        let (mut work, mut more) = (Work::default(), Work::default());
        let mut logs = Errors::new("minus_ln", -10.2, 10.2);
        let mut angles = Errors::new("angle", -7.6, 7.6);
        for round in 0..300 {
            for n in LENGTHS {
                let mut y = rng.fraction(n);
                y[n - 1] |= 1 << 63;
                if round % 3 == 0 {
                    // Next to 1.
                    shift_right(&mut y, rng.zeros(n));
                    complement(&mut y);
                    y[n - 1] |= 1 << 63;
                }
                let (mut t, mut exact) = (vec![0; n], vec![0; n + MORE]);
                minus_ln(&mut t, &y, &mut work).unwrap();
                minus_ln(&mut exact, &longer(&y), &mut more).unwrap();
                logs.see(thousandths(&int(&exact), &int(&t), exp_halvings(n)));
                let mut x = rng.fraction(n);
                x[n - 1] |= 1 << 63;
                shift_right(&mut y, rng.zeros(n));
                if int(&y) > int(&x) {
                    (x, y) = (y, x);
                }
                let (mut t, mut exact) = (vec![0; n], vec![0; n + MORE]);
                angle(&mut t, &y, &x, &mut work).unwrap();
                angle(&mut exact, &longer(&y), &longer(&x), &mut more).unwrap();
                angles.see(thousandths(&int(&exact), &int(&t), 2 * cos_halvings(n)));
            }
        }
    }

    /// Whether `|2^w f - v| < 2^err` for the `f` of `exact`.
    fn holds(a: &Approx, exact: &Fixed) -> bool {
        let up = (-a.w).max(0) as u64;
        let err = Int::ONE.checked_shl(a.err).unwrap();
        let (lo, hi) = (&a.v - &err, &a.v + &err);
        let (lo, hi) = (lo.checked_shl(up).unwrap(), hi.checked_shl(up).unwrap());
        oracle::contains(&BinInterval::with_bits(lo, hi, a.w.max(0)).unwrap(), exact)
    }

    #[test]
    fn values_against_the_oracle() {
        // Points `num / 2^d`: next to 0, to 1 and to `k pi / 2` for `k` = 1, 3, 6 and 11, across
        // several quarter turns, and both signs for the exponential.
        let points: [(i64, u64); 17] = [
            (1, 0),
            (3, 2),
            (5, 3),
            (11, 2),
            (7, 0),
            (22, 0),
            (100, 0),
            (1, 40),
            (3, 60),
            ((1 << 50) - 1, 50),
            ((1 << 50) + 1, 50),
            (7_074_237_752_028_440, 52),
            (1_358_253_648_389_460_533, 58),
            (1_358_253_648_389_460_533, 57),
            (77_816_615_272_312_843, 52),
            (123_456_789, 4),
            (1, 7),
        ];
        for want in [8, 100, 180, 700, 780, 1_270, 1_350, 1_480, 1_600] {
            // More bits than the values have.
            let w = (want as u64 + 100).max(140);
            for &(num, d) in &points {
                let (v, e) = (Int::from(num), d as i128);
                let name = format!("{num}/2^{d} at {want}");
                assert!(
                    holds(&ln(&v, e, want).unwrap(), &oracle::ln(num, d, w)),
                    "ln {name}"
                );
                let at = atan(&v, e, want).unwrap();
                assert!(holds(&at, &oracle::atan(num, d, w)), "atan {name}");
                let size = num as u64 >> d;
                if size > 200 {
                    continue; // the series of the oracle would take millions of terms
                }
                let spare = 4 * size + 8;
                for num in [num, -num] {
                    let at = exp(&Int::from(num), e, want).unwrap();
                    assert!(holds(&at, &oracle::exp(num, d, w + spare)), "exp {name}");
                }
                let turn = sin_cos(&v, e, want).unwrap().unwrap();
                let (sin, cos) = oracle::sin_cos(num, d, w + spare);
                assert!(holds(&turn.sin, &sin) && holds(&turn.cos, &cos), "{name}");
                // `quarter = floor(x / (pi / 2))`.
                let quarter = int(&[turn.quarter]);
                let pi = constants::pi(200).unwrap();
                let x = super::super::shift(&v, 201 - e).unwrap();
                assert_eq!(x.div_floor(pi.lo()).unwrap(), quarter, "{name}");
                if let Some(left) = turn.left {
                    let next = (&quarter + Int::ONE).checked_mul(pi.lo()).unwrap() - x;
                    let left = left.shr_floor((turn.sin.w - 100) as u64);
                    assert!((next.shr_floor(101) - left).abs() <= Int::ONE, "{name}");
                }
            }
        }
    }
}
