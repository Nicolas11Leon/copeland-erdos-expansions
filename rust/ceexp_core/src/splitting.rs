//! Long sums of rational terms by binary splitting, as `ceexp.compute._splitting`: `e^x` and
//! `cos x` at long precisions, and `atanh(1 / q)`.
//!
//! A sum of `n` terms is that of its two halves, brought to a common denominator. Two numbers of
//! the same length meet at every level, so with a fast product a level takes about as long as one
//! product of full length, and a series in fixed point needs one of those for every few terms. The
//! halves are independent, and the long ones run on two threads. `docs/elementary_functions.md`,
//! section 4.7, proves the bounds.

use crate::KernelError;
use crate::bigint::Int;
use crate::threads::join;

type Res<T> = Result<T, KernelError>;

/// An argument is halved until it is below `2^-SHORT`.
pub(crate) const SHORT: u64 = 12;
/// A block of its bits ends at `RATIO` times the place where it starts.
const RATIO: u64 = 4;
/// A sum of this many terms or fewer is taken at once.
const LEAF: u64 = 4;
/// The bits that every step keeps beyond those of the result.
const GUARD: u64 = 16;
/// The halves of a sum run on two threads from this many bits on.
const PARALLEL_BITS: u64 = 1 << 16;

/// The powers `y^len` and `y^(len + 1)`, by which the halves of a sum come together.
struct Level {
    len: u64,
    even: Int,
    /// 0 where no half has `len + 1` terms.
    odd: Int,
}

/// The levels for `len = n / 2, n / 4, ...`, until a sum of `n` terms, halved as often, has no part
/// with more than `leaf`. All the parts of a level have one of its two lengths.
fn levels(y: &Int, n: u64, leaf: u64) -> Res<Vec<Level>> {
    let depth = u64::BITS - ((n - 1) / leaf).leading_zeros();
    let mut out: Vec<Level> = Vec::with_capacity(depth as usize);
    for i in (1..=depth).rev() {
        let len = n >> i;
        let uneven = n & ((1 << i) - 1) != 0;
        let (even, odd) = match out.last() {
            Some(Level {
                len: half,
                even: a,
                odd: b,
            }) => {
                let (even, next) = if len == 2 * half { (a, a) } else { (b, b) };
                let even = a.checked_mul(even)?;
                let odd = if uneven {
                    b.checked_mul(next)?
                } else {
                    Int::ZERO
                };
                (even, odd)
            }
            None => {
                let a = y.checked_pow(len)?;
                let b = a.checked_mul(y)?;
                (a, b)
            }
        };
        out.push(Level { len, even, odd });
    }
    out.reverse();
    Ok(out)
}

impl Level {
    fn power(&self, len: u64) -> &Int {
        if len == self.len {
            &self.even
        } else {
            &self.odd
        }
    }
}

/// At most `log2(n!)`: `n! >= (n / e)^n`, and `64 log2 e < 93`.
fn log2_factorial(n: u64) -> u64 {
    if n == 0 {
        return 0;
    }
    // `64 log2 n` from below: six times the square of a number in [1, 2), over `2^63`.
    let mut log = u64::from(n.ilog2());
    let mut x = u128::from(n) << (63 - log);
    for _ in 0..6 {
        x = (x * x) >> 63;
        log *= 2;
        if x >> 64 > 0 {
            x >>= 1;
            log += 1;
        }
    }
    (n * log.saturating_sub(93)) >> 6
}

/// `floor(x 2^(up - down))`.
fn shift(x: Int, up: u64, down: u64) -> Res<Int> {
    Ok(if up > down {
        x.checked_shl(up - down)?
    } else if down > up {
        x.shr_floor(down - up)
    } else {
        x
    })
}

/// Both values, on two threads for numbers of `PARALLEL_BITS` or more.
pub(crate) fn both<A: Send, B: Send>(
    bits: u64,
    a: impl FnOnce() -> Res<A> + Send,
    b: impl FnOnce() -> Res<B> + Send,
) -> Res<(A, B)> {
    let (a, b) = if bits >= PARALLEL_BITS {
        join(a, b)
    } else {
        (a(), b())
    };
    Ok((a?, b?))
}

/// The sum of `y^k / k!` for `k >= 1`, or with `turn` that of `(-y)^k / (2 k + 1)!`, where `y = m / 2^h
/// <= 2^-low`.
struct Block<'a> {
    m: &'a Int,
    h: u64,
    low: u64,
    turn: bool,
    keep: u64,
    levels: Vec<Level>,
}

/// `t / (q 2^c)`.
struct Ratio {
    q: Int,
    t: Int,
    c: u64,
}

impl Block<'_> {
    /// At most the bits of the denominator of the term `k`.
    fn size(turn: bool, k: u64) -> u64 {
        log2_factorial(if turn { 2 * k + 1 } else { k })
    }

    /// The terms that count: the next one is below `2^-(keep + 2)`.
    fn terms(low: u64, keep: u64, turn: bool) -> u64 {
        let (mut n, mut over) = (1, keep / low.max(1) + 2);
        while n < over {
            let k = (n + over) / 2;
            if (k + 1) * low + Self::size(turn, k + 1) >= keep + 2 {
                over = k;
            } else {
                n = k + 1;
            }
        }
        n
    }

    /// The sum, off by less than `2^-keep`.
    fn sum(m: &Int, h: u64, low: u64, keep: u64, turn: bool) -> Res<Ratio> {
        let n = Self::terms(low, keep, turn);
        let levels = levels(m, n, LEAF)?;
        // So that the units lost at all the nodes count less than half a unit together.
        let keep = keep + levels.len() as u64 + 3;
        Block {
            m,
            h,
            low,
            turn,
            keep,
            levels,
        }
        .node(0, n, 0)
    }

    /// The sum over `(a, b]`, over the term `a`, with the bits that count in the end.
    fn node(&self, a: u64, b: u64, level: usize) -> Res<Ratio> {
        let full = self.h * (b - a);
        let c = full.min(
            self.keep
                .saturating_sub(a * self.low + Self::size(self.turn, b)),
        );
        let Some(powers) = self.levels.get(level) else {
            let (mut q, mut t) = (Int::ONE, Int::ZERO);
            for k in (a + 1..=b).rev() {
                let next = t.checked_mul(self.m)?;
                t = q.checked_shl(self.h * (b - k))? + if self.turn { -next } else { next };
                let d = if self.turn { 2 * k * (2 * k + 1) } else { k };
                q = q.checked_mul(&Int::from(d))?;
            }
            t = t.checked_mul(self.m)?;
            let t = shift(if self.turn { -t } else { t }, c, full)?;
            return Ok(Ratio { q, t, c });
        };
        let mid = a + (b - a) / 2;
        let (low, high) = both(
            full.min(self.keep),
            || self.node(a, mid, level + 1),
            || self.node(mid, b, level + 1),
        )?;
        let down = high.c + self.h * (mid - a) - c;
        // The bits of the power that do not reach a unit.
        let cut = down.saturating_sub(high.t.bit_length());
        let power = powers.power(mid - a);
        let x = if cut > 0 {
            power.shr_floor(cut).checked_mul(&high.t)?
        } else {
            power.checked_mul(&high.t)?
        };
        let x = x.shr_floor(down - cut);
        let t = shift(low.t.checked_mul(&high.q)?, c, low.c)?;
        let t = if self.turn && (mid - a) % 2 == 1 {
            t - x
        } else {
            t + x
        };
        let q = low.q.checked_mul(&high.q)?;
        Ok(Ratio { q, t, c })
    }
}

/// A block of the bits of `x / 2^w`: the number `m / 2^h < 2^-low`.
pub(crate) struct Bits {
    m: Int,
    h: u64,
    low: u64,
}

/// Takes the first bits off `0 < x < 2^(w - SHORT)`: the blocks that start before the place `end`, for `SHORT <
/// end <= w`, which are one at least. The rest is below `2^(w - end)`.
pub(crate) fn blocks(x: &mut Int, w: u64, end: u64) -> Res<Vec<Bits>> {
    let mut out = Vec::new();
    while w - x.bit_length() < end {
        let low = w - x.bit_length();
        let h = (RATIO * low).min(w);
        let m = x.shr_floor(w - h);
        *x = &*x - &m.checked_shl(w - h)?;
        out.push(Bits { m, h, low });
    }
    Ok(out)
}

/// `(re + i im) 2^e / den`.
pub(crate) struct Wave {
    re: Int,
    im: Int,
    den: Int,
    e: i128,
}

/// `e^y`, or with `turn` `e^(i y)`, for the sum `y` of some blocks: off by less than `2^-(w + 6)`, and the
/// real part is never above.
///
/// The value is the product of those of the blocks: the first ones have short numerators, and the others
/// fewer terms. The sine and the cosine are the two parts of `e^(i y)`.
pub(crate) fn wave(blocks: &[Bits], w: u64, turn: bool) -> Res<Wave> {
    let mut wave = product(blocks, w + GUARD, turn)?;
    // More than all the errors so far.
    wave.re = wave.re - Int::from(1u64 << (GUARD / 2));
    Ok(wave)
}

/// The product of the values of the blocks, with `keep` bits.
fn product(blocks: &[Bits], keep: u64, turn: bool) -> Res<Wave> {
    if let [Bits { m, h, low }] = blocks {
        let (h, low) = (*h, *low);
        let Ratio { q, t, c } = if turn {
            Block::sum(&m.checked_mul(m)?, 2 * h, 2 * low, keep, true)?
        } else {
            Block::sum(m, h, low, keep, false)?
        };
        // `1 + sum = a / den`, of `keep` bits both.
        let long = c + q.bit_length();
        let den = shift(q, c + keep, long)?;
        let a = &den + &shift(t, keep, long)?;
        let (re, im) = if turn {
            // `a` is `sin y / y`.
            let sin = a.checked_mul(m)?.shr_floor(h);
            let square = den.checked_mul(&den)? - sin.checked_mul(&sin)?;
            (square.isqrt().ok_or(KernelError::TooLarge)?, sin)
        } else {
            (a, Int::ZERO)
        };
        return Ok(Wave { re, im, den, e: 0 });
    }
    let (first, last) = blocks.split_at(blocks.len() / 2);
    let (a, b) = both(
        keep,
        || product(first, keep, turn),
        || product(last, keep, turn),
    )?;
    let (re, im) = if turn {
        let (x, y) = (a.re.checked_mul(&b.re)?, a.im.checked_mul(&b.im)?);
        let im = (&a.re + &a.im).checked_mul(&(&b.re + &b.im))? - &x - &y;
        (x - y, im)
    } else {
        (a.re.checked_mul(&b.re)?, Int::ZERO)
    };
    let den = a.den.checked_mul(&b.den)?;
    let (up, down) = (re.bit_length(), den.bit_length());
    let (up, down) = (up.saturating_sub(keep), down.saturating_sub(keep));
    Ok(Wave {
        re: re.shr_floor(up),
        im: im.shr_floor(up),
        den: den.shr_floor(down),
        e: a.e + b.e + i128::from(up) - i128::from(down),
    })
}

impl Wave {
    /// The real part of this times `cos + i sin`, rounded down.
    pub(crate) fn real(&self, cos: &Int, sin: &Int) -> Res<Int> {
        self.over(self.re.checked_mul(cos)? - self.im.checked_mul(sin)?)
    }

    /// And the imaginary part.
    pub(crate) fn imaginary(&self, cos: &Int, sin: &Int) -> Res<Int> {
        self.over(self.re.checked_mul(sin)? + self.im.checked_mul(cos)?)
    }

    fn over(&self, num: Int) -> Res<Int> {
        let num = if self.e >= 0 {
            num.checked_shl(self.e as u64)?
        } else {
            num.shr_floor(-self.e as u64)
        };
        num.div_floor(&self.den).ok_or(KernelError::TooLarge)
    }
}

/// The product `q` of the numbers in `(a, b]`, and the sum `t / q` of their `a! / k!`.
fn factorials(a: u64, b: u64) -> Res<(Int, Int)> {
    let bits = (b - a) * u64::from(b.ilog2() + 1);
    if bits <= 126 {
        // `t / q` is below `e - 1`, so both fit in a word of 128 bits with its sign.
        let (mut q, mut t) = (1i128, 0i128);
        for k in (a + 1..=b).rev() {
            t += q;
            q *= i128::from(k);
        }
        return Ok((Int::from(q), Int::from(t)));
    }
    let mid = a + (b - a) / 2;
    let ((q1, t1), (q2, t2)) = both(bits, || factorials(a, mid), || factorials(mid, b))?;
    Ok((q1.checked_mul(&q2)?, t1.checked_mul(&q2)? + t2))
}

/// `2^w e`, short by less than 3/2.
pub(crate) fn e(w: u64) -> Res<Int> {
    // The terms left out are below `2^-(w + 2)`, and less than 3/8 of a unit together.
    let (q, t) = factorials(0, Block::terms(0, w, false))?;
    (&q + &t)
        .checked_shl(w)?
        .div_floor(&q)
        .ok_or(KernelError::TooLarge)
}

/// The sum of `y^(b - k) / (2 k + 1)` over `[a, b)` as `(t, d)`, for `t / d` and `d` the product of the
/// `2 k + 1`.
fn odd_node(y: i128, levels: &[Level], a: u64, b: u64) -> Res<(Int, Int)> {
    let Some((powers, rest)) = levels.split_first() else {
        let (mut t, mut d, mut power) = (0, 1, 1);
        for k in (a..b).rev() {
            let odd = i128::from(2 * k + 1);
            power *= y;
            t = t * odd + d * power;
            d *= odd;
        }
        return Ok((Int::from(t), Int::from(d)));
    };
    let mid = b - (b - a) / 2;
    let power = powers.power(b - mid);
    let ((t1, d1), (t2, d2)) = both(
        2 * power.bit_length(),
        || odd_node(y, rest, a, mid),
        || odd_node(y, rest, mid, b),
    )?;
    let t = t1.checked_mul(&d2.checked_mul(power)?)? + d1.checked_mul(&t2)?;
    Ok((t, d1.checked_mul(&d2)?))
}

/// `2^w atanh(1 / q)` for `2 <= q < 2^32`, short by less than 1.3, from the sum of `1 / ((2 k + 1) q^(2 k + 1))`.
pub(crate) fn atanh_inverse(q: u32, w: u64) -> Res<Int> {
    let square = i128::from(q) * i128::from(q);
    let y = Int::from(square);
    // `y^n > 2^w`, with `64 log2 y` from below.
    let n = (w << 6) / (y.checked_pow(64)?.bit_length() - 1) + 1;
    // The sum of `k` terms is below `k y^k (2 n)^(k - 1)`: with these it fits in a word of 128 bits with its sign.
    let leaf = 124 / (y.bit_length() + u64::from(n.ilog2()) + 2);
    let levels = levels(&y, n, leaf)?;
    let (t, d) = odd_node(square, &levels, 0, n)?;
    let den = d
        .checked_mul(&y.checked_pow(n)?)?
        .checked_mul(&Int::from(q))?;
    t.checked_shl(w)?
        .div_floor(&den)
        .ok_or(KernelError::TooLarge)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bin_interval::BinInterval;
    use crate::series_oracle::{self as oracle, Random};

    fn mul(a: &Int, b: &Int) -> Int {
        a.checked_mul(b).unwrap()
    }

    fn pow2(k: u64) -> Int {
        Int::ONE.checked_shl(k).unwrap()
    }

    /// A number of `bits` bits, sometimes with runs of zeros or of ones.
    fn number(rng: &mut Random, bits: u64) -> Int {
        let v = Int::from_limbs_le(&rng.fraction(bits.div_ceil(64) as usize));
        v.shr_floor((64 - bits % 64) % 64)
    }

    #[test]
    fn the_levels_hold_the_powers_of_the_halves() {
        let y = Int::from(3u64);
        for leaf in [2, 3, LEAF, 16] {
            for n in 1..200 {
                let mut parts = vec![n];
                for level in levels(&y, n, leaf).unwrap() {
                    let halves: Vec<u64> = parts.iter().map(|size| size / 2).collect();
                    for &half in &halves {
                        assert!(half == level.len || half == level.len + 1);
                        assert_eq!(level.power(half), &y.checked_pow(half).unwrap());
                    }
                    let others = parts.iter().map(|size| size - size / 2);
                    parts = halves.iter().copied().chain(others).collect();
                    parts.sort_unstable();
                    parts.dedup();
                }
                assert!(parts.iter().all(|&size| size <= leaf), "{n}, {leaf}");
            }
        }
    }

    #[test]
    fn sizes_of_factorials() {
        let mut factorial = Int::ONE;
        for n in 0..3_000u64 {
            if n > 0 {
                factorial = mul(&factorial, &Int::from(n));
            }
            let (size, least) = (factorial.bit_length(), log2_factorial(n));
            assert!(least < size, "{n}");
            assert!(size < least + n / 32 + 13, "{n}: {size} and {least}");
        }
    }

    #[test]
    fn sums_of_a_block() {
        let mut rng = Random(21);
        let mut worst = [0; 2];
        for round in 0..3_000 {
            let mut keep = 1 + rng.below([12, 60, 700][round % 3]);
            let mut low = [1, 1, 2, 1 + rng.below(40)][round % 4];
            let mut more = [1, 4, 2 * low + 1, 60][rng.below(4) as usize];
            if round % 50 == 0 {
                // So many nodes that what they lose would count.
                (keep, low, more) = (3_000, 1, 60);
            }
            let h = low + rng.below(more);
            // `m = 2^(h - low)` is the greatest one.
            let mut m = pow2(h - low);
            if rng.below(3) == 0 {
                m = m - number(&mut rng, h - low);
            }
            let turn = rng.below(2) == 0;
            let Ratio { q, t, c } = Block::sum(&m, h, low, keep, turn).unwrap();
            // The sum as `num / den`, until a term is below `2^-(keep + 20)`.
            let (mut num, mut den, mut power) = (Int::ZERO, Int::ONE, Int::ONE);
            for k in 1.. {
                let divisor = if turn { 2 * k * (2 * k + 1) } else { k };
                let step = Int::from(divisor).checked_shl(h).unwrap();
                power = mul(&power, &if turn { -&m } else { m.clone() });
                num = mul(&num, &step) + &power;
                den = mul(&den, &step);
                if power.bit_length() + keep + 21 < den.bit_length() {
                    break;
                }
            }
            // The error, in thousandths of `2^-keep`.
            let scale = mul(&q, &den).checked_shl(c).unwrap();
            let error = mul(&t, &den) - mul(&num, &q).checked_shl(c).unwrap();
            let error = mul(&error.abs(), &Int::from(1_000u64)).checked_shl(keep);
            let error = error.unwrap().div_ceil(&scale).unwrap().to_u64().unwrap();
            // Half a unit at the nodes, and less than 0.3 in the terms left out.
            assert!(error < 800, "{m:?} / 2^{h}, {low}, {keep}, {turn}: {error}");
            worst[usize::from(turn)] = error.max(worst[usize::from(turn)]);
        }
        println!("{worst:?}");
        assert!(worst[0] > 100 && worst[1] > 25, "{worst:?}");
    }

    /// `2^w e^(x / 2^w)`, or `2^w e^(i x / 2^w)`, term by term.
    fn series(x: &Int, w: u64, turn: bool) -> [Int; 2] {
        let mut term = pow2(w);
        let mut parts = [term.clone(), Int::ZERO];
        for k in 1.. {
            term = mul(&term, x).shr_floor(w);
            term = term.div_floor(&Int::from(k as u64)).unwrap();
            if term.is_zero() {
                return parts;
            }
            let part = &mut parts[if turn { k % 2 } else { 0 }];
            *part = if turn && k % 4 > 1 {
                &*part - &term
            } else {
                &*part + &term
            };
        }
        unreachable!()
    }

    #[test]
    fn waves_are_never_above_the_value() {
        let mut rng = Random(22);
        let mut seen = [[i64::MAX, i64::MIN]; 3];
        for round in 0..2_000 {
            let w = SHORT + 1 + rng.below([10, 60, 500, 3_000][round % 4]);
            let end = [w, SHORT + 1 + rng.below(w - SHORT)][round % 2];
            let zeros = [SHORT, SHORT + rng.below(end - SHORT)][round % 3 / 2];
            let top = pow2(w - zeros - 1);
            let x = number(&mut rng, w - zeros - 1) + top;
            let turn = rng.below(2) == 0;
            let mut rest = x.clone();
            let wave = wave(&blocks(&mut rest, w, end).unwrap(), w, turn).unwrap();
            assert!(rest.bit_length() <= w - end);
            let one = pow2(w);
            let more = 40;
            let y = (x - rest).checked_shl(more).unwrap();
            let exact = series(&y, w + more, turn);
            // Before the last rounding: off by less than `2^-(w + 6)`, and the real part never above.
            let fine = |part: usize, value: Int| &exact[part] - &value;
            let (unit, limit) = (pow2(w + more), pow2(more - 6));
            let d = fine(0, wave.real(&unit, &Int::ZERO).unwrap());
            assert!(Int::ZERO < d && d < limit, "{w}, {end}, {turn}: {d:?}");
            if turn {
                let d = fine(1, wave.imaginary(&unit, &Int::ZERO).unwrap());
                assert!(d.abs() < limit, "{w}, {end}: {d:?}");
            }
            // In thousandths of a unit, and the terms of `exact` add less than one.
            let thousandths = |exact: &Int, value: Int| {
                let d = exact - value.checked_shl(more).unwrap();
                mul(&d, &Int::from(1_000u64)).shr_floor(more).to_i64()
            };
            let real = thousandths(&exact[0], wave.real(&one, &Int::ZERO).unwrap()).unwrap();
            assert!((0..1_020).contains(&real), "{w}, {end}, {turn}: {real}");
            let range = &mut seen[usize::from(turn)];
            *range = [range[0].min(real), range[1].max(real)];
            if turn {
                let sin = wave.imaginary(&one, &Int::ZERO).unwrap();
                let sin = thousandths(&exact[1], sin).unwrap();
                assert!((-10..1_010).contains(&sin), "{w}, {end}: {sin}");
                seen[2] = [seen[2][0].min(sin), seen[2][1].max(sin)];
                // A quarter of a turn more.
                let back = -wave.real(&Int::ZERO, &one).unwrap();
                assert!((back - wave.imaginary(&one, &Int::ZERO).unwrap()) <= Int::ONE);
            }
        }
        println!("{seen:?}");
        assert!(seen.iter().all(|[least, most]| *least < 50 && *most > 950));
    }

    #[test]
    fn long_sums_do_not_depend_on_the_threads() {
        // Sizes that run on two threads, against a few bits more.
        let (w, more) = (PARALLEL_BITS + 1_000, 77);
        let x = number(&mut Random(23), w - SHORT);
        for turn in [false, true] {
            let value = |more: u64| {
                let w = w + more;
                let mut x = x.checked_shl(more).unwrap();
                let wave = wave(&blocks(&mut x, w, w).unwrap(), w, turn).unwrap();
                wave.real(&pow2(w), &Int::ZERO).unwrap()
            };
            let d = value(more).shr_floor(more) - value(0);
            assert!(!d.is_negative() && d <= Int::ONE);
        }
        for value in [&e as &dyn Fn(u64) -> Res<Int>, &|w| atanh_inverse(26, w)] {
            let d = value(w + more).unwrap().shr_floor(more) - value(w).unwrap();
            assert!(d.abs() <= Int::ONE);
        }
    }

    #[test]
    fn sums_of_the_constants() {
        let holds = |v: &Int, below: u64, above: u64, w: u64, exact: &oracle::Fixed| {
            let (lo, hi) = (v - &Int::from(below), v + &Int::from(above));
            oracle::contains(&BinInterval::new(lo, hi, w as i64).unwrap(), exact)
        };
        for w in (1..140).chain([500, 1_001]) {
            assert!(holds(&e(w).unwrap(), 0, 2, w, &oracle::e(w + 20)), "{w}");
            for q in [2, 3, 5, 26, 4_801, 8_749] {
                // `2 atanh(1 / q) = ln((q + 1) / (q - 1))`, and `q - 1` and `q + 1` over powers of 2.
                let ln = oracle::ln(q + 1, 13, w + 20).add(&oracle::ln(q - 1, 13, w + 20).neg());
                // At 105 bits that of 26 is 0.0003 units above an integer.
                let v = atanh_inverse(q as u32, w).unwrap().checked_shl(1).unwrap();
                assert!(holds(&v, 1, 3, w, &ln), "{q}, {w}");
            }
        }
    }
}
