//! Conversions between the engine's limbs and the digits of a radix from 2 to 36.
//!
//! A radix `2^s` reads `s` bits per digit, in linear time. A radix `b` that is not a power
//! of 2 packs `k` digits in one limb, the largest `k` with `b^k < 2^64`. In the base case,
//! quadratic in the length, one division of the whole number by `b^k` gives `k` digits,
//! and one product by `10^19` and a sum take 19 decimal digits back. Above a threshold the
//! number splits by halves at the powers `(b^k)^(2^j)`, whose products and divisions are
//! the engine's subquadratic ones.

use super::raw::Integer;

/// The digits of every radix, upper case.
const DIGITS: &[u8; 36] = b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ";

/// Decimal digits that one limb holds whole: `10^19 < 2^64 < 10^20`.
pub(super) const DECIMAL_CHUNK: usize = 19;

/// `10^19`, the value of a full decimal chunk's place.
const TEN_19: u64 = 10_000_000_000_000_000_000;

/// Limbs above which the digits of a radix that is not a power of 2 come by halves instead
/// of the base case. Swept with [`LEAF_THRESHOLD`] in `engine_bench` (2026-12-16, now in
/// `benchmarks/engine_bench`): from 16 to 24 limbs the two ways are within a few percent,
/// and from 28 limbs the halves win by 10 % or more.
const DC_THRESHOLD: usize = 24;

/// Limbs above which a part splits again once the digits come by halves. In the same
/// sweep, parts of at most 12 limbs beat those of at most 6, 8 and 16 in most sizes from
/// 28 to 4,096 limbs, in base 10 and in base 36.
const LEAF_THRESHOLD: usize = 12;

/// Digits above which parsing goes by halves instead of the base case: 512 chunks of 19.
/// Swept with [`PARSE_LEAF_DIGITS`] (2026-12-16) over entries of 2,432 to 19,456 digits.
/// Right above a lower entry the halves pay for their powers and lose up to a third
/// against the base case, which stays twice as fast as `dashu-int` up to 512 limbs; from
/// 7,296 digits on, every entry gave within 7 % of the others from 384 to 16,384 limbs, and
/// this one the best of their slowest sizes.
const PARSE_DC_DIGITS: usize = 9_728;

/// Digits up to which a part of the work by halves is parsed in the base case: 192 chunks
/// of 19. In the same sweep, 2,432 and 3,648 were within noise of each other.
const PARSE_LEAF_DIGITS: usize = 3_648;

/// The chunk of a radix that is not a power of 2: the largest `k` with `radix^k < 2^64`,
/// `power = radix^k`, and Möller and Granlund's reciprocal of `power` shifted up to its top
/// bit, `v = floor((2^128 - 1) / (power 2^shift)) - 2^64`. With it, a division by `power`
/// takes two products and no division instruction (*Improved division by invariant
/// integers*, IEEE Transactions on Computers 60(2), 2011, algorithm 4).
#[derive(Clone, Copy, Debug)]
pub(super) struct Chunk {
    /// Digits per chunk.
    pub(super) k: usize,
    /// `radix^k`.
    pub(super) power: u64,
    /// The leading zeros of `power`.
    shift: u32,
    /// The reciprocal of `power << shift`.
    reciprocal: u64,
}

impl Chunk {
    const fn new(radix: u64) -> Chunk {
        let (mut k, mut power) = (0, 1u64);
        while let Some(next) = power.checked_mul(radix) {
            power = next;
            k += 1;
        }
        let shift = power.leading_zeros();
        let reciprocal = (u128::MAX / ((power << shift) as u128) - (1 << 64)) as u64;
        Chunk {
            k,
            power,
            shift,
            reciprocal,
        }
    }

    /// `(q, r)` with `u1 2^64 + u0 = q d + r` and `r < d`, for `d = power << shift` and
    /// `u1 < d` (algorithm 4). The estimate from the reciprocal is at most one too large or
    /// too small, and the second correction almost never runs.
    #[inline(always)]
    fn div_2by1(&self, u1: u64, u0: u64) -> (u64, u64) {
        let d = self.power << self.shift;
        debug_assert!(u1 < d);
        // `v u1 + u1 2^64 + u0 < 2^128` when `u1 < d`.
        let q =
            u128::from(self.reciprocal) * u128::from(u1) + (u128::from(u1) << 64 | u128::from(u0));
        let (q1, q0) = ((q >> 64) as u64, q as u64);
        let mut q1 = q1.wrapping_add(1);
        let mut r = u0.wrapping_sub(q1.wrapping_mul(d));
        // Without a branch, as the asm does with `cmov`: `r > q0` comes out either way.
        let over = 0u64.wrapping_sub(u64::from(r > q0));
        q1 = q1.wrapping_add(over);
        r = r.wrapping_add(d & over);
        if r >= d {
            q1 += 1;
            r -= d;
        }
        (q1, r)
    }

    /// `(floor(x / power), x mod power)`.
    #[inline(always)]
    fn divrem_u128(&self, x: u128) -> (u128, u64) {
        let s = self.shift;
        // `x 2^s` in three limbs; the top one is below `2^s <= d`.
        let (hi, lo) = ((x >> 64) as u64, x as u64);
        let (n2, n1, n0) = if s == 0 {
            (0, hi, lo)
        } else {
            (hi >> (64 - s), hi << s | lo >> (64 - s), lo << s)
        };
        let (q1, r1) = self.div_2by1(n2, n1);
        let (q0, r0) = self.div_2by1(r1, n0);
        (u128::from(q1) << 64 | u128::from(q0), r0 >> s)
    }

    /// `q = floor(a / power)` on limbs of the same length, `a` not empty; returns `a mod
    /// power`. As `crate::asm::divrem_1`, with the reciprocal of the table instead of one
    /// computed per call.
    fn divrem(&self, q: &mut [u64], a: &[u64]) -> u64 {
        let s = self.shift;
        let n = a.len();
        if s == 0 {
            let mut r = 0;
            for (q, &a) in q.iter_mut().zip(a).rev() {
                (*q, r) = self.div_2by1(r, a);
            }
            return r;
        }
        // Each step takes the limb shifted up and the top bits of the limb below it.
        let mut r = a[n - 1] >> (64 - s);
        for i in (1..n).rev() {
            (q[i], r) = self.div_2by1(r, a[i] << s | a[i - 1] >> (64 - s));
        }
        (q[0], r) = self.div_2by1(r, a[0] << s);
        r >> s
    }
}

/// The chunks of the radixes from 0 to 36, those of 0, 1 and the powers of 2 unused.
pub(super) const CHUNKS: [Chunk; 37] = {
    let mut table = [Chunk {
        k: 0,
        power: 1,
        shift: 0,
        reciprocal: 0,
    }; 37];
    let mut radix = 2;
    while radix <= 36 {
        table[radix] = Chunk::new(radix as u64);
        radix += 1;
    }
    table
};

/// The digits of `|x|` in `radix`, `2 <= radix <= 36`, upper case and without leading
/// zeros, after a `-` when `negative` and `x` is not zero. `limbs` holds `|x|` without
/// trailing zero limbs, so none for zero.
pub(super) fn to_radix(limbs: &[u64], negative: bool, radix: u32) -> String {
    debug_assert!((2..=36).contains(&radix));
    // From the least significant digit; reversed at the end. A limb holds at most `k + 1`
    // digits of a radix whose chunk has `k` of them, since `radix^(k+1) > 2^64`, and at
    // most `ceil(64 / s)` of the radix `2^s`; one more byte for the sign.
    let per_limb = if radix.is_power_of_two() {
        64usize.div_ceil(radix.trailing_zeros() as usize)
    } else {
        CHUNKS[radix as usize].k + 1
    };
    let mut out = Vec::with_capacity(limbs.len().max(1) * per_limb + 1);
    if limbs.is_empty() {
        out.push(b'0');
    } else if radix.is_power_of_two() {
        match radix.trailing_zeros() {
            1 => bit_digits::<1>(limbs, &mut out),
            2 => bit_digits::<2>(limbs, &mut out),
            3 => bit_digits::<3>(limbs, &mut out),
            4 => bit_digits::<4>(limbs, &mut out),
            _ => bit_digits::<5>(limbs, &mut out),
        }
    } else if limbs.len() <= DC_THRESHOLD {
        chunked_digits(limbs, radix, &mut out);
    } else {
        split_digits(limbs, radix, &mut out);
    }
    if negative && !limbs.is_empty() {
        out.push(b'-');
    }
    out.reverse();
    // Every byte is an ASCII digit or `-`, so this never takes the default.
    String::from_utf8(out).unwrap_or_default()
}

/// The digits of `radix = 2^S`, `S` bits each, from the least significant one, up to the
/// last nonzero one. Below `2^128` the number is one `u128`. Above, with `g = gcd(S, 64)`,
/// each group of `S / g` limbs holds `64 / g` digits whole: one limb when `S` divides 64,
/// and otherwise a group copied to a window with a zero limb above it, so that every
/// digit, even one that takes its top bits from the next limb, is one shift of two limbs
/// without a branch.
fn bit_digits<const S: usize>(limbs: &[u64], out: &mut Vec<u8>) {
    let mask = (1u64 << S) - 1;
    let top = limbs[limbs.len() - 1];
    let bits = 64 * limbs.len() - top.leading_zeros() as usize;
    let count = bits.div_ceil(S);
    let start = out.len();
    out.resize(start + count, 0);
    let digits = &mut out[start..];
    if limbs.len() <= 2 {
        let mut x = u128::from(limbs[0]) | u128::from(limbs.get(1).copied().unwrap_or(0)) << 64;
        for digit in digits {
            *digit = DIGITS[(x as u64 & mask) as usize];
            x >>= S;
        }
        return;
    }
    let g = gcd(S, 64);
    let (group_limbs, group_digits) = (S / g, 64 / g);
    let groups = digits.chunks_exact_mut(group_digits);
    if group_limbs == 1 {
        for (&limb, chunk) in limbs.iter().zip(groups) {
            for (j, digit) in chunk.iter_mut().enumerate() {
                *digit = DIGITS[(limb >> (j * S) & mask) as usize];
            }
        }
    } else {
        let mut window = [0u64; 6];
        for (group, chunk) in limbs.chunks_exact(group_limbs).zip(groups) {
            window[..group_limbs].copy_from_slice(group);
            for (j, digit) in chunk.iter_mut().enumerate() {
                let at = j * S;
                let pair = u128::from(window[at / 64]) | u128::from(window[at / 64 + 1]) << 64;
                *digit = DIGITS[((pair >> (at % 64)) as u64 & mask) as usize];
            }
        }
    }
    // The top group, short of digits.
    let full = count / group_digits * group_digits;
    for (i, digit) in digits.iter_mut().enumerate().skip(full) {
        let at = i * S;
        let (limb, offset) = (at / 64, at % 64);
        let mut value = limbs[limb] >> offset;
        if offset + S > 64 && limb + 1 < limbs.len() {
            value |= limbs[limb + 1] << (64 - offset);
        }
        *digit = DIGITS[(value & mask) as usize];
    }
}

/// The greatest common divisor of `a` and `b`.
const fn gcd(mut a: usize, mut b: usize) -> usize {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

/// The digits of a radix that is not a power of 2, from the least significant one. Each
/// division by `radix^k` gives `k` digits, zeros included; the last remainder, the top of
/// the number, stops at its last nonzero digit. Below `2^128` the number and its quotients
/// are `u128` values.
fn chunked_digits(limbs: &[u64], radix: u32, out: &mut Vec<u8>) {
    let chunk = CHUNKS[radix as usize];
    let (k, radix) = (chunk.k, u64::from(radix));
    // The `k` digits of a chunk below the top, zeros included.
    let full = |r: u64, out: &mut Vec<u8>| {
        if radix == 10 {
            push_decimal_chunk(r, out);
        } else {
            push_digits(radix, r, Some(k), out);
        }
    };
    // The digits of the top chunk, `r > 0`, without leading zeros.
    let top = |r: u64, out: &mut Vec<u8>| {
        if radix == 10 {
            push_decimal_top(r, out);
        } else {
            push_digits(radix, r, None, out);
        }
    };
    let small = match *limbs {
        [x] => Some(u128::from(x)),
        [lo, hi] => Some(u128::from(hi) << 64 | u128::from(lo)),
        _ => None,
    };
    if let Some(mut x) = small {
        // Whole chunks while `x >= power`; then `x`, nonzero, is the top.
        while x >= u128::from(chunk.power) {
            let (q, r) = chunk.divrem_u128(x);
            full(r, out);
            x = q;
        }
        if x != 0 {
            top(x as u64, out);
        }
        return;
    }
    // The number and its quotient, on the stack up to `SMALL` limbs.
    const SMALL: usize = 8;
    const ASM_DIVISION_FROM: usize = 16;
    let n = limbs.len();
    let mut stack = [0u64; 2 * SMALL];
    let mut heap: Vec<u64>;
    let buffer: &mut [u64] = if n <= SMALL {
        &mut stack[..2 * n]
    } else {
        heap = vec![0; 2 * n];
        &mut heap
    };
    let (mut a, mut q) = buffer.split_at_mut(n);
    a.copy_from_slice(limbs);
    let mut len = n;
    loop {
        // The reciprocal of the table saves the `div` that `crate::asm::divrem_1` computes
        // its own with, and its loop is faster per limb: in `engine_bench` (2026-12-16) the
        // first wins up to 16 limbs and the second from 24.
        let r = if len > ASM_DIVISION_FROM {
            crate::asm::divrem_1(&mut q[..len], &a[..len], chunk.power)
        } else {
            chunk.divrem(&mut q[..len], &a[..len])
        };
        let mut m = len;
        while m > 0 && q[m - 1] == 0 {
            m -= 1;
        }
        if m == 0 {
            top(r, out);
            return;
        }
        full(r, out);
        core::mem::swap(&mut a, &mut q);
        len = m;
    }
}

/// The digits of a radix that is not a power of 2 by halves, from the least significant
/// one. With `P_0 = radix^k` and `P_(j+1) = P_j^2`, a number below `P_j^2` is `q P_j + r`:
/// `r` gives exactly `k 2^j` digits and `q` the ones above, each again by halves down to
/// [`LEAF_THRESHOLD`] limbs. The products and divisions are the engine's subquadratic ones.
fn split_digits(limbs: &[u64], radix: u32, out: &mut Vec<u8>) {
    let Chunk { k, power, .. } = CHUNKS[radix as usize];
    let x = Integer::from_limbs_le(limbs);
    // Square while `P^2` could still be at most `x`: `P >= 2^(bits(P) - 1)`, so once
    // `2 bits(P) - 2 >= bits(x)`, `P^2 >= 2^bits(x) > x`.
    let mut powers = vec![Integer::from_limbs_le(&[power])];
    loop {
        let last = &powers[powers.len() - 1];
        if 2 * last.bit_length() - 2 >= x.bit_length() {
            break;
        }
        let Ok(square) = last.checked_mul(last) else {
            chunked_digits(limbs, radix, out);
            return;
        };
        powers.push(square);
    }
    by_halves(&x, powers.len() - 1, None, &powers, (k, radix), out);
}

/// Pushes the digits of `x < P_level^2`, the least significant first: exactly `width` of
/// them when given, zeros included, or else up to the last nonzero one.
fn by_halves(
    x: &Integer,
    level: usize,
    width: Option<usize>,
    powers: &[Integer],
    (k, radix): (usize, u32),
    out: &mut Vec<u8>,
) {
    let start = out.len();
    let split = if x.limbs().len() > LEAF_THRESHOLD {
        x.divmod_floor(&powers[level])
    } else {
        None
    };
    match split {
        Some((q, r)) if !q.is_zero() => {
            let low = k << level;
            let next = level.saturating_sub(1);
            by_halves(&r, next, Some(low), powers, (k, radix), out);
            by_halves(&q, next, width.map(|w| w - low), powers, (k, radix), out);
        }
        // `x = r`: its digits, and the zeros of the width below.
        Some((_, r)) => by_halves(&r, level.saturating_sub(1), None, powers, (k, radix), out),
        None => {
            if !x.is_zero() {
                chunked_digits(x.limbs(), radix, out);
            }
        }
    }
    if let Some(w) = width {
        while out.len() - start < w {
            out.push(b'0');
        }
    }
}

/// Pushes the digits of `r` in the radix `R`, the least significant first: `count` of
/// them, zeros included, or with `None` up to the last nonzero one. `R` is a constant, so
/// the divisions by it compile to products.
#[inline]
fn push_in<const R: u64>(mut r: u64, count: Option<usize>, out: &mut Vec<u8>) {
    match count {
        Some(k) => {
            for _ in 0..k {
                out.push(DIGITS[(r % R) as usize]);
                r /= R;
            }
        }
        None => {
            while r != 0 {
                out.push(DIGITS[(r % R) as usize]);
                r /= R;
            }
        }
    }
}

/// [`push_in`] for the radixes from 3 to 36 that are not powers of 2, dispatched once per
/// chunk to the version of that constant; any other radix divides at run time.
fn push_digits(radix: u64, mut r: u64, count: Option<usize>, out: &mut Vec<u8>) {
    macro_rules! dispatch {
        ($($n:literal)*) => {
            match radix {
                $($n => return push_in::<$n>(r, count, out),)*
                _ => {}
            }
        };
    }
    dispatch!(3 5 6 7 9 10 11 12 13 14 15 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31 33 34 35 36);
    let k = count.unwrap_or(usize::MAX);
    let mut pushed = 0;
    while pushed < k && (count.is_some() || r != 0) {
        out.push(DIGITS[(r % radix) as usize]);
        r /= radix;
        pushed += 1;
    }
}

/// The two decimal digits of every value below 100, from `00` to `99`.
const PAIRS: [u8; 200] = {
    let mut table = [0; 200];
    let mut i = 0;
    while i < 100 {
        table[2 * i] = b'0' + (i / 10) as u8;
        table[2 * i + 1] = b'0' + (i % 10) as u8;
        i += 1;
    }
    table
};

/// Pushes the two digits of `v < 100`, the least significant first.
fn push_pair(v: u64, out: &mut Vec<u8>) {
    let i = 2 * v as usize;
    out.push(PAIRS[i + 1]);
    out.push(PAIRS[i]);
}

/// Pushes the 19 decimal digits of `r < 10^19`, zeros included, the least significant
/// first: nine pairs by divisions by the constant 100, which compile to products, and the
/// top digit.
fn push_decimal_chunk(mut r: u64, out: &mut Vec<u8>) {
    for _ in 0..9 {
        push_pair(r % 100, out);
        r /= 100;
    }
    out.push(b'0' + r as u8);
}

/// Pushes the decimal digits of `0 < r < 10^19` without leading zeros, the least
/// significant first.
fn push_decimal_top(mut r: u64, out: &mut Vec<u8>) {
    while r >= 100 {
        push_pair(r % 100, out);
        r /= 100;
    }
    if r >= 10 {
        push_pair(r, out);
    } else {
        out.push(b'0' + r as u8);
    }
}

/// The limbs of the number that `digits` writes in base 10, without trailing zero limbs;
/// `None` unless `digits` is a non-empty run of ASCII digits. Leading zeros are allowed.
pub(super) fn from_decimal_digits(digits: &[u8]) -> Option<Vec<u64>> {
    if digits.len() <= PARSE_DC_DIGITS {
        return parse_chunks(digits);
    }
    // Every byte before the work by halves begins, in one pass that the compiler turns
    // into vector instructions; the parts check theirs again as they read them.
    if !digits
        .iter()
        .fold(true, |valid, d| valid & d.is_ascii_digit())
    {
        return None;
    }
    // Leading zeros add nothing: the work starts at the first other digit, or at the last
    // digit of a run of zeros, so that they build no powers.
    let digits = &digits[digits
        .iter()
        .position(|&d| d != b'0')
        .unwrap_or(digits.len() - 1)..];
    if digits.len() <= PARSE_DC_DIGITS {
        return parse_chunks(digits);
    }
    parse_halves(digits, PARSE_LEAF_DIGITS).or_else(|| parse_chunks(digits))
}

/// The limbs of valid decimal digits by halves, down to parts of at most `leaf >= 19`
/// digits, with the powers `P_j = 10^(19 2^j)` up to the split of the whole string; `None`
/// when a product or a sum cannot allocate.
fn parse_halves(digits: &[u8], leaf: usize) -> Option<Vec<u64>> {
    debug_assert!(leaf >= DECIMAL_CHUNK);
    let mut powers = vec![Integer::from_limbs_le(&[TEN_19])];
    while DECIMAL_CHUNK << powers.len() < digits.len() {
        let last = &powers[powers.len() - 1];
        let square = last.checked_mul(last).ok()?;
        powers.push(square);
    }
    parse_by_halves(digits, &powers, leaf).map(|x| x.limbs().to_vec())
}

/// The value of valid decimal digits by halves: above `leaf` digits, the low part takes
/// `m = 19 2^j` digits, the largest such `m` below the length, and the value is
/// `high P_j + low`. `None` when a product or a sum cannot allocate.
fn parse_by_halves(digits: &[u8], powers: &[Integer], leaf: usize) -> Option<Integer> {
    if digits.len() <= leaf {
        return Some(Integer::from_limbs_le(&parse_chunks(digits)?));
    }
    let mut j = 0;
    while DECIMAL_CHUNK << (j + 1) < digits.len() {
        j += 1;
    }
    let (high, low) = digits.split_at(digits.len() - (DECIMAL_CHUNK << j));
    let high = parse_by_halves(high, powers, leaf)?;
    let low = parse_by_halves(low, powers, leaf)?;
    high.checked_mul(&powers[j]).ok()?.try_add(&low).ok()
}

/// Chunks of 19 digits whose values one call of `crate::asm::decimal_chunks` reads into a
/// buffer on the stack, in [`parse_chunks`].
const CHUNK_BLOCK: usize = 64;

/// The limbs of decimal digits, without trailing zero limbs; `None` unless `digits` is a
/// non-empty run of ASCII digits. The first 1 to 19 digits are the top limb; each next
/// chunk of 19, whose value `crate::asm::decimal_chunks` reads, is a product of the whole
/// number by `10^19` and a sum.
fn parse_chunks(digits: &[u8]) -> Option<Vec<u64>> {
    let head = match digits.len() % DECIMAL_CHUNK {
        0 => DECIMAL_CHUNK,
        h => h,
    };
    let top = small_decimal(digits.get(..head)?)?;
    // The kernels in use, read once: `crate::asm::mul_1_in` would read the dispatch state
    // again for every chunk.
    let kernels = crate::asm::kernels();
    // A limb holds more than 19 digits, so this is enough: after the head and `k` chunks the
    // number is below `10^(19 (k + 1)) < 2^(64 (k + 1))`, in at most `k + 1` limbs.
    let mut limbs = Vec::with_capacity(digits.len() / DECIMAL_CHUNK + 1);
    limbs.push(top);
    let mut values = [0u64; CHUNK_BLOCK];
    for block in digits[head..].chunks(DECIMAL_CHUNK * CHUNK_BLOCK) {
        let values = &mut values[..block.len() / DECIMAL_CHUNK];
        if !kernels.decimal_chunks(values, block) {
            return None;
        }
        for &value in values.iter() {
            let mut top = kernels.mul_1_in(&mut limbs, TEN_19);
            // `top < 10^19`, so adding the carry of the sum cannot overflow it.
            top += u64::from(add_1(&mut limbs, value));
            if top != 0 {
                // True by the capacity. Checked here, it leaves the push no path that grows
                // the vector, the one use that took its address: the compiler then keeps the
                // pointer and the length in registers across the calls of the kernels,
                // instead of reloading them from the stack after each call (#451).
                assert!(limbs.len() < limbs.capacity(), "a limb beyond the capacity");
                limbs.push(top);
            }
        }
    }
    while limbs.last() == Some(&0) {
        limbs.pop();
    }
    Some(limbs)
}

/// The value of 1 to 19 ASCII decimal digits, in one limb without a vector; `None` when
/// there are none or a byte is not a digit.
pub(super) fn small_decimal(digits: &[u8]) -> Option<u64> {
    (!digits.is_empty() && digits.iter().all(u8::is_ascii_digit)).then(|| chunk_value(digits))
}

/// The value of at most 19 ASCII digits.
fn chunk_value(digits: &[u8]) -> u64 {
    digits
        .iter()
        .fold(0, |value, &d| value * 10 + u64::from(d - b'0'))
}

/// `limbs += x`; true when the sum carries out of the top limb.
fn add_1(limbs: &mut [u64], mut x: u64) -> bool {
    for limb in limbs {
        let (sum, carry) = limb.overflowing_add(x);
        *limb = sum;
        if !carry {
            return false;
        }
        x = 1;
    }
    true
}

#[cfg(test)]
mod tests {
    use super::super::raw::Integer;

    /// SplitMix64, for reproducible limbs.
    struct SplitMix64(u64);

    impl SplitMix64 {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        }
    }

    /// The digits of `x` in `radix` by schoolbook division, the oracle of these tests:
    /// the magnitude is divided again and again by the largest power `radix^k` below
    /// `2^32`, each limb as two halves of 32 bits, and each remainder gives `k` digits.
    /// `None` unless `2 <= radix <= 36`.
    fn schoolbook(x: &Integer, radix: u8) -> Option<String> {
        if !(2..=36).contains(&radix) {
            return None;
        }
        let radix = u64::from(radix);
        let (mut power, mut k) = (radix, 1);
        while power * radix < 1 << 32 {
            power *= radix;
            k += 1;
        }
        let mut rest = x.limbs().to_vec();
        let mut digits = Vec::new();
        while !rest.is_empty() {
            let mut r = 0u64;
            for limb in rest.iter_mut().rev() {
                let high = r << 32 | *limb >> 32;
                let low = (high % power) << 32 | (*limb & 0xffff_ffff);
                *limb = ((high / power) << 32) | (low / power);
                r = low % power;
            }
            while rest.last() == Some(&0) {
                rest.pop();
            }
            for _ in 0..k {
                digits.push(r % radix);
                r /= radix;
            }
        }
        while digits.last() == Some(&0) {
            digits.pop();
        }
        if digits.is_empty() {
            digits.push(0);
        }
        let sign = if x.is_negative() { "-" } else { "" };
        let text: String = digits
            .iter()
            .rev()
            .map(|&d| char::from_digit(d as u32, 36).unwrap().to_ascii_uppercase())
            .collect();
        Some(sign.to_string() + &text)
    }

    /// The limbs of the value of a text of ASCII decimal digits, by Horner's rule over
    /// chunks of at most 19 digits: the oracle of the reading.
    fn schoolbook_value(text: &str) -> Vec<u64> {
        let mut limbs: Vec<u64> = Vec::new();
        for chunk in text.as_bytes().chunks(19) {
            let value = chunk
                .iter()
                .fold(0u64, |v, &b| v * 10 + u64::from(b - b'0'));
            let mut carry = u128::from(value);
            for limb in limbs.iter_mut() {
                let t = u128::from(*limb) * u128::from(10u64.pow(chunk.len() as u32)) + carry;
                *limb = t as u64;
                carry = t >> 64;
            }
            limbs.push(carry as u64);
            while limbs.last() == Some(&0) {
                limbs.pop();
            }
        }
        limbs
    }

    #[test]
    fn digits_match_schoolbook_in_every_radix() {
        let mut rng = SplitMix64(0x701);
        let (lengths, rounds): (&[usize], usize) = if cfg!(miri) {
            (&[0, 1, 2, 3], 2)
        } else {
            (&[0, 1, 2, 3, 4, 5, 8, 13, 32, 70], 4)
        };
        for &n in lengths {
            for round in 0..rounds {
                let mut limbs: Vec<u64> = (0..n).map(|_| rng.next()).collect();
                if let Some(top) = limbs.last_mut() {
                    *top >>= rng.next() % 64;
                }
                if round == 1 {
                    limbs.fill(u64::MAX);
                }
                let x = Integer::from_limbs_le(&limbs);
                let x = if round % 2 == 1 { -&x } else { x };
                assert_eq!(
                    Some(x.to_decimal()),
                    schoolbook(&x, 10),
                    "{n} limbs, round {round}"
                );
                for radix in 0..=40u8 {
                    assert_eq!(
                        x.to_radix_upper(radix),
                        schoolbook(&x, radix),
                        "{n} limbs, round {round}, radix {radix}"
                    );
                }
            }
        }
    }

    #[test]
    fn chunks_divide_as_u128() {
        let mut rng = SplitMix64(0x704);
        for radix in (3..=36u64).filter(|r| !r.is_power_of_two()) {
            let chunk = super::CHUNKS[radix as usize];
            assert_eq!(radix.checked_pow(chunk.k as u32), Some(chunk.power));
            assert!(radix.checked_pow(chunk.k as u32 + 1).is_none());
            let p = u128::from(chunk.power);
            let rounds = if cfg!(miri) { 8 } else { 2000 };
            for round in 0..rounds {
                let x = u128::from(rng.next()) << 64 | u128::from(rng.next());
                // Random values, and the neighbours of multiples of the power.
                let x = match round % 4 {
                    0 => x,
                    1 => x >> (rng.next() % 128),
                    2 => (x / p) * p,
                    _ => ((x / p) * p).wrapping_sub(1),
                };
                assert_eq!(
                    chunk.divrem_u128(x),
                    (x / p, (x % p) as u64),
                    "{x} by {radix}"
                );
                let limbs = [x as u64, (x >> 64) as u64];
                let mut q = [0; 2];
                let r = chunk.divrem(&mut q, &limbs);
                assert_eq!(
                    (u128::from(q[1]) << 64 | u128::from(q[0]), r),
                    (x / p, (x % p) as u64)
                );
            }
        }
    }

    #[test]
    fn powers_of_the_radix_and_their_neighbours() {
        for radix in 2..=36u8 {
            let k = super::CHUNKS[usize::from(radix)].k as u64;
            let base = Integer::from_limbs_le(&[u64::from(radix)]);
            let exponents = if cfg!(miri) {
                vec![1, k]
            } else {
                vec![1, k - 1, k, k + 1, 2 * k, 3 * k + 1]
            };
            for j in exponents {
                let p = base.checked_pow(j).unwrap();
                let below = p.try_sub(&Integer::ONE).unwrap();
                let above = p.try_add(&Integer::ONE).unwrap();
                for x in [below, p, above] {
                    assert_eq!(
                        x.to_radix_upper(radix),
                        schoolbook(&x, radix),
                        "{radix}^{j}"
                    );
                    let x = -&x;
                    assert_eq!(
                        x.to_radix_upper(radix),
                        schoolbook(&x, radix),
                        "-{radix}^{j}"
                    );
                }
            }
        }
    }

    #[test]
    fn long_numbers_split_by_powers() {
        let mut rng = SplitMix64(0x703);
        let lengths: &[usize] = if cfg!(miri) {
            &[70]
        } else {
            &[65, 100, 257, 600, 1500]
        };
        for &n in lengths {
            let limbs: Vec<u64> = (0..n).map(|_| rng.next()).collect();
            let x = Integer::from_limbs_le(&limbs);
            let x = if n % 2 == 1 { -&x } else { x };
            assert_eq!(Some(x.to_decimal()), schoolbook(&x, 10), "{n} limbs");
            for radix in [3, 7, 12, 36] {
                assert_eq!(
                    x.to_radix_upper(radix),
                    schoolbook(&x, radix),
                    "{n} limbs, radix {radix}"
                );
            }
        }
        // Runs of zeros and nines across the splits: 10^e - 1, 10^e and 10^e + 1.
        let exponents: &[u64] = if cfg!(miri) {
            &[1300]
        } else {
            &[1300, 2432, 5000, 20_000]
        };
        for &e in exponents {
            let p = Integer::from_limbs_le(&[10]).checked_pow(e).unwrap();
            let below = p.try_sub(&Integer::ONE).unwrap();
            let above = p.try_add(&Integer::ONE).unwrap();
            for x in [below, p, above] {
                assert_eq!(Some(x.to_decimal()), schoolbook(&x, 10), "10^{e}");
            }
        }
    }

    #[test]
    fn decimal_digits_parse_as_schoolbook() {
        let parse = |text: &str| Integer::from_decimal_digits(text).map(|x| x.to_decimal());
        // The value read against Horner's rule, and its digits against the text without its
        // leading zeros.
        let check = |text: &str, what: &str| {
            let x = Integer::from_decimal_digits(text).unwrap();
            assert_eq!(x.limbs(), schoolbook_value(text), "{what}");
            let stripped = text.trim_start_matches('0');
            let want = if stripped.is_empty() { "0" } else { stripped };
            assert_eq!(x.to_decimal(), want, "{what}");
        };
        for text in [
            "0",
            "000",
            "0001",
            "9",
            "10",
            "9999999999999999999",
            "10000000000000000000",
            "18446744073709551615",
            "18446744073709551616",
            "00000000000000000000000000000000000000001",
        ] {
            check(text, text);
        }
        for text in ["", "-1", "+1", " 1", "1 ", "1_000", "12a", "\u{661}\u{662}"] {
            assert_eq!(parse(text), None, "{text:?}");
        }
        // Long runs of zeros, above and below the work by halves.
        let runs: &[(usize, &str)] = if cfg!(miri) {
            &[(300, "1")]
        } else {
            &[
                (3000, "1"),
                (2500, "123456789"),
                (9727, "1"),
                (9729, ""),
                (20_000, "7"),
            ]
        };
        for &(zeros, tail) in runs {
            let text = "0".repeat(zeros) + tail;
            check(&text, &format!("{zeros} zeros"));
        }
        let mut rng = SplitMix64(0x702);
        let lengths: &[usize] = if cfg!(miri) {
            &[1, 19, 20, 39, 400]
        } else {
            &[
                1, 18, 19, 20, 38, 39, 40, 57, 100, 1000, 3648, 3649, 9728, 9729, 12_160, 50_000,
            ]
        };
        for &len in lengths {
            let text: String = (0..len)
                .map(|_| char::from(b'0' + (rng.next() % 10) as u8))
                .collect();
            check(&text, &format!("{len} digits"));
        }
    }

    #[test]
    fn the_largest_numbers_fill_the_capacity() {
        // The nines of a length write the largest number of that length. At 634 lengths from
        // 20 to 1,291 digits it needs every limb of the capacity of `parse_chunks`, where the
        // assertion before each push has no limb to spare.
        let longest = if cfg!(miri) { 60 } else { 1_300 };
        for len in 1..=longest {
            let text = "9".repeat(len);
            assert_eq!(
                super::parse_chunks(text.as_bytes()),
                Some(schoolbook_value(&text)),
                "{len} nines"
            );
        }
    }

    #[test]
    fn leading_zeros_parse_as_the_digits_after_them() {
        // Runs of zeros before short and long digits, and alone: the value of the digits
        // after the zeros, which the work by halves reaches only past 9,728 digits; a
        // byte that is not a digit, before or after the zeros, still refuses the text.
        let mut rng = SplitMix64(0x706);
        let (zeros, tails): (&[usize], &[usize]) = if cfg!(miri) {
            (&[1, 400], &[0, 1, 20])
        } else {
            (
                &[1, 19, 9_727, 9_728, 50_000],
                &[0, 1, 2, 19, 3_649, 9_728, 9_729, 12_160],
            )
        };
        for &z in zeros {
            for &t in tails {
                let mut tail: Vec<u8> = (0..t).map(|_| b'0' + (rng.next() % 10) as u8).collect();
                if let Some(first) = tail.first_mut() {
                    *first = b'1' + (rng.next() % 9) as u8;
                }
                let mut text = vec![b'0'; z];
                text.extend_from_slice(&tail);
                let expected = if t == 0 {
                    Some(Vec::new())
                } else {
                    super::from_decimal_digits(&tail)
                };
                assert_eq!(
                    super::from_decimal_digits(&text),
                    expected,
                    "{z} zeros, {t} digits"
                );
                for &bad in b"a " {
                    let mut before = text.clone();
                    before.insert(0, bad);
                    let mut after = text.clone();
                    after.push(bad);
                    assert_eq!(super::from_decimal_digits(&before), None, "{z} zeros, {t}");
                    assert_eq!(super::from_decimal_digits(&after), None, "{z} zeros, {t}");
                }
            }
        }
    }

    #[test]
    fn parsing_by_halves_with_short_leaves() {
        // The work by halves of long texts, on short ones split into short parts: random
        // digits, and one random digit before runs of zeros and of nines.
        let mut rng = SplitMix64(0x705);
        let lengths: &[usize] = if cfg!(miri) {
            &[20, 39, 77, 150]
        } else {
            &[20, 38, 39, 57, 58, 76, 77, 100, 152, 153, 500, 1000]
        };
        for leaf in [19, 38, 57] {
            for &len in lengths {
                for fill in [None, Some(b'0'), Some(b'9')] {
                    let text: Vec<u8> = (0..len)
                        .map(|i| match fill {
                            Some(d) if i > 0 => d,
                            _ => b'0' + (rng.next() % 10) as u8,
                        })
                        .collect();
                    assert_eq!(
                        super::parse_halves(&text, leaf),
                        super::parse_chunks(&text),
                        "{len} digits, parts of at most {leaf}"
                    );
                }
            }
        }
    }
}
