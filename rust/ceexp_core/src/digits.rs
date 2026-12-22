//! Digits of two concatenation constants, in any base from 2 to 256: Copeland–Erdős
//! (the primes) and Champernowne (the positive integers).
//!
//! Mirrors `concatenation_digits`, `copeland_erdos_digits` and `champernowne_digits`
//! in `ceexp.constant`. Digits are returned as values `0..base`, one byte each, except
//! for the decimal Copeland–Erdős string, which is ASCII.

use crate::KernelError;
use crate::sieve::{DEFAULT_SEGMENT, Primes};

/// Largest base whose digits fit in one byte.
pub const MAX_BASE: u32 = 256;

fn checked_base(base: u32) -> Result<u64, KernelError> {
    if (2..=MAX_BASE).contains(&base) {
        Ok(u64::from(base))
    } else {
        Err(KernelError::InvalidArgument(
            "base must be between 2 and 256",
        ))
    }
}

/// Reserves room for `n_digits` digits plus one more number (at most 64 digits).
fn reserve(out: &mut Vec<u8>, n_digits: usize) -> Result<(), KernelError> {
    out.try_reserve_exact(n_digits.saturating_add(64))
        .map_err(|_| KernelError::Alloc)
}

/// Segment size of the Python reference for a request of `n_digits` digits.
fn segment_for(n_digits: usize) -> usize {
    n_digits.saturating_mul(2).clamp(64, DEFAULT_SEGMENT)
}

/// Two-digit lookup table for base-10 ASCII conversion (`00`..`99`).
const DEC_PAIRS_ASCII: &[u8; 200] = b"\
0001020304050607080910111213141516171819\
2021222324252627282930313233343536373839\
4041424344454647484950515253545556575859\
6061626364656667686970717273747576777879\
8081828384858687888990919293949596979899";

/// Two-digit lookup table for base-10 byte-valued digits (`0..9`).
const DEC_PAIRS_VAL: [u8; 200] = {
    let mut t = [0u8; 200];
    let mut i = 0;
    while i < 200 {
        t[i] = DEC_PAIRS_ASCII[i] - b'0';
        i += 1;
    }
    t
};

/// Appends the digits of `n >= 1` in `base`, most significant first.
#[inline]
fn push_digits(out: &mut Vec<u8>, mut n: u64, base: u64) {
    let mut buf = [0u8; 64];
    let mut start = buf.len();
    if base.is_power_of_two() {
        let shift = base.trailing_zeros();
        let mask = base - 1;
        while n > 0 {
            start -= 1;
            buf[start] = (n & mask) as u8;
            n >>= shift;
        }
    } else if base == 10 {
        while n >= 100 {
            let idx = ((n % 100) as usize) * 2;
            n /= 100;
            start -= 2;
            buf[start] = DEC_PAIRS_VAL[idx];
            buf[start + 1] = DEC_PAIRS_VAL[idx + 1];
        }
        if n >= 10 {
            let idx = (n as usize) * 2;
            start -= 2;
            buf[start] = DEC_PAIRS_VAL[idx];
            buf[start + 1] = DEC_PAIRS_VAL[idx + 1];
        } else {
            start -= 1;
            buf[start] = n as u8;
        }
    } else {
        while n > 0 {
            start -= 1;
            buf[start] = (n % base) as u8;
            n /= base;
        }
    }
    out.extend_from_slice(&buf[start..]);
}

/// Appends `v` in decimal ASCII as Python's `str(int)` writes it: a leading `-` when
/// negative, and no leading zeros. The terms of a certificate up to `i64` take this
/// path into the text that `ceexp` hashes for `terms_sha256`.
pub fn push_decimal_i64(out: &mut Vec<u8>, v: i64) {
    if v < 0 {
        out.push(b'-');
    }
    match v.unsigned_abs() {
        0 => out.push(b'0'),
        n => push_decimal_ascii(out, n),
    }
}

/// Appends the decimal digits of `n >= 1` as ASCII using 2-digit chunks.
///
/// `#[inline(always)]`: with a second caller, `push_decimal_i64` (B2.2, #353), `#[inline]`
/// no longer brought it into the loop over the primes of `copeland_erdos_ascii`, which
/// called it once per prime and took 6 % longer at `2·10^6` digits
/// (`benchmarks/results/gates_v4.1_e1_e2_x86_64.md`, §4.4). Since 4.2.0 that loop calls it
/// only for the primes below `10^4` and from `10^8` on, and [`Block`] writes the others
/// (#432).
#[inline(always)]
fn push_decimal_ascii(out: &mut Vec<u8>, mut n: u64) {
    let mut buf = [0u8; 20];
    let mut start = buf.len();
    while n >= 100 {
        let idx = ((n % 100) as usize) * 2;
        n /= 100;
        start -= 2;
        buf[start] = DEC_PAIRS_ASCII[idx];
        buf[start + 1] = DEC_PAIRS_ASCII[idx + 1];
    }
    if n >= 10 {
        let idx = (n as usize) * 2;
        start -= 2;
        buf[start] = DEC_PAIRS_ASCII[idx];
        buf[start + 1] = DEC_PAIRS_ASCII[idx + 1];
    } else {
        start -= 1;
        buf[start] = b'0' + n as u8;
    }
    out.extend_from_slice(&buf[start..]);
}

/// The four ASCII digits of `v < 10^4`, zeros included, the first in the low byte: the
/// order of `u32::to_le_bytes` (#432).
///
/// `v / 100` and `v % 100` go to the two 16-bit halves, each half splits into its tens, in
/// its low byte, and its units, in its high byte, and `0x30` turns each digit into ASCII.
/// The divisions are products and shifts. `(v · 5,243) >> 19` is `v / 100` for every
/// `v < 10^4` (the first exception is 43,699): the error of the product,
/// `v (5,243 / 2^19 − 1 / 100) < 0.0023`, stays below `0.01`, the least distance from
/// `v / 100` up to the next integer. Likewise `(w · 103) >> 10` is `w / 10` for every
/// `w < 100` (the first exception is 179), with an error below `0.059` against `0.1`. No
/// product carries into the other half, since `9,999 · 5,243 < 2^32` and `99 · 103 < 2^16`,
/// and the mask keeps the four bits of each tens digit.
#[inline(always)]
fn ascii4(v: u32) -> u32 {
    let hundreds = (v * 5_243) >> 19;
    let halves = hundreds | ((v - hundreds * 100) << 16);
    let tens = ((halves * 103) >> 10) & 0x000F_000F;
    tens | ((halves - tens * 10) << 8) | 0x3030_3030
}

/// Least integer that [`Block`] writes: below `10^4` the primes have 1 to 4 digits.
const BLOCK_MIN: u32 = 10_000;
/// Bound of the integers that [`Block`] writes: from `10^8` on they have 9 digits or more.
const BLOCK_END: u32 = 100_000_000;

/// Writes integers `p` from `10^4` to `10^8 − 1`, of 5 to 8 digits, in decimal ASCII (#432).
///
/// Such an integer is `10^4 h + l` with `h` from 1 to 9,999 and `l < 10^4`. Its digits are
/// those of `h` without leading zeros, then the four of `l`, zeros included. A `Block` keeps
/// the digits of the `h` of its last call, which change once every `10^4` integers, and with
/// them the width, which changes at `10^5`, `10^6` and `10^7`. For primes in increasing order,
/// a call then writes the four digits of `l` into one `u64` after those of `h` and copies its
/// 8 bytes, of which the first 5 to 8 stay. In 4.1.0, [`push_decimal_ascii`] divided each prime
/// in a loop and copied a slice of variable length.
struct Block {
    /// `10^4 h`, or 0 before the first call, which then computes `h`.
    base: u32,
    /// The digits of `h` in ASCII, the first in the low byte, and zero bytes above them.
    head: u64,
    /// The shift of the digits of `l` above those of `h`: 8 bits per digit of `h`.
    shift: u32,
    /// The bytes of the copy past the last digit: 4 less the digits of `h`.
    skip: usize,
}

impl Block {
    const fn new() -> Self {
        Block {
            base: 0,
            head: 0,
            shift: 0,
            skip: 0,
        }
    }

    /// Appends the digits of `p`, `10^4 <= p < 10^8`. A `p` outside the block of `10^4`
    /// integers of the last call, below it as well as above, computes the digits of its `h`
    /// first, so the calls may come in any order.
    #[inline(always)]
    fn push(&mut self, out: &mut Vec<u8>, p: u32) {
        debug_assert!((BLOCK_MIN..BLOCK_END).contains(&p));
        let mut low = p.wrapping_sub(self.base);
        if low >= 10_000 {
            let high = p / 10_000;
            let digits =
                1 + usize::from(high >= 10) + usize::from(high >= 100) + usize::from(high >= 1_000);
            self.base = high * 10_000;
            self.shift = 8 * digits as u32;
            self.head = u64::from(ascii4(high) >> (32 - self.shift));
            self.skip = 4 - digits;
            low = p - self.base;
        }
        let text = self.head | (u64::from(ascii4(low)) << self.shift);
        out.extend_from_slice(&text.to_le_bytes());
        out.truncate(out.len() - self.skip);
    }
}

/// First `n_digits` digits after the radix point of 0.(2)(3)(5)(7)(11)... in `base`.
pub fn concatenation_digits(n_digits: usize, base: u32) -> Result<Vec<u8>, KernelError> {
    let mut out = Vec::new();
    if n_digits == 0 {
        return Ok(out);
    }
    let base = checked_base(base)?;
    reserve(&mut out, n_digits)?;
    for p in Primes::with_segment(segment_for(n_digits)) {
        push_digits(&mut out, p, base);
        if out.len() >= n_digits {
            out.truncate(n_digits);
            return Ok(out);
        }
    }
    Err(KernelError::InvalidArgument("prime range exhausted"))
}

/// First `n_digits` decimal digits of the Copeland–Erdős constant, as ASCII bytes.
pub fn copeland_erdos_ascii(n_digits: usize) -> Result<Vec<u8>, KernelError> {
    let mut out = Vec::new();
    if n_digits == 0 {
        return Ok(out);
    }
    reserve(&mut out, n_digits)?;
    let mut block = Block::new();
    for p in Primes::with_segment(segment_for(n_digits)) {
        match u32::try_from(p) {
            Ok(mid @ BLOCK_MIN..BLOCK_END) => block.push(&mut out, mid),
            _ => push_decimal_ascii(&mut out, p),
        }
        if out.len() >= n_digits {
            out.truncate(n_digits);
            return Ok(out);
        }
    }
    Err(KernelError::InvalidArgument("prime range exhausted"))
}

/// First `n_digits` digits after the radix point of 0.(1)(2)(3)... in `base`.
///
/// As in Python, the base is checked before `n_digits`.
pub fn champernowne_digits(n_digits: usize, base: u32) -> Result<Vec<u8>, KernelError> {
    let base = checked_base(base)?;
    let mut out = Vec::new();
    if n_digits == 0 {
        return Ok(out);
    }
    reserve(&mut out, n_digits)?;
    let mut k: u64 = 1;
    while out.len() < n_digits {
        push_digits(&mut out, k, base);
        k += 1;
    }
    out.truncate(n_digits);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decimal_i64_is_written_as_python_str() {
        let mut values = vec![0, 1, -1, 9, -9, i64::MAX, i64::MIN, i64::MIN + 1];
        let mut p: i64 = 1;
        for _ in 0..18 {
            p *= 10;
            values.extend([p - 1, p, p + 1, 1 - p, -p, -1 - p]);
        }
        for v in values {
            let mut out = b"7,".to_vec();
            push_decimal_i64(&mut out, v);
            assert_eq!(out, format!("7,{v}").into_bytes(), "{v}");
        }
    }

    /// Independent oracle for digits: repeated division into a vector, then reversal.
    fn naive_digits(mut n: u64, base: u64) -> Vec<u8> {
        let mut digits = Vec::new();
        while n > 0 {
            digits.push((n % base) as u8);
            n /= base;
        }
        digits.reverse();
        digits
    }

    /// Independent oracle for primes: trial division.
    fn naive_primes(count: usize) -> Vec<u64> {
        let mut primes = Vec::with_capacity(count);
        let mut n = 2u64;
        while primes.len() < count {
            if primes
                .iter()
                .take_while(|&&p| p * p <= n)
                .all(|&p| n % p != 0)
            {
                primes.push(n);
            }
            n += 1;
        }
        primes
    }

    const LENGTHS: [usize; 12] = [1, 2, 3, 4, 5, 6, 39, 40, 41, 997, 1_000, 20_000];

    #[test]
    fn decimal_copeland_erdos_prefix_is_a033308() {
        let digits = copeland_erdos_ascii(40).unwrap();
        assert_eq!(digits, b"2357111317192329313741434753596167717379");
    }

    #[test]
    fn copeland_erdos_matches_concatenated_decimal_primes() {
        let naive: String = naive_primes(6_000).iter().map(u64::to_string).collect();
        for n in LENGTHS {
            assert_eq!(
                copeland_erdos_ascii(n).unwrap(),
                &naive.as_bytes()[..n],
                "n {n}"
            );
        }
    }

    #[test]
    fn concatenation_matches_naive_digits_in_every_base() {
        let primes = naive_primes(25_000);
        let bases = (2u32..=40).chain([127, 128, 255, 256]);
        for base in bases {
            let naive: Vec<u8> = primes
                .iter()
                .flat_map(|&p| naive_digits(p, u64::from(base)))
                .collect();
            for n in LENGTHS {
                let got = concatenation_digits(n, base).unwrap();
                assert_eq!(got, &naive[..n], "base {base}, n {n}");
            }
        }
    }

    #[test]
    fn decimal_concatenation_agrees_with_the_ascii_string() {
        let values = concatenation_digits(50_000, 10).unwrap();
        let ascii: Vec<u8> = values.iter().map(|d| b'0' + d).collect();
        assert_eq!(ascii, copeland_erdos_ascii(50_000).unwrap());
    }

    #[test]
    fn champernowne_matches_naive_digits_in_every_base() {
        for base in (2u32..=40).chain([255, 256]) {
            let naive: Vec<u8> = (1..=25_000u64)
                .flat_map(|k| naive_digits(k, u64::from(base)))
                .collect();
            for n in LENGTHS {
                let got = champernowne_digits(n, base).unwrap();
                assert_eq!(got, &naive[..n], "base {base}, n {n}");
            }
        }
    }

    #[test]
    fn argument_checks_follow_the_python_order() {
        // concatenation_digits returns [] for n_digits <= 0 before looking at the base.
        assert_eq!(concatenation_digits(0, 1), Ok(Vec::new()));
        assert!(concatenation_digits(1, 1).is_err());
        assert!(concatenation_digits(1, 257).is_err());
        // champernowne_digits checks the base first.
        assert!(champernowne_digits(0, 1).is_err());
        assert_eq!(champernowne_digits(0, 10), Ok(Vec::new()));
        assert_eq!(copeland_erdos_ascii(0), Ok(Vec::new()));
    }

    #[test]
    fn absurd_lengths_fail_with_alloc_error() {
        assert_eq!(copeland_erdos_ascii(usize::MAX), Err(KernelError::Alloc));
        assert_eq!(concatenation_digits(usize::MAX, 2), Err(KernelError::Alloc));
        assert_eq!(champernowne_digits(usize::MAX, 2), Err(KernelError::Alloc));
    }

    #[test]
    fn ascii4_writes_every_group_of_four_digits() {
        for v in 0..10_000u32 {
            assert_eq!(
                &ascii4(v).to_le_bytes()[..],
                format!("{v:04}").as_bytes(),
                "{v}"
            );
        }
    }

    /// The digits of `values` through one `Block`, against `u32::to_string`.
    fn assert_block_writes(values: impl IntoIterator<Item = u32>) {
        let mut block = Block::new();
        let (mut got, mut want) = (Vec::new(), String::new());
        for p in values {
            block.push(&mut got, p);
            want.push_str(&p.to_string());
        }
        assert!(!want.is_empty());
        assert_eq!(String::from_utf8(got).unwrap(), want);
    }

    /// Pseudo-random values for the tests below (xorshift64).
    fn xorshift(state: &mut u64) -> u64 {
        *state ^= *state << 13;
        *state ^= *state >> 7;
        *state ^= *state << 17;
        *state
    }

    #[test]
    fn block_writes_every_width_and_every_block() {
        // Every integer within 3,000 of each power of ten from 10^4 to 10^8.
        for k in 4..=8 {
            let power = 10u32.pow(k);
            assert_block_writes(
                power.saturating_sub(3_000).max(BLOCK_MIN)..(power + 3_000).min(BLOCK_END),
            );
        }
        // Two integers on each side of every multiple of 10^4 below 10^6, and of every
        // seventh one from 10^6 to 10^8.
        let edges = |h: u32| {
            (h * 10_000 - 2..h * 10_000 + 3).filter(|p| (BLOCK_MIN..BLOCK_END).contains(p))
        };
        assert_block_writes((1..100).flat_map(edges));
        assert_block_writes((100..10_000).step_by(7).flat_map(edges));
        // Increasing, with gaps from 1 to 30,000, which skip blocks.
        let mut state = 0x9E37_79B9_7F4A_7C15;
        let mut p = BLOCK_MIN;
        assert_block_writes(std::iter::from_fn(|| {
            p = p
                .checked_add(1 + (xorshift(&mut state) % 30_000) as u32)
                .filter(|&q| q < BLOCK_END)?;
            Some(p)
        }));
        // In any order: a value below the block of the call before computes its own.
        let span = u64::from(BLOCK_END - BLOCK_MIN);
        assert_block_writes((0..20_000).map(|_| BLOCK_MIN + (xorshift(&mut state) % span) as u32));
        assert_block_writes((BLOCK_MIN..BLOCK_MIN + 50).rev().chain([
            BLOCK_END - 1,
            BLOCK_MIN,
            BLOCK_MIN,
        ]));
    }

    /// `pi(10^k)` for `k` from 1 to 8 (OEIS A006880), independent of the sieve.
    const PRIMES_BELOW_POWERS_OF_TEN: [usize; 8] =
        [4, 25, 168, 1_229, 9_592, 78_498, 664_579, 5_761_455];

    /// Independent oracle for primality: trial division.
    fn is_prime(n: u64) -> bool {
        n >= 2 && (2..).take_while(|d| d * d <= n).all(|d| n % d != 0)
    }

    #[test]
    fn copeland_erdos_crosses_every_width_of_the_primes() {
        // The digits of the primes below 10^k, from the counts alone: 4,719 for k = 4, then
        // 46,534, 459,970, 4,562,537 and 45,337,545 for k = 8.
        let mut offsets = Vec::new();
        let (mut digits, mut below) = (0, 0);
        for (k, &count) in (1..).zip(&PRIMES_BELOW_POWERS_OF_TEN) {
            digits += k * (count - below);
            below = count;
            offsets.push(digits);
        }
        assert_eq!(
            offsets[3..],
            [4_719, 46_534, 459_970, 4_562_537, 45_337_545]
        );
        // Up to 10^7 in debug builds, where the sieve up to 10^8 takes seconds.
        let top = if cfg!(debug_assertions) { 7 } else { 8 };
        let text = copeland_erdos_ascii(offsets[top - 1] + 64).unwrap();
        for k in 4..=top {
            let power = 10u64.pow(k as u32);
            let at = offsets[k - 1];
            // The three primes on each side of 10^k, by trial division.
            let mut below: Vec<u64> = (1..power).rev().filter(|&n| is_prime(n)).take(3).collect();
            below.reverse();
            let above: Vec<u64> = (power..).filter(|&n| is_prime(n)).take(3).collect();
            let below: String = below.iter().map(u64::to_string).collect();
            let above: String = above.iter().map(u64::to_string).collect();
            assert_eq!(
                &text[at - below.len()..at],
                below.as_bytes(),
                "below 10^{k}"
            );
            assert_eq!(&text[at..at + above.len()], above.as_bytes(), "from 10^{k}");
            // Prefixes that end before, at, inside and after the first prime of k + 1 digits.
            for n in [at - 1, at, at + 1, at + k + 1] {
                assert_eq!(copeland_erdos_ascii(n).unwrap(), &text[..n], "{n} digits");
            }
        }
    }
}
