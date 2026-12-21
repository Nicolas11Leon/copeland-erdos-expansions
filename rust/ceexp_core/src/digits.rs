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
/// (`benchmarks/results/gates_v4.1_e1_e2_x86_64.md`, §4.4).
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
    for p in Primes::with_segment(segment_for(n_digits)) {
        push_decimal_ascii(&mut out, p);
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
}
