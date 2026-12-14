//! Prime sieves: an incremental segmented generator and `primes_up_to`.
//!
//! Mirrors `ceexp.constant._iter_primes` and `ceexp.constant.primes_up_to`. Both list
//! the primes in increasing order; the segment size changes only the speed, never the
//! output.

use crate::KernelError;

/// Default number of odd candidates per segment, as in the Python reference.
pub const DEFAULT_SEGMENT: usize = 262_144;

/// The primes 2, 3, 5, 7, ... in increasing order, from a segmented odd-only sieve of
/// Eratosthenes.
///
/// The iterator stops only if the next segment would pass `u64::MAX`, far beyond any
/// range that fits in memory.
#[derive(Debug, Clone)]
pub struct Primes {
    two_pending: bool,
    /// Odd primes up to `base_limit`, used to cross off composites in each segment.
    base: Vec<u64>,
    base_limit: u64,
    /// First number of the current segment (odd); bit `i` stands for `seg_low + 2 i`.
    seg_low: u64,
    /// Number of odd candidates represented in `seg`.
    seg_bits: usize,
    /// Bit-packed odd-candidate flags (1 bit per odd integer, 1 = prime candidate).
    seg: Vec<u64>,
    /// Current word index in `seg` and remaining set bits in that word.
    word_idx: usize,
    cur_word: u64,
    started: bool,
    exhausted: bool,
}

impl Default for Primes {
    fn default() -> Self {
        Self::new()
    }
}

impl Primes {
    /// A generator with the default segment size.
    pub fn new() -> Self {
        Self::with_segment(DEFAULT_SEGMENT)
    }

    /// A generator whose segments hold `segment` odd candidates (at least one).
    pub fn with_segment(segment: usize) -> Self {
        let seg_bits = segment.max(1);
        let words = seg_bits.div_ceil(64);
        Primes {
            two_pending: true,
            base: Vec::new(),
            base_limit: 1,
            seg_low: 3,
            seg_bits,
            seg: vec![0u64; words],
            word_idx: words,
            cur_word: 0,
            started: false,
            exhausted: false,
        }
    }

    /// Sieves the next segment. Returns `false` once the range would pass `u64::MAX`.
    fn refill(&mut self) -> bool {
        let span = 2 * self.seg_bits as u64;
        if self.started {
            match self.seg_low.checked_add(span) {
                Some(low) => self.seg_low = low,
                None => return false,
            }
        }
        self.started = true;
        let low = self.seg_low;
        let Some(high) = low.checked_add(span) else {
            return false;
        };
        let root = (high - 1).isqrt();
        if root > self.base_limit {
            let new_limit = root.max(64);
            self.base = odd_primes_up_to(new_limit);
            self.base_limit = new_limit;
        }
        self.seg.fill(!0u64);
        let rem_bits = self.seg_bits & 63;
        if rem_bits != 0 {
            if let Some(last) = self.seg.last_mut() {
                *last = (1u64 << rem_bits) - 1;
            }
        }
        let len = self.seg_bits;
        for &p in &self.base {
            let Some(p2) = p.checked_mul(p) else { break };
            if p2 >= high {
                break;
            }
            // First odd multiple of p that is >= low, never below p^2 (as in Python).
            let start = if p2 >= low {
                p2
            } else {
                let rem = (low - p2) % (2 * p);
                low + if rem == 0 { 0 } else { 2 * p - rem }
            };
            let mut index = ((start - low) / 2) as usize;
            let step = p as usize;
            while index < len {
                self.seg[index >> 6] &= !(1u64 << (index & 63));
                index += step;
            }
        }
        self.word_idx = 0;
        self.cur_word = self.seg[0];
        true
    }
}

impl Iterator for Primes {
    type Item = u64;

    fn next(&mut self) -> Option<u64> {
        if self.two_pending {
            self.two_pending = false;
            return Some(2);
        }
        if self.exhausted {
            return None;
        }
        loop {
            while self.cur_word == 0 {
                self.word_idx += 1;
                if self.word_idx >= self.seg.len() {
                    if !self.refill() {
                        self.exhausted = true;
                        return None;
                    }
                    break;
                }
                self.cur_word = self.seg[self.word_idx];
            }
            if self.cur_word != 0 {
                let tz = self.cur_word.trailing_zeros() as usize;
                self.cur_word &= self.cur_word - 1;
                let index = (self.word_idx << 6) | tz;
                return Some(self.seg_low + 2 * index as u64);
            }
        }
    }
}

/// Odd primes up to `limit`, from a bit-packed odd-only sieve (used for the base primes).
fn odd_primes_up_to(limit: u64) -> Vec<u64> {
    if limit < 3 {
        return Vec::new();
    }
    let half = ((limit - 1) / 2) as usize; // bit i stands for 2 i + 1
    let total_bits = half + 1;
    let words = total_bits.div_ceil(64);
    let mut flags = vec![!0u64; words];
    flags[0] &= !1u64; // 1 is not prime
    let rem_bits = total_bits & 63;
    if rem_bits != 0 {
        if let Some(last) = flags.last_mut() {
            *last &= (1u64 << rem_bits) - 1;
        }
    }
    let root = limit.isqrt();
    let mut i = 1usize;
    while (2 * i + 1) as u64 <= root {
        if (flags[i >> 6] >> (i & 63)) & 1 != 0 {
            let p = 2 * i + 1;
            let mut j = (p * p - 1) / 2;
            while j <= half {
                flags[j >> 6] &= !(1u64 << (j & 63));
                j += p;
            }
        }
        i += 1;
    }
    let mut out = Vec::new();
    for (w_idx, &word_val) in flags.iter().enumerate() {
        let mut w = word_val;
        let base_bit = w_idx << 6;
        while w != 0 {
            let tz = w.trailing_zeros() as usize;
            w &= w - 1;
            out.push(2 * (base_bit | tz) as u64 + 1);
        }
    }
    out
}

/// All primes `p <= limit`, in increasing order.
///
/// Fails with [`KernelError::Alloc`] when the output cannot be allocated, which the
/// bindings turn into `MemoryError`, as the Python reference does for huge limits.
pub fn primes_up_to(limit: u64) -> Result<Vec<u64>, KernelError> {
    if limit < 2 {
        return Ok(Vec::new());
    }
    let mut out = Vec::new();
    out.try_reserve_exact(prime_count_bound(limit))
        .map_err(|_| KernelError::Alloc)?;
    let odd_candidates = usize::try_from((limit - 1) / 2).unwrap_or(usize::MAX);
    for p in Primes::with_segment(odd_candidates.clamp(1, DEFAULT_SEGMENT)) {
        if p > limit {
            break;
        }
        if out.len() == out.capacity() {
            out.try_reserve(1 + out.len() / 8)
                .map_err(|_| KernelError::Alloc)?;
        }
        out.push(p);
    }
    Ok(out)
}

/// Capacity hint: an upper bound on the number of primes up to `x >= 2`.
///
/// Rosser–Schoenfeld (1962): pi(x) < 1.25506 x / ln x for every x > 1. The bound is
/// evaluated in `f64` only to size a buffer. The sieve itself is exact, so rounding
/// here can cost at most one reallocation, never a wrong or missing prime.
fn prime_count_bound(x: u64) -> usize {
    let xf = x as f64;
    let bound = 1.25506 * xf / xf.ln() + 64.0;
    if bound >= usize::MAX as f64 {
        usize::MAX
    } else {
        bound as usize
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Independent oracle: trial division by every integer up to the square root.
    fn is_prime_naive(n: u64) -> bool {
        if n < 2 {
            return false;
        }
        let mut d = 2;
        while d * d <= n {
            if n % d == 0 {
                return false;
            }
            d += 1;
        }
        true
    }

    #[test]
    fn generator_matches_trial_division_for_every_segment_size() {
        let naive: Vec<u64> = (0..30_000).filter(|&n| is_prime_naive(n)).collect();
        for segment in [1, 2, 3, 7, 64, 1_000, DEFAULT_SEGMENT] {
            let got: Vec<u64> = Primes::with_segment(segment).take(naive.len()).collect();
            assert_eq!(got, naive, "segment {segment}");
        }
    }

    #[test]
    fn primes_up_to_matches_trial_division_for_small_limits() {
        for limit in 0..=3_000u64 {
            let naive: Vec<u64> = (0..=limit).filter(|&n| is_prime_naive(n)).collect();
            assert_eq!(primes_up_to(limit).unwrap(), naive, "limit {limit}");
        }
    }

    #[test]
    fn prime_counts_match_known_values() {
        // pi(10^k) for k = 1..7 (OEIS A006880).
        let known = [
            (10u64, 4usize),
            (100, 25),
            (1_000, 168),
            (10_000, 1_229),
            (100_000, 9_592),
            (1_000_000, 78_498),
            (10_000_000, 664_579),
        ];
        for (limit, count) in known {
            assert_eq!(primes_up_to(limit).unwrap().len(), count, "pi({limit})");
        }
    }

    #[test]
    fn squares_of_primes_are_never_listed() {
        for p in [2u64, 3, 5, 7, 11, 101, 997, 7_919, 65_521] {
            let square = p * p;
            let primes = primes_up_to(square).unwrap();
            assert!(primes.binary_search(&square).is_err(), "{square} listed");
            let largest = (0..=square).rev().find(|&n| is_prime_naive(n));
            assert_eq!(primes.last().copied(), largest, "limit {square}");
        }
    }

    #[test]
    fn absurd_limit_fails_with_alloc_error() {
        assert_eq!(primes_up_to(u64::MAX), Err(KernelError::Alloc));
    }
}
