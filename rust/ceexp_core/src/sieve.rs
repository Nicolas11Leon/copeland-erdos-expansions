//! Prime sieves: an incremental segmented generator and `primes_up_to`.
//!
//! Mirrors `ceexp.constant._iter_primes` and `ceexp.constant.primes_up_to`. Both list
//! the primes in increasing order, from one segmented sieve of Eratosthenes on the wheel
//! of 30: a byte stands for 30 consecutive integers, and its 8 bits for those of them
//! prime to 30, the residues 1, 7, 11, 13, 17, 19, 23 and 29. A segment starts as the
//! pattern of the integers prime to every prime from 7 to 31, copied from three periods
//! computed at compile time, and each prime from 37 to the square root of its end then
//! crosses off its multiples, 8 per turn of the wheel. The segment size changes only the
//! speed, never the output.

// Wheel-30 segmented prime sieve (non-personal workshop alias: "Criba deslizante").
use crate::KernelError;

/// Default number of odd candidates per segment: a segment spans `2 DEFAULT_SEGMENT`
/// integers, in 32 KiB, the level-1 data cache of most x86_64 cores. Of the sizes from
/// 16 KiB to 512 KiB, it sieved fastest to 10^7 and 10^8 on an i5-10300H.
pub const DEFAULT_SEGMENT: usize = 491_520;

/// Words of 8 bytes in a segment of `DEFAULT_SEGMENT` odd candidates.
const DEFAULT_WORDS: usize = DEFAULT_SEGMENT.div_ceil(120);

/// Odd candidates in the first segment of a prime stream (#430), whose later segments
/// double up to the size of the stream, at most `DEFAULT_SEGMENT`. A stream that yields
/// a few primes then sieves 2,160 integers, 72 bytes, instead of the 983,040 of a full
/// segment, and a long one reaches full segments after nine doublings.
pub const FIRST_SEGMENT: usize = 1_024;

/// The residues modulo 30 of the integers prime to 30: bit `j` of a byte stands for the
/// integer `30 b + RESIDUES[j]`, where `b` is the index of the byte.
const RESIDUES: [u64; 8] = [1, 7, 11, 13, 17, 19, 23, 29];

/// The primes below 37. The pre-sieve crosses off 7 to 31, so they come from this table.
const SMALL_PRIMES: [u64; 11] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31];

/// The bit of each residue modulo 30 that is prime to 30, and 8 for the others.
const BIT_OF: [u8; 30] = {
    let mut bits = [8u8; 30];
    let mut j = 0;
    while j < 8 {
        bits[RESIDUES[j] as usize] = j as u8;
        j += 1;
    }
    bits
};

/// `RESIDUES`, then 31: the cofactors of one turn of the wheel and the first of the next.
const TURN: [u64; 9] = [1, 7, 11, 13, 17, 19, 23, 29, 31];

/// For each residue class `c` of a prime `p = 30 q + RESIDUES[c]` and each position `w`
/// on the wheel, `⌊RESIDUES[c] TURN[w] / 30⌋`. The multiple `p (30 k + TURN[w])` is the
/// integer of bit `BIT_OF[RESIDUES[c] TURN[w] mod 30]` of the byte
/// `k p + q TURN[w] + CARRIES[c][w]`.
const CARRIES: [[u64; 9]; 8] = {
    let mut table = [[0u64; 9]; 8];
    let mut c = 0;
    while c < 8 {
        let mut w = 0;
        while w < 9 {
            table[c][w] = RESIDUES[c] * TURN[w] / 30;
            w += 1;
        }
        c += 1;
    }
    table
};

/// The masks that clear the bit of the multiple at each position of the wheel, by class.
const MASKS: [[u8; 8]; 8] = {
    let mut table = [[0u8; 8]; 8];
    let mut c = 0;
    while c < 8 {
        let mut w = 0;
        while w < 8 {
            table[c][w] = !(1 << BIT_OF[(RESIDUES[c] * RESIDUES[w] % 30) as usize]);
            w += 1;
        }
        c += 1;
    }
    table
};

/// For each residue `r` modulo 30, the first position `w` on the wheel with
/// `RESIDUES[w] >= r`.
const NEXT_ON_WHEEL: [usize; 30] = {
    let mut table = [0usize; 30];
    let mut r = 0;
    while r < 30 {
        let mut w = 0;
        while RESIDUES[w] < r as u64 {
            w += 1;
        }
        table[r] = w;
        r += 1;
    }
    table
};

/// For each residue `r` modulo 30, the bits of the residues up to `r`.
const KEEP_UP_TO: [u8; 30] = {
    let mut table = [0u8; 30];
    let mut r = 0;
    while r < 30 {
        let mut j = 0;
        while j < 8 {
            if RESIDUES[j] <= r as u64 {
                table[r] |= 1 << j;
            }
            j += 1;
        }
        r += 1;
    }
    table
};

/// The offset of the integer of each bit of a little-endian word of 8 bytes from the
/// integer `30 b` of its first byte `b`.
const WORD_OFFSETS: [u64; 64] = {
    let mut table = [0u64; 64];
    let mut i = 0;
    while i < 64 {
        table[i] = 30 * (i as u64 / 8) + RESIDUES[i % 8];
        i += 1;
    }
    table
};

/// One period of the pre-sieve for `primes`, primes from 7 on whose product is `LEN`:
/// the bit of each integer prime to 30 that one of them divides is cleared, that prime
/// itself included.
const fn presieve_period<const LEN: usize>(primes: &[u64]) -> [u8; LEN] {
    let mut bytes = [u8::MAX; LEN];
    let mut i = 0;
    while i < primes.len() {
        let p = primes[i];
        // The odd multiples of p in the period: an even integer has no bit.
        let mut n = p;
        while n < 30 * LEN as u64 {
            let bit = BIT_OF[(n % 30) as usize];
            if bit < 8 {
                bytes[(n / 30) as usize] &= !(1 << bit);
            }
            n += 2 * p;
        }
        i += 1;
    }
    bytes
}

static PRESIEVE_7_11_13: [u8; 1001] = presieve_period(&[7, 11, 13]);
static PRESIEVE_17_19_23: [u8; 7429] = presieve_period(&[17, 19, 23]);
static PRESIEVE_29_31: [u8; 899] = presieve_period(&[29, 31]);

/// Fills the segment of `bytes` that starts at byte `start` with the integers prime to
/// every prime up to 31.
fn presieve(bytes: &mut [u8], start: u64) {
    copy_period(bytes, &PRESIEVE_7_11_13, start);
    and_period(bytes, &PRESIEVE_17_19_23, start);
    and_period(bytes, &PRESIEVE_29_31, start);
}

/// Copies the periodic `pattern` into `bytes`, from its byte `start mod pattern.len()`.
fn copy_period(bytes: &mut [u8], pattern: &[u8], start: u64) {
    let mut from = (start % pattern.len() as u64) as usize;
    let mut i = 0;
    while i < bytes.len() {
        let n = (bytes.len() - i).min(pattern.len() - from);
        bytes[i..i + n].copy_from_slice(&pattern[from..from + n]);
        i += n;
        from = 0;
    }
}

/// Clears in `bytes` the bits that the periodic `pattern` clears, from its byte
/// `start mod pattern.len()`.
fn and_period(bytes: &mut [u8], pattern: &[u8], start: u64) {
    let mut from = (start % pattern.len() as u64) as usize;
    let mut i = 0;
    while i < bytes.len() {
        let n = (bytes.len() - i).min(pattern.len() - from);
        for (byte, &mask) in bytes[i..i + n].iter_mut().zip(&pattern[from..from + n]) {
            *byte &= mask;
        }
        i += n;
        from = 0;
    }
}

/// A prime `p >= 37` that crosses off its multiples, with the next one to cross off.
#[derive(Debug, Clone, Copy)]
struct SievingPrime {
    /// The byte of the next multiple, counted from the start of the next segment.
    next: u64,
    /// `p / 30`, below `2^28` for every `p < 2^32`.
    quot: u32,
    /// The position on the wheel of the cofactor of the next multiple.
    wheel: u8,
}

/// Crosses off in `bytes` the multiples of the primes of class `C` (`p mod 30 =
/// RESIDUES[C]`) from the next multiple of each, and leaves each next multiple counted
/// from the end of `bytes`.
///
/// From the multiple at position 0 of a turn, those of the turn lie at fixed offsets,
/// and the next turn starts `p` bytes further on: whole turns cross off 8 multiples with
/// masks known at compile time. A turn cut by an end of the segment goes one multiple at
/// a time.
fn cross_off<const C: usize>(bytes: &mut [u8], primes: &mut [SievingPrime]) {
    let len = bytes.len() as u64;
    let masks = MASKS[C];
    let carries = CARRIES[C];
    for prime in primes {
        let quot = u64::from(prime.quot);
        let step = |w: usize| quot * (TURN[w + 1] - TURN[w]) + carries[w + 1] - carries[w];
        let mut at = prime.next;
        let mut w = usize::from(prime.wheel);
        while w != 0 && at < len {
            bytes[at as usize] &= masks[w];
            at += step(w);
            w = (w + 1) & 7;
        }
        if w == 0 && at < len {
            // A turn spans p bytes, and its offsets are below p. Bounding them by p - 1,
            // which changes none of them, lets the compiler drop the bounds checks.
            let span = (30 * quot + RESIDUES[C]) as usize;
            let offset = |w: usize| ((quot * (TURN[w] - 1) + carries[w]) as usize).min(span - 1);
            let (o1, o2, o3, o4) = (offset(1), offset(2), offset(3), offset(4));
            let (o5, o6, o7) = (offset(5), offset(6), offset(7));
            let mut turns = bytes[at as usize..].chunks_exact_mut(span);
            for turn in &mut turns {
                turn[0] &= masks[0];
                turn[o1] &= masks[1];
                turn[o2] &= masks[2];
                turn[o3] &= masks[3];
                turn[o4] &= masks[4];
                turn[o5] &= masks[5];
                turn[o6] &= masks[6];
                turn[o7] &= masks[7];
            }
            at = len - turns.into_remainder().len() as u64;
            while at < len {
                bytes[at as usize] &= masks[w];
                at += step(w);
                w = (w + 1) & 7;
            }
        }
        prime.next = at - len;
        prime.wheel = w as u8;
    }
}

/// The segmented sieve shared by [`Primes`] and [`primes_up_to`].
#[derive(Debug, Clone)]
struct WheelSieve {
    /// The bytes of the segments, a multiple of 8 of them.
    bytes: Vec<u8>,
    /// The byte where the next segment starts. The positions of the sieving primes
    /// count from it.
    next_start: u64,
    /// The sieving primes in use, by residue class modulo 30.
    active: [Vec<SievingPrime>; 8],
    /// Primes above those in use, in increasing order: `pending[taken..]` are left.
    pending: Vec<u64>,
    taken: usize,
    /// Every prime from 37 to `known` is in use or pending.
    known: u64,
}

impl WheelSieve {
    fn new(len: usize) -> Self {
        WheelSieve {
            bytes: vec![0; len],
            next_start: 0,
            active: Default::default(),
            pending: Vec::new(),
            taken: 0,
            known: 31,
        }
    }

    /// Sieves the next `len` bytes with every prime from 37 to `root`, so that an
    /// integer of the segment below `(root + 1)^2` keeps its bit if and only if it is a
    /// prime above 31. Returns the byte where the segment starts.
    fn sieve_next(&mut self, len: usize, root: u64) -> u64 {
        let start = self.next_start;
        if root > self.known {
            self.extend(root);
        }
        while let Some(&p) = self.pending.get(self.taken) {
            if p > root {
                break;
            }
            self.activate(p, start);
            self.taken += 1;
        }
        let bytes = &mut self.bytes[..len];
        presieve(bytes, start);
        if start == 0 {
            bytes[0] &= !1; // 1 is not prime.
        }
        let [a0, a1, a2, a3, a4, a5, a6, a7] = &mut self.active;
        cross_off::<0>(bytes, a0);
        cross_off::<1>(bytes, a1);
        cross_off::<2>(bytes, a2);
        cross_off::<3>(bytes, a3);
        cross_off::<4>(bytes, a4);
        cross_off::<5>(bytes, a5);
        cross_off::<6>(bytes, a6);
        cross_off::<7>(bytes, a7);
        self.next_start = start + len as u64;
        start
    }

    /// Makes pending the primes up to `root` at least: twice as far as before, so that
    /// a stream sieves its base primes `O(log root)` times.
    fn extend(&mut self, root: u64) {
        let limit = root.max(2 * self.known).min(u64::from(u32::MAX));
        self.pending.drain(..self.taken);
        self.taken = 0;
        let known = self.known;
        self.pending
            .extend(odd_primes_up_to(limit).into_iter().filter(|&p| p > known));
        self.known = limit;
    }

    /// Puts `p` in use from the segment that starts at byte `start`: its next multiple
    /// is the first from that byte on whose cofactor lies in the turn of `p` or later, so
    /// that the cofactor exceeds 1. The multiples it crosses off below `p^2` are
    /// composite, and crossed off already.
    fn activate(&mut self, p: u64, start: u64) {
        let quot = p / 30;
        let c = usize::from(BIT_OF[(p % 30) as usize]);
        let cofactor = (30 * quot + 1).max((30 * start).div_ceil(p));
        let w = NEXT_ON_WHEEL[(cofactor % 30) as usize];
        let byte = cofactor / 30 * p + quot * RESIDUES[w] + CARRIES[c][w];
        self.active[c].push(SievingPrime {
            next: byte - start,
            quot: quot as u32,
            wheel: w as u8,
        });
    }
}

/// The word of 8 bytes at index `i` of `bytes`, little-endian.
fn word_at(bytes: &[u8], i: usize) -> u64 {
    let mut word = [0u8; 8];
    word.copy_from_slice(&bytes[8 * i..8 * i + 8]);
    u64::from_le_bytes(word)
}

/// The primes 2, 3, 5, 7, ... in increasing order, from a segmented sieve of
/// Eratosthenes on the wheel of 30.
///
/// The iterator stops only if the next segment would pass `u64::MAX`, far beyond any
/// range that fits in memory.
#[derive(Debug, Clone)]
pub struct Primes {
    /// The sieve, from the first segment on: listing the primes up to 31 allocates
    /// nothing.
    sieve: Option<Box<WheelSieve>>,
    /// Bytes of the next segment, and of the segments once grown: `len` doubles at each
    /// segment up to `max_len`.
    len: usize,
    max_len: usize,
    /// The number of `SMALL_PRIMES` already listed.
    small: usize,
    /// The current word of the segment, its index, the number of words of the segment,
    /// and the integer of its first byte.
    word: u64,
    index: usize,
    words: usize,
    word_base: u64,
}

impl Default for Primes {
    fn default() -> Self {
        Self::new()
    }
}

impl Primes {
    /// A generator whose segments grow from `FIRST_SEGMENT` odd candidates to the
    /// default segment size.
    pub fn new() -> Self {
        Self::with_segments(FIRST_SEGMENT, DEFAULT_SEGMENT)
    }

    /// A generator whose segments span at least `2 segment` integers, as those of an
    /// odd-only sieve of `segment` candidates (at least one).
    pub fn with_segment(segment: usize) -> Self {
        Self::with_segments(segment, segment)
    }

    /// A generator whose first segment spans at least `2 first` integers and each later
    /// one twice as many as the one before, up to the `2 segment` of `with_segment`; a
    /// `first` above `segment` counts as `segment`.
    pub fn with_segments(first: usize, segment: usize) -> Self {
        let max_len = 8 * segment.div_ceil(120).max(1);
        Primes {
            sieve: None,
            len: (8 * first.div_ceil(120).max(1)).min(max_len),
            max_len,
            small: 0,
            word: 0,
            index: 0,
            words: 0,
            word_base: 0,
        }
    }

    /// Sieves the next segment. Returns `false`, and changes nothing, once its last
    /// integer would pass `u64::MAX`.
    fn refill(&mut self) -> bool {
        let len = self.len;
        let sieve = self
            .sieve
            .get_or_insert_with(|| Box::new(WheelSieve::new(len)));
        let start = sieve.next_start;
        let Some(end) = start
            .checked_add(len as u64)
            .and_then(|end| end.checked_mul(30))
        else {
            return false;
        };
        if sieve.bytes.len() < len {
            sieve.bytes.resize(len, 0);
        }
        sieve.sieve_next(len, (end - 1).isqrt());
        self.word = word_at(&sieve.bytes, 0);
        self.word_base = 30 * start;
        self.words = len / 8;
        self.index = 0;
        self.len = len.saturating_mul(2).min(self.max_len);
        true
    }
}

impl Iterator for Primes {
    type Item = u64;

    fn next(&mut self) -> Option<u64> {
        if let Some(&p) = SMALL_PRIMES.get(self.small) {
            self.small += 1;
            return Some(p);
        }
        loop {
            if self.word != 0 {
                let bit = self.word.trailing_zeros() as usize;
                self.word &= self.word - 1;
                return Some(self.word_base + WORD_OFFSETS[bit]);
            }
            self.index += 1;
            if let Some(sieve) = self.sieve.as_ref().filter(|_| self.index < self.words) {
                self.word = word_at(&sieve.bytes, self.index);
                self.word_base += 240;
            } else if !self.refill() {
                return None;
            }
        }
    }
}

/// Sieves the integers from 37 to `limit`, segment by segment, and hands each segment to
/// `each` with the integer of its first byte; the bits past `limit` are cleared.
fn sieve_up_to(
    limit: u64,
    mut each: impl FnMut(&[u8], u64) -> Result<(), KernelError>,
) -> Result<(), KernelError> {
    if limit < 37 {
        return Ok(());
    }
    let last = limit / 30;
    let words = usize::try_from((last + 1).div_ceil(8))
        .map_or(DEFAULT_WORDS, |words| words.min(DEFAULT_WORDS));
    let mut sieve = WheelSieve::new(8 * words);
    let root = limit.isqrt();
    loop {
        let start = sieve.next_start;
        let rest = (last - start + 1).div_ceil(8) * 8;
        let len = usize::try_from(rest).map_or(8 * words, |rest| rest.min(8 * words));
        sieve.sieve_next(len, root);
        let bytes = &mut sieve.bytes[..len];
        let done = start + len as u64 > last;
        if done {
            let end = (last - start) as usize;
            bytes[end] &= KEEP_UP_TO[(limit % 30) as usize];
            bytes[end + 1..].fill(0);
        }
        each(bytes, 30 * start)?;
        if done {
            return Ok(());
        }
    }
}

/// Appends the primes of the segment `bytes`, whose first byte is the integer `base`.
fn extract(bytes: &[u8], base: u64, out: &mut Vec<u64>) -> Result<(), KernelError> {
    for (i, chunk) in bytes.chunks_exact(8).enumerate() {
        let mut word = <[u8; 8]>::try_from(chunk).map_or(0, u64::from_le_bytes);
        if word == 0 {
            continue;
        }
        if out.capacity() - out.len() < 64 {
            out.try_reserve(64 + out.len() / 8)
                .map_err(|_| KernelError::Alloc)?;
        }
        let word_base = base + 240 * i as u64;
        while word != 0 {
            out.push(word_base + WORD_OFFSETS[word.trailing_zeros() as usize]);
            word &= word - 1;
        }
    }
    Ok(())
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
    out.extend(SMALL_PRIMES.iter().copied().take_while(|&p| p <= limit));
    sieve_up_to(limit, |bytes, base| extract(bytes, base, &mut out))?;
    Ok(out)
}

/// All primes `p <= limit`, in increasing order, into `out` as the bytes of `u64` in the
/// native byte order, 8 per prime; returns the number of primes. `out` needs no more than
/// `8 * prime_count_bound(limit)` bytes; the bytes past the last prime are left alone.
///
/// Fails with [`KernelError::InvalidArgument`] when `out` cannot take every prime.
pub fn primes_up_to_ne_bytes(limit: u64, out: &mut [u8]) -> Result<usize, KernelError> {
    let mut sink = ByteSink { out, at: 0 };
    if limit < 2 {
        return Ok(0);
    }
    for &p in SMALL_PRIMES.iter().take_while(|&&p| p <= limit) {
        sink.put(p)?;
    }
    sieve_up_to(limit, |bytes, base| {
        for (i, chunk) in bytes.chunks_exact(8).enumerate() {
            let mut word = <[u8; 8]>::try_from(chunk).map_or(0, u64::from_le_bytes);
            let word_base = base + 240 * i as u64;
            while word != 0 {
                sink.put(word_base + WORD_OFFSETS[word.trailing_zeros() as usize])?;
                word &= word - 1;
            }
        }
        Ok(())
    })?;
    Ok(sink.at / 8)
}

/// The output of [`primes_up_to_ne_bytes`], and where its next prime goes.
struct ByteSink<'a> {
    out: &'a mut [u8],
    at: usize,
}

impl ByteSink<'_> {
    /// Writes `p` after the primes so far.
    fn put(&mut self, p: u64) -> Result<(), KernelError> {
        let slot = self
            .out
            .get_mut(self.at..self.at + 8)
            .ok_or(KernelError::InvalidArgument(
                "the output cannot take every prime",
            ))?;
        slot.copy_from_slice(&p.to_ne_bytes());
        self.at += 8;
        Ok(())
    }
}

/// An upper bound on the number of primes up to `x >= 2`, to size a buffer.
///
/// Rosser–Schoenfeld (1962): pi(x) < 1.25506 x / ln x for every x > 1. The bound is
/// evaluated in `f64`, whose few roundings move it by less than one for any bound below
/// `2^50`, which the added 64 covers. [`primes_up_to`] only reserves this much, so there a
/// short bound would cost one reallocation; [`primes_up_to_ne_bytes`] would report it
/// with an error. Neither can ever give a wrong or missing prime.
pub fn prime_count_bound(x: u64) -> usize {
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

    /// The primes up to `limit` from the odd-only sieve, which does not use the wheel.
    fn plain_primes_up_to(limit: u64) -> Vec<u64> {
        let mut primes = if limit >= 2 { vec![2] } else { Vec::new() };
        primes.extend(odd_primes_up_to(limit));
        primes
    }

    /// The number of primes up to `limit`, counted on the segments of `primes_up_to`.
    fn count_up_to(limit: u64) -> u64 {
        let mut count = SMALL_PRIMES.iter().filter(|&&p| p <= limit).count() as u64;
        sieve_up_to(limit, |bytes, _| {
            count += bytes.iter().map(|b| u64::from(b.count_ones())).sum::<u64>();
            Ok(())
        })
        .unwrap();
        count
    }

    #[test]
    fn tables_follow_the_wheel() {
        for (c, &r) in RESIDUES.iter().enumerate() {
            for (w, &s) in TURN.iter().enumerate() {
                assert_eq!(CARRIES[c][w], r * s / 30);
            }
            for (w, &s) in RESIDUES.iter().enumerate() {
                let bit = MASKS[c][w].trailing_ones() as usize;
                assert_eq!(MASKS[c][w], !(1u8 << bit));
                assert_eq!(RESIDUES[bit], r * s % 30, "class {c}, position {w}");
            }
        }
        for (i, &offset) in WORD_OFFSETS.iter().enumerate() {
            assert_eq!(offset, 30 * (i as u64 / 8) + RESIDUES[i % 8]);
        }
        for r in 0..30u64 {
            let w = NEXT_ON_WHEEL[r as usize];
            assert!(RESIDUES[w] >= r && (w == 0 || RESIDUES[w - 1] < r));
            let kept = KEEP_UP_TO[r as usize];
            for (j, &residue) in RESIDUES.iter().enumerate() {
                assert_eq!((kept >> j) & 1 == 1, residue <= r);
            }
        }
    }

    #[test]
    fn presieve_periods_hold_the_integers_prime_to_7_through_31() {
        let periods: [(&[u8], &[u64]); 3] = [
            (&PRESIEVE_7_11_13, &[7, 11, 13]),
            (&PRESIEVE_17_19_23, &[17, 19, 23]),
            (&PRESIEVE_29_31, &[29, 31]),
        ];
        for (period, primes) in periods {
            assert_eq!(period.len() as u64, primes.iter().product::<u64>());
            for (b, &byte) in period.iter().enumerate() {
                for (j, &r) in RESIDUES.iter().enumerate() {
                    let n = 30 * b as u64 + r;
                    let prime_to_all = primes.iter().all(|&p| n % p != 0);
                    assert_eq!((byte >> j) & 1 == 1, prime_to_all, "{n}");
                }
            }
        }
    }

    #[test]
    fn odd_primes_up_to_matches_trial_division() {
        for limit in 0..=2_000u64 {
            let naive: Vec<u64> = (3..=limit).filter(|&n| is_prime_naive(n)).collect();
            assert_eq!(odd_primes_up_to(limit), naive, "limit {limit}");
        }
    }

    #[test]
    fn generator_matches_trial_division_for_every_segment_size() {
        let naive: Vec<u64> = (0..30_000).filter(|&n| is_prime_naive(n)).collect();
        for segment in [
            1,
            2,
            3,
            7,
            64,
            119,
            120,
            121,
            240,
            1_000,
            4_096,
            DEFAULT_SEGMENT,
        ] {
            let got: Vec<u64> = Primes::with_segment(segment).take(naive.len()).collect();
            assert_eq!(got, naive, "segment {segment}");
        }
    }

    #[test]
    fn generator_matches_the_plain_sieve_across_segments() {
        let plain = plain_primes_up_to(2_100_000);
        for segment in [1, 5_000, 65_536, DEFAULT_SEGMENT] {
            let got: Vec<u64> = Primes::with_segment(segment).take(plain.len()).collect();
            assert!(got == plain, "segment {segment}");
        }
    }

    #[test]
    fn growing_segments_match_the_plain_sieve() {
        // #430: the first segment, every doubling and the cap change only the speed.
        let plain = plain_primes_up_to(2_100_000);
        for (first, segment) in [
            (1, 1),
            (1, 7),
            (64, 1_000),
            (256, DEFAULT_SEGMENT),
            (FIRST_SEGMENT, DEFAULT_SEGMENT),
            (FIRST_SEGMENT, 5_000),
            (65_536, DEFAULT_SEGMENT),
            (DEFAULT_SEGMENT, 1_000),
        ] {
            let got: Vec<u64> = Primes::with_segments(first, segment)
                .take(plain.len())
                .collect();
            assert!(got == plain, "first {first}, segment {segment}");
        }
    }

    #[test]
    fn segments_double_from_the_first_up_to_the_cap() {
        let mut primes = Primes::new();
        let mut lens = Vec::new();
        for _ in 0..11 {
            lens.push(primes.len);
            assert!(primes.refill());
        }
        let full = 8 * DEFAULT_WORDS;
        assert_eq!(
            lens,
            [
                72, 144, 288, 576, 1_152, 2_304, 4_608, 9_216, 18_432, full, full
            ]
        );
        let fixed = Primes::with_segment(5_000);
        assert_eq!((fixed.len, fixed.max_len), (336, 336));
        assert_eq!(Primes::with_segments(DEFAULT_SEGMENT, 1).len, 8);
    }

    #[test]
    fn primes_up_to_matches_trial_division_for_small_limits() {
        for limit in 0..=3_000u64 {
            let naive: Vec<u64> = (0..=limit).filter(|&n| is_prime_naive(n)).collect();
            assert_eq!(primes_up_to(limit).unwrap(), naive, "limit {limit}");
        }
    }

    #[test]
    fn primes_as_bytes_match_primes_up_to() {
        let span = 240 * DEFAULT_WORDS as u64;
        let mut limits: Vec<u64> = (0..=40).collect();
        limits.extend([1 << 16, 999_983, span - 1, span, span + 1, 2 * span + 7]);
        for limit in limits {
            let want = primes_up_to(limit).unwrap();
            let mut out = vec![0xA5u8; 8 * prime_count_bound(limit.max(2)) + 3];
            let count = primes_up_to_ne_bytes(limit, &mut out).unwrap();
            assert_eq!(count, want.len(), "{limit}");
            let got: Vec<u64> = out[..8 * count]
                .chunks_exact(8)
                .map(|b| u64::from_ne_bytes(b.try_into().unwrap()))
                .collect();
            assert!(got == want, "{limit}");
            assert!(out[8 * count..].iter().all(|&b| b == 0xA5), "{limit}");
        }
        let mut short = vec![0u8; 8 * 25 - 1];
        assert!(matches!(
            primes_up_to_ne_bytes(100, &mut short),
            Err(KernelError::InvalidArgument(_))
        ));
        let mut exact = vec![0u8; 8 * 25];
        assert_eq!(primes_up_to_ne_bytes(100, &mut exact), Ok(25));
    }

    #[test]
    fn primes_up_to_matches_the_plain_sieve_at_powers_and_segment_ends() {
        let span = 240 * DEFAULT_WORDS as u64;
        let plain = plain_primes_up_to((2 * span + 64).max(1 << 21));
        let mut limits: Vec<u64> = (0..=21).map(|k| 1u64 << k).collect();
        limits.extend((0..=6).map(|k| 10u64.pow(k)));
        for end in [span, 2 * span] {
            for d in [1, 7, 29, 30, 31, 61] {
                limits.extend([end - d, end, end + d]);
            }
        }
        for limit in limits {
            let count = plain.partition_point(|&p| p <= limit);
            assert!(primes_up_to(limit).unwrap() == plain[..count], "{limit}");
        }
    }

    #[test]
    fn prime_counts_match_known_values() {
        // pi(10^k) for k = 1..8 (OEIS A006880).
        let known = [
            (10u64, 4u64),
            (100, 25),
            (1_000, 168),
            (10_000, 1_229),
            (100_000, 9_592),
            (1_000_000, 78_498),
            (10_000_000, 664_579),
            (100_000_000, 5_761_455),
        ];
        for (limit, count) in known {
            assert_eq!(count_up_to(limit), count, "pi({limit})");
        }
        assert_eq!(primes_up_to(10_000_000).unwrap().len(), 664_579);
    }

    #[test]
    fn squares_of_primes_are_never_listed() {
        for p in [2u64, 3, 5, 7, 11, 31, 37, 101, 997, 7_919, 65_521] {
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
