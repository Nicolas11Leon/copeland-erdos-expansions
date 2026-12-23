//! Streaming twins of `ceexp.generators`: primes, k-almost primes, multiplicative
//! records, linear recurrences and the decimal levels of `Z[1/b]`.
//!
//! Each stream returns exactly the sequence of its Python generator, a batch at a time.
//! A stream that cannot go on (a prime beyond `u64::MAX`, a score beyond `u64`, a term
//! above [`MAX_BITS`](crate::bigint::MAX_BITS)) fails instead of ending, and the Python
//! wrapper then continues with its own generator.

use std::cmp::Reverse;
use std::collections::{BinaryHeap, VecDeque};

use crate::KernelError;
use crate::bigint::Int;
use crate::sieve::{self, Primes};

const BAD_ARGUMENT: KernelError = KernelError::InvalidArgument("invalid generator argument");

/// The refusal of a [`Fused`] stream that failed earlier.
pub const FAILED_STREAM: KernelError =
    KernelError::InvalidArgument("the stream failed earlier and cannot go on");

/// Most integers that one segment of [`AlmostPrimeStream`] covers. A segment spans
/// about `2 * isqrt(low)` integers, so that every base prime, up to `isqrt(high)`,
/// divides at least two integers of each segment; past `low` near 2^42 the cap bounds a
/// segment to 4 MiB of counts and 32 MiB of products.
const ALMOST_SEGMENT_MAX: u64 = 1 << 22;
/// Fewest integers that one segment of [`AlmostPrimeStream`] covers: 64 KiB of counts
/// and 512 KiB of products, so that the cost of starting a segment is shared by at
/// least 2^16 integers.
const ALMOST_SEGMENT_MIN: u64 = 1 << 16;
/// Odd candidates per segment of the prime source of [`RecordStream`]: a record stream
/// uses few primes (the 200th highly composite number is a product of 21 of them), so
/// short segments keep its first call cheap.
const RECORD_SEGMENT: usize = 1 << 12;

fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

/// `len` copies of `value`, or [`KernelError::Alloc`].
fn filled<T: Clone>(len: usize, value: T) -> Result<Vec<T>, KernelError> {
    let mut v = Vec::new();
    v.try_reserve_exact(len).map_err(|_| KernelError::Alloc)?;
    v.resize(len, value);
    Ok(v)
}

fn reserve<T>(out: &mut Vec<T>, count: usize) -> Result<(), KernelError> {
    out.try_reserve(count.min(1 << 20))
        .map_err(|_| KernelError::Alloc)
}

/// A stream that ends for good at its first failure.
///
/// A call that fails may have advanced the stream past terms it never returned, so
/// every later call fails with [`FAILED_STREAM`] instead of resuming.
#[derive(Debug, Clone)]
pub struct Fused<S>(Option<S>);

impl<S> Fused<S> {
    pub fn new(stream: S) -> Self {
        Fused(Some(stream))
    }

    /// `step` on the stream, which is dropped if `step` fails.
    pub fn step<T>(
        &mut self,
        step: impl FnOnce(&mut S) -> Result<T, KernelError>,
    ) -> Result<T, KernelError> {
        let stream = self.0.as_mut().ok_or(FAILED_STREAM)?;
        let result = step(stream);
        if result.is_err() {
            self.0 = None;
        }
        result
    }
}

// ---------------------------------------------------------------------------
// Primes
// ---------------------------------------------------------------------------

/// The primes `p <= limit` (every prime when `limit` is `None`) in increasing order, as
/// `iter_primes`. With `coprime_to = Some(b)` only the primes that do not divide `b`, as
/// `iter_z_inv_b_primes`.
//
// The primes coprime to b are the irreducibles of Z[1/b] (primos nicolianos, for b = 10).
#[derive(Debug, Clone)]
pub struct PrimeStream {
    primes: Primes,
    limit: Option<u64>,
    coprime_to: Option<u64>,
    done: bool,
}

impl PrimeStream {
    /// A stream from 2. `coprime_to` must be at least 1.
    pub fn new(limit: Option<u64>, coprime_to: Option<u64>) -> Result<Self, KernelError> {
        if coprime_to == Some(0) {
            return Err(BAD_ARGUMENT);
        }
        // The segments of a stream grow from `FIRST_SEGMENT` odd candidates (#430): those
        // of a bounded stream up to about the length of its range, as in `primes_up_to`.
        let primes = match limit {
            Some(limit) => {
                let odd = usize::try_from(limit.saturating_sub(1) / 2).unwrap_or(usize::MAX);
                Primes::with_segments(sieve::FIRST_SEGMENT, odd.clamp(1, sieve::DEFAULT_SEGMENT))
            }
            None => Primes::new(),
        };
        Ok(PrimeStream {
            primes,
            limit,
            coprime_to,
            done: false,
        })
    }

    /// Up to `count` further primes, fewer only once the stream has ended. Fails
    /// with [`KernelError::TooLarge`] when the primes would pass `u64::MAX` first.
    pub fn next_batch(&mut self, count: usize) -> Result<Vec<u64>, KernelError> {
        let mut out = Vec::new();
        reserve(&mut out, count)?;
        while out.len() < count && !self.done {
            let p = self.primes.next().ok_or(KernelError::TooLarge)?;
            if self.limit.is_some_and(|limit| p > limit) {
                self.done = true;
            } else if self.coprime_to.is_none_or(|b| b % p != 0) {
                out.push(p);
            }
        }
        Ok(out)
    }
}

// ---------------------------------------------------------------------------
// k-almost primes
// ---------------------------------------------------------------------------

/// The integers `n <= limit` with exactly `k >= 2` prime factors counted with
/// multiplicity, from `2^k` on, as `iter_k_almost_primes` (and `iter_semiprimes` for
/// `k = 2`). With `coprime_to = Some(b)` only those coprime to `b`, as
/// `iter_z_inv_b_semiprimes`.
///
/// Each segment `[low, high]` adds, for every prime power `q = p^e <= high` with
/// `p <= isqrt(high)`, one to the count of each multiple of `q` and a factor `p` to its
/// product; a cofactor `n / product > 1` is then one prime above `isqrt(high)`.
#[derive(Debug, Clone)]
pub struct AlmostPrimeStream {
    k: u32,
    limit: Option<u64>,
    coprime_to: Option<u64>,
    /// First integer of the next segment.
    low: u64,
    finished: bool,
    /// The integers ran out at `u64::MAX` below `limit`: the Python generator goes on.
    overflowed: bool,
    /// The primes up to `base_limit`.
    base: Vec<u64>,
    base_limit: u64,
    ready: Vec<u64>,
    pos: usize,
}

impl AlmostPrimeStream {
    /// A stream from `2^k`; `k` runs from 2 to 63, and `coprime_to` must be at least 1.
    pub fn new(k: u32, limit: Option<u64>, coprime_to: Option<u64>) -> Result<Self, KernelError> {
        if !(2..64).contains(&k) || coprime_to == Some(0) {
            return Err(BAD_ARGUMENT);
        }
        let low = 1u64 << k;
        Ok(AlmostPrimeStream {
            k,
            limit,
            coprime_to,
            low,
            finished: limit.is_some_and(|limit| limit < low),
            overflowed: false,
            base: Vec::new(),
            base_limit: 1,
            ready: Vec::new(),
            pos: 0,
        })
    }

    /// Up to `count` further terms, fewer only once the stream has ended.
    pub fn next_batch(&mut self, count: usize) -> Result<Vec<u64>, KernelError> {
        let mut out = Vec::new();
        reserve(&mut out, count)?;
        while out.len() < count {
            if self.pos < self.ready.len() {
                let take = (count - out.len()).min(self.ready.len() - self.pos);
                out.extend_from_slice(&self.ready[self.pos..self.pos + take]);
                self.pos += take;
            } else if self.overflowed {
                return Err(KernelError::TooLarge);
            } else if self.finished {
                break;
            } else {
                self.sieve_segment()?;
            }
        }
        Ok(out)
    }

    fn sieve_segment(&mut self) -> Result<(), KernelError> {
        let low = self.low;
        let root_estimate = low.isqrt().saturating_add(1);
        let span = root_estimate
            .saturating_mul(2)
            .clamp(ALMOST_SEGMENT_MIN, ALMOST_SEGMENT_MAX);
        let mut high = low.saturating_add(span - 1);
        if let Some(limit) = self.limit {
            high = high.min(limit);
        }
        let root = high.isqrt();
        if root > self.base_limit {
            let new_limit = root.max(self.base_limit.saturating_mul(2)).max(256);
            self.base = sieve::primes_up_to(new_limit)?;
            self.base_limit = new_limit;
        }
        let len = usize::try_from(high - low + 1).map_err(|_| KernelError::TooLarge)?;
        let mut omega = filled(len, 0u8)?;
        let mut product = filled(len, 1u64)?;
        for &p in &self.base {
            if p > root {
                break;
            }
            let mut q = p;
            loop {
                // The multiples of q in [low, high] (none if the first passes u64::MAX).
                if let Some(mut m) = low.div_ceil(q).checked_mul(q) {
                    while m <= high {
                        let index = (m - low) as usize;
                        omega[index] = omega[index].saturating_add(1);
                        // The product divides m, so it never overflows.
                        product[index] *= p;
                        match m.checked_add(q) {
                            Some(next) => m = next,
                            None => break,
                        }
                    }
                }
                match q.checked_mul(p) {
                    Some(next) if next <= high => q = next,
                    _ => break,
                }
            }
        }
        self.ready.clear();
        self.pos = 0;
        for (index, (&count, &prod)) in omega.iter().zip(product.iter()).enumerate() {
            let n = low + index as u64;
            let total = u32::from(count) + u32::from(prod < n);
            if total == self.k && self.coprime_to.is_none_or(|b| gcd_u64(n, b) == 1) {
                self.ready.push(n);
            }
        }
        if self.limit.is_some_and(|limit| high >= limit) {
            self.finished = true;
        } else {
            match high.checked_add(1) {
                Some(next) => self.low = next,
                None => {
                    self.finished = true;
                    self.overflowed = true;
                }
            }
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// Multiplicative records
// ---------------------------------------------------------------------------

/// A symmetric score of the exponents of `n`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Score {
    /// `tau(n) = prod (e_i + 1)`, as `divisor_count_from_exponents`.
    Divisors,
    /// `tau_r(n) = #{d | n : Omega(d) = r}`, as `tau_r_from_exponents`.
    TauR(u32),
}

impl Score {
    /// The score of `exponents`, refused beyond `u64`.
    pub fn of(self, exponents: &[u32]) -> Result<u64, KernelError> {
        match self {
            Score::Divisors => exponents.iter().try_fold(1u64, |acc, &e| {
                acc.checked_mul(u64::from(e) + 1)
                    .ok_or(KernelError::TooLarge)
            }),
            Score::TauR(0) => Ok(1),
            Score::TauR(1) => Ok(exponents.len() as u64),
            Score::TauR(2) => {
                let w = exponents.len() as u64;
                let squares = exponents.iter().filter(|&&e| e >= 2).count() as u64;
                w.checked_mul(w.saturating_sub(1))
                    .map(|pairs| pairs / 2)
                    .and_then(|pairs| pairs.checked_add(squares))
                    .ok_or(KernelError::TooLarge)
            }
            Score::TauR(r) => {
                // [x^r] prod_i (1 + x + ... + x^e_i), by prefix sums. The product has
                // degree Omega(n) = sum e_i, so a larger r gives 0 and no table of size r.
                let degree: u64 = exponents.iter().map(|&e| u64::from(e)).sum();
                if u64::from(r) > degree {
                    return Ok(0);
                }
                let len = (r as usize).checked_add(1).ok_or(KernelError::TooLarge)?;
                let r = len - 1;
                let mut dp = filled(len, 0u64)?;
                dp[0] = 1;
                let mut next = filled(len, 0u64)?;
                for &e in exponents {
                    let cap = (e as usize).min(r);
                    let mut window = 0u64;
                    for j in 0..=r {
                        window = window.checked_add(dp[j]).ok_or(KernelError::TooLarge)?;
                        if j > cap {
                            window -= dp[j - cap - 1];
                        }
                        next[j] = window;
                    }
                    std::mem::swap(&mut dp, &mut next);
                }
                Ok(dp[r])
            }
        }
    }

    /// The score of a vector whose last exponent is `last`, from `prefix`, the score of the
    /// vector without its last prime as [`RecordStream`] keeps it (#429): `[prod (e_i + 1)]`
    /// for `Divisors`, and for `TauR(r)` the coefficients of `prod (1 + x + ... + x^e_i)` up
    /// to `x^r`, and no further than the degree of the product. The score is that product
    /// times `last + 1`, or the sum of the coefficients of `x^(r - last)` to `x^r`: the value
    /// of [`Score::of`] on the whole vector.
    fn of_prefix(self, prefix: &[u64], last: u32) -> Result<u64, KernelError> {
        match self {
            Score::Divisors => prefix[0]
                .checked_mul(u64::from(last) + 1)
                .ok_or(KernelError::TooLarge),
            Score::TauR(r) => {
                let len = prefix.len() as u64;
                let r = u64::from(r);
                let start = (r - r.min(u64::from(last))).min(len) as usize;
                let end = (r + 1).min(len) as usize;
                prefix[start..end].iter().try_fold(0u64, |sum, &c| {
                    sum.checked_add(c).ok_or(KernelError::TooLarge)
                })
            }
        }
    }

    /// The prefix of the child with one more prime: `prefix` times the factor of `last`,
    /// `last + 1` for `Divisors` and `1 + x + ... + x^last` up to `x^r` for `TauR(r)`.
    fn times_last(self, prefix: &[u64], last: u32) -> Result<Vec<u64>, KernelError> {
        let mut out = Vec::new();
        match self {
            Score::Divisors => {
                out.try_reserve_exact(1).map_err(|_| KernelError::Alloc)?;
                out.push(self.of_prefix(prefix, last)?);
            }
            Score::TauR(r) => {
                // The product has degree len - 1 + last; it is kept up to x^r.
                let degree = (prefix.len() as u64 - 1).saturating_add(u64::from(last));
                let top = degree.min(u64::from(r)) as usize;
                let len = top.checked_add(1).ok_or(KernelError::TooLarge)?;
                out.try_reserve_exact(len).map_err(|_| KernelError::Alloc)?;
                let width = (last as usize).saturating_add(1);
                let mut window = 0u64;
                for j in 0..len {
                    if let Some(&c) = prefix.get(j) {
                        window = window.checked_add(c).ok_or(KernelError::TooLarge)?;
                    }
                    if let Some(&c) = j.checked_sub(width).and_then(|i| prefix.get(i)) {
                        window -= c;
                    }
                    out.push(window);
                }
            }
        }
        Ok(out)
    }
}

/// A strict record of a score, as `MultiplicativeRecord`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Record {
    pub value: Int,
    pub score: u64,
    pub exponents: Vec<u32>,
    pub primes: Vec<u64>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Phase {
    /// Before the record 1 (or the initial score).
    Start,
    /// Before the heap holds the first allowed prime; as in Python, after the record 1.
    Seed,
    Running,
    Done,
}

/// An entry of the heap of a [`RecordStream`]: the value, the exponents, and the score of the
/// vector without its last prime that [`Score::of_prefix`] takes (#429).
type HeapEntry = (Int, Vec<u32>, Vec<u64>);

/// The strict records of a [`Score`] in increasing order of `n`, as
/// `iter_multiplicative_records` with `divisor_count_from_exponents` (`iter_hcns`,
/// `iter_coprime_hcns`) or with `tau_r_from_exponents` (`iter_tau_r_records`).
///
/// A binary min-heap walks the non-increasing exponent vectors `e_0 >= e_1 >= ... >= 1`
/// on the smallest allowed primes, in increasing order of `n`, with the canonical tree of
/// the Python generator: the parent of a vector is itself with its last exponent lowered
/// by one (and dropped at 0), so its children are the vector with one more prime of
/// exponent 1 and the vector with its last exponent raised by one, and no vector is pushed
/// twice. Each entry of the heap carries the score of its vector without its last prime, so
/// that the score of a vector comes from that of its parent in O(r), as in
/// `_tau_tree_records`, instead of O(k r) on k primes.
//
// The records of tau coprime to b are the coprime-to-b highly composite numbers
// (antiprimos decimales, for b = 10), and the records of tau_2 the highly
// semiprime-divisible numbers (antisemiprimos).
#[derive(Debug, Clone)]
pub struct RecordStream {
    score: Score,
    limit: Option<Int>,
    max_exp: Option<u32>,
    coprime_to: Option<u64>,
    include_one: bool,
    source: Primes,
    allowed: Vec<u64>,
    heap: BinaryHeap<Reverse<HeapEntry>>,
    /// `None` stands for Python's initial `best_score = -1`.
    best: Option<u64>,
    phase: Phase,
}

impl RecordStream {
    /// `max_exp` and `coprime_to` must be at least 1.
    pub fn new(
        score: Score,
        limit: Option<Int>,
        max_exp: Option<u32>,
        coprime_to: Option<u64>,
        include_one: bool,
    ) -> Result<Self, KernelError> {
        if max_exp == Some(0) || coprime_to == Some(0) {
            return Err(BAD_ARGUMENT);
        }
        Ok(RecordStream {
            score,
            limit,
            max_exp,
            coprime_to,
            include_one,
            source: Primes::with_segment(RECORD_SEGMENT),
            allowed: Vec::new(),
            heap: BinaryHeap::new(),
            best: None,
            phase: Phase::Start,
        })
    }

    fn within_limit(&self, n: &Int) -> bool {
        self.limit.as_ref().is_none_or(|limit| n <= limit)
    }

    /// The allowed prime of index `idx`: the primes, or those coprime to `coprime_to`.
    fn prime_at(&mut self, idx: usize) -> Result<u64, KernelError> {
        while self.allowed.len() <= idx {
            let p = self.source.next().ok_or(KernelError::TooLarge)?;
            if self.coprime_to.is_none_or(|b| gcd_u64(p, b) == 1) {
                self.allowed.push(p);
            }
        }
        Ok(self.allowed[idx])
    }

    fn push(
        &mut self,
        value: Int,
        exponents: Vec<u32>,
        prefix: Vec<u64>,
    ) -> Result<(), KernelError> {
        self.heap.try_reserve(1).map_err(|_| KernelError::Alloc)?;
        self.heap.push(Reverse((value, exponents, prefix)));
        Ok(())
    }

    fn start_heap(&mut self) -> Result<(), KernelError> {
        let p0 = Int::from(self.prime_at(0)?);
        if !self.within_limit(&p0) {
            self.phase = Phase::Done;
            return Ok(());
        }
        // The empty product: tau and the polynomial 1.
        self.heap.push(Reverse((p0, vec![1], vec![1])));
        self.phase = Phase::Running;
        Ok(())
    }

    /// The next record, or `None` once the stream has ended.
    pub fn next_record(&mut self) -> Result<Option<Record>, KernelError> {
        loop {
            match self.phase {
                Phase::Done => return Ok(None),
                Phase::Start => {
                    let s0 = self.score.of(&[])?;
                    self.phase = Phase::Seed;
                    if self.include_one {
                        if self.within_limit(&Int::ONE) {
                            self.best = Some(s0);
                            return Ok(Some(Record {
                                value: Int::ONE,
                                score: s0,
                                exponents: Vec::new(),
                                primes: Vec::new(),
                            }));
                        }
                    } else {
                        self.best = Some(s0);
                    }
                }
                Phase::Seed => self.start_heap()?,
                Phase::Running => {
                    let Some(Reverse((n, exponents, prefix))) = self.heap.pop() else {
                        self.phase = Phase::Done;
                        return Ok(None);
                    };
                    if !self.within_limit(&n) {
                        self.phase = Phase::Done;
                        return Ok(None);
                    }
                    let k = exponents.len();
                    let last = exponents[k - 1];
                    let score = self.score.of_prefix(&prefix, last)?;
                    let record = if self.best.is_none_or(|best| score > best) {
                        self.best = Some(score);
                        Some(Record {
                            value: n.clone(),
                            score,
                            exponents: exponents.clone(),
                            primes: self.allowed[..k].to_vec(),
                        })
                    } else {
                        None
                    };
                    // Child 1: the next allowed prime with exponent 1, whose prefix ends with
                    // the factor of the last exponent.
                    let p_next = Int::from(self.prime_at(k)?);
                    let candidate = n.checked_mul(&p_next)?;
                    if self.within_limit(&candidate) {
                        let mut appended = Vec::new();
                        appended
                            .try_reserve_exact(k + 1)
                            .map_err(|_| KernelError::Alloc)?;
                        appended.extend_from_slice(&exponents);
                        appended.push(1);
                        let extended = self.score.times_last(&prefix, last)?;
                        self.push(candidate, appended, extended)?;
                    }
                    // Child 2: the last exponent raised by one, where the order (and
                    // max_exp) allows it, with the same prefix (#429).
                    if self.max_exp.is_none_or(|max| last < max)
                        && (k == 1 || last < exponents[k - 2])
                    {
                        let candidate = n.checked_mul(&Int::from(self.allowed[k - 1]))?;
                        if self.within_limit(&candidate) {
                            let mut raised = exponents;
                            raised[k - 1] = last.checked_add(1).ok_or(KernelError::TooLarge)?;
                            self.push(candidate, raised, prefix)?;
                        }
                    }
                    if record.is_some() {
                        return Ok(record);
                    }
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Linear recurrences
// ---------------------------------------------------------------------------

/// The terms after `init` of `a_n = sum_{i=1}^k coeffs[i-1] a_{n-i}`, as
/// `iter_linear_recurrence` (and `iter_kbonacci`, whose coefficients are all 1, through
/// the same running sum).
#[derive(Debug, Clone)]
pub struct RecurrenceStream {
    /// The coefficients reversed: `reversed[0]` multiplies the oldest term.
    reversed: Vec<Int>,
    window: VecDeque<Int>,
    /// The sum of the window, when every coefficient is 1.
    running: Option<Int>,
}

impl RecurrenceStream {
    /// `coeffs` and `init` must be non-empty and of the same length.
    pub fn new(coeffs: Vec<Int>, init: Vec<Int>) -> Result<Self, KernelError> {
        if coeffs.is_empty() || coeffs.len() != init.len() {
            return Err(BAD_ARGUMENT);
        }
        let running = if coeffs.iter().all(|c| *c == Int::ONE) {
            Some(init.iter().fold(Int::ZERO, |acc, v| acc + v.clone()))
        } else {
            None
        };
        let mut reversed = coeffs;
        reversed.reverse();
        Ok(RecurrenceStream {
            reversed,
            window: init.into(),
            running,
        })
    }

    /// The next `count` terms.
    pub fn next_batch(&mut self, count: usize) -> Result<Vec<Int>, KernelError> {
        let mut out = Vec::new();
        reserve(&mut out, count)?;
        for _ in 0..count {
            let next = match &mut self.running {
                Some(running) => {
                    let next = running.clone();
                    let oldest = self.window.pop_front().ok_or(BAD_ARGUMENT)?;
                    *running = running.clone() + next.clone() - oldest;
                    next
                }
                None => {
                    let mut acc = Int::ZERO;
                    for (c, v) in self.reversed.iter().zip(self.window.iter()) {
                        acc = acc + c.checked_mul(v)?;
                    }
                    self.window.pop_front();
                    acc
                }
            };
            if next.bit_length() > crate::bigint::MAX_BITS {
                return Err(KernelError::TooLarge);
            }
            self.window.push_back(next.clone());
            out.push(next);
        }
        Ok(out)
    }
}

// ---------------------------------------------------------------------------
// Decimal levels
// ---------------------------------------------------------------------------

fn level_bound(k: u32, base: u64) -> Result<(u64, usize), KernelError> {
    if base < 2 {
        return Err(BAD_ARGUMENT);
    }
    let bound = base.checked_pow(k).ok_or(KernelError::TooLarge)?;
    let len = usize::try_from(bound).map_err(|_| KernelError::TooLarge)?;
    Ok((bound, len))
}

fn unmarked(marked: &[bool]) -> Result<Vec<u64>, KernelError> {
    let mut out = Vec::new();
    for (m, &is_marked) in marked.iter().enumerate().skip(1) {
        if !is_marked {
            out.try_reserve(1).map_err(|_| KernelError::Alloc)?;
            out.push(m as u64);
        }
    }
    Ok(out)
}

/// The numerators `m` in `[1, b^k - 1]` irreducible in `D_k x D_k`, as
/// `decimal_level_irreducibles`: no `1 <= a, c < b^k` with `m b^k = a c`.
//
// Bounded-precision base-b irreducibles D_k^(b) & rq survival dichotomy
// (Nicolian primes & Nicolian survival dichotomy / Primos Nicolianos y Dicotomia Nicoliana de Supervivencia).
pub fn decimal_level_irreducibles(k: u32, base: u64) -> Result<Vec<u64>, KernelError> {
    if k < 1 {
        return Err(BAD_ARGUMENT);
    }
    let (bound, len) = level_bound(k, base)?;
    let mut reducible = filled(len, false)?;
    for a in 1..bound {
        // c runs over the multiples of bound / gcd(a, bound) below bound, so that
        // a c / bound is an integer.
        let step = bound / gcd_u64(a, bound);
        let mut c = step;
        while c < bound {
            let m = (u128::from(a) * u128::from(c) / u128::from(bound)) as u64;
            if (1..bound).contains(&m) {
                reducible[m as usize] = true;
            }
            c += step;
        }
    }
    unmarked(&reducible)
}

/// The numerators `m` in `[1, b^k - 1]` that no product `a c` with `1 <= a < b^i`,
/// `1 <= c < b^(k-i)`, `1 <= i <= k/2` reaches, as `decimal_cross_level_uncovered`.
pub fn decimal_cross_level_uncovered(k: u32, base: u64) -> Result<Vec<u64>, KernelError> {
    if k < 2 {
        return Err(BAD_ARGUMENT);
    }
    let (bound, len) = level_bound(k, base)?;
    let mut covered = filled(len, false)?;
    for i in 1..=k / 2 {
        let left = base.pow(i);
        let right = base.pow(k - i);
        for a in 1..left {
            // c increases, so the products past bound mark nothing more.
            for c in 1..right {
                match a.checked_mul(c) {
                    Some(product) if product < bound => covered[product as usize] = true,
                    _ => break,
                }
            }
        }
    }
    unmarked(&covered)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn is_prime(n: u64) -> bool {
        n >= 2 && (2..).take_while(|d| d * d <= n).all(|d| n % d != 0)
    }

    fn big_omega(mut n: u64) -> u32 {
        let mut count = 0;
        let mut d = 2;
        while d * d <= n {
            while n % d == 0 {
                n /= d;
                count += 1;
            }
            d += 1;
        }
        count + u32::from(n > 1)
    }

    fn drain_primes(stream: &mut PrimeStream, batch: usize) -> Vec<u64> {
        let mut all = Vec::new();
        loop {
            let got = stream.next_batch(batch).unwrap();
            if got.is_empty() {
                return all;
            }
            all.extend(got);
        }
    }

    #[test]
    fn primes_match_trial_division() {
        let expect: Vec<u64> = (0..200_000).filter(|&n| is_prime(n)).collect();
        for batch in [1, 7, 1000, 1 << 16] {
            let mut stream = PrimeStream::new(Some(199_999), None).unwrap();
            assert_eq!(drain_primes(&mut stream, batch), expect, "batch {batch}");
        }
        // Coprime to 10: the primes other than 2 and 5; coprime to 1: every prime.
        let mut stream = PrimeStream::new(Some(1_000), Some(10)).unwrap();
        let coprime: Vec<u64> = expect
            .iter()
            .copied()
            .filter(|&p| p <= 1_000 && p != 2 && p != 5)
            .collect();
        assert_eq!(drain_primes(&mut stream, 64), coprime);
        let mut stream = PrimeStream::new(Some(100), Some(1)).unwrap();
        assert_eq!(drain_primes(&mut stream, 3).len(), 25);
        // Unbounded: the first 100,000 primes.
        let mut stream = PrimeStream::new(None, None).unwrap();
        let first = stream.next_batch(17_984).unwrap();
        assert_eq!(first, expect);
        assert!(PrimeStream::new(None, Some(0)).is_err());
    }

    fn drain_almost(stream: &mut AlmostPrimeStream, batch: usize) -> Vec<u64> {
        let mut all = Vec::new();
        loop {
            let got = stream.next_batch(batch).unwrap();
            if got.is_empty() {
                return all;
            }
            all.extend(got);
        }
    }

    #[test]
    fn almost_primes_match_trial_division() {
        // Omega(n) by trial division, once for every n up to the limit; the limit spans
        // several segments.
        let limit = 200_000u64;
        let omegas: Vec<u32> = (0..=limit)
            .map(|n| if n < 2 { 0 } else { big_omega(n) })
            .collect();
        for k in 2..=5u32 {
            for coprime_to in [None, Some(10), Some(6), Some(1)] {
                let expect: Vec<u64> = (1u64 << k..=limit)
                    .filter(|&n| omegas[n as usize] == k)
                    .filter(|&n| coprime_to.is_none_or(|b| gcd_u64(n, b) == 1))
                    .collect();
                for batch in [4_099, 1 << 20] {
                    let mut stream = AlmostPrimeStream::new(k, Some(limit), coprime_to).unwrap();
                    assert_eq!(
                        drain_almost(&mut stream, batch),
                        expect,
                        "k = {k}, coprime to {coprime_to:?}"
                    );
                }
            }
        }
        // An unbounded stream gives the same terms.
        let mut stream = AlmostPrimeStream::new(2, None, None).unwrap();
        let got = stream.next_batch(40_000).unwrap();
        let expect: Vec<u64> = (4..=limit)
            .filter(|&n| omegas[n as usize] == 2)
            .take(40_000)
            .collect();
        assert_eq!(got, expect);
        // A limit below 2^k gives nothing; k outside 2..64 is refused.
        let mut stream = AlmostPrimeStream::new(3, Some(7), None).unwrap();
        assert!(stream.next_batch(10).unwrap().is_empty());
        assert!(AlmostPrimeStream::new(1, None, None).is_err());
        assert!(AlmostPrimeStream::new(64, None, None).is_err());
        assert!(AlmostPrimeStream::new(2, None, Some(0)).is_err());
    }

    #[test]
    fn almost_primes_near_two_to_the_forty() {
        // Wider segments and a large base sieve; Omega by trial division over the primes.
        let low = (1u64 << 40) - 3_000;
        let limit = low + 6_000;
        let small = sieve::primes_up_to(1 << 21).unwrap();
        let omega = |mut n: u64| {
            let mut count = 0;
            for &p in &small {
                if p * p > n {
                    break;
                }
                while n % p == 0 {
                    n /= p;
                    count += 1;
                }
            }
            count + u32::from(n > 1)
        };
        for k in [2u32, 3, 4] {
            let mut stream = AlmostPrimeStream::new(k, Some(limit), None).unwrap();
            stream.low = low;
            let expect: Vec<u64> = (low..=limit).filter(|&n| omega(n) == k).collect();
            assert_eq!(drain_almost(&mut stream, 999), expect, "k = {k}");
        }
    }

    fn brute_records(
        score: Score,
        limit: u64,
        max_exp: Option<u32>,
        coprime_to: Option<u64>,
        include_one: bool,
    ) -> Vec<(u64, u64)> {
        let mut best: Option<u64> = if include_one {
            None
        } else {
            Some(score.of(&[]).unwrap())
        };
        let mut out = Vec::new();
        for n in 1..=limit {
            if n == 1 && !include_one {
                continue;
            }
            if coprime_to.is_some_and(|b| gcd_u64(n, b) != 1) {
                continue;
            }
            let mut exps = Vec::new();
            let mut m = n;
            let mut d = 2;
            while d * d <= m {
                let mut e = 0;
                while m % d == 0 {
                    m /= d;
                    e += 1;
                }
                if e > 0 {
                    exps.push(e);
                }
                d += 1;
            }
            if m > 1 {
                exps.push(1);
            }
            if max_exp.is_some_and(|max| exps.iter().any(|&e| e > max)) {
                continue;
            }
            exps.sort_unstable_by(|a, b| b.cmp(a));
            let s = score.of(&exps).unwrap();
            if best.is_none_or(|b| s > b) {
                best = Some(s);
                out.push((n, s));
            }
        }
        out
    }

    fn drain_records(mut stream: RecordStream) -> Vec<Record> {
        let mut all = Vec::new();
        while let Some(record) = stream.next_record().unwrap() {
            all.push(record);
        }
        all
    }

    #[test]
    fn records_match_brute_force() {
        let limit = 60_000u64;
        let cases: [(Score, Option<u32>, Option<u64>, bool); 6] = [
            (Score::Divisors, None, None, true),
            (Score::Divisors, None, None, false),
            (Score::Divisors, None, Some(10), true),
            (Score::TauR(2), Some(2), None, false),
            (Score::TauR(3), Some(3), None, false),
            (Score::TauR(2), Some(2), Some(10), false),
        ];
        for (score, max_exp, coprime_to, include_one) in cases {
            let stream = RecordStream::new(
                score,
                Some(Int::from(limit)),
                max_exp,
                coprime_to,
                include_one,
            )
            .unwrap();
            let got: Vec<(u64, u64)> = drain_records(stream)
                .iter()
                .map(|r| (r.value.to_decimal().parse().unwrap(), r.score))
                .collect();
            let expect = brute_records(score, limit, max_exp, coprime_to, include_one);
            assert_eq!(
                got, expect,
                "{score:?} {max_exp:?} {coprime_to:?} {include_one}"
            );
        }
        // The highly composite numbers of OEIS A002182 and the coprime-to-10 ones.
        let stream = RecordStream::new(Score::Divisors, None, None, None, true).unwrap();
        let mut stream = stream;
        let hcn: Vec<String> = (0..20)
            .map(|_| stream.next_record().unwrap().unwrap().value.to_decimal())
            .collect();
        assert_eq!(
            hcn.join(","),
            "1,2,4,6,12,24,36,48,60,120,180,240,360,720,840,1260,1680,2520,5040,7560"
        );
        let mut stream = RecordStream::new(Score::Divisors, None, None, Some(10), true).unwrap();
        let z10: Vec<String> = (0..10)
            .map(|_| stream.next_record().unwrap().unwrap().value.to_decimal())
            .collect();
        assert_eq!(z10.join(","), "1,3,9,21,63,189,441,567,693,2079");
        // A record carries its exponents and primes.
        let mut stream = RecordStream::new(
            Score::Divisors,
            Some(Int::from(5_040u32)),
            None,
            None,
            false,
        )
        .unwrap();
        let last = std::iter::from_fn(|| stream.next_record().unwrap())
            .last()
            .unwrap();
        assert_eq!(
            (last.exponents, last.primes, last.score),
            (vec![4, 2, 1, 1], vec![2, 3, 5, 7], 60)
        );
        // A limit below 1 or below the first prime ends the stream at once.
        let stream = RecordStream::new(Score::Divisors, Some(Int::ZERO), None, None, true).unwrap();
        assert!(drain_records(stream).is_empty());
        let stream = RecordStream::new(Score::Divisors, Some(Int::ONE), None, None, true).unwrap();
        assert_eq!(drain_records(stream).len(), 1);
        assert!(RecordStream::new(Score::Divisors, None, Some(0), None, true).is_err());
    }

    #[test]
    fn a_fused_stream_refuses_after_its_first_failure() {
        let mut fused = Fused::new(0u32);
        let count = |calls: &mut u32| {
            *calls += 1;
            if *calls == 3 {
                Err(KernelError::TooLarge)
            } else {
                Ok(*calls)
            }
        };
        assert_eq!(fused.step(count), Ok(1));
        assert_eq!(fused.step(count), Ok(2));
        assert_eq!(fused.step(count), Err(KernelError::TooLarge));
        assert_eq!(fused.step(count), Err(FAILED_STREAM));
        assert_eq!(fused.step(count), Err(FAILED_STREAM));
    }

    #[test]
    fn tau_r_scores_match_divisor_counts() {
        // tau_r counts the divisors d with Omega(d) = r: check against enumeration.
        for exps in [
            vec![],
            vec![1],
            vec![3, 1],
            vec![2, 2, 1],
            vec![5, 3, 3, 1, 1],
            vec![7],
        ] {
            let mut counts = vec![0u64; 40];
            let mut stack = vec![(0usize, 0u32)];
            while let Some((i, omega)) = stack.pop() {
                if i == exps.len() {
                    counts[omega as usize] += 1;
                    continue;
                }
                for e in 0..=exps[i] {
                    stack.push((i + 1, omega + e));
                }
            }
            for r in 0..40u32 {
                assert_eq!(
                    Score::TauR(r).of(&exps).unwrap(),
                    counts[r as usize],
                    "{exps:?} r = {r}"
                );
            }
            // An order beyond Omega(n) needs no table of its size.
            assert_eq!(Score::TauR(u32::MAX).of(&exps).unwrap(), 0);
            assert_eq!(
                Score::Divisors.of(&exps).unwrap(),
                counts.iter().sum::<u64>()
            );
        }
    }

    #[test]
    fn recurrences_match_direct_evaluation() {
        let ints = |v: &[i64]| v.iter().map(|&x| Int::from(x)).collect::<Vec<_>>();
        // Fibonacci by the running sum, Pell and a signed recurrence by the general rule.
        for (coeffs, init) in [
            (vec![1i64, 1], vec![1i64, 1]),
            (vec![1, 1, 1], vec![1, 1, 2]),
            (vec![2, 1], vec![0, 1]),
            (vec![3, -2, 5], vec![-1, 4, 0]),
            (vec![1], vec![7]),
        ] {
            let mut naive: Vec<Int> = ints(&init);
            for n in init.len()..init.len() + 300 {
                let mut acc = Int::ZERO;
                for (i, &c) in coeffs.iter().enumerate() {
                    acc = acc + Int::from(c).checked_mul(&naive[n - 1 - i]).unwrap();
                }
                naive.push(acc);
            }
            let mut stream = RecurrenceStream::new(ints(&coeffs), ints(&init)).unwrap();
            let mut got = Vec::new();
            for batch in [1, 2, 97, 200] {
                got.extend(stream.next_batch(batch).unwrap());
            }
            assert_eq!(got, naive[init.len()..].to_vec(), "{coeffs:?} {init:?}");
        }
        assert!(RecurrenceStream::new(vec![], vec![]).is_err());
        assert!(RecurrenceStream::new(ints(&[1, 1]), ints(&[1])).is_err());
    }

    #[test]
    fn decimal_levels_match_their_definitions() {
        for (k, base) in [
            (1u32, 10u64),
            (2, 10),
            (3, 10),
            (2, 2),
            (4, 3),
            (3, 7),
            (2, 12),
        ] {
            let bound = base.pow(k);
            let irreducible: Vec<u64> = (1..bound)
                .filter(|&m| {
                    !(1..bound).any(|a| {
                        let target = m * bound;
                        target % a == 0 && target / a >= 1 && target / a < bound
                    })
                })
                .collect();
            assert_eq!(
                decimal_level_irreducibles(k, base).unwrap(),
                irreducible,
                "k = {k}, base {base}"
            );
            if k >= 2 {
                let uncovered: Vec<u64> = (1..bound)
                    .filter(|&m| {
                        !(1..=k / 2).any(|i| {
                            let (left, right) = (base.pow(i), base.pow(k - i));
                            (1..left).any(|a| m % a == 0 && m / a >= 1 && m / a < right)
                        })
                    })
                    .collect();
                assert_eq!(
                    decimal_cross_level_uncovered(k, base).unwrap(),
                    uncovered,
                    "k = {k}, base {base}"
                );
            }
        }
        assert_eq!(
            decimal_level_irreducibles(1, 10).unwrap(),
            vec![5, 6, 7, 8, 9]
        );
        assert!(decimal_level_irreducibles(0, 10).is_err());
        assert!(decimal_cross_level_uncovered(1, 10).is_err());
        assert!(decimal_level_irreducibles(2, 1).is_err());
        assert!(decimal_level_irreducibles(40, 10).is_err());
    }
}
