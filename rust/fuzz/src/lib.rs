//! Helpers of the fuzz targets of `ceexp-bigint` and `ceexp_core` (#308): a reader of the
//! fuzzer's bytes, operands of chosen shapes, and oracles that share no code with the
//! engine, so that a wrong result of the engine cannot also be the oracle's.

use ceexp_bigint::limb::dispatch::{Kernels, Level, kernels_for};
use ceexp_core::bigint::Int;

/// Reads the fuzzer's bytes front to back; once they run out, every read gives zeros.
pub struct Input<'a> {
    data: &'a [u8],
}

impl<'a> Input<'a> {
    pub fn new(data: &'a [u8]) -> Input<'a> {
        Input { data }
    }

    pub fn byte(&mut self) -> u8 {
        let (&first, rest) = self.data.split_first().unwrap_or((&0, &[]));
        self.data = rest;
        first
    }

    pub fn u16(&mut self) -> u16 {
        u16::from_le_bytes([self.byte(), self.byte()])
    }

    pub fn u64(&mut self) -> u64 {
        let mut word = [0; 8];
        for b in &mut word {
            *b = self.byte();
        }
        u64::from_le_bytes(word)
    }

    /// The next `n` bytes, or as many as are left.
    pub fn bytes(&mut self, n: usize) -> &'a [u8] {
        let (head, rest) = self.data.split_at(n.min(self.data.len()));
        self.data = rest;
        head
    }

    /// The bytes not read yet.
    pub fn rest(&mut self) -> &'a [u8] {
        self.bytes(usize::MAX)
    }
}

/// Little-endian limbs of the little-endian bytes `bytes`, the last limb padded with zeros.
pub fn limbs_of_bytes(bytes: &[u8]) -> Vec<u64> {
    bytes
        .chunks(8)
        .map(|c| {
            let mut word = [0; 8];
            word[..c.len()].copy_from_slice(c);
            u64::from_le_bytes(word)
        })
        .collect()
}

/// `n` limbs of a shape that stresses carries and borrows, from a seed: random words,
/// all ones, ones above random words, single bits, alternating zero and all-ones limbs, a
/// power of two minus one, or random words with long runs of equal limbs.
pub fn shaped_limbs(n: usize, shape: u8, seed: u64) -> Vec<u64> {
    let mut x = seed | 1;
    let mut next = move || {
        // xorshift64*
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        x.wrapping_mul(0x2545_f491_4f6c_dd1d)
    };
    let mut v: Vec<u64> = match shape % 7 {
        0 => (0..n).map(|_| next()).collect(),
        1 => vec![u64::MAX; n],
        2 => (0..n)
            .map(|i| if i >= n / 2 { u64::MAX } else { next() })
            .collect(),
        3 => (0..n)
            .map(|_| {
                let r = next();
                if r % 7 == 0 { 1 << (r >> 58) } else { 0 }
            })
            .collect(),
        4 => (0..n)
            .map(|i| if i % 2 == 0 { 0 } else { u64::MAX })
            .collect(),
        5 => {
            let mut v = vec![u64::MAX; n];
            if let Some(top) = v.last_mut() {
                *top >>= next() % 64;
            }
            v
        }
        _ => {
            let mut v = Vec::with_capacity(n);
            while v.len() < n {
                let word = next();
                let run = 1 + (next() % 16) as usize;
                v.extend(std::iter::repeat_n(word, run.min(n - v.len())));
            }
            v
        }
    };
    // A nonzero top limb, so that the operand has exactly `n` limbs.
    if let Some(top) = v.last_mut().filter(|top| **top == 0) {
        *top = 1;
    }
    v
}

/// The non-negative integer of the limbs `v`.
pub fn int_of_limbs(v: &[u64]) -> Int {
    Int::from_limbs_le(v)
}

/// The integer with sign `negative` and the little-endian magnitude `bytes`.
pub fn int_of_bytes(negative: bool, bytes: &[u8]) -> Int {
    Int::from_sign_magnitude_le(negative, bytes)
}

/// The moduli of the residue checks: the largest primes below `2^64`, `2^63` and `2^62`,
/// and `2^61 - 1`.
pub const PRIMES: [u64; 4] = [
    0xffff_ffff_ffff_ffc5,
    0x7fff_ffff_ffff_ffe7,
    0x3fff_ffff_ffff_ffc7,
    0x1fff_ffff_ffff_ffff,
];

/// `x mod p` for each `p` of [`PRIMES`], in `0..p`, from the sign and the limbs of `x`
/// (Horner's rule on `u128`, one limb at a time): it shares no code with the engine.
pub fn residues(x: &Int) -> [u64; 4] {
    let (negative, bytes) = x.to_sign_magnitude_le();
    let mut r = [0u128; 4];
    for &limb in limbs_of_bytes(&bytes).iter().rev() {
        for (ri, &p) in r.iter_mut().zip(&PRIMES) {
            *ri = ((*ri << 64) | u128::from(limb)) % u128::from(p);
        }
    }
    core::array::from_fn(|i| {
        let v = r[i] as u64;
        if negative && v != 0 { PRIMES[i] - v } else { v }
    })
}

/// `f(x_i, y_i, p_i)` for the residues `x` and `y` modulo each `p_i` of [`PRIMES`].
pub fn combine(x: [u64; 4], y: [u64; 4], f: impl Fn(u64, u64, u64) -> u64) -> [u64; 4] {
    core::array::from_fn(|i| f(x[i], y[i], PRIMES[i]))
}

pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) + u128::from(b)) % u128::from(p)) as u64
}

pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) + u128::from(p) - u128::from(b)) % u128::from(p)) as u64
}

pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

/// `b^e mod m` for `m >= 1`, by squarings on `u128`.
pub fn pow_mod_u64(b: u64, mut e: u64, m: u64) -> u64 {
    let m128 = u128::from(m);
    let mut base = u128::from(b) % m128;
    let mut acc = 1 % m128;
    while e > 0 {
        if e & 1 == 1 {
            acc = acc * base % m128;
        }
        base = base * base % m128;
        e >>= 1;
    }
    acc as u64
}

/// The tables of the levels of the limb kernels of `ceexp-bigint` that this CPU and this build have, above the
/// scalar mirror, which comes first.
pub fn tables() -> Vec<&'static Kernels> {
    let tables: Vec<_> = Level::ALL.into_iter().filter_map(kernels_for).collect();
    assert_eq!(
        tables[0].level(),
        Level::Scalar,
        "the scalar mirror comes first"
    );
    tables
}

/// `|x|` as limbs, at least one.
pub fn magnitude_limbs(x: &Int) -> Vec<u64> {
    let mut v = limbs_of_bytes(&x.to_sign_magnitude_le().1);
    if v.is_empty() {
        v.push(0);
    }
    v
}

/// A copy of some values in pages of their own, flush against a page that can be neither
/// read nor written: the page after them when `at_end`, the one before them otherwise. A
/// kernel that touches one element past that edge faults at once. AddressSanitizer alone
/// would not see it in the `asm!` blocks of `ceexp-bigint`: it checks only the loads and
/// stores that the compiler emits.
pub struct Guarded<T: Copy> {
    base: *mut libc::c_void,
    total: usize,
    data: *mut T,
    len: usize,
}

impl<T: Copy> Guarded<T> {
    pub fn new(values: &[T], at_end: bool) -> Guarded<T> {
        // SAFETY: sysconf has no preconditions.
        let page = usize::try_from(unsafe { libc::sysconf(libc::_SC_PAGESIZE) }).unwrap();
        let bytes = core::mem::size_of_val(values);
        let pages = bytes.div_ceil(page).max(1);
        let total = (pages + 2) * page;
        // SAFETY: a fresh private anonymous mapping, owned by the value until Drop unmaps it;
        // the two guard pages lie inside it.
        unsafe {
            let base = libc::mmap(
                core::ptr::null_mut(),
                total,
                libc::PROT_READ | libc::PROT_WRITE,
                libc::MAP_PRIVATE | libc::MAP_ANONYMOUS,
                -1,
                0,
            );
            assert_ne!(base, libc::MAP_FAILED, "mmap of {total} bytes");
            let first = base.cast::<u8>();
            assert_eq!(libc::mprotect(base, page, libc::PROT_NONE), 0);
            assert_eq!(
                libc::mprotect(first.add((pages + 1) * page).cast(), page, libc::PROT_NONE),
                0
            );
            let offset = if at_end {
                (pages + 1) * page - bytes
            } else {
                page
            };
            assert_eq!(offset % core::mem::align_of::<T>(), 0);
            let data = first.add(offset).cast::<T>();
            core::ptr::copy_nonoverlapping(values.as_ptr(), data, values.len());
            Guarded {
                base,
                total,
                data,
                len: values.len(),
            }
        }
    }
}

impl<T: Copy> core::ops::Deref for Guarded<T> {
    type Target = [T];
    fn deref(&self) -> &[T] {
        // SAFETY: `len` initialized values at `data`, inside the readable pages.
        unsafe { core::slice::from_raw_parts(self.data, self.len) }
    }
}

impl<T: Copy> core::ops::DerefMut for Guarded<T> {
    fn deref_mut(&mut self) -> &mut [T] {
        // SAFETY: as for `deref`, through the unique borrow of the owner.
        unsafe { core::slice::from_raw_parts_mut(self.data, self.len) }
    }
}

impl<T: Copy> Drop for Guarded<T> {
    fn drop(&mut self) {
        // SAFETY: the mapping made in `new`, unmapped once.
        unsafe {
            libc::munmap(self.base, self.total);
        }
    }
}
