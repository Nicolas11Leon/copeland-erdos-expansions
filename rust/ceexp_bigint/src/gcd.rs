//! Greatest common divisor of natural numbers in limbs, for the integer engine (#301).
//!
//! The operands are little-endian `u64` limbs, `B = 2^64`. The gcd first shifts the factors
//! 2 out of both operands and keeps the smaller power for the end, since `gcd(2^i a, 2^j b)
//! = 2^min(i, j) gcd(a, b)` for odd `a` and `b`. Numbers below `2^128` run Stein's binary
//! method in `u128` arithmetic.
//!
//! **Lehmer's method.** Euclid's algorithm replaces the larger number by its remainder by
//! the smaller one, and its quotients depend mostly on the top bits. Lehmer's method runs
//! the steps on the top 128 bits of both numbers, taken at the same position,
//! `crate::asm::scalar::lehmer_step`, and keeps the product of their matrices, `M`, with
//! `(a; b) = M (a'; b')`; then `crate::asm::scalar::mat2_apply` applies the inverse of `M`
//! to the whole numbers, in one pass. With `a = x 2^p + a0`, `a0 < 2^p`, the whole `a' = x'
//! 2^p + m11 a0 - m01 b0` exceeds `(x' - m01) 2^p`, and `b'` exceeds `(y' - m10) 2^p`
//! alike. The steps keep `x'` and `y'` at least `2^64`, which also puts the entries of
//! `M` below `2^64`, so both whole values stay positive; and `M` has determinant 1, so
//! their gcd is that of `a` and `b`. When the top bits allow no step, as when one number
//! has a limb more than the other, Euclid's step runs on the whole numbers, by a division.
//!
//! **The half-gcd.** From [`GCD_DC_THRESHOLD`] limbs on, the steps come from Möller's
//! half-gcd (*On Schönhage's algorithm and subquadratic integer gcd computation*,
//! Mathematics of Computation 77(261), 2008), which runs Euclid's steps on two numbers of
//! `n` limbs while both stay at least `B^s`, `s = floor(n / 2) + 1`, in time `O(M(n) log
//! n)`. It reduces the top half of the numbers by its own half-gcd, applies that matrix to
//! the whole numbers, takes single steps if they still have more than `3n / 4 + 1` limbs,
//! reduces their top `2 (n' - s)` limbs by another half-gcd, and ends with single steps.
//! Each half-gcd of the top `k` limbs, at limb `p`, leaves values `x', y' >= B^t`, `t =
//! floor(k / 2) + 1`, and a matrix whose entries are below `B^(k - t) <= B^(t - 1)`, so the
//! whole values, above `(x' - m01) B^p`, exceed `B^(t - 1 + p)`: the positions `p = floor(n
//! / 2)` and `p = 2s - n'` make that `B^s` at least. The gcd itself takes the half-gcd of
//! the top two thirds of its operands at a time.

use core::cmp::Ordering;

use super::div::{self, multiply, multiply_scratch_len};
use super::raw::{decrement, increment};
use crate::tune::tuned;

/// From this many limbs, the gcd reduces its operands by the half-gcd of their top limbs:
/// 800 on aarch64 and 400 elsewhere, as the calibration of #309 measured.
pub(super) const GCD_DC_THRESHOLD: usize = if cfg!(miri) {
    24
} else {
    tuned(
        option_env!("CEEXP_TUNE_GCD_DC"),
        if cfg!(target_arch = "aarch64") {
            800
        } else {
            400
        },
        24,
        16_384,
    )
};

/// From this many limbs, the half-gcd splits its operands; below, it runs single steps.
pub(super) const HGCD_THRESHOLD: usize = if cfg!(miri) {
    12
} else {
    tuned(option_env!("CEEXP_TUNE_HGCD"), 120, 12, 8192)
};

/// Counts of the paths of the gcd, for the unit tests that must reach them.
#[cfg(test)]
pub(super) mod paths {
    use core::cell::Cell;

    thread_local! {
        /// Lehmer's steps, and Euclid's by a division, of the gcd.
        pub(in super::super) static LEHMER: Cell<usize> = const { Cell::new(0) };
        pub(in super::super) static DIVISION: Cell<usize> = const { Cell::new(0) };
        /// Reductions of the gcd by a half-gcd.
        pub(in super::super) static HALF: Cell<usize> = const { Cell::new(0) };
        /// Steps of the half-gcd by a division, and those whose quotient lost one so that
        /// the remainder stays at least `B^s`.
        pub(in super::super) static HALF_DIVISION: Cell<usize> = const { Cell::new(0) };
        pub(in super::super) static HALF_DIVISION_BACK: Cell<usize> = const { Cell::new(0) };
        /// Single steps that took a half-gcd down to three quarters of its length.
        pub(in super::super) static HALF_QUARTER: Cell<usize> = const { Cell::new(0) };
        /// Second recursive calls of a half-gcd that made a step.
        pub(in super::super) static HALF_SECOND: Cell<usize> = const { Cell::new(0) };
    }

    /// Adds one to `counter`.
    pub(in super::super) fn count(counter: &'static std::thread::LocalKey<Cell<usize>>) {
        counter.with(|c| c.set(c.get() + 1));
    }
}

/// The limbs of `x` up to its top non-zero one.
fn significant(x: &[u64]) -> usize {
    x.iter().rposition(|&limb| limb != 0).map_or(0, |i| i + 1)
}

/// Whether `x < B^s`.
fn below(x: &[u64], s: usize) -> bool {
    x.get(s..)
        .is_none_or(|top| top.iter().all(|&limb| limb == 0))
}

/// `x` against `y`, of the same length.
fn compare(x: &[u64], y: &[u64]) -> Ordering {
    debug_assert_eq!(x.len(), y.len());
    for (a, b) in x.iter().rev().zip(y.iter().rev()) {
        if a != b {
            return a.cmp(b);
        }
    }
    Ordering::Equal
}

/// `x y`, in `x.len() + y.len()` limbs once both lose their zero top limbs; empty when
/// either is zero.
fn product(x: &[u64], y: &[u64]) -> Vec<u64> {
    let (x, y) = (&x[..significant(x)], &y[..significant(y)]);
    if x.is_empty() || y.is_empty() {
        return Vec::new();
    }
    let mut rp = vec![0; x.len() + y.len()];
    let mut scratch = vec![0; multiply_scratch_len(x.len(), y.len())];
    multiply(&mut rp, x, y, &mut scratch);
    rp
}

/// `x += y` modulo `B^x.len()`, for `y.len() <= x.len()`.
fn add_into(x: &mut [u64], y: &[u64]) {
    if !y.is_empty() && crate::asm::add_n_in(&mut x[..y.len()], y) != 0 {
        increment(&mut x[y.len()..]);
    }
}

/// `x -= y` modulo `B^x.len()`, for `y.len() <= x.len()`.
fn sub_from(x: &mut [u64], y: &[u64]) {
    if !y.is_empty() && crate::asm::sub_n_in(&mut x[..y.len()], y) != 0 {
        decrement(&mut x[y.len()..]);
    }
}

/// `a mod d`, in `d.len()` limbs, for `a >= d` with `a.len() >= d.len()` and the top limb
/// of `d` not zero.
fn remainder(a: &[u64], d: &[u64]) -> Vec<u64> {
    let (nn, dn) = (a.len(), d.len());
    let mut q = vec![0; nn - dn + 1];
    let mut r = vec![0; dn];
    let mut work = vec![0; div::div_qr_work_len(nn, d)];
    div::div_qr(&mut q, &mut r, a, d, &mut work);
    r
}

/// `gcd(a, b)` of two limbs or fewer, by Stein's binary method; `gcd(0, b) = b`.
pub(super) fn gcd_u128(a: u128, b: u128) -> u128 {
    if a == 0 || b == 0 {
        return a | b;
    }
    let shift = (a | b).trailing_zeros();
    let (mut a, mut b) = (a >> a.trailing_zeros(), b >> b.trailing_zeros());
    loop {
        // Both odd. Once both fit a limb, the rounds run in `u64`.
        if (a | b) >> 64 == 0 {
            return u128::from(gcd_odd_u64(a as u64, b as u64)) << shift;
        }
        let d = a.abs_diff(b);
        // The low limb of `b - a` needs no borrow, and has the trailing zeros of `|a - b|`
        // unless it is zero; the shift, then from 1 to 63, takes two shifts of limbs.
        let low = (b as u64).wrapping_sub(a as u64);
        a = a.min(b);
        if low == 0 {
            if d == 0 {
                return a << shift;
            }
            b = d >> d.trailing_zeros();
        } else {
            let z = low.trailing_zeros();
            let (lo, hi) = (d as u64, (d >> 64) as u64);
            b = u128::from(hi >> z) << 64 | u128::from(lo >> z | hi << (64 - z));
        }
    }
}

/// `gcd(a, b)` for odd `a` and `b`, by Stein's binary method: each round replaces the pair
/// by the smaller value and the difference without its factors 2. The count of those
/// factors comes from `b - a` modulo `2^64`, beside the minimum and the absolute difference
/// rather than after them, and the rounds need no branch but the last.
fn gcd_odd_u64(mut a: u64, mut b: u64) -> u64 {
    loop {
        let d = a.abs_diff(b);
        if d == 0 {
            return a;
        }
        let z = b.wrapping_sub(a).trailing_zeros();
        a = a.min(b);
        b = d >> z;
    }
}

/// A matrix `(m[0] m[1]; m[2] m[3])` of natural numbers, each of `size` limbs, the top ones
/// possibly zero: a product of the matrices `(1 q; 0 1)` and `(1 0; q 1)` of Euclid's
/// steps, so non-negative with determinant 1.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Matrix {
    m: [Vec<u64>; 4],
    size: usize,
}

impl Matrix {
    /// The identity.
    fn identity() -> Matrix {
        Matrix {
            m: [vec![1], vec![0], vec![0], vec![1]],
            size: 1,
        }
    }

    /// Takes the zero top limbs that all entries share away from `size`.
    fn trim(&mut self) {
        let size = self
            .m
            .iter()
            .map(|e| significant(e))
            .max()
            .unwrap_or(0)
            .max(1);
        for e in &mut self.m {
            e.resize(size, 0);
        }
        self.size = size;
    }

    /// `self = self S` for a matrix `S = [s00, s01, s10, s11]` of single limbs: each row
    /// `(x, y)` becomes `(x s00 + y s10, x s01 + y s11)`.
    fn mul_step(&mut self, s: [u64; 4]) {
        let n = self.size;
        let [s00, s01, s10, s11] = s;
        let mut spare = vec![0; n + 2];
        for row in [0, 2] {
            let (left, right) = self.m.split_at_mut(row + 1);
            let (x, y) = (&mut left[row], &mut right[0]);
            x.resize(n + 2, 0);
            y.resize(n + 2, 0);
            // Each sum of two products of `n + 1` limbs takes `n + 2`.
            let c = crate::asm::mul_1(&mut spare[..n], &x[..n], s00);
            let (top, over) =
                c.overflowing_add(crate::asm::addmul_1(&mut spare[..n], &y[..n], s10));
            (spare[n], spare[n + 1]) = (top, u64::from(over));
            let c = crate::asm::mul_1_in(&mut y[..n], s11);
            let (top, over) = c.overflowing_add(crate::asm::addmul_1(&mut y[..n], &x[..n], s01));
            (y[n], y[n + 1]) = (top, u64::from(over));
            core::mem::swap(x, &mut spare);
        }
        self.trim();
    }

    /// `self = self (1 q; 0 1)` when `upper`, for a step that took `q b` from `a`: the
    /// second column gains `q` times the first. Otherwise `self = self (1 0; q 1)`: the
    /// first column gains `q` times the second.
    fn mul_quotient(&mut self, q: &[u64], upper: bool) {
        let (from, to) = if upper {
            ([0, 2], [1, 3])
        } else {
            ([1, 3], [0, 2])
        };
        let len = self.size + significant(q) + 1;
        for (f, t) in from.into_iter().zip(to) {
            let p = product(&self.m[f], q);
            self.m[t].resize(len, 0);
            add_into(&mut self.m[t], &p);
        }
        self.trim();
    }

    /// `self = self other`.
    fn mul_matrix(&mut self, other: &Matrix) {
        let len = self.size + other.size + 1;
        let mut out: [Vec<u64>; 4] = Default::default();
        for row in [0, 2] {
            for col in [0, 1] {
                let mut e = product(&self.m[row], &other.m[col]);
                e.resize(len, 0);
                add_into(&mut e, &product(&self.m[row + 1], &other.m[2 + col]));
                out[row + col] = e;
            }
        }
        self.m = out;
        self.trim();
    }
}

/// The top 128 bits of `a` and `b`, of `n >= 3` limbs, at the position of the top bit of
/// the larger, and that position `p`: `a = x 2^p + a0` with `a0 < 2^p`, and `b` alike.
fn window(a: &[u64], b: &[u64], n: usize) -> (u128, u128, usize) {
    let shift = (a[n - 1] | b[n - 1]).leading_zeros();
    let take = |v: &[u64]| {
        let top = u128::from(v[n - 1]) << 64 | u128::from(v[n - 2]);
        if shift == 0 {
            top
        } else {
            top << shift | u128::from(v[n - 3] >> (64 - shift))
        }
    };
    (take(a), take(b), 64 * (n - 2) - shift as usize)
}

/// After the half-gcd of `a[p..n]` and `b[p..n]` reduced them in place to `nn` limbs with
/// the matrix `m`, the whole numbers: `a = a1 B^p + m11 a0 - m01 b0` and `b = b1 B^p + m00
/// b0 - m10 a0`, where `a0 = a[..p]` and `b0 = b[..p]`, both positive and below `B^n`.
/// Returns their length.
fn adjust(m: &Matrix, a: &mut [u64], b: &mut [u64], p: usize, nn: usize, n: usize) -> usize {
    // The whole values lie below `(a1 + m11) B^p`, and `(b1 + m00) B^p`; arithmetic modulo
    // `B^len` gives them exactly.
    let len = (p + nn.max(m.size) + 1).min(n);
    let (t0, t1) = (product(&m.m[3], &a[..p]), product(&m.m[1], &b[..p]));
    let (t2, t3) = (product(&m.m[0], &b[..p]), product(&m.m[2], &a[..p]));
    a[..p].fill(0);
    b[..p].fill(0);
    add_into(&mut a[..len], &t0);
    sub_from(&mut a[..len], &t1);
    add_into(&mut b[..len], &t2);
    sub_from(&mut b[..len], &t3);
    significant(&a[..len]).max(significant(&b[..len]))
}

/// Euclid's step on `a` and `b`, of `n` limbs, that keeps the new remainder at least
/// `B^s`: the larger loses the largest multiple `q` of the smaller that keeps it there. One
/// division gives the quotient and the remainder; when that remainder falls below `B^s`,
/// the step takes `q - 1` instead. Updates `m`, and returns the new length, or `None` when
/// no step keeps the remainder there.
fn division_step(
    a: &mut [u64],
    b: &mut [u64],
    n: usize,
    s: usize,
    m: &mut Matrix,
) -> Option<usize> {
    let upper = compare(&a[..n], &b[..n]) != Ordering::Less;
    let (big, small) = if upper { (a, b) } else { (b, a) };
    let (nb, ns) = (significant(&big[..n]), significant(&small[..n]));
    let mut q = vec![0; nb - ns + 1];
    let mut r = vec![0; ns + 1];
    let mut work = vec![0; div::div_qr_work_len(nb, &small[..ns])];
    div::div_qr(&mut q, &mut r[..ns], &big[..nb], &small[..ns], &mut work);
    if below(&r, s) {
        if significant(&q) == 1 && q[0] == 1 {
            return None;
        }
        #[cfg(test)]
        paths::count(&paths::HALF_DIVISION_BACK);
        // `r + small`, at least `small >= B^s`, is below `2 small <= big`.
        decrement(&mut q);
        add_into(&mut r, &small[..ns]);
    }
    #[cfg(test)]
    paths::count(&paths::HALF_DIVISION);
    let rn = significant(&r);
    big[..n].fill(0);
    big[..rn].copy_from_slice(&r[..rn]);
    m.mul_quotient(&q, upper);
    Some(significant(&big[..n]).max(ns))
}

/// One step of the half-gcd on `a` and `b`, of `n` limbs, both at least `B^s`: Lehmer's
/// step on their top bits, or else Euclid's step by a division, each keeping both at least
/// `B^s`. Updates `m`, and returns the new length, or `None` when no step can.
fn step(a: &mut [u64], b: &mut [u64], n: usize, s: usize, m: &mut Matrix) -> Option<usize> {
    debug_assert!(n > s);
    let (x, y, p) = window(a, b, n);
    // The whole values exceed `(x' - m01) 2^p` and `(y' - m10) 2^p`, with `m01, m10 < 2^64`:
    // a floor of `2^64 + 2^(64 s - p)` for `x'` and `y'` keeps them above `B^s`.
    let t = (64 * s).saturating_sub(p);
    if t < 127 {
        let floor = (1u128 << 64) + if t == 0 { 0 } else { 1u128 << t };
        if let Some(st) = crate::asm::scalar::lehmer_step(x, y, floor) {
            let top = crate::asm::scalar::mat2_apply(&mut a[..n], &mut b[..n], st);
            debug_assert_eq!(top, (0, 0));
            m.mul_step(st);
            return Some(significant(&a[..n]).max(significant(&b[..n])));
        }
    }
    division_step(a, b, n, s, m)
}

/// Möller's half-gcd of `a` and `b`, of `n = a.len() = b.len()` limbs, the top limb of one
/// of them not zero: Euclid's steps in place, while both stay at least `B^s`, `s = floor(n
/// / 2) + 1`, and in `m`, the identity on entry, the matrix of the steps, `(a; b) = M (a';
/// b')`. Returns the length of `a'` and `b'`, whose limbs above it are zero, or 0 when no
/// step was possible, with `a`, `b` and `m` unchanged.
fn hgcd(a: &mut [u64], b: &mut [u64], m: &mut Matrix) -> usize {
    let n_given = a.len();
    debug_assert!(b.len() == n_given && *m == Matrix::identity());
    let s = n_given / 2 + 1;
    if below(a, s) || below(b, s) {
        return 0;
    }
    let (mut n, mut progress) = (n_given, false);
    if n >= HGCD_THRESHOLD {
        // The top half, whose half-gcd reduces it to a quarter, and the whole numbers to
        // about three quarters.
        let p = n / 2;
        let mut m1 = Matrix::identity();
        let nn = hgcd(&mut a[p..n], &mut b[p..n], &mut m1);
        if nn > 0 {
            n = adjust(&m1, a, b, p, nn, n);
            *m = m1;
            progress = true;
        }
        // Single steps, should the top half have allowed none, until the numbers have at
        // most `3n / 4 + 1` limbs.
        while n > 3 * n_given / 4 + 1 {
            #[cfg(test)]
            paths::count(&paths::HALF_QUARTER);
            match step(a, b, n, s, m) {
                Some(nn) => (n, progress) = (nn, true),
                None => return if progress { n } else { 0 },
            }
        }
        // The top `2 (n - s)` limbs, whose half-gcd leaves values above `B^s`.
        if n > s + 2 {
            let p = 2 * s - n;
            let mut m2 = Matrix::identity();
            let nn = hgcd(&mut a[p..n], &mut b[p..n], &mut m2);
            if nn > 0 {
                #[cfg(test)]
                paths::count(&paths::HALF_SECOND);
                n = adjust(&m2, a, b, p, nn, n);
                m.mul_matrix(&m2);
                progress = true;
            }
        }
    }
    while let Some(nn) = step(a, b, n, s, m) {
        (n, progress) = (nn, true);
    }
    if progress { n } else { 0 }
}

/// `gcd(a, b)` for `a, b > 0` in buffers of the same length, which it spends.
fn euclid(mut a: Vec<u64>, mut b: Vec<u64>) -> Vec<u64> {
    let mut n = a.len();
    loop {
        let (mut na, mut nb) = (significant(&a[..n]), significant(&b[..n]));
        if na < nb || (na == nb && compare(&a[..na], &b[..na]) == Ordering::Less) {
            core::mem::swap(&mut a, &mut b);
            core::mem::swap(&mut na, &mut nb);
        }
        n = na;
        if nb == 0 {
            a.truncate(n);
            return a;
        }
        if nb <= 2 {
            // The smaller fits a `u128`: one division, then Stein's method.
            let r = if n <= 2 {
                wide(&a[..n]) % wide(&b[..nb])
            } else {
                wide(&remainder(&a[..n], &b[..nb]))
            };
            let g = gcd_u128(wide(&b[..nb]), r);
            return [g as u64, (g >> 64) as u64][..if g >> 64 == 0 { 1 } else { 2 }].to_vec();
        }
        if n - nb < 2 {
            if n >= GCD_DC_THRESHOLD {
                let p = n / 3;
                let mut m = Matrix::identity();
                let nn = hgcd(&mut a[p..n], &mut b[p..n], &mut m);
                if nn > 0 {
                    #[cfg(test)]
                    paths::count(&paths::HALF);
                    n = adjust(&m, &mut a, &mut b, p, nn, n);
                    continue;
                }
            } else {
                let (x, y, _) = window(&a, &b, n);
                if let Some(st) = crate::asm::scalar::lehmer_step(x, y, 1 << 64) {
                    #[cfg(test)]
                    paths::count(&paths::LEHMER);
                    let top = crate::asm::scalar::mat2_apply(&mut a[..n], &mut b[..n], st);
                    debug_assert_eq!(top, (0, 0));
                    continue;
                }
            }
        }
        // Euclid's step: `a mod b`, by a division.
        #[cfg(test)]
        paths::count(&paths::DIVISION);
        let r = remainder(&a[..n], &b[..nb]);
        a[..n].fill(0);
        a[..nb].copy_from_slice(&r);
    }
}

/// The value of one or two limbs.
fn wide(limbs: &[u64]) -> u128 {
    match *limbs {
        [] => 0,
        [x] => u128::from(x),
        [x, y] => u128::from(y) << 64 | u128::from(x),
        _ => unreachable!("{} limbs", limbs.len()),
    }
}

/// The trailing zero bits of `a`, which is not zero.
fn trailing_zeros(a: &[u64]) -> u64 {
    let limbs = a
        .iter()
        .position(|&limb| limb != 0)
        .expect("a zero operand");
    64 * limbs as u64 + u64::from(a[limbs].trailing_zeros())
}

/// `a >> k` without its zero top limbs.
fn shifted_down(a: &[u64], k: u64) -> Vec<u64> {
    let (limbs, bits) = ((k / 64) as usize, (k % 64) as u32);
    let mut x = a[limbs..].to_vec();
    if bits != 0 {
        crate::asm::shr_bits(&mut x, &a[limbs..], bits);
    }
    x.truncate(significant(&x));
    x
}

/// `g << k` without its zero top limbs.
fn shifted_up(g: &[u64], k: u64) -> Vec<u64> {
    let (limbs, bits) = ((k / 64) as usize, (k % 64) as u32);
    let mut x = vec![0; limbs + g.len() + 1];
    if bits == 0 {
        x[limbs..limbs + g.len()].copy_from_slice(g);
    } else {
        x[limbs + g.len()] = crate::asm::shl_bits(&mut x[limbs..limbs + g.len()], g, bits);
    }
    x.truncate(significant(&x));
    x
}

/// `gcd(a, b)`, for `a` and `b` not zero, without zero top limbs; its limbs, without zero
/// top limbs.
pub(super) fn gcd(a: &[u64], b: &[u64]) -> Vec<u64> {
    let (za, zb) = (trailing_zeros(a), trailing_zeros(b));
    let (mut x, mut y) = (shifted_down(a, za), shifted_down(b, zb));
    let len = x.len().max(y.len());
    x.resize(len, 0);
    y.resize(len, 0);
    shifted_up(&euclid(x, y), za.min(zb))
}

#[cfg(test)]
mod tests {
    use super::*;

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

        /// `n` limbs, the top one not zero.
        fn limbs(&mut self, n: usize) -> Vec<u64> {
            let mut limbs: Vec<u64> = (0..n).map(|_| self.next()).collect();
            if limbs[n - 1] == 0 {
                limbs[n - 1] = 1;
            }
            limbs
        }

        /// `n` limbs of runs of ones and of zeros, the top one not zero.
        fn runs(&mut self, n: usize) -> Vec<u64> {
            let mut limbs = vec![0u64; n];
            let (bits, mut i) = (64 * n, 0);
            let mut ones = self.next() & 1 == 1;
            while i < bits {
                let end = (i + 1 + (self.next() % 200) as usize).min(bits);
                if ones {
                    for bit in i..end {
                        limbs[bit / 64] |= 1 << (bit % 64);
                    }
                }
                (i, ones) = (end, !ones);
            }
            if limbs[n - 1] == 0 {
                limbs[n - 1] = 1;
            }
            limbs
        }
    }

    /// `x` without its zero top limbs.
    fn trim(mut x: Vec<u64>) -> Vec<u64> {
        x.truncate(significant(&x));
        x
    }

    /// `x + y`.
    fn sum(x: &[u64], y: &[u64]) -> Vec<u64> {
        let mut s = x.to_vec();
        s.resize(x.len().max(y.len()) + 1, 0);
        add_into(&mut s, y);
        trim(s)
    }

    /// `x y`, without zero top limbs.
    fn times(x: &[u64], y: &[u64]) -> Vec<u64> {
        trim(product(x, y))
    }

    /// `gcd(a, b)` by Stein's method on whole numbers, with shifts and subtractions alone.
    fn binary_gcd(a: &[u64], b: &[u64]) -> Vec<u64> {
        let (mut a, mut b) = (trim(a.to_vec()), trim(b.to_vec()));
        if a.is_empty() || b.is_empty() {
            return if a.is_empty() { b } else { a };
        }
        let shift = trailing_zeros(&a).min(trailing_zeros(&b));
        a = shifted_down(&a, trailing_zeros(&a));
        loop {
            b = shifted_down(&b, trailing_zeros(&b));
            let len = a.len().max(b.len());
            a.resize(len, 0);
            b.resize(len, 0);
            if compare(&a, &b) == Ordering::Greater {
                core::mem::swap(&mut a, &mut b);
            }
            crate::asm::sub_n_in(&mut b, &a);
            b = trim(b);
            if b.is_empty() {
                return shifted_up(&trim(a), shift);
            }
        }
    }

    /// The Fibonacci numbers `F(k)` and `F(k + 1)`.
    fn fibonacci(k: usize) -> (Vec<u64>, Vec<u64>) {
        let (mut x, mut y) = (vec![0u64], vec![1u64]);
        for _ in 0..k {
            let z = sum(&x, &y);
            (x, y) = (y, z);
        }
        (trim(x), y)
    }

    /// `gcd(a, b)` by [`gcd`], or the other operand when one is zero.
    fn engine_gcd(a: &[u64], b: &[u64]) -> Vec<u64> {
        let (a, b) = (trim(a.to_vec()), trim(b.to_vec()));
        if a.is_empty() || b.is_empty() {
            return if a.is_empty() { b } else { a };
        }
        gcd(&a, &b)
    }

    /// The value of a counter of [`paths`].
    fn counted(counter: &'static std::thread::LocalKey<core::cell::Cell<usize>>) -> usize {
        counter.with(core::cell::Cell::get)
    }

    #[test]
    fn numbers_of_two_limbs_have_euclids_gcd() {
        let mut rng = SplitMix64(0x400);
        let euclid = |mut a: u128, mut b: u128| {
            while b != 0 {
                (a, b) = (b, a % b);
            }
            a
        };
        let mut values = vec![0, 1, 2, 3, u128::MAX, u128::MAX - 1, 1 << 64, (1 << 64) - 1];
        values.extend((0..40).map(|_| u128::from(rng.next()) << 64 | u128::from(rng.next())));
        values.extend((0..20).map(|_| u128::from(rng.next())));
        values.extend((0..10).map(|_| (u128::from(rng.next()) | 1) << 37));
        for &a in &values {
            for &b in &values {
                assert_eq!(gcd_u128(a, b), euclid(a, b), "gcd({a:#x}, {b:#x})");
            }
        }
        // A common factor, and the Fibonacci numbers, the longest runs of Euclid's steps.
        let common = u128::from(rng.next() | 1);
        assert_eq!(gcd_u128(common * 1_000_003, common * 999_983), common);
        let (mut x, mut y) = (1u128, 1u128);
        while let Some(z) = x.checked_add(y) {
            assert_eq!(gcd_u128(z, y), 1);
            (x, y) = (y, z);
        }
    }

    #[test]
    fn gcds_match_the_binary_method() {
        let mut rng = SplitMix64(0x403);
        let lengths: &[usize] = if cfg!(miri) {
            &[1, 3, 5]
        } else {
            &[1, 2, 3, 4, 5, 8, 17, 40, 70]
        };
        for &an in lengths {
            for &bn in lengths {
                for &gn in &[0usize, 1, 3] {
                    for runs in [false, true] {
                        let draw =
                            |rng: &mut SplitMix64, n| if runs { rng.runs(n) } else { rng.limbs(n) };
                        let (mut a, mut b) = (draw(&mut rng, an), draw(&mut rng, bn));
                        if gn > 0 {
                            let g = draw(&mut rng, gn);
                            (a, b) = (times(&a, &g), times(&b, &g));
                        }
                        assert_eq!(engine_gcd(&a, &b), binary_gcd(&a, &b), "{an} {bn} {gn}");
                    }
                }
            }
        }
        // Shared factors 2, one operand dividing the other, equal operands, and ones.
        let a = rng.limbs(9);
        let shifted = shifted_up(&a, 200);
        assert_eq!(
            engine_gcd(&shifted, &shifted_up(&a, 70)),
            shifted_up(&a, 70)
        );
        assert_eq!(engine_gcd(&times(&a, &rng.limbs(5)), &a), a);
        assert_eq!(engine_gcd(&a, &a), a);
        assert_eq!(engine_gcd(&a, &[1]), [1]);
        assert_eq!(engine_gcd(&[0, 0, 1], &[0, 1 << 3]), [0, 1 << 3]);
    }

    #[test]
    fn consecutive_fibonacci_numbers_are_coprime() {
        // The longest runs of Euclid's steps, times a common factor `c`: `gcd(c F(k + 1),
        // c F(k)) = c`. Then `gcd(F(i), F(j)) = F(gcd(i, j))`.
        let mut rng = SplitMix64(0x404);
        let ks: &[usize] = if cfg!(miri) {
            &[100, 400]
        } else {
            &[100, 1_000, 5_000, 30_000, 60_000]
        };
        for &k in ks {
            let (x, y) = fibonacci(k);
            assert_eq!(engine_gcd(&y, &x), [1], "F({k})");
            let c = rng.limbs(3);
            assert_eq!(engine_gcd(&times(&y, &c), &times(&x, &c)), c, "c F({k})");
        }
        if !cfg!(miri) {
            let (f6000, _) = fibonacci(6_000);
            let (f4500, _) = fibonacci(4_500);
            let (f1500, _) = fibonacci(1_500);
            assert_eq!(engine_gcd(&f6000, &f4500), f1500);
        }
    }

    /// Runs the half-gcd on `a` and `b`, of the same length, and checks what it promises.
    fn check_half(a: &[u64], b: &[u64]) -> bool {
        let n = a.len();
        let s = n / 2 + 1;
        let (mut x, mut y, mut m) = (a.to_vec(), b.to_vec(), Matrix::identity());
        let nn = hgcd(&mut x, &mut y, &mut m);
        if nn == 0 {
            assert_eq!((&x[..], &y[..], &m), (a, b, &Matrix::identity()));
            return false;
        }
        assert!(x[nn..].iter().chain(&y[nn..]).all(|&limb| limb == 0));
        assert!(x[nn - 1] != 0 || y[nn - 1] != 0);
        assert!(!below(&x, s) && !below(&y, s), "a value below B^s");
        // `(a; b) = M (x; y)`, and `det M = 1`.
        let [m00, m01, m10, m11] = &m.m;
        assert_eq!(sum(&times(m00, &x), &times(m01, &y)), trim(a.to_vec()));
        assert_eq!(sum(&times(m10, &x), &times(m11, &y)), trim(b.to_vec()));
        assert_eq!(times(m00, m11), sum(&times(m01, m10), &[1]));
        true
    }

    #[test]
    fn half_gcds_keep_their_promises() {
        let mut rng = SplitMix64(0x405);
        let t = HGCD_THRESHOLD;
        let lengths: Vec<usize> = if cfg!(miri) {
            vec![3, 4, 2 * t + 1]
        } else {
            vec![
                3,
                4,
                5,
                9,
                t - 1,
                t,
                t + 1,
                2 * t,
                2 * t + 1,
                4 * t + 3,
                700,
            ]
        };
        let mut steps = 0;
        for &n in &lengths {
            for runs in [false, true] {
                let draw = |rng: &mut SplitMix64| if runs { rng.runs(n) } else { rng.limbs(n) };
                let (a, b) = (draw(&mut rng), draw(&mut rng));
                steps += usize::from(check_half(&a, &b));
                // A smaller second operand, and operands that agree in their top limbs.
                let mut c = draw(&mut rng);
                c[n - 1] >>= 40;
                check_half(&a, &c);
                let mut d = a.clone();
                for limb in &mut d[..n / 2] {
                    *limb = rng.next();
                }
                check_half(&a, &d);
                check_half(&d, &a);
            }
        }
        assert!(steps > 0);
        // An operand below `B^s`, `s = 4`, allows no step.
        assert!(!check_half(&[1, 2, 3, 0, 0, 0], &[4, 5, 6, 7, 0, 0]));
        // A divisor just above `B^s`, `s = 5`, two limbs shorter than the numerator: its top
        // limbs give Lehmer's step nothing, and the remainder of the division, below
        // `B^s`, makes the step take one quotient less.
        let back = counted(&paths::HALF_DIVISION_BACK);
        for _ in 0..8 {
            let a = rng.limbs(8);
            let mut d = rng.limbs(5);
            d.extend([1, 0, 0]);
            assert!(check_half(&a, &d));
        }
        assert!(counted(&paths::HALF_DIVISION_BACK) > back);
    }

    #[test]
    fn large_gcds_reach_every_path() {
        if cfg!(miri) {
            return;
        }
        let mut rng = SplitMix64(0x406);
        let counters = [
            &paths::LEHMER,
            &paths::DIVISION,
            &paths::HALF,
            &paths::HALF_DIVISION,
            &paths::HALF_QUARTER,
            &paths::HALF_SECOND,
        ];
        let before: Vec<usize> = counters.iter().map(|&c| counted(c)).collect();
        let t = GCD_DC_THRESHOLD;
        // The gcd hands the half-gcd its top two thirds: at the last size, more than
        // `HGCD_THRESHOLD` limbs, whichever threshold is the larger.
        for n in [t - 1, t, t + 1, 2 * t, 3 * t.max(HGCD_THRESHOLD) + 7] {
            for runs in [false, true] {
                let draw = |rng: &mut SplitMix64, n| if runs { rng.runs(n) } else { rng.limbs(n) };
                let (x, y, g) = (draw(&mut rng, n), draw(&mut rng, n - 2), draw(&mut rng, 5));
                let (a, b) = (times(&x, &g), times(&y, &g));
                assert_eq!(engine_gcd(&a, &b), times(&g, &binary_gcd(&x, &y)));
                // Operands that agree in their top three quarters.
                let mut z = x.clone();
                for limb in &mut z[..n / 4] {
                    *limb = rng.next();
                }
                assert_eq!(engine_gcd(&x, &z), binary_gcd(&x, &z));
            }
        }
        // The draws sit around the thresholds. With the distributed ones they reach every
        // path; with others, which only the calibration of #309 builds (`CEEXP_TUNE_GCD_DC`,
        // `CEEXP_TUNE_HGCD`), a path may fall between them, and the test checks the gcds
        // alone.
        if option_env!("CEEXP_TUNE_GCD_DC").is_none() && option_env!("CEEXP_TUNE_HGCD").is_none() {
            for (i, (&c, b)) in counters.iter().zip(before).enumerate() {
                assert!(counted(c) > b, "path {i} not reached");
            }
        }
    }
}
