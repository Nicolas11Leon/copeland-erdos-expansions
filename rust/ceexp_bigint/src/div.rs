//! Division of natural numbers in limbs, for the integer engine (ADR-0011, #300).
//!
//! The operands are little-endian `u64` limbs, `B = 2^64`. A division by one limb runs
//! `divrem_1` of `asm`. A longer divisor whose top bit is clear is first shifted up
//! to it, and the numerator with it, so that the top limb of the divisor is at least `B /
//! 2`; the remainder is shifted back at the end.
//!
//! **Numerators as long as the divisor.** Their quotient, of one limb, comes instead from
//! the top three limbs of the numerator and the top two of the divisor, shifted on their
//! own: that gives the quotient or one more, whose row of `submul_1` on a copy of the
//! numerator leaves the remainder or the remainder less the divisor (see
//! [`div_same_len`]). That takes the schoolbook's one row and none of its shifts.
//!
//! **Schoolbook.** Each limb of the quotient comes from the top three limbs of the partial
//! remainder and the top two of the divisor, by Möller and Granlund's division of three
//! limbs by two (*Improved division by invariant integers*, IEEE Transactions on Computers
//! 60(2), 2011, algorithms 5 and 6), which multiplies by a reciprocal of the divisor's top
//! two limbs instead of dividing. That is Knuth's algorithm D (*The Art of Computer
//! Programming*, vol. 2, §4.3.1) with an estimate exact for the top limbs: the rest of the
//! divisor, subtracted by `submul_1`, leaves it at most one too large, and then the divisor
//! is added back once. When the top two limbs of the partial remainder equal those of the
//! divisor, the division of three limbs by two would overflow, and the limb of the
//! quotient is `B - 1` (see [`div_schoolbook`]). A divisor of two limbs runs the division
//! of three limbs by two alone, limb by limb.
//!
//! **Divide and conquer.** From [`DC_THRESHOLD`] limbs in the divisor and in the quotient,
//! the division is Burnikel and Ziegler's (*Fast recursive division*, MPI-I-98-1-022,
//! 1998), for lengths of any parity. A quotient of `n` limbs by a divisor of `n` splits
//! into its top `ceil(n / 2)` limbs and its bottom `floor(n / 2)`; each part of `k` limbs
//! divides the top `2k` limbs of its partial remainder by the top `k` limbs of the divisor,
//! recursively, and subtracts from the remainder that quotient times the rest of the
//! divisor. The estimate is never below the quotient and exceeds it by at most 2; each
//! excess costs one addition of the divisor. The products run through `mul::mul`, by
//! Toom-3 or number-theoretic transforms at these sizes. A quotient longer than the
//! divisor runs in blocks of the divisor's length, from the top, after a first block of
//! the remaining length. Each division takes one scratch of [`div_qr_work_len`] limbs.
//!
//! **Exact division.** When the divisor is known to divide the numerator, the quotient
//! comes from the bottom up, by Jebelean's method (*An algorithm for exact division*,
//! Journal of Symbolic Computation 15(2), 1993): the trailing zeros of the divisor, which
//! the numerator also has, are shifted out, and with `d` odd and `dinv = d^-1 mod B`, each
//! limb of the quotient is the low limb of the partial remainder times `dinv`, after which
//! that multiple of `d` is subtracted. The quotient is `a d^-1 mod B^qn`: only the low
//! `qn` limbs of each operand enter, where `qn` is the length of the quotient, and no
//! remainder is computed. From [`BDIV_DC_THRESHOLD`] limbs the quotient splits into a
//! bottom half and a top half, the bottom one first, and the product of the bottom half by
//! the divisor updates the numerator between them.

use core::cmp::Ordering;

use super::mul;
use crate::tune::tuned;

/// From this many limbs in the divisor, and in the quotient, a division runs Burnikel and
/// Ziegler's method.
pub(super) const DC_THRESHOLD: usize = tuned(option_env!("CEEXP_TUNE_DIV_DC"), 48, 8, 2048);

/// From this many limbs in the quotient, and in the divisor, an exact division splits its
/// quotient in two halves. The product of the bottom half by the divisor is a whole
/// product, of which the division needs only the low limbs, so the halves gain on the
/// schoolbook only from a few hundred limbs; 16 under Miri, whose tests are shorter.
pub(super) const BDIV_DC_THRESHOLD: usize = if cfg!(miri) {
    16
} else {
    tuned(option_env!("CEEXP_TUNE_BDIV_DC"), 320, 16, 8192)
};

/// Counts of the rare paths, for the unit tests that must reach them.
#[cfg(test)]
pub(super) mod paths {
    use core::cell::Cell;

    thread_local! {
        /// Limbs of the schoolbook whose estimate was one too large.
        pub(in super::super) static ADD_BACK: Cell<usize> = const { Cell::new(0) };
        /// Limbs of the schoolbook whose top two limbs equalled those of the divisor.
        pub(in super::super) static FULL_LIMB: Cell<usize> = const { Cell::new(0) };
        /// Divide-and-conquer steps whose estimate was one, and two, too large.
        pub(in super::super) static ONE_OVER: Cell<usize> = const { Cell::new(0) };
        pub(in super::super) static TWO_OVER: Cell<usize> = const { Cell::new(0) };
        /// Divide-and-conquer steps whose estimate had a top limb, from top limbs of the
        /// remainder equal to those of the divisor.
        pub(in super::super) static TOP_LIMB: Cell<usize> = const { Cell::new(0) };
        /// Divisions of a numerator as long as its divisor, without shifts; and those whose
        /// estimate was one too large.
        pub(in super::super) static SAME_LEN: Cell<usize> = const { Cell::new(0) };
        pub(in super::super) static SAME_LEN_BACK: Cell<usize> = const { Cell::new(0) };
    }

    /// Adds one to `counter`.
    pub(in super::super) fn count(counter: &'static std::thread::LocalKey<Cell<usize>>) {
        counter.with(|c| c.set(c.get() + 1));
    }
}

/// A divisor `d` of one limb shifted up to its top bit, `dn = d 2^shift`, with Möller and
/// Granlund's reciprocal `v = floor((2^128 - 1) / dn) - 2^64`. With it a division by `d`
/// takes two products per limb and no division instruction (*Improved division by invariant
/// integers*, IEEE Transactions on Computers 60(2), 2011, algorithm 4).
#[derive(Clone, Copy, Debug)]
pub(super) struct LimbDivisor {
    dn: u64,
    shift: u32,
    v: u64,
}

impl LimbDivisor {
    /// The divisor `d >= 1`.
    #[inline(always)]
    fn new(d: u64) -> LimbDivisor {
        let shift = d.leading_zeros();
        let dn = d << shift;
        LimbDivisor {
            dn,
            shift,
            v: crate::asm::invert_limb(dn),
        }
    }

    /// The divisor `d >= 1` of a constant, its reciprocal by its definition.
    pub(super) const fn of_constant(d: u64) -> LimbDivisor {
        let shift = d.leading_zeros();
        let dn = d << shift;
        LimbDivisor {
            dn,
            shift,
            v: (u128::MAX / (dn as u128) - (1 << 64)) as u64,
        }
    }

    /// `(q, r)` with `u1 2^64 + u0 = q dn + r` and `r < dn`, for `u1 < dn` (algorithm 4). The
    /// estimate from the reciprocal is at most one too large or too small, and the second
    /// correction almost never runs.
    #[inline(always)]
    fn div_2by1(&self, u1: u64, u0: u64) -> (u64, u64) {
        let d = self.dn;
        debug_assert!(u1 < d);
        // `v u1 + u1 2^64 + u0 < 2^128` when `u1 < d`.
        let q = u128::from(self.v) * u128::from(u1) + (u128::from(u1) << 64 | u128::from(u0));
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

    /// `(floor(x / d), x mod d)`.
    #[inline(always)]
    pub(super) fn divrem_u128(&self, x: u128) -> (u128, u64) {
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

    /// `q = floor(a / d)` on limbs of the same length, `a` not empty; returns `a mod d`. As
    /// `crate::asm::divrem_1`, with the reciprocal at hand instead of one computed per call.
    pub(super) fn divrem(&self, q: &mut [u64], a: &[u64]) -> u64 {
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

/// Möller and Granlund's reciprocal of a normalized divisor of two limbs or more, from its
/// top two limbs `d1 >= B / 2` and `d0`: `v = floor((B^3 - 1) / (d1 B + d0)) - B`, which
/// lies below `B`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Reciprocal {
    d1: u64,
    d0: u64,
    v: u64,
}

impl Reciprocal {
    /// The reciprocal of `d1 B + d0`, for `d1 >= 2^63`: from the reciprocal of `d1` alone,
    /// which the division by one limb uses, corrected for `d0` (algorithm 6).
    pub(super) fn new(d1: u64, d0: u64) -> Reciprocal {
        debug_assert!(d1 >> 63 == 1, "{d1:#x} is not normalized");
        let mut v = crate::asm::invert_limb(d1);
        // `d1 (B + v) = B^2 - p` with `0 < p <= d1`; adding `d0 (B + v)` may pass `B^2`.
        let mut p = d1.wrapping_mul(v).wrapping_add(d0);
        if p < d0 {
            v = v.wrapping_sub(1);
            if p >= d1 {
                v = v.wrapping_sub(1);
                p = p.wrapping_sub(d1);
            }
            p = p.wrapping_sub(d1);
        }
        let t = u128::from(v) * u128::from(d0);
        let (t1, t0) = ((t >> 64) as u64, t as u64);
        let (sum, carry) = p.overflowing_add(t1);
        if carry {
            v = v.wrapping_sub(1);
            if sum > d1 || (sum == d1 && t0 >= d0) {
                v = v.wrapping_sub(1);
            }
        }
        Reciprocal { d1, d0, v }
    }

    /// The divisor `d1 B + d0`.
    #[inline]
    fn divisor(&self) -> u128 {
        u128::from(self.d1) << 64 | u128::from(self.d0)
    }

    /// `(q, r)`, the quotient and remainder of `u2 B^2 + u1 B + u0` by `d1 B + d0`, for
    /// `u2 B + u1 < d1 B + d0`, which puts `q` below `B` (algorithm 5). The candidate
    /// `q1 + 1` from the reciprocal is at most one too large or one too small, and the
    /// second correction almost never runs.
    #[inline]
    pub(super) fn div_3by2(&self, u2: u64, u1: u64, u0: u64) -> (u64, u128) {
        let d = self.divisor();
        debug_assert!((u128::from(u2) << 64 | u128::from(u1)) < d);
        // `(B + v) u2 + u1 < B^2` when `u2 B + u1 < d`.
        let q = u128::from(self.v) * u128::from(u2) + (u128::from(u2) << 64 | u128::from(u1));
        let (mut q1, q0) = ((q >> 64) as u64, q as u64);
        let r1 = u1.wrapping_sub(q1.wrapping_mul(self.d1));
        let t = u128::from(self.d0) * u128::from(q1);
        let mut r = (u128::from(r1) << 64 | u128::from(u0))
            .wrapping_sub(t)
            .wrapping_sub(d);
        q1 = q1.wrapping_add(1);
        if (r >> 64) as u64 >= q0 {
            q1 = q1.wrapping_sub(1);
            r = r.wrapping_add(d);
        }
        if r >= d {
            q1 += 1;
            r -= d;
        }
        (q1, r)
    }
}

/// `a` against `b`, of the same length, from the top limb down.
fn compare_same_len(a: &[u64], b: &[u64]) -> Ordering {
    debug_assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().rev().zip(b.iter().rev()) {
        if x != y {
            return x.cmp(y);
        }
    }
    Ordering::Equal
}

/// Subtracts `b` from `a` at its top limbs when they are at least `b`; whether it did,
/// the top limb of the quotient.
fn top_limb(a: &mut [u64], b: &[u64]) -> bool {
    let top = a.len() - b.len();
    let over = compare_same_len(&a[top..], b) != Ordering::Less;
    if over {
        crate::asm::sub_n_in(&mut a[top..], b);
    }
    over
}

/// Subtracts `b` from the limbs of `a`, with the borrow carried up; returns the borrow out
/// of the top.
fn sub_1(a: &mut [u64], b: u64) -> u64 {
    let mut borrow = b;
    for limb in a {
        if borrow == 0 {
            return 0;
        }
        let (difference, under) = limb.overflowing_sub(borrow);
        *limb = difference;
        borrow = u64::from(under);
    }
    borrow
}

/// `q = floor(n / d)` and `n mod d` in `n[..2]`, for the divisor `d` of two limbs that
/// `rec` holds and `n.len() >= 2`. `q` has `n.len() - 2` limbs; returns the top limb of
/// the quotient, 0 or 1.
pub(super) fn div_2(q: &mut [u64], n: &mut [u64], rec: &Reciprocal) -> bool {
    let nn = n.len();
    debug_assert!(nn >= 2 && q.len() == nn - 2);
    let d = rec.divisor();
    let mut r = u128::from(n[nn - 1]) << 64 | u128::from(n[nn - 2]);
    let over = r >= d;
    if over {
        r -= d;
    }
    for (q, &u0) in q.iter_mut().zip(&n[..nn - 2]).rev() {
        let (limb, rest) = rec.div_3by2((r >> 64) as u64, r as u64, u0);
        *q = limb;
        r = rest;
    }
    n[..2].copy_from_slice(&[r as u64, (r >> 64) as u64]);
    over
}

/// Knuth's algorithm D with Möller and Granlund's division of three limbs by two: `q =
/// floor(n / d)` and `n mod d` in `n[..dn]`, for a normalized divisor of `dn >= 3` limbs
/// whose top two limbs `rec` holds, and `n.len() >= dn`. `q` has `n.len() - dn` limbs;
/// returns the top limb of the quotient, 0 or 1. The limbs of `n` above `dn` are left
/// spent.
///
/// The partial remainder `n[i..=i + dn]` stays below `B d`. When its top two limbs equal
/// those of `d`, `(u2, u1) = (d1, d0)`, the quotient limb is `B - 1` exactly: with `w` the
/// remainder, `w - (B - 1) d = d - (B d - w)`, where `B d - w` is positive and below
/// `B^(dn - 1)`, since `w` and `B d` agree in their top two limbs, and `d >= B^dn / 2`.
fn div_schoolbook(q: &mut [u64], n: &mut [u64], d: &[u64], rec: &Reciprocal) -> bool {
    let (nn, dn) = (n.len(), d.len());
    debug_assert!(dn >= 3 && nn >= dn && q.len() == nn - dn);
    debug_assert!(d[dn - 1] == rec.d1 && d[dn - 2] == rec.d0);
    let over = top_limb(n, d);
    let (d1, d0) = (rec.d1, rec.d0);
    for i in (0..nn - dn).rev() {
        let (u2, u1, u0) = (n[i + dn], n[i + dn - 1], n[i + dn - 2]);
        q[i] = if u2 == d1 && u1 == d0 {
            #[cfg(test)]
            paths::count(&paths::FULL_LIMB);
            let borrow = crate::asm::submul_1(&mut n[i..i + dn], d, u64::MAX);
            debug_assert_eq!(borrow, u2);
            u64::MAX
        } else {
            let (mut limb, r) = rec.div_3by2(u2, u1, u0);
            // The top three limbs, less `limb (d1, d0)`, are `r`; the low `dn - 2` limbs
            // of the divisor, times `limb`, come off the rest, and their borrow off `r`.
            let borrow = crate::asm::submul_1(&mut n[i..i + dn - 2], &d[..dn - 2], limb);
            let (r, under) = r.overflowing_sub(u128::from(borrow));
            n[i + dn - 2] = r as u64;
            n[i + dn - 1] = (r >> 64) as u64;
            if under {
                #[cfg(test)]
                paths::count(&paths::ADD_BACK);
                // `limb` was one too large: add the divisor back, whose carry out of the
                // top cancels the borrow.
                limb -= 1;
                crate::asm::add_n_in(&mut n[i..i + dn], d);
            }
            limb
        };
    }
    over
}

/// The schoolbook for a divisor of two limbs or more.
fn div_small(q: &mut [u64], n: &mut [u64], d: &[u64], rec: &Reciprocal) -> bool {
    if d.len() == 2 {
        div_2(q, n, rec)
    } else {
        div_schoolbook(q, n, d, rec)
    }
}

/// `rp = ap bp` through `mul::mul`, for operands of any order of length, both non-empty.
pub(super) fn multiply(rp: &mut [u64], ap: &[u64], bp: &[u64], scratch: &mut [u64]) {
    if ap.len() >= bp.len() {
        mul::mul(rp, ap, bp, scratch);
    } else {
        mul::mul(rp, bp, ap, scratch);
    }
}

/// The scratch of [`mul::mul`] for operands of `a` and `b` limbs, in either order.
pub(super) fn multiply_scratch_len(a: usize, b: usize) -> usize {
    mul::mul_scratch_len(a.max(b), a.min(b))
}

/// Burnikel and Ziegler's division of `n`, of `2 dn` limbs whose top `dn` are below `2d`,
/// by a normalized `d`: `q = floor(n / d)`, of `dn` limbs and a top limb, 0 or 1, which
/// it returns; `n mod d` in `n[..dn]`.
fn div_balanced(
    q: &mut [u64],
    n: &mut [u64],
    d: &[u64],
    rec: &Reciprocal,
    scratch: &mut [u64],
) -> bool {
    let dn = d.len();
    debug_assert!(n.len() == 2 * dn && q.len() == dn);
    if dn < DC_THRESHOLD {
        return div_small(q, n, d, rec);
    }
    let over = top_limb(n, d);
    let lo = dn / 2;
    // The top `ceil(dn / 2)` limbs of the quotient, from the top `dn + ceil(dn / 2)` limbs
    // of `n`, then the bottom `floor(dn / 2)` from the rest of `n` and the remainder.
    let high = div_block(&mut q[lo..], &mut n[lo..], d, rec, scratch);
    let low = div_block(&mut q[..lo], &mut n[..dn + lo], d, rec, scratch);
    debug_assert!(!high && !low);
    over
}

/// `q = floor(w / d)` for `w` of `dn + k` limbs, `k = q.len() <= dn`, whose top `dn` are
/// below `d`, and `w mod d` in `w[..dn]`; returns the top limb of the quotient, which is 0.
///
/// Below [`DC_THRESHOLD`] limbs of quotient the schoolbook runs with the whole divisor.
/// Otherwise the top `2k` limbs of `w`, divided by the top `k` limbs of `d`, give an
/// estimate `qe` (by [`div_balanced`]), which is the quotient or exceeds it by 1 or 2
/// (Burnikel and Ziegler, lemma 2): the product of `qe` by the low `dn - k` limbs of `d`
/// comes off the remainder, and each excess turns it negative once more, until as many
/// additions of `d` bring it back.
fn div_block(
    q: &mut [u64],
    w: &mut [u64],
    d: &[u64],
    rec: &Reciprocal,
    scratch: &mut [u64],
) -> bool {
    let (dn, k) = (d.len(), q.len());
    debug_assert!(k <= dn && w.len() == dn + k);
    if k == dn {
        return div_balanced(q, w, d, rec, scratch);
    }
    if k < DC_THRESHOLD {
        return div_small(q, w, d, rec);
    }
    let mut over = div_balanced(q, &mut w[dn - k..], &d[dn - k..], rec, scratch);
    #[cfg(test)]
    if over {
        paths::count(&paths::TOP_LIMB);
    }
    let (low_d, (product, rest)) = (&d[..dn - k], scratch.split_at_mut(dn));
    multiply(product, q, low_d, rest);
    // The remainder less the product wraps below zero once for each borrow out of the top;
    // each addition of the divisor that carries out of the top undoes one. The value, at
    // least `-2d`, takes as many additions as the estimate's excess, at most 2.
    let mut borrow = crate::asm::sub_n_in(&mut w[..dn], product);
    if over {
        borrow += crate::asm::sub_n_in(&mut w[k..dn], low_d);
    }
    let mut excess = 0;
    while borrow > 0 {
        excess += 1;
        if super::raw::decrement(q) != 0 {
            debug_assert!(over);
            over = false;
        }
        borrow -= crate::asm::add_n_in(&mut w[..dn], d);
    }
    debug_assert!(excess <= 2, "an estimate {excess} too large");
    #[cfg(test)]
    match excess {
        1 => paths::count(&paths::ONE_OVER),
        2 => paths::count(&paths::TWO_OVER),
        _ => {}
    }
    over
}

/// The scratch of [`div_balanced`] for a divisor of `dn` limbs.
fn balanced_scratch_len(dn: usize) -> usize {
    if dn < DC_THRESHOLD {
        return 0;
    }
    block_scratch_len(dn, dn.div_ceil(2)).max(block_scratch_len(dn, dn / 2))
}

/// The scratch of [`div_block`] for a divisor of `dn` limbs and a quotient of `k`.
fn block_scratch_len(dn: usize, k: usize) -> usize {
    if k == dn {
        return balanced_scratch_len(dn);
    }
    if k < DC_THRESHOLD {
        return 0;
    }
    balanced_scratch_len(k).max(dn + multiply_scratch_len(k, dn - k))
}

/// The length of the first block of a quotient of `qn` limbs by a divisor of `dn`: the
/// blocks after it all have `dn` limbs.
fn first_block(qn: usize, dn: usize) -> usize {
    (qn - 1) % dn + 1
}

/// The scratch of [`div_normalized`] for `nn` limbs of numerator and `dn` of divisor.
fn normalized_scratch_len(nn: usize, dn: usize) -> usize {
    let qn = nn - dn;
    if dn < DC_THRESHOLD || qn < DC_THRESHOLD {
        return 0;
    }
    let first = block_scratch_len(dn, first_block(qn, dn));
    if qn > dn {
        first.max(balanced_scratch_len(dn))
    } else {
        first
    }
}

/// `q = floor(n / d)` and `n mod d` in `n[..dn]`, for a normalized divisor of `dn >= 2`
/// limbs and `n.len() >= dn`; `q` has `n.len() - dn` limbs, and the top limb of the
/// quotient, 0 or 1, is returned.
fn div_normalized(
    q: &mut [u64],
    n: &mut [u64],
    d: &[u64],
    rec: &Reciprocal,
    scratch: &mut [u64],
) -> bool {
    let (nn, dn) = (n.len(), d.len());
    let qn = nn - dn;
    if dn < DC_THRESHOLD || qn < DC_THRESHOLD {
        return div_small(q, n, d, rec);
    }
    let over = top_limb(n, d);
    let (mut top, mut k) = (qn, first_block(qn, dn));
    while top > 0 {
        let low = top - k;
        let carry = div_block(&mut q[low..top], &mut n[low..top + dn], d, rec, scratch);
        debug_assert!(!carry);
        (top, k) = (low, dn);
    }
    over
}

/// `a mod d`, for `a` of two limbs or more and `d >= 2^64`, handing `limb(i, q)` each limb
/// `q` of `floor(a / d)`, whose limbs `a.len() - 2` to 0 come in that order.
///
/// The division runs on `a 2^sh` and `d 2^sh`, with `sh` the shift that normalizes `d`, and
/// reads the first limb by limb, so it needs no copy of either (#517).
pub(super) fn div_by_wide(a: &[u64], d: u128, mut limb: impl FnMut(usize, u64)) -> u128 {
    let shift = d.leading_zeros();
    debug_assert!(a.len() >= 2 && shift < 64);
    let d = d << shift;
    let rec = Reciprocal::new((d >> 64) as u64, d as u64);
    let shifted = |high: u64, low: u64| (u128::from(high) << 64 | u128::from(low)) >> (64 - shift);
    // The top two limbs of `a 2^sh`, the first one what the shift takes out of `a`: below
    // `2^(64 + sh) <= 2^127`, and so below the divisor.
    let mut r = shifted(a[a.len() - 1], a[a.len() - 2]);
    for i in (0..a.len() - 1).rev() {
        let below = if i == 0 { 0 } else { a[i - 1] };
        let (q, rest) = rec.div_3by2((r >> 64) as u64, r as u64, shifted(a[i], below) as u64);
        limb(i, q);
        r = rest;
    }
    r >> shift
}

/// `(floor(x / y), x mod y)`, for `y != 0`, by what costs less on each processor (#517);
/// every way is exact.
///
/// The runtime's routine for `u128` runs one or two divisions of 128 bits by 64. Processors
/// with a fast divider ([`scalar::divides_fast`]) make each in 2 to 3 ns, less than anything
/// else, and a divisor of one limb takes them without the routine. On an i5-10300H the
/// routine takes 34 ns, against 16 for a divisor of one limb by its reciprocal, 7 to 14 for a
/// quotient below `2^24` by subtractions or a guess in `f64` ([`scalar::wide_quotient`]), and
/// 22 for the others by the reciprocal of two limbs. aarch64 has no such division, and the
/// routine takes longer the longer the quotient: on a Neoverse N2 from 7 ns to 25, where the
/// reciprocal of one limb takes 14.
///
/// [`scalar::divides_fast`]: crate::asm::scalar::divides_fast
/// [`scalar::wide_quotient`]: crate::asm::scalar::wide_quotient
#[inline]
pub(super) fn divrem_dwords(x: u128, y: u128) -> (u128, u128) {
    if y >> 64 != 0 {
        return divrem_by_dword(x, y);
    }
    let d = y as u64;
    let (q, r) = if x >> 64 == 0 {
        // A division of 64 bits, where the runtime's routine for `u128` adds a call.
        let x = x as u64;
        (u128::from(x / d), x % d)
    } else if let Some(divided) = crate::asm::divrem_dword_1(x, d) {
        divided
    } else if cfg!(target_arch = "x86_64")
        || (cfg!(target_arch = "aarch64") && quotient_bits(x, y) > 36)
    {
        LimbDivisor::new(d).divrem_u128(x)
    } else {
        let q = x / y;
        (q, (x - q * y) as u64)
    };
    (q, u128::from(r))
}

/// The bits of `floor(x / y)`, or one less, for `x >= y > 0`.
#[inline]
fn quotient_bits(x: u128, y: u128) -> u32 {
    y.leading_zeros() - x.leading_zeros()
}

/// [`divrem_dwords`] for `y >= 2^64`, out of line for its length.
#[inline(never)]
fn divrem_by_dword(x: u128, y: u128) -> (u128, u128) {
    if x < y {
        return (0, x);
    }
    if !cfg!(target_arch = "x86_64") || crate::asm::scalar::divides_fast() {
        let q = x / y;
        return (q, x - q * y);
    }
    if quotient_bits(x, y) < 24 {
        let (q, r) = crate::asm::scalar::wide_quotient(x, y);
        return (u128::from(q), r);
    }
    divrem_by_reciprocal(x, y)
}

/// [`divrem_dwords`] for `y >= 2^64`, by the reciprocal of `y`.
#[inline]
fn divrem_by_reciprocal(x: u128, y: u128) -> (u128, u128) {
    let mut quotient = 0;
    let r = div_by_wide(&[x as u64, (x >> 64) as u64], y, |_, q| quotient = q);
    (u128::from(quotient), r)
}

/// Limbs `from..from + out.len()` of `x 2^shift`, for `0 < shift < 64`, the limbs of `x`
/// past its end being zero.
fn shifted_limbs(out: &mut [u64], x: &[u64], from: usize, shift: u32) {
    debug_assert!(0 < shift && shift < 64);
    let limb = |i: usize| x.get(i).copied().unwrap_or(0);
    for (j, o) in out.iter_mut().enumerate() {
        let i = from + j;
        let below = if i == 0 {
            0
        } else {
            limb(i - 1) >> (64 - shift)
        };
        *o = limb(i) << shift | below;
    }
}

/// `q = floor(a / d)`, of one limb, and `r = a mod d`, for `a` and `d` of `dn >= 2` limbs
/// each and a divisor that needs a shift, which neither operand takes whole.
///
/// With `sh` the shift that normalizes `d`, `A = a 2^sh` and `D = d 2^sh`, the top three
/// limbs of `A`, `At = floor(A / B^(dn - 2))`, the top one shifted out of `a`, divided by
/// the top two of `D`, `Dt = floor(D / B^(dn - 2))`, give an estimate `qe` that is the
/// quotient or one more. Since `A / D < (At + 1) / Dt`, it is not below the quotient; and
/// `A - (qe - 1) D` exceeds `(At - qe Dt + Dt + 1 - qe) B^(dn - 2)`, which is positive, as
/// `qe < B <= Dt`: the top limb of `At` is below `2^sh`, below the top limb of `Dt`. Then
/// `a - qe d`, in `[-d, d)`, comes from one row of `submul_1` on a copy of `a` in `r`;
/// when it is negative, one addition of `d` makes it the remainder.
fn div_same_len(q: &mut [u64], r: &mut [u64], a: &[u64], d: &[u64]) {
    let dn = d.len();
    debug_assert!(is_same_len(a.len(), d) && q.len() == 1 && r.len() == dn);
    #[cfg(test)]
    paths::count(&paths::SAME_LEN);
    let shift = d[dn - 1].leading_zeros();
    let (mut at, mut dt) = ([0u64; 3], [0u64; 2]);
    shifted_limbs(&mut at, a, dn - 2, shift);
    shifted_limbs(&mut dt, d, dn - 2, shift);
    let over = div_2(q, &mut at, &Reciprocal::new(dt[1], dt[0]));
    debug_assert!(!over, "div_same_len: an estimate of two limbs");
    r.copy_from_slice(a);
    // The borrow out of the top is the limb that `a - qe d` lacks there: 0 when the
    // estimate is the quotient, 1 when it is one too large and the difference negative.
    let borrow = crate::asm::submul_1(r, d, q[0]);
    debug_assert!(borrow <= 1, "div_same_len: a remainder out of [-d, d)");
    if borrow != 0 {
        #[cfg(test)]
        paths::count(&paths::SAME_LEN_BACK);
        // The estimate was one too large: the remainder gains `d`, whose carry out of the
        // top cancels the borrow.
        let carry = crate::asm::add_n_in(r, d);
        debug_assert_eq!(carry, 1);
        q[0] -= 1;
    }
}

/// The limbs of work that [`div_qr`] takes for a numerator of `nn` limbs and the divisor
/// `d`: none for a divisor of one limb or two, or for a numerator as long as a divisor that
/// needs a shift; otherwise the numerator, shifted or copied, with a limb more, the divisor
/// after it, and the scratch of a division of `nn` limbs or of `nn + 1`, as the shift
/// turns out.
pub(super) fn div_qr_work_len(nn: usize, d: &[u64]) -> usize {
    if d.len() == 2 || is_same_len(nn, d) {
        0
    } else {
        div_qr_work_bound(nn, d.len())
    }
}

/// The limbs of work that [`div_qr`] takes for a numerator of `nn` limbs and any divisor of
/// `dn` limbs: at least [`div_qr_work_len`], for work sized before the divisor is known.
pub(super) fn div_qr_work_bound(nn: usize, dn: usize) -> usize {
    if dn == 1 {
        return 0;
    }
    let scratch = normalized_scratch_len(nn, dn).max(normalized_scratch_len(nn + 1, dn));
    (nn + 1) + dn + scratch
}

/// Whether a numerator of `nn` limbs by `d`, of two limbs or more, runs [`div_same_len`].
fn is_same_len(nn: usize, d: &[u64]) -> bool {
    let dn = d.len();
    nn == dn && dn >= 2 && d[dn - 1] >> 63 == 0
}

/// `q = floor(a / d)` and `r = a mod d`, for `a.len() >= d.len() >= 1`, the top limb of
/// `d` not zero, `q.len() == a.len() - d.len() + 1` and `r.len() == d.len()`, with
/// [`div_qr_work_len`] limbs of `work`. The top limbs of `q` and `r` may be zero.
///
/// The numerator and the divisor go into `work` one after the other, shifted when the
/// divisor needs it: the rows of the schoolbook then read the divisor at a fixed distance
/// from the limbs they write, whatever the addresses of the operands. A divisor of two limbs
/// runs [`div_by_wide`] instead, and a numerator as long as a divisor that needs a shift,
/// [`div_same_len`].
pub(super) fn div_qr(q: &mut [u64], r: &mut [u64], a: &[u64], d: &[u64], work: &mut [u64]) {
    let (nn, dn) = (a.len(), d.len());
    debug_assert!(nn >= dn && dn >= 1 && d[dn - 1] != 0);
    debug_assert!(q.len() == nn - dn + 1 && r.len() == dn);
    debug_assert!(work.len() >= div_qr_work_len(nn, d));
    if dn == 1 {
        r[0] = crate::asm::divrem_1(q, a, d[0]);
        return;
    }
    if dn == 2 {
        let d = u128::from(d[1]) << 64 | u128::from(d[0]);
        let rest = div_by_wide(a, d, |i, limb| q[i] = limb);
        r.copy_from_slice(&[rest as u64, (rest >> 64) as u64]);
        return;
    }
    if is_same_len(nn, d) {
        return div_same_len(q, r, a, d);
    }
    let (n, rest) = work.split_at_mut(nn + 1);
    let (dshift, scratch) = rest.split_at_mut(dn);
    let shift = d[dn - 1].leading_zeros();
    if shift == 0 {
        n[..nn].copy_from_slice(a);
        n[nn] = 0;
        dshift.copy_from_slice(d);
    } else {
        n[nn] = crate::asm::shl_bits(&mut n[..nn], a, shift);
        crate::asm::shl_bits(dshift, d, shift);
    }
    let rec = Reciprocal::new(dshift[dn - 1], dshift[dn - 2]);
    // Without a limb shifted out at the top, the division takes `nn` limbs and may give a
    // top limb of the quotient; with one, it takes `nn + 1`, whose top `dn` limbs are below
    // the shifted divisor, and the quotient fills `q`.
    let len = nn + usize::from(n[nn] != 0);
    let over = div_normalized(&mut q[..len - dn], &mut n[..len], dshift, &rec, scratch);
    if len == nn {
        q[nn - dn] = u64::from(over);
    } else {
        debug_assert!(!over);
    }
    if shift == 0 {
        r.copy_from_slice(&n[..dn]);
    } else {
        crate::asm::shr_bits(r, &n[..dn], shift);
    }
}

/// `q = a / b mod B^n`, `n = q.len()`, for odd `b` of one limb and `dinv = b^-1 mod B`: the
/// exact quotient when `b` divides `a[..n]`.
fn bdiv_1(q: &mut [u64], a: &[u64], b: u64, dinv: u64) {
    let mut borrow = 0u64;
    for (q, &a) in q.iter_mut().zip(a) {
        // The limb of `a`, less what the limbs below took from it, is `q b mod B`.
        let (t, under) = a.overflowing_sub(borrow);
        let limb = t.wrapping_mul(dinv);
        *q = limb;
        borrow = ((u128::from(limb) * u128::from(b)) >> 64) as u64 + u64::from(under);
    }
}

/// `q = a / d mod B^n`, `n = q.len() = a.len()`, for odd `d`, from the bottom up; `a` is
/// spent. Only the low `n` limbs of `d` enter.
fn bdiv_schoolbook(q: &mut [u64], a: &mut [u64], d: &[u64], dinv: u64) {
    let n = q.len();
    let d = &d[..d.len().min(n)];
    for i in 0..n {
        let limb = a[i].wrapping_mul(dinv);
        q[i] = limb;
        let end = (i + d.len()).min(n);
        let borrow = crate::asm::submul_1(&mut a[i..end], &d[..end - i], limb);
        sub_1(&mut a[end..], borrow);
    }
}

/// `q = a / d mod B^n`, `n = q.len() = a.len()`, for odd `d`: the bottom half of the
/// quotient, then `a` less that half times `d`, divided for the top half. `a` is spent.
fn bdiv(q: &mut [u64], a: &mut [u64], d: &[u64], dinv: u64, scratch: &mut [u64]) {
    let n = q.len();
    let d = &d[..d.len().min(n)];
    if n < BDIV_DC_THRESHOLD || d.len() < BDIV_DC_THRESHOLD {
        return bdiv_schoolbook(q, a, d, dinv);
    }
    let lo = n.div_ceil(2);
    bdiv(&mut q[..lo], &mut a[..lo], d, dinv, scratch);
    // Limbs `lo..n` of `q[..lo] d`, where only the low `n` limbs of `d` count.
    let len = lo + d.len();
    let (product, rest) = scratch.split_at_mut(len);
    multiply(product, &q[..lo], d, rest);
    let top = len.min(n);
    let borrow = crate::asm::sub_n_in(&mut a[lo..top], &product[lo..top]);
    sub_1(&mut a[top..], borrow);
    bdiv(&mut q[lo..], &mut a[lo..], d, dinv, scratch);
}

/// The scratch of [`bdiv`] for a quotient of `n` limbs and a divisor of `dn`.
fn bdiv_scratch_len(n: usize, dn: usize) -> usize {
    let dn = dn.min(n);
    if n < BDIV_DC_THRESHOLD || dn < BDIV_DC_THRESHOLD {
        return 0;
    }
    let lo = n.div_ceil(2);
    let own = lo + dn + multiply_scratch_len(lo, dn);
    own.max(bdiv_scratch_len(lo, dn))
        .max(bdiv_scratch_len(n - lo, dn))
}

/// The shape of an exact division of `a` by `d` once both lose the trailing zeros of `d`:
/// the limbs and bits of those zeros, the significant limbs of the shifted divisor, and the
/// limbs of the quotient.
struct ExactShape {
    zeros: usize,
    bits: u32,
    dn: usize,
    qn: usize,
}

impl ExactShape {
    /// The shape for `a` and `d`, the top limbs of both not zero.
    fn of(a: &[u64], d: &[u64]) -> ExactShape {
        let zeros = d.iter().position(|&limb| limb != 0).unwrap_or(0);
        let bits = d[zeros].trailing_zeros();
        // A shifted operand loses its top limb when the shift empties it.
        let shifted =
            |limbs: &[u64]| limbs.len() - usize::from(limbs[limbs.len() - 1] >> bits == 0);
        let (an, dn) = (shifted(&a[zeros..]), shifted(&d[zeros..]));
        // The quotient is below `B^(an - dn + 1)` for the shifted operands, and below
        // `B^(a.len() - d.len() + 1)` for the given ones, when `d` divides `a`.
        let qn = if an < dn {
            0
        } else {
            (an - dn + 1).min(a.len() - d.len() + 1)
        };
        ExactShape {
            zeros,
            bits,
            dn,
            qn,
        }
    }
}

/// The limbs of work that [`div_exact`] takes for `a` and `d`, with `a.len() >= d.len()`
/// and the top limbs of both not zero: the numerator and the divisor, shifted, and the
/// scratch.
pub(super) fn div_exact_work_len(a: &[u64], d: &[u64]) -> usize {
    let shape = ExactShape::of(a, d);
    (a.len() - shape.zeros) + (d.len() - shape.zeros) + bdiv_scratch_len(shape.qn, shape.dn)
}

/// `q = a / d`, for `d` dividing `a`, `a.len() >= d.len() >= 1`, the top limbs of both not
/// zero and `q.len() == a.len() - d.len() + 1`, with [`div_exact_work_len`] limbs of
/// `work`. When `d` does not divide `a`, `q` is `a / d` modulo a power of `B`, after both
/// lose the trailing zeros of `d`: no panic, but no meaning either.
pub(super) fn div_exact(q: &mut [u64], a: &[u64], d: &[u64], work: &mut [u64]) {
    let (an, dn) = (a.len(), d.len());
    debug_assert!(an >= dn && dn >= 1 && a[an - 1] != 0 && d[dn - 1] != 0);
    debug_assert!(q.len() == an - dn + 1 && work.len() >= div_exact_work_len(a, d));
    // `d = d' 2^(64 zeros + bits)`, with `d'` odd; `a` loses as many zeros.
    let shape = ExactShape::of(a, d);
    let (a, d) = (&a[shape.zeros..], &d[shape.zeros..]);
    let (aw, rest) = work.split_at_mut(a.len());
    let (dw, scratch) = rest.split_at_mut(d.len());
    let d = if shape.bits == 0 {
        aw.copy_from_slice(a);
        d
    } else {
        crate::asm::shr_bits(aw, a, shape.bits);
        crate::asm::shr_bits(dw, d, shape.bits);
        &dw[..shape.dn]
    };
    q.fill(0);
    let qn = shape.qn;
    if qn == 0 {
        return;
    }
    let a = aw;
    let dinv = super::ntt::inverse_mod_2_64(d[0]);
    if d.len() == 1 {
        bdiv_1(&mut q[..qn], &a[..qn], d[0], dinv);
    } else {
        bdiv(&mut q[..qn], &mut a[..qn], d, dinv, scratch);
    }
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

        fn limbs(&mut self, n: usize) -> Vec<u64> {
            (0..n).map(|_| self.next()).collect()
        }

        /// `n` limbs of runs of ones and of zeros, of 1 to 256 bits each: such operands
        /// reach the rare corrections of a division far more often than uniform limbs.
        fn runs(&mut self, n: usize) -> Vec<u64> {
            let mut limbs = vec![0u64; n];
            let (bits, mut i) = (64 * n, 0);
            let mut ones = self.next() & 1 == 1;
            while i < bits {
                let end = (i + 1 + (self.next() % 256) as usize).min(bits);
                if ones {
                    for bit in i..end {
                        limbs[bit / 64] |= 1 << (bit % 64);
                    }
                }
                (i, ones) = (end, !ones);
            }
            limbs
        }

        /// `n` limbs, of runs or uniform, the top one not zero.
        fn operand(&mut self, n: usize, runs: bool) -> Vec<u64> {
            let mut limbs = if runs { self.runs(n) } else { self.limbs(n) };
            if limbs[n - 1] == 0 {
                limbs[n - 1] = 1 + self.next() % 7;
            }
            limbs
        }
    }

    /// The value of a counter of [`paths`].
    fn counted(counter: &'static std::thread::LocalKey<core::cell::Cell<usize>>) -> usize {
        counter.with(core::cell::Cell::get)
    }

    /// `a b`, of `a.len() + b.len()` limbs, by the products of the engine.
    fn product(a: &[u64], b: &[u64]) -> Vec<u64> {
        let mut rp = vec![0; a.len() + b.len()];
        let mut scratch = vec![0; multiply_scratch_len(a.len(), b.len())];
        multiply(&mut rp, a, b, &mut scratch);
        rp
    }

    /// `(floor(a / d), a mod d)` by [`div_qr`], with a guard limb after the exact work.
    fn divide(a: &[u64], d: &[u64]) -> (Vec<u64>, Vec<u64>) {
        let (nn, dn) = (a.len(), d.len());
        let (mut q, mut r) = (vec![0; nn - dn + 1], vec![0; dn]);
        let len = div_qr_work_len(nn, d);
        let mut work = vec![0xbeef; len + 1];
        div_qr(&mut q, &mut r, a, d, &mut work[..len]);
        assert_eq!(work[len], 0xbeef, "a write past the work");
        (q, r)
    }

    /// Divides `a` by `d` and proves the result: `a = q d + r` with `r < d` leaves one
    /// quotient and one remainder. The product runs `mul::mul`, which its own tests check
    /// against the schoolbook of `asm`.
    fn check(a: &[u64], d: &[u64]) -> (Vec<u64>, Vec<u64>) {
        let (q, r) = divide(a, d);
        let dn = d.len();
        assert_eq!(
            compare_same_len(&r, d),
            Ordering::Less,
            "{} by {dn} limbs: the remainder is not below the divisor",
            a.len()
        );
        let mut back = product(&q, d);
        if crate::asm::add_n_in(&mut back[..dn], &r) != 0 {
            assert_eq!(super::super::raw::increment(&mut back[dn..]), 0);
        }
        let mut wide_a = a.to_vec();
        wide_a.resize(back.len(), 0);
        assert!(
            back == wide_a,
            "{} by {dn} limbs: q d + r is not a",
            a.len()
        );
        (q, r)
    }

    /// Whether `v = floor((B^3 - 1) / d) - B` for `d = d1 B + d0`: `(B + v) d <= B^3 - 1 <
    /// (B + v + 1) d`.
    fn is_reciprocal(d1: u64, d0: u64, v: u64) -> bool {
        let mut below = [0u64; 4];
        crate::asm::scalar::mul_basecase(&mut below, &[v, 1], &[d0, d1]);
        let mut above = below;
        if crate::asm::scalar::add_n_in(&mut above[..2], &[d0, d1]) != 0 {
            super::super::raw::increment(&mut above[2..]);
        }
        below[3] == 0 && above[3] != 0
    }

    /// Normalized top limbs for the tests of the reciprocal: the extremes, and random ones.
    fn top_pairs() -> Vec<(u64, u64)> {
        let mut rng = SplitMix64(0x300);
        let ends = [1u64 << 63, (1 << 63) + 1, u64::MAX - 1, u64::MAX];
        let tops: Vec<u64> = ends
            .into_iter()
            .chain((0..8).map(|_| rng.next() | 1 << 63))
            .collect();
        let mut pairs = Vec::new();
        for d1 in tops {
            for d0 in [0, 1, u64::MAX, d1, rng.next()] {
                pairs.push((d1, d0));
            }
        }
        pairs
    }

    #[test]
    fn every_way_to_divide_two_limbs_matches_u128() {
        // The processor picks one of the ways, so each is checked on its own: at every length
        // of both operands, on runs of ones and zeros, at the ends of each length, and next to
        // the multiples of the divisor.
        let mut rng = SplitMix64(0x517);
        let draws = if cfg!(miri) { 1 } else { 12 };
        for xb in 1..=128u32 {
            for yb in (1..=128u32).filter(|yb| !cfg!(miri) || (xb + yb) % 13 == 0) {
                for draw in 0..draws {
                    let mut of = |bits: u32| {
                        let top = 1u128 << (bits - 1);
                        match rng.next() % 6 {
                            0 => top,
                            1 => top | (top - 1),
                            _ => {
                                let limbs = rng.runs(2);
                                let x = u128::from(limbs[1]) << 64 | u128::from(limbs[0]);
                                x >> (128 - bits) | top
                            }
                        }
                    };
                    let (x, y) = (of(xb), of(yb));
                    let x = match draw % 4 {
                        0 | 1 => x,
                        2 => x - x % y,
                        _ => (x - x % y).wrapping_sub(1),
                    };
                    let want = (x / y, x % y);
                    assert_eq!(divrem_dwords(x, y), want, "{x:#x} by {y:#x}");
                    if y >> 64 == 0 {
                        let (q, r) = LimbDivisor::new(y as u64).divrem_u128(x);
                        assert_eq!((q, u128::from(r)), want, "{x:#x} by {y:#x}");
                        continue;
                    }
                    assert_eq!(divrem_by_reciprocal(x, y), want, "{x:#x} by {y:#x}");
                    if x >= y {
                        let (q, r) = crate::asm::scalar::wide_quotient(x, y);
                        assert_eq!((u128::from(q), r), want, "{x:#x} by {y:#x}");
                    }
                }
            }
        }
    }

    #[test]
    fn the_reciprocal_is_its_definition() {
        let mut rng = SplitMix64(0x301);
        let cases = if cfg!(miri) { 16 } else { 100_000 };
        // Pairs whose second correction meets the equality `(p, t0) = (d1, d0)` of
        // algorithm 6, which random pairs reach once in about `2^64`: found by a search
        // that solved for `d0` the equation of that case, for random `d1`.
        let equal = [
            (0x8000_004b_cf34_9988, 0xa0f5_8aca_12ff_fede),
            (0x8000_0004_f87e_9d19, 0xaa54_edb0_e322_fa51),
            (0x8000_0006_58e2_f1dd, 0x9300_47b7_79ac_b741),
            (0x84a3_6f5f_db1b_ab39, 0xb85c_2b62_626b_0a4a),
            (0x8384_09e3_19dc_e9bc, 0xaa1c_cb8b_d3bd_0eda),
            (0x8000_006f_8d4a_74bf, 0xa8c3_f75a_2516_6ea1),
        ];
        let pairs = top_pairs()
            .into_iter()
            .chain(equal)
            .chain((0..cases).map(|_| (rng.next() | 1 << 63, rng.next())));
        for (d1, d0) in pairs {
            let rec = Reciprocal::new(d1, d0);
            assert!(
                is_reciprocal(d1, d0, rec.v),
                "({d1:#x}, {d0:#x}): {:#x}",
                rec.v
            );
        }
    }

    #[test]
    fn three_limbs_divide_by_two_as_their_definition() {
        let mut rng = SplitMix64(0x302);
        let draws = if cfg!(miri) { 2 } else { 2_000 };
        for (d1, d0) in top_pairs() {
            let rec = Reciprocal::new(d1, d0);
            let d = rec.divisor();
            // The top two limbs of the numerator below the divisor: their extremes, and
            // random ones.
            let mut tops = vec![0, d - 1, d >> 1, 1u128 << 64];
            tops.extend(
                (0..draws).map(|_| (u128::from(rng.next()) << 64 | u128::from(rng.next())) % d),
            );
            for top in tops {
                let (u2, u1) = ((top >> 64) as u64, top as u64);
                for u0 in [0, u64::MAX, rng.next()] {
                    let (q, r) = rec.div_3by2(u2, u1, u0);
                    assert!(r < d);
                    // `q d + r`, of three limbs, is the numerator.
                    let mut back = [0u64; 3];
                    crate::asm::scalar::mul_basecase(&mut back, &[d0, d1], &[q]);
                    let carry =
                        crate::asm::scalar::add_n_in(&mut back[..2], &[r as u64, (r >> 64) as u64]);
                    back[2] = back[2].wrapping_add(carry);
                    assert_eq!(
                        back,
                        [u0, u1, u2],
                        "({u2:#x}, {u1:#x}, {u0:#x}) by ({d1:#x}, {d0:#x})"
                    );
                }
            }
        }
    }

    #[test]
    fn the_schoolbook_adds_the_divisor_back() {
        // `B^3` by `2^63 B^2 + 1`: the top limbs give the estimate 2, one too large.
        let before = counted(&paths::ADD_BACK);
        let (q, r) = check(&[0, 0, 0, 1], &[1, 0, 1 << 63]);
        assert_eq!(counted(&paths::ADD_BACK), before + 1);
        assert_eq!(q, [1, 0]);
        assert_eq!(r, [u64::MAX, u64::MAX, (1 << 63) - 1]);
    }

    #[test]
    fn the_schoolbook_takes_a_full_limb_when_the_top_limbs_match() {
        // `2^63 B^3 + 5 B^2` by `2^63 B^2 + 5 B + 1`: the top two limbs of the numerator
        // are those of the divisor, and the quotient is `B - 1`.
        let before = counted(&paths::FULL_LIMB);
        let (q, r) = check(&[0, 0, 5, 1 << 63], &[1, 5, 1 << 63]);
        assert_eq!(counted(&paths::FULL_LIMB), before + 1);
        assert_eq!(q, [u64::MAX, 0]);
        assert_eq!(r, [1, 4, 1 << 63]);
    }

    /// A divisor of `2k` limbs whose top `k` limbs are `B^k / 2` and whose low `k` are all
    /// ones: the estimates of Burnikel and Ziegler, from the top limbs alone, are then as
    /// far above the quotient as they can be.
    fn steep_divisor(k: usize) -> Vec<u64> {
        let mut d = vec![u64::MAX; k];
        d.extend(core::iter::repeat_n(0, k - 1));
        d.push(1 << 63);
        d
    }

    #[test]
    fn burnikel_ziegler_corrects_an_estimate_two_too_large() {
        // The top `2k` limbs `(B^k - 1) B^k / 2`, over the zeros: the estimate `B^k - 1`
        // of the first block exceeds its quotient `B^k - 3` by 2.
        let k = DC_THRESHOLD;
        let mut a = vec![0u64; 3 * k - 1];
        a.push(1 << 63);
        a.extend(core::iter::repeat_n(u64::MAX, k - 1));
        a.push((1 << 63) - 1);
        let before = counted(&paths::TWO_OVER);
        check(&a, &steep_divisor(k));
        assert!(counted(&paths::TWO_OVER) > before);
    }

    #[test]
    fn burnikel_ziegler_corrects_an_estimate_one_too_large() {
        // The top `2k` limbs `B^(2k) / 4`: the estimate `B^k / 2` exceeds the quotient by 1.
        let k = DC_THRESHOLD;
        let mut a = vec![0u64; 4 * k - 1];
        a.push(1 << 62);
        let before = counted(&paths::ONE_OVER);
        check(&a, &steep_divisor(k));
        assert!(counted(&paths::ONE_OVER) > before);
    }

    #[test]
    fn burnikel_ziegler_takes_a_top_limb_when_the_top_limbs_match() {
        // A numerator whose top `dn` limbs are `d - 1`: the first block divides limbs whose
        // top `ceil(dn / 2)` equal those of the divisor, so the estimate from them has a top
        // limb, which its corrections take away.
        let mut rng = SplitMix64(0x307);
        let lengths: &[usize] = if cfg!(miri) {
            &[2 * DC_THRESHOLD]
        } else {
            &[
                2 * DC_THRESHOLD,
                2 * DC_THRESHOLD + 1,
                3 * DC_THRESHOLD,
                4 * DC_THRESHOLD + 5,
            ]
        };
        let before = counted(&paths::TOP_LIMB);
        for &dn in lengths {
            let mut d = rng.limbs(dn);
            d[dn - 1] |= 1 << 63;
            d[0] |= 1;
            let mut a = rng.limbs(dn);
            a.push(d[0] - 1);
            a.extend_from_slice(&d[1..]);
            check(&a, &d);
            // The same with a shift, and a quotient of one block more.
            let mut shifted = d.clone();
            shifted[dn - 1] >>= 3;
            check(&a, &shifted);
            let mut longer = rng.limbs(dn);
            longer.extend_from_slice(&a);
            check(&longer, &d);
        }
        assert!(counted(&paths::TOP_LIMB) > before);
    }

    #[test]
    fn divisors_of_two_limbs_need_no_work() {
        // Every shift, the ends of the range of the divisor, and numerators at both sides of
        // its multiples: `q d - 1`, `q d` and `q d + d - 1`, with the largest `q` too.
        let mut rng = SplitMix64(0x517);
        let mut divisors = vec![[0, 1], [1, 1], [u64::MAX, 1], [0, 1 << 63], [u64::MAX; 2]];
        for shift in 0..64 {
            divisors.push([rng.next(), (rng.next() | 1 << 63) >> shift]);
        }
        let lengths: &[usize] = if cfg!(miri) {
            &[1, 3]
        } else {
            &[1, 2, 3, 4, 5, 9, 40]
        };
        for d in &divisors {
            assert_eq!(div_qr_work_len(40, d), 0);
            for &qn in lengths {
                check(&rng.runs(qn + 1), d);
                for q in [rng.limbs(qn), vec![u64::MAX; qn]] {
                    // `q d` and `q d + d - 1`, below `B^(qn + 2)`, and `q d - 1`.
                    let exact = product(&q, d);
                    let (mut below, mut above, mut last) = (exact.clone(), exact.clone(), *d);
                    sub_1(&mut last, 1);
                    if crate::asm::add_n_in(&mut above[..2], &last) != 0 {
                        assert_eq!(super::super::raw::increment(&mut above[2..]), 0);
                    }
                    assert_eq!(sub_1(&mut below, 1), 0);
                    assert_eq!(check(&exact, d).1, [0, 0]);
                    assert_eq!(check(&above, d).1, last);
                    assert_eq!(check(&below, d).1, last);
                }
            }
        }
    }

    #[test]
    fn numerators_as_long_as_the_divisor_take_no_shifts() {
        // Numerators of as many limbs as the divisor, and of one limb more, which take the
        // schoolbook, by divisors that need a shift of 1 to 63 bits and by normalized ones;
        // and `a = (q + 1) d - 1`, whose remainder `d - 1`, added to `q d`, makes the
        // estimate one too large whenever the low limbs of `d` are not all zero.
        let mut rng = SplitMix64(0x308);
        let divisors: &[usize] = if cfg!(miri) {
            &[2, 3, 33]
        } else {
            &[2, 3, 4, 7, 8, 9, 16, 33, 63, 64, 65, 100, 257, 1000]
        };
        let (same, back) = (counted(&paths::SAME_LEN), counted(&paths::SAME_LEN_BACK));
        for &dn in divisors {
            for (runs, normalized) in [(false, false), (true, false), (false, true)] {
                let mut d = rng.operand(dn, runs);
                let top = d[dn - 1] | 1 << 63;
                d[dn - 1] = if normalized {
                    top
                } else {
                    top >> (1 + rng.next() % 63)
                };
                check(&rng.operand(dn, runs), &d);
                check(&rng.operand(dn + 1, runs), &d);
                // `q` below `2^(s - 1)`, for the shift `s` of `d`, keeps `(q + 1) d` below
                // `B^dn`.
                let s = d[dn - 1].leading_zeros();
                if s > 0 {
                    let q = rng.next().checked_shr(65 - s).unwrap_or(0).max(1);
                    let mut a = vec![0u64; dn + 1];
                    a[dn] = crate::asm::mul_1(&mut a[..dn], &d, q + 1);
                    super::super::raw::decrement(&mut a);
                    assert_eq!(a[dn], 0);
                    let (q2, r2) = check(&a[..dn], &d);
                    let mut d_less = d.clone();
                    super::super::raw::decrement(&mut d_less);
                    assert_eq!((q2, r2), (vec![q], d_less));
                }
            }
        }
        assert!(counted(&paths::SAME_LEN) > same);
        assert!(counted(&paths::SAME_LEN_BACK) > back);
    }

    /// The divisor and quotient lengths of the tests: around the thresholds and the
    /// lengths where the recursion halves them.
    fn lengths() -> (Vec<usize>, Vec<usize>) {
        if cfg!(miri) {
            return (vec![1, 2, 3, 5, 49], vec![1, 2, 7, 50]);
        }
        let t = DC_THRESHOLD;
        let divisors = vec![
            1,
            2,
            3,
            4,
            5,
            8,
            17,
            t - 1,
            t,
            t + 1,
            64,
            2 * t - 1,
            2 * t,
            2 * t + 1,
            130,
            200,
            4 * t + 3,
        ];
        let quotients = vec![
            1,
            2,
            3,
            10,
            t - 1,
            t,
            t + 1,
            2 * t - 1,
            2 * t,
            100,
            250,
            600,
        ];
        (divisors, quotients)
    }

    #[test]
    fn divisions_prove_themselves_at_every_shape() {
        let mut rng = SplitMix64(0x303);
        let (divisors, quotients) = lengths();
        for &dn in &divisors {
            for &qn in &quotients {
                for runs in [false, true] {
                    let d = rng.operand(dn, runs);
                    let a = rng.operand(dn + qn - 1, runs);
                    check(&a, &d);
                    // A normalized divisor, which skips the shifts.
                    let mut top = d.clone();
                    top[dn - 1] |= 1 << 63;
                    check(&a, &top);
                    // `a = q d + r` for a chosen `q`, and the extreme remainders.
                    let q = rng.operand(qn, runs);
                    let qd = product(&q, &d);
                    let (q2, r2) = check(&qd, &d);
                    assert!(q2[..qn] == q[..] && q2[qn..].iter().all(|&x| x == 0));
                    assert!(r2.iter().all(|&x| x == 0));
                    let mut last = qd.clone();
                    if crate::asm::add_n_in(&mut last[..dn], &d) != 0 {
                        super::super::raw::increment(&mut last[dn..]);
                    }
                    super::super::raw::decrement(&mut last);
                    let below = last.iter().rposition(|&x| x != 0).map_or(0, |i| i + 1);
                    check(&last[..below.max(dn)], &d);
                }
            }
        }
        // Operands of runs make every rare path of the schoolbook and of the recursion
        // appear among these shapes.
        assert!(counted(&paths::ADD_BACK) > 0);
        if !cfg!(miri) {
            assert!(counted(&paths::ONE_OVER) > 0);
        }
    }

    #[test]
    fn divisions_size_their_work_at_every_length_past_the_threshold() {
        // Every quotient length to three times the divisor's, for divisors at the
        // threshold and at twice it: each length changes the first block.
        if cfg!(miri) {
            return;
        }
        let mut rng = SplitMix64(0x304);
        for dn in [
            DC_THRESHOLD,
            DC_THRESHOLD + 1,
            2 * DC_THRESHOLD,
            2 * DC_THRESHOLD + 1,
        ] {
            let d = rng.operand(dn, true);
            for qn in 1..=3 * dn {
                let a = rng.operand(dn + qn - 1, false);
                check(&a, &d);
            }
        }
    }

    /// `a / d` by [`div_exact`], with a guard limb after the exact work.
    fn divide_exactly(a: &[u64], d: &[u64]) -> Vec<u64> {
        let mut q = vec![0; a.len() - d.len() + 1];
        let len = div_exact_work_len(a, d);
        let mut work = vec![0xbeef; len + 1];
        div_exact(&mut q, a, d, &mut work[..len]);
        assert_eq!(work[len], 0xbeef, "a write past the work");
        q
    }

    /// `q d` without its trailing zero limbs, divided exactly by `d`, is `q`.
    fn check_exact(q: &[u64], d: &[u64]) {
        let mut a = product(q, d);
        a.truncate(a.iter().rposition(|&x| x != 0).map_or(0, |i| i + 1));
        let quotient = divide_exactly(&a, d);
        let qn = q.iter().rposition(|&x| x != 0).map_or(0, |i| i + 1);
        assert!(
            quotient[..qn] == q[..qn] && quotient[qn..].iter().all(|&x| x == 0),
            "{} by {} limbs",
            a.len(),
            d.len()
        );
    }

    #[test]
    fn exact_divisions_recover_their_quotients() {
        let mut rng = SplitMix64(0x305);
        let (divisors, quotients) = lengths();
        for &dn in &divisors {
            for &qn in &quotients {
                for runs in [false, true] {
                    let (q, d) = (rng.operand(qn, runs), rng.operand(dn, runs));
                    check_exact(&q, &d);
                    // Even divisors: a few zero bits, and whole zero limbs below them.
                    let mut even = d.clone();
                    even[0] &= !0xff;
                    if even.iter().all(|&x| x == 0) {
                        even[0] = 0x100;
                    }
                    check_exact(&q, &even);
                    let mut shifted = vec![0; 2];
                    shifted.extend_from_slice(&even);
                    check_exact(&q, &shifted);
                }
            }
        }
    }

    #[test]
    fn exact_divisions_split_their_quotients_past_the_threshold() {
        // Quotients and divisors around the threshold, where the halves begin, and at
        // twice and three times it, where each half splits again or not.
        let mut rng = SplitMix64(0x306);
        let t = BDIV_DC_THRESHOLD;
        let shapes = [
            (t - 1, t),
            (t, t),
            (t + 1, t),
            (t, t - 1),
            (2 * t + 3, t),
            (t, 2 * t),
            (3 * t, t + 7),
            (2 * t, 2 * t),
        ];
        for (qn, dn) in shapes {
            for runs in [false, true] {
                let (q, d) = (rng.operand(qn, runs), rng.operand(dn, runs));
                check_exact(&q, &d);
                let mut even = d.clone();
                even[0] &= !1;
                if even.iter().all(|&x| x == 0) {
                    even[0] = 2;
                }
                check_exact(&q, &even);
            }
        }
    }

    #[test]
    fn the_shift_of_an_exact_division_may_empty_the_divisors_top_limb() {
        // `5 B (B + 2)` by `B + 2`: after the shift by one bit the divisor has one limb,
        // and the quotient still fits the two limbs of the given lengths.
        check_exact(&[0, 5], &[2, 1]);
        check_exact(&[u64::MAX, u64::MAX], &[2, 1]);
        check_exact(&[3, 0, 9], &[0, 0, 4, 1]);
    }
}
