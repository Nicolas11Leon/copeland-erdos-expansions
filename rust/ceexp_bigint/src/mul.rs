//! Products of natural numbers in limbs, for the integer engine (ADR-0011, #297, #298).
//!
//! The operands are little-endian `u64` limbs, and their top limbs may be zero. A square
//! of one or two limbs runs inline, in `u128` arithmetic, as products below `2^128` do
//! before they reach this module. A product whose shorter operand has fewer than
//! [`KARATSUBA_MUL_THRESHOLD`] limbs runs the basecase of `asm`, and a square of
//! fewer than [`KARATSUBA_SQR_THRESHOLD`] limbs its square basecase. Above, Karatsuba's
//! method splits the operands at `h = ceil(n / 2)` limbs, where `n` is the length of the
//! longer one, and makes three products of about half the size instead of four. With
//! `B = 2^(64 h)`, `a = a1 B + a0` and `b = b1 B + b0`:
//!
//! ```text
//! a b = v0 + (v0 + vinf - vm1) B + vinf B^2
//! v0 = a0 b0,  vinf = a1 b1,  vm1 = (a0 - a1) (b0 - b1)
//! ```
//!
//! `vm1` is the product of `|a0 - a1|` and `|b0 - b1|`, which fit `h` limbs, and its sign
//! is kept apart. `v0` and `vinf` are computed in their places in the result, and the
//! middle term is added over them there. In blocks of `h` limbs, with `v0 = V0H B + V0L`,
//! `vinf = VIH B + VIL` and `W = V0H + VIL`:
//!
//! ```text
//! a b = V0L + (V0L + W) B + (W + VIH) B^2 + VIH B^3 - vm1 B
//! ```
//!
//! so a level needs `2h` limbs of scratch besides the result, for `vm1`. From
//! [`TOOM3_MUL_THRESHOLD`] limbs in the shorter operand, and [`TOOM3_SQR_THRESHOLD`] for
//! squares, Toom-Cook in three parts takes over (the module `toom`): five products of about
//! a third of the size, `toom33`, or four when the longer operand has from 1.5 to 2 times
//! as many limbs, `toom32`. Larger products go by number-theoretic transforms (the module
//! `ntt`), where `ntt::points_if_faster` finds them faster: the transforms cost about the
//! same throughout a band of sizes that takes the same number of points, a power of 2, so the
//! crossing with Toom-3 falls at a different place in each band. A product whose shorter operand has at
//! most `ceil(n / 2)` limbs runs by blocks of that length. Each product takes one scratch
//! slice of [`mul_scratch_len`] or [`sqr_scratch_len`] limbs, which the recursion divides
//! among its levels: nothing is allocated inside it.

use core::cmp::Ordering;

use super::raw::{decrement, increment};
use super::{ntt, toom};
use crate::tune::tuned;

/// From this many limbs in the shorter operand on, a product runs Karatsuba's method: 24
/// on aarch64 and 32 elsewhere, as the calibration of #309 measured.
pub(super) const KARATSUBA_MUL_THRESHOLD: usize = tuned(
    option_env!("CEEXP_TUNE_KARATSUBA_MUL"),
    if cfg!(target_arch = "aarch64") {
        24
    } else {
        32
    },
    8,
    512,
);
/// From this many limbs on, a square runs Karatsuba's method.
pub(super) const KARATSUBA_SQR_THRESHOLD: usize =
    tuned(option_env!("CEEXP_TUNE_KARATSUBA_SQR"), 48, 8, 512);
/// From this many limbs in the shorter operand on, a product runs Toom-Cook in three
/// parts (`toom33`, or `toom32` when the longer operand has `1.5` to `2` times as many).
pub(super) const TOOM3_MUL_THRESHOLD: usize =
    tuned(option_env!("CEEXP_TUNE_TOOM3_MUL"), 128, 16, 1024);
/// From this many limbs on, a square runs Toom-Cook in three parts.
pub(super) const TOOM3_SQR_THRESHOLD: usize =
    tuned(option_env!("CEEXP_TUNE_TOOM3_SQR"), 160, 16, 1024);

// Toom-3 takes over from Karatsuba's method, which then has a band of sizes of its own.
const _: () = assert!(KARATSUBA_MUL_THRESHOLD < TOOM3_MUL_THRESHOLD);
const _: () = assert!(KARATSUBA_SQR_THRESHOLD < TOOM3_SQR_THRESHOLD);

/// The scratch, in limbs, that [`mul`] needs for operands of `an >= bn` limbs. It grows
/// with `an` for a fixed `bn`, and is largest for `bn = an` among the `bn <= an`.
pub(super) fn mul_scratch_len(an: usize, bn: usize) -> usize {
    debug_assert!(an >= bn);
    if bn < KARATSUBA_MUL_THRESHOLD {
        return 0;
    }
    if bn <= an.div_ceil(2) {
        // The product of one block, then the products of the blocks; and never less than
        // the longest product not by blocks, `2 bn - 2` by `bn`, so that the length grows
        // with `an`.
        return (2 * bn + mul_scratch_len(bn, bn)).max(mul_scratch_len(2 * bn - 2, bn));
    }
    if bn < TOOM3_MUL_THRESHOLD {
        // `vm1`, then the three products, of which `v0` and `vm1` are the largest.
        let h = an.div_ceil(2);
        2 * h + mul_scratch_len(h, h)
    } else if ntt::possible(an + bn, false) {
        // Whichever method `ntt::points_if_faster` chooses, which may depend on the threads.
        toom_scratch_len(an).max(ntt::mul_scratch_len(an, bn))
    } else {
        toom_scratch_len(an)
    }
}

/// The scratch of `toom33` and `toom32` for a longer operand of `an` limbs: four buffers of
/// `2k + 2` limbs, for `k = ceil(an / 3)`, then the products of `k + 1` limbs. `toom32`
/// uses three of the buffers; it takes the length of four so that the length grows with
/// `an` from one method to the other.
pub(super) fn toom_scratch_len(an: usize) -> usize {
    let k = an.div_ceil(3);
    4 * (2 * k + 2) + mul_scratch_len(k + 1, k + 1)
}

/// The scratch, in limbs, that [`sqr`] needs for an operand of `n` limbs. It grows with
/// `n`.
pub(super) fn sqr_scratch_len(n: usize) -> usize {
    if n < KARATSUBA_SQR_THRESHOLD {
        0
    } else if n < TOOM3_SQR_THRESHOLD {
        let h = n.div_ceil(2);
        2 * h + sqr_scratch_len(h)
    } else if ntt::possible(2 * n, true) {
        toom_sqr_scratch_len(n).max(ntt::sqr_scratch_len(n))
    } else {
        toom_sqr_scratch_len(n)
    }
}

/// The scratch of `sqr_toom3` for an operand of `n` limbs: four buffers of `2k + 2` limbs,
/// for `k = ceil(n / 3)`, then the squares of `k + 1` limbs.
pub(super) fn toom_sqr_scratch_len(n: usize) -> usize {
    let k = n.div_ceil(3);
    4 * (2 * k + 2) + sqr_scratch_len(k + 1)
}

/// `rp = ap bp`, for `ap.len() >= bp.len() >= 1` and `rp.len() == ap.len() + bp.len()`,
/// with at least [`mul_scratch_len`]`(ap.len(), bp.len())` limbs of `scratch`.
pub(super) fn mul(rp: &mut [u64], ap: &[u64], bp: &[u64], scratch: &mut [u64]) {
    let (an, bn) = (ap.len(), bp.len());
    debug_assert!(an >= bn && bn >= 1 && rp.len() == an + bn);
    debug_assert!(scratch.len() >= mul_scratch_len(an, bn));
    if bn < KARATSUBA_MUL_THRESHOLD {
        crate::asm::mul_basecase(rp, ap, bp);
    } else if bn <= an.div_ceil(2) {
        by_blocks(rp, ap, bp, scratch);
    } else if bn < TOOM3_MUL_THRESHOLD {
        karatsuba(rp, ap, bp, scratch);
    } else if let Some(points) = ntt::points_if_faster(an, bn, false) {
        ntt::mul(rp, ap, bp, points, scratch);
    } else if bn > 2 * an.div_ceil(3) {
        toom::toom33(rp, ap, bp, scratch);
    } else {
        toom::toom32(rp, ap, bp, scratch);
    }
}

/// `x y`, for `x` and `y` below `2^128`, in four limbs.
#[inline]
pub(super) fn mul_dwords(x: u128, y: u128) -> [u64; 4] {
    let (x0, x1) = (u128::from(x as u64), x >> 64);
    let (y0, y1) = (u128::from(y as u64), y >> 64);
    let low = x0 * y0;
    let (cross0, cross1) = (x0 * y1, x1 * y0);
    // The second limb gathers three terms below 2^64; the top two limbs take the rest,
    // which stays below 2^128 because the product is below 2^256.
    let middle = (low >> 64) + (cross0 & LIMB) + (cross1 & LIMB);
    let high = x1 * y1 + (cross0 >> 64) + (cross1 >> 64) + (middle >> 64);
    [low as u64, middle as u64, high as u64, (high >> 64) as u64]
}

/// The low limb of a `u128`.
const LIMB: u128 = u64::MAX as u128;

/// `xp *= w`, for `w < 2^128`, in one pass over the limbs, as `dashu-int` multiplies by
/// two limbs; returns the two limbs above them.
pub(super) fn mul_dword_in(xp: &mut [u64], w: u128) -> u128 {
    let (w0, w1) = (w & LIMB, w >> 64);
    let mut carry = 0;
    for limb in xp {
        let x = u128::from(*limb);
        // `x w + carry < 2^192`: its low limb stays here, and the rest, below 2^128, is
        // the next carry. Both sums fit a `u128`, since (2^64 - 1)^2 + 2 (2^64 - 1) is
        // 2^128 - 1.
        let low = x * w0 + (carry & LIMB);
        carry = x * w1 + (low >> 64) + (carry >> 64);
        *limb = low as u64;
    }
    carry
}

/// `rp = ap^2`, for `ap.len() >= 1` and `rp.len() == 2 ap.len()`, with at least
/// [`sqr_scratch_len`]`(ap.len())` limbs of `scratch`.
pub(super) fn sqr(rp: &mut [u64], ap: &[u64], scratch: &mut [u64]) {
    let n = ap.len();
    debug_assert!(n >= 1 && rp.len() == 2 * n);
    debug_assert!(scratch.len() >= sqr_scratch_len(n));
    match *ap {
        [a0] => {
            let square = u128::from(a0) * u128::from(a0);
            rp.copy_from_slice(&[square as u64, (square >> 64) as u64]);
            return;
        }
        [a0, a1] => {
            let a = u128::from(a0) | u128::from(a1) << 64;
            rp.copy_from_slice(&mul_dwords(a, a));
            return;
        }
        _ => {}
    }
    if n < KARATSUBA_SQR_THRESHOLD {
        crate::asm::sqr_basecase(rp, ap);
        return;
    }
    if n >= TOOM3_SQR_THRESHOLD {
        if let Some(points) = ntt::points_if_faster(n, n, true) {
            ntt::sqr(rp, ap, points, scratch);
        } else {
            toom::sqr_toom3(rp, ap, scratch);
        }
        return;
    }
    let h = n.div_ceil(2);
    let (a0, a1) = ap.split_at(h);
    let (vm1, rest) = scratch.split_at_mut(2 * h);
    // |a0 - a1|, in the room of `v0`; its square needs no sign.
    difference(&mut rp[..h], a0, a1);
    sqr(vm1, &rp[..h], rest);
    let (v0, vinf) = rp.split_at_mut(2 * h);
    sqr(v0, a0, rest);
    sqr(vinf, a1, rest);
    middle(rp, h, vm1, true);
}

/// Karatsuba's product, for `ap.len() >= bp.len() > ceil(ap.len() / 2)`.
fn karatsuba(rp: &mut [u64], ap: &[u64], bp: &[u64], scratch: &mut [u64]) {
    let h = ap.len().div_ceil(2);
    let (a0, a1) = ap.split_at(h);
    let (b0, b1) = bp.split_at(h);
    let (vm1, rest) = scratch.split_at_mut(2 * h);
    // |a0 - a1| and |b0 - b1|, in the room of `v0`.
    let (da, db) = rp[..2 * h].split_at_mut(h);
    let a_less = difference(da, a0, a1);
    let b_less = difference(db, b0, b1);
    mul(vm1, da, db, rest);
    let (v0, vinf) = rp.split_at_mut(2 * h);
    mul(v0, a0, b0, rest);
    // `a1` has `ap.len() - h` limbs and `b1` has `bp.len() - h`, at least one.
    mul(vinf, a1, b1, rest);
    // (a0 - a1)(b0 - b1) is `+vm1` when both differences have the same sign.
    middle(rp, h, vm1, a_less == b_less);
}

/// Adds the middle term `(v0 + vinf - vm1) B`, or `(v0 + vinf + vm1) B` when not
/// `subtract`, to `rp`, which holds `v0` in its `2h` low limbs and `vinf` above them.
fn middle(rp: &mut [u64], h: usize, vm1: &[u64], subtract: bool) {
    // `vinf` has from `h` to `2h` limbs, so its top block `VIH` from 0 to `h`.
    let (low, rest) = rp.split_at_mut(h);
    let (block1, rest) = rest.split_at_mut(h);
    let (block2, high) = rest.split_at_mut(h);
    let r = high.len();
    debug_assert!(r <= h && vm1.len() == 2 * h);
    // Block 2 becomes W = V0H + VIL, with the carry `c1`, worth B^3.
    let c1 = crate::asm::add_n_in(block2, block1);
    // Block 1 becomes V0L + W: its carry and `c1` are worth B^2.
    let c2 = c1 + crate::asm::add_n(block1, low, block2);
    // Block 2 becomes W + VIH: its carry and `c1` are worth B^3.
    let mut c3 = c1 + crate::asm::add_n_in(&mut block2[..r], high);
    if c3 > c1 {
        c3 = c1 + increment(&mut block2[r..]);
    }
    // Blocks 1 and 2 take `vm1`, whose carry or borrow out is worth B^3 too.
    let middle = &mut rp[h..3 * h];
    let top = if subtract {
        c3.wrapping_sub(crate::asm::sub_n_in(middle, vm1))
    } else {
        c3 + crate::asm::add_n_in(middle, vm1)
    };
    // The product fits `rp`, so what these carries take out of its top limb cancels.
    add_small(&mut rp[2 * h..], c2);
    let tail = &mut rp[3 * h..];
    if top == u64::MAX {
        decrement(tail);
    } else {
        add_small(tail, top);
    }
}

/// `limbs += c`, modulo `2^(64 limbs.len())`.
pub(super) fn add_small(limbs: &mut [u64], c: u64) {
    if let Some((first, rest)) = limbs.split_first_mut() {
        let (sum, carry) = first.overflowing_add(c);
        *first = sum;
        if carry {
            increment(rest);
        }
    }
}

/// The product of `ap` by `bp` by blocks of `bp.len()` limbs, for
/// `ap.len() >= 2 bp.len() - 1`.
fn by_blocks(rp: &mut [u64], ap: &[u64], bp: &[u64], scratch: &mut [u64]) {
    let bn = bp.len();
    let (block, rest) = scratch.split_at_mut(2 * bn);
    let (first, others) = ap.split_at(bn);
    mul(&mut rp[..2 * bn], first, bp, rest);
    let mut offset = bn;
    for chunk in others.chunks(bn) {
        let c = chunk.len();
        let product = &mut block[..bn + c];
        if c == bn {
            mul(product, chunk, bp, rest);
        } else {
            mul(product, bp, chunk, rest);
        }
        // `rp[offset..offset + bn]` holds the top of the blocks before; the limbs above
        // it are new.
        let (low, high) = product.split_at(bn);
        let end = offset + bn + c;
        rp[offset + bn..end].copy_from_slice(high);
        if crate::asm::add_n_in(&mut rp[offset..offset + bn], low) != 0 {
            let carry = increment(&mut rp[offset + bn..end]);
            debug_assert_eq!(carry, 0, "by_blocks: the product outgrew its limbs");
        }
        offset += c;
    }
}

/// `d = |x - y|`, for `x` of `d.len()` limbs and `y` of at most as many; returns whether
/// `x < y`.
pub(super) fn difference(d: &mut [u64], x: &[u64], y: &[u64]) -> bool {
    let m = y.len();
    let (x_low, x_high) = x.split_at(m);
    let less = x_high.iter().all(|&limb| limb == 0)
        && x_low.iter().rev().cmp(y.iter().rev()) == Ordering::Less;
    let (d_low, d_high) = d.split_at_mut(m);
    if less {
        crate::asm::sub_n(d_low, y, x_low);
        d_high.fill(0);
    } else {
        let borrow = crate::asm::sub_n(d_low, x_low, y);
        d_high.copy_from_slice(x_high);
        if borrow != 0 {
            decrement(d_high);
        }
    }
    less
}

#[cfg(test)]
mod tests {
    use super::{
        KARATSUBA_MUL_THRESHOLD, KARATSUBA_SQR_THRESHOLD, TOOM3_MUL_THRESHOLD, TOOM3_SQR_THRESHOLD,
        mul, mul_dword_in, mul_dwords, mul_scratch_len, sqr, sqr_scratch_len,
    };
    use crate::ntt::FIRST_SUM;

    /// A generator of limbs, so that the tests need no dependency.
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
    }

    /// `ap bp` by this module, with a scratch of exactly the length it asks for, which
    /// a guard limb follows.
    fn product(ap: &[u64], bp: &[u64]) -> Vec<u64> {
        let (ap, bp) = if ap.len() >= bp.len() {
            (ap, bp)
        } else {
            (bp, ap)
        };
        let mut rp = vec![0xdead; ap.len() + bp.len()];
        let len = mul_scratch_len(ap.len(), bp.len());
        let mut scratch = vec![0xbeef; len + 1];
        mul(&mut rp, ap, bp, &mut scratch[..len]);
        assert_eq!(scratch[len], 0xbeef, "mul wrote past its scratch");
        rp
    }

    /// `ap^2` by this module, with a scratch of exactly the length it asks for.
    fn square(ap: &[u64]) -> Vec<u64> {
        let mut rp = vec![0xdead; 2 * ap.len()];
        let len = sqr_scratch_len(ap.len());
        let mut scratch = vec![0xbeef; len + 1];
        sqr(&mut rp, ap, &mut scratch[..len]);
        assert_eq!(scratch[len], 0xbeef, "sqr wrote past its scratch");
        rp
    }

    /// The schoolbook product of the scalar mirror, the oracle.
    fn schoolbook(ap: &[u64], bp: &[u64]) -> Vec<u64> {
        let mut rp = vec![0; ap.len() + bp.len()];
        crate::asm::scalar::mul_basecase(&mut rp, ap, bp);
        rp
    }

    /// Under Miri, which interprets every step, the first list of cases: still a level or
    /// two of Karatsuba's recursion, the blocks and the inline squares. Otherwise the
    /// second.
    fn cases<const M: usize, const N: usize>(miri: [usize; M], all: [usize; N]) -> Vec<usize> {
        if cfg!(miri) {
            miri.to_vec()
        } else {
            all.to_vec()
        }
    }

    /// The lengths at which the dispatch changes: around the thresholds, their doubles
    /// (one level of recursion) and the lengths where `ceil(an / 2)` meets `bn`.
    fn edge_lengths() -> Vec<usize> {
        if cfg!(miri) {
            let (t, q) = (KARATSUBA_MUL_THRESHOLD, KARATSUBA_SQR_THRESHOLD);
            return vec![1, 2, 3, t - 1, t, q, 2 * t + 1];
        }
        let mut lengths = Vec::new();
        for t in [KARATSUBA_MUL_THRESHOLD, KARATSUBA_SQR_THRESHOLD] {
            for base in [t, 2 * t, 4 * t] {
                lengths.extend([base - 2, base - 1, base, base + 1, base + 2]);
            }
        }
        lengths.extend([1, 2, 3, 100, 127, 128, 129, 255, 256, 257, 300]);
        lengths.sort_unstable();
        lengths.dedup();
        lengths
    }

    #[test]
    fn scratch_lengths_grow_as_the_recursion_needs() {
        for an in 1..if cfg!(miri) { 100 } else { 700 } {
            if an > 1 {
                assert!(sqr_scratch_len(an) >= sqr_scratch_len(an - 1), "sqr {an}");
            }
            for bn in 1..=an {
                let need = mul_scratch_len(an, bn);
                // Largest at `bn = an`, and never smaller for a longer `an`.
                assert!(need <= mul_scratch_len(an, an), "{an} x {bn}");
                if an > bn {
                    assert!(need >= mul_scratch_len(an - 1, bn), "{an} x {bn}");
                }
            }
        }
        // About twice the operand below the thresholds of Toom-3, as the halving recursion
        // needs; four times below the transforms, as the recursion in thirds does (`8k + 8`
        // limbs at each level, and a third of that below); and `9N` limbs for a product by
        // transforms of `N` points, `6N` for a square, from the first sums that may take
        // them, `FIRST_SUM`, with a few more for the limbs that wrap.
        let (m, q) = (TOOM3_MUL_THRESHOLD - 1, TOOM3_SQR_THRESHOLD - 1);
        assert!(mul_scratch_len(m, m) <= 2 * m + 64);
        assert!(sqr_scratch_len(q) <= 2 * q + 64);
        let (a, b) = (FIRST_SUM[0].div_ceil(2), FIRST_SUM[0] / 2);
        let below = mul_scratch_len(a, b - 1);
        assert!(below <= 4 * a + 64, "{below}");
        for (rooms, sum, need) in [
            (9, a + b, mul_scratch_len(a, b)),
            (
                6,
                2 * FIRST_SUM[1].div_ceil(2),
                sqr_scratch_len(FIRST_SUM[1].div_ceil(2)),
            ),
        ] {
            // The points that hold the convolution, or half of them and what wraps.
            let points = (sum - 1).next_power_of_two();
            let least = rooms * points / 2;
            assert!(
                (least..=2 * least).contains(&need),
                "{need} for {sum} limbs"
            );
        }
        let q = FIRST_SUM[1].div_ceil(2);
        let below = sqr_scratch_len(q - 1);
        assert!(below <= 4 * q + 64, "{below}");
    }

    #[test]
    fn scratch_lengths_grow_across_the_transforms() {
        // The test above stops short of the transforms: lengths around the first ones that
        // may take them, around twice the first, where products go by blocks, around the
        // crossings, where the convolution outgrows `N` points, and where the limbs that wrap
        // do.
        let mut lengths = Vec::new();
        let (first, first_square) = (FIRST_SUM[0] / 2, FIRST_SUM[1] / 2);
        for base in [
            first,
            first_square,
            2 * first - 1,
            3 * first,
            2_049,
            2_304,
            2_560,
            3_000,
            3_300,
            4_097,
            5_120,
            5_350,
            8_193,
            8_600,
            10_240,
            16_385,
        ] {
            lengths.extend(base - 3..=base + 3);
        }
        lengths.sort_unstable();
        lengths.dedup();
        for &an in &lengths {
            assert!(sqr_scratch_len(an) >= sqr_scratch_len(an - 1), "sqr {an}");
            for &bn in lengths.iter().filter(|&&bn| bn <= an) {
                let need = mul_scratch_len(an, bn);
                assert!(need <= mul_scratch_len(an, an), "{an} x {bn}");
                if an > bn {
                    assert!(need >= mul_scratch_len(an - 1, bn), "{an} x {bn}");
                }
            }
        }
    }

    #[test]
    fn products_match_the_schoolbook_around_the_thresholds() {
        let mut rng = SplitMix64(0x297);
        let lengths = edge_lengths();
        for &an in &lengths {
            for &bn in &lengths {
                let (a, b) = (rng.limbs(an), rng.limbs(bn));
                assert_eq!(product(&a, &b), schoolbook(&a, &b), "{an} x {bn}");
            }
            let a = rng.limbs(an);
            assert_eq!(square(&a), schoolbook(&a, &a), "square of {an}");
        }
    }

    #[test]
    fn products_with_zero_upper_halves_match_the_schoolbook() {
        // As the differences inside the recursion can be. With `a1 = b1 = 0` and
        // `V0L + V0H >= B`, the middle term borrows out of its blocks, and the borrow is
        // taken from the limbs above them.
        let mut rng = SplitMix64(0x7e0);
        let lengths = cases(
            [KARATSUBA_MUL_THRESHOLD, KARATSUBA_SQR_THRESHOLD],
            [
                KARATSUBA_MUL_THRESHOLD,
                KARATSUBA_SQR_THRESHOLD,
                64,
                97,
                200,
            ],
        );
        for n in lengths {
            let h = n.div_ceil(2);
            for _ in 0..if cfg!(miri) { 2 } else { 16 } {
                let (mut a, mut b) = (rng.limbs(n), rng.limbs(n));
                a[h..].fill(0);
                b[h..].fill(0);
                assert_eq!(product(&a, &b), schoolbook(&a, &b), "{n} limbs");
                assert_eq!(square(&a), schoolbook(&a, &a), "square of {n} limbs");
                b[h] = 1;
                assert_eq!(product(&a, &b), schoolbook(&a, &b), "{n} limbs, b1 = 1");
            }
        }
    }

    #[test]
    fn products_by_two_limbs_match_the_schoolbook() {
        let mut rng = SplitMix64(0xd0b1e);
        let extremes = [0, 1, u64::MAX, 1 << 63];
        for n in cases([1, 2, 3, 40], [1, 2, 3, 7, 40, 129]) {
            let mut operands = vec![rng.limbs(n), vec![u64::MAX; n]];
            operands.extend(extremes.iter().map(|&limb| vec![limb; n]));
            for a in &operands {
                let mut words: Vec<[u64; 2]> = vec![[rng.next(), rng.next()]];
                words.extend(extremes.iter().flat_map(|&w0| extremes.map(|w1| [w0, w1])));
                for w in words {
                    let mut in_place = a.clone();
                    let top =
                        mul_dword_in(&mut in_place, u128::from(w[0]) | u128::from(w[1]) << 64);
                    in_place.extend([top as u64, (top >> 64) as u64]);
                    assert_eq!(in_place, schoolbook(a, &w), "{n} limbs by {w:?}");
                    if n <= 2 {
                        let x = a
                            .iter()
                            .rev()
                            .fold(0, |x, &limb| x << 64 | u128::from(limb));
                        let y = u128::from(w[0]) | u128::from(w[1]) << 64;
                        let mut wide = schoolbook(&[x as u64, (x >> 64) as u64], &w);
                        wide.truncate(4);
                        assert_eq!(mul_dwords(x, y).to_vec(), wide, "{x} x {y}");
                    }
                }
            }
        }
    }

    #[test]
    fn products_of_extreme_limbs_match_the_schoolbook() {
        // All ones gives the largest carries; a single top bit and zero halves the
        // differences of every sign and of zero.
        for n in cases([33, 65], [33, 48, 64, 65, 97, 130, 191, 200]) {
            let ones = vec![u64::MAX; n];
            let mut top = vec![0; n];
            top[n - 1] = 1 << 63;
            let mut halves = vec![0; n];
            halves[n / 2..].fill(u64::MAX);
            for a in [&ones, &top, &halves] {
                for b in [&ones, &top, &halves] {
                    assert_eq!(product(a, b), schoolbook(a, b), "{n} limbs");
                    let short = &b[..n / 2 + 1];
                    assert_eq!(product(a, short), schoolbook(a, short), "{n} limbs");
                }
                assert_eq!(square(a), schoolbook(a, a), "square of {n} limbs");
            }
        }
    }

    #[test]
    fn unbalanced_products_run_by_blocks() {
        let mut rng = SplitMix64(0xb10c);
        for bn in cases(
            [KARATSUBA_MUL_THRESHOLD],
            [KARATSUBA_MUL_THRESHOLD, 40, 64, 77],
        ) {
            for an in [
                2 * bn - 1,
                2 * bn,
                2 * bn + 1,
                3 * bn - 1,
                5 * bn + 7,
                9 * bn,
            ] {
                let (a, b) = (rng.limbs(an), rng.limbs(bn));
                assert_eq!(product(&a, &b), schoolbook(&a, &b), "{an} x {bn}");
            }
        }
    }
}
