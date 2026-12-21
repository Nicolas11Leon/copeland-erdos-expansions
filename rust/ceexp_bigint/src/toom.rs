//! Toom-Cook products in three parts, for the integer engine (ADR-0011, #298).
//!
//! With `k = ceil(an / 3)` and `X = 2^(64 k)`, the operands are `a = a0 + a1 X + a2 X^2`
//! and `b = b0 + b1 X + b2 X^2`, and their product is `r(X)` for the polynomial
//! `r(x) = a(x) b(x) = r0 + r1 x + r2 x^2 + r3 x^3 + r4 x^4`, whose coefficients
//! `r_i = sum of a_j b_(i - j)` are never negative. [`toom33`] takes its values at five
//! points, products of numbers of about `k` limbs, instead of the nine products of the
//! parts:
//!
//! ```text
//! v0 = a0 b0,  v1 = a(1) b(1),  vm1 = a(-1) b(-1),  v2 = a(2) b(2),  vinf = a2 b2
//! ```
//!
//! and recovers the coefficients in exact steps, the sequence of Bodrato (2007) for the
//! points 0, 1, -1, 2 and infinity, which follows from the definitions:
//!
//! ```text
//! v2  = (v2 - vm1) / 3    = r1 + r2 + 3 r3 + 5 r4
//! vm1 = (v1 - vm1) / 2    = r1 + r3
//! v1  = v1 - v0           = r1 + r2 + r3 + r4
//! v2  = (v2 - v1) / 2     = r3 + 2 r4
//! v1  = v1 - vm1 - vinf   = r2
//! v2  = v2 - 2 vinf       = r3
//! vm1 = vm1 - v2          = r1
//! ```
//!
//! Each value on the right is a sum of coefficients with positive weights, so no step
//! goes below zero and each division is exact: by 3 with `crate::asm::divexact_by3`, by 2
//! with a shift. Only `a(-1)` and `b(-1)` can be negative; they are kept as a magnitude and
//! a sign. [`toom32`] cuts `a` in three parts and `b` in two, for `1.5 <= an / bn < 2`:
//! the values at 0, 1, -1 and infinity give the four coefficients of a product of degree
//! 3. [`sqr_toom3`] is `toom33` with `a = b`, in five squares, where `vm1` is never
//! negative.
//!
//! `v0` and `vinf` are computed in their places in the result, and the other values in
//! four buffers of `2k + 2` limbs at the head of the scratch: the values of the operands
//! (`k + 1` limbs each, two to a buffer), then the products, each in a buffer whose
//! operands are spent. The rest of the scratch serves the products, so nothing is
//! allocated.

use super::mul::{add_small, difference, mul, sqr};
use super::raw::{decrement, increment};

/// `rp = ap + bp`, for `rp.len() == ap.len() >= bp.len()`; returns the carry out.
fn add_into(rp: &mut [u64], ap: &[u64], bp: &[u64]) -> u64 {
    let m = bp.len();
    let (low, high) = rp.split_at_mut(m);
    let carry = crate::asm::add_n(low, &ap[..m], bp);
    high.copy_from_slice(&ap[m..]);
    if carry == 0 { 0 } else { increment(high) }
}

/// `rp = ap - bp`, for `rp.len() == ap.len() >= bp.len()`; returns the borrow out.
fn sub_into(rp: &mut [u64], ap: &[u64], bp: &[u64]) -> u64 {
    let m = bp.len();
    let (low, high) = rp.split_at_mut(m);
    let borrow = crate::asm::sub_n(low, &ap[..m], bp);
    high.copy_from_slice(&ap[m..]);
    if borrow == 0 { 0 } else { decrement(high) }
}

/// `ap += bp`, for `ap.len() >= bp.len()`; returns the carry out.
fn add_in(ap: &mut [u64], bp: &[u64]) -> u64 {
    let (low, high) = ap.split_at_mut(bp.len());
    if crate::asm::add_n_in(low, bp) == 0 {
        0
    } else {
        increment(high)
    }
}

/// `ap -= bp`, for `ap.len() >= bp.len()`; returns the borrow out.
fn sub_in(ap: &mut [u64], bp: &[u64]) -> u64 {
    let (low, high) = ap.split_at_mut(bp.len());
    if crate::asm::sub_n_in(low, bp) == 0 {
        0
    } else {
        decrement(high)
    }
}

/// The values at 1, -1 and 2 of `a = a0 + a1 X + a2 X^2`, whose parts have `k`, `k` and
/// from 1 to `k` limbs: writes `a(1)`, `|a(-1)|` and `a(2)` to the `k + 1` limbs of `p1`,
/// `pm1` and `p2`, with the `k + 1` limbs of `room`; returns whether `a(-1) < 0`.
fn evaluate(
    ap: &[u64],
    k: usize,
    p1: &mut [u64],
    pm1: &mut [u64],
    p2: &mut [u64],
    room: &mut [u64],
) -> bool {
    let (a0, rest) = ap.split_at(k);
    let (a1, a2) = rest.split_at(k);
    // e = a0 + a2 < 2X, then a(1) = e + a1 < 3X and a(-1) = e - a1.
    let (e, top) = room.split_at_mut(k);
    top[0] = add_into(e, a0, a2);
    p1[k] = top[0] + crate::asm::add_n(&mut p1[..k], e, a1);
    let negative = difference(pm1, room, a1);
    // a(2) = 2 (a(1) + a2) - a0 = a0 + 2 a1 + 4 a2 < 7X: none of the steps goes below zero
    // or above 8X, so the top limb takes their carries.
    let carry = add_into(p2, p1, a2);
    debug_assert_eq!(carry, 0, "toom: a(1) + a2 outgrew its limbs");
    let out = crate::asm::shl_bits(room, p2, 1);
    debug_assert_eq!(out, 0, "toom: 2 (a(1) + a2) outgrew its limbs");
    let borrow = sub_into(p2, room, a0);
    debug_assert_eq!(borrow, 0, "toom: a(2) went below zero");
    negative
}

/// Toom-3's product, for `ap.len() >= bp.len() > 2 ceil(ap.len() / 3)`, with
/// `rp.len() == ap.len() + bp.len()` and the scratch of [`toom_scratch_len`].
///
/// [`toom_scratch_len`]: super::mul::toom_scratch_len
pub(super) fn toom33(rp: &mut [u64], ap: &[u64], bp: &[u64], scratch: &mut [u64]) {
    let k = ap.len().div_ceil(3);
    debug_assert!(ap.len() >= bp.len() && bp.len() > 2 * k);
    let m = 2 * k + 2;
    let (p1, rest) = scratch.split_at_mut(m);
    let (p2, rest) = rest.split_at_mut(m);
    let (p3, rest) = rest.split_at_mut(m);
    let (p4, rest) = rest.split_at_mut(m);
    // The values of `a` in the low halves of p1 (at 1), p2 (at -1) and p3 (at 2), those of
    // `b` in the high halves.
    let a_negative = evaluate(
        ap,
        k,
        &mut p1[..=k],
        &mut p2[..=k],
        &mut p3[..=k],
        &mut p4[..=k],
    );
    let b_negative = evaluate(
        bp,
        k,
        &mut p1[k + 1..],
        &mut p2[k + 1..],
        &mut p3[k + 1..],
        &mut p4[k + 1..],
    );
    // v1 in p4, then |vm1| in p1 and v2 in p2, each where its operands' values were.
    let (a, b) = p1.split_at(k + 1);
    mul(p4, a, b, rest);
    let (a, b) = p2.split_at(k + 1);
    mul(p1, a, b, rest);
    let (a, b) = p3.split_at(k + 1);
    mul(p2, a, b, rest);
    let (v0, high) = rp.split_at_mut(2 * k);
    mul(v0, &ap[..k], &bp[..k], rest);
    // a2 has `ap.len() - 2k` limbs and b2 `bp.len() - 2k`, at least one.
    mul(&mut high[2 * k..], &ap[2 * k..], &bp[2 * k..], rest);
    interpolate(rp, k, p4, p1, p2, p3, a_negative != b_negative);
}

/// The square by Toom-3, for `ap.len() >= 3`, with `rp.len() == 2 ap.len()` and the
/// scratch of [`toom_sqr_scratch_len`].
///
/// [`toom_sqr_scratch_len`]: super::mul::toom_sqr_scratch_len
pub(super) fn sqr_toom3(rp: &mut [u64], ap: &[u64], scratch: &mut [u64]) {
    let k = ap.len().div_ceil(3);
    debug_assert!(ap.len() > 2 * k);
    let m = 2 * k + 2;
    let (p1, rest) = scratch.split_at_mut(m);
    let (p2, rest) = rest.split_at_mut(m);
    let (p3, rest) = rest.split_at_mut(m);
    let (p4, rest) = rest.split_at_mut(m);
    evaluate(
        ap,
        k,
        &mut p1[..=k],
        &mut p2[..=k],
        &mut p3[..=k],
        &mut p4[..=k],
    );
    sqr(p4, &p1[..=k], rest);
    sqr(p1, &p2[..=k], rest);
    sqr(p2, &p3[..=k], rest);
    let (v0, high) = rp.split_at_mut(2 * k);
    sqr(v0, &ap[..k], rest);
    sqr(&mut high[2 * k..], &ap[2 * k..], rest);
    interpolate(rp, k, p4, p1, p2, p3, false);
}

/// Completes the product of [`toom33`] and [`sqr_toom3`]: `rp` holds `v0` in its `2k` low
/// limbs and `vinf` in its limbs from `4k` on; `v1`, `vm1` (the magnitude, negative when
/// `vm1_negative`) and `v2` have `2k + 2` limbs, as has `t`, room for the differences.
/// Bodrato's steps (see the module), then the coefficients added in their places.
fn interpolate(
    rp: &mut [u64],
    k: usize,
    v1: &mut [u64],
    vm1: &mut [u64],
    v2: &mut [u64],
    t: &mut [u64],
    vm1_negative: bool,
) {
    // v2 = (v2 - vm1) / 3 = r1 + r2 + 3 r3 + 5 r4, where `vm1` has its sign.
    let out = if vm1_negative {
        crate::asm::add_n(t, v2, vm1)
    } else {
        crate::asm::sub_n(t, v2, vm1)
    };
    debug_assert_eq!(out, 0, "toom: v2 - vm1 left its limbs");
    let remainder = crate::asm::divexact_by3(v2, t);
    debug_assert_eq!(remainder, 0, "toom: v2 - vm1 is not a multiple of 3");
    // vm1 = (v1 - vm1) / 2 = r1 + r3.
    let out = if vm1_negative {
        crate::asm::add_n(t, v1, vm1)
    } else {
        crate::asm::sub_n(t, v1, vm1)
    };
    debug_assert_eq!(out, 0, "toom: v1 - vm1 left its limbs");
    let odd = crate::asm::shr_bits(vm1, t, 1);
    debug_assert_eq!(odd, 0, "toom: v1 - vm1 is odd");
    let (v0, high) = rp.split_at_mut(2 * k);
    // v1 = v1 - v0 = r1 + r2 + r3 + r4.
    let borrow = sub_in(v1, v0);
    debug_assert_eq!(borrow, 0, "toom: v1 - v0 went below zero");
    // v2 = (v2 - v1) / 2 = r3 + 2 r4.
    let borrow = crate::asm::sub_n(t, v2, v1);
    debug_assert_eq!(borrow, 0, "toom: v2 - v1 went below zero");
    let odd = crate::asm::shr_bits(v2, t, 1);
    debug_assert_eq!(odd, 0, "toom: v2 - v1 is odd");
    // v1 = v1 - vm1 - vinf = r2, and v2 = v2 - 2 vinf = r3.
    let (middle, vinf) = high.split_at_mut(2 * k);
    let borrow = crate::asm::sub_n_in(v1, vm1) + sub_in(v1, vinf);
    debug_assert_eq!(borrow, 0, "toom: r2 went below zero");
    let borrow = sub_in(v2, vinf) + sub_in(v2, vinf);
    debug_assert_eq!(borrow, 0, "toom: r3 went below zero");
    // vm1 = vm1 - v2 = r1.
    let borrow = crate::asm::sub_n_in(vm1, v2);
    debug_assert_eq!(borrow, 0, "toom: r1 went below zero");
    // r2 < 3 X^2 fills the gap between v0 and vinf with its 2k low limbs, and its next
    // limb goes to vinf.
    debug_assert_eq!(v1[2 * k + 1], 0, "toom: r2 has 2k + 2 limbs");
    middle.copy_from_slice(&v1[..2 * k]);
    add_small(vinf, v1[2 * k]);
    // r1 < 2 X^2 at X, then r3, which fits the limbs from 3k on, at X^3.
    let carry = add_in(&mut rp[k..], &vm1[..=2 * k]);
    debug_assert_eq!(carry, 0, "toom: the product outgrew its limbs");
    let len = (rp.len() - 3 * k).min(2 * k + 2);
    debug_assert!(v2[len..].iter().all(|&limb| limb == 0), "toom: r3 too long");
    let carry = add_in(&mut rp[3 * k..], &v2[..len]);
    debug_assert_eq!(carry, 0, "toom: the product outgrew its limbs");
}

/// The product by Toom-Cook in three parts by two, for
/// `ceil(ap.len() / 2) < bp.len() <= 2 ceil(ap.len() / 3)`, with
/// `rp.len() == ap.len() + bp.len()` and the scratch of [`toom_scratch_len`]. With
/// `b = b0 + b1 X`, the product has degree 3:
///
/// ```text
/// r0 = v0,  r0 + r2 = (v1 + vm1) / 2,  r1 + r3 = (v1 - vm1) / 2,  r3 = vinf
/// ```
///
/// [`toom_scratch_len`]: super::mul::toom_scratch_len
pub(super) fn toom32(rp: &mut [u64], ap: &[u64], bp: &[u64], scratch: &mut [u64]) {
    let (an, bn) = (ap.len(), bp.len());
    let k = an.div_ceil(3);
    debug_assert!(an.div_ceil(2) < bn && bn <= 2 * k);
    let (s, t) = (an - 2 * k, bn - k);
    let m = 2 * k + 2;
    let (p1, rest) = scratch.split_at_mut(m);
    let (p2, rest) = rest.split_at_mut(m);
    let (p3, rest) = rest.split_at_mut(m);
    let (a0, rest_a) = ap.split_at(k);
    let (a1, a2) = rest_a.split_at(k);
    let (b0, b1) = bp.split_at(k);
    // a(1) and b(1) in p1, |a(-1)| and |b(-1)| in p2, with e = a0 + a2 in p3.
    let (e, top) = p3[..=k].split_at_mut(k);
    top[0] = add_into(e, a0, a2);
    let (a_1, b_1) = p1.split_at_mut(k + 1);
    a_1[k] = top[0] + crate::asm::add_n(&mut a_1[..k], e, a1);
    b_1[k] = add_into(&mut b_1[..k], b0, b1);
    let (a_m1, b_m1) = p2.split_at_mut(k + 1);
    let a_negative = difference(a_m1, &p3[..=k], a1);
    let b_negative = difference(&mut b_m1[..k], b0, b1);
    // |vm1| < 2 X^2 in p3, then v1 < 6 X^2 in p2.
    mul(&mut p3[..=2 * k], a_m1, &b_m1[..k], rest);
    p3[2 * k + 1] = 0;
    let (a, b) = p1.split_at(k + 1);
    mul(p2, a, b, rest);
    let (v0, high) = rp.split_at_mut(2 * k);
    mul(v0, a0, b0, rest);
    let vinf = &mut high[k..];
    if s >= t {
        mul(vinf, a2, b1, rest);
    } else {
        mul(vinf, b1, a2, rest);
    }
    // (v1 + |vm1|) / 2 in p3 and (v1 - |vm1|) / 2 in p1: the first is r0 + r2 and the
    // second r1 + r3 when vm1 is not negative, and the other way round when it is.
    let carry = crate::asm::add_n(p1, p2, p3);
    debug_assert_eq!(carry, 0, "toom32: v1 + vm1 left its limbs");
    let borrow = crate::asm::sub_n_in(p2, p3);
    debug_assert_eq!(borrow, 0, "toom32: v1 - vm1 went below zero");
    let lost = crate::asm::shr_bits(p3, p1, 1) | crate::asm::shr_bits(p1, p2, 1);
    debug_assert_eq!(lost, 0, "toom32: v1 + vm1 is odd");
    let (even, odd) = if a_negative == b_negative {
        (p3, p1)
    } else {
        (p1, p3)
    };
    // r2 = (r0 + r2) - v0 and r1 = (r1 + r3) - vinf.
    let borrow = sub_in(even, &rp[..2 * k]);
    debug_assert_eq!(borrow, 0, "toom32: r2 went below zero");
    let borrow = sub_in(odd, &rp[3 * k..]);
    debug_assert_eq!(borrow, 0, "toom32: r1 went below zero");
    // r2 at X^2: its k low limbs fill the gap between v0 and vinf, and the rest, which
    // fits the limbs from 3k on, goes to vinf. Then r1 < 2 X^2 at X.
    let end = (rp.len() - 2 * k).min(m);
    debug_assert!(
        even[end..].iter().all(|&limb| limb == 0),
        "toom32: r2 too long"
    );
    rp[2 * k..3 * k].copy_from_slice(&even[..k]);
    let carry = add_in(&mut rp[3 * k..], &even[k..end]);
    debug_assert_eq!(carry, 0, "toom32: the product outgrew its limbs");
    let carry = add_in(&mut rp[k..], &odd[..=2 * k]);
    debug_assert_eq!(carry, 0, "toom32: the product outgrew its limbs");
    debug_assert_eq!(odd[2 * k + 1], 0, "toom32: r1 has 2k + 2 limbs");
}

#[cfg(test)]
mod tests {
    use super::super::mul::{
        TOOM3_MUL_THRESHOLD, TOOM3_SQR_THRESHOLD, toom_scratch_len, toom_sqr_scratch_len,
    };
    use super::{sqr_toom3, toom32, toom33};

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

    type Method = fn(&mut [u64], &[u64], &[u64], &mut [u64]);

    /// The schoolbook product of the scalar mirror, the oracle.
    fn schoolbook(ap: &[u64], bp: &[u64]) -> Vec<u64> {
        let mut rp = vec![0; ap.len() + bp.len()];
        crate::asm::scalar::mul_basecase(&mut rp, ap, bp);
        rp
    }

    /// `ap bp` by `method`, with a scratch of exactly the length it asks for, which a
    /// guard limb follows; compared with the schoolbook.
    fn check(method: Method, ap: &[u64], bp: &[u64]) {
        let mut rp = vec![0xdead; ap.len() + bp.len()];
        let len = toom_scratch_len(ap.len());
        let mut scratch = vec![0xbeef; len + 1];
        method(&mut rp, ap, bp, &mut scratch[..len]);
        assert_eq!(scratch[len], 0xbeef, "wrote past its scratch");
        assert_eq!(rp, schoolbook(ap, bp), "{} x {}", ap.len(), bp.len());
    }

    /// `ap^2` by `sqr_toom3`, likewise.
    fn check_square(ap: &[u64]) {
        let mut rp = vec![0xdead; 2 * ap.len()];
        let len = toom_sqr_scratch_len(ap.len());
        let mut scratch = vec![0xbeef; len + 1];
        sqr_toom3(&mut rp, ap, &mut scratch[..len]);
        assert_eq!(scratch[len], 0xbeef, "sqr_toom3 wrote past its scratch");
        assert_eq!(rp, schoolbook(ap, ap), "square of {}", ap.len());
    }

    /// Under Miri, which interprets every step, the first list of cases; otherwise the
    /// second.
    fn cases<const M: usize, const N: usize>(miri: [usize; M], all: [usize; N]) -> Vec<usize> {
        if cfg!(miri) {
            miri.to_vec()
        } else {
            all.to_vec()
        }
    }

    /// The lengths of `b` that `toom33` takes for `a` of `an` limbs: above `2k`.
    fn toom33_lengths(an: usize) -> core::ops::RangeInclusive<usize> {
        2 * an.div_ceil(3) + 1..=an
    }

    /// The lengths of `b` that `toom32` takes for `a` of `an` limbs, `an` not 4 (where
    /// `a2` would be empty).
    fn toom32_lengths(an: usize) -> core::ops::RangeInclusive<usize> {
        an.div_ceil(2) + 1..=2 * an.div_ceil(3)
    }

    #[test]
    fn toom33_and_toom32_match_the_schoolbook_at_every_small_length() {
        let mut rng = SplitMix64(0x298);
        for an in 3..=cases([24], [60])[0] {
            let a = rng.limbs(an);
            for bn in toom33_lengths(an) {
                check(toom33, &a, &rng.limbs(bn));
            }
            if an != 4 {
                for bn in toom32_lengths(an) {
                    check(toom32, &a, &rng.limbs(bn));
                }
            }
            if an != 4 {
                check_square(&a);
            }
        }
    }

    #[test]
    fn toom33_and_toom32_match_the_schoolbook_through_the_recursion() {
        // The products of `k + 1` limbs run Toom-3 again once `k + 1` reaches the
        // threshold, from `an = 3 (t - 1) - 2` on; the squares likewise.
        let (t, q) = (TOOM3_MUL_THRESHOLD, TOOM3_SQR_THRESHOLD);
        let (deep, deep_sqr) = (3 * (t - 1) - 2, 3 * (q - 1) - 2);
        let all = [
            t - 1,
            t,
            t + 1,
            deep - 1,
            deep,
            deep + 1,
            deep_sqr - 1,
            deep_sqr,
            deep_sqr + 1,
            901,
        ];
        let mut rng = SplitMix64(0x2981);
        for an in cases([t - 1, t], all) {
            let a = rng.limbs(an);
            let (low, high) = (toom33_lengths(an), toom32_lengths(an));
            for bn in [*low.start(), (low.start() + an) / 2, an] {
                check(toom33, &a, &rng.limbs(bn));
            }
            for bn in [*high.start(), (high.start() + high.end()) / 2, *high.end()] {
                check(toom32, &a, &rng.limbs(bn));
            }
            check_square(&a);
        }
    }

    /// `k` limbs below `2^62`, so that two of them add up below `2^64` in the top limb.
    fn quarter(rng: &mut SplitMix64, k: usize) -> Vec<u64> {
        let mut limbs = rng.limbs(k);
        limbs[k - 1] >>= 2;
        limbs
    }

    /// An operand of three parts of `k` limbs whose value at -1, `a0 - a1 + a2`, has the
    /// sign `sign`: `a1` above the sum, equal to it, or zero.
    fn signed(rng: &mut SplitMix64, k: usize, sign: i8) -> Vec<u64> {
        let (a0, a2) = (quarter(rng, k), quarter(rng, k));
        let a1 = match sign {
            -1 => vec![u64::MAX; k],
            0 => {
                let mut sum = a0.clone();
                assert_eq!(crate::asm::scalar::add_n_in(&mut sum, &a2), 0);
                sum
            }
            _ => vec![0; k],
        };
        [a0, a1, a2].concat()
    }

    #[test]
    fn evaluations_of_every_sign_match_the_schoolbook() {
        let mut rng = SplitMix64(0x2982);
        for k in cases([5], [5, 40, 120]) {
            for sa in [-1, 0, 1] {
                let a = signed(&mut rng, k, sa);
                for sb in [-1, 0, 1] {
                    let b = signed(&mut rng, k, sb);
                    check(toom33, &a, &b);
                    // `b` cut to two parts of `k` limbs: `b(-1) = b0 - b1` takes every sign
                    // as `b1` is above `b0`, equal to it, or below.
                    let (b0, b1) = (
                        &b[..k],
                        match sb {
                            -1 => vec![u64::MAX; k],
                            0 => b[..k].to_vec(),
                            _ => vec![0; k],
                        },
                    );
                    check(toom32, &a, &[b0, &b1].concat());
                }
                check_square(&a);
            }
        }
    }

    #[test]
    fn extreme_limbs_match_the_schoolbook() {
        for an in cases([9, 13], [9, 13, 96, 128, 300]) {
            let k = an.div_ceil(3);
            let ones = vec![u64::MAX; an];
            let mut top_bit = vec![0; an];
            top_bit[an - 1] = 1 << 63;
            // Parts of zeros: in the middle, at the bottom, and all but the top limb.
            let mut hollow = vec![u64::MAX; an];
            hollow[k..2 * k].fill(0);
            let mut bottomless = vec![u64::MAX; an];
            bottomless[..k].fill(0);
            let mut alone = vec![0; an];
            alone[an - 1] = 1;
            let all = [&ones, &top_bit, &hollow, &bottomless, &alone];
            for a in all {
                for b in all {
                    check(toom33, a, b);
                    let bn = *toom32_lengths(an).end();
                    check(toom32, a, &b[..bn]);
                }
                check_square(a);
            }
        }
    }
}
