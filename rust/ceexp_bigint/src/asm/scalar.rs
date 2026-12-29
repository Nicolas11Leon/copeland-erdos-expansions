//! The scalar mirror: every kernel in safe Rust.
//!
//! These functions define the result of each kernel; every assembly or SIMD version
//! must return the same bits for every input. A natural number is a little-endian slice
//! of `u64` limbs. The slices of one call have the lengths that each function states,
//! and the function panics otherwise. An empty slice is the number zero.

// Portable safe-Rust scalar mirror for asm! limb kernels (non-personal workshop alias: "Espejo escalar").

/// Panics unless `rp`, `ap` and `bp` have the same length.
#[inline]
#[track_caller]
pub(crate) fn check_same_len(kernel: &str, rp: usize, ap: usize, bp: usize) {
    assert!(
        rp == ap && ap == bp,
        "{kernel}: slices of lengths {rp}, {ap} and {bp} differ"
    );
}

/// Panics unless `rp` and `ap` have the same length.
#[inline]
#[track_caller]
pub(crate) fn check_pair_len(kernel: &str, rp: usize, ap: usize) {
    assert!(rp == ap, "{kernel}: slices of lengths {rp} and {ap} differ");
}

/// Panics unless `rp` has as many limbs as `ap` and `bp` together, the length of their
/// product.
#[inline]
#[track_caller]
pub(crate) fn check_product_len(kernel: &str, rp: usize, ap: usize, bp: usize) {
    assert!(
        rp == ap + bp,
        "{kernel}: the product of {ap} and {bp} limbs takes {} limbs, not {rp}",
        ap + bp
    );
}

/// Panics unless `1 <= shift <= 63`.
#[inline]
#[track_caller]
pub(crate) fn check_shift(kernel: &str, shift: u32) {
    assert!(
        (1..64).contains(&shift),
        "{kernel}: a shift of {shift} bits is outside 1..=63"
    );
}

/// Panics if `d` is zero.
#[inline]
#[track_caller]
pub(crate) fn check_divisor(kernel: &str, d: u64) {
    assert!(d != 0, "{kernel}: division by zero");
}

/// Panics unless the slices of [`powmod_batch`] have one length and every modulus is odd
/// and at least 3.
#[inline]
#[track_caller]
pub(crate) fn check_powmod(kernel: &str, out: usize, exps: usize, moduli: &[u64]) {
    assert!(
        out == exps && exps == moduli.len(),
        "{kernel}: {out} outputs, {exps} exponents and {} moduli",
        moduli.len()
    );
    assert!(
        moduli.iter().all(|&n| n & 1 == 1 && n >= 3),
        "{kernel}: a modulus is even or below 3"
    );
}

/// Panics unless `digits` holds [`DECIMAL_CHUNK_DIGITS`] bytes for each of the `values`.
#[inline]
#[track_caller]
pub(crate) fn check_chunks_len(kernel: &str, values: usize, digits: usize) {
    assert!(
        values.checked_mul(DECIMAL_CHUNK_DIGITS) == Some(digits),
        "{kernel}: {digits} digits do not make {values} chunks of {DECIMAL_CHUNK_DIGITS}"
    );
}

/// Panics unless `half >= 1`, `len` points make whole blocks of `2 half`, and `roots`
/// holds two limbs for each block.
#[inline]
#[track_caller]
pub(crate) fn check_ntt_level(kernel: &str, len: usize, roots: usize, half: usize) {
    assert!(
        half >= 1 && len % half == 0 && (len / half) % 2 == 0 && roots == len / half,
        "{kernel}: {len} points in blocks of 2 x {half} do not take {roots} limbs of roots"
    );
}

/// `rp = ap + bp` over `n` limbs, where `n` is the common length of the three slices.
/// Returns the carry out of the top limb, 0 or 1.
///
/// # Panics
///
/// If the three slices do not have the same length.
pub fn add_n(rp: &mut [u64], ap: &[u64], bp: &[u64]) -> u64 {
    check_same_len("add_n", rp.len(), ap.len(), bp.len());
    let mut carry = false;
    for ((r, &a), &b) in rp.iter_mut().zip(ap).zip(bp) {
        let (sum, c1) = a.overflowing_add(b);
        let (sum, c2) = sum.overflowing_add(u64::from(carry));
        *r = sum;
        carry = c1 | c2;
    }
    u64::from(carry)
}

/// `ap += bp` over `n` limbs, the common length of the two slices. Returns the carry
/// out, 0 or 1.
///
/// # Panics
///
/// If the two slices do not have the same length.
pub fn add_n_in(ap: &mut [u64], bp: &[u64]) -> u64 {
    check_pair_len("add_n_in", ap.len(), bp.len());
    let mut carry = false;
    for (a, &b) in ap.iter_mut().zip(bp) {
        let (sum, c1) = a.overflowing_add(b);
        let (sum, c2) = sum.overflowing_add(u64::from(carry));
        *a = sum;
        carry = c1 | c2;
    }
    u64::from(carry)
}

/// `rp = ap - bp` modulo `2^(64 n)`, where `n` is the common length of the three
/// slices. Returns the borrow out of the top limb: 1 when `ap < bp`, else 0.
///
/// # Panics
///
/// If the three slices do not have the same length.
pub fn sub_n(rp: &mut [u64], ap: &[u64], bp: &[u64]) -> u64 {
    check_same_len("sub_n", rp.len(), ap.len(), bp.len());
    let mut borrow = false;
    for ((r, &a), &b) in rp.iter_mut().zip(ap).zip(bp) {
        let (diff, b1) = a.overflowing_sub(b);
        let (diff, b2) = diff.overflowing_sub(u64::from(borrow));
        *r = diff;
        borrow = b1 | b2;
    }
    u64::from(borrow)
}

/// `ap -= bp` modulo `2^(64 n)`, the common length of the two slices. Returns the
/// borrow out: 1 when `ap < bp` before the call, else 0.
///
/// # Panics
///
/// If the two slices do not have the same length.
pub fn sub_n_in(ap: &mut [u64], bp: &[u64]) -> u64 {
    check_pair_len("sub_n_in", ap.len(), bp.len());
    let mut borrow = false;
    for (a, &b) in ap.iter_mut().zip(bp) {
        let (diff, b1) = a.overflowing_sub(b);
        let (diff, b2) = diff.overflowing_sub(u64::from(borrow));
        *a = diff;
        borrow = b1 | b2;
    }
    u64::from(borrow)
}

/// `rp = ap * b` over `n` limbs, the common length of the two slices. Returns the high
/// limb of the product, so that `ap * b = rp + carry * 2^(64 n)`.
///
/// # Panics
///
/// If the two slices do not have the same length.
pub fn mul_1(rp: &mut [u64], ap: &[u64], b: u64) -> u64 {
    check_pair_len("mul_1", rp.len(), ap.len());
    let mut carry = 0u64;
    for (r, &a) in rp.iter_mut().zip(ap) {
        // At most (2^64 - 1)^2 + 2^64 - 1 < 2^128.
        let t = u128::from(a) * u128::from(b) + u128::from(carry);
        *r = t as u64;
        carry = (t >> 64) as u64;
    }
    carry
}

/// `ap *= b` over the limbs of `ap`. Returns the high limb of the product.
pub fn mul_1_in(ap: &mut [u64], b: u64) -> u64 {
    let mut carry = 0u64;
    for a in ap.iter_mut() {
        let t = u128::from(*a) * u128::from(b) + u128::from(carry);
        *a = t as u64;
        carry = (t >> 64) as u64;
    }
    carry
}

/// `rp += ap * b` over `n` limbs, the common length of the two slices. Returns the
/// high limb, so that `rp + ap * b = rp' + carry * 2^(64 n)`.
///
/// # Panics
///
/// If the two slices do not have the same length.
pub fn addmul_1(rp: &mut [u64], ap: &[u64], b: u64) -> u64 {
    check_pair_len("addmul_1", rp.len(), ap.len());
    let mut carry = 0u64;
    for (r, &a) in rp.iter_mut().zip(ap) {
        // At most (2^64 - 1)^2 + 2 (2^64 - 1) = 2^128 - 1.
        let t = u128::from(a) * u128::from(b) + u128::from(*r) + u128::from(carry);
        *r = t as u64;
        carry = (t >> 64) as u64;
    }
    carry
}

/// `rp -= ap * b` modulo `2^(64 n)`, where `n` is the common length of the two slices.
/// Returns the limb still to subtract, so that `rp - ap * b = rp' - borrow * 2^(64 n)`.
///
/// # Panics
///
/// If the two slices do not have the same length.
pub fn submul_1(rp: &mut [u64], ap: &[u64], b: u64) -> u64 {
    check_pair_len("submul_1", rp.len(), ap.len());
    let mut borrow = 0u64;
    for (r, &a) in rp.iter_mut().zip(ap) {
        // At most (2^64 - 1)^2 + 2^64 - 1 = (2^64 - 1) 2^64: when the high half is
        // 2^64 - 1 the low half is 0, which borrows nothing, so `high + 1` never wraps.
        let t = u128::from(a) * u128::from(b) + u128::from(borrow);
        let (diff, out) = r.overflowing_sub(t as u64);
        *r = diff;
        borrow = (t >> 64) as u64 + u64::from(out);
    }
    borrow
}

/// `rp = ap * bp`, the schoolbook product, where `rp` has `ap.len() + bp.len()` limbs.
/// Each limb of the shorter operand gives a row: the first by [`mul_1`], the others by
/// [`addmul_1`] into the limbs above.
///
/// # Panics
///
/// If `rp` does not have `ap.len() + bp.len()` limbs.
pub fn mul_basecase(rp: &mut [u64], ap: &[u64], bp: &[u64]) {
    check_product_len("mul_basecase", rp.len(), ap.len(), bp.len());
    let (ap, bp) = if ap.len() >= bp.len() {
        (ap, bp)
    } else {
        (bp, ap)
    };
    let n = ap.len();
    let Some((&first, rest)) = bp.split_first() else {
        rp.fill(0);
        return;
    };
    rp[n] = mul_1(&mut rp[..n], ap, first);
    for (j, &b) in (1..).zip(rest) {
        rp[n + j] = addmul_1(&mut rp[j..n + j], ap, b);
    }
}

/// `rp = ap^2`, where `rp` has `2 ap.len()` limbs. The products `a_i a_j` with `i < j`
/// are computed once, by rows of [`mul_1`] and [`addmul_1`]; [`sqr_diag_addlsh1`] then
/// doubles their sum and adds the squares `a_i^2`.
///
/// # Panics
///
/// If `rp` does not have `2 ap.len()` limbs.
pub fn sqr_basecase(rp: &mut [u64], ap: &[u64]) {
    check_product_len("sqr_basecase", rp.len(), ap.len(), ap.len());
    let n = ap.len();
    if n == 0 {
        return;
    }
    // The sum of a_i a_j 2^(64 (i + j)) over i < j, in rp[1 .. 2n - 1]: row i, from
    // a_i a_(i + 1), starts at limb 2i + 1 and leaves its high limb at limb n + i.
    rp[0] = 0;
    rp[2 * n - 1] = 0;
    if n > 1 {
        rp[n] = mul_1(&mut rp[1..n], &ap[1..], ap[0]);
        for i in 1..n - 1 {
            rp[n + i] = addmul_1(&mut rp[2 * i + 1..n + i], &ap[i + 1..], ap[i]);
        }
    }
    // The sum is below 2^(64 (2n - 1)), so twice it plus the squares fits in 2n limbs.
    let carry = sqr_diag_addlsh1(rp, ap);
    debug_assert_eq!(carry, 0);
}

/// `rp = 2 rp + sum of a_i^2 2^(128 i)` modulo `2^(128 n)`, where `n = ap.len()` and `rp`
/// has `2n` limbs. Returns what does not fit, `(2 rp + sum) >> (128 n)`: 0, 1 or 2.
/// [`sqr_basecase`] ends with it, on the sum of its cross products, and nothing is left
/// over.
///
/// # Panics
///
/// If `rp` does not have `2 ap.len()` limbs.
pub fn sqr_diag_addlsh1(rp: &mut [u64], ap: &[u64]) -> u64 {
    check_product_len("sqr_diag_addlsh1", rp.len(), ap.len(), ap.len());
    // The top bit of the limb before, which the doubling moves up.
    let mut top = 0u64;
    let mut carry = false;
    for (pair, &a) in rp.chunks_exact_mut(2).zip(ap) {
        let square = u128::from(a) * u128::from(a);
        let doubled_low = (pair[0] << 1) | top;
        let doubled_high = (pair[1] << 1) | (pair[0] >> 63);
        top = pair[1] >> 63;
        // At most one of each two additions carries.
        let (low, c1) = doubled_low.overflowing_add(square as u64);
        let (low, c2) = low.overflowing_add(u64::from(carry));
        let (high, c3) = doubled_high.overflowing_add((square >> 64) as u64);
        let (high, c4) = high.overflowing_add(u64::from(c1 | c2));
        pair[0] = low;
        pair[1] = high;
        carry = c3 | c4;
    }
    top + u64::from(carry)
}

/// `rp = ap << shift` modulo `2^(64 n)`, where `n` is the common length of the two slices
/// and `1 <= shift <= 63`; returns the bits shifted out at the top, `ap >> (64 n -
/// shift)`, which is 0 for empty slices.
///
/// # Panics
///
/// If the lengths differ, or `shift` is outside `1..=63`.
pub fn shl_bits(rp: &mut [u64], ap: &[u64], shift: u32) -> u64 {
    check_pair_len("shl_bits", rp.len(), ap.len());
    check_shift("shl_bits", shift);
    // The top bits of the limb below, which move to the bottom of this one.
    let mut low = 0;
    for (r, &a) in rp.iter_mut().zip(ap) {
        *r = (a << shift) | low;
        low = a >> (64 - shift);
    }
    low
}

/// `rp = ap >> shift`, where the two slices have the same length and `1 <= shift <= 63`;
/// returns the bits shifted out at the bottom, at the top of a limb: `ap << (64 - shift)`
/// modulo `2^64`, which is 0 for empty slices.
///
/// # Panics
///
/// If the lengths differ, or `shift` is outside `1..=63`.
pub fn shr_bits(rp: &mut [u64], ap: &[u64], shift: u32) -> u64 {
    check_pair_len("shr_bits", rp.len(), ap.len());
    check_shift("shr_bits", shift);
    // The bottom bits of the limb above, which move to the top of this one.
    let mut high = 0;
    for (r, &a) in rp.iter_mut().zip(ap).rev() {
        *r = (a >> shift) | high;
        high = a << (64 - shift);
    }
    high
}

/// `floor((2^19 - 3 2^8) / d9)` for the `d9` of 9 bits, `2^8 <= d9 < 2^9`, at `d9 - 2^8`:
/// the reciprocal of the top 9 bits of a normalized limb to 11 bits, where [`invert_limb`]
/// starts.
const RECIPROCAL_TABLE: [u16; 256] = {
    let mut table = [0; 256];
    let mut i = 0;
    while i < 256 {
        table[i] = (((1 << 19) - 3 * (1 << 8)) / (256 + i)) as u16;
        i += 1;
    }
    table
};

/// The reciprocal of a normalized limb `d`, one whose top bit is set, in the division by
/// an invariant limb of Möller and Granlund (#295): `floor((2^128 - 1) / d) - 2^64`, which
/// lies below `2^64`.
///
/// It is their algorithm 3 (*Improved division by invariant integers*, IEEE Transactions
/// on Computers 60(2), 2011), which divides nothing: the reciprocal of the top 9 bits of
/// `d` from a table, to 11 bits; two steps of Newton's iteration on the top 40 bits, to
/// 21 and 34 bits; a third on all of `d`, to 64 bits less one unit at most; and a last
/// correction by the product `(2^64 + v + 1) d`. A division of 128 bits by 64, which the
/// definition takes, costs several times as much on the x86_64 processors without a fast
/// divider ([`divides_fast`]), and runs a software routine on aarch64.
///
/// # Panics
///
/// If the top bit of `d` is clear.
pub fn invert_limb(d: u64) -> u64 {
    assert!(d >> 63 == 1, "invert_limb: {d:#x} is not normalized");
    let d0 = d & 1;
    let d40 = (d >> 24) + 1;
    let d63 = (d >> 1) + d0;
    let v0 = u64::from(RECIPROCAL_TABLE[(d >> 55) as usize - 256]);
    let v1 = (v0 << 11) - ((v0 * v0 * d40) >> 40) - 1;
    let v2 = (v1 << 13) + ((v1 * ((1 << 60) - v1 * d40)) >> 47);
    // `e = 2^96 - v2 d63 + floor(v2 / 2) d0`, which lies in `[0, 2^64)`, modulo `2^64`.
    let e = ((v2 >> 1) & 0u64.wrapping_sub(d0)).wrapping_sub(v2.wrapping_mul(d63));
    let v3 = (v2 << 31).wrapping_add(((u128::from(v2) * u128::from(e)) >> 65) as u64);
    // `v3 - floor((v3 + 2^64 + 1) d / 2^64)` modulo `2^64`, with `(v3 + 1) d < 2^128`.
    let high = (((u128::from(v3) + 1) * u128::from(d)) >> 64) as u64;
    v3.wrapping_sub(high).wrapping_sub(d)
}

/// `qp = floor(ap / d)`, where the two slices have the same length and `d >= 1`; returns
/// the remainder, `ap mod d`.
///
/// # Panics
///
/// If the lengths differ, or `d` is zero.
pub fn divrem_1(qp: &mut [u64], ap: &[u64], d: u64) -> u64 {
    check_pair_len("divrem_1", qp.len(), ap.len());
    check_divisor("divrem_1", d);
    let divisor = u128::from(d);
    let mut rem = 0u64;
    for (q, &a) in qp.iter_mut().zip(ap).rev() {
        // `rem < d`, so the quotient fits in a limb.
        let t = (u128::from(rem) << 64) | u128::from(a);
        let quotient = t / divisor;
        *q = quotient as u64;
        rem = (t - quotient * divisor) as u64;
    }
    rem
}

/// The inverse of 3 modulo `2^64`: `3 INV3 = 2^65 + 1`.
const INV3: u64 = 0xaaaa_aaaa_aaaa_aaab;

/// `rp = (ap + c 2^(64 n)) / 3`, where `n` is the common length of the two slices and `c`
/// is the one of 0, 1 and 2 that makes the division exact; returns `ap mod 3`. When 3
/// divides `ap`, `c = 0` and `rp = ap / 3`; otherwise `c = 3 - ap mod 3`.
///
/// # Panics
///
/// If the lengths differ.
pub fn divexact_by3(rp: &mut [u64], ap: &[u64]) -> u64 {
    check_pair_len("divexact_by3", rp.len(), ap.len());
    // From the bottom limb up: `q = (a - borrow) / 3` modulo `2^64`, by the inverse, and
    // the next borrow is what `3 q` takes from the limb above. Then `3 rp = ap + borrow
    // 2^(64 n)`, with a last borrow of at most 2, and `ap = -borrow` modulo 3, since
    // `2^64 = 1` modulo 3.
    let mut borrow = 0u64;
    for (r, &a) in rp.iter_mut().zip(ap) {
        let (s, under) = a.overflowing_sub(borrow);
        let q = s.wrapping_mul(INV3);
        *r = q;
        // `3 q = s + (3 q >> 64) 2^64`, and `s = a - borrow + under 2^64`.
        borrow = ((u128::from(q) * 3) >> 64) as u64 + u64::from(under);
    }
    (3 - borrow) % 3
}

/// Euclid's steps on `x` and `y`, the top bits of two numbers taken at the same position,
/// while both stay at least `floor`: the matrix `[m00, m01, m10, m11]` of the steps, with
/// `(x; y) = M (x'; y')` for the values `x'` and `y'` that they reach, or `None` when not
/// even one step keeps its result at `floor` or above (#301).
///
/// Each step takes from the larger value the largest multiple of the smaller that leaves
/// it at `floor` or above. The steps stop when neither value can lose the other, so `|x' -
/// y'| < floor`. `M` is a product of the matrices `(1 q; 0 1)` and `(1 0; q 1)` of the
/// steps, with determinant 1. Its entries fit a limb: `x' >= floor >= 2^64` and `y' >=
/// 2^64`, so `x = m00 x' + m01 y' < 2^128` gives `m00 + m01 < 2^64`, and `y` gives `m10 +
/// m11 < 2^64` alike.
///
/// This is the step of Lehmer's method for the greatest common divisor, on the top two
/// limbs of the numbers (Jebelean's double-digit variant, with Möller's condition on the
/// values instead of a test of each quotient): see [`mat2_apply`].
///
/// **Two passes on one limb (#517).** Nearly every step runs on the top 63 bits of the two
/// values, `u = floor(x / 2^k)` and `v = floor(y / 2^k)`, by [`limb_steps`]: a pass takes
/// about 31 bits from both, and its matrix `S` then takes the whole values to `s11 x - s01
/// y` and `s00 y - s10 x`. A pass keeps `u'` and `v'` at `l = floor(floor / 2^k) + R` or
/// above, with `R^2 >= 2^63` ([`PASS_ROOM`]). Then `u = s00 u' + s01 v' >= (s00 + s01) l`
/// puts `s00` and `s01` below `2^63 / l <= R`, as `v` does with the other two, and the
/// whole `x'`, above `(u' - s01) 2^k >= (floor(floor / 2^k) + 1) 2^k`, stays above `floor`,
/// as does `y'`.
///
/// The passes do not change the matrix. Euclid's steps are subtractions of the smaller
/// value from the larger, whose order is forced; a subtraction that leaves both whole
/// values positive, as each of a pass does, is the next one; and as the values only
/// decrease, there is one last point with both at `floor` or above. The loop on the whole
/// values, which ends there from any point before it, takes the few steps that are left.
///
/// # Panics
///
/// If `floor < 2^64`.
pub fn lehmer_step(x: u128, y: u128, floor: u128) -> Option<[u64; 4]> {
    assert!(
        floor >> 64 != 0,
        "lehmer_step: a floor of {floor:#x} is below 2^64"
    );
    if divides_fast() {
        lehmer_passes::<true, true>(x, y, floor)
    } else {
        lehmer_passes::<false, true>(x, y, floor)
    }
}

/// [`lehmer_step`] with a floor of `2^64`, for a gcd, which takes any run of Euclid's
/// steps: the matrix of the two passes, without the two or three steps that the loop on
/// the whole values would add to it. Those take as long as ten of the others.
pub(crate) fn lehmer_guess(x: u128, y: u128) -> Option<[u64; 4]> {
    if divides_fast() {
        lehmer_passes::<true, false>(x, y, 1 << 64)
    } else {
        lehmer_passes::<false, false>(x, y, 1 << 64)
    }
}

/// Whether the processor divides limbs in some 10 to 20 cycles, less than the comparisons
/// of [`limb_quotient`] take with their mispredicted branches: aarch64, and x86_64 with
/// VAES, which came to Intel's processors with Ice Lake and to AMD's with Zen 3, the
/// generations whose divider is that fast; earlier ones take from 35 to 90 cycles. On
/// x86_64 the same goes for two limbs by one, against the products of a reciprocal. It
/// moves the time alone: every quotient is exact.
#[inline(always)]
pub(crate) fn divides_fast() -> bool {
    #[cfg(target_arch = "x86_64")]
    return std::arch::is_x86_feature_detected!("vaes");
    #[cfg(not(target_arch = "x86_64"))]
    cfg!(target_arch = "aarch64")
}

/// [`lehmer_step`] if `WHOLE`, and otherwise [`lehmer_guess`] for any floor, with the
/// quotients of one limb from the processor's division or not.
fn lehmer_passes<const DIVIDE: bool, const WHOLE: bool>(
    mut x: u128,
    mut y: u128,
    floor: u128,
) -> Option<[u64; 4]> {
    if x < floor || y < floor {
        return None;
    }
    let (mut m00, mut m01, mut m10, mut m11) = (1u64, 0u64, 0u64, 1u64);
    for pass in 0..2 {
        // Both values are at least `2^64`, so `k` lies from 2 to 65, and `floor <= x | y`.
        let k = 65 - (x | y).leading_zeros();
        let (u, v, least) = (
            (x >> k) as u64,
            (y >> k) as u64,
            (floor >> k) as u64 + PASS_ROOM,
        );
        if u < least || v < least {
            break;
        }
        let [s00, s01, s10, s11] = limb_steps::<DIVIDE>(u, v, least);
        (m00, m01) = (m00 * s00 + m01 * s10, m00 * s01 + m01 * s11);
        (m10, m11) = (m10 * s00 + m11 * s10, m10 * s01 + m11 * s11);
        if !WHOLE && pass == 1 && m01 | m10 != 0 {
            return Some([m00, m01, m10, m11]);
        }
        // The results are positive and below `2^128`, so arithmetic modulo it is exact.
        let of = |s: u64, x: u128| u128::from(s).wrapping_mul(x);
        (x, y) = (
            of(s11, x).wrapping_sub(of(s01, y)),
            of(s00, y).wrapping_sub(of(s10, x)),
        );
    }
    let mut stepped = m01 | m10 != 0;
    if !WHOLE && stepped {
        return Some([m00, m01, m10, m11]);
    }
    loop {
        if x >= y {
            // The largest `q` with `x - q y >= floor`, below `2^64` as `y >= 2^64`.
            let room = x - floor;
            if room < y {
                break;
            }
            let (q, r) = wide_quotient(room, y);
            x = floor + r;
            m01 += q * m00;
            m11 += q * m10;
        } else {
            let room = y - floor;
            if room < x {
                break;
            }
            let (q, r) = wide_quotient(room, x);
            y = floor + r;
            m00 += q * m01;
            m10 += q * m11;
        }
        stepped = true;
    }
    stepped.then_some([m00, m01, m10, m11])
}

/// The least `R` with `R^2 >= 2^63`: how far above its share of the floor a pass of
/// [`lehmer_step`] keeps the top bits of the values.
const PASS_ROOM: u64 = 3_037_000_500;

/// Euclid's steps on `x` and `y`, from `least` to `2^63 - 1`, for `least >= PASS_ROOM`:
/// the matrix of the steps that keep both at `least` or above, as in [`lehmer_step`],
/// whose entries lie below `2^32`; the identity when there is none.
#[inline(always)]
fn limb_steps<const DIVIDE: bool>(mut x: u64, mut y: u64, least: u64) -> [u64; 4] {
    debug_assert!(least >= PASS_ROOM && x.min(y) >= least && (x | y) >> 63 == 0);
    let (mut m00, mut m01, mut m10, mut m11) = (1u64, 0u64, 0u64, 1u64);
    // The steps take turns: a remainder is below the value that gave it. One below `least`
    // is the last, with a quotient less by one: it leaves `r + y >= least` where `x` was,
    // and then neither value can lose the other.
    let mut skip = x < y;
    loop {
        if !skip {
            let (q, r) = limb_quotient::<DIVIDE>(x, y);
            if r < least {
                m01 += (q - 1) * m00;
                m11 += (q - 1) * m10;
                break;
            }
            x = r;
            m01 += q * m00;
            m11 += q * m10;
        }
        skip = false;
        let (q, r) = limb_quotient::<DIVIDE>(y, x);
        if r < least {
            m00 += (q - 1) * m01;
            m10 += (q - 1) * m11;
            break;
        }
        y = r;
        m00 += q * m01;
        m10 += q * m11;
    }
    [m00, m01, m10, m11]
}

/// `floor(n / d)` and `n mod d`, for `PASS_ROOM <= d <= n < 2^63`: by the processor's
/// division when `DIVIDE`, and otherwise as [`wide_quotient`] does, by three subtractions
/// at most for the quotients of 1 to 3 and from a quotient in `f64` for the others. That
/// one, below `2^32`, has three roundings of relative size `2^-53`, so it differs from `n /
/// d` by less than `2^-19`, and its integer part `g` is `q - 1`, `q` or `q + 1`. The
/// remainder of `g - 1`, below `3d`, then loses `d` at most twice.
#[inline(always)]
fn limb_quotient<const DIVIDE: bool>(n: u64, d: u64) -> (u64, u64) {
    debug_assert!(PASS_ROOM <= d && d <= n && n >> 63 == 0);
    if DIVIDE {
        return (n / d, n % d);
    }
    let r = n - d;
    if r < d {
        return (1, r);
    }
    let r = r - d;
    if r < d {
        return (2, r);
    }
    let r = r - d;
    if r < d {
        return (3, r);
    }
    let g = (n as i64 as f64 / d as i64 as f64) as i64 as u64;
    let mut q = g - 1;
    let mut r = n - q * d;
    if r >= d {
        r -= d;
        q += 1;
        if r >= d {
            r -= d;
            q += 1;
        }
    }
    (q, r)
}

/// `floor(n / d)` and `n mod d`, for `2^64 <= d <= n < 2^128`, so the quotient fits a limb.
///
/// A division of `u128` costs a call and a hardware division, from 40 to 90 cycles on some
/// cores. Quotients of 1 to 3, two steps in three of Euclid's algorithm, need at most three
/// subtractions. Otherwise `n` and `d`, shifted alike so that `n` has its top bit set, give their top
/// limbs `nt` and `dt`; when `dt >= 2^40`, `n / d` is below `2^24` and differs by less
/// than `2^-15` from the ratio of `nt` and `dt` halved, whose `f64` quotient, after three
/// roundings of relative size `2^-53`, differs by less than `2^-27` more: its integer part
/// `g` is `q - 1`, `q` or `q + 1`. The remainder of `g - 1`, below `3d`, then loses `d`
/// at most twice, which makes the quotient exact: the `f64` value is a guess that integer
/// comparisons settle, so every platform gets the same result. Quotients of `2^24` or more,
/// rare, come from a division.
#[inline(always)]
pub(crate) fn wide_quotient(n: u128, d: u128) -> (u64, u128) {
    debug_assert!(d >> 64 != 0 && d <= n);
    let r = n - d;
    if r < d {
        return (1, r);
    }
    let r = r - d;
    if r < d {
        return (2, r);
    }
    let r = r - d;
    if r < d {
        return (3, r);
    }
    let shift = n.leading_zeros();
    let (nt, dt) = ((n << shift >> 64) as u64, (d << shift >> 64) as u64);
    if dt >> 40 == 0 {
        let q = n / d;
        return (q as u64, n - q * d);
    }
    // Both halves lie below 2^63, so they convert as signed values; `g >= 1` as `n >= 2d`.
    let g = ((nt >> 1) as i64 as f64 / (dt >> 1) as i64 as f64) as i64 as u64;
    let mut q = g - 1;
    let mut r = n - u128::from(q) * d;
    if r >= d {
        r -= d;
        q += 1;
        if r >= d {
            r -= d;
            q += 1;
        }
    }
    (q, r)
}

/// `(a, b) = (m11 a - m01 b, m00 b - m10 a)` for `m = [m00, m01, m10, m11]`, over the `n`
/// limbs of `a` and `b`: the inverse of a matrix of determinant 1, applied to the vector
/// `(a; b)` (#301). Returns the limbs above the results, `(m11 a - m01 b) >> 64n` and
/// `(m00 b - m10 a) >> 64n`, modulo `2^64`: both are 0 when the results are non-negative
/// and below `2^(64 n)`, as when `M` comes from [`lehmer_step`] on the top bits of `a` and
/// `b`.
///
/// # Panics
///
/// If the lengths of `a` and `b` differ.
pub fn mat2_apply(a: &mut [u64], b: &mut [u64], m: [u64; 4]) -> (u64, u64) {
    check_pair_len("mat2_apply", a.len(), b.len());
    let [m00, m01, m10, m11] = m;
    // Each result is a product less another: the carries of the four products run apart,
    // and the borrow of each subtraction with them.
    let (mut pa, mut qa, mut pb, mut qb) = (0u64, 0u64, 0u64, 0u64);
    let (mut borrow_a, mut borrow_b) = (false, false);
    for (x, y) in a.iter_mut().zip(b.iter_mut()) {
        let (ai, bi) = (u128::from(*x), u128::from(*y));
        let p = u128::from(m11) * ai + u128::from(pa);
        let q = u128::from(m01) * bi + u128::from(qa);
        let r = u128::from(m00) * bi + u128::from(pb);
        let t = u128::from(m10) * ai + u128::from(qb);
        (pa, qa, pb, qb) = (
            (p >> 64) as u64,
            (q >> 64) as u64,
            (r >> 64) as u64,
            (t >> 64) as u64,
        );
        let (v, under1) = (p as u64).overflowing_sub(q as u64);
        let (v, under2) = v.overflowing_sub(u64::from(borrow_a));
        borrow_a = under1 | under2;
        let (w, under3) = (r as u64).overflowing_sub(t as u64);
        let (w, under4) = w.overflowing_sub(u64::from(borrow_b));
        borrow_b = under3 | under4;
        *x = v;
        *y = w;
    }
    (
        pa.wrapping_sub(qa).wrapping_sub(u64::from(borrow_a)),
        pb.wrapping_sub(qb).wrapping_sub(u64::from(borrow_b)),
    )
}

/// Shoup's product of `x` by `w`: `x w - floor(x ws / 2^64) p` modulo `2^64`. For
/// `w < p < 2^63` and `ws = floor(w 2^64 / p)`, it is `x w mod p` or that plus `p`, for
/// every `x`.
#[inline(always)]
fn shoup_product(x: u64, w: u64, ws: u64, p: u64) -> u64 {
    let q = ((u128::from(x) * u128::from(ws)) >> 64) as u64;
    x.wrapping_mul(w).wrapping_sub(q.wrapping_mul(p))
}

/// Harvey's forward butterfly, modulo `2^64`: `(x, y) -> (u + t, u + 2p - t)`, where `u`
/// is `x - 2p` when `x >= 2p`, `x` otherwise, and `t` is Shoup's product of `y` by `w`.
#[inline(always)]
fn forward_butterfly(x: u64, y: u64, w: u64, ws: u64, p: u64, two_p: u64) -> [u64; 2] {
    // The compiler makes a conditional move of this comparison, beside the subtraction.
    let u = if x >= two_p { x - two_p } else { x };
    let t = shoup_product(y, w, ws, p);
    [u.wrapping_add(t), u.wrapping_add(two_p).wrapping_sub(t)]
}

/// Harvey's backward butterfly, modulo `2^64`: `(x, y) -> (s, t)`, where `s` is `x + y`
/// less `2p` when that sum is at least `2p`, and `t` is Shoup's product of `x + 2p - y` by
/// `w`.
#[inline(always)]
fn backward_butterfly(x: u64, y: u64, w: u64, ws: u64, p: u64, two_p: u64) -> [u64; 2] {
    let s = x.wrapping_add(y);
    [
        if s >= two_p { s - two_p } else { s },
        shoup_product(x.wrapping_add(two_p).wrapping_sub(y), w, ws, p),
    ]
}

/// One level of the forward butterflies of a number-theoretic transform modulo `p`, in
/// place: Cooley and Tukey's, with Harvey's lazy reductions (#299). The points of `a` make
/// blocks of `2 half`; block `j` takes the root `w = roots[2j]` and its factor of
/// Shoup's, `ws = roots[2j + 1]`. Each point `x` of the lower half of a block, and the
/// point `y` that lies `half` places above it, become `u + t` and `u + 2p - t`, modulo
/// `2^64`: `u` is `x - 2p` when `x >= 2p`, `x` otherwise, and
/// `t = y w - floor(y ws / 2^64) p`, modulo `2^64`.
///
/// For a prime `p < 2^62`, roots `w < p` with `ws = floor(w 2^64 / p)`, and points below
/// `4p`, the points stay below `4p`, and modulo `p` the butterflies are
/// `(x, y) -> (x + w y, x - w y)`. The result is defined for every input.
///
/// # Panics
///
/// Unless `half >= 1`, the points of `a` make whole blocks of `2 half`, and `roots` holds
/// two limbs for each block.
pub fn ntt_forward_level(a: &mut [u64], roots: &[u64], half: usize, p: u64) {
    check_ntt_level("ntt_forward_level", a.len(), roots.len(), half);
    if a.is_empty() {
        return;
    }
    let two_p = p.wrapping_mul(2);
    // The blocks of two and four points, many and short, go without an inner loop.
    match half {
        1 => {
            for (pair, w) in a.chunks_exact_mut(2).zip(roots.chunks_exact(2)) {
                [pair[0], pair[1]] = forward_butterfly(pair[0], pair[1], w[0], w[1], p, two_p);
            }
        }
        2 => {
            for (quad, w) in a.chunks_exact_mut(4).zip(roots.chunks_exact(2)) {
                [quad[0], quad[2]] = forward_butterfly(quad[0], quad[2], w[0], w[1], p, two_p);
                [quad[1], quad[3]] = forward_butterfly(quad[1], quad[3], w[0], w[1], p, two_p);
            }
        }
        _ => {
            for (block, w) in a.chunks_exact_mut(2 * half).zip(roots.chunks_exact(2)) {
                let (lo, hi) = block.split_at_mut(half);
                for (x, y) in lo.iter_mut().zip(hi.iter_mut()) {
                    [*x, *y] = forward_butterfly(*x, *y, w[0], w[1], p, two_p);
                }
            }
        }
    }
}

/// One level of the backward butterflies of a number-theoretic transform modulo `p`, in
/// place: Gentleman and Sande's, with Harvey's lazy reductions (#299). The blocks and
/// roots are those of [`ntt_forward_level`]. Each point `x` of the lower half of a block,
/// and the point `y` that lies `half` places above it, become `s` and `t`: `s` is `x + y`
/// less `2p` when that sum is at least `2p`, and `t = v w - floor(v ws / 2^64) p` for
/// `v = x + 2p - y`, all modulo `2^64`.
///
/// For a prime `p < 2^62`, roots `w < p` with `ws = floor(w 2^64 / p)`, and points below
/// `2p`, the points stay below `2p`, and modulo `p` the butterflies are
/// `(x, y) -> (x + y, (x - y) w)`. The result is defined for every input.
///
/// # Panics
///
/// As [`ntt_forward_level`].
pub fn ntt_backward_level(a: &mut [u64], roots: &[u64], half: usize, p: u64) {
    check_ntt_level("ntt_backward_level", a.len(), roots.len(), half);
    if a.is_empty() {
        return;
    }
    let two_p = p.wrapping_mul(2);
    match half {
        1 => {
            for (pair, w) in a.chunks_exact_mut(2).zip(roots.chunks_exact(2)) {
                [pair[0], pair[1]] = backward_butterfly(pair[0], pair[1], w[0], w[1], p, two_p);
            }
        }
        2 => {
            for (quad, w) in a.chunks_exact_mut(4).zip(roots.chunks_exact(2)) {
                [quad[0], quad[2]] = backward_butterfly(quad[0], quad[2], w[0], w[1], p, two_p);
                [quad[1], quad[3]] = backward_butterfly(quad[1], quad[3], w[0], w[1], p, two_p);
            }
        }
        _ => {
            for (block, w) in a.chunks_exact_mut(2 * half).zip(roots.chunks_exact(2)) {
                let (lo, hi) = block.split_at_mut(half);
                for (x, y) in lo.iter_mut().zip(hi.iter_mut()) {
                    [*x, *y] = backward_butterfly(*x, *y, w[0], w[1], p, two_p);
                }
            }
        }
    }
}

/// Decimal digits per chunk of [`decimal_chunks`]: `10^19 < 2^64`, the most that one limb
/// holds whole.
pub const DECIMAL_CHUNK_DIGITS: usize = 19;

/// `10^8`, the place of the second word of eight digits of a chunk.
pub(crate) const TEN_8: u64 = 100_000_000;

/// `10^16`, the place of the top three digits of a chunk.
pub(crate) const TEN_16: u64 = 10_000_000_000_000_000;

/// `values[i] = ` the value of the [`DECIMAL_CHUNK_DIGITS`] ASCII decimal digits
/// `digits[19 i .. 19 i + 19]`, the most significant first, where `digits` holds 19 bytes
/// for each value (#302); returns whether every byte is a digit, `b'0'..=b'9'`. When one is
/// not, every value is zero.
///
/// The mirror takes the top three digits of a chunk one by one, and the other sixteen as
/// two words of eight bytes (`eight_digits`).
///
/// # Panics
///
/// Unless `digits.len() = 19 values.len()`.
pub fn decimal_chunks(values: &mut [u64], digits: &[u8]) -> bool {
    check_chunks_len("decimal_chunks", values.len(), digits.len());
    let mut valid = true;
    for (value, chunk) in values
        .iter_mut()
        .zip(digits.chunks_exact(DECIMAL_CHUNK_DIGITS))
    {
        let (v, ok) = decimal_chunk(chunk);
        *value = v;
        valid &= ok;
    }
    if !valid {
        values.fill(0);
    }
    valid
}

/// The value of a chunk of 19 ASCII digits, and whether each byte is a digit; for bytes
/// that are not, some value defined for every input.
#[inline(always)]
pub(crate) fn decimal_chunk(chunk: &[u8]) -> (u64, bool) {
    let (head, head_ok) = head_digits(chunk);
    let (high, high_ok) = eight_digits(le_word(&chunk[3..11]));
    let (low, low_ok) = eight_digits(le_word(&chunk[11..19]));
    let value = head
        .wrapping_mul(TEN_16)
        .wrapping_add(high.wrapping_mul(TEN_8))
        .wrapping_add(low);
    (value, head_ok & high_ok & low_ok)
}

/// The value of the top three digits of a chunk, and whether the three bytes are digits.
#[inline(always)]
pub(crate) fn head_digits(chunk: &[u8]) -> (u64, bool) {
    let [a, b, c] = [chunk[0], chunk[1], chunk[2]].map(|x| x.wrapping_sub(b'0'));
    let value = u64::from(a) * 100 + u64::from(b) * 10 + u64::from(c);
    (value, (a <= 9) & (b <= 9) & (c <= 9))
}

/// The little-endian word of eight bytes.
#[inline(always)]
fn le_word(bytes: &[u8]) -> u64 {
    let mut word = [0; 8];
    word.copy_from_slice(bytes);
    u64::from_le_bytes(word)
}

/// The value of the eight ASCII digits of a little-endian word, whose low byte holds the
/// most significant digit, and whether each byte is a digit: products within the word, as
/// fast_float's `parse_eight_digits_unrolled` does. Less `0x30` in each byte, a product
/// by 10 and a shift by 8 put `10 d_0 + d_1` in the low byte of the first 16-bit lane, and
/// so on; two products by `100 + 10^6 2^32` and by `1 + 10^4 2^32` then gather the four
/// pairs into the high half. A byte lies in `0x30..=0x39` when adding `0x46` leaves its top
/// bit clear and so does subtracting `0x30`: at the lowest byte that is not a digit, the
/// bytes below it neither carry nor borrow, so one of the two sets its top bit.
#[inline(always)]
pub(crate) fn eight_digits(word: u64) -> (u64, bool) {
    let valid = (word.wrapping_add(0x4646_4646_4646_4646)
        | word.wrapping_sub(0x3030_3030_3030_3030))
        & 0x8080_8080_8080_8080
        == 0;
    let v = word.wrapping_sub(0x3030_3030_3030_3030);
    let v = v.wrapping_mul(10).wrapping_add(v >> 8);
    const MASK: u64 = 0x0000_00ff_0000_00ff;
    let v = (v & MASK)
        .wrapping_mul(0x000f_4240_0000_0064)
        .wrapping_add(((v >> 16) & MASK).wrapping_mul(0x0000_2710_0000_0001))
        >> 32;
    (v, valid)
}

// ---------------------------------------------------------------------------
// Modular powers by batches
// ---------------------------------------------------------------------------

/// `-n^(-1) mod 2^64` for an odd `n`, by Newton's iteration: `n` is its own inverse modulo
/// `2^3`, and each step doubles the bits that are right.
#[inline]
pub(crate) fn neg_inv_u64(n: u64) -> u64 {
    debug_assert!(n & 1 == 1);
    let mut inv = n;
    for _ in 0..5 {
        inv = inv.wrapping_mul(2u64.wrapping_sub(n.wrapping_mul(inv)));
    }
    inv.wrapping_neg()
}

/// Montgomery's product `a b / 2^64 mod n` for an odd `n`, `a b < 2^64 n` and
/// `neg_inv = -n^(-1) mod 2^64`: the result is below `n`.
#[inline]
fn mont_mul(a: u64, b: u64, n: u64, neg_inv: u64) -> u64 {
    let t = u128::from(a) * u128::from(b);
    let m = (t as u64).wrapping_mul(neg_inv);
    let (sum, carry) = t.overflowing_add(u128::from(m) * u128::from(n));
    let res = (sum >> 64) as u64;
    if carry || res >= n {
        res.wrapping_sub(n)
    } else {
        res
    }
}

/// One modulus of [`powmod_batch`]: the modulus, `-n^(-1) mod 2^64`, the Montgomery form
/// of 1, `2^64 mod n`, and that of the base.
#[derive(Clone, Copy, Default)]
struct PowLane {
    n: u64,
    neg_inv: u64,
    one: u64,
    base: u64,
}

impl PowLane {
    /// The lane of `base mod n`. The form of the base is `one + one` for 2; below `2^32`,
    /// `(base mod n) one` fits in 64 bits; above, it is Montgomery's product of `base` by
    /// `2^128 mod n`, which also reduces `base` (`base 2^128 mod n < 2^64 n`).
    #[inline]
    fn new(n: u64, base: u64) -> Self {
        let neg_inv = neg_inv_u64(n);
        let one = n.wrapping_neg() % n;
        let base = if base == 2 {
            let (two, over) = one.overflowing_add(one);
            if over || two >= n {
                two.wrapping_sub(n)
            } else {
                two
            }
        } else if n >> 32 == 0 {
            base % n * one % n
        } else {
            let r2 = (u128::from(one) * u128::from(one) % u128::from(n)) as u64;
            mont_mul(base, r2, n, neg_inv)
        };
        PowLane {
            n,
            neg_inv,
            one,
            base,
        }
    }
}

/// The bits of a window of [`window_powers`].
const WINDOW: u32 = 3;

/// The powers of `L` lanes side by side, in the forms of their lanes; the chains of the
/// lanes are independent, so the processor overlaps their products. The base 2 takes
/// [`doubling_powers`], any other [`window_powers`].
#[inline]
fn pow_lanes<const L: usize>(lanes: &[PowLane; L], exps: &[u64; L], two: bool) -> [u64; L] {
    let top = exps
        .iter()
        .map(|e| 64 - e.leading_zeros())
        .max()
        .unwrap_or(0);
    let acc = if top == 0 {
        lanes.map(|lane| lane.one)
    } else if two {
        doubling_powers(lanes, exps, top)
    } else {
        window_powers(lanes, exps, top)
    };
    // Out of the form: a product by 1.
    let mut out = [0; L];
    for j in 0..L {
        out[j] = mont_mul(acc[j], 1, lanes[j].n, lanes[j].neg_inv);
    }
    out
}

/// The powers of 2 by the exponents of `top >= 1` bits at most, from the top bit down: each
/// bit squares every power and doubles those whose exponent has the bit, an addition and a
/// subtraction kept by a mask, with no branch.
#[inline]
fn doubling_powers<const L: usize>(lanes: &[PowLane; L], exps: &[u64; L], top: u32) -> [u64; L] {
    let mut acc = lanes.map(|lane| lane.one);
    for bit in (0..top).rev() {
        for j in 0..L {
            let PowLane { n, neg_inv, .. } = lanes[j];
            let square = mont_mul(acc[j], acc[j], n, neg_inv);
            let (twice, over) = square.overflowing_add(square);
            let twice = if over || twice >= n {
                twice.wrapping_sub(n)
            } else {
                twice
            };
            let mask = 0u64.wrapping_sub((exps[j] >> bit) & 1);
            acc[j] = (twice & mask) | (square & !mask);
        }
    }
    acc
}

/// The powers of any base by the exponents of `top >= 1` bits at most, by windows of
/// [`WINDOW`] bits from the top: each window squares every power `WINDOW` times, then
/// multiplies it by the power of the base that its digit names, read from a table of the
/// `2^WINDOW` first powers, the form of 1 for the digit 0. A load at the digit takes the
/// place of a branch; over 40 to 64 bits, windows of 3 bits take the fewest products, 58
/// for 40 bits and 86 for 62, where one bit at a time takes 80 and 124.
#[inline]
fn window_powers<const L: usize>(lanes: &[PowLane; L], exps: &[u64; L], top: u32) -> [u64; L] {
    const DIGITS: usize = 1 << WINDOW;
    const MASK: u64 = DIGITS as u64 - 1;
    let mut table = [[0u64; DIGITS]; L];
    for j in 0..L {
        table[j][0] = lanes[j].one;
        table[j][1] = lanes[j].base;
    }
    for d in 2..DIGITS {
        for j in 0..L {
            let PowLane {
                n, neg_inv, base, ..
            } = lanes[j];
            table[j][d] = mont_mul(table[j][d - 1], base, n, neg_inv);
        }
    }
    // The top window holds the top bits, `top mod WINDOW` of them or a whole window; the
    // power starts at its entry, with no squaring of 1.
    let windows = top.div_ceil(WINDOW);
    let mut acc = [0u64; L];
    for j in 0..L {
        acc[j] = table[j][((exps[j] >> ((windows - 1) * WINDOW)) & MASK) as usize];
    }
    for w in (0..windows - 1).rev() {
        for _ in 0..WINDOW {
            for j in 0..L {
                acc[j] = mont_mul(acc[j], acc[j], lanes[j].n, lanes[j].neg_inv);
            }
        }
        for j in 0..L {
            let digit = ((exps[j] >> (w * WINDOW)) & MASK) as usize;
            acc[j] = mont_mul(acc[j], table[j][digit], lanes[j].n, lanes[j].neg_inv);
        }
    }
    acc
}

/// `out[i] = (base mod moduli[i])^exps[i] mod moduli[i]`, for odd moduli of at least 3
/// (`x^0 = 1`): the modular powers of one base over a batch of moduli, as the power
/// residues of `ceexp_core` take them.
///
/// Montgomery's powering with `R = 2^64`, four lanes side by side and the rest one by
/// one (`pow_lanes`): for the base 2 one bit at a time with doublings, for any other by
/// windows of `WINDOW` bits.
///
/// # Panics
///
/// If `out`, `exps` and `moduli` differ in length, or a modulus is even or below 3.
pub fn powmod_batch(out: &mut [u64], base: u64, exps: &[u64], moduli: &[u64]) {
    check_powmod("powmod_batch", out.len(), exps.len(), moduli);
    let two = base == 2;
    let mut out_quads = out.chunks_exact_mut(4);
    let mut exp_quads = exps.chunks_exact(4);
    let mut mod_quads = moduli.chunks_exact(4);
    for ((o, e), m) in (&mut out_quads).zip(&mut exp_quads).zip(&mut mod_quads) {
        let lanes = [0, 1, 2, 3].map(|j| PowLane::new(m[j], base));
        o.copy_from_slice(&pow_lanes(&lanes, &[e[0], e[1], e[2], e[3]], two));
    }
    for ((o, &e), &m) in out_quads
        .into_remainder()
        .iter_mut()
        .zip(exp_quads.remainder())
        .zip(mod_quads.remainder())
    {
        *o = pow_lanes(&[PowLane::new(m, base)], &[e], two)[0];
    }
}

#[cfg(test)]
mod tests {
    //! The kernels against an independent oracle: schoolbook arithmetic on 32-bit
    //! halves, in `u64` accumulators, with no 128-bit arithmetic.

    use super::*;

    const MAX: u64 = u64::MAX;
    /// Random inputs per length; Miri, which interprets the code, runs a few.
    const ROUNDS: usize = if cfg!(miri) { 3 } else { 40 };

    /// A deterministic source of limbs (splitmix64), biased towards the extremes that
    /// make carries ripple.
    struct Limbs(u64);

    impl Limbs {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        }

        fn limb(&mut self) -> u64 {
            match self.next() % 8 {
                0 => 0,
                1 => MAX,
                2 => MAX - 1,
                3 => 1,
                _ => self.next(),
            }
        }

        fn vec(&mut self, n: usize) -> Vec<u64> {
            (0..n).map(|_| self.limb()).collect()
        }
    }

    fn halves(limbs: &[u64]) -> Vec<u64> {
        limbs
            .iter()
            .flat_map(|&l| [l & 0xffff_ffff, l >> 32])
            .collect()
    }

    fn join(halves: &[u64]) -> Vec<u64> {
        halves
            .chunks(2)
            .map(|pair| pair[0] | (pair[1] << 32))
            .collect()
    }

    /// `a + b` (sign +1) or `a - b` modulo `2^(32 len)` (sign -1), and the final carry
    /// or borrow, on 32-bit halves.
    fn oracle_add_sub(a: &[u64], b: &[u64], subtract: bool) -> (Vec<u64>, u64) {
        let (a, b) = (halves(a), halves(b));
        let mut out = Vec::with_capacity(a.len());
        let mut carry = 0u64;
        for (&x, &y) in a.iter().zip(&b) {
            if subtract {
                let t = (x | 1 << 32) - y - carry;
                out.push(t & 0xffff_ffff);
                carry = u64::from(t >> 32 == 0);
            } else {
                let t = x + y + carry;
                out.push(t & 0xffff_ffff);
                carry = t >> 32;
            }
        }
        (join(&out), carry)
    }

    /// `r + sign * a * b` as `n + 1` limbs (the last one is the carry or the borrow),
    /// on 32-bit halves.
    fn oracle_mul(r: &[u64], a: &[u64], b: u64, sign: i8) -> (Vec<u64>, u64) {
        let (a, b) = (halves(a), [b & 0xffff_ffff, b >> 32]);
        let n = a.len();
        // The product a * b on n + 2 halves.
        let mut prod = vec![0u64; n + 2];
        for (j, &bj) in b.iter().enumerate() {
            let mut carry = 0u64;
            for (i, &ai) in a.iter().enumerate() {
                let t = ai * bj + prod[i + j] + carry;
                prod[i + j] = t & 0xffff_ffff;
                carry = t >> 32;
            }
            prod[n + j] += carry;
        }
        let mut acc = halves(r);
        acc.extend([0, 0]);
        let (sum, _) = oracle_add_sub(&join(&acc), &join(&prod), sign < 0);
        let high = sum[sum.len() - 1];
        let low = sum[..sum.len() - 1].to_vec();
        // As a limb to subtract, the borrow is the two's complement of the top limb.
        let carry = if sign < 0 { high.wrapping_neg() } else { high };
        (low, carry)
    }

    fn lengths() -> impl Iterator<Item = usize> {
        [0, 1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 31, 64, 65].into_iter()
    }

    /// The product `a b` on 32-bit halves, as `a.len() + b.len()` limbs.
    fn oracle_product(a: &[u64], b: &[u64]) -> Vec<u64> {
        let (a, b) = (halves(a), halves(b));
        let mut prod = vec![0u64; a.len() + b.len()];
        for (j, &bj) in b.iter().enumerate() {
            let mut carry = 0u64;
            for (i, &ai) in a.iter().enumerate() {
                // At most (2^32 - 1)^2 + 2 (2^32 - 1) = 2^64 - 1.
                let t = ai * bj + prod[i + j] + carry;
                prod[i + j] = t & 0xffff_ffff;
                carry = t >> 32;
            }
            prod[a.len() + j] = carry;
        }
        join(&prod)
    }

    #[test]
    fn add_and_sub_match_the_oracle() {
        let mut rng = Limbs(1);
        for n in lengths() {
            for _ in 0..ROUNDS {
                let (a, b) = (rng.vec(n), rng.vec(n));
                for subtract in [false, true] {
                    let (want, carry) = oracle_add_sub(&a, &b, subtract);
                    let mut r = vec![0; n];
                    let mut inplace = a.clone();
                    let (got, got_in) = if subtract {
                        (sub_n(&mut r, &a, &b), sub_n_in(&mut inplace, &b))
                    } else {
                        (add_n(&mut r, &a, &b), add_n_in(&mut inplace, &b))
                    };
                    assert_eq!((&r, got), (&want, carry), "n = {n}, subtract = {subtract}");
                    assert_eq!((&inplace, got_in), (&want, carry));
                }
            }
        }
    }

    #[test]
    fn multiply_by_a_limb_matches_the_oracle() {
        let mut rng = Limbs(2);
        for n in lengths() {
            for _ in 0..ROUNDS {
                let (a, r, b) = (rng.vec(n), rng.vec(n), rng.limb());
                let zero = vec![0; n];
                let (want, carry) = oracle_mul(&zero, &a, b, 1);
                let mut out = vec![0; n];
                assert_eq!(mul_1(&mut out, &a, b), carry);
                assert_eq!(out, want);
                let mut inplace = a.clone();
                assert_eq!(mul_1_in(&mut inplace, b), carry);
                assert_eq!(inplace, want);

                let (want, carry) = oracle_mul(&r, &a, b, 1);
                let mut acc = r.clone();
                assert_eq!(addmul_1(&mut acc, &a, b), carry, "addmul_1, n = {n}");
                assert_eq!(acc, want);

                let (want, borrow) = oracle_mul(&r, &a, b, -1);
                let mut acc = r.clone();
                assert_eq!(submul_1(&mut acc, &a, b), borrow, "submul_1, n = {n}");
                assert_eq!(acc, want);
            }
        }
    }

    #[test]
    fn carries_ripple_through_every_limb() {
        for n in lengths().filter(|&n| n > 0) {
            let ones = vec![MAX; n];
            let mut one = vec![0; n];
            one[0] = 1;
            let mut r = vec![0; n];
            assert_eq!(add_n(&mut r, &ones, &one), 1);
            assert!(r.iter().all(|&l| l == 0));
            assert_eq!(sub_n(&mut r, &vec![0; n], &one), 1);
            assert_eq!(r, ones);
            // (2^(64 n) - 1) (2^64 - 1) + (2^(64 n) - 1) = (2^(64 n) - 1) 2^64.
            let mut acc = ones.clone();
            assert_eq!(addmul_1(&mut acc, &ones, MAX), MAX);
            let mut shifted = vec![0; n];
            shifted[1..].fill(MAX);
            assert_eq!(acc, shifted);
            // 0 - (2^(64 n) - 1) (2^64 - 1): the largest product, and every limb borrows.
            let mut acc = vec![0; n];
            let borrow = submul_1(&mut acc, &ones, MAX);
            let (want, want_borrow) = oracle_mul(&vec![0; n], &ones, MAX, -1);
            assert_eq!((acc, borrow), (want, want_borrow));
        }
    }

    #[test]
    fn products_match_the_oracle() {
        let mut rng = Limbs(3);
        let short = [0, 1, 2, 3, 4, 5, 7, 8, 9, 16, 17];
        for n in lengths() {
            for &m in &short {
                for _ in 0..ROUNDS / 8 + 1 {
                    let (a, b) = (rng.vec(n), rng.vec(m));
                    let want = oracle_product(&a, &b);
                    let mut rp = rng.vec(n + m);
                    mul_basecase(&mut rp, &a, &b);
                    assert_eq!(rp, want, "mul_basecase, {n} by {m} limbs");
                    mul_basecase(&mut rp, &b, &a);
                    assert_eq!(rp, want, "mul_basecase, {m} by {n} limbs");
                }
            }
            for _ in 0..ROUNDS / 4 + 1 {
                let a = rng.vec(n);
                let mut rp = rng.vec(2 * n);
                sqr_basecase(&mut rp, &a);
                assert_eq!(rp, oracle_product(&a, &a), "sqr_basecase, {n} limbs");
            }
        }
        // The largest square: every cross product and every doubling carries.
        for n in lengths() {
            let ones = vec![MAX; n];
            let mut rp = vec![0; 2 * n];
            sqr_basecase(&mut rp, &ones);
            assert_eq!(rp, oracle_product(&ones, &ones));
        }
    }

    #[test]
    fn the_diagonal_step_matches_the_oracle() {
        let mut rng = Limbs(4);
        for n in lengths() {
            for _ in 0..ROUNDS {
                let (r, a) = (rng.vec(2 * n), rng.vec(n));
                // 2 r + the squares of the limbs of a at the even positions, and the
                // carry.
                let (doubled, c1) = oracle_add_sub(&r, &r, false);
                let diag: Vec<u64> = a.iter().flat_map(|&x| oracle_product(&[x], &[x])).collect();
                let (want, c2) = oracle_add_sub(&doubled, &diag, false);
                let mut got = r.clone();
                assert_eq!(sqr_diag_addlsh1(&mut got, &a), c1 + c2, "n = {n}");
                assert_eq!(got, want);
            }
            // 2 (2^(128 n) - 1) + the largest squares: the carry out is 2.
            if n > 0 {
                let mut got = vec![MAX; 2 * n];
                assert_eq!(sqr_diag_addlsh1(&mut got, &vec![MAX; n]), 2);
            }
        }
    }

    #[test]
    fn shifts_match_the_oracle() {
        let mut rng = Limbs(5);
        for n in lengths() {
            for shift in 1..64 {
                let a = rng.vec(n);
                // a 2^shift, and a 2^(64 - shift), whose top n limbs are a >> shift.
                let up = oracle_product(&a, &[1 << shift]);
                let down = oracle_product(&a, &[1 << (64 - shift)]);
                let mut r = rng.vec(n);
                assert_eq!(
                    shl_bits(&mut r, &a, shift),
                    up[n],
                    "n = {n}, shift = {shift}"
                );
                assert_eq!(r, up[..n]);
                assert_eq!(
                    shr_bits(&mut r, &a, shift),
                    down[0],
                    "n = {n}, shift = {shift}"
                );
                assert_eq!(r, down[1..]);
            }
        }
    }

    /// Divisors at the edges of the normalization, and random ones of every bit length.
    fn divisors(rng: &mut Limbs) -> Vec<u64> {
        let mut ds = vec![
            1,
            2,
            3,
            5,
            7,
            10,
            1 << 32,
            (1 << 32) + 1,
            1 << 63,
            (1 << 63) + 1,
            MAX - 1,
            MAX,
        ];
        ds.extend([10_000_000_000_000_000_000, 1_000_000_000_000_000_000]);
        ds.extend((1..=64).map(|bits| (rng.next() >> (64 - bits)) | 1 << (bits - 1)));
        ds
    }

    #[test]
    fn the_reciprocal_matches_its_definition() {
        let mut rng = Limbs(6);
        for d in divisors(&mut rng).into_iter().filter(|d| d >> 63 == 1) {
            let v = invert_limb(d);
            // (2^64 + v) d <= 2^128 - 1 < (2^64 + v + 1) d, with the product on halves.
            let p = oracle_product(&[v, 1], &[d]);
            assert_eq!(p[2], 0, "d = {d:#x}");
            let low = u128::from(p[0]) | u128::from(p[1]) << 64;
            assert!(u128::MAX - low < u128::from(d), "d = {d:#x}");
        }
    }

    #[test]
    fn the_reciprocal_matches_a_division_at_every_entry_of_its_table() {
        // The definition, by a division of two limbs by one whose quotient fits in a limb.
        let divided = |d: u64| ((u128::from(!d) << 64 | u128::from(MAX)) / u128::from(d)) as u64;
        let mut rng = Limbs(8);
        let draws = if cfg!(miri) { 1 } else { 4_096 };
        for top in 256u64..512 {
            // The ends of the entry, and of the top 40 bits that the iteration reads.
            let low = top << 55;
            let high = low | ((1 << 55) - 1);
            let mut ds = vec![
                low,
                low + 1,
                high - 1,
                high,
                low | ((1 << 24) - 1),
                low | 1 << 24,
            ];
            ds.extend((0..draws).map(|_| low | rng.next() >> 9));
            for d in ds {
                assert_eq!(invert_limb(d), divided(d), "d = {d:#x}");
            }
        }
    }

    #[test]
    fn division_by_a_limb_matches_its_definition() {
        let mut rng = Limbs(7);
        for d in divisors(&mut rng) {
            for n in lengths() {
                for _ in 0..ROUNDS / 8 + 1 {
                    let a = rng.vec(n);
                    let mut q = rng.vec(n);
                    let rem = divrem_1(&mut q, &a, d);
                    assert!(rem < d, "n = {n}, d = {d:#x}");
                    // q d + rem = a, on halves: the sum has a zero top limb.
                    let mut rem_limbs = vec![0; n + 1];
                    rem_limbs[0] = rem;
                    let (sum, carry) = oracle_add_sub(&oracle_product(&q, &[d]), &rem_limbs, false);
                    assert_eq!((carry, sum[n]), (0, 0), "n = {n}, d = {d:#x}");
                    assert_eq!(sum[..n], a, "n = {n}, d = {d:#x}");
                }
            }
        }
    }

    #[test]
    fn exact_division_by_3_matches_its_definition() {
        let mut rng = Limbs(8);
        for n in lengths() {
            for round in 0..ROUNDS {
                let mut a = rng.vec(n);
                if round % 2 == 0 && n > 0 {
                    // A multiple of 3: 3 times a number below 2^(64 n - 2).
                    let mut third = rng.vec(n);
                    third[n - 1] >>= 2;
                    let product = oracle_product(&third, &[3]);
                    assert_eq!(product[n], 0);
                    a = product[..n].to_vec();
                }
                // a mod 3 is the sum of the limbs modulo 3, since 2^64 = 1 modulo 3.
                let want = a.iter().map(|&l| l % 3).sum::<u64>() % 3;
                let mut q = rng.vec(n);
                assert_eq!(divexact_by3(&mut q, &a), want, "n = {n}");
                // 3 q = a + c 2^(64 n), with c = 3 - a mod 3 when 3 does not divide a.
                let p = oracle_product(&q, &[3]);
                assert_eq!(p[..n], a, "n = {n}");
                if n > 0 {
                    assert_eq!(p[n], (3 - want) % 3, "n = {n}");
                }
            }
            // The largest number: 2^(64 n) - 1 = 0 modulo 3, and every limb borrows.
            let ones = vec![MAX; n];
            let mut q = vec![0; n];
            assert_eq!(divexact_by3(&mut q, &ones), 0);
            assert!(q.iter().all(|&l| l == MAX / 3));
        }
    }

    /// `x` as two limbs.
    fn limbs_of(x: u128) -> [u64; 2] {
        [x as u64, (x >> 64) as u64]
    }

    /// Checks what [`lehmer_step`] promises for `x`, `y` and `floor`; returns whether it
    /// stepped.
    fn check_lehmer_step(x: u128, y: u128, floor: u128) -> bool {
        let Some([m00, m01, m10, m11]) = lehmer_step(x, y, floor) else {
            // No step: a value below the floor, or neither can lose the other.
            assert!(
                x < floor || y < floor || x.abs_diff(y) < floor,
                "{x:#x} {y:#x}"
            );
            return false;
        };
        // Determinant 1; the products of two limbs are exact in `u128`.
        let (m00w, m01w, m10w, m11w) = (
            u128::from(m00),
            u128::from(m01),
            u128::from(m10),
            u128::from(m11),
        );
        assert_eq!(m00w * m11w - m01w * m10w, 1, "{x:#x} {y:#x} {floor:#x}");
        // `x'` and `y'` lie in `[floor, 2^128)`, so wrapping arithmetic gives them exactly;
        // then `(x; y) = M (x'; y')`, on 32-bit halves.
        let xr = m11w.wrapping_mul(x).wrapping_sub(m01w.wrapping_mul(y));
        let yr = m00w.wrapping_mul(y).wrapping_sub(m10w.wrapping_mul(x));
        assert!(xr >= floor && yr >= floor, "{x:#x} {y:#x} {floor:#x}");
        assert!(
            xr.abs_diff(yr) < floor,
            "a step was left: {x:#x} {y:#x} {floor:#x}"
        );
        for (value, first, second) in [(x, m00, m01), (y, m10, m11)] {
            let (s, carry) = oracle_add_sub(
                &oracle_product(&[first], &limbs_of(xr)),
                &oracle_product(&[second], &limbs_of(yr)),
                false,
            );
            assert_eq!(
                (&s[..], carry),
                (&[value as u64, (value >> 64) as u64, 0][..], 0)
            );
        }
        true
    }

    #[test]
    fn lehmer_steps_reach_their_floor_and_stop_there() {
        let mut rng = Limbs(0x401);
        let rounds = if cfg!(miri) { 60 } else { 40_000 };
        let mut stepped = 0;
        for _ in 0..rounds {
            let x = u128::from(rng.next() | 1 << 63) << 64 | u128::from(rng.next());
            let y = match rng.next() % 5 {
                0 => x - u128::from(rng.next()),
                1 => x >> (rng.next() % 66),
                2 => x,
                _ => u128::from(rng.next()) << 64 | u128::from(rng.next()),
            };
            let floor = match rng.next() % 3 {
                0 => 1 << 64,
                1 => (1 << 64) + (1 << (rng.next() % 127)),
                _ => u128::from(rng.limb()) << 64 | u128::from(rng.limb()),
            }
            .max(1 << 64);
            stepped += usize::from(check_lehmer_step(x, y, floor));
            stepped += usize::from(check_lehmer_step(y, x, floor));
        }
        assert!(stepped > rounds / 2, "{stepped} steps");
        // Consecutive Fibonacci numbers take one subtraction a step, the longest run.
        let (mut x, mut y) = (1u128, 1u128);
        while let Some(z) = x.checked_add(y) {
            (x, y) = (y, z);
        }
        assert!(check_lehmer_step(y, x, 1 << 64));
        let Some([m00, m01, m10, m11]) = lehmer_step(y, x, 1 << 64) else {
            unreachable!()
        };
        assert!(m00.max(m01).max(m10).max(m11) > 1 << 60, "a short run");
        // Values at the floor, or below it, step no more.
        assert_eq!(lehmer_step(1 << 64, 1 << 64, 1 << 64), None);
        assert_eq!(lehmer_step(u128::MAX, (1 << 64) - 1, 1 << 64), None);
        assert_eq!(lehmer_step(u128::MAX, 1 << 64, u128::MAX), None);
    }

    /// The steps of [`lehmer_step`] on the whole values alone, with a division each.
    fn whole_steps(mut x: u128, mut y: u128, floor: u128) -> Option<[u64; 4]> {
        if x < floor || y < floor {
            return None;
        }
        let mut m = [1u64, 0, 0, 1];
        loop {
            // The larger loses `q` times the smaller, and its column of `M` gains it.
            let q = (x.max(y) - floor) / x.min(y);
            if q == 0 {
                return (m != [1, 0, 0, 1]).then_some(m);
            }
            let k = q as u64;
            if x >= y {
                x -= q * y;
                (m[1], m[3]) = (m[1] + k * m[0], m[3] + k * m[2]);
            } else {
                y -= q * x;
                (m[0], m[2]) = (m[0] + k * m[1], m[2] + k * m[3]);
            }
        }
    }

    /// Checks that the passes on one limb, with either quotient, take [`whole_steps`], and
    /// that a guess takes the first of them.
    fn check_passes(x: u128, y: u128, floor: u128) {
        fn check<const DIVIDE: bool>(x: u128, y: u128, floor: u128) {
            let want = whole_steps(x, y, floor);
            let inputs = format!("{DIVIDE} {x:#x} {y:#x} {floor:#x}");
            assert_eq!(lehmer_passes::<DIVIDE, true>(x, y, floor), want, "{inputs}");
            let guess = lehmer_passes::<DIVIDE, false>(x, y, floor);
            assert_eq!(guess.is_some(), want.is_some(), "{inputs}");
            let Some([m00, m01, m10, m11]) = guess else {
                return;
            };
            let of = |m: u64, x: u128| u128::from(m).wrapping_mul(x);
            let (u, v) = (
                of(m11, x).wrapping_sub(of(m01, y)),
                of(m00, y).wrapping_sub(of(m10, x)),
            );
            assert!(u >= floor && v >= floor, "{inputs}");
            let [s00, s01, s10, s11] = whole_steps(u, v, floor).unwrap_or([1, 0, 0, 1]);
            let whole = [
                m00 * s00 + m01 * s10,
                m00 * s01 + m01 * s11,
                m10 * s00 + m11 * s10,
                m10 * s01 + m11 * s11,
            ];
            assert_eq!(Some(whole), want, "{inputs}");
        }
        check::<true>(x, y, floor);
        check::<false>(x, y, floor);
    }

    #[test]
    fn passes_on_one_limb_take_the_steps_of_the_whole_values() {
        let mut rng = Limbs(0x517);
        let wide = |rng: &mut Limbs| u128::from(rng.next()) << 64 | u128::from(rng.next());
        for _ in 0..if cfg!(miri) { 40 } else { 30_000 } {
            // Values and floors of every length, and values of long runs of zeros and ones.
            let x = wide(&mut rng) >> (rng.next() % 64);
            let z = u128::from(rng.limb()) << 64 | u128::from(rng.limb());
            let y = match rng.next() % 6 {
                0 => x ^ u128::from(rng.next() >> (rng.next() % 64)),
                1 => x >> (rng.next() % 70),
                // A quotient of any length in the first steps.
                2 => x / u128::from(rng.next() >> (rng.next() % 64) | 1),
                3 => z,
                _ => wide(&mut rng) >> (rng.next() % 64),
            };
            let floor = match rng.next() % 4 {
                0 => x.min(y) >> (rng.next() % 40),
                1 => (1 << 64) + (1 << (rng.next() % 127)),
                _ => 1 << 64,
            };
            check_passes(x, y, floor.max(1 << 64));
            check_passes(y, x, floor.max(1 << 64));
        }
        // Values that agree in their top limb or differ by one, and the ends of the ranges.
        let ends = [
            1 << 64,
            (1 << 64) + 1,
            (1 << 65) - 1,
            1 << 65,
            1 << 95,
            1 << 96,
            1 << 127,
        ];
        for &x in &ends {
            for &y in &ends {
                for (x, y) in [
                    (x, y),
                    (u128::MAX, y),
                    (u128::MAX, y - 1),
                    (u128::MAX - x, y + 1),
                ] {
                    for floor in [1 << 64, (1 << 64) + 1, x.min(y).max(1 << 64), 1 << 126] {
                        check_passes(x, y, floor);
                    }
                }
            }
        }
        // Consecutive Fibonacci numbers and those a step apart, of every length.
        let (mut x, mut y) = (1u128, 1u128);
        while let Some(z) = x.checked_add(y) {
            check_passes(z, y, 1 << 64);
            check_passes(x, z, 1 << 64);
            (x, y) = (y, z);
        }
    }

    #[test]
    fn quotients_of_one_limb_are_exact() {
        let mut rng = Limbs(0x518);
        let top = (1u64 << 63) - 1;
        let check = |n: u64, d: u64| {
            if (PASS_ROOM..=n).contains(&d) && n <= top {
                let want = (n / d, n % d);
                assert_eq!(limb_quotient::<true>(n, d), want, "{n} / {d}");
                assert_eq!(limb_quotient::<false>(n, d), want, "{n} / {d}");
            }
        };
        let mut divisors = vec![PASS_ROOM, PASS_ROOM + 1, top / 2, top / 3, top - 1, top];
        for bits in [32, 33, 40, 52, 53, 54, 61, 62] {
            divisors.extend([(1 << bits) - 1, 1 << bits, (1 << bits) + 1]);
        }
        let draws = if cfg!(miri) { 20 } else { 4_000 };
        divisors.extend((0..draws).map(|_| (rng.next() >> (1 + rng.next() % 31)).max(PASS_ROOM)));
        for d in divisors {
            let last = top / d;
            let quotients = [
                1,
                2,
                3,
                4,
                5,
                6,
                7,
                8,
                9,
                last / 2,
                last - last / 3,
                last - 1,
                last,
            ];
            for q in quotients.into_iter().filter(|q| (1..=last).contains(q)) {
                // Both sides of each multiple, where a quotient in `f64` rounds across.
                for n in [q * d - 1, q * d, q * d + d / 2, q * d + (d - 1)] {
                    check(n, d);
                }
            }
            check(top, d);
            check(d + rng.next() % (top - d + 1), d);
        }
    }

    #[test]
    fn mat2_apply_matches_the_oracle() {
        let mut rng = Limbs(0x402);
        for n in lengths() {
            for _ in 0..ROUNDS {
                let (a, b) = (rng.vec(n), rng.vec(n));
                let m = [rng.limb(), rng.limb(), rng.limb(), rng.limb()];
                let (mut x, mut y) = (a.clone(), b.clone());
                let top = mat2_apply(&mut x, &mut y, m);
                // `p u - q v` modulo `B^(n + 1)`.
                let difference = |p: &[u64], u: u64, q: &[u64], v: u64| {
                    let (mut pu, high) = oracle_mul(&vec![0; n], p, u, 1);
                    pu.push(high);
                    let (mut qv, high) = oracle_mul(&vec![0; n], q, v, 1);
                    qv.push(high);
                    oracle_add_sub(&pu, &qv, true).0
                };
                let want_a = difference(&a, m[3], &b, m[1]);
                let want_b = difference(&b, m[0], &a, m[2]);
                assert_eq!((&x[..], top.0), (&want_a[..n], want_a[n]), "n = {n}");
                assert_eq!((&y[..], top.1), (&want_b[..n], want_b[n]), "n = {n}");
            }
        }
    }

    #[test]
    fn the_matrix_of_a_lehmer_step_reduces_whole_numbers() {
        let mut rng = Limbs(0x403);
        let mut reduced = 0;
        for n in [2usize, 3, 4, 9, 33] {
            for _ in 0..ROUNDS {
                let (mut a, mut b) = (rng.vec(n), rng.vec(n));
                a[n - 1] |= 1 << 63;
                b[n - 1] = b[n - 1].max(1 << 40);
                let top = |v: &[u64]| u128::from(v[n - 1]) << 64 | u128::from(v[n - 2]);
                let Some(m) = lehmer_step(top(&a), top(&b), 1 << 64) else {
                    continue;
                };
                let (mut x, mut y) = (a.clone(), b.clone());
                assert_eq!(mat2_apply(&mut x, &mut y, m), (0, 0));
                // `(a; b) = M (x; y)`, on 32-bit halves.
                for (value, first, second) in [(&a, m[0], m[1]), (&b, m[2], m[3])] {
                    let (s, carry) = oracle_add_sub(
                        &oracle_product(&[first], &x),
                        &oracle_product(&[second], &y),
                        false,
                    );
                    assert_eq!(carry, 0);
                    assert_eq!((&s[..n], s[n]), (&value[..], 0));
                }
                assert!(x[n - 1] < a[n - 1] || y[n - 1] < b[n - 1]);
                reduced += 1;
            }
        }
        assert!(reduced > 0);
    }

    #[test]
    #[should_panic(expected = "lehmer_step: a floor of 0xffffffffffffffff is below 2^64")]
    fn lehmer_step_refuses_a_floor_below_a_limb() {
        lehmer_step(u128::MAX, u128::MAX / 3, u128::from(u64::MAX));
    }

    #[test]
    #[should_panic(expected = "mat2_apply: slices of lengths 3 and 2 differ")]
    fn mat2_apply_refuses_slices_of_different_lengths() {
        mat2_apply(&mut [1, 2, 3], &mut [4, 5], [1, 0, 0, 1]);
    }

    #[test]
    #[should_panic(expected = "shl_bits: a shift of 64 bits is outside 1..=63")]
    fn shl_bits_refuses_a_shift_of_a_whole_limb() {
        shl_bits(&mut [0; 2], &[1; 2], 64);
    }

    #[test]
    #[should_panic(expected = "shr_bits: a shift of 0 bits is outside 1..=63")]
    fn shr_bits_refuses_a_shift_of_nothing() {
        shr_bits(&mut [0; 2], &[1; 2], 0);
    }

    #[test]
    #[should_panic(expected = "divrem_1: division by zero")]
    fn divrem_1_refuses_a_zero_divisor() {
        divrem_1(&mut [0; 2], &[1; 2], 0);
    }

    #[test]
    #[should_panic(expected = "invert_limb: 0x7fffffffffffffff is not normalized")]
    fn invert_limb_refuses_a_divisor_that_is_not_normalized() {
        invert_limb(MAX >> 1);
    }

    #[test]
    #[should_panic(expected = "mul_basecase: the product of 2 and 2 limbs takes 4 limbs, not 3")]
    fn mul_basecase_refuses_a_short_result() {
        mul_basecase(&mut [0; 3], &[1; 2], &[1; 2]);
    }

    /// `floor(w 2^64 / p)`, the factor of Shoup's of `w`, by a division in `u128`.
    fn shoup(w: u64, p: u64) -> u64 {
        ((u128::from(w) << 64) / u128::from(p)) as u64
    }

    #[test]
    fn ntt_butterflies_keep_their_bounds_and_their_values_modulo_p() {
        // The primes of the engine's transforms, at every half to 8 points, with the
        // root `p - 1` in the first block and points of `4p - 1` in the first round.
        let mut rng = Limbs(0x299);
        for p in [(27u64 << 56) + 1, (69 << 55) + 1, (177 << 54) + 1] {
            let m = u128::from(p);
            for half in [1usize, 2, 4, 8] {
                let blocks = 3;
                let mut roots = Vec::new();
                for j in 0..blocks {
                    let w = if j == 0 { p - 1 } else { rng.next() % p };
                    roots.extend([w, shoup(w, p)]);
                }
                for round in 0..ROUNDS {
                    let points: Vec<u64> = (0..2 * half * blocks)
                        .map(|_| {
                            if round == 0 {
                                4 * p - 1
                            } else {
                                rng.next() % (4 * p)
                            }
                        })
                        .collect();
                    let mut a = points.clone();
                    ntt_forward_level(&mut a, &roots, half, p);
                    for (j, w) in roots.chunks_exact(2).enumerate() {
                        for i in 2 * half * j..2 * half * j + half {
                            let (x, y) = (u128::from(points[i]), u128::from(points[i + half]));
                            let wy = u128::from(w[0]) * y % m;
                            assert!(a[i] < 4 * p && a[i + half] < 4 * p, "p = {p:#x}");
                            assert_eq!(u128::from(a[i]) % m, (x + wy) % m);
                            assert_eq!(u128::from(a[i + half]) % m, (x + m - wy) % m);
                        }
                    }
                    let points: Vec<u64> = points.iter().map(|x| x % (2 * p)).collect();
                    let mut a = points.clone();
                    ntt_backward_level(&mut a, &roots, half, p);
                    for (j, w) in roots.chunks_exact(2).enumerate() {
                        for i in 2 * half * j..2 * half * j + half {
                            let (x, y) = (u128::from(points[i]), u128::from(points[i + half]));
                            assert!(a[i] < 2 * p && a[i + half] < 2 * p, "p = {p:#x}");
                            assert_eq!(u128::from(a[i]) % m, (x + y) % m);
                            let difference = (x + 2 * m - y) % m;
                            assert_eq!(
                                u128::from(a[i + half]) % m,
                                difference * u128::from(w[0]) % m
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    #[should_panic(expected = "ntt_forward_level: 6 points in blocks of 2 x 2")]
    fn ntt_forward_level_refuses_a_partial_block() {
        ntt_forward_level(&mut [0; 6], &[0; 3], 2, 17);
    }

    #[test]
    #[should_panic(expected = "ntt_backward_level: 8 points in blocks of 2 x 2 do not take 2")]
    fn ntt_backward_level_refuses_a_missing_root() {
        ntt_backward_level(&mut [0; 8], &[0; 2], 2, 17);
    }

    #[test]
    fn ntt_levels_accept_empty_slices_with_large_half() {
        for half in [1, 4, 1usize << (usize::BITS - 1), usize::MAX] {
            ntt_forward_level(&mut [], &[], half, (27 << 56) + 1);
            ntt_backward_level(&mut [], &[], half, (27 << 56) + 1);
        }
    }

    #[test]
    #[should_panic(expected = "ntt_forward_level: 0 points in blocks of 2 x 0")]
    fn ntt_forward_level_refuses_empty_blocks() {
        ntt_forward_level(&mut [], &[], 0, 17);
    }

    #[test]
    #[should_panic(expected = "add_n: slices of lengths 2, 2 and 3 differ")]
    fn add_n_refuses_slices_of_different_lengths() {
        add_n(&mut [0; 2], &[0; 2], &[0; 3]);
    }

    #[test]
    #[should_panic(expected = "addmul_1: slices of lengths 1 and 2 differ")]
    fn addmul_1_refuses_slices_of_different_lengths() {
        addmul_1(&mut [0; 1], &[0; 2], 3);
    }

    /// The value of ASCII digits, one by one: the oracle of [`decimal_chunks`].
    fn fold_digits(digits: &[u8]) -> u64 {
        digits
            .iter()
            .fold(0, |value, &d| value * 10 + u64::from(d - b'0'))
    }

    #[test]
    fn decimal_chunks_read_digits_one_by_one() {
        let mut rng = Limbs(0x302);
        for chunks in 0..if cfg!(miri) { 3 } else { 12 } {
            for round in 0..ROUNDS {
                let digits: Vec<u8> = (0..19 * chunks)
                    .map(|i| match round % 4 {
                        // All nines, all zeros, and nines and zeros in turn.
                        0 => b'9',
                        1 => b'0',
                        2 if i % 2 == 0 => b'9',
                        2 => b'0',
                        _ => b'0' + (rng.next() % 10) as u8,
                    })
                    .collect();
                let mut values = vec![1; chunks];
                assert!(decimal_chunks(&mut values, &digits));
                let want: Vec<u64> = digits.chunks_exact(19).map(fold_digits).collect();
                assert_eq!(values, want, "{chunks} chunks, round {round}");
            }
        }
        let mut values = [0];
        assert!(decimal_chunks(&mut values, b"9999999999999999999"));
        assert_eq!(values, [9_999_999_999_999_999_999]);
    }

    #[test]
    fn decimal_chunks_refuse_every_byte_that_is_not_a_digit() {
        // Every byte value at every place of two chunks; the values are all zero then.
        let base: Vec<u8> = (0..38).map(|i| b'0' + (i % 10) as u8).collect();
        let places: Vec<usize> = if cfg!(miri) {
            vec![0, 2, 3, 10, 11, 18, 37]
        } else {
            (0..38).collect()
        };
        for at in places {
            for byte in 0..=255u8 {
                let mut digits = base.clone();
                digits[at] = byte;
                let mut values = [7, 7];
                let valid = decimal_chunks(&mut values, &digits);
                assert_eq!(valid, byte.is_ascii_digit(), "byte {byte:#x} at {at}");
                if !valid {
                    assert_eq!(values, [0, 0]);
                }
            }
        }
    }

    #[test]
    #[should_panic(expected = "decimal_chunks: 20 digits do not make 1 chunks of 19")]
    fn decimal_chunks_refuse_a_partial_chunk() {
        decimal_chunks(&mut [0], &[b'0'; 20]);
    }

    /// `a b mod n` by doubling and adding, on `u64` with no 128-bit arithmetic.
    fn mul_mod_oracle(a: u64, b: u64, n: u64) -> u64 {
        let add = |x: u64, y: u64| {
            let (sum, over) = x.overflowing_add(y);
            if over || sum >= n {
                sum.wrapping_sub(n)
            } else {
                sum
            }
        };
        let a = a % n;
        let mut r = 0;
        for i in (0..64).rev() {
            r = add(r, r);
            if (b >> i) & 1 == 1 {
                r = add(r, a);
            }
        }
        r
    }

    /// `b^e mod n` by squaring and multiplying from the low bit, on [`mul_mod_oracle`].
    fn pow_mod_oracle(b: u64, mut e: u64, n: u64) -> u64 {
        let mut square = b % n;
        let mut r = 1 % n;
        while e > 0 {
            if e & 1 == 1 {
                r = mul_mod_oracle(r, square, n);
            }
            square = mul_mod_oracle(square, square, n);
            e >>= 1;
        }
        r
    }

    #[test]
    fn powmod_batch_matches_square_and_multiply() {
        let mut src = Limbs(0x306);
        // Moduli at the edges of the paths of `PowLane::new` and near `2^52`, and exponents
        // of every length.
        let fixed = [
            3u64,
            5,
            7,
            65_535,
            65_537,
            (1 << 32) - 5,
            (1 << 32) + 15,
            (1 << 52) - 3,
            (1 << 52) + 1,
            (1 << 63) + 1,
            MAX - 2,
            MAX,
        ];
        let longest = if cfg!(miri) { 5 } else { 13 };
        for len in 0..=longest {
            for _ in 0..ROUNDS {
                let moduli: Vec<u64> = (0..len)
                    .map(|_| {
                        let n = match src.next() % 3 {
                            0 => fixed[(src.next() % fixed.len() as u64) as usize],
                            1 => src.next() >> (src.next() % 62),
                            _ => src.next(),
                        };
                        (n | 1).max(3)
                    })
                    .collect();
                // Under Miri, which interprets each product of the oracle, exponents of
                // up to 12 bits.
                let exps: Vec<u64> = (0..len)
                    .map(|_| match src.next() % 4 {
                        0 => src.next() % 3,
                        1 => MAX,
                        _ => src.next() >> (src.next() % 64),
                    })
                    .map(|e| if cfg!(miri) { e & 0xfff } else { e })
                    .collect();
                for base in [0, 1, 2, 3, 10, MAX, src.next()] {
                    let mut out = vec![MAX; len];
                    powmod_batch(&mut out, base, &exps, &moduli);
                    for i in 0..len {
                        assert_eq!(
                            out[i],
                            pow_mod_oracle(base, exps[i], moduli[i]),
                            "{base}^{} mod {}",
                            exps[i],
                            moduli[i]
                        );
                    }
                }
            }
        }
    }

    #[test]
    #[should_panic(expected = "powmod_batch: a modulus is even or below 3")]
    fn powmod_batch_rejects_an_even_modulus() {
        powmod_batch(&mut [0, 0], 2, &[5, 5], &[7, 8]);
    }

    #[test]
    #[should_panic(expected = "powmod_batch: 2 outputs, 1 exponents and 2 moduli")]
    fn powmod_batch_rejects_lengths_that_differ() {
        powmod_batch(&mut [0, 0], 2, &[5], &[7, 9]);
    }
}
