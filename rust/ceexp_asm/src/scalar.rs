//! The scalar mirror: every kernel in safe Rust.
//!
//! These functions define the result of each kernel; every assembly or SIMD version
//! must return the same bits for every input. A natural number is a little-endian slice
//! of `u64` limbs. The slices of one call have the lengths that each function states,
//! and the function panics otherwise. An empty slice is the number zero.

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
    #[should_panic(expected = "mul_basecase: the product of 2 and 2 limbs takes 4 limbs, not 3")]
    fn mul_basecase_refuses_a_short_result() {
        mul_basecase(&mut [0; 3], &[1; 2], &[1; 2]);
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
}
