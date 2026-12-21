//! The versions of the kernels in assembly, by architecture (ADR-0012). The dispatch
//! puts them in the tables of the levels whose instructions they need
//! ([`crate::asm::dispatch`]); each returns the bits of the function of the same name in
//! [`crate::asm::scalar`].

#[cfg(target_arch = "aarch64")]
pub(crate) mod aarch64;
#[cfg(target_arch = "x86_64")]
pub(crate) mod x86_64;

/// `r + a * b` on one limb each: the low limb and the high limb. The x86_64 versions
/// take a single limb of a product here, in Rust, rather than in a block, whose setup
/// costs more than the limb; the aarch64 ones run the mirror's code below four limbs.
/// Both square a single limb here ([`square_limb`]).
#[inline(always)]
pub(crate) fn limb_mul_add(r: u64, a: u64, b: u64) -> (u64, u64) {
    let t = u128::from(a) * u128::from(b) + u128::from(r);
    (t as u64, (t >> 64) as u64)
}

/// `r - a * b` modulo `2^64` on one limb each, and the limb still to subtract.
#[cfg(target_arch = "x86_64")]
#[inline(always)]
pub(crate) fn limb_mul_sub(r: u64, a: u64, b: u64) -> (u64, u64) {
    let t = u128::from(a) * u128::from(b);
    let (low, borrow) = r.overflowing_sub(t as u64);
    // The high half of a product of two limbs is at most `2^64 - 2`.
    (low, (t >> 64) as u64 + u64::from(borrow))
}

/// `rp = ap^2` for `ap` of at most one limb, in Rust: the versions of `sqr_basecase` take
/// a single limb here rather than through a triangle and a diagonal step.
#[inline(always)]
pub(crate) fn square_limb(rp: &mut [u64], ap: &[u64]) {
    if let ([a], [low, high]) = (ap, rp) {
        (*low, *high) = limb_mul_add(0, *a, *a);
    }
}

/// A row kernel of the products: `r = a * b` or `r = r + a * b` on `n >= 1` limbs at raw
/// pointers, returning the high limb.
pub(crate) type RowFn = unsafe fn(*mut u64, *const u64, usize, u64) -> u64;

/// `rp = ap * bp` by rows of `mul_row` and `addmul_row` along the longer operand, for
/// `rp` of `ap.len() + bp.len()` limbs.
///
/// # Safety
///
/// `rp` has `ap.len() + bp.len()` limbs, and the CPU can run the two row kernels.
#[inline(always)]
pub(crate) unsafe fn product_by_rows(
    rp: &mut [u64],
    ap: &[u64],
    bp: &[u64],
    mul_row: RowFn,
    addmul_row: RowFn,
) {
    debug_assert_eq!(rp.len(), ap.len() + bp.len());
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
    let (r, a) = (rp.as_mut_ptr(), ap.as_ptr());
    // SAFETY: `rp` has `n + m` limbs for the `m = bp.len()` rows, and is a slice of its
    // own, apart from `ap`; row `j` reads `n >= 1` limbs at `a` and writes the limbs `j`
    // to `n + j <= n + m - 1` of `rp`. The caller guarantees the CPU features.
    unsafe {
        *r.add(n) = mul_row(r, a, n, first);
        for (j, &b) in (1..).zip(rest) {
            *r.add(n + j) = addmul_row(r.add(j), a, n, b);
        }
    }
}

/// The sum of `a_i a_j 2^(64 (i + j))` over `i < j` into `rp[1 .. 2n - 1]`, with zeros
/// in `rp[0]` and `rp[2n - 1]`, for `n = ap.len() >= 1`: the triangle of
/// [`crate::asm::scalar::sqr_basecase`].
///
/// # Safety
///
/// `n >= 1`, `rp` has `2n` limbs, and the CPU can run the two row kernels.
#[inline(always)]
pub(crate) unsafe fn triangle(rp: &mut [u64], ap: &[u64], mul_row: RowFn, addmul_row: RowFn) {
    let n = ap.len();
    debug_assert!(n >= 1 && rp.len() == 2 * n);
    rp[0] = 0;
    rp[2 * n - 1] = 0;
    let (r, a) = (rp.as_mut_ptr(), ap.as_ptr());
    // SAFETY: row `i` reads the `n - 1 - i >= 1` limbs of `ap` from `i + 1`, writes the
    // limbs `2i + 1` to `n + i <= 2n - 2` of `rp`, and both slices are valid and apart.
    // The caller guarantees the CPU features.
    unsafe {
        if n > 1 {
            *r.add(n) = mul_row(r.add(1), a.add(1), n - 1, *a);
        }
        for i in 1..n.saturating_sub(1) {
            *r.add(n + i) = addmul_row(r.add(2 * i + 1), a.add(i + 1), n - 1 - i, *a.add(i));
        }
    }
}
