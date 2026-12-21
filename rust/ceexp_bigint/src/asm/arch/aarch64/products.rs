//! aarch64 versions of the basecase products: `mul_basecase`, `sqr_basecase` and
//! `sqr_diag_addlsh1` (#294, ADR-0012).
//!
//! The products run by rows of the kernels of [`super::limbs`], inlined into one loop,
//! as on x86_64 ([`crate::asm::arch::product_by_rows`], [`crate::asm::arch::triangle`]). A row of
//! up to three limbs runs the mirror's code, as the wrappers of those kernels do, and the
//! square of a single limb runs in Rust. `sqr_diag_addlsh1`
//! doubles each pair of limbs of `r` with `extr`, which shifts a limb in from the one
//! below and leaves the flags alone, and adds the squares through the carry flag, with
//! `adcs`.

use super::limbs;
use crate::asm::arch::{product_by_rows, square_limb, triangle};
use crate::asm::scalar;
use core::arch::asm;
use core::slice;

/// `r = a * b` on `n >= 1` limbs; returns the high limb.
///
/// # Safety
///
/// `n >= 1`; `a` is valid for reads, and `r` for reads and writes, of `n` initialized
/// limbs, and `r` does not overlap `a`.
#[inline(always)]
unsafe fn mul_row(r: *mut u64, a: *const u64, n: usize, b: u64) -> u64 {
    if n <= 3 {
        // SAFETY: as this function's own contract, which makes the two slices valid and
        // apart.
        let (rp, ap) = unsafe { (slice::from_raw_parts_mut(r, n), slice::from_raw_parts(a, n)) };
        scalar::mul_1(rp, ap, b)
    } else {
        // SAFETY: as this function's own contract.
        unsafe { limbs::mul_1_raw(r, a, n, b) }
    }
}

/// `r = r + a * b` on `n >= 1` limbs; returns the high limb.
///
/// # Safety
///
/// As [`mul_row`].
#[inline(always)]
unsafe fn addmul_row(r: *mut u64, a: *const u64, n: usize, b: u64) -> u64 {
    if n <= 3 {
        // SAFETY: as in `mul_row`.
        let (rp, ap) = unsafe { (slice::from_raw_parts_mut(r, n), slice::from_raw_parts(a, n)) };
        scalar::addmul_1(rp, ap, b)
    } else {
        // SAFETY: as this function's own contract.
        unsafe { limbs::addmul_1_raw(r, a, n, b) }
    }
}

/// [`scalar::mul_basecase`](crate::asm::scalar::mul_basecase) by rows of `mul` and `umulh`.
///
/// # Safety
///
/// `rp` has `ap.len() + bp.len()` limbs.
pub(crate) unsafe fn mul_basecase(rp: &mut [u64], ap: &[u64], bp: &[u64]) {
    // SAFETY: as this function's own contract; the row kernels run on every aarch64 CPU.
    unsafe { product_by_rows(rp, ap, bp, mul_row, addmul_row) }
}

/// [`scalar::sqr_basecase`](crate::asm::scalar::sqr_basecase) by a triangle of rows of `mul`
/// and `umulh`, and [`sqr_diag_addlsh1`].
///
/// # Safety
///
/// `rp` has `2 ap.len()` limbs.
pub(crate) unsafe fn sqr_basecase(rp: &mut [u64], ap: &[u64]) {
    let n = ap.len();
    if n <= 1 {
        square_limb(rp, ap);
        return;
    }
    // SAFETY: as this function's own contract; `rp` has `2n` limbs for the `n >= 2`
    // limbs of `ap`, and is apart from it.
    unsafe {
        triangle(rp, ap, mul_row, addmul_row);
        let carry = sqr_diag_addlsh1_raw(rp.as_mut_ptr(), ap.as_ptr(), n);
        debug_assert_eq!(carry, 0);
    }
}

/// `r = 2 r + sum of a_i^2 2^(128 i)` modulo `2^(128 n)`, on `n` limbs of `a` and `2n` of
/// `r`; returns the carry out, 0, 1 or 2.
///
/// # Safety
///
/// `n >= 1`; `a` is valid for reads of `n` limbs, and `r` for reads and writes of `2n`
/// limbs, apart from `a`.
#[inline]
unsafe fn sqr_diag_addlsh1_raw(r: *mut u64, a: *const u64, n: usize) -> u64 {
    let carry: u64;
    // SAFETY: the loop runs `n >= 1` times; each reads one limb of `a` and two of `r`,
    // and writes the two limbs of `r`, valid and apart by the caller's contract. `cmn`
    // clears C before the first limb; loads, stores, `mul`, `umulh`, `extr`, `mov`, `sub`
    // and `cbnz` leave it alone, so C carries the sums from each pair to the next. `{p}`
    // keeps the limb below the pair, whose top bit the doubling moves up; at the end its
    // top bit and C make the carry out.
    unsafe {
        asm!(
            "mov {p}, xzr",
            "cmn xzr, xzr",
            "2:",
            "ldr {x}, [{a}], #8",
            "mul {lo}, {x}, {x}",
            "umulh {hi}, {x}, {x}",
            "ldp {r0}, {r1}, [{r}]",
            "extr {d0}, {r0}, {p}, #63",
            "extr {d1}, {r1}, {r0}, #63",
            "mov {p}, {r1}",
            "adcs {d0}, {d0}, {lo}",
            "adcs {d1}, {d1}, {hi}",
            "stp {d0}, {d1}, [{r}], #16",
            "sub {n}, {n}, #1",
            "cbnz {n}, 2b",
            "cset {c}, cs",
            "add {c}, {c}, {p}, lsr #63",
            a = inout(reg) a => _,
            r = inout(reg) r => _,
            n = inout(reg) n => _,
            c = out(reg) carry,
            p = out(reg) _,
            x = out(reg) _,
            lo = out(reg) _,
            hi = out(reg) _,
            r0 = out(reg) _,
            r1 = out(reg) _,
            d0 = out(reg) _,
            d1 = out(reg) _,
            options(nostack),
        );
    }
    carry
}

/// [`scalar::sqr_diag_addlsh1`](crate::asm::scalar::sqr_diag_addlsh1) with `extr` and `adcs`.
///
/// # Safety
///
/// `rp` has `2 ap.len()` limbs.
pub(crate) unsafe fn sqr_diag_addlsh1(rp: &mut [u64], ap: &[u64]) -> u64 {
    debug_assert_eq!(rp.len(), 2 * ap.len());
    match ap.len() {
        0 => 0,
        // SAFETY: `rp` has `2n` limbs for the `n >= 1` limbs of `ap`, and is apart from
        // it.
        n => unsafe { sqr_diag_addlsh1_raw(rp.as_mut_ptr(), ap.as_ptr(), n) },
    }
}
