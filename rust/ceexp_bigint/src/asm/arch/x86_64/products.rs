//! x86_64 versions of the basecase products: `mul_basecase`, `sqr_basecase` and
//! `sqr_diag_addlsh1` (#294, ADR-0012).
//!
//! The products run by rows of the kernels of [`super::limbs`], inlined into one loop. A
//! row of `n` limbs takes the BMI2 and ADX versions from four limbs on, the baseline ones
//! from two, and a single limb in Rust, as the wrappers of those kernels do; the rows of
//! `mul_basecase` run along the longer operand. `sqr_basecase` computes each product
//! `a_i a_j` with `i < j` once, in a triangle of rows, and ends with `sqr_diag_addlsh1`,
//! which doubles the triangle and adds the squares `a_i^2`; it squares a single limb in
//! Rust. The BMI2 and ADX version of `sqr_diag_addlsh1` does both in one pass with two
//! carry chains, adding each limb of the triangle twice, straight from memory: once with
//! the squares, through OF (`adox`), and once more through CF (`adcx`). Its loops count
//! with `lea` and `jrcxz`, which leave both flags alone. The baseline tables keep the
//! mirror's `sqr_diag_addlsh1`: `mul` writes the flags, so a version with `mul` would
//! have to keep both carries in registers, as the code that LLVM makes from the mirror
//! does.

use super::limbs;
use crate::asm::arch::{limb_mul_add, product_by_rows, square_limb, triangle};
use core::arch::asm;

/// `r = a * b` on `n >= 1` limbs, with the baseline row kernel; returns the high limb.
///
/// # Safety
///
/// `n >= 1`; `a` is valid for reads, and `r` for writes, of `n` limbs, and `r` does not
/// overlap `a`.
#[inline(always)]
unsafe fn mul_row(r: *mut u64, a: *const u64, n: usize, b: u64) -> u64 {
    if n == 1 {
        // SAFETY: `a` and `r` are valid for one limb.
        unsafe {
            let (low, high) = limb_mul_add(0, *a, b);
            *r = low;
            high
        }
    } else {
        // SAFETY: as this function's own contract.
        unsafe { limbs::mul_1_raw(r, a, n, b) }
    }
}

/// `r = r + a * b` on `n >= 1` limbs, with the baseline row kernel; returns the high
/// limb.
///
/// # Safety
///
/// As [`mul_row`], with `r` also valid for reads.
#[inline(always)]
unsafe fn addmul_row(r: *mut u64, a: *const u64, n: usize, b: u64) -> u64 {
    if n == 1 {
        // SAFETY: `a` and `r` are valid for one limb.
        unsafe {
            let (low, high) = limb_mul_add(*r, *a, b);
            *r = low;
            high
        }
    } else {
        // SAFETY: as this function's own contract.
        unsafe { limbs::addmul_1_raw(r, a, n, b) }
    }
}

/// [`mul_row`] with `mulx` from four limbs on.
///
/// # Safety
///
/// As [`mul_row`], and the CPU has BMI2.
#[inline(always)]
unsafe fn mul_row_mulx(r: *mut u64, a: *const u64, n: usize, b: u64) -> u64 {
    if n >= 4 {
        // SAFETY: as this function's own contract.
        unsafe { limbs::mul_1_mulx_raw(r, a, n, b) }
    } else {
        // SAFETY: as this function's own contract.
        unsafe { mul_row(r, a, n, b) }
    }
}

/// [`addmul_row`] with `mulx`, `adcx` and `adox` from four limbs on.
///
/// # Safety
///
/// As [`addmul_row`], and the CPU has BMI2 and ADX.
#[inline(always)]
unsafe fn addmul_row_adx(r: *mut u64, a: *const u64, n: usize, b: u64) -> u64 {
    if n >= 4 {
        // SAFETY: as this function's own contract.
        unsafe { limbs::addmul_1_adx_raw(r, a, n, b) }
    } else {
        // SAFETY: as this function's own contract.
        unsafe { addmul_row(r, a, n, b) }
    }
}

/// [`scalar::mul_basecase`](crate::asm::scalar::mul_basecase) by rows of `mul`.
///
/// # Safety
///
/// `rp` has `ap.len() + bp.len()` limbs.
pub(crate) unsafe fn mul_basecase(rp: &mut [u64], ap: &[u64], bp: &[u64]) {
    // SAFETY: as this function's own contract; the baseline kernels run on every CPU.
    unsafe { product_by_rows(rp, ap, bp, mul_row, addmul_row) }
}

/// [`scalar::sqr_basecase`](crate::asm::scalar::sqr_basecase) by a triangle of rows of `mul`.
///
/// # Safety
///
/// `rp` has `2 ap.len()` limbs.
pub(crate) unsafe fn sqr_basecase(rp: &mut [u64], ap: &[u64]) {
    if ap.len() <= 1 {
        square_limb(rp, ap);
        return;
    }
    // SAFETY: as this function's own contract; the baseline kernels run on every CPU.
    unsafe { triangle(rp, ap, mul_row, addmul_row) };
    let carry = crate::asm::scalar::sqr_diag_addlsh1(rp, ap);
    debug_assert_eq!(carry, 0);
}

/// [`scalar::mul_basecase`](crate::asm::scalar::mul_basecase) by rows of `mulx`, `adcx` and
/// `adox`.
///
/// # Safety
///
/// `rp` has `ap.len() + bp.len()` limbs, and the CPU has BMI2 and ADX.
pub(crate) unsafe fn mul_basecase_adx(rp: &mut [u64], ap: &[u64], bp: &[u64]) {
    // SAFETY: as this function's own contract.
    unsafe { product_by_rows(rp, ap, bp, mul_row_mulx, addmul_row_adx) }
}

/// [`scalar::sqr_basecase`](crate::asm::scalar::sqr_basecase) by a triangle of rows of `mulx`,
/// `adcx` and `adox`, and [`sqr_diag_addlsh1_adx`].
///
/// # Safety
///
/// `rp` has `2 ap.len()` limbs, and the CPU has BMI2 and ADX.
pub(crate) unsafe fn sqr_basecase_adx(rp: &mut [u64], ap: &[u64]) {
    let n = ap.len();
    if n <= 1 {
        square_limb(rp, ap);
        return;
    }
    // SAFETY: as this function's own contract; `rp` has `2n` limbs for the `n >= 2`
    // limbs of `ap`, and is apart from it.
    unsafe {
        triangle(rp, ap, mul_row_mulx, addmul_row_adx);
        let carry = sqr_diag_addlsh1_adx_raw(rp.as_mut_ptr(), ap.as_ptr(), n);
        debug_assert_eq!(carry, 0);
    }
}

/// One limb `a_i` of `sqr_diag_addlsh1`: its square into `{hi}:{lo}`, and the two limbs
/// of `{r}` at `$or` added to it twice, once through OF and once through CF.
macro_rules! diag_limb {
    ($oa:literal, $or:literal) => {
        concat!(
            "mov rdx, qword ptr [{a} + ",
            $oa,
            "]\n",
            "mulx {hi}, {lo}, rdx\n",
            "adox {lo}, qword ptr [{r} + ",
            $or,
            "]\n",
            "adcx {lo}, qword ptr [{r} + ",
            $or,
            "]\n",
            "adox {hi}, qword ptr [{r} + ",
            $or,
            " + 8]\n",
            "adcx {hi}, qword ptr [{r} + ",
            $or,
            " + 8]\n",
            "mov qword ptr [{r} + ",
            $or,
            "], {lo}\n",
            "mov qword ptr [{r} + ",
            $or,
            " + 8], {hi}\n",
        )
    };
}

/// `r = 2 r + sum of a_i^2 2^(128 i)` modulo `2^(128 n)`, on `n` limbs of `a` and `2n`
/// of `r`, with `mulx`, `adcx` and `adox`; returns the carry out, 0, 1 or 2.
///
/// # Safety
///
/// `n >= 1`; `a` is valid for reads of `n` limbs, and `r` for reads and writes of `2n`
/// limbs, apart from `a`; the CPU has BMI2 and ADX.
#[inline]
unsafe fn sqr_diag_addlsh1_adx_raw(r: *mut u64, a: *const u64, n: usize) -> u64 {
    let carry: u64;
    // SAFETY: the block reads the `n` limbs of `a` and reads and writes the `2n` limbs of
    // `r`, valid and apart by the caller's contract, which also guarantees BMI2 and ADX:
    // one limb if `n` is odd, two if `n & 2`, then `n / 4` iterations of four. Each limb
    // of `r` is added twice, through OF to the square and through CF to that sum, so the
    // two chains add up to `2 r` plus the squares. `xor` clears CF and OF before the
    // first limb; `mov`, `lea`, `mulx` and `jrcxz` leave them alone to the end, where
    // both carries go into `rax`, still zero, with `rcx`, which the loops leave at zero.
    unsafe {
        asm!(
            "mov ecx, {n:e}",
            "and ecx, 1",
            "mov {m:e}, {n:e}",
            "and {m:e}, 2",
            "shr {n}, 2",
            "xor eax, eax",
            "jrcxz 2f",
            diag_limb!("0", "0"),
            "lea {a}, [{a} + 8]",
            "lea {r}, [{r} + 16]",
            "2:",
            "mov rcx, {m}",
            "jrcxz 3f",
            diag_limb!("0", "0"),
            diag_limb!("8", "16"),
            "lea {a}, [{a} + 16]",
            "lea {r}, [{r} + 32]",
            "3:",
            "mov rcx, {n}",
            // `jrcxz` reaches 127 bytes: a jump past the loop goes through a `jmp`.
            "jrcxz 5f",
            "jmp 4f",
            "5:",
            "jmp 6f",
            ".p2align 5",
            "4:",
            diag_limb!("0", "0"),
            diag_limb!("8", "16"),
            diag_limb!("16", "32"),
            diag_limb!("24", "48"),
            "lea {a}, [{a} + 32]",
            "lea {r}, [{r} + 64]",
            "lea rcx, [rcx - 1]",
            "jrcxz 6f",
            "jmp 4b",
            "6:",
            "adcx rax, rcx",
            "adox rax, rcx",
            a = inout(reg) a => _,
            r = inout(reg) r => _,
            n = inout(reg) n => _,
            m = out(reg) _,
            hi = out(reg) _,
            lo = out(reg) _,
            out("rax") carry,
            out("rcx") _,
            out("rdx") _,
            options(nostack),
        );
    }
    carry
}

/// [`scalar::sqr_diag_addlsh1`](crate::asm::scalar::sqr_diag_addlsh1) with `mulx`, `adcx`
/// and `adox`.
///
/// # Safety
///
/// `rp` has `2 ap.len()` limbs, and the CPU has BMI2 and ADX.
pub(crate) unsafe fn sqr_diag_addlsh1_adx(rp: &mut [u64], ap: &[u64]) -> u64 {
    debug_assert_eq!(rp.len(), 2 * ap.len());
    match ap.len() {
        0 => 0,
        // SAFETY: `rp` has `2n` limbs for the `n >= 1` limbs of `ap`, and is apart from
        // it; the caller guarantees BMI2 and ADX.
        n => unsafe { sqr_diag_addlsh1_adx_raw(rp.as_mut_ptr(), ap.as_ptr(), n) },
    }
}
