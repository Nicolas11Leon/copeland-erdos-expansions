//! x86_64 versions of `shl_bits` and `shr_bits` (#295, ADR-0012).
//!
//! Each limb of the result takes the bits of one limb of the operand and the bits of its
//! neighbour, shifted the other way. The versions load both from memory, the neighbours
//! at an offset of one limb, and shift a vector of limbs per instruction:
//!
//! - **baseline**, SSE2, which every x86_64 CPU has: `psllq` and `psrlq` on two limbs. The
//!   mirror's loop takes one limb at a time, with two shifts by `cl`, whose count it
//!   reloads for each.
//! - **AVX2**: `vpsllvq` and `vpsrlvq` on four limbs, with the count in each lane; they
//!   take one µop where a shift of a `ymm` register by a count in an `xmm` register takes
//!   two. Only the tables of levels `avx2` and above hold them.
//!
//! Loops take blocks of four limbs, or of eight with AVX2, and the rest follows in pairs
//! and a single limb. The versions use named vector registers, which they declare as
//! clobbered, so that no target feature is needed; the AVX2 blocks end with `vzeroupper`
//! when the crate is built without the target feature `avx` (the macro `vzeroupper!`).
//! The wrappers with the signatures of the dispatch tables leave a single
//! limb to the mirror's own code, and the AVX2 ones leave up to four limbs to SSE2, whose
//! setup is shorter.

use core::arch::asm;

/// `r = a << s` on `n >= 2` limbs, with SSE2; returns the bits shifted out at the top.
///
/// # Safety
///
/// `n >= 2` and `1 <= s <= 63`; `a` is valid for reads, and `r` for writes, of `n` limbs,
/// and the two do not overlap.
#[inline]
unsafe fn shl_sse2_raw(r: *mut u64, a: *const u64, n: usize, s: u32) -> u64 {
    let out: u64;
    // SAFETY: the block reads the `n` limbs at `a` and writes the `n` limbs at `r`, valid
    // by the caller's contract: limb `i >= 1` of `r` takes limbs `i` and `i - 1` of `a`.
    // `psllq` and `psrlq` shift by the low 64 bits of `xmm4` and `xmm5`, `s` and `64 - s`.
    unsafe {
        asm!(
            "movq xmm4, {s}",
            "movq xmm5, {t}",
            // The bits shifted out, from the top limb, and the bottom limb, which takes
            // no bits from below.
            "movq xmm0, qword ptr [{a} + 8*{n} - 8]",
            "psrlq xmm0, xmm5",
            "movq {out}, xmm0",
            "movq xmm0, qword ptr [{a}]",
            "psllq xmm0, xmm4",
            "movq qword ptr [{r}], xmm0",
            // Limbs 1 to n - 1: blocks of four, then a pair and a single limb.
            "add {a}, 8",
            "add {r}, 8",
            "lea {m}, [{n} - 1]",
            "mov {n}, {m}",
            "and {n:e}, 3",
            "shr {m}, 2",
            "jz 3f",
            ".p2align 4",
            "2:",
            "movdqu xmm0, xmmword ptr [{a}]",
            "movdqu xmm1, xmmword ptr [{a} - 8]",
            "movdqu xmm2, xmmword ptr [{a} + 16]",
            "movdqu xmm3, xmmword ptr [{a} + 8]",
            "psllq xmm0, xmm4",
            "psrlq xmm1, xmm5",
            "psllq xmm2, xmm4",
            "psrlq xmm3, xmm5",
            "por xmm0, xmm1",
            "por xmm2, xmm3",
            "movdqu xmmword ptr [{r}], xmm0",
            "movdqu xmmword ptr [{r} + 16], xmm2",
            "add {a}, 32",
            "add {r}, 32",
            "dec {m}",
            "jnz 2b",
            "3:",
            "test {n:e}, 2",
            "jz 4f",
            "movdqu xmm0, xmmword ptr [{a}]",
            "movdqu xmm1, xmmword ptr [{a} - 8]",
            "psllq xmm0, xmm4",
            "psrlq xmm1, xmm5",
            "por xmm0, xmm1",
            "movdqu xmmword ptr [{r}], xmm0",
            "add {a}, 16",
            "add {r}, 16",
            "4:",
            "test {n:e}, 1",
            "jz 5f",
            "movq xmm0, qword ptr [{a}]",
            "movq xmm1, qword ptr [{a} - 8]",
            "psllq xmm0, xmm4",
            "psrlq xmm1, xmm5",
            "por xmm0, xmm1",
            "movq qword ptr [{r}], xmm0",
            "5:",
            a = inout(reg) a => _,
            r = inout(reg) r => _,
            n = inout(reg) n => _,
            m = out(reg) _,
            s = in(reg) u64::from(s),
            t = in(reg) u64::from(64 - s),
            out = out(reg) out,
            out("xmm0") _,
            out("xmm1") _,
            out("xmm2") _,
            out("xmm3") _,
            out("xmm4") _,
            out("xmm5") _,
            options(nostack),
        );
    }
    out
}

/// `r = a >> s` on `n >= 2` limbs, with SSE2; returns the bits shifted out at the bottom,
/// at the top of a limb.
///
/// # Safety
///
/// As [`shl_sse2_raw`].
#[inline]
unsafe fn shr_sse2_raw(r: *mut u64, a: *const u64, n: usize, s: u32) -> u64 {
    let out: u64;
    // SAFETY: the block reads the `n` limbs at `a` and writes the `n` limbs at `r`, valid
    // by the caller's contract: limb `i <= n - 2` of `r` takes limbs `i` and `i + 1` of
    // `a`, and the top limb its own.
    unsafe {
        asm!(
            "movq xmm4, {s}",
            "movq xmm5, {t}",
            // The bits shifted out, from the bottom limb, and the top limb, which takes
            // no bits from above.
            "movq xmm0, qword ptr [{a}]",
            "psllq xmm0, xmm5",
            "movq {out}, xmm0",
            "movq xmm0, qword ptr [{a} + 8*{n} - 8]",
            "psrlq xmm0, xmm4",
            "movq qword ptr [{r} + 8*{n} - 8], xmm0",
            // Limbs 0 to n - 2: blocks of four, then a pair and a single limb.
            "lea {m}, [{n} - 1]",
            "mov {n}, {m}",
            "and {n:e}, 3",
            "shr {m}, 2",
            "jz 3f",
            ".p2align 4",
            "2:",
            "movdqu xmm0, xmmword ptr [{a}]",
            "movdqu xmm1, xmmword ptr [{a} + 8]",
            "movdqu xmm2, xmmword ptr [{a} + 16]",
            "movdqu xmm3, xmmword ptr [{a} + 24]",
            "psrlq xmm0, xmm4",
            "psllq xmm1, xmm5",
            "psrlq xmm2, xmm4",
            "psllq xmm3, xmm5",
            "por xmm0, xmm1",
            "por xmm2, xmm3",
            "movdqu xmmword ptr [{r}], xmm0",
            "movdqu xmmword ptr [{r} + 16], xmm2",
            "add {a}, 32",
            "add {r}, 32",
            "dec {m}",
            "jnz 2b",
            "3:",
            "test {n:e}, 2",
            "jz 4f",
            "movdqu xmm0, xmmword ptr [{a}]",
            "movdqu xmm1, xmmword ptr [{a} + 8]",
            "psrlq xmm0, xmm4",
            "psllq xmm1, xmm5",
            "por xmm0, xmm1",
            "movdqu xmmword ptr [{r}], xmm0",
            "add {a}, 16",
            "add {r}, 16",
            "4:",
            "test {n:e}, 1",
            "jz 5f",
            "movq xmm0, qword ptr [{a}]",
            "movq xmm1, qword ptr [{a} + 8]",
            "psrlq xmm0, xmm4",
            "psllq xmm1, xmm5",
            "por xmm0, xmm1",
            "movq qword ptr [{r}], xmm0",
            "5:",
            a = inout(reg) a => _,
            r = inout(reg) r => _,
            n = inout(reg) n => _,
            m = out(reg) _,
            s = in(reg) u64::from(s),
            t = in(reg) u64::from(64 - s),
            out = out(reg) out,
            out("xmm0") _,
            out("xmm1") _,
            out("xmm2") _,
            out("xmm3") _,
            out("xmm4") _,
            out("xmm5") _,
            options(nostack),
        );
    }
    out
}

/// `r = a << s` on `n >= 2` limbs, with AVX2; returns the bits shifted out at the top.
///
/// # Safety
///
/// As [`shl_sse2_raw`], and the CPU has AVX2.
#[inline]
unsafe fn shl_avx2_raw(r: *mut u64, a: *const u64, n: usize, s: u32) -> u64 {
    let out: u64;
    // SAFETY: as in `shl_sse2_raw`, by blocks of eight limbs; the caller guarantees AVX2.
    // Without the target feature `avx`, the block ends with `vzeroupper`, which also
    // clears the upper halves of `ymm6` to `ymm15`, which it does not declare: the
    // compiler's code reads none of them then, and their lower halves stay. With `avx`, it
    // leaves them alone.
    unsafe {
        asm!(
            "vmovq xmm4, {s}",
            "vmovq xmm5, {t}",
            "vpbroadcastq ymm4, xmm4",
            "vpbroadcastq ymm5, xmm5",
            "vmovq xmm0, qword ptr [{a} + 8*{n} - 8]",
            "vpsrlvq xmm0, xmm0, xmm5",
            "vmovq {out}, xmm0",
            "vmovq xmm0, qword ptr [{a}]",
            "vpsllvq xmm0, xmm0, xmm4",
            "vmovq qword ptr [{r}], xmm0",
            // Limbs 1 to n - 1: blocks of eight, then four, a pair and a single limb.
            "add {a}, 8",
            "add {r}, 8",
            "lea {m}, [{n} - 1]",
            "mov {n}, {m}",
            "and {n:e}, 7",
            "shr {m}, 3",
            "jz 3f",
            ".p2align 4",
            "2:",
            "vmovdqu ymm0, ymmword ptr [{a}]",
            "vmovdqu ymm1, ymmword ptr [{a} - 8]",
            "vmovdqu ymm2, ymmword ptr [{a} + 32]",
            "vmovdqu ymm3, ymmword ptr [{a} + 24]",
            "vpsllvq ymm0, ymm0, ymm4",
            "vpsrlvq ymm1, ymm1, ymm5",
            "vpsllvq ymm2, ymm2, ymm4",
            "vpsrlvq ymm3, ymm3, ymm5",
            "vpor ymm0, ymm0, ymm1",
            "vpor ymm2, ymm2, ymm3",
            "vmovdqu ymmword ptr [{r}], ymm0",
            "vmovdqu ymmword ptr [{r} + 32], ymm2",
            "add {a}, 64",
            "add {r}, 64",
            "dec {m}",
            "jnz 2b",
            "3:",
            "test {n:e}, 4",
            "jz 4f",
            "vmovdqu ymm0, ymmword ptr [{a}]",
            "vmovdqu ymm1, ymmword ptr [{a} - 8]",
            "vpsllvq ymm0, ymm0, ymm4",
            "vpsrlvq ymm1, ymm1, ymm5",
            "vpor ymm0, ymm0, ymm1",
            "vmovdqu ymmword ptr [{r}], ymm0",
            "add {a}, 32",
            "add {r}, 32",
            "4:",
            "test {n:e}, 2",
            "jz 6f",
            "vmovdqu xmm0, xmmword ptr [{a}]",
            "vmovdqu xmm1, xmmword ptr [{a} - 8]",
            "vpsllvq xmm0, xmm0, xmm4",
            "vpsrlvq xmm1, xmm1, xmm5",
            "vpor xmm0, xmm0, xmm1",
            "vmovdqu xmmword ptr [{r}], xmm0",
            "add {a}, 16",
            "add {r}, 16",
            "6:",
            "test {n:e}, 1",
            "jz 5f",
            "vmovq xmm0, qword ptr [{a}]",
            "vmovq xmm1, qword ptr [{a} - 8]",
            "vpsllvq xmm0, xmm0, xmm4",
            "vpsrlvq xmm1, xmm1, xmm5",
            "vpor xmm0, xmm0, xmm1",
            "vmovq qword ptr [{r}], xmm0",
            "5:",
            vzeroupper!(),
            a = inout(reg) a => _,
            r = inout(reg) r => _,
            n = inout(reg) n => _,
            m = out(reg) _,
            s = in(reg) u64::from(s),
            t = in(reg) u64::from(64 - s),
            out = out(reg) out,
            out("ymm0") _,
            out("ymm1") _,
            out("ymm2") _,
            out("ymm3") _,
            out("ymm4") _,
            out("ymm5") _,
            options(nostack),
        );
    }
    out
}

/// `r = a >> s` on `n >= 2` limbs, with AVX2; returns the bits shifted out at the bottom,
/// at the top of a limb.
///
/// # Safety
///
/// As [`shl_sse2_raw`], and the CPU has AVX2.
#[inline]
unsafe fn shr_avx2_raw(r: *mut u64, a: *const u64, n: usize, s: u32) -> u64 {
    let out: u64;
    // SAFETY: as in `shr_sse2_raw`, by blocks of eight limbs; the caller guarantees AVX2,
    // and the block ends as in `shl_avx2_raw`.
    unsafe {
        asm!(
            "vmovq xmm4, {s}",
            "vmovq xmm5, {t}",
            "vpbroadcastq ymm4, xmm4",
            "vpbroadcastq ymm5, xmm5",
            "vmovq xmm0, qword ptr [{a}]",
            "vpsllvq xmm0, xmm0, xmm5",
            "vmovq {out}, xmm0",
            "vmovq xmm0, qword ptr [{a} + 8*{n} - 8]",
            "vpsrlvq xmm0, xmm0, xmm4",
            "vmovq qword ptr [{r} + 8*{n} - 8], xmm0",
            // Limbs 0 to n - 2: blocks of eight, then four, a pair and a single limb.
            "lea {m}, [{n} - 1]",
            "mov {n}, {m}",
            "and {n:e}, 7",
            "shr {m}, 3",
            "jz 3f",
            ".p2align 4",
            "2:",
            "vmovdqu ymm0, ymmword ptr [{a}]",
            "vmovdqu ymm1, ymmword ptr [{a} + 8]",
            "vmovdqu ymm2, ymmword ptr [{a} + 32]",
            "vmovdqu ymm3, ymmword ptr [{a} + 40]",
            "vpsrlvq ymm0, ymm0, ymm4",
            "vpsllvq ymm1, ymm1, ymm5",
            "vpsrlvq ymm2, ymm2, ymm4",
            "vpsllvq ymm3, ymm3, ymm5",
            "vpor ymm0, ymm0, ymm1",
            "vpor ymm2, ymm2, ymm3",
            "vmovdqu ymmword ptr [{r}], ymm0",
            "vmovdqu ymmword ptr [{r} + 32], ymm2",
            "add {a}, 64",
            "add {r}, 64",
            "dec {m}",
            "jnz 2b",
            "3:",
            "test {n:e}, 4",
            "jz 4f",
            "vmovdqu ymm0, ymmword ptr [{a}]",
            "vmovdqu ymm1, ymmword ptr [{a} + 8]",
            "vpsrlvq ymm0, ymm0, ymm4",
            "vpsllvq ymm1, ymm1, ymm5",
            "vpor ymm0, ymm0, ymm1",
            "vmovdqu ymmword ptr [{r}], ymm0",
            "add {a}, 32",
            "add {r}, 32",
            "4:",
            "test {n:e}, 2",
            "jz 6f",
            "vmovdqu xmm0, xmmword ptr [{a}]",
            "vmovdqu xmm1, xmmword ptr [{a} + 8]",
            "vpsrlvq xmm0, xmm0, xmm4",
            "vpsllvq xmm1, xmm1, xmm5",
            "vpor xmm0, xmm0, xmm1",
            "vmovdqu xmmword ptr [{r}], xmm0",
            "add {a}, 16",
            "add {r}, 16",
            "6:",
            "test {n:e}, 1",
            "jz 5f",
            "vmovq xmm0, qword ptr [{a}]",
            "vmovq xmm1, qword ptr [{a} + 8]",
            "vpsrlvq xmm0, xmm0, xmm4",
            "vpsllvq xmm1, xmm1, xmm5",
            "vpor xmm0, xmm0, xmm1",
            "vmovq qword ptr [{r}], xmm0",
            "5:",
            vzeroupper!(),
            a = inout(reg) a => _,
            r = inout(reg) r => _,
            n = inout(reg) n => _,
            m = out(reg) _,
            s = in(reg) u64::from(s),
            t = in(reg) u64::from(64 - s),
            out = out(reg) out,
            out("ymm0") _,
            out("ymm1") _,
            out("ymm2") _,
            out("ymm3") _,
            out("ymm4") _,
            out("ymm5") _,
            options(nostack),
        );
    }
    out
}

// ---------------------------------------------------------------------------------------
// The versions, with the signatures of the dispatch tables, which check the lengths of
// the slices and the shift before they call them (`dispatch::Kernels`).
// ---------------------------------------------------------------------------------------

/// [`scalar::shl_bits`](crate::asm::scalar::shl_bits) with SSE2, from two limbs on.
///
/// # Safety
///
/// The two slices have the same length, and `1 <= shift <= 63`.
pub(crate) unsafe fn shl_bits(rp: &mut [u64], ap: &[u64], shift: u32) -> u64 {
    debug_assert!(rp.len() == ap.len() && (1..64).contains(&shift));
    match rp.len() {
        0..=1 => crate::asm::scalar::shl_bits(rp, ap, shift),
        // SAFETY: the slices hold `n >= 2` limbs each and are disjoint, and the caller
        // guarantees the shift.
        n => unsafe { shl_sse2_raw(rp.as_mut_ptr(), ap.as_ptr(), n, shift) },
    }
}

/// [`scalar::shr_bits`](crate::asm::scalar::shr_bits) with SSE2, from two limbs on.
///
/// # Safety
///
/// The two slices have the same length, and `1 <= shift <= 63`.
pub(crate) unsafe fn shr_bits(rp: &mut [u64], ap: &[u64], shift: u32) -> u64 {
    debug_assert!(rp.len() == ap.len() && (1..64).contains(&shift));
    match rp.len() {
        0..=1 => crate::asm::scalar::shr_bits(rp, ap, shift),
        // SAFETY: as in `shl_bits`.
        n => unsafe { shr_sse2_raw(rp.as_mut_ptr(), ap.as_ptr(), n, shift) },
    }
}

/// [`scalar::shl_bits`](crate::asm::scalar::shl_bits) with AVX2, from five limbs on, and with
/// SSE2 below.
///
/// # Safety
///
/// The two slices have the same length, `1 <= shift <= 63`, and the CPU has AVX2.
pub(crate) unsafe fn shl_bits_avx2(rp: &mut [u64], ap: &[u64], shift: u32) -> u64 {
    debug_assert!(rp.len() == ap.len() && (1..64).contains(&shift));
    match rp.len() {
        // SAFETY: as this function's own contract.
        0..=4 => unsafe { shl_bits(rp, ap, shift) },
        // SAFETY: as in `shl_bits`; the caller guarantees AVX2.
        n => unsafe { shl_avx2_raw(rp.as_mut_ptr(), ap.as_ptr(), n, shift) },
    }
}

/// [`scalar::shr_bits`](crate::asm::scalar::shr_bits) with AVX2, from five limbs on, and with
/// SSE2 below.
///
/// # Safety
///
/// The two slices have the same length, `1 <= shift <= 63`, and the CPU has AVX2.
pub(crate) unsafe fn shr_bits_avx2(rp: &mut [u64], ap: &[u64], shift: u32) -> u64 {
    debug_assert!(rp.len() == ap.len() && (1..64).contains(&shift));
    match rp.len() {
        // SAFETY: as this function's own contract.
        0..=4 => unsafe { shr_bits(rp, ap, shift) },
        // SAFETY: as in `shl_bits`; the caller guarantees AVX2.
        n => unsafe { shr_avx2_raw(rp.as_mut_ptr(), ap.as_ptr(), n, shift) },
    }
}
