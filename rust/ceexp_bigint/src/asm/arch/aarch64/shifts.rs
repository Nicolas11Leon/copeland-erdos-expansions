//! aarch64 versions of `shl_bits` and `shr_bits` with NEON (#295, ADR-0012).
//!
//! Each limb of the result takes the bits of one limb of the operand and the bits of its
//! neighbour, shifted the other way. A loop loads four limbs and their neighbours, at an
//! offset of one limb, into `q` registers and shifts two limbs per `ushl`, which shifts
//! each lane by the signed count in its own lane: left for a positive count and right for
//! a negative one. The mirror's loop takes one limb at a time, with `lsl`, `lsr` and
//! `orr`; the limbs left after the last block of four take that path here too. Every
//! aarch64 CPU has NEON, so the versions are in the table of level `baseline`.
//!
//! Below eight limbs the versions run the mirror's own code: with three limbs or fewer
//! the loop would not start.

use core::arch::asm;

/// `r = a << s` on `n >= 2` limbs, with NEON; returns the bits shifted out at the top.
///
/// # Safety
///
/// `n >= 2` and `1 <= s <= 63`; `a` is valid for reads, and `r` for writes, of `n` limbs,
/// and the two do not overlap.
#[inline]
unsafe fn shl_neon_raw(r: *mut u64, a: *const u64, n: usize, s: u32) -> u64 {
    let out: u64;
    // SAFETY: the block reads the `n` limbs at `a` and writes the `n` limbs at `r`, valid
    // by the caller's contract: limb `i >= 1` of `r` takes limbs `i` and `i - 1` of `a`.
    // The lanes of `vs` hold `s` and those of `vt` hold `s - 64`, a right shift by `64 -
    // s`; `ushl` reads the low byte of each lane as a signed count.
    unsafe {
        asm!(
            "dup {vs:v}.2d, {s}",
            "dup {vt:v}.2d, {sm}",
            // The bits shifted out, from the top limb, and the bottom limb, which takes
            // no bits from below.
            "add {x}, {a}, {n}, lsl #3",
            "ldr {x}, [{x}, #-8]",
            "lsr {out}, {x}, {t}",
            "ldr {x}, [{a}], #8",
            "lsl {x}, {x}, {s}",
            "str {x}, [{r}], #8",
            // Limbs 1 to n - 1: blocks of four, then one by one.
            "sub {n}, {n}, #1",
            "and {k}, {n}, #3",
            "lsr {n}, {n}, #2",
            "cbz {n}, 3f",
            "2:",
            "ldr {w0:q}, [{a}]",
            "ldur {w1:q}, [{a}, #-8]",
            "ldr {w2:q}, [{a}, #16]",
            "ldur {w3:q}, [{a}, #8]",
            "ushl {w0:v}.2d, {w0:v}.2d, {vs:v}.2d",
            "ushl {w1:v}.2d, {w1:v}.2d, {vt:v}.2d",
            "ushl {w2:v}.2d, {w2:v}.2d, {vs:v}.2d",
            "ushl {w3:v}.2d, {w3:v}.2d, {vt:v}.2d",
            "orr {w0:v}.16b, {w0:v}.16b, {w1:v}.16b",
            "orr {w2:v}.16b, {w2:v}.16b, {w3:v}.16b",
            "stp {w0:q}, {w2:q}, [{r}], #32",
            "add {a}, {a}, #32",
            "sub {n}, {n}, #1",
            "cbnz {n}, 2b",
            "3:",
            "cbz {k}, 5f",
            "4:",
            "ldur {x}, [{a}, #-8]",
            "ldr {y}, [{a}], #8",
            "lsl {y}, {y}, {s}",
            "lsr {x}, {x}, {t}",
            "orr {y}, {y}, {x}",
            "str {y}, [{r}], #8",
            "sub {k}, {k}, #1",
            "cbnz {k}, 4b",
            "5:",
            a = inout(reg) a => _,
            r = inout(reg) r => _,
            n = inout(reg) n => _,
            k = out(reg) _,
            x = out(reg) _,
            y = out(reg) _,
            s = in(reg) u64::from(s),
            t = in(reg) u64::from(64 - s),
            sm = in(reg) u64::from(s).wrapping_sub(64),
            out = out(reg) out,
            vs = out(vreg) _,
            vt = out(vreg) _,
            w0 = out(vreg) _,
            w1 = out(vreg) _,
            w2 = out(vreg) _,
            w3 = out(vreg) _,
            options(nostack),
        );
    }
    out
}

/// `r = a >> s` on `n >= 2` limbs, with NEON; returns the bits shifted out at the bottom,
/// at the top of a limb.
///
/// # Safety
///
/// As [`shl_neon_raw`].
#[inline]
unsafe fn shr_neon_raw(r: *mut u64, a: *const u64, n: usize, s: u32) -> u64 {
    let out: u64;
    // SAFETY: the block reads the `n` limbs at `a` and writes the `n` limbs at `r`, valid
    // by the caller's contract: limb `i <= n - 2` of `r` takes limbs `i` and `i + 1` of
    // `a`, and the top limb its own. The lanes of `vs` hold `-s`, a right shift by `s`,
    // and those of `vt` hold `64 - s`.
    unsafe {
        asm!(
            "dup {vs:v}.2d, {sm}",
            "dup {vt:v}.2d, {t}",
            // The bits shifted out, from the bottom limb, and the top limb, which takes
            // no bits from above.
            "ldr {x}, [{a}]",
            "lsl {out}, {x}, {t}",
            "sub {n}, {n}, #1",
            "ldr {x}, [{a}, {n}, lsl #3]",
            "lsr {x}, {x}, {s}",
            "str {x}, [{r}, {n}, lsl #3]",
            // Limbs 0 to n - 2: blocks of four, then one by one.
            "and {k}, {n}, #3",
            "lsr {n}, {n}, #2",
            "cbz {n}, 3f",
            "2:",
            "ldr {w0:q}, [{a}]",
            "ldur {w1:q}, [{a}, #8]",
            "ldr {w2:q}, [{a}, #16]",
            "ldur {w3:q}, [{a}, #24]",
            "ushl {w0:v}.2d, {w0:v}.2d, {vs:v}.2d",
            "ushl {w1:v}.2d, {w1:v}.2d, {vt:v}.2d",
            "ushl {w2:v}.2d, {w2:v}.2d, {vs:v}.2d",
            "ushl {w3:v}.2d, {w3:v}.2d, {vt:v}.2d",
            "orr {w0:v}.16b, {w0:v}.16b, {w1:v}.16b",
            "orr {w2:v}.16b, {w2:v}.16b, {w3:v}.16b",
            "stp {w0:q}, {w2:q}, [{r}], #32",
            "add {a}, {a}, #32",
            "sub {n}, {n}, #1",
            "cbnz {n}, 2b",
            "3:",
            "cbz {k}, 5f",
            "4:",
            "ldr {y}, [{a}], #8",
            "ldr {x}, [{a}]",
            "lsr {y}, {y}, {s}",
            "lsl {x}, {x}, {t}",
            "orr {y}, {y}, {x}",
            "str {y}, [{r}], #8",
            "sub {k}, {k}, #1",
            "cbnz {k}, 4b",
            "5:",
            a = inout(reg) a => _,
            r = inout(reg) r => _,
            n = inout(reg) n => _,
            k = out(reg) _,
            x = out(reg) _,
            y = out(reg) _,
            s = in(reg) u64::from(s),
            t = in(reg) u64::from(64 - s),
            sm = in(reg) u64::from(s).wrapping_neg(),
            out = out(reg) out,
            vs = out(vreg) _,
            vt = out(vreg) _,
            w0 = out(vreg) _,
            w1 = out(vreg) _,
            w2 = out(vreg) _,
            w3 = out(vreg) _,
            options(nostack),
        );
    }
    out
}

// ---------------------------------------------------------------------------------------
// The versions, with the signatures of the dispatch tables, which check the lengths of
// the slices and the shift before they call them (`dispatch::Kernels`).
// ---------------------------------------------------------------------------------------

/// [`scalar::shl_bits`](crate::asm::scalar::shl_bits) with NEON, from eight limbs on.
///
/// # Safety
///
/// The two slices have the same length, and `1 <= shift <= 63`.
pub(crate) unsafe fn shl_bits(rp: &mut [u64], ap: &[u64], shift: u32) -> u64 {
    debug_assert!(rp.len() == ap.len() && (1..64).contains(&shift));
    match rp.len() {
        0..=7 => crate::asm::scalar::shl_bits(rp, ap, shift),
        // SAFETY: the slices hold `n >= 8` limbs each and are disjoint, and the caller
        // guarantees the shift.
        n => unsafe { shl_neon_raw(rp.as_mut_ptr(), ap.as_ptr(), n, shift) },
    }
}

/// [`scalar::shr_bits`](crate::asm::scalar::shr_bits) with NEON, from eight limbs on.
///
/// # Safety
///
/// The two slices have the same length, and `1 <= shift <= 63`.
pub(crate) unsafe fn shr_bits(rp: &mut [u64], ap: &[u64], shift: u32) -> u64 {
    debug_assert!(rp.len() == ap.len() && (1..64).contains(&shift));
    match rp.len() {
        0..=7 => crate::asm::scalar::shr_bits(rp, ap, shift),
        // SAFETY: as in `shl_bits`.
        n => unsafe { shr_neon_raw(rp.as_mut_ptr(), ap.as_ptr(), n, shift) },
    }
}
