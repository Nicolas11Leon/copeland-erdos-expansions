//! x86_64 versions of `divrem_1` and `divexact_by3` (#295, ADR-0012).
//!
//! **`divrem_1`** divides by an invariant limb as Möller and Granlund do (*Improved
//! division by invariant integers*, IEEE Transactions on Computers 60(2), 2011,
//! algorithm 4): with the divisor shifted up to its top bit, `dn = d 2^s`, and its
//! reciprocal `v = floor((2^128 - 1) / dn) - 2^64`, each limb of the quotient takes one
//! product `v u1`, one product modulo `2^64` and two corrections, the second of which
//! almost never runs. The mirror divides 128 bits by 64 through the runtime's software
//! routine for `u128`. One `div` computes `v`, whose dividend `(2^64 - 1 - dn, 2^64 - 1)`
//! starts below `dn`; `shld` shifts the dividend up by `s` bits as the loop goes, and does
//! nothing when `s = 0`.
//!
//! **`divexact_by3`** multiplies each limb by `m = (2^64 - 1) / 3` instead of dividing:
//! since `3 m = 2^64 - 1`, the quotient modulo `2^(64 n)` is `-m a (1 + 2^64 + ... +
//! 2^(64 (n - 1)))`, a running difference of the halves of the products. A value `h`
//! carries it from limb to limb: the limb of the quotient is `h` minus the low half of `m
//! a_i`, and the next `h` subtracts the high half and the borrow. `h` stays `c m`, where
//! `c` is the borrow of the mirror after the limb, 0, 1 or 2, so the last one gives `ap
//! mod 3`. The products do not wait for each other; the chain from limb to limb is one
//! `sub` and one `sbb`, where the mirror's runs through a product by the inverse of 3 and
//! another by 3.
//!
//! Both use instructions of every x86_64 CPU (`mul`, `imul`, `div`, `shld`, `cmov`): a
//! version with `mulx` gains nothing, since the loops wait on their chains, not on the
//! products.

use core::arch::asm;

/// `q = floor(a / d)` on `n >= 1` limbs, by the division of Möller and Granlund; returns
/// `a mod d`.
///
/// # Safety
///
/// `n >= 1` and `d >= 1`; `a` is valid for reads, and `q` for writes, of `n` limbs, and
/// `q` does not overlap `a`.
#[inline]
unsafe fn divrem_1_raw(q: *mut u64, a: *const u64, n: usize, d: u64) -> u64 {
    let rem: u64;
    // SAFETY: the block reads the `n` limbs at `a`, from the top, and writes the `n` limbs
    // at `q`, valid by the caller's contract. `bsr` finds a bit, since `d >= 1`; the
    // `div` that computes `v` divides `(2^64 - 1 - dn) 2^64 + 2^64 - 1` by `dn`, whose
    // top bit is set, so the high limb is below `dn` and the quotient fits in `rax`.
    // Algorithm 4 of the paper keeps each remainder below `dn`, which the next step
    // requires, and the last one, shifted back, is `a mod d`.
    unsafe {
        asm!(
            // s = 63 - (the index of the top bit of d), and dn = d 2^s.
            "bsr rcx, {d}",
            "xor ecx, 63",
            "shl {d}, cl",
            "mov rdx, {d}",
            "not rdx",
            "mov rax, -1",
            "div {d}",
            "mov {v}, rax",
            // The top limb shifted up: its top s bits start the remainder, below dn.
            "mov {t}, qword ptr [{a} + 8*{n} - 8]",
            "xor {r:e}, {r:e}",
            "shld {r}, {t}, cl",
            "dec {n}",
            "jz 3f",
            // Limb i = n of the quotient, from the top down to 1: u0 = t takes the top s
            // bits of the limb below, and u1 = r.
            ".p2align 4",
            "2:",
            "mov {u}, qword ptr [{a} + 8*{n} - 8]",
            "shld {t}, {u}, cl",
            // (q1, q0) = v u1 + (u1 + 1, u0).
            "mov rax, {v}",
            "mul {r}",
            "lea {x}, [{r} + 1]",
            "add rax, {t}",
            "adc rdx, {x}",
            // r = u0 - q1 dn modulo 2^64; if r > q0, q1 - 1 and r + dn.
            "mov {x}, rdx",
            "imul {x}, {d}",
            "mov {r}, {t}",
            "sub {r}, {x}",
            "lea {x}, [{r} + {d}]",
            "cmp rax, {r}",
            "cmovb {r}, {x}",
            "sbb rdx, 0",
            // Almost never: r >= dn, so q1 + 1 and r - dn.
            "cmp {r}, {d}",
            "jae 7f",
            "6:",
            "mov qword ptr [{q} + 8*{n}], rdx",
            "mov {t}, {u}",
            "dec {n}",
            "jnz 2b",
            // Limb 0, whose u0 takes no bits from below.
            "3:",
            "shl {t}, cl",
            "mov rax, {v}",
            "mul {r}",
            "lea {x}, [{r} + 1]",
            "add rax, {t}",
            "adc rdx, {x}",
            "mov {x}, rdx",
            "imul {x}, {d}",
            "mov {r}, {t}",
            "sub {r}, {x}",
            "lea {x}, [{r} + {d}]",
            "cmp rax, {r}",
            "cmovb {r}, {x}",
            "sbb rdx, 0",
            "cmp {r}, {d}",
            "jae 9f",
            "8:",
            "mov qword ptr [{q}], rdx",
            "shr {r}, cl",
            "jmp 5f",
            "7:",
            "sub {r}, {d}",
            "inc rdx",
            "jmp 6b",
            "9:",
            "sub {r}, {d}",
            "inc rdx",
            "jmp 8b",
            "5:",
            a = in(reg) a,
            q = in(reg) q,
            n = inout(reg) n => _,
            d = inout(reg) d => _,
            v = out(reg) _,
            t = out(reg) _,
            u = out(reg) _,
            x = out(reg) _,
            r = out(reg) rem,
            out("rax") _,
            out("rcx") _,
            out("rdx") _,
            options(nostack),
        );
    }
    rem
}

/// `m = (2^64 - 1) / 3`, so that `3 m = 2^64 - 1`.
const THIRD: u64 = u64::MAX / 3;

/// `r = (a + c 2^(64 n)) / 3`, as [`scalar::divexact_by3`](crate::asm::scalar::divexact_by3), on
/// `n >= 1` limbs; returns `c THIRD`, where `c` is the last borrow, 0, 1 or 2.
///
/// # Safety
///
/// `n >= 1`; `a` is valid for reads, and `r` for writes, of `n` limbs; `r` equals `a` or
/// does not overlap it.
#[inline]
unsafe fn divexact_by3_raw(r: *mut u64, a: *const u64, n: usize) -> u64 {
    let h: u64;
    // SAFETY: the block reads the `n` limbs at `a` and writes the `n` limbs at `r`, valid
    // by the caller's contract, each limb of `a` before the limb of `r` at its index. `mul`
    // writes the flags, but the borrow of each `sub` goes to the `sbb` after it, with only
    // a `mov` between; nothing else carries from one limb to the next but `h`.
    unsafe {
        asm!(
            "xor {h:e}, {h:e}",
            "mov {k:e}, {n:e}",
            "and {k:e}, 3",
            "shr {n}, 2",
            "jz 3f",
            ".p2align 4",
            "2:",
            "mov rax, qword ptr [{a}]",
            "mul {m}",
            "sub {h}, rax",
            "mov qword ptr [{r}], {h}",
            "sbb {h}, rdx",
            "mov rax, qword ptr [{a} + 8]",
            "mul {m}",
            "sub {h}, rax",
            "mov qword ptr [{r} + 8], {h}",
            "sbb {h}, rdx",
            "mov rax, qword ptr [{a} + 16]",
            "mul {m}",
            "sub {h}, rax",
            "mov qword ptr [{r} + 16], {h}",
            "sbb {h}, rdx",
            "mov rax, qword ptr [{a} + 24]",
            "mul {m}",
            "sub {h}, rax",
            "mov qword ptr [{r} + 24], {h}",
            "sbb {h}, rdx",
            "add {a}, 32",
            "add {r}, 32",
            "dec {n}",
            "jnz 2b",
            "3:",
            "test {k:e}, {k:e}",
            "jz 5f",
            "4:",
            "mov rax, qword ptr [{a}]",
            "mul {m}",
            "sub {h}, rax",
            "mov qword ptr [{r}], {h}",
            "sbb {h}, rdx",
            "add {a}, 8",
            "add {r}, 8",
            "dec {k:e}",
            "jnz 4b",
            "5:",
            a = inout(reg) a => _,
            r = inout(reg) r => _,
            n = inout(reg) n => _,
            k = out(reg) _,
            m = in(reg) THIRD,
            h = out(reg) h,
            out("rax") _,
            out("rdx") _,
            options(nostack),
        );
    }
    h
}

// ---------------------------------------------------------------------------------------
// The versions, with the signatures of the dispatch tables, which check the lengths of
// the slices and the divisor before they call them (`dispatch::Kernels`).
// ---------------------------------------------------------------------------------------

/// [`scalar::divrem_1`](crate::asm::scalar::divrem_1) by the division of Möller and Granlund,
/// from two limbs on.
///
/// # Safety
///
/// The two slices have the same length, and `d >= 1`.
pub(crate) unsafe fn divrem_1(qp: &mut [u64], ap: &[u64], d: u64) -> u64 {
    debug_assert!(qp.len() == ap.len() && d != 0);
    match qp.len() {
        // A single limb takes one `div`, as in the mirror, and no reciprocal.
        0..=1 => crate::asm::scalar::divrem_1(qp, ap, d),
        // SAFETY: the slices hold `n >= 2` limbs each and are disjoint, and the caller
        // guarantees `d >= 1`.
        n => unsafe { divrem_1_raw(qp.as_mut_ptr(), ap.as_ptr(), n, d) },
    }
}

/// [`scalar::divexact_by3`](crate::asm::scalar::divexact_by3) by products by `(2^64 - 1) / 3`.
///
/// # Safety
///
/// The two slices have the same length.
pub(crate) unsafe fn divexact_by3(rp: &mut [u64], ap: &[u64]) -> u64 {
    debug_assert_eq!(rp.len(), ap.len());
    if rp.is_empty() {
        return 0;
    }
    // SAFETY: the slices hold `n >= 1` limbs each and are disjoint.
    let h = unsafe { divexact_by3_raw(rp.as_mut_ptr(), ap.as_ptr(), rp.len()) };
    // `h = c THIRD`, whose low two bits are `c`; `ap = -c` modulo 3.
    (3 - (h & 3)) % 3
}
