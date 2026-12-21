//! aarch64 versions of `divrem_1` and `divexact_by3` (#295, ADR-0012).
//!
//! The algorithms are those of the x86_64 versions ([`crate::asm::arch::x86_64`] on that
//! target): `divrem_1` divides by an invariant limb as Möller and Granlund do (*Improved
//! division by invariant integers*, IEEE Transactions on Computers 60(2), 2011,
//! algorithm 4), and `divexact_by3` runs a difference of the halves of the products by
//! `(2^64 - 1) / 3` through `subs` and `sbc`. aarch64 has no instruction that divides
//! 128 bits by 64, so the mirror's `u128` division runs the runtime's software routine
//! for every limb; here it runs once, for the reciprocal, and each limb of the quotient
//! takes `mul`, `umulh` and `msub`. A shift by a register count `c` shifts by `c mod 64`,
//! so the bits that the limb below gives, `a >> (64 - s)`, are `(a >> 1) >> (63 - s)`,
//! which is 0 when `s = 0`.
//!
//! Below four limbs the versions run the mirror's own code, as the linear kernels do
//! ([`super::limbs`]).

use core::arch::asm;

/// The reciprocal of a normalized limb `d`, as [`scalar::invert_limb`](crate::asm::scalar::invert_limb):
/// `2^128 - 1 - 2^64 d = (2^64 - 1 - d) 2^64 + 2^64 - 1`, whose high limb is below `d`, so
/// the runtime divides two limbs by one, with a quotient that fits in a limb.
#[inline]
fn reciprocal(d: u64) -> u64 {
    debug_assert!(d >> 63 == 1);
    let n = (u128::from(!d) << 64) | u128::from(u64::MAX);
    (n / u128::from(d)) as u64
}

/// `q = floor(a / d)` on `n >= 1` limbs, by the division of Möller and Granlund with
/// `dn = d 2^s` and its reciprocal `v`; returns `a mod d`.
///
/// # Safety
///
/// `n >= 1`, `dn` has its top bit set, `dn = d 2^s` with `s <= 63`, and `v` is the
/// reciprocal of `dn`; `a` is valid for reads, and `q` for writes, of `n` limbs, and `q`
/// does not overlap `a`.
#[inline]
unsafe fn divrem_1_raw(q: *mut u64, a: *const u64, n: usize, dn: u64, v: u64, s: u32) -> u64 {
    let rem: u64;
    // SAFETY: the block reads the `n` limbs at `a`, from the top, and writes the `n`
    // limbs at `q`, valid by the caller's contract. Algorithm 4 of the paper keeps each
    // remainder below `dn`, which the next step requires; the first is the top `s` bits
    // of `a`, below `2^s <= dn`, and the last, shifted back, is `a mod d`. The flags of
    // each `cmp` reach their `csel` and `b.hs` through `add`, `sub` and `csel`, which
    // leave them alone.
    unsafe {
        asm!(
            "add {a}, {a}, {n}, lsl #3",
            "add {q}, {q}, {n}, lsl #3",
            "ldr {t}, [{a}, #-8]!",
            "lsr {r}, {t}, #1",
            "lsr {r}, {r}, {ns}",
            "subs {n}, {n}, #1",
            "b.eq 3f",
            // Limbs n - 1 down to 1 of the quotient: u0 = t takes the top s bits of the
            // limb below, and u1 = r.
            "2:",
            "ldr {u}, [{a}, #-8]!",
            "lsl {t}, {t}, {s}",
            "lsr {x}, {u}, #1",
            "lsr {x}, {x}, {ns}",
            "orr {t}, {t}, {x}",
            // (q1, q0) = v u1 + (u1 + 1, u0).
            "mul {q0}, {r}, {v}",
            "umulh {q1}, {r}, {v}",
            "add {x}, {r}, #1",
            "adds {q0}, {q0}, {t}",
            "adc {q1}, {q1}, {x}",
            // r = u0 - q1 dn modulo 2^64; if r > q0, q1 - 1 and r + dn.
            "msub {r}, {q1}, {dn}, {t}",
            "cmp {r}, {q0}",
            "add {x}, {r}, {dn}",
            "csel {r}, {x}, {r}, hi",
            "sub {x}, {q1}, #1",
            "csel {q1}, {x}, {q1}, hi",
            // Almost never: r >= dn, so q1 + 1 and r - dn.
            "cmp {r}, {dn}",
            "b.hs 7f",
            "6:",
            "str {q1}, [{q}, #-8]!",
            "mov {t}, {u}",
            "subs {n}, {n}, #1",
            "b.ne 2b",
            // Limb 0, whose u0 takes no bits from below.
            "3:",
            "lsl {t}, {t}, {s}",
            "mul {q0}, {r}, {v}",
            "umulh {q1}, {r}, {v}",
            "add {x}, {r}, #1",
            "adds {q0}, {q0}, {t}",
            "adc {q1}, {q1}, {x}",
            "msub {r}, {q1}, {dn}, {t}",
            "cmp {r}, {q0}",
            "add {x}, {r}, {dn}",
            "csel {r}, {x}, {r}, hi",
            "sub {x}, {q1}, #1",
            "csel {q1}, {x}, {q1}, hi",
            "cmp {r}, {dn}",
            "b.hs 9f",
            "8:",
            "str {q1}, [{q}, #-8]!",
            "lsr {r}, {r}, {s}",
            "b 5f",
            "7:",
            "sub {r}, {r}, {dn}",
            "add {q1}, {q1}, #1",
            "b 6b",
            "9:",
            "sub {r}, {r}, {dn}",
            "add {q1}, {q1}, #1",
            "b 8b",
            "5:",
            a = inout(reg) a => _,
            q = inout(reg) q => _,
            n = inout(reg) n => _,
            dn = in(reg) dn,
            v = in(reg) v,
            s = in(reg) u64::from(s),
            ns = in(reg) u64::from(63 - s),
            t = out(reg) _,
            u = out(reg) _,
            x = out(reg) _,
            q0 = out(reg) _,
            q1 = out(reg) _,
            r = out(reg) rem,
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
    // by the caller's contract, each block of limbs of `a` before the limbs of `r` at the
    // same indices. Each `subs` sets C to the complement of its borrow, and the `sbc`
    // after it subtracts that borrow; `mul`, `umulh`, loads and stores leave C alone,
    // and nothing else carries from one limb to the next but `h`.
    unsafe {
        asm!(
            "mov {h}, xzr",
            "and {k}, {n}, #3",
            "lsr {n}, {n}, #2",
            "cbz {n}, 3f",
            "2:",
            "ldp {x0}, {x1}, [{a}], #16",
            "ldp {x2}, {x3}, [{a}], #16",
            "mul {l0}, {x0}, {m}",
            "umulh {h0}, {x0}, {m}",
            "mul {l1}, {x1}, {m}",
            "umulh {h1}, {x1}, {m}",
            "mul {l2}, {x2}, {m}",
            "umulh {h2}, {x2}, {m}",
            "mul {l3}, {x3}, {m}",
            "umulh {h3}, {x3}, {m}",
            "subs {x0}, {h}, {l0}",
            "sbc {h}, {x0}, {h0}",
            "subs {x1}, {h}, {l1}",
            "sbc {h}, {x1}, {h1}",
            "subs {x2}, {h}, {l2}",
            "sbc {h}, {x2}, {h2}",
            "subs {x3}, {h}, {l3}",
            "sbc {h}, {x3}, {h3}",
            "stp {x0}, {x1}, [{r}], #16",
            "stp {x2}, {x3}, [{r}], #16",
            "sub {n}, {n}, #1",
            "cbnz {n}, 2b",
            "3:",
            "cbz {k}, 5f",
            "4:",
            "ldr {x0}, [{a}], #8",
            "mul {l0}, {x0}, {m}",
            "umulh {h0}, {x0}, {m}",
            "subs {x0}, {h}, {l0}",
            "sbc {h}, {x0}, {h0}",
            "str {x0}, [{r}], #8",
            "sub {k}, {k}, #1",
            "cbnz {k}, 4b",
            "5:",
            a = inout(reg) a => _,
            r = inout(reg) r => _,
            n = inout(reg) n => _,
            k = out(reg) _,
            m = in(reg) THIRD,
            h = out(reg) h,
            x0 = out(reg) _,
            x1 = out(reg) _,
            x2 = out(reg) _,
            x3 = out(reg) _,
            l0 = out(reg) _,
            l1 = out(reg) _,
            l2 = out(reg) _,
            l3 = out(reg) _,
            h0 = out(reg) _,
            h1 = out(reg) _,
            h2 = out(reg) _,
            h3 = out(reg) _,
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
/// from four limbs on.
///
/// # Safety
///
/// The two slices have the same length, and `d >= 1`.
pub(crate) unsafe fn divrem_1(qp: &mut [u64], ap: &[u64], d: u64) -> u64 {
    debug_assert!(qp.len() == ap.len() && d != 0);
    match qp.len() {
        0..=3 => crate::asm::scalar::divrem_1(qp, ap, d),
        n => {
            let s = d.leading_zeros();
            let dn = d << s;
            // SAFETY: the slices hold `n >= 4` limbs each and are disjoint; `d >= 1`, so
            // `s <= 63` and `dn` has its top bit set, and `v` is its reciprocal.
            unsafe { divrem_1_raw(qp.as_mut_ptr(), ap.as_ptr(), n, dn, reciprocal(dn), s) }
        }
    }
}

/// [`scalar::divexact_by3`](crate::asm::scalar::divexact_by3) by products by `(2^64 - 1) / 3`,
/// from four limbs on.
///
/// # Safety
///
/// The two slices have the same length.
pub(crate) unsafe fn divexact_by3(rp: &mut [u64], ap: &[u64]) -> u64 {
    debug_assert_eq!(rp.len(), ap.len());
    match rp.len() {
        0..=3 => crate::asm::scalar::divexact_by3(rp, ap),
        n => {
            // SAFETY: the slices hold `n >= 4` limbs each and are disjoint.
            let h = unsafe { divexact_by3_raw(rp.as_mut_ptr(), ap.as_ptr(), n) };
            // `h = c THIRD`, whose low two bits are `c`; `ap = -c` modulo 3.
            (3 - (h & 3)) % 3
        }
    }
}
