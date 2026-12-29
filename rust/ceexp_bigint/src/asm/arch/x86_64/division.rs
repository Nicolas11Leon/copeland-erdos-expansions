//! x86_64 versions of `divrem_1` and `divexact_by3` (#295, ADR-0012).
//!
//! **`divrem_1`** divides by an invariant limb as Möller and Granlund do (*Improved
//! division by invariant integers*, IEEE Transactions on Computers 60(2), 2011,
//! algorithm 4): with the divisor shifted up to its top bit, `dn = d 2^s`, and its
//! reciprocal `v = floor((2^128 - 1) / dn) - 2^64`, each limb of the quotient takes one
//! product `v u1`, one product modulo `2^64` and two corrections, the second of which
//! almost never runs. The mirror divides 128 bits by 64 through the runtime's software
//! routine for `u128`. On processors with a fast divider one `div` computes `v`, whose
//! dividend `(2^64 - 1 - dn, 2^64 - 1)` starts below `dn`; on the others, where it takes
//! some 90 cycles, products do (#517). `shld` shifts the dividend up by `s` bits as the
//! loop goes, and does nothing when `s = 0`.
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

/// [`scalar::invert_limb`](crate::asm::scalar::invert_limb) by one division of the processor.
///
/// # Panics
///
/// If the top bit of `d` is clear.
#[inline(always)]
pub(crate) fn invert_limb(d: u64) -> u64 {
    assert!(d >> 63 == 1, "invert_limb: {d:#x} is not normalized");
    // SAFETY: the high limb, `2^64 - 1 - d`, is below `d`, whose top bit is set.
    unsafe { div_2by1(!d, u64::MAX, d) }.0
}

/// `(floor(x / d), x mod d)`, by one division of the processor when `x < 2^64 d`, and by two
/// otherwise.
///
/// # Panics
///
/// If `d` is zero.
#[inline(always)]
pub(crate) fn divrem_dword_1(x: u128, d: u64) -> (u128, u64) {
    let (high, low) = ((x >> 64) as u64, x as u64);
    let (q1, rest) = if high < d {
        (0, high)
    } else {
        (high / d, high % d)
    };
    // SAFETY: `rest` is `high mod d`, below `d`; a zero `d` has already panicked in `high / d`.
    let (q0, r) = unsafe { div_2by1(rest, low, d) };
    (u128::from(q1) << 64 | u128::from(q0), r)
}

/// `(q, r)` with `high 2^64 + low = q d + r` and `r < d`, by the `div` of the processor.
///
/// # Safety
///
/// `high < d`: otherwise the quotient does not fit in a limb, and the division faults.
#[inline(always)]
unsafe fn div_2by1(high: u64, low: u64, d: u64) -> (u64, u64) {
    debug_assert!(high < d);
    let (q, r): (u64, u64);
    // SAFETY: the quotient fits in `rax`, as `high < d` by the caller's contract, so the
    // division does not fault. It reads and writes registers alone. It is not `pure`, which
    // would let the compiler move it before the test that its caller's contract rests on.
    unsafe {
        asm!(
            "div {d}",
            d = in(reg) d,
            inout("rax") low => q,
            inout("rdx") high => r,
            options(nomem, nostack),
        );
    }
    (q, r)
}

/// `q = floor(a / d)` on `n >= 1` limbs, by the division of Möller and Granlund, for `dn = d
/// 2^s` with its top bit set and its reciprocal `v`; returns `a mod d`.
///
/// # Safety
///
/// `n >= 1`, `s <= 63`, `dn 2^-s` is an integer, `dn` has its top bit set and `v` is its
/// reciprocal; `a` is valid for reads, and `q` for writes, of `n` limbs, and `q` does not
/// overlap `a`.
#[inline]
unsafe fn divrem_1_raw(q: *mut u64, a: *const u64, n: usize, dn: u64, v: u64, s: u32) -> u64 {
    let rem: u64;
    // SAFETY: the block reads the `n` limbs at `a`, from the top, and writes the `n` limbs
    // at `q`, valid by the caller's contract. Algorithm 4 of the paper keeps each remainder
    // below `dn`, which the next step requires, and the last one, shifted back, is `a mod d`.
    unsafe {
        asm!(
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
            d = in(reg) dn,
            v = in(reg) v,
            t = out(reg) _,
            u = out(reg) _,
            x = out(reg) _,
            r = out(reg) rem,
            in("rcx") u64::from(s),
            out("rax") _,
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
        n => {
            let s = d.leading_zeros();
            let dn = d << s;
            let v = crate::asm::invert_limb(dn);
            // SAFETY: the slices hold `n >= 2` limbs each and are disjoint; `d >= 1`, so
            // `s <= 63` and `dn` has its top bit set, and `v` is its reciprocal.
            unsafe { divrem_1_raw(qp.as_mut_ptr(), ap.as_ptr(), n, dn, v, s) }
        }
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

#[cfg(test)]
mod tests {
    /// The division and the products give the same reciprocal, whichever the dispatch takes.
    #[test]
    #[cfg_attr(miri, ignore = "Miri runs no assembly")]
    fn the_reciprocal_by_division_matches_the_mirror() {
        let mut x = 0x517_u64;
        for shift in 0..63 {
            for d in [
                1 << 63,
                (1 << 63) | 1 << shift,
                u64::MAX,
                u64::MAX - (1 << shift),
            ] {
                assert_eq!(
                    super::invert_limb(d),
                    crate::asm::scalar::invert_limb(d),
                    "{d:#x}"
                );
            }
            for _ in 0..512 {
                x = x
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                let d = x | 1 << 63;
                assert_eq!(
                    super::invert_limb(d),
                    crate::asm::scalar::invert_limb(d),
                    "{d:#x}"
                );
            }
        }
    }

    #[test]
    #[cfg_attr(miri, ignore = "Miri runs no assembly")]
    fn the_division_of_two_limbs_by_one_matches_u128() {
        let mut x = 0x517_u64;
        let mut next = || {
            x = x
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            x ^ (x >> 29)
        };
        for shift in 0..64 {
            for d in [u64::MAX >> shift, 1 << shift, next() >> shift | 1] {
                for high in [0, 1, d - 1, d, u64::MAX, next(), next() >> shift] {
                    for low in [0, 1, u64::MAX, next()] {
                        let x = u128::from(high) << 64 | u128::from(low);
                        let want = (x / u128::from(d), (x % u128::from(d)) as u64);
                        assert_eq!(super::divrem_dword_1(x, d), want, "{x:#x} by {d:#x}");
                    }
                }
            }
        }
    }

    #[test]
    #[cfg_attr(miri, ignore = "Miri runs no assembly")]
    #[should_panic(expected = "attempt to divide by zero")]
    fn the_division_of_two_limbs_by_one_refuses_zero() {
        super::divrem_dword_1(1 << 64, 0);
    }

    #[test]
    #[cfg_attr(miri, ignore = "Miri runs no assembly")]
    #[should_panic(expected = "invert_limb: 0x7fffffffffffffff is not normalized")]
    fn the_reciprocal_by_division_refuses_a_divisor_that_is_not_normalized() {
        super::invert_limb(u64::MAX >> 1);
    }
}
