//! aarch64 version of `decimal_chunks` with NEON (#302, ADR-0012).
//!
//! A chunk of 19 ASCII digits takes its top three digits apart and the other sixteen in
//! one `q` register. Less `'0'` in each byte, a product by the weights 10 and 1 in turn and
//! `uaddlp`, which adds each pair of lanes into a lane twice as wide, leave two digits in
//! each 16-bit lane; the same with 100 and 1 leaves four in each 32-bit lane, and with
//! 10,000 and 1 eight in each 64-bit lane. `madd` by `10^8` gives the sixteen digits. No
//! product overflows its lane: 90, 9,900 and 99,990,000 at most. A byte less `'0'` is a
//! digit when it is at most 9 unsigned: `cmhi` against 9 marks the others, an OR gathers
//! the marks, and `umaxv` reads them at the end. Every aarch64 CPU has NEON, so the version
//! is in the table of level `baseline`.
//!
//! The top three digits of each chunk take the mirror's code.

use crate::asm::scalar::{self, DECIMAL_CHUNK_DIGITS, TEN_16};
use core::arch::asm;

/// The values of the sixteen low digits of `chunks` chunks of 19 bytes from `digits`, into
/// `values`; returns whether each of those bytes is a digit.
///
/// # Safety
///
/// `chunks >= 1`; `digits` is valid for reads of `19 chunks` bytes, and `values` for
/// writes of `chunks` limbs.
#[inline]
unsafe fn low_digits_raw(values: *mut u64, digits: *const u8, chunks: usize) -> bool {
    let bad: u64;
    // SAFETY: chunk `i` reads the 16 bytes from `digits + 19 i + 3`, which end at `digits +
    // 19 (i + 1)`, and writes the limb at `values + 8 i` bytes: all within the caller's
    // ranges, since `i < chunks`.
    unsafe {
        asm!(
            // '0' and 9 in every byte; the weights 10, 1 of the bytes, 100, 1 of the 16-bit
            // lanes and 10,000, 1 of the 32-bit lanes; and 10^8.
            "movi {zero:v}.16b, #0x30",
            "movi {nine:v}.16b, #9",
            "movi {marks:v}.16b, #0",
            "movi {w1:v}.8h, #10",
            "orr {w1:v}.8h, #1, lsl #8",
            "movi {w2:v}.4s, #100",
            "orr {w2:v}.4s, #1, lsl #16",
            "mov {t}, #0x2710",
            "movk {t}, #1, lsl #32",
            "dup {w3:v}.2d, {t}",
            "mov {ten8}, #0xe100",
            "movk {ten8}, #0x5f5, lsl #16",
            "2:",
            "ldur {x:q}, [{d}, #3]",
            "sub {x:v}.16b, {x:v}.16b, {zero:v}.16b",
            "cmhi {y:v}.16b, {x:v}.16b, {nine:v}.16b",
            "orr {marks:v}.16b, {marks:v}.16b, {y:v}.16b",
            "mul {x:v}.16b, {x:v}.16b, {w1:v}.16b",
            "uaddlp {x:v}.8h, {x:v}.16b",
            "mul {x:v}.8h, {x:v}.8h, {w2:v}.8h",
            "uaddlp {x:v}.4s, {x:v}.8h",
            "mul {x:v}.4s, {x:v}.4s, {w3:v}.4s",
            "uaddlp {x:v}.2d, {x:v}.4s",
            // top 10^8 + low.
            "mov {t}, {x:v}.d[0]",
            "mov {u}, {x:v}.d[1]",
            "madd {t}, {t}, {ten8}, {u}",
            "str {t}, [{v}], #8",
            "add {d}, {d}, #19",
            "subs {n}, {n}, #1",
            "b.ne 2b",
            "umaxv {y:b}, {marks:v}.16b",
            "umov {bad:w}, {y:v}.b[0]",
            v = inout(reg) values => _,
            d = inout(reg) digits => _,
            n = inout(reg) chunks => _,
            t = out(reg) _,
            u = out(reg) _,
            ten8 = out(reg) _,
            bad = out(reg) bad,
            zero = out(vreg) _,
            nine = out(vreg) _,
            marks = out(vreg) _,
            w1 = out(vreg) _,
            w2 = out(vreg) _,
            w3 = out(vreg) _,
            x = out(vreg) _,
            y = out(vreg) _,
            options(nostack),
        );
    }
    bad == 0
}

/// [`scalar::decimal_chunks`] with NEON for the sixteen low digits of each chunk, and with
/// the mirror's code for the top three.
///
/// # Safety
///
/// `digits` holds 19 bytes for each of the `values`.
pub(crate) unsafe fn decimal_chunks_neon(values: &mut [u64], digits: &[u8]) -> bool {
    debug_assert_eq!(digits.len(), DECIMAL_CHUNK_DIGITS * values.len());
    if values.is_empty() {
        return true;
    }
    // SAFETY: the chunks take `19 values.len()` bytes of `digits` and `values.len()` limbs
    // of `values`, the lengths of the two slices.
    let mut valid = unsafe { low_digits_raw(values.as_mut_ptr(), digits.as_ptr(), values.len()) };
    for (value, chunk) in values
        .iter_mut()
        .zip(digits.chunks_exact(DECIMAL_CHUNK_DIGITS))
    {
        let (head, ok) = scalar::head_digits(chunk);
        *value = value.wrapping_add(head.wrapping_mul(TEN_16));
        valid &= ok;
    }
    if !valid {
        values.fill(0);
    }
    valid
}
