//! x86_64 version of `decimal_chunks` with AVX2 (#302, ADR-0012).
//!
//! A chunk of 19 ASCII digits takes its top three digits apart and the other sixteen in
//! one vector of 16 bytes; a loop takes two chunks, one in each half of a `ymm` register.
//! Less `'0'` in each byte, `vpmaddubsw` multiplies the digits by 10 and 1 in turn and adds
//! each pair, which leaves two digits in each 16-bit lane; `vpmaddwd` by 100 and 1 leaves
//! four in each 32-bit lane, `vpackusdw` packs those back into 16-bit lanes, and
//! `vpmaddwd` by 10,000 and 1 leaves eight in each 32-bit lane. `vpmuludq` by `10^8` and a
//! sum give the sixteen digits in a 64-bit lane. A byte less `'0'` is a digit when it is at
//! most 9 unsigned: `vpsubusb` by 9 leaves zero exactly then, and an OR of those
//! differences marks any byte that is not one. The mirror's word products take eight
//! digits with three products and some masks; these take sixteen with four instructions
//! of products.
//!
//! The top three digits of each chunk, and a last chunk without a pair, take the mirror's
//! code. The loop writes nine vector registers and declares them clobbered, and ends with
//! `vzeroupper` when the crate is built without the target feature `avx` (the macro
//! `vzeroupper!`).

use crate::asm::scalar::{self, DECIMAL_CHUNK_DIGITS, TEN_16};
use core::arch::asm;

/// The values of the sixteen low digits of the chunks of `pairs` pairs of chunks of 19
/// bytes from `digits`, into `values`; returns whether each of those bytes is a digit.
///
/// # Safety
///
/// The CPU has AVX2; `pairs >= 1`; `digits` is valid for reads of `38 pairs` bytes, and
/// `values` for writes of `2 pairs` limbs.
#[inline]
unsafe fn low_digits_raw(values: *mut u64, digits: *const u8, pairs: usize) -> bool {
    let bad: u8;
    // SAFETY: pair `i` reads the 16 bytes from `digits + 38 i + 3` and from `digits + 38 i
    // + 22`, which end at `digits + 38 (i + 1)`, and writes the two limbs at `values + 16 i`
    // bytes: all within the caller's ranges, since `i < pairs`. The caller guarantees AVX2.
    // The block declares the vector registers it writes clobbered, and ends with
    // `vzeroupper` when built without the target feature `avx`.
    unsafe {
        asm!(
            // '0' and 9 in every byte, the weights 10 and 1 of the bytes, 100 and 1 of the
            // 16-bit lanes and 10,000 and 1 of the 16-bit lanes, and 10^8 in every 64-bit
            // lane; ymm5 gathers the bytes that are not digits.
            "mov {t:e}, 0x30303030",
            "vmovd xmm15, {t:e}",
            "vpbroadcastd ymm15, xmm15",
            "mov {t:e}, 0x09090909",
            "vmovd xmm14, {t:e}",
            "vpbroadcastd ymm14, xmm14",
            "mov {t:e}, 0x010a010a",
            "vmovd xmm13, {t:e}",
            "vpbroadcastd ymm13, xmm13",
            "mov {t:e}, 0x00010064",
            "vmovd xmm12, {t:e}",
            "vpbroadcastd ymm12, xmm12",
            "mov {t:e}, 0x00012710",
            "vmovd xmm11, {t:e}",
            "vpbroadcastd ymm11, xmm11",
            "mov {t:e}, 100000000",
            "vmovq xmm10, {t}",
            "vpbroadcastq ymm10, xmm10",
            "vpxor xmm5, xmm5, xmm5",
            ".p2align 4",
            "2:",
            // The sixteen low digits of two chunks, one in each half.
            "vmovdqu xmm0, xmmword ptr [{d} + 3]",
            "vinserti128 ymm0, ymm0, xmmword ptr [{d} + 22], 1",
            "vpsubb ymm0, ymm0, ymm15",
            "vpsubusb ymm1, ymm0, ymm14",
            "vpor ymm5, ymm5, ymm1",
            // Two, four and eight digits per lane: in each half, the 32-bit lanes hold the
            // top eight digits and the low eight, twice.
            "vpmaddubsw ymm0, ymm0, ymm13",
            "vpmaddwd ymm0, ymm0, ymm12",
            "vpackusdw ymm0, ymm0, ymm0",
            "vpmaddwd ymm0, ymm0, ymm11",
            // top 10^8 + low in each 64-bit lane.
            "vpmuludq ymm1, ymm0, ymm10",
            "vpsrlq ymm0, ymm0, 32",
            "vpaddq ymm0, ymm0, ymm1",
            "vmovq qword ptr [{v}], xmm0",
            "vextracti128 xmm1, ymm0, 1",
            "vmovq qword ptr [{v} + 8], xmm1",
            "add {d}, 38",
            "add {v}, 16",
            "dec {n}",
            "jnz 2b",
            "vptest ymm5, ymm5",
            "setnz {bad}",
            vzeroupper!(),
            v = inout(reg) values => _,
            d = inout(reg) digits => _,
            n = inout(reg) pairs => _,
            t = out(reg) _,
            bad = out(reg_byte) bad,
            out("ymm0") _,
            out("ymm1") _,
            out("ymm5") _,
            out("ymm10") _,
            out("ymm11") _,
            out("ymm12") _,
            out("ymm13") _,
            out("ymm14") _,
            out("ymm15") _,
            options(nostack),
        );
    }
    bad == 0
}

/// [`scalar::decimal_chunks`] with AVX2 for each pair of chunks, and with the mirror's code
/// for the top three digits of each chunk and for a last chunk without a pair.
///
/// # Safety
///
/// The CPU has AVX2, and `digits` holds 19 bytes for each of the `values`.
pub(crate) unsafe fn decimal_chunks_avx2(values: &mut [u64], digits: &[u8]) -> bool {
    debug_assert_eq!(digits.len(), DECIMAL_CHUNK_DIGITS * values.len());
    let pairs = values.len() / 2;
    let mut valid = true;
    if pairs > 0 {
        // SAFETY: the caller guarantees AVX2; the first `2 pairs` chunks take `38 pairs`
        // bytes of `digits` and `2 pairs` limbs of `values`, within the two slices.
        valid = unsafe { low_digits_raw(values.as_mut_ptr(), digits.as_ptr(), pairs) };
        for (value, chunk) in values[..2 * pairs]
            .iter_mut()
            .zip(digits.chunks_exact(DECIMAL_CHUNK_DIGITS))
        {
            let (head, ok) = scalar::head_digits(chunk);
            *value = value.wrapping_add(head.wrapping_mul(TEN_16));
            valid &= ok;
        }
    }
    if values.len() % 2 == 1 {
        let last = values.len() - 1;
        let (value, ok) = scalar::decimal_chunk(&digits[DECIMAL_CHUNK_DIGITS * last..]);
        values[last] = value;
        valid &= ok;
    }
    if !valid {
        values.fill(0);
    }
    valid
}
