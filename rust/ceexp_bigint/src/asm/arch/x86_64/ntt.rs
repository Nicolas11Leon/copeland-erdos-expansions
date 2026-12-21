//! x86_64 versions of the butterflies of number-theoretic transforms (#299, ADR-0012).
//!
//! A butterfly of [`scalar::ntt_forward_level`] or [`scalar::ntt_backward_level`] takes
//! Shoup's product: the high limb of `y ws`, and the two products `y w` and `q p` modulo
//! `2^64`. The mirror's loop takes a `mul` and two `imul` per butterfly. AVX2 has no
//! product of 64-bit lanes: `vpmuludq` multiplies the low 32-bit halves of four lanes into
//! four 64-bit products, and runs on two ports where `imul` runs on one. A product of
//! 64-bit lanes takes three `vpmuludq` modulo `2^64`, and four for its high limb. The
//! primes of the transforms make the third product cheaper: for `p = c 2^k + 1` with
//! `k >= 32`, `q p = q + (q c) 2^k` modulo `2^64`, where only the low half of `q` counts.
//! Four butterflies thus take eight `vpmuludq`. AVX2 compares only signed lanes, and
//! `x >= 2p` between unsigned limbs is `x ^ 2^63 >= 2p ^ 2^63` between signed ones.
//!
//! The versions take the levels whose half blocks are whole vectors of four points, modulo
//! such primes; the other levels and moduli go to the mirror. They write all sixteen
//! vector registers and declare them clobbered, and end with `vzeroupper` when the crate
//! is built without the target feature `avx` (the macro `vzeroupper!`).
//!
//! [`scalar::ntt_forward_level`]: crate::asm::scalar::ntt_forward_level
//! [`scalar::ntt_backward_level`]: crate::asm::scalar::ntt_backward_level

use crate::asm::scalar;
use core::arch::asm;

/// Shoup's product of the four lanes `v` of `ymm1` by the root `w` of the block, in
/// `ymm10` (high halves in `ymm9`), with its factor `ws` in `ymm8` (high halves in `ymm7`),
/// modulo `p = c 2^k + 1`, with `c` and `k` in `ymm12` and `ymm11`; leaves it in `ymm3`
/// and changes `ymm2` and `ymm4` to `ymm6`.
macro_rules! shoup_product {
    () => {
        concat!(
            // q = floor(v ws / 2^64), from the products of the halves v1 v0 and s1 s0:
            // m = v1 s0 + floor(v0 s0 / 2^32), and then
            // q = v1 s1 + floor(m / 2^32) + floor((m mod 2^32 + v0 s1) / 2^32), with every
            // sum below 2^64.
            "vpsrlq ymm2, ymm1, 32\n",
            "vpmuludq ymm3, ymm1, ymm8\n",
            "vpmuludq ymm4, ymm2, ymm8\n",
            "vpmuludq ymm5, ymm1, ymm7\n",
            "vpmuludq ymm6, ymm2, ymm7\n",
            "vpsrlq ymm3, ymm3, 32\n",
            "vpaddq ymm4, ymm4, ymm3\n",
            "vpsrlq ymm3, ymm4, 32\n",
            // m mod 2^32, with the high halves of floor(m / 2^32), which are zero.
            "vpblendd ymm4, ymm4, ymm3, 0xaa\n",
            "vpaddq ymm4, ymm4, ymm5\n",
            "vpsrlq ymm4, ymm4, 32\n",
            "vpaddq ymm6, ymm6, ymm3\n",
            "vpaddq ymm6, ymm6, ymm4\n",
            // v w - q p modulo 2^64, with v w = v0 w0 + (v1 w0 + v0 w1) 2^32 and
            // q p = q + (q0 c) 2^k.
            "vpmuludq ymm3, ymm1, ymm10\n",
            "vpmuludq ymm4, ymm2, ymm10\n",
            "vpmuludq ymm5, ymm1, ymm9\n",
            "vpaddq ymm4, ymm4, ymm5\n",
            "vpsllq ymm4, ymm4, 32\n",
            "vpaddq ymm3, ymm3, ymm4\n",
            "vpmuludq ymm4, ymm6, ymm12\n",
            "vpsllvq ymm4, ymm4, ymm11\n",
            "vpaddq ymm4, ymm4, ymm6\n",
            "vpsubq ymm3, ymm3, ymm4\n",
        )
    };
}

/// Loads the constants of the butterflies into every lane: `2p` in `ymm15`, `2^63` in
/// `ymm13`, `2p ^ 2^63` in `ymm14`, `c` in `ymm12` and `k` in `ymm11`.
macro_rules! load_constants {
    () => {
        concat!(
            "vmovq xmm15, {two_p}\n",
            "vpbroadcastq ymm15, xmm15\n",
            "vmovq xmm13, {bias}\n",
            "vpbroadcastq ymm13, xmm13\n",
            "vpxor ymm14, ymm15, ymm13\n",
            "vmovq xmm12, {c}\n",
            "vpbroadcastq ymm12, xmm12\n",
            "vmovq xmm11, {k}\n",
            "vpbroadcastq ymm11, xmm11\n",
        )
    };
}

/// Loads the root `w` of the block and its factor `ws` into every lane, with their high
/// halves (see [`shoup_product`]), and sets `hi` to the upper half of the block and `m` to
/// its number of vectors.
macro_rules! start_block {
    () => {
        concat!(
            "vpbroadcastq ymm10, qword ptr [{roots}]\n",
            "vpbroadcastq ymm8, qword ptr [{roots} + 8]\n",
            "vpsrlq ymm9, ymm10, 32\n",
            "vpsrlq ymm7, ymm8, 32\n",
            "lea {hi}, [{a} + 8*{half}]\n",
            "mov {m}, {half}\n",
            "shr {m}, 2\n",
        )
    };
}

/// The forward butterflies of `blocks` blocks of `2 half` points from `a`, with the roots
/// and their factors from `roots`, modulo `p = c 2^k + 1`.
///
/// # Safety
///
/// The CPU has AVX2; `blocks >= 1` and `half` is a positive multiple of 4; `a` is valid
/// for reads and writes of `2 half blocks` limbs and `roots` for reads of `2 blocks`
/// limbs, and the two do not overlap; `two_p = 2p mod 2^64` and `32 <= k <= 63`.
#[inline]
unsafe fn forward_raw(
    a: *mut u64,
    roots: *const u64,
    blocks: usize,
    half: usize,
    two_p: u64,
    c: u64,
    k: u64,
) {
    // SAFETY: block `j` reads its root and factor at `roots + 16 j` bytes, and reads and
    // writes its `half` lower points from `a + 16 half j` bytes and the `half` above them,
    // four at a time: all within the caller's ranges. The caller guarantees AVX2. The
    // block declares all sixteen vector registers clobbered, and ends with `vzeroupper`
    // when built without the target feature `avx`.
    unsafe {
        asm!(
            load_constants!(),
            ".p2align 4",
            "2:",
            start_block!(),
            ".p2align 4",
            "3:",
            "vmovdqu ymm0, ymmword ptr [{a}]",
            "vmovdqu ymm1, ymmword ptr [{hi}]",
            // u = x - 2p where x >= 2p, and x elsewhere.
            "vpxor ymm2, ymm0, ymm13",
            "vpcmpgtq ymm2, ymm14, ymm2",
            "vpandn ymm2, ymm2, ymm15",
            "vpsubq ymm0, ymm0, ymm2",
            // t, Shoup's product of y by w, then (u + t, u + 2p - t).
            shoup_product!(),
            "vpaddq ymm1, ymm0, ymm3",
            "vpaddq ymm0, ymm0, ymm15",
            "vpsubq ymm0, ymm0, ymm3",
            "vmovdqu ymmword ptr [{a}], ymm1",
            "vmovdqu ymmword ptr [{hi}], ymm0",
            "add {a}, 32",
            "add {hi}, 32",
            "dec {m}",
            "jnz 3b",
            // The next block starts where the upper half of this one ends.
            "mov {a}, {hi}",
            "add {roots}, 16",
            "dec {blocks}",
            "jnz 2b",
            vzeroupper!(),
            a = inout(reg) a => _,
            roots = inout(reg) roots => _,
            blocks = inout(reg) blocks => _,
            half = in(reg) half,
            hi = out(reg) _,
            m = out(reg) _,
            two_p = in(reg) two_p,
            bias = in(reg) 1u64 << 63,
            c = in(reg) c,
            k = in(reg) k,
            out("ymm0") _,
            out("ymm1") _,
            out("ymm2") _,
            out("ymm3") _,
            out("ymm4") _,
            out("ymm5") _,
            out("ymm6") _,
            out("ymm7") _,
            out("ymm8") _,
            out("ymm9") _,
            out("ymm10") _,
            out("ymm11") _,
            out("ymm12") _,
            out("ymm13") _,
            out("ymm14") _,
            out("ymm15") _,
            options(nostack),
        );
    }
}

/// The backward butterflies of `blocks` blocks of `2 half` points from `a`, with the
/// roots and their factors from `roots`, modulo `p = c 2^k + 1`.
///
/// # Safety
///
/// As [`forward_raw`].
#[inline]
unsafe fn backward_raw(
    a: *mut u64,
    roots: *const u64,
    blocks: usize,
    half: usize,
    two_p: u64,
    c: u64,
    k: u64,
) {
    // SAFETY: as in `forward_raw`, which reads and writes the same ranges.
    unsafe {
        asm!(
            load_constants!(),
            ".p2align 4",
            "2:",
            start_block!(),
            ".p2align 4",
            "3:",
            "vmovdqu ymm0, ymmword ptr [{a}]",
            "vmovdqu ymm1, ymmword ptr [{hi}]",
            // s = x + y, less 2p where it is at least 2p, and v = x + 2p - y.
            "vpaddq ymm2, ymm0, ymm1",
            "vpaddq ymm0, ymm0, ymm15",
            "vpsubq ymm1, ymm0, ymm1",
            "vpxor ymm3, ymm2, ymm13",
            "vpcmpgtq ymm3, ymm14, ymm3",
            "vpandn ymm3, ymm3, ymm15",
            "vpsubq ymm2, ymm2, ymm3",
            "vmovdqu ymmword ptr [{a}], ymm2",
            // Shoup's product of v by w.
            shoup_product!(),
            "vmovdqu ymmword ptr [{hi}], ymm3",
            "add {a}, 32",
            "add {hi}, 32",
            "dec {m}",
            "jnz 3b",
            "mov {a}, {hi}",
            "add {roots}, 16",
            "dec {blocks}",
            "jnz 2b",
            vzeroupper!(),
            a = inout(reg) a => _,
            roots = inout(reg) roots => _,
            blocks = inout(reg) blocks => _,
            half = in(reg) half,
            hi = out(reg) _,
            m = out(reg) _,
            two_p = in(reg) two_p,
            bias = in(reg) 1u64 << 63,
            c = in(reg) c,
            k = in(reg) k,
            out("ymm0") _,
            out("ymm1") _,
            out("ymm2") _,
            out("ymm3") _,
            out("ymm4") _,
            out("ymm5") _,
            out("ymm6") _,
            out("ymm7") _,
            out("ymm8") _,
            out("ymm9") _,
            out("ymm10") _,
            out("ymm11") _,
            out("ymm12") _,
            out("ymm13") _,
            out("ymm14") _,
            out("ymm15") _,
            options(nostack),
        );
    }
}

/// `(c, k)` for a modulus `p = c 2^k + 1` with `32 <= k <= 63`, those of the vector
/// versions.
fn vector_form(p: u64) -> Option<(u64, u64)> {
    let k = p.wrapping_sub(1).trailing_zeros();
    (32..64).contains(&k).then(|| ((p - 1) >> k, u64::from(k)))
}

// ---------------------------------------------------------------------------------------
// The versions, with the signatures of the dispatch tables, which check the lengths of
// the slices before they call them (`dispatch::Kernels`).
// ---------------------------------------------------------------------------------------

/// [`scalar::ntt_forward_level`] with AVX2, when the halves of the blocks are whole
/// vectors of four points and `p - 1` a multiple of `2^32`; the mirror otherwise.
///
/// # Safety
///
/// The CPU has AVX2; `half >= 1`, the points of `a` make whole blocks of `2 half`, and
/// `roots` holds two limbs for each block.
pub(crate) unsafe fn ntt_forward_level_avx2(a: &mut [u64], roots: &[u64], half: usize, p: u64) {
    debug_assert!(
        half >= 1
            && a.len() % half == 0
            && (a.len() / half) % 2 == 0
            && roots.len() == a.len() / half
    );
    match vector_form(p) {
        Some((c, k)) if half % 4 == 0 && !a.is_empty() => {
            let blocks = a.len() / (2 * half);
            // SAFETY: the caller guarantees AVX2 and the lengths: `a` holds `blocks >= 1`
            // blocks of `2 half` points, with `half` a positive multiple of 4, and `roots`
            // two limbs for each; the two slices do not overlap.
            unsafe {
                forward_raw(
                    a.as_mut_ptr(),
                    roots.as_ptr(),
                    blocks,
                    half,
                    p.wrapping_mul(2),
                    c,
                    k,
                );
            }
        }
        _ => scalar::ntt_forward_level(a, roots, half, p),
    }
}

/// [`scalar::ntt_backward_level`] with AVX2, as [`ntt_forward_level_avx2`].
///
/// # Safety
///
/// As [`ntt_forward_level_avx2`].
pub(crate) unsafe fn ntt_backward_level_avx2(a: &mut [u64], roots: &[u64], half: usize, p: u64) {
    debug_assert!(
        half >= 1
            && a.len() % half == 0
            && (a.len() / half) % 2 == 0
            && roots.len() == a.len() / half
    );
    match vector_form(p) {
        Some((c, k)) if half % 4 == 0 && !a.is_empty() => {
            let blocks = a.len() / (2 * half);
            // SAFETY: as in `ntt_forward_level_avx2`.
            unsafe {
                backward_raw(
                    a.as_mut_ptr(),
                    roots.as_ptr(),
                    blocks,
                    half,
                    p.wrapping_mul(2),
                    c,
                    k,
                );
            }
        }
        _ => scalar::ntt_backward_level(a, roots, half, p),
    }
}
