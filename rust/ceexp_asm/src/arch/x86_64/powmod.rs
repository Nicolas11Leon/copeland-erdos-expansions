//! x86_64 `powmod_batch` with AVX-512 IFMA (#306, ADR-0012).
//!
//! Montgomery's powering with `R = 2^52`, for moduli below `2^52`: a lane of a `ymm`
//! register holds a power, and `vpmadd52luq` and `vpmadd52huq` add the low and the high
//! 52 bits of the products of two lanes to a third. The Montgomery product `a b / 2^52
//! mod n`, for `a, b < n < 2^52`, takes `lo` and `hi`, the low and high halves of `a b`,
//! and `q = lo (-n^(-1)) mod 2^52`:
//!
//! - `lo + (q n mod 2^52)` is 0 or `2^52`, since `a b + q n` is a multiple of `2^52`;
//! - the product is `hi + (q n div 2^52)` plus that carry, below `2 n`; `vpminuq` keeps
//!   it, or itself minus `n` when that does not wrap.
//!
//! The powering goes from the top bit of the longest exponent down, on two registers of
//! four lanes side by side, eight moduli in all. Each bit squares every power, and
//! multiplies by the base those whose exponent has the bit, chosen by `vpternlogq` on a
//! mask; for the base 2, a doubling takes the place of the product. The exponents enter
//! shifted so that the bit of each step is the top one, which `vpsraq` spreads over its
//! lane.
//!
//! The block uses `ymm0` to `ymm13` with the EVEX encodings of AVX-512 VL and IFMA
//! (`{evex}`), and ends with `vzeroupper` when the crate is built without the target
//! feature `avx` (the macro `vzeroupper!`). The dispatch puts this version in the table of
//! level `avx512` only, which the CPU has only with AVX-512 F, VL and IFMA. A group of
//! eight lanes with a modulus of `2^52` or more, and the last lanes, take the scalar
//! version.
//!
//! It has not been timed on a CPU with IFMA: the only machine at hand has none, and Intel
//! SDE, which runs the tests, emulates the instructions without their timing.

use crate::scalar::{self, neg_inv_u64};
use core::arch::asm;

/// The lanes of one call of the block.
const LANES: usize = 8;
/// The moduli that this version takes are below this, `R`.
const R: u64 = 1 << 52;

/// The Montgomery product of the lanes of `$a` and `$b` into `$r`, for the moduli in `$n`
/// and `-n^(-1) mod 2^52` in `$inv`, with `ymm10` to `ymm12` as scratch. `$r` may be `$a`
/// or `$b`; none of the operands may be a scratch register.
macro_rules! mont52 {
    ($r:literal, $a:literal, $b:literal, $n:literal, $inv:literal) => {
        concat!(
            "vpxor ymm10, ymm10, ymm10\n",
            "vpxor ymm11, ymm11, ymm11\n",
            "{{evex}} vpmadd52luq ymm10, ",
            $a,
            ", ",
            $b,
            "\n",
            "{{evex}} vpmadd52huq ymm11, ",
            $a,
            ", ",
            $b,
            "\n",
            "vpxor ymm12, ymm12, ymm12\n",
            "{{evex}} vpmadd52luq ymm12, ymm10, ",
            $inv,
            "\n",
            "{{evex}} vpmadd52luq ymm10, ymm12, ",
            $n,
            "\n",
            "{{evex}} vpmadd52huq ymm11, ymm12, ",
            $n,
            "\n",
            "vpsrlq ymm10, ymm10, 52\n",
            "vpaddq ",
            $r,
            ", ymm11, ymm10\n",
            "vpsubq ymm12, ",
            $r,
            ", ",
            $n,
            "\n",
            "vpminuq ",
            $r,
            ", ",
            $r,
            ", ymm12\n",
        )
    };
}

/// One step of the powering of the four lanes of the power `$r`: the square, then the
/// product by the base `$b` (or, when `$b` is `"two"`, the double), kept where the top bit
/// of the exponents `$e` is set; then `$e` moves its next bit to the top. Uses `ymm10` to
/// `ymm13`.
macro_rules! step {
    ($r:literal, $b:literal, $n:literal, $inv:literal, $e:literal) => {
        concat!(
            mont52!($r, $r, $r, $n, $inv),
            mont52!("ymm13", $r, $b, $n, $inv),
            "vpsraq ymm12, ",
            $e,
            ", 63\n",
            "vpternlogq ",
            $r,
            ", ymm13, ymm12, 0xd8\n",
            "vpaddq ",
            $e,
            ", ",
            $e,
            ", ",
            $e,
            "\n",
        )
    };
    ($r:literal, two, $n:literal, $inv:literal, $e:literal) => {
        concat!(
            mont52!($r, $r, $r, $n, $inv),
            "vpaddq ymm13, ",
            $r,
            ", ",
            $r,
            "\n",
            "vpsubq ymm12, ymm13, ",
            $n,
            "\n",
            "vpminuq ymm13, ymm13, ymm12\n",
            "vpsraq ymm12, ",
            $e,
            ", 63\n",
            "vpternlogq ",
            $r,
            ", ymm13, ymm12, 0xd8\n",
            "vpaddq ",
            $e,
            ", ",
            $e,
            ", ",
            $e,
            "\n",
        )
    };
}

/// The operands of one call of the block, eight lanes each: the moduli, `-n^(-1) mod
/// 2^52`, the Montgomery forms of 1 and of the base, and the exponents shifted so that
/// the top bit of the longest is bit 63.
#[repr(C, align(32))]
struct Block {
    n: [u64; LANES],
    inv: [u64; LANES],
    one: [u64; LANES],
    base: [u64; LANES],
    exp: [u64; LANES],
}

// The offsets at which the asm blocks below read the fields.
const _: () = {
    assert!(core::mem::offset_of!(Block, n) == 0);
    assert!(core::mem::offset_of!(Block, inv) == 64);
    assert!(core::mem::offset_of!(Block, one) == 128);
    assert!(core::mem::offset_of!(Block, base) == 192);
    assert!(core::mem::offset_of!(Block, exp) == 256);
};

impl Block {
    /// The block of the moduli `moduli`, each odd, at least 3 and below `R`, for the base
    /// `base` and the exponents `exps`, and its number of steps, the bits of the longest
    /// exponent.
    fn new(base: u64, exps: &[u64], moduli: &[u64]) -> (Block, u32) {
        let mut block = Block {
            n: [0; LANES],
            inv: [0; LANES],
            one: [0; LANES],
            base: [0; LANES],
            exp: [0; LANES],
        };
        let bits = exps
            .iter()
            .map(|e| 64 - e.leading_zeros())
            .max()
            .unwrap_or(0);
        for (j, (&n, &e)) in moduli.iter().zip(exps).enumerate() {
            let one = R % n;
            block.n[j] = n;
            block.inv[j] = neg_inv_u64(n) & (R - 1);
            block.one[j] = one;
            block.base[j] = if base == 2 {
                let two = one + one;
                if two >= n { two - n } else { two }
            } else {
                ((u128::from(base % n) << 52) % u128::from(n)) as u64
            };
            block.exp[j] = if bits == 0 { 0 } else { e << (64 - bits) };
        }
        (block, bits)
    }
}

/// The eight powers of `block` into `out`, by `steps >= 1` steps, for the base 2 when
/// `two`.
///
/// # Safety
///
/// `out` has eight lanes, `steps >= 1`, and the CPU has AVX-512 VL and IFMA.
#[inline]
unsafe fn powers(out: &mut [u64], block: &Block, steps: u32, two: bool) {
    debug_assert!(out.len() == LANES && steps >= 1);
    let (b, o) = (core::ptr::from_ref(block).cast::<u64>(), out.as_mut_ptr());
    // The lanes 0 to 3 are in the low halves of the arrays of `Block`, at offsets 0, 64,
    // 128, 192 and 256 for the moduli, the inverses, the forms of 1 and of the base, and
    // the exponents; the lanes 4 to 7 are 32 bytes further. Registers: the powers in ymm0
    // and ymm1, the forms of the base in ymm2 and ymm3, the moduli in ymm4 and ymm5, the
    // inverses in ymm6 and ymm7, the exponents in ymm8 and ymm9.
    macro_rules! load {
        () => {
            concat!(
                "vmovdqa ymm0, ymmword ptr [{b} + 128]\n",
                "vmovdqa ymm1, ymmword ptr [{b} + 160]\n",
                "vmovdqa ymm2, ymmword ptr [{b} + 192]\n",
                "vmovdqa ymm3, ymmword ptr [{b} + 224]\n",
                "vmovdqa ymm4, ymmword ptr [{b}]\n",
                "vmovdqa ymm5, ymmword ptr [{b} + 32]\n",
                "vmovdqa ymm6, ymmword ptr [{b} + 64]\n",
                "vmovdqa ymm7, ymmword ptr [{b} + 96]\n",
                "vmovdqa ymm8, ymmword ptr [{b} + 256]\n",
                "vmovdqa ymm9, ymmword ptr [{b} + 288]\n",
            )
        };
    }
    // Out of the form, a product by 1, and the powers to `out`.
    macro_rules! store {
        () => {
            concat!(
                "vpcmpeqq ymm13, ymm13, ymm13\n",
                "vpsrlq ymm13, ymm13, 63\n",
                mont52!("ymm0", "ymm0", "ymm13", "ymm4", "ymm6"),
                mont52!("ymm1", "ymm1", "ymm13", "ymm5", "ymm7"),
                "vmovdqu ymmword ptr [{o}], ymm0\n",
                "vmovdqu ymmword ptr [{o} + 32], ymm1\n",
            )
        };
    }
    // SAFETY: each block reads the 320 bytes of `block`, aligned to 32 bytes, and writes
    // the 64 bytes of `out`, which the caller guarantees, as it does VL and IFMA; the loop
    // runs `steps >= 1` times. Each declares every vector register it uses. Without the
    // target feature `avx`, it ends with `vzeroupper`, which also clears the upper halves
    // of the registers that it does not declare: the compiler's code reads none of them
    // then, and their lower halves stay. With `avx`, it leaves them alone.
    unsafe {
        if two {
            asm!(
                load!(),
                ".p2align 4",
                "2:",
                step!("ymm0", two, "ymm4", "ymm6", "ymm8"),
                step!("ymm1", two, "ymm5", "ymm7", "ymm9"),
                "dec {steps:e}",
                "jnz 2b",
                store!(),
                vzeroupper!(),
                b = in(reg) b,
                o = in(reg) o,
                steps = inout(reg) steps => _,
                out("ymm0") _, out("ymm1") _, out("ymm2") _, out("ymm3") _,
                out("ymm4") _, out("ymm5") _, out("ymm6") _, out("ymm7") _,
                out("ymm8") _, out("ymm9") _, out("ymm10") _, out("ymm11") _,
                out("ymm12") _, out("ymm13") _,
                options(nostack),
            );
        } else {
            asm!(
                load!(),
                ".p2align 4",
                "2:",
                step!("ymm0", "ymm2", "ymm4", "ymm6", "ymm8"),
                step!("ymm1", "ymm3", "ymm5", "ymm7", "ymm9"),
                "dec {steps:e}",
                "jnz 2b",
                store!(),
                vzeroupper!(),
                b = in(reg) b,
                o = in(reg) o,
                steps = inout(reg) steps => _,
                out("ymm0") _, out("ymm1") _, out("ymm2") _, out("ymm3") _,
                out("ymm4") _, out("ymm5") _, out("ymm6") _, out("ymm7") _,
                out("ymm8") _, out("ymm9") _, out("ymm10") _, out("ymm11") _,
                out("ymm12") _, out("ymm13") _,
                options(nostack),
            );
        }
    }
}

/// [`scalar::powmod_batch`] with AVX-512 IFMA, eight lanes at a time, when the eight moduli
/// are below `2^52`; the scalar version otherwise, and for the last lanes.
///
/// # Safety
///
/// The slices have one length, every modulus is odd and at least 3, and the CPU has AVX-512
/// VL and IFMA.
pub(crate) unsafe fn powmod_batch_ifma(out: &mut [u64], base: u64, exps: &[u64], moduli: &[u64]) {
    let full = out.len() / LANES * LANES;
    let (head, tail) = out.split_at_mut(full);
    for ((o, e), m) in head
        .chunks_exact_mut(LANES)
        .zip(exps.chunks_exact(LANES))
        .zip(moduli.chunks_exact(LANES))
    {
        if m.iter().all(|&n| n < R) {
            let (block, steps) = Block::new(base, e, m);
            if steps == 0 {
                o.fill(1);
            } else {
                // SAFETY: `o` has eight lanes, `steps >= 1`, and the caller guarantees VL
                // and IFMA.
                unsafe { powers(o, &block, steps, base == 2) }
            }
        } else {
            scalar::powmod_batch(o, base, e, m);
        }
    }
    scalar::powmod_batch(tail, base, &exps[full..], &moduli[full..]);
}
