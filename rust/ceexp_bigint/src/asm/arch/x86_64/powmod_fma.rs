//! x86_64 `powmod_batch` with AVX2 and FMA (#306, ADR-0012).
//!
//! The floating-point unit as an exact multiplier of integers: a lane of a `ymm` register
//! holds a power `r < n` as a double, for moduli `n < 2^50`. With `b` the residue of the
//! base modulo `n` and `b n < 2^51`, each bit of the exponent takes one product `a r mod
//! n`, where `a = r f` and `f` is `b` if the exponent has the bit and 1 otherwise, so that
//! `a` is exact and `a r <= max(b, 1) (n - 1)^2 < 2^51 n`. With `n' = fl(1/n)`, the double
//! nearest to `1/n`:
//!
//! - `h = fl(a r)`, and `l = a r - h`, which `vfmsub` gives exactly (the error of a
//!   product is a double);
//! - `q = fl(h n' + 1.5 2^52) - 1.5 2^52` is the integer nearest to `h n'`, which is
//!   within `(a r / n)(2^-52 + 2^-106)` of `a r / n`. As `b < n`, `a r / n <= max(b, 1)
//!   (n - 1)^2 / n < max(b, 1) n - 1 <= 2^51 - 2`, and `(2^51 - 2)(2^-52 + 2^-106) <
//!   1/2`: so `|q - a r / n| < 1`;
//! - `h - q n` and its sum with `l`, `a r - q n`, are integers below `2^53` (`|l| <=
//!   2^47`), so `vfnmadd` and `vaddpd` give them exactly; `a r - q n` is in `(-n, n)`, and
//!   `n` added where it is negative leaves `a r mod n`.
//!
//! These bounds need rounding to nearest: the block sets MXCSR to its value at reset,
//! round to nearest with every exception masked, for its run, and gives the caller's back
//! before it ends. The conversions between integers and doubles happen inside the block
//! too, exactly (below `2^52`, the double `2^52 + x` has the bits of `2^52` or-ed with
//! `x`), so the code around it runs no floating-point operation, and the results do not
//! depend on the floating-point environment of the caller.
//!
//! The powering goes from the top bit of the longest exponent down, on eight registers of
//! four lanes side by side, 32 moduli in all, so that the processor overlaps the
//! dependent chains of the products. The exponents enter shifted so that the bit of each
//! step is the top one, which `vblendvpd` reads as the sign of the lane to choose `f`;
//! they stay in the block in memory, shifted by `vpaddq` at each step.
//!
//! The block uses the 16 `ymm` registers and ends with `vzeroupper` when the crate is
//! built without the target feature `avx` (the macro `vzeroupper!`). The dispatch puts this
//! version in the tables of the levels `avx2` and up, which the CPU has only with AVX2 and
//! FMA, `avx512` included: on the CPUs with IFMA timed for #350, the IFMA version of 4.0
//! took 2.2 to 4.6 times as long, and was removed. A group of 32 lanes with a modulus of
//! `2^50` or more, or a residue of the base `b` with `b n >= 2^51`, and the last lanes,
//! take the scalar version.

use crate::asm::scalar;
use core::arch::asm;

/// The lanes of one call of the block.
const LANES: usize = 32;
/// The moduli that this version takes are below this.
const LIMIT: u64 = 1 << 50;
/// The bits of the double 1.
const ONE: u64 = 0x3ff0_0000_0000_0000;
/// The bits of the double `1.5 2^52`, whose sum with a double in `[0, 2^51)` rounds that
/// double to an integer.
const MAGIC: u64 = 0x4338_0000_0000_0000;
/// The bits of the double `2^52`.
const TWO_52: u64 = 0x4330_0000_0000_0000;
/// MXCSR at reset: round to nearest, every exception masked, no flush to zero.
const MXCSR: u32 = 0x1f80;

/// The lanes of one call of the block, side by side: what [`powers`] reads and writes.
#[repr(C, align(32))]
struct Block {
    /// The moduli, which the block turns into doubles in place.
    n: [u64; LANES],
    /// The doubles `fl(1/n)`, written by the block.
    inv: [u64; LANES],
    /// The residues of the base, which the block turns into doubles in place.
    b: [u64; LANES],
    /// The exponents, shifted so that the top bit of the longest is bit 63; the block
    /// shifts them by one bit at each step.
    e: [u64; LANES],
    /// The powers, written by the block.
    r: [u64; LANES],
    /// The caller's MXCSR, saved by the block, and [`MXCSR`].
    mxcsr: [u32; 2],
    /// [`ONE`], [`MAGIC`] and [`TWO_52`].
    consts: [u64; 3],
}

// The offsets that the block names.
const _: () = {
    assert!(core::mem::offset_of!(Block, inv) == 256);
    assert!(core::mem::offset_of!(Block, b) == 512);
    assert!(core::mem::offset_of!(Block, e) == 768);
    assert!(core::mem::offset_of!(Block, r) == 1024);
    assert!(core::mem::offset_of!(Block, mxcsr) == 1280);
    assert!(core::mem::offset_of!(Block, consts) == 1288);
};

impl Block {
    /// The block of the 32 lanes of `exps` and `moduli`, with the number of bits of the
    /// longest exponent; `None` if a modulus `n` is `2^50` or more, or the residue `b` of
    /// the base times it is `2^51` or more.
    fn new(base: u64, exps: &[u64], moduli: &[u64]) -> Option<(Block, u32)> {
        let mut block = Block {
            n: [0; LANES],
            inv: [0; LANES],
            b: [0; LANES],
            e: [0; LANES],
            r: [0; LANES],
            mxcsr: [0, MXCSR],
            consts: [ONE, MAGIC, TWO_52],
        };
        for (i, &n) in moduli.iter().enumerate() {
            let b = if base < n { base } else { base % n };
            if n >= LIMIT || !b.checked_mul(n).is_some_and(|p| p < 1 << 51) {
                return None;
            }
            block.n[i] = n;
            block.b[i] = b;
        }
        let top = exps
            .iter()
            .map(|e| 64 - e.leading_zeros())
            .max()
            .unwrap_or(0);
        if top > 0 {
            for (slot, &e) in block.e.iter_mut().zip(exps) {
                *slot = e << (64 - top);
            }
        }
        Some((block, top))
    }
}

/// Into a register of 4 lanes: the moduli at `$n` and the residues of the base at `$b` as
/// doubles in place, and the inverses of the moduli to `$inv`. `ymm9` holds 1 and `ymm15`
/// `2^52`; `ymm10` is scratch.
macro_rules! enter {
    ($n:literal, $inv:literal, $b:literal) => {
        concat!(
            "vpor ymm10, ymm15, ymmword ptr [{blk} + ",
            $n,
            "]\n",
            "vsubpd ymm10, ymm10, ymm15\n",
            "vmovapd ymmword ptr [{blk} + ",
            $n,
            "], ymm10\n",
            "vdivpd ymm10, ymm9, ymm10\n",
            "vmovapd ymmword ptr [{blk} + ",
            $inv,
            "], ymm10\n",
            "vpor ymm10, ymm15, ymmword ptr [{blk} + ",
            $b,
            "]\n",
            "vsubpd ymm10, ymm10, ymm15\n",
            "vmovapd ymmword ptr [{blk} + ",
            $b,
            "], ymm10\n",
        )
    };
}

/// One bit of the powers of the 4 lanes of `$r`, for the exponents at `$e`, the moduli at
/// `$n`, their inverses at `$inv` and the residues of the base at `$b`: `r = r^2 f mod n`,
/// `f` the residue where the top bit of the exponent is set and 1 elsewhere. `ymm8` holds
/// `1.5 2^52` and `ymm9` 1; `ymm10` to `ymm14` are scratch.
macro_rules! bit {
    ($r:literal, $e:literal, $n:literal, $inv:literal, $b:literal) => {
        concat!(
            "vmovdqa ymm14, ymmword ptr [{blk} + ",
            $e,
            "]\n",
            "vblendvpd ymm10, ymm9, ymmword ptr [{blk} + ",
            $b,
            "], ymm14\n",
            "vpaddq ymm14, ymm14, ymm14\n",
            "vmovdqa ymmword ptr [{blk} + ",
            $e,
            "], ymm14\n",
            // a = r f, h = fl(a r), l = a r - h.
            "vmulpd ymm10, ymm10, ",
            $r,
            "\n",
            "vmulpd ymm11, ymm10, ",
            $r,
            "\n",
            "vmovapd ymm12, ymm10\n",
            "vfmsub213pd ymm12, ",
            $r,
            ", ymm11\n",
            // q = fl(h n' + 1.5 2^52) - 1.5 2^52.
            "vmovapd ymm13, ymm11\n",
            "vfmadd132pd ymm13, ymm8, ymmword ptr [{blk} + ",
            $inv,
            "]\n",
            "vsubpd ymm13, ymm13, ymm8\n",
            // r = (h - q n) + l, plus n where negative.
            "vfnmadd231pd ymm11, ymm13, ymmword ptr [{blk} + ",
            $n,
            "]\n",
            "vaddpd ",
            $r,
            ", ymm11, ymm12\n",
            "vaddpd ymm14, ",
            $r,
            ", ymmword ptr [{blk} + ",
            $n,
            "]\n",
            "vblendvpd ",
            $r,
            ", ",
            $r,
            ", ymm14, ",
            $r,
            "\n",
        )
    };
}

/// The powers of the 4 lanes of `$r`, as integers, to `$out`. `ymm15` holds `2^52`.
macro_rules! leave {
    ($r:literal, $out:literal) => {
        concat!(
            "vaddpd ",
            $r,
            ", ",
            $r,
            ", ymm15\n",
            "vpxor ",
            $r,
            ", ",
            $r,
            ", ymm15\n",
            "vmovdqa ymmword ptr [{blk} + ",
            $out,
            "], ",
            $r,
            "\n",
        )
    };
}

/// The powers of the 32 lanes of `block` by exponents of `steps` bits at most, into
/// `block.r`.
///
/// # Safety
///
/// The CPU must have AVX2 and FMA, and `steps >= 1`.
unsafe fn powers(block: &mut Block, steps: u32) {
    debug_assert!(steps >= 1);
    let blk = core::ptr::from_mut(block).cast::<u8>();
    // SAFETY: the block reads and writes the 1312 bytes of `block`, aligned to 32 bytes, at
    // the offsets that the assertions above check, and the caller guarantees AVX2 and FMA;
    // the loop runs `steps >= 1` times. It saves MXCSR into `block` before it loads its own
    // and loads the saved one back at the end, so the caller's floating-point environment,
    // flags included, is as it was. It declares every vector register. Without the target
    // feature `avx`, it ends with `vzeroupper`, which also clears the upper halves of the
    // registers: the compiler's code reads none of them then. With `avx`, it leaves them
    // alone.
    unsafe {
        asm!(
            "vstmxcsr dword ptr [{blk} + 1280]",
            "vldmxcsr dword ptr [{blk} + 1284]",
            "vbroadcastsd ymm9, qword ptr [{blk} + 1288]",
            "vbroadcastsd ymm8, qword ptr [{blk} + 1296]",
            "vbroadcastsd ymm15, qword ptr [{blk} + 1304]",
            enter!("0", "256", "512"),
            enter!("32", "288", "544"),
            enter!("64", "320", "576"),
            enter!("96", "352", "608"),
            enter!("128", "384", "640"),
            enter!("160", "416", "672"),
            enter!("192", "448", "704"),
            enter!("224", "480", "736"),
            "vmovapd ymm0, ymm9",
            "vmovapd ymm1, ymm9",
            "vmovapd ymm2, ymm9",
            "vmovapd ymm3, ymm9",
            "vmovapd ymm4, ymm9",
            "vmovapd ymm5, ymm9",
            "vmovapd ymm6, ymm9",
            "vmovapd ymm7, ymm9",
            ".p2align 4",
            "2:",
            bit!("ymm0", "768", "0", "256", "512"),
            bit!("ymm1", "800", "32", "288", "544"),
            bit!("ymm2", "832", "64", "320", "576"),
            bit!("ymm3", "864", "96", "352", "608"),
            bit!("ymm4", "896", "128", "384", "640"),
            bit!("ymm5", "928", "160", "416", "672"),
            bit!("ymm6", "960", "192", "448", "704"),
            bit!("ymm7", "992", "224", "480", "736"),
            "dec {steps:e}",
            "jnz 2b",
            leave!("ymm0", "1024"),
            leave!("ymm1", "1056"),
            leave!("ymm2", "1088"),
            leave!("ymm3", "1120"),
            leave!("ymm4", "1152"),
            leave!("ymm5", "1184"),
            leave!("ymm6", "1216"),
            leave!("ymm7", "1248"),
            "vldmxcsr dword ptr [{blk} + 1280]",
            vzeroupper!(),
            blk = in(reg) blk,
            steps = inout(reg) steps => _,
            out("ymm0") _, out("ymm1") _, out("ymm2") _, out("ymm3") _,
            out("ymm4") _, out("ymm5") _, out("ymm6") _, out("ymm7") _,
            out("ymm8") _, out("ymm9") _, out("ymm10") _, out("ymm11") _,
            out("ymm12") _, out("ymm13") _, out("ymm14") _, out("ymm15") _,
            options(nostack),
        );
    }
}

/// [`scalar::powmod_batch`] with AVX2 and FMA, in groups of 32 lanes whose moduli are below
/// `2^50` (see the module).
///
/// # Safety
///
/// The CPU must have AVX2 and FMA; the slices have the lengths that
/// [`scalar::check_powmod`] checks.
pub(crate) unsafe fn powmod_batch_fma(out: &mut [u64], base: u64, exps: &[u64], moduli: &[u64]) {
    let full = out.len() / LANES * LANES;
    let (head, tail) = out.split_at_mut(full);
    for ((o, e), m) in head
        .chunks_exact_mut(LANES)
        .zip(exps.chunks_exact(LANES))
        .zip(moduli.chunks_exact(LANES))
    {
        match Block::new(base, e, m) {
            Some((_, 0)) => o.fill(1),
            Some((mut block, steps)) => {
                // SAFETY: `steps >= 1`, and the caller guarantees AVX2 and FMA.
                unsafe { powers(&mut block, steps) };
                o.copy_from_slice(&block.r);
            }
            None => scalar::powmod_batch(o, base, e, m),
        }
    }
    scalar::powmod_batch(tail, base, &exps[full..], &moduli[full..]);
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The product of the block, `(r^2 f) mod n`, in the same IEEE operations of `f64`.
    fn model(r: u64, f: u64, n: u64) -> u64 {
        let (r, f, n) = (r as f64, f as f64, n as f64);
        let inv = 1.0 / n;
        let magic = f64::from_bits(MAGIC);
        let a = r * f;
        let h = a * r;
        let l = a.mul_add(r, -h);
        let q = h.mul_add(inv, magic) - magic;
        let s = (-q).mul_add(n, h) + l;
        let s = if s.is_sign_negative() { s + n } else { s };
        assert!(s >= 0.0 && s < n && s.fract() == 0.0, "{s}");
        s as u64
    }

    fn exact(r: u64, f: u64, n: u64) -> u64 {
        let n = u128::from(n);
        (u128::from(r) * u128::from(r) % n * u128::from(f) % n) as u64
    }

    /// The bounds of the module at their edges: `b n` just below `2^51`, `n` just below
    /// `2^50`, and powers at `n - 1`, where `a r / n` is largest.
    #[test]
    fn the_product_is_exact_at_the_edges() {
        let mut seed = 0x4306_u64;
        let mut next = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let count = if cfg!(miri) { 4 } else { 2000 };
        for b in [1u64, 2, 3, 5, 7, 10, 16, 255, 1 << 20, 1 << 25] {
            let top = (((1u64 << 51) - 1) / b).min(LIMIT - 1);
            for k in 0..count {
                let n = (top - 2 * k) | 1;
                let n = if n > top { n - 2 } else { n };
                if n < 3 || b >= n {
                    continue;
                }
                for r in [n - 1, n - 2, (n - 1) / 2, next() % n, 1, 0] {
                    for f in [1, b] {
                        assert_eq!(model(r, f, n), exact(r, f, n), "r {r} f {f} n {n}");
                    }
                }
            }
        }
    }

    /// The version under every rounding mode, with and without flush to zero, and with the
    /// precision exception unmasked: the results are the scalar mirror's, and the caller's
    /// MXCSR is back after the call.
    #[cfg(not(miri))]
    #[test]
    fn the_block_keeps_the_callers_mxcsr() {
        if !(std::arch::is_x86_feature_detected!("avx2")
            && std::arch::is_x86_feature_detected!("fma"))
        {
            return;
        }
        let mut seed = 0x4307_u64;
        let mut next = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        // Round to nearest, down, up, toward zero; with flush to zero and denormals as
        // zero; with the precision exception unmasked.
        for mode in [
            0x1f80u32, 0x3f80, 0x5f80, 0x7f80, 0x9fc0, 0xffc0, 0x0f80, 0x6f80,
        ] {
            for round in 0..40 {
                let len = 32 + (next() % 70) as usize;
                let base = [2, 3, 10, 7][round % 4];
                let bits = 2 + next() % 49;
                let moduli: Vec<u64> = (0..len)
                    .map(|_| ((next() >> (64 - bits)) | 1).max(3))
                    .collect();
                let exps: Vec<u64> = (0..len).map(|_| next()).collect();
                let mut want = vec![0; len];
                scalar::powmod_batch(&mut want, base, &exps, &moduli);
                let mut got = vec![0; len];
                let mut after = 0u32;
                // SAFETY: MXCSR takes any of these values; the code between the two loads
                // runs no floating-point operation outside the block, which sets its own.
                // The CPU has AVX2 and FMA.
                unsafe {
                    asm!("ldmxcsr [{0}]", in(reg) &mode, options(nostack, readonly));
                    powmod_batch_fma(&mut got, base, &exps, &moduli);
                    asm!("stmxcsr [{0}]", in(reg) &mut after, options(nostack));
                    asm!("ldmxcsr [{0}]", in(reg) &MXCSR, options(nostack, readonly));
                }
                assert_eq!(got, want, "MXCSR {mode:#x}, base {base}, {bits} bits");
                assert_eq!(after, mode, "MXCSR after the call");
            }
        }
    }
}
