//! aarch64 `powmod_batch` with NEON (#350, ADR-0012).
//!
//! The floating-point unit as an exact multiplier of integers, as in the x86_64 version
//! with AVX2 and FMA: a lane of a `v` register holds a power `r` as a double, for moduli
//! `n < 2^50`. With `b` the residue of the base modulo `n` and `b n < 2^50`, each bit of
//! the exponent takes `r` to `a r - q n`, where `a = r f` and `f` is `b` if the exponent
//! has the bit and 1 otherwise. The powers stay in `(-n, n)`, and only `|r|` enters the
//! bounds below; so `a` is exact, `|a| <= max(b, 1) (n - 1) < 2^50`, and `P = a r = r^2 f`
//! has `0 <= P <= max(b, 1) (n - 1)^2 < 2^50 n`. With `n' = fl(1/n)`, the double nearest
//! to `1/n`:
//!
//! - `h = fl(P)`, and `h - P`, which `fmls` gives exactly (the error of a product is a
//!   double): `|h - P| <= 2^-53 P < 2^47`;
//! - `q`, the integer nearest to `fl(h n')` (`frintn`, which rounds to nearest whatever the
//!   mode), is within `1/2 + (P / n)((1 + 2^-53)^3 - 1)` of `P / n`, three roundings
//!   apart. As `P / n < max(b, 1) n <= 2^50`, that is below `1/2 + 3/8 + 2^-50 < 1`;
//! - `h - q n` is an integer, `h` and `q n` being integers, of absolute value below
//!   `n + 2^47 < 2^53`, so `fmls` gives it exactly, and its difference with `h - P` is
//!   `P - q n`, an integer in `(-n, n)` that `fsub` gives exactly.
//!
//! The end adds `n` to the powers that are negative, leaving them in `[0, n)`: the
//! residue that the scalar version gives. These bounds need rounding to nearest: the block
//! sets FPCR to 0 for its run (round to nearest, no flush to zero, no trap, the standard
//! handling of `fmls`) when it is not 0 already, and gives the caller's FPCR back before it
//! ends, and its FPSR too when the run changed its cumulative flags. Writes of FPCR can
//! drain the pipeline, so the block makes none under the FPCR that Linux starts with. The
//! conversions between integers and doubles (`ucvtf`, `fcvtzu`) happen inside the block,
//! exactly, below `2^53`, so the code around it runs no floating-point operation, and the
//! results do not depend on the floating-point environment of the caller.
//!
//! The powering goes from the top bit of the longest exponent down, on sixteen registers
//! of two lanes side by side, 32 moduli in all, so that the processor overlaps the
//! dependent chains of the products. The exponents enter shifted so that the bit of each
//! step is the top one, which `cmlt` reads as the sign of the lane and `bsl` turns into
//! `f`; they stay in the block in memory, shifted by `add` at each step. Every aarch64 CPU
//! has NEON, so the version is in the table of level `baseline`. A group of 32 lanes with
//! a modulus of `2^50` or more, or a residue of the base `b` with `b n >= 2^50`, and the
//! last lanes, take the scalar version.
use crate::asm::scalar;
use core::arch::asm;

/// The lanes of one call of the block.
const LANES: usize = 32;
/// The moduli that this version takes are below this, and so are their products by the
/// residue of the base.
const LIMIT: u64 = 1 << 50;

/// The lanes of one call of the block, side by side: what [`powers`] reads and writes.
#[repr(C, align(16))]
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
}

// The offsets that the block names.
const _: () = {
    assert!(core::mem::offset_of!(Block, inv) == 256);
    assert!(core::mem::offset_of!(Block, b) == 512);
    assert!(core::mem::offset_of!(Block, e) == 768);
    assert!(core::mem::offset_of!(Block, r) == 1024);
    assert!(core::mem::size_of::<Block>() == 1280);
};

impl Block {
    /// The block of the 32 lanes of `exps` and `moduli`, with the number of bits of the
    /// longest exponent; `None` if a modulus `n` is `2^50` or more, or the residue `b` of
    /// the base times it is `2^50` or more. The moduli are checked before the block is
    /// written, so that a group sent to the scalar version costs no more than the check.
    fn new(base: u64, exps: &[u64], moduli: &[u64]) -> Option<(Block, u32)> {
        let residue = |n: u64| if base < n { base } else { base % n };
        if !moduli
            .iter()
            .all(|&n| n < LIMIT && residue(n).checked_mul(n).is_some_and(|p| p < LIMIT))
        {
            return None;
        }
        let mut block = Block {
            n: [0; LANES],
            inv: [0; LANES],
            b: [0; LANES],
            e: [0; LANES],
            r: [0; LANES],
        };
        for (i, &n) in moduli.iter().enumerate() {
            block.n[i] = n;
            block.b[i] = residue(n);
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

/// Into a register of 2 lanes: the moduli at `$n` and the residues of the base at `$b` as
/// doubles in place, and the inverses of the moduli to `$inv`. `v16` holds 1; `v17` to
/// `v19` are scratch.
macro_rules! enter {
    ($n:literal, $inv:literal, $b:literal) => {
        concat!(
            "ldr q17, [{blk}, #",
            $n,
            "]\n",
            "ucvtf v17.2d, v17.2d\n",
            "str q17, [{blk}, #",
            $n,
            "]\n",
            "fdiv v18.2d, v16.2d, v17.2d\n",
            "str q18, [{blk}, #",
            $inv,
            "]\n",
            "ldr q19, [{blk}, #",
            $b,
            "]\n",
            "ucvtf v19.2d, v19.2d\n",
            "str q19, [{blk}, #",
            $b,
            "]\n",
        )
    };
}

/// One bit of the powers of the 2 lanes of `v$r`, for the exponents at `$e`, the moduli at
/// `$n`, their inverses at `$inv` and the residues of the base at `$b`: `r = a r - q n`
/// with `a = r f`, `f` the residue where the top bit of the exponent is set and 1
/// elsewhere. `v16` holds 1; `v17` to `v25` are scratch.
macro_rules! bit {
    ($r:literal, $e:literal, $n:literal, $inv:literal, $b:literal) => {
        concat!(
            "ldr q17, [{blk}, #",
            $e,
            "]\n",
            "cmlt v18.2d, v17.2d, #0\n",
            "add v17.2d, v17.2d, v17.2d\n",
            "str q17, [{blk}, #",
            $e,
            "]\n",
            "ldr q19, [{blk}, #",
            $b,
            "]\n",
            "bsl v18.16b, v19.16b, v16.16b\n",
            // a = r f, h = fl(a r), and h - a r.
            "fmul v20.2d, v18.2d, v",
            $r,
            ".2d\n",
            "fmul v21.2d, v20.2d, v",
            $r,
            ".2d\n",
            "mov v22.16b, v21.16b\n",
            "fmls v22.2d, v20.2d, v",
            $r,
            ".2d\n",
            // q, the integer nearest to fl(h n').
            "ldr q23, [{blk}, #",
            $inv,
            "]\n",
            "fmul v24.2d, v21.2d, v23.2d\n",
            "frintn v24.2d, v24.2d\n",
            // r = (h - q n) - (h - a r).
            "ldr q25, [{blk}, #",
            $n,
            "]\n",
            "fmls v21.2d, v24.2d, v25.2d\n",
            "fsub v",
            $r,
            ".2d, v21.2d, v22.2d\n",
        )
    };
}

/// The powers of the 2 lanes of `v$r`, plus the moduli at `$n` where they are negative,
/// as integers, to `$out`. `v17` and `v18` are scratch.
macro_rules! leave {
    ($r:literal, $n:literal, $out:literal) => {
        concat!(
            "ldr q17, [{blk}, #",
            $n,
            "]\n",
            "fcmlt v18.2d, v",
            $r,
            ".2d, #0.0\n",
            "and v18.16b, v18.16b, v17.16b\n",
            "fadd v",
            $r,
            ".2d, v",
            $r,
            ".2d, v18.2d\n",
            "fcvtzu v",
            $r,
            ".2d, v",
            $r,
            ".2d\n",
            "str q",
            $r,
            ", [{blk}, #",
            $out,
            "]\n",
        )
    };
}

/// The powers of the 32 lanes of `block` by exponents of `steps` bits at most, into
/// `block.r`.
///
/// # Safety
///
/// `steps >= 1`.
unsafe fn powers(block: &mut Block, steps: u32) {
    debug_assert!(steps >= 1);
    let blk = core::ptr::from_mut(block).cast::<u8>();
    // SAFETY: the block reads and writes the 1280 bytes of `block`, aligned to 16 bytes, at
    // the offsets that the assertions above check, with instructions that every aarch64
    // CPU has; the loop runs `steps >= 1` times. It saves FPCR and FPSR in two general
    // registers before it sets FPCR to 0, and at the end writes back each one that differs
    // from what it saved, so the caller's floating-point environment, cumulative flags
    // included, is as it was. It declares
    // every vector register that it writes, `v0` to `v25`, and the compiler saves the
    // lower halves of `v8` to `v15`, which the procedure call standard keeps; the flags
    // that `subs` and `cmp` set are clobbered, which `asm!` assumes without
    // `preserves_flags`.
    unsafe {
        asm!(
            "mrs {fpcr}, fpcr",
            "mrs {fpsr}, fpsr",
            "cbz {fpcr}, 3f",
            "msr fpcr, xzr",
            "3:",
            "fmov v16.2d, #1.0",
            enter!("0", "256", "512"),
            enter!("16", "272", "528"),
            enter!("32", "288", "544"),
            enter!("48", "304", "560"),
            enter!("64", "320", "576"),
            enter!("80", "336", "592"),
            enter!("96", "352", "608"),
            enter!("112", "368", "624"),
            enter!("128", "384", "640"),
            enter!("144", "400", "656"),
            enter!("160", "416", "672"),
            enter!("176", "432", "688"),
            enter!("192", "448", "704"),
            enter!("208", "464", "720"),
            enter!("224", "480", "736"),
            enter!("240", "496", "752"),
            "fmov v0.2d, #1.0",
            "fmov v1.2d, #1.0",
            "fmov v2.2d, #1.0",
            "fmov v3.2d, #1.0",
            "fmov v4.2d, #1.0",
            "fmov v5.2d, #1.0",
            "fmov v6.2d, #1.0",
            "fmov v7.2d, #1.0",
            "fmov v8.2d, #1.0",
            "fmov v9.2d, #1.0",
            "fmov v10.2d, #1.0",
            "fmov v11.2d, #1.0",
            "fmov v12.2d, #1.0",
            "fmov v13.2d, #1.0",
            "fmov v14.2d, #1.0",
            "fmov v15.2d, #1.0",
            ".p2align 4",
            "2:",
            bit!("0", "768", "0", "256", "512"),
            bit!("1", "784", "16", "272", "528"),
            bit!("2", "800", "32", "288", "544"),
            bit!("3", "816", "48", "304", "560"),
            bit!("4", "832", "64", "320", "576"),
            bit!("5", "848", "80", "336", "592"),
            bit!("6", "864", "96", "352", "608"),
            bit!("7", "880", "112", "368", "624"),
            bit!("8", "896", "128", "384", "640"),
            bit!("9", "912", "144", "400", "656"),
            bit!("10", "928", "160", "416", "672"),
            bit!("11", "944", "176", "432", "688"),
            bit!("12", "960", "192", "448", "704"),
            bit!("13", "976", "208", "464", "720"),
            bit!("14", "992", "224", "480", "736"),
            bit!("15", "1008", "240", "496", "752"),
            "subs {steps:w}, {steps:w}, #1",
            "b.ne 2b",
            leave!("0", "0", "1024"),
            leave!("1", "16", "1040"),
            leave!("2", "32", "1056"),
            leave!("3", "48", "1072"),
            leave!("4", "64", "1088"),
            leave!("5", "80", "1104"),
            leave!("6", "96", "1120"),
            leave!("7", "112", "1136"),
            leave!("8", "128", "1152"),
            leave!("9", "144", "1168"),
            leave!("10", "160", "1184"),
            leave!("11", "176", "1200"),
            leave!("12", "192", "1216"),
            leave!("13", "208", "1232"),
            leave!("14", "224", "1248"),
            leave!("15", "240", "1264"),
            "cbz {fpcr}, 4f",
            "msr fpcr, {fpcr}",
            "4:",
            "mrs {flags}, fpsr",
            "cmp {flags}, {fpsr}",
            "b.eq 5f",
            "msr fpsr, {fpsr}",
            "5:",
            blk = in(reg) blk,
            steps = inout(reg) steps => _,
            fpcr = out(reg) _,
            fpsr = out(reg) _,
            flags = out(reg) _,
            out("v0") _, out("v1") _, out("v2") _, out("v3") _,
            out("v4") _, out("v5") _, out("v6") _, out("v7") _,
            out("v8") _, out("v9") _, out("v10") _, out("v11") _,
            out("v12") _, out("v13") _, out("v14") _, out("v15") _,
            out("v16") _, out("v17") _, out("v18") _, out("v19") _,
            out("v20") _, out("v21") _, out("v22") _, out("v23") _,
            out("v24") _, out("v25") _,
            options(nostack),
        );
    }
}

/// [`scalar::powmod_batch`] with NEON, in groups of 32 lanes whose moduli are below `2^50`
/// (see the module).
///
/// # Safety
///
/// The slices have the lengths that [`scalar::check_powmod`] checks.
pub(crate) unsafe fn powmod_batch_neon(out: &mut [u64], base: u64, exps: &[u64], moduli: &[u64]) {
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
                // SAFETY: `steps >= 1`.
                unsafe { powers(&mut block, steps) };
                o.copy_from_slice(&block.r);
            }
            None => scalar::powmod_batch(o, base, e, m),
        }
    }
    scalar::powmod_batch(tail, base, &exps[full..], &moduli[full..]);
}
