//! x86_64 versions of the kernels.

/// The last instruction of a block on `ymm` registers: `vzeroupper` when the crate is
/// built without the target feature `avx`, nothing with it.
///
/// `vzeroupper` clears the upper halves of all 16 `ymm` registers, not only of those that
/// the block declares. Without `avx`, the compiler's code reads none of them, and runs in
/// the encodings of SSE, which would pay for the transition from an upper state left
/// dirty. With `avx`, as with `-C target-cpu=native`, the compiler may keep vectors of 256
/// bits in the registers that the block does not declare, across the inlined block, and
/// `vzeroupper` would clear their upper halves behind its back. Its code is then in the
/// encodings of VEX, with no transition to avoid, and it inserts `vzeroupper` itself
/// before it calls or returns to code that may not be.
#[cfg(not(target_feature = "avx"))]
macro_rules! vzeroupper {
    () => {
        "vzeroupper"
    };
}

/// See the other definition: with `avx`, no instruction.
#[cfg(target_feature = "avx")]
macro_rules! vzeroupper {
    () => {
        ""
    };
}

pub(crate) mod digits;
pub(crate) mod division;
pub(crate) mod ifma;
pub(crate) mod limbs;
pub(crate) mod ntt;
pub(crate) mod powmod;
pub(crate) mod powmod_fma;
pub(crate) mod products;
pub(crate) mod shifts;
