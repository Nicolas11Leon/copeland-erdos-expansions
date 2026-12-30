//! The limb kernels of the engine ([ADR-0012], [ADR-0015]).
//!
//! The kernels work on natural numbers stored as little-endian slices of `u64` limbs.
//! Each kernel has a safe version in [`scalar`], which defines its result. On x86_64
//! and aarch64, with the default feature `asm`, a kernel may also have versions in
//! assembly or SIMD; [`dispatch`] reads the CPU once and gives each kernel the fastest
//! version that the CPU can run. Every version returns the bits of the scalar one.
//!
//! The environment variable `CEEXP_ASM_MODE` can lower the level of the versions in
//! use, for tests and benchmarks, but never raise it: `auto` (the default), `scalar`,
//! `baseline`, `adx`, `avx2` or `avx512`. A level above what the CPU has gives the
//! highest level it has.
//!
//! This module holds all the `unsafe` code of the crate, in `arch` and in the calls of
//! [`dispatch`]; the crate denies it everywhere else (ADR-0015, which amends decision 1 of
//! ADR-0012). Without the feature `asm`, or on another architecture, the crate forbids it.
//!
//! [ADR-0012]: https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/main/docs/adrs/0012-crate-ceexp-asm-dispatch-runtime.md
//! [ADR-0015]: https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/main/docs/adrs/0015-extraccion-crate-ceexp-bigint-y-versionado.md

// Runtime-dispatched multi-limb assembly & SIMD kernels (non-personal workshop alias: "La Forja";
// scalar fallback in `scalar.rs`: "Espejo escalar"). See docs/terminology.md.
#[cfg(all(feature = "asm", any(target_arch = "x86_64", target_arch = "aarch64")))]
#[allow(unsafe_code)]
mod arch;
#[cfg_attr(
    all(feature = "asm", any(target_arch = "x86_64", target_arch = "aarch64")),
    allow(unsafe_code)
)]
pub mod dispatch;
pub mod scalar;

pub use dispatch::{Kernels, Level, Report, kernels, report};

/// `rp = ap + bp`, with the versions in use; returns the carry out (0 or 1). See
/// [`scalar::add_n`].
#[inline]
pub fn add_n(rp: &mut [u64], ap: &[u64], bp: &[u64]) -> u64 {
    kernels().add_n(rp, ap, bp)
}

/// `ap += bp`, with the versions in use; returns the carry out. See [`scalar::add_n_in`].
#[inline]
pub fn add_n_in(ap: &mut [u64], bp: &[u64]) -> u64 {
    kernels().add_n_in(ap, bp)
}

/// `rp = ap - bp`, with the versions in use; returns the borrow out (0 or 1). See
/// [`scalar::sub_n`].
#[inline]
pub fn sub_n(rp: &mut [u64], ap: &[u64], bp: &[u64]) -> u64 {
    kernels().sub_n(rp, ap, bp)
}

/// `ap -= bp`, with the versions in use; returns the borrow out. See
/// [`scalar::sub_n_in`].
#[inline]
pub fn sub_n_in(ap: &mut [u64], bp: &[u64]) -> u64 {
    kernels().sub_n_in(ap, bp)
}

/// `rp = ap * b`, with the versions in use; returns the high limb. See
/// [`scalar::mul_1`].
#[inline]
pub fn mul_1(rp: &mut [u64], ap: &[u64], b: u64) -> u64 {
    kernels().mul_1(rp, ap, b)
}

/// `ap *= b`, with the versions in use; returns the high limb. See [`scalar::mul_1_in`].
#[inline]
pub fn mul_1_in(ap: &mut [u64], b: u64) -> u64 {
    kernels().mul_1_in(ap, b)
}

/// `rp += ap * b`, with the versions in use; returns the high limb. See
/// [`scalar::addmul_1`].
#[inline]
pub fn addmul_1(rp: &mut [u64], ap: &[u64], b: u64) -> u64 {
    kernels().addmul_1(rp, ap, b)
}

/// `rp -= ap * b`, with the versions in use; returns the limb to borrow. See
/// [`scalar::submul_1`].
#[inline]
pub fn submul_1(rp: &mut [u64], ap: &[u64], b: u64) -> u64 {
    kernels().submul_1(rp, ap, b)
}

/// `rp = ap * bp`, the schoolbook product, with the versions in use; `rp` has
/// `ap.len() + bp.len()` limbs. See [`scalar::mul_basecase`].
#[inline]
pub fn mul_basecase(rp: &mut [u64], ap: &[u64], bp: &[u64]) {
    kernels().mul_basecase(rp, ap, bp)
}

/// `rp = ap^2`, with the versions in use; `rp` has `2 ap.len()` limbs. See
/// [`scalar::sqr_basecase`].
#[inline]
pub fn sqr_basecase(rp: &mut [u64], ap: &[u64]) {
    kernels().sqr_basecase(rp, ap)
}

/// `rp = 2 rp + sum of a_i^2 2^(128 i)`, with the versions in use; returns the carry
/// out, 0, 1 or 2. See [`scalar::sqr_diag_addlsh1`].
#[inline]
pub fn sqr_diag_addlsh1(rp: &mut [u64], ap: &[u64]) -> u64 {
    kernels().sqr_diag_addlsh1(rp, ap)
}

/// `rp = ap << shift` modulo `2^(64 n)`, with the versions in use; returns the bits
/// shifted out. See [`scalar::shl_bits`].
#[inline]
pub fn shl_bits(rp: &mut [u64], ap: &[u64], shift: u32) -> u64 {
    kernels().shl_bits(rp, ap, shift)
}

/// `rp = ap >> shift`, with the versions in use; returns the bits shifted out, at the top
/// of a limb. See [`scalar::shr_bits`].
#[inline]
pub fn shr_bits(rp: &mut [u64], ap: &[u64], shift: u32) -> u64 {
    kernels().shr_bits(rp, ap, shift)
}

/// [`scalar::invert_limb`], by one division where the processor makes it in less time than
/// the products ([`scalar::divides_fast`]).
#[inline(always)]
pub(crate) fn invert_limb(d: u64) -> u64 {
    #[cfg(all(feature = "asm", target_arch = "x86_64"))]
    if scalar::divides_fast() {
        return arch::x86_64::division::invert_limb(d);
    }
    scalar::invert_limb(d)
}

/// `(floor(x / d), x mod d)`, for `d != 0`, by two divisions, or one when `x < 2^64 d`,
/// where the processor makes them in less time than the products by a reciprocal
/// ([`scalar::divides_fast`]); `None` elsewhere.
#[inline(always)]
pub(crate) fn divrem_dword_1(x: u128, d: u64) -> Option<(u128, u64)> {
    #[cfg(all(feature = "asm", target_arch = "x86_64"))]
    if scalar::divides_fast() {
        return Some(arch::x86_64::division::divrem_dword_1(x, d));
    }
    let _ = (x, d);
    None
}

/// `qp = floor(ap / d)`, with the versions in use; returns `ap mod d`. See
/// [`scalar::divrem_1`].
#[inline]
pub fn divrem_1(qp: &mut [u64], ap: &[u64], d: u64) -> u64 {
    kernels().divrem_1(qp, ap, d)
}

/// `rp = ap / 3` when 3 divides `ap`, with the versions in use; returns `ap mod 3`. See
/// [`scalar::divexact_by3`].
#[inline]
pub fn divexact_by3(rp: &mut [u64], ap: &[u64]) -> u64 {
    kernels().divexact_by3(rp, ap)
}

/// One level of the forward butterflies of a number-theoretic transform modulo `p`, in
/// place, with the versions in use. See [`scalar::ntt_forward_level`].
#[inline]
pub fn ntt_forward_level(a: &mut [u64], roots: &[u64], half: usize, p: u64) {
    kernels().ntt_forward_level(a, roots, half, p)
}

/// One level of the backward butterflies of a number-theoretic transform modulo `p`, in
/// place, with the versions in use. See [`scalar::ntt_backward_level`].
#[inline]
pub fn ntt_backward_level(a: &mut [u64], roots: &[u64], half: usize, p: u64) {
    kernels().ntt_backward_level(a, roots, half, p)
}

/// `values[i] = ` the value of the 19 ASCII decimal digits `digits[19 i .. 19 i + 19]`,
/// with the versions in use; returns whether every byte is a digit, and leaves every value
/// zero when one is not. See [`scalar::decimal_chunks`].
#[inline]
pub fn decimal_chunks(values: &mut [u64], digits: &[u8]) -> bool {
    kernels().decimal_chunks(values, digits)
}

/// `out[i] = (base mod moduli[i])^exps[i] mod moduli[i]`, the powers of one base over a
/// batch of odd moduli of at least 3, with the versions in use. See
/// [`scalar::powmod_batch`].
#[inline]
pub fn powmod_batch(out: &mut [u64], base: u64, exps: &[u64], moduli: &[u64]) {
    kernels().powmod_batch(out, base, exps, moduli)
}
