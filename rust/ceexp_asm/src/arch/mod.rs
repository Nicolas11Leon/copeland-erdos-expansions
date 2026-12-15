//! The versions of the kernels in assembly, by architecture (ADR-0012). The dispatch
//! puts them in the tables of the levels whose instructions they need
//! ([`crate::dispatch`]); each returns the bits of the function of the same name in
//! [`crate::scalar`].

#[cfg(target_arch = "aarch64")]
pub(crate) mod aarch64;
#[cfg(target_arch = "x86_64")]
pub(crate) mod x86_64;

/// `r + a * b` on one limb each: the low limb and the high limb. The x86_64 versions
/// take a single limb of a product here, in Rust, rather than in a block, whose setup
/// costs more than the limb; the aarch64 ones run the mirror's code below four limbs.
#[cfg(target_arch = "x86_64")]
#[inline(always)]
pub(crate) fn limb_mul_add(r: u64, a: u64, b: u64) -> (u64, u64) {
    let t = u128::from(a) * u128::from(b) + u128::from(r);
    (t as u64, (t >> 64) as u64)
}

/// `r - a * b` modulo `2^64` on one limb each, and the limb still to subtract.
#[cfg(target_arch = "x86_64")]
#[inline(always)]
pub(crate) fn limb_mul_sub(r: u64, a: u64, b: u64) -> (u64, u64) {
    let t = u128::from(a) * u128::from(b);
    let (low, borrow) = r.overflowing_sub(t as u64);
    // The high half of a product of two limbs is at most `2^64 - 2`.
    (low, (t >> 64) as u64 + u64::from(borrow))
}
