//! Exact kernels of `ceexp`, the certified Copeland–Erdős expansions library.
//!
//! This crate is pure Rust: it has no Python dependency and no `unsafe` code; the limb
//! kernels in assembly live in the internal crate `ceexp_asm` (ADR-0012). Python
//! reaches it through the `ceexp_py` bindings (module `ceexp_core._native`), which
//! `ceexp._backend` loads when the optional `ceexp-core` package is installed.
//!
//! Every public function mirrors a pure-Python function in `src/ceexp`. The Python
//! code is the executable specification: both must return identical results for every
//! input the Python wrapper forwards here (see `docs/native/contract.md`).
#![forbid(unsafe_code)]

pub mod algebraic;
pub mod analyzers;
pub mod ball;
pub mod bigint;
pub mod bin_interval;
pub mod codec;
pub mod constants;
pub mod decimal;
pub mod decimal_predict;
pub mod digits;
pub mod exact_interval;
pub mod expansions;
pub mod generators;
pub mod laurent;
pub mod operators;
pub mod oppenheim;
pub mod residue;
pub mod rootchains;
#[cfg(test)]
mod series_oracle;
pub mod sieve;
pub mod threads;
pub mod transcendentals;
mod tune;
pub mod zeta;

use core::fmt;

/// Why a kernel could not produce its output.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KernelError {
    /// The output buffer could not be allocated. The bindings raise `MemoryError`.
    Alloc,
    /// An argument outside the kernel's domain. The bindings raise `ValueError`.
    InvalidArgument(&'static str),
    /// A division by zero, or by an interval that contains zero. The bindings raise
    /// `ZeroDivisionError`.
    DivisionByZero(&'static str),
    /// A big integer would exceed `bigint::MAX_BITS`. The bindings raise `MemoryError`.
    TooLarge,
}

impl fmt::Display for KernelError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            KernelError::Alloc => f.write_str("cannot allocate the output buffer"),
            KernelError::TooLarge => {
                f.write_str("integer result would exceed the native limit of 2**32 bits")
            }
            KernelError::InvalidArgument(reason) | KernelError::DivisionByZero(reason) => {
                f.write_str(reason)
            }
        }
    }
}

impl std::error::Error for KernelError {}

/// The limb kernels in use: the CPU features that `ceexp_asm` detected, the level that
/// `CEEXP_ASM_MODE` allows, and the version of each kernel ([ADR-0012]).
///
/// A diagnostic for telemetry and bug reports. No result of this crate depends on it:
/// every version of a kernel returns the bits of its scalar mirror.
///
/// [ADR-0012]: https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/main/docs/adrs/0012-crate-ceexp-asm-dispatch-runtime.md
pub fn cpu_features() -> ceexp_asm::Report {
    ceexp_asm::report()
}
