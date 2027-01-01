//! Exact kernels of `ceexp`, the certified Copeland–Erdős expansions library.
//!
//! This crate is pure Rust: it has no Python dependency and no `unsafe` code. Its big
//! integers, and their limb kernels in assembly, are those of the first-party crate
//! `ceexp-bigint` (ADR-0011, ADR-0012, ADR-0015), to which [`threads::lend_to_engine`]
//! lends the thread pool of this crate. Python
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
pub mod ball_program;
pub mod bin_interval;
pub mod codec;
pub mod constants;
pub mod decimal;
pub mod decimal_predict;
pub mod digits;
mod elementary;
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
mod splitting;
pub mod threads;
pub mod transcendentals;
pub mod zeta;

/// The arbitrary-precision integers of this crate: those of `ceexp-bigint` (ADR-0015).
pub use ceexp_bigint as bigint;

use core::fmt;

// The thresholds of the radical sieve are read as those of the engine are (#309).
use ceexp_bigint::tune;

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

/// The refusals of the integer engine, one for one, so that the bindings raise for them what
/// they raised when the engine was part of this crate: `MemoryError` for both (amendment
/// of ADR-0015). The match has no catch-all arm: a refusal added to the engine stops the
/// build here until it has a mapping.
impl From<bigint::Error> for KernelError {
    fn from(refusal: bigint::Error) -> KernelError {
        match refusal {
            bigint::Error::Alloc => KernelError::Alloc,
            bigint::Error::TooLarge => KernelError::TooLarge,
        }
    }
}

/// The limb kernels in use: the CPU features that `ceexp-bigint` detected, the level that
/// `CEEXP_ASM_MODE` allows, and the version of each kernel ([ADR-0012]).
///
/// A diagnostic for telemetry and bug reports. No result of this crate depends on it:
/// every version of a kernel returns the bits of its scalar mirror.
///
/// [ADR-0012]: https://github.com/Nicolas11Leon/copeland-erdos-expansions/blob/main/docs/adrs/0012-crate-ceexp-asm-dispatch-runtime.md
pub fn cpu_features() -> ceexp_bigint::limb::Report {
    ceexp_bigint::limb::report()
}
