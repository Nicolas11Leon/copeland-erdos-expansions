//! Python bindings for `ceexp_core`, built by maturin as `ceexp_core._native`.
//!
//! Contract version 1 (see `docs/native/contract.md`). The `ceexp` Python package
//! checks every argument before calling these functions, so they only forward to the
//! Rust kernels: each one releases the GIL while the kernel runs, maps allocation
//! failures to `MemoryError` and out-of-domain arguments to `ValueError`.
#![deny(unsafe_code)]

use ceexp_core::{KernelError, digits, sieve};
use pyo3::exceptions::{PyMemoryError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyString};

/// Version of the Python-Rust contract. `ceexp` ignores a native module whose
/// contract differs from the one it was written for.
const CONTRACT_VERSION: u32 = 1;

fn to_py_err(err: KernelError) -> PyErr {
    match err {
        KernelError::Alloc => PyMemoryError::new_err("cannot allocate the output buffer"),
        KernelError::InvalidArgument(reason) => PyValueError::new_err(reason),
    }
}

/// All primes `p <= limit`, in increasing order.
#[pyfunction]
#[pyo3(signature = (limit, /))]
fn primes_up_to(py: Python<'_>, limit: u64) -> PyResult<Vec<u64>> {
    py.detach(|| sieve::primes_up_to(limit)).map_err(to_py_err)
}

/// First `n_digits` digits of 0.(2)(3)(5)(7)(11)... in `base` (2 to 256), one byte each.
#[pyfunction]
#[pyo3(signature = (n_digits, base, /))]
fn concatenation_digits(
    py: Python<'_>,
    n_digits: usize,
    base: u32,
) -> PyResult<Bound<'_, PyBytes>> {
    let digits = py
        .detach(|| digits::concatenation_digits(n_digits, base))
        .map_err(to_py_err)?;
    Ok(PyBytes::new(py, &digits))
}

/// First `n_digits` decimal digits of the Copeland–Erdős constant, as a string.
#[pyfunction]
#[pyo3(signature = (n_digits, /))]
fn copeland_erdos_digits(py: Python<'_>, n_digits: usize) -> PyResult<Bound<'_, PyString>> {
    let ascii = py
        .detach(|| digits::copeland_erdos_ascii(n_digits))
        .map_err(to_py_err)?;
    let text = std::str::from_utf8(&ascii)
        .map_err(|_| PyValueError::new_err("kernel produced non-ASCII digits"))?;
    Ok(PyString::new(py, text))
}

/// First `n_digits` digits of 0.(1)(2)(3)... in `base` (2 to 256), one byte each.
#[pyfunction]
#[pyo3(signature = (n_digits, base, /))]
fn champernowne_digits(py: Python<'_>, n_digits: usize, base: u32) -> PyResult<Bound<'_, PyBytes>> {
    let digits = py
        .detach(|| digits::champernowne_digits(n_digits, base))
        .map_err(to_py_err)?;
    Ok(PyBytes::new(py, &digits))
}

#[pymodule]
fn _native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("CONTRACT_VERSION", CONTRACT_VERSION)?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add_function(wrap_pyfunction!(primes_up_to, m)?)?;
    m.add_function(wrap_pyfunction!(concatenation_digits, m)?)?;
    m.add_function(wrap_pyfunction!(copeland_erdos_digits, m)?)?;
    m.add_function(wrap_pyfunction!(champernowne_digits, m)?)?;
    Ok(())
}
