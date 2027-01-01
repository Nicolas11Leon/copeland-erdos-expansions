//! Python bindings for `ceexp_core`, built by maturin as `ceexp_core._native`.
//!
//! Contract version 15 (see `docs/native/contract.md`). Every function is positional
//! only. A kernel runs with the GIL released, except the ones on a few short integers,
//! which end in microseconds (`run`); so do the methods of the stream objects of
//! version 8, each of which keeps its state behind a lock. The operator functions of
//! version 9 and the analyzer functions of version 10 first read the elements of their
//! list, tuple or range arguments, which needs the GIL. The buffer of version 11 is a
//! `bytearray` that the kernel fills with the GIL released, before any Python code can
//! reach it. The decimal text of version 12 reads the terms of a tuple or list, which
//! needs the GIL, and so does the encoder of version 13; its decoder releases the GIL
//! while it decodes each run of terms, and appends the run to its list with the GIL
//! held. Kernel errors become Python exceptions: allocation failures and integers above
//! the size limit `MemoryError`, out-of-domain arguments `ValueError`, divisions by
//! zero `ZeroDivisionError`.
//!
//! `ceexp` checks every argument before it calls the prime and digit kernels. The
//! interval, decimal-prediction and transcendental functions check their own
//! arguments, in the order and with the exception types of their Python twins. The
//! expansion kernels, the residue, root-chain, Laurent-series and polynomial kernels,
//! the generator streams and the operator kernels refuse, with `ValueError`, every
//! argument outside the domain on which they are known to agree with Python. When a
//! kernel raises, `ceexp` runs its Python code instead, which returns the same value or
//! raises the Python exception and message.
#![deny(unsafe_code)]

// PyO3 abi3 Python<->Rust boundary (non-personal workshop alias: "Puente cero-copia" / aduana Python).
use ceexp_core::ball_program;
use ceexp_core::bigint::{Int, MAX_BITS};
use ceexp_core::bin_interval::{self, BinInterval, Rounding};
use ceexp_core::codec::{self, Codec};
use ceexp_core::decimal::{Dec, Decimals, Round};
use ceexp_core::decimal_predict::{self, Prediction};
use ceexp_core::exact_interval::{ExactInterval, Rational};
use ceexp_core::expansions::{self, Expansion};
use ceexp_core::oppenheim::{self, Factor, Scheme};
use ceexp_core::{
    KernelError, algebraic, analyzers, constants, digits, generators, laurent, operators, residue,
    rootchains, sieve, transcendentals, zeta,
};
use pyo3::exceptions::{PyMemoryError, PyValueError, PyZeroDivisionError};
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use pyo3::types::{PyByteArray, PyBytes, PyDict, PyInt, PyList, PyRange, PyString, PyTuple};
use std::cell::Cell;
use std::sync::Mutex;

/// Version of the Python-Rust contract. `ceexp` ignores a native module whose
/// contract differs from the one it was written for.
const CONTRACT_VERSION: u32 = 15;

fn to_py_err(err: KernelError) -> PyErr {
    match err {
        KernelError::Alloc | KernelError::TooLarge => PyMemoryError::new_err(err.to_string()),
        KernelError::InvalidArgument(reason) => PyValueError::new_err(reason),
        KernelError::DivisionByZero(reason) => PyZeroDivisionError::new_err(reason),
    }
}

/// From this size on, in bits, a kernel runs with the GIL released. Under it the slowest kernel
/// takes about 50 µs, and a thread that has released the GIL waits up to the switch interval of
/// Python, 5 ms, to have it back when another thread runs Python code. With four threads that
/// only call `exp_interval`, releasing it pays from here on.
const RELEASE_BITS: u64 = 1024;

/// Runs `kernel`, whose numbers have up to `size` bits, with the GIL released from
/// `RELEASE_BITS` on.
fn run<T: Send>(py: Python<'_>, size: u64, kernel: impl FnOnce() -> T + Send) -> T {
    if size < RELEASE_BITS {
        kernel()
    } else {
        py.detach(kernel)
    }
}

/// The size for `run` of a primality test, a modular power or a symbol modulo `n`, whose time
/// grows as the cube of the bits: at most 40 µs on one word.
fn modular(n: &Int) -> u64 {
    match n.to_u64() {
        Some(_) => 0,
        None => RELEASE_BITS,
    }
}

/// The size for `run` of the factorization of `n` by trial division: at most 32 µs below
/// `2^32`, and 7 ms on one word.
fn factored(n: u64) -> u64 {
    match u32::try_from(n) {
        Ok(_) => 0,
        Err(_) => RELEASE_BITS,
    }
}

/// The value of the Python `int` `obj`. `small` says whether the integer read before it fitted
/// in `i64`, and is updated for the next one: after a wider integer the size is read first,
/// because a conversion to `i64` that fails raises a Python exception, which costs more than
/// all the rest.
fn read_int(obj: &Bound<'_, PyAny>, small: &mut bool) -> PyResult<Int> {
    let int = obj.cast::<PyInt>()?;
    if *small {
        if let Ok(value) = int.extract::<i64>() {
            return Ok(Int::from(value));
        }
    }
    let bits: u64 = int
        .call_method0(pyo3::intern!(int.py(), "bit_length"))?
        .extract()?;
    *small = bits < 64;
    match bits {
        ..64 => Ok(Int::from(int.extract::<i64>()?)),
        64..128 => Ok(Int::from(int.extract::<i128>()?)),
        _ if bits > MAX_BITS => Err(to_py_err(KernelError::TooLarge)),
        _ => large_int(int, bits),
    }
}

/// `int.to_bytes` and `int.from_bytes`, looked up once.
static TO_BYTES: PyOnceLock<Py<PyAny>> = PyOnceLock::new();
static FROM_BYTES: PyOnceLock<Py<PyAny>> = PyOnceLock::new();

/// The method `name` of `int` that `cell` keeps.
#[inline(always)]
fn int_method<'a, 'py>(
    py: Python<'py>,
    cell: &'a PyOnceLock<Py<PyAny>>,
    name: &str,
) -> PyResult<&'a Bound<'py, PyAny>> {
    let method = cell.get_or_try_init(py, || {
        let method = py.get_type::<PyInt>().getattr(name)?;
        Ok::<_, PyErr>(method.unbind())
    })?;
    Ok(method.bind(py))
}

/// A Python `int` of `bits` bits, through the bytes of its magnitude (`int.to_bytes`).
fn large_int(int: &Bound<'_, PyInt>, bits: u64) -> PyResult<Int> {
    let py = int.py();
    let negative = int.lt(0)?;
    let magnitude = if negative {
        int.neg()?
    } else {
        int.to_owned().into_any()
    };
    let bytes = int_method(py, &TO_BYTES, "to_bytes")?.call1((
        magnitude,
        bits.div_ceil(8),
        pyo3::intern!(py, "little"),
    ))?;
    let bytes = bytes.cast::<PyBytes>()?;
    Ok(Int::from_sign_magnitude_le(negative, bytes.as_bytes()))
}

/// A Python `int` of any size.
struct BigInt(Int);

impl<'a, 'py> FromPyObject<'a, 'py> for BigInt {
    type Error = PyErr;

    fn extract(obj: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        read_int(&obj, &mut true).map(BigInt)
    }
}

/// The integers of a sequence, as `Vec<BigInt>` reads them.
struct Ints(Vec<Int>);

impl<'a, 'py> FromPyObject<'a, 'py> for Ints {
    type Error = PyErr;

    fn extract(obj: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        if let Ok(list) = obj.cast::<PyList>() {
            read_ints(list.len(), |i| list.get_item(i))
        } else if let Ok(tuple) = obj.cast::<PyTuple>() {
            read_ints(tuple.len(), |i| tuple.get_item(i))
        } else {
            let ints: Vec<BigInt> = obj.extract()?;
            Ok(Ints(ints.into_iter().map(|x| x.0).collect()))
        }
    }
}

/// The `len` integers that `get` returns.
fn read_ints<'py>(
    len: usize,
    get: impl Fn(usize) -> PyResult<Bound<'py, PyAny>>,
) -> PyResult<Ints> {
    let mut ints = Vec::with_capacity(len);
    let mut small = true;
    for i in 0..len {
        ints.push(read_int(&get(i)?, &mut small)?);
    }
    Ok(Ints(ints))
}

/// The bytes of `|x|`, the least significant first and with no zero at the end, written into the
/// Python object itself.
fn magnitude_bytes<'py>(py: Python<'py>, x: &Int) -> PyResult<Bound<'py, PyBytes>> {
    let limbs = x.magnitude_limbs();
    let len = limbs.len() * 8
        - limbs
            .last()
            .map_or(0, |top| top.leading_zeros() as usize / 8);
    PyBytes::new_with(py, len, |bytes| {
        let mut words = bytes.chunks_exact_mut(8);
        for (word, limb) in (&mut words).zip(limbs) {
            word.copy_from_slice(&limb.to_le_bytes());
        }
        let rest = words.into_remainder();
        if let Some(top) = limbs.last() {
            rest.copy_from_slice(&top.to_le_bytes()[..rest.len()]);
        }
        Ok(())
    })
}

impl<'py> IntoPyObject<'py> for BigInt {
    type Target = PyAny;
    type Output = Bound<'py, PyAny>;
    type Error = PyErr;

    fn into_pyobject(self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        if let Some(small) = self.0.to_i64() {
            return Ok(small.into_pyobject(py)?.into_any());
        }
        let magnitude = int_method(py, &FROM_BYTES, "from_bytes")?
            .call1((magnitude_bytes(py, &self.0)?, pyo3::intern!(py, "little")))?;
        if self.0.is_negative() {
            magnitude.neg()
        } else {
            Ok(magnitude)
        }
    }
}

/// A dyadic interval as the tuple `(lo, hi, bits)`.
struct PyBinInterval(BinInterval);

impl PyBinInterval {
    /// The bits of the longest number of a kernel at precision `bits` on this interval, for
    /// `run`: its scale counts too, as that of a tiny divisor is in the quotient.
    fn size(&self, bits: i64) -> u64 {
        self.ends().max(self.0.bits()).max(bits.unsigned_abs())
    }

    /// The bits of the longer end.
    fn ends(&self) -> u64 {
        self.0.lo().bit_length().max(self.0.hi().bit_length())
    }

    /// A power of two above `|x|` for every `x` of the interval, or `2^63`.
    fn bound(&self) -> u64 {
        1 << self.ends().saturating_sub(self.0.bits()).min(63)
    }
}

/// `hi - lo` for ends of 128 bits or more, `first` being the value of `lo`, when it fits in `i64`:
/// a difference costs less than the bytes of `hi`. `None` too for anything but an exact `int`,
/// whose subtraction could be another one.
fn short_width(lo: &Bound<'_, PyAny>, hi: &Bound<'_, PyAny>, first: &Int) -> PyResult<Option<i64>> {
    if first.magnitude_limbs().len() <= 2
        || !lo.is_exact_instance_of::<PyInt>()
        || !hi.is_exact_instance_of::<PyInt>()
    {
        return Ok(None);
    }
    let width = hi.sub(lo)?;
    let bits: u64 = width
        .call_method0(pyo3::intern!(lo.py(), "bit_length"))?
        .extract()?;
    Ok(if bits < 64 {
        Some(width.extract()?)
    } else {
        None
    })
}

impl<'a, 'py> FromPyObject<'a, 'py> for PyBinInterval {
    type Error = PyErr;

    fn extract(obj: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        type Any<'py> = Bound<'py, PyAny>;
        let (lo, hi, bits): (Any<'py>, Any<'py>, Any<'py>) = obj.extract()?;
        let bits = bits.extract::<i64>();
        // From 64 bits on, only the ends next to zero fit in `i64`.
        let mut small = bits.as_ref().is_ok_and(|&bits| bits < 64);
        let first = read_int(&lo, &mut small)?;
        let second = if hi.is(&lo) {
            first.clone() // a point, as `iv_from_int` builds it
        } else {
            match short_width(&lo, &hi, &first)? {
                Some(width) => &first + Int::from(width),
                None => read_int(&hi, &mut small)?,
            }
        };
        BinInterval::new(first, second, bits?)
            .map(PyBinInterval)
            .map_err(to_py_err)
    }
}

impl<'py> IntoPyObject<'py> for PyBinInterval {
    type Target = PyTuple;
    type Output = Bound<'py, PyTuple>;
    type Error = PyErr;

    fn into_pyobject(self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        let (lo, hi, bits) = self.0.into_parts();
        // The ends are seldom more than a few units apart, and a sum costs less than the bytes.
        let width = (&hi - &lo).to_i64();
        let lo = BigInt(lo).into_pyobject(py)?;
        let hi = match width {
            Some(0) => lo.clone(),
            Some(width) => lo.add(width)?,
            None => BigInt(hi).into_pyobject(py)?,
        };
        (lo, hi, bits).into_pyobject(py)
    }
}

/// A rational as the tuple `(numerator, denominator)`, normalized on the way in.
struct PyRational(Rational);

impl<'a, 'py> FromPyObject<'a, 'py> for PyRational {
    type Error = PyErr;

    fn extract(obj: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        let (num, den): (Bound<'py, PyAny>, Bound<'py, PyAny>) = obj.extract()?;
        let mut small = true;
        Rational::new(read_int(&num, &mut small)?, read_int(&den, &mut small)?)
            .map(PyRational)
            .map_err(to_py_err)
    }
}

impl<'py> IntoPyObject<'py> for PyRational {
    type Target = PyTuple;
    type Output = Bound<'py, PyTuple>;
    type Error = PyErr;

    fn into_pyobject(self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        let (num, den) = self.0.into_parts();
        (BigInt(num), BigInt(den)).into_pyobject(py)
    }
}

/// An exact interval as the tuple `(lo_num, lo_den, hi_num, hi_den)`.
struct PyExactInterval(ExactInterval);

impl<'a, 'py> FromPyObject<'a, 'py> for PyExactInterval {
    type Error = PyErr;

    fn extract(obj: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        type Any<'py> = Bound<'py, PyAny>;
        let ends: (Any<'py>, Any<'py>, Any<'py>, Any<'py>) = obj.extract()?;
        let mut small = true;
        let lo_num = read_int(&ends.0, &mut small)?;
        let lo_den = read_int(&ends.1, &mut small)?;
        let hi_num = read_int(&ends.2, &mut small)?;
        let hi_den = read_int(&ends.3, &mut small)?;
        let lo = Rational::new(lo_num, lo_den).map_err(to_py_err)?;
        let hi = Rational::new(hi_num, hi_den).map_err(to_py_err)?;
        ExactInterval::new(lo, hi)
            .map(PyExactInterval)
            .map_err(to_py_err)
    }
}

impl<'py> IntoPyObject<'py> for PyExactInterval {
    type Target = PyTuple;
    type Output = Bound<'py, PyTuple>;
    type Error = PyErr;

    fn into_pyobject(self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        let (lo, hi) = self.0.into_parts();
        let (lo_num, lo_den) = lo.into_parts();
        let (hi_num, hi_den) = hi.into_parts();
        (
            BigInt(lo_num),
            BigInt(lo_den),
            BigInt(hi_num),
            BigInt(hi_den),
        )
            .into_pyobject(py)
    }
}

// ---------------------------------------------------------------------------
// Contract version 1: primes and digits
// ---------------------------------------------------------------------------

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

// ---------------------------------------------------------------------------
// Contract version 2: integer helpers and dyadic intervals
// (ceexp.compute.interval_ops)
// ---------------------------------------------------------------------------

/// `floor(n / 2**shift)` for `shift >= 0`.
#[pyfunction]
#[pyo3(signature = (n, shift, /))]
fn rshift_floor(py: Python<'_>, n: BigInt, shift: i64) -> PyResult<BigInt> {
    run(py, n.0.bit_length(), || {
        bin_interval::rshift_floor(&n.0, shift)
    })
    .map(BigInt)
    .map_err(to_py_err)
}

/// `ceil(n / 2**shift)` for `shift >= 0`.
#[pyfunction]
#[pyo3(signature = (n, shift, /))]
fn rshift_ceil(py: Python<'_>, n: BigInt, shift: i64) -> PyResult<BigInt> {
    run(py, n.0.bit_length(), || {
        bin_interval::rshift_ceil(&n.0, shift)
    })
    .map(BigInt)
    .map_err(to_py_err)
}

/// A quotient of `num` by `den`, which `ceexp` asks for only from thousands of bits on: the
/// size of `num` is read first, and that of `den` only after a long `num`.
fn divide(
    num: &Bound<'_, PyInt>,
    den: &Bound<'_, PyInt>,
    kernel: fn(&Int, &Int) -> Result<Int, KernelError>,
) -> PyResult<BigInt> {
    let (py, mut small) = (num.py(), false);
    let (num, den) = (read_int(num, &mut small)?, read_int(den, &mut small)?);
    run(py, num.bit_length().max(den.bit_length()), || {
        kernel(&num, &den)
    })
    .map(BigInt)
    .map_err(to_py_err)
}

/// `floor(num / den)` for `den != 0`.
#[pyfunction]
#[pyo3(signature = (num, den, /))]
fn div_floor(num: &Bound<'_, PyInt>, den: &Bound<'_, PyInt>) -> PyResult<BigInt> {
    divide(num, den, bin_interval::div_floor)
}

/// `ceil(num / den)` for `den != 0`.
#[pyfunction]
#[pyo3(signature = (num, den, /))]
fn div_ceil(num: &Bound<'_, PyInt>, den: &Bound<'_, PyInt>) -> PyResult<BigInt> {
    divide(num, den, bin_interval::div_ceil)
}

/// An integer root of `n`, which `ceexp` asks for from hundreds of bits on for `k = 2`: the
/// size of `n` is read first.
fn root(
    n: &Bound<'_, PyInt>,
    k: i64,
    kernel: fn(&Int, i64) -> Result<Int, KernelError>,
) -> PyResult<BigInt> {
    let (py, n) = (n.py(), read_int(n, &mut false)?);
    run(py, n.bit_length(), || kernel(&n, k))
        .map(BigInt)
        .map_err(to_py_err)
}

/// `floor(n ** (1/k))` for `n >= 0` and `k >= 1`.
#[pyfunction]
#[pyo3(signature = (n, k, /))]
fn iroot_floor(n: &Bound<'_, PyInt>, k: i64) -> PyResult<BigInt> {
    root(n, k, bin_interval::iroot_floor)
}

/// `ceil(n ** (1/k))` for `n >= 0` and `k >= 1`.
#[pyfunction]
#[pyo3(signature = (n, k, /))]
fn iroot_ceil(n: &Bound<'_, PyInt>, k: i64) -> PyResult<BigInt> {
    root(n, k, bin_interval::iroot_ceil)
}

/// Exact enclosure of the integer `n` at precision `bits`.
#[pyfunction]
#[pyo3(signature = (n, bits, /))]
fn iv_from_int(py: Python<'_>, n: BigInt, bits: i64) -> PyResult<PyBinInterval> {
    run(
        py,
        n.0.bit_length().saturating_add(bits.unsigned_abs()),
        || bin_interval::iv_from_int(&n.0, bits),
    )
    .map(PyBinInterval)
    .map_err(to_py_err)
}

/// Enclosure of `num / den` at precision `bits`.
#[pyfunction]
#[pyo3(signature = (num, den, bits, /))]
fn iv_from_rational(
    py: Python<'_>,
    num: BigInt,
    den: BigInt,
    bits: i64,
) -> PyResult<PyBinInterval> {
    let terms = num.0.bit_length().max(den.0.bit_length());
    let size = terms.saturating_add(bits.unsigned_abs());
    run(py, size, || {
        bin_interval::iv_from_rational(&num.0, &den.0, bits)
    })
    .map(PyBinInterval)
    .map_err(to_py_err)
}

/// Outward rescaling of `iv` to `bits` fractional bits.
#[pyfunction]
#[pyo3(signature = (iv, bits, /))]
fn iv_rescale(py: Python<'_>, iv: PyBinInterval, bits: i64) -> PyResult<PyBinInterval> {
    run(py, iv.size(bits), || bin_interval::iv_rescale(&iv.0, bits))
        .map(PyBinInterval)
        .map_err(to_py_err)
}

/// Exact negation `[-hi, -lo]`.
#[pyfunction]
#[pyo3(signature = (iv, /))]
fn iv_neg(py: Python<'_>, iv: PyBinInterval) -> PyBinInterval {
    PyBinInterval(run(py, iv.size(0), || bin_interval::iv_neg(&iv.0)))
}

/// Exact enclosure of `|x|`.
#[pyfunction]
#[pyo3(signature = (iv, /))]
fn iv_abs(py: Python<'_>, iv: PyBinInterval) -> PyBinInterval {
    PyBinInterval(run(py, iv.size(0), || bin_interval::iv_abs(&iv.0)))
}

/// Outward-rounded `a + b` at precision `bits`.
#[pyfunction]
#[pyo3(signature = (a, b, bits, /))]
fn iv_add(
    py: Python<'_>,
    a: PyBinInterval,
    b: PyBinInterval,
    bits: i64,
) -> PyResult<PyBinInterval> {
    run(py, a.size(bits).max(b.size(bits)), || {
        bin_interval::iv_add(&a.0, &b.0, bits)
    })
    .map(PyBinInterval)
    .map_err(to_py_err)
}

/// Outward-rounded `a - b` at precision `bits`.
#[pyfunction]
#[pyo3(signature = (a, b, bits, /))]
fn iv_sub(
    py: Python<'_>,
    a: PyBinInterval,
    b: PyBinInterval,
    bits: i64,
) -> PyResult<PyBinInterval> {
    run(py, a.size(bits).max(b.size(bits)), || {
        bin_interval::iv_sub(&a.0, &b.0, bits)
    })
    .map(PyBinInterval)
    .map_err(to_py_err)
}

/// Outward-rounded `a * b` at precision `bits`.
#[pyfunction]
#[pyo3(signature = (a, b, bits, /))]
fn iv_mul(
    py: Python<'_>,
    a: PyBinInterval,
    b: PyBinInterval,
    bits: i64,
) -> PyResult<PyBinInterval> {
    run(py, a.size(bits).max(b.size(bits)), || {
        bin_interval::iv_mul(&a.0, &b.0, bits)
    })
    .map(PyBinInterval)
    .map_err(to_py_err)
}

/// Outward-rounded `a / b` at precision `bits`; `b` must not contain zero.
#[pyfunction]
#[pyo3(signature = (a, b, bits, /))]
fn iv_div(
    py: Python<'_>,
    a: PyBinInterval,
    b: PyBinInterval,
    bits: i64,
) -> PyResult<PyBinInterval> {
    run(py, a.size(bits).max(b.size(bits)), || {
        bin_interval::iv_div(&a.0, &b.0, bits)
    })
    .map(PyBinInterval)
    .map_err(to_py_err)
}

/// Outward-rounded `a / d` for a positive integer `d`.
#[pyfunction]
#[pyo3(signature = (a, d, /))]
fn iv_div_pos_int(py: Python<'_>, a: PyBinInterval, d: BigInt) -> PyResult<PyBinInterval> {
    run(py, a.size(0).max(d.0.bit_length()), || {
        bin_interval::iv_div_pos_int(&a.0, &d.0)
    })
    .map(PyBinInterval)
    .map_err(to_py_err)
}

/// Outward-rounded square root of a non-negative interval.
#[pyfunction]
#[pyo3(signature = (a, bits, /))]
fn iv_sqrt(py: Python<'_>, a: PyBinInterval, bits: i64) -> PyResult<PyBinInterval> {
    run(py, a.size(bits), || bin_interval::iv_sqrt(&a.0, bits))
        .map(PyBinInterval)
        .map_err(to_py_err)
}

/// Outward-rounded real `n`-th root.
#[pyfunction]
#[pyo3(signature = (a, n, bits, /))]
fn iv_nth_root(py: Python<'_>, a: PyBinInterval, n: i64, bits: i64) -> PyResult<PyBinInterval> {
    run(py, a.size(bits).saturating_mul(n.unsigned_abs()), || {
        bin_interval::iv_nth_root(&a.0, n, bits)
    })
    .map(PyBinInterval)
    .map_err(to_py_err)
}

/// Outward-rounded integer power `a ** exp` at precision `bits`.
#[pyfunction]
#[pyo3(signature = (a, exp, bits, /))]
fn iv_pow_int(py: Python<'_>, a: PyBinInterval, exp: i64, bits: i64) -> PyResult<PyBinInterval> {
    run(py, a.size(bits).saturating_mul(exp.unsigned_abs()), || {
        bin_interval::iv_pow_int(&a.0, exp, bits)
    })
    .map(PyBinInterval)
    .map_err(to_py_err)
}

/// Outward decimal bounds with `digits` places: `(lo_str, hi_str, exact_match)`.
#[pyfunction]
#[pyo3(signature = (iv, digits, /))]
fn iv_to_decimal_bounds(
    py: Python<'_>,
    iv: PyBinInterval,
    digits: i64,
) -> PyResult<(String, String, bool)> {
    run(py, iv.size(digits.saturating_mul(4)), || {
        bin_interval::iv_to_decimal_bounds(&iv.0, digits)
    })
    .map_err(to_py_err)
}

/// Decimal bounds under `rounding` (`truncate`, `floor`, `ceil` or `nearest`).
#[pyfunction]
#[pyo3(signature = (iv, digits, rounding, /))]
fn iv_to_decimal_rounded(
    py: Python<'_>,
    iv: PyBinInterval,
    digits: i64,
    rounding: &Bound<'_, PyAny>,
) -> PyResult<(String, String, bool)> {
    // Python checks the digit count first, then the mode.
    if digits < 0 {
        return Err(PyValueError::new_err("digits must be non-negative"));
    }
    let mode = rounding
        .cast::<PyString>()
        .ok()
        .and_then(|name| name.to_str().ok().and_then(Rounding::from_name));
    let Some(mode) = mode else {
        let shown = rounding.repr()?;
        return Err(PyValueError::new_err(format!(
            "unsupported rounding mode: {shown}"
        )));
    };
    run(py, iv.size(digits.saturating_mul(4)), || {
        bin_interval::iv_to_decimal_rounded(&iv.0, digits, mode)
    })
    .map_err(to_py_err)
}

// ---------------------------------------------------------------------------
// Contract version 2: exact rational intervals (ceexp.intervals.ExactInterval)
// ---------------------------------------------------------------------------

/// The decimal prefix interval `[0.digits, 0.digits + 10**-N]`; `[0, 1]` when empty.
#[pyfunction]
#[pyo3(signature = (digits, /))]
fn exact_from_decimal_digits(py: Python<'_>, digits: &str) -> PyResult<PyExactInterval> {
    py.detach(|| ExactInterval::from_decimal_digits(digits))
        .map(PyExactInterval)
        .map_err(to_py_err)
}

/// `hi - lo`.
#[pyfunction]
#[pyo3(signature = (a, /))]
fn exact_width(py: Python<'_>, a: PyExactInterval) -> PyResult<PyRational> {
    py.detach(|| a.0.width()).map(PyRational).map_err(to_py_err)
}

/// `(lo + hi) / 2`.
#[pyfunction]
#[pyo3(signature = (a, /))]
fn exact_midpoint(py: Python<'_>, a: PyExactInterval) -> PyResult<PyRational> {
    py.detach(|| a.0.midpoint())
        .map(PyRational)
        .map_err(to_py_err)
}

/// Whether the rational `x` lies in `a`.
#[pyfunction]
#[pyo3(signature = (a, x, /))]
fn exact_contains(py: Python<'_>, a: PyExactInterval, x: PyRational) -> bool {
    py.detach(|| a.0.contains(&x.0))
}

/// Whether the interval `b` lies inside `a`.
#[pyfunction]
#[pyo3(signature = (a, b, /))]
fn exact_contains_interval(py: Python<'_>, a: PyExactInterval, b: PyExactInterval) -> bool {
    py.detach(|| a.0.contains_interval(&b.0))
}

/// Whether `a` and `b` intersect.
#[pyfunction]
#[pyo3(signature = (a, b, /))]
fn exact_overlaps(py: Python<'_>, a: PyExactInterval, b: PyExactInterval) -> bool {
    py.detach(|| a.0.overlaps(&b.0))
}

/// `a ∩ b`; `ValueError` when they are disjoint.
#[pyfunction]
#[pyo3(signature = (a, b, /))]
fn exact_intersect(
    py: Python<'_>,
    a: PyExactInterval,
    b: PyExactInterval,
) -> PyResult<PyExactInterval> {
    py.detach(|| a.0.intersect(&b.0))
        .map(PyExactInterval)
        .map_err(to_py_err)
}

/// The tightest interval enclosing `a ∪ b`.
#[pyfunction]
#[pyo3(signature = (a, b, /))]
fn exact_hull(py: Python<'_>, a: PyExactInterval, b: PyExactInterval) -> PyExactInterval {
    PyExactInterval(py.detach(|| a.0.hull(&b.0)))
}

/// `[lo + delta, hi + delta]`.
#[pyfunction]
#[pyo3(signature = (a, delta, /))]
fn exact_shift(py: Python<'_>, a: PyExactInterval, delta: PyRational) -> PyResult<PyExactInterval> {
    py.detach(|| a.0.shift(&delta.0))
        .map(PyExactInterval)
        .map_err(to_py_err)
}

/// `[1/hi, 1/lo]`; `ZeroDivisionError` when `a` contains zero.
#[pyfunction]
#[pyo3(signature = (a, /))]
fn exact_reciprocal(py: Python<'_>, a: PyExactInterval) -> PyResult<PyExactInterval> {
    py.detach(|| a.0.reciprocal())
        .map(PyExactInterval)
        .map_err(to_py_err)
}

/// `[-hi, -lo]`.
#[pyfunction]
#[pyo3(signature = (a, /))]
fn exact_neg(py: Python<'_>, a: PyExactInterval) -> PyExactInterval {
    PyExactInterval(py.detach(|| a.0.neg()))
}

/// Exact enclosure of `|x|`.
#[pyfunction]
#[pyo3(signature = (a, /))]
fn exact_abs(py: Python<'_>, a: PyExactInterval) -> PyExactInterval {
    PyExactInterval(py.detach(|| a.0.abs()))
}

/// `a + b`.
#[pyfunction]
#[pyo3(signature = (a, b, /))]
fn exact_add(py: Python<'_>, a: PyExactInterval, b: PyExactInterval) -> PyResult<PyExactInterval> {
    py.detach(|| a.0.add(&b.0))
        .map(PyExactInterval)
        .map_err(to_py_err)
}

/// `a - b`.
#[pyfunction]
#[pyo3(signature = (a, b, /))]
fn exact_sub(py: Python<'_>, a: PyExactInterval, b: PyExactInterval) -> PyResult<PyExactInterval> {
    py.detach(|| a.0.sub(&b.0))
        .map(PyExactInterval)
        .map_err(to_py_err)
}

/// `a * b`.
#[pyfunction]
#[pyo3(signature = (a, b, /))]
fn exact_mul(py: Python<'_>, a: PyExactInterval, b: PyExactInterval) -> PyResult<PyExactInterval> {
    py.detach(|| a.0.mul(&b.0))
        .map(PyExactInterval)
        .map_err(to_py_err)
}

/// `a / b`; `ZeroDivisionError` when `b` contains zero.
#[pyfunction]
#[pyo3(signature = (a, b, /))]
fn exact_div(py: Python<'_>, a: PyExactInterval, b: PyExactInterval) -> PyResult<PyExactInterval> {
    py.detach(|| a.0.div(&b.0))
        .map(PyExactInterval)
        .map_err(to_py_err)
}

/// `a ** exponent`.
#[pyfunction]
#[pyo3(signature = (a, exponent, /))]
fn exact_pow(py: Python<'_>, a: PyExactInterval, exponent: i64) -> PyResult<PyExactInterval> {
    py.detach(|| a.0.pow(exponent))
        .map(PyExactInterval)
        .map_err(to_py_err)
}

// Contract version 3: decimal prediction (ceexp.compute.decimal_predict)

type CylinderKernel = fn(&[Int]) -> Result<(Rational, Rational), KernelError>;

/// `(frozen, negative, integer_part, digits, next_digits)`, as `predict_decimal` returns it.
type PredictionTuple = (bool, bool, BigInt, String, Option<(u8, u8)>);

fn cylinder(py: Python<'_>, terms: Ints, kernel: CylinderKernel) -> PyResult<PyExactInterval> {
    py.detach(|| {
        let (lo, hi) = kernel(&terms.0)?;
        ExactInterval::new(lo, hi)
    })
    .map(PyExactInterval)
    .map_err(to_py_err)
}

/// Cylinder `(lo_num, lo_den, hi_num, hi_den)` of an Engel prefix.
#[pyfunction]
#[pyo3(signature = (terms, /))]
fn cylinder_engel(py: Python<'_>, terms: Ints) -> PyResult<PyExactInterval> {
    cylinder(py, terms, decimal_predict::cylinder_engel)
}

/// Cylinder `(lo_num, lo_den, hi_num, hi_den)` of a Pierce prefix.
#[pyfunction]
#[pyo3(signature = (terms, /))]
fn cylinder_pierce(py: Python<'_>, terms: Ints) -> PyResult<PyExactInterval> {
    cylinder(py, terms, decimal_predict::cylinder_pierce)
}

/// Cylinder `(lo_num, lo_den, hi_num, hi_den)` of a continued-fraction prefix.
#[pyfunction]
#[pyo3(signature = (terms, /))]
fn cylinder_cf(py: Python<'_>, terms: Ints) -> PyResult<PyExactInterval> {
    cylinder(py, terms, decimal_predict::cylinder_cf)
}

/// Cylinder `(lo_num, lo_den, hi_num, hi_den)` of a Lüroth prefix.
#[pyfunction]
#[pyo3(signature = (terms, /))]
fn cylinder_luroth(py: Python<'_>, terms: Ints) -> PyResult<PyExactInterval> {
    cylinder(py, terms, decimal_predict::cylinder_luroth)
}

/// Decimal prefix frozen by `[lo, hi]`, as
/// `(frozen, negative, integer_part, digits, next_digits)`. `frozen` is false when no
/// digit is frozen; the other fields are then `(False, 0, "", None)`.
#[pyfunction]
#[pyo3(signature = (lo, hi, max_digits, /))]
fn predict_decimal(
    py: Python<'_>,
    lo: PyRational,
    hi: PyRational,
    max_digits: i64,
) -> PyResult<PredictionTuple> {
    let prediction = py
        .detach(|| decimal_predict::predict_decimal(&lo.0, &hi.0, max_digits))
        .map_err(to_py_err)?;
    Ok(match prediction {
        None => (false, false, BigInt(Int::ZERO), String::new(), None),
        Some(Prediction {
            negative,
            integer_part,
            digits,
            next_digits,
        }) => (true, negative, BigInt(integer_part), digits, next_digits),
    })
}

// Contract version 4: constants and transcendental functions
// (ceexp.compute.constants, ceexp.compute.transcendentals)

/// Enclosure of pi at precision `bits`.
#[pyfunction]
#[pyo3(signature = (bits, /))]
fn pi_interval(py: Python<'_>, bits: i64) -> PyResult<PyBinInterval> {
    run(py, bits.unsigned_abs(), || constants::pi_interval(bits))
        .map(PyBinInterval)
        .map_err(to_py_err)
}

/// Enclosure of Euler's number e at precision `bits`.
#[pyfunction]
#[pyo3(signature = (bits, /))]
fn e_interval(py: Python<'_>, bits: i64) -> PyResult<PyBinInterval> {
    run(py, bits.unsigned_abs(), || constants::e_interval(bits))
        .map(PyBinInterval)
        .map_err(to_py_err)
}

/// Enclosure of ln 2 at precision `bits`.
#[pyfunction]
#[pyo3(signature = (bits, /))]
fn ln2_interval(py: Python<'_>, bits: i64) -> PyResult<PyBinInterval> {
    run(py, bits.unsigned_abs(), || constants::ln2_interval(bits))
        .map(PyBinInterval)
        .map_err(to_py_err)
}

/// Optimal enclosure of `exp(x)` at precision `bits`.
#[pyfunction]
#[pyo3(signature = (x, bits, /))]
fn exp_interval(py: Python<'_>, x: PyBinInterval, bits: i64) -> PyResult<PyBinInterval> {
    // `exp(x)` has fewer than `2 |x|` bits before the point.
    let size = x.size(bits).saturating_add(x.bound().saturating_mul(2));
    run(py, size, || constants::exp_interval(&x.0, bits))
        .map(PyBinInterval)
        .map_err(to_py_err)
}

/// Optimal enclosure of `ln(x)` at precision `bits`, for `x > 0`.
#[pyfunction]
#[pyo3(signature = (x, bits, /))]
fn ln_interval(py: Python<'_>, x: PyBinInterval, bits: i64) -> PyResult<PyBinInterval> {
    run(py, x.size(bits), || {
        transcendentals::ln_interval(&x.0, bits)
    })
    .map(PyBinInterval)
    .map_err(to_py_err)
}

/// Optimal enclosure of `atan(x)` at precision `bits`.
#[pyfunction]
#[pyo3(signature = (x, bits, /))]
fn atan_interval(py: Python<'_>, x: PyBinInterval, bits: i64) -> PyResult<PyBinInterval> {
    run(py, x.size(bits), || {
        transcendentals::atan_interval(&x.0, bits)
    })
    .map(PyBinInterval)
    .map_err(to_py_err)
}

/// Optimal enclosures of `(sin x, cos x)` at precision `bits`.
#[pyfunction]
#[pyo3(signature = (x, bits, /))]
fn sin_cos_interval(
    py: Python<'_>,
    x: PyBinInterval,
    bits: i64,
) -> PyResult<(PyBinInterval, PyBinInterval)> {
    run(py, x.size(bits), || {
        transcendentals::sin_cos_interval(&x.0, bits)
    })
    .map(|(s, c)| (PyBinInterval(s), PyBinInterval(c)))
    .map_err(to_py_err)
}

/// Optimal enclosure of `tan(x)` at precision `bits`; `ZeroDivisionError` if `x` holds a pole.
#[pyfunction]
#[pyo3(signature = (x, bits, /))]
fn tan_interval(py: Python<'_>, x: PyBinInterval, bits: i64) -> PyResult<PyBinInterval> {
    run(py, x.size(bits), || {
        transcendentals::tan_interval(&x.0, bits)
    })
    .map(PyBinInterval)
    .map_err(to_py_err)
}

/// Optimal enclosure of `x^y` at precision `bits`, for `x > 0`.
#[pyfunction]
#[pyo3(signature = (x, y, bits, /))]
fn pow_real_interval(
    py: Python<'_>,
    x: PyBinInterval,
    y: PyBinInterval,
    bits: i64,
) -> PyResult<PyBinInterval> {
    // `x^y` has at most `|y log2(x)|` bits before the point, and `|log2(x)| <= x.size(0)`.
    let size = x.size(bits).max(y.size(bits)).saturating_mul(y.bound());
    run(py, size, || {
        transcendentals::pow_real_interval(&x.0, &y.0, bits)
    })
    .map(PyBinInterval)
    .map_err(to_py_err)
}

// Contract version 5: certified expansions (ceexp.expansions, ceexp.oppenheim)

fn terms_list(terms: Vec<Int>) -> Vec<BigInt> {
    terms.into_iter().map(BigInt).collect()
}

/// Engel (`"engel"`), Pierce (`"pierce"`) or Lüroth (`"luroth"`) terms shared by every
/// point of `[lo/d, hi/d]`, as `ceexp.expansions._certify_rec`.
#[pyfunction]
#[pyo3(signature = (mode, lo, hi, d, max_terms, base_bits, /))]
fn certify_rec(
    py: Python<'_>,
    mode: &str,
    lo: BigInt,
    hi: BigInt,
    d: BigInt,
    max_terms: Option<usize>,
    base_bits: u64,
) -> PyResult<Vec<BigInt>> {
    let mode = match mode {
        "engel" => Expansion::Engel,
        "pierce" => Expansion::Pierce,
        "luroth" => Expansion::Luroth,
        _ => {
            return Err(PyValueError::new_err(
                "mode must be engel, pierce or luroth",
            ));
        }
    };
    py.detach(|| expansions::certify_rec(mode, &lo.0, &hi.0, &d.0, max_terms, base_bits))
        .map(terms_list)
        .map_err(to_py_err)
}

/// Continued-fraction quotients shared by every point of `[lo_n/lo_d, hi_n/hi_d]`, as
/// `ceexp.expansions._certify_rec_cf`.
#[pyfunction]
#[pyo3(signature = (lo_n, lo_d, hi_n, hi_d, max_terms, base_bits, /))]
fn certify_rec_cf(
    py: Python<'_>,
    lo_n: BigInt,
    lo_d: BigInt,
    hi_n: BigInt,
    hi_d: BigInt,
    max_terms: Option<usize>,
    base_bits: Option<u64>,
) -> PyResult<Vec<BigInt>> {
    py.detach(|| {
        expansions::certify_rec_cf(&lo_n.0, &lo_d.0, &hi_n.0, &hi_d.0, max_terms, base_bits)
    })
    .map(terms_list)
    .map_err(to_py_err)
}

/// Greedy Egyptian terms shared by every point of `[lo/d, hi/d]`, as
/// `ceexp.expansions._certify_greedy_interval`.
#[pyfunction]
#[pyo3(signature = (lo, hi, d, max_terms, /))]
fn certify_greedy_interval(
    py: Python<'_>,
    lo: BigInt,
    hi: BigInt,
    d: BigInt,
    max_terms: Option<usize>,
) -> PyResult<Vec<BigInt>> {
    py.detach(|| expansions::certify_greedy_interval(&lo.0, &hi.0, &d.0, max_terms))
        .map(terms_list)
        .map_err(to_py_err)
}

/// The scheme with parameters `h` and `g`, each one of `"1"`, `"a"`, `"a-1"`, `"a+1"`.
fn scheme(h: &str, g: &str, unit_term: u8) -> PyResult<Scheme> {
    let factor = |name: &str| match name {
        "1" => Ok(Factor::One),
        "a" => Ok(Factor::A),
        "a-1" => Ok(Factor::AMinusOne),
        "a+1" => Ok(Factor::APlusOne),
        _ => Err(PyValueError::new_err(
            "an Oppenheim factor must be 1, a, a-1 or a+1",
        )),
    };
    Ok(Scheme {
        h: factor(h)?,
        g: factor(g)?,
        unit_term,
    })
}

/// Exact Oppenheim expansion of `num / den` in lowest terms, as the loop of
/// `ceexp.oppenheim.oppenheim_expansion`.
#[pyfunction]
#[pyo3(signature = (num, den, max_terms, h, g, unit_term, /))]
fn oppenheim_expansion(
    py: Python<'_>,
    num: BigInt,
    den: BigInt,
    max_terms: Option<usize>,
    h: &str,
    g: &str,
    unit_term: u8,
) -> PyResult<Vec<BigInt>> {
    let scheme = scheme(h, g, unit_term)?;
    py.detach(|| oppenheim::oppenheim_expansion(&num.0, &den.0, max_terms, scheme))
        .map(terms_list)
        .map_err(to_py_err)
}

/// Common Oppenheim prefix of `[lo/den, hi/den]`, as the loop of
/// `ceexp.oppenheim.oppenheim_interval_certifier`.
#[pyfunction]
#[pyo3(signature = (lo, hi, den, max_terms, h, g, unit_term, /))]
#[allow(clippy::too_many_arguments)]
fn oppenheim_interval_certifier(
    py: Python<'_>,
    lo: BigInt,
    hi: BigInt,
    den: BigInt,
    max_terms: Option<usize>,
    h: &str,
    g: &str,
    unit_term: u8,
) -> PyResult<Vec<BigInt>> {
    let scheme = scheme(h, g, unit_term)?;
    py.detach(|| oppenheim::oppenheim_interval_certifier(&lo.0, &hi.0, &den.0, max_terms, scheme))
        .map(terms_list)
        .map_err(to_py_err)
}

// Contract version 6: residues, root chains, Laurent series and polynomials
// (ceexp.residue, ceexp.experimental.rootchains, ceexp.laurent, ceexp.algebraic)

/// Whether `n` is prime, as `ceexp.residue._is_prime_mr`: deterministic below `2^64`,
/// the Baillie–PSW test from `2^64` on.
#[pyfunction]
#[pyo3(signature = (n, /))]
fn is_probable_prime(py: Python<'_>, n: BigInt) -> PyResult<bool> {
    run(py, modular(&n.0), || residue::is_probable_prime(&n.0)).map_err(to_py_err)
}

/// The distinct prime factors of `n >= 1` in increasing order, as the set of
/// `ceexp.residue._prime_factors`.
#[pyfunction]
#[pyo3(signature = (n, /))]
fn prime_factors(py: Python<'_>, n: BigInt) -> PyResult<Vec<BigInt>> {
    py.detach(|| residue::prime_factors(&n.0))
        .map(terms_list)
        .map_err(to_py_err)
}

/// The order of `a` modulo the prime `p`, as `ceexp.residue.multiplicative_order`.
#[pyfunction]
#[pyo3(signature = (a, p, /))]
fn multiplicative_order(py: Python<'_>, a: BigInt, p: BigInt) -> PyResult<BigInt> {
    py.detach(|| residue::multiplicative_order(&a.0, &p.0))
        .map(BigInt)
        .map_err(to_py_err)
}

/// The Legendre symbol `(a / p)` for an odd prime `p`, as `ceexp.residue.legendre`.
#[pyfunction]
#[pyo3(signature = (a, p, /))]
fn legendre_symbol(py: Python<'_>, a: BigInt, p: BigInt) -> PyResult<BigInt> {
    run(py, modular(&p.0).max(a.0.bit_length()), || {
        residue::legendre(&a.0, &p.0)
    })
    .map(BigInt)
    .map_err(to_py_err)
}

/// The cumulative digit counts and the residues `base^d mod p` of the base-`base`
/// concatenation of `primes`, as the loop of `ceexp.residue.residues`.
#[pyfunction]
#[pyo3(signature = (primes, base, /))]
fn concatenation_residues(
    py: Python<'_>,
    primes: Vec<u64>,
    base: u64,
) -> PyResult<(Vec<u64>, Vec<u64>)> {
    py.detach(|| residue::concatenation_residues(&primes, base))
        .map_err(to_py_err)
}

/// The certified carries and the `float` remainders of a Model `"A"` or `"B"` root
/// chain, as the loop of `ceexp.experimental.rootchains.certified_root_chain`.
#[pyfunction]
#[pyo3(signature = (values, base, model, guard_bits, root_order, /))]
fn root_chain(
    py: Python<'_>,
    values: Ints,
    base: BigInt,
    model: &str,
    guard_bits: u64,
    root_order: u64,
) -> PyResult<(Vec<BigInt>, Vec<f64>)> {
    let model = match model {
        "A" => rootchains::Model::A,
        "B" => rootchains::Model::B,
        _ => return Err(PyValueError::new_err("model must be 'A' or 'B'")),
    };
    py.detach(|| rootchains::root_chain(&values.0, &base.0, model, guard_bits, root_order))
        .map(|(carries, remainders)| (terms_list(carries), remainders))
        .map_err(to_py_err)
}

/// The first `steps` terms of an expansion of `(a + b sqrt(d)) / c`, as
/// `ceexp.experimental.rootchains._run_quad_map`.
#[pyfunction]
#[pyo3(signature = (mode, a, b, c, d, steps, /))]
#[allow(clippy::too_many_arguments)]
fn quad_unit_map(
    py: Python<'_>,
    mode: &str,
    a: BigInt,
    b: BigInt,
    c: BigInt,
    d: BigInt,
    steps: i64,
) -> PyResult<Vec<BigInt>> {
    let mode = match mode {
        "continued_fraction" => rootchains::QuadMode::ContinuedFraction,
        "engel" => rootchains::QuadMode::Engel,
        "pierce" => rootchains::QuadMode::Pierce,
        "luroth" => rootchains::QuadMode::Luroth,
        "greedy_egyptian" => rootchains::QuadMode::GreedyEgyptian,
        _ => return Err(PyValueError::new_err("unknown expansion map")),
    };
    // Python's range() runs no step for a negative count.
    let steps = u64::try_from(steps).unwrap_or(0);
    py.detach(|| rootchains::quad_unit_map(mode, &a.0, &b.0, &c.0, &d.0, steps))
        .map(terms_list)
        .map_err(to_py_err)
}

fn rationals(values: Vec<PyRational>) -> Vec<Rational> {
    values.into_iter().map(|v| v.0).collect()
}

fn rational_list(values: Vec<Rational>) -> Vec<PyRational> {
    values.into_iter().map(PyRational).collect()
}

/// The first `max(max_len, 1)` coefficients of the reciprocal of a series, as the loop
/// of `ceexp.laurent._ls_inv`.
#[pyfunction]
#[pyo3(signature = (coeffs, max_len, /))]
fn series_inverse(
    py: Python<'_>,
    coeffs: Vec<PyRational>,
    max_len: i64,
) -> PyResult<Vec<PyRational>> {
    let coeffs = rationals(coeffs);
    // range(1, max_len) is empty for max_len <= 1.
    let max_len = usize::try_from(max_len.max(1)).map_err(|_| to_py_err(KernelError::TooLarge))?;
    py.detach(|| laurent::series_inverse(&coeffs, max_len))
        .map(rational_list)
        .map_err(to_py_err)
}

/// The truncated product of two series without its leading zeros, and their number, as
/// `ceexp.laurent._ls_mul`; the list is empty when `_ls_mul` returns `None`.
#[pyfunction]
#[pyo3(signature = (c1, c2, max_len, /))]
fn series_product(
    py: Python<'_>,
    c1: Vec<PyRational>,
    c2: Vec<PyRational>,
    max_len: i64,
) -> PyResult<(usize, Vec<PyRational>)> {
    let (c1, c2) = (rationals(c1), rationals(c2));
    py.detach(|| laurent::series_product(&c1, &c2, max_len))
        .map(|(lead, tail)| (lead, rational_list(tail)))
        .map_err(to_py_err)
}

/// The Taylor coefficients `u_1, ..., u_(n_terms)` of `num(t) / den(t)`, as
/// `ceexp.laurent._rational_series_coeffs`.
#[pyfunction]
#[pyo3(signature = (num, den, n_terms, /))]
fn rational_series(
    py: Python<'_>,
    num: Vec<PyRational>,
    den: Vec<PyRational>,
    n_terms: i64,
) -> PyResult<Vec<PyRational>> {
    let (num, den) = (rationals(num), rationals(den));
    py.detach(|| laurent::rational_series(&num, &den, n_terms))
        .map(rational_list)
        .map_err(to_py_err)
}

/// Coefficients in ascending powers, with no trailing zero (the form of
/// `IntPolynomial.coeffs`).
fn polynomial(Ints(coeffs): Ints) -> PyResult<Vec<Int>> {
    if coeffs.last().is_some_and(Int::is_zero) {
        return Err(PyValueError::new_err(
            "coefficients must not end with a zero",
        ));
    }
    Ok(coeffs)
}

/// The pseudo-remainder of `a` by `b`, as `ceexp.algebraic.IntPolynomial.pseudo_rem`.
#[pyfunction]
#[pyo3(signature = (a, b, preserve_sign, /))]
fn poly_pseudo_rem(py: Python<'_>, a: Ints, b: Ints, preserve_sign: bool) -> PyResult<Vec<BigInt>> {
    let (a, b) = (polynomial(a)?, polynomial(b)?);
    py.detach(|| algebraic::pseudo_rem(&a, &b, preserve_sign))
        .map(terms_list)
        .map_err(to_py_err)
}

/// The exact quotient `a / b` in `Z[x]`, as `ceexp.algebraic.IntPolynomial.exact_div`.
#[pyfunction]
#[pyo3(signature = (a, b, /))]
fn poly_exact_div(py: Python<'_>, a: Ints, b: Ints) -> PyResult<Vec<BigInt>> {
    let (a, b) = (polynomial(a)?, polynomial(b)?);
    py.detach(|| algebraic::exact_div(&a, &b))
        .map(terms_list)
        .map_err(to_py_err)
}

/// The content-preserving gcd of `a` and `b`, as `ceexp.algebraic.IntPolynomial.gcd`.
#[pyfunction]
#[pyo3(signature = (a, b, /))]
fn poly_gcd(py: Python<'_>, a: Ints, b: Ints) -> PyResult<Vec<BigInt>> {
    let (a, b) = (polynomial(a)?, polynomial(b)?);
    py.detach(|| algebraic::poly_gcd(&a, &b))
        .map(terms_list)
        .map_err(to_py_err)
}

/// The primitive square-free part of `p`, as
/// `ceexp.algebraic.IntPolynomial.square_free_part`.
#[pyfunction]
#[pyo3(signature = (p, /))]
fn poly_square_free_part(py: Python<'_>, p: Ints) -> PyResult<Vec<BigInt>> {
    let p = polynomial(p)?;
    py.detach(|| algebraic::square_free_part(&p))
        .map(terms_list)
        .map_err(to_py_err)
}

/// The Sturm sequence of `p`, as `ceexp.algebraic.sturm_sequence`.
#[pyfunction]
#[pyo3(signature = (p, square_free, /))]
fn sturm_sequence(py: Python<'_>, p: Ints, square_free: bool) -> PyResult<Vec<Vec<BigInt>>> {
    let p = polynomial(p)?;
    py.detach(|| algebraic::sturm_sequence(&p, square_free))
        .map(|seq| seq.into_iter().map(terms_list).collect())
        .map_err(to_py_err)
}

/// The sign variations of `seq` at the rational `x`, as
/// `ceexp.algebraic.sturm_variations_at`.
#[pyfunction]
#[pyo3(signature = (seq, x, /))]
fn sturm_variations(py: Python<'_>, seq: Vec<Ints>, x: PyRational) -> PyResult<u64> {
    let seq = seq
        .into_iter()
        .map(polynomial)
        .collect::<PyResult<Vec<_>>>()?;
    py.detach(|| algebraic::sturm_variations(&seq, x.0.numer(), x.0.denom()))
        .map_err(to_py_err)
}

/// The isolating intervals of the real roots of the square-free `p_sf` in `[a, b]`, as
/// the Sturm bisection of `ceexp.algebraic.isolate_roots`.
#[pyfunction]
#[pyo3(signature = (p_sf, a, b, /))]
fn isolate_roots(
    py: Python<'_>,
    p_sf: Ints,
    a: PyRational,
    b: PyRational,
) -> PyResult<Vec<(PyRational, PyRational)>> {
    let p_sf = polynomial(p_sf)?;
    py.detach(|| algebraic::isolate_roots(&p_sf, &a.0, &b.0))
        .map(|roots| {
            roots
                .into_iter()
                .map(|(lo, hi)| (PyRational(lo), PyRational(hi)))
                .collect()
        })
        .map_err(to_py_err)
}

/// The rational with the least denominator in `(lo, hi)`, as
/// `ceexp.algebraic._simplest_rational_between`.
#[pyfunction]
#[pyo3(signature = (lo, hi, /))]
fn simplest_rational_between(
    py: Python<'_>,
    lo: PyRational,
    hi: PyRational,
) -> PyResult<PyRational> {
    py.detach(|| algebraic::simplest_rational_between(&lo.0, &hi.0))
        .map(PyRational)
        .map_err(to_py_err)
}

/// The sign bisection of `ceexp.algebraic._bisect_loop` on `[lo, hi]`.
#[pyfunction]
#[pyo3(signature = (coeffs, lo, hi, width_target, max_steps, check_simplest, /))]
fn root_bisect(
    py: Python<'_>,
    coeffs: Ints,
    lo: PyRational,
    hi: PyRational,
    width_target: Option<PyRational>,
    max_steps: Option<i64>,
    check_simplest: bool,
) -> PyResult<(PyRational, PyRational, u64)> {
    let coeffs = polynomial(coeffs)?;
    // `steps >= max_steps` holds from the start for a negative limit.
    let max_steps = max_steps.map(|s| u64::try_from(s).unwrap_or(0));
    let width_target = width_target.map(|w| w.0);
    py.detach(|| {
        algebraic::bisect(
            &coeffs,
            &lo.0,
            &hi.0,
            width_target.as_ref(),
            max_steps,
            check_simplest,
        )
    })
    .map(|(lo, hi, steps)| (PyRational(lo), PyRational(hi), steps))
    .map_err(to_py_err)
}

// Contract version 7: Riemann zeta enclosures (ceexp.zeta)

/// `B_{2k}` as `(numerator, denominator)`, as `ceexp.zeta._bernoulli_even`.
#[pyfunction]
#[pyo3(signature = (k, /))]
fn zeta_bernoulli_even(py: Python<'_>, k: u64) -> PyResult<(BigInt, BigInt)> {
    py.detach(|| zeta::bernoulli_even(k))
        .map(|(num, den)| (BigInt(num), BigInt(den)))
        .map_err(to_py_err)
}

/// Empties the Bernoulli table that the zeta kernels share.
#[pyfunction]
fn zeta_clear_cache() {
    zeta::clear_cache();
}

/// The outward-rounded endpoints of `n^exp` at precision `prec`, as
/// `ceexp.zeta._int_pow_rational_endpoints`, written `[-]<digits>E<exponent>`; `exp` is
/// `(numerator, denominator)`.
#[pyfunction]
#[pyo3(signature = (n, exp, prec, /))]
fn zeta_power_endpoints(
    py: Python<'_>,
    n: BigInt,
    exp: PyRational,
    prec: u64,
) -> PyResult<(String, String)> {
    py.detach(|| {
        let mut dm = Decimals::new();
        zeta::power_endpoints(&mut dm, &n.0, exp.0.numer(), exp.0.denom(), prec)
    })
    .map(|(lo, hi)| (lo.to_string(), hi.to_string()))
    .map_err(to_py_err)
}

/// The direct path of `ceexp.zeta.decimal_zeta_interval` for `s > 1`, given as
/// `(numerator, denominator)`: `(True, lo, hi)`, or `(False, "", "")` when Python goes on
/// to Euler-Maclaurin.
#[pyfunction]
#[pyo3(signature = (s, digits, n_dir, prec, /))]
fn zeta_direct_path(
    py: Python<'_>,
    s: PyRational,
    digits: u64,
    n_dir: u64,
    prec: u64,
) -> PyResult<(bool, String, String)> {
    py.detach(|| {
        let mut dm = Decimals::new();
        zeta::direct_path(&mut dm, &s.0, digits, n_dir, prec)
    })
    .map(|out| match out {
        Some(iv) => (true, iv.lo.to_string(), iv.hi.to_string()),
        None => (false, String::new(), String::new()),
    })
    .map_err(to_py_err)
}

/// One Euler-Maclaurin attempt for `s = (numerator, denominator)`, as
/// `ceexp.zeta._euler_maclaurin_zeta_once`: `(0, lo, hi)`
/// for the enclosure, `(1, remainder, "")` or `(2, width, "")` when it exceeds
/// `10^-digits`, `(3, "", "")` when the series turns and `(4, "", "")` when no term
/// brackets the remainder.
#[pyfunction]
#[pyo3(signature = (s, digits, n_cut, m_limit, prec, /))]
fn zeta_euler_maclaurin(
    py: Python<'_>,
    s: PyRational,
    digits: u64,
    n_cut: u64,
    m_limit: u64,
    prec: u64,
) -> PyResult<(u8, String, String)> {
    py.detach(|| {
        let mut dm = Decimals::new();
        zeta::euler_maclaurin(&mut dm, &s.0, digits, n_cut, m_limit, prec)
    })
    .map(|out| match out {
        zeta::EmOutcome::Enclosure(iv) => (0, iv.lo.to_string(), iv.hi.to_string()),
        zeta::EmOutcome::RemainderTooLarge(r) => (1, r.to_string(), String::new()),
        zeta::EmOutcome::WidthTooLarge(w) => (2, w.to_string(), String::new()),
        zeta::EmOutcome::Turned => (3, String::new(), String::new()),
        zeta::EmOutcome::NoBracket => (4, String::new(), String::new()),
    })
    .map_err(to_py_err)
}

fn parse_decimal(text: &str) -> PyResult<Dec> {
    Dec::parse(text).ok_or_else(|| PyValueError::new_err("expected [-]<digits>E<exponent>"))
}

/// `decimal.Context(prec=prec, rounding=rounding, Emin=MIN_EMIN, Emax=MAX_EMAX).<op>` on
/// finite decimals written `[-]<digits>E<exponent>`, for the operations of `ceexp.zeta`:
/// `add`, `subtract`, `multiply`, `divide`, `plus`, `scaleb` (`b` an integer), `next_minus`,
/// `next_plus`, `ln` (`a` an integer `>= 2`), `exp` and `compare`. Unary operations ignore
/// `b`.
#[pyfunction]
#[pyo3(signature = (op, a, b, prec, rounding, /))]
fn decimal_operation(
    py: Python<'_>,
    op: &str,
    a: &str,
    b: &str,
    prec: u64,
    rounding: &str,
) -> PyResult<String> {
    let round =
        Round::from_name(rounding).ok_or_else(|| PyValueError::new_err("unknown rounding mode"))?;
    let x = parse_decimal(a)?;
    let binary = matches!(
        op,
        "add" | "subtract" | "multiply" | "divide" | "scaleb" | "compare"
    );
    let y = if binary {
        parse_decimal(b)?
    } else {
        Dec::zero()
    };
    let op = op.to_owned();
    py.detach(move || {
        let mut dm = Decimals::new();
        match op.as_str() {
            "add" => dm.add(&x, &y, prec, round),
            "subtract" => dm.sub(&x, &y, prec, round),
            "multiply" => dm.mul(&x, &y, prec, round),
            "divide" => dm.div(&x, &y, prec, round),
            "plus" => dm.plus(&x, prec, round),
            "next_minus" => dm.next_minus(&x, prec),
            "next_plus" => dm.next_plus(&x, prec),
            "exp" => dm.exp(&x, prec),
            "ln" => {
                if x.exponent() != 0 || x.is_signed() {
                    return Err(KernelError::InvalidArgument("ln expects an integer >= 2"));
                }
                dm.ln_int(x.coefficient(), prec)
            }
            "scaleb" => {
                if y.exponent() != 0 {
                    return Err(KernelError::InvalidArgument("scaleb expects an integer"));
                }
                let n = y.coefficient().to_i64().ok_or(KernelError::TooLarge)?;
                dm.scaleb(&x, if y.is_signed() { -n } else { n }, prec, round)
            }
            "compare" => {
                let order = dm.cmp(&x, &y)?;
                let v = match order {
                    core::cmp::Ordering::Less => -1i64,
                    core::cmp::Ordering::Equal => 0,
                    core::cmp::Ordering::Greater => 1,
                };
                dm.int(&Int::from(v))
            }
            _ => Err(KernelError::InvalidArgument("unknown decimal operation")),
        }
    })
    .map(|d| d.to_string())
    .map_err(to_py_err)
}

// ---------------------------------------------------------------------------
// Contract version 8: streaming generators (ceexp.generators)
// ---------------------------------------------------------------------------

use generators::{FAILED_STREAM, Fused};

/// Runs `step` on the stream behind `cell`. A stream that failed once, or whose lock a
/// panic poisoned, refuses every later call with `ValueError`.
fn step_stream<S, T>(
    cell: &Mutex<Fused<S>>,
    step: impl FnOnce(&mut S) -> Result<T, KernelError>,
) -> Result<T, KernelError> {
    cell.lock().map_err(|_| FAILED_STREAM)?.step(step)
}

/// The primes in increasing order, a batch at a time (see `prime_stream`).
#[pyclass(frozen, name = "PrimeStream", module = "ceexp_core._native")]
struct PyPrimeStream(Mutex<Fused<generators::PrimeStream>>);

#[pymethods]
impl PyPrimeStream {
    /// Up to `count` further primes, fewer only once the stream has ended.
    #[pyo3(signature = (count, /))]
    fn next_batch(&self, py: Python<'_>, count: usize) -> PyResult<Vec<u64>> {
        py.detach(|| step_stream(&self.0, |stream| stream.next_batch(count)))
            .map_err(to_py_err)
    }
}

/// The primes `p <= limit` (every prime when `limit` is None) that do not divide
/// `coprime_to` (when given), as `iter_primes` and `iter_z_inv_b_primes`.
//
// The primes coprime to b are the irreducibles of Z[1/b] (primos nicolianos, for b = 10).
#[pyfunction]
#[pyo3(signature = (limit, coprime_to, /))]
fn prime_stream(limit: Option<u64>, coprime_to: Option<u64>) -> PyResult<PyPrimeStream> {
    generators::PrimeStream::new(limit, coprime_to)
        .map(|stream| PyPrimeStream(Mutex::new(Fused::new(stream))))
        .map_err(to_py_err)
}

/// The k-almost primes in increasing order, a batch at a time (see `almost_prime_stream`).
#[pyclass(frozen, name = "AlmostPrimeStream", module = "ceexp_core._native")]
struct PyAlmostPrimeStream(Mutex<Fused<generators::AlmostPrimeStream>>);

#[pymethods]
impl PyAlmostPrimeStream {
    /// Up to `count` further terms, fewer only once the stream has ended.
    #[pyo3(signature = (count, /))]
    fn next_batch(&self, py: Python<'_>, count: usize) -> PyResult<Vec<u64>> {
        py.detach(|| step_stream(&self.0, |stream| stream.next_batch(count)))
            .map_err(to_py_err)
    }
}

/// The integers `2^k <= n <= limit` with exactly `k` prime factors counted with
/// multiplicity (`2 <= k <= 63`), coprime to `coprime_to` when given, as
/// `iter_k_almost_primes`, `iter_semiprimes` and `iter_z_inv_b_semiprimes`.
#[pyfunction]
#[pyo3(signature = (k, limit, coprime_to, /))]
fn almost_prime_stream(
    k: u32,
    limit: Option<u64>,
    coprime_to: Option<u64>,
) -> PyResult<PyAlmostPrimeStream> {
    generators::AlmostPrimeStream::new(k, limit, coprime_to)
        .map(|stream| PyAlmostPrimeStream(Mutex::new(Fused::new(stream))))
        .map_err(to_py_err)
}

/// The strict records of a multiplicative score, one at a time (see `record_stream`).
#[pyclass(frozen, name = "RecordStream", module = "ceexp_core._native")]
struct PyRecordStream(Mutex<Fused<generators::RecordStream>>);

type RecordTuple = (BigInt, u64, Vec<u32>, Vec<u64>);

#[pymethods]
impl PyRecordStream {
    /// The next record `(value, score, exponents, primes)`, or None once the stream has
    /// ended.
    fn next_record(&self, py: Python<'_>) -> PyResult<Option<RecordTuple>> {
        py.detach(|| step_stream(&self.0, |stream| stream.next_record()))
            .map(|record| record.map(|r| (BigInt(r.value), r.score, r.exponents, r.primes)))
            .map_err(to_py_err)
    }
}

/// The strict records of `tau` (`r` None) or of `tau_r` in increasing order, as
/// `iter_hcns`, `iter_coprime_hcns` and `iter_tau_r_records`.
//
// The records of tau coprime to b are the coprime-to-b highly composite numbers
// (antiprimos decimales, for b = 10), and the records of tau_2 the highly
// semiprime-divisible numbers (antisemiprimos).
#[pyfunction]
#[pyo3(signature = (r, limit, max_exp, coprime_to, include_one, /))]
fn record_stream(
    r: Option<u32>,
    limit: Option<BigInt>,
    max_exp: Option<u32>,
    coprime_to: Option<u64>,
    include_one: bool,
) -> PyResult<PyRecordStream> {
    let score = r.map_or(generators::Score::Divisors, generators::Score::TauR);
    generators::RecordStream::new(score, limit.map(|l| l.0), max_exp, coprime_to, include_one)
        .map(|stream| PyRecordStream(Mutex::new(Fused::new(stream))))
        .map_err(to_py_err)
}

/// The terms of a linear recurrence after its initial values (see `recurrence_stream`).
#[pyclass(frozen, name = "RecurrenceStream", module = "ceexp_core._native")]
struct PyRecurrenceStream(Mutex<Fused<generators::RecurrenceStream>>);

#[pymethods]
impl PyRecurrenceStream {
    /// The next `count` terms.
    #[pyo3(signature = (count, /))]
    fn next_batch(&self, py: Python<'_>, count: usize) -> PyResult<Vec<BigInt>> {
        py.detach(|| step_stream(&self.0, |stream| stream.next_batch(count)))
            .map(|terms| terms.into_iter().map(BigInt).collect())
            .map_err(to_py_err)
    }
}

/// The terms after `init` of `a_n = sum_i coeffs[i-1] a_{n-i}`, as
/// `iter_linear_recurrence` and `iter_kbonacci`.
#[pyfunction]
#[pyo3(signature = (coeffs, init, /))]
fn recurrence_stream(coeffs: Ints, init: Ints) -> PyResult<PyRecurrenceStream> {
    generators::RecurrenceStream::new(coeffs.0, init.0)
        .map(|stream| PyRecurrenceStream(Mutex::new(Fused::new(stream))))
        .map_err(to_py_err)
}

/// The numerators `m` in `[1, base^k - 1]` irreducible in `D_k x D_k`.
//
// Irreducibles of the bounded decimal level D_k (primos nicolianos, for base 10).
#[pyfunction]
#[pyo3(signature = (k, base, /))]
fn decimal_level_irreducibles(py: Python<'_>, k: u32, base: u64) -> PyResult<Vec<u64>> {
    py.detach(|| generators::decimal_level_irreducibles(k, base))
        .map_err(to_py_err)
}

/// The numerators `m` in `[1, base^k - 1]` that no product of `D_i x D_(k-i)` reaches.
#[pyfunction]
#[pyo3(signature = (k, base, /))]
fn decimal_cross_level_uncovered(py: Python<'_>, k: u32, base: u64) -> PyResult<Vec<u64>> {
    py.detach(|| generators::decimal_cross_level_uncovered(k, base))
        .map_err(to_py_err)
}

// ---------------------------------------------------------------------------
// Contract version 9: operators
// ---------------------------------------------------------------------------

/// The elements of a `list`, `tuple` or `range` (exactly those types, not subclasses),
/// read without running Python code. A range whose bounds or step pass 128 bits, or
/// whose length passes `isize::MAX`, is refused (`OverflowError`).
enum Elements<'py> {
    List(Bound<'py, PyList>),
    Tuple(Bound<'py, PyTuple>),
    Range { start: i128, step: i128, len: usize },
}

impl<'py> Elements<'py> {
    fn of(seq: &Bound<'py, PyAny>) -> PyResult<Self> {
        if let Ok(list) = seq.cast_exact::<PyList>() {
            Ok(Elements::List(list.clone()))
        } else if let Ok(tuple) = seq.cast_exact::<PyTuple>() {
            Ok(Elements::Tuple(tuple.clone()))
        } else if let Ok(range) = seq.cast_exact::<PyRange>() {
            Ok(Elements::Range {
                start: range.getattr(pyo3::intern!(seq.py(), "start"))?.extract()?,
                step: range.getattr(pyo3::intern!(seq.py(), "step"))?.extract()?,
                len: range.len()?,
            })
        } else {
            Err(PyValueError::new_err("expected a list, tuple or range"))
        }
    }

    fn len(&self) -> usize {
        match self {
            Elements::List(list) => list.len(),
            Elements::Tuple(tuple) => tuple.len(),
            Elements::Range { len, .. } => *len,
        }
    }

    /// The element at `index`, below `len()`; None for an element of a range past 128
    /// bits.
    fn item(&self, index: usize) -> Option<Item<'py>> {
        match self {
            Elements::List(list) => list.get_item(index).ok().map(Item::Object),
            Elements::Tuple(tuple) => tuple.get_item(index).ok().map(Item::Object),
            Elements::Range { start, step, .. } => i128::try_from(index)
                .ok()
                .and_then(|i| step.checked_mul(i))
                .and_then(|offset| start.checked_add(offset))
                .map(Item::Int),
        }
    }

    /// The element at `index` when it is an `int` in `[lo, 2**64 - 1]`.
    fn u64_at(&self, index: usize, lo: u64) -> Option<u64> {
        let value = match self.item(index)? {
            Item::Int(value) => u64::try_from(value).ok()?,
            Item::Object(obj) => exact_int(&obj)?.extract::<u64>().ok()?,
        };
        (value >= lo).then_some(value)
    }

    /// `a % m` if `m > 1` and `a` otherwise, for the element `m` at `index`, when it is an
    /// `int`: the terms of `hex_combine`. An `m` outside `[0, 2**64 - 1]` is negative,
    /// or above `a`, so the term is `a`.
    fn reduce_at(&self, index: usize, a: u64) -> Option<u64> {
        let m = match self.item(index)? {
            Item::Int(value) => u64::try_from(value).ok(),
            Item::Object(obj) => exact_int(&obj)?.extract::<u64>().ok(),
        };
        Some(match m {
            Some(m) if m > 1 => a % m,
            _ => a,
        })
    }

    /// Where the element at `index` lies when it is an `int`, for `detect_patterns`,
    /// which skips the elements below 1; None for an element that is not an `int`.
    fn radicand_at(&self, index: usize) -> PyResult<Option<Radicand>> {
        Ok(match self.item(index) {
            None => None,
            Some(Item::Int(value)) if value < 1 => Some(Radicand::BelowOne),
            Some(Item::Int(value)) => {
                Some(u64::try_from(value).map_or(Radicand::Above, Radicand::Value))
            }
            Some(Item::Object(obj)) => match exact_int(&obj) {
                None => None,
                // An i64 first: the 128-bit conversion is slow under the stable ABI.
                Some(int) => Some(match int.extract::<i64>() {
                    Ok(value) if value < 1 => Radicand::BelowOne,
                    Ok(value) => Radicand::Value(value.unsigned_abs()),
                    Err(_) => match int.extract::<u64>() {
                        Ok(value) => Radicand::Value(value),
                        Err(_) if int.lt(0)? => Radicand::BelowOne,
                        Err(_) => Radicand::Above,
                    },
                }),
            },
        })
    }
}

/// An element of [`Elements`].
enum Item<'py> {
    /// An element of a list or tuple.
    Object(Bound<'py, PyAny>),
    /// An element of a range.
    Int(i128),
}

/// Where an `int` element lies for the radicals of `detect_patterns`.
enum Radicand {
    /// Below 1: `detect_patterns` skips it.
    BelowOne,
    /// In `[1, 2**64 - 1]`.
    Value(u64),
    /// Past `2**64 - 1`: the Python code computes its radical.
    Above,
}

/// `obj` when it is an `int`, not an instance of a subclass such as `bool`.
fn exact_int<'a, 'py>(obj: &'a Bound<'py, PyAny>) -> Option<&'a Bound<'py, PyAny>> {
    obj.is_exact_instance_of::<PyInt>().then_some(obj)
}

/// The elements of `elements` from `start` up to `end`, stopping before the first one
/// that is not an `int` in `[lo, 2**64 - 1]`; and whether it stopped there.
fn read_u64s(
    elements: &Elements<'_>,
    start: usize,
    end: usize,
    lo: u64,
) -> PyResult<(Vec<u64>, bool)> {
    let end = end.min(elements.len());
    let mut out = Vec::new();
    out.try_reserve(end.saturating_sub(start))
        .map_err(|_| to_py_err(KernelError::Alloc))?;
    for index in start..end {
        match elements.u64_at(index, lo) {
            Some(value) => out.push(value),
            None => return Ok((out, true)),
        }
    }
    Ok((out, false))
}

/// `rad(n)` for the elements `n` of the list, tuple or range `seq` from index `start` on,
/// at most `count` of them, on the rayon thread pool for long windows. Stops before the
/// first element that is not an `int` in `[1, 2**64 - 1]`.
#[pyfunction]
#[pyo3(signature = (seq, start, count, /))]
fn rad_window(
    py: Python<'_>,
    seq: &Bound<'_, PyAny>,
    start: usize,
    count: usize,
) -> PyResult<Vec<u64>> {
    let (ns, _) = read_u64s(&Elements::of(seq)?, start, start.saturating_add(count), 1)?;
    py.detach(|| operators::rad_batch(&ns)).map_err(to_py_err)
}

/// `rad(a * b)` for the pairs of elements of `seq_a` and `seq_b` from index `start` on,
/// at most `count` of them. Stops before the first pair with an element that is not an
/// `int` in `[1, 2**64 - 1]`.
#[pyfunction]
#[pyo3(signature = (seq_a, seq_b, start, count, /))]
fn rad_lcm_window(
    py: Python<'_>,
    seq_a: &Bound<'_, PyAny>,
    seq_b: &Bound<'_, PyAny>,
    start: usize,
    count: usize,
) -> PyResult<Vec<u128>> {
    let (a, b) = (Elements::of(seq_a)?, Elements::of(seq_b)?);
    let (xs, _) = read_u64s(&a, start, start.saturating_add(count), 1)?;
    let (ys, _) = read_u64s(&b, start, start + xs.len(), 1)?;
    py.detach(|| operators::rad_lcm_batch(&xs[..ys.len()], &ys))
        .map_err(to_py_err)
}

// The modular power residue operator f_b(n) = b^n mod n (Operador Nicoliano (de
// residuo modular)).

/// `base**n % n` for the elements `n` of `seq` from index `start` on, at most `count` of
/// them. Stops before the first element that is not an `int` in `[1, 2**64 - 1]`.
#[pyfunction]
#[pyo3(signature = (seq, start, count, base, /))]
fn power_residue_window(
    py: Python<'_>,
    seq: &Bound<'_, PyAny>,
    start: usize,
    count: usize,
    base: u64,
) -> PyResult<Vec<u64>> {
    let (ns, _) = read_u64s(&Elements::of(seq)?, start, start.saturating_add(count), 1)?;
    py.detach(|| operators::power_residue_batch(&ns, base))
        .map_err(to_py_err)
}

/// The radical of `n >= 1`, the product of its distinct prime factors.
#[pyfunction]
#[pyo3(signature = (n, /))]
fn rad(py: Python<'_>, n: u64) -> PyResult<u64> {
    run(py, factored(n), || operators::rad(n)).map_err(to_py_err)
}

/// `rad(a * b)` for `a, b >= 1`, as `lcm(rad(a), rad(b))`.
#[pyfunction]
#[pyo3(signature = (a, b, /))]
fn rad_lcm(py: Python<'_>, a: u64, b: u64) -> PyResult<u128> {
    run(py, factored(a.max(b)), || operators::rad_lcm(a, b)).map_err(to_py_err)
}

/// `base**n % n` for `n >= 1`.
#[pyfunction]
#[pyo3(signature = (n, base, /))]
fn power_residue(py: Python<'_>, n: u64, base: u64) -> PyResult<u64> {
    run(py, 0, || operators::power_residue(n, base)).map_err(to_py_err)
}

/// The digits of the integer `n >= 0` in `base` (2 to 36), letters in upper case.
#[pyfunction]
#[pyo3(signature = (n, base, /))]
fn format_in_base(py: Python<'_>, n: BigInt, base: u8) -> PyResult<String> {
    if n.0.is_negative() {
        return Err(PyValueError::new_err("n must be non-negative"));
    }
    run(py, n.0.bit_length(), || match n.0.to_u64() {
        Some(small) => operators::format_in_base(small, u64::from(base)),
        None => n.0.to_radix_upper(base).ok_or(KernelError::InvalidArgument(
            "base must be between 2 and 36",
        )),
    })
    .map_err(to_py_err)
}

// The positional zero-padding operators M1, M2 and CrossPad (estiramiento).

/// The zeros before each term of a padded concatenation after the first.
enum Gaps {
    /// The same count before every term (`concat_digits`, `pad_const`).
    Const(u64),
    /// `start + (j - 2) * step` zeros before term `j` (`pad_linear`).
    Linear(u64, u64),
    /// The elements of a sequence, capped at `cap`, and whether the sequence stopped at
    /// an element that is not an `int` in `[0, 2**64 - 1]` (`cross_pad`, `hex_combine`).
    Seq {
        zeros: Vec<u64>,
        stopped: bool,
        cap: Option<u64>,
    },
}

impl Gaps {
    /// The zeros before term `j >= 2`, None once the sequence has run out.
    fn before(&self, j: u64) -> Result<Option<u64>, KernelError> {
        match self {
            Gaps::Const(count) => Ok(Some(*count)),
            Gaps::Linear(start, step) => operators::linear_zeros(*start, *step, j).map(Some),
            Gaps::Seq {
                zeros,
                stopped,
                cap,
            } => match usize::try_from(j - 2).ok().and_then(|i| zeros.get(i)) {
                Some(&count) => Ok(Some(cap.map_or(count, |c| count.min(c)))),
                None if *stopped => Err(operators::UNSUPPORTED),
                None => Ok(None),
            },
        }
    }
}

/// How many leading elements a padded concatenation of a sequence of length `len` can
/// read: one past `max_terms`, and one past `max_digits`, as every term has a digit.
fn terms_read(len: usize, max_terms: Option<u64>, max_digits: Option<u64>) -> usize {
    let bound = |limit: Option<u64>| {
        limit.map_or(usize::MAX, |m| {
            usize::try_from(m.saturating_add(1)).unwrap_or(usize::MAX)
        })
    };
    len.min(bound(max_terms)).min(bound(max_digits))
}

/// The arguments of a padded concatenation after its terms and zeros.
struct Cut {
    max_terms: Option<u64>,
    max_digits: Option<u64>,
    base: u64,
}

/// The digits of `values` padded by `gaps` and cut by `cut`. `stopped` says that the
/// terms stopped at an element the kernels do not take, which fails the call when it is
/// reached, or, with `strict`, as soon as the loop reads it.
fn padded(
    py: Python<'_>,
    values: Vec<u64>,
    stopped: bool,
    strict: bool,
    gaps: Gaps,
    cut: Cut,
) -> PyResult<String> {
    py.detach(move || {
        let read_unsupported = Cell::new(false);
        let tail = std::iter::once_with(|| {
            read_unsupported.set(true);
            Err(operators::UNSUPPORTED)
        })
        .take(usize::from(stopped));
        let terms = values.into_iter().map(Ok).chain(tail);
        let digits = operators::pad_digits(
            terms,
            |j| gaps.before(j),
            cut.max_terms,
            cut.max_digits,
            cut.base,
        )?;
        if strict && read_unsupported.get() {
            return Err(operators::UNSUPPORTED);
        }
        Ok(digits)
    })
    .map_err(to_py_err)
}

/// The digits of `concat_digits` (`zeros` = 0) and `pad_const` on the list, tuple or
/// range `seq`.
#[pyfunction]
#[pyo3(signature = (seq, zeros, max_terms, max_digits, base, /))]
fn pad_const_digits(
    py: Python<'_>,
    seq: &Bound<'_, PyAny>,
    zeros: u64,
    max_terms: Option<u64>,
    max_digits: Option<u64>,
    base: u64,
) -> PyResult<String> {
    let elements = Elements::of(seq)?;
    let end = terms_read(elements.len(), max_terms, max_digits);
    let (values, stopped) = read_u64s(&elements, 0, end, 0)?;
    let cut = Cut {
        max_terms,
        max_digits,
        base,
    };
    padded(py, values, stopped, false, Gaps::Const(zeros), cut)
}

/// The digits of `pad_linear` on the list, tuple or range `seq`.
#[pyfunction]
#[pyo3(signature = (seq, start_zeros, step, max_terms, max_digits, base, /))]
fn pad_linear_digits(
    py: Python<'_>,
    seq: &Bound<'_, PyAny>,
    start_zeros: u64,
    step: u64,
    max_terms: Option<u64>,
    max_digits: Option<u64>,
    base: u64,
) -> PyResult<String> {
    let elements = Elements::of(seq)?;
    let end = terms_read(elements.len(), max_terms, max_digits);
    let (values, stopped) = read_u64s(&elements, 0, end, 0)?;
    let cut = Cut {
        max_terms,
        max_digits,
        base,
    };
    padded(
        py,
        values,
        stopped,
        false,
        Gaps::Linear(start_zeros, step),
        cut,
    )
}

/// The zeros of `cross_pad` and `hex_combine` for the first `terms` terms.
fn gap_sequence(zeros_seq: &Bound<'_, PyAny>, terms: usize, cap: Option<u64>) -> PyResult<Gaps> {
    let (zeros, stopped) = read_u64s(&Elements::of(zeros_seq)?, 0, terms.saturating_sub(1), 0)?;
    Ok(Gaps::Seq {
        zeros,
        stopped,
        cap,
    })
}

/// The digits of `cross_pad` on the lists, tuples or ranges `values` and `zeros_seq`.
#[pyfunction]
#[pyo3(signature = (values, zeros_seq, max_terms, max_digits, cap_zeros, base, /))]
fn cross_pad_digits(
    py: Python<'_>,
    values: &Bound<'_, PyAny>,
    zeros_seq: &Bound<'_, PyAny>,
    max_terms: Option<u64>,
    max_digits: Option<u64>,
    cap_zeros: Option<u64>,
    base: u64,
) -> PyResult<String> {
    let elements = Elements::of(values)?;
    let end = terms_read(elements.len(), max_terms, max_digits);
    let (terms, stopped) = read_u64s(&elements, 0, end, 0)?;
    let gaps = gap_sequence(zeros_seq, end, cap_zeros)?;
    let cut = Cut {
        max_terms,
        max_digits,
        base,
    };
    padded(py, terms, stopped, false, gaps, cut)
}

/// The digits of `hex_combine` on the lists, tuples or ranges `values`, `zeros_seq` and
/// `mod_seq`. Python reduces each term as it reads it, so the call fails as soon as the
/// loop reads a term the kernels do not take.
#[pyfunction]
#[pyo3(signature = (values, zeros_seq, mod_seq, max_terms, max_digits, cap_zeros, base, /))]
#[allow(clippy::too_many_arguments)]
fn hex_combine_digits(
    py: Python<'_>,
    values: &Bound<'_, PyAny>,
    zeros_seq: &Bound<'_, PyAny>,
    mod_seq: &Bound<'_, PyAny>,
    max_terms: Option<u64>,
    max_digits: Option<u64>,
    cap_zeros: Option<u64>,
    base: u64,
) -> PyResult<String> {
    let (a, m) = (Elements::of(values)?, Elements::of(mod_seq)?);
    let end = terms_read(a.len().min(m.len()), max_terms, max_digits);
    let mut terms = Vec::new();
    terms
        .try_reserve(end)
        .map_err(|_| to_py_err(KernelError::Alloc))?;
    let mut stopped = false;
    for index in 0..end {
        match a.u64_at(index, 0).and_then(|x| m.reduce_at(index, x)) {
            Some(term) => terms.push(term),
            None => {
                stopped = true;
                break;
            }
        }
    }
    let gaps = gap_sequence(zeros_seq, end, cap_zeros)?;
    let cut = Cut {
        max_terms,
        max_digits,
        base,
    };
    padded(py, terms, stopped, true, gaps, cut)
}

/// The digits of `staircase_digits` on the list, tuple or range `seq`.
#[pyfunction]
#[pyo3(signature = (seq, terms, base, /))]
fn staircase_digits(
    py: Python<'_>,
    seq: &Bound<'_, PyAny>,
    terms: u64,
    base: u64,
) -> PyResult<String> {
    let elements = Elements::of(seq)?;
    let end = usize::try_from(terms).unwrap_or(usize::MAX);
    let (values, stopped) = read_u64s(&elements, 0, end, 1)?;
    py.detach(move || {
        let tail = std::iter::once(Err(operators::UNSUPPORTED)).take(usize::from(stopped));
        operators::staircase_digits(values.into_iter().map(Ok).chain(tail), terms, base)
    })
    .map_err(to_py_err)
}

// The carry-free radical embedding Phi_b(n) (escala de Copeland–Erdős radical).

/// The digits of `radical_embed_digits(n, base=base, min_primes=min_primes)`.
#[pyfunction]
#[pyo3(signature = (n, base, min_primes, /))]
fn radical_embed_digits(py: Python<'_>, n: u64, base: u64, min_primes: u64) -> PyResult<String> {
    py.detach(|| operators::radical_embed_digits(n, base, min_primes))
        .map_err(to_py_err)
}

// ---------------------------------------------------------------------------
// Contract version 10: analyzers
// ---------------------------------------------------------------------------

/// The radicals of `detect_patterns` over the elements of the list, tuple or range
/// `seq` from index `start` on, at most `count` of them: `rad(n)` for each `int` `n` in
/// `[1, 2**64 - 1]`, nothing for an `int` below 1. Stops before the first element that
/// is not an `int`, or is an `int` past `2**64 - 1`, and returns the radicals with the
/// number of elements read; long windows run on the rayon thread pool.
#[pyfunction]
#[pyo3(signature = (seq, start, count, /))]
fn pattern_radicals(
    py: Python<'_>,
    seq: &Bound<'_, PyAny>,
    start: usize,
    count: usize,
) -> PyResult<(Vec<u64>, usize)> {
    let elements = Elements::of(seq)?;
    let end = start.saturating_add(count).min(elements.len());
    let mut values = Vec::new();
    values
        .try_reserve(end.saturating_sub(start))
        .map_err(|_| to_py_err(KernelError::Alloc))?;
    let mut index = start;
    while index < end {
        match elements.radicand_at(index)? {
            Some(Radicand::BelowOne) => {}
            Some(Radicand::Value(n)) => values.push(n),
            Some(Radicand::Above) | None => break,
        }
        index += 1;
    }
    let radicals = py
        .detach(|| operators::rad_batch(&values))
        .map_err(to_py_err)?;
    Ok((radicals, index.saturating_sub(start)))
}

// The modular power residue operator f_b(n) = b^n mod n (Operador Nicoliano (de
// residuo modular)).

/// `(extinctions, fermat_fixed, num, den)` of `analyze_modular_thermometer(seq,
/// base=base)`: over the elements `n` of the list, tuple or range `seq`, the number of
/// `n` with `base**n % n == 0`, the number with `base**n % n == base % n`, and the
/// unreduced numerator and denominator of the sum of `(base**n % n) / n` over the
/// others. Refuses a sequence with an element that is not an `int` in
/// `[1, 2**64 - 1]`.
#[pyfunction]
#[pyo3(signature = (seq, base, /))]
fn modular_thermometer(
    py: Python<'_>,
    seq: &Bound<'_, PyAny>,
    base: u64,
) -> PyResult<(u64, u64, BigInt, BigInt)> {
    let elements = Elements::of(seq)?;
    let (ns, stopped) = read_u64s(&elements, 0, elements.len(), 1)?;
    if stopped {
        return Err(to_py_err(operators::UNSUPPORTED));
    }
    let stats = py
        .detach(|| analyzers::modular_thermometer(&ns, base))
        .map_err(to_py_err)?;
    Ok((
        stats.extinctions,
        stats.fermat_fixed,
        BigInt(stats.num),
        BigInt(stats.den),
    ))
}

// ---------------------------------------------------------------------------
// Contract version 11: buffers
// ---------------------------------------------------------------------------

/// All primes `p <= limit`, in increasing order, as a `bytearray` of `u64` in the native
/// byte order, 8 bytes per prime, which `memoryview(...).cast("Q")` reads without a copy:
/// no `int` per prime, and no list. The `bytearray` takes the Rosser–Schoenfeld bound on
/// the number of primes, the kernel writes the primes into it, and it shrinks to them.
#[pyfunction]
#[pyo3(signature = (limit, /))]
fn primes_up_to_bytes(py: Python<'_>, limit: u64) -> PyResult<Bound<'_, PyByteArray>> {
    let len = sieve::prime_count_bound(limit.max(2))
        .checked_mul(8)
        .ok_or_else(|| to_py_err(KernelError::Alloc))?;
    let mut count = 0;
    let array = PyByteArray::new_with(py, len, |bytes| {
        count = py
            .detach(|| sieve::primes_up_to_ne_bytes(limit, bytes))
            .map_err(to_py_err)?;
        Ok(())
    })?;
    array.resize(8 * count)?;
    Ok(array)
}

// ---------------------------------------------------------------------------
// Contract version 12: certificates
// ---------------------------------------------------------------------------

/// Terms of at most this many bits (633 digits) are written by Python's `str`: below
/// every digit limit of `int` (never below 640), and faster than a crossing into the
/// engine.
const STR_BITS: u64 = 2_100;

/// How `push_term` reads a term: as the one before it, since runs of terms keep their
/// size, and a failed conversion costs a Python exception.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Size {
    /// An `i64` extraction first.
    Small,
    /// The float value first: rounded to nearest, below `9e18` the term is inside `i64`,
    /// and below `1e300` it has at most 300 digits; past `2**1024` it fails.
    Wide,
    /// The bit length first, with no conversion that could fail.
    Huge,
}

/// Appends one term to the text of `terms_ascii`, and sets `size` for the next one:
/// false when the term is not exactly an `int`.
fn push_term(
    out: &mut Vec<u8>,
    term: &Bound<'_, PyAny>,
    (max_bits, large): (u64, &Bound<'_, PyAny>),
    size: &mut Size,
) -> PyResult<bool> {
    if !term.is_exact_instance_of::<PyInt>() {
        return Ok(false);
    }
    if *size == Size::Small {
        if let Ok(small) = term.extract::<i64>() {
            digits::push_decimal_i64(out, small);
            return Ok(true);
        }
        *size = Size::Wide;
    }
    if *size == Size::Wide {
        match term.extract::<f64>() {
            Ok(x) if x.abs() < 9e18 => {
                *size = Size::Small;
                digits::push_decimal_i64(out, term.extract::<i64>()?);
                return Ok(true);
            }
            Ok(x) if x.abs() < 1e300 => {
                out.extend_from_slice(term.str()?.to_str()?.as_bytes());
                return Ok(true);
            }
            _ => *size = Size::Huge,
        }
    }
    let bits: u64 = term
        .call_method0(pyo3::intern!(term.py(), "bit_length"))?
        .extract()?;
    if bits < 64 {
        *size = Size::Small;
        digits::push_decimal_i64(out, term.extract::<i64>()?);
        return Ok(true);
    }
    if bits < 997 {
        *size = Size::Wide; // below 2**996 < 1e300
    }
    if bits <= STR_BITS {
        out.extend_from_slice(term.str()?.to_str()?.as_bytes());
    } else if bits > max_bits {
        let text = large.call1((term,))?;
        out.extend_from_slice(text.cast::<PyString>()?.to_str()?.as_bytes());
    } else {
        out.extend_from_slice(
            large_int(term.cast::<PyInt>()?, bits)?
                .to_decimal()
                .as_bytes(),
        );
    }
    Ok(true)
}

/// The text of `terms_ascii` for the `len` terms that `get` reads.
fn write_terms<'py>(
    len: usize,
    get: impl Fn(usize) -> PyResult<Bound<'py, PyAny>>,
    start: usize,
    stop: usize,
    large: (u64, &Bound<'py, PyAny>),
) -> PyResult<Option<Vec<u8>>> {
    let stop = stop.min(len);
    let mut out = Vec::with_capacity(3 * stop.saturating_sub(start));
    let mut size = Size::Small;
    for i in start..stop {
        if i > start {
            out.push(b',');
        }
        if !push_term(&mut out, &get(i)?, large, &mut size)? {
            return Ok(None);
        }
    }
    Ok(Some(out))
}

/// The terms `terms[start:stop]` of a certificate, `terms` a tuple or list, in decimal
/// ASCII joined by commas, each as `str(int)` writes it: the text that
/// `_compute_terms_sha256` hands to `hashlib`, with no Python string per term.
/// `large(term)` writes the terms with more than `STR_BITS` and `max_bits` bits (`max_bits`
/// at most `MAX_BITS`), and must return their decimal `str`. `None` when a term is not
/// exactly an `int` (a `bool` or a subclass, whose `str` may differ from that of its
/// value): `ceexp` then joins the terms in Python.
#[pyfunction]
#[pyo3(signature = (terms, start, stop, max_bits, large, /))]
fn terms_ascii<'py>(
    py: Python<'py>,
    terms: &Bound<'py, PyAny>,
    start: usize,
    stop: usize,
    max_bits: u64,
    large: &Bound<'py, PyAny>,
) -> PyResult<Option<Bound<'py, PyBytes>>> {
    let large = (max_bits.min(MAX_BITS), large);
    let written = if let Ok(tuple) = terms.cast::<PyTuple>() {
        write_terms(tuple.len(), |i| tuple.get_item(i), start, stop, large)?
    } else {
        let list = terms.cast::<PyList>()?;
        write_terms(list.len(), |i| list.get_item(i), start, stop, large)?
    };
    Ok(written.map(|out| PyBytes::new(py, &out)))
}

// ---------------------------------------------------------------------------
// Contract version 13: the term codecs of .ceexp v3 containers
// ---------------------------------------------------------------------------

/// The terms that `decode_ceexp_terms` decodes at a time with the GIL released, before it
/// appends them to its list: 2 MiB of `Int` (32 bytes each), whatever the length of the
/// body.
const DECODE_RUN: usize = 1 << 16;

/// A term of `encode_ceexp_terms`, or `None` when it is not exactly an `int`. `small` is that
/// of `read_int`: runs of large terms (Engel, Pierce) cost no failed `i64` conversion.
fn read_term(term: &Bound<'_, PyAny>, small: &mut bool) -> PyResult<Option<Int>> {
    if !term.is_exact_instance_of::<PyInt>() {
        return Ok(None);
    }
    read_int(term, small).map(Some)
}

/// Writes the `len` terms that `get` reads into `encoder`: false when a term is not
/// exactly an `int`.
fn encode_run<'py>(
    encoder: &mut codec::TermEncoder,
    len: usize,
    get: impl Fn(usize) -> PyResult<Bound<'py, PyAny>>,
) -> PyResult<bool> {
    let mut small = true;
    for i in 0..len {
        let Some(term) = read_term(&get(i)?, &mut small)? else {
            return Ok(false);
        };
        encoder.push(&term).map_err(to_py_err)?;
    }
    Ok(true)
}

/// The body of a `.ceexp` v3 container for `terms`, a tuple or list, in `codec`
/// (`elias_gamma_luroth`, `elias_gamma_cf` or `varlen_zigzag`): the bytes that
/// `ceexp.certificate._encode_ceexp_terms` writes. The terms are read one at a time and
/// written as they are read, with the GIL held: no `Vec<Int>` of them. `None` when a term
/// is not exactly an `int` (a `bool` or a subclass): `ceexp` then encodes in Python.
/// `ValueError` for an unknown codec or a term outside its domain, `MemoryError` for a
/// term past `MAX_BITS`.
#[pyfunction]
#[pyo3(signature = (terms, codec, /))]
fn encode_ceexp_terms<'py>(
    py: Python<'py>,
    terms: &Bound<'py, PyAny>,
    codec: &str,
) -> PyResult<Option<Bound<'py, PyBytes>>> {
    let mut encoder = codec::TermEncoder::new(Codec::parse(codec).map_err(to_py_err)?);
    let complete = if let Ok(tuple) = terms.cast::<PyTuple>() {
        encode_run(&mut encoder, tuple.len(), |i| tuple.get_item(i))?
    } else {
        let list = terms.cast::<PyList>()?;
        encode_run(&mut encoder, list.len(), |i| list.get_item(i))?
    };
    Ok(complete.then(|| PyBytes::new(py, &encoder.finish())))
}

/// The `count` terms that `body`, the body of a `.ceexp` v3 container in `codec`, holds:
/// the list of `int` that `ceexp.certificate._decode_ceexp_terms` returns. The terms are
/// decoded `DECODE_RUN` at a time with the GIL released, and each run is appended to the
/// list with the GIL held. `ValueError` for an unknown codec, or for a body that does not
/// hold exactly `count` terms in canonical form.
#[pyfunction]
#[pyo3(signature = (body, count, codec, /))]
fn decode_ceexp_terms<'py>(
    py: Python<'py>,
    body: &[u8],
    count: usize,
    codec: &str,
) -> PyResult<Bound<'py, PyList>> {
    let codec = Codec::parse(codec).map_err(to_py_err)?;
    let mut decoder = codec::TermDecoder::new(body, count, codec).map_err(to_py_err)?;
    let list = PyList::empty(py);
    let mut run = Vec::with_capacity(count.min(DECODE_RUN));
    while decoder.remaining() > 0 {
        py.detach(|| decoder.decode_into(&mut run, DECODE_RUN))
            .map_err(to_py_err)?;
        for term in run.drain(..) {
            list.append(BigInt(term))?;
        }
    }
    decoder.finish().map_err(to_py_err)?;
    Ok(list)
}

// ---------------------------------------------------------------------------
// Contract version 14: straight-line programs of balls (NLPReal.digits)
// ---------------------------------------------------------------------------

/// The least `BinInterval` at scale `2^bits` that holds the value of a straight-line program
/// of balls, each operation evaluated at `prec` bits (#443), and whether every operation is
/// conditioned (`ball_program::Program::eval_checked`); `None` when the balls cannot evaluate
/// it (a root or a logarithm of a ball that reaches zero, a quotient by a ball that holds it, a
/// value past `MAX_BITS`), where `NLPReal.digits` evaluates the expression as before 4.2.0.
/// `ops` are the operations `(code, a, b)` of `ball_program::Op::from_code` in topological
/// order, and `leaves` the rationals `(numerator, denominator)` that the code 0 names.
/// ValueError for a malformed program: an unknown code, an operand that names no earlier
/// operation, a leaf out of range or a root of degree below 2.
#[pyfunction]
fn ball_program_interval(
    py: Python<'_>,
    ops: Vec<(u8, i64, i64)>,
    leaves: Vec<PyRational>,
    prec: u64,
    bits: u64,
) -> PyResult<Option<(PyBinInterval, bool)>> {
    let ops = ops
        .into_iter()
        .map(|(code, a, b)| ball_program::Op::from_code(code, a, b))
        .collect::<Result<Vec<_>, _>>()
        .map_err(to_py_err)?;
    let leaves = leaves.into_iter().map(|r| r.0).collect();
    let program = ball_program::Program::new(ops, leaves).map_err(to_py_err)?;
    Ok(py
        .detach(|| program.eval_interval_checked(prec, bits))
        .ok()
        .map(|(iv, conditioned)| (PyBinInterval(iv), conditioned)))
}

// Diagnostics, outside the contract tables (docs/native/contract.md, Diagnostics)

/// cpu_features() -> dict: the limb kernels in use. `arch`, the CPU features that
/// `ceexp-bigint` detected (`detected`), what `CEEXP_ASM_MODE` asks for (`mode`, and
/// `ignored_mode` when it names no level), the highest level of the CPU and the build
/// (`max_level`), the level in use (`level`) and the version of each kernel (`kernels`).
/// `ceexp` never calls it, and no result depends on it.
#[pyfunction]
fn cpu_features(py: Python<'_>) -> PyResult<Bound<'_, PyDict>> {
    let report = ceexp_core::cpu_features();
    let kernels = PyDict::new(py);
    for (kernel, version) in &report.kernels {
        kernels.set_item(kernel, version)?;
    }
    let out = PyDict::new(py);
    out.set_item("arch", report.arch)?;
    out.set_item("detected", PyTuple::new(py, &report.detected)?)?;
    out.set_item("mode", report.mode)?;
    out.set_item("ignored_mode", report.ignored_mode)?;
    out.set_item("max_level", report.max_level)?;
    out.set_item("level", report.level)?;
    out.set_item("kernels", kernels)?;
    Ok(out)
}

#[pymodule]
fn _native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    // The integer engine of ceexp-bigint has no thread pool of its own: it gets that of
    // ceexp_core before any kernel runs (amendment of ADR-0015).
    ceexp_core::threads::lend_to_engine();
    m.add("CONTRACT_VERSION", CONTRACT_VERSION)?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add("MAX_BITS", MAX_BITS)?;
    m.add_function(wrap_pyfunction!(primes_up_to, m)?)?;
    m.add_function(wrap_pyfunction!(concatenation_digits, m)?)?;
    m.add_function(wrap_pyfunction!(copeland_erdos_digits, m)?)?;
    m.add_function(wrap_pyfunction!(champernowne_digits, m)?)?;
    m.add_function(wrap_pyfunction!(rshift_floor, m)?)?;
    m.add_function(wrap_pyfunction!(rshift_ceil, m)?)?;
    m.add_function(wrap_pyfunction!(div_floor, m)?)?;
    m.add_function(wrap_pyfunction!(div_ceil, m)?)?;
    m.add_function(wrap_pyfunction!(iroot_floor, m)?)?;
    m.add_function(wrap_pyfunction!(iroot_ceil, m)?)?;
    m.add_function(wrap_pyfunction!(iv_from_int, m)?)?;
    m.add_function(wrap_pyfunction!(iv_from_rational, m)?)?;
    m.add_function(wrap_pyfunction!(iv_rescale, m)?)?;
    m.add_function(wrap_pyfunction!(iv_neg, m)?)?;
    m.add_function(wrap_pyfunction!(iv_abs, m)?)?;
    m.add_function(wrap_pyfunction!(iv_add, m)?)?;
    m.add_function(wrap_pyfunction!(iv_sub, m)?)?;
    m.add_function(wrap_pyfunction!(iv_mul, m)?)?;
    m.add_function(wrap_pyfunction!(iv_div, m)?)?;
    m.add_function(wrap_pyfunction!(iv_div_pos_int, m)?)?;
    m.add_function(wrap_pyfunction!(iv_sqrt, m)?)?;
    m.add_function(wrap_pyfunction!(iv_nth_root, m)?)?;
    m.add_function(wrap_pyfunction!(iv_pow_int, m)?)?;
    m.add_function(wrap_pyfunction!(iv_to_decimal_bounds, m)?)?;
    m.add_function(wrap_pyfunction!(iv_to_decimal_rounded, m)?)?;
    m.add_function(wrap_pyfunction!(exact_from_decimal_digits, m)?)?;
    m.add_function(wrap_pyfunction!(exact_width, m)?)?;
    m.add_function(wrap_pyfunction!(exact_midpoint, m)?)?;
    m.add_function(wrap_pyfunction!(exact_contains, m)?)?;
    m.add_function(wrap_pyfunction!(exact_contains_interval, m)?)?;
    m.add_function(wrap_pyfunction!(exact_overlaps, m)?)?;
    m.add_function(wrap_pyfunction!(exact_intersect, m)?)?;
    m.add_function(wrap_pyfunction!(exact_hull, m)?)?;
    m.add_function(wrap_pyfunction!(exact_shift, m)?)?;
    m.add_function(wrap_pyfunction!(exact_reciprocal, m)?)?;
    m.add_function(wrap_pyfunction!(exact_neg, m)?)?;
    m.add_function(wrap_pyfunction!(exact_abs, m)?)?;
    m.add_function(wrap_pyfunction!(exact_add, m)?)?;
    m.add_function(wrap_pyfunction!(exact_sub, m)?)?;
    m.add_function(wrap_pyfunction!(exact_mul, m)?)?;
    m.add_function(wrap_pyfunction!(exact_div, m)?)?;
    m.add_function(wrap_pyfunction!(exact_pow, m)?)?;
    m.add_function(wrap_pyfunction!(cylinder_engel, m)?)?;
    m.add_function(wrap_pyfunction!(cylinder_pierce, m)?)?;
    m.add_function(wrap_pyfunction!(cylinder_cf, m)?)?;
    m.add_function(wrap_pyfunction!(cylinder_luroth, m)?)?;
    m.add_function(wrap_pyfunction!(predict_decimal, m)?)?;
    m.add_function(wrap_pyfunction!(pi_interval, m)?)?;
    m.add_function(wrap_pyfunction!(e_interval, m)?)?;
    m.add_function(wrap_pyfunction!(ln2_interval, m)?)?;
    m.add_function(wrap_pyfunction!(exp_interval, m)?)?;
    m.add_function(wrap_pyfunction!(ln_interval, m)?)?;
    m.add_function(wrap_pyfunction!(atan_interval, m)?)?;
    m.add_function(wrap_pyfunction!(sin_cos_interval, m)?)?;
    m.add_function(wrap_pyfunction!(tan_interval, m)?)?;
    m.add_function(wrap_pyfunction!(pow_real_interval, m)?)?;
    m.add_function(wrap_pyfunction!(certify_rec, m)?)?;
    m.add_function(wrap_pyfunction!(certify_rec_cf, m)?)?;
    m.add_function(wrap_pyfunction!(certify_greedy_interval, m)?)?;
    m.add_function(wrap_pyfunction!(oppenheim_expansion, m)?)?;
    m.add_function(wrap_pyfunction!(oppenheim_interval_certifier, m)?)?;
    m.add_function(wrap_pyfunction!(is_probable_prime, m)?)?;
    m.add_function(wrap_pyfunction!(prime_factors, m)?)?;
    m.add_function(wrap_pyfunction!(multiplicative_order, m)?)?;
    m.add_function(wrap_pyfunction!(legendre_symbol, m)?)?;
    m.add_function(wrap_pyfunction!(concatenation_residues, m)?)?;
    m.add_function(wrap_pyfunction!(root_chain, m)?)?;
    m.add_function(wrap_pyfunction!(quad_unit_map, m)?)?;
    m.add_function(wrap_pyfunction!(series_inverse, m)?)?;
    m.add_function(wrap_pyfunction!(series_product, m)?)?;
    m.add_function(wrap_pyfunction!(rational_series, m)?)?;
    m.add_function(wrap_pyfunction!(poly_pseudo_rem, m)?)?;
    m.add_function(wrap_pyfunction!(poly_exact_div, m)?)?;
    m.add_function(wrap_pyfunction!(poly_gcd, m)?)?;
    m.add_function(wrap_pyfunction!(poly_square_free_part, m)?)?;
    m.add_function(wrap_pyfunction!(sturm_sequence, m)?)?;
    m.add_function(wrap_pyfunction!(sturm_variations, m)?)?;
    m.add_function(wrap_pyfunction!(isolate_roots, m)?)?;
    m.add_function(wrap_pyfunction!(simplest_rational_between, m)?)?;
    m.add_function(wrap_pyfunction!(root_bisect, m)?)?;
    m.add_function(wrap_pyfunction!(zeta_bernoulli_even, m)?)?;
    m.add_function(wrap_pyfunction!(zeta_clear_cache, m)?)?;
    m.add_function(wrap_pyfunction!(zeta_power_endpoints, m)?)?;
    m.add_function(wrap_pyfunction!(zeta_direct_path, m)?)?;
    m.add_function(wrap_pyfunction!(zeta_euler_maclaurin, m)?)?;
    m.add_function(wrap_pyfunction!(decimal_operation, m)?)?;
    m.add_class::<PyPrimeStream>()?;
    m.add_class::<PyAlmostPrimeStream>()?;
    m.add_class::<PyRecordStream>()?;
    m.add_class::<PyRecurrenceStream>()?;
    m.add_function(wrap_pyfunction!(prime_stream, m)?)?;
    m.add_function(wrap_pyfunction!(almost_prime_stream, m)?)?;
    m.add_function(wrap_pyfunction!(record_stream, m)?)?;
    m.add_function(wrap_pyfunction!(recurrence_stream, m)?)?;
    m.add_function(wrap_pyfunction!(decimal_level_irreducibles, m)?)?;
    m.add_function(wrap_pyfunction!(decimal_cross_level_uncovered, m)?)?;
    m.add_function(wrap_pyfunction!(rad, m)?)?;
    m.add_function(wrap_pyfunction!(rad_lcm, m)?)?;
    m.add_function(wrap_pyfunction!(power_residue, m)?)?;
    m.add_function(wrap_pyfunction!(format_in_base, m)?)?;
    m.add_function(wrap_pyfunction!(rad_window, m)?)?;
    m.add_function(wrap_pyfunction!(rad_lcm_window, m)?)?;
    m.add_function(wrap_pyfunction!(power_residue_window, m)?)?;
    m.add_function(wrap_pyfunction!(pad_const_digits, m)?)?;
    m.add_function(wrap_pyfunction!(pad_linear_digits, m)?)?;
    m.add_function(wrap_pyfunction!(cross_pad_digits, m)?)?;
    m.add_function(wrap_pyfunction!(hex_combine_digits, m)?)?;
    m.add_function(wrap_pyfunction!(staircase_digits, m)?)?;
    m.add_function(wrap_pyfunction!(radical_embed_digits, m)?)?;
    m.add_function(wrap_pyfunction!(pattern_radicals, m)?)?;
    m.add_function(wrap_pyfunction!(modular_thermometer, m)?)?;
    m.add_function(wrap_pyfunction!(primes_up_to_bytes, m)?)?;
    m.add_function(wrap_pyfunction!(terms_ascii, m)?)?;
    m.add_function(wrap_pyfunction!(encode_ceexp_terms, m)?)?;
    m.add_function(wrap_pyfunction!(decode_ceexp_terms, m)?)?;
    m.add_function(wrap_pyfunction!(ball_program_interval, m)?)?;
    m.add_function(wrap_pyfunction!(cpu_features, m)?)?;
    Ok(())
}
