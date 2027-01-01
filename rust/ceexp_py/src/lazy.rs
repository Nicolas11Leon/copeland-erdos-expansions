//! `NLPReal.digits` of `ceexp` on balls (contract version 16).
//!
//! [`lazy_digits`] reads the DAG of a lazy real from its Python objects, evaluates it once as a
//! [`Program`] of balls and returns the digits. Python and this module share these attributes:
//!
//! - **A node** (`NLPReal`) has `_op`, its operation or `None`; `_bound`, which gives the interval
//!   of a leaf; and `_ball`, where this module keeps the value of a node, or `None`.
//! - **An operation** has `_opcode`, the code of [`Op::from_code`]; `x`, a node; and `y`, a node, an
//!   integer or `None`.
//! - **The `_bound` of a leaf** has `_opcode` too when this module can evaluate the leaf: 0 for a
//!   rational, with `num` and `den`, and the codes of [`Op::constant`].

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

use ceexp_core::ball_program::{Digits, MOST_LOST, Op, Program, Value};
use ceexp_core::bin_interval::Rounding;
use ceexp_core::exact_interval::Rational;
use pyo3::intern;
use pyo3::prelude::*;
use pyo3::types::{PyInt, PyTuple};

use crate::{RELEASE_BITS, read_int, run, to_py_err};

/// The bits that the first evaluation takes at least past those of the digits. The precision is
/// then the next whole number of limbs.
const GUARD: u64 = 40;

/// From this precision on, in bits, every elementary function of the expression keeps its value on
/// its node, for other expressions that hold it: it takes 5 us or more to evaluate, and 0.3 to keep.
const KEEP_BITS: u64 = 1024;

/// A program of this many operations is long enough to release the GIL at any precision.
const RELEASE_OPS: usize = 1000;

/// The value of a node at `prec` bits. Python only keeps it, and never in a pickle.
#[pyclass(frozen, name = "LazyValue", module = "ceexp_core._native")]
pub(crate) struct LazyValue {
    value: Value,
    prec: u64,
}

#[pymethods]
impl LazyValue {
    fn __copy__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    fn __deepcopy__(slf: Py<Self>, _memo: &Bound<'_, PyAny>) -> Py<Self> {
        slf
    }

    /// `None` in a pickle: the value is only a cache.
    fn __reduce__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        (py.None().bind(py).get_type(), PyTuple::empty(py)).into_pyobject(py)
    }
}

/// The second operand of an operation.
enum Second<'py> {
    None,
    Integer(i64),
    Node(Bound<'py, PyAny>),
}

/// An operation whose operands are still being read.
struct Frame<'py> {
    node: Bound<'py, PyAny>,
    key: usize,
    code: u8,
    first: Option<usize>,
    second: Second<'py>,
}

/// What the reader found in a node.
enum Visit<'py> {
    /// An operation of the program.
    Done(usize),
    /// An operation to read, and its first operand.
    Open(Frame<'py>, Bound<'py, PyAny>),
    /// Nothing that the program can hold: an oracle, or an exponent past 64 bits.
    Foreign,
}

/// The hash of an address. Objects are 16 bytes apart, so its lowest bits are zero: the product
/// spreads the others over the high bits, and the rotation brings those down to where the table
/// takes its index from.
#[derive(Default)]
struct AddressHasher(u64);

impl Hasher for AddressHasher {
    fn write(&mut self, bytes: &[u8]) {
        for &byte in bytes {
            self.write_usize(usize::from(byte));
        }
    }

    fn write_usize(&mut self, key: usize) {
        self.0 = (self.0 ^ key as u64)
            .wrapping_mul(0x9E37_79B9_7F4A_7C15)
            .rotate_left(26);
    }

    fn finish(&self) -> u64 {
        self.0
    }
}

/// The program of a DAG, as it is read.
struct Reader<'py> {
    prec: u64,
    /// The operations by the address of the object that holds them, `_op` or `_bound`.
    index: HashMap<usize, usize, BuildHasherDefault<AddressHasher>>,
    ops: Vec<Op>,
    leaves: Vec<Rational>,
    known: Vec<Value>,
    /// The operations that keep their value, and their nodes.
    kept: Vec<usize>,
    nodes: Vec<Bound<'py, PyAny>>,
}

impl<'py> Reader<'py> {
    /// The reader of the DAG of `root` at `prec` bits, every node read once and with no recursion;
    /// `None` when the program cannot hold some node.
    fn read(root: &Bound<'py, PyAny>, prec: u64) -> PyResult<Option<Self>> {
        let mut reader = Self {
            prec,
            index: HashMap::default(),
            ops: Vec::new(),
            leaves: Vec::new(),
            known: Vec::new(),
            kept: Vec::new(),
            nodes: Vec::new(),
        };
        let mut frames: Vec<Frame<'py>> = Vec::new();
        let mut visit = reader.visit(root.clone())?;
        loop {
            let mut at = match visit {
                Visit::Foreign => return Ok(None),
                Visit::Open(frame, operand) => {
                    frames.push(frame);
                    visit = reader.visit(operand)?;
                    continue;
                }
                Visit::Done(at) => at,
            };
            // `at` is an operand of the last frame, which may be complete with it, and so on.
            loop {
                let Some(mut frame) = frames.pop() else {
                    reader.keep_root(root, at);
                    return Ok(Some(reader));
                };
                let second = match (
                    frame.first,
                    std::mem::replace(&mut frame.second, Second::None),
                ) {
                    (None, Second::Node(operand)) => {
                        frame.first = Some(at);
                        // The second operand is read next, and comes back to this frame.
                        frames.push(frame);
                        visit = reader.visit(operand)?;
                        break;
                    }
                    (None, Second::Integer(n)) => {
                        frame.first = Some(at);
                        n
                    }
                    (None, Second::None) => {
                        frame.first = Some(at);
                        0
                    }
                    (Some(_), _) => at as i64,
                };
                at = reader.push(frame, second)?;
            }
        }
    }

    /// The operation of a node whose operands are in the program.
    fn push(&mut self, frame: Frame<'py>, second: i64) -> PyResult<usize> {
        let op = Op::from_code(frame.code, frame.first.unwrap_or(0), second).map_err(to_py_err)?;
        let at = self.ops.len();
        self.ops.push(op);
        self.index.insert(frame.key, at);
        if self.prec >= KEEP_BITS && op.is_function() {
            self.kept.push(at);
            self.nodes.push(frame.node);
        }
        Ok(at)
    }

    /// The root keeps its value too, unless it is a leaf or had one.
    fn keep_root(&mut self, root: &Bound<'py, PyAny>, at: usize) {
        let new = !matches!(self.ops[at], Op::Known(_)) && self.kept.last() != Some(&at);
        if new {
            self.nodes.push(root.clone());
        }
    }

    fn visit(&mut self, node: Bound<'py, PyAny>) -> PyResult<Visit<'py>> {
        let py = node.py();
        let op = node.getattr(intern!(py, "_op"))?;
        if op.is_none() {
            return self.leaf(&node.getattr(intern!(py, "_bound"))?);
        }
        let key = op.as_ptr() as usize;
        if let Some(&at) = self.index.get(&key) {
            return Ok(Visit::Done(at));
        }
        let ball = node.getattr(intern!(py, "_ball"))?;
        if let Ok(ball) = ball.cast::<LazyValue>() {
            let ball = ball.get();
            if ball.prec >= self.prec {
                let op = Op::Known(self.known.len());
                self.known.push(ball.value.clone());
                return Ok(Visit::Done(self.add(key, op)));
            }
        }
        let y = op.getattr(intern!(py, "y"))?;
        let second = if y.is_none() {
            Second::None
        } else if let Ok(n) = y.cast::<PyInt>() {
            match n.extract::<i64>() {
                Ok(n) => Second::Integer(n),
                Err(_) => return Ok(Visit::Foreign),
            }
        } else {
            Second::Node(y)
        };
        let frame = Frame {
            node,
            key,
            code: op.getattr(intern!(py, "_opcode"))?.extract()?,
            first: None,
            second,
        };
        Ok(Visit::Open(frame, op.getattr(intern!(py, "x"))?))
    }

    fn leaf(&mut self, bound: &Bound<'py, PyAny>) -> PyResult<Visit<'py>> {
        let py = bound.py();
        let key = bound.as_ptr() as usize;
        if let Some(&at) = self.index.get(&key) {
            return Ok(Visit::Done(at));
        }
        let Some(code) = bound.getattr_opt(intern!(py, "_opcode"))? else {
            return Ok(Visit::Foreign);
        };
        let op = match code.extract::<u8>()? {
            0 => {
                let mut small = true;
                let num = read_int(&bound.getattr(intern!(py, "num"))?, &mut small)?;
                let den = read_int(&bound.getattr(intern!(py, "den"))?, &mut small)?;
                self.leaves
                    .push(Rational::from_coprime(num, den).map_err(to_py_err)?);
                Op::Leaf(self.leaves.len() - 1)
            }
            code => Op::constant(code).map_err(to_py_err)?,
        };
        Ok(Visit::Done(self.add(key, op)))
    }

    fn add(&mut self, key: usize, op: Op) -> usize {
        self.ops.push(op);
        self.index.insert(key, self.ops.len() - 1);
        self.ops.len() - 1
    }
}

/// The next whole number of limbs.
fn whole(bits: u64) -> Option<u64> {
    bits.checked_next_multiple_of(64)
}

/// The value of the program that `reader` read, which stays on its node, as those of the functions
/// that keep theirs do; `None` when `ceexp` has to evaluate the expression on its intervals.
fn evaluate(py: Python<'_>, reader: Reader<'_>) -> PyResult<Option<Value>> {
    let Reader {
        prec,
        ops,
        leaves,
        known,
        kept,
        nodes,
        ..
    } = reader;
    let size = if ops.len() < RELEASE_OPS {
        prec
    } else {
        RELEASE_BITS
    };
    let values = run(py, size, || {
        Program::new(ops, leaves, known)?.eval(prec, &kept)
    });
    let Ok(Some(values)) = values else {
        return Ok(None);
    };
    let last = values.last().cloned();
    for (node, value) in nodes.iter().zip(values) {
        let value = Py::new(py, LazyValue { value, prec })?;
        node.setattr(intern!(py, "_ball"), value)?;
    }
    Ok(last)
}

/// lazy_digits(node, bits, limit, places, rounding) -> str | None: the `places` decimals of the
/// lazy real `node` under `rounding`, from the value that an earlier call left, or from one
/// evaluation on balls at `bits` bits and a guard, and another when the first lost bits. `None` when
/// `ceexp` has to evaluate the expression on its intervals, which stop at `limit` bits or more: when
/// they would not certify the same digits, when the program cannot hold the expression, and after a
/// domain error. The value of an earlier call has no `limit`.
#[pyfunction]
#[pyo3(signature = (node, bits, limit, places, rounding, /))]
pub(crate) fn lazy_digits(
    node: &Bound<'_, PyAny>,
    bits: u64,
    limit: u64,
    places: i64,
    rounding: &str,
) -> PyResult<Option<String>> {
    let py = node.py();
    let Some(mode) = Rounding::from_name(rounding) else {
        return Ok(None);
    };
    let Some(scale) = bits.checked_add(GUARD).and_then(whole) else {
        return Ok(None);
    };
    let digits = |value: &Value, prec: u64, limit: u64| {
        run(py, prec, || value.digits(scale, limit, places, mode))
    };
    // What a cancellation takes, the intervals take too, in the operands of the sum.
    let most = limit.saturating_mul(2).saturating_add(MOST_LOST);
    let mut prec = scale;
    let mut found = None;
    if let Ok(known) = node.getattr(intern!(py, "_ball"))?.cast::<LazyValue>() {
        let known = known.get();
        if known.prec >= scale {
            // What an earlier call found counts, as the interval that it would have left.
            let result = digits(&known.value, known.prec, u64::MAX);
            (prec, found) = (known.prec, Some(result));
        }
    }
    for _ in 0..3 {
        let result = match found.take() {
            Some(result) => result,
            None => {
                let Some(reader) = Reader::read(node, prec)? else {
                    return Ok(None);
                };
                let Some(value) = evaluate(py, reader)? else {
                    return Ok(None);
                };
                digits(&value, prec, limit)
            }
        };
        match result {
            Ok(Digits::Certified(text)) => return Ok(Some(text)),
            Ok(Digits::Short(short)) => match prec.checked_add(short + GUARD).and_then(whole) {
                Some(more) if more <= most => prec = more,
                _ => return Ok(None),
            },
            Ok(Digits::Undecided) | Err(_) => return Ok(None),
        }
    }
    Ok(None)
}
