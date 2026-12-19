# The digest of the terms with the decimal text of `ceexp-core` (B2.2, #353)

The criterion of #353:
- `_compute_terms_sha256`, the digest `terms_sha256` of every certificate, at least **3× to 5×** faster on the continued fraction of the Copeland–Erdős constant at `10^5` and `10^6` digits;
- SHA-256 kept on `hashlib`, with no C dependency (ADR-0012, decision 11);
- the same digest, byte for byte, as `stdlib`.

#307 had measured that hashing takes 0.46 ms of the 12.74 ms of the function at `10^5` digits; the rest built a Python string per term. The bridge now writes that text (`terms_ascii`, contract version 12), and `hashlib` hashes it.

## Method

`benchmarks/bench_terms_sha256.py`, on the i5-10300H with Python 3.12. `ceexp-core` was built from this branch (`cargo build --release -p ceexp_py --features pyo3/extension-module`, the build of maturin).

The terms are those of `certify_expansion(expansion, copeland_erdos_digits(digits))`. Three columns alternate in one process for 11 rounds, each round in one order and the next in the other, and each keeps its best time (protocol A5.2):
- **Python join (4.0.0):** the pure-Python join under `force_stdlib()`, the path that 4.0.0 takes on every backend;
- **native text:** the new path, under the Rust backend;
- **native text, control:** the same path again, as a control of the noise.

All three give the same digest.

## Continued fraction: the criterion

Two runs; the times are in ms.

| digits | terms | run | Python join (4.0.0) | native text | speed-up | control |
| ---: | ---: | :---: | ---: | ---: | ---: | ---: |
| 100,000 | 96,709 | 1 | 13.541 | 2.202 | **6.15×** | 1.004 |
| 100,000 | 96,709 | 2 | 13.036 | 2.160 | 6.03× | 0.993 |
| 1,000,000 | 969,344 | 1 | 131.391 | 22.370 | **5.87×** | 1.010 |
| 1,000,000 | 969,344 | 2 | 132.153 | 21.821 | 6.06× | 1.003 |

The control column is the ratio of the two native columns, within 1 %.

## The other expansions: no regression

The same protocol at `10^4` and `10^5` digits:

| expansion | digits | terms | Python join (ms) | native text (ms) | speed-up |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Lüroth | 10,000 | 11,372 | 1.546 | 0.257 | 6.02× |
| Lüroth | 100,000 | 112,779 | 14.971 | 2.453 | 6.10× |
| greedy Egyptian | 10,000 | 13 | 0.227 | 0.078 | 2.92× |
| greedy Egyptian | 100,000 | 16 | 5.974 | 1.023 | 5.84× |
| Engel | 10,000 | 224 | 0.091 | 0.077 | 1.18× |
| Engel | 100,000 | 677 | 0.715 | 0.703 | 1.02× |
| Pierce | 10,000 | 222 | 0.087 | 0.074 | 1.17× |
| Pierce | 100,000 | 680 | 0.713 | 0.695 | 1.03× |

A first version took every term past `i64` into the integer engine, after a failed `i64` extraction. It hashed the Engel and Pierce terms 2× slower than the Python join: nearly all of those terms are past `i64`, and each failed extraction costs a Python exception. In the version measured above:
- after a term past `i64`, the float value of the next term chooses its path, with no exception;
- Python's own `str` writes the terms of up to 300 digits, which costs less than a crossing into the engine;
- the engine writes the larger terms. That is where the greedy Egyptian expansion gains, against the pure-Python conversion of the terms past the digit limit of `int`.

## Parity

The tests check:
- `tests/test_native_kernels.py`:
  - the digest on the Rust and pure-Python paths, on tuples and lists with zero, negative terms, the ends of `i64`, terms past `2**64` and past the 4,300-digit limit of `int`, and more than one block of 65,536 terms;
  - the fallback on `bool` and on a subclass of `int` with its own `str`;
  - the text of `terms_ascii` itself, and a Hypothesis property;
- `tests/test_differential_fuzz.py`: a property across the three paths that the float value chooses, with the boundary values `2**63`, `9e18`, `10**300` and `2**1024` (400 examples in the `rigor` job);
- `decimal_i64_is_written_as_python_str` in `ceexp_core` (`digits.rs`): every power of ten ±1 and the ends of `i64`, against `format!`.
