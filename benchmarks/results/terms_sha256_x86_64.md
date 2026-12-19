# The digest of the terms with the decimal text of `ceexp-core` (B2.2, #353)

The criterion of #353:
- `_compute_terms_sha256`, the digest `terms_sha256` of every certificate, at least **3× to 5×** faster on the continued fraction of the Copeland–Erdős constant at `10^5` and `10^6` digits;
- SHA-256 kept on `hashlib`, with no C dependency (ADR-0012, decision 11);
- the same digest, byte for byte, as `stdlib`.

#307 had measured that hashing takes 0.46 ms of the 12.74 ms of the function at `10^5` digits; the rest built a Python string per term. The bridge now writes that text (`terms_ascii`, contract version 12), and `hashlib` hashes it.

## Method

`benchmarks/bench_terms_sha256.py`, on the i5-10300H with Python 3.12. `ceexp-core` was built from this branch (`cargo build --release -p ceexp_py --features pyo3/extension-module`, the build of maturin).

The terms are those of `certify_expansion(expansion, copeland_erdos_digits(digits))`. Three columns alternate in one process for 11 rounds, each round in one order and the next in the other, and each keeps its best time (protocol A5.2):
- **Python join (4.0.0):** the pure-Python join under `force_stdlib()`, the path that 4.0.0 takes on every backend when gmpy2 is not installed;
- **native text:** the new path, under the Rust backend;
- **native text, control:** the same path again, as a control of the noise.

All three give the same digest.

## Continued fraction: the criterion

Two runs; the times are in ms.

| digits | terms | run | Python join (4.0.0) | native text | speed-up | control |
| ---: | ---: | :---: | ---: | ---: | ---: | ---: |
| 100,000 | 96,709 | 1 | 12.893 | 2.052 | **6.28×** | 0.978 |
| 100,000 | 96,709 | 2 | 13.005 | 2.007 | 6.48× | 0.988 |
| 1,000,000 | 969,344 | 1 | 129.536 | 20.207 | **6.41×** | 1.001 |
| 1,000,000 | 969,344 | 2 | 129.983 | 20.274 | 6.41× | 1.001 |

## The other expansions

The same protocol at `10^4` and `10^5` digits:

| expansion | digits | terms | Python join (ms) | native text (ms) | speed-up |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Lüroth | 10,000 | 11,372 | 1.513 | 0.229 | 6.59× |
| Lüroth | 100,000 | 112,779 | 15.141 | 2.371 | 6.39× |
| greedy Egyptian | 10,000 | 13 | 0.240 | 0.104 | 2.30× |
| greedy Egyptian | 100,000 | 16 | 5.977 | 1.015 | 5.89× |
| Engel | 10,000 | 224 | 0.081 | 0.071 | 1.15× |
| Engel | 100,000 | 677 | 0.721 | 0.702 | 1.03× |
| Pierce | 10,000 | 222 | 0.081 | 0.070 | 1.15× |
| Pierce | 100,000 | 680 | 0.714 | 0.697 | 1.02× |

## With gmpy2

With gmpy2 installed, the join of 4.0.0 writes the terms past `sys.get_int_max_str_digits()` (4,300 digits by default) through GMP. Below that it uses `str`. The default `auto` backend of this branch compares against it as follows (gmpy2 2.2, 15 rounds in alternation; times in ms):

| terms | 4.0.0 with gmpy2 | `auto` | speed-up | control |
| :--- | ---: | ---: | ---: | ---: |
| Engel, `10^5` digits | 0.695 | 0.679 | 1.024× | 1.001 |
| greedy Egyptian, `10^5` digits | 1.043 | 0.913 | 1.143× | 0.996 |
| 3,000 terms growing from 1 to 1,000 digits | 18.705 | 13.252 | 1.412× | 0.997 |
| 64 terms of 500 digits | 0.328 | 0.327 | 1.002× | 0.999 |
| 8 terms of 10,000 digits | 1.130 | 1.134 | 0.997× | 1.000 |
| 8 terms of 50,000 digits | 11.984 | 12.102 | 0.990× | 0.992 |

The last two rows are at parity: GMP writes those terms on both sides. The differences are as large as the control's.

## How the text was tuned

Four versions came before this one, each measured with the protocol above:
1. **Every term past `i64` into the engine.** After a failed `i64` extraction, the engine wrote each such term. The Engel and Pierce terms hashed 2× slower than the Python join: nearly all of them are past `i64`, and each failed extraction costs a Python exception.
2. **The float value chooses the path.** After a term past `i64`, the float value of the next one chose its path, and `str` wrote the terms of up to 300 digits. Without gmpy2 that matched or beat 4.0.0 everywhere. With gmpy2 the engine lost to GMP by 15 % to 30 % on terms past 4,300 digits, which 4.0.0 had sent to GMP: 8 terms of 10,000 digits were 16 % slower.
3. **Large terms back to Python.** With gmpy2 under `auto`, `terms_ascii` returned to Python at each large term, which went through `_canonical_int_str` and GMP. Terms of 400 to 600 digits then cost more than the `str` of 4.0.0, about 1.4 µs each.
4. **`str` up to 2,100 bits.** `str` wrote the terms of up to 2,100 bits (633 digits), and only those past 4,096 bits went to GMP. The terms past `2**1024`, where the float conversion fails, still cost an exception each, and each return to Python restarted the reading at `i64`: 8 terms of 10,000 digits were 1.4 % slower.

The version measured above:
- reads each term as the one before it was: an `i64` extraction, the float value, or the bit length;
- interns the name `bit_length`;
- calls `_canonical_int_str` from the bridge for the terms past 4,096 bits, without leaving its loop.

The explicit `rust` backend still writes every term in Rust, as with the other kernels (ADR-0005 §4).

## Parity

The tests check:
- `tests/test_native_kernels.py`:
  - the digest on the Rust, `auto` and pure-Python paths, on tuples and lists with zero, negative terms, the ends of `i64`, terms past `2**64` and past the 4,300-digit limit of `int`, and more than one block of 65,536 terms;
  - the fallback on `bool` and on a subclass of `int` with its own `str`;
  - the text of `terms_ascii` itself: the 2,100-bit band of `str`, the `max_bits` boundary, a `large` that raises, and a Hypothesis property;
- `tests/test_differential_fuzz.py`: a property across the paths that the size of a term chooses, with the boundary values `2**63`, `9e18`, `10**300` and `2**1024` (400 examples in the `rigor` job);
- `tests/test_native_dispatch.py`: `terms_ascii` next to each expansion kernel, and a refused call that falls back to the Python join;
- `decimal_i64_is_written_as_python_str` in `ceexp_core` (`digits.rs`): every power of ten ±1 and the ends of `i64`, against `format!`.

These suites passed with and without gmpy2.
