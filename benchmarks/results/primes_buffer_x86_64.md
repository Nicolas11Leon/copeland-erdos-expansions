# `primes_up_to_buffer` against `primes_up_to` (B2.1, #352)

The criterion of #352 had three parts:
- `primes_up_to(10^8)` through the public API in **0.08 s or less**, against about 0.25 s;
- a peak of memory about **4× to 5× lower**: 8 bytes per `u64` against about 36 per `int`;
- the same primes: `list(buffer) == primes_up_to(limit)`.

The buffer variant `primes_up_to_buffer` meets all three.

## Method

`benchmarks/bench_primes_buffer.py`, on the i5-10300H with Python 3.12. `ceexp-core` was built from this branch (`cargo build --release -p ceexp_py --features pyo3/extension-module`, the build of maturin).

Each measurement runs in a fresh process, which:
- imports `ceexp`;
- reads the peak resident set (`ru_maxrss`);
- calls the function once;
- reads the time and the peak again.

The growth of the peak is what the call added. The two functions alternate, in one order and then in the other, for 5 rounds; each keeps its best time and its lowest peak. Both find the same number of primes.

## Results

**Rust path, limit `10^8`** (5,761,455 primes), two runs (the second in brackets):

| function | time (s) | peak growth (MiB) |
| :--- | ---: | ---: |
| `primes_up_to` | 0.1615 (0.1645) | 264.6 (264.9) |
| `primes_up_to_buffer` | 0.0387 (0.0396) | 52.4 (52.4) |

The buffer is 4.17× (4.16×) faster and its peak 5.05× (5.06×) lower:
- **The list.** It keeps a pointer and an `int` of 32 bytes per prime. Its peak also holds the `Vec<u64>` that the list is built from.
- **The buffer.** It holds one `bytearray` sized by the Rosser–Schoenfeld bound: 6.8 million primes of 8 bytes, 52 MiB. After the sieve it shrinks to the 5.76 million primes, 44 MiB.

**Pure-Python path** (`CEEXP_BACKEND=stdlib`), limit `10^7`:

| function | time (s) | peak growth (MiB) |
| :--- | ---: | ---: |
| `primes_up_to` | 0.4098 | 35.0 |
| `primes_up_to_buffer` | 0.2520 | 14.6 |

Here the buffer is 1.63× faster and its peak 2.39× lower. The `bytearray` of the sieve, a byte per integer, is most of what remains.

## Parity

The tests check:
- `tests/test_primes_buffer.py`:
  - format `"Q"`, 8-byte items, read-only and contiguous;
  - `view.tolist() == primes_up_to(limit)` on both paths;
- `tests/test_native_kernels.py`: the same view from the Rust path and from the pure-Python path, at the limits of `primes_up_to` and in its property test;
- `primes_as_bytes_match_primes_up_to` in `sieve.rs`:
  - the bytes against `primes_up_to`, around the ends of the segments;
  - a buffer one prime short fails with `InvalidArgument`;
  - an exact buffer passes.
