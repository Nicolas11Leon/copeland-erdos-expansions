# The codecs of `.ceexp` v3 bodies in `ceexp-core` (B3.1 part 2, #356)

B3.1 (#356, PR #386) wrote the codecs of the body of a `.ceexp` v3 container ([ADR-0014](../../docs/adrs/0014-contenedor-binario-entropico-ceexp-v3.md)) in pure Python, with a Rust twin in `ceexp_core::codec` that only its tests called. Contract version 13 hands the body to that twin: `encode_ceexp_terms` and `decode_ceexp_terms`, which `to_ceexp`, `from_ceexp`, `CeexpReader` and `verify_ceexp_block` call on the `auto` and `rust` backends. The pure-Python codecs stay the reference and run whenever the bridge refuses.

## Method

`benchmarks/bench_ceexp_codec.py`, on the Intel Core i5-10300H (8 logical CPUs) with Python 3.12.3. `ceexp-core` was built from this branch with the release profile, as maturin builds it (`cargo build --release -p ceexp_py --features pyo3/extension-module`).

The terms are those of `certify_expansion(expansion, copeland_erdos_digits(digits))`; the largest certificate has the first 10,000,000 continued-fraction terms of 10,500,000 digits (`max_terms=10_000_000`). The columns alternate in one process, each round in one order and the next in the other, and each keeps its best time (protocol A5.2):
- **pure Python:** the codecs of `ceexp.certificate` under `force_stdlib()`, the only ones before contract version 13 and the ones that run without `ceexp-core`;
- **bridge:** the new path, under the Rust backend;
- **bridge, control:** the same path again, as a control of the noise. The column `control` gives its time over that of the bridge.

Every column writes the same bytes and reads back the same terms. The machine was not idle: a browser and an editor kept the load average between 1.4 and 4.0 during the runs. The control stayed within 4.4 % of the bridge in every row of the codec tables, within 1.1 % for `to_ceexp` and `from_ceexp`, and within 0.5 % at the median latency of a block.

## The codecs

`_encode_ceexp_terms` and `_decode_ceexp_terms` alone, best of 11 rounds (5 at 10,000,000 terms); times in ms.

**Encoding:**

| expansion | digits | terms | codec | body (bytes) | pure Python (ms) | bridge (ms) | speed-up | control |
| :--- | ---: | ---: | :--- | ---: | ---: | ---: | ---: | ---: |
| `continued_fraction` | 10,000 | 9,727 | `elias_gamma_cf` | 4,257 | 1.877 | 0.372 | 5.04× | 0.986 |
| `continued_fraction` | 100,000 | 96,709 | `elias_gamma_cf` | 42,556 | 19.313 | 3.641 | 5.30× | 1.000 |
| `continued_fraction` | 1,000,000 | 969,344 | `elias_gamma_cf` | 425,328 | 185.517 | 36.294 | 5.11× | 1.002 |
| `luroth` | 10,000 | 11,372 | `elias_gamma_luroth` | 4,230 | 1.884 | 0.480 | 3.93× | 1.004 |
| `luroth` | 100,000 | 112,779 | `elias_gamma_luroth` | 42,195 | 19.109 | 4.794 | 3.99× | 0.993 |
| `luroth` | 1,000,000 | 1,125,611 | `elias_gamma_luroth` | 421,969 | 186.468 | 48.748 | 3.83× | 0.978 |
| `engel` | 10,000 | 224 | `varlen_zigzag` | 4,578 | 0.091 | 0.070 | 1.31× | 1.001 |
| `engel` | 100,000 | 677 | `varlen_zigzag` | 43,046 | 0.314 | 0.286 | 1.10× | 0.981 |
| `engel` | 1,000,000 | 2,136 | `varlen_zigzag` | 421,724 | 1.506 | 1.271 | 1.19× | 0.987 |
| `pierce` | 10,000 | 222 | `varlen_zigzag` | 4,595 | 0.088 | 0.071 | 1.24× | 1.001 |
| `pierce` | 100,000 | 680 | `varlen_zigzag` | 43,031 | 0.319 | 0.288 | 1.11× | 1.000 |
| `pierce` | 1,000,000 | 2,155 | `varlen_zigzag` | 421,491 | 1.492 | 1.270 | 1.18× | 0.995 |
| `greedy_egyptian` | 10,000 | 13 | `varlen_zigzag` | 2,697 | 0.012 | 0.009 | 1.34× | 1.020 |
| `greedy_egyptian` | 100,000 | 16 | `varlen_zigzag` | 21,386 | 0.036 | 0.031 | 1.16× | 1.003 |
| `greedy_egyptian` | 1,000,000 | 20 | `varlen_zigzag` | 341,597 | 0.387 | 0.378 | 1.02× | 0.993 |
| `continued_fraction` | 10,500,000 | 10,000,000 | `elias_gamma_cf` | 4,384,253 | 2131.503 | 383.084 | 5.56× | 1.044 |

**Decoding:**

| expansion | digits | terms | codec | body (bytes) | pure Python (ms) | bridge (ms) | speed-up | control |
| :--- | ---: | ---: | :--- | ---: | ---: | ---: | ---: | ---: |
| `continued_fraction` | 10,000 | 9,727 | `elias_gamma_cf` | 4,257 | 2.118 | 0.306 | 6.93× | 0.997 |
| `continued_fraction` | 100,000 | 96,709 | `elias_gamma_cf` | 42,556 | 21.425 | 3.175 | 6.75× | 0.984 |
| `continued_fraction` | 1,000,000 | 969,344 | `elias_gamma_cf` | 425,328 | 208.467 | 30.844 | 6.76× | 0.985 |
| `luroth` | 10,000 | 11,372 | `elias_gamma_luroth` | 4,230 | 2.127 | 0.397 | 5.36× | 0.998 |
| `luroth` | 100,000 | 112,779 | `elias_gamma_luroth` | 42,195 | 22.491 | 4.070 | 5.53× | 0.996 |
| `luroth` | 1,000,000 | 1,125,611 | `elias_gamma_luroth` | 421,969 | 218.136 | 40.502 | 5.39× | 0.985 |
| `engel` | 10,000 | 224 | `varlen_zigzag` | 4,578 | 0.136 | 0.081 | 1.67× | 0.990 |
| `engel` | 100,000 | 677 | `varlen_zigzag` | 43,046 | 0.480 | 0.327 | 1.47× | 0.968 |
| `engel` | 1,000,000 | 2,136 | `varlen_zigzag` | 421,724 | 2.086 | 1.433 | 1.46× | 0.976 |
| `pierce` | 10,000 | 222 | `varlen_zigzag` | 4,595 | 0.136 | 0.082 | 1.66× | 1.005 |
| `pierce` | 100,000 | 680 | `varlen_zigzag` | 43,031 | 0.485 | 0.340 | 1.43× | 0.994 |
| `pierce` | 1,000,000 | 2,155 | `varlen_zigzag` | 421,491 | 2.082 | 1.418 | 1.47× | 1.005 |
| `greedy_egyptian` | 10,000 | 13 | `varlen_zigzag` | 2,697 | 0.013 | 0.008 | 1.56× | 1.040 |
| `greedy_egyptian` | 100,000 | 16 | `varlen_zigzag` | 21,386 | 0.037 | 0.030 | 1.23× | 1.009 |
| `greedy_egyptian` | 1,000,000 | 20 | `varlen_zigzag` | 341,597 | 0.399 | 0.364 | 1.09× | 1.030 |
| `continued_fraction` | 10,500,000 | 10,000,000 | `elias_gamma_cf` | 4,384,253 | 2559.443 | 372.470 | 6.87× | 0.977 |

The Elias-gamma codecs gain the most. The bridge encodes continued fractions 5.0 to 5.6 times faster and decodes them 6.8 to 6.9 times faster; Lüroth expansions, 3.8 to 4.0 times and 5.4 to 5.5 times. The speed-up holds from 10,000 digits to 10,000,000 terms: both sides take a time proportional to the number of terms.

The `varlen_zigzag` bodies of Engel, Pierce and greedy Egyptian expansions hold few terms, most of them past `i64`. On both sides the time goes into the bytes of those terms (`int.to_bytes` and `int.from_bytes` in Python; the same bytes, and the integer engine, through the bridge), so they gain less: 1.02 to 1.34 times for encoding, 1.09 to 1.67 times for decoding. At 1,000,000 digits the 20 terms of the greedy Egyptian expansion average 17 KB each, and the two sides nearly meet.

## The public API at 10,000,000 terms

`to_ceexp` and `from_ceexp` also call other kernels of `ceexp-core`. In particular, `from_ceexp` checks `terms_sha256` with the decimal text of contract version 12. The pure-Python column loses those kernels too. A fourth column isolates the codecs:
- **qa:** the Rust backend with the pure-Python codecs, the path of the Rust backend before contract version 13. Each call of `_encode_ceexp_terms` and `_decode_ceexp_terms` runs under `force_stdlib()`.

The speed-up of this branch is the one over `qa`. Best of 3 rounds; times in s.

| call | blocks | pure Python | qa | bridge | speed-up over qa | over pure Python | control |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `to_ceexp` | 1 | 2.52 | 2.48 | 0.91 | 2.73× | 2.77× | 1.002 |
| `from_ceexp` | 1 | 5.05 | 3.93 | 1.98 | 1.98× | 2.54× | 1.006 |
| `to_ceexp` | 200 of 50,000 terms | 2.65 | 2.65 | 1.14 | 2.32× | 2.32× | 0.989 |
| `from_ceexp` | 200 of 50,000 terms | 5.10 | 3.98 | 2.19 | 1.82× | 2.33× | 0.994 |
| `to_ceexp` | 100 of 100,000 terms | 2.62 | 2.66 | 1.14 | 2.33× | 2.30× | 0.995 |
| `from_ceexp` | 100 of 100,000 terms | 5.13 | 3.99 | 2.18 | 1.83× | 2.35× | 1.010 |

Against `qa`, the bridge makes `to_ceexp` 2.73 times faster with one body (2.48 → 0.91 s) and 2.3 times with blocks, and `from_ceexp` 1.98 times faster with one body (3.93 → 1.98 s) and 1.8 times with blocks. Blocks cost more on every path: each one is encoded and decoded apart, and has its own digest. Most of the time left is outside the codecs (see What remains).

**Latency of one block.** `CeexpReader.verify_block` on an open reader, and `verify_ceexp_block`, which opens the container again. 64 blocks are drawn at random (seed 20261219), and each keeps its best time over 3 rounds; times in ms.

| call | block size | column | p50 | p95 | max |
| :--- | ---: | :--- | ---: | ---: | ---: |
| `CeexpReader.verify_block` | 50,000 | pure Python | 11.86 | 12.05 | 12.41 |
| `CeexpReader.verify_block` | 50,000 | qa | 11.90 | 12.04 | 12.14 |
| `CeexpReader.verify_block` | 50,000 | bridge | 2.92 | 2.94 | 2.95 |
| `CeexpReader.verify_block` | 50,000 | bridge, control | 2.93 | 3.04 | 3.04 |
| `verify_ceexp_block` | 50,000 | pure Python | 13.31 | 13.48 | 13.96 |
| `verify_ceexp_block` | 50,000 | qa | 13.35 | 13.51 | 13.59 |
| `verify_ceexp_block` | 50,000 | bridge | 4.33 | 4.38 | 4.42 |
| `verify_ceexp_block` | 50,000 | bridge, control | 4.34 | 4.49 | 4.64 |
| `CeexpReader.verify_block` | 100,000 | pure Python | 23.61 | 23.93 | 24.21 |
| `CeexpReader.verify_block` | 100,000 | qa | 23.52 | 23.77 | 24.05 |
| `CeexpReader.verify_block` | 100,000 | bridge | 5.88 | 5.93 | 6.18 |
| `CeexpReader.verify_block` | 100,000 | bridge, control | 5.86 | 5.94 | 6.08 |
| `verify_ceexp_block` | 100,000 | pure Python | 24.48 | 24.86 | 24.94 |
| `verify_ceexp_block` | 100,000 | qa | 24.52 | 24.95 | 25.02 |
| `verify_ceexp_block` | 100,000 | bridge | 6.63 | 6.70 | 6.78 |
| `verify_ceexp_block` | 100,000 | bridge, control | 6.62 | 6.71 | 6.82 |

The bridge verifies a block of 100,000 terms in 5.9 ms at the median, against 23.5 ms on `qa` (4.0 times), and a block of 50,000 in 2.9 ms against 11.9 ms. `verify_ceexp_block` also opens the container at each call, which adds about 0.75 ms with blocks of 100,000 terms and 1.4 ms with blocks of 50,000. It gains 3.7 and 3.1 times.

## Memory

`--rss`: each call runs once in a fresh process, which resets its peak resident set before the call (`/proc/self/clear_refs`). The table gives how far the peak rose above the resident set before the call, the median of 3 processes.

| call | column | rise of the peak resident set (MiB) | time (s) |
| :--- | :--- | ---: | ---: |
| `_encode_ceexp_terms` | pure Python | 76.2 | 1.94 |
| `_encode_ceexp_terms` | bridge | 2.7 | 0.37 |
| `_decode_ceexp_terms` | pure Python | 95.3 | 2.11 |
| `_decode_ceexp_terms` | bridge | 90.9 | 0.34 |
| `to_ceexp` | pure Python | 76.2 | 2.51 |
| `to_ceexp` | qa | 76.1 | 2.49 |
| `to_ceexp` | bridge | 42.7 | 0.90 |
| `from_ceexp` | pure Python | 291.3 | 4.89 |
| `from_ceexp` | qa | 291.5 | 3.74 |
| `from_ceexp` | bridge | 281.7 | 1.94 |

- **Encoding.** The Python codec lists the values before it writes them: 76 MiB at 10,000,000 terms, 8 bytes per pointer (the small integers are shared). The bridge writes each term as it reads it, and the peak rises by the body alone, 2.7 MiB.
- **Decoding.** Both sides return the same list of 10,000,000 integers, and it dominates: 91 MiB through the bridge, 95 MiB in Python, which also copies the body.
- **`to_ceexp`.** With the bridge, its peak falls from 76 to 43 MiB. Most of the rest is the interval, not the body: `_canonical_decimal_endpoints` writes its endpoints as three decimal strings of 10.5 million characters (30 MiB, measured with `tracemalloc`).
- **`from_ceexp`.** About 282 MiB on every path. At the peak, two copies of the terms are alive together, with the decimal strings of the interval: the list that the decoder returns (87 MiB), and the tuple that the certificate builds from it (77 MiB).

## How it was tuned

Two changes came out of these measurements:
1. **The bytes of large terms.** In its first version, the bridge encoded the `varlen_zigzag` bodies of Engel and Pierce expansions at 0.93 to 1.04 times the speed of the Python codec (best of 11 rounds, control within 2.6 %). Nearly every one of their terms crosses into the engine through `large_int`, the conversion of an `int` past `i64`. Each crossing built two Python strings for the call `int.to_bytes(n, "little")`: the method name and the byte order. They are interned now, which brought the same rows to 1.10 to 1.31 times. Every kernel of the bridge uses `large_int`.
2. **The choice of the codec.** `_select_ceexp_codec` checked the continued-fraction terms after the first through a slice, `terms[1:]`, which copies the tuple: 76 MiB at 10,000,000 terms. It now reads them through `itertools.islice`, with the same comparisons in the same order, so the choice of codec is unchanged.

## What remains

At 10,000,000 continued-fraction terms, two steps outside the codecs now take a large share of both calls:
- **Re-checking the terms in `from_ceexp`.** It builds the tuple of the certificate with `tuple(_parse_int_term(t) for t in raw_terms)`. That checks each term again, although the codecs return exact `int`s: 1.08 s of its 1.98 s, and the list and the tuple are alive together at the peak. Since 4.2.0 (#436) the certificate takes the decoded terms as they are; the list and the tuple are still alive together at the peak.
- **Choosing the codec in `to_ceexp`.** `_select_ceexp_codec` scans every term in Python to choose between an Elias-gamma codec and `varlen_zigzag`: 0.30 s of its 0.91 s. The encoder of the bridge checks the same domain as it writes. Letting it decide would mean restarting `to_ceexp` with `varlen_zigzag` whenever a block refuses, while keeping today's choice for terms that are not plain `int`s. Since 4.2.0 (#437) the encoders decide: one body is encoded in the Elias-gamma codec at once, blocks are checked against the domain from their least terms before any is written, and a term that the bridge refuses for the domain sends the terms to `varlen_zigzag` without the scan.

Neither belongs to the codecs.

## Parity

The tests are listed in the section of contract version 13 of [`docs/native/contract.md`](../../docs/native/contract.md):
- `tests/test_native_kernels.py`, `tests/test_differential_fuzz.py` and `tests/test_native_dispatch.py` compare the bridge with the Python codecs: bytes, terms, exceptions and messages.
- `tests/test_verify_ceexp.py` runs on the Rust backend in CI, so `scripts/verify_ceexp.py`, written with the standard library alone, checks the containers that the bridge writes.

These suites passed with and without `ceexp-core`, and with `gmpy2`.
