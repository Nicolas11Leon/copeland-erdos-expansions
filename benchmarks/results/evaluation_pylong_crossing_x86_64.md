# `Int <-> PyLong` boundary crossing under `abi3-py311`: Phase 1 evaluation (B2.3 part 1, #354)

Issue #354 asks whether optimizing the `Int <-> PyLong` boundary in `rust/ceexp_py/src/lib.rs`
can deliver a confirmed > 1 % speedup (under A5.2) in `pi_interval`, `zeta_interval`, and
`certify_rec_cf` at $10^5$–$10^6+$ decimal digits while preserving `abi3-py311` compatibility
and exact output types (`list[int]`, `tuple`, exact `int` values).

This Phase 1 telemetry separates **two distinct costs** that cross the boundary:
1. **Multi-word `int.to_bytes` / `int.from_bytes` serialization** (`BigInt::extract` and
   `BigInt::into_pyobject` fallback for integers outside `i64`);
2. **Output `list[int]` construction for `i64`-sized partial quotients** in `certify_rec_cf`
   (97,211 terms at $10^5$ digits; 970,563 terms at $10^6$ digits), where every term takes the
   `PyLong_FromLongLong` fast path.

**Phase 1 conclusion:** Replacing multi-word `int.to_bytes` / `int.from_bytes` cannot reach
1 % on any measured workload (0.10 %–0.30 % observed) and `rust/ceexp_py/src/lib.rs` is left
unchanged here. Issue #354 remains open for Phase 2 instrumentation of the `Vec<BigInt> -> list[int]`
output path (see §Decision below).

## ABI constraints (`abi3-py311`)

- `_PyLong_AsByteArray` and `_PyLong_FromByteArray` are private CPython internals and are
  not part of the Limited API (`abi3-py311`).
- Their public replacements (`PyLong_AsNativeBytes` and `PyLong_FromUnsignedNativeBytes`)
  arrived in Python 3.13 and are unavailable when building `abi3-py311` wheels.
- `BigInt::extract` and `BigInt::into_pyobject` already use `PyLong_AsLongLong` /
  `PyLong_FromLongLong` (`abi3-py311`) for every integer in $[-2^{63}, 2^{63}-1]$.

## Method

- Machine: Intel Core i5-10300H, Linux x86_64, Python 3.12.3, `ceexp 4.0.0` (`rust+asm`, release).
- Commands:
  ```bash
  PYTHONPATH=src python -m unittest tests/test_bench_pylong_crossing.py
  PYTHONPATH=src python benchmarks/bench_pylong_crossing.py
  PYTHONPATH=src python benchmarks/bench_pylong_crossing.py --probe-only
  ```
- Protocol: paired alternated rounds (`_best_alternated`, inverting order on odd rounds) with
  an A/A control ratio (`best_a / best_b` on the same callable). Controls outside `[0.99, 1.01]`
  are explicitly flagged as noisy rather than dropped silently.

## Measurements

### 1. `pi_interval` (Chudnovsky, output `BigInt` × 2 via `int.from_bytes`)

| Precision | Bits | Total (ms) | A/A | `from_bytes` × 2 (ms) | Multi-word share |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 100k digits | 332,193 | 36.30 | 1.0104 (noisy) | 0.066 | 0.183 % |
| 1M digits | 3,321,928 | 585.87 | 0.9970 (valid) | 0.679 | **0.116 %** |
| 2M digits | 6,643,856 | 1,360.92 | 1.0022 (valid) | 1.363 | **0.100 %** |

### 2a. `zeta_interval(3)` end-to-end (Euler–Maclaurin, output `BigInt` × 4)

Full end-to-end `zeta_interval(3, D)` under Euler–Maclaurin scales super-quadratically in $D$
(3.26 s cold / 1.50 s warm at 5,000 digits), making a full $10^6$-digit call impracticable in
an interactive benchmark; §2b therefore isolates the 4-integer boundary conversion at $10^5$
and $10^6$ digits directly.

| Digits | Max bits | Cold (ms) | Warm (ms) | A/A | `from_bytes` × 4 (ms) | Share (warm) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1,000 | 3,397 | 36.43 | 19.20 | 0.9958 (valid) | 0.0020 | **0.0106 %** |
| 3,000 | 10,043 | 753.45 | 400.03 | 0.9926 (valid) | 0.0049 | **0.0012 %** |
| 5,000 | 16,687 | 3,263.24 | 1,504.12 | 0.9899 (noisy) | 0.0076 | 0.0005 % |

### 2b. Isolated 4-integer Zeta-shaped rational endpoints at 100k and 1M decimal digits

| Digits | Bits/int | `from_bytes` × 4 (ms) | A/A | `to_bytes` × 4 (ms) | A/A |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 100k digits | 332,193 | 0.137 | 1.0008 (valid) | 0.122 | 1.0004 (valid) |
| 1M digits | 3,321,928 | 1.319 | 0.9972 (valid) | 1.186 | 1.0001 (valid) |

### 3. `certify_rec_cf` (input `BigInt` × 4 + output `list[int]` boxing floor)

`array('q', terms).tolist()` calls CPython's `PyList_New` + `PyLong_FromLongLong` in C and
measures the irreducible `abi3-py311` cost of constructing the returned `list[int]` when all
terms fit in `i64`.

| Precision | Terms | Non-`i64` | Total (ms) | A/A | `to_bytes` × 4 (ms) | Input share | `array('q').tolist()` (ms) | C boxing floor |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100k digits | 97,211 | 0 | 41.26 | 0.9898 (noisy) | 0.122 | 0.296 % | 0.351 | 0.850 % |
| 300k digits | 291,335 | 0 | 172.42 | 0.9819 (noisy) | 0.358 | 0.207 % | 1.038 | 0.602 % |
| 1M digits | 970,563 | 0 | 831.79 | 1.0281 (noisy) | 1.187 | 0.143 % | 4.481 | 0.539 % |

### 4. Direct PyO3 instrumentation (`--probe-only`: extract / kernel / output split on `certify_rec_cf`)

`benchmarks/bench_pylong_crossing.py --probe-only` builds an isolated temporary copy of
`ceexp_py` (without altering repository files or `CONTRACT_VERSION = 12`), verifies exact
bit-for-bit equality of the returned `list[int]` against `ceexp_core.certify_rec_cf`, and runs
13 alternated rounds per series timing `BigInt::extract` (4 inputs), `expansions::certify_rec_cf`
(core kernel, including B1.2 `mat2_images` on `qa`), and `Vec<BigInt>::into_pyobject(py)`
(constructing `list[int]`):

| Precision | Series | Terms | Extract med (ms) | Kernel med (ms) | Output med (ms) | Output share | Boundary share (extract+output) | A/A |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100k digits | 1 | 97,211 | 0.150 | 39.86 | 1.044 | 2.485 % | 2.860 % | 1.0293 (noisy) |
| 100k digits | 2 | 97,211 | **0.156** | 40.46 | **0.968** | **2.396 %** | 2.797 % | **1.0036 (valid)** |
| 1M digits | 1 | 970,563 | 1.750 | 742.05 | 18.597 | 2.266 % | 2.629 % | 1.0252 (noisy) |
| 1M digits | 2 | 970,563 | **1.403** | 694.08 | **16.158** | **2.249 %** | 2.475 % | **1.0005 (valid)** |

*(Measured while background load was present on Series 1; Series 2 passed the `[0.99, 1.01]` A/A
gate at both 100k and 1M digits.)*

## Decision (`#354`)

1. **Multi-word `Int <-> PyLong` conversion (`BigInt::extract` / `BigInt::into_pyobject`):**
   Measured directly at **0.10 %–0.38 %** across `pi_interval` (`0.100 %–0.183 %`),
   `zeta_interval(3)` (`0.0005 %–0.0106 %`, `1.32 ms` for four $10^6$-digit integers), and
   `certify_rec_cf` input extraction (`0.156 ms` = `0.38 %` at 100k digits; `1.403 ms` = `0.20 %`
   at 1M digits). Replacing `int.to_bytes` / `int.from_bytes` under `abi3-py311` cannot reach
   the 1 % threshold, so `rust/ceexp_py/src/lib.rs` keeps its stable `abi3-py311` multi-word path.
2. **Output `Vec<BigInt> -> list[int]` in `certify_rec_cf`:** Direct reproducible PyO3
   instrumentation (`--probe-only`, valid A/A) measures full `Vec<BigInt>::into_pyobject(py)` at
   `0.968 ms` (`2.396 %`) at $10^5$ digits and `16.158 ms` (`2.249 %`) at $10^6$ digits — of
   which the irreducible CPython `abi3-py311` boxing floor (`array('q').tolist()`) accounts for
   `0.351 ms` (`0.850 %`) and `4.481 ms` (`0.539 %`) respectively, leaving ~`1.5 %–1.7 %` of
   PyO3 `Vec<BigInt>` wrapper/list-construction overhead. Because that path is `i64` list
   construction rather than multi-word `Int <-> PyLong` conversion, any follow-up `PyList`
   direct-fill optimization stays decoupled from the multi-word `Int <-> PyLong` decision and
   must clear > 1 % in two idle A5.2 runs while keeping `abi3-py311` and exact `list[int]` output.
