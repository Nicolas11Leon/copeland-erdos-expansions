# `Ball` vs `BinInterval` Benchmark (B4.1, #359)

Alternated single-process A5.2 benchmark comparing `ceexp_core::ball::Ball` against
`ceexp_core::bin_interval::BinInterval` (`iv_mul`, `iv_div`) on certified enclosures of
$\pi$ and $e$ at $10^4$, $10^5$, and $10^6$ bits.

## Method

- Machine: Intel Core i5-10300H, Linux x86_64, release profile.
- Command: `cd rust && cargo run --release -p ceexp_core --example bench_ball_vs_bin_interval`
- Protocol: 7 alternated rounds (5 at $10^6$ bits) with reversed order on odd rounds,
  reporting best-of-N timings and an A/A control column (`BinInterval` vs `BinInterval`).

## Results

| Operation | Bits | `BinInterval` (ms) | `Ball` (ms) | Speedup | A/A control | A5.2 status |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| `mul` | 10,000 | 0.018 | 0.009 | **1.98×** | 1.002× | Valid |
| `div` | 10,000 | 0.032 | 0.017 | **1.96×** | 1.002× | Valid |
| `mul` | 100,000 | 0.538 | 0.264 | — *(noisy)* | 1.014× | Inconclusive (>1 % control drift) |
| `div` | 100,000 | 1.118 | 0.564 | **1.98×** | 1.000× | Valid |
| `mul` | 1,000,000 | 3.169 | 1.269 | — *(noisy; idle runs: 2.01×–2.15×)* | 1.027× | Inconclusive (>1 % control drift) |
| `div` | 1,000,000 | 24.023 | 11.857 | **2.03×** | 0.990× | Valid |

## Speedup DoD assessment (`2×–3.5×` target in `BACKLOG_V4_1.md`)

- **Lower edge (`≈2.0×`) met by design:** For same-sign intervals (`π`, `e`), `BinInterval`
  computes two big-integer products/divisions (lo and hi endpoints) whereas `Ball` computes one
  midpoint product/division plus O(1) 30-bit `Mag` error propagation. The structural speedup
  ceiling on isolated same-sign operations is therefore `≈2.0×` (valid A/A rows: **1.96×–2.03×**,
  reproduced independently at **1.95×–2.15×**). Higher factors (`> 2×`) only arise on
  mixed-sign intervals (4-corner products) or composed transcendental pipelines in B4.2.

## Memory (Phase 1 and Phase 2 of #359)

- **Phase 1, one operation.** A `GlobalAlloc` harness counting the peak of the bytes in use
  during one isolated operation showed savings of 28.2 % (`mul`) / 36.3 % (`div`) at $10^4$
  bits, 25.3 % / 33.6 % at $10^5$ bits, and 8.8 % / 22.3 % at $10^6$ bits. At $10^6$ bits, the
  scratch of the transforms and of the division (≈2.36 MB) is the same in both representations,
  so the peak of one operation cannot drop by 50 %.
- **Phase 2, sequences.** `rust/ceexp_core/tests/ball_memory.rs` keeps the bytes in use, and
  their peak, with a global allocator that hands every call to the system allocator (the third
  such test binary of `ceexp_core`, after `engine_allocations.rs` and `rad_sieve_memory.rs`).
  It runs the same sequence of operations on `Ball` and on `BinInterval`, from the enclosures of
  $\pi$ and $e$ used above. A **table** keeps its `K` values ($x, x^2, \dots, x^K$ by products,
  or $x, x/y, \dots, x/y^{K-1}$ by quotients); a **chain** keeps only its last value. Peak and
  kept bytes are counted above those in use before the sequence.

Command (the CI runs this test in every `cargo test -p ceexp_core --release` job, with and
without the `parallel` feature):

```bash
cd rust && cargo test -p ceexp_core --release --test ball_memory -- --nocapture
```

| Sequence | Bits | `BinInterval` peak / kept (MiB) | `Ball` peak / kept (MiB) | Peak | Kept |
| :--- | ---: | ---: | ---: | ---: | ---: |
| table of 8 products | 10,000 | 0.026 / 0.020 | 0.015 / 0.010 | −42.2 % | −49.2 % |
| table of 64 products | 10,000 | 0.165 / 0.158 | 0.085 / 0.080 | −48.4 % | −49.5 % |
| chain of 64 products | 10,000 | 0.011 / 0.002 | 0.007 / 0.001 | −33.2 % | −49.8 % |
| table of 8 quotients | 10,000 | 0.034 / 0.020 | 0.019 / 0.010 | −42.9 % | −49.2 % |
| table of 64 quotients | 10,000 | 0.171 / 0.157 | 0.089 / 0.080 | −47.8 % | −49.0 % |
| chain of 64 quotients | 10,000 | 0.019 / 0.002 | 0.012 / 0.001 | −38.0 % | −48.9 % |
| table of 8 products | 100,000 | 0.262 / 0.191 | 0.154 / 0.096 | −41.0 % | −49.9 % |
| table of 64 products | 100,000 | 1.603 / 1.532 | 0.826 / 0.767 | −48.5 % | −49.9 % |
| chain of 64 products | 100,000 | 0.118 / 0.024 | 0.082 / 0.012 | −30.4 % | −50.0 % |
| table of 8 quotients | 100,000 | 0.345 / 0.191 | 0.202 / 0.096 | −41.5 % | −49.9 % |
| table of 64 quotients | 100,000 | 1.684 / 1.531 | 0.873 / 0.767 | −48.2 % | −49.9 % |
| chain of 64 quotients | 100,000 | 0.201 / 0.024 | 0.130 / 0.012 | −35.5 % | −49.9 % |
| table of 8 products | 1,000,000 | 4.396 / 1.908 | 3.323 / 0.954 | −24.4 % | −50.0 % |
| table of 64 products | 1,000,000 | 17.753 / 15.265 | 10.003 / 7.633 | −43.7 % | −50.0 % |
| chain of 64 products | 1,000,000 | 2.967 / 0.239 | 2.609 / 0.119 | −12.1 % | −50.0 % |
| table of 8 quotients | 1,000,000 | 4.344 / 1.908 | 2.915 / 0.954 | −32.9 % | −50.0 % |
| table of 64 quotients | 1,000,000 | 17.699 / 15.263 | 9.593 / 7.633 | −45.8 % | −50.0 % |
| chain of 64 quotients | 1,000,000 | 2.915 / 0.238 | 2.199 / 0.119 | −24.5 % | −50.0 % |

- **Kept bytes: −48.9 % to −50.0 %.** One midpoint of `prec` bits per value, and a radius of
  16 bytes stored in place, against two endpoints of `bits` bits. The few bytes of the vector
  account for the gap to 50 % at $10^4$ bits.
- **Peak of a table: −43.7 % to −48.5 % at 64 values, −24.4 % to −42.9 % at 8.** The peak is
  what the table keeps plus the scratch of one operation. Both representations have the same
  scratch, 2.2–2.6 MiB at $10^6$ bits, so the peak approaches half as the table grows.
- **Peak of a chain: −12.1 % to −38.0 %.** A chain keeps one value, so its peak is mostly that
  scratch. These figures match those of Phase 1 for one operation.
- **Determinism.** The counts are the same with 1, 2, 4, 8 and 16 threads in the pool, and
  without the `parallel` feature they differ by 2 KB at most.
- **What the test asserts in CI.** In every sequence, `Ball` keeps at most 52 % of the bytes of
  `BinInterval`, and its scratch above what it keeps is never larger. A table of 64 values
  peaks at no more than 60 % of `BinInterval`.

## RAM DoD assessment (`~50 %` less RAM in `BACKLOG_V4_1.md`)

- **Met** for what a sequence of balls keeps (−48.9 % to −50.0 %). The peak approaches it as
  the kept values outweigh the scratch of one operation: −43.7 % to −48.5 % for a table of
  64 values.
- **Not met for one operation, or for a chain** that keeps only its last value (−8.8 % to
  −38.0 %). Their peak is the scratch of the transforms and of the division, which belongs to
  the integer engine and is the same for both representations. Lowering it, for example with
  a product that computes only the high half of the result, is work for the engine, not for
  `ball.rs`.
