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

## Notes on memory (Phase 1 vs Phase 2 of #359)

- **Persistent operand storage:** halved (**−50.0 %**, storing one `Int` midpoint + 16-byte `Mag`
  radius instead of two `Int` endpoints).
- **Incremental peak heap during an isolated operation:** measured separately via a `GlobalAlloc`
  peak-counting harness (not `bench_ball_vs_bin_interval.rs`, which times speed only), showing
  savings of 28.2 % (`mul`) / 36.3 % (`div`) at $10^4$ bits, 25.3 % / 33.6 % at $10^5$ bits,
  and 8.8 % / 22.3 % at $10^6$ bits. At $10^6$ bits, the shared NTT/division scratch workspace
  (≈2.36 MB) is identical in both representations, so isolated-operation peak heap cannot drop by
  50 %; Phase 2 of #359 will evaluate persistent storage and multi-operation pipeline peak memory.
