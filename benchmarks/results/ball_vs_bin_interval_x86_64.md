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
| `mul` | 10,000 | 0.018 | 0.009 | **1.97×** | 1.002× | Valid |
| `div` | 10,000 | 0.032 | 0.016 | **1.98×** | 1.000× | Valid |
| `mul` | 100,000 | 0.533 | 0.268 | **1.99×** | 0.990× | Valid |
| `div` | 100,000 | 1.190 | 0.592 | 2.01× | 1.023× | Inconclusive (>1 % control drift) |
| `mul` | 1,000,000 | 2.930 | 1.238 | 2.37× | 0.929× | Inconclusive (>1 % control drift) |
| `div` | 1,000,000 | 25.937 | 12.202 | 2.13× | 0.973× | Inconclusive (>1 % control drift) |

## Notes on memory

Persistent operand storage is halved (`Ball` stores one `Int` + 16-byte `Mag` instead of
two `Int` endpoints). At $10^6$ bits, temporary NTT/division scratch buffers dominate peak
heap during an operation, so persistent-storage savings (~50 %) exceed peak-heap savings
during a single isolated multiplication.
