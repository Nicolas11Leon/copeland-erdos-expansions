# Certified Integration Spike: 1D `tanh-sinh` on `Ball` and QMC with Certified Root Remainder-and-Carry Chains (B4.3, #361)

This spike evaluates two experimental integration directions on `x86_64` (Intel Core i5-10300H,
Linux, release build) with reproducible harnesses and no external C dependencies:

1. **1D `tanh-sinh` quadrature over `ceexp_core::ball::Ball`** (`rust/ceexp_core/examples/bench_quadrature_spike.rs`);
2. **Deterministic QMC in dimensions $d = 2 \dots 32$** (`benchmarks/bench_qmc_rootchains.py`)
   comparing **certified root remainder-and-carry chains with $b = 1$ (Paper 9)**
   ($r_{k,j} = \{k \sqrt{p_j}\}$) against unscrambled Halton and pseudo-random Monte Carlo.

---

## 1. 1D `tanh-sinh` quadrature on `Ball`

Command:

```bash
cd rust && cargo run --release -p ceexp_core --example bench_quadrature_spike
```

| Integral on $[0, 1]$ | Bits | Nodes | Best-of-3 | Observed error vs. exact |
| :--- | ---: | ---: | ---: | ---: |
| $\int_0^1 \frac{4}{1+x^2}\,dx = \pi$ | 128 | 49 | 6.21 ms | $\sim 13.8$ digits |
| $\int_0^1 e^x\,dx = e - 1$ | 128 | 49 | 8.83 ms | $\sim 14.1$ digits |
| $\int_0^1 \frac{1}{\sqrt{x}}\,dx = 2$ (sing.) | 128 | 49 | 8.24 ms | $\sim 6.9$ digits |
| $\int_0^1 \ln(x)\,dx = -1$ (log sing.) | 128 | 49 | 10.46 ms | $\sim 13.2$ digits |
| $\int_0^1 \frac{4}{1+x^2}\,dx = \pi$ | 256 | 97 | 21.56 ms | $\sim 13.2$ digits |
| $\int_0^1 e^x\,dx = e - 1$ | 256 | 97 | 23.71 ms | $\sim 13.5$ digits |
| $\int_0^1 \frac{1}{\sqrt{x}}\,dx = 2$ (sing.) | 256 | 97 | 16.00 ms | $\sim 6.6$ digits |
| $\int_0^1 \ln(x)\,dx = -1$ (log sing.) | 256 | 97 | 19.60 ms | $\sim 12.6$ digits |

### Honest assessment (1D `tanh-sinh`)

- **What works:** `Ball` evaluates smooth and endpoint-singular integrands cleanly in 6–24 ms
  without overflow or floating-point rounding drift.
- **What is missing before graduating to a public certified API (`v4.2`/`v5.0`):**
  1. The spike evaluates only the discrete trapezoid sum; at fixed cutoff $t_{\max} = N h = 3.0$,
     tail truncation saturates at $\sim 14$ digits (and $\sim 7$ digits for $x^{-1/2}$).
     Scaling to $256+$ bits requires adaptive $t_{\max}(p)$ plus precomputed node/weight caching.
  2. True **certified** integration (a proven enclosure of $\int_a^b f(x)\,dx$) requires adding
     an explicit analytic remainder bound (e.g., complex-strip / Petras–Johansson bound on
     $f$ over a Bernstein ellipse or strip), not just ball evaluation of the quadrature nodes.
- **Recommendation:** Keep in `examples/` / experimental for `v4.1.0`; graduate to public API
  only in `v4.2`/`v5.0` once analytic remainder bounding and node caching are implemented.

---

## 2. Deterministic QMC with certified root remainder-and-carry chains ($b = 1$, Paper 9)

Command:

```bash
PYTHONPATH=src python benchmarks/bench_qmc_rootchains.py
```

Test integrand: $d$-dimensional Sobol–Genz product
$$g_d(x) = \prod_{j=1}^d \frac{|4 x_j - 2| + j}{1 + j}, \qquad \int_{[0,1]^d} g_d(x)\,dx = 1.$$

| Dim $d$ | Samples $N$ | Root-chain QMC ($b = 1$) | Halton QMC | Monte Carlo (5-seed RMSE) |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 1,024 | 5.084e-04 | 7.003e-04 | 4.856e-03 |
| 2 | 4,096 | 2.056e-04 | 1.783e-04 | 4.700e-03 |
| 2 | 16,384 | 3.897e-05 | 3.899e-05 | 1.797e-03 |
| 4 | 1,024 | 1.280e-03 | 1.821e-03 | 1.317e-02 |
| 4 | 4,096 | 3.705e-04 | 4.101e-04 | 5.973e-03 |
| 4 | 16,384 | 6.994e-05 | 1.003e-04 | 2.060e-03 |
| 8 | 1,024 | 1.358e-03 | 3.256e-03 | 1.072e-02 |
| 8 | 4,096 | 5.436e-04 | 8.702e-04 | 6.236e-03 |
| 8 | 16,384 | 1.559e-04 | 2.112e-04 | 4.342e-03 |
| 16 | 1,024 | 2.228e-03 | 5.148e-03 | 1.003e-02 |
| 16 | 4,096 | 7.318e-04 | 1.135e-03 | 6.516e-03 |
| 16 | 16,384 | **5.096e-05** | 5.111e-04 | 3.068e-03 |
| 32 | 1,024 | 2.612e-03 | 4.549e-03 | 1.377e-02 |
| 32 | 4,096 | 8.461e-04 | 1.125e-03 | 9.365e-03 |
| 32 | 16,384 | **6.942e-05** | 4.270e-04 | 6.453e-03 |

### Honest assessment (QMC)

- At $d = 2$ and $d = 4$, certified root remainder-and-carry chains ($b = 1$, equivalent to
  Kronecker–Weyl sequences $\{k\sqrt{p_j}\}$) match Halton closely and beat Monte Carlo by
  $30\times$–$46\times$.
- At $d = 16$ and $d = 32$ ($N = 16{,}384$), root-chain QMC outperforms unscrambled Halton by
  **$6.2\times$–$10.0\times$** and Monte Carlo by **$60\times$–$93\times$**, because unscrambled
  Halton suffers from prime-base correlation in high dimensions.
- **Caveat:** Kronecker sequences $\{\{k\sqrt{p_j}\}\}$ are classical in QMC literature
  (Niederreiter, Dick–Pillichshammer), and scrambled Sobol/Halton sequences are stronger
  baselines than unscrambled Halton. Moreover, the integrand evaluation here is empirical
  `float64` over exact quantized integer coordinates
  $b_{k,p} = \operatorname{isqrt}(k^2 p Q^2) \bmod Q$ ($Q = 2^{53}$).
- **Uniform $N$-independent quantization bound (exact quantized coordinates):**
  For the current implementation using exact quantized coordinates
  $\widetilde{x}_{k,j} = u_{k,j}/Q$ with $u_{k,j} = \operatorname{isqrt}(k^2 p_j Q^2) \bmod Q$
  ($Q = 2^{53}$), every coordinate error satisfies $|x_{k,j} - \widetilde{x}_{k,j}| < 1/Q$,
  yielding the $N$-independent bound
  $$|I_N - \widetilde{I}_N| \le \frac{2(d+2)}{Q}\left(H_{d+2} - \frac{3}{2}\right)$$
  ($\le 7.98\times 10^{-15}$ at $d = 16$, $\le 1.98\times 10^{-14}$ at $d = 32$).
- **Exact rational Genz oracle:** `_root_chain_qmc_exact_rational_error` evaluates the
  quantized Genz average purely in exact integers via
  $$\widetilde{I}_N = \frac{\sum_{k=1}^{N} \prod_{j=1}^{d} \left(|4 u_{k,j} - 2Q| + jQ\right)}{N\, Q^d\, (d+1)!},$$
  eliminating floating-point rounding on the reference integrand. Before considering a
  standalone paper, a follow-up study should benchmark against scrambled Sobol /
  Owen-scrambled nets across all six Genz families.
