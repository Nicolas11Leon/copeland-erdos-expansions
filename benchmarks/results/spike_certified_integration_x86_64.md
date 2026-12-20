# Certified Integration Spike: 1D `tanh-sinh` on `Ball` and Kronecker-Sequence QMC via Certified Root Remainder-and-Carry Chains (B4.3 Part 1, #361)

This Phase 1 spike evaluates two experimental integration directions on `x86_64` (Intel Core
i5-10300H, 8 logical threads, Linux, release build) with reproducible harnesses and no external
C dependencies:

1. **1D `tanh-sinh` quadrature over `ceexp_core::ball::Ball`** (`rust/ceexp_core/examples/bench_quadrature_spike.rs`)
   comparing 1-thread vs deterministic 8-thread evaluation (bit-for-bit identical reduction)
   and cutoff scaling ($T = 3.0$ vs $T = 4.0$) with certified continuous tail bounds
   (verified in CI via `ceexp_core::ball::certified_neg_log10_tenths`);
2. **Deterministic QMC in dimensions $d = 2 \dots 32$** (`benchmarks/bench_qmc_rootchains.py`,
   tested by `tests/test_qmc_spike.py`) comparing the **classical Kronecker sequence**
   $x_{k,j} = \{k \sqrt{p_j}\}$ (equidistributed by Weyl's criterion and Besicovitch's linear
   independence theorem over $\mathbb{Q}$), evaluated through Paper 9's **certified root
   remainder-and-carry quantization ($b = 1$)**, against unscrambled Halton and pseudo-random
   Monte Carlo, with an exact `Fraction` oracle (`--verify`).

---

## 1. 1D `tanh-sinh` quadrature on `Ball` (1-thread vs 8-thread deterministic)

Command:

```bash
cd rust && cargo run --release -p ceexp_core --example bench_quadrature_spike
```

Every row asserts `res_1t == res_mt` (exact bit-for-bit equality under fixed left-to-right
index reduction order `-n_half..=n_half`).

| Integral on $[0, 1]$ | Bits | Cutoff $T$ | Nodes | 1-thread | 8-thread (speedup) | Observed diff vs. exact |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| $\int_0^1 \frac{4}{1+x^2}\,dx = \pi$ | 128 | 3.0 | 49 | 5.79 ms | 1.79 ms (3.23×) | $\sim 13.8$ digits |
| $\int_0^1 e^x\,dx = e - 1$ | 128 | 3.0 | 49 | 7.01 ms | 2.07 ms (3.39×) | $\sim 14.1$ digits |
| $\int_0^1 \frac{1}{\sqrt{x}}\,dx = 2$ (sing.) | 128 | 3.0 | 49 | 5.28 ms | 1.64 ms (3.21×) | $\sim 6.9$ digits |
| $\int_0^1 \ln(x)\,dx = -1$ (log sing.) | 128 | 3.0 | 49 | 6.04 ms | 1.92 ms (3.14×) | $\sim 13.2$ digits |
| $\int_0^1 \frac{4}{1+x^2}\,dx = \pi$ | 256 | 3.0 | 97 | 14.26 ms | 4.39 ms (3.25×) | $\sim 13.2$ digits |
| $\int_0^1 e^x\,dx = e - 1$ | 256 | 3.0 | 97 | 18.76 ms | 5.11 ms (3.67×) | $\sim 13.5$ digits |
| $\int_0^1 \frac{1}{\sqrt{x}}\,dx = 2$ (sing.) | 256 | 3.0 | 97 | 14.27 ms | 3.93 ms (3.63×) | $\sim 6.6$ digits |
| $\int_0^1 \ln(x)\,dx = -1$ (log sing.) | 256 | 3.0 | 97 | 17.34 ms | 4.97 ms (3.49×) | $\sim 12.6$ digits |
| $\int_0^1 \frac{4}{1+x^2}\,dx = \pi$ | 256 | 4.0 | 129 | 19.15 ms | **5.33 ms (3.59×)** | **$\sim 34.9$ digits** |
| $\int_0^1 e^x\,dx = e - 1$ | 256 | 4.0 | 129 | 26.01 ms | **6.96 ms (3.74×)** | **$\sim 38.2$ digits** |
| $\int_0^1 \frac{1}{\sqrt{x}}\,dx = 2$ (sing.) | 256 | 4.0 | 129 | 19.35 ms | **5.26 ms (3.68×)** | **$\sim 19.0$ digits** |
| $\int_0^1 \ln(x)\,dx = -1$ (log sing.) | 256 | 4.0 | 129 | 23.41 ms | **6.22 ms (3.77×)** | **$\sim 36.7$ digits** |

### Certified continuous tail integrals outside $[a, 1 - a]$

With $a = 1 / (1 + \exp(\pi \sinh T))$, the omitted continuous tails are evaluated in `Ball`
and formatted strictly via pure-integer outward certification ($A^{10}\cdot 10^k \le B^{10}$
on the exact dyadic upper bound $U = A/B$, zero `f64` in any `<=` bound):
- $\int_0^a x^{-1/2}\,dx + \int_{1-a}^1 x^{-1/2}\,dx = 2\sqrt{a} + 2(1 - \sqrt{1-a})$,
- $\int_0^a (-\ln x)\,dx + \int_{1-a}^1 (-\ln x)\,dx = a(1 - \ln a) + a + (1-a)\ln(1-a)$.

| Cutoff $T$ | Certified $a \le$ | Continuous tail ($1/\sqrt{x}$) | Continuous tail ($-\ln x$) |
| ---: | :--- | :--- | :--- |
| 3 | $10^{-13.6}$ (`811144091 * 2^-75`) | $\le 10^{-6.5}$ (`659908882 * 2^-51`) | $\le 10^{-12.1}$ (`823110552 * 2^-70`) |
| 4 | $10^{-37.2}$ (`666609679 * 2^-153`) | $\le 10^{-18.3}$ (`598233523 * 2^-90`) | $\le 10^{-35.2}$ (`903399888 * 2^-147`) |

This confirms why halving $h$ at fixed $T = 3.0$ saturates at $\sim 6.6$/$12.6$ digits, while
extending $T$ to $4.0$ (129 nodes) lifts accuracy to $\sim 19.0$/$36.7$ digits in 5.3–7.0 ms on
8 threads.

### Honest assessment (1D `tanh-sinh`)

- **What works:** Deterministic multi-threaded `Ball` evaluation gives an exploratory
  `~3.1×–3.9×` speedup range across repeated runs on 8 logical threads with bit-identical
  results and clean handling of endpoint singularities (single-run values fluctuate by ~±10 %
  without an idle A/A gate; `bench_quadrature_spike.rs` now includes 5 alternated rounds with
  an explicit A/A control column for Phase 2 confirmation).
- **What remains for Phase 2 of #361 (before graduating to a public API):**
  1. Combine the continuous tail bound above with an explicit verified discretization remainder
     bound (e.g., certified bound on the transformed second derivative or complex-strip
     Petras–Johansson bound) summed outward with `Ball` arithmetic radius.
  2. Benchmark at matched precision against `mpmath`, `SciPy`, and `Arb` (recording versions
     and failure cases on endpoint singularities).

---

## 2. Deterministic Kronecker-sequence QMC via certified root remainder-and-carry chains ($b = 1$, Paper 9)

The underlying quasi-Monte Carlo point set $(\{k \sqrt{p_1}\}, \dots, \{k \sqrt{p_d}\})_{k \ge 1}$
is the classical **Kronecker sequence** (whose uniform distribution on $[0, 1)^d$ follows from
Weyl's equidistribution criterion and Besicovitch's theorem on the $\mathbb{Q}$-linear
independence of square roots of distinct squarefree integers); Paper 9 supplies the exact
integer root remainder-and-carry quantization $u_{k,j} = \operatorname{isqrt}(k^2 p_j Q^2) \bmod Q$
($b = 1$) without floating-point accumulation drift.

Commands:

```bash
PYTHONPATH=src python benchmarks/bench_qmc_rootchains.py
PYTHONPATH=src python benchmarks/bench_qmc_rootchains.py --verify
PYTHONPATH=src python -m unittest tests/test_qmc_spike.py
```

Test integrand: $d$-dimensional Sobol–Genz product
$$g_d(x) = \prod_{j=1}^d \frac{|4 x_j - 2| + j}{1 + j}, \qquad \int_{[0,1]^d} g_d(x)\,dx = 1.$$

| Dim $d$ | Samples $N$ | Kronecker QMC (root-chain $b = 1$, `fsum`) | Halton QMC | Monte Carlo (5-seed RMSE) | Exact abs diff |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 1,024 | 5.084e-04 | 7.003e-04 | 4.856e-03 | 5.474e-17 |
| 2 | 4,096 | 2.056e-04 | 1.783e-04 | 4.700e-03 | 2.248e-17 |
| 2 | 16,384 | 3.897e-05 | 3.899e-05 | 1.797e-03 | 4.420e-17 |
| 4 | 1,024 | 1.280e-03 | 1.821e-03 | 1.317e-02 | 1.828e-17 |
| 4 | 4,096 | 3.705e-04 | 4.101e-04 | 5.973e-03 | 1.822e-17 |
| 4 | 16,384 | 6.994e-05 | 1.003e-04 | 2.060e-03 | 1.841e-17 |
| 8 | 1,024 | 1.358e-03 | 3.256e-03 | 1.072e-02 | 1.679e-18 |
| 8 | 4,096 | 5.436e-04 | 8.702e-04 | 6.236e-03 | 4.670e-18 |
| 8 | 16,384 | 1.559e-04 | 2.112e-04 | 4.342e-03 | 3.445e-17 |
| 16 | 1,024 | 2.228e-03 | 5.148e-03 | 1.003e-02 | 6.319e-17 |
| 16 | 4,096 | 7.318e-04 | 1.135e-03 | 6.516e-03 | 3.932e-17 |
| 16 | 16,384 | 5.096e-05 | 5.111e-04 | 3.068e-03 | 9.052e-18 |
| 32 | 1,024 | 2.612e-03 | 4.549e-03 | 1.377e-02 | 2.492e-19 |
| 32 | 4,096 | 8.461e-04 | 1.125e-03 | 9.365e-03 | 2.171e-17 |
| 32 | 16,384 | 6.942e-05 | 4.270e-04 | 6.453e-03 | 1.509e-18 |

### Honest assessment (QMC)

- Switching accumulation to `math.fsum` cuts the maximum exact discrepancy
  `abs(Fraction.from_float(fsum_err) - exact_q)` across all 15 `(d, N)` pairs from `7.642e-15`
  down to **`6.319e-17`**.
- Input validation enforces the mathematical equidistribution hypotheses explicitly:
  root-chain radicands must be integers $\ge 2$ with distinct squarefree cores $> 1$
  (rejecting perfect squares such as `[4, 9]` and dependent pairs such as `[2, 8]`),
  and Halton bases must be pairwise coprime (rejecting correlated bases such as `[2, 4]`,
  which yield exact bias $\frac{1}{24} - \frac{11}{6 N^2} + \frac{1}{3 N^3}$ on $g_2$ at $N = 4^m$).
- `_root_chain_qmc_exact_rational_error` returns an exact `Fraction` (converting to `float`
  only at table presentation) and is cross-checked by `tests/test_qmc_spike.py` against an
  independent factor-by-factor `Fraction` oracle.
- Uniform $N$-independent quantization bound on the exact quantized coordinates
  $\widetilde{x}_{k,j} = u_{k,j}/Q$ ($u_{k,j} = \operatorname{isqrt}(k^2 p_j Q^2) \bmod Q$, $Q = 2^{53}$):
  $$|I_N - \widetilde{I}_N| \le \frac{2(d+2)}{Q}\left(H_{d+2} - \frac{3}{2}\right)$$
  ($\le 7.98\times 10^{-15}$ at $d = 16$, $\le 1.98\times 10^{-14}$ at $d = 32$).
- **Remaining for Phase 2 of #361:** compare against scrambled Sobol, scrambled Halton, and
  all six Genz integrand families under matched computational budgets.
