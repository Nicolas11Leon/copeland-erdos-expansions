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

Phase 2 (§3, B4.3 part 2) measures both directions against mpmath, Arb (python-flint), SciPy and
scrambled Sobol' and Halton, and records the graduation decision of phase gate G-E4: **neither
direction graduates to a public API in 4.1.0; both stay spikes** (§3.4).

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

---

## 3. Phase 2: real data against mpmath, Arb, SciPy, Sobol' and Halton, and the decision (B4.3 part 2)

### 3.1 Method

- **Harness.** `benchmarks/bench_integration_harness.py` has two parts, `quad` and `qmc`.
  `tests/test_integration_harness.py` checks its parameters, its integrands, the Kronecker points and
  the exact integrals: the closed forms against a tensor Gauss–Legendre rule split at the kinks and jumps,
  and the corner peak against inclusion–exclusion. The `Ball` quadrature is the Rust example of §1.
- **Environment.** Intel Core i5-10300H (8 logical threads), Linux, Python 3.12.3. Python packages:
  mpmath 1.4.1 (gmpy2 backend), python-flint 0.9.0, SciPy 1.18.1, NumPy 2.5.5.
- **Load.** The load average was 1.3–2.6 during the runs. That is enough to move timings by about
  ±10 %, but not their orders of magnitude, which are what the decision rests on. Accuracies and
  errors do not depend on the load.

```bash
pip install numpy scipy mpmath python-flint
cd rust && cargo run --release -p ceexp_core --example bench_quadrature_spike && cd ..
PYTHONPATH=src python benchmarks/bench_integration_harness.py quad
PYTHONPATH=src python benchmarks/bench_integration_harness.py qmc
```

### 3.2 1D quadrature at the working precisions of the spike

The four integrals of §1, at 256 bits. The spike row is `T = 4`, 129 nodes, rerun in the same
session. "Correct digits" compares with the exact value; "certified" is what the returned enclosure
guarantees.

| Integral on $[0, 1]$ | `Ball` tanh-sinh spike, 1 / 8 threads | mpmath tanh-sinh, best (first call) | Arb `acb.integral`, best (first call) | SciPy `quad`, float64 |
| :--- | :--- | :--- | :--- | :--- |
| $4/(1+x^2)$ | 18.58 / 4.95 ms, 34.9 digits, not certified | 4.83 ms (20.47 ms), 77.5 digits | 257 µs (2.30 ms), **75.2 certified** | 5 µs, 16.0 digits |
| $e^x$ | 24.52 / 6.43 ms, 38.2 digits, not certified | 2.60 ms (11.40 ms), 77.4 digits | 73 µs (575 µs), **75.6 certified** | 4 µs, 16.3 digits |
| $1/\sqrt{x}$ | 18.67 / 5.04 ms, 19.0 digits, not certified | 29.67 ms (166.91 ms), 40.2 digits | on $[0, 1]$: no finite enclosure (279 ms); split: 30.56 ms, **74.3 certified** | 33 µs, 15.1 digits |
| $\ln x$ | 22.34 / 6.13 ms, 36.7 digits, not certified | 2.25 ms (11.96 ms), rounds to $-1$ exactly | on $[0, 1]$: no finite enclosure (290 ms); split: 19.93 ms, **74.3 certified** | 18 µs, 16.0 digits |

At 128 bits:

- **Spike** (`T = 3`, 49 nodes): 5.07–6.64 ms on 1 thread and 1.60–2.04 ms on 8, for 6.9–14.1 digits.
- **mpmath:** 39.0–39.2 digits in 0.94–2.13 ms on the analytic integrals. On $1/\sqrt{x}$, 20.9 digits in
  12.60 ms.
- **Arb:** 37.0–37.3 certified digits in 38–121 µs. On the two singular integrals, split, 36.0–36.1
  certified digits in 4.70–7.30 ms.

The full table, with the first calls and the error estimates, is printed by the `quad` part.

- **Arb's split.** On an integrand unbounded at 0, `acb.integral` over $[0, 1]$ returns
  `nan +/- inf`: it bounds the integrand on complex neighbourhoods of each piece, and no bound exists at
  the singularity. The harness integrates instead over $[2^{-(2p+8)}, 1]$ at $p$ bits and adds the exact
  integral over $[0, 2^{-(2p+8)}]$. This is the same treatment by known antiderivatives as the certified
  tails of §1.
- **Analytic integrands.** Arb is 72–336 times faster than the spike on one thread (19–88 times on 8),
  with twice the digits and an enclosure. The comparison is fair to the spike: it computes its nodes on
  every call, as Arb does on its first call, which is still 8–43 times faster.
- **mpmath.** It reaches the full working precision on the analytic integrands, with heuristic error
  estimates, in 1–5 ms after its first call.
- **Endpoint singularities.** These are the one place where the spike could stand apart, but it does not.
  On $1/\sqrt{x}$ it is limited to 19.0 digits at 256 bits, mpmath to 40.2, and Arb gives 74.3 certified
  digits only after the split. Two things cap the spike.
  - **Its cutoff `T`.** At `T = 4`, $a \le 10^{-37.2}$, so the omitted tail of $1/\sqrt{x}$ is up to
    $10^{-18.3}$; 77 digits would need $a \le 10^{-154}$.
  - **Its nodes.** They are computed as $(1 + \tanh u)/2$, which loses the relative precision of the
    nodes near 0. With 320 working bits at 256, the smallest node keeps about $320 - \pi \sinh(T)/\ln 2$
    bits: 196 at `T = 4`, and none from `T` ≈ 4.95. Cutoffs that small are therefore out of reach
    without raising the working precision.

  mpmath has a similar limit: its nodes are affine images of nodes on $[-1, 1]$, and it reaches about
  half the working precision on $1/\sqrt{x}$ (40.2 digits at 256 bits).

### 3.3 QMC on the six Genz families

The full grid of 120 cells (6 families, $d = 2, 4, 8, 16, 32$, $N = 2^{10}, 2^{12}, 2^{14}, 2^{16}$),
with the definitions and parameters, is in
[`spike_integration_genz_grid_x86_64.md`](spike_integration_genz_grid_x86_64.md). Every method sees
the same $N$ points per estimate.

| Lowest error in a cell | Oscillatory | Product peak | Corner peak | Gaussian | Continuous | Discontinuous | All |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Sobol' scrambled (RMSE) | 20 | 20 | 12 | 19 | 12 | 8 | **91** |
| Kronecker, root chains (deterministic) | 0 | 0 | 2 | 1 | 5 | 5 | 13 |
| Halton (deterministic) | 0 | 0 | 3 | 0 | 3 | 7 | 13 |
| Halton scrambled (RMSE) | 0 | 0 | 2 | 0 | 0 | 0 | 2 |
| Monte Carlo (RMSE) | 0 | 0 | 1 | 0 | 0 | 0 | 1 |
| Kronecker + random shift (RMSE) | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

- **Error against scrambled Sobol'.** The deterministic Kronecker error is a median 9.2 times that of
  scrambled Sobol' (0.16 to 1,963 times). Over random shifts, which give its typical error rather than
  one draw, it is 11.5 times (0.77 to 1,807 times). It is below Monte Carlo in 110 of the 120 cells.
- **By dimension.** At $N = 2^{16}$ the median errors over the six families are 1.1e-4 for Kronecker
  against 1.8e-7 for Sobol' at $d = 2$, and 1.2e-4 against 6.2e-5 at $d = 8$. At $d = 32$, Kronecker's
  3.7e-5 is below Sobol''s 5.9e-5, but its RMSE over shifts is 5.1e-4: the single deterministic draw
  was favourable.
- **Convergence.** The median slopes of $\log_2$ error against $\log_2 N$ are −1.06 for scrambled
  Sobol', −0.94 for scrambled Halton, −0.95 for Halton, −0.92 for Kronecker, −0.81 for Kronecker with
  shifts and −0.52 for Monte Carlo.
- **Corner peak at $d = 32$.** Its integral is $1.09 \times 10^{-9}$. Every method is off by 2.5 % to
  35 %. Unscrambled Halton is off by a factor of 827 to 52,900: its first points crowd the corner in the
  coordinates of large prime base.
- **Cost of exact coordinates.** The root chains make every coordinate exact to $2^{-53}$. They take 109 ms
  ($d = 2$) to 1,699 ms ($d = 32$) to generate 65,536 points. The same Kronecker points in float64,
  `(k * sqrt(p)) % 1`, take 2.1–22.6 ms, scrambled Sobol' 0.8–6.4 ms and scrambled Halton 64–282 ms. The
  float64 points differ from the exact ones by at most $1.2 \times 10^{-10}$, four orders of magnitude
  below the smallest Kronecker error of the grid ($2.6 \times 10^{-6}$).

### 3.4 Decision (phase gate G-E4)

**Neither direction graduates to a public API in 4.1.0. Both stay spikes;** their harnesses stay in
`benchmarks/` as reproducible evidence.

- **1D `tanh-sinh` on `Ball`.**
  - **Not certified.** Only the continuous tails are bounded. The discretization error is observed
    against the exact value, not bounded, so a public `ceexp` integral could carry no guarantee level.
  - **Already covered.** Arb returns certified enclosures 72–336 times faster on the analytic
    integrands, with twice the digits. mpmath already offers heuristic `tanh-sinh` to Python users, at
    full precision.
  - **Path to graduation.** Three changes would make it the one certified quadrature that handles endpoint
    singularities without a manual split, which neither Arb's default call nor mpmath does:
    1. a rigorous discretization bound, from the size of the integrand on a strip of the complex plane
       (as Arb bounds Gauss–Legendre on ellipses), which needs complex `Ball` arithmetic that `ceexp`
       lacks;
    2. nodes computed without cancellation near the endpoints ($x = 1/(1 + e^{-2u})$);
    3. an adaptive choice of `T` and `h`.

    That is new work, beyond 4.1.0.
- **Kronecker QMC by root chains.**
  - **No advantage.** Scrambled Sobol', a standard tool available in SciPy, has the lowest error in
    91 of 120 cells, with a median error 9 to 12 times lower. The exact coordinates cost 52 to 75 times
    the float64 points, which are already accurate far below every error measured.
  - **No bound.** No error bound comes with either sequence: Koksma–Hlawka needs a star discrepancy
    and a Hardy–Krause variation, and the harness computes neither.
  - **Path to graduation.** A measured advantage on some class of integrands, or a certified error
    bound. Neither exists today.
- **G-E4.**
  - *Zero escapes in `proptest` with 4,096+ cases:* the CI job `rigor` runs the `Ball` enclosure
    properties with `PROPTEST_CASES=4096`.
  - *Miri on `ball.rs`:* the CI job `miri` includes `ball`.
  - *A decision based on real data from the integration harness:* this section.

  The gate's three criteria are met. B4.1 part 2 (#405, the RAM of `Ball` sequences) closes the
  remaining DoD of B4.1.
