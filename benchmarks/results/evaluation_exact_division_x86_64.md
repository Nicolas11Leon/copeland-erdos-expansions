# Bidirectional exact division and short products: evaluation (B1.3 part a, #350)

Part (a) of #350 asked whether two classical refinements of the division in
`rust/ceexp_core/src/bigint/div.rs` would win more than 1 %, confirmed, in the kernels of
`zeta` and `gcd`:

- Jebelean's bidirectional exact division, which computes the low half of an exact quotient
  by Hensel's method from the bottom and the high half by ordinary division from the top;
- Mulders' short product, which forms only the high or the low half of a product.

Neither can, on these kernels. **No new path is dispatched, and the division of 4.0.0 is
unchanged.**

## Method

Machine: Intel Core i5-10300H, release profile, at `4ade8e0` (qa after 4.0.0). The
measurements came from temporary timers placed around the calls in question, removed
afterwards; this is the profiling method of #349, since `perf` is not available on this
machine. Other programs loaded it during the runs, so the totals are higher than those of
`telemetry_v4.0.0.md`. The shares are what matters here.

## `zeta`: the Euler–Maclaurin kernel

This is the kernel `zeta_em_cold` of `examples/telemetry.rs`: `zeta_interval(3, digits=3000)`
with the Bernoulli table emptied first. It took 745 ms in one run, of which the table of
`B_{2j}` (1,792 steps) took 301 ms:

| Part of a step | Time | Share of the kernel |
| :--- | ---: | ---: |
| Recurrence of the tangent numbers (`add_mul_limbs`) | 271 ms | 36 % |
| gcd of the numerator with `4^j - 1` | 18.6 ms | 2.5 % |
| Two exact divisions by that gcd | 11.3 ms | **1.5 %** |

Even if the exact divisions took no time at all, the kernel would gain 1.5 %. These
divisions also have a shape for which the bidirectional method saves nothing. At
`j = 1,500` the divisor (the gcd) has 45 limbs and the quotient about 350. The method halves
the quadratic term when the quotient and the divisor are about as long as each other,
because each half of the quotient then needs only half of the divisor. When the quotient is
much longer than the divisor, every limb of the quotient takes a full row of the divisor,
whichever end it comes from.

## `gcd`

The kernel `gcd` of the telemetry takes the gcd of two random integers of the same length:

| Limbs | Total | Divisions inside the gcd | Share |
| ---: | ---: | ---: | ---: |
| 10,000 | 61.3 ms | 0.1 ms in 448 calls | 0.16 % |
| 103,810 (2·10^6 digits) | 1,109 ms | 1.5 ms in 5,530 calls | **0.14 %** |

The gcd divides only in two places:
- in the Euclid steps of the half-gcd (`division_step`): one division per step, whose
  quotient here is about one limb;
- in the Euclid steps of its main loop (`remainder`), which it takes when the half-gcd makes
  no progress or the smaller operand fits two limbs. None of these runs took one.

It never divides exactly.

## Short products

The engine has no consumer for a short product. Burnikel and Ziegler's division forms the
remainder, so it needs the full products of each quotient block by the divisor. The
half-gcd multiplies its matrices in full. No Newton reciprocal, whose iterations are where
short products usually pay, exists in the division of 4.0.0.

## Decision

The bound on the gain is 1.5 % on `zeta`, and only if exact division were free; on `gcd`
it is 0.14 %. The shapes of the exact divisions also rule out the bidirectional method.
Implementing either refinement could not clear the threshold of #350 (> 1 %, confirmed under
the A5.2 protocol), so neither is implemented.

Parts (b) and (c) of #350 are not covered here and need other hardware: `powmod_batch` with
NEON on aarch64, and `powmod_batch_ifma` against `powmod_batch_fma` on a processor with
AVX-512 IFMA. The i5-10300H has no AVX-512, and Intel SDE emulates it without giving times.
