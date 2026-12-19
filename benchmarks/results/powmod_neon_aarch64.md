# `powmod_batch` with NEON on aarch64 (B1.3 part b, #350)

Part (b) of #350 asked for a version of `powmod_batch` for aarch64. It was to be
dispatched only if it beat the scalar version under the A5.2 protocol, by more than 1 %,
confirmed.

The NEON version, in `rust/ceexp_asm/src/arch/aarch64/powmod.rs`:
- is 1.75× to 4.2× faster wherever its bounds admit the moduli, on both CPUs of the runner;
- costs 0.3 % to 0.4 % where they do not, below the noise threshold of the protocol (1 %),
  and only for positions `n` of `2^47` and more.

**It is in the table of level `baseline`.**

## Method

The example `powmod_bench` of `ceexp_asm` ran on the `ubuntu-24.04-arm` runner of GitHub (rustc 1.100.0), in a temporary job of the CI of #380. The pool behind that runner mixes processors: the first measurement got a Neoverse-V3, the second a Neoverse-N2.
- **Lanes.** They are made as `power_residue_batch` of `ceexp_core` makes them: `base^n mod m` for consecutive `n` from `2^k`, with `m` the odd part of `n` when it is not 1.
  - Calls of 256 lanes, 65,536 lanes per timing.
- **Tables.** Each level runs through its own table (`dispatch::kernels_for`).
  - The scalar table runs twice, the second time as an A/A control.
- **Rounds.** 11 rounds; each round times every entry once, in one order and then in the other. Each entry keeps its best.
- **Checks.** Every result is checked against the scalar version.
- **Confirmation.** The whole run repeats in the same job, so the second run confirms the first.

## Results

Times in ns per lane; the ratios are the scalar time over the other.

**First measurement**, Neoverse-V3 (the CI of `15a17b4`; two runs, the second in brackets):

| base, `n` from | scalar | scalar, A/A | NEON | A/A ratio | scalar / NEON |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 2, 2^20 | 116.1 | 116.0 | 27.9 | 1.001 (1.000) | 4.163 (4.176) |
| 2, 2^30 | 162.6 | 162.7 | 39.3 | 0.999 (1.000) | 4.136 (4.153) |
| 2, 2^40 | 203.2 | 203.4 | 50.8 | 0.999 (0.999) | 4.004 (4.029) |
| 2, 2^48 | 236.8 | 236.8 | 59.9 | 1.000 (1.000) | 3.949 (3.957) |
| 10, 2^20 | 48.7 | 48.7 | 27.8 | 1.000 (1.000) | 1.748 (1.757) |
| 10, 2^30 | 69.2 | 69.2 | 39.3 | 1.000 (1.000) | 1.762 (1.767) |
| 10, 2^40 | 91.8 | 91.8 | 50.8 | 1.000 (1.000) | 1.808 (1.812) |
| 10, 2^47 | 102.0 | 102.0 | 102.4 | 0.999 (0.999) | 0.996 (0.996) |

**Second measurement**, Neoverse-N2, after the check of the moduli was moved before the
writing of the block (the CI of `0dbc8da`; two runs, the second in brackets):

| base, `n` from | scalar | scalar, A/A | NEON | A/A ratio | scalar / NEON |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 2, 2^20 | 115.6 | 115.6 | 28.7 | 1.000 (0.999) | 4.028 (4.039) |
| 2, 2^30 | 160.5 | 160.3 | 39.5 | 1.001 (1.000) | 4.063 (4.067) |
| 2, 2^40 | 201.5 | 201.5 | 50.3 | 1.000 (1.000) | 4.002 (4.008) |
| 2, 2^48 | 233.9 | 233.8 | 59.0 | 1.000 (0.999) | 3.961 (3.965) |
| 10, 2^20 | 54.1 | 54.1 | 28.7 | 1.000 (1.001) | 1.888 (1.893) |
| 10, 2^30 | 76.9 | 77.0 | 39.4 | 1.000 (1.000) | 1.951 (1.953) |
| 10, 2^40 | 102.9 | 102.9 | 50.3 | 1.000 (1.000) | 2.046 (2.048) |
| 10, 2^47 | 114.5 | 114.6 | 114.9 | 0.999 (0.999) | 0.997 (0.996) |

### Reading the results

**The last row.** For base 10 from `n = 2^47`, the residue of the base times the moduli
is `2^50` or more, so every group takes the scalar version. That row came out 0.3 % to
0.4 % slower in all four runs:
- it is below the noise threshold of the A5.2 protocol (1 %);
- base 10 reaches it only for positions `n` of about `2^46.8` and more, base 2 only from
  `2^49`, far beyond the lengths that `ceexp` computes.

The first measurement suggested that the cause was the block of 1,280 bytes, written
before its moduli were checked. The moduli are now checked first, but the second
measurement shows the same difference, so that was not the cause. It was not traced
further. One difference in structure remains: the NEON version hands each rejected group
of 32 to the scalar version in a call of its own, where the scalar table takes all 256
lanes in one call.

**Base 2 against base 10.** The NEON version takes the same time for every base, since
each bit costs the same. The scalar version differs:
- on both CPUs of the runner, its powering by doublings for base 2 is slower than its
  powering by windows for base 10, at `2^20`:
  - 2.4× on the Neoverse-V3 (116.1 against 48.7 ns);
  - 2.1× on the Neoverse-N2 (115.6 against 54.1 ns);
- on the i5-10300H it is the other way round (92.5 against 121.3 ns, below).

That is why base 2 gains more. The anomaly of the scalar doubling path on aarch64 predates
this work and stays a finding for a later ticket. Wherever the NEON version applies, base 2
no longer takes that path: base 2 needs moduli below `2^49`.

**Check of the harness on x86_64.** The same example on the i5-10300H (local, AVX2 and
FMA):
- the A/A ratios are within 0.7 %;
- the FMA version of 4.0.0 is 4.6× to 7.8× faster than the scalar one.

## Correctness

- **Bounds.** The comment of the module proves them:
  - `|q - P/n| < 1/2 + 3/8 + 2^-50` for `P/n < 2^50`;
  - both `fmls` give their results exactly;
  - the powers stay in `(-n, n)`.
- **Under QEMU (aarch64).** All 8 tests of `powmod_batch` pass:
  - 3 unit tests (1,024 proptest cases);
  - 5 parity tests (256 cases), with the edge test extended to the bound `2^50 / b`.
- **The CI of #380:**
  - the fuzz job on `ubuntu-24.04-arm` goes through every level with guard pages, the NEON version included;
  - the suite runs on Linux aarch64 and on macOS arm64 with the wheel;
  - all 32 jobs of the first measurement passed.
