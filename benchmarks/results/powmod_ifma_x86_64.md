# `powmod_batch` with AVX-512 IFMA against FMA on x86_64 (B1.3 part c, #350)

Part (c) of #350 asked for `powmod_batch_ifma` to be timed against `powmod_batch_fma` on a
processor with AVX-512 IFMA, if one was available. Under the criterion of #350, a path is
dispatched only if it wins under the A5.2 protocol, by more than 1 %, confirmed.

On the five processors with IFMA that GitHub's runners gave, the IFMA version took 2.22 to
4.61 times as long as the FMA version, at every position, for both bases, in both runs:
- 2.22 to 3.15 times as long for the base 2, which it powered by doublings;
- 3.36 to 4.61 times as long for the base 10.

**It is removed. Level `avx512` takes the FMA version, as level `avx2` does.**

## Method

No machine at hand has IFMA: the i5-10300H has no AVX-512, and Intel SDE emulates IFMA
without its timing. GitHub's hosted x86_64 runners draw from a pool of processors, some
of which have it: in the CI of #384 (run 50448909911), the job `platforms`, which prints
`limb_bench` on every runner, had found IFMA on a Linux runner and on a Windows one.

- **Jobs.** A temporary workflow ran eight jobs of one matrix, each on its own runner (run
  50631817879, on commit `d8d24bf`; `e304389` replays that commit on `bc1ada7`, the `qa` of
  #393, and the commit of this report removes the workflow).
  - Five jobs got a processor with IFMA.
  - The other three, all AMD EPYC 7763 without AVX-512, recorded only their CPU.
- **Program.** Each job with IFMA built the examples `powmod_bench` and `limb_bench` of
  `ceexp_asm` (rustc 1.100.0, release profile, no `target-cpu`). It ran `powmod_bench`
  twice, so that the second run confirms the first, then `limb_bench` once.
- **Lanes.** As in part (b) (`powmod_neon_aarch64.md`): those that `power_residue_batch`
  makes, `base^n mod m` for consecutive `n` from `2^k`, with `m` the odd part of `n` when
  it is not 1.
  - Calls of 256 lanes, 65,536 lanes per timing.
  - Bases 2 and 10, from `n = 2^20` to `2^48` (base 10: `2^47`).
- **Tables.** Each level runs through its own table (`dispatch::kernels_for`).
  - Level `avx2` holds the FMA version, and level `avx512` held the IFMA version.
  - The scalar table runs twice, the second time as an A/A control.
- **Rounds.** 11 rounds; each round times every entry once, in one order and then in the
  other. Each entry keeps its best.
- **Checks.** Every result is checked against the scalar version.

## Runners

| Job | CPU | Family, model, stepping | Hypervisor | vCPUs | IFMA |
| ---: | :--- | :--- | :--- | ---: | :--- |
| 1 | Intel(R) Xeon(R) 6975P-C | 6, 173, 1 | KVM | 4 | yes |
| 2 | AMD EPYC 9V45 96-Core Processor | 26, 2, 1 | Microsoft | 4 | yes |
| 3 | INTEL(R) XEON(R) PLATINUM 8573C | 6, 207, 2 | Microsoft | 4 | yes |
| 4 | AMD EPYC 9V74 80-Core Processor | 25, 17, 1 | Microsoft | 4 | yes |
| 5 | AMD EPYC 7763 64-Core Processor | 25, 1, 1 | Microsoft | 4 | no |
| 6 | INTEL(R) XEON(R) PLATINUM 8573C | 6, 207, 2 | Microsoft | 4 | yes |
| 7 | AMD EPYC 7763 64-Core Processor | 25, 1, 1 | Microsoft | 4 | no |
| 8 | AMD EPYC 7763 64-Core Processor | 25, 1, 1 | Microsoft | 4 | no |

The names, families and models are those that `lscpu` printed on each runner.

## Results

Times in ns per lane, from the first run. IFMA / FMA is the time of the IFMA version over
that of the FMA version: above 1, the IFMA version is slower.

**Job 1**, Intel(R) Xeon(R) 6975P-C (two runs, the second in brackets):

| base, `n` from | scalar | scalar, A/A | FMA | IFMA | A/A ratio | IFMA / FMA |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2, 2^20 | 49.2 | 49.4 | 11.9 | 26.4 | 0.996 (0.999) | 2.22 (2.25) |
| 2, 2^30 | 70.4 | 70.0 | 15.5 | 35.7 | 1.005 (0.996) | 2.30 (2.29) |
| 2, 2^40 | 91.1 | 91.1 | 19.2 | 44.7 | 1.000 (1.000) | 2.33 (2.35) |
| 2, 2^48 | 108.0 | 108.1 | 22.1 | 51.8 | 1.000 (0.999) | 2.34 (2.36) |
| 10, 2^20 | 51.7 | 51.7 | 11.8 | 39.9 | 0.998 (1.000) | 3.38 (3.38) |
| 10, 2^30 | 74.7 | 74.8 | 15.6 | 53.8 | 0.999 (0.998) | 3.45 (3.45) |
| 10, 2^40 | 92.1 | 91.9 | 19.2 | 68.3 | 1.002 (1.000) | 3.56 (3.55) |
| 10, 2^47 | 103.6 | 103.4 | 21.7 | 78.0 | 1.002 (0.999) | 3.59 (3.59) |

**Job 2**, AMD EPYC 9V45 96-Core Processor (two runs, the second in brackets):

| base, `n` from | scalar | scalar, A/A | FMA | IFMA | A/A ratio | IFMA / FMA |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2, 2^20 | 34.7 | 34.7 | 7.6 | 21.4 | 1.000 (1.000) | 2.82 (2.76) |
| 2, 2^30 | 50.5 | 50.9 | 10.4 | 30.9 | 0.992 (1.006) | 2.97 (2.92) |
| 2, 2^40 | 63.9 | 63.9 | 12.4 | 38.2 | 1.001 (1.001) | 3.08 (3.05) |
| 2, 2^48 | 75.4 | 75.5 | 14.2 | 44.7 | 0.999 (0.980) | 3.15 (3.08) |
| 10, 2^20 | 40.9 | 40.8 | 7.6 | 31.0 | 1.003 (1.004) | 4.08 (3.91) |
| 10, 2^30 | 59.1 | 59.2 | 10.0 | 43.1 | 0.999 (1.001) | 4.31 (4.27) |
| 10, 2^40 | 75.5 | 75.1 | 12.6 | 56.7 | 1.005 (0.995) | 4.50 (4.44) |
| 10, 2^47 | 87.3 | 86.9 | 14.5 | 66.9 | 1.005 (0.999) | 4.61 (4.56) |

**Job 3**, INTEL(R) XEON(R) PLATINUM 8573C (two runs, the second in brackets):

| base, `n` from | scalar | scalar, A/A | FMA | IFMA | A/A ratio | IFMA / FMA |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2, 2^20 | 53.2 | 53.2 | 12.6 | 28.9 | 0.999 (0.999) | 2.29 (2.30) |
| 2, 2^30 | 75.8 | 75.8 | 16.5 | 38.7 | 1.000 (1.000) | 2.35 (2.33) |
| 2, 2^40 | 98.3 | 98.4 | 20.4 | 48.6 | 0.999 (1.001) | 2.38 (2.37) |
| 2, 2^48 | 116.6 | 116.8 | 23.6 | 56.2 | 0.998 (1.002) | 2.38 (2.37) |
| 10, 2^20 | 56.1 | 56.1 | 12.6 | 43.4 | 1.000 (0.999) | 3.44 (3.41) |
| 10, 2^30 | 81.0 | 80.9 | 16.5 | 58.4 | 1.001 (1.001) | 3.54 (3.52) |
| 10, 2^40 | 99.4 | 99.6 | 20.4 | 74.0 | 0.997 (1.000) | 3.63 (3.61) |
| 10, 2^47 | 111.7 | 111.8 | 23.2 | 84.5 | 0.999 (1.002) | 3.64 (3.62) |

**Job 4**, AMD EPYC 9V74 80-Core Processor (two runs, the second in brackets):

| base, `n` from | scalar | scalar, A/A | FMA | IFMA | A/A ratio | IFMA / FMA |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2, 2^20 | 57.5 | 57.6 | 10.1 | 24.1 | 0.999 (0.999) | 2.39 (2.37) |
| 2, 2^30 | 83.3 | 83.3 | 13.0 | 32.8 | 0.999 (1.000) | 2.52 (2.50) |
| 2, 2^40 | 108.9 | 108.9 | 16.0 | 41.1 | 1.000 (1.000) | 2.57 (2.52) |
| 2, 2^48 | 127.9 | 127.9 | 18.3 | 47.8 | 1.000 (1.000) | 2.61 (2.59) |
| 10, 2^20 | 61.8 | 61.8 | 10.1 | 34.4 | 1.001 (1.011) | 3.41 (3.36) |
| 10, 2^30 | 90.1 | 90.0 | 13.1 | 47.2 | 1.001 (1.000) | 3.60 (3.60) |
| 10, 2^40 | 112.9 | 112.9 | 15.9 | 59.7 | 1.000 (0.999) | 3.75 (3.70) |
| 10, 2^47 | 128.3 | 128.5 | 18.0 | 69.0 | 0.999 (0.999) | 3.83 (3.79) |

**Job 6**, INTEL(R) XEON(R) PLATINUM 8573C (two runs, the second in brackets):

| base, `n` from | scalar | scalar, A/A | FMA | IFMA | A/A ratio | IFMA / FMA |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2, 2^20 | 63.9 | 63.9 | 15.6 | 38.1 | 1.000 (1.001) | 2.44 (2.27) |
| 2, 2^30 | 91.1 | 91.1 | 20.9 | 49.8 | 1.000 (1.002) | 2.38 (2.28) |
| 2, 2^40 | 118.1 | 118.2 | 25.8 | 61.6 | 0.999 (1.003) | 2.39 (2.29) |
| 2, 2^48 | 140.0 | 139.9 | 29.7 | 70.8 | 1.000 (1.001) | 2.38 (2.31) |
| 10, 2^20 | 68.7 | 68.6 | 15.6 | 55.9 | 1.001 (1.002) | 3.58 (3.41) |
| 10, 2^30 | 98.5 | 98.5 | 21.0 | 74.1 | 0.999 (1.000) | 3.53 (3.42) |
| 10, 2^40 | 120.5 | 120.4 | 25.8 | 92.8 | 1.000 (1.000) | 3.60 (3.49) |
| 10, 2^47 | 135.7 | 135.4 | 29.1 | 105.3 | 1.002 (1.000) | 3.62 (3.53) |

### Reading the results

- **Noise.** In 78 of the 80 cells, the scalar version against itself stayed within 1 %
  (0.99 to 1.01); the other two gave 0.980 and 1.011. The smallest difference between the
  two versions, a factor of 2.22, is far above that.
- **Confirmation.** On each runner, the second run gives the same order at every row. The
  ratio IFMA / FMA moves by at most 0.18 between the two runs.
- **Base 2 against base 10.**
  - The FMA version takes the same time for both bases, since each bit costs the same.
  - The IFMA version replaced the product by the base 2 with a doubling. Its base 10 took
    1.39 to 1.53 times as long as its base 2.
  - Even so, for the base 2 it took 2.22 to 3.15 times as long as the FMA version.
- **Against the scalar version.** On these processors, the FMA version is 4.11 to 7.13 times
  faster than the scalar one, and the IFMA version only 1.23 to 2.67 times faster.
- **Cause.** It was not traced: the jobs ran no profiler. One difference in structure stands
  out:
  - the FMA version powers 32 moduli side by side, on eight registers of four lanes, so
    that the processor overlaps eight dependent chains of products;
  - the IFMA version powered 8 moduli on two registers, and each Montgomery product in it
    is a chain of dependent `vpmadd52luq` and `vpmadd52huq`.

## Decision

Under the criterion of #350, the IFMA version cannot be dispatched: it is at least 2.22 times
slower than the FMA version everywhere it was timed. It leaves:
- the table of level `avx512`;
- the tree, with `rust/ceexp_asm/src/arch/x86_64/powmod.rs`;
- the tests aimed at its groups of eight below `2^52` (`powmod_batch_agrees_below_2_52` and
  `powmod_batch_agrees_at_the_edges` of `tests/parity.rs`).

Level `avx512` now takes the FMA version. The CI job `sde` runs the tests of `ceexp_asm` at
that level, on an emulated Ice Lake server and Sapphire Rapids, as at level `avx2`. ADR-0012
(decision 9) and `docs/native/contract.md` record the removal.

## `mul_basecase` with IFMA

The same jobs ran `limb_bench` once. When they ran, `mul_basecase` at level `avx512` took:
- the IFMA version for two operands of 32 to 128 limbs, admitted on a count of its
  instructions (ADR-0012, decision 9);
- the version of level `adx` below 32 limbs, as level `avx2` does at every length.

Time of the IFMA version over that of the `adx` version (above 1, the IFMA version is slower;
at 24 limbs both levels run the `adx` version):

| `n` | job 1 | job 2 | job 3 | job 4 | job 6 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 1.01 | 1.00 | 1.00 | 1.00 | 1.00 |
| 32 | 1.21 | 1.17 | 1.24 | 1.42 | 1.22 |
| 48 | 0.91 | 0.91 | 0.89 | 1.06 | 0.94 |
| 64 | 0.73 | 0.78 | 0.70 | 0.89 | 0.74 |
| 96 | 0.56 | 0.65 | 0.54 | 0.72 | 0.58 |
| 128 | 0.48 | 0.58 | 0.48 | 0.63 | 0.49 |

**Control.** Levels `adx` and `avx2` run the same version of `mul_basecase`, which gives an
A/A control: from 24 limbs on, their times agree within 0.997 to 1.004.

**Reading.**
- At 32 limbs, the IFMA version is 17 % to 42 % slower on all five processors.
- At 48 limbs, it is 6 % slower on the EPYC 9V74, and 6 % to 11 % faster on the other four.
- From 64 limbs on, it is faster on all five, by 1.13× to 2.1×.

A single sample of the job `platforms` in the CI of #384 had shown the same at 32 and 48
limbs: 616.8 against 424.4 ns, and 1,035.6 against 950.2 ns.

These are single runs, not confirmed by a second; the loss at 32 limbs holds on all five
processors and on the runner of #384. PR #398 moves the threshold to 64 limbs, the
shortest length measured at which the IFMA version wins on all five: it now takes two
operands of 64 to 128 limbs.

## Reproduce

The workflow is in the history of this change; the artifacts of the run stay on GitHub as
long as it keeps them.

```bash
git show e304389:.github/workflows/powmod-ifma.yml
gh run download 50631817879 --repo Nicolas11Leon/copeland-erdos-expansions --dir ifma
```

On a machine with IFMA, from `rust/`:

```bash
cargo run --release -p ceexp_asm --example powmod_bench
cargo run --release -p ceexp_asm --example limb_bench
```

After this change, `powmod_bench` shows a single vector version, the FMA one, at levels
`avx2` and `avx512`.
