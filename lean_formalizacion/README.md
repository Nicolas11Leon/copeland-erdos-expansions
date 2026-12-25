# Lean formalization of Papers 1–25

This folder holds the Lean 4 formalization, built on Mathlib, that the companion manuscripts of
`ceexp` cite. Papers 1–4 and 6–25 each have a file; Paper 5 is the software paper and states no
theorems. The section *Formal verification* of each manuscript says which statements, or which steps
of a statement, are checked here. A statement whose title carries the note "(Lean)" is formalized in
full; a note such as "(Lean: (1))" names the parts that are.

| File | Manuscript |
|---|---|
| `LeanFormalizacion/P1.lean` | `paper/expansions-copeland-erdos.tex` |
| `LeanFormalizacion/P2.lean` | `paper2/luroth-mbonacci-concatenations.tex` |
| `LeanFormalizacion/P3.lean` | `paper3/luroth-traps-laurent-duality.tex` |
| `LeanFormalizacion/P4.lean` | `paper4/residues-resonances-extinction.tex` |
| `LeanFormalizacion/P6.lean` | `paper6/prime-root-remainder-chains.tex` |
| `LeanFormalizacion/P7.lean` | `paper7/modular-residue-operators.tex` |
| `LeanFormalizacion/P8.lean` | `papers/mobius-teichmuller-anti-sequences/mobius-teichmuller-anti-sequences.tex` |
| `LeanFormalizacion/P9.lean` | `papers/sigmadelta-hyperuniformity-droot-stars/sigmadelta-hyperuniformity-droot-stars.tex` |
| `LeanFormalizacion/P10.lean` | `papers/almost-prime-expansions-and-lcm-extinction/almost-prime-expansions-and-lcm-extinction.tex` |
| `LeanFormalizacion/P11.lean` | `papers/multiplicative-fibonacci-concatenations/multiplicative-fibonacci-concatenations.tex` |
| `LeanFormalizacion/P12.lean` | `papers/prime-power-residue-conservation/prime-power-residue-conservation.tex` |
| `LeanFormalizacion/P13.lean` | `papers/prime-gap-root-carry-locking/prime-gap-root-carry-locking.tex` |
| `LeanFormalizacion/P14.lean` | `papers/polytope-volumes-borwein-integrals-and-polygon-locking/polytope-volumes-borwein-integrals-and-polygon-locking.tex` |
| `LeanFormalizacion/P15.lean` | `papers/radical-copeland-erdos-embeddings/radical-copeland-erdos-embeddings.tex` |
| `LeanFormalizacion/P16.lean` | `papers/tau-r-records-and-decimal-rings/tau-r-records-and-decimal-rings.tex` |
| `LeanFormalizacion/P17.lean` | `papers/positional-stretching-and-modular-thermometry/positional-stretching-and-modular-thermometry.tex` |
| `LeanFormalizacion/P18.lean` | `papers/bounded-decimal-irreducibles-and-coalescence/bounded-decimal-irreducibles-and-coalescence.tex` |
| `LeanFormalizacion/P19.lean` | `papers/semiprime-zeros-mobius-teichmuller/semiprime-zeros-mobius-teichmuller.tex` |
| `LeanFormalizacion/P20.lean` | `papers/integral-sphere-packings-arithmetic/arithmetic-dynamics-integral-sphere-packings.tex` |
| `LeanFormalizacion/P21.lean` | `papers/power-towers-mobius-scaling/power-tower-transcendence-and-mobius-scaling.tex` |
| `LeanFormalizacion/P22.lean` | `papers/prime-purity-windows-base-b-irreducibles/prime-purity-windows-base-b-irreducibles.tex` |
| `LeanFormalizacion/P23.lean` | `papers/graded-base-b-irreducibles-unit-mirror/graded-base-b-irreducibles-unit-mirror.tex` |
| `LeanFormalizacion/P24.lean` | `papers/hereditary-base-b-irreducibles-antiprimes/hereditary-base-b-irreducibles-antiprimes.tex` |
| `LeanFormalizacion/P25.lean` | `papers/universal-liouville-towers-and-hcn-congruences/universal-liouville-towers-and-hcn-congruences.tex` |

Toolchain: Lean `v4.37.1` (`lean-toolchain`) and Mathlib `v4.37.1` (`lakefile.toml`, pinned in
`lake-manifest.json`).

## Checking

```bash
cd lean_formalizacion
lake exe cache get
lake build
scripts/check_axioms.sh P1
```

`lake exe cache get` downloads the compiled Mathlib (several gigabytes). `lake build` must finish
without errors and without `sorry`. `scripts/check_axioms.sh PXX` prints `#print axioms` for every
theorem of `LeanFormalizacion/PXX.lean` and fails on `sorryAx` or on any axiom other than `propext`,
`Classical.choice` and `Quot.sound`; no file uses `native_decide`.

This build is not part of the continuous integration of `ceexp`, because it needs the Mathlib cache;
it is run by hand before a release of the manuscripts.
