# Taxonomy of the sequences studied

All objects start from the Copeland–Erdős constant `C = 0.2357111317…` (A033308) or from the
concatenation that defines it. "OEIS status" means an exact search of the first terms on the date
given; it shows that the sequence is not catalogued, not that it is interesting.

## A. Classical expansions of `C`

| Id | Sequence | Rule | First terms | Proved terms | OEIS status (2026-11-30) |
| :--- | :--- | :--- | :--- | ---: | :--- |
| A1 | Engel expansion | `aₖ = ⌈1/xₖ⌉`, `xₖ₊₁ = aₖxₖ − 1` | 5, 6, 15, 15, 20, 360, 644 | 2,136 | not found |
| A2 | Pierce expansion | `bₖ = ⌊1/xₖ⌋`, `xₖ₊₁ = 1 − bₖxₖ` | 4, 17, 35, 133, 611, 725 | 2,155 | not found |
| A3 | Greedy Egyptian fractions | `gₖ = ⌈1/xₖ⌉`, `xₖ₊₁ = xₖ − 1/gₖ` | 5, 29, 815, 725041 | 20 | not found |
| — | Continued fraction | — | 0, 4, 4, 8, 16, 18, 5, 1 | — | exists: A030168 |

## B. Block-wise unit-fraction expansions (working name: Nico León series)

One unit fraction per block of the concatenation. Three independent parameters:

| Parameter | Values studied |
| :--- | :--- |
| Block rule | whole prime (`prime`); one digit at a time (`digit`); last digit `p mod b` (`mod_base`); digital root `1 + (p − 1) mod (b − 1)` (`digital_root`) |
| Carry of the error | debt carry `⌈·⌉` (`ceil`); signed carry with nearest integer (`signed`); no carry, each block on its own (`none`) |
| Base | 2, 3, 5, 10, 16 (any base is supported) |

Canonical member: `prime`, `ceil`, base 10 — denominators 5, 34, 179, 1426, 87867, 7691935, …
The `digit`, `mod_base` and `digital_root` rules are the variants in the author's notes (decomposing a
prime into its digits instead of using the whole prime; using the last digit; using the digital root).

Measured over 38 combinations (`experiments/results/series/variants_38.txt`, 800 primes each):

- precision between 1.997 and 2.004 digits per accumulated digit;
- rounding factor `uₖ`: among the 68 uniformity tests (chi-square and Kolmogorov–Smirnov on the 34
  non-degenerate combinations) five p-values are below 0.05, the smallest 0.007, which is consistent with
  chance (Bonferroni threshold 0.05/68 ≈ 0.00074);
- no OEIS match for the 14-term prefixes, except the degenerate base-2 `digit` and `mod_base` cases,
  whose denominators are powers of 2 (the `mod_base` one is already catalogued).

## C. Prime-concatenation residue (working name: Nicolian residue)

| Id | Sequence | First terms | Notes |
| :--- | :--- | :--- | :--- |
| C1 | `r(n) = 10^d(n) mod pₙ` | 0, 1, 0, 4, 1, 9, 2, 7, 12, 16 | equals the centred rounding error of the `none` variant of B (paper: "the residue is the rounding error") |
| C2 | `r_b(n) = b^{d_b(n)} mod pₙ`, `b = 2…16` | base 2: 0, 1, 3, 2, 5, 12, 9 | quadratic character `(b/pₙ)^{d_b(n)}`; all values are squares for square `b` |
| C3 | `n` such that `r(n) = 1` | 2, 5, 24, 58, 233, 598, 614, 4397 | `⇔ ord_{pₙ}(10) ∣ d(n)`; expected count `Σ 1/ord` |

C1 was submitted to the OEIS as A402968 and declined ("not of general interest"); the A-number was
recycled. See `submission/lessons-learned.md`.

## D. Out of scope for this repository

The author's private notes also study prime gaps over several steps, the mod-30 wheel, 210-wide prime
matrices and CRT "cubes". Those topics overlap with known results (Chebyshev bias, jumping champions)
and are not part of this publication.
