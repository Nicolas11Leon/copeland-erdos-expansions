# Bounds on Tromp's halting probability of binary lambda calculus (#449, section 7)

Every input stream explored lazily up to 34 bits read and 1,000 reduction steps per branch with `scripts/omega_blc.py` (ceexp 4.1.0), in 1024 partitions by the first 10 bits: 84,335,487 nodes, 106,581,023 steps, 13,695.131 s of work.

- **Lower bound** `L_T = 657064931/8589934592` = 0.076492425
- **Upper bound** `U_T = 1349594007/17179869184` = 0.078556710
- Width 0.002064285: 0.002029134 needs more than 34 bits, 0.000035151 more than 1,000 steps.

Tromp's table bounds it by `.000100011 < Omega_lambda < .0010101` (binary), 0.068359 to 0.164063.

## The machine

Tromp's universal machine `U` of binary lambda calculus: a program is the code of a de Bruijn term (`1^(n+1) 0` for the index `n`, `00` for an abstraction, `01` for an application) followed by the data it reads, `U` applies the term to the rest of the input, a list of booleans (`0` is `\x y. x`, `1` is `\x y. y`), and a free index diverges when used. A program halts when `U (p : z) = <M, z>`: the result is a pair whose second component is exactly the input left unread. Each stream is explored lazily, a bit read only when the head reduction needs it, so a leaf after `d` reads has measure `2^-d`: `HALT` when the head normal form is `\f. f X Y` and `Y` reduces to the deepest tail of the input, never applied; `FAIL` when a free index reaches the head, the shape is any other, `Y` reduces to anything else, or the machine repeats a state; undecided past the bits or steps above. `L_T` is the measure of `HALT`, `U_T` one minus that of `FAIL`. `tests/test_omega_blc.py` checks the halting programs of Tromp's table and confirms every `HALT` and `FAIL` leaf of small explorations with an independent normal-order reducer.

## Certified expansions of every real in [L_T, U_T]

| Expansion | Terms |
| :--- | :--- |
| continued_fraction | [0] |
| engel | none |
| pierce | none |
| luroth | none |

The first partial quotient lies between 12 and 13: [L_T, U_T] holds 1/13, where the first terms of every expansion change.
From 33 to 34 bits the lower bound rose by 2.43e-05 and the upper one fell by 2.24e-04.

## Bounds by bits read

| Bits | L_T | U_T | Width |
| ---: | ---: | ---: | ---: |
| 4 | 0.062500000 | 0.312500000 | 0.250000000 |
| 5 | 0.062500000 | 0.281250000 | 0.218750000 |
| 6 | 0.062500000 | 0.218750000 | 0.156250000 |
| 7 | 0.062500000 | 0.187500000 | 0.125000000 |
| 8 | 0.066406250 | 0.167968750 | 0.101562500 |
| 9 | 0.068359375 | 0.152343750 | 0.083984375 |
| 10 | 0.070312500 | 0.137695312 | 0.067382812 |
| 11 | 0.071289062 | 0.127929688 | 0.056640625 |
| 12 | 0.072265625 | 0.118408203 | 0.046142578 |
| 13 | 0.072875977 | 0.111572266 | 0.038696289 |
| 14 | 0.073608398 | 0.105468750 | 0.031860352 |
| 15 | 0.074035645 | 0.101440430 | 0.027404785 |
| 16 | 0.074447632 | 0.097625732 | 0.023178101 |
| 17 | 0.074737549 | 0.094581604 | 0.019844055 |
| 18 | 0.075065613 | 0.091751099 | 0.016685486 |
| 19 | 0.075296402 | 0.089672089 | 0.014375687 |
| 20 | 0.075510979 | 0.087829590 | 0.012318611 |
| 21 | 0.075646400 | 0.086407185 | 0.010760784 |
| 22 | 0.075781107 | 0.085071325 | 0.009290218 |
| 23 | 0.075894356 | 0.083992362 | 0.008098006 |
| 24 | 0.076009750 | 0.083021760 | 0.007012010 |
| 25 | 0.076096326 | 0.082244545 | 0.006148219 |
| 26 | 0.076171547 | 0.081558779 | 0.005387232 |
| 27 | 0.076227985 | 0.080988638 | 0.004760653 |
| 28 | 0.076282725 | 0.080470104 | 0.004187379 |
| 29 | 0.076330179 | 0.080033261 | 0.003703082 |
| 30 | 0.076374947 | 0.079646025 | 0.003271078 |
| 31 | 0.076410776 | 0.079319832 | 0.002909055 |
| 32 | 0.076442113 | 0.079030358 | 0.002588245 |
| 33 | 0.076468086 | 0.078780498 | 0.002312412 |
| 34 | 0.076492425 | 0.078556710 | 0.002064285 |

Digest of the manifest: `a5c311e12d0c6194d1a5f34209a63fdf309d6c35d9d43db6393212ef20bdffd2`.
