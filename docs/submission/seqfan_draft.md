# SeqFan / OEIS Draft: Engel expansion of the Copeland-Erdos constant

**Subject:** Proposed OEIS entry: Engel expansion of the Copeland-Erdos constant (A033308)

Hello SeqFan,

I would like to propose adding the **Engel expansion of the Copeland-Erdos constant** (`C = 0.23571113171923293137...`, A033308), analogous to the existing OEIS entry **A096166** (Engel expansion of Champernowne's constant A033307).

## Sequence (first terms)
```text
5, 6, 15, 15, 20, 360, 644, 807, 1508, 3651, 5342, 5617, 6876, 22401, 43622, 75387, 186209, 326745, 1035628
```

## Certification & Verification
- Using exact integer interval arithmetic (`[L, L + 10^-N]` with `N = 1,000,000` decimal digits, cross-checked against `N = 2,000,000` digits and Python `decimal` at `400,000` digits), **2,136 terms** are certified (`data/b_engel_copeland_erdos.txt`).
- A clean **1,000-term b-file** is prepared in `data/b_engel_copeland_erdos_1000.txt`.
- The same certification code reproduces A006784 (Engel of pi), A028254 (Engel of sqrt(2)), A006275 (Pierce of sqrt(2)-1), and A118323 (greedy Egyptian of Catalan's constant).

## Contrast with Champernowne (A096166)
Although both `C` and Champernowne's base-10 constant are normal in base 10, A096166 has 67 repetitions in its first ~1,000 certified terms (runs of `10` x 7 and `496` x 62), whereas the Engel expansion of `C` behaves like a typical real (`ln(a_k)/k -> 1`, only 1 repetition `[15, 15]` in the first 951 terms at `N = 200,000`).

Repository & paper (v0.3):
- https://github.com/Nicolas11Leon/copeland-erdos-expansions
- Author: Nicolas Leon Parra
