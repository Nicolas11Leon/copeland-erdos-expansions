# Campaign §6 Consolidation & Two-Phase Anti-Mirage Sieve Report (B5.1 part 1, #363)

- **ceexp version:** `4.1.0`
- **Sieve schema:** `v2` (`fdr_alpha = 1/20`, `holdout_alpha = 1/100`)
- **Sieve SHA-256:** `64ae514ffa5959655693eab6e969f5f58ca0fcec1cdfdf04d5b9db6889f87a80`
- **Empirical holdout sample:** discovery $N_1 = 17983$ ($2 < p \le 200{,}000$, $c_3 = 9006$), holdout $N_2 = 15876$ ($200{,}000 < p \le 400{,}000$, $c_3 = 7953$), two-sided normal approximation via `math.erfc`.
- **Scope note:** This consolidation covers the fast deterministic verifiers (`verify_paper19.py` up to $10^7$ and `verify_paper21.py`). The full partitioned $10^{10}+$ semiprime census remains open for Phase 2 of #363.

## 1. Verifier Digests (Deterministic Exact Oracles)

| Script | Scope | Return code | Lines | `stdout` SHA-256 |
| :--- | :--- | ---: | ---: | :--- |
| `papers/semiprime-zeros-mobius-teichmuller/verify_paper19.py` | fast verifier sweep up to 10^7 (full 10^10+ census tracked separately for Phase 2) | 0 | 12 | `51f6a71715061b027fb41e762a571935942fbee0896f2cd06c8fd43d39c18be5` |
| `papers/power-towers-mobius-scaling/verify_paper21.py` | exact verification of Paper 21 power-tower & Mobius theorems | 0 | 10 | `ff251aa1d56300a72b00632312468c0500675d01dbc710c957b10300f82ff740` |

## 2. Two-Phase Sieve Classification (Proved vs. Confirmed vs. Pending vs. Noise)

| ID | Classification | Phase-1 $p$ | BH $q$ | Phase-2 $p$ | Proof Ref / Description |
| :--- | :--- | ---: | ---: | ---: | :--- |
| `P19-INTRO-WIEFERICH` | **PROVED_THEOREM** | N/A | N/A | N/A | For integer base b >= 2 and prime p > b, `g_b(p^2) = 0` iff `b^(p-1) == 1 (mod p^2)` (p is base-b Wieferich) [papers/semiprime-zeros-mobius-teichmuller/semiprime-zeros-mobius-teichmuller.tex#sec:intro (Section 1; p > b essential)] |
| `P19-COR-COPRIME-ORD` | **PROVED_THEOREM** | N/A | N/A | N/A | For distinct odd primes p != q and `d = gcd(p-1, q-1)`: `g_b(pq) = 0` with `b < min(p, q)` implies `2^((p-1)/d) == 1 (mod p)`, `2^((q-1)/d) == 1 (mod q)`, and `gcd(ord_p(2), ord_q(2)) = 1`; across all residue classes `b mod pq`, the reciprocal CRT system has exactly `d^2` solutions iff both congruences `2^((p-1)/d) == 1 (mod p)` and `2^((q-1)/d) == 1 (mod q)` hold simultaneously (0 otherwise), and each representative in `2 <= b < min(p, q)` gives `g_b(pq) = 0` [papers/semiprime-zeros-mobius-teichmuller/semiprime-zeros-mobius-teichmuller.tex#cor:coprime-order (Corollary 2.3)] |
| `P21-THM-LIOUVILLE` | **PROVED_THEOREM** | N/A | N/A | N/A | Under the divisibility-chain and super-exponential growth hypothesis `Lambda = infinity` of Paper 21 Theorem 2.1 (and Corollary 2.2 for primorials and factorials), `S_A = sum_{n in A} n^(-n)` has exact Engel representation and is a Liouville transcendental number [papers/power-towers-mobius-scaling/power-tower-transcendence-and-mobius-scaling.tex#thm:power-tower (Theorem 2.1; Corollary 2.2 cor:liouville)] |
| `P21-THM-MOBIUS-ASYMPTOTIC` | **PROVED_THEOREM** | N/A | N/A | N/A | Under the hypotheses of Paper 21, Theorem 3.1, if `beta = b*alpha - r/s` (`gcd(r,s) = 1`, `s >= 1`), `g = gcd(b*s*p - r*q, s*q)` divides `b*s^2`, and the next partial quotient `A` of `alpha` satisfies `A > 2*b*s^2/g^2`, then the reduced transformed convergent has next partial quotient `B` with `B/A = g^2/(b*s^2) + O(1/A)` and exact integer bound `-2*b*s^2 < b*s^2*B - g^2*A < 2*g^2` [papers/power-towers-mobius-scaling/power-tower-transcendence-and-mobius-scaling.tex#thm:mobius-m01 (Theorem 3.1)] |
| `S6-STAT-MOD4-HOLDOUT` | **STATISTICAL_NOISE** | 8.288e-01 | 8.288e-01 | 8.118e-01 | Disjoint holdout check on odd prime mod-4 excess (two-sided normal approx., expected noise on disjoint tail) |

## 3. Open Conjectures (Separated from Proved Theorems)

- Infinitude of base-$b$ Wieferich primes and semiprime zeros $g_b(pq) = 0$ for fixed $b$ (Paper 19).
- Infinitude of super-Wieferich primes and full density characterization of squarefree $g_b(pqr) = 0$.
- Non-boundedness of partial quotients of $\sigma_k$ beyond certified finite exponential injections (Paper 21).
