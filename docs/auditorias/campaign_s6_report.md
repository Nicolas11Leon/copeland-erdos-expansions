# Campaign §6 Consolidation & Two-Phase Anti-Mirage Sieve Report (B5.1, #363)

- **ceexp version:** `4.0.0`
- **Sieve SHA-256:** `c6bffae7f89b93930e33abadbb0c0b50eed3b2c4312a7d4e748814beffe05bbc`

## 1. Verifier Digests (Deterministic Exact Oracles)

| Script | Return code | Lines | `stdout` SHA-256 |
| :--- | ---: | ---: | :--- |
| `papers/semiprime-zeros-mobius-teichmuller/verify_paper19.py` | 0 | 12 | `9428cd53c67bdd83c5b7b963f30fdd8bfdba3dfbd38e6ecfbeee030bb9693b57` |
| `papers/power-towers-mobius-scaling/verify_paper21.py` | 0 | 10 | `2a283f80ccf19badba43753a6854fc4b3f36355619e476e124eb91260225c5af` |

## 2. Two-Phase Sieve Classification (Proved vs. Confirmed vs. Noise)

| ID | Classification | Phase-1 $p$ | BH $q$ | Phase-2 $p$ | Description |
| :--- | :--- | ---: | ---: | ---: | :--- |
| `P19-THM-WIEFERICH` | **PROVED_THEOREM** | 0.000e+00 | 0.000e+00 | 0.000e+00 | g_b(p^2)=0 iff p is base-b Wieferich for prime p > b (Paper 19 Thm 2.1) |
| `P19-COR-COPRIME-ORD` | **PROVED_THEOREM** | 0.000e+00 | 0.000e+00 | 0.000e+00 | g_b(pq)=0 (p,q>b) => gcd(ord_p(2), ord_q(2))=1 and d^2 CRT classes (Paper 19 Cor 2.3) |
| `P21-THM-LIOUVILLE` | **PROVED_THEOREM** | 0.000e+00 | 0.000e+00 | 0.000e+00 | Power-tower series S_A = sum_{n in A} n^{-n} is Liouville/transcendental under Paper 21 Thm 2.2 divisibility and growth hypotheses |
| `P21-THM-MOBIUS-EXACT` | **PROVED_THEOREM** | 0.000e+00 | 0.000e+00 | 0.000e+00 | Exact Mobius partial-quotient ratio g^2/(b*s^2) on base-b power towers (Paper 21 Thm 3.1) |
| `S6-STAT-MOD4-HOLDOUT` | **STATISTICAL_NOISE** | 8.288e-01 | 8.288e-01 | 8.118e-01 | Disjoint holdout check on odd prime mod-4 excess (expected noise on disjoint tail) |

## 3. Open Conjectures (Separated from Proved Theorems)

- Infinitude of base-$b$ Wieferich primes and semiprime zeros $g_b(pq) = 0$ for fixed $b$ (Paper 19).
- Infinitude of super-Wieferich primes and full density characterization of squarefree $g_b(pqr) = 0$.
- Non-boundedness of partial quotients of $\sigma_k$ beyond certified finite exponential injections (Paper 21).
