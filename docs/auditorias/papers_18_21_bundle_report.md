# Papers 18–21 Deterministic Verifiers & OEIS Package Bundle (B5.2 part 1, #364)

- **ceexp version:** `4.2.0`
- **Verifiers bundle SHA-256:** `80ff57140d35913ad6b82c69755d7c7551a9abe62c9c6bf169e638a2a5769aba`
- **Full manifest SHA-256:** `7bc19adfa52e993ca7bff56929d0c4f5066886e4ac5126107634b36dd007f157`
- **Scope note:** Covers the 4 deterministic Papers 18–21 verifiers and OEIS package tracking only; full $10^9$ sweeps (§7–§8) remain tracked separately for Phase 2 of #364.

## 1. Papers 18–21 Deterministic Verifiers

| Paper | Verifier script | Return code | Lines | `stdout` SHA-256 |
| :--- | :--- | ---: | ---: | :--- |
| Paper 18 | `papers/bounded-decimal-irreducibles-and-coalescence/verify_paper18.py` | 0 | 9 | `f0d641f4186f022d67b217ae1e550a6d633d035cd1328a98ecce2d166d17b239` |
| Paper 19 | `papers/semiprime-zeros-mobius-teichmuller/verify_paper19.py` | 0 | 13 | `0508553da5246c242421a711c0f60e6a798572c2835c0736b4d1a6609f3b9046` |
| Paper 20 | `papers/integral-sphere-packings-arithmetic/verify_paper20.py` | 0 | 8 | `c9393a2e0d4e0550d83ef40c32cdf15576ed21a2e5e53f1d70b46a3350692583` |
| Paper 21 | `papers/power-towers-mobius-scaling/verify_paper21.py` | 0 | 11 | `1e76c1e7339f06f3520d466616f0937e72415d65d46f0eb0caa28205f5d34549` |

## 2. OEIS Submission Package Status (#204)

- **A403095:** Approved in OEIS — Engel expansion of the Copeland-Erdos constant.
- **A403818:** Public status: Allocated in OEIS (public b-file pending editorial publication). Author submission: Proposed with 500-term b-file and standalone Python program. Local reproduction: 500 exact terms (`terms_sha256`: `3b7dfda54c1bdd0268819f69664f3ce8b3142f1c3f5d33a8727e2ced460a72eb`).
- **Ready drafts in `docs/oeis/`:** `docs/oeis/pierce_champernowne.md`, `docs/oeis/luroth_trap_family.md` (queued sequentially after A403818 publication).
