# Papers 18–21 Deterministic Verifiers & OEIS Package Bundle (B5.2 part 1, #364)

- **ceexp version:** `4.2.0`
- **Verifiers bundle SHA-256:** `01b9dbbea4083e479028b9cf2fa7635bb12a9cf5595a69fa0aed51a09ca49510`
- **Full manifest SHA-256:** `3268c4b711ae9e50ffaf23760b9a7878976d7ee3a31990e7e50b3c725bd9b904`
- **Scope note:** Covers the 4 deterministic Papers 18–21 verifiers and OEIS package tracking only; full $10^9$ sweeps (§7–§8) remain tracked separately for Phase 2 of #364.

## 1. Papers 18–21 Deterministic Verifiers

| Paper | Verifier script | Return code | Lines | `stdout` SHA-256 |
| :--- | :--- | ---: | ---: | :--- |
| Paper 18 | `papers/bounded-decimal-irreducibles-and-coalescence/verify_paper18.py` | 0 | 9 | `f0d641f4186f022d67b217ae1e550a6d633d035cd1328a98ecce2d166d17b239` |
| Paper 19 | `papers/semiprime-zeros-mobius-teichmuller/verify_paper19.py` | 0 | 12 | `bf0d535d23d1beda290fbd188f68828b1413dd2461dc4f3715c10c2914684ea5` |
| Paper 20 | `papers/integral-sphere-packings-arithmetic/verify_paper20.py` | 0 | 8 | `53f90ca145211d46a49e63f4eacf3aecc0406e65e2aa9e1730eb72d57e3de6b5` |
| Paper 21 | `papers/power-towers-mobius-scaling/verify_paper21.py` | 0 | 10 | `79f3de8681837318bafb32b8567083d7fe3339ff9c676d874ad6eff074fc3748` |

## 2. OEIS Submission Package Status (#204)

- **A403095:** Approved in OEIS — Engel expansion of the Copeland-Erdos constant.
- **A403818:** Public status: Allocated in OEIS (public b-file pending editorial publication). Author submission: Proposed with 500-term b-file and standalone Python program. Local reproduction: 500 exact terms (`terms_sha256`: `3b7dfda54c1bdd0268819f69664f3ce8b3142f1c3f5d33a8727e2ced460a72eb`).
- **Ready drafts in `docs/oeis/`:** `docs/oeis/pierce_champernowne.md`, `docs/oeis/luroth_trap_family.md` (queued sequentially after A403818 publication).
