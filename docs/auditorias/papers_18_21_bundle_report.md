# Papers 18–21 Deterministic Verifiers & OEIS Package Bundle (B5.2 part 1, #364)

- **ceexp version:** `4.0.0`
- **Verifiers bundle SHA-256:** `a849f20b01d7c5269fa4fd039f70b03113ca264d6e2cf7efc0b75f24b18c9ed4`
- **Full manifest SHA-256:** `b1ec5cf491abcf3f4e416193a4ed3dd784adb91abc32b8df38278511fad70a9d`
- **Scope note:** Covers the 4 deterministic Papers 18–21 verifiers and OEIS package tracking only; full $10^9$ sweeps (§7–§8) remain tracked separately for Phase 2 of #364.

## 1. Papers 18–21 Deterministic Verifiers

| Paper | Verifier script | Return code | Lines | `stdout` SHA-256 |
| :--- | :--- | ---: | ---: | :--- |
| Paper 18 | `papers/bounded-decimal-irreducibles-and-coalescence/verify_paper18.py` | 0 | 9 | `e15d35fbbdae68c06a644850ce323d8c21bf0d2c13366edfd075653dd0e86904` |
| Paper 19 | `papers/semiprime-zeros-mobius-teichmuller/verify_paper19.py` | 0 | 12 | `9428cd53c67bdd83c5b7b963f30fdd8bfdba3dfbd38e6ecfbeee030bb9693b57` |
| Paper 20 | `papers/integral-sphere-packings-arithmetic/verify_paper20.py` | 0 | 8 | `8bef7ccbccabea9187b8e13a961769d2b207cd8eb9ba0cfb146fb0eeda6a064b` |
| Paper 21 | `papers/power-towers-mobius-scaling/verify_paper21.py` | 0 | 10 | `2a283f80ccf19badba43753a6854fc4b3f36355619e476e124eb91260225c5af` |

## 2. OEIS Submission Package Status (#204)

- **A403095:** Approved in OEIS — Engel expansion of the Copeland-Erdos constant.
- **A403818:** Public status: Allocated in OEIS (public b-file pending editorial publication). Author submission: Proposed with 500-term b-file and standalone Python program. Local reproduction: 500 exact terms (`terms_sha256`: `3b7dfda54c1bdd0268819f69664f3ce8b3142f1c3f5d33a8727e2ced460a72eb`).
- **Ready drafts in `docs/oeis/`:** `docs/oeis/pierce_champernowne.md`, `docs/oeis/luroth_trap_family.md` (queued sequentially after A403818 publication).
