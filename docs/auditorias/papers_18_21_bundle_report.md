# Papers 18–21 Deterministic Verifiers & OEIS Package Bundle (B5.2 part 1, #364)

- **ceexp version:** `4.1.0`
- **Verifiers bundle SHA-256:** `19abedec6f642cd1728251e83b164738f4b89f6f34f99bb3f21d65ba12486390`
- **Full manifest SHA-256:** `4ec2b99006faf8b07bfe4d7500c12666c32c1ae4c0b738ea1e919ee17d364ed8`
- **Scope note:** Covers the 4 deterministic Papers 18–21 verifiers and OEIS package tracking only; full $10^9$ sweeps (§7–§8) remain tracked separately for Phase 2 of #364.

## 1. Papers 18–21 Deterministic Verifiers

| Paper | Verifier script | Return code | Lines | `stdout` SHA-256 |
| :--- | :--- | ---: | ---: | :--- |
| Paper 18 | `papers/bounded-decimal-irreducibles-and-coalescence/verify_paper18.py` | 0 | 9 | `74e30a3a4d3aa664b7d447f81d991637a3595abb14cd2c1c930ca78b57a466d6` |
| Paper 19 | `papers/semiprime-zeros-mobius-teichmuller/verify_paper19.py` | 0 | 12 | `51f6a71715061b027fb41e762a571935942fbee0896f2cd06c8fd43d39c18be5` |
| Paper 20 | `papers/integral-sphere-packings-arithmetic/verify_paper20.py` | 0 | 8 | `f928ae5974da8344fd74056e2f9bf5e4a82aaf57898b9a7f18fb8274934b7cb4` |
| Paper 21 | `papers/power-towers-mobius-scaling/verify_paper21.py` | 0 | 10 | `ff251aa1d56300a72b00632312468c0500675d01dbc710c957b10300f82ff740` |

## 2. OEIS Submission Package Status (#204)

- **A403095:** Approved in OEIS — Engel expansion of the Copeland-Erdos constant.
- **A403818:** Public status: Allocated in OEIS (public b-file pending editorial publication). Author submission: Proposed with 500-term b-file and standalone Python program. Local reproduction: 500 exact terms (`terms_sha256`: `3b7dfda54c1bdd0268819f69664f3ce8b3142f1c3f5d33a8727e2ced460a72eb`).
- **Ready drafts in `docs/oeis/`:** `docs/oeis/pierce_champernowne.md`, `docs/oeis/luroth_trap_family.md` (queued sequentially after A403818 publication).
