# Papers 18–21 Deterministic Verifiers & OEIS Package Bundle (B5.2 part 1, #364)

- **ceexp version:** `4.2.1`
- **Verifiers bundle SHA-256:** `0a0b075d70b06fc1f217b11b1be32065dc763546c5594c1cf54dfcbefc007767`
- **Full manifest SHA-256:** `dc0b01e19fc3b94acd36dba912b9f13579993edd2c807eab44e2b2dff616e4b2`
- **Scope note:** Covers the 4 deterministic Papers 18–21 verifiers and OEIS package tracking only; full $10^9$ sweeps (§7–§8) remain tracked separately for Phase 2 of #364.

## 1. Papers 18–21 Deterministic Verifiers

| Paper | Verifier script | Return code | Lines | `stdout` SHA-256 |
| :--- | :--- | ---: | ---: | :--- |
| Paper 18 | `papers/bounded-decimal-irreducibles-and-coalescence/verify_paper18.py` | 0 | 9 | `a179427e07917e34bdac3a21218eb961dff53b545d4751c1d8632d666fa490c1` |
| Paper 19 | `papers/semiprime-zeros-mobius-teichmuller/verify_paper19.py` | 0 | 13 | `962e04d8cbdfac665f764228e9e9b253d66aaac1a4b8b593d11086fe9a45680d` |
| Paper 20 | `papers/integral-sphere-packings-arithmetic/verify_paper20.py` | 0 | 8 | `8133d310bbdb140fe364f78d2469de6b6e8c96e8bdc3a2884a3ab2b4c583315d` |
| Paper 21 | `papers/power-towers-mobius-scaling/verify_paper21.py` | 0 | 11 | `0184d8fd23f713d29ae508d6a616c251b5ef1f1af87bd1f4240e7690ecc349ff` |

## 2. OEIS Submission Package Status (#204)

- **A403095:** Approved in OEIS — Engel expansion of the Copeland-Erdos constant.
- **A403818:** Public status: Allocated in OEIS (public b-file pending editorial publication). Author submission: Proposed with 500-term b-file and standalone Python program. Local reproduction: 500 exact terms (`terms_sha256`: `3b7dfda54c1bdd0268819f69664f3ce8b3142f1c3f5d33a8727e2ced460a72eb`).
- **Ready drafts in `docs/oeis/`:** `docs/oeis/pierce_champernowne.md`, `docs/oeis/luroth_trap_family.md` (queued sequentially after A403818 publication).
