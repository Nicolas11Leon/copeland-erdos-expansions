# Research Campaigns

Reproducible computational campaigns of the papers, each in a folder of its own with a manifest that seals its results by SHA-256 digests and a report rendered from that manifest alone. A test of the suite checks that the manifest is consistent and that the report matches it; the script of each campaign recomputes everything with `--check`.

| Folder | Campaign | Script |
| :--- | :--- | :--- |
| `semiprime_zeros_base2/` | Census of the semiprime zeros `g_2(pq) = 0` of Paper 19 (`LP26s`), Phase 2 of #363 (#448) | `scripts/census_semiprime_zeros.py` |
| `omega_blc/` | Rigorous bounds `[L_T, U_T]` on Tromp's halting probability of binary lambda calculus and the expansions they certify, section 7 of `docs/plans/RAMAS_ESTUDIO_FUTURO.md` (#449) | `scripts/omega_blc.py` |
| `r21_euler_bricks/` | Every primitive Euler brick of R^{2,1} with largest edge at most `10^9`, its regime and the perfect-cuboid check, section 8 of the same plan (#449) | `scripts/sweep_r21_bricks.py` |

The manifests and the reports name ceexp 4.1.0, the version that the development tree carried when the campaigns ran; the three scripts ship from 4.2.0 on. The digests leave that field out.

The certificates of Campaign §6 and of the bundle of Papers 18–21 stay in `docs/auditorias/`, where `tests/test_campaign_consolidation.py` and `tests/test_fdr_sieve.py` read them.
