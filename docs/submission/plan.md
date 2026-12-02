# Publication and review plan

Each stage has an entry condition (gate). A stage starts only when its gate is met.

| Stage | Action | Gate to start | Who | Expected duration |
| :--- | :--- | :--- | :--- | :--- |
| 0 | Internal review: tests pass, every number in the paper matches a log in `experiments/results/`, PDF builds, author reads and approves the text | — | author | 1–3 days |
| 1 | Make the repository public; create GitHub release; archive it on Zenodo to obtain a DOI — **done: v1.0.0 (`doi:10.5281/zenodo.24693622`), PyPI `ceexp 1.0.0`** | stage 0 approved | author (Zenodo account) | 1 day |
| 2 | Post `seqfan-message.md` to the SeqFan mailing list and wait for replies | DOI available | author | 1–2 weeks |
| 3 | OEIS: submit **only** the Engel expansion of `C` (`oeis-drafts.md`, entry 1) with its b-file | positive or neutral SeqFan feedback | author (OEIS account) | until the editors decide |
| 4 | OEIS: Pierce expansion, then the greedy expansion, one at a time | previous entry approved | author | sequential |
| 5 | MathOverflow: post `mathoverflow-question.md` | DOI available (can run in parallel with 2–4) | author | — |
| 6 | Journal: submit the paper to the *Journal of Integer Sequences* (refereed, open access). Alternative: arXiv, which requires an endorser for a first submission | stages 3–5 have produced feedback that is incorporated | author | months |

## Rules (see `lessons-learned.md`)

- Do not resubmit the residue (A402968) in its previous form. Consider it again only if an editor or
  a SeqFan reply shows interest, and then as the sequence C3 of `../taxonomy.md`, whose definition has a
  number-theoretic meaning.
- Answer every editor comment on the draft page the same day when possible, applying the change
  before replying.
- Keep the AUTHOR line and the paper author list as decided by the author.
- If a journal or archive requires a statement about software or tools used, follow its policy.

## Stage 0 checklist

- [x] `PYTHONPATH=src python3 -W error::DeprecationWarning:ceexp -m unittest discover -s tests` passes on Python 3.11, 3.12 and 3.13 (CI) and inside the extracted PyPI `sdist`.
- [x] `experiments/certify_expansions.py` log shows the agreement of the three checks.
- [x] Each table in the paper cites the file it comes from (and compiles with 0 LaTeX warnings / 0 overfull boxes).
- [x] The b-files start at `n = 1` and contain only certified terms (including 1,000-term Engel and Pierce b-files).
- [x] The OEIS drafts use `ceiling`/`floor`, list every A-number used in CROSSREFS, and their program has been run and verified against `data/b_*.txt`.
- [x] No unproven statement is presented as a theorem; heuristics are labelled as such.
- [ ] The author has completed the final read of the camera-ready `v1.0.0` PDF before external submission.
