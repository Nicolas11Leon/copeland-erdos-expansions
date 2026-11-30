# Lessons from the first OEIS submissions (A402968, A402969)

Both drafts were declined on 2026-11-30 as "not of general interest" and their A-numbers were
recycled. Editor comments received:

| Editor | Comment | Lesson |
| :--- | :--- | :--- |
| Michel Marcus | "ceil should be ceiling" | Follow OEIS notation: `ceiling`, `floor`. |
| Michel Marcus | "needs keyword more" / "needs more terms" | Give at least three lines of DATA, a b-file, and the keyword `more` when terms are hard to compute. |
| Michel Marcus | "A068670 xref should be added (d(n))"; "you should say somewhere that d(n) is A068670(n)" | Define auxiliary functions through existing A-numbers and cross-reference them. |
| Michel Marcus | "the 2nd comment is not a comment about this sequence but a comment about d(n)" | Comments must be about the sequence itself. |
| Joerg Arndt | "complete nonsense" / "straight reject" | A composition of unrelated operations is read as arbitrary. Prefer objects with established analogues. |
| Michael De Vlieger | "Recycled: not of general interest" | Novelty is necessary but not sufficient. |

## Rules adopted for every future submission

1. Submit only sequences with an existing analogue in the OEIS (for example "Engel expansion of Pi",
   A006784) or with a theorem that gives them meaning.
2. One sequence at a time. Wait for the outcome and apply every editor request before the next one.
3. Neutral names. No eponyms chosen by the author.
4. No empirical claims in COMMENTS (for example "appears uniformly distributed"). Empirical material
   goes to the paper, which is linked.
5. A self-contained program that has been executed, a b-file of at least 1,000 terms when feasible,
   OEIS notation, the right keywords and cross-references to every A-number used.
6. Ask on the SeqFan mailing list before submitting when interest is uncertain.
7. A citable deposit with a DOI must exist first, so that priority does not depend on the OEIS.
