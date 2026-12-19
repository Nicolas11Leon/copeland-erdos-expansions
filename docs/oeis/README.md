# OEIS submission drafts and tracking

Estado de borradores y envíos a la OEIS (actualizado conforme el autor revisa y envía cada entrada de forma secuencial).

Searches were made on oeis.org on the dates of the work session by querying the first terms of each sequence. Placeholder `A000000` marks the numbers OEIS will assign. Cross-referenced A-numbers (A033308, A096166, A001601, A000051, A191690) were checked to exist.

| Candidate | Source | Status | File |
|---|---|---|---|
| Engel expansion of the Copeland-Erdos constant | paper | aprobada en OEIS (`A403095`) | [engel_copeland_erdos.md](engel_copeland_erdos.md) |
| Pierce expansion of the Copeland-Erdos constant | paper | propuesta en OEIS (`A403818`, b-file 500 términos) | [pierce_copeland_erdos.md](pierce_copeland_erdos.md) |
| Pierce expansion of the Champernowne constant (base 10) | paper | nueva | [pierce_champernowne.md](pierce_champernowne.md) |
| Engel expansion of the Champernowne constant | paper | ya en OEIS A096166 | [engel_champernowne.md](engel_champernowne.md) |
| Engel run R(b) = b - 3 | paper | trivial (b-3); sugerencia de comentario en A096166 | [engel_champernowne.md](engel_champernowne.md) |
| Luroth expansion of sqrt(m^2-1)-(m-1), m = 2, 3, 5, 9 (m = 2^r+1) | paper3 | nueva (4 entradas) | [luroth_trap_family.md](luroth_trap_family.md) |
| D_m(m) = ((m-2)m^m+1)/(m-1) (bottleneck constant) | paper2 | ya en OEIS A191690 | (no draft) |
| L_max(m) = D_m(m) + 5 = 19, 176, 2349, 37330, 686291, 14380476 | paper2 | sin coincidencia en OEIS; solo formula derivada de A191690 (sugerencia: comentario en A191690, no entrada nueva) | (no draft) |
| lcm(1..D_m(m)) | paper2 | solo a(3) = 360360 es de tamano razonable; no apto como secuencia | (no draft) |

Guarantee: all data are exact (integer or Fraction); Engel/Pierce terms are interval-certified prefixes (not floating point). Programs use only the standard library.
