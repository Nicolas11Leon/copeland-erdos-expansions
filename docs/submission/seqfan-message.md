# Draft message for the SeqFan mailing list

**Subject:** Engel, Pierce and greedy Egyptian-fraction expansions of the Copeland-Erdős constant

Dear SeqFans,

The OEIS has the decimal expansion (A033308) and the continued fraction (A030168) of the
Copeland-Erdős constant 0.2357111317..., but, as far as I can find, not its Engel, Pierce or greedy
Egyptian-fraction expansions, which exist for constants such as Pi (A006784), sqrt(2) (A028254,
A006275) and Catalan's constant (A118323).

I computed them from 10^6 digits of the constant. Every term is proved correct by an interval
argument in exact arithmetic (the reals sharing the first k terms form an interval, and both ends of
the interval given by the known digits have the same k terms), and is cross-checked at twice the
precision and with a second arithmetic engine. The same code reproduces A006784, A028254, A006275,
A262597, A118323, A030168, A033308 and A068670. The Engel expansion of the Champernowne number is
already A096166. For the Engel expansion of C this gives 2,136 certified terms (1,000-term b-files
are prepared for both Engel and Pierce), starting 5, 6, 15, 15, 20, 360, 644, 807, 1508, 3651, ...

Would these be welcome as OEIS entries? I would submit the Engel expansion first and the others only
if it is accepted. Code (ceexp v1.0.0 on PyPI), b-files and the paper are archived at
https://doi.org/10.5281/zenodo.24693622.

Thank you,
Nicolás León Parra
