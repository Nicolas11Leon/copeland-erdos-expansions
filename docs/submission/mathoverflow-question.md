# Draft question for MathOverflow

**Title:** Does normality of the Copeland–Erdős constant say anything about its Engel expansion?

**Tags:** nt.number-theory, normal-numbers, metric-number-theory, egyptian-fractions

**Body**

Let $C = 0.2357111317\ldots$ be the Copeland–Erdős constant, which is normal in base 10
(Copeland and Erdős, 1946). Write its Engel expansion
$C = \sum_{k\ge1} 1/(a_1a_2\cdots a_k)$ with $2 \le a_1 \le a_2 \le \cdots$.

For Lebesgue-almost every $x \in (0,1)$ one has $a_k(x)^{1/k} \to e$. Numerically, for $C$ I
find $\ln(a_k)/k = 0.840,\ 1.008,\ 1.016,\ 1.010$ at $k = 100, 500, 1000, 2000$
(2,136 certified terms from $10^6$ digits), close to the almost-everywhere value $1$; a real number with
$2\cdot10^6$ random digits gives $1.078,\ 0.994,\ 1.006,\ 1.032$.

1. Is anything known about the Engel (or Pierce) expansion of a number that is normal in some
   base? Does normality in base 10 imply, or fail to imply, $a_k^{1/k} \to e$?
2. Is there an explicit normal number whose Engel expansion is known to be atypical?

Data and code: https://doi.org/10.5281/zenodo.24693622.

*(Before posting: check the almost-everywhere statement and its attribution in the literature, and do
not post if the answer turns out to be standard.)*
