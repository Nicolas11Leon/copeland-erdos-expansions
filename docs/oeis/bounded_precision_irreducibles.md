# Drafts: bounded-precision irreducibles |D_k^(10)| and |D_k^(2)|

Status: NEW for both (queries `5,36,268,2105,17411,149348` and `1,2,4,7,14,25,48,90,173,327,629,1206` on oeis.org on 2026-12-22 returned no match). Drafts; the author must review and submit.

`D_k^(b)` is the set of numerators `m < b^k` such that the `k`-digit fraction `m / b^k` is not a product of two `k`-digit fractions `(a / b^k)(c / b^k)`, `1 <= a, c < b^k` (Paper 18). Paper 18 gives `|D_k^(10)|` for `k <= 7` and `|D_k^(2)|` at `k = 8, 12, 16` and `20` to `24`; `scripts/oeis_sequences.py` reproduces them and extends both, counting in segments of `[b^k / p_1, b^k)` the numerators `m = j q` that are reducible through a pair `(j, q)`, which happens when a divisor `g` of `b^k` with `g > j` and `q g < b^k` holds every prime of `b` dividing `q` to its full power. Base 2 adds the recursion over the odd numerators below. Its counts agree with the library's definition (`decimal_level_irreducibles`) in twelve bases for `b^k <= 3 * 10^6`. `a(8)` of base 10 agrees with the native kernel of `ceexp`, `a(8)` to `a(10)` agree when counted in segments of other sizes and with another split of the pairs `(j, q)` between the two loops, and base 2 agrees with the general count through `k = 30` and with other segments up to `36`.

## |D_k^(10)|, b-file `bfiles/b_level_irreducibles_base10.txt`

```
%S A000000 5,36,268,2105,17411,149348,1325321,11974762,109182494,1004786670
%N A000000 Number of m in [1, 10^k - 1] such that m*10^k is not a product a*c with 1 <= a, c < 10^k.
%C A000000 These m are the irreducibles of the k-digit decimals m/10^k of (0, 1) under multiplication: m/10^k is not (a/10^k)*(c/10^k). Equivalently, m*10^k has no divisor in the open interval (m, 10^k).
%C A000000 Every m < 10^k/2 is reducible, as m*10^k = (2m)*(10^k/2), so a(k) <= 10^k/2; a(k)/10^k = 0.5, 0.36, 0.268, 0.2105, 0.174, 0.149, 0.133, 0.120, 0.109, 0.1005 for k = 1..10.
%e A000000 a(1) = 5: 1*10 = 2*5, 2*10 = 4*5, 3*10 = 5*6 and 4*10 = 5*8 are products of two digits from 1 to 9, while 50, 60, 70, 80 and 90 are not.
%o A000000 (Python)
%o A000000 from math import gcd
%o A000000 def a(k, b=10):
%o A000000     N = b**k; red = bytearray(N)
%o A000000     for x in range(1, N):
%o A000000         s = N // gcd(x, N)  # x*c is a multiple of N exactly for c in s*Z
%o A000000         for c in range(s, N, s):
%o A000000             red[x * c // N] = 1
%o A000000     return N - 1 - sum(red[1:])
%o A000000 print([a(k) for k in range(1, 6)])
%Y A000000 Cf. the base-2 entry below.
%K A000000 nonn,base,more
%O A000000 1,1
```

## |D_k^(2)|, b-file `bfiles/b_level_irreducibles_base2.txt`

```
%S A000000 1,2,4,7,14,25,48,90,173,327,629,1206,2330,4502,8727,16937,32957,64179,125226,244533,
%T A000000 478218,935988,1834033,3596381,7058434,13862485,27245233,53580614,105435387,207585716,
%U A000000 408915977,805894331,1588980813,3134313427,6185004310,12209582005
%N A000000 Number of m in [1, 2^k - 1] such that m*2^k is not a product a*c with 1 <= a, c < 2^k.
%C A000000 Equivalently, m*2^k has no divisor in the open interval (m, 2^k).
%C A000000 a(k) = Sum_{i=1..k} b(i), where b(i) counts the odd such m for k = i: writing m = 2^j*m' with m' odd, m qualifies for k exactly when m' qualifies for k - j. An odd m > 1 qualifies for k exactly when 2^(k-1) < m < 2^k and no factorization m = s*t with s, t > 1 has bitlength(s) + bitlength(t) = k.
%e A000000 a(3) = 4: the m are 4, 5, 6 and 7, since 1*8 = 2*4, 2*8 = 4*4 and 3*8 = 4*6 are products of numbers below 8, and 32, 40, 48 and 56 are not.
%o A000000 (Python)
%o A000000 from math import gcd
%o A000000 def a(k, b=2):
%o A000000     N = b**k; red = bytearray(N)
%o A000000     for x in range(1, N):
%o A000000         s = N // gcd(x, N)
%o A000000         for c in range(s, N, s):
%o A000000             red[x * c // N] = 1
%o A000000     return N - 1 - sum(red[1:])
%o A000000 print([a(k) for k in range(1, 15)])
%Y A000000 Cf. the base-10 entry above.
%K A000000 nonn
%O A000000 1,1
```

Reference: Paper 18 of the ceexp series, "Bounded-Precision Decimal Irreducibles D_k^(b), Exact Semiprime Survival Dichotomies, and Algebraic Coalescence of Copeland-Erdos Expansions" (`papers/bounded-decimal-irreducibles-and-coalescence/`), Tables 1 and 2.
