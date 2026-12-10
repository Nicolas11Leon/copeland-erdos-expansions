# Drafts: Luroth expansion of sqrt(m^2-1) - (m-1) for m = 2, 3, 5, 9 (m = 2^r + 1)

Status: NEW for all four (queries on the first 12-14 terms each returned no match). Draft; the author must review and submit. Values are proved (not just computed): by the direct-entry theorem, for m = 2^r+1 the Luroth expansion is [2 (r+1 times), m+1, 2, 2, 2u_1^2, 2, 2, 2u_2^2, ...] with u_1 = m, u_{k+1} = 2u_k^2 - 1. Terms were verified against two independent exact computations (Fraction interval program below and exact arithmetic in Q(sqrt(m^2-1))); the first 17 terms agree with the paper's table for each m.

Luroth map: x in (1/a, 1/(a-1)] has digit a = floor(1/x)+1 and T(x) = a(a-1)x - (a-1).

Common program (stdlib only):
```
%o A000000 (Python)
%o A000000 from fractions import Fraction
%o A000000 from math import isqrt
%o A000000 def a(m, nterms, P=4000):
%o A000000     K = 10**P; s = isqrt((m*m-1)*K*K)
%o A000000     lo = Fraction(s, K) - (m-1); hi = lo + Fraction(1, K); out = []
%o A000000     while len(out) < nterms:
%o A000000         u, v = 1//lo + 1, 1//hi + 1
%o A000000         if u != v: break
%o A000000         out.append(u); lo, hi = u*(u-1)*lo - (u-1), u*(u-1)*hi - (u-1)
%o A000000     return out
%o A000000 print(a(3, 15))   # use m = 2, 3, 5, 9 in the respective entry
```

## m = 2 (x = sqrt(3) - 1)
```
%S A000000 2,3,2,2,8,2,2,98,2,2,18818,2,2,708158978,2,2,1002978273411373058
%N A000000 Luroth expansion of sqrt(3) - 1 = 0.7320508075688772...
%C A000000 After the initial 2, 3, the pattern 2, 2, 2*u^2 repeats with u = 2, 7, 97, 18817, ... (u -> 2u^2 - 1, starting at u = 2).
%Y A000000 Cf. A001601 (a(n) = 2a(n-1)^2 - 1 with a(1) = 3, the u-sequence of the m = 3 case).
%K A000000 nonn,cons
```

## m = 3 (x = sqrt(8) - 2)
```
%S A000000 2,2,4,2,2,18,2,2,578,2,2,665858,2,2,886731088898,2,2
%N A000000 Luroth expansion of sqrt(8) - 2 = 0.8284271247461900...
%C A000000 After the initial 2, 2, 4, the expansion is the periodic pattern 2, 2, 2*u^2 where u runs through 3, 17, 577, 665857, ... (u -> 2u^2 - 1; cf. A001601).
%Y A000000 Cf. A001601.
%K A000000 nonn,cons
```

## m = 5 (x = sqrt(24) - 4)
```
%S A000000 2,2,2,6,2,2,50,2,2,4802,2,2,46099202,2,2,4250272665676802,2
%N A000000 Luroth expansion of sqrt(24) - 4 = 0.8989794855663561...
%C A000000 After 2, 2, 2, 6 the pattern 2, 2, 2*u^2 with u = 5, 49, 4801, ... (u -> 2u^2 - 1).
%K A000000 nonn,cons
```

## m = 9 (x = sqrt(80) - 8)
```
%S A000000 2,2,2,2,10,2,2,162,2,2,51842,2,2,5374978562,2,2,57780789062419261442
%N A000000 Luroth expansion of sqrt(80) - 8 = 0.9442719099991587...
%C A000000 After 2, 2, 2, 2, 10 the pattern 2, 2, 2*u^2 with u = 9, 161, ... (u -> 2u^2 - 1).
%K A000000 nonn,cons
```

Family comment (for A001601 or a new entry): the number of leading 2's in the Luroth expansion of sqrt(m^2-1)-(m-1) is floor(log_2(m-1)) + 1, and the trap is entered directly iff m = 2^r + 1 (A000051).
Reference: manuscript "Doubly-exponential Luroth traps, Pierce reflection, formal Laurent duality, and divisor-spectrum menu densities" (paper3/luroth-traps-laurent-duality.tex). Decimal values in %N were computed with exact integer square roots (16 digits, truncated).
