# Draft: Pierce expansion of the base-10 Champernowne constant

Status: NEW (query 8,80,81,18868,36782,62603,131293 returned no match). Draft; the author must review and submit. Only 11 terms fit comfortably; terms 12 onward have 140+ digits (49 certified terms exist in ceexp), so a b-file or "more" keyword is needed.

```
%S A000000 8,80,81,18868,36782,62603,131293,325969,393880,1890624,1890625
%N A000000 Pierce expansion of the Champernowne constant 0.123456789101112... (see A033307): a(n) = floor(1/x_n), x_{n+1} = 1 - a(n)*x_n.
%C A000000 Terms are certified (identical for all reals in [L, L + 10^-N], N = 3000).
%C A000000 a(11) = a(10) + 1. Terms a(12) onward exceed 10^140.
%e A000000 x = 0.12345678910...; 1/x = 8.1..., so a(1) = 8; 1 - 8x = 0.01234...; 1/0.01234... = 81.0..., floor gives 80.
%o A000000 (Python)
%o A000000 from fractions import Fraction
%o A000000 def a(nterms, N=3000):
%o A000000     d = "".join(map(str, range(1, N)))[:N]
%o A000000     lo = Fraction(int(d), 10**N); hi = lo + Fraction(1, 10**N); out = []
%o A000000     while len(out) < nterms:
%o A000000         u, v = 1//lo, 1//hi
%o A000000         if u != v: break
%o A000000         out.append(u); lo, hi = 1 - u*hi, 1 - u*lo
%o A000000     return out
%o A000000 print(a(11))
%Y A000000 Cf. A033307, A096166 (Engel expansion of the same constant).
%K A000000 nonn,base,cons,more
```

Reference: manuscript "Engel and Pierce expansions of concatenation-normal constants".
