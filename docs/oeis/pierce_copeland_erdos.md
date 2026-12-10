# Draft: Pierce expansion of the Copeland-Erdos constant

Status: NEW (query 4,17,35,133,611,725,1005,1472,2006,2839 returned no match). Draft; the author must review and submit.

```
%S A000000 4,17,35,133,611,725,1005,1472,2006,2839,3654,19524,30947,35145,39189,67787,
%T A000000 133290,287825,755421,1458466,22805613,23728465,34533389,41725521,68735845
%U A000000 69557418,82531638,112316361,255264782,278585787
%N A000000 Pierce expansion of the Copeland-Erdos constant 0.2357111317192329... (see A033308): a(n) = floor(1/x_n), x_{n+1} = 1 - a(n)*x_n.
%C A000000 x = 1/a(1) - 1/(a(1)a(2)) + 1/(a(1)a(2)a(3)) - ...; a(n) is strictly increasing.
%C A000000 Terms are certified as in the companion Engel entry (same value for every real in [L, L + 10^-N], N = 3000); ceexp certifies 173 terms from 6000 digits.
%e A000000 x = 0.23571113...; 1/x = 4.24..., so a(1) = 4; 1 - 4x = 0.0571..., 1/0.0571... = 17.5..., so a(2) = 17.
%o A000000 (Python)
%o A000000 from fractions import Fraction
%o A000000 def primes(L):
%o A000000     s = bytearray([1])*(L+1); s[0:2] = b"\x00\x00"
%o A000000     for i in range(2, int(L**0.5)+1):
%o A000000         if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
%o A000000     return [i for i in range(L+1) if s[i]]
%o A000000 def a(nterms, N=3000):
%o A000000     d = "".join(map(str, primes(4*N)))[:N]
%o A000000     lo = Fraction(int(d), 10**N); hi = lo + Fraction(1, 10**N); out = []
%o A000000     while len(out) < nterms:
%o A000000         u, v = 1//lo, 1//hi                # floor(1/x) at both endpoints
%o A000000         if u != v: break
%o A000000         out.append(u); lo, hi = 1 - u*hi, 1 - u*lo
%o A000000     return out
%o A000000 print(a(30))
%Y A000000 Cf. A033308, A030168; Engel analogue: draft engel_copeland_erdos.md.
%K A000000 nonn,base,cons,more
```

Reference: manuscript "Engel and Pierce expansions of concatenation-normal constants" (paper/expansions-copeland-erdos.tex).
