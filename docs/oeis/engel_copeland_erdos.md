# Draft: Engel expansion of the Copeland-Erdos constant

Status: NEW (query 5,6,15,15,20,360,644,807,1508,3651,5342 returned no match). Draft; the author must review and submit.

```
%I A000000
%S A000000 5,6,15,15,20,360,644,807,1508,3651,5342,5617,6876,22401,43622,75387,186209,
%T A000000 326745,1035628,2789602,8134909,57923498,370284898,1790118863,3174977353
%U A000000 6947816383,12665648361,42428855327,57892445029,59340443469
%N A000000 Engel expansion of the Copeland-Erdos constant 0.2357111317192329... (see A033308): a(1)=ceil(1/x), x -> a(n)*x - 1.
%C A000000 The Engel expansion x = 1/a(1) + 1/(a(1)a(2)) + 1/(a(1)a(2)a(3)) + ... has a(n) nondecreasing.
%C A000000 The Copeland-Erdos constant is the decimal 0.p1p2p3... obtained by concatenating the primes.
%C A000000 Each listed term is certified: it is the same for every real number in [L, L + 10^-N], where L is the N-digit truncation (N = 3000; terms were also checked with the exact interval routines of the ceexp package, which certify 176 terms from 6000 digits). Terms are not extrapolated from floating point.
%C A000000 Compare A096166, the Engel expansion of the Champernowne constant.
%e A000000 x = 0.23571113...; 1/x = 4.24..., so a(1) = 5; x*5 - 1 = 0.1785..., 1/0.1785... = 5.6..., so a(2) = 6.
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
%o A000000         u, v = -((-1)//lo), -((-1)//hi)   # ceil(1/x) at both endpoints
%o A000000         if u != v: break                   # beyond the certified prefix
%o A000000         out.append(u); lo, hi = u*lo - 1, u*hi - 1
%o A000000     return out
%o A000000 print(a(30))
%Y A000000 Cf. A033308, A030168 (continued fraction), A096166 (Engel, Champernowne).
%K A000000 nonn,base,cons,more
%A A000000 (author name)
```

Reference to cite in comments (no DOI invented): manuscript "Engel and Pierce expansions of concatenation-normal constants" (paper/expansions-copeland-erdos.tex in this repository).
Note: the first 60 terms were reproduced by the program above and equal the ceexp certified_interval output (176 certified terms available; extend %S as OEIS length rules allow).
