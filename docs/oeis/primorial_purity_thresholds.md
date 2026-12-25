# Drafts: the prime-purity threshold theta*(P_m#) of the primorials, numerators and denominators

Status: NEW for both (queries `37,13,11,37,17,37,23,29,61,73` and `48,15,12,40,18,39,24,30,63,75` on oeis.org on 2026-12-22 returned no match). Drafts; the author must review and submit.

`theta*(b) = min p / next(p)` over the primes `p` not dividing `b`, where `next(p)` is the least `b`-smooth integer above `p` (an integer whose prime factors all divide `b`). For every base with at least two distinct prime factors it is the limit of `m_imp(b, k) / b^k` (Paper 22, the theorem on the macroscopic phase transition of composite bases) and depends only on the radical of `b`. For the primorial `P_m# = A002110(m)` the smooth integers are those with every prime factor at most `prime(m)`. Every term is exact: `ceexp.generators.certify_prime_purity_thresholds` certifies the minimum over all primes (a finite prefix and one `p_1`-scaling window, Paper 23, Proposition 4.3) and its certificate is checked from scratch; the b-files hold `m = 2` to `200` (199 terms), and the program below reproduces the terms shown.

Common program (stdlib only):
```
%o A000000 (Python)
%o A000000 from fractions import Fraction
%o A000000 from math import isqrt
%o A000000 def primes(n):
%o A000000     s = bytearray([1]) * (n + 1); s[:2] = b"\0\0"
%o A000000     for i in range(2, isqrt(n) + 1):
%o A000000         if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
%o A000000     return [i for i in range(n + 1) if s[i]]
%o A000000 P = primes(20000); PSET = set(P)
%o A000000 def theta(m):  # theta*(P_m#), checking the primes below 40*prime(m+1)
%o A000000     pm, bound = P[m - 1], 40 * P[m]
%o A000000     rough = bytearray(bound + 2)  # 1: a prime factor above prime(m)
%o A000000     for p in P:
%o A000000         if pm < p <= bound + 1: rough[p::p] = b"\1" * len(rough[p::p])
%o A000000     best, nxt = None, None
%o A000000     for n in range(bound + 1, pm, -1):  # nxt: least smooth number above n
%o A000000         if rough[n] and n in PSET and (best is None or Fraction(n, nxt) < best):
%o A000000             best = Fraction(n, nxt)
%o A000000         if not rough[n]: nxt = n
%o A000000     return best
%o A000000 print([theta(m).numerator for m in range(2, 40)])  # .denominator for the other entry
```

## Numerators, b-file `bfiles/b_lower_threshold_primorial_numerator.txt`

```
%S A000000 37,13,11,37,17,37,23,29,61,73,41,211,47,157,59,61,67,71,73,157,83,89,193,101,103,107,109,
%T A000000 113,127,131,137,277,149,151,313,163,167,173,179,541,191,193,197,397,421,223,227,457,233,
%U A000000 239,241,251,257,263,269,541,277,281,283,877,613,311,313,317,661,673,347,349,353,359
%N A000000 Numerator of min p/q over the primes p > prime(m), where q is the least integer greater than p with no prime factor above prime(m).
%C A000000 The minimum is theta*(P_m#), the prime-purity threshold of the primorial P_m# = A002110(m): for every base b with at least two distinct prime factors, the least composite k-digit base-b numerator coprime to b that has no factorization m*b^k = x*y with 1 <= x, y < b^k is asymptotic to theta*(b)*b^k.
%C A000000 The minimum is often attained at p = prime(m+1), giving theta* = prime(m+1)/(prime(m+1) + 1), but not always: theta*(P_10#) = 61/63 < 31/32, theta*(P_13#) = 211/216 < 43/44 and theta*(P_100#) = 2731/2736 < 547/548.
%e A000000 For m = 2, the 3-smooth integers are 1, 2, 3, 4, 6, 8, 9, 12, 16, 18, 24, 27, 32, 36, 48, ...; the prime 37 is followed by 48, and 37/48 is the least ratio p/q over the primes p >= 5, so a(2) = 37.
%Y A000000 Cf. A002110; denominators (the next entry).
%K A000000 nonn,frac
%O A000000 2,1
```

## Denominators, b-file `bfiles/b_lower_threshold_primorial_denominator.txt`

```
%S A000000 48,15,12,40,18,39,24,30,63,75,42,216,48,160,60,62,68,72,74,159,84,90,195,102,104,108,110,
%T A000000 114,128,132,138,279,150,152,315,164,168,174,180,544,192,194,198,399,423,224,228,459,234,
%U A000000 240,242,252,258,264,270,543,278,282,284,880,615,312,314,318,663,675,348,350,354,360
%N A000000 Denominator of min p/q over the primes p > prime(m), where q is the least integer greater than p with no prime factor above prime(m).
%C A000000 a(m) is the least prime(m)-smooth integer above the prime that attains the minimum (see the numerators); a(m) = prime(m+1) + 1 when that prime is prime(m+1).
%e A000000 For m = 3 (P_3# = 30), the minimum is 13/15: 15 = 3*5 is the least 5-smooth integer above 13, so a(3) = 15.
%Y A000000 Cf. A002110; numerators (the previous entry).
%K A000000 nonn,frac
%O A000000 2,1
```

## The upper threshold Theta*(P_m#): no new entry

The dual threshold `Theta*(b) = max p / previous(p)` over the primes `p` not dividing `b`, with `previous(p)` the largest `b`-smooth integer below `p` (Paper 23), equals `prime(m+1) / (prime(m+1) - 1)` at every primorial `P_m#` with `3 <= m <= 200`, certified the same way; only `m = 2` differs (`Theta*(6) = 47/36`). From `m = 3` on, its numerators and denominators are therefore `A000040(m+1)` and `A006093(m+1)`, so no new entry is proposed; the b-files `bfiles/b_upper_threshold_primorial_numerator.txt` and `..._denominator.txt` are archived with the others.

References: Paper 22 of the ceexp series, "Prime-Purity Windows in Bounded-Precision Base-b Irreducibles: Fermat-Prime Frontiers, Macroscopic Phase Transitions, Prime-Base Collapse, and r-Ary Shattering" (`papers/prime-purity-windows-base-b-irreducibles/`), its theorem on composite bases and Table 2; Paper 23 (`LP26w`) for `Theta*` and the certificate.
