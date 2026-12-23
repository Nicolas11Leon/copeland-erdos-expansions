# Drafts: the two extremes of prime purity in base 2, m_imp(2, k) and M_max(2, k)

Status: NEW for both (queries `15,25,51,85,185,289,629,1139` and `9,21,49,93,217,427,961,1891` on oeis.org on 2026-12-22 returned no match). Drafts; the author must review and submit.

Both b-files hold every term whose computation stays below `2^64`, where every primality decision of `scripts/oeis_sequences.py` is a deterministic Miller-Rabin test: `k = 4` to `119` and `k = 3` to `118` (116 terms each). The terms agree with the definitions for `k <= 22` and `k <= 18` (the library's `decimal_level_irreducibles` and `decimal_super_unit_irreducibles`) and with the tables of Papers 22 and 23 for `k <= 20`.

Common facts. For an odd `m`, write `mant(m) = m / 2^floor(log_2 m)` in `[1, 2)`, its binary mantissa. An odd `m` in `(2^(k-1), 2^k)` has no factorization `m * 2^k = a * c` with `1 <= a, c < 2^k` exactly when no divisor of `m` has a larger mantissa than `m`; an odd `m` in `(2^k, 2^(k+1))` has no factorization `m * 2^k = a * c` with `a, c > 2^k` exactly when every proper divisor `d > 1` of `m` has a larger mantissa than `m`. A first member bounds the extreme, and every factor of a better one then lies within `O(2^(k/2) * eps)` of a power of two, which is how the terms are found.

## m_imp(2, k), b-file `bfiles/b_first_composite_impostor_base2.txt`

```
%S A000000 15,25,51,85,185,289,629,1139,2227,4369,8777,17161,33667,66049,133897,264967,527621,
%T A000000 1053443,2109713,4214809,8415247,16801801,33648691,67268689,134328329,268636163,537382999,
%U A000000 1073938441,2147713027,4295098369,8590819337,17180327939,34361638933,68720984071
%N A000000 Least odd composite m < 2^k such that m*2^k is not a product a*c with 1 <= a, c < 2^k.
%C A000000 The odd m < 2^k with no such factorization lie in (2^(k-1), 2^k), and every prime there is one of them, so the open interval (2^(k-1), a(k)) is the largest window above 2^(k-1) in which an odd m has no such factorization if and only if m is prime.
%C A000000 An odd m in (2^(k-1), 2^k) has no such factorization if and only if no divisor of m has a larger binary mantissa m/2^floor(log_2(m)) than m.
%C A000000 For odd k = 2r + 1 >= 5, a(k) = (2^r + 1)^2 if and only if 2^r + 1 is a Fermat prime (A019434). a(k)/2^k tends to 1/2.
%F A000000 a(k) >= (2^floor((k-1)/2) + 1)*(2^ceiling((k-1)/2) + 1).
%e A000000 a(4) = 15: among the odd numbers 9, 11, 13, 15 in (8, 16), 9 = 3*3 has the divisor 3 of mantissa 3/2 > 9/8 (indeed 9*16 = 12*12), 11 and 13 are prime, and 15 = 3*5 has divisors 3 and 5 of mantissas 3/2 and 5/4 <= 15/8.
%o A000000 (Python)
%o A000000 from math import isqrt
%o A000000 def divisors(m):
%o A000000     ds = set()
%o A000000     for d in range(1, isqrt(m) + 1):
%o A000000         if m % d == 0: ds |= {d, m // d}
%o A000000     return ds
%o A000000 def a(k):
%o A000000     for m in range((1 << (k - 1)) + 1, 1 << k, 2):
%o A000000         ds = divisors(m)
%o A000000         if len(ds) > 2 and all(d << (k - d.bit_length()) <= m for d in ds):
%o A000000             return m
%o A000000     return 1 << k
%o A000000 print([a(k) for k in range(4, 21)])
%Y A000000 Cf. A019434; the super-unit counterpart (largest_super_unit_composite_base2 below).
%K A000000 nonn
%O A000000 4,1
```

## M_max(2, k), b-file `bfiles/b_largest_super_unit_composite_base2.txt`

```
%S A000000 9,21,49,93,217,427,961,1891,3937,7781,16129,31877,64643,129667,259081,519811,1042441,
%T A000000 2083337,4178953,8363011,16752649,33525763,67092481,134176771,268337161,536682511,
%U A000000 1073602561,2147180549,4294434817,8588861443,17179607041,34358820869,68718821377
%N A000000 Largest odd composite m in (2^k, 2^(k+1)) such that m*2^k is not a product a*c with a, c > 2^k.
%C A000000 These m are the odd composite super-unit irreducibles: m/2^k in (1, 2) is not a product (a/2^k)*(c/2^k) of two numbers greater than 1 with denominators 2^k. Equivalently, every proper divisor d > 1 of m has a larger binary mantissa d/2^floor(log_2(d)) than m.
%C A000000 a(k) <= (2^floor((k+1)/2) - 1)*(2^ceiling((k+1)/2) - 1), with equality when both factors are primes (Mersenne primes, A000668), as for k = 3, 4, 5, 9, 13, 25 (a(25) = 8191^2) and 33 (a(33) = 131071^2).
%e A000000 a(4) = 21 = 3*7: the divisors 3 and 7 have mantissas 3/2 and 7/4, both larger than 21/16, while the odd composites 25 and 27 above it fail (5 has mantissa 5/4 < 25/16; 9 has 9/8 < 27/16).
%o A000000 (Python)
%o A000000 from math import isqrt
%o A000000 def divisors(m):
%o A000000     ds = set()
%o A000000     for d in range(1, isqrt(m) + 1):
%o A000000         if m % d == 0: ds |= {d, m // d}
%o A000000     return ds
%o A000000 def a(k):
%o A000000     for m in range((1 << (k + 1)) - 1, 1 << k, -2):
%o A000000         ds = divisors(m)
%o A000000         if len(ds) > 2 and all(d << (k + 1 - d.bit_length()) > m for d in ds if 1 < d < m):
%o A000000             return m
%o A000000 print([a(k) for k in range(3, 21)])
%Y A000000 Cf. A000668; the impostor counterpart (first_composite_impostor_base2 above).
%K A000000 nonn
%O A000000 3,1
```

References: Paper 22 of the ceexp series, "Prime-Purity Windows in Bounded-Precision Base-b Irreducibles: Fermat-Prime Frontiers, Macroscopic Phase Transitions, Prime-Base Collapse, and r-Ary Shattering" (`papers/prime-purity-windows-base-b-irreducibles/`), for `m_imp(2, k)`; Paper 23 (`LP26w`, super-unit irreducibles) for `M_max(2, k)`.
