# OEIS drafts

Submit one entry at a time (see `plan.md`). Fields follow the OEIS submission form. The program in
PROG was executed and reproduces the certified b-files; `digits` must exceed the precision consumed by
the requested terms (about the sum of `log10` of the terms plus 40).

---

## Entry 1 — Engel expansion of the Copeland-Erdős constant

**NAME**
```
Engel expansion of the Copeland-Erdős constant.
```

**DATA**
```
5, 6, 15, 15, 20, 360, 644, 807, 1508, 3651, 5342, 5617, 6876, 22401, 43622, 75387, 186209, 326745, 1035628, 2789602, 8134909, 57923498, 370284898, 1790118863, 3174977353, 6947816383, 12665648361, 42428855327, 57892445029, 59340443469, 85695729652
```

**OFFSET** `1,1`

**COMMENTS**
```
The Copeland-Erdős constant is 0.2357111317192329... (A033308), formed by concatenating the decimal representations of the primes.
```

**LINKS**
```
Nicolás León Parra, Table of n, a(n) for n = 1..1000
Nicolás León Parra, Engel and Pierce expansions of concatenation-normal constants, Zenodo (2026), doi:10.5281/zenodo.24693622
Wikipedia, Engel expansion
```

**EXAMPLE**
```
0.2357111317... = 1/5 + 1/(5*6) + 1/(5*6*15) + 1/(5*6*15*15) + ...
```

**PROG**
```
(Python)
from math import isqrt
def ce_digits(n):  # first n decimal digits of the Copeland-Erdos constant
    lim = 100
    while True:
        sieve = bytearray([1]) * lim; sieve[:2] = b"\0\0"
        for i in range(2, isqrt(lim - 1) + 1):
            if sieve[i]: sieve[i*i::i] = bytearray(len(range(i*i, lim, i)))
        s = "".join(str(p) for p in range(lim) if sieve[p])
        if len(s) >= n: return s[:n]
        lim *= 2
def A_engel(terms, digits=4000):
    n, d, out = int(ce_digits(digits)), 10**digits, []
    while len(out) < terms:
        a = -(-d // n); out.append(a); n = n * a - d
    return out
print(A_engel(40))
```

**CROSSREFS**
```
Cf. A033308 (decimal expansion), A030168 (continued fraction), A096166 (Engel expansion of Champernowne constant), A006784 (Engel expansion of Pi), A028254.
```

**KEYWORD** `nonn`

**AUTHOR** `Nicolás León Parra, <date>`

---

## Entry 2 — Pierce expansion of the Copeland-Erdős constant (only after entry 1 is approved)

**NAME** `Pierce expansion of the Copeland-Erdős constant.`

**DATA**
```
4, 17, 35, 133, 611, 725, 1005, 1472, 2006, 2839, 3654, 19524, 30947, 35145, 39189, 67787, 133290, 287825, 755421, 1458466, 22805613, 23728465, 34533389, 41725521, 68735845, 69557418, 82531638, 112316361, 255264782, 278585787, 491608355, 1266583032, 1342250965
```

**OFFSET** `1,1`

**COMMENTS**
```
The Copeland-Erdős constant is 0.2357111317192329... (A033308), formed by concatenating the decimal representations of the primes.
```

**LINKS**
```
Nicolás León Parra, Table of n, a(n) for n = 1..1000
Nicolás León Parra, Engel and Pierce expansions of concatenation-normal constants, Zenodo (2026), doi:10.5281/zenodo.24693622
Wikipedia, Pierce expansion
```

**EXAMPLE** `0.2357111317... = 1/4 - 1/(4*17) + 1/(4*17*35) - 1/(4*17*35*133) + ...`

**PROG** as above, with
```
def A_pierce(terms, digits=4000):
    n, d, out = int(ce_digits(digits)), 10**digits, []
    while len(out) < terms:
        b = d // n; out.append(b); n = d - b * n
    return out
```

**CROSSREFS** `Cf. A033308, A030168, A006275, (Engel entry once assigned).`

**KEYWORD** `nonn`

---

## Entry 3 — Greedy Egyptian fraction expansion of the Copeland-Erdős constant (only after entry 2)

**NAME** `Denominators of the greedy Egyptian fraction expansion of the Copeland-Erdős constant.`

**DATA**
```
5, 29, 815, 725041, 857823500393, 3348366477482904141346676, 39151457832027527168922960493535876975568506959215
```

**OFFSET** `1,1`

**EXAMPLE** `0.2357111317... = 1/5 + 1/29 + 1/815 + 1/725041 + ...`

**PROG**
```
def A_greedy(terms, digits=4000):
    n, d, out = int(ce_digits(digits)), 10**digits, []
    while len(out) < terms:
        g = -(-d // n); out.append(g); n, d = n * g - d, d * g
    return out
```

**CROSSREFS** `Cf. A033308, A118323 (Catalan's constant), A390405 (zeta(3)), A000058.`

**KEYWORD** `nonn` (add `more` if the editors ask, since each term roughly doubles in length)
