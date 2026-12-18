"""Run at the repository root with PYTHONPATH=src, ceexp 4.0.0."""
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt, exp, log
from runpy import run_path
from ceexp.constant import digits_in_base
from pathlib import Path
import re
import ceexp
from ceexp.intervals import mobius_residue_antisequence as g
from ceexp.residue import multiplicative_order as order

assert ceexp.__version__ == "4.0.0"


def cf(x):
    n, d = x.as_integer_ratio()
    out = []
    while d:
        a, r = divmod(n, d)
        out.append(a)
        n, d = d, r
    return out


def check(lo, hi):
    c = ceexp.certify_rational_interval("continued_fraction", lo, hi)
    for x in (lo, hi):
        assert tuple(cf(x)[:len(c.terms)]) == tuple(c.terms)
    return tuple(c.terms)


assert check(F(41,64), F(165,256))[:3] == (0, 1, 1)
print("P11 convergent", check(F(41,64), F(165,256))[:3])

for A in (1000, 10000, 100000, 1000000):
    lo, hi = (1 / (2 + 1 / (A + t)) for t in (F(1, 3), F(2, 3)))
    a, b = check(lo, hi), check(10 * lo - 4, 10 * hi - 4)
    assert a[:3] == (0, 2, A) and b[:3] == (0, 1, 2*A//5 - 1)
    print("P21", a[:3], b[:3])
for h in range(1, 5):
    u = F(1, 10**(h+2)) + F(1, 10**(2*h+3))
    v = F(1, 10) + F(1, 10**(2*h+3))
    print("P21 padding", h, check(u, u)[:2], check(v, v)[:5])
primes = [p for p in range(3, 501, 2) if all(p % j for j in range(2, isqrt(p)+1))]
orders = {p: order(2, p) for p in primes}
counts = [0]*5
for p, q in combinations(primes, 2):
    counts[0] += 1
    d = gcd(p-1, q-1)
    ok = all(pow(2, (t-1)//d, t) == 1 for t in (p, q))
    counts[1] += p % 8 in (1, 7) and q % 8 in (1, 7)
    counts[2] += ok
    if ok:
        assert gcd(orders[p], orders[q]) == 1
    for b in range(2, min(p, 21)):
        counts[3] += 1
        val = pow(b, p*q, p*q)-2*b
        if not val:
            assert ok and g(b, p*q) == 0
            counts[4] += 1
            print("P19 hit", b, p, q, d)
print("P19 pairs, mod8, filter, triples, hits", counts)
source = next(Path("papers").glob("semiprime-zeros*/*.tex")).read_text()
rows = re.findall(r"^(\d+) & (\d+) & (\d+) & (\d+) &", source.replace("{,}", "").replace("$", ""), re.M)
assert len(rows) == 21
for row in rows:
    b, p, q, n = map(int, row)
    d = gcd(p-1, q-1)
    assert all(pow(2, (t-1)//d, t) == 1 for t in (p, q))
    assert pow(b, p*q, p*q) == 2*b
    if p*q != n:
        print("P19 product error", b, p, q, n, p*q)
print("P19 table", len(rows))
pairs = 0
for p, q in combinations([x for x in primes if x < 100], 2):
    d = gcd(p-1, q-1)
    predicted = d*d if all(pow(2,(t-1)//d,t)==1 for t in (p,q)) else 0
    count = sum(1 for x in range(p*q)
                if pow(x,q-1,p)==2 and pow(x,p-1,q)==2)
    assert count == predicted
    pairs += 1
print("P19 CRT root counts", pairs)



def expansion(base, deleted):
    ds = [d for p in ceexp.primes_up_to(5000)[:350] if not deleted or base % p
          for d in digits_in_base(p, base)]
    return ceexp.certified_base_interval(ceexp.engel, ds, base=base, max_terms=65)


for base in (22, 40, 160, 640, 2560, 10240, 2818):
    c, z = expansion(base, False), expansion(base, True)
    i = next(i for i in range(2, min(len(c), len(z)+1)) if c[i] != z[i-1])
    print("P18", base, c[:3], z[:2], "first mismatch after alignment",
          i+1, i, c[i], z[i-1])

module = run_path(str(next(Path("papers").glob("integral-*/verify_paper20.py"))))
for family, seq in (("2D", module["apollonian_2d"](15000)),
                    ("3D", [n for n in range(1, 1001) if n % 3 != 2])):
    for count in (120, len(seq)):
        digits = "".join(map(str, seq[:count]))[:350]
        terms = ceexp.certified_interval(ceexp.continued_fraction, digits, max_terms=250)[1:]
        print("P20", family, len(digits), len(terms), len(str(max(terms))),
              "K (approx)", round(exp(sum(map(log, terms))/len(terms)), 6))


def closure(root, mod):
    root = tuple(sorted(root))
    stack, seen, norms = [root], {root}, set()
    while stack:
        state = stack.pop()
        sx, sy = map(sum, zip(*state))
        for i, (x, y) in enumerate(state):
            norms.add((x*x+y*y) % mod)
            z = ((2*sx-3*x) % mod, (2*sy-3*y) % mod)
            t = tuple(sorted(state[:i]+(z,)+state[i+1:]))
            if t not in seen:
                seen.add(t)
                stack.append(t)
    return len(seen), sorted(norms)


for mod in (8, 3, 24):
    print("P20 Gaussian", mod, closure(((0, 0), (1, 0), (0, 2), (3, 4)), mod))

raw = filtered = 0
for p in ceexp.primes_up_to(100000)[1:]:
    t = order(2, p)
    if t % 2 == 0:
        continue
    for j in (1, 3, 5, 7):
        q = 2+j*t
        if q <= p:
            q += 8*t*((p-q)//(8*t)+1)
        n = max(0, (10**10//p-q)//(8*t)+1)
        raw += n
        if q % 8 in (1, 7):
            filtered += n
print("P19 candidate counts", raw, filtered)
