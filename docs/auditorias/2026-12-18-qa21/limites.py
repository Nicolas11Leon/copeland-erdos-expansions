"""Exact checks of P14 and the scope of the P19 survey."""
from fractions import Fraction as F
from math import factorial
from ceexp import primes_up_to


def series(x, k):
    return sum((-1)**(j+1)*x**(2*j)/factorial(2*j+1) for j in range(1,k+1))


# 333/106 < pi < 355/113. The deficit increases on (0, pi).
upper = sum(series(2*F(355,113)/n, 3) for n in range(7, 201))+2*F(355,113)**2/600
lower = sum(series(2*F(333,106)/n, 2) for n in range(6, 201))
print("P14 upper from 7, lower from 6 (outward /10^6)",
      -(-upper*10**6//1), lower*10**6//1)
assert upper < 1 < lower
ps = primes_up_to(100000)
a = [(b,p) for p in ps for b in range(2,501) if pow(b,p-1,p*p)==1]
for title, pairs in (("all",a), ("odd",[(b,p) for b,p in a if p>2]),
                     ("p>b",[(b,p) for b,p in a if p>b])):
    hits = [(b,p) for b,p in pairs if pow(b,p-1,p**3)==1]
    print("P19",title,len(pairs),len(hits),hits[:6])
