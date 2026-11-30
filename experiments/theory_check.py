import numpy as np, math, sys
from scipy import stats
sys.path.insert(0, "."); from rigor import first_primes, vpow
N = 1_000_000
p = first_primes(N); L = np.floor(np.log10(p)).astype(np.int64) + 1; d = np.cumsum(L)
r = vpow(np.full_like(p, 10), d, p)
# --- verificacion de (10/p) por p mod 40
sel = p > 5
leg10 = vpow(np.full_like(p, 10), (p - 1) // 2, p) == 1
res40 = sorted(set((p[sel & leg10] % 40).tolist())); print("p mod 40 con 10 residuo cuadratico:", res40)
S = {1,3,9,13,27,31,37,39}; print("10 es RC  <=>  p mod 40 en", sorted(S), ":", bool(np.array_equal(leg10[sel], np.isin(p[sel] % 40, list(S)))))
# --- parte 1: de donde sale 68.33 %
legr = vpow(r, (p - 1) // 2, p) == 1
f_even = float((d[sel] % 2 == 0).mean()); frac10 = float(leg10[sel].mean())
pred = frac10 + (1 - frac10) * f_even
print(f"[QR] observado {legr[sel].mean():.4f}  | modelo P(10 RC) + P(10 no RC)*P(d par) = {frac10:.4f} + {1-frac10:.4f}*{f_even:.4f} = {pred:.4f}")
# bloques donde la paridad de d(n) queda fija (largo par de los primos)
blocks = {}; 
for Lq in range(1, 9):
    idx = np.nonzero(L == Lq)[0]; idx = idx[idx < N]
    if len(idx): blocks[Lq] = (int(idx[0]) + 1, int(idx[-1]) + 1, float((d[idx] % 2 == 0).mean()))
print("[bloques] largo: (n inicial, n final, fraccion de d(n) par)"); [print("  ", k, v) for k, v in blocks.items()]
# --- parte 2: orden de 10 modulo p y cuenta esperada de a(n)=1
lim = int(p[-1]) + 1; spf = np.zeros(lim, dtype=np.int32)
for q in range(2, int(lim ** .5) + 1):
    if spf[q] == 0: spf[q * q::q][spf[q * q::q] == 0] = q
orders = np.zeros(N, dtype=np.int64)
for i in range(N):
    q0 = int(p[i])
    if q0 in (2, 5): orders[i] = 0; continue
    m = q0 - 1; x = m; fs = set()
    while x > 1:
        f = int(spf[x]) or x; fs.add(f); x //= f
    for f in fs:
        while m % f == 0 and pow(10, m // f, q0) == 1: m //= f
    orders[i] = m
ok = orders > 0
E1 = float((1.0 / orders[ok]).sum())
obs = {v: int((r[ok] == v).sum()) for v in (1, 10, 100)}
print(f"[a(n)=1] esperado bajo 'd(n) equidistribuido mod ord': E = sum 1/ord = {E1:.2f}   (uniforme ingenuo sum 1/p = {(1.0/p[ok]).sum():.2f})")
for v, c in obs.items(): print(f"   a(n)={v:<4} observado {c:3d}   P(Poisson >= obs | E) = {stats.poisson.sf(c - 1, E1):.3f}")
exact = [(i + 1, int(p[i]), int(orders[i])) for i in range(N) if ok[i] and r[i] == 1]
print("   n con a(n)=1 (n, p, ord_p(10)) primeros 12:", exact[:12])
print("   todos son consistentes con ord | d(n):", all(int(d[n - 1]) % o == 0 for n, _, o in exact))
print("   ord pequeno (<=10) entre los n con a(n)=1:", sum(1 for *_, o in exact if o <= 10), "de", len(exact))
