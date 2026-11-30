"""Combinaciones de la serie: base x tipo de bloque x modo de arrastre (ceil = deuda positiva; signed = deuda con signo).
Cada combinacion define una sucesion de denominadores. Se mide: novedad en OEIS, uniformidad del factor u_k,
precision por digito acumulado y calidad como aproximacion racional."""
import sys, json, math, random, subprocess, numpy as np
from scipy import stats
from multiprocessing import Pool

K, SKIP = 800, 100

def primes(n):
    ps, c = [], 2
    while len(ps) < n:
        if all(c % q for q in ps if q * q <= c): ps.append(c)
        c += 1
    return ps
def dig(x, b):
    out = []
    while x: out.append(x % b); x //= b
    return out[::-1]
def blocks(ps, b, kind):
    if kind == "primo":   return [(p, len(dig(p, b))) for p in ps]
    if kind == "digito":  return [(dgt, 1) for p in ps for dgt in dig(p, b)]
    if kind == "mod_b":   return [(p % b, 1) for p in ps]
    if kind == "raiz_dig": return [(1 + (p - 1) % (b - 1), 1) for p in ps] if b > 2 else None
def run(b, kind, mode):
    ps = primes(K); bl = blocks(ps, b, kind)
    if bl is None: return None
    total = sum(n for _, n in bl); W = 2 * total + 60; S = b ** W
    target = 0; suma = 0; pos = 0; A, U = [], []
    for val, n in bl:
        pos += n
        if val == 0: continue
        target += val * b ** (W - pos); x = target - suma
        if mode == "ceil":
            if x <= 0: continue
            a = (S + x - 1) // x; term = S // a; sgn = 1
        else:
            sgn = 1 if x > 0 else -1; ax = abs(x)
            if ax == 0: continue
            a = (2 * S + ax) // (2 * ax); term = sgn * (S // a)
        suma += term; e = abs(target - suma)
        A.append(sgn * a); U.append((a * a * e * 10 ** 9 // S) / 1e9)
    return A, np.array(U), total, S, suma, target
def combo(args):
    b, kind, mode = args
    r = run(b, kind, mode)
    if r is None: return None
    A, U, total, S, suma, target = r
    u = U[SKIP:]; n = len(u)
    # u = a^2 * |E| lies in [0, 1) with debt carry and in [0, 0.5] with signed carry: normalise first
    hi = 1.0 if mode == "ceil" else 0.5
    chi = stats.chi2.sf(((np.histogram(u / hi, 10, (0, 1))[0] - n / 10) ** 2 / (n / 10)).sum(), 9)
    ks = stats.kstest(u / hi, "uniform").pvalue
    # precision en digitos de base b respecto a los digitos acumulados del objetivo
    ratio = ((2 * math.log(abs(A[-1])) - math.log(max(U[-1], 1e-300))) / math.log(b)) / total
    return dict(b=b, kind=kind, mode=mode, A=A[:14], n=len(A), mean=float(u.mean() / hi), chi=float(chi), ks=float(ks), ratio=float(ratio))
def oeis(seq):
    r = subprocess.run(["curl", "-s", "--max-time", "30", "-G", "https://oeis.org/search", "--data-urlencode", "q=" + ",".join(map(str, seq)), "--data-urlencode", "fmt=json"], capture_output=True, text=True)
    try:
        j = json.loads(r.stdout); return 0 if j is None else len(j)
    except Exception: return -1
if __name__ == "__main__":
    combos = [(b, k, m) for b in (2, 3, 5, 10, 16) for k in ("primo", "digito", "mod_b", "raiz_dig") for m in ("ceil", "signed")]
    with Pool(4) as pool: res = [r for r in pool.map(combo, combos) if r]
    print(f"{'base':>4} {'bloque':>9} {'arrastre':>8} {'terminos':>8} {'media u':>8} {'chi2 p':>7} {'KS p':>6} {'prec/dig':>8}  OEIS   primeros terminos")
    for r in sorted(res, key=lambda r: (r['b'], r['kind'], r['mode'])):
        c = oeis(r['A'])
        print(f"{r['b']:>4} {r['kind']:>9} {r['mode']:>8} {r['n']:>8} {r['mean']:8.4f} {r['chi']:7.3f} {r['ks']:6.3f} {r['ratio']:8.3f}  {'NUEVA' if c == 0 else ('existe' if c > 0 else 'err'):6s} {r['A'][:6]}", flush=True)
