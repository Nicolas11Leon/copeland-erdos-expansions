import sys, json, subprocess, math, numpy as np
sys.argv_backup = sys.argv; sys.path.insert(0, ".")
import rigor
from rigor import first_primes, vpow
N = 1_000_000
def digits_base(p, b):
    c = np.zeros_like(p); x = p.copy()
    while x.any():
        c += (x > 0); x //= b
    return c
def family(b, N=N):
    p = first_primes(N); d = np.cumsum(digits_base(p, b)); r = vpow(np.full_like(p, b), d, p)
    return p, d, r
def structure(b):
    p, d, r = family(b); sel = (p > b) & (r > 0)
    legb = vpow(np.full_like(p, b), (p - 1) // 2, p)[sel] == 1
    legr = vpow(r[sel], (p[sel] - 1) // 2, p[sel]) == 1
    rule = legb | (d[sel] % 2 == 0)
    ones = int((r[sel] == 1).sum()); exp1 = float((1.0 / p[sel]).sum())
    return dict(base=b, qr=float(legr.mean()), rule=float((rule == legr).mean()), ones=ones, exp1=exp1,
                zeros=int((r == 0).sum()))
def oeis_terms(b, k=14):
    ps, c = [], 2
    while len(ps) < k:
        if all(c % q for q in ps if q * q <= c): ps.append(c)
        c += 1
    d, out = 0, []
    for q in ps:
        x, n = q, 0
        while x: n += 1; x //= b
        d += n; out.append(pow(b, d, q))
    return out
def oeis_count(seq):
    r = subprocess.run(["curl", "-s", "--max-time", "30", "-G", "https://oeis.org/search", "--data-urlencode", "q=" + ",".join(map(str, seq)), "--data-urlencode", "fmt=json"], capture_output=True, text=True)
    try:
        j = json.loads(r.stdout); return 0 if j is None else len(j), [("A%06d" % x["number"]) for x in (j or [])[:3]]
    except Exception: return -1, []
if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "struct":
        print(f"{'base':>4} {'%QR':>7} {'regla ok':>9} {'a(n)=1':>7} {'esperado':>9} {'ceros':>6}  OEIS(14 terminos)")
        for b in range(2, 17):
            s = structure(b); seq = oeis_terms(b); cnt, ids = oeis_count(seq)
            print(f"{b:>4} {100*s['qr']:6.2f}% {s['rule']:9.6f} {s['ones']:7d} {s['exp1']:9.2f} {s['zeros']:6d}  {'NUEVA' if cnt == 0 else ('ya existe '+str(ids) if cnt > 0 else 'error')}   {seq[:7]}", flush=True)
    else:
        for b in [int(x) for x in sys.argv[2:]]:
            p, d, r = family(b); u = (r / p)[10000:1010000 - 0]
            print(f"base {b}:", end=" "); rigor.evaluate(f"RESIDUO base {b} n in [1e4,1e6)", u)
