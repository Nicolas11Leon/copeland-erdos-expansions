import json, subprocess, sys, urllib.request, urllib.parse
def primes(n):
    ps, c = [], 2
    while len(ps) < n:
        if all(c % q for q in ps if q * q <= c): ps.append(c)
        c += 1
    return ps
def greedy(vals, count):
    """arrastre de deuda: a_k = ceil(1/(T_k - S_{k-1})), objetivo 1.d1d2... por bloques (val, #digitos)."""
    total = sum(l for _, l in vals); W = 2 * total + 40; S = 10 ** W; target = S; suma = S; pos = 0; out = []
    for val, l in vals:
        pos += l
        if val == 0: continue
        target += val * 10 ** (W - pos); rem = target - suma
        a = (S + rem - 1) // rem; suma += S // a; out.append(a)
        if len(out) == count: break
    return out
N = 400
ps = primes(N); C = 14
digs = [int(c) for c in "".join(map(str, ps))]
variants = {
  "Original (primo completo, con arrastre)": greedy([(p, len(str(p))) for p in ps], C),
  "V1 digito a digito (con arrastre)":        greedy([(dg, 1) for dg in digs], C),
  "V2 p mod 10 (con arrastre)":               greedy([(p % 10, 1) for p in ps], C),
  "V3 raiz digital (con arrastre)":           greedy([(1 + (p - 1) % 9, 1) for p in ps], C),
}
d = 0; A = []
for p in ps[:C]:
    d += len(str(p)); A.append((2 * 10 ** d + p) // (2 * p))
variants["Sin arrastre: a_k = round(10^d/p)"] = A
variants["Residuo 10^d mod p (para comparar)"] = None
for name, seq in variants.items():
    if seq is None: continue
    q = ",".join(str(x) for x in seq[:C])
    r_ = subprocess.run(["curl", "-s", "--max-time", "30", "-G", "https://oeis.org/search", "--data-urlencode", f"q={q}", "--data-urlencode", "fmt=json"], capture_output=True, text=True)
    try:
        d_ = json.loads(r_.stdout)
    except Exception as e:
        d_ = f"error {e}"
    res = "ERROR" if isinstance(d_, str) else (0 if d_ is None else len(d_))
    print(f"{name}\n   {q[:110]}...\n   coincidencias en la OEIS: {res}", "" if not d_ or isinstance(d_, str) else [("A%06d" % r['number'], r['name'][:60]) for r in d_[:3]])
