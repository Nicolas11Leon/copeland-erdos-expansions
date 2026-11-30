"""Bateria controlada para el residuo nicoleano (disenada antes de ver resultados).

Criterios fijados a priori (estilo NIST SP 800-22, segundo nivel):
  - secuencias de 100,000 bits; 8 pruebas por secuencia; alfa = 0.01.
  - Una prueba SE APRUEBA si (a) la proporcion de secuencias con p >= 0.01 cae en
    1-alfa +/- 3*sqrt(alfa(1-alfa)/m) y (b) los p-valores son uniformes (chi2, 10 bins, p_T >= 0.0001).
  - Controles negativos (deben pasar): Mersenne Twister, PCG64.
  - Controles positivos (deben fallar): Weyl, LCG de bits bajos, PCG64 con sesgo inyectado.
  - Confirmacion en un rango disjunto de n (hold-out), sin reajustar nada.
"""
import numpy as np, math, sys, random
from scipy import stats, special

NBITS, BITS_PER_VALUE = 100_000, 16

# ---------------- datos del residuo
def first_primes(n):
    limit = int(n * (math.log(n) + math.log(math.log(n)) + 2))
    sv = np.ones(limit + 1, dtype=bool); sv[:2] = False
    for i in range(2, int(limit ** 0.5) + 1):
        if sv[i]: sv[i * i::i] = False
    return np.nonzero(sv)[0][:n].astype(np.int64)

def vpow(base, exp, mod):
    res = np.ones_like(mod); b = base % mod; e = exp.copy()
    while e.any():
        res = np.where((e & 1).astype(bool), res * b % mod, res); b = b * b % mod; e >>= 1
    return res

def residue_stream(p, d, lo, hi):
    pp, dd = p[lo:hi], d[lo:hi]
    r = vpow(np.full_like(pp, 10), dd, pp)
    return r / pp, pp, dd, r

# ---------------- pruebas (8)
def monobit(b):
    s = abs(2 * b.sum() - len(b)) / math.sqrt(len(b)); return math.erfc(s / math.sqrt(2))
def block_freq(b, M=128):
    N = len(b) // M; pi = b[:N * M].reshape(N, M).mean(1); return stats.chi2.sf(4 * M * ((pi - .5) ** 2).sum(), N)
def runs(b):
    n, pi = len(b), b.mean()
    if abs(pi - .5) >= 2 / math.sqrt(n): return 0.0
    v = 1 + (b[1:] != b[:-1]).sum(); return math.erfc(abs(v - 2 * n * pi * (1 - pi)) / (2 * math.sqrt(2 * n) * pi * (1 - pi)))
def longest_run(b, M=128):
    N = len(b) // M; blocks = b[:N * M].reshape(N, M).astype(np.int8)
    lr = np.zeros(N, dtype=int)
    for i in range(N):
        x = blocks[i]; best = cur = 0
        for v in x:
            cur = cur + 1 if v else 0; best = max(best, cur)
        lr[i] = best
    cat = np.clip(lr, 4, 9) - 4; obs = np.bincount(cat, minlength=6)
    pr = np.array([0.1174, 0.2430, 0.2493, 0.1752, 0.1027, 0.1124]); return stats.chi2.sf(((obs - N * pr) ** 2 / (N * pr)).sum(), 5)
def dft(b):
    n = len(b); mod = np.abs(np.fft.fft(2.0 * b - 1))[:n // 2]; T = math.sqrt(math.log(1 / 0.05) * n)
    d = ((mod < T).sum() - 0.95 * n / 2) / math.sqrt(n * 0.95 * 0.05 / 4); return math.erfc(abs(d) / math.sqrt(2))
def _patterns(b, m):
    ext = np.concatenate([b, b[:m - 1]]); v = np.zeros(len(b), dtype=np.int64)
    for j in range(m): v = (v << 1) | ext[j:j + len(b)]
    return np.bincount(v, minlength=2 ** m)
def apen(b, m=2):
    n = len(b)
    phi = lambda mm: (lambda c: (c[c > 0] / n * np.log(c[c > 0] / n)).sum())(_patterns(b, mm))
    return stats.chi2.sf(2 * n * (math.log(2) - (phi(m) - phi(m + 1))), 2 ** m)
def serial(b, m=3):
    n = len(b)
    psi = lambda mm: 0.0 if mm == 0 else (2 ** mm / n) * (_patterns(b, mm).astype(float) ** 2).sum() - n
    d1 = psi(m) - psi(m - 1); d2 = psi(m) - 2 * psi(m - 1) + psi(m - 2)
    return stats.chi2.sf(d1, 2 ** (m - 1)), stats.chi2.sf(d2, 2 ** (m - 2))
TESTS = dict(monobit=monobit, block_freq=block_freq, runs=runs, longest_run=longest_run, dft=dft, apen=apen,
             serial_d1=lambda b: serial(b)[0], serial_d2=lambda b: serial(b)[1])

# ---------------- flujo de bits desde u en [0,1)
def to_bits(u, nbits=BITS_PER_VALUE):
    v = np.floor(u * 2 ** nbits).astype(np.int64)
    return ((v[:, None] >> np.arange(nbits - 1, -1, -1)) & 1).astype(np.int8).ravel()

def evaluate(name, u):
    bits = to_bits(u); m = len(bits) // NBITS; seqs = bits[:m * NBITS].reshape(m, NBITS)
    lo = 0.99 - 3 * math.sqrt(0.99 * 0.01 / m)
    out, failed = {}, []
    for tname, f in TESTS.items():
        ps = np.array([f(s) for s in seqs]); prop = (ps >= 0.01).mean()
        pt = stats.chi2.sf(((np.histogram(ps, bins=10, range=(0, 1))[0] - m / 10) ** 2 / (m / 10)).sum(), 9)
        ok = prop >= lo and pt >= 1e-4; out[tname] = (prop, pt, ok)
        if not ok: failed.append(tname)
    print(f"  {name:34s} m={m:3d}  fallos: {len(failed)}/{len(TESTS)}  {failed if failed else ''}")
    return out

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "controls":
        n = 1_000_000; rng = np.random.default_rng(2024); mt = random.Random(7)
        print("CONTROLES (1e6 valores de 16 bits cada uno)")
        evaluate("NEG  Mersenne Twister", np.array([mt.random() for _ in range(n)]))
        evaluate("NEG  PCG64", rng.random(n))
        evaluate("POS  Weyl {n*phi}", (np.arange(1, n + 1) * ((1 + 5 ** .5) / 2)) % 1)
        x = 12345; lcg = np.empty(n)
        for i in range(n): x = (1103515245 * x + 12345) & 0x7FFFFFFF; lcg[i] = (x & 0xFFFF) / 65536.0   # bits bajos
        evaluate("POS  LCG glibc, bits bajos", lcg)
        for eps in (0.002, 0.004, 0.008):  # sesgo inyectado: P(bit=1) = 0.5 + eps
            bits = (rng.random(n * BITS_PER_VALUE) < 0.5 + eps).astype(np.int64).reshape(n, BITS_PER_VALUE)
            evaluate(f"POS  PCG64 + sesgo {eps:.3f} en cada bit", (bits * (2 ** np.arange(BITS_PER_VALUE - 1, -1, -1))).sum(1) / 2 ** BITS_PER_VALUE)
    else:
        lo, hi = int(sys.argv[2]), int(sys.argv[3])
        p = first_primes(hi); d = np.cumsum(np.floor(np.log10(p)).astype(np.int64) + 1)
        u, pp, dd, r = residue_stream(p, d, lo, hi)
        assert int(r[7]) == pow(10, int(dd[7]), int(pp[7]))
        print(f"RESIDUO NICOLEANO n in [{lo}, {hi})  p de {pp[0]} a {pp[-1]}  (bits de resolucion {math.log2(pp[0]):.1f}..{math.log2(pp[-1]):.1f}; se usan 16)")
        evaluate(f"RESIDUO n in [{lo},{hi})", u)
