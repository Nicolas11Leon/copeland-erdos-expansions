"""Pruebas controladas de la SERIE de Nico Leon (variante B, arrastre de deuda), distinta del residuo.

Aritmetica entera exacta: E_k se guarda como entero escalado por 10^W, con W = 2 d_K + 80 digitos.
  x_k = E_{k-1} + p_k * 10^-d_k ;  a_k = ceil(1/x_k) ;  E_k = x_k - 1/a_k ;  u_k = a_k^2 * E_k
Controles: mismos largos de bloque (d_k), pero bloques aleatorios en lugar de primos.
"""
import math, random, sys
import numpy as np
from scipy import stats

K = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
SKIP = 100            # se ignoran los primeros terminos (a pequeno: u se infla como a*f/(a-f))

def primes(n):
    ps, c = [], 2
    while len(ps) < n:
        if all(c % q for q in ps if q * q <= c): ps.append(c)
        c += 1
    return ps

def run(blocks):
    lens = [len(str(b)) for b in blocks]; d = np.cumsum(lens).tolist()
    W = 2 * d[-1] + 80; S = 10 ** W; e = 0; A, U = [], []
    for k, b in enumerate(blocks):
        x = e + b * 10 ** (W - d[k])
        a = (S + x - 1) // x
        e = x - S // a
        A.append(a); U.append((a * a * e * 10 ** 12 // S) / 1e12)
    return A, np.array(U), d

def summary(name, u):
    u = u[SKIP:]; n = len(u)
    chi = stats.chi2.sf(((np.histogram(u, 10, (0, 1))[0] - n / 10) ** 2 / (n / 10)).sum(), 9)
    ks = stats.kstest(u, "uniform").pvalue
    uc = u - u.mean(); ac1 = float((uc[:-1] * uc[1:]).mean() / uc.var())
    print(f"  {name:34s} media={u.mean():.4f} (z={(u.mean() - .5) / (math.sqrt(1 / 12) / math.sqrt(n)):+5.1f})  chi2 p={chi:.3f}  KS p={ks:.3f}  autocorr lag1={ac1:+.3f}")
    return u.mean()

if __name__ == "__main__":
    ps = primes(K)
    A, U, d = run(ps)
    print(f"K={K} primos (p_K={ps[-1]}, d_K={d[-1]} digitos)\n")
    # --- verificacion de la definicion contra los documentos
    claimed = [5, 34, 179, 1426, 87867, 7691935, 588231356, 52631578144, 4347826085491, 344827586203792, 32258064516124322, 2702702702702696249]
    print("[0] primeros 12 denominadores coinciden con los documentos:", A[:12] == claimed)
    W = 2 * d[-1] + 80
    # precision P(k) = -log10 E_k = 2 log10 a - log10 u
    P = lambda k: 2 * math.log10(A[k]) - math.log10(max(U[k], 1e-12)) if k > 0 else float("nan")
    print(f"    precision P(k)=-log10(E_k): k=5 -> {P(4):.2f} (doc: 11.2),  k=25 -> {P(24):.2f} (doc: 88.4),  k=100 -> {P(99):.1f} (doc: ~536)")
    ratio = [ (np.mean(np.diff([0] + [ps[i] for i in range(k)])) ) for k in (100,)]  # no usado
    # --- distribucion de u_k (primos)
    print("\n[1] Distribucion del factor u_k = a_k^2 * E_k  (k >= %d)" % SKIP)
    mp = summary("serie con PRIMOS", U)
    # --- control nulo: mismos largos, bloques aleatorios
    lens = [len(str(p)) for p in ps]; means = []
    SEEDS = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    for seed in range(SEEDS):
        rng = random.Random(seed)
        blocks = [rng.randrange(10 ** (L - 1), 10 ** L) for L in lens]
        means.append(summary(f"CONTROL bloques aleatorios (s={seed})", run(blocks)[1]))
    # --- control 2: enteros aleatorios coprimos con 10 (descarta el efecto 'terminar en 2 o 5')
    rng = random.Random(99); blocks = []
    for L in lens:
        while True:
            b = rng.randrange(10 ** (L - 1), 10 ** L)
            if b % 2 and b % 5: break
        blocks.append(b)
    summary("CONTROL aleatorios coprimos con 10", run(blocks)[1])
    by_len = {}
    for p_ in ps: by_len.setdefault(len(str(p_)), []).append(p_)
    rng = random.Random(7)
    for v in by_len.values(): rng.shuffle(v)
    pos = {L: 0 for L in by_len}; shuffled = []
    for L in lens: shuffled.append(by_len[L][pos[L]]); pos[L] += 1
    summary("CONTROL mismos primos barajados", run(shuffled)[1])
    print(f"    media del control ({SEEDS} semillas): {np.mean(means):.4f} +/- {np.std(means):.4f};  con primos: {mp:.4f}")
    # --- relacion con el residuo nicoleano
    r = np.array([pow(10, d[k], ps[k]) / ps[k] for k in range(K)])
    f = 1 - r
    c = np.corrcoef(U[SKIP:], f[SKIP:])[0, 1]
    print(f"\n[2] Relacion con el residuo nicoleano: corr(u_k, 1 - a(k)/p_k) = {c:+.4f}  (k>={SKIP}; 0 = independientes)")
    # --- eficiencia como aproximacion racional: log(1/error) / log(denominador comun)
    print("\n[3] Calidad como aproximacion racional (exponente = log(1/E)/log(Q), frente a T_k y frente a CE_10)")
    from fractions import Fraction
    from ceexp import copeland_erdos_digits, int_from_digits
    ce_digs = copeland_erdos_digits(500)
    ce_lo = Fraction(int_from_digits(ce_digs), 10 ** len(ce_digs))
    ce_hi = ce_lo + Fraction(1, 10 ** len(ce_digs))
    for k in (5, 10, 20, 40, 80):
        s = sum((Fraction(1, A[j]) for j in range(k)), Fraction(0)); Q = s.denominator
        err_t = 2 * math.log10(A[k - 1]) - math.log10(max(U[k - 1], 1e-12))
        e_ce = ce_hi - s
        err_ce = math.log10(e_ce.denominator) - math.log10(e_ce.numerator)
        print(
            f"  k={k:3d}: Q = 10^{math.log10(Q):.0f},  vs T_k: {err_t / math.log10(Q):.3f},"
            f"  vs CE_10: {err_ce / math.log10(Q):.3f},  ratio: {err_ce / err_t:.6f}"
        )
    if K >= 1000:
        # High-k certified cancellation ratio log(1/(CE_10 - S_k)) / log(1/(T_k - S_k)):
        # Propagate certified integer bounds for both E_k = T_k - S_k and CE_10 - S_k = (CE_10 - T_k) + E_k.
        ps_ext = primes(K + 1)
        d_ext = d + [d[-1] + len(str(ps_ext[-1]))]
        W_ext = 2 * d[-1] + 80
        S_ext = 10 ** W_ext
        e_lo = e_hi = 0
        e_bounds: dict[int, tuple[int, int]] = {}
        for idx, b_val in enumerate(ps):
            x_lo = e_lo + b_val * 10 ** (W_ext - d[idx])
            x_hi = e_hi + b_val * 10 ** (W_ext - d[idx])
            a_k = A[idx]
            q_k, r_k = divmod(S_ext, a_k)
            e_lo = max(0, x_lo - q_k - (1 if r_k else 0))
            e_hi = x_hi - q_k
            if (idx + 1) in (80, 1000):
                e_bounds[idx + 1] = (e_lo, e_hi)

        for k in (80, 1000):
            ek_lo, ek_hi = e_bounds[k]
            # -log10(E_k) lies in [W_ext - log10(ek_hi), W_ext - log10(ek_lo)]
            neglog_e_lo = W_ext - math.log10(ek_hi) - 1e-12
            neglog_e_hi = W_ext - math.log10(ek_lo) + 1e-12
            # CE_10 - S_k = (CE_10 - T_k) + E_k, scaled by 10^{W_ext}
            gap_lo = ps_ext[k] * 10 ** (W_ext - d_ext[k]) + ek_lo
            gap_hi = (ps_ext[k] + 1) * 10 ** (W_ext - d_ext[k]) + ek_hi
            neglog_ce_lo = W_ext - math.log10(gap_hi) - 1e-12
            neglog_ce_hi = W_ext - math.log10(gap_lo) + 1e-12
            ratio_lo = math.floor((neglog_ce_lo / neglog_e_hi) * 1e6) / 1e6
            ratio_hi = math.ceil((neglog_ce_hi / neglog_e_lo) * 1e6) / 1e6
            ratio_mid = 0.5 * (neglog_ce_lo / neglog_e_hi + neglog_ce_hi / neglog_e_lo)
            print(
                f"  ratio at k={k:4d}: [{ratio_lo:.6f}, {ratio_hi:.6f}]"
                f" (mid={ratio_mid:.9f}, D_k={d[k - 1]})"
            )
