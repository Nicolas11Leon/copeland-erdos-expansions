"""Certify the Engel, Pierce and greedy expansions of the Copeland-Erdos constant.

Primary certificate (a proof, paper Proposition 2): with L = 0.d1...dN and U = L + 10^-N, the
terms shared by the exact expansions of L and U are the terms of the constant.
Additional, independent checks of the certified terms:
  1. the same certificate recomputed from 2N digits must extend them;
  2. the `decimal` engine reproduces the prefix certifiable from 2*N_DEC digits;
  3. Horner reconstruction from the terms recovers the leading digits of the constant.
A real number with uniformly random digits is processed identically as a control.
Usage: PYTHONPATH=src python3 experiments/certify_expansions.py 1000000 200000
"""
import json, math, random, sys, time
from pathlib import Path
from ceexp import certified_interval, copeland_erdos_digits, engel, greedy_egyptian, pierce
from ceexp.constant import unlimited_int_digits
from ceexp.verify import engel_decimal, matching_digits, pierce_decimal, reconstruct

N = int(sys.argv[1]); N_DEC = int(sys.argv[2]); T0 = time.time()
data, res = Path("data"), Path("experiments/results"); res.mkdir(parents=True, exist_ok=True)
def log(*a): print(f"[{time.time() - T0:7.0f}s]", *a, flush=True)
def ln_profile(terms): return {k: math.log(terms[k - 1]) / k for k in (100, 500, 1000, 2000, 3000) if k <= len(terms)}
D2 = copeland_erdos_digits(2 * N); D = D2[:N]; log("digits ready")
report = {"digits_used": N}
for name, f, dec, alt in (("engel", engel, engel_decimal, False), ("pierce", pierce, pierce_decimal, True)):
    terms = certified_interval(f, D)
    log(f"{name}: {len(terms)} terms certified by the interval [L, U] at N = {N}")
    wider = certified_interval(f, D2)
    extends = wider[: len(terms)] == terms
    log(f"{name}: certificate from 2N digits gives {len(wider)} terms and extends the N-digit one: {extends}")
    small = certified_interval(f, D2[: 2 * N_DEC])
    same_dec = dec(D2[: 2 * N_DEC], len(small)) == small == terms[: len(small)]
    log(f"{name}: decimal engine reproduces the {len(small)} terms certifiable from {2 * N_DEC} digits: {same_dec}")
    with unlimited_int_digits():
        rec = matching_digits(reconstruct(terms, alt, N), D)
    log(f"{name}: reconstruction from the {len(terms)} terms matches {rec} of {N} digits")
    log(f"{name}: ln(a_k)/k = {ln_profile(terms)}")
    report[name] = dict(terms=len(terms), extends_with_2N=extends, terms_2N=len(wider), decimal_check_terms=len(small),
                        decimal_agrees=same_dec, reconstruction_digits=rec, ln_ak_over_k=ln_profile(terms))
    with unlimited_int_digits():
        (data / f"b_{name}_copeland_erdos.txt").write_text("".join(f"{i} {a}\n" for i, a in enumerate(terms, 1)))
    (res / f"ln_terms_{name}_copeland_erdos.json").write_text(json.dumps([math.log(a) for a in terms]))
g = certified_interval(greedy_egyptian, D, max_terms=64)
g2 = certified_interval(greedy_egyptian, D2, max_terms=64)
with unlimited_int_digits():
    log(f"greedy: {len(g)} terms certified; 2N certificate extends it: {g2[:len(g)] == g}; digits per term {[len(str(x)) for x in g]}")
    (data / "b_greedy_copeland_erdos.txt").write_text("".join(f"{i} {a}\n" for i, a in enumerate(g, 1)))
report["greedy"] = dict(terms=len(g), extends_with_2N=g2[: len(g)] == g)
rng = random.Random(2026)
R = "".join(rng.choice("0123456789") for _ in range(N))
for name, f in (("engel", engel), ("pierce", pierce)):
    t = certified_interval(f, R)
    log(f"CONTROL random real, {name}: {len(t)} terms, ln(a_k)/k = {ln_profile(t)}")
    report["control_" + name] = dict(terms=len(t), ln_ak_over_k=ln_profile(t))
    (res / f"ln_terms_{name}_random_control.json").write_text(json.dumps([math.log(a) for a in t]))
(res / "certify_expansions.json").write_text(json.dumps(report, indent=1))
log("done")
