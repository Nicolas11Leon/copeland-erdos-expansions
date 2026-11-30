"""Certify the Engel, Pierce and greedy expansions of the Copeland-Erdos constant.

Three independent checks:
  1. agreement of the integer implementation at N and 2N digits;
  2. the `decimal` engine on the prefix certifiable with N_DEC digits;
  3. exact reconstruction of the constant from the certified terms.
Also runs the same expansions on a random real (control) to compare growth rates.
Usage: PYTHONPATH=src python3 experiments/certify_expansions.py 1000000 200000
"""
import json, math, random, sys, time
from pathlib import Path
from ceexp import certified, copeland_erdos_digits, engel, greedy_egyptian, pierce
from ceexp.constant import unlimited_int_digits
from ceexp.verify import engel_decimal, matching_digits, pierce_decimal, reconstruct

N = int(sys.argv[1]); N_DEC = int(sys.argv[2]); T0 = time.time()
out_dir = Path("data"); out_dir.mkdir(exist_ok=True)
def log(*a): print(f"[{time.time() - T0:7.0f}s]", *a, flush=True)
D = copeland_erdos_digits(2 * N); log("digits ready")
report = {"digits_used": N}
for name, f, dec, alt in (("engel", engel, engel_decimal, False), ("pierce", pierce, pierce_decimal, True)):
    terms = certified(f, D)                                            # N vs 2N
    log(f"{name}: {len(terms)} terms certified at N vs 2N")
    small = certified(f, D[: 2 * N_DEC])                               # prefix certifiable with N_DEC digits
    same_dec = dec(D[: 2 * N_DEC], len(small)) == small == terms[: len(small)]
    log(f"{name}: decimal engine agrees on {len(small)} terms: {same_dec}")
    with unlimited_int_digits():
        rec = matching_digits(reconstruct(terms, alt, 2 * N), D)
    log(f"{name}: reconstruction matches {rec} leading digits of the constant")
    ln_ratio = {k: math.log(terms[k - 1]) / k for k in (100, 500, 1000, 2000) if k <= len(terms)}
    log(f"{name}: ln(a_k)/k = {ln_ratio}")
    report[name] = dict(terms=len(terms), decimal_check_terms=len(small), decimal_agrees=same_dec,
                        reconstruction_digits=rec, ln_ak_over_k=ln_ratio)
    with unlimited_int_digits():
        (out_dir / f"b_{name}_copeland_erdos.txt").write_text("".join(f"{i} {a}\n" for i, a in enumerate(terms, 1)))
g = certified(greedy_egyptian, D, max_terms=64)
with unlimited_int_digits():
    log(f"greedy: {len(g)} terms certified; digits per term {[len(str(x)) for x in g]}")
with unlimited_int_digits():
    (out_dir / "b_greedy_copeland_erdos.txt").write_text("".join(f"{i} {a}\n" for i, a in enumerate(g, 1)))
report["greedy"] = dict(terms=len(g))
rng = random.Random(2026)
R = "".join(rng.choice("0123456789") for _ in range(2 * N))
for name, f in (("engel", engel), ("pierce", pierce)):
    t = certified(f, R)
    ln_ratio = {k: math.log(t[k - 1]) / k for k in (100, 500, 1000, 2000) if k <= len(t)}
    log(f"CONTROL random real, {name}: {len(t)} terms, ln(a_k)/k = {ln_ratio}")
    report["control_" + name] = dict(terms=len(t), ln_ak_over_k=ln_ratio)
Path("experiments/results").mkdir(exist_ok=True)
Path("experiments/results/certify_expansions.json").write_text(json.dumps(report, indent=1))
log("done")
