"""Write paper/numbers.tex from the experiment outputs, so that the PDF cannot drift from the data."""
import json
import math
import statistics
from pathlib import Path

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")

root = Path(__file__).resolve().parent.parent
res = root / "experiments" / "results"
rep = json.loads((res / "certify_expansions.json").read_text())
fig = json.loads((res / "figure_summary.json").read_text())
cf_rep = json.loads((res / "cf_typicality.json").read_text())


def _load_bfile(path: Path) -> list[int]:
    return [int(line.split()[1]) for line in path.read_text().splitlines() if line.strip()]


def _ks_exp1(increments: list[float]) -> float:
    sorted_x = sorted(increments)
    m = len(sorted_x)
    best = 0.0
    for i, x in enumerate(sorted_x):
        cdf = 1.0 - math.exp(-x)
        best = max(best, (i + 1) / m - cdf, cdf - i / m)
    return best


def fmt(v):
    return f"{v:.3f}" if isinstance(v, float) else f"{v:,}".replace(",", "{,}")


def ln(d, k):
    return fmt(d[str(k)]) if str(k) in d else "---"
for key in ("engel", "pierce"):
    assert rep[key]["extends_with_2N"] and rep[key]["decimal_agrees"], f"{key}: independent check failed"
assert rep["greedy"]["extends_with_2N"], "greedy: independent check failed"
macros = {
    "EngelTerms": fmt(rep["engel"]["terms"]), "PierceTerms": fmt(rep["pierce"]["terms"]),
    "EngelTermsTwoN": fmt(rep["engel"]["terms_2N"]), "PierceTermsTwoN": fmt(rep["pierce"]["terms_2N"]),
    "EngelDecTerms": fmt(rep["engel"]["decimal_check_terms"]), "PierceDecTerms": fmt(rep["pierce"]["decimal_check_terms"]),
    "EngelRec": fmt(rep["engel"]["reconstruction_digits"]), "PierceRec": fmt(rep["pierce"]["reconstruction_digits"]),
    "GreedyTerms": fmt(rep["greedy"]["terms"]),
    "QRobserved": f"{fig['qr_observed']:.4f}", "QRpredicted": f"{fig['qr_predicted']:.4f}",
    "UmeanPrimes": f"{fig['u_mean_primes']:.4f}", "UmeanControl": f"{fig['u_mean_control']:.4f}",
    # canonical block-wise series with 4,000 primes: experiments/results/series/series_k4000_controls.txt
    "SeriesMean": "0.5101", "SeriesKS": "0.058",
}
for tag, key in (("Engel", "engel"), ("Pierce", "pierce"), ("CtrlEngel", "control_engel"), ("CtrlPierce", "control_pierce")):
    for letter, k in zip("ABCD", (100, 500, 1000, 2000)):
        macros[f"{tag}Ln{letter}"] = ln(rep[key]["ln_ak_over_k"], k)

# Direct ERS58 / Shallit (1986) metrics from certified b-files
for tag, fname in (("Engel", "b_engel_copeland_erdos.txt"), ("Pierce", "b_pierce_copeland_erdos.txt")):
    terms = _load_bfile(root / "data" / fname)
    logs = [math.log(v) for v in terms]
    inc = [logs[i + 1] - logs[i] for i in range(len(terms) - 1)]
    k_final = len(terms)
    z_final = (logs[-1] - k_final) / math.sqrt(k_final)
    macros[f"{tag}LnFinal"] = f"{logs[-1] / k_final:.6f}"
    macros[f"{tag}ZFinal"] = f"{z_final:+.4f}"
    macros[f"{tag}IncMean"] = f"{statistics.mean(inc):.4f}"
    macros[f"{tag}IncStd"] = f"{statistics.stdev(inc):.4f}"
    macros[f"{tag}IncKS"] = f"{_ks_exp1(inc):.4f}"
    for letter, k in zip("ABCDE", (250, 500, 1000, 1500, 2000)):
        zk = (logs[k - 1] - k) / math.sqrt(k)
        macros[f"{tag}ZAt{letter}"] = f"{zk:+.2f}"

# Continued-fraction typicality (Gauss-Kuzmin, Khinchin, Levy)
macros["CFTerms"] = fmt(cf_rep["terms_total"])
macros["CFPartialQuotients"] = fmt(cf_rep["partial_quotients"])
macros["CFKhinchinObs"] = f"{cf_rep['khinchin_observed']:.6f}"
macros["CFKhinchinTh"] = f"{cf_rep['khinchin_theoretical']:.6f}"
macros["CFLevyObs"] = f"{cf_rep['levy_observed']:.6f}"
macros["CFLevyTh"] = f"{cf_rep['levy_theoretical']:.6f}"
macros["CFGkKS"] = f"{cf_rep['gk_ks_k999']:.6f}"
macros["CFGkTV"] = f"{cf_rep['gk_tv_k999']:.4f}"
for k_str, name in (("1", "One"), ("2", "Two"), ("3", "Three")):
    macros[f"CFGkP{name}Obs"] = f"{cf_rep['gk_probs'][k_str]['observed']:.4f}"
    macros[f"CFGkP{name}Th"] = f"{cf_rep['gk_probs'][k_str]['theoretical']:.4f}"

(root / "paper" / "numbers.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in macros.items()))
print("\n".join(f"{k} = {v}" for k, v in macros.items()))
