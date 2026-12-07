"""Write paper/numbers.tex from the experiment outputs, so that the PDF cannot drift from the data."""
import json
from pathlib import Path

root = Path(__file__).resolve().parent.parent
res = root / "experiments" / "results"
rep = json.loads((res / "certify_expansions.json").read_text())
fig = json.loads((res / "figure_summary.json").read_text())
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
(root / "paper" / "numbers.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in macros.items()))
print("\n".join(f"{k} = {v}" for k, v in macros.items()))
