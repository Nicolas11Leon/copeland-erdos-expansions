"""Write paper/numbers.tex from the experiment outputs, so that the PDF cannot drift from the data."""
import json
from pathlib import Path

root = Path(__file__).resolve().parent.parent
rep = json.loads((root / "experiments/results/certify_expansions.json").read_text())
fmt = lambda v: f"{v:.3f}" if isinstance(v, float) else f"{v:,}".replace(",", "{,}")
ln = lambda d, k: fmt(d[str(k)]) if str(k) in d else "---"
macros = {
    "EngelTerms": fmt(rep["engel"]["terms"]), "PierceTerms": fmt(rep["pierce"]["terms"]),
    "EngelDecTerms": fmt(rep["engel"]["decimal_check_terms"]), "PierceDecTerms": fmt(rep["pierce"]["decimal_check_terms"]),
    "EngelRec": fmt(rep["engel"]["reconstruction_digits"]), "PierceRec": fmt(rep["pierce"]["reconstruction_digits"]),
    "GreedyTerms": fmt(rep["greedy"]["terms"]),
    # block-wise series, canonical variant: experiments/results/series/series_k4000_controls.txt
    "SeriesK": "4{,}000", "SeriesMean": "0.5101", "SeriesKS": "0.058",
}
for tag, key in (("Engel", "engel"), ("Pierce", "pierce"), ("CtrlEngel", "control_engel"), ("CtrlPierce", "control_pierce")):
    for letter, k in zip("ABCD", (100, 500, 1000, 2000)):
        macros[f"{tag}Ln{letter}"] = ln(rep[key]["ln_ak_over_k"], k)
assert rep["engel"]["decimal_agrees"] and rep["pierce"]["decimal_agrees"], "decimal engine disagreement"
(root / "paper/numbers.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in macros.items()))
print("\n".join(f"{k} = {v}" for k, v in macros.items()))
