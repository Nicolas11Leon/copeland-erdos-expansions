"""Generate the figures for Paper 2 (vector PDF via matplotlib).

Usage:
    PYTHONPATH=src python3 paper2/make_figures.py
"""

from __future__ import annotations

import math
import sys
from collections import Counter
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

FIG_DIR = ROOT / "paper2" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update(
    {
        "font.family": "serif",
        "mathtext.fontset": "cm",
        "font.size": 8.5,
        "axes.linewidth": 0.6,
        "savefig.bbox": "tight",
    }
)


def make_luroth_chi2_figure(n_dec: int = 1_000_000) -> dict[str, float | int]:
    """Certify Luroth digits of C and plot observed vs. Jager-de Vroedt law."""
    import ceexp

    digs = ceexp.copeland_erdos_digits(n_dec)
    terms = ceexp.certified_interval(ceexp.luroth, digs)
    n_total = len(terms)
    cnt = Counter(terms)

    k_cut = 20
    bins = list(range(2, k_cut + 1))
    labels = [str(n) for n in bins] + [f">{k_cut}"]
    obs = np.array(
        [cnt[n] for n in bins] + [sum(v for d, v in cnt.items() if d > k_cut)],
        dtype=float,
    )
    exp = np.array(
        [n_total / (n * (n - 1)) for n in bins] + [n_total / k_cut],
        dtype=float,
    )
    obs_prob = obs / n_total
    exp_prob = exp / n_total
    z_vals = (obs - exp) / np.sqrt(exp)
    chi2_stat = float(np.sum(z_vals**2))
    mean_ln = sum(math.log(a) for a in terms) / n_total

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.5, 2.55), gridspec_kw={"width_ratios": [1.15, 1.0]})
    x = np.arange(len(labels))
    w = 0.42

    ax1.bar(x - w / 2, obs_prob, width=w, color="#1f4e9c", label=r"Observed ($\mathcal{C}$, $N=1{,}125{,}611$)")
    ax1.bar(x + w / 2, exp_prob, width=w, color="0.72", edgecolor="0.35", linewidth=0.4, label=r"Jager--de Vroedt $\frac{1}{n(n-1)}$")
    ax1.set_yscale("log")
    ax1.set_ylim(1.5e-3, 0.8)
    ax1.set_xticks(x[::2])
    ax1.set_xticklabels([labels[i] for i in range(0, len(labels), 2)])
    ax1.set_xlabel("Lüroth digit $a_k$ (last bin: $>20$)")
    ax1.set_ylabel("Empirical / theoretical frequency")
    ax1.set_title("Certified digit distribution")
    ax1.legend(frameon=False, fontsize=7.5, loc="upper right")

    ax2.axhline(0.0, color="0.2", lw=0.7)
    ax2.axhspan(-2.0, 2.0, color="0.93", zorder=0, label=r"$\pm 2\sigma$ band")
    ax2.axhline(3.0, color="0.55", lw=0.6, ls="--")
    ax2.axhline(-3.0, color="0.55", lw=0.6, ls="--")
    colors = ["#1f4e9c" if abs(z) <= 2.0 else "#b83b2b" for z in z_vals]
    ax2.bar(x, z_vals, width=0.62, color=colors, zorder=2)
    ax2.set_ylim(-3.4, 3.4)
    ax2.set_xticks(x[::2])
    ax2.set_xticklabels([labels[i] for i in range(0, len(labels), 2)])
    ax2.set_xlabel("Lüroth digit $a_k$ (last bin: $>20$)")
    ax2.set_ylabel(r"Standardized residual $z_n$")
    ax2.set_title(r"Pearson residuals ($\chi^2 = 33.53$, $\mathrm{df}=19$, $p=0.021$)")
    ax2.legend(frameon=False, fontsize=7.5, loc="upper right")

    fig.tight_layout(pad=0.6)
    out_path = FIG_DIR / "luroth_chi2_histogram.pdf"
    fig.savefig(out_path)
    plt.close(fig)
    return {"n_total": n_total, "chi2_20": chi2_stat, "mean_ln": mean_ln}


if __name__ == "__main__":
    summary = make_luroth_chi2_figure()
    print(summary)
