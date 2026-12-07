"""Generate the figures of the paper from the data (needs numpy and matplotlib).

Usage: PYTHONPATH=src python3 paper/make_figures.py [figure ...]
Figures: growth, small_values, qr_fraction, rounding_factor (default: all).
"""
import json
import math
import random
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from ceexp import blockwise_series, first_primes, prime_blockwise_series

ROOT = Path(__file__).resolve().parent.parent
FIG = ROOT / "paper" / "figures"
RES = ROOT / "experiments" / "results"
FIG.mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9, "axes.linewidth": 0.6,
                     "figure.figsize": (5.4, 2.8), "savefig.bbox": "tight"})
GRAY, BLACK, BLUE = "0.55", "0.05", "#1f4e9c"


def residue_data(N=1_000_000):
    """p, d(n), r(n), ord_p(10) for n <= N (numpy, exact integer arithmetic)."""
    limit = int(N * (math.log(N) + math.log(math.log(N)) + 2))
    sieve = np.ones(limit + 1, dtype=bool)
    sieve[:2] = False
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = False
    p = np.nonzero(sieve)[0][:N].astype(np.int64)
    d = np.cumsum(np.floor(np.log10(p)).astype(np.int64) + 1)

    def vpow(base, e, m):
        res = np.ones_like(m)
        b = base % m
        e = e.copy()
        while e.any():
            res = np.where((e & 1).astype(bool), res * b % m, res)
            b = b * b % m
            e >>= 1
        return res

    r = vpow(np.full_like(p, 10), d, p)
    spf = np.zeros(int(p[-1]) + 1, dtype=np.int32)
    for q in range(2, int(p[-1] ** 0.5) + 1):
        if spf[q] == 0:
            block = spf[q * q::q]
            block[block == 0] = q
    order = np.zeros(N, dtype=np.int64)
    for i, q0 in enumerate(p.tolist()):
        if q0 in (2, 5):
            continue
        m = x = q0 - 1
        fs = set()
        while x > 1:
            f = int(spf[x]) or x
            fs.add(f)
            x //= f
        for f in fs:
            while m % f == 0 and pow(10, m // f, q0) == 1:
                m //= f
        order[i] = m
    qr = vpow(r, (p - 1) // 2, p) == 1
    leg10 = vpow(np.full_like(p, 10), (p - 1) // 2, p) == 1
    return p, d, r, order, qr, leg10


def fig_growth():
    fig, axes = plt.subplots(1, 2, sharey=True)
    for ax, name, title in ((axes[0], "engel", "Engel"), (axes[1], "pierce", "Pierce")):
        for src, style, label in ((f"ln_terms_{name}_random_control.json", dict(color=GRAY, lw=0.8), "random real"),
                                  (f"ln_terms_{name}_copeland_erdos.json", dict(color=BLUE, lw=1.0), r"$\mathcal{C}$")):
            ln = np.array(json.loads((RES / src).read_text()))
            k = np.arange(1, len(ln) + 1)
            ax.plot(k, ln / k, label=label, **style)
        ax.axhline(1.0, color=BLACK, lw=0.6, ls="--")
        ax.set_title(title)
        ax.set_xlabel("$k$")
        ax.set_ylim(0.6, 1.4)
    axes[0].set_ylabel(r"$\ln(a_k)/k$")
    axes[0].legend(frameon=False)
    fig.savefig(FIG / "growth.pdf")


def fig_small_values(data):
    p, d, r, order, qr, leg10 = data
    ok = order > 0
    n = np.arange(1, len(p) + 1)[ok]
    fig, ax = plt.subplots()
    ax.step(n, np.cumsum(r[ok] == 1), where="post", color=BLUE, lw=1.0, label=r"observed $\#\{r(n)=1\}$")
    ax.plot(n, np.cumsum(1.0 / order[ok]), color=BLACK, lw=0.9, label=r"order model $\sum 1/\mathrm{ord}_{p_n}(10)$")
    ax.plot(n, np.cumsum(1.0 / p[ok]), color=GRAY, lw=0.9, ls="--", label=r"naive model $\sum 1/p_n$")
    ax.set_xscale("log")
    ax.set_xlabel("$n$")
    ax.set_ylabel("count up to $n$")
    ax.legend(frameon=False)
    fig.savefig(FIG / "small_values.pdf")


def fig_qr_fraction(data):
    p, d, r, order, qr, leg10 = data
    sel = p > 5
    n = np.arange(1, len(p) + 1)[sel]
    obs = np.cumsum(qr[sel]) / np.arange(1, sel.sum() + 1)
    pred = 0.5 + 0.5 * np.cumsum(d[sel] % 2 == 0) / np.arange(1, sel.sum() + 1)
    fig, ax = plt.subplots()
    ax.plot(n, obs, color=BLUE, lw=1.0, label="observed proportion of quadratic residues")
    ax.plot(n, pred, color=BLACK, lw=0.8, ls="--", label=r"Heuristic: $\frac{1}{2} + \frac{1}{2} f_{\mathrm{even}}(n)$")
    for edge in (25, 168, 1229, 9592, 78498, 664579):
        ax.axvline(edge, color="0.85", lw=0.6, zorder=0)
    ax.set_xscale("log")
    ax.set_xlim(10, len(p))
    ax.set_ylim(0.4, 1.0)
    ax.set_xlabel("$n$ (vertical lines: end of each block of $L$-digit primes)")
    ax.legend(frameon=False, loc="lower center")
    fig.savefig(FIG / "qr_fraction.pdf")
    return float(obs[-1]), float(pred[-1])


def fig_rounding_factor(K=3000):
    u = np.array([t.u for t in prime_blockwise_series(K)][100:])
    ps = first_primes(K)
    rng = random.Random(1)
    ctrl = [rng.randrange(10 ** (len(str(q)) - 1), 10 ** len(str(q))) for q in ps]
    uc = np.array([t.u for t in blockwise_series([(b, len(str(b))) for b in ctrl], 10, "ceil")][100:])
    fig, ax = plt.subplots()
    bins = np.linspace(0, 1, 21)
    ax.hist(uc, bins=bins, density=True, histtype="step", color=GRAY, lw=1.0, label="random blocks (control)")
    ax.hist(u, bins=bins, density=True, histtype="step", color=BLUE, lw=1.2, label="prime blocks")
    ax.axhline(1.0, color=BLACK, lw=0.6, ls="--")
    ax.set_xlabel(r"$u_k = a_k^2 E_k$")
    ax.set_ylabel("density")
    ax.legend(frameon=False, loc="lower center")
    fig.savefig(FIG / "rounding_factor.pdf")
    return float(u.mean()), float(uc.mean()), len(u)


if __name__ == "__main__":
    wanted = set(sys.argv[1:]) or {"growth", "small_values", "qr_fraction", "rounding_factor"}
    summary_path = RES / "figure_summary.json"
    summary = json.loads(summary_path.read_text()) if summary_path.exists() else {}
    if wanted & {"small_values", "qr_fraction"}:
        data = residue_data()
        if "small_values" in wanted:
            fig_small_values(data)
        if "qr_fraction" in wanted:
            summary["qr_observed"], summary["qr_predicted"] = fig_qr_fraction(data)
    if "rounding_factor" in wanted:
        summary["u_mean_primes"], summary["u_mean_control"], summary["u_count"] = fig_rounding_factor()
    if "growth" in wanted:
        fig_growth()
    summary_path.write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary, indent=1))
