"""Generate the JOSS publication figure: silent float divergence vs. certified prefixes.

Computes all data directly from ``ceexp``, ``float64``, ``decimal.Decimal``, and
``mpmath.mpf`` on the Copeland-Erdos constant C, and renders a two-panel
Okabe-Ito colorblind-safe figure to:
  - ``paper/figures/silent_divergence.png`` (300 DPI)
  - ``paper/figures/silent_divergence.pdf``

Usage:
    PYTHONPATH=src python3 paper/make_joss_figure.py
"""

from __future__ import annotations

import argparse
import math
from collections.abc import Sequence
from fractions import Fraction
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

from ceexp.benchmark import (
    first_divergence_index,
    run_decimal,
    run_float64,
    run_mpmath,
)
from ceexp.benchmark import (
    mpmath as _mpmath,
)
from ceexp.constant import copeland_erdos_digits, int_from_digits
from ceexp.expansions import (
    certified_interval,
    continued_fraction,
    engel,
    luroth,
    pierce,
)

ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = ROOT / "paper" / "figures"

# Okabe-Ito colorblind-safe palette
VERMILION = "#D55E00"
ORANGE = "#E69F00"
PURPLE = "#CC79A7"
TEAL = "#009E73"
BLUE = "#0072B2"
DARK = "#1F2937"
GRID_COLOR = "#E5E7EB"


def _log10_fraction(frac: Fraction) -> float:
    """Compute log10(frac) accurately for arbitrary-precision positive Fractions."""
    num, den = frac.numerator, frac.denominator
    shift_num = max(0, num.bit_length() - 53)
    shift_den = max(0, den.bit_length() - 53)
    scaled = (num >> shift_num) / (den >> shift_den)
    return math.log10(scaled) + (shift_num - shift_den) * math.log10(2.0)


def _trace_interval_widths(digits: str, mode: str) -> tuple[list[int], list[float]]:
    """Return step index k and residual log10(U_k - L_k) up to the exact cylinder split."""
    n_digits = len(digits)
    den = 10**n_digits
    xl = Fraction(int_from_digits(digits), den)
    xh = xl + Fraction(1, den)

    steps: list[int] = [0]
    widths: list[float] = [_log10_fraction(xh - xl)]
    k = 0
    while xl > 0 and xh > 0:
        if mode == "pierce":
            al = xl.denominator // xl.numerator
            ah = xh.denominator // xh.numerator
        elif mode == "engel":
            al = (xl.denominator + xl.numerator - 1) // xl.numerator
            ah = (xh.denominator + xh.numerator - 1) // xh.numerator
        else:
            raise ValueError(f"Unsupported mode: {mode!r}")

        if al != ah:
            break

        k += 1
        if mode == "pierce":
            xl, xh = 1 - al * xh, 1 - al * xl
        else:
            xl, xh = al * xl - 1, al * xh - 1
        steps.append(k)
        widths.append(_log10_fraction(xh - xl))
    return steps, widths


def collect_figure_data() -> dict[str, object]:
    """Compute divergence indices, certified lengths, and interval-width traces live."""
    digits_16 = copeland_erdos_digits(16)
    digits_1k = copeland_erdos_digits(1_000)
    digits_50k = copeland_erdos_digits(50_000)
    digits_1m = copeland_erdos_digits(1_000_000)

    specs = (
        ("pierce", "Pierce", pierce),
        ("engel", "Engel", engel),
        ("continued_fraction", "Continued\nfraction", continued_fraction),
        ("luroth", "Lüroth", luroth),
    )

    panel_a: list[dict[str, object]] = []
    for key, label, fn in specs:
        truth_50k = certified_interval(fn, digits_50k)
        limit = len(truth_50k)
        f64_div = first_divergence_index(truth_50k, run_float64(digits_50k, key, limit))
        dec_div = first_divergence_index(truth_50k, run_decimal(digits_50k, key, 1000, limit))
        mp_div = (
            first_divergence_index(truth_50k, run_mpmath(digits_50k, key, 1000, limit))
            if _mpmath is not None
            else None
        )
        cert_1k = len(certified_interval(fn, digits_1k))
        cert_1m = len(certified_interval(fn, digits_1m))
        panel_a.append(
            {
                "key": key,
                "label": label,
                "float64_div": f64_div,
                "decimal_div": dec_div,
                "mpmath_div": mp_div,
                "ceexp_1k": cert_1k,
                "ceexp_1m": cert_1m,
            }
        )

    panel_b = {
        "pierce_1k": _trace_interval_widths(digits_1k, "pierce"),
        "engel_1k": _trace_interval_widths(digits_1k, "engel"),
        "pierce_16": _trace_interval_widths(digits_16, "pierce"),
        "engel_16": _trace_interval_widths(digits_16, "engel"),
    }
    return {"panel_a": panel_a, "panel_b": panel_b}


def render_figure(data: dict[str, object], out_dir: Path = FIG_DIR) -> tuple[Path, Path]:
    """Render Panel A (divergence vs. certified prefix) and Panel B (width growth)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "mathtext.fontset": "dejavusans",
            "font.size": 8.5,
            "axes.edgecolor": "#4B5563",
            "axes.linewidth": 0.7,
            "xtick.color": DARK,
            "ytick.color": DARK,
            "text.color": DARK,
        }
    )

    fig, (ax_a, ax_b) = plt.subplots(
        1,
        2,
        figsize=(11.2, 4.7),
        gridspec_kw={"width_ratios": [1.22, 1.0], "wspace": 0.25},
    )

    # --- Panel A: Horizontal grouped bar chart on log10 scale ---
    rows: list[dict[str, object]] = data["panel_a"]  # type: ignore[assignment]
    n_groups = len(rows)
    bar_h = 0.145
    offsets = [2 * bar_h, bar_h, 0.0, -bar_h, -2 * bar_h]
    series_defs = (
        ("float64_div", "float64 — silent wrong term k", VERMILION, "///"),
        ("decimal_div", "Decimal(1000) — silent wrong term k", ORANGE, "///"),
        ("mpmath_div", "mpmath(1000) — silent wrong term k", PURPLE, "///"),
        ("ceexp_1k", "ceexp (N = 1,000) — certified halt (0 errors)", TEAL, None),
        ("ceexp_1m", "ceexp (N = 10⁶) — certified halt (0 errors)", BLUE, None),
    )

    y_centers = list(range(n_groups - 1, -1, -1))
    for s_idx, (field, label, color, hatch) in enumerate(series_defs):
        vals: list[float] = []
        ys: list[float] = []
        for g_idx, row in enumerate(rows):
            val = row[field]
            if val is None:
                continue
            vals.append(float(val))  # type: ignore[arg-type]
            ys.append(y_centers[g_idx] + offsets[s_idx])

        bars = ax_a.barh(
            ys,
            vals,
            height=bar_h * 0.88,
            color=color,
            edgecolor="white",
            linewidth=0.5,
            hatch=hatch,
            label=label,
            zorder=3,
        )
        for bar, val in zip(bars, vals):
            text_val = f"{int(val):,}"
            ax_a.text(
                val * 1.14,
                bar.get_y() + bar.get_height() / 2,
                text_val,
                va="center",
                ha="left",
                fontsize=7.3,
                color=DARK,
                fontweight="semibold" if field.startswith("ceexp") else "normal",
            )

    ax_a.set_xscale("log")
    ax_a.set_xlim(1.0, 3.5e8)
    ax_a.set_yticks(y_centers)
    ax_a.set_yticklabels([str(r["label"]) for r in rows], fontsize=8.5, fontweight="semibold")
    ax_a.set_xlabel("Term index $k$ (log scale): silent failure vs. certified prefix", fontsize=8.5)
    ax_a.set_title("A. Silent floating-point divergence vs. certified halting on $\\mathcal{C}$", fontsize=9.2, fontweight="bold", loc="left", pad=8)
    ax_a.grid(axis="x", which="major", color=GRID_COLOR, linewidth=0.7, zorder=0)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.xaxis.set_major_locator(mticker.LogLocator(base=10.0, numticks=9))
    ax_a.legend(
        loc="upper right",
        fontsize=6.5,
        frameon=True,
        facecolor="white",
        edgecolor="#D1D5DB",
        framealpha=0.96,
    )

    # --- Panel B: Step-by-step interval width log10(U_k - L_k) ---
    panel_b: dict[str, tuple[list[int], list[float]]] = data["panel_b"]  # type: ignore[assignment]
    k_p1k, w_p1k = panel_b["pierce_1k"]
    k_e1k, w_e1k = panel_b["engel_1k"]
    k_p16, w_p16 = panel_b["pierce_16"]
    k_e16, w_e16 = panel_b["engel_16"]

    ax_b.plot(k_p1k, w_p1k, color=BLUE, lw=2.0, label=f"Pierce ($N=1{{,}}000$, halt $k={k_p1k[-1]}$)", zorder=3)
    ax_b.plot(k_e1k, w_e1k, color=TEAL, lw=2.0, ls="-.", label=f"Engel ($N=1{{,}}000$, halt $k={k_e1k[-1]}$)", zorder=3)
    ax_b.plot(k_p16, w_p16, color=VERMILION, lw=1.4, ls="--", label=f"Pierce ($N=16$, halt $k={k_p16[-1]}$)", zorder=3)
    ax_b.plot(k_e16, w_e16, color=ORANGE, lw=1.4, ls=":", label=f"Engel ($N=16$, halt $k={k_e16[-1]}$)", zorder=3)

    # Exact certified halt markers
    ax_b.scatter([k_p1k[-1]], [w_p1k[-1]], color=BLUE, s=38, zorder=5, edgecolor="white", linewidth=0.7)
    ax_b.scatter([k_e1k[-1]], [w_e1k[-1]], color=TEAL, s=38, zorder=5, edgecolor="white", linewidth=0.7)
    ax_b.scatter([k_p16[-1]], [w_p16[-1]], color=VERMILION, s=32, zorder=5, edgecolor="white", linewidth=0.7)
    ax_b.scatter([k_e16[-1]], [w_e16[-1]], color=ORANGE, s=32, zorder=5, edgecolor="white", linewidth=0.7)

    # Exact cylinder-split annotations
    ax_b.axhline(0.0, color="#D1D5DB", lw=0.7, ls="--", zorder=1)
    ax_b.annotate(
        f"Exact cylinder split\n$k={k_p1k[-1]}$ (Pierce), $k={k_e1k[-1]}$ (Engel)\n$(1/L_{{k+1}} - 1/U_{{k+1}} > 1)$",
        xy=(k_e1k[-1], w_e1k[-1]),
        xytext=(31.0, -320.0),
        fontsize=7.2,
        color=DARK,
        bbox={"boxstyle": "round,pad=0.35", "fc": "#F9FAFB", "ec": "#D1D5DB", "lw": 0.7},
        arrowprops={"arrowstyle": "->", "color": "#4B5563", "lw": 0.8},
    )

    ax_b.annotate(
        "float64 fails silently\nat $k=7$ (Pierce), $k=9$ (Engel)",
        xy=(k_e16[-1], w_e16[-1]),
        xytext=(14.0, -145.0),
        fontsize=7.2,
        color=VERMILION,
        arrowprops={"arrowstyle": "->", "color": VERMILION, "lw": 0.8},
    )

    ax_b.set_xlim(0, 78)
    ax_b.set_ylim(-1040, 60)
    ax_b.set_xlabel("Expansion step $k$", fontsize=8.5)
    ax_b.set_ylabel(r"Residual interval width $\log_{10}(U_k - L_k)$", fontsize=8.5)
    ax_b.set_title("B. Exponential interval expansion to exact split", fontsize=9.2, fontweight="bold", loc="left", pad=8)
    ax_b.grid(True, color=GRID_COLOR, linewidth=0.7, zorder=0)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.legend(
        loc="lower right",
        fontsize=7.0,
        frameon=True,
        facecolor="white",
        edgecolor="#D1D5DB",
        framealpha=0.96,
    )

    fig.subplots_adjust(left=0.105, right=0.985, top=0.90, bottom=0.13, wspace=0.28)
    png_path = out_dir / "silent_divergence.png"
    pdf_path = out_dir / "silent_divergence.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    return png_path, pdf_path


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Generate JOSS silent-divergence vs. certified-prefix figure.")
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=FIG_DIR,
        help=f"Output directory for PNG and PDF figures (default: {FIG_DIR}).",
    )
    args = parser.parse_args(argv)

    data = collect_figure_data()
    png_path, pdf_path = render_figure(data, args.out_dir)
    print(f"Generated {png_path} and {pdf_path}")
    for row in data["panel_a"]:  # type: ignore[attr-defined]
        print(
            f"  {row['key']:18s}: float64={row['float64_div']}, "
            f"Decimal(1000)={row['decimal_div']}, mpmath(1000)={row['mpmath_div']}, "
            f"ceexp(1k)={row['ceexp_1k']}, ceexp(1M)={row['ceexp_1m']:,}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
