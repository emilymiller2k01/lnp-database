#!/usr/bin/env python3
"""
make_4panel_contrast.py

Combines the four mRNA-vs-RNP physicochemical overlay histograms (size,
PDI, zeta potential, encapsulation efficiency) into a single 2x2 figure,
for the methodology/results Nature-format draft, which cites this as one
figure (figs/4_panel_contrast.png) rather than four separate ones.

Reuses the same styling and data source as make_cargo_contrast_figures.py
(physicochem_by_cargo.csv from export_mrna_vs_rnp_data.py) so the combined
panel is visually identical to the individual 19-22 figures it replaces.

Usage:
    python make_4panel_contrast.py --data-dir cargo_contrast_data --out figs/4_panel_contrast.png
"""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

SURFACE = "#fcfcfb"
INK_PRIMARY = "#0b0b0b"
INK_SECONDARY = "#52514e"
INK_MUTED = "#898781"
GRIDLINE = "#e1e0d9"
BASELINE = "#c3c2b7"
BLUE = "#2a78d6"     # categorical slot 1 -- mRNA
ORANGE = "#eb6834"   # categorical slot 2 -- RNP

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 11,
    "figure.dpi": 100,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "axes.edgecolor": BASELINE,
    "axes.labelcolor": INK_SECONDARY,
    "text.color": INK_PRIMARY,
    "xtick.color": INK_MUTED,
    "ytick.color": INK_MUTED,
})


def style_axes(ax):
    ax.yaxis.grid(True, color=GRIDLINE, linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    for spine in ["left", "bottom"]:
        ax.spines[spine].set_color(BASELINE)


def panel(ax, df, value_col, title, xlabel, bins=35, xlim=None, outlier_note_fn=None):
    notes = []
    for label, color, z in [("mRNA", BLUE, 1), ("RNP", ORANGE, 2)]:
        s = df.loc[df["cargo_group"] == label, value_col].dropna()
        n_total = len(s)
        if xlim is not None and outlier_note_fn:
            n_out = int(((s < xlim[0]) | (s > xlim[1])).sum())
            if n_out:
                notes.append(outlier_note_fn(label, n_out))
        ax.hist(s, bins=bins, range=xlim, density=True, color=color, alpha=0.55,
                edgecolor=color, linewidth=1.0, zorder=3 + z, label=f"{label} (n={n_total:,})")
    style_axes(ax)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Density")
    subtitle = ("  (" + "; ".join(notes) + ")") if notes else ""
    ax.set_title(f"{title}{subtitle}", color=INK_PRIMARY, fontsize=11, loc="left", pad=8)
    if xlim is not None:
        ax.set_xlim(xlim)
    ax.legend(frameon=False, fontsize=8.5, loc="upper right")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data-dir", default="cargo_contrast_data")
    p.add_argument("--out", default="figs/4_panel_contrast.png")
    args = p.parse_args()

    phys = pd.read_csv(Path(args.data_dir) / "physicochem_by_cargo.csv")
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))
    fig.patch.set_facecolor(SURFACE)
    for ax in axes.flat:
        ax.set_facecolor(SURFACE)

    def size_note(label, n_out):
        return f"{n_out} {label} point{'s' if n_out != 1 else ''} >1,000 nm not shown"

    panel(axes[0, 0], phys, "size_nm", "a. Particle size", "Size (nm)",
          xlim=(0, 1000), outlier_note_fn=size_note)
    panel(axes[0, 1], phys, "pdi", "b. Polydispersity index", "PDI")
    panel(axes[1, 0], phys, "zeta_potential_mv", "c. Zeta potential", "Zeta potential (mV)")
    panel(axes[1, 1], phys, "encapsulation_efficiency_pct", "d. Encapsulation efficiency",
          "Encapsulation efficiency (%)")

    fig.suptitle("mRNA vs. RNP physicochemical contrast", color=INK_PRIMARY, fontsize=13, y=0.995)
    fig.tight_layout()
    fig.savefig(out_path, facecolor=SURFACE)
    plt.close(fig)
    print(f"wrote {out_path}")


if __name__ == "__main__":
    main()
