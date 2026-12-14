#!/usr/bin/env python3
"""
make_phys_dists_by_source.py

Provenance/QA consistency check for each physicochemical measure (size,
PDI, zeta potential, encapsulation efficiency): does an extreme value sit
inside one source dataset (expected, traceable) or is it scattered across
many (would suggest a systematic ingestion error rather than a real
physical outlier)?

Redesigned as a jittered strip plot rather than one box per source
dataset. The original per-source box-plot version broke down once the
real data arrived: ~27 source datasets in the size/PDI panels meant each
box got a sliver of vertical space and a label so long it had to wrap,
no matter how the figure was sized -- more space just meant a bigger
image, not a more readable one. The actual question this figure answers
doesn't need 27 individually labeled rows: it needs "does the flagged
source's data sit apart from everyone else's, or is it mixed in."

So each panel now draws at most two lanes:
  - every OTHER source's measurements pooled into one gray jittered
    strip (with a thin reference box for the median/IQR) -- if the
    QA-flagged source's problem were actually scattered across many
    sources, this pooled lane would itself show a stray tail out at
    the same extreme;
  - the QA-flagged source's own measurements as an orange jittered
    strip -- Haley 2025 (C16 ionizable-lipid aggregation, >1 um particle
    size) for the size panel, Lu 2025 (DOTAP cationic series, strongly
    positive zeta) for the zeta panel, per Methods, "Systematic outlier
    spot-checking."
For PDI and encapsulation efficiency, where Methods does not flag a
specific source, there is nothing to split out, so the panel is a single
pooled strip across all sources -- still far more legible than 20+
one-line boxes, and consistent with there being no known problem there.

Two colors carry meaning throughout: gray/blue = ordinary data, orange =
the specific source Methods names as a confirmed real outlier. Overplot
is handled with small, semi-transparent markers rather than by binning,
since the point of this figure is exactly to let the reader see how
dense or sparse the tails are.

Usage:
    python make_phys_dists_by_source.py --data-dir figure_data --out figs/phys_dists_by_source.png
"""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SURFACE = "#fcfcfb"
INK_PRIMARY = "#0b0b0b"
INK_SECONDARY = "#52514e"
INK_MUTED = "#898781"
GRIDLINE = "#e1e0d9"
BASELINE = "#c3c2b7"
BLUE = "#2a78d6"
ORANGE = "#eb6834"

RNG_SEED = 0  # fixed seed -> jitter is reproducible run to run

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 18,
    "figure.dpi": 100,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "axes.edgecolor": BASELINE,
    "axes.labelcolor": INK_SECONDARY,
    "axes.labelsize": 19,
    "text.color": INK_PRIMARY,
    "xtick.color": INK_MUTED,
    "xtick.labelsize": 16,
    "ytick.color": INK_MUTED,
})

# QA-confirmed real outliers (Methods, "Systematic outlier spot-checking"):
# {measure -> source_dataset key that is highlighted for that panel}. A
# measure with no entry here gets a single pooled lane (no known flagged
# source for it).
HIGHLIGHT_SOURCE = {
    "size_nm": "haley2025_acsnano_lung_rnp",
    "zeta_potential_mv": "lu2025_spleen_tropic_lnp",
}


def style_axes(ax):
    ax.xaxis.grid(True, color=GRIDLINE, linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    for spine in ["left", "bottom"]:
        ax.spines[spine].set_color(BASELINE)


def strip_lane(ax, rng, values, y, color, alpha, marker_size, band=0.34):
    """One jittered horizontal strip of points at lane y, plus a thin
    unfilled reference box (median/IQR/whiskers) drawn on top."""
    jitter = rng.uniform(-band, band, size=len(values))
    ax.scatter(values, np.full(len(values), y) + jitter,
               s=marker_size, color=color, alpha=alpha, linewidths=0,
               zorder=2)
    bp = ax.boxplot(
        [values], positions=[y], vert=False, widths=band * 1.6,
        showfliers=False, patch_artist=True, zorder=3,
        medianprops=dict(color=INK_PRIMARY, linewidth=2.2),
        whiskerprops=dict(color=INK_PRIMARY, linewidth=1.4, alpha=0.8),
        capprops=dict(color=INK_PRIMARY, linewidth=1.4, alpha=0.8),
        boxprops=dict(edgecolor=INK_PRIMARY, linewidth=1.6, alpha=0.85),
    )
    bp["boxes"][0].set_facecolor("none")


def panel(ax, df, value_col, title, xlabel, xlim=None, outlier_note=None):
    rng = np.random.default_rng(RNG_SEED)
    sub = df[["source_dataset", value_col]].dropna(subset=[value_col])
    highlight = HIGHLIGHT_SOURCE.get(value_col)
    has_highlight = highlight is not None and highlight in set(sub["source_dataset"])

    if has_highlight:
        flagged = sub.loc[sub["source_dataset"] == highlight, value_col].values
        other = sub.loc[sub["source_dataset"] != highlight, value_col].values
        n_other_sources = sub.loc[sub["source_dataset"] != highlight, "source_dataset"].nunique()
        strip_lane(ax, rng, other, 2, BLUE, 0.25, 26)
        strip_lane(ax, rng, flagged, 1, ORANGE, 0.55, 42)
        ax.set_yticks([1, 2])
        ax.set_yticklabels([
            f"{highlight}\n(n={len(flagged):,})",
            f"All other {n_other_sources} sources, pooled\n(n={len(other):,})",
        ])
        ax.set_ylim(0.4, 2.6)
        ax.text(0.99, 0.04, "orange = QA-confirmed real outlier source",
                 transform=ax.transAxes, ha="right", va="bottom",
                 fontsize=14, color=ORANGE)
    else:
        all_vals = sub[value_col].values
        n_sources = sub["source_dataset"].nunique()
        strip_lane(ax, rng, all_vals, 1, BLUE, 0.22, 26)
        ax.set_yticks([1])
        ax.set_yticklabels([f"All {n_sources} sources, pooled\n(n={len(all_vals):,})"])
        ax.set_ylim(0.4, 1.6)

    style_axes(ax)
    ax.tick_params(axis="y", length=0, pad=10)
    ax.tick_params(axis="x", labelsize=16)
    ax.set_xlabel(xlabel, fontsize=19, labelpad=10)
    # Outlier note goes on its own line rather than appended inline --
    # appended, a long note pushes the title wide enough to visually
    # collide with the title of the panel to its right.
    title_text = f"{title}\n({outlier_note})" if outlier_note else title
    ax.set_title(title_text, color=INK_PRIMARY, fontsize=21, loc="left", pad=14, linespacing=1.4)
    if xlim is not None:
        ax.set_xlim(xlim)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data-dir", default="figure_data")
    p.add_argument("--out", default="figs/phys_dists_by_source.png")
    args = p.parse_args()

    phys = pd.read_csv(Path(args.data_dir) / "physicochem_measurements.csv")
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(2, 2, figsize=(18, 12), constrained_layout=True)
    fig.set_constrained_layout_pads(hspace=0.12, wspace=0.1)
    fig.patch.set_facecolor(SURFACE)
    for ax in axes.flat:
        ax.set_facecolor(SURFACE)

    n_size_out = int((phys["size_nm"].dropna() > 1000).sum())
    panel(axes[0, 0], phys, "size_nm", "a. Particle size by source", "Size (nm)",
          xlim=(0, 1000), outlier_note=f"{n_size_out} points >1,000 nm off-scale")
    panel(axes[0, 1], phys, "pdi", "b. Polydispersity index by source", "PDI")
    panel(axes[1, 0], phys, "zeta_potential_mv", "c. Zeta potential by source", "Zeta potential (mV)",
          xlim=(-150, 50), outlier_note="1 point off-scale, unreviewed -- see caption")
    panel(axes[1, 1], phys, "encapsulation_efficiency_pct",
          "d. Encapsulation efficiency by source", "Encapsulation efficiency (%)")

    fig.suptitle("Physicochemical measurement distributions: QA-flagged source vs. all others",
                  color=INK_PRIMARY, fontsize=26)
    fig.savefig(out_path, facecolor=SURFACE)
    plt.close(fig)
    print(f"wrote {out_path}")


if __name__ == "__main__":
    main()