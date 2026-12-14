#!/usr/bin/env python3
"""
make_cargo_contrast_figures.py

Builds the mRNA-vs-RNP contrast figures for the paper, from the CSVs
produced by export_mrna_vs_rnp_data.py.

This is where the "cross-cargo benchmarking" goal actually gets shown as a
result: earlier figures (make_paper_figures.py) show cargo-class counts and
aggregate physicochemical distributions SEPARATELY. This script overlays
the two groups directly so the contrast (or lack of one) is visible in a
single figure.

Color job: two named series (mRNA, RNP) being told apart is a genuine
CATEGORICAL job, not magnitude -- so both groups get a fixed hue each
(slot 1 blue = mRNA, the larger/baseline group; slot 2 orange = RNP, the
contrast group), always in that order, with a legend since n>=2 series.
This reuses the same validated categorical palette as make_paper_figures.py;
orange here is a full second series, not a reference-line accent, which is
what the palette's categorical slot order is *for*.

Distributions are plotted as density (not raw count) because the two
groups differ in n by ~2 orders of magnitude (RNP ~100-650 measurements,
mRNA tens of thousands) -- an overlay of raw counts would make the RNP
histogram invisible under the mRNA one. Density puts both on a comparable
shape-of-distribution footing; each group's n is stated in the legend so
the reader isn't misled about sample size.

Usage:
    python make_cargo_contrast_figures.py --data-dir /home/em3g20/lnp/cargo_contrast_data --outdir /home/em3g20/lnp/cargo_contrast_data_figures
"""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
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


def new_fig(figsize):
    fig, ax = plt.subplots(figsize=figsize)
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)
    return fig, ax


def style_axes(ax, horizontal=False):
    axis = ax.xaxis if horizontal else ax.yaxis
    axis.grid(True, color=GRIDLINE, linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    for spine in ["left", "bottom"]:
        ax.spines[spine].set_color(BASELINE)


def save(fig, outdir: Path, name: str):
    path = outdir / f"{name}.png"
    fig.savefig(path, facecolor=SURFACE)
    plt.close(fig)
    print(f"  wrote {name}.png")


def overlay_histogram(df, value_col, outdir, name, title, xlabel, bins=35, xlim=None, outlier_note_fn=None):
    """Density-normalized overlaid histogram: mRNA (blue) behind, RNP (orange)
    in front, both semi-transparent so overlap reads clearly."""
    fig, ax = new_fig((7, 4.6))
    hist_range = xlim

    notes = []
    for label, color, z in [("mRNA", BLUE, 1), ("RNP", ORANGE, 2)]:
        s = df.loc[df["cargo_group"] == label, value_col].dropna()
        n_total = len(s)
        if xlim is not None:
            n_out = int(((s < xlim[0]) | (s > xlim[1])).sum())
            if n_out and outlier_note_fn:
                notes.append(outlier_note_fn(label, n_out))
        ax.hist(s, bins=bins, range=hist_range, density=True, color=color, alpha=0.55,
                 edgecolor=color, linewidth=1.0, zorder=3 + z, label=f"{label} (n={n_total:,})")

    style_axes(ax)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Density")
    subtitle = ("  (" + "; ".join(notes) + ")") if notes else ""
    ax.set_title(f"{title}{subtitle}", color=INK_PRIMARY, fontsize=12, loc="left", pad=10)
    if xlim is not None:
        ax.set_xlim(xlim)
    ax.legend(frameon=False, fontsize=9.5, loc="upper right")
    fig.tight_layout()
    save(fig, outdir, name)


def composition_comparison(comp, outdir, name):
    """Grouped bar: mean mol% per lipid-recipe component, mRNA vs RNP,
    with the underlying n printed per bar since coverage differs a lot
    (RNP ~90-93 formulations with composition data, mRNA ~28,000+)."""
    components = [
        ("ionizable_mol_pct", "Ionizable"),
        ("helper_mol_pct", "Helper"),
        ("sterol_mol_pct", "Sterol"),
        ("peg_mol_pct", "PEG"),
    ]
    rows = []
    for col, label in components:
        for grp, color in [("mRNA", BLUE), ("RNP", ORANGE)]:
            s = comp.loc[comp["cargo_group"] == grp, col].dropna()
            rows.append({"component": label, "cargo_group": grp, "mean": s.mean(), "std": s.std(), "n": len(s)})
    df = pd.DataFrame(rows)

    fig, ax = new_fig((7.5, 4.8))
    x = np.arange(len(components))
    width = 0.32
    for i, (grp, color) in enumerate([("mRNA", BLUE), ("RNP", ORANGE)]):
        sub = df[df["cargo_group"] == grp].set_index("component").loc[[c[1] for c in components]]
        offset = (i - 0.5) * width
        bars = ax.bar(x + offset, sub["mean"], width, yerr=sub["std"], color=color, alpha=0.85,
                       zorder=3, capsize=3, error_kw={"linewidth": 1, "ecolor": INK_MUTED},
                       label=f"{grp} (n up to {sub['n'].max():,})")
        # n= label sits just above the x-axis, inside the bar's own colored
        # region -- horizontal and at a fixed small y (not scaled to bar
        # height) so it never has to cram into a short bar like PEG's.
        for xi, n in zip(x + offset, sub["n"]):
            ax.text(xi, 0.8, f"n={n:,}", ha="center", va="bottom", fontsize=7,
                     color=SURFACE, rotation=0)

    style_axes(ax)
    ax.set_xticks(x)
    ax.set_xticklabels([c[1] for c in components])
    ax.set_ylabel("Mean molar % of formulation (± SD)")
    ax.set_title("Lipid recipe composition: mRNA vs. RNP formulations", color=INK_PRIMARY,
                  fontsize=12, loc="left", pad=10)
    ax.legend(frameon=False, fontsize=9.5, loc="upper right")
    fig.tight_layout()
    save(fig, outdir, name)


def delivery_target_comparison(dt, outdir, name, top_n=10):
    """Within-group percentage (not raw count) so the very different total
    n's don't visually flatten the RNP bars to nothing."""
    dt = dt.copy()
    totals = dt.groupby("cargo_group")["n"].sum()
    dt["pct"] = dt.apply(lambda r: 100 * r["n"] / totals[r["cargo_group"]], axis=1)

    # rank targets by their max share in either group, keep the top_n
    pivot = dt.pivot_table(index="delivery_target_clean", columns="cargo_group", values="pct", fill_value=0)
    pivot["rank"] = pivot.max(axis=1)
    top = pivot.sort_values("rank", ascending=False).head(top_n).drop(columns="rank")
    top = top.sort_values("mRNA" if "mRNA" in top.columns else top.columns[0])

    fig, ax = new_fig((7.5, 5.2))
    y = np.arange(len(top))
    height = 0.32
    for i, (grp, color) in enumerate([("mRNA", BLUE), ("RNP", ORANGE)]):
        if grp not in top.columns:
            continue
        offset = (i - 0.5) * height
        ax.barh(y + offset, top[grp], height, color=color, alpha=0.85, zorder=3, label=grp)

    style_axes(ax, horizontal=True)
    ax.set_yticks(y)
    ax.set_yticklabels(top.index)
    ax.set_xlabel("Share of experiments within cargo group (%)")
    ax.set_title("Delivery target profile: mRNA vs. RNP experiments", color=INK_PRIMARY,
                  fontsize=12, loc="left", pad=10)
    ax.legend(frameon=False, fontsize=9.5, loc="lower right")
    ax.tick_params(axis="y", labelsize=9)
    fig.tight_layout()
    save(fig, outdir, name)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data-dir", default="/mnt/user-data/uploads/cargo_contrast_data")
    p.add_argument("--outdir", default="/home/claude/work/figures")
    args = p.parse_args()
    data_dir = Path(args.data_dir)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    print("Physicochemical contrast...")
    phys = pd.read_csv(data_dir / "physicochem_by_cargo.csv")

    def size_note(label, n_out):
        return f"{n_out} {label} point{'s' if n_out != 1 else ''} >1,000 nm not shown"

    overlay_histogram(phys, "size_nm", outdir, "19_contrast_size",
                       "Particle size: mRNA vs. RNP", "Size (nm)",
                       xlim=(0, 1000), outlier_note_fn=size_note)
    overlay_histogram(phys, "pdi", outdir, "20_contrast_pdi",
                       "Polydispersity index: mRNA vs. RNP", "PDI")
    overlay_histogram(phys, "zeta_potential_mv", outdir, "21_contrast_zeta",
                       "Zeta potential: mRNA vs. RNP", "Zeta potential (mV)")
    overlay_histogram(phys, "encapsulation_efficiency_pct", outdir, "22_contrast_encapsulation",
                       "Encapsulation efficiency: mRNA vs. RNP", "Encapsulation efficiency (%)")

    print("Composition contrast...")
    comp = pd.read_csv(data_dir / "lipid_composition_by_cargo.csv")
    composition_comparison(comp, outdir, "23_contrast_composition")

    print("Delivery target contrast...")
    dt = pd.read_csv(data_dir / "delivery_target_by_cargo.csv")
    delivery_target_comparison(dt, outdir, "24_contrast_delivery_target")

    print(f"\nAll contrast figures written to {outdir.resolve()}")


if __name__ == "__main__":
    main()