#!/usr/bin/env python3
"""
make_supp_S9.py

Regenerates Supplementary Figure S9.

WHY THIS EXISTS -- what was wrong with the previous version:
  The old panel came from rnp_deep_dive() in explore_lnp.py, which selects the
  comparison group as "formulation_id IS NULL OR formulation_id NOT IN (rnp
  ids)". That is the 'not RNP' baseline the Methods explicitly rejects, because
  it folds siRNA, ASO, plasmid, tracer and unlabeled formulations into the
  comparison group. The caption nonetheless described it as "the same contrast
  underlying Table 4", which compares mRNA-linked against RNP-linked. It was a
  different contrast.

  Its quoted sample sizes (123 and 2,510) were also wrong for what was plotted:
  they sum to 2,633, the total row count of physicochemical_measurements, so
  they counted every physicochemical record rather than the size values the
  panel showed, and were described as "formulations" while being record counts.

  Finally the linear x-axis ran to ~17,500 nm, so every distribution was
  compressed into the leftmost few percent of the panel and nothing could be
  read off it.

WHAT THIS VERSION DOES DIFFERENTLY:
  - Groups by the SAME mutually exclusive mRNA-linked / RNP-linked rule used in
    Section 3.2, so the panel matches the contrast it claims to illustrate.
  - Plots on a log10 x-axis. Particle size is strongly right-skewed and bounded
    below by zero, and the RNP arm has genuine confirmed values above 1 um
    (Haley 2025). A log axis shows the whole range honestly rather than either
    crushing the distributions or silently clipping the tail -- which is this
    figure's reason to exist alongside Figure 3, where 14 RNP points above
    1,000 nm are not shown.
  - Overlays step outlines over low-alpha fills, so the smaller RNP arm (97
    records against 676) stays visible instead of being swamped.
  - Labels n and the median for each arm directly on the panel.

USAGE (figure is written next to the other paper figures):
  python make_supp_S9.py /scratch/em3g20/lnp_data/lnp.db --out figs/supp_S9_rnp_deep_dive.png
"""

import argparse
import sqlite3

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Categorical slots 1 and 2 from the validated reference palette, in fixed
# order. mRNA is slot 1 and RNP slot 2 everywhere in this paper; colour follows
# the cargo class, never its size or rank in a given panel.
C_MRNA = "#2a78d6"
C_RNP = "#eb6834"
INK = "#0b0b0b"
INK_SOFT = "#52514e"
GRID = "#d8d7d2"


def load(db_path):
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)

    grp = pd.read_sql(
        """SELECT f.formulation_id,
                  MAX(CASE WHEN e.cargo_class='mRNA' THEN 1 ELSE 0 END) AS is_m,
                  MAX(CASE WHEN e.cargo_class='RNP'  THEN 1 ELSE 0 END) AS is_r
           FROM formulations f
           JOIN experiments e ON e.formulation_id = f.formulation_id
           GROUP BY 1""",
        con,
    )
    grp["cargo"] = np.where(
        (grp.is_m == 1) & (grp.is_r == 0), "mRNA",
        np.where((grp.is_r == 1) & (grp.is_m == 0), "RNP", None),
    )
    grp = grp.dropna(subset=["cargo"])[["formulation_id", "cargo"]]

    size = pd.read_sql(
        "SELECT formulation_id, size_nm FROM physicochemical_measurements "
        "WHERE size_nm IS NOT NULL",
        con,
    ).merge(grp, on="formulation_id", how="inner")

    targets = pd.read_sql(
        """SELECT COALESCE(NULLIF(TRIM(e.delivery_target_clean), ''), '(unclassified)')
                    AS target
           FROM experiments e
           WHERE e.cargo_class = 'RNP'""",
        con,
    )
    con.close()
    return size, targets


def panel_size(ax, size):
    a = size.loc[size.cargo == "mRNA", "size_nm"].values
    b = size.loc[size.cargo == "RNP", "size_nm"].values
    lo = max(min(a.min(), b.min()), 1.0)
    hi = max(a.max(), b.max())
    bins = np.logspace(np.log10(lo), np.log10(hi), 44)

    for v, c, lab in ((a, C_MRNA, "mRNA-linked"), (b, C_RNP, "RNP-linked")):
        ax.hist(v, bins=bins, color=c, alpha=0.30, zorder=2)
        # step outline keeps the smaller arm legible over the larger fill
        ax.hist(v, bins=bins, histtype="step", color=c, linewidth=2.0, zorder=3)

    ax.set_xscale("log")
    for v, c in ((a, C_MRNA), (b, C_RNP)):
        ax.axvline(np.median(v), color=c, linestyle=(0, (4, 3)), linewidth=1.6, zorder=4)

    ax.set_xlabel("Particle size (nm, log scale)", color=INK)
    ax.set_ylabel("Number of measurement records", color=INK)
    ax.set_title("Particle size by cargo class", color=INK, fontsize=11, loc="left")

    # identity is carried by a legend, never by colour alone
    handles = [
        plt.Line2D([], [], color=C_MRNA, linewidth=2.5,
                   label=f"mRNA-linked  (n={len(a)}, median {np.median(a):.0f} nm)"),
        plt.Line2D([], [], color=C_RNP, linewidth=2.5,
                   label=f"RNP-linked  (n={len(b)}, median {np.median(b):.0f} nm)"),
    ]
    ax.legend(handles=handles, frameon=False, fontsize=8.5, loc="upper right",
              labelcolor=INK_SOFT)
    return len(a), len(b)


def panel_targets(ax, targets, top=14):
    vc = targets.target.value_counts().head(top).iloc[::-1]
    ax.barh(range(len(vc)), vc.values, color=C_RNP, height=0.72, zorder=2)
    ax.set_yticks(range(len(vc)))
    ax.set_yticklabels(vc.index, fontsize=8.5, color=INK_SOFT)
    ax.set_xlabel("Number of RNP experiments", color=INK)
    ax.set_title("RNP experiments by delivery target", color=INK, fontsize=11, loc="left")
    # direct labels on a single series: no legend needed, the title names it
    for i, v in enumerate(vc.values):
        ax.text(v + max(vc.values) * 0.015, i, str(v), va="center",
                fontsize=8, color=INK_SOFT)
    ax.set_xlim(0, max(vc.values) * 1.12)
    return int(vc.sum()), len(targets)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("db_path")
    ap.add_argument("--out", default="figs/supp_S9_rnp_deep_dive.png")
    ap.add_argument("--dpi", type=int, default=200)
    args = ap.parse_args()

    size, targets = load(args.db_path)

    plt.rcParams.update({
        "font.size": 9.5, "axes.edgecolor": GRID, "axes.labelcolor": INK,
        "xtick.color": INK_SOFT, "ytick.color": INK_SOFT,
        "figure.facecolor": "white", "axes.facecolor": "white",
    })
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.6))

    n_m, n_r = panel_size(axes[0], size)
    shown, total = panel_targets(axes[1], targets)

    for ax in axes:
        # recessive grid and axes; the data carries the panel
        ax.grid(axis="x" if ax is axes[1] else "y", color=GRID, linewidth=0.7, zorder=0)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)

    fig.tight_layout()
    fig.savefig(args.out, dpi=args.dpi, bbox_inches="tight")
    print(f"wrote {args.out}")
    print(f"  left  : mRNA-linked n={n_m} records, RNP-linked n={n_r} records")
    print(f"  right : {shown} of {total} RNP experiments shown in the top categories")
    nf_m = size[size.cargo == 'mRNA'].formulation_id.nunique()
    nf_r = size[size.cargo == 'RNP'].formulation_id.nunique()
    print(f"  (formulation counts behind those records: mRNA {nf_m}, RNP {nf_r})")


if __name__ == "__main__":
    main()
