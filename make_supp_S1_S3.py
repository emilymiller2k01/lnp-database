#!/usr/bin/env python3
"""
make_supp_S1_S3.py

Regenerates Supplementary Figures S1 (lipids by functional class) and
S3 (3D conformer coverage by class).

WHY THIS EXISTS:
  Both figures grouped on the raw `lipid_class` string, which silently dropped
  every label carrying a parenthetical qualifier. Eight such labels exist,
  covering 12 lipids:

      ionizable (structure unconfirmed)            4
      helper (phosphatidylcholine)                 2
      fifth component (anionic surfactant)         1
      helper (phosphatidylcholine, unspecified)    1
      helper (phosphatidylethanolamine)            1
      helper (phosphatidylserine)                  1
      ionizable (protonatable, pH-dependent)       1
      sterol (cationic)                            1

  So the S1 bars summed to 25,675 against the 25,687 LNP-relevant lipids that
  Table 1 and Section 1 report, and the caption's claim that the breakdown
  "underlies the 25,687 count" was false by 12.

  These lipids are not unclassified -- they are classified more finely than the
  eight-bucket breakdown. The correct fix is therefore to fold each qualifier
  into its parent class, not to add an "unclassified" bar. After normalisation
  the bars sum to exactly 25,687.

  `fifth component (anionic surfactant)` has no parent among the eight classes
  and is folded into `other`; change FIFTH_COMPONENT_AS below to give it its own
  bar instead.

  The same bug affected S3, and S3's numbers additionally disagreed with
  Methods 2.7.4, which reported 25,250/25,464 ionizable lipids with a conformer
  against the true 25,402/25,538. The counts printed by this script are the
  ones that section should state.

USAGE:
  python make_supp_S1_S3.py /scratch/em3g20/lnp_data/lnp.db --outdir figs
"""

import argparse
import sqlite3

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

# where "fifth component (anionic surfactant)" is counted; None gives it its own bar
FIFTH_COMPONENT_AS = "other"

# single-hue magnitude charts: one series, so no legend -- the title names it.
# Slot 1 of the validated reference palette.
BAR = "#2a78d6"
INK = "#0b0b0b"
INK_SOFT = "#52514e"
GRID = "#d8d7d2"


def load(db_path):
    """Curated LNP-relevant lipids, with parenthetical qualifiers normalised."""
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    d = pd.read_sql(
        """SELECT l.lipid_class,
                  COUNT(*) AS n,
                  SUM(CASE WHEN sf.lipid_id IS NOT NULL THEN 1 ELSE 0 END) AS n3d
           FROM lipids l
           LEFT JOIN (SELECT DISTINCT lipid_id
                      FROM lipid_structure_files
                      WHERE lipid_id IS NOT NULL) sf
             ON sf.lipid_id = l.lipid_id
           -- SwissLipids reference entries carry an SLM: identifier in this
           -- column and are not LNP-relevant curated lipids
           WHERE l.lipid_class IS NOT NULL AND l.lipid_class NOT LIKE 'SLM:%'
           GROUP BY l.lipid_class""",
        con,
    )
    con.close()

    d["parent"] = d.lipid_class.str.replace(r"\s*\(.*\)", "", regex=True).str.strip()
    if FIFTH_COMPONENT_AS:
        d.loc[d.parent == "fifth component", "parent"] = FIFTH_COMPONENT_AS

    g = d.groupby("parent", as_index=False)[["n", "n3d"]].sum()
    g["pct3d"] = 100 * g.n3d / g.n
    return g.sort_values("n", ascending=False).reset_index(drop=True), d


def style(ax, xgrid=False):
    ax.grid(axis="x" if xgrid else "y", color=GRID, linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_color(GRID)
    ax.spines["bottom"].set_color(GRID)


def fig_s1(g, out):
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    ax.bar(range(len(g)), g.n, color=BAR, width=0.68, zorder=2)
    ax.set_yscale("log")
    ax.set_xticks(range(len(g)))
    ax.set_xticklabels(g.parent, rotation=28, ha="right", color=INK_SOFT)
    ax.set_ylabel("Number of lipids (log scale)", color=INK)
    ax.set_title("Unique lipids per class (curated classes)", color=INK,
                 fontsize=11, loc="left")
    # few bars, so every one is directly labelled
    for i, v in enumerate(g.n):
        ax.text(i, v * 1.18, f"{v:,}", ha="center", fontsize=8.5, color=INK_SOFT)
    ax.set_ylim(0.6, g.n.max() * 3.2)
    style(ax)
    fig.tight_layout()
    fig.savefig(out, dpi=200, bbox_inches="tight")
    print(f"wrote {out}")


def fig_s3(g, out):
    h = g.sort_values("pct3d").reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(7.6, 4.0))
    ax.barh(range(len(h)), h.pct3d, color=BAR, height=0.66, zorder=2)
    ax.set_yticks(range(len(h)))
    ax.set_yticklabels(h.parent, color=INK_SOFT)
    ax.set_xlabel("3D structures generated (% of lipids)", color=INK)
    ax.set_title("3D structure coverage by lipid class", color=INK,
                 fontsize=11, loc="left")
    for i, (p, n) in enumerate(zip(h.pct3d, h.n)):
        ax.text(p + 1.6, i, f"{p:.0f}%  (n={n:,})", va="center", fontsize=8.5,
                color=INK_SOFT)
    ax.set_xlim(0, 128)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    style(ax, xgrid=True)
    fig.tight_layout()
    fig.savefig(out, dpi=200, bbox_inches="tight")
    print(f"wrote {out}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("db_path")
    ap.add_argument("--outdir", default="figs")
    args = ap.parse_args()

    g, raw = load(args.db_path)

    print("=== normalised classes ===")
    print(g.to_string(index=False, float_format=lambda v: f"{v:.1f}"))
    print(f"\nSUM = {g.n.sum():,}   (Table 1 / Section 1 report 25,687)")
    folded = raw[raw.lipid_class.str.contains(r"\(")]
    print(f"folded {len(folded)} qualified labels covering {folded.n.sum()} lipids:")
    for _, r in folded.sort_values("n", ascending=False).iterrows():
        print(f"    {r.lipid_class:45s} {r.n}")

    ion = g[g.parent == "ionizable"].iloc[0]
    print(f"\nFOR METHODS 2.7.4: ionizable conformer coverage is "
          f"{int(ion.n3d):,}/{int(ion.n):,} ({ion.pct3d:.1f}%)")
    print("  (that section currently states 25,250/25,464)")

    plt.rcParams.update({
        "font.size": 9.5, "axes.edgecolor": GRID, "axes.labelcolor": INK,
        "xtick.color": INK_SOFT, "ytick.color": INK_SOFT,
        "figure.facecolor": "white", "axes.facecolor": "white",
    })
    fig_s1(g, f"{args.outdir}/supp_S1_lipid_class_distribution.png")
    fig_s3(g, f"{args.outdir}/supp_S3_3d_structure_coverage_by_class.png")


if __name__ == "__main__":
    main()
