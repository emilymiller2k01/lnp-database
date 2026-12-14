#!/usr/bin/env python3
"""
make_round4_figures.py -- the revision figure: does a better representation help?

Reads results/representation/ only. Nothing is recomputed here, so the figure
cannot disagree with the table beside it.

THE FIGURE IS THREE PANELS BECAUSE THE ANSWER HAS THREE PARTS, AND THEY DO NOT
POINT THE SAME WAY.

  left    collisions. How many chemistry-grouped held-out structures carry a
          structure vector identical to a training structure. This is the
          68.2% of Section 3.5, recomputed for each encoding. A fix should
          drive it to zero.

  middle  what the chemistry-grouped and study-level splits score. The
          prediction when this was built was that removing the collisions
          would LOWER the grouped figure, since the collisions were inflating
          it. It does not: every richer encoding scores higher on every split.
          The collisions were real and removing them was not what moved the
          score; the added information did. That is worth stating plainly
          rather than quietly relabelling the panel.

  right   the thirteen zero-overlap studies: the only folds that test transfer
          across a library boundary. Bootstrap interval over folds, with the
          zero line AND the scrambled-label control drawn, because on these
          folds the control does not sit at zero either and an interval that
          clears zero has not thereby cleared chance.

The palette is Paper 1's, imported rather than redefined: split identity keeps
its colour across every figure in the paper so a reader learns it once.

USAGE
  python analysis/make_round4_figures.py [--out-dir figures/paper1]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from analysis.make_paper1_figures import C, _save  # one palette for the paper

REP = Path("results/representation")

# Display order is the order of the argument, not of the result: the paper's
# own encoding first, then the two fixes it proposed, then the graph model.
ORDER = [
    ("morgan_r2_bin_2048", "Morgan $r$=2, binary\n(used throughout)"),
    ("morgan_r2_count_2048", "Morgan $r$=2, counts"),
    ("morgan_r3_count_2048", "Morgan $r$=3, counts"),
    ("morgan_r4_count_4096", "Morgan $r$=4, counts"),
    ("physchem", "Physicochemical"),
    ("morgan_r2_count_physchem", "Counts +\nphysicochemical"),
    ("graph", "D-MPNN\n(learned graph)"),
]


def _load():
    coll = pd.read_csv(REP / "collisions_summary.csv")
    scores = pd.read_csv(REP / "representation_scores.csv")
    return coll, scores


def fig7_representation(out: Path):
    coll, scores = _load()
    present = [(k, lab) for k, lab in ORDER
               if (scores.representation == k).any()]
    assert present, "no representations found in representation_scores.csv"
    keys = [k for k, _ in present]
    labels = [lab for _, lab in present]
    ypos = np.arange(len(keys))[::-1]          # first row at the top

    fig, (axA, axB, axC) = plt.subplots(
        1, 3, figsize=(12.4, 0.62 * len(keys) + 2.0),
        gridspec_kw={"width_ratios": [1.0, 1.15, 1.0], "wspace": 0.42})

    # ---- left: collisions under the chemistry-grouped split ---------------
    # Two bars per row for the same reason panel B has two: the fingerprint
    # block is the quantity Section 3.5 reports, the full structure block is
    # what the model is actually given, and they are far apart for the
    # encoding the paper used. Drawn as bars rather than a bar plus a marker,
    # which collided with its own value labels.
    sel = coll[coll.split == "grouped_chem"]
    h = 0.34
    for block, colour, off, lab in [
            ("fingerprint", C["muted"], +h / 2, "Fingerprint block alone"),
            ("full", C["grouped_chem"], -h / 2, "Whole structure block")]:
        b = sel[sel.block == block].set_index("representation")
        first = True
        for y, k in zip(ypos, keys):
            if k not in b.index:
                continue
            frac = float(b.loc[k, "frac_structures"])
            axA.barh(y + off, frac, h, color=colour, edgecolor="white",
                     linewidth=1.2, label=lab if first else None)
            axA.text(frac + 0.015, y + off, f"{frac*100:.1f}%", va="center",
                     fontsize=7.5, color=C["text"])
            first = False
    for y, k in zip(ypos, keys):
        if not (sel.representation == k).any():
            axA.text(0.03, y, "no fixed structure vector", va="center",
                     fontsize=7.5, color=C["muted"], style="italic", zorder=4,
                     bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
    axA.set_yticks(ypos)
    axA.set_yticklabels(labels, fontsize=8)
    axA.set_xlim(0, 1.0)
    axA.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    axA.set_xticklabels(["0", "25%", "50%", "75%", "100%"])
    axA.set_xlabel("Held-out structures with an identical\ntraining structure")
    axA.set_title("Counts and physical descriptors\nclose the representation leak",
                  loc="left", fontweight="bold", fontsize=9.5)
    axA.xaxis.grid(True, color=C["grid"], lw=0.6)
    axA.set_axisbelow(True)
    axA.legend(fontsize=7.5, loc="lower center", bbox_to_anchor=(0.5, -0.30),
               ncol=1, handlelength=1.2)

    # ---- middle: the two splits, median over studies ----------------------
    for split, colour, off, lab in [
            ("grouped_chem", C["grouped_chem"], +h / 2, "Grouped by chemistry"),
            ("loso_publication", C["loso_publication"], -h / 2, "Leave one study out")]:
        s = scores[scores.split == split].set_index("representation")
        for y, k in zip(ypos, keys):
            if k not in s.index:
                continue
            v = float(s.loc[k, "median"])
            axB.barh(y + off, v, h, color=colour, edgecolor="white",
                     linewidth=1.2, label=lab if k == keys[0] else None)
            axB.text(v + 0.012, y + off, f"{v:+.3f}", va="center",
                     fontsize=7.5, color=C["text"])
    axB.set_yticks(ypos)
    axB.set_yticklabels([])
    axB.set_xlim(0, max(0.75, axB.get_xlim()[1]))
    axB.set_xlabel("Within-block Spearman $\\rho$ (median over studies)")
    axB.set_title("Every richer encoding scores\nhigher, on both splits",
                  loc="left", fontweight="bold", fontsize=9.5)
    axB.xaxis.grid(True, color=C["grid"], lw=0.6)
    axB.set_axisbelow(True)
    axB.legend(fontsize=7.5, loc="lower center", bbox_to_anchor=(0.5, -0.30),
               ncol=2, handlelength=1.2, columnspacing=1.2)

    # ---- right: the zero-overlap folds, with intervals --------------------
    z = scores[scores.get("zero_overlap_mean").notna()].set_index("representation") \
        if "zero_overlap_mean" in scores else scores.iloc[:0]
    axC.axvline(0, color=C["muted"], lw=1.0, ls=":")
    # the scrambled-label control on these same folds. It is not at zero, and
    # an interval clearing zero while sitting on top of it has shown nothing.
    ctrl = scores[(scores.representation == "SCRAMBLED")
                  & (scores.split == "loso_publication")
                  & (scores.model == "gbm")]
    if len(ctrl) and pd.notna(ctrl.iloc[0].get("zero_overlap_mean")):
        cv = float(ctrl.iloc[0].zero_overlap_mean)
        axC.axvline(cv, color=C["accent"], lw=1.2, ls="--",
                    label="scrambled-label control")
        axC.legend(fontsize=7.5, loc="lower center", bbox_to_anchor=(0.5, -0.30),
                   handlelength=1.6)
    for y, k in zip(ypos, keys):
        if k not in z.index:
            continue
        r = z.loc[k]
        axC.plot([r.zero_ci_low, r.zero_ci_high], [y, y], color=C["loso_publication"],
                 lw=2.0, solid_capstyle="round", alpha=0.55)
        axC.plot([r.zero_overlap_mean], [y], "o", ms=7,
                 color=C["loso_publication"], markeredgecolor="white", mew=1.2)
    axC.set_yticks(ypos)
    axC.set_yticklabels([])
    axC.set_xlabel("Mean $\\rho$ on the 13 zero-overlap studies\n"
                   "(bootstrap 95% interval over folds)")
    axC.set_title("Barely anything crosses a\nlibrary boundary", loc="left",
                  fontweight="bold", fontsize=9.5)
    axC.xaxis.grid(True, color=C["grid"], lw=0.6)
    axC.set_axisbelow(True)

    fig.text(0.012, -0.02,
             "Luminescence endpoints. Every row is the same data, splits, model "
             "class and aggregation; only the structure representation differs "
             "(the D-MPNN row also changes architecture).",
             fontsize=7.5, color=C["muted"])
    _save(fig, out, "fig7_representation")
    plt.close(fig)
    print(f"wrote {out/'fig7_representation.pdf'}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", default="figures/paper1")
    a = ap.parse_args(argv)
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    fig7_representation(out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
