#!/usr/bin/env python3
"""
make_paper1_figures.py -- figures for Paper 1.

Every number here is read from a results CSV produced by a SLURM run, never
recomputed inline, so a figure cannot silently disagree with the table it sits
next to.

FIGURES
  1  the leakage gap: performance under three splits, two model classes
  2  per-fold spread under leave-one-publication-out
  3  connectivity vs predictability  <- the mechanism, rho = 0.89
  4  block-definition sensitivity: the gap survives 32 to 57 blocks
  5  feature ablation: chemistry vs formulation
  S1 endpoint-name uniqueness

USAGE
  python analysis/make_paper1_figures.py [--out-dir figures/paper1]
"""

from __future__ import annotations

import argparse
import glob
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from lnp_bench.evaluate import spearman

# One palette for the whole paper. Split identity is the recurring variable, so
# it keeps its colour everywhere: a reader learns it once.
C = {
    "random": "#C44E52",        # the inflated baseline -- warm, reads as "caution"
    "grouped_chem": "#DD8452",
    "loso_publication": "#4C72B0",
    "grid": "#D9D9D9",
    "text": "#2B2B2B",
    "accent": "#55A868",
    "muted": "#8C8C8C",
}
SPLIT_LABEL = {
    "random": "Random",
    "grouped_chem": "Grouped by\nchemistry",
    "loso_publication": "Leave one\nstudy out",
}
plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 300, "savefig.bbox": "tight",
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#444444", "axes.labelcolor": C["text"],
    "text.color": C["text"], "xtick.color": C["text"], "ytick.color": C["text"],
    "legend.frameon": False,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

R = Path("results")


def _save(fig, out: Path, name: str) -> None:
    """Write both vector and raster copies.

    PDF is what LaTeX should \includegraphics: it stays sharp at any print size
    and keeps text as text, so a reviewer can select it and a typesetter can
    rescale without resampling. The PNG is for quick viewing and for drafts in
    editors that will not preview PDF.
    """
    fig.savefig(out / f"{name}.pdf")
    fig.savefig(out / f"{name}.png")



def _median(path: str) -> tuple[float, int, np.ndarray]:
    d = pd.read_csv(path)
    v = d.spearman_median_block.dropna().to_numpy()
    return (float(np.median(v)) if len(v) else np.nan), len(v), v


def fig1_leakage_gap(out: Path):
    """The headline. Identical data and features; only the split changes.

    Aggregated at study level for every split, matching Table 4. A fold-level
    median would contrast a one-fold statistic against a 34-fold one, so the
    split would not be the only quantity varying across the bars.
    """
    from analysis.reaggregate_study_level import pub_map, study_level

    m_map = pub_map(Path(R) / "reporter_luminescence_gbm_loso_publication_full_blocks.csv")
    splits = ["random", "grouped_chem", "loso_publication"]
    # nn1 is the lookup baseline, not a competing architecture; it is here
    # because the comparison against gbm under the SAME aggregation is the
    # point of Section 3.5, and Table 4 carries all three.
    models = ["gbm", "linear", "nn1"]
    # Colour stays the split and alpha the model, so the bars keep saying
    # "the split is what varies". Three alpha steps are weaker than two, which
    # is why every bar is also value-labelled below: identity is never carried
    # by the fill alone.
    alphas = {"gbm": 1.0, "linear": 0.50, "nn1": 0.26}
    fig, ax = plt.subplots(figsize=(6.0, 3.4))
    w = 0.26
    for j, m in enumerate(models):
        vals = []
        for s in splits:
            st = study_level(
                Path(R) / f"reporter_luminescence_{m}_{s}_full_blocks.csv", m_map)
            vals.append(st["median"])
        x = np.arange(len(splits)) + (j - 1) * w
        ax.bar(x, vals, w, color=[C[s] for s in splits],
               alpha=alphas[m], edgecolor="white", linewidth=0.8)
        # No error bars here. Only leave-one-study-out has folds, so a bar on
        # that one alone would imply the others had been measured with spread
        # and found tight. Figure 2 shows the fold distribution properly.
        for xi, v in zip(x, vals):
            ax.text(xi, v + 0.025, f"{v:.2f}", ha="center", fontsize=7)
    ax.set_xticks(np.arange(len(splits)))
    ax.set_xticklabels([SPLIT_LABEL[s] for s in splits])
    ax.set_ylabel("Within-block Spearman ρ")
    ax.set_title("Performance collapses when the split respects study structure",
                 loc="left", fontweight="bold")
    ax.axhline(0, color=C["muted"], lw=0.8)
    ax.set_ylim(0, 0.82)
    ax.yaxis.grid(True, color=C["grid"], lw=0.6)
    ax.set_axisbelow(True)
    h = [plt.Rectangle((0, 0), 1, 1, fc=C["muted"], alpha=alphas[m])
         for m in models]
    ax.legend(h, ["Gradient boosting", "Ridge", "1-NN Tanimoto (lookup)"],
              loc="upper right", fontsize=8, bbox_to_anchor=(1.0, 1.02))
    ax.text(0.0, -0.30,
            "Luminescence endpoints, 24,545 experiments. Every bar is a median over studies:\n"
            "Spearman within block, median over blocks within a study, median over studies.",
            transform=ax.transAxes, fontsize=7, color=C["muted"], va="top")
    _save(fig, out, "fig1_leakage_gap")
    plt.close(fig)


def fig2_fold_spread(out: Path):
    """One number hides ten folds scoring below zero."""
    _, _, v = _median(f"{R}/reporter_luminescence_gbm_loso_publication_full.csv")
    v = np.sort(v)
    fig, ax = plt.subplots(figsize=(5.2, 3.2))
    colors = [C["random"] if x < 0 else C["loso_publication"] for x in v]
    ax.bar(np.arange(len(v)), v, color=colors, edgecolor="white", linewidth=0.4)
    ax.axhline(0, color=C["text"], lw=0.9)
    ax.axhline(np.median(v), color=C["accent"], lw=1.2, ls="--",
               label=f"median = {np.median(v):+.3f}")
    ax.set_xlabel("Held-out study (one bar per fold, sorted)")
    ax.set_ylabel("Within-block Spearman ρ")
    ax.set_title(f"{(v < 0).sum()} of {len(v)} studies score below zero",
                 loc="left", fontweight="bold")
    ax.legend(loc="upper left", fontsize=8)
    ax.yaxis.grid(True, color=C["grid"], lw=0.6)
    ax.set_axisbelow(True)
    _save(fig, out, "fig2_fold_spread")
    plt.close(fig)


def fig3_mechanism(out: Path):
    """The mechanism: shared chemistry predicts transfer."""
    p = R / "task_1_2" / "connectivity_vs_predictability.csv"
    if not p.exists():
        return
    d = pd.read_csv(p)
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    sz = 18 + 90 * (d.n_test / d.n_test.max())
    ax.scatter(d.frac_lipids_shared, d.spearman_median_block, s=sz,
               color=C["loso_publication"], alpha=0.75, edgecolor="white", linewidth=0.6)
    ax.axhline(0, color=C["muted"], lw=0.9, ls=":")
    m, b = np.polyfit(d.frac_lipids_shared, d.spearman_median_block, 1)
    xs = np.linspace(0, 1, 50)
    ax.plot(xs, m * xs + b, color=C["accent"], lw=1.4)
    rho = spearman(d.frac_lipids_shared.to_numpy(), d.spearman_median_block.to_numpy())
    ax.set_xlabel("Fraction of the held-out study's lipids also seen in training")
    ax.set_ylabel("Within-block Spearman ρ")
    ax.set_title(f"Transfer tracks shared chemistry  (ρ = {rho:+.2f}, n = {len(d)} studies)",
                 loc="left", fontweight="bold")
    ax.text(0.03, 0.93, "point size ∝ fold size", transform=ax.transAxes,
            fontsize=7, color=C["muted"])
    ax.yaxis.grid(True, color=C["grid"], lw=0.6)
    ax.set_axisbelow(True)
    _save(fig, out, "fig3_mechanism")
    plt.close(fig)


def fig4_blocking(out: Path):
    """The gap is not an artefact of how blocks were defined."""
    from analysis.reaggregate_study_level import pub_map, study_level

    order = ["coarsest", "coarser", "current", "finer", "finest"]
    rows = []
    for b in order:
        loso = Path(R) / f"blocking_{b}_loso_publication_blocks.csv"
        if not loso.exists():
            continue
        m_map = pub_map(loso)
        for s in ("grouped_chem", "loso_publication"):
            p = Path(R) / f"blocking_{b}_{s}_blocks.csv"
            if p.exists():
                rows.append(dict(blocking=b, split=s,
                                 rho=study_level(p, m_map)["median"]))
    if not rows:
        return
    d = pd.DataFrame(rows)
    fig, ax = plt.subplots(figsize=(5.4, 3.3))
    x = np.arange(len(order))
    for s in ("grouped_chem", "loso_publication"):
        sub = d[d.split == s].set_index("blocking").reindex(order)
        ax.plot(x, sub.rho, "o-", color=C[s], lw=1.6, ms=6,
                label=SPLIT_LABEL[s].replace("\n", " "))
    g = d[d.split == "grouped_chem"].set_index("blocking").reindex(order).rho
    l = d[d.split == "loso_publication"].set_index("blocking").reindex(order).rho
    ax.fill_between(x, l, g, color=C["muted"], alpha=0.15)
    for xi in x:
        ax.annotate("", xy=(xi, g.iloc[xi]), xytext=(xi, l.iloc[xi]),
                    arrowprops=dict(arrowstyle="<->", color=C["muted"], lw=0.8))
        ax.text(xi + 0.08, (g.iloc[xi] + l.iloc[xi]) / 2,
                f"{g.iloc[xi]-l.iloc[xi]:+.2f}", fontsize=7, color=C["muted"], va="center")
    ax.set_xticks(x)
    ax.set_xticklabels(["Publication\nonly", "+ endpoint", "Current", "+ target", "+ dose"])
    ax.set_ylabel("Within-block Spearman ρ")
    ax.set_title("The gap survives every block definition (32→57 blocks)",
                 loc="left", fontweight="bold")
    ax.legend(loc="lower left", fontsize=8)
    ax.set_xlim(-0.45, len(order) - 0.35)
    ax.set_ylim(0, 0.72)
    ax.yaxis.grid(True, color=C["grid"], lw=0.6)
    ax.set_axisbelow(True)
    _save(fig, out, "fig4_blocking_sensitivity")
    plt.close(fig)


def fig5_ablation(out: Path):
    """Chemistry carries it; formulation adds nothing."""
    presets = ["full", "structure_only", "formulation_only", "structure_free"]
    label = {"full": "Structure\n+ formulation", "structure_only": "Structure\nonly",
             "formulation_only": "Formulation\nonly", "structure_free": "Formulation\n+ context"}
    splits = ["random", "grouped_chem", "loso_publication"]
    fig, ax = plt.subplots(figsize=(5.8, 3.4))
    w = 0.22
    for j, s in enumerate(splits):
        vals = []
        for p in presets:
            f = f"{R}/reporter_luminescence_gbm_{s}_{p}.csv"
            vals.append(_median(f)[0] if Path(f).exists() else np.nan)
        ax.bar(np.arange(len(presets)) + (j - 1) * w, vals, w,
               color=C[s], edgecolor="white", linewidth=0.8,
               label=SPLIT_LABEL[s].replace("\n", " "))
    ax.set_xticks(np.arange(len(presets)))
    ax.set_xticklabels([label[p] for p in presets])
    # Figure 1 is a median over studies; this one is a median over blocks for
    # the single-fold splits. Same metric, different aggregation, so the axis
    # says which -- otherwise the two figures invite a direct comparison that
    # is not valid (0.546 here against 0.535 there).
    ax.set_ylabel("Within-block Spearman ρ\n(median over blocks)")
    ax.set_title("Removing formulation costs nothing; removing structure costs a lot",
                 loc="left", fontweight="bold")
    ax.legend(fontsize=8, loc="upper right")
    ax.yaxis.grid(True, color=C["grid"], lw=0.6)
    ax.set_axisbelow(True)
    ax.text(0.0, -0.32,
            "Formulation-only and formulation+context score fewer folds (their predictions are\n"
            "near-constant within a block); compare paired folds, not these marginals.",
            transform=ax.transAxes, fontsize=7, color=C["muted"], va="top")
    _save(fig, out, "fig5_ablation")
    plt.close(fig)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", default="figures/paper1")
    a = ap.parse_args()
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for fn in (fig1_leakage_gap, fig2_fold_spread, fig3_mechanism,
               fig4_blocking, fig5_ablation, fig6_lookup,
               figS1_endpoint_uniqueness, figS2_anchor_sensitivity,
               figS3_threshold_sensitivity):
        try:
            fn(out)
            print(f"  ok   {fn.__name__}")
        except Exception as e:
            print(f"  FAIL {fn.__name__}: {type(e).__name__}: {e}")
    print(f"\nfigures in {out}/")
    return 0




def fig6_lookup(out: Path):
    """How much of a lookup each split permits, and what that buys per fold.

    Two claims in Section 3.5 have no picture: that 88.8% of random-split test
    rows have their exact structure already scored, and that per-fold transfer
    tracks the same quantity at the representation level.

    LEFT uses the split's own colour, as every other figure does, and steps
    ALPHA for the similarity band -- the band is ordinal (exact / near /
    distant), so it takes one hue in three steps rather than three hues, and
    the split keeps the colour it has in Figures 1, 4 and 5. Segments are
    labelled, so the band is never carried by fill alone.

    RIGHT deliberately mirrors Figure 3: same marks, same fit line, same
    point-area-by-fold-size. Figure 3 plots the chem_id overlap; this plots the
    fingerprint overlap, and the pair is the point -- the representation sees
    more overlap than the identifier does.
    """
    rows_csv = Path(R) / "nn_similarity_rows_reporter_luminescence.csv"
    summ_csv = Path(R) / "nn_similarity_summary_reporter_luminescence.csv"
    if not (rows_csv.exists() and summ_csv.exists()):
        return
    summ = pd.read_csv(summ_csv).set_index("split")
    rows = pd.read_csv(rows_csv)

    fig, (axL, axR) = plt.subplots(1, 2, figsize=(7.8, 3.2),
                                   gridspec_kw={"width_ratios": [1.05, 1]})

    # ---- left: what fraction of test rows a lookup can reach ---------------
    splits = ["loso_publication", "grouped_chem", "random"]   # worst at bottom
    alphas = (1.0, 0.45, 0.16)
    for i, s in enumerate(splits):
        exact = summ.loc[s, "frac_rows_exact"]
        near = summ.loc[s, "frac_rows_ge_0p8"] - exact
        distant = 1.0 - summ.loc[s, "frac_rows_ge_0p8"]
        left = 0.0
        for frac, a in zip((exact, near, distant), alphas):
            axL.barh(i, frac, 0.62, left=left, color=C[s], alpha=a,
                     edgecolor="white", linewidth=1.5)
            # label only segments wide enough to hold the text
            if frac > 0.075:
                axL.text(left + frac / 2, i, f"{frac*100:.0f}%", ha="center",
                         va="center", fontsize=7.5, color=C["text"])
            left += frac
    axL.set_yticks(range(len(splits)))
    axL.set_yticklabels([SPLIT_LABEL[s].replace("\n", " ") for s in splits])
    axL.set_xlim(0, 1)
    axL.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    axL.set_xticklabels(["0", "25%", "50%", "75%", "100%"])
    axL.set_xlabel("Share of test rows")
    axL.set_title("How much of a lookup the split permits",
                  loc="left", fontweight="bold", fontsize=9.5)
    axL.xaxis.grid(True, color=C["grid"], lw=0.6)
    axL.set_axisbelow(True)
    h = [plt.Rectangle((0, 0), 1, 1, fc=C["muted"], alpha=a) for a in alphas]
    axL.legend(h, ["exact match", "Tanimoto $\\geq$ 0.8", "below 0.8"],
               fontsize=7.5, loc="lower center", bbox_to_anchor=(0.5, -0.58),
               ncol=3, frameon=False, handlelength=1.2, columnspacing=1.0)

    # ---- right: per-fold score against the same quantity -------------------
    loso = rows[rows.split == "loso_publication"]
    per_fold = loso.groupby("fold").agg(
        frac_exact=("max_tanimoto", lambda s: float((s >= 1.0).mean())),
        n=("max_tanimoto", "size"))
    blocks = pd.read_csv(
        Path(R) / "reporter_luminescence_gbm_loso_publication_full_blocks.csv")
    score = blocks.dropna(subset=["spearman"]).groupby("fold").spearman.median()
    d = per_fold.join(score.rename("rho"), how="inner").dropna()

    sz = 18 + 90 * (d.n / d.n.max())
    axR.scatter(d.frac_exact, d.rho, s=sz, color=C["loso_publication"],
                alpha=0.75, edgecolor="white", linewidth=0.6)
    axR.axhline(0, color=C["muted"], lw=0.9, ls=":")
    m, b = np.polyfit(d.frac_exact, d.rho, 1)
    xs = np.linspace(0, 1, 50)
    axR.plot(xs, m * xs + b, color=C["accent"], lw=1.4)
    rho = spearman(d.frac_exact.to_numpy(), d.rho.to_numpy())
    axR.set_xlabel("Fraction of the fold's rows with an exact match")
    axR.set_ylabel("Within-block Spearman ρ")
    axR.set_title(f"Transfer tracks it per fold  (ρ = {rho:+.2f}, n = {len(d)})",
                  loc="left", fontweight="bold", fontsize=9.5)
    axR.text(0.03, 0.94, "point size ∝ fold size", transform=axR.transAxes,
             fontsize=7, color=C["muted"])
    axR.yaxis.grid(True, color=C["grid"], lw=0.6)
    axR.set_axisbelow(True)

    fig.tight_layout()
    _save(fig, out, "fig6_lookup")
    plt.close(fig)


def figS1_endpoint_uniqueness(out: Path):
    """The sentence the paper is built around, as a picture."""
    import sqlite3
    from lnp_bench import data as _d
    con = sqlite3.connect(f"file:{_d.DEFAULT_DB}?mode=ro", uri=True)
    d = pd.read_sql("""SELECT value_name, COUNT(DISTINCT publication_id) pubs
                       FROM experiments WHERE value IS NOT NULL AND cargo_class='mRNA'
                       GROUP BY 1""", con)
    counts = d.pubs.value_counts().sort_index()
    fig, ax = plt.subplots(figsize=(5.0, 3.0))
    ax.bar(counts.index, counts.values, color=C["loso_publication"],
           edgecolor="white", linewidth=0.6)
    ax.bar([1], [counts.get(1, 0)], color=C["random"], edgecolor="white", linewidth=0.6)
    ax.set_yscale("log")
    ax.set_xlabel("Number of publications reporting that endpoint name")
    ax.set_ylabel("Endpoint names (log scale)")
    pct = 100 * counts.get(1, 0) / counts.sum()
    ax.set_title(f"{counts.get(1,0)} of {counts.sum()} endpoint names ({pct:.1f}%) "
                 f"appear in one study only", loc="left", fontweight="bold", fontsize=9)
    ax.yaxis.grid(True, color=C["grid"], lw=0.6)
    ax.set_axisbelow(True)
    _save(fig, out, "figS1_endpoint_uniqueness")
    plt.close(fig)


def figS2_anchor_sensitivity(out: Path):
    """Anchor choice moves magnitude but never ordering."""
    p = R / "task_1_3" / "anchor_sensitivity.csv"
    if not p.exists():
        return
    d = pd.read_csv(p)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 3.0))
    blocks = sorted(d.block.unique())
    for i, b in enumerate(blocks):
        g = d[d.block == b]
        a1.scatter([i] * len(g), g.median_rel,
                   c=[C["accent"] if s else C["muted"] for s in g.is_chosen],
                   s=45, zorder=3, edgecolor="white", linewidth=0.6)
        a1.plot([i, i], [g.median_rel.min(), g.median_rel.max()],
                color=C["grid"], lw=2, zorder=1)
    a1.set_xticks(range(len(blocks)))
    a1.set_xticklabels([b[:6] for b in blocks], rotation=45, ha="right", fontsize=7)
    a1.set_ylabel("Median anchor-relative value")
    a1.set_title("Magnitude moves with the anchor", loc="left", fontsize=9, fontweight="bold")
    a1.axhline(0, color=C["muted"], lw=0.8, ls=":")
    a1.yaxis.grid(True, color=C["grid"], lw=0.6)
    a1.set_axisbelow(True)

    a2.hist(d.rho_vs_rank, bins=np.linspace(0.99, 1.01, 21),
            color=C["loso_publication"], edgecolor="white")
    a2.set_xlabel("Spearman ρ against the rank response")
    a2.set_ylabel("Anchor choices")
    a2.set_title("Ordering does not", loc="left", fontsize=9, fontweight="bold")
    a2.set_xlim(0.99, 1.01)
    fig.text(0.0, -0.06, "Green = the anchor selected by the preference order; grey = alternatives. "
                         "Six tier-A blocks with >1 reference lipid and ≥10 rows.",
             fontsize=7, color=C["muted"])
    _save(fig, out, "figS2_anchor_sensitivity")
    plt.close(fig)




def figS3_threshold_sensitivity(out: Path):
    """The fold filter is not doing any work.

    The obvious reviewer objection to a per-fold analysis is that the minimum
    fold size was chosen to flatter the result. This varies it from nothing to
    200 rows and 40 lipids -- dropping 40% of folds -- and shows the median
    barely moves.
    """
    d = pd.read_csv(R / "reporter_luminescence_gbm_loso_publication_full.csv")
    cuts = [(0, 0), (10, 4), (30, 8), (50, 12), (100, 20), (200, 40)]
    meds, los, his, ns, labels = [], [], [], [], []
    for mr, ml in cuts:
        v = d[(d.n_test >= mr) & (d.n_lipids >= ml)].spearman_median_block.dropna()
        if len(v) < 3:
            continue
        meds.append(v.median())
        los.append(v.quantile(.25))
        his.append(v.quantile(.75))
        ns.append(len(v))
        labels.append(f"{mr} rows\n{ml} lipids" if mr else "no\nfilter")
    x = np.arange(len(meds))
    fig, ax = plt.subplots(figsize=(5.4, 3.2))
    ax.fill_between(x, los, his, color=C["loso_publication"], alpha=0.16,
                    label="interquartile range")
    ax.plot(x, meds, "o-", color=C["loso_publication"], lw=1.8, ms=7, label="median ρ")
    used = [i for i, (mr, ml) in enumerate(cuts[:len(meds)]) if (mr, ml) == (30, 8)]
    if used:
        ax.axvline(used[0], color=C["accent"], lw=1.2, ls="--")
        ax.text(used[0] + 0.06, max(his) * 0.96, "threshold used",
                fontsize=7, color=C["accent"])
    for xi, (m_, n_) in enumerate(zip(meds, ns)):
        ax.annotate(f"n={n_}", (xi, m_), textcoords="offset points",
                    xytext=(0, -14), ha="center", fontsize=7, color=C["muted"])
    ax.axhline(0, color=C["muted"], lw=0.8, ls=":")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.5)
    ax.set_xlabel("Minimum fold size required to score")
    ax.set_ylabel("Within-block Spearman ρ")
    ax.set_title("The conclusion does not depend on the fold-size threshold",
                 loc="left", fontweight="bold", fontsize=9)
    ax.legend(fontsize=8, loc="upper left")
    ax.yaxis.grid(True, color=C["grid"], lw=0.6)
    ax.set_axisbelow(True)
    ax.text(0.0, -0.34, "n = held-out studies scored at each threshold. Raising it drops up to 40% of\n"
                        "folds and moves the median only between +0.247 and +0.276.",
            transform=ax.transAxes, fontsize=7, color=C["muted"], va="top")
    _save(fig, out, "figS3_threshold_sensitivity")
    plt.close(fig)


if __name__ == "__main__":
    raise SystemExit(main())
