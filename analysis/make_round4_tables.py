#!/usr/bin/env python3
"""
make_round4_tables.py -- the revision's tables, as CSV and LaTeX.

Reads the sweep and subgroup outputs only; recomputes nothing, so a table
cannot drift from the figure beside it. The LaTeX emitter is borrowed from
make_paper1_tables so the new tables set identically to the existing ones.

TABLES
  R1  representations: collisions, grouped-split score, study-level score,
      and the zero-overlap folds
  R2  variance decomposition by subgroup: what each basis contains, and the
      partition refitted within and across those subgroups

USAGE
  python analysis/make_round4_tables.py [--out-dir results/paper1_tables]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from analysis.make_paper1_tables import to_latex  # noqa: E402

REP = Path("results/representation")
VAR = Path("results/task_2_3_variance_subgroups")
VARREC = Path("results/task_2_3_variance_subgroups_recurrence")

LABEL = {
    "morgan_r2_bin_2048": "Morgan r=2, binary (used throughout)",
    "morgan_r2_count_2048": "Morgan r=2, counts",
    "morgan_r3_count_2048": "Morgan r=3, counts",
    "morgan_r4_count_4096": "Morgan r=4, counts, 4096 bits",
    "physchem": "Physicochemical (38 descriptors)",
    "morgan_r2_count_physchem": "Morgan r=2 counts + physicochemical",
    "graph": "D-MPNN over the molecular graph",
}
ORDER = list(LABEL)


def _fmt(v, nd=3, signed=True) -> str:
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "---"
    return f"{v:+.{nd}f}" if signed else f"{v:.{nd}f}"


def table_r1() -> pd.DataFrame:
    coll = pd.read_csv(REP / "collisions_summary.csv")
    scores = pd.read_csv(REP / "representation_scores.csv")
    g = coll[coll.split == "grouped_chem"]
    full = g[g.block == "full"].set_index("representation")
    fp = g[g.block == "fingerprint"].set_index("representation")

    rows = []
    for key in ORDER:
        s = scores[scores.representation == key]
        if s.empty:
            continue
        by_split = s.set_index("split")
        def val(split, col="median"):
            return (float(by_split.loc[split, col])
                    if split in by_split.index else None)
        zrow = by_split.loc["loso_publication"] if "loso_publication" in by_split.index else None
        zmean = (float(zrow.zero_overlap_mean)
                 if zrow is not None and "zero_overlap_mean" in zrow
                 and pd.notna(zrow.zero_overlap_mean) else None)
        ci = ("---" if zrow is None or pd.isna(zrow.get("zero_ci_low", np.nan))
              else f"[{zrow.zero_ci_low:+.3f}, {zrow.zero_ci_high:+.3f}]")
        rows.append({
            "Representation": LABEL[key],
            "Collide (fp)": ("---" if key not in fp.index
                             else f"{fp.loc[key, 'frac_structures']*100:.1f}\\%"),
            "Collide (all)": ("---" if key not in full.index
                              else f"{full.loc[key, 'frac_structures']*100:.1f}\\%"),
            "Grouped rho": _fmt(val("grouped_chem")),
            "LOSO rho": _fmt(val("loso_publication")),
            "Zero-overlap mean": _fmt(zmean),
            "95\\% CI": ci,
        })
    df = pd.DataFrame(rows)
    df.attrs["note"] = (
        "Collide (fp) is the share of chemistry-grouped held-out structures "
        "whose fingerprint block is identical to a training structure's, which "
        "is the quantity Section 3.5 reports; Collide (all) is the same over "
        "the whole structure block, which is what the model is given. Within-"
        "block Spearman, median over blocks within a study, then median over "
        "studies. The zero-overlap columns cover the thirteen studies sharing "
        "no chemistry with training, bootstrapped over folds.")
    return df


def table_r2() -> pd.DataFrame:
    prof = pd.read_csv(VARREC / "basis_profile.csv")
    rec = pd.read_csv(VARREC / "recurrence_profile.csv")
    rows = []
    for _, p in prof.iterrows():
        r = rec[rec.basis == p.basis].iloc[0]
        rows.append({
            "Basis": p.basis.replace("_", " "),
            "Rows": f"{int(p.rows):,}",
            "Blocks": int(p.blocks),
            "Lipids/block (median)": f"{p.lipids_per_block_median:.0f}",
            "Within-block SD": f"{p.median_within_block_sd:.3f}",
            "Between-block SD": f"{p.between_block_sd:.3f}",
            "Lipids recurring": f"{r.frac_lipids_recurring*100:.0f}\\%",
        })
    df = pd.DataFrame(rows)
    df.attrs["note"] = (
        "What each scale basis contains, before any model is fitted. The two "
        "differ by a factor of twenty in lipids per block and by a factor of "
        "three in the ratio of within-block to between-block spread, which is "
        "the quantity a variance decomposition partitions.")
    return df


def table_r3() -> pd.DataFrame | None:
    """The refits, if the long job has landed."""
    frames = []
    for path, col, lbl in [
            (VARREC / "variance_recurrent_lipids.csv", "subset",
             "Lipids in two or more blocks"),
            (VAR / "variance_by_block_size.csv", "stratum", None),
            (VAR / "variance_matched_block_size.csv", "window", None)]:
        if path.exists():
            d = pd.read_csv(path)
            d["subset_label"] = d[col] if col in d else lbl
            frames.append(d)
    if not frames:
        return None
    d = pd.concat(frames, ignore_index=True)
    # _append() is append-only so that a job dying late still leaves its
    # earlier fits on disk; the cost is that a rerun duplicates rows
    d = d.drop_duplicates(subset=["basis", "subset_label", "n"])
    rows = [{
        "Basis": r.basis.replace("_", " "),
        "Subset": str(r.subset_label),
        "n": f"{int(r.n):,}" if pd.notna(r.get("n")) else "---",
        "Lipid \\%": _fmt(r.get("pct_chem"), 1, signed=False),
        "Study \\%": _fmt(r.get("pct_block"), 1, signed=False),
        "Residual \\%": _fmt(r.get("pct_residual"), 1, signed=False),
    } for _, r in d.iterrows()]
    df = pd.DataFrame(rows)
    df.attrs["note"] = (
        "Variance components refitted within each basis on subsets chosen to "
        "vary library design while holding the basis fixed. A proportion is "
        "invariant to multiplying the response by a constant, and the two "
        "bases differ from one another by exactly such a constant, so any "
        "movement here is population and not scale.")
    return df


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", default="results/paper1_tables")
    a = ap.parse_args(argv)
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    specs = [
        ("tableR1_representations", table_r1(),
         "Representation sweep: what each encoding collides, and what it "
         "scores. Luminescence endpoints, gradient boosting except the final "
         "row.", "tab:repsweep"),
        ("tableR2_basis_composition", table_r2(),
         "What each scale basis contains.", "tab:basiscomp"),
    ]
    r3 = table_r3()
    if r3 is not None:
        specs.append(("tableR3_variance_subgroups", r3,
                      "Variance components by subgroup.", "tab:varsub"))

    tex = []
    for name, df, caption, label in specs:
        if df is None or df.empty:
            print(f"[skip] {name}: inputs not present yet")
            continue
        df.to_csv(out / f"{name}.csv", index=False)
        tex.append(to_latex(df, caption, label))
        print(f"\n=== {name} ===")
        print(df.to_string(index=False))
    (out / "round4_tables.tex").write_text("\n".join(tex))
    print(f"\nwrote {out/'round4_tables.tex'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
