#!/usr/bin/env python3
"""
task_1_4_arbitration.py -- reconciling the variance decomposition with the ablation.

THE APPARENT CONTRADICTION

  Variance components on anchor_relative:
      log2_ratio                  block 49.5%   chemistry  7.3%
      log_difference_native_base  block 35.7%   chemistry 40.0%
  Feature ablation on rank_pct:
      removing formulation costs +0.001; removing structure costs 0.14-0.16

  Read naively these disagree about whether study or chemistry dominates. They
  do not, because they are not measuring the same thing.

WHY THEY CANNOT DISAGREE

  The rank response is defined WITHIN a block, so the between-block term is
  normalised away before any model sees it. A rank-based ablation is therefore
  BLIND to the study effect by construction -- predicting a block's mean yields a
  constant, and a constant has undefined Spearman. It can only ever speak to
  what varies inside a block, where it says chemistry beats formulation.

  The variance decomposition uses a magnitude response and sees both terms. It
  says the between-block term is large. That is not a contradiction; it is the
  part the rank analysis cannot see.

WHAT THIS SCRIPT DOES

  Puts both on the same footing: magnitude response (anchor_relative), magnitude
  metric (R-squared), block identity available as a feature, random split so
  that test blocks are also in training. Then the incremental R-squared of each
  feature block is directly comparable to the corresponding variance component.

  If the ablation's block term tracks the variance model's block term, the two
  routes agree and the disagreement was an artefact of the metric. Run per basis,
  because a log2 ratio and a difference in an unrecorded log base are different
  units and must not be pooled.

USAGE
  python analysis/task_1_4_arbitration.py --basis log2_ratio
"""
import argparse, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from lnp_bench import data, evaluate, features, models

PRESETS = ["block_only", "structure_only", "formulation_only",
           "block_structure", "block_formulation", "block_full", "full"]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--basis", required=True)
    ap.add_argument("--endpoint-class", default=None)
    ap.add_argument("--model", default="gbm")
    ap.add_argument("--out-dir", default="results/task_1_4_arbitration")
    a = ap.parse_args()

    frozen = data.verify()
    df = data.load(tiers=("A",), response="anchor_relative",
                   endpoint_classes=(a.endpoint_class,) if a.endpoint_class else None)
    df = df[df.anchor_relative_basis == a.basis].copy()
    if a.endpoint_class is None:
        print("(all endpoint classes)")
    print(f"basis {a.basis}: {len(df):,} rows, {df.block_id.nunique()} blocks, "
          f"{df.chem_id.nunique():,} lipids\n")
    if len(df) < 200:
        print("too few rows to arbitrate"); return 0

    splits = data.load_splits(task="grouped_chem")   # proportions only; random ignores grouping
    rows = []
    for preset in PRESETS:
        cfg = features.PRESETS[preset]
        res = []
        for fold, train, test in evaluate.iter_folds(df, splits, "random", seed=frozen.seed):
            fitted = features.fit(train, cfg)
            Xtr, _ = features.build(train, cfg, fitted)
            Xte, _ = features.build(test, cfg, fitted)
            m = models.build(a.model).fit(Xtr, train.y.to_numpy())
            res.append(evaluate.score_fold(test, m.predict(Xte), fold))
        if not res:
            continue
        r = res[0]
        rows.append(dict(preset=preset, features=cfg.label(),
                         r2=round(r.r2_pooled, 4), n_test=r.n_test))
        print(f"  {preset:19s} {cfg.label():22s} R2 = {r.r2_pooled:+.4f}")

    d = pd.DataFrame(rows).set_index("preset")
    print()
    print("incremental R2, the quantity comparable to a variance component:")
    def inc(a_, b_, lbl):
        if a_ in d.index and b_ in d.index:
            print(f"  {lbl:46s} {d.loc[a_,'r2'] - d.loc[b_,'r2']:+.4f}")
    inc("block_only", "full", "block identity over structure+formulation")
    inc("block_structure", "block_only", "structure over block alone")
    inc("block_formulation", "block_only", "formulation over block alone")
    inc("block_full", "block_structure", "formulation over block+structure")

    out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    tag = a.basis + (f"_{a.endpoint_class}" if a.endpoint_class else "")
    d.reset_index().to_csv(out / f"arbitration_{tag}.csv", index=False)
    print(f"\nwrote {out}/arbitration_{tag}.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
