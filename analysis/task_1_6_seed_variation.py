"""How much does the random-split headline move with the partition seed?

The headline contrast is 0.677 against 0.261. The study-level figure for
leave-one-study-out is a median over 34 folds and carries an interquartile
range, but 0.677 is one draw of a random partition, so a referee can ask how
much of it is the seed. This refits the random split under many seeds and
reports the spread.

Everything except the partition is held fixed -- same frozen database, same
features, same hyperparameters, same aggregation as Table 4 (Spearman within
block, median over blocks within a study, median over studies).

    $PY -m analysis.task_1_6_seed_variation --n-seeds 50
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd

from lnp_bench import data, evaluate, features, models


def study_median(blocks: pd.DataFrame, pub_of_block: pd.Series) -> float:
    """Table 4's aggregation: block -> study median -> median over studies."""
    d = blocks.dropna(subset=["spearman"]).copy()
    d["study"] = d.block_id.map(pub_of_block)
    d = d[d.study.notna()]
    return float(d.groupby("study").spearman.median().median())


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n-seeds", type=int, default=50)
    ap.add_argument("--model", default="gbm")
    ap.add_argument("--out", default="results/seed_variation_random_split.csv")
    a = ap.parse_args(argv)

    frozen = data.verify()
    df = data.load(tiers=("A", "B"), response="rank_pct_in_block",
                   endpoint_classes=("reporter_luminescence",))
    splits = data.load_splits(data.DEFAULT_DB, task="grouped_chem")
    cfg = features.PRESETS["full"]

    # block -> publication, taken from the leave-one-study-out run whose fold
    # labels are the publications themselves
    pub_of_block = (pd.read_csv(
        "results/reporter_luminescence_gbm_loso_publication_full_blocks.csv")
        .drop_duplicates("block_id").set_index("block_id").fold)

    rows, t0 = [], time.time()
    for i in range(a.n_seeds):
        seed = frozen.seed + i
        blocks = []
        for fold, train, test in evaluate.iter_folds(df, splits, "random",
                                                     seed=seed):
            fitted = features.fit(train, cfg)
            Xtr, names = features.build(train, cfg, fitted)
            Xte, _ = features.build(test, cfg, fitted)
            m = models.build(a.model)
            if hasattr(m, "set_feature_names"):
                m.set_feature_names(names)
            m.fit(Xtr, train.y.to_numpy())
            evaluate.score_fold(test, m.predict(Xte), fold, block_sink=blocks)
        med = study_median(pd.DataFrame(blocks), pub_of_block)
        rows.append({"seed": seed, "study_median": med,
                     "n_blocks": len(blocks)})
        print(f"  seed {seed}  rho = {med:+.4f}  "
              f"({time.time() - t0:.0f}s elapsed)", flush=True)

    out = pd.DataFrame(rows)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(a.out, index=False)
    v = out.study_median.to_numpy()
    print(f"\n{a.n_seeds} seeds, random split, {a.model}")
    print(f"  median   {np.median(v):+.4f}")
    print(f"  mean     {v.mean():+.4f}   sd {v.std(ddof=1):.4f}")
    print(f"  range    {v.min():+.4f} to {v.max():+.4f}")
    print(f"  2.5-97.5 {np.percentile(v, 2.5):+.4f} to {np.percentile(v, 97.5):+.4f}")
    print(f"  min seed value vs the study-level LOSO median of +0.261: "
          f"gap = {v.min() - 0.2613:+.4f}")
    print(f"\nwrote {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
