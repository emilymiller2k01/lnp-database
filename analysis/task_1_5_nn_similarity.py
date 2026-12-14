"""How much of a lookup does each split permit?

The 1-NN baseline (models.NN1TanimotoModel) measures what a pure lookup
recovers. This script measures what a lookup has to work with: for every test
row under every split, the Tanimoto similarity between its lipid and the
nearest structure in that fold's training set.

The number that matters is the fraction of test rows at similarity 1.0 --- the
fraction for which the exact structure, folded to the same Morgan bits, was
already scored somewhere in training. Under a random split that fraction is the
size of the lookup table the model is handed. Under leave-one-study-out it is
what remains after a study boundary is respected.

Refits nothing beyond the neighbour search itself: it reuses the frozen splits,
the frozen database and the same feature builder as the benchmark, so the folds
are identical to those scored in Table 4.

    $PY -m analysis.task_1_5_nn_similarity --endpoint reporter_luminescence
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from lnp_bench import data, evaluate, features, models

SPLITS = ("random", "grouped_chem", "loso_publication")


def similarity_rows(endpoint: str, preset: str = "full",
                    db_path: str = data.DEFAULT_DB) -> pd.DataFrame:
    frozen = data.verify(db_path)
    df = data.load(db_path=db_path, tiers=("A", "B"),
                   response="rank_pct_in_block",
                   endpoint_classes=(endpoint,) if endpoint else None)
    cfg = features.PRESETS[preset]
    out = []
    for task in SPLITS:
        splits = data.load_splits(
            db_path, task="grouped_chem" if task == "random" else task)
        for fold, train, test in evaluate.iter_folds(df, splits, task,
                                                     seed=frozen.seed):
            fitted = features.fit(train, cfg)
            Xtr, names = features.build(train, cfg, fitted)
            Xte, _ = features.build(test, cfg, fitted)
            m = models.build("nn1")
            m.set_feature_names(names)
            # fitting is the neighbour table; predict() fills max_sim_
            m.fit(Xtr, train.y.to_numpy()).predict(Xte)
            out.append(pd.DataFrame({
                "split": task, "fold": str(fold),
                "experiment_id": test.experiment_id.to_numpy(),
                "block_id": test.block_id.to_numpy(),
                "chem_id": test.chem_id.to_numpy(),
                "max_tanimoto": m.max_sim_,
            }))
            print(f"  {task:18s} fold {str(fold)[:24]:26s} n={len(test):6d} "
                  f"median={np.median(m.max_sim_):.3f} "
                  f"frac@1.0={np.mean(m.max_sim_ >= 1.0):.3f}", flush=True)
    return pd.concat(out, ignore_index=True)


def summarise(rows: pd.DataFrame) -> pd.DataFrame:
    """One line per split, plus the per-structure view.

    Rows and structures are both reported because a study that screened one
    library many times over contributes thousands of rows and few structures;
    the row figure says what the model saw, the structure figure what the
    chemistry was.
    """
    recs = []
    for split, g in rows.groupby("split", sort=False):
        s = g.drop_duplicates(["split", "fold", "chem_id"])
        recs.append(dict(
            split=split, folds=g.fold.nunique(), rows=len(g),
            structures=len(s),
            median_sim_rows=float(g.max_tanimoto.median()),
            frac_rows_exact=float((g.max_tanimoto >= 1.0).mean()),
            frac_rows_ge_0p8=float((g.max_tanimoto >= 0.8).mean()),
            median_sim_structures=float(s.max_tanimoto.median()),
            frac_structures_exact=float((s.max_tanimoto >= 1.0).mean()),
            frac_structures_zero=float((s.max_tanimoto <= 0.0).mean()),
        ))
    return pd.DataFrame(recs)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--endpoint", default="reporter_luminescence")
    ap.add_argument("--preset", default="full")
    ap.add_argument("--outdir", default="results")
    a = ap.parse_args(argv)

    rows = similarity_rows(a.endpoint, a.preset)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    tag = a.endpoint or "all_endpoints"
    rows.to_csv(out / f"nn_similarity_rows_{tag}.csv", index=False)
    summary = summarise(rows)
    summary.to_csv(out / f"nn_similarity_summary_{tag}.csv", index=False)
    print()
    print(summary.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
