"""Re-aggregate existing per-block results at study level.

Table 4, Table 5 and Table 6 originally mixed estimators: single-fold splits
were medians over blocks while leave-one-study-out was a median over per-fold
values. This collapses every split to the same statistic -- Spearman within
block, median over blocks within a study, median over studies -- so that the
split is the only quantity varying between rows.

Reads only the *_blocks.csv outputs already on disk; refits nothing.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

R = Path("results")


def pub_map(loso_blocks: Path) -> pd.Series:
    """block_id -> publication, taken from a leave-one-study-out run whose
    fold labels are the publications themselves."""
    d = pd.read_csv(loso_blocks)
    return d.drop_duplicates("block_id").set_index("block_id").fold


def study_level(blocks_csv: Path, mapping: pd.Series | None) -> dict:
    """Median and size-weighted mean over studies.

    A multi-fold run already has one fold per study. A single-fold run is
    mapped onto studies through `mapping`, which must come from a run using
    the same block definition.
    """
    d = pd.read_csv(blocks_csv).dropna(subset=["spearman"])
    if d.fold.nunique() > 1:
        key = d.fold
    else:
        key = d.block_id.map(mapping)
        d = d[key.notna()]
        key = key[key.notna()]
    g = d.assign(_k=key).groupby("_k").agg(med=("spearman", "median"),
                                           n=("n_rows", "sum"))
    q1, q3 = g.med.quantile([0.25, 0.75])
    return dict(studies=len(g), blocks=d.block_id.nunique(),
                rows=int(d.n_rows.sum()), median=g.med.median(),
                weighted=float(np.average(g.med, weights=g.n)), q1=q1, q3=q3)


def table4() -> pd.DataFrame:
    m = pub_map(R / "reporter_luminescence_gbm_loso_publication_full_blocks.csv")
    rows = []
    # nn1 is the lookup baseline: it is in the same grid because the point of
    # it is the comparison with gbm under the SAME aggregation, not a number
    # of its own. It is skipped silently if its run has not been done yet.
    for model, label in [("gbm", "Gradient boosting"), ("linear", "Ridge"),
                         ("nn1", "1-NN Tanimoto")]:
        for split, slabel in [("random", "Random"),
                              ("grouped_chem", "Grouped by chemistry"),
                              ("loso_publication", "Leave one study out")]:
            p = R / f"reporter_luminescence_{model}_{split}_full_blocks.csv"
            if not p.exists():
                continue
            rows.append(dict(model=label, split=slabel, **study_level(p, m)))
    return pd.DataFrame(rows)


def table5() -> pd.DataFrame:
    defs = [("coarsest", "Publication only"), ("coarser", "+ endpoint"),
            ("current", "+ model + cargo (used)"), ("finer", "+ delivery target"),
            ("finest", "+ dose")]
    rows = []
    for key, label in defs:
        loso = R / f"blocking_{key}_loso_publication_blocks.csv"
        grouped = R / f"blocking_{key}_grouped_chem_blocks.csv"
        if not (loso.exists() and grouped.exists()):
            continue
        m = pub_map(loso)
        g = study_level(grouped, m)
        l = study_level(loso, m)
        rows.append(dict(definition=label, blocks_grouped=g["blocks"],
                         blocks_loso=l["blocks"], grouped=g["median"],
                         loso=l["median"], gap=g["median"] - l["median"]))
    return pd.DataFrame(rows)


def table6() -> pd.DataFrame:
    m = pub_map(R / "reporter_luminescence_gbm_loso_publication_full_blocks.csv")
    configs = [("full", "Structure + formulation"),
               ("structure_only", "Structure only"),
               ("formulation_only", "Formulation only"),
               ("structure_free", "Formulation + context")]
    rows = []
    for key, label in configs:
        row = dict(features=label)
        for split, slabel in [("random", "Random"),
                              ("grouped_chem", "Grouped by chemistry"),
                              ("loso_publication", "Leave one study out")]:
            p = R / f"reporter_luminescence_gbm_{split}_{key}_blocks.csv"
            if not p.exists():
                row[slabel] = None
                continue
            s = study_level(p, m)
            row[slabel] = f"{s['median']:+.3f} ({s['studies']})"
        rows.append(row)
    return pd.DataFrame(rows)


def main() -> int:
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else R / "study_level"
    out.mkdir(parents=True, exist_ok=True)
    for name, df in [("table4_grid", table4()), ("table5_blocking", table5()),
                     ("table6_ablation_marginal", table6())]:
        df.to_csv(out / f"{name}.csv", index=False)
        print(f"\n=== {name} ===")
        print(df.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
