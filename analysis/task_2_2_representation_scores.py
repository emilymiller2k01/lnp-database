"""What each representation scores, under the same splits and aggregation.

Reads the per-block outputs the sweep wrote and collapses every one of them to
the statistic Table 4 uses -- Spearman within block, median over blocks within
a study, median over studies -- so that the representation is the only thing
varying between rows. Refits nothing.

THREE COLUMNS, THREE DIFFERENT QUESTIONS

    grouped by chemistry  what a new molecule scores. Section 3.5 argues the
                          0.535 here is an upper bound rather than an estimate,
                          because 68.2% of held-out structures collide with a
                          training structure under the binary fingerprint. A
                          representation that removes the collisions should
                          therefore LOWER this number, and a lower number is
                          the honest one.

    leave one study out   what a new study scores.

    zero-overlap folds    the thirteen studies sharing no chemistry with
                          training: the only folds that test transfer across a
                          library boundary at all. Section 3.9 puts the
                          detectable shift in their mean at 0.152, so this
                          column is powered to answer the Section 5 question
                          even though the benchmark cannot rank architectures.

The zero-overlap column is the one to read first. The other two can move for
reasons that have nothing to do with generalisation.

    $PY -m analysis.task_2_2_representation_scores
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

R = Path("results")
REP_DIR = R / "representation"
SPLITS = ("random", "grouped_chem", "loso_publication")
SPLIT_LABEL = {"random": "Random", "grouped_chem": "Grouped by chemistry",
               "loso_publication": "Leave one study out"}


def zero_overlap_folds() -> set[str]:
    conn = pd.read_csv(R / "task_1_2" / "connectivity_vs_predictability.csv")
    return set(conn.loc[conn.frac_lipids_shared == 0, "fold"])


def pub_map() -> pd.Series:
    """block_id -> publication, from the frozen leave-one-study-out run.

    The single-fold splits produce one fold covering every study, so their
    blocks have to be mapped back onto studies before a median over studies
    means anything. The mapping is a property of the block definition, which
    the sweep does not vary, so the baseline run supplies it.
    """
    d = pd.read_csv(R / "reporter_luminescence_gbm_loso_publication_full_blocks.csv")
    return d.drop_duplicates("block_id").set_index("block_id").fold


def per_study(blocks_csv: Path, mapping: pd.Series) -> pd.Series:
    """One value per study: the median within-block Spearman in that study."""
    d = pd.read_csv(blocks_csv).dropna(subset=["spearman"])
    if d.fold.nunique() > 1:
        key = d.fold
    else:
        key = d.block_id.map(mapping)
        d, key = d[key.notna()], key[key.notna()]
    return d.assign(_k=key).groupby("_k").spearman.median()


def boot_ci(v: np.ndarray, n: int = 5000, seed: int = 20260928) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    b = np.array([rng.choice(v, len(v), replace=True).mean() for _ in range(n)])
    return float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))


def collect(endpoint: str = "reporter_luminescence") -> pd.DataFrame:
    mapping = pub_map()
    zero = zero_overlap_folds()
    pattern = re.compile(
        rf"{endpoint}_(?P<model>\w+?)_(?P<split>random|grouped_chem|loso_publication)"
        rf"_rep-(?P<rep>[\w\d]+)_blocks\.csv$")

    recs = []
    for path in sorted(REP_DIR.glob(f"{endpoint}_*_blocks.csv")):
        m = pattern.search(path.name)
        if not m:
            continue
        s = per_study(path, mapping)
        rec = dict(representation=m["rep"], model=m["model"],
                   split=m["split"], studies=len(s),
                   median=float(s.median()),
                   q1=float(s.quantile(0.25)), q3=float(s.quantile(0.75)),
                   mean=float(s.mean()))
        if m["split"] == "loso_publication":
            z = s[s.index.isin(zero)]
            if len(z):
                lo, hi = boot_ci(z.to_numpy())
                rec.update(zero_overlap_folds=len(z),
                           zero_overlap_median=float(z.median()),
                           zero_overlap_mean=float(z.mean()),
                           zero_ci_low=lo, zero_ci_high=hi)
        recs.append(rec)
    return pd.DataFrame(recs)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--endpoint", default="reporter_luminescence")
    ap.add_argument("--outdir", default="results/representation")
    a = ap.parse_args(argv)

    df = collect(a.endpoint)
    if df.empty:
        print(f"no sweep results in {REP_DIR}/ -- run submit_representation_sweep.sh first")
        return 1
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    df.to_csv(out / "representation_scores.csv", index=False)

    print("=== within-block Spearman, median over studies ===")
    print(f"{'representation':28s} {'model':7s} {'split':20s} {'n':>3s} "
          f"{'rho':>7s} {'IQR':>18s}")
    for _, r in df.sort_values(["representation", "split"]).iterrows():
        print(f"{r.representation:28s} {r.model:7s} {SPLIT_LABEL[r.split]:20s} "
              f"{int(r.studies):3d} {r['median']:+7.3f} "
              f"  {r.q1:+.3f} to {r.q3:+.3f}")

    z = df[df.get("zero_overlap_folds").notna()] if "zero_overlap_folds" in df else df.iloc[:0]
    if len(z):
        print("\n=== zero-overlap studies only (the library-boundary test) ===")
        print(f"{'representation':28s} {'model':7s} {'n':>3s} {'mean':>7s} "
              f"{'median':>7s} {'95% CI':>20s}")
        for _, r in z.sort_values("zero_overlap_mean", ascending=False).iterrows():
            print(f"{r.representation:28s} {r.model:7s} "
                  f"{int(r.zero_overlap_folds):3d} {r.zero_overlap_mean:+7.3f} "
                  f"{r.zero_overlap_median:+7.3f} "
                  f"  [{r.zero_ci_low:+.3f}, {r.zero_ci_high:+.3f}]")
    print(f"\nwrote {out/'representation_scores.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
