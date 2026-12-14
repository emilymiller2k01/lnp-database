#!/usr/bin/env python3
"""
task_1_2_connectivity.py -- why cross-study prediction fails.

Task 1.1 measured the leakage gap: GBM on luminescence scored 0.693 under a
random split, 0.556 grouped by chemistry, 0.261 under leave-one-publication-out.
This asks WHY, and needs no model fitting -- it is graph analysis over the
frozen database.

FOUR ANALYSES
  1. Block connectivity. How much of the data sits in one connected component
     when blocks are linked by shared lipids, at thresholds of 1, 2 and 3.
  2. The endpoint-name illusion. How many endpoint names appear in exactly one
     publication -- the sentence the paper is built around.
  3. Anchor coverage. Which blocks each reference lipid bridges, and which
     blocks are islands.
  4. Connectivity vs predictability. For each held-out fold in Task 1.1, its
     Spearman against how much chemistry it shares with the training set.
     THIS IS THE ONE THAT MATTERS: it turns a descriptive finding into a
     mechanism. If folds sharing more lipids with training score higher,
     connectivity explains the leakage gap rather than merely accompanying it.

USAGE
  python analysis/task_1_2_connectivity.py                      # all four
  python analysis/task_1_2_connectivity.py --out-dir results/task_1_2
"""

from __future__ import annotations

import argparse
import collections
import sqlite3
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from lnp_bench import data            # noqa: E402
from lnp_bench.evaluate import spearman  # noqa: E402

DB = data.DEFAULT_DB


def _components(members: dict[str, set], sizes: dict[str, int], min_shared: int):
    """Union-find over keys linked by >= min_shared shared members."""
    ids = sorted(members)
    parent = {k: k for k in ids}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i, a in enumerate(ids):
        for b in ids[i + 1:]:
            if len(members[a] & members[b]) >= min_shared:
                ra, rb = find(a), find(b)
                if ra != rb:
                    parent[ra] = rb
    comp = collections.defaultdict(list)
    for k in ids:
        comp[find(k)].append(k)
    total = sum(sizes.values())
    largest = max(comp.values(), key=lambda v: sum(sizes[x] for x in v))
    covered = sum(sizes[x] for x in largest)
    return dict(min_shared=min_shared, n_components=len(comp),
                largest_blocks=len(largest), covered=covered,
                pct=round(100 * covered / total, 1))


def block_connectivity(con) -> pd.DataFrame:
    """1. How much of the data is reachable through shared lipids?"""
    rows = con.execute("""
        SELECT block_id, chem_id, COUNT(*) FROM experiment_standardised
        WHERE comparability_tier IN ('A','B') AND direction_applied IS NOT NULL
        GROUP BY 1,2""").fetchall()
    members, sizes = collections.defaultdict(set), collections.Counter()
    for b, c, n in rows:
        members[b].add(c)
        sizes[b] += n
    out = pd.DataFrame([_components(members, sizes, m) for m in (1, 2, 3)])
    out.insert(0, "n_blocks", len(members))
    return out


def endpoint_uniqueness(con) -> dict:
    """2. A shared endpoint NAME does not imply comparability."""
    q = """SELECT value_name, COUNT(DISTINCT publication_id) pubs, COUNT(*) n
           FROM experiments WHERE value IS NOT NULL AND cargo_class = 'mRNA'
           GROUP BY 1"""
    d = pd.read_sql(q, con)
    harmonised = pd.read_sql("""
        SELECT e.publication_id, l.chem_id, COUNT(*) n
        FROM experiments e
        JOIN formulations f ON f.formulation_id = e.formulation_id
        JOIN lipids l ON l.lipid_id = f.ionizable_lipid_id
        WHERE e.value_name = 'luminescence_normalized' AND e.value IS NOT NULL
        GROUP BY 1,2""", con)
    members = collections.defaultdict(set)
    sizes = collections.Counter()
    for pub, chem, n in harmonised.itertuples(index=False):
        members[pub].add(chem)
        sizes[pub] += n
    return {
        "distinct_endpoint_names": len(d),
        "in_exactly_one_publication": int((d.pubs == 1).sum()),
        "pct_in_one_publication": round(100 * (d.pubs == 1).mean(), 1),
        "harmonised_endpoint_publications": len(members),
        **{f"harmonised_{k}": v for k, v in _components(members, sizes, 1).items()},
        **{f"harmonised_min2_{k}": v for k, v in _components(members, sizes, 2).items()},
    }


def anchor_coverage(con) -> pd.DataFrame:
    """3. Which blocks does each reference lipid bridge?"""
    # Restricted to tier A+B so the denominator matches the 87 blocks used
    # everywhere else. Without the filter this counts tier C and D blocks too
    # and reports a lipid present in more blocks than the analysis contains.
    return pd.read_sql("""
        SELECT r.anchor_name, r.inchi_key,
               COUNT(DISTINCT s.block_id) blocks_present,
               COUNT(DISTINCT CASE WHEN s.anchor_chem_id = r.chem_id
                                   THEN s.block_id END) blocks_anchored,
               COUNT(*) rows_
        FROM reference_lipids r
        JOIN experiment_standardised s ON s.chem_id = r.chem_id
        WHERE s.comparability_tier IN ('A','B') AND s.direction_applied IS NOT NULL
        GROUP BY 1,2 ORDER BY blocks_present DESC, rows_ DESC""", con)


def connectivity_vs_predictability(con, fold_csv: Path) -> pd.DataFrame:
    """4. Does a fold's overlap with training predict how well it scores?

    For each held-out publication: how many of its lipids also occur in the
    training set, and how much of its data those lipids account for. If the
    relationship to Spearman is strong, connectivity is the MECHANISM behind
    the leakage gap, not a correlate of it.
    """
    folds = pd.read_csv(fold_csv)
    df = data.load(endpoint_classes=("reporter_luminescence",))
    splits = data.load_splits(task="loso_publication")
    merged = df.merge(splits[["experiment_id", "split"]], on="experiment_id")

    recs = []
    for fold in folds.fold.dropna().unique():
        test = merged[merged.split == fold]
        train = merged[merged.split != fold]
        if test.empty:
            continue
        test_lipids = set(test.chem_id)
        train_lipids = set(train.chem_id)
        shared = test_lipids & train_lipids
        rows_shared = test[test.chem_id.isin(shared)].shape[0]
        recs.append(dict(
            fold=fold,
            n_test=len(test),
            n_test_lipids=len(test_lipids),
            n_shared_lipids=len(shared),
            frac_lipids_shared=len(shared) / len(test_lipids),
            frac_rows_shared=rows_shared / len(test),
            n_blocks=test.block_id.nunique(),
        ))
    cov = pd.DataFrame(recs)
    out = folds.merge(cov, on="fold", how="inner", suffixes=("", "_cov"))
    return out.dropna(subset=["spearman_median_block"])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", default=DB)
    ap.add_argument("--fold-csv",
                    default="results/reporter_luminescence_gbm_loso_publication_full.csv")
    ap.add_argument("--out-dir", default="results/task_1_2")
    a = ap.parse_args()

    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    data.verify(a.db)
    con = sqlite3.connect(f"file:{a.db}?mode=ro", uri=True)

    print("=" * 70)
    print("1. BLOCK CONNECTIVITY (tier A+B)")
    print("=" * 70)
    bc = block_connectivity(con)
    print(bc.to_string(index=False))
    bc.to_csv(out / "block_connectivity.csv", index=False)

    print()
    print("=" * 70)
    print("2. THE ENDPOINT-NAME ILLUSION")
    print("=" * 70)
    eu = endpoint_uniqueness(con)
    for k, v in eu.items():
        print(f"  {k:42s} {v}")
    pd.DataFrame([eu]).to_csv(out / "endpoint_uniqueness.csv", index=False)

    print()
    print("=" * 70)
    print("3. ANCHOR COVERAGE")
    print("=" * 70)
    ac = anchor_coverage(con)
    print(ac.to_string(index=False))
    ac.to_csv(out / "anchor_coverage.csv", index=False)

    print()
    print("=" * 70)
    print("4. CONNECTIVITY vs PREDICTABILITY  <- the mechanism test")
    print("=" * 70)
    fold_csv = Path(a.fold_csv)
    if not fold_csv.exists():
        print(f"  skipped: {fold_csv} not found (run Task 1.1 first)")
        return 0
    cvp = connectivity_vs_predictability(con, fold_csv)
    cvp.to_csv(out / "connectivity_vs_predictability.csv", index=False)
    print(f"  folds: {len(cvp)}")
    for col in ("frac_lipids_shared", "frac_rows_shared", "n_shared_lipids"):
        rho = spearman(cvp[col].to_numpy(), cvp.spearman_median_block.to_numpy())
        print(f"  Spearman(fold rho, {col:22s}) = {rho:+.3f}")
    print()
    print("  fold detail (sorted by overlap):")
    show = cvp.sort_values("frac_lipids_shared")[
        ["fold", "n_test", "n_test_lipids", "n_shared_lipids",
         "frac_lipids_shared", "spearman_median_block"]]
    print(show.to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    print(f"\nwrote 4 CSVs to {out}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
