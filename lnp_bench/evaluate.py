"""
evaluate.py -- the split protocol and metrics.

THE PRIMARY METRIC IS WITHIN-BLOCK SPEARMAN, AND THIS IS NOT A DETAIL.

    The response is a rank *within a block*. Pooling predictions across blocks
    and computing one correlation asks whether the model can order lipids that
    were never measured against each other, which is the question the whole
    paper says is unanswerable. So: correlate within each block, then aggregate
    across blocks.

    Two aggregates are reported, always both:
        median across blocks   -- every block counts once
        size-weighted mean     -- large blocks count more

    If they disagree, one large block is carrying the result, and that is worth
    knowing rather than averaging away. With `loso_publication` folds running
    from 2 to 12,901 rows, they will sometimes disagree.

THREE SPLITS, DIFFERING IN EXACTLY ONE RESPECT EACH
    random              rows shuffled, no grouping. The inflated baseline.
    grouped_chem        no chem_id on both sides. Tests NEW MOLECULE.
    loso_publication    one whole study held out. Tests NEW STUDY.

    The random split is generated here rather than stored, so it matches
    grouped_chem's proportions exactly and differs only by ignoring the
    grouping -- otherwise the comparison confounds split type with split size.

SCRAMBLED-LABEL CONTROL
    `scramble_within_block` shuffles y inside each block. Any apparent skill
    afterwards means the features encode block identity and the real numbers
    cannot be trusted. Run it before believing anything.
"""

from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np
import pandas as pd

MIN_FOLD_ROWS = 30      # a fold smaller than this cannot give a stable correlation
MIN_FOLD_LIPIDS = 8     # nor can one with too few distinct structures
MIN_BLOCK_ROWS = 5      # nor can a block, for within-block correlation


def _rank(a: np.ndarray) -> np.ndarray:
    """Average ranks, ties shared. Avoids a scipy dependency."""
    order = np.argsort(a, kind="mergesort")
    ranks = np.empty(len(a), dtype=float)
    ranks[order] = np.arange(len(a), dtype=float)
    # average tied positions
    sorted_a = a[order]
    i = 0
    while i < len(a):
        j = i
        while j + 1 < len(a) and sorted_a[j + 1] == sorted_a[i]:
            j += 1
        if j > i:
            ranks[order[i:j + 1]] = (i + j) / 2.0
        i = j + 1
    return ranks


def spearman(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) < 3:
        return np.nan
    rx, ry = _rank(np.asarray(x, float)), _rank(np.asarray(y, float))
    sx, sy = rx.std(), ry.std()
    if sx == 0 or sy == 0:
        return np.nan
    return float(((rx - rx.mean()) * (ry - ry.mean())).mean() / (sx * sy))


def top_k_retrieval(y_true: np.ndarray, y_pred: np.ndarray, k: int) -> float:
    """Fraction of the true top-k recovered in the predicted top-k."""
    n = len(y_true)
    if n < k + 1:
        return np.nan
    true_top = set(np.argsort(-np.asarray(y_true, float))[:k])
    pred_top = set(np.argsort(-np.asarray(y_pred, float))[:k])
    return len(true_top & pred_top) / k


@dataclass
class FoldResult:
    fold: str
    n_test: int
    n_lipids: int
    n_blocks: int
    spearman_median_block: float
    spearman_weighted_block: float
    spearman_pooled: float
    r2_pooled: float
    top5: float
    top10: float
    top20: float


def score_fold(test: pd.DataFrame, y_pred: np.ndarray, fold: str,
               block_sink: list | None = None) -> FoldResult:
    """Within-block first, then aggregate. Pooled numbers kept for contrast only.

    `block_sink`, if given, collects one record per scorable block. This matters
    for the single-fold splits: `random` and `grouped_chem` produce ONE fold, so
    a fold-level distribution is a single point and conveys no spread -- but each
    contains dozens of blocks, and the block is the unit of replication there.
    Without this, those splits can only be reported as bare point estimates while
    leave-one-publication-out gets an interval, which is not a fair comparison.
    """
    test = test.copy()
    test["_pred"] = y_pred

    per_block, weights = [], []
    for block, g in test.groupby("block_id"):
        if len(g) < MIN_BLOCK_ROWS:
            continue
        rho = spearman(g.y.to_numpy(), g._pred.to_numpy())
        if not np.isnan(rho):
            per_block.append(rho)
            weights.append(len(g))
            if block_sink is not None:
                block_sink.append({"fold": fold, "block_id": block,
                                   "n_rows": len(g), "n_lipids": g.chem_id.nunique(),
                                   "spearman": rho})

    med = float(np.median(per_block)) if per_block else np.nan
    wmean = (float(np.average(per_block, weights=weights))
             if per_block else np.nan)

    y, p = test.y.to_numpy(), test._pred.to_numpy()
    ss_res = float(((y - p) ** 2).sum())
    ss_tot = float(((y - y.mean()) ** 2).sum())
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else np.nan

    return FoldResult(
        fold=fold, n_test=len(test), n_lipids=test.chem_id.nunique(),
        n_blocks=len(per_block),
        spearman_median_block=med, spearman_weighted_block=wmean,
        spearman_pooled=spearman(y, p), r2_pooled=r2,
        top5=top_k_retrieval(y, p, 5), top10=top_k_retrieval(y, p, 10),
        top20=top_k_retrieval(y, p, 20),
    )


def iter_folds(df: pd.DataFrame, splits: pd.DataFrame, task: str,
               seed: int = 20260928,
               min_rows: int = MIN_FOLD_ROWS, min_lipids: int = MIN_FOLD_LIPIDS):
    """Yield (fold_name, train_df, test_df), skipping folds too small to score."""
    merged = df.merge(splits[["experiment_id", "split"]], on="experiment_id", how="inner")

    if task == "random":
        # match grouped_chem's proportions but ignore grouping -- the ONLY
        # difference from grouped_chem, so the comparison is clean
        rng = np.random.default_rng(seed)
        idx = rng.permutation(len(merged))
        n_test = int(round(0.15 * len(merged)))
        test_idx = set(idx[:n_test].tolist())
        mask = merged.index.isin(test_idx)
        yield "random", merged[~mask], merged[mask]
        return

    if task == "grouped_chem":
        train = merged[merged.split == "train"]
        test = merged[merged.split == "test"]
        yield "grouped_chem", train, test
        return

    # leave-one-publication-out: each split value names the held-out fold
    for fold in sorted(merged.split.unique()):
        test = merged[merged.split == fold]
        train = merged[merged.split != fold]
        if len(test) < min_rows or test.chem_id.nunique() < min_lipids:
            continue
        if len(train) < min_rows:
            continue
        yield fold, train, test


def scramble_within_block(df: pd.DataFrame, seed: int = 20260928) -> pd.DataFrame:
    """Shuffle y inside each block. Any skill after this is leakage."""
    rng = np.random.default_rng(seed)
    out = df.copy()
    for block, g in out.groupby("block_id"):
        vals = g.y.to_numpy().copy()
        rng.shuffle(vals)
        out.loc[g.index, "y"] = vals
    return out


def summarise(results: list[FoldResult], n_boot: int = 2000,
              seed: int = 20260928) -> dict:
    """Aggregate across folds, bootstrapping over FOLDS not rows.

    Rows inside a fold are not independent -- they share a study, often a block.
    The fold is the unit of replication, so that is what gets resampled.
    """
    rows = [r for r in results if not np.isnan(r.spearman_median_block)]
    if not rows:
        return {"n_folds": 0}
    vals = np.array([r.spearman_median_block for r in rows])
    rng = np.random.default_rng(seed)
    boot = np.array([rng.choice(vals, len(vals), replace=True).mean()
                     for _ in range(n_boot)])
    return {
        "n_folds": len(rows),
        "spearman_median_of_folds": float(np.median(vals)),
        "spearman_mean_of_folds": float(vals.mean()),
        "ci95_low": float(np.percentile(boot, 2.5)),
        "ci95_high": float(np.percentile(boot, 97.5)),
        "iqr_low": float(np.percentile(vals, 25)),
        "iqr_high": float(np.percentile(vals, 75)),
        "total_test_rows": int(sum(r.n_test for r in rows)),
    }


def results_frame(results: list[FoldResult]) -> pd.DataFrame:
    return pd.DataFrame([asdict(r) for r in results])
