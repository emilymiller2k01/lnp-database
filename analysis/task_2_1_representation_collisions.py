"""Does a richer representation stop the chemistry-grouped split leaking?

THE NUMBER THIS REPLACES
    Section 3.5 reports that the chemistry-grouped split partitions chem_id
    cleanly and that 1,262 of its 1,851 held-out structures (68.2%) carry a
    Morgan fingerprint identical to a training structure anyway, because a
    binary radius-2 fingerprint records which environments occur and not how
    many. That is one number for one representation. This script computes it
    for every representation in features.REPRESENTATIONS, so the claim
    "a count-based or longer-radius fingerprint would separate these cases"
    stops being a prediction.

WHAT COUNTS AS A COLLISION
    Two DISTINCT chem_ids whose feature vectors are bit-for-bit identical. The
    formulation block is switched off: collisions are a property of how
    chemistry is encoded, and leaving formulation in would let two lipids look
    distinct because they were dosed differently.

    MEASURED ON EACH BLOCK SEPARATELY, AND THIS CORRECTS THE PAPER.
    Section 3.5's 68.2% is a statement about the FINGERPRINT. The structure
    block is not only the fingerprint: Section 2.2.1 puts eight stored
    descriptors beside it, and molecular weight alone distinguishes a C12 tail
    from a C18 one. So the figure a model actually faces is not 68.2%, and
    reporting only the fingerprint number overstates what the model cannot
    see. Every subset is therefore reported:

        fingerprint   fp_* columns      -- comparable to the paper's 68.2%
        descriptors   desc_* columns    -- the eight stored properties
        physchem      pc_* columns      -- the explicit parameterisation
        full          everything above  -- what the model is actually given

    The honest headline is the `full` row. The `fingerprint` row is kept
    because it is the quantity Section 3.5 reports and the two must be told
    apart rather than quietly swapped.

    Exact identity is the strict reading and the one that matters, because an
    identical vector makes a lookup table sufficient. Near-identity is reported
    beside it as the median cosine similarity to the nearest training
    structure, since a representation that merely moves homologues 0.001 apart
    has not really separated them.

    The cosine diagnostic is computed on the two single-fold splits only. Over
    34 leave-one-study-out folds it is a dense product per fold per
    representation and buys nothing the exact count does not already say.

    $PY -m analysis.task_2_1_representation_collisions
    $PY -m analysis.task_2_1_representation_collisions --representations morgan_r2_bin_2048 physchem
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from lnp_bench import data, evaluate, features

SPLITS = ("random", "grouped_chem", "loso_publication")
COSINE_SPLITS = ("random", "grouped_chem")


def _structure_config(name: str):
    """The representation with the formulation block switched off."""
    cfg = features.representation(name)
    cfg.formulation = False
    cfg.context = False
    return cfg


# Which columns belong to which block, by the prefix features.build() gives
# them. "full" is every structural column the model receives.
BLOCK_PREFIX = {"fingerprint": "fp_", "descriptors": "desc_", "physchem": "pc_"}


def _per_structure(frame: pd.DataFrame, cfg, fitted):
    """One feature row per distinct chem_id, plus that chem_id's row count."""
    first = frame.drop_duplicates("chem_id")
    X, names = features.build(first, cfg, fitted)
    counts = frame.chem_id.value_counts().reindex(first.chem_id).to_numpy()
    return np.ascontiguousarray(X, dtype=np.float32), counts, names


def _column_subsets(names: list[str]) -> dict[str, np.ndarray]:
    """The index arrays for each block present, plus 'full'."""
    subsets = {}
    for label, prefix in BLOCK_PREFIX.items():
        idx = np.array([i for i, n in enumerate(names) if n.startswith(prefix)],
                       dtype=int)
        if idx.size:
            subsets[label] = idx
    subsets["full"] = np.arange(len(names), dtype=int)
    return subsets


def _keys(X: np.ndarray) -> list[bytes]:
    """Exact identity of a feature vector, as a hashable key."""
    return [row.tobytes() for row in X]


def _nearest_cosine(Xte: np.ndarray, Xtr: np.ndarray, chunk: int = 256) -> np.ndarray:
    """Cosine similarity to the nearest training structure, per test structure."""
    def unit(A):
        n = np.linalg.norm(A, axis=1, keepdims=True)
        return A / np.maximum(n, 1e-12)
    U, V = unit(Xte), unit(Xtr)
    out = np.empty(len(U), dtype=np.float32)
    for s in range(0, len(U), chunk):
        e = min(s + chunk, len(U))
        out[s:e] = (U[s:e] @ V.T).max(axis=1)
    return out


def sweep(representations, endpoint: str = "reporter_luminescence",
          db_path: str = data.DEFAULT_DB) -> pd.DataFrame:
    frozen = data.verify(db_path)
    df = data.load(db_path=db_path, tiers=("A", "B"),
                   response="rank_pct_in_block",
                   endpoint_classes=(endpoint,) if endpoint else None)
    recs = []
    for name in representations:
        cfg = _structure_config(name)
        for task in SPLITS:
            splits = data.load_splits(
                db_path, task="grouped_chem" if task == "random" else task)
            per_fold = []
            for fold, train, test in evaluate.iter_folds(df, splits, task,
                                                         seed=frozen.seed):
                fitted = features.fit(train, cfg)
                Xtr, ntr, names = _per_structure(train, cfg, fitted)
                Xte, nte, _ = _per_structure(test, cfg, fitted)
                for block, cols in _column_subsets(names).items():
                    A = np.ascontiguousarray(Xtr[:, cols])
                    B = np.ascontiguousarray(Xte[:, cols])
                    train_keys = set(_keys(A))
                    hit = np.array([k in train_keys for k in _keys(B)])
                    rec = dict(
                        representation=name, block=block, split=task,
                        fold=str(fold), dim=len(cols),
                        test_structures=len(hit),
                        collide_structures=int(hit.sum()),
                        frac_structures=float(hit.mean()) if len(hit) else np.nan,
                        test_rows=int(nte.sum()),
                        collide_rows=int(nte[hit].sum()),
                        frac_rows=(float(nte[hit].sum() / nte.sum())
                                   if nte.sum() else np.nan),
                    )
                    if task in COSINE_SPLITS:
                        cos = _nearest_cosine(B, A)
                        rec.update(median_nn_cosine=float(np.median(cos)),
                                   frac_nn_cosine_ge_0p99=float((cos >= 0.99).mean()))
                    per_fold.append(rec)
                    if block == "full":
                        print(f"  {name:26s} {task:18s} {str(fold)[:18]:20s} "
                              f"structures={rec['test_structures']:5d} "
                              f"collide(full)={rec['frac_structures']:.3f}",
                              flush=True)
            recs += per_fold
    return pd.DataFrame(recs)


def summarise(rows: pd.DataFrame) -> pd.DataFrame:
    """One line per (representation, split), pooled over folds.

    Pooled over STRUCTURES rather than averaged over folds: the question is
    what share of held-out chemistry the representation fails to separate, and
    a study contributing twelve structures should not weigh the same as one
    contributing six hundred.
    """
    g = rows.groupby(["representation", "block", "split"], sort=False)
    out = g.agg(folds=("fold", "nunique"),
                dim=("dim", "max"),
                test_structures=("test_structures", "sum"),
                collide_structures=("collide_structures", "sum"),
                test_rows=("test_rows", "sum"),
                collide_rows=("collide_rows", "sum"),
                median_nn_cosine=("median_nn_cosine", "median")).reset_index()
    out["frac_structures"] = out.collide_structures / out.test_structures
    out["frac_rows"] = out.collide_rows / out.test_rows
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--endpoint", default="reporter_luminescence")
    ap.add_argument("--representations", nargs="*",
                    default=[r for r in features.REPRESENTATIONS if r != "graph"])
    ap.add_argument("--outdir", default="results/representation")
    a = ap.parse_args(argv)

    rows = sweep(a.representations, endpoint=a.endpoint)
    summ = summarise(rows)

    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    rows.to_csv(out / "collisions_per_fold.csv", index=False)
    summ.to_csv(out / "collisions_summary.csv", index=False)

    print("\n=== collisions: distinct chem_ids with identical feature vectors ===")
    print(f"{'representation':28s} {'block':12s} {'split':18s} {'dim':>6s} "
          f"{'structs':>8s} {'collide':>8s} {'%struct':>8s} {'%rows':>7s} {'nn cos':>7s}")
    for _, r in summ.iterrows():
        cos = "" if pd.isna(r.median_nn_cosine) else f"{r.median_nn_cosine:7.3f}"
        print(f"{r.representation:28s} {r.block:12s} {r.split:18s} {int(r.dim):6d} "
              f"{int(r.test_structures):8d} {int(r.collide_structures):8d} "
              f"{r.frac_structures*100:7.1f}% {r.frac_rows*100:6.1f}% {cos}")
    print(f"\nwrote {out/'collisions_summary.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
