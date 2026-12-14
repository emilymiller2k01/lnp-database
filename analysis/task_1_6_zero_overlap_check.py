"""Does any configuration beat chance on the zero-overlap folds?

Section 4.1 asserts that "no configuration we tried performs better than
chance" on the thirteen studies sharing no chemistry with training. That
sentence was written before the 1-NN baseline existed, so it needs rechecking
against every per-fold result on disk rather than being assumed to still hold.

Reports, for each configuration, the median per-fold Spearman over the
zero-overlap folds and a bootstrap interval over those folds.

    $PY -m analysis.task_1_6_zero_overlap_check
"""

from pathlib import Path

import numpy as np
import pandas as pd

R = Path("results")
CONFIGS = {
    "gbm, structure + formulation": "reporter_luminescence_gbm_loso_publication_full_blocks.csv",
    "gbm, structure only":          "reporter_luminescence_gbm_loso_publication_structure_only_blocks.csv",
    "gbm, formulation only":        "reporter_luminescence_gbm_loso_publication_formulation_only_blocks.csv",
    "gbm, formulation + context":   "reporter_luminescence_gbm_loso_publication_structure_free_blocks.csv",
    "gbm, scrambled control":       "reporter_luminescence_gbm_loso_publication_full_SCRAMBLED_blocks.csv",
    "ridge, structure + formulation": "reporter_luminescence_linear_loso_publication_full_blocks.csv",
    "1-NN Tanimoto":                "reporter_luminescence_nn1_loso_publication_full_blocks.csv",
    # added in revision: the representations and the graph model are asked the
    # same question as everything above, since the claim in Section 4.1 is
    # about every configuration tried and not only the original three
    "gbm, Morgan counts":           "representation/reporter_luminescence_gbm_loso_publication_rep-morgan_r2_count_2048_blocks.csv",
    "gbm, Morgan counts r=3":       "representation/reporter_luminescence_gbm_loso_publication_rep-morgan_r3_count_2048_blocks.csv",
    "gbm, Morgan counts r=4":       "representation/reporter_luminescence_gbm_loso_publication_rep-morgan_r4_count_4096_blocks.csv",
    "gbm, physicochemical":         "representation/reporter_luminescence_gbm_loso_publication_rep-physchem_blocks.csv",
    "gbm, counts + physchem":       "representation/reporter_luminescence_gbm_loso_publication_rep-morgan_r2_count_physchem_blocks.csv",
    "D-MPNN, graph":                "representation/reporter_luminescence_dmpnn_loso_publication_rep-graph_blocks.csv",
    "D-MPNN, scrambled control":    "representation/reporter_luminescence_dmpnn_loso_publication_rep-SCRAMBLED_blocks.csv",
}


def main() -> int:
    conn = pd.read_csv(R / "task_1_2" / "connectivity_vs_predictability.csv")
    zero = set(conn.loc[conn.frac_lipids_shared == 0, "fold"])
    print(f"zero-overlap folds: {len(zero)}\n")
    print(f"{'configuration':32s} {'n':>3s} {'median':>8s} {'mean':>8s} "
          f"{'95% CI':>18s} {'>0':>5s}")
    rng = np.random.default_rng(20260928)
    for label, fname in CONFIGS.items():
        p = R / fname
        if not p.exists():
            print(f"{label:32s}  [missing]")
            continue
        d = pd.read_csv(p).dropna(subset=["spearman"])
        per_fold = d[d.fold.isin(zero)].groupby("fold").spearman.median()
        if per_fold.empty:
            print(f"{label:32s}  [no zero-overlap folds scored]")
            continue
        v = per_fold.to_numpy()
        boot = np.array([rng.choice(v, len(v), replace=True).mean()
                         for _ in range(5000)])
        lo, hi = np.percentile(boot, [2.5, 97.5])
        print(f"{label:32s} {len(v):3d} {np.median(v):+8.3f} {v.mean():+8.3f} "
              f"  [{lo:+.3f}, {hi:+.3f}] {int((v > 0).sum()):3d}/{len(v)}")
    return 0


def paired_on_formulation_folds() -> None:
    """Formulation-only scores above zero on the zero-overlap folds it can
    score. Is that structure-free skill, or the same selection effect as
    Section 3.7? Compare the full model on exactly those folds."""
    conn = pd.read_csv(R / "task_1_2" / "connectivity_vs_predictability.csv")
    zero = set(conn.loc[conn.frac_lipids_shared == 0, "fold"])

    def per_fold(fname):
        d = pd.read_csv(R / fname).dropna(subset=["spearman"])
        return d[d.fold.isin(zero)].groupby("fold").spearman.median()

    full = per_fold("reporter_luminescence_gbm_loso_publication_full_blocks.csv")
    for label, fname in [
        ("formulation only",
         "reporter_luminescence_gbm_loso_publication_formulation_only_blocks.csv"),
        ("formulation + context",
         "reporter_luminescence_gbm_loso_publication_structure_free_blocks.csv")]:
        abl = per_fold(fname)
        j = pd.concat({"full": full, "abl": abl}, axis=1).dropna()
        print(f"\npaired on the zero-overlap folds {label} can score (n = {len(j)})")
        print(f"  full model median on those folds   {j.full.median():+.3f}")
        print(f"  {label:24s} median  {j.abl.median():+.3f}")
        print(f"  full model median on all 13        {full.median():+.3f}")
        print(f"  folds where the full model is higher: "
              f"{int((j.full > j.abl).sum())}/{len(j)}")


if __name__ == "__main__":
    main()
    paired_on_formulation_folds()
