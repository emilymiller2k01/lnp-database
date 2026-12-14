#!/bin/bash
# submit_round4_outputs.sh -- figures, tables and the zero-overlap recheck.
#
# Light work, but it reads the frozen database through the loader and draws
# from every results CSV, so it runs under the scheduler like everything else.
# Re-runnable: it recomputes nothing, it only re-reads and re-renders.

#SBATCH --job-name=lnp_r4out
#SBATCH --output=logs/lnp_r4out_%j.out
#SBATCH --error=logs/lnp_r4out_%j.err
#SBATCH --partition=amd_serial,amd
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00

set -euo pipefail
mkdir -p logs figures/paper1 results/paper1_tables

export PATH="/scratch/em3g20/.conda/envs/lnpbench/bin:$PATH"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"

cd /iridisfs/home/em3g20/lnp
echo "host: $(hostname)"

echo; echo "=== zero-overlap folds, every configuration ==="
python3 -m analysis.task_1_6_zero_overlap_check

echo; echo "=== per-fold detail on the zero-overlap folds ==="
python3 - <<'PYDETAIL'
from pathlib import Path
import numpy as np, pandas as pd

R = Path("results")
conn = pd.read_csv(R / "task_1_2" / "connectivity_vs_predictability.csv")
zero = sorted(conn.loc[conn.frac_lipids_shared == 0, "fold"])

# One column per configuration, one row per zero-overlap study. The sign
# pattern matters as much as the mean: a positive mean carried by two folds
# out of thirteen is not the same claim as one carried by nine.
cols = {}
for p in sorted((R / "representation").glob("*loso_publication*_blocks.csv")):
    name = p.name.split("_rep-")[-1].replace("_blocks.csv", "")
    model = "dmpnn" if "dmpnn" in p.name else "gbm"
    d = pd.read_csv(p).dropna(subset=["spearman"])
    cols[f"{model}:{name}"] = d[d.fold.isin(zero)].groupby("fold").spearman.median()
base = pd.read_csv(R / "reporter_luminescence_gbm_loso_publication_full_blocks.csv")
base = base.dropna(subset=["spearman"])
cols["gbm:morgan_r2_bin_2048 (paper)"] = (
    base[base.fold.isin(zero)].groupby("fold").spearman.median())

t = pd.DataFrame(cols).reindex(zero)
pd.set_option("display.width", 240, "display.max_columns", 40)
print(t.round(3).to_string())
print("\nfolds above zero, of %d:" % len(zero))
print((t > 0).sum().sort_values(ascending=False).to_string())
print("\nmean / median:")
print(pd.DataFrame({"mean": t.mean(), "median": t.median()}).round(3).to_string())
t.to_csv(R / "representation" / "zero_overlap_per_fold.csv")
print("\nwrote results/representation/zero_overlap_per_fold.csv")
PYDETAIL

echo; echo "=== tables ==="
python3 -m analysis.make_round4_tables

echo; echo "=== figure ==="
python3 -m analysis.make_round4_figures

echo; echo "done"
