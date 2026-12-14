#!/bin/bash
# submit_ablation.sh -- Task 1.4 cross-check by feature ablation.
#
# WHY THIS IS THE TIEBREAKER
#   The variance decomposition and Task 1.2 point different ways. The only
#   trustworthy decomposition (log_difference: chemistry 39.2%, block 25.7%)
#   says chemistry dominates; Task 1.2 found fold score tracking shared
#   chemistry at rho=0.89 with zero-overlap folds scoring at or below zero,
#   which says transfer fails.
#
#   Ablation estimates the same split by a third route, and critically it is
#   NOT tied to anchor_relative or to tier A. It runs on the full 31,663-row
#   A+B set with the rank response, so it is independent of both the scale
#   question and the 6,002-row tier-A restriction that makes the variance
#   model fragile.
#
#   The quantity of interest is the DROP: how much worse is structure_only than
#   full, versus formulation_only than full, under each split.
#
# EXPECTED COMPLICATION
#   formulation_only has 9 features and they barely vary within a block, so
#   predictions will be near-constant and many blocks will yield an undefined
#   Spearman. Expect fewer scorable folds, and compare on PAIRED folds only --
#   the structure_free run earlier scored 15 folds against full's 34 and the
#   naive marginal comparison was misleading.
#
#   sbatch --array=0-5 submit_ablation.sh

#SBATCH --job-name=lnp_abl
#SBATCH --output=logs/lnp_abl_%A_%a.out
#SBATCH --error=logs/lnp_abl_%A_%a.err
#SBATCH --partition=swarm_a100,quad_h200,a100,swarm_h100,dual_h200
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00

set -euo pipefail
mkdir -p logs results

PRESETS=(structure_only structure_only structure_only formulation_only formulation_only formulation_only)
SPLITS=( random grouped_chem loso_publication random grouped_chem loso_publication )

i="${SLURM_ARRAY_TASK_ID:?submit with --array=0-5}"
PRESET="${PRESETS[$i]}"; SPLIT="${SPLITS[$i]}"

export PATH="/scratch/em3g20/.conda/envs/lnpbench/bin:$PATH"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export NUMEXPR_NUM_THREADS="$OMP_NUM_THREADS"

echo "host: $(hostname)"; echo "python3: $(which python3)"
python3 -c "import rdkit,sklearn,lightgbm;print('env ok')" || exit 1
cd /iridisfs/home/em3g20/lnp
python3 -c "from lnp_bench import data; data.verify(); print('db hash OK')" || exit 1

TAG="reporter_luminescence_gbm_${SPLIT}_${PRESET}"
echo "cell $i: preset=$PRESET split=$SPLIT"
python3 -m lnp_bench.run --endpoint reporter_luminescence --model gbm \
    --split "$SPLIT" --preset "$PRESET" --out "results/${TAG}.csv"
