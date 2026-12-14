#!/bin/bash
# submit_nn_baseline.sh -- the 1-NN Tanimoto lookup baseline (reviewer request).
#
# WHY: Sections 4.1 and 6 claim the models are doing something closer to lookup
# than to inference. The overlap correlation is consistent with that but does
# not measure it -- it is equally consistent with similarity-based
# interpolation. A nearest-neighbour model over the same fingerprints under the
# same frozen splits measures it directly: it can do nothing BUT look up, so
# whatever it recovers is the lookup component of the reported accuracy.
#
# Three splits for the Table 4 grid, then the neighbour-similarity diagnostic
# that says how much of a lookup each split permits.
#
# USAGE
#   sbatch submit_nn_baseline.sh
#   sbatch submit_nn_baseline.sh reporter_luminescence full

#SBATCH --job-name=lnp_nn1
#SBATCH --output=logs/lnp_nn1_%j.out
#SBATCH --error=logs/lnp_nn1_%j.err
#SBATCH --partition=swarm_a100,quad_h200,a100,swarm_h100,dual_h200
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:00:00

set -euo pipefail
mkdir -p logs results

ENDPOINT=${1:-reporter_luminescence}
PRESET=${2:-full}

# sbatch gets a non-interactive shell, so conda's init block never runs and
# `conda activate` silently no-ops. Prepend the env directly. (See submit_bench.sh.)
export PATH="/scratch/em3g20/.conda/envs/lnpbench/bin:$PATH"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export NUMEXPR_NUM_THREADS="$OMP_NUM_THREADS"

echo "host:    $(hostname)"
echo "python3: $(which python3)"
python3 -c "import rdkit, sklearn, numpy, pandas; print('env ok')" \
    || { echo "FATAL: wrong environment" >&2; exit 1; }

cd /iridisfs/home/em3g20/lnp
python3 -c "from lnp_bench import data; f=data.verify(); print(f'db hash OK: {f.db_sha256[:16]}... seed={f.seed}')" \
    || { echo "FATAL: database no longer matches FREEZE.md -- do not run" >&2; exit 1; }

# --- the lookup baseline on each split, same outputs as the gbm/ridge grid ----
for SPLIT in random grouped_chem loso_publication; do
    TAG="${ENDPOINT}_nn1_${SPLIT}_${PRESET}"
    echo; echo "=== nn1 / $SPLIT ==="
    python3 -m lnp_bench.run \
        --endpoint "$ENDPOINT" \
        --model nn1 \
        --split "$SPLIT" \
        --preset "$PRESET" \
        --out "results/${TAG}.csv"
done

# --- how much of a lookup each split permits ---------------------------------
echo; echo "=== neighbour similarity ==="
python3 -m analysis.task_1_5_nn_similarity --endpoint "$ENDPOINT" --preset "$PRESET"

# --- re-aggregate Table 4 at study level, now including nn1 -------------------
echo; echo "=== study-level re-aggregation ==="
python3 -m analysis.reaggregate_study_level results/study_level

echo; echo "done"
