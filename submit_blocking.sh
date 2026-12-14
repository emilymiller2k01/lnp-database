#!/bin/bash
# submit_blocking.sh -- Task 1.3: is the leakage gap an artefact of the blocking?
#
# The block is (publication x endpoint x model x cargo). That is the one
# genuinely arbitrary construction in the comparability layer, and it is the
# strongest available reviewer objection -- stronger than the response
# transform, since rank_pct, z_in_block and anchor_relative are all monotone
# functions of the same value and therefore the SAME ordering (rho = 1.0000 in
# every block, verified). Varying the response cannot answer the objection;
# varying the blocking can.
#
# Five definitions, 37 to 62 blocks, all retaining every row. If the leakage
# gap survives all five, the result is about the data rather than the blocking.
#
#   sbatch --array=0-9 submit_blocking.sh

#SBATCH --job-name=lnp_blk
#SBATCH --output=logs/lnp_blk_%A_%a.out
#SBATCH --error=logs/lnp_blk_%A_%a.err
#SBATCH --partition=swarm_a100,quad_h200,a100,swarm_h100,dual_h200
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00

set -euo pipefail
mkdir -p logs results
BLK=(coarsest coarsest coarser coarser current current finer finer finest finest)
SPL=(grouped_chem loso_publication grouped_chem loso_publication \
     grouped_chem loso_publication grouped_chem loso_publication \
     grouped_chem loso_publication)
i="${SLURM_ARRAY_TASK_ID:?submit with --array=0-9}"
B="${BLK[$i]}"; S="${SPL[$i]}"

export PATH="/scratch/em3g20/.conda/envs/lnpbench/bin:$PATH"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"; export MKL_NUM_THREADS="$OMP_NUM_THREADS"

echo "host: $(hostname)"; python3 -c "import lightgbm;print('env ok')" || exit 1
cd /iridisfs/home/em3g20/lnp
python3 -c "from lnp_bench import data; data.verify(); print('db hash OK')" || exit 1

echo "cell $i: blocking=$B split=$S"
python3 -m lnp_bench.run --endpoint reporter_luminescence --model gbm \
    --split "$S" --preset full --blocking "$B" \
    --out "results/blocking_${B}_${S}.csv"
