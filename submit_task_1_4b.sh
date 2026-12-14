#!/bin/bash
# submit_task_1_4b.sh -- the matched comparison.
#
# The first run found the two bases giving opposite answers: study dominates
# under log2_ratio (68.6% block, 1.0% chemistry), chemistry dominates under
# log_difference (25.7% block, 39.2% chemistry).
#
# The cause is almost certainly composition, not scale. log_difference is 100%
# reporter_luminescence; log2_ratio is a mixture of eleven endpoint classes, of
# which luminescence is only 602 of 1,512 rows. The two models were describing
# different populations.
#
# This restricts both to reporter_luminescence so the comparison isolates scale.
# Caveat: that leaves log2_ratio with 602 rows in 4 blocks, which is thin for a
# variance decomposition -- treat a non-convergence or a wild estimate there as
# the expected consequence, not as a finding.
#
#   sbatch --array=0-1 submit_task_1_4b.sh

#SBATCH --job-name=lnp_t14b
#SBATCH --output=logs/lnp_t14b_%A_%a.out
#SBATCH --error=logs/lnp_t14b_%A_%a.err
#SBATCH --partition=swarm_a100,quad_h200,a100,swarm_h100,dual_h200
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:00:00

set -euo pipefail
mkdir -p logs results
BASES=(log2_ratio log_difference_native_base)
i="${SLURM_ARRAY_TASK_ID:?submit with --array=0-1}"
BASIS="${BASES[$i]}"

export PATH="/scratch/em3g20/.conda/envs/lnpbench/bin:$PATH"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"

echo "host: $(hostname)"; echo "python3: $(which python3)"
python3 -c "import statsmodels;print('env ok')" || exit 1
cd /iridisfs/home/em3g20/lnp
python3 -c "from lnp_bench import data; data.verify(); print('db hash OK')" || exit 1

python3 analysis/task_1_4_variance.py --basis "$BASIS" \
    --endpoint-class reporter_luminescence \
    --out-dir "results/task_1_4b_${BASIS}_luminescence"
