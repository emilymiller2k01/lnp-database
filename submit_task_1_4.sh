#!/bin/bash
# submit_task_1_4.sh -- variance decomposition (Task 1.4).
#
# Crossed random effects over ~760-1,330 lipid levels and 10-18 blocks. REML on
# a design that wide is slow enough that it does not belong on the login node,
# and one basis alone exceeded two minutes there before being stopped.
#
# One array task per basis, because the two bases MUST be fitted separately: a
# log2 ratio and a difference in an unrecorded log base are different units, and
# pooling them would partition variance across a scale change.
#
# USAGE
#   sbatch --array=0-1 submit_task_1_4.sh

#SBATCH --job-name=lnp_t14
#SBATCH --output=logs/lnp_t14_%A_%a.out
#SBATCH --error=logs/lnp_t14_%A_%a.err
#SBATCH --partition=swarm_a100,quad_h200,a100,swarm_h100,dual_h200
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=12:00:00

set -euo pipefail
mkdir -p logs results

BASES=(log2_ratio log_difference_native_base)
i="${SLURM_ARRAY_TASK_ID:?submit with --array=0-1}"
BASIS="${BASES[$i]}"

export PATH="/scratch/em3g20/.conda/envs/lnpbench/bin:$PATH"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export NUMEXPR_NUM_THREADS="$OMP_NUM_THREADS"

echo "host:    $(hostname)"
echo "python3: $(which python3)"
python3 -c "import statsmodels,pandas,numpy;print('env ok', statsmodels.__version__)" \
    || { echo "FATAL: wrong environment -- see PATH line" >&2; exit 1; }

cd /iridisfs/home/em3g20/lnp
python3 -c "from lnp_bench import data; f=data.verify(); print('db hash OK', f.db_sha256[:16])" \
    || { echo "FATAL: database changed since freeze" >&2; exit 1; }

echo "basis: $BASIS"
echo
python3 analysis/task_1_4_variance.py --basis "$BASIS" --out-dir "results/task_1_4_${BASIS}"
echo
echo "done: results/task_1_4_${BASIS}/"
