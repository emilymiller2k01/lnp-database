#!/bin/bash
#SBATCH --job-name=lnp_arb
#SBATCH --output=logs/lnp_arb_%A_%a.out
#SBATCH --error=logs/lnp_arb_%A_%a.err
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
export PATH="/scratch/em3g20/.conda/envs/lnpbench/bin:$PATH"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"; export MKL_NUM_THREADS="$OMP_NUM_THREADS"
echo "host: $(hostname)"; python3 -c "import lightgbm;print('env ok')" || exit 1
cd /iridisfs/home/em3g20/lnp
python3 -c "from lnp_bench import data; data.verify(); print('db hash OK')" || exit 1
python3 analysis/task_1_4_arbitration.py --basis "${BASES[$i]}"
