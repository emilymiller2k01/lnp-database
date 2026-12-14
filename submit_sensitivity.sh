#!/bin/bash
#SBATCH --job-name=lnp_sens
#SBATCH --output=logs/lnp_sens_%j.out
#SBATCH --error=logs/lnp_sens_%j.err
#SBATCH --partition=amd_serial,amd
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:30:00
set -euo pipefail
mkdir -p logs results/paper1_tables
export PATH="/scratch/em3g20/.conda/envs/lnpbench/bin:$PATH"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"; export MKL_NUM_THREADS="$OMP_NUM_THREADS"
echo "host: $(hostname)"
cd /iridisfs/home/em3g20/lnp
python3 -c "import statsmodels, scipy, pandas; print('env ok')" || exit 1
python3 matched_and_loso_sensitivity.py /scratch/em3g20/lnp_data/lnp.db \
    --out-prefix results/paper1_tables/sensitivity
