#!/bin/bash
#SBATCH --job-name=lnp_perm
#SBATCH --output=logs/lnp_perm_%j.out
#SBATCH --error=logs/lnp_perm_%j.err
#SBATCH --partition=amd_serial,amd
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
set -euo pipefail
mkdir -p logs results/paper1_tables
export PATH="/scratch/em3g20/.conda/envs/lnpbench/bin:$PATH"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"; export MKL_NUM_THREADS="$OMP_NUM_THREADS"
echo "host: $(hostname)"
cd /iridisfs/home/em3g20/lnp
python3 -c "import statsmodels, scipy, pandas; print('env ok')" || exit 1
python3 permutation_and_coverage.py --n-perm 5000 --seed 20261016 /scratch/em3g20/lnp_data/lnp.db \
    --out-prefix results/paper1_tables/checks
