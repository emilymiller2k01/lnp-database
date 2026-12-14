#!/bin/bash
#SBATCH --job-name=lnp_s13
#SBATCH --output=logs/lnp_s13_%j.out
#SBATCH --error=logs/lnp_s13_%j.err
#SBATCH --partition=amd_serial,amd
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:20:00
set -euo pipefail
mkdir -p logs results/paper1_tables
export PATH="/scratch/em3g20/.conda/envs/lnpbench/bin:$PATH"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"; export MKL_NUM_THREADS="$OMP_NUM_THREADS"
echo "host: $(hostname)"
cd /iridisfs/home/em3g20/lnp
python3 -c "import statsmodels, scipy, pandas; print('env ok')" || exit 1
python3 make_supp_S1_S3.py /scratch/em3g20/lnp_data/lnp.db \
    --outdir figs
