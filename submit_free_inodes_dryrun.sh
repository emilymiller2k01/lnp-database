#!/bin/bash
#SBATCH --job-name=free_inodes_dry
#SBATCH --output=logs/free_inodes_dry_%j.out
#SBATCH --error=logs/free_inodes_dry_%j.err
#SBATCH --partition=amd_serial,amd
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#
# DRY RUN ONLY -- no --apply, so nothing is deleted. Reports what would be
# removed and verifies a 25,000-file sample (~4%) against the store.
#
# The store is still in its build location on /home; scratch only became
# writable again after the build, so it has not been moved yet.

set -euo pipefail

mkdir -p logs

export PATH="/scratch/em3g20/.conda/envs/lnpbench/bin:$PATH"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-2}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export NUMEXPR_NUM_THREADS="$OMP_NUM_THREADS"

echo "host    : $(hostname)"
echo "started : $(date)"
echo "python3 : $(which python3)"
echo

cd /iridisfs/home/em3g20/lnp

python3 free_structure_inodes.py /scratch/em3g20/lnp_data/structures \
    --sdf /home/em3g20/lnp_data_staging/conformers.sdf

echo
echo "finished: $(date)"
echo "DRY RUN -- nothing was deleted."
